from __future__ import annotations

from collections.abc import Callable, Collection, Mapping
from typing import Any, get_args

import gemmi

from pandora._gemmi import clear_altlocs, ins_code, iter_residues
from pandora.canonicalisation.missing_data import (
    _PROTEIN_BACKBONE,
    _backbone_by_entity,
)
from pandora.schemas.annotation import (
    ContactAtomSet,
    ResidueContactRow,
)
from pandora.schemas.structure import Structure

WATER_COMP_IDS = frozenset({"HOH", "WAT", "DOD"})
CONTACT_ATOM_SETS = frozenset(get_args(ContactAtomSet))
# Atoms that aren't hydrogen or deuterium (gemmi selection syntax).
_HEAVY = gemmi.Selection("[!H,D]")
# A residue's identity in a contact: (label_asym_id, label_seq_id,
# auth_seq_id, insertion code or "").
_ResidueKey = tuple[str, int | None, str, str]
# Side fields of a residue: (comp_id, auth chain).
_SideInfo = tuple[str, str]


def annotate_ligand_contacts(
    structure: Structure,
    distance_cutoff: float = 4.0,
    include_waters: bool = False,
) -> list[ResidueContactRow]:
    """Compute polymer residues near ligands within a cutoff.

    A ligand is a residue of a non-polymer chain (waters only with
    `include_waters`). A modified residue inside a polymer chain is
    not a ligand, even when written as HETATM: it counts on the
    polymer side.

    Args:
        structure: The structure to scan for ligand contacts.
        distance_cutoff: Contact distance in angstroms.
        include_waters: If True, treat water residues as ligands too.

    Returns:
        A `residue_contacts` layer: one `ResidueContactRow` per
        (polymer residue, ligand residue) in contact, side 1 the
        polymer residue, side 2 the ligand (`seq_id_2` None, named by
        its author ids), `distance` the nearest atom distance (rounded
        to 3 decimals). Sorted by ligand, then polymer residue.
    """

    polymers = polymer_asym_ids(structure)

    def group(residue: gemmi.Residue) -> str | None:
        """Polymer side "P", ligand side "L", or None for neither."""

        if residue.subchain in polymers:
            return "P"
        if include_waters or residue.name.upper() not in WATER_COMP_IDS:
            return "L"
        return None

    model, sides = _contact_model(structure.gemmi_structure, group)
    nearest: dict[tuple[_ResidueKey, _ResidueKey], float] = {}
    for key_1, key_2, distance in _contacts(model, distance_cutoff):
        # Partners come from different groups; put the ligand first.
        pair = (key_2, key_1) if key_1[0] in polymers else (key_1, key_2)
        if distance < nearest.get(pair, distance + 1.0):
            nearest[pair] = distance

    return [
        _contact_row(
            structure.entry_id, polymer_key, sides[polymer_key], ligand_key, sides[ligand_key], d
        )
        for (ligand_key, polymer_key), d in sorted(
            nearest.items(), key=lambda item: _sort_key(item[0])
        )
    ]


def polymer_asym_ids(structure: Structure) -> set[str]:
    """label_asym_ids of asym units whose entity is a polymer."""

    entities_by_id = {entity.id: entity for entity in structure.entities}
    return {
        asym.id
        for asym in structure.asym_units
        if (entity := entities_by_id.get(asym.entity_id)) is not None and entity.type == "polymer"
    }


def annotate_chain_interfaces(
    structure: Structure,
    distance_cutoff: float = 4.0,
    atom_set: ContactAtomSet = "heavy",
    polymer_types: list[str] | None = None,
) -> list[ResidueContactRow]:
    """Compute residue pairs in contact across polymer chains.

    For each pair of polymer chains, finds residue pairs (one per chain)
    with at least one pair of selected atoms within `distance_cutoff`
    angstroms of each other, as written (never through a crystal
    symmetry image).

    Args:
        structure: The structure to scan for chain-chain contacts.
        distance_cutoff: Contact distance in angstroms.
        atom_set: Which atoms count: "all", "heavy" (every atom except
            H/D), "backbone" (protein N/CA/C/O, nucleic-acid
            O5'/C5'/C4'/C3'/O3'), or "ca".
        polymer_types: Keep only chains whose entity polymer type
            (e.g. "polypeptide(L)") is listed. None keeps every
            polymer chain; an empty list keeps none.

    Returns:
        A `residue_contacts` layer: one `ResidueContactRow` per
        contacting residue pair, side 1 on the chain that sorts first,
        both namings filled in, `distance` the closest selected-atom
        distance of the pair (rounded to 3 decimals). Sorted by chain
        pair, then residue pair.

    Raises:
        ValueError: `atom_set` is not one of the supported values.
        TypeError: `polymer_types` is a single string, not a list.
    """

    if isinstance(polymer_types, str):
        # A bare string would match by substring here and be recorded
        # character by character, so the recipe would rebuild differently.
        raise TypeError(
            "polymer_types must be a list of polymer types, e.g. "
            f"[{polymer_types!r}], not a single string"
        )
    if atom_set not in CONTACT_ATOM_SETS:
        raise ValueError(f"atom_set must be one of {sorted(CONTACT_ATOM_SETS)}, got {atom_set!r}")

    chain_entity = _contact_chain_entities(structure, polymer_types)
    backbone_of = _backbone_by_entity(structure.entities)
    model, sides = _contact_model(structure.gemmi_structure, lambda r: r.subchain, chain_entity)
    model = _keep_atom_set(
        model, atom_set, {c: backbone_of.get(e) for c, e in chain_entity.items()}
    )

    nearest: dict[tuple[_ResidueKey, _ResidueKey], float] = {}
    for key_1, key_2, distance in _contacts(model, distance_cutoff):
        # Side 1 on the chain that sorts first.
        pair = (key_1, key_2) if key_1[0] < key_2[0] else (key_2, key_1)
        if distance < nearest.get(pair, distance + 1.0):
            nearest[pair] = distance

    return [
        _contact_row(structure.entry_id, key_1, sides[key_1], key_2, sides[key_2], d)
        for (key_1, key_2), d in sorted(
            nearest.items(), key=lambda item: (item[0][0][0], item[0][1][0], _sort_key(item[0]))
        )
    ]


def _contact_chain_entities(
    structure: Structure, polymer_types: list[str] | None
) -> dict[str, str]:
    """Entity id per polymer chain kept by polymer_types."""

    entities = {entity.id: entity for entity in structure.entities}
    chain_entity: dict[str, str] = {}
    for asym in structure.asym_units:
        entity = entities.get(asym.entity_id)
        if entity is None or entity.type != "polymer":
            continue
        if polymer_types is not None and (
            entity.poly is None or entity.poly.type not in polymer_types
        ):
            continue
        chain_entity[asym.id] = entity.id
    return chain_entity


def _contact_model(
    st: gemmi.Structure,
    group_of: Callable[[gemmi.Residue], str | None],
    only: Collection[str] | None = None,
) -> tuple[gemmi.Model, dict[_ResidueKey, _SideInfo]]:
    """A private model with one chain per group (group_of(residue); None
    leaves the residue out), holding copies of the residues of subchains in
    only (all if None), altlocs cleared; plus each residue key's side info
    (first residue in file order)."""

    chains: dict[str, gemmi.Chain] = {}
    sides: dict[_ResidueKey, _SideInfo] = {}
    for chain, residue in iter_residues(st):
        if (only is not None and residue.subchain not in only) or not len(residue):
            continue
        group = group_of(residue)
        if group is None:
            continue
        if group not in chains:
            chains[group] = gemmi.Chain(group)
        chains[group].add_residue(residue)
        sides.setdefault(_residue_key(residue), (residue.name, chain.name))
    model = gemmi.Model(1)
    for chain in chains.values():
        model.add_chain(chain)
    # Contacts never depended on altlocs; gemmi's search would skip pairs
    # of different conformers.
    clear_altlocs(model)
    return model, sides


def _keep_atom_set(
    model: gemmi.Model,
    atom_set: ContactAtomSet,
    nucleic_backbone: Mapping[str, frozenset[str] | None],
) -> gemmi.Model:
    """model (whose chains are named by label_asym_id) with only the atoms
    in atom_set; mutated or replaced."""

    if atom_set == "all":
        return model
    if atom_set == "heavy":
        _HEAVY.remove_not_selected(model)
        return model
    kept = gemmi.Model(1)
    for chain in model:
        if atom_set == "ca":
            names = "CA"
        else:
            names = ",".join(sorted(nucleic_backbone.get(chain.name) or _PROTEIN_BACKBONE))
        holder = gemmi.Model(1)
        holder.add_chain(chain)
        gemmi.Selection(f"//*//{names}").remove_not_selected(holder)
        kept.add_chain(holder[0])
    return kept


def _contacts(model: gemmi.Model, cutoff: float) -> list[tuple[_ResidueKey, _ResidueKey, float]]:
    """(residue key, residue key, distance) for every atom pair in different
    chains of model within cutoff (inclusive), coordinates as written."""

    # An empty cell: no symmetry images. The search radius has a margin;
    # the exact test is below (gemmi's is strict).
    search = gemmi.NeighborSearch(model, gemmi.UnitCell(), _grid_radius(model, cutoff + 0.01))
    search.populate(include_h=True)
    contact_search = gemmi.ContactSearch(cutoff + 0.01)
    contact_search.ignore = gemmi.ContactSearch.Ignore.SameChain
    found = []
    for result in contact_search.find_contacts(search):
        if result.dist > cutoff:
            continue
        found.append(
            (
                _residue_key(result.partner1.residue),
                _residue_key(result.partner2.residue),
                result.dist,
            )
        )
    return found


def _grid_radius(model: gemmi.Model, radius: float) -> float:
    """radius, raised so the neighbour grid over model's bounding box has at
    most ~100 cells per edge (a dense grid of small cells over far-apart
    chains takes gigabytes)."""

    holder = gemmi.Structure()
    holder.add_model(model)
    box = holder.calculate_box()
    if box.minimum.x > box.maximum.x:  # no atoms
        return radius
    edge = max(box.get_size().x, box.get_size().y, box.get_size().z)
    return max(radius, edge / 100)


def _residue_key(residue: gemmi.Residue) -> _ResidueKey:
    """A residue's (label_asym_id, label_seq_id, auth_seq_id, insertion code
    or "")."""

    return (residue.subchain, residue.label_seq, str(residue.seqid.num), ins_code(residue) or "")


def _sort_key(pair: tuple[tuple, tuple]) -> tuple:
    """Sort residue pairs by chain, then residue number (None first)."""

    return tuple(
        (chain, seq is not None, seq or 0, auth or "", ins) for chain, seq, auth, ins in pair
    )


def _side(key: _ResidueKey, info: _SideInfo, side: str) -> dict[str, Any]:
    """Both namings of a residue, as `ResidueContactRow` side fields."""

    chain_id, seq_id, auth_seq_id, ins = key
    comp_id, auth_chain_id = info
    return {
        f"chain_id{side}": chain_id,
        f"seq_id{side}": seq_id,
        f"auth_chain_id{side}": auth_chain_id,
        f"auth_seq_id{side}": auth_seq_id,
        f"ins_code{side}": ins or None,
        f"comp_id{side}": comp_id,
    }


def _contact_row(
    entry_id: str,
    key_1: _ResidueKey,
    info_1: _SideInfo,
    key_2: _ResidueKey,
    info_2: _SideInfo,
    distance: float,
) -> ResidueContactRow:
    """A contact row between two residues."""

    return ResidueContactRow(
        entry_id=entry_id,
        **_side(key_1, info_1, "_1"),
        **_side(key_2, info_2, "_2"),
        distance=round(distance, 3),
    )
