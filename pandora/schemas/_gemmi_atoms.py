"""Convert between `AtomSiteRecord` lists and a one-model `gemmi.Structure`.

`Structure` keeps its atoms in gemmi. These two functions are the bridge
for code and tests that still work with `AtomSiteRecord`s: the `atoms` view
and `Structure(atoms=...)`. Field mapping:

- `group_PDB`: `residue.het_flag` ("A" for ATOM, "H" for HETATM)
- `id`: `atom.serial`
- `type_symbol`: `atom.element.name`
- `label_atom_id`, `auth_atom_id`: `atom.name`
- `label_alt_id`: `atom.altloc` ("\\x00" for none)
- `label_comp_id`, `auth_comp_id`: `residue.name`
- `label_asym_id`: `residue.subchain`
- `label_entity_id`: `residue.entity_id`
- `label_seq_id`: `residue.label_seq`
- `pdbx_PDB_ins_code`: `residue.seqid.icode` (" " for none)
- `auth_seq_id`: `str(residue.seqid.num)`
- `auth_asym_id`: `chain.name`
- `pdbx_PDB_model_num`: `model.num`

gemmi has one name per residue, atom and chain, so `auth_*` fields left
`None` (or differing from their `label_*` field) come back equal to the
label field.
"""

from __future__ import annotations

from collections.abc import Iterator
from typing import TYPE_CHECKING

import gemmi

if TYPE_CHECKING:
    from pandora.schemas.structure import AtomSiteRecord

_NO_ALTLOC = "\x00"
_NO_ICODE = " "


def _auth_seq_number(atom: AtomSiteRecord) -> int:
    """atom's auth_seq_id as an int, else its label_seq_id, else 0."""

    try:
        return int(atom.auth_seq_id)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return atom.label_seq_id or 0


def _residue_key(atom: AtomSiteRecord) -> tuple:
    """What tells atom's residue apart from its neighbours in the list."""

    return (
        atom.label_asym_id,
        atom.auth_seq_id,
        atom.pdbx_PDB_ins_code,
        atom.label_comp_id,
        atom.label_seq_id,
        atom.label_entity_id,
        atom.group_PDB,
    )


def gemmi_from_atoms(atoms: list[AtomSiteRecord], name: str) -> gemmi.Structure:
    """Build a one-model gemmi structure holding `atoms`, in order.

    Consecutive atoms with the same `auth_asym_id` form a chain, and
    consecutive atoms of the same residue form a residue.

    Args:
        atoms: The atom records, in file order.
        name: The structure's name (the entry id).

    Returns:
        A new `gemmi.Structure` with one model.
    """

    st = gemmi.Structure()
    st.name = name
    model = gemmi.Model(atoms[0].pdbx_PDB_model_num if atoms else 1)
    chain: gemmi.Chain | None = None
    residue: gemmi.Residue | None = None
    residue_key: tuple | None = None
    for atom in atoms:
        chain_name = atom.auth_asym_id or atom.label_asym_id
        if chain is None or chain.name != chain_name:
            if chain is not None:
                chain.add_residue(residue)
                model.add_chain(chain)
            chain, residue, residue_key = gemmi.Chain(chain_name), None, None
        key = _residue_key(atom)
        if key != residue_key:
            if residue is not None:
                chain.add_residue(residue)
            residue = gemmi.Residue()
            residue.name = atom.label_comp_id
            residue.subchain = atom.label_asym_id
            residue.entity_id = atom.label_entity_id
            residue.label_seq = atom.label_seq_id
            residue.seqid = gemmi.SeqId(_auth_seq_number(atom), atom.pdbx_PDB_ins_code or _NO_ICODE)
            residue.het_flag = "A" if atom.group_PDB == "ATOM" else "H"
            residue_key = key
        record = gemmi.Atom()
        record.name = atom.label_atom_id
        record.altloc = atom.label_alt_id or _NO_ALTLOC
        record.element = gemmi.Element(atom.type_symbol)
        record.pos = gemmi.Position(atom.Cartn_x, atom.Cartn_y, atom.Cartn_z)
        record.occ = atom.occupancy
        record.b_iso = atom.B_iso_or_equiv
        record.serial = atom.id
        residue.add_atom(record)
    if chain is not None:
        chain.add_residue(residue)
        model.add_chain(chain)
    st.add_model(model)
    return st


def _iter_atoms(st: gemmi.Structure) -> Iterator[AtomSiteRecord]:
    """AtomSiteRecords of st's first model, in order."""

    from pandora.schemas.structure import AtomSiteRecord

    if len(st) == 0:
        return
    # What model_construct does, without its per-field bookkeeping (8x
    # faster); the values come from gemmi, already typed. Each record needs
    # its own fields-set: model_copy updates it in place.
    new, set_ = object.__new__, object.__setattr__
    fields_set = frozenset(AtomSiteRecord.model_fields)
    model = st[0]
    for chain in model:
        for residue in chain:
            icode = residue.seqid.icode
            group = "ATOM" if residue.het_flag == "A" else "HETATM"
            ins_code = None if icode in (_NO_ICODE, _NO_ALTLOC, "") else icode
            auth_seq = str(residue.seqid.num)
            for atom in residue:
                pos = atom.pos
                altloc = atom.altloc
                record = new(AtomSiteRecord)
                set_(
                    record,
                    "__dict__",
                    {
                        "group_PDB": group,
                        "id": atom.serial,
                        "type_symbol": atom.element.name,
                        "label_atom_id": atom.name,
                        "label_alt_id": None if altloc in (_NO_ALTLOC, " ", "") else altloc,
                        "label_comp_id": residue.name,
                        "label_asym_id": residue.subchain,
                        "label_entity_id": residue.entity_id,
                        "label_seq_id": residue.label_seq,
                        "pdbx_PDB_ins_code": ins_code,
                        "Cartn_x": pos.x,
                        "Cartn_y": pos.y,
                        "Cartn_z": pos.z,
                        "occupancy": atom.occ,
                        "B_iso_or_equiv": atom.b_iso,
                        "auth_seq_id": auth_seq,
                        "auth_comp_id": residue.name,
                        "auth_asym_id": chain.name,
                        "auth_atom_id": atom.name,
                        "pdbx_PDB_model_num": model.num,
                    },
                )
                set_(record, "__pydantic_fields_set__", set(fields_set))
                set_(record, "__pydantic_extra__", None)
                set_(record, "__pydantic_private__", None)
                yield record


def atoms_from_gemmi(st: gemmi.Structure) -> list[AtomSiteRecord]:
    """The atoms of st's first model as `AtomSiteRecord`s, in order.

    Args:
        st: A gemmi structure (only its first model is read).

    Returns:
        One record per atom, built without validation (the values come
        from gemmi, already typed).
    """

    return list(_iter_atoms(st))
