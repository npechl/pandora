from __future__ import annotations

from collections import defaultdict

import gemmi

from pandora._gemmi import iter_residues, remove_residues
from pandora.schemas.canonicalisation import (
    AltlocSelectionMapping,
    AltlocSelectionMappingItem,
)

_SELECTION_REASON = {
    "select_first": "first_alphabetical",
    "select_user_defined": "user_defined",
    "select_best_occupancy": "best_occupancy",
}


_NO_ALTLOC = "\x00"
# Atoms with an altloc code (gemmi selection syntax).
_WITH_ALTLOC = gemmi.Selection(":!")


def _has_altloc(atom: gemmi.Atom) -> bool:
    """Whether atom carries a real altloc code."""

    return atom.altloc not in (_NO_ALTLOC, " ")


def _site(residue: gemmi.Residue) -> tuple:
    """Physical site of residue: chain plus residue numbers."""

    return (residue.subchain, residue.seqid.num, residue.label_seq)


def _mean(values: list[float]) -> float:
    """Mean of values."""

    return sum(values) / len(values)


def _select_altloc(alt_groups: dict[str, list[tuple[str, float, float]]], rules) -> str:
    """The altloc to keep at one site, per the altloc rules."""

    altlocs = sorted(alt_groups)
    if len(altlocs) == 1 or rules.strategy == "select_first":
        return altlocs[0]
    if rules.strategy == "select_user_defined":
        udl = rules.user_defined_altloc
        return udl if udl in altlocs else altlocs[0]

    # select_best_occupancy
    occ = {alt: _mean([occ for _, occ, _ in alt_groups[alt]]) for alt in altlocs}
    max_occ = max(occ.values())
    tied = [alt for alt, o in occ.items() if o == max_occ]
    if len(tied) == 1:
        return tied[0]

    def _mean_b(alt: str) -> float:
        """Mean B-factor of alt's atoms."""

        return _mean([b_iso for _, _, b_iso in alt_groups[alt]])

    tb = rules.tie_breaker
    if tb == "alphabetical_last":
        return max(tied)
    if tb == "lowest_b_factor":
        return min(tied, key=_mean_b)
    if tb == "highest_b_factor":
        return max(tied, key=_mean_b)
    return min(tied)  # alphabetical_first


def _resolve_altlocs(
    st: gemmi.Structure,
    rules,
) -> AltlocSelectionMapping:
    """Resolve altloc-disordered atoms of st (mutated) to a single
    conformer per residue, per the altloc rules."""

    mapping = AltlocSelectionMapping()

    if rules.strategy == "preserve":
        return mapping

    # Keyed by physical site (chain + residue number), not residue
    # identity: mmCIF also uses label_alt_id for *compositional* disorder
    # (different comp_id occupying the same slot, e.g. two natural-product
    # variants modeled at one position), not just conformational disorder
    # of a single residue. Grouping by comp_id too would treat those as
    # unrelated single-altloc residues, leave both in the output, and
    # produce a residue-number collision downstream (validation.py) that
    # was never actually ambiguous — the file already resolved it via
    # label_alt_id, we just weren't reading it that way.
    # Each altloc group holds (comp_id, occupancy, B) per atom. Only the
    # altloc atoms are visited: gemmi copies them out first.
    by_site: dict[tuple, dict[str, list[tuple[str, float, float]]]] = defaultdict(
        lambda: defaultdict(list)
    )
    for chain in _WITH_ALTLOC.copy_model_selection(st[0]):
        for residue in chain:
            if len(residue) == 0:  # the copy keeps residues without altlocs
                continue
            groups = by_site[_site(residue)]
            for atom in residue:
                groups[atom.altloc].append((residue.name, atom.occ, atom.b_iso))

    selected_altloc: dict[tuple, str] = {}
    for site, alt_groups in by_site.items():
        selected = _select_altloc(alt_groups, rules)
        selected_altloc[site] = selected

        if rules.record_selection and len(alt_groups) > 1:
            asym_id, _auth_seq_id, seq_id = site
            selected_comp_id = alt_groups[selected][0][0]
            mapping.items.append(
                AltlocSelectionMappingItem(
                    canonical_chain_id=asym_id,
                    residue_id=f"{seq_id}:{selected_comp_id}",
                    selected_altloc=selected,
                    available_altlocs=sorted(alt_groups),
                    selection_reason=_SELECTION_REASON.get(rules.strategy, "first_alphabetical"),
                )
            )
    if selected_altloc:
        _keep_selected_altlocs(st, selected_altloc)
    return mapping


def _keep_selected_altlocs(st: gemmi.Structure, selected_altloc: dict[tuple, str]) -> None:
    """Keep only each site's selected altloc atoms in st (mutated), with the
    altloc cleared; drop residues left empty."""

    for _, residue in iter_residues(st):
        selected = selected_altloc.get(_site(residue))
        if selected is None:
            continue
        for index in reversed(range(len(residue))):
            atom = residue[index]
            if not _has_altloc(atom):
                continue
            if atom.altloc == selected:
                atom.altloc = _NO_ALTLOC
            else:
                del residue[index]
    # Compositional disorder leaves the unselected residue without atoms.
    remove_residues(st, lambda chain, residue: len(residue) == 0)
