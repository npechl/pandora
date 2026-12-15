from __future__ import annotations

import gemmi

from pandora._gemmi import iter_residues

# A raw category with a column whose name contains one of these refers to
# chains or residues by id.
_INDEX_COLUMN_MARKERS = ("asym_id", "seq_id", "strand_id")


def _residue_keys(st: gemmi.Structure) -> set[tuple[str, int | None]]:
    """(chain, residue) ids of the residues in st that have atoms."""

    return {(r.subchain, r.label_seq) for _, r in iter_residues(st) if len(r)}


def _drop_stale_raw_categories(
    raw: dict[str, list[dict[str, str | None]]],
    original: gemmi.Structure,
    current: gemmi.Structure,
) -> tuple[dict[str, list[dict[str, str | None]]], list[str]]:
    """Raw without chain/residue-indexed categories, if canonicalisation
    changed which chains or residues exist; plus the dropped names."""

    if _residue_keys(original) == _residue_keys(current):
        return raw, []
    stale = sorted(
        category
        for category, rows in raw.items()
        if any(
            marker in column
            for row in rows[:1]
            for column in row
            for marker in _INDEX_COLUMN_MARKERS
        )
    )
    kept = {c: rows for c, rows in raw.items() if c not in stale}
    return kept, stale
