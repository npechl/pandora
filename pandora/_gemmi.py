"""Internal helpers for editing a `gemmi.Structure` in place.

They mutate the structure they are given: call them on a clone, never on a
`Structure.gemmi_structure` someone else holds.
"""

from __future__ import annotations

from collections.abc import Callable

import gemmi


def remove_residues(st: gemmi.Structure, drop: Callable[[gemmi.Chain, gemmi.Residue], bool]) -> int:
    """Remove every residue of st's first model for which drop(chain,
    residue) is true, then every chain left empty; return how many
    residues went."""

    removed = 0
    model = st[0]
    for chain_index in reversed(range(len(model))):
        chain = model[chain_index]
        for residue_index in reversed(range(len(chain))):
            if drop(chain, chain[residue_index]):
                del chain[residue_index]
                removed += 1
        if len(chain) == 0:
            del model[chain_index]
    return removed
