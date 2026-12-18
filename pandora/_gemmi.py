"""Internal helpers for editing a `gemmi.Structure` in place.

They mutate the structure they are given: call them on a clone, never on a
`Structure.gemmi_structure` someone else holds.
"""

from __future__ import annotations

from collections.abc import Callable, Iterator

import gemmi

NO_ALTLOC = "\x00"
# Atoms with an altloc code (gemmi selection syntax).
WITH_ALTLOC = gemmi.Selection(":!")


def iter_residues(st: gemmi.Structure) -> Iterator[tuple[gemmi.Chain, gemmi.Residue]]:
    """(chain, residue) pairs of st's first model, in file order."""

    for chain in st[0]:
        for residue in chain:
            yield chain, residue


def clear_altlocs(model: gemmi.Model) -> None:
    """Set every atom's altloc in model to none. Only residues that have
    altloc atoms are visited atom by atom."""

    # The selection copy keeps every chain and residue, so they line up.
    marked = WITH_ALTLOC.copy_model_selection(model)
    for chain, marked_chain in zip(model, marked):
        for residue, marked_residue in zip(chain, marked_chain):
            if len(marked_residue):
                for atom in residue:
                    atom.altloc = NO_ALTLOC


def ins_code(residue: gemmi.Residue) -> str | None:
    """residue's insertion code, or None when it has none."""

    icode = residue.seqid.icode
    return None if icode in (" ", "\x00", "") else icode


def atom_count(st: gemmi.Structure) -> int:
    """Number of atoms in st's first model."""

    return st[0].count_atom_sites()


def remove_subchains(st: gemmi.Structure, subchains: set[str]) -> int:
    """Remove every residue whose subchain is in subchains; return how many went."""

    return remove_residues(st, lambda chain, residue: residue.subchain in subchains)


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
