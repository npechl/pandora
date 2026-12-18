from __future__ import annotations

from collections import defaultdict
from collections.abc import Callable

import gemmi

from pandora._gemmi import ins_code, iter_residues
from pandora.schemas.canonicalisation import (
    ResidueNumberMapping,
    ResidueNumberMappingItem,
)


def _residue_key(residue: gemmi.Residue) -> tuple:
    """What tells residue apart from the others in its chain."""

    return (residue.label_seq, residue.seqid.num, residue.name, ins_code(residue))


def _auth_seq_number(residue: gemmi.Residue) -> int:
    """residue's auth sequence number."""

    return residue.seqid.num


def _sequential_numbering(st: gemmi.Structure) -> Callable[[gemmi.Residue], int | None]:
    """Number for each polymer residue: 1, 2, ... per chain, in order of
    first appearance."""

    renumber: dict[str, dict[tuple, int]] = defaultdict(dict)
    for _, residue in iter_residues(st):
        if residue.label_seq is None:
            continue
        numbers = renumber[residue.subchain]
        numbers.setdefault(_residue_key(residue), len(numbers) + 1)

    return lambda r: renumber[r.subchain].get(_residue_key(r), r.label_seq)


def _apply_numbering(
    st: gemmi.Structure,
    new_seq_id: Callable[[gemmi.Residue], int | None],
    keep_insertion_codes: bool,
    chain_map: dict[str, str],
    record: bool,
) -> ResidueNumberMapping:
    """Give each polymer residue of st (mutated) label_seq
    new_seq_id(residue), drop insertion codes unless keep_insertion_codes,
    and record each residue's original numbering if record."""

    mapping = ResidueNumberMapping()
    seen: set[tuple] = set()
    # Residues already carry canonical chain ids (the chain map ran first).
    original_chain = {new: old for old, new in chain_map.items()}

    # New numbers are computed from the original ones, so compute them all
    # before writing any.
    residues = [residue for _, residue in iter_residues(st)]
    new_numbers = [
        None if residue.label_seq is None else new_seq_id(residue) for residue in residues
    ]
    for residue, new_seq in zip(residues, new_numbers):
        icode = ins_code(residue)
        if residue.label_seq is not None:
            chain_id = residue.subchain
            auth_seq = str(residue.seqid.num)
            key = (chain_id, residue.label_seq, auth_seq)
            if record and key not in seen:
                seen.add(key)
                mapping.items.append(
                    ResidueNumberMappingItem(
                        canonical_chain_id=chain_id,
                        canonical_seq_id=new_seq or 0,
                        original_chain_id=original_chain.get(chain_id, chain_id),
                        original_seq_id=residue.label_seq,
                        original_auth_seq_id=auth_seq,
                        original_insertion_code=icode,
                    )
                )
            residue.label_seq = new_seq
        if not keep_insertion_codes:
            residue.seqid.icode = " "
    return mapping


def _normalize_residue_numbering(
    st: gemmi.Structure,
    chain_map: dict[str, str],
    strategy: str,
    preserve_insertion_codes: bool,
    record: bool,
) -> ResidueNumberMapping:
    """Renumber st's residues (mutated), or fall back to auth numbering,
    per the residue-numbering strategy."""

    if strategy == "preserve":
        if not preserve_insertion_codes:
            for _, residue in iter_residues(st):
                residue.seqid.icode = " "
        return ResidueNumberMapping()

    # Only polymer residues (label_seq set) are numbered; ligands and
    # waters keep label_seq None, as mmCIF requires.
    if strategy == "use_auth_seq":
        return _apply_numbering(st, _auth_seq_number, preserve_insertion_codes, chain_map, record)
    # renumber
    return _apply_numbering(st, _sequential_numbering(st), False, chain_map, record)
