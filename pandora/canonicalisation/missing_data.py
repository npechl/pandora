from __future__ import annotations

from collections import defaultdict

import gemmi

from pandora._gemmi import iter_residues, remove_residues, remove_subchains
from pandora.schemas.common import Diagnostic, DiagnosticBundle
from pandora.schemas.structure import (
    AsymRecord,
    EntityRecord,
)

_PROTEIN_BACKBONE = frozenset({"N", "CA", "C", "O"})
# Sugar-phosphate backbone without P, which the 5'-terminal residue
# normally lacks.
_NUCLEIC_BACKBONE = frozenset({"O5'", "C5'", "C4'", "C3'", "O3'"})


def _backbone_by_entity(
    entities: list[EntityRecord],
) -> dict[str, frozenset[str]]:
    """Backbone atom names per nucleic-acid entity id (others: protein)."""

    return {
        e.id: _NUCLEIC_BACKBONE
        for e in entities
        if e.poly is not None and "nucleotide" in (e.poly.type or "")
    }


def _polymer_key(residue: gemmi.Residue) -> tuple:
    """(chain, auth seq, label seq, comp) of a polymer residue."""

    return (residue.subchain, residue.seqid.num, residue.label_seq, residue.name)


def _handle_missing_atoms(
    st: gemmi.Structure,
    rules,
    diagnostics: DiagnosticBundle,
    entry_id: str,
    entities: list[EntityRecord],
) -> None:
    """Flag/drop polymer residues of st (mutated) missing backbone atoms,
    per the missing_atoms rules."""

    strategy = rules.strategy
    if strategy in ("preserve", "impute"):
        return

    backbone_by_entity = _backbone_by_entity(entities)
    # Backbone names (by the key's first residue's entity) and those found,
    # per polymer residue key, in order of first appearance. find_atom
    # keeps the per-atom work in gemmi.
    backbone_by_key: dict[tuple, frozenset[str]] = {}
    present_by_key: dict[tuple, set[str]] = {}
    for _, residue in iter_residues(st):
        if residue.het_flag != "A":
            continue
        key = _polymer_key(residue)
        backbone = backbone_by_key.get(key)
        if backbone is None:
            backbone = backbone_by_key[key] = backbone_by_entity.get(
                residue.entity_id, _PROTEIN_BACKBONE
            )
            present_by_key[key] = set()
        present_by_key[key].update(
            name for name in backbone if residue.find_atom(name, "*") is not None
        )

    drop_residues: set[tuple] = set()
    for key, present in present_by_key.items():
        missing = backbone_by_key[key] - present
        if missing:
            asym_id, _auth_seq_id, seq_id, comp_id = key
            if rules.record_missingness:
                diagnostics.warnings.append(
                    Diagnostic(
                        code="MISSING_ATOMS",
                        severity="warning",
                        message=(
                            f"Residue {comp_id} {seq_id} in chain {asym_id} missing backbone atoms"
                        ),
                        entry_id=entry_id,
                        context={
                            "chain": asym_id,
                            "seq_id": seq_id,
                            "comp_id": comp_id,
                            "missing": sorted(missing),
                        },
                    )
                )
            if strategy == "drop_partial_residue":
                drop_residues.add(key)

    if drop_residues:
        remove_residues(
            st,
            lambda chain, residue: (
                residue.het_flag == "A" and _polymer_key(residue) in drop_residues
            ),
        )


def _handle_missing_residues(
    st: gemmi.Structure,
    rules,
    diagnostics: DiagnosticBundle,
    entry_id: str,
) -> None:
    """Flag/drop chain segments of st (mutated) with sequence gaps, per the
    missing_residues rules."""

    strategy = rules.strategy
    record = rules.record_gaps

    if strategy == "preserve" and not record:
        return

    # seq ids per chain, each once, in order of first appearance
    chain_seq_ids: dict[str, dict[int, None]] = defaultdict(dict)
    for _, residue in iter_residues(st):
        if residue.het_flag == "A" and residue.label_seq is not None:
            chain_seq_ids[residue.subchain][residue.label_seq] = None

    gap_chains: set[str] = set()
    for chain, seq_ids in chain_seq_ids.items():
        sorted_ids = sorted(seq_ids)
        for i in range(len(sorted_ids) - 1):
            if sorted_ids[i + 1] - sorted_ids[i] > 1:
                gap_chains.add(chain)
                if record:
                    diagnostics.warnings.append(
                        Diagnostic(
                            code="SEQUENCE_GAP",
                            severity="warning",
                            message=(
                                f"Sequence gap in chain {chain} between "
                                f"residues {sorted_ids[i]} and "
                                f"{sorted_ids[i + 1]}"
                            ),
                            entry_id=entry_id,
                            context={
                                "chain": chain,
                                "gap_start": sorted_ids[i],
                                "gap_end": sorted_ids[i + 1],
                            },
                        )
                    )

    if strategy == "drop_chain_segment" and gap_chains:
        remove_subchains(st, gap_chains)


def _handle_incomplete_chains(
    st: gemmi.Structure,
    asym_units: list[AsymRecord],
    rules,
) -> list[AsymRecord]:
    """Exclude or truncate chains of st (mutated) with non-contiguous
    residue numbering, per the rules."""

    strategy = rules.strategy
    if strategy == "preserve":
        return asym_units

    chain_seq_ids: dict[str, set[int]] = defaultdict(set)
    for _, residue in iter_residues(st):
        if residue.het_flag == "A" and residue.label_seq is not None:
            chain_seq_ids[residue.subchain].add(residue.label_seq)

    incomplete = {
        chain
        for chain, seq_ids in chain_seq_ids.items()
        if max(seq_ids) - min(seq_ids) + 1 > len(seq_ids)
    }

    if strategy == "exclude":
        keep = {a.id for a in asym_units} - incomplete
        remove_residues(st, lambda chain, residue: residue.subchain not in keep)
        return [a for a in asym_units if a.id in keep]

    # truncate_to_complete_regions: keep longest contiguous run per
    # incomplete chain
    keep_ids = {chain: _longest_run(chain_seq_ids[chain]) for chain in incomplete}
    remove_residues(
        st,
        lambda chain, residue: (
            residue.subchain in incomplete and residue.label_seq not in keep_ids[residue.subchain]
        ),
    )
    return asym_units


def _drop_emptied_records(
    st: gemmi.Structure,
    asym_units: list[AsymRecord],
    entities: list[EntityRecord],
    diagnostics: DiagnosticBundle,
    entry_id: str,
) -> tuple[list[AsymRecord], list[EntityRecord]]:
    """asym_units and entities without the ones no atom of st refers to any
    more, with a CHAIN_EMPTIED warning per dropped asym unit."""

    residues = [residue for _, residue in iter_residues(st) if len(residue)]
    asym_ids = {residue.subchain for residue in residues}
    entity_ids = {residue.entity_id for residue in residues}
    entity_type = {e.id: e.type for e in entities}
    for u in asym_units:
        if u.id not in asym_ids:
            diagnostics.warnings.append(
                Diagnostic(
                    code="CHAIN_EMPTIED",
                    severity="warning",
                    message=f"Every atom of asym {u.id} was removed",
                    entry_id=entry_id,
                    context={
                        "asym_id": u.id,
                        "entity_id": u.entity_id,
                        "entity_type": entity_type.get(u.entity_id),
                    },
                )
            )
    return (
        [u for u in asym_units if u.id in asym_ids],
        [e for e in entities if e.id in entity_ids],
    )


def _longest_run(seq_ids: set[int]) -> set[int]:
    """Longest run of consecutive numbers in seq_ids (the first one on a
    tie)."""

    s = sorted(seq_ids)
    best: list[int] = []
    run: list[int] = [s[0]]
    for prev, cur in zip(s, s[1:]):
        if cur == prev + 1:
            run.append(cur)
        else:
            if len(run) > len(best):
                best = run
            run = [cur]
    return set(run if len(run) > len(best) else best)
