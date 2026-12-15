from __future__ import annotations

from collections import defaultdict

import gemmi

from pandora._gemmi import atom_count, ins_code, iter_residues
from pandora.schemas.common import Diagnostic, DiagnosticBundle
from pandora.schemas.structure import AsymRecord


def _validate(
    st: gemmi.Structure,
    asym_units: list[AsymRecord],
    rules,
    diagnostics: DiagnosticBundle,
    entry_id: str,
) -> str:
    """Check for chain-id/residue-number collisions and compute a
    "failed"/"warning"/"success" status per validation_rules."""

    chain_ids = [a.id for a in asym_units]
    if len(chain_ids) != len(set(chain_ids)):
        diagnostics.errors.append(
            Diagnostic(
                code="CANONICAL_CHAIN_ID_COLLISION",
                severity="error",
                message="Duplicate canonical chain IDs",
                entry_id=entry_id,
            )
        )

    if atom_count(st) == 0:
        diagnostics.errors.append(
            Diagnostic(
                code="NO_ATOMS_LEFT",
                severity="error",
                message="Canonicalisation removed every atom",
                entry_id=entry_id,
            )
        )

    _check_residue_collisions(st, diagnostics, entry_id)
    _check_records_agree(st, asym_units, diagnostics, entry_id)

    if rules.strictness == "strict":
        for w in list(diagnostics.warnings):
            diagnostics.errors.append(w.model_copy(update={"severity": "error"}))

    has_errors = bool(diagnostics.errors)
    has_warnings = bool(diagnostics.warnings)

    if has_errors and rules.fail_on_unresolved_issues:
        return "failed"
    if rules.warnings_as_errors and has_warnings:
        return "failed"
    if has_errors or has_warnings:
        return "warning"
    return "success"


def _check_residue_collisions(
    st: gemmi.Structure,
    diagnostics: DiagnosticBundle,
    entry_id: str,
) -> None:
    """Add an error to diagnostics for each residue-number collision."""

    # A collision is two *different* residues (distinct comp_id) sharing
    # a (seq_id, ins_code) slot in the same chain — not merely a residue
    # having more than one atom, which is the normal case.
    chain_res_comp: dict[str, dict[tuple, str]] = defaultdict(dict)
    flagged: set[tuple[str, tuple]] = set()
    for _, residue in iter_residues(st):
        if residue.het_flag != "A" or residue.label_seq is None or len(residue) == 0:
            continue
        chain_id, comp_id = residue.subchain, residue.name
        rk = (residue.label_seq, ins_code(residue))
        seen = chain_res_comp[chain_id]
        prior_comp_id = seen.get(rk)
        if prior_comp_id is None:
            seen[rk] = comp_id
        elif prior_comp_id != comp_id and (chain_id, rk) not in flagged:
            flagged.add((chain_id, rk))
            diagnostics.errors.append(
                Diagnostic(
                    code="RESIDUE_NUMBER_COLLISION",
                    severity="error",
                    message=(
                        f"Residue number collision in chain "
                        f"{chain_id} at seq_id "
                        f"{residue.label_seq}: {prior_comp_id} vs "
                        f"{comp_id}"
                    ),
                    entry_id=entry_id,
                )
            )


def _check_records_agree(
    st: gemmi.Structure,
    asym_units: list[AsymRecord],
    diagnostics: DiagnosticBundle,
    entry_id: str,
) -> None:
    """Add an error for each subchain whose residues have no asym unit or a
    different entity than their asym unit."""

    entity_of = {a.id: a.entity_id for a in asym_units}
    flagged: set[str] = set()
    for _, residue in iter_residues(st):
        subchain = residue.subchain
        if subchain in flagged or len(residue) == 0:
            continue
        if subchain not in entity_of:
            problem = "has no asym unit"
        elif residue.entity_id != entity_of[subchain]:
            problem = f"has entity {residue.entity_id!r}, its asym unit {entity_of[subchain]!r}"
        else:
            continue
        flagged.add(subchain)
        diagnostics.errors.append(
            Diagnostic(
                code="RECORD_MISMATCH",
                severity="error",
                message=f"Residues of subchain {subchain} {problem}",
                entry_id=entry_id,
            )
        )
