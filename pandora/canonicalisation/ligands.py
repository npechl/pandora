from __future__ import annotations

import re

import gemmi

from pandora._gemmi import remove_residues
from pandora.schemas.canonicalisation import LigandRules
from pandora.schemas.common import Diagnostic, DiagnosticBundle
from pandora.schemas.structure import (
    AsymRecord,
    EntityRecord,
    Structure,
)


def _keep(entity_type: str, description: str, rules: LigandRules) -> bool:
    """Whether an asym unit of this entity type and (upper-cased)
    description is kept under the ligand rules."""

    if entity_type == "polymer":
        return True
    if rules.strategy == "annotate_only":
        return False
    if entity_type == "water":
        return rules.keep_waters
    # PDB names ions "<ELEMENT/ANION> ION" (ZINC ION, SULFATE ION).
    # Whole-word match only: "PHOSPHATE" alone would also catch
    # GMP/ATP/NADP, and "ION" as a substring catches glutathione.
    if "ION" in re.findall(r"[A-Z0-9]+", description):
        return rules.keep_ions
    return rules.keep_nonpolymer_ligands


def filter_ligands(
    structure: Structure,
    rules: LigandRules,
    diagnostics: DiagnosticBundle,
) -> Structure:
    """Filter non-polymer ligands/waters/ions out of a structure per the
    ligand rules.

    Categorizes each non-polymer asym unit as water, ion (by keyword
    match on the entity description), or other non-polymer ligand, and
    keeps or drops it according to `rules.keep_waters`/`keep_ions`/
    `keep_nonpolymer_ligands`. With `rules.strategy="annotate_only"`,
    every non-polymer asym unit is dropped (but recorded as a
    diagnostic) rather than selectively kept. The input is not changed.

    Args:
        structure: The structure to filter. Its entities classify each
            asym unit's entity type and description.
        rules: The `LigandRules` governing which categories are kept.
            No-op unless `rules.strategy` is "filter" or "annotate_only".
        diagnostics: Bundle to append a warning to for each asym unit
            excluded under `annotate_only`.

    Returns:
        A new `Structure` whose atoms and `asym_units` lack the excluded
        ligands; polymer chains are always kept. Other records (entities,
        bonds, raw categories) are left as they are.
    """

    st = structure.gemmi_structure.clone()
    asym_units = _filter_ligands(
        st,
        list(structure.asym_units),
        structure.entities,
        rules,
        diagnostics,
        structure.entry_id,
    )
    return structure.model_copy(update={"gemmi_structure": st, "asym_units": asym_units})


def _filter_ligands(
    st: gemmi.Structure,
    asym_units: list[AsymRecord],
    entities: list[EntityRecord],
    rules: LigandRules,
    diagnostics: DiagnosticBundle,
    entry_id: str,
) -> list[AsymRecord]:
    """Remove the excluded ligand chains from st (mutated); return the kept
    asym_units."""

    if rules.strategy not in ("filter", "annotate_only"):
        return asym_units

    entity_type: dict[str, str] = {e.id: e.type for e in entities}
    entity_desc: dict[str, str] = {e.id: (e.pdbx_description or "").upper() for e in entities}
    asym_entity: dict[str, str] = {a.id: a.entity_id for a in asym_units}

    keep = {
        a.id
        for a in asym_units
        if asym_entity.get(a.id) is None
        or _keep(
            entity_type.get(asym_entity[a.id], "polymer"),
            entity_desc.get(asym_entity[a.id], ""),
            rules,
        )
    }

    if rules.strategy == "annotate_only":
        for a in asym_units:
            if a.id in keep:
                continue
            eid = asym_entity.get(a.id)
            diagnostics.warnings.append(
                Diagnostic(
                    code="LIGAND_ANNOTATED_ONLY",
                    severity="warning",
                    message=(
                        f"Ligand in asym {a.id} excluded from canonical "
                        "structure (ligand_rules.strategy=annotate_only)"
                    ),
                    entry_id=entry_id,
                    context={
                        "asym_id": a.id,
                        "entity_id": eid,
                        "entity_type": entity_type.get(eid, "polymer"),
                        "description": entity_desc.get(eid, ""),
                    },
                )
            )

    remove_residues(st, lambda chain, residue: residue.subchain not in keep)
    return [a for a in asym_units if a.id in keep]
