import shutil
from pathlib import Path

import gemmi
import pytest

from pandora.canonicalisation import chain_copy_records, estimate_atom_count
from pandora.canonicalisation.altlocs import _resolve_altlocs
from pandora.canonicalisation.assemblies import (
    _normalize_assemblies,
    _select_biological_assembly,
)
from pandora.canonicalisation.canonicalise import canonicalise_structure
from pandora.canonicalisation.chain_ids import (
    _apply_chain_map,
    _normalize_chain_ids,
)
from pandora.canonicalisation.entities import _normalize_entities
from pandora.canonicalisation.ligands import filter_ligands
from pandora.canonicalisation.missing_data import (
    _drop_emptied_records,
    _handle_incomplete_chains,
    _handle_missing_atoms,
    _handle_missing_residues,
)
from pandora.canonicalisation.modified_residues import _map_modified_residues
from pandora.canonicalisation.residues import _normalize_residue_numbering
from pandora.canonicalisation.validation import _validate
from pandora.parsing import mmcif_to_structure
from pandora.schemas._gemmi_atoms import atoms_from_gemmi, gemmi_from_atoms
from pandora.schemas.canonicalisation import (
    AltlocRules,
    AssemblyChainCopy,
    AssemblyRules,
    ChainIdRules,
    EntityRules,
    IdentifierRules,
    IncompleteChainRules,
    LigandRules,
    MissingAtomsRules,
    MissingDataRules,
    MissingResiduesRules,
    ModifiedResidueRules,
    ResidueNumberingRules,
    ValidationRules,
    canonicalisationPolicy,
)
from pandora.schemas.common import Diagnostic, DiagnosticBundle
from pandora.schemas.structure import (
    AsymRecord,
    AtomSiteRecord,
    ConfRecord,
    ConnPartner,
    ConnRecord,
    EntityPolyRecord,
    EntityRecord,
    EntryRecord,
    SheetStrandRecord,
    SSRecord,
    Structure,
)

MMCIF_PATH = Path(__file__).parent.parent / "datasets" / "dev" / "mmcif" / "ay" / "1ayi.cif"


def _atom(
    *,
    group_PDB="ATOM",
    id=1,
    label_asym_id="A",
    label_seq_id=1,
    label_comp_id="ALA",
    label_alt_id=None,
    auth_seq_id="1",
    ins_code=None,
    entity_id="1",
    atom_id="CA",
    occupancy=1.0,
    b_iso=20.0,
    x=0.0,
    y=0.0,
    z=0.0,
) -> AtomSiteRecord:
    return AtomSiteRecord(
        group_PDB=group_PDB,
        id=id,
        type_symbol="C",
        label_atom_id=atom_id,
        label_alt_id=label_alt_id,
        label_comp_id=label_comp_id,
        label_asym_id=label_asym_id,
        label_entity_id=entity_id,
        label_seq_id=label_seq_id,
        pdbx_PDB_ins_code=ins_code,
        Cartn_x=x,
        Cartn_y=y,
        Cartn_z=z,
        occupancy=occupancy,
        B_iso_or_equiv=b_iso,
        auth_seq_id=auth_seq_id,
        auth_comp_id=label_comp_id,
        auth_asym_id=label_asym_id,
        auth_atom_id=atom_id,
    )


# chain_ids -------------------------------------------------------------


def test_normalize_chain_ids_remap_assigns_sequential_letters():
    asym_units = [
        AsymRecord(id="C", entity_id="1", auth_id="C"),
        AsymRecord(id="A", entity_id="2", auth_id="A"),
    ]
    chain_map, mapping = _normalize_chain_ids(asym_units, "remap", record=True)

    assert chain_map == {"C": "A", "A": "B"}
    assert [item.canonical_chain_id for item in mapping.items] == ["A", "B"]


def test_normalize_chain_ids_remap_continues_past_two_letters():
    asym_units = [AsymRecord(id=f"X{i}", entity_id="1") for i in range(26 + 26**2 + 2)]
    chain_map, _ = _normalize_chain_ids(asym_units, "remap", record=False)

    ids = list(chain_map.values())
    assert len(set(ids)) == len(ids)
    assert ids[26 + 26**2 - 1 :] == ["ZZ", "AAA", "AAB"]


def test_apply_chain_map_updates_atoms_and_asyms():
    atoms = [_atom(label_asym_id="C")]
    asym_units = [AsymRecord(id="C", entity_id="1", auth_id="C")]
    structure, _, _ = mmcif_to_structure(str(MMCIF_PATH))
    structure = structure.model_copy(
        update={
            "gemmi_structure": gemmi_from_atoms(atoms, structure.entry_id),
            "asym_units": asym_units,
        }
    )

    st = gemmi_from_atoms(atoms, "test")
    new_asyms, _ = _apply_chain_map(st, asym_units, structure, {"C": "A"})
    new_atoms = atoms_from_gemmi(st)

    assert new_atoms[0].label_asym_id == "A"
    assert new_asyms[0].id == "A"


# residues ----------------------------------------------------------------


def test_renumber_gives_each_distinct_residue_sequential_ids():
    atoms = [
        _atom(id=1, label_seq_id=5, auth_seq_id="5", atom_id="N"),
        _atom(id=2, label_seq_id=5, auth_seq_id="5", atom_id="CA"),
        _atom(id=3, label_seq_id=9, auth_seq_id="9", atom_id="N"),
    ]
    st = gemmi_from_atoms(atoms, "test")
    mapping = _normalize_residue_numbering(
        st, {}, "renumber", preserve_insertion_codes=True, record=True
    )
    result = atoms_from_gemmi(st)

    assert [a.label_seq_id for a in result] == [1, 1, 2]
    assert len(mapping.items) == 2


def test_use_auth_seq_takes_auth_number_and_drops_insertion_code():
    # Residue 42A: auth number 42, insertion code A.
    atoms = [_atom(label_seq_id=1, auth_seq_id="42", ins_code="A")]
    st = gemmi_from_atoms(atoms, "test")
    _normalize_residue_numbering(
        st, {}, "use_auth_seq", preserve_insertion_codes=False, record=False
    )
    result = atoms_from_gemmi(st)

    assert result[0].label_seq_id == 42
    assert result[0].pdbx_PDB_ins_code is None


def test_renumbering_leaves_ligands_without_seq_id():
    structure = _load("10tm")  # CLR ligands have no label_seq_id
    ligand_ids = {
        a.id for a in atoms_from_gemmi(structure.gemmi_structure) if a.label_seq_id is None
    }
    assert ligand_ids
    for strategy in ("renumber", "use_auth_seq"):
        st = structure.gemmi_structure.clone()
        mapping = _normalize_residue_numbering(st, {}, strategy, True, record=True)
        result = atoms_from_gemmi(st)
        assert {a.id for a in result if a.label_seq_id is None} == ligand_ids
        assert all(i.original_seq_id is not None for i in mapping.items)


def test_preserve_drops_insertion_codes_when_not_requested():
    atoms = [_atom(ins_code="A")]
    st = gemmi_from_atoms(atoms, "test")
    _normalize_residue_numbering(st, {}, "preserve", preserve_insertion_codes=False, record=False)
    result = atoms_from_gemmi(st)

    assert result[0].pdbx_PDB_ins_code is None


# altlocs -------------------------------------------------------------------


def test_select_best_occupancy_keeps_higher_occupancy_atom():
    atoms = [
        _atom(id=1, label_alt_id="A", occupancy=0.4, atom_id="CA"),
        _atom(id=2, label_alt_id="B", occupancy=0.6, atom_id="CA"),
    ]
    rules = AltlocRules(strategy="select_best_occupancy")

    st = gemmi_from_atoms(atoms, "test")
    mapping = _resolve_altlocs(st, rules)
    result = atoms_from_gemmi(st)

    assert len(result) == 1
    assert result[0].id == 2
    assert result[0].label_alt_id is None
    assert mapping.items[0].selected_altloc == "B"


def test_altloc_resolution_does_not_merge_distinct_hetatm_residues():
    # Two separate waters: both HETATM, both label_seq_id=None (the field
    # is only populated for polymer atoms), disambiguated only by
    # auth_seq_id. Regression for a bug where these collapsed into one
    # altloc group.
    atoms = [
        _atom(
            id=1,
            group_PDB="HETATM",
            label_asym_id="B",
            label_seq_id=None,
            label_comp_id="HOH",
            auth_seq_id="101",
            label_alt_id="A",
            occupancy=0.5,
        ),
        _atom(
            id=2,
            group_PDB="HETATM",
            label_asym_id="B",
            label_seq_id=None,
            label_comp_id="HOH",
            auth_seq_id="101",
            label_alt_id="B",
            occupancy=0.5,
        ),
        _atom(
            id=3,
            group_PDB="HETATM",
            label_asym_id="B",
            label_seq_id=None,
            label_comp_id="HOH",
            auth_seq_id="102",
            label_alt_id="A",
            occupancy=1.0,
        ),
    ]
    rules = AltlocRules(strategy="select_best_occupancy")

    st = gemmi_from_atoms(atoms, "test")
    _resolve_altlocs(st, rules)
    result = atoms_from_gemmi(st)

    assert {a.auth_seq_id for a in result} == {"101", "102"}
    assert len(result) == 2


def test_altloc_resolution_picks_a_winner_for_compositional_disorder():
    # mmCIF also uses label_alt_id for *compositional* disorder: two
    # different residue identities modeled at the same physical site
    # (real example: PDB 1AL4, altloc A = FVA, altloc B = QIL at chain A
    # seq_id 1). Grouping by (chain, auth_seq_id, label_seq_id, comp_id)
    # would treat these as two unrelated single-altloc residues, leave
    # both in the output, and produce an unresolved residue-number
    # collision downstream even though the file already resolved it via
    # label_alt_id.
    atoms = [
        _atom(
            id=1,
            label_seq_id=1,
            label_comp_id="FVA",
            label_alt_id="A",
            occupancy=0.7,
            atom_id="CA",
        ),
        _atom(
            id=2,
            label_seq_id=1,
            label_comp_id="QIL",
            label_alt_id="B",
            occupancy=0.3,
            atom_id="CA",
        ),
    ]
    rules = AltlocRules(strategy="select_best_occupancy")

    st = gemmi_from_atoms(atoms, "test")
    mapping = _resolve_altlocs(st, rules)
    result = atoms_from_gemmi(st)

    assert len(result) == 1
    assert result[0].label_comp_id == "FVA"
    assert result[0].label_alt_id is None
    assert mapping.items[0].residue_id == "1:FVA"
    assert mapping.items[0].available_altlocs == ["A", "B"]


# missing_data ----------------------------------------------------------


def test_drop_partial_residue_removes_residue_missing_backbone_atoms():
    atoms = [
        _atom(id=1, label_seq_id=1, atom_id="N"),
        _atom(id=2, label_seq_id=1, atom_id="CA"),
        # residue 1 is missing C/O -> dropped
        _atom(id=3, label_seq_id=2, atom_id="N"),
        _atom(id=4, label_seq_id=2, atom_id="CA"),
        _atom(id=5, label_seq_id=2, atom_id="C"),
        _atom(id=6, label_seq_id=2, atom_id="O"),
    ]
    diagnostics = DiagnosticBundle()
    rules = MissingAtomsRules(strategy="drop_partial_residue")

    st = gemmi_from_atoms(atoms, "test")
    _handle_missing_atoms(st, rules, diagnostics, "test", [])
    result = atoms_from_gemmi(st)

    assert {a.label_seq_id for a in result} == {2}
    assert diagnostics.warnings


def test_missing_atoms_does_not_collide_distinct_hetatm_residues():
    # Two waters sharing label_seq_id=None must not be treated as the
    # same residue when checking for missing backbone atoms.
    atoms = [
        _atom(
            id=1,
            group_PDB="HETATM",
            label_seq_id=None,
            label_comp_id="HOH",
            auth_seq_id="101",
            atom_id="O",
        ),
        _atom(
            id=2,
            group_PDB="HETATM",
            label_seq_id=None,
            label_comp_id="HOH",
            auth_seq_id="102",
            atom_id="O",
        ),
    ]
    diagnostics = DiagnosticBundle()
    rules = MissingAtomsRules(strategy="drop_partial_residue")

    st = gemmi_from_atoms(atoms, "test")
    _handle_missing_atoms(st, rules, diagnostics, "test", [])
    result = atoms_from_gemmi(st)

    # Neither is a polymer ATOM record, so nothing should be dropped or
    # flagged regardless of grouping.
    assert len(result) == 2
    assert not diagnostics.warnings


def test_drop_chain_segment_removes_chain_with_a_gap():
    atoms = [
        _atom(id=1, label_asym_id="A", label_seq_id=1),
        _atom(id=2, label_asym_id="A", label_seq_id=3),  # gap at 2
        _atom(id=3, label_asym_id="B", label_seq_id=1),
        _atom(id=4, label_asym_id="B", label_seq_id=2),
    ]
    diagnostics = DiagnosticBundle()
    rules = MissingResiduesRules(strategy="drop_chain_segment")

    st = gemmi_from_atoms(atoms, "test")
    _handle_missing_residues(st, rules, diagnostics, "test")
    result = atoms_from_gemmi(st)

    assert {a.label_asym_id for a in result} == {"B"}


def test_incomplete_chains_truncate_keeps_longest_contiguous_run():
    atoms = [
        _atom(id=1, label_asym_id="A", label_seq_id=1),
        _atom(id=2, label_asym_id="A", label_seq_id=2),
        _atom(id=3, label_asym_id="A", label_seq_id=5),
        _atom(id=4, label_asym_id="A", label_seq_id=6),
        _atom(id=5, label_asym_id="A", label_seq_id=7),
    ]
    asym_units = [AsymRecord(id="A", entity_id="1")]
    rules = IncompleteChainRules(strategy="truncate_to_complete_regions")

    st = gemmi_from_atoms(atoms, "test")
    _handle_incomplete_chains(st, asym_units, rules)
    result = atoms_from_gemmi(st)

    assert {a.label_seq_id for a in result} == {5, 6, 7}


def test_drop_emptied_records_reports_emptied_chains():
    atoms = [_atom(label_asym_id="A", entity_id="1")]
    asym_units = [
        AsymRecord(id="A", entity_id="1"),
        AsymRecord(id="B", entity_id="2"),
    ]
    entities = [
        EntityRecord(id="1", type="polymer"),
        EntityRecord(id="2", type="polymer"),
    ]
    diagnostics = DiagnosticBundle()

    kept_asyms, kept_entities = _drop_emptied_records(
        gemmi_from_atoms(atoms, "TEST"), asym_units, entities, diagnostics, "TEST"
    )

    assert [u.id for u in kept_asyms] == ["A"]
    assert [e.id for e in kept_entities] == ["1"]
    [warning] = diagnostics.warnings
    assert warning.code == "CHAIN_EMPTIED"
    assert warning.context["asym_id"] == "B"


@pytest.mark.parametrize(
    ("entry_id", "policy_update"),
    [
        (
            "1p58",
            {
                "missing_data_rules": MissingDataRules(
                    missing_atoms=MissingAtomsRules(strategy="drop_partial_residue")
                )
            },
        ),
        (
            "1ayi",
            {
                "ligand_rules": LigandRules(
                    strategy="filter",
                    keep_waters=False,
                    keep_ions=False,
                    keep_nonpolymer_ligands=False,
                )
            },
        ),
    ],
)
def test_canonicalise_structure_drops_asyms_and_entities_without_atoms(entry_id, policy_update):
    structure, _, _ = mmcif_to_structure(str(MMCIF_DIR / entry_id[1:3] / f"{entry_id}.cif"))
    # Lenient: 1p58 loses every atom, which fails validation (#124).
    policy = _lenient_policy(**policy_update)

    canonical, _, _ = canonicalise_structure(structure, policy)

    assert len(canonical.entities) < len(structure.entities)
    assert {u.id for u in canonical.asym_units} == {
        a.label_asym_id for a in atoms_from_gemmi(canonical.gemmi_structure)
    }
    assert {e.id for e in canonical.entities} == {
        a.label_entity_id for a in atoms_from_gemmi(canonical.gemmi_structure)
    }


# validation --------------------------------------------------------------

_ASYM_A = [AsymRecord(id="A", entity_id="1")]


def test_validate_does_not_flag_a_normal_multi_atom_residue():
    atoms = [
        _atom(id=1, label_seq_id=1, label_comp_id="ALA", atom_id="N"),
        _atom(id=2, label_seq_id=1, label_comp_id="ALA", atom_id="CA"),
    ]
    diagnostics = DiagnosticBundle()

    status = _validate(
        gemmi_from_atoms(atoms, "test"), _ASYM_A, ValidationRules(), diagnostics, "test"
    )

    assert status == "success"
    assert not diagnostics.errors


def test_validate_flags_a_genuine_residue_number_collision_once():
    atoms = [
        _atom(id=1, label_seq_id=1, label_comp_id="ALA", atom_id="N"),
        _atom(id=2, label_seq_id=1, label_comp_id="ALA", atom_id="CA"),
        # Same seq_id, different residue identity -> collision.
        _atom(id=3, label_seq_id=1, label_comp_id="GLY", atom_id="N"),
        _atom(id=4, label_seq_id=1, label_comp_id="GLY", atom_id="CA"),
    ]
    diagnostics = DiagnosticBundle()
    rules = ValidationRules(fail_on_unresolved_issues=False)

    status = _validate(gemmi_from_atoms(atoms, "test"), _ASYM_A, rules, diagnostics, "test")

    assert status == "warning"
    assert len(diagnostics.errors) == 1
    assert diagnostics.errors[0].code == "RESIDUE_NUMBER_COLLISION"


def test_validate_fails_when_fail_on_unresolved_issues():
    atoms = [
        _atom(id=1, label_seq_id=1, label_comp_id="ALA"),
        _atom(id=2, label_seq_id=1, label_comp_id="GLY"),
    ]
    diagnostics = DiagnosticBundle()
    rules = ValidationRules(fail_on_unresolved_issues=True)

    status = _validate(gemmi_from_atoms(atoms, "test"), [], rules, diagnostics, "test")

    assert status == "failed"


def test_validate_flags_residues_that_disagree_with_asym_units():
    # Residue in a subchain with no asym unit, and one whose entity differs
    # from its asym unit's: the gemmi residues and the records disagree.
    atoms = [
        _atom(id=1, label_seq_id=1, label_asym_id="A", entity_id="1"),
        _atom(id=2, label_seq_id=1, label_asym_id="B", entity_id="1"),
        _atom(id=3, label_seq_id=1, label_asym_id="C", entity_id="1"),
    ]
    asyms = [AsymRecord(id="A", entity_id="1"), AsymRecord(id="C", entity_id="2")]
    diagnostics = DiagnosticBundle()
    rules = ValidationRules(fail_on_unresolved_issues=False)

    _validate(gemmi_from_atoms(atoms, "test"), asyms, rules, diagnostics, "test")

    mismatches = [e for e in diagnostics.errors if e.code == "RECORD_MISMATCH"]
    assert len(mismatches) == 2
    assert "B" in mismatches[0].message
    assert "C" in mismatches[1].message


def test_validate_strict_promotes_warnings_to_errors():
    diagnostics = DiagnosticBundle()
    diagnostics.warnings.append(Diagnostic(code="SOME_WARNING", severity="warning", message="x"))
    rules = ValidationRules(strictness="strict", fail_on_unresolved_issues=True)

    status = _validate(gemmi_from_atoms([], "test"), [], rules, diagnostics, "test")

    assert status == "failed"
    assert any(e.code == "SOME_WARNING" for e in diagnostics.errors)


# entities ------------------------------------------------------------------


def test_merge_equivalent_entities_by_canonical_sequence():
    entities = [
        EntityRecord(
            id="1",
            type="polymer",
            poly=EntityPolyRecord(pdbx_seq_one_letter_code_can="ACDE"),
        ),
        EntityRecord(
            id="2",
            type="polymer",
            poly=EntityPolyRecord(pdbx_seq_one_letter_code_can="ACDE"),
        ),
    ]
    asym_units = [
        AsymRecord(id="A", entity_id="1"),
        AsymRecord(id="B", entity_id="2"),
    ]
    atoms = [
        _atom(id=1, label_asym_id="A", entity_id="1"),
        _atom(id=2, label_asym_id="B", entity_id="2"),
    ]
    rules = EntityRules(strategy="merge_equivalent_entities")

    st = gemmi_from_atoms(atoms, "test")
    new_entities, new_asyms, mapping, _ = _normalize_entities(
        entities, asym_units, st, rules, record=True
    )
    new_atoms = atoms_from_gemmi(st)

    assert len(new_entities) == 1
    assert {a.entity_id for a in new_asyms} == {new_entities[0].id}
    assert {a.label_entity_id for a in new_atoms} == {new_entities[0].id}
    assert sorted(mapping.items[0].original_entity_ids) == ["1", "2"]


# ligands ---------------------------------------------------------------


def testfilter_ligands_drops_waters_when_keep_waters_false():
    entities = [
        EntityRecord(id="1", type="polymer"),
        EntityRecord(id="2", type="water"),
    ]
    asym_units = [
        AsymRecord(id="A", entity_id="1"),
        AsymRecord(id="B", entity_id="2"),
    ]
    atoms = [
        _atom(id=1, label_asym_id="A", entity_id="1"),
        _atom(
            id=2,
            group_PDB="HETATM",
            label_asym_id="B",
            entity_id="2",
            label_seq_id=None,
            label_comp_id="HOH",
        ),
    ]
    rules = LigandRules(strategy="filter", keep_waters=False)
    diagnostics = DiagnosticBundle()

    structure = Structure(
        entry_id="test",
        entry=EntryRecord(id="test"),
        entities=entities,
        asym_units=asym_units,
        atoms=atoms,
    )
    filtered = filter_ligands(structure, rules, diagnostics)
    new_atoms, new_asyms = atoms_from_gemmi(filtered.gemmi_structure), filtered.asym_units

    assert {a.label_asym_id for a in new_atoms} == {"A"}
    assert {a.id for a in new_asyms} == {"A"}


def testfilter_ligands_annotate_only_removes_but_records_diagnostic():
    entities = [
        EntityRecord(id="1", type="polymer"),
        EntityRecord(id="2", type="non-polymer", pdbx_description="ZINC ION"),
    ]
    asym_units = [
        AsymRecord(id="A", entity_id="1"),
        AsymRecord(id="B", entity_id="2"),
    ]
    atoms = [
        _atom(id=1, label_asym_id="A", entity_id="1"),
        _atom(
            id=2,
            group_PDB="HETATM",
            label_asym_id="B",
            entity_id="2",
            label_seq_id=None,
            label_comp_id="ZN",
        ),
    ]
    rules = LigandRules(strategy="annotate_only")
    diagnostics = DiagnosticBundle()

    structure = Structure(
        entry_id="test",
        entry=EntryRecord(id="test"),
        entities=entities,
        asym_units=asym_units,
        atoms=atoms,
    )
    new_atoms = atoms_from_gemmi(filter_ligands(structure, rules, diagnostics).gemmi_structure)

    assert {a.label_asym_id for a in new_atoms} == {"A"}
    assert diagnostics.warnings[0].code == "LIGAND_ANNOTATED_ONLY"


# assemblies --------------------------------------------------------------


def test_select_first_assembly_keeps_only_the_first():
    from pandora.schemas.structure import AssemblyRecord

    assemblies = [AssemblyRecord(id="1"), AssemblyRecord(id="2")]
    rules = AssemblyRules(strategy="select_first_assembly")
    diagnostics = DiagnosticBundle()

    st = gemmi_from_atoms([], "test")
    result, _, _, _, _ = _normalize_assemblies(
        assemblies,
        st,
        [],
        [],
        SSRecord(),
        rules,
        "preserve",
        False,
        diagnostics,
        "test",
    )

    assert [a.id for a in result] == ["1"]


def test_standardize_biological_assembly_noop_without_assemblies():
    rules = AssemblyRules(strategy="standardize_biological_assembly")
    diagnostics = DiagnosticBundle()
    atoms = [_atom(label_asym_id="A")]
    asym_units = [AsymRecord(id="A", entity_id="1")]

    st = gemmi_from_atoms(atoms, "test")
    result, new_asyms, new_conns, new_ss, _ = _normalize_assemblies(
        [],
        st,
        asym_units,
        [],
        SSRecord(),
        rules,
        "preserve",
        False,
        diagnostics,
        "test",
    )
    new_atoms = atoms_from_gemmi(st)

    assert result == []
    assert new_atoms == atoms
    assert new_asyms == asym_units
    assert new_conns == []
    assert new_ss == SSRecord()


def test_standardize_biological_assembly_identity_only_is_unchanged():
    from pandora.schemas.structure import (
        AssemblyGenRecord,
        AssemblyOperRecord,
        AssemblyRecord,
    )

    identity_op = AssemblyOperRecord(
        id="1",
        matrix=[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        vector=[0.0, 0.0, 0.0],
    )
    assemblies = [
        AssemblyRecord(
            id="1",
            author_determined=True,
            generators=[
                AssemblyGenRecord(assembly_id="1", oper_expression="1", asym_id_list=["A"])
            ],
            operators=[identity_op],
        )
    ]
    atoms = [_atom(label_asym_id="A")]
    asym_units = [AsymRecord(id="A", entity_id="1")]
    rules = AssemblyRules(strategy="standardize_biological_assembly")
    diagnostics = DiagnosticBundle()

    st = gemmi_from_atoms(atoms, "test")
    result, new_asyms, _, _, mapping = _normalize_assemblies(
        assemblies,
        st,
        asym_units,
        [],
        SSRecord(),
        rules,
        "preserve",
        True,
        diagnostics,
        "test",
    )
    new_atoms = atoms_from_gemmi(st)

    assert [a.label_asym_id for a in new_atoms] == ["A"]
    assert [a.id for a in new_asyms] == ["A"]
    assert result[0].generators == []
    assert mapping.items[0].chain_copies == []


def test_standardize_biological_assembly_expands_symmetry_copy():
    from pandora.schemas.structure import (
        AssemblyGenRecord,
        AssemblyOperRecord,
        AssemblyRecord,
    )

    translate_op = AssemblyOperRecord(
        id="2",
        matrix=[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        vector=[10.0, 0.0, 0.0],
    )
    assemblies = [
        AssemblyRecord(
            id="1",
            author_determined=True,
            oligomeric_count=1,
            generators=[
                AssemblyGenRecord(assembly_id="1", oper_expression="2", asym_id_list=["A"])
            ],
            operators=[translate_op],
        )
    ]
    atoms = [_atom(label_asym_id="A", x=1.0, y=2.0, z=3.0)]
    asym_units = [AsymRecord(id="A", entity_id="1")]
    rules = AssemblyRules(strategy="standardize_biological_assembly")
    diagnostics = DiagnosticBundle()

    st = gemmi_from_atoms(atoms, "test")
    result, new_asyms, _, _, mapping = _normalize_assemblies(
        assemblies,
        st,
        asym_units,
        [],
        SSRecord(),
        rules,
        "preserve",
        True,
        diagnostics,
        "test",
    )
    new_atoms = atoms_from_gemmi(st)

    # The generator lists A under operator 2 only, so the untransformed A
    # isn't part of the assembly.
    assert {a.label_asym_id for a in new_atoms} == {"A-2"}
    copy_atom = next(a for a in new_atoms if a.label_asym_id == "A-2")
    assert (copy_atom.Cartn_x, copy_atom.Cartn_y, copy_atom.Cartn_z) == (
        11.0,
        2.0,
        3.0,
    )
    assert {a.id for a in new_asyms} == {"A-2"}
    # The deposited count already describes the whole assembly.
    assert result[0].oligomeric_count == 1
    assert mapping.items[0].chain_copies == [
        AssemblyChainCopy(canonical_chain_id="A-2", source_chain_id="A", operator_id="2")
    ]


def _assembly_with_identity_and_copy(*, identity_chains, copied_chains):
    from pandora.schemas.structure import (
        AssemblyGenRecord,
        AssemblyOperRecord,
        AssemblyRecord,
    )

    identity_op = AssemblyOperRecord(
        id="1",
        matrix=[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        vector=[0.0, 0.0, 0.0],
    )
    translate_op = AssemblyOperRecord(
        id="2",
        matrix=[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        vector=[10.0, 0.0, 0.0],
    )
    return [
        AssemblyRecord(
            id="1",
            author_determined=True,
            generators=[
                AssemblyGenRecord(
                    assembly_id="1",
                    oper_expression="1",
                    asym_id_list=identity_chains,
                ),
                AssemblyGenRecord(
                    assembly_id="1",
                    oper_expression="2",
                    asym_id_list=copied_chains,
                ),
            ],
            operators=[identity_op, translate_op],
        )
    ]


def test_standardize_biological_assembly_drops_chains_outside_assembly():
    # B isn't in any generator: its atoms, asym unit, its connection to A
    # and its secondary structure all go.
    assemblies = _assembly_with_identity_and_copy(identity_chains=["A"], copied_chains=[])
    atoms = [
        _atom(label_asym_id="A", x=1.0, y=2.0, z=3.0),
        _atom(label_asym_id="B", id=2, x=4.0, y=5.0, z=6.0),
    ]
    asym_units = [
        AsymRecord(id="A", entity_id="1"),
        AsymRecord(id="B", entity_id="1"),
    ]
    conn = ConnRecord(
        id="disulf1",
        conn_type_id="disulf",
        ptnr1=ConnPartner(label_asym_id="A", label_comp_id="CYS"),
        ptnr2=ConnPartner(label_asym_id="B", label_comp_id="CYS"),
    )
    helix_b = ConfRecord(
        id="HELX_P1",
        conf_type_id="HELX_P",
        beg_label_asym_id="B",
        beg_label_seq_id=1,
        end_label_asym_id="B",
        end_label_seq_id=5,
    )

    st = gemmi_from_atoms(atoms, "test")
    _, new_asyms, new_conns, new_ss, _ = _normalize_assemblies(
        assemblies,
        st,
        asym_units,
        [conn],
        SSRecord(conf_records=[helix_b]),
        AssemblyRules(strategy="standardize_biological_assembly"),
        "preserve",
        True,
        DiagnosticBundle(),
        "test",
    )
    new_atoms = atoms_from_gemmi(st)

    assert [a.label_asym_id for a in new_atoms] == ["A"]
    assert [a.id for a in new_asyms] == ["A"]
    assert new_conns == []
    assert new_ss.conf_records == []
    assert atoms[1].label_asym_id == "B"  # input untouched


def test_standardize_biological_assembly_expands_intra_chain_connection():
    assemblies = _assembly_with_identity_and_copy(identity_chains=["A"], copied_chains=["A"])
    atoms = [_atom(label_asym_id="A", x=1.0, y=2.0, z=3.0)]
    asym_units = [AsymRecord(id="A", entity_id="1")]
    # a disulfide-style bond within chain A -- rigid-body copies of A
    # (i.e. A-2) preserve this bond exactly, so it should get duplicated.
    conn = ConnRecord(
        id="disulf1",
        conn_type_id="disulf",
        ptnr1=ConnPartner(label_asym_id="A", label_comp_id="CYS"),
        ptnr2=ConnPartner(label_asym_id="A", label_comp_id="CYS"),
        pdbx_dist_value=2.05,
    )
    rules = AssemblyRules(strategy="standardize_biological_assembly")
    diagnostics = DiagnosticBundle()

    st = gemmi_from_atoms(atoms, "test")
    _, _, new_conns, _, _ = _normalize_assemblies(
        assemblies,
        st,
        asym_units,
        [conn],
        SSRecord(),
        rules,
        "preserve",
        False,
        diagnostics,
        "test",
    )

    assert conn in new_conns  # original, untouched
    copy = next(c for c in new_conns if c is not conn)
    assert copy.ptnr1.label_asym_id == "A-2"
    assert copy.ptnr2.label_asym_id == "A-2"
    assert copy.pdbx_dist_value == 2.05  # rigid transform preserves distance


def test_standardize_biological_assembly_drops_inter_chain_connection_when_only_one_side_copied():
    # A and B are in the assembly at identity, but only A also gets a copy
    # under operator 2 -- an A-2 to B connection has no valid single-operator
    # remap and must not be fabricated.
    assemblies = _assembly_with_identity_and_copy(identity_chains=["A", "B"], copied_chains=["A"])
    atoms = [
        _atom(label_asym_id="A", x=1.0, y=2.0, z=3.0),
        _atom(label_asym_id="B", id=2, x=4.0, y=5.0, z=6.0),
    ]
    asym_units = [
        AsymRecord(id="A", entity_id="1"),
        AsymRecord(id="B", entity_id="2"),
    ]
    conn = ConnRecord(
        id="metalc1",
        conn_type_id="metalc",
        ptnr1=ConnPartner(label_asym_id="A", label_comp_id="CYS"),
        ptnr2=ConnPartner(label_asym_id="B", label_comp_id="ZN"),
    )
    rules = AssemblyRules(strategy="standardize_biological_assembly")
    diagnostics = DiagnosticBundle()

    st = gemmi_from_atoms(atoms, "test")
    _, _, new_conns, _, _ = _normalize_assemblies(
        assemblies,
        st,
        asym_units,
        [conn],
        SSRecord(),
        rules,
        "preserve",
        False,
        diagnostics,
        "test",
    )

    assert new_conns == [conn]  # no fabricated A-2 to B connection


def test_standardize_biological_assembly_expands_inter_chain_connection_when_both_sides_copied_together():
    # both A and B are copied under the same operator (listed together in
    # the same generator), so A-B's connection has a valid remap: A-2 with B-2.
    assemblies = _assembly_with_identity_and_copy(
        identity_chains=["A", "B"], copied_chains=["A", "B"]
    )
    atoms = [
        _atom(label_asym_id="A", x=1.0, y=2.0, z=3.0),
        _atom(label_asym_id="B", id=2, x=4.0, y=5.0, z=6.0),
    ]
    asym_units = [
        AsymRecord(id="A", entity_id="1"),
        AsymRecord(id="B", entity_id="2"),
    ]
    conn = ConnRecord(
        id="metalc1",
        conn_type_id="metalc",
        ptnr1=ConnPartner(label_asym_id="A", label_comp_id="CYS"),
        ptnr2=ConnPartner(label_asym_id="B", label_comp_id="ZN"),
    )
    rules = AssemblyRules(strategy="standardize_biological_assembly")
    diagnostics = DiagnosticBundle()

    st = gemmi_from_atoms(atoms, "test")
    _, _, new_conns, _, _ = _normalize_assemblies(
        assemblies,
        st,
        asym_units,
        [conn],
        SSRecord(),
        rules,
        "preserve",
        False,
        diagnostics,
        "test",
    )

    copy = next(c for c in new_conns if c is not conn)
    assert copy.ptnr1.label_asym_id == "A-2"
    assert copy.ptnr2.label_asym_id == "B-2"


def test_standardize_biological_assembly_expands_secondary_structure():
    assemblies = _assembly_with_identity_and_copy(identity_chains=["A"], copied_chains=["A"])
    atoms = [_atom(label_asym_id="A", x=1.0, y=2.0, z=3.0)]
    asym_units = [AsymRecord(id="A", entity_id="1")]
    helix = ConfRecord(
        id="H1",
        conf_type_id="HELX_P",
        beg_label_asym_id="A",
        beg_label_seq_id=1,
        end_label_asym_id="A",
        end_label_seq_id=10,
    )
    strand = SheetStrandRecord(
        sheet_id="S1",
        id="1",
        beg_label_asym_id="A",
        beg_label_seq_id=20,
        end_label_asym_id="A",
        end_label_seq_id=25,
    )
    ss = SSRecord(conf_records=[helix], sheet_strands=[strand])
    rules = AssemblyRules(strategy="standardize_biological_assembly")
    diagnostics = DiagnosticBundle()

    st = gemmi_from_atoms(atoms, "test")
    _, _, _, new_ss, _ = _normalize_assemblies(
        assemblies,
        st,
        asym_units,
        [],
        ss,
        rules,
        "preserve",
        False,
        diagnostics,
        "test",
    )

    assert helix in new_ss.conf_records
    helix_copy = next(c for c in new_ss.conf_records if c is not helix)
    assert helix_copy.beg_label_asym_id == "A-2"
    assert helix_copy.end_label_asym_id == "A-2"
    assert helix_copy.beg_label_seq_id == 1  # residue range unchanged

    assert strand in new_ss.sheet_strands
    strand_copy = next(s for s in new_ss.sheet_strands if s is not strand)
    assert strand_copy.beg_label_asym_id == "A-2"
    assert strand_copy.end_label_asym_id == "A-2"


def test_standardize_biological_assembly_pdbe_source_falls_back_with_warning():
    from pandora.schemas.structure import AssemblyRecord

    assemblies = [AssemblyRecord(id="1", software_determined=True)]
    rules = AssemblyRules(
        strategy="standardize_biological_assembly",
        preferred_assembly_source="pdbe",
    )
    diagnostics = DiagnosticBundle()

    st = gemmi_from_atoms([], "test")
    result, _, _, _, _ = _normalize_assemblies(
        assemblies,
        st,
        [],
        [],
        SSRecord(),
        rules,
        "preserve",
        False,
        diagnostics,
        "test",
    )

    assert result[0].id == "1"
    assert diagnostics.warnings[0].code == "ASSEMBLY_SOURCE_UNAVAILABLE"


def test_first_assembly_source_ignores_author_flag():
    from pandora.schemas.structure import AssemblyRecord

    assemblies = [
        AssemblyRecord(id="1", software_determined=True),
        AssemblyRecord(id="2", author_determined=True),
    ]
    picked = _select_biological_assembly(assemblies, "first", DiagnosticBundle(), "test")
    assert picked.id == "1"


def test_author_assembly_source_still_prefers_author_flag():
    from pandora.schemas.structure import AssemblyRecord

    assemblies = [
        AssemblyRecord(id="1", software_determined=True),
        AssemblyRecord(id="2", author_determined=True),
    ]
    picked = _select_biological_assembly(assemblies, "author", DiagnosticBundle(), "test")
    assert picked.id == "2"


# canonicalise_structure (end to end) ------------------------------------


def test_canonicalise_structure_records_transforms_for_non_preserve_rules():
    structure, _, _ = mmcif_to_structure(str(MMCIF_PATH))
    policy = canonicalisationPolicy(
        policy_id="test",
        policy_name="test",
        policy_version="1.0.0",
        identifier_rules=IdentifierRules(
            chain_id=ChainIdRules(strategy="remap"),
            residue_numbering=ResidueNumberingRules(strategy="renumber"),
        ),
        altloc_rules=AltlocRules(strategy="select_best_occupancy"),
    )

    canonical, mappings, provenance = canonicalise_structure(structure, policy)

    assert "chain_id:remap" in provenance.transforms
    assert "residue_numbering:renumber" in provenance.transforms
    assert canonical.entry_id == structure.entry_id
    assert mappings.chain_id_mapping.items


@pytest.mark.parametrize("record", [True, False])
def test_canonicalise_structure_honours_record_original_assembly_mapping(
    record,
):
    structure, _, _ = mmcif_to_structure(str(MMCIF_PATH))
    policy = canonicalisationPolicy(
        policy_id="test",
        policy_name="test",
        policy_version="1.0.0",
        assembly_rules=AssemblyRules(record_original_assembly_mapping=record),
    )

    _, mappings, _ = canonicalise_structure(structure, policy)

    assert bool(mappings.assembly_mapping.items) is record


def test_canonicalise_structure_raises_on_unresolved_validation_failure():
    structure, _, _ = mmcif_to_structure(str(MMCIF_PATH))
    # Force a residue-number collision: renumber every atom to seq_id 1
    # while keeping distinct comp_ids, then validate strictly.
    colliding_atoms = [
        a.model_copy(update={"label_seq_id": 1, "label_comp_id": "ALA"})
        if i % 2 == 0
        else a.model_copy(update={"label_seq_id": 1, "label_comp_id": "GLY"})
        for i, a in enumerate(atoms_from_gemmi(structure.gemmi_structure)[:4])
    ]
    structure = structure.model_copy(
        update={"gemmi_structure": gemmi_from_atoms(colliding_atoms, structure.entry_id)}
    )
    policy = canonicalisationPolicy(
        policy_id="strict",
        policy_name="strict",
        policy_version="1.0.0",
        validation_rules=ValidationRules(fail_on_unresolved_issues=True),
    )

    with pytest.raises(ValueError):
        canonicalise_structure(structure, policy)


MMCIF_DIR = Path(__file__).parent.parent / "datasets" / "dev" / "mmcif"


def _load(entry_id: str):
    structure, _, _ = mmcif_to_structure(str(MMCIF_DIR / entry_id[1:3] / f"{entry_id}.cif"))
    return structure


def _lenient_policy(**rules) -> canonicalisationPolicy:
    return canonicalisationPolicy(
        policy_id="test",
        policy_name="test",
        policy_version="1.0.0",
        validation_rules=ValidationRules(fail_on_unresolved_issues=False),
        **rules,
    )


def test_use_auth_chain_id_keeps_ligand_and_water_asym_units_distinct():
    # 104m: one protein chain plus ligands and waters, all with auth "A".
    structure = _load("104m")
    policy = _lenient_policy(
        identifier_rules=IdentifierRules(chain_id=ChainIdRules(strategy="use_auth_chain_id"))
    )

    canonical, _, _ = canonicalise_structure(structure, policy)

    asym_ids = [asym.id for asym in canonical.asym_units]
    assert len(asym_ids) == len(structure.asym_units)
    assert len(set(asym_ids)) == len(asym_ids)
    assert asym_ids[0] == "A"
    assert asym_ids[1] == "A-2"
    assert not any("_" in asym_id for asym_id in asym_ids)  # item IDs split on _
    assert len(atoms_from_gemmi(canonical.gemmi_structure)) == len(
        atoms_from_gemmi(structure.gemmi_structure)
    )


def test_filter_ligands_does_not_treat_phosphate_ligand_as_ion():
    # 1bvi: guanosine-2'-monophosphate (2GP) and a calcium ion.
    structure = _load("1bvi")
    rules = LigandRules(
        strategy="filter",
        keep_waters=False,
        keep_ions=False,
        keep_nonpolymer_ligands=True,
    )

    atoms = atoms_from_gemmi(filter_ligands(structure, rules, DiagnosticBundle()).gemmi_structure)

    het_comp_ids = {a.label_comp_id for a in atoms if a.group_PDB == "HETATM"}
    assert het_comp_ids == {"2GP"}


def test_drop_partial_residue_keeps_complete_nucleotides():
    # 11kb: protein plus a DNA chain; nucleotides have no N/CA/C/O.
    structure = _load("11kb")
    dna_entities = {e.id for e in structure.entities if e.poly and "nucleotide" in e.poly.type}
    policy = _lenient_policy(
        missing_data_rules=MissingDataRules(
            missing_atoms=MissingAtomsRules(strategy="drop_partial_residue")
        ),
        altloc_rules=AltlocRules(strategy="preserve"),
    )

    canonical, _, _ = canonicalise_structure(structure, policy)

    def n_dna_atoms(s):
        return sum(a.label_entity_id in dna_entities for a in atoms_from_gemmi(s.gemmi_structure))

    assert n_dna_atoms(structure) > 0
    assert n_dna_atoms(canonical) == n_dna_atoms(structure)


def test_renumber_does_not_hide_sequence_gaps():
    # 1a3e: polymer chain B has a gap in label_seq_id; A and C don't.
    structure = _load("1a3e")
    policy = _lenient_policy(
        identifier_rules=IdentifierRules(
            residue_numbering=ResidueNumberingRules(strategy="renumber")
        ),
        missing_data_rules=MissingDataRules(
            missing_residues=MissingResiduesRules(strategy="drop_chain_segment")
        ),
    )

    canonical, _, _ = canonicalise_structure(structure, policy)

    polymer_chains = {
        a.label_asym_id
        for a in atoms_from_gemmi(canonical.gemmi_structure)
        if a.group_PDB == "ATOM"
    }
    assert polymer_chains == {"A", "C"}


def test_modified_residues_preserved_by_default():
    structure = _load("1b6w")
    canonical, mappings, _ = canonicalise_structure(structure, _lenient_policy())
    assert any(a.label_comp_id == "MSE" for a in atoms_from_gemmi(canonical.gemmi_structure))
    assert mappings.modified_residue_mapping.items == []


def test_mse_mapped_to_met():
    structure = _load("1b6w")
    policy = _lenient_policy(modified_residue_rules=ModifiedResidueRules(strategy="map_to_parent"))
    canonical, mappings, provenance = canonicalise_structure(structure, policy)

    assert not any(a.label_comp_id == "MSE" for a in atoms_from_gemmi(canonical.gemmi_structure))
    residue_35 = [
        a
        for a in atoms_from_gemmi(canonical.gemmi_structure)
        if a.label_asym_id == "A" and a.label_seq_id == 35
    ]
    assert residue_35
    assert all(a.label_comp_id == "MET" and a.auth_comp_id == "MET" for a in residue_35)
    assert {
        (i.chain_id, i.seq_id, i.original_comp_id, i.parent_comp_id)
        for i in mappings.modified_residue_mapping.items
    } == {("A", 1, "MSE", "MET"), ("A", 35, "MSE", "MET")}
    assert "modified_residues:map_to_parent" in provenance.transforms
    # input untouched
    assert any(a.label_comp_id == "MSE" for a in atoms_from_gemmi(structure.gemmi_structure))


def test_mse_selenium_becomes_sulfur_delta():
    se = _atom(label_comp_id="MSE", atom_id="SE").model_copy(
        update={"type_symbol": "SE", "auth_atom_id": "SE"}
    )
    st = gemmi_from_atoms([se], "test")
    mapping = _map_modified_residues(
        st,
        [],
        ModifiedResidueRules(strategy="map_to_parent"),
        DiagnosticBundle(),
        "test",
    )
    atoms = atoms_from_gemmi(st)
    assert atoms[0].label_comp_id == "MET"
    assert atoms[0].label_atom_id == "SD"
    assert atoms[0].auth_atom_id == "SD"
    assert atoms[0].type_symbol == "S"
    assert len(mapping.items) == 1
    assert se.label_atom_id == "SE"


def test_listed_modified_residue_mapped_from_mod_residue_table():
    structure = _load("1a08")
    diagnostics = DiagnosticBundle()
    st = structure.gemmi_structure.clone()
    mapping = _map_modified_residues(
        st,
        structure.raw["_pdbx_struct_mod_residue"],
        ModifiedResidueRules(strategy="map_to_parent", comp_ids=["FTY"]),
        diagnostics,
        structure.entry_id,
    )
    atoms = atoms_from_gemmi(st)
    assert not any(a.label_comp_id == "FTY" for a in atoms)
    assert {(i.chain_id, i.seq_id, i.parent_comp_id) for i in mapping.items} == {
        ("B", 2, "TYR"),
        ("D", 2, "TYR"),
    }
    # ACE and DIP were not asked for: untouched, no warning
    assert any(a.label_comp_id == "ACE" for a in atoms)
    assert diagnostics.warnings == []


def test_unmapped_modified_residue_gets_warning_not_guess():
    structure = _load("1a08")
    diagnostics = DiagnosticBundle()
    st = structure.gemmi_structure.clone()
    _ = _map_modified_residues(
        st,
        structure.raw["_pdbx_struct_mod_residue"],
        ModifiedResidueRules(strategy="map_to_parent", comp_ids=[]),
        diagnostics,
        structure.entry_id,
    )
    atoms = atoms_from_gemmi(st)
    assert not any(a.label_comp_id == "FTY" for a in atoms)
    assert any(a.label_comp_id == "ACE" for a in atoms)
    unmapped = {
        d.context["comp_id"] for d in diagnostics.warnings if d.code == "MODIFIED_RESIDUE_UNMAPPED"
    }
    assert unmapped == {"ACE", "DIP"}


def test_assembly_expansion_keeps_only_assembly_chains():
    # 13dg: assembly 1 is chains A-D under operators 1, 2, 3; E-H belong
    # to assembly 2.
    policy = _lenient_policy(
        assembly_rules=AssemblyRules(strategy="standardize_biological_assembly")
    )
    canonical, _, _ = canonicalise_structure(_load("13dg"), policy)
    source_chains = {u.id.split("-")[0] for u in canonical.asym_units}
    assert source_chains == {"A", "B", "C", "D"}
    assert len(canonical.asym_units) == 12
    assert {a.label_asym_id for a in atoms_from_gemmi(canonical.gemmi_structure)} == {
        u.id for u in canonical.asym_units
    }
    assert canonical.assemblies[0].oligomeric_count == 12


def test_policy_that_keeps_residues_keeps_raw_categories():
    # Altloc selection and MSE mapping change no chain or residue ids.
    # (MSE mapping renames SEQRES mon_ids; see
    # test_mse_mapping_updates_bonds_and_seqres.)
    structure = _load("1b6w")
    policy = _lenient_policy(modified_residue_rules=ModifiedResidueRules(strategy="map_to_parent"))
    canonical, _, provenance = canonicalise_structure(structure, policy)
    assert canonical.raw.keys() == structure.raw.keys()
    for category, rows in structure.raw.items():
        if category != "_entity_poly_seq":
            assert canonical.raw[category] == rows
    assert provenance.dropped_raw_categories == []


def test_renumbering_drops_raw_categories_indexed_by_residue():
    structure = _load("10mv")
    policy = _lenient_policy(
        identifier_rules=IdentifierRules(
            residue_numbering=ResidueNumberingRules(strategy="renumber")
        )
    )
    canonical, _, provenance = canonicalise_structure(structure, policy)

    dropped = set(provenance.dropped_raw_categories)
    assert {"_pdbx_sifts_xref_db", "_pdbx_poly_seq_scheme"} <= dropped
    assert dropped.isdisjoint(canonical.raw)
    # SEQRES and entry-level data don't index chains or residues.
    assert "_entity_poly_seq" in canonical.raw
    assert "_exptl" in canonical.raw
    assert "_pdbx_sifts_xref_db" in structure.raw  # input untouched


def test_entity_merge_rewrites_raw_entity_ids():
    # 1a3n: polymer entities 1 (alpha) and 2 (beta). Give entity 2 the
    # same canonical sequence so merge_equivalent_entities folds it into 1.
    structure = _load("1a3n")
    alpha = next(e for e in structure.entities if e.id == "1")
    seq = alpha.poly.pdbx_seq_one_letter_code_can
    entities = [
        e.model_copy(
            update={"poly": e.poly.model_copy(update={"pdbx_seq_one_letter_code_can": seq})}
        )
        if e.id == "2"
        else e
        for e in structure.entities
    ]
    structure = structure.model_copy(update={"entities": entities})
    policy = _lenient_policy(entity_rules=EntityRules(strategy="merge_equivalent_entities"))

    canonical, _, _ = canonicalise_structure(structure, policy)

    entity_ids = {e.id for e in canonical.entities}
    rows = canonical.raw["_entity_poly_seq"]
    assert {r["entity_id"] for r in rows} <= entity_ids
    assert rows == [r for r in structure.raw["_entity_poly_seq"] if r["entity_id"] == "1"]


def test_mse_mapping_updates_bonds_and_seqres():
    structure = _load("1b6w")  # MSE at A1 and A35, entity 1
    bond = ConnRecord(
        id="test",
        conn_type_id="covale",
        ptnr1=ConnPartner(
            label_asym_id="A",
            label_comp_id="MSE",
            label_seq_id=35,
            label_atom_id="SE",
        ),
        ptnr2=ConnPartner(
            label_asym_id="A",
            label_comp_id="MSE",
            label_seq_id=1,
            label_atom_id="SE",
        ),
    )
    structure = structure.model_copy(update={"connections": [bond]})
    policy = _lenient_policy(modified_residue_rules=ModifiedResidueRules(strategy="map_to_parent"))

    canonical, _, _ = canonicalise_structure(structure, policy)

    [conn] = canonical.connections
    for side in (conn.ptnr1, conn.ptnr2):
        assert (side.label_comp_id, side.label_atom_id) == ("MET", "SD")
    seqres = {
        int(r["num"]): r["mon_id"]
        for r in canonical.raw["_entity_poly_seq"]
        if r["entity_id"] == "1"
    }
    assert seqres[1] == seqres[35] == "MET"
    # input untouched
    assert structure.connections[0].ptnr1.label_comp_id == "MSE"
    assert any(r["mon_id"] == "MSE" for r in structure.raw["_entity_poly_seq"])


def test_residue_mapping_records_chain_ids_before_and_after_remap():
    # 10tm's asym order is A, C, B, D, so remap swaps B and C.
    structure = _load("10tm")
    policy = _lenient_policy(
        identifier_rules=IdentifierRules(
            chain_id=ChainIdRules(strategy="remap"),
            residue_numbering=ResidueNumberingRules(strategy="renumber"),
        )
    )
    _, mappings, _ = canonicalise_structure(structure, policy)

    chain_pairs = {
        (i.original_chain_id, i.canonical_chain_id) for i in mappings.chain_id_mapping.items
    }
    assert ("C", "B") in chain_pairs
    # Each entry must name a residue that exists under its original chain
    # (C has 282 residues, B only 5, so a swapped chain id can't pass).
    original_residues = {
        (a.label_asym_id, a.label_seq_id, a.auth_seq_id)
        for a in atoms_from_gemmi(structure.gemmi_structure)
    }
    for item in mappings.residue_number_mapping.items:
        assert (item.original_chain_id, item.canonical_chain_id) in chain_pairs
        assert (
            item.original_chain_id,
            item.original_seq_id,
            item.original_auth_seq_id,
        ) in original_residues


def _stale_chain_refs(structure) -> list[str]:
    """Chain ids that assemblies, bonds or SS spans name but asym_units
    lacks, plus entity ids no asym unit uses."""

    kept = {u.id for u in structure.asym_units}
    ss = structure.secondary_structure
    refs = [
        *(c for a in structure.assemblies for g in a.generators for c in g.asym_id_list),
        *(c for b in structure.connections for c in (b.ptnr1.label_asym_id, b.ptnr2.label_asym_id)),
        *(
            c
            for s in [*ss.conf_records, *ss.sheet_strands]
            for c in (s.beg_label_asym_id, s.end_label_asym_id)
        ),
    ]
    used = {u.entity_id for u in structure.asym_units}
    return [c for c in refs if c not in kept] + [
        f"entity {e.id}" for e in structure.entities if e.id not in used
    ]


@pytest.mark.parametrize(
    ("entry_id", "rules"),
    [
        (
            "1ayi",
            {
                "ligand_rules": LigandRules(
                    strategy="filter",
                    keep_waters=False,
                    keep_ions=False,
                    keep_nonpolymer_ligands=False,
                )
            },
        ),
        (
            "1ayi",
            {"ligand_rules": LigandRules(strategy="annotate_only")},
        ),
        (
            "104m",
            {
                "ligand_rules": LigandRules(
                    strategy="filter",
                    keep_waters=False,
                    keep_ions=False,
                    keep_nonpolymer_ligands=False,
                )
            },
        ),
    ],
)
def test_removed_chains_leave_no_stale_references(entry_id, rules):
    structure = _load(entry_id)
    before = {u.id for u in structure.asym_units}

    canonical, _, _ = canonicalise_structure(structure, _lenient_policy(**rules))

    assert {u.id for u in canonical.asym_units} < before
    assert _stale_chain_refs(canonical) == []


def test_no_atoms_left_fails_validation():
    # 1p58 is CA-only, so drop_partial_residue removes every atom.
    structure = _load("1p58")
    rules = MissingDataRules(missing_atoms=MissingAtomsRules(strategy="drop_partial_residue"))
    policy = canonicalisationPolicy(
        policy_id="test",
        policy_name="test",
        policy_version="1.0.0",
        missing_data_rules=rules,
    )

    with pytest.raises(ValueError, match="1P58.*NO_ATOMS_LEFT"):
        canonicalise_structure(structure, policy)


def test_validate_reports_no_atoms_left():
    diagnostics = DiagnosticBundle()

    status = _validate(gemmi_from_atoms([], "X"), [], ValidationRules(), diagnostics, "X")

    assert status == "failed"
    assert [d.code for d in diagnostics.errors] == ["NO_ATOMS_LEFT"]


def _ppi_canon_policy(**overrides) -> canonicalisationPolicy:
    return canonicalisationPolicy(policy_id="c", policy_name="n", policy_version="1", **overrides)


def test_chain_copy_records_from_expanded_assembly():
    structure, _, _ = mmcif_to_structure(str(MMCIF_DIR / "ay" / "1ayi.cif"))
    policy = _ppi_canon_policy(
        assembly_rules={
            "strategy": "standardize_biological_assembly",
            "preferred_assembly_source": "first",
        }
    )
    canon, mappings, _ = canonicalise_structure(structure, policy)
    rows = chain_copy_records(canon, mappings)
    assert [(r.chain_id, r.source_chain_id) for r in rows] == [
        ("A-2", "A"),
        ("B-2", "B"),
    ]
    assert all(r.entry_id == canon.entry_id and r.operator_id for r in rows)
    assert {r.chain_id for r in rows} <= {u.id for u in canon.asym_units}


def test_chain_copy_records_empty_without_copies():
    structure, _, _ = mmcif_to_structure(str(MMCIF_DIR / "ay" / "1ayi.cif"))
    canon, mappings, _ = canonicalise_structure(structure, _ppi_canon_policy())
    assert chain_copy_records(canon, mappings) == []


def test_chain_copy_records_skip_copies_removed_later():
    # Assembly expansion copies ligand B too; the ligand filter then
    # drops B_2, so it must not be listed.
    structure, _, _ = mmcif_to_structure(str(MMCIF_DIR / "ay" / "1ayi.cif"))
    policy = _ppi_canon_policy(
        assembly_rules={
            "strategy": "standardize_biological_assembly",
            "preferred_assembly_source": "first",
        },
        ligand_rules={
            "strategy": "filter",
            "keep_waters": False,
            "keep_ions": False,
            "keep_nonpolymer_ligands": False,
        },
    )
    canon, mappings, _ = canonicalise_structure(structure, policy)
    rows = chain_copy_records(canon, mappings)
    assert [(r.chain_id, r.source_chain_id) for r in rows] == [("A-2", "A")]


FIXTURES_DIR = Path(__file__).parent.parent / "datasets" / "dev" / "mmcif"


def _size_policy(strategy: str) -> canonicalisationPolicy:
    return canonicalisationPolicy(
        policy_id="t",
        policy_name="t",
        policy_version="1",
        assembly_rules=AssemblyRules(strategy=strategy, preferred_assembly_source="first"),
        altloc_rules=AltlocRules(strategy="preserve"),
    )


def test_estimate_atom_count_expands_assembly():
    # 1ar2: 857 asymmetric-unit atoms, assembly 1 = 2 operators over A, B.
    path = FIXTURES_DIR / "ar" / "1ar2.cif"
    policy = _size_policy("standardize_biological_assembly")
    assert estimate_atom_count(path, policy) == 1714
    parsed, _, _ = mmcif_to_structure(str(path))
    canon, _, _ = canonicalise_structure(parsed, policy)
    assert estimate_atom_count(path, policy) == len(atoms_from_gemmi(canon.gemmi_structure))


def test_estimate_atom_count_sixty_operators():
    path = FIXTURES_DIR / "au" / "1auy.cif"  # 4045 atoms x 60 operators
    policy = _size_policy("standardize_biological_assembly")
    assert estimate_atom_count(path, policy) == 242700


def test_estimate_atom_count_without_expansion_is_asymmetric_unit():
    path = FIXTURES_DIR / "ar" / "1ar2.cif"
    policy = _size_policy("preserve_as_reported")
    assert estimate_atom_count(path, policy) == 857


def test_policy_max_atoms_defaults_to_none():
    assert _size_policy("preserve_as_reported").max_atoms is None


def _split_subchain_copy(tmp_path: Path) -> Path:
    """1ar2 with chain B's atom rows moved into the middle of chain A's."""

    doc = gemmi.cif.read(str(FIXTURES_DIR / "ar" / "1ar2.cif"))
    block = doc.sole_block()
    block.find_mmcif_category("_pdbx_sifts_xref_db.").erase()
    table = block.find_mmcif_category("_atom_site.")
    tags = [t.removeprefix("_atom_site.") for t in table.tags]
    asym = tags.index("label_asym_id")
    rows = [list(row) for row in table]
    a_rows = [r for r in rows if r[asym] == "A"]
    b_rows = [r for r in rows if r[asym] == "B"]
    rest = [r for r in rows if r[asym] not in ("A", "B")]
    half = len(a_rows) // 2
    loop = block.init_mmcif_loop("_atom_site.", tags)
    for row in a_rows[:half] + b_rows + a_rows[half:] + rest:
        loop.add_row(row)
    path = tmp_path / "1ar2.cif"
    doc.write_file(str(path))
    return path


def test_estimate_atom_count_split_subchain(tmp_path):
    path = _split_subchain_copy(tmp_path)
    policy = _size_policy("standardize_biological_assembly")
    parsed, _, _ = mmcif_to_structure(str(path))
    canon, _, _ = canonicalise_structure(parsed, policy)
    assert len(atoms_from_gemmi(canon.gemmi_structure)) == 1714
    assert estimate_atom_count(path, policy) == 1714


def test_estimate_atom_count_reads_any_extension_as_mmcif(tmp_path):
    path = tmp_path / "1ar2.txt"
    shutil.copy(FIXTURES_DIR / "ar" / "1ar2.cif", path)
    policy = _size_policy("standardize_biological_assembly")
    assert estimate_atom_count(path, policy) == 1714


# gemmi-backed canonicalisation ---------------------------------------------


def test_altloc_compositional_disorder_one_residue_kept():
    atoms = [
        _atom(id=1, label_comp_id="FVA", label_alt_id="A", occupancy=0.6, atom_id="N"),
        _atom(id=2, label_comp_id="FVA", label_alt_id="A", occupancy=0.6, atom_id="CA"),
        _atom(id=3, label_comp_id="QIL", label_alt_id="B", occupancy=0.4, atom_id="N"),
        _atom(id=4, label_comp_id="QIL", label_alt_id="B", occupancy=0.4, atom_id="CA"),
    ]
    st = gemmi_from_atoms(atoms, "test")
    diagnostics = DiagnosticBundle()

    _resolve_altlocs(st, AltlocRules(strategy="select_best_occupancy"))
    _validate(st, [], ValidationRules(fail_on_unresolved_issues=False), diagnostics, "test")

    assert [residue.name for residue in st[0][0]] == ["FVA"]
    assert all(atom.altloc == "\x00" for atom in st[0][0][0])
    assert "RESIDUE_NUMBER_COLLISION" not in {d.code for d in diagnostics.errors}


def _gemmi_fingerprint(structure: Structure) -> tuple:
    """Atom count, coordinate sum and subchains of structure's gemmi model."""

    model = structure.gemmi_structure[0]
    total = sum(a.pos.x + a.pos.y + a.pos.z for c in model for r in c for a in r)
    subchains = sorted({r.subchain for c in model for r in c})
    return model.count_atom_sites(), round(total, 6), subchains


def test_public_functions_leave_input_gemmi_unchanged():
    from golden.run import CONFIGS

    from pandora.datasets import curate_structure
    from pandora.ingestion import load_policy
    from pandora.metadata import collect_metadata
    from pandora.schemas.dataset import DatasetCurationPolicy

    canon_path, curation_path = CONFIGS["v21"]
    canon_policy = load_policy(canon_path, canonicalisationPolicy)
    curation_policy = load_policy(curation_path, DatasetCurationPolicy)
    for entry_id in ("13dg", "1bvi"):
        structure = _load(entry_id)
        before = _gemmi_fingerprint(structure)

        canonicalise_structure(structure, canon_policy)
        filter_ligands(
            structure,
            LigandRules(strategy="filter", keep_waters=False, keep_ions=False),
            DiagnosticBundle(),
        )
        curate_structure(structure, collect_metadata(structure), curation_policy)

        assert _gemmi_fingerprint(structure) == before, entry_id


def test_canonicalise_has_no_atom_list_boundary(monkeypatch):
    import inspect

    from golden.run import CONFIGS

    from pandora.canonicalisation import canonicalise as canonicalise_module
    from pandora.ingestion import load_policy

    source = inspect.getsource(canonicalise_module)
    assert "atoms_from_gemmi" not in source
    assert "gemmi_from_atoms" not in source

    structure = _load("13dg")

    def _no_atoms(self):
        raise AssertionError("canonicalise_structure read Structure.atoms")

    monkeypatch.setattr(Structure, "atoms", property(_no_atoms))
    for canon_path, _ in CONFIGS.values():
        canonical, _, _ = canonicalise_structure(
            structure, load_policy(canon_path, canonicalisationPolicy)
        )
        assert canonical.gemmi_structure[0].count_atom_sites() > 0
