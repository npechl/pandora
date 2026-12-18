from pathlib import Path

import gemmi
import pytest

from pandora.datasets import extract_chain_records
from pandora.parsing import mmcif_to_structure
from pandora.schemas._gemmi_atoms import atoms_from_gemmi

MMCIF_PATH = Path(__file__).parent.parent / "datasets" / "dev" / "mmcif" / "04" / "104m.cif"


def test_parses_core_fields_against_gemmi():
    structure, diag, status = mmcif_to_structure(str(MMCIF_PATH))

    assert status == "success"
    assert not diag.errors and not diag.warnings
    assert structure.entry_id == "104M"
    expected = gemmi.read_structure(str(MMCIF_PATH))[0].count_atom_sites()
    assert len(atoms_from_gemmi(structure.gemmi_structure)) == expected
    assert [(e.id, e.type) for e in structure.entities] == [
        ("1", "polymer"),
        ("2", "non-polymer"),
        ("3", "non-polymer"),
        ("4", "non-polymer"),
        ("5", "water"),
    ]


def test_parses_struct_conn_from_real_entry():
    structure, _, _ = mmcif_to_structure(str(MMCIF_PATH))

    block = gemmi.cif.read(str(MMCIF_PATH)).sole_block()
    expected = len(block.find_values("_struct_conn.id"))
    assert expected > 0
    assert len(structure.connections) == expected
    assert all(c.ptnr1.label_atom_id for c in structure.connections)


def test_raw_keeps_untyped_categories_but_not_atom_site():
    structure, _, _ = mmcif_to_structure(str(MMCIF_PATH))

    assert "_atom_site" not in structure.raw
    assert structure.raw["_exptl"][0]["method"] is not None
    assert len(structure.raw["_entity"]) == 5


def test_missing_model_falls_back_with_warning():
    structure, diag, status = mmcif_to_structure(str(MMCIF_PATH), model_num=99)

    assert status == "warning"
    assert [w.code for w in diag.warnings] == ["MODEL_NOT_FOUND"]
    assert structure is not None


@pytest.mark.parametrize(("path", "code"), [("", "EMPTY_CONTENT"), ("missing.cif", "PARSE_ERROR")])
def test_unreadable_input_fails(path, code):
    structure, diag, status = mmcif_to_structure(path)

    assert structure is None
    assert status == "failed"
    assert diag.errors[0].code == code


def test_quoted_values_are_unquoted():
    structure, _, _ = mmcif_to_structure(str(MMCIF_PATH))

    assert structure.entry.title == ("SPERM WHALE MYOGLOBIN N-BUTYL ISOCYANIDE AT PH 7.0")


def test_chain_sequence_has_no_text_field_delimiters():
    structure, _, _ = mmcif_to_structure(str(MMCIF_PATH))

    (chain,) = extract_chain_records(structure)
    assert chain.sequence.startswith("VLSEGEWQL")
    assert chain.sequence.endswith("GYQG")


def test_chain_sequence_has_no_line_breaks():
    structure, _, _ = mmcif_to_structure(str(MMCIF_PATH))

    (chain,) = extract_chain_records(structure)
    assert chain.sequence.isalpha()


def test_record_ids_are_unquoted():
    structure, _, _ = mmcif_to_structure(str(MMCIF_PATH))

    conf = structure.secondary_structure.conf_records[0]
    assert conf.id == "HELX_RH_AL_P1"


def test_parser_reads_file_once(monkeypatch):
    # One read of the file: the CIF document; the structure is built from it.
    def _no_second_read(*args, **kwargs):
        raise AssertionError("gemmi.read_structure called")

    monkeypatch.setattr(gemmi, "read_structure", _no_second_read)
    structure, _, status = mmcif_to_structure(str(MMCIF_PATH))
    assert status == "success"
    assert atoms_from_gemmi(structure.gemmi_structure)


def test_multi_model_keeps_selected_model_only():
    path = Path(__file__).parent.parent / "datasets" / "dev" / "mmcif" / "a7" / "1a7f.cif"
    structure, _, _ = mmcif_to_structure(str(path), model_num=2)
    assert len(structure.gemmi_structure) == 1
    assert atoms_from_gemmi(structure.gemmi_structure)
    assert {a.pdbx_PDB_model_num for a in atoms_from_gemmi(structure.gemmi_structure)} == {2}


def test_gemmi_structure_takes_entity_ids_from_residues_only():
    # gemmi's writer prefers its own entity list over residue.entity_id;
    # that list would go stale once canonicalisation renames chains or
    # entities, so Structure.entities is the only entity list.
    structure, _, _ = mmcif_to_structure(str(MMCIF_PATH))
    st = structure.gemmi_structure
    assert len(st.entities) == 0
    assert structure.entities
    assert all(residue.entity_id for chain in st[0] for residue in chain)
