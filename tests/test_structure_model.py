"""The gemmi-backed `Structure`: conversion, the atoms view, copying and
pickling."""

from __future__ import annotations

import pickle
from pathlib import Path

import pytest

from pandora.parsing import mmcif_to_structure
from pandora.schemas._gemmi_atoms import atoms_from_gemmi, gemmi_from_atoms
from pandora.schemas.structure import AtomSiteRecord, EntryRecord, Structure

FIXTURES = Path(__file__).parent.parent / "datasets" / "dev" / "mmcif"

# This module tests the deprecated atoms view itself (test_atoms_view_warns
# checks the warning).
pytestmark = pytest.mark.filterwarnings("ignore:Structure.atoms is deprecated:DeprecationWarning")

# altlocs, insertion codes, MSE, nucleic acid, waters and ligands
_ROUND_TRIP = ["10mv", "1a2c", "1b6w", "11kb", "104m"]


def _parse(entry: str) -> Structure:
    """The parsed dev fixture `entry`."""

    structure, _, _ = mmcif_to_structure(str(FIXTURES / entry[1:3] / f"{entry}.cif"))
    assert structure is not None
    return structure


def _atom(chain: str, seq: int, name: str = "CA") -> AtomSiteRecord:
    """One polymer atom of chain `chain`, residue `seq`."""

    return AtomSiteRecord(
        group_PDB="ATOM",
        id=seq,
        type_symbol="C",
        label_atom_id=name,
        label_comp_id="ALA",
        label_asym_id=chain,
        label_entity_id="1",
        label_seq_id=seq,
        Cartn_x=1.5,
        Cartn_y=-2.25,
        Cartn_z=3.0,
        occupancy=1.0,
        B_iso_or_equiv=20.0,
        auth_seq_id=str(seq),
        auth_comp_id="ALA",
        auth_asym_id=chain,
        auth_atom_id=name,
    )


@pytest.mark.parametrize("entry", _ROUND_TRIP)
def test_atoms_round_trip_through_gemmi(entry):
    structure = _parse(entry)
    atoms = structure.atoms
    assert atoms
    assert atoms_from_gemmi(gemmi_from_atoms(atoms, structure.entry_id)) == atoms


def test_structure_accepts_atoms_kwarg():
    two_atoms = [_atom("A", 1), _atom("A", 2, "CB")]
    structure = Structure(entry_id="X", entry=EntryRecord(id="X"), atoms=two_atoms)
    assert structure.atoms == two_atoms


def test_gemmi_from_atoms_groups_residues_and_chains():
    st = gemmi_from_atoms([_atom("A", 1), _atom("A", 1, "CB"), _atom("B", 1)], "X")
    assert [chain.name for chain in st[0]] == ["A", "B"]
    assert [len(residue) for residue in st[0][0]] == [2]


def test_model_copy_rejects_atoms_update():
    structure = Structure(entry_id="X", entry=EntryRecord(id="X"), atoms=[_atom("A", 1)])
    with pytest.raises(ValueError, match="gemmi_from_atoms"):
        structure.model_copy(update={"atoms": []})


def test_model_copy_keeps_other_updates():
    structure = Structure(entry_id="X", entry=EntryRecord(id="X"), atoms=[_atom("A", 1)])
    copied = structure.model_copy(update={"entry_id": "Y"})
    assert copied.entry_id == "Y"
    assert copied.atoms == structure.atoms


def test_structure_pickles():
    structure = _parse("104m")
    assert pickle.loads(pickle.dumps(structure)).atoms == structure.atoms


def test_atoms_view_follows_a_replaced_gemmi_structure():
    structure = Structure(entry_id="X", entry=EntryRecord(id="X"), atoms=[_atom("A", 1)])
    assert len(structure.atoms) == 1  # fills the cache
    copied = structure.model_copy(
        update={"gemmi_structure": gemmi_from_atoms([_atom("A", 1), _atom("A", 2)], "X")}
    )
    assert len(copied.atoms) == 2
    assert len(structure.atoms) == 1


def test_atoms_view_returns_a_fresh_list():
    structure = Structure(entry_id="X", entry=EntryRecord(id="X"), atoms=[_atom("A", 1)])
    structure.atoms.clear()
    assert len(structure.atoms) == 1


def test_view_records_behave_like_validated_ones():
    atom = _parse("104m").atoms[0]
    rebuilt = AtomSiteRecord(**atom.model_dump())
    assert atom == rebuilt
    assert atom.model_dump() == rebuilt.model_dump()
    assert atom.model_copy(update={"id": 99}).id == 99


def test_no_internal_atoms_readers():
    import ast

    package = Path(__file__).parent.parent / "pandora"
    allowed = {"schemas/_gemmi_atoms.py", "schemas/structure.py"}
    readers = []
    for path in sorted(package.rglob("*.py")):
        relative = path.relative_to(package).as_posix()
        if relative in allowed:
            continue
        for node in ast.walk(ast.parse(path.read_text())):
            # gemmi's MmcifOutputGroups has an `atoms` flag of its own.
            if (
                isinstance(node, ast.Attribute)
                and node.attr == "atoms"
                and ast.unparse(node.value) != "groups"
            ):
                readers.append(f"{relative}:{node.lineno}")
    assert readers == []


def test_atoms_view_warns():
    structure = Structure(entry_id="X", entry=EntryRecord(id="X"))

    with pytest.warns(DeprecationWarning, match="use Structure.gemmi_structure"):
        structure.atoms


def test_structure_without_atoms_reads_as_empty():
    # No atoms given, or atoms lost through a JSON round trip (gemmi_structure
    # is not dumped): readers see an empty structure, not a missing model.
    from pandora.annotations import annotate_chain_interfaces
    from pandora.datasets import extract_chain_records, extract_residue_records

    bare = Structure(entry_id="X", entry=EntryRecord(id="X"))
    parsed, _, _ = mmcif_to_structure(str(FIXTURES / "04" / "104m.cif"))
    reloaded = Structure.model_validate(parsed.model_dump())
    for structure in (bare, reloaded):
        assert structure.gemmi_structure[0].count_atom_sites() == 0
        assert extract_chain_records(structure) == []
        assert extract_residue_records(structure) == []
        assert annotate_chain_interfaces(structure) == []
