"""Internal helpers for editing gemmi structures (`pandora._gemmi`)."""

from __future__ import annotations

from pandora._gemmi import (
    atom_count,
    clear_altlocs,
    iter_residues,
    remove_residues,
    remove_subchains,
)
from pandora.schemas._gemmi_atoms import gemmi_from_atoms
from pandora.schemas.structure import AtomSiteRecord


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
        Cartn_x=0.0,
        Cartn_y=0.0,
        Cartn_z=0.0,
        occupancy=1.0,
        B_iso_or_equiv=0.0,
        auth_seq_id=str(seq),
        auth_asym_id=chain,
    )


def test_remove_residues_drops_empty_chains():
    st = gemmi_from_atoms([_atom("A", 1), _atom("A", 2), _atom("B", 1)], "X")
    removed = remove_residues(st, lambda chain, residue: residue.subchain == "B")
    assert removed == 1
    assert [chain.name for chain in st[0]] == ["A"]
    assert [residue.seqid.num for residue in st[0][0]] == [1, 2]


def test_remove_residues_keeps_order_of_the_rest():
    st = gemmi_from_atoms([_atom("A", 1), _atom("A", 2), _atom("A", 3)], "X")
    assert remove_residues(st, lambda chain, residue: residue.seqid.num == 2) == 1
    assert [residue.seqid.num for residue in st[0][0]] == [1, 3]


def test_remove_subchains_counts_residues():
    st = gemmi_from_atoms([_atom("A", 1), _atom("A", 2), _atom("B", 1), _atom("C", 1)], "X")
    assert remove_subchains(st, {"A", "C"}) == 3
    assert [chain.name for chain in st[0]] == ["B"]


def test_iter_residues_in_file_order():
    st = gemmi_from_atoms([_atom("B", 2), _atom("B", 1), _atom("A", 7)], "X")
    seen = [(chain.name, residue.seqid.num) for chain, residue in iter_residues(st)]
    assert seen == [("B", 2), ("B", 1), ("A", 7)]


def test_atom_count_counts_every_atom():
    st = gemmi_from_atoms([_atom("A", 1), _atom("A", 1, "CB"), _atom("B", 1)], "X")
    assert atom_count(st) == 3


def test_clear_altlocs_clears_every_altloc():
    atoms = [_atom("A", 1), _atom("A", 2, "CB"), _atom("B", 1)]
    atoms[1] = atoms[1].model_copy(update={"label_alt_id": "B"})
    st = gemmi_from_atoms(atoms, "X")

    clear_altlocs(st[0])

    assert [a.altloc for c in st[0] for r in c for a in r] == ["\x00"] * 3
