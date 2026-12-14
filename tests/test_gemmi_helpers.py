"""Internal helpers for editing gemmi structures (`pandora._gemmi`)."""

from __future__ import annotations

from pandora._gemmi import remove_residues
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
