"""Golden harness: run the pipeline on one fixture and summarise the result.

The summaries read written mmCIF with plain gemmi, never Pandora's
`Structure`, so they stay valid while the structure model changes.
"""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any

import gemmi

from pandora.annotations import annotate_chain_interfaces
from pandora.canonicalisation import canonicalise_structure, chain_copy_records
from pandora.cli._io import ENTRY_ERRORS
from pandora.datasets import curate_structure, dataset_chain_records, extract_residue_records
from pandora.export import structure_to_mmcif
from pandora.ingestion import load_policy
from pandora.metadata import collect_metadata
from pandora.parsing import mmcif_to_structure
from pandora.schemas.canonicalisation import canonicalisationPolicy
from pandora.schemas.dataset import DatasetCurationPolicy

REPO = Path(__file__).resolve().parents[2]
FIXTURES = REPO / "datasets" / "dev" / "mmcif"
DATA = Path(__file__).resolve().parent / "data"

CONFIGS: dict[str, tuple[Path, Path | None]] = {
    "default": (REPO / "datasets" / "canonicalisation.yaml", None),
    "v21": (
        Path(__file__).resolve().parent / "policies" / "ppi-v2.1-canonicalisation.yaml",
        REPO / "datasets" / "policies" / "ppi-v2.1-quality.yaml",
    ),
}


def fixture_paths() -> list[Path]:
    """Every dev fixture, sorted."""

    return sorted(FIXTURES.glob("*/*.cif"))


def summarise_mmcif(path: Path) -> dict[str, Any]:
    """Chains, residues, centroids and categories of an mmCIF file, read
    with gemmi only."""

    doc = gemmi.cif.read(str(path))
    block = doc.sole_block()
    st = gemmi.make_structure_from_block(block)
    chains: dict[str, dict[str, Any]] = {}
    n_atoms = 0
    for chain in st[0]:
        for res in chain:
            entry = chains.setdefault(
                res.subchain,
                {"auth": chain.name, "entity": res.entity_id, "residues": [], "_xyz": [0.0] * 3,
                 "_n": 0, "_b": 0.0},
            )  # fmt: skip
            icode = res.seqid.icode.strip()
            label_seq = res.label_seq if res.label_seq is not None else "."
            entry["residues"].append(f"{label_seq}:{res.seqid.num}{icode}:{res.name}:{len(res)}")
            for atom in res:
                entry["_xyz"][0] += atom.pos.x
                entry["_xyz"][1] += atom.pos.y
                entry["_xyz"][2] += atom.pos.z
                entry["_b"] += atom.b_iso
                entry["_n"] += 1
                n_atoms += 1
    for entry in chains.values():
        n = entry.pop("_n") or 1
        entry["centroid"] = [round(v / n, 3) for v in entry.pop("_xyz")]
        entry["b_mean"] = round(entry.pop("_b") / n, 3)
    conn = block.find_mmcif_category("_struct_conn.")
    return {
        "n_atoms": n_atoms,
        "n_conn": len(conn) if conn else 0,
        "categories": sorted(name for name in block.get_mmcif_category_names()),
        "chains": chains,
    }


def run_entry(path: Path, config: str, tmp: Path) -> dict[str, Any]:
    """Run config's pipeline on one fixture and return its summary."""

    canon_policy_path, curation_policy_path = CONFIGS[config]
    try:
        return _run(path, canon_policy_path, curation_policy_path, tmp)
    except ENTRY_ERRORS as exc:
        return {"error": type(exc).__name__}


def _run(
    path: Path, canon_policy_path: Path, curation_policy_path: Path | None, tmp: Path
) -> dict[str, Any]:
    """run_entry without the error capture."""

    parsed, _, status = mmcif_to_structure(str(path))
    if parsed is None:
        return {"error": f"parse:{status}"}
    policy = load_policy(canon_policy_path, canonicalisationPolicy)
    canon, mappings, prov = canonicalise_structure(parsed, policy)
    canon_path = structure_to_mmcif(canon, tmp / "canonical.cif")
    result: dict[str, Any] = {
        "canonical": summarise_mmcif(canon_path),
        "mappings": mappings.model_dump(mode="json"),
        "transforms": prov.transforms,
    }
    if curation_policy_path is None:
        return result

    curation = load_policy(curation_policy_path, DatasetCurationPolicy)
    metadata = collect_metadata(canon)
    curated, exclusions, _ = curate_structure(canon, metadata, curation)
    result["exclusions"] = [e.model_dump(mode="json") for e in exclusions]
    if curated is None:
        result["curated"] = None
        return result
    copy_of = {c.chain_id: c.source_chain_id for c in chain_copy_records(canon, mappings)}
    result["curated"] = summarise_mmcif(structure_to_mmcif(curated, tmp / "curated.cif"))
    result["chain_records"] = [
        r.model_dump(mode="json", exclude={"structure_path"})
        for r in dataset_chain_records(
            curated,
            metadata,
            curation.quality_rules.missing_residue_definition,
            copy_of=copy_of,
        )
    ]
    result["contacts"] = [r.model_dump(mode="json") for r in annotate_chain_interfaces(curated)]
    result["residue_records"] = [
        [r.chain_id, r.seq_id, r.comp_id, [a.label_atom_id for a in r.atoms]]
        for r in extract_residue_records(curated)
    ]
    return result


def assert_close(actual: object, expected: object, tol: float = 1e-3, where: str = "$") -> None:
    """Assert actual equals expected, floats within tol; names the first
    differing path."""

    if isinstance(expected, dict):
        assert isinstance(actual, dict), f"{where}: expected dict, got {type(actual).__name__}"
        assert actual.keys() == expected.keys(), (
            f"{where}: keys differ: missing {sorted(expected.keys() - actual.keys())}, "
            f"extra {sorted(actual.keys() - expected.keys())}"
        )
        for key in expected:
            assert_close(actual[key], expected[key], tol, f"{where}.{key}")
    elif isinstance(expected, list):
        assert isinstance(actual, list), f"{where}: expected list, got {type(actual).__name__}"
        assert len(actual) == len(expected), f"{where}: length {len(actual)} != {len(expected)}"
        for i, (a, e) in enumerate(zip(actual, expected)):
            assert_close(a, e, tol, f"{where}[{i}]")
    elif isinstance(expected, float) and isinstance(actual, (int, float)):
        assert math.isclose(actual, expected, abs_tol=tol), f"{where}: {actual} != {expected}"
    else:
        assert actual == expected, f"{where}: {actual!r} != {expected!r}"
