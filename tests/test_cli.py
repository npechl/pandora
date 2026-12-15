import argparse
import gzip
import json
import os
import shutil
import stat
import subprocess
import sys
from pathlib import Path

import gemmi
import pytest

from pandora.annotations import (
    count_chain_contacts,
    count_residue_contacts,
    drop_labelled_interfaces,
    label_interfaces,
)
from pandora.cli import _io
from pandora.cli._io import (
    TableWriter,
    read_rows,
    read_structures_dir,
    rows_by_entry,
)
from pandora.cli.app import _build_parser, main
from pandora.datasets import extract_interface_records
from pandora.export import read_records
from pandora.ingestion import read_entry_paths
from pandora.schemas.annotation import LayerRow, ResidueContactRow
from pandora.schemas.provenance import CanonicalisationEntryRecord
from pandora.schemas.similarity import SimilarityCluster
from pandora.similarity import interface_similarity

FIXTURES_DIR = Path(__file__).parent.parent / "datasets" / "dev" / "mmcif"
CANON_POLICY = Path(__file__).parent.parent / "datasets" / "canonicalisation.yaml"
CURATION_POLICY = Path(__file__).parent.parent / "datasets" / "policies" / "ppi-v2.1-quality.yaml"

_GROUPS = [
    "entries",
    "structures",
    "annotations",
    "similarity",
    "clusters",
    "splits",
    "pairs",
]
_GONE = [
    "manifest",
    "reproduce",
    "rebalance",
    "partition",
    "ingest",
    "fetch",
    "canonicalise",
    "curate",
    "dedup",
    "export",
    "annotate",
    "cluster",
    "representatives",
    "negatives",
    "assemble",
]


def test_parser_registers_the_groups():
    parser = _build_parser()
    help_text = parser.format_help()
    for name in _GROUPS:
        assert name in help_text
    choices = next(a.choices for a in parser._actions if isinstance(a, argparse._SubParsersAction))
    assert list(choices) == _GROUPS


@pytest.mark.parametrize("gone", _GONE)
def test_removed_commands_are_gone(gone, capsys):
    with pytest.raises(SystemExit) as exc:
        main([gone])
    assert exc.value.code == 2
    assert "invalid choice" in capsys.readouterr().err


def _walk(parser):
    """Every parser under `parser`, itself included."""

    yield parser
    for action in parser._actions:
        if isinstance(action, argparse._SubParsersAction):
            for sub in action.choices.values():
                yield from _walk(sub)


def test_every_flag_has_help():
    missing = [
        f"{parser.prog} {action.option_strings}"
        for parser in _walk(_build_parser())
        for action in parser._actions
        if action.option_strings
        and not isinstance(action, argparse._HelpAction)
        and not (action.help or "").strip()
    ]
    assert not missing


PDBE_TEMPLATE = "{mid}/{id}/clean_mmcif/{id}_updated.cif.gz"


def _pdbe_tree(root):
    """A PDBe-release-like tree with two gzipped entries and strays."""

    for mid, entry in [("04", "104m"), ("0k", "10kz")]:
        folder = root / mid / entry / "clean_mmcif"
        folder.mkdir(parents=True)
        data = (FIXTURES_DIR / mid / f"{entry}.cif").read_bytes()
        (folder / f"{entry}_updated.cif.gz").write_bytes(gzip.compress(data))
        (folder.parent / "other.cif").write_bytes(data)
    (root / "README").write_text("")


def _scan(*args):
    main(["entries", "scan", *args])


def test_entries_scan_path_template_feeds_canonicalise(tmp_path, monkeypatch):
    _pdbe_tree(tmp_path / "entry")
    monkeypatch.chdir(tmp_path)
    _scan(
        "entry",
        "ing",
        "--path-template",
        PDBE_TEMPLATE,
        "--source-label",
        "lbl",
    )
    paths = read_entry_paths(tmp_path / "ing" / "entries.txt")
    assert len(paths) == 2 and all(p.is_absolute() for p in paths)
    summary = json.loads((tmp_path / "ing" / "summary.json").read_text())
    assert summary["step"] == "ingestion"
    assert summary["counts"] == {"entries_found": 2}
    assert summary["policy"]["path_template"] == PDBE_TEMPLATE
    assert summary["policy"]["source_label"] == "lbl"

    _canonicalise("ing/entries.txt", "canon")
    assert (tmp_path / "canon" / "structures" / "04" / "104m.cif").exists()
    canon = json.loads((tmp_path / "canon" / "summary.json").read_text())
    assert canon["previous_summary"].endswith("ing/summary.json")


def test_entries_scan_glob(tmp_path):
    _scan(str(FIXTURES_DIR), str(tmp_path / "ing"), "--glob", "*/*.cif")
    paths = read_entry_paths(tmp_path / "ing" / "entries.txt")
    assert paths == sorted(FIXTURES_DIR.resolve().glob("*/*.cif"))


def test_entries_scan_ids_file(tmp_path):
    ids = tmp_path / "ids.txt"
    ids.write_text("# c\n\n104M\n")
    (tmp_path / "entry").mkdir()
    _scan(
        str(tmp_path / "entry"),
        str(tmp_path / "ing"),
        "--path-template",
        PDBE_TEMPLATE,
        "--ids",
        str(ids),
    )
    paths = read_entry_paths(tmp_path / "ing" / "entries.txt")
    assert [str(p) for p in paths] == [
        str(tmp_path / "entry/04/104m/clean_mmcif/104m_updated.cif.gz")
    ]


def test_entries_scan_nothing_found(tmp_path):
    (tmp_path / "entry").mkdir()
    _scan(
        str(tmp_path / "entry"),
        str(tmp_path / "ing"),
        "--path-template",
        PDBE_TEMPLATE,
    )
    assert (tmp_path / "ing" / "entries.txt").read_text() == ""
    summary = json.loads((tmp_path / "ing" / "summary.json").read_text())
    assert summary["counts"] == {"entries_found": 0}


def test_canonicalise_from_scan_into_separate_out(tmp_path):
    _pdbe_tree(tmp_path / "entry")
    scan = tmp_path / "scan"
    _scan(str(tmp_path / "entry"), str(scan), "--path-template", PDBE_TEMPLATE)
    _canonicalise(scan / "entries.txt", tmp_path / "canon")
    summary = json.loads((tmp_path / "canon" / "summary.json").read_text())
    assert summary["previous_summary"] == str(scan / "summary.json")
    assert len(read_entry_paths(scan / "entries.txt")) == 2


@pytest.mark.parametrize("command", ["canonicalise", "curate"])
def test_structures_refuse_out_that_is_the_input_folder(tmp_path, command):
    _pdbe_tree(tmp_path / "entry")
    scan = tmp_path / "scan"
    _scan(str(tmp_path / "entry"), str(scan), "--path-template", PDBE_TEMPLATE)
    policy = tmp_path / "p.yaml"
    policy.write_text("policy_id: p\npolicy_name: p\npolicy_version: '1'\n")
    for source in (scan / "entries.txt", scan):
        with pytest.raises(SystemExit, match="is an input folder"):
            main(
                ["structures", command, str(source), str(scan)]
                + ["--policy", str(policy), "--overwrite"]
            )
    assert (scan / "summary.json").exists()


def _canonicalise_and_curate(tmp_path, fixture="04/104m.cif", canon=None):
    raw = tmp_path / "raw"
    raw.mkdir()
    shutil.copy(FIXTURES_DIR / fixture, raw / Path(fixture).name)
    curation_policy = tmp_path / "curation.yaml"
    curation_policy.write_text("policy_id: test\npolicy_name: Test\npolicy_version: 1.0.0\n")
    canonical_dir = tmp_path / "canonical"
    curated_dir = tmp_path / "curated"
    _canonicalise(raw, canonical_dir, policy=canon)
    main(
        [
            "structures",
            "curate",
            str(canonical_dir),
            str(curated_dir),
            "--policy",
            str(curation_policy),
            "--table-format",
            "jsonl",
        ]
    )
    return canonical_dir, curated_dir


def test_canonicalise_curate_convert_chain(tmp_path):
    canonical_dir, curated_dir = _canonicalise_and_curate(tmp_path)
    assert (curated_dir / "structures" / "04" / "104m.cif").exists()
    chains = _jsonl(curated_dir / "chains.jsonl")
    assert chains and all(c["entry_id"] == "104M" for c in chains)
    assert all("copy_of" in c for c in chains)
    summary = json.loads((curated_dir / "summary.json").read_text())
    assert summary["previous_summary"] == str(canonical_dir / "summary.json")
    assert not (curated_dir / "curation_provenance.json").exists()
    assert not (curated_dir / "curation_exclusions.json").exists()

    exported = tmp_path / "104m.cif"
    main(
        [
            "structures",
            "convert",
            str(curated_dir / "structures" / "04" / "104m.cif"),
            str(exported),
        ]
    )
    assert gemmi.cif.read(str(exported)).sole_block().name == "104M"


def test_structures_convert_unparsable_file_exits(tmp_path):
    bad = tmp_path / "bad.cif"
    bad.write_text("garbage\n")
    with pytest.raises(SystemExit, match="structures convert: "):
        main(["structures", "convert", str(bad), str(tmp_path / "o.cif")])


def test_plain_dedup_is_gone(tmp_path, capsys):
    with pytest.raises(SystemExit) as exc:
        main(["dedup", "--input-dir", str(tmp_path)])
    assert exc.value.code == 2
    assert "invalid choice" in capsys.readouterr().err


def _similarity_layer(folder, rows, items):
    """A similarity layer folder holding `rows` (None: no matched rows)."""

    import pyarrow as pa
    import pyarrow.parquet as pq

    folder.mkdir(parents=True)
    if rows:
        pq.write_table(pa.Table.from_pylist(rows), folder / "layer.parquet")
    (folder / "summary.json").write_text(
        json.dumps({"policy": {"template": "similarity", "items": items}})
    )
    return folder


def _cluster_inputs(tmp_path, rows=None, items="entry"):
    """A tables-only step folder (entries 104M, 112M, 118L; chains 104M_A,
    112M_A, 112M_B copy of A, 118L_A) and a similarity layer."""

    step = tmp_path / "step"
    step.mkdir()
    _write_jsonl(
        step / "entries.jsonl",
        [{"entry_id": e, "structure_path": f"{e}.cif"} for e in ("104M", "112M", "118L")],
    )
    _write_jsonl(
        step / "chains.jsonl",
        [
            {"entry_id": "104M", "chain_id": "A"},
            {"entry_id": "112M", "chain_id": "A"},
            {"entry_id": "112M", "chain_id": "B", "copy_of": "A"},
            {"entry_id": "118L", "chain_id": "A"},
        ],
    )
    if rows is None:
        rows = [
            {
                "item_id_1": "104M",
                "item_id_2": "112M",
                "score": 0.95,
                "coverage_1": 0.95,
                "coverage_2": 0.95,
            }
        ]
    layer = _similarity_layer(tmp_path / "layer", rows, items)
    return step, layer


def _cluster(step, layer, out, *extra):
    main(["clusters", "build", str(layer), str(out)] + ["--structures", str(step), *extra])
    return [c["components"] for c in json.loads((out / "clusters.json").read_text())]


def _summary_policy(out):
    return json.loads((out / "summary.json").read_text())["policy"]


def test_clusters_build_writes_folder(tmp_path, capsys):
    step, layer = _cluster_inputs(tmp_path)
    out = tmp_path / "out"
    clusters = _cluster(step, layer, out, "--min-score", "0.9")
    assert clusters == [["104M", "112M"], ["118L"]]
    summary = json.loads((out / "summary.json").read_text())
    assert summary["step"] == "cluster"
    assert summary["input"] == str(layer.resolve())
    assert sorted(p.name for p in out.iterdir()) == [
        "clusters.json",
        "summary.json",
    ]
    assert f"-> {out}" in capsys.readouterr().out


def test_clusters_build_has_no_pairs_flag(tmp_path, capsys):
    step, layer = _cluster_inputs(tmp_path)
    with pytest.raises(SystemExit) as exc:
        _cluster(step, layer, tmp_path / "o", "--pairs", "x.json")
    assert exc.value.code == 2


def test_clusters_build_accepts_bare_similarity_table(tmp_path):
    step, layer = _cluster_inputs(tmp_path)
    out = tmp_path / "out"
    main(
        ["clusters", "build", str(layer / "layer.parquet"), str(out)]
        + ["--structures", str(step), "--min-score", "0.9"]
        + ["--similarity-items", "entry"]
    )
    assert json.loads((out / "clusters.json").read_text())


def test_clusters_build_refuses_existing_output(tmp_path):
    step, layer = _cluster_inputs(tmp_path)
    out = tmp_path / "out"
    _cluster(step, layer, out, "--min-score", "0.9")
    with pytest.raises(SystemExit, match="clusters build: "):
        _cluster(step, layer, out, "--min-score", "0.9")
    _cluster(step, layer, out, "--min-score", "0.9", "--overwrite")


def test_cluster_reads_hit_filter_yaml_and_records_it(tmp_path):
    step, layer = _cluster_inputs(tmp_path)
    hit_filter = tmp_path / "filter.yaml"
    hit_filter.write_text("min_score: 0.99\nmin_coverage: 0.5\n")
    output = tmp_path / "out"

    clusters = _cluster(step, layer, output, "--hit-filter", str(hit_filter))

    assert clusters == [["104M"], ["112M"], ["118L"]]  # 0.95 < 0.99
    provenance = _summary_policy(output)
    [recorded] = provenance["layers"]
    assert recorded["hit_filter"]["min_score"] == 0.99
    assert recorded["hit_filter"]["min_coverage"] == 0.5
    assert recorded["similarity_layer"] == str(layer.resolve())
    assert recorded["items"] == "entry"
    assert "search" not in provenance


def test_cluster_flag_overrides_hit_filter_yaml(tmp_path):
    step, layer = _cluster_inputs(tmp_path)
    hit_filter = tmp_path / "filter.yaml"
    hit_filter.write_text("min_score: 0.99\n")

    clusters = _cluster(
        step,
        layer,
        tmp_path / "out",
        "--hit-filter",
        str(hit_filter),
        "--min-score",
        "0.9",
    )

    assert ["104M", "112M"] in clusters


def test_cluster_requires_a_threshold(tmp_path):
    step, layer = _cluster_inputs(tmp_path)

    with pytest.raises(SystemExit, match="--min-score"):
        _cluster(step, layer, tmp_path / "out")


def _chain_rows(*pairs):
    return [{"item_id_1": a, "item_id_2": b, "score": 0.9} for a, b in pairs]


def test_cluster_chain_layer_with_copies_and_singletons(tmp_path):
    step, layer = _cluster_inputs(tmp_path, _chain_rows(("104M_A", "112M_A")), items="chain")

    clusters = _cluster(step, layer, tmp_path / "out", "--min-score", "0.5")

    assert clusters == [["104M_A", "112M_A", "112M_B"], ["118L_A"]]


def test_cluster_rolls_chain_layer_up_to_entries(tmp_path):
    step, layer = _cluster_inputs(tmp_path, _chain_rows(("112M_B", "118L_A")), items="chain")

    clusters = _cluster(
        step,
        layer,
        tmp_path / "out",
        "--min-score",
        "0.5",
        "--items",
        "entry",
    )

    assert clusters == [["104M"], ["112M", "118L"]]


def test_cluster_layer_with_no_matched_rows_gives_singletons(tmp_path):
    step, layer = _cluster_inputs(tmp_path, rows=[], items="entry")

    clusters = _cluster(step, layer, tmp_path / "out", "--min-score", "0.5")

    assert clusters == [["104M"], ["112M"], ["118L"]]


def test_cluster_drops_edges_outside_smaller_item_list(tmp_path):
    step, layer = _cluster_inputs(
        tmp_path,
        [{"item_id_1": "104M", "item_id_2": "999X", "score": 0.9}],
    )
    output = tmp_path / "out"

    _cluster(step, layer, output, "--min-score", "0.5")

    provenance = _summary_policy(output)
    assert provenance["n_edges_unknown_ids"] == 1


def test_cluster_rejects_non_similarity_layer(tmp_path):
    step, _ = _cluster_inputs(tmp_path)
    labels = tmp_path / "labels"
    labels.mkdir()
    (labels / "summary.json").write_text(json.dumps({"policy": {"template": "chain_labels"}}))
    with pytest.raises(SystemExit, match="similarity"):
        _cluster(step, labels, tmp_path / "out", "--min-score", "0.5")


@pytest.mark.parametrize("items", ["interface", "chain"])
def test_cluster_rejects_items_other_than_entry_rollup(tmp_path, items):
    step, layer = _cluster_inputs(tmp_path)  # an entry layer
    with pytest.raises(SystemExit, match="--items"):
        _cluster(
            step,
            layer,
            tmp_path / "out",
            "--min-score",
            "0.5",
            "--items",
            items,
        )


def test_python_m_pandora_runs_cli():
    result = subprocess.run(
        [sys.executable, "-m", "pandora", "--help"],
        capture_output=True,
        text=True,
        check=True,
    )
    assert "canonicalise" in result.stdout


def test_read_structures_dir_reads_flat_mirror_and_step_folders(tmp_path):
    src = FIXTURES_DIR / "04" / "104m.cif"
    flat = tmp_path / "flat"
    flat.mkdir()
    shutil.copy(src, flat / "104m.cif")
    mirror = tmp_path / "mirror"
    (mirror / "04").mkdir(parents=True)
    shutil.copy(src, mirror / "04" / "104m.cif")
    step = tmp_path / "step"
    (step / "structures" / "04").mkdir(parents=True)
    shutil.copy(src, step / "structures" / "04" / "104m.cif")
    for folder in (flat, mirror, step):
        assert [s.entry_id for s in read_structures_dir(folder)] == ["104M"]


_UNSORTED = [
    {"entry_id": "2xyz", "n": 1},
    {"entry_id": "1ABC", "n": 2},
    {"entry_id": "2XYZ", "n": 3},
    {"entry_id": None, "n": 4},
    {"entry_id": "1abc", "n": 5},
]


@pytest.mark.parametrize("suffix", [".jsonl", ".parquet"])
def test_rows_by_entry_groups_unsorted_rows(tmp_path, suffix):
    path = tmp_path / f"rows{suffix}"
    if suffix == ".jsonl":
        path.write_text("".join(json.dumps(r) + "\n" for r in _UNSORTED))
    else:
        import pyarrow as pa
        import pyarrow.parquet as pq

        pq.write_table(pa.Table.from_pylist(_UNSORTED), path)
    groups = [(entry, [row["n"] for row in rows]) for entry, rows in rows_by_entry(path)]
    # Sorted by entry, case-insensitive, file order kept within an entry;
    # a null entry_id groups as "NONE", as resolve_layer_rows sees it.
    assert groups == [("1ABC", [2, 5]), ("2XYZ", [1, 3]), ("NONE", [4])]


@pytest.mark.parametrize("table_format", ["jsonl", "parquet"])
def test_table_writer_types_columns_across_chunks(tmp_path, monkeypatch, table_format):
    monkeypatch.setattr(_io, "_CHUNK_ROWS", 2)
    rows = [
        {"a": 1, "b": None, "c": "x"},
        {"a": 2, "b": None, "c": "y"},
        {"a": 3.5, "b": "late", "c": 7},  # c mixes text and numbers
    ]
    with TableWriter(tmp_path, "layer", table_format) as writer:
        for row in rows:
            writer.write(row)
    assert writer.rows == 3
    assert sorted(p.name for p in tmp_path.iterdir()) == [f"layer.{table_format}"]
    assert list(read_rows(tmp_path / f"layer.{table_format}")) == [
        {"a": 1, "b": None, "c": "x"},
        {"a": 2, "b": None, "c": "y"},
        {"a": 3.5, "b": "late", "c": "7"},
    ]


def test_table_writer_writes_no_file_without_rows_or_on_error(tmp_path):
    with TableWriter(tmp_path, "empty", "parquet"):
        pass
    with pytest.raises(RuntimeError), TableWriter(tmp_path, "x", "jsonl") as w:
        w.write({"a": 1})
        raise RuntimeError
    assert list(tmp_path.iterdir()) == []


def _jsonl(path):
    return [json.loads(line) for line in path.read_text().splitlines()]


def test_structures_canonicalise_single_file_input(tmp_path):
    out = tmp_path / "canon"
    main(
        ["structures", "canonicalise", str(FIXTURES_DIR / "04/104m.cif")]
        + [str(out), "--policy", str(CANON_POLICY)]
        + ["--table-format", "jsonl"]
    )
    assert (out / "structures/04/104m.cif").exists()
    assert (out / "summary.json").exists()


def test_canonicalise_writes_step_folder(tmp_path):
    raw = tmp_path / "raw"
    raw.mkdir()
    shutil.copy(FIXTURES_DIR / "04" / "104m.cif", raw / "104m.cif")
    (raw / "bad.cif").write_text("garbage\n")
    out = tmp_path / "canon"
    _canonicalise(raw, out)
    assert (out / "structures" / "04" / "104m.cif").exists()
    entries = _jsonl(out / "entries.jsonl")
    assert [e["entry_id"] for e in entries] == ["104M"]
    assert entries[0]["structure_path"] == "structures/04/104m.cif"
    mappings = _jsonl(out / "mappings.jsonl")
    assert mappings[0]["entry_id"] == "104M"
    assert mappings[0]["chain_id_mapping"]["items"]
    failures = _jsonl(out / "failures.jsonl")
    assert [Path(f["path"]).name for f in failures] == ["bad.cif"]
    summary = json.loads((out / "summary.json").read_text())
    assert summary["counts"] == {
        "entries_failed": 1,
        "entries_in": 2,
        "entries_kept": 1,
    }
    assert not (out / "canonicalisation_provenance.json").exists()
    assert not (out / "canonicalisation_mappings.json").exists()


def test_canonicalise_reads_entries_file_and_writes_parquet(tmp_path):
    entries = tmp_path / "entries.txt"
    entries.write_text(str(FIXTURES_DIR / "04" / "104m.cif") + "\n")
    out = tmp_path / "canon"
    main(["structures", "canonicalise", str(entries), str(out)] + ["--policy", str(CANON_POLICY)])
    rows = read_records(out / "entries.parquet", CanonicalisationEntryRecord)
    assert [r.entry_id for r in rows] == ["104M"]
    summary = json.loads((out / "summary.json").read_text())
    assert summary["input"] == str(entries.resolve())


_WORKER_FIXTURES = ["1r2x", "1al4", "179d", "13qn", "13sd", "1a02", "1a7f"]


def _canonicalise_then_curate(raw: Path, policy: Path, root: Path, workers: int) -> Path:
    """Run canonicalise then curate on raw with `workers`; return root."""

    common = ["--table-format", "jsonl", "--workers", str(workers)]
    main(["structures", "canonicalise", str(raw), str(root / "canon"), "--policy", str(policy)]
         + common)  # fmt: skip
    main(["structures", "curate", str(root / "canon"), str(root / "cur")]
         + ["--policy", str(CURATION_POLICY), *common])  # fmt: skip
    return root


def _without_times(rows: list[dict]) -> list[dict]:
    """Rows without their `*_at` timestamps."""

    return [{k: v for k, v in row.items() if not k.endswith("_at")} for row in rows]


def test_workers_match_sequential(tmp_path):
    raw = tmp_path / "raw"
    raw.mkdir()
    for entry in _WORKER_FIXTURES:
        shutil.copy(FIXTURES_DIR / entry[1:3] / f"{entry}.cif", raw / f"{entry}.cif")
    shutil.copy(raw / "1al4.cif", raw / "zz_dup.cif")  # same entry id: a duplicate failure
    policy = tmp_path / "canon.yaml"
    # 13sd and 1a02 go over: the TooLarge path runs in the workers too.
    policy.write_text(CANON_POLICY.read_text() + "\nmax_atoms: 2600\n")

    one = _canonicalise_then_curate(raw, policy, tmp_path / "one", workers=1)
    three = _canonicalise_then_curate(raw, policy, tmp_path / "three", workers=3)

    for step in ("canon", "cur"):
        files_one = sorted(p.relative_to(one / step) for p in (one / step).rglob("*.cif"))
        files_three = sorted(p.relative_to(three / step) for p in (three / step).rglob("*.cif"))
        assert files_one == files_three and files_one
        for rel in files_one:
            assert (one / step / rel).read_bytes() == (three / step / rel).read_bytes(), rel
        for name in ("entries", "chains", "exclusions", "chain_copies"):
            path = one / step / f"{name}.jsonl"
            if path.exists():
                assert _without_times(_jsonl(path)) == _without_times(
                    _jsonl(three / step / f"{name}.jsonl")
                ), (step, name)
        for name in ("failures.jsonl", "mappings.jsonl"):
            path = one / step / name
            if path.exists():
                assert path.read_text() == (three / step / name).read_text(), (step, name)
        summary_one = json.loads((one / step / "summary.json").read_text())
        summary_three = json.loads((three / step / "summary.json").read_text())
        assert summary_one["counts"] == summary_three["counts"], step

    canon_counts = json.loads((one / "canon" / "summary.json").read_text())["counts"]
    assert canon_counts["entries_too_large"] == 2
    assert canon_counts["entries_failed"] == 3  # 13sd and 1a02 too large + the duplicate


def test_curate_flat_folder_and_everything_excluded(tmp_path):
    raw = tmp_path / "raw"
    raw.mkdir()
    shutil.copy(FIXTURES_DIR / "04" / "104m.cif", raw / "104m.cif")
    strict = tmp_path / "strict.yaml"
    strict.write_text(
        "policy_id: s\npolicy_name: s\npolicy_version: '1'\nquality_rules:\n  max_resolution: 1.0\n"
    )
    out = tmp_path / "strict"
    main(
        ["structures", "curate", str(raw), str(out), "--policy", str(strict)]
        + ["--table-format", "jsonl"]
    )
    assert not (out / "entries.jsonl").exists()
    assert not (out / "chains.jsonl").exists()
    exclusions = _jsonl(out / "exclusions.jsonl")
    assert exclusions[0]["reason_code"] == "RESOLUTION_THRESHOLD"
    summary = json.loads((out / "summary.json").read_text())
    assert summary["counts"]["entries_kept"] == 0
    assert summary["previous_summary"] is None


def test_curate_fills_copy_of_from_canonicalise_folder(tmp_path):
    # 1ayi's assembly 1 has a symmetry copy A_2 of chain A.
    canon = tmp_path / "canon.yaml"
    canon.write_text(
        "policy_id: c\npolicy_name: c\npolicy_version: '1'\n"
        "assembly_rules:\n  strategy: standardize_biological_assembly\n"
        "  preferred_assembly_source: first\n"
    )
    _, curated_dir = _canonicalise_and_curate(tmp_path, "ay/1ayi.cif", canon=canon)
    rows = {r["chain_id"]: r for r in _jsonl(curated_dir / "chains.jsonl")}
    assert rows["A-2"]["copy_of"] == "A"
    assert rows["A"]["copy_of"] is None


def test_steps_accept_relative_output_dirs(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    canonical_dir, curated_dir = _canonicalise_and_curate(Path("."))
    assert _jsonl(canonical_dir / "entries.jsonl")[0]["structure_path"] == (
        "structures/04/104m.cif"
    )
    assert _jsonl(curated_dir / "entries.jsonl")[0]["structure_path"] == ("structures/04/104m.cif")


def _canonicalise(raw, out, *extra, policy=None):
    main(
        ["structures", "canonicalise", str(raw), str(out)]
        + ["--policy", str(policy or CANON_POLICY)]
        + ["--table-format", "jsonl", *extra]
    )


def test_step_refuses_non_empty_output_dir_unless_overwrite(tmp_path):
    raw = tmp_path / "raw"
    raw.mkdir()
    shutil.copy(FIXTURES_DIR / "04" / "104m.cif", raw / "104m.cif")
    out = tmp_path / "canon"
    _canonicalise(raw, out)
    (raw / "104m.cif").unlink()
    shutil.copy(FIXTURES_DIR / "0k" / "10kz.cif", raw / "10kz.cif")
    with pytest.raises(SystemExit):
        _canonicalise(raw, out)
    (out / "notes.txt").write_text("mine")
    _canonicalise(raw, out, "--overwrite")
    assert not (out / "structures" / "04" / "104m.cif").exists()
    assert [e["entry_id"] for e in _jsonl(out / "entries.jsonl")] == ["10KZ"]
    assert (out / "notes.txt").read_text() == "mine"


def test_step_checks_parquet_support_before_running(tmp_path, monkeypatch):
    raw = tmp_path / "raw"
    raw.mkdir()
    shutil.copy(FIXTURES_DIR / "04" / "104m.cif", raw / "104m.cif")
    monkeypatch.setitem(sys.modules, "pandas", None)
    out = tmp_path / "canon"
    with pytest.raises(SystemExit) as exc:
        main(["structures", "canonicalise", str(raw), str(out)] + ["--policy", str(CANON_POLICY)])
    assert "--table-format jsonl" in str(exc.value)
    assert not (out / "structures").exists()


def test_step_skips_duplicate_entries(tmp_path):
    raw = tmp_path / "raw"
    (raw / "04").mkdir(parents=True)
    shutil.copy(FIXTURES_DIR / "04" / "104m.cif", raw / "104m.cif")
    shutil.copy(FIXTURES_DIR / "04" / "104m.cif", raw / "04" / "104m.cif")
    out = tmp_path / "canon"
    _canonicalise(raw, out)
    assert [e["entry_id"] for e in _jsonl(out / "entries.jsonl")] == ["104M"]
    failures = _jsonl(out / "failures.jsonl")
    assert [f["error_type"] for f in failures] == ["DuplicateEntry"]


def test_step_names_outputs_by_entry_id(tmp_path):
    raw = tmp_path / "raw"
    raw.mkdir()
    data = (FIXTURES_DIR / "04" / "104m.cif").read_bytes()
    (raw / "104m_updated.cif.gz").write_bytes(gzip.compress(data))
    (raw / "entries.txt").write_text("104m_updated.cif.gz\n")
    canon = tmp_path / "canon"
    _canonicalise(raw / "entries.txt", canon)
    assert (canon / "structures" / "04" / "104m.cif").exists()
    assert [e["entry_id"] for e in _jsonl(canon / "entries.jsonl")] == ["104M"]


def _fake_fetch(monkeypatch, bad=()):
    """Serve fixtures for 104m/112m instead of the network."""

    def download(url):
        entry = url.rsplit("/", 1)[-1][:4].lower()
        if entry in bad or "bad1" in url.lower():
            raise RuntimeError("not found")
        return (FIXTURES_DIR / entry[1:3] / f"{entry}.cif").read_bytes()

    monkeypatch.setattr("pandora.ingestion.mmcif._download", download)


def _fetch(*args):
    main(["entries", "fetch", *args, "--provider", "pdb", "--no-cache"])


def test_fetch_writes_entries_txt(tmp_path, monkeypatch):
    _fake_fetch(monkeypatch)
    raw = tmp_path / "raw"
    _fetch("104m", str(raw))
    assert read_entry_paths(raw / "entries.txt") == [(raw / "104m.cif").resolve()]
    summary = json.loads((raw / "summary.json").read_text())
    assert summary["step"] == "fetch"


def test_entries_fetch_adds_to_existing_folder(tmp_path, monkeypatch):
    _fake_fetch(monkeypatch)
    raw = tmp_path / "raw"
    _fetch("104m", str(raw))
    _fetch("112m", str(raw))
    names = [p.name for p in read_entry_paths(raw / "entries.txt")]
    assert names == ["104m.cif", "112m.cif"]
    counts = json.loads((raw / "summary.json").read_text())["counts"]
    assert counts == {"fetched": 1, "failed": 0, "entries_total": 2}


def test_entries_fetch_partial_rerun_keeps_previous(tmp_path, monkeypatch):
    _fake_fetch(monkeypatch)
    raw = tmp_path / "raw"
    _fetch("104m", str(raw))
    _fetch("112m", "bad1", str(raw), "--allow-partial")
    names = [p.name for p in read_entry_paths(raw / "entries.txt")]
    assert names == ["104m.cif", "112m.cif"]
    recorded = json.loads((raw / "ingestion_provenance.json").read_text())
    assert set(recorded) == {"104M", "112M"}
    counts = json.loads((raw / "summary.json").read_text())["counts"]
    assert counts["failed"] == 1


def test_entries_fetch_ids_file(tmp_path, monkeypatch):
    _fake_fetch(monkeypatch)
    ids = tmp_path / "ids.txt"
    ids.write_text("# c\n112m\n")
    raw = tmp_path / "raw"
    _fetch("104m", str(raw), "--ids", str(ids))
    assert len(read_entry_paths(raw / "entries.txt")) == 2


def test_entries_fetch_without_ids_exits(tmp_path):
    with pytest.raises(SystemExit, match="entries fetch: "):
        main(["entries", "fetch", str(tmp_path / "raw")])


def test_entries_fetch_failure_is_one_line(tmp_path, monkeypatch):
    _fake_fetch(monkeypatch)
    with pytest.raises(SystemExit) as info:
        _fetch("BAD1", str(tmp_path / "raw"))
    assert str(info.value).startswith("entries fetch: BAD1")


def test_entries_scan_glob_with_ids(tmp_path):
    ids = tmp_path / "ids.txt"
    ids.write_text("104M\n")
    _scan(
        str(FIXTURES_DIR),
        str(tmp_path / "ing"),
        "--glob",
        "*/*.cif",
        "--ids",
        str(ids),
    )
    paths = read_entry_paths(tmp_path / "ing" / "entries.txt")
    assert [p.name for p in paths] == ["104m.cif"]


def test_entries_scan_rejects_missing_input_dir(tmp_path):
    for find in (["--glob", "*.cif"], ["--path-template", "{id}.cif"]):
        with pytest.raises(SystemExit, match="not a folder"):
            _scan(str(tmp_path / "missing"), str(tmp_path / "ing"), *find)


def test_curate_duplicate_check_ignores_case(tmp_path):
    raw = tmp_path / "raw"
    raw.mkdir()
    text = (FIXTURES_DIR / "04" / "104m.cif").read_text()
    (raw / "a.cif").write_text(text)
    (raw / "b.cif").write_text(text.replace("data_104M", "data_104m", 1))
    policy = tmp_path / "curate.yaml"
    policy.write_text("policy_id: c\npolicy_name: c\npolicy_version: '1'\n")
    out = tmp_path / "curated"
    main(
        ["structures", "curate", str(raw), str(out)]
        + ["--policy", str(policy), "--table-format", "jsonl"]
    )
    failures = _jsonl(out / "failures.jsonl")
    assert [f["error_type"] for f in failures] == ["DuplicateEntry"]


def _step_folder(tmp_path):
    """A step folder holding 1a2c; returns its path."""

    structures = tmp_path / "curated" / "structures" / "a2"
    structures.mkdir(parents=True)
    shutil.copy(FIXTURES_DIR / "a2" / "1a2c.cif", structures / "1a2c.cif")
    return tmp_path / "curated"


def _compute(folder, out, *extra):
    main(["annotations", "contacts", str(folder), str(out)] + ["--table-format", "jsonl", *extra])


def _compute_ligands(folder, out, *extra):
    main(
        ["annotations", "ligand-contacts", str(folder), str(out)]
        + ["--table-format", "jsonl", *extra]
    )


def test_annotations_contacts_writes_contact_layer(tmp_path):
    out = tmp_path / "annotations" / "interfaces"
    _compute(_step_folder(tmp_path), out, "--atom-set", "heavy")

    rows = read_records(out / "layer.jsonl", ResidueContactRow)
    assert len(rows) == 74 + 21 + 25
    summary = json.loads((out / "summary.json").read_text())
    assert summary["step"] == "annotation_compute"
    assert summary["policy"]["template"] == "residue_contacts"
    assert summary["policy"]["tool"] == "pandora"
    assert summary["policy"]["parameters"] == {
        "distance_cutoff": 4.0,
        "atom_set": "heavy",
        "polymer_types": None,
    }
    assert summary["counts"] == {"entries": 1, "rows": 120}


def test_annotations_ligand_contacts_settings(tmp_path):
    out = tmp_path / "ligands"
    _compute_ligands(
        _step_folder(tmp_path),
        out,
        "--distance-cutoff",
        "5.0",
        "--include-waters",
    )

    summary = json.loads((out / "summary.json").read_text())
    assert summary["policy"]["parameters"] == {
        "distance_cutoff": 5.0,
        "include_waters": True,
    }
    assert read_records(out / "layer.jsonl", ResidueContactRow)


def test_annotations_contacts_rejects_ligand_flag(tmp_path, capsys):
    with pytest.raises(SystemExit) as exc:
        _compute(_step_folder(tmp_path), tmp_path / "out", "--include-waters")
    assert exc.value.code == 2


def test_annotations_contacts_accepts_a_single_file(tmp_path):
    out = tmp_path / "out"
    main(
        ["annotations", "contacts", str(FIXTURES_DIR / "a2" / "1a2c.cif")]
        + [str(out), "--table-format", "jsonl"]
    )
    summary = json.loads((out / "summary.json").read_text())
    assert summary["counts"]["entries"] == 1


def test_annotations_contacts_refuses_existing_layer(tmp_path):
    folder = _step_folder(tmp_path)
    out = tmp_path / "out"
    _compute_ligands(folder, out)
    with pytest.raises(SystemExit, match="annotations ligand-contacts"):
        _compute_ligands(folder, out)
    _compute_ligands(folder, out, "--overwrite")


def test_compute_and_import_give_same_interface_records(tmp_path):
    folder = _step_folder(tmp_path)
    computed = tmp_path / "computed"
    _compute(folder, computed)
    # The same contacts as a tool would give them: author naming only,
    # lowercase entry id, sides swapped.
    table = tmp_path / "tool.jsonl"
    table.write_text(
        "".join(
            json.dumps(
                {
                    "entry_id": r.entry_id.lower(),
                    "auth_chain_id_1": r.auth_chain_id_2,
                    "auth_seq_id_1": r.auth_seq_id_2,
                    "ins_code_1": r.ins_code_2,
                    "auth_chain_id_2": r.auth_chain_id_1,
                    "auth_seq_id_2": r.auth_seq_id_1,
                    "ins_code_2": r.ins_code_1,
                }
            )
            + "\n"
            for r in read_records(computed / "layer.jsonl", ResidueContactRow)
        )
    )
    (tmp_path / "d.yaml").write_text("name: tool\ntemplate: residue_contacts\ntool: T\n")
    imported = tmp_path / "imported"
    main(
        ["annotations", "import", str(table), str(imported)]
        + ["--structures", str(folder)]
        + ["--description", str(tmp_path / "d.yaml")]
        + ["--table-format", "jsonl"]
    )

    a = extract_interface_records(read_records(computed / "layer.jsonl", ResidueContactRow))
    b = extract_interface_records(read_records(imported / "layer.jsonl", ResidueContactRow))
    assert a == b
    assert len(a) == 3


class _Captured(Exception):
    pass


def test_cluster_reads_contact_layer(tmp_path, monkeypatch):
    folder = _step_folder(tmp_path)
    _write_jsonl(folder / "entries.jsonl", [{"entry_id": "1A2C"}])
    _write_jsonl(
        folder / "chains.jsonl",
        [{"entry_id": "1A2C", "chain_id": c} for c in "ABCD"],
    )
    contacts = tmp_path / "interfaces"
    _compute(folder, contacts)
    row = {
        "item_id_1": "1A2C_A",
        "item_id_2": "1A2C_B",
        "score": 0.9,
        "start_1": 1,
        "end_1": 50,
        "start_2": 1,
        "end_2": 50,
    }
    layer = _similarity_layer(tmp_path / "struct", [row], "chain")
    captured = {}

    def fake_edges(batches, hit_filter, interface_residues=None):
        captured["residues"] = interface_residues
        raise _Captured

    monkeypatch.setattr("pandora.cli._io.similarity_edges", fake_edges)
    hit_filter = tmp_path / "filter.yaml"
    hit_filter.write_text("min_interface_coverage: 0.5\n")
    with pytest.raises(_Captured):
        main(
            ["clusters", "build", str(layer), str(tmp_path / "out")]
            + ["--hit-filter", str(hit_filter)]
            + ["--contacts", str(contacts), "--structures", str(folder)]
        )

    residues = captured["residues"]
    assert set(residues) == {"1A2C_A", "1A2C_B", "1A2C_C", "1A2C_D"}
    assert all(residues.values())


def test_cluster_interface_layer_takes_items_from_contacts(tmp_path):
    contacts = tmp_path / "contacts"
    contacts.mkdir()
    _write_jsonl(
        contacts / "layer.jsonl",
        [
            {"entry_id": "1A2C", "chain_id_1": a, "chain_id_2": b} | {"seq_id_1": 1, "seq_id_2": 2}
            for a, b in (("A", "B"), ("B", "C"), ("B", "D"))
        ],
    )
    (contacts / "summary.json").write_text(json.dumps({"policy": {"template": "residue_contacts"}}))
    layer = _similarity_layer(
        tmp_path / "ifaces",
        [{"item_id_1": "1A2C_A_B", "item_id_2": "1A2C_B_C", "score": 0.9}],
        "interface",
    )
    output = tmp_path / "out"
    main(
        ["clusters", "build", str(layer), str(output), "--min-score", "0.5"]
        + ["--contacts", str(contacts)]
    )

    clusters = [c["components"] for c in json.loads((output / "clusters.json").read_text())]
    assert clusters == [["1A2C_A_B", "1A2C_B_C"], ["1A2C_B_D"]]


def _rollup_contacts(tmp_path):
    """A contact layer with interfaces 1AAA_A_B, 2BBB_C_D and 3CCC_E_F."""

    contacts = tmp_path / "contacts"
    contacts.mkdir()
    _write_jsonl(
        contacts / "layer.jsonl",
        [
            {"entry_id": e, "chain_id_1": a, "chain_id_2": b} | {"seq_id_1": 1, "seq_id_2": 2}
            for e, a, b in (("1AAA", "A", "B"), ("2BBB", "C", "D")) + (("3CCC", "E", "F"),)
        ],
    )
    (contacts / "summary.json").write_text(json.dumps({"policy": {"template": "residue_contacts"}}))
    return contacts


def _rollup_cluster(tmp_path, contacts, layers, *extra):
    output = tmp_path / "out"
    main(
        ["clusters", "build", *map(str, layers), str(output)]
        + ["--items", "interface", "--contacts", str(contacts), *extra]
    )
    clusters = json.loads((output / "clusters.json").read_text())
    return [c["components"] for c in clusters], _summary_policy(output)


def test_cluster_rolls_chain_layer_up_to_interfaces(tmp_path):
    contacts = _rollup_contacts(tmp_path)
    tm = _similarity_layer(
        tmp_path / "tm",
        _chain_rows(("1AAA_A", "2BBB_D"), ("9ZZZ_A", "3CCC_E")) + _chain_rows(("9ZZZ_A", "1AAA_A")),
        "chain",
    )

    clusters, provenance = _rollup_cluster(tmp_path, contacts, [tm], "--min-score", "0.5")

    # 9ZZZ_A is in no interface, so it does not join 3CCC_E_F.
    assert clusters == [["1AAA_A_B", "2BBB_C_D"], ["3CCC_E_F"]]
    assert provenance["layers"][0]["items"] == "chain"
    assert provenance["layers"][0]["n_edges"] == 3


def _chain_reps(path, mapping):
    """A representatives.json mapping each chain to its representative."""

    groups: dict[str, list[str]] = {}
    for chain, rep in mapping.items():
        groups.setdefault(rep, []).append(chain)
    path.write_text(
        json.dumps(
            [{"representative": r, "members": m, "n_members": len(m)} for r, m in groups.items()]
        )
    )
    return path


_ROLLUP_CHAINS = ["1AAA_A", "1AAA_B", "2BBB_C", "2BBB_D", "3CCC_E", "3CCC_F"]


def test_cluster_chain_representatives_joins_members(tmp_path):
    contacts = _rollup_contacts(tmp_path)
    mapping = dict(zip(_ROLLUP_CHAINS, _ROLLUP_CHAINS, strict=True))
    mapping |= {"1AAA_A": "9R_X", "2BBB_D": "8R_Y"}
    reps = _chain_reps(tmp_path / "reps.json", mapping)
    tm = _similarity_layer(tmp_path / "tm", _chain_rows(("9R_X", "8R_Y")), "chain")

    clusters, provenance = _rollup_cluster(
        tmp_path,
        contacts,
        [tm],
        *["--min-score", "0.5", "--chain-representatives", str(reps)],
    )

    assert clusters == [["1AAA_A_B", "2BBB_C_D"], ["3CCC_E_F"]]
    assert provenance["chain_representatives"] == str(reps.resolve())


def test_clusters_build_chain_representatives_accepts_folder(tmp_path):
    contacts = _rollup_contacts(tmp_path)
    mapping = dict(zip(_ROLLUP_CHAINS, _ROLLUP_CHAINS, strict=True))
    mapping["2BBB_C"] = "1AAA_A"
    folder = tmp_path / "reps"
    folder.mkdir()
    _chain_reps(folder / "representatives.json", mapping)
    iface = _similarity_layer(tmp_path / "iface", None, "interface")

    clusters, _ = _rollup_cluster(
        tmp_path,
        contacts,
        [iface],
        *["--min-score", "0.5", "--chain-representatives", str(folder)],
    )

    assert clusters == [["1AAA_A_B", "2BBB_C_D"], ["3CCC_E_F"]]


def test_cluster_chain_representatives_without_chain_layer(tmp_path):
    # Dimers sharing a representative link even with no chain layer.
    contacts = _rollup_contacts(tmp_path)
    mapping = dict(zip(_ROLLUP_CHAINS, _ROLLUP_CHAINS, strict=True))
    mapping["2BBB_C"] = "1AAA_A"
    reps = _chain_reps(tmp_path / "reps.json", mapping)
    iface = _similarity_layer(tmp_path / "iface", None, "interface")

    clusters, _ = _rollup_cluster(
        tmp_path,
        contacts,
        [iface],
        *["--min-score", "0.5", "--chain-representatives", str(reps)],
    )

    assert clusters == [["1AAA_A_B", "2BBB_C_D"], ["3CCC_E_F"]]


def test_cluster_chain_representatives_missing_chain_exits(tmp_path):
    contacts = _rollup_contacts(tmp_path)
    mapping = {c: c for c in _ROLLUP_CHAINS if c != "3CCC_F"}
    reps = _chain_reps(tmp_path / "reps.json", mapping)
    tm = _similarity_layer(tmp_path / "tm", _chain_rows(), "chain")
    with pytest.raises(SystemExit, match="3CCC_F"):
        _rollup_cluster(
            tmp_path,
            contacts,
            [tm],
            *["--min-score", "0.5", "--chain-representatives", str(reps)],
        )


def test_cluster_chain_representatives_needs_interface_items(tmp_path):
    step, layer = _cluster_inputs(tmp_path, _chain_rows(("104M_A", "112M_A")), items="chain")
    reps = _chain_reps(tmp_path / "reps.json", {"104M_A": "104M_A"})
    with pytest.raises(SystemExit, match="--items interface"):
        _cluster(
            step,
            layer,
            tmp_path / "out",
            *["--min-score", "0.5", "--chain-representatives", str(reps)],
        )


def test_cluster_joins_several_layers(tmp_path):
    contacts = _rollup_contacts(tmp_path)
    tm = _similarity_layer(tmp_path / "tm", _chain_rows(("1AAA_A", "2BBB_D")), "chain")
    rows = [
        {"item_id_1": "2BBB_C_D", "item_id_2": "3CCC_E_F", "score": 0.3},
    ]
    iface = _similarity_layer(tmp_path / "iface", rows, "interface")
    args = ["--min-score", "0.5", "--min-score", "0.2"]

    clusters, provenance = _rollup_cluster(tmp_path, contacts, [tm, iface], *args)

    assert clusters == [["1AAA_A_B", "2BBB_C_D", "3CCC_E_F"]]
    assert [
        (layer["hit_filter"]["min_score"], layer["n_edges"]) for layer in provenance["layers"]
    ] == [(0.5, 1), (0.2, 1)]

    # One --min-score applies to every layer: 0.3 < 0.5 drops the link.
    clusters, _ = _rollup_cluster(
        tmp_path,
        contacts,
        [tm, iface],
        *["--min-score", "0.5", "--overwrite"],
    )
    assert clusters == [["1AAA_A_B", "2BBB_C_D"], ["3CCC_E_F"]]


def test_cluster_threshold_count_must_match_layers(tmp_path):
    contacts = _rollup_contacts(tmp_path)
    tm = _similarity_layer(tmp_path / "tm", _chain_rows(), "chain")
    with pytest.raises(SystemExit, match="once per"):
        _rollup_cluster(
            tmp_path,
            contacts,
            [tm, tm],
            *["--min-score", "0.5", "--min-score", "0.5"],
            *["--min-score", "0.5"],
        )


def test_cluster_rejects_non_contact_layer(tmp_path):
    step, layer = _cluster_inputs(tmp_path, _chain_rows(), items="chain")
    labels = tmp_path / "labels"
    labels.mkdir()
    (labels / "summary.json").write_text(json.dumps({"policy": {"template": "chain_labels"}}))
    with pytest.raises(SystemExit, match="residue_contacts"):
        _cluster(
            step,
            layer,
            tmp_path / "out",
            "--min-score",
            "0.5",
            "--contacts",
            str(labels),
        )


def test_cluster_entry_layer_needs_structures(tmp_path):
    _, layer = _cluster_inputs(tmp_path)
    with pytest.raises(SystemExit, match="clusters build: .*--structures"):
        main(["clusters", "build", str(layer), str(tmp_path / "out")] + ["--min-score", "0.5"])


def test_cluster_structures_without_tables_exits(tmp_path):
    step, layer = _cluster_inputs(tmp_path)
    (step / "chains.jsonl").unlink()
    with pytest.raises(SystemExit, match="no chains table; run `pandora"):
        _cluster(step, layer, tmp_path / "out", "--min-score", "0.5")


_LAYER_ROWS = [
    '{"entry_id":"1a2c","auth_chain_id":"L","auth_seq_id":"1","ins_code":"H","value":1.0}',
    '{"entry_id":"1A2C","chain_id":"A","seq_id":2,"value":2.0}',
    '{"entry_id":"1A2C","auth_chain_id":"H","auth_seq_id":"147","ins_code":"A","value":3.0}',
    '{"entry_id":"9XYZ","chain_id":"A","seq_id":1,"value":4.0}',
]


def _layer_inputs(tmp_path):
    """A curated step folder with 1a2c, a 4-row residue_values table, a
    description and a raw tool output; returns the import CLI args."""

    structures = tmp_path / "curated" / "structures" / "a2"
    structures.mkdir(parents=True)
    shutil.copy(FIXTURES_DIR / "a2" / "1a2c.cif", structures / "1a2c.cif")
    (tmp_path / "curated" / "summary.json").write_text("{}")
    (tmp_path / "cocada.yaml").write_text(
        'name: t\ntemplate: residue_values\ntool: T\ntool_version: "1"\nparameters: {cutoff: 5.0}\n'
    )
    (tmp_path / "raw").mkdir()
    (tmp_path / "raw" / "out.txt").write_text("raw tool output\n")
    (tmp_path / "t.jsonl").write_text("\n".join(_LAYER_ROWS) + "\n")
    return [
        str(tmp_path / "t.jsonl"),
        str(tmp_path / "annotations" / "t"),
        "--structures",
        str(tmp_path / "curated"),
        "--description",
        str(tmp_path / "cocada.yaml"),
        "--source-files",
        str(tmp_path / "raw"),
        "--table-format",
        "jsonl",
    ]


def test_annotations_import_writes_layer_folder(tmp_path):
    main(["annotations", "import", *_layer_inputs(tmp_path)])
    out = tmp_path / "annotations" / "t"
    matched = read_records(out / "layer.jsonl", LayerRow)
    assert [r.model_dump()["seq_id"] for r in matched] == [1, 2]
    unmatched = [r.model_dump()["reason"] for r in read_records(out / "unmatched.jsonl", LayerRow)]
    assert unmatched == ["no_coordinates", "entry_not_found"]
    summary = json.loads((out / "summary.json").read_text())
    assert summary["step"] == "annotation_import"
    assert summary["policy"]["template"] == "residue_values"
    assert summary["counts"] == {
        "rows_in": 4,
        "rows_matched": 2,
        "rows_unmatched": 2,
        "unmatched:entry_not_found": 1,
        "unmatched:no_coordinates": 1,
    }
    assert summary["previous_summary"].endswith("summary.json")
    assert (out / "source" / "out.txt").exists()


def test_annotations_import_refuses_existing_layer_without_overwrite(tmp_path):
    args = _layer_inputs(tmp_path)
    main(["annotations", "import", *args])
    with pytest.raises(SystemExit):
        main(["annotations", "import", *args])
    main(["annotations", "import", *args, "--overwrite"])


def test_annotations_import_missing_value_column_writes_nothing(tmp_path):
    args = _layer_inputs(tmp_path)
    (tmp_path / "t.jsonl").write_text('{"entry_id":"1A2C","chain_id":"A","seq_id":1}\n')
    with pytest.raises(SystemExit, match="value"):
        main(["annotations", "import", *args])
    assert not (tmp_path / "annotations" / "t").exists()


def test_annotations_import_empty_table(tmp_path):
    args = _layer_inputs(tmp_path)
    (tmp_path / "t.jsonl").write_text("")
    main(["annotations", "import", *args])
    out = tmp_path / "annotations" / "t"
    summary = json.loads((out / "summary.json").read_text())
    assert summary["counts"]["rows_in"] == 0
    assert not (out / "layer.jsonl").exists()


def test_annotations_import_parquet_with_mixed_type_columns(tmp_path):
    args = _layer_inputs(tmp_path)[:-2]  # default --table-format parquet
    (tmp_path / "t.jsonl").write_text(
        '{"entry_id":"1A2C","chain_id":"A","seq_id":1,"value":1,"note":1}\n'
        '{"entry_id":"1A2C","chain_id":"A","seq_id":"x","value":1,'
        '"note":"a"}\n'
        '{"entry_id":"1A2C","chain_id":"A","seq_id":999,"value":"n/a"}\n'
    )
    main(["annotations", "import", *args])
    out = tmp_path / "annotations" / "t"
    reasons = [r.model_dump()["reason"] for r in read_records(out / "unmatched.parquet", LayerRow)]
    assert reasons == ["bad_value", "residue_not_found"]
    assert (out / "summary.json").exists()


def test_annotations_import_refuses_similarity_layer(tmp_path):
    args = _layer_inputs(tmp_path)
    (tmp_path / "cocada.yaml").write_text("name: s\ntemplate: similarity\nitems: chain\ntool: R\n")
    (tmp_path / "t.jsonl").write_text("")
    with pytest.raises(SystemExit, match="pandora similarity import"):
        main(["annotations", "import", *args])
    assert not (tmp_path / "annotations" / "t").exists()


# Stands in for `mmseqs`: keeps the query FASTA, writes two hits.
FAKE_MMSEQS_CLI = """#!/bin/sh
if [ "$1" = version ]; then echo 15.6f452; exit 0; fi
cp "$2" "$(dirname "$0")/query.fasta"
printf '104M_A\\t112M_A\\t0.99\\t100\\t0.95\\t0.9\\n' > "$4"
printf '104M_A\\t999X_A\\t0.5\\t100\\t0.95\\t0.9\\n' >> "$4"
"""

# Stands in for `foldseek`: one hit between two chain files.
FAKE_FOLDSEEK_CLI = """#!/bin/sh
if [ "$1" = version ]; then echo 10.941cd33; exit 0; fi
printf '104m_A\\t112m_A\\t0.5\\t100\\t0.9\\t0.8\\t0.7\\t0.6\\t0.6\\t1\\t100\\t1\\t90\\n' > "$4"
"""


def _write_jsonl(path, rows):
    path.write_text("".join(json.dumps(row) + "\n" for row in rows))


def _similarity_step(tmp_path):
    """A step folder holding only tables: entries 104M, 112M; chains
    104M_A, 112M_A and 112M_B (a symmetry copy of 112M_A)."""

    folder = tmp_path / "curated"
    folder.mkdir()
    _write_jsonl(
        folder / "entries.jsonl",
        [
            {"entry_id": "104M", "structure_path": "s/104m.cif"},
            {"entry_id": "112M", "structure_path": "s/112m.cif"},
            {"entry_id": "118L", "structure_path": None},
        ],
    )
    _write_jsonl(
        folder / "chains.jsonl",
        [
            {"entry_id": "104M", "chain_id": "A", "sequence": "MKV"},
            {"entry_id": "112M", "chain_id": "A", "sequence": "MKL"},
            {
                "entry_id": "112M",
                "chain_id": "B",
                "sequence": "MKL",
                "copy_of": "A",
            },
        ],
    )
    (folder / "summary.json").write_text("{}")
    return folder


def _executable(path, text):
    path.write_text(text)
    path.chmod(path.stat().st_mode | stat.S_IEXEC)
    return path


def _search_mmseqs(tmp_path, out, *extra):
    mmseqs = _executable(tmp_path / "mmseqs", FAKE_MMSEQS_CLI)
    main(
        [
            "similarity",
            "mmseqs",
            str(_similarity_step(tmp_path)),
            str(out),
            "--bin",
            str(mmseqs),
            *extra,
        ]
    )


def _parquet_rows(path):
    import pyarrow.parquet as pq

    return pq.read_table(path).to_pylist()


def test_similarity_search_mmseqs_writes_layer_without_copies(tmp_path):
    out = tmp_path / "similarity" / "seq"
    _search_mmseqs(tmp_path, out, "--max-seqs", "500")

    query = (tmp_path / "query.fasta").read_text()
    assert ">104M_A" in query
    assert ">112M_B" not in query
    rows = _parquet_rows(out / "layer.parquet")
    assert [(r["item_id_1"], r["item_id_2"]) for r in rows] == [("104M_A", "112M_A")]
    assert rows[0]["score"] == rows[0]["identity"] == 0.99
    assert rows[0]["coverage_2"] == 0.9
    unmatched = _parquet_rows(out / "unmatched.parquet")
    assert [r["reason"] for r in unmatched] == ["entry_not_found"]
    assert not (out / "hits.tsv").exists()
    summary = json.loads((out / "summary.json").read_text())
    assert summary["step"] == "similarity_search"
    assert summary["policy"]["items"] == "chain"
    assert summary["policy"]["tool"] == "MMseqs2"
    assert summary["policy"]["parameters"]["max_seqs"] == 500
    assert summary["input"] == str((tmp_path / "curated").resolve())
    assert summary["previous_summary"].endswith("summary.json")
    assert summary["counts"] == {
        "chains_searched": 2,
        "rows_in": 2,
        "rows_matched": 1,
        "rows_unmatched": 1,
        "unmatched:entry_not_found": 1,
    }


def test_similarity_search_refuses_existing_layer(tmp_path):
    out = tmp_path / "similarity" / "seq"
    _search_mmseqs(tmp_path, out)
    shutil.rmtree(tmp_path / "curated")
    with pytest.raises(SystemExit, match="overwrite"):
        _search_mmseqs(tmp_path, out)


def test_similarity_search_foldseek_matches_file_stems(tmp_path):
    foldseek = _executable(tmp_path / "foldseek", FAKE_FOLDSEEK_CLI)
    chains = tmp_path / "chains"
    chains.mkdir()
    out = tmp_path / "similarity" / "struct"
    main(
        [
            "similarity",
            "foldseek",
            str(_similarity_step(tmp_path)),
            str(out),
            "--bin",
            str(foldseek),
            "--chain-files",
            str(chains),
        ]
    )

    rows = _parquet_rows(out / "layer.parquet")
    assert [(r["item_id_1"], r["item_id_2"]) for r in rows] == [("104M_A", "112M_A")]
    assert rows[0]["score"] == 0.7
    assert rows[0]["end_2"] == 90


def test_similarity_mmseqs_has_no_alignment_type(tmp_path, capsys):
    with pytest.raises(SystemExit) as exc:
        _search_mmseqs(tmp_path, tmp_path / "out", "--alignment-type", "1")
    assert exc.value.code == 2
    assert "--alignment-type" in capsys.readouterr().err


def test_similarity_chains_accepts_representatives_folder(tmp_path):
    reps = tmp_path / "reps"
    reps.mkdir()
    (reps / "representatives.json").write_text(
        json.dumps(
            [
                {"representative": "104M_A", "members": [], "n_members": 1},
                {"representative": "112M_A", "members": [], "n_members": 1},
            ]
        )
    )
    _search_mmseqs(tmp_path, tmp_path / "seq", "--chains", str(reps))
    query = (tmp_path / "query.fasta").read_text()
    assert ">104M_A" in query and ">112M_A" in query
    summary = json.loads((tmp_path / "seq" / "summary.json").read_text())
    assert summary["counts"]["chains_searched"] == 2


def test_similarity_chains_accepts_representatives_json(tmp_path):
    reps = tmp_path / "representatives.json"
    reps.write_text(json.dumps([{"representative": "104M_A", "members": [], "n_members": 1}]))
    _search_mmseqs(tmp_path, tmp_path / "seq", "--chains", str(reps))
    query = (tmp_path / "query.fasta").read_text()
    assert ">104M_A" in query and ">112M_A" not in query


def test_similarity_search_mmseqs_limits_to_chains(tmp_path):
    chains = tmp_path / "reps.txt"
    chains.write_text("# reps\n104M_A \n\n")
    out = tmp_path / "seq"
    _search_mmseqs(tmp_path, out, "--chains", str(chains))

    query = (tmp_path / "query.fasta").read_text()
    assert ">104M_A" in query
    assert ">112M_A" not in query
    summary = json.loads((out / "summary.json").read_text())
    assert summary["counts"]["chains_searched"] == 1
    assert summary["input"] == str(chains.resolve())


def test_similarity_search_chains_unknown_id_exits(tmp_path):
    chains = tmp_path / "reps.txt"
    chains.write_text("104M_A\n9XXX_A\n")
    with pytest.raises(SystemExit, match="9XXX_A"):
        _search_mmseqs(tmp_path, tmp_path / "out", "--chains", str(chains))


def _search_foldseek(tmp_path, structures_dir, out, *extra):
    main(
        ["similarity", "foldseek", str(structures_dir), str(out)]
        + ["--bin", str(tmp_path / "foldseek"), *extra]
    )


def test_similarity_foldseek_chains_rejects_chain_files(tmp_path):
    _executable(tmp_path / "foldseek", FAKE_FOLDSEEK_CLI)
    chains = tmp_path / "reps.txt"
    chains.write_text("104M_A\n")
    with pytest.raises(SystemExit, match="--chains"):
        _search_foldseek(
            tmp_path,
            _similarity_step(tmp_path),
            tmp_path / "out",
            *["--chains", str(chains), "--chain-files", str(tmp_path)],
        )


# Stands in for `foldseek`: lists the files it was given, no hits.
FAKE_FOLDSEEK_LIST = """#!/bin/sh
if [ "$1" = version ]; then echo 10.941cd33; exit 0; fi
ls "$2" > "$(dirname "$0")/files.txt"
for f in "$2"/*; do grep -c '^ATOM\\|^HETATM' "$f"; done \
  > "$(dirname "$0")/atoms.txt"
grep -h '^ATOM\\|^HETATM' "$2"/* | awk '{print $7}' | sort -u \
  > "$(dirname "$0")/asyms.txt"
: > "$4"
"""


def test_similarity_search_foldseek_writes_chain_files(tmp_path):
    _, curated = _canonicalise_and_curate(tmp_path, "a2/1a2c.cif")
    chains = _jsonl(curated / "chains.jsonl")
    ids = sorted(f"{c['entry_id']}_{c['chain_id']}" for c in chains if not c["copy_of"])
    assert len(ids) > 1
    _executable(tmp_path / "foldseek", FAKE_FOLDSEEK_LIST)
    _search_foldseek(tmp_path, curated, tmp_path / "tm")

    files = (tmp_path / "files.txt").read_text().split()
    assert files == [f"{i}.cif" for i in ids]
    assert all(int(n) > 0 for n in (tmp_path / "atoms.txt").read_text().split())

    # With --chains, only the listed chain is written.
    listed = tmp_path / "reps.txt"
    listed.write_text(ids[0] + "\n")
    _search_foldseek(tmp_path, curated, tmp_path / "tm1", "--chains", str(listed))
    assert (tmp_path / "files.txt").read_text().split() == [f"{ids[0]}.cif"]
    one_chain = ids[0].split("_", 1)[1]
    assert (tmp_path / "asyms.txt").read_text().split() == [one_chain]


def _import(tmp_path, items, *flags, rows=None):
    (tmp_path / "graph.yaml").write_text(f"name: r_graph\ntemplate: similarity\n{items}tool: R\n")
    table = tmp_path / "edges.tsv"
    table.write_text(
        "item_id_1\titem_id_2\tscore\tweight\n" + "".join("\t".join(r) + "\n" for r in rows or [])
    )
    out = tmp_path / "similarity" / "r_graph"
    main(
        [
            "similarity",
            "import",
            str(table),
            str(out),
            "--description",
            str(tmp_path / "graph.yaml"),
            *flags,
        ]
    )
    return out


def test_similarity_import_tsv_entry_level(tmp_path):
    out = _import(
        tmp_path,
        "items: entry\n",
        "--structures",
        str(_similarity_step(tmp_path)),
        rows=[("104m", "112M", "0.8", "w"), ("104M", "999X", "0.5", "w")],
    )

    rows = _parquet_rows(out / "layer.parquet")
    assert rows == [{"item_id_1": "104M", "item_id_2": "112M", "score": 0.8, "weight": "w"}]
    assert [r["reason"] for r in _parquet_rows(out / "unmatched.parquet")] == ["entry_not_found"]
    summary = json.loads((out / "summary.json").read_text())
    assert summary["step"] == "similarity_import"
    assert summary["input"].endswith("edges.tsv")


def test_similarity_import_118l_without_structure_is_not_an_item(tmp_path):
    out = _import(
        tmp_path,
        "items: entry\n",
        "--structures",
        str(_similarity_step(tmp_path)),
        rows=[("104M", "118L", "0.8", "w")],
    )

    assert not (out / "layer.parquet").exists()
    assert [r["reason"] for r in _parquet_rows(out / "unmatched.parquet")] == ["entry_not_found"]


def test_similarity_import_interface_level_from_contacts(tmp_path):
    contacts = tmp_path / "contacts"
    contacts.mkdir()
    _write_jsonl(
        contacts / "layer.jsonl",
        [
            {
                "entry_id": "1A2C",
                "chain_id_1": "B",
                "chain_id_2": "A",
                "seq_id_1": 3,
                "seq_id_2": 9,
            }
        ],
    )
    (contacts / "summary.json").write_text(json.dumps({"policy": {"template": "residue_contacts"}}))
    out = _import(
        tmp_path,
        "items: interface\n",
        "--contacts",
        str(contacts),
        rows=[
            ("1A2C_B_A", "1A2C_A_B", "1", "w"),
            ("1A2C_A_C", "1A2C_A_B", "1", "w"),
        ],
    )

    assert [r["item_id_1"] for r in _parquet_rows(out / "layer.parquet")] == ["1A2C_A_B"]
    assert [r["reason"] for r in _parquet_rows(out / "unmatched.parquet")] == [
        "interface_not_found"
    ]
    summary = json.loads((out / "summary.json").read_text())
    assert summary["previous_summary"] == str(contacts / "summary.json")


def test_similarity_import_interface_level_needs_contacts(tmp_path):
    with pytest.raises(SystemExit, match="--contacts"):
        _import(
            tmp_path,
            "items: interface\n",
            "--structures",
            str(_similarity_step(tmp_path)),
        )


def test_similarity_import_chain_level_without_chains_table(tmp_path):
    folder = _similarity_step(tmp_path)
    (folder / "chains.jsonl").unlink()
    with pytest.raises(
        SystemExit,
        match="similarity import: .* has no chains table; run `pandora structures curate` first",
    ):
        _import(tmp_path, "items: chain\n", "--structures", str(folder))


def test_similarity_import_chain_level_needs_structures(tmp_path):
    with pytest.raises(SystemExit, match="similarity import: chain items need --structures"):
        _import(tmp_path, "items: chain\n")


@pytest.mark.parametrize("engine", ["mmseqs", "foldseek"])
def test_similarity_search_without_tables_exits(tmp_path, engine):
    folder = _similarity_step(tmp_path)
    (folder / "chains.jsonl").unlink()
    with pytest.raises(
        SystemExit,
        match=f"similarity {engine}: .* has no chains table; run `pandora structures curate` first",
    ):
        main(["similarity", engine, str(folder), str(tmp_path / "o")])


def test_similarity_import_missing_items_stops_before_writing(tmp_path):
    with pytest.raises(SystemExit, match="items"):
        _import(tmp_path, "", "--structures", str(_similarity_step(tmp_path)))
    assert not (tmp_path / "similarity" / "r_graph").exists()


def test_similarity_import_missing_score_stops_before_writing(tmp_path):
    (tmp_path / "g.tsv").write_text("item_id_1\titem_id_2\n104M\t112M\n")
    (tmp_path / "g.yaml").write_text("name: g\ntemplate: similarity\nitems: entry\ntool: R\n")
    with pytest.raises(SystemExit, match="score"):
        main(
            [
                "similarity",
                "import",
                str(tmp_path / "g.tsv"),
                str(tmp_path / "out"),
                "--description",
                str(tmp_path / "g.yaml"),
                "--structures",
                str(_similarity_step(tmp_path)),
            ]
        )
    assert not (tmp_path / "out").exists()


def test_cluster_interface_filter_without_contacts_exits(tmp_path):
    step, layer = _cluster_inputs(tmp_path, _chain_rows(("104M_A", "112M_A")), items="chain")
    hit_filter = tmp_path / "filter.yaml"
    hit_filter.write_text("min_interface_coverage: 0.5\n")
    with pytest.raises(SystemExit, match="interface_residues"):
        _cluster(step, layer, tmp_path / "out", "--hit-filter", str(hit_filter))


def _count(contacts, out, level):
    main(
        ["annotations", "contact-counts", str(contacts), str(out)]
        + ["--level", level, "--table-format", "jsonl"]
    )


@pytest.mark.parametrize(
    "level, template, function",
    [
        ("residue", "residue_values", count_residue_contacts),
        ("chain", "chain_values", count_chain_contacts),
    ],
)
def test_annotations_contact_counts_writes_value_layer(tmp_path, level, template, function):
    contacts = tmp_path / "interfaces"
    _compute(_step_folder(tmp_path), contacts)
    out = tmp_path / f"counts_{level}"
    _count(contacts, out, level)

    rows = read_records(contacts / "layer.jsonl", ResidueContactRow)
    written = read_records(out / "layer.jsonl", LayerRow)
    assert written
    assert [r.model_dump() for r in written] == [r.model_dump() for r in function(rows)]
    summary = json.loads((out / "summary.json").read_text())
    assert summary["step"] == "annotation_count"
    assert summary["policy"]["template"] == template
    assert summary["policy"]["name"] == "contact_count"
    assert summary["policy"]["tool"] == "pandora"
    assert summary["policy"]["parameters"] == {
        "level": level,
        "contacts_layer": "chain_interfaces",
    }
    assert summary["counts"] == {
        "rows_in": len(rows),
        "rows_out": len(written),
    }
    assert summary["previous_summary"] == str(contacts / "summary.json")


def test_annotations_contact_counts_rejects_non_contact_layer(tmp_path):
    contacts = tmp_path / "interfaces"
    _compute(_step_folder(tmp_path), contacts)
    counts = tmp_path / "counts"
    _count(contacts, counts, "chain")
    out = tmp_path / "again"
    with pytest.raises(SystemExit, match="needs residue_contacts"):
        _count(counts, out, "chain")
    assert not out.exists()


def test_annotations_contact_counts_empty_layer(tmp_path):
    contacts = tmp_path / "empty"
    contacts.mkdir()
    (contacts / "summary.json").write_text(
        json.dumps({"policy": {"name": "x", "template": "residue_contacts"}})
    )
    out = tmp_path / "counts"
    _count(contacts, out, "residue")
    assert sorted(p.name for p in out.iterdir()) == ["summary.json"]
    summary = json.loads((out / "summary.json").read_text())
    assert summary["counts"] == {"rows_in": 0, "rows_out": 0}


def test_annotations_contact_counts_refuses_its_input_as_output(tmp_path):
    contacts = tmp_path / "interfaces"
    _compute(_step_folder(tmp_path), contacts)
    before = (contacts / "layer.jsonl").read_text()
    with pytest.raises(SystemExit, match="is an input folder"):
        main(
            ["annotations", "contact-counts", str(contacts), str(contacts)]
            + ["--level", "chain", "--overwrite", "--table-format", "jsonl"]
        )
    assert (contacts / "layer.jsonl").read_text() == before


def _import_labels(tmp_path, step, rows, out, template="interface_labels"):
    table = tmp_path / f"{out.name}.jsonl"
    _write_jsonl(table, rows)
    description = tmp_path / f"{out.name}.yaml"
    description.write_text(
        f'name: {out.name}\ntemplate: {template}\ntool: pandas\ntool_version: "1"\n'
    )
    main(
        ["annotations", "import", str(table), str(out)]
        + ["--structures", str(step), "--description", str(description)]
        + ["--table-format", "jsonl"]
    )


def _contact_pairs(contacts):
    rows = _jsonl(contacts / "layer.jsonl")
    return sorted({(r["chain_id_1"], r["chain_id_2"]) for r in rows})


def _verdicts(pairs):
    """Label the first pair `bad`, the rest `ok`."""

    return [
        {"entry_id": "1a2c", "chain_id_1": c1, "chain_id_2": c2}
        | {"label": "bad" if i == 0 else "ok"}
        for i, (c1, c2) in enumerate(pairs)
    ]


def _filter_inputs(tmp_path, labels_step=None):
    """A contact layer of 1a2c and a labels layer marking its first
    interface `bad`; returns (step, contacts, labels)."""

    step = _step_folder(tmp_path)
    (step / "summary.json").write_text("{}")
    contacts = tmp_path / "annotations" / "interfaces"
    _compute(step, contacts)
    labels = tmp_path / "annotations" / "verdict"
    _import_labels(
        tmp_path,
        labels_step or step,
        _verdicts(_contact_pairs(contacts)),
        labels,
    )
    return step, contacts, labels


def _filter(contacts, labels, out, *extra):
    main(
        ["annotations", "filter", str(contacts), str(out)]
        + ["--labels", str(labels), "--table-format", "jsonl", *extra]
    )


def test_annotations_filter_writes_layer(tmp_path):
    _, contacts, labels = _filter_inputs(tmp_path)
    out = tmp_path / "filtered"
    _filter(contacts, labels, out, "--drop", "bad")

    rows = read_records(contacts / "layer.jsonl", ResidueContactRow)
    label_rows = read_records(labels / "layer.jsonl", LayerRow)
    written = read_records(out / "layer.jsonl", ResidueContactRow)
    assert written == drop_labelled_interfaces(rows, label_rows, {"bad"})
    bad = set(_contact_pairs(contacts)[0])
    assert all({r.chain_id_1, r.chain_id_2} != bad for r in written)
    assert len(written) < len(rows)

    summary = json.loads((out / "summary.json").read_text())
    assert summary["step"] == "annotation_filter"
    assert summary["policy"]["name"] == "filtered_contacts"
    assert summary["policy"]["template"] == "residue_contacts"
    assert summary["policy"]["parameters"] == {
        "contacts_layer": "chain_interfaces",
        "labels_layers": ["verdict"],
        "labels_dirs": [str(labels)],
        "drop": ["bad"],
    }
    assert summary["previous_summary"] == str(contacts / "summary.json")
    n = len(_contact_pairs(contacts))
    assert summary["counts"] == {
        "interfaces_dropped": 1,
        "interfaces_in": n,
        "interfaces_unlabelled": 0,
        "labels_unmatched": 0,
        "rows_in": len(rows),
        "rows_out": len(written),
    }


def test_annotations_filter_output_feeds_records(tmp_path):
    _, contacts, labels = _filter_inputs(tmp_path)
    out = tmp_path / "filtered"
    _filter(contacts, labels, out, "--drop", "bad")
    rows = read_records(out / "layer.jsonl", ResidueContactRow)
    pairs = {frozenset((r.chain_id_1, r.chain_id_2)) for r in extract_interface_records(rows)}
    assert pairs
    assert frozenset(_contact_pairs(contacts)[0]) not in pairs


def test_annotations_filter_chains(tmp_path):
    _, contacts, labels = _filter_inputs(tmp_path)
    first = tmp_path / "first"
    _filter(contacts, labels, first, "--drop", "bad")
    second = tmp_path / "second"
    _filter(first, labels, second, "--drop", "bad")
    assert (second / "layer.jsonl").read_text() == (first / "layer.jsonl").read_text()
    counts = json.loads((second / "summary.json").read_text())["counts"]
    assert counts["interfaces_dropped"] == 0
    assert counts["labels_unmatched"] == 1


def test_annotations_filter_rejects_wrong_labels_template(tmp_path):
    step, contacts, _ = _filter_inputs(tmp_path)
    chain_labels = tmp_path / "chain_verdict"
    _import_labels(
        tmp_path,
        step,
        [{"entry_id": "1a2c", "chain_id": "A", "label": "bad"}],
        chain_labels,
        template="chain_labels",
    )
    out = tmp_path / "filtered"
    with pytest.raises(SystemExit, match="needs interface_labels"):
        _filter(contacts, chain_labels, out, "--drop", "bad")
    assert not out.exists()


def test_annotations_filter_rejects_unknown_drop(tmp_path):
    _, contacts, labels = _filter_inputs(tmp_path)
    out = tmp_path / "filtered"
    with pytest.raises(SystemExit, match="typo"):
        _filter(contacts, labels, out, "--drop", "typo")
    assert not out.exists()


@pytest.mark.parametrize("which", ["contacts", "labels"])
def test_annotations_filter_refuses_input_as_output(tmp_path, which):
    _, contacts, labels = _filter_inputs(tmp_path)
    target = contacts if which == "contacts" else labels
    before = (target / "layer.jsonl").read_text()
    with pytest.raises(SystemExit, match="input folder"):
        _filter(contacts, labels, target, "--drop", "bad", "--overwrite")
    assert (target / "layer.jsonl").read_text() == before


def test_annotations_filter_warns_when_inputs_differ(tmp_path, capsys):
    other = tmp_path / "other"
    shutil.copytree(FIXTURES_DIR / "a2", other / "structures" / "a2")
    (other / "summary.json").write_text("{}")
    _, contacts, labels = _filter_inputs(tmp_path, labels_step=other)
    out = tmp_path / "filtered"
    _filter(contacts, labels, out, "--drop", "bad")
    assert "warning" in capsys.readouterr().err
    assert (out / "summary.json").exists()


def test_annotations_filter_derived_labels_do_not_warn(tmp_path, capsys):
    _, contacts = _label_inputs(tmp_path)
    labels = tmp_path / "labels"
    _interface_contacts(contacts, labels, "--min-residues-per-chain", "1")
    capsys.readouterr()
    _filter(contacts, labels, tmp_path / "out", "--drop", "few_contacts")
    assert "different inputs" not in capsys.readouterr().err


def test_annotations_filter_skips_check_without_recorded_input(tmp_path, capsys):
    other = tmp_path / "other"
    shutil.copytree(FIXTURES_DIR / "a2", other / "structures" / "a2")
    _, contacts, labels = _filter_inputs(tmp_path, labels_step=other)
    summary = json.loads((labels / "summary.json").read_text())
    del summary["input"]
    (labels / "summary.json").write_text(json.dumps(summary))
    capsys.readouterr()
    _filter(contacts, labels, tmp_path / "out", "--drop", "bad")
    assert "different inputs" not in capsys.readouterr().err


def test_annotations_filter_warns_on_labels_of_other_structures(tmp_path, capsys):
    _, contacts = _label_inputs(tmp_path)
    other = tmp_path / "other"
    shutil.copytree(FIXTURES_DIR / "a2", other / "structures" / "a2")
    other_contacts = tmp_path / "other_contacts"
    _compute(other, other_contacts)
    labels = tmp_path / "labels"
    _interface_contacts(other_contacts, labels, "--min-residues-per-chain", "1")
    capsys.readouterr()
    _filter(contacts, labels, tmp_path / "out", "--drop", "few_contacts")
    assert "different inputs" in capsys.readouterr().err


def test_annotations_filter_empty_contacts(tmp_path):
    step, _, labels = _filter_inputs(tmp_path)
    empty = tmp_path / "empty"
    empty.mkdir()
    (empty / "summary.json").write_text(
        json.dumps(
            {
                "step": "annotation_compute",
                "input": str(step),
                "previous_summary": None,
                "policy": {"name": "x", "template": "residue_contacts"},
            }
        )
    )
    out = tmp_path / "filtered"
    _filter(empty, labels, out, "--drop", "bad")
    assert sorted(p.name for p in out.iterdir()) == ["summary.json"]
    counts = json.loads((out / "summary.json").read_text())["counts"]
    n = len(read_records(labels / "layer.jsonl", LayerRow))
    assert counts == {
        "interfaces_dropped": 0,
        "interfaces_in": 0,
        "interfaces_unlabelled": 0,
        "labels_unmatched": n,
        "rows_in": 0,
        "rows_out": 0,
    }


def test_annotations_filter_works_from_another_cwd(tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    step = _step_folder(Path("."))
    contacts = Path("annotations") / "interfaces"
    _compute(step, contacts)
    labels = Path("annotations") / "few"
    _interface_contacts(contacts, labels, "--min-residues-per-chain", "1")
    _filter(contacts, labels, Path("first"), "--drop", "few_contacts")

    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    monkeypatch.chdir(elsewhere)
    out = tmp_path / "second"
    capsys.readouterr()
    _filter(tmp_path / "first", tmp_path / labels, out, "--drop", "few_contacts")
    assert "different inputs" not in capsys.readouterr().err
    assert (out / "summary.json").exists()
    assert (out / "layer.jsonl").read_text() == (tmp_path / "first" / "layer.jsonl").read_text()


def _kinds_clusters(tmp_path, groups):
    tmp_path.mkdir(exist_ok=True)
    path = tmp_path / "clusters.json"
    path.write_text(json.dumps([{"components": g, "n_components": len(g)} for g in groups]))
    return path


def _labels_layer(tmp_path, template, rows, name="labels"):
    folder = tmp_path / name
    folder.mkdir(parents=True)
    (folder / "summary.json").write_text(
        json.dumps({"policy": {"name": "kinds", "template": template}})
    )
    if rows is not None:
        _write_jsonl(folder / "layer.jsonl", rows)
    return folder


_KIND_GROUPS = [
    [f"1A{i}_A" for i in range(6)],
    [f"1B{i}_A" for i in range(4)],
    ["1H0_A", "1H0_B"],
    ["1H1_A"],
    ["1H2_A"],
    ["1S0_A"],
    ["1S1_A"],
]


def _kind_rows(groups, hetero_entries):
    return [
        {
            "entry_id": item.split("_")[0],
            "chain_id": item.split("_")[1],
            "label": "heteromer" if item.split("_")[0] in hetero_entries else "homomer",
        }
        for g in groups
        for item in g
    ]


def _partition(tmp_path, clusters, labels, *extra):
    return main(
        ["splits", "assign", str(clusters), str(tmp_path / "out")]
        + ["--labels", str(labels), *extra]
    )


def test_partition_labels_writes_counts(tmp_path):
    clusters = _kinds_clusters(tmp_path, _KIND_GROUPS)
    rows = _kind_rows(_KIND_GROUPS, {"1H0", "1H1", "1H2"})
    labels = _labels_layer(tmp_path, "chain_labels", rows)
    _partition(tmp_path, clusters, labels)
    splits = json.loads((tmp_path / "out" / "splits.json").read_text())
    assert set(splits) == {"train", "val", "test"}
    summary = json.loads((tmp_path / "out" / "summary.json").read_text())
    assert summary["step"] == "partition"
    assert not (tmp_path / "out" / "partition_provenance.json").exists()
    prov = summary["policy"]
    assert prov["missing_labels"] == {}
    assert prov["labels_layer"] == str((labels / "layer.jsonl").resolve())
    assert summary["input"] == str(clusters.resolve())
    for counts in prov["label_counts"].values():
        assert set(counts) == {"homomer", "heteromer"}


def test_partition_labels_warns_missing(tmp_path, capsys):
    clusters = _kinds_clusters(tmp_path, _KIND_GROUPS)
    rows = _kind_rows(_KIND_GROUPS, {"1H0"})
    labels = _labels_layer(tmp_path, "chain_labels", rows)
    _partition(tmp_path, clusters, labels)
    err = capsys.readouterr().err
    assert err.count("has no item labelled heteromer") == 2


def test_partition_labels_wrong_level(tmp_path, capsys):
    clusters = _kinds_clusters(tmp_path, _KIND_GROUPS)
    labels = _labels_layer(
        tmp_path,
        "interface_labels",
        [
            {
                "entry_id": "1H0",
                "chain_id_1": "A",
                "chain_id_2": "B",
                "label": "heteromer",
            }
        ],
    )
    _partition(tmp_path, clusters, labels)
    assert "unlabelled items: 16 of 16" in capsys.readouterr().out


def test_partition_labels_empty_layer(tmp_path, capsys):
    clusters = _kinds_clusters(tmp_path, _KIND_GROUPS)
    labels = _labels_layer(tmp_path, "chain_labels", None)
    _partition(tmp_path, clusters, labels)
    assert "unlabelled items: 16 of 16" in capsys.readouterr().out


def test_partition_labels_rejects_template(tmp_path):
    clusters = _kinds_clusters(tmp_path, _KIND_GROUPS)
    labels = _labels_layer(tmp_path, "residue_values", [])
    with pytest.raises(SystemExit, match="residue_values"):
        _partition(tmp_path, clusters, labels)
    assert not (tmp_path / "out" / "splits.json").exists()


def test_splits_labels_and_stratify_exclusive(tmp_path):
    clusters = _kinds_clusters(tmp_path, _KIND_GROUPS)
    with pytest.raises(SystemExit) as exc:
        main(
            ["splits", "assign", str(clusters), str(tmp_path / "out")]
            + ["--labels", "a", "--stratify", "b"]
        )
    assert exc.value.code == 2


def test_splits_assign_takes_positives_folder(tmp_path):
    positives = tmp_path / "positives"
    kinds = _labels_layer(
        positives,
        "chain_labels",
        _kind_rows(_KIND_GROUPS, {"1H0"}),
        "kinds",
    )
    _kinds_clusters(positives, _KIND_GROUPS)
    main(["splits", "assign", str(positives), str(tmp_path / "out")] + ["--stratify", str(kinds)])
    assert (tmp_path / "out" / "splits.json").exists()


def _interface_contacts(contacts, out, *extra):
    main(
        ["annotations", "interface-contacts", str(contacts), str(out)]
        + ["--table-format", "jsonl", *extra]
    )


def _dimer_length(contacts, out, structures, *extra):
    main(
        ["annotations", "dimer-length", str(contacts), str(out)]
        + ["--structures", str(structures), "--table-format", "jsonl", *extra]
    )


def _label_inputs(tmp_path, skip=()):
    """1a2c step folder with a chains table, and its contact layer."""

    step = _step_folder(tmp_path)
    contacts = tmp_path / "interfaces"
    _compute(step, contacts)
    chains = sorted({c for pair in _contact_pairs(contacts) for c in pair})
    rows = [
        {"entry_id": "1A2C", "chain_id": c, "entity_id": "1"}
        | {"residue_count": 1, "atom_count": 1, "seqres_length": 100}
        for c in chains
        if c not in skip
    ]
    (step / "chains.jsonl").write_text("".join(json.dumps(r) + "\n" for r in rows))
    (step / "entries.jsonl").write_text("")
    return step, contacts


def test_annotations_interface_contacts_labels_few_contacts(tmp_path):
    _, contacts = _label_inputs(tmp_path)
    out = tmp_path / "labels"
    _interface_contacts(contacts, out, "--min-residues-per-chain", "5")

    rows = read_records(contacts / "layer.jsonl", ResidueContactRow)
    written = read_records(out / "layer.jsonl", LayerRow)
    expected = label_interfaces(rows, {}, 5, None)
    assert written
    assert [r.model_dump() for r in written] == [r.model_dump() for r in expected]
    summary = json.loads((out / "summary.json").read_text())
    assert summary["step"] == "annotation_label"
    assert summary["policy"]["name"] == "interface_contacts"
    assert summary["policy"]["template"] == "interface_labels"
    assert summary["policy"]["parameters"] == {
        "contacts_layer": "chain_interfaces",
        "min_residues_per_chain": 5,
        "labels": ["ok", "few_contacts"],
    }
    labels = [r.label for r in written]
    assert summary["counts"] == {
        "rows_in": len(rows),
        "interfaces": len(written),
        "ok": labels.count("ok"),
        "few_contacts": labels.count("few_contacts"),
    }
    assert summary["previous_summary"] == str(contacts / "summary.json")


def test_annotations_dimer_length_labels_too_large(tmp_path):
    step, contacts = _label_inputs(tmp_path)
    out = tmp_path / "sizes"
    _dimer_length(contacts, out, step, "--max-total-residues", "150")

    rows = read_records(contacts / "layer.jsonl", ResidueContactRow)
    lengths = {("1A2C", c): 100 for pair in _contact_pairs(contacts) for c in pair}
    written = read_records(out / "layer.jsonl", LayerRow)
    expected = label_interfaces(rows, lengths, None, 150)
    assert written and all(r.label == "too_large" for r in written)
    assert [r.model_dump() for r in written] == [r.model_dump() for r in expected]
    summary = json.loads((out / "summary.json").read_text())
    assert summary["policy"]["name"] == "dimer_length"
    assert summary["policy"]["parameters"] == {
        "contacts_layer": "chain_interfaces",
        "structures_dir": str(step),
        "max_total_residues": 150,
        "labels": ["ok", "too_large"],
    }
    assert summary["counts"] == {
        "rows_in": len(rows),
        "interfaces": len(written),
        "ok": 0,
        "too_large": len(written),
        "unknown_length": 0,
    }
    assert summary["previous_summary"] == str(contacts / "summary.json")


def test_annotations_interface_contacts_feeds_filter(tmp_path):
    _, contacts = _label_inputs(tmp_path)
    labels = tmp_path / "labels"
    _interface_contacts(contacts, labels, "--min-residues-per-chain", "1000")
    out = tmp_path / "real"
    _filter(contacts, labels, out, "--drop", "few_contacts")
    # every interface dropped: filter writes no rows table
    assert not (out / "layer.jsonl").exists()
    counts = json.loads((out / "summary.json").read_text())["counts"]
    assert counts["interfaces_dropped"] == counts["interfaces_in"] > 0


def test_annotations_filter_accepts_known_label_with_no_interface(tmp_path):
    # few_contacts is a label interface-contacts can give, so dropping it
    # is no typo even when no interface has it.
    _, contacts = _label_inputs(tmp_path)
    labels = tmp_path / "labels"
    _interface_contacts(contacts, labels, "--min-residues-per-chain", "1")
    out = tmp_path / "sized"
    _filter(contacts, labels, out, "--drop", "few_contacts")
    counts = json.loads((out / "summary.json").read_text())["counts"]
    assert counts["interfaces_dropped"] == 0
    assert counts["rows_out"] == counts["rows_in"]
    with pytest.raises(SystemExit, match="typo"):
        _filter(contacts, labels, tmp_path / "typo", "--drop", "too_larg")


def test_annotations_dimer_length_missing_chain_has_unknown_length(tmp_path):
    _, probe = _label_inputs(tmp_path / "probe")
    first = _contact_pairs(probe)[0][0]
    step, contacts = _label_inputs(tmp_path, skip={first})
    out = tmp_path / "labels"
    _dimer_length(contacts, out, step, "--max-total-residues", "150")
    written = read_records(out / "layer.jsonl", LayerRow)
    unknown = [r for r in written if first in (r.chain_id_1, r.chain_id_2)]
    assert unknown and all(r.total_residues is None for r in unknown)
    assert all(r.label == "ok" for r in unknown)
    assert all(r.label == "too_large" for r in written if r not in unknown)
    counts = json.loads((out / "summary.json").read_text())["counts"]
    assert counts["unknown_length"] == len(unknown)


def test_annotations_dimer_length_needs_tables(tmp_path):
    step, contacts = _label_inputs(tmp_path)
    (step / "chains.jsonl").unlink()
    with pytest.raises(SystemExit, match="pandora structures curate"):
        _dimer_length(contacts, tmp_path / "labels", step, "--max-total-residues", "1")
    assert not (tmp_path / "labels").exists()


def test_annotations_dimer_length_rejects_bare_structures(tmp_path):
    _, contacts = _label_inputs(tmp_path)
    with pytest.raises(SystemExit, match="annotations dimer-length"):
        _dimer_length(
            contacts,
            tmp_path / "labels",
            FIXTURES_DIR / "a2" / "1a2c.cif",
            "--max-total-residues",
            "1",
        )


def _gaps(contacts, out, structures):
    main(
        ["annotations", "interface-gaps", str(contacts), str(out)]
        + ["--structures", str(structures), "--table-format", "jsonl"]
    )


def test_annotations_interface_gaps_writes_layer(tmp_path):
    step = _step_folder(tmp_path)
    contacts = tmp_path / "interfaces"
    _compute(step, contacts)
    out = tmp_path / "gaps"
    _gaps(contacts, out, step)

    written = read_records(out / "layer.jsonl", LayerRow)
    # 1a2c: heavy chain B (auth H) has a missing loop inside both of
    # its interfaces with the light chain and with hirudin (D/J).
    assert [(r.chain_id_1, r.chain_id_2, r.gaps_1, r.gaps_2, r.label) for r in written] == [
        ("A", "B", 0, 7, "interface_gap"),
        ("B", "C", 0, 0, "ok"),
        ("B", "D", 7, 0, "interface_gap"),
    ]
    summary = json.loads((out / "summary.json").read_text())
    assert summary["policy"]["name"] == "interface_gaps"
    assert summary["policy"]["template"] == "interface_labels"
    assert summary["policy"]["parameters"] == {
        "contacts_layer": "chain_interfaces",
        "structures_dir": str(step),
        "missing_residue_definition": "incomplete_backbone",
        "labels": ["ok", "interface_gap", "unknown"],
    }
    assert summary["counts"] == {
        "rows_in": 120,
        "interfaces": 3,
        "ok": 1,
        "interface_gap": 2,
        "unknown": 0,
        "chains_unmeasured": 0,
    }

    kept = tmp_path / "nogap"
    _filter(contacts, out, kept, "--drop", "interface_gap")
    assert {tuple(sorted(pair)) for pair in _contact_pairs(kept)} == {("B", "C")}


def test_annotations_filter_two_label_layers_one_pass(tmp_path):
    step, contacts = _label_inputs(tmp_path)
    few = tmp_path / "few"
    gaps = tmp_path / "gaps"
    _interface_contacts(contacts, few, "--min-residues-per-chain", "1000")
    _gaps(contacts, gaps, step)

    # one pass over two label layers equals the two single passes
    ok = tmp_path / "ok"
    _interface_contacts(contacts, ok, "--min-residues-per-chain", "1")
    one, two = tmp_path / "one_b", tmp_path / "two_b"
    _filter(contacts, ok, one, "--labels", str(gaps), "--drop", "interface_gap")
    _filter(contacts, gaps, two, "--drop", "interface_gap")
    assert (one / "layer.jsonl").read_text() == (two / "layer.jsonl").read_text()
    assert {tuple(sorted(pair)) for pair in _contact_pairs(one)} == {("B", "C")}
    counts = json.loads((one / "summary.json").read_text())["counts"]
    assert counts["interfaces_dropped"] == 2


def test_annotations_filter_rejects_label_layer_of_wrong_template(tmp_path):
    step, contacts, labels = _filter_inputs(tmp_path)
    other = tmp_path / "other"
    _import_labels(
        tmp_path,
        step,
        [{"entry_id": "1a2c", "chain_id": "A", "label": "bad"}],
        other,
        template="chain_labels",
    )
    with pytest.raises(SystemExit, match="annotations filter: .*needs"):
        _filter(
            contacts,
            labels,
            tmp_path / "out",
            "--labels",
            str(other),
            "--drop",
            "bad",
        )


def test_annotations_interface_contacts_output_is_contacts_exits(tmp_path):
    _, contacts = _label_inputs(tmp_path)
    before = (contacts / "summary.json").read_text()
    with pytest.raises(SystemExit, match="is an input folder"):
        _interface_contacts(contacts, contacts, "--min-residues-per-chain", "1")
    assert (contacts / "summary.json").read_text() == before


def _iface_inputs(tmp_path, clusters=None):
    """1a2c step folder whose chains table has sequences that fit its
    contact layer, plus a clusters file (default: all chains in one)."""

    import gemmi

    step = _step_folder(tmp_path)
    contacts = tmp_path / "interfaces"
    _compute(step, contacts)
    letters: dict[str, dict[int, str]] = {}
    for r in _jsonl(contacts / "layer.jsonl"):
        for side in ("1", "2"):
            seq_id = r[f"seq_id_{side}"]
            if seq_id is None:
                continue
            info = gemmi.find_tabulated_residue(r[f"comp_id_{side}"])
            code = info.one_letter_code.strip().upper() if info else ""
            letters.setdefault(r[f"chain_id_{side}"], {})[seq_id] = code or "X"
    seqs = {
        c: "".join(pos.get(i, "A") for i in range(1, max(pos) + 1)) for c, pos in letters.items()
    }
    rows = [
        {"entry_id": "1A2C", "chain_id": c, "entity_id": "1"}
        | {"residue_count": 1, "atom_count": 1, "sequence": seq}
        for c, seq in seqs.items()
    ]
    _write_jsonl(step / "chains.jsonl", rows)
    _write_jsonl(step / "entries.jsonl", [{"entry_id": "1A2C"}])
    if clusters is None:
        clusters = [[f"1A2C_{c}" for c in sorted(seqs)]]
    clusters_file = tmp_path / "seq90.json"
    clusters_file.write_text(
        json.dumps([{"components": c, "n_components": len(c)} for c in clusters])
    )
    return step, contacts, clusters_file, seqs


def _iface_sim(step, contacts, clusters_file, out, *extra):
    main(
        ["similarity", "interface-overlap", str(contacts), str(out)]
        + ["--chain-clusters", str(clusters_file)]
        + ["--structures", str(step), *extra]
    )


def _iface_cluster(layer, contacts, output):
    main(
        ["clusters", "build", str(layer), str(output)]
        + ["--items", "interface", "--contacts", str(contacts)]
        + ["--min-score", "0"]
    )
    return [c["components"] for c in json.loads((output / "clusters.json").read_text())]


def test_cluster_with_no_items_writes_an_empty_list(tmp_path):
    # A contact layer with no rows (a sample where nothing touches) has
    # no interface items, so there is nothing to cluster.
    contacts = tmp_path / "contacts"
    contacts.mkdir()
    (contacts / "summary.json").write_text(json.dumps({"policy": {"template": "residue_contacts"}}))
    layer = _similarity_layer(tmp_path / "iface_sim", None, "interface")
    output = tmp_path / "clusters.json"

    assert _iface_cluster(layer, contacts, output) == []


def test_similarity_interface_overlap_writes_layer(tmp_path, capsys):
    step, contacts, clusters_file, seqs = _iface_inputs(tmp_path)
    out = tmp_path / "iface_jaccard"
    _iface_sim(step, contacts, clusters_file, out, "--min-identity", "0")

    rows = read_records(contacts / "layer.jsonl", ResidueContactRow)
    clusters = [SimilarityCluster.model_validate(c) for c in json.loads(clusters_file.read_text())]
    sequences = {("1A2C", c): seq for c, seq in seqs.items()}
    expected, counts = interface_similarity(rows, clusters, sequences, 0.0)
    written = _parquet_rows(out / "layer.parquet")
    assert written
    assert written == [r.model_dump() for r in expected]

    summary = json.loads((out / "summary.json").read_text())
    assert summary["step"] == "similarity_interfaces"
    assert summary["input"] == str(contacts.resolve())
    assert summary["policy"]["name"] == "iface_jaccard"
    assert summary["policy"]["template"] == "similarity"
    assert summary["policy"]["items"] == "interface"
    assert summary["policy"]["parameters"] == {
        "contacts_layer": "chain_interfaces",
        "structures": str(step.resolve()),
        "chain_clusters": str(clusters_file.resolve()),
        "min_identity": 0.0,
    }
    assert summary["counts"] == dict(sorted(({"rows_in": len(rows)} | counts).items()))
    assert summary["previous_summary"] == str(contacts / "summary.json")
    assert f"scored: {counts['pairs_compared']} interface pairs" in (capsys.readouterr().out)


def test_similarity_interface_overlap_feeds_cluster(tmp_path):
    step, contacts, clusters_file, _ = _iface_inputs(tmp_path)
    out = tmp_path / "iface_jaccard"
    _iface_sim(step, contacts, clusters_file, out, "--min-identity", "0")
    groups = _iface_cluster(out, contacts, tmp_path / "dimers.json")
    pairs = _contact_pairs(contacts)
    expected = sorted({"1A2C_" + "_".join(sorted(p)) for p in pairs})
    assert [sorted(g) for g in groups] == [expected]


def test_similarity_interface_overlap_no_pairs(tmp_path):
    probe = _iface_inputs(tmp_path / "probe")[3]
    singletons = [[f"1A2C_{c}"] for c in sorted(probe)]
    step, contacts, clusters_file, _ = _iface_inputs(tmp_path, singletons)
    out = tmp_path / "iface_jaccard"
    _iface_sim(step, contacts, clusters_file, out)
    assert (out / "summary.json").exists()
    assert not (out / "layer.parquet").exists()
    groups = _iface_cluster(out, contacts, tmp_path / "dimers.json")
    assert groups and all(len(g) == 1 for g in groups)


def test_similarity_interface_overlap_needs_structures_tables(tmp_path):
    step, contacts, clusters_file, _ = _iface_inputs(tmp_path)
    (step / "chains.jsonl").unlink()
    with pytest.raises(SystemExit, match="similarity interface-overlap: .*no chains table"):
        _iface_sim(step, contacts, clusters_file, tmp_path / "out")
    assert not (tmp_path / "out").exists()


def test_similarity_interface_overlap_output_is_contacts_exits(tmp_path):
    step, contacts, clusters_file, _ = _iface_inputs(tmp_path)
    before = (contacts / "summary.json").read_text()
    with pytest.raises(SystemExit, match="similarity interface-overlap: .*input folder"):
        _iface_sim(step, contacts, clusters_file, contacts)
    assert (contacts / "summary.json").read_text() == before


def test_similarity_interface_overlap_wrong_level_clusters_exits(tmp_path):
    step, contacts, clusters_file, _ = _iface_inputs(tmp_path, [["1A2C"]])
    with pytest.raises(SystemExit, match="chain items"):
        _iface_sim(step, contacts, clusters_file, tmp_path / "out")
    assert not (tmp_path / "out").exists()


def _contained_inputs(tmp_path, clusters=None):
    """A curate-like step folder (1AAA: A, res 2.0; 2BBB: A+B, res 1.0;
    3CCC: A, res 1.5) with dummy structure files, and a clusters.json
    (default: [1AAA_A, 2BBB_A, 2BBB_B], [3CCC_A])."""

    step = tmp_path / "curation"
    entries = []
    chains = []
    for entry, chain_ids, res in (
        ("1AAA", ["A"], 2.0),
        ("2BBB", ["A", "B"], 1.0),
        ("3CCC", ["A"], 1.5),
    ):
        path = f"structures/{entry[1:3].lower()}/{entry.lower()}.cif"
        (step / path).parent.mkdir(parents=True, exist_ok=True)
        (step / path).write_text(f"data_{entry}\n")
        entries.append(
            {
                "entry_id": entry,
                "structure_path": path,
                "resolution": res,
                "chain_count": len(chain_ids),
                "policy_id": "p",
                "policy_name": "p",
                "policy_version": "1",
                "curated_at": "2026-11-10T00:00:00+00:00",
            }
        )
        chains += [
            {
                "entry_id": entry,
                "chain_id": c,
                "entity_id": "1",
                "residue_count": 10,
                "atom_count": 80,
            }
            for c in chain_ids
        ]
    _write_jsonl(step / "entries.jsonl", entries)
    _write_jsonl(step / "chains.jsonl", chains)
    if clusters is None:
        clusters = [["1AAA_A", "2BBB_A", "2BBB_B"], ["3CCC_A"]]
    clusters_file = tmp_path / "clusters.json"
    clusters_file.write_text(
        json.dumps([{"components": c, "n_components": len(c)} for c in clusters])
    )
    return step, clusters_file


def _dedup_contained(step, clusters, out, *extra):
    main(
        ["structures", "drop-contained", str(step), str(out)]
        + ["--clusters", str(clusters), "--table-format", "jsonl", *extra]
    )


def _jsonl(path):
    return [json.loads(line) for line in path.read_text().splitlines()]


def test_dedup_contained_writes_step_folder(tmp_path):
    step, clusters = _contained_inputs(tmp_path)
    out = tmp_path / "uncontained"
    _dedup_contained(step, clusters, out)
    entries = [row["entry_id"] for row in _jsonl(out / "entries.jsonl")]
    assert entries == ["2BBB", "3CCC"]
    assert len(_jsonl(out / "chains.jsonl")) == 3
    assert _jsonl(out / "contained.jsonl") == [
        {"entry_id": "1AAA", "contained_in": "2BBB", "equal": False}
    ]
    assert (out / "structures/bb/2bbb.cif").exists()
    assert not (out / "structures/aa/1aaa.cif").exists()
    assert (out / "failures.jsonl").read_text() == ""
    summary = json.loads((out / "summary.json").read_text())
    assert summary["counts"]["entries_contained"] == 1
    assert summary["counts"]["entries_kept"] == 2
    assert summary["counts"]["chains_kept"] == 3
    assert summary["counts"]["chains_unclustered"] == 0


def test_dedup_contained_counts_unclustered_chains(tmp_path, capsys):
    step, clusters = _contained_inputs(tmp_path, clusters=[["1AAA_A", "2BBB_A", "2BBB_B"]])
    out = tmp_path / "uncontained"
    _dedup_contained(step, clusters, out)
    summary = json.loads((out / "summary.json").read_text())
    assert summary["counts"]["chains_unclustered"] == 1
    entries = [row["entry_id"] for row in _jsonl(out / "entries.jsonl")]
    assert "3CCC" in entries
    assert "warning" in capsys.readouterr().err


def test_dedup_contained_disable_keeps_everything(tmp_path):
    step, clusters = _contained_inputs(tmp_path)
    out = tmp_path / "uncontained"
    _dedup_contained(step, clusters, out, "--disable")
    assert len(_jsonl(out / "entries.jsonl")) == 3
    assert [r["entry_id"] for r in _jsonl(out / "contained.jsonl")] == ["1AAA"]
    assert (out / "structures/aa/1aaa.cif").exists()


def test_structures_drop_contained_needs_tables(tmp_path):
    folder = tmp_path / "bare"
    folder.mkdir()
    shutil.copy(FIXTURES_DIR / "04" / "104m.cif", folder)
    (tmp_path / "clusters.json").write_text("[]")
    with pytest.raises(
        SystemExit,
        match="structures drop-contained: .*run `pandora structures curate`",
    ):
        main(
            ["structures", "drop-contained", str(folder), str(tmp_path / "o")]
            + ["--clusters", str(tmp_path / "clusters.json")]
        )


def test_structures_drop_contained_accepts_clusters_folder(tmp_path):
    step, clusters = _contained_inputs(tmp_path)
    holder = tmp_path / "clusters_folder"
    holder.mkdir()
    shutil.copy(clusters, holder / "clusters.json")
    out = tmp_path / "o"
    _dedup_contained(step, holder, out)
    assert [r["entry_id"] for r in _jsonl(out / "contained.jsonl")] == ["1AAA"]


def test_structures_overwrite_keeps_unrelated_files(tmp_path):
    _, curated = _canonicalise_and_curate(tmp_path)
    (curated / "notes.txt").write_text("mine")
    stale = curated / "structures" / "04" / "stale.cif"
    stale.write_text("x")
    main(
        ["structures", "curate", str(tmp_path / "canonical"), str(curated)]
        + ["--policy", str(tmp_path / "curation.yaml"), "--overwrite"]
        + ["--table-format", "jsonl"]
    )
    assert (curated / "structures" / "04" / "104m.cif").exists()
    assert not stale.exists()
    assert (curated / "notes.txt").read_text() == "mine"


def test_dedup_contained_rejects_unknown_rank_key(tmp_path):
    step, clusters = _contained_inputs(tmp_path)
    policy = tmp_path / "dedup.yaml"
    policy.write_text("contained_rank:\n  - key: n_atoms\n")
    with pytest.raises(SystemExit, match="n_atoms"):
        _dedup_contained(step, clusters, tmp_path / "o", "--policy", str(policy))


def test_dedup_contained_uses_policy_rank(tmp_path):
    # Tie 1AAA vs 2BBB (both one chain in the same cluster); rank on
    # resolution max keeps the worse one (1AAA, 2.0).
    step, clusters = _contained_inputs(
        tmp_path, clusters=[["1AAA_A", "2BBB_A"], ["2BBB_B"], ["3CCC_A"]]
    )
    rows = _jsonl(step / "chains.jsonl")
    _write_jsonl(step / "chains.jsonl", [r for r in rows if r["chain_id"] != "B"])
    policy = tmp_path / "dedup.yaml"
    policy.write_text("contained_rank:\n  - key: resolution\n    order: max\n")
    out = tmp_path / "o"
    _dedup_contained(step, clusters, out, "--policy", str(policy))
    assert _jsonl(out / "contained.jsonl") == [
        {"entry_id": "2BBB", "contained_in": "1AAA", "equal": True}
    ]


def test_dedup_contained_refuses_existing_output(tmp_path):
    step, clusters = _contained_inputs(tmp_path)
    out = tmp_path / "uncontained"
    _dedup_contained(step, clusters, out)
    with pytest.raises(SystemExit):
        _dedup_contained(step, clusters, out)
    _dedup_contained(step, clusters, out, "--overwrite")
    assert (out / "summary.json").exists()


def _rep_inputs(tmp_path, missing, hits, clusters=None):
    """Step folder (chains 104M_A, 112M_A, 112M_B copy of A, 118L_A with
    `missing` residues each), clusters.json (default: one of all four)
    and a chain similarity layer of `hits` pairs."""

    step = tmp_path / "step"
    step.mkdir()
    _write_jsonl(
        step / "entries.jsonl",
        [{"entry_id": e, "structure_path": None} for e in ("104M", "112M")]
        + [{"entry_id": "118L", "structure_path": None}],
    )
    chains = [("104M", "A", None), ("112M", "A", None)]
    chains += [("112M", "B", "A"), ("118L", "A", None)]
    _write_jsonl(
        step / "chains.jsonl",
        [
            {
                "entry_id": e,
                "chain_id": c,
                "copy_of": copy,
                "missing_n_term": 0,
                "missing_c_term": 0,
                "missing_middle": missing[f"{e}_{c}"],
            }
            for e, c, copy in chains
        ],
    )
    if clusters is None:
        clusters = [["104M_A", "112M_A", "112M_B", "118L_A"]]
    clusters_file = tmp_path / "clusters.json"
    clusters_file.write_text(
        json.dumps([{"components": c, "n_components": len(c)} for c in clusters])
    )
    rows = [{"item_id_1": a, "item_id_2": b, "score": 0.95} for a, b in hits]
    layer = _similarity_layer(tmp_path / "layer", rows, "chain")
    return step, clusters_file, layer


def _representatives(step, clusters, out, *extra):
    main(
        ["clusters", "representatives", str(clusters), str(out)]
        + ["--structures", str(step), *extra]
    )
    return json.loads((out / "representatives.json").read_text())


def test_clusters_representatives_accepts_bare_clusters_file(tmp_path, capsys):
    step, clusters, _ = _rep_inputs(tmp_path, _MISSING, _ALL_HITS)
    assert clusters.is_file()
    out = tmp_path / "out"
    reps = _representatives(step, clusters, out, "--policy", _rank_missing(tmp_path))
    assert reps[0]["representative"] == "118L_A"
    summary = json.loads((out / "summary.json").read_text())
    assert summary["step"] == "representatives"
    assert summary["input"] == str(clusters.resolve())
    assert sorted(p.name for p in out.iterdir()) == [
        "representatives.json",
        "summary.json",
    ]
    assert f"-> {out}" in capsys.readouterr().out


def test_clusters_representatives_accepts_clusters_folder(tmp_path):
    step, clusters, _ = _rep_inputs(tmp_path, _MISSING, _ALL_HITS)
    folder = tmp_path / "clusters_dir"
    folder.mkdir()
    shutil.copy(clusters, folder / "clusters.json")
    reps = _representatives(step, folder, tmp_path / "out", "--policy", _rank_missing(tmp_path))
    assert reps[0]["representative"] == "118L_A"


def _rank_missing(tmp_path):
    policy = tmp_path / "rank_missing.yaml"
    policy.write_text("rank:\n  - key: missing_residues\n")
    return str(policy)


def test_clusters_representatives_needs_structures_tables(tmp_path):
    step, clusters, _ = _rep_inputs(tmp_path, _MISSING, _ALL_HITS)
    (step / "entries.jsonl").unlink()
    with pytest.raises(SystemExit, match="clusters representatives: .*no entries table"):
        _representatives(
            step,
            clusters,
            tmp_path / "out",
            "--policy",
            _rank_missing(tmp_path),
        )


_MISSING = {"104M_A": 2, "112M_A": 2, "112M_B": 0, "118L_A": 0}
_ALL_HITS = [("104M_A", "112M_A"), ("104M_A", "118L_A"), ("112M_A", "118L_A")]


def test_representatives_default_policy(tmp_path):
    step, clusters, layer = _rep_inputs(tmp_path, _MISSING, _ALL_HITS)
    out = tmp_path / "reps"
    reps = _representatives(step, clusters, out, "--similarity", str(layer), "--min-score", "0.9")
    assert reps == [
        {
            "representative": "118L_A",
            "members": ["104M_A", "112M_A", "112M_B", "118L_A"],
            "n_members": 4,
        }
    ]
    prov = _summary_policy(out)
    assert prov["n_clusters"] == 1 and prov["items"] == "chain"
    assert prov["n_members"] == 4 and len(prov["layers"]) == 1


def test_representatives_n_hits_breaks_tie(tmp_path):
    missing = dict.fromkeys(_MISSING, 0)
    hits = [("104M_A", "112M_A"), ("112M_A", "118L_A")]
    step, clusters, layer = _rep_inputs(tmp_path, missing, hits)
    reps = _representatives(
        step,
        clusters,
        tmp_path / "out",
        "--similarity",
        str(layer),
        "--min-score",
        "0.9",
    )
    assert reps[0]["representative"] == "112M_A"


def test_representatives_drops_chains_outside_step_folder(tmp_path):
    step, clusters, layer = _rep_inputs(
        tmp_path,
        _MISSING,
        _ALL_HITS,
        clusters=[["104M_A", "112M_A", "112M_B", "118L_A", "999X_A"]] + [["999Y_A"]],
    )
    out = tmp_path / "out"
    reps = _representatives(step, clusters, out, "--similarity", str(layer), "--min-score", "0.9")
    assert len(reps) == 1 and "999X_A" not in reps[0]["members"]
    prov = _summary_policy(out)
    assert prov["n_members_dropped"] == 2
    assert prov["n_clusters_dropped"] == 1


def test_representatives_n_hits_needs_similarity(tmp_path):
    step, clusters, _ = _rep_inputs(tmp_path, _MISSING, _ALL_HITS)
    with pytest.raises(SystemExit, match="n_hits"):
        _representatives(step, clusters, tmp_path / "out")


def test_representatives_policy_without_n_hits_needs_no_layer(tmp_path):
    step, clusters, _ = _rep_inputs(tmp_path, _MISSING, _ALL_HITS)
    policy = tmp_path / "reps.yaml"
    policy.write_text("rank:\n  - key: missing_residues\n")
    reps = _representatives(step, clusters, tmp_path / "out", "--policy", str(policy))
    assert reps[0]["representative"] == "118L_A"


def _iface_rep_inputs(tmp_path, copies=()):
    """1a2c contact layer, its chains table (`copies` marked as symmetry
    copies) and one cluster of all its interfaces, largest first."""

    step, contacts, _, seqs = _iface_inputs(tmp_path)
    _write_jsonl(step / "entries.jsonl", [{"entry_id": "1A2C"}])
    _write_jsonl(
        step / "chains.jsonl",
        [
            {"entry_id": "1A2C", "chain_id": c, "resolution": 2.0}
            | {"copy_of": "X" if c in copies else None}
            | dict.fromkeys(("missing_n_term", "missing_c_term"), 0)
            | {"missing_middle": 0}
            for c in seqs
        ],
    )
    rows = read_records(contacts / "layer.jsonl", ResidueContactRow)
    labelled = label_interfaces(rows, {})
    labelled.sort(key=lambda r: -(r.residues_1 + r.residues_2))
    ids = [f"1A2C_{r.chain_id_1}_{r.chain_id_2}" for r in labelled]
    clusters = tmp_path / "dimers.json"
    clusters.write_text(json.dumps([{"components": sorted(ids), "n_components": len(ids)}]))
    return step, contacts, clusters, labelled


def _iface_reps(step, contacts, clusters, out, *extra):
    main(
        ["clusters", "representatives", str(clusters), str(out)]
        + ["--structures", str(step), "--contacts", str(contacts), *extra]
    )
    return json.loads((out / "representatives.json").read_text())


def test_representatives_interfaces_pick_largest_interface(tmp_path):
    step, contacts, clusters, labelled = _iface_rep_inputs(tmp_path)
    best = labelled[0]
    assert best.residues_1 + best.residues_2 > (labelled[1].residues_1 + labelled[1].residues_2)
    out = tmp_path / "reps"
    reps = _iface_reps(step, contacts, clusters, out)
    assert reps[0]["representative"] == (f"1A2C_{best.chain_id_1}_{best.chain_id_2}")
    assert reps[0]["n_members"] == len(labelled)
    prov = _summary_policy(out)
    assert prov["items"] == "interface"
    assert prov["contacts"] == str(contacts)
    assert prov["policy"]["rank"][0]["key"] == "interface_residues"


def test_representatives_interfaces_skip_symmetry_copies(tmp_path):
    _, _, _, labelled = _iface_rep_inputs(tmp_path / "probe")
    copy = labelled[0].chain_id_1
    step, contacts, clusters, _ = _iface_rep_inputs(tmp_path, copies={copy})
    reps = _iface_reps(step, contacts, clusters, tmp_path / "reps")
    # The largest interface without the copy, not the lowest such id.
    rest = [r for r in labelled if copy not in (r.chain_id_1, r.chain_id_2)]
    best = f"1A2C_{rest[0].chain_id_1}_{rest[0].chain_id_2}"
    assert best != min(f"1A2C_{r.chain_id_1}_{r.chain_id_2}" for r in rest)
    assert reps[0]["representative"] == best


def test_representatives_interfaces_n_hits_from_interface_layer(tmp_path):
    step, contacts, clusters, labelled = _iface_rep_inputs(tmp_path)
    a, b = (f"1A2C_{r.chain_id_1}_{r.chain_id_2}" for r in labelled[-2:])
    layer = _similarity_layer(
        tmp_path / "layer",
        [{"item_id_1": a, "item_id_2": b, "score": 0.5}],
        "interface",
    )
    policy = tmp_path / "rank.yaml"
    policy.write_text("rank:\n  - key: n_hits\n    order: max\n")
    reps = _iface_reps(
        step,
        contacts,
        clusters,
        tmp_path / "reps",
        "--policy",
        str(policy),
        "--similarity",
        str(layer),
        "--min-score",
        "0.1",
    )
    assert reps[0]["representative"] == min(a, b)


def test_clusters_representatives_interface_level_from_contacts(tmp_path):
    step, contacts, clusters, labelled = _iface_rep_inputs(tmp_path)
    reps = _iface_reps(step, contacts, clusters, tmp_path / "out")
    assert reps[0]["n_members"] == len(labelled)
    assert _summary_policy(tmp_path / "out")["items"] == "interface"


def test_clusters_representatives_items_flag_is_gone(tmp_path):
    step, clusters, _ = _rep_inputs(tmp_path, _MISSING, _ALL_HITS)
    with pytest.raises(SystemExit) as exc:
        _representatives(step, clusters, tmp_path / "out", "--items", "chain")
    assert exc.value.code == 2


def test_clusters_representatives_needs_structures(tmp_path):
    _, clusters, _ = _rep_inputs(tmp_path, _MISSING, _ALL_HITS)
    with pytest.raises(SystemExit) as exc:
        main(["clusters", "representatives", str(clusters), str(tmp_path / "o")])
    assert exc.value.code == 2


def test_representatives_rejects_unknown_rank_key(tmp_path):
    step, clusters, _ = _rep_inputs(tmp_path, _MISSING, _ALL_HITS)
    policy = tmp_path / "reps.yaml"
    policy.write_text("rank:\n  - key: bogus\n")
    with pytest.raises(SystemExit, match="bogus"):
        _representatives(step, clusters, tmp_path / "out", "--policy", str(policy))


_FOUR = ("1A2C", "2A2C", "3A2C", "4A2C")


def _four_entry_inputs(tmp_path):
    """The 1a2c contact layer and chains table copied to four entries,
    chain clusters (2A2C_B and 2A2C_C one protein), chain representatives
    (4A2C_C maps to 4A2C_D), and interface and chain layers linking
    1A2C with 2A2C and 3A2C with 4A2C (plus hits below 0.5)."""

    step, contacts, _, _ = _iface_rep_inputs(tmp_path)
    rows = _jsonl(contacts / "layer.jsonl")
    chains = _jsonl(step / "chains.jsonl")
    contacts4 = tmp_path / "contacts4"
    contacts4.mkdir()
    shutil.copy(contacts / "summary.json", contacts4)
    _write_jsonl(
        contacts4 / "layer.jsonl",
        [r | {"entry_id": e} for e in _FOUR for r in rows],
    )
    tables = tmp_path / "tables4"
    tables.mkdir()
    _write_jsonl(tables / "entries.jsonl", [{"entry_id": e} for e in _FOUR])
    _write_jsonl(
        tables / "chains.jsonl",
        [c | {"entry_id": e} for e in _FOUR for c in chains],
    )
    ids = [f"{e}_{c['chain_id']}" for e in _FOUR for c in chains]
    seq90 = tmp_path / "seq90_4.json"
    groups = [[i] for i in ids if i not in ("2A2C_B", "2A2C_C")]
    groups.append(["2A2C_B", "2A2C_C"])
    seq90.write_text(json.dumps([{"components": g, "n_components": len(g)} for g in groups]))
    reps = _chain_reps(
        tmp_path / "reps4.json",
        {i: "4A2C_D" if i == "4A2C_C" else i for i in ids},
    )
    iface = _similarity_layer(
        tmp_path / "iface4",
        [
            {"item_id_1": "1A2C_A_B", "item_id_2": "2A2C_B_D", "score": 0.9},
            {"item_id_1": "3A2C_A_B", "item_id_2": "1A2C_B_C", "score": 0.2},
        ],
        "interface",
    )
    chain = _similarity_layer(
        tmp_path / "chain4",
        [
            {"item_id_1": "3A2C_A", "item_id_2": "4A2C_A", "score": 0.8},
            {"item_id_1": "2A2C_C", "item_id_2": "4A2C_C", "score": 0.1},
        ],
        "chain",
    )
    return tables, contacts4, seq90, reps, iface, chain


def test_pairs_positives_groups_match_clusters_build(tmp_path):
    # The groups match `clusters build --items interface` on the same
    # similarity inputs WITHOUT --structures: `pairs positives` does not
    # link symmetry copies to their source chain, while `clusters build
    # --structures` does.
    tables, contacts, seq90, reps, iface, chain = _four_entry_inputs(tmp_path)
    grp, pos = tmp_path / "groups", tmp_path / "positives"
    shared = ["--contacts", str(contacts), "--chain-representatives", str(reps)]
    shared += ["--min-score", "0.5"]
    main(
        ["clusters", "build", str(iface), str(chain), str(grp)] + ["--items", "interface", *shared]
    )
    main(
        ["pairs", "positives", str(iface), str(chain), str(pos), *shared]
        + ["--structures", str(tables), "--chain-clusters", str(seq90)]
        + ["--table-format", "jsonl"]
    )
    built = json.loads((grp / "clusters.json").read_text())
    assert len(built) == 2  # 1A2C+2A2C and 3A2C+4A2C
    summary = json.loads((pos / "summary.json").read_text())
    assert summary["counts"]["groups"] == len(built)
    kept = {p["dimer"] for p in _jsonl(pos / "positives.jsonl")}
    restricted = [sorted(set(c["components"]) & kept) for c in built]
    assert sorted(c for c in restricted if c) == sorted(
        sorted(c["components"]) for c in json.loads((pos / "clusters.json").read_text())
    )


def _pairs_inputs(tmp_path, homomers=False):
    """1a2c structures tables and contact layer, chain clusters (every
    chain alone, or all in one with `homomers`) and an empty interface
    layer."""

    step, contacts, _, labelled = _iface_rep_inputs(tmp_path)
    dimers = sorted(f"1A2C_{r.chain_id_1}_{r.chain_id_2}" for r in labelled)
    chains = sorted({f"1A2C_{c}" for r in labelled for c in (r.chain_id_1, r.chain_id_2)})
    chain_groups = [chains] if homomers else [[c] for c in chains]
    seq90 = tmp_path / "seq90_clusters.json"
    seq90.write_text(json.dumps([{"components": c, "n_components": len(c)} for c in chain_groups]))
    iface = _similarity_layer(tmp_path / "iface", None, "interface")
    return step, contacts, seq90, iface, dimers


def _positives(step, contacts, seq90, iface, out, *extra):
    main(
        ["pairs", "positives", str(iface), str(out)]
        + ["--contacts", str(contacts), "--structures", str(step)]
        + ["--chain-clusters", str(seq90), "--min-score", "0.5"]
        + ["--table-format", "jsonl", *extra]
    )


def test_pairs_positives_writes_positives_and_dropped(tmp_path):
    step, contacts, seq90, iface, dimers = _pairs_inputs(tmp_path)
    out = tmp_path / "positives"
    _positives(step, contacts, seq90, iface, out)

    positives = _jsonl(out / "positives.jsonl")
    dropped = _jsonl(out / "dropped.jsonl") if len(positives) < len(dimers) else []
    assert sorted([p["dimer"] for p in positives] + [d["dimer"] for d in dropped]) == dimers
    assert {p["kind"] for p in positives} == {"heteromer"}
    # No two positives share a chain (sharing a chain makes them similar).
    sides = [(p["chain_id_1"], p["chain_id_2"]) for p in positives]
    flat = [c for pair in sides for c in pair]
    assert len(flat) == len(set(flat))
    summary = json.loads((out / "summary.json").read_text())
    assert summary["step"] == "rebalance"
    assert summary["input"] == str(iface.resolve())
    assert summary["previous_summary"] == str(iface / "summary.json")
    assert summary["counts"]["groups"] == 1
    assert summary["counts"]["dimers_in"] == len(dimers)
    assert summary["counts"]["positives:heteromer"] == len(positives)
    policy = summary["policy"]
    assert policy["rank"]["items"] == "interface"
    assert "clusters" not in policy
    assert policy["layers"][0]["similarity_layer"] == str(iface.resolve())
    assert policy["contacts"] == str(contacts.resolve())
    assert policy["structures_dir"] == str(step.resolve())
    assert policy["chain_clusters"] == str(seq90.resolve())


def test_pairs_positives_homomer_only_group_keeps_one(tmp_path):
    step, contacts, seq90, iface, dimers = _pairs_inputs(tmp_path, homomers=True)
    out = tmp_path / "positives"
    _positives(step, contacts, seq90, iface, out)

    positives = _jsonl(out / "positives.jsonl")
    assert [p["kind"] for p in positives] == ["homomer"]
    dropped = _jsonl(out / "dropped.jsonl")
    assert {d["reason"] for d in dropped} == {"not_most_connected"}
    assert len(dropped) == len(dimers) - 1


def test_pairs_positives_chain_missing_from_chain_clusters_exits(tmp_path):
    step, contacts, seq90, iface, _ = _pairs_inputs(tmp_path)
    clusters = json.loads(seq90.read_text())
    missing = clusters.pop()["components"][0]
    seq90.write_text(json.dumps(clusters))
    with pytest.raises(SystemExit, match=f"pairs positives: chain {missing}"):
        _positives(step, contacts, seq90, iface, tmp_path / "out")


def test_pairs_positives_needs_structures_tables(tmp_path):
    step, contacts, seq90, iface, _ = _pairs_inputs(tmp_path)
    bare = tmp_path / "bare"
    bare.mkdir()
    with pytest.raises(SystemExit, match="pairs positives: .* run `pandora structures curate`"):
        _positives(bare, contacts, seq90, iface, tmp_path / "out")


def test_pairs_positives_needs_contacts_and_structures_flags(tmp_path):
    step, contacts, seq90, iface, _ = _pairs_inputs(tmp_path)
    for missing in ("--contacts", "--structures"):
        argv = ["pairs", "positives", str(iface), str(tmp_path / "out")]
        argv += ["--contacts", str(contacts), "--structures", str(step)]
        argv += ["--chain-clusters", str(seq90), "--min-score", "0.5"]
        i = argv.index(missing)
        del argv[i : i + 2]
        with pytest.raises(SystemExit) as exc:
            main(argv)
        assert exc.value.code == 2


def test_pairs_positives_rejects_entry_layer(tmp_path):
    step, contacts, seq90, _, _ = _pairs_inputs(tmp_path)
    entry = _similarity_layer(tmp_path / "entry", None, "entry")
    with pytest.raises(SystemExit, match="pairs positives: .* entry layer"):
        _positives(step, contacts, seq90, entry, tmp_path / "out")


def test_pairs_positives_bare_table_needs_similarity_items(tmp_path):
    step, contacts, seq90, _, _ = _pairs_inputs(tmp_path)
    row = {"item_id_1": "1A2C_A", "item_id_2": "1A2C_C", "score": 0.9}
    table = _similarity_layer(tmp_path / "tm", [row], "chain") / "layer.parquet"
    with pytest.raises(SystemExit, match="--similarity-items"):
        _positives(step, contacts, seq90, table, tmp_path / "out")
    out = tmp_path / "out"
    _positives(step, contacts, seq90, table, out, "--similarity-items", "chain")
    assert _summary_policy(out)["layers"][0]["items"] == "chain"


def test_pairs_positives_rejects_n_hits_rank(tmp_path):
    step, contacts, seq90, iface, _ = _pairs_inputs(tmp_path)
    policy = tmp_path / "rank.yaml"
    policy.write_text("rank:\n  - key: n_hits\n")
    with pytest.raises(SystemExit, match="pairs positives: rank key 'n_hits'"):
        _positives(
            step,
            contacts,
            seq90,
            iface,
            tmp_path / "out",
            "--policy",
            str(policy),
        )


def test_pairs_positives_refuses_existing_output(tmp_path):
    step, contacts, seq90, iface, _ = _pairs_inputs(tmp_path)
    out = tmp_path / "positives"
    _positives(step, contacts, seq90, iface, out)
    with pytest.raises(SystemExit, match="overwrite"):
        _positives(step, contacts, seq90, iface, out)
    _positives(step, contacts, seq90, iface, out, "--overwrite")
    assert (out / "summary.json").exists()


_OUTSIDE = [f"{n}XXX_A" for n in range(2, 10)]


def _negatives_inputs(tmp_path):
    """A positives folder over 1a2c, representatives (every chain its
    own, plus eight outside proteins) and an empty TM layer."""

    step, contacts, seq90, iface, _ = _pairs_inputs(tmp_path)
    positives = tmp_path / "positives"
    _positives(step, contacts, seq90, iface, positives)
    chains = [c for g in json.loads(seq90.read_text()) for c in g["components"]]
    reps = _chain_reps(
        tmp_path / "reps.json",
        {c: c for c in [*chains, *_OUTSIDE]},
    )
    tm = _similarity_layer(tmp_path / "tm", None, "chain")
    return positives, reps, tm, contacts


def _negatives(positives, reps, tm, contacts, out, *extra):
    main(
        ["pairs", "negatives", str(positives), str(out)]
        + ["--representatives", str(reps), "--similarity", str(tm)]
        + ["--min-score", "0.5", "--contacts", str(contacts)]
        + ["--table-format", "jsonl", *extra]
    )


def test_pairs_negatives_writes_pairs_and_summary(tmp_path):
    positives, reps, tm, contacts = _negatives_inputs(tmp_path)
    out = tmp_path / "negatives"
    _negatives(positives, reps, tm, contacts, out, "--seed", "3")

    n_positives = len(_jsonl(positives / "positives.jsonl"))
    pairs = _jsonl(out / "negatives.jsonl")
    summary = json.loads((out / "summary.json").read_text())
    assert summary["step"] == "negatives"
    assert summary["policy"]["seed"] == 3
    assert summary["policy"]["hit_filter"]["min_score"] == 0.5
    assert summary["input"] == str((positives / "positives.jsonl").resolve())
    assert summary["previous_summary"] == str(positives / "summary.json")
    rows = _jsonl(positives / "positives.jsonl")
    in_positives = {f"1A2C_{r[side]}" for r in rows for side in ("chain_id_1", "chain_id_2")}
    counts = summary["counts"]
    assert counts["positives"] == n_positives
    n_reps = len(json.loads(reps.read_text()))
    assert counts["pool"] == n_reps - len(in_positives)
    assert counts["negatives"] == len(pairs)
    assert counts["negatives"] + counts["unpaired"] == n_positives
    assert len(summary["policy"]["unpaired"]) == counts["unpaired"]
    assert all(p["chain_1"] in in_positives for p in pairs)
    assert not {p["chain_2"] for p in pairs} & in_positives
    assert len({p["chain_2"] for p in pairs}) == len(pairs)


def test_pairs_negatives_takes_positives_table(tmp_path):
    positives, reps, tm, contacts = _negatives_inputs(tmp_path)
    _negatives(positives, reps, tm, contacts, tmp_path / "n1")
    _negatives(positives / "positives.jsonl", reps, tm, contacts, tmp_path / "n2")
    assert _jsonl(tmp_path / "n1" / "negatives.jsonl") == _jsonl(
        tmp_path / "n2" / "negatives.jsonl"
    )


def test_pairs_negatives_needs_chain_layer(tmp_path):
    positives, reps, _, contacts = _negatives_inputs(tmp_path)
    iface = _similarity_layer(tmp_path / "iface2", None, "interface")
    with pytest.raises(SystemExit, match="pairs negatives: .*chain layer"):
        _negatives(positives, reps, iface, contacts, tmp_path / "out")


def test_pairs_negatives_empty_contacts_layer(tmp_path):
    positives, reps, tm, _ = _negatives_inputs(tmp_path)
    empty = tmp_path / "no_contacts"
    empty.mkdir()
    (empty / "summary.json").write_text(json.dumps({"policy": {"template": "residue_contacts"}}))
    out = tmp_path / "negatives"
    _negatives(positives, reps, tm, empty, out)
    summary = json.loads((out / "summary.json").read_text())
    assert summary["counts"]["unpaired"] == 0


def test_pairs_negatives_needs_positives_table(tmp_path):
    _, reps, tm, contacts = _negatives_inputs(tmp_path)
    with pytest.raises(SystemExit, match="pairs negatives: .* has no positives table"):
        _negatives(tmp_path / "tm", reps, tm, contacts, tmp_path / "out")


def test_pairs_negatives_empty_positives_folder(tmp_path):
    positives, reps, tm, contacts = _negatives_inputs(tmp_path)
    (positives / "positives.jsonl").unlink()  # no positives kept
    out = tmp_path / "negatives"
    _negatives(positives, reps, tm, contacts, out)
    summary = json.loads((out / "summary.json").read_text())
    assert summary["counts"]["positives"] == 0
    assert summary["counts"]["negatives"] == 0
    assert not (out / "negatives.jsonl").exists()


def test_pairs_negatives_refuses_existing_output(tmp_path):
    positives, reps, tm, contacts = _negatives_inputs(tmp_path)
    out = tmp_path / "negatives"
    _negatives(positives, reps, tm, contacts, out)
    with pytest.raises(SystemExit, match="overwrite"):
        _negatives(positives, reps, tm, contacts, out)


def test_pairs_positives_passes_interface_residues_to_coverage_filter(tmp_path, monkeypatch):
    # A chain layer filtered by min_interface_coverage, as `clusters
    # build` takes.
    step, contacts, seq90, _, _ = _pairs_inputs(tmp_path)
    row = {"item_id_1": "1A2C_A", "item_id_2": "1A2C_B", "score": 0.9}
    row |= {"start_1": 1, "end_1": 50, "start_2": 1, "end_2": 50}
    tm = _similarity_layer(tmp_path / "tm", [row], "chain")
    captured = {}

    def fake_edges(batches, hit_filter, interface_residues=None):
        captured["residues"] = interface_residues
        raise _Captured

    monkeypatch.setattr("pandora.cli._io.similarity_edges", fake_edges)
    hit_filter = tmp_path / "filter.yaml"
    hit_filter.write_text("min_interface_coverage: 0.5\n")
    with pytest.raises(_Captured):
        main(
            ["pairs", "positives", str(tm), str(tmp_path / "out")]
            + ["--contacts", str(contacts), "--structures", str(step)]
            + ["--chain-clusters", str(seq90), "--hit-filter", str(hit_filter)]
        )

    assert captured["residues"]
    assert "1A2C_A" in captured["residues"]


def test_pairs_positives_writes_clusters_json_and_kinds(tmp_path):
    step, contacts, seq90, iface, _ = _pairs_inputs(tmp_path)
    out = tmp_path / "positives"
    _positives(step, contacts, seq90, iface, out)

    positives = _jsonl(out / "positives.jsonl")
    kept = json.loads((out / "clusters.json").read_text())
    assert not (out / "groups.json").exists()
    assert sorted(d for g in kept for d in g["components"]) == sorted(p["dimer"] for p in positives)
    assert all(g["n_components"] == len(g["components"]) for g in kept)
    kinds = _jsonl(out / "kinds" / "layer.jsonl")
    assert {f"{r['entry_id']}_{r['chain_id_1']}_{r['chain_id_2']}": r["label"] for r in kinds} == {
        p["dimer"]: p["kind"] for p in positives
    }
    summary = json.loads((out / "kinds" / "summary.json").read_text())
    assert summary["policy"]["template"] == "interface_labels"
    assert summary["previous_summary"] == str(out / "summary.json")

    # The positives folder is a clusters input as it is.
    main(["splits", "assign", str(out), str(tmp_path / "split")] + ["--labels", str(out / "kinds")])
    assert (tmp_path / "split" / "splits.json").exists()


def test_pairs_positives_overwrite_clears_clusters_and_kinds(tmp_path):
    step, contacts, seq90, iface, _ = _pairs_inputs(tmp_path)
    out = tmp_path / "positives"
    _positives(step, contacts, seq90, iface, out)
    (out / "kinds" / "stale.txt").write_text("x")
    _positives(step, contacts, seq90, iface, out, "--overwrite")
    assert not (out / "kinds" / "stale.txt").exists()
    assert (out / "clusters.json").exists()


def test_old_pairs_commands_are_gone(capsys):
    for old in ("rebalance", "negatives", "assemble"):
        with pytest.raises(SystemExit) as exc:
            main([old, "--help"])
        assert exc.value.code == 2
    assert "invalid choice" in capsys.readouterr().err


def test_splits_stratify_records_flag(tmp_path):
    clusters = _kinds_clusters(tmp_path, _KIND_GROUPS)
    rows = _kind_rows(_KIND_GROUPS, {"1H0", "1H1", "1H2"})
    labels = _labels_layer(tmp_path, "chain_labels", rows)
    main(["splits", "assign", str(clusters), str(tmp_path / "out")] + ["--stratify", str(labels)])
    summary = json.loads((tmp_path / "out" / "summary.json").read_text())
    assert summary["policy"]["stratify"] is True


def _assemble_inputs(tmp_path):
    """Positives, negatives (seed 0), stratified splits and the inputs
    `pairs negatives` used."""

    positives, reps, tm, contacts = _negatives_inputs(tmp_path)
    negatives = tmp_path / "negatives"
    _negatives(positives, reps, tm, contacts, negatives)
    main(
        ["splits", "assign", str(positives)]
        + [str(tmp_path / "splits"), "--stratify", str(positives / "kinds")]
    )
    splits = tmp_path / "splits"
    return positives, negatives, splits, reps, tm


def _assemble(positives, negatives, splits, reps, tm, out, *extra):
    main(
        ["pairs", "assemble", str(positives), str(out)]
        + ["--negatives", str(negatives), "--splits", str(splits)]
        + ["--representatives", str(reps), "--similarity", str(tm)]
        + ["--min-score", "0.5", "--table-format", "jsonl", *extra]
    )


def test_pairs_assemble_writes_pairs_and_summary(tmp_path, capsys):
    positives, negatives, splits, reps, tm = _assemble_inputs(tmp_path)
    out = tmp_path / "dataset"
    _assemble(positives, negatives, splits, reps, tm, out)

    rows = _jsonl(out / "pairs.jsonl")
    n_pos = len(_jsonl(positives / "positives.jsonl"))
    n_neg = len(_jsonl(negatives / "negatives.jsonl"))
    assert [r["label"] for r in rows] == [1] * n_pos + [0] * n_neg
    split_of = {
        d: name
        for name, members in json.loads((splits / "splits.json").read_text()).items()
        for d in members
    }
    assert all(r["split"] == split_of[r["positive"]] for r in rows)
    summary = json.loads((out / "summary.json").read_text())
    assert summary["step"] == "assemble"
    assert summary["input"] == str((positives / "positives.jsonl").resolve())
    assert summary["previous_summary"] == str(positives / "summary.json")
    assert summary["policy"]["splits"] == str((splits / "splits.json").resolve())
    counts = summary["counts"]
    assert sum(v for k, v in counts.items() if k.startswith("pairs:")) == len(rows)
    assert counts["negatives_c_leak_positive"] == 0
    assert counts["negatives_c_leak_negative"] == 0
    assert counts["positives_unpaired"] == n_pos - n_neg
    assert "pairs assemble: warning" not in capsys.readouterr().err
    # Every split and label has a count, zero included.
    for split in ("train", "val", "test"):
        for label in (0, 1):
            assert f"pairs:{split}:{label}" in counts


def test_pairs_assemble_warns_on_other_representatives(tmp_path, capsys):
    positives, negatives, splits, reps, tm = _assemble_inputs(tmp_path)
    other = tmp_path / "other_reps.json"
    other.write_text(reps.read_text())
    _assemble(positives, negatives, splits, other, tm, tmp_path / "d")
    assert "pairs assemble: warning" in capsys.readouterr().err


def test_pairs_assemble_no_warning_without_negatives_summary(tmp_path, capsys):
    positives, negatives, splits, reps, tm = _assemble_inputs(tmp_path)
    (negatives / "summary.json").unlink()
    other = tmp_path / "other_reps.json"
    other.write_text(reps.read_text())
    capsys.readouterr()
    _assemble(positives, negatives, splits, other, tm, tmp_path / "d")
    assert "warning" not in capsys.readouterr().err
    assert (tmp_path / "d" / "pairs.jsonl").exists()


def test_pairs_assemble_empty_negatives_folder(tmp_path):
    positives, negatives, splits, reps, tm = _assemble_inputs(tmp_path)
    (negatives / "negatives.jsonl").unlink()  # no negatives drawn
    out = tmp_path / "dataset"
    _assemble(positives, negatives, splits, reps, tm, out)
    rows = _jsonl(out / "pairs.jsonl")
    assert {r["label"] for r in rows} == {1}


def test_pairs_assemble_refuses_existing_output(tmp_path):
    positives, negatives, splits, reps, tm = _assemble_inputs(tmp_path)
    out = tmp_path / "dataset"
    _assemble(positives, negatives, splits, reps, tm, out)
    with pytest.raises(SystemExit, match="overwrite"):
        _assemble(positives, negatives, splits, reps, tm, out)


def test_pairs_assemble_same_file_other_spelling_no_warning(tmp_path, capsys):
    positives, negatives, splits, reps, tm = _assemble_inputs(tmp_path)
    (tmp_path / "sub").mkdir()
    spelled = tmp_path / "sub" / ".." / reps.name
    _assemble(positives, negatives, splits, spelled, tm, tmp_path / "d")
    assert "pairs assemble: warning" not in capsys.readouterr().err


def _run_size_guard(tmp_path, limit=None, extra_files=()):
    raw = tmp_path / "raw"
    raw.mkdir()
    for fixture in ("ar/1ar2.cif", "b6/1b6w.cif"):  # estimates 1714, 1064
        shutil.copy(FIXTURES_DIR / fixture, raw)
    for name, text in extra_files:
        (raw / name).write_text(text)
    policy = tmp_path / "policy.yaml"
    policy.write_text(
        "policy_id: t\npolicy_name: t\npolicy_version: '1'\n"
        "assembly_rules:\n"
        "  strategy: standardize_biological_assembly\n"
        "  preferred_assembly_source: first\n"
        + (f"max_atoms: {limit}\n" if limit is not None else "")
    )
    out = tmp_path / "out"
    _canonicalise(raw, out, policy=policy)
    return out


def test_canonicalise_skips_entry_over_max_atoms(tmp_path):
    out = _run_size_guard(tmp_path, limit=1500)
    failures = _jsonl(out / "failures.jsonl")
    assert [f["error_type"] for f in failures] == ["TooLarge"]
    assert failures[0]["path"].endswith("1ar2.cif")
    assert "1714" in failures[0]["message"]
    assert "1500" in failures[0]["message"]
    counts = json.loads((out / "summary.json").read_text())["counts"]
    assert counts["entries_too_large"] == 1
    assert counts["entries_failed"] == 1
    assert counts["entries_kept"] == 1


def test_canonicalise_keeps_entry_at_max_atoms(tmp_path):
    out = _run_size_guard(tmp_path, limit=1714)
    assert _jsonl(out / "failures.jsonl") == []


def test_canonicalise_without_max_atoms_skips_estimate(tmp_path, monkeypatch):
    def _fail(*args, **kwargs):
        raise AssertionError("estimate_atom_count called without max_atoms")

    monkeypatch.setattr(
        "pandora.cli.structures.estimate_atom_count",
        _fail,
        raising=False,
    )
    out = _run_size_guard(tmp_path)
    counts = json.loads((out / "summary.json").read_text())["counts"]
    assert counts["entries_kept"] == 2
    assert "entries_too_large" not in counts


def test_canonicalise_unreadable_file_is_a_failure_line(tmp_path):
    out = _run_size_guard(tmp_path, limit=1500, extra_files=[("broken.cif", "not a cif\n")])
    failures = _jsonl(out / "failures.jsonl")
    broken = [f for f in failures if f["path"].endswith("broken.cif")]
    assert len(broken) == 1
    assert broken[0]["error_type"] != "TooLarge"


# --- shared input and output helpers (pandora/cli/_io.py) ---


def _ns(**overrides):
    """An argparse.Namespace with the similarity flag defaults."""

    import argparse

    defaults = {
        "similarity": [],
        "similarity_items": None,
        "hit_filter": None,
        "min_score": None,
        "min_coverage": None,
    }
    return argparse.Namespace(**(defaults | overrides))


def _bare_layer(tmp_path):
    """An entry-level layer.parquet moved out of its layer folder."""

    layer = _similarity_layer(
        tmp_path / "layer",
        [{"item_id_1": "104M", "item_id_2": "112M", "score": 0.9}],
        "entry",
    )
    bare = tmp_path / "bare.parquet"
    (layer / "layer.parquet").rename(bare)
    return bare


def test_resolve_file_accepts_folder_or_file(tmp_path):
    (tmp_path / "clusters.json").write_text("[]")
    found = tmp_path / "clusters.json"
    assert _io.resolve_file("x y", tmp_path, "clusters.json") == found
    assert _io.resolve_file("x y", found, "clusters.json") == found
    with pytest.raises(SystemExit, match="x y: .* has no clusters.json"):
        _io.resolve_file("x y", tmp_path / "empty", "clusters.json")


def test_resolve_table_accepts_folder_or_file(tmp_path):
    _write_jsonl(tmp_path / "pairs.jsonl", [{"a": 1}])
    found = tmp_path / "pairs.jsonl"
    assert _io.resolve_table("x y", tmp_path, "pairs") == found
    assert _io.resolve_table("x y", found, "pairs") == found
    with pytest.raises(SystemExit, match="x y: .* has no pairs table"):
        _io.resolve_table("x y", tmp_path / "empty", "pairs")


def test_require_tables_names_curate(tmp_path):
    with pytest.raises(SystemExit, match="run `pandora structures curate` first"):
        _io.require_tables("similarity mmseqs", tmp_path)
    (tmp_path / "x").mkdir()
    step, _ = _cluster_inputs(tmp_path / "x")
    assert _io.require_tables("similarity mmseqs", step) == (
        step / "entries.jsonl",
        step / "chains.jsonl",
    )


def test_prepare_output_dir_names_the_command(tmp_path):
    (tmp_path / "summary.json").write_text("{}")
    with pytest.raises(SystemExit, match="^x y: .* already holds"):
        _io.prepare_output_dir("x y", tmp_path, ["summary.json"], False)


def test_read_summary_reads_only_summary_json(tmp_path):
    assert _io.read_summary(tmp_path) is None
    assert _io.input_summary(tmp_path) is None
    (tmp_path / "layer.jsonl").write_text("{}")
    assert _io.read_summary(tmp_path) is None
    (tmp_path / "summary.json").write_text('{"step": "new"}')
    assert _io.read_summary(tmp_path) == {"step": "new"}
    assert _io.input_summary(tmp_path) == tmp_path / "summary.json"


def test_add_out_and_similarity_flags():
    import argparse

    p = argparse.ArgumentParser()
    _io.add_out(p)
    _io.add_similarity_inputs(p, positional=True)
    args = p.parse_args(["out", "a", "b", "--similarity-items", "chain", "--min-score", "0.5"])
    assert args.out == "out"
    assert args.similarity == ["a", "b"]
    assert args.table_format == "parquet"
    assert not args.overwrite
    assert args.similarity_items == ["chain"]
    p = argparse.ArgumentParser()
    _io.add_out(p, tables=False)
    _io.add_similarity_inputs(p, positional=False)
    args = p.parse_args(["out", "--similarity", "a", "--similarity", "b"])
    assert args.similarity == ["a", "b"]
    assert not hasattr(args, "table_format")


def test_similarity_inputs_bare_table_needs_items(tmp_path):
    bare = _bare_layer(tmp_path)
    with pytest.raises(SystemExit, match="--similarity-items"):
        _io.similarity_inputs("clusters build", _ns(similarity=[bare], min_score=[0.5]))
    (inp,) = _io.similarity_inputs(
        "clusters build",
        _ns(similarity=[bare], similarity_items=["entry"], min_score=[0.5]),
    )
    assert inp.table == bare
    assert inp.items == "entry"
    assert inp.hit_filter.min_score == 0.5


def test_similarity_inputs_folder_without_summary_needs_items(tmp_path):
    layer = _similarity_layer(
        tmp_path / "l",
        [{"item_id_1": "1A_A", "item_id_2": "1B_A", "score": 1.0}],
        "chain",
    )
    (layer / "summary.json").unlink()
    with pytest.raises(SystemExit, match="--similarity-items"):
        _io.similarity_inputs("clusters build", _ns(similarity=[layer], min_score=[0.5]))


def test_similarity_inputs_items_disagreeing_with_summary_exits(tmp_path):
    layer = _similarity_layer(tmp_path / "l", None, "chain")
    args = _ns(similarity=[layer], similarity_items=["entry"], min_score=[1])
    with pytest.raises(SystemExit, match="clusters build: .*entry.*chain"):
        _io.similarity_inputs("clusters build", args)
    (inp,) = _io.similarity_inputs("clusters build", _ns(similarity=[layer], min_score=[1]))
    assert inp.items == "chain"
    assert inp.table is None  # an empty layer


def test_similarity_inputs_items_once_or_per_input(tmp_path):
    a = _bare_layer(tmp_path / "a")
    b = _bare_layer(tmp_path / "b")
    once = _ns(similarity=[a, b], similarity_items=["chain"], min_score=[1])
    assert [i.items for i in _io.similarity_inputs("x y", once)] == [
        "chain",
        "chain",
    ]
    each = _ns(similarity=[a, b], similarity_items=["chain", "entry"], min_score=[1])
    assert [i.items for i in _io.similarity_inputs("x y", each)] == [
        "chain",
        "entry",
    ]
    three = _ns(
        similarity=[a, b],
        similarity_items=["chain", "entry", "chain"],
        min_score=[1],
    )
    with pytest.raises(SystemExit, match="x y: give --similarity-items once"):
        _io.similarity_inputs("x y", three)


def test_structure_files_finds_gzipped_flat_files(tmp_path):
    shutil.copy(FIXTURES_DIR / "04" / "104m.cif", tmp_path / "104m.cif")
    with gzip.open(tmp_path / "112m.cif.gz", "wb") as handle:
        handle.write((FIXTURES_DIR / "12" / "112m.cif").read_bytes())
    assert _io.structure_files(tmp_path) == [
        tmp_path / "104m.cif",
        tmp_path / "112m.cif.gz",
    ]
    assert sorted(_io.structure_index(tmp_path)) == ["104M", "112M"]


def test_annotations_contacts_reads_real_structures_curate_folder(tmp_path):
    _, curated = _canonicalise_and_curate(tmp_path)
    out = tmp_path / "contacts"
    _compute(curated, out)
    summary = json.loads((out / "summary.json").read_text())
    assert summary["counts"]["entries"] == 1
    assert summary["previous_summary"] == str(curated / "summary.json")


# Final-review fixes.


def test_drop_contained_refuses_its_input_as_output(tmp_path):
    step, clusters = _contained_inputs(tmp_path)
    before = sorted(p.relative_to(step) for p in step.rglob("*"))
    with pytest.raises(SystemExit, match="structures drop-contained: .*input folder"):
        _dedup_contained(step, clusters, step, "--overwrite")
    assert sorted(p.relative_to(step) for p in step.rglob("*")) == before


def test_drop_contained_missing_structure_file_is_one_line(tmp_path):
    step, clusters = _contained_inputs(tmp_path)
    (step / "structures" / "cc" / "3ccc.cif").unlink()
    out = tmp_path / "out"
    with pytest.raises(SystemExit, match="^structures drop-contained: .*3ccc.cif"):
        _dedup_contained(step, clusters, out)
    assert not out.exists()


def test_entry_point_reads_entries_txt_of_a_folder(tmp_path):
    _pdbe_tree(tmp_path / "entry")
    scan = tmp_path / "scan"
    _scan(str(tmp_path / "entry"), str(scan), "--path-template", PDBE_TEMPLATE)
    _canonicalise(scan, tmp_path / "canon")
    summary = json.loads((tmp_path / "canon" / "summary.json").read_text())
    assert summary["counts"]["entries_kept"] == 2


@pytest.mark.parametrize(
    "command, extra",
    [
        (["structures", "canonicalise"], ["--policy", str(CANON_POLICY)]),
        (["annotations", "contacts"], []),
    ],
)
def test_entry_point_empty_folder_exits(tmp_path, command, extra):
    empty = tmp_path / "empty"
    empty.mkdir()
    with pytest.raises(
        SystemExit,
        match=f"^{' '.join(command)}: .*holds no .cif/.cif.gz files or entries.txt",
    ):
        main([*command, str(empty), str(tmp_path / "out"), *extra])


def test_splits_assign_accepts_bare_labels_table(tmp_path):
    clusters = _kinds_clusters(tmp_path, _KIND_GROUPS)
    table = tmp_path / "labels.jsonl"
    _write_jsonl(table, _kind_rows(_KIND_GROUPS, {"1H0"}))
    _partition(tmp_path, clusters, table)
    summary = json.loads((tmp_path / "out" / "summary.json").read_text())
    assert summary["policy"]["labels_layer"] == str(table.resolve())


def test_annotations_contact_counts_accepts_bare_parquet(tmp_path):
    contacts = tmp_path / "interfaces"
    main(["annotations", "contacts", str(_step_folder(tmp_path)), str(contacts)])
    out = tmp_path / "counts"
    _count(contacts / "layer.parquet", out, "chain")
    assert read_records(out / "layer.jsonl", LayerRow)


def test_bare_contacts_table_is_checked_by_columns(tmp_path):
    table = tmp_path / "t.jsonl"
    _write_jsonl(table, [{"entry_id": "1A2C", "chain_id_1": "A", "chain_id_2": "B"}])
    with pytest.raises(SystemExit, match="^annotations contact-counts: .*key columns"):
        _count(table, tmp_path / "o", "chain")


def test_structures_curate_missing_policy_is_one_line(tmp_path):
    raw = tmp_path / "raw"
    raw.mkdir()
    shutil.copy(FIXTURES_DIR / "04" / "104m.cif", raw / "104m.cif")
    with pytest.raises(SystemExit, match="^structures curate: .*missing.yaml"):
        main(
            ["structures", "curate", str(raw), str(tmp_path / "o")]
            + ["--policy", str(tmp_path / "missing.yaml")]
        )


def test_invalid_policy_is_one_line(tmp_path):
    raw = tmp_path / "raw"
    raw.mkdir()
    shutil.copy(FIXTURES_DIR / "04" / "104m.cif", raw / "104m.cif")
    policy = tmp_path / "p.yaml"
    policy.write_text("policy_name: x\n")
    with pytest.raises(SystemExit) as exc:
        main(["structures", "curate", str(raw), str(tmp_path / "o")] + ["--policy", str(policy)])
    assert str(exc.value.code).startswith(f"structures curate: {policy}: ")
    assert "\n" not in str(exc.value.code)


def test_splits_assign_malformed_clusters_json_is_one_line(tmp_path):
    bad = tmp_path / "bad.json"
    bad.write_text("{not json")
    with pytest.raises(SystemExit, match="^splits assign: .*bad.json"):
        main(["splits", "assign", str(bad), str(tmp_path / "o")])


def test_annotations_import_missing_table_is_one_line(tmp_path):
    step = _step_folder(tmp_path)
    description = tmp_path / "d.yaml"
    description.write_text("name: x\ntemplate: interface_labels\ntool: t\ntool_version: '1'\n")
    with pytest.raises(SystemExit, match="^annotations import: .*missing"):
        main(
            ["annotations", "import", str(tmp_path / "missing.jsonl")]
            + [str(tmp_path / "o"), "--structures", str(step)]
            + ["--description", str(description)]
        )


def test_similarity_import_error_has_prefix(tmp_path):
    (tmp_path / "g.yaml").write_text("name: g\ntemplate: similarity\nitems: entry\ntool: R\n")
    with pytest.raises(SystemExit, match="^similarity import: cannot import"):
        main(
            ["similarity", "import", str(tmp_path / "missing.tsv")]
            + [str(tmp_path / "out"), "--description", str(tmp_path / "g.yaml")]
            + ["--structures", str(_similarity_step(tmp_path))]
        )


def test_check_table_format_names_the_command(monkeypatch):
    monkeypatch.setitem(sys.modules, "pandas", None)
    with pytest.raises(SystemExit, match="^structures curate: Parquet"):
        _io.check_table_format("structures curate", "parquet")


def test_pairs_assemble_layer_table_of_negatives_folder_no_warning(tmp_path, capsys):
    import pyarrow as pa
    import pyarrow.parquet as pq

    positives, negatives, splits, reps, tm = _assemble_inputs(tmp_path)
    rows = [{"item_id_1": "9XXX_A", "item_id_2": "8XXX_A", "score": 0.1}]
    pq.write_table(pa.Table.from_pylist(rows), tm / "layer.parquet")
    capsys.readouterr()
    main(
        ["pairs", "assemble", str(positives), str(tmp_path / "d")]
        + ["--negatives", str(negatives), "--splits", str(splits)]
        + ["--representatives", str(reps)]
        + ["--similarity", str(tm / "layer.parquet")]
        + ["--similarity-items", "chain", "--min-score", "0.5"]
        + ["--table-format", "jsonl"]
    )
    assert "warning" not in capsys.readouterr().err


@pytest.mark.parametrize(
    "argv",
    [
        ["annotations", "dimer-length", "C", "X"]
        + ["--structures", "X", "--max-total-residues", "5"],
        ["annotations", "interface-gaps", "C", "X", "--structures", "X"],
        ["clusters", "build", "C", "X", "--structures", "X"] + ["--min-score", "0.5"],
        ["pairs", "positives", "C", "X", "--contacts", "X"]
        + ["--structures", "C", "--chain-clusters", "C", "--min-score", "0.5"],
        ["similarity", "interface-overlap", "C", "X"]
        + ["--chain-clusters", "C", "--structures", "X"],
        ["structures", "drop-contained", "C", "X", "--clusters", "X"],
        ["splits", "assign", "C", "X", "--labels", "X"],
    ],
)
def test_out_may_not_be_any_input_folder(tmp_path, argv):
    folders = {"C": tmp_path / "c", "X": tmp_path / "x"}
    for folder in folders.values():
        folder.mkdir()
    (folders["X"] / "summary.json").write_text("{}")
    args = [str(folders.get(a, a)) for a in argv]
    with pytest.raises(SystemExit, match=f"^{argv[0]} {argv[1]}: .*is an input folder"):
        main([*args, "--overwrite"])
    assert (folders["X"] / "summary.json").read_text() == "{}"


@pytest.mark.parametrize("value", ["0", "-2", "two"])
def test_workers_must_be_a_positive_whole_number(tmp_path, value):
    with pytest.raises(SystemExit) as exc:
        main(["structures", "canonicalise", str(tmp_path), str(tmp_path / "o")]
             + ["--policy", str(CANON_POLICY), "--workers", value])  # fmt: skip
    assert exc.value.code == 2


def test_canonical_output_does_not_depend_on_hash_seed(tmp_path):
    # Assembly expansion once iterated a set of operator ids, so the order
    # of copied bonds and helices changed with Python's string hash seed.
    raw = tmp_path / "raw"
    raw.mkdir()
    for entry in ("13dg", "1auy"):
        shutil.copy(FIXTURES_DIR / entry[1:3] / f"{entry}.cif", raw / f"{entry}.cif")
    policy = Path(__file__).parent / "golden" / "policies" / "ppi-v2.1-canonicalisation.yaml"
    outputs = []
    for seed in ("1", "2"):
        out = tmp_path / f"seed{seed}"
        subprocess.run(
            [sys.executable, "-m", "pandora", "structures", "canonicalise", str(raw), str(out)]
            + ["--policy", str(policy)],
            check=True,
            capture_output=True,
            env={**os.environ, "PYTHONHASHSEED": seed},
        )
        outputs.append({p.name: p.read_bytes() for p in sorted(out.rglob("*.cif"))})
    assert outputs[0] == outputs[1]


def test_convert_rejects_json_output(tmp_path, capsys):
    with pytest.raises(SystemExit) as exc:
        main(
            [
                "structures",
                "convert",
                str(FIXTURES_DIR / "04" / "104m.cif"),
                str(tmp_path / "o.json"),
            ]
        )
    assert exc.value.code == 2
    assert "only mmCIF output" in capsys.readouterr().err
    assert not (tmp_path / "o.json").exists()
