"""Golden tests: the pipeline's output on every dev fixture must match the
summaries frozen by `tests/golden/build.py` (coordinates within 1e-3 Å)."""

from __future__ import annotations

import gzip
import json
from pathlib import Path

import pytest
from golden.run import CONFIGS, DATA, FIXTURES, assert_close, run_entry

_CASES = [
    (config, path.name.removesuffix(".json.gz"))
    for config in CONFIGS
    for path in sorted((DATA / config).glob("*.json.gz"))
]


def _load(config: str, entry: str) -> object:
    """The frozen summary of entry under config."""

    with gzip.open(DATA / config / f"{entry}.json.gz", "rt") as fh:
        return json.load(fh)


def _fixture_path(entry: str) -> Path:
    """The dev fixture for entry (PDB mirror layout)."""

    return FIXTURES / entry[1:3] / f"{entry}.cif"


def test_golden_cases_cover_every_fixture():
    fixtures = {p.stem for p in FIXTURES.glob("*/*.cif")}
    for config in CONFIGS:
        assert {entry for c, entry in _CASES if c == config} == fixtures


@pytest.mark.parametrize(("config", "entry"), _CASES)
def test_golden(config: str, entry: str, tmp_path: Path):
    expected = _load(config, entry)
    actual = json.loads(json.dumps(run_entry(_fixture_path(entry), config, tmp_path)))
    assert_close(actual, expected)
