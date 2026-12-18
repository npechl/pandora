"""Time Pandora's per-entry stages on a folder of mmCIF files.

Usage:
    uv run python datasets/scripts/bench_pipeline.py <mmcif_dir> \
        --policy <canonicalisation.yaml> [--curation <curation.yaml>] [--limit N]

Prints total seconds per stage (parse, canonicalise, write, curate,
contacts) and the process's peak resident memory.
"""

from __future__ import annotations

import argparse
import resource
import sys
import tempfile
import time
from collections import Counter
from pathlib import Path

from pandora.annotations import annotate_chain_interfaces
from pandora.canonicalisation import canonicalise_structure
from pandora.datasets import curate_structure
from pandora.export import structure_to_mmcif
from pandora.ingestion import load_policy
from pandora.metadata import collect_metadata
from pandora.parsing import mmcif_to_structure
from pandora.schemas.canonicalisation import canonicalisationPolicy
from pandora.schemas.dataset import DatasetCurationPolicy

_ERRORS = (ValueError, OSError, RuntimeError, KeyError, IndexError)


def _peak_rss_mb() -> float:
    """Peak resident memory of this process in MB (ru_maxrss is bytes on
    macOS, KB on Linux)."""

    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return peak / 1e6 if sys.platform == "darwin" else peak / 1e3


def main() -> None:
    """Run the stages over every file and print the timings."""

    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("mmcif_dir", type=Path)
    parser.add_argument("--policy", type=Path, required=True)
    parser.add_argument("--curation", type=Path)
    parser.add_argument("--limit", type=int)
    args = parser.parse_args()

    canon_policy = load_policy(args.policy, canonicalisationPolicy)
    curation = load_policy(args.curation, DatasetCurationPolicy) if args.curation else None
    paths = sorted(args.mmcif_dir.glob("**/*.cif"))[: args.limit]

    seconds: Counter[str] = Counter()
    failed = 0
    with tempfile.TemporaryDirectory() as tmp:
        for path in paths:
            try:
                t0 = time.perf_counter()
                structure, _, _ = mmcif_to_structure(str(path))
                t1 = time.perf_counter()
                seconds["parse"] += t1 - t0
                if structure is None:
                    failed += 1
                    continue
                canon, _, _ = canonicalise_structure(structure, canon_policy)
                t2 = time.perf_counter()
                seconds["canonicalise"] += t2 - t1
                structure_to_mmcif(canon, Path(tmp) / "out.cif")
                t3 = time.perf_counter()
                seconds["write"] += t3 - t2
                if curation is None:
                    continue
                curated, _, _ = curate_structure(canon, collect_metadata(canon), curation)
                t4 = time.perf_counter()
                seconds["curate"] += t4 - t3
                if curated is not None:
                    annotate_chain_interfaces(curated)
                    seconds["contacts"] += time.perf_counter() - t4
            except _ERRORS:
                failed += 1

    print(f"entries {len(paths)} (failed {failed})")
    for stage in ("parse", "canonicalise", "write", "curate", "contacts"):
        if stage in seconds:
            print(f"{stage:<13}{seconds[stage]:8.2f} s")
    print(f"peak_rss_mb  {_peak_rss_mb():8.0f}")


if __name__ == "__main__":
    main()
