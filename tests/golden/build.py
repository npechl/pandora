"""Write the golden summaries: `uv run python tests/golden/build.py`.

Run on the code whose behaviour the goldens should freeze.
"""

from __future__ import annotations

import gzip
import json
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from golden.run import CONFIGS, DATA, fixture_paths, run_entry  # noqa: E402


def main() -> None:
    """Write one gzipped JSON summary per config and fixture."""

    for config in CONFIGS:
        out_dir = DATA / config
        out_dir.mkdir(parents=True, exist_ok=True)
        for path in fixture_paths():
            with tempfile.TemporaryDirectory() as tmp:
                summary = run_entry(path, config, Path(tmp))
            text = json.dumps(summary, sort_keys=True, separators=(",", ":"))
            # mtime=0: the same summary always gives the same bytes.
            with gzip.GzipFile(out_dir / f"{path.stem}.json.gz", "wb", mtime=0) as fh:
                fh.write(text.encode())
        print(f"{config}: {len(fixture_paths())} summaries -> {out_dir}")


if __name__ == "__main__":
    main()
