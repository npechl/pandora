from __future__ import annotations

from pathlib import Path

from pydantic import BaseModel

from pandora.schemas.structure import Structure


def write_json(model: BaseModel, path: str | Path) -> Path:
    """Write any Pandora pydantic model to disk as pretty-printed JSON.

    Covers every stage that returns a single model — canonicalisation
    provenance/mappings, MetadataRecord, AnnotationLayer,
    ProvenanceBundle, etc. — except a whole `Structure`, whose atoms
    only mmCIF carries: write it with `structure_to_mmcif()`.

    Args:
        model: The pydantic model instance to write.
        path: Destination file path; parent directories are created
            if missing.

    Returns:
        The resolved `Path` the JSON was written to.

    Raises:
        TypeError: `model` is a `Structure`.
    """

    if isinstance(model, Structure):
        raise TypeError(
            "write_json does not write a whole Structure (its atoms would be "
            "lost); use structure_to_mmcif"
        )

    out_path = Path(path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(model.model_dump_json(indent=2), encoding="utf-8")
    return out_path
