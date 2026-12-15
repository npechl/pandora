# Changelog

Notable changes to Pandora. The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/). Releases before 0.9.0 are not listed here.

## [0.9.0] - 2026-12-15

Atoms now live in gemmi. `Structure.gemmi_structure` (a one-model `gemmi.Structure`) replaces the list of pydantic `AtomSiteRecord`s, and the work done per atom runs in gemmi's C++. On the first 100 dev entries, a full parse, canonicalise, write, curate and contacts run takes 4.4 s instead of 8.0 s, and peak memory drops from 850 MB to 583 MB.

### Changed

- **Breaking:** `ResidueRecord` no longer carries per-atom B-factor, occupancy or element. It has `atom_names` and `coords` (aligned lists) instead.
- **Breaking:** `filter_ligands(structure, rules, diagnostics)` takes and returns a `Structure`. It used to take an atom list.
- **Breaking:** the `CIF_PARSE_ERROR` diagnostic code is merged into `PARSE_ERROR`.
- **Breaking:** mmCIF output follows gemmi's writer:
  - `_atom_site.id` is renumbered 1..n in file order;
  - element symbols are upper case (`FE`);
  - a `pdbx_formal_charge` column is added;
  - coordinates are written to 3 decimals.

  The structure content is unchanged.
- `_atom_site_anisotrop` in written files comes only from the input file's raw categories, as before.
- Contacts and interfaces use `gemmi.ContactSearch`. The cutoff is still inclusive, symmetry images are still ignored, and contacts are still counted across alternate conformations.

### Added

- `Structure.gemmi_structure`. `Structure(atoms=[...])` is still accepted and converted.
- `--workers N` for `pandora structures canonicalise` and `pandora structures curate`.
- Canonicalisation validation reports a `RECORD_MISMATCH` error when residues sit in a subchain with no asym unit, or carry a different entity than their asym unit.

### Deprecated

- `Structure.atoms` emits a `DeprecationWarning` and will be removed. Use `Structure.gemmi_structure`.

### Removed

- **Breaking:** whole-`Structure` JSON. `pandora structures convert` with a `.json` output exits with code 2, and `write_json` raises `TypeError` when given a `Structure`. Write mmCIF instead.
- **Breaking:** `pandora.annotations.entry.atoms_by_asym_id`.

### Fixed

- The order of expanded bonds and helices in canonical files no longer depends on `PYTHONHASHSEED`.
- Contact search no longer allocates gigabytes when chains are far apart.

### Known issues

- `Structure.model_dump()` leaves out the atoms (`gemmi_structure` is excluded from dumps).
- Two `Structure` objects compare equal only if they share the same gemmi object.
- `Structure(atoms=..., gemmi_structure=...)` ignores `gemmi_structure`.
- The gemmi structure inside a canonical `Structure` keeps the input's assemblies, connections, helices and unit cell; the written mmCIF takes these from the pydantic records.

[0.9.0]: https://github.com/npechl/pandora/pull/146
