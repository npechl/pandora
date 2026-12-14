# gemmi-backed Structure (design note)

## Why

`Structure.atoms` is a list of validated pydantic `AtomSiteRecord`s, one
per atom. At scale this is the main cost in time and memory:

- **Time.** On the 100 dev fixtures, `curate` spends 6.4 of 7.3 s parsing,
  almost all of it in `parsing/mmcif.py:_atoms` (one validated pydantic
  object per atom). `canonicalise` takes 9.0 s. Of that, 2.1 s goes on
  assembly expansion (561k `model_copy` calls) and 2.3 s on writing
  mmCIF. gemmi alone reads, expands assemblies, removes altlocs and
  serialises the same 100 entries (727k atoms) in 1.3 s.
- **Memory.** About 3.8 KB per atom, roughly 3× gemmi
  (`2026-11-16-canonicalise-size-guard-design.md`). This is why 10ic ran out
  of memory and why `max_atoms` exists.
- **Duplicated code.** Pandora re-implements in Python what gemmi does in
  C++: assembly expansion, coordinate transforms, altloc removal, the
  contact grid in `annotations/entry.py`, and the `_atom_site` writer.
- **Every step pays again.** Every CLI step re-parses the mmCIF files the
  previous step wrote.

Per-atom pydantic validation buys nothing here: the values come straight
from gemmi, already typed.

## Goals / non-goals

- **Goal:** atoms live in a `gemmi.Structure`. Everything that makes
  Pandora Pandora stays pydantic and unchanged: policies, mappings,
  diagnostics, provenance, entry/entity/asym/assembly records, dataset
  records.
- **Goal:** the public contract holds. Functions take a `Structure` and
  return a new one, and inputs are never mutated. `structure.atoms` keeps
  working through a deprecation period.
- **Goal:** byte-for-byte the same scientific output on the dev fixtures:
  same chains, residues, atom counts, mappings and diagnostics, and
  coordinates within 1e-3 Å.
- **Non-goal:** columnar/numpy atoms, or Biotite (a new dependency).
- **Non-goal:** changing any policy field or its meaning.

## Approaches

- **A. Keep pydantic atoms, make them cheaper.** Build atoms with
  `model_construct` (no validation), and run entries in parallel. A small
  diff, perhaps 2–3× on parsing. Memory per atom stays the same, so the
  10ic-class problem stays. Assembly expansion and writing stay in Python.
- **B. A gemmi-backed Structure (picked).** gemmi holds the atoms, and
  pydantic holds the metadata around them. The heavy per-atom work (parse,
  transform, copy, write, neighbour search) moves to C++. Pandora's rules
  loop over residues or chains, 10–20× fewer items than atoms.
- **C. Columnar atoms** (numpy arrays per field, like Biotite's
  `AtomArray`). Fast and vectorised, but it rewrites the atom layer and
  reinvents an existing library.

Parallel workers (`--workers N` on the per-entry CLI steps) are
independent of this choice and worth doing under any of them.

## Design

### The model

```python
class Structure(BaseModel):
    model_config = ConfigDict(arbitrary_types_allowed=True)

    entry_id: str
    entry: EntryRecord
    entities: list[EntityRecord]
    asym_units: list[AsymRecord]
    assemblies: list[AssemblyRecord]
    connections: list[ConnRecord]          # small; stays pydantic
    secondary_structure: SSRecord          # small; stays pydantic
    raw: dict[str, list[dict[str, str | None]]]
    gemmi_structure: gemmi.Structure       # NEW: atoms, residues, chains

    @property
    def atoms(self) -> list[AtomSiteRecord]: ...   # view, built on demand
```

- **Source of truth.** The atoms live in `gemmi_structure` only: model 1,
  with chains and residues and their atoms. Each gemmi residue's
  `subchain` / `entity_id` / `label_seq` must agree with `asym_units` and
  `entities`. The validation step checks this.
- **What stays pydantic.** Entities, asym units, assemblies, connections,
  secondary structure and `raw` stay pydantic. They are small, Pandora
  edits them, and the mapping and provenance code already works on them.
  Moving `connections`/SS to gemmi can come later if profiling asks for it.
- **`atoms` becomes a read-only view, then is deprecated.** It returns
  `AtomSiteRecord`s built from gemmi (built with `model_construct`, so no
  validation). During the migration it keeps the remaining readers and
  the docs working. Once nothing inside Pandora uses it (end of slice 4),
  it raises a `DeprecationWarning`. It is removed in a later minor
  version.
- **Constructor.** `Structure(..., atoms=[...])` stays accepted for tests
  and users building small structures by hand, through a `model_validator`
  that builds the gemmi object from the records.

### Never mutate

- **Frozen once constructed.** A `gemmi.Structure` inside a `Structure`
  is never changed after construction. `model_copy` is shallow, so two
  `Structure`s may share one gemmi object, and that is safe only under
  this rule.
- **Clone before changing atoms.** A function that changes atoms does
  `st = structure.gemmi_structure.clone()`, edits `st`, and returns
  `structure.model_copy(update={"gemmi_structure": st, ...})`. Cloning is
  a C++ copy and cheap next to parsing.
- **Clone once per pipeline.** `canonicalise_structure` clones once at
  the start and passes the clone through its private steps. The private
  `_` helpers may mutate that clone in place, because the public
  function's contract is still pure.
- **A test pins it.** It runs every public function that returns a
  `Structure` and checks that its input's gemmi object is unchanged,
  using atom count and a coordinate checksum.

### Parsing and writing

- **Parse.** `mmcif_to_structure` reads the `cif.Document` once. It gets
  `gemmi.make_structure_from_block(block)` for atoms and the existing
  readers for the typed records and `raw`. `_atoms` goes away.
- **Write.** `structure_to_mmcif` writes the typed categories and `raw`
  as now, and `_atom_site` through gemmi (`update_mmcif_block` or
  `make_mmcif_document`, whichever keeps Pandora's columns; to check
  in slice 1). `_write_atom_site` and `_columns_from_fields` go away.

### Canonicalisation, rule by rule

| Rule | After |
|---|---|
| Assemblies | `make_assembly` per selected generator/operator. Pandora keeps choosing the assembly, naming copies `A-<op>`, recording `AssemblyChainCopy`, and expanding connections/SS (unchanged code). The hand-written transforms go. |
| Altlocs | `select_first`: `remove_alternative_conformations`. Best occupancy, user-defined and tie-breaks: a Python loop over residues that have altlocs. The compositional-disorder case gets a test. |
| Entities | `standardize`: renumber ids. `merge_equivalent_entities`: Pandora's own sequence-key merge, kept unless `deduplicate_entities` matches it on the fixtures. |
| Ligands | Classification unchanged (per asym unit). Dropping a chain removes its residues from the gemmi chain. |
| Chain IDs | Set `res.subchain` (and `chain.name` for auth) per residue. There is no subchain rename in gemmi. |
| Modified residues | Same logic over residues: rename `res.name`, MSE SE→SD. |
| Missing atoms / residues, incomplete chains, numbering, validation | Same logic over residues. |
| Raw categories, size guard | Unchanged. |

### Other readers of `atoms`

| Module | After |
|---|---|
| `datasets/curation.py` | Count atoms and drop chains on gemmi. |
| `datasets/records.py` | Walk gemmi residues. |
| `datasets/completeness.py` | Walk gemmi residues. |
| `annotations/entry.py` | Contacts use `gemmi.NeighborSearch` / `ContactSearch` instead of the hand-written grid. Output rows are unchanged. |
| `similarity/structure.py` | Walk gemmi residues. |
| `metadata/mmcif.py` | Walk gemmi residues. |
| `export/mmcif.py` | Writes through gemmi (above). |

### Removed or changed outputs (decided 2026-12-14)

- **No JSON export of a whole `Structure`.** `pandora structures convert`
  writes mmCIF only, and the `.json` branch in `cli/structures.py` goes.
  mmCIF is the one structure format. The `jq .atoms` examples in
  `docs/usage/canonicalisation.md` and `docs/usage/datasets.md` are
  rewritten to use the library or gemmi. `write_json` stays for records,
  summaries and manifests.
- **`ResidueRecord` carries coordinates and atom names, not atom
  records.** `atoms: list[AtomSiteRecord]` is replaced by
  `atom_names: list[str]` and `coords: list[tuple[float, float, float]]`
  (same order, same length). B-factors, occupancies and elements are no
  longer in residue records. Add them back as parallel lists if a user
  needs them.

## Migration (each slice ships green on its own)

0. **Golden outputs.** Before any change, write the current
   canonicalised mmCIF, mappings, diagnostics, curated outputs and
   contact rows for all 100 dev fixtures to a test fixture folder. Every
   slice must reproduce them (coordinates within 1e-3 Å). This is the
   safety net for the whole migration.
1. **Model, parser and writer.** Add `gemmi_structure`, turn `atoms` into
   the view, and move parsing and writing to gemmi. Measure time and peak
   memory against the baseline. This alone should remove most of
   `curate`'s 6.4 s parse.
2. **Assemblies** onto gemmi (the largest canonicalisation cost).
3. **The other canonicalisation rules**, one module per commit.
4. **Contacts** onto `NeighborSearch`, then the remaining readers.
5. **`--workers N`** on the per-entry CLI steps (independent; can go
   first if the full-PDB run needs it sooner).
6. **Deprecation and docs.** `atoms` raises a `DeprecationWarning`. Drop
   the `.json` branch of `structures convert` and change `ResidueRecord`
   (with its test and the `annotation.md` example). Update
   `api-surface.md`, `architecture.md`, the ERD, and the usage pages that
   show `structure.atoms` or `jq .atoms`. Version 0.9.0.

## Risks

- **Two places hold chain/entity IDs** (gemmi residues and
  `asym_units`/`entities`). Validation checks they agree, and the golden
  tests catch drift.
- **gemmi's assembly naming and bond handling** may not match Pandora's
  mapping needs. Calling `make_assembly` per operator keeps the
  source/operator pair. To confirm in slice 2.
- **gemmi's read/write may normalise things** Pandora currently keeps
  (column order, `.` vs `?`, auth/label fields). The slice-1 golden
  comparison shows it.
- **gemmi becomes part of the data model**, not just the parser. It is
  already a core dependency. Pin `gemmi>=0.7` and note it in the docs.

## Decisions (2026-12-14)

1. **Structure JSON export: dropped.** Nobody uses it, and mmCIF is the
   only structure format.
2. **`ResidueRecord`: coordinates and atom names** replace the
   `AtomSiteRecord` list.
3. **`Structure.atoms`: deprecated** once Pandora no longer uses it
   internally, then removed.
