# gemmi-backed Structure Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Move `Structure`'s atoms from a list of pydantic `AtomSiteRecord`s
into a `gemmi.Structure`. The scientific output must stay the same on the
100 dev fixtures, while canonicalise, curate and contacts get much faster
and use less memory.

**Architecture:** `Structure` gains a `gemmi_structure` field that holds
model 1's chains, residues and atoms. Everything else stays pydantic.
`structure.atoms` becomes a read-only view built from gemmi, and is
deprecated at the end. Canonicalisation clones the gemmi object once and
runs its private steps on the clone, looping over residues instead of
atoms. A golden harness, built before any change, guards every task.

**Tech Stack:** Python 3.11+, pydantic v2, gemmi ≥ 0.7 (already a core
dependency), pytest, Ruff, uv.

**Spec:** `.superpowers/specs/2026-12-14-gemmi-backed-structure-design.md`

## Global Constraints

- **Dependencies.** No new dependencies. Change `gemmi>=0.6.4` to
  `gemmi>=0.7` in `pyproject.toml`.
- **Code style.** Every new module starts with
  `from __future__ import annotations`. Public functions get type hints
  and Google-style docstrings, and are listed in their package's
  `__all__`.
- **No mutation.** Public functions never mutate their input. A
  `gemmi.Structure` inside a `Structure` is never changed after the
  `Structure` is built. A function that changes atoms works on
  `structure.gemmi_structure.clone()`.
- **Golden equality.** Every task ends with `uv run pytest` green,
  including `tests/test_golden.py`. Coordinates must match within 1e-3 Å,
  and everything else must be exactly equal.
- **Assembly copy names.** Copies are still named `{source_chain}-{oper_id}`,
  with `-` repeated on a clash. Never `_`.
- **`ResidueRecord`.** Its fields become `atom_names: list[str]` and
  `coords: list[tuple[float, float, float]]`, in the same order and of the
  same length.
- **No structure JSON.** `pandora structures convert` writes mmCIF only.
- **Release.** Version 0.9.0.
- **Gates before each commit.** `uv run pytest`,
  `uv run ruff format --check .` and `uv run ruff check .` all pass.

## gemmi conventions (the contract every task relies on)

A `Structure.gemmi_structure` holds exactly one model. Each
`AtomSiteRecord` field maps onto gemmi as follows:

| AtomSiteRecord field | gemmi |
|---|---|
| `group_PDB` | `residue.het_flag` (`"A"` → `"ATOM"`, `"H"` → `"HETATM"`) |
| `id` | `atom.serial` |
| `type_symbol` | `atom.element.name` |
| `label_atom_id`, `auth_atom_id` | `atom.name` |
| `label_alt_id` | `atom.altloc` (`"\x00"` → `None`) |
| `label_comp_id`, `auth_comp_id` | `residue.name` |
| `label_asym_id` | `residue.subchain` |
| `label_entity_id` | `residue.entity_id` |
| `label_seq_id` | `residue.label_seq` (`None` when unset) |
| `pdbx_PDB_ins_code` | `residue.seqid.icode` (`" "` → `None`) |
| `auth_seq_id` | `str(residue.seqid.num)` |
| `auth_asym_id` | `chain.name` |
| `Cartn_x/y/z`, `occupancy`, `B_iso_or_equiv` | `atom.pos.x/y/z`, `atom.occ`, `atom.b_iso` |
| `pdbx_PDB_model_num` | `model.num` |

## Review Focus

1. **Symmetry mates in contacts.** gemmi's `NeighborSearch` with the
   crystal's unit cell also returns atoms from symmetry images. Contacts
   must only ever see the coordinates as written, so build the search
   with `gemmi.UnitCell()`. Test:
   `test_chain_interfaces_ignore_symmetry_images` (Task 9).
2. **Atom pairs at exactly the cutoff distance.** The current code counts
   `dist² <= cutoff²` as a contact. Test:
   `test_contact_at_exact_cutoff_is_kept` (Task 9).
3. **`model_copy(update={"atoms": ...})`.** With `atoms` now a property,
   this would set nothing and fail silently. `Structure.model_copy` must
   raise `ValueError` instead. Test:
   `test_model_copy_rejects_atoms_update` (Task 2).
4. **A shared gemmi object leaking a mutation into the input.** Test:
   `test_public_functions_leave_input_gemmi_unchanged` (Task 7), covering
   `canonicalise_structure`, `filter_ligands` and `curate_structure`.
5. **`--workers N` must give the same output as one worker:** same files,
   same table rows in the same order, and the same duplicate-entry
   failures. Test: `test_workers_match_sequential` (Task 1).

---

### Task 0: Golden outputs and benchmark baseline

Freeze today's behaviour before anything changes. Run this task on the
current `main`, without changing any code under `pandora/`.

**Files:**
- Create: `tests/golden/run.py`, `tests/golden/build.py`,
  `tests/golden/policies/ppi-v2.1-canonicalisation.yaml` (copy of
  `../tank/datasets/ppi/pandora_v2.1/dataset/policies/canonicalisation.yaml`),
  `tests/golden/data/<config>/<entry>.json.gz`, `tests/test_golden.py`,
  `datasets/scripts/bench_pipeline.py`

**Interfaces:**
- Produces:
  - `CONFIGS: dict[str, tuple[Path, Path | None]]`, mapping each config
    name to (canonicalisation policy, curation policy or None):
    - `"default"` → (`datasets/canonicalisation.yaml`, `None`)
    - `"v21"` → (`tests/golden/policies/ppi-v2.1-canonicalisation.yaml`,
      `datasets/policies/ppi-v2.1-quality.yaml`)
  - `summarise_mmcif(path: Path) -> dict`. Reads the file with plain gemmi
    (never Pandora), so the summary doesn't depend on `Structure`.
  - `run_entry(path: Path, config: str, tmp: Path) -> dict`
  - `assert_close(actual: object, expected: object, tol: float = 1e-3) -> None`
  - All of these are importable as `golden.run` from `tests/`.

- [ ] **Step 1: Write `summarise_mmcif`**

  It returns `{"n_atoms": int, "n_conn": int, "categories": sorted
  category names, "chains": {label_asym_id: {...}}}`. Each chain entry
  holds:
  - `auth`: auth chain name
  - `entity`: entity id
  - `residues`: one `"<label_seq>:<auth_seq><icode>:<comp>:<n_atoms>"`
    string per residue, in file order
  - `centroid`: the mean x, y, z, rounded to 3 dp
  - `b_sum`: the sum of B-factors, rounded to 2 dp

- [ ] **Step 2: Write `run_entry`**

  It runs `mmcif_to_structure` → `canonicalise_structure` →
  `structure_to_mmcif` (into `tmp`) → `summarise_mmcif`, and records
  `mappings.model_dump(mode="json")` and `provenance.transforms`. For
  `"v21"` it then runs:
  - `collect_metadata`, then `curate_structure`
  - `structure_to_mmcif` → `summarise_mmcif` on the curated structure
  - the exclusions (`model_dump`)
  - `dataset_chain_records(...)` (`model_dump`)
  - `annotate_chain_interfaces(curated)` rows (`model_dump`)
  - `extract_residue_records(curated)` as
    `[(chain_id, seq_id, comp_id, [a.label_atom_id for a in r.atoms])]`

  Any exception from `ENTRY_ERRORS` becomes `{"error": type(exc).__name__}`.

- [ ] **Step 3: Write `build.py`**

  It loops over `CONFIGS` × every `datasets/dev/mmcif/*/*.cif`, and
  writes gzipped, `sort_keys` JSON to
  `tests/golden/data/<config>/<entry>.json.gz`. Run it with
  `uv run python tests/golden/build.py`. The output must total under
  20 MB: run `du -sh tests/golden/data` to check. If it's over, drop
  `atom_names` from the residue records.

- [ ] **Step 4: Write `tests/test_golden.py`**

  ```python
  @pytest.mark.parametrize("config,entry", _CASES)  # every golden file
  def test_golden(config, entry, tmp_path):
      expected = _load(config, entry)
      actual = run_entry(_fixture_path(entry), config, tmp_path)
      assert_close(actual, expected)
  ```

  `assert_close` recurses through dicts and lists, compares floats within
  `tol` and everything else with `==`, and reports the path of the first
  difference.

- [ ] **Step 5: Run the golden tests**

  Run: `uv run pytest tests/test_golden.py -q`
  Expected: 200 passed.

- [ ] **Step 6: Write `bench_pipeline.py`**

  Usage: `uv run python datasets/scripts/bench_pipeline.py <mmcif_dir>
  --policy <canon.yaml> [--curation <cur.yaml>] [--limit N]`

  It prints one line per stage (`parse`, `canonicalise`, `write`,
  `curate`, `contacts`) with total seconds, then `peak_rss_mb` from
  `resource.getrusage`.

- [ ] **Step 7: Record the baseline**

  Run:
  `uv run python datasets/scripts/bench_pipeline.py datasets/dev/mmcif --policy tests/golden/policies/ppi-v2.1-canonicalisation.yaml --curation datasets/policies/ppi-v2.1-quality.yaml`

  Paste the output into the commit message.

- [ ] **Step 8: Commit**

  ```bash
  git add tests/golden tests/test_golden.py datasets/scripts/bench_pipeline.py
  git commit -m "test: golden outputs and benchmark baseline for the gemmi migration"
  ```

---

### Task 1: `--workers N` for `structures canonicalise` and `structures curate`

This task doesn't depend on the model change, and gives the full-PDB run
roughly 10× on 16 cores straight away.

**Files:**
- Modify: `pandora/cli/structures.py` (`_cmd_canonicalise`, `_cmd_curate`,
  their `register()` arguments), `pandora/cli/README.md`,
  `docs/usage/` CLI page for `structures`
- Test: `tests/test_cli.py`

**Interfaces:**
- Produces:
  - A `--workers N` option (int, default 1) on both commands.
  - Module-level, picklable worker functions:
    - `_canonicalise_path(path: Path, policy: canonicalisationPolicy) -> _CanonOutcome`
    - `_curate_path(path: Path, policy: DatasetCurationPolicy) -> _CurateOutcome`
  - Each outcome is a small dataclass. It holds the parsed or produced
    `Structure` objects plus everything the main loop needs, or
    `skip_reason` / `error=(type_name, message)` instead.

- [ ] **Step 1: Write the failing test `test_workers_match_sequential`**

  Copy 6 fixtures plus a renamed duplicate of one into a tmp folder. Run
  canonicalise, then curate, once with `--workers 1` and once with
  `--workers 3`. Assert that:
  - the sets of written file paths are equal, and the bytes of each file
    are equal;
  - the `entries`/`chains`/`exclusions` tables are equal row for row,
    in order;
  - `failures.jsonl` has the same lines;
  - `summary.json` counts are equal.

- [ ] **Step 2: Run the test to verify it fails**

  Run: `uv run pytest tests/test_cli.py::test_workers_match_sequential -v`
  Expected: FAIL (unrecognized argument `--workers`).

- [ ] **Step 3: Implement the workers**

  - The worker parses, checks the size guard (canonicalise) and runs the
    transform. It does no file writes.
  - The main process iterates `ProcessPoolExecutor(max_workers=N).map(worker, paths, chunksize=8)`.
    `map` keeps input order. With `N == 1`, use a plain `map` and no pool.
  - The main process does the duplicate check (`seen`) and everything
    that writes, exactly as today, so the output order is independent of
    `N`.

- [ ] **Step 4: Run the test to verify it passes**

  Run: `uv run pytest tests/test_cli.py::test_workers_match_sequential tests/test_golden.py -q`
  Expected: PASS.

- [ ] **Step 5: Document `--workers`, run the gates, and commit**

  Document the option in `pandora/cli/README.md` and the docs CLI page.
  Run `uv run zensical build --clean`, then commit:

  ```bash
  git commit -am "feat(cli): --workers for structures canonicalise and curate"
  ```

---

### Task 2: The `gemmi_structure` field, the `atoms` view and the conversion functions

**Files:**
- Create: `pandora/schemas/_gemmi_atoms.py`
- Modify: `pandora/schemas/structure.py` (`Structure`), `pyproject.toml`
  (gemmi pin)
- Test: `tests/test_structure_model.py` (new)

**Interfaces:**
- Produces:
  - `gemmi_from_atoms(atoms: list[AtomSiteRecord], name: str) -> gemmi.Structure`.
    Builds one model. Chains are grouped by consecutive `auth_asym_id`, and
    residues by consecutive `(label_asym_id, auth_seq_id, ins_code,
    label_comp_id, label_seq_id)`. Fields follow the conventions table.
  - `atoms_from_gemmi(st: gemmi.Structure) -> list[AtomSiteRecord]`.
    Built with `AtomSiteRecord.model_construct`, in file order.
  - `Structure.gemmi_structure: gemmi.Structure`, declared with
    `Field(default_factory=gemmi.Structure, exclude=True, repr=False)`
    and `model_config = ConfigDict(arbitrary_types_allowed=True)`.
  - `Structure.atoms`, a property returning
    `atoms_from_gemmi(self.gemmi_structure)`.
  - `Structure(..., atoms=[...])`, still accepted. A
    `model_validator(mode="before")` pops `atoms` and sets
    `gemmi_structure=gemmi_from_atoms(atoms, entry_id)`.
  - `Structure.model_copy(*, update=None, deep=False)` raises `ValueError`
    when `"atoms"` is in `update`. The message names `gemmi_from_atoms`.

  `_gemmi_atoms.py` is a data conversion that the schema needs. It's a
  deliberate exception to "schemas hold no behaviour", and it is removed
  along with the `atoms` view.

- [ ] **Step 1: Write the failing tests**

  - `test_atoms_round_trip_through_gemmi`: for 5 fixtures (pick ones with
    altlocs, insertion codes, ligands and waters, a nucleic acid, and
    MSE), parse them with today's parser. Assert that
    `atoms_from_gemmi(gemmi_from_atoms(s.atoms, s.entry_id)) == s.atoms`.
  - `test_structure_accepts_atoms_kwarg`: `Structure(entry_id="X",
    entry=EntryRecord(id="X"), atoms=two_atoms).atoms == two_atoms`.
  - `test_model_copy_rejects_atoms_update`:
    `pytest.raises(ValueError, match="gemmi_from_atoms")`.
  - `test_structure_pickles`: `pickle.loads(pickle.dumps(s)).atoms == s.atoms`.

- [ ] **Step 2: Run the tests to verify they fail**

  Run: `uv run pytest tests/test_structure_model.py -v`
  Expected: FAIL (`ImportError` for `pandora.schemas._gemmi_atoms`).

- [ ] **Step 3: Implement the conversion functions and the `Structure` changes**

  Make the code and test changes listed in Interfaces. Also replace every
  `model_copy(update={"atoms": X})` with
  `model_copy(update={"gemmi_structure": gemmi_from_atoms(X, s.entry_id)})`:
  - `pandora/canonicalisation/canonicalise.py:236`
  - `pandora/datasets/curation.py:257` and `:361`
  - `pandora/export/mmcif.py:150`
  - `tests/test_annotations.py:687`
  - `tests/test_export.py:221`
  - `tests/test_canonicalisation.py:131` and `:1092`

- [ ] **Step 4: Run the full suite**

  Run: `uv run pytest -q`
  Expected: all pass, golden included.

- [ ] **Step 5: Commit**

  ```bash
  git commit -am "feat(schemas): gemmi-backed Structure with an atoms view"
  ```

---

### Task 3: The parser builds `gemmi_structure` directly

**Files:**
- Modify: `pandora/parsing/mmcif.py` (`_load`, `mmcif_to_structure`;
  delete `_atoms`)
- Test: `tests/test_parsing.py`

**Interfaces:**
- Consumes: `Structure.gemmi_structure` (Task 2).
- Produces: `mmcif_to_structure` keeps its signature and return type.

- [ ] **Step 1: Write the failing test `test_parser_reads_file_once`**

  Monkeypatch `gemmi.read_structure` to raise, then assert that parsing a
  fixture still succeeds.

- [ ] **Step 2: Run the test to verify it fails**

  Run: `uv run pytest tests/test_parsing.py::test_parser_reads_file_once -v`
  Expected: FAIL.

- [ ] **Step 3: Implement the parser changes**

  - `_load` reads the document once with `gemmi.cif.read` and builds the
    structure with `gemmi.make_structure_from_block(block)`.
  - `mmcif_to_structure` deletes every model except the selected one.
  - It sets `residue.het_flag` from `entity_type == Polymer` (`"A"`,
    otherwise `"H"`) and gives `atom.serial` a running counter where it is
    ≤ 0. Both are the current `_atoms` behaviour.
  - It builds `asym_auth_map` from residues.
  - It passes `gemmi_structure=st` to `Structure`.

- [ ] **Step 4: Add `test_multi_model_keeps_selected_model_only`**

  On a multi-model fixture with `model_num=2`, assert that
  `len(structure.gemmi_structure) == 1` and every atom has
  `pdbx_PDB_model_num == 2`.

- [ ] **Step 5: Run the suite and the benchmark**

  Run: `uv run pytest -q`, then the Task 0 benchmark.
  Expected: all pass, and `parse` well below the baseline.

- [ ] **Step 6: Commit**

  Put the benchmark lines in the message:

  ```bash
  git commit -am "perf(parsing): build gemmi_structure directly, drop per-atom records"
  ```

---

### Task 4: The writer reads gemmi

**Files:**
- Modify: `pandora/export/mmcif.py` (`structure_to_mmcif`,
  `export_chain_mmcif`, `_write_atom_site`; delete `_columns_from_fields`
  if nothing else uses it)
- Test: `tests/test_export.py`

**Interfaces:**
- Produces: `_atom_site_columns(st: gemmi.Structure) -> dict[str, list]`.
  It builds the same columns, in the same `_ATOM_SITE_FIELDS` order and
  with the same value formatting, as today's `_columns_from_fields`.

- [ ] **Step 1: Write the failing test `test_atom_site_columns_match_records`**

  For 3 fixtures, assert that
  `_atom_site_columns(s.gemmi_structure) == _columns_from_fields(s.atoms, _ATOM_SITE_FIELDS)`.
  Keep `_columns_from_fields` until this test has passed once. Then
  rewrite the test to compare against a stored list for one small
  fixture.

- [ ] **Step 2: Run the test to verify it fails**

  Run: `uv run pytest tests/test_export.py::test_atom_site_columns_match_records -v`
  Expected: FAIL (`ImportError` for `_atom_site_columns`).

- [ ] **Step 3: Implement the gemmi writer**

  - `structure_to_mmcif` checks emptiness with
    `structure.gemmi_structure[0].count_atom_sites() == 0`.
  - `export_chain_mmcif` clones the gemmi structure and removes the
    residues of other subchains instead of filtering `atoms`.

- [ ] **Step 4: Run the suite and the benchmark**

  Run: `uv run pytest -q`, then the benchmark.
  Expected: all pass, and `write` below the baseline.

- [ ] **Step 5: Commit**

  ```bash
  git commit -am "perf(export): write _atom_site from gemmi"
  ```

---

### Task 5: Shared gemmi helpers and assemblies on gemmi

**Files:**
- Create: `pandora/_gemmi.py`
- Modify: `pandora/canonicalisation/assemblies.py`
  (`_expand_biological_assembly`, `_normalize_assemblies`; delete
  `_apply_transform`), `pandora/canonicalisation/canonicalise.py`
- Test: `tests/test_gemmi_helpers.py` (new), `tests/test_assembly.py`,
  `tests/test_canonicalisation.py`

**Interfaces:**
- Produces, in `pandora/_gemmi.py` (internal; every helper mutates `st`):
  - `iter_residues(st: gemmi.Structure) -> Iterator[tuple[gemmi.Chain, gemmi.Residue]]`
  - `remove_residues(st: gemmi.Structure, drop: Callable[[gemmi.Chain, gemmi.Residue], bool]) -> int`
    removes matching residues, then empty chains, and returns how many
    residues it removed.
  - `remove_subchains(st: gemmi.Structure, subchains: set[str]) -> int`
  - `atom_count(st: gemmi.Structure) -> int`
- Produces in `assemblies.py`:
  `_normalize_assemblies(assemblies, st: gemmi.Structure, asym_units, connections, secondary_structure, assembly_rules, id_strategy, record, diagnostics, entry_id) -> tuple[list[AssemblyRecord], list[AsymRecord], list[ConnRecord], SSRecord, AssemblyMapping]`.
  It is the same as today's signature, with `atoms` replaced by `st`
  (mutated) and the atoms dropped from the return tuple.
- **Transition rule for `canonicalise_structure` (Tasks 5–7).**
  `canonicalise_structure` does `st = structure.gemmi_structure.clone()`
  once, at the start. Until Task 7 finishes, a step that has not been
  migrated yet still takes an atom list. Convert at its boundary with
  `atoms_from_gemmi(st)` / `gemmi_from_atoms(...)`. Task 7 removes the
  last boundary conversion.

- [ ] **Step 1: Write the failing helper tests**

  - `test_remove_residues_drops_empty_chains`
  - `test_remove_subchains_counts_residues`
  - `test_iter_residues_in_file_order`

  Each builds a structure from 3–4 hand-written `AtomSiteRecord`s with
  `gemmi_from_atoms`.

- [ ] **Step 2: Run the tests to verify they fail**

  Run: `uv run pytest tests/test_gemmi_helpers.py -v`
  Expected: FAIL (`ImportError`).

- [ ] **Step 3: Implement the helpers**

  Delete residues in reverse index order with `del chain[i]`, and empty
  chains with `del model[i]`.

- [ ] **Step 4: Move assembly expansion to gemmi**

  For each generator and non-identity operator:
  - clone the source chain's residues for that subchain into a new
    `gemmi.Chain(new_id)`;
  - put the new chain in a temporary `gemmi.Model`, and call
    `model.transform_pos_and_adp(gemmi.Transform(gemmi.Mat33(matrix), gemmi.Vec3(*vector)))`;
  - set every residue's `subchain` to `new_id`;
  - add the chain to `st[0]`.

  Keep the identity-operator chains, remove the others with
  `remove_subchains`, and keep the current connection/SS expansion code
  and `AssemblyChainCopy` recording unchanged. In existing tests that
  call `_normalize_assemblies` directly, keep the inputs and assertions,
  wrap the atom inputs in `gemmi_from_atoms(...)`, and read results with
  `atoms_from_gemmi(st)`.

- [ ] **Step 5: Run the suite and the benchmark**

  Run: `uv run pytest -q`, then the benchmark.
  Expected: all pass, and `canonicalise` below the Task 4 figure.

- [ ] **Step 6: Commit**

  ```bash
  git commit -am "perf(canonicalisation): expand assemblies with gemmi"
  ```

---

### Task 6: Renaming steps on gemmi (chain IDs, modified residues, residue numbering, entities)

**Files:**
- Modify: `pandora/canonicalisation/chain_ids.py` (`_apply_chain_map`),
  `pandora/canonicalisation/modified_residues.py` (`_map_modified_residues`),
  `pandora/canonicalisation/residues.py` (`_normalize_residue_numbering`,
  `_apply_numbering`, `_sequential_numbering`),
  `pandora/canonicalisation/entities.py` (`_normalize_entities`,
  `_propagate_entity_ids`), `pandora/canonicalisation/canonicalise.py`
- Test: `tests/test_canonicalisation.py`

**Interfaces:**
- Consumes: `iter_residues` (Task 5).
- Produces. Each signature replaces `atoms` with `st: gemmi.Structure`
  (mutated in place) and drops the atoms from the return value:
  - `_apply_chain_map(st, asym_units, structure, chain_map) -> tuple[list[AsymRecord], Structure]`
    sets `residue.subchain` only. `chain.name` (auth) is unchanged, as
    today.
  - `_map_modified_residues(st, mod_rows, rules, diagnostics, entry_id) -> ModifiedResidueMapping`
    sets `residue.name`, sets `residue.het_flag = "A"`, and renames MSE's
    `SE` atom to `SD` with element `S`.
  - `_normalize_residue_numbering(st, chain_map, strategy, preserve_insertion_codes, record) -> ResidueNumberMapping`
    sets `residue.label_seq` and clears `residue.seqid.icode` (set to `" "`)
    where today's code sets `pdbx_PDB_ins_code=None`.
  - `_normalize_entities(entities, asym_units, st, rules, record) -> tuple[list[EntityRecord], list[AsymRecord], EntityMapping, dict[str, str]]`
    sets `residue.entity_id`.

- [ ] **Step 1: Update the tests to the new signatures**

  In every existing test that calls these helpers, keep the inputs and
  assertions. Wrap the atom inputs with `gemmi_from_atoms`, then assert
  on `atoms_from_gemmi(st)`.

- [ ] **Step 2: Run the tests to verify they fail**

  Run: `uv run pytest tests/test_canonicalisation.py -q`
  Expected: FAIL (signature mismatch).

- [ ] **Step 3: Implement each helper as a residue loop**

  Use `iter_residues`. The decision logic doesn't change, only what it
  writes to.

- [ ] **Step 4: Run the suite**

  Run: `uv run pytest -q`
  Expected: all pass.

- [ ] **Step 5: Commit**

  ```bash
  git commit -am "perf(canonicalisation): renaming steps on gemmi residues"
  ```

---

### Task 7: Filtering steps on gemmi and the end of atom lists in canonicalisation

**Files:**
- Modify: `pandora/canonicalisation/missing_data.py` (all four
  `_handle_*`/`_drop_emptied_records`), `altlocs.py` (`_resolve_altlocs`),
  `ligands.py` (`filter_ligands`), `validation.py` (`_validate`,
  `_check_residue_collisions`), `raw_categories.py` (`_residue_keys`,
  `_drop_stale_raw_categories`), `canonicalise.py`;
  `docs/usage/canonicalisation.md` (the `filter_ligands` example)
- Test: `tests/test_canonicalisation.py`, `tests/test_structure_model.py`

**Interfaces:**
- Consumes: `iter_residues`, `remove_residues`, `remove_subchains`,
  `atom_count` (Task 5).
- Produces:
  - The private helpers take `st: gemmi.Structure` instead of `atoms`,
    mutate it, and drop the atoms from their returns:
    - `_handle_missing_atoms(st, rules, diagnostics, entry_id, entities) -> None`
    - `_handle_missing_residues(st, rules, diagnostics, entry_id) -> None`
    - `_handle_incomplete_chains(st, asym_units, rules) -> list[AsymRecord]`
    - `_drop_emptied_records(st, asym_units, entities, diagnostics, entry_id) -> tuple[list[AsymRecord], list[EntityRecord]]`
    - `_resolve_altlocs(st, rules) -> AltlocSelectionMapping`
    - `_validate(st, asym_units, rules, diagnostics, entry_id) -> str`
    - `_drop_stale_raw_categories(raw, original: gemmi.Structure, current: gemmi.Structure)`
      keeps its return type.
  - **Public API change:**
    `filter_ligands(structure: Structure, rules: LigandRules, diagnostics: DiagnosticBundle) -> Structure`.
    It returns a new `Structure` built on a clone, with the atoms and
    `asym_units` filtered. `canonicalise_structure` calls a private
    `_filter_ligands(st, asym_units, entities, rules, diagnostics, entry_id) -> list[AsymRecord]`,
    and the public function wraps it.
  - `canonicalise_structure` no longer calls `atoms_from_gemmi` or
    `gemmi_from_atoms`.

- [ ] **Step 1: Update the tests and add three new ones**

  Update the existing tests to the new signatures the same way as in
  Task 6. Add:
  - `test_altloc_compositional_disorder_one_residue_kept`: two residues
    at one site with different `comp_id` and altlocs A/B. With
    `select_best_occupancy`, exactly one is kept and there's no
    `RESIDUE_NUMBER_COLLISION`.
  - `test_public_functions_leave_input_gemmi_unchanged`: for
    `canonicalise_structure` (v2.1 policy), `filter_ligands` and
    `curate_structure`, record the input's
    `(atom_count, sum of x+y+z over atoms, sorted subchains)` before the
    call and assert it's equal afterwards.
  - `test_canonicalise_has_no_atom_list_boundary`: monkeypatch
    `Structure.atoms` with a property that raises `AssertionError`, then
    canonicalise one fixture with each golden policy. Also assert that
    `canonicalise.py`'s source contains neither `atoms_from_gemmi` nor
    `gemmi_from_atoms`.

- [ ] **Step 2: Run the tests to verify they fail**

  Run: `uv run pytest tests/test_canonicalisation.py tests/test_structure_model.py -q`
  Expected: FAIL.

- [ ] **Step 3: Implement**

  - Filters decide per residue or subchain, then call `remove_residues` /
    `remove_subchains`.
  - Altlocs group residues by site `(subchain, seqid.num, label_seq)`.
    Keep the selected altloc's atoms and set their `altloc` to `"\x00"`.
    Remove the other atoms with `residue.remove_atom(name, altloc, el)`,
    and remove residues left empty.

- [ ] **Step 4: Update the docs example and check the build**

  Update the `filter_ligands` example in `docs/usage/canonicalisation.md`,
  then run `uv run zensical build --clean`.

- [ ] **Step 5: Run the suite and the benchmark**

  Run: `uv run pytest -q`, then the benchmark.
  Expected: all pass.

- [ ] **Step 6: Commit**

  ```bash
  git commit -am "perf(canonicalisation): filtering steps on gemmi; no atom lists left"
  ```

---

### Task 8: Readers (curation, records, completeness, metadata, similarity) and `ResidueRecord`

**Files:**
- Modify:
  - `pandora/datasets/curation.py` (`_check_composition`, `_drop_chains`,
    `_drop_stale_references`, `_apply_content_rules`,
    `curate_structure`'s empty check)
  - `pandora/datasets/records.py` (`extract_chain_records`,
    `extract_residue_records`)
  - `pandora/datasets/completeness.py` (`_present_positions`)
  - `pandora/metadata/mmcif.py` (`_ligands_from_atoms`)
  - `pandora/similarity/structure.py` (`residue_positions`)
  - `pandora/annotations/layers.py:174`
  - `pandora/schemas/dataset.py` (`ResidueRecord`)
  - `tests/golden/run.py` (residue summary reads `r.atom_names`)
  - `docs/usage/annotation.md` (`exclude={"atoms"}` becomes
    `exclude={"atom_names", "coords"}`)
  - `docs/api-surface.md:417`
- Test: `tests/test_curation.py`, `tests/test_completeness.py`,
  `tests/test_metadata.py`, `tests/test_structure_similarity.py`

**Interfaces:**
- Produces:
  - `ResidueRecord.atom_names: list[str]` and
    `ResidueRecord.coords: list[tuple[float, float, float]]`, replacing
    `atoms`.
  - `pandora.annotations.entry.atoms_by_asym_id` is deleted; its one
    caller (`records.py`) walks gemmi.
  - No module in `pandora/` except `schemas/_gemmi_atoms.py` reads
    `.atoms` after this task.

- [ ] **Step 1: Write the failing tests**

  - Update `tests/test_curation.py:718-730` for the new `ResidueRecord`.
  - Add `test_residue_record_names_and_coords_align`: for each record,
    `len(atom_names) == len(coords)`, and the first coordinate equals that
    residue's first atom in the mmCIF.
  - Add `test_no_internal_atoms_readers`: grep `pandora/` for
    `\.atoms\b` and assert that only `schemas/_gemmi_atoms.py` and
    `schemas/structure.py` match.

- [ ] **Step 2: Run the tests to verify they fail**

  Run: `uv run pytest tests/test_curation.py -q`
  Expected: FAIL.

- [ ] **Step 3: Rewrite each reader as a loop over `iter_residues`**

  Curation's chain drops use `remove_subchains` on a clone.

- [ ] **Step 4: Update the docs, regenerate the ERD and check the build**

  Run: `uv run --extra docs python docs/scripts/generate_erd.py`, then
  `uv run zensical build --clean`.

- [ ] **Step 5: Run the suite**

  Run: `uv run pytest -q`
  Expected: all pass, golden included.

- [ ] **Step 6: Commit**

  ```bash
  git commit -am "perf: readers walk gemmi residues; ResidueRecord carries names and coords"
  ```

---

### Task 9: Contacts on `gemmi.NeighborSearch`

**Files:**
- Modify: `pandora/annotations/entry.py` (`annotate_ligand_contacts`,
  `annotate_chain_interfaces`, `_select_contact_atoms`, `_side`,
  `_residue_key`, `_contact_row`; delete `_chain_pair_contacts`,
  `_bounding_box`, `_boxes_apart`, `_cell_size`, `_cell_key`,
  `_spatial_grid`, `_neighbor_atoms`, `_squared_distance`)
- Test: `tests/test_annotations.py`

**Interfaces:**
- Produces: both public functions keep their signatures and their output
  rows (order included).
- Search setup: `ns = gemmi.NeighborSearch(st[0], gemmi.UnitCell(), cutoff + 0.01).populate()`.
  Query with `find_atoms(pos, "\0", radius=cutoff + 0.01)`, then keep a
  pair only if its exact squared distance is `<= cutoff * cutoff`.

- [ ] **Step 1: Write the failing tests**

  - `test_contact_at_exact_cutoff_is_kept`: two one-atom residues on
    different polymer chains, exactly 4.0 Å apart, `distance_cutoff=4.0`.
    Expect one row with `distance == 4.0`.
  - `test_chain_interfaces_ignore_symmetry_images`: a structure with a
    real unit cell (`st.cell = gemmi.UnitCell(10, 10, 10, 90, 90, 90)`)
    and two chains 9.5 Å apart along x. They are within 4 Å only through
    the cell's periodic image, so expect no rows.
  - `test_contacts_do_not_use_atom_records`: monkeypatch
    `Structure.atoms` with a property that raises `AssertionError`, then
    run both functions on one fixture.

- [ ] **Step 2: Run the tests to verify they fail**

  Run: `uv run pytest tests/test_annotations.py -q`
  Expected: the new tests FAIL.

- [ ] **Step 3: Implement**

  - Atom selection (`atom_set`, `polymer_types`, waters) and row building
    work from `(chain, residue, atom)`. Contact atoms are marked by
    `(chain index, residue index, atom index)`.
  - The residue key and side fields come from the gemmi residue, following
    the conventions table.
  - For each atom, keep the nearest-distance-per-residue-pair logic and the
    sort order exactly as they are.

- [ ] **Step 4: Run the suite and the benchmark**

  Run: `uv run pytest -q`, then the benchmark.
  Expected: all pass, and `contacts` below the baseline.

- [ ] **Step 5: Commit**

  ```bash
  git commit -am "perf(annotations): contacts with gemmi NeighborSearch"
  ```

---

### Task 10: Deprecation, drop the structure JSON, docs, release 0.9.0

**Files:**
- Modify:
  - `pandora/schemas/structure.py` (`atoms` warns)
  - `pandora/cli/structures.py` (remove the `.json` branch of `convert`,
    `:384`, and its help text `:452`)
  - `docs/usage/canonicalisation.md` (lines ~160, 248, 482, 557–558, 604–642)
  - `docs/usage/datasets.md` (~392, 596, 619)
  - `docs/usage/export.md` (~25, 62)
  - `docs/getting-started/quickstart.md:22`
  - `docs/api-surface.md:507`
  - `docs/contributing/architecture.md`
  - `CLAUDE.md` (architecture bullet: atoms live in gemmi)
  - `pyproject.toml` (version `0.9.0`)
- Test: `tests/test_structure_model.py`, `tests/test_cli.py`

**Interfaces:**
- Produces:
  - `Structure.atoms` emits
    `DeprecationWarning("Structure.atoms is deprecated and will be removed; use Structure.gemmi_structure")`,
    with `stacklevel=2`.
  - `pandora structures convert x.cif out.json` exits with code 2 and a
    message saying only mmCIF output is supported.

- [ ] **Step 1: Write the failing tests**

  - `test_atoms_view_warns`: `pytest.warns(DeprecationWarning)`.
  - `test_convert_rejects_json_output`.
  - Run the whole suite with `-W error::DeprecationWarning`, so it proves
    nothing in `pandora/` still uses the view. Tests that call it on
    purpose use `pytest.warns`.

- [ ] **Step 2: Run the tests to verify they fail**

  Run: `uv run pytest tests/test_structure_model.py tests/test_cli.py -q`
  Expected: FAIL.

- [ ] **Step 3: Implement and rewrite the docs examples**

  Rewrite the docs examples to use the library (or `gemmi_structure`)
  instead of `.atoms` and `jq .atoms`.

- [ ] **Step 4: Run all checks**

  Run:
  - `uv run pytest -q -W error::DeprecationWarning`
  - `uv run ruff format --check .`
  - `uv run ruff check .`
  - `uv run zensical build --clean`
  - `uv run --extra docs python docs/scripts/generate_erd.py`

  Expected: all pass.

- [ ] **Step 5: Run the final benchmark**

  Run the Task 0 benchmark command with `--limit 100`. Expected: every
  stage below its Task 0 baseline, and `peak_rss_mb` lower.

- [ ] **Step 6: Commit**

  Put the final benchmark next to the baseline in the message:

  ```bash
  git commit -am "feat!: deprecate Structure.atoms, drop structure JSON; 0.9.0"
  ```
