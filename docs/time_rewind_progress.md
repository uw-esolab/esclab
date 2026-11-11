# Time rewind implementation progress

This file is the handoff between implementation sessions. The behavioral source
of truth is the [checkpoint contract](time_rewind_contract.md). Complete one
task, run its relevant checks, and update this file before starting another.

## Task checklist

- [x] 1. Document the checkpoint contract.
- [x] 2. Add `Component.State` and automatic discovery.
- [x] 3. Implement checkpoint capture.
- [ ] 4. Implement restoration and historian truncation.
- [ ] 5. Add plotter rewind support.
- [ ] 6. Integrate lifecycle safeguards.
- [ ] 7. Add a representative example, documentation, and regression checks.

## Completed: task 1

- Added the proposed API, lifecycle, time convention, snapshot contents, copy
  semantics, identity rules, history lineage, plotting behavior, errors,
  reproducibility boundaries, and acceptance checks to the contract.
- Kept explicit save points and whole forward steps as the scope.
  Predictor-corrector support and automatic per-step snapshots remain excluded.
- Reviewed the contract against `simulate.py`, `online_plotter.py`, existing
  finalization tests, and the README's simulation workflow.
- This task changed documentation only; runtime code and tests were unchanged.
  No runtime tests were required for task 1.

## Completed: task 2

- Added `Component.State(value=float("nan"), units="")` in
  `src/esclab/simulate.py`, reusing the existing value protocol and assignment
  conventions. Ordinary wrapper `.copy()` remains a shallow value copy.
- Class-declared State payloads are deep-copied per component, including nested
  arrays and containers. State declarations respect inheritance and subclass
  overrides. Assigning a State value before `super().__init__()` isolates the
  instance wrapper instead of changing the class default.
- Added `get_states()` with uncached discovery, covering inherited, instance,
  setup-time, and later declarations. Discovery does not assign or update names;
  the common `auto_assign_names()` pass names States alongside inputs and
  outputs. States are excluded from the output historian and rejected by the
  existing connection type checks.
- Added `tests/test_component_state.py` with 25 cases and extended the existing
  `tests/test_iop_value_protocol.py` fixture to include State (32 more cases).
- Existing component libraries and models were not migrated. Checkpoint capture
  and restoration were left for subsequent tasks.

## Completed: task 3

- Added `Model.checkpoint()` and a private, frozen, identity-based `_Checkpoint`
  handle in `src/esclab/simulate.py`. Capture initializes lazily, includes the
  initial boundary, and records all tracked values, numerical connection data,
  effective public settings, step flags, and network diagnostics.
- Mutable payloads are deep-copied with a shared memo so aliases across States,
  ports, parameters, settings, connection memory, and diagnostics survive.
  References to this model's framework objects are kept in layout metadata and
  rejected inside copied payloads. Copy failures identify their source and chain the
  original exception. Handles register only after complete successful capture.
- `_checkpoint_layout()` inventories all wrapper types without naming side
  effects. The common `auto_assign_names()` pass now includes Parameters and
  runs before capture to name late declarations. Discovery remains separate.
- Layout metadata holds framework references, a comparable identity/metadata
  signature, historian series references/retained lengths, and each plotter's
  cursor, update counter, and fallback timestep. It does not copy historical
  prefixes or allocate/build plot widgets. Component signatures use model
  attribute order, so initial execution-order preparation does not change them.
- `_checkpoints` is a `WeakSet` of live handles, with ownership on each handle.
  This is the registry task 4 can use for descendant invalidation; no checkpoint
  snapshots are made by ordinary steps, and unused handles are collectible.
- Added `_active_operation`, `_checkpoint_boundary`, and a small operation
  decorator on initialization, stepping, and finalization. Capture is rejected
  during those calls, during recursive capture, after interrupted initialization
  or stepping, and after finalization starts. Successful initialization no-ops
  do not erase a failed-step marker. Copy hooks cannot advance the model during
  capture. Existing default finalization and forward stepping remain intact.
- Added 37 tests in `tests/test_checkpoint_capture.py`, covering initial and
  variable-step boundaries, all value categories, settings inheritance, alias
  preservation, diagnostics, plot/history positions, model-owned RNG copying,
  handle lifetime, copy errors, callbacks, partial logging failures, and guards.
- Updated README and contract implementation status. Restoration, truncation,
  and plot rewind remain unimplemented; no existing models were migrated.
- Streamlining review: centralized wrapper types in `Component._VALUE_TYPES`,
  simplified operation completion tracking to one `finally` block, and removed
  repetitive copy-memo setup. Exact historian length/count checks now belong to
  capture rather than layout collection, so restoration can inspect interrupted
  histories without adding a special mode to the layout helper. Shared copying,
  identity metadata, and weak handle registration remain part of the core design.

## Next: task 4

Implement `Model.restore(saved)` and historian truncation:

1. Validate handle type, owner, membership in `_checkpoints`, inactive operation,
   pending finalization, current layout signature, and retained prefix lengths.
   Layout validation must not rename changed members. Allow restoration after an
   interrupted step; `_checkpoint_boundary=False` prevents capture, not restore.
2. Require every retained prefix to remain available and the structural
   signature to match. `_checkpoint_layout()` collects actual series lengths;
   exact `len(series) == _step_count` validation is now capture-only, allowing
   restore to inspect partially appended step records. The layout helper still
   checks component registration, series names/types, and plot cursor bounds.
3. Prepare fresh copies of `_values` with shared deep-copy semantics before
   changing any live values, history, or handle validity. Preserve existing
   wrapper/connection/settings objects and remove trial-only public instance
   settings, including resolving saved class-default values correctly.
   Extend the operation guard so copy hooks cannot advance the simulation
   during restore preparation either.
4. Restore clock/flags, all values and diagnostics, and truncate historian lists
   in place. Preserve already-prepared topology, locked I/O, plot allocations,
   and initialization flags. Set `_checkpoint_boundary=True` only on success;
   reset progress throttling while preserving actual session wall time.
5. Invalidate registered handles at strictly later saved `_step_count` values
   only after validation/copy preparation succeeds. Keep the selected handle,
   ancestors, and same-boundary alternatives reusable; invalidated descendants
   must not revive when a new branch reaches their old time/count.
6. Coordinate plotter positions with task 5. Clearly document any interim
   plotting limitation instead of silently leaving discarded plot records
   visible or available for export.
7. Add round-trip continuation tests, mutable repeated-retry tests, invalid
   handle/layout tests, variable-step and initial-state tests, and failed-step
   recovery tests. Update this handoff; leave plot rendering to task 5 and the
   final lifecycle audit to task 6.

The two baseline array-example plot-mode assertion failures below are unrelated
to State; preserve the current sample configuration unless separately asked
to reconcile it with those tests.
The full task 3 suite also exposed a separate baseline network-layout test
mismatch; details and verification are recorded below.

## Decisions later tasks must preserve

- Capture lazily initializes if necessary; initial checkpoints are allowed.
  Assemble the model before capture and preserve its layout for restoration.
- Save all tracked values and numerical connection memory, not only State.
- Restore effective settings, including defaults inherited from Settings;
  `settings.__dict__` alone does not contain them all.
- Copy payloads on capture and on each restore. Preserve existing framework
  objects and shared aliases within the tracked payload graph.
- Truncate historian lists in place and keep independent plotter cursors.
- Preserve prepared topology/caches/buffers on initial-state restoration;
  logical first-step behavior is distinct from structural preparation.
- Reuse ancestor save points; permanently invalidate discarded descendants.
- Restore only before finalization starts. Keep automatic finalization enabled
  by default; rewindable callers opt out before capture.
- Validate and prepare copies before mutation. A failed step is not a new
  capture boundary but can restore an earlier valid save point before finalization.
- Global random generators and ordinary attributes are outside the snapshot;
  model-owned tracked randomness is required for reproducible random replay.

## Verification record

- Task 1: manual source/contract consistency review and `git diff --check`.
  Local Markdown links and the task checklist were checked without running or
  importing simulation code.
- Task 2 baseline, before code changes: 127 passed, 2 failed across the existing
  wrapper, array, and finalization modules. Both failures are
  `tests/test_array_io.py::test_sample_model_short_run[1]` / `[3]`: the tests
  expect plot modes `fill_between, spaghetti, indices`, while the current sample
  produces `spaghetti, fill_between, indices`.
- Task 2 final: 184 passed, the same 2 baseline failures. All 57 additional State
  cases pass; there are no new failures. Ran with existing temporary dependency
  folders, Qt offscreen, and pytest's cache provider disabled:

  ```powershell
  $env:PYTHONPATH = "$env:TEMP/esclab-test-deps;$env:TEMP/esclab-plot-deps;C:/repositories/esclab/src"
  $env:QT_QPA_PLATFORM = "offscreen"
  python -m pytest tests/test_component_state.py tests/test_iop_value_protocol.py tests/test_array_io.py tests/test_simulation_finalization.py -p no:cacheprovider -q
  ```

- Task 2: `git diff --check`, new-file whitespace checks, local Markdown links,
  and task checklist consistency checked.
- Task 2 naming follow-up: removed State-specific naming from discovery.
  Tests verify that discovery preserves custom and existing names, while the
  shared naming pass handles inherited, setup-time, and later declarations.
  Re-ran the task 2 command above with
  `-k "not test_sample_model_short_run"`: 184 passed, 2 deselected. These are the
  two pre-existing failures the user asked to ignore. `git diff --check` passed.
- Task 3 initial full-suite run: 308 passed, 1 failed, 2 deselected (the two known
  array-example failures). The failure is
  `tests/test_network_graph_api.py::test_pid_flow_layered_y_positions_spread_branches_and_recenter_merge`:
  the test omits the helper's required `adjacency`, `layers`, and `order_index`
  arguments. Reproduced the same failure with the committed `HEAD` version of
  `simulate.py` loaded in an isolated Python process; neither the network helper
  nor that test was changed. This is another pre-existing mismatch.
- Task 3 final full-suite run: 312 passed, 3 deselected, including all 37 new
  capture cases. Excluded only the three verified pre-existing failures:

  ```powershell
  $env:PYTHONPATH = "$env:TEMP/esclab-test-deps;$env:TEMP/esclab-plot-deps;C:/repositories/esclab/src"
  $env:QT_QPA_PLATFORM = "offscreen"
  python -m pytest tests -p no:cacheprovider -q -k "not test_sample_model_short_run and not test_pid_flow_layered_y_positions_spread_branches_and_recenter_merge"
  ```

- Task 3: `git diff --check`, new-file whitespace checks, local Markdown links,
  and task checklist consistency checked. No restoration or rewind rendering
  tests are claimed at this stage.
- Streamlining review: repeated the final task 3 full-suite command after the
  refactor: 312 passed, the same 3 baseline failures deselected. No snapshot
  fields or public behavior were removed. `git diff --check` passed.
