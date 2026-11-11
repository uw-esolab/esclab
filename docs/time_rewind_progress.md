# Time rewind implementation progress

This file is the handoff between implementation sessions. The behavioral source
of truth is the [checkpoint contract](time_rewind_contract.md). Complete one
task, run its relevant checks, and update this file before starting another.

## Task checklist

- [x] 1. Document the checkpoint contract.
- [x] 2. Add `Component.State` and automatic discovery.
- [x] 3. Implement checkpoint capture.
- [x] 4. Implement restoration and historian truncation.
- [x] 5. Add plotter rewind support.
- [x] 6. Integrate lifecycle safeguards.
- [x] 7. Add a representative example, documentation, and regression checks.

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
- Updated README and contract implementation status. At this stage restoration,
  truncation, and plot rewind were left for subsequent tasks; existing models
  were not migrated.
- Streamlining review: centralized wrapper types in `Component._VALUE_TYPES`,
  simplified operation completion tracking to one `finally` block, and removed
  repetitive copy-memo setup. Exact historian length/count checks now belong to
  capture rather than layout collection, so restoration can inspect interrupted
  histories without adding a special mode to the layout helper. Shared copying,
  identity metadata, and weak handle registration remain part of the core design.

## Completed: task 4

- Added `Model.restore(saved)` in `src/esclab/simulate.py`. It checks the active
  operation, finalization state, handle type/owner/registry membership, layout
  signature, and retained historian/plot prefixes before changing the model.
- Extracted `_copy_checkpoint_values()` for capture and restore to share copying
  semantics and contextual errors. Restoration prepares fresh independent
  payloads before any live mutation and preserves aliases across categories.
- Restores all tracked wrapper values, numerical connection data, effective
  public settings, model flags/clock, and diagnostics into the existing objects.
  Removes trial-only public data settings; private/callable settings and ordinary
  component/model attributes remain outside snapshot ownership.
- Truncates historian lists in place and restores each deferred plotter's
  cursor, update counter, and fallback timestep. Already-prepared network
  analysis, execution order, locked I/O, plot allocations, initialization flags,
  and actual session wall time remain intact. Progress throttling resets.
- Invalidates registered descendants at strictly later saved step counts after
  successful restoration. Ancestors, same-boundary alternatives, and the chosen
  handle remain reusable; discarded descendants do not revive on a later branch.
- Extended copy-hook operation guards to restoration. Failed steps can restore
  a valid earlier checkpoint, including partially appended histories; successful
  restoration re-establishes `_checkpoint_boundary`. Finalization stays terminal.
- At the end of task 4, unbuilt deferred buffers could rewind, while built
  widgets caused restore to reject before mutation. Task 5 replaces that interim
  restriction with immediate redraw. No plot rendering code changed in task 4.
- Added 42 cases in `tests/test_checkpoint_restore.py`: scalar/vector stateful
  and coupled-solver continuation, changed numerical settings, independent
  repeated retries, settings cleanup, lineage, invalid handles/layouts, failed
  copy preparation, missing prefixes, failed-step recovery, initial/deferred
  buffer restoration, built-widget rejection, active-call guards, finalization,
  and model-owned random-generator replay.
- Shared layout errors are now operation-neutral. Updated capture assertions,
  README, and contract status without changing the snapshot contents or naming
  policy. No model/component migration or final lifecycle audit was performed.

## Completed: task 5

- Added `OnlinePlotter.truncate(length, current_step, timestep)` in
  `src/esclab/plotting/online_plotter.py`. It validates the retained prefix,
  restores positions without reallocating buffers or changing signal shapes,
  clears tooltip state, and refreshes existing widgets immediately.
- `Model.restore()` now delegates plot restoration to this method. Removed the
  built-widget rejection and processes UI events after the restored data and
  bookkeeping are committed, with the existing restore operation guard active.
- Reused the normal rendering path for empty histories: scalar curves, array
  means/members, and envelope bounds clear; fills become empty; convergence and
  iteration bars are removed. Empty array slices skip percentile reduction.
- Live and displayed-deferred plots redraw independently of update_every.
  Follow moves back to retained data; manual ranges and hidden traces remain
  unchanged. Tooltip labels, hover indices, and markers reset on truncation.
- Unbuilt deferred plots truncate without creating widgets. `_finalize()` now
  builds widgets only once, preserving cached artists when displaying again.
- Added 36 cases in `tests/test_plotter_rewind.py`: all array modes on either
  axis, scalar companion curves, live/deferred rendering, empty/nonempty
  prefixes, continued logging, repeated restore, follow/manual views, tooltip
  reset, per-plotter units and variable-width status bars, PNG export, invalid
  truncation, and guarded UI callbacks. Updated the two temporary built-widget
  rejection cases in the task 4 tests to verify successful widget reuse instead.
- Updated README and contract to remove the interim plotting restriction.
  Snapshot fields and the simulation calculation loop are unchanged; the final
  lifecycle audit and representative example remain separate tasks.

## Completed: task 6

- Audited setup, stepping, finalization, capture/restore, callbacks, boundary
  flags, and preflight failures against the contract and existing regressions.
- Closed operation reentry from setup/calculation/finalization/UI callbacks.
  The existing boundary flag now distinguishes legitimate lazy initialization
  and end-of-step automatic finalization from callback reentry. No additional
  transaction or model-state mechanism was introduced.
- Separated logical plot truncation from drawing during model restore.
  `truncate(..., redraw=False)` stages positions; all core data, plot cursors,
  progress bookkeeping, and handle invalidation commit before redraw or UI
  processing. The public truncation default still redraws immediately.
- Drawing/UI errors therefore leave a coherent, completed core restoration;
  they propagate, release the active-operation guard, and do not revive discarded
  descendants. This clarifies the existing GUI exception boundary without
  promising rollback of external effects.
- Added 20 audit cases in `tests/test_checkpoint_lifecycle.py`: retry/stop-time
  changes followed by automatic/manual finalization at normal/limited iteration
  counts; failed finalization after retry; callback reentry at every relevant
  phase; redraw/UI failures; and lazy forward-only behavior without States.
- Existing initialization-failure, preparation-failure, state-copying, history,
  random replay, and plot coverage was retained rather than duplicated.

## Completed: task 7

- Added `src/esclab/models/sample_rewind.py`: a thermal component declares its
  temperature as State, saves at 60 seconds, copies a high-power trial, restores,
  and retains a lower-power retry through 180 seconds. Finalization happens only
  after acceptance. It supports headless, deferred, and live display modes.
- Added `docs/time_rewind.md` covering migration, workflow, baseline conditions,
  copying discarded results, random-generator ownership, save-point lifetime,
  fixed layout, failures, finalization, and plotting behavior. Linked the guide
  and runnable example from README; clarified the final contract.
- Added three example regression cases in `tests/test_sample_rewind.py` for
  headless, deferred, and live execution. They check the accepted temperatures
  against the closed-form discrete response, preserve the copied trial, and
  verify the single retained timeline and plotted heater input.
- Existing libraries/models were not broadly migrated. Model authors still opt
  into rewind by declaring persistent memory as State. Predictor-corrector,
  arbitrary-time rewind, and serialization remain outside scope.

## Completion status

All seven tasks are complete. The three baseline test mismatches below remain
outside this feature's scope and were not modified.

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
- Task 4: the final full-suite command recorded above passed 354 tests, with the
  same 3 baseline failures deselected. This includes all 42 new restore cases.
  Confirmed a clean Python process exit (0). A focused run earlier passed 111
  capture/restore/State/finalization cases before the last initial-buffer case
  was added. `git diff --check`, new-file whitespace, local Markdown links, and
  checklist consistency checked. Built-widget redraw is explicitly unimplemented.
- Task 5: final full-suite command above passed 390 tests, with the same 3
  baseline failures deselected, and Python process exit 0. Includes all 36 new
  plotting cases and the updated built-widget restoration cases. PNG export
  used a temporary test artifact. `git diff --check`, new-file whitespace, local
  Markdown links, and checklist consistency checked.
- Tasks 6/7: full suite passed 413 tests, with the same 3 baseline failures
  deselected and process exit 0. This includes 20 lifecycle and 3 example cases.
  The focused 109-case suite also passed with exit 0 on a diagnostic rerun. An
  initial focused run completed all assertions but had a Windows Qt shutdown
  access violation; it did not reproduce in that rerun or the full suite.
- Verified `python -X utf8 -m esclab.models.sample_rewind --no-plots` with exit
  0: copied trial 56.77 degC, accepted retry 29.19 degC. UTF-8 mode is documented
  because existing engine progress symbols fail under redirected cp1252 output.
  An earlier approval-review usage-limit failure was resolved by retrying the
  same approved execution path after the user resumed the task.
- Final source review, `git diff --check`, new-file whitespace, local Markdown
  links, and seven-task checklist consistency checked.
