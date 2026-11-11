# Time rewind implementation progress

This file is the handoff between implementation sessions. The behavioral source
of truth is the [checkpoint contract](time_rewind_contract.md). Complete one
task, run its relevant checks, and update this file before starting another.

## Task checklist

- [x] 1. Document the checkpoint contract.
- [x] 2. Add `Component.State` and automatic discovery.
- [ ] 3. Implement checkpoint capture.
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
  and restoration APIs remain unimplemented.

## Next: task 3

Implement explicit checkpoint capture in `src/esclab/simulate.py`:

1. Introduce a model-owned opaque checkpoint handle and `Model.checkpoint()`.
   Initialize lazily if necessary and capture only valid between-step boundaries
   while finalization is pending. Include an initial, zero-record checkpoint.
   Use the common naming pass for any State declared after initialization;
   discovery must remain free of naming side effects.
2. Use the contract's snapshot table: capture every tracked value, connection
   runtime/numerical setting, clock/step flag, effective settings value, network
   diagnostic, and historian/plotter position. `get_states()` is available;
   parameter discovery still needs implementation.
3. Keep live framework references separate from the copied value payload. Use
   shared deep-copy semantics for the payload and identify copy failures by the
   offending component value or setting. Preserve aliases within tracked data.
4. Record layout identities and retained-history positions for task 4's restore
   validation and descendant invalidation. Do not duplicate historical prefixes
   or introduce snapshots on every step.
5. Test capture independence, initial/setup State discovery, default and
   overridden settings, connection memory, layout metadata, and rejection during
   active calls/finalization. Add the minimum necessary lifecycle bookkeeping
   now; task 6 remains the integration audit.
6. Update this handoff with files changed, commands/results, limitations, and
   the next task. Stop before restoration/historian truncation implementation.

The two baseline array-example plot-mode assertion failures below are unrelated
to State; preserve the current sample configuration unless separately asked
to reconcile it with those tests.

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
