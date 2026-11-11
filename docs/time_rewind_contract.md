# Explicit simulation checkpoints

Status: `Component.State`, `Component.get_states()`, `Model.checkpoint()`, and
`Model.restore()` are implemented, including historian/plot truncation and
live/deferred plot redraw.
See [implementation progress](time_rewind_progress.md) for the completed tasks
and verification record.
The lifecycle audit and representative example are complete. See the
[rewind guide](time_rewind.md) for usage and component migration.

## Scope and compatibility

Support training retries and model-based prediction windows using explicit,
in-memory save points. A caller captures the simulation between timesteps, runs
forward, restores the save point, and runs forward under alternative conditions.
The historian and plots retain only the accepted prefix and the new continuation.

Existing models keep running without changes. Ordinary component attributes
continue to work, but their values are not restored. Model authors identify
memory that affects future calculations and declare it as `Component.State`.
No user-written state map, save hook, or restore hook is required.

There are no automatic snapshots on each timestep. Arbitrary `rewind(time)`,
negative timesteps, interpolation between save points, predictor-corrector
algorithms, rollback within a convergence iteration, cross-model transfer, and
checkpoint serialization are outside this version's scope.

## Public API and lifecycle

The APIs are `saved = model.checkpoint()` and `model.restore(saved)`.
`checkpoint()` returns an opaque handle owned by that model. `restore()` returns
`None`; it does not execute a timestep or call component calculation hooks.

- Assemble components, connections, and plotters before taking a checkpoint.
  `checkpoint()` calls `initialize()` if needed, using the existing setup path.
  Successful initialization is required before capture can finish.
- A checkpoint can represent the initialized model before its first step, or
  the boundary after a completed `step()` call. A step that exhausts its
  iterations without converging is still completed under the current engine's
  behavior.
- Capture and restoration are synchronous operations between simulation calls.
  Calls from `presim_setup()`, `calculate()`, `postsim_calcs()`, or a UI callback
  while a simulation operation is active are rejected. Concurrent operations
  on the same model are unsupported.
- Component hooks and UI callbacks also cannot re-enter `initialize()`, `step()`,
  or `finalize()`. The engine permits its own lazy initialization and automatic
  finalization within a step; finalization starts only after that step completes
  calculation, logging, clock advancement, and progress reporting.
- Capture and restoration require `_finalization_state == "pending"`.
  Successful, running, and failed finalization all close the rewindable period.
  Restoration never resets finalization or attempts to undo its hooks.
- Keep the existing default `settings.auto_postsim_calcs=True`. Rewindable
  sessions set it to `False` before capture and call `finalize()` when the
  accepted run is complete. Reaching `stop_time` alone then leaves restoration
  available, as it already leaves stepping available.
- A failed step does not establish a checkpointable boundary. After its call
  unwinds, restoring an earlier valid checkpoint is allowed if finalization has
  not started. Restore removes any partially appended history and plot records.
  There is no automatic rollback or guarantee for untracked side effects.

A rewindable simulation workflow:

```python
model.settings.auto_postsim_calcs = False
saved = model.checkpoint()

while model.time < prediction_end:
    model.step()
prediction_times = list(model.historian["time"])
# Copy any other prediction results needed after restoration, including arrays.

model.restore(saved)
# Apply the alternative inputs, parameters, or run settings after restoration.
while model.time < actual_end:
    model.step()

model.finalize()
```

`prediction_end` and `actual_end` are caller-selected window endpoints. The
caller still owns the stepping loop. Capture and restore do not reinterpret
`stop_time` or change the existing positive-timestep requirement.

## Time and step boundaries

Preserve the current timestamp convention in `Model.step()`: calculate and
record at `model.time`, then advance time by the timestep used for that call.
At a completed boundary, component memory has already received its final
post-convergence updates. The checkpoint represents the state for the next call.

For a start time of zero and a one-second timestep:

| Boundary | `model.time` | Historian times |
| --- | ---: | --- |
| Initialized, before stepping | 0 | `[]` |
| After one completed step | 1 | `[0]` |
| After two completed steps | 2 | `[0, 1]` |

Restoring the last row retains two records and resumes at time 2. Restoring the
first row retains no records and restores first-step calculation behavior.
Restoration itself appends no record. Store the actual clock, completed-step
count, and buffer positions; do not infer them from time divided by timestep or
by searching rounded timestamps. Timesteps may change between calls.

## Tracked component memory

`Component.State(value=float("nan"), units="")` is a value wrapper with `.v` and the existing
wrapper arithmetic, indexing, copying, and direct component assignment behavior.
For example, a capacitor can declare `U_C_prev = Component.State(0.0)` while
keeping assignments such as `self.U_C_prev = self.U_C0` in `presim_setup()`.
Assigning an existing ESCLab value wrapper to a State stores its underlying
value, following the existing Input/Output/Parameter assignment convention.

State discovery includes class declarations inherited through the component
hierarchy and instance declarations made before capture, including setup-time
declarations. Class-declared defaults are independently copied per component
instance, including nested mutable data. State is neither connectable nor
automatically added to the historian. Its name can identify it in diagnostics.

`component.get_states()` returns a tuple of State wrappers. It discovers states
on demand, including declarations made after an earlier discovery call, without
assigning or updating names. The common `auto_assign_names()` pass names States
alongside inputs, outputs, and parameters after setup, using
`component_name.attribute_name` and requiring a named component. A State declared
after initialization is immediately discoverable; checkpoint capture must use
that same naming pass before recording its layout and diagnostics.

Checkpoint capture uses this common pass before collecting values. It discovers
Parameters together with the other wrapper types and does not rely on cached
input/output discovery for its layout inventory.

Values may be scalars, arrays, or other independently deep-copyable data such as
lists and dictionaries. Tracked payloads must not depend on copying live model,
component, port, connection, GUI, or external resource objects. Value wrappers,
including State, retain their identities when restored; their mutable payloads
may be replaced. Untracked aliases to those payloads are not repaired.

Model authors remain responsible for identifying all persistent memory that
affects continuation, including controller schedules and counters. ESCLab does
not infer whether ordinary attributes are essential, warn about every such
attribute, or migrate existing model memory automatically.

## Snapshot contents and identity

Capture the following data, with independent copies of mutable values:

| Category | Captured data and restore rule |
| --- | --- |
| Component values | `.v` for every discovered Input, Output, Parameter, and State, connected or unconnected. Restore into the existing wrappers. |
| Connection runtime | `source_last_value`, current convergence/errors, `n_iter`, `iter_log`, and every `has_step_history` / `last_step_*` diagnostic field. Preserve the connection object and its source reference. |
| Connection numerical settings | `tol_rel`, `tol_abs`, `learn_rate`, and `log_n_iter`, so trial tuning does not leak into the accepted run. `solve_group` belongs to fixed topology. |
| Simulation bookkeeping | `time`, `_step_count`, `iteration`, `is_first_step`, `is_first_iteration`, and `is_converged`. |
| Model settings | All effective public data settings, including class-default values, timestep, start/stop times, convergence settings, `auto_postsim_calcs`, and plotter defaults. Restore the existing settings object; remove trial-only public data instance settings. |
| Network diagnostics | `_network_solver_warned`, `_network_solver_reported_issues`, and `last_network_solver_diagnostics`, so abandoned results do not remain visible. |
| History positions | Historian series identities and retained lengths; each plotter's retained record count and update counter. Historical values before those positions are not duplicated. |

Resolve effective settings on capture rather than copying only the settings
instance's `__dict__`, because most built-in defaults are class attributes.
Changes to Settings class definitions during a checkpoint session are
unsupported. Applying a new scenario happens after restoring the baseline.
Private and callable settings attributes are outside the captured public data.

Use shared deep-copy semantics across the captured value payload so aliases
within tracked data remain consistent. Copy again on every restore. Neither
the captured checkpoint nor a previous restored run may share mutable payload
storage with the next restored run. Existing shallow wrapper `.copy()` behavior
is unchanged; it is not sufficient for nested checkpoint payloads.

Keep the initialized model, component/wrapper/connection identities, historian
dictionary and series lists, settings object, plotters, and GUI objects alive.
Preserve already-built network analysis, execution order, locked I/O caches,
and allocated plot buffers. In particular, restoring before the first step
restores `is_first_step` without unlocking a topology that has already stepped,
rerunning setup, or clearing retained buffers through first-step preallocation.

Wall-clock timing and progress display bookkeeping are not simulated memory.
Reset progress throttling so reporting resumes correctly; elapsed wall time
continues to describe the actual session, including discarded attempts. View
preferences such as zoom, pan, trace visibility, and fonts are not rewound.

## Fixed layout and checkpoint validity

A checkpoint is valid only for its originating model and unchanged layout:
component identities/names, tracked wrapper identities/names/units, connections
and solve groups, historian series, plotter identities, and plotted sources.
Array plotting continues to require its existing fixed signal shapes. Configure
the layout before capture; restoration rejects a layout mismatch rather than
rebuilding or reconnecting the model. Comparing component membership must allow
the engine's initial execution-order calculation to reorder components.

Multiple checkpoints may coexist. Restoring to a boundary invalidates every
checkpoint at a strictly later completed-step boundary on the discarded path.
Earlier checkpoints and checkpoints at the same retained boundary remain
usable. The selected checkpoint stays reusable for repeated attempts.

For example, capture A after two steps and B after four. Restoring A invalidates
B. After an alternative run reaches four or more steps, B remains invalid:
matching the old time or record count cannot restore its discarded history
prefix. Restoring A again still works. Save points at the same boundary may
hold different parameter or input values while sharing the same retained prefix.

Use `TypeError` for an argument that is not a checkpoint handle, `ValueError`
for a foreign or invalidated handle, and `RuntimeError` for an unavailable
lifecycle state, inconsistent history, or changed layout. Copy failures identify
the offending value and preserve the original exception as their cause.

Perform ownership, lifecycle, layout, lineage, retained-length, and copyability
checks before changing the live simulation. Prepare restored value copies
before truncating history or invalidating handles. Rejected restoration leaves
values, histories, and checkpoint validity unchanged. This is a guarantee for
validation/preparation failures, not a general transaction over arbitrary
external effects or GUI rendering exceptions.
Core values, historian records, every plot cursor, and checkpoint validity are
committed before redraw and UI processing. A rendering/UI exception propagates
with that core restoration complete and the selected checkpoint still reusable.

## Historian and plotting behavior

Restoration truncates all plot buffers and immediately redraws existing widgets,
including already-displayed deferred plots. Unbuilt deferred plots stay unbuilt.
Displaying a deferred plot again reuses its existing widgets and array artists.

Keep each historian list in place and delete its discarded tail. This preserves
references held by simulation-statistics plotters and callers. The current
historian contains time, timestep, iterations, and outputs; this work does not
add automatic input or State histories. Checkpoints retain positions, not copies
of the historical prefix. Editing earlier historian entries, replacing historian
lists, or modifying retained plot-buffer contents is unsupported.

Each plotter truncates logically at its saved cursor, updating `current_step`
consistently. Allocated capacity may remain unchanged; subsequent logging
overwrites discarded entries. Apply this to time, all scalar/array signal data,
convergence fractions, iteration fractions, and per-record timestep widths.

Refresh already-built widgets immediately, even when `update_every` would
otherwise defer drawing. Update curves, array members and percentile bands,
status bars, and follow ranges; clear tooltip caches and markers. Explicitly
clear all artists at zero retained records. Keep a manual view range when
follow is disabled. Deferred plotters truncate their buffers without creating
widgets and render only retained/new records when later displayed. If a
deferred plotter already has widgets, refresh those too.

All visible-window searches and exports must ignore entries beyond the retained
cursor. The final retained timeline stays monotonic under the existing forward
clock and positive-timestep rules. Direct assignment to `model.time` is not a
rewind operation.

## Reproducibility and ownership boundaries

For a model whose persistent memory is fully tracked, with the same inputs,
settings, and deterministic calculations, continuation after restore must
match continuation from the saved boundary, including connection warm starts.
The framework does not promise bit-for-bit equivalence for nondeterministic
external solvers or libraries.

Global NumPy/Python random generators are not implicitly rewound because they
may be shared outside the model. Use an independently copyable generator in a
State and access its current `.v`, or store and use generator state explicitly
as tracked data. Reproducible replay requires all randomness that influences
the model to follow that policy. Seeding only once does not rewind random draws.

Ordinary model/component members, caller-owned schedules, external files,
messages, hardware, and other side effects are outside snapshot ownership.
Callers must provide repeatable external conditions or update them explicitly.
Results from a discarded prediction must be copied before restoration if they
are needed afterward. Restoration does not preserve abandoned branches for
comparison or undo `presim_setup()` side effects.

## Acceptance checks for subsequent tasks

1. Existing models and finalization tests pass with no use of checkpoint APIs.
2. State defaults and checkpoint payloads have independent mutable storage;
   direct wrapper assignment and repeated restore behave correctly.
3. Deterministic continuation matches an uninterrupted run, including relaxed
   connections and coupled-solver output guesses.
4. Initial-state and variable-timestep restoration preserve clock/flag behavior
   and exact retained record counts, without repeating setup.
5. Historian list identities and simulation-statistics plot references survive;
   retries leave one monotonic retained timeline.
6. Multiple checkpoints obey ancestry, same-boundary reuse, and permanent
   invalidation of discarded descendants, with rejection before mutation.
7. Live/deferred plots, arrays, tooltips, status bars, update intervals, and the
   empty-history case display only retained/new data.
8. Active-call and finalization guards work; a failed pre-finalization step can
   restore a valid checkpoint, and failed finalization remains terminal.
9. A model-owned tracked random generator can replay the same draws without
   changing unrelated global random generators.
