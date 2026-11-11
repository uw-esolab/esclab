# Rewinding a simulation

Use explicit save points to retry a training exercise or discard a prediction
window before simulating the accepted conditions. `model.checkpoint()` captures
the current boundary; `model.restore(saved)` restores it and removes the
subsequent historian and plot records.

## Run the example

The [heating exercise](../src/esclab/models/sample_rewind.py) warms up to a known
state at 60 seconds, saves it, and simulates a 4000 W heater through 180 seconds.
It copies those results, rewinds, and repeats with a 1000 W heater. Only the
accepted run remains in the historian and plots. Finalization runs after that
accepted attempt.

From an environment with ESCLab installed:

```powershell
python -X utf8 -m esclab.models.sample_rewind --no-plots
python -X utf8 -m esclab.models.sample_rewind
python -X utf8 -m esclab.models.sample_rewind --live
```

The first command needs no plot windows. The second displays the accepted run
after both attempts finish; the third shows the attempts and rewind live.
UTF-8 mode also supports the simulation's progress symbols when output is
redirected on Windows. The printed final temperatures are 56.77 degC for the
copied trial and 29.19 degC for the accepted retry.

For use from another script:

```python
from esclab.models.sample_rewind import run_example

model, trial = run_example(show_plots=False)
accepted = model.historian
```

This helper returns a finalized model. Use its `create_model()` function and the
sequence below when you want to control further attempts yourself.

## Capture, try, restore

Assemble components, connections, and plotters first. Disable automatic
finalization before capturing a rewindable baseline:

```python
import copy

model.settings.auto_postsim_calcs = False
saved = model.checkpoint()

while model.time < prediction_end:
    model.step()
prediction = copy.deepcopy(model.historian)

model.restore(saved)
# Apply alternative input, parameter, or settings values here.
while model.time < accepted_end:
    model.step()
model.finalize()
```

The caller chooses the two window endpoints and owns the stepping loop.
`checkpoint()` initializes the model if necessary and also supports a save point
before the first step. It does not execute a timestep. A save point represents
the state needed for the next `step()` call, with the engine's existing time
convention: a step records at its current time and then advances the clock.
Variable positive timesteps are supported.
For example, with a one-second timestep, a save point at `model.time == 2`
retains records at times 0 and 1. Restoring it appends no record. An
iteration-limited step still counts as completed under existing engine behavior.

Restore resets inputs, outputs, parameters, States, numerical connection memory,
run settings, and simulation bookkeeping. Apply new conditions **after** restore
so baseline restoration does not replace them. Historian dictionaries and lists,
wrappers, connections, settings objects, and plotters keep their identities.
Mutable stored values are independently copied on each restore.

The historian keeps one retained timeline. Copy prediction results before
restoring if you need them afterward; a shallow copy of the historian dictionary
would still refer to the lists that restoration truncates. Live and displayed
deferred plots redraw immediately. Unbuilt deferred plots stay deferred.

## What a save point contains

Snapshots are created only when `checkpoint()` is called. They copy the following
values and retain positions in the existing history:

| Category | Restored information |
| --- | --- |
| Component values | `.v` of every Input, Output, Parameter, and State, connected or unconnected |
| Connections | Warm-start values, convergence errors, iteration logs, tolerances, learning rates, and logging depth |
| Run context | Clock, completed-step count, iteration and first-step flags |
| Settings | Effective public data settings, including inherited defaults, timestep, stop time, and automatic finalization |
| Diagnostics | Connection and network-solver diagnostics from the saved boundary |
| History and plots | Retained list lengths, plot cursors, update counters, and fallback timestep |

Trial-only public data settings are removed on restore. Private and callable
settings attributes are outside the snapshot. Changing Settings class
definitions during a rewindable run is unsupported.

Copying preserves shared references within tracked data while keeping each
snapshot and restored attempt independent. Tracked payloads must be copyable
data, without references to live models, components, ports, connections, GUI
objects, or external resources.

Historical prefixes are retained by reference, not duplicated or reconstructed.
Do not edit earlier records, replace historian lists, or overwrite retained plot
buffers. The historian records outputs and simulation statistics; Inputs and
States are not automatically historized. Restore preserves prepared network
structures and plot allocations and does not rerun `presim_setup()`. Actual
session wall time continues through retries, while progress reporting resets.
Zoom, pan, fonts, and trace visibility are not rewound.

## Make component memory rewindable

Declare persistent memory as a State instead of an ordinary member:

```python
temperature = Component.State(20.0, units="degC")
```

Existing assignments can stay in place, including setup assignments and
post-convergence state updates:

```python
self.temperature = self.initial_temperature
# ...
if self.model.is_converged:
    self.temperature = self.result
```

State supports `.v`, arithmetic, indexing, and the existing wrapper assignment
conventions. Class-declared defaults are independent per component. Values can
be scalars, arrays, or other independently deep-copyable data. There is no user
state map or save/restore hook to implement. States are discovered automatically
and named through the common component naming pass; they are not connectable or
automatically added to the historian.

Ordinary members still work and are left untouched by restore. Move every value
that affects later steps into a State unless it is already an Input, Output, or
Parameter, or is recomputed before its next use. This includes controller memory,
counters, and stored schedules. Existing models do not become rewindable merely
because their outputs are historized.

Ordinary assignment retains the existing value-sharing behavior. Use an array
value copy, such as `self.previous = self.result.copy()`, when later in-place
edits must not change your committed component memory. Checkpoint copying is
separate and always makes independent snapshot payloads. External aliases to a
State's old mutable `.v` are not rebound by restore; access the current value
through its wrapper.

For reproducible random replay, keep a model-owned generator in a State:

```python
import numpy as np

rng = Component.State(np.random.default_rng(123))
# Draw through self.rng.v when the model needs a new random value.
```

Global NumPy/Python random generators are not implicitly rewound. External
files, hardware, messages, and caller-owned data also remain outside the save
point; provide repeatable external conditions or update them yourself.

## Save-point lifetime and failures

A handle belongs to one model and works only with its retained history prefix
and unchanged component/connection/plot layout. Declare memory before capture
and keep wrapper identities, names, units, plotted sources, and array signal
shapes fixed. Checkpoints are in-memory objects, not serialized model copies.

The selected save point can be reused for many attempts. Restoring it permanently
invalidates save points from strictly later steps on the discarded path. Earlier
save points and alternatives at the same boundary remain usable. Reaching a
discarded save point's old time on another branch does not revive it.

Call simulation operations from the caller between steps. Component hooks and
UI callbacks cannot re-enter initialization, stepping, finalization, capture, or
restoration. Internal lazy initialization and automatic finalization still work.

After an interrupted step, restore a valid earlier checkpoint before retrying.
Restoration removes partially appended records too. Failed initialization has
no pre-setup checkpoint; fix setup and start with a fresh model. Once
finalization starts, successful or failed, the model cannot be reopened by
restore. Keep `auto_postsim_calcs=False` throughout attempts and finalize the
accepted run once.

Invalid handles, layout changes, missing retained prefixes, and copy preparation
fail before mutation. Drawing and UI processing happen after core restoration
commits. If drawing raises, the model values, historian, plot positions, and
save-point validity already reflect the restored boundary; repair the display
problem and restore the same checkpoint again if needed. There is no general
rollback of GUI or external side effects.

An invalid argument type raises `TypeError`; a foreign or invalidated handle
raises `ValueError`. Lifecycle, layout, retained-prefix, and copy failures raise
`RuntimeError`. Copy failures identify the offending value and chain the
original exception.

Arbitrary timestamp rewind, interpolation, negative steps, and rollback inside
the convergence loop are outside this feature.
