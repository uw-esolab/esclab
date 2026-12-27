# ESCLAB
**Engineering Simulation and Control Lab**

This software provides an environment for time-series simulation and control of complex multi-component systems. The approach used here relies on iterative (successive substitution) solving to converge on values for a given step, allowing compartmentalization of calculations between individual system components. 

The simulation is configured and managed in Python scripts. 

A graphical plotting interface provides real-time simulation results and a network topology rendering tool.

The software is structured to support both research and teaching activities and is used in the upper-graduate course "ME 964: Simulation and Optimal Control of Energy Systems" at the University of Wisconsin-Madison.

Definitions:
| Term               | Definition                                                                                                                       |
| ------------------ | -------------------------------------------------------------------------------------------------------------------------------- |
| Component          | Building block for a system model. Components take input and compute output values, and they connect with other components       |
| Model              | Collection of one or more components together into a simulated system                                                            |
| Simulation         | Time-dependent evaluation of a model                                                                                             |
| Step               | Calculations done at a specific value in time. A simulation contains many steps |
| Coupled equations  | Equations that are designated to be solved together using matrix inversion, outside of the normal successive-substitution method |
| Absolute tolerance | Absolute difference between connection values on succesive iterations                                                            |
| Relative tolerance | Difference relative to the magnitude of the last connection value                                                                                                                                 |
| Learning rate      | Fraction of the difference between the new and old computed values to apply when iterating                                                                                                                                 |

## Installation

1. Download and install a Python package manager. This program was developed using [miniconda](https://www.anaconda.com/download/success?reg=skipped), and it's recommended for environment creation and maintenance. 

2. Download and install [VS Code](https://code.visualstudio.com/download) (or your favorite Python IDE, though VS Code is currently recommended)

3. Open a command console and create a new conda environment. You can call this what you'd like, but I assume the name 'esclab_dev' in the documentation:

```bash
# Create and activate a new conda environment
conda create -n esclab_dev python=3.13
conda activate esclab_dev
```

### Installing from source code

Use this option when you plan on extending the component or model libraries with code that will closely integrate. This allows direct modification of the ESCLab source code and incorporation of the latest updates that are pushed to the GitHub repository. 

4. Change to a convenient location for the repository. A path with no spaces is recommended.
```bash
cd C:\repositories
```

5. Collect the ESCLab package source code. If you're using git, clone the repository. Otherwise, you can download and unzip the repository. 
```bash
# Clone
git clone https://github.com/uw-esolab/esclab.git
```

6. Install the ESCLab project to the python package you just created. 

```bash
# The -e flag makes the installation editable.
pip install -e .
# ESCLab currently requires the most recent version of EESLib (published by uw-esolab). 
# Clone and install the editable version to this conda environment. 
# Make sure C:\repositories is replace with the path to your repository directory.
pip install -e C:\repositories\eeslib
# Ensure the editable version is correctly installed in esclab_dev.
python -c "import eeslib; print(eeslib.__file__)"
```

### Installing from the package manager (PyPi)

Do this **instead** of the source code option if you're happy with a relatively stable release of the ESCLab core source code and will only be developing models and components for your own use without intending to share them as part of the ESCLab distribution. 

Following step #3 above: 

4. Install the package using `pip`:
```bash
pip install esclab
```

## Getting started

* Source code for constructing and simulating models is found in the /src/esclab directory
* Components are defined in the */src/esclab/components* folder
* Models are defined in the */src/esclab/models* folder

To create a new model, prepare one or more component files that contain instance(s) of Component classes that are units in the system you want to model. Connect components together in a *model* file.

Templates and examples for *Components* and *Models* are provided in their respective folders. 

### Component execution order

At the first step, ESCLab builds a fixed order for successive substitution from
the connected inputs. Each ordinary pass visits every component once. No
ordering settings are needed. Changes to connections or model attribute names
can affect the order and therefore the convergence history.

1. Tarjan's algorithm groups mutually dependent components into strongly
   connected components (SCCs). Upstream groups run first.
2. Inside a cyclic group, the [Gundersen-Hertzberg rule](https://www.mic-journal.no/PDF/1990/MIC-1990-1-2.pdf#page=3)
   selects the component with the largest ratio of outgoing to incoming
   connections. Each connected input within the group counts once, including
   parallel connections. Self-loops do not influence the choice. Ties favor
   the first registered component, normally determined by model attribute name.
3. Place that component first in the group, then find SCCs among the remaining
   components and repeat. These decisions happen during planning only. There
   are no nested convergence loops.

A feedback connection (tear) reads a source that has yet to run in the current
pass, including a component's own output. All connections remain live. On the
first pass an initialized output can supply a value. If the output is still
NaN, the destination retains its initial input value. Choose physically
meaningful starting values for feedback paths. The ordering heuristic cannot
guarantee convergence.

For simultaneous network solves, ESCLab assembles component equations in
registration order before the ordinary pass. A graph preview does not change
the component call order. The first step uses the completed model. See
[planned initial guess guidance](docs/component_ordering.md) for follow-up work.

Toggle **Show network connections** in the top toolbar to open the diagram.
The first click shows an animated "Preparing graph..." message while the
diagram renders. Toggle it off to return to the last plot or tile grid.
The next click reopens the same diagram. Scripts can use `add_network_graph()`
for explicit graph creation and PNG/SVG exports.

With `model.settings.profile_units = True`, the network component list includes
`Component | Name | Time [ms]`. Each time shows the cumulative total across all
profiled component phases and its percentage of total component time, for example
`233 (6.2%)`. Choose **Profiler time (largest first)** in the sort menu to put
the most expensive components at the top. Values refresh while the simulation
runs. Filtering the list does not change the percentage denominator; plotter and
GUI time are excluded.

### Simulation messages and finalization

Set `model.settings.quiet = True` before stepping to hide the terminal progress
bar and component call order. The default is `False`. Warnings and solver
diagnostics still appear when quiet mode is enabled.

Component call order and missing network equation notices are hidden by default.
Set `model.settings.print_messages = True` to show them while keeping the progress
bar. The default is `False`. This setting leaves warnings and solver diagnostics
enabled; quiet mode still hides component call order.

The stepping loop stays in the model script. When `model.step()` advances time to
or beyond `model.settings.stop_time`, it automatically calls `model.finalize()`.
This calls each component's `postsim_calcs()` once, in component execution order,
after the final timestep's calculations, historian logging, and plot logging.
These hooks run even if that timestep reaches its iteration limit without
converging. An exception interrupting timestep execution does not automatically
finalize the simulation. Hooks run inside the final `step()` call, before any
subsequent code in the caller's loop body.

To extend a simulation after reaching its current stop time, disable automatic
finalization before stepping:

```python
model.settings.auto_postsim_calcs = False
while model.time < model.settings.stop_time:
    model.step()

model.settings.stop_time = extended_stop_time
while model.time < model.settings.stop_time:
    model.step()

model.finalize()
```

Alternatively, re-enable `auto_postsim_calcs` before stepping through the final
extension. Explicit `finalize()` ignores this setting and can also finish a run
stopped early, after at least one completed timestep. Successful repeated calls
do nothing. Once finalization starts, further stepping is forbidden; create a new
model for a new run. If a hook raises, its exception propagates and finalization
cannot be retried, since earlier hooks may already have produced side effects.
Post-simulation results should generally be stored as separate component
attributes: changes to outputs in these hooks do not rewrite history or plots.

Save points support retrying a simulation window from a known state. The
[rewind guide](docs/time_rewind.md) explains the API and component migration.

Use [template_model.py](src/esclab/models/template_model.py) to start a model or
[template_component.py](src/esclab/components/template_component.py) to start a
component library.

### Samples

Sample-specific instructions and settings belong in comments near the top of
the sample files.

| Sample | General purpose |
| --- | --- |
| [sample_lc.py](src/esclab/models/sample_lc.py) | Lumped thermal response to a periodic input |
| [sample_array_io.py](src/esclab/models/sample_array_io.py) | Vector signals and ensemble plotting |
| [sample_rewind.py](src/esclab/models/sample_rewind.py) | Retry a heating exercise from an explicit save point |
| [sample_circuit_secsub.py](src/esclab/models/sample_circuit_secsub.py) | Series RLC circuit solved by successive substitution |
| [sample_circuit.py](src/esclab/models/sample_circuit.py) | Series RLC circuit solved using coupled equations |
| [sample_circuit_tee.py](src/esclab/models/sample_circuit_tee.py) | RLC network with a parallel resistor branch |
| [sample_circuit_hilopass.py](src/esclab/models/sample_circuit_hilopass.py) | High- and low-pass RLC filters |
| [sample_air-brayton.py](src/esclab/models/sample_air-brayton.py) | Air Brayton-cycle component network |
| [sample_dispatch.py](src/esclab/models/sample_dispatch.py) | Energy generation, storage, and load dispatch using optimization |

### Core modules

The main calculation and plotting scripts are:

* `simulate.py` | core simulation engine
* `network_topology.py` | tools for detecting, organizing, and rendering coupled network systems
* `online_plotter.py` | Qt-based window for real-time plotting

Plotters accept `time_units` to display the time axis in `nsec`, `msec`,
`sec` (the default), `min`, `hr`, `day`, `week`, or `year`. Each plotter
can use different units, including plots rendered after the simulation with
`show_live=False`. Axis labels, tooltips, and status strips use the selected
units; simulation time and plotted y-values remain unchanged. A year is
defined as 365 days.

```python
model.add_plotter([model.storage.charge], time_units="hr")
model.add_plotter_simstats(time_units="min", show_live=False)
```

Inputs, outputs, and parameters support NumPy arrays shaped `(m,)` or `(1, m)`
as well as scalars. Assign arrays directly to a port or parameter and use `.v`
to access the underlying array. Connections apply relaxation and convergence
tolerances element by element; every element must converge. Array parameter
defaults are independent for each component instance. The historian stores a
copy of each array output per step, preserving its original shape. General
`(n, m)` matrix signals are outside this vector plotting API.

Array plotters default to a 5th–95th percentile envelope with the ensemble mean.
Use `array_config` to select a mode and configure its appearance:

```python
model.add_plotter(model.source.ambient,
    array_config={"mode": "fill_between", "percentiles": (10, 90),
                  "fill_alpha": 0.25, "mean_width": 3})
model.add_plotter(model.battery.grid,
    array_config={"mode": "spaghetti", "spaghetti_alpha": 0.1,
                  "spaghetti_width": 1, "show_mean": True})
model.add_plotter(model.battery.soc,
    array_config={"mode": "indices", "indices": [0, 5, 12]})
```

Percentiles use the 0–100 scale and are computed across realizations at each
time step. Spaghetti mode draws all members by default; `indices` can limit it
to a subset. Indices are zero based; a single integer also works. In envelope
mode, `indices` adds selected member traces over the band. `show_mean` defaults
to `True` for envelopes and spaghetti, and `False` for selected indices.
Existing `line_colors`, `line_styles`, and `line_weights` configure each signal;
member spaghetti lines use that signal's color with their own alpha and width.
`mean_width=None` uses the signal's line weight.

A single configuration dict applies to every array signal on both axes; scalar
signals retain their usual behavior. For different configurations per signal,
pass a list ordered as `y1` followed by `y2` (use `None` for defaults):

```python
model.add_plotter([model.building.indoor, model.source.ambient],
    array_config=[{"mode": "fill_between", "percentiles": (5, 95)},
                  {"mode": "indices", "indices": [0, 2]}])
```

Live and deferred plots support all modes. Each signal must keep a fixed member
count throughout a plot's history; empty arrays and matrices raise a clear error.
Array tooltips show the mean, the configured lower and upper percentiles, minimum,
and maximum across all members at the hovered timestep. Statistics are computed
only when the tooltip moves to another timestep, using that step's values.
Array histories retain every member, so memory use scales with steps times
members.

Click a legend label or its colored swatch to hide or restore that trace. Hidden
labels are dimmed. Spaghetti plots have separate entries for the realization
lines as a group and the mean; percentile bands and selected indices can also be
toggled separately. These controls work during live simulation and after it
finishes. Hidden traces continue recording data and restore their history when
shown again. "Fit All" scales to visible traces; if an axis has no visible finite
values, its current Y range is preserved. Explicit Y limits remain in effect.
Small fit buttons beside the axis grid toggles fit x, y1, or y2 independently
using the full logged history. They disable Follow while preserving the other
axes' ranges; the y-axis buttons also respect hidden traces and explicit limits.

To measure component execution time and call counts, enable unit profiling
before initialization or the first `connect()` call:

```python
model.settings.profile_units = True  # Default: False
# Initialize, connect components, and run the simulation as usual.
results = model.profiler_results
results.sort_values('total_s', ascending=False)
results.groupby('unit')[['calls', 'total_s']].sum()
```

`profiler_results` constructs an independent pandas DataFrame snapshot on access.
It reports `unit`, `component_type`, `phase`, `stage`, `calls`, `total_s`,
`mean_us`, and `percent_unit_time`. Each measured unit has seven rows covering
presim setup, ordinary calculations (first iteration, subsequent iterations,
and final pass), coupled equation building (first and subsequent iterations),
and postsim calculations. Unused categories have zero counts and times.
The final pass also runs when the iteration limit is reached without convergence.

Timings are inclusive wall times inside component hooks, including failed calls;
connection updates, historian writes, plotting, and shared matrix solves are
excluded. Percentages refer to measured component time, not total simulation
runtime. Inherited method calls and calls made within a hook are included in
that hook's time rather than counted separately. Counters accumulate actual
work across checkpoint restores. Enabling profiling later measures future
dispatches only. With profiling disabled throughout, the table is empty.

The same setting also measures each plotter's `log_step()` updates and shared
`process_ui_events()` calls. The `category` column distinguishes `component`,
`plotter`, and `gui`. Each plotter row uses `unit="plotter"` and its tab title
as `component_type`, so grouping by `unit` combines all plotters. `percent_unit_time`
keeps its component-only meaning and is NaN for display rows.
`percent_profiled_time` reports each row's share across all measured categories.
GUI time includes painting and other window events, and is shared across tabs.
Counts represent dispatches, including calls that skip work due to update
intervals. Plotter updates include data buffering, even for deferred plots;
these measurements do not include the later interactive plot event loop.

```python
model.profiler_results.groupby(['category', 'unit'])[['calls', 'total_s']].sum()
```

Set `model.settings.global_plotter_args` to supply defaults for all new data
plotters, including simulation-statistics plotters. Any plotter keyword option
except `y1` and `y2` is allowed. Explicit per-plotter values override these
settings, including `None` to restore automatic axis limits or tab titles.
Omitted options without a global setting retain their built-in defaults.

```python
model.settings.global_plotter_args = {
    "show_live": False,
    "time_units": "hr",
    "nmax_points": 500,
    "y1lim": (0, 100),
}
model.add_plotter([model.storage.charge])
model.add_plotter([model.storage.flow_in], time_units="min", y1lim=None)
model.add_plotter_simstats(y1lim=None)
```

You can also assign `Model.Settings.global_plotter_args` before creating models
to set class defaults. Each new model receives an independent copy of that
dictionary. Changes to a model's settings affect subsequently added plotters.

Appearance options work in `global_plotter_args`, `add_plotter`,
`add_plotter_simstats`, and directly in `OnlinePlotter`:

```python
model.settings.global_plotter_args.update(
    font_size=12, font_color="black", bg_color="white",
    line_weights=2, line_styles="--", line_colors="tab:blue",
)
model.add_plotter(
    [model.storage.charge], [model.storage.flow_in],
    line_weights=[[3], [1]], line_styles=[["s--"], [":"]],
    line_colors=[["tab:red"], ["#377eb8"]],
)
```

`font_size` sets the initial size in points for ticks, axis labels, legends,
and plot tooltips. The font buttons continue to adjust all plots, preserving
their initial size differences. `font_color` sets axis, legend, and tooltip text colors;
`bg_color` sets the plot background. Colors accept Matplotlib names, hex strings,
or RGB(A) tuples. For `line_weights`, `line_styles`, and `line_colors`, a scalar
or single-entry list applies to every series. Supply either a flat list ordered
by `y1` first, then `y2`, or nested `[[y1 values], [y2 values]]` lists matching
each axis's series count (the groups may have different lengths). Use an empty
second group when there are no `y2` series. Use RGB(A) tuples for individual
colors within these lists. Styles accept Matplotlib format strings, including
`"--"`, `":"`, `"-."`, `"s--"`, and marker-only `"o"`. Explicit `line_colors`
override colors embedded in format strings. `None` restores the default palette
or styles (solid for `y1`, dashed for `y2`); the default width is 2.

Grid options work through direct keywords and global defaults. `show_grid`
defaults to `True` and controls both y-axis grids and the vertical grid.
`show_xgrid`, `show_y1grid`, and `show_y2grid` independently override the corresponding axis
grid when set to `True` or `False`. Omit them, or pass `None`, to defer to
`show_grid`. Each y axis has a small grid toggle beside its color picker;
click it to show or hide that axis's horizontal grid without changing the
other axis or the vertical grid. A matching toggle to the left of the x axis
controls the vertical grid independently.

The existing `grid`, `grid_horizontal`, and `grid_vertical` options remain
supported (all default to `True`). They further restrict inherited grid
visibility; explicit `show_xgrid`, `show_y1grid`, and `show_y2grid` values take
precedence for their respective grids.

```python
model.settings.global_plotter_args.update(show_grid=True, grid_vertical=False)
model.add_plotter([model.storage.charge])  # horizontal grid only
model.add_plotter([model.storage.flow_in], show_grid=False)  # no grid
# Show only the y2 horizontal grid, even with the overall grid disabled:
model.add_plotter([model.storage.charge], [model.storage.flow_in],
                  show_grid=False, show_y2grid=True)
```

The top toolbar uses compact icons with short descriptions on hover.
From left to right, these increase/decrease font size and line width, follow the latest data,
show cursor values, fit all data, save a PNG, and switch the background.
Tiled mode adds the legend visibility icon. Active toggles stay highlighted.
The line-width controls multiply every data trace's current width by 1.1 or
0.9 per click, preserving relative thicknesses. They include array means and
realizations across all tabs. Deferred plots inherit the accumulated scale.

The toolbar's half-filled circle icon (**Toggle white background**) switches all data plots between
white backgrounds with black axes, labels, and icons, and black backgrounds
with white foregrounds. Line colors stay unchanged. The choice applies to
hidden tabs, the tiled status footer, and subsequently created plots.
Clicking it overrides configured background, font, and axis colors.
Network diagrams retain their own appearance.

### Tiled online plots

The default view places each plot on its own tab. However, tabs can be displayed in 
a customizable tile pattern. Call `model.set_plotter_tiles()` before the first step 
to show data plots in a near-square grid. Omit the call to keep the usual single-tab display.
The layout is fixed for the run. 

The layout of the plots can be specified by providing a 2-level list mapping rows and columns:

```python
model.set_plotter_tiles([
    ["Temperatures", "Pressures"],
    ["Power", None],
], show_legends=False)
```

Use plot tab titles to specify tile assignment. In this example the remaining data tabs
share the lower-right tile. Click an enabled tab to switch that tile.
Network diagrams open across the whole window and any plot tab returns to
the grid. The selector disappears when there is nothing to switch.

* `shape=(rows, columns)` sets the grid size. With no titles, plots fill it in
  registration order. A flat list of titles fills cells from left to right.
  A rectangular list of rows determines both dimensions.
* One optional `None` marks the selectable cell. Otherwise unlisted plots
  share the last cell. If the named plots leave too little room, the plotter
  warns and places excess titles first in the selectable cell. Unused cells
  stay blank.
* Use the same `time_units` for all data plots. The first live plot sets the
  Follow window, including `nmax_points` and the refresh cadence for the time
  range. Deferred plots display their data at `wait_for_plots()`.
* Horizontal zoom, pan, and fit apply across the grid. Each y-axis retains
  its own range. The lowest occupied tile in each column shows time labels.
  A single footer below the entire grid displays convergence and iteration
  status, using the first live plot's history.
  The outlined strips span the displayed time axes. Both outlines and fills
  use 50% opacity. Iteration counts use a blue-to-amber-to-red scale. Convergence
  failures use yellow-to-orange-to-red. The strips have compact Fails and Iters
  labels on the left, with full descriptions on hover, and thin outlines.
  Successful steps leave the Fails strip empty, showing the background color.
* Compact icon controls sit inside the outside corners of the grid, with y1
  at the upper left, y2 at the upper right, and x at the lower left.
  They supply shared grid toggles, axis colors, series visibility, and axis
  fitting. Each fit icon fits that axis in all tiles
  while keeping the y-axis ranges independent. The first data plot supplies
  the initial grid and axis colors. Grid buttons and axis color changes
  apply to the corresponding axes across all plots.
  **Legends** hides or shows all legends without changing series visibility.
  **Tooltip** shares a time cursor and shows values on the hovered plot.
  **Save Image** exports the displayed grid or network.

Run `python -m esclab.models.sample_plotter_tiles` for a working example.



## Uploading a new version to PyPi (developers only!)

To upload a new version of ESCLab to Pypi, follow the steps outlined in the [Python packaging tutorial](https://packaging.python.org/en/latest/tutorials/packaging-projects/). 

The preferred packaging tool is `setuptools`. 

The most relevant steps are as follows:
1. Don't forget to update the code version number in `pyproject.toml` and in the `src/__init__.py` file.
1. Open a command window and navigate to the `esclab` directory, such as
    ```bash
    cd C:\repositories\esclab
    ```
2. Ensure the build and packaging tools are installed in the Conda environment that you're using. 
    The preferred method will install a developer tools, including build, pytest, and twine, specified in the pyproject.toml file in the esclab directory:
    ```bash
    pip install .[dev]
    ```
    Alternatively, you can manually install packages:
    ```bash
    python -m pip install --upgrade build 
    python -m pip install --upgrade twine
    ```
3. Build the Python distributable
    ```bash
    python -m build
    ```
    This should create a folder `dist/` that contains a wheel (.whl) and tar.gz file. 
4. Upload the file to Pypi. You will need to have first created a username and API token, following the packing tutorial instructions. If uploading to the production server, use the command:
    ```bash
    twine upload dist/*
    ```
    If you receive the warning `WARNING  This environment is not supported for trusted publishing`, you can ignore it. 

    If using the test server, use the command:
    ```bash
    python -m twine upload --repository testpypi dist/*
    ```

    To test installation from the test server in a new, temporary environment:
    ```bash
    conda create -n test_esclab python=3.13
    conda activate test_esclab
    pip install -i https://test.pypi.org/simple/ --extra-index-url https://pypi.org/simple/ esclab==0.0.1

    python -c "import esclab; print(esclab.__file__);"
    >> C:\Users\username\AppData\Local\miniconda3\envs\test_esclab\Lib\site-packages\esclab\__init__.py

    conda activate base
    conda env remove -n test_esclab
    ```

5. To install the package, activate the Conda environment (e.g., `conda activate esclab_dev`), and install. 
    If running from the production environment use:
    ```bash
    pip install esclab
    ```

    If you have previous versions of `esclab` already installed, force use of the most recent version using: 
    ```bash
    pip install --force-reinstall --upgrade esclab
    ```


## Authors

Lead author:
Mike Wagner | Associate Professor, University of Wisconsin-Madison | [GitHub: uw-esolab](https://github.com/uw-esolab/) | [Profile](https://engineering.wisc.edu/directory/profile/mike-wagner/)

Contributors:
