"""Retry a heating exercise from one explicit save point.

Run from an environment with ESCLab installed:
    python -X utf8 -m esclab.models.sample_rewind
UTF-8 mode supports the simulation's progress symbols in redirected Windows output.

Edit the flags below to choose the display:
    SHOW_PLOTS=False runs without plot windows.
    SHOW_PLOTS=True and SHOW_LIVE=False displays the accepted run afterward.
    SHOW_PLOTS=True and SHOW_LIVE=True shows both attempts and the rewind live.
    LIVE_STEP_DELAY is real seconds between steps during live playback.
    REWIND_PAUSE is real seconds before and after restoration; zero skips it.

Watch the high-power temperature curve rise, jump back to the saved flat
history, and rise more slowly during the accepted retry. Both axes stay fixed
for comparison, and plot controls remain responsive during pauses. Final
temperatures are printed in the terminal.

For programmatic use, run_example(show_plots=False) returns the finalized model
and a copied trial history. These calls run without delays unless step_delay or
rewind_pause is supplied explicitly. Use create_model() to control your own
attempts and stepping loop.
"""

import copy
import time

from esclab.plotting import OnlinePlotter
from esclab.simulate import Component, Model

SHOW_PLOTS = True  # False runs the example without plot windows.
SHOW_LIVE = False  # True displays both attempts and the rewind as they happen.
LIVE_STEP_DELAY = 0.025  # Real seconds between simulation steps in live mode.
REWIND_PAUSE = 1.0  # Real seconds to pause before and after restoring the save point.


class ThermalMass(Component):
    heater = Component.Input(0.0)
    heat_capacity = Component.Parameter(10000.0, units='J/K')
    loss_coefficient = Component.Parameter(50.0, units='W/K')
    ambient = Component.Parameter(20.0, units='degC')
    initial_temperature = Component.Parameter(20.0, units='degC')
    temperature = Component.State(20.0, units='degC')
    result = Component.Output()

    def presim_setup(self):
        self.temperature = self.initial_temperature
        self.heater.units = 'W'
        self.result.units = 'degC'

    def calculate(self):
        if self.model.is_converged:
            self.temperature = self.result
            return
        net_heat = self.heater - self.loss_coefficient * (self.temperature - self.ambient)
        self.result = self.temperature + net_heat * self.model.settings.timestep / self.heat_capacity


def create_model(show_plots=True, show_live=False):
    model = Model()
    model.body = ThermalMass()
    model.settings.timestep = 1.0
    model.settings.stop_time = 180.0
    model.settings.auto_postsim_calcs = False
    model.initialize()
    if show_plots:
        model.add_plotter(model.body.result, model.body.heater, show_live=show_live,
                          time_units='min', tab_title='Heating exercise',
                          y1lim=(18.0, 65.0), y2lim=(0.0, 4500.0),
                          y1label='Temperature (degC)', y2label='Heater power (W)')
    return model


def _pause(seconds):
    """Keep plot controls responsive while pacing the demonstration."""
    deadline = time.perf_counter() + seconds
    while True:
        remaining = deadline - time.perf_counter()
        if remaining <= 0:
            return
        OnlinePlotter.process_ui_events(force=True)
        time.sleep(min(remaining, 0.02))


def run_example(show_plots=True, show_live=False, step_delay=0.0, rewind_pause=0.0):
    model = create_model(show_plots, show_live)
    while model.time < 60.0:
        model.step()
        _pause(step_delay)
    saved = model.checkpoint()

    model.body.heater = 4000.0
    while model.time < model.settings.stop_time:
        model.step()
        _pause(step_delay)
    trial = copy.deepcopy(model.historian)  # Keep this branch before its lists are truncated.

    _pause(rewind_pause)
    model.restore(saved)
    _pause(rewind_pause)
    model.body.heater = 1000.0  # Apply the new conditions after restoring the baseline.
    while model.time < model.settings.stop_time:
        model.step()
        _pause(step_delay)
    model.finalize()
    return model, trial


def main():
    live = SHOW_PLOTS and SHOW_LIVE
    model, trial = run_example(show_plots=SHOW_PLOTS, show_live=live,
                               step_delay=LIVE_STEP_DELAY if live else 0.0,
                               rewind_pause=REWIND_PAUSE if live else 0.0)
    name = model.body.result.name
    print(f'\nHigh-power trial: {trial[name][-1]:.2f} degC; accepted retry: {model.body.result.v:.2f} degC')
    if SHOW_PLOTS:
        model.wait_for_plots()


if __name__ == '__main__':
    main()
