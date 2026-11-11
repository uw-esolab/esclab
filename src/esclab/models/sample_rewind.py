"""Retry a heating exercise from one explicit save point.

Run with --no-plots for a terminal demonstration or --live to watch the rewind.
The default displays only the accepted run after both attempts finish.
"""

import argparse
import copy

from esclab.simulate import Component, Model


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
    model.settings.timestep = 10.0
    model.settings.stop_time = 180.0
    model.settings.auto_postsim_calcs = False
    model.initialize()
    if show_plots:
        model.add_plotter(model.body.result, model.body.heater, show_live=show_live,
                          time_units='min', tab_title='Heating exercise',
                          y1label='Temperature (degC)', y2label='Heater power (W)')
    return model


def run_example(show_plots=True, show_live=False):
    model = create_model(show_plots, show_live)
    while model.time < 60.0:
        model.step()
    saved = model.checkpoint()

    model.body.heater = 4000.0
    while model.time < model.settings.stop_time:
        model.step()
    trial = copy.deepcopy(model.historian)  # Keep this branch before its lists are truncated.

    model.restore(saved)
    model.body.heater = 1000.0  # Apply the new conditions after restoring the baseline.
    while model.time < model.settings.stop_time:
        model.step()
    model.finalize()
    return model, trial


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--no-plots', action='store_true', help='Run without plot widgets.')
    parser.add_argument('--live', action='store_true', help='Display both attempts and the rewind live.')
    options = parser.parse_args()
    model, trial = run_example(not options.no_plots, options.live)
    name = model.body.result.name
    print(f'\nHigh-power trial: {trial[name][-1]:.2f} degC; accepted retry: {model.body.result.v:.2f} degC')
    if not options.no_plots:
        model.wait_for_plots()


if __name__ == '__main__':
    main()
