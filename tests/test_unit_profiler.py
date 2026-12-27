from itertools import count

import pandas as pd
import pytest

from esclab.simulate import Component, Model


def test_unit_profiler_dataframe(monkeypatch):
    class Unit(Component):
        inlet = Component.Input(0.)
        result = Component.Output()

        def presim_setup(self):
            self.result = 0.

        def calculate(self):
            if self.coupled_eqs is not None:
                self.coupled_eqs.add_equation({self.result: 1.}, rhs=1.)

    def build(enabled):
        model = Model()
        model.settings.profile_units = enabled
        model.settings.quiet = True
        model.settings.print_messages = False
        model.settings.auto_postsim_calcs = False
        model.settings.stop_time = 1
        model.a = Unit()
        model.b = Unit()
        model.connect(model.a.result, model.a.inlet, solve_group='a')
        model.connect(model.b.result, model.b.inlet, solve_group='b')
        return model

    clock = count(step=1000)
    monkeypatch.setattr('esclab.simulate.time.perf_counter_ns', lambda: next(clock))
    monkeypatch.setattr('esclab.simulate.OnlinePlotter.process_ui_events', lambda: None)
    baseline = build(False)
    baseline.step()
    baseline.finalize()
    assert baseline.profiler_results.empty

    model = build(True)
    saved = model.checkpoint()
    model.step()
    iterations = model.iteration + 1
    assert iterations >= 2
    snapshot = model.profiler_results
    assert isinstance(snapshot, pd.DataFrame)
    model.restore(saved)
    model.step()
    model.finalize()
    results = model.profiler_results
    model.finalize()  # Successful finalization must not dispatch hooks again.
    pd.testing.assert_frame_equal(model.profiler_results, results)
    assert model.historian == baseline.historian
    components = results[results.category == 'component']
    assert set(components.unit) == {model.a.name, model.b.name}
    expected = {
        ('presim_setup', 'not_applicable'): 1,
        ('calculate', 'first_iteration'): 2,
        ('calculate', 'subsequent_iterations'): 2 * (iterations - 1),
        ('calculate', 'final_pass'): 2,
        ('coupled_equations', 'first_iteration'): 2,
        ('coupled_equations', 'subsequent_iterations'): 2 * (iterations - 1),
        ('postsim_calcs', 'not_applicable'): 1,
    }
    for _, group in components.groupby('unit'):
        counts = group.set_index(['phase', 'stage']).calls.to_dict()
        assert counts == expected
    assert results.total_s.sum() == pytest.approx(results.calls.sum() * 1e-6)
    assert results.mean_us.tolist() == [1.] * len(results)
    assert results.percent_unit_time.sum() == pytest.approx(100.)
    assert results.percent_profiled_time.sum() == pytest.approx(100.)
    gui = results[results.category == 'gui'].iloc[0]
    assert gui.calls == 2
    assert pd.isna(gui.percent_unit_time)
    assert snapshot.calls.sum() < results.calls.sum()
    results.loc[:, 'calls'] = 0
    assert model.profiler_results.calls.sum() > 0

    class Plotter:
        _tab_title = 'Temperatures'
        y1label = ''

        def preallocate(self, **kwargs):
            pass

        def log_step(self, *args, **kwargs):
            self.logged = (args, kwargs)

    display = build(True)
    plotter = Plotter()
    stats = Plotter()
    stats._tab_title = 'Simulation stats'
    display._plotters.extend([plotter, stats])
    display.step()
    plotters = display.profiler_results.query('category == "plotter"')
    assert plotters.unit.tolist() == ['plotter', 'plotter']
    assert plotters.component_type.tolist() == ['Temperatures', 'Simulation stats']
    assert plotters.groupby('unit').calls.sum().to_dict() == {'plotter': 2}
    plotting = plotters.iloc[0]
    assert plotting.phase == 'log_step'
    assert plotting.calls == 1
    assert plotting.mean_us == 1.
    assert pd.isna(plotting.percent_unit_time)
    assert plotter.logged[1] == dict(timestep=display.settings.timestep,
                                   iteration_count=display.iteration + 1)
