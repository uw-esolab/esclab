"""Checkpoint round trips, history branches, and validation before mutation."""

import copy

import numpy as np
import pytest

from esclab.plotting import OnlinePlotter
from esclab.simulate import Component, Model
from tests.test_checkpoint_capture import Source, make_model


class Reservoir(Component):
    initial = Component.Parameter(1.0)
    rate = Component.Input()
    stored = Component.State(0.0)
    result = Component.Output()

    def presim_setup(self):
        self.setup_calls = getattr(self, 'setup_calls', 0) + 1
        self.stored = self.initial

    def calculate(self):
        if self.model.is_converged:
            self.stored = self.result
        else:
            self.result = self.stored + self.rate * self.model.settings.timestep


def make_stateful_model(vector=False):
    model = Model()
    model.z_source = Source()
    model.a_reservoir = Reservoir()
    if vector:
        model.a_reservoir.initial = np.array([1.0, 2.0])
    model.settings.auto_postsim_calcs = False
    model.connect(model.z_source.signal, model.a_reservoir.rate, learn_rate=0.5, log_n_iter=3)
    return model


def run_steps(model, timesteps):
    for timestep in timesteps:
        model.settings.timestep = timestep
        model.step()


def assert_history_equal(actual, expected):
    assert actual.keys() == expected.keys()
    for name in expected:
        np.testing.assert_equal(actual[name], expected[name], err_msg=name)


@pytest.mark.parametrize('saved_steps', [0, 2])
@pytest.mark.parametrize('vector', [False, True])
def test_repeated_continuation_matches_uninterrupted_stateful_run(saved_steps, vector):
    timesteps = [0.5, 0.25, 1.0, 0.75, 0.5]
    baseline = make_stateful_model(vector)
    run_steps(baseline, timesteps)
    model = make_stateful_model(vector)
    run_steps(model, timesteps[:saved_steps])
    saved = model.checkpoint()
    originals = (model.settings, model.historian, model.a_reservoir.stored,
                 model.a_reservoir.rate.connection, *model.historian.values())

    for _ in range(2):
        model.z_source.gain = 99.0
        model.settings.max_iterations = 60
        connection = model.a_reservoir.rate.connection
        connection.learn_rate = 0.8
        connection.tol_abs = 0.01
        connection.tol_rel = 0.001
        connection.log_n_iter = 1
        run_steps(model, [2.0, 3.0])
        analysis = model._network_analysis
        wall_start = model._start_time_wall_clock
        assert model.restore(saved) is None
        assert model._network_analysis is analysis
        assert model._has_started_stepping
        assert model.plotters_initialized
        assert model._start_time_wall_clock == wall_start
        assert model._last_progress_step == -1
        assert model._last_progress_wall_clock == 0
        assert model._checkpoint_boundary
        assert model.is_first_step == (saved_steps == 0)
        assert connection.learn_rate == 0.5
        assert connection.log_n_iter == 3
        assert model.settings.max_iterations == 100
        current = (model.settings, model.historian, model.a_reservoir.stored,
                   model.a_reservoir.rate.connection, *model.historian.values())
        assert all(a is b for a, b in zip(originals, current))
        run_steps(model, timesteps[saved_steps:])
        assert_history_equal(model.historian, baseline.historian)
        np.testing.assert_equal(model.a_reservoir.stored.v, baseline.a_reservoir.stored.v)
        assert model.time == baseline.time
        assert model.a_reservoir.setup_calls == model.z_source.setup_calls == 1


def test_restore_freshly_copies_mutable_data_and_preserves_cross_category_aliases():
    model = make_model()
    shared = np.array([2.0, 4.0])
    model.z_source.memory = {'nested': [shared]}
    model.z_source.gain = shared
    model.z_source.free_input = shared
    model.a_sink.inlet.connection.source_last_value = shared
    model.settings.extension = {'shared': shared}
    model.last_network_solver_diagnostics = {'shared': shared}
    saved = model.checkpoint()
    shared[:] = -1

    model.restore(saved)
    first = model.z_source.memory['nested'][0]
    assert first is model.z_source.gain.v
    assert first is model.z_source.free_input.v
    assert first is model.settings.extension['shared']
    assert first is model.last_network_solver_diagnostics['shared']
    assert first is model.a_sink.inlet.connection.source_last_value
    assert not np.shares_memory(first, shared)
    first[:] = 9
    model.z_source.memory['nested'].append('trial')

    model.restore(saved)
    second = model.z_source.memory['nested'][0]
    np.testing.assert_equal(second, [2, 4])
    assert len(model.z_source.memory['nested']) == 1
    assert not np.shares_memory(second, first)
    np.testing.assert_equal(first, [9, 9])


def test_restore_settings_defaults_overrides_and_trial_only_data_in_place():
    class Settings(Model.Settings):
        timestep = 0.25
        extension = {'nested': [1]}

    model = Model()
    model.settings = Settings()
    model.settings.auto_postsim_calcs = False
    model.settings.stop_time = 10
    model.settings.saved_data = [2]
    private = model.settings._untracked = object()
    callback = model.settings.callback = lambda: None
    saved = model.checkpoint()
    settings = model.settings
    model.settings.timestep = 5
    model.settings.stop_time = 99
    model.settings.extension = {'nested': [9]}
    del model.settings.saved_data
    model.settings.trial_only = [9]
    model.restore(saved)

    assert model.settings is settings
    assert model.settings.timestep == 0.25
    assert model.settings.stop_time == 10
    assert model.settings.extension == {'nested': [1]}
    assert model.settings.saved_data == [2]
    assert not hasattr(model.settings, 'trial_only')
    assert model.settings._untracked is private
    assert model.settings.callback is callback


def test_restore_invalidates_only_later_checkpoints_and_never_revives_them():
    model = make_model()
    initial = model.checkpoint()
    model.step()
    first = model.checkpoint()
    model.z_source.gain = 3
    alternative = model.checkpoint()
    run_steps(model, [1, 1])
    later = model.checkpoint()

    model.restore(first)
    assert model.z_source.gain.v == 2
    model.restore(alternative)
    assert model.z_source.gain.v == 3
    run_steps(model, [1, 1, 1, 1])
    with pytest.raises(ValueError, match='invalidated'):
        model.restore(later)
    model.restore(first)
    model.restore(initial)
    with pytest.raises(ValueError, match='invalidated'):
        model.restore(first)
    with pytest.raises(ValueError, match='invalidated'):
        model.restore(alternative)


@pytest.mark.parametrize('invalid', [None, 1, object()])
def test_restore_requires_a_checkpoint_handle(invalid):
    model = make_model()
    with pytest.raises(TypeError, match='checkpoint handle'):
        model.restore(invalid)
    assert model.time == 0
    assert not any(model.historian.values())


def test_restore_rejects_foreign_and_unregistered_handles():
    model = make_model()
    saved = model.checkpoint()
    foreign = make_model().checkpoint()
    for invalid in (foreign, copy.copy(saved)):
        with pytest.raises(ValueError):
            model.restore(invalid)
    model.restore(saved)


@pytest.mark.parametrize('change', [
    'component', 'name', 'units', 'state', 'connection', 'source', 'solve_group',
    'history', 'settings', 'plot_source', 'port',
])
def test_layout_rejection_leaves_values_history_and_descendants_unchanged(change, monkeypatch):
    model = make_model()
    model.add_plotter(model.z_source.signal, show_live=False)
    saved = model.checkpoint()
    model.step()
    later = model.checkpoint()
    model.z_source.gain = 77
    before = copy.deepcopy(model.historian)
    original_port = model.z_source.gain
    if change == 'component':
        monkeypatch.setattr(model, 'z_source', Source())
    elif change == 'name':
        monkeypatch.setattr(model.a_sink.inlet, 'name', 'renamed')
    elif change == 'units':
        monkeypatch.setattr(model.a_sink.inlet, 'units', 'changed')
    elif change == 'state':
        monkeypatch.setattr(model.a_sink, 'late', Component.State(1), raising=False)
    elif change == 'connection':
        monkeypatch.setattr(model.a_sink.inlet, 'connection', copy.copy(model.a_sink.inlet.connection))
    elif change == 'source':
        monkeypatch.setattr(model.a_sink.inlet.connection, 'source', model.a_sink.result)
    elif change == 'solve_group':
        monkeypatch.setattr(model.a_sink.inlet.connection, 'solve_group', 'changed')
    elif change == 'history':
        monkeypatch.setitem(model.historian, 'time', list(model.historian['time']))
    elif change == 'settings':
        monkeypatch.setattr(model, 'settings', Model.Settings())
    elif change == 'plot_source':
        monkeypatch.setattr(model._plotters[0], 'y1_items', [model.a_sink.result])
    else:
        object.__setattr__(model.z_source, 'gain', Component.Parameter(77))

    with pytest.raises(RuntimeError, match='layout'):
        model.restore(saved)
    assert model.time == 1
    assert_history_equal(model.historian, before)
    assert original_port.v == 77
    assert model._active_operation is None
    if change == 'name':
        assert model.a_sink.inlet.name == 'renamed'
    monkeypatch.undo()
    if change == 'port':
        object.__setattr__(model.z_source, 'gain', original_port)
    model.restore(later)  # A rejected restore must not invalidate this descendant.
    assert model.z_source.gain.v == 2


def test_copy_failure_leaves_live_values_history_and_handle_validity_unchanged():
    model = make_model()
    blocked = False

    class CopyGate:
        def __deepcopy__(self, memo):
            if blocked:
                raise ValueError('copy blocked')
            return CopyGate()

    model.z_source.memory = CopyGate()
    saved = model.checkpoint()
    run_steps(model, [1, 1])
    later = model.checkpoint()
    model.z_source.memory = 'trial'
    model.settings.trial_only = True
    before = copy.deepcopy(model.historian)
    blocked = True
    with pytest.raises(RuntimeError, match='restore source.memory') as error:
        model.restore(saved)
    assert isinstance(error.value.__cause__, ValueError)
    assert model.time == 2
    assert model.z_source.memory.v == 'trial'
    assert model.settings.trial_only
    assert_history_equal(model.historian, before)
    assert model._active_operation is None
    blocked = False
    model.restore(later)


@pytest.mark.parametrize('prefix', ['history', 'plot'])
def test_restore_rejects_missing_retained_prefix_before_mutation(prefix):
    model = make_model()
    model.add_plotter(model.z_source.signal, show_live=False)
    model.step()
    saved = model.checkpoint()
    model.step()
    if prefix == 'history':
        model.historian['time'].clear()
    else:
        model._plotters[0]._fill_idx = 0
    before = copy.deepcopy(model.historian)
    with pytest.raises(RuntimeError, match='prefix.*missing'):
        model.restore(saved)
    assert model.time == 2
    assert_history_equal(model.historian, before)


@pytest.mark.parametrize('phase', ['calculate', 'commit', 'plot'])
def test_restore_recovers_interrupted_steps_including_partial_histories(phase, monkeypatch):
    model = make_stateful_model()
    model.add_plotter(model.a_reservoir.result, show_live=False)
    model.step()
    saved = model.checkpoint()
    expected = copy.deepcopy(model.historian)
    stored = model.a_reservoir.stored.copy()

    def fail(*args, **kwargs):
        raise ValueError('interrupted step')

    if phase == 'plot':
        monkeypatch.setattr(model._plotters[0], 'log_step', fail)
    else:
        original = model.a_reservoir.calculate

        def calculate():
            if phase == 'calculate' or model.is_converged:
                fail()
            original()
        monkeypatch.setattr(model.a_reservoir, 'calculate', calculate)
    with pytest.raises(ValueError, match='interrupted step'):
        model.step()
    assert not model._checkpoint_boundary
    monkeypatch.undo()
    model.restore(saved)
    assert model._checkpoint_boundary
    assert_history_equal(model.historian, expected)
    np.testing.assert_equal(model.a_reservoir.stored.v, stored)
    model.step()
    model.checkpoint()
    assert model.historian['time'] == [0, 1]


def test_deferred_buffers_and_statistics_list_references_rewind_in_place():
    model = make_stateful_model(vector=True)
    model.add_plotter(model.a_reservoir.result, show_live=False)
    model.add_plotter_simstats(show_live=False)
    run_steps(model, [0.5, 0.25])
    saved = model.checkpoint()
    buffers = [plotter.x_data for plotter in model._plotters]
    series = dict(model.historian)
    expected = copy.deepcopy(model.historian)
    run_steps(model, [2, 3])
    model.restore(saved)
    assert_history_equal(model.historian, expected)
    for name, history in series.items():
        assert model.historian[name] is history
    for plotter, buffer in zip(model._plotters, buffers):
        assert plotter.x_data is buffer
        assert plotter._fill_idx == 2
        assert plotter.current_step == 1
        assert plotter._timestep == 0.5
        assert not hasattr(plotter, 'win')
    stats = model._plotters[1]
    assert stats.y1_items[0]._series is model.historian['timestep']
    assert stats.y2_items[0]._series is model.historian['iterations']
    model.step()
    np.testing.assert_equal(model._plotters[0].x_data[:3], [0, 0.5, 0.75])
    np.testing.assert_equal(stats.y1_data[0][:3], [0.5, 0.25, 0.25])


def test_initial_restore_keeps_prepared_plot_buffers_and_restarts_at_zero():
    model = make_model()
    model.add_plotter(model.z_source.signal, show_live=False)
    saved = model.checkpoint()
    run_steps(model, [1, 1, 1])
    plotter = model._plotters[0]
    buffer = plotter.x_data
    model.restore(saved)

    assert model.is_first_step
    assert model._has_started_stepping
    assert model.plotters_initialized
    assert plotter._fill_idx == 0
    assert plotter.current_step == -1
    assert not any(model.historian.values())
    model.step()
    assert plotter.x_data is buffer
    assert plotter._fill_idx == 1
    assert plotter.current_step == 0
    assert plotter.x_data[0] == 0
    assert model.historian['time'] == [0]


@pytest.mark.parametrize('live', [True, False])
def test_built_plot_widgets_restore_without_rebuilding(live):
    model = make_model()
    model.add_plotter(model.z_source.signal, show_live=live)
    plotter = model._plotters[0]
    try:
        saved = model.checkpoint()
        model.step()
        if not live:
            plotter._finalize()
        widget = plotter.win
        model.restore(saved)
        assert plotter.win is widget
        assert model.time == 0
        assert plotter._fill_idx == 0
        assert not any(model.historian.values())
        assert plotter.y1_lines[0].xData is None or plotter.y1_lines[0].xData.size == 0
    finally:
        if hasattr(plotter, 'win'):
            OnlinePlotter.tab_widget.removeTab(OnlinePlotter.tab_widget.indexOf(plotter.win))
            OnlinePlotter.instances.remove(plotter)
            plotter._tip_label.close()
            plotter.win.close()


def test_restore_and_simulation_calls_are_rejected_during_copy_hooks():
    model = make_model()

    class CopyHook:
        def __deepcopy__(self, memo):
            for call in (lambda: model.restore(None), model.checkpoint, model.step,
                         model.initialize, model.finalize):
                with pytest.raises(RuntimeError, match='during'):
                    call()
            return CopyHook()

    model.z_source.memory = CopyHook()
    saved = model.checkpoint()
    model.restore(saved)
    assert model.time == 0
    assert model._active_operation is None


@pytest.mark.parametrize('phase', ['initialize', 'calculate', 'ui', 'finalize'])
def test_restore_is_rejected_during_active_model_calls(phase, monkeypatch):
    model = make_model()
    saved = model.checkpoint()
    called = []

    def attempt(*args, **kwargs):
        with pytest.raises(RuntimeError, match='during'):
            model.restore(saved)
        called.append(True)

    if phase == 'initialize':
        model = Model()
        model.source = Source()
        model.source.presim_setup = attempt
        model.initialize()
    elif phase == 'calculate':
        monkeypatch.setattr(model.z_source, 'calculate', attempt)
        model.step()
    elif phase == 'ui':
        monkeypatch.setattr(OnlinePlotter, 'process_ui_events', attempt)
        model.step()
    else:
        model.step()
        monkeypatch.setattr(model.z_source, 'postsim_calcs', attempt)
        model.finalize()
    assert called
    assert model._active_operation is None


@pytest.mark.parametrize('completion', ['manual', 'automatic', 'failed'])
def test_restore_cannot_reopen_finalized_models(completion):
    model = make_model()
    saved = model.checkpoint()
    if completion == 'automatic':
        model.settings.stop_time = 1
        model.settings.auto_postsim_calcs = True
    model.step()
    if completion == 'failed':
        def fail():
            raise ValueError('postsim failed')
        model.z_source.postsim_calcs = fail
        with pytest.raises(ValueError, match='postsim failed'):
            model.finalize()
    elif completion == 'manual':
        model.finalize()
    with pytest.raises(RuntimeError, match='after finalization'):
        model.restore(saved)


def test_restore_replays_a_model_owned_random_generator():
    class NoisySource(Source):
        def presim_setup(self):
            super().presim_setup()
            self.rng = Component.State(np.random.default_rng(123))

        def calculate(self):
            if self.model.is_first_iteration:
                self.draw = self.rng.v.normal()
            self.signal = self.draw

    model = Model()
    model.source = NoisySource()
    model.settings.auto_postsim_calcs = False
    run_steps(model, [1, 1])
    saved = model.checkpoint()
    run_steps(model, [1, 1, 1])
    expected = copy.deepcopy(model.historian)
    model.restore(saved)
    run_steps(model, [1, 1, 1])
    assert_history_equal(model.historian, expected)


def test_restore_preserves_coupled_solver_continuation_and_prepared_network():
    class CoupledMemory(Component):
        inlet = Component.Input()
        result = Component.Output()
        memory = Component.State(0.0)

        def calculate(self):
            if self.coupled_eqs is not None:
                self.coupled_eqs.add_equation({self.result: 0.5}, rhs=float(self.memory) + 1)
            elif self.model.is_converged:
                self.memory = self.result

    model = Model()
    model.component = CoupledMemory()
    model.settings.auto_postsim_calcs = False
    model.settings.learn_rate = 0.5
    model.connect(model.component.result, model.component.inlet, solve_group='loop', log_n_iter=3)
    run_steps(model, [1, 1])
    saved = model.checkpoint()
    analysis = model._network_analysis
    run_steps(model, [1, 1])
    expected = copy.deepcopy(model.historian)
    model.restore(saved)
    assert model._network_analysis is analysis
    run_steps(model, [1, 1])
    assert_history_equal(model.historian, expected)
