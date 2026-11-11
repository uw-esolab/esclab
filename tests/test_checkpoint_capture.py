"""Explicit save-point capture; restoration is a later implementation stage."""

import gc
import weakref

import numpy as np
import pytest

from esclab.plotting import OnlinePlotter
from esclab.simulate import Component, Model


class Source(Component):
    signal = Component.Output()
    gain = Component.Parameter(2.0, units='W')
    free_input = Component.Input(3.0)
    memory = Component.State({'values': [np.array([1.0, 2.0])]})

    def presim_setup(self):
        self.setup_calls = getattr(self, 'setup_calls', 0) + 1
        self.setup_state = Component.State(None)
        self.signal = 0.0

    def calculate(self):
        self.signal = self.free_input + self.gain * self.model.time


class Sink(Component):
    inlet = Component.Input()
    result = Component.Output()
    accepted = Component.State(0.0)

    def calculate(self):
        if self.model.is_converged:
            self.accepted = self.result
        else:
            self.result = 2 * self.inlet


def make_model():
    model = Model()
    # Attribute order initially disagrees with the connected execution order.
    model.a_sink = Sink()
    model.a_sink.name = 'sink'
    model.z_source = Source()
    model.z_source.name = 'source'
    model.settings.auto_postsim_calcs = False
    model.connect(model.z_source.signal, model.a_sink.inlet, learn_rate=0.5, log_n_iter=2)
    return model


def captured_value(saved, item):
    return next(
        value for original, value in zip(saved._layout['items'], saved._values['items'])
        if original is item
    )


def test_checkpoint_lazily_initializes_and_captures_initial_boundary():
    model = Model()
    model.source = Source()
    model.settings.start_time = 11
    saved = model.checkpoint()

    assert model.is_initialized
    assert model.source.setup_calls == 1
    assert not model._has_started_stepping
    assert not model.plotters_initialized
    assert saved._owner is model
    assert saved in model._checkpoints
    assert saved._values['model']['time'] == 11
    assert saved._values['model']['_step_count'] == 0
    assert saved._values['model']['iteration'] == -1
    assert saved._values['model']['is_first_step']
    assert captured_value(saved, model.source.setup_state) is None
    assert all(length == 0 for _, _, length in saved._layout['series'])

    another = model.checkpoint()
    assert another is not saved
    assert model.source.setup_calls == 1
    assert model._active_operation is None


def test_capture_includes_all_value_types_and_uses_common_naming():
    model = make_model()
    model.z_source.late = Component.State({'count': 3})
    model.z_source.get_states()
    assert model.z_source.late.name == ''

    saved = model.checkpoint()
    assert model.z_source.late.name == 'source.late'
    assert model.z_source.gain.name == 'source.gain'
    assert captured_value(saved, model.z_source.late) == {'count': 3}
    assert captured_value(saved, model.z_source.gain) == 2
    assert captured_value(saved, model.z_source.free_input) == 3
    assert captured_value(saved, model.z_source.signal) == 0
    assert captured_value(saved, model.a_sink.inlet) == 1
    assert captured_value(saved, model.a_sink.accepted) == 0
    assert len(saved._layout['items']) == 9
    assert 'source.gain' not in model.historian
    assert 'source.late' not in model.historian


def test_mutable_capture_is_independent_and_preserves_aliases_across_categories():
    model = make_model()
    shared = np.array([2.0, 4.0])
    model.z_source.memory = {'nested': [shared]}
    model.z_source.gain = shared
    model.z_source.free_input = shared
    model.settings.custom = {'shared': shared}
    model.last_network_solver_diagnostics = {'shared': shared}
    model.a_sink.inlet.connection.source_last_value = shared

    first = model.checkpoint()
    saved_array = captured_value(first, model.z_source.memory)['nested'][0]
    assert saved_array is captured_value(first, model.z_source.gain)
    assert saved_array is captured_value(first, model.z_source.free_input)
    assert saved_array is first._values['settings']['custom']['shared']
    assert saved_array is first._values['model']['last_network_solver_diagnostics']['shared']
    assert saved_array is first._values['connections'][0]['source_last_value']
    assert not np.shares_memory(saved_array, shared)

    shared[:] = 9
    model.z_source.memory['nested'].append('new')
    np.testing.assert_array_equal(saved_array, [2, 4])
    assert len(captured_value(first, model.z_source.memory)['nested']) == 1

    second = model.checkpoint()
    second_array = captured_value(second, model.z_source.memory)['nested'][0]
    assert not np.shares_memory(saved_array, second_array)
    second_array[:] = 7
    np.testing.assert_array_equal(saved_array, [2, 4])
    np.testing.assert_array_equal(shared, [9, 9])


def test_effective_settings_include_inherited_defaults_and_instance_overrides():
    class Settings(Model.Settings):
        timestep = 0.25
        extension = {'values': [1]}

        def helper(self):
            pass

    model = Model()
    model.settings = Settings()
    model.settings.stop_time = 6
    model.settings.instance_data = [2]
    assert 'timestep' not in vars(model.settings)

    saved = model.checkpoint()
    settings = saved._values['settings']
    assert saved._layout['settings'] is model.settings
    assert settings['timestep'] == 0.25
    assert settings['start_time'] == 0
    assert settings['stop_time'] == 6
    assert settings['max_iterations'] == 100
    assert settings['auto_postsim_calcs'] is True
    assert 'helper' not in settings
    assert not any(name.startswith('_') for name in settings)

    model.settings.extension['values'].append(9)
    model.settings.instance_data.append(9)
    model.settings.global_plotter_args['show_live'] = False
    assert settings['extension'] == {'values': [1]}
    assert settings['instance_data'] == [2]
    assert settings['global_plotter_args'] == {}


def test_tracked_random_generator_is_copied_without_changing_global_randomness():
    model = make_model()
    model.z_source.rng = Component.State(np.random.default_rng(123))
    global_before = np.random.get_state()
    saved = model.checkpoint()
    copied_rng = captured_value(saved, model.z_source.rng)
    global_after = np.random.get_state()

    assert copied_rng is not model.z_source.rng.v
    np.testing.assert_array_equal(copied_rng.normal(size=4), model.z_source.rng.v.normal(size=4))
    model.z_source.rng.v.normal(size=10)
    np.testing.assert_array_equal(copied_rng.normal(size=4), np.random.default_rng(123).normal(size=8)[4:])
    assert global_before[0] == global_after[0]
    np.testing.assert_array_equal(global_before[1], global_after[1])
    assert global_before[2:] == global_after[2:]


def test_completed_variable_steps_capture_clock_flags_connections_and_diagnostics():
    model = make_model()
    model.settings.timestep = 0.5
    model.step()
    model.settings.timestep = 0.25
    model.step()
    model._network_solver_warned = True
    model._network_solver_reported_issues.add(('example', 'issue'))
    model.last_network_solver_diagnostics = {'matrix': np.eye(2)}
    connection = model.a_sink.inlet.connection

    saved = model.checkpoint()
    flags = saved._values['model']
    assert flags['time'] == 0.75
    assert flags['_step_count'] == 2
    assert flags['iteration'] == model.iteration
    assert not flags['is_first_step']
    assert not flags['is_first_iteration']
    assert flags['is_converged']
    assert flags['_network_solver_warned']
    assert flags['_network_solver_reported_issues'] == {('example', 'issue')}
    assert saved._values['settings']['timestep'] == 0.25
    assert captured_value(saved, model.a_sink.accepted) == model.a_sink.result.v
    assert saved._layout['connections'][0] is connection

    numerical = saved._values['connections'][0]
    assert numerical['source_last_value'] == connection.source_last_value
    assert numerical['is_converged'] == connection.is_converged
    assert numerical['err_abs'] == connection.err_abs
    assert numerical['err_rel'] == connection.err_rel
    assert numerical['n_iter'] == connection.n_iter
    assert numerical['has_step_history']
    assert numerical['last_step_is_converged'] == connection.last_step_is_converged
    assert numerical['last_step_n_iter'] == connection.last_step_n_iter
    assert numerical['last_step_err_abs'] == connection.last_step_err_abs
    assert numerical['last_step_err_rel'] == connection.last_step_err_rel
    assert numerical['tol_rel'] == connection.tol_rel
    assert numerical['tol_abs'] == connection.tol_abs
    assert numerical['learn_rate'] == 0.5
    assert numerical['log_n_iter'] == 2
    np.testing.assert_array_equal(numerical['iter_log'], connection.iter_log)
    assert not np.shares_memory(numerical['iter_log'], connection.iter_log)

    connection.iter_log[:] = -1
    model.last_network_solver_diagnostics['matrix'][:] = -1
    model._network_solver_reported_issues.clear()
    assert not np.all(numerical['iter_log'] == -1)
    np.testing.assert_array_equal(flags['last_network_solver_diagnostics']['matrix'], np.eye(2))
    assert flags['_network_solver_reported_issues'] == {('example', 'issue')}


def test_layout_retains_framework_and_history_references_and_independent_plot_positions():
    model = make_model()
    model.add_plotter(model.z_source.signal, show_live=False)
    initial = model.checkpoint()
    model.step()
    # A plotter assembled before this checkpoint may have less history.
    model.add_plotter_simstats(show_live=False)
    saved = model.checkpoint()

    assert saved._layout['historian'] is model.historian
    for name, series, length in saved._layout['series']:
        assert series is model.historian[name]
        assert length == 1
    assert saved._layout['plotters'][0] == (model._plotters[0], 1, 0, 1.0)
    assert saved._layout['plotters'][1] == (model._plotters[1], 0, -1, 1.0)
    assert not hasattr(model._plotters[0], 'win')
    assert not hasattr(model._plotters[1], 'win')
    assert initial._layout['series'][0][2] == 0
    assert len(initial._layout['series'][0][1]) == 1
    assert model.z_source.setup_calls == 1


def test_layout_signature_survives_execution_reordering_and_detects_source_changes():
    model = make_model()
    model.add_plotter(model.z_source.signal, show_live=False)
    before = model.checkpoint()
    original_order = tuple(model._components)
    model.step()
    after = model.checkpoint()
    assert tuple(model._components) != original_order
    assert before._layout['signature'] == after._layout['signature']

    model._plotters[0].y1_items[0] = model.a_sink.result
    changed = model.checkpoint()
    assert changed._layout['signature']['plotters'] != after._layout['signature']['plotters']
    assert before._layout['items'][0] is after._layout['items'][0]


def test_only_explicit_handles_are_retained_and_discarded_handles_can_be_collected():
    model = make_model()
    model.step()
    assert not model._checkpoints
    saved = model.checkpoint()
    reference = weakref.ref(saved)
    assert len(model._checkpoints) == 1
    del saved
    gc.collect()
    assert reference() is None
    assert not model._checkpoints


class Uncopyable:
    def __deepcopy__(self, memo):
        raise ValueError('copy failure')


@pytest.mark.parametrize('location,label', [
    ('state', 'source.memory'),
    ('parameter', 'source.gain'),
    ('input', 'source.free_input'),
    ('output', 'source.signal'),
    ('setting', 'settings.extension'),
    ('connection', 'connection from source.signal.iter_log'),
    ('diagnostic', 'model.last_network_solver_diagnostics'),
])
def test_copy_errors_identify_the_value_and_do_not_register_partial_handles(location, label):
    model = make_model()
    existing = model.checkpoint()
    broken = {'nested': Uncopyable()}
    if location == 'state':
        model.z_source.memory = broken
    elif location == 'parameter':
        model.z_source.gain = broken
    elif location == 'input':
        model.z_source.free_input = broken
    elif location == 'output':
        model.z_source.signal = broken
    elif location == 'setting':
        model.settings.extension = broken
    elif location == 'connection':
        model.a_sink.inlet.connection.iter_log = broken
    else:
        model.last_network_solver_diagnostics = broken

    with pytest.raises(RuntimeError, match=label) as error:
        model.checkpoint()
    assert isinstance(error.value.__cause__, ValueError)
    assert str(error.value.__cause__) == 'copy failure'
    assert model._active_operation is None
    assert model._checkpoint_boundary
    assert list(model._checkpoints) == [existing]
    assert all(not series for series in model.historian.values())


def test_untracked_members_are_not_copied():
    model = make_model()
    model.ordinary_memory = Uncopyable()
    model.z_source.ordinary_memory = Uncopyable()
    saved = model.checkpoint()
    assert len(saved._layout['items']) == 8


@pytest.mark.parametrize('reference', ['model', 'component', 'port', 'connection', 'plotter'])
def test_tracked_payload_cannot_copy_live_framework_objects(reference):
    model = make_model()
    model.add_plotter(model.z_source.signal, show_live=False)
    objects = {
        'model': model,
        'component': model.z_source,
        'port': model.z_source.signal,
        'connection': model.a_sink.inlet.connection,
        'plotter': model._plotters[0],
    }
    model.z_source.memory = {'nested': [objects[reference]]}
    with pytest.raises(RuntimeError, match='source.memory') as error:
        model.checkpoint()
    assert isinstance(error.value.__cause__, TypeError)
    assert not model._checkpoints


@pytest.mark.parametrize('hook', ['presim_setup', 'calculate', 'postsim_calcs'])
def test_capture_is_rejected_inside_component_hooks(hook):
    model = make_model()
    seen = []

    def attempt():
        with pytest.raises(RuntimeError, match='during'):
            model.checkpoint()
        seen.append(model._active_operation)

    if hook == 'presim_setup':
        model = Model()
        model.source = Source()
        model.source.presim_setup = attempt
        model.checkpoint()
        assert seen == ['initialize']
    elif hook == 'calculate':
        model.z_source.calculate = attempt
        model.step()
        assert seen and set(seen) == {'step'}
    else:
        model.z_source.postsim_calcs = attempt
        model.step()
        model.finalize()
        assert seen == ['finalize']
    assert model._active_operation is None


def test_capture_is_rejected_from_ui_processing(monkeypatch):
    model = make_model()
    calls = []

    def process_events():
        with pytest.raises(RuntimeError, match='during step'):
            model.checkpoint()
        calls.append(True)

    monkeypatch.setattr(OnlinePlotter, 'process_ui_events', process_events)
    model.step()
    assert calls == [True]
    model.checkpoint()


def test_capture_cannot_reenter_or_advance_simulation_from_a_copy_method():
    model = make_model()

    class CheckDuringCopy:
        def __deepcopy__(self, memo):
            with pytest.raises(RuntimeError, match='during checkpoint'):
                model.checkpoint()
            with pytest.raises(RuntimeError, match='during checkpoint'):
                model.step()
            return 'copied'

    model.z_source.memory = CheckDuringCopy()
    saved = model.checkpoint()
    assert captured_value(saved, model.z_source.memory) == 'copied'
    assert model._step_count == 0


@pytest.mark.parametrize('operation', ['initialize', 'step', 'commit', 'plot'])
def test_interrupted_calls_do_not_allow_capture(operation):
    model = Model()
    model.source = Source()

    def fail(*args, **kwargs):
        raise ValueError('calculation failed')

    if operation == 'initialize':
        model.source.presim_setup = fail
        with pytest.raises(ValueError, match='calculation failed'):
            model.initialize()
    else:
        if operation == 'plot':
            model.add_plotter(model.source.signal, show_live=False)
        saved = model.checkpoint()
        if operation == 'commit':
            def fail_at_commit():
                if model.is_converged:
                    fail()
                model.source.signal = 0.0
            model.source.calculate = fail_at_commit
        elif operation == 'plot':
            model._plotters[0].log_step = fail
        else:
            model.source.calculate = fail
        with pytest.raises(ValueError, match='calculation failed'):
            model.step()
        if operation == 'plot':
            # Counts alone cannot detect this interrupted boundary.
            assert all(len(series) == model._step_count == 1 for series in model.historian.values())
            assert model.time == 0
        model.initialize()  # An initialization no-op must not clear the failed boundary.
        assert saved in model._checkpoints

    assert model._active_operation is None
    with pytest.raises(RuntimeError, match='interrupted'):
        model.checkpoint()


@pytest.mark.parametrize('completion', ['manual', 'automatic', 'failed'])
def test_capture_is_rejected_after_finalization_starts(completion):
    model = make_model()
    if completion == 'automatic':
        model.settings.auto_postsim_calcs = True
        model.settings.stop_time = 1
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
        model.checkpoint()


@pytest.mark.parametrize('inconsistent', ['components', 'history', 'plotter'])
def test_capture_rejects_inconsistent_layout_or_record_counts(inconsistent):
    model = make_model()
    if inconsistent == 'components':
        model.extra = Source()
    elif inconsistent == 'history':
        model.historian['time'].append(1)
    else:
        model.add_plotter(model.z_source.signal, show_live=False)
        model._plotters[0]._fill_idx = model._plotters[0]._capacity + 1

    with pytest.raises(RuntimeError, match='Cannot checkpoint'):
        model.checkpoint()
    assert model._active_operation is None
    assert not model._checkpoints
