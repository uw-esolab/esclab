"""Lifecycle gaps found in the final rewind integration audit."""

import copy

import pytest

from esclab.plotting import OnlinePlotter
from esclab.simulate import Component, Model
from tests.test_checkpoint_capture import Source
from tests.test_checkpoint_restore import assert_history_equal, make_stateful_model, run_steps
from tests.test_simulation_finalization import make_model


@pytest.mark.parametrize('automatic', [False, True])
@pytest.mark.parametrize('max_iterations', [1, 100])
def test_retries_and_stop_time_changes_finalize_only_the_accepted_history(automatic, max_iterations):
    model = make_model()
    model.settings.auto_postsim_calcs = False
    model.settings.max_iterations = max_iterations
    model.step()
    saved = model.checkpoint()
    for _ in range(2):
        model.settings.stop_time = 5
        while model.time < model.settings.stop_time:
            model.step()
        assert model.events == []
        model.restore(saved)
        assert model.settings.stop_time == 2.5

    model.settings.stop_time = 4
    model.settings.auto_postsim_calcs = automatic
    while model.time < model.settings.stop_time:
        model.step()
    if not automatic:
        model.finalize()
    assert model.events == [('source', 4), ('sink', 4)]
    assert model.z_source.history_at_finalization == [1, 2, 3, 4]
    assert model.a_sink.history_at_finalization == [2, 4, 6, 8]
    model.finalize()
    assert len(model.events) == 2
    for operation in (model.step, model.checkpoint, lambda: model.restore(saved)):
        with pytest.raises(RuntimeError):
            operation()


def test_failed_finalization_after_a_retry_stays_terminal():
    model = make_model()
    model.settings.auto_postsim_calcs = False
    saved = model.checkpoint()
    run_steps(model, [1, 1])
    model.restore(saved)
    model.step()

    def fail():
        raise ValueError('postsim failure')

    model.a_sink.postsim_calcs = fail
    with pytest.raises(ValueError, match='postsim failure'):
        model.finalize()
    for operation in (model.step, model.checkpoint, model.finalize, lambda: model.restore(saved)):
        with pytest.raises(RuntimeError):
            operation()
    assert model.events == [('source', 1)]
    assert model._active_operation is None


@pytest.mark.parametrize('operation', ['step', 'initialize', 'finalize'])
@pytest.mark.parametrize('phase', ['setup', 'calculate', 'ui', 'postsim'])
def test_callbacks_cannot_reenter_simulation_operations(operation, phase, monkeypatch):
    model = make_model()
    model.settings.auto_postsim_calcs = False
    model.step()  # Finalize would otherwise be legal after this completed step.
    called = []
    original = None

    def attempt(*args, **kwargs):
        with pytest.raises(RuntimeError, match='during'):
            getattr(model, operation)()
        called.append(True)
        if original is not None:
            original()

    if phase == 'setup':
        model = Model()
        model.source = Source()
        original = model.source.presim_setup
        monkeypatch.setattr(model.source, 'presim_setup', attempt)
        model.initialize()
    elif phase == 'calculate':
        original = model.z_source.calculate
        monkeypatch.setattr(model.z_source, 'calculate', attempt)
        model.step()
    elif phase == 'ui':
        monkeypatch.setattr(OnlinePlotter, 'process_ui_events', attempt)
        model.step()
    else:
        original = model.z_source.postsim_calcs
        monkeypatch.setattr(model.z_source, 'postsim_calcs', attempt)
        model.finalize()
    assert called
    assert model._active_operation is None
    if phase != 'postsim':
        model.checkpoint()  # Rejected nested calls do not poison the outer boundary.


@pytest.mark.parametrize('failure', ['redraw', 'ui'])
def test_display_errors_leave_a_complete_restore_and_invalidated_descendants(failure, monkeypatch):
    model = make_stateful_model()
    model.add_plotter(model.a_reservoir.result, show_live=False)
    model.add_plotter_simstats(show_live=False)
    model.step()
    saved = model.checkpoint()
    expected = copy.deepcopy(model.historian)
    run_steps(model, [1, 1])
    descendant = model.checkpoint()

    def fail(*args, **kwargs):
        raise ValueError('display failure')

    with monkeypatch.context() as broken:
        if failure == 'redraw':
            broken.setattr(model._plotters[0], '_refresh_after_restore', fail)
        else:
            broken.setattr(OnlinePlotter, 'process_ui_events', fail)
        with pytest.raises(ValueError, match='display failure'):
            model.restore(saved)
        assert model.time == 1
        assert_history_equal(model.historian, expected)
        assert all(plotter._fill_idx == 1 for plotter in model._plotters)
        assert all(plotter.current_step == 0 for plotter in model._plotters)
        assert model._checkpoint_boundary
        assert model._active_operation is None
        with pytest.raises(ValueError, match='invalidated'):
            model.restore(descendant)
        model.checkpoint()
    model.restore(saved)
    model.step()
    assert model.historian['time'] == [0, 1]


def test_lazy_forward_only_run_still_initializes_and_finalizes_automatically():
    class Hooks(Component):
        result = Component.Output()

        def presim_setup(self):
            self.model.events.append('setup')

        def calculate(self):
            self.result = self.model.time + 1

        def postsim_calcs(self):
            self.model.events.append('final')

    model = Model()
    model.component = Hooks()
    model.events = []
    model.settings.stop_time = 1
    model.step()
    model.finalize()
    assert model.events == ['setup', 'final']
    assert model.historian['time'] == [0]
    assert model.historian[model.component.result.name] == [1]
