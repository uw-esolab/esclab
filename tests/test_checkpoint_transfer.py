"""Detached checkpoints keep values and history independent of both models."""

from dataclasses import replace
import pickle

import numpy as np
import pytest

from tests.test_checkpoint_restore import assert_history_equal, make_stateful_model, run_steps


def test_transfer_rebuilds_order_and_preserves_rewind_and_branch_independence():
    source = make_stateful_model(vector=True)
    source.add_plotter(source.a_reservoir.result, show_live=False)
    run_steps(source, [0.25, 0.5])
    original = source.checkpoint()
    data = pickle.loads(pickle.dumps(source.export_checkpoint()))
    run_steps(source, [1., 1.5])
    for _ in range(2):
        target = make_stateful_model(vector=True)
        series = target.historian['time']
        connection = target.a_reservoir.rate.connection
        target.import_checkpoint(data)
        assert target.time == 0.75 and target.settings.timestep == 0.5
        assert target.historian['time'] is series and series == [0., 0.25]
        assert target._components == [target.z_source, target.a_reservoir]
        assert target._output_owner_by_id[id(connection.source)] is target.z_source
        assert not target._plotters
        assert target.a_reservoir.setup_calls == 1
        with pytest.raises(ValueError, match='another model'):
            target.restore(original)
        saved = target.checkpoint()
        for _ in range(2):
            run_steps(target, [1., 1.5])
            assert_history_equal(target.historian, source.historian)
            np.testing.assert_equal(target.a_reservoir.stored.v, source.a_reservoir.stored.v)
            np.testing.assert_equal(connection.iter_log, source.a_reservoir.rate.connection.iter_log)
            target.restore(saved)
        target.a_reservoir.stored.v[:] = -1
        target.historian[target.a_reservoir.result.name][0][:] = -1
    source.restore(original)


@pytest.mark.parametrize('change', ['version', 'history', 'count', 'layout', 'order', 'connections'])
def test_transfer_rejects_incompatible_payload_before_applying(change):
    source = make_stateful_model()
    source.step()
    data = source.export_checkpoint()
    target = make_stateful_model()
    if change == 'version':
        data = replace(data, version=2)
    elif change == 'history':
        data.historian['time'].clear()
    elif change == 'count':
        data.values['model']['_step_count'] += 1
    elif change == 'layout':
        target.a_reservoir.rate.connection.solve_group = 'changed'
    elif change == 'order':
        data = replace(data, order=data.order[::-1])
    else:
        data.values['connections'] = ()
    with pytest.raises(ValueError, match='checkpoint'):
        target.import_checkpoint(data)
    assert target.time == 0 and not any(target.historian.values())
    assert not target._has_started_stepping
    assert float(target.a_reservoir.stored) == 1.
    assert target._active_operation is None


def test_transfer_lifecycle_and_copy_aliases():
    source = make_stateful_model()
    with pytest.raises(RuntimeError, match='completed step'):
        source.export_checkpoint()
    source.step()
    shared = np.array([1., 2.])
    source.settings.extra = shared
    source.a_reservoir.stored = shared
    data = source.export_checkpoint()
    shared[:] = 0
    with pytest.raises(RuntimeError, match='fresh'):
        source.import_checkpoint(data)
    source.finalize()
    with pytest.raises(RuntimeError, match='finalization'):
        source.export_checkpoint()
    target = make_stateful_model()
    initial = target.checkpoint()
    with pytest.raises(RuntimeError, match='fresh'):
        target.import_checkpoint(data)
    target.restore(initial)
    target = make_stateful_model()
    target.import_checkpoint(data)
    assert target.settings.extra is target.a_reservoir.stored.v
    np.testing.assert_equal(target.settings.extra, [1., 2.])
