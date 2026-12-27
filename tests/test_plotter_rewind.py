"""Rewinding live, displayed-deferred, and unbuilt plot histories."""

import numpy as np
import pytest
from pyqtgraph.Qt import QtCore, QtGui, QtWidgets

from esclab.plotting import OnlinePlotter
from tests.test_checkpoint_restore import make_stateful_model, run_steps


@pytest.fixture
def plots():
    created = []
    yield created
    for plotter in created:
        if hasattr(plotter, 'win'):
            OnlinePlotter.tab_widget.removeTab(OnlinePlotter.tab_widget.indexOf(plotter.win))
            OnlinePlotter.instances.remove(plotter)
            plotter._tip_label.close()
            plotter.win.close()


def built_model(plots, live, vector_on_right=False, **options):
    model = make_stateful_model(vector=True)
    left, right = model.a_reservoir.result, model.z_source.signal
    if vector_on_right:
        left, right = right, left
    model.add_plotter(left, right, show_live=live, **options)
    plotter = model._plotters[0]
    plots.append(plotter)
    return model, plotter


def assert_empty(line):
    x, y = line.getData()
    assert x is None or len(x) == 0
    assert y is None or len(y) == 0


@pytest.mark.parametrize('live', [True, False])
@pytest.mark.parametrize('mode', ['fill_between', 'spaghetti', 'indices'])
@pytest.mark.parametrize('retained', [0, 3])
@pytest.mark.parametrize('vector_on_right', [False, True])
def test_array_modes_clear_and_redraw_both_axes_with_status_bars(live, mode, retained, vector_on_right, plots):
    model, plotter = built_model(
        plots, live, vector_on_right, time_units='hr', update_every=1000,
        array_config={'mode': mode, 'indices': [0, 1], 'show_mean': True},
    )
    initial = model.checkpoint()
    timesteps = [3600, 1800, 5400, 3600, 1800]
    run_steps(model, timesteps[:3])
    middle = model.checkpoint()
    run_steps(model, timesteps[3:])
    if not live:
        plotter._finalize()
    plotter._fit_to_full_data()  # Render the discarded future despite update_every.
    buffers = (plotter.x_data, plotter.y1_data[0], plotter.y2_data[0])
    capacity = plotter._capacity
    shapes = list(plotter._signal_shapes)
    array_index = 1 if vector_on_right else 0
    mean = (plotter.y2_lines if vector_on_right else plotter.y1_lines)[0]
    scalar = (plotter.y1_lines if vector_on_right else plotter.y2_lines)[0]
    members, bounds = plotter._array_artists[array_index]
    legend = plotter.legend_y2 if vector_on_right else plotter.legend_y1
    legend_count = len(legend.items)
    plotter._tooltip_last_idx = 4
    plotter._tip_label.setText('discarded future')
    plotter._tip_label.show()
    plotter._tooltip_vline.show()

    model.restore(initial if retained == 0 else middle)
    assert plotter._fill_idx == retained
    assert plotter.current_step == retained - 1
    assert plotter._capacity == capacity
    assert plotter._signal_shapes == shapes
    assert all(a is b for a, b in zip(buffers, (plotter.x_data, plotter.y1_data[0], plotter.y2_data[0])))
    assert plotter._tooltip_last_idx == -1
    assert not plotter._tip_label.isVisible()
    assert not plotter._tooltip_vline.isVisible()
    assert len(legend.items) == legend_count
    assert plotter._array_artists[array_index][0] is members
    if retained:
        times = np.asarray(model.historian['time']) / 3600
        values = np.asarray(model.historian[model.a_reservoir.result.name])
        np.testing.assert_allclose(mean.xData, times)
        np.testing.assert_allclose(mean.yData, values.mean(axis=1))
        np.testing.assert_allclose(scalar.yData, model.historian[model.z_source.signal.name])
        for member, line in members:
            np.testing.assert_allclose(line.yData, values[:, member])
        if bounds is not None:
            expected = np.percentile(values, plotter.array_config[array_index]['percentiles'], axis=1)
            np.testing.assert_allclose(bounds[0].yData, expected[0])
            np.testing.assert_allclose(bounds[1].yData, expected[1])
        widths = np.asarray(model.historian['timestep']) / 3600
        np.testing.assert_allclose(plotter._iter_bar_item.opts['x0'], times - widths / 2)
        np.testing.assert_allclose(plotter._iter_bar_item.opts['x1'], times + widths / 2)
    else:
        for line in plotter.y1_lines + plotter.y2_lines + [line for _, line in members]:
            assert_empty(line)
        if bounds is not None:
            assert_empty(bounds[0])
            assert_empty(bounds[1])
            assert bounds[2].path().isEmpty()
        assert plotter._conv_bar_item is None
        assert plotter._iter_bar_item is None

    # New samples overwrite the discarded tail using the same artists/buffers.
    model.step()
    plotter._fit_to_full_data()
    assert plotter._fill_idx == retained + 1
    np.testing.assert_allclose(mean.xData, np.asarray(model.historian['time']) / 3600)
    np.testing.assert_allclose(mean.yData, np.asarray(model.historian[model.a_reservoir.result.name]).mean(axis=1))
    assert len(legend.items) == legend_count


@pytest.mark.parametrize('live', [True, False])
def test_follow_moves_back_and_tooltips_recompute_after_repeated_restore(live, plots):
    model, plotter = built_model(plots, live, nmax_points=2, time_units='min')
    run_steps(model, [60, 60, 60])
    saved = model.checkpoint()
    for _ in range(2):
        run_steps(model, [60, 60, 60])
        if not hasattr(plotter, 'win'):
            plotter._finalize()
        plotter._auto_follow = True
        model.restore(saved)
        low, high = plotter.ax1.viewRange()[0]
        assert 0 < low < 1 < 2 < high < 3
        plotter._plot_tooltip_enabled = True
        y_center = sum(plotter.ax1.viewRange()[1]) / 2
        position = plotter.ax1.vb.mapViewToScene(QtCore.QPointF(2, y_center))
        plotter._on_strip_mouse_move((position,))
        assert plotter._tooltip_last_idx == 2
        document = QtGui.QTextDocument()
        document.setHtml(plotter._tip_label.text())
        assert document.toPlainText().startswith('time || 2 min')
        assert plotter._tooltip_vline.value() == pytest.approx(2)


@pytest.mark.parametrize('live', [True, False])
def test_manual_view_and_hidden_traces_survive_restore(live, plots):
    model, plotter = built_model(plots, live)
    run_steps(model, [1, 1])
    saved = model.checkpoint()
    run_steps(model, [1, 1, 1])
    if not live:
        plotter._finalize()
    plotter._auto_follow = False
    plotter.ax1.setXRange(10, 20, padding=0)
    plotter.ax1.setYRange(-10, 10, padding=0)
    plotter.y1_lines[0].setVisible(False)
    members, bounds = plotter._array_artists[0]
    bounds[2].setVisible(False)
    before = plotter.ax1.viewRange()
    model.restore(saved)
    np.testing.assert_allclose(plotter.ax1.viewRange(), before)
    assert not plotter._auto_follow
    assert not plotter.y1_lines[0].isVisible()
    assert not bounds[2].isVisible()
    assert plotter._array_artists[0][0] is members


def test_unbuilt_deferred_plots_stay_unbuilt_until_display(plots, monkeypatch):
    model, plotter = built_model(plots, False, time_units='hr')
    run_steps(model, [3600, 1800])
    saved = model.checkpoint()
    run_steps(model, [1800, 3600])
    with monkeypatch.context() as guarded:
        guarded.setattr(plotter, '_build_widgets', lambda: pytest.fail('restore built deferred widgets'))
        model.restore(saved)
    assert not hasattr(plotter, 'win')
    assert plotter._fill_idx == 2
    model.step()
    plotter._finalize()
    np.testing.assert_allclose(plotter.y1_lines[0].xData, [0, 1, 1.5])
    widget = plotter.win
    artists = plotter._array_artists[0]
    plotter._finalize()
    assert plotter.win is widget
    assert plotter._array_artists[0] is artists
    np.testing.assert_allclose(plotter.y1_lines[0].xData, [0, 1, 1.5])


def test_multiple_plotters_keep_independent_units_and_rewind_statistics(plots):
    model, minutes = built_model(plots, True, time_units='min', update_every=100)
    model.add_plotter_simstats(show_live=False, time_units='hr', update_every=100)
    stats = model._plotters[-1]
    plots.append(stats)
    run_steps(model, [3600, 1800, 900])
    saved = model.checkpoint()
    run_steps(model, [1800, 3600])
    stats._finalize()
    model.restore(saved)
    np.testing.assert_allclose(minutes.y1_lines[0].xData, [0, 60, 90])
    np.testing.assert_allclose(stats.y1_lines[0].xData, [0, 1, 1.5])
    np.testing.assert_allclose(stats.y1_lines[0].yData, [3600, 1800, 900])
    np.testing.assert_allclose(stats._iter_bar_item.opts['x1'], [0.5, 1.25, 1.625])


def test_convergence_bars_drop_discarded_failures_and_clear_at_zero(plots):
    model, plotter = built_model(plots, True, time_units='min')
    model.settings.max_iterations = 1
    initial = model.checkpoint()
    run_steps(model, [60, 30])
    saved = model.checkpoint()
    run_steps(model, [90, 60])
    model.restore(saved)
    bar = plotter._conv_bar_item
    assert bar is not None
    np.testing.assert_allclose(bar.opts['x0'], [-0.5, 0.75])
    np.testing.assert_allclose(bar.opts['x1'], [0.5, 1.25])
    model.restore(initial)
    assert plotter._conv_bar_item is None
    assert plotter._iter_bar_item is None


def test_export_draws_only_retained_curve_data(plots, monkeypatch, tmp_path):
    model, plotter = built_model(plots, True)
    run_steps(model, [1, 1, 1])
    saved = model.checkpoint()
    run_steps(model, [1, 1, 1])
    model.restore(saved)
    path = tmp_path / 'rewound.png'
    OnlinePlotter.tab_widget.setCurrentWidget(plotter.win)
    monkeypatch.setattr(QtWidgets.QFileDialog, 'getSaveFileName', lambda *a, **k: (str(path), 'PNG'))
    observed = []
    original = plotter.y1_lines[0].setExportMode

    def exporting(enabled, options=None):
        if enabled:
            observed.append(plotter.y1_lines[0].xData.copy())
        original(enabled, options)

    monkeypatch.setattr(plotter.y1_lines[0], 'setExportMode', exporting)
    OnlinePlotter.save_current_tab_png(dpi=96)
    assert not QtGui.QImage(str(path)).isNull()
    assert observed
    for times in observed:
        np.testing.assert_allclose(times, [0, 1, 2])


@pytest.mark.parametrize('length', [-1, 2, 0.5])
def test_invalid_truncation_does_not_change_buffer_positions(length):
    model = make_stateful_model()
    model.add_plotter(model.a_reservoir.result, show_live=False)
    plotter = model._plotters[0]
    model.step()
    with pytest.raises(ValueError, match='prefix'):
        plotter.truncate(length, -1, 1)
    assert plotter._fill_idx == 1
    assert plotter.current_step == 0


def test_ui_callbacks_cannot_step_during_restore_refresh(plots, monkeypatch):
    model, _ = built_model(plots, True)
    saved = model.checkpoint()
    model.step()
    calls = []

    def process_events(force=False):
        assert force
        with pytest.raises(RuntimeError, match='during restore'):
            model.step()
        calls.append(True)

    monkeypatch.setattr(OnlinePlotter, 'process_ui_events', process_events)
    model.restore(saved)
    assert calls == [True]
    assert model.time == 0
