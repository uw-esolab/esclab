"""Exercise real Qt legend clicks during live updates and deferred viewing."""
import numpy as np
import pytest
from pyqtgraph.Qt import QtCore, QtGui, QtTest

from esclab.plotting import OnlinePlotter
from esclab.simulate import Component


@pytest.fixture
def plotters():
    instances = []
    yield instances
    for plotter in instances:
        OnlinePlotter.tab_widget.removeTab(OnlinePlotter.tab_widget.indexOf(plotter.win))
        OnlinePlotter.instances.remove(plotter)
        plotter._tip_label.close()
        plotter.win.close()


def test_legend_rows_shrink_and_recenter_after_font_changes(plotters, monkeypatch):
    monkeypatch.setattr(OnlinePlotter, 'font_size_pt', 10)
    p = OnlinePlotter([1., 2., 3.], [4., 5.], None, None, 'Left', 'Right', 100, 1)
    plotters.append(p)
    OnlinePlotter.tab_widget.setCurrentWidget(p.win)
    for size in (10, 22, 10):
        OnlinePlotter.adjust_font_size(size - OnlinePlotter.font_size_pt)
        OnlinePlotter.app.processEvents()
        for legend in (p.legend_y1, p.legend_y2):
            for sample, label in legend.items:
                assert sample.sceneBoundingRect().center().y() == pytest.approx(
                    label.item.sceneBoundingRect().center().y(), abs=1)
                assert label.height() <= max(20, label.item.boundingRect().height()) + 1


def click(plotter, item, x=None):
    point = item.boundingRect().center()
    if x is not None:
        point.setX(x)
    position = plotter.win.mapFromScene(item.mapToScene(point))
    QtTest.QTest.mouseClick(plotter.win.viewport(), QtCore.Qt.LeftButton, pos=position)
    OnlinePlotter.app.processEvents()


@pytest.mark.parametrize('live', [True, False])
@pytest.mark.parametrize('axis', [0, 1])
@pytest.mark.parametrize('mode', ['scalar', 'fill_between', 'spaghetti', 'indices', 'indices_with_mean'])
def test_click_labels_and_swatches_preserves_visibility_and_history(live, axis, mode, plotters):
    output = Component.Output()
    output.name = 'signal'
    output.v = 10000. if mode == 'scalar' else np.array([2., 4., 10000.])
    reference = Component.Output()
    reference.name = 'reference'
    reference.v = 5.
    config = None if mode == 'scalar' else dict(mode=mode)
    if mode.startswith('indices'):
        config = dict(mode='indices', indices=[0, 2], show_mean=mode == 'indices_with_mean')
    plotter = OnlinePlotter([output, reference], [output, reference],
                            None, None, 'Left', 'Right', 100, 1,
                            show_live=live, array_config=config)
    plotters.append(plotter)
    plotter.log_step(0)
    plotter.log_step(1)
    if not live:
        plotter._finalize()
    OnlinePlotter.tab_widget.setCurrentWidget(plotter.win)
    OnlinePlotter.app.processEvents()
    legend = (plotter.legend_y1, plotter.legend_y2)[axis]
    target = (plotter.ax1, plotter.ax2)[axis]
    entries = [(sample, label) for sample, label in legend.items if label.text != 'reference']
    if mode in ('fill_between', 'spaghetti', 'indices_with_mean'):
        assert [label.text for _, label in entries] == ['signal']
        index = 0 if axis == 0 else 2
        members, bounds = plotter._array_artists[index]
        mean = (plotter.y1_lines, plotter.y2_lines)[axis][0]
        realizations = [*(line for _, line in members), *(bounds or ())]
        grouped_artists = [mean, *realizations]
        sample, label = entries[0]
        image = QtGui.QImage(sample.boundingRect().size().toSize(), QtGui.QImage.Format_ARGB32)
        image.fill(QtCore.Qt.transparent)
        painter = QtGui.QPainter(image)
        try:
            sample.paint(painter)
        finally:
            painter.end()
        mean_color = mean.opts['pen'].color()
        assert any(image.pixelColor(x, 10).getRgb() == mean_color.getRgb() for x in range(1, 19))
        assert image.pixelColor(20, 10).alpha() == 0
        swatch = image.pixelColor(30, 10)
        # Qt rounds RGB channels when painting with partial opacity.
        np.testing.assert_allclose(swatch.getRgb()[:3], mean_color.getRgb()[:3], atol=4)
        if mode == 'fill_between':
            assert swatch.alpha() == bounds[2].brush().color().alpha()
        elif mode == 'spaghetti':
            assert swatch.alpha() == members[0][1].opts['pen'].color().alpha()

        click(plotter, sample, x=10)
        assert not mean.isVisible()
        assert all(artist.isVisible() for artist in realizations)
        assert label.opacity() == 1.
        click(plotter, sample, x=30)
        assert not any(artist.isVisible() for artist in grouped_artists)
        assert label.opacity() == pytest.approx(0.4)
        click(plotter, sample, x=10)
        assert mean.isVisible()
        assert not any(artist.isVisible() for artist in realizations)
        assert label.opacity() == 1.
        click(plotter, sample, x=30)
        assert all(artist.isVisible() for artist in grouped_artists)
    else:
        grouped_artists = []

    for sample, label in entries:
        assert sample.item.isVisible()
        click(plotter, label)
        assert not sample.item.isVisible()
        assert all(not artist.isVisible() for artist in grouped_artists)
        assert label.opacity() == pytest.approx(0.4)
        # Toggling the row or swatch leaves the other entries alone.
        others = [(other.item, other.item.isVisible()) for other, _ in legend.items if other is not sample]
        click(plotter, label if grouped_artists else sample)
        assert sample.item.isVisible()
        assert all(artist.isVisible() for artist in grouped_artists)
        assert label.opacity() == 1.
        assert all(item.isVisible() == visible for item, visible in others)
        click(plotter, label)
        assert not sample.item.isVisible()

    output.v = output.v * 2
    plotter.log_step(2)
    plotter._render_visible_window()
    assert all(not sample.item.isVisible() for sample, _ in entries)
    plotter.apply_font_size()
    assert all(label.opacity() == pytest.approx(0.4) for _, label in entries)

    # Fit only the remaining reference, then preserve Y when it too is hidden.
    plotter._fit_to_full_data()
    low, high = target.viewRange()[1]
    assert 4 < low < 5 < high < 6
    reference_sample, reference_label = next((s, l) for s, l in legend.items if l.text == 'reference')
    click(plotter, reference_label)
    plotter._fit_to_full_data()
    np.testing.assert_allclose(target.viewRange()[1], [low, high])
    assert not reference_sample.item.isVisible()

    # Restore the data and verify the hidden interval was logged on both axes.
    for sample, label in entries:
        click(plotter, label)
        assert sample.item.isVisible()
    expected = np.array([output.v / 2, output.v / 2, output.v])
    np.testing.assert_allclose(plotter.y1_data[0][:3], expected)
    np.testing.assert_allclose(plotter.y2_data[0][:3], expected)
    if mode == 'spaghetti':
        index = 0 if axis == 0 else 2
        members, _ = plotter._array_artists[index]
        assert all(line.isVisible() for _, line in members)
        for member, line in members:
            np.testing.assert_allclose(line.yData, expected[:, member])


@pytest.mark.parametrize('axis', ['left', 'right'])
@pytest.mark.parametrize('show_mean', [True, False])
def test_axis_toggle_preserves_its_state_across_individual_clicks_and_first_render(axis, show_mean, plotters):
    signal = Component.Output()
    signal.name = 'signal'
    signal.v = np.array([2., 4., 10.])
    reference = Component.Output()
    reference.name = 'reference'
    reference.v = 5.
    plotter = OnlinePlotter([signal, reference], [signal, reference],
                            None, None, 'Left', 'Right', 100, 1,
                            array_config=dict(show_mean=show_mean))
    plotters.append(plotter)
    OnlinePlotter.tab_widget.setCurrentWidget(plotter.win)
    OnlinePlotter.app.processEvents()
    axis_index = 0 if axis == 'left' else 1
    legends = (plotter.legend_y1, plotter.legend_y2)
    legend, other = legends[axis_index], legends[1 - axis_index]
    button = plotter._axis_legend_buttons[axis]
    assert legend.all_items_enabled
    assert all(sample.item.isVisible() for sample, _ in legend.items)

    click(plotter, button)
    assert not legend.all_items_enabled
    plotter.log_step(0)
    plotter.log_step(1)
    OnlinePlotter.app.processEvents()
    assert all(not sample.item.isVisible() and label.opacity() == pytest.approx(0.4)
               for sample, label in legend.items)
    assert all(sample.item.isVisible() for sample, _ in other.items)
    mean = (plotter.y1_lines, plotter.y2_lines)[axis_index][0]
    _, bounds = plotter._array_artists[axis_index * 2]

    signal_sample = next(sample for sample, label in legend.items if label.text.startswith('signal'))
    click(plotter, signal_sample, x=10)
    assert signal_sample.item.isVisible()
    assert mean.isVisible() == show_mean
    assert all(artist.isVisible() != show_mean for artist in bounds)
    assert not legend.all_items_enabled
    assert button.toolTip().startswith('Show all')

    click(plotter, button)
    assert legend.all_items_enabled
    assert all(sample.item.isVisible() and label.opacity() == 1. for sample, label in legend.items)
    assert mean.isVisible() == show_mean
    assert all(artist.isVisible() for artist in bounds)
    click(plotter, signal_sample, x=10)
    assert legend.all_items_enabled
    click(plotter, button)
    assert not legend.all_items_enabled
    assert all(not sample.item.isVisible() for sample, _ in legend.items)
    assert not mean.isVisible()
    assert not any(artist.isVisible() for artist in bounds)
    assert all(sample.item.isVisible() for sample, _ in other.items)
