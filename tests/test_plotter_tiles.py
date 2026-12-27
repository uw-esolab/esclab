"""Static layout resolution and offscreen interaction with live plot widgets."""

import numpy as np
import pytest
from pyqtgraph.Qt import QtCore, QtGui, QtWidgets

from esclab.plotting import OnlinePlotter
from esclab.plotting.tiles import resolve_tiles, tile_spec
from tests.test_checkpoint_restore import make_stateful_model, run_steps


def test_grid_inference_and_registration_order():
    titles = list("ABCDE")
    assert resolve_tiles(titles, *tile_spec(None, None)) == (
        2, 3, {i: [i] for i in range(5)})
    assert resolve_tiles(titles, *tile_spec(None, (1, 2))) == (
        1, 2, {0: [0], 1: [1, 2, 3, 4]})
    assert resolve_tiles(titles, *tile_spec([["D", None], ["B", "E"]], None)) == (
        2, 2, {0: [3], 1: [0, 2], 2: [1], 3: [4]})
    assert resolve_tiles(titles, *tile_spec(["C", "B"], None)) == (
        2, 2, {0: [2], 1: [1], 3: [0, 3, 4]})


@pytest.mark.parametrize("names", [list("DCBA"), list("DCBAE")])
def test_spillover_keeps_every_plot_accessible(names):
    with pytest.warns(UserWarning, match="Overflow"):
        assert resolve_tiles(list("ABCDEF"), names, (2, 2)) == (
            2, 2, {0: [3], 1: [2], 2: [1], 3: [0, 4, 5]})
    with pytest.warns(UserWarning, match="Overflow"):
        assert resolve_tiles(list("ABCDEF"), [None] + names, (1, 2)) == (
            1, 2, {0: [2, 1, 0, 4, 5], 1: [3]})


@pytest.mark.parametrize("names,shape", [
    (None, (0, 2)), (None, (2,)), ([["A"], ["B", "C"]], None),
    ([None, None], None), ([["A"]], (1, 2)),
])
def test_invalid_configuration(names, shape):
    with pytest.raises(ValueError):
        tile_spec(names, shape)


@pytest.fixture
def model(monkeypatch):
    # The application persists across tests, but each grid owns a fresh window.
    for key in ("main_window", "tab_widget", "follow_button", "tooltip_button"):
        monkeypatch.setattr(OnlinePlotter, key, None)
    for key in ("instances", "font_targets", "tab_shortcuts"):
        monkeypatch.setattr(OnlinePlotter, key, [])
    monkeypatch.setattr(OnlinePlotter, "n_plotters", 0)
    m = make_stateful_model()
    yield m
    for plot in OnlinePlotter.instances:
        plot._tip_label.close()
    if OnlinePlotter.main_window:
        OnlinePlotter.main_window.close()
        OnlinePlotter.main_window.deleteLater()
        OnlinePlotter.app.processEvents()


def settle():
    for _ in range(5):
        OnlinePlotter.app.processEvents()


def flush_deletions():
    QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)
    settle()


@pytest.mark.parametrize("tiled", [False, True])
def test_tooltip_flips_at_window_edges_even_for_same_sample(model, monkeypatch, tiled):
    model.add_plotter(1., tab_title="A")
    if tiled:
        model.add_plotter(2., tab_title="B")
        model.set_plotter_tiles()
    model.step()
    window = OnlinePlotter.main_window
    window.resize(620, 440)
    window.move(20, 20)
    settle()
    p = model._plotters[0]
    OnlinePlotter.set_plot_tooltip(True)
    bounds = QtCore.QRect(window.mapToGlobal(QtCore.QPoint()), window.size())
    bounds = bounds.intersected(window.screen().availableGeometry())
    hover = [p.ax1.vb.sceneBoundingRect().center()]
    for corner in (bounds.topLeft(), bounds.topRight(), bounds.bottomLeft(), bounds.bottomRight()):
        monkeypatch.setattr(QtGui.QCursor, "pos", lambda: corner)
        p._on_strip_mouse_move(hover)
        assert p._tip_label.isVisible()
        assert bounds.contains(p._tip_label.geometry())
        assert not p._tip_label.geometry().contains(corner)
    p._hide_tooltip()
    p._on_strip_mouse_move([p.ax_iter.vb.sceneBoundingRect().center()], status_only=tiled)
    assert "Iterations" in p._tip_label.text()
    assert bounds.contains(p._tip_label.geometry())


@pytest.mark.parametrize("live", [False, True])
def test_realization_tooltip_has_shared_statistic_columns(model, live):
    from esclab.simulate import Component

    outputs = []
    values = (np.array([-100000., 0., 1., 2., 500.]),
              np.array([1e-6, 10., 20., 30., 40.]), 3.)
    for name, value in zip(("component.short", "component.longer_name", "component.scalar"), values):
        output = Component.Output()
        output.name, output.v = name, value
        outputs.append(output)
    p = OnlinePlotter(outputs[:1], outputs[1:], None, None, "Left", "Right", 100, 1,
                      show_live=live, array_config=dict(percentiles=(25, 75)))
    p.log_step(2.)
    p._finalize()
    OnlinePlotter.tab_widget.setCurrentWidget(p.win)
    settle()
    p._plot_tooltip_enabled = True
    p._on_strip_mouse_move([p.ax1.vb.sceneBoundingRect().center()])
    document = QtGui.QTextDocument()
    document.setHtml(p._tip_label.text())
    rows = document.toPlainText().splitlines()
    assert p._tip_label.text().count("<b>") == 3
    assert document.find("mean").charFormat().fontWeight() == QtGui.QFont.Bold
    assert document.find("min").charFormat().fontWeight() != QtGui.QFont.Bold
    assert rows[0].startswith("time || 2 sec")
    assert [cell.strip() for cell in rows[0].split("( ")[1].split(" )")[0].split("|")] == [
        "min", "p5", "mean", "p95", "max"]
    starts = [row.index("(") for row in rows[:3]]
    assert len(set(starts)) == 1
    columns = [row.split("( ")[1].split(" )")[0].split("|") for row in rows[:3]]
    assert len({len(cell) for row in columns for cell in row[1:-1]}) == 1
    for cells, value in zip(columns[1:], values[:2]):
        p5, p95 = np.percentile(value, (5, 95))
        expected = (min(value), p5, np.mean(value), p95, max(value))
        assert [cell.strip() for cell in cells] == [f"{v:#.4g}" for v in expected]
    assert rows[3].startswith("component.scalar")
    assert rows[3].endswith("|| 3.000")


def test_partial_destruction_retires_grid(model):
    model.add_plotter(1., tab_title="A")
    model.add_plotter(2., 3., tab_title="B")
    model.set_plotter_tiles()
    model.step()
    settle()
    grid = model._plot_tiles
    a, b = model._plotters
    # Deliberately violate the documented disposal order to exercise fallback.
    a.ax1.getAxis("left").deleteLater()
    flush_deletions()
    grid.align_axes()
    b.ax1.getAxis("left").geometryChanged.emit()
    assert grid._disposed
    assert not grid._connections
    assert not grid.plots and not grid.columns and not grid.pages
    assert a.tiles is None and b.tiles is None
    grid.dispose()
    for p in model._plotters:
        OnlinePlotter.instances.remove(p)
        p.win.deleteLater()
    flush_deletions()


def test_repeated_replacement_keeps_shared_window(model):
    from pyqtgraph.Qt import isQObjectAlive

    for generation in range(4):
        current = model if generation == 0 else make_stateful_model()
        current.add_plotter(1., tab_title="A")
        current.add_plotter(2., 3., tab_title="B")
        current.set_plotter_tiles(shape=(1, 1))
        current.step()
        settle()
        window = OnlinePlotter.main_window
        tabs = OnlinePlotter.tab_widget
        grid = current._plot_tiles
        legend = grid.legends
        plots = list(current._plotters)
        current.dispose_plotter_tiles()
        current.dispose_plotter_tiles()
        grid.dispose()
        assert not grid.plots and not grid.columns and not grid.choices
        assert grid.tabs is None and grid.leader is None
        assert tabs.count() == 0
        assert tabs.controls.indexOf(legend) == -1
        for p in plots:
            # Geometry changes after disposal must have no grid callbacks.
            p.ax1.getAxis("left").geometryChanged.emit()
            OnlinePlotter.instances.remove(p)
            p._tip_label.deleteLater()
            p.win.close()
            p.win.deleteLater()
        current._plotters.clear()
        flush_deletions()
        grid.align_axes()
        grid.select()
        grid.dispose()
        assert not isQObjectAlive(grid)
        assert isQObjectAlive(window) and window.isVisible()


@pytest.mark.parametrize("explicit", [False, True])
def test_window_shutdown_with_deferred_deletions(model, explicit):
    from pyqtgraph.Qt import isQObjectAlive

    model.add_plotter(1.)
    model.add_plotter(2., 3.)
    model.set_plotter_tiles()
    model.step()
    settle()
    grid = model._plot_tiles
    window = OnlinePlotter.main_window
    if explicit:
        model.dispose_plotter_tiles()
        for p in model._plotters:
            OnlinePlotter.instances.remove(p)
            p._tip_label.deleteLater()
            p.win.deleteLater()
    window.close()
    window.deleteLater()
    flush_deletions()
    grid.dispose()
    assert not isQObjectAlive(window)
    if not explicit:
        for p in model._plotters:
            OnlinePlotter.instances.remove(p)
            p._tip_label.deleteLater()
            if isQObjectAlive(p.win):
                p.win.deleteLater()
        flush_deletions()
    OnlinePlotter.main_window = None


def test_shared_controls_cursor_and_rewind(model, monkeypatch, tmp_path):
    model.set_plotter_tiles([["A"], [None]], show_legends=False)
    model.add_plotter(1., tab_title="A", nmax_points=3)
    model.add_plotter(2., 3., tab_title="B")
    model.add_plotter(4., tab_title="C")
    run_steps(model, [1.] * 4)
    checkpoint = model.checkpoint()
    run_steps(model, [1.] * 4)
    settle()
    a, b, c = model._plotters
    grid = model._plot_tiles
    tabs = OnlinePlotter.tab_widget
    assert OnlinePlotter._current_tab_widget() is grid
    assert [btn.isEnabled() for btn in tabs._buttons] == [False, True, True]
    assert a.win.isVisible() and b.win.isVisible() and not c.win.isVisible()
    assert not a.ax1.getAxis("bottom").style["showValues"]
    assert b.ax1.getAxis("bottom").style["showValues"]
    assert a.ax1.vb.sceneBoundingRect().width() == pytest.approx(b.ax1.vb.sceneBoundingRect().width())
    assert not a.legend_y1.isVisible() and not b.legend_y2.isVisible()
    a.y1_lines[0].hide()
    grid.legends.click()
    assert a.legend_y1.isVisible() and b.legend_y2.isVisible()
    assert not a.y1_lines[0].isVisible()
    a.y1_lines[0].show()
    for name in ("left", "bottom", "right"):
        old = b._axis_grid_enabled(name)
        grid.grid_buttons[name].click()
        assert all(p._axis_grid_enabled(name) != old for p in model._plotters)
    color = QtGui.QColor("#f87e48")
    monkeypatch.setattr(QtWidgets.QColorDialog, "getColor", lambda *args: color)
    grid.color_buttons["left"].click()
    assert all(p._axis_colors["left"] == color for p in model._plotters)
    assert not a.ax1.getAxis("bottom").label.isVisible()

    assert np.ptp(a.ax1.viewRange()[0]) < 3
    b.ax1.setYRange(10, 20, padding=0)
    b._on_range_changed_manually([False, True])
    assert a._auto_follow and b._auto_follow
    assert a.ax1.viewRange()[1] != b.ax1.viewRange()[1]
    b.ax1.setXRange(1, 3, padding=0)
    b.ax1.vb.sigRangeChangedManually.emit([True, False])
    for p in model._plotters:
        assert not p._auto_follow
        np.testing.assert_allclose(p.ax1.viewRange()[0], [1, 3])
        assert 2 in p.y1_lines[0].getData()[0]
    OnlinePlotter.set_plot_tooltip(True)
    a._on_strip_mouse_move([a.ax1.vb.sceneBoundingRect().center()])
    assert a._tooltip_vline.isVisible() and b._tooltip_vline.isVisible()
    assert a._tooltip_vline.value() == b._tooltip_vline.value()
    assert a._tip_label.isVisible() and not b._tip_label.isVisible()
    OnlinePlotter.cycle_tabs()
    assert not a._tooltip_vline.isVisible()
    assert c.win.isVisible() and not b.win.isVisible()
    OnlinePlotter.cycle_tabs()
    assert b.win.isVisible()
    OnlinePlotter.fit_current_tab_to_data()
    assert all(np.ptp(p.ax1.viewRange()[0]) >= 7 for p in model._plotters)
    OnlinePlotter.set_auto_follow(True)
    model.restore(checkpoint)
    settle()
    for p in model._plotters:
        np.testing.assert_allclose(p.ax1.viewRange()[0], a.ax1.viewRange()[0])
        assert p.ax1.viewRange()[0][1] < 4
    path = str(tmp_path / "grid.png")
    monkeypatch.setattr(QtWidgets.QFileDialog, "getSaveFileName", lambda *args: (path, ""))
    OnlinePlotter.save_current_tab_png(dpi=OnlinePlotter.main_window.logicalDpiX())
    assert QtGui.QImage(path).size() == grid.size()
    with pytest.raises(RuntimeError):
        model.set_plotter_tiles()


def test_corner_icons_and_status_footer_for_multiple_columns(model):
    for i in range(5):
        model.add_plotter(float(i), float(i + 1), tab_title=str(i))
    model.set_plotter_tiles(shape=(2, 2))
    run_steps(model, [1.] * 5)
    settle()
    grid = model._plot_tiles
    leader = grid.leader
    assert not hasattr(grid, "toolbar")
    left = grid.control_groups["left"]
    right = grid.control_groups["right"]
    bottom = grid.control_groups["bottom"]
    assert left.isVisible() and right.isVisible() and bottom.isVisible()
    assert left.y() == right.y() == 3
    assert right.x() + right.width() == grid.width() - 3
    assert bottom.x() == left.x() == 3
    assert bottom.y() + bottom.height() <= grid.footer.y()
    assert bottom.y() > grid.height() / 2
    assert all(button.text() == "" for buttons in
               (grid.color_buttons, grid.grid_buttons, grid.fit_buttons, grid.series_buttons)
               for button in buttons.values())
    OnlinePlotter.main_window.resize(1100, 800)
    settle()
    assert right.x() + right.width() == grid.width() - 3
    assert bottom.y() + bottom.height() == grid.footer.y() - 3
    assert grid.footer.isVisible()
    assert grid.footer.width() == grid.width()
    assert grid.footer.y() >= max(p.win.y() + p.win.height()
                                 for p in model._plotters if p.win.isVisible())
    for p in model._plotters:
        for button in p._axis_grid_buttons.values():
            assert not button.parentItem().isVisible()
            assert all(p.ax1.layout.itemAt(i) is not button.parentItem()
                       for i in range(p.ax1.layout.count()))
        for strip in (p.ax_conv, p.ax_iter):
            assert strip.isVisible() is (p is leader)
            if p is leader:
                assert strip.scene() is grid.footer.scene()
            else:
                assert strip.maximumHeight() == 0
    assert leader._iter_bar_item is not None
    for p in model._plotters:
        if p is not leader:
            assert p._iter_bar_item is None
    grid.fit_buttons["bottom"].click()
    for p in model._plotters:
        np.testing.assert_allclose(p.ax1.viewRange()[0], leader.ax_iter.viewRange()[0])
    leader._on_strip_mouse_move([leader.ax_iter.vb.sceneBoundingRect().center()],
                               status_only=True)
    assert "Iterations" in leader._tip_label.text()
    grid.fit_buttons["left"].click()
    for i, p in enumerate(model._plotters):
        low, high = p.ax1.viewRange()[1]
        assert low < i < high
    grid.series_buttons["right"].click()
    assert all(not p.y2_lines[0].isVisible() for p in model._plotters)
    grid.series_buttons["right"].click()
    assert all(p.y2_lines[0].isVisible() for p in model._plotters)


def test_hidden_secondary_axis_does_not_reserve_column_space(model):
    model.add_plotter(1., tab_title="A")
    model.add_plotter(2., tab_title="B")
    model.add_plotter(3., tab_title="C")
    model.add_plotter(4., tab_title="D")
    model.add_plotter(5., 6., tab_title="Stats", y2label="Iterations")
    model.set_plotter_tiles([["A", "B"], ["C", None]])
    run_steps(model, [1.] * 3)
    settle()
    grid = model._plot_tiles
    a, b, c, d, stats = model._plotters
    tabs = OnlinePlotter.tab_widget

    def right_margin(p):
        return p.win.viewport().width() - p.ax1.vb.sceneBoundingRect().right()

    def check_footer():
        for strip in (a.ax_conv, a.ax_iter):
            assert grid.footer.width() - strip.vb.sceneBoundingRect().right() == pytest.approx(
                right_margin(b), abs=1)

    assert d.win.isVisible() and not stats.win.isVisible()
    check_footer()
    assert right_margin(b) == pytest.approx(right_margin(a), abs=1)
    assert right_margin(d) == pytest.approx(right_margin(c), abs=1)
    assert b.ax1.layout.columnMinimumWidth(2) == 0
    # Showing a real secondary axis reserves enough room for its labels.
    tabs._buttons[4].click()
    settle()
    assert stats.win.isVisible()
    check_footer()
    assert right_margin(b) > right_margin(a)
    assert b.ax1.vb.sceneBoundingRect().right() == pytest.approx(
        stats.ax1.vb.sceneBoundingRect().right(), abs=1)
    tabs._buttons[3].click()
    settle()
    check_footer()
    assert b.ax1.layout.columnMinimumWidth(2) == 0
    assert right_margin(b) == pytest.approx(right_margin(a), abs=1)
    assert right_margin(d) == pytest.approx(right_margin(c), abs=1)


@pytest.mark.parametrize("tiled", [False, True])
def test_status_rows_fit_and_share_span_after_resizing(model, monkeypatch, tiled):
    model.add_plotter(1.)
    if tiled:
        model.add_plotter(2., 3., y2label="Secondary")
        model.set_plotter_tiles(shape=(1, 2))
    model.step()
    p = model._plotters[0]
    for width, font_size, light in ((650, 8, False), (1100, 20, True), (750, 30, False)):
        monkeypatch.setattr(OnlinePlotter, "font_size_pt", font_size)
        OnlinePlotter.main_window.resize(width, 700)
        OnlinePlotter.set_plot_background(light)
        settle()
        rows = (p.ax_conv, p.ax_iter)
        boxes = [strip.vb.sceneBoundingRect() for strip in rows]
        assert boxes[0].left() == pytest.approx(boxes[1].left())
        assert boxes[0].right() == pytest.approx(boxes[1].right())
        assert boxes[0].bottom() <= boxes[1].top()
        for strip, label in zip(rows, p._status_labels):
            assert strip.vb.border.color().alpha() == 128
            box = strip.vb.sceneBoundingRect()
            assert box.left() == pytest.approx(p.ax1.vb.sceneBoundingRect().left(), abs=1)
            last = model._plotters[-1]
            assert box.right() == pytest.approx(
                last.win.x() + last.ax1.vb.sceneBoundingRect().right(), abs=1)
            rect = strip.mapRectToScene(strip.rect())
            text = label.item.sceneBoundingRect()
            assert text.top() >= rect.top()
            assert text.bottom() <= rect.bottom()
            assert text.right() < strip.vb.sceneBoundingRect().left()
            assert strip.height() == p.STATUS_STRIP_HEIGHT


@pytest.mark.parametrize("tiled", [False, True])
@pytest.mark.parametrize("mode", ["spaghetti", "indices", "fill_between"])
def test_relative_line_width_buttons_include_lazy_and_deferred_traces(model, tiled, mode):
    model = make_stateful_model(vector=True)
    config = dict(mode=mode, mean_width=3., spaghetti_width=0.5,
                  indices=[0, 1])
    for title, live in (("Live", True), ("Deferred", False)):
        model.add_plotter(model.a_reservoir.result, model.z_source.signal,
                          tab_title=title, show_live=live, line_weights=[2., 4.],
                          line_styles=["--", ":"], array_config=config)
    if tiled:
        model.set_plotter_tiles()
    controls = OnlinePlotter.tab_widget.controls
    buttons = [controls.itemAt(i).widget() for i in range(controls.count())
               if controls.itemAt(i).widget() is not None]
    up = next(b for b in buttons if b.toolTip() == "Increase line widths by 10%")
    down = next(b for b in buttons if b.toolTip() == "Decrease line widths by 10%")
    # Scale before array artists exist, then again after they have been drawn.
    up.click()
    model.step()
    down.click()
    live, deferred = model._plotters
    deferred._finalize()
    for p in (live, deferred):
        mean_width = 2. if mode == "indices" else 3.
        assert p.y1_lines[0].opts["pen"].widthF() == pytest.approx(mean_width * 1.1 * 0.9)
        assert p.y2_lines[0].opts["pen"].widthF() == pytest.approx(4 * 1.1 * 0.9)
        assert p.y1_lines[0].opts["pen"].style() == QtCore.Qt.DashLine
        assert p.y2_lines[0].opts["pen"].style() == QtCore.Qt.DotLine
        members, _ = p._array_artists[0]
        expected = (0.5 if mode == "spaghetti" else 2.) * 1.1 * 0.9
        assert all(line.opts["pen"].widthF() == pytest.approx(expected) for _, line in members)
    before = QtGui.QPen(live.y1_lines[0].opts["pen"])
    up.click()
    assert live.y1_lines[0].opts["pen"].widthF() == pytest.approx(before.widthF() * 1.1)
    assert live.y1_lines[0].opts["pen"].color() == before.color()
    live.log_step(model.time)
    assert live.y1_lines[0].opts["pen"].widthF() == pytest.approx(before.widthF() * 1.1)


@pytest.mark.parametrize("tiled", [False, True])
def test_background_button_updates_foregrounds_without_changing_lines(model, tiled):
    model.add_plotter(1., 2., tab_title="A")
    model.add_plotter(3., tab_title="B")
    if tiled:
        model.set_plotter_tiles()
    model.step()
    settle()
    button = OnlinePlotter.tab_widget.background_button
    plots = list(model._plotters)
    pens = [[QtGui.QPen(line.opts["pen"]) for line in p.y1_lines + p.y2_lines]
            for p in plots]
    for background, foreground in (("#ffffff", "#000000"), ("#000000", "#ffffff")):
        button.click()
        settle()
        for p, original_pens in zip(plots, pens):
            assert p.win.backgroundBrush().color().name() == background
            assert [label.text for label in p._status_labels] == ["Fails", "Iters"]
            for label in p._status_labels:
                assert QtGui.QColor(label.opts["color"]).name() == foreground
            for name in ("left", "bottom", "right"):
                assert p.ax1.getAxis(name).pen().color().name() == foreground
                assert p.ax1.getAxis(name).textPen().color().name() == foreground
            for legend in (p.legend_y1, p.legend_y2):
                if legend is not None:
                    for _, label in legend.items:
                        assert label.opts["color"].name() == foreground
            for line, pen in zip(p.y1_lines + p.y2_lines, original_pens):
                assert line.opts["pen"] == pen
            assert f"background-color: {background}" in p._tip_label.styleSheet()
            assert f"color: {foreground}" in p._tip_label.styleSheet()
        if tiled:
            grid = model._plot_tiles
            assert grid.footer.backgroundBrush().color().name() == background
            assert grid.palette().color(QtGui.QPalette.Window).name() == background
            for p in plots:
                assert QtGui.QColor(p.ax1.titleLabel.opts["color"]).name() == foreground
            icon = grid.fit_buttons["left"].icon().pixmap(18, 18).toImage()
            colors = [icon.pixelColor(x, y) for x in range(18) for y in range(18)
                      if icon.pixelColor(x, y).alpha() > 0]
            assert colors and all(c.name() == foreground for c in colors)
    # Plots built after a toolbar choice, including deferred plots, inherit it.
    button.click()
    deferred = OnlinePlotter([4.], None, None, None, "Later", "", 100, 1, show_live=False)
    deferred.log_step(0.)
    deferred._finalize()
    assert deferred.win.backgroundBrush().color().name() == "#ffffff"
    assert deferred.ax1.getAxis("left").textPen().color().name() == "#000000"


def test_network_uses_whole_window(model):
    model.add_network_graph(tab_title="Diagram")
    model.add_plotter(1., tab_title="A")
    model.add_plotter(2., tab_title="B")
    model.add_plotter(3., tab_title="C")
    model.set_plotter_tiles(["Diagram", "A"], shape=(1, 2))
    with pytest.warns(UserWarning, match="Network"):
        model.step()
    settle()
    tabs = OnlinePlotter.tab_widget
    assert tabs.count() == 3
    tabs._buttons[2].click()
    tabs.connections_button.click()
    settle()
    model._network_views[0].wait_for_layout()
    model._connections_tab._update_progress()
    assert OnlinePlotter._current_network_view() is model._network_views[0].view
    assert not model._plot_tiles.isVisible()
    tabs.connections_button.click()
    settle()
    assert [p.win.isVisible() for p in model._plotters] == [True, False, True]
    assert tabs._buttons[2].isChecked()


def test_wheel_and_pan_across_columns(model):
    model.add_plotter(1., tab_title="Left")
    model.add_plotter(2., 3., tab_title="Right")
    model.set_plotter_tiles()
    run_steps(model, [1.] * 8)
    settle()
    a, b = model._plotters
    assert a.win.x() < b.win.x()

    def wheel(plot, modifier):
        pos = plot.win.mapFromScene(plot.ax1.vb.sceneBoundingRect().center())
        event = QtGui.QWheelEvent(
            QtCore.QPointF(pos), QtCore.QPointF(plot.win.viewport().mapToGlobal(pos)),
            QtCore.QPoint(), QtCore.QPoint(0, 120), QtCore.Qt.NoButton,
            modifier, QtCore.Qt.NoScrollPhase, False)
        QtWidgets.QApplication.sendEvent(plot.win.viewport(), event)
        settle()

    before = a.ax1.viewRange()
    wheel(b, QtCore.Qt.ControlModifier)
    assert np.ptp(a.ax1.viewRange()[0]) < np.ptp(before[0])
    np.testing.assert_allclose(a.ax1.viewRange()[0], b.ax1.viewRange()[0])
    np.testing.assert_allclose(a.ax1.viewRange()[1], before[1])
    assert not a._auto_follow and not b._auto_follow
    before = b.ax1.viewRange()
    wheel(a, QtCore.Qt.ShiftModifier)
    np.testing.assert_allclose(b.ax1.viewRange(), before)
    a.ax1.vb.translateBy(x=1)
    np.testing.assert_allclose(b.ax1.viewRange()[0], np.array(before[0]) + 1)
    a._fit_to_full_data("bottom")
    np.testing.assert_allclose(a.ax1.viewRange()[0], b.ax1.viewRange()[0])
    np.testing.assert_allclose(b.ax1.viewRange()[1], before[1])


@pytest.mark.parametrize("live", [False, True])
def test_deferred_plots(model, monkeypatch, live):
    model.add_plotter(1., show_live=live, nmax_points=2)
    model.add_plotter(2., show_live=False)
    model.set_plotter_tiles()
    run_steps(model, [1.] * 5)
    a, b = model._plotters
    if live:
        OnlinePlotter.fit_current_tab_to_data()
        assert b.y1_lines[0].getData()[0] is None
    else:
        assert not hasattr(b, "win")
    monkeypatch.setattr(QtWidgets.QApplication, "exec", lambda self: None)
    model.wait_for_plots()
    settle()
    assert not OnlinePlotter.tab_widget.tab_selector.isVisible()
    assert a.win.isVisible() and b.win.isVisible()
    assert b.y1_lines[0].getData()[0][-1] == 4
    np.testing.assert_allclose(a.ax1.viewRange()[0], b.ax1.viewRange()[0])


def test_time_units_must_match(model):
    model.add_plotter(1., show_live=False)
    model.add_plotter(2., show_live=False, time_units="hr")
    model.set_plotter_tiles()
    with pytest.raises(ValueError, match="time_units"):
        model.step()
