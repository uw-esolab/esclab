import pytest

from esclab.simulate import Component, Model
from esclab.plotting.network_topology import NetworkTopologyView


class _Source(Component):
    out = Component.Output()

    def calculate(self):
        self.out.v = 1.0


class _Pipe(Component):
    inlet = Component.Input(0.0)
    outlet = Component.Output()

    def calculate(self):
        self.outlet.v = self.inlet.v


class _Sink(Component):
    inlet = Component.Input(0.0)

    def calculate(self):
        pass


def _build_linear_model():
    model = Model()
    model.src = _Source()
    model.pipe = _Pipe()
    model.sink = _Sink()

    model.connect(model.src.out, model.pipe.inlet)
    model.connect(model.pipe.outlet, model.sink.inlet)
    return model


@pytest.fixture
def network_window(monkeypatch):
    from esclab.plotting import OnlinePlotter

    for key in ("main_window", "tab_widget", "follow_button", "tooltip_button"):
        monkeypatch.setattr(OnlinePlotter, key, None)
    for key in ("instances", "font_targets", "tab_shortcuts"):
        monkeypatch.setattr(OnlinePlotter, key, [])
    yield OnlinePlotter
    for plot in OnlinePlotter.instances:
        plot._tip_label.close()
    if OnlinePlotter.main_window is not None:
        OnlinePlotter.main_window.close()
        OnlinePlotter.main_window.deleteLater()
        OnlinePlotter.app.processEvents()


@pytest.mark.parametrize("mode", ["live", "deferred", "tiled"])
def test_connections_button_builds_once_on_demand(network_window, monkeypatch, mode):
    from concurrent.futures import Future
    from esclab.plotting import network_topology

    pending = Future()
    requested = []
    original_layout = network_topology.request_layout

    def delayed_layout(*args):
        requested.append(args)
        return pending

    monkeypatch.setattr(network_topology, "request_layout", delayed_layout)
    model = _build_linear_model()
    model.add_plotter(model.src.out, show_live=mode != "deferred")
    if mode == "deferred":
        assert model._network_analysis is None
        model._plotters[0]._finalize()
    elif mode == "tiled":
        model.set_plotter_tiles()
        model._setup_plot_tiles()
    tabs = network_window.tab_widget
    assert model._network_analysis is None
    assert not model._network_views
    assert not requested
    assert tabs.count() == 1
    assert tabs.connections_button.isEnabled()

    plot = tabs.currentWidget()
    assert tabs.connections_button.size() == network_window.follow_button.size()
    assert tabs.connections_button.iconSize() == network_window.follow_button.iconSize()
    assert not tabs.connections_button.icon().isNull()
    tabs.connections_button.click()
    page = network_window._current_tab_widget()
    assert page is model._connections_tab
    assert page._message.text() == "Preparing graph..."
    assert page.currentWidget() is page._waiting
    assert not requested
    tabs.connections_button.click()
    assert network_window._current_tab_widget() is (model._plot_tiles or plot)
    assert tabs.count() == 1
    tabs.connections_button.click()
    for _ in range(5):
        network_window.app.processEvents()
    assert len(requested) == 1
    assert len(model._network_views) == 1
    assert page.currentWidget() is page._waiting
    before = page._message.text()
    page._animation.timeout.emit()
    assert page._message.text() != before

    pending.set_result(original_layout(*requested[0]).result(timeout=30))
    page._topology._finish_layout()
    page._update_progress()
    assert page.currentWidget() is page._topology.widget
    assert page.network_view is page._topology.view
    assert page.network_view.isVisible()
    assert not page._animation.isActive()
    tabs.connections_button.click()
    assert tabs.currentWidget() is plot
    assert network_window._current_tab_widget() is (model._plot_tiles or plot)
    assert not page.isVisible()
    tabs.connections_button.click()
    assert network_window._current_tab_widget() is page
    assert tabs.count() == 1
    assert len(requested) == 1
    if model._plot_tiles is not None:
        model.dispose_plotter_tiles()


def test_connections_returns_to_last_selected_plot(network_window):
    model = _build_linear_model()
    model.add_plotter(model.src.out)
    model.add_plotter(model.pipe.outlet)
    tabs = network_window.tab_widget
    tabs.setCurrentIndex(1)
    tabs.connections_button.click()
    assert tabs.connections_button.isChecked()
    assert tabs.count() == 2
    tabs.connections_button.click()
    assert model._plotters[1].win.isVisible()
    assert tabs._buttons[1].isChecked()
    tabs.connections_button.click()
    tabs._buttons[0].click()
    assert not tabs.connections_button.isChecked()
    assert model._plotters[0].win.isVisible()


@pytest.mark.parametrize("stage", ["preparation", "layout"])
def test_connections_preparation_failure_stops_waiting(network_window, monkeypatch, stage):
    from concurrent.futures import Future
    from esclab.plotting import network_topology

    model = _build_linear_model()
    model.add_plotter(model.src.out)
    if stage == "preparation":
        def fail(**kwargs):
            raise RuntimeError("Preparation failed")
        monkeypatch.setattr(model, "_create_network_view", fail)
    else:
        failed = Future()
        failed.set_exception(RuntimeError("Layout failed"))
        monkeypatch.setattr(network_topology, "request_layout", lambda *args: failed)
    network_window.tab_widget.connections_button.click()
    page = model._connections_tab
    for _ in range(5):
        network_window.app.processEvents()
    assert page.currentWidget() is page._waiting
    assert "Could not prepare graph" in page._message.text()
    assert "failed" in page._message.text()
    assert not page._animation.isActive()


@pytest.mark.parametrize("live", [True, False])
def test_graph_registration_waits_for_click_without_plots(network_window, monkeypatch, live):
    from concurrent.futures import Future
    from esclab.plotting import network_topology

    requests = []
    pending = Future()

    def request(*args):
        requests.append(args)
        return pending

    monkeypatch.setattr(network_topology, "request_layout", request)
    model = _build_linear_model()
    status = model.add_network_graph(show_live=live, tab_title="My diagram")
    assert not status["view_created"]
    assert status["n_edges"] == 2
    if not live:
        network_window.build_window()
        monkeypatch.setattr(type(network_window.app), "exec", lambda self: None)
        model.wait_for_plots()
    tabs = network_window.tab_widget
    for _ in range(5):
        network_window.app.processEvents()
    assert tabs.count() == 0
    assert tabs.display.currentWidget() is tabs.plots
    assert not tabs.connections_button.isChecked()
    assert model._network_analysis is None
    assert model._connections_tab is None
    assert not model._network_views
    assert not requests

    tabs.connections_button.click()
    page = tabs.display.currentWidget()
    assert page._message.text() == "Preparing graph..."
    for _ in range(5):
        network_window.app.processEvents()
    assert page._message.isVisible()
    assert len(requests) == 1
    assert page._topology.widget.accessibleName() == "My diagram"
    tabs.connections_button.click()
    assert tabs.display.currentWidget() is tabs.plots
    pending.cancel()
    page._topology._finish_layout()
    page._update_progress()


def test_export_before_deferred_plot_keeps_connections_off(network_window, tmp_path):
    model = _build_linear_model()
    model.add_plotter(model.src.out, show_live=False)
    base = tmp_path / "network"
    result = model.add_network_graph(save_png=True, save_svg=True, path_base=base)
    tabs = network_window.tab_widget
    assert result["view_created"]
    assert all(base.with_suffix(ext).stat().st_size for ext in (".png", ".svg"))
    assert not tabs.connections_button.isChecked()
    assert tabs.display.currentWidget() is tabs.plots
    assert model._connections_tab is None
    model._plotters[0]._finalize()
    assert model._plotters[0].win.isVisible()


def test_add_network_graph_without_gui_tab():
    model = _build_linear_model()

    result = model.add_network_graph(show_tab=False)

    assert result["view_created"] is False
    assert result["n_components"] == 3
    assert result["n_edges"] == 2
    assert result["exported_paths"] == ()


def test_add_network_graph_requires_path_for_export():
    model = _build_linear_model()

    try:
        model.add_network_graph(show_tab=False, save_png=True)
    except ValueError as exc:
        assert "path_base" in str(exc)
    else:
        raise AssertionError("Expected ValueError when save_png=True without path_base")


def test_dragging_connections_and_moving_components(network_window):
    from pyqtgraph.Qt import QtCore

    model = _build_linear_model()
    model.add_network_graph(show_tab=False)
    view = NetworkTopologyView(model)
    view.wait_for_layout()
    view._snap_to_grid_enabled = False
    first = view._edge_layout_key(model.src, model.pipe)
    second = view._edge_layout_key(model.pipe, model.sink)
    sink = view._node_rects[model.sink].center()

    def move_sink(center):
        view._on_node_drag_finished(model.sink, center)
        network_window.app.processEvents()
        return view._rendered_edge_paths[second]

    path = move_sink(sink + QtCore.QPointF(100, 80))
    assert len(path) == 4
    view._on_item_selected('edge', second)
    view._on_edge_segment_drag_finished(second, 1, 20)
    network_window.app.processEvents()
    assert view._rendered_edge_paths[second][1].x() == path[1].x() + 20
    assert view._edge_highlights[second].isVisible()
    view._on_item_selected('edge', first)
    assert not view._edge_highlights[second].isVisible()
    assert view._edge_highlights[first].isVisible()
    view._on_item_selected('node', view._component_layout_keys[model.sink])
    assert not view._edge_highlights[first].isVisible()

    # Move the input back under its source, to the left of the old bend.
    original = view._rendered_edge_paths[first]
    path = move_sink(view._node_rects[model.pipe].center() + QtCore.QPointF(-40, 80))
    assert view._rendered_edge_paths[first] == original
    assert len(path) == 2
    assert path[0].x() == path[1].x()
    assert path[0].y() == view._node_rects[model.pipe].bottom()
    assert path[1].y() == view._node_rects[model.sink].top()

    # Above the output, the route must still leave right and enter left.
    path = move_sink(view._node_rects[model.pipe].center() + QtCore.QPointF(-40, -80))
    assert path[0].x() == view._node_rects[model.pipe].right()
    assert path[-1].x() == view._node_rects[model.sink].left()
    assert path[-2].x() < path[-1].x()
    assert path[1].x() > path[0].x()
    for a, b in view._path_segments(path):
        assert a.x() == b.x() or a.y() == b.y()
        for rect in view._node_rects.values():
            assert not view._segment_intersects_rect(a, b, rect.adjusted(1, 1, -1, -1))

    assert len(move_sink(sink)) == 2


def test_saved_vertical_connection_reroutes_when_blocked(network_window, tmp_path):
    from pyqtgraph.Qt import QtCore

    model = _build_linear_model()
    model.add_network_graph(show_tab=False)
    view = NetworkTopologyView(model)
    view.wait_for_layout()
    view._snap_to_grid_enabled = False
    center = view._node_rects[model.pipe].center()
    view._on_node_drag_finished(model.sink, center + QtCore.QPointF(0, 160))
    network_window.app.processEvents()
    layout = tmp_path / "stacked.json"
    view.save_layout(layout)
    restored = NetworkTopologyView(model, layout_file=layout)
    restored.wait_for_layout()
    key = restored._edge_layout_key(model.pipe, model.sink)
    assert len(restored._rendered_edge_paths[key]) == 2

    restored._on_node_drag_finished(model.src, center + QtCore.QPointF(0, 80))
    network_window.app.processEvents()
    path = restored._rendered_edge_paths[key]
    assert path[0].x() == restored._node_rects[model.pipe].right()
    assert path[-1].x() == restored._node_rects[model.sink].left()
    for a, b in restored._path_segments(path):
        assert not restored._segment_intersects_rect(a, b, restored._node_rects[model.src])


def test_moving_summary_rebuilds_all_input_paths(network_window):
    from pyqtgraph.Qt import QtCore

    class Summary(_Sink):
        extra = Component.Input(0.0)

    model = Model()
    model.a = _Source()
    model.b = _Source()
    model.summary = Summary()
    model.connect(model.a.out, model.summary.inlet)
    model.connect(model.b.out, model.summary.extra)
    model.add_network_graph(show_tab=False)
    view = NetworkTopologyView(model)
    view.wait_for_layout()
    view._snap_to_grid_enabled = False
    original = view._rendered_edge_paths
    center = view._node_rects[model.summary].center()
    upper, lower = sorted((model.a, model.b), key=lambda node: view._node_rects[node].top())
    shift = view._node_rects[lower].center() + QtCore.QPointF(0, 80) - center
    view._on_node_drag_finished(model.summary, center + shift)
    network_window.app.processEvents()

    direct = view._rendered_edge_paths[view._edge_layout_key(lower, model.summary)]
    assert len(direct) == 2
    assert direct[0].x() == direct[1].x()
    assert direct[0].y() == view._node_rects[lower].bottom()
    assert direct[1].y() == view._node_rects[model.summary].top()

    # The lower source blocks a vertical line from the upper source.
    key = view._edge_layout_key(upper, model.summary)
    path = view._rendered_edge_paths[key]
    assert path[0] == original[key][0]
    assert path[-1] == original[key][-1] + shift
    assert path[-2].x() < path[-1].x()
    assert path[-2].y() == path[-1].y()
    assert max(p.x() for p in path) < original[key][-1].x()
    assert min(p.x() for p in path) < view._node_rects[model.summary].left()


def test_orthogonal_intersections_include_boundary_and_reversed_lines():
    from pyqtgraph.Qt import QtCore

    point = QtCore.QPointF
    rect = QtCore.QRectF(1, 2, 3, 4)
    intersects = NetworkTopologyView._segment_intersects_rect
    assert intersects(point(8, 2), point(0, 2), rect)
    assert intersects(point(4, 7), point(4, 6), rect)
    assert not intersects(point(0, 0), point(0, 9), rect)
    assert not intersects(point(5, 3), point(8, 3), rect)
    assert intersects(point(0, 0), point(9, 9), rect)


def test_overview_inspects_signals_without_rerouting(monkeypatch, tmp_path):
    from esclab.plotting import OnlinePlotter

    for key in ("main_window", "tab_widget", "follow_button", "tooltip_button"):
        monkeypatch.setattr(OnlinePlotter, key, None)
    for key in ("instances", "font_targets", "tab_shortcuts"):
        monkeypatch.setattr(OnlinePlotter, key, [])
    model = _build_linear_model()
    model.src.name = "src"
    model.add_network_graph(show_tab=False)
    try:
        detail = NetworkTopologyView(model, show_connection_labels=True)
        detail.wait_for_layout()
        assert len(detail._edge_label_links) == 2
        monkeypatch.setattr(NetworkTopologyView, "OVERVIEW_EDGE_LIMIT", 1)
        view = NetworkTopologyView(model)
        view.wait_for_layout()
        assert not view._edge_label_links
        assert view._detail.isHidden()
        assert view._table.rowCount() == 3
        assert view._table_nodes == [model.src, model.pipe, model.sink]
        view._sort_order.setCurrentIndex(1)
        assert view._table_nodes == [model.pipe, model.sink, model.src]
        view._search.setText("SRC")
        assert view._table.rowCount() == 1
        assert view._table.item(0, 0).text() == "_Source"
        assert view._table.item(0, 1).text() == "src"
        assert view._signals.count() == 2
        view._regex.setChecked(True)
        view._search.setText("[")
        assert view._table.rowCount() == 0
        view._search.setText("^inlet$")
        assert view._table.rowCount() == 2
        assert view._signals.count() == 3
        view._search.clear()
        from pyqtgraph.Qt import QtCore, QtGui, QtWidgets

        def press(key):
            event = QtGui.QKeyEvent(QtCore.QEvent.KeyPress, key, QtCore.Qt.NoModifier)
            QtWidgets.QApplication.sendEvent(view._table, event)

        view._table.setCurrentCell(0, 1)
        press(QtCore.Qt.Key_Down)
        assert view._table.currentRow() == 1
        assert view._inspected_component is None
        press(QtCore.Qt.Key_Return)
        assert view._inspected_component is model.sink
        press(QtCore.Qt.Key_Up)
        assert view._inspected_component is model.sink
        press(QtCore.Qt.Key_Enter)
        assert view._inspected_component is model.pipe
        paths = view._rendered_edge_paths
        view._jump_to_node(view._indexes[model.src])
        assert view._signals.count() == 2
        assert view._signals.item(0).text() == "Outputs (1)"
        view._signals.setCurrentRow(1)
        view._sort_order.setCurrentIndex(0)
        assert view._table.currentRow() == 0
        assert "No completed step" in view._detail.toPlainText()
        assert view._node_items[model.sink].opacity() < 1
        view._signals.itemActivated.emit(view._signals.item(1))
        assert view._signals.count() == 4
        assert view._signals.item(0).text() == "Inputs (1)"
        frames = []
        monkeypatch.setattr(view, "_fit_view_to_graph", frames.append)
        view._fit_selection()
        assert all(frames[-1].contains(rect) for rect in view._node_rects.values())
        view._inspect_row(view._signals.item(1))
        assert all(frames[-1].contains(rect) for rect in view._node_rects.values())
        view._show_all()
        assert view._node_items[model.sink].opacity() == 1
        assert view._rendered_edge_paths is paths
        path = tmp_path / "network.json"
        view.save_layout(path)
        restored = NetworkTopologyView(model, layout_file=path, show_connection_labels=True)
        restored.wait_for_layout()
        assert len(restored._edge_label_links) == 2
        assert restored._node_rects == view._node_rects

        cycle = Model()
        cycle.a = _Pipe()
        cycle.b = _Pipe()
        cycle.connect(cycle.a.outlet, cycle.b.inlet)
        cycle.connect(cycle.b.outlet, cycle.a.inlet)
        cycle.add_network_graph(show_tab=False)
        graph = NetworkTopologyView(cycle)
        graph.wait_for_layout()
        assert graph._level.prefix() == ""
        assert not graph._level.keyboardTracking()
        graph._group_toggle.setChecked(True)
        graph.wait_for_layout()
        assert len(graph._members) == 1
        graph._zoom_level(1, graph.view.viewport().rect().center())
        graph.wait_for_layout()
        assert len(graph._members) == 2
        assert graph._feedback_edge_pairs == cycle._network_analysis['back_edges']
        graph._level.setValue(0)
        graph.wait_for_layout()
        assert not graph._auto.isChecked()
        graph._group_toggle.setChecked(False)
        graph.wait_for_layout()
        assert len(graph._members) == 2

        class Mixer(_Pipe):
            feed = Component.Input(0.0)

        plant = Model()
        plant.src = _Source()
        plant.mix = Mixer()
        plant.pipe = _Pipe()
        plant.sink = _Sink()
        plant.connect(plant.src.out, plant.mix.feed)
        plant.connect(plant.mix.outlet, plant.pipe.inlet)
        plant.connect(plant.pipe.outlet, plant.mix.inlet)
        plant.connect(plant.pipe.outlet, plant.sink.inlet)
        plant.add_network_graph(show_tab=False)
        grouped = NetworkTopologyView(plant)
        grouped.wait_for_layout()
        grouped._group_toggle.setChecked(True)
        grouped.wait_for_layout()
        rep = grouped._representative[plant.mix]
        grouped._on_item_selected("node", grouped._component_layout_keys[rep])
        assert grouped._detail.isHidden()
        signals = grouped._signals
        signals.setCurrentRow(1)
        assert not grouped._detail.isHidden()
        assert signals.count() == 4
        assert signals.item(0).text() == "Inputs (1)"
        assert "feed" in signals.item(1).text()
        assert signals.item(2).text() == "Outputs (1)"
        assert "_Sink" in signals.item(3).text()
        grouped._search.setText("inlet")
        assert signals.count() == 2
        assert "_Sink" in signals.item(1).text()
        grouped._search.clear()
        assert signals.count() == 4
    finally:
        OnlinePlotter.main_window.close()
        OnlinePlotter.main_window.deleteLater()
        OnlinePlotter.app.processEvents()


def test_nested_tear_levels_follow_existing_execution_order():
    from esclab.plotting.network_topology import _tear_levels

    adjacency = {0: {1, 3}, 1: {0, 2}, 2: {1}, 3: {0, 4}, 4: {3}}
    assert list(_tear_levels(((0, 1, 2, 3, 4),), adjacency)) == [
        ((0, 1, 2, 3, 4),),
        ((0,), (1, 2), (3, 4)),
        ((0,), (1,), (2,), (3,), (4,)),
    ]


def test_component_profile_times_sort_filter_and_refresh(network_window, monkeypatch):
    model = _build_linear_model()
    model.settings.profile_units = True
    model.add_network_graph(show_tab=False)
    view = NetworkTopologyView(model)
    view.wait_for_layout()
    monkeypatch.setattr(view.widget, 'isVisible', lambda: True)
    table = view._table
    assert [table.horizontalHeaderItem(i).text() for i in range(3)] == [
        'Component', 'Name', 'Time [ms]']
    assert all(table.item(row, 2).text() == '0 (0.0%)' for row in range(3))

    # Include multiple phases and display time, which must not enter the denominator.
    model._unit_profile = {
        id(model.src): (model.src, [[1, 100_000_000], [1, 400_000_000]]),
        id(model.pipe): (model.pipe, [[1, 233_000_000]]),
        id(model.sink): (model.sink, [[1, 267_000_000]]),
    }
    from esclab.simulate import _UNIT_PROFILE_BUCKETS
    for _, counters in model._unit_profile.values():
        counters.extend([[0, 0] for _ in range(len(_UNIT_PROFILE_BUCKETS) - len(counters))])
    model._display_profile = {('gui', 0): ('GUI', 'OnlinePlotter', [1, 9_000_000_000])}
    view._refresh_details()
    assert [table.item(row, 2).text() for row in range(3)] == [
        '500 (50.0%)', '233 (23.3%)', '267 (26.7%)']
    view._sort_order.setCurrentIndex(2)
    assert view._table_nodes == [model.src, model.sink, model.pipe]
    assert [table.item(row, 2).text() for row in range(3)] == [
        '500 (50.0%)', '267 (26.7%)', '233 (23.3%)']

    # Activating a timing cell must inspect the component on that row after sorting.
    table.itemActivated.emit(table.item(2, 2))
    assert view._inspected_component is model.pipe
    model._unit_profile[id(model.pipe)][1][0][1] = 1_233_000_000
    view._refresh_details()
    assert view._table_nodes == [model.pipe, model.src, model.sink]
    assert table.currentRow() == 0
    assert table.item(0, 2).text() == '1,233 (61.6%)'
    table.itemActivated.emit(table.item(0, 2))
    assert view._inspected_component is model.pipe
    view._search.setText('_Pipe')
    assert table.rowCount() == 1
    assert table.item(0, 2).text() == '1,233 (61.6%)'
    view._search.clear()

    # Ties use execution order; a filtered list keeps the whole-model denominator.
    model._unit_profile[id(model.sink)][1][0][1] = 500_000_000
    view._refresh_details()
    assert view._table_nodes == [model.pipe, model.src, model.sink]


def test_component_profile_controls_follow_setting(network_window, monkeypatch):
    model = _build_linear_model()
    model.add_network_graph(show_tab=False)
    view = NetworkTopologyView(model)
    view.wait_for_layout()
    monkeypatch.setattr(view.widget, 'isVisible', lambda: True)
    assert view._table.columnCount() == 2
    assert view._sort_order.count() == 2
    model.settings.profile_units = True
    view._refresh_details()
    assert view._table.columnCount() == 3
    assert view._sort_order.count() == 3
    view._sort_order.setCurrentIndex(2)
    assert view._table_nodes == [model.src, model.pipe, model.sink]
    model.settings.profile_units = False
    view._refresh_details()
    assert view._table.columnCount() == 2
    assert view._sort_order.count() == 2
    assert view._sort_order.currentIndex() == 0


def test_elk_geometry_and_cache():
    from math import isclose

    from esclab.plotting import OnlinePlotter
    from esclab.plotting.network_topology import request_layout

    OnlinePlotter.build_window()
    edges = ((0, 1), (1, 2), (2, 0), (0, 2), (2, 2))
    job = request_layout(4, edges, 140, 35)
    centers, routes = job.result(timeout=30)
    assert request_layout(4, edges, 140, 35) is job
    assert len(set(centers.values())) == 4
    assert set(routes) == set(edges)
    for (src, dst), points in routes.items():
        assert all(isclose(x, u, abs_tol=1e-9) or isclose(y, v, abs_tol=1e-9)
                   for (x, y), (u, v) in zip(points, points[1:]))
        for node, (x, y), offset in [(src, points[0], 70), (dst, points[-1], -70)]:
            cx, cy = centers[node]
            assert isclose(x - cx, offset, abs_tol=1e-9)
            assert abs(y - cy) <= 17.5
        assert points[1][0] > points[0][0]
        assert points[-1][0] > points[-2][0]
