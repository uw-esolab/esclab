import json
import math
import re
from html import escape
import os, sys

import numpy as np
from pyqtgraph.Qt import QtCore, QtGui, QtWidgets

from esclab.plotting.online_plotter import OnlinePlotter


def _tear_levels(sccs, adjacency):
    """Replay the planner's partition using its already ordered pivots.

    Each child SCC occupies a contiguous interval of the parent's solve order.
    Splitting all current SCCs once gives one display level.
    """
    from esclab.simulate import _tarjan

    parts = tuple(sccs)
    yield parts
    while any(len(part) > 1 for part in parts):
        children = []
        for part in parts:
            if len(part) == 1:
                children.append(part)
                continue
            children.append(part[:1])
            local = {c: i for i, c in enumerate(part[1:])}
            graph = [[local[d] for d in adjacency[c] if d in local] for c in local]
            for group in sorted(_tarjan(graph), key=min):
                start = min(group) + 1
                children.append(part[start:start + len(group)])
        parts = tuple(children)
        yield parts


class _EdgeLabelItem(QtWidgets.QGraphicsTextItem):
    """Edge label text item with built-in hover tooltip."""

    def __init__(self, display_text, tooltip_text=None, tooltip_builder=None, topology_view=None, edge_key=None):
        super().__init__(display_text)
        self.setAcceptHoverEvents(True)
        self._tooltip_builder = tooltip_builder
        self._topology_view = topology_view
        self.edge_key = edge_key
        if tooltip_text is not None:
            self.setToolTip(tooltip_text)
        self.setFlag(QtWidgets.QGraphicsItem.ItemIgnoresTransformations, True)
        self.setFlag(QtWidgets.QGraphicsItem.ItemIsMovable, True)
        self.setCursor(QtCore.Qt.OpenHandCursor)

    def hoverEnterEvent(self, event):
        if self._tooltip_builder is not None:
            self.setToolTip(self._tooltip_builder())
        super().hoverEnterEvent(event)

    def mousePressEvent(self, event):
        self.setCursor(QtCore.Qt.ClosedHandCursor)
        super().mousePressEvent(event)

    def mouseReleaseEvent(self, event):
        super().mouseReleaseEvent(event)
        self.setCursor(QtCore.Qt.OpenHandCursor)
        if self._topology_view is not None:
            self._topology_view._on_edge_label_drag_finished(self)


class _DraggableNodeItem(QtWidgets.QGraphicsPathItem):
    """A node shape that can be dragged to reposition it in the topology view."""

    def __init__(self, path, pen, brush, comp, topology_view, text_item):
        super().__init__(path)
        self.setPen(pen)
        self.setBrush(brush)
        self._comp = comp
        self._topology_view = topology_view
        self._text_item = text_item
        self.setFlags(
            QtWidgets.QGraphicsItem.ItemIsMovable
            | QtWidgets.QGraphicsItem.ItemSendsGeometryChanges
        )
        self.setCursor(QtCore.Qt.SizeAllCursor)

    def itemChange(self, change, value):
        if change == QtWidgets.QGraphicsItem.ItemPositionHasChanged:
            center = self.sceneBoundingRect().center()
            self._topology_view._center_text_item(self._text_item, center)
        return super().itemChange(change, value)

    def mousePressEvent(self, event):
        super().mousePressEvent(event)
        if self._topology_view is not None:
            layout_key = self._topology_view._component_layout_keys.get(self._comp)
            if layout_key is not None:
                self._topology_view._on_item_selected('node', layout_key)

    def mouseReleaseEvent(self, event):
        super().mouseReleaseEvent(event)
        center = self.sceneBoundingRect().center()
        self._topology_view._on_node_drag_finished(self._comp, center)


class _DraggableEdgeSegmentItem(QtWidgets.QGraphicsLineItem):
    """Invisible draggable hit target for an edge segment."""

    def __init__(self, line, edge_key, segment_index, orientation, topology_view):
        super().__init__(line)
        self._edge_key = edge_key
        self._segment_index = segment_index
        self._orientation = orientation
        self._topology_view = topology_view

        pen = QtGui.QPen(QtGui.QColor(0, 0, 0, 0))
        pen.setWidth(12)
        pen.setCosmetic(True)
        self.setPen(pen)
        self.setFlags(
            QtWidgets.QGraphicsItem.ItemIsMovable
            | QtWidgets.QGraphicsItem.ItemSendsGeometryChanges
        )
        if self._orientation == "vertical":
            self.setCursor(QtCore.Qt.SizeHorCursor)
        else:
            self.setCursor(QtCore.Qt.SizeVerCursor)
        self.setAcceptedMouseButtons(QtCore.Qt.LeftButton)
        self.setZValue(1.5)

    def hoverEnterEvent(self, event):
        self.setToolTip(self._tooltip_builder())
        super().hoverEnterEvent(event)

    def itemChange(self, change, value):
        if change == QtWidgets.QGraphicsItem.ItemPositionChange:
            pos = QtCore.QPointF(value)
            if self._orientation == "vertical":
                pos.setY(0.0)
            else:
                pos.setX(0.0)
            return pos
        return super().itemChange(change, value)

    def mousePressEvent(self, event):
        super().mousePressEvent(event)
        if self._topology_view is not None:
            self._topology_view._on_item_selected('edge', self._edge_key)

    def mouseReleaseEvent(self, event):
        super().mouseReleaseEvent(event)
        pos = self.pos()
        delta = pos.x() if self._orientation == "vertical" else pos.y()
        self._topology_view._on_edge_segment_drag_finished(
            self._edge_key,
            self._segment_index,
            delta,
        )


class _TopologyGraphicsView(QtWidgets.QGraphicsView):
    """Interactive graphics view for topology: wheel zoom + drag pan."""

    ZOOM_IN_FACTOR = 1.15
    ZOOM_OUT_FACTOR = 1.0 / ZOOM_IN_FACTOR
    MIN_SCALE = 0.02
    MAX_SCALE = 50.0

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.zoom_callback = None
        self._zoom_steps = 0.0
        self.viewport().grabGesture(QtCore.Qt.PinchGesture)
        self.transform_changed_callback = None
        self.resize_changed_callback = None
        self.show_changed_callback = None
        self.deselect_callback = None
        self._panning = False
        self._pan_start = QtCore.QPoint()
        self._pan_hbar_start = 0
        self._pan_vbar_start = 0
        self.setFocusPolicy(QtCore.Qt.StrongFocus)
        self.setTransformationAnchor(QtWidgets.QGraphicsView.AnchorUnderMouse)
        self.setResizeAnchor(QtWidgets.QGraphicsView.AnchorUnderMouse)
        self.setDragMode(QtWidgets.QGraphicsView.NoDrag)
        self.setViewportUpdateMode(QtWidgets.QGraphicsView.SmartViewportUpdate)

    def _zoom(self, factor, point):
        current = self.transform().m11()
        target = max(self.MIN_SCALE, min(self.MAX_SCALE, current * factor))
        ratio = target / current
        self.scale(ratio, ratio)
        # Accumulate small touchpad updates before changing the SCC depth.
        self._zoom_steps += math.log(ratio, self.ZOOM_IN_FACTOR)
        if abs(self._zoom_steps) >= 0.999 and self.zoom_callback:
            direction = 1 if self._zoom_steps > 0 else -1
            self._zoom_steps = math.fmod(self._zoom_steps, 1.0) if abs(self._zoom_steps) >= 1 else 0.0
            self.zoom_callback(direction, point)
        if self.transform_changed_callback:
            self.transform_changed_callback()

    def viewportEvent(self, event):
        if event.type() == QtCore.QEvent.Gesture:
            pinch = event.gesture(QtCore.Qt.PinchGesture)
            if pinch is not None:
                if pinch.changeFlags() & QtWidgets.QPinchGesture.ScaleFactorChanged:
                    self._zoom(pinch.scaleFactor(), pinch.centerPoint().toPoint())
                event.accept(pinch)
                return True
        if (event.type() == QtCore.QEvent.NativeGesture
                and event.gestureType() == QtCore.Qt.ZoomNativeGesture):
            self._zoom(max(0.1, 1.0 + event.value()), event.pos())
            event.accept()
            return True
        return super().viewportEvent(event)

    def wheelEvent(self, event):
        pixels = event.pixelDelta()
        angles = event.angleDelta()
        ctrl = event.modifiers() & QtCore.Qt.ControlModifier
        touch = (not pixels.isNull() or event.phase() != QtCore.Qt.NoScrollPhase
                 or event.source() != QtCore.Qt.MouseEventNotSynthesized or angles.x())
        if touch and not ctrl:
            # Precision pads deliver pixel deltas or synthesized wheel ticks.
            delta = pixels if not pixels.isNull() else angles / 3
            for bar, offset in ((self.horizontalScrollBar(), delta.x()),
                                (self.verticalScrollBar(), delta.y())):
                bar.setValue(bar.value() - offset)
        else:
            delta = angles.y() or pixels.y()
            self._zoom(self.ZOOM_IN_FACTOR ** (delta / 120.0), event.pos())
        event.accept()

    def mousePressEvent(self, event):
        if event.button() == QtCore.Qt.LeftButton:
            scene_pos = self.mapToScene(event.pos())
            for item in self.scene().items(scene_pos):
                if isinstance(item, (_DraggableNodeItem, _DraggableEdgeSegmentItem, _EdgeLabelItem)):
                    super().mousePressEvent(event)
                    return
            self._panning = True
            self._pan_start = event.pos()
            self._pan_hbar_start = self.horizontalScrollBar().value()
            self._pan_vbar_start = self.verticalScrollBar().value()
            self.setCursor(QtCore.Qt.ClosedHandCursor)
            if self.deselect_callback is not None:
                self.deselect_callback()
            event.accept()
            return
        super().mousePressEvent(event)

    def mouseMoveEvent(self, event):
        if self._panning:
            delta = event.pos() - self._pan_start
            self.horizontalScrollBar().setValue(self._pan_hbar_start - delta.x())
            self.verticalScrollBar().setValue(self._pan_vbar_start - delta.y())
            event.accept()
            return
        super().mouseMoveEvent(event)

    def mouseReleaseEvent(self, event):
        if event.button() == QtCore.Qt.LeftButton and self._panning:
            self._panning = False
            self.setCursor(QtCore.Qt.ArrowCursor)
            event.accept()
            return
        super().mouseReleaseEvent(event)

    def resizeEvent(self, event):
        super().resizeEvent(event)
        if self.resize_changed_callback is not None:
            self.resize_changed_callback()

    def showEvent(self, event):
        super().showEvent(event)
        if self.show_changed_callback is not None:
            self.show_changed_callback()


class NetworkTopologyView:
    OVERVIEW_EDGE_LIMIT = 60
    NODE_WIDTH = 140
    NODE_HEIGHT = 35
    SCENE_RECT_PADDING = 40.0
    RECT_COLOR = (60, 180, 200)
    INITIAL_VIEW_FIT_MARGIN = 18.0
    INITIAL_VIEW_SCALE_BOOST = 1.0
    LAYOUT_ASPECT_STRETCH_TRIGGER = 1.00
    MAX_VERTICAL_LAYOUT_STRETCH = 1.50
    CONNECTION_LABEL_SEPARATOR = "→"
    # Alternative if preferred: "▶"
    LEADER_MID_BAND_MIN = 0.40
    LEADER_MID_BAND_MAX = 0.60
    LEADER_BIAS_T_LOW = 0.35
    LEADER_BIAS_T_HIGH = 1-LEADER_BIAS_T_LOW
    LABEL_LINE_OVERLAP_PENALTY = 900.0
    PID_LAYER_X_SPACING = 250.0
    PID_LAYER_Y_SPACING = 120.0
    PID_BARYCENTRIC_SWEEPS = 4
    EDGE_ORTH_CLEARANCE = 18.0
    EDGE_ROUTE_LANE_SPACING = 12.0
    EDGE_ROUTE_LAYER_CHANNEL_SPACING = 10.0
    EDGE_NODE_AVOID_MARGIN = 6.0
    EDGE_NODE_INTERSECTION_PENALTY = 10000.0
    OVERRIDE_PATH_MAX_SEGMENTS = 8
    OVERRIDE_PATH_MAX_LENGTH_FACTOR = 2.75
    SNAP_GRID_SIZE_PX = 20.0

    def __init__(
        self,
        model,
        tab_title="Network",
        include_subnetworks=True,
        show_connection_labels=None,
        layout_file=None,
    ):
        self.model = model
        self.include_subnetworks = include_subnetworks
        analysis = model._network_analysis or {}
        self._groups = self._edge_connection_groups(analysis)
        self.show_connection_labels = bool(show_connection_labels)
        self._ordered_nodes = sorted(model._components, key=lambda c: c.name)
        self._names = self._component_label_map(self._ordered_nodes)
        self._indexes = {c: i for i, c in enumerate(self._ordered_nodes, 1)}
        self._records = [(src, dst, data) for (src, dst), group in self._groups.items()
                         for data in group]
        self._focus = None
        execution = analysis['execution']
        self._rank = {c: i for i, c in enumerate(execution.order)}
        self._scc = {c: i for i, part in enumerate(execution.sccs, 1) for c in part}
        self._levels = list(_tear_levels(execution.sccs, analysis['adjacency']))
        self._pivots = {part[0]: i for i, parts in enumerate(self._levels)
                        for part in parts if len(part) > 1}
        OnlinePlotter.build_window()

        self.view = _TopologyGraphicsView()
        self.scene = QtWidgets.QGraphicsScene(self.view)
        self._label_items = []
        self._node_label_items = []
        self._node_rects = {}
        self._node_items = {}
        self._component_layout_keys = {}
        self._override_positions = {}
        self._edge_path_overrides = {}
        self._edge_label_overrides = {}
        self._rendered_edge_paths = {}
        self._label_occupied_rects = []
        self._edge_label_links = []
        self._edge_label_link_by_item = {}
        self._connector_segments = []
        self._layout_layers = {}
        self._edge_route_offsets = {}
        self._feedback_edge_pairs = set()
        self._layout_target_aspect = None
        self._last_graph_fit_rect = None
        self._pending_refit = False
        self._snap_to_grid_enabled = True
        self._snap_grid_size_px = float(self.SNAP_GRID_SIZE_PX)
        self._snap_grid_spinbox = None
        self._initial_override_positions = {}
        self._initial_edge_path_overrides = {}
        self._initial_edge_label_overrides = {}
        self._node_color_overrides = {}
        self._edge_color_overrides = {}
        self._selected_items = set()  # (type, key)
        self._initial_node_color_overrides = {}
        self._initial_edge_color_overrides = {}
        self._color_combo = None
        self.view.setScene(self.scene)
        self.view.setRenderHint(QtGui.QPainter.Antialiasing)

        # Build a container widget with a slim toolbar above the graphics view.
        container = QtWidgets.QWidget()
        vlayout = QtWidgets.QVBoxLayout(container)
        vlayout.setContentsMargins(0, 2, 0, 0)
        vlayout.setSpacing(2)
        toolbar = QtWidgets.QWidget()
        hlayout = QtWidgets.QHBoxLayout(toolbar)
        hlayout.setContentsMargins(4, 2, 4, 2)
        hlayout.setSpacing(6)
        btn_save = QtWidgets.QPushButton("Save Layout")
        btn_load = QtWidgets.QPushButton("Load Layout")
        btn_reset = QtWidgets.QPushButton("Reset Layout")
        btn_snap = QtWidgets.QPushButton("Snap to Grid")
        lbl_grid = QtWidgets.QLabel("Grid")
        spin_grid = QtWidgets.QSpinBox()
        btn_save.setFixedHeight(22)
        btn_load.setFixedHeight(22)
        btn_reset.setFixedHeight(22)
        btn_snap.setFixedHeight(22)
        lbl_grid.setFixedHeight(22)
        spin_grid.setFixedHeight(22)
        spin_grid.setRange(1, 1000)
        spin_grid.setSingleStep(5)
        spin_grid.setSuffix(" px")
        spin_grid.setValue(int(round(self._snap_grid_size_px)))
        spin_grid.setEnabled(self._snap_to_grid_enabled)
        spin_grid.valueChanged.connect(self._set_snap_grid_size)
        btn_snap.setCheckable(True)
        btn_snap.setChecked(self._snap_to_grid_enabled)
        btn_snap.toggled.connect(self._toggle_snap_to_grid)
        self._snap_grid_spinbox = spin_grid
        btn_save.clicked.connect(self._toolbar_save)
        btn_load.clicked.connect(self._toolbar_load)
        btn_reset.clicked.connect(self._toolbar_reset)
        hlayout.addWidget(btn_save)
        hlayout.addWidget(btn_load)
        hlayout.addWidget(btn_reset)
        hlayout.addWidget(btn_snap)
        hlayout.addWidget(lbl_grid)
        hlayout.addWidget(spin_grid)
        separator = QtWidgets.QFrame()
        separator.setFrameShape(QtWidgets.QFrame.VLine)
        separator.setFrameShadow(QtWidgets.QFrame.Sunken)

        lbl_color = QtWidgets.QLabel("Color:")
        lbl_color.setFixedHeight(22)

        btn_color = QtWidgets.QPushButton()
        btn_color.setFixedSize(24, 24)
        btn_color.setEnabled(False)  # Enabled when something is selected
        btn_color.setToolTip("Choose a custom color")

        # Default appearance
        btn_color.setStyleSheet("background-color: rgb(200,200,200); border: 1px solid #666;")

        btn_color.clicked.connect(self._on_color_picker_clicked)

        self._color_combo = btn_color  # keep name to avoid refactoring elsewhere

        hlayout.addWidget(separator)
        hlayout.addWidget(lbl_color)
        hlayout.addWidget(btn_color)
        hlayout.addStretch()
        toolbar.setLayout(hlayout)
        vlayout.addWidget(toolbar)
        self._toolbar = toolbar
        splitter = QtWidgets.QSplitter(QtCore.Qt.Horizontal)
        splitter.addWidget(self.view)
        splitter.addWidget(self._build_inspector())
        splitter.setStretchFactor(0, 1)
        splitter.setSizes([1000, 410])
        vlayout.addWidget(splitter, 1)
        container.setLayout(vlayout)
        container.network_view = self.view
        OnlinePlotter.tab_widget.addTab(container, tab_title)
        OnlinePlotter.register_font_target(self)
        self.view.transform_changed_callback = self._on_view_transform_changed
        self.view.resize_changed_callback = self._on_view_resized
        self.view.show_changed_callback = self._on_view_shown
        self.view.deselect_callback = self._on_item_deselected

        if layout_file is not None:
            self._load_layout_file(layout_file)
        self._draw_topology(refit_view=True)
        QtCore.QTimer.singleShot(0, self._on_post_init_refit)
        self._capture_initial_layout_state()
        # Use the rendered baseline as the active editable state so the first
        # drag moves only the selected item instead of recomputing all others.
        self._override_positions = self._clone_position_overrides(self._initial_override_positions)
        self._edge_path_overrides = self._clone_edge_path_overrides(self._initial_edge_path_overrides)
        self._edge_label_overrides = self._clone_edge_label_overrides(self._initial_edge_label_overrides)

    def _build_inspector(self):
        panel = QtWidgets.QWidget()
        layout = QtWidgets.QVBoxLayout(panel)
        layout.setContentsMargins(6, 6, 6, 6)
        row = QtWidgets.QHBoxLayout()
        self._group_toggle = QtWidgets.QCheckBox("Group SCCs")
        self._auto = QtWidgets.QCheckBox("Zoom")
        self._auto.setChecked(True)
        self._level = QtWidgets.QSpinBox()
        self._level.setKeyboardTracking(False)
        self._auto.setToolTip("Change tear depth with the mouse wheel")
        self._level.setRange(0, len(self._levels) - 1)
        self._level.setToolTip("Set a fixed tear depth. Check Zoom to resume automatic levels.")
        self._auto.setEnabled(False)
        self._level.setEnabled(False)
        self._group_toggle.setEnabled(len(self._levels) > 1)
        self._group_toggle.toggled.connect(self._change_grouping)
        self._level.valueChanged.connect(self._manual_level)
        self.view.zoom_callback = self._zoom_level
        for control in (self._group_toggle, self._auto, QtWidgets.QLabel("Level"), self._level):
            row.addWidget(control)
        layout.addLayout(row)
        row = QtWidgets.QHBoxLayout()
        self._inspecting_group = False
        self._pattern = None
        self._filter_error = None
        self._table_nodes = None
        self._search = QtWidgets.QLineEdit()
        self._search.setPlaceholderText("Filter components and signals")
        self._search.setClearButtonEnabled(True)
        self._regex = QtWidgets.QCheckBox("Regex")
        self._search.textChanged.connect(self._filter_changed)
        self._regex.toggled.connect(self._filter_changed)
        row.addWidget(self._search, 1)
        row.addWidget(self._regex)
        fit = QtWidgets.QPushButton("Fit all")
        fit.clicked.connect(self._show_all)
        row.addWidget(fit)
        layout.addLayout(row)
        self._summary = QtWidgets.QLabel()
        self._summary.setWordWrap(True)
        self._summary.setTextFormat(QtCore.Qt.PlainText)
        self._sort_order = QtWidgets.QComboBox()
        self._sort_order.addItems(["Execution order", "Class, then name"])
        self._sort_order.currentIndexChanged.connect(self._sort_table)
        row = QtWidgets.QHBoxLayout()
        row.addWidget(self._summary, 1)
        row.addWidget(self._sort_order)
        layout.addLayout(row)
        self._table = QtWidgets.QTableWidget(0, 2)
        self._table.setHorizontalHeaderLabels(["Component class", "Component name"])
        self._table.verticalHeader().hide()
        self._table.verticalHeader().setDefaultSectionSize(23)
        self._table.horizontalHeader().setStretchLastSection(True)
        self._table.setColumnWidth(0, 155)
        self._table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
        self._table.setSelectionMode(QtWidgets.QAbstractItemView.SingleSelection)
        self._table.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        self._table.setShowGrid(False)
        self._table.setAlternatingRowColors(True)
        self._table.itemClicked.connect(self._activate_component)
        self._table.itemActivated.connect(self._activate_component)
        layout.addWidget(self._table, 2)
        self._signals = QtWidgets.QListWidget()
        self._signals.setWordWrap(True)
        self._signals.setAlternatingRowColors(True)
        self._signals.itemActivated.connect(self._follow)
        self._signals.itemClicked.connect(self._inspect_row)
        self._signals.currentItemChanged.connect(self._show_connection)
        layout.addWidget(self._signals, 2)
        self._detail = QtWidgets.QTextBrowser()
        self._detail.setMinimumHeight(90)
        self._detail.hide()
        self._detail.textChanged.connect(
            lambda: self._detail.setVisible(not self._detail.document().isEmpty()))
        layout.addWidget(self._detail, 1)
        timer = QtCore.QTimer(panel)
        timer.timeout.connect(self._refresh_details)
        timer.start(750)
        return panel

    def _title(self, c):
        return f"{type(c).__name__} | {self._names[c]}"

    def _filter_changed(self):
        query = self._search.text()
        try:
            self._pattern = re.compile(query if self._regex.isChecked() else re.escape(query),
                                       re.IGNORECASE) if query else None
            self._filter_error = None
        except re.error as exc:
            self._filter_error = str(exc)
            self._pattern = None
        # Keep searches scoped to a selected condensation group.
        if not self._inspecting_group:
            self._selected_items.clear()
            self._focus = None
            self._color_combo.setEnabled(False)
        self._update_inspector()

    def _sort_table(self):
        nodes = sorted(self._table_nodes, key=self._component_sort_key)
        self._populate_table(nodes)
        self._select_table_row(nodes)

    def _component_sort_key(self, component):
        if self._sort_order.currentIndex() == 0:
            return self._rank[component]
        return (type(component).__name__.casefold(), self._names[component].casefold(),
                self._rank[component])

    def _select_table_row(self, nodes):
        if self._inspected_component in nodes:
            row = nodes.index(self._inspected_component)
            self._table.selectRow(row)
            self._table.scrollToItem(self._table.item(row, 0), QtWidgets.QAbstractItemView.PositionAtCenter)

    def _populate_table(self, nodes):
        table = self._table
        table.clearSelection()
        if self._table_nodes == nodes:
            return
        self._table_nodes = list(nodes)
        table.setRowCount(len(nodes))
        for row, c in enumerate(nodes):
            for col, value in enumerate((type(c).__name__, self._names[c])):
                cell = QtWidgets.QTableWidgetItem(value)
                cell.setData(QtCore.Qt.UserRole, self._indexes[c])
                cell.setToolTip(self._title(c))
                table.setItem(row, col, cell)
        table.scrollToTop()

    def _fit_neighbors(self, centers):
        nodes = set(centers)
        for src, dst in self._display_groups:
            if src in centers or dst in centers:
                nodes.update((src, dst))
        if not nodes:
            return
        bounds = QtCore.QRectF()
        for c in nodes:
            bounds = bounds.united(self._node_rects[c])
        # Leave context around short chains and isolated components.
        bounds = bounds.adjusted(-60, -65, 60, 65)
        if self._fit_view_to_graph(bounds):
            scale = self.view.transform().m11()
            if scale > 1.4:
                self.view.scale(1.4 / scale, 1.4 / scale)
                self.view.centerOn(bounds.center())
            self._on_view_transform_changed()

    def _fit_selection(self):
        centers = {c for c, key in self._component_layout_keys.items()
                   if ('node', key) in self._selected_items}
        for src, dst in self._display_groups:
            if ('edge', self._edge_layout_key(src, dst)) in self._selected_items:
                centers.update((src, dst))
        self._fit_neighbors(centers)

    def _manual_level(self):
        self._auto.setChecked(False)
        self._change_grouping()

    def _zoom_level(self, direction, point):
        if not self._group_toggle.isChecked() or not self._auto.isChecked():
            return
        level = self._level.value() + direction
        if 0 <= level < len(self._levels):
            with QtCore.QSignalBlocker(self._level):
                self._level.setValue(level)
            # Preserve the node closest to the pointer across a relayout.
            here = self.view.mapToScene(point)
            anchor = min(self._node_rects, key=lambda c:
                         (self._node_rects[c].center() - here).manhattanLength())
            self._change_grouping(refit=False)
            center = self.view.mapToScene(self.view.viewport().rect().center())
            target = self._node_rects[self._representative[anchor]].center()
            self.view.centerOn(center + target - self.view.mapToScene(point))

    def _change_grouping(self, checked=None, *, refit=True):
        grouped = self._group_toggle.isChecked()
        self._auto.setEnabled(grouped)
        self._level.setEnabled(grouped)
        self._toolbar.setEnabled(not grouped)
        self._focus = None
        self._selected_items.clear()
        self._color_combo.setEnabled(False)
        self._draw_topology(refit_view=refit)

    def _show_all(self):
        self._on_item_deselected()
        self._focus = None
        self._update_inspector()
        if self._last_graph_fit_rect is not None:
            self._fit_view_to_graph(self._last_graph_fit_rect)
            self._on_view_transform_changed()

    def _activate_component(self, item):
        self._jump_to_node(item.data(QtCore.Qt.UserRole))

    def _jump_to_node(self, index):
        if index <= 0:
            self._show_all()
            return
        comp = self._ordered_nodes[index - 1]
        rep = self._representative[comp]
        self._focus = comp
        self._selected_items = {('node', self._component_layout_keys[rep])}
        self._color_combo.setEnabled(True)
        self._update_inspector()
        self._fit_neighbors({rep})

    def _inspect_row(self, item):
        _, signal = item.data(QtCore.Qt.UserRole)
        if signal is not None:
            src, dst, _ = self._records[signal]
            pair = self._representative[src], self._representative[dst]
            self._fit_neighbors(set(pair))
            for edge in self._display_groups:
                key = self._edge_layout_key(*edge)
                for item in self._edge_items.get(key, ()):
                    item.setOpacity(1.0 if edge == pair else 0.12)
            for c, node in self._node_items.items():
                opacity = 1.0 if c in pair else 0.35
                node.setOpacity(opacity)
                node._text_item.setOpacity(opacity)

    def _follow(self, item):
        target, signal = item.data(QtCore.Qt.UserRole)
        if target and signal is not None:
            self._jump_to_node(target)

    def _refresh_details(self):
        if not self._detail.isVisible():
            return
        item = self._signals.currentItem()
        if item is not None and item.data(QtCore.Qt.UserRole)[1] is not None:
            self._show_connection(item)
        elif self._inspected_component is not None:
            self._set_details(self._component_info(self._inspected_component))

    def _set_details(self, text):
        if self._detail.toPlainText() != text:
            bar = self._detail.verticalScrollBar()
            old = bar.value()
            self._detail.setPlainText(text)
            bar.setValue(old)

    def _show_connection(self, item, previous=None):
        if item is None:
            return
        _, index = item.data(QtCore.Qt.UserRole)
        if index is None:
            return
        src, dst, data = self._records[index]
        conn = data['connection']
        feedback = (src, dst) in self.model._network_analysis['back_edges']
        lines = [data['source_full'], ' -> ' + data['dest_full'],
                 'Feedback (older value)' if feedback else 'Forward',
                 f"Solve group: {conn.solve_group if conn.solve_group is not None else '-'}"]
        if conn.has_step_history:
            lines.extend([f"Last step converged: {bool(conn.last_step_is_converged)}",
                          f"Iterations: {conn.last_step_n_iter}",
                          f"Max absolute error: {np.max(conn.last_step_err_abs):.4g}",
                          f"Max relative error: {np.max(conn.last_step_err_rel):.4g}"])
        else:
            lines.append("No completed step")
        lines.append(f"Tolerances: abs {conn.tol_abs}, rel {conn.tol_rel}")
        value = np.array2string(np.asarray(conn.source.v), precision=5, threshold=8)
        lines.append(f"Source: {value} {conn.source.units}")
        self._set_details("\n".join(lines))

    def _component_info(self, c):
        lines = [self._title(c), f"Execution #{self._rank[c]+1} | SCC {self._scc[c]}"]
        if c in self._pivots:
            lines.append(f"Tear pivot at level {self._pivots[c]}")
        incoming = [d['connection'] for _, dst, d in self._records if dst is c]
        checked = [x for x in incoming if x.has_step_history]
        if checked:
            failed = sum(not x.last_step_is_converged for x in checked)
            lines.append(f"Last step: {failed}/{len(checked)} inputs unconverged")
        profile = self.model._unit_profile.get(id(c))
        if profile:
            from esclab.simulate import _UNIT_PROFILE_BUCKETS
            counters = dict(zip(_UNIT_PROFILE_BUCKETS, profile[1]))
            calls = sum(n for (phase, _), (n, _) in counters.items()
                        if phase in ('calculate', 'coupled_equations'))
            steps = counters['calculate', 'final_pass'][0]
            lines.append(f"Profiled time: {sum(t for _, t in profile[1])/1e6:.3f} ms")
            if steps:
                lines.append(f"Mean calls per timestep: {calls/steps:.2f} (includes final pass)")
        return "\n".join(lines)

    def _row(self, title, target=None, index=None):
        item = QtWidgets.QListWidgetItem(title, self._signals)
        item.setData(QtCore.Qt.UserRole, (self._indexes.get(target), index))
        if target is None:
            font = item.font()
            font.setBold(True)
            item.setFont(font)
            item.setFlags(QtCore.Qt.NoItemFlags)
        elif index is not None:
            item.setToolTip("Click for details. Double-click to visit " + self._names[target])

    def _update_inspector(self):
        selected = {c for c, key in self._component_layout_keys.items()
                    if ('node', key) in self._selected_items}
        active = bool(self._selected_items)
        visible = set(selected)
        self._signals.clear()
        self._detail.clear()
        members = {c for rep in selected for c in self._members[rep]}
        if self._focus in members:
            members = {self._focus}
        single = next(iter(members)) if len(members) == 1 else None
        self._inspected_component = single
        self._recenter_node_labels()
        for (src, dst) in self._display_groups:
            key = self._edge_layout_key(src, dst)
            related = src in selected or dst in selected or ('edge', key) in self._selected_items
            for item in self._edge_items.get(key, ()):
                item.setOpacity(1.0 if related or not active else 0.09)
            if related:
                visible.update((src, dst))
        for comp, node in self._node_items.items():
            opacity = 1.0 if comp in visible or not active else 0.16
            node.setOpacity(opacity)
            node._text_item.setOpacity(opacity)
            pen = node.pen()
            pen.setColor(QtGui.QColor(255, 170, 0) if comp in selected else QtGui.QColor(30, 30, 30))
            pen.setWidth(4 if comp in selected else 2)
            node.setPen(pen)
        browsing = not active
        self._inspecting_group = len(members) > 1
        nodes = sorted(members if self._inspecting_group else self._ordered_nodes,
                       key=self._component_sort_key)
        matches = []
        if self._filter_error:
            self._summary.setText(f"Invalid expression: {self._filter_error}")
            self._populate_table([])
            self._signals.hide()
            self._inspected_component = None
            return
        if self._pattern:
            match = self._pattern.search
            direct = {c for c in self._ordered_nodes if match(self._title(c)) or match(self._names[c])
                      or match(type(c).__name__)}
            found = set(direct)
            for i, (src, dst, data) in enumerate(self._records):
                if self._inspecting_group and (src in members) == (dst in members):
                    continue
                label = f"{data['source_full']} -> {data['dest_full']}"
                port_match = False
                for c, side in ((src, 'source'), (dst, 'dest')):
                    if match(data[side + '_full']) or match(data[side + '_short']):
                        found.add(c)
                        port_match = True
                if port_match or match(label) or src in direct or dst in direct:
                    matches.append((label, dst, i))
                    if self._inspecting_group:
                        found.update((src, dst))
            nodes = [c for c in nodes if c in found]
        self._populate_table(nodes)
        self._signals.setVisible(not browsing or bool(matches))
        self._select_table_row(nodes)
        if browsing:
            self._summary.setText(f"{len(nodes)} components | {len(self._members)} visible nodes")
            if matches:
                self._row(f"Matching connections ({len(matches)})")
                for row in matches:
                    self._row(*row)
            return
        sections = {}
        matched = {index for _, _, index in matches}
        for index, (src, dst, data) in enumerate(self._records):
            if self._inspecting_group:
                # Exactly one endpoint must belong to the selected group.
                if (src in members) == (dst in members) or (self._pattern and index not in matched):
                    continue
                directions = [('Inputs', src)] if dst in members else [('Outputs', dst)]
            elif single is None:
                pair = self._representative[src], self._representative[dst]
                if ('edge', self._edge_layout_key(*pair)) not in self._selected_items:
                    continue
                directions = [('Connections', dst)]
            else:
                directions = []
                if dst is single:
                    directions.append(('Inputs', src))
                if src is single:
                    directions.append(('Outputs', dst))
            for section, other in directions:
                label = f"{data['source_full']} -> {data['dest_full']}"
                if (src, dst) in self.model._network_analysis['back_edges']:
                    label += " [feedback]"
                sections.setdefault(section, []).append((label, other, index))
        if self._inspecting_group:
            self._summary.setText(f"{len(members)} components | "
                                  f"{len(sections.get('Inputs', []))} inputs | "
                                  f"{len(sections.get('Outputs', []))} outputs")
        else:
            self._summary.setText(self._title(single) if single else "Selected connections")
        for section in ('Inputs', 'Outputs', 'Connections'):
            rows = sections.get(section, [])
            if rows:
                self._row(f"{section} ({len(rows)})")
                for row in rows:
                    self._row(*row)
        if single:
            self._detail.setPlainText(self._component_info(single))
        elif not self._inspecting_group and self._signals.count() > 1:
            self._signals.setCurrentRow(1)

    def _on_color_picker_clicked(self):
        color = QtWidgets.QColorDialog.getColor()

        if not color.isValid():
            return

        rgb = (color.red(), color.green(), color.blue())

        for item_type, item_key in self._selected_items:
            if item_type == 'node':
                self._node_color_overrides[item_key] = rgb
            elif item_type == 'edge':
                self._edge_color_overrides[item_key] = rgb

        # Update button appearance immediately
        self._color_combo.setStyleSheet(
            f"background-color: rgb({rgb[0]},{rgb[1]},{rgb[2]}); border: 1px solid #666;"
        )

        self._draw_topology()

    def _draw_topology(self, refit_view=False):
        self.scene.clear()
        self._label_items = []
        self._node_label_items = []
        self._node_rects = {}
        self._node_items = {}
        self._component_layout_keys = {}
        self._rendered_edge_paths = {}
        self._label_occupied_rects = []
        self._edge_label_links = []
        self._edge_label_link_by_item = {}
        self._connector_segments = []
        self._layout_layers = {}
        self._edge_route_offsets = {}
        self._feedback_edge_pairs = set()
        analysis = self.model._network_analysis
        if analysis is None:
            return

        self._grouped = self._group_toggle.isChecked()
        # Condensed nodes need space for the pivot name and member count.
        self.NODE_WIDTH = 240 if self._grouped else type(self).NODE_WIDTH
        self.NODE_HEIGHT = 60 if self._grouped else type(self).NODE_HEIGHT
        self.PID_LAYER_X_SPACING = 340 if self._grouped else type(self).PID_LAYER_X_SPACING
        parts = self._levels[self._level.value()] if self._grouped else self._levels[-1]
        self._members = {part[0]: part for part in parts}
        self._representative = {c: part[0] for part in parts for c in part}
        components = list(self._members)
        if not components:
            return
        self._component_layout_keys = self._component_layout_key_map(self._ordered_nodes)
        self._component_layout_keys = {c: self._component_layout_keys[c] for c in components}
        self._display_groups = {}
        for (src, dst), group in self._groups.items():
            a, b = self._representative[src], self._representative[dst]
            if a is b and len(self._members[a]) > 1:
                continue
            self._display_groups.setdefault((a, b), []).extend(group)
        display = {'edges': [(a, b, None, None) for a, b in self._display_groups]}
        positions = self._component_positions_pid_flow(components, display)
        positions = self._stretch_layout_for_viewport(positions)
        for comp in components:
            key = self._component_layout_keys.get(comp)
            if not self._grouped and key in self._override_positions:
                x, y = self._override_positions[key]
                positions[comp] = QtCore.QPointF(x, y)
        edge_connections_by_pair = self._display_groups
        self._edge_items = {}
        edge_set = sorted(edge_connections_by_pair.keys(), key=lambda pair: (pair[0].name, pair[1].name))
        self._edge_route_offsets = self._compute_edge_route_offsets(edge_set)

        plan_colors = self._plan_color_map(analysis) if self.include_subnetworks else {}

        label_map = {c: self._names[c] for c in components}
        for comp in components:
            color = plan_colors.get(comp, QtGui.QColor(*self.RECT_COLOR))
            count = len(self._members[comp])
            if count > 1:
                label_map[comp] = f"{self._names[comp]}\nSCC ({count})"
                color = QtGui.QColor(49, 82, 144)
            self._draw_node(comp, positions[comp], label_map[comp], color)

        self._prepare_routes(edge_set)
        edge_draw_data = []
        for src, dst in edge_set:
            is_feedback = (src, dst) in self._feedback_edge_pairs
            auto_path_points = self._compute_edge_path((src, dst), self._edge_route_offsets[src, dst])
            if auto_path_points is None or len(auto_path_points) < 2:
                continue
            edge_key = self._edge_layout_key(src, dst)
            path_points = auto_path_points if self._grouped else self._apply_edge_path_override(edge_key, auto_path_points)
            if path_points is None or len(path_points) < 2:
                continue
            self._rendered_edge_paths[edge_key] = self._copy_path_points(path_points)
            label_segment = self._label_segment_for_path(path_points)
            segments = self._path_segments(path_points)
            edge_draw_data.append(
                (
                    edge_key,
                    src,
                    dst,
                    path_points,
                    label_segment,
                    segments,
                    edge_connections_by_pair.get((src, dst), ()),
                    label_map[src],
                    label_map[dst],
                    is_feedback,
                )
            )
            # Feedback loopback arcs run outside the node field — don't include
            # them in the segment registry used for forward-edge label avoidance.
            if not is_feedback:
                self._connector_segments.extend(segments)

        for edge_key, src, dst, path_points, label_segment, segments, edge_connections, src_label, dst_label, is_feedback in edge_draw_data:
            self._draw_edge(
                edge_key,
                src,
                dst,
                path_points,
                label_segment,
                segments,
                edge_connections,
                src_label,
                dst_label,
                is_feedback=is_feedback,
            )

        self._update_inspector()

        # Initial framing: fit to core graph geometry (nodes + routed edges),
        # not to label/leader extents, so the process network fills the view.
        graph_fit_rect = self.scene.itemsBoundingRect().adjusted(-20, -20, 20, 20)
        self._last_graph_fit_rect = QtCore.QRectF(graph_fit_rect)
        scene_padding = self.SCENE_RECT_PADDING
        self.view.setSceneRect(self.scene.itemsBoundingRect().adjusted(-scene_padding, -scene_padding, scene_padding, scene_padding))
        if refit_view:
            self._fit_view_to_graph(graph_fit_rect)
        self._refresh_node_label_fonts()

        # Place edge labels after fitInView so label scene extents are computed
        # with the final transform, keeping label offsets stable across zoom.
        for edge_key, src, dst, path_points, label_segment, segments, edge_connections, src_label, dst_label, is_feedback in edge_draw_data:
            if label_segment is None:
                continue
            self._draw_edge_label(
                edge_key,
                label_segment[0],
                label_segment[1],
                edge_connections,
                src_label,
                dst_label,
                own_segments=segments,
            )

        self._update_edge_leaders()

        # Expand scene bounds after labels/leaders are in place so panning can
        # still reach all annotations even though initial fit ignores them.
        self.view.setSceneRect(self.scene.itemsBoundingRect().adjusted(-scene_padding, -scene_padding, scene_padding, scene_padding))

    def _fit_view_to_graph(self, graph_fit_rect):
        """Reset the camera and fit the core graph geometry in the viewport."""
        if graph_fit_rect.isNull() or graph_fit_rect.width() <= 1e-9 or graph_fit_rect.height() <= 1e-9:
            self._pending_refit = False
            return False

        if not self.view.isVisible():
            self._pending_refit = True
            return False

        viewport = self.view.viewport().size()
        if viewport.width() <= 2 or viewport.height() <= 2:
            self._pending_refit = True
            return False

        self.view.resetTransform()
        self.view.fitInView(graph_fit_rect, QtCore.Qt.KeepAspectRatio)

        if self.INITIAL_VIEW_SCALE_BOOST > 1.0:
            boost = self.INITIAL_VIEW_SCALE_BOOST
            current_scale = self.view.transform().m11()
            max_scale = self.view.MAX_SCALE if self.view.MAX_SCALE > 0.0 else current_scale * boost
            if current_scale > 0.0:
                capped_boost = min(boost, max_scale / current_scale)
                if capped_boost > 1.0:
                    self.view.scale(capped_boost, capped_boost)
        self._pending_refit = False
        self._recenter_node_labels()
        return True

    def _on_post_init_refit(self):
        # First draw can happen before the tab gets its final viewport size.
        if self._last_graph_fit_rect is None:
            return
        self._fit_view_to_graph(self._last_graph_fit_rect)

    def _on_view_shown(self):
        if self._last_graph_fit_rect is None:
            return
        if self._pending_refit:
            self._fit_view_to_graph(self._last_graph_fit_rect)

    def _on_view_resized(self):
        if self._pending_refit and self._last_graph_fit_rect is not None:
            self._fit_view_to_graph(self._last_graph_fit_rect)

    def _stretch_layout_for_viewport(self, positions):
        """Vertically stretch wide layouts so they better fill the viewport.

        The layered process layout can be much wider than tall, which leaves
        large unused vertical space after fit-in-view. Stretching y around the
        layout centroid improves initial screen utilization while preserving left
        to right ordering and relative vertical ranks.
        """
        if not positions or len(positions) < 2:
            return positions

        xs = [point.x() for point in positions.values()]
        ys = [point.y() for point in positions.values()]
        width = (max(xs) - min(xs)) + self.NODE_WIDTH
        height = (max(ys) - min(ys)) + self.NODE_HEIGHT
        if width <= 1e-9 or height <= 1e-9:
            return positions

        graph_aspect = width / height
        if self._layout_target_aspect is None:
            viewport = self.view.viewport().size()
            viewport_width = max(1, viewport.width())
            viewport_height = max(1, viewport.height())
            target_aspect = viewport_width / viewport_height
            if target_aspect <= 1e-9:
                target_aspect = 16.0 / 9.0
            self._layout_target_aspect = float(target_aspect)
        target_aspect = self._layout_target_aspect

        if graph_aspect <= target_aspect * self.LAYOUT_ASPECT_STRETCH_TRIGGER:
            return positions

        stretch = min(self.MAX_VERTICAL_LAYOUT_STRETCH, graph_aspect / target_aspect)
        if stretch <= 1.0:
            return positions

        y_center = 0.5 * (max(ys) + min(ys))
        return {
            comp: QtCore.QPointF(point.x(), y_center + (point.y() - y_center) * stretch)
            for comp, point in positions.items()
        }

    def apply_font_size(self):
        # Re-layout edge labels so collision avoidance stays valid after font changes.
        self._draw_topology()

    def _on_view_transform_changed(self):
        self._recenter_node_labels()
        self._update_edge_leaders()

    def _refresh_node_label_fonts(self):
        font = QtGui.QFont()
        font.setPointSize(OnlinePlotter.font_size_pt)
        for text_item in self._label_items:
            text_item.setFont(font)
        self._recenter_node_labels()

    def _recenter_node_labels(self):
        for text_item, node_item in self._node_label_items:
            self._center_text_item(text_item, node_item.sceneBoundingRect().center())

    def _component_label_map(self, components):
        """Return stable, non-empty labels for all components.

        Components often have an empty `.name`; fall back to class name and add
        indices when there are duplicates.
        """
        base_names = []
        for comp in components:
            base = str(getattr(comp, "name", "") or "").strip()
            base_names.append(base)

        counts = {}
        for base in base_names:
            counts[base] = counts.get(base, 0) + 1

        seen = {}
        labels = {}
        for comp, base in zip(components, base_names):
            if counts[base] == 1:
                labels[comp] = base
                continue
            seen[base] = seen.get(base, 0) + 1
            labels[comp] = f"{base} {seen[base]}"
        return labels

    def _component_layout_key_map(self, components):
        """Return stable, unique keys for JSON layout persistence.

        Use component names when available; otherwise fall back to class names,
        and append indices when duplicates exist.
        """
        base_names = []
        for comp in components:
            base = str(getattr(comp, "name", "") or "").strip()
            base_names.append(base)

        counts = {}
        for base in base_names:
            counts[base] = counts.get(base, 0) + 1

        seen = {}
        keys = {}
        for comp, base in zip(components, base_names):
            if counts[base] == 1:
                keys[comp] = base
                continue
            seen[base] = seen.get(base, 0) + 1
            keys[comp] = f"{base}__{seen[base]}"
        return keys

    def _edge_layout_key(self, src, dst):
        src_key = self._component_layout_keys.get(src)
        dst_key = self._component_layout_keys.get(dst)
        if src_key is None:
            src_key = str(getattr(src, "name", "") or "").strip()
        if dst_key is None:
            dst_key = str(getattr(dst, "name", "") or "").strip()
        return f"{src_key}__TO__{dst_key}"

    @staticmethod
    def _copy_path_points(path_points):
        return [QtCore.QPointF(point.x(), point.y()) for point in path_points]

    def _apply_edge_path_override(self, edge_key, auto_path_points):
        override_points = self._edge_path_overrides.get(edge_key)
        if not override_points:
            return auto_path_points

        path_points = self._copy_path_points(override_points)
        if len(path_points) < 2:
            return auto_path_points

        path_points = self._reanchor_override_path(path_points, auto_path_points)
        path_points = self._orthogonalize_path(path_points)
        path_points = self._simplify_path(path_points)
        if len(path_points) < 2:
            self._edge_path_overrides.pop(edge_key, None)
            return auto_path_points

        if not self._is_override_path_reasonable(path_points, auto_path_points):
            # If an edited path becomes too indirect after large node moves,
            # drop the stale override and use a fresh simple auto route.
            self._edge_path_overrides.pop(edge_key, None)
            return auto_path_points
        return path_points

    @staticmethod
    def _path_total_length(path_points):
        return sum(QtCore.QLineF(a, b).length() for a, b in NetworkTopologyView._path_segments(path_points))

    @staticmethod
    def _has_path_self_intersection(path_points):
        segments = NetworkTopologyView._path_segments(path_points)
        n_segments = len(segments)
        if n_segments < 4:
            return False

        for i in range(n_segments):
            a1, a2 = segments[i]
            for j in range(i + 1, n_segments):
                # Adjacent segments share endpoints by construction.
                if abs(i - j) <= 1:
                    continue
                # First and last may share one endpoint on open paths.
                if i == 0 and j == n_segments - 1:
                    continue

                b1, b2 = segments[j]
                if NetworkTopologyView._segments_intersect(a1, a2, b1, b2):
                    return True
        return False

    def _is_override_path_reasonable(self, candidate_path, auto_path):
        n_candidate_segments = len(self._path_segments(candidate_path))
        if n_candidate_segments > self.OVERRIDE_PATH_MAX_SEGMENTS:
            return False

        if self._has_path_self_intersection(candidate_path):
            return False

        auto_len = self._path_total_length(auto_path)
        if auto_len <= 1e-9:
            return True
        candidate_len = self._path_total_length(candidate_path)
        if candidate_len > self.OVERRIDE_PATH_MAX_LENGTH_FACTOR * auto_len:
            return False
        return True

    @staticmethod
    def _reanchor_override_path(path_points, auto_path_points):
        """Attach an overridden path to new endpoint anchors after node moves."""
        anchored = [QtCore.QPointF(point.x(), point.y()) for point in path_points]
        auto_points = [QtCore.QPointF(point.x(), point.y()) for point in auto_path_points]
        if len(auto_points) < 2:
            return anchored

        start = auto_points[0]
        end = auto_points[-1]
        if len(anchored) < 2:
            return [QtCore.QPointF(start.x(), start.y()), QtCore.QPointF(end.x(), end.y())]

        anchored[0] = QtCore.QPointF(start.x(), start.y())
        anchored[-1] = QtCore.QPointF(end.x(), end.y())

        # Keep first/last runs aligned to the current auto-anchor orientation so
        # moving components stretches those runs instead of creating diagonals.
        if len(anchored) >= 3:
            auto_first = auto_points[1]
            if abs(auto_first.x() - start.x()) >= abs(auto_first.y() - start.y()):
                anchored[1] = QtCore.QPointF(anchored[1].x(), start.y())
            else:
                anchored[1] = QtCore.QPointF(start.x(), anchored[1].y())

            auto_last_prev = auto_points[-2]
            if abs(end.x() - auto_last_prev.x()) >= abs(end.y() - auto_last_prev.y()):
                anchored[-2] = QtCore.QPointF(anchored[-2].x(), end.y())
            else:
                anchored[-2] = QtCore.QPointF(end.x(), anchored[-2].y())

        return anchored

    @staticmethod
    def _orthogonalize_path(path_points):
        """Convert any diagonal hops into horizontal+vertical elbows."""
        if len(path_points) < 2:
            return path_points

        orth = [QtCore.QPointF(path_points[0].x(), path_points[0].y())]
        for point in path_points[1:]:
            prev = orth[-1]
            dx = point.x() - prev.x()
            dy = point.y() - prev.y()
            if abs(dx) < 1e-9 or abs(dy) < 1e-9:
                orth.append(QtCore.QPointF(point.x(), point.y()))
                continue

            # Split a diagonal segment into a Manhattan elbow.
            orth.append(QtCore.QPointF(point.x(), prev.y()))
            orth.append(QtCore.QPointF(point.x(), point.y()))

        return orth

    @staticmethod
    def _path_points_to_json(path_points):
        return [{"x": point.x(), "y": point.y()} for point in path_points]

    @staticmethod
    def _clone_position_overrides(overrides):
        return {
            key: (float(value[0]), float(value[1]))
            for key, value in overrides.items()
            if value is not None and len(value) >= 2
        }

    def _clone_edge_path_overrides(self, overrides):
        return {
            edge_key: self._copy_path_points(path_points)
            for edge_key, path_points in overrides.items()
            if path_points and len(path_points) >= 2
        }

    @staticmethod
    def _clone_edge_label_overrides(overrides):
        return {
            edge_key: {
                "signed_offset_px": float(values.get("signed_offset_px", 12.0)),
                "signed_tangent_px": float(values.get("signed_tangent_px", 0.0)),
            }
            for edge_key, values in overrides.items()
            if isinstance(values, dict)
        }

    def _capture_initial_layout_state(self):
        # Capture the exact rendered baseline geometry so Reset reproduces the
        # initial on-screen layout rather than recomputing auto layout.
        baseline_positions = {}
        for comp, rect in self._node_rects.items():
            layout_key = self._component_layout_keys.get(comp)
            if layout_key is None:
                continue
            center = rect.center()
            baseline_positions[layout_key] = (center.x(), center.y())

        baseline_edge_labels = {}
        for link in self._edge_label_links:
            edge_key = link.get("edge_key")
            if not edge_key:
                continue
            baseline_edge_labels[edge_key] = {
                "signed_offset_px": float(link.get("signed_offset_px", 12.0)),
                "signed_tangent_px": float(link.get("signed_tangent_px", 0.0)),
            }

        self._initial_override_positions = self._clone_position_overrides(baseline_positions)
        self._initial_edge_path_overrides = self._clone_edge_path_overrides(self._rendered_edge_paths)
        self._initial_edge_label_overrides = self._clone_edge_label_overrides(baseline_edge_labels)

    @staticmethod
    def _path_points_from_json(points_json):
        points = []
        for item in points_json:
            if not isinstance(item, dict):
                continue
            if "x" not in item or "y" not in item:
                continue
            points.append(QtCore.QPointF(float(item["x"]), float(item["y"])))
        return points

    def _plan_color_map(self, analysis):
        color_map = {}
        palette = [
            QtGui.QColor(*self.RECT_COLOR),
            QtGui.QColor(230, 140, 30),
            QtGui.QColor(100, 170, 90),
            QtGui.QColor(170, 90, 170),
            QtGui.QColor(190, 80, 80),
            QtGui.QColor(90, 160, 160),
        ]

        for plan_index, plan in enumerate(analysis.get("plans", [])):
            base = palette[plan_index % len(palette)]
            if plan.get("mode") == "coupled":
                base = base.darker(105)
            for comp in plan.get("components", []):
                color_map[comp] = base
        return color_map

    def _edge_connection_groups(self, analysis):
        grouped = {}
        grouped_seen = {}
        for src, dst, source_output, destination_input in analysis.get("edges", []):
            key = (src, dst)
            if key not in grouped:
                grouped[key] = []
                grouped_seen[key] = set()

            full_pair = (str(source_output.name), str(destination_input.name))
            if full_pair in grouped_seen[key]:
                continue
            grouped_seen[key].add(full_pair)

            connection = destination_input.connection
            grouped[key].append(
                {
                    "source_full": str(source_output.name),
                    "dest_full": str(destination_input.name),
                    "source_short": self._short_port_name(source_output.name),
                    "dest_short": self._short_port_name(destination_input.name),
                    "connection": connection,
                }
            )

        return {key: tuple(connections) for key, connections in grouped.items()}

    @staticmethod
    def _short_port_name(full_name):
        name = str(full_name or "")
        if "." in name:
            return name.split(".", 1)[1]
        return name

    def _component_positions_pid_flow(self, components, analysis):
        if not components:
            return {}

        order_index = {component: idx for idx, component in enumerate(components)}
        nodes = list(components)
        adjacency, reverse_adjacency = self._build_unique_adjacency(nodes, analysis, order_index)
        if all(len(neighbors) == 0 for neighbors in adjacency.values()):
            # No edges: arrange in a single row.
            return {comp: QtCore.QPointF(i * self.PID_LAYER_X_SPACING, 0.0) for i, comp in enumerate(components)}

        # Every visible group is contiguous in the execution order.
        feedback_edges = {(a, b) for a in nodes for b in adjacency[a]
                          if order_index[a] >= order_index[b]}
        self._feedback_edge_pairs = set(feedback_edges)
        reduced_adjacency, reduced_reverse = self._reduce_adjacency(adjacency, reverse_adjacency, feedback_edges)
        layers = self._assign_layers(nodes, reduced_reverse, reduced_adjacency, order_index)
        # Bring late-feeding sources forward, keeping every dependency ordered.
        for node in reversed(nodes):
            if not reduced_reverse[node] and reduced_adjacency[node]:
                layers[node] = min(layers[d] for d in reduced_adjacency[node]) - 1
        self._layout_layers = dict(layers)
        layer_buckets = self._initial_layer_buckets(nodes, layers, order_index)
        self._barycentric_reorder(layer_buckets, layers, reduced_adjacency, reduced_reverse, order_index)

        max_height = max(len(layer_nodes) for layer_nodes in layer_buckets.values())
        y_spacing = self.PID_LAYER_Y_SPACING
        if max_height >= 8:
            y_spacing *= 0.9
        if max_height >= 12:
            y_spacing *= 0.85

        layer_y_positions = self._compute_layered_y_positions(
            layer_buckets,
            reduced_reverse,
            reduced_adjacency,
            layers,
            y_spacing,
            order_index,
        )

        positions = {}
        for layer_id in sorted(layer_buckets):
            layer_nodes = layer_buckets[layer_id]
            for rank, component in enumerate(layer_nodes):
                x = layer_id * self.PID_LAYER_X_SPACING
                y = layer_y_positions.get(component)
                if y is None:
                    n_layer = len(layer_nodes)
                    y = (rank - (n_layer - 1) * 0.5) * y_spacing
                positions[component] = QtCore.QPointF(x, y)

        return positions

    @staticmethod
    def _compute_layered_y_positions(layer_buckets, reverse_adjacency, adjacency, layers, y_spacing, order_index):
        y_positions = {}

        for layer_id in sorted(layer_buckets):
            layer_nodes = list(layer_buckets[layer_id])
            if not layer_nodes:
                continue

            n_layer = len(layer_nodes)
            default_targets = {
                node: (idx - (n_layer - 1) * 0.5) * y_spacing
                for idx, node in enumerate(layer_nodes)
            }

            targets = []
            for rank_index, node in enumerate(layer_nodes):
                preds = [pred for pred in reverse_adjacency[node] if pred in y_positions]
                if preds:
                    pred_mean = sum(y_positions[pred] for pred in preds) / float(len(preds))

                    branch_targets = []
                    for pred in sorted(preds, key=lambda item: order_index[item]):
                        pred_y = y_positions[pred]
                        siblings = [
                            child
                            for child in adjacency[pred]
                            if layers.get(child) == layer_id
                        ]
                        siblings.sort(key=lambda item: order_index[item])
                        if len(siblings) > 1 and node in siblings:
                            sibling_rank = siblings.index(node) - (len(siblings) - 1) * 0.5
                            branch_targets.append(pred_y + sibling_rank * y_spacing)
                        else:
                            branch_targets.append(pred_y)

                    branch_mean = sum(branch_targets) / float(len(branch_targets))
                    target = 0.65 * branch_mean + 0.20 * pred_mean + 0.15 * default_targets[node]
                else:
                    target = default_targets[node]
                targets.append((target, rank_index, node))

            targets.sort(key=lambda item: (item[0], item[1]))

            assigned = []
            assigned_targets = []
            for target, _rank_index, node in targets:
                y_val = target
                if assigned and y_val - assigned[-1][0] < y_spacing:
                    y_val = assigned[-1][0] + y_spacing
                assigned.append((y_val, node))
                assigned_targets.append(target)

            center_target = sum(assigned_targets) / float(len(assigned_targets))
            center_assigned = sum(y for y, _node in assigned) / float(len(assigned))
            shift = center_target - center_assigned

            for y_val, node in assigned:
                y_positions[node] = y_val + shift

        if len(y_positions) > 1:
            y_vals = list(y_positions.values())
            y_min = min(y_vals)
            y_max = max(y_vals)
            current_span = y_max - y_min
            target_span = y_spacing * max(2.0, min(12.0, 1.5 + 0.75 * math.sqrt(len(y_positions))))

            if current_span > 1e-9 and current_span < target_span:
                center = 0.5 * (y_min + y_max)
                scale = target_span / current_span
                for node in list(y_positions.keys()):
                    y_positions[node] = center + (y_positions[node] - center) * scale
            elif current_span <= 1e-9:
                # Degenerate case: all nodes collapsed into one y-level.
                for node in y_positions:
                    layer_id = layers.get(node, 0)
                    y_positions[node] = ((layer_id % 5) - 2.0) * (0.5 * y_spacing)

        return y_positions

    def _compute_edge_route_offsets(self, edge_set):
        outgoing = {}
        incoming = {}
        for src, dst in edge_set:
            outgoing.setdefault(src, []).append(dst)
            incoming.setdefault(dst, []).append(src)

        out_rank = {
            src: self._centered_rank_map(sorted(dsts, key=lambda comp: comp.name))
            for src, dsts in outgoing.items()
        }
        in_rank = {
            dst: self._centered_rank_map(sorted(srcs, key=lambda comp: comp.name))
            for dst, srcs in incoming.items()
        }

        layer_pair_edges = {}
        for src, dst in edge_set:
            src_layer = self._layout_layers.get(src, 0)
            dst_layer = self._layout_layers.get(dst, 0)
            layer_pair_edges.setdefault((src_layer, dst_layer), []).append((src, dst))

        pair_rank = {}
        for pair_key, edges in layer_pair_edges.items():
            sorted_edges = sorted(edges, key=lambda edge: (edge[0].name, edge[1].name))
            n_edges = len(sorted_edges)
            for idx, edge in enumerate(sorted_edges):
                pair_rank[edge] = idx - (n_edges - 1) * 0.5

        offsets = {}
        for src, dst in edge_set:
            src_rank = out_rank.get(src, {}).get(dst, 0.0)
            dst_rank = in_rank.get(dst, {}).get(src, 0.0)
            base = (src_rank + dst_rank) * self.EDGE_ROUTE_LANE_SPACING
            base += pair_rank.get((src, dst), 0.0) * self.EDGE_ROUTE_LAYER_CHANNEL_SPACING

            src_layer = self._layout_layers.get(src, 0)
            dst_layer = self._layout_layers.get(dst, 0)
            if dst_layer <= src_layer:
                # Backward/cycle edges get a larger offset lane to avoid stacking.
                if abs(base) < 1e-9:
                    base = self.EDGE_ROUTE_LANE_SPACING
                base *= 1.4

            offsets[(src, dst)] = base

        return offsets

    @staticmethod
    def _centered_rank_map(items):
        n_items = len(items)
        return {item: idx - (n_items - 1) * 0.5 for idx, item in enumerate(items)}

    @staticmethod
    def _build_unique_adjacency(nodes, analysis, order_index):
        adjacency = {node: set() for node in nodes}
        reverse_adjacency = {node: set() for node in nodes}
        dedupe = set()

        for src, dst, _source_output, _destination_input in analysis.get("edges", []):
            if src not in adjacency or dst not in adjacency:
                continue
            key = (order_index[src], order_index[dst])
            if key in dedupe:
                continue
            dedupe.add(key)
            adjacency[src].add(dst)
            reverse_adjacency[dst].add(src)

        return adjacency, reverse_adjacency

    @staticmethod
    def _reduce_adjacency(adjacency, reverse_adjacency, feedback_edges):
        reduced_adjacency = {node: set() for node in adjacency}
        reduced_reverse = {node: set() for node in reverse_adjacency}

        for src, neighbors in adjacency.items():
            for dst in neighbors:
                if (src, dst) in feedback_edges:
                    continue
                reduced_adjacency[src].add(dst)
                reduced_reverse[dst].add(src)

        return reduced_adjacency, reduced_reverse

    @staticmethod
    def _assign_layers(nodes, reverse_adjacency, adjacency, order_index):
        in_degree = {node: len(reverse_adjacency[node]) for node in nodes}
        queue = [node for node in nodes if in_degree[node] == 0]
        queue.sort(key=lambda item: order_index[item])

        topo_order = []
        while queue:
            node = queue.pop(0)
            topo_order.append(node)
            for neighbor in sorted(adjacency[node], key=lambda item: order_index[item]):
                in_degree[neighbor] -= 1
                if in_degree[neighbor] == 0:
                    queue.append(neighbor)
            queue.sort(key=lambda item: order_index[item])

        if len(topo_order) < len(nodes):
            emitted = set(topo_order)
            topo_order.extend(node for node in nodes if node not in emitted)

        layers = {node: 0 for node in nodes}
        for node in topo_order:
            preds = reverse_adjacency[node]
            if preds:
                layers[node] = max(layers[pred] + 1 for pred in preds)
        return layers

    @staticmethod
    def _initial_layer_buckets(nodes, layers, order_index):
        buckets = {}
        for node in nodes:
            buckets.setdefault(layers[node], []).append(node)
        for layer_id in buckets:
            buckets[layer_id].sort(key=lambda item: order_index[item])
        return buckets

    def _barycentric_reorder(self, layer_buckets, layers, adjacency, reverse_adjacency, order_index):
        max_layer = max(layer_buckets) if layer_buckets else -1
        if max_layer <= 0:
            return

        for _ in range(self.PID_BARYCENTRIC_SWEEPS):
            for layer_id in range(1, max_layer + 1):
                previous_layer = layer_buckets.get(layer_id - 1, [])
                if not previous_layer:
                    continue
                previous_rank = {node: idx for idx, node in enumerate(previous_layer)}
                self._reorder_layer(
                    layer_buckets,
                    layer_id,
                    previous_rank,
                    reverse_adjacency,
                    layers,
                    layer_id - 1,
                    order_index,
                )

            for layer_id in range(max_layer - 1, -1, -1):
                next_layer = layer_buckets.get(layer_id + 1, [])
                if not next_layer:
                    continue
                next_rank = {node: idx for idx, node in enumerate(next_layer)}
                self._reorder_layer(
                    layer_buckets,
                    layer_id,
                    next_rank,
                    adjacency,
                    layers,
                    layer_id + 1,
                    order_index,
                )

            self._local_swap_improvement(layer_buckets, layers, adjacency, reverse_adjacency)

    @staticmethod
    def _reorder_layer(layer_buckets, layer_id, neighbor_rank, connectivity, layers, expected_neighbor_layer, order_index):
        layer_nodes = list(layer_buckets.get(layer_id, []))
        if len(layer_nodes) <= 1:
            return

        old_rank = {node: idx for idx, node in enumerate(layer_nodes)}

        def barycenter(node):
            neighbors = [
                neighbor
                for neighbor in connectivity[node]
                if layers.get(neighbor) == expected_neighbor_layer and neighbor in neighbor_rank
            ]
            if not neighbors:
                return float(old_rank[node])
            return float(sum(neighbor_rank[neighbor] for neighbor in neighbors)) / float(len(neighbors))

        layer_nodes.sort(key=lambda node: (barycenter(node), old_rank[node], order_index[node]))
        layer_buckets[layer_id] = layer_nodes

    def _local_swap_improvement(self, layer_buckets, layers, adjacency, reverse_adjacency):
        if not layer_buckets:
            return

        for layer_id in sorted(layer_buckets):
            layer_nodes = list(layer_buckets[layer_id])
            if len(layer_nodes) <= 2:
                continue

            improved = True
            while improved:
                improved = False
                idx = 0
                while idx < len(layer_nodes) - 1:
                    base_score = self._layer_crossing_score(
                        layer_id,
                        layer_nodes,
                        layer_buckets,
                        layers,
                        adjacency,
                        reverse_adjacency,
                    )

                    candidate_nodes = list(layer_nodes)
                    candidate_nodes[idx], candidate_nodes[idx + 1] = candidate_nodes[idx + 1], candidate_nodes[idx]
                    candidate_score = self._layer_crossing_score(
                        layer_id,
                        candidate_nodes,
                        layer_buckets,
                        layers,
                        adjacency,
                        reverse_adjacency,
                    )

                    if candidate_score < base_score:
                        layer_nodes = candidate_nodes
                        improved = True
                    idx += 1

            layer_buckets[layer_id] = layer_nodes

    @staticmethod
    def _layer_crossing_score(layer_id, layer_nodes, layer_buckets, layers, adjacency, reverse_adjacency):
        rank_current = {node: idx for idx, node in enumerate(layer_nodes)}
        score = 0

        prev_nodes = layer_buckets.get(layer_id - 1, [])
        if prev_nodes:
            rank_prev = {node: idx for idx, node in enumerate(prev_nodes)}
            edge_pairs = []
            for src in prev_nodes:
                for dst in adjacency[src]:
                    if layers.get(dst) == layer_id and dst in rank_current:
                        edge_pairs.append((rank_prev[src], rank_current[dst]))
            score += NetworkTopologyView._count_pair_crossings(edge_pairs)

        next_nodes = layer_buckets.get(layer_id + 1, [])
        if next_nodes:
            rank_next = {node: idx for idx, node in enumerate(next_nodes)}
            edge_pairs = []
            for src in layer_nodes:
                for dst in adjacency[src]:
                    if layers.get(dst) == layer_id + 1 and dst in rank_next:
                        edge_pairs.append((rank_current[src], rank_next[dst]))
            score += NetworkTopologyView._count_pair_crossings(edge_pairs)

            # Also consider reverse links from next layer to current for coupled graphs.
            edge_pairs = []
            for dst in layer_nodes:
                for src in reverse_adjacency[dst]:
                    if layers.get(src) == layer_id + 1 and src in rank_next:
                        edge_pairs.append((rank_current[dst], rank_next[src]))
            score += NetworkTopologyView._count_pair_crossings(edge_pairs)

        return score

    @staticmethod
    def _count_pair_crossings(edge_pairs):
        crossings = 0
        n = len(edge_pairs)
        for i in range(n):
            a1, b1 = edge_pairs[i]
            for j in range(i + 1, n):
                a2, b2 = edge_pairs[j]
                if (a1 - a2) * (b1 - b2) < 0:
                    crossings += 1
        return crossings

    @staticmethod
    def _ideal_text_color(rgb):
        r, g, b = rgb
        # Standard luminance formula
        luminance = 0.299 * r + 0.587 * g + 0.114 * b
        return QtGui.QColor(0, 0, 0) if luminance > 160 else QtGui.QColor(255, 255, 255)

    def _draw_node(self, component, center, label, color):
        width = self.NODE_WIDTH
        height = self.NODE_HEIGHT
        rect = QtCore.QRectF(center.x() - width / 2, center.y() - height / 2, width, height)
        layout_key = self._component_layout_keys.get(component)
        override_rgb = self._node_color_overrides.get(layout_key)
        if override_rgb is not None:
            color = QtGui.QColor(*override_rgb)
        is_selected = ('node', layout_key) in self._selected_items
        pen = QtGui.QPen(QtGui.QColor(255, 200, 0) if is_selected else QtGui.QColor(30, 30, 30))
        pen.setWidth(3 if is_selected else 2)
        brush = QtGui.QBrush(color)
        path = QtGui.QPainterPath()
        path.addRoundedRect(rect, 10, 10)
        self._node_rects[component] = rect

        text = QtWidgets.QGraphicsTextItem(label)
        rgb = (color.red(), color.green(), color.blue())
        text_color = self._ideal_text_color(rgb)
        text.setDefaultTextColor(text_color)
        text.setFlag(QtWidgets.QGraphicsItem.ItemIgnoresTransformations, True)
        text.setZValue(2.0)
        font = QtGui.QFont()
        font.setPointSize(OnlinePlotter.font_size_pt)
        text.setFont(font)
        self.scene.addItem(text)

        node_item = _DraggableNodeItem(path, pen, brush, component, self, text)
        node_item.setZValue(1.0)
        self.scene.addItem(node_item)
        node_item.setToolTip(escape(label))
        text.setAcceptedMouseButtons(QtCore.Qt.NoButton)
        if self._grouped:
            node_item.setFlag(QtWidgets.QGraphicsItem.ItemIsMovable, False)
            node_item.setFlag(QtWidgets.QGraphicsItem.ItemIsSelectable, True)
        self._node_items[component] = node_item
        self._label_items.append(text)
        self._node_label_items.append((text, node_item))
        self._center_text_item(text, center)

    def _center_text_item(self, text_item, center):
        # ItemIgnoresTransformations keeps text in device-space size; convert the
        # local text extents to scene-space by dividing by current view scale.
        text_rect = text_item.boundingRect()
        sx = abs(self.view.transform().m11())
        sy = abs(self.view.transform().m22())
        if sx < 1e-9:
            sx = 1.0
        if sy < 1e-9:
            sy = 1.0

        if self._grouped or self._selected_items:
            scale = min(1.0, (self.NODE_WIDTH - 8) * sx / max(1, text_rect.width()),
                        (self.NODE_HEIGHT - 4) * sy / max(1, text_rect.height()))
            text_item.setScale(scale)
            text_item.setVisible(scale >= 0.45)
            text_rect = text_item.mapRectToParent(text_rect)
        else:
            text_item.setScale(1.0)
            text_item.setVisible(sx >= 0.48)
        dx = 0.5 * text_rect.width() / sx
        dy = 0.5 * text_rect.height() / sy
        text_item.setPos(center.x() - dx, center.y() - dy)

    def _prepare_routes(self, edges):
        """Fan connections out in neighbor order on both sides of each node."""
        self._horizontal_runs = []
        self._ports = {}
        for side in (0, 1):
            by_node = {}
            for edge in edges:
                by_node.setdefault(edge[side], []).append(edge)
            for node, group in by_node.items():
                rect = self._node_rects[node]
                group.sort(key=lambda e: self._node_rects[e[1-side]].center().y())
                step = min(10, (rect.height() - 14) / max(1, len(group) - 1))
                for i, edge in enumerate(group):
                    offset = i - (len(group) - 1) / 2
                    y = rect.center().y() + offset * step
                    self._ports[edge, side] = QtCore.QPointF(
                        rect.right() if side == 0 else rect.left(), y)

    @staticmethod
    def _nearest_lane(preferred, intervals):
        """Find the nearest free coordinate outside a union of open intervals."""
        lower = upper = preferred
        for lo, hi in sorted(intervals, reverse=True):
            if lo < lower < hi:
                lower = lo
        for lo, hi in sorted(intervals):
            if lo < upper < hi:
                upper = hi
        return min((lower, upper), key=lambda value: abs(value - preferred))

    def _compute_edge_path(self, edge, route_offset):
        """Use the gutters next to the ports and a clear horizontal channel."""
        start, end = self._ports[edge, 0], self._ports[edge, 1]
        x0, y0 = start.x(), start.y()
        x1, y1 = end.x(), end.y()
        gap = x1 - x0
        offset = max(-24, min(24, route_offset))
        point = QtCore.QPointF
        # Adjacent layers need only one vertical segment in their shared gap.
        if 36 <= gap <= self.PID_LAYER_X_SPACING - self.NODE_WIDTH + 1:
            x = (x0 + x1) / 2 + max(18-gap/2, min(gap/2-18, offset))
            return self._simplify_path([start, point(x, y0), point(x, y1), end])

        out_x = x0 + 30 + offset * 0.5
        in_x = x1 - 30 + offset * 0.5
        left, right = sorted((out_x, in_x))
        blocked = [(r.top() - 10, r.bottom() + 10) for r in self._node_rects.values()
                   if r.left() - 6 < right and r.right() + 6 > left]
        blocked.extend((y - 7, y + 7) for a, b, y in self._horizontal_runs
                       if a < right and b > left)
        # Prefer a three-segment path, then the shortest clear detour.
        y = next((v for v in (y0, y1) if not any(a < v < b for a, b in blocked)), None)
        if y is None:
            y = self._nearest_lane((y0 + y1) / 2, blocked)
        self._horizontal_runs.append((left, right, y))
        return self._simplify_path([start, point(out_x, y0), point(out_x, y),
                                    point(in_x, y), point(in_x, y1), end])

    def _path_intersects_rects(self, path_points, rects):
        for seg_start, seg_end in self._path_segments(path_points):
            for rect in rects:
                if self._segment_intersects_rect(seg_start, seg_end, rect):
                    return True
        return False

    @staticmethod
    def _simplify_path(path_points):
        if not path_points:
            return []

        simplified = [path_points[0]]
        for point in path_points[1:]:
            prev = simplified[-1]
            if abs(point.x() - prev.x()) < 1e-9 and abs(point.y() - prev.y()) < 1e-9:
                continue
            simplified.append(point)

        if len(simplified) <= 2:
            return simplified

        pruned = [simplified[0]]
        for idx in range(1, len(simplified) - 1):
            a = pruned[-1]
            b = simplified[idx]
            c = simplified[idx + 1]
            collinear_x = abs(a.x() - b.x()) < 1e-9 and abs(b.x() - c.x()) < 1e-9
            collinear_y = abs(a.y() - b.y()) < 1e-9 and abs(b.y() - c.y()) < 1e-9
            if collinear_x or collinear_y:
                continue
            pruned.append(b)
        pruned.append(simplified[-1])
        return pruned

    @staticmethod
    def _path_segments(path_points):
        segments = []
        for idx in range(len(path_points) - 1):
            a = path_points[idx]
            b = path_points[idx + 1]
            if QtCore.QLineF(a, b).length() >= 1e-9:
                segments.append((a, b))
        return segments

    @staticmethod
    def _label_segment_for_path(path_points):
        segments = NetworkTopologyView._path_segments(path_points)
        if not segments:
            return None
        return max(segments, key=lambda seg: QtCore.QLineF(seg[0], seg[1]).length())

    def _draw_edge(self, edge_key, src_component, dst_component, path_points, label_segment, own_segments, edge_connections, src_object_label, dst_object_label, is_feedback=False):
        is_selected = ('edge', edge_key) in self._selected_items
        override_rgb = self._edge_color_overrides.get(edge_key)
        if is_feedback:
            base_color = QtGui.QColor(*override_rgb) if override_rgb is not None else QtGui.QColor(140, 140, 140)
            line_pen = QtGui.QPen(base_color)
            line_pen.setWidth(2)
            line_pen.setStyle(QtCore.Qt.DashLine)
        else:
            base_color = QtGui.QColor(*override_rgb) if override_rgb is not None else QtGui.QColor(70, 70, 70)
            line_pen = QtGui.QPen(base_color)
            line_pen.setWidth(2)

        if len(path_points) < 2:
            return

        items = self._edge_items[edge_key] = []
        segments = self._path_segments(path_points)
        n_segments = len(segments)
        if is_selected:
            glow_pen = QtGui.QPen(QtGui.QColor(255, 200, 0, 200))
            glow_pen.setWidth(6)
            for seg_start, seg_end in segments:
                glow_item = self.scene.addLine(QtCore.QLineF(seg_start, seg_end), glow_pen)
                glow_item.setZValue(0.8)
        for segment_index, (seg_start, seg_end) in enumerate(segments):
            items.append(self.scene.addLine(QtCore.QLineF(seg_start, seg_end), line_pen))

            # Always allow selection, but only allow dragging on internal segments
            is_endpoint = (segment_index == 0 or segment_index == n_segments - 1)

            dx = abs(seg_end.x() - seg_start.x())
            dy = abs(seg_end.y() - seg_start.y())

            if dx < 1e-9 and dy < 1e-9:
                continue

            orientation = "vertical" if dx < dy else "horizontal"

            drag_item = _DraggableEdgeSegmentItem(
                QtCore.QLineF(seg_start, seg_end),
                edge_key,
                segment_index,
                orientation,
                self,
            )

            # Disable movement for endpoint segments (selection only)
            if is_endpoint or self._grouped:
                drag_item.setFlags(QtWidgets.QGraphicsItem.ItemIsSelectable)

            drag_item._tooltip_builder = lambda: self._build_tooltip_html(
                src_object_label, dst_object_label, edge_connections)
            drag_item.setAcceptHoverEvents(True)
            self.scene.addItem(drag_item)

        arrow_start = path_points[-2]
        arrow_end = path_points[-1]
        items.append(self._draw_arrowhead(arrow_start, arrow_end))

        path = QtGui.QPainterPath()
        path.moveTo(path_points[0])
        for pt in path_points[1:]:
            path.lineTo(pt)

        hit_item = QtWidgets.QGraphicsPathItem(path)

        # invisible but thick for easy clicking
        pen = QtGui.QPen(QtGui.QColor(0, 0, 0, 0))
        pen.setWidth(12)
        pen.setCosmetic(True)
        hit_item.setPen(pen)

        hit_item.setAcceptedMouseButtons(QtCore.Qt.LeftButton)
        hit_item.setZValue(0.9)  # below nodes (1.0), above background

        # attach selection behavior
        def mousePressEvent(event, ek=edge_key, view=self, item=hit_item):
            scene_pos = event.scenePos()

            # If clicking on a label, let it handle the event
            for obj in view.scene.items(scene_pos):
                if isinstance(obj, _EdgeLabelItem):
                    event.ignore()
                    return

            view._on_item_selected('edge', ek)
            view._fit_selection()
            event.accept()

        hit_item.mousePressEvent = mousePressEvent

        self.scene.addItem(hit_item)


        # Edge labels are drawn in a separate pass after fitInView.

    def _draw_edge_label(self, edge_key, start, end, edge_connections, src_object_label, dst_object_label, own_segments=None):
        if self._grouped or not self.show_connection_labels or not edge_connections:
            return

        display_labels = [
            (
                f"{conn['source_short']} "
                f"{self.CONNECTION_LABEL_SEPARATOR} "
                f"{conn['dest_short']}"
            )
            for conn in edge_connections
        ]

        display_text = self._build_smart_label_text(display_labels)
        tooltip_builder = lambda src=src_object_label, dst=dst_object_label, conns=edge_connections: self._build_tooltip_html(src, dst, conns)
        text_item = _EdgeLabelItem(display_text, tooltip_builder=tooltip_builder, topology_view=self, edge_key=edge_key)
        self.scene.addItem(text_item)
        text_item.setDefaultTextColor(QtGui.QColor(20, 20, 20))

        font = QtGui.QFont()
        font.setPointSize(OnlinePlotter.font_size_pt)
        text_item.setFont(font)

        self._label_items.append(text_item)

        line = QtCore.QLineF(start, end)
        length = line.length()
        if length < 1e-9:
            return

        mid = QtCore.QPointF((start.x() + end.x()) * 0.5, (start.y() + end.y()) * 0.5)
        nx = -line.dy() / length
        ny = line.dx() / length
        sx = abs(self.view.transform().m11())
        sy = abs(self.view.transform().m22())
        if sx < 1e-9:
            sx = 1.0
        if sy < 1e-9:
            sy = 1.0
        scale_mean = 0.5 * (sx + sy)
        if scale_mean < 1e-9:
            scale_mean = 1.0

        # Keep initial gap roughly constant in device pixels.
        normal_offset_px = 12.0
        normal_offset_scene = normal_offset_px / scale_mean
        center = QtCore.QPointF(mid.x() + nx * normal_offset_scene, mid.y() + ny * normal_offset_scene)

        text_rect = text_item.boundingRect()
        scene_text_rect = QtCore.QRectF(0.0, 0.0, text_rect.width() / sx, text_rect.height() / sy)
        placed_rect = self._place_label_rect(center, scene_text_rect, nx, ny, own_segments=own_segments)
        text_item.setPos(placed_rect.left(), placed_rect.top())

        placed_center = placed_rect.center()
        tx = ny
        ty = -nx
        signed_scene_offset = (placed_center.x() - mid.x()) * nx + (placed_center.y() - mid.y()) * ny
        signed_scene_tangent = (placed_center.x() - mid.x()) * tx + (placed_center.y() - mid.y()) * ty
        signed_offset_px = signed_scene_offset * scale_mean
        signed_tangent_px = signed_scene_tangent * scale_mean
        link = self._register_edge_leader(
            text_item,
            start,
            end,
            edge_key=edge_key,
            signed_offset_px=signed_offset_px,
            signed_tangent_px=signed_tangent_px,
        )
        override = self._edge_label_overrides.get(edge_key)
        if override is not None:
            link["signed_offset_px"] = float(override.get("signed_offset_px", link["signed_offset_px"]))
            link["signed_tangent_px"] = float(override.get("signed_tangent_px", link["signed_tangent_px"]))
            self._update_one_edge_leader(link)

        visual_rect = self._label_visual_rect_in_scene(text_item)
        self._label_occupied_rects.append(self._expand_rect(visual_rect, 4.0))

    def _register_edge_leader(self, text_item, line_start, line_end, edge_key=None, signed_offset_px=12.0, signed_tangent_px=0.0):
        pen = QtGui.QPen(QtGui.QColor(150, 150, 150, 210))
        pen.setWidth(1)
        leader_item = self.scene.addLine(QtCore.QLineF(line_start, line_start), pen)
        link = {
            "text_item": text_item,
            "leader_item": leader_item,
            "edge_key": edge_key,
            "line_start": QtCore.QPointF(line_start.x(), line_start.y()),
            "line_end": QtCore.QPointF(line_end.x(), line_end.y()),
            "signed_offset_px": float(signed_offset_px),
            "signed_tangent_px": float(signed_tangent_px),
        }
        self._edge_label_links.append(link)
        self._edge_label_link_by_item[text_item] = link
        return link

    def _update_edge_leaders(self):
        for link in self._edge_label_links:
            self._update_one_edge_leader(link)

    def _update_one_edge_leader(self, link):
        self._reposition_edge_label_for_zoom(link)

        text_item = link["text_item"]
        line_start = link["line_start"]
        line_end = link["line_end"]

        label_rect = self._label_visual_rect_in_scene(text_item)
        label_center = label_rect.center()
        anchor = self._leader_anchor_point(label_center, line_start, line_end)
        leader_start = self._ray_exit_rect(label_rect, label_center, anchor)

        line_item = link["leader_item"]
        if QtCore.QLineF(leader_start, anchor).length() < 3.0:
            line_item.setVisible(False)
            return

        line_item.setVisible(True)
        line_item.setLine(QtCore.QLineF(leader_start, anchor))

    def _reposition_edge_label_for_zoom(self, link):
        text_item = link["text_item"]
        line_start = link["line_start"]
        line_end = link["line_end"]

        line = QtCore.QLineF(line_start, line_end)
        length = line.length()
        if length < 1e-9:
            return

        sx = abs(self.view.transform().m11())
        sy = abs(self.view.transform().m22())
        if sx < 1e-9:
            sx = 1.0
        if sy < 1e-9:
            sy = 1.0

        scale_mean = 0.5 * (sx + sy)
        if scale_mean < 1e-9:
            scale_mean = 1.0

        vx = line_end.x() - line_start.x()
        vy = line_end.y() - line_start.y()
        nx = -vy / length
        ny = vx / length
        tx = ny
        ty = -nx
        signed_scene_offset = float(link.get("signed_offset_px", 12.0)) / scale_mean
        signed_scene_tangent = float(link.get("signed_tangent_px", 0.0)) / scale_mean

        mid = QtCore.QPointF((line_start.x() + line_end.x()) * 0.5, (line_start.y() + line_end.y()) * 0.5)
        label_center = QtCore.QPointF(
            mid.x() + nx * signed_scene_offset + tx * signed_scene_tangent,
            mid.y() + ny * signed_scene_offset + ty * signed_scene_tangent,
        )

        text_rect = text_item.boundingRect()
        scene_w = text_rect.width() / sx
        scene_h = text_rect.height() / sy
        text_item.setPos(label_center.x() - 0.5 * scene_w, label_center.y() - 0.5 * scene_h)

    def _label_visual_rect_in_scene(self, text_item):
        """Return the label's rendered scene rect accounting for ignore-transform mode."""
        rect = text_item.boundingRect()
        sx = abs(self.view.transform().m11())
        sy = abs(self.view.transform().m22())
        if sx < 1e-9:
            sx = 1.0
        if sy < 1e-9:
            sy = 1.0

        pos = text_item.scenePos()
        return QtCore.QRectF(
            pos.x(),
            pos.y(),
            rect.width() / sx,
            rect.height() / sy,
        )

    @classmethod
    def _leader_anchor_point(cls, label_center, seg_start, seg_end):
        """Pick a connector anchor point that avoids ambiguous center hotspots.

        Start from the orthogonal projection on the segment. If that projection lands
        near the segment midpoint, bias the anchor toward one side using the label's
        side-of-line sign so opposing labels on crossing lines do not both point to
        the same intersection point.
        """
        vx = seg_end.x() - seg_start.x()
        vy = seg_end.y() - seg_start.y()
        denom = vx * vx + vy * vy
        if denom <= 1e-12:
            return QtCore.QPointF(seg_start.x(), seg_start.y())

        t = ((label_center.x() - seg_start.x()) * vx + (label_center.y() - seg_start.y()) * vy) / denom
        t = max(0.0, min(1.0, t))

        if cls.LEADER_MID_BAND_MIN <= t <= cls.LEADER_MID_BAND_MAX:
            mid_x = (seg_start.x() + seg_end.x()) * 0.5
            mid_y = (seg_start.y() + seg_end.y()) * 0.5
            wx = label_center.x() - mid_x
            wy = label_center.y() - mid_y
            cross = vx * wy - vy * wx
            t = cls.LEADER_BIAS_T_LOW if cross >= 0.0 else cls.LEADER_BIAS_T_HIGH

        return QtCore.QPointF(seg_start.x() + t * vx, seg_start.y() + t * vy)

    @staticmethod
    def _build_smart_label_text(edge_labels, max_lines=2):
        if len(edge_labels) <= max_lines:
            return "\n".join(edge_labels)

        kept = list(edge_labels[:max_lines])
        omitted = len(edge_labels) - max_lines
        if omitted >= 2:
            kept.append(f"... (+{omitted} more)")
        else:
            kept.append(edge_labels[max_lines])
        return "\n".join(kept)

    @staticmethod
    def _scalar_from_value(value):
        """Return a scalar from scalar/array-like input; for arrays use the last element."""
        if value is None:
            return None

        arr = np.asarray(value)
        if arr.size == 0:
            return None
        last = arr.reshape(-1)[-1]
        return last.item() if hasattr(last, "item") else last

    @classmethod
    def _format_rel_err_text(cls, rel_err):
        rel_err_scalar = cls._scalar_from_value(rel_err)
        if rel_err_scalar is None:
            return "-"
        try:
            rel_err_float = float(rel_err_scalar)
        except Exception:
            return "-"
        if not np.isfinite(rel_err_float):
            return "-"
        return f"{rel_err_float:.2e}"

    @staticmethod
    def _build_tooltip_html(src_object_label, dst_object_label, full_connections):
        src_header = escape(str(src_object_label))
        dst_header = escape(str(dst_object_label))

        rows = []
        for conn in full_connections:
            source_short = conn["source_short"]
            dest_short = conn["dest_short"]

            connection = conn["connection"]
            if connection.has_step_history:
                status = connection.last_step_is_converged
                n_iter = connection.last_step_n_iter
                rel_err = connection.last_step_err_rel
            else:
                status = None
                current_iter = getattr(connection, "n_iter", 0)
                n_iter = current_iter if current_iter > 0 else None
                rel_err = connection.err_rel if current_iter > 0 else None

            status = NetworkTopologyView._scalar_from_value(status)
            n_iter = NetworkTopologyView._scalar_from_value(n_iter)

            if status is None:
                status_text = "n/a"
            else:
                status_text = "yes" if bool(status) else "no"

            n_iter_text = "-" if n_iter is None else str(n_iter)
            rel_err_text = NetworkTopologyView._format_rel_err_text(rel_err)

            solve_group = connection.solve_group
            group_text = "-" if solve_group is None else str(solve_group)

            rows.append(
                "<tr>"
                f"<td style='padding:2px 8px 2px 0;'>{escape(source_short)}</td>"
                f"<td style='padding:2px 0 2px 8px;'>{escape(dest_short)}</td>"
                f"<td style='padding:2px 0 2px 8px; white-space:nowrap;'>{escape(status_text)}</td>"
                f"<td style='padding:2px 0 2px 8px; white-space:nowrap; text-align:right;'>{escape(n_iter_text)}</td>"
                f"<td style='padding:2px 0 2px 8px; white-space:nowrap; text-align:right; font-family:Consolas, \"Courier New\", monospace;'>{escape(rel_err_text)}</td>"
                f"<td style='padding:2px 0 2px 8px;'>{escape(group_text)}</td>"
                "</tr>"
            )
        rows_html = "".join(rows)

        return (
            "<html>"
            "<b><span style='color:#cc0000;'>Connections</span></b>"
            "<table style='margin-top:4px; border-collapse:collapse;'>"
            "<thead><tr>"
            f"<th style='text-align:left; padding:0 8px 2px 0;'>{src_header}</th>"
            f"<th style='text-align:left; padding:0 0 2px 8px;'>{dst_header}</th>"
            "<th style='text-align:left; padding:0 0 2px 8px; white-space:nowrap;'>Converged</th>"
            "<th style='text-align:right; padding:0 0 2px 8px; white-space:nowrap;'>n_iter</th>"
            "<th style='text-align:right; padding:0 0 2px 8px; white-space:nowrap;'>rel_err</th>"
            "<th style='text-align:left; padding:0 0 2px 8px;'>group</th>"
            "</tr></thead>"
            f"<tbody>{rows_html}</tbody>"
            "</table>"
            "</html>"
        )

    def _place_label_rect(self, center, text_rect, nx, ny, own_segments=None):
        sx = abs(self.view.transform().m11())
        sy = abs(self.view.transform().m22())
        if sx < 1e-9:
            sx = 1.0
        if sy < 1e-9:
            sy = 1.0
        scale_mean = 0.5 * (sx + sy)
        if scale_mean < 1e-9:
            scale_mean = 1.0

        if len(self._groups) > self.OVERVIEW_EDGE_LIMIT:
            # Explicitly requested dense labels use a fixed offset to bound work.
            return QtCore.QRectF(center.x() + nx * 12 / scale_mean - text_rect.width() / 2,
                                 center.y() + ny * 12 / scale_mean - text_rect.height() / 2,
                                 text_rect.width(), text_rect.height())

        # Search offsets in pixel-sized increments for zoom-stable spacing.
        base_offset = 12.0 / scale_mean
        step = 12.0 / scale_mean
        tangent_step = 16.0 / scale_mean
        max_tries = 12
        tangent_tries = 6

        best_rect = None
        best_penalty = float("inf")

        normal_candidates = [0.0]
        for i in range(1, max_tries + 1):
            delta = i * step
            normal_candidates.append(delta)
            normal_candidates.append(-delta)

        tangent_candidates = [0.0]
        for i in range(1, tangent_tries + 1):
            shift = i * tangent_step
            tangent_candidates.append(shift)
            tangent_candidates.append(-shift)

        tx = ny
        ty = -nx
        candidate_pairs = [(delta_n, delta_t) for delta_t in tangent_candidates for delta_n in normal_candidates]
        candidate_pairs.sort(key=lambda pair: (abs(pair[0]) + 0.75 * abs(pair[1]), abs(pair[1])))

        min_node_clearance = 10.0 / scale_mean
        for delta_n, delta_t in candidate_pairs:
            offset = base_offset + delta_n
            cx = center.x() + nx * offset + tx * delta_t
            cy = center.y() + ny * offset + ty * delta_t
            rect = QtCore.QRectF(
                cx - text_rect.width() / 2,
                cy - text_rect.height() / 2,
                text_rect.width(),
                text_rect.height(),
            )
            penalty = self._placement_penalty(
                rect,
                own_segments=own_segments,
                min_node_clearance=min_node_clearance,
            )
            if penalty < best_penalty:
                best_penalty = penalty
                best_rect = rect
                if penalty == 0.0:
                    break

        return best_rect

    def _placement_penalty(self, rect, own_segments=None, min_node_clearance=0.0):
        padded_rect = self._expand_rect(rect, 2.0)
        penalty = 0.0

        for node_rect in self._node_rects.values():
            if padded_rect.intersects(node_rect):
                # Treat node overlap as expensive so labels prefer nearby whitespace.
                penalty += 20000.0 + 20.0 * self._intersection_area(padded_rect, node_rect)
            elif min_node_clearance > 0.0:
                gap = self._rect_separation(padded_rect, node_rect)
                if gap < min_node_clearance:
                    penalty += 150.0 * (min_node_clearance - gap)

        for used_rect in self._label_occupied_rects:
            if padded_rect.intersects(used_rect):
                penalty += self._intersection_area(padded_rect, used_rect) + 500.0

        for seg_start, seg_end in self._connector_segments:
            if own_segments is not None and any(
                self._segments_match(seg_start, seg_end, own_seg[0], own_seg[1])
                for own_seg in own_segments
            ):
                continue
            if self._segment_intersects_rect(seg_start, seg_end, padded_rect):
                penalty += self.LABEL_LINE_OVERLAP_PENALTY

        return penalty

    @staticmethod
    def _rect_separation(a, b):
        dx = max(0.0, max(a.left() - b.right(), b.left() - a.right()))
        dy = max(0.0, max(a.top() - b.bottom(), b.top() - a.bottom()))
        return math.hypot(dx, dy)

    @staticmethod
    def _segments_match(a1, a2, b1, b2, tol=1e-9):
        def _close(p, q):
            return abs(p.x() - q.x()) <= tol and abs(p.y() - q.y()) <= tol

        return (_close(a1, b1) and _close(a2, b2)) or (_close(a1, b2) and _close(a2, b1))

    @staticmethod
    def _segment_intersects_rect(seg_start, seg_end, rect):
        # Orthogonal routes only need inclusive interval tests.
        x, y, u, v = seg_start.x(), seg_start.y(), seg_end.x(), seg_end.y()
        if x == u:
            return rect.left() <= x <= rect.right() and max(y, v) >= rect.top() and min(y, v) <= rect.bottom()
        if y == v:
            return rect.top() <= y <= rect.bottom() and max(x, u) >= rect.left() and min(x, u) <= rect.right()
        if rect.contains(seg_start) or rect.contains(seg_end):
            return True

        p1 = QtCore.QPointF(rect.left(), rect.top())
        p2 = QtCore.QPointF(rect.right(), rect.top())
        p3 = QtCore.QPointF(rect.right(), rect.bottom())
        p4 = QtCore.QPointF(rect.left(), rect.bottom())
        rect_edges = ((p1, p2), (p2, p3), (p3, p4), (p4, p1))

        for e1, e2 in rect_edges:
            if NetworkTopologyView._segments_intersect(seg_start, seg_end, e1, e2):
                return True
        return False

    @staticmethod
    def _segments_intersect(a, b, c, d):
        def orientation(p, q, r):
            val = (q.y() - p.y()) * (r.x() - q.x()) - (q.x() - p.x()) * (r.y() - q.y())
            if abs(val) < 1e-12:
                return 0
            return 1 if val > 0 else 2

        def on_segment(p, q, r):
            return (
                min(p.x(), r.x()) - 1e-12 <= q.x() <= max(p.x(), r.x()) + 1e-12
                and min(p.y(), r.y()) - 1e-12 <= q.y() <= max(p.y(), r.y()) + 1e-12
            )

        o1 = orientation(a, b, c)
        o2 = orientation(a, b, d)
        o3 = orientation(c, d, a)
        o4 = orientation(c, d, b)

        if o1 != o2 and o3 != o4:
            return True

        if o1 == 0 and on_segment(a, c, b):
            return True
        if o2 == 0 and on_segment(a, d, b):
            return True
        if o3 == 0 and on_segment(c, a, d):
            return True
        if o4 == 0 and on_segment(c, b, d):
            return True

        return False

    @staticmethod
    def _expand_rect(rect, margin):
        return QtCore.QRectF(
            rect.left() - margin,
            rect.top() - margin,
            rect.width() + 2 * margin,
            rect.height() + 2 * margin,
        )

    @staticmethod
    def _intersection_area(a, b):
        inter = a.intersected(b)
        if inter.isEmpty():
            return 0.0
        return inter.width() * inter.height()

    @staticmethod
    def _ray_exit_rect(rect, center, toward):
        """Return the point where a ray from center toward toward exits rect.

        Assumes center is inside rect and rect is axis-aligned.
        """
        x0 = center.x()
        y0 = center.y()
        dx = toward.x() - x0
        dy = toward.y() - y0
        if abs(dx) < 1e-12 and abs(dy) < 1e-12:
            return QtCore.QPointF(x0, y0)

        candidates = []

        if dx > 1e-12:
            t = (rect.right() - x0) / dx
            candidates.append(t)
        elif dx < -1e-12:
            t = (rect.left() - x0) / dx
            candidates.append(t)

        if dy > 1e-12:
            t = (rect.bottom() - y0) / dy
            candidates.append(t)
        elif dy < -1e-12:
            t = (rect.top() - y0) / dy
            candidates.append(t)

        t_pos = [t for t in candidates if t > 0.0]
        if not t_pos:
            return QtCore.QPointF(x0, y0)
        t_exit = min(t_pos)
        return QtCore.QPointF(x0 + dx * t_exit, y0 + dy * t_exit)

    def _draw_arrowhead(self, start, end):
        arrow_size = 10
        direction = QtCore.QLineF(start, end)
        angle = math.atan2(-direction.dy(), direction.dx())

        p1 = end + QtCore.QPointF(
            math.sin(angle - math.pi / 3) * arrow_size,
            math.cos(angle - math.pi / 3) * arrow_size,
        )
        p2 = end + QtCore.QPointF(
            math.sin(angle - math.pi + math.pi / 3) * arrow_size,
            math.cos(angle - math.pi + math.pi / 3) * arrow_size,
        )

        polygon = QtGui.QPolygonF([end, p1, p2])
        brush = QtGui.QBrush(QtGui.QColor(70, 70, 70))
        pen = QtGui.QPen(QtGui.QColor(70, 70, 70))
        arrow_item = self.scene.addPolygon(polygon, pen, brush)
        arrow_item.setZValue(1.6)
        arrow_item.setAcceptedMouseButtons(QtCore.Qt.NoButton)
        return arrow_item

    def _on_node_drag_finished(self, comp, new_center):
        """Record the dragged position and schedule a full redraw."""
        if self._grouped or new_center == self._node_rects[comp].center():
            self._fit_selection()
            return
        if self._snap_to_grid_enabled:
            new_center = self._snap_point_to_grid(new_center)
        layout_key = self._component_layout_keys.get(comp)
        if layout_key is None:
            layout_key = str(getattr(comp, "name", "") or "").strip() 
        self._override_positions[layout_key] = (new_center.x(), new_center.y())
        QtCore.QTimer.singleShot(0, self._draw_topology)

    def _on_edge_segment_drag_finished(self, edge_key, segment_index, delta):
        if self._grouped or not delta:
            self._fit_selection()
            return
        path_points = self._rendered_edge_paths.get(edge_key)
        if path_points is None or len(path_points) < 4:
            QtCore.QTimer.singleShot(0, self._draw_topology)
            return
        if segment_index <= 0 or segment_index >= len(path_points) - 2:
            QtCore.QTimer.singleShot(0, self._draw_topology)
            return

        path_points = self._copy_path_points(path_points)
        p0 = path_points[segment_index]
        p1 = path_points[segment_index + 1]
        dx = abs(p1.x() - p0.x())
        dy = abs(p1.y() - p0.y())

        if dx < dy:
            new_x = p0.x() + float(delta)
            if self._snap_to_grid_enabled:
                new_x = self._snap_point_to_grid(QtCore.QPointF(new_x, 0.0)).x()
            path_points[segment_index].setX(new_x)
            path_points[segment_index + 1].setX(new_x)
        else:
            new_y = p0.y() + float(delta)
            if self._snap_to_grid_enabled:
                new_y = self._snap_point_to_grid(QtCore.QPointF(0.0, new_y)).y()
            path_points[segment_index].setY(new_y)
            path_points[segment_index + 1].setY(new_y)

        path_points = self._simplify_path(path_points)
        if len(path_points) >= 2:
            self._edge_path_overrides[edge_key] = path_points

        QtCore.QTimer.singleShot(0, self._draw_topology)

    def _on_edge_label_drag_finished(self, text_item):
        link = self._edge_label_link_by_item.get(text_item)
        if link is None:
            return

        self._update_link_offsets_from_text_item(link)
        edge_key = link.get("edge_key")
        if edge_key:
            self._edge_label_overrides[edge_key] = {
                "signed_offset_px": float(link.get("signed_offset_px", 12.0)),
                "signed_tangent_px": float(link.get("signed_tangent_px", 0.0)),
            }
        self._update_one_edge_leader(link)

    def _update_link_offsets_from_text_item(self, link):
        text_item = link["text_item"]
        line_start = link["line_start"]
        line_end = link["line_end"]

        line = QtCore.QLineF(line_start, line_end)
        length = line.length()
        if length < 1e-9:
            return

        sx = abs(self.view.transform().m11())
        sy = abs(self.view.transform().m22())
        if sx < 1e-9:
            sx = 1.0
        if sy < 1e-9:
            sy = 1.0
        scale_mean = 0.5 * (sx + sy)
        if scale_mean < 1e-9:
            scale_mean = 1.0

        mid = QtCore.QPointF((line_start.x() + line_end.x()) * 0.5, (line_start.y() + line_end.y()) * 0.5)
        vx = line_end.x() - line_start.x()
        vy = line_end.y() - line_start.y()
        nx = -vy / length
        ny = vx / length
        tx = ny
        ty = -nx

        label_rect = self._label_visual_rect_in_scene(text_item)
        label_center = label_rect.center()
        signed_scene_offset = (label_center.x() - mid.x()) * nx + (label_center.y() - mid.y()) * ny
        signed_scene_tangent = (label_center.x() - mid.x()) * tx + (label_center.y() - mid.y()) * ty
        link["signed_offset_px"] = signed_scene_offset * scale_mean
        link["signed_tangent_px"] = signed_scene_tangent * scale_mean

    def _toggle_snap_to_grid(self, checked):
        self._snap_to_grid_enabled = bool(checked)
        if self._snap_grid_spinbox is not None:
            self._snap_grid_spinbox.setEnabled(self._snap_to_grid_enabled)

    def _set_snap_grid_size(self, value):
        self._snap_grid_size_px = max(1.0, float(value))

    def _snap_point_to_grid(self, point):
        step = float(self._snap_grid_size_px)
        if step <= 0.0:
            return QtCore.QPointF(point.x(), point.y())
        snapped_x = round(point.x() / step) * step
        snapped_y = round(point.y() / step) * step
        return QtCore.QPointF(snapped_x, snapped_y)

    @staticmethod
    def _make_color_icon(rgb, size=14):
        pixmap = QtGui.QPixmap(size, size)
        pixmap.fill(QtGui.QColor(*rgb) if rgb is not None else QtGui.QColor(210, 210, 210))
        return QtGui.QIcon(pixmap)

    def _on_item_selected(self, item_type, item_key):
        self._focus = None
        modifiers = QtWidgets.QApplication.keyboardModifiers()

        if modifiers & QtCore.Qt.ControlModifier:
            # toggle selection
            item = (item_type, item_key)
            if item in self._selected_items:
                self._selected_items.remove(item)
            else:
                self._selected_items.add(item)
        else:
            # single select
            self._selected_items = {(item_type, item_key)}

        if self._color_combo is not None:
            self._color_combo.setEnabled(len(self._selected_items) > 0)

        self._update_inspector()
        if not QtWidgets.QApplication.mouseButtons() & QtCore.Qt.LeftButton:
            self._fit_selection()

    def _on_item_deselected(self):
        if not self._selected_items and self._signals.currentItem() is None:
            return

        self._selected_items.clear()

        if self._color_combo is not None:
            self._color_combo.setEnabled(False)

        self._focus = None
        self._update_inspector()

    def save_layout(self, path):
        """Save current node positions to a JSON layout file."""
        positions_data = {}
        for comp, layout_key in self._component_layout_key_map(self._ordered_nodes).items():
            if self._grouped:
                center = QtCore.QPointF(*self._override_positions[layout_key])
            else:
                center = self._node_rects[comp].center()
            positions_data[layout_key] = {"x": center.x(), "y": center.y()}

        edge_paths_data = {
            edge_key: self._path_points_to_json(path_points)
            for edge_key, path_points in self._edge_path_overrides.items()
            if path_points and len(path_points) >= 2
        }

        edge_labels_data = {
            edge_key: {
                "signed_offset_px": float(values.get("signed_offset_px", 12.0)),
                "signed_tangent_px": float(values.get("signed_tangent_px", 0.0)),
            }
            for edge_key, values in self._edge_label_overrides.items()
        }

        data = {
            "version": 1,
            "positions": positions_data,
            "edge_paths": edge_paths_data,
            "edge_labels": edge_labels_data,
            "node_colors": {k: list(v) for k, v in self._node_color_overrides.items()},
            "edge_colors": {k: list(v) for k, v in self._edge_color_overrides.items()},
        }
        with open(path, "w", encoding="utf-8") as f:
            json.dump(data, f, indent=2)

    def load_layout(self, path):
        """Load node positions from a JSON layout file and redraw."""
        self._load_layout_file(path)
        self._draw_topology(refit_view=True)

    def _load_layout_file(self, path):
        with open(path, "r", encoding="utf-8") as f:
            data = json.load(f)
        version = data.get("version")
        if version != 1:
            raise ValueError(f"Unsupported layout file version: {version!r}")
        self._override_positions = {
            name: (float(d["x"]), float(d["y"]))
            for name, d in data.get("positions", {}).items()
        }

        edge_path_overrides = {}
        for edge_key, points_json in data.get("edge_paths", {}).items():
            points = self._path_points_from_json(points_json)
            points = self._simplify_path(points)
            if len(points) >= 2:
                edge_path_overrides[edge_key] = points
        self._edge_path_overrides = edge_path_overrides

        edge_label_overrides = {}
        for edge_key, values in data.get("edge_labels", {}).items():
            if not isinstance(values, dict):
                continue
            edge_label_overrides[edge_key] = {
                "signed_offset_px": float(values.get("signed_offset_px", 12.0)),
                "signed_tangent_px": float(values.get("signed_tangent_px", 0.0)),
            }
        self._edge_label_overrides = edge_label_overrides

        node_colors = {}
        for key, rgb in data.get("node_colors", {}).items():
            if isinstance(rgb, (list, tuple)) and len(rgb) == 3:
                node_colors[key] = tuple(int(v) for v in rgb)
        self._node_color_overrides = node_colors

        edge_colors = {}
        for key, rgb in data.get("edge_colors", {}).items():
            if isinstance(rgb, (list, tuple)) and len(rgb) == 3:
                edge_colors[key] = tuple(int(v) for v in rgb)
        self._edge_color_overrides = edge_colors

    def _toolbar_save(self):
        # Automatically save the json next to the script file with the same base name
        lf_name = f"{os.path.splitext(sys.argv[0])[0]}.json"
        
        # path, _ = QtWidgets.QFileDialog.getSaveFileName(
        #     self.view, "Save Layout", "", "JSON Files (*.json)"
        # )
        # if path:
        self.save_layout(lf_name)

    def _toolbar_load(self):
        path, _ = QtWidgets.QFileDialog.getOpenFileName(
            self.view, "Load Layout", "", "JSON Files (*.json)"
        )
        if path:
            self.load_layout(path)

    def _toolbar_reset(self):
        self._override_positions = self._clone_position_overrides(self._initial_override_positions)
        self._edge_path_overrides = self._clone_edge_path_overrides(self._initial_edge_path_overrides)
        self._edge_label_overrides = self._clone_edge_label_overrides(self._initial_edge_label_overrides)
        self._node_color_overrides = dict(self._initial_node_color_overrides)
        self._edge_color_overrides = dict(self._initial_edge_color_overrides)
        self._selected_items = set()  # (type, key)
        self._focus = None
        if self._color_combo is not None:
            self._color_combo.setEnabled(False)
        self._draw_topology(refit_view=True)

    def export_png(self, path):
        image = QtGui.QImage(self.view.viewport().size(), QtGui.QImage.Format_ARGB32)
        image.fill(QtGui.QColor("white"))
        painter = QtGui.QPainter(image)
        self.view.render(painter)
        painter.end()
        image.save(path)

    def export_svg(self, path):
        try:
            from PyQt5.QtSvg import QSvgGenerator
        except Exception as exc:
            raise RuntimeError("SVG export requires PyQt5 QtSvg support.") from exc

        generator = QSvgGenerator()
        generator.setFileName(path)
        rect = self.view.sceneRect().toRect()
        generator.setSize(rect.size())
        generator.setViewBox(rect)

        painter = QtGui.QPainter(generator)
        self.scene.render(painter)
        painter.end()
