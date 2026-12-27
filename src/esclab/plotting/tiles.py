"""Static arrangements of time-series plots in the shared plotter window."""

from html import escape
from math import ceil, sqrt
from warnings import warn

import pyqtgraph as qtg

from pyqtgraph.Qt import QtCore, QtGui, QtWidgets, isQObjectAlive
from esclab.plotting.online_plotter import plotter_button


def tile_spec(tabs, shape):
    """Normalize a flat or rectangular script declaration before opening the grid."""
    if tabs is not None and not isinstance(tabs, (tuple, list)):
        raise TypeError("tabs must be a list of titles or rows")
    names = list(tabs or ())
    if shape is not None:
        if (not isinstance(shape, (tuple, list)) or len(shape) != 2
                or not all(type(n) is int and n > 0 for n in shape)):
            raise ValueError("shape must contain two positive integers (rows, columns)")
        shape = tuple(shape)
    if any(isinstance(row, (list, tuple)) for row in names):
        if not all(isinstance(row, (list, tuple)) and row and len(row) == len(names[0])
                   for row in names):
            raise ValueError("Tile rows must be nonempty and rectangular")
        inferred = (len(names), len(names[0]))
        if shape is not None and shape != inferred:
            raise ValueError("shape must match the supplied rows")
        shape = inferred
        names = [name for row in names for name in row]
    if any(name is not None and not isinstance(name, str) for name in names):
        raise TypeError("Tile entries must be tab titles or None")
    if names.count(None) > 1:
        raise ValueError("Only one selectable tile (None) is allowed")
    return names, shape


def resolve_tiles(titles, names, shape):
    """Return rows, columns and a mapping from row-major cells to plot indices."""
    remaining = list(range(len(titles)))
    named = []
    for name in names:
        if name is None:
            continue
        index = next((i for i in remaining if titles[i] == name), None)
        if index is None:
            warn(f"Ignoring tile {name!r}: no unused data plot with that title. "
                 "Network diagrams open from the Connections toolbar button.", stacklevel=2)
            continue
        remaining.remove(index)
        named.append(index)

    if not names:
        named, remaining = remaining, []
    if shape is None:
        count = max(1, len(named) + bool(remaining), len(names) if None in names else 0)
        cols = ceil(sqrt(count))
        shape = (ceil(count / cols), cols)
    rows, cols = shape
    capacity = rows * cols
    slot = names.index(None) if None in names else capacity - 1
    overflow = len(named) + bool(remaining) > capacity or slot >= capacity
    if names and overflow:
        warn("Plot tile specification exceeds available space. Overflow tabs "
             "will share the selectable tile.", stacklevel=2)
    slot = min(slot, capacity - 1)
    shared = bool(remaining) or overflow or None in names
    fixed = capacity - int(shared)
    cells = {}
    for i, index in enumerate(named[:fixed]):
        cells[i + int(shared and i >= slot)] = [index]
    choices = named[fixed:] + remaining
    if choices:
        cells[slot] = choices
    return rows, cols, cells


class PlotTiles(QtWidgets.QWidget):
    """One grid of fixed plots and at most one stack of interchangeable plots."""

    def __init__(self, tabs, plots, spec, show_legends):
        super().__init__()
        self._disposed = False
        self._connections = []
        self.tabs = tabs
        self.plots = list(plots)
        self.leader = next((p for p in plots if p.show_live), plots[0])
        self.syncing = False
        self.pages = {}
        self.choices = {}
        self.stack = None
        self.columns = {}
        self.footer = qtg.GraphicsLayoutWidget()
        rows, cols, cells = resolve_tiles([p.tab_label for p in plots], *spec)
        grid = QtWidgets.QGridLayout(self)
        grid.setContentsMargins(0, 0, 0, 0)
        grid.setSpacing(2)
        for row in range(rows):
            grid.setRowStretch(row, 1)
        for col in range(cols):
            grid.setColumnStretch(col, 1)

        # Keep one selector per plot. Empty pages retain the selector positions
        # while the live graphics widgets belong to the grid, even when hidden.
        for p in plots:
            index = tabs.indexOf(p.win)
            tabs.removeTab(index)
            page = QtWidgets.QWidget()
            page.network_model = p._network_model
            page.plot_tiles = self
            tabs.insertTab(index, page, p.tab_label)
            self.pages[page] = p
            p.tiles = self

        for cell, indices in cells.items():
            row, col = divmod(cell, cols)
            bottom = not any(other > cell and other % cols == col for other in cells)
            if len(indices) > 1:
                self.stack = QtWidgets.QStackedWidget()
                grid.addWidget(self.stack, row, col)
            for index in indices:
                p = plots[index]
                self.columns.setdefault(col, []).append(p)
                self._configure_plot(p, bottom)
                if len(indices) > 1:
                    self.choices[p] = self.stack.addWidget(p.win)
                else:
                    grid.addWidget(p.win, row, col)
                    p.win.show()

        self.legends = plotter_button('legends', "Show legends on all tiles", checkable=True)
        self.legends.setChecked(show_legends)
        self._connect(self.legends.toggled, self.set_legends)
        self.set_legends(show_legends)
        self._build_controls()
        tabs.controls.insertWidget(tabs.controls.count() - 1, self.legends)
        self.footer.setFixedHeight(2 * self.leader.STATUS_STRIP_HEIGHT + 4)
        self.footer.ci.layout.setContentsMargins(3, 0, 3, 0)
        self.footer.ci.layout.setVerticalSpacing(1)
        self.footer.viewport().installEventFilter(self)
        for row, strip in enumerate((self.leader.ax_conv, self.leader.ax_iter)):
            self.leader.win.ci.removeItem(strip)
            self.footer.ci.addItem(strip, row=row, col=0)
            strip.setFixedHeight(self.leader.STATUS_STRIP_HEIGHT)
            strip.show()
            strip.setXLink(None)
        grid.addWidget(self.footer, rows, 0, 1, cols)
        self._connect(self.footer.scene().sigMouseMoved, self._footer_mouse_move)
        self._connect(self.leader.ax_conv.geometryChanged, self.align_footer)
        tabs.parentWidget().layout().addWidget(self)
        initial = next(iter(self.choices), plots[0])
        tabs.setCurrentWidget(self.page_for(initial))
        self._connect(tabs.currentChanged, self.select)
        self._connect(tabs.connections_button.toggled, self.select)
        if tabs.light_background is not None:
            self.set_background(tabs.light_background)
        self.select()

    def set_background(self, light):
        color = QtGui.QColor('white' if light else 'black')
        self.footer.setBackground(color)
        palette = self.palette()
        palette.setColor(QtGui.QPalette.Window, color)
        self.setPalette(palette)
        self.setAutoFillBackground(True)

    def _build_controls(self):
        # Overlay the original icons at the outside corners of the whole grid.
        # These widgets do not occupy a layout row or widen any tile's axes.
        self.control_groups = {}
        self.grid_buttons = {}
        self.fit_buttons = {}
        self.color_buttons = {}
        self.series_buttons = {}
        self._control_sources = {}
        for name in ('bottom', 'left', 'right'):
            source = next((p for p in self.plots if name in p._axis_grid_buttons), None)
            if source is None:
                continue
            self._control_sources[name] = source
            group = QtWidgets.QWidget(self)
            group.setStyleSheet("QToolButton { border: none; background: transparent; padding: 0px; }")
            layout = QtWidgets.QHBoxLayout(group)
            layout.setContentsMargins(0, 0, 0, 0)
            layout.setSpacing(0)
            self.control_groups[name] = group

            def add_button(target, callback):
                button = QtWidgets.QToolButton(group)
                button.setFixedSize(18, 18)
                button.setIconSize(QtCore.QSize(18, 18))
                button.setCursor(QtCore.Qt.PointingHandCursor)
                self._connect(button.clicked, callback)
                layout.addWidget(button)
                target[name] = button

            if name != 'bottom':
                add_button(self.color_buttons, lambda checked, axis=name:
                           self._control_sources[axis]._choose_axis_color(axis))
            add_button(self.grid_buttons, lambda checked, axis=name: self._grid_changed(
                axis, not self._control_sources[axis]._axis_grid_enabled(axis)))
            add_button(self.fit_buttons, lambda checked, axis=name: self._fit_axes(axis))
            if name != 'bottom':
                add_button(self.series_buttons, lambda checked, axis=name: self._toggle_series(axis))
            group.setFixedSize(layout.count() * 18, 18)
            group.raise_()
        self.update_controls()

    def update_controls(self):
        if self._disposed or not hasattr(self, '_control_sources'):
            return
        for name, source in self._control_sources.items():
            for buttons, originals in (
                (self.grid_buttons, source._axis_grid_buttons),
                (self.fit_buttons, source._axis_fit_buttons),
                (self.color_buttons, source._axis_color_buttons),
                (self.series_buttons, source._axis_legend_buttons),
            ):
                if name in buttons:
                    buttons[name].setIcon(QtGui.QIcon(originals[name].pixmap))
                    buttons[name].setToolTip(originals[name].toolTip() + " (all tiles)")

    def _toggle_series(self, name):
        source = self._control_sources[name]
        legend = source.legend_y1 if name == 'left' else source.legend_y2
        enabled = not legend.all_items_enabled
        for p in self._live_plots(self.plots):
            legend = p.legend_y1 if name == 'left' else p.legend_y2
            if legend is not None and legend.all_items_enabled != enabled:
                p._toggle_axis_legend(legend)

    def resizeEvent(self, event):
        super().resizeEvent(event)
        if not hasattr(self, 'control_groups'):
            return
        for name, group in self.control_groups.items():
            x = max(0, self.width() - group.width() - 3) if name == 'right' else 3
            y = max(0, self.footer.y() - group.height() - 3) if name == 'bottom' else 3
            group.move(x, y)
            group.raise_()

    def _grid_changed(self, name, enabled):
        for p in self._live_plots(self.plots):
            p._set_axis_grid(name, enabled)
        self.update_controls()

    def _fit_axes(self, name):
        for p in self._live_plots(self.plots):
            if name != 'right' or p.y2_items is not None:
                p._fit_to_full_data(name)
            if name == 'bottom':
                break

    def _footer_mouse_move(self, pos):
        if not self._disposed:
            self.leader._on_strip_mouse_move([pos], status_only=True)

    def eventFilter(self, obj, event):
        if not self._disposed and event.type() == QtCore.QEvent.Leave:
            self.clear_cursor()
        return super().eventFilter(obj, event)

    def _connect(self, signal, slot):
        signal.connect(slot)
        self._connections.append((signal, slot))

    def dispose(self, *_):
        """Retire this grid on the GUI thread before destroying any plot widgets.

        Disconnects tile-owned signals, removes selector pages and controls,
        and releases plot references. Plot widgets are detached and hidden.
        Their owner must unregister and delete them separately. Repeated calls
        are harmless, including after deferred deletion of the container.
        """
        if self._disposed:
            return
        self._disposed = True
        connections, self._connections = self._connections, []
        for signal, slot in connections:
            try:
                signal.disconnect(slot)
            except (RuntimeError, TypeError):
                # A sender may already be gone, or an embedder disconnected it.
                pass
        plots, self.plots = self.plots, []
        pages, self.pages = self.pages, {}
        tabs, self.tabs = self.tabs, None
        self.columns.clear()
        self.choices.clear()
        self.leader = None
        for p in plots:
            if p.tiles is self:
                p.tiles = None
            if isQObjectAlive(p._tip_label):
                p._tip_label.hide()
            if isQObjectAlive(p.win):
                p.win.hide()
                p.win.setParent(None)
        for page in pages:
            page.plot_tiles = None
            if isQObjectAlive(page):
                if isQObjectAlive(tabs):
                    index = tabs.indexOf(page)
                    if index >= 0:
                        tabs.removeTab(index)
                page.deleteLater()
        if isQObjectAlive(self.legends):
            if isQObjectAlive(tabs):
                tabs.controls.removeWidget(self.legends)
            self.legends.hide()
            self.legends.deleteLater()
        self.legends = None
        self.grid_buttons.clear()
        self.fit_buttons.clear()
        self.color_buttons.clear()
        self.series_buttons.clear()
        self._control_sources.clear()
        self.control_groups.clear()
        self.stack = None
        if isQObjectAlive(tabs):
            tabs.setVisible(tabs.current_tiles is None)
            tabs.tab_selector.setVisible(tabs.count() > 0)
        if isQObjectAlive(self):
            self.hide()
            parent = self.parentWidget()
            if parent is not None and parent.layout() is not None:
                parent.layout().removeWidget(self)
            self.deleteLater()

    def _live_plots(self, plots):
        return [p for p in plots if isQObjectAlive(p.win)
                and isQObjectAlive(p.ax1)
                and all(isQObjectAlive(p.ax1.getAxis(n)) for n in ('left', 'right'))]

    def page_for(self, plot):
        return next(page for page, p in self.pages.items() if p is plot)

    def select(self, *_):
        if self._disposed:
            return
        self.clear_cursor()
        selected = self.pages.get(self.tabs.currentWidget())
        if selected in self.choices:
            self.stack.setCurrentIndex(self.choices[selected])
        elif selected is not None and self.choices:
            # A fixed selector returns from the network without changing the stack.
            current = next(p for p, i in self.choices.items() if i == self.stack.currentIndex())
            self.tabs.setCurrentWidget(self.page_for(current))
            return
        tiled = selected is not None
        self.tabs.setVisible(self.tabs.current_tiles is None)
        self.setVisible(tiled)
        self.legends.setVisible(tiled and not self.tabs.connections_button.isChecked())
        for page, p in self.pages.items():
            button = self.tabs._buttons[self.tabs.indexOf(page)]
            button.setEnabled(not tiled or p in self.choices)
        self.tabs.tab_selector.setVisible(bool(self.choices) or self.tabs.count() > len(self.pages))
        self.align_axes()

    def _configure_plot(self, p, bottom):
        p.ax1.setTitle(escape(p.tab_label), color=p.font_color)
        corners = {b.parentItem() for b in p._axis_grid_buttons.values()}
        for corner in corners:
            p.ax1.layout.removeItem(corner)
            corner.setParentItem(p.ax1)
            corner.hide()
        p.win.ci.layout.setContentsMargins(3, 1, 3, 2)
        p.win.ci.layout.setVerticalSpacing(1)
        p.compact_x = not bottom
        axis = p.ax1.getAxis('bottom')
        if not bottom:
            axis.showLabel(False)
            axis.setStyle(showValues=False)
        for strip in (p.ax_conv, p.ax_iter):
            strip.setFixedHeight(0)
            strip.hide()
        for name in p._AXIS_GRID_ATTRIBUTES:
            p._set_axis_grid(name, self.plots[0]._axis_grid_enabled(name))
        p._axis_colors.update(self.plots[0]._axis_colors)
        p._axis_colors['bottom'] = self.plots[0].font_color
        p.apply_font_size()
        for name in ('left', 'right'):
            axis = p.ax1.getAxis(name)
            self._connect(axis.geometryChanged, self.align_axes)
            self._connect(axis.destroyed, self.dispose)
        self._connect(p.win.destroyed, self.dispose)
        p.ax1.vb.disableAutoRange(axis='x')
        self._connect(p.ax1.vb.sigXRangeChanged, self.sync_x)
        self._connect(p.ax1.vb.geometryChanged, self.align_footer)
        if p.y2_items is not None:
            self._connect(p.ax2.sigRangeChangedManually, p._on_range_changed_manually)

    def align_axes(self):
        """Align displayed plots in each column using their actual axis widths."""
        if self._disposed:
            return
        for plots in self.columns.values():
            plots = self._live_plots(plots)
            if not plots:
                continue
            displayed = [p for p in plots if p not in self.choices
                         or self.choices[p] == self.stack.currentIndex()]
            for name, col in (('left', 0), ('right', 2)):
                width = max((p.ax1.getAxis(name).minimumWidth()
                            if name in p._axis_grid_buttons else 0
                            for p in displayed), default=0)
                for p in plots:
                    if p.ax1.layout.columnMinimumWidth(col) != width:
                        p.ax1.layout.setColumnMinimumWidth(col, width)

        self.align_footer()

    def align_footer(self):
        """Span the visible data areas, including the gaps between columns."""
        if self._disposed or not self.isVisible():
            return
        areas = []
        for p in self._live_plots(self.plots):
            if p.win.isVisible():
                origin = p.win.viewport().mapTo(self, QtCore.QPoint()).x()
                areas.append(p.ax1.vb.sceneBoundingRect().translated(origin, 0))
        if areas:
            left = min(area.left() for area in areas)
            right = max(area.right() for area in areas)
            row = self.leader.ax_conv.sceneBoundingRect()
            self.leader._set_status_margins(left - row.left(), row.right() - right)

    def sync_x(self, source, bounds):
        # ViewBox.setXLink adjusts for screen position, which would offset
        # side-by-side tiles. Share the exact time interval instead.
        if self._disposed or self.syncing:
            return
        self.syncing = True
        try:
            for p in self._live_plots(self.plots):
                if p.ax1.vb is not source:
                    p.ax1.setXRange(*bounds, padding=0)
            for strip in (self.leader.ax_conv, self.leader.ax_iter):
                strip.setXRange(*bounds, padding=0)
        finally:
            self.syncing = False

    def set_legends(self, visible):
        for p in self._live_plots(self.plots):
            p.legend_y1.setVisible(visible)
            if p.legend_y2 is not None:
                p.legend_y2.setVisible(visible)

    def clear_cursor(self):
        for p in self._live_plots(self.plots):
            p._hide_tooltip()

    def show_cursor(self, source, t):
        for p in self._live_plots(self.plots):
            if p is not source:
                p._tip_label.hide()
            if p.win.isVisible():
                p._tooltip_vline.setPos(t)
                p._tooltip_vline.show()
