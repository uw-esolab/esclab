from importlib.resources import files
from html import escape

import numpy as np
import pyqtgraph as qtg
from pyqtgraph.Qt import QtCore, QtWidgets, QtGui
from pyqtgraph.graphicsItems.ScatterPlotItem import drawSymbol
import time
from matplotlib.axes._base import _process_plot_format
from matplotlib.colors import is_color_like, to_rgba
from matplotlib.markers import MarkerStyle


def plotter_button(symbol, description, *, checkable=False):
    button = QtWidgets.QPushButton()
    button.setFixedSize(30, 30)
    button.setIconSize(QtCore.QSize(20, 20))
    button.setToolTip(description)
    button.setAccessibleName(description)
    button.setCheckable(checkable)
    if symbol == 'save':
        icon = button.style().standardIcon(QtWidgets.QStyle.SP_DialogSaveButton)
    else:
        icon = QtGui.QIcon()
        for mode, role in ((QtGui.QIcon.Normal, QtGui.QPalette.Active),
                           (QtGui.QIcon.Disabled, QtGui.QPalette.Disabled)):
            pixmap = QtGui.QPixmap(80, 80)
            pixmap.setDevicePixelRatio(4)
            pixmap.fill(QtCore.Qt.transparent)
            painter = QtGui.QPainter(pixmap)
            painter.setRenderHint(QtGui.QPainter.Antialiasing)
            painter.scale(20 / 24, 20 / 24)
            color = button.palette().color(role, QtGui.QPalette.ButtonText)
            painter.setPen(QtGui.QPen(color, 1.5, QtCore.Qt.SolidLine,
                                     QtCore.Qt.RoundCap, QtCore.Qt.RoundJoin))
            _draw_toolbar_symbol(painter, symbol, color)
            painter.end()
            icon.addPixmap(pixmap, mode)
    button.setIcon(icon)
    return button


def _draw_toolbar_symbol(painter, symbol, color):
    if symbol == 'connections':
        painter.drawLine(12, 7, 12, 17)
        painter.drawLine(4, 12, 20, 12)
        for x in (4, 20):
            painter.drawLine(x, 12, x, 17)
        painter.setBrush(color)
        for x, y in ((12, 5), (4, 19), (12, 19), (20, 19)):
            painter.drawRoundedRect(QtCore.QRectF(x - 2.5, y - 2.5, 5, 5), 1, 1)
    elif symbol in ('font_up', 'font_down'):
        painter.drawLine(2, 20, 8, 4)
        painter.drawLine(8, 4, 14, 20)
        painter.drawLine(5, 14, 11, 14)
        painter.drawLine(16, 7, 22, 7)
        if symbol == 'font_up':
            painter.drawLine(19, 4, 19, 10)
    elif symbol in ('line_up', 'line_down'):
        painter.setPen(QtCore.Qt.NoPen)
        painter.setBrush(color)
        for y, width in ((3, 1.5), (8, 2), (13, 3), (19, 4)):
            painter.drawRoundedRect(QtCore.QRectF(2, y, 20, width), width / 2, width / 2)
        # Clear space around the overlaid sign so it remains legible on any
        # toolbar background.
        painter.setCompositionMode(QtGui.QPainter.CompositionMode_Clear)
        painter.drawEllipse(QtCore.QRectF(12, 0, 12, 12))
        painter.setCompositionMode(QtGui.QPainter.CompositionMode_SourceOver)
        painter.setPen(QtGui.QPen(color, 1.5, QtCore.Qt.SolidLine, QtCore.Qt.RoundCap))
        painter.drawLine(15, 6, 21, 6)
        if symbol == 'line_up':
            painter.drawLine(18, 3, 18, 9)
    elif symbol == 'follow':
        painter.drawLine(3, 12, 17, 12)
        painter.drawLine(12, 7, 17, 12)
        painter.drawLine(12, 17, 17, 12)
        painter.drawLine(21, 4, 21, 20)
    elif symbol == 'tooltip':
        painter.drawRoundedRect(QtCore.QRectF(2, 3, 15, 12), 1, 1)
        painter.drawLine(5, 7, 13, 7)
        painter.drawLine(5, 11, 10, 11)
        painter.setBrush(color)
        painter.drawPolygon(QtGui.QPolygonF([
            QtCore.QPointF(13, 12), QtCore.QPointF(16, 22),
            QtCore.QPointF(18, 18), QtCore.QPointF(22, 16),
        ]))
    elif symbol == 'fit':
        painter.drawLine(2, 12, 22, 12)
        painter.drawLine(12, 2, 12, 22)
        for end, inner in ((2, 6), (22, 18)):
            painter.drawLine(end, 12, inner, 8)
            painter.drawLine(end, 12, inner, 16)
            painter.drawLine(12, end, 8, inner)
            painter.drawLine(12, end, 16, inner)
    elif symbol == 'background':
        painter.setBrush(color)
        painter.drawPie(QtCore.QRectF(3, 3, 18, 18), 90 * 16, 180 * 16)
        painter.setBrush(QtCore.Qt.NoBrush)
        painter.drawEllipse(QtCore.QRectF(3, 3, 18, 18))
    elif symbol == 'legends':
        painter.drawRoundedRect(QtCore.QRectF(2, 3, 20, 18), 1, 1)
        for y in (7, 12, 17):
            painter.drawLine(5, y, 9, y)
            painter.drawLine(13, y, 19, y)


class _AxisLockedViewBox(qtg.ViewBox):
    """ViewBox with modifier-key-constrained scroll zoom.
    Ctrl+scroll  -> x-axis only
    Shift+scroll -> y-axis only
    plain scroll -> both axes (default)
    Hovering an axis takes precedence over modifiers (including pinch Ctrl).
    """

    def wheelEvent(self, ev, axis=None):
        axis = self.zoom_axis(ev.modifiers(), axis)
        super().wheelEvent(ev, axis=axis)

    @staticmethod
    def zoom_axis(mods, axis=None):
        if axis is not None:
            return axis
        if mods & QtCore.Qt.ControlModifier:
            return 0
        elif mods & QtCore.Qt.ShiftModifier:
            return 1
        return None


class _PlotterGestureEventFilter(QtCore.QObject):
    """Route native trackpad pinch zoom to the plot or hovered axis."""

    def __init__(self, plotter):
        super().__init__(plotter.win)
        self.plotter = plotter

    def eventFilter(self, obj, event):
        if event.type() == QtCore.QEvent.Leave and self.plotter.tiles is not None:
            self.plotter.tiles.clear_cursor()
        if (event.type() != QtCore.QEvent.NativeGesture
                or event.gestureType() != QtCore.Qt.ZoomNativeGesture):
            return super().eventFilter(obj, event)

        plotter = self.plotter
        pos = plotter.win.mapToScene(event.pos())
        view = None
        axis = None
        for name in ('bottom', 'left', 'right', 'top'):
            item = plotter.ax1.getAxis(name)
            # AxisItem.boundingRect also covers grid lines inside the plot.
            if item.isVisible() and item.rect().contains(item.mapFromScene(pos)):
                view = item.linkedView()
                axis = 0 if name in ('bottom', 'top') else 1
                break
        if view is None and plotter.ax1.vb.sceneBoundingRect().contains(pos):
            view = plotter.ax1.vb
        if view is None:
            return super().eventFilter(obj, event)

        axis = view.zoom_axis(event.modifiers(), axis)
        mask = [enabled and (axis is None or axis == i)
                for i, enabled in enumerate(view.mouseEnabled())]
        magnification = 1.0 + event.value()
        if not any(mask) or not np.isfinite(magnification) or magnification <= 0:
            return super().eventFilter(obj, event)
        # Magnifying the image shrinks the visible data range.
        scales = [1.0 / magnification if enabled else None for enabled in mask]
        view.scaleBy(scales, center=view.mapSceneToView(pos))
        view.sigRangeChangedManually.emit(mask)
        event.accept()
        return True


class _PlotterKeyEventFilter(QtCore.QObject):
    """Global key filter for plotter-window keyboard navigation."""

    def eventFilter(self, obj, event):
        if event.type() == QtCore.QEvent.KeyPress and OnlinePlotter.handle_keyboard_event(event):
            return True
        return super().eventFilter(obj, event)


class _SequenceSeriesItem:
    def __init__(self, series, name="", units=""):
        self._series = series
        self.name = name
        self.units = units

    @property
    def v(self):
        if len(self._series) == 0:
            return float("nan")
        return self._series[-1]


class _SeriesGroup:
    """Expose the artists represented by a single legend entry."""

    def __init__(self, artists):
        self.artists = artists

    def isVisible(self):
        return any(artist.isVisible() for artist in self.artists)

    def setVisible(self, visible):
        for artist in self.artists:
            artist.setVisible(visible)


class _ArrayLegendSample(qtg.ItemSample):
    """Draw and toggle the mean and realizations independently in one row."""

    _SWATCH_WIDTH = 20

    def __init__(self, realizations, mean, brush):
        realization_group = _SeriesGroup(realizations)
        groups = [mean, realization_group] if mean is not None else [realization_group]
        super().__init__(_SeriesGroup(groups))
        self.mean = mean
        self.realizations = realization_group
        self.brush = brush
        self.setFixedWidth(self._SWATCH_WIDTH * len(groups))

    def boundingRect(self):
        return QtCore.QRectF(0, 0, self.width(), 20)

    def paint(self, painter, *args):
        if self.mean is not None:
            painter.save()
            if not self.mean.isVisible():
                painter.setOpacity(painter.opacity() * 0.4)
            opts = self.mean.opts
            painter.setPen(qtg.mkPen(opts['pen']))
            painter.drawLine(1, 10, 19, 10)
            if opts['symbol'] is not None:
                painter.translate(10, 10)
                drawSymbol(painter, opts['symbol'], opts['symbolSize'],
                           opts['symbolPen'], opts['symbolBrush'])
            painter.restore()
        painter.save()
        if not self.realizations.isVisible():
            painter.setOpacity(painter.opacity() * 0.4)
        painter.setPen(qtg.mkPen(None))
        painter.setBrush(self.brush)
        painter.drawRect(QtCore.QRectF(self.width() - 18, 5, 16, 10))
        painter.restore()

    def mouseClickEvent(self, event):
        if event.button() == QtCore.Qt.LeftButton:
            artist = self.realizations
            if self.mean is not None and event.pos().x() < self._SWATCH_WIDTH:
                artist = self.mean
            artist.setVisible(not artist.isVisible())
            self.update()
            self.sigClicked.emit(self.item)
        event.accept()


class _ToggleLegend(qtg.LegendItem):
    """Give labels the same visibility toggle as their clickable swatches."""

    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        self.all_items_enabled = True

    def addItem(self, item, name):
        super().addItem(item, name)
        sample, label = self.items[-1]
        label.item.document().setDocumentMargin(0)
        self.layout.setAlignment(label, QtCore.Qt.AlignVCenter)
        label.setAcceptedMouseButtons(QtCore.Qt.LeftButton)
        label.item.setAcceptedMouseButtons(QtCore.Qt.NoButton)
        label.setCursor(QtCore.Qt.PointingHandCursor)
        sample.setCursor(QtCore.Qt.PointingHandCursor)
        # The label toggles everything in the row.
        label.mouseClickEvent = lambda event: qtg.ItemSample.mouseClickEvent(sample, event)

        sample.sigClicked.connect(lambda _item: self._update_label(sample, label))
        self._update_label(sample, label)

    def set_label_style(self, size, color):
        for _, label in self.items:
            label.setText(label.text, size=f"{size}pt", color=color)
            label.setFixedHeight(label.item.boundingRect().height())
        # Qt retains the previous row heights when a larger font shrinks.
        # Use the current text and swatch sizes to center each pair again.
        self.resize(self.layout.effectiveSizeHint(QtCore.Qt.MinimumSize))
        self.layout.activate()

    @staticmethod
    def _update_label(sample, label):
        label.setOpacity(1.0 if sample.item.isVisible() else 0.4)

    def toggle_all_items(self):
        self.all_items_enabled = not self.all_items_enabled
        for sample, label in self.items:
            sample.item.setVisible(self.all_items_enabled)
            sample.update()
            self._update_label(sample, label)


class OnlinePlotter:
    STATUS_STRIP_HEIGHT = 16
    STATUS_ALPHA = 128
    _AXIS_GRID_ATTRIBUTES = {
        'bottom': 'show_xgrid', 'left': 'show_y1grid', 'right': 'show_y2grid',
    }
    app = None
    main_window = None
    tab_widget = None
    follow_button = None
    tooltip_button = None
    instances = []
    font_targets = []
    tab_shortcuts = []
    key_event_filter = None
    KEYBOARD_ZOOM_IN_FACTOR = 1.15
    KEYBOARD_ZOOM_OUT_FACTOR = 1.0 / KEYBOARD_ZOOM_IN_FACTOR
    KEYBOARD_PAN_PIXELS = 80
    n_plotters = 0
    font_size_pt = 10
    min_font_size_pt = 6
    max_font_size_pt = 30
    UI_EVENT_PROCESS_INTERVAL_SEC = 0.02
    UI_EVENT_PROCESS_BUDGET_MS = 3
    _last_ui_event_process = 0.0
    # Fixed durations in seconds; a plotting year is 365 days.
    _SECONDS_PER_TIME_UNIT = {
        'nsec': 1e-9,
        'msec': 1e-3,
        'sec': 1.0,
        'min': 60.0,
        'hr': 3600.0,
        'days': 86400.0,
        'weeks': 604800.0,
        'years': 31536000.0,
    }

    @classmethod
    def build_window(cls, plotter_size=(0.9, 0.9)):
        if cls.app is None:
            cls.app = qtg.mkQApp()

        if cls.main_window is not None:
            return cls.main_window

        main_window = QtWidgets.QMainWindow()
        main_window.setWindowTitle("ESCLab")
        
        icon_resource = files("esclab.plotting").joinpath(
            "assets", "ESCLab_Logo_ico.png"
        )
        pixmap = QtGui.QPixmap()
        pixmap.loadFromData(icon_resource.read_bytes(), "PNG")
        main_window.setWindowIcon(QtGui.QIcon(pixmap))
        tab_widget = _WrappingTabWidget()
        selected_tab_color = tab_widget.palette().color(QtGui.QPalette.Button).darker(175)
        tab_widget.tab_selector.setStyleSheet(
            f"QPushButton:checked {{ background-color: {selected_tab_color.name()}; }}"
        )

        controls_widget = QtWidgets.QWidget()
        controls_layout = QtWidgets.QHBoxLayout(controls_widget)
        tab_widget.controls = controls_layout
        controls_layout.setContentsMargins(6, 6, 6, 0)
        controls_layout.setSpacing(6)

        font_up_button = plotter_button('font_up', "Increase font size")
        font_down_button = plotter_button('font_down', "Decrease font size")
        controls_layout.addWidget(font_up_button)
        controls_layout.addWidget(font_down_button)
        line_up_button = plotter_button('line_up', "Increase line widths by 10%")
        line_down_button = plotter_button('line_down', "Decrease line widths by 10%")
        controls_layout.addWidget(line_up_button)
        controls_layout.addWidget(line_down_button)
        tab_widget.line_width_scale = 1.0
        line_up_button.clicked.connect(lambda: cls.adjust_line_widths(1.1))
        line_down_button.clicked.connect(lambda: cls.adjust_line_widths(0.9))
        follow_button = plotter_button('follow', "Follow latest data", checkable=True)
        follow_button.setChecked(True)
        controls_layout.addWidget(follow_button)
        tooltip_button = plotter_button('tooltip', "Show cursor values", checkable=True)
        controls_layout.addWidget(tooltip_button)

        fit_all_button = plotter_button('fit', "Fit all data")
        controls_layout.addWidget(fit_all_button)
        
        save_png_button = plotter_button('save', "Save displayed plots as PNG")
        controls_layout.addWidget(save_png_button)
        background_button = plotter_button('background', "Toggle white background", checkable=True)
        controls_layout.addWidget(background_button)
        tab_widget.background_button = background_button
        tab_widget.light_background = None
        background_button.clicked.connect(cls.set_plot_background)

        controls_layout.addWidget(tab_widget.connections_button)
        
        controls_layout.addStretch()

        container = QtWidgets.QWidget()
        container_layout = QtWidgets.QVBoxLayout(container)
        container_layout.setContentsMargins(0, 0, 0, 0)
        container_layout.setSpacing(0)
        container_layout.addWidget(controls_widget)
        container_layout.addWidget(tab_widget.tab_selector)
        # Keep the selected plot (including a tile grid) intact behind the graph.
        plot_layout = QtWidgets.QVBoxLayout(tab_widget.plots)
        plot_layout.setContentsMargins(0, 0, 0, 0)
        plot_layout.addWidget(tab_widget)
        container_layout.addWidget(tab_widget.display)
        main_window.setCentralWidget(container)

        font_down_button.clicked.connect(lambda: cls.adjust_font_size(-1))
        font_up_button.clicked.connect(lambda: cls.adjust_font_size(1))
        follow_button.clicked.connect(lambda checked: cls.set_auto_follow(checked))
        tooltip_button.clicked.connect(lambda checked: cls.set_plot_tooltip(checked))
        fit_all_button.clicked.connect(lambda: cls.fit_current_tab_to_data())
        save_png_button.clicked.connect(lambda: cls.save_current_tab_png())
        next_tab_shortcut = QtWidgets.QShortcut(QtGui.QKeySequence("Ctrl+Tab"), main_window)
        prev_tab_shortcut = QtWidgets.QShortcut(QtGui.QKeySequence("Ctrl+Shift+Tab"), main_window)
        next_tab_shortcut.setContext(QtCore.Qt.WindowShortcut)
        prev_tab_shortcut.setContext(QtCore.Qt.WindowShortcut)
        next_tab_shortcut.activated.connect(lambda: cls.cycle_tabs(forward=True))
        prev_tab_shortcut.activated.connect(lambda: cls.cycle_tabs(forward=False))

        all_shortcuts = [next_tab_shortcut, prev_tab_shortcut]
        for shortcut in all_shortcuts:
            shortcut.setContext(QtCore.Qt.WindowShortcut)

        cls.tab_shortcuts = all_shortcuts
        cls.follow_button = follow_button
        cls.tooltip_button = tooltip_button

        if cls.key_event_filter is None:
            cls.key_event_filter = _PlotterKeyEventFilter()
            cls.app.installEventFilter(cls.key_event_filter)

        screen = QtWidgets.QApplication.primaryScreen()
        if screen is not None:
            screen_rect = screen.availableGeometry()
            if plotter_size is not None:
                if plotter_size[0] <= 1.0 and plotter_size[1] <= 1.0:
                    main_window.resize(int(screen_rect.width() * plotter_size[0]), int(screen_rect.height() * plotter_size[1]))
                else:
                    main_window.resize(plotter_size[0], plotter_size[1])
            frame = main_window.frameGeometry()
            frame.moveCenter(screen_rect.center())
            main_window.move(frame.topLeft())
        elif plotter_size is not None:
            if plotter_size[0] <= 1.0 and plotter_size[1] <= 1.0:
                main_window.resize(1000, 600)
            else:
                main_window.resize(plotter_size[0], plotter_size[1])

        main_window.show()
        cls.main_window = main_window
        cls.tab_widget = tab_widget
        return main_window

    @classmethod
    def cycle_tabs(cls, forward=True):
        if cls.tab_widget is None:
            return

        count = cls.tab_widget.count()
        if count <= 1:
            return

        current = cls.tab_widget.currentIndex()
        if current < 0:
            current = 0

        step = 1 if forward else -1
        cls.tab_widget.setCurrentIndex(cls.tab_widget.next_enabled(current, step))

    @classmethod
    def save_current_tab_png(cls, dpi=300):
        widget = cls._current_tab_widget()
        if widget is None:
            return
        
        path, _ = QtWidgets.QFileDialog.getSaveFileName(cls.main_window, "Save Image", "", "PNG Files (*.png)")
        if not path:
            return
            
        if not path.lower().endswith('.png'):
            path += '.png'
            
        screen_dpi = getattr(cls.main_window, 'logicalDpiX', lambda: 96.0)()
        scale_factor = dpi / screen_dpi

        orig_size = widget.size()
        scaled_width = int(orig_size.width() * scale_factor)
        scaled_height = int(orig_size.height() * scale_factor)
        scaled_size = QtCore.QSize(scaled_width, scaled_height)
        
        image = QtGui.QImage(scaled_size, QtGui.QImage.Format_ARGB32)
        image.fill(QtGui.QColor("white"))
        
        painter = QtGui.QPainter(image)
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        
        if hasattr(widget, 'scene') and widget.scene() is not None:
            target_rect = QtCore.QRectF(0, 0, scaled_size.width(), scaled_size.height())
            source_rect = QtCore.QRectF(0, 0, orig_size.width(), orig_size.height())
            
            # Temporarily disable ItemIgnoresTransformations for all items
            # (such as pyqtgraph's LegendItem) so they scale up correctly
            flags_to_restore = []
            export_items = []
            
            for item in widget.scene().items():
                if int(item.flags()) & QtWidgets.QGraphicsItem.ItemIgnoresTransformations:
                    item.setFlag(QtWidgets.QGraphicsItem.ItemIgnoresTransformations, False)
                    flags_to_restore.append(item)
                
                # Notify pyqtgraph items so cosmetic pens scale up natively
                if hasattr(item, 'setExportMode'):
                    item.setExportMode(True, {'resolutionScale': scale_factor, 'antialias': True})
                    export_items.append(item)
                    
            widget.scene().render(painter, target_rect, source_rect)
            
            # Restore the flags and export mode
            for item in flags_to_restore:
                item.setFlag(QtWidgets.QGraphicsItem.ItemIgnoresTransformations, True)
            for item in export_items:
                item.setExportMode(False)
        else:
            painter.scale(scale_factor, scale_factor)
            widget.render(painter)
            
        painter.end()
        
        # Set DPI metadata for the image file
        dpm = int(dpi * 100 / 2.54)
        image.setDotsPerMeterX(dpm)
        image.setDotsPerMeterY(dpm)
        
        image.save(path, "PNG")

    @classmethod
    def handle_keyboard_event(cls, event):
        """Handle Ctrl+zoom/pan keys for network tabs only."""
        if cls.main_window is None or cls.tab_widget is None:
            return False
        if not cls.main_window.isActiveWindow():
            return False

        mods = event.modifiers()
        if not (mods & QtCore.Qt.ControlModifier):
            return False
        if mods & QtCore.Qt.AltModifier or mods & QtCore.Qt.MetaModifier:
            return False

        key = event.key()
        if key in (QtCore.Qt.Key_Tab, QtCore.Qt.Key_Backtab):
            return False

        if key in (QtCore.Qt.Key_Minus, QtCore.Qt.Key_Underscore):
            return cls.zoom_current_network_tab(zoom_in=False)
        if key in (QtCore.Qt.Key_Plus, QtCore.Qt.Key_Equal):
            return cls.zoom_current_network_tab(zoom_in=True)
        if key == QtCore.Qt.Key_Up:
            return cls.pan_current_network_tab("up")
        if key == QtCore.Qt.Key_Down:
            return cls.pan_current_network_tab("down")
        if key == QtCore.Qt.Key_Left:
            return cls.pan_current_network_tab("left")
        if key == QtCore.Qt.Key_Right:
            return cls.pan_current_network_tab("right")

        return False

    @classmethod
    def _current_tab_widget(cls):
        if cls.tab_widget is None:
            return None
        if cls.tab_widget.display.currentWidget() is not cls.tab_widget.plots:
            return cls.tab_widget.display.currentWidget()
        return cls.tab_widget.current_tiles or cls.tab_widget.currentWidget()

    @classmethod
    def _current_network_view(cls):
        widget = cls._current_tab_widget()
        return getattr(widget, 'network_view', None)

    @classmethod
    def fit_current_tab_to_data(cls):
        widget = cls._current_tab_widget()
        if widget is None:
            return
        if widget is cls.tab_widget.current_tiles:
            for plotter in widget.plots:
                plotter._fit_to_full_data()
            return
        for plotter in cls.instances:
            if plotter.win is widget:
                plotter._fit_to_full_data()
                break

    @classmethod
    def zoom_current_network_tab(cls, zoom_in=True):
        view = cls._current_network_view()
        if view is None:
            return False

        factor = cls.KEYBOARD_ZOOM_IN_FACTOR if zoom_in else cls.KEYBOARD_ZOOM_OUT_FACTOR
        current_scale = view.transform().m11()
        if current_scale <= 0.0:
            current_scale = 1.0
        min_scale = getattr(view, "MIN_SCALE", 0.02)
        max_scale = getattr(view, "MAX_SCALE", 50.0)
        target_scale = max(min_scale, min(max_scale, current_scale * factor))
        scale_factor = target_scale / current_scale
        view.scale(scale_factor, scale_factor)
        callback = getattr(view, "transform_changed_callback", None)
        if callback is not None:
            callback()
        return True

    @classmethod
    def pan_current_network_tab(cls, direction):
        view = cls._current_network_view()
        if view is None:
            return False

        step = int(cls.KEYBOARD_PAN_PIXELS)
        hbar = view.horizontalScrollBar()
        vbar = view.verticalScrollBar()
        if direction == "left":
            hbar.setValue(hbar.value() - step)
        elif direction == "right":
            hbar.setValue(hbar.value() + step)
        elif direction == "up":
            vbar.setValue(vbar.value() - step)
        elif direction == "down":
            vbar.setValue(vbar.value() + step)
        else:
            return False

        return True

    """
    y1 | [a, b, c, ...] component input or output values to be plotted on axis 1
    y2 | [d, e, f, ...] component input or output values to be plotted on axis 2
    """

    def __init__(self, y1, y2, y1lim, y2lim, y1label, y2label, nmax_points, update_every, plotter_size=(0.9, 0.9), tab_title=None, show_live=True, time_units='sec', *, font_size=None, font_color='#c0c0c0', bg_color=None, line_weights=2, line_styles=None, line_colors=None, grid=True, grid_horizontal=True, grid_vertical=True, show_grid=True, show_y1grid=None, show_y2grid=None, show_xgrid=None, array_config=None, _network_model=None):
        """Plot time supplied in seconds using the selected display units.

        time_units must be nsec, msec, sec (default), min, hr, day, week,
        or year. A year is a fixed duration of 365 days. Each plotter has
        its own units, used for live and deferred rendering alike.
        """
        assert isinstance(y1, type([]))
        assert isinstance(y2, type([])) or y2 is None

        if not isinstance(time_units, str) or time_units not in self._SECONDS_PER_TIME_UNIT:
            valid_units = ', '.join(self._SECONDS_PER_TIME_UNIT)
            raise ValueError(f"Unsupported time_units {time_units!r}; expected one of: {valid_units}")
        self.time_units = time_units
        self._seconds_per_time_unit = self._SECONDS_PER_TIME_UNIT[time_units]
        self.show_live = show_live
        self._network_model = _network_model
        self.tiles = None
        self.compact_x = False
        self._display_ready = show_live
        self.current_step = -1
        self._fill_idx = 0
        self._auto_follow = True
        self.y1label = y1label
        self.y2label = y2label
        self.nmax_points = nmax_points
        self.update_every = update_every
        self.y1_items = [self._normalize_item(item, self.y1label, idx) for idx, item in enumerate(y1)]
        self.y2_items = None if y2 is None else [self._normalize_item(item, self.y2label, idx) for idx, item in enumerate(y2)]
        self._y1lim = y1lim
        self._y2lim = y2lim
        self._plotter_size = plotter_size
        self._tab_title = tab_title
        self.grid = grid
        self.grid_horizontal = grid_horizontal
        self.grid_vertical = grid_vertical
        self.show_grid = bool(show_grid)
        default_xgrid = self.show_grid and self.grid and self.grid_vertical
        self.show_xgrid = default_xgrid if show_xgrid is None else bool(show_xgrid)
        default_ygrid = self.show_grid and self.grid and self.grid_horizontal
        self.show_y1grid = default_ygrid if show_y1grid is None else bool(show_y1grid)
        self.show_y2grid = default_ygrid if show_y2grid is None else bool(show_y2grid)
        if font_size is not None and (not np.isfinite(font_size) or font_size <= 0):
            raise ValueError('font_size must be a positive finite number')
        self._initial_font_size = font_size
        self._font_size_baseline = OnlinePlotter.font_size_pt
        self.font_color = self._color(font_color)
        self._axis_colors = {name: QtGui.QColor(self.font_color)
                             for name in ('left', 'right')}
        self.bg_color = None if bg_color is None else self._color(bg_color)
        nseries = len(y1) + (len(y2) if y2 is not None else 0)
        configs = array_config if isinstance(array_config, list) else [array_config] * nseries
        if len(configs) != nseries:
            raise ValueError(f'array_config must contain exactly {nseries} values (y1 then y2)')
        self.array_config = [self._array_options(config) for config in configs]
        self._array_artists = {}
        self.line_weights = self._series_options(line_weights, nseries, 'line_weights')
        self.line_styles = self._series_options(line_styles, nseries, 'line_styles')
        self.line_colors = self._series_options(line_colors, nseries, 'line_colors')
        # Validate before creating windows, including for deferred plotters.
        self._line_options = [self._make_line_options(i) for i in range(nseries)]
        self._line_width_scale = 1.0
        self._timestep = 1.0

        # Pre-allocated numpy buffers, doubled on overflow; the initial size is
        # only a hint since timesteps (and so step count) can vary.
        self.preallocate(n_steps=1024, timestep=self._timestep)

        if show_live:
            self._build_widgets()
        else:
            self.y1_lines = []
            self.y2_lines = []

    @staticmethod
    def _array_options(config):
        defaults = dict(mode='fill_between', percentiles=(5, 95), indices=None,
                        show_mean=True, fill_alpha=0.2, spaghetti_alpha=0.15,
                        spaghetti_width=1, mean_width=None)
        if config is None:
            return defaults
        if not isinstance(config, dict):
            raise TypeError('array_config entries must be dicts or None')
        unknown = config.keys() - defaults.keys()
        if unknown:
            raise ValueError(f'Unknown array_config options: {sorted(unknown)}')
        defaults.update(config)
        mode = defaults['mode']
        if mode not in ('fill_between', 'spaghetti', 'indices'):
            raise ValueError('array_config mode must be fill_between, spaghetti, or indices')
        if mode == 'indices' and 'show_mean' not in config:
            defaults['show_mean'] = False
        percentiles = np.asarray(defaults['percentiles'], dtype=float)
        if percentiles.shape != (2,) or not np.all(np.isfinite(percentiles)) or not 0 <= percentiles[0] < percentiles[1] <= 100:
            raise ValueError('array_config percentiles must be two increasing numbers in [0, 100]')
        defaults['percentiles'] = tuple(percentiles)
        indices = defaults['indices']
        if indices is not None:
            if isinstance(indices, (int, np.integer)) and not isinstance(indices, bool):
                indices = [indices]
            if not isinstance(indices, (list, tuple, np.ndarray)) or not len(indices) or any(
                not isinstance(i, (int, np.integer)) or isinstance(i, bool) or i < 0 for i in indices
            ):
                raise ValueError('array_config indices must be a nonempty sequence of nonnegative integers')
            defaults['indices'] = list(dict.fromkeys(indices))
        if mode == 'indices' and indices is None:
            raise ValueError('array_config indices mode requires indices')
        if not isinstance(defaults['show_mean'], bool):
            raise ValueError('array_config show_mean must be bool')
        for key in ('fill_alpha', 'spaghetti_alpha'):
            if not np.isfinite(defaults[key]) or not 0 <= defaults[key] <= 1:
                raise ValueError(f'array_config {key} must be in [0, 1]')
        for key in ('spaghetti_width', 'mean_width'):
            value = defaults[key]
            if value is not None and (not np.isfinite(value) or value < 0):
                raise ValueError(f'array_config {key} must be finite and nonnegative')
        if defaults['spaghetti_width'] is None:
            raise ValueError('array_config spaghetti_width must be a number')
        return defaults

    @staticmethod
    def _color(value):
        if isinstance(value, QtGui.QColor):
            return QtGui.QColor(value)
        return QtGui.QColor.fromRgbF(*to_rgba(value))

    def _series_options(self, value, count, name):
        # Tuples represent scalar RGB(A) colors; lists represent series options.
        if isinstance(value, (list, np.ndarray)):
            value = list(value)
            nested = any(isinstance(item, (list, np.ndarray)) and
                         not (name == 'line_colors' and is_color_like(item))
                         for item in value)
            if nested:
                counts = (len(self.y1_items), len(self.y2_items or []))
                if len(value) != 2 or any(
                    not isinstance(group, (list, np.ndarray)) or len(group) != size
                    for group, size in zip(value, counts)
                ):
                    raise ValueError(f'{name} axis groups must contain {counts[0]} y1 '
                                     f'and {counts[1]} y2 values')
                value = [item for group in value for item in group]
            elif len(value) == 1:
                return value * count
            if len(value) != count:
                raise ValueError(f'{name} must contain exactly {count} values (y1 then y2)')
            return value
        return [value] * count

    def _make_line_options(self, index):
        palette = ['#377eb8', '#ff7f00', '#4daf4a', '#f781bf', '#a65628',
                   '#984ea3', '#999999', '#e41a1c', '#dede00', '#00ffe5', '#5d0ab6']
        width = self.line_weights[index]
        if width is None:
            width = 2
        if not np.isfinite(width) or width < 0:
            raise ValueError('line_weights must be finite nonnegative numbers')
        fmt = self.line_styles[index]
        if fmt is None:
            style, marker, fmt_color = ('-' if index < len(self.y1_items) else '--'), None, None
        else:
            # Reuse Matplotlib's format grammar, including marker/color combinations.
            style, marker, fmt_color = _process_plot_format(fmt)
        styles = {'-': QtCore.Qt.SolidLine, '--': QtCore.Qt.DashLine,
                  ':': QtCore.Qt.DotLine, '-.': QtCore.Qt.DashDotLine}
        color = self.line_colors[index]
        color = self._color(color if color is not None else
                            fmt_color if fmt_color is not None else palette[index % len(palette)])
        pen = None if style in (None, 'None', '', ' ') else qtg.mkPen(color, width=float(width), style=styles[style])
        symbol = None
        if marker not in (None, 'None', '', ' '):
            mpl_marker = MarkerStyle(marker)
            path = mpl_marker.get_path().transformed(mpl_marker.get_transform())
            symbol = QtGui.QPainterPath()
            for polygon in path.to_polygons(closed_only=False):
                symbol.addPolygon(QtGui.QPolygonF([QtCore.QPointF(float(x), float(-y)) for x, y in polygon]))
        return dict(pen=pen, symbol=symbol, symbolPen=qtg.mkPen(color), symbolBrush=qtg.mkBrush(color), symbolSize=7)

    @staticmethod
    def _normalize_item(item, axis_label, index):
        """
        If a component input/output is passed, return it directly. 
        If a list/tuple/array is passed, wrap it in a _SequenceSeriesItem 
        with a default name. If a single value is passed, wrap it in a 
        _SequenceSeriesItem with a default name.
        """
        if hasattr(item, "v"):  #item is a component input/output with a .v property
            return item
        if isinstance(item, (list, tuple, np.ndarray)):  #item is array-like
            fallback_name = axis_label if axis_label else f"Series {index + 1}"
            if index > 0 and axis_label:
                fallback_name = f"{axis_label} {index + 1}"
            return _SequenceSeriesItem(item, name=fallback_name)
        #item is a single value
        fallback_name = axis_label if axis_label else f"Series {index + 1}"
        return _SequenceSeriesItem([item], name=fallback_name)

    def _build_widgets(self):
        """Create all Qt plot widgets and register this plotter in the shared window."""
        OnlinePlotter.build_window(plotter_size=self._plotter_size)
        self.app = OnlinePlotter.app

        self.win = qtg.GraphicsLayoutWidget()
        self.win.network_model = self._network_model
        self._gesture_event_filter = _PlotterGestureEventFilter(self)
        self.win.viewport().installEventFilter(self._gesture_event_filter)
        if self.bg_color is not None:
            self.win.setBackground(self.bg_color)
        OnlinePlotter.n_plotters += 1
        tab_label = self._tab_title if self._tab_title not in [None, ""] else self.y1label if self.y1label not in [None, ""] else f"Plot {OnlinePlotter.n_plotters}"
        self.tab_label = tab_label
        OnlinePlotter.tab_widget.addTab(self.win, tab_label)

        self.ax1 = self.win.addPlot(viewBox=_AxisLockedViewBox())
        self.ax1.setLabel("bottom", f"Time ({self.time_units})")
        self.ax1.setLabel("left", self.y1label)
        self.legend_y1 = _ToggleLegend(offset=(10, 10))
        self.legend_y1.setParentItem(self.ax1.vb)
        self.ax1.legend = self.legend_y1
        self.legend_y1.setBrush(QtGui.QBrush(QtGui.QColor(255, 255, 255, 40)))
        self.legend_y2 = None
        self.ax1.showGrid(x=self.show_xgrid,
                          y=self.show_y1grid, alpha=0.3)
        # pyqtgraph's built-in autoscale button only fits the currently-loaded
        # window of data, not the full history; use the "Fit All" button instead.
        self.ax1.hideButtons()
        self._tooltip_vline = qtg.InfiniteLine(
            angle=90,
            movable=False,
            pen=qtg.mkPen(QtGui.QColor(220, 40, 40, 220), width=1.5),
        )
        self._tooltip_vline.setZValue(1000)
        self.ax1.addItem(self._tooltip_vline, ignoreBounds=True)
        self._tooltip_vline.hide()

        if self._y1lim is not None:
            self.ax1.setYRange(*self._y1lim)

        self.y1_lines = []
        c = 0
        for i in range(len(self.y1_items)):
            line = self.ax1.plot([], [], name=self.y1_items[i].name, **self._line_options[c])
            self.y1_lines.append(line)
            c += 1

        self.y2_lines = []
        if self.y2_items is not None:
            self.ax2 = _AxisLockedViewBox()
            self.ax1.showAxis("right")
            self.ax1.scene().addItem(self.ax2)
            self.ax1.getAxis("right").linkToView(self.ax2)
            self.ax1.getAxis("right").setGrid(
                0.3 if self.show_y2grid else False)
            self.ax2.setXLink(self.ax1)
            self.ax1.getAxis("right").setLabel(self.y2label, color="#c0c0c0")
            self.legend_y2 = _ToggleLegend(offset=(-10, 10))
            self.legend_y2.setBrush(QtGui.QBrush(QtGui.QColor(255, 255, 255, 40)))
            self.legend_y2.setParentItem(self.ax1.vb)

            if self._y2lim is not None:
                self.ax2.setYRange(*self._y2lim)

            def updateViews():
                self.ax2.setGeometry(self.ax1.vb.sceneBoundingRect())
                self.ax2.linkedViewChanged(self.ax1.vb, self.ax2.XAxis)

            updateViews()
            self.ax1.vb.sigResized.connect(updateViews)

            for i in range(len(self.y2_items)):
                line = qtg.PlotDataItem([], [], name=self.y2_items[i].name, **self._line_options[c])
                self.ax2.addItem(line)
                self.legend_y2.addItem(line, self.y2_items[i].name)
                self.y2_lines.append(line)
                c += 1

        self._add_axis_controls()
        self.win.nextRow()
        self.ax_conv = self.win.addPlot()
        self.ax_conv.setFixedHeight(self.STATUS_STRIP_HEIGHT)
        for _axis in ("left", "bottom", "right", "top"):
            self.ax_conv.hideAxis(_axis)
        self.ax_conv.hideButtons()
        self.ax_conv.setMouseEnabled(x=False, y=False)
        self.ax_conv.setYRange(0, 1, padding=0)
        self.ax_conv.setXLink(self.ax1)
        self._conv_bar_item = None

        self.win.nextRow()
        self.ax_iter = self.win.addPlot()
        self.ax_iter.setFixedHeight(self.STATUS_STRIP_HEIGHT)
        for _axis in ("left", "bottom", "right", "top"):
            self.ax_iter.hideAxis(_axis)
        self.ax_iter.hideButtons()
        self.ax_iter.setMouseEnabled(x=False, y=False)
        self.ax_iter.setYRange(0, 1, padding=0)
        self.ax_iter.setXLink(self.ax1)
        self._iter_bar_item = None
        self._status_labels = []
        for strip, text, description in ((self.ax_conv, 'Fails', 'Convergence failures'),
                                         (self.ax_iter, 'Iters', 'Iteration count')):
            strip.vb.setBorder(qtg.mkPen(119, 119, 119, self.STATUS_ALPHA, width=1))
            label = qtg.LabelItem(text, justify='right')
            label.item.document().setDocumentMargin(0)
            label.setToolTip(description)
            # Use the unused left-axis cell for a horizontal strip label.
            strip.layout.removeItem(strip.getAxis('left'))
            strip.layout.addItem(label, 2, 0)
            strip.layout.setColumnSpacing(0, 4)
            self._status_labels.append(label)
        self.ax1.vb.geometryChanged.connect(self._align_status_strips)

        if self not in OnlinePlotter.instances:
            OnlinePlotter.instances.append(self)
        self.apply_font_size()
        self.ax1.vb.sigRangeChangedManually.connect(self._on_range_changed_manually)
        self._setup_strip_tooltip()
        self._scale_line_widths(OnlinePlotter.tab_widget.line_width_scale / self._line_width_scale)
        if OnlinePlotter.tab_widget.light_background is not None:
            self._apply_background(OnlinePlotter.tab_widget.light_background)

    def _finalize(self):
        """Build deferred widgets once and refresh the retained buffered data."""
        if not hasattr(self, 'win'):
            self._build_widgets()
        self._display_ready = True
        self.__refresh_plot()

    def _add_axis_controls(self):
        self._axis_color_buttons = {}
        self._axis_grid_buttons = {}
        self._axis_legend_buttons = {}
        for name, column, label in (('left', 0, 'y1'), ('right', 2, 'y2')):
            if name == 'right' and self.y2_items is None:
                continue
            corner = qtg.GraphicsWidget()
            corner.setMinimumSize(72, 18)
            corner.setMaximumSize(72, 18)
            button = qtg.ButtonItem(pixmap=QtGui.QPixmap(18, 18),
                                    width=18, parentItem=corner)
            button.setCursor(QtCore.Qt.PointingHandCursor)
            button.setToolTip(f'Change {label} axis and grid color')
            button.clicked.connect(lambda item, axis=name: self._choose_axis_color(axis))
            # The corner above each y axis leaves the tick labels unobstructed.
            self.ax1.layout.addItem(corner, 1, column,
                                    alignment=QtCore.Qt.AlignCenter)
            # Controls can be wider than the tick labels. Keep the axis line
            # against the plot instead of leaving a gap inside that column.
            self.ax1.layout.setAlignment(
                self.ax1.getAxis(name),
                QtCore.Qt.AlignRight if name == 'left' else QtCore.Qt.AlignLeft,
            )
            self._axis_color_buttons[name] = button
            toggle = qtg.ButtonItem(pixmap=QtGui.QPixmap(18, 18),
                                    width=18, parentItem=corner)
            toggle.setPos(18, 0)
            toggle.setCursor(QtCore.Qt.PointingHandCursor)
            toggle.clicked.connect(lambda item, axis=name: self._toggle_axis_grid(axis))
            self._axis_grid_buttons[name] = toggle
            legend = self.legend_y1 if name == 'left' else self.legend_y2
            button = qtg.ButtonItem(pixmap=QtGui.QPixmap(18, 18),
                                    width=18, parentItem=corner)
            button.setPos(54, 0)
            button.setCursor(QtCore.Qt.PointingHandCursor)
            button.clicked.connect(lambda item, legend=legend: self._toggle_axis_legend(legend))
            self._axis_legend_buttons[name] = button

        corner = qtg.GraphicsWidget()
        corner.setMinimumSize(36, 18)
        corner.setMaximumSize(36, 18)
        toggle = qtg.ButtonItem(pixmap=QtGui.QPixmap(18, 18),
                                width=18, parentItem=corner)
        toggle.setCursor(QtCore.Qt.PointingHandCursor)
        toggle.clicked.connect(lambda item: self._toggle_axis_grid('bottom'))
        self.ax1.layout.addItem(corner, 3, 0,
                                alignment=QtCore.Qt.AlignRight | QtCore.Qt.AlignTop)
        self._axis_grid_buttons['bottom'] = toggle
        self._axis_fit_buttons = {}
        for name, grid_button in self._axis_grid_buttons.items():
            button = qtg.ButtonItem(pixmap=QtGui.QPixmap(18, 18),
                                    width=18, parentItem=grid_button.parentItem())
            button.setPos(grid_button.pos().x() + 18, 0)
            button.setCursor(QtCore.Qt.PointingHandCursor)
            label = {'bottom': 'x', 'left': 'y1', 'right': 'y2'}[name]
            button.setToolTip(f'Fit {label} axis to full data history')
            button.clicked.connect(lambda item, axis=name: self._fit_to_full_data(axis))
            self._axis_fit_buttons[name] = button

    def _update_axis_fit_buttons(self):
        for name, button in self._axis_fit_buttons.items():
            icon = QtGui.QPixmap(18, 18)
            icon.fill(QtCore.Qt.transparent)
            painter = QtGui.QPainter(icon)
            painter.setPen(self._axis_colors.get(name, self.font_color))
            painter.translate(9, 9)
            if name != 'bottom':
                painter.rotate(90)
            # Outward arrows between two bounds, occupying a 10 px square.
            painter.drawLine(-5, -5, -5, 4)
            painter.drawLine(4, -5, 4, 4)
            painter.drawLine(-5, 0, 4, 0)
            for end, inner in ((-5, -3), (4, 2)):
                painter.drawLine(end, 0, inner, -2)
                painter.drawLine(end, 0, inner, 2)
            painter.end()
            button.setPixmap(icon)

    def _toggle_axis_legend(self, legend):
        legend.toggle_all_items()
        self._update_axis_legend_buttons()
        if self.tiles is not None:
            self.tiles.update_controls()

    def _update_axis_legend_buttons(self):
        for name, button in self._axis_legend_buttons.items():
            legend, label = ((self.legend_y1, 'y1') if name == 'left'
                             else (self.legend_y2, 'y2'))
            enabled = legend.all_items_enabled
            button.setToolTip(f'{"Hide" if enabled else "Show"} all {label} series')
            icon = QtGui.QPixmap(18, 18)
            icon.fill(QtCore.Qt.transparent)
            painter = QtGui.QPainter(icon)
            color = QtGui.QColor(self._axis_colors[name])
            painter.setPen(color if enabled else QtGui.QColor('#808080'))
            if enabled:
                color.setAlphaF(0.35)
                painter.setBrush(color)
            painter.drawRect(3, 4, 11, 9)
            painter.drawLine(5, 8, 12, 8)
            painter.end()
            button.setPixmap(icon)

    def _axis_grid_enabled(self, name):
        return getattr(self, self._AXIS_GRID_ATTRIBUTES[name])

    @property
    def _linked_plots(self):
        return self.tiles.plots if self.tiles is not None else (self,)

    def _toggle_axis_grid(self, name):
        enabled = not self._axis_grid_enabled(name)
        for p in self._linked_plots:
            p._set_axis_grid(name, enabled)

    def _set_axis_grid(self, name, enabled):
        setattr(self, self._AXIS_GRID_ATTRIBUTES[name], enabled)
        self.ax1.getAxis(name).setGrid(0.3 if enabled else False)
        self._update_axis_grid_buttons()

    def _update_axis_grid_buttons(self):
        for name, button in self._axis_grid_buttons.items():
            enabled = self._axis_grid_enabled(name)
            label = {'bottom': 'x', 'left': 'y1', 'right': 'y2'}[name]
            button.setToolTip(f'{"Hide" if enabled else "Show"} {label} grid')
            icon = QtGui.QPixmap(18, 18)
            icon.fill(QtCore.Qt.transparent)
            painter = QtGui.QPainter(icon)
            color = self._axis_colors.get(name, self.font_color)
            painter.setPen(color if enabled else QtGui.QColor('#808080'))
            painter.drawRect(4, 4, 9, 9)
            if enabled:
                for offset in (7, 10):
                    painter.drawLine(offset, 4, offset, 13)
                    painter.drawLine(4, offset, 13, offset)
            else:
                painter.drawLine(4, 13, 13, 4)
            painter.end()
            button.setPixmap(icon)

    def _choose_axis_color(self, name):
        color = QtWidgets.QColorDialog.getColor(
            self._axis_colors[name], OnlinePlotter.main_window,
            f'Choose {"y1" if name == "left" else "y2"} axis color')
        if color.isValid():
            for p in self._linked_plots:
                p._axis_colors[name] = QtGui.QColor(color)
                p.apply_font_size()

    def _update_axis_color_buttons(self):
        for name, button in self._axis_color_buttons.items():
            swatch = QtGui.QPixmap(18, 18)
            swatch.fill(QtCore.Qt.transparent)
            painter = QtGui.QPainter(swatch)
            painter.setPen(QtGui.QColor('#808080'))
            painter.setBrush(self._axis_colors[name])
            painter.drawRect(4, 4, 9, 9)
            painter.end()
            button.setPixmap(swatch)
        self._update_axis_grid_buttons()
        self._update_axis_fit_buttons()
        self._update_axis_legend_buttons()
        if self.tiles is not None:
            self.tiles.update_controls()

    @classmethod
    def adjust_line_widths(cls, factor):
        """Scale all data traces, preserving their individual widths and styles."""
        if cls.tab_widget is None:
            return
        cls.tab_widget.line_width_scale *= factor
        for plotter in cls.instances:
            plotter._scale_line_widths(factor)

    def _scale_line_widths(self, factor):
        if factor == 1:
            return

        def scaled_pen(pen):
            if pen is None:
                return None
            pen = qtg.mkPen(pen)
            if pen.style() != QtCore.Qt.NoPen:
                pen.setWidthF((pen.widthF() or 1.0) * factor)
            return pen

        self._line_width_scale *= factor
        # Keep settings used by lazily created array artists in sync too.
        for options in self._line_options:
            options['pen'] = scaled_pen(options['pen'])
        for config in self.array_config:
            config['spaghetti_width'] *= factor
            if config['mean_width'] is not None:
                config['mean_width'] *= factor
        lines = self.y1_lines + self.y2_lines
        for members, _ in self._array_artists.values():
            lines += [line for _, line in members]
        for line in lines:
            line.setPen(scaled_pen(line.opts['pen']))
        for legend in (self.legend_y1, self.legend_y2):
            if legend is not None:
                for sample, _ in legend.items:
                    sample.update()

    @classmethod
    def set_plot_background(cls, light):
        """Set contrasting foregrounds on all data plots in the shared window."""
        if cls.tab_widget is None:
            return
        cls.tab_widget.light_background = bool(light)
        cls.tab_widget.background_button.setChecked(bool(light))
        tiles = set()
        for p in cls.instances:
            p._apply_background(light)
            if p.tiles is not None:
                tiles.add(p.tiles)
        for grid in tiles:
            grid.set_background(light)

    def _apply_background(self, light):
        self.bg_color = QtGui.QColor('white' if light else 'black')
        self.font_color = QtGui.QColor('black' if light else 'white')
        self.win.setBackground(self.bg_color)
        for name in ('left', 'right', 'bottom'):
            self._axis_colors[name] = QtGui.QColor(self.font_color)
        for legend in (self.legend_y1, self.legend_y2):
            if legend is not None:
                color = QtGui.QColor(self.font_color)
                color.setAlpha(40)
                legend.setBrush(QtGui.QBrush(color))
        self.apply_font_size()
        self._update_tooltip_style()

    @classmethod
    def adjust_font_size(cls, delta):
        new_font_size = max(cls.min_font_size_pt, min(cls.max_font_size_pt, cls.font_size_pt + delta))
        if new_font_size == cls.font_size_pt:
            return

        cls.font_size_pt = new_font_size
        for plotter in cls.instances:
            plotter.apply_font_size()
        for target in cls.font_targets:
            target.apply_font_size()

    @classmethod
    def register_font_target(cls, target):
        if target not in cls.font_targets:
            cls.font_targets.append(target)

    @property
    def plot_font_size(self):
        if self._initial_font_size is None:
            return OnlinePlotter.font_size_pt
        return max(1, self._initial_font_size + OnlinePlotter.font_size_pt - self._font_size_baseline)

    def apply_font_size(self):
        size = self.plot_font_size
        tick_font = QtGui.QFont()
        tick_font.setPointSizeF(size)
        label_color = self._axis_colors.get('bottom', self.font_color).name(QtGui.QColor.HexArgb)
        label_style = {"font-size": f"{size}pt"}
        if self.tiles is not None:
            self.ax1.setTitle(escape(self.tab_label), color=self.font_color)

        for name in ('left', 'bottom', 'right', 'top'):
            axis = self.ax1.getAxis(name)
            color = self._axis_colors.get(name, self.font_color)
            axis.setTextPen(color)
            axis.setPen(color)

        left_axis = self.ax1.getAxis("left")
        bottom_axis = self.ax1.getAxis("bottom")
        left_axis.setStyle(tickFont=tick_font)
        bottom_axis.setStyle(tickFont=tick_font)

        self.ax1.setLabel("left", self.y1label,
                          color=self._axis_colors['left'].name(QtGui.QColor.HexArgb),
                          **label_style)
        self.ax1.setLabel("bottom", f"Time ({self.time_units})", color=label_color, **label_style)
        if self.compact_x:
            bottom_axis.showLabel(False)

        if self.legend_y1 is not None:
            label_font = self.legend_y1.font()
            label_font.setPointSizeF(size)
            self.legend_y1.setFont(label_font)

            self.legend_y1.set_label_style(size, self.font_color)

        if self.y2_items is not None:
            right_axis = self.ax1.getAxis("right")
            right_axis.setStyle(tickFont=tick_font)
            right_axis.setLabel(self.y2label,
                                color=self._axis_colors['right'].name(QtGui.QColor.HexArgb),
                                **label_style)

            if self.legend_y2 is not None:
                self.legend_y2.set_label_style(size, self.font_color)
        for label in self._status_labels:
            label.setText(label.text, size=f"{min(size, 11)}px", color=self.font_color)
        self._align_status_strips()
        self._update_axis_color_buttons()

    def _align_status_strips(self):
        if self.tiles is None:
            self._set_status_margins(self.ax1.vb.geometry().left(),
                                     self.ax1.width() - self.ax1.vb.geometry().right())

    def _set_status_margins(self, left, right):
        # Reserve enough room for both labels, even before the axes are laid out.
        label_width = np.ceil(max(label.item.boundingRect().width() for label in self._status_labels))
        for strip in (self.ax_conv, self.ax_iter):
            strip.layout.setColumnFixedWidth(0, max(label_width, left - 5))
            strip.layout.setColumnFixedWidth(2, max(0, right - 1))

    @staticmethod
    def _status_brush(f, colors):
        """Interpolate a translucent three-color scale over a normalized fraction."""
        position = float(np.clip(f, 0., 1.)) * 2
        index = min(int(position), 1)
        blend = position - index
        start, end = (QtGui.QColor(c) for c in colors[index:index + 2])
        rgb = [round(a + (b - a) * blend)
               for a, b in zip(start.getRgb()[:3], end.getRgb()[:3])]
        return QtGui.QBrush(QtGui.QColor(*rgb, OnlinePlotter.STATUS_ALPHA))

    @staticmethod
    def _fraction_to_brush(f):
        if f <= 0.0:
            return QtGui.QBrush(QtGui.QColor(0, 0, 0, 0))
        return OnlinePlotter._status_brush(f, ('#E5AE38', '#E87524', '#D64541'))

    @staticmethod
    def _iter_fraction_to_brush(f):
        return OnlinePlotter._status_brush(f, ('#348ABD', '#E5AE38', '#D64541'))

    def preallocate(self, n_steps=None, timestep=1.0):
        self._fill_idx = 0
        self._timestep = timestep
        cap = max(1, int(n_steps) if n_steps is not None else 1024)
        self._capacity = cap
        self.x_data = np.empty(cap, dtype=float)
        self.y1_data = [np.empty(cap, dtype=float) for _ in self.y1_items]
        self.y2_data = [np.empty(cap, dtype=float) for _ in self.y2_items] if self.y2_items is not None else []
        self.conv_data = np.empty(cap, dtype=float)
        self.iter_data = np.empty(cap, dtype=float)
        self.iter_count_data = np.empty(cap, dtype=float)
        self._step_timesteps = np.empty(cap, dtype=float)
        self._signal_shapes = [None] * (len(self.y1_items) + len(self.y2_items or []))

    def _grow_if_needed(self):
        """Double buffer capacity on overflow; correct regardless of timestep variability."""
        if self._fill_idx < self._capacity:
            return
        new_cap = self._capacity * 2

        def _grow(arr):
            new_arr = np.empty((new_cap,) + arr.shape[1:], dtype=arr.dtype)
            new_arr[: arr.shape[0]] = arr
            return new_arr

        self.x_data = _grow(self.x_data)
        self.y1_data = [_grow(a) for a in self.y1_data]
        if self.y2_items is not None:
            self.y2_data = [_grow(a) for a in self.y2_data]
        self.conv_data = _grow(self.conv_data)
        self.iter_data = _grow(self.iter_data)
        self.iter_count_data = _grow(self.iter_count_data)
        self._step_timesteps = _grow(self._step_timesteps)
        self._capacity = new_cap

    def truncate(self, length, current_step, timestep, *, redraw=True):
        """Retain a saved prefix; Model can defer redraw until its restore commits."""
        if not isinstance(length, (int, np.integer)) or not 0 <= length <= self._fill_idx:
            raise ValueError('Cannot truncate: retained plot prefix is unavailable.')
        self._fill_idx = length
        self.current_step = current_step
        self._timestep = timestep
        if redraw:
            self._refresh_after_restore()

    def _refresh_after_restore(self):
        if hasattr(self, 'win'):
            self._hide_tooltip()
            self.__refresh_plot()

    def log_step(self, time, conv_fraction=0.0, iter_fraction=0.0, timestep=None, *, iteration_count=None):
        """Buffer a step with time and timestep supplied in seconds."""
        values = []
        items = self.y1_items + (self.y2_items or [])
        for j, item in enumerate(items):
            value = np.asarray(item.v, dtype=float)
            if value.ndim == 2 and value.shape[0] == 1:
                value = value[0]
            if value.ndim > 1 or (value.ndim == 1 and value.size == 0):
                raise ValueError(f'{item.name}: plotted values must be scalar or nonempty arrays shaped (m,) or (1, m)')
            if self._signal_shapes[j] is not None and value.shape != self._signal_shapes[j]:
                raise ValueError(f'{item.name}: plotted value shape changed from {self._signal_shapes[j]} to {value.shape}')
            indices = self.array_config[j]['indices']
            if value.ndim == 1 and indices is not None and max(indices) >= value.size:
                raise ValueError(f'{item.name}: array_config index {max(indices)} is out of range for {value.size} members')
            values.append(value)
        self.current_step += 1
        if timestep is None:
            timestep = self._timestep

        self._grow_if_needed()
        idx = self._fill_idx

        self.x_data[idx] = time / self._seconds_per_time_unit
        self.conv_data[idx] = conv_fraction
        self.iter_data[idx] = iter_fraction
        self.iter_count_data[idx] = np.nan if iteration_count is None else iteration_count
        self._step_timesteps[idx] = timestep / self._seconds_per_time_unit

        for j, value in enumerate(values):
            buffers = self.y1_data if j < len(self.y1_items) else self.y2_data
            k = j if j < len(self.y1_items) else j - len(self.y1_items)
            if self._signal_shapes[j] is None:
                buffers[k] = np.empty((self._capacity,) + value.shape, dtype=float)
                self._signal_shapes[j] = value.shape
            buffers[k][idx] = value

        self._fill_idx += 1

        if self.show_live and self.current_step % self.update_every == 0:
            self.__refresh_plot()

    def __refresh_plot(self):
        n = self._fill_idx
        if self._auto_follow and n and (self.tiles is None or self.tiles.leader is self):
            x_view = self.x_data[:n]
            x_start = x_view[max(0, n - self.nmax_points)]
            x_end = x_view[n - 1]
            self.ax1.setXRange(x_start, x_end, padding=0.02)

        self._render_visible_window()

    def _render_visible_window(self):
        """Re-slice buffered data to whatever the current view range covers and push it to the plot items.

        Needed both after new steps are logged and after a manual pan/zoom, since the
        latter doesn't add new data but does change which slice of the buffers is visible.
        """
        if not self._display_ready:
            return
        n = self._fill_idx
        x_view = self.x_data[:n]

        # Only render points that fall in (or near) the current view: rendering
        # cost must depend on what's on screen, not on total steps taken so far.
        view_x_start, view_x_end = self.ax1.viewRange()[0]
        start_idx = max(0, int(np.searchsorted(x_view, view_x_start, side="left")) - 1)
        end_idx = min(n, int(np.searchsorted(x_view, view_x_end, side="right")) + 1)

        x_render = x_view[start_idx:end_idx]

        for axis, (lines, buffers, items) in enumerate((
            (self.y1_lines, self.y1_data, self.y1_items),
            (self.y2_lines, self.y2_data, self.y2_items or []),
        )):
            for i, line in enumerate(lines):
                values = buffers[i][start_idx:end_idx]
                if values.ndim == 1:
                    line.setData(x_render, values)
                else:
                    index = i if axis == 0 else len(self.y1_items) + i
                    self._render_array(index, axis, line, items[i], x_render, values)

        if self.tiles is not None and self.tiles.leader is not self:
            return
        if self._conv_bar_item is not None:
            self.ax_conv.removeItem(self._conv_bar_item)
            self._conv_bar_item = None
        conv_data = self.conv_data[start_idx:end_idx]
        nc_mask = conv_data > 0
        if np.any(nc_mask):
            nc_x = x_render[nc_mask]
            nc_widths = self._step_timesteps[start_idx:end_idx][nc_mask]
            brushes = [self._fraction_to_brush(f) for f in conv_data[nc_mask]]
            self._conv_bar_item = qtg.BarGraphItem(
                x0=nc_x - (nc_widths * 0.5),
                x1=nc_x + (nc_widths * 0.5),
                height=1,
                brushes=brushes,
                pen=qtg.mkPen(None),
            )
            self.ax_conv.addItem(self._conv_bar_item)

        if self._iter_bar_item is not None:
            self.ax_iter.removeItem(self._iter_bar_item)
            self._iter_bar_item = None
        if n == 0:
            return
        iter_data = self.iter_data[start_idx:end_idx]
        iter_widths = self._step_timesteps[start_idx:end_idx]
        iter_brushes = [self._iter_fraction_to_brush(f) for f in iter_data]
        self._iter_bar_item = qtg.BarGraphItem(
            x0=x_render - (iter_widths * 0.5),
            x1=x_render + (iter_widths * 0.5),
            height=1,
            brushes=iter_brushes,
            pen=qtg.mkPen(None),
        )
        self.ax_iter.addItem(self._iter_bar_item)

    def _render_array(self, index, axis, mean_line, item, x, values):
        config = self.array_config[index]
        if index not in self._array_artists:
            target = self.ax1 if axis == 0 else self.ax2
            legend = self.legend_y1 if axis == 0 else self.legend_y2
            color = self._line_options[index]['symbolBrush'].color()
            # The initial legend entry can be toggled before the first array is drawn.
            visible = mean_line.isVisible()
            mode = config['mode']
            show_mean = config['show_mean']
            group_members = show_mean or mode == 'spaghetti'
            member_color = QtGui.QColor(color)
            if mode == 'spaghetti':
                member_color.setAlphaF(config['spaghetti_alpha'])
            brush = qtg.mkBrush(member_color)
            realizations = []
            label = item.name
            legend.removeItem(mean_line)
            members = config['indices']
            if members is None:
                members = range(values.shape[1]) if mode == 'spaghetti' else ()
            member_lines = []
            for member in members:
                options = self._line_options[index]
                if mode == 'spaghetti':
                    options = dict(pen=qtg.mkPen(member_color, width=config['spaghetti_width']))
                line = qtg.PlotDataItem([], [], **options)
                target.addItem(line)
                line.setVisible(visible)
                if group_members:
                    realizations.append(line)
                else:
                    legend.addItem(line, f'{item.name}[{member}]')
                member_lines.append((member, line))
            bounds = None
            if mode == 'fill_between':
                # PlotDataItem skips updating its curve when pen=None, leaving
                # FillBetweenItem with an empty path. PlotCurveItem retains
                # boundary geometry even when its outline is not drawn.
                lower = qtg.PlotCurveItem(pen=None)
                upper = qtg.PlotCurveItem(pen=None)
                target.addItem(lower)
                target.addItem(upper)
                fill_color = QtGui.QColor(color)
                fill_color.setAlphaF(config['fill_alpha'])
                brush = qtg.mkBrush(fill_color)
                fill = qtg.FillBetweenItem(lower, upper, brush=brush)
                fill.setZValue(-10)
                target.addItem(fill)
                bounds = (lower, upper, fill)
                for artist in bounds:
                    artist.setVisible(visible)
                realizations.extend(bounds)
            mean_line.setVisible(visible and show_mean)
            if show_mean:
                mean_line.setZValue(10)
                if config['mean_width'] is not None:
                    pen = qtg.mkPen(mean_line.opts['pen'])
                    pen.setWidthF(config['mean_width'])
                    mean_line.setPen(pen)
            elif mode == 'fill_between':
                low, high = config['percentiles']
                label = f'{item.name} ({low:g}–{high:g}%)'
            elif mode == 'spaghetti':
                label = f'{item.name} realizations'
            if realizations:
                legend.addItem(_ArrayLegendSample(realizations, mean_line if show_mean else None, brush), label)
            self._array_artists[index] = (member_lines, bounds)
            self.apply_font_size()
        member_lines, bounds = self._array_artists[index]
        mean_line.setData(x, values.mean(axis=1))
        for member, line in member_lines:
            line.setData(x, values[:, member])
        if bounds is not None:
            lower, upper = np.percentile(values, config['percentiles'], axis=1) if len(values) else ([], [])
            bounds[0].setData(x, lower)
            bounds[1].setData(x, upper)

    def _fit_to_full_data(self, axis=None):
        """Zoom out to the entire logged history, bypassing pyqtgraph's own autoscale
        button which only fits to whatever slice is currently set on the plot items.
        axis optionally restricts fitting to bottom (X), left (Y1), or right (Y2).
        """
        n = self._fill_idx
        if n == 0 or not self._display_ready:
            return

        if self.tiles is None or axis in (None, 'bottom'):
            self._stop_follow()

        if axis == 'bottom' or (axis is not None and self.tiles is None):
            # Loading a wider X slice must not autorange the other axes.
            for p in self._linked_plots:
                p.ax1.vb.disableAutoRange()
                if p.y2_items is not None:
                    p.ax2.disableAutoRange()

        x_view = self.x_data[:n]
        if axis in (None, 'bottom'):
            self.ax1.setXRange(x_view[0], x_view[n - 1], padding=0.02)
            if self.tiles and axis == 'bottom':
                for p in self.tiles.plots:
                    if p is not self:
                        p._render_visible_window()

        for name, offset, buffers, target, limits in (
            ('left', 0, self.y1_data, self.ax1, self._y1lim),
            ('right', len(self.y1_items), self.y2_data, getattr(self, 'ax2', None), self._y2lim),
        ):
            if target is None or limits is not None or axis not in (None, name):
                continue
            ranges = []
            for i, buffer in enumerate(buffers):
                values = self._plotted_values(offset + i, buffer[:n])
                finite = values[np.isfinite(values)]
                if finite.size:
                    ranges.append((finite.min(), finite.max()))
            # Preserve the Y range when every trace is hidden or nonfinite.
            if ranges:
                low = min(low for low, _ in ranges)
                high = max(high for _, high in ranges)
                if low == high:
                    # Qt otherwise retains the previous span for flat data,
                    # which can still reflect a now-hidden outlier.
                    margin = max(abs(low) * 0.01, 0.5)
                    low, high = low - margin, high + margin
                target.setYRange(low, high, padding=0.05)

        self._render_visible_window()

    def _plotted_values(self, index, values):
        """Bounds for Fit All reflect the selected traces and statistics."""
        lines = self.y1_lines + self.y2_lines
        if values.ndim == 1:
            return values if lines[index].isVisible() else np.empty(0)
        config = self.array_config[index]
        displayed = []
        if lines[index].isVisible():
            displayed.append(values.mean(axis=1).ravel())
        member_lines, bounds = self._array_artists.get(index, ([], None))
        if bounds is not None and bounds[2].isVisible():
            displayed.append(np.percentile(values, config['percentiles'], axis=1).ravel())
        members = [member for member, line in member_lines if line.isVisible()]
        if members:
            displayed.append(values[:, members].ravel())
        return np.concatenate(displayed) if displayed else np.empty(0)

    def _setup_strip_tooltip(self):
        self._strip_proxy = qtg.SignalProxy(self.ax1.scene().sigMouseMoved, rateLimit=20, slot=self._on_strip_mouse_move)
        self._tooltip_last_idx = -1
        self._plot_tooltip_enabled = False
        self._tip_label = QtWidgets.QLabel()
        self._tip_label.setTextFormat(QtCore.Qt.PlainText)
        self._tip_label.setWindowFlags(QtCore.Qt.ToolTip | QtCore.Qt.FramelessWindowHint | QtCore.Qt.WindowStaysOnTopHint)
        self._update_tooltip_style()
        self._tip_label.setAttribute(QtCore.Qt.WA_TransparentForMouseEvents)
        self._tip_label.hide()

    def _update_tooltip_style(self):
        tooltip_bg = self.win.backgroundBrush().color().name()
        self._tip_label.setStyleSheet(
            f"QLabel {{ background-color: {tooltip_bg}; color: {self.font_color.name()}; "
            "border: 1px solid #aaaaaa; padding: 4px 8px; }"
        )

    def _hide_tooltip(self):
        self._tip_label.hide()
        self._tooltip_vline.hide()
        self._tooltip_last_idx = -1

    def _position_tooltip(self):
        """Keep the entire tooltip inside the plot window and usable screen."""
        cursor = QtGui.QCursor.pos()
        window = self.win.window()
        bounds = QtCore.QRect(window.mapToGlobal(QtCore.QPoint()), window.size())
        screen = QtGui.QGuiApplication.screenAt(cursor)
        if screen is not None:
            bounds = bounds.intersected(screen.availableGeometry())
        if bounds.isEmpty():
            self._tip_label.hide()
            return

        label = self._tip_label
        size = label.sizeHint().boundedTo(bounds.size())
        if label.size() != size:
            label.resize(size)

        def place(pos, start, end, extent):
            offset = 16
            preferred = pos + offset
            if preferred + extent > end:
                preferred = pos - offset - extent
            return max(start, min(preferred, end - extent))

        label.move(place(cursor.x(), bounds.x(), bounds.x() + bounds.width(), label.width()),
                   place(cursor.y(), bounds.y(), bounds.y() + bounds.height(), label.height()))
        label.show()

    def _on_strip_mouse_move(self, args, *, status_only=False):
        scene_pos = args[0]

        if self.tiles and not status_only and not self.win.isVisible():
            return
        if not self._display_ready or self.x_data is None or self._fill_idx == 0:
            self._hide_tooltip()
            return

        in_conv = (status_only or self.tiles is None) and self.ax_conv.vb.sceneBoundingRect().contains(scene_pos)
        in_iter = (status_only or self.tiles is None) and self.ax_iter.vb.sceneBoundingRect().contains(scene_pos)
        in_plot = not status_only and self.ax1.vb.sceneBoundingRect().contains(scene_pos)
        in_y2 = not status_only and self.y2_items is not None and hasattr(self, "ax2") and self.ax2.sceneBoundingRect().contains(scene_pos)

        if not (in_conv or in_iter or ((in_plot or in_y2) and self._plot_tooltip_enabled)):
            if self.tiles:
                self.tiles.clear_cursor()
            else:
                self._hide_tooltip()
            return

        vb = self.ax_conv.vb if in_conv else (self.ax_iter.vb if in_iter else self.ax1.vb)
        x_val = vb.mapSceneToView(scene_pos).x()

        n = self._fill_idx
        x_slice = self.x_data[:n]
        idx = int(np.searchsorted(x_slice, x_val, side="left"))

        idx = max(0, min(idx, n - 1))
        if idx > 0 and abs(x_slice[idx - 1] - x_val) < abs(x_slice[idx] - x_val):
            idx -= 1

        t = x_slice[idx]
        if self._plot_tooltip_enabled and self.tiles:
            self.tiles.show_cursor(self, t)
        elif self._plot_tooltip_enabled:
            self._tooltip_vline.setPos(t)
            self._tooltip_vline.show()
        else:
            self._tooltip_vline.hide()

        if idx == self._tooltip_last_idx and self._tip_label.isVisible():
            self._position_tooltip()
            return
        self._tooltip_last_idx = idx

        mean_column = None
        if in_conv or in_iter:
            count = self.iter_count_data[idx]
            count_text = f"{count:.0f}" if np.isfinite(count) else "N/A"
            text = f"time | {t:.6g} {self.time_units}\nConv failures: {self.conv_data[idx]:.1%}\nIterations: {count_text}"
        else:
            display_items = self.y1_items + (self.y2_items if self.y2_items is not None else [])
            rows = []
            for j, item in enumerate(display_items):
                axis_data = self.y1_data if j < len(self.y1_items) else self.y2_data
                jj = j if j < len(self.y1_items) else j - len(self.y1_items)
                # Inspect only the hovered step, never the complete history.
                value = axis_data[jj][idx]
                if np.ndim(value):
                    lower, upper = np.percentile(value, (5, 95))
                    values = (np.min(value), lower, np.mean(value), upper, np.max(value))
                    rows.append(tuple(f'{v:#.4g}' for v in values))
                else:
                    rows.append(f'{value:#.4g}')
            name_width = max(len(item.name) for item in display_items)
            if any(isinstance(row, tuple) for row in rows):
                headings = ('min', 'p5', 'mean', 'p95', 'max')
                width = max(len(cell) for row in rows if isinstance(row, tuple)
                            for cell in (*row, *headings))
                mean_column = (width, rows)
                time_header = f"time || {t:.6g} {self.time_units}"
                name_width = max(name_width, len(time_header))
                lines = [f"{time_header:<{name_width + 4}}( "
                         + " | ".join(f"{heading:^{width}}" for heading in headings) + " )"]
                for item, row in zip(display_items, rows):
                    summary = ("( " + " | ".join(f"{cell:>{width}}" for cell in row) + " )"
                               if isinstance(row, tuple) else row)
                    unit_str = f" {item.units}" if item.units else ""
                    lines.append(f"{item.name:<{name_width}} || {summary}{unit_str}")
            else:
                lines = [f"time | {t:.6g} {self.time_units}"]
                value_width = max(len(row) for row in rows)
                for item, row in zip(display_items, rows):
                    unit_str = f" {item.units}" if item.units else ""
                    lines.append(f"{item.name:<{name_width}} | {row:>{value_width}}{unit_str}")
            text = "\n".join(lines)

        tooltip_font = QtGui.QFontDatabase.systemFont(QtGui.QFontDatabase.FixedFont)
        tooltip_font.setPointSizeF(self.plot_font_size)
        self._tip_label.setFont(tooltip_font)
        text_format = QtCore.Qt.PlainText
        if mean_column is not None:
            width, rows = mean_column
            start = name_width + 6 + 2 * (width + 3)
            end = start + width
            formatted = []
            for index, line in enumerate(lines):
                if index == 0 or isinstance(rows[index - 1], tuple):
                    formatted.append(escape(line[:start]) + "<b>"
                                     + escape(line[start:end]) + "</b>" + escape(line[end:]))
                else:
                    formatted.append(escape(line))
            text = '<pre style="margin:0">' + "\n".join(formatted) + '</pre>'
            text_format = QtCore.Qt.RichText
        self._tip_label.setTextFormat(text_format)
        self._tip_label.setText(text)
        self._position_tooltip()

    def _stop_follow(self):
        for p in self._linked_plots:
            p._auto_follow = False
        if OnlinePlotter.follow_button is not None:
            OnlinePlotter.follow_button.setChecked(False)

    def _on_range_changed_manually(self, mask):
        if self.tiles and not mask[0]:
            return
        self._stop_follow()
        for p in self._linked_plots:
            p._render_visible_window()

    def _enable_y_autorange(self):
        """Manual pan/zoom disables autorange per-axis; re-enable Y so Follow tracks
        both axes again, not just X (which __refresh_plot re-enables explicitly)."""
        if self._y1lim is None:
            self.ax1.vb.enableAutoRange(y=True)
        if self.y2_items is not None and self._y2lim is None:
            self.ax2.enableAutoRange(y=True)

    @classmethod
    def set_auto_follow(cls, value):
        for plotter in cls.instances:
            plotter._auto_follow = value
            if value:
                plotter._enable_y_autorange()
                plotter.__refresh_plot()
        if cls.follow_button is not None:
            cls.follow_button.setChecked(value)

    @classmethod
    def set_plot_tooltip(cls, value):
        for plotter in cls.instances:
            plotter._plot_tooltip_enabled = value
            if not value:
                plotter._hide_tooltip()
        if cls.tooltip_button is not None:
            cls.tooltip_button.setChecked(value)

    @classmethod
    def process_ui_events(cls, force=False):
        """Process Qt events with throttling so UI activity cannot starve simulation."""
        if cls.app is None:
            return

        now = time.perf_counter()
        if not force and (now - cls._last_ui_event_process) < cls.UI_EVENT_PROCESS_INTERVAL_SEC:
            return

        try:
            cls.app.processEvents(QtCore.QEventLoop.AllEvents, cls.UI_EVENT_PROCESS_BUDGET_MS)
        except TypeError:
            # Compatibility fallback for bindings without max-time overload.
            cls.app.processEvents()

        cls._last_ui_event_process = now


class _FlowLayout(QtWidgets.QLayout):
    """A wrapping selector for the plotter's standard Qt tab pages."""
    def __init__(self, parent):
        super().__init__(parent)
        self._items = []
        self.setContentsMargins(0, 0, 0, 0)
        self.setSpacing(2)

    def addItem(self, item):
        self._items.append(item)
        self.invalidate()

    def insertWidget(self, index, widget):
        self.addChildWidget(widget)
        self._items.insert(index, QtWidgets.QWidgetItem(widget))
        self.invalidate()

    def count(self):
        return len(self._items)

    def itemAt(self, index):
        return self._items[index] if 0 <= index < self.count() else None

    def takeAt(self, index):
        if 0 <= index < self.count():
            item = self._items.pop(index)
            self.invalidate()
            return item
        return None

    def expandingDirections(self):
        return QtCore.Qt.Orientations(0)

    def hasHeightForWidth(self):
        return True

    def heightForWidth(self, width):
        return self._arrange(QtCore.QRect(0, 0, width, 0), apply=False)

    def setGeometry(self, rect):
        super().setGeometry(rect)
        self._arrange(rect, apply=True)

    def sizeHint(self):
        return self.minimumSize()

    def minimumSize(self):
        # Long labels must not force the entire plotter window to widen.
        height = max((item.sizeHint().height() for item in self._items), default=0)
        return QtCore.QSize(0, height)

    def _arrange(self, rect, apply):
        x, y = rect.x(), rect.y()
        row_height = 0
        for item in self._items:
            size = item.sizeHint()
            width = min(size.width(), max(0, rect.width()))
            if x > rect.x() and x + width > rect.x() + rect.width():
                x = rect.x()
                y += row_height + self.spacing()
                row_height = 0
            if apply:
                item.setGeometry(QtCore.QRect(x, y, width, size.height()))
            x += width + self.spacing()
            row_height = max(row_height, size.height())
        return y + row_height - rect.y()


class _WrappingTabWidget(QtWidgets.QTabWidget):
    """Keep Qt's page API, with a separate selector placed above this widget."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.tabBar().hide()
        self.display = QtWidgets.QStackedWidget(parent)
        self.plots = QtWidgets.QWidget()
        self.display.addWidget(self.plots)
        self.tab_selector = QtWidgets.QWidget(parent)
        self._flow = _FlowLayout(self.tab_selector)
        self._buttons = []
        self._button_group = QtWidgets.QButtonGroup(self)
        self.connections_button = plotter_button('connections', "Show network connections", checkable=True)
        self.connections_button.setEnabled(False)
        self.connections_button.clicked.connect(self.toggle_connections)
        self.display.currentChanged.connect(self._sync_selection)
        self.currentChanged.connect(self.select_plot)

    def connections_model(self):
        return getattr(self.currentWidget() or self.plots, 'network_model', None)

    def select_plot(self, *_):
        self.display.setCurrentWidget(self.plots)
        self.connections_button.setChecked(False)
        self.connections_button.setEnabled(self.connections_model() is not None)
        self._sync_selection()

    def toggle_connections(self, checked):
        if checked:
            model = self.connections_model()
            if model is not None:
                model._show_network_graph()
        else:
            self.display.setCurrentWidget(self.plots)

    def show_connections(self, page):
        if self.display.indexOf(page) < 0:
            self.display.addWidget(page)
        self.display.setCurrentWidget(page)
        self.connections_button.setChecked(True)

    @property
    def current_tiles(self):
        return getattr(self.currentWidget(), 'plot_tiles', None)

    def tabInserted(self, index):
        super().tabInserted(index)
        button = QtWidgets.QPushButton(self.tabText(index), self.tab_selector)
        button.setCheckable(True)
        self._button_group.addButton(button)
        button.setAutoDefault(False)
        button.setToolTip(self.tabText(index))
        button.setAccessibleName(self.tabText(index))
        button.setMinimumWidth(1)
        button.setSizePolicy(QtWidgets.QSizePolicy.Preferred, QtWidgets.QSizePolicy.Fixed)
        button.installEventFilter(self)
        # Resolve the index at click time, since earlier tabs can be removed.
        button.clicked.connect(lambda: self._select_button(button))
        self._buttons.insert(index, button)
        self._flow.insertWidget(index, button)
        button.show()
        self.tab_selector.updateGeometry()
        self._sync_selection()

        if self.current_tiles is not None:
            self.tab_selector.show()

    def tabRemoved(self, index):
        super().tabRemoved(index)
        button = self._buttons.pop(index)
        self._button_group.removeButton(button)
        self._flow.takeAt(index)
        button.hide()
        button.deleteLater()
        self.tab_selector.updateGeometry()
        self._sync_selection()

    def setTabText(self, index, text):
        super().setTabText(index, text)
        if 0 <= index < len(self._buttons):
            button = self._buttons[index]
            button.setText(text)
            button.setToolTip(text)
            button.setAccessibleName(text)
            self._flow.invalidate()
            self.tab_selector.updateGeometry()

    def _select_button(self, button):
        self.setCurrentIndex(self._buttons.index(button))
        if self.connections_button.isChecked():
            self.select_plot()

    def _sync_selection(self, *_):
        # Qt emits currentChanged before tabInserted/tabRemoved on some paths.
        plotting = self.display.currentWidget() is self.plots
        self._button_group.setExclusive(False)
        for index, button in enumerate(self._buttons):
            button.setChecked(plotting and index == self.currentIndex())
        self._button_group.setExclusive(True)

    def next_enabled(self, index, step):
        for offset in range(1, self.count() + 1):
            candidate = (index + offset * step) % self.count()
            if self._buttons[candidate].isEnabled():
                return candidate
        return index

    def eventFilter(self, obj, event):
        if (event.type() == QtCore.QEvent.KeyPress and obj in self._buttons
                and not event.modifiers() & (QtCore.Qt.ControlModifier
                                             | QtCore.Qt.AltModifier
                                             | QtCore.Qt.MetaModifier)):
            index = self._buttons.index(obj)
            key = event.key()
            if key in (QtCore.Qt.Key_Left, QtCore.Qt.Key_Right,
                       QtCore.Qt.Key_Home, QtCore.Qt.Key_End):
                if key == QtCore.Qt.Key_Home:
                    index = self.next_enabled(-1, 1)
                elif key == QtCore.Qt.Key_End:
                    index = self.next_enabled(0, -1)
                else:
                    index = self.next_enabled(index, 1 if key == QtCore.Qt.Key_Right else -1)
                self.setCurrentIndex(index)
                self._buttons[index].setFocus()
                return True
        return super().eventFilter(obj, event)
