import numpy as np
import pytest
from pyqtgraph.Qt import QtCore, QtGui, QtWidgets

from esclab.plotting import OnlinePlotter


@pytest.fixture
def plotter():
    plotter = OnlinePlotter([1.], [2.], None, None, 'Primary', 'Secondary',
                            100, 1, show_live=True)
    OnlinePlotter.tab_widget.setCurrentWidget(plotter.win)
    OnlinePlotter.main_window.show()
    plotter.app.processEvents()
    plotter.ax1.vb.setRange(xRange=(0, 100), yRange=(0, 100), padding=0)
    plotter.ax2.setYRange(0, 200, padding=0)
    plotter.app.processEvents()
    try:
        yield plotter
    finally:
        OnlinePlotter.tab_widget.removeTab(OnlinePlotter.tab_widget.indexOf(plotter.win))
        OnlinePlotter.instances.remove(plotter)
        plotter._tip_label.close()
        plotter.win.close()


def ranges(plotter):
    return np.array([plotter.ax1.vb.viewRange()[0],
                     plotter.ax1.vb.viewRange()[1],
                     plotter.ax2.viewRange()[1]])


@pytest.mark.parametrize('native', [False, True], ids=['wheel', 'native-pinch'])
@pytest.mark.parametrize('target,mods,changed', [
    ('bottom', QtCore.Qt.NoModifier, [True, False, False]),
    ('left', QtCore.Qt.NoModifier, [False, True, False]),
    ('right', QtCore.Qt.NoModifier, [False, False, True]),
    ('left', QtCore.Qt.ControlModifier, [False, True, False]),
    ('right', QtCore.Qt.ControlModifier, [False, False, True]),
    ('bottom', QtCore.Qt.ShiftModifier, [True, False, False]),
    ('body', QtCore.Qt.NoModifier, [True, True, False]),
    ('body', QtCore.Qt.ControlModifier, [True, False, False]),
    ('body', QtCore.Qt.ShiftModifier, [False, True, False]),
])
@pytest.mark.parametrize('direction', [-1, 1], ids=['out', 'in'])
def test_zoom_respects_hovered_axis(plotter, native, target, mods, changed, direction):
    item = plotter.ax2 if target == 'body' else plotter.ax1.getAxis(target)
    scene_pos = item.mapToScene(item.rect().center())
    pos = plotter.win.mapFromScene(scene_pos)
    global_pos = plotter.win.viewport().mapToGlobal(pos)
    before = ranges(plotter)
    if native:
        class NativeGesture(QtGui.QNativeGestureEvent):
            def modifiers(self):
                return mods

        event = NativeGesture(
            QtCore.Qt.ZoomNativeGesture, QtCore.QPointF(pos),
            QtCore.QPointF(pos), QtCore.QPointF(global_pos), direction * .2, 0, 0)
    else:
        event = QtGui.QWheelEvent(
            QtCore.QPointF(pos), QtCore.QPointF(global_pos),
            QtCore.QPoint(), QtCore.QPoint(0, direction * 120), QtCore.Qt.NoButton,
            mods, QtCore.Qt.NoScrollPhase, False)
    QtWidgets.QApplication.sendEvent(plotter.win.viewport(), event)
    after = ranges(plotter)
    for i, should_change in enumerate(changed):
        if should_change:
            assert direction * (np.ptp(before[i]) - np.ptp(after[i])) > 0
        else:
            np.testing.assert_allclose(after[i], before[i])
