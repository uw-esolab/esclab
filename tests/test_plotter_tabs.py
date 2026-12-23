import pytest
from pyqtgraph.Qt import QtCore, QtGui, QtWidgets

from esclab.plotting import OnlinePlotter
from esclab.plotting.online_plotter import _WrappingTabWidget


@pytest.fixture
def tabs():
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    window = QtWidgets.QWidget()
    layout = QtWidgets.QVBoxLayout(window)
    tabs = _WrappingTabWidget()
    layout.addWidget(tabs.tab_selector)
    layout.addWidget(tabs)
    for index in range(12):
        tabs.addTab(QtWidgets.QWidget(), f"Plot {index + 1}: temperature")
    # Derive widths from the active font so this also works on high-DPI screens.
    button_width = max(button.sizeHint().width() for button in tabs._buttons)
    window.resize(4 * (button_width + 2) + 30, 900)
    window.show()
    app.processEvents()
    yield app, window, tabs
    window.close()
    window.deleteLater()
    app.processEvents()


def test_tabs_wrap_and_reflow_with_window_width(tabs):
    app, window, tabs = tabs

    def rows():
        return len({button.y() for button in tabs._buttons})

    assert rows() >= 2
    assert tabs.tabBar().isHidden()
    narrow_rows = rows()
    narrow_height = tabs.tab_selector.height()
    button_width = max(button.sizeHint().width() for button in tabs._buttons)
    window.resize(8 * (button_width + 2) + 30, 900)
    app.processEvents()
    assert rows() < narrow_rows
    assert tabs.tab_selector.height() < narrow_height
    window.resize(2 * (button_width + 2) + 30, 900)
    app.processEvents()
    assert rows() > narrow_rows
    for button in tabs._buttons:
        assert tabs.tab_selector.rect().contains(button.geometry())
        assert button.isVisible()
    for index, button in enumerate(tabs._buttons):
        for other in tabs._buttons[index + 1:]:
            assert not button.geometry().intersects(other.geometry())


def test_click_selection_and_removal_preserve_page_identity(tabs):
    app, _, tabs = tabs
    selected_page = tabs.widget(8)
    tabs._buttons[8].click()
    assert tabs.currentWidget() is selected_page
    tabs._buttons[8].click()
    assert tabs._buttons[8].isChecked()
    tabs.removeTab(2)
    app.processEvents()
    assert tabs.currentWidget() is selected_page
    assert [i for i, button in enumerate(tabs._buttons) if button.isChecked()] == [7]
    inserted = QtWidgets.QWidget()
    tabs.insertTab(3, inserted, "New plot")
    tabs._buttons[3].click()
    assert tabs.currentWidget() is inserted
    tabs.removeTab(3)
    app.processEvents()
    assert sum(button.isChecked() for button in tabs._buttons) == 1
    tabs._buttons[-1].click()
    assert tabs.currentWidget() is tabs.widget(tabs.count() - 1)
    while tabs.count():
        tabs.removeTab(0)
    tabs.addTab(QtWidgets.QWidget(), "Fresh plot")
    app.processEvents()
    assert tabs._buttons[0].isChecked()


def test_long_label_fits_window_and_reflows_after_rename(tabs):
    app, window, tabs = tabs
    title = "A very long plot title " * 30
    tabs.setTabText(0, title)
    window.resize(400, 700)
    app.processEvents()
    assert window.width() == 400
    button = tabs._buttons[0]
    assert tabs.tab_selector.rect().contains(button.geometry())
    assert button.toolTip() == title
    assert tabs.tabText(0) == title


def test_keyboard_and_programmatic_navigation_update_selection(tabs, monkeypatch):
    app, _, tabs = tabs
    monkeypatch.setattr(OnlinePlotter, 'tab_widget', tabs)
    tabs.setCurrentIndex(tabs.count() - 1)
    OnlinePlotter.cycle_tabs(forward=True)
    assert tabs.currentIndex() == 0
    assert tabs._buttons[0].isChecked()
    OnlinePlotter.cycle_tabs(forward=False)
    assert tabs._buttons[-1].isChecked()
    for key, expected in [(QtCore.Qt.Key_Home, 0),
                          (QtCore.Qt.Key_Right, 1),
                          (QtCore.Qt.Key_Left, 0),
                          (QtCore.Qt.Key_End, tabs.count() - 1)]:
        event = QtGui.QKeyEvent(QtCore.QEvent.KeyPress, key, QtCore.Qt.NoModifier)
        app.sendEvent(tabs._buttons[tabs.currentIndex()], event)
        assert tabs.currentIndex() == expected
        assert tabs._buttons[expected].isChecked()
