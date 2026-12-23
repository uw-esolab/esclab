import pytest
import numpy as np

from esclab.plotting import OnlinePlotter


@pytest.fixture
def make_plotter():
    created = []

    def make(*, live=True, secondary=True, **options):
        plotter = OnlinePlotter([1.], [2.] if secondary else None, None, None,
                                'Primary', 'Secondary', 100, 1,
                                show_live=live, **options)
        created.append(plotter)
        if not live:
            plotter._finalize()
        return plotter

    yield make
    for plotter in created:
        OnlinePlotter.tab_widget.removeTab(OnlinePlotter.tab_widget.indexOf(plotter.win))
        OnlinePlotter.instances.remove(plotter)
        plotter._tip_label.close()
        plotter.win.close()


@pytest.mark.parametrize('live', [False, True])
@pytest.mark.parametrize('show_grid', [False, True])
@pytest.mark.parametrize('y1', [None, False, True])
@pytest.mark.parametrize('y2', [None, False, True])
def test_script_grid_defaults_and_overrides(make_plotter, live, show_grid, y1, y2):
    plotter = make_plotter(live=live, show_grid=show_grid,
                           show_y1grid=y1, show_y2grid=y2)
    expected = dict(left=show_grid if y1 is None else y1,
                    right=show_grid if y2 is None else y2)
    assert plotter.show_grid is show_grid
    assert plotter.show_y1grid is expected['left']
    assert plotter.show_y2grid is expected['right']
    for name, enabled in expected.items():
        assert bool(plotter.ax1.getAxis(name).grid) is enabled
        button = plotter._axis_grid_buttons[name]
        assert button.toolTip().startswith('Hide' if enabled else 'Show')
    assert bool(plotter.ax1.getAxis('bottom').grid) is show_grid


@pytest.mark.parametrize('secondary', [False, True])
@pytest.mark.parametrize('show_grid', [False, True])
def test_toggle_changes_only_its_own_grid_and_survives_refresh(make_plotter, secondary, show_grid):
    plotter = make_plotter(secondary=secondary, show_grid=show_grid)
    names = ['left', 'right'] if secondary else ['left']
    assert list(plotter._axis_grid_buttons) == names + ['bottom']
    for name in names:
        button = plotter._axis_grid_buttons[name]
        color_button = plotter._axis_color_buttons[name]
        assert button.boundingRect().width() == 18
        assert not button.sceneBoundingRect().intersects(color_button.sceneBoundingRect())
        old_icon = button.pixmap.toImage()
        other = 'right' if name == 'left' else 'left'
        other_before = plotter.ax1.getAxis(other).grid
        button.clicked.emit(button)
        assert bool(plotter.ax1.getAxis(name).grid) is not show_grid
        assert button.pixmap.toImage() != old_icon
        assert plotter.ax1.getAxis(other).grid == other_before
        assert bool(plotter.ax1.getAxis('bottom').grid) is show_grid
        plotter.apply_font_size()
        plotter.log_step(1.)
        assert bool(plotter.ax1.getAxis(name).grid) is not show_grid
        assert plotter._axis_grid_enabled(name) is not show_grid
        button.clicked.emit(button)
        assert bool(plotter.ax1.getAxis(name).grid) is show_grid


@pytest.mark.parametrize('legacy', [dict(grid=False), dict(grid_horizontal=False)])
def test_axis_override_can_enable_grid_with_legacy_grid_disabled(make_plotter, legacy):
    plotter = make_plotter(**legacy, show_y1grid=True)
    assert plotter.ax1.getAxis('left').grid
    assert not plotter.ax1.getAxis('right').grid
    assert bool(plotter.ax1.getAxis('bottom').grid) is legacy.get('grid', True)


@pytest.mark.parametrize('live', [False, True])
@pytest.mark.parametrize('show_grid', [False, True])
@pytest.mark.parametrize('show_xgrid', [None, False, True])
def test_x_grid_defaults_overrides_and_independent_toggle(make_plotter, live, show_grid, show_xgrid):
    plotter = make_plotter(live=live, show_grid=show_grid, show_xgrid=show_xgrid)
    expected = show_grid if show_xgrid is None else show_xgrid
    axis = plotter.ax1.getAxis('bottom')
    assert plotter.show_xgrid is expected
    assert bool(axis.grid) is expected
    button = plotter._axis_grid_buttons['bottom']
    assert button.toolTip() == ('Hide x grid' if expected else 'Show x grid')
    button.clicked.emit(button)
    assert plotter.show_xgrid is not expected
    assert bool(axis.grid) is not expected
    assert bool(plotter.ax1.getAxis('left').grid) is show_grid
    assert bool(plotter.ax1.getAxis('right').grid) is show_grid
    plotter.apply_font_size()
    plotter.log_step(1.)
    assert bool(axis.grid) is not expected
    button.clicked.emit(button)
    assert bool(axis.grid) is expected


def test_x_grid_override_takes_precedence_over_legacy_vertical_setting(make_plotter):
    plotter = make_plotter(grid_vertical=False, show_xgrid=True)
    assert plotter.show_xgrid
    assert plotter.ax1.getAxis('bottom').grid


def test_axis_fit_buttons_change_only_selected_axis(make_plotter):
    plotter = make_plotter()
    assert set(plotter._axis_fit_buttons) == {'bottom', 'left', 'right'}
    plotter._axis_fit_buttons['bottom'].clicked.emit(None)  # Empty history.
    plotter.log_step(0.)
    plotter.log_step(100.)
    plotter.y1_data[0][:2] = [10., 20.]
    plotter.y2_data[0][:2] = [100., 200.]

    def ranges():
        return np.array([plotter.ax1.viewRange()[0], plotter.ax1.viewRange()[1],
                         plotter.ax2.viewRange()[1]])

    for index, name in enumerate(('bottom', 'left', 'right')):
        plotter.ax1.setRange(xRange=(40., 50.), yRange=(70., 80.), padding=0)
        plotter.ax2.setYRange(700., 800., padding=0)
        before = ranges()
        button = plotter._axis_fit_buttons[name]
        assert not button.sceneBoundingRect().intersects(
            plotter._axis_grid_buttons[name].sceneBoundingRect())
        button.clicked.emit(button)
        plotter.app.processEvents()
        after = ranges()
        low, high = ((0., 100.), (10., 20.), (100., 200.))[index]
        assert after[index, 0] < low < high < after[index, 1]
        np.testing.assert_allclose(np.delete(after, index, axis=0),
                                   np.delete(before, index, axis=0))
        assert not plotter._auto_follow


@pytest.mark.parametrize('live', [False, True])
@pytest.mark.parametrize('secondary', [False, True])
def test_axis_controls_leave_no_gap_at_plot_corners(make_plotter, monkeypatch, live, secondary):
    monkeypatch.setattr(OnlinePlotter, 'font_size_pt', 8)
    plotter = make_plotter(live=live, secondary=secondary)
    OnlinePlotter.tab_widget.setCurrentWidget(plotter.win)
    OnlinePlotter.main_window.show()
    plotter.log_step(0.)
    plotter.log_step(100.)

    # Small labels expose the gap when the controls dictate the column width;
    # larger fonts and tick values check alignment after the axis resizes.
    for font_size, y_range in ((8, (0, 1)), (16, (1000, 2000)), (24, (0, 1))):
        monkeypatch.setattr(OnlinePlotter, 'font_size_pt', font_size)
        plotter.apply_font_size()
        plotter.ax1.setYRange(*y_range, padding=0)
        for _ in range(3):
            plotter.app.processEvents()
        bottom = plotter.ax1.getAxis('bottom')
        bottom_rect = bottom.mapRectToScene(bottom.rect())
        left = plotter.ax1.getAxis('left')
        left_rect = left.mapRectToScene(left.rect())
        assert left_rect.right() == pytest.approx(bottom_rect.left())
        assert left_rect.bottom() == pytest.approx(bottom_rect.top())
        if secondary:
            right = plotter.ax1.getAxis('right')
            right_rect = right.mapRectToScene(right.rect())
            assert right_rect.left() == pytest.approx(bottom_rect.right())
