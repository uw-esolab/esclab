"""A complete heating exercise keeps a copied trial and one accepted timeline."""

import numpy as np
import pytest

from esclab.models.sample_rewind import run_example
from esclab.plotting import OnlinePlotter


@pytest.mark.parametrize('display', ['none', 'deferred', 'live'])
def test_heating_example_rewinds_and_retains_only_the_accepted_run(display):
    model, trial = run_example(show_plots=display != 'none', show_live=display == 'live')
    try:
        name = model.body.result.name
        expected = np.r_[np.full(6, 20.0), 20 + 20 * (1 - 0.95 ** np.arange(1, 13))]
        np.testing.assert_allclose(model.historian[name], expected)
        np.testing.assert_allclose(model.historian['time'], np.arange(0, 180, 10))
        np.testing.assert_allclose(trial[name][:6], expected[:6])
        np.testing.assert_allclose(trial[name][6:], 20 + 4 * (expected[6:] - 20))
        assert trial[name] is not model.historian[name]
        assert model.body.temperature.v == pytest.approx(expected[-1])
        assert model.body.heater.v == 1000
        assert model.time == 180
        assert model._finalization_state == 'completed'
        if model._plotters:
            plotter = model._plotters[0]
            if display == 'deferred':
                assert not hasattr(plotter, 'win')
                plotter._finalize()
            np.testing.assert_allclose(plotter.y1_lines[0].xData, np.arange(0, 180, 10) / 60)
            np.testing.assert_allclose(plotter.y1_lines[0].yData, expected)
            np.testing.assert_allclose(plotter.y2_lines[0].yData, np.r_[np.zeros(6), np.full(12, 1000)])
    finally:
        for plotter in model._plotters:
            if hasattr(plotter, 'win'):
                OnlinePlotter.tab_widget.removeTab(OnlinePlotter.tab_widget.indexOf(plotter.win))
                OnlinePlotter.instances.remove(plotter)
                plotter._tip_label.close()
                plotter.win.close()
