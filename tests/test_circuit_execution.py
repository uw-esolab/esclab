"""Run the shipped circuits through the ordinary first-step planner, headless."""
from pathlib import Path
import runpy

import numpy as np
import pytest


# Midpoint and final inductor currents from the pre-integration examples
# with equation assembly fixed to component registration order.
@pytest.mark.parametrize("example, steps, current", [
    ("sample_circuit", 300, [0.00445754207, 0.00010663540]),
    ("sample_circuit_secsub", 300, [0.00222856605, 0.00005311223]),
    ("sample_circuit_tee", 500, [-0.06295530888, -0.04809687314]),
    ("sample_circuit_hilopass", 1251, [1.56006590285, 1.26966689547]),
])
def test_circuit_execution(example, steps, current, monkeypatch, capsys):
    from esclab.simulate import Model

    path = Path(__file__).resolve().parents[1] / "src" / "esclab" / "models" / (example + ".py")
    for method in ("add_plotter", "add_network_graph", "add_plotter_simstats", "wait_for_plots"):
        monkeypatch.setattr(Model, method, lambda *args, **kwargs: None)

    model = runpy.run_path(str(path))["model"]
    assert "not converged" not in capsys.readouterr().out
    history = model.historian
    assert len(history["time"]) == steps
    for key, values in history.items():
        assert np.isfinite(values).all(), key
    samples = np.asarray(history["Inductor.i_out"])[[steps // 2, -1]]
    np.testing.assert_allclose(samples, current, rtol=1e-6, atol=1e-8)
