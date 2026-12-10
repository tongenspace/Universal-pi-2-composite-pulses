"""Regression checks for the five-level DRAG vs. IQM Garnet hardware comparison."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import reproduce as mvh


@pytest.fixture(scope="module")
def inputs():
    return mvh.load_inputs(mvh.REPO)


@pytest.fixture(scope="module")
def comparison(inputs):
    cfg, catalog, data = inputs
    metrics, metrics_negated, _ = mvh.compare(cfg, catalog, data, include_dense=False)
    return metrics, metrics_negated


def test_native_pulse_slope(inputs):
    cfg, _, data = inputs
    params = mvh.parameters_from_config(cfg, "five_level")
    det = np.sort(data[data.panel == "C"].detuning_MHz.unique())
    _, model, _ = mvh.drag_populations(mvh.primitive(np.ones_like(det), det, params), [0.0])
    assert abs(mvh.native_slope(det, model) + 0.00562) < 5e-5
    for family in "sad":
        y = data[(data.panel == "C") & (data.family == family) & (data.circuit == "standard_pi_2")]
        slope = mvh.native_slope(det, y.sort_values("detuning_MHz").p1_mean.to_numpy())
        assert -0.0060 < slope < -0.0050


def test_all_72_curves_agree_with_model(comparison):
    metrics, _ = comparison
    assert len(metrics) == 72
    assert metrics.rms.max() < 0.016
    assert metrics.rms.median() < 0.010


def test_leakage_is_negligible(comparison):
    metrics, _ = comparison
    assert metrics.max_model_leakage.max() < 2e-4


def test_phases_act_as_tabulated(comparison):
    """Negating the phases breaks agreement for unrestricted families."""
    metrics, negated = comparison
    assert negated[negated.family != "s"].rms.max() > 0.1
    assert metrics[metrics.family != "s"].rms.max() < 0.016
