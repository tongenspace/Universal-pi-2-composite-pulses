"""Check consistency of the Section V hardware summary statistics."""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import paper_numbers


@pytest.fixture(scope="module")
def numbers():
    return paper_numbers.compute_summary()


def test_nominal_spread_and_calibration(numbers):
    assert round(numbers["binomial_se_single_qubit"], 3) == 0.016
    assert round(numbers["binomial_se_mean_20_qubits"], 4) == 0.0035
    assert [round(x, 2) for x in numbers["per_qubit_nominal_native"]] == [0.44, 0.54]
    assert [round(x, 2) for x in numbers["per_qubit_nominal_composite"]] == [0.32, 0.63]
    assert [round(x, 2) for x in numbers["per_qubit_nominal_composite_without_QB7_QB12"]] == [0.42, 0.56]
    assert numbers["QB7_QB12_in_top3_both_days"]
    assert numbers["QB7_in_top2_both_days"]


def test_amplitude_sweep_bounds(numbers):
    assert round(numbers["native_max_dev_eta_le_0p1"], 2) == 0.08
    assert round(numbers["native_max_dev_eta_le_0p2"], 2) == 0.16
    assert numbers["composites_within_0p02_count"] == 14
    assert numbers["composites_total"] == 15
    assert max(numbers["N_ge_8_max_dev_full_sweep"].values()) < 0.035
    assert set(numbers["largest_dev_full_sweep"]) == {"UVH4a", "UVH4d", "UVH5a", "UVH5d", "UVH7s"}
    assert max(numbers["largest_dev_full_sweep"].values()) < 0.05
    assert all(0.025 < v < 0.05 for v in numbers["model_max_dev_for_largest"].values())


def test_model_agreement_and_coherence(numbers):
    assert all(-0.0058 < v < -0.0053 for v in numbers["native_slope_per_MHz_measured"].values())
    assert [round(x, 3) for x in numbers["rms_range"]] == [0.003, 0.015]
    assert numbers["sequence_duration_ns"] == [64.0, 208.0]
    assert numbers["coherence_over_longest_sequence_min"] > 10
    assert max(abs(x) for x in numbers["plateau_offset_range"]) < 0.02
    assert round(numbers["UVH13s_offset"], 3) == 0.010
    assert round(numbers["UVH13s_offset_without_QB7"], 3) == 0.004
