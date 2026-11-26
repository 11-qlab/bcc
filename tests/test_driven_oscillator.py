import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import stage1_tdse_demo as demo  # noqa: E402


@pytest.fixture(scope="module")
def result():
    return demo.run(periods=8.0, field_vm=2.2e9)


def test_norm_is_conserved(result):
    assert result["norm_error"] < 1e-6


def test_basis_is_complete(result):
    assert result["population_sum"] == pytest.approx(1.0, abs=1e-6)


def test_displacement_matches_forced_oscillator_solution(result):
    assert result["dipole_amplitude_rel_error"] < 1e-3


def test_mean_photon_number_matches_coherent_state_prediction(result):
    assert result["mean_photon_number"] == pytest.approx(
        result["mean_photon_number_analytic"], rel=1e-2
    )


def test_drive_is_weak_enough_to_stay_semi_classical(result):
    # a PHz field of a few GV/m moves population without ionising anything
    assert 0.0 < result["mean_photon_number"] < 5.0
