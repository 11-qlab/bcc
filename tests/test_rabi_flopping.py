import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import stage1b_rabi as rabi  # noqa: E402


@pytest.fixture(scope="module")
def pi_pulse():
    return rabi.run(area=1.0)


@pytest.fixture(scope="module")
def half_pulse():
    return rabi.run(area=0.5)


def test_norm_is_conserved(pi_pulse):
    assert pi_pulse["norm_error"] < 1e-6


def test_trap_is_anharmonic(pi_pulse):
    # E12 - E01 must be a large fraction of an eV, or this is just Stage 1 again
    assert pi_pulse["E12_minus_E01_ev"] > 0.5


def test_pi_pulse_inverts_the_two_level_system(pi_pulse):
    assert pi_pulse["P1"] > 0.95


def test_pi_pulse_does_not_leak_into_higher_states(pi_pulse):
    # the harmonic trap spread population over a Poisson distribution instead
    assert pi_pulse["P2"] < 0.01
    assert pi_pulse["P_above_2"] < 0.01


def test_half_pulse_gives_half_the_population(half_pulse):
    # P1 = sin^2(area) is the signature of coherent flopping
    assert half_pulse["P1"] == pytest.approx(0.5, abs=0.1)
