import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from bcc import bloch  # noqa: E402
from bcc.constants import E_CHARGE, HBAR  # noqa: E402

BAND = bloch.Band(gap_ev=1.8, m_e=0.1, m_h=0.4)
K = np.array([1e7])
DIPOLE = 0.3e-9
FIELD = 1e8


def edge_freq():
    return float(bloch.transition_energy_ev(BAND, K)[0] * E_CHARGE / HBAR)


def run(area, gamma=0.0, field=FIELD):
    omega = bloch.rabi_frequency(field, DIPOLE)
    duration = area * np.pi / omega
    return bloch.propagate(BAND, K, edge_freq(), lambda t: field, duration,
                           duration / 2000, gamma, DIPOLE)


@pytest.mark.parametrize("area,expected", [(0.5, 0.5), (1.0, 1.0)])
def test_weak_field_matches_the_rabi_formula(area, expected):
    result = run(area)
    assert result["f_electron"][0] == pytest.approx(expected, abs=0.02)


def test_detuning_reduces_transfer():
    omega = bloch.rabi_frequency(FIELD, DIPOLE)
    duration = np.pi / omega
    on = bloch.propagate(BAND, K, edge_freq(), lambda t: FIELD, duration,
                         duration / 2000, 0.0, DIPOLE)
    off = bloch.propagate(BAND, K, edge_freq() * 1.3, lambda t: FIELD, duration,
                          duration / 2000, 0.0, DIPOLE)
    assert off["f_electron"][0] < 0.5 * on["f_electron"][0]


def test_dephasing_makes_the_band_saturate():
    """Long drive: with dephasing the filling settles at 0.5, not 0 or 1."""
    omega = bloch.rabi_frequency(2e8, DIPOLE)
    duration = 40 * np.pi / omega
    result = bloch.propagate(BAND, K, edge_freq(), lambda t: 2e8, duration,
                             duration / 3000, 1e13, DIPOLE)
    assert 0.45 < result["f_electron"][0] < 0.55


def test_without_dephasing_the_oscillation_does_not_settle():
    omega = bloch.rabi_frequency(2e8, DIPOLE)
    values = []
    for cycles in (10, 20):
        duration = cycles * np.pi / omega
        r = bloch.propagate(BAND, K, edge_freq(), lambda t: 2e8, duration,
                            duration / 3000, 0.0, DIPOLE)
        values.append(r["f_electron"][0])
    assert not all(0.45 < v < 0.55 for v in values)


def test_carrier_density_stays_bounded():
    for area in (0.5, 1.0, 2.0, 3.0):
        assert 0.0 <= run(area, gamma=1e13)["f_electron"][0] <= 1.0


def test_transition_energy_rises_with_k():
    k = np.array([1e7, 1e9])
    energies = bloch.transition_energy_ev(BAND, k)
    assert energies[1] > energies[0]
    assert energies[0] == pytest.approx(BAND.gap_ev, abs=1e-3)
