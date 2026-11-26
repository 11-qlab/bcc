import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from bcc import photon, tdse  # noqa: E402


def test_petahertz_photon_is_about_4_ev():
    assert photon.photon_energy_ev(photon.PHZ) == pytest.approx(4.1357, rel=1e-3)


def test_frequency_ladder_is_three_decades_per_step():
    rows = photon.frontier_table()
    for a, b in zip(rows, rows[1:]):
        assert b["frequency_hz"] / a["frequency_hz"] == pytest.approx(1e3)


def test_energy_frequency_round_trip():
    for f in (photon.THZ, photon.PHZ, photon.EHZ):
        assert photon.frequency_from_energy_ev(photon.photon_energy_ev(f)) == pytest.approx(f)


def test_optical_period_at_1phz_is_1fs():
    assert photon.period_fs(photon.PHZ) == pytest.approx(1.0)


def test_visible_photon_does_not_ionise_silicon_but_euv_does():
    assert not photon.ionising(200 * photon.THZ)   # 0.83 eV, below the 1.1 eV gap
    assert photon.ionising(500 * photon.THZ)       # 2.07 eV, above it
    assert photon.ionising(10 * photon.PHZ)


def test_split_step_conserves_norm_without_field():
    grid = tdse.SplitStepTDSE(-20, 20, 512, tdse.harmonic(0.15))
    psi = tdse.ho_ground(0.15, grid.x)
    psi, _ = grid.propagate(psi, None, 0.01, 500)
    assert grid.norm(psi) == pytest.approx(1.0, abs=1e-6)
