import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "src"))

import check_ep  # noqa: E402
from bcc import bands  # noqa: E402


def test_gaas_control_recovers_a_plausible_kane_energy():
    # known E_p for GaAs is 25-29 eV; the inversion should land in the ballpark
    ep = check_ep.kane_ep_from_mass(1.42, 0.067, 0.34)
    assert 15.0 < ep < 30.0


def test_lighter_mass_implies_larger_kane_energy():
    heavy = check_ep.kane_ep_from_mass(1.8, 0.6, 0.15)
    light = check_ep.kane_ep_from_mass(1.8, 0.2, 0.15)
    assert light > heavy


def test_mass_above_the_free_electron_mass_is_rejected():
    with pytest.raises(ValueError):
        check_ep.kane_ep_from_mass(1.8, 1.2)


def test_zero_mass_is_rejected():
    with pytest.raises(ValueError):
        check_ep.kane_ep_from_mass(1.8, 0.0)


def test_mos2_assumption_is_flagged_as_inconsistent():
    implied = check_ep.kane_ep_from_mass(1.794, 0.571, 0.15)
    assert 22.0 / implied > 5.0


def test_implied_ep_increases_the_required_field():
    gap, mass = 1.794, 0.571
    implied = check_ep.kane_ep_from_mass(gap, mass, 0.15)
    f_assumed = bands.field_for_pi_pulse_vm(gap, bands.interband_dipole_m(gap, 22.0), 1.0)
    f_implied = bands.field_for_pi_pulse_vm(gap, bands.interband_dipole_m(gap, implied), 1.0)
    assert f_implied > f_assumed
