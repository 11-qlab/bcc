import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from bcc import bands  # noqa: E402
from bcc.constants import E_CHARGE, H_PLANCK, HBAR  # noqa: E402
from bcc.materials import MATERIALS, by_name  # noqa: E402


def test_gaas_dipole_matches_hand_calculation():
    # r_cv = hbar * sqrt(m0 Ep/2) / (m0 Eg)
    d = bands.interband_dipole_m(1.42, 28.8)
    assert d * 1e9 == pytest.approx(0.738, abs=0.005)


def test_dipole_falls_as_the_gap_grows():
    small = bands.interband_dipole_m(1.0, 22.0)
    large = bands.interband_dipole_m(3.0, 22.0)
    assert large < small


def test_pi_pulse_in_one_cycle_takes_one_optical_period():
    d = bands.interband_dipole_m(1.42, 28.8)
    field = bands.field_for_pi_pulse_vm(1.42, d, cycles=1.0)
    t_pi = bands.pi_pulse_time_s(field, d)
    period = H_PLANCK / (1.42 * E_CHARGE)
    assert t_pi == pytest.approx(period, rel=1e-9)


def test_rabi_frequency_scales_linearly_with_field():
    d = bands.interband_dipole_m(1.5, 22.0)
    w1 = bands.rabi_frequency_rad_s(1e9, d)
    w2 = bands.rabi_frequency_rad_s(2e9, d)
    assert w2 == pytest.approx(2 * w1)


def test_switch_energy_is_the_photon_energy():
    assert bands.switch_energy_j(1.42) == pytest.approx(1.42 * E_CHARGE)


def test_gaas_beats_cmos_on_quantum_cost_but_not_on_wallplug():
    row = bands.screen(by_name("GaAs"))
    assert row["vs_cmos"] > 100          # one photon vs 0.111 fJ
    assert row["vs_cmos_wallplug"] < 1   # 0.1% laser efficiency erases the win


def test_indirect_and_gapless_materials_are_rejected():
    assert bands.screen(by_name("Silicon"))["verdict"] == "rejected"
    assert bands.screen(by_name("Graphene"))["verdict"] == "rejected"


def test_every_material_declares_a_source():
    for m in MATERIALS:
        assert m.gap_source, m.name
        assert m.ep_source, m.name


def test_coherence_requirement_scales_with_pulse_length():
    fast = bands.screen(by_name("GaN"), cycles=1.0)
    slow = bands.screen(by_name("GaN"), cycles=4.0)
    assert slow["t2_required_fs"] == pytest.approx(4 * fast["t2_required_fs"], rel=1e-6)
