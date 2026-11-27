import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import stage5_benchmark as bench  # noqa: E402
from bcc.materials import by_name  # noqa: E402


@pytest.fixture(scope="module")
def mos2():
    return bench.cost(by_name("MoS2 monolayer"))


def test_rejected_materials_are_not_costed():
    assert bench.cost(by_name("Silicon")) is None
    assert bench.cost(by_name("Graphene")) is None


def test_gate_count_follows_the_circuit():
    assert bench.GATES == bench.BITS * bench.NAND_PER_FULL_ADDER == 36


def test_energy_scales_with_the_switch_cost(mos2):
    per_switch = mos2["energy_J"] / bench.GATES
    assert per_switch == pytest.approx(0.29e-18, rel=0.05)


def test_wallplug_is_worse_than_cmos(mos2):
    """The headline result: the laser erases the quantum advantage."""
    assert mos2["energy_ratio"] > 100          # quantum cost wins
    assert mos2["energy_ratio_wallplug"] < 1   # total cost loses


def test_speedup_is_large(mos2):
    assert mos2["speedup"] > 500


def test_latency_is_the_critical_path(mos2):
    per_switch = mos2["latency_s"] / bench.CRITICAL_PATH
    assert per_switch == pytest.approx(2.30e-15, rel=0.05)
