import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import stage3_logic as logic  # noqa: E402


@pytest.fixture(scope="module")
def table():
    return logic.truth_table()


def test_gate_is_conditional_on_the_control(table):
    """Target flips only when the control is set: that is the nonlinearity."""
    for row in table:
        if row["control"] == 1:
            assert row["P_flipped"] > 0.99
        else:
            assert row["P_flipped"] < 0.01


def test_output_state_matches_a_controlled_not(table):
    expected = {(0, 0): 0, (0, 1): 1, (1, 0): 1, (1, 1): 0}
    for row in table:
        key = (row["control"], row["target_in"])
        assert row["target_out"] == expected[key], key


def test_fidelity_is_high_for_every_input(table):
    assert min(r["fidelity"] for r in table) > 0.99


def test_contrast_separates_the_two_control_states(table):
    c = logic.contrast(table)
    assert c["contrast"] > 0.99


def test_population_is_conserved(table):
    for row in table:
        assert row["leakage"] < 1e-10


def test_dephasing_degrades_but_does_not_destroy_the_gate():
    rows = logic.truth_table(t2=200.0)
    assert min(r["fidelity"] for r in rows) > 0.5
