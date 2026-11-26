import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import stage1b_rabi as rabi  # noqa: E402
import stage1c_dephasing as deph  # noqa: E402


@pytest.fixture(scope="module")
def closed():
    return deph.run(t2_fs=float("inf"))


@pytest.fixture(scope="module")
def wavefunction():
    return rabi.run(area=1.0)


@pytest.fixture(scope="module")
def lossy():
    return deph.run(t2_fs=2.0)


def test_truncated_master_equation_matches_the_full_wavefunction(closed, wavefunction):
    # the whole Stage 1c result is worthless if this fails
    assert closed["P1"] == pytest.approx(wavefunction["P1"], abs=1e-3)


def test_trace_is_conserved(closed, lossy):
    assert closed["trace"] == pytest.approx(1.0, abs=1e-6)
    assert lossy["trace"] == pytest.approx(1.0, abs=1e-6)


def test_dephasing_reduces_inversion(closed, lossy):
    assert lossy["P1"] < closed["P1"]
    assert 0.3 < lossy["P1"] < 0.7


def test_dephasing_opens_a_leakage_channel(closed, lossy):
    # killing the 1-2 coherence lets the detuned transition run
    assert lossy["P2"] > 10 * closed["P2"]


def test_threshold_is_in_the_femtosecond_range():
    rows = [deph.run(t2) for t2 in (float("inf"), 5.0, 2.0, 1.0)]
    t2 = deph.threshold(rows)
    assert 1.0 <= t2 <= 2.5
