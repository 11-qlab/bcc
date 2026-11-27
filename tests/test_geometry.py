import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from bcc import qe  # noqa: E402
import check_geometry  # noqa: E402

BOHR = 0.529177


def test_fcc_cell_reproduces_the_silicon_bond():
    cell = qe.cell_vectors(2, 10.26)
    positions = np.array([[0, 0, 0], [0.25, 0.25, 0.25]]) @ cell
    d, _ = qe.min_interatomic_distance(positions, cell)
    assert d * BOHR == pytest.approx(2.35, abs=0.01)


def test_hexagonal_cell_reproduces_the_mos2_bond():
    cell = qe.cell_vectors(4, 5.972, 6.33)
    positions = np.array([[1 / 3, 2 / 3, 0.5], [2 / 3, 1 / 3, 0.4205],
                          [2 / 3, 1 / 3, 0.5795]]) @ cell
    d, _ = qe.min_interatomic_distance(positions, cell)
    assert d * BOHR == pytest.approx(2.42, abs=0.02)


def test_stacked_sulfur_column_is_caught():
    """The shipped MoS2 input had both S in the Mo column: 1.58 A, not 2.42."""
    cell = qe.cell_vectors(4, 5.972, 6.33)
    positions = np.array([[1 / 3, 2 / 3, 0.5], [1 / 3, 2 / 3, 0.4210],
                          [1 / 3, 2 / 3, 0.5790]]) @ cell
    d, _ = qe.min_interatomic_distance(positions, cell)
    assert d * BOHR < 1.8


def test_generated_inputs_pass_the_check(tmp_path, monkeypatch):
    import qe_inputs

    qe_inputs.OUT = tmp_path
    monkeypatch.setattr(sys, "argv", ["qe_inputs.py"])
    qe_inputs.main()
    for name in ("si_scf.in", "mos2_scf.in"):
        ibrav, a, c_over_a, units, frac = check_geometry.parse((tmp_path / name).read_text())
        cell = qe.cell_vectors(ibrav, a, c_over_a)
        cart = frac @ cell if units == "crystal" else frac * a
        d, _ = qe.min_interatomic_distance(cart, cell)
        assert d * BOHR > 1.8, name


def test_unknown_bravais_type_raises():
    with pytest.raises(ValueError):
        qe.cell_vectors(7, 5.0)
