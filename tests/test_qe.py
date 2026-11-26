import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from bcc import qe  # noqa: E402
from bcc.constants import E_CHARGE, HBAR, M_E  # noqa: E402

A_METRES = 5.43e-10          # silicon lattice constant
K_SCALE = qe.k_scale_from_lattice(A_METRES)
TARGET_MASS = 0.50           # m0


def write_bands(path: Path, direct: bool) -> None:
    """Synthetic QE .gnu file with a known gap and a known effective mass."""
    k = np.linspace(0.0, 0.5, 21)
    # E(k) = E0 + hbar^2 k^2 / (2 m*) in eV per (k-unit)^2
    coeff_ev_per_unit2 = HBAR**2 * K_SCALE**2 / (2.0 * TARGET_MASS * M_E) / E_CHARGE
    valence = -coeff_ev_per_unit2 * k**2
    if direct:
        conduction = 1.50 + coeff_ev_per_unit2 * k**2
    else:
        # minimum at the far end of the path -> indirect
        conduction = 1.50 + coeff_ev_per_unit2 * (k - 0.5) ** 2
    lines = []
    for band in (valence, conduction):
        lines += [f"{ki:.6f} {ei:.6f}" for ki, ei in zip(k, band)]
        lines.append("")
    path.write_text("\n".join(lines))


@pytest.fixture()
def direct_file(tmp_path):
    p = tmp_path / "direct.gnu"
    write_bands(p, direct=True)
    return p


@pytest.fixture()
def indirect_file(tmp_path):
    p = tmp_path / "indirect.gnu"
    write_bands(p, direct=False)
    return p


def test_parser_reads_one_block_per_band(direct_file):
    bands = qe.read_gnu(direct_file)
    assert len(bands) == 2
    assert bands[0].shape == (21, 2)


def test_gap_is_recovered(direct_file):
    gap = qe.band_gap(qe.read_gnu(direct_file), n_occupied=1)
    assert gap["gap_ev"] == pytest.approx(1.50, abs=1e-6)
    assert gap["direct"] is True


def test_indirect_gap_is_detected(indirect_file):
    gap = qe.band_gap(qe.read_gnu(indirect_file), n_occupied=1)
    assert gap["gap_ev"] == pytest.approx(1.50, abs=1e-6)
    assert gap["direct"] is False
    assert gap["delta_k"] > 0.4


def test_effective_mass_is_recovered(direct_file):
    bands = qe.read_gnu(direct_file)
    gap = qe.band_gap(bands, n_occupied=1)
    cbm = int(np.argmin(bands[1][:, 1]))
    m_e = qe.effective_mass(bands[1], cbm, K_SCALE)
    assert m_e == pytest.approx(TARGET_MASS, rel=1e-3)


def test_hole_curvature_returns_infinity(direct_file):
    bands = qe.read_gnu(direct_file)
    vbm = int(np.argmax(bands[0][:, 1]))
    assert qe.effective_mass(bands[0], vbm, K_SCALE) == float("inf")
