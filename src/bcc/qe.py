"""Read Quantum ESPRESSO band output and extract what Stage 2 needs.

`bands.x` writes a `.gnu` file: one block of (k, E) pairs per band,
separated by blank lines, E in eV, k in units of 2*pi/a. This module turns
that into the three numbers the screening model wants: the gap, whether it
is direct, and the band-edge effective mass.

Nothing here requires QE to be installed; it is a text parser plus a
parabolic fit, and both are tested against synthetic bands with a known
answer.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from .constants import E_CHARGE, HBAR, M_E


def read_gnu(path: str | Path) -> list[np.ndarray]:
    """Return a list of (n_k, 2) arrays, one per band."""
    blocks: list[list[tuple[float, float]]] = []
    current: list[tuple[float, float]] = []
    for line in Path(path).read_text().splitlines():
        stripped = line.strip()
        if not stripped:
            if current:
                blocks.append(current)
                current = []
            continue
        parts = stripped.split()
        if len(parts) < 2:
            continue
        try:
            current.append((float(parts[0]), float(parts[1])))
        except ValueError:
            continue  # header line
    if current:
        blocks.append(current)
    return [np.asarray(b, dtype=float) for b in blocks]


def band_gap(bands: list[np.ndarray], n_occupied: int) -> dict:
    """Gap, VBM, CBM and whether the gap is direct, from a band list."""
    if n_occupied < 1 or n_occupied >= len(bands):
        raise ValueError("n_occupied must leave at least one empty band")
    valence = bands[n_occupied - 1]
    conduction = bands[n_occupied]

    vbm_index = int(np.argmax(valence[:, 1]))
    cbm_index = int(np.argmin(conduction[:, 1]))
    vbm = float(valence[vbm_index, 1])
    cbm = float(conduction[cbm_index, 1])

    # direct if the extrema sit at the same k point (within one grid step)
    dk = abs(float(valence[vbm_index, 0] - conduction[cbm_index, 0]))
    step = float(np.min(np.diff(valence[:, 0]))) if len(valence) > 1 else 0.0
    direct = bool(step > 0 and dk <= 1.5 * step)

    return {
        "vbm_ev": vbm,
        "cbm_ev": cbm,
        "gap_ev": cbm - vbm,
        "direct": direct,
        "vbm_k": float(valence[vbm_index, 0]),
        "cbm_k": float(conduction[cbm_index, 0]),
        "delta_k": dk,
    }


def effective_mass(
    band: np.ndarray,
    index: int,
    k_scale: float,
    window: int = 3,
) -> float:
    """m*/m0 from a parabolic fit around point `index` of one band.

    `k_scale` converts the file's k units into 1/m (for QE .gnu output that
    is 2*pi/a with a in metres). E is in eV in the file and J internally.
    """
    lo = max(0, index - window)
    hi = min(len(band), index + window + 1)
    # fit in eV vs 1/nm: keeps the design matrix well conditioned
    k_per_nm = band[lo:hi, 0] * k_scale / 1e9
    e_ev = band[lo:hi, 1]
    if k_per_nm.size < 3:
        raise ValueError("need at least three k points for a curvature fit")
    curvature_ev_nm2 = 2.0 * np.polyfit(k_per_nm, e_ev, 2)[0]
    if curvature_ev_nm2 <= 0:
        return float("inf")                       # hole-like curvature
    curvature_j_m2 = curvature_ev_nm2 * E_CHARGE * 1e-18   # nm^2 -> m^2
    return float(HBAR**2 / (curvature_j_m2 * M_E))


def k_scale_from_lattice(a_metres: float) -> float:
    """QE .gnu k axis is in units of 2*pi/a; this returns 1/m per unit."""
    return 2.0 * np.pi / a_metres
