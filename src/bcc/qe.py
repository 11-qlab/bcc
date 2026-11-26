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
    hole: bool = False,
) -> float:
    """m*/m0 from a parabolic fit around point `index` of one band.

    `k_scale` converts the file's k units into 1/m (for QE .gnu output that
    is 2*pi/a with a in metres). E is in eV in the file and J internally.
    """
    n = len(band)
    lo, hi = index - window, index + window + 1
    # At a band edge or a k-path junction the symmetric window straddles a
    # cusp, and the parabola fit then measures the kink instead of the band.
    # Fall back to a one-sided window on whichever side has room.
    if lo < 0:
        lo, hi = index, min(n, index + 2 * window + 1)
    elif hi > n:
        hi = n
        lo = max(0, n - (2 * window + 1))

    # fit in eV vs 1/nm: keeps the design matrix well conditioned
    k_per_nm = band[lo:hi, 0] * k_scale / 1e9
    e_ev = band[lo:hi, 1]
    if k_per_nm.size < 3:
        raise ValueError("need at least three k points for a curvature fit")
    curvature_ev_nm2 = 2.0 * np.polyfit(k_per_nm, e_ev, 2)[0]
    if hole:
        # a valence band curves downwards; the hole mass is the magnitude
        curvature_ev_nm2 = -curvature_ev_nm2
    if curvature_ev_nm2 <= 0:
        return float("inf")
    curvature_j_m2 = curvature_ev_nm2 * E_CHARGE * 1e-18   # nm^2 -> m^2
    return float(HBAR**2 / (curvature_j_m2 * M_E))


def k_scale_from_lattice(a_metres: float) -> float:
    """QE .gnu k axis is in units of 2*pi/a; this returns 1/m per unit."""
    return 2.0 * np.pi / a_metres


def cell_vectors(ibrav: int, a_bohr: float, c_over_a: float = 1.0) -> np.ndarray:
    """Real-space lattice vectors for the two Bravais types used here."""
    a = a_bohr
    if ibrav == 2:                      # fcc, Si
        return np.array(
            [[-a / 2, 0.0, a / 2], [0.0, a / 2, a / 2], [-a / 2, a / 2, 0.0]]
        )
    if ibrav == 4:                      # hexagonal, MoS2 slab
        c = a * c_over_a
        return np.array(
            [[a, 0.0, 0.0], [-a / 2, a * np.sqrt(3) / 2, 0.0], [0.0, 0.0, c]]
        )
    raise ValueError(f"ibrav {ibrav} not supported by the geometry check")


def min_interatomic_distance(
    positions: np.ndarray, cell: np.ndarray, images: int = 1
) -> tuple[float, tuple[int, int]]:
    """Shortest distance between any two atoms, including periodic images."""
    n = len(positions)
    best = (np.inf, (0, 1))
    shifts = [
        np.array([i, j, k], dtype=float)
        for i in range(-images, images + 1)
        for j in range(-images, images + 1)
        for k in range(-images, images + 1)
    ]
    for i in range(n):
        for j in range(i + 1, n):
            delta = positions[j] - positions[i]
            for shift in shifts:
                d = np.linalg.norm(delta + shift @ cell)
                if d < best[0]:
                    best = (float(d), (i, j))
    return best
