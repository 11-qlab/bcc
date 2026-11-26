"""Interband momentum matrix elements from a Wannier Hamiltonian.

Wannier90 writes H(R) — the Hamiltonian in the maximally-localised Wannier
basis, on real-space lattice vectors. That is enough to get E_p without any
further quantum-chemistry machinery, because the velocity operator is the
k-derivative of the Hamiltonian:

    H(k) = sum_R H(R) exp(i k.R)
    v(k) = (1/hbar) dH/dk = (i/hbar) sum_R R H(R) exp(i k.R)

and the interband momentum matrix element is p_cv = m0 * v_cv, giving

    E_p = 2 |p_cv|^2 / m0 = 2 m0 |v_cv|^2.

This is the quantity materials.py has been guessing at 22 eV. Everything
here is exact given H(R); the approximations are the Wannier interpolation
and the choice of the two bands.

_hr.dat format (wannier90):
    line 1        comment
    line 2        num_wann
    line 3        nrpts
    next lines    degeneracies, 15 integers per line
    then          nrpts * num_wann^2 lines of: R1 R2 R3 i j Re Im   (eV)
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .constants import E_CHARGE, HBAR, M_E


@dataclass
class WannierHamiltonian:
    """H(R) plus the lattice it lives on."""

    r_vectors: np.ndarray      # (nrpts, 3) integer lattice vectors
    h_r: np.ndarray            # (nrpts, n, n) complex, eV
    lattice: np.ndarray        # (3, 3) rows are a1, a2, a3 in metres

    @property
    def n_wann(self) -> int:
        return self.h_r.shape[1]


def read_hr(path: str | Path, lattice: np.ndarray) -> WannierHamiltonian:
    """Parse a wannier90 _hr.dat file. `lattice` is in metres."""
    lines = Path(path).read_text().splitlines()
    if len(lines) < 3:
        raise ValueError(f"{path}: too short to be an _hr.dat file")

    n_wann = int(lines[1].split()[0])
    nrpts = int(lines[2].split()[0])

    # degeneracies occupy ceil(nrpts/15) lines
    n_deg_lines = (nrpts + 14) // 15
    body = lines[3 + n_deg_lines:]

    r_vectors = np.zeros((nrpts, 3), dtype=int)
    h_r = np.zeros((nrpts, n_wann, n_wann), dtype=complex)
    seen = np.zeros(nrpts, dtype=bool)

    for line in body:
        parts = line.split()
        if len(parts) < 7:
            continue
        r1, r2, r3 = (int(v) for v in parts[0:3])
        i, j = int(parts[3]) - 1, int(parts[4]) - 1
        value = float(parts[5]) + 1j * float(parts[6])
        # find or create the R index
        match = np.where((r_vectors == (r1, r2, r3)).all(axis=1) & seen)[0]
        if match.size:
            idx = int(match[0])
        else:
            idx = int(np.argmax(~seen)) if not seen.all() else 0
            r_vectors[idx] = (r1, r2, r3)
            seen[idx] = True
        h_r[idx, i, j] = value

    return WannierHamiltonian(r_vectors, h_r, np.asarray(lattice, dtype=float))


def hamiltonian_at_k(w: WannierHamiltonian, k_frac: np.ndarray) -> np.ndarray:
    """H(k) in eV, for k in fractional (reduced) coordinates."""
    phases = np.exp(2j * np.pi * (w.r_vectors @ np.asarray(k_frac, dtype=float)))
    return np.einsum("r,rij->ij", phases, w.h_r)


def velocity_at_k(w: WannierHamiltonian, k_frac: np.ndarray) -> np.ndarray:
    """Velocity matrix elements in m/s, shape (3, n, n)."""
    phases = np.exp(2j * np.pi * (w.r_vectors @ np.asarray(k_frac, dtype=float)))
    r_cart = w.r_vectors @ w.lattice          # metres
    h_j = w.h_r * E_CHARGE                    # joules
    v = np.zeros((3, w.n_wann, w.n_wann), dtype=complex)
    for axis in range(3):
        v[axis] = (1j / HBAR) * np.einsum("r,rij,r->ij", r_cart[:, axis], h_j, phases)
    return v


def kane_energy_ev(v_cv_m_per_s: complex) -> float:
    """E_p = 2 m0 |v_cv|^2, in eV."""
    return 2.0 * M_E * abs(v_cv_m_per_s) ** 2 / E_CHARGE


def band_indices_at_k(w: WannierHamiltonian, k_frac: np.ndarray) -> np.ndarray:
    """Eigenvalues at k, in eV, sorted."""
    return np.linalg.eigvalsh(hamiltonian_at_k(w, k_frac))


def ep_at_k(w: WannierHamiltonian, k_frac: np.ndarray, valence: int, conduction: int) -> dict:
    """E_p between two Wannier bands at one k point.

    `valence` and `conduction` are 0-based band indices, matching the order
    wannier90 uses, not an energy ordering.
    """
    h = hamiltonian_at_k(w, k_frac)
    _, vecs = np.linalg.eigh(h)
    v = velocity_at_k(w, k_frac)

    a, b = vecs[:, valence], vecs[:, conduction]
    v_cv = np.array([a.conj() @ v[axis] @ b for axis in range(3)])
    magnitude = float(np.linalg.norm(v_cv))

    return {
        "k_frac": [float(x) for x in np.asarray(k_frac, dtype=float)],
        "v_cv_m_per_s": magnitude,
        "ep_ev": kane_energy_ev(magnitude),
        "e_valence_ev": float(np.real(a.conj() @ h @ a)),
        "e_conduction_ev": float(np.real(b.conj() @ h @ b)),
    }
