"""Bound-state spectra and dipole couplings on a SplitStepTDSE grid.

The propagator works in a discrete position basis with weight dx. Building
the Hamiltonian matrix from the *same* kinetic operator guarantees that the
eigenstates it returns are the ones the propagator actually evolves.

Normalisation convention: eigenvectors of H are orthonormal in the plain
Euclidean sense, so the continuum-normalised eigenfunction is v/sqrt(dx)
and a dipole matrix element needs no dx factor:  x_ij = v_i^T diag(x) v_j.
"""

from __future__ import annotations

import numpy as np


def kinetic_matrix(k: np.ndarray) -> np.ndarray:
    """Matrix form of the split-step kinetic operator: F^-1 diag(k^2/2) F."""
    n = k.size
    eye = np.eye(n)
    return np.real(np.fft.ifft((0.5 * k**2)[:, None] * np.fft.fft(eye, axis=0), axis=0))


def diagonalise(grid, n_states: int = 6):
    """Return (energies, vectors) for the lowest `n_states` bound states."""
    h = kinetic_matrix(grid.k) + np.diag(grid.v)
    energies, vectors = np.linalg.eigh(h)
    return energies[:n_states], vectors[:, :n_states]


def dipole_matrix(vectors: np.ndarray, x: np.ndarray) -> np.ndarray:
    """x_ij = <i|x|j> for columns of `vectors`."""
    return vectors.T @ (x[:, None] * vectors)


def populations(psi: np.ndarray, vectors: np.ndarray, dx: float) -> np.ndarray:
    """Project psi onto the columns of `vectors`; returns |c_n|^2."""
    amps = vectors.T @ psi * np.sqrt(dx)
    return np.abs(amps) ** 2
