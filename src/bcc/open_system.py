"""Lindblad master equation in a truncated eigenbasis.

The wavefunction propagator in `tdse` is a closed system: a pi-pulse
inverts the population and it stays inverted forever. A real lightwave
device dephases in femtoseconds, so the useful question is not "does it
invert" but "how much dephasing does the pulse survive".

We truncate to the lowest `n` eigenstates and propagate the density
matrix with pure dephasing:

    drho/dt = -i[H(t), rho] + gamma * (diag(rho) - rho)

which damps every off-diagonal element at rate gamma and leaves the
populations untouched. gamma is an energy (hbar = 1), so T2 = 1/gamma.

The truncation is only valid while population stays inside the basis; the
caller checks that, and the gamma = 0 case must reproduce the full
wavefunction result before any gamma > 0 number is believed.
"""

from __future__ import annotations

import numpy as np


def hamiltonian(energies: np.ndarray, dipoles: np.ndarray, field_fn, t: float) -> np.ndarray:
    """H(t) = diag(E_n) + E(t) * X in the eigenbasis."""
    return np.diag(energies) + field_fn(t) * dipoles


def lindblad_rhs(rho: np.ndarray, h: np.ndarray, gamma: float) -> np.ndarray:
    coherent = -1j * (h @ rho - rho @ h)
    dephasing = gamma * (np.diag(np.diag(rho)) - rho)
    return coherent + dephasing


def propagate(rho0: np.ndarray, h_of_t, duration: float, dt: float, gamma: float) -> np.ndarray:
    """Classical RK4 on the master equation."""
    rho = rho0.astype(np.complex128)
    n_steps = int(duration / dt)
    for step in range(n_steps):
        t = step * dt
        k1 = lindblad_rhs(rho, h_of_t(t), gamma)
        k2 = lindblad_rhs(rho + 0.5 * dt * k1, h_of_t(t + 0.5 * dt), gamma)
        k3 = lindblad_rhs(rho + 0.5 * dt * k2, h_of_t(t + 0.5 * dt), gamma)
        k4 = lindblad_rhs(rho + dt * k3, h_of_t(t + dt), gamma)
        rho = rho + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    return rho


def coherence_time_fs(gamma_au: float) -> float:
    """T2 in femtoseconds for a dephasing rate in atomic units."""
    from .tdse import FS_PER_AU

    if gamma_au <= 0.0:
        return float("inf")
    return FS_PER_AU / gamma_au
