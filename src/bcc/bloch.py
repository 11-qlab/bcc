"""Semiconductor Bloch equations: the third method on the Stage 1 list.

The TDSE propagator in `tdse` follows one electron in one potential. The
Bloch equations describe a whole band: an interband polarisation p_k and
carrier distributions f_e,k, f_h,k, coupled to the same optical field.

Two-band, no Coulomb (Hartree-Fock) terms, relaxation-time approximation:

    dp_k/dt  = -i (w_k - i*gamma) p_k - i * Omega(t) * (1 - f_e,k - f_h,k)
    df_e,k/dt = -2 Im[ Omega(t) conj(p_k) ] - gamma * f_e,k
    df_h,k/dt = same as f_e,k

with w_k = E_g/hbar + hbar k^2 / (2 mu) for a parabolic pair of bands,
Omega(t) = d E(t) / hbar the Rabi frequency, and gamma the dephasing rate.

The point of having it: the TDSE can tell you what one electron does, the
Bloch equations tell you what the material does, including phase-space
filling (the 1 - f_e - f_h factor) that a single-particle model cannot
represent. That term is why absorption saturates, and it is the reason the
roadmap lists this method separately from the TDSE.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .constants import E_CHARGE, HBAR, M_E


@dataclass
class Band:
    gap_ev: float
    m_e: float = 0.1          # electron mass in m0
    m_h: float = 0.4          # hole mass in m0

    @property
    def reduced_mass(self) -> float:
        return (self.m_e * self.m_h) / (self.m_e + self.m_h)


def k_grid(n: int = 60, k_max_per_nm: float = 2.0) -> np.ndarray:
    """Uniform k grid in 1/m, avoiding the k = 0 point's zero measure."""
    return np.linspace(1e7, k_max_per_nm * 1e9, n)


def transition_energy_ev(band: Band, k: np.ndarray) -> np.ndarray:
    """E_g + hbar^2 k^2 / (2 mu), in eV."""
    kinetic_j = HBAR**2 * k**2 / (2.0 * band.reduced_mass * M_E)
    return band.gap_ev + kinetic_j / E_CHARGE


def rabi_frequency(field_vm: float, dipole_m: float) -> float:
    return E_CHARGE * field_vm * dipole_m / HBAR


def propagate(band: Band, k: np.ndarray, drive_freq: float, amplitude, duration: float,
              dt: float, gamma: float = 0.0, dipole_m: float = 0.3e-9) -> dict:
    """RK4 on the Bloch equations in the rotating frame.

    `drive_freq` is the laser frequency in rad/s and `amplitude(t)` its
    envelope in V/m. Working in the frame rotating at the drive removes the
    1e15 rad/s carrier from the integration, leaving only the detuning
    Delta_k = w_k - w_drive - which is what makes the equations tractable.
    """
    w = transition_energy_ev(band, k) * E_CHARGE / HBAR       # rad/s
    detuning = w - drive_freq
    n = k.size
    p = np.zeros(n, dtype=complex)
    fe = np.zeros(n)
    fh = np.zeros(n)

    def rhs(t, p, fe, fh):
        # rotating-frame optical Bloch equations:
        #   dp/dt   = -i(Delta - i gamma) p + i (Omega/2) (1 - fe - fh)
        #   dfe/dt  = Omega Im(p) - gamma fe
        # resonant drive -> f_e follows sin^2(Omega t / 2)
        omega = rabi_frequency(amplitude(t), dipole_m)
        filling = 1.0 - fe - fh
        dp = -1j * (detuning - 1j * gamma) * p + 0.5j * omega * filling
        drive = omega * np.imag(p) - gamma * fe
        return dp, drive, drive

    steps = int(duration / dt)
    for i in range(steps):
        t = i * dt
        k1 = rhs(t, p, fe, fh)
        k2 = rhs(t + dt / 2, p + dt / 2 * k1[0], fe + dt / 2 * k1[1], fh + dt / 2 * k1[2])
        k3 = rhs(t + dt / 2, p + dt / 2 * k2[0], fe + dt / 2 * k2[1], fh + dt / 2 * k2[2])
        k4 = rhs(t + dt, p + dt * k3[0], fe + dt * k3[1], fh + dt * k3[2])
        p = p + dt / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        fe = fe + dt / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        fh = fh + dt / 6 * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2])

    return {
        "k": k,
        "polarisation": p,
        "f_electron": fe,
        "f_hole": fh,
        "total_carriers": float(np.sum(fe)),
        "max_filling": float(np.max(fe + fh)),
        "coherence": float(np.sum(np.abs(p) ** 2)),
    }


def two_level_rabi(field_amplitude: float, dipole_m: float, duration: float) -> float:
    """Analytic excited population for a resonant two-level system."""
    omega = rabi_frequency(field_amplitude, dipole_m)
    return float(np.sin(omega * duration / 2.0) ** 2)
