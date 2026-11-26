"""1-D time-dependent Schrodinger equation, split-step Fourier propagator.

Stage 1 of the BCC roadmap: simulate an electron driven by an optical
electric field and check that the field can move population between two
states on a sub-optical-cycle budget.

Working units are Hartree atomic units (a.u.):
    length  = bohr  = 5.29177e-11 m
    time    = 2.41888e-17 s
    energy  = hartree = 27.2114 eV
    field   = 5.14221e11 V/m

The Hamiltonian is  H = p^2/2 + V(x) + E(t) x   (length gauge, electron
charge -1), so a positive E(t) pushes the electron towards -x.

Accuracy note: split-step is exact for the kinetic operator, so the step
size is limited by the commutator [V, K], not by the Nyquist k.  dt of
0.01 a.u. is the usual choice in lightwave / HHG work.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable

import numpy as np

# --- atomic units ------------------------------------------------------
AU_TIME_S = 2.4188843265857e-17
AU_ENERGY_EV = 27.211386245988
AU_LENGTH_M = 5.29177210903e-11
AU_FIELD_VM = 5.14220674763e11
FS_PER_AU = AU_TIME_S * 1e15          # 2.4189e-2 fs
HARTREE_HZ = AU_ENERGY_EV * 1.602176634e-19 / 6.62607015e-34


def ev_to_hartree(ev: float) -> float:
    return ev / AU_ENERGY_EV


def hartree_to_ev(eh: float) -> float:
    return eh * AU_ENERGY_EV


def vm_to_au(field_vm: float) -> float:
    return field_vm / AU_FIELD_VM


def au_to_vm(field_au: float) -> float:
    return field_au * AU_FIELD_VM


def freq_hz_to_au(frequency_hz: float) -> float:
    """Angular frequency in a.u. for a frequency in Hz (E = hbar*omega)."""
    return frequency_hz * 2.0 * np.pi * AU_TIME_S


# --- potentials --------------------------------------------------------
def harmonic(w: float) -> Callable[[np.ndarray], np.ndarray]:
    """Isotropic 1-D harmonic trap with level spacing w (a.u.)."""
    return lambda x: 0.5 * w * w * x * x


def soft_coulomb(a: float = 1.0) -> Callable[[np.ndarray], np.ndarray]:
    """Regularised Coulomb well -1/sqrt(x^2 + a^2), the usual 1-D model atom."""
    return lambda x: -1.0 / np.sqrt(x * x + a * a)


def square_well(depth: float, half_width: float) -> Callable[[np.ndarray], np.ndarray]:
    return lambda x: np.where(np.abs(x) <= half_width, -depth, 0.0)


# --- fields ------------------------------------------------------------
@dataclass
class Field:
    """E(t) = amplitude * sin(omega*t) * envelope(t), in a.u."""

    amplitude: float
    omega: float
    phase: float = 0.0
    envelope: Callable[[float], float] = field(default=lambda t: 1.0)

    def __call__(self, t: float) -> float:
        return self.amplitude * np.sin(self.omega * t + self.phase) * self.envelope(t)


def sin_squared_envelope(duration: float) -> Callable[[float], float]:
    """Smooth turn-on/off over `duration` a.u. (avoids abrupt spectral spread)."""

    def env(t: float) -> float:
        if t <= 0.0 or t >= duration:
            return 0.0
        return np.sin(np.pi * t / duration) ** 2

    return env


# --- solver ------------------------------------------------------------
class SplitStepTDSE:
    def __init__(
        self,
        x_min: float = -30.0,
        x_max: float = 30.0,
        n_points: int = 1024,
        potential: Callable[[np.ndarray], np.ndarray] | None = None,
        absorb_width: float = 5.0,
    ) -> None:
        self.x = np.linspace(x_min, x_max, n_points, endpoint=False)
        self.dx = self.x[1] - self.x[0]
        self.n = n_points
        self.k = 2.0 * np.pi * np.fft.fftfreq(n_points, d=self.dx)
        self.v = potential(self.x) if potential else np.zeros_like(self.x)

        # cos^(1/8) absorbing mask at both edges
        self.mask = np.ones_like(self.x)
        edge = np.abs(self.x) > (max(abs(x_min), abs(x_max)) - absorb_width)
        ramp = (np.abs(self.x[edge]) - (max(abs(x_min), abs(x_max)) - absorb_width))
        self.mask[edge] = np.cos(0.5 * np.pi * ramp / absorb_width) ** 0.125

    # -- propagation ----------------------------------------------------
    def propagate(
        self,
        psi: np.ndarray,
        field_fn: Field | None,
        dt: float,
        n_steps: int,
        record_every: int = 1,
    ):
        """Return (psi_final, history) with history = list of (t, norm, <x>)."""
        psi = psi.astype(np.complex128)
        hist = []
        for step in range(n_steps):
            t = step * dt
            # half kick with the field, full kinetic drift, half kick
            psi *= np.exp(-0.5j * dt * (self.v + (field_fn(t) * self.x if field_fn else 0.0)))
            psi = np.fft.ifft(np.exp(-0.5j * dt * self.k**2) * np.fft.fft(psi))
            psi *= np.exp(-0.5j * dt * (self.v + (field_fn(t + dt) * self.x if field_fn else 0.0)))
            psi *= self.mask
            if step % record_every == 0:
                prob = np.abs(psi) ** 2
                hist.append((t, float(prob.sum() * self.dx), float((prob * self.x).sum() * self.dx)))
        return psi, hist

    def norm(self, psi: np.ndarray) -> float:
        return float(np.sum(np.abs(psi) ** 2) * self.dx)

    def dipole(self, psi: np.ndarray) -> float:
        return float(np.sum(np.abs(psi) ** 2 * self.x) * self.dx)


# --- analytic helpers (harmonic oscillator) ----------------------------
def ho_ground(w: float, x: np.ndarray) -> np.ndarray:
    """Normalised ground state of V = w^2 x^2 / 2 in a.u."""
    a = np.sqrt(w)
    psi = (a / np.pi) ** 0.25 * np.exp(-0.5 * a * a * x * x)
    return psi / np.sqrt(np.sum(np.abs(psi) ** 2) * (x[1] - x[0]))


def ho_excited(w: float, x: np.ndarray) -> np.ndarray:
    """First excited state (one node) of the same trap."""
    a = np.sqrt(w)
    psi = (a / np.pi) ** 0.25 * np.sqrt(2.0) * a * x * np.exp(-0.5 * a * a * x * x)
    return psi / np.sqrt(np.sum(np.abs(psi) ** 2) * (x[1] - x[0]))


def ho_rabi_frequency(w: float, field_amplitude: float) -> float:
    """Rabi frequency for a resonant dipole drive of a 1-D oscillator."""
    return field_amplitude * 1.0 / np.sqrt(2.0 * w)


def ho_eigenstates(w: float, x: np.ndarray, nmax: int = 24) -> np.ndarray:
    """Rows 0..nmax: normalised eigenfunctions of V = w^2 x^2 / 2."""
    from math import factorial

    from numpy.polynomial.hermite import hermval

    a = np.sqrt(w)
    dx = x[1] - x[0]
    out = np.zeros((nmax + 1, x.size), dtype=complex)
    for n in range(nmax + 1):
        coeffs = np.zeros(n + 1)
        coeffs[-1] = 1.0
        psi = (a / np.pi) ** 0.25 / np.sqrt(2.0**n * factorial(n))
        psi = psi * hermval(a * x, coeffs) * np.exp(-0.5 * (a * x) ** 2)
        out[n] = psi / np.sqrt(np.sum(np.abs(psi) ** 2) * dx)
    return out


def populations(psi: np.ndarray, basis: np.ndarray, dx: float) -> np.ndarray:
    """Overlap probabilities of psi on each row of basis."""
    amps = np.array([np.vdot(row, psi) for row in basis]) * dx
    return np.abs(amps) ** 2


def quartic(w: float, lam: float) -> Callable[[np.ndarray], np.ndarray]:
    """Anharmonic trap V = w^2 x^2 / 2 + lam x^4 (a.u.)."""
    return lambda x: 0.5 * w * w * x * x + lam * x**4
