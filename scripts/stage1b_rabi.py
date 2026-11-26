#!/usr/bin/env python3
"""Stage 1b: Rabi flopping in an anharmonic trap.

Stage 1 used a harmonic trap, where a resonant drive displaces the state
instead of flopping it, because every level pair has the same spacing.
Here a quartic term  lam*x^4  breaks that degeneracy:

    E01 != E12   ->   a drive resonant with 0->1 is detuned from 1->2

so the system behaves like a genuine two-level atom. Population should
follow  P1(t) = sin^2(area),  area = integral E(t) x01 dt,  and stop at a
pi-pulse (P1 = 1) rather than running away into higher levels.

The eigenstates are diagonalised numerically from the *same* kinetic
operator the propagator uses, so the coupling constants are not assumed.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from bcc import spectrum, tdse  # noqa: E402

# tuned so that E01 lands near one 1 PHz photon (4.14 eV = 0.152 Ha)
W0 = 0.075
LAMBDA = 6.0e-4
FIELD_VM = 4.6e9
N_POINTS = 512


def build(lam: float = LAMBDA, w0: float = W0, n_points: int = N_POINTS):
    grid = tdse.SplitStepTDSE(-30.0, 30.0, n_points, tdse.quartic(w0, lam), absorb_width=6.0)
    energies, vectors = spectrum.diagonalise(grid, 5)
    dipoles = spectrum.dipole_matrix(vectors, grid.x)
    return grid, energies, vectors, dipoles


def run(area: float = 1.0, detuning_thz: float = 0.0, dt: float = 0.01) -> dict:
    """`area` is the pulse area in units of pi (1.0 = pi-pulse)."""
    grid, energies, vectors, dipoles = build()
    omega01 = energies[1] - energies[0]
    x01 = abs(dipoles[0, 1])

    e0 = tdse.vm_to_au(FIELD_VM)
    # area = E0*x01*T/2 (sin^2 envelope)  ->  T = 2*area*pi/(E0*x01)
    duration = 2.0 * area * np.pi / (e0 * x01)
    tail = 2.0 * np.pi / omega01
    total = duration + tail

    drive = omega01 + 2.0 * np.pi * detuning_thz * 1e12 * tdse.AU_TIME_S
    field = tdse.Field(e0, drive, envelope=tdse.sin_squared_envelope(duration))

    # eigenvectors are Euclidean-normalised; the propagator uses weight dx
    psi0 = vectors[:, 0].astype(complex) / np.sqrt(grid.dx)
    psi, _ = grid.propagate(psi0, field, dt, int(total / dt))

    probs = spectrum.populations(psi, vectors, grid.dx)
    rabi_analytic = float(np.sin(np.pi * area / 2.0) ** 2)

    return {
        "E01_ev": float(omega01 * tdse.AU_ENERGY_EV),
        "E12_minus_E01_ev": float((energies[2] - 2 * energies[1] + energies[0]) * tdse.AU_ENERGY_EV),
        "x01_bohr": float(x01),
        "field_V_per_m": FIELD_VM,
        "pulse_area_pi": area,
        "pulse_duration_fs": float(duration * tdse.FS_PER_AU),
        "detuning_THz": detuning_thz,
        "P0": float(probs[0]),
        "P1": float(probs[1]),
        "P2": float(probs[2]),
        "P_above_2": float(probs[3:].sum()),
        "rabi_analytic_P1": rabi_analytic,
        "norm_error": abs(grid.norm(psi) - 1.0),
    }


def main() -> None:
    out = Path(__file__).resolve().parents[1] / "results"
    out.mkdir(exist_ok=True)

    pi_pulse = run(area=1.0)
    off_resonant = run(area=1.0, detuning_thz=+120.0)

    report = {"pi_pulse": pi_pulse, "detuned_120THz": off_resonant}
    (out / "stage1b_rabi.json").write_text(json.dumps(report, indent=2))

    for name, r in report.items():
        print(f"--- {name}")
        for key, value in r.items():
            print(f"{key:>22} : {value}")

    print(f"\nwritten -> {out / 'stage1b_rabi.json'}")


if __name__ == "__main__":
    main()
