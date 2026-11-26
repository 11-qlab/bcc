#!/usr/bin/env python3
"""Stage 1 demo: an optical field does work on an electron at PHz rates.

System: 1-D harmonic trap whose level spacing equals one 1 PHz photon
(4.14 eV). A resonant drive is applied for a fixed number of optical
periods and then switched off.

Two analytic predictions are checked:

1. Displacement. For H = p^2/2 + w^2x^2/2 + E(t)x the forced oscillator
   obeys <x>'' + w^2<x> = -E(t). A resonant drive of integrated strength
   S = integral E(t)dt leaves a free oscillation of amplitude A = S/(2w).

2. Energy. The same drive creates a coherent state with mean photon
   number <n> = A^2 w / 2, and population P(n) = e^-<n> <n>^n / n!.

Both are exact for a harmonic oscillator, so they test the propagator
rather than the model.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from bcc import tdse  # noqa: E402

PHZ_EV = 4.135667696          # h * 1 PHz, in eV
N_LEVELS = 12


def run(
    periods: float = 8.0,
    tail_periods: float = 2.0,
    field_vm: float = 2.2e9,
    dt: float = 0.01,
    n_points: int = 512,
) -> dict:
    omega = tdse.ev_to_hartree(PHZ_EV)              # trap spacing = photon energy
    period = 2.0 * np.pi / omega                    # a.u. of time
    duration = periods * period
    total = duration + tail_periods * period

    grid = tdse.SplitStepTDSE(-30.0, 30.0, n_points, tdse.harmonic(omega), absorb_width=6.0)
    psi0 = tdse.ho_ground(omega, grid.x)

    e0 = tdse.vm_to_au(field_vm)
    field = tdse.Field(e0, omega, envelope=tdse.sin_squared_envelope(duration))

    psi, hist = grid.propagate(psi0, field, dt, int(total / dt), record_every=5)

    # free-oscillation amplitude after the pulse
    hist = np.array(hist)                            # columns: t, norm, <x>
    late = hist[hist[:, 0] > duration + 0.25 * period]
    amplitude = float(np.max(np.abs(late[:, 2])))

    # analytic displacement from the integrated field
    integrated = e0 * duration / 2.0                 # sin^2 envelope
    amplitude_analytic = integrated / (2.0 * omega)

    basis = tdse.ho_eigenstates(omega, grid.x, N_LEVELS)
    probs = tdse.populations(psi, basis, grid.dx)
    n_mean = float(np.dot(np.arange(probs.size), probs))
    n_analytic = float(amplitude_analytic**2 * omega / 2.0)

    return {
        "photon_energy_ev": PHZ_EV,
        "optical_period_fs": period * tdse.FS_PER_AU,
        "field_V_per_m": field_vm,
        "field_a.u.": e0,
        "pulse_duration_fs": duration * tdse.FS_PER_AU,
        "n_steps": int(total / dt),
        "grid_points": n_points,
        "dipole_amplitude_bohr": amplitude,
        "dipole_amplitude_analytic": amplitude_analytic,
        "dipole_amplitude_rel_error": abs(amplitude / amplitude_analytic - 1.0),
        "mean_photon_number": n_mean,
        "mean_photon_number_analytic": n_analytic,
        "population_n0": float(probs[0]),
        "population_n1": float(probs[1]),
        "norm_error": abs(grid.norm(psi) - 1.0),
        "population_sum": float(probs.sum()),
    }


def main() -> None:
    out = Path(__file__).resolve().parents[1] / "results"
    out.mkdir(exist_ok=True)
    result = run()
    (out / "stage1_driven_oscillator.json").write_text(json.dumps(result, indent=2))
    for key, value in result.items():
        print(f"{key:>28} : {value}")
    print(f"\nwritten -> {out / 'stage1_driven_oscillator.json'}")


if __name__ == "__main__":
    main()
