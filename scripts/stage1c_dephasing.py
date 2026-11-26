#!/usr/bin/env python3
"""Stage 1c: how much dephasing does a pi-pulse survive?

Stage 1b showed a 9.6 fs pi-pulse inverts the anharmonic two-level system
(P1 = 0.986). That is a closed-system answer. Real devices dephase.

Here the same pulse is run through a Lindblad master equation with pure
dephasing at rate gamma, i.e. coherence time T2 = 1/gamma, and we report
the inversion that survives. The output is a hardware requirement:

    T2 must exceed <threshold> fs for the switch to work at all.

Validation: at gamma = 0 the truncated master equation must reproduce the
full wavefunction result from Stage 1b (checked in the test suite).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from bcc import open_system, spectrum, tdse  # noqa: E402

W0 = 0.075
LAMBDA = 6.0e-4
FIELD_VM = 4.6e9
N_POINTS = 512
N_LEVELS = 5
DT = 0.05

# coherence times to scan, in femtoseconds (inf = closed system)
T2_SWEEP_FS = [float("inf"), 100.0, 50.0, 20.0, 10.0, 5.0, 3.0, 2.0, 1.5, 1.0]


def build(n_levels: int = N_LEVELS):
    grid = tdse.SplitStepTDSE(-30.0, 30.0, N_POINTS, tdse.quartic(W0, LAMBDA), absorb_width=6.0)
    energies, vectors = spectrum.diagonalise(grid, n_levels)
    dipoles = spectrum.dipole_matrix(vectors, grid.x)
    return grid, energies, dipoles


def run(t2_fs: float = float("inf"), area: float = 1.0) -> dict:
    grid, energies, dipoles = build()
    omega01 = energies[1] - energies[0]
    x01 = abs(dipoles[0, 1])
    e0 = tdse.vm_to_au(FIELD_VM)

    duration = 2.0 * area * np.pi / (e0 * x01)
    total = duration + 2.0 * np.pi / omega01

    field = tdse.Field(e0, omega01, envelope=tdse.sin_squared_envelope(duration))
    gamma = 0.0 if np.isinf(t2_fs) else tdse.FS_PER_AU / t2_fs

    def h_of_t(t: float) -> np.ndarray:
        return open_system.hamiltonian(energies, dipoles, field, t)

    rho0 = np.zeros((energies.size, energies.size), dtype=complex)
    rho0[0, 0] = 1.0
    rho = open_system.propagate(rho0, h_of_t, total, DT, gamma)
    probs = np.real(np.diag(rho))

    return {
        "T2_fs": t2_fs,
        "gamma_au": gamma,
        "pulse_duration_fs": float(duration * tdse.FS_PER_AU),
        "P0": float(probs[0]),
        "P1": float(probs[1]),
        "P2": float(probs[2]),
        "trace": float(np.real(np.trace(rho))),
        "population_in_basis": float(probs.sum()),
    }


def threshold(rows: list[dict]) -> float:
    """T2 (fs) at which inversion falls through 0.5, interpolated in gamma."""
    usable = sorted((r for r in rows if np.isfinite(r["T2_fs"])), key=lambda r: r["gamma_au"])
    for lo, hi in zip(usable, usable[1:]):
        if lo["P1"] >= 0.5 > hi["P1"]:
            span = lo["P1"] - hi["P1"]
            frac = (lo["P1"] - 0.5) / span
            gamma = lo["gamma_au"] + frac * (hi["gamma_au"] - lo["gamma_au"])
            return float(tdse.FS_PER_AU / gamma)
    return float("inf") if all(r["P1"] >= 0.5 for r in usable) else 0.0


def main() -> None:
    out = Path(__file__).resolve().parents[1] / "results"
    out.mkdir(exist_ok=True)

    rows = [run(t2) for t2 in T2_SWEEP_FS]
    report = {"sweep": rows, "T2_threshold_fs": threshold(rows)}
    (out / "stage1c_dephasing.json").write_text(json.dumps(report, indent=2, default=str))

    print(f"{'T2 (fs)':>10} {'gamma (a.u.)':>14} {'P0':>8} {'P1':>8} {'P2':>10}")
    print("-" * 54)
    for r in rows:
        t2 = "inf" if np.isinf(r["T2_fs"]) else f"{r['T2_fs']:.1f}"
        print(f"{t2:>10} {r['gamma_au']:>14.5f} {r['P0']:>8.4f} {r['P1']:>8.4f} {r['P2']:>10.2e}")
    print(f"\npi-pulse lasts {rows[0]['pulse_duration_fs']:.2f} fs")
    print(f"inversion survives (P1 >= 0.5) down to T2 = {report['T2_threshold_fs']:.2f} fs")
    print(f"\nwritten -> {out / 'stage1c_dephasing.json'}")


if __name__ == "__main__":
    main()
