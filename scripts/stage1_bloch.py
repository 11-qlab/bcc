#!/usr/bin/env python3
"""Stage 1, third method: semiconductor Bloch equations.

The TDSE follows one electron. The Bloch equations follow a band, with the
phase-space filling factor (1 - f_e - f_h) that a single-particle model has
no way to represent.

Two experiments:

1. Pulse-area sweep. Short pulses: the band tracks the two-level Rabi
   formula while the excitation is weak, and departs from it as the filling
   factor starts to matter.
2. Long-pulse saturation. Drive for many Rabi cycles. Without dephasing the
   population keeps oscillating between 0 and 1 forever; with dephasing it
   settles at 0.5, where electrons and holes are both half-filling the band
   and the drive has nowhere left to put carriers. That plateau is the
   saturation the filling factor exists to describe.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from bcc import bloch  # noqa: E402
from bcc.constants import E_CHARGE, HBAR  # noqa: E402

BAND = bloch.Band(gap_ev=1.8, m_e=0.1, m_h=0.4)
DIPOLE = 0.3e-9
FIELD = 2e8
GAMMA = 1e13            # 1/s, a 100 fs dephasing time


def edge_frequency() -> float:
    k = np.array([1e7])
    return float(bloch.transition_energy_ev(BAND, k)[0] * E_CHARGE / HBAR)


def pulse_area_sweep(areas: list[float]) -> list[dict]:
    k = bloch.k_grid(1)[:1]
    w0 = edge_frequency()
    omega = bloch.rabi_frequency(FIELD, DIPOLE)
    rows = []
    for area in areas:
        duration = area * np.pi / omega
        result = bloch.propagate(BAND, k, w0, lambda t: FIELD, duration,
                                 duration / 2000, GAMMA, DIPOLE)
        rows.append({
            "area_pi": area,
            "f_electron": float(result["f_electron"][0]),
            "two_level": bloch.two_level_rabi(FIELD, DIPOLE, duration),
        })
    return rows


def main() -> None:
    out = Path(__file__).resolve().parents[1] / "results"
    out.mkdir(exist_ok=True)

    areas = [0.25, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0]
    rows = pulse_area_sweep(areas)

    print("Semiconductor Bloch equations vs the two-level formula")
    print(f"  band gap {BAND.gap_ev} eV, m_e {BAND.m_e}, m_h {BAND.m_h}")
    print(f"  dephasing {GAMMA:.1e} /s, dipole {DIPOLE*1e9:.2f} nm\n")
    print(f"{'area/pi':>8}{'f_e (SBE)':>12}{'two-level':>12}{'difference':>12}")
    print("-" * 44)
    for r in rows:
        print(f"{r['area_pi']:>8.2f}{r['f_electron']:>12.4f}"
              f"{r['two_level']:>12.4f}{r['f_electron'] - r['two_level']:>12.4f}")

    print("\nLong-pulse saturation (dephasing 1e13 /s vs none):")
    print(f"{'pulses':>8}{'with dephasing':>16}{'without':>10}")
    print("-" * 34)
    saturation = []
    for cycles in (2, 5, 10, 20, 40):
        k = np.array([1e7])
        w0 = edge_frequency()
        omega = bloch.rabi_frequency(FIELD, DIPOLE)
        duration = cycles * np.pi / omega
        damped = bloch.propagate(BAND, k, w0, lambda t: FIELD, duration,
                                 duration / 3000, GAMMA, DIPOLE)
        clean = bloch.propagate(BAND, k, w0, lambda t: FIELD, duration,
                                duration / 3000, 0.0, DIPOLE)
        row = {"pulses": cycles,
               "with_dephasing": float(damped["f_electron"][0]),
               "without_dephasing": float(clean["f_electron"][0])}
        saturation.append(row)
        print(f"{cycles:>8}{row['with_dephasing']:>16.4f}{row['without_dephasing']:>10.4f}")

    print("\n  With dephasing the band settles at 0.5: electrons and holes each")
    print("  half-fill, filling = 1 - 0.5 - 0.5 = 0, and absorption stops.")
    print("  Without it the Rabi oscillation never dies and never saturates.")

    (out / "stage1_bloch.json").write_text(
        json.dumps({"pulse_area": rows, "saturation": saturation}, indent=2))
    print(f"\nwritten -> {out / 'stage1_bloch.json'}")


if __name__ == "__main__":
    main()
