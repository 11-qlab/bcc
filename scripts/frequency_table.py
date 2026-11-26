#!/usr/bin/env python3
"""Print the GHz -> QHz frontier with photon energy, period and wavelength."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from bcc.photon import frontier_table  # noqa: E402


def _fmt_energy(ev: float) -> str:
    for unit, scale in (("eV", 1.0), ("keV", 1e3), ("MeV", 1e6), ("GeV", 1e9), ("PeV", 1e12)):
        if ev < scale * 1e3:
            return f"{ev / scale:.4g} {unit}"
    return f"{ev / 1e12:.4g} PeV"


def main() -> None:
    header = f"{'unit':>4} {'f (Hz)':>10} {'E_photon':>12} {'T (fs)':>11} {'lambda (nm)':>13}  regime"
    print(header)
    print("-" * len(header))
    for row in frontier_table():
        print(
            f"{row['unit']:>4} {row['frequency_hz']:>10.0e} "
            f"{_fmt_energy(row['photon_energy_ev']):>12} "
            f"{row['period_fs']:>11.4g} {row['wavelength_nm']:>13.4g}  {row['regime']}"
        )


if __name__ == "__main__":
    main()
