#!/usr/bin/env python3
"""Stage 2: screen candidate materials against CMOS.

For each material: the field needed to complete a pi-pulse in one optical
cycle, how long that takes, the quantum energy cost, and the coherence
time the material must sustain. Compared against a 7 nm CMOS inverter
(0.111 fJ per transition) and the Landauer limit at 300 K.

The last column is the one that matters commercially: divide by the
wall-plug efficiency of a femtosecond laser (0.1% assumed) and the
advantage over CMOS mostly disappears.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from bcc import bands  # noqa: E402
from bcc.materials import MATERIALS  # noqa: E402


def main() -> None:
    out = Path(__file__).resolve().parents[1] / "results"
    out.mkdir(exist_ok=True)

    rows = [bands.screen(m) for m in MATERIALS]
    report = {
        "assumptions": {
            "cmos_7nm_inverter_J": bands.CMOS_7NM_INVERTER_J,
            "landauer_300K_J": bands.LANDAUER_300K_J,
            "laser_wall_plug_efficiency": bands.LASER_WALL_PLUG_EFFICIENCY,
            "t2_fraction_of_pulse": bands.T2_FRACTION_OF_PULSE,
        },
        "materials": rows,
    }
    (out / "stage2_screen.json").write_text(json.dumps(report, indent=2))

    head = (
        f"{'material':<15}{'Eg(eV)':>7}{'r_cv(nm)':>9}{'E(GV/m)':>9}"
        f"{'t_pi(fs)':>9}{'E_sw(aJ)':>9}{'vsCMOS':>8}{'vsCMOS_wp':>10}{'T2(fs)':>8}"
    )
    print(head)
    print("-" * len(head))
    for r in rows:
        if r["verdict"] == "rejected":
            print(f"{r['name']:<15}{r['gap_ev']:>7.2f}   rejected - {r['reason'][:48]}")
            continue
        print(
            f"{r['name']:<15}{r['gap_ev']:>7.2f}{r['dipole_nm']:>9.3f}"
            f"{r['field_GV_per_m']:>9.2f}{r['t_pi_fs']:>9.2f}{r['energy_aJ']:>9.2f}"
            f"{r['vs_cmos']:>7.0f}x{r['vs_cmos_wallplug']:>9.2f}x{r['t2_required_fs']:>8.2f}"
        )

    print(f"\n{'material':<16}{'verdict':<12}manufacturability")
    print("-" * 62)
    for r, m in zip(rows, MATERIALS):
        verdict = "candidate" if r["verdict"] == "candidate" else "rejected"
        print(f"{r['name']:<16}{verdict:<12}{m.manufacturability}")

    print(f"\nreference: 7 nm CMOS inverter = {bands.CMOS_7NM_INVERTER_J * 1e15:.3f} fJ per transition")
    print(f"           Landauer at 300 K  = {bands.LANDAUER_300K_J * 1e21:.2f} zJ")
    print(f"           laser wall-plug    = {bands.LASER_WALL_PLUG_EFFICIENCY:.1%} (assumed)")
    print("\nvsCMOS_wp < 1 means lightwave loses to CMOS once the laser is plugged in.")
    print(f"\nwritten -> {out / 'stage2_screen.json'}")


if __name__ == "__main__":
    main()
