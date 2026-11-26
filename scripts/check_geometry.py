#!/usr/bin/env python3
"""Check a pw.x input's structure before spending an hour on the SCF.

    python3 scripts/check_geometry.py qe/mos2_scf.in

Computes the shortest interatomic distance including periodic images and
refuses anything below 1.8 A. That threshold is deliberately crude: every
real semiconductor bond in this project is 2.3-2.5 A, so a distance under
1.8 A means the structure is wrong, and a wrong structure produces a
converged SCF with a meaningless gap.
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np  # noqa: E402

from bcc import qe  # noqa: E402

BOHR_TO_ANGSTROM = 0.529177
FLOOR_ANGSTROM = 1.8


def parse(text: str):
    def grab(pattern, default=None):
        m = re.search(pattern, text)
        return float(m.group(1)) if m else default

    ibrav = grab(r"ibrav\s*=\s*(-?\d+)")
    a = grab(r"celldm\(1\)\s*=\s*([\d.]+)")
    c_over_a = grab(r"celldm\(3\)\s*=\s*([\d.]+)", 1.0)

    units, positions, in_block = None, [], False
    for line in text.splitlines():
        stripped = line.strip()
        if stripped.startswith("ATOMIC_POSITIONS"):
            in_block = True
            units = stripped.split()[-1].strip("{}").lower()
            continue
        if in_block:
            if not stripped or stripped.startswith(("K_POINTS", "CELL_PARAMETERS", "&")):
                break
            parts = stripped.split()
            if len(parts) >= 4:
                positions.append([float(v) for v in parts[1:4]])
    return int(ibrav), a, c_over_a, units, np.array(positions)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("inputs", nargs="+")
    args = ap.parse_args()

    worst = 0
    for path_str in args.inputs:
        path = Path(path_str)
        ibrav, a, c_over_a, units, frac = parse(path.read_text())
        if a is None or frac.size == 0:
            print(f"{path.name}: could not parse geometry")
            worst = max(worst, 1)
            continue

        cell = qe.cell_vectors(ibrav, a, c_over_a)
        if units == "crystal":
            cart = frac @ cell
        elif units == "alat":
            cart = frac * a
        else:
            print(f"{path.name}: unsupported units '{units}'")
            worst = max(worst, 1)
            continue

        dmin, pair = qe.min_interatomic_distance(cart, cell)
        d_ang = dmin * BOHR_TO_ANGSTROM
        status = "ok" if d_ang >= FLOOR_ANGSTROM else "BROKEN"
        print(f"{path.name:<20} shortest {d_ang:5.2f} A  atoms {pair[0]}-{pair[1]}  {status}")
        if d_ang < FLOOR_ANGSTROM:
            worst = max(worst, 2)

    if worst >= 2:
        print(f"\n[!] a bond shorter than {FLOOR_ANGSTROM} A means the structure is wrong.")
        print("    Check the fractional coordinates and the vacuum spacing.")
    elif worst == 1:
        print("\n[!] could not check every input")
    else:
        print("\n[+] all structures look physical")
    return worst


if __name__ == "__main__":
    sys.exit(main())
