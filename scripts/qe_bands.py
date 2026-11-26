#!/usr/bin/env python3
"""Turn a Quantum ESPRESSO .gnu band file into Stage 2 parameters.

    python3 scripts/qe_bands.py qe/si.bands.dat.gnu --occupied 4 --lattice 5.43

Prints the gap, whether it is direct, and the band-edge effective masses.
Those three numbers are exactly what `materials.py` needs.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from bcc import qe  # noqa: E402


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("path", help="QE .gnu band file from bands.x")
    ap.add_argument("--occupied", type=int, required=True, help="number of occupied bands")
    ap.add_argument("--lattice", type=float, required=True, help="lattice constant a in Angstrom")
    ap.add_argument("--window", type=int, default=3, help="k points either side for the mass fit")
    args = ap.parse_args()

    bands = qe.read_gnu(args.path)
    gap = qe.band_gap(bands, args.occupied)
    k_scale = qe.k_scale_from_lattice(args.lattice * 1e-10)

    vbm_index = int(abs(bands[args.occupied - 1][:, 1] - gap["vbm_ev"]).argmin())
    cbm_index = int(abs(bands[args.occupied][:, 1] - gap["cbm_ev"]).argmin())

    try:
        m_e = qe.effective_mass(bands[args.occupied], cbm_index, k_scale, args.window)
    except ValueError as exc:
        m_e = float("nan")
        print(f"[!] electron mass fit failed: {exc}", file=sys.stderr)
    try:
        m_h = qe.effective_mass(bands[args.occupied - 1], vbm_index, k_scale, args.window, hole=True)
    except ValueError as exc:
        m_h = float("nan")
        print(f"[!] hole mass fit failed: {exc}", file=sys.stderr)

    print(f"bands read      : {len(bands)}")
    print(f"VBM             : {gap['vbm_ev']:.4f} eV at k = {gap['vbm_k']:.4f}")
    print(f"CBM             : {gap['cbm_ev']:.4f} eV at k = {gap['cbm_k']:.4f}")
    print(f"gap             : {gap['gap_ev']:.4f} eV")
    print(f"direct          : {'yes' if gap['direct'] else 'NO - indirect gap'}")
    print(f"m* electron     : {m_e:.4f} m0")
    print(f"m* hole         : {m_h:.4f} m0 (inf = non-parabolic or hole band)")
    if not gap["direct"]:
        print("\n[!] indirect gap: a two-band dipole switch cannot use this edge.")


if __name__ == "__main__":
    main()
