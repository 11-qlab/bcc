#!/usr/bin/env python3
"""Write the Wannier90 inputs needed to compute E_p from first principles.

    python3 scripts/wannier_inputs.py

Creates qe/wannier/ with, per material:

    {prefix}_nscf.in          dense uniform grid, more empty bands
    {prefix}.win              Wannier90 control file
    {prefix}_wannier_pp.in    pw2wannier90 input

Run order (all from qe/wannier/):

    wannier90.x -pp si
    pw2wannier90.x < si_wannier_pp.in
    wannier90.x si
    python3 ../../scripts/compute_ep.py si --k 0 0 0 --valence 3 --conduction 4

These inputs have not been run here: wannier90 is not installed in the
sandbox that wrote them. The projection guesses and the mp_grid are the two
things most likely to need adjusting; wannier90 prints a spread and a
disentanglement report that tell you whether they worked.
"""

from __future__ import annotations

import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "qe" / "wannier"

NSCF_SI = """&CONTROL
  calculation = 'nscf'
  prefix = 'si'
  outdir = '../tmp'
  pseudo_dir = '../pseudo'
/
&SYSTEM
  ibrav = 2
  celldm(1) = 10.26
  nat = 2
  ntyp = 1
  ecutwfc = 40.0
  ecutrho = 320.0
  nbnd = 16
  nosym = .true.
  noinv = .true.
/
&ELECTRONS
  conv_thr = 1.0d-10
/
ATOMIC_SPECIES
  Si 28.0855 Si.pbe-n-kjpaw_psl.1.0.0.UPF
ATOMIC_POSITIONS alat
  Si 0.00 0.00 0.00
  Si 0.25 0.25 0.25
K_POINTS automatic
  4 4 4 0 0 0
"""

NSCF_MOS2 = """&CONTROL
  calculation = 'nscf'
  prefix = 'mos2'
  outdir = '../tmp'
  pseudo_dir = '../pseudo'
/
&SYSTEM
  ibrav = 4
  celldm(1) = 5.972
  celldm(3) = 6.33
  nat = 3
  ntyp = 2
  ecutwfc = 45.0
  ecutrho = 360.0
  nbnd = 26
  nosym = .true.
  noinv = .true.
  occupations = 'fixed'
/
&ELECTRONS
  conv_thr = 1.0d-10
/
ATOMIC_SPECIES
  Mo 95.95 Mo.pbe-spn-kjpaw_psl.1.0.0.UPF
  S   32.06 S.pbe-n-kjpaw_psl.1.0.0.UPF
ATOMIC_POSITIONS crystal
  Mo 0.3333 0.6667 0.5000
  S  0.6667 0.3333 0.4205
  S  0.6667 0.3333 0.5795
K_POINTS automatic
  6 6 1 0 0 0
"""

PP_TEMPLATE = """&inputpp
  outdir = '../tmp'
  prefix = '{prefix}'
  seedname = '{prefix}'
  write_mmn = .true.
  write_amn = .true.
  write_unk = .false.
/
"""


def kmesh(n1: int, n2: int, n3: int) -> str:
    lines = []
    for i in range(n1):
        for j in range(n2):
            for k in range(n3):
                lines.append(f"  {i / n1:.8f}  {j / n2:.8f}  {k / n3:.8f}")
    return "\n".join(lines)


def win_file(prefix: str, num_wann: int, grid: tuple[int, int, int],
             projections: list[str], frozen_max: float | None = None) -> str:
    n1, n2, n3 = grid
    text = [
        f"num_wann = {num_wann}",
        "num_iter = 300",
        "num_print_cycles = 50",
        "conv_window = 3",
        "",
        f"mp_grid = {n1} {n2} {n3}",
        "",
        "begin kpoints",
        kmesh(n1, n2, n3),
        "end kpoints",
        "",
        "begin projections",
        *projections,
        "end projections",
        "",
        "write_hr = .true.",
        "write_xyz = .true.",
        "bands_plot = .false.",
        "spinors = .false.",
    ]
    if frozen_max is not None:
        text += ["", "dis_win_max = 40.0", f"dis_froz_max = {frozen_max:.2f}", "dis_num_iter = 500"]
    return "\n".join(text) + "\n"


CASES = {
    "si": {
        "nscf": NSCF_SI,
        "num_wann": 8,
        "grid": (4, 4, 4),
        "projections": ["Si: sp3"],
        "frozen_max": None,
    },
    "mos2": {
        "nscf": NSCF_MOS2,
        "num_wann": 13,
        "grid": (6, 6, 1),
        "projections": ["Mo: d", "S: p"],
        "frozen_max": 6.0,
    },
}

README = """# Wannier90 inputs

Purpose: compute E_p, the interband momentum matrix element, instead of
assuming 22 eV.

    wannier90.x -pp {p}
    pw2wannier90.x < {p}_wannier_pp.in
    wannier90.x {p}
    python3 ../../scripts/compute_ep.py {p} --k <K> --valence <v> --conduction <c>

Prerequisites: `wannier90.x` and `pw2wannier90.x` on PATH. The first comes
from the wannier90 package; the second is built as part of Quantum ESPRESSO
and is only present if QE was compiled with Wannier90 support.

What to check in the wannier90 output:

  - Final spread. For silicon sp3, a few tens of A^2 is normal. A spread in
    the hundreds means the projections did not capture the manifold.
  - The disentanglement report (MoS2 only). If Omega_I does not fall, raise
    dis_num_iter or move dis_froz_max.
  - That the interpolated bands match the DFT bands. If they do not, H(R) is
    not describing the bands you think it is, and E_p will be wrong.

The .win files here use projection guesses and a 4x4x4 (Si) or 6x6x1 (MoS2)
mesh. Both are starting points. Converging E_p means raising the mesh until
E_p stops moving - a few percent is typical between 4x4x4 and 8x8x8.
"""


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    for prefix, case in CASES.items():
        (OUT / f"{prefix}_nscf.in").write_text(case["nscf"])
        (OUT / f"{prefix}.win").write_text(
            win_file(prefix, case["num_wann"], case["grid"],
                     case["projections"], case["frozen_max"])
        )
        (OUT / f"{prefix}_wannier_pp.in").write_text(PP_TEMPLATE.format(prefix=prefix))
    (OUT / "README.md").write_text(README.format(p="si"))

    print(f"wrote {len(CASES) * 3 + 1} files to {OUT}")
    for prefix in CASES:
        print(f"  {prefix}_nscf.in, {prefix}.win, {prefix}_wannier_pp.in")

    missing = [t for t in ("wannier90.x", "pw2wannier90.x") if shutil.which(t) is None]
    if missing:
        print(f"\n[!] not on PATH: {', '.join(missing)}")
        print("    wannier90.x    : apt install wannier90")
        print("    pw2wannier90.x : shipped with Quantum ESPRESSO if it was built")
        print("                     with Wannier90 support; check with")
        print("                     dpkg -L quantum-espresso | grep wannier")
    else:
        print("\n[+] both Wannier90 tools found")


if __name__ == "__main__":
    sys.exit(main())
