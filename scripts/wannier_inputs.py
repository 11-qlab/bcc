#!/usr/bin/env python3
"""Write the Wannier90 inputs needed to compute E_p from first principles.

    python3 scripts/wannier_inputs.py

Creates qe/wannier/ with, per material:

    {prefix}_nscf.in          dense uniform grid, more empty bands
    {prefix}.win              Wannier90 control file
    {prefix}_wannier_pp.in    pw2wannier90 input

Run order (all from qe/wannier/):

    pw.x < si_nscf.in                      # dense grid, more empty bands
    wannier90.x -pp si                     # writes si.nnkp
    pw2wannier90.x < si_wannier_pp.in      # writes .mmn .amn .eig
    wannier90.x si                         # writes si_hr.dat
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

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from bcc import qe  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
BOHR_TO_ANGSTROM = 0.529177210903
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

NSCF_GAN = """&CONTROL
  calculation = 'nscf'
  prefix = 'gan'
  outdir = '../tmp'
  pseudo_dir = '../pseudo'
/
&SYSTEM
  ibrav = 4
  celldm(1) = 6.0263
  celldm(3) = 1.6259
  nat = 4
  ntyp = 2
  ecutwfc = 60.0
  ecutrho = 480.0
  nbnd = 24
  nosym = .true.
  noinv = .true.
/
&ELECTRONS
  conv_thr = 1.0d-10
  electron_maxstep = 200
  diago_david_ndim = 4
/
ATOMIC_SPECIES
  Ga 69.723 Ga.pbe-dn-kjpaw_psl.1.0.0.UPF
  N  14.007 N.pbe-n-kjpaw_psl.1.0.0.UPF
ATOMIC_POSITIONS crystal
  Ga 0.3333 0.6667 0.0000
  Ga 0.6667 0.3333 0.5000
  N  0.3333 0.6667 0.3770
  N  0.6667 0.3333 0.8770
K_POINTS automatic
  6 6 4 0 0 0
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


def kmesh_points(n1: int, n2: int, n3: int) -> list[tuple[float, float, float]]:
    """The uniform grid in crystal coordinates, in the [0, 1) branch."""
    return [(i / n1, j / n2, k / n3)
            for i in range(n1) for j in range(n2) for k in range(n3)]


def kmesh(n1: int, n2: int, n3: int) -> str:
    return "\n".join(f"  {p[0]:.8f}  {p[1]:.8f}  {p[2]:.8f}"
                     for p in kmesh_points(n1, n2, n3))


def nscf_kpoints_block(points: list[tuple[float, float, float]]) -> str:
    """Explicit crystal k-points, so QE uses exactly the list wannier90 gets.

    Letting QE build the grid with `automatic` invites a branch mismatch: QE
    and wannier90 can write the same k point as -0.5 or +0.5, differing by a
    reciprocal lattice vector, and pw2wannier90 refuses it.
    """
    weight = 1.0 / len(points)
    lines = ["K_POINTS crystal", f"{len(points)}"]
    lines += [f"  {p[0]:.8f} {p[1]:.8f} {p[2]:.8f} {weight:.10f}" for p in points]
    return "\n".join(lines) + "\n"


def replace_kpoints_block(text: str, block: str) -> str:
    """Swap the K_POINTS card in a pw.x input for an explicit list."""
    lines = text.splitlines()
    out, skipping = [], False
    for line in lines:
        if line.strip().startswith("K_POINTS"):
            out.append(block.rstrip("\n"))
            skipping = True
            continue
        if skipping:
            if not line.strip():
                skipping = False
                out.append(line)
            continue
        out.append(line)
    return "\n".join(out) + "\n"


ORBITALS = {"s": 1, "p": 3, "d": 5, "f": 7, "sp": 4, "sp2": 3, "sp3": 4, "sp3d2": 6}


def count_projections(projections: list[str], atoms: list[tuple[str, list[float]]]) -> int:
    """How many projection functions the .win will actually define."""
    per_element: dict[str, int] = {}
    for element, _ in atoms:
        per_element[element] = per_element.get(element, 0) + 1

    total = 0
    for spec in projections:
        element, _, orbital = spec.partition(":")
        orbital = orbital.strip().lower()
        if orbital not in ORBITALS:
            raise ValueError(f"unknown orbital set '{orbital}' in projection '{spec}'")
        total += ORBITALS[orbital] * per_element.get(element.strip(), 0)
    return total


def cell_block(cell_ang: list[list[float]], atoms: list[tuple[str, list[float]]]) -> str:
    """wannier90 standalone mode needs the cell and atoms spelled out."""
    rows = ["begin unit_cell_cart", " Ang"]
    rows += [f"  {v[0]:10.6f} {v[1]:10.6f} {v[2]:10.6f}" for v in cell_ang]
    rows += ["end unit_cell_cart", "", "begin atoms_frac"]
    rows += [f"  {el:<3s} {p[0]:10.6f} {p[1]:10.6f} {p[2]:10.6f}" for el, p in atoms]
    rows += ["end atoms_frac", ""]
    return "\n".join(rows)


def win_file(prefix: str, num_wann: int, grid: tuple[int, int, int],
             projections: list[str], frozen_max: float | None = None,
             cell_ang: list[list[float]] | None = None,
             atoms: list[tuple[str, list[float]]] | None = None,
             num_bands: int | None = None,
             exclude_bands: str | None = None) -> str:
    n1, n2, n3 = grid
    num_bands = num_bands if num_bands is not None else num_wann
    text = [f"num_wann = {num_wann}"]
    if exclude_bands:
        text.append(f"exclude_bands = {exclude_bands}")
    text += [
        # counts only the bands that survive exclude_bands
        f"num_bands = {num_bands}",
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
        "",
    ]
    if cell_ang is not None and atoms is not None:
        text.append(cell_block(cell_ang, atoms))
    if frozen_max is not None:
        text += ["", "dis_win_max = 40.0", f"dis_froz_max = {frozen_max:.2f}", "dis_num_iter = 500"]
    return "\n".join(text) + "\n"


CASES = {
    "si": {
        "nscf": NSCF_SI,
        "num_wann": 8,
        "num_bands": 16,
        "grid": (4, 4, 4),
        "projections": ["Si: sp3"],
        "frozen_max": None,
        "ibrav": 2,
        "celldm": (10.26, 1.0),
        "atoms_frac": [("Si", [0.00, 0.00, 0.00]), ("Si", [0.25, 0.25, 0.25])],
    },
    "gan": {
        "nscf": NSCF_GAN,
        "num_wann": 14,
        "num_bands": 14,
        # Ga 3d sits in the valence with every pslibrary Ga potential; the ten
        # deep, flat d bands are excluded rather than wannierised
        "exclude_bands": "1-10",
        "grid": (6, 6, 4),
        "projections": ["Ga: sp3", "N: p"],
        "frozen_max": 0.0,
        "ibrav": 4,
        "celldm": (6.0263, 1.6259),
        "atoms_frac": [("Ga", [0.3333, 0.6667, 0.0000]),
                       ("Ga", [0.6667, 0.3333, 0.5000]),
                       ("N", [0.3333, 0.6667, 0.3770]),
                       ("N", [0.6667, 0.3333, 0.8770])],
    },
    "mos2": {
        "nscf": NSCF_MOS2,
        "num_wann": 14,
        "num_bands": 26,
        "grid": (6, 6, 1),
        "projections": ["Mo: sp3d2", "S: sp3"],
        "frozen_max": 6.0,
        "ibrav": 4,
        "celldm": (5.972, 6.33),
        "atoms_frac": [("Mo", [0.3333, 0.6667, 0.5000]),
                       ("S", [0.6667, 0.3333, 0.4205]),
                       ("S", [0.6667, 0.3333, 0.5795])],
    },
}

README = """# Wannier90 inputs

Purpose: compute E_p, the interband momentum matrix element, instead of
assuming 22 eV.

    pw.x < {p}_nscf.in
    wannier90.x -pp {p}
    pw2wannier90.x < {p}_wannier_pp.in
    wannier90.x {p}
    python3 ../../scripts/compute_ep.py {p} --k <K> --valence <v> --conduction <c>

The nscf step is not optional: pw2wannier90 needs the wavefunctions on the
dense grid that matches mp_grid, and the SCF grid is too coarse.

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
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*", default=None,
                    help="limit to these materials, e.g. --only gan")
    args = ap.parse_args()
    cases = {k: v for k, v in CASES.items()
             if args.only is None or k in args.only}

    OUT.mkdir(parents=True, exist_ok=True)
    for prefix, case in cases.items():
        # the cell must match the pw.x input to the last digit, so derive it
        # from the same celldm rather than writing Angstrom values by hand
        n_proj = count_projections(case["projections"], case["atoms_frac"])
        if n_proj < case["num_wann"]:
            raise SystemExit(
                f"[!] {prefix}: {n_proj} projections for num_wann = {case['num_wann']}.\n"
                f"    wannier90 needs at least one projection per Wannier function.\n"
                f"    projections: {case['projections']}"
            )
        cell_bohr = qe.cell_vectors(case["ibrav"], case["celldm"][0], case["celldm"][1])
        cell_ang = (cell_bohr * BOHR_TO_ANGSTROM).tolist()
        points = kmesh_points(*case["grid"])
        nscf_text = replace_kpoints_block(case["nscf"], nscf_kpoints_block(points))
        (OUT / f"{prefix}_nscf.in").write_text(nscf_text)
        (OUT / f"{prefix}.win").write_text(
            win_file(prefix, case["num_wann"], case["grid"],
                     case["projections"], case["frozen_max"],
                     cell_ang, case["atoms_frac"], case["num_bands"],
                     case.get("exclude_bands"))
        )
        (OUT / f"{prefix}_wannier_pp.in").write_text(PP_TEMPLATE.format(prefix=prefix))
    (OUT / "README.md").write_text(README.format(p="si"))

    print(f"wrote {len(cases) * 3 + 1} files to {OUT}")
    for prefix in cases:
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
