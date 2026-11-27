#!/usr/bin/env bash
# ---------------------------------------------------------------------------
#  BCC Stage 5 :: GaN with the Ga 3d semicore excluded
#  Applies on top of Stage 4. Idempotent: safe to re-run.
#  Usage:  bash bcc_stage5.sh [project_dir]
# ---------------------------------------------------------------------------
set -euo pipefail

PROJECT_DIR="${1:-$HOME/projects/bcc}"
cd "$PROJECT_DIR" || { printf '[!] no such dir: %s\n' "$PROJECT_DIR" >&2; exit 1; }
[ -f scripts/set_dis_window.py ] || {
  printf '[!] Stage 4 not applied yet - run bcc_stage4.sh first\n' >&2; exit 1; }

printf '[*] patching %s\n' "$PROJECT_DIR"

if ls qe/pseudo/Ga.*.UPF >/dev/null 2>&1; then
  printf '[*] gallium pseudopotential:\n'
  ls qe/pseudo/Ga.*.UPF | sed 's/^/    /'
else
  printf '[*] gallium pseudopotential: MISSING\n'
  printf '    wget https://pseudopotentials.quantum-espresso.org/upf_files/Ga.pbe-dn-kjpaw_psl.1.0.0.UPF\n'
fi

# ---------------------------------------------------------------------------
# 0. GEOMETRY CHECK (chat-delivered before, packaged here)
# ---------------------------------------------------------------------------
cat > scripts/check_geometry.py <<'BCC_EOF'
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
BCC_EOF

# ---------------------------------------------------------------------------
# 1. GaN SCF/BANDS: dn pseudopotential, 60 Ry
# ---------------------------------------------------------------------------
cat > scripts/qe_inputs.py <<'BCC_EOF'
#!/usr/bin/env python3
"""Write Quantum ESPRESSO inputs for the Stage 2 candidates.

Two materials, two calculations each:

    si_scf.in    ground-state density, 8x8x8 k-grid
    si_bands.in  band structure along L-G-X-W-K-G
    mos2_scf.in  monolayer with 20 A of vacuum
    mos2_bands.in band structure along G-M-K-G

Run with:   pw.x < si_scf.in > si_scf.out
            pw.x < si_bands.in > si_bands.out
            bands.x < si_bands_pp.in > si_bands_pp.out
            python3 scripts/qe_bands.py qe/si.gnu

The lattice constants and pseudopotential names are starting points.
Verify them against your pseudopotential library before trusting any
number that comes out: a wrong cutoff or a wrong lattice constant will
produce a band gap that looks plausible and is wrong.
"""

from __future__ import annotations

import sys
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "qe"

SI_SCF = """&CONTROL
  calculation = 'scf'
  prefix = 'si'
  outdir = './tmp'
  pseudo_dir = './pseudo'
/
&SYSTEM
  ibrav = 2
  celldm(1) = 10.26
  nat = 2
  ntyp = 1
  ecutwfc = 40.0
/
&ELECTRONS
  conv_thr = 1.0d-8
  mixing_beta = 0.7
/
ATOMIC_SPECIES
  Si 28.0855 Si.pbe-n-rrkjus_psl.1.0.0.UPF
ATOMIC_POSITIONS alat
  Si 0.00 0.00 0.00
  Si 0.25 0.25 0.25
K_POINTS automatic
  8 8 8 0 0 0
"""

SI_BANDS = """&CONTROL
  calculation = 'bands'
  prefix = 'si'
  outdir = './tmp'
  pseudo_dir = './pseudo'
/
&SYSTEM
  ibrav = 2
  celldm(1) = 10.26
  nat = 2
  ntyp = 1
  ecutwfc = 40.0
  nbnd = 8
/
&ELECTRONS
  conv_thr = 1.0d-8
/
ATOMIC_SPECIES
  Si 28.0855 Si.pbe-n-rrkjus_psl.1.0.0.UPF
ATOMIC_POSITIONS alat
  Si 0.00 0.00 0.00
  Si 0.25 0.25 0.25
K_POINTS crystal_b
5
  0.500 0.500 0.500 20
  0.000 0.000 0.000 20
  0.000 0.500 0.500 20
  0.500 0.250 0.750 20
  0.000 0.000 0.000 1
"""

SI_BANDS_PP = """&BANDS
  prefix = 'si'
  outdir = './tmp'
  filband = 'si.bands.dat'
  lsym = .false.
/
"""

GAN_SCF = """&CONTROL
  calculation = 'scf'
  prefix = 'gan'
  outdir = './tmp'
  pseudo_dir = './pseudo'
/
&SYSTEM
  ibrav = 4
  celldm(1) = 6.0263
  celldm(3) = 1.6259
  nat = 4
  ntyp = 2
  ecutwfc = 60.0
  ecutrho = 480.0
/
&ELECTRONS
  conv_thr = 1.0d-8
  mixing_beta = 0.5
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

GAN_BANDS = """&CONTROL
  calculation = 'bands'
  prefix = 'gan'
  outdir = './tmp'
  pseudo_dir = './pseudo'
/
&SYSTEM
  ibrav = 4
  celldm(1) = 6.0263
  celldm(3) = 1.6259
  nat = 4
  ntyp = 2
  ecutwfc = 60.0
  ecutrho = 480.0
  nbnd = 26
/
&ELECTRONS
  conv_thr = 1.0d-8
/
ATOMIC_SPECIES
  Ga 69.723 Ga.pbe-dn-kjpaw_psl.1.0.0.UPF
  N  14.007 N.pbe-n-kjpaw_psl.1.0.0.UPF
ATOMIC_POSITIONS crystal
  Ga 0.3333 0.6667 0.0000
  Ga 0.6667 0.3333 0.5000
  N  0.3333 0.6667 0.3770
  N  0.6667 0.3333 0.8770
K_POINTS crystal_b
4
  0.000 0.000 0.000 30
  0.500 0.000 0.000 20
  0.333 0.333 0.000 30
  0.000 0.000 0.000 1
"""

GAN_BANDS_PP = """&BANDS
  prefix = 'gan'
  outdir = './tmp'
  filband = 'gan.bands.dat'
  lsym = .false.
/
"""

MOS2_SCF = """&CONTROL
  calculation = 'scf'
  prefix = 'mos2'
  outdir = './tmp'
  pseudo_dir = './pseudo'
/
&SYSTEM
  ibrav = 4
  celldm(1) = 5.972
  celldm(3) = 6.33
  nat = 3
  ntyp = 2
  ecutwfc = 45.0
  occupations = 'fixed'
/
&ELECTRONS
  conv_thr = 1.0d-8
  mixing_beta = 0.5
/
ATOMIC_SPECIES
  Mo 95.95 Mo.pbe-spn-kjpaw_psl.1.0.0.UPF
  S   32.06 S.pbe-n-kjpaw_psl.1.0.0.UPF
ATOMIC_POSITIONS crystal
  Mo 0.3333 0.6667 0.5000
  S  0.6667 0.3333 0.4205
  S  0.6667 0.3333 0.5795
K_POINTS automatic
  12 12 1 0 0 0
"""

MOS2_BANDS = """&CONTROL
  calculation = 'bands'
  prefix = 'mos2'
  outdir = './tmp'
  pseudo_dir = './pseudo'
/
&SYSTEM
  ibrav = 4
  celldm(1) = 5.972
  celldm(3) = 6.33
  nat = 3
  ntyp = 2
  ecutwfc = 45.0
  nbnd = 16
/
&ELECTRONS
  conv_thr = 1.0d-8
/
ATOMIC_SPECIES
  Mo 95.95 Mo.pbe-spn-kjpaw_psl.1.0.0.UPF
  S   32.06 S.pbe-n-kjpaw_psl.1.0.0.UPF
ATOMIC_POSITIONS crystal
  Mo 0.3333 0.6667 0.5000
  S  0.6667 0.3333 0.4205
  S  0.6667 0.3333 0.5795
K_POINTS crystal_b
4
  0.000 0.000 0.000 30
  0.500 0.000 0.000 20
  0.333 0.333 0.000 30
  0.000 0.000 0.000 1
"""

MOS2_BANDS_PP = """&BANDS
  prefix = 'mos2'
  outdir = './tmp'
  filband = 'mos2.bands.dat'
  lsym = .false.
/
"""

FILES = {
    "si_scf.in": SI_SCF,
    "si_bands.in": SI_BANDS,
    "si_bands_pp.in": SI_BANDS_PP,
    "mos2_scf.in": MOS2_SCF,
    "mos2_bands.in": MOS2_BANDS,
    "mos2_bands_pp.in": MOS2_BANDS_PP,
    "gan_scf.in": GAN_SCF,
    "gan_bands.in": GAN_BANDS,
    "gan_bands_pp.in": GAN_BANDS_PP,
}

README = """# Quantum ESPRESSO inputs for Stage 2

Pseudo potentials go in ./pseudo (UPF format). Download from
https://pseudopotentials.quantum-espresso.org/ - match the names used in
the inputs or edit the inputs to match what you downloaded.

Run order, per material:

    mkdir -p tmp pseudo
    pw.x     < si_scf.in        > si_scf.out
    pw.x     < si_bands.in      > si_bands.out
    bands.x  < si_bands_pp.in   > si_bands_pp.out
    python3 ../scripts/qe_bands.py si.bands.dat.gnu

Then feed the printed gap and effective mass into materials.py.

These inputs have NOT been run by the generator: QE is not installed in the
sandbox that wrote them. Check the lattice constants and cutoffs against
your pseudopotential's recommendations before believing any output.
"""


def main() -> None:
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*", default=None,
                    help="limit to these prefixes, e.g. --only gan")
    args = ap.parse_args()
    files = FILES
    if args.only:
        files = {k: v for k, v in FILES.items()
                 if any(k.startswith(p) for p in args.only)}

    OUT.mkdir(exist_ok=True)
    (OUT / "pseudo").mkdir(exist_ok=True)
    (OUT / "tmp").mkdir(exist_ok=True)
    for name, text in files.items():
        (OUT / name).write_text(text)
    (OUT / "README.md").write_text(README)

    print(f"wrote {len(files)} inputs to {OUT}")
    for name in files:
        print(f"  {name}")

    import shutil

    if shutil.which("pw.x") is None:
        print("\n[!] pw.x not found on PATH.")
        print("    Debian/Kali:  apt install quantum-espresso")
        print("    Then re-run this script's README steps.")
    else:
        print("\n[+] pw.x found on PATH - ready to run")


if __name__ == "__main__":
    main()
BCC_EOF

# ---------------------------------------------------------------------------
# 2. GaN WANNIER: exclude the Ga 3d bands
# ---------------------------------------------------------------------------
cat > scripts/wannier_inputs.py <<'BCC_EOF'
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
        "num_wann": 12,
        "num_bands": 14,
        # Ga 3d sits in the valence with every pslibrary Ga potential; the ten
        # deep, flat d bands are excluded rather than wannierised
        "exclude_bands": "1-10",
        "grid": (6, 6, 4),
        "projections": ["Ga: sp3", "N: sp3"],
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
BCC_EOF

# ---------------------------------------------------------------------------
# 3. COUNTS FROM ELECTRONS MINUS EXCLUDED BANDS
# ---------------------------------------------------------------------------
cat > scripts/set_dis_window.py <<'BCC_EOF'
#!/usr/bin/env python3
"""Set the disentanglement windows from the actual band edges.

    python3 scripts/set_dis_window.py mos2

dis_froz_max and dis_win_max are absolute energies in eV, not offsets. A
value picked by eye will either freeze more bands than there are Wannier
functions (wannier90: "More states in the frozen window than target WFs")
or freeze none and leave the disentanglement unconstrained.

So read the band edges out of the nscf output and place the windows:

    dis_froz_max = HOMO + margin      all occupied bands frozen
    dis_win_max  = LUMO + margin      a few empty bands available

With 13 occupied bands and num_wann = 14, one Wannier function is chosen
from the empty states, which is exactly what an E_p calculation needs.
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

EDGE_LINE = re.compile(
    r"highest occupied, lowest unoccupied level \(ev\):\s*([-\d.]+)\s+([-\d.]+)"
)
ELECTRONS_LINE = re.compile(r"number of electrons\s*=\s*([-\d.]+)")
NBND_LINE = re.compile(r"number of Kohn-Sham states=\s*(\d+)")


def electron_count(text: str) -> tuple[int, int]:
    """(occupied bands, total bands) from the nscf output."""
    e = ELECTRONS_LINE.findall(text)
    n = NBND_LINE.findall(text)
    if not e or not n:
        raise ValueError("could not read the electron or band count from the output")
    occupied = int(round(float(e[-1]) / 2.0))
    return occupied, int(n[-1])


def band_edges(text: str) -> tuple[float, float]:
    matches = EDGE_LINE.findall(text)
    if not matches:
        raise ValueError(
            "no 'highest occupied, lowest unoccupied level' line found.\n"
            "    The nscf output may not have been saved: use 'pw.x < in > out'."
        )
    homo, lumo = matches[-1]
    return float(homo), float(lumo)


def excluded_count(win_text: str) -> int:
    """How many bands the .win's exclude_bands line removes."""
    for line in win_text.splitlines():
        if line.split("=")[0].strip() == "exclude_bands":
            spec = line.split("=", 1)[1].strip()
            total = 0
            for part in spec.split(","):
                part = part.strip()
                if not part:
                    continue
                if "-" in part:
                    lo, hi = part.split("-")
                    total += int(hi) - int(lo) + 1
                else:
                    total += 1
            return total
    return 0


def rewrite_counts(text: str, num_wann: int, num_bands: int) -> str:
    out, seen_wann, seen_bands = [], False, False
    for line in text.splitlines():
        key = line.split("=")[0].strip()
        if key == "num_wann":
            out.append(f"num_wann = {num_wann}")
            seen_wann = True
        elif key == "num_bands":
            out.append(f"num_bands = {num_bands}")
            seen_bands = True
        else:
            out.append(line)
    if not (seen_wann and seen_bands):
        raise ValueError("the .win file has no num_wann / num_bands to replace")
    return "\n".join(out) + "\n"


def rewrite_windows(text: str, froz_max: float, win_max: float) -> str:
    out, seen_froz, seen_win = [], False, False
    for line in text.splitlines():
        key = line.split("=")[0].strip()
        if key == "dis_froz_max":
            out.append(f"dis_froz_max = {froz_max:.2f}")
            seen_froz = True
        elif key == "dis_win_max":
            out.append(f"dis_win_max = {win_max:.2f}")
            seen_win = True
        else:
            out.append(line)
    if not (seen_froz and seen_win):
        raise ValueError("the .win file has no dis_froz_max / dis_win_max to replace")
    return "\n".join(out) + "\n"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("material")
    ap.add_argument("--workdir", default=str(ROOT / "qe" / "wannier"))
    ap.add_argument("--froz-margin", type=float, default=0.05,
                    help="eV above the HOMO, to keep degenerate states inside")
    ap.add_argument("--win-margin", type=float, default=3.0,
                    help="eV above the LUMO")
    ap.add_argument("--extra-conduction", type=int, default=4,
                    help="conduction bands to include beyond the occupied set")
    args = ap.parse_args()

    workdir = Path(args.workdir)
    out_path = workdir / f"{args.material}_nscf.out"
    win_path = workdir / f"{args.material}.win"
    for path in (out_path, win_path):
        if not path.exists():
            print(f"[!] {path} not found")
            return 2

    text = out_path.read_text()
    homo, lumo = band_edges(text)
    occupied, nbnd = electron_count(text)

    win_text = win_path.read_text()
    n_excl = excluded_count(win_text)
    valence = occupied - n_excl
    if valence <= 0:
        raise SystemExit(
            f"[!] excluding {n_excl} of {occupied} occupied bands leaves nothing"
        )
    num_wann = valence + args.extra_conduction
    num_bands = nbnd - n_excl

    froz = homo + args.froz_margin
    win = lumo + args.win_margin

    new_win = rewrite_windows(win_text, froz, win)
    new_win = rewrite_counts(new_win, num_wann, nbnd)
    win_path.write_text(new_win)
    print(f"HOMO {homo:.3f} eV, LUMO {lumo:.3f} eV")
    print(f"dis_froz_max = {froz:.2f}  (all occupied bands frozen)")
    print(f"dis_win_max  = {win:.2f}  ({args.win_margin:.1f} eV above the LUMO)")
    if n_excl:
        print(f"exclude_bands removes {n_excl} deep bands")
    print(f"occupied {occupied}, total {nbnd} -> valence {valence}, "
          f"num_wann {num_wann}, num_bands {num_bands}")
    print(f"\nrewrote {win_path.name}; now rerun: wannier90.x {args.material}")
    print("\nfor compute_ep.py, use:")
    print(f"    --valence {valence - 1} --conduction {valence}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
BCC_EOF

# ---------------------------------------------------------------------------
# 4. SHARED LATTICE DEFINITION
# ---------------------------------------------------------------------------
cat > scripts/sync_kpoints.py <<'BCC_EOF'
#!/usr/bin/env python3
"""Rewrite a .win k-point list to exactly match the k-points QE used.

    python3 scripts/sync_kpoints.py si            # reads si_nscf.out

pw2wannier90 compares its own k-points with the ones in the .nnkp and
refuses anything that differs, even by a reciprocal lattice vector. The two
codes can write the same point as (0.5,-0.5,0.5) or (-0.5,0.5,-0.5) and
neither is wrong, so rather than guess the branch, read what QE actually
used and copy it.

QE prints k in cartesian coordinates in units of 2*pi/alat; wannier90 wants
crystal coordinates. The conversion needs the reciprocal lattice, which is
built here from the same celldm as the pw.x input.
"""

from __future__ import annotations

import argparse
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from bcc import qe  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]

# one definition of the lattice, shared with compute_ep so they cannot drift
from compute_ep import LATTICE  # noqa: E402

K_LINE = re.compile(
    r"k\(\s*\d+\)\s*=\s*\(\s*([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s*\)"
)


def cell_in_alat(ibrav: int, celldm1: float, celldm3: float) -> np.ndarray:
    """Real lattice in units of alat, the way QE prints a(1), a(2), a(3)."""
    return qe.cell_vectors(ibrav, celldm1, celldm3) / celldm1


def reciprocal_rows(cell_alat: np.ndarray) -> np.ndarray:
    """Reciprocal vectors in units of 2*pi/alat, one per row."""
    return np.linalg.inv(cell_alat).T


def parse_kpoints(text: str) -> np.ndarray:
    """Cartesian k-points (2*pi/alat units) from a pw.x output."""
    rows = K_LINE.findall(text)
    if not rows:
        raise ValueError("no k-point lines found in the output")
    return np.array([[float(v) for v in row] for row in rows])


def kpoints_from_xml(path: Path) -> np.ndarray:
    """Cartesian k-points straight out of the QE save directory.

    qe/tmp/<prefix>.save/data-file-schema.xml always exists after the nscf,
    even if the output was never redirected to a file, so this is the
    reliable source.
    """
    root = ET.parse(path).getroot()
    points = []
    for kp in root.iter("k_point"):
        values = (kp.text or "").split()
        if len(values) >= 3:
            points.append([float(v) for v in values[:3]])
    if not points:
        raise ValueError(f"no k_point entries in {path}")
    return np.array(points)


def to_crystal(cart: np.ndarray, cell_alat: np.ndarray) -> np.ndarray:
    return cart @ np.linalg.inv(reciprocal_rows(cell_alat))


def rewrite_win(text: str, crystal: np.ndarray) -> str:
    """Replace the begin/end kpoints block."""
    lines = text.splitlines()
    out, skipping, done = [], False, False
    for line in lines:
        if line.strip().startswith("begin kpoints"):
            out.append("begin kpoints")
            out += [f"  {p[0]:12.8f}  {p[1]:12.8f}  {p[2]:12.8f}" for p in crystal]
            skipping, done = True, True
            continue
        if skipping:
            if line.strip().startswith("end kpoints"):
                out.append("end kpoints")
                skipping = False
            continue
        out.append(line)
    if not done:
        raise ValueError("no 'begin kpoints' block in the .win file")
    return "\n".join(out) + "\n"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("material", choices=sorted(LATTICE))
    ap.add_argument("--workdir", default=str(ROOT / "qe" / "wannier"))
    ap.add_argument("--save-dir", default=str(ROOT / "qe" / "tmp"),
                    help="QE outdir holding <prefix>.save/data-file-schema.xml")
    ap.add_argument("--from-out", action="store_true",
                    help="read <material>_nscf.out instead of the save directory")
    args = ap.parse_args()

    workdir = Path(args.workdir)
    win_path = workdir / f"{args.material}.win"
    if not win_path.exists():
        print(f"[!] {win_path} not found")
        return 2

    spec = LATTICE[args.material]
    cell = cell_in_alat(spec["ibrav"], spec["celldm"][0], spec["celldm"][1])

    out_path = workdir / f"{args.material}_nscf.out"
    xml_path = Path(args.save_dir) / f"{args.material}.save" / "data-file-schema.xml"

    if args.from_out:
        if not out_path.exists():
            print(f"[!] {out_path} not found")
            return 2
        cart = parse_kpoints(out_path.read_text())
        source = out_path.name
    elif xml_path.exists():
        cart = kpoints_from_xml(xml_path)
        source = str(xml_path)
    elif out_path.exists():
        cart = parse_kpoints(out_path.read_text())
        source = out_path.name
    else:
        print("[!] no k-point source found. Looked for:")
        print(f"      {xml_path}")
        print(f"      {out_path}")
        print("    run the nscf first, or pass --save-dir")
        return 2
    crystal = to_crystal(cart, cell)
    win_path.write_text(rewrite_win(win_path.read_text(), crystal))

    print(f"read {len(cart)} k-points from {source}")
    print(f"rewrote the kpoints block in {win_path.name}")
    print(f"first three (crystal): {np.round(crystal[:3], 6).tolist()}")
    print("\nnext: wannier90.x -pp " + args.material)
    return 0


if __name__ == "__main__":
    sys.exit(main())
BCC_EOF

# ---------------------------------------------------------------------------
# 5. TESTS
# ---------------------------------------------------------------------------
cat > tests/test_dis_window.py <<'BCC_EOF'
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import set_dis_window  # noqa: E402


def test_band_edges_are_parsed():
    text = ("some output\n"
            "     highest occupied, lowest unoccupied level (ev):     6.2395    6.9559\n")
    homo, lumo = set_dis_window.band_edges(text)
    assert homo == pytest.approx(6.2395)
    assert lumo == pytest.approx(6.9559)


def test_last_occurrence_wins():
    text = ("highest occupied, lowest unoccupied level (ev):     1.0    2.0\n"
            "highest occupied, lowest unoccupied level (ev):     5.0    5.5\n")
    assert set_dis_window.band_edges(text) == (5.0, 5.5)


def test_missing_line_raises_with_advice():
    with pytest.raises(ValueError, match="pw.x < in > out"):
        set_dis_window.band_edges("no such line here")


def test_windows_are_replaced_in_place():
    win = ("num_wann = 14\ndis_win_max = 40.0\ndis_froz_max = 6.00\n"
           "dis_num_iter = 500\nbegin projections\nMo: sp3d2\nend projections\n")
    out = set_dis_window.rewrite_windows(win, 5.25, 9.0)
    assert "dis_froz_max = 5.25" in out
    assert "dis_win_max = 9.00" in out
    assert "num_wann = 14" in out
    assert "Mo: sp3d2" in out
    assert out.count("dis_froz_max") == 1


def test_missing_keyword_raises():
    with pytest.raises(ValueError):
        set_dis_window.rewrite_windows("num_wann = 4\n", 1.0, 2.0)


def test_electron_count_gives_occupied_bands():
    text = ("     number of electrons       =        16.00\n"
            "     number of Kohn-Sham states=           24\n")
    assert set_dis_window.electron_count(text) == (8, 24)


def test_electron_count_handles_a_semicore_pseudopotential():
    text = ("     number of electrons       =        34.00\n"
            "     number of Kohn-Sham states=           30\n")
    assert set_dis_window.electron_count(text) == (17, 30)


def test_electron_count_raises_without_the_lines():
    with pytest.raises(ValueError):
        set_dis_window.electron_count("nothing here")


def test_counts_are_rewritten():
    win = "num_wann = 12\nnum_bands = 24\nnum_iter = 300\n"
    out = set_dis_window.rewrite_counts(win, 12, 24)
    assert "num_wann = 12" in out and "num_bands = 24" in out
    assert "num_iter = 300" in out


def test_excluded_count_parses_ranges_and_lists():
    assert set_dis_window.excluded_count("num_wann = 12\nexclude_bands = 1-10\n") == 10
    assert set_dis_window.excluded_count("exclude_bands = 1-4,7\n") == 5
    assert set_dis_window.excluded_count("num_wann = 12\n") == 0


def test_gan_windows_account_for_the_excluded_3d_bands():
    """Ga's 3d is in the valence: 18 occupied, 10 excluded, 8 left."""
    text = ("     number of electrons       =        36.00\n"
            "     number of Kohn-Sham states=           24\n"
            "     highest occupied, lowest unoccupied level (ev):     6.0    7.0\n")
    occupied, nbnd = set_dis_window.electron_count(text)
    assert occupied == 18
    win = "num_wann = 12\nexclude_bands = 1-10\nnum_bands = 14\ndis_froz_max = 1.0\ndis_win_max = 2.0\n"
    n_excl = set_dis_window.excluded_count(win)
    assert occupied - n_excl == 8
    assert nbnd - n_excl == 14
BCC_EOF

# ---------------------------------------------------------------------------
# 6. TESTS
# ---------------------------------------------------------------------------
cat > tests/test_wannier.py <<'BCC_EOF'
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from bcc import wannier  # noqa: E402
from bcc.constants import E_CHARGE, HBAR, M_E  # noqa: E402

A = 5.43e-10
CELL = np.array([[A, 0, 0], [0, A, 0], [0, 0, 20e-10]])
T_HOP = 3.0          # eV


def build_chain() -> wannier.WannierHamiltonian:
    """Two-band chain: H(0)=diag(0,2), H(+-1) has off-diagonal hopping t."""
    r = np.array([[0, 0, 0], [1, 0, 0], [-1, 0, 0]])
    h = np.zeros((3, 2, 2), dtype=complex)
    h[0] = np.diag([0.0, 2.0])
    h[1][0, 1] = h[1][1, 0] = T_HOP
    h[2][0, 1] = h[2][1, 0] = T_HOP
    return wannier.WannierHamiltonian(r, h, CELL)


def test_hamiltonian_at_k_matches_the_analytic_dispersion():
    w = build_chain()
    k = np.array([0.125, 0, 0])          # ka = pi/4
    h = wannier.hamiltonian_at_k(w, k)
    expected_coupling = 2 * T_HOP * np.cos(np.pi / 4)
    assert abs(h[0, 1]) == pytest.approx(expected_coupling, rel=1e-12)


def test_velocity_matches_two_t_a_over_hbar():
    w = build_chain()
    k = np.array([0.25, 0, 0])           # ka = pi/2, maximum velocity
    v = wannier.velocity_at_k(w, k)
    expected = 2 * T_HOP * E_CHARGE * A / HBAR
    assert abs(v[0][0, 1]) == pytest.approx(expected, rel=1e-12)


def test_velocity_vanishes_at_the_zone_centre():
    w = build_chain()
    v = wannier.velocity_at_k(w, np.array([0.0, 0.0, 0.0]))
    assert abs(v[0][0, 1]) == pytest.approx(0.0, abs=1e-3)


def test_kane_energy_from_velocity():
    w = build_chain()
    v = wannier.velocity_at_k(w, np.array([0.25, 0, 0]))
    ep = wannier.kane_energy_ev(abs(v[0][0, 1]))
    expected = 2 * M_E * (2 * T_HOP * E_CHARGE * A / HBAR) ** 2 / E_CHARGE
    assert ep == pytest.approx(expected, rel=1e-12)


def test_read_hr_round_trips_a_written_file(tmp_path):
    text = ["synthetic", " 2", " 3", "   1   1   1"]
    entries = [
        (0, 0, 0, 1, 1, 0.0, 0.0), (0, 0, 0, 2, 2, 2.0, 0.0),
        (1, 0, 0, 1, 2, T_HOP, 0.0), (1, 0, 0, 2, 1, T_HOP, 0.0),
        (-1, 0, 0, 1, 2, T_HOP, 0.0), (-1, 0, 0, 2, 1, T_HOP, 0.0),
    ]
    for r1, r2, r3, i, j, re, im in entries:
        text.append(f"  {r1:3d}{r2:3d}{r3:3d}{i:3d}{j:3d}{re:14.8f}{im:14.8f}")
    path = tmp_path / "si_hr.dat"
    path.write_text("\n".join(text) + "\n")

    w = wannier.read_hr(path, CELL)
    assert w.n_wann == 2
    assert w.r_vectors.shape == (3, 3)
    assert w.h_r[0, 1, 1] == pytest.approx(2.0)
    v = wannier.velocity_at_k(w, np.array([0.25, 0, 0]))
    assert abs(v[0][0, 1]) == pytest.approx(2 * T_HOP * E_CHARGE * A / HBAR, rel=1e-12)


def test_ep_at_k_reports_a_positive_gap_for_a_split_pair(tmp_path):
    text = ["synthetic", " 2", " 3", "   1   1   1",
            "    0    0    0    1    1   0.00000000   0.00000000",
            "    0    0    0    2    2   2.00000000   0.00000000",
            "    1    0    0    1    2   0.50000000   0.00000000",
            "    1    0    0    2    1   0.50000000   0.00000000",
            "   -1    0    0    1    2   0.50000000   0.00000000",
            "   -1    0    0    2    1   0.50000000   0.00000000"]
    path = tmp_path / "hr.dat"
    path.write_text("\n".join(text) + "\n")
    w = wannier.read_hr(path, CELL)
    result = wannier.ep_at_k(w, np.array([0.0, 0.0, 0.0]), 0, 1)
    assert result["e_conduction_ev"] > result["e_valence_ev"]
    assert result["ep_ev"] >= 0.0


def _win_cell(path: Path) -> np.ndarray:
    lines = path.read_text().splitlines()
    start = lines.index("begin unit_cell_cart")
    rows = []
    for line in lines[start + 2:]:
        if line.strip().startswith("end unit_cell_cart"):
            break
        rows.append([float(v) for v in line.split()])
    return np.array(rows)


def test_win_cell_matches_the_lattice_used_for_the_velocity(tmp_path, monkeypatch):
    """If these disagree, E_p is computed on the wrong cell."""
    sys.path.insert(0, str(ROOT / "scripts"))
    import compute_ep
    import wannier_inputs

    wannier_inputs.OUT = tmp_path
    monkeypatch.setattr(sys, "argv", ["wannier_inputs.py"])
    wannier_inputs.main()
    for name in wannier_inputs.CASES:
        from_win = _win_cell(tmp_path / f"{name}.win") * 1e-10
        assert np.allclose(from_win, compute_ep.cell_for(name)), name


def test_si_win_cell_is_exactly_half_the_lattice_parameter(tmp_path, monkeypatch):
    """QE reported at(i,j) = -0.5 in alat units; wannier90 checks this exactly."""
    sys.path.insert(0, str(ROOT / "scripts"))
    import wannier_inputs

    wannier_inputs.OUT = tmp_path
    monkeypatch.setattr(sys, "argv", ["wannier_inputs.py"])
    wannier_inputs.main()
    cell = _win_cell(tmp_path / "si.win")
    a = 10.26 * 0.529177210903          # celldm(1) in Angstrom
    assert np.allclose(cell / a, [[-0.5, 0.0, 0.5], [0.0, 0.5, 0.5], [-0.5, 0.5, 0.0]],
                       atol=1e-9)


def test_generated_win_carries_the_cell_and_atoms(tmp_path, monkeypatch):
    import wannier_inputs

    wannier_inputs.OUT = tmp_path
    monkeypatch.setattr(sys, "argv", ["wannier_inputs.py"])
    wannier_inputs.main()
    for name in ("si", "mos2"):
        text = (tmp_path / f"{name}.win").read_text()
        assert "begin unit_cell_cart" in text
        assert "begin atoms_frac" in text
        assert "end kpoints" in text


def test_read_hr_handles_degeneracy_lines_across_multiple_rows(tmp_path):
    """Real _hr.dat files wrap the degeneracies 15 to a line; 20 R points wrap."""
    nrpts = 20
    n_wann = 2
    text = [" written by wannier90", f" {n_wann}", f" {nrpts}"]
    # 20 degeneracies -> two lines (15 + 5)
    text.append("  ".join(["1"] * 15))
    text.append("  ".join(["1"] * 5))
    for r in range(nrpts):
        for i in range(1, n_wann + 1):
            for j in range(1, n_wann + 1):
                re = 1.0 if (i == j and r == 0) else 0.0
                text.append(f"   {r:3d}{0:3d}{0:3d}{i:3d}{j:3d}{re:14.8f}{0.0:14.8f}")
    path = tmp_path / "hr.dat"
    path.write_text("\n".join(text) + "\n")

    w = wannier.read_hr(path, CELL)
    assert w.n_wann == n_wann
    assert w.r_vectors.shape == (nrpts, 3)
    # every R point distinct and seen exactly once
    assert len({tuple(r) for r in w.r_vectors}) == nrpts
    assert w.h_r[0, 0, 0] == pytest.approx(1.0)


def test_projection_count_covers_num_wann():
    sys.path.insert(0, str(ROOT / "scripts"))
    import wannier_inputs as wi

    for name, case in wi.CASES.items():
        n = wi.count_projections(case["projections"], case["atoms_frac"])
        assert n >= case["num_wann"], f"{name}: {n} projections for {case['num_wann']}"


def test_projection_count_counts_per_atom():
    sys.path.insert(0, str(ROOT / "scripts"))
    import wannier_inputs as wi

    atoms = [("S", [0, 0, 0]), ("S", [0, 0, 0.5])]
    assert wi.count_projections(["S: p"], atoms) == 6      # 3 orbitals x 2 atoms
    assert wi.count_projections(["S: sp3"], atoms) == 8


def test_unknown_orbital_set_is_rejected():
    sys.path.insert(0, str(ROOT / "scripts"))
    import wannier_inputs as wi

    with pytest.raises(ValueError):
        wi.count_projections(["Si: q"], [("Si", [0, 0, 0])])


def test_hr_path_resolves_from_the_project_root(tmp_path, monkeypatch):
    sys.path.insert(0, str(ROOT / "scripts"))
    import compute_ep

    fake_root = tmp_path / "proj"
    (fake_root / "qe" / "wannier").mkdir(parents=True)
    target = fake_root / "qe" / "wannier" / "mos2_hr.dat"
    target.write_text("")
    monkeypatch.setattr(compute_ep, "ROOT", fake_root)

    # default lookup finds it under qe/wannier
    assert compute_ep.resolve_hr("mos2", None) == target
    # a path relative to the project root also works from anywhere
    assert compute_ep.resolve_hr("mos2", "qe/wannier/mos2_hr.dat") == target
    # an absolute path is used as given
    assert compute_ep.resolve_hr("mos2", str(target)) == target


def test_hr_path_error_lists_what_was_tried(tmp_path, monkeypatch):
    sys.path.insert(0, str(ROOT / "scripts"))
    import compute_ep

    monkeypatch.setattr(compute_ep, "ROOT", tmp_path)
    with pytest.raises(FileNotFoundError) as exc:
        compute_ep.resolve_hr("mos2", None)
    assert "qe" in str(exc.value)
BCC_EOF

# ---------------------------------------------------------------------------
# 7. TESTS
# ---------------------------------------------------------------------------
cat > tests/test_geometry.py <<'BCC_EOF'
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from bcc import qe  # noqa: E402
import check_geometry  # noqa: E402

BOHR = 0.529177


def test_fcc_cell_reproduces_the_silicon_bond():
    cell = qe.cell_vectors(2, 10.26)
    positions = np.array([[0, 0, 0], [0.25, 0.25, 0.25]]) @ cell
    d, _ = qe.min_interatomic_distance(positions, cell)
    assert d * BOHR == pytest.approx(2.35, abs=0.01)


def test_hexagonal_cell_reproduces_the_mos2_bond():
    cell = qe.cell_vectors(4, 5.972, 6.33)
    positions = np.array([[1 / 3, 2 / 3, 0.5], [2 / 3, 1 / 3, 0.4205],
                          [2 / 3, 1 / 3, 0.5795]]) @ cell
    d, _ = qe.min_interatomic_distance(positions, cell)
    assert d * BOHR == pytest.approx(2.42, abs=0.02)


def test_stacked_sulfur_column_is_caught():
    """The shipped MoS2 input had both S in the Mo column: 1.58 A, not 2.42."""
    cell = qe.cell_vectors(4, 5.972, 6.33)
    positions = np.array([[1 / 3, 2 / 3, 0.5], [1 / 3, 2 / 3, 0.4210],
                          [1 / 3, 2 / 3, 0.5790]]) @ cell
    d, _ = qe.min_interatomic_distance(positions, cell)
    assert d * BOHR < 1.8


def test_generated_inputs_pass_the_check(tmp_path, monkeypatch):
    import qe_inputs

    qe_inputs.OUT = tmp_path
    monkeypatch.setattr(sys, "argv", ["qe_inputs.py"])
    qe_inputs.main()
    for name in ("si_scf.in", "mos2_scf.in"):
        ibrav, a, c_over_a, units, frac = check_geometry.parse((tmp_path / name).read_text())
        cell = qe.cell_vectors(ibrav, a, c_over_a)
        cart = frac @ cell if units == "crystal" else frac * a
        d, _ = qe.min_interatomic_distance(cart, cell)
        assert d * BOHR > 1.8, name


def test_unknown_bravais_type_raises():
    with pytest.raises(ValueError):
        qe.cell_vectors(7, 5.0)
BCC_EOF

# ---------------------------------------------------------------------------
# VERIFY
# ---------------------------------------------------------------------------
PY=python3
[ -x ./.venv/bin/python ] && PY=./.venv/bin/python

printf '\n[*] tests\n'
$PY -m pytest tests -q

printf '\n[*] regenerating GaN inputs\n'
$PY scripts/qe_inputs.py --only gan
$PY scripts/wannier_inputs.py --only gan

printf '\n[*] gan.win header\n'
head -4 qe/wannier/gan.win

printf '\n[*] geometry check\n'
$PY scripts/check_geometry.py qe/gan_scf.in qe/wannier/gan_nscf.in || true

printf '\n[*] git\n'
git init -q 2>/dev/null || true
git add -A
git -c user.email="bcc@localhost" -c user.name="BCC" commit -qm "Stage 5: GaN with the 3d semicore excluded" 2>/dev/null \
  && printf '    committed\n' || printf '    nothing to commit\n'

printf '\n[+] done. next: fetch Ga.pbe-dn-kjpaw_psl.1.0.0.UPF, then run_qe.py gan\n'
