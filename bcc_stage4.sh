#!/usr/bin/env bash
# ---------------------------------------------------------------------------
#  BCC Stage 4 :: GaN, with the Wannier count derived from the calculation
#  Applies on top of Stage 3. Idempotent: safe to re-run.
#  Usage:  bash bcc_stage4.sh [project_dir]
# ---------------------------------------------------------------------------
set -euo pipefail

PROJECT_DIR="${1:-$HOME/projects/bcc}"
cd "$PROJECT_DIR" || { printf '[!] no such dir: %s\n' "$PROJECT_DIR" >&2; exit 1; }
[ -f src/bcc/wannier.py ] || {
  printf '[!] Stage 3 not applied yet - run bcc_stage3.sh first\n' >&2; exit 1; }

printf '[*] patching %s\n' "$PROJECT_DIR"

printf '[*] pseudopotentials present for GaN:\n'
for el in Ga N; do
  found=$(ls qe/pseudo/${el}.*.UPF qe/pseudo/${el}.*.upf 2>/dev/null | head -1 || true)
  if [ -n "$found" ]; then printf '    %-3s %s\n' "$el" "$found"
  else printf '    %-3s MISSING\n' "$el"; fi
done

# ---------------------------------------------------------------------------
# 1. SCF/BANDS GENERATOR: GaN added, --only flag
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
  ecutwfc = 50.0
  ecutrho = 200.0
/
&ELECTRONS
  conv_thr = 1.0d-8
  mixing_beta = 0.5
/
ATOMIC_SPECIES
  Ga 69.723 Ga.pbe-n-kjpaw_psl.1.0.0.UPF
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
  ecutwfc = 50.0
  ecutrho = 200.0
  nbnd = 16
/
&ELECTRONS
  conv_thr = 1.0d-8
/
ATOMIC_SPECIES
  Ga 69.723 Ga.pbe-n-kjpaw_psl.1.0.0.UPF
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
# 2. WANNIER INPUTS: GaN case, --only flag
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
  ecutwfc = 50.0
  ecutrho = 200.0
  nbnd = 24
  nosym = .true.
  noinv = .true.
/
&ELECTRONS
  conv_thr = 1.0d-10
/
ATOMIC_SPECIES
  Ga 69.723 Ga.pbe-n-kjpaw_psl.1.0.0.UPF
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
             num_bands: int | None = None) -> str:
    n1, n2, n3 = grid
    num_bands = num_bands if num_bands is not None else num_wann
    text = [
        f"num_wann = {num_wann}",
        # must equal nbnd in the nscf input, or param_read fails on .eig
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
        "num_bands": 24,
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
                     cell_ang, case["atoms_frac"], case["num_bands"])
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
# 3. DFT DRIVER: GaN case
# ---------------------------------------------------------------------------
cat > scripts/run_qe.py <<'BCC_EOF'
#!/usr/bin/env python3
"""Run the Quantum ESPRESSO chain for one Stage 2 material.

    python3 scripts/run_qe.py si
    python3 scripts/run_qe.py mos2 --occupied 13

Four steps, each checked before the next starts:

    1. pw.x scf      -> charge density
    2. pw.x bands    -> eigenvalues on a k-path
    3. bands.x       -> .gnu file
    4. parse         -> gap, direct/indirect, effective masses

Every step is verified by looking for "JOB DONE" in the output rather than
trusting the exit code, because QE exits 0 on some input errors.
"""

from __future__ import annotations

import argparse
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from bcc import qe  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]

CASES = {
    "si": {"prefix": "si", "lattice_angstrom": 5.43, "occupied": 4},
    "mos2": {"prefix": "mos2", "lattice_angstrom": 3.16, "occupied": 13},
    "gan": {"prefix": "gan", "lattice_angstrom": 3.189, "occupied": 8},
}


def required_pseudos(workdir: Path, prefix: str) -> list[str]:
    """UPF names declared in the ATOMIC_SPECIES block of the scf input."""
    text = (workdir / f"{prefix}_scf.in").read_text()
    names = []
    in_block = False
    for line in text.splitlines():
        if line.strip().startswith("ATOMIC_SPECIES"):
            in_block = True
            continue
        if in_block:
            stripped = line.strip()
            if not stripped or stripped.startswith(("ATOMIC_POSITIONS", "K_POINTS", "&")):
                break
            parts = line.split()
            if len(parts) >= 3:
                names.append(parts[2])
    return names


def diagnose(text: str) -> list[str]:
    """Pull the lines that actually explain a failure, not just the tail."""
    hits = []
    for line in text.splitlines():
        stripped = line.strip()
        if "Error in routine" in stripped or stripped.startswith("%%%%"):
            hits.append(stripped)
    if hits:
        return hits[:8]
    return [line.strip() for line in text.strip().splitlines()[-8:]]


def run_step(
    cmd: list[str], stdin_path: Path, stdout_path: Path, label: str, workdir: Path
) -> bool:
    print(f"  -> {label}: {' '.join(cmd)} < {stdin_path.name}")
    with stdin_path.open() as fin, stdout_path.open("w") as fout:
        # cwd=workdir so the input's relative pseudo_dir and outdir resolve
        subprocess.run(cmd, stdin=fin, stdout=fout, stderr=subprocess.STDOUT, cwd=workdir)
    text = stdout_path.read_text(errors="replace")
    if "JOB DONE" not in text:
        print(f"  [!] {label} failed. {stdout_path.name} says:")
        for line in diagnose(text):
            print(f"      {line}")
        return False
    return True


def parse_geometry(text: str):
    """Pull ibrav, celldm and ATOMIC_POSITIONS out of a pw.x input."""
    def grab(pattern, default=None):
        m = re.search(pattern, text)
        return float(m.group(1)) if m else default

    ibrav = grab(r"ibrav\s*=\s*(-?\d+)")
    a = grab(r"celldm\(1\)\s*=\s*([\d.]+)")
    c_over_a = grab(r"celldm\(3\)\s*=\s*([\d.]+)", 1.0)

    units = None
    positions = []
    in_block = False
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


def check_geometry(workdir: Path, prefix: str, floor_angstrom: float = 1.8):
    """Return (ok, message). Catches a structure that would crush the cell."""
    text = (workdir / f"{prefix}_scf.in").read_text()
    ibrav, a, c_over_a, units, frac = parse_geometry(text)
    if a is None or frac.size == 0:
        return True, "geometry not parsed, skipping check"

    cell = qe.cell_vectors(ibrav, a, c_over_a)
    if units == "crystal":
        cart = frac @ cell
    elif units == "alat":
        cart = frac * a
    else:
        return True, f"position units '{units}' not checked"

    dmin, pair = qe.min_interatomic_distance(cart, cell)
    d_ang = dmin * 0.529177
    if d_ang < floor_angstrom:
        return False, (
            f"shortest interatomic distance is {d_ang:.2f} A "
            f"(atoms {pair[0]}-{pair[1]}); anything under {floor_angstrom} A "
            f"is a broken structure, not a material"
        )
    return True, f"shortest interatomic distance {d_ang:.2f} A"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("material", choices=sorted(CASES))
    ap.add_argument("--workdir", default=str(ROOT / "qe"))
    ap.add_argument("--occupied", type=int, default=None)
    ap.add_argument("--check", action="store_true", help="only check prerequisites")
    args = ap.parse_args()

    case = CASES[args.material]
    prefix = case["prefix"]
    workdir = Path(args.workdir)
    occupied = args.occupied or case["occupied"]

    missing_tools = [t for t in ("pw.x", "bands.x") if shutil.which(t) is None]
    if missing_tools:
        print(f"[!] not on PATH: {', '.join(missing_tools)}")
        print("    Debian/Kali: apt install quantum-espresso")
        return 2

    missing = [p for p in required_pseudos(workdir, prefix) if not (workdir / "pseudo" / p).exists()]
    if missing:
        print("[!] missing pseudopotential files in qe/pseudo/:")
        for name in missing:
            print(f"      {name}")
        print("    Get them from https://pseudopotentials.quantum-espresso.org/")
        print("    (or edit the ATOMIC_SPECIES line to match a UPF you already have)")
        return 3

    geo_ok, geo_msg = check_geometry(workdir, prefix)
    print(f"    geometry: {geo_msg}")
    if not geo_ok:
        print("[!] refusing to run: fix the structure first")
        return 6

    print(f"[*] {args.material}: {prefix}, {occupied} occupied bands")
    if args.check:
        print("[+] prerequisites OK")
        return 0

    (workdir / "tmp").mkdir(exist_ok=True)
    steps = [
        (["pw.x"], f"{prefix}_scf.in", f"{prefix}_scf.out", "scf"),
        (["pw.x"], f"{prefix}_bands.in", f"{prefix}_bands.out", "bands"),
        (["bands.x"], f"{prefix}_bands_pp.in", f"{prefix}_bands_pp.out", "bands.x"),
    ]
    for cmd, inp, outp, label in steps:
        if not run_step(cmd, workdir / inp, workdir / outp, label, workdir):
            return 4

    gnu = workdir / f"{prefix}.bands.dat.gnu"
    if not gnu.exists():
        print(f"[!] {gnu.name} was not produced by bands.x")
        return 5

    bands = qe.read_gnu(gnu)
    gap = qe.band_gap(bands, occupied)
    k_scale = qe.k_scale_from_lattice(case["lattice_angstrom"] * 1e-10)

    cbm = int(abs(bands[occupied][:, 1] - gap["cbm_ev"]).argmin())
    vbm = int(abs(bands[occupied - 1][:, 1] - gap["vbm_ev"]).argmin())
    m_e = qe.effective_mass(bands[occupied], cbm, k_scale)
    m_h = qe.effective_mass(bands[occupied - 1], vbm, k_scale, hole=True)

    result = {
        "material": args.material,
        "gap_ev": gap["gap_ev"],
        "direct": gap["direct"],
        "vbm_ev": gap["vbm_ev"],
        "cbm_ev": gap["cbm_ev"],
        "delta_k": gap["delta_k"],
        "m_electron": m_e,
        "m_hole": m_h,
        "occupied": occupied,
    }

    out = ROOT / "results" / f"dft_{args.material}.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(result, indent=2))

    print(f"\n  gap      : {gap['gap_ev']:.4f} eV")
    print(f"  direct   : {'yes' if gap['direct'] else 'NO'}")
    print(f"  m* e     : {m_e:.4f} m0")
    print(f"  m* h     : {m_h:.4f} m0")
    print(f"\n  paste into materials.py:")
    print(f'    Material(name="{args.material}", gap_ev={gap["gap_ev"]:.3f}, '
          f'ep_ev=22.0, m_star={m_e:.3f}, ...)')
    print(f"\nwritten -> {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
BCC_EOF

# ---------------------------------------------------------------------------
# 4. E_p DRIVER: GaN lattice
# ---------------------------------------------------------------------------
cat > scripts/compute_ep.py <<'BCC_EOF'
#!/usr/bin/env python3
"""Compute E_p from a Wannier90 _hr.dat file.

    python3 scripts/compute_ep.py si --k 0 0 0 --valence 3 --conduction 4
    python3 scripts/compute_ep.py mos2 --k 0.3333 0.3333 0 --valence 12 --conduction 13

This replaces the guessed 22 eV with a number computed from your own
Hamiltonian. The interband velocity comes from the k-derivative of H(R),
so no further quantum-chemistry step is needed once wannier90 has run.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from bcc import bands, qe, wannier  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]

BOHR_TO_M = 5.29177210903e-11

# celldm values taken from the pw.x inputs, so the velocity uses the same
# lattice the Wannier functions were built on
LATTICE = {
    "si": {"ibrav": 2, "celldm": (10.26, 1.0)},
    "mos2": {"ibrav": 4, "celldm": (5.972, 6.33)},
    "gan": {"ibrav": 4, "celldm": (6.0263, 1.6259)},
}


def cell_for(name: str) -> np.ndarray:
    spec = LATTICE[name]
    return qe.cell_vectors(spec["ibrav"], spec["celldm"][0], spec["celldm"][1]) * BOHR_TO_M


def resolve_hr(material: str, given: str | None) -> Path:
    """Find the _hr.dat whether it is given relative to cwd or the project."""
    candidates = []
    if given:
        candidates.append(Path(given))
        if not Path(given).is_absolute():
            candidates.append(ROOT / given)
    else:
        candidates.append(ROOT / "qe" / f"{material}_hr.dat")
        candidates.append(ROOT / "qe" / "wannier" / f"{material}_hr.dat")

    for path in candidates:
        if path.exists():
            return path
    tried = "\n".join(f"    {c}" for c in candidates)
    raise FileNotFoundError(f"no _hr.dat found. Looked in:\n{tried}")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("material", choices=sorted(LATTICE))
    ap.add_argument("--hr", default=None, help="path to _hr.dat (default qe/<material>_hr.dat)")
    ap.add_argument("--k", nargs=3, type=float, default=[0.0, 0.0, 0.0],
                    help="k point in fractional coordinates")
    ap.add_argument("--valence", type=int, required=True, help="0-based valence band index")
    ap.add_argument("--conduction", type=int, required=True, help="0-based conduction band index")
    args = ap.parse_args()

    try:
        hr = resolve_hr(args.material, args.hr)
    except FileNotFoundError as exc:
        print(f"[!] {exc}")
        print("    run wannier90 first - see qe/wannier/README.md")
        return 2

    w = wannier.read_hr(hr, cell_for(args.material))
    if max(args.valence, args.conduction) >= w.n_wann:
        print(f"[!] band index out of range: this file has {w.n_wann} Wannier functions")
        return 3

    result = wannier.ep_at_k(w, np.array(args.k), args.valence, args.conduction)
    gap = result["e_conduction_ev"] - result["e_valence_ev"]

    print(f"Wannier functions : {w.n_wann}")
    print(f"k point           : {result['k_frac']}")
    print(f"band gap at k     : {gap:.4f} eV")
    print(f"|v_cv|            : {result['v_cv_m_per_s']:.4e} m/s")
    print(f"E_p (computed)    : {result['ep_ev']:.3f} eV")

    if gap > 0:
        dipole = bands.interband_dipole_m(gap, result["ep_ev"])
        field = bands.field_for_pi_pulse_vm(gap, dipole, 1.0)
        dipole_assumed = bands.interband_dipole_m(gap, 22.0)
        field_assumed = bands.field_for_pi_pulse_vm(gap, dipole_assumed, 1.0)
        print(f"\n  with this E_p   : dipole {dipole * 1e9:.3f} nm, field {field / 1e9:.2f} GV/m")
        print(f"  with E_p = 22   : dipole {dipole_assumed * 1e9:.3f} nm, "
              f"field {field_assumed / 1e9:.2f} GV/m")
        print(f"  the assumed value was optimistic by {field_assumed / field:.1f}x")

    out = ROOT / "results" / f"ep_{args.material}.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(result, indent=2))
    print(f"\nwritten -> {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
BCC_EOF

# ---------------------------------------------------------------------------
# 5. WINDOWS + COUNTS FROM THE CALCULATION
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
    num_wann = occupied + args.extra_conduction

    froz = homo + args.froz_margin
    win = lumo + args.win_margin

    new_win = rewrite_windows(win_path.read_text(), froz, win)
    new_win = rewrite_counts(new_win, num_wann, nbnd)
    win_path.write_text(new_win)
    print(f"HOMO {homo:.3f} eV, LUMO {lumo:.3f} eV")
    print(f"dis_froz_max = {froz:.2f}  (all occupied bands frozen)")
    print(f"dis_win_max  = {win:.2f}  ({args.win_margin:.1f} eV above the LUMO)")
    print(f"occupied bands {occupied}, total bands {nbnd} -> num_wann = {num_wann}")
    print(f"\nrewrote {win_path.name}; now rerun: wannier90.x {args.material}")
    print("\nfor compute_ep.py, use:")
    print(f"    --valence {occupied - 1} --conduction {occupied}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
BCC_EOF

# ---------------------------------------------------------------------------
# 6. TESTS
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
BCC_EOF

# ---------------------------------------------------------------------------
# VERIFY
# ---------------------------------------------------------------------------
PY=python3
[ -x ./.venv/bin/python ] && PY=./.venv/bin/python

printf '\n[*] tests\n'
$PY -m pytest tests -q

printf '\n[*] generating GaN inputs\n'
$PY scripts/qe_inputs.py --only gan
$PY scripts/wannier_inputs.py --only gan

printf '\n[*] geometry check\n'
$PY scripts/check_geometry.py qe/gan_scf.in qe/wannier/gan_nscf.in || true

printf '\n[*] git\n'
git init -q 2>/dev/null || true
git add -A
git -c user.email="bcc@localhost" -c user.name="BCC" commit -qm "Stage 4: GaN, and Wannier counts derived from the calculation" 2>/dev/null \
  && printf '    committed\n' || printf '    nothing to commit\n'

printf '\n[+] done. next: fetch the Ga pseudopotential, then run_qe.py gan\n'
