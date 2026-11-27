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
  nbnd = 24
/
&ELECTRONS
  conv_thr = 1.0d-8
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
