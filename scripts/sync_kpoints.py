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
    # only the k-points inside <ks_energies>: the XML also lists a
    # monkhorst_pack and starting k-points, which would inflate the count
    for ks in root.iter("ks_energies"):
        kp = ks.find("k_point")
        if kp is None or not (kp.text or "").strip():
            continue
        values = kp.text.split()
        if len(values) >= 3:
            points.append([float(v) for v in values[:3]])
    if not points:
        raise ValueError(f"no <ks_energies>/<k_point> entries in {path}")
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


def mp_grid_size(win_text: str) -> int | None:
    """Product of the .win's mp_grid, or None if it has no such line."""
    for line in win_text.splitlines():
        if line.split("=")[0].strip() == "mp_grid":
            values = line.split("=", 1)[1].split()
            product = 1
            for v in values:
                product *= int(v)
            return product
    return None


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
    win_text = win_path.read_text()
    expected = mp_grid_size(win_text)
    if expected is not None and expected != len(cart):
        print(f"[!] the .win declares mp_grid of {expected} points but the save "
              f"directory holds {len(cart)}")
        print("    That usually means the nscf did not finish: check "
              f"{args.material}_nscf.out for 'JOB DONE'")
        return 4

    crystal = to_crystal(cart, cell)
    win_path.write_text(rewrite_win(win_text, crystal))

    print(f"read {len(cart)} k-points from {source}")
    print(f"rewrote the kpoints block in {win_path.name}")
    print(f"first three (crystal): {np.round(crystal[:3], 6).tolist()}")
    print("\nnext: wannier90.x -pp " + args.material)
    return 0


if __name__ == "__main__":
    sys.exit(main())
