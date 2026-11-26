#!/usr/bin/env python3
"""Converge the band-edge effective mass against k-point density.

    python3 scripts/converge_mass.py mos2 --points 8,16,32,64

The screening model's E_p inversion is only as good as the mass it starts
from, and a mass fitted to 20 points spread over a whole Brillouin-zone
path is a coarse object. This samples a short segment centred on the band
edge with increasing density and reports the mass at each density.

What you want to see is the mass settling to a constant as the spacing
shrinks. If it keeps drifting, the fit window is measuring the grid, not
the band.

Requires the SCF density from scripts/run_qe.py to already exist in qe/tmp.
"""

from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from bcc import qe  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]

CASES = {
    "si": {"prefix": "si", "lattice_angstrom": 5.43, "occupied": 4,
           "edge": [0.0, 0.0, 0.0]},                      # placeholder, set below
    "mos2": {"prefix": "mos2", "lattice_angstrom": 3.16, "occupied": 13,
             "edge": [1.0 / 3.0, 1.0 / 3.0, 0.0]},        # K point
}

# silicon's conduction minimum sits near 0.85 along Gamma-X
CASES["si"]["edge"] = [0.85, 0.85, 0.0]


def local_path(edge: list[float], delta: float, n_points: int) -> np.ndarray:
    """n_points spanning edge*(1-delta) to edge*(1+delta), in crystal units."""
    centre = np.array(edge, dtype=float)
    start, end = centre * (1.0 - delta), centre * (1.0 + delta)
    return np.array([start + (end - start) * t for t in np.linspace(0.0, 1.0, n_points)])


def bands_input(base: str, points: np.ndarray) -> str:
    """Replace the K_POINTS block with an explicit list of k points."""
    lines = base.splitlines()
    out, skipping = [], False
    for line in lines:
        if line.strip().startswith("K_POINTS"):
            out.append("K_POINTS crystal")
            out.append(str(len(points)))
            for p in points:
                out.append(f"  {p[0]:.6f} {p[1]:.6f} {p[2]:.6f} 1.0")
            skipping = True
            continue
        if skipping:
            # drop the old block: counts line plus one line per vertex
            if line.strip() == "":
                skipping = False
                out.append(line)
            continue
        out.append(line)
    return "\n".join(out) + "\n"


def run_density(case: dict, workdir: Path, delta: float, n_points: int, keep: bool) -> dict:
    prefix = case["prefix"]
    base = (workdir / f"{prefix}_bands.in").read_text()
    points = local_path(case["edge"], delta, n_points)

    tag = f"conv{n_points}"
    band_in = workdir / f"{prefix}_{tag}.in"
    band_in.write_text(bands_input(base, points))

    pp_in = workdir / f"{prefix}_{tag}_pp.in"
    pp_in.write_text(
        "&BANDS\n"
        f"  prefix = '{prefix}'\n"
        "  outdir = './tmp'\n"
        f"  filband = '{prefix}_{tag}.bands.dat'\n"
        "  lsym = .false.\n/\n"
    )

    with band_in.open() as fin, (workdir / f"{prefix}_{tag}.out").open("w") as fout:
        subprocess.run(["pw.x"], stdin=fin, stdout=fout, stderr=subprocess.STDOUT, cwd=workdir)
    with pp_in.open() as fin, (workdir / f"{prefix}_{tag}_pp.out").open("w") as fout:
        subprocess.run(["bands.x"], stdin=fin, stdout=fout, stderr=subprocess.STDOUT, cwd=workdir)

    gnu = workdir / f"{prefix}_{tag}.bands.dat.gnu"
    if not gnu.exists():
        raise RuntimeError(f"bands.x did not produce {gnu.name}")

    bands = qe.read_gnu(gnu)
    k_scale = qe.k_scale_from_lattice(case["lattice_angstrom"] * 1e-10)
    conduction = bands[case["occupied"]]
    index = int(np.argmin(conduction[:, 1]))
    mass = qe.effective_mass(conduction, index, k_scale)

    spacing_nm = abs(conduction[1, 0] - conduction[0, 0]) * k_scale / 1e9

    if not keep:
        for p in (band_in, pp_in, gnu, workdir / f"{prefix}_{tag}.bands.dat"):
            if p.exists():
                p.unlink()

    return {"points": n_points, "spacing_per_nm": spacing_nm, "mass": mass}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("material", choices=sorted(CASES))
    ap.add_argument("--points", default="8,16,32,64")
    ap.add_argument("--delta", type=float, default=0.05,
                    help="half-width of the sampled segment, as a fraction of |k_edge|")
    ap.add_argument("--workdir", default=str(ROOT / "qe"))
    ap.add_argument("--keep", action="store_true")
    ap.add_argument("--occupied", type=int, default=None,
                    help="override the occupied-band count")
    args = ap.parse_args()

    for tool in ("pw.x", "bands.x"):
        if shutil.which(tool) is None:
            print(f"[!] {tool} not on PATH")
            return 2

    case = dict(CASES[args.material])
    if args.occupied:
        case["occupied"] = args.occupied
    workdir = Path(args.workdir)
    if not (workdir / "tmp").is_dir():
        print("[!] no qe/tmp - run scripts/run_qe.py first so the SCF density exists")
        return 3

    densities = [int(n) for n in args.points.split(",") if n.strip()]
    rows = []
    print(f"{'points':>7}{'dk (1/nm)':>12}{'m* (m0)':>10}{'change':>9}")
    print("-" * 38)
    previous = None
    for n in densities:
        try:
            row = run_density(case, workdir, args.delta, n, args.keep)
        except RuntimeError as exc:
            print(f"{n:>7}  {exc}")
            return 4
        change = "-" if previous is None else f"{100 * (row['mass'] / previous - 1):+.1f}%"
        print(f"{n:>7}{row['spacing_per_nm']:>12.4f}{row['mass']:>10.4f}{change:>9}")
        previous = row["mass"]
        rows.append(row)

    out = ROOT / "results" / f"converge_{args.material}.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps({"material": args.material, "delta": args.delta, "rows": rows},
                              indent=2))

    drift = abs(rows[-1]["mass"] - rows[-2]["mass"]) if len(rows) > 1 else float("inf")
    if drift < 0.02:
        print(f"\n[+] mass converged: {rows[-1]['mass']:.3f} m0 (last step moved {drift:.3f})")
    else:
        print(f"\n[!] still moving: last step changed the mass by {drift:.3f} m0")
        print("    increase --points before trusting the E_p inversion")
    print(f"written -> {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
