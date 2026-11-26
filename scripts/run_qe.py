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

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from bcc import qe  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]

CASES = {
    "si": {"prefix": "si", "lattice_angstrom": 5.43, "occupied": 4},
    "mos2": {"prefix": "mos2", "lattice_angstrom": 3.16, "occupied": 13},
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
