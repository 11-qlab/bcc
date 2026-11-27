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

from sync_kpoints import mp_grid_size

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


def bands_in_eig(path: Path, n_kpoints: int) -> int | None:
    """How many bands per k-point the .eig actually holds.

    pw2wannier90 writes one line per (band, k) with the energies in column 3,
    so the band count is rows / k-points. Counting distinct values in a column
    is unreliable: the column order is not documented consistently, and
    getting it backwards turns 14 bands into 144.

    `n_kpoints` comes from the .win's mp_grid, which is the number wannier90
    will check against.
    """
    if not path.exists() or n_kpoints <= 0:
        return None
    rows = [l for l in path.read_text().splitlines() if l.strip()]
    if not rows or len(rows) % n_kpoints:
        return None
    return len(rows) // n_kpoints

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
    kpoints = mp_grid_size(win_text) or 0
    valence = occupied - n_excl
    if valence <= 0:
        raise SystemExit(
            f"[!] excluding {n_excl} of {occupied} occupied bands leaves nothing"
        )
    num_wann = valence + args.extra_conduction
    # num_bands must match the band count in .eig, which is nbnd before
    # exclusion - wannier90 applies exclude_bands itself
    # pw2wannier90 honours exclude_bands and writes only the surviving bands
    # to .eig, so num_bands is nbnd minus the excluded set
    num_bands = nbnd - n_excl
    from_eig = bands_in_eig(workdir / f"{args.material}.eig", kpoints)
    if from_eig is not None and from_eig != num_bands:
        print(f"num_bands: {num_bands} computed, {from_eig} in the .eig - using the .eig")
        num_bands = from_eig

    froz = homo + args.froz_margin
    win = lumo + args.win_margin

    new_win = rewrite_windows(win_text, froz, win)
    new_win = rewrite_counts(new_win, num_wann, num_bands)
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
