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
