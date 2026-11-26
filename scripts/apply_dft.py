#!/usr/bin/env python3
"""Feed DFT results back into the Stage 2 screening table.

    python3 scripts/apply_dft.py

Reads every results/dft_*.json written by run_qe.py, pairs it with the
literature entry in materials.py, and reports:

  - the gap from your own calculation against the tabulated one
  - how far apart they are, and whether that is expected
  - what the screening model gives when driven by the DFT gap

A gap difference of 0.3-0.5 eV is normal: PBE underestimates semiconductor
gaps systematically. A difference of more than ~1 eV, or a sign flip on
direct/indirect, means something is wrong with the calculation, not the
functional.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from bcc import bands  # noqa: E402
from bcc.materials import by_name  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"

# how a run_qe.py material key maps onto a materials.py entry
NAME_MAP = {"si": "Silicon", "mos2": "MoS2 monolayer"}

# PBE typically underestimates a semiconductor gap by 30-50%.
EXPECTED_UNDERESTIMATE_EV = 0.8


def load_dft(results_dir: Path = RESULTS) -> list[dict]:
    runs = []
    for path in sorted(results_dir.glob("dft_*.json")):
        record = json.loads(path.read_text())
        record["_file"] = path.name
        runs.append(record)
    return runs


def compare(record: dict) -> dict:
    key = record["material"]
    lit_name = NAME_MAP.get(key, key)
    row = {
        "material": lit_name,
        "file": record["_file"],
        "gap_dft_ev": record["gap_ev"],
        "direct_dft": record["direct"],
        "m_electron_dft": record.get("m_electron"),
        "m_hole_dft": record.get("m_hole"),
    }
    try:
        lit = by_name(lit_name)
    except KeyError:
        row["status"] = "no literature entry"
        return row

    row["gap_lit_ev"] = lit.gap_ev
    row["delta_ev"] = record["gap_ev"] - lit.gap_ev
    row["lit_kind"] = lit.kind

    if record["direct"] != (lit.kind == "direct"):
        row["status"] = "MISMATCH: direct/indirect flipped"
    elif abs(row["delta_ev"]) > EXPECTED_UNDERESTIMATE_EV:
        row["status"] = "CHECK: gap differs by more than a functional explains"
    else:
        row["status"] = "ok"

    if record["direct"] and lit.ep_ev:
        screened = bands.screen(
            type(lit)(
                name=lit.name,
                gap_ev=record["gap_ev"],
                ep_ev=lit.ep_ev,
                m_star=record.get("m_electron") or lit.m_star,
                gap_source="this DFT run",
                ep_source=lit.ep_source,
                kind=lit.kind,
                note=lit.note,
            )
        )
        row["screened_field_GV_per_m"] = screened.get("field_GV_per_m")
        row["screened_energy_aJ"] = screened.get("energy_aJ")
    else:
        row["screened_field_GV_per_m"] = None
        row["screened_energy_aJ"] = None

    return row


def main() -> None:
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--results", default=str(RESULTS))
    args = ap.parse_args()
    results_dir = Path(args.results)

    runs = load_dft(results_dir)
    if not runs:
        print("[!] no results/dft_*.json yet - run scripts/run_qe.py first")
        return

    rows = [compare(r) for r in runs]

    head = (f"{'material':<15}{'Eg lit':>8}{'Eg dft':>8}{'delta':>8}"
            f"{'direct':>8}{'m*_e':>8}{'status':>10}")
    print(head)
    print("-" * len(head))
    for r in rows:
        lit = f"{r.get('gap_lit_ev', float('nan')):.2f}"
        delta = f"{r.get('delta_ev', float('nan')):+.2f}"
        me = r.get("m_electron_dft")
        me_s = f"{me:.2f}" if isinstance(me, float) else "  -"
        print(f"{r['material']:<15}{lit:>8}{r['gap_dft_ev']:>8.2f}{delta:>8}"
              f"{('yes' if r['direct_dft'] else 'no'):>8}{me_s:>8}{r['status'][:10]:>10}")

    flagged = [r for r in rows if r["status"] != "ok"]
    if flagged:
        print("\n[!] review these before using the DFT numbers:")
        for r in flagged:
            print(f"    {r['material']}: {r['status']}")
    else:
        print("\n[+] every DFT gap is consistent with its literature entry")

    out = results_dir / "stage2_with_dft.json"
    out.write_text(json.dumps({"rows": rows}, indent=2))
    print(f"\nwritten -> {out}")


if __name__ == "__main__":
    main()
