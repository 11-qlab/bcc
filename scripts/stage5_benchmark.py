#!/usr/bin/env python3
"""Stage 5: a workload, costed against CMOS.

Stage 5 asks for a comparison on actual workloads. Without a device, the
honest version is a model: take a circuit, count the switching operations,
and price them with the numbers Stages 2 and 3 produced.

Workload: a 4-bit ripple-carry adder.
    - 4 full adders, 9 NAND gates each -> 36 gates
    - one switch operation per gate
    - critical path: the carry ripples through 2 NAND levels per bit,
      plus 1 for the final sum -> 9 gate delays

Reference: 7 nm CMOS, 0.111 fJ per transition and 2.47 ps per inverter.

Every number is modelled from the screening table. Nothing was measured,
and the laser wall-plug factor dominates the result.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from bcc import bands  # noqa: E402
from bcc.materials import MATERIALS  # noqa: E402

BITS = 4
NAND_PER_FULL_ADDER = 9
GATES = BITS * NAND_PER_FULL_ADDER
CRITICAL_PATH = 2 * BITS + 1

CMOS_ENERGY_J = bands.CMOS_7NM_INVERTER_J      # per transition
CMOS_DELAY_S = 2.47e-12                        # 7 nm inverter, PTM/ITRS


def cost(material) -> dict | None:
    row = bands.screen(material)
    if row["verdict"] == "rejected":
        return None

    e_switch = row["energy_aJ"] * 1e-18
    t_switch = row["t_pi_fs"] * 1e-15

    return {
        "material": material.name,
        "gates": GATES,
        "energy_J": GATES * e_switch,
        "energy_wallplug_J": GATES * e_switch / bands.LASER_WALL_PLUG_EFFICIENCY,
        "latency_s": CRITICAL_PATH * t_switch,
        "cmos_energy_J": GATES * CMOS_ENERGY_J,
        "cmos_latency_s": CRITICAL_PATH * CMOS_DELAY_S,
        "energy_ratio": (GATES * CMOS_ENERGY_J) / (GATES * e_switch),
        "energy_ratio_wallplug": (GATES * CMOS_ENERGY_J)
        / (GATES * e_switch / bands.LASER_WALL_PLUG_EFFICIENCY),
        "speedup": (CRITICAL_PATH * CMOS_DELAY_S) / (CRITICAL_PATH * t_switch),
        "manufacturability": material.manufacturability,
    }


def main() -> None:
    out = Path(__file__).resolve().parents[1] / "results"
    out.mkdir(exist_ok=True)

    rows = [r for r in (cost(m) for m in MATERIALS) if r]

    print(f"Workload: {BITS}-bit ripple-carry adder "
          f"({GATES} NAND gates, critical path {CRITICAL_PATH})")
    print(f"Reference: 7 nm CMOS, {CMOS_ENERGY_J*1e15:.3f} fJ per transition, "
          f"{CMOS_DELAY_S*1e12:.2f} ps per gate\n")
    print(f"{'material':<16}{'energy':>11}{'latency':>11}{'vs CMOS E':>11}"
          f"{'with wallplug':>15}{'speedup':>10}")
    print("-" * 74)
    for r in rows:
        print(f"{r['material']:<16}{r['energy_J']*1e18:>9.1f} aJ"
              f"{r['latency_s']*1e15:>9.1f} fs{r['energy_ratio']:>10.0f}x"
              f"{r['energy_ratio_wallplug']:>14.2f}x{r['speedup']:>9.0f}x")

    print(f"\n  CMOS for the same circuit: {rows[0]['cmos_energy_J']*1e15:.2f} fJ, "
          f"{rows[0]['cmos_latency_s']*1e12:.1f} ps")
    print("\n  Read the last two columns together: the switch is 1000x faster and")
    print("  ~400x cheaper in quantum energy, and still 2-5x worse once the laser")
    print("  is plugged in. Speed is real; the energy advantage is not, yet.")

    (out / "stage5_benchmark.json").write_text(json.dumps({"rows": rows}, indent=2))
    print(f"\nwritten -> {out / 'stage5_benchmark.json'}")


if __name__ == "__main__":
    main()
