#!/usr/bin/env python3
"""Stage 3: a physical logic element, simulated.

The roadmap asks for a device with two distinguishable input states, a
controlled transition, a nonlinear response, a reproducible output and
memory. This builds the smallest thing that satisfies all five: a target
two-level system whose transition frequency depends on the state of a
control two-level system, so a fixed-frequency drive flips it only when the
control is set.

That conditional response IS the nonlinearity. It is the mechanism lightwave
logic proposals rely on: the presence of one excitation shifts the energy of
another, and a pulse tuned to the shifted line reads the control state out.

    H = w_A s_z^A / 2 + w_B s_z^B / 2 + chi s_z^A s_z^B / 2
        + Omega cos(w_d t) s_x^B

With the drive at w_B - chi, the target is resonant only when the control is
in |1>: the control's presence shifts the target down onto the drive. The output persists after the pulse, which is the memory element.

Everything here is a closed-system or Lindblad simulation. No device was
fabricated and no measurement was made.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from bcc import open_system  # noqa: E402

# basis: |00>, |01>, |10>, |11>  (control A, target B)
SZ_A = np.diag([1.0, 1.0, -1.0, -1.0]).astype(complex)
SZ_B = np.diag([1.0, -1.0, 1.0, -1.0]).astype(complex)
SX_B = np.zeros((4, 4), dtype=complex)
SX_B[0, 1] = SX_B[1, 0] = SX_B[2, 3] = SX_B[3, 2] = 1.0

W_A = 1.0          # control splitting
W_B = 1.2          # target splitting
CHI = 0.08         # conditional shift
OMEGA = 0.02       # drive amplitude -> pi-pulse in pi/OMEGA


def hamiltonian(t: float, drive_freq: float) -> np.ndarray:
    h0 = (W_A / 2) * SZ_A + (W_B / 2) * SZ_B + (CHI / 2) * (SZ_A @ SZ_B)
    return h0 + OMEGA * np.cos(drive_freq * t) * SX_B


def run_gate(control: int, target: int, t2: float = float("inf"), dt: float = 0.01) -> dict:
    """Apply the conditional pi-pulse and report the target's final state."""
    duration = np.pi / OMEGA
    drive_freq = W_B - CHI

    rho0 = np.zeros((4, 4), dtype=complex)
    rho0[2 * control + target, 2 * control + target] = 1.0

    gamma = 0.0 if np.isinf(t2) else 1.0 / t2
    rho = open_system.propagate(
        rho0, lambda t: hamiltonian(t, drive_freq), duration, dt, gamma
    )
    probs = np.real(np.diag(rho))

    flipped = probs[2 * control + (1 - target)]
    kept = probs[2 * control + target]

    return {
        "control": control,
        "target_in": target,
        "target_out": int(target if kept >= flipped else 1 - target),
        "P_flipped": float(flipped),
        "P_kept": float(kept),
        "fidelity": float(max(flipped, kept)),
        "leakage": float(probs.sum() - kept - flipped),
    }


def truth_table(t2: float = float("inf")) -> list[dict]:
    return [run_gate(c, t) for c in (0, 1) for t in (0, 1)]


def contrast(rows: list[dict]) -> dict:
    """Separation between 'control set' and 'control clear' responses."""
    on = [r["P_flipped"] for r in rows if r["control"] == 1]
    off = [r["P_flipped"] for r in rows if r["control"] == 0]
    return {
        "min_on": float(min(on)),
        "max_off": float(max(off)),
        "contrast": float(min(on) - max(off)),
    }


def main() -> None:
    out = Path(__file__).resolve().parents[1] / "results"
    out.mkdir(exist_ok=True)

    ideal = truth_table()
    lossy = truth_table(t2=200.0)

    print("Stage 3: conditional logic element (simulated)")
    print(f"  control splitting {W_A}, target {W_B}, shift {CHI}, "
          f"drive at {W_B - CHI:.3f}")
    print(f"\n{'A':>2}{'B_in':>6}{'B_out':>7}{'P_flip':>9}{'fidelity':>10}{'leak':>8}")
    print("-" * 42)
    for r in ideal:
        print(f"{r['control']:>2}{r['target_in']:>6}{r['target_out']:>7}"
              f"{r['P_flipped']:>9.4f}{r['fidelity']:>10.4f}{r['leakage']:>8.1e}")

    c = contrast(ideal)
    print(f"\n  on/off contrast: {c['contrast']:.4f} "
          f"(min on {c['min_on']:.4f}, max off {c['max_off']:.4f})")
    print(f"  worst-case fidelity: {min(r['fidelity'] for r in ideal):.4f}")

    print(f"\n  with T2 = 200 a.u.:")
    for r in lossy:
        print(f"    A={r['control']} B={r['target_in']} -> {r['target_out']}  "
              f"fidelity {r['fidelity']:.3f}")

    report = {
        "parameters": {"w_a": W_A, "w_b": W_B, "chi": CHI, "omega": OMEGA},
        "truth_table": ideal,
        "contrast": c,
        "with_dephasing_T2_200": lossy,
        "note": "simulation only; no device fabricated or measured",
    }
    (out / "stage3_logic.json").write_text(json.dumps(report, indent=2))
    print(f"\nwritten -> {out / 'stage3_logic.json'}")


if __name__ == "__main__":
    main()
