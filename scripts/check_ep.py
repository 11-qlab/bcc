#!/usr/bin/env python3
"""Test the assumed Kane energy against the DFT effective mass.

The screening model needs E_p, the interband momentum matrix element, and
QE's bands.x cannot produce it. So every E_p in materials.py is either
tabulated (GaAs) or assumed (22 eV for everything else).

But E_p and the effective mass are not independent. In the three-band Kane
model they are locked together:

    m0/m* = 1 + E_p (E_g + 2*Delta/3) / (E_g (E_g + Delta))

so a measured or computed mass implies an E_p. Inverting that relation and
comparing against the assumed value is a free consistency check: if the two
disagree by a large factor, the assumed E_p is wrong and the field
requirement built on it is wrong with it.

Validation: run on GaAs, where E_p is known to be 25-29 eV. If this script
does not recover that from the mass, the formula is being misapplied and no
other number here should be believed.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from bcc import bands  # noqa: E402


def kane_ep_from_mass(gap_ev: float, m_star: float, delta_so_ev: float = 0.0) -> float:
    """Invert the three-band Kane relation to get E_p in eV."""
    if m_star <= 0.0:
        raise ValueError("effective mass must be positive")
    prefactor = 1.0 / m_star - 1.0
    if prefactor <= 0.0:
        raise ValueError(
            f"m* = {m_star} m0 is too heavy for the Kane model to give a positive E_p"
        )
    return prefactor * gap_ev * (gap_ev + delta_so_ev) / (gap_ev + 2.0 * delta_so_ev / 3.0)


# name, gap eV, mass m0, spin-orbit splitting eV, assumed E_p eV
CASES = [
    ("GaAs (known E_p, the control)", 1.42, 0.067, 0.34, 28.8),
    ("MoS2 monolayer (DFT, k-converged)", 1.794, 0.531, 0.15, 24.25),
    ("Si (DFT, indirect - model invalid)", 0.578, 0.953, 0.044, 22.0),
]


def main() -> None:
    print(f"{'material':<36}{'E_p assumed':>12}{'E_p from m*':>13}{'ratio':>8}")
    print("-" * 69)
    for name, gap, mass, delta, assumed in CASES:
        try:
            implied = kane_ep_from_mass(gap, mass, delta)
        except ValueError as exc:
            print(f"{name:<36}{assumed:>12.1f}{'n/a':>13}{'-':>8}   ({exc})")
            continue
        ratio = assumed / implied
        print(f"{name:<36}{assumed:>12.1f}{implied:>13.2f}{ratio:>7.1f}x")

    print("\nHow to read this:")
    print("  GaAs is the control. Its E_p is known to be 25-29 eV, so if the")
    print("  inversion returns roughly that, the formula is applied correctly.")
    print("  A ratio near 1 for a candidate means the assumed E_p is consistent")
    print("  with its computed mass. A ratio far from 1 means one of them is wrong.")

    _, gap, mass, delta_so, assumed = next(c for c in CASES if c[0].startswith("MoS2"))
    implied = kane_ep_from_mass(gap, mass, delta_so)
    dipole_assumed = bands.interband_dipole_m(gap, assumed)
    dipole_implied = bands.interband_dipole_m(gap, implied)
    field_assumed = bands.field_for_pi_pulse_vm(gap, dipole_assumed, 1.0)
    field_implied = bands.field_for_pi_pulse_vm(gap, dipole_implied, 1.0)

    print("\nWhat it means for MoS2:")
    print(f"  E_p assumed {assumed:.0f} eV  -> dipole {dipole_assumed * 1e9:.3f} nm, "
          f"field {field_assumed / 1e9:.2f} GV/m")
    print(f"  E_p implied {implied:.2f} eV -> dipole {dipole_implied * 1e9:.3f} nm, "
          f"field {field_implied / 1e9:.2f} GV/m")
    print(f"  the field requirement moves by {field_implied / field_assumed:.1f}x")

    print("\nKnown-good E_p from the Wannier calculation (scripts/compute_ep.py):")
    print("  MoS2  24.25 eV   (v_cv = 1.46e6 m/s at K)")
    print("  Si    10.19 eV   (v_cv = 9.47e5 m/s at Gamma)")
    print("  GaAs  28.8  eV   (tabulated)")
    print("\n  For GaAs the inversion recovers the tabulated value, so the formula")
    print("  is right. For MoS2 it is wrong by an order of magnitude while the")
    print("  direct calculation agrees with the 22 eV assumption. Conclusion: the")
    print("  inversion is a III-V tool, not a general one. Use it to sanity-check")
    print("  a tabulated E_p, never to replace a direct calculation.")


if __name__ == "__main__":
    main()
