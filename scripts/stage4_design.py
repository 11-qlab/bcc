#!/usr/bin/env python3
"""Stage 4: write the experimental design specification.

A prototype needs a cleanroom and a laser. What can be produced here is the
document that tells someone who has them what to build and what to measure.
Every number in it is computed from the screening model, so it stays
consistent with the rest of the project instead of drifting.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from bcc import bands  # noqa: E402
from bcc.constants import C_LIGHT, EPS0, E_CHARGE, H_PLANCK  # noqa: E402
from bcc.materials import by_name  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]


def intensity_from_field(field_vm: float) -> float:
    """Peak intensity of a plane wave, W/m^2."""
    return 0.5 * C_LIGHT * EPS0 * field_vm**2


def laser_requirements(material, spot_um: float) -> dict:
    row = bands.screen(material)
    field = row["field_GV_per_m"] * 1e9
    intensity = intensity_from_field(field)
    radius = spot_um * 1e-6 / 2.0
    area = np.pi * radius**2
    power = intensity * area
    duration = row["t_pi_fs"] * 1e-15
    return {
        "field_GV_per_m": row["field_GV_per_m"],
        "intensity_W_per_m2": intensity,
        "wavelength_nm": H_PLANCK * C_LIGHT / (material.gap_ev * E_CHARGE) * 1e9,
        "spot_um": spot_um,
        "peak_power_W": power,
        "pulse_energy_J": power * duration,
        "pulse_fs": row["t_pi_fs"],
        "cycles": 1.0,
    }


def main() -> None:
    material = by_name("MoS2 monolayer")
    small = laser_requirements(material, 5.0)
    large = laser_requirements(material, 20.0)

    text = f"""# Stage 4 — Integrated prototype: design specification

**Status: specification, not a prototype.** No device was fabricated and no
measurement was made. Every number below is computed by
`scripts/stage4_design.py` from the screening model in `materials.py`, so it
moves with the model rather than drifting from it.

## 1. What is being built

A single field-effect switching element: one monolayer of MoS2, addressed by
a sub-two-cycle optical pulse, read out electrically. The point is not to
build a computer. It is to measure whether one optical pulse can move
population between two band states and whether that state survives long
enough to be read.

## 2. Operating point

| Quantity | Value | Source |
|---|---|---|
| Material | monolayer MoS2 | Stage 2 |
| Band gap | {material.gap_ev:.2f} eV | DFT, this project |
| Wavelength | {small['wavelength_nm']:.0f} nm | hc/E |
| E_p | {material.ep_ev:.2f} eV | Wannier calculation, this project |
| Peak field for a pi-pulse in one cycle | {small['field_GV_per_m']:.2f} GV/m | Kane model |
| Pulse duration | {small['pulse_fs']:.1f} fs | one optical cycle |
| Required coherence | {bands.T2_FRACTION_OF_PULSE * small['pulse_fs']:.2f} fs | Stage 1c scaling |

## 3. Laser requirements

| Quantity | 5 um spot | 20 um spot |
|---|---|---|
| Peak intensity | {small['intensity_W_per_m2']:.2e} W/m^2 | {large['intensity_W_per_m2']:.2e} W/m^2 |
| Peak power | {small['peak_power_W']:.1e} W | {large['peak_power_W']:.1e} W |
| Pulse energy | {small['pulse_energy_J']*1e9:.2f} nJ | {large['pulse_energy_J']*1e9:.2f} nJ |

A commercial amplified Ti:sapphire or Yb-based system with a hollow-core
fibre compressor delivers these energies at 1-10 kHz. The 5 um column is
the one to aim for: {small['pulse_energy_J']*1e9:.1f} nJ at 1 kHz is a
tabletop experiment, not a facility.

The field is the hard part, not the energy. {small['field_GV_per_m']:.1f} GV/m
is close to the damage threshold of most dielectrics, so the sample sits on
a substrate chosen for high damage threshold (sapphire or diamond), not on
silicon.

## 4. Sample

- Monolayer MoS2 grown by CVD on sapphire, transferred onto a patterned
  electrode pair with a 200-500 nm channel.
- Encapsulated in hBN to protect against oxidation and to reduce the
  substrate-induced disorder that broadens the exciton line.
- Electrodes: Ti/Au, 100 nm, with a gap small enough that the RC time
  constant is below 100 fs. That is the readout bottleneck, not the switch.

## 5. Measurement protocol

1. **Static characterisation.** Photoluminescence and Raman to confirm
   monolayer, plus a transfer-length measurement for contact resistance.
2. **Pump-probe.** Pump at {small['wavelength_nm']:.0f} nm, probe the
   differential transmission at a variable delay. The signal should rise
   within one optical cycle and decay on the coherence time measured in
   Stage 1c.
3. **Field-resolved readout.** If an attosecond streaking setup is
   available, resolve the dipole oscillation directly and check the
   1.16 PHz-class dynamics reported for GaN.
4. **Electrical readout.** Bias the channel and measure the photocurrent
   against delay. This is the number that matters: an optical switch with
   no electrical output is not a logic element.

## 6. What would count as success

Falsifiable, in order of difficulty:

- **A.** A pump-induced transmission change that appears within 3 fs and
  is absent when the pump is detuned by 0.2 eV. Shows the response is
  field-driven, not thermal.
- **B.** The same measurement at two pump polarisations, with the expected
  anisotropy from the K-valley selection rules.
- **C.** An electrical readout of the switched state that persists longer
  than the pulse.
- **D.** Cycling: 10^6 pulses with no degradation in the signal. This is
  the criterion most likely to fail, and the one that decides whether the
  approach is a technology or a curiosity.

## 7. Known risks

- **Damage.** {small['field_GV_per_m']:.1f} GV/m is at or beyond the
  dielectric breakdown field of most thin films. Risk of ablating the
  sample before measuring it.
- **Thermal signal.** Absorption heats the monolayer; a thermal
  transmission change looks like a switching signal at low time
  resolution. Risk A above is designed to rule this out.
- **Exciton shift.** The model uses the DFT gap; the optical gap is
  several hundred meV lower because of exciton binding. The pump
  wavelength must be tuned to the optical gap, not the DFT one.
- **Readout speed.** The RC constant of any practical electrode pair is
  hundreds of femtoseconds, an order of magnitude slower than the switch.
  The device will be readout-limited, not switch-limited.

## 8. What this stage cannot tell you

Whether the energy argument closes. The wall-plug column in Stage 2 says
every candidate is 2-5x worse than 7 nm CMOS on total energy, and no
single-device measurement changes that. A prototype measures speed and
fidelity; it does not fix the laser efficiency, which is the actual
obstacle.
"""

    out = ROOT / "docs" / "stage4-design.md"
    out.write_text(text)
    print(f"wrote {out} ({len(text.splitlines())} lines)")
    print(f"  wavelength {small['wavelength_nm']:.0f} nm, "
          f"field {small['field_GV_per_m']:.2f} GV/m, "
          f"pulse energy {small['pulse_energy_J']*1e9:.2f} nJ at 5 um spot")


if __name__ == "__main__":
    main()
