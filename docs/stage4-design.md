# Stage 4 — Integrated prototype: design specification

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
| Band gap | 1.80 eV | DFT, this project |
| Wavelength | 689 nm | hc/E |
| E_p | 24.25 eV | Wannier calculation, this project |
| Peak field for a pi-pulse in one cycle | 1.69 GV/m | Kane model |
| Pulse duration | 2.3 fs | one optical cycle |
| Required coherence | 0.39 fs | Stage 1c scaling |

## 3. Laser requirements

| Quantity | 5 um spot | 20 um spot |
|---|---|---|
| Peak intensity | 3.77e+15 W/m^2 | 3.77e+15 W/m^2 |
| Peak power | 7.4e+04 W | 1.2e+06 W |
| Pulse energy | 0.17 nJ | 2.72 nJ |

A commercial amplified Ti:sapphire or Yb-based system with a hollow-core
fibre compressor delivers these energies at 1-10 kHz. The 5 um column is
the one to aim for: 0.2 nJ at 1 kHz is a
tabletop experiment, not a facility.

The field is the hard part, not the energy. 1.7 GV/m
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
2. **Pump-probe.** Pump at 689 nm, probe the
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

- **Damage.** 1.7 GV/m is at or beyond the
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
