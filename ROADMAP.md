# Roadmap

Five stages. Each has an exit criterion that is a measurement, not a feeling.

## Stage 1 — Computational physics  *(implemented)*

Build and validate a solver for electrons driven by optical fields.

- Time-dependent Schrodinger equation (done: `src/bcc/tdse.py`)
- Time-dependent DFT — planned, needs `gpaw` or `octopus`
- Semiconductor Bloch equations — planned
- Maxwell-Schrodinger coupling — planned

**Exit criterion:** propagator reproduces an analytic solution to < 1e-3
relative error with norm conserved to < 1e-6. *Met: 1.3e-7 and 4e-12.*

**Stage 1b (done):** quartic anharmonic trap, `scripts/stage1b_rabi.py`.
Rabi flopping recovered: P1 = 0.986 after a pi-pulse with P2 = 9e-5, where
the harmonic trap gave P1 = 0.27. Detuning by 120 THz drops P1 to 0.012.

**Stage 1c (done):** Lindblad dephasing sweep, `scripts/stage1c_dephasing.py`.
A 9.6 fs pi-pulse keeps P1 >= 0.5 only while T2 >= 1.65 fs, and at T2 = 1 fs
the inversion collapses to 0.38. That is the coherence requirement Stage 2
candidate materials must meet.

## Stage 2 — Candidate materials  *(screening done, DFT pending)*

Two-band Kane screening of GaAs, MoS2, GaN, Si and graphene, compared
against a 7 nm CMOS inverter (0.111 fJ). GaAs needs 0.96 GV/m for a
one-cycle pi-pulse costing 0.23 aJ, 488x below CMOS on quantum cost and
0.49x once a 0.1% wall-plug laser is included. Si and graphene are rejected
on physics (indirect gap, no gap). Quantum ESPRESSO inputs and a band-file
parser are in place; the DFT runs themselves are not yet done.

Screen graphene, TMDCs, topological insulators, silicon and plasmonic
nanostructures on four axes:

| Axis | Metric | Target |
|---|---|---|
| Switching speed | rise time | < 1 optical cycle |
| Energy | eV per switch | < 1 eV (CMOS is ~1e-15 J = 6 keV per switch at scale) |
| Stability | cycles before drift | > 1e12 |
| Manufacturability | process nodes available | existing CMOS or transferable |

**Exit criterion:** two candidates with a defensible energy-per-operation
advantage over CMOS, published as a comparison table with sources.

## Stage 3 — Physical logic element  *(simulated)*

A device with two distinguishable input states, a controlled transition, a
nonlinear response, reproducible output and memory or feedback.

**Done in simulation** (`scripts/stage3_logic.py`): a conditional
controlled-NOT. The control's presence shifts the target's transition by
chi, so a fixed drive at w_B - chi flips it only when the control is set.
Truth table over all four inputs, worst-case fidelity 0.9998, on/off
contrast 0.9998, population conserved to 1e-17.

**Not done:** a truth table measured on hardware.

## Stage 4 — Integrated prototype  *(specified, not built)*

Optical excitation + nanostructure + electrical readout + conventional
control electronics. Requires ultrafast laser and nanofabrication access
(cleanroom, e-beam lithography, THz-TDS or attosecond setup).

**Done:** a design specification, `docs/stage4-design.md`, with laser
requirements computed from the screening model (689 nm, 1.69 GV/m,
0.17 nJ at a 5 um spot), sample stack, measurement protocol, and four
falsifiable success criteria.

**Not done:** the device. This stage cannot be completed without a lab.

## Stage 5 — Demonstrate useful computing

Benchmark against CMOS and photonic alternatives on real workloads.

- operations per second
- energy per operation
- precision (bits)
- error rate
- total system throughput

**Done in model** (`scripts/stage5_benchmark.py`): a 4-bit ripple-carry
adder, 36 NAND gates, critical path 9. MoS2 costs 10.4 aJ and 20.7 fs
against 4.00 fJ and 22.2 ps for 7 nm CMOS — 385x cheaper in quantum energy
and 1075x faster, but 0.38x once the 0.1% laser wall-plug is included.

**Not done:** a measurement. The energy conclusion is modelled, not observed.
