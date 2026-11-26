# Stage 2 notes

## What Stage 2 has to decide

Stage 1 ended with a working two-level switch and a coherence requirement.
Stage 2 asks whether any real material can supply the coupling that Stage 1
assumed, and what it costs.

The chain is short:

    band gap  ->  interband dipole  ->  Rabi frequency  ->  pi-pulse time
              ->  energy per switch  ->  coherence time needed

Everything comes from the Kane parameter E_p, which fixes the interband
momentum matrix element:

    E_p = 2 |p_cv|^2 / m0
    r_cv = hbar p_cv / (m0 E_g)
    Omega = e E r_cv / hbar
    pi-pulse: Omega t = pi

## Results (one optical cycle per switch)

| Material | Eg (eV) | r_cv (nm) | Field (GV/m) | t_pi (fs) | E_sw (aJ) | vs CMOS | vs CMOS wall-plug | T2 needed (fs) |
|---|---|---|---|---|---|---|---|---|
| GaAs | 1.42 | 0.738 | 0.96 | 2.91 | 0.23 | 488x | 0.49x | 0.50 |
| MoS2 | 1.80 | 0.509 | 1.77 | 2.30 | 0.29 | 385x | 0.38x | 0.39 |
| GaN | 3.35 | 0.273 | 6.13 | 1.23 | 0.54 | 207x | 0.21x | 0.21 |
| Si | 1.12 | - | - | - | - | rejected: indirect gap | | |
| Graphene | 0.00 | - | - | - | - | rejected: no gap | | |

Reference: 7 nm CMOS inverter, 0.111 fJ per transition; Landauer at 300 K,
2.87 zJ.

## The two honest columns

**vs CMOS** compares one photon (E_g) with 0.111 fJ and looks like a 200-500x
win. That comparison is real but incomplete: it counts the quantum cost of
the transition and ignores how the light is made.

**vs CMOS wall-plug** divides by the efficiency of a femtosecond laser,
assumed 0.1%. Every candidate now loses to CMOS by 2-5x. That is the actual
state of the art, and it is the number a funder will ask about. Closing that
gap needs either a much more efficient pump or a mechanism that does not
need an amplified laser at all.

## GaN is the only material with a real measurement

Sommer et al. (Nature Physics 2016) drove GaN at 1.16 PHz with 860 as dipole
oscillations and measured a coherence decay of about 7 fs. The model here
asks for 0.21 fs of coherence for a one-cycle pi-pulse, so the measured
material exceeds the requirement by a factor of 30. That is the single most
encouraging number in the project, and it is experimental, not modelled.

## Why silicon and graphene are rejected

Silicon's 1.12 eV gap is indirect. The band-edge transition has no direct
dipole matrix element, so a field-driven two-level switch cannot use it.
That is a physics rejection, not a modelling limitation.

Graphene has no gap at all, so there is no two-level system to switch.
Lightwave switching in graphene works through intraband tunnelling, which is
a different mechanism and outside this model.

## The DFT layer

Quantum ESPRESSO gives the gap and the effective mass from first principles:

    pw.x < si_scf.in   ->  density
    pw.x < si_bands.in ->  eigenvalues along a k-path
    bands.x            ->  si.bands.dat.gnu
    python3 scripts/qe_bands.py si.bands.dat.gnu --occupied 4 --lattice 5.43

`src/bcc/qe.py` parses that file, finds the gap, decides direct or indirect,
and fits effective masses at both band edges. It is tested against synthetic
bands with a known gap and a known mass of 0.5 m0, recovered to 1e-3.

What it cannot give you is E_p. The Kane parameter needs the momentum matrix
element, which QE's `bands.x` does not print. Options, in increasing effort:
take a tabulated E_p (fine for III-V), compute it with `pw2wannier90` or a
k.p fit, or run a real-time TDDFT code instead.

## Limits

- Two-band, single-particle, T = 0. No excitons. For MoS2 the optical gap is
  several hundred meV below the DFT gap, which shifts every number.
- E_p is measured for GaAs, assumed 22 eV for MoS2 and GaN. The assumption is
  stated in `materials.py` next to the value.
- One photon per switch is the floor, not an achievable engineering number.
- The coherence requirement inherits Stage 1c's empirical 0.17 factor.
- The QE inputs have never been run. They are written to the documented
  format but the lattice constants and cutoffs must be checked against the
  pseudopotential library before any output is trusted.

## Running the chain

`scripts/run_qe.py` drives the four steps and refuses to start if a
pseudopotential is missing:

    python3 scripts/run_qe.py si --check      # prerequisites only
    python3 scripts/run_qe.py si              # scf, bands, bands.x, parse

Each step is checked for "JOB DONE" in its output rather than trusting the
exit code, because QE returns 0 for some input errors.

The driver was tested against mock `pw.x` and `bands.x` executables that
behave the same way from the driver's point of view: print JOB DONE, write
a .gnu file. The parsing path is therefore exercised end to end even though
the real codes were not run.

Silicon is the right first target: 4 occupied bands, 2 atoms, and a gap of
1.12 eV that you can check against a textbook. If silicon comes out at
1.12 eV indirect, the whole chain is trustworthy. If it does not, the
problem is the pseudopotential or the lattice constant, not the physics.
