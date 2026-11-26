# Stage 1b notes

## The problem Stage 1 left open

A harmonic trap has equally spaced levels, so a resonant drive couples
0->1, 1->2, 2->3 with the same detuning (zero). The result is a displaced
oscillator: population spreads into a Poisson distribution and never
inverts. Measured in Stage 1: P0 = 0.66, P1 = 0.27, <n> = 0.41 after a
pulse that a two-level model calls a pi-pulse.

## The fix

Add a quartic term:

    V(x) = w^2 x^2 / 2 + lam x^4

First-order perturbation theory on harmonic states gives

    E01 = w + 129 lam
    E12 = w + 260 lam
    anharmonicity = 131 lam

so the 1->2 transition moves off resonance by 131*lam while 0->1 stays
tunable. With lam = 6e-4 and w = 0.075 the code reports E01 = 4.34 eV and
E12 - E01 = 1.195 eV: the drive is resonant with the first gap and
1.2 eV detuned from the second.

## Numbers

| Quantity | Stage 1 (harmonic) | Stage 1b (anharmonic) |
|---|---|---|
| P1 after pi-pulse | 0.27 | 0.986 |
| P2 after pi-pulse | 0.09 | 9.1e-5 |
| P1 after half-area pulse | — | 0.50 |
| norm error | 4e-12 | 5e-12 |

Detuning the drive by 120 THz collapses P1 from 0.986 to 0.012, which is
the spectral selectivity a switch needs.

## Why the coupling is computed, not assumed

The eigenstates come from diagonalising the *same* kinetic operator the
propagator uses (FFT form of p^2/2), so x01 = 1.763 bohr is the actual
matrix element of this discrete Hamiltonian, not a harmonic-oscillator
formula. If the grid is too coarse, x01 drifts and the pi-pulse stops
inverting — the test suite catches that.

## Convention trap

`np.linalg.eigh` returns vectors orthonormal in the Euclidean sense, while
the propagator normalises with weight dx. Convert once, at the boundary:
psi = v / sqrt(dx). Dipole elements need no dx factor because the two
conventions cancel: x_ij = v_i^T diag(x) v_j.

## What is still missing

- No decoherence: this is a closed system. Real devices dephase in tens of
  femtoseconds, which is the whole difficulty of lightwave electronics.
- The trap is a model, not a material. Stage 2 replaces it with a real
  band structure.
- One electron, one dimension. A switching element needs a readout current.
