# Stage 1 notes

## Why atomic units

An optical period at 1 PHz is 1 fs. In SI that is 1e-15 s against an electron
mass of 9.1e-31 kg, and every number in the code becomes a mantissa plus an
exponent. In Hartree atomic units the same period is 41.3 a.u. of time, the
trap stiffness is 0.152, and a step of 0.01 is 1/100 of an optical cycle. The
code is readable and the numbers are checkable by hand.

## Why split-step and not Crank-Nicolson

Crank-Nicolson needs a sparse solve per step, and the kinetic operator on a
fine grid reaches energies of thousands of hartree, which forces a step far
smaller than the physics requires. Split-step applies the kinetic operator
exactly as a phase in k-space, so the step is limited by the commutator
[V, K], not by the Nyquist wavenumber. Standard practice in lightwave and
HHG work: dx ~ 0.05-0.1 a.u., dt ~ 0.01 a.u.

## What was validated

The harmonic trap has an exact solution for a driven oscillator:

    <x>'' + w^2 <x> = -E(t)

For a resonant drive with integrated strength S = integral E dt, the free
oscillation afterwards has amplitude A = S / (2w). The solver reproduces this
to 1.3e-7 relative error, with the norm conserved to 4e-12.

The same run also matches the coherent-state prediction <n> = A^2 w / 2 to
1e-7. Two independent quantities agreeing is a stronger check than one.

## What this does not show

A harmonic oscillator driven on resonance is a displaced oscillator, not a
two-level switch. The population distribution is Poisson, not Rabi-flopped.
Genuine switching needs anharmonicity, which is the next experiment: add a
quartic term to the potential and re-measure.

## Next experiments

1. Quartic anharmonic trap -> recover Rabi flopping, measure the dephasing.
2. Soft-Coulomb atom -> above-threshold ionisation and harmonic generation
   spectra as a sanity check against published HHG results.
3. Two-colour drive -> test whether the waveform shape (not just frequency)
   can select a final state. This is the H1 "field-driven logic" question in
   its simplest form.
