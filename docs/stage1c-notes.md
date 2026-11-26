# Stage 1c notes

## The question

Stage 1b gives a closed-system answer: a 9.6 fs pi-pulse inverts the
anharmonic two-level system to P1 = 0.986 and it stays there. Nothing
physical stays there. Real lightwave experiments lose coherence in a few
femtoseconds, and the pulse is itself a few femtoseconds long.

So the useful question is a requirement, not a demonstration:

    how long must T2 be for this pulse to still switch?

## The model

Truncate to the lowest 5 eigenstates and propagate the density matrix:

    drho/dt = -i[H(t), rho] + gamma * (diag(rho) - rho)

Pure dephasing only: off-diagonal elements decay at gamma, populations are
untouched by the dissipator. gamma is an energy in atomic units, so
T2 = 1/gamma. H(t) = diag(E_n) + E(t) X, using the same numerically
diagonalised energies and dipole couplings as Stage 1b.

## Result

| T2 (fs) | P1 after pi-pulse | P2 (leakage) |
|---|---|---|
| inf (closed) | 0.986 | 9.1e-5 |
| 100 | 0.971 | 2.1e-3 |
| 20 | 0.916 | 9.6e-3 |
| 10 | 0.854 | 1.8e-2 |
| 5 | 0.751 | 3.1e-2 |
| 2 | 0.547 | 5.1e-2 |
| 1 | 0.376 | 5.4e-2 |

Inversion falls through 0.5 at **T2 = 1.65 fs**. The pulse lasts 9.6 fs, so
the system must hold coherence for roughly a sixth of the pulse to switch
at all, and essentially the whole pulse to switch well.

## The leakage surprise

P2 rises by a factor of 500 as dephasing increases. Pure dephasing does not
move population directly; it destroys the coherence between |1> and |2>
that was suppressing the detuned 1->2 channel. Killing coherence lets the
anharmonicity stop protecting you.

Practical consequence: anharmonicity buys you selectivity only as long as
T2 is long compared with 1/(E12 - E01). Here that is 0.044 a.u. = 1.1 fs,
which is exactly the scale where the threshold sits. The two numbers are
not independent, and a design that relies on large anharmonicity also
needs long coherence.

## Validation

At gamma = 0 the truncated master equation reproduces the full wavefunction
propagation: P1 = 0.9858869 against 0.9858871, agreement to 2e-7. If that
cross-check ever fails, every gamma > 0 number is meaningless — hence the
test.

## Limits

- Pure dephasing only. No amplitude damping (T1), no phonon sidebands, no
  drive-induced noise. A real device has all three.
- Dephasing is Markovian and structureless. Ultrafast experiments often
  show non-exponential decay, which a single gamma cannot represent.
- Five-level truncation. Population stays inside the basis here
  (P_above_3 < 1e-6), but a stronger drive would break it.
- One electron, one dimension, one trap. This is a requirement estimate,
  not a device prediction.
