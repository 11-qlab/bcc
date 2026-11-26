# Beyond-Clock Computing (BCC)

**A multiscale physical computation architecture — research scaffold.**

BCC asks one question: can the natural dynamics of matter, light, electrons,
spin and quantum states be used as a computational resource, instead of
pushing a single global clock faster?

The project is deliberately *not* "make a PHz transistor". A field that
oscillates at 10^15 Hz does not deliver 10^15 useful operations per second.
The measurable target is **useful computational work per joule and per unit
volume**, not clock frequency.

## Status

Stage 1 (computational physics) is implemented and tested:

| Component | File | What it does |
|---|---|---|
| Frequency frontier | `src/bcc/photon.py` | E = hf across GHz -> QHz, with period, wavelength and regime |
| TDSE propagator | `src/bcc/tdse.py` | Split-step Fourier solver, 1-D, atomic units, absorbing edges |
| Stage 1 experiment | `scripts/stage1_tdse_demo.py` | PHz drive of a two-level-scale system, checked against analytic results |
| Tests | `tests/` | 11 tests: constants, frontier, norm conservation, solver accuracy |

Stages 2-5 (materials, logic element, prototype, benchmarking) are scoped in
`ROADMAP.md` and not yet implemented.

## Install

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
pip install -e .
```

## Run

```bash
make table      # print the frequency frontier
make demo       # Stage 1 driven-oscillator experiment -> results/*.json
make test       # pytest
```

## What the Stage 1 result actually shows

A 1 PHz (4.14 eV) field of 2.2 GV/m applied for 8 optical periods to a system
with a 4.14 eV level spacing produces a displacement amplitude that matches
the forced-oscillator solution to 1 part in 10^7, with the wavefunction norm
conserved to 4e-12. That is a correctness check on the propagator, not a
claim about hardware: it shows the simulation stack can resolve sub-optical-
cycle dynamics accurately enough to be trusted for Stage 2 material screening.

## Layout

```
bcc/
├── README.md            this file
├── ROADMAP.md           five stages, deliverables and exit criteria
├── HYPOTHESES.md        six testable hypotheses, falsification conditions
├── REFERENCES.md        starting literature
├── Makefile
├── requirements.txt
├── pyproject.toml
├── configs/default.yaml simulation defaults
├── src/bcc/             library code
├── scripts/             runnable experiments
├── tests/               pytest suite
├── docs/                research notes
└── results/             generated output (git-ignored)
```

## Honest limits

- The harmonic trap is a *test bed*, not a device. It has an exact analytic
  solution, which is why it is used to validate the propagator first.
- Nothing here models a real material. Stage 2 replaces the potential with
  DFT-derived band structure and a real dipole coupling.
- QHz-scale "computing" is not a design target; above ~EHz single photons
  ionise matter. `photon.ionising()` makes that boundary numeric.
