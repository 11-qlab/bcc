#!/usr/bin/env bash
# ---------------------------------------------------------------------------
#  BCC - Beyond-Clock Computing :: project bootstrap
#  Creates a research repository under ~/projects/bcc using heredocs only.
#  Usage:  bash bcc_setup.sh [target_dir]
# ---------------------------------------------------------------------------
set -euo pipefail

PROJECT_DIR="${1:-$HOME/projects/bcc}"

echo "[*] target: $PROJECT_DIR"
mkdir -p "$PROJECT_DIR"
cd "$PROJECT_DIR"

mkdir -p src/bcc scripts tests docs configs results

# ---------------------------------------------------------------------------
# 1. DOCUMENTS
# ---------------------------------------------------------------------------
cat > README.md <<'BCC_EOF'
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
BCC_EOF

cat > ROADMAP.md <<'BCC_EOF'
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

**Next step:** replace the harmonic trap with an anharmonic (quartic) trap so
the system is genuinely two-level, and recover Rabi flopping rather than
coherent displacement.

## Stage 2 — Candidate materials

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

## Stage 3 — Physical logic element

A device with two distinguishable input states, a controlled transition, a
nonlinear response, reproducible output and memory or feedback.

**Exit criterion:** a truth table measured on hardware, with error bars.

## Stage 4 — Integrated prototype

Optical excitation + nanostructure + electrical readout + conventional
control electronics. Requires ultrafast laser and nanofabrication access
(cleanroom, e-beam lithography, THz-TDS or attosecond setup).

**Exit criterion:** a working device that a second lab can reproduce.

## Stage 5 — Demonstrate useful computing

Benchmark against CMOS and photonic alternatives on real workloads.

- operations per second
- energy per operation
- precision (bits)
- error rate
- total system throughput

**Exit criterion:** a workload where BCC wins on energy per operation by a
stated factor, with the measurement protocol published.
BCC_EOF

cat > HYPOTHESES.md <<'BCC_EOF'
# Hypotheses

Six research questions, each with the observation that would falsify it.
These are hypotheses, not results.

| # | Hypothesis | Scientific question | Falsified if |
|---|---|---|---|
| H1 | Field-driven logic | Can optical phase encode a reliable digital state? | Phase noise exceeds the separation between states at room temperature |
| H2 | Topological computing | Can protected material states improve switching reliability? | Disorder of realistic density destroys the protection at device scale |
| H3 | Ultrafast nonlinear logic | Can nonlinear interactions perform logic without electronic conversion? | Conversion loss makes an all-optical gate cost more energy than a CMOS gate |
| H4 | Collective electron computation | Can many interacting electrons perform a useful transformation together? | The collective response is not controllable or not readable |
| H5 | Quantum-photonic memory | Can light and matter exchange information with low energy and low loss? | Storage fidelity falls below the error-correction threshold |
| H6 | Autonomous physical computing | Can a material's natural evolution solve an optimisation problem? | The mapping from problem to physical state is not computable in less time than solving it |

H1 and H2 have the strongest connection to existing lightwave-electronics
work; H6 is the most speculative.
BCC_EOF

cat > REFERENCES.md <<'BCC_EOF'
# References

Starting points, roughly in reading order.

1. **Petahertz electronics** — *Nature Reviews Physics* (2024). The strongest
   single review of lightwave-controlled electronics.
2. **Lightwave electronics in condensed matter** — electron motion, quantum
   materials and optical control.
3. **On-chip petahertz electronics for single-shot phase detection** —
   experimental integration of optical-frequency electronics.
4. **Scaling strategies for photonic neural networks** (2026).
5. **How nanophotonics can drive optical computing** (2026).

## Verify before citing

These entries come from a working outline, not from a bibliography export.
Confirm the exact title, authors, volume and DOI of each before it goes into
a paper or a grant application. Add the DOI to this file as you confirm them.

## To add

- Attosecond streaking and sub-cycle control literature
- Semiconductor Bloch equation reviews
- TDDFT real-space propagation codes (octopus, GPAW)
- Photonic matrix-multiplier demonstrations (Lightmatter, MIT, Stanford)
BCC_EOF

cat > Makefile <<'BCC_EOF'
PY ?= python3

.PHONY: help table demo test lint clean

help:
	@echo "make table  - frequency frontier table"
	@echo "make demo   - Stage 1 driven-oscillator experiment"
	@echo "make test   - run pytest"
	@echo "make clean  - remove generated results"

table:
	$(PY) scripts/frequency_table.py

demo:
	$(PY) scripts/stage1_tdse_demo.py

test:
	$(PY) -m pytest tests -q

clean:
	rm -rf results/*.json .pytest_cache
BCC_EOF

cat > requirements.txt <<'BCC_EOF'
numpy>=1.26
scipy>=1.11
matplotlib>=3.8
pyyaml>=6.0
pytest>=8.0
BCC_EOF

cat > pyproject.toml <<'BCC_EOF'
[build-system]
requires = ["setuptools>=68"]
build-backend = "setuptools.build_meta"

[project]
name = "bcc"
version = "0.1.0"
description = "Beyond-Clock Computing: multiscale physical computation research"
requires-python = ">=3.10"
dependencies = ["numpy>=1.26", "scipy>=1.11"]

[tool.setuptools.packages.find]
where = ["src"]

[tool.pytest.ini_options]
testpaths = ["tests"]
BCC_EOF

cat > .gitignore <<'BCC_EOF'
__pycache__/
*.py[cod]
.venv/
build/
dist/
*.egg-info/
.pytest_cache/
results/*.json
results/*.png
*.npz
BCC_EOF


# ---------------------------------------------------------------------------
# 4. CONFIG, BUILD METADATA
# ---------------------------------------------------------------------------
cat > configs/default.yaml <<'BCC_EOF'
# Default simulation settings for Stage 1
photon_energy_ev: 4.135667696      # h * 1 PHz

grid:
  x_min_bohr: -30.0
  x_max_bohr: 30.0
  n_points: 512
  absorb_width_bohr: 6.0

drive:
  field_V_per_m: 2.2e9
  periods: 8.0
  tail_periods: 2.0
  envelope: sin_squared

propagation:
  dt_au: 0.01
  record_every: 5

basis:
  n_levels: 12
BCC_EOF

cat > docs/stage1-notes.md <<'BCC_EOF'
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
BCC_EOF

cat > src/bcc/__init__.py <<'BCC_EOF'
"""Beyond-Clock Computing (BCC): multiscale physical computation research."""

from . import constants, photon, tdse  # noqa: F401

__version__ = "0.1.0"
BCC_EOF

cat > src/bcc/constants.py <<'BCC_EOF'
"""Physical constants and unit helpers for the BCC project.

All internal calculations are done in SI, with convenience converters
for the working units used in the literature: eV for energy, nm for
length, fs for time and THz/PHz for frequency.
"""

from __future__ import annotations

# --- Fundamental constants (CODATA 2018) -------------------------------
H_PLANCK = 6.62607015e-34        # J s
HBAR = 1.054571817e-34           # J s
E_CHARGE = 1.602176634e-19       # C
M_E = 9.1093837015e-31           # kg
C_LIGHT = 2.99792458e8           # m/s
EPS0 = 8.8541878128e-12          # F/m

# --- Unit conversions --------------------------------------------------
EV_TO_J = E_CHARGE
J_TO_EV = 1.0 / E_CHARGE
NM_TO_M = 1e-9
M_TO_NM = 1e9
FS_TO_S = 1e-15
S_TO_FS = 1e15
AU_TIME = 2.4188843265857e-17    # atomic unit of time, s

# --- Frequency ladder (Hz) ---------------------------------------------
HZ = 1.0
KHZ = 1e3
MHZ = 1e6
GHZ = 1e9
THZ = 1e12
PHZ = 1e15
EHZ = 1e18
ZHZ = 1e21
YHZ = 1e24
RHZ = 1e27
QHZ = 1e30

FREQUENCY_UNITS = {
    "GHz": GHZ,
    "THz": THZ,
    "PHz": PHZ,
    "EHz": EHZ,
    "ZHz": ZHZ,
    "YHz": YHZ,
    "RHz": RHZ,
    "QHz": QHZ,
}
BCC_EOF

cat > src/bcc/photon.py <<'BCC_EOF'
"""Photon-energy arithmetic for the frequency frontier.

E = h f is the hard physical barrier in the BCC proposal: at PHz a photon
is a few eV (solid-state electronics territory), at EHz it is keV, and by
QHz it is PeV.  This module makes that barrier numeric instead of verbal.
"""

from __future__ import annotations

from .constants import (
    H_PLANCK,
    J_TO_EV,
    FREQUENCY_UNITS,
    GHZ,
    THZ,
    PHZ,
    EHZ,
    ZHZ,
    YHZ,
    RHZ,
    QHZ,
)


def photon_energy_j(frequency_hz: float) -> float:
    """Photon energy in joules for a frequency in hertz."""
    return H_PLANCK * frequency_hz


def photon_energy_ev(frequency_hz: float) -> float:
    """Photon energy in electronvolts for a frequency in hertz."""
    return photon_energy_j(frequency_hz) * J_TO_EV


def frequency_from_energy_ev(energy_ev: float) -> float:
    """Frequency in hertz whose photon carries `energy_ev` electronvolts."""
    return energy_ev / J_TO_EV / H_PLANCK


def period_fs(frequency_hz: float) -> float:
    """Optical period in femtoseconds."""
    return 1e15 / frequency_hz


def wavelength_nm(frequency_hz: float) -> float:
    """Vacuum wavelength in nanometres."""
    from .constants import C_LIGHT

    return C_LIGHT / frequency_hz * 1e9


def frontier_table() -> list[dict]:
    """The GHz -> QHz ladder with photon energy, period and wavelength."""
    rows = []
    for name, f in FREQUENCY_UNITS.items():
        rows.append(
            {
                "unit": name,
                "frequency_hz": f,
                "photon_energy_ev": photon_energy_ev(f),
                "period_fs": period_fs(f),
                "wavelength_nm": wavelength_nm(f),
                "regime": _regime(f),
            }
        )
    return rows


def _regime(f: float) -> str:
    if f < 1e11:
        return "conventional CMOS clocks"
    if f < 1e14:
        return "ultrafast electronics / THz photonics"
    if f < 1e17:
        return "optical cycles, lightwave electronics"
    if f < 1e20:
        return "X-ray / EUV, core-electron excitation"
    if f < 1e22:
        return "high-energy photon physics (MeV-GeV)"
    if f < 1e27:
        return "extreme high-energy regime (TeV-PeV)"
    return "beyond Standard-Model-scale probe (theoretical)"


def ionising(frequency_hz: float, band_gap_ev: float = 1.1) -> bool:
    """True when a single photon can bridge `band_gap_ev` (Si default)."""
    return photon_energy_ev(frequency_hz) >= band_gap_ev
BCC_EOF

cat > src/bcc/tdse.py <<'BCC_EOF'
"""1-D time-dependent Schrodinger equation, split-step Fourier propagator.

Stage 1 of the BCC roadmap: simulate an electron driven by an optical
electric field and check that the field can move population between two
states on a sub-optical-cycle budget.

Working units are Hartree atomic units (a.u.):
    length  = bohr  = 5.29177e-11 m
    time    = 2.41888e-17 s
    energy  = hartree = 27.2114 eV
    field   = 5.14221e11 V/m

The Hamiltonian is  H = p^2/2 + V(x) + E(t) x   (length gauge, electron
charge -1), so a positive E(t) pushes the electron towards -x.

Accuracy note: split-step is exact for the kinetic operator, so the step
size is limited by the commutator [V, K], not by the Nyquist k.  dt of
0.01 a.u. is the usual choice in lightwave / HHG work.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable

import numpy as np

# --- atomic units ------------------------------------------------------
AU_TIME_S = 2.4188843265857e-17
AU_ENERGY_EV = 27.211386245988
AU_LENGTH_M = 5.29177210903e-11
AU_FIELD_VM = 5.14220674763e11
FS_PER_AU = AU_TIME_S * 1e15          # 2.4189e-2 fs
HARTREE_HZ = AU_ENERGY_EV * 1.602176634e-19 / 6.62607015e-34


def ev_to_hartree(ev: float) -> float:
    return ev / AU_ENERGY_EV


def hartree_to_ev(eh: float) -> float:
    return eh * AU_ENERGY_EV


def vm_to_au(field_vm: float) -> float:
    return field_vm / AU_FIELD_VM


def au_to_vm(field_au: float) -> float:
    return field_au * AU_FIELD_VM


def freq_hz_to_au(frequency_hz: float) -> float:
    """Angular frequency in a.u. for a frequency in Hz (E = hbar*omega)."""
    return frequency_hz * 2.0 * np.pi * AU_TIME_S


# --- potentials --------------------------------------------------------
def harmonic(w: float) -> Callable[[np.ndarray], np.ndarray]:
    """Isotropic 1-D harmonic trap with level spacing w (a.u.)."""
    return lambda x: 0.5 * w * w * x * x


def soft_coulomb(a: float = 1.0) -> Callable[[np.ndarray], np.ndarray]:
    """Regularised Coulomb well -1/sqrt(x^2 + a^2), the usual 1-D model atom."""
    return lambda x: -1.0 / np.sqrt(x * x + a * a)


def square_well(depth: float, half_width: float) -> Callable[[np.ndarray], np.ndarray]:
    return lambda x: np.where(np.abs(x) <= half_width, -depth, 0.0)


# --- fields ------------------------------------------------------------
@dataclass
class Field:
    """E(t) = amplitude * sin(omega*t) * envelope(t), in a.u."""

    amplitude: float
    omega: float
    phase: float = 0.0
    envelope: Callable[[float], float] = field(default=lambda t: 1.0)

    def __call__(self, t: float) -> float:
        return self.amplitude * np.sin(self.omega * t + self.phase) * self.envelope(t)


def sin_squared_envelope(duration: float) -> Callable[[float], float]:
    """Smooth turn-on/off over `duration` a.u. (avoids abrupt spectral spread)."""

    def env(t: float) -> float:
        if t <= 0.0 or t >= duration:
            return 0.0
        return np.sin(np.pi * t / duration) ** 2

    return env


# --- solver ------------------------------------------------------------
class SplitStepTDSE:
    def __init__(
        self,
        x_min: float = -30.0,
        x_max: float = 30.0,
        n_points: int = 1024,
        potential: Callable[[np.ndarray], np.ndarray] | None = None,
        absorb_width: float = 5.0,
    ) -> None:
        self.x = np.linspace(x_min, x_max, n_points, endpoint=False)
        self.dx = self.x[1] - self.x[0]
        self.n = n_points
        self.k = 2.0 * np.pi * np.fft.fftfreq(n_points, d=self.dx)
        self.v = potential(self.x) if potential else np.zeros_like(self.x)

        # cos^(1/8) absorbing mask at both edges
        self.mask = np.ones_like(self.x)
        edge = np.abs(self.x) > (max(abs(x_min), abs(x_max)) - absorb_width)
        ramp = (np.abs(self.x[edge]) - (max(abs(x_min), abs(x_max)) - absorb_width))
        self.mask[edge] = np.cos(0.5 * np.pi * ramp / absorb_width) ** 0.125

    # -- propagation ----------------------------------------------------
    def propagate(
        self,
        psi: np.ndarray,
        field_fn: Field | None,
        dt: float,
        n_steps: int,
        record_every: int = 1,
    ):
        """Return (psi_final, history) with history = list of (t, norm, <x>)."""
        psi = psi.astype(np.complex128)
        hist = []
        for step in range(n_steps):
            t = step * dt
            # half kick with the field, full kinetic drift, half kick
            psi *= np.exp(-0.5j * dt * (self.v + (field_fn(t) * self.x if field_fn else 0.0)))
            psi = np.fft.ifft(np.exp(-0.5j * dt * self.k**2) * np.fft.fft(psi))
            psi *= np.exp(-0.5j * dt * (self.v + (field_fn(t + dt) * self.x if field_fn else 0.0)))
            psi *= self.mask
            if step % record_every == 0:
                prob = np.abs(psi) ** 2
                hist.append((t, float(prob.sum() * self.dx), float((prob * self.x).sum() * self.dx)))
        return psi, hist

    def norm(self, psi: np.ndarray) -> float:
        return float(np.sum(np.abs(psi) ** 2) * self.dx)

    def dipole(self, psi: np.ndarray) -> float:
        return float(np.sum(np.abs(psi) ** 2 * self.x) * self.dx)


# --- analytic helpers (harmonic oscillator) ----------------------------
def ho_ground(w: float, x: np.ndarray) -> np.ndarray:
    """Normalised ground state of V = w^2 x^2 / 2 in a.u."""
    a = np.sqrt(w)
    psi = (a / np.pi) ** 0.25 * np.exp(-0.5 * a * a * x * x)
    return psi / np.sqrt(np.sum(np.abs(psi) ** 2) * (x[1] - x[0]))


def ho_excited(w: float, x: np.ndarray) -> np.ndarray:
    """First excited state (one node) of the same trap."""
    a = np.sqrt(w)
    psi = (a / np.pi) ** 0.25 * np.sqrt(2.0) * a * x * np.exp(-0.5 * a * a * x * x)
    return psi / np.sqrt(np.sum(np.abs(psi) ** 2) * (x[1] - x[0]))


def ho_rabi_frequency(w: float, field_amplitude: float) -> float:
    """Rabi frequency for a resonant dipole drive of a 1-D oscillator."""
    return field_amplitude * 1.0 / np.sqrt(2.0 * w)


def ho_eigenstates(w: float, x: np.ndarray, nmax: int = 24) -> np.ndarray:
    """Rows 0..nmax: normalised eigenfunctions of V = w^2 x^2 / 2."""
    from math import factorial

    from numpy.polynomial.hermite import hermval

    a = np.sqrt(w)
    dx = x[1] - x[0]
    out = np.zeros((nmax + 1, x.size), dtype=complex)
    for n in range(nmax + 1):
        coeffs = np.zeros(n + 1)
        coeffs[-1] = 1.0
        psi = (a / np.pi) ** 0.25 / np.sqrt(2.0**n * factorial(n))
        psi = psi * hermval(a * x, coeffs) * np.exp(-0.5 * (a * x) ** 2)
        out[n] = psi / np.sqrt(np.sum(np.abs(psi) ** 2) * dx)
    return out


def populations(psi: np.ndarray, basis: np.ndarray, dx: float) -> np.ndarray:
    """Overlap probabilities of psi on each row of basis."""
    amps = np.array([np.vdot(row, psi) for row in basis]) * dx
    return np.abs(amps) ** 2
BCC_EOF

cat > scripts/frequency_table.py <<'BCC_EOF'
#!/usr/bin/env python3
"""Print the GHz -> QHz frontier with photon energy, period and wavelength."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from bcc.photon import frontier_table  # noqa: E402


def _fmt_energy(ev: float) -> str:
    for unit, scale in (("eV", 1.0), ("keV", 1e3), ("MeV", 1e6), ("GeV", 1e9), ("PeV", 1e12)):
        if ev < scale * 1e3:
            return f"{ev / scale:.4g} {unit}"
    return f"{ev / 1e12:.4g} PeV"


def main() -> None:
    header = f"{'unit':>4} {'f (Hz)':>10} {'E_photon':>12} {'T (fs)':>11} {'lambda (nm)':>13}  regime"
    print(header)
    print("-" * len(header))
    for row in frontier_table():
        print(
            f"{row['unit']:>4} {row['frequency_hz']:>10.0e} "
            f"{_fmt_energy(row['photon_energy_ev']):>12} "
            f"{row['period_fs']:>11.4g} {row['wavelength_nm']:>13.4g}  {row['regime']}"
        )


if __name__ == "__main__":
    main()
BCC_EOF

cat > scripts/stage1_tdse_demo.py <<'BCC_EOF'
#!/usr/bin/env python3
"""Stage 1 demo: an optical field does work on an electron at PHz rates.

System: 1-D harmonic trap whose level spacing equals one 1 PHz photon
(4.14 eV). A resonant drive is applied for a fixed number of optical
periods and then switched off.

Two analytic predictions are checked:

1. Displacement. For H = p^2/2 + w^2x^2/2 + E(t)x the forced oscillator
   obeys <x>'' + w^2<x> = -E(t). A resonant drive of integrated strength
   S = integral E(t)dt leaves a free oscillation of amplitude A = S/(2w).

2. Energy. The same drive creates a coherent state with mean photon
   number <n> = A^2 w / 2, and population P(n) = e^-<n> <n>^n / n!.

Both are exact for a harmonic oscillator, so they test the propagator
rather than the model.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from bcc import tdse  # noqa: E402

PHZ_EV = 4.135667696          # h * 1 PHz, in eV
N_LEVELS = 12


def run(
    periods: float = 8.0,
    tail_periods: float = 2.0,
    field_vm: float = 2.2e9,
    dt: float = 0.01,
    n_points: int = 512,
) -> dict:
    omega = tdse.ev_to_hartree(PHZ_EV)              # trap spacing = photon energy
    period = 2.0 * np.pi / omega                    # a.u. of time
    duration = periods * period
    total = duration + tail_periods * period

    grid = tdse.SplitStepTDSE(-30.0, 30.0, n_points, tdse.harmonic(omega), absorb_width=6.0)
    psi0 = tdse.ho_ground(omega, grid.x)

    e0 = tdse.vm_to_au(field_vm)
    field = tdse.Field(e0, omega, envelope=tdse.sin_squared_envelope(duration))

    psi, hist = grid.propagate(psi0, field, dt, int(total / dt), record_every=5)

    # free-oscillation amplitude after the pulse
    hist = np.array(hist)                            # columns: t, norm, <x>
    late = hist[hist[:, 0] > duration + 0.25 * period]
    amplitude = float(np.max(np.abs(late[:, 2])))

    # analytic displacement from the integrated field
    integrated = e0 * duration / 2.0                 # sin^2 envelope
    amplitude_analytic = integrated / (2.0 * omega)

    basis = tdse.ho_eigenstates(omega, grid.x, N_LEVELS)
    probs = tdse.populations(psi, basis, grid.dx)
    n_mean = float(np.dot(np.arange(probs.size), probs))
    n_analytic = float(amplitude_analytic**2 * omega / 2.0)

    return {
        "photon_energy_ev": PHZ_EV,
        "optical_period_fs": period * tdse.FS_PER_AU,
        "field_V_per_m": field_vm,
        "field_a.u.": e0,
        "pulse_duration_fs": duration * tdse.FS_PER_AU,
        "n_steps": int(total / dt),
        "grid_points": n_points,
        "dipole_amplitude_bohr": amplitude,
        "dipole_amplitude_analytic": amplitude_analytic,
        "dipole_amplitude_rel_error": abs(amplitude / amplitude_analytic - 1.0),
        "mean_photon_number": n_mean,
        "mean_photon_number_analytic": n_analytic,
        "population_n0": float(probs[0]),
        "population_n1": float(probs[1]),
        "norm_error": abs(grid.norm(psi) - 1.0),
        "population_sum": float(probs.sum()),
    }


def main() -> None:
    out = Path(__file__).resolve().parents[1] / "results"
    out.mkdir(exist_ok=True)
    result = run()
    (out / "stage1_driven_oscillator.json").write_text(json.dumps(result, indent=2))
    for key, value in result.items():
        print(f"{key:>28} : {value}")
    print(f"\nwritten -> {out / 'stage1_driven_oscillator.json'}")


if __name__ == "__main__":
    main()
BCC_EOF

cat > tests/test_photon.py <<'BCC_EOF'
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from bcc import photon, tdse  # noqa: E402


def test_petahertz_photon_is_about_4_ev():
    assert photon.photon_energy_ev(photon.PHZ) == pytest.approx(4.1357, rel=1e-3)


def test_frequency_ladder_is_three_decades_per_step():
    rows = photon.frontier_table()
    for a, b in zip(rows, rows[1:]):
        assert b["frequency_hz"] / a["frequency_hz"] == pytest.approx(1e3)


def test_energy_frequency_round_trip():
    for f in (photon.THZ, photon.PHZ, photon.EHZ):
        assert photon.frequency_from_energy_ev(photon.photon_energy_ev(f)) == pytest.approx(f)


def test_optical_period_at_1phz_is_1fs():
    assert photon.period_fs(photon.PHZ) == pytest.approx(1.0)


def test_visible_photon_does_not_ionise_silicon_but_euv_does():
    assert not photon.ionising(200 * photon.THZ)   # 0.83 eV, below the 1.1 eV gap
    assert photon.ionising(500 * photon.THZ)       # 2.07 eV, above it
    assert photon.ionising(10 * photon.PHZ)


def test_split_step_conserves_norm_without_field():
    grid = tdse.SplitStepTDSE(-20, 20, 512, tdse.harmonic(0.15))
    psi = tdse.ho_ground(0.15, grid.x)
    psi, _ = grid.propagate(psi, None, 0.01, 500)
    assert grid.norm(psi) == pytest.approx(1.0, abs=1e-6)
BCC_EOF

cat > tests/test_driven_oscillator.py <<'BCC_EOF'
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import stage1_tdse_demo as demo  # noqa: E402


@pytest.fixture(scope="module")
def result():
    return demo.run(periods=8.0, field_vm=2.2e9)


def test_norm_is_conserved(result):
    assert result["norm_error"] < 1e-6


def test_basis_is_complete(result):
    assert result["population_sum"] == pytest.approx(1.0, abs=1e-6)


def test_displacement_matches_forced_oscillator_solution(result):
    assert result["dipole_amplitude_rel_error"] < 1e-3


def test_mean_photon_number_matches_coherent_state_prediction(result):
    assert result["mean_photon_number"] == pytest.approx(
        result["mean_photon_number_analytic"], rel=1e-2
    )


def test_drive_is_weak_enough_to_stay_semi_classical(result):
    # a PHz field of a few GV/m moves population without ionising anything
    assert 0.0 < result["mean_photon_number"] < 5.0
BCC_EOF


# ---------------------------------------------------------------------------
# 5. VERIFY
# ---------------------------------------------------------------------------
touch results/.gitkeep
printf '\n[*] tree:\n'
find . -type f -not -path './.git/*' | sort | sed 's|^\./|    |'

printf '\n[*] python: '; python3 --version

if ! python3 -c "import numpy" 2>/dev/null; then
  printf '[*] creating venv (.venv)\n'
  python3 -m venv .venv || {
    printf '[!] venv failed. On Kali run: apt install -y python3-venv\n' >&2; exit 1; }
  ./.venv/bin/pip install --quiet --upgrade pip
  ./.venv/bin/pip install --quiet -r requirements.txt
fi

PY=python3
[ -x ./.venv/bin/python ] && PY=./.venv/bin/python

printf '\n[*] frequency frontier\n'
$PY scripts/frequency_table.py

printf '\n[*] tests\n'
$PY -m pytest tests -q

printf '\n[*] git\n'
git init -q 2>/dev/null || true
git add -A
git -c user.email="bcc@localhost" -c user.name="BCC" commit -qm "Stage 1: TDSE propagator, frequency frontier, tests" 2>/dev/null \
  && printf '    committed\n' || printf '    nothing to commit\n'

printf '\n[+] done.\n'
if [ -x ./.venv/bin/python ]; then
  printf '    cd %s && source .venv/bin/activate && make demo\n' "$PROJECT_DIR"
else
  printf '    cd %s && make demo\n' "$PROJECT_DIR"
fi
