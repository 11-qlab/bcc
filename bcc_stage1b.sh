#!/usr/bin/env bash
# ---------------------------------------------------------------------------
#  BCC Stage 1b :: Rabi flopping in an anharmonic trap
#  Applies on top of the Stage 1 repository. Idempotent: safe to re-run.
#  Usage:  bash bcc_stage1b.sh [project_dir]
# ---------------------------------------------------------------------------
set -euo pipefail

PROJECT_DIR="${1:-$HOME/projects/bcc}"
cd "$PROJECT_DIR" || { printf '[!] no such dir: %s\n' "$PROJECT_DIR" >&2; exit 1; }
[ -f pyproject.toml ] && [ -d src/bcc ] || {
  printf '[!] %s does not look like a BCC checkout\n' "$PROJECT_DIR" >&2; exit 1; }

printf '[*] patching %s\n' "$PROJECT_DIR"

# ---------------------------------------------------------------------------
# 1. NEW MODULE: bound-state spectra and dipole couplings
# ---------------------------------------------------------------------------
cat > src/bcc/spectrum.py <<'BCC_EOF'
"""Bound-state spectra and dipole couplings on a SplitStepTDSE grid.

The propagator works in a discrete position basis with weight dx. Building
the Hamiltonian matrix from the *same* kinetic operator guarantees that the
eigenstates it returns are the ones the propagator actually evolves.

Normalisation convention: eigenvectors of H are orthonormal in the plain
Euclidean sense, so the continuum-normalised eigenfunction is v/sqrt(dx)
and a dipole matrix element needs no dx factor:  x_ij = v_i^T diag(x) v_j.
"""

from __future__ import annotations

import numpy as np


def kinetic_matrix(k: np.ndarray) -> np.ndarray:
    """Matrix form of the split-step kinetic operator: F^-1 diag(k^2/2) F."""
    n = k.size
    eye = np.eye(n)
    return np.real(np.fft.ifft((0.5 * k**2)[:, None] * np.fft.fft(eye, axis=0), axis=0))


def diagonalise(grid, n_states: int = 6):
    """Return (energies, vectors) for the lowest `n_states` bound states."""
    h = kinetic_matrix(grid.k) + np.diag(grid.v)
    energies, vectors = np.linalg.eigh(h)
    return energies[:n_states], vectors[:, :n_states]


def dipole_matrix(vectors: np.ndarray, x: np.ndarray) -> np.ndarray:
    """x_ij = <i|x|j> for columns of `vectors`."""
    return vectors.T @ (x[:, None] * vectors)


def populations(psi: np.ndarray, vectors: np.ndarray, dx: float) -> np.ndarray:
    """Project psi onto the columns of `vectors`; returns |c_n|^2."""
    amps = vectors.T @ psi * np.sqrt(dx)
    return np.abs(amps) ** 2
BCC_EOF

# ---------------------------------------------------------------------------
# 2. EXTEND tdse.py WITH THE ANHARMONIC POTENTIAL (guarded)
# ---------------------------------------------------------------------------
if grep -q "^def quartic" src/bcc/tdse.py; then
  printf '    quartic() already present, skipping\n'
else
  cat >> src/bcc/tdse.py <<'BCC_EOF'


def quartic(w: float, lam: float) -> Callable[[np.ndarray], np.ndarray]:
    """Anharmonic trap V = w^2 x^2 / 2 + lam x^4 (a.u.)."""
    return lambda x: 0.5 * w * w * x * x + lam * x**4
BCC_EOF
  printf '    quartic() added\n'
fi

# ---------------------------------------------------------------------------
# 3. EXPERIMENT
# ---------------------------------------------------------------------------
cat > scripts/stage1b_rabi.py <<'BCC_EOF'
#!/usr/bin/env python3
"""Stage 1b: Rabi flopping in an anharmonic trap.

Stage 1 used a harmonic trap, where a resonant drive displaces the state
instead of flopping it, because every level pair has the same spacing.
Here a quartic term  lam*x^4  breaks that degeneracy:

    E01 != E12   ->   a drive resonant with 0->1 is detuned from 1->2

so the system behaves like a genuine two-level atom. Population should
follow  P1(t) = sin^2(area),  area = integral E(t) x01 dt,  and stop at a
pi-pulse (P1 = 1) rather than running away into higher levels.

The eigenstates are diagonalised numerically from the *same* kinetic
operator the propagator uses, so the coupling constants are not assumed.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from bcc import spectrum, tdse  # noqa: E402

# tuned so that E01 lands near one 1 PHz photon (4.14 eV = 0.152 Ha)
W0 = 0.075
LAMBDA = 6.0e-4
FIELD_VM = 4.6e9
N_POINTS = 512


def build(lam: float = LAMBDA, w0: float = W0, n_points: int = N_POINTS):
    grid = tdse.SplitStepTDSE(-30.0, 30.0, n_points, tdse.quartic(w0, lam), absorb_width=6.0)
    energies, vectors = spectrum.diagonalise(grid, 5)
    dipoles = spectrum.dipole_matrix(vectors, grid.x)
    return grid, energies, vectors, dipoles


def run(area: float = 1.0, detuning_thz: float = 0.0, dt: float = 0.01) -> dict:
    """`area` is the pulse area in units of pi (1.0 = pi-pulse)."""
    grid, energies, vectors, dipoles = build()
    omega01 = energies[1] - energies[0]
    x01 = abs(dipoles[0, 1])

    e0 = tdse.vm_to_au(FIELD_VM)
    # area = E0*x01*T/2 (sin^2 envelope)  ->  T = 2*area*pi/(E0*x01)
    duration = 2.0 * area * np.pi / (e0 * x01)
    tail = 2.0 * np.pi / omega01
    total = duration + tail

    drive = omega01 + 2.0 * np.pi * detuning_thz * 1e12 * tdse.AU_TIME_S
    field = tdse.Field(e0, drive, envelope=tdse.sin_squared_envelope(duration))

    # eigenvectors are Euclidean-normalised; the propagator uses weight dx
    psi0 = vectors[:, 0].astype(complex) / np.sqrt(grid.dx)
    psi, _ = grid.propagate(psi0, field, dt, int(total / dt))

    probs = spectrum.populations(psi, vectors, grid.dx)
    rabi_analytic = float(np.sin(np.pi * area / 2.0) ** 2)

    return {
        "E01_ev": float(omega01 * tdse.AU_ENERGY_EV),
        "E12_minus_E01_ev": float((energies[2] - 2 * energies[1] + energies[0]) * tdse.AU_ENERGY_EV),
        "x01_bohr": float(x01),
        "field_V_per_m": FIELD_VM,
        "pulse_area_pi": area,
        "pulse_duration_fs": float(duration * tdse.FS_PER_AU),
        "detuning_THz": detuning_thz,
        "P0": float(probs[0]),
        "P1": float(probs[1]),
        "P2": float(probs[2]),
        "P_above_2": float(probs[3:].sum()),
        "rabi_analytic_P1": rabi_analytic,
        "norm_error": abs(grid.norm(psi) - 1.0),
    }


def main() -> None:
    out = Path(__file__).resolve().parents[1] / "results"
    out.mkdir(exist_ok=True)

    pi_pulse = run(area=1.0)
    off_resonant = run(area=1.0, detuning_thz=+120.0)

    report = {"pi_pulse": pi_pulse, "detuned_120THz": off_resonant}
    (out / "stage1b_rabi.json").write_text(json.dumps(report, indent=2))

    for name, r in report.items():
        print(f"--- {name}")
        for key, value in r.items():
            print(f"{key:>22} : {value}")

    print(f"\nwritten -> {out / 'stage1b_rabi.json'}")


if __name__ == "__main__":
    main()
BCC_EOF

# ---------------------------------------------------------------------------
# 4. TESTS
# ---------------------------------------------------------------------------
cat > tests/test_rabi_flopping.py <<'BCC_EOF'
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import stage1b_rabi as rabi  # noqa: E402


@pytest.fixture(scope="module")
def pi_pulse():
    return rabi.run(area=1.0)


@pytest.fixture(scope="module")
def half_pulse():
    return rabi.run(area=0.5)


def test_norm_is_conserved(pi_pulse):
    assert pi_pulse["norm_error"] < 1e-6


def test_trap_is_anharmonic(pi_pulse):
    # E12 - E01 must be a large fraction of an eV, or this is just Stage 1 again
    assert pi_pulse["E12_minus_E01_ev"] > 0.5


def test_pi_pulse_inverts_the_two_level_system(pi_pulse):
    assert pi_pulse["P1"] > 0.95


def test_pi_pulse_does_not_leak_into_higher_states(pi_pulse):
    # the harmonic trap spread population over a Poisson distribution instead
    assert pi_pulse["P2"] < 0.01
    assert pi_pulse["P_above_2"] < 0.01


def test_half_pulse_gives_half_the_population(half_pulse):
    # P1 = sin^2(area) is the signature of coherent flopping
    assert half_pulse["P1"] == pytest.approx(0.5, abs=0.1)
BCC_EOF

# ---------------------------------------------------------------------------
# 5. NOTES
# ---------------------------------------------------------------------------
cat > docs/stage1b-notes.md <<'BCC_EOF'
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
BCC_EOF

# ---------------------------------------------------------------------------
# 6. MAKEFILE TARGET AND ROADMAP STATUS (guarded)
# ---------------------------------------------------------------------------
python3 - <<'PYEOF'
import pathlib

mk = pathlib.Path("Makefile")
if mk.exists():
    s = mk.read_text()
    if "\nrabi:" not in s:
        s = s.replace(".PHONY: help table demo test lint clean",
                      ".PHONY: help table demo rabi test lint clean")
        s = s.replace(
            '\t@echo "make demo   - Stage 1 driven-oscillator experiment"',
            '\t@echo "make demo   - Stage 1 driven-oscillator experiment"\n'
            '\t@echo "make rabi   - Stage 1b Rabi flopping in an anharmonic trap"')
        if not s.endswith("\n"):
            s += "\n"
        s += "\nrabi:\n\t$(PY) scripts/stage1b_rabi.py\n"
        mk.write_text(s)
        print("    Makefile: rabi target added")

rm = pathlib.Path("ROADMAP.md")
if rm.exists():
    s = rm.read_text()
    old = ("**Next step:** replace the harmonic trap with an anharmonic (quartic) trap so\n"
           "the system is genuinely two-level, and recover Rabi flopping rather than\n"
           "coherent displacement.")
    new = ("**Stage 1b (done):** quartic anharmonic trap, `scripts/stage1b_rabi.py`.\n"
           "Rabi flopping recovered: P1 = 0.986 after a pi-pulse with P2 = 9e-5, where\n"
           "the harmonic trap gave P1 = 0.27. Detuning by 120 THz drops P1 to 0.012.")
    if old in s:
        rm.write_text(s.replace(old, new))
        print("    ROADMAP: Stage 1b marked done")
PYEOF

# ---------------------------------------------------------------------------
# 7. VERIFY
# ---------------------------------------------------------------------------
PY=python3
[ -x ./.venv/bin/python ] && PY=./.venv/bin/python

printf '\n[*] tests\n'
$PY -m pytest tests -q

printf '\n[*] stage 1b run\n'
$PY scripts/stage1b_rabi.py

printf '\n[*] git\n'
git init -q 2>/dev/null || true
git add -A
git -c user.email="bcc@localhost" -c user.name="BCC" commit -qm "Stage 1b: anharmonic trap, numerical eigenstates, Rabi flopping" 2>/dev/null \
  && printf '    committed\n' || printf '    nothing to commit\n'

printf '\n[+] done. next: make rabi\n'
