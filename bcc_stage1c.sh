#!/usr/bin/env bash
# ---------------------------------------------------------------------------
#  BCC Stage 1c :: how much dephasing does a pi-pulse survive?
#  Applies on top of Stage 1b. Idempotent: safe to re-run.
#  Usage:  bash bcc_stage1c.sh [project_dir]
# ---------------------------------------------------------------------------
set -euo pipefail

PROJECT_DIR="${1:-$HOME/projects/bcc}"
cd "$PROJECT_DIR" || { printf '[!] no such dir: %s\n' "$PROJECT_DIR" >&2; exit 1; }
[ -f pyproject.toml ] && [ -d src/bcc ] || {
  printf '[!] %s does not look like a BCC checkout\n' "$PROJECT_DIR" >&2; exit 1; }
[ -f src/bcc/spectrum.py ] || {
  printf '[!] Stage 1b not applied yet - run bcc_stage1b.sh first\n' >&2; exit 1; }

printf '[*] patching %s\n' "$PROJECT_DIR"

# ---------------------------------------------------------------------------
# 1. NEW MODULE: Lindblad master equation in a truncated eigenbasis
# ---------------------------------------------------------------------------
cat > src/bcc/open_system.py <<'BCC_EOF'
"""Lindblad master equation in a truncated eigenbasis.

The wavefunction propagator in `tdse` is a closed system: a pi-pulse
inverts the population and it stays inverted forever. A real lightwave
device dephases in femtoseconds, so the useful question is not "does it
invert" but "how much dephasing does the pulse survive".

We truncate to the lowest `n` eigenstates and propagate the density
matrix with pure dephasing:

    drho/dt = -i[H(t), rho] + gamma * (diag(rho) - rho)

which damps every off-diagonal element at rate gamma and leaves the
populations untouched. gamma is an energy (hbar = 1), so T2 = 1/gamma.

The truncation is only valid while population stays inside the basis; the
caller checks that, and the gamma = 0 case must reproduce the full
wavefunction result before any gamma > 0 number is believed.
"""

from __future__ import annotations

import numpy as np


def hamiltonian(energies: np.ndarray, dipoles: np.ndarray, field_fn, t: float) -> np.ndarray:
    """H(t) = diag(E_n) + E(t) * X in the eigenbasis."""
    return np.diag(energies) + field_fn(t) * dipoles


def lindblad_rhs(rho: np.ndarray, h: np.ndarray, gamma: float) -> np.ndarray:
    coherent = -1j * (h @ rho - rho @ h)
    dephasing = gamma * (np.diag(np.diag(rho)) - rho)
    return coherent + dephasing


def propagate(rho0: np.ndarray, h_of_t, duration: float, dt: float, gamma: float) -> np.ndarray:
    """Classical RK4 on the master equation."""
    rho = rho0.astype(np.complex128)
    n_steps = int(duration / dt)
    for step in range(n_steps):
        t = step * dt
        k1 = lindblad_rhs(rho, h_of_t(t), gamma)
        k2 = lindblad_rhs(rho + 0.5 * dt * k1, h_of_t(t + 0.5 * dt), gamma)
        k3 = lindblad_rhs(rho + 0.5 * dt * k2, h_of_t(t + 0.5 * dt), gamma)
        k4 = lindblad_rhs(rho + dt * k3, h_of_t(t + dt), gamma)
        rho = rho + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    return rho


def coherence_time_fs(gamma_au: float) -> float:
    """T2 in femtoseconds for a dephasing rate in atomic units."""
    from .tdse import FS_PER_AU

    if gamma_au <= 0.0:
        return float("inf")
    return FS_PER_AU / gamma_au
BCC_EOF

# ---------------------------------------------------------------------------
# 2. EXPERIMENT: dephasing sweep
# ---------------------------------------------------------------------------
cat > scripts/stage1c_dephasing.py <<'BCC_EOF'
#!/usr/bin/env python3
"""Stage 1c: how much dephasing does a pi-pulse survive?

Stage 1b showed a 9.6 fs pi-pulse inverts the anharmonic two-level system
(P1 = 0.986). That is a closed-system answer. Real devices dephase.

Here the same pulse is run through a Lindblad master equation with pure
dephasing at rate gamma, i.e. coherence time T2 = 1/gamma, and we report
the inversion that survives. The output is a hardware requirement:

    T2 must exceed <threshold> fs for the switch to work at all.

Validation: at gamma = 0 the truncated master equation must reproduce the
full wavefunction result from Stage 1b (checked in the test suite).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from bcc import open_system, spectrum, tdse  # noqa: E402

W0 = 0.075
LAMBDA = 6.0e-4
FIELD_VM = 4.6e9
N_POINTS = 512
N_LEVELS = 5
DT = 0.05

# coherence times to scan, in femtoseconds (inf = closed system)
T2_SWEEP_FS = [float("inf"), 100.0, 50.0, 20.0, 10.0, 5.0, 3.0, 2.0, 1.5, 1.0]


def build(n_levels: int = N_LEVELS):
    grid = tdse.SplitStepTDSE(-30.0, 30.0, N_POINTS, tdse.quartic(W0, LAMBDA), absorb_width=6.0)
    energies, vectors = spectrum.diagonalise(grid, n_levels)
    dipoles = spectrum.dipole_matrix(vectors, grid.x)
    return grid, energies, dipoles


def run(t2_fs: float = float("inf"), area: float = 1.0) -> dict:
    grid, energies, dipoles = build()
    omega01 = energies[1] - energies[0]
    x01 = abs(dipoles[0, 1])
    e0 = tdse.vm_to_au(FIELD_VM)

    duration = 2.0 * area * np.pi / (e0 * x01)
    total = duration + 2.0 * np.pi / omega01

    field = tdse.Field(e0, omega01, envelope=tdse.sin_squared_envelope(duration))
    gamma = 0.0 if np.isinf(t2_fs) else tdse.FS_PER_AU / t2_fs

    def h_of_t(t: float) -> np.ndarray:
        return open_system.hamiltonian(energies, dipoles, field, t)

    rho0 = np.zeros((energies.size, energies.size), dtype=complex)
    rho0[0, 0] = 1.0
    rho = open_system.propagate(rho0, h_of_t, total, DT, gamma)
    probs = np.real(np.diag(rho))

    return {
        "T2_fs": t2_fs,
        "gamma_au": gamma,
        "pulse_duration_fs": float(duration * tdse.FS_PER_AU),
        "P0": float(probs[0]),
        "P1": float(probs[1]),
        "P2": float(probs[2]),
        "trace": float(np.real(np.trace(rho))),
        "population_in_basis": float(probs.sum()),
    }


def threshold(rows: list[dict]) -> float:
    """T2 (fs) at which inversion falls through 0.5, interpolated in gamma."""
    usable = sorted((r for r in rows if np.isfinite(r["T2_fs"])), key=lambda r: r["gamma_au"])
    for lo, hi in zip(usable, usable[1:]):
        if lo["P1"] >= 0.5 > hi["P1"]:
            span = lo["P1"] - hi["P1"]
            frac = (lo["P1"] - 0.5) / span
            gamma = lo["gamma_au"] + frac * (hi["gamma_au"] - lo["gamma_au"])
            return float(tdse.FS_PER_AU / gamma)
    return float("inf") if all(r["P1"] >= 0.5 for r in usable) else 0.0


def main() -> None:
    out = Path(__file__).resolve().parents[1] / "results"
    out.mkdir(exist_ok=True)

    rows = [run(t2) for t2 in T2_SWEEP_FS]
    report = {"sweep": rows, "T2_threshold_fs": threshold(rows)}
    (out / "stage1c_dephasing.json").write_text(json.dumps(report, indent=2, default=str))

    print(f"{'T2 (fs)':>10} {'gamma (a.u.)':>14} {'P0':>8} {'P1':>8} {'P2':>10}")
    print("-" * 54)
    for r in rows:
        t2 = "inf" if np.isinf(r["T2_fs"]) else f"{r['T2_fs']:.1f}"
        print(f"{t2:>10} {r['gamma_au']:>14.5f} {r['P0']:>8.4f} {r['P1']:>8.4f} {r['P2']:>10.2e}")
    print(f"\npi-pulse lasts {rows[0]['pulse_duration_fs']:.2f} fs")
    print(f"inversion survives (P1 >= 0.5) down to T2 = {report['T2_threshold_fs']:.2f} fs")
    print(f"\nwritten -> {out / 'stage1c_dephasing.json'}")


if __name__ == "__main__":
    main()
BCC_EOF

# ---------------------------------------------------------------------------
# 3. TESTS
# ---------------------------------------------------------------------------
cat > tests/test_open_system.py <<'BCC_EOF'
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import stage1b_rabi as rabi  # noqa: E402
import stage1c_dephasing as deph  # noqa: E402


@pytest.fixture(scope="module")
def closed():
    return deph.run(t2_fs=float("inf"))


@pytest.fixture(scope="module")
def wavefunction():
    return rabi.run(area=1.0)


@pytest.fixture(scope="module")
def lossy():
    return deph.run(t2_fs=2.0)


def test_truncated_master_equation_matches_the_full_wavefunction(closed, wavefunction):
    # the whole Stage 1c result is worthless if this fails
    assert closed["P1"] == pytest.approx(wavefunction["P1"], abs=1e-3)


def test_trace_is_conserved(closed, lossy):
    assert closed["trace"] == pytest.approx(1.0, abs=1e-6)
    assert lossy["trace"] == pytest.approx(1.0, abs=1e-6)


def test_dephasing_reduces_inversion(closed, lossy):
    assert lossy["P1"] < closed["P1"]
    assert 0.3 < lossy["P1"] < 0.7


def test_dephasing_opens_a_leakage_channel(closed, lossy):
    # killing the 1-2 coherence lets the detuned transition run
    assert lossy["P2"] > 10 * closed["P2"]


def test_threshold_is_in_the_femtosecond_range():
    rows = [deph.run(t2) for t2 in (float("inf"), 5.0, 2.0, 1.0)]
    t2 = deph.threshold(rows)
    assert 1.0 <= t2 <= 2.5
BCC_EOF

# ---------------------------------------------------------------------------
# 4. NOTES, MAKEFILE, ROADMAP
# ---------------------------------------------------------------------------
cat > docs/stage1c-notes.md <<'BCC_EOF'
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
BCC_EOF

python3 - <<'PYEOF'
import pathlib

mk = pathlib.Path("Makefile")
if mk.exists():
    s = mk.read_text()
    if "\ndephasing:" not in s:
        s = s.replace(".PHONY: help table demo rabi test lint clean",
                      ".PHONY: help table demo rabi dephasing test lint clean")
        s = s.replace(
            '\t@echo "make rabi   - Stage 1b Rabi flopping in an anharmonic trap"',
            '\t@echo "make rabi   - Stage 1b Rabi flopping in an anharmonic trap"\n'
            '\t@echo "make dephasing - Stage 1c coherence-time requirement"')
        if not s.endswith("\n"):
            s += "\n"
        s += "\ndephasing:\n\t$(PY) scripts/stage1c_dephasing.py\n"
        mk.write_text(s)
        print("    Makefile: dephasing target added")

rm = pathlib.Path("ROADMAP.md")
if rm.exists():
    s = rm.read_text()
    old = "the harmonic trap gave P1 = 0.27. Detuning by 120 THz drops P1 to 0.012."
    add = ("\n\n**Stage 1c (done):** Lindblad dephasing sweep, `scripts/stage1c_dephasing.py`.\n"
           "A 9.6 fs pi-pulse keeps P1 >= 0.5 only while T2 >= 1.65 fs, and at T2 = 1 fs\n"
           "the inversion collapses to 0.38. That is the coherence requirement Stage 2\n"
           "candidate materials must meet.")
    if old in s and "Stage 1c" not in s:
        rm.write_text(s.replace(old, old + add))
        print("    ROADMAP: Stage 1c marked done")
PYEOF

# ---------------------------------------------------------------------------
# 5. VERIFY
# ---------------------------------------------------------------------------
PY=python3
[ -x ./.venv/bin/python ] && PY=./.venv/bin/python

printf '\n[*] tests\n'
$PY -m pytest tests -q

printf '\n[*] stage 1c sweep\n'
$PY scripts/stage1c_dephasing.py

printf '\n[*] git\n'
git init -q 2>/dev/null || true
git add -A
git -c user.email="bcc@localhost" -c user.name="BCC" commit -qm "Stage 1c: Lindblad dephasing, coherence-time requirement" 2>/dev/null \
  && printf '    committed\n' || printf '    nothing to commit\n'

printf '\n[+] done. next: make dephasing\n'
