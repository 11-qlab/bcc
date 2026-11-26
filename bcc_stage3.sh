#!/usr/bin/env bash
# ---------------------------------------------------------------------------
#  BCC Stage 3 :: compute E_p from a Wannier Hamiltonian
#  Applies on top of Stage 2. Idempotent: safe to re-run.
#  Usage:  bash bcc_stage3.sh [project_dir]
# ---------------------------------------------------------------------------
set -euo pipefail

PROJECT_DIR="${1:-$HOME/projects/bcc}"
cd "$PROJECT_DIR" || { printf '[!] no such dir: %s\n' "$PROJECT_DIR" >&2; exit 1; }
[ -f src/bcc/qe.py ] || {
  printf '[!] Stage 2 not applied yet - run bcc_stage2.sh first\n' >&2; exit 1; }

printf '[*] patching %s\n' "$PROJECT_DIR"

printf '[*] tool check:\n'
for tool in wannier90.x pw2wannier90.x; do
  if command -v "$tool" >/dev/null 2>&1; then
    printf '    %-16s found at %s\n' "$tool" "$(command -v "$tool")"
  else
    printf '    %-16s MISSING\n' "$tool"
  fi
done

# ---------------------------------------------------------------------------
# 1. WANNIER HAMILTONIAN -> INTERBAND VELOCITY -> E_p
# ---------------------------------------------------------------------------
cat > src/bcc/wannier.py <<'BCC_EOF'
"""Interband momentum matrix elements from a Wannier Hamiltonian.

Wannier90 writes H(R) — the Hamiltonian in the maximally-localised Wannier
basis, on real-space lattice vectors. That is enough to get E_p without any
further quantum-chemistry machinery, because the velocity operator is the
k-derivative of the Hamiltonian:

    H(k) = sum_R H(R) exp(i k.R)
    v(k) = (1/hbar) dH/dk = (i/hbar) sum_R R H(R) exp(i k.R)

and the interband momentum matrix element is p_cv = m0 * v_cv, giving

    E_p = 2 |p_cv|^2 / m0 = 2 m0 |v_cv|^2.

This is the quantity materials.py has been guessing at 22 eV. Everything
here is exact given H(R); the approximations are the Wannier interpolation
and the choice of the two bands.

_hr.dat format (wannier90):
    line 1        comment
    line 2        num_wann
    line 3        nrpts
    next lines    degeneracies, 15 integers per line
    then          nrpts * num_wann^2 lines of: R1 R2 R3 i j Re Im   (eV)
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .constants import E_CHARGE, HBAR, M_E


@dataclass
class WannierHamiltonian:
    """H(R) plus the lattice it lives on."""

    r_vectors: np.ndarray      # (nrpts, 3) integer lattice vectors
    h_r: np.ndarray            # (nrpts, n, n) complex, eV
    lattice: np.ndarray        # (3, 3) rows are a1, a2, a3 in metres

    @property
    def n_wann(self) -> int:
        return self.h_r.shape[1]


def read_hr(path: str | Path, lattice: np.ndarray) -> WannierHamiltonian:
    """Parse a wannier90 _hr.dat file. `lattice` is in metres."""
    lines = Path(path).read_text().splitlines()
    if len(lines) < 3:
        raise ValueError(f"{path}: too short to be an _hr.dat file")

    n_wann = int(lines[1].split()[0])
    nrpts = int(lines[2].split()[0])

    # degeneracies occupy ceil(nrpts/15) lines
    n_deg_lines = (nrpts + 14) // 15
    body = lines[3 + n_deg_lines:]

    r_vectors = np.zeros((nrpts, 3), dtype=int)
    h_r = np.zeros((nrpts, n_wann, n_wann), dtype=complex)
    seen = np.zeros(nrpts, dtype=bool)

    for line in body:
        parts = line.split()
        if len(parts) < 7:
            continue
        r1, r2, r3 = (int(v) for v in parts[0:3])
        i, j = int(parts[3]) - 1, int(parts[4]) - 1
        value = float(parts[5]) + 1j * float(parts[6])
        # find or create the R index
        match = np.where((r_vectors == (r1, r2, r3)).all(axis=1) & seen)[0]
        if match.size:
            idx = int(match[0])
        else:
            idx = int(np.argmax(~seen)) if not seen.all() else 0
            r_vectors[idx] = (r1, r2, r3)
            seen[idx] = True
        h_r[idx, i, j] = value

    return WannierHamiltonian(r_vectors, h_r, np.asarray(lattice, dtype=float))


def hamiltonian_at_k(w: WannierHamiltonian, k_frac: np.ndarray) -> np.ndarray:
    """H(k) in eV, for k in fractional (reduced) coordinates."""
    phases = np.exp(2j * np.pi * (w.r_vectors @ np.asarray(k_frac, dtype=float)))
    return np.einsum("r,rij->ij", phases, w.h_r)


def velocity_at_k(w: WannierHamiltonian, k_frac: np.ndarray) -> np.ndarray:
    """Velocity matrix elements in m/s, shape (3, n, n)."""
    phases = np.exp(2j * np.pi * (w.r_vectors @ np.asarray(k_frac, dtype=float)))
    r_cart = w.r_vectors @ w.lattice          # metres
    h_j = w.h_r * E_CHARGE                    # joules
    v = np.zeros((3, w.n_wann, w.n_wann), dtype=complex)
    for axis in range(3):
        v[axis] = (1j / HBAR) * np.einsum("r,rij,r->ij", r_cart[:, axis], h_j, phases)
    return v


def kane_energy_ev(v_cv_m_per_s: complex) -> float:
    """E_p = 2 m0 |v_cv|^2, in eV."""
    return 2.0 * M_E * abs(v_cv_m_per_s) ** 2 / E_CHARGE


def band_indices_at_k(w: WannierHamiltonian, k_frac: np.ndarray) -> np.ndarray:
    """Eigenvalues at k, in eV, sorted."""
    return np.linalg.eigvalsh(hamiltonian_at_k(w, k_frac))


def ep_at_k(w: WannierHamiltonian, k_frac: np.ndarray, valence: int, conduction: int) -> dict:
    """E_p between two Wannier bands at one k point.

    `valence` and `conduction` are 0-based band indices, matching the order
    wannier90 uses, not an energy ordering.
    """
    h = hamiltonian_at_k(w, k_frac)
    _, vecs = np.linalg.eigh(h)
    v = velocity_at_k(w, k_frac)

    a, b = vecs[:, valence], vecs[:, conduction]
    v_cv = np.array([a.conj() @ v[axis] @ b for axis in range(3)])
    magnitude = float(np.linalg.norm(v_cv))

    return {
        "k_frac": [float(x) for x in np.asarray(k_frac, dtype=float)],
        "v_cv_m_per_s": magnitude,
        "ep_ev": kane_energy_ev(magnitude),
        "e_valence_ev": float(np.real(a.conj() @ h @ a)),
        "e_conduction_ev": float(np.real(b.conj() @ h @ b)),
    }
BCC_EOF

# ---------------------------------------------------------------------------
# 2. DRIVER: _hr.dat -> E_p -> field requirement
# ---------------------------------------------------------------------------
cat > scripts/compute_ep.py <<'BCC_EOF'
#!/usr/bin/env python3
"""Compute E_p from a Wannier90 _hr.dat file.

    python3 scripts/compute_ep.py si --k 0 0 0 --valence 3 --conduction 4
    python3 scripts/compute_ep.py mos2 --k 0.3333 0.3333 0 --valence 12 --conduction 13

This replaces the guessed 22 eV with a number computed from your own
Hamiltonian. The interband velocity comes from the k-derivative of H(R),
so no further quantum-chemistry step is needed once wannier90 has run.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from bcc import bands, wannier  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]

# lattice constants in Angstrom, as used in the QE inputs
LATTICE = {
    "si": {"a": 5.43, "c": 5.43, "cubic": True},
    "mos2": {"a": 3.16, "c": 20.0, "cubic": False},
}


def cell_for(name: str) -> np.ndarray:
    spec = LATTICE[name]
    a, c = spec["a"] * 1e-10, spec["c"] * 1e-10
    if spec["cubic"]:                       # fcc primitive vectors
        return np.array([[-a / 2, 0.0, a / 2], [0.0, a / 2, a / 2], [-a / 2, a / 2, 0.0]])
    return np.array([[a, 0.0, 0.0], [-a / 2, a * np.sqrt(3) / 2, 0.0], [0.0, 0.0, c]])


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("material", choices=sorted(LATTICE))
    ap.add_argument("--hr", default=None, help="path to _hr.dat (default qe/<material>_hr.dat)")
    ap.add_argument("--k", nargs=3, type=float, default=[0.0, 0.0, 0.0],
                    help="k point in fractional coordinates")
    ap.add_argument("--valence", type=int, required=True, help="0-based valence band index")
    ap.add_argument("--conduction", type=int, required=True, help="0-based conduction band index")
    args = ap.parse_args()

    hr = Path(args.hr) if args.hr else ROOT / "qe" / f"{args.material}_hr.dat"
    if not hr.exists():
        print(f"[!] {hr} not found")
        print("    run wannier90 first - see qe/wannier/README.md")
        return 2

    w = wannier.read_hr(hr, cell_for(args.material))
    if max(args.valence, args.conduction) >= w.n_wann:
        print(f"[!] band index out of range: this file has {w.n_wann} Wannier functions")
        return 3

    result = wannier.ep_at_k(w, np.array(args.k), args.valence, args.conduction)
    gap = result["e_conduction_ev"] - result["e_valence_ev"]

    print(f"Wannier functions : {w.n_wann}")
    print(f"k point           : {result['k_frac']}")
    print(f"band gap at k     : {gap:.4f} eV")
    print(f"|v_cv|            : {result['v_cv_m_per_s']:.4e} m/s")
    print(f"E_p (computed)    : {result['ep_ev']:.3f} eV")

    if gap > 0:
        dipole = bands.interband_dipole_m(gap, result["ep_ev"])
        field = bands.field_for_pi_pulse_vm(gap, dipole, 1.0)
        dipole_assumed = bands.interband_dipole_m(gap, 22.0)
        field_assumed = bands.field_for_pi_pulse_vm(gap, dipole_assumed, 1.0)
        print(f"\n  with this E_p   : dipole {dipole * 1e9:.3f} nm, field {field / 1e9:.2f} GV/m")
        print(f"  with E_p = 22   : dipole {dipole_assumed * 1e9:.3f} nm, "
              f"field {field_assumed / 1e9:.2f} GV/m")
        print(f"  the assumed value was optimistic by {field_assumed / field:.1f}x")

    out = ROOT / "results" / f"ep_{args.material}.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(result, indent=2))
    print(f"\nwritten -> {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
BCC_EOF

# ---------------------------------------------------------------------------
# 3. INPUT GENERATOR: nscf, .win, pw2wannier90
# ---------------------------------------------------------------------------
cat > scripts/wannier_inputs.py <<'BCC_EOF'
#!/usr/bin/env python3
"""Write the Wannier90 inputs needed to compute E_p from first principles.

    python3 scripts/wannier_inputs.py

Creates qe/wannier/ with, per material:

    {prefix}_nscf.in          dense uniform grid, more empty bands
    {prefix}.win              Wannier90 control file
    {prefix}_wannier_pp.in    pw2wannier90 input

Run order (all from qe/wannier/):

    wannier90.x -pp si
    pw2wannier90.x < si_wannier_pp.in
    wannier90.x si
    python3 ../../scripts/compute_ep.py si --k 0 0 0 --valence 3 --conduction 4

These inputs have not been run here: wannier90 is not installed in the
sandbox that wrote them. The projection guesses and the mp_grid are the two
things most likely to need adjusting; wannier90 prints a spread and a
disentanglement report that tell you whether they worked.
"""

from __future__ import annotations

import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "qe" / "wannier"

NSCF_SI = """&CONTROL
  calculation = 'nscf'
  prefix = 'si'
  outdir = '../tmp'
  pseudo_dir = '../pseudo'
/
&SYSTEM
  ibrav = 2
  celldm(1) = 10.26
  nat = 2
  ntyp = 1
  ecutwfc = 40.0
  ecutrho = 320.0
  nbnd = 16
  nosym = .true.
  noinv = .true.
/
&ELECTRONS
  conv_thr = 1.0d-10
/
ATOMIC_SPECIES
  Si 28.0855 Si.pbe-n-kjpaw_psl.1.0.0.UPF
ATOMIC_POSITIONS alat
  Si 0.00 0.00 0.00
  Si 0.25 0.25 0.25
K_POINTS automatic
  4 4 4 0 0 0
"""

NSCF_MOS2 = """&CONTROL
  calculation = 'nscf'
  prefix = 'mos2'
  outdir = '../tmp'
  pseudo_dir = '../pseudo'
/
&SYSTEM
  ibrav = 4
  celldm(1) = 5.972
  celldm(3) = 6.33
  nat = 3
  ntyp = 2
  ecutwfc = 45.0
  ecutrho = 360.0
  nbnd = 26
  nosym = .true.
  noinv = .true.
  occupations = 'fixed'
/
&ELECTRONS
  conv_thr = 1.0d-10
/
ATOMIC_SPECIES
  Mo 95.95 Mo.pbe-spn-kjpaw_psl.1.0.0.UPF
  S   32.06 S.pbe-n-kjpaw_psl.1.0.0.UPF
ATOMIC_POSITIONS crystal
  Mo 0.3333 0.6667 0.5000
  S  0.6667 0.3333 0.4205
  S  0.6667 0.3333 0.5795
K_POINTS automatic
  6 6 1 0 0 0
"""

PP_TEMPLATE = """&inputpp
  outdir = '../tmp'
  prefix = '{prefix}'
  seedname = '{prefix}'
  write_mmn = .true.
  write_amn = .true.
  write_unk = .false.
/
"""


def kmesh(n1: int, n2: int, n3: int) -> str:
    lines = []
    for i in range(n1):
        for j in range(n2):
            for k in range(n3):
                lines.append(f"  {i / n1:.8f}  {j / n2:.8f}  {k / n3:.8f}")
    return "\n".join(lines)


def win_file(prefix: str, num_wann: int, grid: tuple[int, int, int],
             projections: list[str], frozen_max: float | None = None) -> str:
    n1, n2, n3 = grid
    text = [
        f"num_wann = {num_wann}",
        "num_iter = 300",
        "num_print_cycles = 50",
        "conv_window = 3",
        "",
        f"mp_grid = {n1} {n2} {n3}",
        "",
        "begin kpoints",
        kmesh(n1, n2, n3),
        "end kpoints",
        "",
        "begin projections",
        *projections,
        "end projections",
        "",
        "write_hr = .true.",
        "write_xyz = .true.",
        "bands_plot = .false.",
        "spinors = .false.",
    ]
    if frozen_max is not None:
        text += ["", "dis_win_max = 40.0", f"dis_froz_max = {frozen_max:.2f}", "dis_num_iter = 500"]
    return "\n".join(text) + "\n"


CASES = {
    "si": {
        "nscf": NSCF_SI,
        "num_wann": 8,
        "grid": (4, 4, 4),
        "projections": ["Si: sp3"],
        "frozen_max": None,
    },
    "mos2": {
        "nscf": NSCF_MOS2,
        "num_wann": 13,
        "grid": (6, 6, 1),
        "projections": ["Mo: d", "S: p"],
        "frozen_max": 6.0,
    },
}

README = """# Wannier90 inputs

Purpose: compute E_p, the interband momentum matrix element, instead of
assuming 22 eV.

    wannier90.x -pp {p}
    pw2wannier90.x < {p}_wannier_pp.in
    wannier90.x {p}
    python3 ../../scripts/compute_ep.py {p} --k <K> --valence <v> --conduction <c>

Prerequisites: `wannier90.x` and `pw2wannier90.x` on PATH. The first comes
from the wannier90 package; the second is built as part of Quantum ESPRESSO
and is only present if QE was compiled with Wannier90 support.

What to check in the wannier90 output:

  - Final spread. For silicon sp3, a few tens of A^2 is normal. A spread in
    the hundreds means the projections did not capture the manifold.
  - The disentanglement report (MoS2 only). If Omega_I does not fall, raise
    dis_num_iter or move dis_froz_max.
  - That the interpolated bands match the DFT bands. If they do not, H(R) is
    not describing the bands you think it is, and E_p will be wrong.

The .win files here use projection guesses and a 4x4x4 (Si) or 6x6x1 (MoS2)
mesh. Both are starting points. Converging E_p means raising the mesh until
E_p stops moving - a few percent is typical between 4x4x4 and 8x8x8.
"""


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    for prefix, case in CASES.items():
        (OUT / f"{prefix}_nscf.in").write_text(case["nscf"])
        (OUT / f"{prefix}.win").write_text(
            win_file(prefix, case["num_wann"], case["grid"],
                     case["projections"], case["frozen_max"])
        )
        (OUT / f"{prefix}_wannier_pp.in").write_text(PP_TEMPLATE.format(prefix=prefix))
    (OUT / "README.md").write_text(README.format(p="si"))

    print(f"wrote {len(CASES) * 3 + 1} files to {OUT}")
    for prefix in CASES:
        print(f"  {prefix}_nscf.in, {prefix}.win, {prefix}_wannier_pp.in")

    missing = [t for t in ("wannier90.x", "pw2wannier90.x") if shutil.which(t) is None]
    if missing:
        print(f"\n[!] not on PATH: {', '.join(missing)}")
        print("    wannier90.x    : apt install wannier90")
        print("    pw2wannier90.x : shipped with Quantum ESPRESSO if it was built")
        print("                     with Wannier90 support; check with")
        print("                     dpkg -L quantum-espresso | grep wannier")
    else:
        print("\n[+] both Wannier90 tools found")


if __name__ == "__main__":
    sys.exit(main())
BCC_EOF

# ---------------------------------------------------------------------------
# 4. TESTS: velocity operator against an analytic chain
# ---------------------------------------------------------------------------
cat > tests/test_wannier.py <<'BCC_EOF'
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from bcc import wannier  # noqa: E402
from bcc.constants import E_CHARGE, HBAR, M_E  # noqa: E402

A = 5.43e-10
CELL = np.array([[A, 0, 0], [0, A, 0], [0, 0, 20e-10]])
T_HOP = 3.0          # eV


def build_chain() -> wannier.WannierHamiltonian:
    """Two-band chain: H(0)=diag(0,2), H(+-1) has off-diagonal hopping t."""
    r = np.array([[0, 0, 0], [1, 0, 0], [-1, 0, 0]])
    h = np.zeros((3, 2, 2), dtype=complex)
    h[0] = np.diag([0.0, 2.0])
    h[1][0, 1] = h[1][1, 0] = T_HOP
    h[2][0, 1] = h[2][1, 0] = T_HOP
    return wannier.WannierHamiltonian(r, h, CELL)


def test_hamiltonian_at_k_matches_the_analytic_dispersion():
    w = build_chain()
    k = np.array([0.125, 0, 0])          # ka = pi/4
    h = wannier.hamiltonian_at_k(w, k)
    expected_coupling = 2 * T_HOP * np.cos(np.pi / 4)
    assert abs(h[0, 1]) == pytest.approx(expected_coupling, rel=1e-12)


def test_velocity_matches_two_t_a_over_hbar():
    w = build_chain()
    k = np.array([0.25, 0, 0])           # ka = pi/2, maximum velocity
    v = wannier.velocity_at_k(w, k)
    expected = 2 * T_HOP * E_CHARGE * A / HBAR
    assert abs(v[0][0, 1]) == pytest.approx(expected, rel=1e-12)


def test_velocity_vanishes_at_the_zone_centre():
    w = build_chain()
    v = wannier.velocity_at_k(w, np.array([0.0, 0.0, 0.0]))
    assert abs(v[0][0, 1]) == pytest.approx(0.0, abs=1e-3)


def test_kane_energy_from_velocity():
    w = build_chain()
    v = wannier.velocity_at_k(w, np.array([0.25, 0, 0]))
    ep = wannier.kane_energy_ev(abs(v[0][0, 1]))
    expected = 2 * M_E * (2 * T_HOP * E_CHARGE * A / HBAR) ** 2 / E_CHARGE
    assert ep == pytest.approx(expected, rel=1e-12)


def test_read_hr_round_trips_a_written_file(tmp_path):
    text = ["synthetic", " 2", " 3", "   1   1   1"]
    entries = [
        (0, 0, 0, 1, 1, 0.0, 0.0), (0, 0, 0, 2, 2, 2.0, 0.0),
        (1, 0, 0, 1, 2, T_HOP, 0.0), (1, 0, 0, 2, 1, T_HOP, 0.0),
        (-1, 0, 0, 1, 2, T_HOP, 0.0), (-1, 0, 0, 2, 1, T_HOP, 0.0),
    ]
    for r1, r2, r3, i, j, re, im in entries:
        text.append(f"  {r1:3d}{r2:3d}{r3:3d}{i:3d}{j:3d}{re:14.8f}{im:14.8f}")
    path = tmp_path / "si_hr.dat"
    path.write_text("\n".join(text) + "\n")

    w = wannier.read_hr(path, CELL)
    assert w.n_wann == 2
    assert w.r_vectors.shape == (3, 3)
    assert w.h_r[0, 1, 1] == pytest.approx(2.0)
    v = wannier.velocity_at_k(w, np.array([0.25, 0, 0]))
    assert abs(v[0][0, 1]) == pytest.approx(2 * T_HOP * E_CHARGE * A / HBAR, rel=1e-12)


def test_ep_at_k_reports_a_positive_gap_for_a_split_pair(tmp_path):
    text = ["synthetic", " 2", " 3", "   1   1   1",
            "    0    0    0    1    1   0.00000000   0.00000000",
            "    0    0    0    2    2   2.00000000   0.00000000",
            "    1    0    0    1    2   0.50000000   0.00000000",
            "    1    0    0    2    1   0.50000000   0.00000000",
            "   -1    0    0    1    2   0.50000000   0.00000000",
            "   -1    0    0    2    1   0.50000000   0.00000000"]
    path = tmp_path / "hr.dat"
    path.write_text("\n".join(text) + "\n")
    w = wannier.read_hr(path, CELL)
    result = wannier.ep_at_k(w, np.array([0.0, 0.0, 0.0]), 0, 1)
    assert result["e_conduction_ev"] > result["e_valence_ev"]
    assert result["ep_ev"] >= 0.0
BCC_EOF

# ---------------------------------------------------------------------------
# 5. VERIFY
# ---------------------------------------------------------------------------
PY=python3
[ -x ./.venv/bin/python ] && PY=./.venv/bin/python

printf '\n[*] tests\n'
$PY -m pytest tests -q

printf '\n[*] generating Wannier90 inputs\n'
$PY scripts/wannier_inputs.py

printf '\n[*] git\n'
git init -q 2>/dev/null || true
git add -A
git -c user.email="bcc@localhost" -c user.name="BCC" commit -qm "Stage 3: E_p from the Wannier Hamiltonian" 2>/dev/null \
  && printf '    committed\n' || printf '    nothing to commit\n'

printf '\n[+] done. next: cd qe/wannier && wannier90.x -pp si\n'
