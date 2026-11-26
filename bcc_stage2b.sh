#!/usr/bin/env bash
# ---------------------------------------------------------------------------
#  BCC Stage 2b :: drive the Quantum ESPRESSO chain end to end
#  Applies on top of Stage 2. Idempotent: safe to re-run.
#  Usage:  bash bcc_stage2b.sh [project_dir]
# ---------------------------------------------------------------------------
set -euo pipefail

PROJECT_DIR="${1:-$HOME/projects/bcc}"
cd "$PROJECT_DIR" || { printf '[!] no such dir: %s\n' "$PROJECT_DIR" >&2; exit 1; }
[ -f src/bcc/qe.py ] || {
  printf '[!] Stage 2 not applied yet - run bcc_stage2.sh first\n' >&2; exit 1; }

printf '[*] patching %s\n' "$PROJECT_DIR"

# ---------------------------------------------------------------------------
# 1. DRIVER
# ---------------------------------------------------------------------------
cat > scripts/run_qe.py <<'BCC_EOF'
#!/usr/bin/env python3
"""Run the Quantum ESPRESSO chain for one Stage 2 material.

    python3 scripts/run_qe.py si
    python3 scripts/run_qe.py mos2 --occupied 13

Four steps, each checked before the next starts:

    1. pw.x scf      -> charge density
    2. pw.x bands    -> eigenvalues on a k-path
    3. bands.x       -> .gnu file
    4. parse         -> gap, direct/indirect, effective masses

Every step is verified by looking for "JOB DONE" in the output rather than
trusting the exit code, because QE exits 0 on some input errors.
"""

from __future__ import annotations

import argparse
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from bcc import qe  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]

CASES = {
    "si": {"prefix": "si", "lattice_angstrom": 5.43, "occupied": 4},
    "mos2": {"prefix": "mos2", "lattice_angstrom": 3.16, "occupied": 13},
}


def required_pseudos(workdir: Path, prefix: str) -> list[str]:
    """UPF names declared in the ATOMIC_SPECIES block of the scf input."""
    text = (workdir / f"{prefix}_scf.in").read_text()
    names = []
    in_block = False
    for line in text.splitlines():
        if line.strip().startswith("ATOMIC_SPECIES"):
            in_block = True
            continue
        if in_block:
            stripped = line.strip()
            if not stripped or stripped.startswith(("ATOMIC_POSITIONS", "K_POINTS", "&")):
                break
            parts = line.split()
            if len(parts) >= 3:
                names.append(parts[2])
    return names


def run_step(cmd: list[str], stdin_path: Path, stdout_path: Path, label: str) -> bool:
    print(f"  -> {label}: {' '.join(cmd)} < {stdin_path.name}")
    with stdin_path.open() as fin, stdout_path.open("w") as fout:
        proc = subprocess.run(cmd, stdin=fin, stdout=fout, stderr=subprocess.STDOUT)
    text = stdout_path.read_text(errors="replace")
    if "JOB DONE" not in text:
        print(f"  [!] {label} did not finish. Last lines of {stdout_path.name}:")
        for line in text.strip().splitlines()[-6:]:
            print(f"      {line}")
        return False
    return True


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("material", choices=sorted(CASES))
    ap.add_argument("--workdir", default=str(ROOT / "qe"))
    ap.add_argument("--occupied", type=int, default=None)
    ap.add_argument("--check", action="store_true", help="only check prerequisites")
    args = ap.parse_args()

    case = CASES[args.material]
    prefix = case["prefix"]
    workdir = Path(args.workdir)
    occupied = args.occupied or case["occupied"]

    missing_tools = [t for t in ("pw.x", "bands.x") if shutil.which(t) is None]
    if missing_tools:
        print(f"[!] not on PATH: {', '.join(missing_tools)}")
        print("    Debian/Kali: apt install quantum-espresso")
        return 2

    missing = [p for p in required_pseudos(workdir, prefix) if not (workdir / "pseudo" / p).exists()]
    if missing:
        print("[!] missing pseudopotential files in qe/pseudo/:")
        for name in missing:
            print(f"      {name}")
        print("    Get them from https://pseudopotentials.quantum-espresso.org/")
        print("    (or edit the ATOMIC_SPECIES line to match a UPF you already have)")
        return 3

    print(f"[*] {args.material}: {prefix}, {occupied} occupied bands")
    if args.check:
        print("[+] prerequisites OK")
        return 0

    (workdir / "tmp").mkdir(exist_ok=True)
    steps = [
        (["pw.x"], f"{prefix}_scf.in", f"{prefix}_scf.out", "scf"),
        (["pw.x"], f"{prefix}_bands.in", f"{prefix}_bands.out", "bands"),
        (["bands.x"], f"{prefix}_bands_pp.in", f"{prefix}_bands_pp.out", "bands.x"),
    ]
    for cmd, inp, outp, label in steps:
        if not run_step(cmd, workdir / inp, workdir / outp, label):
            return 4

    gnu = workdir / f"{prefix}.bands.dat.gnu"
    if not gnu.exists():
        print(f"[!] {gnu.name} was not produced by bands.x")
        return 5

    bands = qe.read_gnu(gnu)
    gap = qe.band_gap(bands, occupied)
    k_scale = qe.k_scale_from_lattice(case["lattice_angstrom"] * 1e-10)

    cbm = int(abs(bands[occupied][:, 1] - gap["cbm_ev"]).argmin())
    vbm = int(abs(bands[occupied - 1][:, 1] - gap["vbm_ev"]).argmin())
    m_e = qe.effective_mass(bands[occupied], cbm, k_scale)
    m_h = qe.effective_mass(bands[occupied - 1], vbm, k_scale)

    result = {
        "material": args.material,
        "gap_ev": gap["gap_ev"],
        "direct": gap["direct"],
        "vbm_ev": gap["vbm_ev"],
        "cbm_ev": gap["cbm_ev"],
        "delta_k": gap["delta_k"],
        "m_electron": m_e,
        "m_hole": m_h,
        "occupied": occupied,
    }

    out = ROOT / "results" / f"dft_{args.material}.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(result, indent=2))

    print(f"\n  gap      : {gap['gap_ev']:.4f} eV")
    print(f"  direct   : {'yes' if gap['direct'] else 'NO'}")
    print(f"  m* e     : {m_e:.4f} m0")
    print(f"  m* h     : {m_h:.4f} m0")
    print(f"\n  paste into materials.py:")
    print(f'    Material(name="{args.material}", gap_ev={gap["gap_ev"]:.3f}, '
          f'ep_ev=22.0, m_star={m_e:.3f}, ...)')
    print(f"\nwritten -> {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
BCC_EOF

# ---------------------------------------------------------------------------
# 2. TESTS (mock pw.x / bands.x, so the chain is exercised without QE)
# ---------------------------------------------------------------------------
cat > tests/test_run_qe.py <<'BCC_EOF'
"""Exercise the QE driver with mock pw.x / bands.x executables.

The real codes are not installable here, but the driver's control flow,
prerequisite checks and parsing are all testable: the mocks behave like QE
from the driver's point of view (print JOB DONE, write a .gnu file).
"""

import os
import stat
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import qe_inputs  # noqa: E402
import run_qe  # noqa: E402

MAKE_GNU = '''
import sys
import numpy as np

path, gap, mass = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
HBAR, M_E, E_CHARGE = 1.054571817e-34, 9.1093837015e-31, 1.602176634e-19
k_scale = 2 * np.pi / 5.43e-10
coeff = HBAR**2 * k_scale**2 / (2 * mass * M_E) / E_CHARGE
k = np.linspace(0.0, 0.5, 21)
lines = []
for band in (-coeff * k**2, gap + coeff * k**2):
    lines += [f"{ki:.6f} {ei:.6f}" for ki, ei in zip(k, band)]
    lines.append("")
open(path, "w").write("\\n".join(lines))
'''


def build_workdir(tmp_path: Path) -> Path:
    workdir = tmp_path / "qe"
    workdir.mkdir()
    (workdir / "pseudo").mkdir()
    (workdir / "tmp").mkdir()
    for name, text in qe_inputs.FILES.items():
        (workdir / name).write_text(text)
    for upf in run_qe.required_pseudos(workdir, "si"):
        (workdir / "pseudo" / upf).write_text("")
    return workdir


def build_mocks(tmp_path: Path, gap: float, mass: float) -> Path:
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    maker = tmp_path / "make_gnu.py"
    maker.write_text(MAKE_GNU)

    pw = bin_dir / "pw.x"
    pw.write_text("#!/usr/bin/env bash\ncat > /dev/null\necho '     JOB DONE.'\n")

    bands = bin_dir / "bands.x"
    bands.write_text(
        "#!/usr/bin/env bash\n"
        "cat > /dev/null\n"
        f"'{sys.executable}' '{maker}' si.bands.dat.gnu {gap} {mass}\n"
        "echo '     JOB DONE.'\n"
    )
    for exe in (pw, bands):
        exe.chmod(exe.stat().st_mode | stat.S_IEXEC)
    return bin_dir


@pytest.fixture()
def env_with_mocks(tmp_path, monkeypatch):
    bin_dir = build_mocks(tmp_path, gap=1.12, mass=0.26)
    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}{os.environ['PATH']}")
    return bin_dir


def test_missing_tools_are_reported(tmp_path, monkeypatch):
    monkeypatch.setenv("PATH", str(tmp_path / "empty"))
    workdir = build_workdir(tmp_path)
    monkeypatch.setattr(sys, "argv", ["run_qe.py", "si", "--workdir", str(workdir)])
    assert run_qe.main() == 2


def test_missing_pseudo_is_reported(tmp_path, env_with_mocks, monkeypatch):
    workdir = build_workdir(tmp_path)
    for upf in run_qe.required_pseudos(workdir, "si"):
        (workdir / "pseudo" / upf).unlink()
    monkeypatch.setattr(sys, "argv", ["run_qe.py", "si", "--workdir", str(workdir)])
    assert run_qe.main() == 3


def test_full_chain_parses_the_gap_and_mass(tmp_path, env_with_mocks, monkeypatch):
    workdir = build_workdir(tmp_path)
    monkeypatch.chdir(workdir)          # bands.x mock writes into cwd
    # the mock writes two bands, so one is occupied
    monkeypatch.setattr(
        sys, "argv", ["run_qe.py", "si", "--workdir", str(workdir), "--occupied", "1"]
    )
    assert run_qe.main() == 0

    import json

    out = ROOT / "results" / "dft_si.json"
    assert out.exists()
    record = json.loads(out.read_text())
    assert record["gap_ev"] == pytest.approx(1.12, abs=1e-6)
    assert record["direct"] is True
    assert record["m_electron"] == pytest.approx(0.26, rel=1e-3)
    out.unlink()


def test_required_pseudos_are_parsed_from_the_input(tmp_path):
    workdir = build_workdir(tmp_path)
    names = run_qe.required_pseudos(workdir, "si")
    assert names == ["Si.pbe-n-rrkjus_psl.1.0.0.UPF"]
    mos2 = run_qe.required_pseudos(workdir, "mos2")
    assert len(mos2) == 2
BCC_EOF

# ---------------------------------------------------------------------------
# 3. NOTES
# ---------------------------------------------------------------------------
cat > docs/stage2-notes.md <<'BCC_EOF'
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
BCC_EOF

python3 - <<'PYEOF'
import pathlib

mk = pathlib.Path("Makefile")
if mk.exists():
    s = mk.read_text()
    if "\nqe-check:" not in s:
        s = s.replace(".PHONY: help table demo rabi dephasing screen qe-inputs test lint clean",
                      ".PHONY: help table demo rabi dephasing screen qe-inputs qe-check test lint clean")
        s = s.replace(
            '\t@echo "make qe-inputs - write Quantum ESPRESSO inputs"',
            '\t@echo "make qe-inputs - write Quantum ESPRESSO inputs"\n'
            '\t@echo "make qe-check  - verify pw.x and pseudopotentials"')
        if not s.endswith("\n"):
            s += "\n"
        s += "\nqe-check:\n\t$(PY) scripts/run_qe.py si --check\n\t$(PY) scripts/run_qe.py mos2 --check\n"
        mk.write_text(s)
        print("    Makefile: qe-check target added")
PYEOF

# ---------------------------------------------------------------------------
# VERIFY
# ---------------------------------------------------------------------------
PY=python3
[ -x ./.venv/bin/python ] && PY=./.venv/bin/python

printf '\n[*] tests\n'
$PY -m pytest tests -q

printf '\n[*] prerequisites\n'
$PY scripts/run_qe.py si --check || printf '    (expected until pw.x and the UPF files are in place)\n'

printf '\n[*] git\n'
git init -q 2>/dev/null || true
git add -A
git -c user.email="bcc@localhost" -c user.name="BCC" commit -qm "Stage 2b: QE driver with prerequisite checks and mock-tested chain" 2>/dev/null \
  && printf '    committed\n' || printf '    nothing to commit\n'

printf '\n[+] done. next: make qe-check, then scripts/run_qe.py si\n'
