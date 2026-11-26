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
