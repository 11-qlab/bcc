import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import apply_dft  # noqa: E402


def write_run(tmp_path: Path, name: str, **fields) -> None:
    base = {
        "material": name,
        "gap_ev": 1.0,
        "direct": True,
        "vbm_ev": 0.0,
        "cbm_ev": 1.0,
        "delta_k": 0.0,
        "m_electron": 0.3,
        "m_hole": 0.4,
        "occupied": 4,
    }
    base.update(fields)
    (tmp_path / f"dft_{name}.json").write_text(json.dumps(base))


def test_silicon_run_is_flagged_as_ok(tmp_path):
    write_run(tmp_path, "si", gap_ev=0.578, direct=False, m_electron=0.953)
    rows = [apply_dft.compare(r) for r in apply_dft.load_dft(tmp_path)]
    assert len(rows) == 1
    assert rows[0]["material"] == "Silicon"
    assert rows[0]["status"] == "ok"
    assert rows[0]["delta_ev"] < 0          # PBE underestimates


def test_direct_gap_flows_into_the_screening_model(tmp_path):
    write_run(tmp_path, "mos2", gap_ev=1.74, direct=True, m_electron=0.45)
    rows = [apply_dft.compare(r) for r in apply_dft.load_dft(tmp_path)]
    assert rows[0]["screened_field_GV_per_m"] is not None
    assert rows[0]["screened_energy_aJ"] is not None


def test_indirect_run_does_not_produce_a_screened_field(tmp_path):
    write_run(tmp_path, "si", gap_ev=0.578, direct=False)
    rows = [apply_dft.compare(r) for r in apply_dft.load_dft(tmp_path)]
    assert rows[0]["screened_field_GV_per_m"] is None


def test_direct_indirect_flip_is_flagged(tmp_path):
    # silicon is indirect in the literature; a "direct" DFT result means trouble
    write_run(tmp_path, "si", gap_ev=0.578, direct=True)
    rows = [apply_dft.compare(r) for r in apply_dft.load_dft(tmp_path)]
    assert "MISMATCH" in rows[0]["status"]


def test_implausible_gap_difference_is_flagged(tmp_path):
    write_run(tmp_path, "mos2", gap_ev=3.2, direct=True)
    rows = [apply_dft.compare(r) for r in apply_dft.load_dft(tmp_path)]
    assert "CHECK" in rows[0]["status"]


def test_unknown_material_does_not_crash(tmp_path):
    write_run(tmp_path, "unobtainium", gap_ev=2.0, direct=True)
    rows = [apply_dft.compare(r) for r in apply_dft.load_dft(tmp_path)]
    assert rows[0]["status"] == "no literature entry"


def test_empty_results_directory(tmp_path):
    assert apply_dft.load_dft(tmp_path) == []
