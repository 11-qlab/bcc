import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import fix_pseudo  # noqa: E402


def test_element_is_read_from_common_filename_styles(tmp_path):
    names = {
        "Si.pbe-n-rrkjus_psl.1.0.0.UPF": "Si",
        "Si_ONCV_PBE-1.2.upf": "Si",
        "Mo.pbe-spn-kjpaw_psl.1.0.0.UPF": "Mo",
        "S.pbe-n-kjpaw_psl.1.0.0.UPF": "S",
    }
    for name, expected in names.items():
        path = tmp_path / name
        path.write_text("")
        assert fix_pseudo.element_of(path) == expected, name


def test_element_falls_back_to_the_upf_header(tmp_path):
    path = tmp_path / "mystery_pseudo_file.UPF"
    path.write_text('<UPF version="2.0.1">\n <PP_HEADER element="Ge" .../>\n')
    assert fix_pseudo.element_of(path) == "Ge"


def test_inventory_groups_by_element(tmp_path):
    for name in ("Si.pbe-n-rrkjus_psl.1.0.0.UPF", "Si_ONCV_PBE-1.2.upf", "Mo.pbe-spn.UPF"):
        (tmp_path / name).write_text("")
    (tmp_path / "notes.txt").write_text("not a pseudopotential")
    found = fix_pseudo.inventory(tmp_path)
    assert sorted(found) == ["Mo", "Si"]
    assert len(found["Si"]) == 2


def test_rewrite_updates_the_species_line(tmp_path):
    inp = tmp_path / "si_scf.in"
    inp.write_text(
        "&SYSTEM\n/\nATOMIC_SPECIES\n  Si 28.0855 Si.pbe-n-rrkjus_psl.1.0.0.UPF\n"
        "ATOMIC_POSITIONS alat\n  Si 0.0 0.0 0.0\nK_POINTS automatic\n 8 8 8 0 0 0\n"
    )
    changes = fix_pseudo.rewrite_input(inp, {"Si": "Si_ONCV_PBE-1.2.upf"}, apply=True)
    assert len(changes) == 1
    assert "Si_ONCV_PBE-1.2.upf" in inp.read_text()
    # positions must not be touched
    assert "Si 0.0 0.0 0.0" in inp.read_text()


def test_rewrite_is_a_no_op_when_already_matching(tmp_path):
    inp = tmp_path / "si_scf.in"
    inp.write_text("ATOMIC_SPECIES\n  Si 28.0855 Si.pbe-n-rrkjus_psl.1.0.0.UPF\n\n")
    assert fix_pseudo.rewrite_input(inp, {"Si": "Si.pbe-n-rrkjus_psl.1.0.0.UPF"}, apply=True) == []


def test_dry_run_does_not_write(tmp_path):
    inp = tmp_path / "si_scf.in"
    original = "ATOMIC_SPECIES\n  Si 28.0855 old.UPF\n\n"
    inp.write_text(original)
    changes = fix_pseudo.rewrite_input(inp, {"Si": "new.UPF"}, apply=False)
    assert len(changes) == 1
    assert inp.read_text() == original
