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


def _win_cell(path: Path) -> np.ndarray:
    lines = path.read_text().splitlines()
    start = lines.index("begin unit_cell_cart")
    rows = []
    for line in lines[start + 2:]:
        if line.strip().startswith("end unit_cell_cart"):
            break
        rows.append([float(v) for v in line.split()])
    return np.array(rows)


def test_win_cell_matches_the_lattice_used_for_the_velocity(tmp_path, monkeypatch):
    """If these disagree, E_p is computed on the wrong cell."""
    sys.path.insert(0, str(ROOT / "scripts"))
    import compute_ep
    import wannier_inputs

    wannier_inputs.OUT = tmp_path
    monkeypatch.setattr(sys, "argv", ["wannier_inputs.py"])
    wannier_inputs.main()
    for name in wannier_inputs.CASES:
        from_win = _win_cell(tmp_path / f"{name}.win") * 1e-10
        assert np.allclose(from_win, compute_ep.cell_for(name)), name


def test_si_win_cell_is_exactly_half_the_lattice_parameter(tmp_path, monkeypatch):
    """QE reported at(i,j) = -0.5 in alat units; wannier90 checks this exactly."""
    sys.path.insert(0, str(ROOT / "scripts"))
    import wannier_inputs

    wannier_inputs.OUT = tmp_path
    monkeypatch.setattr(sys, "argv", ["wannier_inputs.py"])
    wannier_inputs.main()
    cell = _win_cell(tmp_path / "si.win")
    a = 10.26 * 0.529177210903          # celldm(1) in Angstrom
    assert np.allclose(cell / a, [[-0.5, 0.0, 0.5], [0.0, 0.5, 0.5], [-0.5, 0.5, 0.0]],
                       atol=1e-9)


def test_generated_win_carries_the_cell_and_atoms(tmp_path, monkeypatch):
    import wannier_inputs

    wannier_inputs.OUT = tmp_path
    monkeypatch.setattr(sys, "argv", ["wannier_inputs.py"])
    wannier_inputs.main()
    for name in ("si", "mos2"):
        text = (tmp_path / f"{name}.win").read_text()
        assert "begin unit_cell_cart" in text
        assert "begin atoms_frac" in text
        assert "end kpoints" in text


def test_read_hr_handles_degeneracy_lines_across_multiple_rows(tmp_path):
    """Real _hr.dat files wrap the degeneracies 15 to a line; 20 R points wrap."""
    nrpts = 20
    n_wann = 2
    text = [" written by wannier90", f" {n_wann}", f" {nrpts}"]
    # 20 degeneracies -> two lines (15 + 5)
    text.append("  ".join(["1"] * 15))
    text.append("  ".join(["1"] * 5))
    for r in range(nrpts):
        for i in range(1, n_wann + 1):
            for j in range(1, n_wann + 1):
                re = 1.0 if (i == j and r == 0) else 0.0
                text.append(f"   {r:3d}{0:3d}{0:3d}{i:3d}{j:3d}{re:14.8f}{0.0:14.8f}")
    path = tmp_path / "hr.dat"
    path.write_text("\n".join(text) + "\n")

    w = wannier.read_hr(path, CELL)
    assert w.n_wann == n_wann
    assert w.r_vectors.shape == (nrpts, 3)
    # every R point distinct and seen exactly once
    assert len({tuple(r) for r in w.r_vectors}) == nrpts
    assert w.h_r[0, 0, 0] == pytest.approx(1.0)


def test_projection_count_covers_num_wann():
    sys.path.insert(0, str(ROOT / "scripts"))
    import wannier_inputs as wi

    for name, case in wi.CASES.items():
        n = wi.count_projections(case["projections"], case["atoms_frac"])
        assert n >= case["num_wann"], f"{name}: {n} projections for {case['num_wann']}"


def test_projection_count_counts_per_atom():
    sys.path.insert(0, str(ROOT / "scripts"))
    import wannier_inputs as wi

    atoms = [("S", [0, 0, 0]), ("S", [0, 0, 0.5])]
    assert wi.count_projections(["S: p"], atoms) == 6      # 3 orbitals x 2 atoms
    assert wi.count_projections(["S: sp3"], atoms) == 8


def test_unknown_orbital_set_is_rejected():
    sys.path.insert(0, str(ROOT / "scripts"))
    import wannier_inputs as wi

    with pytest.raises(ValueError):
        wi.count_projections(["Si: q"], [("Si", [0, 0, 0])])


def test_hr_path_resolves_from_the_project_root(tmp_path, monkeypatch):
    sys.path.insert(0, str(ROOT / "scripts"))
    import compute_ep

    fake_root = tmp_path / "proj"
    (fake_root / "qe" / "wannier").mkdir(parents=True)
    target = fake_root / "qe" / "wannier" / "mos2_hr.dat"
    target.write_text("")
    monkeypatch.setattr(compute_ep, "ROOT", fake_root)
    # run from an empty directory: otherwise a real qe/wannier/mos2_hr.dat in
    # the checkout satisfies the cwd-relative candidate first
    monkeypatch.chdir(tmp_path)

    # default lookup finds it under qe/wannier
    assert compute_ep.resolve_hr("mos2", None) == target
    # a path relative to the project root also works from anywhere
    assert compute_ep.resolve_hr("mos2", "qe/wannier/mos2_hr.dat") == target
    # an absolute path is used as given
    assert compute_ep.resolve_hr("mos2", str(target)) == target


def test_hr_path_error_lists_what_was_tried(tmp_path, monkeypatch):
    sys.path.insert(0, str(ROOT / "scripts"))
    import compute_ep

    monkeypatch.setattr(compute_ep, "ROOT", tmp_path)
    with pytest.raises(FileNotFoundError) as exc:
        compute_ep.resolve_hr("mos2", None)
    assert "qe" in str(exc.value)
