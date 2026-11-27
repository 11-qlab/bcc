import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import set_dis_window  # noqa: E402


def test_band_edges_are_parsed():
    text = ("some output\n"
            "     highest occupied, lowest unoccupied level (ev):     6.2395    6.9559\n")
    homo, lumo = set_dis_window.band_edges(text)
    assert homo == pytest.approx(6.2395)
    assert lumo == pytest.approx(6.9559)


def test_last_occurrence_wins():
    text = ("highest occupied, lowest unoccupied level (ev):     1.0    2.0\n"
            "highest occupied, lowest unoccupied level (ev):     5.0    5.5\n")
    assert set_dis_window.band_edges(text) == (5.0, 5.5)


def test_missing_line_raises_with_advice():
    with pytest.raises(ValueError, match="pw.x < in > out"):
        set_dis_window.band_edges("no such line here")


def test_windows_are_replaced_in_place():
    win = ("num_wann = 14\ndis_win_max = 40.0\ndis_froz_max = 6.00\n"
           "dis_num_iter = 500\nbegin projections\nMo: sp3d2\nend projections\n")
    out = set_dis_window.rewrite_windows(win, 5.25, 9.0)
    assert "dis_froz_max = 5.25" in out
    assert "dis_win_max = 9.00" in out
    assert "num_wann = 14" in out
    assert "Mo: sp3d2" in out
    assert out.count("dis_froz_max") == 1


def test_missing_keyword_raises():
    with pytest.raises(ValueError):
        set_dis_window.rewrite_windows("num_wann = 4\n", 1.0, 2.0)


def test_electron_count_gives_occupied_bands():
    text = ("     number of electrons       =        16.00\n"
            "     number of Kohn-Sham states=           24\n")
    assert set_dis_window.electron_count(text) == (8, 24)


def test_electron_count_handles_a_semicore_pseudopotential():
    text = ("     number of electrons       =        34.00\n"
            "     number of Kohn-Sham states=           30\n")
    assert set_dis_window.electron_count(text) == (17, 30)


def test_electron_count_raises_without_the_lines():
    with pytest.raises(ValueError):
        set_dis_window.electron_count("nothing here")


def test_counts_are_rewritten():
    win = "num_wann = 12\nnum_bands = 24\nnum_iter = 300\n"
    out = set_dis_window.rewrite_counts(win, 12, 24)
    assert "num_wann = 12" in out and "num_bands = 24" in out
    assert "num_iter = 300" in out


def test_excluded_count_parses_ranges_and_lists():
    assert set_dis_window.excluded_count("num_wann = 12\nexclude_bands = 1-10\n") == 10
    assert set_dis_window.excluded_count("exclude_bands = 1-4,7\n") == 5
    assert set_dis_window.excluded_count("num_wann = 12\n") == 0


def test_gan_windows_account_for_the_excluded_3d_bands():
    """Ga's 3d is in the valence: 18 occupied, 10 excluded, 8 left."""
    text = ("     number of electrons       =        36.00\n"
            "     number of Kohn-Sham states=           24\n"
            "     highest occupied, lowest unoccupied level (ev):     6.0    7.0\n")
    occupied, nbnd = set_dis_window.electron_count(text)
    assert occupied == 18
    win = "num_wann = 12\nexclude_bands = 1-10\nnum_bands = 14\ndis_froz_max = 1.0\ndis_win_max = 2.0\n"
    n_excl = set_dis_window.excluded_count(win)
    assert occupied - n_excl == 8
    assert nbnd - n_excl == 14
