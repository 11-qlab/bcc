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
