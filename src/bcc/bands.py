"""Two-band Kane model: from a band gap to a switching energy.

Stage 1 built a two-level switch with a free dipole coupling. A real
material fixes that coupling through its band structure, and the standard
way to do it is the Kane parameter:

    E_p = 2 |p_cv|^2 / m0

where p_cv is the interband momentum matrix element. The corresponding
length-gauge dipole is

    r_cv = hbar * p_cv / (m0 * E_g)

and the Rabi frequency for an optical field E is

    Omega = e * E * r_cv / hbar.

A pi-pulse needs Omega * t = pi. Everything below follows from those three
lines; nothing is fitted.

Caveat carried by every number here: this is a two-band, single-particle,
zero-temperature model. It ignores excitons (which shift MoS2 by ~0.5 eV),
phonon-assisted processes, and the difference between the DFT gap and the
optical gap.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .constants import E_CHARGE, H_PLANCK, HBAR, M_E

# Stage 1c measured: a pi-pulse survives while T2 >= 0.17 * pulse duration.
# Carried here as an empirical factor, not a derivation.
T2_FRACTION_OF_PULSE = 0.17

# Wall-plug efficiency of a femtosecond laser system, order of magnitude.
# Amplified Ti:sapphire is ~0.1%; optical parametric amplifiers are worse.
# Every "energy per switch" number is optimistic by 1/this factor.
LASER_WALL_PLUG_EFFICIENCY = 1.0e-3

# Reference points for the comparison columns.
CMOS_7NM_INVERTER_J = 0.111e-15      # Stillmaker & Baas, PTM/ITRS scaling table
LANDAUER_300K_J = 2.87e-21           # kT ln 2 at 300 K


@dataclass(frozen=True)
class Material:
    """Band parameters for one candidate, with provenance attached."""

    name: str
    gap_ev: float
    ep_ev: float | None          # Kane energy; None means the model does not apply
    m_star: float                # electron effective mass, in units of m0
    gap_source: str
    ep_source: str
    kind: str = "direct"
    note: str = ""
    manufacturability: str = "unassessed"


def interband_dipole_m(gap_ev: float, ep_ev: float) -> float:
    """Length-gauge interband dipole r_cv in metres."""
    gap_j = gap_ev * E_CHARGE
    ep_j = ep_ev * E_CHARGE
    p_cv = np.sqrt(M_E * ep_j / 2.0)
    return HBAR * p_cv / (M_E * gap_j)


def rabi_frequency_rad_s(field_vm: float, dipole_m: float) -> float:
    """Omega = e E r_cv / hbar for a field in V/m."""
    return E_CHARGE * field_vm * dipole_m / HBAR


def pi_pulse_time_s(field_vm: float, dipole_m: float) -> float:
    return np.pi / rabi_frequency_rad_s(field_vm, dipole_m)


def field_for_pi_pulse_vm(gap_ev: float, dipole_m: float, cycles: float = 1.0) -> float:
    """Field that completes a pi-pulse in `cycles` optical cycles."""
    optical_period = H_PLANCK / (gap_ev * E_CHARGE)
    target_time = cycles * optical_period
    omega = np.pi / target_time
    return omega * HBAR / (E_CHARGE * dipole_m)


def switch_energy_j(gap_ev: float) -> float:
    """Quantum floor: one photon per switch, so E >= hbar*omega = E_g."""
    return gap_ev * E_CHARGE


def screen(material: Material, cycles: float = 1.0) -> dict:
    """Full screening record for one material."""
    row = {
        "name": material.name,
        "gap_ev": material.gap_ev,
        "kind": material.kind,
        "note": material.note,
    }

    if material.ep_ev is None or material.gap_ev <= 0.0:
        row["verdict"] = "rejected"
        row["reason"] = material.note or "two-band model does not apply"
        return row

    dipole = interband_dipole_m(material.gap_ev, material.ep_ev)
    field = field_for_pi_pulse_vm(material.gap_ev, dipole, cycles)
    t_pi = pi_pulse_time_s(field, dipole)
    energy = switch_energy_j(material.gap_ev)

    row.update(
        {
            "dipole_nm": dipole * 1e9,
            "field_GV_per_m": field / 1e9,
            "t_pi_fs": t_pi * 1e15,
            "cycles": cycles,
            "energy_aJ": energy * 1e18,
            "vs_cmos": CMOS_7NM_INVERTER_J / energy,
            "vs_landauer": energy / LANDAUER_300K_J,
            "energy_wallplug_aJ": energy * 1e18 / LASER_WALL_PLUG_EFFICIENCY,
            "vs_cmos_wallplug": CMOS_7NM_INVERTER_J / (energy / LASER_WALL_PLUG_EFFICIENCY),
            "t2_required_fs": T2_FRACTION_OF_PULSE * t_pi * 1e15,
        }
    )
    row["verdict"] = "candidate" if field <= 100e9 else "field too high"
    return row
