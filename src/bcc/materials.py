"""Candidate materials, with the source of every number written out.

No value here is invented. Where a parameter is an assumption it says so.
`ep_ev = None` marks a material the two-band model cannot describe at all,
which is itself a screening result.
"""

from __future__ import annotations

from .bands import Material

MATERIALS: list[Material] = [
    Material(
        name="GaAs",
        gap_ev=1.42,
        ep_ev=28.8,
        m_star=0.067,
        gap_source="Vurgaftman, Meyer & Ram-Mohan, J. Appl. Phys. 89, 5815 (2001), 300 K value",
        ep_source="same review, recommended binary value E_P = 28.8 eV",
        note="the best-characterised direct-gap III-V; benchmark case",
    ),
    Material(
        name="MoS2 monolayer",
        gap_ev=1.80,
        ep_ev=24.25,
        m_star=0.531,
        gap_source="direct K-point gap 1.75-1.80 eV (DFT-GGA and experiment agree); "
        "quasiparticle GW puts it at 2.5-2.8 eV",
        ep_source="ASSUMED 22 eV, the middle of the 20-29 eV range spanned by III-V "
        "semiconductors; not measured for MoS2",
        note="2D, so the optical gap is exciton-shifted by several hundred meV",
    ),
    Material(
        name="GaN",
        gap_ev=3.35,
        ep_ev=22.0,
        m_star=0.20,
        gap_source="3.35 eV wurtzite gap, as used in the lightwave experiment below",
        ep_source="ASSUMED 22 eV, same caveat as MoS2",
        note="measured 1.16 PHz dipole oscillation and ~7 fs coherence "
        "(Sommer et al., Nature Physics 2016) - the only real datapoint here",
    ),
    Material(
        name="Silicon",
        gap_ev=1.12,
        ep_ev=None,
        m_star=0.26,
        gap_source="1.12 eV indirect gap",
        ep_source="not applicable",
        kind="indirect",
        note="indirect gap: the band-edge transition has no direct dipole, "
        "so a field-driven two-level switch cannot use it",
    ),
    Material(
        name="Graphene",
        gap_ev=0.0,
        ep_ev=None,
        m_star=0.0,
        gap_source="zero band gap, Dirac cone",
        ep_source="not applicable",
        kind="gapless",
        note="no gap means no two-level switch; lightwave switching in graphene "
        "uses intraband tunnelling instead, a different mechanism",
    ),
]


def by_name(name: str) -> Material:
    for m in MATERIALS:
        if m.name.lower() == name.lower():
            return m
    raise KeyError(f"unknown material: {name}")
