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
        manufacturability="III-V epitaxy (MBE/MOCVD), mature",
    ),
    Material(
        name="MoS2 monolayer",
        gap_ev=1.80,
        ep_ev=24.25,
        m_star=0.531,
        gap_source="direct K-point gap 1.75-1.80 eV (DFT-GGA and experiment agree); "
        "quasiparticle GW puts it at 2.5-2.8 eV",
        ep_source="COMPUTED from the Wannier Hamiltonian: v_cv = 1.46e6 m/s at K, "
        "E_p = 2 m0 |v_cv|^2 = 24.25 eV (scripts/compute_ep.py, this project). "
        "Note the mass-based Kane inversion gives 1.6 eV for the same material - "
        "the inversion does not transfer to a TMD K valley, the direct calculation does",
        note="2D, so the optical gap is exciton-shifted by several hundred meV",
        manufacturability="2D transfer or CVD; wafer-scale still emerging",
    ),
    Material(
        name="GaN",
        gap_ev=3.35,
        ep_ev=12.05,
        m_star=0.3645,
        gap_source="3.35 eV experimental wurtzite gap (PBE gives 1.925 eV for this "
        "structure, which is why the experimental value is used here)",
        ep_source="COMPUTED from the Wannier Hamiltonian: v_cv = 1.03e6 m/s at Gamma, "
        "E_p = 2 m0 |v_cv|^2 = 12.05 eV (scripts/compute_ep.py, this project). "
        "Computed at the PBE gap and paired with the experimental gap above - "
        "a scissor combination, stated explicitly rather than hidden",
        note="measured 1.16 PHz dipole oscillation and ~7 fs coherence "
        "(Sommer et al., Nature Physics 2016) - the only real datapoint here",
        manufacturability="III-V epitaxy, mature (LED industry)",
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
        manufacturability="CMOS, fully mature",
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
        manufacturability="CVD and transfer, established",
    ),
    Material(
        name="Bi2Se3",
        gap_ev=0.30,
        ep_ev=None,
        m_star=0.15,
        gap_source="direct bulk gap at Gamma, 0.3 eV from ARPES and transport; "
        "theory gives 0.24-0.3 eV (Xia et al., Nature Physics 2009; "
        "Boehm et al., Phys. Rev. B 87, 121111 (2012) confirm it is direct)",
        ep_source="not measured; the material's interest is its topological surface "
        "states, not its bulk interband dipole",
        kind="direct",
        note="the topological candidate: 0.3 eV is only 12 kT at room temperature, "
        "so bulk carriers are thermally excited across it and a two-level switch "
        "has no reliable off state. Its surface states are gapless and cannot hold "
        "a logic level either. Included to record the rejection, not as a candidate",
        manufacturability="MBE on sapphire, research scale",
    ),
    Material(
        name="Plasmonic nanostructure",
        gap_ev=0.0,
        ep_ev=None,
        m_star=0.0,
        gap_source="not a semiconductor: a metal nanostructure with a plasmon resonance",
        ep_source="not applicable",
        kind="gapless",
        note="rejected as a switch material, useful as an accessory: field "
        "enhancement of 10-100x at a plasmon resonance lowers the incident field "
        "the screening table requires. It changes the drive, not the physics",
        manufacturability="lithography, standard",
    ),
]


def by_name(name: str) -> Material:
    for m in MATERIALS:
        if m.name.lower() == name.lower():
            return m
    raise KeyError(f"unknown material: {name}")
