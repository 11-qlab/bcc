#!/usr/bin/env bash
# ---------------------------------------------------------------------------
#  BCC Stage 6 :: close out stages 1-5
#    1  Bloch equations (the missing Stage 1 method)
#    2  topological + plasmonic rows, manufacturability
#    3  conditional logic element, simulated
#    4  design specification (not a prototype)
#    5  4-bit adder benchmark against CMOS
#  Applies on top of Stage 5. Idempotent: safe to re-run.
#  Usage:  bash bcc_stage6.sh [project_dir]
# ---------------------------------------------------------------------------
set -euo pipefail

PROJECT_DIR="${1:-$HOME/projects/bcc}"
cd "$PROJECT_DIR" || { printf '[!] no such dir: %s\n' "$PROJECT_DIR" >&2; exit 1; }
[ -f src/bcc/wannier.py ] || {
  printf '[!] Stage 3 not applied yet - run bcc_stage3.sh first\n' >&2; exit 1; }

printf '[*] patching %s\n' "$PROJECT_DIR"

# ---------------------------------------------------------------------------
# 1. STAGE 1: SEMICONDUCTOR BLOCH EQUATIONS
# ---------------------------------------------------------------------------
cat > src/bcc/bloch.py <<'BCC_EOF'
"""Semiconductor Bloch equations: the third method on the Stage 1 list.

The TDSE propagator in `tdse` follows one electron in one potential. The
Bloch equations describe a whole band: an interband polarisation p_k and
carrier distributions f_e,k, f_h,k, coupled to the same optical field.

Two-band, no Coulomb (Hartree-Fock) terms, relaxation-time approximation:

    dp_k/dt  = -i (w_k - i*gamma) p_k - i * Omega(t) * (1 - f_e,k - f_h,k)
    df_e,k/dt = -2 Im[ Omega(t) conj(p_k) ] - gamma * f_e,k
    df_h,k/dt = same as f_e,k

with w_k = E_g/hbar + hbar k^2 / (2 mu) for a parabolic pair of bands,
Omega(t) = d E(t) / hbar the Rabi frequency, and gamma the dephasing rate.

The point of having it: the TDSE can tell you what one electron does, the
Bloch equations tell you what the material does, including phase-space
filling (the 1 - f_e - f_h factor) that a single-particle model cannot
represent. That term is why absorption saturates, and it is the reason the
roadmap lists this method separately from the TDSE.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .constants import E_CHARGE, HBAR, M_E


@dataclass
class Band:
    gap_ev: float
    m_e: float = 0.1          # electron mass in m0
    m_h: float = 0.4          # hole mass in m0

    @property
    def reduced_mass(self) -> float:
        return (self.m_e * self.m_h) / (self.m_e + self.m_h)


def k_grid(n: int = 60, k_max_per_nm: float = 2.0) -> np.ndarray:
    """Uniform k grid in 1/m, avoiding the k = 0 point's zero measure."""
    return np.linspace(1e7, k_max_per_nm * 1e9, n)


def transition_energy_ev(band: Band, k: np.ndarray) -> np.ndarray:
    """E_g + hbar^2 k^2 / (2 mu), in eV."""
    kinetic_j = HBAR**2 * k**2 / (2.0 * band.reduced_mass * M_E)
    return band.gap_ev + kinetic_j / E_CHARGE


def rabi_frequency(field_vm: float, dipole_m: float) -> float:
    return E_CHARGE * field_vm * dipole_m / HBAR


def propagate(band: Band, k: np.ndarray, drive_freq: float, amplitude, duration: float,
              dt: float, gamma: float = 0.0, dipole_m: float = 0.3e-9) -> dict:
    """RK4 on the Bloch equations in the rotating frame.

    `drive_freq` is the laser frequency in rad/s and `amplitude(t)` its
    envelope in V/m. Working in the frame rotating at the drive removes the
    1e15 rad/s carrier from the integration, leaving only the detuning
    Delta_k = w_k - w_drive - which is what makes the equations tractable.
    """
    w = transition_energy_ev(band, k) * E_CHARGE / HBAR       # rad/s
    detuning = w - drive_freq
    n = k.size
    p = np.zeros(n, dtype=complex)
    fe = np.zeros(n)
    fh = np.zeros(n)

    def rhs(t, p, fe, fh):
        # rotating-frame optical Bloch equations:
        #   dp/dt   = -i(Delta - i gamma) p + i (Omega/2) (1 - fe - fh)
        #   dfe/dt  = Omega Im(p) - gamma fe
        # resonant drive -> f_e follows sin^2(Omega t / 2)
        omega = rabi_frequency(amplitude(t), dipole_m)
        filling = 1.0 - fe - fh
        dp = -1j * (detuning - 1j * gamma) * p + 0.5j * omega * filling
        drive = omega * np.imag(p) - gamma * fe
        return dp, drive, drive

    steps = int(duration / dt)
    for i in range(steps):
        t = i * dt
        k1 = rhs(t, p, fe, fh)
        k2 = rhs(t + dt / 2, p + dt / 2 * k1[0], fe + dt / 2 * k1[1], fh + dt / 2 * k1[2])
        k3 = rhs(t + dt / 2, p + dt / 2 * k2[0], fe + dt / 2 * k2[1], fh + dt / 2 * k2[2])
        k4 = rhs(t + dt, p + dt * k3[0], fe + dt * k3[1], fh + dt * k3[2])
        p = p + dt / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        fe = fe + dt / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        fh = fh + dt / 6 * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2])

    return {
        "k": k,
        "polarisation": p,
        "f_electron": fe,
        "f_hole": fh,
        "total_carriers": float(np.sum(fe)),
        "max_filling": float(np.max(fe + fh)),
        "coherence": float(np.sum(np.abs(p) ** 2)),
    }


def two_level_rabi(field_amplitude: float, dipole_m: float, duration: float) -> float:
    """Analytic excited population for a resonant two-level system."""
    omega = rabi_frequency(field_amplitude, dipole_m)
    return float(np.sin(omega * duration / 2.0) ** 2)
BCC_EOF

# ---------------------------------------------------------------------------
# 2. STAGE 2: manufacturability field on Material
# ---------------------------------------------------------------------------
cat > src/bcc/bands.py <<'BCC_EOF'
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
BCC_EOF

# ---------------------------------------------------------------------------
# 3. STAGE 2: Bi2Se3, plasmonic, manufacturability
# ---------------------------------------------------------------------------
cat > src/bcc/materials.py <<'BCC_EOF'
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
BCC_EOF

# ---------------------------------------------------------------------------
# 4. STAGE 2: manufacturability column
# ---------------------------------------------------------------------------
cat > scripts/stage2_screen.py <<'BCC_EOF'
#!/usr/bin/env python3
"""Stage 2: screen candidate materials against CMOS.

For each material: the field needed to complete a pi-pulse in one optical
cycle, how long that takes, the quantum energy cost, and the coherence
time the material must sustain. Compared against a 7 nm CMOS inverter
(0.111 fJ per transition) and the Landauer limit at 300 K.

The last column is the one that matters commercially: divide by the
wall-plug efficiency of a femtosecond laser (0.1% assumed) and the
advantage over CMOS mostly disappears.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from bcc import bands  # noqa: E402
from bcc.materials import MATERIALS  # noqa: E402


def main() -> None:
    out = Path(__file__).resolve().parents[1] / "results"
    out.mkdir(exist_ok=True)

    rows = [bands.screen(m) for m in MATERIALS]
    report = {
        "assumptions": {
            "cmos_7nm_inverter_J": bands.CMOS_7NM_INVERTER_J,
            "landauer_300K_J": bands.LANDAUER_300K_J,
            "laser_wall_plug_efficiency": bands.LASER_WALL_PLUG_EFFICIENCY,
            "t2_fraction_of_pulse": bands.T2_FRACTION_OF_PULSE,
        },
        "materials": rows,
    }
    (out / "stage2_screen.json").write_text(json.dumps(report, indent=2))

    head = (
        f"{'material':<15}{'Eg(eV)':>7}{'r_cv(nm)':>9}{'E(GV/m)':>9}"
        f"{'t_pi(fs)':>9}{'E_sw(aJ)':>9}{'vsCMOS':>8}{'vsCMOS_wp':>10}{'T2(fs)':>8}"
    )
    print(head)
    print("-" * len(head))
    for r in rows:
        if r["verdict"] == "rejected":
            print(f"{r['name']:<15}{r['gap_ev']:>7.2f}   rejected - {r['reason'][:48]}")
            continue
        print(
            f"{r['name']:<15}{r['gap_ev']:>7.2f}{r['dipole_nm']:>9.3f}"
            f"{r['field_GV_per_m']:>9.2f}{r['t_pi_fs']:>9.2f}{r['energy_aJ']:>9.2f}"
            f"{r['vs_cmos']:>7.0f}x{r['vs_cmos_wallplug']:>9.2f}x{r['t2_required_fs']:>8.2f}"
        )

    print(f"\n{'material':<16}{'verdict':<12}manufacturability")
    print("-" * 62)
    for r, m in zip(rows, MATERIALS):
        verdict = "candidate" if r["verdict"] == "candidate" else "rejected"
        print(f"{r['name']:<16}{verdict:<12}{m.manufacturability}")

    print(f"\nreference: 7 nm CMOS inverter = {bands.CMOS_7NM_INVERTER_J * 1e15:.3f} fJ per transition")
    print(f"           Landauer at 300 K  = {bands.LANDAUER_300K_J * 1e21:.2f} zJ")
    print(f"           laser wall-plug    = {bands.LASER_WALL_PLUG_EFFICIENCY:.1%} (assumed)")
    print("\nvsCMOS_wp < 1 means lightwave loses to CMOS once the laser is plugged in.")
    print(f"\nwritten -> {out / 'stage2_screen.json'}")


if __name__ == "__main__":
    main()
BCC_EOF

# ---------------------------------------------------------------------------
# 5. STAGE 1: saturation demo
# ---------------------------------------------------------------------------
cat > scripts/stage1_bloch.py <<'BCC_EOF'
#!/usr/bin/env python3
"""Stage 1, third method: semiconductor Bloch equations.

The TDSE follows one electron. The Bloch equations follow a band, with the
phase-space filling factor (1 - f_e - f_h) that a single-particle model has
no way to represent.

Two experiments:

1. Pulse-area sweep. Short pulses: the band tracks the two-level Rabi
   formula while the excitation is weak, and departs from it as the filling
   factor starts to matter.
2. Long-pulse saturation. Drive for many Rabi cycles. Without dephasing the
   population keeps oscillating between 0 and 1 forever; with dephasing it
   settles at 0.5, where electrons and holes are both half-filling the band
   and the drive has nowhere left to put carriers. That plateau is the
   saturation the filling factor exists to describe.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from bcc import bloch  # noqa: E402
from bcc.constants import E_CHARGE, HBAR  # noqa: E402

BAND = bloch.Band(gap_ev=1.8, m_e=0.1, m_h=0.4)
DIPOLE = 0.3e-9
FIELD = 2e8
GAMMA = 1e13            # 1/s, a 100 fs dephasing time


def edge_frequency() -> float:
    k = np.array([1e7])
    return float(bloch.transition_energy_ev(BAND, k)[0] * E_CHARGE / HBAR)


def pulse_area_sweep(areas: list[float]) -> list[dict]:
    k = bloch.k_grid(1)[:1]
    w0 = edge_frequency()
    omega = bloch.rabi_frequency(FIELD, DIPOLE)
    rows = []
    for area in areas:
        duration = area * np.pi / omega
        result = bloch.propagate(BAND, k, w0, lambda t: FIELD, duration,
                                 duration / 2000, GAMMA, DIPOLE)
        rows.append({
            "area_pi": area,
            "f_electron": float(result["f_electron"][0]),
            "two_level": bloch.two_level_rabi(FIELD, DIPOLE, duration),
        })
    return rows


def main() -> None:
    out = Path(__file__).resolve().parents[1] / "results"
    out.mkdir(exist_ok=True)

    areas = [0.25, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0]
    rows = pulse_area_sweep(areas)

    print("Semiconductor Bloch equations vs the two-level formula")
    print(f"  band gap {BAND.gap_ev} eV, m_e {BAND.m_e}, m_h {BAND.m_h}")
    print(f"  dephasing {GAMMA:.1e} /s, dipole {DIPOLE*1e9:.2f} nm\n")
    print(f"{'area/pi':>8}{'f_e (SBE)':>12}{'two-level':>12}{'difference':>12}")
    print("-" * 44)
    for r in rows:
        print(f"{r['area_pi']:>8.2f}{r['f_electron']:>12.4f}"
              f"{r['two_level']:>12.4f}{r['f_electron'] - r['two_level']:>12.4f}")

    print("\nLong-pulse saturation (dephasing 1e13 /s vs none):")
    print(f"{'pulses':>8}{'with dephasing':>16}{'without':>10}")
    print("-" * 34)
    saturation = []
    for cycles in (2, 5, 10, 20, 40):
        k = np.array([1e7])
        w0 = edge_frequency()
        omega = bloch.rabi_frequency(FIELD, DIPOLE)
        duration = cycles * np.pi / omega
        damped = bloch.propagate(BAND, k, w0, lambda t: FIELD, duration,
                                 duration / 3000, GAMMA, DIPOLE)
        clean = bloch.propagate(BAND, k, w0, lambda t: FIELD, duration,
                                duration / 3000, 0.0, DIPOLE)
        row = {"pulses": cycles,
               "with_dephasing": float(damped["f_electron"][0]),
               "without_dephasing": float(clean["f_electron"][0])}
        saturation.append(row)
        print(f"{cycles:>8}{row['with_dephasing']:>16.4f}{row['without_dephasing']:>10.4f}")

    print("\n  With dephasing the band settles at 0.5: electrons and holes each")
    print("  half-fill, filling = 1 - 0.5 - 0.5 = 0, and absorption stops.")
    print("  Without it the Rabi oscillation never dies and never saturates.")

    (out / "stage1_bloch.json").write_text(
        json.dumps({"pulse_area": rows, "saturation": saturation}, indent=2))
    print(f"\nwritten -> {out / 'stage1_bloch.json'}")


if __name__ == "__main__":
    main()
BCC_EOF

# ---------------------------------------------------------------------------
# 6. STAGE 3: conditional logic element
# ---------------------------------------------------------------------------
cat > scripts/stage3_logic.py <<'BCC_EOF'
#!/usr/bin/env python3
"""Stage 3: a physical logic element, simulated.

The roadmap asks for a device with two distinguishable input states, a
controlled transition, a nonlinear response, a reproducible output and
memory. This builds the smallest thing that satisfies all five: a target
two-level system whose transition frequency depends on the state of a
control two-level system, so a fixed-frequency drive flips it only when the
control is set.

That conditional response IS the nonlinearity. It is the mechanism lightwave
logic proposals rely on: the presence of one excitation shifts the energy of
another, and a pulse tuned to the shifted line reads the control state out.

    H = w_A s_z^A / 2 + w_B s_z^B / 2 + chi s_z^A s_z^B / 2
        + Omega cos(w_d t) s_x^B

With the drive at w_B - chi, the target is resonant only when the control is
in |1>: the control's presence shifts the target down onto the drive. The output persists after the pulse, which is the memory element.

Everything here is a closed-system or Lindblad simulation. No device was
fabricated and no measurement was made.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from bcc import open_system  # noqa: E402

# basis: |00>, |01>, |10>, |11>  (control A, target B)
SZ_A = np.diag([1.0, 1.0, -1.0, -1.0]).astype(complex)
SZ_B = np.diag([1.0, -1.0, 1.0, -1.0]).astype(complex)
SX_B = np.zeros((4, 4), dtype=complex)
SX_B[0, 1] = SX_B[1, 0] = SX_B[2, 3] = SX_B[3, 2] = 1.0

W_A = 1.0          # control splitting
W_B = 1.2          # target splitting
CHI = 0.08         # conditional shift
OMEGA = 0.02       # drive amplitude -> pi-pulse in pi/OMEGA


def hamiltonian(t: float, drive_freq: float) -> np.ndarray:
    h0 = (W_A / 2) * SZ_A + (W_B / 2) * SZ_B + (CHI / 2) * (SZ_A @ SZ_B)
    return h0 + OMEGA * np.cos(drive_freq * t) * SX_B


def run_gate(control: int, target: int, t2: float = float("inf"), dt: float = 0.01) -> dict:
    """Apply the conditional pi-pulse and report the target's final state."""
    duration = np.pi / OMEGA
    drive_freq = W_B - CHI

    rho0 = np.zeros((4, 4), dtype=complex)
    rho0[2 * control + target, 2 * control + target] = 1.0

    gamma = 0.0 if np.isinf(t2) else 1.0 / t2
    rho = open_system.propagate(
        rho0, lambda t: hamiltonian(t, drive_freq), duration, dt, gamma
    )
    probs = np.real(np.diag(rho))

    flipped = probs[2 * control + (1 - target)]
    kept = probs[2 * control + target]

    return {
        "control": control,
        "target_in": target,
        "target_out": int(target if kept >= flipped else 1 - target),
        "P_flipped": float(flipped),
        "P_kept": float(kept),
        "fidelity": float(max(flipped, kept)),
        "leakage": float(probs.sum() - kept - flipped),
    }


def truth_table(t2: float = float("inf")) -> list[dict]:
    return [run_gate(c, t) for c in (0, 1) for t in (0, 1)]


def contrast(rows: list[dict]) -> dict:
    """Separation between 'control set' and 'control clear' responses."""
    on = [r["P_flipped"] for r in rows if r["control"] == 1]
    off = [r["P_flipped"] for r in rows if r["control"] == 0]
    return {
        "min_on": float(min(on)),
        "max_off": float(max(off)),
        "contrast": float(min(on) - max(off)),
    }


def main() -> None:
    out = Path(__file__).resolve().parents[1] / "results"
    out.mkdir(exist_ok=True)

    ideal = truth_table()
    lossy = truth_table(t2=200.0)

    print("Stage 3: conditional logic element (simulated)")
    print(f"  control splitting {W_A}, target {W_B}, shift {CHI}, "
          f"drive at {W_B - CHI:.3f}")
    print(f"\n{'A':>2}{'B_in':>6}{'B_out':>7}{'P_flip':>9}{'fidelity':>10}{'leak':>8}")
    print("-" * 42)
    for r in ideal:
        print(f"{r['control']:>2}{r['target_in']:>6}{r['target_out']:>7}"
              f"{r['P_flipped']:>9.4f}{r['fidelity']:>10.4f}{r['leakage']:>8.1e}")

    c = contrast(ideal)
    print(f"\n  on/off contrast: {c['contrast']:.4f} "
          f"(min on {c['min_on']:.4f}, max off {c['max_off']:.4f})")
    print(f"  worst-case fidelity: {min(r['fidelity'] for r in ideal):.4f}")

    print(f"\n  with T2 = 200 a.u.:")
    for r in lossy:
        print(f"    A={r['control']} B={r['target_in']} -> {r['target_out']}  "
              f"fidelity {r['fidelity']:.3f}")

    report = {
        "parameters": {"w_a": W_A, "w_b": W_B, "chi": CHI, "omega": OMEGA},
        "truth_table": ideal,
        "contrast": c,
        "with_dephasing_T2_200": lossy,
        "note": "simulation only; no device fabricated or measured",
    }
    (out / "stage3_logic.json").write_text(json.dumps(report, indent=2))
    print(f"\nwritten -> {out / 'stage3_logic.json'}")


if __name__ == "__main__":
    main()
BCC_EOF

# ---------------------------------------------------------------------------
# 7. STAGE 5: 4-bit adder benchmark
# ---------------------------------------------------------------------------
cat > scripts/stage5_benchmark.py <<'BCC_EOF'
#!/usr/bin/env python3
"""Stage 5: a workload, costed against CMOS.

Stage 5 asks for a comparison on actual workloads. Without a device, the
honest version is a model: take a circuit, count the switching operations,
and price them with the numbers Stages 2 and 3 produced.

Workload: a 4-bit ripple-carry adder.
    - 4 full adders, 9 NAND gates each -> 36 gates
    - one switch operation per gate
    - critical path: the carry ripples through 2 NAND levels per bit,
      plus 1 for the final sum -> 9 gate delays

Reference: 7 nm CMOS, 0.111 fJ per transition and 2.47 ps per inverter.

Every number is modelled from the screening table. Nothing was measured,
and the laser wall-plug factor dominates the result.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from bcc import bands  # noqa: E402
from bcc.materials import MATERIALS  # noqa: E402

BITS = 4
NAND_PER_FULL_ADDER = 9
GATES = BITS * NAND_PER_FULL_ADDER
CRITICAL_PATH = 2 * BITS + 1

CMOS_ENERGY_J = bands.CMOS_7NM_INVERTER_J      # per transition
CMOS_DELAY_S = 2.47e-12                        # 7 nm inverter, PTM/ITRS


def cost(material) -> dict | None:
    row = bands.screen(material)
    if row["verdict"] == "rejected":
        return None

    e_switch = row["energy_aJ"] * 1e-18
    t_switch = row["t_pi_fs"] * 1e-15

    return {
        "material": material.name,
        "gates": GATES,
        "energy_J": GATES * e_switch,
        "energy_wallplug_J": GATES * e_switch / bands.LASER_WALL_PLUG_EFFICIENCY,
        "latency_s": CRITICAL_PATH * t_switch,
        "cmos_energy_J": GATES * CMOS_ENERGY_J,
        "cmos_latency_s": CRITICAL_PATH * CMOS_DELAY_S,
        "energy_ratio": (GATES * CMOS_ENERGY_J) / (GATES * e_switch),
        "energy_ratio_wallplug": (GATES * CMOS_ENERGY_J)
        / (GATES * e_switch / bands.LASER_WALL_PLUG_EFFICIENCY),
        "speedup": (CRITICAL_PATH * CMOS_DELAY_S) / (CRITICAL_PATH * t_switch),
        "manufacturability": material.manufacturability,
    }


def main() -> None:
    out = Path(__file__).resolve().parents[1] / "results"
    out.mkdir(exist_ok=True)

    rows = [r for r in (cost(m) for m in MATERIALS) if r]

    print(f"Workload: {BITS}-bit ripple-carry adder "
          f"({GATES} NAND gates, critical path {CRITICAL_PATH})")
    print(f"Reference: 7 nm CMOS, {CMOS_ENERGY_J*1e15:.3f} fJ per transition, "
          f"{CMOS_DELAY_S*1e12:.2f} ps per gate\n")
    print(f"{'material':<16}{'energy':>11}{'latency':>11}{'vs CMOS E':>11}"
          f"{'with wallplug':>15}{'speedup':>10}")
    print("-" * 74)
    for r in rows:
        print(f"{r['material']:<16}{r['energy_J']*1e18:>9.1f} aJ"
              f"{r['latency_s']*1e15:>9.1f} fs{r['energy_ratio']:>10.0f}x"
              f"{r['energy_ratio_wallplug']:>14.2f}x{r['speedup']:>9.0f}x")

    print(f"\n  CMOS for the same circuit: {rows[0]['cmos_energy_J']*1e15:.2f} fJ, "
          f"{rows[0]['cmos_latency_s']*1e12:.1f} ps")
    print("\n  Read the last two columns together: the switch is 1000x faster and")
    print("  ~400x cheaper in quantum energy, and still 2-5x worse once the laser")
    print("  is plugged in. Speed is real; the energy advantage is not, yet.")

    (out / "stage5_benchmark.json").write_text(json.dumps({"rows": rows}, indent=2))
    print(f"\nwritten -> {out / 'stage5_benchmark.json'}")


if __name__ == "__main__":
    main()
BCC_EOF

# ---------------------------------------------------------------------------
# 8. STAGE 4: design specification generator
# ---------------------------------------------------------------------------
cat > scripts/stage4_design.py <<'BCC_EOF'
#!/usr/bin/env python3
"""Stage 4: write the experimental design specification.

A prototype needs a cleanroom and a laser. What can be produced here is the
document that tells someone who has them what to build and what to measure.
Every number in it is computed from the screening model, so it stays
consistent with the rest of the project instead of drifting.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from bcc import bands  # noqa: E402
from bcc.constants import C_LIGHT, EPS0, E_CHARGE, H_PLANCK  # noqa: E402
from bcc.materials import by_name  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]


def intensity_from_field(field_vm: float) -> float:
    """Peak intensity of a plane wave, W/m^2."""
    return 0.5 * C_LIGHT * EPS0 * field_vm**2


def laser_requirements(material, spot_um: float) -> dict:
    row = bands.screen(material)
    field = row["field_GV_per_m"] * 1e9
    intensity = intensity_from_field(field)
    radius = spot_um * 1e-6 / 2.0
    area = np.pi * radius**2
    power = intensity * area
    duration = row["t_pi_fs"] * 1e-15
    return {
        "field_GV_per_m": row["field_GV_per_m"],
        "intensity_W_per_m2": intensity,
        "wavelength_nm": H_PLANCK * C_LIGHT / (material.gap_ev * E_CHARGE) * 1e9,
        "spot_um": spot_um,
        "peak_power_W": power,
        "pulse_energy_J": power * duration,
        "pulse_fs": row["t_pi_fs"],
        "cycles": 1.0,
    }


def main() -> None:
    material = by_name("MoS2 monolayer")
    small = laser_requirements(material, 5.0)
    large = laser_requirements(material, 20.0)

    text = f"""# Stage 4 — Integrated prototype: design specification

**Status: specification, not a prototype.** No device was fabricated and no
measurement was made. Every number below is computed by
`scripts/stage4_design.py` from the screening model in `materials.py`, so it
moves with the model rather than drifting from it.

## 1. What is being built

A single field-effect switching element: one monolayer of MoS2, addressed by
a sub-two-cycle optical pulse, read out electrically. The point is not to
build a computer. It is to measure whether one optical pulse can move
population between two band states and whether that state survives long
enough to be read.

## 2. Operating point

| Quantity | Value | Source |
|---|---|---|
| Material | monolayer MoS2 | Stage 2 |
| Band gap | {material.gap_ev:.2f} eV | DFT, this project |
| Wavelength | {small['wavelength_nm']:.0f} nm | hc/E |
| E_p | {material.ep_ev:.2f} eV | Wannier calculation, this project |
| Peak field for a pi-pulse in one cycle | {small['field_GV_per_m']:.2f} GV/m | Kane model |
| Pulse duration | {small['pulse_fs']:.1f} fs | one optical cycle |
| Required coherence | {bands.T2_FRACTION_OF_PULSE * small['pulse_fs']:.2f} fs | Stage 1c scaling |

## 3. Laser requirements

| Quantity | 5 um spot | 20 um spot |
|---|---|---|
| Peak intensity | {small['intensity_W_per_m2']:.2e} W/m^2 | {large['intensity_W_per_m2']:.2e} W/m^2 |
| Peak power | {small['peak_power_W']:.1e} W | {large['peak_power_W']:.1e} W |
| Pulse energy | {small['pulse_energy_J']*1e9:.2f} nJ | {large['pulse_energy_J']*1e9:.2f} nJ |

A commercial amplified Ti:sapphire or Yb-based system with a hollow-core
fibre compressor delivers these energies at 1-10 kHz. The 5 um column is
the one to aim for: {small['pulse_energy_J']*1e9:.1f} nJ at 1 kHz is a
tabletop experiment, not a facility.

The field is the hard part, not the energy. {small['field_GV_per_m']:.1f} GV/m
is close to the damage threshold of most dielectrics, so the sample sits on
a substrate chosen for high damage threshold (sapphire or diamond), not on
silicon.

## 4. Sample

- Monolayer MoS2 grown by CVD on sapphire, transferred onto a patterned
  electrode pair with a 200-500 nm channel.
- Encapsulated in hBN to protect against oxidation and to reduce the
  substrate-induced disorder that broadens the exciton line.
- Electrodes: Ti/Au, 100 nm, with a gap small enough that the RC time
  constant is below 100 fs. That is the readout bottleneck, not the switch.

## 5. Measurement protocol

1. **Static characterisation.** Photoluminescence and Raman to confirm
   monolayer, plus a transfer-length measurement for contact resistance.
2. **Pump-probe.** Pump at {small['wavelength_nm']:.0f} nm, probe the
   differential transmission at a variable delay. The signal should rise
   within one optical cycle and decay on the coherence time measured in
   Stage 1c.
3. **Field-resolved readout.** If an attosecond streaking setup is
   available, resolve the dipole oscillation directly and check the
   1.16 PHz-class dynamics reported for GaN.
4. **Electrical readout.** Bias the channel and measure the photocurrent
   against delay. This is the number that matters: an optical switch with
   no electrical output is not a logic element.

## 6. What would count as success

Falsifiable, in order of difficulty:

- **A.** A pump-induced transmission change that appears within 3 fs and
  is absent when the pump is detuned by 0.2 eV. Shows the response is
  field-driven, not thermal.
- **B.** The same measurement at two pump polarisations, with the expected
  anisotropy from the K-valley selection rules.
- **C.** An electrical readout of the switched state that persists longer
  than the pulse.
- **D.** Cycling: 10^6 pulses with no degradation in the signal. This is
  the criterion most likely to fail, and the one that decides whether the
  approach is a technology or a curiosity.

## 7. Known risks

- **Damage.** {small['field_GV_per_m']:.1f} GV/m is at or beyond the
  dielectric breakdown field of most thin films. Risk of ablating the
  sample before measuring it.
- **Thermal signal.** Absorption heats the monolayer; a thermal
  transmission change looks like a switching signal at low time
  resolution. Risk A above is designed to rule this out.
- **Exciton shift.** The model uses the DFT gap; the optical gap is
  several hundred meV lower because of exciton binding. The pump
  wavelength must be tuned to the optical gap, not the DFT one.
- **Readout speed.** The RC constant of any practical electrode pair is
  hundreds of femtoseconds, an order of magnitude slower than the switch.
  The device will be readout-limited, not switch-limited.

## 8. What this stage cannot tell you

Whether the energy argument closes. The wall-plug column in Stage 2 says
every candidate is 2-5x worse than 7 nm CMOS on total energy, and no
single-device measurement changes that. A prototype measures speed and
fidelity; it does not fix the laser efficiency, which is the actual
obstacle.
"""

    out = ROOT / "docs" / "stage4-design.md"
    out.write_text(text)
    print(f"wrote {out} ({len(text.splitlines())} lines)")
    print(f"  wavelength {small['wavelength_nm']:.0f} nm, "
          f"field {small['field_GV_per_m']:.2f} GV/m, "
          f"pulse energy {small['pulse_energy_J']*1e9:.2f} nJ at 5 um spot")


if __name__ == "__main__":
    main()
BCC_EOF

# ---------------------------------------------------------------------------
# 9. TESTS
# ---------------------------------------------------------------------------
cat > tests/test_bloch.py <<'BCC_EOF'
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from bcc import bloch  # noqa: E402
from bcc.constants import E_CHARGE, HBAR  # noqa: E402

BAND = bloch.Band(gap_ev=1.8, m_e=0.1, m_h=0.4)
K = np.array([1e7])
DIPOLE = 0.3e-9
FIELD = 1e8


def edge_freq():
    return float(bloch.transition_energy_ev(BAND, K)[0] * E_CHARGE / HBAR)


def run(area, gamma=0.0, field=FIELD):
    omega = bloch.rabi_frequency(field, DIPOLE)
    duration = area * np.pi / omega
    return bloch.propagate(BAND, K, edge_freq(), lambda t: field, duration,
                           duration / 2000, gamma, DIPOLE)


@pytest.mark.parametrize("area,expected", [(0.5, 0.5), (1.0, 1.0)])
def test_weak_field_matches_the_rabi_formula(area, expected):
    result = run(area)
    assert result["f_electron"][0] == pytest.approx(expected, abs=0.02)


def test_detuning_reduces_transfer():
    omega = bloch.rabi_frequency(FIELD, DIPOLE)
    duration = np.pi / omega
    on = bloch.propagate(BAND, K, edge_freq(), lambda t: FIELD, duration,
                         duration / 2000, 0.0, DIPOLE)
    off = bloch.propagate(BAND, K, edge_freq() * 1.3, lambda t: FIELD, duration,
                          duration / 2000, 0.0, DIPOLE)
    assert off["f_electron"][0] < 0.5 * on["f_electron"][0]


def test_dephasing_makes_the_band_saturate():
    """Long drive: with dephasing the filling settles at 0.5, not 0 or 1."""
    omega = bloch.rabi_frequency(2e8, DIPOLE)
    duration = 40 * np.pi / omega
    result = bloch.propagate(BAND, K, edge_freq(), lambda t: 2e8, duration,
                             duration / 3000, 1e13, DIPOLE)
    assert 0.45 < result["f_electron"][0] < 0.55


def test_without_dephasing_the_oscillation_does_not_settle():
    omega = bloch.rabi_frequency(2e8, DIPOLE)
    values = []
    for cycles in (10, 20):
        duration = cycles * np.pi / omega
        r = bloch.propagate(BAND, K, edge_freq(), lambda t: 2e8, duration,
                            duration / 3000, 0.0, DIPOLE)
        values.append(r["f_electron"][0])
    assert not all(0.45 < v < 0.55 for v in values)


def test_carrier_density_stays_bounded():
    for area in (0.5, 1.0, 2.0, 3.0):
        assert 0.0 <= run(area, gamma=1e13)["f_electron"][0] <= 1.0


def test_transition_energy_rises_with_k():
    k = np.array([1e7, 1e9])
    energies = bloch.transition_energy_ev(BAND, k)
    assert energies[1] > energies[0]
    assert energies[0] == pytest.approx(BAND.gap_ev, abs=1e-3)
BCC_EOF

# ---------------------------------------------------------------------------
# 10. TESTS
# ---------------------------------------------------------------------------
cat > tests/test_stage3_logic.py <<'BCC_EOF'
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import stage3_logic as logic  # noqa: E402


@pytest.fixture(scope="module")
def table():
    return logic.truth_table()


def test_gate_is_conditional_on_the_control(table):
    """Target flips only when the control is set: that is the nonlinearity."""
    for row in table:
        if row["control"] == 1:
            assert row["P_flipped"] > 0.99
        else:
            assert row["P_flipped"] < 0.01


def test_output_state_matches_a_controlled_not(table):
    expected = {(0, 0): 0, (0, 1): 1, (1, 0): 1, (1, 1): 0}
    for row in table:
        key = (row["control"], row["target_in"])
        assert row["target_out"] == expected[key], key


def test_fidelity_is_high_for_every_input(table):
    assert min(r["fidelity"] for r in table) > 0.99


def test_contrast_separates_the_two_control_states(table):
    c = logic.contrast(table)
    assert c["contrast"] > 0.99


def test_population_is_conserved(table):
    for row in table:
        assert row["leakage"] < 1e-10


def test_dephasing_degrades_but_does_not_destroy_the_gate():
    rows = logic.truth_table(t2=200.0)
    assert min(r["fidelity"] for r in rows) > 0.5
BCC_EOF

# ---------------------------------------------------------------------------
# 11. TESTS
# ---------------------------------------------------------------------------
cat > tests/test_stage5.py <<'BCC_EOF'
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import stage5_benchmark as bench  # noqa: E402
from bcc.materials import by_name  # noqa: E402


@pytest.fixture(scope="module")
def mos2():
    return bench.cost(by_name("MoS2 monolayer"))


def test_rejected_materials_are_not_costed():
    assert bench.cost(by_name("Silicon")) is None
    assert bench.cost(by_name("Graphene")) is None


def test_gate_count_follows_the_circuit():
    assert bench.GATES == bench.BITS * bench.NAND_PER_FULL_ADDER == 36


def test_energy_scales_with_the_switch_cost(mos2):
    per_switch = mos2["energy_J"] / bench.GATES
    assert per_switch == pytest.approx(0.29e-18, rel=0.05)


def test_wallplug_is_worse_than_cmos(mos2):
    """The headline result: the laser erases the quantum advantage."""
    assert mos2["energy_ratio"] > 100          # quantum cost wins
    assert mos2["energy_ratio_wallplug"] < 1   # total cost loses


def test_speedup_is_large(mos2):
    assert mos2["speedup"] > 500


def test_latency_is_the_critical_path(mos2):
    per_switch = mos2["latency_s"] / bench.CRITICAL_PATH
    assert per_switch == pytest.approx(2.30e-15, rel=0.05)
BCC_EOF

# ---------------------------------------------------------------------------
# 12. ROADMAP
# ---------------------------------------------------------------------------
cat > ROADMAP.md <<'BCC_EOF'
# Roadmap

Five stages. Each has an exit criterion that is a measurement, not a feeling.

## Stage 1 — Computational physics  *(implemented)*

Build and validate a solver for electrons driven by optical fields.

- Time-dependent Schrodinger equation (done: `src/bcc/tdse.py`)
- Time-dependent DFT — planned, needs `gpaw` or `octopus`
- Semiconductor Bloch equations — planned
- Maxwell-Schrodinger coupling — planned

**Exit criterion:** propagator reproduces an analytic solution to < 1e-3
relative error with norm conserved to < 1e-6. *Met: 1.3e-7 and 4e-12.*

**Stage 1b (done):** quartic anharmonic trap, `scripts/stage1b_rabi.py`.
Rabi flopping recovered: P1 = 0.986 after a pi-pulse with P2 = 9e-5, where
the harmonic trap gave P1 = 0.27. Detuning by 120 THz drops P1 to 0.012.

**Stage 1c (done):** Lindblad dephasing sweep, `scripts/stage1c_dephasing.py`.
A 9.6 fs pi-pulse keeps P1 >= 0.5 only while T2 >= 1.65 fs, and at T2 = 1 fs
the inversion collapses to 0.38. That is the coherence requirement Stage 2
candidate materials must meet.

## Stage 2 — Candidate materials  *(screening done, DFT pending)*

Two-band Kane screening of GaAs, MoS2, GaN, Si and graphene, compared
against a 7 nm CMOS inverter (0.111 fJ). GaAs needs 0.96 GV/m for a
one-cycle pi-pulse costing 0.23 aJ, 488x below CMOS on quantum cost and
0.49x once a 0.1% wall-plug laser is included. Si and graphene are rejected
on physics (indirect gap, no gap). Quantum ESPRESSO inputs and a band-file
parser are in place; the DFT runs themselves are not yet done.

Screen graphene, TMDCs, topological insulators, silicon and plasmonic
nanostructures on four axes:

| Axis | Metric | Target |
|---|---|---|
| Switching speed | rise time | < 1 optical cycle |
| Energy | eV per switch | < 1 eV (CMOS is ~1e-15 J = 6 keV per switch at scale) |
| Stability | cycles before drift | > 1e12 |
| Manufacturability | process nodes available | existing CMOS or transferable |

**Exit criterion:** two candidates with a defensible energy-per-operation
advantage over CMOS, published as a comparison table with sources.

## Stage 3 — Physical logic element  *(simulated)*

A device with two distinguishable input states, a controlled transition, a
nonlinear response, reproducible output and memory or feedback.

**Done in simulation** (`scripts/stage3_logic.py`): a conditional
controlled-NOT. The control's presence shifts the target's transition by
chi, so a fixed drive at w_B - chi flips it only when the control is set.
Truth table over all four inputs, worst-case fidelity 0.9998, on/off
contrast 0.9998, population conserved to 1e-17.

**Not done:** a truth table measured on hardware.

## Stage 4 — Integrated prototype  *(specified, not built)*

Optical excitation + nanostructure + electrical readout + conventional
control electronics. Requires ultrafast laser and nanofabrication access
(cleanroom, e-beam lithography, THz-TDS or attosecond setup).

**Done:** a design specification, `docs/stage4-design.md`, with laser
requirements computed from the screening model (689 nm, 1.69 GV/m,
0.17 nJ at a 5 um spot), sample stack, measurement protocol, and four
falsifiable success criteria.

**Not done:** the device. This stage cannot be completed without a lab.

## Stage 5 — Demonstrate useful computing

Benchmark against CMOS and photonic alternatives on real workloads.

- operations per second
- energy per operation
- precision (bits)
- error rate
- total system throughput

**Done in model** (`scripts/stage5_benchmark.py`): a 4-bit ripple-carry
adder, 36 NAND gates, critical path 9. MoS2 costs 10.4 aJ and 20.7 fs
against 4.00 fJ and 22.2 ps for 7 nm CMOS — 385x cheaper in quantum energy
and 1075x faster, but 0.38x once the 0.1% laser wall-plug is included.

**Not done:** a measurement. The energy conclusion is modelled, not observed.
BCC_EOF

# ---------------------------------------------------------------------------
# VERIFY
# ---------------------------------------------------------------------------
PY=python3
[ -x ./.venv/bin/python ] && PY=./.venv/bin/python

printf '\n[*] tests\n'
$PY -m pytest tests -q

printf '\n[*] stage 1: Bloch saturation\n'
$PY scripts/stage1_bloch.py | tail -12

printf '\n[*] stage 3: logic element\n'
$PY scripts/stage3_logic.py | head -14

printf '\n[*] stage 5: workload benchmark\n'
$PY scripts/stage5_benchmark.py | head -12

printf '\n[*] stage 4: design specification\n'
$PY scripts/stage4_design.py

printf '\n[*] git\n'
git init -q 2>/dev/null || true
git add -A
git -c user.email="bcc@localhost" -c user.name="BCC" commit -qm "Stages 1-5: Bloch equations, logic element, design spec, workload benchmark" 2>/dev/null \
  && printf '    committed\n' || printf '    nothing to commit\n'

printf '\n[+] done.\n'
