#!/usr/bin/env bash
# ---------------------------------------------------------------------------
#  BCC Stage 2 :: material screening + Quantum ESPRESSO layer
#  Applies on top of Stage 1c. Idempotent: safe to re-run.
#  Usage:  bash bcc_stage2.sh [project_dir]
# ---------------------------------------------------------------------------
set -euo pipefail

PROJECT_DIR="${1:-$HOME/projects/bcc}"
cd "$PROJECT_DIR" || { printf '[!] no such dir: %s\n' "$PROJECT_DIR" >&2; exit 1; }
[ -f pyproject.toml ] && [ -d src/bcc ] || {
  printf '[!] %s does not look like a BCC checkout\n' "$PROJECT_DIR" >&2; exit 1; }
[ -f src/bcc/open_system.py ] || {
  printf '[!] Stage 1c not applied yet - run bcc_stage1c.sh first\n' >&2; exit 1; }

printf '[*] patching %s\n' "$PROJECT_DIR"

# ---------------------------------------------------------------------------
# 1. TWO-BAND KANE MODEL: gap -> dipole -> switching energy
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
# 2. MATERIAL REGISTRY: every number carries its source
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
    ),
    Material(
        name="MoS2 monolayer",
        gap_ev=1.80,
        ep_ev=22.0,
        m_star=0.48,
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
BCC_EOF

# ---------------------------------------------------------------------------
# 3. QUANTUM ESPRESSO BAND-FILE PARSER
# ---------------------------------------------------------------------------
cat > src/bcc/qe.py <<'BCC_EOF'
"""Read Quantum ESPRESSO band output and extract what Stage 2 needs.

`bands.x` writes a `.gnu` file: one block of (k, E) pairs per band,
separated by blank lines, E in eV, k in units of 2*pi/a. This module turns
that into the three numbers the screening model wants: the gap, whether it
is direct, and the band-edge effective mass.

Nothing here requires QE to be installed; it is a text parser plus a
parabolic fit, and both are tested against synthetic bands with a known
answer.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from .constants import E_CHARGE, HBAR, M_E


def read_gnu(path: str | Path) -> list[np.ndarray]:
    """Return a list of (n_k, 2) arrays, one per band."""
    blocks: list[list[tuple[float, float]]] = []
    current: list[tuple[float, float]] = []
    for line in Path(path).read_text().splitlines():
        stripped = line.strip()
        if not stripped:
            if current:
                blocks.append(current)
                current = []
            continue
        parts = stripped.split()
        if len(parts) < 2:
            continue
        try:
            current.append((float(parts[0]), float(parts[1])))
        except ValueError:
            continue  # header line
    if current:
        blocks.append(current)
    return [np.asarray(b, dtype=float) for b in blocks]


def band_gap(bands: list[np.ndarray], n_occupied: int) -> dict:
    """Gap, VBM, CBM and whether the gap is direct, from a band list."""
    if n_occupied < 1 or n_occupied >= len(bands):
        raise ValueError("n_occupied must leave at least one empty band")
    valence = bands[n_occupied - 1]
    conduction = bands[n_occupied]

    vbm_index = int(np.argmax(valence[:, 1]))
    cbm_index = int(np.argmin(conduction[:, 1]))
    vbm = float(valence[vbm_index, 1])
    cbm = float(conduction[cbm_index, 1])

    # direct if the extrema sit at the same k point (within one grid step)
    dk = abs(float(valence[vbm_index, 0] - conduction[cbm_index, 0]))
    step = float(np.min(np.diff(valence[:, 0]))) if len(valence) > 1 else 0.0
    direct = bool(step > 0 and dk <= 1.5 * step)

    return {
        "vbm_ev": vbm,
        "cbm_ev": cbm,
        "gap_ev": cbm - vbm,
        "direct": direct,
        "vbm_k": float(valence[vbm_index, 0]),
        "cbm_k": float(conduction[cbm_index, 0]),
        "delta_k": dk,
    }


def effective_mass(
    band: np.ndarray,
    index: int,
    k_scale: float,
    window: int = 3,
) -> float:
    """m*/m0 from a parabolic fit around point `index` of one band.

    `k_scale` converts the file's k units into 1/m (for QE .gnu output that
    is 2*pi/a with a in metres). E is in eV in the file and J internally.
    """
    lo = max(0, index - window)
    hi = min(len(band), index + window + 1)
    # fit in eV vs 1/nm: keeps the design matrix well conditioned
    k_per_nm = band[lo:hi, 0] * k_scale / 1e9
    e_ev = band[lo:hi, 1]
    if k_per_nm.size < 3:
        raise ValueError("need at least three k points for a curvature fit")
    curvature_ev_nm2 = 2.0 * np.polyfit(k_per_nm, e_ev, 2)[0]
    if curvature_ev_nm2 <= 0:
        return float("inf")                       # hole-like curvature
    curvature_j_m2 = curvature_ev_nm2 * E_CHARGE * 1e-18   # nm^2 -> m^2
    return float(HBAR**2 / (curvature_j_m2 * M_E))


def k_scale_from_lattice(a_metres: float) -> float:
    """QE .gnu k axis is in units of 2*pi/a; this returns 1/m per unit."""
    return 2.0 * np.pi / a_metres
BCC_EOF

# ---------------------------------------------------------------------------
# 4. SCREENING TABLE vs CMOS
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

    print(f"\nreference: 7 nm CMOS inverter = {bands.CMOS_7NM_INVERTER_J * 1e15:.3f} fJ per transition")
    print(f"           Landauer at 300 K  = {bands.LANDAUER_300K_J * 1e21:.2f} zJ")
    print(f"           laser wall-plug    = {bands.LASER_WALL_PLUG_EFFICIENCY:.1%} (assumed)")
    print("\nvsCMOS_wp < 1 means lightwave loses to CMOS once the laser is plugged in.")
    print(f"\nwritten -> {out / 'stage2_screen.json'}")


if __name__ == "__main__":
    main()
BCC_EOF

# ---------------------------------------------------------------------------
# 5. QE INPUT GENERATOR
# ---------------------------------------------------------------------------
cat > scripts/qe_inputs.py <<'BCC_EOF'
#!/usr/bin/env python3
"""Write Quantum ESPRESSO inputs for the Stage 2 candidates.

Two materials, two calculations each:

    si_scf.in    ground-state density, 8x8x8 k-grid
    si_bands.in  band structure along L-G-X-W-K-G
    mos2_scf.in  monolayer with 20 A of vacuum
    mos2_bands.in band structure along G-M-K-G

Run with:   pw.x < si_scf.in > si_scf.out
            pw.x < si_bands.in > si_bands.out
            bands.x < si_bands_pp.in > si_bands_pp.out
            python3 scripts/qe_bands.py qe/si.gnu

The lattice constants and pseudopotential names are starting points.
Verify them against your pseudopotential library before trusting any
number that comes out: a wrong cutoff or a wrong lattice constant will
produce a band gap that looks plausible and is wrong.
"""

from __future__ import annotations

import sys
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "qe"

SI_SCF = """&CONTROL
  calculation = 'scf'
  prefix = 'si'
  outdir = './tmp'
  pseudo_dir = './pseudo'
/
&SYSTEM
  ibrav = 2
  celldm(1) = 10.26
  nat = 2
  ntyp = 1
  ecutwfc = 40.0
/
&ELECTRONS
  conv_thr = 1.0d-8
  mixing_beta = 0.7
/
ATOMIC_SPECIES
  Si 28.0855 Si.pbe-n-rrkjus_psl.1.0.0.UPF
ATOMIC_POSITIONS alat
  Si 0.00 0.00 0.00
  Si 0.25 0.25 0.25
K_POINTS automatic
  8 8 8 0 0 0
"""

SI_BANDS = """&CONTROL
  calculation = 'bands'
  prefix = 'si'
  outdir = './tmp'
  pseudo_dir = './pseudo'
/
&SYSTEM
  ibrav = 2
  celldm(1) = 10.26
  nat = 2
  ntyp = 1
  ecutwfc = 40.0
  nbnd = 8
/
&ELECTRONS
  conv_thr = 1.0d-8
/
ATOMIC_SPECIES
  Si 28.0855 Si.pbe-n-rrkjus_psl.1.0.0.UPF
ATOMIC_POSITIONS alat
  Si 0.00 0.00 0.00
  Si 0.25 0.25 0.25
K_POINTS crystal_b
5
  0.500 0.500 0.500 20
  0.000 0.000 0.000 20
  0.000 0.500 0.500 20
  0.500 0.250 0.750 20
  0.000 0.000 0.000 1
"""

SI_BANDS_PP = """&BANDS
  prefix = 'si'
  outdir = './tmp'
  filband = 'si.bands.dat'
  lsym = .false.
/
"""

MOS2_SCF = """&CONTROL
  calculation = 'scf'
  prefix = 'mos2'
  outdir = './tmp'
  pseudo_dir = './pseudo'
/
&SYSTEM
  ibrav = 4
  celldm(1) = 5.972
  celldm(3) = 6.33
  nat = 3
  ntyp = 2
  ecutwfc = 45.0
  occupations = 'fixed'
/
&ELECTRONS
  conv_thr = 1.0d-8
  mixing_beta = 0.5
/
ATOMIC_SPECIES
  Mo 95.95 Mo.pbe-spn-kjpaw_psl.1.0.0.UPF
  S   32.06 S.pbe-n-kjpaw_psl.1.0.0.UPF
ATOMIC_POSITIONS crystal
  Mo 0.3333 0.6667 0.5000
  S  0.3333 0.6667 0.4210
  S  0.3333 0.6667 0.5790
K_POINTS automatic
  12 12 1 0 0 0
"""

MOS2_BANDS = """&CONTROL
  calculation = 'bands'
  prefix = 'mos2'
  outdir = './tmp'
  pseudo_dir = './pseudo'
/
&SYSTEM
  ibrav = 4
  celldm(1) = 5.972
  celldm(3) = 6.33
  nat = 3
  ntyp = 2
  ecutwfc = 45.0
  nbnd = 16
/
&ELECTRONS
  conv_thr = 1.0d-8
/
ATOMIC_SPECIES
  Mo 95.95 Mo.pbe-spn-kjpaw_psl.1.0.0.UPF
  S   32.06 S.pbe-n-kjpaw_psl.1.0.0.UPF
ATOMIC_POSITIONS crystal
  Mo 0.3333 0.6667 0.5000
  S  0.3333 0.6667 0.4210
  S  0.3333 0.6667 0.5790
K_POINTS crystal_b
4
  0.000 0.000 0.000 30
  0.500 0.000 0.000 20
  0.333 0.333 0.000 30
  0.000 0.000 0.000 1
"""

MOS2_BANDS_PP = """&BANDS
  prefix = 'mos2'
  outdir = './tmp'
  filband = 'mos2.bands.dat'
  lsym = .false.
/
"""

FILES = {
    "si_scf.in": SI_SCF,
    "si_bands.in": SI_BANDS,
    "si_bands_pp.in": SI_BANDS_PP,
    "mos2_scf.in": MOS2_SCF,
    "mos2_bands.in": MOS2_BANDS,
    "mos2_bands_pp.in": MOS2_BANDS_PP,
}

README = """# Quantum ESPRESSO inputs for Stage 2

Pseudo potentials go in ./pseudo (UPF format). Download from
https://pseudopotentials.quantum-espresso.org/ - match the names used in
the inputs or edit the inputs to match what you downloaded.

Run order, per material:

    mkdir -p tmp pseudo
    pw.x     < si_scf.in        > si_scf.out
    pw.x     < si_bands.in      > si_bands.out
    bands.x  < si_bands_pp.in   > si_bands_pp.out
    python3 ../scripts/qe_bands.py si.bands.dat.gnu

Then feed the printed gap and effective mass into materials.py.

These inputs have NOT been run by the generator: QE is not installed in the
sandbox that wrote them. Check the lattice constants and cutoffs against
your pseudopotential's recommendations before believing any output.
"""


def main() -> None:
    OUT.mkdir(exist_ok=True)
    (OUT / "pseudo").mkdir(exist_ok=True)
    (OUT / "tmp").mkdir(exist_ok=True)
    for name, text in FILES.items():
        (OUT / name).write_text(text)
    (OUT / "README.md").write_text(README)

    print(f"wrote {len(FILES)} inputs to {OUT}")
    for name in FILES:
        print(f"  {name}")

    import shutil

    if shutil.which("pw.x") is None:
        print("\n[!] pw.x not found on PATH.")
        print("    Debian/Kali:  apt install quantum-espresso")
        print("    Then re-run this script's README steps.")
    else:
        print("\n[+] pw.x found on PATH - ready to run")


if __name__ == "__main__":
    main()
BCC_EOF

# ---------------------------------------------------------------------------
# 6. QE OUTPUT -> Stage 2 PARAMETERS
# ---------------------------------------------------------------------------
cat > scripts/qe_bands.py <<'BCC_EOF'
#!/usr/bin/env python3
"""Turn a Quantum ESPRESSO .gnu band file into Stage 2 parameters.

    python3 scripts/qe_bands.py qe/si.bands.dat.gnu --occupied 4 --lattice 5.43

Prints the gap, whether it is direct, and the band-edge effective masses.
Those three numbers are exactly what `materials.py` needs.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from bcc import qe  # noqa: E402


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("path", help="QE .gnu band file from bands.x")
    ap.add_argument("--occupied", type=int, required=True, help="number of occupied bands")
    ap.add_argument("--lattice", type=float, required=True, help="lattice constant a in Angstrom")
    ap.add_argument("--window", type=int, default=3, help="k points either side for the mass fit")
    args = ap.parse_args()

    bands = qe.read_gnu(args.path)
    gap = qe.band_gap(bands, args.occupied)
    k_scale = qe.k_scale_from_lattice(args.lattice * 1e-10)

    vbm_index = int(abs(bands[args.occupied - 1][:, 1] - gap["vbm_ev"]).argmin())
    cbm_index = int(abs(bands[args.occupied][:, 1] - gap["cbm_ev"]).argmin())

    try:
        m_e = qe.effective_mass(bands[args.occupied], cbm_index, k_scale, args.window)
    except ValueError as exc:
        m_e = float("nan")
        print(f"[!] electron mass fit failed: {exc}", file=sys.stderr)
    try:
        m_h = qe.effective_mass(bands[args.occupied - 1], vbm_index, k_scale, args.window)
    except ValueError as exc:
        m_h = float("nan")
        print(f"[!] hole mass fit failed: {exc}", file=sys.stderr)

    print(f"bands read      : {len(bands)}")
    print(f"VBM             : {gap['vbm_ev']:.4f} eV at k = {gap['vbm_k']:.4f}")
    print(f"CBM             : {gap['cbm_ev']:.4f} eV at k = {gap['cbm_k']:.4f}")
    print(f"gap             : {gap['gap_ev']:.4f} eV")
    print(f"direct          : {'yes' if gap['direct'] else 'NO - indirect gap'}")
    print(f"m* electron     : {m_e:.4f} m0")
    print(f"m* hole         : {m_h:.4f} m0 (inf = non-parabolic or hole band)")
    if not gap["direct"]:
        print("\n[!] indirect gap: a two-band dipole switch cannot use this edge.")


if __name__ == "__main__":
    main()
BCC_EOF

# ---------------------------------------------------------------------------
# 7. TESTS: screening model
# ---------------------------------------------------------------------------
cat > tests/test_bands.py <<'BCC_EOF'
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from bcc import bands  # noqa: E402
from bcc.constants import E_CHARGE, H_PLANCK, HBAR  # noqa: E402
from bcc.materials import MATERIALS, by_name  # noqa: E402


def test_gaas_dipole_matches_hand_calculation():
    # r_cv = hbar * sqrt(m0 Ep/2) / (m0 Eg)
    d = bands.interband_dipole_m(1.42, 28.8)
    assert d * 1e9 == pytest.approx(0.738, abs=0.005)


def test_dipole_falls_as_the_gap_grows():
    small = bands.interband_dipole_m(1.0, 22.0)
    large = bands.interband_dipole_m(3.0, 22.0)
    assert large < small


def test_pi_pulse_in_one_cycle_takes_one_optical_period():
    d = bands.interband_dipole_m(1.42, 28.8)
    field = bands.field_for_pi_pulse_vm(1.42, d, cycles=1.0)
    t_pi = bands.pi_pulse_time_s(field, d)
    period = H_PLANCK / (1.42 * E_CHARGE)
    assert t_pi == pytest.approx(period, rel=1e-9)


def test_rabi_frequency_scales_linearly_with_field():
    d = bands.interband_dipole_m(1.5, 22.0)
    w1 = bands.rabi_frequency_rad_s(1e9, d)
    w2 = bands.rabi_frequency_rad_s(2e9, d)
    assert w2 == pytest.approx(2 * w1)


def test_switch_energy_is_the_photon_energy():
    assert bands.switch_energy_j(1.42) == pytest.approx(1.42 * E_CHARGE)


def test_gaas_beats_cmos_on_quantum_cost_but_not_on_wallplug():
    row = bands.screen(by_name("GaAs"))
    assert row["vs_cmos"] > 100          # one photon vs 0.111 fJ
    assert row["vs_cmos_wallplug"] < 1   # 0.1% laser efficiency erases the win


def test_indirect_and_gapless_materials_are_rejected():
    assert bands.screen(by_name("Silicon"))["verdict"] == "rejected"
    assert bands.screen(by_name("Graphene"))["verdict"] == "rejected"


def test_every_material_declares_a_source():
    for m in MATERIALS:
        assert m.gap_source, m.name
        assert m.ep_source, m.name


def test_coherence_requirement_scales_with_pulse_length():
    fast = bands.screen(by_name("GaN"), cycles=1.0)
    slow = bands.screen(by_name("GaN"), cycles=4.0)
    assert slow["t2_required_fs"] == pytest.approx(4 * fast["t2_required_fs"], rel=1e-6)
BCC_EOF

# ---------------------------------------------------------------------------
# 8. TESTS: band parser against synthetic bands
# ---------------------------------------------------------------------------
cat > tests/test_qe.py <<'BCC_EOF'
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from bcc import qe  # noqa: E402
from bcc.constants import E_CHARGE, HBAR, M_E  # noqa: E402

A_METRES = 5.43e-10          # silicon lattice constant
K_SCALE = qe.k_scale_from_lattice(A_METRES)
TARGET_MASS = 0.50           # m0


def write_bands(path: Path, direct: bool) -> None:
    """Synthetic QE .gnu file with a known gap and a known effective mass."""
    k = np.linspace(0.0, 0.5, 21)
    # E(k) = E0 + hbar^2 k^2 / (2 m*) in eV per (k-unit)^2
    coeff_ev_per_unit2 = HBAR**2 * K_SCALE**2 / (2.0 * TARGET_MASS * M_E) / E_CHARGE
    valence = -coeff_ev_per_unit2 * k**2
    if direct:
        conduction = 1.50 + coeff_ev_per_unit2 * k**2
    else:
        # minimum at the far end of the path -> indirect
        conduction = 1.50 + coeff_ev_per_unit2 * (k - 0.5) ** 2
    lines = []
    for band in (valence, conduction):
        lines += [f"{ki:.6f} {ei:.6f}" for ki, ei in zip(k, band)]
        lines.append("")
    path.write_text("\n".join(lines))


@pytest.fixture()
def direct_file(tmp_path):
    p = tmp_path / "direct.gnu"
    write_bands(p, direct=True)
    return p


@pytest.fixture()
def indirect_file(tmp_path):
    p = tmp_path / "indirect.gnu"
    write_bands(p, direct=False)
    return p


def test_parser_reads_one_block_per_band(direct_file):
    bands = qe.read_gnu(direct_file)
    assert len(bands) == 2
    assert bands[0].shape == (21, 2)


def test_gap_is_recovered(direct_file):
    gap = qe.band_gap(qe.read_gnu(direct_file), n_occupied=1)
    assert gap["gap_ev"] == pytest.approx(1.50, abs=1e-6)
    assert gap["direct"] is True


def test_indirect_gap_is_detected(indirect_file):
    gap = qe.band_gap(qe.read_gnu(indirect_file), n_occupied=1)
    assert gap["gap_ev"] == pytest.approx(1.50, abs=1e-6)
    assert gap["direct"] is False
    assert gap["delta_k"] > 0.4


def test_effective_mass_is_recovered(direct_file):
    bands = qe.read_gnu(direct_file)
    gap = qe.band_gap(bands, n_occupied=1)
    cbm = int(np.argmin(bands[1][:, 1]))
    m_e = qe.effective_mass(bands[1], cbm, K_SCALE)
    assert m_e == pytest.approx(TARGET_MASS, rel=1e-3)


def test_hole_curvature_returns_infinity(direct_file):
    bands = qe.read_gnu(direct_file)
    vbm = int(np.argmax(bands[0][:, 1]))
    assert qe.effective_mass(bands[0], vbm, K_SCALE) == float("inf")
BCC_EOF

# ---------------------------------------------------------------------------
# 9. NOTES
# ---------------------------------------------------------------------------
cat > docs/stage2-notes.md <<'BCC_EOF'
# Stage 2 notes

## What Stage 2 has to decide

Stage 1 ended with a working two-level switch and a coherence requirement.
Stage 2 asks whether any real material can supply the coupling that Stage 1
assumed, and what it costs.

The chain is short:

    band gap  ->  interband dipole  ->  Rabi frequency  ->  pi-pulse time
              ->  energy per switch  ->  coherence time needed

Everything comes from the Kane parameter E_p, which fixes the interband
momentum matrix element:

    E_p = 2 |p_cv|^2 / m0
    r_cv = hbar p_cv / (m0 E_g)
    Omega = e E r_cv / hbar
    pi-pulse: Omega t = pi

## Results (one optical cycle per switch)

| Material | Eg (eV) | r_cv (nm) | Field (GV/m) | t_pi (fs) | E_sw (aJ) | vs CMOS | vs CMOS wall-plug | T2 needed (fs) |
|---|---|---|---|---|---|---|---|---|
| GaAs | 1.42 | 0.738 | 0.96 | 2.91 | 0.23 | 488x | 0.49x | 0.50 |
| MoS2 | 1.80 | 0.509 | 1.77 | 2.30 | 0.29 | 385x | 0.38x | 0.39 |
| GaN | 3.35 | 0.273 | 6.13 | 1.23 | 0.54 | 207x | 0.21x | 0.21 |
| Si | 1.12 | - | - | - | - | rejected: indirect gap | | |
| Graphene | 0.00 | - | - | - | - | rejected: no gap | | |

Reference: 7 nm CMOS inverter, 0.111 fJ per transition; Landauer at 300 K,
2.87 zJ.

## The two honest columns

**vs CMOS** compares one photon (E_g) with 0.111 fJ and looks like a 200-500x
win. That comparison is real but incomplete: it counts the quantum cost of
the transition and ignores how the light is made.

**vs CMOS wall-plug** divides by the efficiency of a femtosecond laser,
assumed 0.1%. Every candidate now loses to CMOS by 2-5x. That is the actual
state of the art, and it is the number a funder will ask about. Closing that
gap needs either a much more efficient pump or a mechanism that does not
need an amplified laser at all.

## GaN is the only material with a real measurement

Sommer et al. (Nature Physics 2016) drove GaN at 1.16 PHz with 860 as dipole
oscillations and measured a coherence decay of about 7 fs. The model here
asks for 0.21 fs of coherence for a one-cycle pi-pulse, so the measured
material exceeds the requirement by a factor of 30. That is the single most
encouraging number in the project, and it is experimental, not modelled.

## Why silicon and graphene are rejected

Silicon's 1.12 eV gap is indirect. The band-edge transition has no direct
dipole matrix element, so a field-driven two-level switch cannot use it.
That is a physics rejection, not a modelling limitation.

Graphene has no gap at all, so there is no two-level system to switch.
Lightwave switching in graphene works through intraband tunnelling, which is
a different mechanism and outside this model.

## The DFT layer

Quantum ESPRESSO gives the gap and the effective mass from first principles:

    pw.x < si_scf.in   ->  density
    pw.x < si_bands.in ->  eigenvalues along a k-path
    bands.x            ->  si.bands.dat.gnu
    python3 scripts/qe_bands.py si.bands.dat.gnu --occupied 4 --lattice 5.43

`src/bcc/qe.py` parses that file, finds the gap, decides direct or indirect,
and fits effective masses at both band edges. It is tested against synthetic
bands with a known gap and a known mass of 0.5 m0, recovered to 1e-3.

What it cannot give you is E_p. The Kane parameter needs the momentum matrix
element, which QE's `bands.x` does not print. Options, in increasing effort:
take a tabulated E_p (fine for III-V), compute it with `pw2wannier90` or a
k.p fit, or run a real-time TDDFT code instead.

## Limits

- Two-band, single-particle, T = 0. No excitons. For MoS2 the optical gap is
  several hundred meV below the DFT gap, which shifts every number.
- E_p is measured for GaAs, assumed 22 eV for MoS2 and GaN. The assumption is
  stated in `materials.py` next to the value.
- One photon per switch is the floor, not an achievable engineering number.
- The coherence requirement inherits Stage 1c's empirical 0.17 factor.
- The QE inputs have never been run. They are written to the documented
  format but the lattice constants and cutoffs must be checked against the
  pseudopotential library before any output is trusted.
BCC_EOF

# ---------------------------------------------------------------------------
# MAKEFILE AND ROADMAP
# ---------------------------------------------------------------------------
python3 - <<'PYEOF'
import pathlib

mk = pathlib.Path("Makefile")
if mk.exists():
    s = mk.read_text()
    if "\nscreen:" not in s:
        s = s.replace(".PHONY: help table demo rabi dephasing test lint clean",
                      ".PHONY: help table demo rabi dephasing screen qe-inputs test lint clean")
        s = s.replace(
            '\t@echo "make dephasing - Stage 1c coherence-time requirement"',
            '\t@echo "make dephasing - Stage 1c coherence-time requirement"\n'
            '\t@echo "make screen - Stage 2 material screening vs CMOS"\n'
            '\t@echo "make qe-inputs - write Quantum ESPRESSO inputs"')
        if not s.endswith("\n"):
            s += "\n"
        s += "\nscreen:\n\t$(PY) scripts/stage2_screen.py\n\nqe-inputs:\n\t$(PY) scripts/qe_inputs.py\n"
        mk.write_text(s)
        print("    Makefile: screen + qe-inputs targets added")

rm = pathlib.Path("ROADMAP.md")
if rm.exists():
    s = rm.read_text()
    anchor = "candidate materials must meet."
    add = ("\n\n## Stage 2 - Candidate materials  *(screening done, DFT pending)*\n\n"
           "Two-band Kane screening of GaAs, MoS2, GaN, Si and graphene, compared\n"
           "against a 7 nm CMOS inverter (0.111 fJ). GaAs needs 0.96 GV/m for a\n"
           "one-cycle pi-pulse costing 0.23 aJ, 488x below CMOS on quantum cost and\n"
           "0.49x once a 0.1% wall-plug laser is included. Si and graphene are rejected\n"
           "on physics (indirect gap, no gap). Quantum ESPRESSO inputs and a band-file\n"
           "parser are in place; the DFT runs themselves are not yet done.")
    if anchor in s and "screening done, DFT pending" not in s:
        s = s.replace(anchor, anchor + add, 1)
        s = s.replace("## Stage 2 \u2014 Candidate materials\n\nScreen graphene", "Screen graphene", 1)
        rm.write_text(s)
        print("    ROADMAP: Stage 2 recorded")
PYEOF

# ---------------------------------------------------------------------------
# 10. VERIFY
# ---------------------------------------------------------------------------
PY=python3
[ -x ./.venv/bin/python ] && PY=./.venv/bin/python

printf '\n[*] tests\n'
$PY -m pytest tests -q

printf '\n[*] screening table\n'
$PY scripts/stage2_screen.py

printf '\n[*] QE inputs\n'
$PY scripts/qe_inputs.py

printf '\n[*] git\n'
git init -q 2>/dev/null || true
git add -A
git -c user.email="bcc@localhost" -c user.name="BCC" commit -qm "Stage 2: Kane screening, material registry, Quantum ESPRESSO layer" 2>/dev/null \
  && printf '    committed\n' || printf '    nothing to commit\n'

printf '\n[+] done. next: make screen\n'
printf '    install QE:  apt install quantum-espresso\n'
