"""Physical constants and unit helpers for the BCC project.

All internal calculations are done in SI, with convenience converters
for the working units used in the literature: eV for energy, nm for
length, fs for time and THz/PHz for frequency.
"""

from __future__ import annotations

# --- Fundamental constants (CODATA 2018) -------------------------------
H_PLANCK = 6.62607015e-34        # J s
HBAR = 1.054571817e-34           # J s
E_CHARGE = 1.602176634e-19       # C
M_E = 9.1093837015e-31           # kg
C_LIGHT = 2.99792458e8           # m/s
EPS0 = 8.8541878128e-12          # F/m

# --- Unit conversions --------------------------------------------------
EV_TO_J = E_CHARGE
J_TO_EV = 1.0 / E_CHARGE
NM_TO_M = 1e-9
M_TO_NM = 1e9
FS_TO_S = 1e-15
S_TO_FS = 1e15
AU_TIME = 2.4188843265857e-17    # atomic unit of time, s

# --- Frequency ladder (Hz) ---------------------------------------------
HZ = 1.0
KHZ = 1e3
MHZ = 1e6
GHZ = 1e9
THZ = 1e12
PHZ = 1e15
EHZ = 1e18
ZHZ = 1e21
YHZ = 1e24
RHZ = 1e27
QHZ = 1e30

FREQUENCY_UNITS = {
    "GHz": GHZ,
    "THz": THZ,
    "PHz": PHZ,
    "EHz": EHZ,
    "ZHz": ZHZ,
    "YHz": YHZ,
    "RHz": RHZ,
    "QHz": QHZ,
}
