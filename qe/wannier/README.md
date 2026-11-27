# Wannier90 inputs

Purpose: compute E_p, the interband momentum matrix element, instead of
assuming 22 eV.

    pw.x < si_nscf.in
    wannier90.x -pp si
    pw2wannier90.x < si_wannier_pp.in
    wannier90.x si
    python3 ../../scripts/compute_ep.py si --k <K> --valence <v> --conduction <c>

The nscf step is not optional: pw2wannier90 needs the wavefunctions on the
dense grid that matches mp_grid, and the SCF grid is too coarse.

Prerequisites: `wannier90.x` and `pw2wannier90.x` on PATH. The first comes
from the wannier90 package; the second is built as part of Quantum ESPRESSO
and is only present if QE was compiled with Wannier90 support.

What to check in the wannier90 output:

  - Final spread. For silicon sp3, a few tens of A^2 is normal. A spread in
    the hundreds means the projections did not capture the manifold.
  - The disentanglement report (MoS2 only). If Omega_I does not fall, raise
    dis_num_iter or move dis_froz_max.
  - That the interpolated bands match the DFT bands. If they do not, H(R) is
    not describing the bands you think it is, and E_p will be wrong.

The .win files here use projection guesses and a 4x4x4 (Si) or 6x6x1 (MoS2)
mesh. Both are starting points. Converging E_p means raising the mesh until
E_p stops moving - a few percent is typical between 4x4x4 and 8x8x8.
