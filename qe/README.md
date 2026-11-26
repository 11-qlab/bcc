# Quantum ESPRESSO inputs for Stage 2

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
