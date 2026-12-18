# NWChem RI-UMP2 reference for triplet O2

`o2_rimp2.nw` is the input and `o2_rimp2.out` the output of NWChem 7.3.1 (revision 23c3b41b) for
triplet O2 at 1.208 Å: UHF, then RI-UMP2 (`task rimp2`), with O 1s frozen in each spin. The output
has the job information block (host, paths, date), the timing lines and the performance table
removed; nothing else is changed.

The run matches QuantumEngine's test item "mp2: o2 parity" in every setting:

- basis 6-31G as in `data/basis_sets/6-31g.gbs`, written out in the input;
- fitting set `test/oracle/basis/oracle-def2-svp-jkfit.gbs`, Cartesian (60 fitting functions);
- the RI approximation `V`: the symmetric fit with `V^{-1/2}` of the Coulomb metric (NWChem keeps
  eigenvalues of `V` above 1e-8);
- occupied orbitals 9 α and 7 β, 7 and 5 of them correlated.

The SCF stops at an orbital-gradient norm of 1e-10 (reached: 2.6e-12) with integrals screened at
1e-14; the RI-MP2 step screens the three-center integrals at 1e-9.

| quantity | NWChem | QuantumEngine | difference |
|---|---|---|---|
| UHF energy | −149.545553689087 | −149.545553689108 | 2.1e-11 |
| UMP2 correlation | −0.238742629821 | −0.23874262954 (energy_tol 1e-10, the test item) | −2.8e-10 |
| | | −0.23874262975 (energy_tol 2e-12, commutator 1e-10) | −7.1e-11 |

The NWChem binary was built from the release source (gfortran 15.2, MPICH, OpenBLAS) with the
modules `nwdft mp2_grad rimp2` and without fast-math: `-ffast-math`, `-Ofast` and
`-funsafe-math-optimizations` were removed from every makefile before the build (the release
`src/config/makefile.h` adds `-ffast-math` to the default Fortran and C flags), and no object of the
built libraries records one of them among its compiler flags.

Reproducing: run `nwchem o2_rimp2.nw` with a build that includes `rimp2`.
