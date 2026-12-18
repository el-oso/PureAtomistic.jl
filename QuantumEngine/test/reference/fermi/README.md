# Fermi.jl RHF reference

A second correctness reference for the RHF total energy, next to the oracle
capture in `test/oracle/references.toml`. This environment is a comparison
target outside QuantumEngine's dependencies (as `PureXC/test/libxc/` is for
Libxc), so `libcint_jll` is allowed here.

Run from `QuantumEngine/` (the `,0` removes the interactive thread, which
GaussianBasis 0.5.1's threaded ERI loop cannot handle: it indexes per-thread
buffers by `threadid()` and fails with a `BoundsError` or a segmentation fault
otherwise):

    julia -t 3,0 --project=test/reference/fermi test/reference/fermi/rhf.jl

`rhf.jl` reads each case's geometry, unit and basis from `references.toml`,
runs `Fermi.HartreeFock.RHF()`, prints both energies and writes
`energies.toml`. It exits with an error when a difference exceeds 1e-9 Ha.

## Versions

Fermi.jl 0.5.0, GaussianBasis.jl 0.5.1, libcint_jll 6.1.2+1, Julia 1.13.4
(arm64 macOS). Fermi 0.5.0 restricts GaussianBasis to 0.5.x.

## Basis sets

Fermi.jl builds shells through `GaussianBasis.BasisSet(name, atoms)` with the
default `spherical = true` and has no option for Cartesian shells, so d shells
are spherical here and Cartesian in the oracle and QuantumEngine. Only
STO-3G and 6-31G (no d shells) are compared; 6-31G* is not.

GaussianBasis reads its own copies in `GaussianBasis/lib/*.gbs` (Basis Set
Exchange export, header version v0.8.13) and cannot load other files by path.
After dropping comment lines, blank lines and its leading `spherical` or
`cartesian` flag and `****` lines, `sto-3g.gbs` and `6-31g.gbs` are identical
to QuantumEngine's `data/basis_sets` copies (BSE 0.12); `rhf.jl` checks this
for every case and stops otherwise. The GaussianBasis copies were used.

## Settings

`scf_e_conv = 1e-12`, `scf_max_rms = 1e-10`, `scf_max_iter = 200`, `oda =
false` (the optimal-damping step divides by zero for H2, whose first density
is already converged), `diis` off for H2 only (the DIIS system is singular
once the error vector is exactly zero), GWH guess (Fermi default), charge 0,
multiplicity 1, no density fitting, double precision. Water geometry is given
in angstrom, H2 in bohr; Fermi converts internally.

## Results (Ha)

| case | Fermi.jl | oracle | Fermi - oracle |
|---|---|---|---|
| h2_rhf_sto3g_1e10 | -1.116714325176 | -1.116714325176 | +2.5e-13 |
| water_rhf_sto3g_1e10 | -74.963023162867 | -74.963023162178 | -6.9e-10 |
| water_rhf_631g | -75.983974465725 | -75.983974472322 | +6.6e-09 |

`water_rhf_631g` exceeds the 1e-9 agreement threshold. Fermi.jl's last
iteration there had an energy change of 7.1e-14 and a density RMS change of
2.9e-11. The oracle's 1e-12 capture of the same case (`water_rhf_631g_1e12`)
is -75.983974472323, 1e-12 from its 1e-10 capture. The full-precision values
are in `energies.toml`.

## RHF MP2

`mp2.jl` runs `Fermi.MollerPlesset.RMP2()` with conventional four-index integrals
(`df = false`) on `water_rhf_631g`, once with every orbital correlated and once
with `drop_occ = 1`, at the SCF settings above, and writes the table `mp2` of
`energies.toml`; `rhf.jl` and `mp2.jl` each keep the other's tables, and both
read `common.jl`. Run from `QuantumEngine/` with Julia 1.13.5 and the package
versions above:

    julia -t 3,0 --project=test/reference/fermi test/reference/fermi/mp2.jl

| case | frozen | correlation | total |
|---|---|---|---|
| water_rhf_631g | 0 | -0.128850912062 | -76.112825377787 |
| water_rhf_631g | 1 | -0.127813766247 | -76.111788231971 |
