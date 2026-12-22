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

## CCSD and (T)

`cc.jl` runs `Fermi.CoupledCluster.RCCSDpT()` with conventional four-index integrals
(`df = false`, `cc_e_conv = 1e-10`, `cc_max_rms = 1e-9`) at the SCF settings above on
`water_rhf_631g` (every orbital correlated, and with `drop_occ = 1`), `h2_rhf_sto3g_1e10` and
Crawford's STO-3G water (`../crawford/values.toml`), and writes the table `cc` of `energies.toml`.
Run from `QuantumEngine/`:

    julia -t 3,0 --project=test/reference/fermi test/reference/fermi/cc.jl

| case | frozen | CCSD correlation | (T) | total |
|---|---|---|---|---|
| water_rhf_631g | 0 | -0.135379495179 | -0.000995859750 | -76.120349820654 |
| water_rhf_631g | 1 | -0.134471263579 | -0.000984920131 | -76.119430649435 |
| h2_rhf_sto3g_1e10 | 0 | -0.020561618607 | 0 | -1.137275943783 |
| crawford_water_sto3g | 0 | -0.070680088813 | -0.000099877270 | -75.012859920126 |

Crawford's published values for his water are -0.070680088376 (CCSD) and -0.000099877272 ((T)).

## ROHF by direct minimization

`rohf.jl` is an independent restricted open-shell Hartree-Fock reference (the oracle has none).
The ROHF energy is the UHF energy expression of `P_a = C_a C_a'` and `P_b = C_b C_b'` from one
orthonormal orbital set `C = C0 exp(K)`: the first `n_b` columns are doubly occupied, the next
`n_a - n_b` singly occupied. `K` is antisymmetric over the core-open, core-virtual and
open-virtual pairs. The energy is minimized with Optim's LBFGS; its gradient is one first-order
directional derivative of the energy per rotation parameter, evaluated on PureTaylor numbers
(`exp(K)` by scaling and squaring of its Taylor series, written in the script). ForwardDiff is
not in the environment. The starting orbitals are the natural orbitals of Fermi.jl's UHF total
density; six restarts from rotated orbitals follow, and the lowest stationary point is kept (no second-order check; every restart reaches the same energy).
The integrals (S, T, V, ERI) come from GaussianBasis (libcint), the nuclear repulsion from Fermi;
the UHF energy of Fermi's own densities from these integrals reproduces Fermi's UHF energy to
1e-13 Ha, which checks the integrals and the energy expression.

Run from `QuantumEngine/` (same thread setting as above):

    julia -t 3,0 --project=test/reference/fermi test/reference/fermi/rohf.jl

The environment's Julia compat is 1.13, which PureTaylor requires (`[sources]` needs it too).
Versions: Optim 2.3.2 (no ForwardDiff in its dependencies; `[compat]` `Optim = "2"`), PureTaylor
0.2.0 (path), Julia 1.13.5. The resolved Manifest (not tracked) has no ForwardDiff entry and no `_jll` package beyond
the Julia standard-library ones, `libcint_jll`, `OpenLibm_jll` and `OpenSpecFun_jll`; the last
two enter through Fermi (SpecialFunctions), not through Optim or PureTaylor.

Cases are 6-31G (no d shells). The O2 geometry and the 6-31G basis are those of the oracle case
`o2_uhf_631g`; the OH radical sits at r_e = 0.96966 Angstrom of its X 2Pi state (K. P. Huber and
G. Herzberg, *Constants of Diatomic Molecules*, 1979, via the NIST Chemistry WebBook), as
`Fixtures.oh_radical()`.

Convergence: the Euclidean norm of the energy gradient over all rotation parameters, evaluated
at the final orbitals, is below 1e-10 (O2 7.2e-11, OH 1.8e-12). All six restarts converge to the
same energy within 2.5e-12 Ha (O2 1.2e-12, OH 2.5e-12), the limit of double-precision rounding
in the energy sum, so the energies are good to about 3e-12 Ha. For O2 the start from Fermi's UHF
orbitals converges to a different stationary point, 8.9e-4 Ha higher (`start_stationary_energy`);
the reported energy is the lower point found by every restart.

| case | ROHF (Ha) | Fermi UHF (Ha) | ROHF - UHF |
|---|---|---|---|
| o2_triplet_631g | -149.528857758299 | -149.545553689108 | +1.670e-02 |
| oh_radical_631g | -75.361848642819 | -75.363170126414 | +1.321e-03 |

## ROKS by direct minimization

`roks.jl` is the same minimization for the restricted open-shell Kohn-Sham energy (the oracle has
no restricted open-shell method). It includes `rohf.jl` for the rotation parametrization, the
minimizer loop, the starting orbitals and the six restarts, and replaces the energy: the core,
Coulomb and exact-exchange terms (exchange scaled by the functional's fraction, 0.2 for B3LYP) from
libcint integrals, plus the exchange-correlation energy on QuantumEngine's molecular grid (below)
with QuantumEngine's atomic orbitals and PureXC. Its gradient is one first-order directional
derivative per rotation parameter on PureTaylor numbers of the classical terms plus
`sum(V_a .* P_a(x)) + sum(V_b .* P_b(x))`, with the potentials `V_sigma` of QuantumEngine's
`xc_energy_potential!` held at the current rotation. The exchange-correlation evaluation (grid,
atomic orbitals, PureXC) is therefore shared with QuantumEngine: this reference checks the
effective Fock operator and the SCF algorithm, not that evaluation, which is checked against
Libxc and NWChem elsewhere.

Run from `QuantumEngine/` as for `rohf.jl` (`julia -t 3,0 --project=test/reference/fermi
test/reference/fermi/roks.jl`); the environment gains QuantumEngine and PureXC by path
(`[sources]`, `[compat]` 0.1) and still has no ForwardDiff entry and no `_jll` package beyond those
listed above. The four cases take 25 minutes on three threads and peak at 1.1 GiB on the level-1 grid; the two OH
cases on the 770-point grid alone take 48 minutes and peak at 3.6 GiB. Arguments are case-name prefixes
(`oh_` runs the OH cases only); the other cases of the table are kept. The run writes the tables
`roks` and `roks_meta` of `energies.toml`.

The atomic orbitals of QuantumEngine and GaussianBasis are compared on a bent water in 6-31G before
any case runs: the overlap and core Hamiltonian agree to 6.6e-10 and 6.6e-9 (the two programs
convert angstrom to bohr with constants that differ at the 1e-9 relative level), while exchanging
two p functions changes them by 0.50 and 3.8, so the orbital order and signs match. For each case
the two programs' overlap and core Hamiltonian then agree, up to one positive factor per orbital
(the normalization constants of contracted functions, equal to 1 within 1e-10), to 1.4e-13. The
exchange-correlation term is evaluated with QuantumEngine's orbitals, so the density matrices and
potentials are divided by that factor on the way in and out.

Cases: O2 triplet and OH radical, 6-31G, PBE and B3LYP, as in the ROHF table. The grid is 75 radial
shells with 302 Lebedev points per atom for O2 and with 770 for OH: the OH radical is linear with a
degenerate pi pair, and on 302 points the energy of a rigid rotation of the density about the bond
axis has a ripple of 1.0e-8 Ha, on 770 points 4.6e-11 Ha. Convergence: the
gradient norm at the final orbitals is below 1e-10 (at most 4.4e-11 for the reported energy). The
six restarts (from rotated orbitals, after the start from Fermi's UHF natural orbitals) end at one
energy for O2 (spread 1.9e-12 Ha PBE, 4.5e-12 B3LYP) and, on 770 points, for OH within 2.3e-11 (PBE)
and 1.5e-11 Ha (B3LYP) at gradient norms of 2e-12 to 5e-11. The reported energy is that of the start
from Fermi's orbitals; every restart lies within the spread of it.

| case | grid (radial, Lebedev) | ROKS (Ha) | restart spread (Ha) |
|---|---|---|---|
| o2_triplet_631g_pbe | 75, 302 | -150.126806939428 | 1.9e-12 |
| o2_triplet_631g_b3lyp | 75, 302 | -150.264242280333 | 4.5e-12 |
| oh_radical_631g_pbe | 75, 770 | -75.620823677071 | 2.3e-11 |
| oh_radical_631g_b3lyp | 75, 770 | -75.707424762282 | 1.5e-11 |
