# Density functional theory

`QuantumEngine.DFT` holds Kohn–Sham density functional theory on molecular grids. Its
`ArgumentError` and `DimensionMismatch` messages start with `dft:`, and so does the error
`FunctionalUnavailable` (in `Errors`).

## Functional registry

A method word of the input names an exchange-correlation functional of PureXC with its weights,
exact-exchange fraction and PT2 fractions; [`resolve_functional`](@ref QuantumEngine.DFT.resolve_functional)
returns it as an [`XCSpec`](@ref QuantumEngine.DFT.XCSpec). The fractions live in the functional
alone: [`exx`](@ref QuantumEngine.DFT.exx) and [`pt2`](@ref QuantumEngine.DFT.pt2) read
`PureXC.exx_fraction` and `PureXC.pt2_fractions`, so a hybrid's semilocal weights (PBE0's 0.75 on
PBE exchange) and its exact-exchange fraction come from one place.

Each method has its own concrete `XCSpec` type. `resolve_functional(Val(method), T)` infers;
`resolve_functional(f, method::Symbol, T)` looks the word up at run time and calls `f(spec)`, a
function barrier that is type-stable when `f` returns one type for every method.

A method of the reference program that QuantumEngine cannot evaluate yet throws `FunctionalUnavailable`,
printed as `dft: method <name> needs <missing parts> (<note>)`:

| method | what QuantumEngine lacks |
|---|---|
| `scan`, `m06l`, `m062x` | a registry entry (PureXC has the functionals) |
| `b97x_d` | range-separated exact exchange |
| `wb97m_v` | range-separated exact exchange and the VV10 nonlocal term |
| `pbe_vdw`, `b88_vdw` | the vdW-DF nonlocal term (the exchange named, PW92 correlation and the nonlocal correlation of Dion et al. 2004) |

```@docs
QuantumEngine.DFT.XCSpec
QuantumEngine.DFT.resolve_functional
QuantumEngine.DFT.available_functionals
QuantumEngine.DFT.exx
QuantumEngine.DFT.pt2
```

## Atomic quadrature

The radial rule is Mura–Knowles: the midpoints `x = (2i - 1)/2n` mapped by `r = -r_mk ln(1 - x³)` with
`r_mk = 5 R`, `R` from `BRAGG_SLATER` (Z = 1–18 the reference program's table, Z = 19–35 Slater 1964,
Z = 36 the reference program's 2.079 bohr since Slater 1964 has no krypton radius).
[`grid_level_spec`](@ref QuantumEngine.DFT.grid_level_spec) gives the levels 0–4 as
(50, 110), (75, 302), (99, 302), (150, 302) and (250, 302) radial shells and angular points.

The double-exponential (DE2) radial rule of Dasgupta & Herbert, J. Comput. Chem. 38, 869 (2017) is selected
with `AtomicGridSpec(n, order; radial = DE2Radial(n, a))`; without `radial` the grid is Mura–Knowles, unchanged.
Its nodes are `r = exp(a x − e^{−x})` at `x = i h` for the `n` consecutive integers `i₀, …, i₀ + n − 1`,
with weights `h (a + e^{−x}) r³` for `∫ f(r) r² dr`; `a` is per element. The paper's node spacing `h` and
index range come from Mitani, Theor. Chem. Acc. 130, 645 (2011) and Mitani & Yoshioka, Theor. Chem. Acc. 131,
1169 (2012), which were not available, so `h` and `i₀` follow an accuracy rule: for each `(n, a)` the pair
with the smallest worst relative error over 56 radial integrals with closed forms, `∫ rᵖ e^{−ζr} r² dr` for
p = 0, 1, 2 and ζ = 0.1 to 100, and `∫ e^{−αr²} r² dr` for α = 0.1 to 1000 (`test/scans/de2_radial.jl` holds the
search; the tests re-evaluate every table row and check that it is a local minimum). The worst errors are
2.4e-9 to 3.6e-9 for 75 nodes and 1.2e-11 to 2.4e-11 for 99. The exact values replace the derived ones if the
papers become available. Measured on water (HF/6-31G, unpruned L302 and L590 rules), ∫ρ − 10 is −4.3e-6 (75 nodes,
a = 2.2) and 7.1e-6 (a = 2.6), 1.5e-6 (99 nodes with 590 points, a = 2.6) and 1.1e-6 (a = 2.1), against 3.8e-7
and 4.0e-8 for Mura–Knowles with 75 × 302 and 99 × 590: the ∫ρ error of the derived grids is one to two orders
of magnitude larger than that of Mura–Knowles, and its cause is not diagnosed.

The angular rules of 6, 26, 38, 50, 86, 110, 146, 194, 302, 350, 434, 590 and 770 points are octahedral orbit tables computed
by `test/scans/lebedev_solve.jl` (Levenberg–Marquardt from seeded random starts on the octahedral
moment equations, on equations scaled by the Cholesky factor of their exact Gram matrix, polished by
Newton's method in 256-bit arithmetic, 30 stored digits). Every rule was found by the search as the
only admissible solution of its orbit structure, with positive weights. The 86-point rule has the
orbit structure (1, 0, 1, 2, 1, 0) and the 350-point rule (1, 0, 1, 6, 2, 3); the structure (1, 0, 1, 3, 0, 0)
of 86 points, whose unknowns also equal its equations, found no solution in a 9-minute single-thread search. A rule that misses its degree
in the tests is reported with the orbit holding the largest residual.

The rules of 6, 38 and 146 points have the orbit structures (1, 0, 0, 0, 0, 0), (1, 0, 1, 0, 1, 0) and
(1, 1, 1, 3, 0, 1); each has its degree's number of unknowns equal to its equations and the search found one
admissible solution in 2.6 s, 10 s and 47 s on 4 threads.

The rules of 974 and 1202 points are not shipped: the same solver, run for its 60-minute budget on
3 threads, found no admissible solution for the orbit structures (1, 0, 1, 13, 3, 12) at 974 points
(154632 starts) and (1, 1, 1, 13, 4, 16) at 1202 points (298560 starts). Those structures
make the number of unknowns equal the number of equations; other splits between the orbit kinds
were not searched. The 770-point rule was found after 560 starts (27 s), and a further 600 s of
search found no second admissible solution.

The rules of 1454 to 5810 points are not shipped.

The tests integrate every real spherical harmonic up to the rule's degree: the
stored parameters in BigFloat to 2e-30, and the rules in `Float64` and `Float32` to 1.1 eps of the
type.

## Molecular grid

`build_grid` joins the atomic grids (the radial and angular rules above, centered on each atom) with
the Becke (1988) partition: three smoothing iterations of `s ← ½ s (3 − s²)`, the size adjustment
`a = u/(u² − 1)` clamped to ±½, a normalization sum below 1e-14 giving weight 0. Each point keeps the
weight `4π w_rad w_ang w_Becke` of the atom that made it; points with a Becke weight below 1e-14,
and points whose weight has a magnitude of at most 1e-20, are dropped. The cost per point is O(natoms²), as the reference
program's. The result does not depend on the number of workers: each atom is built by one task and
the atoms are joined in order.

The nuclear derivative of the weights has two forms. `becke_weight_gradient!` fills the whole array
`∂w_A(r_p)/∂X_D`, `3 × natoms × natoms × npoints` numbers. `becke_weight_gradient_contract!` forms
only what the Becke weight term of a nuclear gradient needs. Each point moves with its host atom
(the atom whose grid made it), and the call adds `c_p ∂w_host(r_p)/∂X_D / w_host(r_p)` to
`G[D, :]` for every other nucleus `D` and the negative of their sum to the host. With
`c_p = w_p e_p`, the grid weight times the energy density, the result is the weight term of the
derivative of `Σ_p w_p e_p`. The columns of `G` sum to zero up to rounding. The cost per point is
one weight evaluation plus the derivatives of every cell product, O(natoms²). The scratch is
O(natoms²): an inverse-distance table and per-atom vectors, 87 KB at 100 atoms and 8 MB at 1000. A point with `c_p = 0` is skipped. A point with nonzero `c_p` whose host weight is 0
throws, since `c_p / w_host` is undefined there; `build_grid` never keeps such a point.

Each atom's points are split by octree (cells cut at the center of their bounding box, octants in
the order x, y, z) until a cell holds at most `max_batch` = 256 points, and consecutive cells are then
joined while their union still fits, so a batch averages about 220 points on water at level 1 (the
unjoined leaves averaged 34). A batch lists the shells whose extent reaches its bounding sphere. A
shell's extent is the radius beyond which `|c| N r^l exp(-α r²)`, with `N` the largest Cartesian
component norm and `c` the stored contraction coefficient, stays below 1e-15 divided by the
number of primitives, so that the sum over primitives is below 1e-15: the screen is on the
normalized function's value bound, the reference program's `|φ| > 1e-15` test made per batch.

An atom-centred Gaussian `exp(-|r - R_O|²)` on water integrates to `π^{3/2}` within 5.6e-8 at
levels 1 and 3, the error of the L302 rule on the neighbouring atoms' grids.

```@docs
QuantumEngine.DFT.becke_weights!
QuantumEngine.DFT.becke_weight_gradient!
QuantumEngine.DFT.becke_weight_gradient_contract!
QuantumEngine.DFT.BeckeWorkspace
QuantumEngine.DFT.build_grid
QuantumEngine.DFT.MolecularGrid
QuantumEngine.DFT.shell_extents
QuantumEngine.DFT.grid_level_spec
QuantumEngine.DFT.BRAGG_SLATER
QuantumEngine.DFT.DE2Radial
QuantumEngine.DFT.double_exponential_radial!
QuantumEngine.DFT.double_exponential_radial
```

## Pruned atomic grids

`AtomicGridSpec(nradial, order; pruning = scheme)` gives each radial shell the Lebedev rule that a
[`PruningScheme`](@ref QuantumEngine.DFT.PruningScheme) assigns to its radius, with `order` the rule of the
valence shells. No scheme is available as a named option: `DFT.nwchem_default`, `DFT.sg2_like` and `DFT.sg3_like`
are defined but not exported, because their energy errors exceed 1e-6 Eh on part of the reference set
("Energy errors" below). A rule size the schedule can use that has no table throws a `dft:` `ArgumentError` when
the spec is built; without `pruning` the grid is the unpruned grid of the same spec. The default grid is level 1, unpruned.

**NWChem's scheme.** NWChem 7.3.1 (ECL-2.0) prunes in `src/nwdft/grid/grid_list.F`, in terms of the
index of the Lebedev size in its list `xc_leb_nrd2acc` (38, 50, 74, 86, 110, 146, 170, 194, 230, 266, 302,
350, 434, 590, ...). With the full rule at index `n` and `r₁ … r₄` the four radii below in units of
the Bragg–Slater radius of the atom, a shell at radius `r` gets index 2 for `r < r₁`, index 4 for
`r₁ ≤ r < r₂`, `max(n − 1, 4)` for `r₂ ≤ r < r₃`, `n` for `r₃ ≤ r < r₄` and `max(n − 1, 1)` for
`r ≥ r₄`:

| series | `r₁` | `r₂` | `r₃` | `r₄` |
|---|---|---|---|---|
| Z ≤ 2 | 0.25 | 0.5 | 1.0 | 4.5 |
| 3 ≤ Z ≤ 10 | 0.1667 | 0.5 | 0.9 | 3.5 |
| Z ≥ 11 | 0.1 | 0.4 | 0.8 | 2.5 |

NWChem's default (`medium`) grid has 45 (H) or 49 (C, O) radial shells and a full rule of 434 points
(for the shells of H–Ne), so the rules in use are 50, 86, 350 and 434 points. NWChem does not print
the angular rule of a shell or a point count per atom. A run with `print debug griddebug quadrature`
(`test/reference/dft/atoms.sh`, single H, C and O atoms, PBE, 6-31G, the default grid; the SCF of the
open-shell atoms is not converged and is not used) prints, per radial shell, `ictr, irsh, iang`: the
Lebedev index of the shell, and the radial nodes. `outputs/default_atom_<element>_pbe.shells` and `.radial`
keep them. The point count of an atom is the sum of the sizes of the printed indices:

| atom | shells | shells of 50, 86, 350, 434 points | points |
|---|---|---|---|
| H | 45 | 18, 4, 11, 12 | 10302 |
| C | 49 | 21, 8, 9, 11 | 9662 |
| O | 49 | 22, 8, 8, 11 | 9362 |

The item "pruning: nwchem point counts" evaluates the schedule at NWChem's printed radial nodes and
requires the same rule on every shell, and so the same count. NWChem's own tally in `grid_list.F`
(`nq_ctr_tot`, shown by `print debug griddebug`) adds the full rule for every shell (19530 = 45 × 434 for H)
and is not the pruned count; the printed rule indices are. Its radial nodes depend on the molecule and
basis (the printed radial cutoff is 4.0 for the atoms and 6.0 in water), so QuantumEngine's own
Mura–Knowles nodes, `r = −5R ln(1 − x³)`, give different shell counts per region: with 75 shells and a full rule of 434 points
the schedule gives 18066 (H), 18042 (C) and 18306 (O) points per atom, of 32550. On water with
75 shells and 434 points, ∫ρ of the Hartree–Fock density differs from 10 by −1.6457e-7 on the unpruned grid
and −1.6448e-7 on the pruned one (the L434 rule's error on the neighbouring atoms' grids dominates both).
The radii in the schedule are NWChem's own Bragg–Slater radii (`NWCHEM_BRAGG_SLATER`, in angstrom),
not the `BRAGG_SLATER` scale of the Mura–Knowles nodes: with the latter a shell of C and of O falls on the
other side of a boundary than in NWChem's grid.

SG-1 is not defined.

### SG-2-like and SG-3-like grids

`sg2_like(Z)` and `sg3_like(Z)` give the atomic grid of an element: 75 or 99 double-exponential radial
shells and a [`ShellPartition`](@ref QuantumEngine.DFT.ShellPartition), the Lebedev rule of each shell
from the innermost, with the partitions and the parameter `a` of Table 1 of Dasgupta & Herbert, J. Comput. Chem. 38,
869 (2017). `sg2_like_specs()` and `sg3_like_specs()` are the tables `build_grid` takes, for Z = 1–36.

These are **not the published SG-2 and SG-3**: the node spacing and index range of their radial grid are
derived by the accuracy rule above, not taken from the source papers, so the exact values replace the derived
ones if the papers become available.

**Accuracy on water.** ∫ρ − 10 of the HF/6-31G density is 8.7e-6 on the SG-2-like grid (21876 points) and
−1.7e-5 on the SG-3-like grid (50086 points), against 3.8e-7 on the unpruned Mura–Knowles (75, 302) grid (67516
points) and 4.0e-8 on (99, 590) (173726 points); "Energy errors" below separates the radial rule from the
pruning. The result
depends strongly on the choice among radial grids of nearly equal test-set error: the same rule with Gaussian
exponents extended to 1e5 gives 1.2e-3 on the SG-2-like grid. The energy errors are in "Energy errors" below:
the SG-2-like and SG-3-like grids fail the 1e-6 Eh criterion and are not exported.

**Point counts.** The 14 tabulated elements of each grid keep 34.93% (SG-2-like, 31.3% to 39.0% per
element) and 30.84% (SG-3-like, 28.5% to 33.7%) of the unpruned (75, 302) and (99, 590) points, against 34%
and 30% in the paper. The counts per atom are the printed totals of Table 1 (for example 8574 for O and 7094
for H in SG-2-like, 18946 and 16710 in SG-3-like).

**Elements without a row.** An element outside the table has the unpruned (75, 302) or (99, 590)
Mura–Knowles grid (`dft:` the paper uses an Euler–Maclaurin–Lebedev grid there, which is not implemented).
These are He, Ne, Ar and Z ≥ 19 for both grids. Two rows of Table 1 are an "unresolved table row" and are not
used, because their partition does not add up to the printed total of points and the printed table could
not be re-read: Si for SG-2 (the partition with 50 × 4 shells in the last region gives 8198, not 8342) and Mg
for SG-3 (the partition gives 15210, not 16532). Si (SG-2-like) and Mg (SG-3-like) take the unpruned grid.
In the SG-3 rows given for two elements (Li/Na, Be/Al, B/Si, F/Cl), `a` is assigned in the order the
elements are listed.

### Energy errors

Kohn–Sham energies in 6-31G of water, the O2 triplet (unrestricted) and benzene with LDA, PBE, BLYP, B3LYP,
PBE0, the Kohn–Sham part of B2PLYP and DSD-PBEP86 (the MP2 part is not grid-dependent to first order and is not
measured), and TPSS (separate table), at `energy_tol = 1e-10`. `bench/pruned_grid_energy.jl` runs the cells and
`bench/pruned_grid_table.jl` builds the tables; `bench/results/pruned_grids_2026-12-19.jsonl` holds every cell.
Errors are in units of 1e-6 Eh, the criterion being 1.

References. (a) QuantumEngine's own unpruned limit grid `AtomicGridSpec(150, 770)` for every cell. (b) NWChem
7.3.1's converged limit (`test/reference/dft/energies.toml`) for every molecule and method; QuantumEngine's limit
differs from it by at most 0.02 (water), 0.03 (O2; DSD-PBEP86 0.43), 0.24 (benzene; TPSS 0.86), and the
benzene limits of BLYP, B3LYP, PBE0, TPSS, B2PLYP and DSD-PBEP86 are NWChem's (300, 2702) energies. (c) NWChem at
the same grid settings: its matched level-1 grid (the `[matched]` entries; level 1 agrees with it to 0.22 or
better, water and O2, the methods that have an entry) and its matched grid with NWChem's angular pruning
(`[matched_pruned]`, 75 radial points, Lebedev 434) for `nwchem_default`. NWChem's own default grid (45 or 49
radial shells, Erf1 partition; PBE only, `README.md` of `test/reference/dft`) is not `nwchem_default` of
QuantumEngine and is not used as (c). NWChem has no SG-2-like or SG-3-like grid, so there is no (c) for them.

Error against the limit grid (a), non-meta functionals:

| molecule | method | level 1 | (75, 434) unpruned | `nwchem_default` | SG-2-like | SG-3-like |
|---|---|---|---|---|---|---|
| water | lda | +0.20 | +0.12 | +0.12 | +44.61 | +22.34 |
| water | pbe | +0.02 | +0.13 | +0.13 | +54.53 | +25.42 |
| water | blyp | −0.00 | +0.19 | +0.19 | +18.14 | +16.35 |
| water | b3lyp | +0.01 | +0.15 | +0.15 | +16.01 | +13.71 |
| water | pbe0 | +0.04 | +0.08 | +0.08 | +44.73 | +20.76 |
| water | b2plyp | +0.00 | +0.09 | +0.09 | +8.35 | +7.59 |
| water | dsd_pbep86 | +0.02 | −0.04 | −0.03 | +11.55 | +5.30 |
| o2 | lda | +1.04 | −0.09 | −0.09 | −100.35 | −21.30 |
| o2 | pbe | +0.85 | −0.25 | −0.25 | −36.80 | −19.32 |
| o2 | blyp | +0.79 | −0.15 | −0.16 | −12.77 | −20.94 |
| o2 | b3lyp | +0.67 | −0.12 | −0.12 | −13.09 | −17.04 |
| o2 | pbe0 | +0.68 | −0.21 | −0.21 | −33.97 | −14.75 |
| o2 | b2plyp | +0.40 | −0.07 | −0.08 | +4.67 | −10.03 |
| o2 | dsd_pbep86 | +1.02 | +0.95 | +0.95 | −12.92 | −8.21 |
| benzene | lda | −2.00 | +0.69 | +0.81 | −6014.77 | −3325.93 |
| benzene | pbe | −0.30 | +2.30 | +2.44 | −5249.88 | −2561.48 |
| benzene | blyp | −7.44 | −1.61 | −1.44 | −4541.10 | −2345.97 |
| benzene | b3lyp | −5.43 | −1.12 | −0.99 | −3883.43 | −2035.64 |
| benzene | pbe0 | +1.35 | +2.73 | +2.83 | −4322.63 | −2124.14 |
| benzene | b2plyp | −3.16 | −0.77 | −0.70 | −2265.45 | −1179.44 |
| benzene | dsd_pbep86 | +0.17 | +0.58 | +0.53 | −1805.48 | −925.15 |

TPSS (meta-GGA):

| molecule | level 1 | (75, 434) unpruned | `nwchem_default` | SG-2-like | SG-3-like |
|---|---|---|---|---|---|
| water | +0.16 | +0.25 | +0.27 | −136.76 | −22.87 |
| o2 | +1.95 | −0.37 | −0.37 | −152.13 | −11.77 |
| benzene | +10.18 | +8.05 | +8.18 | −5903.79 | −3154.72 |

Error against NWChem's converged limit (b) and against NWChem at the same grid settings (c), every molecule and
method (`bench/pruned_grid_table.jl`). Each cell is the error against QuantumEngine's limit grid (a), against
NWChem's limit (b) and against NWChem at the same settings (c), in 1e-6 Eh; "n/a" is a reference that does not
exist. (c) is NWChem's matched level-1 run for `level1` and NWChem's matched run with its angular pruning
(`[matched_pruned]`) for `nwchem_default`; the matched runs use NWChem's radial scale (3.3 R_BS, README.md of
`test/reference/dft`) and not QuantumEngine's, so (c) is a comparison at equal point counts per radial and angular
rule, not bitwise identical settings. NWChem cannot run the SG-2-like and SG-3-like grids (its `GRID` directive
takes one radial and one angular size per atom type, and its angular pruning is a fixed five-range schedule that
`dft:no_prune` switches on or off; `doc/user/dft.tex`, section "GRID", and `grid_list.F`), so they have no (c).
The benzene limits of BLYP, B3LYP, PBE0, TPSS, B2PLYP and DSD-PBEP86 are NWChem's (300, 2702) energies
(`test/reference/dft/README.md`).

| molecule | method | level 1 | (75, 434) unpruned | `nwchem_default` | SG-2-like | SG-3-like |
|---|---|---|---|---|---|---|
| water | lda | +0.20 / +0.20 / +0.10 | +0.12 / +0.12 / n/a | +0.12 / +0.12 / +0.04 | +44.61 / +44.61 / n/a | +22.34 / +22.34 / n/a |
| water | pbe | +0.02 / +0.02 / +0.03 | +0.13 / +0.13 / n/a | +0.13 / +0.13 / +0.04 | +54.53 / +54.53 / n/a | +25.42 / +25.42 / n/a |
| water | blyp | −0.00 / −0.01 / +0.03 | +0.19 / +0.18 / n/a | +0.19 / +0.18 / +0.06 | +18.14 / +18.13 / n/a | +16.35 / +16.34 / n/a |
| water | b3lyp | +0.01 / +0.01 / +0.03 | +0.15 / +0.14 / n/a | +0.15 / +0.14 / +0.05 | +16.01 / +16.00 / n/a | +13.71 / +13.70 / n/a |
| water | pbe0 | +0.04 / +0.04 / +0.03 | +0.08 / +0.08 / n/a | +0.08 / +0.08 / +0.03 | +44.73 / +44.72 / n/a | +20.76 / +20.76 / n/a |
| water | b2plyp | +0.00 / −0.00 / +0.02 | +0.09 / +0.09 / n/a | +0.09 / +0.09 / +0.03 | +8.35 / +8.35 / n/a | +7.59 / +7.59 / n/a |
| water | dsd_pbep86 | +0.02 / +0.04 / +0.22 | −0.04 / −0.02 / n/a | −0.03 / −0.01 / +0.35 | +11.55 / +11.57 / n/a | +5.30 / +5.32 / n/a |
| o2 | lda | +1.04 / +1.04 / n/a | −0.09 / −0.10 / n/a | −0.09 / −0.10 / −0.00 | −100.35 / −100.36 / n/a | −21.30 / −21.31 / n/a |
| o2 | pbe | +0.85 / +0.84 / +0.03 | −0.25 / −0.27 / n/a | −0.25 / −0.27 / −0.05 | −36.80 / −36.81 / n/a | −19.32 / −19.34 / n/a |
| o2 | blyp | +0.79 / +0.76 / n/a | −0.15 / −0.18 / n/a | −0.16 / −0.19 / +0.00 | −12.77 / −12.80 / n/a | −20.94 / −20.97 / n/a |
| o2 | b3lyp | +0.67 / +0.64 / +0.00 | −0.12 / −0.14 / n/a | −0.12 / −0.14 / +0.00 | −13.09 / −13.11 / n/a | −17.04 / −17.06 / n/a |
| o2 | pbe0 | +0.68 / +0.68 / n/a | −0.21 / −0.22 / n/a | −0.21 / −0.22 / −0.04 | −33.97 / −33.98 / n/a | −14.75 / −14.76 / n/a |
| o2 | b2plyp | +0.40 / +0.38 / n/a | −0.07 / −0.09 / n/a | −0.08 / −0.09 / +0.00 | +4.67 / +4.66 / n/a | −10.03 / −10.05 / n/a |
| o2 | dsd_pbep86 | +1.02 / +0.60 / n/a | +0.95 / +0.52 / n/a | +0.95 / +0.52 / −0.74 | −12.92 / −13.35 / n/a | −8.21 / −8.63 / n/a |
| benzene | lda | −2.00 / −2.04 / n/a | +0.69 / +0.66 / n/a | +0.81 / +0.77 / +0.88 | −6014.77 / −6014.81 / n/a | −3325.93 / −3325.97 / n/a |
| benzene | pbe | −0.30 / −0.53 / n/a | +2.30 / +2.07 / n/a | +2.44 / +2.20 / +1.05 | −5249.88 / −5250.11 / n/a | −2561.48 / −2561.71 / n/a |
| benzene | blyp | −7.44 / −7.41 / n/a | −1.61 / −1.57 / n/a | −1.44 / −1.41 / +0.81 | −4541.10 / −4541.07 / n/a | −2345.97 / −2345.94 / n/a |
| benzene | b3lyp | −5.43 / −5.41 / n/a | −1.12 / −1.09 / n/a | −0.99 / −0.96 / +0.68 | −3883.43 / −3883.41 / n/a | −2035.64 / −2035.62 / n/a |
| benzene | pbe0 | +1.35 / +1.10 / n/a | +2.73 / +2.49 / n/a | +2.83 / +2.59 / +0.82 | −4322.63 / −4322.87 / n/a | −2124.14 / −2124.39 / n/a |
| benzene | b2plyp | −3.16 / −3.13 / n/a | −0.77 / −0.74 / n/a | −0.70 / −0.67 / +0.37 | −2265.45 / −2265.42 / n/a | −1179.44 / −1179.41 / n/a |
| benzene | dsd_pbep86 | +0.17 / +0.29 / n/a | +0.58 / +0.69 / n/a | +0.53 / +0.65 / +1.02 | −1805.48 / −1805.37 / n/a | −925.15 / −925.03 / n/a |

TPSS, the same three references:

| molecule | level 1 | (75, 434) unpruned | `nwchem_default` | SG-2-like | SG-3-like |
|---|---|---|---|---|---|
| water | +0.16 / +0.17 / +0.07 | +0.25 / +0.25 / n/a | +0.27 / +0.27 / +0.06 | −136.76 / −136.75 / n/a | −22.87 / −22.87 / n/a |
| o2 | +1.95 / +1.94 / +0.08 | −0.37 / −0.37 / n/a | −0.37 / −0.37 / −0.10 | −152.13 / −152.13 / n/a | −11.77 / −11.78 / n/a |
| benzene | +10.18 / +9.32 / n/a | +8.05 / +7.18 / n/a | +8.18 / +7.31 / +1.31 | −5903.79 / −5904.65 / n/a | −3154.72 / −3155.59 / n/a |

Worst |error| over the non-meta methods (a / b / c, 1e-6 Eh): `nwchem_default` 2.83 / 2.59 / 1.05; SG-2-like
6014.77 / 6014.81 / n/a; SG-3-like 3325.93 / 3325.97 / n/a. TPSS: `nwchem_default` 8.18 / 7.31 / 1.31. Against
NWChem at the matched settings, `nwchem_default` is within 0.35 on water, 0.74 on O2 and 1.05 on benzene
(non-meta), and 1.31 on benzene TPSS.

**Verdict (criterion: within 1e-6 Eh for every molecule and method, against both references).**

- *SG-2-like and SG-3-like fail.* The worst non-meta errors against (a) are 6015 (SG-2-like, benzene LDA) and
  3326 (SG-3-like), against (b) 6015 and 3326 (the same cells); on water PBE they are 54.5 and 25.4; the smallest error of any cell is 4.7 (SG-2-like, O2
  B2PLYP). Both fail on every molecule, for non-meta and meta functionals. They are not exported.
- *`nwchem_default` fails on benzene, not on water or O2.* Water and O2 are within 0.95 of (a) (non-meta),
  within 0.52 of (b) and within 0.74 of (c); benzene is +2.44 (PBE), +2.83 (PBE0) and −1.44 (BLYP) against (a),
  +2.20, +2.59 and −1.41 against (b), and +1.05 (PBE), +0.82 (PBE0) and +1.02 (DSD-PBEP86) against (c); TPSS
  is +8.18 (a), +7.31 (b) and +1.31 (c). Its pruning is not the cause: the unpruned (75, 434) grid it
  prunes has the same errors to 0.17 (benzene PBE +2.30, TPSS +8.05), so the 75-shell Mura–Knowles radial rule at
  this angular order is the limit, and level 1 itself is 7.44 off on benzene BLYP and 10.18 on benzene TPSS.
  By the criterion as written the scheme is not available, and it is not exported; the pruning removes 44% of the
  points of (75, 434) on water (54016 of 97050) at an energy cost of at most 0.02 (water), 0.01 (O2) and 0.17
  (benzene).
- A scheme that misses only on a meta-GGA would be available for non-meta functionals; none qualifies, because
  `nwchem_default` also misses on non-meta benzene.

**Cause: the radial rule and the pruning.** PBE energy error against the limit grid and electron-count error of the
Hartree–Fock density, both in 1e-6 (`bench/pruned_grid_energy.jl diag`); each SG-like row is the same angular
rule and `a`:

| molecule | grid | points | PBE error | electron-count error |
|---|---|---|---|---|
| water | SG-2 parent, Mura–Knowles (75, 302) | 67516 | +0.02 | +0.38 |
| water | SG-2 parent, double-exponential, no pruning | 66502 | +5.97 | −4.28 |
| water | SG-2-like (double-exponential, pruned) | 21876 | +54.53 | +8.66 |
| water | SG-3 parent, Mura–Knowles (99, 590) | 173726 | −0.02 | +0.04 |
| water | SG-3 parent, double-exponential, no pruning | 171586 | −0.16 | +1.52 |
| water | SG-3-like | 50086 | +25.42 | −16.55 |
| benzene | SG-2 parent, Mura–Knowles | 260398 | −0.30 | +9.24 |
| benzene | SG-2 parent, double-exponential, no pruning | 234448 | −64.44 | +92.00 |
| benzene | SG-2-like | 65396 | −5249.90 | +4292.20 |
| benzene | SG-3 parent, Mura–Knowles | 670072 | +0.06 | −1.17 |
| benzene | SG-3 parent, double-exponential, no pruning | 601104 | −25.03 | +25.14 |
| benzene | SG-3-like | 144472 | −2561.50 | +3156.20 |

The derived node spacing of the double-exponential rule is a contributor: with no pruning at all its error is 220
to 420 times that of Mura–Knowles on water SG-2 (5.97 against 0.02) and on benzene (−64.44 against −0.30 for SG-2,
−25.03 against +0.06 for SG-3), above the criterion in each; on water SG-3 alone it is −0.16. It is not the main
cause of the failure: the pruning on top of it adds 49 (water SG-2), 26 (water SG-3), 5200 and 2500 (benzene SG-2
and SG-3), which is 8 times the radial error on water SG-2 and 80 to 100 times on benzene. Whether the published `h` and index range would remove the pruned
error is not known, because they are not available. Running the SG partitions on the Mura–Knowles nodes (error −176
and −218 on water, −8263 and −7262 on benzene) does not separate the two, because the partitions give a shell count
per region that belongs to the double-exponential node distribution.

## Atomic orbitals on a batch

`evaluate_aos!` fills an `AOBatch` with the Cartesian AOs of a list of shells, and their gradients,
at the points of one batch: `φ[μ, p]` and `∇φ[μ, p, c]`, with the component last, for the AOs in
the order of the shell list, and `idx` naming each row's AO in the basis. A Cartesian component is
`f x^lx y^ly z^lz R(r)` with `f = 1/√((2lx−1)!!(2ly−1)!!(2lz−1)!!)` and `R` the contraction of the
normalized primitives; the gradient is `f (lx x^{lx−1} … R + x^{lx+1} … R'(r)/r)`. The
primitives are summed one at a time over all points of the batch, so the inner loop is arithmetic
only: `exp` is evaluated by a polynomial (`x = n ln 2 + r`, Taylor series of `exp r`, `2^n` from the
exponent bits) that is within 1 eps of the correctly rounded value, and the loop vectorizes. The
values agree with a BigFloat evaluation to 1.2 eps of the contraction's conditioned term sum, the
gradients to 0.7 eps, and the quadrature `Σ w φ_μ φ_ν` of 6-31G\* on water matches the analytic
overlap within 4.5e-7 at levels 1 and 3, the error of the L302 rule.

A batch built with `derivatives = 2` also holds the second derivatives `∇∇φ[μ, p, k]`, `k` = 1 to
6 for xx, xy, xz, yy, yz, zz, read by `ao_hessian`. With `P = x^lx y^ly z^lz`, `S = R'(r)/r` and
`U` the sum of the primitives times `4α²`, they are `∂²P/∂x² R + (2lx + 1) P S + x² P U` and
`∂²P/∂x∂y R + (y ∂P/∂x + x ∂P/∂y) S + x y P U`, the three radial sums taken in one pass over the
points per primitive. The values and gradients of such a batch are identical to those of a batch
with `derivatives = 1`. The second derivatives agree with a BigFloat central difference to
3.0 eps of a conditioned term sum, and with the same AO evaluated on second-order Taylor
numbers (PureTaylor), which the tests keep as the reference; that form takes 1.2 to 1.5 times as long
per batch.

```@docs
QuantumEngine.DFT.AOBatch
QuantumEngine.DFT.evaluate_aos!
QuantumEngine.DFT.ao_values
QuantumEngine.DFT.ao_gradient
QuantumEngine.DFT.ao_hessian
```

## Densities on a batch

`density!` fills the density buffers of an `AOBatch` from a density matrix `P` over the AOs of the
batch: `ρ = Σ φ_μ (Pφ)_μ`, `∇ρ = 2 Σ ∇φ_μ (Pφ)_μ` and `σ = |∇ρ|²`; with two matrices `Pα` and `Pβ`
it fills the spin densities, the three `σ` components (αα, αβ, ββ) and the gradients of both spins.
`kinetic_energy_density!` fills `τ = ½ Σ_μν P_μν ∇φ_μ·∇φ_ν`, the convention of PureXC. A density
or `τ` value that rounding left negative, within `16 nφ eps` of the sum of the absolute terms of
its form, is set to zero; any other negative value throws a `NumericalError` naming the point of
the grid. The accessors `batch_rho`, `batch_sigma`, `batch_tau` and `batch_gradient` (on `Val(1)`
or `Val(2)`) return views of the filled buffers.

On water with 6-31G, the integral of the density over the molecular grid differs from the electron
count by 3.8e-7 at level 1 and 3.7e-7 at levels 3 and 4: all four levels use the L302 angular rule,
which limits the accuracy; with `AtomicGridSpec(150, 770)` the difference is 8.9e-9.

```@docs
QuantumEngine.DFT.density!
QuantumEngine.DFT.kinetic_energy_density!
QuantumEngine.DFT.batch_rho
QuantumEngine.DFT.batch_sigma
QuantumEngine.DFT.batch_tau
QuantumEngine.DFT.batch_gradient
```

## Exchange-correlation energy and potential

`xc_energy_potential!(V, ws, P)` returns `E_xc = Σ w e` on the grid of `ws` and overwrites `V` with
`V_μν = Σ w [vρ φ_μ φ_ν + 2 vσ ∇ρ·(∇φ_μ φ_ν + φ_μ ∇φ_ν)]`, for a restricted density matrix `P`
(LDA and GGA functionals; the meta-GGA term follows below). Per batch the weighted derivative block `B` is formed once and
`M = φ Bᵀ` is one matrix product; `V += M + Mᵀ`. The batches are split over the workers of the
`XCWorkspace` in a fixed interleaved order and the per-worker accumulators are reduced in worker
order, so the result does not depend on scheduling. On a water density, `E_xc` and `V` agree with a
dense reference to 1.8e-15 and 8.9e-16, and `V` is the derivative of `E_xc` with
respect to `P` (central differences, 1.4e-9 to 1.9e-9 for LDA, PBE, BLYP and B3LYP).

With separate spin density matrices, `xc_energy_potential!(Vα, Vβ, ws, Pα, Pβ)` returns the energy and
both potentials, `V^σ_μν = ∂E_xc/∂P^σ_μν`: the derivative block of spin α is
`w (v_ρα φ/2 + (2 v_σαα ∇ρ_α + v_σαβ ∇ρ_β)·∇φ)` and that of β has the spins exchanged. With
`Pα = Pβ = P/2` the energy is that of the closed-shell method and `Vα = Vβ` its potential (to
0.7 eps of the largest element for LDA, PBE and B3LYP). On the O2 triplet, each spin potential is the
derivative of `E_xc` along that spin to 3e-10 (central differences, h = 1e-4); for a hydrogen atom,
whose β density is exactly zero, both potentials agree with a scalar loop over the grid.

A meta-GGA (TPSS) also reads `τ = ½ Σ P_μν ∇φ_μ·∇φ_ν`, PureXC's convention: the reference program sums
`Σ P_μν ∇φ_μ·∇φ_ν` and hands half of it to its functional, the same quantity. Each spin's
potential gains `½ Σ w v_τ ∇φ_μ·∇φ_ν`: the τ weights `¼ w v_τ` scale the gradient components, and
three more products `∂_cφ (¼ w v_τ ∂_cφ)ᵀ` add into `M` before `V += M + Mᵀ`. τ and these products
run only for a meta-GGA. On water the TPSS potential is the derivative of `E_xc` to 2.2e-9 (the τ
term alone moves `tr(V δP)` by 0.29), and on the O2 triplet to 3.5e-11 (α) and 8.2e-12 (β).

```@docs
QuantumEngine.DFT.XCWorkspace
QuantumEngine.DFT.xc_energy_potential!
```

## The Kohn–Sham builder

[`KohnSham`](@ref QuantumEngine.SCF.KohnSham)`(spec, jk; grid)` is the method of a Kohn–Sham run: the functional `spec` of
`resolve_functional`, the J/K path `jk` of the Hartree–Fock builders, and the atomic grid (one
`AtomicGridSpec`, level 1 by default, or a dictionary from atomic number to `AtomicGridSpec` with an
entry for every element of the molecule). `fock_builder` returns a [`KSBuilder`](@ref QuantumEngine.SCF.KSBuilder), whose `fock!` is
`F = H + J + V_xc − (a_x/2) K` for a restricted reference and `F_σ = H + J + V_xc^σ − a_x K_σ` for an
unrestricted one, with `a_x = exx(spec)`; no K is formed when `a_x = 0`. The workers are
split between the pool of the exchange-correlation term and the pool of J and K, so that the two
keep `nworkers − 1` threads together. A `spec` with no functional (`resolve_functional(Val(:rhf))`)
is Hartree–Fock and runs the Hartree–Fock arithmetic exactly. The LDA, GGA and meta-GGA families have a
potential.

`density!` is `QuantumEngine.DFT.density!`, public but not exported, because `QuantumEngine.SCF`
exports a function of that name.

On water/6-31G at level 1 the run of `KohnSham(…, PackedJK())` at `energy_tol = 1e-10` differs from
the reference program's LDA capture (`E_QE − E_oracle`) by 2.0e-13 Ha. The gradient-corrected runs differ from the
reference program's captures by −1.53e-6 (PBE), +8.8e-7 (BLYP), +6.0e-7 (B3LYP) and −1.50e-6 Ha (PBE0) on water,
by −1.47e-5 (PBE) and −2.92e-5 Ha (B3LYP) on the O2 triplet and by +1.25e-9 Ha (PBE) on the hydrogen
atom. On water the residual is the reference program's screening of AOs by value, which drops the gradient of a p
function on its nodal plane (see `parity.md`). No test pins these residuals. The energies are checked against NWChem (`test/reference/dft/energies.toml`,
items "ks: water reference", "ks: o2 reference" and "ks: matched grid"). The levels of `grid_level_spec`
use the L302 angular rule, which is 2.0e-7 (water LDA) to 8.5e-7 Ha (O2 PBE) short of NWChem's
converged-grid limit, so the limit is compared on `AtomicGridSpec(150, 770)`: QuantumEngine minus
NWChem is at most 2.1e-8 Ha for water LDA, PBE, BLYP, B3LYP and PBE0 and the O2 triplet PBE and
B3LYP. L770 is not a limit converged to 1e-9 (∫ρ moves by 3e-8 from L590 to L770). On the matched
level-1 grid the difference is at most 9.9e-8 Ha (LDA) and 3.2e-8 Ha for the gradient-corrected
functionals.

TPSS (item "ks: water tpss reference") differs from NWChem by +4.9e-9 Ha at `AtomicGridSpec(150, 770)` and by +7.2e-8 Ha on the
matched level-1 grid, and from the reference program's level-1 capture by +4.1e-7 Ha, the same AO-screening defect as the GGAs (item
"ks: water tpss oracle capture"). The O2 triplet is checked likewise (item "ks: o2 tpss reference").

A `KSBuilder` also serves the restricted open-shell reference: `fock!` on `(P_α, P_β)` and `(C, C)` gives the
`F_α`, `F_β` that `rohf_fock!` combines (see "The restricted open-shell Kohn–Sham run" in the SCF
chapter). A functional with a PT2 term is refused for that reference.

## Exchange-correlation gradient

`xc_gradient!(G, ws, P)` adds to `G` the nuclear derivative of `E_xc` at the fixed restricted density
matrix `P`, on the grid the SCF integrated on: each grid point moves with the atom of its atomic grid,
the basis functions move with their atoms, and the Becke weights follow the nuclei. The basis term
needs the AO second derivatives and three products `P ∂_jφ` per batch; the weight term is the
contraction `becke_weight_gradient_contract!`. Every term is added to one atom and subtracted from
another, so the rows of `G` sum to zero up to rounding. On water, central differences of the energy
with the grid rebuilt at each geometry agree within the tests' bound (LDA, PBE, BLYP, B3LYP, grid levels 1 and 3);
without the Becke term the gradient is off by 0.4 Ha/bohr.

`xc_gradient!(G, ws, Pα, Pβ)` is the same for separate spin densities: each spin contributes the
closed-shell term with its own `X^σ = P^σ φ`, the coefficient `v_ρσ` of `∂_kφ` and the coefficient
`2 v_σσσ ∇ρσ + v_σαβ ∇ρσ'` of the gradient term, and the Becke term is shared. With `Pα = Pβ = P/2` it
equals the restricted gradient, and on the O2 triplet and the OH radical it agrees with central
differences of the polarized energy.

A meta-GGA adds the τ term: with `τ = ½ Σ P_μν ∇φ_μ·∇φ_ν` (PureXC's convention) and `X^j = P ∂_jφ`, each AO
of atom A adds `−w_p v_τ Σ_j ∂_k∂_jφ_μ X^j_μ` to A and its negative to the host of the point, for each spin
with that spin's `v_τ` and `X^j`. On water (TPSS, grid levels 1 and 3) and the O2 triplet it agrees with
central differences of the energy at a fixed density. The same AO second derivatives serve the GGA basis term.

**A functional that jumps.** The correlation energy per electron of Perdew and Zunger (1981) has two branches that meet at `r_s = 1`, a density of `3/(4π) = 0.239` per
bohr³. With the published constants, which are rounded, it jumps there by 3.2e-5 Ha for the unpolarized gas. P86 contains it, and so does every functional built on P86: of this
program's words, `dsd_pbep86`. The energy on a grid then jumps when the density of a point passes that value as the atoms move. The gradient is the derivative between the jumps
and does not contain them, so finite differences of the energy do not converge to it: on NH3+ (STO-3G, grid level 0, DSD-PBEP86) the two differ by 2.3e-5 Ha/bohr. With two constants
of the branch below `r_s = 1` changed so that the value and the slope are continuous the same code agrees with the differences to 4.7e-10, and its gradient differs from that of the published functional by 2.7e-7
("dh gradient: dsd"). The difference of 2.3e-5 Ha/bohr is a twentieth of the optimizers' default threshold for the largest gradient component. An optimization with much tighter
criteria can meet a step along which the energy rises although the gradient says that it falls.

```@docs
QuantumEngine.DFT.XCGradientWorkspace
QuantumEngine.DFT.xc_gradient!
```

## Exchange-correlation kernel

`xc_kernel_contract!(V, ws, P, D)` contracts the exchange-correlation kernel at the density matrix `P`
with each perturbed density matrix `D[:, :, k]`: `V[:, :, k]` is the derivative of the potential matrix of
`xc_energy_potential!` along `D[:, :, k]`, the term a coupled-perturbed Kohn–Sham iteration adds to the
response of the Fock matrix. The kernel is PureXC's order-2 output (`xc_evaluate!` with `Val(2)`); the
perturbed density, its gradient and, for a meta-GGA, its kinetic-energy density enter through
`σ¹ = 2∇ρ·∇ρ¹` and the second derivatives of `e` in `(ρ, σ, τ)`, and the gradient term gains
`2 v_σ ∇ρ¹`. The spin form `xc_kernel_contract!(Vα, Vβ, ws, Pα, Pβ, Dα, Dβ)` uses the spin-resolved
derivatives. A pass over the grid evaluates the AOs and the functional once per batch and contracts
`nmax` densities (or `nmax ÷ 2` spin pairs); more densities take more passes. A workspace made with `keep = 1` (closed shell)
or `keep = 2` (two spins) stores the kernel at every grid point (8 or 26 numbers for a GGA) and evaluates the functional again only when the
density matrix changes; `xc_potential_gradient!` reads the same kernel. The iterations of the linear response and of the stability analysis
and the gradient of a double hybrid keep it. With `triplet = true` a closed-shell density moves the two spins
in opposite directions; the second derivatives are then the differences along the α and the β density, and one potential is formed, that of β being its negative. On water (LDA, PBE, TPSS)
and the OH radical (PBE, TPSS, unrestricted) each `V_k` agrees with central differences of the potential
matrix along `D_k` within the bound of the three-step Richardson reference.

```@docs
QuantumEngine.DFT.XCSecondWorkspace
QuantumEngine.DFT.xc_second_bytes
QuantumEngine.DFT.xc_kernel_contract!
```

## Nuclear second derivatives at a fixed density

`xc_potential_derivative!(Vx, ws, P; coords)` is the derivative of the potential matrix with respect to
the nuclear coordinates at a fixed density matrix, the exchange-correlation part of the Fock-matrix
derivative of the coupled-perturbed equations, and `xc_hessian_fixed!(H, ws, P)` the second derivatives
of the exchange-correlation energy at a fixed density matrix. As in the gradient, the grid points move
with their host atoms and the Becke weights with the nuclei. Each has three kinds of terms: the AO
derivatives (the Hessian needs AO third derivatives, taken from the AOs evaluated on third-order
PureTaylor numbers), the kernel along the first-order density, and the Becke weights (the Hessian's
weight second derivatives come from the logarithmic derivatives of the Becke cell products: each pair
factor as a second-order PureTaylor number in the one variable `μ_AB`, and the closed-form derivatives of
`μ_AB` in the coordinates of its two nuclei). Per point the derivatives are taken along
the atoms other than the host with the point held, and the host's from the translational sum rule. On
water (LDA, PBE, TPSS; STO-3G, grid level 1) they agree with central differences of the potential matrix
and of `xc_gradient!` on displaced molecules with the grid rebuilt, within the bound of the three-step
Richardson reference; dropping either the weight second derivatives or the cross terms of the weights
puts the Hessian more than ten times that bound away. The spin forms `xc_potential_derivative!(Vxα, Vxβ, ws, Pα, Pβ; coords)`
and `xc_hessian_fixed!(H, ws, Pα, Pβ)` agree with the same differences on the OH radical (PBE, TPSS) and give the
restricted results for `Pα = Pβ = P/2`.

The first call in a fresh process adds no measurable compile time to `xc_hessian_fixed!` (water, 6-31G,
PBE, grid level 1: 0.47 s first call, 0.47 s once compiled). Per element type `T` and functional it covers: the
order-2 PureXC evaluation, the AO values on order-3 PureTaylor numbers in three variables (GGA and
meta-GGA), and the Becke pair factors on `Taylor{1, 2, 1, T, 3}`. These are the types a precompile
workload would have to cover.

`xc_potential_gradient!(G, ws, P, D)` adds `tr(D ∂V_xc/∂X)` for every nuclear coordinate, the term a method
whose energy is not stationary in the Kohn–Sham orbitals (a double hybrid) adds to its gradient, with `D` its
relaxed density. It takes one pass over the grid and forms no matrix: `V_xc` is the derivative of `E_xc`, so the
trace is the derivative of `xc_gradient!` along `D`, the terms of that function once with the products `Dφ` and
once with the coefficients changed by the kernel. On water and the OH radical (LDA, PBE, the semilocal part of
B2PLYP, TPSS) it equals the traces with the matrices of `xc_potential_derivative!` for a random symmetric `D` to
rounding, and central differences of `xc_gradient!` along a response density within the bound of the three-step
Richardson reference. One call that evaluates the functional takes 1.5 to 1.8 times that of `xc_gradient!` on water and 1.3 to 1.4 times on benzene (6-31G, grid level 1, one thread; PBE, B3LYP,
TPSS; `bench/results/xc_potential_gradient_2026-12-22.jsonl`).

In Float32 the second derivatives of a functional can pass the largest number in the far tail of the density: `v2sigma2` of B88 is about `0.003/|∇ρ|³` and does so below
`|∇ρ| ≈ 2e-14`, at points that hold 1e-13 of the electrons of water. All second derivatives of such a point are set to 0.

```@docs
QuantumEngine.DFT.xc_potential_derivative!
QuantumEngine.DFT.xc_potential_gradient!
QuantumEngine.DFT.xc_hessian_fixed!
```

## Second derivatives in a homogeneous field

The derivative of the polarizability with respect to the nuclei is a third derivative of the energy, twice in a homogeneous
field and once in the coordinates. For densities given to second order in the field, `P(F) = P + Σ F_i P^i + ½ Σ F_i F_j P^ij`,
`xc_second_potential!(V2, ws, P, P1)` is the part of the second-order potential matrix that comes from the first-order
densities, which enters the equations for `P^ij`, and `xc_gradient_field!(G, ws, P, P1, P2)` the second derivatives in the
field of what `xc_gradient!` gives for `P(F)`, the Becke weight term included. Per grid point `ρ`, `∇ρ` and `τ` are
polynomials of second order in the three field components, held as PureTaylor numbers with 10 coefficients; `σ`, the
derivatives of the energy density (by composition with PureXC's derivatives up to order 3) and the coefficients of the
potential follow by the arithmetic of these numbers, and all six pairs come from one pass over the grid. The matrix
terms are then those of `xc_energy_potential!` and `xc_gradient!`, the latter by the product rule in the coefficients
and the density matrix.

On benzene (6-31G, grid level 0, one thread of an Apple M6) `xc_gradient_field!` takes 4.4 to 4.6 times as long as one
`xc_gradient!` for a closed shell and 5.6 to 7.2 times for spin densities (LDA, PBE, TPSS), and `xc_second_potential!` 2.8 to 4.3 and 3.5 to
5.4 times as long as one `xc_energy_potential!`. The workspace holds 8.7 and 14.9 MB per worker.

```@docs
QuantumEngine.DFT.XCFieldWorkspace
QuantumEngine.DFT.xc_field_bytes
QuantumEngine.DFT.xc_second_potential!
QuantumEngine.DFT.xc_gradient_field!
```

