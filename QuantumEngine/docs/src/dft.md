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

A method of the oracle that QuantumEngine cannot evaluate yet throws `FunctionalUnavailable`,
printed as `dft: method <name> needs <missing parts> (<step>)`:

| method | what QuantumEngine lacks | step |
|---|---|---|
| `scan`, `m06l`, `m062x` | a registry entry (PureXC has the functionals) | not scheduled in step 05 |
| `b97x_d` | range-separated exact exchange | not scheduled in step 05; Track B steps B10–B12 |
| `wb97m_v` | range-separated exact exchange and the VV10 nonlocal term | not scheduled in step 05; Track B steps B10–B12 |
| `pbe_vdw`, `b88_vdw` | the vdW-DF nonlocal term (the exchange named, PW92 correlation and the nonlocal correlation of Dion et al. 2004) | not scheduled in step 05; Track B step B13 |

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

### Exchange-correlation time

Time of one `xc_energy_potential!` call (energy and potential) for water, the O2 triplet and benzene in 6-31G,
the converged Hartree–Fock density (unrestricted for O2) and each method of the reference set; for a double
hybrid the Kohn–Sham part is timed (`bench/grid_xc_time.jl`). One process per thread count, Chairmarks with 20
samples of one evaluation; each round takes the median of its samples, the tables the median over 7 rounds that
interleave the grids. Clock locked at 2000 MHz on the timing host. The raw per-round medians are in
`bench/results/grid_xc_t1_2026-12-19.jsonl` and `bench/results/grid_xc_t4_2026-12-19.jsonl`
(`bench/grid_xc_table.jl` builds the tables). Each cell is the time in ms and, in brackets, the speed-up (time of
level 1 divided by the time of the grid, above 1 is faster). Points per grid: water 67516 (level 1), 54016
(`nwchem_default`), 21876 (SG-2-like), 50086 (SG-3-like); O2 45180, 36556, 16978, 37616; benzene 260398, 203678,
65396, 144472.

Non-meta functionals, 1 thread:

| molecule | method | level 1 | `nwchem_default` | SG-2-like | SG-3-like |
|---|---|---|---|---|---|
| water | lda | 28.718 (1.00) | 23.027 (1.25) | 9.277 (3.10) | 19.293 (1.49) |
| water | pbe | 30.584 (1.00) | 24.635 (1.24) | 9.875 (3.10) | 20.599 (1.48) |
| water | blyp | 32.196 (1.00) | 26.377 (1.22) | 15.591 (2.06) | 34.689 (0.93) |
| water | b3lyp | 33.130 (1.00) | 27.184 (1.22) | 17.076 (1.94) | 38.412 (0.86) |
| water | pbe0 | 30.669 (1.00) | 24.528 (1.25) | 9.896 (3.10) | 20.608 (1.49) |
| water | b2plyp | 32.167 (1.00) | 26.354 (1.22) | 15.609 (2.06) | 34.710 (0.93) |
| water | dsd_pbep86 | 31.135 (1.00) | 25.429 (1.22) | 10.868 (2.86) | 22.485 (1.38) |
| o2 | lda | 38.544 (1.00) | 31.022 (1.24) | 13.565 (2.84) | 28.563 (1.35) |
| o2 | pbe | 51.511 (1.00) | 41.565 (1.24) | 18.472 (2.79) | 39.497 (1.30) |
| o2 | blyp | 48.618 (1.00) | 40.469 (1.20) | 23.234 (2.09) | 50.326 (0.97) |
| o2 | b3lyp | 54.877 (1.00) | 46.004 (1.19) | 27.036 (2.03) | 58.843 (0.93) |
| o2 | pbe0 | 51.647 (1.00) | 41.606 (1.24) | 18.492 (2.79) | 39.464 (1.31) |
| o2 | b2plyp | 48.470 (1.00) | 40.567 (1.19) | 23.192 (2.09) | 50.353 (0.96) |
| o2 | dsd_pbep86 | 45.467 (1.00) | 37.496 (1.21) | 16.649 (2.73) | 35.115 (1.29) |
| benzene | lda | 554.138 (1.00) | 437.935 (1.27) | 143.274 (3.87) | 273.132 (2.03) |
| benzene | pbe | 562.867 (1.00) | 447.199 (1.26) | 145.646 (3.86) | 277.644 (2.03) |
| benzene | blyp | 568.755 (1.00) | 452.546 (1.26) | 161.511 (3.52) | 318.058 (1.79) |
| benzene | b3lyp | 571.561 (1.00) | 455.084 (1.26) | 165.037 (3.46) | 329.939 (1.73) |
| benzene | pbe0 | 563.603 (1.00) | 445.983 (1.26) | 145.762 (3.87) | 277.620 (2.03) |
| benzene | b2plyp | 570.730 (1.00) | 454.263 (1.26) | 161.265 (3.54) | 318.211 (1.79) |
| benzene | dsd_pbep86 | 562.604 (1.00) | 447.663 (1.26) | 148.626 (3.79) | 283.521 (1.98) |

Non-meta functionals, 4 threads:

| molecule | method | level 1 | `nwchem_default` | SG-2-like | SG-3-like |
|---|---|---|---|---|---|
| water | lda | 7.383 (1.00) | 6.019 (1.23) | 2.451 (3.01) | 5.082 (1.45) |
| water | pbe | 7.879 (1.00) | 6.404 (1.23) | 2.638 (2.99) | 5.446 (1.45) |
| water | blyp | 8.509 (1.00) | 6.852 (1.24) | 4.141 (2.05) | 9.158 (0.93) |
| water | b3lyp | 8.827 (1.00) | 7.116 (1.24) | 4.509 (1.96) | 10.065 (0.88) |
| water | pbe0 | 7.849 (1.00) | 6.384 (1.23) | 2.626 (2.99) | 5.438 (1.44) |
| water | b2plyp | 8.509 (1.00) | 6.827 (1.25) | 4.109 (2.07) | 9.205 (0.92) |
| water | dsd_pbep86 | 8.153 (1.00) | 6.697 (1.22) | 3.026 (2.69) | 5.905 (1.38) |
| o2 | lda | 10.165 (1.00) | 8.022 (1.27) | 3.689 (2.76) | 7.437 (1.37) |
| o2 | pbe | 13.511 (1.00) | 10.689 (1.26) | 4.953 (2.73) | 10.168 (1.33) |
| o2 | blyp | 12.751 (1.00) | 10.676 (1.19) | 6.292 (2.03) | 13.016 (0.98) |
| o2 | b3lyp | 14.428 (1.00) | 12.133 (1.19) | 7.339 (1.97) | 15.140 (0.95) |
| o2 | pbe0 | 13.508 (1.00) | 10.698 (1.26) | 4.948 (2.73) | 10.178 (1.33) |
| o2 | b2plyp | 12.733 (1.00) | 10.624 (1.20) | 6.282 (2.03) | 12.966 (0.98) |
| o2 | dsd_pbep86 | 11.961 (1.00) | 9.584 (1.25) | 4.469 (2.68) | 9.079 (1.32) |
| benzene | lda | 174.698 (1.00) | 146.020 (1.20) | 54.844 (3.19) | 101.251 (1.73) |
| benzene | pbe | 178.961 (1.00) | 146.402 (1.22) | 54.174 (3.30) | 103.826 (1.72) |
| benzene | blyp | 180.825 (1.00) | 147.171 (1.23) | 57.585 (3.14) | 112.623 (1.61) |
| benzene | b3lyp | 177.512 (1.00) | 148.926 (1.19) | 60.366 (2.94) | 112.797 (1.57) |
| benzene | pbe0 | 177.368 (1.00) | 146.450 (1.21) | 53.936 (3.29) | 102.145 (1.74) |
| benzene | b2plyp | 174.829 (1.00) | 149.455 (1.17) | 58.302 (3.00) | 107.898 (1.62) |
| benzene | dsd_pbep86 | 176.763 (1.00) | 150.609 (1.17) | 54.815 (3.22) | 103.552 (1.71) |

TPSS (meta-GGA), 1 and 4 threads:

| molecule | threads | level 1 | `nwchem_default` | SG-2-like | SG-3-like |
|---|---|---|---|---|---|
| water | 1 | 49.258 (1.00) | 39.374 (1.25) | 16.072 (3.06) | 33.829 (1.46) |
| o2 | 1 | 96.973 (1.00) | 78.292 (1.24) | 34.971 (2.77) | 74.547 (1.30) |
| benzene | 1 | 1048.204 (1.00) | 827.895 (1.27) | 266.678 (3.93) | 507.377 (2.07) |
| water | 4 | 12.581 (1.00) | 10.153 (1.24) | 4.216 (2.98) | 8.830 (1.42) |
| o2 | 4 | 25.327 (1.00) | 20.012 (1.27) | 9.330 (2.71) | 19.085 (1.33) |
| benzene | 4 | 348.125 (1.00) | 280.787 (1.24) | 103.154 (3.37) | 190.995 (1.82) |

`nwchem_default` is faster than level 1 in every cell (1.17 to 1.27); SG-2-like is faster in every cell (1.94 to
3.93); SG-3-like is slower than level 1 for BLYP, B3LYP and B2PLYP on water (0.86 to 0.93) and O2 (0.93 to 0.98)
and faster in the other cells. The energy errors above decide availability: no pruned grid is a named option.

```@docs
QuantumEngine.DFT.PruningScheme
QuantumEngine.DFT.nwchem_default
QuantumEngine.DFT.pruned_order
QuantumEngine.DFT.ShellPartition
QuantumEngine.DFT.sg2_like
QuantumEngine.DFT.sg3_like
QuantumEngine.DFT.sg2_like_specs
QuantumEngine.DFT.sg3_like_specs
QuantumEngine.DFT.lebedev_orders
QuantumEngine.DFT.lebedev_rule
QuantumEngine.DFT.AVAILABLE
QuantumEngine.DFT.orbit_points
QuantumEngine.DFT.orbit_points!
QuantumEngine.DFT.mura_knowles_radial
QuantumEngine.DFT.mura_knowles_radial!
QuantumEngine.DFT.AtomicGridSpec
```

## Tuned angular rules

A Lebedev rule integrates the spherical harmonics up to its degree exactly; the XC integrand on a radial shell
is not a polynomial. This section tests whether an octahedral rule with fewer points than the Lebedev rule of
the same level, its orbit parameters and weights fitted to molecular XC energies, reaches the same energy error.

### Literature check

Searched on 2026-12-20 (web search) for angular rules fitted to molecular XC integrands rather than to
harmonic exactness. Queries:

1. "angular quadrature fitted to exchange-correlation integrand molecular grid instead of Lebedev spherical harmonic exactness"
2. "optimized spherical quadrature DFT grid trained on molecules fewer points than Lebedev"
3. "machine-learned DFT integration grid angular weights optimization exchange-correlation energy error"
4. "angular grid density functional theory integrand-adapted quadrature octahedral symmetry fewer points Lebedev Ahrens Beylkin"

Sources returned (judged from the search results, not read in full): Gill, Johnson & Pople, SG-1 (Chem.
Phys. Lett. 209, 506, 1993); Chien & Gill, SG-0 (ANU repository entry); Dasgupta & Herbert, SG-2/SG-3
(J. Comput. Chem. 38, 869, 2017); the Q-Chem manual (sections on DFT numerical quadrature); the ORCA manual
(numerical integration); the Lebedev-quadrature article of Wikipedia; Laikov's integration-grid preprint
(arXiv:2006.05881); a study of adaptive molecular grids on 408 molecules (Cardiff repository, `dftgrid.pdf`);
IntegratorXX (its documentation); work that fits the size of a reduced grid to the electron count and XC
energy of a converged grid with Gauss–Legendre angular parts (arXiv:2506.14665); and work on machine-learned
functionals (arXiv:2504.14961, arXiv:2311.00196).

Result: no angular rule fitted to molecular XC integrands was found. Every source uses Lebedev (or product)
angular rules defined by polynomial exactness; the reductions in the literature come from the radial rule,
pruning or adaptive refinement, and the learned work learns the functional, not the quadrature. The one
related remark (Wikipedia) is that rules invariant under other symmetry groups can need fewer points than
Lebedev at the same degree, which is still polynomial exactness.

### Fit

`bench/grid_fit/angular_fit.jl` (Julia only; the kernels in the module `AngularFit`, which carries the package's
StrictMode policy and passes StrictModeTest `test_signatures` (`:typestable`, `:noboxing`) at the start of every fit
run; the log is `bench/results/grid_fit_2026-12-20.log`) fits two rules:

| rule | replaces | orbits | points | free parameters |
|---|---|---|---|---|
| T218 | the 302-point rule of SG-2-like | those of the 194-point Lebedev rule and one more (a, a, b) | 218 | 8 positions, 10 weights (9 free) |
| T458 | the 590-point rule of SG-3-like | those of the 434-point Lebedev rule and one more (a, a, b) | 458 | 18 positions, 17 weights (16 free) |

The start is the Lebedev rule with the extra orbit at the middle of the widest gap between its kind-4 parameters.
The data are the XC energies of the radial shells that carry the full rule in the SG-like partition (water 50 and
66 shells, O2 36 and 48), on the converged Hartree–Fock/6-31G density, for LDA, PBE, BLYP and TPSS; the target of each
shell is its energy with the 770-point Lebedev rule. For fixed positions the shell energies are linear in the
orbit weights, so the weights are the least-squares solution with their sum fixed at 1, plus a ridge term
λ ‖v − v₀‖² toward the start weights; Levenberg–Marquardt with forward-difference Jacobians moves the positions.
Training: water and O2. Held out: benzene (and with it carbon, which no training molecule has).

λ is chosen by two-fold cross-validation inside the training set (fit on one molecule, score on the other) over
λ = 0 and 1e-14 … 1e-8. T218 takes λ = 1e-8, the largest value tried (validation cost 1.3e-13 Eh², against
7.2e-11 at λ = 0 and 9.1e-15 for the unfitted 194-point rule on the same shells, 14 times less); T458 takes
λ = 1e-10 (2.4e-12, against 9.3e-12 at λ = 0 and 1.5e-17 for the unfitted 434-point rule). At every λ the two-fold
validation cost is larger than that of the unfitted start rule on the same shells. The final fits on both
molecules stop when no step lowers ‖r‖² by more than 1e-10 relative (‖r‖² 3.9e-16 → 2.6e-16 for T218 in 15 iterations,
3.8e-19 → 7.1e-20 for T458 in 16); the smallest weights are −3.7e-6 (T218) and −1.8e-6 (T458). Results in
`bench/results/grid_fit_2026-12-20.jsonl`, the rules in `bench/grid_fit/tuned_rules.jl`.

**Shell errors at the Hartree–Fock density** (sum over the shells of the error against the 770-point rule, in
1e-9 Eh; T218 and T458 on the same shells as the rule they replace):

| molecule | functional | L194 | T218 | L302 | L434 | T458 | L590 |
|---|---|---|---|---|---|---|---|
| water (training) | PBE | 18.9 | 3.4 | −5.6 | −1.5 | 0.02 | −0.02 |
| O2 (training) | PBE | 33.7 | −6.0 | 0.5 | −0.3 | 0.29 | −0.09 |
| benzene (held out) | LDA | 182 | 201 | −7.2 | 3.3 | −3.0 | −0.29 |
| benzene (held out) | PBE | 215 | 238 | −5.2 | 4.2 | −3.2 | −0.29 |
| benzene (held out) | BLYP | 558 | 626 | −100 | 0.8 | −19.9 | −0.31 |
| benzene (held out) | TPSS | 215 | 237 | −5.2 | 4.2 | −3.2 | −0.29 |

On the training molecules each tuned rule is better than the Lebedev rule it starts from and close to the full
rule. On benzene the gain is gone: T218 is 10–12% worse than the 194-point rule and 28 to 46 times worse than the
302-point rule it replaces (BLYP 6 times); T458 is about as good as the 434-point rule for LDA, PBE and TPSS and 25
times worse for BLYP, and 10 to 65 times worse than the 590-point rule. The rules do not transfer.

### Point saving at fixed energy error

Kohn–Sham energies (`angular_fit.jl energies`, `bench/pruned_grid_table.jl --grids …`;
`bench/results/tuned_grids_2026-12-20.jsonl`, raw cells in `bench/results/grid_fit_raw_2026-12-20`) of the
SG-like grids, the same grids with the full rule replaced by the tuned rule, and, as control, replaced by the
Lebedev rule the tuned rule starts from; error against the QE limit grid / NWChem's limit, 1e-6 Eh (no NWChem run
exists at these settings). Points (water, O2, benzene): SG-2-like 21876, 16978, 65396; with T218 17952, 14058,
54308; with L194 16752, 13194, 50948; SG-3-like 50086, 37616, 144472; with T458 41828, 31288, 121984; with L434
40248, 30144, 117736.

| molecule | method | SG-2-like | with T218 | with L194 | SG-3-like | with T458 | with L434 |
|---|---|---|---|---|---|---|---|
| benzene | lda | −6014.77 / −6014.81 | −6014.59 / −6014.62 | −6014.60 / −6014.63 | −3325.93 / −3325.97 | −3325.93 / −3325.97 | −3325.93 / −3325.96 |
| benzene | pbe | −5249.88 / −5250.11 | −5249.67 / −5249.91 | −5249.69 / −5249.92 | −2561.48 / −2561.71 | −2561.48 / −2561.71 | −2561.47 / −2561.70 |
| benzene | blyp | −4541.10 / −4541.07 | −4540.39 / −4540.35 | −4540.41 / −4540.38 | −2345.97 / −2345.94 | −2345.99 / −2345.96 | −2345.97 / −2345.94 |
| benzene | b3lyp | −3883.43 / −3883.41 | −3882.88 / −3882.85 | −3882.91 / −3882.88 | −2035.64 / −2035.62 | −2035.66 / −2035.63 | −2035.64 / −2035.62 |
| benzene | pbe0 | −4322.63 / −4322.87 | −4322.47 / −4322.71 | −4322.48 / −4322.73 | −2124.14 / −2124.39 | −2124.14 / −2124.39 | −2124.14 / −2124.38 |
| benzene | b2plyp | −2265.45 / −2265.42 | −2265.08 / −2265.06 | −2265.11 / −2265.08 | −1179.44 / −1179.41 | −1179.45 / −1179.42 | −1179.44 / −1179.41 |
| benzene | dsd_pbep86 | −1805.48 / −1805.37 | −1805.35 / −1805.23 | −1805.36 / −1805.24 | −925.15 / −925.03 | −925.15 / −925.04 | −925.15 / −925.03 |

Meta-GGA (TPSS):

| molecule | SG-2-like | with T218 | with L194 | SG-3-like | with T458 | with L434 |
|---|---|---|---|---|---|---|
| water (training) | −136.76 / −136.75 | −136.74 / −136.74 | −136.72 / −136.71 | −22.87 / −22.87 | −22.87 / −22.87 | −22.87 / −22.87 |
| O2 (training) | −152.13 / −152.13 | −152.15 / −152.16 | −152.05 / −152.05 | −11.77 / −11.78 | −11.77 / −11.78 | −11.78 / −11.78 |
| benzene | −5903.79 / −5904.65 | −5903.59 / −5904.45 | −5903.60 / −5904.46 | −3154.72 / −3155.59 | −3154.73 / −3155.59 | −3154.72 / −3155.58 |

The water and O2 rows of the non-meta methods are in the JSON file. From the full-precision energies of the raw cells, on
every molecule and method the three grids of
each family agree to 0.13e-6 Eh on water and O2 and to 0.72e-6 Eh on benzene. So at the error of the SG-like grid
the tuned rule removes 17.0% (T218) and 15.6% (T458) of the benzene points, and the unfitted Lebedev rule of its
start removes 22.1% and 18.5% at the same error: the saving comes from the size of the valence rule, not from the
fit, because the SG-like errors (up to 6.0e-3 Eh) come from the pruning and the radial rule, not from the valence
rule (at most 0.63e-6 Eh for any rule in the shell table above).

**XC time on benzene** (`bench/grid_xc_time.jl … tuned`, the same procedure as "Exchange-correlation time":
`xcjob submit --timing`, clock locked at 2000 MHz, HF/6-31G density, Chairmarks, 7 rounds interleaving the grids,
median of the per-round medians; raw rounds in `bench/results/grid_xc_tuned_t{1,4}_2026-12-20.jsonl`). Milliseconds
per XC energy and potential, and the speed-up of the tuned grid (SG-like time / tuned time, above 1 is faster):

| method | threads | SG-2-like | with T218 | speed-up | SG-3-like | with T458 | speed-up |
|---|---|---|---|---|---|---|---|
| lda | 1 | 144.0 | 122.5 | 1.18 | 273.9 | 234.4 | 1.17 |
| pbe | 1 | 145.1 | 123.5 | 1.18 | 277.7 | 237.1 | 1.17 |
| blyp | 1 | 161.0 | 135.1 | 1.19 | 316.2 | 268.6 | 1.18 |
| b3lyp | 1 | 164.4 | 138.4 | 1.19 | 326.1 | 277.1 | 1.18 |
| pbe0 | 1 | 144.8 | 123.2 | 1.18 | 276.4 | 236.1 | 1.17 |
| b2plyp | 1 | 160.5 | 135.2 | 1.19 | 315.7 | 268.9 | 1.17 |
| dsd_pbep86 | 1 | 147.7 | 125.5 | 1.18 | 281.6 | 240.9 | 1.17 |
| lda | 4 | 58.6 | 47.6 | 1.23 | 108.4 | 94.3 | 1.15 |
| pbe | 4 | 58.2 | 50.1 | 1.16 | 107.4 | 90.1 | 1.19 |
| blyp | 4 | 60.6 | 51.5 | 1.18 | 121.3 | 102.9 | 1.18 |
| b3lyp | 4 | 64.1 | 51.8 | 1.24 | 121.8 | 103.1 | 1.18 |
| pbe0 | 4 | 58.0 | 48.6 | 1.19 | 106.0 | 97.2 | 1.09 |
| b2plyp | 4 | 62.0 | 50.6 | 1.23 | 117.4 | 102.9 | 1.14 |
| dsd_pbep86 | 4 | 59.2 | 49.1 | 1.20 | 107.8 | 92.9 | 1.16 |

Meta-GGA (TPSS): 1 thread 267.8 → 228.2 ms (1.17) and 508.0 → 433.4 ms (1.17); 4 threads 109.8 → 101.9 ms (1.08)
and 207.6 → 187.0 ms (1.11). The speed-ups are close to the point ratios (1.20 and 1.18). The grids with the unfitted 194-
and 434-point rules were not timed; they have 6.2% and 3.5% fewer benzene points than the tuned ones at the same
energy error.

### Decision

Negative. The fitted rules do not transfer to the held-out molecule: on benzene T218 is 10–12% worse than the
unfitted 194-point rule and T458 is no better than the 434-point rule (25 times worse for BLYP). At the error of the
SG-like grids the point saving comes from using a smaller valence rule, which the unfitted Lebedev rules
give in full (22.1% and 18.5% of the benzene points against 17.0% and 15.6%). Every grid with a tuned rule misses
the 1e-6 Eh criterion of the pruned grids (worst 6.0e-3 Eh, benzene LDA), as the SG-like grids do. No rule enters
`src`; the result does not support a paper.

## The oracle's DFT

This section records the oracle (`quantum_engine` at commit 8871d5f1) as read file by file, with
what QuantumEngine does for each item: it ports it, deviates from it, or does not need it. A deviation is listed in [Parity with the oracle](parity.md) from the commit that
builds it. All paths are relative to `src/`, and all coordinates and radii are in bohr (`runners/mod.rs:363`).

### 1. Grid levels

- `dft/grid.rs:45-54` `get_grid_params`: 0 → (50 radial, L110); 1 → (75, L302); 2 → (99, L302); 3 → (150, L302); 4 → (250, L302); any other value → (75, L302) with no message (`:52`).
- The input default is level 1 (`input/types.rs:271`). The parser maps coarse/standard (also medium)/fine/ultrafine/superfine to 0/1/2/3/4 and a number that fails to parse to 1 (`input/parser.rs:168-177`).
- `build_vxc` called without a grid builds 150 radial points with L302 (`dft/vxc.rs:98-99`). The SCF builds its grid from `get_grid_params` (`scf/scf_cycle.rs:361-363`, `scf/uhf.rs:68-69`).
- Verdict: **deviates**. QuantumEngine throws a `dft:` `ArgumentError` for a level outside 0-4.

### 2. Mura-Knowles radial grid and Bragg-Slater radii

- Per atom: `r_mk = 5.0 * bragg_slater_radius` (`dft/grid.rs:63`). The factor 5 is confirmed.
- Nodes are a midpoint rule in x: `x_i = (2i-1)/(2n)`, `dx = 1/n`, i = 1..n (`dft/grid.rs:70-71`).
- `r = -r_mk ln(1 - x^3)`, `dr/dx = 3 r_mk x^2/(1 - x^3)`, radial weight `r^2 (dr/dx) dx` (`dft/grid.rs:73-80`). A node with `x^3 >= 1 - 1e-14` is skipped (`:74`).
- Angular weights carry the factor 4π (`dft/lebedev.rs:12,78`), so they sum to 4π and the total weight is `radial * w_ang * w_becke` (`dft/grid.rs:91`).
- Radii table `dft/becke.rs:17-39`: Z = 1..18 only. H and He 0.661, Li 2.740, Be 2.079, B 1.512, C 1.417, N 1.323, O 1.228, F and Ne 1.134, Na 3.402, Mg 2.740, Al 2.268, Si 2.079, P 1.984, S 1.890, Cl and Ar 1.795. The source has no unit comment; the values are bohr numerically (H 0.661 = 0.35 Å x 1.8897).
- Beyond Z = 18, `_ => 2.079` (`dft/becke.rs:37`), silently, with no warning. A ghost atom (Z = 0) takes its radius from the symbol after stripping `Bq`/`@`, and an unknown symbol falls back to Z = 6 (`dft/becke.rs:41-55`).
- Verdict: **ported** for the formula, the factor 5 and the Z <= 18 values. **deviates** beyond Z = 18: QuantumEngine uses Slater 1964 values to Z = 36 and throws an error naming Z beyond that, where the oracle silently uses 2.079 (including the Z = 19-36 range).

### 3. Becke partition

- Cell function: three iterations of `s <- 0.5 s (3 - s^2)` (`dft/becke.rs:8-14`).
- `mu_AB = (r_A - r_B)/R_AB`; pairs with `R_AB < 1e-10` are skipped, as is the atom itself, identified by equal position (`dft/becke.rs:67-69,95-97,101`).
- Size adjustment: `chi = R_A/R_B` from the Bragg-Slater radii of the two atoms (`:104-106`); applied only when `|chi - 1| > 1e-5`; `u = (chi - 1)/(chi + 1)`, `a = u/(u^2 - 1)` clamped to [-0.5, 0.5], `nu = mu + a (1 - mu^2)` (`:109-116`).
- `P_A = prod_B 0.5 (1 - s(nu_AB))` (`:122`); `w_A = P_A / sum_C P_C`, and the weight is 0 when `sum < 1e-14` (`:134-145`).
- Dropped points in `dft/grid.rs`: Becke weight `< 1e-14` is dropped (kept when `>= 1e-14`, `:90`); `|total weight| <= 1e-20` is dropped (`:93`).
- Verdict: **ported**, with one difference: the size adjustment is applied to every pair, where the reference program skips it for `|chi - 1| <= 1e-5`. At `chi = 1` it is exactly 0, and at the skipped ratios `|a| <= 2.5e-6`.

### 4. AO cutoff and density skip

- AO cutoff: a basis function is active at a point when `|chi_mu(r)| > 1e-15` (`dft/vxc.rs:221` restricted, `:683` unrestricted), tested for every AO at every point. The gradient is computed only for active AOs (`:224`).
- Density skip: a point is dropped when `rho_total < 1e-12` (`:253`) or, unrestricted, `rho_a + rho_b < 1e-12` (`:726`). The test is one-sided, so a negative density is also dropped.
- Verdict, cutoff: **deviates** in form. QuantumEngine screens shells per batch: a shell enters a batch when its extent (the radius where its most diffuse primitive times its contraction falls below 1e-15 relative to the norm) reaches the batch's bounding sphere.
- Verdict, skip: **not needed**. PureXC returns exact zeros below its own density threshold.

### 5. clip_rho, sigma, tau

- `clip_rho(r)`: returns `r` if finite and `> 1e-14`, otherwise `1e-14` (`dft/libxc.rs:75-81`). It is applied only in the unrestricted path, to rho_a and rho_b (`dft/vxc.rs:781-782`). The restricted path passes `rho_total` unclipped (`:303`) and relies on the `1e-12` skip. Negative densities are therefore replaced by 1e-14, not set to zero.
- `max(0)`: applied to sigma_aa and sigma_bb (`:783,785`) and to tau_a and tau_b (`:787-788`). It is not applied to sigma_ab (`:784`, pushed unchanged), which may legitimately be negative. The restricted path applies no clamp: sigma is a squared norm (`:262,304`) and tau is passed as computed (`:306`).
- Tau convention: the raw tau is `sum_mu,nu P_mu,nu grad(phi_mu).grad(phi_nu)` (`dft/tau.rs:68`), that is `sum_i n_i |grad psi_i|^2` with no factor 1/2 (the restricted coefficient path gives `2 sum_i |grad psi_i|^2`, `dft/tau.rs:40`). The buffers receive `0.5 * tau` (`dft/vxc.rs:306,787,788`), which gives `tau = 1/2 sum_i n_i |grad psi_i|^2`. The comments in `dft/tau.rs:13,48-50` describe this loosely, but the arithmetic is as stated.
- Verdict, clip_rho: **deviates**. QuantumEngine does not clip; tiny negative round-off within a rounding bound is set to 0, and a larger negative value throws `NumericalError`.
- Verdict, sigma: **ported** in effect (QuantumEngine has no clamp on sigma_ab; sigma_aa and sigma_bb are squared norms).
- Verdict, tau: **deviates** in convention only. QuantumEngine passes tau in PureXC's convention, `tau = 1/2 sum |grad psi|^2`, with no extra halving step.

### 6. Potential assembly

- Restricted (`dft/vxc.rs:403-422,437-478`): `Z_mu = w (1/2 v_rho phi_mu + 2 v_sigma grad(rho).grad(phi_mu))` with `grad(rho) = 2 sum_mu,nu P phi_nu grad(phi_mu)` (`:248-250`); `A = Phi^T Z`; `V += A + A^T`. Meta-GGA adds `K = G^T W` with `W = (1/2) w v_tau grad(phi)` (`:405,430-432,471`), that is `(1/2) w v_tau grad(phi_mu).grad(phi_nu)`.
- Unrestricted (`:897-943,996-1000`): `Z_a = (1/2) w v_rho_a phi + w (2 v_sigma_aa grad(rho_a) + v_sigma_ab grad(rho_b)).grad(phi)` and `Z_b` by the exchange a <→ b; `V^s += A^s + (A^s)^T`; meta-GGA adds `(1/2) w v_tau_s grad(phi_mu).grad(phi_nu)` per spin.
- Energy accumulators: `E_xc += w rho eps` (`:400,894`); `int rho v_rho += w rho v_rho` (`:401`) and `w (rho_a v_rho_a + rho_b v_rho_b)` (`:895`).
- Verdict: **ported**. The oracle's form is the same as QuantumEngine's: restricted `B = w (1/2 v_rho phi + 2 v_sigma grad(rho).grad(phi))`, `V += phi B^T + B phi^T`; unrestricted from `v_rho_alpha`, `2 v_sigma_aa grad(rho_a) + v_sigma_ab grad(rho_b)`.

### 7. exchange_scale and correlation scale

- `exchange_scale` (`dft/vxc.rs:54-64`): split hybrids (`HybridGGASplit`, `HybridMetaGGASplit`) return `1 - exx` when `id_x < 400` and 1.0 when `id_x >= 400` (the comment at `:52-53` says ids from 400 already contain the factor, so M06-2X, id 450, is not scaled); double hybrids return `1 - exx` unconditionally; every other method returns 1.0 (full-XC hybrid ids such as B3LYP 402 and PBE0 406 are not scaled).
- Correlation scale: `1 - c_mp2` for `DoubleHybridGGA` and `DoubleHybridMetaGGA`, else 1.0 (`:353-357` restricted, `:835-839` unrestricted). Both scales multiply eps, v_rho, v_sigma and v_tau (`:391-394`, `:879-886`).
- Verdict: **not needed** in the assembly. QuantumEngine's functional objects carry their weights, and PureXC `b2plyp` has correlation weight 1 - c.

### 8. Method tables

- Table A, `runners/mod.rs:250-280`: lda (1, 7) (ids set at `dft/vxc.rs:1078`); pbe (101, 130); blyp (106, 131); scan (263, 267); tpss (202, 231); m06l (203, 233); m062x split (450, 236) exx 0.54; b3lyp 402 exx 0.20; pbe0 406 exx 0.25; rpa 406 exx 0.25; b88-vdw (106, 131); pbe-vdw (101, 130); b97x-d 471 exx 0.222036; wb97m-v 531 exx 0.15 (meta); b2plyp (106, 131) exx 0.53 c 0.27; mpw2plyp (106, 131) exx 0.55 c 0.25; dsd-pbep86 (101, 132) exx 0.68 c 0.46. User-supplied Libxc ids and hybrid ids pass through (`:259-264`). The wiring for MP2, CCSD, PWDFT, CASSCF, BWs2, DLPNO and EOM-CCSD is `None`.
- Table B, `scf/scf_cycle.rs:213-235` in `ScfOptions::from_input`: the same ids and fractions for every entry. It differs in two entries: `Rpa` is absent, so it falls to `_ => None` (Table A gives 406/0.25); `Pwdft` maps to `LDA` (Table A gives `None`). It also folds `PBE_VDW` and `B88_VDW` into the pbe and blyp arms.
- Which one a command-line run uses: `main.rs` → `run_calculation` (`runners/mod.rs:110`) builds `xc_method` from Table A (`:250-280`) and assigns it with `scf_opts.xc_method = xc_method.clone()` right after calling `ScfOptions::from_input` (`:327-328`). Table A therefore wins for the CLI. Table B's `xc_method` is used only by callers of `from_input` that do not override it: `scf/scf_cycle.rs:758` (`run_scf_standard`, called from `scf/bsse.rs`), `oniom/mod.rs:29,47,65` and `analysis/aim.rs:796`.
- Verdicts: QuantumEngine's registry follows published definitions. b3lyp is PureXC `b3lyp()` (VWN-RPA); the oracle names Libxc 402 and the source read here does not state the VWN variant, so equivalence is not verified from this source: **ported** by id. mpw2plyp uses mPW91 exchange where the oracle uses B88 (106): **deviates**, parity row. dsd-pbep86 uses parameter set B (exx 0.70, correlation weight 0.43, c_os 0.53, c_ss 0.25); the oracle uses exx 0.68, correlation weight 1 - 0.46 = 0.54 and a single PT2 coefficient 0.46 for both spin components (`runners/mod.rs:275`, `runners/single_point.rs:237`): **deviates**, parity row. tpss: **ported** (PureXC `tpss()`). scan, m06l, m062x: **not available**: PureXC has the functionals and the registry has no entry for them, so `resolve_functional` throws `FunctionalUnavailable`. b97x-d and wb97m-v: **not available**: QuantumEngine has no range-separated exact exchange (and, for wb97m-v, no VV10 call on the grid), so `resolve_functional` throws `FunctionalUnavailable` naming Track B steps B10–B12. pbe-vdw and b88-vdw are plain PBE and BLYP in the oracle (`runners/mod.rs:269-270`; no vdW kernel is applied): **deviates**: QuantumEngine builds them as vdW-DF (PBE or B88 exchange, PW92 correlation and the nonlocal correlation of Dion et al.), and until PureXC has the nonlocal correlation `resolve_functional` throws `FunctionalUnavailable`; parity row. lda, pbe, blyp, pbe0, b2plyp: **ported**.

### 9. Double hybrids

- Lines printed by the CLI path (`runners/single_point.rs:232-255`): `Starting Double-Hybrid PT2 Correlation...` (`:233`), then `Full MP2 Correlation`, `Scaled PT2 (c=..)`, `Total Double-Hybrid E` (`:248-250`). The MP2 routine also prints its own mode, frozen-core count and `Total MP2 Correlation` (`correlation/mp2.rs:49-55,69`).
- The SCF energy is printed separately: `SCF converged in N iterations  E = ...` (`scf/scf_cycle.rs:601`), and `Total Energy` in the final results block (`runners/context.rs:29`). That value is the SCF energy alone, without the PT2 term, because `result.energy` is not modified in the single-point path. The PT2 term appears only in the `Total Double-Hybrid E` line (`:250`).
- PT2: `c_mp2 * calculate_mp2_ri(...)` on the KS result (`:245-247`), with `c_mp2` hard-coded as 0.27 / 0.25 / 0.46 (`:234-239`, duplicating `XcMethod::c_mp2`). The auxiliary basis defaults to `def2-SVP-JKFIT` (`:240`). The scaling is one coefficient on the whole E_MP2.
- A second PT2 path exists only for `run_scf_standard` (BSSE): it uses `crate::scf::mp2` and adds the term to `scf_res.energy` (`scf/scf_cycle.rs:790-803`). The CLI single point does not use it.
- Frozen core (`correlation/mp2.rs:24-43,199-207`): Z <= 2 gives 0, Z <= 10 gives 1, Z <= 18 gives 5, Z <= 36 gives 9; the table has two more rows, Z <= 54 gives 18 and Z > 54 gives 0. When `n_frozen >= min(occupied)` (alpha and beta for UHF) a warning is printed and frozen core is disabled (`:37-40`).
- Verdict: **ported**, except: frozen >= occupied **deviates** (QuantumEngine throws); the oracle also freezes 18 orbitals for 36 < Z <= 54 and none above (`correlation/mp2.rs:204-206`). PT2 in QuantumEngine is spin-component scaled (c_os E_os + c_ss E_ss), which equals `c_MP2 E_MP2` when c_os = c_ss.

### 10. Grid AO values

- `basis/shell.rs` changed between 4a78a1d and 8871d5f1 (107 lines; plus `basis/primitive.rs`, 16 lines). `Shell::value`, `gradient`, `evaluate` and `value_second_derivative` now normalize each Cartesian component `[lx, ly, lz]` by its own `norm_for_ang`, via the new `Primitive::radial_for_ang` and `coef_phys_for_ang` (`basis/primitive.rs`). `evaluate` computes the exponent-dependent radial sum and multiplies by `1/sqrt((2lx-1)!!(2ly-1)!!(2lz-1)!!)`. Before, every component of a shell used the normalization of the shell's `[L,0,0]` primitive (for example d_xy was normalized like d_xx), so off-diagonal Cartesians were not normalized to match the analytic integrals. A new test checks that `value`, `evaluate` and the contracted AOs agree to 1e-14 and that the gradient matches finite differences.
- `dft/density_eval.rs` changed only in how the GPU path is gated (the `gpu` feature cfg was removed); it does not change AO values.
- Verdict: **not needed**. QuantumEngine evaluates AOs in its own Cartesian order and normalization, those of its integrals.

### 11. Unchanged files and the Lebedev tables

- `dft/grid.rs` and `dft/becke.rs`: `git diff 4a78a1d 8871d5f1 --stat` reports no change for either.
- `dft/lebedev.rs` (74 lines changed): the L110 and L302 tables are rewritten. In L302 the six orbits listed as `gen_b` `(a, sqrt(1-a^2), 0)` are now `gen_d` `(a, a, sqrt(1-2a^2))`, and the two orbits listed as `gen_d` are now `gen_b`; the `a` value `0.9618308522614784` is now `0.9618308522614784e-1`, and the other `a` values and the weights are unchanged. In L110, the 24-point orbits are split as three `gen_d` and one `gen_b`: `0.4950341775791724` is replaced by `0.3956894730559419`, and `0.4783690288121502` moves to the `gen_b` orbit. The L50 constants are now `FRAC_1_SQRT_2`, and a polynomial-exactness test (degrees 6, 8, 12, tolerance 1e-12) is added.
- Verdict: **not needed**. QuantumEngine takes its Lebedev rules from a source of its own and checks them against exact sphere integrals; whether the oracle's 8871d5f1 tables are exact is measured against the same integrals.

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

A meta-GGA (TPSS) also reads `τ = ½ Σ P_μν ∇φ_μ·∇φ_ν`, PureXC's convention: the oracle sums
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
the oracle's LDA capture (`E_QE − E_oracle`) by 2.0e-13 Ha. The gradient-corrected runs differ from the
oracle's captures by −1.53e-6 (PBE), +8.8e-7 (BLYP), +6.0e-7 (B3LYP) and −1.50e-6 Ha (PBE0) on water,
by −1.47e-5 (PBE) and −2.92e-5 Ha (B3LYP) on the O2 triplet and by +1.25e-9 Ha (PBE) on the hydrogen
atom. On water the residual is the oracle's screening of AOs by value, which drops the gradient of a p
function on its nodal plane (see `parity.md`). No test pins these residuals. The energies are checked against NWChem (`test/reference/dft/energies.toml`,
items "ks: water reference", "ks: o2 reference" and "ks: matched grid"). The levels of `grid_level_spec`
use the L302 angular rule, which is 2.0e-7 (water LDA) to 8.5e-7 Ha (O2 PBE) short of NWChem's
converged-grid limit, so the limit is compared on `AtomicGridSpec(150, 770)`: QuantumEngine minus
NWChem is at most 2.1e-8 Ha for water LDA, PBE, BLYP, B3LYP and PBE0 and the O2 triplet PBE and
B3LYP. L770 is not a limit converged to 1e-9 (∫ρ moves by 3e-8 from L590 to L770). On the matched
level-1 grid the difference is at most 9.9e-8 Ha (LDA) and 3.2e-8 Ha for the gradient-corrected
functionals.

TPSS (item "ks: water tpss reference") differs from NWChem by +4.9e-9 Ha at `AtomicGridSpec(150, 770)` and by +7.2e-8 Ha on the
matched level-1 grid, and from the oracle's level-1 capture by +4.1e-7 Ha, the same AO-screening defect as the GGAs (item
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

## Oracle speed gate

`bench/oracle_gate.jl measure` on the DFT rows (`DFT_ROWS`), on the Linux gate host (AMD Ryzen AI 7 350,
Julia 1.13.5), in two runs. The clock lock read `locked at 2000 MHz` before and after each run (achieved
under load: 1968 MHz before and after the first run, 1969 MHz before and 1971 MHz after the second, which
timed the `xc_mp2` part). Each cell is the median of per-call times: QuantumEngine
pooled over 3 rounds of 10 calls in one process per thread count, the oracle from its cached arm
(`bench/results/oracle_cache/`, harness built on 8871d5f1), the faster of its `release` and `native`
builds. Speed-up = t_oracle / t_QE. The raw samples are in
`bench/results/oracle_gate_dft_2026-12-20_<part>.json`, parts `xc_mp2`, `scf_dft_benzene` and `scf_dft_o2`,
and for the `grid` rows in the third run described below the table. The `grid` cells time `build_grid` against the oracle's
`DftGrid::new`; QuantumEngine's time includes forming the point batches and their shell lists, which the
oracle does not do in this call. The `vxc_rks` and `vxc_uks` cells time one `xc_energy_potential!` on the density of the
converged Kohn–Sham SCF. In all of these the SCF is untimed setup.

| Case | Kernel | Functional | Grid level | Threads | QuantumEngine | Oracle | Speed-up |
|---|---|---|---|---|---|---|---|
| water/6-31G | `grid` | | 1 | 1 | 7.65 ms | 13.28 ms | 1.74 |
| water/6-31G | `grid` | | 1 | 4 | 2.91 ms | 3.92 ms | 1.34 |
| water/6-31G | `grid` | | 3 | 1 | 17.81 ms | 26.71 ms | 1.50 |
| water/6-31G | `grid` | | 3 | 4 | 5.89 ms | 7.64 ms | 1.30 |
| benzene/6-31G | `grid` | | 1 | 1 | 62.64 ms | 729.37 ms | 11.64 |
| benzene/6-31G | `grid` | | 1 | 4 | 18.53 ms | 184.62 ms | 9.96 |
| benzene/6-31G | `grid` | | 3 | 1 | 127.07 ms | 1456.99 ms | 11.47 |
| benzene/6-31G | `grid` | | 3 | 4 | 39.65 ms | 369.27 ms | 9.31 |
| O2/6-31G | `grid` | | 1, 3 | 1, 4 | not timed | no stored oracle time | |
| water/6-31G | `vxc_rks` | lda | 1 | 1 | 28.64 ms | 213.04 ms | 7.44 |
| water/6-31G | `vxc_rks` | lda | 1 | 4 | 7.30 ms | 54.69 ms | 7.49 |
| water/6-31G | `vxc_rks` | pbe | 1 | 1 | 30.60 ms | 219.18 ms | 7.16 |
| water/6-31G | `vxc_rks` | pbe | 1 | 4 | 7.78 ms | 56.68 ms | 7.28 |
| water/6-31G | `vxc_rks` | tpss | 1 | 1 | 49.23 ms | 385.55 ms | 7.83 |
| water/6-31G | `vxc_rks` | tpss | 1 | 4 | 12.44 ms | 98.17 ms | 7.89 |
| benzene/6-31G | `vxc_rks` | pbe | 1 | 1 | 576.75 ms | 4863.41 ms | 8.43 |
| benzene/6-31G | `vxc_rks` | pbe | 1 | 4 | 185.97 ms | 1236.55 ms | 6.65 |
| O2/6-31G | `vxc_uks` | pbe | 1 | 1 | 51.65 ms | 240.92 ms | 4.66 |
| O2/6-31G | `vxc_uks` | pbe | 1 | 4 | 13.57 ms | 64.00 ms | 4.72 |
| benzene/6-31G | `scf_dft` | pbe | 1 | 1 | 9346.19 ms | 470555.76 ms | 50.35 |
| benzene/6-31G | `scf_dft` | pbe | 1 | 4 | 3569.65 ms | 128407.11 ms | 35.97 |
| O2/6-31G | `scf_dft` | pbe | 1 | 1 | 801.35 ms | 9633.45 ms | 12.02 |
| O2/6-31G | `scf_dft` | pbe | 1 | 4 | 279.38 ms | 2892.20 ms | 10.35 |
| water/6-31G | `scf_dft` | tpss | 1 | 1, 4 | not timed | no stored oracle time | |

The `grid` cells were re-timed at a0bb92cd in a third run (`bench/results/oracle_gate_dft_2026-12-21_grid_<case>.json`),
with the measuring processes kept off CPUs 0 and 8: the clock lock read `locked at 2000 MHz` before the run,
and the check after it found core 8 at 3221 MHz, so core 0 (CPUs 0 and 8) does not hold the cap on this
host. A run on CPU 0 alone took a water octree in 0.5 to 0.8 ms where the other cores take 1.2 ms. An
earlier run of the same cells, with the same exclusion, gave speed-ups within 3% of these. The oracle's
cached times were measured without that exclusion.
The O2 `grid` rows and the water TPSS `scf_dft` row have no oracle entry in the cache on either host. The
oracle is not run for them, so they have no cell.

The XC matrix cells' `check` (E_xc on the density of each arm's own converged SCF) is a known oracle
defect, listed in `ORACLE_DEFECT_CHECKS` and not compared ([Parity with the oracle](parity.md), "Known
oracle defects"); their verdicts come from the stored samples (`oracle_gate.jl rederive`). QuantumEngine
minus the oracle, at 1 thread: water LDA −2.93e-7 Ha, PBE −6.88e-6 Ha, TPSS +8.27e-4 Ha, benzene PBE
−1.44e-4 Ha, O2 PBE −3.06e-4 Ha. A replica of the oracle's restricted SCF cycle with its AO screening
reproduces the oracle's E_xc within 7.4e-11 Ha for the four restricted rows: the gaps are the screening
defect and the oracle's stopping point. The O2 value also carries the oracle's UHF stopping rule.

Reused cells, whose code is unchanged in effect since their measurement on the same host:
- water `scf_dft` with `pbe`, `pbe0`, `b3lyp` and `b2plyp` (`def2-svp-jkfit`), 1 and 4 threads, measured at
  28c2dad7 (`bench/results/oracle_gate_scf_measure_2026-12-19_scf_dft_<functional>.json`): speed-ups 8.37
  and 6.81 (`pbe`), 11.16 and 8.04 (`pbe0`), 12.56 and 7.02 (`b3lyp`), 8.84 and 7.07 (`b2plyp`). The later
  `src/` commits remove methods that have no caller, build `BRAGG_SLATER` and `KOHN_SHAM_WORDS` to the same
  values, change exports and docstrings, and change the loop exit of the stability analysis.
- the step-04 SCF rows, as listed in [the SCF gate](scf.md) ("Cells of the step gate: reused and
  re-timed"). Since that list, `src/` has changed only by the commits named above.

Apple M6 check (clocks not pinnable, run alone through the job queue, the Mac's cache entries;
`bench/results/oracle_gate_dft_mac_2026-12-20_<part>.json`):

| Case | Kernel | Functional | Grid level | Threads | QuantumEngine | Oracle | Speed-up |
|---|---|---|---|---|---|---|---|
| water/6-31G | `grid` | | 1 | 1 | 4.03 ms | 4.17 ms | 1.04 |
| water/6-31G | `grid` | | 1 | 4 | 1.82 ms | 1.08 ms | **0.59** |
| water/6-31G | `grid` | | 3 | 1 | 8.30 ms | 5.45 ms | **0.66** |
| water/6-31G | `grid` | | 3 | 4 | 3.72 ms | 2.07 ms | **0.55** |
| benzene/6-31G | `grid` | | 1 | 1 | 67.13 ms | 146.71 ms | 2.19 |
| benzene/6-31G | `grid` | | 1 | 4 | 27.74 ms | 47.73 ms | 1.72 |
| benzene/6-31G | `grid` | | 3 | 1 | 135.08 ms | 293.62 ms | 2.17 |
| benzene/6-31G | `grid` | | 3 | 4 | 44.85 ms | 96.75 ms | 2.16 |
| water/6-31G | `vxc_rks` | lda | 1 | 1 | 10.47 ms | 46.47 ms | 4.44 |
| water/6-31G | `vxc_rks` | lda | 1 | 4 | 3.48 ms | 15.07 ms | 4.33 |
| water/6-31G | `vxc_rks` | pbe | 1 | 1 | 12.14 ms | 46.46 ms | 3.83 |
| water/6-31G | `vxc_rks` | pbe | 1 | 4 | 4.05 ms | 15.38 ms | 3.80 |
| water/6-31G | `vxc_rks` | tpss | 1 | 1 | 19.54 ms | 85.98 ms | 4.40 |
| water/6-31G | `vxc_rks` | tpss | 1 | 4 | 6.48 ms | 27.61 ms | 4.26 |
| benzene/6-31G | `vxc_rks` | pbe | 1 | 1 | 228.62 ms | 1081.00 ms | 4.73 |
| benzene/6-31G | `vxc_rks` | pbe | 1 | 4 | 86.81 ms | 373.72 ms | 4.30 |
| O2/6-31G | `vxc_uks` | pbe | 1 | 1 | 16.64 ms | 53.68 ms | 3.23 |
| O2/6-31G | `vxc_uks` | pbe | 1 | 4 | 5.53 ms | 17.74 ms | 3.21 |
| benzene/6-31G | `scf_dft` | pbe | 1 | 1 | 5160.00 ms | 178774.61 ms | 34.65 |
| benzene/6-31G | `scf_dft` | pbe | 1 | 4 | 1746.67 ms | 53419.89 ms | 30.58 |
| O2/6-31G | `scf_dft` | pbe | 1 | 1 | 261.46 ms | 3604.63 ms | 13.79 |
| O2/6-31G | `scf_dft` | pbe | 1 | 4 | 112.64 ms | 1183.95 ms | 10.51 |

The XC matrix rows carry the same oracle defect on the Apple M6. The water and benzene differences match
the Linux ones to 1e-9 Ha, and the O2 difference is −3.06e-4 Ha there too: the oracle's O2 value differs
by 4.6e-7 Ha between the two hosts. The O2 grid rows and the water TPSS `scf_dft` row have no Apple M6 oracle
entry either. Every Apple M6 cell at or below 1 (bold) is a water `grid` cell, timed before a0bb92cd; the
Apple M6 `grid` rows were not re-timed.
