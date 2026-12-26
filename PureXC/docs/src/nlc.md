# Nonlocal correlation

A nonlocal correlation energy depends on the density at every pair of grid points, so it cannot
be evaluated one point at a time like the functionals in [Evaluation](evaluation.md). PureXC
evaluates it on a grid that the caller supplies. Two kernels are available:

| Term | Constructor | Parameters | Carried by |
|---|---|---|---|
| VV10 | `vv10(T = Float64; b, C, density_threshold)` | `b = 5.9`, `C = 0.0093`, threshold `1e-15` (Libxc 255, `gga_xc_vv10`) | `nonlocal_term(wb97m_v())`: `b = 6.0`, `C = 0.01`, threshold `1e-13` |
| vdW-DF1 | `vdw_df1(T = Float64; density_threshold)` | threshold `1e-15` | `nonlocal_term(pbe_vdw())` and `nonlocal_term(b88_vdw())` |

`vv10(b = 6.3, C = 0.0089)` is the term of Libxc's `hyb_gga_xc_lc_vv10` (469). The parameters and
thresholds of the identifiers 255, 469 and 531 (`wb97m_v`) equal those of Libxc 7.0.0
(`PureXC/test/libxc/vv10_parameters.jl`, run locally because it needs the Libxc binary). Libxc does
not evaluate the nonlocal term, so there is no output to compare with.

[`xc_evaluate!`](@ref) evaluates the semilocal part of a functional only and ignores the term; the
semilocal outputs of `pbe_vdw()` do not depend on it, bit for bit.

## The grid calls

```julia
using PureXC

term = nonlocal_term(wb97m_v())            # VV10, b = 6, C = 0.01
N = length(w)                              # r is 3 × N (bohr), w the weights, rho and sigma length N
ws = nlc_workspace(term, N)
out = (; e = zeros(N), vrho = zeros(N), vsigma = zeros(N))
E = nlc_evaluate!(out, ws, term, Val(1), r, w, rho, sigma)
```

- `nlc_workspace(term, npoints)` allocates the scratch once; the other calls do not allocate.
- `nlc_prepare!(ws, term, k, r, w, rho, sigma)` checks the grid and stores each point's parameters.
- `nlc_accumulate!(out, ws, term, k, points)` fills the outputs of the outer points in a unit range.
  Each outer point sums over every kept point, so calls over disjoint ranges may run concurrently:
  a caller spreads the O(N²) sum over its own threads, and PureXC stays single-threaded.
- `nlc_evaluate!(out, ws, term, k, r, w, rho, sigma)` is `nlc_prepare!` followed by
  `nlc_accumulate!` over every point, and returns the energy `E = Σ wᵢ eᵢ`.

`k` is `Val(0)` (energy density `e`) or `Val(1)` (also `vrho` and `vsigma`); any other order throws.
The inputs and outputs use the layout of `xc_evaluate!`, so a caller adds `vrho` and `vsigma` to
the semilocal arrays and contracts them as for a semilocal GGA. Both kernels depend on the total
density `n` and the contracted gradient `γ`: for spin-polarized input `n = ρα + ρβ` and
`γ = σαα + 2σαβ + σββ`, the two rows of `vrho` are equal and the rows of `vsigma` are `(F, 2F, F)`.

The potential is the exact derivative of the discrete energy over the grid, divided by the weight:
`vrho[i]` and `vsigma[i]` are `∂E/∂nᵢ` and `∂E/∂γᵢ` over `wᵢ`. A point whose total density is below
the term's threshold takes part in no sum, as an outer or an inner point, and its outputs are zero.
The calls throw an `ArgumentError` (prefix `xc:`) for a negative density or σ, a NaN or infinite
input, or a grid larger than the workspace, and a `DimensionMismatch` for mismatched axes.

## VV10

The energy is `E = ∫ n [β + ½ ∫ n′ Φ(r, r′) dr′] dr` with the kernel and parameters of Vydrov and
Van Voorhis (J. Chem. Phys. 133, 244103 (2010)); the grid sum includes the diagonal `i = j`, where
the kernel is finite. A whole-grid call visits each unordered pair once, in
blocks of 512 inner points that stay in the L1 cache; `nlc_accumulate!` visits every ordered pair of its range, so that ranges are independent.

## vdW-DF1

The kernel `φ(d, d′)` of Dion et al. (Phys. Rev. Lett. 92, 246401 (2004)), with `d = R q₀` and
`d′ = R q₀′`, is read from a table of biquintic Hermite cells (`PureXC/src/nlc/data`) that is
converted at precompile time to monomial cells; the interpolant is C² across cells. The per-point
parameter `q₀` comes from the uniform-gas correlation `lda_c_pw` and the gradient correction
`Z_ab = -0.8491`. The pairs are evaluated in blocks of 256: a block is listed by the four regions of the kernel, and each region has its own vector loop.
A whole-grid call visits each unordered pair once, `nlc_accumulate!` every ordered pair of its range. The work arrays of a block, 32 KB in `Float64`,
lie on the stack of the call, so nothing is allocated.

`Float32` has its own copy of the table cells. With the copy and the block loops the compiled package has 70.5 MB instead of 57.8 MB, and it loads in 0.16 s as before.
Reading the `Float64` cells and converting them instead takes 10 to 28 % longer per call.

The diagonal term `i = j` is omitted: the kernel diverges logarithmically at `R = 0`, so the sum leaves
it out. The grid error of the omission is negative and falls about as
`h³`, with `h` the cube root of the median cell volume. On the molecular-like grids of the
study, with 5 200 to 160 200 points, the energy of the omitted-diagonal sum differs from the
limit by -15.7e-3 Hartree at 5 200 points and -0.54e-3 Hartree at 160 200 points. The study and
its data are `PureXC/test/scans/vdw_diagonal_choices.jl` and
`PureXC/test/scans/data/vdw_diagonal_choices.txt`. A correction of the coarse-grid error belongs to
the caller.

## Accuracy

Source: the test items named below, run on every change to the code.

| What | Bound | Test |
|---|---|---|
| vdW-DF1 kernel table against 300 reference rows computed with 192-bit quadrature (two Gauss-Legendre and a tanh-sinh rule, which agree to 1e-30) | worst scaled error 1.6e-12, test bound 1e-11 | `PureXC/test/vdw_kernel_rows_tests.jl` |
| vdW-DF1 energy against the same pair sum in 128-bit numbers, three clusters | `16 N eps` relative | `PureXC/test/vdw_df_energy_tests.jl` |
| vdW-DF1 `vrho` and `vsigma` against the derivatives of the 128-bit discrete energy | first-order rounding bound of each entry | `PureXC/test/vdw_df_energy_tests.jl` |
| VV10 energy and potential against 256-bit values on the spec grids and a committed 300-point cluster | relative error 1e-6 and the counted rounding bound per entry | `PureXC/test/vv10_energy_tests.jl`, `vv10_potential_tests.jl` |
| `Float32` | see below | `PureXC/test/vv10_polarized_tests.jl`, `vdw_df_energy_tests.jl` |

In `Float32`, each output entry is compared with the exact value of the same function on the
`Float32` inputs and must lie within its first-order rounding bound
(`PureXC/test/scans/rounding_bound.jl`, which propagates the rounding of every operation of the pair
function through the row sums with automatic differentiation). The largest error of each array
must also be at most 16 `eps(Float32)` times the largest exact value of the array, and its error in
units of `eps(Float32)` at most 4 times that of the `Float64` run on the same inputs (or 4, if
larger): the precision ladder. Where the `Float32` range ends, in the density `n` and the ratio
`γ/n²`, the input check or the capped forms apply; `PureXC/test/scans/nlc_domain.jl` maps the band.

## Speed

A speed-up is the reference time divided by PureXC's time on the same computer and grid; above 1
means PureXC is faster. Every cell is one thread.

Two figures are reported for each cell. The first is a time per call on two molecular-like grids
of `PureXC/bench/nlc_grid.jl`: "small" with about 5 000 and "large" with about 20 000 points above
the density threshold. The second is the share of the hardware limit: the least time that the
processor needs for the pairs, divided by the measured time.

For VV10 that least time is the arithmetic of the pair loop: its operations are counted in the
generated code, and each arithmetic unit runs at the throughput measured in the same process. The
slowest unit gives the limit. Loads and stores are left out.

For vdW-DF1 the least time is a sum of three parts, because arithmetic is only one of the costs:

1. **Arithmetic**: the operations of one pair in each of the four regions of the kernel, counted and
   timed as for VV10, weighted by the share of the pairs in the region. The logarithms are counted as
   the arithmetic they consist of.
2. **Listing by region**: the loops compute in vectors only when all their pairs lie in one region,
   so the pairs of a block are first sorted into lists. This is integer work and is measured.
3. **Memory**: the table cells of the pairs do not all fit into the L1 cache. The time to load
   them is measured as the difference between the cells that the pairs need and a few cells that stay in the cache.

The parts in nanoseconds per unordered pair, on the large grid:

| Processor | Order | Type | Arithmetic | Listing | Memory | Limit | Measured |
|---|---|---|---|---|---|---|---|
| Apple M6 | 0 | `Float64` | 2.7 | 0.8 | 0.5 | 4 | 6.1 |
| Apple M6 | 0 | `Float32` | 1.2 | 0.8 | 0.2 | 2.3 | 3.9 |
| Apple M6 | 1 | `Float64` | 4.1 | 0.8 | 0.2 | 5.1 | 8.6 |
| Apple M6 | 1 | `Float32` | 1.9 | 0.8 | 0.1 | 2.9 | 6.4 |
| AMD Ryzen 5 7640U | 0 | `Float64` | 2.7 | 3.5 | 1.1 | 7.3 | 13.2 |
| AMD Ryzen 5 7640U | 0 | `Float32` | 1.2 | 3.5 | 0.8 | 5.5 | 10.7 |
| AMD Ryzen 5 7640U | 1 | `Float64` | 4.2 | 3.5 | 1.5 | 9.2 | 18.9 |
| AMD Ryzen 5 7640U | 1 | `Float32` | 2 | 3.5 | 1 | 6.4 | 15.2 |

On the x86 processor the listing is the largest part except at order 1 in `Float64`. The shares of vdW-DF1 stay
below those of VV10. What fills the remaining time has not been measured; the limit leaves out the
sorting of the two arguments, the calculation of the cell index and the transfer of results between the loops.

The times before, for comparison, are those of commit eccbdf2b5, which evaluated vdW-DF1 one pair at a time and visited
every ordered pair, for VV10 at order 0 as well. "After" is the median of the calls in one process per cell
(Julia 1.13.5); both columns are milliseconds per call.
The time also depends on where the arrays lie in memory: for VV10 at order 1 in `Float32` on the large grid, workspaces at 16 places on the x86 processor gave
104 to 139 ms, and 119 to 141 ms with the code before.

### Apple silicon (Apple M6, macOS)

Source: `PureXC/bench/results/nlc_blocks_mac.json`; for the times before of vdW-DF1 `nlc_cells_mac.json` in the same directory.

| Term | Order | Type | Small: before, after (speed-up) | Large: before, after (speed-up) | Share of limit (small, large) |
|---|---|---|---|---|---|
| VV10 | 0 | `Float64` | 13.5, 6.2 (2.18) | 206, 94.5 (2.19) | 0.81, 0.81 |
| VV10 | 0 | `Float32` | 7.04, 3.42 (2.06) | 110, 52 (2.11) | 0.72, 0.75 |
| VV10 | 1 | `Float64` | 16.4, 12.2 (1.35) | 246, 185 (1.33) | 0.79, 0.83 |
| VV10 | 1 | `Float32` | 8.19, 6.46 (1.27) | 126, 98.5 (1.28) | 0.73, 0.76 |
| vdW-DF1 | 0 | `Float64` | 833, 84.9 (9.82) | 12622, 1268 (9.95) | 0.66, 0.65 |
| vdW-DF1 | 0 | `Float32` | 771, 54.1 (14.2) | 11687, 810 (14.4) | 0.6, 0.59 |
| vdW-DF1 | 1 | `Float64` | 840, 116 (7.26) | 12678, 1771 (7.16) | 0.62, 0.59 |
| vdW-DF1 | 1 | `Float32` | 786, 86.2 (9.12) | 11943, 1316 (9.07) | 0.46, 0.46 |

The small grid has 5 099 points above the VV10 threshold and 5 200 above the vdW-DF1 threshold;
the large grid 19 984 and 20 330.

ERKALE (commit b389f5c4, its VV10 kernel with `b = 6.0`, `C = 0.01` and threshold `1e-13`) takes 18.6 ms (small) and
283 ms (large) for VV10 at order 1 in `Float64`:

| Cell | Speed-up over ERKALE |
|---|---|
| VV10, order 1, `Float64`, small grid | 1.53 |
| VV10, order 1, `Float64`, large grid | 1.53 |

### x86 (AMD Ryzen 5 7640U, Linux)

Source: `PureXC/bench/results/nlc_blocks_linux.json` (one thread pinned to one core at 3.47 GHz). The times before of vdW-DF1 are from a separate
run on the same computer and grid.

| Term | Order | Type | Small: before, after (speed-up) | Large: before, after (speed-up) | Share of limit (small, large) |
|---|---|---|---|---|---|
| VV10 | 0 | `Float64` | 11.6, 6.32 (1.84) | 209, 94.2 (2.22) | 0.67, 0.69 |
| VV10 | 0 | `Float32` | 6.01, 3.41 (1.76) | 88.6, 47.9 (1.85) | 0.62, 0.68 |
| VV10 | 1 | `Float64` | 17.4, 14 (1.24) | 265, 208 (1.27) | 0.67, 0.69 |
| VV10 | 1 | `Float32` | 9.13, 7.24 (1.26) | 121, 104 (1.16) | 0.65, 0.69 |
| vdW-DF1 | 0 | `Float64` | 2107, 182 (11.6) | 31695, 2720 (11.7) | 0.56, 0.55 |
| vdW-DF1 | 0 | `Float32` | 2054, 145 (14.1) | 31046, 2202 (14.1) | 0.54, 0.52 |
| vdW-DF1 | 1 | `Float64` | 2109, 259 (8.15) | 32191, 3897 (8.26) | 0.49, 0.49 |
| vdW-DF1 | 1 | `Float32` | 2072, 203 (10.2) | 31174, 3133 (9.95) | 0.44, 0.42 |

ERKALE was timed on another x86 processor (AMD Ryzen AI 7 350, clock capped at 2.0 GHz) against VV10 of commit 1f506ea4
(`nlc_cells_linux.json`): the speed-up of PureXC at order 1 in `Float64` was 1.88 on the small and 1.94 on the large grid.
