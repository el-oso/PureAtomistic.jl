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
the kernel is finite. At order 1 the sum visits each unordered pair once.

## vdW-DF1

The kernel `φ(d, d′)` of Dion et al. (Phys. Rev. Lett. 92, 246401 (2004)), with `d = R q₀` and
`d′ = R q₀′`, is read from a table of biquintic Hermite cells (`PureXC/src/nlc/data`) that is
converted at precompile time to monomial cells; the interpolant is C² across cells. The per-point
parameter `q₀` comes from the uniform-gas correlation `lda_c_pw` and the gradient correction
`Z_ab = -0.8491`. The pair sum visits every ordered pair of distinct kept points.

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
the density threshold. The second is the share of the hardware limit: the time the kernel's loop
would take if the slowest arithmetic unit ran at its measured throughput over the loop's counted
operations, divided by the measured time. For VV10 the limit is that arithmetic bound. For vdW-DF1
the limit is a model: the arithmetic of the four regions of the kernel, weighted by the fraction of
pairs in each, plus the measured throughput of `log`, `log1p` and `exp`.

### Apple silicon (Apple M6, macOS)

Source: `PureXC/bench/results/nlc_cells_mac.json` (Julia 1.13.5, commit a69a17ce, 5 rounds, median
over the rounds, `PureXC/bench/nlc_g4.jl`). Times are milliseconds per call.

| Term | Order | Type | Small grid | Large grid | Share of limit (small, large) |
|---|---|---|---|---|---|
| VV10 | 0 | `Float64` | 13.1 | 200 | 0.87, 0.88 |
| VV10 | 0 | `Float32` | 7.03 | 108 | 0.82, 0.82 |
| VV10 | 1 | `Float64` | 15.8 | 237 | 0.78, 0.80 |
| VV10 | 1 | `Float32` | 8.15 | 124 | 0.75, 0.76 |
| vdW-DF1 | 0 | `Float64` | 833 | 12 622 | 0.36, 0.37 |
| vdW-DF1 | 0 | `Float32` | 771 | 11 687 | 0.35, 0.35 |
| vdW-DF1 | 1 | `Float64` | 840 | 12 678 | 0.48, 0.49 |
| vdW-DF1 | 1 | `Float32` | 786 | 11 943 | 0.47, 0.48 |

The small grid has 5 099 points above the VV10 threshold and 5 200 above the vdW-DF1 threshold;
the large grid 19 984 and 20 330.

Against ERKALE (commit b389f5c4, its VV10 kernel with `b = 6.0`, `C = 0.01` and threshold `1e-13`,
timed next to the cell in every round), VV10 at order 1 in `Float64` takes 18.6 ms (small) and
283 ms (large) in ERKALE:

| Cell | Speed-up over ERKALE |
|---|---|
| VV10, order 1, `Float64`, small grid | 1.18 |
| VV10, order 1, `Float64`, large grid | 1.20 |

### x86 (AMD Ryzen AI 7 350, Linux)

Source: `PureXC/bench/results/nlc_cells_linux.json` (Julia 1.13.5, commit 1f506ea4, 5 rounds, median
over the rounds, one thread pinned to one core, clock capped at 2.0 GHz). Times are milliseconds per
call.

| Term | Order | Type | Small grid | Large grid | Share of limit (small, large) |
|---|---|---|---|---|---|
| VV10 | 0 | `Float64` | 19.5 | 308 | 0.76, 0.73 |
| VV10 | 0 | `Float32` | 9.64 | 143 | 0.68, 0.70 |
| VV10 | 1 | `Float64` | 24.7 | 381 | 0.70, 0.69 |
| VV10 | 1 | `Float32` | 13.5 | 192 | 0.64, 0.69 |
| vdW-DF1 | 0 | `Float64` | 3 283 | 49 417 | 0.32, 0.32 |
| vdW-DF1 | 0 | `Float32` | 3 178 | 47 791 | 0.33, 0.33 |
| vdW-DF1 | 1 | `Float64` | 3 293 | 49 523 | 0.40, 0.41 |
| vdW-DF1 | 1 | `Float32` | 3 206 | 48 162 | 0.40, 0.41 |

On this machine `log`, `log1p` and `exp` each take about 10.6 ns, which is the largest part of the
vdW-DF1 limit.

ERKALE (same commit and parameters as above) takes 46.3 ms (small) and 738 ms (large):

| Cell | Speed-up over ERKALE |
|---|---|
| VV10, order 1, `Float64`, small grid | 1.88 |
| VV10, order 1, `Float64`, large grid | 1.94 |
