# Integrals

`QuantumEngine.Integrals` computes the molecular integrals over Cartesian Gaussian shells. Its
error messages start with `integrals:`.

## The Boys function

[`boys!`](@ref QuantumEngine.Integrals.boys!)`(F, nmax, t)` writes

```math
F_m(t) = \int_0^1 u^{2m} e^{-t u^2}\, du, \qquad m = 0, \dots, n_\text{max},
```

into `F[begin + m]`, and [`boys`](@ref QuantumEngine.Integrals.boys)`(m, t)` returns one value.
The orders run up to [`BOYS_M_MAX`](@ref QuantumEngine.Integrals.BOYS_M_MAX)` = 22`. The method
switches at [`BOYS_T_LARGE`](@ref QuantumEngine.Integrals.BOYS_T_LARGE)` = 36`:

- **t < 36.** `F_nmax` is the 8-term Taylor sum `Σ_{k=0}^{7} (−δ)^k/k! · F_{nmax+k}(t₀)` about the
  nearest node `t₀ = i/16`, and the lower orders follow by the downward recurrence
  `F_m = (2t F_{m+1} + e^{−t})/(2m + 1)`. The node spacing is a power of two, so `t₀` and
  `δ = t − t₀` are exact in binary, and `|δ| ≤ 1/32` keeps the first omitted Taylor term below
  `eps/4` at every node and order. The node `t₀ = 0` holds `F_m(0) = 1/(2m + 1)`, so small `t`
  needs no branch of its own.
- **t ≥ 36.** `F_0 = ½√(π/t)`, whose relative error is `erfc(√t) ≤ erfc(6) ≈ 2e-17`, and the
  higher orders follow by the upward recurrence `F_m = ((2m − 1) F_{m−1} − e^{−t})/(2t)`, which is
  neutrally stable for `t > m`.

`boys(m, t)` equals `boys!(F, m, t)[begin + m]`. With a larger `nmax`, `boys!` reaches order `m`
by recurrence instead, so its value of `F_m` may differ in the last bits.

### The table

`src/integrals/boys_table.jl` holds `F_m(i/16)` for `i = 0:576` and `m = 0:29` (`BOYS_M_MAX + 7`,
the highest order the Taylor sum at `BOYS_M_MAX` reads), each the series
`Σ_k (−t)^k / (k! (2m + 2k + 1))` summed in 1024-bit `BigFloat` and rounded to the nearest
Float64, written as hexadecimal literals so the stored values are exact. The file is generated:

```
julia --project=QuantumEngine/gen QuantumEngine/gen/boys_table.jl
```

The generator's project holds Printf only, so nothing of it enters the package closure. A test
item (tagged `:slow`) reruns the generator and compares its output with the committed file byte
for byte, and another checks every entry against a `BigFloat` reference.

### Accuracy

Against the `BigFloat` series, each value is within `2 + s` ulp, where `s` is the number of
recurrence steps from the starting order (`nmax − m` below 36, `m` at and above): 2 ulp for the
table value and the Taylor sum, and at most 1 ulp per step. On the test grid the worst errors are
8.0 ulp below 36 (`s = 15`) and 6.7 ulp at `t = 36` (`s = 13`).

### Number types

`boys!` and `boys` take Float64 and Float32. A Float32 `t` is evaluated in Float64 and each value
is rounded to Float32 once. Any other number type throws an `ArgumentError`: the table has Float64
accuracy, and a `BigFloat` caller would otherwise get Float64 accuracy without notice.

## erf and erfc

The submodule `Integrals.Special` holds [`erf`](@ref QuantumEngine.Integrals.Special.erf) and
[`erfc`](@ref QuantumEngine.Integrals.Special.erfc) for Float64 and Float32. They are `public`
but not exported from `Integrals` or `QuantumEngine`, since the names clash with SpecialFunctions
in user code; call them as `Integrals.Special.erf`.

They use Cody's rational Chebyshev approximations (W. J. Cody, Math. Comp. 23, 631 (1969)), with
the coefficients of the netlib SPECFUN routine CALERF, over `|x| < 0.5`, `0.5 ≤ |x| < 4` and
`|x| ≥ 4`. Evaluated in Float64 as CALERF does, they measure up to 2.8 ulp for erf and 5.1 ulp
for erfc (on the test grid and 36,000 random points). To stay within 1 ulp, every step is
evaluated in double-double arithmetic:

- the coefficients of the first two intervals are stored as double-double pairs (the decimal
  coefficient rounded to Float64, plus the remainder); with the leading parts alone, erf measures
  up to 1.4 ulp;
- `exp(−x²)` takes the exact double-double `x² = hi + lo` (an `fma` gives `lo`), reduced by
  `k ln 2` with a two-part `ln 2` and summed as `1 + r + r²/2` in double-double plus a Float64
  Taylor tail; its measured relative error is at most 5e-18;
- `erf = 1 − erfc` and `erfc(−x) = 2 − erfc(x)` are formed from the double-double `erfc`.

Against a 4,096-bit `BigFloat` Maclaurin series on 2,001 points over [−6, 6] (and 500 more over
[6, 26.5] for erfc), the worst errors are 0.501 ulp for erf and 0.518 ulp for erfc in Float64, and
0.5 ulp in Float32, which is evaluated in Float64 and rounded once. `erf(x)` is `±1` for
`|x| ≥ 6`; `erfc(x)` is 0 for `x ≥ 27.3`, where it is below half the smallest subnormal, and 2 for
`x ≤ −27.3`.

## Density fitting

[`RIContext`](@ref QuantumEngine.Integrals.RIContext) fits the products of orbital functions with
an auxiliary basis set. The metric `V = (A|B)` comes from
[`two_center`](@ref QuantumEngine.Integrals.two_center) and the integrals `(μν|A)` from
[`three_center!`](@ref QuantumEngine.Integrals.three_center!), both by McMurchie–Davidson with
the auxiliary function as a lone shell times the unit s function.

Three eigenvalue cutoffs of the metric apply. The two absolute ones are the reference program's values; the
relative one is QuantumEngine's:

| constant | value | used for |
|---|---|---|
| `RI_J_METRIC_CUTOFF` | `1e-10` | the pseudo-inverse metric `V⁺` of [`ri_coulomb!`](@ref QuantumEngine.Integrals.ri_coulomb!): `1/λ` on the eigenvalues above it |
| `RI_INVSQRT_CUTOFF` | `1e-12` | every `V^{-1/2}` and `V^{-1}`, as in [`ri_exchange!`](@ref QuantumEngine.Integrals.ri_exchange!): `λ^{-1/2}` on the eigenvalues above it |
| `RI_RELATIVE_CUTOFF` | `1e-10` | the default `relative_cutoff` of `RIContext`: `V^{-1/2}` and `V^{-1}` also drop the eigenvalues at or below `relative_cutoff · λ_max`. `V⁺` is unaffected. `relative_cutoff = 0` gives the reference program's cutoffs |

Why the relative cutoff exists. The metric of `def2-universal-jkfit` has condition number 4.6e11
on water and no eigenvalue below either absolute cutoff (the smallest is 1.46e-9), so none is
discarded and the Float64 round-off of the fitted exchange grows with the condition number of the
kept metric. Measured on water/6-31G\* with 7-point central differences (step 4e-3 bohr) of the
fitted energy at fixed orbitals, the analytic RIJK and RIK gradients differ from them by at most
1.1e-7 Ha/bohr at `1e-12` (nothing dropped, `cond_kept = 4.6e11`), 5.5e-8 at `1e-11` (1 dropped,
`cond_kept = 3.8e10`) and 4.3e-9 at the default `1e-10` (2 dropped, the largest dropped 1.8e-8, the
smallest kept 1.55e-7, `cond_kept = 4.4e9`). With `oracle-def2-svp-jkfit` (condition number 1.1e6,
nothing dropped) the difference is at most 1.3e-10. The eigenvalues dropped and kept are the same at
every displaced geometry of the finite differences. The gradient has no term for the projector onto the
kept eigenvectors; the item "two-electron gradient: default cut" fails if a larger cut makes it
matter. The RI-J path keeps the absolute cutoff alone: its gradient agrees to 3e-11 Ha/bohr, and
cutting `V⁺` would add the omitted projector term to a gradient that does not need it.

Energy effect of the default cut with `def2-universal-jkfit`: RIJ none, RIJK and RIK `+1.0e-7` Ha
on water in 6-31G (`E_RIJK − E_exact` goes from `+1.5485474e-5` to
`+1.5586711e-5` Ha, `E_RIK − E_exact` from `+3.8621889e-5` to `+3.8723131e-5` Ha). The placeholder
set of the reference program's `def2-SVP-JKFIT` (condition number 1.1e6) loses nothing to it. The reference program's
captures on `def2-universal-jkfit` use no relative cutoff, so their parity items build the context
with `relative_cutoff = 0`.

A context keeps the packed tensor `(μν|A)` in core when its `npairs · naux · sizeof(T)` bytes
are at most `memory_limit_bytes` (default 512,000,000). Otherwise it is direct and recomputes the
three-center integrals on every call. The reference program always recomputes them. The two modes give the
same J and K up to summation order. On benzene/6-31G with def2-universal-jkfit (66 functions,
654 auxiliary functions), the in-core tensor is 11,567,952 bytes. The largest buffer of the exchange
scratch, `nao · naux · max_occupied` values, is 22,790,592 bytes at the default
`max_occupied = nao`.

### Metric spectra

Water/6-31G (the geometry of `examples/h2o_631g_sp.inp`), measured on Linux x86_64 with Julia 1.13.
"Float32, own" is the metric built and diagonalized in Float32. A Float32 context does not use
it: it builds and diagonalizes the metric in Float64, so its spectrum is the Float64 one.

| auxiliary set | metric | naux | smallest λ | largest λ | cond_kept (1e-10 and 1e-12) | λ in (1e-12, 1e-10] |
|---|---|---|---|---|---|---|
| def2-universal-jkfit | Float64 | 133 | 1.4637e-9 | 677.38 | 4.628e11 | 0 |
| def2-universal-jkfit | Float32, own | 133 | −1.6761e-6 | 677.38 | 2.501e9 | 0 |
| def2-SVP-JKFIT (placeholder) | Float64 | 44 | 1.4819e-4 | 159.56 | 1.077e6 | 0 |
| def2-SVP-JKFIT (placeholder) | Float32, own | 44 | 1.4750e-4 | 159.56 | 1.082e6 | 0 |

`cond_kept` is the ratio of the largest eigenvalue to the smallest kept one. A Float32 context
throws an `ArgumentError` when `eps(Float32) · cond_kept ≥ 1` under either cutoff, since the fit
then has no error bound in Float32. Water with def2-universal-jkfit gives `5.5e4` and throws. The
placeholder set gives `0.128` and is accepted. The smallest case tested in Float32 is the H atom
with 6-31G and the placeholder set: 7 auxiliary functions and `cond_kept = 1.35e3`, so the bound
factor `8 eps(Float32) · naux · cond_kept` is `8.98e-3`. H2, He, LiH and water give `2.4e-2`
or more.

### Fitting error

On water/6-31G with def2-universal-jkfit at the core-Hamiltonian guess density, the Coulomb
energy `E_J = ½ tr(P J)` is 67.993919332961 exact and 67.993911275017 fitted. The difference is
`E_J − E_J^RI = 8.0579e-6`. It is positive, as the fit's error must be. The placeholder set gives
`1.8922e-3`.

## A device behind a task

A GPU is reached through a task of its own. The caller posts a phase and waits; the device task launches the kernels,
multiplies matrices and copies the results into host arrays. The fitted J and K use one ([Graphics processors](@ref)).

```@docs
QuantumEngine.Integrals.DeviceTask
QuantumEngine.Integrals.run_device!
QuantumEngine.Integrals.device_work
QuantumEngine.Integrals.ri_device
QuantumEngine.Integrals.check_device
```

## First-order perturbed matrices

[`perturbed_one_electron!`](@ref QuantumEngine.Integrals.perturbed_one_electron!), [`dipole_derivative!`](@ref QuantumEngine.Integrals.dipole_derivative!) and [`fock_derivative!`](@ref QuantumEngine.Integrals.fock_derivative!) give the
derivatives of `S`, `h`, the dipole matrices and the two-electron Fock matrix `G` at fixed densities
along the nuclear coordinates, from the integral kernels evaluated on first-order Taylor numbers.
The density-fitted form of `fock_derivative!` differentiates the metric inverse as an inverse,
`∂V⁻ = −V⁻ Vˣ V⁻`.

### Accuracy of the density-fitted derivative

On water/STO-3G against central differences (Richardson extrapolate, steps `1e-3` and `5e-4`), the
Coulomb derivative agrees to `6e-11` with 6-31G as the auxiliary set and to `4e-9` with
def2-universal-jkfit; the exchange derivative agrees to `4e-11` with 6-31G (metric condition 764).
With def2-universal-jkfit (condition `4.6e11`, smallest eigenvalue `1.46e-9`) the exchange derivative
is less accurate:

| `relative_cutoff` | eigenvalues kept | largest difference |
|---|---|---|
| default, `1e-10` | 131 of 133 | `7e-9` to `1.3e-8` |
| `0` | 133 of 133 | `1.1e-6` |

The largest entry of `Kˣ` is about 2. The difference does not change with the step, so it is not
rounding of the differences. It is the accuracy of `−V⁻ Vˣ V⁻` at this condition number: the metric
inverse `V⁻ = Vinvhalf Vinvhalfᵀ` satisfies `V V⁻ = I` only to `7e-6` (largest entry of the
residual), and with an exact inverse of `V` in the derivative the difference at `relative_cutoff = 0`
falls to `2.5e-7`. The fitted exchange matrix itself is not affected: built from `Vinvhalf` it agrees
with the one built from an exact inverse to `6e-11`.

## Performance

Times are wall time per call. On the x86 machine the tables below, except the derivative-integral table, which states its own windows, ran in one window with the clock locked at 2000 MHz, verified under load before and after it; the Mac table ran without a clock lock. Speed-up is the reference's time divided by this package's: above 1 means this package is faster. The scripts are in `bench/` and the raw results in `bench/results/`.

### Shell-quartet throughput

`eri_shell_quartet!` on four distinct centers, 1 thread, 7 rounds, median per-call time over the Chairmarks samples of all rounds (AMD Ryzen AI 7 350 w/ Radeon 860M, Julia 1.13.4, commit `79fb80d`).

| class | K | primitive quartets | ns per shell quartet | ns per primitive quartet |
|---|---|---|---|---|
| (ss\|ss) | 1 | 1 | 121 | 121 |
| (ss\|ss) | 3 | 81 | 2605 | 32.2 |
| (pp\|pp) | 1 | 1 | 1159 | 1159 |
| (pp\|pp) | 3 | 81 | 18044 | 223 |
| (dd\|dd) | 1 | 1 | 36298 | 36298 |
| (dd\|dd) | 3 | 81 | 1563873 | 19307 |
| (ff\|ff) | 1 | 1 | 347314 | 347314 |
| (ff\|ff) | 3 | 81 | 17760251 | 219262 |

### J and K per call

`jk!` on 6-31G, arms interleaved in child processes, median_ns: median of the per-call times pooled over rounds (Chairmarks); min_ns: the fastest call (AMD Ryzen AI 7 350 w/ Radeon 860M, commit `79fb80d`).

| case | workers | median | min | BLAS | density |
|---|---|---|---|---|---|
| water | 1 | 2.2 ms | 2.2 ms | libopenblas64_.so | captured PBE density of water_pbe_631g.molden, on that file's [Atoms] geometry |
| water | 4 | 710 µs | 702 µs | libopenblas64_.so | captured PBE density of water_pbe_631g.molden, on that file's [Atoms] geometry |
| benzene | 1 | 680 ms | 674 ms | libopenblas64_.so | core-Hamiltonian guess 2 C_occ C_occᵀ, n_occ = 21, gap = 1.7946869750318228e-6 Ha |
| benzene | 4 | 173 ms | 172 ms | libopenblas64_.so | core-Hamiltonian guess 2 C_occ C_occᵀ, n_occ = 21, gap = 1.7946869750318228e-6 Ha |

For scale: an unoptimized prototype of the same McMurchie–Davidson method took 1.907 s for the benzene/6-31G integrals alone (all 386,937 quartets above the Schwarz cut, 1 thread, Apple M6, no J/K contraction); `jk!` takes 680 ms for the integrals and both contractions on the machine above.

### Bounds checks

| case | workers | default | `--check-bounds=no` | speed-up |
|---|---|---|---|---|
| benzene | 1 | 678 ms | 631 ms | 1.07 |
| benzene | 4 | 173 ms | 160 ms | 1.09 |

No `@inbounds` is used; the speed-up is what removing every check would buy.

### Against libcint

GaussianBasis.jl 0.6.0 with libcint_jll 6.1.2+1, 1 thread, 7 rounds of 7 calls, arms interleaved; t = median of each arm's per-call times pooled over rounds (Chairmarks); speed-up = t_libcint / t_QE; speed-up = t_libcint / t_QE.

| case | aux | kernel | QE | libcint | speed-up |
|---|---|---|---|---|---|
| water | – | overlap | 37.4 µs | 85.1 µs | 2.27 |
| water | – | kinetic | 62 µs | 110 µs | 1.77 |
| water | – | nuclear | 58.4 µs | 120 µs | 2.05 |
| water | – | eri_4c | 2.02 ms | 3.27 ms | 1.61 |
| water | def2-universal-jkfit | ri_2c | 1.1 ms | 4.32 ms | 3.94 |
| water | def2-universal-jkfit | ri_3c | 5.12 ms | 11.7 ms | 2.28 |
| benzene | – | overlap | 832 µs | 1.73 ms | 2.08 |
| benzene | – | kinetic | 1.38 ms | 2.2 ms | 1.60 |
| benzene | – | nuclear | 2.56 ms | 4.43 ms | 1.73 |
| benzene | – | eri_4c | 616 ms | 1.3 s | 2.11 |
| benzene | def2-universal-jkfit | ri_2c | 24.3 ms | 112 ms | 4.61 |
| benzene | def2-universal-jkfit | ri_3c | 504 ms | 1.29 s | 2.56 |

