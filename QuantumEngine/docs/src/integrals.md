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

### The oracle's algorithm (parity runs)

`MDEngine` and `OneElectronWorkspace` take the Boys function as the keyword `boys`. The test
module `OracleBoys` (`test/reference/oracle_boys.jl`) supplies `oracle_boys!`, the oracle's
algorithm with this package's `erf`: `1/(2m + 1)` for `t < 1e-10`; the leading asymptotic term for
`t > 60`; for `t < 15`, `F_0 = 0.5 * sqrt(π / t) * erf(sqrt(t))` and the upward recurrence
`F_m = ((2m − 1) F_{m−1} − e^{−t}) * (0.5 / t)`; otherwise the downward recurrence from `F = 0` at
order `max(nmax + ⌊t⌋ + 45, 50)`. The item "oracle boys: implements the algorithm" checks it
against a `BigFloat` run of the same recurrences. It reproduces the oracle's algorithm, not the
oracle's numbers: where this `erf` and the oracle's `libm::erf` round `F_0` differently, the
upward recurrence amplifies the difference by `(2m − 1)!!/(2t)^m`.

All figures below are estimates of the oracle's defect, measured with `oracle_boys!` by
`bench/oracle_boys_defects.jl`, which prints them.

Relative error of `F_m` against the `BigFloat` series, beside the figures of spec 03 (which
assume a correctly rounded `F_0`), the relative change of `F_m` per ulp of `F_0`, and the error
of the computed `F_0` in ulp:

| t | m | `oracle_boys!` | spec 03 | per ulp of `F_0` | `F_0` error (ulp) |
|---|---|---|---|---|---|
| 1e-4 | 2 | 1.01e-8 | 1.0e-8 | 4.16e-8 | 0.23 |
| 1e-4 | 4 | 16.0 | 16 | 65.6 | 0.23 |
| 1e-3 | 4 | 1.30e-2 | 1.0e-4 | 6.56e-3 | −1.71 |
| 0.01 | 6 | 0.228 | 8.3e-3 | 0.236 | 1.45 |
| 0.1 | 8 | 3.38e-3 | 1.1e-4 | 1.63e-3 | 1.55 |
| 1 | 8 | 2.05e-11 | 2.0e-11 | 3.64e-11 | −0.33 |

At three points the computed `F_0` (this `erf` and the roundings of the `F_0` expression) is
1.4 to 1.7 ulp from the exact value, and the error of `F_m` follows the gain, not the spec's
figure. The oracle's own `F_0` may differ again, by the same gain per ulp.

Largest absolute differences from `boys!` on water/6-31G and water/6-31G* (`Fixtures.water_eri()`,
every screen off; `J`, `K` at a random symmetric density with entries in [−1, 1)):

| basis | V | ERI | J | K |
|---|---|---|---|---|
| 6-31G | 1.40e-8 | 1.14e-10 | 1.88e-10 | 6.13e-11 |
| 6-31G* | 1.40e-8 | 2.20e-5 | 9.56e-6 | 1.12e-5 |

Relative changes of `½ tr(P J)` and `½ tr(P K)` on 6-31G with `n_occ = Σ Z / 2`, each variant at
its own core-Hamiltonian guess density (default thresholds), and both at the `boys!` density:

| molecule | own density: J | own density: K | `boys!` density: J | `boys!` density: K | guess gap (Ha) |
|---|---|---|---|---|---|
| water | 1.01e-10 | 1.09e-10 | 8.6e-15 | 1.2e-15 | 3.84 |
| benzene | 1.30e-10 | 1.28e-9 | 3.4e-13 | 6.7e-13 | 1.79e-6 |

With its own density, almost all of the change comes from `V` moving the guess density; the
`J`/`K` integrals at a fixed density change by less than 1e-12 relative. On benzene,
`n_occ = 21` falls on a nearly degenerate pair (gap 1.79e-6 Ha), so that figure belongs to this
`n_occ` only.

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

Three eigenvalue cutoffs of the metric apply. The two absolute ones are the oracle's values; the
relative one is QuantumEngine's:

| constant | value | used for |
|---|---|---|
| `RI_J_METRIC_CUTOFF` | `1e-10` | the pseudo-inverse metric `V⁺` of [`ri_coulomb!`](@ref QuantumEngine.Integrals.ri_coulomb!): `1/λ` on the eigenvalues above it |
| `RI_INVSQRT_CUTOFF` | `1e-12` | every `V^{-1/2}` and `V^{-1}`, as in [`ri_exchange!`](@ref QuantumEngine.Integrals.ri_exchange!): `λ^{-1/2}` on the eigenvalues above it |
| `RI_RELATIVE_CUTOFF` | `1e-10` | the default `relative_cutoff` of `RIContext`: `V^{-1/2}` and `V^{-1}` also drop the eigenvalues at or below `relative_cutoff · λ_max`. `V⁺` is unaffected. `relative_cutoff = 0` gives the oracle's cutoffs |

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
set of the oracle's `def2-SVP-JKFIT` (condition number 1.1e6) loses nothing to it. The oracle's
captures on `def2-universal-jkfit` use no relative cutoff, so their parity items build the context
with `relative_cutoff = 0`.

A context keeps the packed tensor `(μν|A)` in core when its `npairs · naux · sizeof(T)` bytes
are at most `memory_limit_bytes` (default 512,000,000). Otherwise it is direct and recomputes the
three-center integrals on every call. The oracle always recomputes them. The two modes give the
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

### Oracle speed gate

Oracle commit `be9ed6b` (rustc 1.97.1 (8bab26f4f 2026-07-14)), QE commit `79fb80d`, Julia 1.13.4, AMD Ryzen AI 7 350 w/ Radeon 860M; clock: ✅ locked at 2000 MHz — safe to benchmark. 7 rounds of 10 calls; t = median of per-call times: t_QE pooled over 7 rounds of 10 calls; t_oracle over the 10 calls of the cached process of the build with the lower median (each after a warm-up call); speed-up = t_oracle / t_QE; speed-up = t_oracle / t_QE.

| case | aux | kernel | threads | t_QE | t_oracle | build | speed-up |
|---|---|---|---|---|---|---|---|
| water | – | overlap | 1 | 37 µs | 113 µs | native | 3.0 |
| water | – | kinetic | 1 | 62 µs | 477 µs | release | 7.7 |
| water | – | nuclear_sweep | 1 | 57.8 µs | 1.3 ms | native | 22.4 |
| water | – | core_hamiltonian | 1 | 121 µs | 1.79 ms | native | 14.8 |
| water | – | eri_sweep | 1 | 2.03 ms | 66.3 ms | native | 32.6 |
| water | – | jk | 1 | 2.2 ms | 66.5 ms | native | 30.3 |
| water | – | j | 1 | 2.12 ms | 67.9 ms | release | 32.0 |
| water | – | k | 1 | 2.17 ms | 67.9 ms | release | 31.2 |
| water | def2-universal-jkfit | ri_2c | 1 | 967 µs | 9.72 ms | native | 10.1 |
| water | def2-universal-jkfit | ri_3c_sweep | 1 | 5.14 ms | 48.7 ms | native | 9.5 |
| water | def2-universal-jkfit | ri_j | 1 | 10.9 µs | 98 ms | native | 8970.0 |
| water | def2-universal-jkfit | ri_j_direct | 1 | 10.3 ms | 98.4 ms | native | 9.5 |
| water | def2-universal-jkfit | ri_k | 1 | 154 µs | 95.7 ms | native | 619.8 |
| water | def2-universal-jkfit | ri_k_direct | 1 | 5.36 ms | 96 ms | native | 17.9 |
| water | def2-universal-jkfit | ri_mo | 1 | 5.57 ms | 84.6 ms | native | 15.2 |
| water | def2-svp-jkfit | ri_2c | 1 | 122 µs | 648 µs | native | 5.3 |
| water | def2-svp-jkfit | ri_3c_sweep | 1 | 1.64 ms | 12.7 ms | native | 7.7 |
| water | def2-svp-jkfit | ri_j | 1 | 2.79 µs | 25.4 ms | native | 9137.1 |
| water | def2-svp-jkfit | ri_j_direct | 1 | 3.3 ms | 25.5 ms | native | 7.7 |
| water | def2-svp-jkfit | ri_k | 1 | 32.9 µs | 22.6 ms | native | 686.9 |
| water | def2-svp-jkfit | ri_k_direct | 1 | 1.74 ms | 22.9 ms | native | 13.2 |
| water | def2-svp-jkfit | ri_mo | 1 | 1.73 ms | 22.1 ms | native | 12.8 |
| water | – | overlap | 4 | 25.3 µs | 48.3 µs | native | 1.9 |
| water | – | kinetic | 4 | 29.9 µs | 208 µs | native | 7.0 |
| water | – | core_hamiltonian | 4 | 60.3 µs | 817 µs | release | 13.6 |
| water | – | jk | 4 | 645 µs | 18.2 ms | native | 28.3 |
| water | – | j | 4 | 623 µs | 18 ms | release | 28.8 |
| water | – | k | 4 | 644 µs | 17.4 ms | native | 27.0 |
| water | def2-universal-jkfit | ri_j | 4 | 11.1 µs | 31.4 ms | native | 2835.1 |
| water | def2-universal-jkfit | ri_j_direct | 4 | 3.19 ms | 34.6 ms | native | 10.8 |
| water | def2-universal-jkfit | ri_k | 4 | 154 µs | 44.3 ms | native | 286.9 |
| water | def2-universal-jkfit | ri_k_direct | 4 | 1.78 ms | 48.2 ms | native | 27.1 |
| water | def2-universal-jkfit | ri_mo | 4 | 5.5 ms | 34 ms | native | 6.2 |
| water | def2-svp-jkfit | ri_j | 4 | 2.79 µs | 8.5 ms | native | 3047.9 |
| water | def2-svp-jkfit | ri_j_direct | 4 | 870 µs | 9 ms | native | 10.3 |
| water | def2-svp-jkfit | ri_k | 4 | 32.8 µs | 9.94 ms | native | 302.7 |
| water | def2-svp-jkfit | ri_k_direct | 4 | 504 µs | 9.95 ms | native | 19.7 |
| water | def2-svp-jkfit | ri_mo | 4 | 1.71 ms | 10.6 ms | native | 6.2 |
| water | – | h_overlap | 1 | 163 µs | 2.13 ms | release | 13.1 |
| water | – | h_kinetic | 1 | 381 µs | 5.2 ms | release | 13.7 |
| benzene | – | overlap | 1 | 828 µs | 2.63 ms | native | 3.2 |
| benzene | – | kinetic | 1 | 1.38 ms | 11.1 ms | release | 8.0 |
| benzene | – | nuclear_sweep | 1 | 2.55 ms | 122 ms | native | 48.0 |
| benzene | – | core_hamiltonian | 1 | 3.94 ms | 136 ms | release | 34.5 |
| benzene | – | eri_sweep | 1 | 603 ms | 42.3 s | release | 70.1 |
| benzene | – | jk | 1 | 677 ms | 41.1 s | native | 60.7 |
| benzene | – | j | 1 | 635 ms | 41.8 s | release | 65.7 |
| benzene | – | k | 1 | 661 ms | 41.7 s | native | 63.1 |
| benzene | def2-universal-jkfit | ri_2c | 1 | 24.4 ms | 466 ms | native | 19.1 |
| benzene | def2-universal-jkfit | ri_3c_sweep | 1 | 501 ms | 12.8 s | native | 25.6 |
| benzene | def2-universal-jkfit | ri_j | 1 | 758 µs | 25.6 s | native | 33767.3 |
| benzene | def2-universal-jkfit | ri_j_direct | 1 | 1 s | 25.6 s | native | 25.5 |
| benzene | def2-universal-jkfit | ri_k | 1 | 61.8 ms | 25.4 s | native | 411.0 |
| benzene | def2-universal-jkfit | ri_k_direct | 1 | 596 ms | 25.4 s | native | 42.6 |
| benzene | def2-universal-jkfit | ri_mo | 1 | 683 ms | 25.2 s | native | 36.8 |
| benzene | def2-svp-jkfit | ri_2c | 1 | 2.5 ms | 29.7 ms | native | 11.9 |
| benzene | def2-svp-jkfit | ri_3c_sweep | 1 | 160 ms | 3.23 s | native | 20.3 |
| benzene | def2-svp-jkfit | ri_j | 1 | 207 µs | 6.47 s | native | 31291.4 |
| benzene | def2-svp-jkfit | ri_j_direct | 1 | 320 ms | 6.48 s | native | 20.2 |
| benzene | def2-svp-jkfit | ri_k | 1 | 9.37 ms | 6.33 s | native | 676.0 |
| benzene | def2-svp-jkfit | ri_k_direct | 1 | 181 ms | 6.33 s | native | 35.0 |
| benzene | def2-svp-jkfit | ri_mo | 1 | 192 ms | 6.36 s | native | 33.2 |
| benzene | – | overlap | 4 | 243 µs | 1.13 ms | native | 4.6 |
| benzene | – | kinetic | 4 | 382 µs | 4.11 ms | native | 10.8 |
| benzene | – | core_hamiltonian | 4 | 1.06 ms | 39.6 ms | native | 37.4 |
| benzene | – | jk | 4 | 173 ms | 10.3 s | native | 59.6 |
| benzene | – | j | 4 | 163 ms | 10.4 s | native | 64.0 |
| benzene | – | k | 4 | 170 ms | 10.3 s | native | 60.5 |
| benzene | def2-universal-jkfit | ri_j | 4 | 353 µs | 7.34 s | native | 20816.8 |
| benzene | def2-universal-jkfit | ri_j_direct | 4 | 272 ms | 7.34 s | native | 27.0 |
| benzene | def2-universal-jkfit | ri_k | 4 | 25.4 ms | 7.78 s | native | 306.8 |
| benzene | def2-universal-jkfit | ri_k_direct | 4 | 167 ms | 7.94 s | native | 47.7 |
| benzene | def2-universal-jkfit | ri_mo | 4 | 579 ms | 7.6 s | native | 13.1 |
| benzene | def2-svp-jkfit | ri_j | 4 | 78.8 µs | 1.86 s | native | 23582.7 |
| benzene | def2-svp-jkfit | ri_j_direct | 4 | 93.6 ms | 1.85 s | native | 19.7 |
| benzene | def2-svp-jkfit | ri_k | 4 | 5.55 ms | 1.94 s | native | 349.2 |
| benzene | def2-svp-jkfit | ri_k_direct | 4 | 54.4 ms | 2.05 s | native | 37.7 |
| benzene | def2-svp-jkfit | ri_mo | 4 | 179 ms | 2.08 s | native | 11.6 |
| benzene | – | h_overlap | 1 | 10.2 ms | 277 ms | release | 27.2 |
| benzene | – | h_kinetic | 1 | 21.8 ms | 467 ms | release | 21.4 |
| water | – | mo_ovov | 1 | 2.22 ms | 498 ms | native | 223.9 |
| water | – | mo_oovv | 1 | 2.21 ms | 498 ms | native | 225.0 |
| water | – | mo_ovov | 4 | 2.22 ms | 146 ms | release | 66.0 |
| water | – | mo_oovv | 4 | 2.2 ms | 138 ms | native | 62.4 |
| water | – | h_nuclear | 1 | 5.63 ms | 789 ms | native | 140.3 |
| water | – | g_one | 1 | 794 µs | 30.5 ms | release | 38.4 |
| water | – | g_pulay | 1 | 51 µs | 1.49 ms | native | 29.2 |
| water | – | g_eri | 1 | 16.7 ms | 1.18 s | release | 70.8 |
| water | – | g_eri_uhf | 1 | 16.9 ms | 1.17 s | native | 69.4 |
| water | def2-universal-jkfit | g_ri_j | 1 | 19.8 ms | 1.25 s | native | 63.4 |
| water | def2-universal-jkfit | g_ri_k | 1 | 20.1 ms | 1.3 s | native | 64.5 |
| water | def2-svp-jkfit | g_ri_j | 1 | 5.89 ms | 282 ms | native | 47.8 |
| water | def2-svp-jkfit | g_ri_k | 1 | 5.99 ms | 289 ms | native | 48.3 |
| water | – | g_one | 4 | 792 µs | 11.2 ms | release | 14.2 |
| water | – | g_pulay | 4 | 50.9 µs | 1.57 ms | release | 30.8 |
| water | – | g_eri | 4 | 16.7 ms | 308 ms | native | 18.5 |
| water | – | g_eri_uhf | 4 | 16.7 ms | 312 ms | native | 18.7 |
| water | def2-universal-jkfit | g_ri_j | 4 | 17.8 ms | 380 ms | native | 21.4 |
| water | def2-universal-jkfit | g_ri_k | 4 | 16.8 ms | 432 ms | native | 25.7 |
| water | def2-svp-jkfit | g_ri_j | 4 | 4.91 ms | 92.5 ms | native | 18.8 |
| water | def2-svp-jkfit | g_ri_k | 4 | 5.17 ms | 110 ms | native | 21.2 |
| benzene | – | g_one | 1 | 148 ms | 2.68 s | release | 18.2 |
| benzene | – | g_pulay | 1 | 2.2 ms | 42.4 ms | native | 19.2 |
| benzene | – | g_one | 4 | 148 ms | 690 ms | native | 4.7 |
| benzene | – | g_pulay | 4 | 2.2 ms | 42.7 ms | native | 19.4 |

### Oracle speed gate on the Mac

Oracle commit `be9ed6b` (rustc 1.100.0 (0ef1bc386 2026-11-09)), QE commit `79fb80d`, Julia 1.13.4, Apple M6; clock: none: Apple M6 clocks cannot be pinned. 7 rounds of 10 calls; t = median of per-call times: t_QE pooled over 7 rounds of 10 calls; t_oracle over the 10 calls of the cached process of the build with the lower median (each after a warm-up call); speed-up = t_oracle / t_QE; speed-up = t_oracle / t_QE.

| case | aux | kernel | threads | t_QE | t_oracle | build | speed-up |
|---|---|---|---|---|---|---|---|
| water | – | overlap | 1 | 9.88 µs | 58.7 µs | release | 5.9 |
| water | – | kinetic | 1 | 16.8 µs | 264 µs | release | 15.8 |
| water | – | nuclear_sweep | 1 | 15.6 µs | 402 µs | release | 25.8 |
| water | – | core_hamiltonian | 1 | 31.8 µs | 635 µs | native | 20.0 |
| water | – | eri_sweep | 1 | 491 µs | 26.8 ms | release | 54.6 |
| water | – | jk | 1 | 543 µs | 26.5 ms | release | 48.8 |
| water | – | j | 1 | 520 µs | 28 ms | native | 53.8 |
| water | – | k | 1 | 533 µs | 27 ms | native | 50.7 |
| water | def2-universal-jkfit | ri_2c | 1 | 250 µs | 3.94 ms | release | 15.7 |
| water | def2-universal-jkfit | ri_3c_sweep | 1 | 1.27 ms | 19.1 ms | release | 15.0 |
| water | def2-universal-jkfit | ri_j | 1 | 6.71 µs | 38.4 ms | release | 5724.4 |
| water | def2-universal-jkfit | ri_j_direct | 1 | 2.55 ms | 38.3 ms | release | 15.0 |
| water | def2-universal-jkfit | ri_k | 1 | 91.5 µs | 37.2 ms | release | 406.5 |
| water | def2-universal-jkfit | ri_k_direct | 1 | 1.39 ms | 37.2 ms | release | 26.9 |
| water | def2-universal-jkfit | ri_mo | 1 | 1.44 ms | 32.9 ms | release | 22.9 |
| water | def2-svp-jkfit | ri_2c | 1 | 29.8 µs | 274 µs | release | 9.2 |
| water | def2-svp-jkfit | ri_3c_sweep | 1 | 411 µs | 4.82 ms | release | 11.7 |
| water | def2-svp-jkfit | ri_j | 1 | 1.42 µs | 9.93 ms | release | 7010.6 |
| water | def2-svp-jkfit | ri_j_direct | 1 | 820 µs | 9.61 ms | release | 11.7 |
| water | def2-svp-jkfit | ri_k | 1 | 15.1 µs | 8.52 ms | release | 562.5 |
| water | def2-svp-jkfit | ri_k_direct | 1 | 432 µs | 8.49 ms | release | 19.7 |
| water | def2-svp-jkfit | ri_mo | 1 | 445 µs | 8.26 ms | release | 18.6 |
| water | – | overlap | 4 | 17.3 µs | 32.3 µs | native | 1.9 |
| water | – | kinetic | 4 | 17.5 µs | 152 µs | native | 8.7 |
| water | – | core_hamiltonian | 4 | 37.9 µs | 340 µs | release | 9.0 |
| water | – | jk | 4 | 200 µs | 8.61 ms | release | 43.2 |
| water | – | j | 4 | 193 µs | 8.95 ms | native | 46.5 |
| water | – | k | 4 | 197 µs | 8.76 ms | native | 44.6 |
| water | def2-universal-jkfit | ri_j | 4 | 9.92 µs | 13.5 ms | native | 1362.1 |
| water | def2-universal-jkfit | ri_j_direct | 4 | 1.42 ms | 13.1 ms | release | 9.2 |
| water | def2-universal-jkfit | ri_k | 4 | 91.7 µs | 15.7 ms | release | 171.6 |
| water | def2-universal-jkfit | ri_k_direct | 4 | 690 µs | 15.9 ms | release | 23.1 |
| water | def2-universal-jkfit | ri_mo | 4 | 1.41 ms | 11.8 ms | release | 8.4 |
| water | def2-svp-jkfit | ri_j | 4 | 1.42 µs | 3.79 ms | release | 2672.2 |
| water | def2-svp-jkfit | ri_j_direct | 4 | 298 µs | 3.76 ms | release | 12.6 |
| water | def2-svp-jkfit | ri_k | 4 | 15 µs | 3.3 ms | release | 219.2 |
| water | def2-svp-jkfit | ri_k_direct | 4 | 165 µs | 3.39 ms | release | 20.5 |
| water | def2-svp-jkfit | ri_mo | 4 | 445 µs | 3 ms | release | 6.7 |
| water | – | h_overlap | 1 | 47.4 µs | 612 µs | release | 12.9 |
| water | – | h_kinetic | 1 | 108 µs | 2.41 ms | release | 22.3 |
| benzene | – | overlap | 1 | 196 µs | 816 µs | release | 4.2 |
| benzene | – | kinetic | 1 | 366 µs | 5.24 ms | release | 14.3 |
| benzene | – | nuclear_sweep | 1 | 630 µs | 38.7 ms | native | 61.5 |
| benzene | – | core_hamiltonian | 1 | 996 µs | 44.3 ms | release | 44.5 |
| benzene | – | eri_sweep | 1 | 148 ms | 14.9 s | native | 100.3 |
| benzene | – | jk | 1 | 168 ms | 15.3 s | release | 90.8 |
| benzene | – | j | 1 | 157 ms | 15.5 s | native | 98.4 |
| benzene | – | k | 1 | 164 ms | 15.2 s | native | 92.9 |
| benzene | def2-universal-jkfit | ri_2c | 1 | 6.18 ms | 149 ms | release | 24.2 |
| benzene | def2-universal-jkfit | ri_3c_sweep | 1 | 126 ms | 3.97 s | release | 31.5 |
| benzene | def2-universal-jkfit | ri_j | 1 | 407 µs | 7.97 s | release | 19587.7 |
| benzene | def2-universal-jkfit | ri_j_direct | 1 | 254 ms | 7.98 s | release | 31.5 |
| benzene | def2-universal-jkfit | ri_k | 1 | 25.2 ms | 7.9 s | release | 313.7 |
| benzene | def2-universal-jkfit | ri_k_direct | 1 | 157 ms | 7.9 s | release | 50.4 |
| benzene | def2-universal-jkfit | ri_mo | 1 | 200 ms | 7.85 s | release | 39.4 |
| benzene | def2-svp-jkfit | ri_2c | 1 | 653 µs | 9.39 ms | release | 14.4 |
| benzene | def2-svp-jkfit | ri_3c_sweep | 1 | 40.8 ms | 989 ms | release | 24.3 |
| benzene | def2-svp-jkfit | ri_j | 1 | 120 µs | 1.98 s | release | 16529.9 |
| benzene | def2-svp-jkfit | ri_j_direct | 1 | 81.7 ms | 1.98 s | release | 24.3 |
| benzene | def2-svp-jkfit | ri_k | 1 | 3.93 ms | 1.92 s | release | 489.5 |
| benzene | def2-svp-jkfit | ri_k_direct | 1 | 46.5 ms | 1.92 s | release | 41.3 |
| benzene | def2-svp-jkfit | ri_mo | 1 | 52.8 ms | 1.95 s | release | 36.8 |
| benzene | – | overlap | 4 | 114 µs | 308 µs | release | 2.7 |
| benzene | – | kinetic | 4 | 166 µs | 1.74 ms | release | 10.5 |
| benzene | – | core_hamiltonian | 4 | 561 µs | 14.5 ms | native | 25.9 |
| benzene | – | jk | 4 | 54.9 ms | 4.57 s | native | 83.2 |
| benzene | – | j | 4 | 51.8 ms | 4.49 s | native | 86.7 |
| benzene | – | k | 4 | 53.8 ms | 4.49 s | native | 83.5 |
| benzene | def2-universal-jkfit | ri_j | 4 | 243 µs | 2.51 s | native | 10334.0 |
| benzene | def2-universal-jkfit | ri_j_direct | 4 | 84.8 ms | 2.45 s | release | 28.9 |
| benzene | def2-universal-jkfit | ri_k | 4 | 11 ms | 2.56 s | release | 231.5 |
| benzene | def2-universal-jkfit | ri_k_direct | 4 | 61.1 ms | 2.57 s | release | 42.1 |
| benzene | def2-universal-jkfit | ri_mo | 4 | 185 ms | 2.49 s | release | 13.5 |
| benzene | def2-svp-jkfit | ri_j | 4 | 62.5 µs | 619 ms | release | 9905.9 |
| benzene | def2-svp-jkfit | ri_j_direct | 4 | 35.6 ms | 621 ms | release | 17.4 |
| benzene | def2-svp-jkfit | ri_k | 4 | 2.24 ms | 619 ms | release | 276.5 |
| benzene | def2-svp-jkfit | ri_k_direct | 4 | 21.3 ms | 616 ms | release | 28.9 |
| benzene | def2-svp-jkfit | ri_mo | 4 | 56.8 ms | 621 ms | native | 11.0 |
| benzene | – | h_overlap | 1 | 2.46 ms | 57.6 ms | release | 23.4 |
| benzene | – | h_kinetic | 1 | 5.49 ms | 170 ms | release | 31.0 |
| water | – | mo_ovov | 1 | 538 µs | 226 ms | release | 420.2 |
| water | – | mo_oovv | 1 | 531 µs | 233 ms | release | 438.7 |
| water | – | mo_ovov | 4 | 538 µs | 71.8 ms | native | 133.4 |
| water | – | mo_oovv | 4 | 532 µs | 75.2 ms | release | 141.4 |
| water | – | h_nuclear | 1 | 1.44 ms | 253 ms | release | 176.0 |
| water | – | g_one | 1 | 195 µs | 10.3 ms | release | 53.0 |
| water | – | g_pulay | 1 | 12 µs | 476 µs | release | 39.6 |
| water | – | g_eri | 1 | 4.45 ms | 550 ms | release | 123.4 |
| water | – | g_eri_uhf | 1 | 4.48 ms | 549 ms | release | 122.5 |
| water | def2-universal-jkfit | g_ri_j | 1 | 5.25 ms | 509 ms | release | 97.0 |
| water | def2-universal-jkfit | g_ri_k | 1 | 5.23 ms | 508 ms | release | 97.2 |
| water | def2-svp-jkfit | g_ri_j | 1 | 1.56 ms | 108 ms | release | 69.6 |
| water | def2-svp-jkfit | g_ri_k | 1 | 1.58 ms | 108 ms | release | 68.5 |
| water | – | g_one | 4 | 196 µs | 4.19 ms | release | 21.4 |
| water | – | g_pulay | 4 | 12 µs | 473 µs | release | 39.4 |
| water | – | g_eri | 4 | 4.46 ms | 158 ms | native | 35.5 |
| water | – | g_eri_uhf | 4 | 4.48 ms | 160 ms | release | 35.6 |
| water | def2-universal-jkfit | g_ri_j | 4 | 6.26 ms | 188 ms | release | 30.0 |
| water | def2-universal-jkfit | g_ri_k | 4 | 6.22 ms | 208 ms | release | 33.5 |
| water | def2-svp-jkfit | g_ri_j | 4 | 1.38 ms | 43 ms | release | 31.1 |
| water | def2-svp-jkfit | g_ri_k | 4 | 1.38 ms | 47.9 ms | release | 34.8 |
| benzene | – | g_one | 1 | 34.9 ms | 866 ms | native | 24.8 |
| benzene | – | g_pulay | 1 | 545 µs | 13 ms | release | 23.8 |
| benzene | – | g_one | 4 | 34.8 ms | 268 ms | native | 7.7 |
| benzene | – | g_pulay | 4 | 547 µs | 13.4 ms | release | 24.4 |

### Derivative integrals against the oracle

One window per run, AMD Ryzen AI 7 350 w/ Radeon 860M, clock ✅ locked at 2000 MHz, verified under load before and after each window; median of each arm's reps calls (one process per arm, after a warm-up call); oracle = the build with the lower median; speed-up = t_oracle / t_QE. These cells were timed by hand (3 calls per arm, before the gate used Chairmarks and Criterion). The benzene RI and ERI gradients and the benzene nuclear-attraction second derivatives take the oracle 37 s to 11 min per call, too long for seven rounds, and are judged here; the gate above repeats the water cells. The QE source at the two commits the rows name differs in one comment. Gradients read the same core-guess orbitals on both sides. Check differences above 1.26e-8 relative are the oracle's, against 512-bit BigFloat references: RI gradients with def2-universal-jkfit, g_ri_k with def2-svp-jkfit on benzene.

| case | aux | kernel | threads | t_QE | t_oracle | build | speed-up | check difference |
|---|---|---|---|---|---|---|---|---|
| water | – | g_one | 1 | 820 µs | 30.6 ms | native | 37.3 | 1.5e-09 |
| water | – | g_pulay | 1 | 51.9 µs | 1.48 ms | native | 28.5 | 1.4e-15 |
| water | def2-svp-jkfit | g_ri_j | 1 | 5.91 ms | 288 ms | native | 48.7 | 9.2e-12 |
| water | def2-svp-jkfit | g_ri_k | 1 | 6.1 ms | 294 ms | native | 48.3 | 1.7e-11 |
| water | def2-universal-jkfit | g_ri_j | 1 | 19.8 ms | 1.25 s | native | 63.0 | 1.1e-07 |
| water | def2-universal-jkfit | g_ri_k | 1 | 19.9 ms | 1.27 s | native | 64.0 | 1.9e-06 |
| water | – | g_eri | 1 | 16.7 ms | 1.22 s | release | 73.4 | 2.0e-12 |
| water | – | g_eri_uhf | 1 | 16.7 ms | 1.18 s | native | 70.4 | 2.0e-12 |
| water | – | g_one | 4 | 795 µs | 13.2 ms | release | 16.6 | 1.5e-09 |
| water | – | g_pulay | 4 | 57.1 µs | 1.5 ms | native | 26.2 | 1.4e-15 |
| water | def2-svp-jkfit | g_ri_j | 4 | 5.17 ms | 97.1 ms | release | 18.8 | 9.2e-12 |
| water | def2-svp-jkfit | g_ri_k | 4 | 5.44 ms | 103 ms | native | 19.0 | 1.7e-11 |
| water | def2-universal-jkfit | g_ri_j | 4 | 17.4 ms | 377 ms | native | 21.7 | 1.1e-07 |
| water | def2-universal-jkfit | g_ri_k | 4 | 18.6 ms | 432 ms | native | 23.2 | 1.9e-06 |
| water | – | g_eri | 4 | 16.4 ms | 310 ms | native | 18.9 | 2.0e-12 |
| water | – | g_eri_uhf | 4 | 16.6 ms | 299 ms | native | 18.0 | 2.0e-12 |
| benzene | – | g_one | 1 | 147 ms | 2.67 s | native | 18.2 | 1.2e-10 |
| benzene | – | g_pulay | 1 | 2.2 ms | 41.6 ms | native | 18.9 | 1.6e-14 |
| benzene | def2-svp-jkfit | g_ri_j | 1 | 695 ms | 91.7 s | native | 131.9 | 7.0e-09 |
| benzene | def2-svp-jkfit | g_ri_k | 1 | 709 ms | 92.5 s | native | 130.5 | 1.7e-08 |
| benzene | def2-universal-jkfit | g_ri_j | 1 | 2.09 s | 359 s | native | 172.2 | 2.7e-08 |
| benzene | def2-universal-jkfit | g_ri_k | 1 | 2.2 s | 357 s | native | 162.6 | 2.3e-03 |
| benzene | – | g_one | 4 | 148 ms | 691 ms | native | 4.7 | 1.2e-10 |
| benzene | – | g_pulay | 4 | 2.22 ms | 58.3 ms | native | 26.3 | 1.6e-14 |
| benzene | def2-svp-jkfit | g_ri_j | 4 | 566 ms | 23.9 s | native | 42.1 | 7.0e-09 |
| benzene | def2-svp-jkfit | g_ri_k | 4 | 584 ms | 30 s | native | 51.4 | 1.7e-08 |
| benzene | def2-universal-jkfit | g_ri_j | 4 | 1.8 s | 90.3 s | native | 50.1 | 2.7e-08 |
| benzene | def2-universal-jkfit | g_ri_k | 4 | 1.89 s | 112 s | native | 59.3 | 2.1e-03 |
| water | – | h_overlap | 1 | 161 µs | 2.17 ms | release | 13.5 | 2.7e-15 |
| water | – | h_kinetic | 1 | 382 µs | 5.31 ms | release | 13.9 | 4.6e-15 |
| water | – | h_nuclear | 1 | 5.7 ms | 779 ms | native | 136.7 | 2.4e-09 |
| benzene | – | h_overlap | 1 | 10.4 ms | 276 ms | release | 26.6 | 2.9e-15 |
| benzene | – | h_kinetic | 1 | 22 ms | 489 ms | release | 22.2 | 3.1e-14 |
| benzene | – | h_nuclear | 1 | 2.31 s | 352 s | native | 152.3 | 3.6e-09 |
| benzene | – | g_eri | 1 | 7.55 s | 636 s | native | 84.3 | 4.4e-10 |
| benzene | – | g_eri_uhf | 1 | 7.52 s | 619 s | native | 82.2 | 4.4e-10 |
| benzene | – | g_eri | 4 | 7.56 s | 154 s | native | 20.4 | 4.4e-10 |
| benzene | – | g_eri_uhf | 4 | 7.62 s | 155 s | native | 20.3 | 4.4e-10 |

## Disposition of the oracle's integral code

One row per file under the oracle's `src/integrals/` and `src/integrals/eri/` at commit
`be9ed6b`, with paths relative to `src/integrals/`. "Call sites" lists the oracle's `src/` files
outside the row's own file that call it; "reachable from the CLI" says whether an input file can
run it. Task numbers refer to the step-03 plan,
`docs/superpowers/plans/2026-11-25-qe-03-integrals.md` in this repository. Any lattice in the
input goes to `runners/periodic.rs` (`src/runners/mod.rs:368-369`), which calls only the
plane-wave code (`pw::`), so the Gaussian-basis lattice code is unreachable.

| file | call sites | reachable from the CLI | action |
|---|---|---|---|
| `angular_momentum.rs` | `spectroscopy/nmr.rs`, `vcd.rs`, `roa.rs`; `scf/tddft.rs` | yes (spectroscopy and TDDFT run modes) | ported in Task 6 (`angular_momentum`) |
| `boys.rs` | every Coulomb-type integral file of `src/integrals/` | yes | ported in Task 1 (`boys!`, `boys`, with this package's table algorithm); the oracle's algorithm is the test variant `oracle_boys!` of Task 16; its `libm::erf` is replaced by `Integrals.Special.erf` (Task 2) |
| `dipole.rs` | `scf/scf_cycle.rs` (field term), `scf/tddft.rs`, `scf/dlpno.rs`, `spectroscopy/` (`dipole.rs`, `nto.rs`, `roa.rs`) | yes | ported in Task 6 (`dipole`); `dipole_shell_shell` has no call sites outside its file |
| `ecp.rs` | `scf/utils.rs:103` (`ecp_shell_shell`) | yes, with `use_ecp` | not ported in step 03: `core_hamiltonian` is `T + V` without ECP terms (A10); spec 04 has step 04's input conversion throw `NotImplemented("14-embedding §ECP", …)` for `use_ecp`; ECP integrals belong to step 14 |
| `eri/eri.rs` | `gradients/two_electron.rs`, `gradients/mp2.rs` | yes (gradient run modes) | ported in Task 14 (`eri_gradient_contract!`, by shift relations) |
| `eri/eri_2c2e.rs` | `scf/ri_j.rs` | yes, with `use_ri_j` | ported in Task 12a (`two_center`) |
| `eri/eri_2c_grad.rs` | `gradients/ri.rs` | yes (RI gradients) | ported in Task 14 (`ri_two_center_gradient!`) |
| `eri/eri_3c2e.rs` | `scf/ri_j.rs` | yes, with `use_ri_j` | ported in Task 12a (`three_center!`) |
| `eri/eri_3c_grad.rs` | `gradients/ri.rs` | yes (RI gradients) | ported in Task 14 (`ri_three_center_gradient!`) |
| `eri/eri_contracted.rs` | `scf/jk.rs`, `jk_symmetric.rs`, `jk_uhf.rs`; `integrals/mo_transform.rs`, `schwarz.rs` | yes | ported in Task 7 (`eri_shell_quartet!`), consumed by the J/K builders of Tasks 8, 9 and 11; the contraction-weight skip is not ported (D4); `eri_ao_ao` has no call sites and is not ported |
| `eri/eri_general_md.rs` | `eri/eri_contracted.rs`, `eri/eri_3c2e.rs` | yes | ported in Task 7 (McMurchie–Davidson for every class, with the exponent and prefactor cuts; no per-E-term skip, D4) |
| `eri/eri_hrr.rs` | none | no | not ported: no call sites |
| `eri/eri_shell.rs` | none (its `eri_shell_shell_shell_shell` is shadowed by the one in `eri_contracted.rs`, which every caller imports) | no | not ported: no call sites |
| `eri/eri_ssss.rs` | `eri/eri_contracted.rs` | yes | covered by Task 7: (ss\|ss) goes through the McMurchie–Davidson kernel, not a separate form (D4) |
| `eri/eri_vrr.rs` | `eri/eri_contracted.rs` (`eri_psss`) | yes | covered by Task 7: (ps\|ss) goes through the McMurchie–Davidson kernel, not a separate form (D4) |
| `eri/mod.rs` | module declarations only | — | nothing to port: `src/integrals/Integrals.jl` holds the module |
| `esp.rs` | `scf/population.rs` (`compute_esp_at_point`, DDAPC charges); `build_esp_matrix` only from the unit test `src/tests/density_fitting_tests.rs` | yes (population analysis) | ported in Task 6 (`esp_matrix`) |
| `ewald.rs` | `scf/utils.rs:280`, only when a lattice is set | no: any lattice goes to the plane-wave code | not ported (unreachable); `erfc` is kept for the plane-wave Ewald sum of step 15 |
| `kinetic.rs` | `scf/utils.rs` (`kinetic_shell_shell`); `gradients/kinetic.rs` (first- and second-derivative blocks) | yes; the lattice-image sum (`kinetic.rs:32-34`) no | `kinetic_shell_shell` ported in Task 5 (`kinetic`) without the lattice-image sum (unreachable); first derivatives in Task 14 (`kinetic_gradient!`); second derivatives in Task 15 (`kinetic_hessian!`); `d_kinetic_geom_da` and `d2_kinetic_geom_da2` have no call sites and are not ported |
| `magnetic.rs` | none | no | not ported: the file holds only comments |
| `mo_transform.rs` | `scf/tddft.rs`, `hessian/cphf.rs`, `gradients/mp2.rs` | yes (TDDFT, Hessian, MP2 gradient) | `transform_eri_mo` and `transform_eri_mo_ijab` ported in Task 13 (`mo_eri_ovov`, `mo_eri_oovv`); `transform_eri_mo_spin_flip` and `transform_dipole_mo` (callers in `scf/tddft.rs`, step 10) and `eval_mo_eri_single` (caller in `gradients/mp2.rs`, step 09) have no step-03 entry point |
| `mod.rs` | module declarations only | — | nothing to port: `src/integrals/Integrals.jl` holds the module |
| `nuclear.rs` | none (its `nuclear_attraction_shell_shell` is shadowed by the one in `nuclear_attraction.rs`, which every caller imports) | no | not ported: no call sites |
| `nuclear_attraction.rs` | `scf/utils.rs` (nuclei and point charges); `gradients/nuclear_attraction.rs`; `solvation/pcm.rs` | yes | the attraction and point-charge matrices ported in Task 5 (`nuclear_attraction`); the derivatives in Task 14 (`nuclear_attraction_gradient!`) |
| `overlap_contracted.rs` | `scf/utils.rs`, `scf/admm.rs`, `optimization/optimizer.rs`, `spectroscopy/nto.rs`; the gradient in `gradients/pulay.rs`, `hessian/overlap.rs` | yes; the lattice-image sum (`overlap_contracted.rs:21-22`) no | `overlap_shell_shell` ported in Task 5 (`overlap`) without the lattice-image sum (unreachable); `overlap_shell_shell_gradient` in Task 14 (`overlap_gradient!`) |
| `overlap_general.rs` | `integrals/overlap_contracted.rs`, `dipole.rs`, `angular_momentum.rs`; `spectroscopy/nmr.rs`, `vcd.rs`, `roa.rs`; `hessian/overlap.rs` | yes | the primitive overlap is the Hermite expansion of Task 3, used by Tasks 5 and 6; first derivatives in Task 14; `d2overlap_primitive_da2` in Task 15 (`overlap_hessian!`); `d2overlap_primitive_dadb` and `d2overlap_primitive_db2` have no call sites and are not ported |
| `schwarz.rs` | `scf/jk_symmetric.rs`, `jk_uhf.rs`, `uhf.rs`, `scf_cycle.rs`; `gradients/two_electron.rs`, `mp2.rs` | yes | ported in Task 7 (`schwarz_bounds`) |
| `zora.rs` | `scf/scf_cycle.rs`; `runners/single_point.rs`, `properties.rs`, `spectroscopy.rs`, `vibrations.rs`, each under `zora` | yes, with `zora` | no step-03 entry point; the run-mode driver of step 04 is to throw `NotImplemented` for `zora` (D21 of the step-01 plan) |
| `zora_so.rs` | `spectroscopy/soc.rs` (under `compute_soc`) | yes, with `compute_soc` | no step-03 entry point; the run-mode driver of step 04 is to throw `NotImplemented` for `compute_soc` (D21 of the step-01 plan); spec 10 lists SOC as not ported |

The oracle's RI entry points outside `src/integrals/` that no run reaches:

| function | call sites | reachable from the CLI | action |
|---|---|---|---|
| `build_k_ri` (`src/scf/ri_k.rs:11-75`) | none | no | not ported as a separate entry point: `RIContext` with `ri_exchange!` covers it |
| `build_j_ri` (`src/scf/ri_j.rs:214-222`) | `scf_cycle.rs:679-685`, a branch that cannot run because `ri_context` is `Some` whenever `aux_shells` is (`scf_cycle.rs:360-371`); one integration test, `tests/posthf_pw/test_gpu_acceleration.rs:67` | no | not ported as a separate entry point: `RIContext` with `ri_coulomb!` covers it |
