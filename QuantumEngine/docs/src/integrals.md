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

Two eigenvalue cutoffs of the metric apply. They are the oracle's values:

| constant | value | used for |
|---|---|---|
| `RI_J_METRIC_CUTOFF` | `1e-10` | the pseudo-inverse metric `V⁺` of [`ri_coulomb!`](@ref QuantumEngine.Integrals.ri_coulomb!): `1/λ` on the eigenvalues above it |
| `RI_INVSQRT_CUTOFF` | `1e-12` | every `V^{-1/2}` and `V^{-1}`, as in [`ri_exchange!`](@ref QuantumEngine.Integrals.ri_exchange!): `λ^{-1/2}` on the eigenvalues above it |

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
