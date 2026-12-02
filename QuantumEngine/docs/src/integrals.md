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
