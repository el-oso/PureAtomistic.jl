# Accuracy and speed

Every figure on this page is a bound or a measurement stated in a committed test or record of the
repository; each table names its source.

## Oracle grid

Source: `PureXC/test/libxc/grid.jl`.

- ρ, the total density: 131 points log-spaced over [1e-10, 1e3];
- s, the reduced gradient: 0 and 41 points log-spaced over [1e-3, 10];
- ζ, the spin polarization: −1, −(1 − eps), −0.6, 0, 0.25, 0.95, 1 − eps, 1 (eps = eps(Float64)).

A polarized GGA point has the same s in both channels and parallel gradients, σαβ = √σαα·√σββ. A
point is *above* when it is above every threshold of the functional (every term, for a sum), and
*below* otherwise. Every gated comparison takes the above points; the rule items of the main suite
gate the below points.

## Float64 against Libxc and BigFloat

Source: `PureXC/test/libxc/runtests.jl`, run by the CI job `purexc-libxc`. The oracles are Libxc
7.0.0 at orders 0 to 2 and the same Julia functional converted exactly to 256-bit BigFloat. Every
component of every output field is compared in Libxc's layout. Where the BigFloat value of a
component is exactly 0, its magnitude is replaced by the largest magnitude in its field at that
point.

Bounds on every above point:

| item | orders | bound |
|---|---|---|
| (A) against Libxc | 0 to 2 | \|jl − libxc\| ≤ 1e-6·\|libxc\| per component |
| (B) conditioning against BigFloat | 0 to 2 | \|jl − big\| ≤ c_B·max(\|libxc − big\|, 4·eps·\|big\|), c_B below |
| against BigFloat | 3 and 4 | relative error ≤ 1e-6 (order 4 on ten points per population) |
| Richardson differences of Libxc's order 2 against BigFloat | 3 | relative error ≤ 1e-3 (each entry against the larger of its \|BigFloat\| value and 1e-6 times the field maximum) |

Item (B) measures PureXC's error against Libxc's own distance from the exact value of the same
formula, so the bound at each point scales with the conditioning of the formula there. The constant c_B and the largest ratio measured over the above points (`C_B`):

| functional | c_B restricted | measured | c_B polarized | measured |
|---|---|---|---|---|
| `lda_x` | 13 | 1.251 | 14 | 1.322 |
| `lda_c_pw` | 21 | 2.021 | 50 | 4.972 |
| `lda_c_pw_mod` | 22 | 2.145 | 58 | 5.758 |
| `pbe_x` | 490 | 48.89 | 690 | 68.24 |
| `pbe_c` | 940 | 35.12 | 3400 | 33.14 |
| `pbe` | 1.2e4 | 1121 | 1400 | 132.8 |

Each c_B is about 10 times its measurement, except `pbe_c`, about 27 times (restricted) and 100
times (polarized).

## Float32

Source: `PureXC/test/libxc/runtests.jl`. A `Float32` call is compared with the exact function of
the `Float32` functional (its parameters rounded to `Float32`), so the comparison measures the
evaluation error alone. The bound, at orders 0 to 4, is

max(|jl32 − big32| − floatmin(Float32), 0) ≤ c_32·eps(Float32)·max(1, κ̂)·|big32|,

with κ̂ the `Float64` error at the same point in ulps of `Float64`: where the formula is
ill-conditioned, the `Float64` evaluation shows it, and the `Float32` bound grows with it. An
infinity is accepted only where the exact value is beyond `floatmax(Float32)` with the same sign;
no other output may be non-finite. The finiteness check takes every grid point and, below the
grid, the densities from 1e-12 to 1e-11 with σ from 0 to 1e-28 (`band_points`), where the terms of
`pbe` at order 2 each exceed `floatmax(Float32)` with opposite signs. Each order is read from a call
of that order, so it is measured in that call's evaluation type: `pbe` is evaluated in `Float32` at
orders 0 and 1 and in `Float64` above them, with each output rounded once (its ratios at orders 2
to 4 are at most 0.50). The constant and the largest ratio measured (`C_32`):

| functional | c_32 restricted | measured | c_32 polarized | measured |
|---|---|---|---|---|
| `lda_x` | 33 | 3.266 | 39 | 3.874 |
| `lda_c_pw` | 79 | 7.818 | 320 | 31.45 |
| `lda_c_pw_mod` | 73 | 7.236 | 220 | 21.97 |
| `pbe_x` | 1600 | 160.0 | 1600 | 159.0 |
| `pbe_c` | 1.8e4 | 1736 | 1900 | 187.2 |
| `pbe` | 4.7e4 | 4653 | 5500 | 439.7 |

The measured values exclude order 3 of polarized correlation, whose maxima are within c_32:
`lda_c_pw` 0.45, `lda_c_pw_mod` 0.47, `pbe_c` 870.5. The largest `pbe_c` values, 1736 (restricted)
and 870.5 (polarized), both at `v3rho3`, are at outputs whose condition numbers in the inputs,
measured in BigFloat, are 142.5 and 974.

## Known differences

Source: `PureXC/test/libxc/runtests.jl` (`KNOWN_COUNT`). At a polarized point within one rounding
of 1 ± ζ = ε_ζ, one evaluation keeps the factor (1 ± ζ)^p and another replaces it by the constant
of the threshold rule, so their derivatives differ by the series part of that factor. These points
are excluded from the gated items and listed with their count and largest differences. They are
exactly the grid rows ζ = ±(1 − eps):

| functional | restricted | polarized |
|---|---|---|
| `lda_x`, `lda_c_pw`, `lda_c_pw_mod` | 0 | 262 (2·131) |
| `pbe_x`, `pbe_c`, `pbe` | 0 | 11004 (2·131·42) |

## Entries near their own zeros

Source: `PureXC/test/scans/pbe_x_entry_zeros.jl`. The relative error of an entry is its absolute
error over its exact value, so it grows without bound where the exact value passes through zero:
there the roundings of the evaluation, about eps(Float64) times the terms that cancel to the entry,
are divided by a vanishing value. The 1e-6 bound applies at every point; near each zero of an entry
there is a zone in which a `Float64` evaluation exceeds it. For restricted `pbe_x` at orders 0 to 2
each entry is n^p·g(x) with x = μs²/κ, and the zeros and their zones are, as the largest error over
n = 10^−4 to 10^4 at x = x₀·(1 + d):

| entry | zero x₀ | above 1e-6 at | within 1e-6 at \|d\| |
|---|---|---|---|
| `v2rhosigma` | 1/3 | \|d\| ≤ 5e-10, and d = +1e-9 (1.18e-6) | ≥ 3e-9 |
| `v2rho2` | 0.670747270924862 | \|d\| ≤ 5e-10, and d = +1e-9 (1.48e-6) | ≥ 3e-9 |
| `v2rho2` | 8.46019630491423 | \|d\| ≤ 5e-10, and d = +1e-9 (1.18e-6) | ≥ 3e-9 |

The error at d = ±1e-10 is about 1e-5 and at ±1e-11 about 1e-4. The other functionals and the
higher orders have zeros of their own, not measured here.

## Entries of a sum near its own zero

Source: `PureXC/test/scans/per_entry_sweep.jl`, mode `xc`. An entry of an `XC` is the weighted sum
Σ wᵢ·eᵢ of its terms' entries. Where the terms cancel, the cancellation ratio
κ_sum = Σ|wᵢ·eᵢ|/|Σ wᵢ·eᵢ| multiplies the terms' own rounding errors, so an entry with κ_sum of at
least 1e9 is the sum's own zero crossing: the 1e-6 bound is held only where κ_sum is below 1e9,
where terms accurate to about eps(Float64) give it. In `pbe()` these are the σ derivatives at
small reduced gradient, where vsigma of `pbe_x` and of `pbe_c` cancel (μ = βπ²/3): vsigma,
v2rhosigma, v3rho2sigma and v4rho3sigma. Points (and orders) with such an entry in the sweep:

| `pbe()` | order 1 | order 2 | order 3 | order 4 |
|---|---|---|---|---|
| Float64, restricted | 40 | 40 | 40 | 40 |
| Float64, polarized | 66 | 74 | 74 | 74 |
| Float32, restricted | 0 | 2 | 2 | 2 |

The `Float32` entries are v2rhosigma at (5.368709f8, 0) and (5.368709f8, 72888.72f0): terms of
±2.41e-23 cancel to 5.13e-39 and 7.94e-39 (κ_sum 9.4e15 and 6.1e15), below floatmin(Float32);
the output at both, 2.057e-38, is what the Float64 sum gives as well.

## Entries not determined by Float32 inputs

Sources: `PureXC/test/scans/point_float32_order.jl` and `PureXC/test/scans/xc_float32_order.jl`
(the column "raw κ_in ≥ 1/eps"). Polarized `pbe_c` depends on σ only through
σ_tot = σαα + 2σαβ + σββ. Where σαβ < 0 the total can cancel: at σαβ = −√σαα·√σββ with
σαα = σββ it is 0, and one ulp of σαβ moves it by two ulps of σαβ, which changes the exact entry
by O(1). The condition of such an entry in σαα, σαβ and σββ as given is then far above
1/eps(Float32) (4.1e37 for `e` at ((4.456255e-12, 4.456255e-12), (5.41132e9, −5.41132e9,
5.41132e9))). No evaluation precision changes that: it says the entry is fixed by the caller's σ,
not that the evaluation loses accuracy. A `Float32` evaluation forms σ_tot in `Float32` as
(σαα + 2σαβ) + σββ, or as (σαα + σαβ) + (σαβ + σββ) where 2σαβ overflows (from |σαβ| = 2^127),
so that it overflows only where σ_tot does, and where that sum is exact (it is at the points
above, by Sterbenz's lemma) the error of the entry is bounded through its
condition in (n_α, n_β, σ_tot), 1.3 at that point, where its measured error is 0.64 eps(Float32).
The domain limit t²_max applies to t² of that σ_tot: near σαβ = −√σαα·√σββ the t² of the
components can each be far above t²_max while t² of their total is on either side of it, and the
signed sum of the components' t² cancels to rounding, so it does not decide. The number of entries whose condition in the inputs as given
is at least 1/eps(Float32), which the measurement of `_float32_max_order` reports but does not
gate (polarized points with σαβ = ½√σαα·√σββ, +c or both, 0, −c and −prevfloat(c), c = √σαα·√σββ
rounded):

| scan | order 0 | order 1 | order 2 | order 3 | order 4 |
|---|---|---|---|---|---|
| `pbe_c`, `point_float32_order.jl` (63277 points at orders 0 to 3, 113034 at order 4) | 303 | 1850 | 6412 | 14914 | 33771 |
| `pbe`, polarized, `xc_float32_order.jl` (313621 points) | 2010 | 14151 | 51665 | 120898 | |

`lyp_c` forms c_αα·σαα + c_αβ·σαβ + c_ββ·σββ, so its σ terms are not one variable; over the
same points none of its entries has a condition of 1/eps(Float32) in the inputs.

## Bounds of the main suite

The main suite compares every functional with its exact BigFloat function at orders 0 to 10, at
sweeps of densities, spin splits and reduced gradients up to the domain limits. The bounds are in
eps of the result type: for the LDA relative to the largest entry of each output, for the PBE
functionals per entry against the scale of its order. Where a row lists a measurement, it is the
largest error that `PureXC/test/scans/point_bounds.jl` measures over every point it covers. The
PBE bounds above order 3 are about 10 times that measurement; the LDA bound at orders 4 to 10 is
about 17 times its largest measurement.

LDA (source: `point_bound` in `PureXC/test/lda_tests.jl`):

| case | bound | measured |
|---|---|---|
| orders 0 to 3 | 2100 | rounding bound, not a measurement |
| orders 4 to 10 | 1000 | at most 12.5, 15.6, 15.6, 43.5, 43.5, 58.6, 58.6 at orders 4 to 10 |
| Float32 above `_float32_max_order` (PW92, orders 3 to 10) | 5 | at most 0.49 |

PBE (source: `point_bound` in `PureXC/test/pbe_tests.jl`):

| case | bound | measured |
|---|---|---|
| orders 0 to 3 | 760 (`pbe_x`), 7800 (`pbe_c`) | rounding bound, not a measurement |
| orders 4 to 7 | 300 | at most 29.9 (polarized `pbe_x`, order 6; `pbe_c` 20.5) |
| orders 8 to 10 | 700 | at most 69.8 (restricted `pbe_c`, order 10; `pbe_x` 40.2) |
| Float32 above `_float32_max_order` (orders 4 to 10) | 5 | at most 0.50 (polarized `pbe_c`, order 4; `pbe_x` 0.47) |

1 ± ζ is formed from the channel densities, as 2n_α/n and 2n_β/n, so the bounds hold near full
polarization without a conditioning term.

## Speed against Libxc

Source: `PureXC/bench/results/libxc_speed_mac.json`, written by `PureXC/bench/libxc_speed.jl`.
Apple M6, Julia 1.13.4, Libxc 7.0.0 through Libxc.jl 0.3.27, one thread in each arm, 10^6 points
drawn from the above points of the oracle grid, PureXC at commit 532a2e4. Each of 7 rounds runs
one child process per arm, in alternating order, and reports the median of three samples per cell;
a fixed calibration loop discards rounds in which the children ran at different speeds (none was
discarded). A cell computes every order from 0 to k into preallocated outputs, and the PureXC arm
includes its input check.

Speed-up is the Libxc time over the PureXC time, so above 1 means PureXC is faster: the median and
[min, max] over the rounds. The `Float32` column divides Libxc's `Float64` time on the same points
(Libxc runs in `Float64` only) by PureXC's `Float32` time. The gate is on the `Float64` cells: the
minimum speed-up of each must be above 1.

| functional | spin | k | Float64 | Float32 |
|---|---|---|---|---|
| `lda_x` | restricted | 0 | 1.44 [1.44, 1.44] | 3.59 [3.58, 3.59] |
| | | 1 | 1.46 [1.46, 1.46] | 3.47 [3.46, 3.48] |
| | | 2 | 1.44 [1.43, 1.44] | 3.37 [3.37, 3.38] |
| | polarized | 0 | 2.47 [2.47, 2.48] | 5.51 [5.51, 5.56] |
| | | 1 | 2.82 [2.82, 2.84] | 6.38 [6.32, 6.39] |
| | | 2 | 4.29 [4.27, 4.30] | 9.86 [9.84, 9.89] |
| `lda_c_pw` | restricted | 0 | 9.90 [9.88, 9.94] | 26.27 [26.10, 27.34] |
| | | 1 | 7.26 [7.15, 7.28] | 18.93 [18.76, 19.11] |
| | | 2 | 6.65 [6.60, 6.68] | 16.36 [16.13, 16.47] |
| | polarized | 0 | 4.41 [4.40, 4.46] | 10.43 [10.38, 10.45] |
| | | 1 | 3.87 [3.85, 3.89] | 8.96 [8.93, 8.97] |
| | | 2 | 3.85 [3.83, 3.87] | 8.91 [8.87, 8.92] |
| `lda_c_pw_mod` | restricted | 0 | 9.98 [9.92, 10.03] | 26.25 [26.16, 26.98] |
| | | 1 | 7.26 [7.24, 7.41] | 18.96 [18.94, 19.56] |
| | | 2 | 6.61 [6.61, 6.64] | 16.41 [16.30, 16.51] |
| | polarized | 0 | 4.45 [4.39, 4.46] | 10.49 [10.42, 10.55] |
| | | 1 | 3.84 [3.82, 3.86] | 9.02 [8.93, 9.04] |
| | | 2 | 3.85 [3.83, 3.86] | 8.90 [8.82, 8.95] |
| `pbe_x` | restricted | 0 | 1.40 [1.39, 1.41] | 3.42 [3.39, 3.43] |
| | | 1 | 1.15 [1.15, 1.15] | 2.68 [2.66, 2.70] |
| | | 2 | 1.05 [1.05, 1.05] | 2.39 [2.36, 2.40] |
| | polarized | 0 | 1.53 [1.50, 1.54] | 3.55 [3.51, 3.57] |
| | | 1 | 1.40 [1.39, 1.40] | 3.16 [3.15, 3.18] |
| | | 2 | 1.11 [1.09, 1.11] | 1.32 [1.31, 1.32] |
| `pbe_c` | restricted | 0 | 2.04 [2.01, 2.06] | 5.18 [5.15, 5.26] |
| | | 1 | 1.46 [1.46, 1.50] | 3.84 [3.79, 3.86] |
| | | 2 | 1.58 [1.57, 1.59] | 3.74 [3.72, 3.76] |
| | polarized | 0 | 1.43 [1.42, 1.43] | 3.64 [3.61, 3.64] |
| | | 1 | 1.39 [1.38, 1.39] | 3.30 [3.28, 3.31] |
| | | 2 | 1.85 [1.85, 1.87] | 4.14 [4.13, 4.18] |
| `pbe` | restricted | 0 | 1.83 [1.81, 1.86] | 5.37 [5.36, 5.41] |
| | | 1 | 1.49 [1.48, 1.50] | 3.67 [3.65, 3.68] |
| | | 2 | 1.60 [1.59, 1.60] | 1.63 [1.62, 1.63] |
| | polarized | 0 | 1.56 [1.56, 1.57] | 3.82 [3.81, 3.85] |
| | | 1 | 1.49 [1.49, 1.49] | 3.47 [3.46, 3.48] |
| | | 2 | 1.17 [1.17, 1.18] | 1.21 [1.21, 1.22] |

Known bias: Libxc evaluates `pbe` as `gga_x_pbe` and `gga_c_pbe` into separate outputs and does
not sum them, while PureXC returns the sum, so the Libxc arm of the `pbe` cells does less work
than the PureXC arm. How much this changes the `pbe` speed-ups is not measured. The times are
those of one machine; other machines have not been measured.
