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
sweeps of densities, spin splits and reduced gradients up to the domain limits (orders 4 to 10 in
the items tagged `:sweep`, which run with `PUREXC_SWEEP=1`, as in CI). The bounds are in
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

## Speed against Libxc and rustxc

The plots compare PureXC with Libxc and with rustxc on an x86 machine (blue circles) and on Apple
silicon (orange diamonds). Each dot is one cell: one spin case, one precision and one derivative
order of the functional; the bar spans the cells and the black tick is their median. A speed-up is
the reference's time divided by PureXC's on the same machine, so above 1 means PureXC is faster.

![PureXC speed-up against Libxc on x86 and Apple silicon](assets/purexc_speed_libxc.svg)

![PureXC speed-up against rustxc on x86](assets/purexc_speed_rustxc.svg)

A speed-up compares two codes on one machine, not the two machines. The third plot does that:
PureXC's own time per point in `Float64`. PureXC runs faster on Apple silicon in every `Float64` cell
measured on both machines, while its speed-up there is lower, because Libxc gains more from that
machine than PureXC does (`lda_x`, restricted, order 0: Libxc 18.2 ns per point on x86 and 2.0 ns
on Apple silicon, PureXC 2.6 and 1.4 ns). The cause of Libxc's gap between the two machines has
not been measured. The two records do not state the CPU clock of each run, so these absolute
times compare the machines as they ran, not at a fixed clock.

![PureXC time per point on x86 and Apple silicon](assets/purexc_time_per_point.svg)

The plots are made from the result files by `PureXC/bench/figures/speed_plot.jl` and
`speed_svg_files.jl`; `speed_table.jl` prints the tables.

### x86 (AMD Ryzen AI 7 350, Linux)

Source: `PureXC/bench/results/libxc_speed_linux.json`, written by `PureXC/bench/libxc_speed.jl`
through `PureXC/bench/remote_speed.sh`. AMD Ryzen AI 7 350 (x86-64, Linux), Julia 1.13.4, Libxc
7.0.0 through Libxc.jl 0.3.27, rustxc through Libxc's public C functions, one thread in each arm,
10^6 points drawn from the above points of the oracle grid, PureXC at commit 37d3fed, rustxc at
commit 03d7ff0. Each of 7 rounds runs one child process per arm, in rotating order, and reports
the median of three samples per cell; a round starts only when the host's 1-minute load is at
most 4, and a fixed calibration loop discards rounds in which the children ran at different
speeds (none was discarded). A cell computes every order from 0 to k into preallocated outputs,
and the PureXC arm includes its input check. A reference evaluates `pbe` and `b3lyp` as their
component functionals with PureXC's `Float64` weights, the weighted sum included, and `b3lyp`
also as `hyb_gga_xc_b3lyp`; the faster form is its time. rustxc has no call that returns orders 0
to 2 together, so its order-2 cells call `exc_vxc` and then `fxc`.

Speed-up is a reference's time over the PureXC time, so above 1 means PureXC is faster: the median
and [min, max] over the rounds. The `Float32` columns divide the reference's `Float64` time on the
same points (Libxc and rustxc run in `Float64` only) by PureXC's `Float32` time. The gate is on
every cell: the minimum speed-up must be at least 2 against Libxc and at least 1.05 against rustxc.

| functional | spin | k | Float64 vs Libxc | Float64 vs rustxc | Float32 vs Libxc | Float32 vs rustxc |
|---|---|---|---|---|---|---|
| `lda_x` | restricted | 0 | 7.06 [6.92, 7.21] | 30.78 [30.57, 32.36] | 18.06 [17.56, 25.35] | 79.80 [78.56, 81.43] |
|  |  | 1 | 9.91 [9.76, 13.06] | 22.51 [22.35, 22.95] | 23.91 [23.52, 29.29] | 54.28 [53.89, 54.60] |
|  |  | 2 | 9.23 [8.91, 12.13] | 34.04 [33.32, 34.72] | 22.89 [21.83, 24.01] | 82.62 [81.39, 84.34] |
|  | polarized | 0 | 13.54 [13.03, 14.85] | 30.57 [29.63, 30.90] | 32.23 [28.99, 32.84] | 73.24 [65.84, 73.80] |
|  |  | 1 | 13.23 [13.11, 13.38] | 43.53 [43.32, 44.10] | 30.25 [28.89, 31.16] | 100.93 [96.55, 103.05] |
|  |  | 2 | 15.15 [14.93, 15.45] | 49.20 [48.35, 49.92] | 34.40 [29.47, 34.76] | 111.63 [96.34, 113.15] |
| `lda_c_pw` | restricted | 0 | 22.58 [21.84, 22.95] | 11.75 [11.43, 11.81] | 57.89 [56.09, 58.47] | 29.90 [29.05, 30.35] |
|  |  | 1 | 18.01 [17.87, 18.41] | 8.62 [8.54, 8.82] | 44.95 [44.31, 45.32] | 21.51 [21.18, 21.65] |
|  |  | 2 | 17.35 [17.00, 17.45] | 27.33 [26.93, 27.38] | 17.25 [16.92, 17.36] | 27.31 [26.45, 28.30] |
|  | polarized | 0 | 12.16 [11.53, 12.34] | 12.70 [12.06, 13.17] | 28.04 [27.62, 28.22] | 28.26 [27.96, 28.38] |
|  |  | 1 | 8.64 [8.35, 8.74] | 10.77 [10.47, 10.85] | 20.67 [20.12, 21.04] | 25.01 [24.19, 25.35] |
|  |  | 2 | 7.28 [7.07, 7.34] | 24.68 [24.21, 24.84] | 7.13 [7.08, 7.17] | 24.11 [23.99, 24.39] |
| `lda_c_pw_mod` | restricted | 0 | 22.62 [22.15, 22.77] | 11.69 [11.42, 11.84] | 57.75 [57.33, 58.27] | 30.03 [29.74, 30.39] |
|  |  | 1 | 18.13 [17.89, 18.32] | 8.67 [8.55, 8.74] | 44.84 [43.25, 45.12] | 21.48 [20.60, 21.56] |
|  |  | 2 | 17.23 [16.99, 17.37] | 27.15 [26.87, 27.45] | 17.24 [16.95, 17.41] | 27.20 [26.50, 27.25] |
|  | polarized | 0 | 12.14 [11.35, 12.24] | 12.77 [11.97, 12.87] | 28.19 [27.84, 28.87] | 28.32 [28.09, 28.69] |
|  |  | 1 | 8.59 [8.47, 8.74] | 10.65 [10.50, 10.98] | 20.75 [20.45, 21.23] | 25.07 [24.66, 25.38] |
|  |  | 2 | 7.27 [7.21, 7.30] | 24.87 [24.54, 24.92] | 7.16 [7.10, 7.31] | 24.23 [24.10, 24.47] |
| `lda_c_vwn` | restricted | 0 | 5.16 [5.09, 5.24] | 5.46 [5.41, 5.47] | 12.95 [12.86, 13.29] | 13.77 [13.67, 13.80] |
|  |  | 1 | 5.46 [5.39, 5.48] | 4.84 [4.80, 4.86] | 14.29 [14.24, 14.39] | 12.77 [12.63, 12.84] |
|  |  | 2 | 7.70 [7.48, 7.77] | 9.80 [9.52, 9.86] | 19.41 [19.13, 19.70] | 24.69 [24.51, 25.11] |
|  | polarized | 0 | 3.34 [3.29, 3.42] | 7.22 [7.11, 7.39] | 7.74 [5.31, 7.89] | 16.85 [11.50, 17.13] |
|  |  | 1 | 3.69 [3.67, 3.76] | 17.01 [16.65, 17.40] | 9.13 [9.05, 9.24] | 42.45 [42.07, 43.08] |
|  |  | 2 | 4.93 [4.85, 5.01] | 21.07 [20.68, 21.29] | 11.65 [11.58, 11.97] | 51.67 [50.29, 52.02] |
| `lda_c_vwn_rpa` | restricted | 0 | 5.05 [4.94, 5.09] | 5.01 [4.93, 5.04] | 12.85 [12.72, 13.25] | 12.77 [12.68, 12.82] |
|  |  | 1 | 5.96 [5.80, 5.99] | 4.58 [4.48, 4.67] | 14.99 [13.66, 15.27] | 11.52 [10.58, 11.71] |
|  |  | 2 | 8.43 [8.30, 8.58] | 9.17 [9.07, 9.31] | 20.83 [20.67, 21.04] | 22.81 [22.44, 23.14] |
|  | polarized | 0 | 3.73 [3.68, 3.80] | 11.15 [10.82, 11.29] | 9.04 [8.95, 9.19] | 27.22 [26.06, 27.71] |
|  |  | 1 | 4.17 [4.08, 4.20] | 26.68 [26.32, 27.37] | 10.25 [9.49, 10.55] | 66.35 [61.38, 67.62] |
|  |  | 2 | 4.98 [4.78, 5.10] | 33.03 [31.57, 34.04] | 11.99 [11.48, 12.11] | 80.60 [77.49, 81.81] |
| `pbe_x` | restricted | 0 | 4.28 [4.17, 4.31] | 22.23 [21.53, 22.72] | 10.65 [10.39, 11.24] | 55.09 [54.11, 56.63] |
|  |  | 1 | 3.42 [3.35, 3.48] | 13.26 [12.90, 13.31] | 7.37 [6.87, 7.62] | 28.69 [25.79, 29.33] |
|  |  | 2 | 4.17 [4.01, 4.19] | 24.90 [24.63, 25.00] | 8.86 [8.78, 9.12] | 53.89 [53.28, 54.73] |
|  | polarized | 0 | 7.80 [7.63, 7.87] | 20.61 [20.29, 20.82] | 16.88 [12.06, 17.35] | 44.47 [32.00, 45.25] |
|  |  | 1 | 6.27 [5.97, 8.18] | 14.38 [13.80, 14.61] | 11.76 [11.40, 12.01] | 27.35 [26.10, 27.83] |
|  |  | 2 | 5.88 [5.65, 6.02] | 23.15 [22.40, 23.47] | 11.54 [11.29, 11.84] | 46.26 [44.72, 46.74] |
| `pbe_c` | restricted | 0 | 5.45 [5.18, 5.51] | 5.82 [5.53, 5.85] | 14.00 [13.82, 14.05] | 14.94 [14.72, 15.23] |
|  |  | 1 | 5.36 [4.85, 5.44] | 5.19 [4.69, 5.22] | 13.38 [13.15, 13.49] | 12.92 [12.81, 13.09] |
|  |  | 2 | 5.00 [4.68, 5.03] | 9.58 [8.97, 9.83] | 5.24 [5.21, 5.25] | 10.05 [9.95, 10.10] |
|  | polarized | 0 | 4.67 [4.37, 4.76] | 10.20 [9.43, 10.57] | 11.02 [10.68, 11.14] | 23.97 [22.97, 24.13] |
|  |  | 1 | 4.47 [4.37, 4.54] | 9.47 [9.27, 9.65] | 11.14 [11.11, 11.29] | 23.55 [23.28, 24.04] |
|  |  | 2 | 4.93 [4.84, 4.99] | 15.20 [14.80, 15.43] | 5.27 [4.02, 5.31] | 16.18 [12.16, 16.39] |
| `pbe` | restricted | 0 | 5.38 [5.34, 5.44] | 9.45 [9.36, 9.69] | 14.55 [14.35, 14.66] | 25.61 [25.38, 26.10] |
|  |  | 1 | 5.32 [5.26, 5.39] | 7.79 [7.75, 7.91] | 5.53 [5.51, 5.61] | 8.14 [8.08, 8.25] |
|  |  | 2 | 4.87 [4.85, 4.95] | 13.47 [13.44, 13.71] | 5.04 [4.97, 5.15] | 13.82 [13.77, 13.89] |
|  | polarized | 0 | 5.86 [5.77, 5.90] | 13.65 [13.36, 13.93] | 13.97 [13.79, 14.11] | 32.55 [32.37, 32.79] |
|  |  | 1 | 5.28 [5.23, 5.32] | 11.43 [11.32, 11.55] | 5.85 [5.74, 5.98] | 12.64 [12.41, 12.80] |
|  |  | 2 | 5.43 [5.36, 5.48] | 17.72 [17.44, 17.85] | 5.83 [5.69, 5.95] | 19.02 [18.62, 19.17] |
| `b88_x` | restricted | 0 | 5.26 [5.20, 5.33] | 13.09 [12.95, 13.22] | 13.39 [13.30, 13.45] | 33.39 [33.10, 33.60] |
|  |  | 1 | 4.10 [4.07, 4.15] | 7.46 [7.42, 7.56] | 9.31 [9.19, 9.47] | 17.02 [16.65, 17.12] |
|  |  | 2 | 4.14 [4.10, 4.25] | 15.03 [14.74, 15.17] | 10.49 [10.46, 10.66] | 37.82 [37.39, 38.20] |
|  | polarized | 0 | 7.30 [6.42, 7.34] | 10.81 [9.57, 10.86] | 16.71 [16.50, 16.97] | 24.37 [24.06, 24.77] |
|  |  | 1 | 6.77 [6.54, 6.89] | 9.07 [8.74, 9.16] | 14.07 [11.22, 14.47] | 19.10 [14.88, 19.22] |
|  |  | 2 | 4.93 [4.84, 5.00] | 14.67 [14.45, 14.77] | 12.27 [12.14, 12.44] | 36.82 [36.43, 37.22] |
| `lyp_c` | restricted | 0 | 5.10 [4.87, 5.26] | 8.06 [7.66, 8.25] | 4.24 [4.11, 4.28] | 6.67 [6.54, 6.76] |
|  |  | 1 | 5.76 [5.26, 5.83] | 7.48 [6.90, 7.54] | 4.55 [4.47, 4.59] | 5.89 [5.79, 6.02] |
|  |  | 2 | 7.01 [6.91, 7.13] | 14.62 [14.43, 14.77] | 7.52 [7.43, 7.68] | 15.73 [15.48, 15.99] |
|  | polarized | 0 | 6.71 [6.58, 6.89] | 7.76 [7.52, 7.85] | 6.07 [5.83, 6.14] | 7.01 [6.78, 7.06] |
|  |  | 1 | 6.71 [6.63, 6.74] | 5.79 [5.76, 5.87] | 2.18 [2.14, 2.21] | 1.88 [1.86, 1.91] |
|  |  | 2 | 7.20 [7.14, 7.35] | 10.08 [10.01, 10.35] | 7.88 [7.59, 7.98] | 11.05 [10.68, 11.19] |
| `b3lyp` | restricted | 0 | 5.61 [5.36, 5.84] | 9.81 [9.45, 9.93] | 6.04 [5.99, 6.14] | 10.63 [10.58, 10.77] |
|  |  | 1 | 6.15 [5.06, 6.34] | 8.03 [6.73, 8.14] | 6.56 [6.48, 6.70] | 8.64 [8.52, 8.71] |
|  |  | 2 | 6.62 [6.55, 6.84] | 14.67 [14.62, 14.79] | 6.81 [6.77, 6.92] | 15.11 [15.04, 15.21] |
|  | polarized | 0 | 6.95 [6.91, 6.98] | 13.27 [13.16, 13.38] | 6.99 [6.95, 7.06] | 13.36 [13.11, 13.50] |
|  |  | 1 | 6.77 [6.73, 6.84] | 18.88 [18.73, 19.18] | 3.60 [3.59, 3.65] | 10.07 [9.99, 10.14] |
|  |  | 2 | 6.65 [6.57, 6.90] | 21.78 [21.56, 25.23] | 6.72 [6.65, 6.89] | 22.17 [22.00, 22.35] |

### Apple silicon (Apple M6, macOS)

Source: `PureXC/bench/results/libxc_speed_mac_532a2e4.json`, PureXC at commit 532a2e4, Julia 1.13.4,
Libxc 7.0.0 through Libxc.jl, one thread in each arm, 10^6 points per cell, 7 rounds in rotating
order, the median of three samples per cell. This record is older than the x86 one: it covers the
six functionals PureXC had at that commit (no `lda_c_vwn`, `lda_c_vwn_rpa`, `b88_x`, `lyp_c` or
`b3lyp`), and Libxc only (no rustxc arm). The PureXC code has changed since. Each entry is the median
speed-up over the rounds; `res`/`pol` is the spin case, `F64`/`F32` the precision, `k` the order.

Against Libxc 7.0.0: lowest 1.05 (pbe_x, restricted, Float64, order 2).

| functional | res F64 k=0 | res F64 k=1 | res F64 k=2 | res F32 k=0 | res F32 k=1 | res F32 k=2 | pol F64 k=0 | pol F64 k=1 | pol F64 k=2 | pol F32 k=0 | pol F32 k=1 | pol F32 k=2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `lda_x` | 1.44 | 1.46 | 1.44 | 3.59 | 3.47 | 3.37 | 2.47 | 2.82 | 4.29 | 5.51 | 6.38 | 9.86 |
| `lda_c_pw` | 9.90 | 7.26 | 6.65 | 26.3 | 18.9 | 16.4 | 4.41 | 3.87 | 3.85 | 10.4 | 8.96 | 8.91 |
| `lda_c_pw_mod` | 9.98 | 7.26 | 6.61 | 26.3 | 19.0 | 16.4 | 4.45 | 3.84 | 3.85 | 10.5 | 9.02 | 8.90 |
| `pbe_x` | 1.40 | 1.15 | 1.05 | 3.42 | 2.68 | 2.39 | 1.53 | 1.40 | 1.11 | 3.55 | 3.16 | 1.32 |
| `pbe_c` | 2.04 | 1.46 | 1.58 | 5.18 | 3.84 | 3.74 | 1.43 | 1.39 | 1.85 | 3.64 | 3.30 | 4.14 |
| `pbe` | 1.83 | 1.49 | 1.60 | 5.37 | 3.67 | 1.63 | 1.56 | 1.49 | 1.17 | 3.82 | 3.47 | 1.21 |

