# Accuracy and speed

PureXC agrees with Libxc 7.0.0 to six significant digits and is faster than Libxc and rustxc in
every case measured. Every number here comes from a test or benchmark record in the repository,
named in each section. Terms such as `Float64`, entry and derivative order are in the
[Glossary](glossary.md).

## Test points

The tests evaluate each functional on a grid (`PureXC/test/libxc/grid.jl`):

- total density ρ: 131 values, logarithmically spaced from 1e-10 to 1e3;
- reduced gradient s: 0, and 41 values logarithmically spaced from 1e-3 to 10;
- spin polarization ζ: −1, −(1 − ε), −0.6, 0, 0.25, 0.95, 1 − ε and 1, with ε ≈ 2.2e-16
  (`eps` of `Float64`).

At a spin-polarized GGA point both spin channels have the same s and parallel gradients. The
comparisons use the points above the functional's [thresholds](thresholds.md).

## Float64 against Libxc

PureXC agrees with Libxc 7.0.0 to a relative error of at most 1e-6 at orders 0 to 2 (energy,
potential, kernel), for every entry at every test point. Source:
`PureXC/test/libxc/runtests.jl`, run by hand, not in continuous integration.

Without Libxc, the main test suite compares each of these functionals with its exact value, the same formula evaluated with
256-bit numbers, at orders 0 to 4: see "Higher orders".

## Float32

In `Float32`, PureXC's error is within a fixed multiple of `Float32` rounding at orders 0 to 2.
Source: `PureXC/test/libxc/runtests.jl`.

Libxc computes in `Float64` only, so the reference is the exact value of the functional with its
parameters rounded to `Float32`. The multiple is set per functional and spin case, for example
33 for restricted `lda_x` and 4.7e4 for restricted `pbe`, and grows where the formula itself
loses digits. An infinite result is accepted only where the exact value exceeds the largest
`Float32` number, with the same sign. The multiples and the largest values measured are the
constant `C_32` in that file.

## Per functional

The largest values measured over the test points at orders 0 to 2, per functional and spin case, from the
constants `C_32` and `KNOWN` of `PureXC/test/libxc/runtests.jl`. "Float32" is the largest error in `Float32`
rounding units, allowing for how strongly the entry depends on its inputs; "known" the number of known differences
(next section). The test allows about 10 times the value measured or more, for polarized `pbe_x` 5.3 times. The accuracy in
`Float64` against 256 bits is under "Higher orders". `b2plyp`, `dsd_pbep86` and
`mpw2plyp`, which Libxc does not have, are compared with the sum of Libxc's component
functionals weighted by PureXC's `Float64` weights.

| functional | Float32, res | Float32, pol | known, pol |
|---|---|---|---|
| `lda_x` | 2.452 | 3.409 | 42 |
| `lda_c_pw` | 2.93 | 10.38 | 64 |
| `lda_c_pw_mod` | 3.348 | 6.392 | 64 |
| `lda_c_vwn` | 4.06 | 23.24 | 64 |
| `lda_c_vwn_rpa` | 3.596 | 41.34 | 64 |
| `lda_c_pz` | 4.713 | 26.52 | 64 |
| `pbe_x` | 103.4 | 301.7 | 1630 |
| `pbe_c` | 11.7 | 27.74 | 198 |
| `pbe` | 0.4971 | 0.4981 | 1314 |
| `b88_x` | 21.81 | 88.08 | 1748 |
| `mpw91_x` | 40.62 | 55.44 | 0 |
| `lyp_c` | 16.2 | 84.31 | 2059 or 2060 |
| `p86_c` | 223.8 | 108.6 | 244 |
| `b3lyp` | 27.24 | 74.06 | 332 |
| `b2plyp` | 50.88 | 50.88 | 902 |
| `dsd_pbep86` | 87.33 | 518.4 | 306 |
| `mpw2plyp` | 40.6 | 126.9 | 0 |
| `tpss_x` | 0.4992 | 0.4992 | 4420 |
| `tpss_c` | 0.4993 | 0.4998 | 14175 |
| `tpss` | 0.4986 | 0.4996 | 32207 |

The TPSS functionals are meta-GGAs: the grid adds twelve values of α = (τ − τ^W)/τ^unif to each
point, and the comparison with Libxc covers orders 0 to 2. Their `Float32` values are at most
0.4998 because every TPSS term is evaluated in `Float32` at order 0 and in `Float64`, rounded
once, above it (see [Evaluation](evaluation.md)). The tests prove
derivative orders 0 to 4 only; higher orders come from the same automatic differentiation code
but are not tested.

The SCAN functionals are meta-GGAs on the same grid as TPSS and are compared at orders 0 to 2. The
largest relative errors of `vtau` of `scan_x` in `Float64` against 256 bits, 4e-10 restricted and 5e-10 polarized, are at the uniform gas, as for
`tpss_x`: there half an ulp of an input changes the exact value by 2e-10.
Against Libxc, the largest |PureXC − Libxc| over every entry and point above the thresholds, as a
fraction of the 1e-6 bound (the test requires at most 1), measured on the GitHub Actions runner:

| functional | Float64, res | Float64, pol | Float32, res | Float32, pol | known, pol | switch, res | switch, pol |
|---|---|---|---|---|---|---|---|
| `scan_x` | 0.00086 | 0.976 | 7.73e4 | 8346 | 2990 | 0 | 0 |
| `scan_c` | 0.0034 | 0.976 | 0.497 | 0.499 | 11362 | 5371 | 24426 |
| `scan` | 0.174 | 0.9935 | 0.498 | 0.4997 | 17916 | 0 | 24426 |

The `Float32` columns are the `C_32` bounds of the Libxc test, as in the table above. `scan_c` is
evaluated in `Float64` at every order and rounded once, so its values are at most 0.50; `scan_x`
is evaluated in `Float32` at orders 0 and 1 and its largest values are at order 1 (its `vtau` on the
restricted grid, its `vsigma` on the polarized grid). The known differences (`known`, the count of
polarized entries where Libxc's error exceeds the bound and PureXC is compared with the exact
value instead) and the switch points are explained next.

The spin-restricted cases have no known differences, except for the TPSS rules below. The count of `lyp_c` is 2059 on Apple
silicon and 2060 on x86 Linux: the two Libxc builds differ at a few points.

## Known differences

At some spin-polarized points near full polarization Libxc's own error against the exact value
exceeds 1e-6. These points are excluded from the comparisons with Libxc above, compared with the
exact value instead (PureXC is within 1.3e-10 of it there) and counted in the constant `KNOWN`
of `PureXC/test/libxc/runtests.jl`. Spin-restricted calculations have none.

For the functionals and fields listed in the constant `ROUTED` of that file (among them every field of
`lda_c_pz`, `p86_c`, `mpw91_x` and the double hybrids), an entry whose exact value is below 1e-7
of the largest entry of its field at that point is compared with the exact value instead of
Libxc, and so is `v2sigma2` of `mpw91_x` at very small reduced gradient, where Libxc departs
from the formula (see [Two-room process](process.md)). A composite inherits the treatment of
its terms.

A factor (1 ± ζ)^p is replaced by a constant when 1 ± ζ is below the threshold ε_ζ. PureXC
decides on 1 ± ζ formed from the spin densities, Libxc on the rounded ζ, and near full
polarization the two can decide differently over a band, not only within a rounding of ε_ζ.
For PZ81 and P86 the specifications measure the band as 1 ± ζ from 0.45 ε_ζ to (1 + 1e-3) ε_ζ,
and, where a channel is raised to the density threshold, total densities from
2n_thr/ε_ζ·(1 − 1e-3) (about 9.0) to 20. The full-grid comparison has no point in the band;
the points with 1 ± ζ exactly at ε_ζ are compared with the exact value and counted
(`TIE_COUNT`). The sample comparisons of `lda_c_pz`, `p86_c` and `dsd_pbep86` (every eighth point of the
grid with points near full polarization added) have 6, 180 and 180 polarized points in the band, compared entry by
entry with the exact value within 1e-6 (`SAMPLE_BAND`).

TPSS correlation near full polarization. Where a spin channel is nearly empty, the exact
derivative of the TPSS correlation with respect to that channel's density is infinite: the factor
(1 − ζ)^(2/3) of PBE correlation contributes a term in n_σ^(−1/3). PureXC replaces only the
factors (1 ± ζ)^p below ε_ζ, so its value equals the finite part of the exact derivative: for
example vrho_β = −0.3486 at n_α = 20, n_β = 1e-15, where the exact value is
0.0012373·n_β^(−1/3) − 0.3486, measured over twelve decades of n_β
(`PureXC/test/scans/tpss_c_rule7_switch.jl`). The TPSS paper (Tao, Perdew, Staroverov and
Scuseria, Phys. Rev. Lett. 91, 146401, 2003) uses standard PBE correlation and sets no cutoff.
Libxc 7.0.0 (`mgga_c_tpss`) switches at n_α = 16 instead, and past that point its outputs are not
the derivatives of one energy: `vtau` of the empty channel is exactly 0 while the other channel's
is not, although TPSS depends only on τ↑ + τ↓, and `vsigma` differs between the channels where
the energy is symmetric in them. Points where Libxc's error exceeds 1e-6 are compared with the
exact value, not with Libxc, and counted with the known differences (`KNOWN`, and `SAMPLE_KNOWN`
for the sample comparison of `tpss_c`).

Rule 8 of `tpss_c` (ε_σ at ζ = 1 exactly) differs from Libxc at every point. The points where
Libxc's error against the exact value exceeds 1e-6 but Libxc agrees with the exact function
evaluated with Libxc's ε_σ are compared with the exact value and counted (`RULE8`): 2 restricted points of `tpss_c` (Libxc's largest relative error
3.9e-6) and 120 polarized ones (2.96e-4), 124 polarized for `tpss` (2.9e-4). The polarized points
within rounding of the ζ switch of rule 7 are tie points, compared with the exact value within
1e-6 (21168 for `tpss_c` and for `tpss`).

SCAN near α = 1 and at empty spin channels. PureXC cuts the switching function of both SCAN
functionals off where its exponent exceeds 200 (85 in `Float32`); Libxc cuts it off at machine
epsilon. Points in the band between the two cutoffs where Libxc's error exceeds 1e-6 are compared
with the exact value and counted apart from the known differences (`SWITCH`, in the table above).
`scan_c` also differs from Libxc where the cap acts with σαβ ≠ 0 (PureXC rescales σαβ after the
cap) and where a spin channel is empty or nearly empty; the facts and the values are in
[Process](process.md), in the section on the specifications of `scan_x` and `scan_c`.

`scan_c` also differs from Libxc where a spin channel is empty or nearly empty, and where the cap
acts with σαβ ≠ 0. PureXC rescales σαβ with the capped σαα and σββ (rule 6 of [Thresholds and
domain](thresholds.md)); Libxc clamps it to ±(σ'αα + σ'ββ)/2, which differs from PureXC's value by
1.3e-3 in `zk` at the point of the specification's rule 5 and by 2.3e-2 where Libxc's clamp makes α
negative. Such points are known differences, checked against the exact value. For a weak channel
(n_β/n below about 1e-10, and every fully polarized point above n of about 1e-5), Libxc's
derivatives with respect to that channel are not those of one energy: its `vtau` of the empty
channel is exactly 0 while the other channel's is not, although the energy depends only on
τα + τβ, and its `v2rho2_ββ` is NaN at n_α = 100. PureXC's `vsigma` and `vtau` have the symmetry of the
energy exactly: vsigma_αβ is 2·vsigma_αα and 2·vsigma_ββ, and vtau_α equals vtau_β, at orders 1 to 3.
At the fully polarized points n_α = 10 and 100 (s = 0.3, α_α = 0.5) PureXC replaces the factors
of the empty channel below ε_ζ (rule 7), and its `vrho_β` and `v2rho2_ββ` are checked against central
differences of the exact energy in 512-bit arithmetic to 1e-6.

## Entries near their own zeros

Where an entry passes through zero, its relative error exceeds 1e-6 in a very narrow range
around the zero, because a normal rounding error is divided by a value near zero.

For spin-restricted `pbe_x` at orders 0 to 2, with x = μs²/κ, the table gives each zero x₀ and
the relative distance d, in x = x₀·(1 + d), at which the error exceeds 1e-6. It is the largest
error over densities from 1e-4 to 1e4 (`PureXC/test/scans/pbe_x_entry_zeros.jl`):

| entry | zero x₀ | above 1e-6 at | within 1e-6 at \|d\| |
|---|---|---|---|
| `v2rhosigma` | 1/3 | \|d\| ≤ 5e-10 | ≥ 1e-9 |
| `v2rho2` | 0.670747270924862 | \|d\| ≤ 1e-9 | ≥ 3e-9 |
| `v2rho2` | 8.46019630491423 | \|d\| ≤ 1e-9 | ≥ 3e-9 |

The error at d = ±1e-10 is about 1e-5 and at ±1e-11 about 1e-4. The zeros of the other
functionals and of higher orders have not been measured.

## Entries of a sum near its own zero

The same happens where the terms of a sum cancel. In `pbe`, the σ derivatives of exchange and
correlation nearly cancel at small reduced gradient. The 1e-6 bound holds wherever the terms
are less than 1e9 times larger than their sum.

Points with an entry beyond that ratio (`vsigma`, `v2rhosigma`, `v3rho2sigma`, `v4rho3sigma`),
from `PureXC/test/scans/per_entry_sweep.jl`:

| `pbe` | order 1 | order 2 | order 3 | order 4 |
|---|---|---|---|---|
| `Float64`, restricted | 40 | 40 | 40 | 40 |
| `Float64`, polarized | 66 | 74 | 74 | 74 |
| `Float32`, restricted | 0 | 2 | 2 | 2 |

The two `Float32` points are `v2rhosigma` at (ρ, σ) = (5.368709e8, 0) and
(5.368709e8, 72888.72). Terms of ±2.41e-23 cancel to 5.13e-39 and 7.94e-39, below the smallest
normal `Float32` number; PureXC returns 2.057e-38 at both, as the sum in `Float64` does.

## Entries not determined by Float32 inputs

For some `Float32` inputs the exact answer depends on the last digit of the input, so no
program can do better. Spin-polarized `pbe_c` depends on the gradients only through
σ_tot = σαα + 2σαβ + σββ. With antiparallel spin gradients σαβ is negative and σ_tot can cancel:
at σαβ = −√σαα·√σββ with σαα = σββ it is zero, and one rounding of σαβ changes the exact result
by an amount of order 1.

PureXC forms σ_tot in `Float32` so that it overflows only where σ_tot itself does, and applies
the upper gradient limit (see [thresholds](thresholds.md)) to σ_tot. Where the sum is exact the
error is small. At ρα = ρβ = 4.456255e-12, σαα = σββ = 5.41132e9, σαβ = −5.41132e9, a relative
change in the inputs as given is magnified 4.1e37 times in the energy, but a relative change in
(ρα, ρβ, σ_tot) only 1.3 times, and the measured error is 0.64 `Float32` rounding units.

Entries that the `Float32` inputs do not determine, counted but not held to a bound
(`PureXC/test/scans/point_float32_order.jl` and `xc_float32_order.jl`). The scans use σαβ at
½c, +c, 0, −c and just above −c, with c = √σαα·√σββ:

| scan | order 0 | order 1 | order 2 | order 3 | order 4 |
|---|---|---|---|---|---|
| `pbe_c` (63277 points; 113034 at order 4) | 303 | 1850 | 6412 | 14914 | 33771 |
| `pbe`, polarized (313621 points) | 2010 | 14151 | 51665 | 120898 | |

`lyp_c` uses σαα, σαβ and σββ separately, and none of its entries is affected at these points.

## The ends of the density range

`PureXC/gen/check_generated.jl` compares every generated functional with 256 bits at 54 points at the ends of the density
range (`EXTREME`): densities of 1e-10, 1e-3 and 1e3, reduced gradients s of 0, 1 and 10, slow and fast kinetic energy densities,
and polarizations of 0, 0.95 and 1. The entries of orders 0 to 2 that differ by more than 1e-6 of themselves are listed with
their size and cause in `PureXC/test/known_differences.toml`, as kind `extreme`. The formulas of the following do not
determine these entries in Float64:

- `wpbeh_x` and the functionals that contain it (`hse03_xc`, `hse06_xc`, `hse12_xc`, `hse12s_xc`, `lc_wpbe_xc`) jump at s = 1,
  where the published hole changes from s to a rescaled s: in `wpbeh_x` by 1e-4 of the energy and up to 3e-3 of a derivative. At s = 1
  the rounding of s decides the side. PureXC keeps the jump of the published formula.
- `br89_explicit_1_x` uses two published fits of the hole parameter, one for each sign of the curvature of the hole. They
  do not meet where the curvature is zero: the first derivatives jump by 1e-4 and the second by 7e-3 there.
- The derivatives of `tfvw_k` and `absp4_k` with respect to the density pass through zero (see "Entries near their own
  zeros"): rounding the inputs changes the exact entry by more than the entry. `mbeefvdw_x` has such a zero in `vrho` at s = 10.
- The σ derivatives of exchange and correlation of `cap0_xc` cancel at zero gradient by construction: the exact entry is zero up
  to the rounding of the parameters.

Two functionals lose digits at zero gradient although their formulas determine the entries: `am05_x`, whose forms without that
loss miss the speed target against Libxc, and `ol2_x`, whose energy has a term in √σ that does not depend on the density.

The TPSS-like correlations (`tpss_c`, `tpssloc_c`, `revtpss_c`, `tm_c`, `revtm_c`) take PBE correlation of each channel alone at
ζ = 1, where the published formula has (1 − ζ)^(2/3) = 0: PureXC uses that zero, while clipping 1 − ζ at ε_ζ gives 3.7e-11 instead
and changes the energy by about 1e-11 of itself.

## Potentials without an energy

The seven potentials that [`xc_potential!`](@ref) evaluates were compared with 256 bits at 500 points each, restricted and polarized, on
the same rounded inputs for PureXC, Libxc 7.0.0 and rustxc. The largest relative errors in `Float64`:

| Potential | PureXC | Libxc | rustxc |
|---|---|---|---|
| `tih_xc` | 2.3e-15 | 1.3e-15 | 1.3e-15 |
| `lb_x`, `lbm_x` | 6.4e-16 | 5.6e-16 | 1.5e-15 |
| `bj06_x`, `tb09_x`, restricted | 3.4e-13 | 9.1e-11 | 1.1e-12 |
| `bj06_x`, `tb09_x`, polarized | 1.1e-14 | 2.2e-11 | 4.7e-14 |
| `rpp09_x` | 4.6e-14 | 6.1e-12 | 5.2e-13 |
| `prhg07_prp10_2d_x`, restricted | 1.1e-12 | 196 | 3.7e-13 |
| `prhg07_prp10_2d_x`, polarized | 5.8e-13 | 432 | 5.6e-13 |

In `Float32` the largest error of PureXC is at most 0.49 `eps(Float32)` for all seven. The errors of 196 and 432 mean
that Libxc gives other values for `prhg07_prp10_2d_x`; the reason is not known.

## Higher orders

The main test suite compares every functional with the exact value at orders 0 to 4, over
densities, spin polarizations and reduced gradients up to the domain limits. Errors are in
rounding units (`eps`) of the number type: for the LDA relative to the largest entry of each
output, for PBE per entry against the scale of its order. "Measured" is the largest error found
by `PureXC/test/scans/point_bounds.jl`.

LDA (`PureXC/test/lda_tests.jl`):

| orders | allowed | measured |
|---|---|---|
| 0 to 3 | 2100 | a rounding bound, not a measurement |
| 4 | 1000 | at most 12.5 |
| `Float32`, PW92, 3 and 4 | 5 | at most 0.49 |

PBE (`PureXC/test/pbe_tests.jl`):

| orders | allowed | measured |
|---|---|---|
| 0 to 3 | 760 (`pbe_x`), 7800 (`pbe_c`) | rounding bounds; largest measured 37.2 and 29.6 |
| 4 | 300 | bound (c) |
| `Float32`, 4 | 5 | at most 0.50 (polarized `pbe_c`, order 4; `pbe_x` 0.47) |

The `Float32` rows are orders computed in `Float64` and rounded once (see
[Evaluation](evaluation.md)). The bounds also hold near full spin polarization.

`lda_c_pz` is held to the LDA bounds above (`PureXC/test/pz_tests.jl`). `p86_c`, `mpw91_x`,
`b2plyp`, `dsd_pbep86` and `mpw2plyp` are held per entry at orders 0 to 4, in `Float64` and
`Float32`: in `Float64` every entry within 1e-6 relative of its own exact value, in `Float32`
within a count of `Float32` rounding units set by the number of roundings and the condition of
the entry (the `PerEntry` module of `PureXC/test/per_entry_tests.jl`, used by `p86_tests.jl`,
`mpw91_tests.jl` and `double_hybrid_tests.jl`). An entry of a sum is held to 1e-6 where its
terms are less than 1e9 times larger than the sum (see "Entries of a sum near its own zero").

## Nonlocal correlation

The accuracy and speed of the grid evaluation of VV10 and vdW-DF1 are on the page [Nonlocal correlation](nlc.md); the 396 cases below are semilocal.

## Speed against Libxc and rustxc

In `Float64`, PureXC is 4.50 to 32.5 times faster than Libxc 7.0.0 and 3.48 to 236 times faster
than rustxc on the x86 computer, and 1.84 to 12.4 times faster than Libxc and 1.60 to 84.8 times
faster than rustxc on Apple silicon (the lowest and highest median speed-up over the 198 `Float64`
cases of 33 functionals on each computer).

A speed-up is the reference program's time divided by PureXC's time on the same computer; above
1 means PureXC is faster. In the plots, x86 is blue circles and Apple silicon orange diamonds.
Each dot is one case: a spin case, a number type (`Float64` or `Float32`) and a highest
derivative order (0, 1 or 2: energy, potential, kernel). The bar spans a functional's cases and
the black tick is their median.

![PureXC speed-up against Libxc on x86 and Apple silicon](assets/purexc_speed_libxc.svg)

![PureXC speed-up against rustxc on x86 and Apple silicon](assets/purexc_speed_rustxc.svg)

A speed-up compares two programs on one computer, not the two computers. The third plot
compares the computers: PureXC's own time per point in `Float64`. For restricted `lda_x` at
order 0, Libxc takes 15.2 ns per point on x86 and 2.5 ns on Apple silicon; PureXC takes 1.65 and
1.15 ns. The x86 computer runs with its clock held at 2000 MHz for the benchmark (below), which
accounts for its longer times than at its default clock; the cause of Libxc's gap between the
computers has not been measured. The Apple silicon record does not state a processor clock, so the
times compare the computers as they ran.

![PureXC time per point on x86 and Apple silicon](assets/purexc_time_per_point.svg)

The plots are made from the result files by `PureXC/bench/figures/speed_plot.jl` and
`speed_svg_files.jl`; `speed_table.jl` prints the full tables.

### Run the benchmark yourself

The benchmark needs Julia 1.13 and a clone of the repository; it installs Libxc 7.0.0 (through
Libxc.jl) in its own environment, `PureXC/bench`. From the root of the clone:

```sh
git clone https://github.com/el-oso/PureAtomistic.jl
cd PureAtomistic.jl
julia --project=PureXC/bench -e 'using Pkg; Pkg.instantiate()'
PUREXC_SPEED_OUT=my_speed.json julia --project=PureXC/bench PureXC/bench/libxc_speed.jl
julia --project=PureXC/bench PureXC/bench/figures/speed_table.jl my_speed.json "My computer" > my_speed.md
```

A full run times every functional, spin case, number type and order 0 to 2 at 10^6 points, in 9
rounds against Libxc and rustxc (3 rounds in the gate records below). These settings shorten it:

- `PUREXC_SPEED_ONLY=pbe_x,pbe_c` runs only the named functionals;
- `PUREXC_SPEED_POINTS=100000` takes fewer points per case;
- `PUREXC_SPEED_ROUNDS=4` keeps fewer rounds (a multiple of the number of programs timed).

The run checks itself before it starts and stops on any failure. A case marked FAIL in its output
is below this project's own target (at least 1.75 times Libxc), not an error of the run. Every program runs on one core
(`-t 1`, `OMP_NUM_THREADS=1`). For stable numbers, close other programs, keep the computer on
mains power and, on Linux, fix the processor clock; a round is run again
when the computer's swap use grew while it ran. To time rustxc as well, set
`PUREXC_RUSTXC_LIB` to the path of its shared library and `PUREXC_RUSTXC_COMMIT` to the commit
it was built from. The header of `PureXC/bench/libxc_speed.jl` lists every setting.

The reference Libxc is Libxc 7.0.0 built from the release tarball (sha256
`8d4e343041c9cd869833822f57744872076ae709a613c118d70605539fb13a77`) with CMake Release, C only,
`-O3 -march=native` (GCC) or `-O3 -mcpu=native` (Apple clang), `-DDISABLE_KXC=ON -DDISABLE_LXC=ON`
and, for CMake 4, `-DCMAKE_POLICY_VERSION_MINIMUM=3.5`, without fast-math. Set `PUREXC_LIBXC_LIB` to
its shared library and `PUREXC_LIBXC_BUILD` to a one-word label of the build to time it instead of Libxc.jl;
the version string of the loaded library and the label identify the Libxc of the reference-time
cache. Both reference libraries are opened with `RTLD_DEEPBIND` on Linux, so that their libm calls
resolve in their own dependencies and not in the libopenlibm that Julia has loaded.

The Libxc of the records below is built so on each computer: on Apple silicon with
`-O3 -mcpu=native`; on x86 with `-O3 -march=native` and linked to AMD AOCL-LibM 6.0.0, which was
built from source. rustxc (commit 03d7ff0) uses glibc's libm on x86. No build uses fast-math.

### How the times are measured

Each program evaluates 10^6 points of the test grid on one processor core. There are 3
rounds in the gate records; in each, the programs run in a different order and every
case is timed three times. The tables report the median speed-up over the rounds, and the targets are judged on it; the benchmark prints FAIL for a case whose median over the rounds is below a target, and the record keeps the minimum and maximum of every case. A case of order
k computes every order from 0 to k, and PureXC's time includes its input check. The time
of a few cases also depends on the position of the stack, which the calls above the evaluation set: of 273 cases of 91
functionals on the Apple M-series computer, 4 differ by more than 3 % (at most 10 %) between two neighboring positions.

- `Float32` speed-ups divide the reference's `Float64` time by PureXC's `Float32` time, since
  Libxc and rustxc compute in `Float64` only.
- For the composites `pbe`, `tpss`, `scan`, `b3lyp`, `b2plyp`, `dsd_pbep86`, `mpw2plyp`, `pbe_vdw` and `b88_vdw` the reference evaluates
  the component functionals and adds them with PureXC's weights, and also its own functional
  where it has one (`hyb_gga_xc_b3lyp`, for example); the faster counts.
- rustxc has no call that returns orders 0 to 2 together, so its order-2 cases call `exc_vxc`
  and then `fxc`.

### x86 (AMD Ryzen AI 7 350, Linux)

Source: `PureXC/bench/results/libxc_speed_linux.json`, written by `PureXC/bench/libxc_speed.jl`.
Julia 1.13.5, Libxc 7.0.0 built with `-O3 -march=native` and linked to AMD AOCL-LibM 6.0.0 (label
`7.0.0_O3_march=native_aocl-libm-6.0.0`), rustxc (commit 03d7ff0, glibc's libm) through Libxc's
public C functions. The record merges two runs (`PureXC/bench/merge_speed.jl`), and each cell carries its
own `purexc_commit`: 240 cells were timed at commit 8f390f9, and the 156 of the functionals whose code changed
after it at commit 185ef4c. The clock was held at 2000 MHz (`amd_pstate` passive, boost off) and
checked under load before and after each job: 1970 to 1987 MHz. The record's cells hold no clock (`null`). The reference times are
the stored ones of `PureXC/bench/results/reference_times_amd_ryzen_ai_7_350_w_radeon_860m.json`, taken at the same clock.
PureXC has 3 rounds for each case.

One process can run a case slower than others do, while its rounds agree with each other: in repeated runs of the same code, some processes were
5 to 20 % slower in one case. The cause is not known. In two such cases the clock, the load on the second hardware thread of the core, the
arrays and the position of the stack were excluded by measurement. A case is therefore timed a second time, in a new process, where its median lay
more than 5 % above its fastest sample or where it was more than 15 % slower than in the run before. The second time counts, whether it
is shorter or longer, and the record keeps the first as `first_purexc_s`. This was done for 5 of the 396 cases.

The targets are at least 1.75 against Libxc and at least 1.05 against rustxc in every case; all
396 cases (33 functionals, 2 spin cases, orders 0 to 2, `Float64` and `Float32`) meet them against
both references on the median and on the minimum over the rounds. The rustxc goal of 2.0 is
reported per case in the record. The lowest minima over the rounds are 4.43 (`Float64`) and
4.97 (`Float32`) against Libxc, and 3.41 and 4.76 against rustxc. The tables give the median
speed-up over the rounds of every case; `res` and `pol` are the spin-restricted and
spin-polarized cases and `k` the highest derivative order.

Against Libxc:

| functional | res F64 k=0 | res F64 k=1 | res F64 k=2 | res F32 k=0 | res F32 k=1 | res F32 k=2 | pol F64 k=0 | pol F64 k=1 | pol F64 k=2 | pol F32 k=0 | pol F32 k=1 | pol F32 k=2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `lda_x` | 9.11 | 7.16 | 12.4 | 18.5 | 14.9 | 26.5 | 14.7 | 12.9 | 22.3 | 29.1 | 24.9 | 47.6 |
| `lda_c_pw` | 29.7 | 22.0 | 32.5 | 73.5 | 50.6 | 32.0 | 14.8 | 10.4 | 12.4 | 35.1 | 23.8 | 12.4 |
| `lda_c_pw_mod` | 29.8 | 22.0 | 32.5 | 73.8 | 50.6 | 32.2 | 14.9 | 10.5 | 12.5 | 35.6 | 23.8 | 12.5 |
| `lda_c_vwn` | 12.1 | 11.1 | 20.1 | 30.0 | 27.3 | 49.9 | 5.95 | 6.16 | 11.6 | 14.4 | 14.8 | 26.9 |
| `lda_c_vwn_rpa` | 10.2 | 9.16 | 17.5 | 24.6 | 21.9 | 41.9 | 6.00 | 5.66 | 10.2 | 13.9 | 13.0 | 23.2 |
| `pbe_x` | 6.96 | 7.37 | 8.76 | 12.2 | 8.65 | 11.5 | 15.0 | 12.9 | 14.7 | 22.9 | 14.8 | 19.9 |
| `pbe_c` | 9.23 | 6.70 | 8.47 | 23.3 | 16.6 | 8.37 | 6.52 | 5.65 | 7.47 | 15.6 | 13.4 | 7.44 |
| `pbe` | 8.38 | 6.99 | 8.70 | 19.4 | 7.05 | 8.93 | 8.37 | 6.72 | 8.79 | 18.4 | 6.76 | 8.91 |
| `b88_x` | 6.71 | 4.50 | 5.99 | 16.9 | 9.73 | 14.7 | 9.20 | 6.50 | 7.48 | 22.2 | 14.0 | 18.0 |
| `lyp_c` | 7.80 | 7.55 | 11.7 | 6.69 | 7.57 | 11.4 | 9.08 | 6.72 | 10.0 | 12.3 | 8.71 | 10.2 |
| `b3lyp` | 9.16 | 6.91 | 11.6 | 16.0 | 12.4 | 10.9 | 8.51 | 6.81 | 9.79 | 15.9 | 11.2 | 10.3 |
| `b2plyp` | 7.37 | 5.86 | 8.14 | 11.2 | 8.74 | 7.82 | 9.70 | 7.10 | 9.21 | 16.3 | 10.4 | 9.66 |
| `lda_c_pz` | 11.6 | 9.11 | 15.7 | 28.3 | 22.2 | 35.1 | 9.35 | 5.99 | 7.53 | 21.0 | 12.9 | 15.8 |
| `p86_c` | 12.4 | 8.67 | 12.9 | 30.6 | 20.5 | 12.0 | 8.18 | 5.85 | 6.77 | 17.9 | 12.4 | 6.90 |
| `mpw91_x` | 8.40 | 7.90 | 11.0 | 21.1 | 19.5 | 10.6 | 8.29 | 7.27 | 10.4 | 21.7 | 18.9 | 11.2 |
| `dsd_pbep86` | 11.2 | 8.95 | 12.3 | 23.0 | 16.0 | 11.8 | 10.3 | 7.60 | 9.43 | 20.2 | 13.3 | 9.44 |
| `mpw2plyp` | 7.13 | 7.95 | 11.8 | 14.1 | 13.9 | 11.9 | 8.91 | 7.16 | 11.0 | 17.7 | 13.0 | 11.5 |
| `tpss_x` | 7.23 | 4.93 | 5.86 | 17.7 | 4.98 | 5.98 | 9.16 | 5.58 | 6.58 | 21.8 | 5.61 | 6.70 |
| `tpss_c` | 13.3 | 10.7 | 13.6 | 33.9 | 10.7 | 13.6 | 6.44 | 6.76 | 10.8 | 16.1 | 7.00 | 11.9 |
| `tpss` | 10.4 | 8.82 | 10.7 | 26.6 | 8.88 | 10.7 | 7.23 | 6.28 | 9.53 | 18.5 | 6.47 | 10.6 |
| `scan_x` | 8.81 | 7.61 | 12.1 | 22.7 | 18.5 | 11.7 | 8.58 | 7.64 | 11.3 | 20.5 | 18.0 | 11.8 |
| `scan_c` | 8.31 | 7.71 | 11.3 | 8.80 | 7.60 | 11.2 | 7.85 | 6.34 | 9.83 | 7.81 | 6.36 | 9.84 |
| `scan` | 8.63 | 7.58 | 11.2 | 8.53 | 7.55 | 11.0 | 8.10 | 6.95 | 10.9 | 8.17 | 6.75 | 11.0 |
| `m06l_x` | 9.19 | 6.81 | 10.9 | 19.3 | 14.3 | 10.9 | 12.6 | 8.20 | 12.7 | 26.9 | 18.4 | 13.4 |
| `m06l_c` | 12.2 | 8.41 | 12.2 | 12.6 | 8.70 | 12.2 | 8.04 | 7.70 | 13.5 | 9.64 | 6.16 | 12.7 |
| `m06l` | 11.8 | 8.24 | 12.2 | 12.0 | 8.29 | 12.2 | 10.3 | 8.05 | 13.3 | 10.3 | 8.02 | 14.1 |
| `m062x_x` | 9.45 | 8.09 | 14.9 | 19.9 | 7.92 | 14.5 | 13.2 | 9.72 | 16.7 | 27.5 | 10.00 | 18.5 |
| `m062x_c` | 12.2 | 8.36 | 12.2 | 12.5 | 8.61 | 12.2 | 7.91 | 6.01 | 13.4 | 9.64 | 7.85 | 12.7 |
| `m062x` | 12.1 | 8.73 | 13.6 | 12.4 | 8.78 | 13.7 | 10.4 | 8.28 | 14.6 | 10.2 | 8.30 | 15.3 |
| `wb97x_d` | 9.79 | 8.46 | 14.2 | 9.79 | 8.41 | 14.1 | 8.13 | 7.48 | 13.9 | 7.86 | 7.43 | 13.9 |
| `wb97m_v` | 9.40 | 7.80 | 12.5 | 9.25 | 7.82 | 12.4 | 7.13 | 6.76 | 12.6 | 7.27 | 6.56 | 12.5 |
| `pbe_vdw` | 20.5 | 16.2 | 20.1 | 43.3 | 15.7 | 19.3 | 14.1 | 10.5 | 13.5 | 29.1 | 10.7 | 13.9 |
| `b88_vdw` | 15.8 | 10.1 | 12.9 | 38.8 | 9.58 | 12.5 | 11.7 | 7.96 | 10.1 | 25.1 | 7.99 | 10.0 |

Against rustxc:

| functional | res F64 k=0 | res F64 k=1 | res F64 k=2 | res F32 k=0 | res F32 k=1 | res F32 k=2 | pol F64 k=0 | pol F64 k=1 | pol F64 k=2 | pol F32 k=0 | pol F32 k=1 | pol F32 k=2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `lda_x` | 9.24 | 5.83 | 9.46 | 18.5 | 12.1 | 20.2 | 9.22 | 11.4 | 11.3 | 18.3 | 22.4 | 24.6 |
| `lda_c_pw` | 16.5 | 11.0 | 19.9 | 40.8 | 25.3 | 19.7 | 10.3 | 6.76 | 11.8 | 24.4 | 15.4 | 11.7 |
| `lda_c_pw_mod` | 16.6 | 11.0 | 20.0 | 40.9 | 25.3 | 19.8 | 10.4 | 6.80 | 11.8 | 24.8 | 15.4 | 11.8 |
| `lda_c_vwn` | 10.4 | 8.14 | 12.7 | 25.9 | 20.2 | 31.6 | 6.59 | 14.9 | 16.1 | 16.1 | 36.2 | 37.7 |
| `lda_c_vwn_rpa` | 9.69 | 7.62 | 12.0 | 23.4 | 18.1 | 28.7 | 10.4 | 22.7 | 24.4 | 24.2 | 52.2 | 56.1 |
| `pbe_x` | 11.2 | 8.35 | 11.7 | 19.7 | 9.86 | 15.2 | 11.2 | 8.46 | 10.8 | 17.0 | 9.69 | 14.6 |
| `pbe_c` | 10.2 | 6.88 | 9.84 | 25.7 | 17.0 | 9.73 | 9.84 | 7.15 | 9.76 | 23.6 | 17.0 | 9.72 |
| `pbe` | 9.79 | 7.27 | 10.3 | 22.7 | 7.32 | 10.6 | 10.4 | 7.23 | 10.1 | 22.9 | 7.30 | 10.2 |
| `b88_x` | 6.54 | 3.81 | 5.48 | 16.4 | 8.22 | 13.4 | 5.46 | 3.48 | 5.04 | 13.1 | 7.48 | 12.1 |
| `lyp_c` | 10.4 | 9.15 | 14.9 | 8.97 | 9.17 | 14.4 | 10.1 | 6.43 | 10.3 | 13.6 | 8.29 | 10.4 |
| `b3lyp` | 9.40 | 6.42 | 10.5 | 16.4 | 11.5 | 9.86 | 9.01 | 10.8 | 11.8 | 16.8 | 17.9 | 12.4 |
| `b2plyp` | 8.18 | 6.01 | 8.87 | 12.4 | 8.93 | 8.51 | 7.85 | 5.26 | 7.95 | 13.1 | 7.69 | 8.36 |
| `lda_c_pz` | 12.9 | 7.46 | 27.5 | 31.2 | 18.2 | 61.4 | 12.1 | 18.2 | 93.4 | 27.4 | 40.2 | 201.9 |
| `p86_c` | 15.1 | 8.05 | 44.8 | 37.2 | 19.1 | 41.8 | 16.2 | 7.97 | 78.4 | 34.9 | 16.7 | 79.4 |
| `mpw91_x` | 7.29 | 4.86 | 25.4 | 18.3 | 12.0 | 24.5 | 5.78 | 4.67 | 57.6 | 15.2 | 12.2 | 62.3 |
| `dsd_pbep86` | 14.4 | 8.71 | 36.0 | 29.5 | 15.7 | 34.7 | 14.8 | 8.12 | 65.8 | 28.7 | 14.1 | 65.3 |
| `mpw2plyp` | 7.01 | 6.28 | 23.3 | 13.8 | 11.0 | 23.5 | 7.30 | 5.44 | 40.1 | 14.5 | 9.88 | 42.1 |
| `tpss_x` | 14.9 | 4.84 | 33.4 | 36.4 | 4.88 | 34.0 | 13.8 | 4.75 | 71.2 | 32.9 | 4.79 | 72.4 |
| `tpss_c` | 14.2 | 7.71 | 62.1 | 36.0 | 7.71 | 62.0 | 15.8 | 9.13 | 136.5 | 39.5 | 9.48 | 150.5 |
| `tpss` | 12.6 | 6.82 | 51.5 | 32.1 | 6.87 | 51.4 | 15.9 | 7.68 | 115.8 | 40.7 | 7.92 | 128.3 |
| `scan_x` | 14.5 | 8.13 | 78.5 | 37.6 | 19.8 | 75.8 | 12.8 | 7.55 | 147.5 | 30.7 | 17.7 | 153.3 |
| `scan_c` | 14.1 | 9.69 | 96.7 | 15.1 | 9.58 | 95.8 | 17.0 | 9.80 | 169.5 | 17.0 | 9.83 | 169.3 |
| `scan` | 14.5 | 8.98 | 85.7 | 14.4 | 9.00 | 84.2 | 15.2 | 8.95 | 166.7 | 15.4 | 8.74 | 168.4 |
| `m06l_x` | 23.7 | 7.79 | 69.7 | 49.7 | 16.4 | 69.6 | 20.9 | 8.29 | 154.4 | 44.8 | 18.6 | 163.6 |
| `m06l_c` | 21.6 | 9.70 | 84.4 | 22.3 | 10.0 | 84.3 | 24.1 | 13.2 | 232.2 | 28.9 | 10.5 | 217.0 |
| `m06l` | 22.5 | 9.45 | 81.7 | 22.8 | 9.51 | 81.5 | 26.8 | 11.8 | 207.3 | 26.8 | 11.8 | 219.5 |
| `m062x_x` | 26.5 | 9.71 | 110.0 | 56.4 | 9.65 | 107.7 | 23.6 | 10.8 | 233.8 | 50.5 | 11.1 | 258.4 |
| `m062x_c` | 21.1 | 9.67 | 84.2 | 21.7 | 9.94 | 84.2 | 23.9 | 10.4 | 228.9 | 28.9 | 13.4 | 217.0 |
| `m062x` | 23.6 | 10.1 | 95.0 | 24.1 | 10.2 | 95.2 | 27.1 | 12.7 | 235.8 | 27.1 | 12.7 | 246.1 |
| `wb97x_d` | 57.5 | 32.3 | 187.3 | 57.6 | 31.8 | 186.1 | 21.7 | 11.9 | 136.1 | 21.1 | 11.9 | 137.0 |
| `wb97m_v` | 44.0 | 22.1 | 214.2 | 43.0 | 22.1 | 209.7 | 22.0 | 11.7 | 220.1 | 22.3 | 11.3 | 219.0 |
| `pbe_vdw` | 14.4 | 10.0 | 15.3 | 30.5 | 9.62 | 14.6 | 10.1 | 6.92 | 11.8 | 20.7 | 7.00 | 12.2 |
| `b88_vdw` | 10.6 | 6.13 | 9.25 | 26.1 | 5.80 | 8.96 | 7.71 | 4.85 | 8.46 | 16.5 | 4.86 | 8.41 |

#### Generated functionals

Source: `PureXC/bench/results/generated_speed_linux.json`, 409 of the [generated functionals](generated.md), timed on the same computer
at the same clock with the same two reference libraries. A case has 10^5 points. PureXC has three rounds, of which the median counts, and
each reference its stored time. A reference's `Float64` time also serves the `Float32` case. A cell with its own `purexc_commit` was timed
again at that commit because its code had changed; the others are of commit 8f390f9.

Every case with a valid reference time meets the targets of 1.75 against Libxc and 1.05 against rustxc. Speed-up over the cases:

| family | functionals | Libxc lowest | Libxc median | rustxc lowest | rustxc median |
|---|---|---|---|---|---|
| LDA | 47 | 2.92 | 9.7 | 3.73 | 20 |
| GGA | 167 | 3.34 | 10.7 | 4.56 | 17.3 |
| meta-GGA | 115 | 2.05 | 10.3 | 2.30 | 20.1 |
| hybrids | 80 | 5.41 | 10.2 | 5.27 | 13.8 |

The lowest cases against Libxc are `hltapw_c` (polarized, order 2: 2.05 and 2.14), `th_x` (restricted, order 0: 2.66 and 2.71) and
`lda_2d_x` (restricted, order 1: 2.96 and 2.92); against rustxc `rlda_x` (polarized, order 1: 2.36 and 2.30).

- `prhg07_2d_x` has no speed-up against Libxc: Libxc writes a message for about every second point, and most of its time is that
  output.
- `csc_1d_c`, `mk00_x` and `mvsb_x` are not available in rustxc and are judged against Libxc alone.
- 74 cases of 55 functionals were timed a second time by the rule above.
- Load on the second hardware thread of the core changed the times little: over 13176 rounds, the median time of a round relative to
  the fastest of its case is 1.001 both where that thread was busy for less than 3 % and where it was busy for more than 50 %. Single rounds
  were up to 24 % slower.

### Apple silicon (Apple M6, macOS)

Source: `PureXC/bench/results/libxc_speed_mac.json`. Julia 1.13.5, Libxc 7.0.0 built with
`-O3 -mcpu=native` (label `7.0.0_O3_mcpu=native`), rustxc (commit 03d7ff0) through Libxc's public
C functions. The record merges two runs of the same commits as on x86, with 10^6 points for each case; no run on this computer records a processor clock.
The reference times are the stored ones of `PureXC/bench/results/reference_times_apple_m6.json`. PureXC has 3 rounds for each case and none was
discarded, with `PUREXC_SPEED_CAL_TOLERANCE=1.0,1.0` (the Apple
silicon computer's calibration spread is not a reason to discard a round).

All 396 cases meet the targets of at least 1.75 against Libxc and 1.05 against rustxc on the
minimum over the rounds. The lowest minima are 1.84 (`Float64`, `lda_x`, spin-restricted,
order 1) and 2.05 (`Float32`, `wb97m_v`, spin-polarized, order 0) against Libxc, and 1.59
(`Float64`, `lyp_c`, spin-restricted, order 0) and 1.51 (`Float32`, `lyp_c`, spin-restricted,
order 0) against rustxc. Median speed-up over the rounds:

Against Libxc:

| functional | res F64 k=0 | res F64 k=1 | res F64 k=2 | res F32 k=0 | res F32 k=1 | res F32 k=2 | pol F64 k=0 | pol F64 k=1 | pol F64 k=2 | pol F32 k=0 | pol F32 k=1 | pol F32 k=2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `lda_x` | 2.14 | 1.84 | 2.87 | 3.97 | 3.71 | 6.25 | 3.21 | 3.53 | 7.06 | 6.16 | 7.23 | 14.9 |
| `lda_c_pw` | 12.4 | 10.1 | 12.4 | 30.7 | 22.8 | 12.1 | 5.87 | 4.24 | 4.72 | 13.6 | 9.09 | 4.60 |
| `lda_c_pw_mod` | 12.4 | 10.1 | 12.4 | 30.6 | 22.9 | 12.1 | 5.84 | 4.25 | 4.70 | 13.7 | 9.05 | 4.60 |
| `lda_c_vwn` | 5.67 | 5.60 | 8.07 | 13.1 | 12.9 | 20.5 | 2.73 | 2.73 | 4.73 | 6.20 | 6.20 | 10.4 |
| `lda_c_vwn_rpa` | 2.76 | 3.51 | 5.88 | 6.37 | 7.91 | 13.9 | 1.87 | 2.00 | 3.07 | 4.10 | 4.21 | 7.05 |
| `pbe_x` | 2.96 | 2.78 | 2.76 | 5.04 | 3.34 | 4.13 | 2.99 | 3.25 | 4.10 | 5.13 | 3.90 | 5.59 |
| `pbe_c` | 3.32 | 2.78 | 2.73 | 8.30 | 6.30 | 2.68 | 2.45 | 2.00 | 2.91 | 6.11 | 4.61 | 2.92 |
| `pbe` | 3.45 | 2.92 | 2.87 | 7.81 | 2.97 | 3.13 | 2.59 | 2.41 | 3.14 | 6.33 | 2.25 | 3.22 |
| `b88_x` | 4.10 | 2.32 | 2.46 | 9.22 | 5.11 | 5.73 | 3.22 | 2.31 | 2.71 | 7.74 | 5.19 | 6.04 |
| `lyp_c` | 2.57 | 2.70 | 4.29 | 2.43 | 2.87 | 4.13 | 2.55 | 2.21 | 3.66 | 3.35 | 2.87 | 3.63 |
| `b3lyp` | 3.49 | 2.85 | 4.86 | 5.56 | 4.76 | 4.92 | 2.70 | 2.30 | 3.73 | 5.17 | 4.15 | 3.77 |
| `b2plyp` | 3.89 | 2.44 | 3.07 | 4.89 | 3.74 | 2.96 | 3.10 | 2.37 | 3.38 | 5.15 | 3.81 | 3.41 |
| `lda_c_pz` | 3.97 | 3.84 | 5.39 | 9.54 | 8.88 | 12.5 | 2.87 | 2.17 | 2.45 | 6.11 | 4.48 | 4.98 |
| `p86_c` | 4.07 | 3.59 | 4.36 | 10.7 | 7.73 | 4.23 | 2.51 | 1.94 | 2.43 | 6.01 | 4.19 | 2.38 |
| `mpw91_x` | 3.21 | 2.42 | 2.67 | 7.94 | 5.80 | 2.83 | 2.55 | 2.30 | 3.05 | 6.34 | 5.71 | 3.10 |
| `dsd_pbep86` | 3.80 | 3.46 | 4.11 | 8.75 | 6.32 | 4.05 | 2.69 | 2.22 | 3.22 | 6.16 | 4.36 | 3.09 |
| `mpw2plyp` | 3.24 | 2.47 | 3.19 | 5.45 | 4.29 | 3.45 | 2.44 | 2.25 | 3.64 | 5.20 | 3.94 | 3.69 |
| `tpss_x` | 3.43 | 2.27 | 2.72 | 7.04 | 2.26 | 2.71 | 3.26 | 2.41 | 3.11 | 7.32 | 2.46 | 2.47 |
| `tpss_c` | 5.77 | 4.49 | 4.98 | 14.0 | 4.39 | 4.66 | 2.94 | 2.55 | 4.15 | 7.41 | 2.60 | 4.11 |
| `tpss` | 5.04 | 3.85 | 4.21 | 12.6 | 3.71 | 4.31 | 3.07 | 2.59 | 3.84 | 7.43 | 2.50 | 3.97 |
| `scan_x` | 2.74 | 2.23 | 3.12 | 6.44 | 5.03 | 2.96 | 2.29 | 2.04 | 3.32 | 5.55 | 4.79 | 3.35 |
| `scan_c` | 4.10 | 3.60 | 3.36 | 4.10 | 3.47 | 3.67 | 3.10 | 2.38 | 3.46 | 3.17 | 2.44 | 3.38 |
| `scan` | 3.61 | 3.07 | 3.49 | 3.81 | 3.15 | 3.50 | 3.00 | 2.23 | 3.59 | 2.97 | 2.44 | 3.76 |
| `m06l_x` | 2.57 | 2.78 | 4.43 | 5.44 | 5.86 | 4.54 | 2.74 | 2.95 | 3.81 | 5.59 | 6.49 | 3.90 |
| `m06l_c` | 3.55 | 3.64 | 4.86 | 3.83 | 3.61 | 5.05 | 2.94 | 2.74 | 4.57 | 2.80 | 2.73 | 4.91 |
| `m06l` | 3.64 | 3.39 | 4.85 | 3.73 | 3.41 | 4.77 | 3.05 | 2.67 | 4.47 | 3.05 | 2.90 | 4.50 |
| `m062x_x` | 2.55 | 3.04 | 5.08 | 5.42 | 3.07 | 5.16 | 2.73 | 3.27 | 4.82 | 5.90 | 3.37 | 5.54 |
| `m062x_c` | 3.60 | 3.62 | 4.92 | 3.83 | 3.66 | 5.05 | 2.96 | 2.78 | 4.60 | 2.80 | 2.77 | 4.95 |
| `m062x` | 3.69 | 3.55 | 5.41 | 3.67 | 3.57 | 5.37 | 3.01 | 2.68 | 4.70 | 3.15 | 2.97 | 4.83 |
| `wb97x_d` | 3.54 | 3.58 | 6.12 | 3.58 | 3.58 | 6.15 | 2.23 | 2.48 | 4.45 | 2.22 | 2.60 | 4.39 |
| `wb97m_v` | 3.32 | 3.13 | 5.14 | 3.31 | 3.05 | 5.05 | 2.11 | 2.32 | 4.08 | 2.05 | 2.33 | 4.01 |
| `pbe_vdw` | 9.23 | 7.52 | 7.33 | 18.1 | 7.35 | 7.23 | 5.06 | 3.80 | 4.35 | 10.2 | 3.90 | 4.37 |
| `b88_vdw` | 8.61 | 4.90 | 5.15 | 19.1 | 4.88 | 4.65 | 4.80 | 3.05 | 3.62 | 10.9 | 3.25 | 3.64 |

Against rustxc:

| functional | res F64 k=0 | res F64 k=1 | res F64 k=2 | res F32 k=0 | res F32 k=1 | res F32 k=2 | pol F64 k=0 | pol F64 k=1 | pol F64 k=2 | pol F32 k=0 | pol F32 k=1 | pol F32 k=2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `lda_x` | 3.78 | 2.82 | 4.41 | 7.76 | 5.80 | 9.61 | 3.67 | 5.29 | 5.33 | 7.66 | 11.2 | 11.4 |
| `lda_c_pw` | 4.56 | 3.62 | 7.42 | 11.2 | 8.20 | 7.20 | 3.56 | 2.98 | 5.05 | 8.20 | 6.34 | 4.97 |
| `lda_c_pw_mod` | 4.54 | 3.64 | 7.41 | 11.2 | 8.25 | 7.21 | 3.56 | 2.98 | 5.01 | 8.23 | 6.33 | 4.95 |
| `lda_c_vwn` | 4.41 | 3.76 | 5.10 | 10.2 | 8.71 | 13.0 | 2.98 | 5.89 | 6.38 | 6.85 | 13.6 | 14.3 |
| `lda_c_vwn_rpa` | 2.01 | 1.76 | 2.90 | 4.66 | 3.97 | 6.83 | 4.85 | 9.65 | 8.96 | 10.7 | 20.5 | 20.9 |
| `pbe_x` | 4.42 | 3.31 | 4.52 | 7.50 | 3.99 | 6.79 | 3.97 | 3.24 | 4.40 | 6.74 | 3.89 | 5.97 |
| `pbe_c` | 2.36 | 1.92 | 2.64 | 5.93 | 4.35 | 2.62 | 3.05 | 2.52 | 3.54 | 7.64 | 5.86 | 3.55 |
| `pbe` | 2.84 | 2.24 | 3.08 | 6.40 | 2.28 | 3.37 | 3.28 | 2.89 | 3.73 | 8.02 | 2.70 | 3.82 |
| `b88_x` | 4.05 | 2.06 | 2.67 | 9.00 | 4.50 | 6.17 | 2.94 | 1.68 | 2.44 | 6.90 | 3.74 | 5.40 |
| `lyp_c` | 1.60 | 2.21 | 4.61 | 1.52 | 2.35 | 4.43 | 1.84 | 1.63 | 3.26 | 2.42 | 2.12 | 3.24 |
| `b3lyp` | 3.03 | 2.14 | 4.24 | 4.81 | 3.58 | 4.29 | 3.77 | 4.33 | 5.08 | 7.27 | 7.84 | 5.13 |
| `b2plyp` | 3.39 | 2.10 | 3.31 | 4.25 | 3.20 | 3.20 | 2.59 | 1.75 | 3.04 | 4.27 | 2.79 | 3.06 |
| `lda_c_pz` | 3.01 | 2.17 | 5.58 | 7.21 | 5.00 | 13.0 | 4.60 | 6.44 | 31.3 | 10.2 | 13.9 | 67.2 |
| `p86_c` | 4.12 | 2.75 | 12.3 | 10.8 | 5.91 | 11.9 | 5.10 | 2.84 | 27.4 | 12.3 | 6.05 | 26.7 |
| `mpw91_x` | 3.22 | 2.59 | 9.74 | 7.97 | 6.21 | 10.3 | 2.48 | 2.35 | 23.7 | 6.12 | 5.79 | 24.2 |
| `dsd_pbep86` | 4.27 | 2.99 | 10.4 | 9.79 | 5.48 | 10.2 | 4.86 | 2.85 | 23.5 | 11.1 | 5.56 | 22.4 |
| `mpw2plyp` | 2.95 | 2.44 | 8.66 | 4.97 | 4.25 | 9.34 | 2.20 | 2.05 | 17.0 | 4.67 | 3.61 | 17.2 |
| `tpss_x` | 9.21 | 3.12 | 20.2 | 19.5 | 3.11 | 19.9 | 8.75 | 3.06 | 42.3 | 19.3 | 3.13 | 36.9 |
| `tpss_c` | 3.83 | 2.30 | 15.1 | 9.76 | 2.32 | 14.7 | 6.16 | 3.12 | 46.9 | 15.3 | 3.24 | 44.6 |
| `tpss` | 4.86 | 2.54 | 17.5 | 12.1 | 2.63 | 17.5 | 6.83 | 3.23 | 45.5 | 16.3 | 3.12 | 46.9 |
| `scan_x` | 6.20 | 3.64 | 28.0 | 14.6 | 8.22 | 26.6 | 5.35 | 3.26 | 59.7 | 13.0 | 7.65 | 60.1 |
| `scan_c` | 5.93 | 4.53 | 25.6 | 6.10 | 4.25 | 27.1 | 6.54 | 4.12 | 55.8 | 6.56 | 4.23 | 55.7 |
| `scan` | 6.10 | 4.21 | 27.0 | 6.51 | 4.21 | 27.9 | 6.27 | 3.57 | 59.0 | 6.38 | 4.11 | 62.4 |
| `m06l_x` | 9.42 | 4.13 | 32.7 | 19.9 | 8.72 | 33.4 | 9.79 | 3.99 | 57.9 | 20.0 | 8.78 | 59.1 |
| `m06l_c` | 6.72 | 3.61 | 27.6 | 7.20 | 3.64 | 28.4 | 10.9 | 5.20 | 84.5 | 10.3 | 5.17 | 90.1 |
| `m06l` | 8.38 | 3.88 | 29.9 | 8.58 | 3.91 | 29.3 | 11.1 | 4.56 | 77.1 | 11.2 | 4.96 | 77.5 |
| `m062x_x` | 9.39 | 4.61 | 38.5 | 20.1 | 4.64 | 38.8 | 9.16 | 4.60 | 76.7 | 19.8 | 4.75 | 88.1 |
| `m062x_c` | 6.76 | 3.65 | 28.0 | 7.22 | 3.70 | 28.6 | 10.9 | 5.28 | 84.8 | 10.2 | 5.20 | 91.1 |
| `m062x` | 8.30 | 4.01 | 33.1 | 8.25 | 4.03 | 33.1 | 10.8 | 4.73 | 82.9 | 11.3 | 5.24 | 85.2 |
| `wb97x_d` | 16.9 | 10.6 | 64.0 | 17.1 | 10.6 | 64.0 | 6.17 | 3.66 | 41.7 | 6.21 | 3.83 | 41.1 |
| `wb97m_v` | 11.0 | 6.55 | 62.6 | 11.0 | 6.38 | 61.5 | 6.03 | 3.51 | 62.4 | 5.89 | 3.51 | 61.1 |
| `pbe_vdw` | 4.87 | 3.83 | 5.81 | 9.51 | 3.72 | 5.74 | 3.85 | 2.97 | 4.65 | 7.66 | 3.04 | 4.69 |
| `b88_vdw` | 4.96 | 2.66 | 4.01 | 11.1 | 2.66 | 3.62 | 3.44 | 2.19 | 3.62 | 7.77 | 2.33 | 3.66 |

#### Generated functionals

Source: `PureXC/bench/results/generated_speed_mac.json`, the same 409 functionals at the same commits, with 10^6 points for each case.
Speed-up over the cases:

| family | functionals | Libxc lowest | Libxc median | rustxc lowest | rustxc median |
|---|---|---|---|---|---|
| LDA | 47 | 1.68 | 3.4 | 1.13 | 5.5 |
| GGA | 167 | 1.73 | 3.8 | 1.21 | 5.9 |
| meta-GGA | 115 | 1.80 | 3.6 | 1.04 | 8.4 |
| hybrids | 80 | 1.99 | 3.7 | 1.57 | 5.2 |

`prhg07_2d_x`, `csc_1d_c`, `mk00_x` and `mvsb_x` are judged as on x86. 31 cases of 27 functionals had a median more than 5 % above
their fastest sample and were timed a second time; the second time counts.

#### Cases with the target 1.0

On Apple silicon the target of these seven cases is 1.0 against both libraries, in place of 1.75 against Libxc and 1.05 against rustxc.
Every other case of both records meets 1.75 and 1.05. In a separate test at commit 8f390f9 each was timed at two neighboring positions of the stack, and
the last column has the slower one.

| functional | spin case | order | number type | reference | speed-up in the record | at the slower position |
|---|---|---|---|---|---|---|
| `wl_c` | polarized | 1 | `Float64` | Libxc | 1.75 | 1.70 |
| `wl_c` | polarized | 1 | `Float32` | Libxc | 1.73 | 1.72 |
| `xalpha_c` | restricted | 1 | `Float64` | Libxc | 1.75 | 1.74 |
| `xalpha_c` | restricted | 1 | `Float32` | Libxc | 1.68 | 1.66 |
| `lda_x` | restricted | 1 | `Float64` | Libxc | 1.84 | 1.74 |
| `lda_c_vwn_rpa` | polarized | 0 | `Float64` | Libxc | 1.87 | 1.70 |
| `rlda_x` | polarized | 1 | `Float64` | rustxc | 1.04 | see below |

The code of `lda_c_vwn_rpa` became faster after that test, and its slower position was not measured again.

The median speed-up of `rlda_x` polarized at order 1 in `Float64` against rustxc is 1.03, with a range of 0.98 to 1.06 over 28 medians: seven
versions of the package, two processes each, two stack positions. One of the 28 lies below 1.0. On x86 every case meets both targets.
