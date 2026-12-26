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
`PureXC/test/libxc/runtests.jl`, run on every change to the code.

The same test compares PureXC with the exact value, the same formula evaluated with 256-bit
numbers:

- Orders 0 to 2: PureXC's error is at most a fixed multiple of Libxc's own error at that point
  (or of 4 rounding units, if larger). The multiple is set per functional and spin case, for
  example 13 for restricted `lda_x` and 1.2e4 for restricted `pbe`.
- Orders 3 and 4: the relative error is at most 1e-6 (order 4 on ten points per group).
- Order 3, cross-check: numerical differences of Libxc's order-2 results are within a relative
  error of 1e-3 of the exact value.

The multiples and the largest values measured are the constant `C_B` in that file.

## Float32

In `Float32`, PureXC's error is within a fixed multiple of `Float32` rounding at orders 0 to 4.
Source: `PureXC/test/libxc/runtests.jl`.

Libxc computes in `Float64` only, so the reference is the exact value of the functional with its
parameters rounded to `Float32`. The multiple is set per functional and spin case, for example
33 for restricted `lda_x` and 4.7e4 for restricted `pbe`, and grows where the formula itself
loses digits. An infinite result is accepted only where the exact value exceeds the largest
`Float32` number, with the same sign. The multiples and the largest values measured are the
constant `C_32` in that file.

## Per functional

The largest values measured over the test points, per functional and spin case, from the
constants `C_B`, `C_32` and `KNOWN` of `PureXC/test/libxc/runtests.jl`. "Float64" is the
largest ratio of PureXC's error to the larger of Libxc's error and 4 rounding units (orders 0
to 2); "Float32" the largest error in `Float32` rounding units, allowing for how strongly the
entry depends on its inputs (orders 0 to 4); "known" the number of known differences (next
section). Most tests allow about 10 times the value measured. The exceptions, each explained
next to the constants, are `pbe_c` in `Float64` (about 27 times restricted and 92 times
polarized) and, polarized in `Float32`, `pbe` (12.5 times), `lda_c_pw` (1.4), `lda_c_pw_mod`
(4.1) and `lda_c_vwn` (3.6). For polarized `lda_c_pw`, `lda_c_pw_mod` and `pbe_c` the `Float32`
value leaves out order 3, which the file states apart (0.49, 0.45 and 870.5) and which the test
holds to the same multiple; the order-3 values of `lda_c_vwn`, `lda_c_vwn_rpa`, `b88_x`,
`lyp_c` and `b3lyp` are at most 0.50. `b2plyp`, `dsd_pbep86` and
`mpw2plyp`, which Libxc does not have, are compared with the sum of Libxc's component
functionals weighted by PureXC's `Float64` weights.

| functional | Float64, res | Float64, pol | Float32, res | Float32, pol | known, pol |
|---|---|---|---|---|---|
| `lda_x` | 1.25 | 1.32 | 3.27 | 4.43 | 42 |
| `lda_c_pw` | 2.02 | 5.29 | 7.82 | 234.6 | 64 |
| `lda_c_pw_mod` | 2.15 | 6.59 | 7.24 | 53.8 | 64 |
| `lda_c_vwn` | 1.15 | 9.12 | 4.06 | 67.2 | 64 |
| `lda_c_vwn_rpa` | 1.13 | 14.1 | 3.60 | 55.4 | 64 |
| `lda_c_pz` | 1.37 | 16.1 | 4.71 | 26.5 | 64 |
| `pbe_x` | 48.9 | 68.2 | 160.0 | 159.0 | 1630 |
| `pbe_c` | 35.1 | 36.8 | 1736 | 208.7 | 198 |
| `pbe` | 1121 | 133.7 | 4653 | 439.7 | 1314 |
| `b88_x` | 5.13 | 9.91 | 21.8 | 88.1 | 1748 |
| `mpw91_x` | 60.3 | 202.3 | 40.6 | 55.4 | 0 |
| `lyp_c` | 21.5 | 31.5 | 16.2 | 84.3 | 2059 or 2060 |
| `p86_c` | 69.9 | 203.8 | 223.8 | 108.6 | 244 |
| `b3lyp` | 133.6 | 31.4 | 27.2 | 74.1 | 332 |
| `b2plyp` | 12.4 | 48.1 | 50.9 | 50.9 | 902 |
| `dsd_pbep86` | 153.9 | 161.8 | 87.3 | 518.4 | 306 |
| `mpw2plyp` | 126.5 | 126.7 | 40.6 | 126.9 | 0 |
| `tpss_x` | 1245 | 4962 | 0.4992 | 0.4993 | 4420 |
| `tpss_c` | 33.1 | 191.3 | 0.4996 | 0.4998 | 14232 |
| `tpss` | 1242 | 4811 | 0.4986 | 0.4997 | 32275 |

The TPSS functionals are meta-GGAs: the grid adds twelve values of α = (τ − τ^W)/τ^unif to each
point, and the comparison with Libxc covers orders 0 to 2. Their `Float32` values are at most
0.4998 because every TPSS term is evaluated in `Float32` at order 0 and in `Float64`, rounded
once, above it (see [Evaluation](evaluation.md)). The largest `Float64` values of `tpss_x` and
`tpss` are at `vtau` at the uniform gas (α − 1 of order 1e-16), where the entry's condition in
its inputs is about 1/|α − 1|; those of `tpss_c` are at `v2sigma2` at small σ. The tests prove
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
| `v2rhosigma` | 1/3 | \|d\| ≤ 5e-10, and d = +1e-9 (1.18e-6) | ≥ 3e-9 |
| `v2rho2` | 0.670747270924862 | \|d\| ≤ 5e-10, and d = +1e-9 (1.48e-6) | ≥ 3e-9 |
| `v2rho2` | 8.46019630491423 | \|d\| ≤ 5e-10, and d = +1e-9 (1.18e-6) | ≥ 3e-9 |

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
| 0 to 3 | 760 (`pbe_x`), 7800 (`pbe_c`) | a rounding bound, not a measurement |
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

In `Float64`, PureXC is 4.18 to 30.0 times faster than Libxc 7.0.0 and 3.51 to 237 times faster
than rustxc on the x86 computer, and 1.80 to 11.9 times faster than Libxc and 1.52 to 87.4 times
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
public C functions. The record merges runs (`PureXC/bench/merge_speed.jl`): each cell carries its
own `purexc_commit`, the commit it was timed at, and `clock`, the processor clock of its run in MHz
before and after (`null` where the run did not record it). In each run a cell's Libxc and rustxc
times are taken in the same rounds as its PureXC time, so a speed-up compares the programs at one
clock. Most cells come from the run at commit e612dba, with the clock held at 2000 MHz
(`amd_pstate` passive, boost off; 1972 MHz under load before the run and 1982 MHz after it; a
sampler read every core's clock every 2 s during the run, and in 127 of its 1568 samples some
core was above 2010 MHz, at most 2293 MHz, so the clock was not held exactly). The cells of
`m06l_x`, `m06l_c` and `m06l`, and the order-1 cells of `pbe`, `pbe_c`, `tpss` and `tpss_c` whose
compiled code changed after that run, come from later runs without the clock held (those that record it
read about 4760 MHz at the start; one ended at 1979 MHz). The cells of `m062x_x`, `m062x_c` and `m062x`
were timed under `xcjob`, which caps the clock at 2000 MHz and checks it under load before and after the job
(1972 to 1979 MHz in the logs of those runs); the record holds no clock for them (`null`). The cells of `pbe_vdw`, `b88_vdw`, `wb97x_d` and `wb97m_v` were timed the same way. Reference times are the saved times of
`PureXC/bench/results/reference_times_amd_ryzen_ai_7_350_w_radeon_860m.json` where they apply;
a run timed the references of the cells that file lacked, and all of them when its calibration
differed from the file's. Each run kept 3 rounds and discarded none.

The targets are at least 1.75 against Libxc and at least 1.05 against rustxc in every case; all
396 cases (33 functionals, 2 spin cases, orders 0 to 2, `Float64` and `Float32`) meet them against
both references on the median and on the minimum over the kept rounds. The rustxc goal of 2.0 is
reported per case in the record. The lowest minima over the kept rounds are 3.54 (`Float64`) and
4.73 (`Float32`) against Libxc, and 3.51 and 4.51 against rustxc. The tables give the median
speed-up over the rounds of every case; `res` and `pol` are the spin-restricted and
spin-polarized cases and `k` the highest derivative order.

Against Libxc:

| functional | res F64 k=0 | res F64 k=1 | res F64 k=2 | res F32 k=0 | res F32 k=1 | res F32 k=2 | pol F64 k=0 | pol F64 k=1 | pol F64 k=2 | pol F32 k=0 | pol F32 k=1 | pol F32 k=2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `lda_x` | 9.21 | 7.14 | 11.1 | 18.5 | 14.9 | 26.7 | 13.8 | 12.8 | 21.1 | 27.1 | 24.5 | 47.6 |
| `lda_c_pw` | 28.1 | 20.8 | 30.0 | 73.3 | 50.2 | 29.6 | 13.8 | 9.99 | 12.1 | 34.2 | 23.5 | 12.2 |
| `lda_c_pw_mod` | 27.9 | 20.9 | 29.9 | 73.2 | 50.7 | 29.7 | 13.9 | 9.92 | 12.1 | 34.3 | 23.5 | 12.2 |
| `lda_c_vwn` | 11.4 | 10.5 | 18.7 | 29.9 | 27.1 | 49.5 | 5.87 | 5.91 | 11.2 | 14.8 | 14.4 | 26.9 |
| `lda_c_vwn_rpa` | 9.87 | 8.78 | 17.0 | 24.5 | 21.7 | 41.4 | 5.54 | 5.36 | 9.89 | 13.7 | 12.9 | 22.9 |
| `pbe_x` | 5.84 | 4.18 | 5.39 | 12.2 | 8.69 | 11.6 | 10.0 | 7.05 | 9.28 | 21.9 | 14.7 | 20.0 |
| `pbe_c` | 8.94 | 6.64 | 8.19 | 23.0 | 16.6 | 8.13 | 5.63 | 5.44 | 7.21 | 15.0 | 13.1 | 7.23 |
| `pbe` | 7.86 | 6.64 | 7.65 | 19.5 | 6.38 | 7.60 | 7.38 | 5.77 | 7.99 | 17.2 | 5.87 | 8.08 |
| `b88_x` | 6.52 | 4.34 | 5.93 | 16.9 | 9.85 | 14.8 | 8.52 | 6.56 | 7.38 | 21.5 | 14.0 | 18.3 |
| `lyp_c` | 7.50 | 7.03 | 11.2 | 6.71 | 7.63 | 10.7 | 7.80 | 6.53 | 9.80 | 11.6 | 8.51 | 10.0 |
| `b3lyp` | 8.53 | 6.42 | 11.2 | 15.9 | 12.3 | 10.5 | 7.51 | 6.63 | 9.97 | 15.9 | 11.4 | 10.1 |
| `b2plyp` | 7.16 | 5.68 | 8.08 | 11.3 | 8.81 | 7.62 | 8.97 | 6.75 | 9.18 | 15.4 | 10.2 | 9.16 |
| `lda_c_pz` | 11.0 | 8.71 | 14.5 | 28.3 | 22.4 | 35.3 | 8.43 | 5.62 | 7.24 | 20.0 | 12.9 | 15.9 |
| `p86_c` | 12.2 | 8.56 | 12.5 | 30.9 | 20.7 | 11.7 | 7.77 | 5.66 | 6.49 | 18.2 | 12.5 | 6.62 |
| `mpw91_x` | 8.10 | 7.49 | 10.6 | 20.7 | 19.7 | 10.5 | 8.55 | 7.21 | 10.2 | 21.4 | 19.2 | 11.1 |
| `dsd_pbep86` | 9.98 | 7.19 | 9.61 | 23.0 | 16.1 | 9.38 | 8.57 | 5.96 | 8.03 | 19.9 | 13.4 | 8.14 |
| `mpw2plyp` | 7.02 | 7.68 | 11.4 | 14.2 | 13.9 | 11.7 | 8.76 | 7.15 | 10.4 | 17.2 | 12.8 | 11.0 |
| `tpss_x` | 6.31 | 4.78 | 5.72 | 16.0 | 4.75 | 5.78 | 8.02 | 5.06 | 6.56 | 19.9 | 5.30 | 6.53 |
| `tpss_c` | 13.0 | 10.5 | 13.5 | 34.0 | 8.68 | 13.5 | 6.17 | 6.64 | 10.8 | 19.0 | 6.18 | 11.8 |
| `tpss` | 9.82 | 8.62 | 10.6 | 26.2 | 7.63 | 10.6 | 6.93 | 6.13 | 9.93 | 18.3 | 6.08 | 10.4 |
| `scan_x` | 7.68 | 7.26 | 11.5 | 19.3 | 17.6 | 11.2 | 7.52 | 7.18 | 10.9 | 19.0 | 16.4 | 11.3 |
| `scan_c` | 8.17 | 7.36 | 11.1 | 8.61 | 7.41 | 11.0 | 7.66 | 6.21 | 9.52 | 7.57 | 6.34 | 9.76 |
| `scan` | 8.09 | 7.45 | 11.3 | 8.22 | 7.52 | 11.3 | 7.55 | 6.77 | 10.7 | 7.87 | 6.66 | 10.7 |
| `m06l_x` | 6.81 | 5.85 | 10.1 | 14.8 | 12.7 | 10.5 | 10.3 | 7.31 | 12.5 | 23.2 | 16.5 | 12.5 |
| `m06l_c` | 11.2 | 8.21 | 12.0 | 11.2 | 8.13 | 11.8 | 7.38 | 6.94 | 13.3 | 8.63 | 7.39 | 12.9 |
| `m06l` | 9.83 | 7.78 | 11.5 | 10.6 | 7.86 | 11.9 | 9.29 | 7.15 | 11.7 | 9.26 | 7.30 | 13.8 |
| `m062x_x` | 6.60 | 6.71 | 13.2 | 14.5 | 6.99 | 13.4 | 10.3 | 8.69 | 16.9 | 22.9 | 9.85 | 16.5 |
| `m062x_c` | 11.5 | 8.19 | 12.0 | 11.2 | 8.07 | 11.8 | 7.42 | 6.95 | 13.3 | 8.86 | 7.43 | 12.9 |
| `m062x` | 9.72 | 8.25 | 13.0 | 10.6 | 8.33 | 13.0 | 9.30 | 7.52 | 12.8 | 9.15 | 7.59 | 14.5 |
| `pbe_vdw` | 18.5 | 12.1 | 16.0 | 43.2 | 12.0 | 15.8 | 12.0 | 8.26 | 11.2 | 28.6 | 8.41 | 11.4 |
| `b88_vdw` | 14.7 | 9.66 | 12.2 | 39.1 | 9.35 | 11.9 | 10.4 | 8.01 | 9.96 | 24.9 | 7.76 | 10.1 |
| `wb97x_d` | 9.41 | 8.32 | 13.9 | 9.36 | 8.27 | 13.9 | 7.67 | 7.33 | 13.7 | 7.71 | 7.17 | 13.7 |
| `wb97m_v` | 8.93 | 7.56 | 12.0 | 8.81 | 7.63 | 11.8 | 6.85 | 6.62 | 12.1 | 7.00 | 6.54 | 12.3 |

Against rustxc:

| functional | res F64 k=0 | res F64 k=1 | res F64 k=2 | res F32 k=0 | res F32 k=1 | res F32 k=2 | pol F64 k=0 | pol F64 k=1 | pol F64 k=2 | pol F32 k=0 | pol F32 k=1 | pol F32 k=2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `lda_x` | 9.31 | 5.82 | 8.48 | 18.6 | 12.1 | 20.4 | 8.69 | 11.2 | 10.7 | 17.1 | 22.0 | 24.5 |
| `lda_c_pw` | 15.6 | 10.4 | 18.4 | 40.7 | 25.1 | 18.2 | 9.65 | 6.47 | 11.5 | 23.8 | 15.2 | 11.5 |
| `lda_c_pw_mod` | 15.5 | 10.4 | 18.4 | 40.6 | 25.3 | 18.2 | 9.67 | 6.44 | 11.5 | 23.8 | 15.2 | 11.5 |
| `lda_c_vwn` | 9.81 | 7.72 | 11.8 | 25.8 | 20.0 | 31.3 | 6.50 | 14.4 | 15.6 | 16.5 | 35.2 | 37.7 |
| `lda_c_vwn_rpa` | 9.38 | 7.31 | 11.7 | 23.2 | 18.0 | 28.4 | 9.64 | 21.5 | 23.7 | 23.9 | 51.8 | 55.5 |
| `pbe_x` | 9.41 | 4.73 | 7.18 | 19.8 | 9.90 | 15.4 | 7.51 | 4.62 | 6.79 | 16.2 | 9.61 | 14.6 |
| `pbe_c` | 9.85 | 6.74 | 9.52 | 25.4 | 17.1 | 9.44 | 8.50 | 6.90 | 9.43 | 22.7 | 16.7 | 9.45 |
| `pbe` | 9.18 | 6.63 | 9.07 | 22.7 | 6.60 | 9.01 | 9.21 | 6.30 | 9.16 | 21.5 | 6.21 | 9.25 |
| `b88_x` | 6.35 | 3.68 | 5.42 | 16.5 | 8.32 | 13.6 | 5.06 | 3.51 | 4.97 | 12.6 | 7.52 | 12.3 |
| `lyp_c` | 10.0 | 8.51 | 14.2 | 8.98 | 9.25 | 13.6 | 8.69 | 6.24 | 10.0 | 12.9 | 8.10 | 10.3 |
| `b3lyp` | 8.75 | 5.96 | 10.2 | 16.3 | 11.4 | 9.47 | 7.95 | 10.5 | 12.0 | 16.8 | 18.1 | 12.1 |
| `b2plyp` | 7.96 | 5.83 | 8.80 | 12.5 | 9.00 | 8.29 | 7.27 | 5.00 | 7.93 | 12.4 | 7.51 | 7.93 |
| `lda_c_pz` | 12.2 | 7.13 | 25.4 | 31.3 | 18.3 | 61.8 | 10.9 | 17.0 | 89.7 | 26.2 | 40.1 | 202.4 |
| `p86_c` | 14.8 | 7.95 | 43.3 | 37.6 | 19.3 | 40.6 | 15.4 | 7.72 | 75.2 | 35.6 | 16.8 | 76.2 |
| `mpw91_x` | 7.03 | 4.61 | 24.5 | 18.0 | 12.1 | 24.1 | 5.96 | 4.63 | 56.1 | 15.0 | 12.5 | 61.7 |
| `dsd_pbep86` | 12.8 | 7.00 | 28.1 | 29.5 | 15.8 | 27.5 | 12.3 | 6.37 | 56.0 | 28.3 | 14.2 | 56.3 |
| `mpw2plyp` | 6.91 | 6.06 | 22.4 | 13.9 | 11.0 | 23.0 | 7.18 | 5.43 | 37.9 | 14.1 | 9.75 | 40.1 |
| `tpss_x` | 13.0 | 4.69 | 32.6 | 33.0 | 4.65 | 32.9 | 12.0 | 4.31 | 70.9 | 30.0 | 4.53 | 70.6 |
| `tpss_c` | 13.9 | 7.55 | 61.7 | 36.1 | 6.26 | 61.8 | 15.2 | 9.08 | 136.0 | 46.7 | 8.37 | 148.6 |
| `tpss` | 11.9 | 6.69 | 50.7 | 31.6 | 5.90 | 50.7 | 15.2 | 7.50 | 120.7 | 40.3 | 7.43 | 126.2 |
| `scan_x` | 12.6 | 7.76 | 74.7 | 32.0 | 18.9 | 72.7 | 11.2 | 7.10 | 141.6 | 28.5 | 16.2 | 146.6 |
| `scan_c` | 13.9 | 9.27 | 94.7 | 14.8 | 9.34 | 93.9 | 16.6 | 9.61 | 163.2 | 16.4 | 9.75 | 167.9 |
| `scan` | 13.6 | 8.83 | 86.4 | 13.8 | 8.96 | 86.5 | 14.2 | 8.73 | 162.8 | 14.8 | 8.62 | 163.4 |
| `m06l_x` | 17.4 | 6.72 | 64.6 | 38.0 | 14.7 | 65.6 | 17.1 | 7.47 | 153.0 | 38.7 | 16.9 | 149.5 |
| `m06l_c` | 19.5 | 9.44 | 82.6 | 19.6 | 9.28 | 81.1 | 19.0 | 11.9 | 229.0 | 26.6 | 12.5 | 219.1 |
| `m06l` | 18.8 | 9.07 | 74.2 | 20.3 | 9.11 | 78.7 | 23.7 | 10.6 | 181.9 | 24.0 | 10.8 | 215.9 |
| `m062x_x` | 18.5 | 8.05 | 97.2 | 41.2 | 8.52 | 99.5 | 18.5 | 9.66 | 236.6 | 42.1 | 10.9 | 229.6 |
| `m062x_c` | 19.8 | 9.43 | 82.6 | 19.6 | 9.31 | 81.9 | 22.4 | 12.0 | 227.0 | 26.7 | 12.7 | 221.4 |
| `m062x` | 18.9 | 9.57 | 90.8 | 20.6 | 9.77 | 90.1 | 24.7 | 11.5 | 207.9 | 24.2 | 11.7 | 235.5 |
| `pbe_vdw` | 13.0 | 7.48 | 12.2 | 30.4 | 7.41 | 12.0 | 8.57 | 5.43 | 9.85 | 20.3 | 5.52 | 10.0 |
| `b88_vdw` | 9.89 | 5.85 | 8.74 | 26.3 | 5.66 | 8.56 | 6.82 | 4.88 | 8.36 | 16.4 | 4.74 | 8.41 |
| `wb97x_d` | 55.3 | 31.7 | 183.4 | 55.1 | 31.4 | 182.5 | 20.4 | 11.6 | 135.3 | 20.8 | 11.5 | 135.0 |
| `wb97m_v` | 41.7 | 21.2 | 205.2 | 40.8 | 21.6 | 200.2 | 21.0 | 11.3 | 213.6 | 21.4 | 11.3 | 214.7 |

#### Generated functionals

Source: `PureXC/bench/results/generated_speed_linux.json`, 409 of the [generated functionals](generated.md), timed at commit 8cd4ed563
on the same computer with the same two reference libraries and the clock held at 2000 MHz (1972 to 1985 MHz under load, checked before
and after each job). Unlike the tables above, a case has 10^5 points and one time of each reference; PureXC has three rounds, of
which the median counts. A reference's `Float64` time also serves the `Float32` case.

Every case with a valid reference time meets the targets of 1.75 against Libxc and 1.05 against rustxc. Speed-up over the cases:

| family | functionals | Libxc lowest | Libxc median | rustxc lowest | rustxc median |
|---|---|---|---|---|---|
| LDA | 47 | 2.90 | 8.7 | 3.71 | 17.9 |
| GGA | 166 | 3.34 | 10.2 | 4.25 | 16.8 |
| meta-GGA | 116 | 2.10 | 10.0 | 2.28 | 18.9 |
| hybrids | 80 | 5.10 | 9.8 | 5.04 | 13.3 |

The lowest cases against Libxc are `hltapw_c` (polarized, order 2: 2.10 and 2.12), `th_x` (restricted, order 0: 2.63 and 2.71) and
`lda_2d_x` (restricted, order 1: 2.90 and 2.94); against rustxc `rlda_x` (polarized, order 1: 2.28 and 2.33).

- `prhg07_2d_x` has no speed-up against Libxc: Libxc writes a message for about every second point, and most of its time is that
  output.
- `csc_1d_c`, `mk00_x` and `mvsb_x` are not available in rustxc and are judged against Libxc alone.
- 63 functionals were timed twice, because a calibration loop beside their first times ran more than 2 % slow; the record holds the
  second times. PureXC's time differed by more than 5 % between the two runs in 26 of their 756 cases.
- A case can change between two processes while its rounds inside one process agree: PureXC took 7.5 ms in one run and 14.7 ms in the
  other for `vcml_x` (restricted, order 2, `Float64`), and 6.9 and 12.7 ms for `mcml_x` (polarized, order 1, `Float32`). The cause is
  not known. In a later test of these two cases in 12 processes neither showed twice the time, but `mcml_x` took 8.3 ms in one process
  and 6.9 ms in the others. For that process the type of the core, the clock and the output arrays are excluded: it was as slow on
  each of the eight cores, at the same clock, and with new output arrays. Another program on the second hardware thread of the core is
  a separate effect: a busy loop there cost `vcml_x` 7 % and `mcml_x` 36 %, and the calibration loop does not show it.

### Apple silicon (Apple M6, macOS)

Source: `PureXC/bench/results/libxc_speed_mac.json`. Julia 1.13.5, Libxc 7.0.0 built with
`-O3 -mcpu=native` (label `7.0.0_O3_mcpu=native`), rustxc (commit 03d7ff0) through Libxc's public
C functions. The record merges runs, each cell carrying its own `purexc_commit` and `clock` as on
x86; no run on this computer records a processor clock. Most cells come from the run at commit
eace5ab (tag `archive/pbeH-gate-a58f2db4`, the tree of ab71d22); the cells of `m06l_c`, `m06l`, `m062x_x`, `m062x_c`, `m062x`, `pbe_vdw`, `b88_vdw`, `wb97x_d` and `wb97m_v`,
and the cells of `tpss` and `tpss_c` whose compiled code changed after that run, come from later
runs. The saved reference times of `PureXC/bench/results/reference_times_apple_m6.json` were
used, and a run timed the references of the cells that file lacked. Each run kept 3 rounds and
discarded none, with `PUREXC_SPEED_CAL_TOLERANCE=1.0,1.0` (the Apple
silicon computer's calibration spread is not a reason to discard a round).

All 396 cases meet the targets of at least 1.75 against Libxc and 1.05 against rustxc on the
minimum over the rounds. The lowest minima are 1.80 (`Float64`, `lda_c_vwn_rpa`, spin-polarized,
order 0) and 2.06 (`Float32`, `tpss_x`, spin-restricted, order 1) against Libxc, and 1.52
(`Float64`, `lyp_c`, spin-restricted, order 0) and 1.51 (`Float32`, `lyp_c`, spin-restricted,
order 0) against rustxc. Median speed-up over the rounds:

Against Libxc:

| functional | res F64 k=0 | res F64 k=1 | res F64 k=2 | res F32 k=0 | res F32 k=1 | res F32 k=2 | pol F64 k=0 | pol F64 k=1 | pol F64 k=2 | pol F32 k=0 | pol F32 k=1 | pol F32 k=2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `lda_x` | 2.15 | 1.81 | 2.57 | 3.96 | 3.71 | 6.25 | 3.06 | 3.59 | 6.60 | 5.74 | 7.18 | 15.1 |
| `lda_c_pw` | 11.6 | 9.50 | 11.9 | 30.5 | 22.8 | 11.5 | 5.61 | 4.08 | 4.55 | 13.4 | 8.93 | 4.42 |
| `lda_c_pw_mod` | 11.6 | 9.50 | 11.9 | 30.7 | 22.8 | 11.5 | 5.59 | 4.08 | 4.54 | 13.5 | 8.90 | 4.41 |
| `lda_c_vwn` | 5.42 | 5.40 | 7.63 | 13.3 | 12.9 | 20.6 | 2.63 | 2.64 | 4.73 | 6.16 | 6.15 | 10.4 |
| `lda_c_vwn_rpa` | 2.66 | 3.36 | 5.58 | 6.38 | 7.91 | 13.9 | 1.80 | 1.95 | 2.99 | 4.00 | 4.14 | 7.05 |
| `pbe_x` | 2.30 | 1.84 | 1.93 | 5.05 | 3.34 | 4.14 | 2.08 | 1.91 | 2.67 | 5.00 | 4.02 | 5.71 |
| `pbe_c` | 3.24 | 2.74 | 2.66 | 8.30 | 6.33 | 2.63 | 2.35 | 2.01 | 2.96 | 6.08 | 4.70 | 2.90 |
| `pbe` | 3.26 | 2.58 | 2.66 | 7.82 | 2.62 | 2.67 | 2.49 | 1.97 | 2.95 | 6.11 | 2.08 | 3.11 |
| `b88_x` | 3.95 | 2.27 | 2.36 | 9.22 | 5.11 | 5.73 | 2.98 | 2.26 | 2.46 | 7.60 | 5.19 | 6.12 |
| `lyp_c` | 2.43 | 2.59 | 4.04 | 2.43 | 2.88 | 3.88 | 2.31 | 2.06 | 3.59 | 3.35 | 2.91 | 3.62 |
| `b3lyp` | 3.27 | 2.80 | 4.73 | 5.57 | 4.77 | 4.73 | 2.57 | 2.21 | 3.68 | 5.14 | 4.20 | 3.76 |
| `b2plyp` | 3.78 | 2.41 | 2.97 | 4.88 | 3.74 | 2.89 | 2.92 | 2.24 | 3.35 | 5.28 | 3.85 | 3.38 |
| `lda_c_pz` | 3.64 | 3.63 | 5.06 | 9.54 | 8.88 | 12.5 | 2.56 | 2.13 | 2.34 | 6.04 | 4.49 | 5.04 |
| `p86_c` | 3.81 | 3.50 | 4.20 | 10.7 | 7.74 | 4.09 | 2.28 | 1.94 | 2.35 | 5.92 | 4.27 | 2.34 |
| `mpw91_x` | 3.09 | 2.34 | 2.86 | 7.94 | 5.80 | 2.69 | 2.39 | 2.24 | 2.93 | 6.27 | 5.72 | 3.09 |
| `dsd_pbep86` | 3.70 | 2.98 | 3.36 | 8.77 | 6.33 | 3.38 | 2.38 | 2.03 | 2.94 | 6.09 | 4.37 | 2.89 |
| `mpw2plyp` | 2.99 | 2.48 | 3.15 | 5.44 | 4.28 | 3.19 | 2.38 | 2.09 | 3.63 | 5.20 | 4.14 | 3.70 |
| `tpss_x` | 3.29 | 2.23 | 2.69 | 6.99 | 2.06 | 2.59 | 3.04 | 2.40 | 3.02 | 6.94 | 2.37 | 2.42 |
| `tpss_c` | 5.66 | 4.36 | 4.88 | 14.0 | 4.31 | 4.59 | 2.94 | 2.49 | 4.11 | 7.45 | 2.46 | 4.09 |
| `tpss` | 5.14 | 3.83 | 4.20 | 13.0 | 3.58 | 4.21 | 3.08 | 2.41 | 3.80 | 7.37 | 2.48 | 3.94 |
| `scan_x` | 2.52 | 2.16 | 2.96 | 6.36 | 5.12 | 2.80 | 2.21 | 2.07 | 3.10 | 5.63 | 4.86 | 3.32 |
| `scan_c` | 4.11 | 3.61 | 3.42 | 4.02 | 3.55 | 3.52 | 3.03 | 2.36 | 3.45 | 3.09 | 2.39 | 3.36 |
| `scan` | 3.42 | 3.01 | 3.33 | 3.70 | 3.04 | 3.53 | 2.94 | 2.22 | 3.69 | 2.89 | 2.40 | 3.57 |
| `m06l_x` | 2.20 | 2.54 | 3.77 | 4.63 | 5.40 | 4.37 | 2.37 | 3.01 | 4.10 | 5.38 | 6.43 | 3.88 |
| `m06l_c` | 3.48 | 3.73 | 5.24 | 3.57 | 3.57 | 5.27 | 2.81 | 2.84 | 4.73 | 2.79 | 2.68 | 4.93 |
| `m06l` | 3.31 | 3.33 | 5.14 | 3.37 | 3.29 | 4.88 | 2.90 | 2.71 | 4.44 | 2.77 | 2.85 | 4.49 |
| `m062x_x` | 1.99 | 2.62 | 4.76 | 4.25 | 2.73 | 4.72 | 2.42 | 3.22 | 4.58 | 5.34 | 3.15 | 5.13 |
| `m062x_c` | 3.51 | 3.69 | 5.24 | 3.57 | 3.57 | 5.25 | 2.83 | 2.86 | 4.72 | 2.79 | 2.69 | 4.96 |
| `m062x` | 3.32 | 3.46 | 5.54 | 3.42 | 3.42 | 5.57 | 2.99 | 2.72 | 4.87 | 2.87 | 2.94 | 4.80 |
| `pbe_vdw` | 8.35 | 6.00 | 5.97 | 18.2 | 5.77 | 5.82 | 4.42 | 3.15 | 3.84 | 10.2 | 3.29 | 3.85 |
| `b88_vdw` | 8.03 | 4.72 | 4.92 | 19.1 | 4.66 | 4.41 | 4.53 | 3.11 | 3.53 | 10.8 | 3.21 | 3.83 |
| `wb97x_d` | 3.46 | 3.53 | 6.12 | 3.45 | 3.51 | 6.07 | 2.17 | 2.55 | 4.56 | 2.21 | 2.56 | 4.38 |
| `wb97m_v` | 3.30 | 3.13 | 5.26 | 3.21 | 3.00 | 5.18 | 2.04 | 2.26 | 4.09 | 2.10 | 2.34 | 4.05 |

Against rustxc:

| functional | res F64 k=0 | res F64 k=1 | res F64 k=2 | res F32 k=0 | res F32 k=1 | res F32 k=2 | pol F64 k=0 | pol F64 k=1 | pol F64 k=2 | pol F32 k=0 | pol F32 k=1 | pol F32 k=2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `lda_x` | 3.79 | 2.83 | 3.96 | 7.75 | 5.80 | 9.62 | 3.49 | 5.37 | 4.99 | 7.14 | 11.1 | 11.6 |
| `lda_c_pw` | 4.26 | 3.41 | 7.13 | 11.2 | 8.19 | 6.86 | 3.40 | 2.87 | 4.86 | 8.06 | 6.22 | 4.77 |
| `lda_c_pw_mod` | 4.24 | 3.43 | 7.13 | 11.2 | 8.25 | 6.86 | 3.40 | 2.86 | 4.85 | 8.07 | 6.23 | 4.75 |
| `lda_c_vwn` | 4.22 | 3.62 | 4.83 | 10.3 | 8.71 | 13.0 | 2.87 | 5.71 | 6.39 | 6.81 | 13.5 | 14.3 |
| `lda_c_vwn_rpa` | 1.94 | 1.69 | 2.75 | 4.66 | 3.97 | 6.83 | 4.71 | 9.53 | 8.74 | 10.5 | 20.1 | 20.9 |
| `pbe_x` | 3.43 | 2.20 | 3.17 | 7.51 | 3.99 | 6.80 | 2.78 | 1.90 | 2.86 | 6.58 | 4.01 | 6.10 |
| `pbe_c` | 2.30 | 1.89 | 2.58 | 5.93 | 4.37 | 2.58 | 2.93 | 2.54 | 3.59 | 7.61 | 5.97 | 3.53 |
| `pbe` | 2.68 | 1.99 | 2.86 | 6.41 | 2.02 | 2.89 | 3.16 | 2.36 | 3.50 | 7.74 | 2.50 | 3.69 |
| `b88_x` | 3.89 | 2.01 | 2.57 | 9.01 | 4.51 | 6.17 | 2.72 | 1.65 | 2.22 | 6.78 | 3.74 | 5.47 |
| `lyp_c` | 1.52 | 2.12 | 4.34 | 1.51 | 2.35 | 4.17 | 1.66 | 1.53 | 3.21 | 2.42 | 2.15 | 3.24 |
| `b3lyp` | 2.83 | 2.11 | 4.12 | 4.81 | 3.59 | 4.12 | 3.59 | 4.16 | 5.02 | 7.23 | 7.93 | 5.12 |
| `b2plyp` | 3.28 | 2.07 | 3.21 | 4.24 | 3.20 | 3.12 | 2.44 | 1.66 | 3.02 | 4.38 | 2.82 | 3.03 |
| `lda_c_pz` | 2.76 | 2.05 | 5.23 | 7.21 | 5.01 | 13.0 | 4.12 | 6.35 | 30.0 | 10.1 | 13.9 | 68.0 |
| `p86_c` | 3.86 | 2.68 | 11.8 | 10.8 | 5.91 | 11.6 | 4.64 | 2.84 | 26.5 | 12.1 | 6.16 | 26.3 |
| `mpw91_x` | 3.10 | 2.51 | 10.4 | 7.97 | 6.21 | 9.81 | 2.32 | 2.29 | 22.8 | 6.06 | 5.79 | 24.2 |
| `dsd_pbep86` | 4.16 | 2.57 | 8.51 | 9.80 | 5.49 | 8.50 | 4.29 | 2.61 | 21.5 | 11.0 | 5.57 | 21.0 |
| `mpw2plyp` | 2.73 | 2.46 | 8.56 | 4.97 | 4.25 | 8.64 | 2.14 | 1.92 | 16.9 | 4.67 | 3.78 | 17.3 |
| `tpss_x` | 8.84 | 3.06 | 20.0 | 19.4 | 2.90 | 19.0 | 8.17 | 3.05 | 41.1 | 18.3 | 3.02 | 36.2 |
| `tpss_c` | 3.76 | 2.24 | 14.8 | 9.79 | 2.27 | 14.5 | 6.17 | 3.05 | 46.3 | 15.4 | 3.06 | 44.4 |
| `tpss` | 4.95 | 2.52 | 17.5 | 12.5 | 2.54 | 17.0 | 6.86 | 3.00 | 45.0 | 16.1 | 3.09 | 46.5 |
| `scan_x` | 5.71 | 3.54 | 26.5 | 14.4 | 8.37 | 25.1 | 5.18 | 3.27 | 55.8 | 13.2 | 7.76 | 59.5 |
| `scan_c` | 5.94 | 4.54 | 26.0 | 5.99 | 4.34 | 26.1 | 6.38 | 4.09 | 55.6 | 6.40 | 4.14 | 55.4 |
| `scan` | 5.78 | 4.13 | 25.8 | 6.31 | 4.07 | 28.1 | 6.16 | 3.56 | 60.5 | 6.21 | 4.03 | 59.2 |
| `m06l_x` | 8.08 | 3.78 | 27.9 | 17.0 | 8.02 | 32.1 | 8.49 | 4.07 | 62.3 | 19.3 | 8.69 | 58.8 |
| `m06l_c` | 6.59 | 3.70 | 29.8 | 6.71 | 3.61 | 29.9 | 10.4 | 5.39 | 87.4 | 10.2 | 5.06 | 90.4 |
| `m06l` | 7.62 | 3.81 | 31.7 | 7.76 | 3.78 | 30.0 | 10.6 | 4.63 | 76.4 | 10.1 | 4.86 | 77.5 |
| `m062x_x` | 7.37 | 3.97 | 36.2 | 15.7 | 4.13 | 35.4 | 8.11 | 4.54 | 73.0 | 17.9 | 4.44 | 81.5 |
| `m062x_c` | 6.57 | 3.71 | 29.8 | 6.73 | 3.61 | 29.8 | 10.4 | 5.43 | 87.1 | 10.2 | 5.05 | 91.3 |
| `m062x` | 7.47 | 3.91 | 34.0 | 7.69 | 3.86 | 34.3 | 10.7 | 4.80 | 86.0 | 10.3 | 5.19 | 84.5 |
| `pbe_vdw` | 4.41 | 3.06 | 4.73 | 9.54 | 2.93 | 4.62 | 3.36 | 2.46 | 4.10 | 7.72 | 2.57 | 4.14 |
| `b88_vdw` | 4.63 | 2.56 | 3.83 | 11.0 | 2.54 | 3.44 | 3.25 | 2.24 | 3.55 | 7.71 | 2.29 | 3.86 |
| `wb97x_d` | 16.5 | 10.5 | 63.9 | 16.4 | 10.4 | 63.0 | 5.99 | 3.76 | 42.6 | 6.18 | 3.77 | 41.1 |
| `wb97m_v` | 10.9 | 6.53 | 64.0 | 10.6 | 6.28 | 63.1 | 5.82 | 3.41 | 62.6 | 6.03 | 3.52 | 61.8 |
