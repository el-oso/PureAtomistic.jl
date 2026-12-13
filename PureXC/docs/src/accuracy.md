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

## Higher orders

The main test suite compares every functional with the exact value at orders 0 to 10, over
densities, spin polarizations and reduced gradients up to the domain limits. Errors are in
rounding units (`eps`) of the number type: for the LDA relative to the largest entry of each
output, for PBE per entry against the scale of its order. "Measured" is the largest error found
by `PureXC/test/scans/point_bounds.jl`.

LDA (`PureXC/test/lda_tests.jl`):

| orders | allowed | measured |
|---|---|---|
| 0 to 3 | 2100 | a rounding bound, not a measurement |
| 4 to 10 | 1000 | at most 12.5, 15.6, 15.6, 43.5, 43.5, 58.6, 58.6 at orders 4 to 10 |
| `Float32`, PW92, 3 to 10 | 5 | at most 0.49 |

PBE (`PureXC/test/pbe_tests.jl`):

| orders | allowed | measured |
|---|---|---|
| 0 to 3 | 760 (`pbe_x`), 7800 (`pbe_c`) | a rounding bound, not a measurement |
| 4 to 7 | 300 | at most 29.9 (polarized `pbe_x`, order 6; `pbe_c` 20.5) |
| 8 to 10 | 700 | at most 69.8 (restricted `pbe_c`, order 10; `pbe_x` 40.2) |
| `Float32`, 4 to 10 | 5 | at most 0.50 (polarized `pbe_c`, order 4; `pbe_x` 0.47) |

The `Float32` rows are orders computed in `Float64` and rounded once (see
[Evaluation](evaluation.md)). The bounds also hold near full spin polarization.

`lda_c_pz` is held to the LDA bounds above (`PureXC/test/pz_tests.jl`). `p86_c`, `mpw91_x`,
`b2plyp`, `dsd_pbep86` and `mpw2plyp` are held per entry at orders 0 to 10, in `Float64` and
`Float32`: in `Float64` every entry within 1e-6 relative of its own exact value, in `Float32`
within a count of `Float32` rounding units set by the number of roundings and the condition of
the entry (the `PerEntry` module of `PureXC/test/per_entry_tests.jl`, used by `p86_tests.jl`,
`mpw91_tests.jl` and `double_hybrid_tests.jl`). An entry of a sum is held to 1e-6 where its
terms are less than 1e9 times larger than the sum (see "Entries of a sum near its own zero").

## Speed against Libxc and rustxc

In `Float64`, PureXC is 4.33 to 30.4 times faster than Libxc 7.0.0 and 3.49 to 91.2 times faster
than rustxc on the x86 computer, and 1.79 to 12.2 times faster than Libxc and 1.48 to 30.1 times
faster than rustxc on Apple silicon (the lowest and highest median speed-up over the 102
`Float64` cases of 17 functionals).

A speed-up is the reference program's time divided by PureXC's time on the same computer; above
1 means PureXC is faster. In the plots, x86 is blue circles and Apple silicon orange diamonds.
Each dot is one case: a spin case, a number type (`Float64` or `Float32`) and a highest
derivative order (0, 1 or 2: energy, potential, kernel). The bar spans a functional's cases and
the black tick is their median.

![PureXC speed-up against Libxc on x86 and Apple silicon](assets/purexc_speed_libxc.svg)

![PureXC speed-up against rustxc on x86 and Apple silicon](assets/purexc_speed_rustxc.svg)

A speed-up compares two programs on one computer, not the two computers. The third plot
compares the computers: PureXC's own time per point in `Float64`. For restricted `lda_x` at
order 0, Libxc takes 6.3 ns per point on x86 and 2.2 ns on Apple silicon; PureXC takes 0.68 and
1.03 ns. The cause of Libxc's gap between the computers has not been measured. The x86 record
states its processor clock (4767 MHz before the run and 4784 MHz after it); the Apple silicon
record does not, so the times compare the computers as they ran.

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
case is timed three times. The tables report the median speed-up over the rounds; the gate uses the minimum over the rounds. A case of order
k computes every order from 0 to k, and PureXC's time includes its input check.

- `Float32` speed-ups divide the reference's `Float64` time by PureXC's `Float32` time, since
  Libxc and rustxc compute in `Float64` only.
- For the composites `pbe`, `b3lyp`, `b2plyp`, `dsd_pbep86` and `mpw2plyp` the reference evaluates
  the component functionals and adds them with PureXC's weights, and also its own functional
  where it has one (`hyb_gga_xc_b3lyp`, for example); the faster counts.
- rustxc has no call that returns orders 0 to 2 together, so its order-2 cases call `exc_vxc`
  and then `fxc`.

### x86 (AMD Ryzen AI 7 350, Linux)

Source: `PureXC/bench/results/libxc_speed_linux.json`, written by `PureXC/bench/libxc_speed.jl`
through `PureXC/bench/remote_speed.sh`. Julia 1.13.5, Libxc 7.0.0 built with `-O3 -march=native`
and linked to AMD AOCL-LibM 6.0.0 (label `7.0.0_O3_march=native_aocl-libm-6.0.0`), rustxc
(commit 03d7ff0, glibc's libm) through Libxc's public C functions, PureXC at commit b994f69.
The processor clock read 4767 MHz before the run and 4784 MHz after it. 3 rounds were kept and
none discarded; a round starts only when the computer's 1-minute load is at most 4.

The targets are at least 1.75 against Libxc and at least 1.05 against rustxc in every case, on
the minimum over the kept rounds; all 204 cases (17 functionals, 2 spin cases, orders 0 to 2,
`Float64` and `Float32`) meet them against both references. The rustxc goal of 2.0 is reported
per case in the record. The lowest minima over the kept rounds are 4.27 (`Float64`) and 5.37
(`Float32`) against Libxc, and 3.46 and 5.67 against rustxc. The tables give the median
speed-up over the rounds of every case; `res` and `pol` are the spin-restricted and
spin-polarized cases and `k` the highest derivative order.

Against Libxc:

| functional | res F64 k=0 | res F64 k=1 | res F64 k=2 | res F32 k=0 | res F32 k=1 | res F32 k=2 | pol F64 k=0 | pol F64 k=1 | pol F64 k=2 | pol F32 k=0 | pol F32 k=1 | pol F32 k=2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `lda_x` | 9.19 | 7.36 | 9.99 | 18.5 | 15.3 | 24.2 | 13.7 | 12.2 | 21.7 | 27.4 | 24.3 | 48.3 |
| `lda_c_pw` | 28.1 | 21.4 | 30.4 | 77.0 | 51.5 | 29.7 | 14.0 | 10.0 | 12.1 | 34.7 | 23.5 | 12.4 |
| `lda_c_pw_mod` | 28.0 | 20.9 | 30.2 | 74.6 | 50.6 | 29.9 | 13.9 | 9.97 | 12.3 | 34.7 | 23.4 | 12.4 |
| `lda_c_vwn` | 11.4 | 10.9 | 18.9 | 29.9 | 27.6 | 50.7 | 5.92 | 5.95 | 11.3 | 14.9 | 14.8 | 26.9 |
| `lda_c_vwn_rpa` | 9.87 | 8.83 | 17.4 | 24.4 | 21.9 | 42.2 | 5.68 | 5.49 | 9.92 | 14.0 | 12.9 | 23.1 |
| `pbe_x` | 5.86 | 4.33 | 5.75 | 12.3 | 9.13 | 12.1 | 9.99 | 7.19 | 9.52 | 22.1 | 15.0 | 20.4 |
| `pbe_c` | 8.94 | 5.25 | 8.35 | 23.4 | 13.5 | 8.30 | 5.73 | 5.07 | 7.20 | 15.4 | 11.9 | 7.31 |
| `pbe` | 8.13 | 5.43 | 7.87 | 19.8 | 5.51 | 7.90 | 7.49 | 5.43 | 8.19 | 17.5 | 5.49 | 8.31 |
| `b88_x` | 6.58 | 4.45 | 6.04 | 17.1 | 10.0 | 15.3 | 8.58 | 6.60 | 7.55 | 21.7 | 14.3 | 18.5 |
| `lyp_c` | 7.37 | 7.09 | 11.5 | 6.80 | 7.79 | 11.1 | 7.78 | 6.72 | 9.70 | 11.7 | 8.70 | 9.98 |
| `b3lyp` | 8.70 | 6.74 | 11.2 | 16.4 | 12.9 | 10.7 | 7.57 | 6.90 | 10.2 | 16.2 | 11.6 | 10.3 |
| `b2plyp` | 7.42 | 6.18 | 8.61 | 11.7 | 9.41 | 8.10 | 9.04 | 6.93 | 9.56 | 15.6 | 10.5 | 9.47 |
| `lda_c_pz` | 11.1 | 8.88 | 15.0 | 28.6 | 22.6 | 35.9 | 8.59 | 5.71 | 7.37 | 20.2 | 13.2 | 16.1 |
| `p86_c` | 12.2 | 8.70 | 12.7 | 31.0 | 21.1 | 12.1 | 7.70 | 5.77 | 6.59 | 18.7 | 12.8 | 6.77 |
| `mpw91_x` | 8.24 | 7.53 | 10.8 | 21.1 | 19.8 | 10.6 | 8.61 | 7.37 | 10.3 | 21.5 | 19.2 | 11.2 |
| `dsd_pbep86` | 10.5 | 7.51 | 10.1 | 23.5 | 17.1 | 9.68 | 8.76 | 6.14 | 8.43 | 20.6 | 13.9 | 8.48 |
| `mpw2plyp` | 7.19 | 8.04 | 11.8 | 14.9 | 14.5 | 12.0 | 8.96 | 7.36 | 10.7 | 17.5 | 13.1 | 11.3 |

Against rustxc:

| functional | res F64 k=0 | res F64 k=1 | res F64 k=2 | res F32 k=0 | res F32 k=1 | res F32 k=2 | pol F64 k=0 | pol F64 k=1 | pol F64 k=2 | pol F32 k=0 | pol F32 k=1 | pol F32 k=2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `lda_x` | 9.18 | 5.79 | 7.31 | 18.5 | 12.1 | 17.6 | 8.56 | 10.4 | 10.9 | 17.2 | 21.4 | 24.5 |
| `lda_c_pw` | 15.6 | 10.4 | 18.5 | 40.8 | 25.2 | 18.3 | 9.62 | 6.43 | 11.4 | 23.8 | 15.2 | 11.5 |
| `lda_c_pw_mod` | 15.6 | 10.4 | 18.5 | 41.0 | 25.3 | 18.3 | 9.60 | 6.47 | 11.5 | 23.9 | 15.1 | 11.6 |
| `lda_c_vwn` | 9.84 | 7.80 | 11.8 | 25.8 | 20.0 | 31.9 | 6.68 | 14.5 | 15.9 | 17.0 | 35.9 | 37.7 |
| `lda_c_vwn_rpa` | 9.39 | 7.28 | 11.8 | 23.2 | 18.1 | 29.0 | 9.73 | 21.6 | 23.7 | 24.1 | 52.5 | 55.8 |
| `pbe_x` | 9.44 | 4.73 | 7.18 | 20.0 | 9.99 | 15.4 | 7.41 | 4.58 | 6.78 | 16.2 | 9.48 | 14.6 |
| `pbe_c` | 9.95 | 5.43 | 9.57 | 25.8 | 13.7 | 9.54 | 8.64 | 6.29 | 9.35 | 22.8 | 15.2 | 9.48 |
| `pbe` | 9.49 | 5.72 | 9.38 | 23.2 | 5.68 | 9.29 | 9.37 | 5.87 | 9.29 | 21.9 | 5.95 | 9.34 |
| `b88_x` | 6.38 | 3.67 | 5.42 | 16.6 | 8.24 | 13.8 | 5.02 | 3.49 | 5.02 | 12.6 | 7.49 | 12.5 |
| `lyp_c` | 9.79 | 8.39 | 14.1 | 9.06 | 9.21 | 13.7 | 8.63 | 6.23 | 9.71 | 12.9 | 8.18 | 10.1 |
| `b3lyp` | 8.83 | 6.09 | 9.98 | 16.4 | 11.7 | 9.40 | 7.94 | 10.6 | 12.2 | 16.9 | 18.2 | 12.4 |
| `b2plyp` | 8.18 | 6.14 | 9.23 | 12.7 | 9.34 | 8.59 | 7.28 | 5.18 | 8.13 | 12.7 | 7.84 | 8.15 |
| `lda_c_pz` | 12.2 | 7.18 | 26.4 | 31.4 | 18.3 | 62.1 | 11.1 | 17.5 | 91.2 | 26.4 | 41.4 | 203.8 |
| `p86_c` | 15.0 | 7.95 | 44.3 | 38.7 | 19.2 | 40.7 | 15.2 | 7.65 | 73.9 | 36.2 | 16.8 | 76.7 |
| `mpw91_x` | 7.03 | 4.60 | 24.5 | 18.3 | 12.1 | 24.0 | 5.96 | 4.66 | 56.0 | 15.1 | 12.9 | 62.0 |
| `dsd_pbep86` | 13.0 | 7.33 | 28.6 | 30.0 | 16.6 | 28.0 | 12.6 | 6.85 | 56.1 | 29.0 | 14.8 | 57.2 |
| `mpw2plyp` | 6.99 | 6.25 | 22.8 | 14.1 | 11.4 | 23.1 | 7.34 | 5.64 | 38.5 | 14.3 | 10.0 | 40.3 |

### Apple silicon (Apple M6, macOS)

Source: `PureXC/bench/results/libxc_speed_mac.json`. Julia 1.13.5, Libxc 7.0.0 built with
`-O3 -mcpu=native` (label `7.0.0_O3_mcpu=native`), rustxc (commit 03d7ff0) through Libxc's public
C functions, PureXC at commit b994f69. The record does not state a processor clock. 3 rounds
were kept and none discarded.

All 204 cases meet the targets of at least 1.75 against Libxc and 1.05 against rustxc on the
minimum over the kept rounds. The lowest minima are 1.79 (`Float64`, `pbe`, spin-polarized,
order 1) and 2.08 (`Float32`) against Libxc, and 1.47 (`Float64`, `pbe_c`, spin-restricted,
order 1) and 1.52 (`Float32`) against rustxc. Median speed-up over the rounds:

Against Libxc:

| functional | res F64 k=0 | res F64 k=1 | res F64 k=2 | res F32 k=0 | res F32 k=1 | res F32 k=2 | pol F64 k=0 | pol F64 k=1 | pol F64 k=2 | pol F32 k=0 | pol F32 k=1 | pol F32 k=2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `lda_x` | 2.09 | 1.84 | 2.41 | 3.97 | 3.71 | 5.80 | 3.05 | 3.46 | 6.61 | 5.74 | 6.83 | 15.2 |
| `lda_c_pw` | 11.6 | 9.50 | 12.2 | 30.7 | 22.8 | 11.9 | 5.63 | 4.04 | 4.55 | 13.4 | 8.95 | 4.43 |
| `lda_c_pw_mod` | 11.6 | 9.50 | 12.2 | 30.7 | 22.8 | 11.9 | 5.60 | 4.06 | 4.56 | 13.5 | 8.91 | 4.43 |
| `lda_c_vwn` | 5.43 | 5.42 | 7.79 | 13.3 | 12.8 | 20.6 | 2.63 | 2.65 | 4.74 | 6.16 | 6.17 | 10.4 |
| `lda_c_vwn_rpa` | 2.67 | 3.36 | 5.64 | 6.37 | 7.92 | 14.0 | 1.81 | 1.97 | 3.01 | 4.01 | 4.15 | 7.09 |
| `pbe_x` | 2.30 | 1.84 | 1.94 | 5.04 | 3.34 | 4.16 | 2.10 | 1.92 | 2.68 | 5.00 | 4.03 | 5.74 |
| `pbe_c` | 3.30 | 2.14 | 2.75 | 8.32 | 5.06 | 2.72 | 2.37 | 1.96 | 2.97 | 6.13 | 4.47 | 2.93 |
| `pbe` | 3.29 | 2.10 | 2.69 | 7.82 | 2.11 | 2.71 | 2.50 | 1.79 | 2.95 | 6.16 | 2.08 | 3.12 |
| `b88_x` | 3.97 | 2.27 | 2.39 | 9.58 | 5.12 | 5.92 | 3.00 | 2.27 | 2.48 | 7.57 | 5.20 | 6.17 |
| `lyp_c` | 2.43 | 2.59 | 4.06 | 2.44 | 2.88 | 3.89 | 2.31 | 2.08 | 3.60 | 3.36 | 2.94 | 3.63 |
| `b3lyp` | 3.28 | 2.81 | 4.73 | 5.58 | 4.81 | 4.64 | 2.57 | 2.21 | 3.67 | 5.17 | 4.20 | 3.77 |
| `b2plyp` | 3.78 | 2.42 | 3.00 | 4.90 | 3.77 | 2.93 | 2.93 | 2.25 | 3.36 | 5.31 | 3.88 | 3.38 |
| `lda_c_pz` | 3.63 | 3.63 | 5.11 | 9.54 | 8.88 | 12.5 | 2.57 | 2.14 | 2.35 | 6.03 | 4.49 | 5.05 |
| `p86_c` | 3.84 | 3.52 | 4.24 | 10.7 | 7.73 | 4.13 | 2.30 | 1.94 | 2.36 | 5.92 | 4.28 | 2.35 |
| `mpw91_x` | 3.10 | 2.35 | 2.88 | 7.94 | 5.82 | 2.73 | 2.40 | 2.25 | 2.95 | 6.28 | 5.75 | 3.12 |
| `dsd_pbep86` | 3.71 | 2.98 | 3.38 | 8.77 | 6.33 | 3.39 | 2.39 | 2.03 | 2.95 | 6.14 | 4.40 | 2.90 |
| `mpw2plyp` | 3.00 | 2.49 | 3.18 | 5.46 | 4.31 | 3.22 | 2.39 | 2.10 | 3.64 | 5.23 | 4.16 | 3.72 |

Against rustxc:

| functional | res F64 k=0 | res F64 k=1 | res F64 k=2 | res F32 k=0 | res F32 k=1 | res F32 k=2 | pol F64 k=0 | pol F64 k=1 | pol F64 k=2 | pol F32 k=0 | pol F32 k=1 | pol F32 k=2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `lda_x` | 3.79 | 2.82 | 3.71 | 7.76 | 5.80 | 8.92 | 3.49 | 5.17 | 5.00 | 7.14 | 10.6 | 11.6 |
| `lda_c_pw` | 4.27 | 3.41 | 7.28 | 11.2 | 8.19 | 7.09 | 3.42 | 2.84 | 4.87 | 8.06 | 6.24 | 4.79 |
| `lda_c_pw_mod` | 4.23 | 3.43 | 7.29 | 11.2 | 8.24 | 7.10 | 3.41 | 2.85 | 4.87 | 8.07 | 6.24 | 4.77 |
| `lda_c_vwn` | 4.23 | 3.64 | 4.93 | 10.3 | 8.69 | 13.0 | 2.88 | 5.72 | 6.40 | 6.81 | 13.6 | 14.3 |
| `lda_c_vwn_rpa` | 1.95 | 1.69 | 2.78 | 4.66 | 3.98 | 6.88 | 4.69 | 9.50 | 8.78 | 10.5 | 20.2 | 21.0 |
| `pbe_x` | 3.43 | 2.19 | 3.17 | 7.51 | 3.99 | 6.83 | 2.79 | 1.91 | 2.87 | 6.58 | 4.01 | 6.13 |
| `pbe_c` | 2.34 | 1.48 | 2.66 | 5.94 | 3.49 | 2.66 | 2.96 | 2.48 | 3.60 | 7.67 | 5.67 | 3.56 |
| `pbe` | 2.71 | 1.62 | 2.90 | 6.41 | 1.63 | 2.93 | 3.17 | 2.15 | 3.51 | 7.80 | 2.50 | 3.70 |
| `b88_x` | 3.91 | 2.01 | 2.60 | 9.36 | 4.51 | 6.37 | 2.74 | 1.66 | 2.24 | 6.75 | 3.74 | 5.52 |
| `lyp_c` | 1.52 | 2.12 | 4.36 | 1.52 | 2.35 | 4.18 | 1.67 | 1.54 | 3.21 | 2.43 | 2.17 | 3.25 |
| `b3lyp` | 2.84 | 2.11 | 4.12 | 4.83 | 3.62 | 4.05 | 3.60 | 4.17 | 5.00 | 7.26 | 7.93 | 5.12 |
| `b2plyp` | 3.29 | 2.08 | 3.24 | 4.26 | 3.23 | 3.16 | 2.45 | 1.66 | 3.02 | 4.41 | 2.84 | 3.04 |
| `lda_c_pz` | 2.75 | 2.05 | 5.28 | 7.21 | 5.00 | 13.0 | 4.12 | 6.36 | 30.1 | 10.1 | 13.9 | 68.1 |
| `p86_c` | 3.89 | 2.70 | 11.9 | 10.8 | 5.91 | 11.7 | 4.67 | 2.84 | 26.5 | 12.1 | 6.17 | 26.3 |
| `mpw91_x` | 3.11 | 2.52 | 10.5 | 7.97 | 6.24 | 9.96 | 2.33 | 2.29 | 23.0 | 6.07 | 5.83 | 24.4 |
| `dsd_pbep86` | 4.17 | 2.58 | 8.55 | 9.81 | 5.49 | 8.55 | 4.32 | 2.62 | 21.5 | 11.1 | 5.61 | 21.0 |
| `mpw2plyp` | 2.74 | 2.47 | 8.64 | 4.98 | 4.28 | 8.72 | 2.15 | 1.92 | 17.0 | 4.70 | 3.81 | 17.4 |
