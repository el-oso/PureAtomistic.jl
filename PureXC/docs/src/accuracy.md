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

## Known differences

At some spin-polarized points PureXC and Libxc differ by more than 1e-6, for a known reason. A
factor (1 ± ζ)^p is replaced by a constant when 1 ± ζ is below a threshold. Within one rounding
of that threshold, one program keeps the factor and the other replaces it, so their derivatives
differ. These points are excluded from the comparisons above and counted separately in the
constant `KNOWN` of `PureXC/test/libxc/runtests.jl`. Spin-restricted calculations have none.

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

## Speed against Libxc and rustxc

On the x86 computer, in `Float64`, PureXC is 3.33 to 22.75 times faster than Libxc 7.0.0 and
4.59 to 45.44 times faster than rustxc. On Apple silicon it is 1.05 to 9.98 times faster than
Libxc.

A speed-up is the reference program's time divided by PureXC's time on the same computer; above
1 means PureXC is faster. In the plots, x86 is blue circles and Apple silicon orange diamonds.
Each dot is one case: a spin case, a number type (`Float64` or `Float32`) and a highest
derivative order (0, 1 or 2: energy, potential, kernel). The bar spans a functional's cases and
the black tick is their median.

![PureXC speed-up against Libxc on x86 and Apple silicon](assets/purexc_speed_libxc.svg)

![PureXC speed-up against rustxc on x86](assets/purexc_speed_rustxc.svg)

A speed-up compares two programs on one computer, not the two computers. The third plot
compares the computers: PureXC's own time per point in `Float64`. PureXC is faster on Apple
silicon in every `Float64` case measured on both, yet its speed-up there is lower, because Libxc
gains more from that computer. For restricted `lda_x` at order 0, Libxc takes 18.1 ns per point
on x86 and 2.0 ns on Apple silicon; PureXC takes 2.6 and 1.4 ns. The cause of Libxc's gap has
not yet been measured. The x86 record states its processor clock (1970 MHz, read before and after
the run); the Apple silicon record does not, so the times compare the computers as they ran.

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

A full run times every functional, spin case, number type and order 0 to 2 at 10^6 points, in 8
rounds against Libxc alone. These settings shorten it:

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
cache. Both reference libraries are opened with `RTLD_DEEPBIND` on Linux, so that they call the
system libm and not the libopenlibm that Julia has loaded.

### How the times are measured

Each program evaluates 10^6 points of the test grid on one processor core. There are 9
rounds on x86 and 7 on Apple silicon; in each, the programs run in a different order and every
case is timed three times. The speed-up reported is the median over the rounds. A case of order
k computes every order from 0 to k, and PureXC's time includes its input check.

- `Float32` speed-ups divide the reference's `Float64` time by PureXC's `Float32` time, since
  Libxc and rustxc compute in `Float64` only.
- For `pbe` and `b3lyp` the reference evaluates the component functionals and adds them with
  PureXC's weights; `b3lyp` is also timed as Libxc's `hyb_gga_xc_b3lyp`, and the faster counts.
- rustxc has no call that returns orders 0 to 2 together, so its order-2 cases call `exc_vxc`
  and then `fxc`.

### x86 (AMD Ryzen AI 7 350, Linux)

Source: `PureXC/bench/results/libxc_speed_linux.json`, written by `PureXC/bench/libxc_speed.jl`
through `PureXC/bench/remote_speed.sh`. Julia 1.13.4, Libxc 7.0.0 through Libxc.jl 0.3.27,
rustxc (commit 03d7ff0) through Libxc's public C functions, PureXC at commit 261bba4. The
processor clock read 1970 MHz before the run and 1973 MHz after it.
A round starts only when the computer's 1-minute load is at most 4. A round is discarded and run
again when the computer's swap use grew while it ran; 2 rounds were discarded, both for swap growth.

The table gives the lowest and highest median speed-up of each functional over its spin cases
and orders 0 to 2; the result file holds every case. The tests require at least 1.75 against Libxc
and 1.05 against rustxc in every case and round. The lowest values in any round are 3.25
(`Float64`) and 2.41 (`Float32`) against Libxc, and 4.52 and 2.08 against rustxc.

| functional | Float64 vs Libxc | Float64 vs rustxc | Float32 vs Libxc | Float32 vs rustxc |
|---|---|---|---|---|
| `lda_x` | 7.00 to 14.08 | 22.56 to 45.44 | 17.96 to 32.63 | 54.31 to 103.38 |
| `lda_c_pw` | 7.18 to 22.61 | 8.69 to 26.69 | 7.13 to 58.01 | 21.65 to 30.11 |
| `lda_c_pw_mod` | 7.18 to 22.75 | 8.75 to 27.19 | 7.13 to 58.25 | 21.49 to 30.31 |
| `lda_c_vwn` | 3.33 to 7.66 | 4.84 to 20.88 | 7.80 to 19.56 | 12.74 to 51.81 |
| `lda_c_vwn_rpa` | 3.76 to 8.40 | 4.59 to 32.95 | 9.09 to 20.95 | 11.69 to 79.80 |
| `pbe_x` | 3.48 to 7.61 | 13.24 to 24.85 | 7.48 to 16.70 | 26.32 to 55.73 |
| `pbe_c` | 4.48 to 5.49 | 5.18 to 15.09 | 5.25 to 14.01 | 10.04 to 23.77 |
| `pbe` | 4.94 to 5.87 | 7.83 to 17.72 | 5.08 to 14.59 | 8.17 to 32.70 |
| `b88_x` | 4.11 to 7.19 | 7.51 to 15.01 | 9.31 to 16.57 | 17.01 to 37.75 |
| `lyp_c` | 5.04 to 7.22 | 5.85 to 14.54 | 2.43 to 7.89 | 2.10 to 15.73 |
| `b3lyp` | 5.64 to 7.00 | 8.08 to 21.64 | 3.61 to 7.02 | 8.63 to 22.59 |

### Apple silicon (Apple M6, macOS)

Source: `PureXC/bench/results/libxc_speed_mac_532a2e4.json`. Julia 1.13.4, Libxc 7.0.0 through
Libxc.jl, PureXC at commit 532a2e4. This record is older than the x86 one: it covers the six
functionals PureXC had at that commit and Libxc only, and the PureXC code has changed since.

Median speed-up over the rounds; the number after the type is the highest derivative order. The
lowest is 1.05 (`pbe_x`, restricted, `Float64`, order 2).

Spin-restricted:

| functional | Float64, 0 | Float64, 1 | Float64, 2 | Float32, 0 | Float32, 1 | Float32, 2 |
|---|---|---|---|---|---|---|
| `lda_x` | 1.44 | 1.46 | 1.44 | 3.59 | 3.47 | 3.37 |
| `lda_c_pw` | 9.90 | 7.26 | 6.65 | 26.3 | 18.9 | 16.4 |
| `lda_c_pw_mod` | 9.98 | 7.26 | 6.61 | 26.3 | 19.0 | 16.4 |
| `pbe_x` | 1.40 | 1.15 | 1.05 | 3.42 | 2.68 | 2.39 |
| `pbe_c` | 2.04 | 1.46 | 1.58 | 5.18 | 3.84 | 3.74 |
| `pbe` | 1.83 | 1.49 | 1.60 | 5.37 | 3.67 | 1.63 |

Spin-polarized:

| functional | Float64, 0 | Float64, 1 | Float64, 2 | Float32, 0 | Float32, 1 | Float32, 2 |
|---|---|---|---|---|---|---|
| `lda_x` | 2.47 | 2.82 | 4.29 | 5.51 | 6.38 | 9.86 |
| `lda_c_pw` | 4.41 | 3.87 | 3.85 | 10.4 | 8.96 | 8.91 |
| `lda_c_pw_mod` | 4.45 | 3.84 | 3.85 | 10.5 | 9.02 | 8.90 |
| `pbe_x` | 1.53 | 1.40 | 1.11 | 3.55 | 3.16 | 1.32 |
| `pbe_c` | 1.43 | 1.39 | 1.85 | 3.64 | 3.30 | 4.14 |
| `pbe` | 1.56 | 1.49 | 1.17 | 3.82 | 3.47 | 1.21 |
