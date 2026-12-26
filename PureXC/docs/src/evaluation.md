# Evaluation

This page describes how PureXC obtains derivatives, which number type it computes in, and what
the array functions check before they write a result.

## Derivatives

PureXC obtains every derivative by automatic differentiation. Each functional defines one
function, its energy per volume. PureXC evaluates that function once on Taylor numbers, with one
variable per input (ρ, or ρα and ρβ, and the σ components), and reads every partial derivative
up to order k from the resulting series.

Each input x enters the series as x + s·u with a scale s, so that the series coefficients stay
of moderate size whatever the size of x. By default the scale of a density is
max(|x|, n_thr, floatmin), and the scale of a σ component is the larger of |x| and the σ at
which the reduced gradient is 1; PW92 and the PBE functionals define their own scales. The scale
changes only how the series is stored, not the derivatives.

## Number type of a Float32 calculation

A `Float32` functional given `Float32` inputs is computed in `Float32` up to the derivative
order in the table. Above that order it is computed in `Float64`, and each output is rounded
once to `Float32`.

| functional | evaluated in Float32 up to order |
|---|---|
| `lda_x` | 10 |
| `lda_c_pw`, `lda_c_pw_mod` | 1 |
| `lda_c_vwn`, `lda_c_vwn_rpa`, `lda_c_pz` | 2 |
| `pbe_x` | 3 |
| `pbe_c`, `lyp_c`, `p86_c`, `mpw91_x` | 1 |
| `b88_x` | 2 |
| `tpss_x`, `tpss_c` | 0 |
| `scan_x` | 1 |
| `scan_c` | none: every order in Float64 |
| `scan` | none: every order in Float64 |
| `b3lyp`, `b2plyp`, `dsd_pbep86`, `mpw2plyp` | 1 |
| any other `XC`, including `pbe` and `tpss` | 0 |

[`pbe_x`](@ref) has two forms of one formula. In `Float64`, up to order 3 and where every σ is at most 2^64, its outputs come from the
code generated from `PureXC/math/gga/pbe_x.toml`. All other points, those evaluated in `Float32` and those of order 4 and above come
from a form written by hand, whose series stay in range at every gradient. The choice is made for each point, by the same rule in the
array call, in the call for one point and on a graphics card. The two forms differ in the last bits.

The order in the table (`_float32_max_order` in the source) is the largest measured order at
which every output stays within its error bound when computed purely in `Float32`, and at which
every bound is below a relative error of 1. `PureXC/test/scans/point_float32_order.jl` measures
it for each output. The bound allows for how strongly an output depends on its inputs, counted
in the variables that the evaluation forms exactly from the inputs: for spin-polarized `pbe_c`
these are (n_α, n_β, σ_tot), wherever σ_tot = σαα + 2σαβ + σββ, formed in `Float32`, is exact
(see [Accuracy](accuracy.md), "Entries not determined by Float32 inputs").

Above these orders the mixed partial derivatives spread over many orders of magnitude (at
(1, 1e-6), the order-9 derivatives of `lda_c_pw` range from 19.8 to 1.4e48), so intermediate
numbers overflow `Float32` even where the output fits. An output beyond `floatmax(Float32)`
becomes the infinity of its sign. The choice depends only on the number types, so it is made
once, before the calculation runs.

An [`XC`](@ref) evaluates each term in that term's own number type (every term in `Float64`
when a `Float32` XC is above its order in the table), adds the weighted terms in the widest of those types and
rounds each output once. If the terms were rounded first, two terms beyond `floatmax(Float32)`
with opposite signs would give `Inf - Inf = NaN` where their sum fits.

The order of an XC is measured on the XC itself, not taken from its terms. For `pbe(Float32)` at
order 1 (potential), `vsigma` of `pbe_x` and of `pbe_c` cancel at small reduced gradient
(μ = βπ²/3), so that 7550 restricted and 1490 polarized outputs have `Float32` bounds of at
least 1/eps(Float32) relative through the cancellation of the sum alone
(`PureXC/test/scans/xc_float32_order.jl`).

## Arrays of points

[`xc_evaluate!`](@ref) works in this order:

1. it checks that the axes of the arrays match and that the output fields are the expected ones;
2. it checks that no view lies outside its parent array, and that no output shares memory with
   an input or another output;
3. it evaluates the points, checking each input point in the same pass;
4. if an input point is invalid, it throws an error that names the first such point.

Errors of steps 1 and 2 leave the output arrays untouched. After an invalid input point (step 4)
the contents of the output arrays are unspecified: some or all points may have been written.

**Shared memory.** No output may share memory with an input or another output, and no output may
receive results from two points at one memory location. Otherwise `xc_evaluate!` throws
`ArgumentError("xc: an output shares memory with an input or another output")` before writing
anything. The test is exact for an `Array` and for views of an `Array` selected by integers and
ranges, so separate rows or blocks of columns of one matrix are accepted. Any other array type
that uses the same storage as another argument is rejected, even when the elements it reaches
are separate. The full rule is in the documentation of [`xc_evaluate!`](@ref).

## Notes for developers

- **Rounding of series products.** PureTaylor accumulates each coefficient of a product as a
  chain of `fma` calls (`_fma`): one rounding per step for the IEEE number types and `BigFloat`,
  and the plain `x*y + z` for other coefficient types. `muladd` would let the compiler decide at
  each place whether to fuse, so the same code could round differently depending on how it is
  compiled; with `fma` every path gives identical results.
- **Inlining.** The Taylor operations on series of at most 55 coefficients up to order 2
  (the largest series PureXC evaluates there) and 21 above are forced inline, so
  that the loop over points contains no function call and vectorizes. Larger series are left to
  the compiler, since forced inlining of them costs compile time that grows with the order.
- **Input check.** The check of the input points first runs a branch-free test over all points,
  which vectorizes, and walks the points again with the throwing check only when one fails.
- **Fast path for plain arrays.** When every input and output is an `Array` of IEEE numbers, the
  loop over points reads and writes through raw pointers under `@simd ivdep`. The shared-memory
  check is what makes this sound: it has established that the iterations write separate memory.
  Every other array type (views, `OffsetArray`, `reshape`, other wrappers) takes the generic
  loop over the point axis, with the same results.
- **Finding shared memory.** `xc_evaluate!` follows every argument through `parent` to its root
  array and compares the roots. An array type with no known address range is compared by
  `Base.dataids`. The documentation of [`xc_evaluate!`](@ref) states what an array type must
  define for its memory to be seen.
- **No allocation, stable types.** `xc_derivatives`, `energy_density` and `xc_evaluate!`
  allocate no memory and are type-stable. The module ends with the two statements
  `@strict_policy (:typestable, :noboxing)` and `@strict_policy :noalloc only = r"!$"` of
  StrictMode (0.5.28 or later): every function is type-stable and free of boxing, and every
  function whose name ends in `!` allocates nothing. PureXC has no exemptions; `xc_outputs` and
  its helper `_outputs_like` return new arrays, and their names have no `!`.
- **Trimmed programs.** `energy_density`, `xc_derivatives` and `xc_evaluate!` at order 2 pass
  TrimCheck for every functional in `Float64` and `Float32`. The program
  `PureXC/juliac/entry.jl`, which evaluates `pbe()`, `b3lyp()` and `dsd_pbep86()` with
  `xc_evaluate!`, builds with
  `juliac --trim=safe` and writes the same output as the untrimmed run, bit for bit.
- **Interface of a functional.** The methods a functional type must define (`family`, `kind`,
  `_with_number_type`, `_float32_max_order`, and `_energy_density` and `_cutoff` for each spin
  case) are TypeContracts (0.14.7 or later) contracts of [`AbstractFunctional`](@ref),
  [`AbstractLDA`](@ref), [`AbstractGGA`](@ref) and [`AbstractMGGA`](@ref); `check_contract` reports a missing method.
