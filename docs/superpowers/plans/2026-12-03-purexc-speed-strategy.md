# PureXC speed strategy (2026-12-03)

Goal (user): every timed cell at least 2.0x faster than Libxc and at least 1.05x faster than
rustxc (2x as the aim), with derivatives by forward-mode AD through PureTaylor, generic over
Float32/Float64/Taylor at any order, no `@inbounds` without a measured end-to-end need, no
fast-math, zero StrictMode exemptions, and the 1e-6 per-entry Float64 accuracy floor untouched.

This is a read-only investigation of `purexc-blyp` at ddcd174 plus small throwaway probes. No
tracked file was changed. No Libxc or rustxc source was opened; Libxc was only called through
the existing bench.

## 0. What was measured, and how far to trust it

All numbers: Apple M6, Julia 1.13.4, one thread, 100 000 points drawn from the oracle grid as
`bench/libxc_speed.jl` draws them, minimum over repeats, arms interleaved inside one process.
The machine was running two other jobs (a second speed bench and a three-thread test run), so
absolute times moved by up to 50 % between runs; the ratios below come from arms interleaved in
the same process and were stable to a few percent.

Not measured at all: anything on x86, anything against rustxc, any polarized prototype, any
fused composite. Those are marked "unverified" where they appear.

The Libxc reference times come from `bench/libxc_speed.jl` (six functionals, 20 rounds). Every
round was discarded by the bench's own calibration check (the machine was too busy for its
tolerance even at 15 %/8 %), so the table uses the minimum time per cell over the 20 discarded
rounds for each arm. Treat the Libxc column as good to roughly 5–10 %.

### 0.1 Where the Float64 cells stand at ddcd174

Speed-up = Libxc time / PureXC time (above 1 = PureXC faster). ns per point.

| cell | PureXC | Libxc | speed-up | time needed for 2.0x |
|---|---|---|---|---|
| lda_x restricted k=0 / 1 / 2 | 1.42 / 1.87 / 2.41 | 2.07 / 2.74 / 3.45 | 1.45 / 1.46 / 1.43 | 1.03 / 1.37 / 1.72 |
| lda_x polarized k=0 / 1 / 2 | 3.20 / 4.33 / 5.62 | 7.25 / 11.34 / 24.91 | 2.26 / 2.62 / 4.43 | met |
| lda_c_vwn_rpa restricted | 11.63 / 13.97 / 15.14 | 17.96 / 25.23 / 39.09 | 1.54 / 1.81 / 2.58 | 8.98 / 12.6 / met |
| lda_c_vwn_rpa polarized | 24.89 / 28.83 / 35.30 | 24.64 / 32.60 / 51.23 | **0.99** / 1.13 / 1.45 | 12.3 / 16.3 / 25.6 |
| pbe_x restricted | 4.25 / 7.49 / 12.24 | 6.06 / 8.85 / 13.26 | 1.43 / 1.18 / **1.08** | 3.03 / 4.42 / 6.63 |
| pbe_x polarized | 9.18 / 15.32 / 27.11 | 13.32 / 21.13 / 44.20 | 1.45 / 1.38 / 1.63 | 6.66 / 10.6 / 22.1 |
| b88_x restricted | 7.11 / 14.33 / 23.09 | 18.57 / 22.02 / 31.77 | 2.61 / 1.54 / 1.38 | met / 11.0 / 15.9 |
| b88_x polarized | 14.84 / 24.01 / 53.48 | 29.07 / 40.38 / 70.62 | 1.96 / 1.68 / 1.32 | 14.5 / 20.2 / 35.3 |
| lyp_c restricted | 5.42 / 8.71 / 12.06 | 9.04 / 15.82 / 28.39 | 1.67 / 1.82 / 2.35 | 4.52 / 7.91 / met |
| lyp_c polarized | 11.29 / 20.45 / 37.10 | 18.17 / 37.97 / 93.29 | 1.61 / 1.86 / 2.51 | 9.09 / 19.0 / met |
| b3lyp restricted | 23.67 / 29.61 / 51.95 | 52.14 / 70.49 / 108.2 | 2.20 / 2.38 / 2.08 | met (thin at k=2) |
| b3lyp polarized | 49.76 / 66.75 / 117.6 | 81.01 / 131.7 / 281.3 | 1.63 / 1.97 / 2.39 | 40.5 / 65.9 / met |

Two corrections to the picture this investigation was handed:

- **B3LYP is no longer below Libxc.** The 0.70–0.80 figures predate 58268e2 ("Speed up b88_x,
  lyp_c and the weighted sums of an XC"). At ddcd174 b3lyp is 1.6–2.4x. The "15 ns of composite
  overhead" is gone: restricted k=0 b3lyp (23.7) is below the sum of its four terms timed alone
  (about 26–34, each carrying its own validation pass).
- **The worst cells are now VWN-RPA polarized (0.99, 1.13) and pbe_x restricted (1.08, 1.18).**
  Every Float32 cell measured is already at 1.4–9.8x; the ones below 2 are lyp_c (1.42–1.76 at
  k = 0, 1). The low LYP Float32 figures are probably the Float32 population, where many grid
  points fall under the density at which LYP takes its flagged path; I did not confirm that.

### 0.2 The point loop is already SIMD across grid points

The existing design is the "SIMD across points" idea, done through LLVM's loop vectorizer:
branch-free scalar kernels (`fast_log`, `fast_exp`, `fast_cbrt`, `ifelse` selects) under
`@simd ivdep` over raw pointers. Checked by reading the optimized IR of `_evaluate_points!`
for every one of the 72 cells above: all Float64 loops contain `<2 x double>` code and all
pure-Float32 loops `<4 x float>`; the polarized loops are vectorized as interleaved groups
(widths 4, 6, 8, 12). The exceptions are the Float32 cells above `_float32_max_order`
(lyp_c and b3lyp at k=2), which run widened to Float64.

So on this Mac the vector width is 2 Float64 lanes and that is already being used. What is
left on Apple Silicon is the amount of work per point and the number of passes over the data,
not more vectorization. On x86 the same code should get 4 (AVX2) or 8 (AVX-512) lanes;
that is unverified (section 4).

Cost of the vectorized elementary kernels here (ns per point, L1-resident, inside their
domain):

| | Float64 | Float32 | Base scalar Float64 |
|---|---|---|---|
| divide | 0.12 | 0.07 | |
| `fast_sqrt` | 0.22 | 0.12 | |
| `fast_invcbrt` | 0.66 | 0.23 | |
| `fast_cbrt` | 1.00 | 0.44 | 2.21 |
| `fast_log` / `fast_log1p` | 1.15 / 0.93 | 0.31 / 0.42 | 2.45 / 2.62 |
| `fast_exp` | 0.62 | not timed in domain | 2.00 |
| `fast_atan` | 1.53 | 0.64 | |

`fast_exp` is not a problem (an even/odd two-chain form measured the same, 0.63). The cube
root is the one that matters: lda_x is essentially one of them, and Libxc's whole lda_x point
costs 2.07 ns.

## 1. Findings that set the ranking

**F1. The validation pass is 8–44 % of every GGA cell.** `xc_evaluate!` runs `_inputs_ok`
over all points before the point loop. Measured alone (ns per point, Float64):

| | restricted k=0/1/2 | polarized k=0/1/2 | share of the cell |
|---|---|---|---|
| lda_x | 0.21–0.28 | 0.42 | 10–15 % |
| pbe_x | 1.82 / 1.82 / 3.04 | 4.06 / 6.32 / 5.51 | 20–44 % |
| b88_x | 1.88 / 2.27 / 1.84 (full call minus point loop) | 3.94 / 4.01 / 4.16 | 8–27 % |
| lyp_c | 1.99 / 2.19 / 3.15 | 3.54 / 3.36 / 3.36 | roughly 10–35 % (noisy run) |
| b3lyp | 4.89 / 4.87 / 3.39 | 6.59 / 6.98 / 6.38 | 5–21 % |

It recomputes a cube root and square roots per point that the kernel computes again, once per
GGA term of an XC. LYP additionally runs `_any_raised` as a third pass (visible as a call in
its IR; cost not separated).

**F2. Each term forms its own powers of the density.** b88_x forms `_pow43` and `_powm43` as
two power series, plus a cube root for the σ seed, plus one in validation, plus one in
`_seeds_raised` (Float64 k=1). pbe_x forms three power series (`_pow43`, `_powm43`, `_pow23`).
One `fast_invcbrt` series m = n^(-1/3) gives all of them by products: n^(4/3) = n²·m²,
n^(-4/3) = m⁴, n^(2/3) = n·m.

**F3. Two forms computed and selected at every point.** pbe_x (x ≤ 1 and x > 1), b88's h
(centered polynomial and recurrence), VWN's G (series and direct). With 2 lanes, computing
both sides of a select can cost what vectorization gains. Measured in place: for b88_x the
second form of h costs 16–19 % of the one-pass kernel (9.63 against 8.14 ns at k=1, 15.9
against 13.4 at k=2, recurrence alone as a timing arm). For VWN, Task 6's own table shows the
regrouped form made the Float64 k=0 and k=1 cells of lda_c_vwn 15–34 % slower (baseline/new
0.66–0.85) and those of lda_c_vwn_rpa 0–16 % slower (0.84–1.02), to bring an error of 159 eps
down to 20 eps. Both errors are nine orders of magnitude inside the 1e-6 Float64 floor; the
forms exist for the eps-counted bounds and for Float32.

**F4. Streaming SME vectors are slower than NEON for this kind of work** (section 3).

## 2. Prototypes

Each prototype is a single loop over the points that folds the input test into the kernel,
uses one `fast_invcbrt` per point, takes derivatives with `PureTaylor.variable` /
`derivatives` on the same generic function for every order, and writes the same outputs. The
order-0 arm passes plain numbers through the same function. Outputs were compared with
`xc_evaluate!` on the bench population.

The kernel of the pbe_x prototype, in full (generic in the number type):

```julia
@inline function pbexr(n, σ, κ, μc, cx)          # μc = μ / (4(3π²)^(2/3))
    m = fast_invcbrt(n); m2 = m * m; q = m2 * m2
    μs2 = μc * ((σ * q) * q)
    return cx * (((n * n) * m2) * (1 + μs2 / (1 + μs2 / κ)))
end
```

| restricted, Float64 | `xc_evaluate!` | prototype | gain | vs Libxc | largest relative difference |
|---|---|---|---|---|---|
| pbe_x k=0 | 4.22 | 1.73 | 2.44x | 3.5x | 7.5e-16 |
| pbe_x k=1 | 7.51 | 3.64 | 2.07x | 2.43x | 2.2e-15 |
| pbe_x k=2 | 12.28 | 6.59 | 1.86x | 2.01x | 1.3e-13 |
| b88_x k=0 | 7.24 | 4.94 | 1.47x | 3.76x | 1.1e-15 |
| b88_x k=1 | 14.78 | 9.94 | 1.49x | 2.22x | 3.1e-15 |
| b88_x k=2 | 23.13 | 16.02 | 1.44x | 1.98x | 3.6e-13 |
| lda_x k=0 | 1.42 | 0.98 | 1.45x | 2.11x | 6.6e-16 |
| lda_x k=1 | 1.87 | 1.61 | 1.16x | **1.70x** | 1.2e-15 |

Float32 gains were the same size (pbe_x 2.53 / 2.17 / 1.95x, b88_x 1.5 / 1.7 / 1.5x, lda_x
1.46 / 1.31x).

What the prototypes include and leave out:

- pbe_x uses the x ≤ 1 form at every point. On the bench population 19 % of the points have
  x > 1 (none above 1e4) and the outputs still agree to 1.3e-13. The error of that form grows
  like eps·x, so it stays inside 1e-6 up to x of about 1e9; beyond that the second form is
  needed. The prototype has no such path, and no `_pbe_x_sigma_seed` raise.
- b88_x keeps PureXC's own `_b88_h` (both forms) and omits `_b88_large` and the product-form
  overflow guard that the comment on `_pow43` describes (n²·m² as a series against one power
  series).
- For the b88_x rows the validation pass is 1.9 / 2.3 / 1.8 ns of the 2.3 / 4.8 / 7.1 ns
  gained, and the single cube root the rest (point loop alone: 5.36 / 12.51 / 21.29).
- lda_x at k=1 stays short of 2x (1.70x). k=2 was not prototyped. See 5.1.

## 3. Apple Silicon: SME streaming vectors

Probed as instructed, with a small `Base.llvmcall` kernel in the wrapper-plus-noinline shape
(`aarch64_pstate_sm_body`, `+sme,+sme2,+sme-f64f64`, no `+sve`): load 8 Float64, the
`fast_log` algorithm (bit manipulation, int-to-float, one divide, a degree-9 FMA chain),
`sqrt(log² + x)`, store; a loop over the points inside the streaming function.

- **It ran**, from a live session, in both IR forms: scalable (`<vscale x 2 x double>`) and
  fixed-length (`<8 x double>` with `vscale_range(4,4)`). Results are bit-identical to the
  NEON-vectorized Julia loop of the same math.
- **It is 3.8x slower per point than NEON**: 3.35 ns against 0.875 ns (stable over four
  rounds in two runs). Without the divide and the square root: 2.4–2.7 against 0.80–0.93, so
  the plain FMA and integer vector operations are what is slow, not one instruction. That is
  about 27 ns per 8-lane iteration of some 35 operations: the streaming unit runs z-register
  operations close to one at a time, where the NEON side runs four pipes of 2 lanes. Even at
  one z-operation per cycle, 8 lanes per cycle only ties NEON; the matrix unit wins on `fmopa`
  (64 FMAs per instruction), which elementwise XC cannot use.
- **Entry cost is not the issue.** A call that enters streaming mode, does one 8-point
  iteration and leaves takes 27–30 ns, the same as one steady-state iteration; 64 points 215 ns,
  256 points 860 ns.
- Constraints had it been faster: NEON instructions are illegal in streaming mode, so the whole
  chunk kernel must be one streaming LLVM function (no calling back into ordinary Julia code,
  no mixing with the vectorized Julia loop); gathers are not available; LLVM does not
  auto-vectorize into streaming code, so every functional at every order would need its IR
  generated; the kernel must stay out of package images. The fixed-length result does show a
  route (compile the generic Julia kernel on an 8-lane value type, re-host its IR in a streaming
  function), but nothing measured justifies building it.

Conclusion for this chip: **NEON through ordinary Julia vectorization is the Apple Silicon
path; SME is not worth pursuing for XC.** One kernel shape on one M6 core was measured; a
different result would need the streaming unit to execute several z-operations per cycle.

## 4. x86 (unverified in full)

Nothing here was run on x86. What follows from the code and the Mac results:

- The same loops should vectorize at 4 lanes (AVX2) or 8 (AVX-512) with no source change. The
  first thing to do on the x86 speed-gate host is the IR check of section 0.2 (vector width per
  cell) and the per-pass timing of F1. LLVM prefers 256-bit vectors on several AVX-512 targets;
  whether Julia's default on that host yields `<8 x double>` or `<4 x double>` must be read from
  the IR, not assumed.
- With 8 lanes, computing two forms and selecting (F3) costs proportionally less than on NEON,
  and the scalar re-evaluation of flagged blocks costs proportionally more. The one-pass and
  single-cube-root changes help on both platforms.
- The polarized loops read 2×n and 3×n matrices as interleaved groups. NEON has direct
  de-interleaving loads; on AVX this becomes shuffles. Whether an internal
  structure-of-arrays chunk buffer is faster there is unmeasured.
- Explicit vector-valued numbers (section 5.5) matter only if the IR check shows cells that
  fail to vectorize or vectorize narrow on that host.
- The known Julia 1.12 AVX-512 Float32 miscompile of long straight-line code applies to exactly
  this kind of kernel; larger fused kernels raise the exposure. Gate on the Julia version.

## 5. Ranked strategy

### 5.1 One pass over the points (first; measured)

Fold `_inputs_ok` and the `_seeds_raised` test into the point loop: the kernel returns its
outputs, an ok flag and a raised flag formed from quantities it already has (m = n^(-1/3),
s² or y), reduced with `&` and `|`; throw after the loop.

- Gain: the F1 table (8–44 % of GGA cells); part of every prototype row.
- Architecture: `array.jl` loops take `(outputs, ok, raised)` per point. Each functional's
  domain predicate is restated on its intermediates. The exact-path check `_check_inputs` stays
  as the slow path that builds the error message.
- **Behavior change that needs a ruling:** today an invalid point throws before any output is
  written; with one pass the outputs are partly written when it throws. If that is not
  acceptable, the fallback is block-wise (test a block of a few hundred points, then evaluate
  it), which saves the second trip through memory but not the repeated arithmetic; its gain is
  unmeasured and smaller.
- AD, types, StrictMode: untouched. The predicate is plain arithmetic on values; no new
  `@inbounds` beyond those the loop already justifies.

### 5.2 One cube root per channel, shared powers (second; measured)

Give each point a small context computed once: m = `fast_invcbrt(n)` per channel as a series,
and from it n^(4/3), n^(-4/3), n^(2/3), r_s, by series products. Each functional's
`_energy_density` takes the context instead of calling `_pow43`, `_powm43`, `_pow23`,
`_seitz_radius` itself.

- Gain: with 5.1, the prototype rows of section 2 (1.44–2.44x). The b88_x point-loop-only
  comparison isolates this item at 1.08x (k=0), 1.26x (k=1), 1.33x (k=2).
- Risk: `_pow43` is one power series because a coefficient of the product x·∛x can overflow
  where x^(4/3) fits. The product forms need that case handled, most simply by sending such
  points down the existing flagged path (`_seeds_raised`), with the scan tests re-run. The
  seed-raising rules (`_pbe_x_sigma_seed`, LYP) were not reproduced in the prototypes.
- AD: the context is a tuple of `Taylor` numbers built by the same generic operations; any
  order, any number type. Float32/Float64/BigFloat follow from `fast_invcbrt`'s existing
  methods.

### 5.3 One form on the default path, the other on flagged points (third; partly measured)

Where a second form exists only to hold an eps-counted bound, or for an extreme part of the
domain, evaluate the common form at every point and re-evaluate the rare points through the
flagged path that b88_x (Float64, k=1) and lyp_c already use. Decide per functional and per
number type, as `_may_raise` already does.

- Measured: pbe_x with the x ≤ 1 form alone agrees to 1.3e-13 on the bench population and is
  part of its 1.86–2.44x. b88's second h form costs 16–19 %. VWN: 15–34 % at k=0 and k=1 by
  Task 6's table, VWN-RPA 0–16 % (the regrouped G′ made k=2 faster and should stay).
- It is the main lever for pbe_x. It does not get VWN-RPA polarized to 2x: 0.99 / 0.857 is
  about 1.15 (see 5.7).
- **Needs a ruling.** The tests gate eps-counted per-entry bounds that are much tighter than
  1e-6. Using the simpler form in Float64 spends that slack (from tens of eps to hundreds, or
  eps·x for pbe_x) without touching the 1e-6 floor. Float32, which is eps-counted, would keep
  the present forms. If the tighter bounds are themselves a requirement, this item is off the
  table and VWN and pbe_x at k=2 need another route.
- The flagged path works per block: a block with one flagged point is re-evaluated whole,
  unvectorized. It suits rare regimes (x > 1e9, y > 2^640), not a 50/50 split such as b88's
  y ≤ 0.625 (51 % of the bench points). For those, keep the select or pick a single form that
  is accurate enough everywhere.

### 5.4 Fused composite kernel (fourth; unverified)

With 5.2 in place an XC can build the context once and sum the terms' energy densities as one
series before `derivatives`, `_outputs` and the stores: one unscale, one output map, one set of
seeds. B3LYP has four terms that each take a cube root of the same density.

- Gain: unmeasured. The composite layer no longer has the 15 ns overhead (section 0.1), so
  this is the shared-subexpression saving only; I would expect 10–25 % on b3lyp, and that is a
  guess. The b3lyp cells below 2x today are the polarized k=0 and k=1 ones (1.63, 1.97).
- Constraints: all fused terms must share seeds and an evaluation type. Terms with different
  `_float32_max_order`, or with their own seed raise, fuse only on the default path; per-term
  cutoffs become selects on each term's series, as the exchange channels do now. Sums in one
  series change the rounding of the weighted sum, so the identity tests need their bounds
  restated.
- Do it only after 5.1–5.3 are measured on b3lyp; it may not be needed.

### 5.5 Explicit vector-valued coefficients (x86 only, if the IR check asks for it)

`Taylor{N,K,M,T}` with T a fixed-width lane type (W values, elementwise arithmetic, masks from
comparisons, `ifelse` on masks) keeps AD exactly as it is: the series algebra is unchanged and
only the coefficient type widens. What the generic code needs for that: `_fma` and every
`fast_*` kernel for the lane type, comparisons that return masks, and no value-dependent `if`
on the path. The remaining value branches I found are `_b88_term`'s large-y early return (taken
on the non-default path), and the runtime-precision branches for BigFloat, which a lane type
never reaches.

- Gain: none on NEON (the loop vectorizer already delivers 2 lanes everywhere; section 0.2).
  On x86 it guarantees the width instead of leaving it to the cost model. Unverified.
- Cost: a new number type in PureTaylor with its own tests, and compile time. No StrictMode
  exemption is implied (lane operations are type-stable and non-allocating).

### 5.6 Elementary functions (small; unverified)

- `fast_invcbrt` runs three third-order steps from a bit-pattern guess. A fifth-order first
  step followed by one third-order step would be about 14 operations against 18; if that holds,
  roughly 0.1 ns per channel. Its accuracy must be measured before use. This is the only lever
  left for lda_x restricted at k ≥ 1, where the prototype reaches 1.70x: the rest of that cell
  is one divide per power series, one per `derivatives` scale, and the stores.
- `fast_log` (1.15 ns) and `fast_atan` (1.53 ns) are the costly kernels. Table-driven forms need gathers,
  which NEON lacks; an in-register table on AVX-512 is possible and unmeasured.
- No fast-math anywhere; every form above is exact arithmetic with stated truncation.

### 5.7 Open: VWN-RPA polarized

At 24.9 ns (0.99x) it needs 12.3 ns. The polarized energy evaluates G for two parameter sets
(P and F; the arctangent comes from its series alone for the RPA sets) and f(ζ) with two
(1 ± ζ)^(4/3) powers. By the table of section 0.2 that is roughly 7 ns of elementary functions,
so most of the 24.9 ns is elsewhere: the series algebra in (n, ζ), the two forms of each
logarithm-type term, the per-channel raises. I did not decompose it. 5.3 gives about 1.15x by
Task 6's table. I have no measured route to 2x for this cell on NEON.
Candidates, none probed: sharing ln x across the sets with the set-dependent logarithms
reduced to `log1p` of small arguments; evaluating the F set only where ζ ≠ 0 through the
flagged path (it helps the bench only if its population has unpolarized points). On 8-lane x86 the cell may pass as it is. This cell should be profiled first on both hosts
(per-set cost, select cost) before any design is chosen.

### Not recommended

- SME streaming kernels (section 3): 2.8–3.8x slower than NEON.
- Order-specific dual-number types: PureTaylor at K=1 with a two-variable mask is already a
  dual number of three coefficients; the prototypes reach 2x with it. Not probed separately.
- Raising `_INLINE_MAX`: no cell measured here is above 21 coefficients.

## 6. Projection for the Float64 cells on this Mac

| cell | now | after 5.1 + 5.2 (+ 5.3 where noted) | basis |
|---|---|---|---|
| pbe_x restricted k=0/1/2 | 1.43 / 1.18 / 1.08 | 3.5 / 2.43 / 2.01 | prototype, includes 5.3 |
| b88_x restricted | 2.61 / 1.54 / 1.38 | 3.76 / 2.22 / 1.98 (2.37 at k=2 with one h form) | prototype; the bracket is a timing arm only |
| lda_x restricted | 1.45 / 1.46 / 1.43 | 2.11 / 1.70 / not probed | prototype |
| lyp_c, b3lyp | 1.61–2.39 | above 2 in most cells | arithmetic on the F1 table, unverified |
| pbe_x, b88_x polarized | 1.32–1.96 | not probed | per-channel kernels are the restricted ones |
| lda_c_vwn_rpa | 0.99–2.58 | polarized k=0 about 1.15 with 5.3; no route to 2 | Task 6 table, not re-measured |

Cells with 2.01 and 1.98 are not margins. Expect lda_x restricted k ≥ 1, b88_x k=2, pbe_x k=2
and VWN-RPA polarized to need 5.3, 5.6 or more on NEON. Against rustxc nothing is known from
this work; if its claimed 1.48x geometric mean over Libxc holds per cell, 2x Libxc is 1.35x
rustxc and the 2x-rustxc aim is about 3x Libxc, which only the pbe_x and b88_x order-0 prototypes reach here.

## 7. Order of work

1. Bench first: add the per-pass split (validation, raise test, point loop) and the IR width
   check to the bench output, on both hosts, with the rustxc arm. Without the x86 numbers the
   ranking above is an Apple ranking.
2. Rulings needed before code: outputs on a throwing call (5.1); whether Float64 may spend the
   slack between the eps-counted bounds and 1e-6 (5.3).
3. 5.1 on `array.jl`, with an A/B of every existing cell.
4. 5.2: the context, converted one functional at a time (lda_x, pbe_x, b88_x first, since their
   prototypes exist), each with its scans re-run and its cells timed interleaved.
5. 5.3 per functional where the ruling allows: pbe_x, then VWN, then b88's h.
6. Profile VWN-RPA polarized (5.7) and lda_x k ≥ 1 (5.6); these are the cells without a
   measured route.
7. 5.4 only if b3lyp polarized is still under 2x; 5.5 only if the x86 IR check shows narrow or
   failed vectorization.

The new functionals of the GGA-hybrid and meta-GGA plans should be written against the context
of 5.2 and the one-pass interface of 5.1 from the start; mPW91 reuses b88's h and inherits its
k=2 margin.
