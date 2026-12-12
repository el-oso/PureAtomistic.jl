# Why it is fast

PureTaylor is fast because almost every decision is made when the code is compiled, so that at
run time only the necessary floating-point operations remain. This page lists the reasons one by
one. Each has a "Source" line naming the measurement, test or check behind it.

A speed-up on this page is a reference time divided by the PureTaylor time, so a number above 1
means PureTaylor is faster. The two timings of reasons 4 and 6 come from the committed record
`PureTaylor/bench/results/ab_speed_mac.json`, written by `PureTaylor/bench/ab_speed.jl`; those of
reason 7 from the records `PureTaylor/bench/results/loop_speed_*.json`, written by
`PureTaylor/bench/loop_speed.jl`. The checks
marked "run for this page" are inspections of types and compiled code, not timings; they were
made with Julia 1.13.4 on an Apple M6, and the code is shown so that they can be repeated.

## 1. A Taylor number needs no memory allocation

A `Taylor` with floating-point coefficients is a fixed-size block of numbers with no pointer (an
`isbits` value). Operations take such blocks and return a new one, in registers or on the stack.
The memory manager and the garbage collector are never involved, however many operations a
formula has.

```julia
x = variable(Val(2), Val(2), Val(1), 2.0)
y = variable(Val(2), Val(2), Val(2), 3.0)
h(a, b) = exp(a * b) / (1 + a)

isbitstype(typeof(h(x, y)))   # true
sizeof(h(x, y))               # 48: six Float64
@allocated h(x, y)            # 0 (after the first call, which compiles h)
```

Source: the lines above, run for this page. For the whole package: the policy
`@strict_policy (:typestable, :noalloc)` at the end of `src/PureTaylor.jl`, enforced by the test
items "StrictMode policy holds in PureTaylor" and "StrictMode gates reject the failing control"
in `test/strict_tests.jl`.

## 2. The compiler knows every type

The number of variables, the order, the mask and the number of coefficients are part of the type
of each value. For given input types, the type of every intermediate result is therefore fixed.
The compiler selects each operation while compiling and emits direct arithmetic; nothing is
looked up while the program runs. Code with this property is called *type-stable*.

Source: `Base.return_types(h, (typeof(x), typeof(y)))` returns the single concrete type
`Taylor{2, 2, 3, Float64, 6}` (run for this page), and the `:typestable` part of the policy and
tests named under reason 1.

## 3. Each operation is straight-line arithmetic

For series of up to 126 coefficients, a product, quotient or function is generated as one
expression per output coefficient (see [Implementation](implementation.md)). The compiled code
has no loop, no table lookup and no conditional branch.

For the product of two full series in two variables at order 2, the compiled code contains 15
multiplications (6 plain, 9 fused with an addition), which is exactly the number of index pairs
``\binom{2n + K}{K} = \binom{6}{2}`` that the mathematics requires, and no branch or function
call.

Source: `@code_llvm` of `*` for two `Taylor{2, 2, 3, Float64, 6}`, run for this page: 6 `fmul`,
9 `llvm.fma`, no `br i1`, no call other than LLVM intrinsics. The same inspection of `+`, `/`,
`fast_exp` and `fast_log` on that type, and of `*` for 21 coefficients, also shows no branch and
no such call.

The loop form used above 126 coefficients (reason 7) is slower than unrolled code at the same
size: the unrolled product is 5.6 times faster than the loop product at 126 coefficients and 3.8
times at 252, the unrolled quotient 4.6 and 3.6 times.

Source: the measurement recorded in `src/loops.jl` at `_UNROLL_MAX` (Apple M6, Julia 1.13).
The limit of 126 exists for compile time, not run time: the same record gives 0.15 to 0.19 s to
compile one unrolled product of 126 coefficients and 0.48 s at 165.

## 4. Coefficients known to be zero are never stored or multiplied

The mask in the type says which variables a value depends on, and only those coefficients exist.
A formula of several variables is mostly made of pieces that depend on one or two of them, and
those pieces cost what a one- or two-variable series costs.

Number of multiplications in one product at order 2, counted from the package's own pair table:

| product | 2 variables | 3 variables | 5 variables |
|:--------|--:|--:|--:|
| `x * y`, each factor depending on one variable | 6 | 6 | 6 |
| two series depending on all variables | 15 | 28 | 66 |

At order 4 in 5 variables the two rows are 15 and 1001.

Source: the multiplications in the expression that `PureTaylor._mul_unrolled_body` generates
for each product, run for this page.

Timed for 5 variables at order 2: the product `x * y` of two seeds takes 6 coefficients and 6
multiplications with masks; the same two values converted to the full 21-coefficient type take
66. The masked product is 3.73 times faster (median of 7 rounds; lowest 3.59, highest 4.09). Both
give the same coefficients.

```julia
x = variable(Val(5), Val(2), Val(1), 1.3)
y = variable(Val(5), Val(2), Val(2), 0.7)
Full = Taylor{5, 2, 31, Float64, 21}            # mask 31: all five variables
xf, yf = convert(Full, x), convert(Full, y)
mul(a, b) = a[] * b[]
mul(Ref(x), Ref(y))                             # masked: the timed call
mul(Ref(xf), Ref(yf))                           # full: the reference
```

Source: comparison "masked product" of `PureTaylor/bench/results/ab_speed_mac.json` (Apple M6,
Julia 1.13.4, Chairmarks 1.3.1, PureTaylor at commit 735647d, one thread). Each arm runs in its
own process, the arm order rotates from round to round, and a calibration loop discards rounds in
which the processes ran at different speeds (6 were discarded). The reference is the full-mask
product.

## 5. Small operations are merged into the calling function

Operations on series of at most 21 coefficients are inlined: a formula made of many Taylor
operations compiles into one block of arithmetic, with the coefficients kept in registers and no
function calls between the steps.

Without this, each operation was a separate function call, which cost up to 2.1 times at order 2
in a function that evaluates a series formula over many points, and kept that loop from being
vectorized.

Source: the measurement recorded in `src/arith.jl` above the definition of `*` (the record does
not name the computer).

The limit of 21 is a compile-time trade-off. Inlining at every size made one order-10 evaluation
(polarized `lda_c_pw` of PureXC, 66 coefficients), compiled and called once in a fresh process,
take 59.61 s against 3.42 s without forced inlining.

Source: the measurement recorded in `src/loops.jl` at `_INLINE_MAX`.

## 6. Loops over many points can use SIMD instructions

Processors can apply one arithmetic instruction to several numbers at once (*SIMD*). A compiler
uses this for a loop only if the loop body is plain arithmetic: no function call and no branch
that depends on the data. In the loop below, Julia's own `exp` and `log` do not qualify: they
stay function calls, and the compiled `exp` contains conditional branches.

The `fast_*` functions are written without calls and without data-dependent branches. Combined
with reasons 1 to 5, a whole formula on Taylor numbers is then plain arithmetic, and the compiler
vectorizes a loop over points.

```julia
kern(x)      = fast_exp(x * x) * fast_log(x) / (1 + x)
kern_base(x) = exp(x * x) * log(x) / (1 + x)

# The second derivative of k at each point of xs.
function second_derivatives!(out, xs, k::F) where {F}
    for i in eachindex(out, xs)
        t = @inline k(variable(Val(1), Val(2), Val(1), xs[i]))
        out[i] = 2 * t.c[3]
    end
    return out
end
```

With `kern`, the compiled loop has a vector body: its multiplications, fused multiply-adds and
divisions act on `<2 x double>`, two points at a time on this processor. With `kern_base`, the
loop has no vector body and calls `exp` and `log` once per point. The `@inline` at the call is
needed: without it `kern` stays a separate function and the loop is not vectorized.

Source: `@code_llvm` of `second_derivatives!` for both kernels, run for this page. That the
scalar `fast_*` functions contain no conditional branch and no call other than LLVM intrinsics is
enforced by the test item "fast kernels compile to branch-free code without calls" in
`test/fast_tests.jl`.

On 1000 points, the loop with `kern` is 2.00 times faster than the same loop with `kern_base`
(median of 7 rounds; lowest 1.94, highest 2.23). This ratio combines the
vectorization with the different scalar algorithms of the `fast_*` functions; the two effects
were not measured separately.

Source: comparison "point loop" of the same record, measured in the same rounds; the reference
is the loop with `kern_base`. That the results of the two loops agree to a relative difference of
1.4e-15 was checked for this page.

The `fast_*` functions pay for this with unchecked domains and a slightly larger rounding error
than Base's functions; see [Fast functions](fast.md).

## 7. Above 126 coefficients, the loops are built for the processor

A series of more than 126 coefficients (5 variables from order 5, 3 variables from order 8) uses
the loop form. Each output coefficient of a product, a quotient, `compose` or `substitute` is
still the multiply-add chain of the unrolled form, in the same order, so both forms give the same
bits, the sign of a zero included. What the loops change is how the chains are fed:

- **Up to four chains at once.** The outputs with the same pattern of index pairs are grouped up
  to four to a group, and a loop step advances all the chains of a group, so that each
  multiply-add does not wait for the one before it in its own chain. On the order-10 product in 5
  variables the time per multiply-add is 0.42 ns with one chain at a time, 0.29 ns with two and
  0.24 ns with four. Where few outputs share a pattern (one variable, or two), a group of four
  would mostly repeat its last output, and the table takes two chains or one, whichever is
  estimated fastest.
- **Compact tables, no bounds checks inside.** The index pairs of two chains share one 64-bit
  word, and the positions are checked against the sizes of the series once, when the table is
  generated. With only the annotations that drop the checks removed, the order-10 product in 5
  variables takes 1.48 times as long, `exp` 1.82 times and `log` 1.61 times, and PureXC's
  polarized `pbe_c` at order 10 1.43 times (all three groups of annotations: the table reads of
  the chains, the linear-factor path and `substitute`).
- **Blocks of zeros are skipped.** A block of coefficients of one degree that are all exact zeros,
  times a block of finite numbers, can only add zeros; those products are left out. That changes
  a sum only where it is a zero, in its sign: where a sum comes out -0, the sign is settled from
  the signs of the blocks left out, or the chain runs again with every product. A factor whose
  coefficients are zero from degree 2 on (a sum of variables) takes a path of a few
  multiply-adds per coefficient.
- **`exp` and the other functions run their Horner steps together.** A coefficient of degree e of
  one Horner step depends only on lower degrees of the step before, so the steps run degree by
  degree, and one pass over the pairs feeds up to four steps.
- **`log` and `log1p` solve a recurrence** instead: with b the argument (`log1p`: 1 + the
  argument) and L the result, b·L′ = b′, which with Euler's operator gives each coefficient of L
  from those of lower degree in about one product's worth of multiply-adds, against about 1.9
  products for the Horner steps at order 10. It is also more accurate. On the series of the fma
  reference test (3 variables, order 8), against the same input evaluated at 2048 bits with the
  exact series coefficients, the largest absolute error over the 165 coefficients is 0.034 to
  0.23 times that of the Horner steps in `Float32`, `Float64` and `BigFloat`, and 0.025 to 0.11
  times over the coefficients past the value, which both forms share; relative to the largest
  coefficient the ratios are the same. At 2 to 16 of the 165 coefficients the recurrence's error is
  the larger one, by up to 46 times, at coefficients whose error is at most 3.7 % of the Horner
  steps' largest. Source: `PureTaylor/bench/log_accuracy.jl`.
- **`substitute`** runs each step with code compiled for its masks, and a product over disjoint
  sets of variables whose only use is the next term is folded into that term.

Speed-up against TaylorSeries.jl 0.23.5 (median of 7 rounds; lowest and highest in brackets),
with the operands of the comparison: s = Σᵢ xᵢ (a linear series in all variables) and
d = exp(s/10)·s (all coefficients nonzero). `mul` is d·s and `mul_dense` d·d.

| N | K | coefficients | `mul` | `mul_dense` | `exp` | `log` | `inv` | `d/(d + 1)` | `d + s` |
|--:|--:|--:|:--|:--|:--|:--|:--|:--|:--|
| 3 | 8 | 165 | 1.64 [1.54–1.71] | 1.57 [1.38–1.71] | 0.94 [0.88–1.04] | 1.38 [1.27–1.53] | 1.75 [1.62–1.87] | 1.79 [1.63–1.98] | 2.76 [2.53–2.88] |
| 3 | 9 | 220 | 1.63 [1.47–1.67] | 1.46 [1.33–1.61] | 0.96 [0.85–1.05] | 1.37 [1.25–1.49] | 1.65 [1.42–1.82] | 1.65 [1.50–1.77] | 2.46 [2.29–2.58] |
| 3 | 10 | 286 | 1.61 [1.47–1.67] | 1.43 [1.16–1.62] | 0.91 [0.60–1.02] | 1.43 [1.37–1.55] | 1.55 [1.53–1.73] | 1.57 [1.56–1.72] | 2.08 [1.84–2.72] |
| 5 | 5 | 252 | 1.26 [1.18–1.43] | 1.66 [1.62–2.51] | 1.02 [0.93–1.36] | 1.39 [1.32–1.61] | 1.91 [1.86–2.06] | 1.97 [1.91–2.20] | 1.87 [1.71–2.05] |
| 5 | 6 | 462 | 1.23 [1.08–1.26] | 1.71 [1.61–1.88] | 1.04 [1.01–1.16] | 1.39 [1.36–1.54] | 1.83 [1.79–2.00] | 1.84 [1.77–1.96] | 1.44 [1.26–1.63] |
| 5 | 7 | 792 | 1.23 [1.12–1.27] | 1.66 [1.63–1.73] | 1.10 [1.06–1.13] | 1.45 [1.41–1.49] | 1.72 [1.70–1.77] | 1.73 [1.72–1.87] | 1.29 [1.19–1.50] |
| 5 | 8 | 1287 | 1.27 [1.15–1.30] | 1.59 [1.57–1.65] | 1.14 [1.10–1.17] | 1.45 [1.38–1.46] | 1.60 [1.59–1.63] | 1.61 [1.56–1.64] | 1.35 [1.25–1.51] |
| 5 | 9 | 2002 | 1.27 [1.09–1.30] | 1.54 [1.48–1.56] | 1.14 [1.13–1.25] | 1.51 [1.45–1.55] | 1.58 [1.53–1.76] | 1.59 [1.56–2.27] | 1.27 [1.12–1.82] |
| 5 | 10 | 3003 | 1.12 [1.04–1.20] | 1.54 [1.48–1.69] | 1.20 [1.18–1.32] | 1.52 [1.20–1.66] | 1.55 [1.42–1.71] | 1.53 [1.43–1.74] | 1.15 [1.05–1.40] |

The coefficients agree with TaylorSeries to a relative difference of at most 8.0e-15 (in `exp` at
5 variables, order 10).

An open follow-up: `exp` at 3 variables, orders 8 to 10, is 0.91 to 0.96 times the speed of
TaylorSeries', whose recurrence is less accurate (at 5 variables, order 5, it is 1.02, with rounds
from 0.93 to 1.36). TaylorSeries' `exp` does less arithmetic: its recurrence costs about one
product, while PureTaylor's `exp` takes the Horner steps, about 1.9 products at order 10.
PureTaylor's multiply-adds are faster, which wins from order 5 in 5 variables. The recurrences for
`exp` that were tried, with weights rounded or exact, are less accurate than the Horner steps at
some of the points tested (up to 1.7 times the error in `Float32`), and `exp` keeps the Horner
steps.

Against the previous commit (1fedce5), the same operations above 126 coefficients are 1.6 to 16.6
times faster: at 5 variables, order 10, `mul` 16.6, `mul_dense` 2.9, `exp` 7.4, `log` 9.5, `inv`
3.1, the quotient 3.1 and the sum 4.8 times. Every coefficient except those of `log` is unchanged:
the largest relative difference from the previous commit is 0, and 8.4e-14 in `log` at 5
variables, order 10. At or below 126 coefficients, where the code did not change, the medians are
1.00 to 1.02.

Source: `PureTaylor/bench/results/loop_speed_mac.json` (Apple M6, Julia 1.13.4, Chairmarks
1.3.1, PureTaylor at commit 264667d against 1fedce5 and TaylorSeries 0.23.5, one thread; each arm
in its own process, the arm order rotating from round to round; the 1-minute load average was 3.2
to 5.6 on the 12 cores). The times per multiply-add are the measurement recorded in
`src/loops.jl` at `_chain_plan`, those of the bounds checks the ones at `_lane_step`,
`_shift_fma!` and `_substitute_term!`.

## What the reasons add up to

PureXC, the package of exchange-correlation functionals in this repository, computes all its
derivatives with PureTaylor and is timed against two other libraries, Libxc and rustxc. In
`Float64` on its x86 test computer, PureXC is 4.33 to 30.4
times faster than Libxc 7.0.0 and 3.49 to 91.2 times faster than rustxc; on Apple silicon it is
1.79 to 12.2 times faster than Libxc and 1.48 to 30.1 times faster than rustxc.

These figures measure PureXC as a whole, including its own input checks and loop over points, not
PureTaylor alone.

Source: the page "Accuracy and speed" of the
[PureXC documentation](https://el-oso.github.io/PureAtomistic.jl/PureXC/), from the
records `PureXC/bench/results/libxc_speed_linux.json` and `libxc_speed_mac.json`.

Those comparisons stop at order 2. At higher orders PureXC's series pass 126 coefficients, and
reason 7 applies: one call of `xc_derivatives` at one polarized point is, against PureTaylor at
the previous commit (1fedce5), 2.4 to 4.3 times faster for `pbe` and `pbe_c` and 1.39 to 1.65
times for `lyp_c` at orders 5 to 10 (`pbe_c` at order 10: 298 µs against 1.29 ms). The outputs
are the same bits, except at orders 8 to 10 of `pbe` and `pbe_c`, where a `log` of more than 126
coefficients is taken by the recurrence: there they differ by at most 6.4e-14 relative. At orders
0 to 4 the code is the same, and the medians are 0.99 to 1.04.

Source: `PureTaylor/bench/results/loop_speed_xc_mac.json` (`PureTaylor/bench/loop_speed.jl` with
`PURETAYLOR_LOOP_MODE=xc`; Apple M6, Julia 1.13.4, 7 rounds, PureTaylor at commit ace4e75, whose
code is that of 264667d, against 1fedce5, ρ = (0.31, 0.17), σ = (0.052, 0.018, 0.031); load
average 2.6 to 4.0).

## What costs time

- **Compilation.** Every combination of `N`, `K`, masks and coefficient type gets its own
  compiled code, the first time it is used. The compile times quoted above grow with the number
  of coefficients; the limits of 21 and 126 keep them bounded.
- **High orders in many variables.** A full product costs ``\binom{2n + K}{K}`` multiplications.
  Masks remove the pairs that are known to be zero, not the ones that are needed.
- **Series above 126 coefficients** use the loop form, which reads its index pairs from tables:
  the measurement under reason 3 puts it at 3.8 times slower per product than unrolled code at
  252 coefficients. Its `exp` is 0.91 to 0.96 times the speed of TaylorSeries' at 3 variables,
  orders 8 to 10 (reason 7). It also compiles in more time than loops that keep every product:
  the first calls of the product, `exp`, `log`, `inv` and the quotient at 3 variables, order 8
  and at 5 variables, order 5 take 1.34 s against 0.89 s (the measurement recorded at
  `_UNROLL_MAX` in `src/loops.jl`).
