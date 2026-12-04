# Why it is fast

PureTaylor is fast because almost every decision is made when the code is compiled, so that at
run time only the necessary floating-point operations remain. This page lists the reasons one by
one. Each has a "Source" line naming the measurement, test or check behind it.

A speed-up on this page is a reference time divided by the PureTaylor time, so a number above 1
means PureTaylor is faster. The two timings of reasons 4 and 6 come from the committed record
`PureTaylor/bench/results/ab_speed_mac.json`, written by `PureTaylor/bench/ab_speed.jl`. The checks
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

The loop form used above 126 coefficients is slower than unrolled code at the same size: the
unrolled product is 6 to 9 times faster than the loop product at every size measured from 28 to
462 coefficients.

Source: the measurement recorded in `src/loops.jl` at `_UNROLL_MAX` (Apple M-series, Julia 1.13).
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

Source: the lengths of the pair lists of `PureTaylor._mul_table`, run for this page.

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

## What the reasons add up to

PureXC, the package of exchange-correlation functionals in this repository, computes all its
derivatives with PureTaylor and is timed against two other libraries, Libxc and rustxc. In
`Float64` on its x86 test computer, PureXC is 3.34 to 22.62
times faster than Libxc 7.0.0 and 4.58 to 49.20 times faster than rustxc; on Apple silicon it is
1.05 to 9.98 times faster than Libxc.

These figures measure PureXC as a whole, including its own input checks and loop over points, not
PureTaylor alone.

Source: the page "Accuracy and speed" of the
[PureXC documentation](https://el-oso.github.io/PureAtomistic.jl/PureXC/), from the
records `PureXC/bench/results/libxc_speed_linux.json` and `libxc_speed_mac_532a2e4.json`.

## What costs time

- **Compilation.** Every combination of `N`, `K`, masks and coefficient type gets its own
  compiled code, the first time it is used. The compile times quoted above grow with the number
  of coefficients; the limits of 21 and 126 keep them bounded.
- **High orders in many variables.** A full product costs ``\binom{2n + K}{K}`` multiplications.
  Masks remove the pairs that are known to be zero, not the ones that are needed.
- **Series above 126 coefficients** use the loop form, which the record above puts at 6 to 9
  times slower per product than unrolled code.
