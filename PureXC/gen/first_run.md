# First run of the converter

The order in which to run the converter, the runtime of the generated functionals, the hints and their tests on a new
machine: each step uses only what the steps before it have shown to work. Go on only when a step passes. The measured
wall times are those of a 12-core x86-64 desktop with other jobs running, Julia 1.13.5 with two threads, a memory limit of
4 GiB; the tests with `--check-bounds=yes`. Step 10 has not been run.

All commands start in the root of the repository, with Julia 1.13 and the default `--check-bounds` for step 10. Give every
command a memory limit and a timeout, as for any long job on the machine; the heavy steps are 6, 9 and 11.

## 0. Environment

```sh
julia --project=PureXC/test -e 'using Pkg; Pkg.instantiate()'
```

Proves that the workspace resolves. The converter adds no dependency.

Measured: 124 s with the first precompilation of every package.

The per-push suite of the package with `PUREXC_CHECKS=1` takes 380 s, 1.7 GiB, with an empty table.

## 1. The math files

```sh
julia --project=PureXC/test PureXC/gen/check_math.jl PureXC/math/lda/*.toml PureXC/math/gga/*.toml PureXC/math/mgga/*.toml PureXC/math/hyb/*.toml
```

Proves that every file has the format of `math/FORMAT.md`. A file with a problem is left out by the converter and named; the
others go on. A wrong file goes back to its writer (room 1); a wrong rule of the checker is fixed in `check_math.jl`, with a
test in `test/check_math_tests.jl`.

Measured: 5 s; every file passes.

## 2. The special functions of PureTaylor

```sh
julia --project=PureTaylor/test -e 'using TestItemRunner; TestItemRunner.run_tests("PureTaylor"; filter = ti -> basename(ti.filename) == "special_tests.jl")'
```

Proves their values against MPFR and their series against the defining equations. On a failure, the function named is wrong
for one range: compare the value (order 0) first, then the coefficients one order at a time. The functionals that need
none of these functions do not depend on this step.

Measured: 11 s; 316 tests pass.

## 3. The runtime loads

```sh
julia --project=PureXC/test -e 'using PureXC; @show length(MATH_FUNCTIONALS)'
```

Proves that `src/frames.jl` and `src/attenuation.jl` parse and precompile and that the StrictMode policy of the package
holds for their declared methods. The table is empty here. A failure is a syntax error, an undefined name or a policy
finding, with its line. A finding that changes code gets a row in `docs/strictmode-log.md`.

Measured: 0.9 s once precompiled.

## 4. StrictMode proofs of the new functions

```sh
PUREXC_CHECKS=1 PUREXC_TEST_ITEMS=$'generated functionals: StrictMode signatures of the runtime\nconverter: StrictMode signatures\ncheck_math: StrictMode signatures' \
    julia --project=PureXC/test PureXC/test/runtests.jl
```

Proves `:typestable` and `:noboxing` of the functions the generated code calls, at the series types of orders 0 to 2,
and of those functions of the checker and the converter that do not calculate in BigFloat or touch files, which box inside
Base and are judged by the scan at load. The scan warns of six functions there, `attempt` and its callers: a false
finding (`docs/strictmode-log.md`). No `@strict_exempt`: change the code.

Measured: 146 s for the runtime, the checker and the converter, 1.8 GiB; all pass.

## 5. The converter on small files

```sh
PUREXC_ALL_TESTS=1 PUREXC_TEST_FILES=convert_tests.jl julia --project=PureXC/test PureXC/test/runtests.jl
PUREXC_ALL_TESTS=1 PUREXC_TEST_FILES=wb97x_d_tests.jl,wb97m_v_tests.jl julia --project=PureXC/test PureXC/test/runtests.jl
```

The first line proves every feature of the converter on a file of its own: frames, components, arrays, mixes, the cap
σ ≤ 8nτ, functions of one variable, roots, integrals, potentials, names, refusals. The second proves that the two
hand-written functionals that share the attenuation function kept their values. Run the items of `convert_tests.jl` one at a time with
`PUREXC_TEST_ITEMS`, in the order of the file, when several fail. To see the generated text of a failing item, print the
dictionary that `loaded` returns. Decide in this order:

1. The text does not parse or names an undefined variable: `emit.jl`, in the function that writes that statement.
2. The value is wrong at order 0: replace `_math_through(g, x)` in the text by `g(x)`. If the value is then right, a function
   of one variable takes a value from outside that is a series; otherwise the graph is wrong (`convert.jl`).
3. The value is right and a derivative is wrong: the same test at order 1, one input at a time.

Measured: 384 s for both lines in one process, 1.2 GiB; 721 tests pass. The hand-written functionals take 310 s of it, the
converter 75 s.

## 6. The hints

```sh
PUREXC_EXHAUSTIVE=1 PUREXC_TEST_ITEMS='hints keep the value of the formula' julia --project=PureXC/test PureXC/test/runtests.jl
```

Proves that every hint file gives the value of its math file at points on both sides of its switches, in 512 bits, without
generated code. It prints functional, entry, both values and the point. A difference on one side of a switch only is the series
of that hint; one everywhere is the identity the hint uses. A hint that fails can be moved out of `gen/hints/`: the
functional is then converted from its plain formula, with its cancellations.

Measured: 99 s, of which 46 s are the test, 1.8 GiB; the 90 hint files pass at every point.

## 7. Ten functionals of different shapes

```sh
julia --project=PureXC/test PureXC/gen/convert.jl slater_x pbe_x chachiyo_lda_c rpbe_x scan_e0_c b97_xc r2scan_x gea2_k cs_c cam_b3lyp_xc br89_x bj06_x
julia --project=PureXC/test -e 'using PureXC; foreach(println, MATH_FUNCTIONALS)'
```

Proves that real files convert, and that the generated files load under the StrictMode policy. The files:

| file | what it exercises |
|---|---|
| `slater_x`, `pbe_x` | the two with a hand-written counterpart (step 8) |
| `chachiyo_lda_c` | `lda_c`: functions of n and of ζ |
| `rpbe_x` | `gga_x`: one function of x² per channel |
| `scan_e0_c` | `gga_c`: a component as a number, t², a hint with a selection |
| `b97_xc` | `general` with both parts: arrays, the opposite-spin part of PW92, exact exchange |
| `r2scan_x` | `mgga_x`: α, sums over arrays, nested selections |
| `gea2_k` | the Laplacian without τ: the caller's τ is ignored |
| `cs_c` | the Laplacian with τ in a total energy |
| `cam_b3lyp_xc` | `mix`: components with changed parameters, attenuation, range-separated exact exchange |
| `br89_x` | `root` in a channel |
| `bj06_x` | a potential without an energy |

Read the generated text of `rpbe_x` and `b97_xc` once against their math files before going on. If one generated file does
not load, leave its name out of the first command and go on with the others.

Measured: 16 s for the conversion, which writes 14 files (`b88_x` and `ityh_x` as components); none is refused. Precompiling
the package with them: 48 s against 50 s without, equal within the variation of the machine;
`using PureXC` 0.25 s against 0.28 s; the cache files grow by 0.2 MiB per generated file, and reading one takes about 15 ms. The first calls of one
functional at orders 0 to 2, both spins, compile for 0.2 to 6.4 s, 2.6 s on average.

## 8. Accuracy where the best known code exists

```sh
julia --project=PureXC/test PureXC/gen/calibrate_accuracy.jl
```

Proves the StrictMode signatures of `slater_x` and `pbe_x` and compares both with the hand-written functionals and BigFloat at
orders 0 to 4. A generated error above ten times that of the hand kernel points to a series that passes through √σ, or to
the seeds in `src/frames.jl`.

Measured: passes; 0 StrictMode failures in 20 signatures; the largest generated error is 6e-16 for `slater_x` and 5e-14 for `pbe_x`,
against 7e-16 and 2e-14 of the hand-written ones.

## 9. The ten against their reference rows

```sh
PUREXC_EXHAUSTIVE=1 PUREXC_CHECKS=1 PUREXC_TEST_FILES=generated_tests.jl \
    PUREXC_MATH_NAMES=slater_x,pbe_x,chachiyo_lda_c,rpbe_x,scan_e0_c,b97_xc,r2scan_x,gea2_k,cs_c,cam_b3lyp_xc,br89_x,bj06_x \
    julia --project=PureXC/test PureXC/test/runtests.jl
```

Proves, for these functionals: finite outputs and spin symmetry to order 2, StrictMode signatures, Float64 against BigFloat to
order 4, and energies, potentials and first derivatives against `math/rows/` within 1e-6. When a row differs, find out which part
is wrong before changing anything:

| Float64 = BigFloat | BigFloat = `ConvertMath.result_value` | meaning |
|---|---|---|
| no | – | rounding: the formula cancels at that point; it needs a hint |
| yes | no | the converter or the runtime is wrong; shorten the math file until the difference has one cause, and add that as a test |
| yes | yes | the math file, or a threshold rule at that point. The number or equation goes back to its writer (room 1); it is not looked up in Libxc here |

`result_value` stands in arbitrary numbers for components, so for a file with components compare the components on their own
first. Known differences are in `math/notes/libxc-against-papers.md`.

Measured: 396 s, 1.8 GiB: orders 3 and 4 against BigFloat 163 s, the StrictMode signatures 71 s, finite outputs 35 s,
BigFloat to order 2 29 s, the rows 5 s. All pass but three rows of `br89_x` at one point, which differ by up to 3.1e-6
(`math/notes/libxc-against-papers.md`); the other largest deviation is 5.5e-11, vsigma of `b97_xc`. `slater_x` and `pbe_x`
have no rows; they agree with the hand-written functionals at the 16 points to 1e-15.

## 10. Speed of the two with a counterpart

```sh
julia --project=PureXC/bench PureXC/gen/calibrate_time.jl
```

On a machine that runs nothing else, with its clock fixed as for other timings, after step 9 has passed. Measures the speed-up of
the generated `slater_x` and `pbe_x` over the hand-written ones at orders 0 to 2. It is the first measurement of
`_math_through`; until it exists, no statement about the speed of generated code is supported. Where the generated
functional is slower, compare the two loops first for vectorization, then remove `_math_through` from the generated
text by hand and time again, to see whether it helps in that case.

## 11. All functionals

```sh
julia --project=PureXC/test PureXC/gen/convert.jl
julia --project=PureXC/test -e 'using PureXC; @show length(MATH_FUNCTIONALS)'
julia --project=PureXC/test PureXC/gen/convert.jl --check
PUREXC_EXHAUSTIVE=1 PUREXC_CHECKS=1 PUREXC_TEST_FILES=generated_tests.jl julia --project=PureXC/test PureXC/test/runtests.jl
```

The first command prints one line per file that is not converted, with the reason (`gen/DESIGN.md`, "Not generated"), and exits
with status 1 if there is any; the others are written. Before the second, note the time and peak memory of precompiling the
package: every caller of PureXC pays them. If they are too large, the generated files belong in a package of their
own, and that is a decision for the owner of the repository. The third command proves that the output does not depend on the run.
The tests take every functional and can be split with `PUREXC_MATH_NAMES`; begin with one family. Sort the failures by the table
of step 9 and by shape: many functionals with one cause have it in the converter, one alone has it in its math file or hint.

In groups, one process each, so that a process stays within 4 GiB: `convert.jl NAME...` with 12 to 15 files of one family,
then the tests with the same names in `PUREXC_MATH_NAMES`, first the rows and the finite outputs, then the comparison with
BigFloat and the signatures, and orders 3 and 4 last. `convert.jl NAME...` removes the files of the group before it. Start
with the `lda` files, then the short frames, `general`, the meta-GGAs, the files with special functions, `root` or
`integral`, and the mixes last, whose components are then known.

`gen/check_generated.jl DIR` compares every functional and variant with its rows, its 256-bit value and differences of it,
scans its code with StrictMode and writes a line as soon as it is known; several processes share one DIR.
`gen/explain_differences.jl NAME...` shows for a difference whether rounding of the plain formula explains it.

Measured, with all 441 files in the table at once: conversion 28 s, none refused; precompiling the package 74 s
against 43 s with an empty table; its cache files 58 MB against 45 MB; `using PureXC` 0.52 s against 0.32 s. The first calls of one
file at orders 0 to 2, both spins, compile for 1.2 s in the median and 17 s at most (`tpssloc_c`). `check_generated.jl` in three processes below 2 GiB each: 20 minutes; the tests in groups of ten
files, three at a time: 66 minutes, 3.3 GiB. The result of each functional is a line of `gen/results/first_run.tsv`:

| status | functionals and variants | meaning |
|---|---|---|
| `ok` | 599 | every stored entry within 1e-6 of itself, every entry of orders 0 to 2 within 1e-6 of the 256-bit value |
| `no_rows` | 40 | the same without stored values |
| `small` | 14 | entries differ by more than 1e-6 of themselves, but by less than 1e-15 of the energy |
| `known` | 2 | `scanl_c` and `r2scanl_c`: a threshold of the reference, listed in `test/known_differences.toml` |
| `rounding` | 1 | `soft_1d_x`: a second derivative that is 0 has 2e-11 |
| `off` | 13 | a stored entry differs by more than 1e-6 of itself; the generated code agrees with the 256-bit value |

The scan and the proofs have no finding. Orders 3 and 4 agree with BigFloat within 1e-7 for every file with an energy. At orders 0
to 2 two files miss the bound 1e-9 of the test: `rscan_x` with 1.2e-8 of a field, and `csk_loc4_k`, whose v2rholapl of 1e-22
has a rounding error of 1e-16.

Commit the generated files only when step 11 passes for them. A functional that still fails stays out of
`src/generated/` and is listed in the commit message with its cause.
