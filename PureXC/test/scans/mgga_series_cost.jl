# The cost of the polarized meta-GGA layout (seven inputs: ρα, ρβ, σαα, σαβ, σββ, τα, τβ) at
# orders K = 2 to 10, where the series has binomial(K + 7, 7) coefficients (19448 at K = 10). Not run
# by the test suite.
#
#     julia --check-bounds=yes --project=PureXC/test PureXC/test/scans/mgga_series_cost.jl
#
# Each measurement runs in a fresh child process (one thread, `--heap-size-hint=6G`, at the parent's
# `--check-bounds`), so that its compile time and peak memory are its own:
#
#   - `layer K`: the output layer alone, `_outputs_in(Float32, _outputs(Val(K), Val(2), Val(3),
#     Val(2), d′))` with d′ the derivatives `d` passed through the cutoff select, as `_derived` forms
#     them; the first call (compilation and one run) and the peak resident memory of the process.
#   - `toy K T`: `xc_derivatives` of the polarized `ToyCoupled` of `mgga_tests.jl` at order K in the
#     number type T (Float64, or BigFloat at 256 bits): the first call, the median time per point
#     (Chairmarks) and the peak resident memory.
#
# The point is (0.2, 0.1), σ = (0.01, 0.002, 0.005), τ = (0.25, 0.15).
#
# Measured on Apple M6, Julia 1.13.5, --check-bounds=yes, each child under a 12 GiB resident-memory
# cap (none reached it); first call in s, per point in s, peak resident memory in MiB:
#
#      K      L   layer: first  peak | Float64: first  per point  peak | BigFloat: first  per point  peak
#      2     36           1.07   354 |           1.43   9.20e-08   408 |            1.45   1.87e-05   488
#      3    120           1.64   364 |           2.34   2.18e-07   422 |            2.32   4.88e-05   506
#      4    330           2.39   384 |           3.34   3.51e-06   450 |            3.70   2.11e-04   492
#      5    792           3.62   420 |           4.94   1.19e-05   491 |            6.12   5.66e-04   552
#      6   1716           6.97   506 |           8.37   3.00e-05   567 |           12.12   1.43e-03   681
#      7   3432           9.66   637 |          12.67   7.41e-05   813 |           19.85   3.28e-03  1061
#      8   6435          16.77   910 |          22.09   1.70e-04  1203 |          263.83   7.61e-03  3499
#      9  11440          34.78  1533 |          39.71   4.56e-04  1978 |           59.20   1.97e-02  2611
#     10  19448          67.12  2275 |          78.98   1.09e-03  3384 |          133.03   4.19e-02  4459
#
# Every order to 10 compiles and runs within the cap. The BigFloat first call at K = 8 is above
# those at K = 9 and 10 in a second fresh process as well (267.23 s, 3346 MiB); its cause is not
# known.

using PureXC, Printf, Chairmarks

const ORDERS = 2:10

@noinline layer(::Val{K}, d::NTuple{L, Float64}, cut::Bool) where {K, L} =
    PureXC._outputs_in(Float32, PureXC._outputs(Val(K), Val(2), Val(3), Val(2), ntuple(i -> ifelse(cut, zero(d[i]), d[i]), Val(L))))

function child_layer(K)
    L = binomial(K + 7, 7)
    d = (collect(1.0:L)...,)::NTuple{L, Float64}
    t = @elapsed layer(Val(K), d, false)
    return @sprintf("layer K=%2d L=%5d  first call %8.2f s  peak RSS %7.0f MiB", K, L, t, Sys.maxrss() / 2^20)
end

function child_toy(K, T)
    g = Main.MGGAFixtures.ToyCoupled(T)
    x = map(v -> map(T, v), ((0.2, 0.1), (0.01, 0.002, 0.005), (0.25, 0.15)))
    t = @elapsed xc_derivatives(g, Val(K), x...)
    b = @b xc_derivatives($g, $(Val(K)), $(x[1]), $(x[2]), $(x[3])) seconds = 2
    return @sprintf(
        "toy   K=%2d %-8s first call %8.2f s  per point %12.3e s  peak RSS %7.0f MiB",
        K, T, t, b.time, Sys.maxrss() / 2^20
    )
end

function run_child(args...)
    cb = ("--check-bounds=auto", "--check-bounds=yes", "--check-bounds=no")[Base.JLOptions().check_bounds + 1]
    cmd = `$(Base.julia_cmd()[1]) -t 1 --heap-size-hint=6G $cb --project=$(Base.active_project()) $(@__FILE__) $(string.(args))`
    println(readchomp(cmd))
    flush(stdout)
    return nothing
end

if !isempty(ARGS) && ARGS[1] == "toy"
    let ex = Meta.parseall(read(joinpath(dirname(@__DIR__), "mgga_tests.jl"), String))
        modex = only(filter(e -> Meta.isexpr(e, :macrocall) && e.args[1] == Symbol("@testmodule") && e.args[3] == :MGGAFixtures, ex.args))
        Core.eval(Main, Expr(:module, true, modex.args[3], modex.args[4]))
    end
end

if isempty(ARGS)
    for K in ORDERS
        run_child("layer", K)
    end
    for T in ("Float64", "BigFloat"), K in ORDERS
        run_child("toy", K, T)
    end
elseif ARGS[1] == "layer"
    print(child_layer(parse(Int, ARGS[2])))
elseif ARGS[1] == "toy"
    print(child_toy(parse(Int, ARGS[2]), ARGS[3] == "BigFloat" ? BigFloat : Float64))
else
    error("usage: mgga_series_cost.jl [layer K | toy K Float64|BigFloat]")
end
