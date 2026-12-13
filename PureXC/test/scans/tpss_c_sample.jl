# A seeded sample of `tpss_c` against BigFloat: every output entry at orders 0 to 4 within its bound
# (PerEntry `entries_ok`), Float64 and Float32, restricted and polarized. Not run by the test suite.
#
#     julia --project=PureXC/test PureXC/test/scans/tpss_c_sample.jl [N] [seed]
#
# N points per spin case (default 250) from `Random.Xoshiro(seed)` (default 7): n log-uniform over
# [1e-10, 1e3], s log-uniform over [1e-3, 10], τ = τ^W + α·τ_unif with α log-uniform over [1e-3, 10];
# polarized, ζ uniform over [−1, 1] for half the points and 1 − |ζ| log-uniform over [1e-16, 1e-2]
# (either sign) for the other half, each channel at the same s and α. Then the hard points: the σ
# floor near full polarization, the form-7 order-5 point (here at orders 0 to 4), the form-3 points
# n_β ∈ {1e-13, 1e-11, 1e-7}, the points within rounding of rule 7, and the
# shares u = 2n_o/n around form 7's switch. Points within rounding of the (E3) switch are left to the
# item "tpss_c within rounding of a switch", which compares on the branch the evaluation takes;
# `entries_ok` compares with the exact branch. Prints every failing point and a count per spin case,
# type and order.

module TPSSCSample

    using PureXC, Random
    using StrictMode: @strict_policy

    const C3 = cbrt(3 * π^2)^2
    const C6 = cbrt(6 * π^2)^2

    channel(n, s, α, c) = (σ = 4 * c * n^(8 / 3) * s^2; (σ, σ / (8n) + α * 3 * c / 10 * n^(5 / 3)))

    function restricted_point(rng)
        n, s, α = exp10(-10 + 13 * rand(rng)), exp10(-3 + 4 * rand(rng)), exp10(-3 + 4 * rand(rng))
        σ, τ = channel(n, s, α, C3)
        return (n, σ, τ)
    end

    function polarized_point(rng, near)
        n, s, α = exp10(-10 + 13 * rand(rng)), exp10(-3 + 4 * rand(rng)), exp10(-3 + 4 * rand(rng))
        ζ = near ? (rand(rng, Bool) ? 1 : -1) * (1 - exp10(-16 + 14 * rand(rng))) : 2 * rand(rng) - 1
        a, b = n * (1 + ζ) / 2, n * (1 - ζ) / 2
        (σa, τa), (σb, τb) = channel(a, s, α, C6), channel(b, s, α, C6)
        return ((a, b), (σa, sqrt(σa) * sqrt(σb) / 2, σb), (τa, τb))
    end

    tauw(n, σ) = σ / (8n)

    # A point in the type T. σ_αβ is held to √σ_αα·√σ_ββ formed in T, where a channel's σ that
    # underflows in T would otherwise leave an input the check rejects.
    in_type(::Type{T}, p::Tuple{Real, Real, Real}) where {T} = map(T, p)
    function in_type(::Type{T}, p::Tuple) where {T}
        (a, b), (saa, sab, sbb), (ta, tb) = p
        g = sqrt(T(saa)) * sqrt(T(sbb))
        return ((T(a), T(b)), (T(saa), clamp(T(sab), -g, g), T(sbb)), (T(ta), T(tb)))
    end

    function hard_points()
        pts = Any[((3.9810697e-5, 1.9905359e-11), (0.0, 0.0, 0.0), (1.05777076e-7, 3.3317718e-18))]
        push!(pts, ((0.1, 1.0e-7), (1.0e-3, 5.0e-12, 1.0e-19), (2.5e-3, 2.5e-13)))
        form3(nb) = (sbb = 1.0e-3 * (nb / 0.1)^(8 / 3); ((0.1, nb), (1.0e-3, sqrt(1.0e-3 * sbb) / 2, sbb), (2 * tauw(0.1, 1.0e-3), 2 * tauw(nb, sbb))))
        for nb in (1.0e-13, 1.0e-11, 1.0e-7)
            push!(pts, form3(nb))
        end
        nα = 2 * 1.0e-15 / 2.220446049250313e-16 - 1.0e-15
        for d in (-100, -1, 0, 1, 100)
            na = nα + d * eps(nα)
            σ = 0.1 * na^(8 / 3)
            push!(pts, ((na, 0.0), (σ, 0.0, 0.0), (2 * tauw(na, σ), 0.0)))
        end
        for (n, u) in ((0.1, 0.012), (0.1, 0.0155), (0.1, 0.0157), (0.1, 0.0175), (10.0, 0.0155), (10.0, 0.0157))
            nb = n * u / 2
            na = n - nb
            saa = 4 * na^(8 / 3)
            sbb = saa * (nb / na)^(8 / 3)
            push!(pts, ((na, nb), (saa, sqrt(saa * sbb) / 2, sbb), (2 * tauw(na, saa), 2 * tauw(nb, sbb))))
        end
        return pts
    end

    # A research script: the policy is recorded, not checked.
    @strict_policy (:typestable, :noboxing) check = false

end

using PureXC, Printf, Random
using .TPSSCSample: restricted_point, polarized_point, hard_points, in_type

let ex = Meta.parseall(read(joinpath(dirname(@__DIR__), "per_entry_tests.jl"), String))
    modex = only(filter(e -> Meta.isexpr(e, :macrocall) && e.args[1] == Symbol("@testmodule") && e.args[3] == :PerEntry, ex.args))
    Core.eval(Main, Expr(:module, true, modex.args[3], modex.args[4]))
end

N = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 250
rng = Random.Xoshiro(length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 7)
sets = (
    restricted = [restricted_point(rng) for _ in 1:N],
    polarized = [polarized_point(rng, i > N ÷ 2) for i in 1:N],
    hard = hard_points(),
)
fails = 0
for (label, pts) in pairs(sets), T in (Float64, Float32), K in 0:4
    f = tpss_c(T)
    bad = 0
    for p in pts
        x = in_type(T, p)
        ok = try
            PerEntry.entries_ok(f, Val(K), x...)
        catch err
            println("ERROR at ", x, ": ", sprint(showerror, err))
            false
        end
        ok || (bad += 1; println("FAIL ", label, " ", T, " K=", K, " ", x))
    end
    global fails += bad
    @printf("%-10s %-7s K=%d points %4d failing %d\n", label, T, K, length(pts), bad)
    flush(stdout)
end
println("TOTAL failing ", fails)
