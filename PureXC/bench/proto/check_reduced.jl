# Compares polarized pbe_c through the reduced variables (reduced_pbe_c.jl) with the stock
# five-variable form, entry by entry, on the oracle grid (every point, above and below the
# thresholds), on its near-polarized points, and on random points with σαβ anywhere in its
# admissible range, for orders 0 to 4 in Float64 and Float32, through `xc_derivatives` (stock
# first, then `install!()`) and through the default path `_derivatives_default`.
#
#   julia --project=PureXC/bench PureXC/bench/proto/check_reduced.jl
using Random, Printf
include(joinpath(@__DIR__, "reduced_pbe_c.jl"))
include(joinpath(@__DIR__, "..", "..", "test", "libxc", "grid.jl"))

function points()
    pts = Tuple{NTuple{2, Float64}, NTuple{3, Float64}}[]
    append!(pts, grid_points(:gga, :polarized))
    append!(pts, near_polarized_points(:gga))
    rng = Xoshiro(7)
    for _ in 1:20000
        n = exp10(-8 + 11 * rand(rng))
        z = 2 * rand(rng) - 1
        a, b = n * (1 + z) / 2, n * (1 - z) / 2
        saa = exp10(-12 + 14 * rand(rng)) * n^(8 / 3)
        sbb = exp10(-12 + 14 * rand(rng)) * n^(8 / 3)
        sab = (2 * rand(rng) - 1) * sqrt(saa) * sqrt(sbb)
        push!(pts, ((a, b), (saa, sab, sbb)))
    end
    return pts
end

flat(r::NamedTuple) = collect(Iterators.flatten(map(x -> x isa Tuple ? x : (x,), values(r))))

function ulps(x::T, y::T) where {T}
    x == y && return 0.0
    (isfinite(x) && isfinite(y)) || return Inf
    return abs(x - y) / eps(max(abs(x), abs(y), floatmin(T)))
end

function evaluate_all(pts, T, K, which)
    f = pbe_c(T)
    out = Vector{Any}(undef, length(pts))
    for (j, p) in pairs(pts)
        q = (T.(p[1]), T.(p[2]))
        out[j] = try
            if which === :public
                flat(xc_derivatives(f, Val(K), q...))
            else
                R = PX._result_type(f, q...)
                fe = PX._functional_in(f, R, PX._evaluation_type(f, R, Val(K)))
                r, flag = PX._derivatives_default(fe, Val(K), q...)
                (flat(r), flag)
            end
        catch err
            err isa ArgumentError || rethrow()
            nothing
        end
    end
    return out
end

function compare(a, b)
    n = 0; same = 0; worst = 0.0; nflag = 0
    for (x, y) in zip(a, b)
        (isnothing(x) || isnothing(y)) && (isnothing(x) == isnothing(y) || error("one form throws"); continue)
        if x isa Tuple
            x[2] == y[2] || (nflag += 1)
            x, y = x[1], y[1]
        end
        for (u, v) in zip(x, y)
            n += 1
            same += (u === v) | (isnan(u) & isnan(v))
            worst = max(worst, (isnan(u) & isnan(v)) ? 0.0 : ulps(u, v))
        end
    end
    return n, same, worst, nflag
end

pts = points()
println("points: ", length(pts))
cases = [(T, K) for T in (Float64, Float32) for K in 0:4]
stock = Dict((T, K, w) => evaluate_all(pts, T, K, w) for (T, K) in cases for w in (:public, :default))
install!()
for (T, K) in cases, w in (:public, :default)
    n, same, worst, nflag = compare(stock[(T, K, w)], evaluate_all(pts, T, K, w))
    @printf("%-8s K=%d %-8s entries=%9d identical=%9d (%.6f%%) max_ulps=%.3g flag_differs=%d\n", T, K, w, n, same, 100 * same / n, worst, nflag)
    flush(stdout)
end
