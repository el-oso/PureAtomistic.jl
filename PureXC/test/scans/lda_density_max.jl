# The measurement of whether `_lda_density_max` (`src/validate.jl`), set by lda_x and PW92, holds for
# the VWN functionals and lda_c_pz: at each order K from 0 to 10, in Float32 and Float64, whether
# every output of lda_c_vwn, lda_c_vwn_rpa and lda_c_pz through `xc_derivatives` stays within
# `point_bound` of LDAReference against the same functional converted exactly to 256-bit BigFloat, at
# the densities 2^p for the three largest p up to n_max. lda_c_pw and lda_c_pw_mod are evaluated at the same points as the
# control: the limit is theirs. Not run by the test suite.
#
#     julia --project=PureXC/test PureXC/test/scans/lda_density_max.jl run W NW [NAME,…] > out_W.txt
#     julia --project=PureXC/test PureXC/test/scans/lda_density_max.jl summary out_*.txt
#
# `run W NW` evaluates the points whose index is W modulo NW (W = 0 … NW − 1), so NW processes
# cover every point once (a comma-separated list of names restricts it to those functionals);
# `summary` merges their outputs and prints, per functional, type, order and
# set of splits, whether the limit holds and the worst point.
#
# Two sets of splits of n = 2^p, each point kept only where the input check at order K accepts it:
# - "docstring", the splits of the `_lda_density_max` docstring: n, (n, 0), (0, n), (n/2, n/2),
#   (3n/4, n/4), (n, x) and (x, n) for x ∈ {2e-15, 1e-6, 1}, and (n, r·n) for r log-spaced over
#   [1e-9, 1] (Float32, 37 values) or [1e-17, 1] (Float64, 69 values); in Float64 also (n, r·n),
#   (n/2, r·n/2) and their mirrors for r every 5e-18 over [5e-17, 4.5e-16] and every 1e-18 over
#   [9e-17, 1.3e-16], across ε_ζ/2 and ε_ζ, and r log-spaced over [1e-17, 1e-14] (13 values);
# - "total n", the same ratios with the total held at n: (n/(1 + r), r·n/(1 + r)) and its mirror.
#
# A polarized point where the smaller of u± = 2n_σ/n_r of the raised channels, formed in the input
# type as `_zeta_parts` forms it and exactly, lies on different sides of ε_ζ is skipped and counted:
# rule 3 then applies to one evaluation and not to the other. The error is `error_eps` of LDAReference and the bound
# `point_bound`, as in the VWN orders-0-to-10 items. The BigFloat evaluation skips the input
# check, which would reject an exact total density that the input type rounds to n_max.

using PureXC, Printf

let ex = Meta.parseall(read(joinpath(dirname(@__DIR__), "lda_tests.jl"), String))
    modex = only(filter(e -> Meta.isexpr(e, :macrocall) && e.args[1] == Symbol("@testmodule") && e.args[3] == :LDAReference, ex.args))
    Core.eval(Main, Expr(:module, true, modex.args[3], modex.args[4]))
end
using .LDAReference: LDAReference
const L = LDAReference

setprecision(BigFloat, 256)

const BUILDS = (lda_c_pw, lda_c_pw_mod, lda_c_vwn, lda_c_vwn_rpa, lda_c_pz)
const ORDERS = 0:10

function ratios(T)
    T === Float32 && return (exp10.(range(-9, 0; length = 37)), Float64[])
    near = [collect(5.0e-17:5.0e-18:4.5e-16); collect(9.0e-17:1.0e-18:1.3e-16); exp10.(range(-17, -14; length = 13))]
    return (exp10.(range(-17, 0; length = 69)), near)
end

function docstring_splits(T, n)
    out = Any[n, (n, zero(T)), (zero(T), n), (n / 2, n / 2), (n / 4 * 3, n / 4)]
    for x in (T(2.0e-15), T(1.0e-6), one(T))
        push!(out, (n, x), (x, n))
    end
    wide, near = ratios(T)
    append!(out, (n, T(r * n)) for r in wide)
    for r in near
        push!(out, (n, T(r * n)), (T(r * n), n), (n / 2, T(r * n / 2)), (T(r * n / 2), n / 2))
    end
    return out
end

function total_splits(T, n)
    part(r) = (T(n / (1 + r)), T(r * n / (1 + r)))
    out = Any[]
    for r in Iterators.flatten(ratios(T))
        a, b = part(r)
        push!(out, (a, b), (b, a))
    end
    return out
end

function all_points(builds = BUILDS)
    pts = Any[]
    for T in (Float32, Float64), K in ORDERS
        P = exponent(PureXC._lda_density_max(T, Val(K)))
        for p in (P - 2):P, (set, splits) in (("docstring", docstring_splits), ("total n", total_splits))
            for x in splits(T, ldexp(one(T), p)), build in builds
                push!(pts, (build, T, K, set, p, x))
            end
        end
    end
    return pts
end

straddles(f, x::Real) = false
function straddles(f, x::Tuple)
    t = f.thresholds
    a, b = max(x[1], t.density), max(x[2], t.density)
    u, ue = 2 * min(a, b) / (a + b), 2 * min(big(a), big(b)) / (big(a) + big(b))
    return (u < t.zeta) != (ue < t.zeta)
end

mutable struct Tally
    n::Int
    rejected::Int
    skipped::Int
    worst::Float64
    worst_at::Any
end
Tally() = Tally(0, 0, 0, 0.0, nothing)

function scan_points(w, nw, builds = BUILDS)
    pts = all_points(builds)
    res = Dict{Tuple{String, String, Int, String}, Tally}()
    t0 = time()
    for i in eachindex(pts)
        mod(i, nw) == w || continue
        build, T, K, set, p, x = pts[i]
        f = build(T)
        m = get!(Tally, res, (string(build), string(T), K, set))
        PureXC._inputs_ok(f, Val(K), x) || (m.rejected += 1; continue)
        straddles(f, x) && (m.skipped += 1; continue)
        m.n += 1
        got = xc_derivatives(f, Val(K), x)
        want = PureXC._xc_derivatives_unchecked(L.exact_big(f), Val(K), map(big, x))
        r = L.error_eps(got, want, T) / L.point_bound(f, x, T, K)
        r > m.worst && ((m.worst, m.worst_at) = (r, (p, x)))
    end
    for (k, m) in sort(collect(res); by = first)
        println("RESULT\t", join(k, "\t"), "\t", m.n, "\t", m.rejected, "\t", m.skipped, "\t", m.worst, "\t", repr(m.worst_at))
    end
    @printf("DONE worker %d of %d, %d points, %.0f s\n", w, nw, count(i -> mod(i, nw) == w, eachindex(pts)), time() - t0)
    return
end

function scan_summary(files)
    res = Dict{Tuple{String, String, Int, String}, Any}()
    for file in files, line in eachline(file)
        startswith(line, "RESULT\t") || continue
        c = split(line, '\t')
        key = (c[2], c[3], parse(Int, c[4]), c[5])
        n, rejected, skipped, worst = parse(Int, c[6]), parse(Int, c[7]), parse(Int, c[8]), parse(Float64, c[9])
        old = get(res, key, (0, 0, 0, -Inf, ""))
        res[key] = (old[1] + n, old[2] + rejected, old[3] + skipped, worst > old[4] ? worst : old[4], worst > old[4] ? c[10] : old[5])
    end
    println("functional\tT\tK\tsplits\tlog2 n_max\tpoints\trejected\tskipped\tmax error/bound\tverdict\tat (p, point)")
    for (k, v) in sort(collect(res); by = first)
        T = k[2] == "Float32" ? Float32 : Float64
        println(join(k, "\t"), "\t", exponent(PureXC._lda_density_max(T, Val(k[3]))), "\t", v[1], "\t", v[2], "\t", v[3], "\t", @sprintf("%.4g", v[4]), "\t", v[4] <= 1 ? "pass" : "FAIL", "\t", v[5])
    end
    for set in ("docstring", "total n"), name in sort(unique(first.(collect(keys(res)))))
        ok = all(v -> v[4] <= 1, (v for (k, v) in res if k[1] == name && k[4] == set))
        println("\n", name, ", ", set, " splits: the limit holds at every order: ", ok)
    end
    return
end

if ARGS[1] == "run"
    scan_points(parse(Int, ARGS[2]), parse(Int, ARGS[3]), length(ARGS) >= 4 ? Tuple(getfield(PureXC, Symbol(s)) for s in split(ARGS[4], ',')) : BUILDS)
elseif ARGS[1] == "summary"
    scan_summary(ARGS[2:end])
elseif ARGS[1] == "count"
    println(length(all_points()), " points")
else
    error("usage: lda_density_max.jl run W NW [NAME,…] | summary files... | count")
end
