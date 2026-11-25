# The measurement of `_float32_max_order` of the LDA correlations of n and ζ (`src/lda/pw92.jl`,
# `src/lda/vwn.jl`) and of the GGAs `b88_x` and `lyp_c` (`src/gga/`): for each order K from 0 to 4,
# whether every output of the functional built for Float32 and evaluated in pure Float32
# (`_derivatives_at` of the
# Float32 functional, the path `xc_derivatives` takes at an order at most `_float32_max_order`) stays
# within its bound against the same functional converted exactly to 256-bit BigFloat, over the
# splits of `_lda_density_max`. Not run by the test suite.
#
#     julia --project=PureXC/test PureXC/test/scans/point_float32_order.jl run W NW [lda|gga] > out_W.txt
#     julia --project=PureXC/test PureXC/test/scans/point_float32_order.jl summary out_*.txt
#
# `run W NW` evaluates the points whose index is W modulo NW (W = 0 … NW − 1), so NW processes
# cover every point once (`lda` or `gga` restricts it to the LDA or GGA functionals); `summary`
# merges their outputs and prints, per functional and order, whether it passes and its worst entry,
# and the measured `_float32_max_order`: the largest K such that every order from 0 to K passes,
# with each entry of the worst output at the next order (and, for VWN, the error of G of each set
# there).
#
# Points, in Float32, each kept at order K only where the input check at order K accepts it: the
# densities n = 2^p for p = −49 … 95 (2^95 is `_lda_density_max(Float32, Val(K))` for K = 0 to 10)
# and, at each, the splits of `_lda_density_max`: n, (n, 0), (0, n), (n/2, n/2), (3n/4, n/4),
# (n, x) and (x, n) for x ∈ {2e-15, 1e-6, 1}, and (n, r·n) for 37 ratios r log-spaced over
# [1e-9, 1]; and the splits near full polarization of "LDA functionals at orders 0 to 10",
# (n/2, r·n/2) and its mirror for r ∈ {5e-8, 6.3e-8, 1e-7, 2e-7}. A polarized point is skipped where
# the thresholds rule applies to one evaluation and not to the other: where its total density,
# summed exactly and in Float32, lies on different sides of n_thr, or where the smaller of 1 ± ζ of
# the raised channels, formed in Float32 and exactly, lies on different sides of ε_ζ (rule 3).
#
# An order passes when, at every point, `error_eps` of LDAReference (the largest error of each
# output relative to its largest entry, in eps(Float32), with an infinity of the right sign required
# exactly where the exact entry exceeds floatmax(Float32)) is within `point_bound` of LDAReference
# for an evaluation in the functional's own type: 2100 (3400 for VWN) at K ≤ 3 and 1000 above, plus 8κ where the
# factor (1 ± ζ)^(4/3) of the smaller channel is kept.
#
# The GGAs `b88_x` and `lyp_c` (`src/gga/`) are measured the same way at the same densities, up
# to n = 2^45 (`_gga_density_max(Float32, Val(K))`), and splits, each at the PBE reduced gradient
# s² (restricted) or s_σ² (each channel) of 0, 2^−10, 1, 2^10, 2^30, 2^60, 2^100 and 2^126 where σ
# is finite in Float32 and the input check accepts it (σ_αβ = ½√(σ_αα σ_ββ)); for `lyp_c` the
# reduced gradient is that of its domain limit, at the total density (`lyp_gradient`). A polarized
# point is skipped where its total density, summed exactly and in Float32, lies on different sides
# of n_thr. The error is `point_error` of BLYPReference (per entry against the largest normalized
# Taylor coefficient of its order, or for `lyp_c` of the sum of the magnitudes of its two terms
# (`reference_scales`), in eps(Float32), with the seed scales of the Float32 evaluation), within
# `point_bound` of BLYPReference for an evaluation in the functional's own type (its Float64 form).

using PureXC, Printf

for (file, name) in (("lda_tests.jl", :LDAReference), ("blyp_tests.jl", :BLYPReference))
    ex = Meta.parseall(read(joinpath(dirname(@__DIR__), file), String))
    modex = only(filter(e -> Meta.isexpr(e, :macrocall) && e.args[1] == Symbol("@testmodule") && e.args[3] == name, ex.args))
    Core.eval(Main, Expr(:module, true, modex.args[3], modex.args[4]))
end
using .LDAReference: LDAReference
using .BLYPReference: BLYPReference
const L = LDAReference
const B = BLYPReference

setprecision(BigFloat, 256)

const BUILDS = (lda_c_pw, lda_c_pw_mod, lda_c_vwn, lda_c_vwn_rpa)
const ORDERS = 0:4

function splits(n)
    out = Any[n, (n, 0.0f0), (0.0f0, n), (n / 2, n / 2), (n / 4 * 3, n / 4)]
    for x in (2.0f-15, 1.0f-6, 1.0f0)
        push!(out, (n, x), (x, n))
    end
    append!(out, (n, Float32(r * n)) for r in exp10.(range(-9, 0; length = 37)))
    for r in (5.0e-8, 6.3e-8, 1.0e-7, 2.0e-7)
        push!(out, (n / 2, Float32(r * n / 2)), (Float32(r * n / 2), n / 2))
    end
    return out
end

all_points() = unique(Any[x for p in -49:95 for x in splits(ldexp(1.0f0, p))])

straddles(f, x::Real) = false
function straddles(f, x::Tuple)
    t = f.thresholds
    (big(x[1]) + big(x[2]) < big(t.density)) != (x[1] + x[2] < t.density) && return true
    a, b = max(x[1], t.density), max(x[2], t.density)
    ζ, ζe = (a - b) / (a + b), (big(a) - big(b)) / (big(a) + big(b))
    return (min(1 + ζ, 1 - ζ) < t.zeta) != (min(1 + ζe, 1 - ζe) < t.zeta)
end

# The bound of `point_bound` for an evaluation in the functional's own type: its Float64 form, which
# reads the thresholds of `f` and has no shortcut for an order above `_float32_max_order`.
bound(f, x, K) = L.point_bound(f, x, Float64, K)

mutable struct Tally
    n::Int
    skipped::Int
    worst::Float64
    worst_at::Any
end
Tally() = Tally(0, 0, 0.0, nothing)

function scan_points(w, nw)
    pts = all_points()
    res = Dict{Tuple{String, Int}, Tally}()
    t0 = time()
    for i in eachindex(pts)
        mod(i, nw) == w || continue
        x = pts[i]
        for build in BUILDS, K in ORDERS
            f = build(Float32)
            m = get!(Tally, res, (string(build), K))
            PureXC._inputs_ok(f, Val(K), x) || continue
            straddles(f, x) && (m.skipped += 1; continue)
            m.n += 1
            got = PureXC._derivatives_at(f, Val(K), x)
            want = PureXC._xc_derivatives_unchecked(L.exact_big(f), Val(K), map(big, x))
            b = bound(f, x, K)
            for name in keys(want)
                r = L.error_eps(NamedTuple{(name,)}((getfield(got, name),)), NamedTuple{(name,)}((getfield(want, name),)), Float32) / b
                r > m.worst && ((m.worst, m.worst_at) = (r, (x, name, b)))
            end
        end
    end
    for (k, m) in sort(collect(res); by = first)
        println("RESULT\t", k[1], "\t", k[2], "\t", m.n, "\t", m.skipped, "\t", m.worst, "\t", repr(m.worst_at))
    end
    @printf("DONE worker %d of %d, %d points, %.0f s\n", w, nw, count(i -> mod(i, nw) == w, eachindex(pts)), time() - t0)
    return
end

function scan_summary(files)
    res = Dict{Tuple{String, Int}, Any}()
    for file in files, line in eachline(file)
        startswith(line, "RESULT\t") || continue
        c = split(line, '\t')
        key = (c[2], parse(Int, c[3]))
        n, skipped, worst = parse(Int, c[4]), parse(Int, c[5]), parse(Float64, c[6])
        old = get(res, key, (0, 0, -Inf, ""))
        res[key] = (old[1] + n, old[2] + skipped, worst > old[3] ? worst : old[3], worst > old[3] ? c[7] : old[4])
    end
    println("functional\tK\tpoints\tskipped\tmax error/bound\tverdict\tat (point, output, bound)")
    for (k, v) in sort(collect(res); by = first)
        println(join(k, "\t"), "\t", v[1], "\t", v[2], "\t", @sprintf("%.4g", v[3]), "\t", v[3] <= 1 ? "pass" : "FAIL", "\t", v[4])
    end
    println()
    for name in sort(unique(first.(collect(keys(res)))))
        k32 = -1
        for K in ORDERS
            haskey(res, (name, K)) && res[(name, K)][3] <= 1 || break
            k32 = K
        end
        println("measured _float32_max_order for ", name, "(Float32): ", k32)
        haskey(res, (name, k32 + 1)) || continue
        at = eval(Meta.parse(res[(name, k32 + 1)][4]))
        name in map(string, GGA_BUILDS) ? failing_gga_entry(name, k32 + 1, at) : failing_entry(name, k32 + 1, at)
    end
    return
end

# The worst output at the first failing order K of the functional `name`, at its point x: each entry
# in pure Float32 and exact, and its error in eps(Float32) relative to its own exact value. For VWN,
# also x = r_s^(1/2) and the error of G of (E1) for each set, in pure Float32, relative to G.
function failing_entry(name, K, (x, output, b))
    f = getfield(PureXC, Symbol(name))(Float32)
    got = getfield(PureXC._derivatives_at(f, Val(K), x), output)
    want = getfield(PureXC._xc_derivatives_unchecked(L.exact_big(f), Val(K), map(big, x)), output)
    println("  failing entry at K = ", K, ", ", x, ", ", output, " (bound ", @sprintf("%.4g", b), "):")
    for j in eachindex(want)
        err = iszero(want[j]) ? NaN : Float64(abs(big(got[j]) - want[j]) / abs(want[j]) / eps(Float32))
        println("    entry ", j, ": pure Float32 ", got[j], ", exact ", @sprintf("%.6g", Float64(want[j])), ", error ", @sprintf("%.4g", err), " eps of the entry")
    end
    f isa Union{PureXC.VWNCorrelation, PureXC.VWNRPACorrelation} || return
    n = x isa Tuple ? x[1] + x[2] : x
    xs, xb = sqrt(PureXC._seitz_radius(n)), sqrt(PureXC._seitz_radius(big(n)))
    println("    x = r_s^(1/2) = ", @sprintf("%.4g", Float64(xb)))
    for (i, set) in enumerate(f.sets)
        G, Gb = PureXC._vwn_G(xs, set), PureXC._vwn_G(xb, map(big, set))
        println("    G of set ", i, ": pure Float32 ", G, ", exact ", @sprintf("%.6g", Float64(Gb)), ", error ", @sprintf("%.4g", Float64(abs(big(G) - Gb) / abs(Gb) / eps(Float32))), " eps")
    end
    return
end

const GGA_BUILDS = (b88_x, lyp_c)
const GGA_S2 = (0, 2.0^-10, 1, 2.0^10, 2.0^30, 2.0^60, 2.0^100, 2.0^126)

# The GGA points: each split of `splits` up to n = 2^45 at each s² of GGA_S2, as (ρ, g). σ is formed
# per functional by `gga_gradient`.
all_gga_points() = Any[(x, g) for x in unique(Any[x for p in -49:45 for x in splits(ldexp(1.0f0, p))]) for g in GGA_S2]

# σ at the reduced gradient g of the functional's domain limit: per channel for `b88_x`, at the total
# density for `lyp_c` (`lyp_gradient` of BLYPReference).
gga_gradient(build, x, g) = build === lyp_c ? B.lyp_gradient(Float32, x, big(g)) : B.gradient(Float32, x, big(g))

gga_straddles(f, x::Real) = false
gga_straddles(f, x::Tuple) = (big(x[1]) + big(x[2]) < big(f.thresholds.density)) != (x[1] + x[2] < f.thresholds.density)

function scan_gga_points(w, nw)
    pts = all_gga_points()
    res = Dict{Tuple{String, Int}, Tally}()
    t0 = time()
    for i in eachindex(pts)
        mod(i, nw) == w || continue
        ρ, g = pts[i]
        for build in GGA_BUILDS, K in ORDERS
            f = build(Float32)
            m = get!(Tally, res, (string(build), K))
            σ = gga_gradient(build, ρ, g)
            all(isfinite, σ) || continue
            PureXC._inputs_ok(f, Val(K), ρ, σ) || continue
            gga_straddles(f, ρ) && (m.skipped += 1; continue)
            m.n += 1
            got = PureXC._derivatives_at(f, Val(K), ρ, σ)
            want = PureXC._xc_derivatives_unchecked(B.exact_big(f), Val(K), map(big, ρ), map(big, σ))
            lay = B.layout(ρ isa Tuple ? 2 : 1, ρ isa Tuple ? 3 : 1, K)
            nrm = B.normalizers(f, K, ρ, σ, Float32, lay)
            sc = B.reference_scales(f, K, ρ, σ, want, Float32, nrm, lay)
            b = B.point_bound(f, Float64, K)
            for (k, name) in enumerate(keys(want))
                one_field(t) = NamedTuple{(name,)}((getfield(t, name),))
                r = B.error_eps(one_field(got), one_field(want), nrm[k:k], lay[k:k], sc, Float32; bound = b) / b
                r > m.worst && ((m.worst, m.worst_at) = (r, ((ρ, σ), name, b)))
            end
        end
    end
    for (k, m) in sort(collect(res); by = first)
        println("RESULT\t", k[1], "\t", k[2], "\t", m.n, "\t", m.skipped, "\t", m.worst, "\t", repr(m.worst_at))
    end
    @printf("DONE gga worker %d of %d, %d points, %.0f s\n", w, nw, count(i -> mod(i, nw) == w, eachindex(pts)), time() - t0)
    return
end

# The worst output at the first failing order K of a GGA, at its point (ρ, σ): each entry in pure
# Float32 and exact, and its error in eps(Float32) relative to its own exact value.
function failing_gga_entry(name, K, ((ρ, σ), output, b))
    f = getfield(PureXC, Symbol(name))(Float32)
    got = getfield(PureXC._derivatives_at(f, Val(K), ρ, σ), output)
    want = getfield(PureXC._xc_derivatives_unchecked(B.exact_big(f), Val(K), map(big, ρ), map(big, σ)), output)
    println("  failing entry at K = ", K, ", ρ = ", ρ, ", σ = ", σ, ", ", output, " (bound ", @sprintf("%.4g", b), "):")
    for j in eachindex(want)
        err = iszero(want[j]) ? NaN : Float64(abs(big(got[j]) - want[j]) / abs(want[j]) / eps(Float32))
        println("    entry ", j, ": pure Float32 ", got[j], ", exact ", @sprintf("%.6g", Float64(want[j])), ", error ", @sprintf("%.4g", err), " eps of the entry")
    end
    return
end

if ARGS[1] == "run"
    w, nw = parse(Int, ARGS[2]), parse(Int, ARGS[3])
    which = length(ARGS) >= 4 ? ARGS[4] : "all"
    which in ("all", "lda") && scan_points(w, nw)
    which in ("all", "gga") && scan_gga_points(w, nw)
elseif ARGS[1] == "summary"
    scan_summary(ARGS[2:end])
elseif ARGS[1] == "count"
    println(length(all_points()), " points")
else
    error("usage: point_float32_order.jl run W NW [lda|gga] | summary files... | count")
end
