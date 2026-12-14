# The measurement of `_float32_max_order` of every functional (`src/lda/`, `src/gga/`): for each
# order K from 0 to 4, whether every output entry of the functional built
# for Float32 and evaluated in pure Float32 (`_derivatives_at` of the Float32 functional, the path
# `xc_derivatives` takes at an order at most `_float32_max_order`) stays within its per-entry bound
# against its own exact value, over the splits of `_lda_density_max`. Not run by the test suite.
#
#     julia --project=PureXC/test PureXC/test/scans/point_float32_order.jl run W NW [lda|gga [NAME,…]] > out_W.txt
#     julia --project=PureXC/test PureXC/test/scans/point_float32_order.jl summary out_*.txt
#     julia --project=PureXC/test PureXC/test/scans/point_float32_order.jl failures NAME K W NW
#     julia --project=PureXC/test PureXC/test/scans/point_float32_order.jl mgga [tpss_x|scan_x|m06l_x|m062x_x]
#     julia --project=PureXC/test PureXC/test/scans/point_float32_order.jl scan_c
#     julia --project=PureXC/test PureXC/test/scans/point_float32_order.jl m06l_c|m062x_c
#
# `run W NW` evaluates the points whose index is W modulo NW (W = 0 … NW − 1), so NW processes
# cover every point once (`lda` or `gga` restricts it to the LDA or GGA functionals, and a
# comma-separated list of names after either to those functionals); `summary` merges their outputs and
# prints, per functional and order, whether it passes, its worst entry (its error over its bound,
# at most which every entry of that order stays), its largest bound in eps(Float32), the number of
# entries whose bound is at least 1/eps(Float32), the number of entries whose condition in the
# inputs as given (`raw_condition_in` of PerEntry) is at least 1/eps(Float32), which the verdict
# does not use (such an entry is not determined by its Float32 inputs, whatever the evaluation),
# the number of points skipped for a σ-floor straddle (below), and the measured
# `_float32_max_order`: the largest K such that every order from 0 to K passes, with each entry of
# the worst output at the next order where an error exceeds its bound there. `failures NAME K W NW`
# lists every GGA point (index W modulo NW) at which an entry of the GGA NAME at order K exceeds
# its bound, with its worst entry, error and bound.
#
# Points, in Float32, each kept at order K only where the input check at order K accepts it: the
# densities n = 2^p for p = −49 … 95 (2^95 is `_lda_density_max(Float32, Val(K))` for K = 0 to 4)
# and, at each, the splits of `_lda_density_max`: n, (n, 0), (0, n), (n/2, n/2), (3n/4, n/4),
# (n, x) and (x, n) for x ∈ {2e-15, 1e-6, 1}, and (n, r·n) for 37 ratios r log-spaced over
# [1e-9, 1]; and the splits near full polarization of `order_sweep` of LDAReference,
# (n/2, r·n/2) and its mirror for r ∈ {5e-8, 6.3e-8, 1e-7, 2e-7}. A polarized point is skipped where
# the thresholds rule applies to one evaluation and not to the other: where its total density,
# summed exactly and in Float32, lies on different sides of n_thr, or where the smaller of
# u± = 2n_σ/n_r of the raised channels, formed in Float32 as `_zeta_parts` forms it and exactly,
# lies on different sides of ε_ζ (rule 3 of the LDAs, rule 4 of `pbe_c`).
#
# The GGAs are measured at the same densities, up to n = 2^45 (`_gga_density_max(Float32, Val(K))`),
# and splits, each at the PBE reduced gradient s² (restricted) or s_σ² (each channel) of 0, 2^−10,
# 1, 2^10, 2^30, 2^60, 2^100 and 2^126 where σ is finite in Float32 and the input check accepts it
# (`gradient` of BLYPReference); for `lyp_c` the reduced gradient is that of its domain limit, at
# the total density (`lyp_gradient`). Each polarized point is taken with four σ_αβ
# (`sigma_ab_variants`): ½√(σ_αα σ_ββ) of the exact σ_αα and σ_ββ, 0, −c and −prevfloat(c), with
# c = √σ_αα·√σ_ββ of the rounded ones, rounded to Float32 (one variant where c = 0). For `pbe_c` a
# polarized point is also skipped, and counted, where the total σ_tot = σ_αα + 2σ_αβ + σ_ββ of the
# components raised to σ_floor, formed in Float32 in the order of the evaluation and exactly, lies
# on different sides of σ_floor, where the evaluation raises it.
#
# The criterion is that of `entries_ok` of PerEntry in Float32: each entry's error against
# `exact_spec` (here at 256 bits), relative where the exact value is within the range of Float32
# (`entry_error`), within `float32_bound` in its pure Float32 form (`in_float32 = true`) at every
# order; and every such entry's bound below 1 relative, fewer than 1/eps(Float32) eps(Float32): an
# order at which the bound of some entry allows no correct bit is not evaluated in pure Float32.
# The bound is formed at every point; an entry whose exact value is outside the normal range of
# Float32 is judged absolutely by `entry_error` and has no relative bound.

using PureXC, Printf, Random

for (file, name) in (("blyp_tests.jl", :BLYPReference), ("per_entry_tests.jl", :PerEntry))
    ex = Meta.parseall(read(joinpath(dirname(@__DIR__), file), String))
    modex = only(filter(e -> Meta.isexpr(e, :macrocall) && e.args[1] == Symbol("@testmodule") && e.args[3] == name, ex.args))
    Core.eval(Main, Expr(:module, true, modex.args[3], modex.args[4]))
end
using .BLYPReference: BLYPReference
using .PerEntry: PerEntry
const B = BLYPReference
const E = PerEntry

const BUILDS = (lda_x, lda_c_pw, lda_c_pw_mod, lda_c_vwn, lda_c_vwn_rpa, lda_c_pz)
orders(build) = 0:4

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

# Whether the rule on the total density (rule 1), or a rule on u± (the ζ factors of the LDAs and of
# `pbe_c`), decides differently in Float32 and exactly.
straddles(f, x::Real) = false
function straddles(f, x::Tuple)
    t = f.thresholds
    (big(x[1]) + big(x[2]) < big(t.density)) != (x[1] + x[2] < t.density) && return true
    f isa Union{PureXC.LDAExchange, PureXC.PBEExchange, PureXC.B88Exchange, PureXC.LYPCorrelation} && return false
    a, b = max(x[1], t.density), max(x[2], t.density)
    u, ue = 2 * min(a, b) / (a + b), 2 * min(big(a), big(b)) / (big(a) + big(b))
    return (u < t.zeta) != (ue < t.zeta)
end

# Whether σ_tot of polarized `pbe_c`, formed in Float32 and exactly, lies on different sides of
# σ_floor.
sigma_straddles(f, x) = false
function sigma_straddles(f::PureXC.PBECorrelation, x::Tuple{Tuple, Tuple})
    σ, fl = x[2], f.thresholds.sigma_floor
    a, b = max(σ[1], fl), max(σ[3], fl)
    return (E.float_sigma_total(a, σ[2], b) < fl) != (big(a) + 2 * big(σ[2]) + big(b) < big(fl))
end

mutable struct Tally
    n::Int
    skipped::Int
    worst::Float64
    worst_at::Any
    big_bound::Float64
    big_bound_at::Any
    no_bits::Int
    raw_no_bits::Int
    sigma_skipped::Int
end
Tally() = Tally(0, 0, 0.0, nothing, 0.0, nothing, 0, 0, 0)

# For the entries of f at order K and point x (the inputs of `xc_derivatives`): the largest error
# over bound and its entry, the largest bound in eps(Float32) and its entry, and the number of
# entries whose bound is at least 1/eps(Float32), and the number whose `raw_condition_in` is,
# over the entries whose exact value is within the normal range of Float32.
function worst_entry(f, ::Val{K}, x) where {K}
    got = PureXC._derivatives_at(f, Val(K), x...)
    want = E.exact_at(E.exact_spec, f, Val(K), x, 256)
    err = E.entrywise((g, w) -> E.entry_error(g, w, Float32) / eps(Float32), got, want)
    bound = E.float32_bound(f, Val(K), x...; in_float32 = true)
    raw = E.raw_condition_in(f, Val(K), x...)
    worst, at = 0.0, nothing
    big, big_at, no_bits, raw_no_bits = 0.0, nothing, 0, 0
    for name in keys(err), (i, e) in enumerate(E.flat(err[name]))
        w = abs(E.flat(want[name])[i])
        relative = floatmin(Float32) <= w <= floatmax(Float32)
        b = E.flat(bound[name])[i]
        if relative
            b >= 1 / eps(Float32) && (no_bits += 1)
            E.flat(raw[name])[i] >= 1 / eps(Float32) && (raw_no_bits += 1)
            b > big && ((big, big_at) = (b, (name, i)))
        end
        iszero(e) && continue
        r = isfinite(e) && relative ? e / b : Inf
        r > worst && ((worst, at) = (r, (name, i)))
    end
    return worst, at, big, big_at, no_bits, raw_no_bits
end

function scan(builds, points, w, nw, label)
    res = Dict{Tuple{String, Int}, Tally}()
    t0 = time()
    for i in eachindex(points)
        mod(i, nw) == w || continue
        for build in builds, K in orders(build)
            f = build(Float32)
            m = get!(Tally, res, (string(build), K))
            x = points[i](build)
            isnothing(x) && continue
            all(v -> all(isfinite, v isa Tuple ? v : (v,)), x) || continue
            PureXC._inputs_ok(f, Val(K), x...) || continue
            straddles(f, x[1]) && (m.skipped += 1; continue)
            sigma_straddles(f, x) && (m.skipped += 1; m.sigma_skipped += 1; continue)
            m.n += 1
            r, at, b, b_at, nb, rnb = worst_entry(f, Val(K), x)
            r > m.worst && ((m.worst, m.worst_at) = (r, (x, at...)))
            b > m.big_bound && ((m.big_bound, m.big_bound_at) = (b, (x, b_at...)))
            m.no_bits += nb
            m.raw_no_bits += rnb
        end
    end
    for (k, m) in sort(collect(res); by = first)
        println("RESULT\t", k[1], "\t", k[2], "\t", m.n, "\t", m.skipped, "\t", m.worst, "\t", repr(m.worst_at), "\t", m.big_bound, "\t", repr(m.big_bound_at), "\t", m.no_bits, "\t", m.raw_no_bits, "\t", m.sigma_skipped)
    end
    @printf("DONE %s worker %d of %d, %d points, %.0f s\n", label, w, nw, count(i -> mod(i, nw) == w, eachindex(points)), time() - t0)
    return
end

scan_points(w, nw, builds = BUILDS) = scan(builds, [build -> (x,) for x in all_points()], w, nw, "lda")

const GGA_BUILDS = (pbe_x, pbe_c, b88_x, lyp_c, p86_c, mpw91_x)
const GGA_S2 = (0, 2.0^-10, 1, 2.0^10, 2.0^30, 2.0^60, 2.0^100, 2.0^126)

# The j-th σ of `sigma_ab_variants` at the reduced gradient g of the functional's domain limit
# (per channel, except at the total density for `lyp_c`: `lyp_gradient` of BLYPReference), or
# `nothing` where there are fewer than j.
function gga_gradient(build, x, g, j)
    vs = B.sigma_ab_variants(build === lyp_c ? B.lyp_gradient(Float32, x, big(g)) : B.gradient(Float32, x, big(g)))
    return j <= length(vs) ? vs[j] : nothing
end

# The GGA points: each split of `splits` up to n = 2^45 at each s² of GGA_S2, as (ρ, σ), σ formed
# per functional by `gga_gradient`, or `nothing` where it gives none.
all_gga_points() = Any[
    build -> (σ = gga_gradient(build, x, g, j); isnothing(σ) ? nothing : (x, σ))
        for x in unique(Any[x for p in -49:45 for x in splits(ldexp(1.0f0, p))]) for g in GGA_S2 for j in (x isa Tuple ? (1:4) : (1:1))
]

scan_gga_points(w, nw, builds = GGA_BUILDS) = scan(builds, all_gga_points(), w, nw, "gga")

function scan_summary(files)
    res = Dict{Tuple{String, Int}, Any}()
    for file in files, line in eachline(file)
        startswith(line, "RESULT\t") || continue
        c = split(line, '\t')
        key = (c[2], parse(Int, c[3]))
        n, skipped, worst = parse(Int, c[4]), parse(Int, c[5]), parse(Float64, c[6])
        b, nb = parse(Float64, c[8]), parse(Int, c[10])
        rnb, ss = parse(Int, c[11]), parse(Int, c[12])
        old = get(res, key, (0, 0, -Inf, "", -Inf, "", 0, 0, 0))
        res[key] = (
            old[1] + n, old[2] + skipped, worst > old[3] ? worst : old[3], worst > old[3] ? c[7] : old[4],
            b > old[5] ? b : old[5], b > old[5] ? c[9] : old[6], old[7] + nb, old[8] + rnb, old[9] + ss,
        )
    end
    # An order passes when every error is within its bound and no bound reaches 1/eps(Float32).
    passes(v) = v[3] <= 1 && iszero(v[7])
    println("functional\tK\tpoints\tskipped\tmax error/bound\tmax bound (eps)\tbounds >= 1/eps\traw κ_in >= 1/eps (not gated)\tσ-floor straddles\tverdict\tworst at (point, output, index)\tlargest bound at")
    for (k, v) in sort(collect(res); by = first)
        println(join(k, "\t"), "\t", v[1], "\t", v[2], "\t", @sprintf("%.4g", v[3]), "\t", @sprintf("%.4g", v[5]), "\t", v[7], "\t", v[8], "\t", v[9], "\t", passes(v) ? "pass" : "FAIL", "\t", v[4], "\t", v[6])
    end
    println()
    for name in sort(unique(first.(collect(keys(res)))))
        build = getfield(PureXC, Symbol(name))
        k32 = -1
        for K in orders(build)
            haskey(res, (name, K)) && passes(res[(name, K)]) || break
            k32 = K
        end
        println("measured _float32_max_order for ", name, "(Float32): ", k32, " (in src: ", PureXC._float32_max_order(typeof(build(Float32))), ")")
        haskey(res, (name, k32 + 1)) && res[(name, k32 + 1)][3] > 1 || continue
        failing_entry(build, k32 + 1, eval(Meta.parse(res[(name, k32 + 1)][4])))
    end
    return
end

# The worst output at the first failing order K of a functional, at its point: each entry in pure
# Float32 and exact, its error and its bound in eps(Float32), and its factor κ (`kappa`).
function failing_entry(build, K, (x, output, index))
    f = build(Float32)
    got = E.flat(getfield(PureXC._derivatives_at(f, Val(K), x...), output))
    want = E.flat(getfield(E.exact_at(E.exact_spec, f, Val(K), x, 256), output))
    bound = E.flat(getfield(E.float32_bound(f, Val(K), x...; in_float32 = true), output))
    κ = E.flat(getfield(E.kappa(f, Val(K), x...), output))
    println("  failing entry at K = ", K, ", ", x, ", ", output, "[", index, "]:")
    for j in eachindex(want)
        err = E.entry_error(got[j], want[j], Float32) / eps(Float32)
        println("    entry ", j, ": pure Float32 ", got[j], ", exact ", @sprintf("%.6g", Float64(want[j])), ", error ", @sprintf("%.4g", err), " eps, bound ", @sprintf("%.4g", bound[j]), ", κ ", @sprintf("%.4g", κ[j]))
    end
    return
end

# Every GGA point of `all_gga_points` (index W modulo NW) at which an entry of `build` at order K in
# pure Float32 exceeds its bound: the point, the worst entry, its error and its bound in
# eps(Float32).
function gga_failures(build, K, w, nw)
    f = build(Float32)
    pts = all_gga_points()
    for i in eachindex(pts)
        mod(i, nw) == w || continue
        x = pts[i](build)
        isnothing(x) && continue
        all(v -> all(isfinite, v isa Tuple ? v : (v,)), x) || continue
        PureXC._inputs_ok(f, Val(K), x...) || continue
        straddles(f, x[1]) && continue
        sigma_straddles(f, x) && continue
        r, at, _ = worst_entry(f, Val(K), x)
        r > 1 || continue
        got = E.flat(getfield(PureXC._derivatives_at(f, Val(K), x...), at[1]))[at[2]]
        want = E.flat(getfield(E.exact_at(E.exact_spec, f, Val(K), x, 256), at[1]))[at[2]]
        b = E.flat(getfield(E.float32_bound(f, Val(K), x...; in_float32 = true), at[1]))[at[2]]
        @printf("FAIL\t%s\t%s[%d]\terror %.4g eps\tbound %.4g\n", repr(x), at[1], at[2], E.entry_error(got, want, Float32) / eps(Float32), b)
        flush(stdout)
    end
    return
end

# `mgga [NAME]`: `tpss_x` (the default) over the points of `TPSSReference.sweep` (`tpss_tests.jl`),
# orders 0 to 2, `scan_x` over those of `SCANReference.sweep` and `SCANReference.skewed`
# (`scan_tests.jl`), `m06l_x` or `m062x_x` over those of `M06Reference.sweep` and `M06Reference.skewed`
# (`m06_tests.jl`), orders 0 to 4, in Float32: per order the count of points with an entry beyond
# its pure-Float32 bound, and per output field the largest error over its bound.
function scan_mgga(name = "tpss_x")
    file, mod, orders, sweeps = name == "tpss_x" ? ("tpss_tests.jl", :TPSSReference, 0:2, (:sweep,)) :
        name == "scan_x" ? ("scan_tests.jl", :SCANReference, 0:4, (:sweep, :skewed)) :
        name in ("m06l_x", "m062x_x") ? ("m06_tests.jl", :M06Reference, 0:4, (:sweep, :skewed)) : error("mgga: no points for $name")
    ex = Meta.parseall(read(joinpath(dirname(@__DIR__), file), String))
    modex = only(filter(e -> Meta.isexpr(e, :macrocall) && e.args[1] == Symbol("@testmodule") && e.args[3] == mod, ex.args))
    R = Core.eval(Main, Expr(:module, true, modex.args[3], modex.args[4]))
    for K in orders
        worst = Dict{Symbol, Float64}()
        failing, total = 0, 0
        for s in sweeps
            Base.invokelatest(
                Base.invokelatest(getproperty, R, s), (name in ("m06l_x", "m062x_x") ? (getfield(PureXC, Symbol(name)),) : ())..., Float32, K, (f, k, x...) -> begin
                    total += 1
                    got = PureXC._derivatives_at(f, k, x...)
                    err = E.entry_errors(f, k, x...; got)
                    b = E.float32_bound(f, k, x...; in_float32 = true)
                    over = false
                    for nm in keys(err), (e, bb) in zip(E.flat(err[nm]), E.flat(b[nm]))
                        r = iszero(e) ? 0.0 : e / (bb * eps(Float32))
                        worst[nm] = max(get(worst, nm, 0.0), r)
                        over |= r > 1
                    end
                    failing += over
                end
            )
        end
        @printf("%s K=%d: %d of %d points with an entry beyond its bound; worst error/bound per field: %s\n", name, K, failing, total, join(("$k $(round(v; sigdigits = 3))" for (k, v) in sort(collect(worst))), ", "))
    end
    return
end

# `scan_c`: `scan_c` in pure Float32 at 1500 restricted and 1500 polarized points of the meta-GGA
# oracle grid (`grid.jl`, above the Float64 and Float32 thresholds, drawn with Xoshiro(3)), orders 0
# to 2: per order the count of points with an entry beyond its pure-Float32 bound, and the worst
# entry. Measured on Julia 1.13.5: order 0, 2 points (1.40 times, e at ((0.5023773, 2.009509),
# (611.5622, 3883.178, 24656.643), (166.63718, 1679.5975))); order 1, 9 points (27.3 times, vtau at
# ((1.0023744e-10, 4.0094977e-10), (3.3095883e-26, 2.1014577e-25, 1.3343424e-24), (1.403485e-16,
# 1.4146243e-15))); order 2, 29 points (18.6 times).
# Mode `m06l_c`, the same points for `m06l_c`: order 0, 117 points (4.72 times, e at ((0.0031547868,
# 0.0031547868), (5.1794145e-11, 5.1794145e-11, 5.1794145e-11), (3.0949952e-6, 3.0949952e-6))); order
# 1, 251 points (4.72 times); order 2, 426 points (non-finite entries below floatmax(Float32) at
# ((1.5452709e-10, 3.962233e-12), (1.6635645e-24, 1.2578248e-26, 9.510441e-29), (1.7513164e-15,
# 3.9047235e-18))).
# Mode `m062x_c`, the same points for `m062x_c` (Julia 1.13.5, aarch64 macOS): order 0, 33 points
# (1.9 times, e at (3.1622776e-9, 8.247848e-28, 1.956475e-16)); order 1, 132 points (3.34 times); order 2,
# 312 points (non-finite entries below floatmax(Float32) at ((3.9905246e-11, 1.5962098e-10),
# (1.7910483e-31, 1.1372448e-30, 7.221055e-30), (2.1239277e-16, 2.140785e-15))).
function scan_scan_c(build = scan_c)
    isdefined(Main, :grid_points) || Core.eval(Main, :(include($(joinpath(dirname(@__DIR__), "libxc", "grid.jl")))))
    f64, f32 = build(), build(Float32)
    to32(p) = map(x -> x isa Tuple ? Float32.(x) : Float32(x), p)
    above(p) = Main.is_above(p, Main.thresholds_of(f64)) && Main.is_above(to32(p), Main.thresholds_of(f32))
    gr = filter(above, Main.grid_points(:mgga, :restricted))
    gp = filter(above, Main.grid_points(:mgga, :polarized))
    rng = Random.Xoshiro(3)
    pts = vcat(gr[rand(rng, eachindex(gr), 1500)], gp[rand(rng, eachindex(gp), 1500)])
    for K in 0:2
        failing, worst, at = 0, 0.0, nothing
        for p in pts
            x = to32(p)
            r = E.with_exact_cache() do
                got = PureXC._derivatives_at(f32, Val(K), x...)
                err = E.entry_errors(f32, Val(K), x...; got)
                b = E.float32_bound(f32, Val(K), x...; in_float32 = true)
                maximum(iszero(e) ? 0.0 : e / (bb * eps(Float32)) for nm in keys(err) for (e, bb) in zip(E.flat(err[nm]), E.flat(b[nm])))
            end
            failing += r > 1
            r > worst && ((worst, at) = (r, x))
        end
        @printf("%s K=%d: %d of %d points with an entry beyond its bound; worst error/bound %.3g at %s\n", nameof(build), K, failing, length(pts), worst, at)
        flush(stdout)
    end
    return
end

if ARGS[1] == "run"
    w, nw = parse(Int, ARGS[2]), parse(Int, ARGS[3])
    which = length(ARGS) >= 4 ? ARGS[4] : "all"
    names = length(ARGS) >= 5 ? Tuple(getfield(PureXC, Symbol(s)) for s in split(ARGS[5], ',')) : nothing
    which in ("all", "lda") && scan_points(w, nw, something(names, BUILDS))
    which in ("all", "gga") && scan_gga_points(w, nw, something(names, GGA_BUILDS))
elseif ARGS[1] in ("scan_c", "m06l_c", "m062x_c")
    # The grid is loaded here, at top level, so that `scan_scan_c` runs in a world that has it.
    include(joinpath(dirname(@__DIR__), "libxc", "grid.jl"))
    scan_scan_c(Dict("scan_c" => scan_c, "m06l_c" => m06l_c, "m062x_c" => m062x_c)[ARGS[1]])
elseif ARGS[1] == "mgga"
    scan_mgga(get(ARGS, 2, "tpss_x"))
elseif ARGS[1] == "summary"
    scan_summary(ARGS[2:end])
elseif ARGS[1] == "failures"
    gga_failures(getfield(PureXC, Symbol(ARGS[2])), parse(Int, ARGS[3]), parse(Int, ARGS[4]), parse(Int, ARGS[5]))
elseif ARGS[1] == "count"
    println(length(all_points()), " LDA points, ", length(all_gga_points()), " GGA points")
else
    error("usage: point_float32_order.jl run W NW [lda|gga [NAME,…]] | mgga [tpss_x|scan_x|m06l_x|m062x_x] | scan_c | m06l_c | m062x_c | summary files... | failures NAME K W NW | count")
end
