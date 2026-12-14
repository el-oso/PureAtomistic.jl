# The measurement of `_float32_max_order(::Type{<:XC})` in `src/composite.jl`: for each order K
# from 0 to the largest `_float32_max_order` of the terms of the XC (at most 4), whether every
# output entry of the XC built for Float32 and evaluated in pure Float32 (each term in Float32 and
# their weighted sum formed in Float32, the path `xc_derivatives` takes at an order at most
# `_float32_max_order`) stays within its per-entry bound against its own exact value, over the
# accepted domain. Not run by the test suite.
#
#     julia --project=PureXC/test PureXC/test/scans/xc_float32_order.jl run NAME W NW > out_W.txt
#     julia --project=PureXC/test PureXC/test/scans/xc_float32_order.jl summary out_*.txt
#     julia --project=PureXC/test PureXC/test/scans/xc_float32_order.jl entries NAME W NW K > out_W.txt
#
# `entries` prints, at order K, each restricted entry within the normal range of Float32 whose
# bound reaches 1/eps(Float32) through a term while its `raw_condition_in` is below 1/eps(Float32):
# the point, output and index, its error and bound in eps(Float32), each term's bound and the raw
# condition.
#
# NAME is the constructor of the XC (`pbe`, `b3lyp`, `b2plyp`, `dsd_pbep86`, `mpw2plyp`, `tpss`, `scan`, `m06l`), or of a
# functional, scanned as the XC of that one term with weight 1 (`tpss_x`, `tpss_c`, `scan_x`, `scan_c`, `m06l_x`, `m06l_c`); a meta-GGA
# XC takes the τ of `taus` at each point. `run NAME W NW` evaluates the points whose index is W
# modulo NW (W = 0 … NW − 1), so NW processes cover every point once; `summary` merges their
# outputs and prints, per spin case and order, whether it passes, its worst entry (its error over
# its bound), its largest bound in eps(Float32), the number of entries whose bound is at least
# 1/eps(Float32) and, of those, how many have a term whose own bound is at least 1/eps(Float32)
# (the others reach it through the cancellation of the weighted sum), the number of entries whose
# condition in the inputs as given (`raw_condition_in` of PerEntry, of the XC's entry) is at least
# 1/eps(Float32), which the verdict does not use (such an entry is not determined by its Float32
# inputs, whatever the evaluation), the number of points skipped for a σ-floor straddle (below),
# and the measured `_float32_max_order`: the largest K such that every order from 0 to K passes.
#
# Points, in Float32, each kept at order K only where the input check of the XC at order K accepts
# it:
# - densities n: the largest density threshold of the terms n_thr, 2^p for p = −39 … 45 (2^45 is
#   `_gga_density_max(Float32, Val(K))` for K = 0 to 4), 21 log-spaced values over [1e-12, 1e-11],
#   and the largest accepted density;
# - restricted σ: 0, 10^m for m = −40 … −28, and 2^m for m = −149, −147, …, 127;
# - polarized: the splits of each n of `splits` below; with g each restricted σ value except the
#   odd powers of 2 (2^m for m = −149, −145, …, 127), σ_cc = g·(ρ_c/n)^(8/3) in each channel c
#   (0 in an empty channel) and σαβ = +c, 0, −c and −prevfloat(c), c = √σαα·√σββ rounded to
#   Float32 (σαβ = 0 alone where c = 0);
# - the points ((0, 1.1215681e-12), (0, −0, 0)) and (1e-12, 0).
# A polarized point is skipped where the thresholds rule of a term applies to one evaluation and
# not to the other: where its total density, summed exactly and in Float32, lies on different sides
# of the term's n_thr, or, for a term with a ζ factor (the ζ-LDAs, `lda_c_pz`, `pbe_c` and
# `p86_c`), where the smaller of u± = 2n_σ/n_r of the raised channels, formed in Float32 and
# exactly, lies on different sides of its ε_ζ; or, for `pbe_c`, where the total
# σ_tot = σ_αα + 2σ_αβ + σ_ββ of the components raised to σ_floor, formed in Float32 as the
# evaluation forms it (`float_sigma_total` of PerEntry) and exactly, lies on different sides of
# σ_floor, where the evaluation raises it (counted apart).
#
# The criterion is that of `entries_ok` of PerEntry in Float32: each entry's error against
# `exact_spec` of the XC (here at 256 bits), relative where the exact value is within the range of
# Float32 (`entry_error`, which also fails a non-finite entry whose exact value fits in Float32 and
# an infinity of the wrong sign), within `float32_bound` of the XC in its pure Float32 form
# (`in_float32 = true`, every term in its pure Float32 form) at every order; and every such
# entry's bound below 1 relative, fewer than 1/eps(Float32) eps(Float32).
# A NaN bound, of the XC or of one of its terms, stops the scan (`nan_check`).

using PureXC, Printf

for (file, name) in (("blyp_tests.jl", :BLYPReference), ("per_entry_tests.jl", :PerEntry))
    ex = Meta.parseall(read(joinpath(dirname(@__DIR__), file), String))
    modex = only(filter(e -> Meta.isexpr(e, :macrocall) && e.args[1] == Symbol("@testmodule") && e.args[3] == name, ex.args))
    Core.eval(Main, Expr(:module, true, modex.args[3], modex.args[4]))
end
using .PerEntry: PerEntry
const E = PerEntry

# The XC of NAME: an XC constructor's, or the XC of one functional with weight 1.
function xc_of(name)
    f = getfield(PureXC, Symbol(name))(Float32)
    return f isa PureXC.XC ? f : PureXC.XC(((1, f),))
end

# The outputs of `xc` (Float32) at order K with every term and the sum in Float32.
pure32(xc, ::Val{K}, x...) where {K} = PureXC._outputs_in(Float32, PureXC._term_sum(PureXC._evaluate_unrounded, xc.terms, Val(K), x...))

orders(xc) = 0:min(4, maximum(t -> PureXC._float32_max_order(typeof(t[2])), xc.terms))

function density_rows(xc)
    rows = Float32[maximum(t -> t[2].thresholds.density, xc.terms)]
    append!(rows, [ldexp(1.0f0, p) for p in -39:45])
    append!(rows, Float32.(exp10.(range(-12, -11; length = 21))))
    nmax(K) = PureXC.family(xc) === :mgga ? minimum(t -> PureXC._mgga_density_max(t[2], Float32, Val(K)), xc.terms) : PureXC._gga_density_max(Float32, Val(K))
    push!(rows, maximum(nmax(K) for K in orders(xc)))
    return sort!(unique!(rows))
end
const SIGMAS = Float32[0; Float32.(exp10.(-40:-28)); [ldexp(1.0f0, m) for m in -149:2:127]]
const SIGMAS_POLARIZED = Float32[0; Float32.(exp10.(-40:-28)); [ldexp(1.0f0, m) for m in -149:4:127]]

# The polarized splits of the density n, as in `pbe_c_t2_max.jl`: one channel empty, equal and 3:1
# channels, a second channel of 2e-15, 1e-6 or 1 beside n in either order, the ratios near ε_ζ in
# either order and five log-spaced ratios.
function splits(n)
    part(r) = (Float32(n / (1 + r)), Float32(r * n / (1 + r)))
    out = Tuple{Float32, Float32}[(n, 0.0f0), (0.0f0, n), (n / 2, n / 2), (n / 4 * 3, n / 4)]
    for x in (2.0f-15, 1.0f-6, 1.0f0)
        push!(out, (n, x), (x, n))
    end
    for r in (5.0e-8, 1.0e-7, 2.0e-7)
        a, b = part(r)
        push!(out, (a, b), (b, a))
    end
    append!(out, part(r) for r in exp10.(range(-9, -1; length = 5)))
    return out
end

function all_points(xc)
    pts = Any[(1.0f-12, 0.0f0), ((0.0f0, 1.1215681f-12), (0.0f0, -0.0f0, 0.0f0))]
    rows = density_rows(xc)
    for n in rows, σ in SIGMAS
        push!(pts, (n, σ))
    end
    for n in rows, ρ in splits(n), g in SIGMAS_POLARIZED
        a = iszero(ρ[1]) ? 0.0f0 : Float32(big(g) * (big(ρ[1]) / big(n))^(8 // 3))
        b = iszero(ρ[2]) ? 0.0f0 : Float32(big(g) * (big(ρ[2]) / big(n))^(8 // 3))
        c = Float32(sqrt(big(a)) * sqrt(big(b)))
        for ab in (c > 0 ? (c, 0.0f0, -c, -prevfloat(c)) : (0.0f0,))
            push!(pts, (ρ, (a, ab, b)))
        end
    end
    PureXC.family(xc) === :mgga || return pts
    return [(p..., τ) for p in pts for τ in taus(p)]
end

# The τ of a meta-GGA point (ρ, σ): τ = 0, τ^W/2 (the cap), and τ^W + α·τ^unif for α = 0.1 and 10,
# with τ^W = σ/(8n) and τ^unif = (3/10)(3π²)^(2/3)·n^(5/3) (restricted), per channel with
# (6π²)^(2/3) (polarized, the same α in both channels, 0 in an empty channel), rounded to Float32.
function taus(p)
    tw(n, σ) = iszero(n) ? big(0) : big(σ) / (8 * big(n))
    tu(n, c) = c * 3 / 10 * big(n)^(5 // 3)
    at(n, σ, c, k) = Float32(k === :cap ? tw(n, σ) / 2 : tw(n, σ) + k * tu(n, c))
    ks = (0, :cap, big"0.1", big(10))
    p[1] isa Real && return [k === 0 ? 0.0f0 : at(p[1], p[2], cbrt(3 * big(π)^2)^2, k) for k in ks]
    c = cbrt(6 * big(π)^2)^2
    return [k === 0 ? (0.0f0, 0.0f0) : (at(p[1][1], p[2][1], c, k), at(p[1][2], p[2][3], c, k)) for k in ks]
end

const ZETA_TERMS = Union{
    PureXC.PW92Correlation, PureXC.VWNCorrelation, PureXC.VWNRPACorrelation, PureXC.PZ81Correlation,
    PureXC.PBECorrelation, PureXC.P86Correlation, PureXC.TPSSCorrelation, PureXC.SCANCorrelation, PureXC.M06Correlation,
}

# Whether the rule on the total density (rule 1), or a rule on u± of a term with a ζ factor,
# decides differently in Float32 and exactly.
function straddles(xc, p)
    p[1] isa Tuple || return false
    x = p[1]
    for (_, f) in xc.terms
        t = f.thresholds
        (big(x[1]) + big(x[2]) < big(t.density)) != (x[1] + x[2] < t.density) && return true
        f isa ZETA_TERMS || continue
        a, b = max(x[1], t.density), max(x[2], t.density)
        u, ue = 2 * min(a, b) / (a + b), 2 * min(big(a), big(b)) / (big(a) + big(b))
        (u < t.zeta) != (ue < t.zeta) && return true
    end
    return false
end

# Whether σ_tot of a polarized `pbe_c` term, formed in Float32 and exactly, lies on different
# sides of its σ_floor.
function sigma_straddles(xc, p)
    p[1] isa Tuple || return false
    σ = p[2]
    for (_, f) in xc.terms
        f isa Union{PureXC.PBECorrelation, PureXC.TPSSCorrelation, PureXC.SCANCorrelation} || continue
        fl = f.thresholds.sigma_floor
        a, b = max(σ[1], fl), max(σ[3], fl)
        (E.float_sigma_total(a, σ[2], b) < fl) != (big(a) + 2 * big(σ[2]) + big(b) < big(fl)) && return true
    end
    return false
end

mutable struct Tally
    n::Int
    skipped::Int
    worst::Float64
    worst_at::Any
    big_bound::Float64
    big_bound_at::Any
    no_bits::Int
    no_bits_term::Int
    sum_bound::Float64
    sum_bound_at::Any
    raw_no_bits::Int
    sigma_skipped::Int
end
Tally() = Tally(0, 0, 0.0, nothing, 0.0, nothing, 0, 0, 0.0, nothing, 0, 0)

# Throws where the bound of the XC or of a term is NaN at an entry: a bound the scan cannot judge.
function nan_check(xc, ::Val{K}, x, bound, terms) where {K}
    nan(N) = any(isnan, Iterators.flatten(map(E.flat, values(N))))
    (nan(bound) || any(nan, terms)) && error("xc_float32_order: a NaN bound at K = $K, $x")
    return nothing
end

# For the entries of `xc` at order K and point x: the largest error over bound and its entry, the
# largest bound in eps(Float32) and its entry, and the number of entries whose bound is at least
# 1/eps(Float32), over the entries whose exact value is within the normal range of Float32; of
# those, the number at which the bound of some term (`float32_bound` of the term, in Float32 where
# the XC evaluates it in Float32) is itself at least 1/eps(Float32), and the largest bound and its
# entry among the others, which reach 1/eps(Float32) only through the cancellation of the sum; and
# the number of entries whose `raw_condition_in` is at least 1/eps(Float32).
function worst_entry(xc, ::Val{K}, x) where {K}
    got = pure32(xc, Val(K), x...)
    if K <= PureXC._float32_max_order(typeof(xc))
        isequal(got, xc_derivatives(xc, Val(K), x...)) || error("pure32 differs from xc_derivatives at K = $K, $x")
    end
    want = E.exact_at(E.exact_spec, xc, Val(K), x, 256)
    err = E.entrywise((g, w) -> E.entry_error(g, w, Float32) / eps(Float32), got, want)
    bound = E.float32_bound(xc, Val(K), x...; in_float32 = true)
    # An LDA term of a GGA sum is evaluated at ρ alone; its bounds are placed in the GGA layout.
    terms = map(xc.terms) do t
        xt = E.term_inputs(t[2], x)
        N = E.float32_bound(t[2], Val(K), xt...; in_float32 = K <= PureXC._float32_max_order(typeof(t[2])))
        length(xt) == length(x) ? N : E.in_layout(N, want)
    end
    nan_check(xc, Val(K), x, bound, terms)
    raw = E.raw_condition_in(xc, Val(K), x...)
    raw_no_bits = 0
    worst, at = 0.0, nothing
    big, big_at, no_bits = 0.0, nothing, 0
    no_bits_term, sum_big, sum_at = 0, 0.0, nothing
    for name in keys(err), (i, e) in enumerate(E.flat(err[name]))
        w = abs(E.flat(want[name])[i])
        relative = floatmin(Float32) <= w <= floatmax(Float32)
        b = E.flat(bound[name])[i]
        if relative
            E.flat(raw[name])[i] >= 1 / eps(Float32) && (raw_no_bits += 1)
            if b >= 1 / eps(Float32)
                no_bits += 1
                if any(N -> E.flat(N[name])[i] >= 1 / eps(Float32), terms)
                    no_bits_term += 1
                elseif b > sum_big
                    sum_big, sum_at = b, (name, i)
                end
            end
            b > big && ((big, big_at) = (b, (name, i)))
        end
        iszero(e) && continue
        r = isfinite(e) && relative ? e / b : Inf
        r > worst && ((worst, at) = (r, (name, i)))
    end
    return worst, at, big, big_at, no_bits, no_bits_term, sum_big, sum_at, raw_no_bits
end

function scan_points(name, w, nw)
    xc = xc_of(name)
    pts = all_points(xc)
    res = Dict{Tuple{Symbol, Int}, Tally}()
    t0 = time()
    for i in eachindex(pts)
        mod(i, nw) == w || continue
        p = pts[i]
        spin = p[1] isa Tuple ? :polarized : :restricted
        for K in orders(xc)
            m = get!(Tally, res, (spin, K))
            PureXC._inputs_ok(xc, Val(K), p...) || continue
            straddles(xc, p) && (m.skipped += 1; continue)
            sigma_straddles(xc, p) && (m.skipped += 1; m.sigma_skipped += 1; continue)
            m.n += 1
            # The exact oracle (256-bit BigFloat) of tpss_c throws a DomainError at some points with
            # antiparallel gradients at the bound; each is printed, not judged.
            we = try
                worst_entry(xc, Val(K), p)
            catch err
                err isa DomainError || rethrow()
                println("ORACLE_ERROR\t", name, "\t", spin, "\t", K, "\t", repr(p))
                nothing
            end
            isnothing(we) && continue
            r, at, b, b_at, nb, nbt, sb, sb_at, rnb = we
            r > m.worst && ((m.worst, m.worst_at) = (r, (p, at...)))
            b > m.big_bound && ((m.big_bound, m.big_bound_at) = (b, (p, b_at...)))
            m.no_bits += nb
            m.no_bits_term += nbt
            m.raw_no_bits += rnb
            sb > m.sum_bound && ((m.sum_bound, m.sum_bound_at) = (sb, (p, sb_at...)))
        end
    end
    for (k, m) in sort(collect(res); by = first)
        println(
            "RESULT\t", name, "\t", k[1], "\t", k[2], "\t", m.n, "\t", m.skipped, "\t", m.worst, "\t", repr(m.worst_at), "\t", m.big_bound, "\t", repr(m.big_bound_at),
            "\t", m.no_bits, "\t", m.no_bits_term, "\t", m.sum_bound, "\t", repr(m.sum_bound_at), "\t", m.raw_no_bits, "\t", m.sigma_skipped
        )
    end
    @printf("DONE %s worker %d of %d, %d points, %.0f s\n", name, w, nw, count(i -> mod(i, nw) == w, eachindex(pts)), time() - t0)
    return
end

# The restricted entries of `entries` (above) at order K over the points W modulo NW.
function scan_entries(name, w, nw, K)
    xc = xc_of(name)
    pts = all_points(xc)
    for i in eachindex(pts)
        mod(i, nw) == w || continue
        x = pts[i]
        x[1] isa Real && PureXC._inputs_ok(xc, Val(K), x...) || continue
        got = pure32(xc, Val(K), x...)
        want = E.exact_at(E.exact_spec, xc, Val(K), x, 256)
        err = E.entrywise((g, v) -> E.entry_error(g, v, Float32) / eps(Float32), got, want)
        bound = E.float32_bound(xc, Val(K), x...; in_float32 = true)
        terms = map(t -> E.float32_bound(t[2], Val(K), x...; in_float32 = K <= PureXC._float32_max_order(typeof(t[2]))), xc.terms)
        nan_check(xc, Val(K), x, bound, terms)
        raw = E.raw_condition_in(xc, Val(K), x...)
        for out in keys(err), (j, e) in enumerate(E.flat(err[out]))
            floatmin(Float32) <= abs(E.flat(want[out])[j]) <= floatmax(Float32) || continue
            r = E.flat(raw[out])[j]
            tb = map(N -> E.flat(N[out])[j], terms)
            (r < 1 / eps(Float32) && any(>=(1 / eps(Float32)), tb)) || continue
            println("ENTRY\t", repr(x), "\t", out, "\t", j, "\t", e, "\t", E.flat(bound[out])[j], "\t", repr(tb), "\t", r)
        end
    end
    return
end

function scan_summary(files)
    res = Dict{Tuple{String, String, Int}, Any}()
    for file in files, line in eachline(file)
        startswith(line, "RESULT\t") || continue
        c = split(line, '\t')
        key = (c[2], c[3], parse(Int, c[4]))
        n, skipped, worst = parse(Int, c[5]), parse(Int, c[6]), parse(Float64, c[7])
        b, nb, nbt, sb = parse(Float64, c[9]), parse(Int, c[11]), parse(Int, c[12]), parse(Float64, c[13])
        rnb, ss = parse(Int, c[15]), parse(Int, c[16])
        old = get(res, key, (0, 0, -Inf, "", -Inf, "", 0, 0, -Inf, "", 0, 0))
        res[key] = (
            old[1] + n, old[2] + skipped, worst > old[3] ? worst : old[3], worst > old[3] ? c[8] : old[4],
            b > old[5] ? b : old[5], b > old[5] ? c[10] : old[6], old[7] + nb,
            old[8] + nbt, sb > old[9] ? sb : old[9], sb > old[9] ? c[14] : old[10], old[11] + rnb, old[12] + ss,
        )
    end
    # An order passes when every error is within its bound and no bound reaches 1/eps(Float32).
    passes(v) = v[3] <= 1 && iszero(v[7])
    println(
        "xc\tspin\tK\tpoints\tskipped\tmax error/bound\tmax bound (eps)\tbounds >= 1/eps\tof which a term's\traw κ_in >= 1/eps (not gated)\tσ-floor straddles\tverdict",
        "\tworst at (point, output, index)\tlargest bound at\tlargest bound >= 1/eps of the sum alone, at"
    )
    for (k, v) in sort(collect(res); by = first)
        println(
            join(k, "\t"), "\t", v[1], "\t", v[2], "\t", @sprintf("%.4g", v[3]), "\t", @sprintf("%.4g", v[5]), "\t", v[7], "\t", v[8], "\t", v[11], "\t", v[12], "\t", passes(v) ? "pass" : "FAIL",
            "\t", v[4], "\t", v[6], "\t", @sprintf("%.4g", v[9]), " ", v[10]
        )
    end
    println()
    for name in sort(unique(first.(collect(keys(res)))))
        xc = xc_of(name)
        k32 = -1
        for K in orders(xc)
            all(spin -> haskey(res, (name, spin, K)) && passes(res[(name, spin, K)]), ("restricted", "polarized")) || break
            k32 = K
        end
        println("measured _float32_max_order(XC) for ", name, "(Float32): ", k32, " (in src: ", PureXC._float32_max_order(typeof(xc)), ")")
    end
    return
end

if ARGS[1] == "run"
    scan_points(ARGS[2], parse(Int, ARGS[3]), parse(Int, ARGS[4]))
elseif ARGS[1] == "entries"
    scan_entries(ARGS[2], parse(Int, ARGS[3]), parse(Int, ARGS[4]), parse(Int, ARGS[5]))
elseif ARGS[1] == "summary"
    scan_summary(ARGS[2:end])
elseif ARGS[1] == "count"
    println(length(all_points(xc_of(ARGS[2]))), " points")
else
    error("usage: xc_float32_order.jl run NAME W NW | entries NAME W NW K | summary files... | count NAME")
end
