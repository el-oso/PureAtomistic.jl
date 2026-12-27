# The polarized outputs at equal channels (ρα = ρβ = ρ/2, σ = σ/4 in each of its three components, τα = τβ = τ/2) combine to the
# restricted outputs of the same point, at orders 0 to 2 (the chain rule of the total inputs), and the restricted outputs of each
# order are the fourth-order differences of the order below it (the energy per volume for the first derivatives), in Float64, for
# every functional written by hand. The points lie away from every threshold and cut-off, so that no difference crosses one.
@testitem "night: equal channels and the energy derivative of the hand-written functionals" begin
    using Random: Xoshiro
    npts = 24
    function points(family)
        rng = Xoshiro(20261227)
        ρ = 0.05 .+ rand(rng, npts)
        σ = 0.1 .* ρ .^ (8 / 3) .* (0.2 .+ rand(rng, npts))
        τ = σ ./ (8 .* ρ) .* (1.5 .+ rand(rng, npts)) .+ 0.3 .* ρ .^ (5 / 3)
        return family == :lda ? (ρ,) : family == :gga ? (ρ, σ) : (ρ, σ, τ)
    end
    # The polarized inputs at equal channels: each input is split over its components with the shares of `SHARE`.
    const SHARE = (ρ = (0.5, 0.5), σ = (0.25, 0.25, 0.25), τ = (0.5, 0.5))
    const GROUPS = (:ρ, :σ, :τ)
    const NAME = (ρ = "rho", σ = "sigma", τ = "tau")
    split_inputs(x) = ntuple(g -> reduce(vcat, (reshape(x[g] .* s, 1, :) for s in SHARE[GROUPS[g]])), length(x))
    packed(c, d, n) = (c - 1) * n - (c - 1) * (c - 2) ÷ 2 + (d - c + 1)
    # The output names of order 1 and 2 of the groups `gs` and the groups they belong to.
    function names(gs)
        out = Pair{String, Tuple}["e" => ()]
        for g in gs
            push!(out, "v" * NAME[g] => (g,))
        end
        for (i, g) in enumerate(gs), h in gs[i:end]
            push!(out, "v2" * (g == h ? NAME[g] * "2" : NAME[g] * NAME[h]) => (g, h))
        end
        return out
    end
    entry(a, i) = vec(a isa AbstractMatrix ? a[i, :] : a)
    scale(r) = max(maximum(abs, r), 1.0e-300)
    # A second derivative that vanishes identically (a functional linear in an input) is compared against the rounding noise of the
    # difference (an absolute bound of 1e-9 of the first derivative per unit of the input), not against zero.
    # The restricted entry of an output from the polarized one.
    function combined(pol, key, gs)
        isempty(gs) && return vec(pol)
        if length(gs) == 1
            sh = SHARE[gs[1]]
            return sum(sh[c] .* entry(pol, c) for c in eachindex(sh))
        end
        g, h = gs
        sg, sh = SHARE[g], SHARE[h]
        if g == h
            return sum(sg[c] * sg[d] .* entry(pol, packed(min(c, d), max(c, d), length(sg))) for c in eachindex(sg), d in eachindex(sg))
        end
        return sum(sg[c] * sh[d] .* entry(pol, (c - 1) * length(sh) + d) for c in eachindex(sg), d in eachindex(sh))
    end
    function derivatives(f, k, x)
        out = xc_outputs(f, Val(k), x...)
        xc_evaluate!(out, f, Val(k), x...)
        return out
    end
    bad = String[]
    note(what, err, tol) = err <= tol || push!(bad, string(what, ": ", err))
    # The first derivatives against the energy and the second derivatives against the first ones: fourth-order differences with a step
    # of 2e-4 of each input.
    function against_below(f, family, x, gs, out, what)
        step = 2.0e-4
        for (gi, g) in enumerate(gs)
            moved(c) = ntuple(a -> a == gi ? x[a] .* (1 + c * step) : x[a], length(x))
            h = x[gi] .* step
            below(c) = derivatives(f, 2, moved(c))
            lo, up, dn, far = below(2), below(1), below(-1), below(-2)
            slope(key) = (-entry(lo[Symbol(key)], 1) .+ 8 .* entry(up[Symbol(key)], 1) .- 8 .* entry(dn[Symbol(key)], 1) .+ entry(far[Symbol(key)], 1)) ./ (12 .* h)
            note("$what v$(NAME[g]) from e", maximum(abs, slope("e") .- entry(out[Symbol("v" * NAME[g])], 1)) / scale(entry(out[Symbol("v" * NAME[g])], 1)), 1.0e-6)
            for h2 in gs
                gi2 = findfirst(==(h2), gs)
                gi2 < gi && continue
                key = "v2" * (g == h2 ? NAME[g] * "2" : NAME[g] * NAME[h2])
                slope1(key1) = (-entry(lo[Symbol(key1)], 1) .+ 8 .* entry(up[Symbol(key1)], 1) .- 8 .* entry(dn[Symbol(key1)], 1) .+ entry(far[Symbol(key1)], 1)) ./ (12 .* h)
                want = entry(out[Symbol(key)], 1)
                note("$what $key from v$(NAME[h2])", maximum(abs, slope1("v" * NAME[h2]) .- want) / max(scale(want), 1.0e-3 * scale(entry(up[Symbol("v" * NAME[h2])], 1)) / maximum(abs, x[gi])), 1.0e-6)
            end
        end
    end
    fs = Tuple{Any, Any}[]
    for f in (
            lda_x(Float64), lda_c_pw(Float64), lda_c_pw_mod(Float64), lda_c_vwn(Float64), lda_c_vwn_rpa(Float64), lda_c_pz(Float64), pbe_x(Float64), pbe_c(Float64), b88_x(Float64), lyp_c(Float64), p86_c(Float64), mpw91_x(Float64),
            pbe(Float64), b3lyp(Float64), tpss_x(Float64), tpss_c(Float64), scan_x(Float64), scan_c(Float64), m06l_x(Float64), m06l_c(Float64), m062x_x(Float64), m062x_c(Float64),
        )
        push!(fs, (f, PureXC.family(f)))
    end
    for (f, family) in fs
        what = string(nameof(typeof(f)))
        x = points(family)
        gs = family == :lda ? (:ρ,) : family == :gga ? (:ρ, :σ) : (:ρ, :σ, :τ)
        for k in 0:2
            res = derivatives(f, k, x)
            pol = derivatives(f, k, split_inputs(x))
            for (key, ks) in names(gs)
                order = length(ks)
                order > k && continue
                haskey(res, Symbol(key)) || continue
                want = entry(res[Symbol(key)], 1)
                got = combined(pol[Symbol(key)], key, ks)
                note("$what order $k $key equal channels", maximum(abs, got .- want) / scale(want), 1.0e-10)
            end
        end
        against_below(f, family, x, gs, derivatives(f, 2, x), what)
    end
    @test isempty(bad)
    isempty(bad) || println(join(bad, "\n"))
end
