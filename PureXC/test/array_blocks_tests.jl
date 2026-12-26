@testitem "array layer equals the point calls over several blocks" setup = [ArrayFixtures] begin
    using .ArrayFixtures
    for T in (Float64, Float32), polarized in (false, true), f in ArrayFixtures.functionals(T), K in 0:2
        ρ, σ = ArrayFixtures.inputs(T, 209; polarized)
        args = ArrayFixtures.call(f, Val(K), ρ, σ)
        out = xc_evaluate!(xc_outputs(args...), args...)
        @test ArrayFixtures.agrees(out, f, Val(K), ρ, σ, axes(ρ, ndims(ρ)))
        vargs = (args[1], args[2], map(a -> view(a, axes(a)...), args[3:end])...)
        outv = xc_evaluate!(xc_outputs(vargs...), vargs...)
        @test all(n -> outv[n] == out[n], keys(out))
    end
end

# An XC term is its own weighted sum in the evaluation type of the outer XC, rounded once with the

# outer sum, so the nested XC equals its flattened form exactly. With x and c the outputs of pbe_x

# and pbe_c, at weight 1 the two sums differ only in the order of commuting additions, (x + c) + x

# against x + (c + x), and at weight 2 the scaling by 2 is exact. Float32 at order 3 is above

# `_float32_max_order`: both forms are evaluated in Float64 and rounded once.

@testitem "an XC term evaluates as its weighted sum" begin
    using StrictModeTest: @test_noalloc
    for T in (Float64, Float32)
        cases = (
            (XC(((1, pbe(T)), (1, pbe_x(T)))), XC(((1, pbe_x(T)), (1, pbe_c(T)), (1, pbe_x(T))))),
            (XC(((1, pbe_x(T)), (2, pbe(T)))), XC(((1, pbe_x(T)), (2, pbe_x(T)), (2, pbe_c(T))))),
        )
        points = ((T(0.3), T(0.02)), ((T(0.3), T(0.1)), (T(0.02), T(0.005), T(0.01))))
        for (nested, flat) in cases, x in points
            for K in (T === Float32 ? (0, 1, 2, 3) : (0, 1, 2))
                r = xc_derivatives(nested, Val(K), x...)
                @test r.e isa T
                @test r == xc_derivatives(flat, Val(K), x...)
            end
            @test energy_density(nested, x...) == energy_density(flat, x...)
        end
    end
    nested = XC(((1, pbe()), (1, pbe_x())))
    # @test_noalloc throws a StrictViolation unless AllocCheck proves the call allocation-free.
    @test (@test_noalloc xc_derivatives(nested, Val(2), (0.3, 0.1), (0.02, 0.005, 0.01))) isa NamedTuple
    @test_throws "xc: ρ = -1.0 is negative" xc_derivatives(nested, Val(1), -1.0, 0.1)
end

# The loop of `xc_evaluate!` at the default seeds. Exact: wherever the derivatives at the default

# seeds (`_xc_derivatives_default`) differ from those of `_xc_derivatives_unchecked` (`isequal`

# entry by entry, a zero of either sign taken as +0.0), the loop's test of a tested functional is

# true (`_any_inputs_raised`, or the flag of the default path for pbe_c), so that the array call

# evaluates that point again with `_xc_derivatives_unchecked`; and for pbe_c the flag is true

# wherever `_seed_scales` raises the σ seed above `_default_seed_scales`. Checked over points

# from n_thr to each functional's n_max (to 1e114) and gradients from 0 to the top of the domain

# (s² or t² of 2^q, q from −4 to the limit), restricted and at the splits (n, 0), (n/2, n/2),

# (3n/4, n/4), (n(1 − 1e-6), n·1e-6) and (n, 2n_thr), and at (n, 0) and (n_thr/2, n) with a

# gradient in both channels, for every functional and order that can raise a seed (and b88_x in

# Float64 at order 1, whose default path is `_b88_small` at every point), each with points that

# differ (lyp_c in Float32 at order 1 only). From `_LYP_FINITE_ORDER` on, lyp_c's default path is

# `_derivatives_at` itself, and no point of it is tested. Arrays with a raised point among default

# ones, restricted and polarized, as `Array`s and as views (the loop with checked loads), equal the

# point calls (==).

@testitem "the loop at the default seeds tests every point that differs" begin
    for T in (Float32, Float64), K in PureXC._LYP_FINITE_ORDER:4
        @test isempty(PureXC._raise_tested(lyp_c(T), Val(K), T))
    end
    flat(r) = Tuple(Iterators.flatten(v isa Tuple ? v : (v,) for v in values(r)))
    # Whether `_seed_scales` raises a seed of a pbe_c among the tested functionals `fs`, at the
    # inputs in its number type.
    in_type(S, x) = map(v -> v isa Tuple ? S.(v) : S(v), x)
    seed_raised(fe::PureXC.PBECorrelation{S}, K, x) where {S} =
        PureXC._seed_scales(fe, Val(K), in_type(S, x)...) != PureXC._default_seed_scales(fe, Val(K), in_type(S, x)...)
    seed_raised(fe, K, x) = false
    # Each entry with a zero of either sign as +0.0 (x + 0 changes only −0.0): the sign of an output
    # that is an exact zero depends on how LLVM optimizes the code around it (lyp_c in Float32 at
    # order 2 at (7.5f-15, 7.5f-15), σ at the floor: v2rhosigma −0.0 at -O1, +0.0 in five of six
    # entries at -O2 when `_evaluate_unrounded` is called on its own and −0.0 when inlined).
    unsigned_zeros(r) = map(x -> x + zero(x), flat(r))
    gradient(f::PureXC.PBECorrelation, n, q) = 2.0^q * PureXC._pbe_t_scale(n, 1.0)
    gradient(f, n, q) = 2.0^q * PureXC._pbe_x_c3(Float64) * n^(8 / 3)
    limit(f::PureXC.PBECorrelation, T, K) = exponent(PureXC._pbe_c_t2_max(T, Val(K)))
    limit(f::PureXC.PBEExchange, T, K) = exponent(PureXC._pbe_x_s2_max(T, Val(K)))
    limit(f::PureXC.LYPCorrelation, T, K) = exponent(PureXC._lyp_c_s2_max(T, Val(K)))
    limit(f::PureXC.B88Exchange, T, K) = exponent(PureXC._b88_x_s2_max(T, Val(K)))
    limit(f::PureXC.XC, T, K) = minimum(t -> limit(t[2], T, K), f.terms)
    base(f::PureXC.XC) = f.terms[2][2]
    base(f) = f
    # Each case: the functional, its type, the orders, and the orders at which points differ.
    # lyp_c in Float32 at orders 2 and 3: no point of this population takes the split of polarized
    # derivatives, so the default path (`_derivatives_raised`) equals `_xc_derivatives_unchecked`
    # there and no point differs.
    cases = (
        (pbe_x(Float32), Float32, 1:3, 1:3), (pbe_x(), Float64, 1:3, 1:3), (pbe_c(Float32), Float32, 1:1, 1:1),
        (lyp_c(Float32), Float32, 1:3, 1:1), (lyp_c(), Float64, 1:3, 1:3),
        (b88_x(), Float64, 1:1, 1:1),
    )
    for (f, T, Ks, Kd) in cases, K in Ks
        fs = PureXC._raise_tested(f, Val(K), T)
        @test !isempty(fs)
        thr = base(f).thresholds.density
        nmax = PureXC._gga_density_max(base(f), T, Val(K))
        missed, missed_seed, seeded, differ, flagged, total = 0, 0, 0, 0, 0, 0
        example = nothing
        pexample = nothing
        for n in [collect(Float64(thr) .* (1.5, 2, 4)); 10.0 .^ (-12:0.5:20); 10.0 .^ (24:6:114)], q in [-4:2:limit(f, T, K); limit(f, T, K)]
            (n > thr && n <= nmax) || continue
            g = gradient(base(f), n, q)
            for x in (
                    (n, g), ((n, 0.0), (g, 0.0, 0.0)), ((n / 2, n / 2), (g / 4, g / 4, g / 4)),
                    ((0.75n, 0.25n), (g / 2, 0.0, g / 8)), ((n * (1 - 1.0e-6), n * 1.0e-6), (g, 0.0, 0.0)), ((n, 2thr), (g, 0.0, 0.0)),
                    ((n, 0.0), (g, 0.0, g)), ((thr / 2, n), (g, 0.0, g)),
                )
                xt = map(v -> v isa Tuple ? T.(v) : T(v), x)
                all(v -> all(isfinite, v), xt) && PureXC._inputs_ok(f, Val(K), xt...) || continue
                total += 1
                r, flag = PureXC._xc_derivatives_default(f, Val(K), xt...)
                raised = PureXC._any_inputs_raised(fs, Val(K), xt...) | flag
                d = !isequal(unsigned_zeros(PureXC._xc_derivatives_unchecked(f, Val(K), xt...)), unsigned_zeros(r))
                flagged += raised
                differ += d
                missed += d & !raised
                s = any(fe -> seed_raised(fe, K, xt), fs)
                seeded += s
                missed_seed += s & !flag
                d && xt[1] isa Real && (example = xt)
                d && xt[1] isa Tuple && (pexample = xt)
            end
        end
        @test missed == 0
        @test missed_seed == 0
        @test (seeded > 0) == any(fe -> fe isa PureXC.PBECorrelation, fs)
        @test total > flagged
        K in Kd || continue
        @test differ > 0
        # An array with a raised point (restricted) among default ones.
        if !isnothing(example)
            ρ = T[0.3, example[1], 1.2]
            σ = T[0.2, example[2], 0.5]
            out = xc_outputs(f, Val(K), ρ, σ)
            xc_evaluate!(out, f, Val(K), ρ, σ)
            @test all(j -> all(k -> vec(out[k][:, j]) == collect(flat((; v = xc_derivatives(f, Val(K), ρ[j], σ[j])[k]))), keys(out)), 1:3)
            ρv, σv = view([ρ; ρ], 4:6), view([σ; σ], 4:6)
            outv = xc_outputs(f, Val(K), ρv, σv)
            xc_evaluate!(outv, f, Val(K), ρv, σv)
            @test all(k -> outv[k] == out[k], keys(out))
        end
        @test !isnothing(pexample)
        ρ = T[0.3 pexample[1][1] 1.2; 0.2 pexample[1][2] 0.7]
        σ = T[0.2 pexample[2][1] 0.5; 0.01 pexample[2][2] 0.1; 0.1 pexample[2][3] 0.3]
        out = xc_outputs(f, Val(K), ρ, σ)
        xc_evaluate!(out, f, Val(K), ρ, σ)
        @test all(j -> all(k -> vec(out[k][:, j]) == collect(flat((; v = xc_derivatives(f, Val(K), Tuple(ρ[:, j]), Tuple(σ[:, j]))[k]))), keys(out)), 1:3)
        ρv, σv = view([ρ ρ], :, 4:6), view([σ σ], :, 4:6)
        outv = xc_outputs(f, Val(K), ρv, σv)
        xc_evaluate!(outv, f, Val(K), ρv, σv)
        @test all(k -> outv[k] == out[k], keys(out))
    end
    # A channel at or below n_thr is not tested and keeps its default seeds: pbe_x in Float32 at
    # full polarization with a gradient in the empty channel.
    g = pbe_x(Float32)
    for K in 1:3, x in (((1.0f0, 0.0f0), (1.0f0, 0.0f0, 1.0f0)), ((0.0f0, 1.0f0), (1.0f0, 0.0f0, 1.0f0)))
        @test !PureXC._seeds_raised(g, Val(K), x...)
        @test PureXC._seed_scales(g, Val(K), x...) == PureXC._default_seed_scales(g, Val(K), x...)
    end
end

# The array layer of a sum with b88_x: where another term's seeds are tested (lyp_c, from order 1),

# every term is evaluated on its default path, and b88_x's takes the form of its point path except

# in Float64 at order 1, where its own points are tested. `xc_evaluate!` equals `xc_derivatives`

# bit for bit on the array population of `test/scans/per_entry_sweep.jl` (densities from below

# n_thr to the top of the type in powers of 2^32, polarized in powers of 2^64 at its splits;

# s² ∈ {0, 1, 10^3} restricted and {0, 1} polarized with σαβ = c, 0, −c, c/2), which reaches

# x_σ² above and below 8, at orders 0 to 4. A nonzero entry is compared with `isequal`; where both

# entries are zero they are compared with `==`, since the sign of an exact zero depends on the

# compile context: lyp_c's v3rhosigma2 gives −0.0 in the array path and +0.0 in the point path at

# some points, also in `XC(((1.0, lyp_c()),))` alone.

@testitem "array layer of b88_x sums equals the point calls" begin
    same(a, b) = iszero(a) && iszero(b) ? a == b : isequal(a, b)
    sigma_of(n, s2, ::Type{T}) where {T} = T(big(s2) * 4 * cbrt(3 * big(π)^2)^2 * big(n)^(big(8) / 3))
    function densities(t::T, step) where {T}
        out = T[t / 2, prevfloat(t), t, nextfloat(t), T(1.0005) * t, 2t, prevfloat(2t), nextfloat(2t), T(2.001) * t]
        append!(out, [ldexp(one(T), p) for p in (floor(Int, log2(Float64(t))) - 1):step:(T === Float64 ? 1023 : 127)])
        append!(out, T[0.3, 1, 3.7])
        return sort!(unique!(out))
    end
    function splits(t::T, n::T) where {T}
        part(r) = (T(n / (1 + r)), T(r * n / (1 + r)))
        out = Tuple{T, T}[(n, zero(T)), (zero(T), n), (n / 2, n / 2), (n / 4 * 3, n / 4)]
        for x in (t, prevfloat(t), nextfloat(t), T(1.0e-6) * n)
            push!(out, (n, x), (x, n))
        end
        append!(out, part(r) for r in exp10.(range(-12, -1; length = 4)))
        return out
    end
    function polarized_sigmas(ρ::Tuple{T, T}, s2) where {T}
        a = iszero(ρ[1]) ? zero(T) : sigma_of(2 * big(ρ[1]), s2, T) / 4
        b = iszero(ρ[2]) ? zero(T) : sigma_of(2 * big(ρ[2]), s2, T) / 4
        c = T(sqrt(big(a)) * sqrt(big(b)))
        return c > 0 ? ((a, c, b), (a, zero(T), b), (a, -c, b), (a, c / 2, b)) : ((a, zero(T), b),)
    end
    accepted(f, k, x) = try
        xc_derivatives(f, k, x...)
        true
    catch err
        err isa ArgumentError || rethrow()
        false
    end
    for T in (Float32, Float64), w in ((T(0.75), T(0.81)), (one(T), one(T)))
        f = XC(((w[1], b88_x(T)), (w[2], lyp_c(T))))
        t = b88_x(T).thresholds.density
        res = [(n, sigma_of(n, s, T)) for n in densities(t, 32) for s in (0.0, 1.0, 1.0e3)]
        pol = [(ρ, σ) for n in densities(t, 64) for ρ in splits(t, n) for s in (0.0, 1.0) for σ in polarized_sigmas(ρ, s)]
        for K in 0:4, set in (res, pol)
            k = Val(K)
            pts = filter(x -> accepted(f, k, x), set)
            @test length(pts) > length(set) ÷ 2
            n = length(pts)
            args = set === res ? ([p[1] for p in pts], [p[2] for p in pts]) :
                ([p[1][i] for i in 1:2, p in pts], [p[2][i] for i in 1:3, p in pts])
            out = xc_evaluate!(xc_outputs(f, k, args...), f, k, args...)
            ref = [xc_derivatives(f, k, p...) for p in pts]
            @test all(keys(out)) do nm
                all(Iterators.product(axes(out[nm])...)) do (r, j)
                    same(out[nm][r, j], ref[j][nm] isa Tuple ? ref[j][nm][r] : ref[j][nm])
                end
            end
        end
    end
end
