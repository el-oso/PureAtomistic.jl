# Test-only functionals. Their thresholds are far below every test value, so no floor moves a
# test point.
@testmodule TestFunctionals begin
    using PureXC

    const TINY = PureXC.Thresholds{Float64}(1.0e-200, 1.0e-100, eps(Float64))

    # e = ρ³; polarized, with ρ = ρα + ρβ.
    struct _TestLDA{T} <: PureXC.AbstractLDA{T}
        thresholds::PureXC.Thresholds{T}
    end
    _TestLDA() = _TestLDA{Float64}(TINY)
    PureXC._energy_density(::_TestLDA, ρ) = ρ^3
    PureXC._energy_density(::_TestLDA, ρ::Tuple) = (ρ[1] + ρ[2])^3
    PureXC._cutoff(::_TestLDA, ρ) = false

    # e = ρ²σ³ + ρσ; polarized, with ρ = ρα + ρβ and σ = σαα + 2σαβ + σββ.
    struct _TestGGA{T} <: PureXC.AbstractGGA{T}
        thresholds::PureXC.Thresholds{T}
    end
    _TestGGA() = _TestGGA{Float64}(TINY)
    _TestGGA(::Type{T}) where {T} = _TestGGA{T}(PureXC.default_thresholds(T, 1.0e-200, 1.0e-100, eps(Float64)))
    _gga(ρ, σ) = ρ^2 * σ^3 + ρ * σ
    PureXC._energy_density(::_TestGGA, ρ, σ) = _gga(ρ, σ)
    PureXC._energy_density(::_TestGGA, ρ::Tuple, σ::Tuple) = _gga(ρ[1] + ρ[2], σ[1] + 2 * σ[2] + σ[3])
    PureXC._cutoff(::_TestGGA, ρ, σ) = false
    # Polynomials with small integer coefficients, accurate in Float32 at every order the tests use.
    PureXC._float32_max_order(::Type{<:_TestLDA}) = 10
    PureXC._float32_max_order(::Type{<:_TestGGA}) = 10
    # e is a function of the total density, so, as for PW92, both densities are seeded at the total
    # of the raised channels: at the channel's own value, n_thr^k underflows and the higher
    # coefficients of an empty channel are lost.
    function PureXC._seed_scales(f::_TestGGA, k::Val, ρ::NTuple{2, R}, σ::NTuple{3, R}) where {R}
        s = invoke(PureXC._seed_scales, Tuple{PureXC.AbstractGGA, Val, NTuple{2, R}, NTuple{3, R}}, f, k, ρ, σ)
        t = convert(R, f.thresholds.density)
        n = max(max(ρ[1], t) + max(ρ[2], t), floatmin(R))
        return (n, n, s[3], s[4], s[5])
    end

    # Layout probes: e = Σ_α w(α) Π (x_i - c_i)^α_i over every multi-index α up to degree 3, so at
    # x = c = LAYOUT the partial ∂^α e is D(α) = α!·w(α). The variables are (ρα, ρβ) for the LDA
    # and (ρα, ρβ, σαα, σαβ, σββ) for the GGA.
    struct _LayoutLDA <: PureXC.AbstractLDA{Float64}
        thresholds::PureXC.Thresholds{Float64}
    end
    struct _LayoutGGA <: PureXC.AbstractGGA{Float64}
        thresholds::PureXC.Thresholds{Float64}
    end

    # Every exponent tuple of length n with total degree ≤ 3.
    exponents(n) = [Tuple(a) for a in Iterators.product(ntuple(_ -> 0:3, n)...) if sum(a) <= 3]
    w(α) = 1 + sum(α[i] * 10^(i - 1) for i in eachindex(α))
    D(α) = prod(factorial, α) * w(α)

    # The probe point: ρα = 1/16 and ρβ = 1/8, and every σ is 1 or 2, above its natural size
    # 4(3π²)^(2/3)·n^(8/3). Every seed scale is then a power of two. The point is not a
    # spin-symmetric tie, which the layout functionals (not symmetric) must avoid.
    const LAYOUT = (1 / 16, 1 / 8, 1.0, 1.0, 2.0)

    function _layout(x::Tuple)
        h = map((xi, ci) -> xi - ci, x, LAYOUT[1:length(x)])
        acc = sum(h) * 0
        for α in exponents(length(x))
            acc += w(α) * prod(h[i]^α[i] for i in eachindex(α))
        end
        return acc
    end
    PureXC._energy_density(::_LayoutLDA, ρ::Tuple) = _layout(ρ)
    PureXC._energy_density(::_LayoutGGA, ρ::Tuple, σ::Tuple) = _layout((ρ..., σ...))
    PureXC._cutoff(::_LayoutLDA, ρ) = false
    PureXC._cutoff(::_LayoutGGA, ρ, σ) = false

    # Multisets of size m over 1:n as nondecreasing index tuples, in lexicographic order.
    multisets(n, m) = m == 0 ? [()] : [(i, r...) for i in 1:n for r in multisets(n, m - 1) if isempty(r) || r[1] >= i]
    counts(seq, n) = ntuple(i -> count(==(i), seq), n)

    # The partials ∂ρ^a ∂S^b of e = ρ²S³ + ρS, by hand.
    function hand(a, b, ρ, S)
        a == 0 && b == 0 && return ρ^2 * S^3 + ρ * S
        a == 1 && b == 0 && return 2ρ * S^3 + S
        a == 0 && b == 1 && return 3ρ^2 * S^2 + ρ
        a == 2 && b == 0 && return 2S^3
        a == 1 && b == 1 && return 6ρ * S^2 + 1
        a == 0 && b == 2 && return 6ρ^2 * S
        a == 3 && b == 0 && return zero(ρ)
        a == 2 && b == 1 && return 6S^2
        a == 1 && b == 2 && return 12ρ * S
        a == 0 && b == 3 && return 6ρ^2
    end
    # The polarized _TestGGA fields up to order 3 from `hand`: ρ = ρα + ρβ and
    # S = σαα + 2σαβ + σββ, so ∂S/∂σ = (1, 2, 1) for (σαα, σαβ, σββ).
    function hand_polarized(ρ, σ)
        n, S = ρ[1] + ρ[2], σ[1] + 2 * σ[2] + σ[3]
        c = (1, 2, 1)
        fields = Pair{Symbol, Any}[:e => hand(0, 0, n, S)]
        for j in 1:3, a in j:-1:0
            b = j - a
            name = Symbol("v", j > 1 ? j : "", a > 0 ? "rho" : "", a > 1 ? a : "", b > 0 ? "sigma" : "", b > 1 ? b : "")
            push!(fields, name => Tuple(hand(a, b, n, S) * prod(c[i] for i in s; init = 1) for _ in multisets(2, a) for s in multisets(3, b)))
        end
        return (; fields...)
    end
end

@testitem "_raise moves the value to the floor and keeps the series" begin
    using PureTaylor
    r = PureXC._raise(variable(Val(1), Val(2), Val(1), 1.0e-20, 1.0e-15), 1.0e-15)
    # Exact by construction: only the stored value is replaced.
    @test value(r) == 1.0e-15
    @test PureTaylor.coefficient(r, (1,)) == 1.0e-15
    @test PureTaylor.coefficient(r, (2,)) == 0.0
    a = PureXC._raise(variable(Val(1), Val(2), Val(1), 2.0, 3.0), 1.0e-15)
    @test a === variable(Val(1), Val(2), Val(1), 2.0, 3.0)
    @test PureXC._raise(1.0e-20, 1.0e-15) == 1.0e-15
    @test PureXC._raise(0.5, 1.0e-15) == 0.5
    @test PureXC._raise(-0.0, 1.0e-15) == 1.0e-15
    @test PureXC._raise(1.0f-20, 1.0f-15) isa Float32
end

@testitem "Thresholds and their Float32 defaults" begin
    t = PureXC.Thresholds{Float64}(1.0e-15, 1.0000000000000027e-20, eps(Float64))
    @test t.density == 1.0e-15
    @test t.sigma == 1.0000000000000027e-20
    @test t.zeta == eps(Float64)
    # Exact: the floor is the square of the reported threshold, rounded once.
    @test t.sigma_floor == 1.0000000000000027e-20^2
    @test t.sigma_floor == 1.0000000000000052e-40
    d = PureXC.default_thresholds(Float64, 1.0e-15, 1.0000000000000027e-20, eps(Float64))
    @test d === t
    f = PureXC.default_thresholds(Float32, 1.0e-15, 1.0000000000000027e-20, eps(Float64))
    @test f isa PureXC.Thresholds{Float32}
    @test f.density == Float32(1.0e-15)
    @test f.sigma == Float32(1.0000000000000027e-20)
    @test f.zeta == eps(Float32)
    # Float32(1e-20)^2 is below floatmin(Float32), so the floor is raised to floatmin.
    @test f.sigma_floor == floatmin(Float32)
    g = PureXC.default_thresholds(Float32, 1.0e-12, 1.0000000000000021e-16, eps(Float64))
    # Float32(1e-16)^2 is normal in Float32, so it is kept.
    @test g.sigma_floor == Float32(1.0000000000000021e-16)^2
    @test PureXC.default_thresholds(Float32, 1.0e-50, 1.0e-3, eps(Float64)).density == floatmin(Float32)
    @test PureXC.default_thresholds(Float32, 1.0e-15, 1.0e-3, eps(Float64)).sigma_floor == 1.0f-3^2
end

@testitem "Thresholds reject ε_ζ below eps(T)" begin
    for T in (Float32, Float64)
        floor = eps(T)
        for z in (zero(T), -one(T), T(NaN), prevfloat(floor))
            @test_throws "xc: the spin-polarization threshold zeta = $z is NaN or below its floor eps = $floor" PureXC.Thresholds{T}(T(1.0e-15), T(1.0e-10), z)
            @test_throws "xc: the spin-polarization threshold zeta = $z is NaN or below its floor eps = $floor" PureXC.Thresholds{T}(T(1.0e-15), T(1.0e-10), z, T(1.0e-20))
            @test_throws "xc: the spin-polarization threshold zeta = $z is NaN or below its floor eps = $floor" PureXC.Thresholds(T(1.0e-15), T(1.0e-10), z, T(1.0e-20))
        end
        # The floor itself is accepted, and every default meets it.
        @test PureXC.Thresholds{T}(T(1.0e-15), T(1.0e-10), floor).zeta === floor
        @test PureXC.Thresholds(T(1.0e-15), T(1.0e-10), floor, T(1.0e-20)) === PureXC.Thresholds{T}(T(1.0e-15), T(1.0e-10), floor, T(1.0e-20))
        for f in (lda_c_pw, lda_c_pw_mod, lda_c_vwn, lda_c_vwn_rpa, pbe_c, b88_x, lyp_c, lda_x, pbe_x)
            @test f(T).thresholds.zeta >= floor
        end
    end
end

@testitem "caller errors throw with the xc prefix" setup = [TestFunctionals] begin
    using .TestFunctionals: _TestLDA, _TestGGA
    lda, gga = _TestLDA(), _TestGGA()
    bad = (NaN, Inf, -Inf)
    for x in bad
        @test_throws "xc: " xc_derivatives(lda, Val(1), x)
        @test_throws "xc: " xc_derivatives(gga, Val(1), x, 1.0)
        @test_throws "xc: " xc_derivatives(gga, Val(1), 1.0, x)
        @test_throws "xc: " energy_density(gga, 1.0, x)
        for i in 1:2
            ρ = ntuple(j -> j == i ? x : 1.0, 2)
            @test_throws "xc: " xc_derivatives(lda, Val(1), ρ)
            @test_throws "xc: " xc_derivatives(gga, Val(1), ρ, (1.0, 0.0, 1.0))
        end
        for i in 1:3
            σ = ntuple(j -> j == i ? x : 1.0, 3)
            @test_throws "xc: " xc_derivatives(gga, Val(1), (1.0, 1.0), σ)
        end
    end
    @test_throws ArgumentError xc_derivatives(lda, Val(0), -1.0e-300)
    @test_throws "xc: " xc_derivatives(lda, Val(0), -1.0e-300)
    @test_throws "xc: " xc_derivatives(lda, Val(0), (-1.0e-300, 1.0))
    @test_throws "xc: " xc_derivatives(lda, Val(0), (1.0, -1.0e-300))
    @test_throws "xc: " xc_derivatives(gga, Val(0), -1.0e-300, 1.0)
    @test_throws "xc: " xc_derivatives(gga, Val(0), 1.0, -1.0e-300)
    @test_throws "xc: " xc_derivatives(gga, Val(0), (-1.0e-300, 1.0), (1.0, 0.0, 1.0))
    @test_throws "xc: " xc_derivatives(gga, Val(0), (1.0, -1.0e-300), (1.0, 0.0, 1.0))
    @test_throws "xc: " xc_derivatives(gga, Val(0), (1.0, 1.0), (-1.0e-300, 0.0, 1.0))
    @test_throws "xc: " xc_derivatives(gga, Val(0), (1.0, 1.0), (1.0, 0.0, -1.0e-300))
    @test_throws "xc: " energy_density(gga, (1.0, 1.0), (1.0, 0.0, -1.0e-300))
    # σαβ may be negative.
    @test xc_derivatives(gga, Val(0), (1.0, 1.0), (1.0, -1.0e-300, 1.0)).e isa Float64
    @test PureXC._check_inputs(gga, Val(0), (1.0, 1.0), (1.0, -1.0e-300, 1.0)) === nothing
end

@testitem "the σαβ bound" setup = [TestFunctionals] begin
    using Random
    using .TestFunctionals: _TestGGA
    gga = _TestGGA()
    σαα, σββ = 0.1, 0.2
    bound = sqrt(σαα) * sqrt(σββ) * (1 + 8 * eps(Float64))
    # σαβ = −√(σαα σββ) in Float64 is accepted.
    edge = -sqrt(σαα * σββ)
    @test isfinite(xc_derivatives(gga, Val(1), (1.0, 1.0), (σαα, edge, σββ)).e)
    @test isfinite(xc_derivatives(gga, Val(1), (1.0, 1.0), (σαα, -edge, σββ)).e)
    # Inside the bound by a few eps: accepted.
    inside = -sqrt(σαα) * sqrt(σββ) * (1 + 4 * eps(Float64))
    @test abs(inside) <= bound
    @test isfinite(xc_derivatives(gga, Val(0), (1.0, 1.0), (σαα, inside, σββ)).e)
    # Just beyond the bound: rejected, for either sign.
    beyond = -bound * (1 + 4 * eps(Float64))
    @test abs(beyond) > bound
    @test_throws "xc: " xc_derivatives(gga, Val(0), (1.0, 1.0), (σαα, beyond, σββ))
    @test_throws "xc: " xc_derivatives(gga, Val(0), (1.0, 1.0), (σαα, -beyond, σββ))
    @test_throws "xc: " xc_derivatives(gga, Val(0), (1.0, 1.0), (0.0, 1.0e-3, 1.0))
    # Far beyond the bound where σαβ² and σαα·σββ both underflow: rejected.
    @test_throws "xc: " xc_derivatives(gga, Val(0), (1.0, 1.0), (1.0e-200, -1.0e-170, 1.0e-200))
    @test_throws "xc: " xc_derivatives(gga, Val(0), (1.0f0, 1.0f0), (1.0f-30, -1.0f-24, 1.0f-30))
    @test_throws "xc: " xc_derivatives(_TestGGA(Float32), Val(0), (1.0f0, 1.0f0), (1.0f-30, -1.0f-24, 1.0f-30))
    # Float32 σ's at the edge, given to a Float64 functional: the bound is in the σ's own type, so
    # none is rejected. Both −√(σαα σββ) and the dot products of antiparallel gradients.
    rng = Xoshiro(20261121)
    rejected = Ref(0)
    for _ in 1:10_000
        a, b = exp10(Float32(-12 + 14 * rand(rng))), exp10(Float32(-12 + 14 * rand(rng)))
        g = randn(rng, Float32, 3)
        h = -exp10(Float32(-3 + 6 * rand(rng))) .* g
        for σ in ((a, -sqrt(a * b), b), (sum(g .* g), sum(g .* h), sum(h .* h)))
            try
                xc_derivatives(gga, Val(0), (1.0, 1.0), σ)
            catch err
                err isa ArgumentError || rethrow()
                rejected[] += 1
            end
        end
    end
    @test rejected[] == 0
end

@testitem "ρ = −0.0 is accepted as zero" setup = [TestFunctionals] begin
    using .TestFunctionals: _TestLDA, _TestGGA
    # Exact: every term of the test polynomials vanishes at ρ = 0.
    @test xc_derivatives(_TestLDA(), Val(1), -0.0) == (e = 0.0, vrho = 0.0)
    @test xc_derivatives(_TestGGA(), Val(0), -0.0, 3.0).e == 0.0
    @test xc_derivatives(_TestLDA(), Val(1), (-0.0, -0.0)).vrho == (0.0, 0.0)
    @test energy_density(_TestGGA(), (-0.0, 1.0), (1.0, 0.0, 1.0)) == 10.0
end

@testitem "field names and restricted values" setup = [TestFunctionals] begin
    using .TestFunctionals: _TestLDA, _TestGGA
    gga = _TestGGA()
    names = (
        (:e,),
        (:e, :vrho, :vsigma),
        (:e, :vrho, :vsigma, :v2rho2, :v2rhosigma, :v2sigma2),
        (:e, :vrho, :vsigma, :v2rho2, :v2rhosigma, :v2sigma2, :v3rho3, :v3rho2sigma, :v3rhosigma2, :v3sigma3),
    )
    # e = ρ²σ³ + ρσ, differentiated by hand. At ρ = 1/4, σ = 4 the seed scales are ρ and σ (σ is
    # above its natural size 4(3π²)^(2/3)·ρ^(8/3) ≈ 0.95), both powers of two, and every
    # coefficient is a dyadic rational, so the result is exact.
    exact = (
        e = 5.0, vrho = 36.0, vsigma = 3.25, v2rho2 = 128.0, v2rhosigma = 25.0, v2sigma2 = 1.5,
        v3rho3 = 0.0, v3rho2sigma = 96.0, v3rhosigma2 = 12.0, v3sigma3 = 0.375,
    )
    # At ρ = 2, σ = 3 the σ seed scale is its natural size ≈ 243, not a power of two. Bound (b):
    # each output is an integer times s^k·(1/s)^k for k ≤ 3, at most 16 roundings of eps/2 each,
    # so 8·eps relative; zeros are exact.
    want = (
        e = 114.0, vrho = 111.0, vsigma = 110.0, v2rho2 = 54.0, v2rhosigma = 109.0, v2sigma2 = 72.0,
        v3rho3 = 0.0, v3rho2sigma = 54.0, v3rhosigma2 = 72.0, v3sigma3 = 24.0,
    )
    for (k, n) in zip(0:3, names)
        x = xc_derivatives(gga, Val(k), 0.25, 4.0)
        @test keys(x) == n
        @test x == NamedTuple{n}(exact)
        r = xc_derivatives(gga, Val(k), 2.0, 3.0)
        @test keys(r) == n
        for name in n
            @test abs(getfield(r, name) - getfield(want, name)) <= 8 * eps() * abs(getfield(want, name))
        end
        p = xc_derivatives(gga, Val(k), (1.0, 1.0), (1.0, 0.25, 1.0))
        @test keys(p) == n
        @test all(x -> x isa Float64, p.e)
        lengths = (
            e = 1, vrho = 2, vsigma = 3, v2rho2 = 3, v2rhosigma = 6, v2sigma2 = 6,
            v3rho3 = 4, v3rho2sigma = 9, v3rhosigma2 = 12, v3sigma3 = 10,
        )
        for name in n[2:end]
            @test getfield(p, name) isa NTuple{getfield(lengths, name), Float64}
        end
    end
    @test energy_density(gga, 0.25, 4.0) == 5.0
    # e = ρ³ at ρ = 2.
    lda = _TestLDA()
    @test xc_derivatives(lda, Val(3), 2.0) == (e = 8.0, vrho = 12.0, v2rho2 = 12.0, v3rho3 = 6.0)
    @test keys(xc_derivatives(lda, Val(3), (1.0, 1.0))) == (:e, :vrho, :v2rho2, :v3rho3)
    @test xc_derivatives(lda, Val(2), (1.0, 1.0)) == (e = 8.0, vrho = (12.0, 12.0), v2rho2 = (12.0, 12.0, 12.0))
    @test energy_density(lda, 2.0) == 8.0
    @test PureXC._xc_derivatives_unchecked(gga, Val(2), 2.0, 3.0) == xc_derivatives(gga, Val(2), 2.0, 3.0)
end

@testitem "polarized layout" setup = [TestFunctionals] begin
    using .TestFunctionals: _LayoutLDA, _LayoutGGA, TINY, LAYOUT, D, exponents, multisets, counts
    # Every partial up to order 3 has its own value, so a misplaced entry is detected.
    @test allunique(D.(exponents(5)))
    @test allunique(D.(exponents(2)))
    # Exact: the seed scales are powers of two, so every coefficient and every product is exact.
    r = xc_derivatives(_LayoutGGA(TINY), Val(3), LAYOUT[1:2], LAYOUT[3:5])
    # Order 1 and 2 written out from the layout rule.
    @test r.e == D((0, 0, 0, 0, 0))
    @test r.vrho == D.(((1, 0, 0, 0, 0), (0, 1, 0, 0, 0)))
    @test r.vsigma == D.(((0, 0, 1, 0, 0), (0, 0, 0, 1, 0), (0, 0, 0, 0, 1)))
    @test r.v2rho2 == D.(((2, 0, 0, 0, 0), (1, 1, 0, 0, 0), (0, 2, 0, 0, 0)))
    # (α·αα, α·αβ, α·ββ, β·αα, β·αβ, β·ββ)
    @test r.v2rhosigma == D.(
        (
            (1, 0, 1, 0, 0), (1, 0, 0, 1, 0), (1, 0, 0, 0, 1),
            (0, 1, 1, 0, 0), (0, 1, 0, 1, 0), (0, 1, 0, 0, 1),
        )
    )
    # (αα·αα, αα·αβ, αα·ββ, αβ·αβ, αβ·ββ, ββ·ββ)
    @test r.v2sigma2 == D.(
        (
            (0, 0, 2, 0, 0), (0, 0, 1, 1, 0), (0, 0, 1, 0, 1),
            (0, 0, 0, 2, 0), (0, 0, 0, 1, 1), (0, 0, 0, 0, 2),
        )
    )
    # Order 3 from the rule: ρ multisets outer, σ multisets inner, each in lexicographic order.
    for (name, a) in ((:v3rho3, 3), (:v3rho2sigma, 2), (:v3rhosigma2, 1), (:v3sigma3, 0))
        want = Tuple(
            D((counts(ρs, 2)..., counts(σs, 3)...)) for ρs in multisets(2, a) for σs in multisets(3, 3 - a)
        )
        @test getfield(r, name) == want
    end
    l = xc_derivatives(_LayoutLDA(TINY), Val(3), LAYOUT[1:2])
    @test l.e == D((0, 0))
    @test l.vrho == D.(((1, 0), (0, 1)))
    @test l.v2rho2 == D.(((2, 0), (1, 1), (0, 2)))
    @test l.v3rho3 == D.(((3, 0), (2, 1), (1, 2), (0, 3)))
end

@testitem "result types follow the inputs" setup = [TestFunctionals] begin
    using .TestFunctionals: _TestGGA, _TestLDA
    @test (@inferred xc_derivatives(_TestGGA(), Val(2), 2.0f0, 3.0f0)).v2sigma2 isa Float64
    r = @inferred xc_derivatives(_TestGGA(Float32), Val(3), 2.0f0, 3.0f0)
    @test all(x -> x isa Float32, values(r))
    p = @inferred xc_derivatives(_TestGGA(Float32), Val(2), (1.0f0, 2.0f0), (0.1f0, 0.0f0, 0.2f0))
    @test p.v2rhosigma isa NTuple{6, Float32}
    @test (@inferred xc_derivatives(_TestGGA(Float32), Val(1), 2.0, 3.0f0)).vrho isa Float64
    @test (@inferred xc_derivatives(_TestLDA(), Val(1), (1, 2))).vrho isa NTuple{2, Float64}
    @test (@inferred energy_density(_TestLDA(), 2.0f0)) isa Float64
end

# A functional whose cut-off rule holds below a total density gives an all-zero result of the
# full type there, whatever its energy expression gives.
@testitem "cut-off points give exact zeros" setup = [TestFunctionals] begin
    using PureXC
    struct _CutGGA <: PureXC.AbstractGGA{Float64}
        thresholds::PureXC.Thresholds{Float64}
    end
    PureXC._cutoff(f::_CutGGA, ρ, σ) = ρ < f.thresholds.density
    PureXC._cutoff(f::_CutGGA, ρ::Tuple, σ::Tuple) = ρ[1] + ρ[2] < f.thresholds.density
    PureXC._energy_density(::_CutGGA, ρ, σ) = σ / ρ
    PureXC._energy_density(::_CutGGA, ρ::Tuple, σ::Tuple) = σ[1] / ρ[1] + σ[3] / ρ[2]
    f = _CutGGA(PureXC.Thresholds{Float64}(1.0e-10, 1.0e-20, eps(Float64)))
    z = xc_derivatives(f, Val(3), 0.0, 1.0)
    @test all(iszero, values(z))
    @test z isa typeof(xc_derivatives(f, Val(3), 1.0, 1.0))
    zp = xc_derivatives(f, Val(2), (0.0, -0.0), (1.0, 0.0, 1.0))
    @test all(x -> all(iszero, x), values(zp))
    @test zp isa typeof(xc_derivatives(f, Val(2), (1.0, 1.0), (1.0, 0.0, 1.0)))
    # Exact: 1/1 = 1 and its derivatives in ρ are integers.
    @test xc_derivatives(f, Val(1), 1.0, 1.0) == (e = 1.0, vrho = -1.0, vsigma = 1.0)
end

@testitem "xc_derivatives allocates nothing" tags = [:checks] setup = [TestFunctionals] begin
    using StrictModeTest
    using .TestFunctionals: _TestGGA
    f = _TestGGA()
    xc_derivatives(f, Val(2), (1.0, 2.0), (0.1, 0.0, 0.2))
    # @test_noalloc throws a StrictViolation unless AllocCheck proves the call allocation-free.
    @test (@test_noalloc xc_derivatives(f, Val(2), (1.0, 2.0), (0.1, 0.0, 0.2))) isa NamedTuple
    xc_derivatives(f, Val(3), 2.0, 3.0)
    @test (@test_noalloc xc_derivatives(f, Val(3), 2.0, 3.0)) isa NamedTuple
end

# Inputs at zero and a negative σαβ: the seed scales come from the natural sizes, so every
# coefficient up to order 3 stays a normal number, in Float32 as in Float64.
@testitem "seed scales at zero and negative inputs" setup = [TestFunctionals] begin
    using .TestFunctionals: _TestGGA, hand_polarized
    for T in (Float32, Float64)
        f = _TestGGA(T)
        # Bound (b): each output is a sum of at most 8 positive products of the exact value
        # with s^k·(1/s)^k, k ≤ 3, formed with at most 32 roundings of eps/2 each, so 16·eps
        # relative; with no cancellation, an expected zero is an exact zero.
        tol = 16 * eps(T)
        close(got, want) = all(abs(g - w) <= tol * abs(w) for (g, w) in zip(got, want))
        r = xc_derivatives(f, Val(3), (T(1), T(2)), (T(0.1), T(0), T(0.2)))
        @test close(r.v3sigma3, 54 .* (1, 2, 1, 4, 2, 1, 8, 4, 2, 1))
        for (ρ, σ) in (
                ((T(1), T(0)), (T(0.1), T(0), T(0))),          # ρβ = 0
                ((T(1), T(2)), (T(0), T(0), T(0))),            # all σ = 0
                ((T(1), T(0)), (T(0), T(0), T(0))),            # both
                ((T(1), T(2)), (T(0.25), T(-0.125), T(0.5))),  # negative σαβ
            )
            got = xc_derivatives(f, Val(3), ρ, σ)
            want = hand_polarized(ρ, σ)
            @test keys(got) == keys(want)
            for name in keys(want)
                @test close(getfield(got, name), getfield(want, name))
            end
        end
    end
end

@testitem "the seed minimum is floatmin, whose inverse is finite" begin
    for R in (Float32, Float64)
        # Exact: floatmin and its inverse, a power of two, are representable.
        @test PureXC._seed_minimum(R) === floatmin(R)
        @test isfinite(inv(floatmin(R)))
    end
end

# The bound of the exponent of a raised seed (`_raised_seed`) is that of `fast_exp` in Float32 and
# Float64 and none in the other types, which no shipped functional raises a seed in.
# `_functional_in` converts a functional to an evaluation type other than its result type; the
# shipped functionals do so only from Float32 to Float64 (`_widened`). Both are called through
# runtime dispatch: a call compiled into this item folds them into it, and their lines record no
# count.
@testitem "seed exponent bound and conversion to an evaluation type" begin
    b = Base.invokelatest(PureXC._seed_exp_bound, BigFloat)
    @test b isa BigFloat && b == Inf
    g = Base.invokelatest(PureXC._functional_in, lda_x(), Float64, BigFloat)
    @test g isa PureXC.LDAExchange{BigFloat}
    @test g.thresholds.density == BigFloat(lda_x().thresholds.density)
end

# A parameter carried as a Taylor variable: e = c·ρ²σ with c = 2 + u.
@testitem "energy_density with a Taylor parameter" begin
    using PureTaylor
    struct _ParamGGA{T} <: PureXC.AbstractGGA{T}
        c::T
        thresholds::PureXC.Thresholds{Float64}
    end
    PureXC._energy_density(f::_ParamGGA, ρ, σ) = f.c * ρ^2 * σ
    PureXC._energy_density(f::_ParamGGA, ρ::Tuple, σ::Tuple) = f.c * (ρ[1] + ρ[2])^2 * (σ[1] + 2 * σ[2] + σ[3])
    PureXC._cutoff(::_ParamGGA, ρ, σ) = false
    c = variable(Val(1), Val(1), Val(1), 2.0)
    f = _ParamGGA(c, PureXC.Thresholds{Float64}(1.0e-15, 1.0e-20, eps(Float64)))
    # Exact: e = 2·9·0.5 = 9 and ∂e/∂c = ρ²σ = 4.5, products of dyadic rationals.
    e = energy_density(f, 3.0, 0.5)
    @test e isa Taylor
    @test derivatives(e, (1.0,)) == (9.0, 4.5)
    ep = energy_density(f, (1.0, 2.0), (0.25, 0.0, 0.25))
    @test derivatives(ep, (1.0,)) == (9.0, 4.5)
    # The checks still apply, and derivatives in the inputs are refused.
    @test_throws "xc: " energy_density(f, -1.0, 0.5)
    @test_throws "xc: " xc_derivatives(f, Val(0), 3.0, 0.5)
    @test_throws "xc: " xc_derivatives(f, Val(1), (1.0, 2.0), (0.25, 0.0, 0.25))
    @test_throws "xc: " PureXC._xc_derivatives_unchecked(f, Val(1), 3.0, 0.5)
end

# The LDA form: e = c·ρ² with c = 2 + u. A sum `XC` with a Taylor-typed term refuses xc_derivatives
# as its term does, and its energy_density is the weighted sum of its terms' energy densities.
@testitem "energy_density of an LDA with a Taylor parameter" begin
    using PureTaylor
    struct _ParamLDA{T} <: PureXC.AbstractLDA{T}
        c::T
        thresholds::PureXC.Thresholds{Float64}
    end
    PureXC._energy_density(f::_ParamLDA, ρ) = f.c * ρ^2
    PureXC._energy_density(f::_ParamLDA, ρ::Tuple) = f.c * (ρ[1] + ρ[2])^2
    PureXC._cutoff(::_ParamLDA, ρ) = false
    c = variable(Val(1), Val(1), Val(1), 2.0)
    f = _ParamLDA(c, PureXC.Thresholds{Float64}(1.0e-15, 1.0e-20, eps(Float64)))
    # Exact: e = 2·9 = 18 and ∂e/∂c = ρ² = 9, products of integers.
    e = energy_density(f, 3.0)
    @test e isa Taylor
    @test derivatives(e, (1.0,)) == (18.0, 9.0)
    @test derivatives(energy_density(f, (1.0, 2.0)), (1.0,)) == (18.0, 9.0)
    @test_throws "xc: " energy_density(f, -1.0)
    @test_throws "xc: xc_derivatives needs a functional" xc_derivatives(f, Val(1), 3.0)
    @test_throws "xc: xc_derivatives needs a functional" xc_derivatives(f, Val(0), (1.0, 2.0))
    f0 = pbe_x()
    κ = variable(Val(1), Val(1), Val(1), f0.κ)
    fκ = PureXC.PBEExchange{typeof(κ)}(κ, f0.μ, f0.thresholds)
    xc = XC(((1, fκ),))
    @test_throws "xc: xc_derivatives needs a functional" xc_derivatives(xc, Val(1), 0.3, 0.02)
    # energy_density of an XC with a Taylor-typed term is Σ wᵢ·eᵢ over the terms' own energy
    # densities. Oracle: that sum, formed here with the same operations, so equal bit for bit.
    for (ρ, σ) in ((0.3, 0.02), ((0.1, 0.2), (0.01, 0.002, 0.03)))
        a = energy_density(fκ, ρ, σ)
        b = energy_density(pbe_c(), ρ, σ)
        @test derivatives(energy_density(xc, ρ, σ), (1.0,)) == derivatives(a, (1.0,))
        s = energy_density(XC(((1, fκ), (1, pbe_c()))), ρ, σ)
        @test s isa Taylor
        @test derivatives(s, (1.0,)) == (value(a) + b, derivatives(a, (1.0,))[2])
        s = energy_density(XC(((0.5, fκ), (2, pbe_c()))), ρ, σ)
        @test derivatives(s, (1.0,)) == (0.5 * value(a) + 2 * b, 0.5 * derivatives(a, (1.0,))[2])
    end
    @test_throws "xc: ρ = -1.0 is negative" energy_density(XC(((1, fκ), (1, pbe_c()))), -1.0, 0.0)
    # An XC term with a Taylor-typed term of its own makes the outer XC behave as a flat one: its
    # energy_density is the weighted sum, and xc_derivatives refuses it.
    inner = XC(((1, fκ), (1, pbe_c())))
    nested = XC(((2, inner), (1, pbe_c())))
    for (ρ, σ) in ((0.3, 0.02), ((0.1, 0.2), (0.01, 0.002, 0.03)))
        a = energy_density(fκ, ρ, σ)
        b = energy_density(pbe_c(), ρ, σ)
        s = energy_density(nested, ρ, σ)
        @test s isa Taylor
        @test derivatives(s, (1.0,)) == (2 * (value(a) + b) + b, 2 * derivatives(a, (1.0,))[2])
        @test derivatives(energy_density(XC(((1, xc),)), ρ, σ), (1.0,)) == derivatives(a, (1.0,))
        @test_throws "xc: xc_derivatives needs a functional" xc_derivatives(nested, Val(0), ρ, σ)
        @test_throws "xc: xc_derivatives needs a functional" xc_derivatives(nested, Val(1), ρ, σ)
        @test_throws "xc: xc_derivatives needs a functional" xc_derivatives(XC(((1, xc),)), Val(1), ρ, σ)
    end
    @test_throws "xc: ρ = -1.0 is negative" energy_density(nested, -1.0, 0.0)
end

# Above order 3 the derivatives of a functional are one compiled method per functional, order and
# input types (`_derive_outlined`, `_derive_default_outlined`), which every caller invokes; to order
# 3 they are inlined into the caller, with no such call.
@testitem "derivatives above order 3 are one method shared by the callers" begin
    callee(x::Core.MethodInstance) = x.def.name
    callee(x) = callee(x.def)
    invoked(f, types) = Set(callee(s.args[1]) for s in first(only(code_typed(f, types))).code if Meta.isexpr(s, :invoke))
    cases = (
        (PureXC._derivatives_at, (typeof(lda_x()), Float64), :_derive_outlined),
        (PureXC._derivatives_at, (typeof(lda_x()), NTuple{2, Float64}), :_derive_outlined),
        (PureXC._derivatives_at, (typeof(pbe_x()), Float64, Float64), :_derive_outlined),
        (PureXC._derivatives_at, (typeof(pbe_c()), NTuple{2, Float64}, NTuple{3, Float64}), :_derive_outlined),
        (PureXC._derivatives_default, (typeof(pbe_x()), Float64, Float64), :_derive_default_outlined),
        (PureXC._derivatives_default, (typeof(pbe_c()), NTuple{2, Float64}, NTuple{3, Float64}), :_derive_default_outlined),
    )
    for (f, (F, X...), name) in cases
        @test name ∉ invoked(f, (F, Val{3}, X...))
        @test name ∈ invoked(f, (F, Val{4}, X...))
    end
    x = ((0.3, 0.1), (0.02, 0.005, 0.01))
    @test PureXC._derivatives_at(pbe_c(), Val(4), x...) ===
        PureXC._derive_inlined(pbe_c(), Val(4), Val(2), Val(3), (0.3, 0.1, 0.02, 0.005, 0.01), PureXC._seed_scales(pbe_c(), Val(4), x...))
end
