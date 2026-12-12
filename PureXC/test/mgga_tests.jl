# Test-only meta-GGAs for the τ input of the point layer. Both are defined at positive densities.
@testmodule MGGAFixtures begin
    using PureXC
    using PureXC: PureTaylor
    using PureTaylor: Taylor, fast_cbrt

    # The cube root of a series, or of a plain number (BigFloat, a ForwardDiff dual).
    tcbrt(x::Taylor) = fast_cbrt(x)
    tcbrt(x) = cbrt(x)

    # e(n, σ, τ) = n^(5/3)·(a + b·τ/n^(5/3) + c·σ/n^(8/3))², with σ/n^(8/3) formed as (σ/n)/n^(5/3):
    # in Float32 at n = 1e-15, n^(8/3) and the products of the expanded square are below floatmin.
    function toy(a, b, c, n, σ, τ)
        m = tcbrt(n)
        m2 = m * m
        n53 = m2 * m2 * m
        p = a + b * τ / n53 + c * (σ / n) / n53
        return n53 * p * p
    end

    # The thresholds of the TPSS specs; the toys apply none of them, so they only seed and select.
    thresholds(::Type{T}) where {T} = PureXC.default_thresholds(T, 1.0e-15, 1.0000000000000027e-20, eps(Float64))

    # `toy`, polarized by exact spin scaling: e = (e(2nα, 4σαα, 2τα) + e(2nβ, 4σββ, 2τβ))/2.
    struct ToyTau{T} <: PureXC.AbstractMGGA{T}
        a::T
        b::T
        c::T
        thresholds::PureXC.Thresholds{T}
        tau_threshold::T
    end
    ToyTau(::Type{T} = Float64) where {T} = ToyTau{T}(-0.75, 0.375, 0.015625, thresholds(T), 1.0e-20)
    PureXC.kind(::ToyTau) = :exchange
    PureXC._with_number_type(f::ToyTau, ::Type{S}) where {S} =
        ToyTau{S}(f.a, f.b, f.c, PureXC._thresholds_in(S, f.thresholds), f.tau_threshold)
    PureXC._energy_density(f::ToyTau, ρ, σ, τ) = toy(f.a, f.b, f.c, ρ, σ, τ)
    PureXC._energy_density(f::ToyTau, ρ::Tuple, σ::Tuple, τ::Tuple) =
        (toy(f.a, f.b, f.c, 2 * ρ[1], 4 * σ[1], 2 * τ[1]) + toy(f.a, f.b, f.c, 2 * ρ[2], 4 * σ[3], 2 * τ[2])) / 2
    PureXC._cutoff(::ToyTau, ρ, σ, τ) = false

    # A function of n, ζ, σ_tot and τα + τβ: e = (1 + d·ζ²)·toy(n, σ_tot, τα + τβ), with
    # n = nα + nβ, ζ = (nα − nβ)/n and σ_tot = σαα + 2σαβ + σββ; restricted, toy(n, σ, τ).
    struct ToyCoupled{T} <: PureXC.AbstractMGGA{T}
        a::T
        b::T
        c::T
        d::T
        thresholds::PureXC.Thresholds{T}
        tau_threshold::T
    end
    ToyCoupled(::Type{T} = Float64) where {T} = ToyCoupled{T}(-0.75, 0.375, 0.015625, 0.25, thresholds(T), 1.0e-20)
    PureXC.kind(::ToyCoupled) = :correlation
    PureXC._with_number_type(f::ToyCoupled, ::Type{S}) where {S} =
        ToyCoupled{S}(f.a, f.b, f.c, f.d, PureXC._thresholds_in(S, f.thresholds), f.tau_threshold)
    PureXC._energy_density(f::ToyCoupled, ρ, σ, τ) = toy(f.a, f.b, f.c, ρ, σ, τ)
    function PureXC._energy_density(f::ToyCoupled, ρ::Tuple, σ::Tuple, τ::Tuple)
        n = ρ[1] + ρ[2]
        ζ = (ρ[1] - ρ[2]) / n
        return (1 + f.d * ζ * ζ) * toy(f.a, f.b, f.c, n, σ[1] + 2 * σ[2] + σ[3], τ[1] + τ[2])
    end
    PureXC._cutoff(::ToyCoupled, ρ, σ, τ) = false

    # The PerEntry hooks of the toys, defined in the module `PE` (PerEntry).
    function perentry!(PE::Module)
        Core.eval(
            PE, quote
                defaults(::$ToyTau) = ($ToyTau,)
                defaults(::$ToyCoupled) = ($ToyCoupled,)
                parameters(f::$ToyTau) = (f.a, f.b, f.c)
                parameters(f::$ToyCoupled) = (f.a, f.b, f.c, f.d)
                with_thresholds(g::$ToyTau, f) = $ToyTau{BigFloat}(g.a, g.b, g.c, big_thresholds(f.thresholds), big(f.tau_threshold))
                with_thresholds(g::$ToyCoupled, f) = $ToyCoupled{BigFloat}(g.a, g.b, g.c, g.d, big_thresholds(f.thresholds), big(f.tau_threshold))
            end
        )
        return nothing
    end

    # τ_unif = (3/10)(3π²)^(2/3)·n^(5/3) in BigFloat.
    tau_unif(n) = 3 * cbrt(3 * big(π)^2)^2 / 10 * cbrt(big(n))^5
end

@testitem "meta-GGA family and contract" setup = [MGGAFixtures] begin
    using TypeContracts
    using .MGGAFixtures: ToyTau, ToyCoupled
    for T in (Float64, Float32), f in (ToyTau(T), ToyCoupled(T))
        @test family(f) === :mgga
        @test check_contract(typeof(f)).passed
        @test implements(typeof(f), AbstractMGGA)
        @test PureXC._tau_threshold(f) === T(1.0e-20)
    end
end

# The field names and their order: the splits a + b + d = j over (rho, sigma, tau) in descending
# lexicographic order, and polarized the density, then σ, then τ multisets.
@testitem "meta-GGA field names and polarized order" setup = [MGGAFixtures] begin
    using .MGGAFixtures: ToyTau, ToyCoupled
    f = ToyCoupled()
    x = ((0.2, 0.1), (0.01, 0.002, 0.005), (0.25, 0.15))
    r = xc_derivatives(f, Val(3), x...)
    @test keys(r) == (
        :e, :vrho, :vsigma, :vtau,
        :v2rho2, :v2rhosigma, :v2rhotau, :v2sigma2, :v2sigmatau, :v2tau2,
        :v3rho3, :v3rho2sigma, :v3rho2tau, :v3rhosigma2, :v3rhosigmatau, :v3rhotau2,
        :v3sigma3, :v3sigma2tau, :v3sigmatau2, :v3tau3,
    )
    @test keys(xc_derivatives(ToyTau(), Val(3), 0.3, 0.02, 0.5)) == keys(r)
    # Entry counts: the products of the multiset counts of each split.
    @test map(length, (r.vtau, r.v2rhotau, r.v2sigmatau, r.v2tau2, r.v3rhosigmatau, r.v3sigmatau2)) == (2, 4, 6, 3, 12, 9)
    @test all(v -> v isa Float64, values(xc_derivatives(ToyTau(), Val(3), 0.3, 0.02, 0.5)))
end

# Every entry at orders 0 to 4 against nested ForwardDiff derivatives of the same function, both in
# 256-bit BigFloat. Bound (b): both evaluate the toy's formula with a few hundred roundings of
# eps(256 bits) = 1.7e-77 per entry, at points where the toy's sum q is not small against its terms
# (condition below 10), so 1e-60 relative is far above their difference; a zero entry is an exact
# zero of both (a product with a constant series, or a sum over the channels with no cross term).
@testitem "meta-GGA layout against nested ForwardDiff" setup = [MGGAFixtures, PerEntry] begin
    using ForwardDiff
    using .MGGAFixtures: ToyTau, ToyCoupled, toy
    using .PerEntry: make_layout, flat

    # ∂^α g at x by nested ForwardDiff, the variables in one vector of the current element type.
    function nested(g, x::Vector, α)
        h = g
        for i in eachindex(α), _ in 1:α[i]
            h = let h = h, i = i
                y -> ForwardDiff.derivative(t -> h([j == i ? t : convert(typeof(t), y[j]) for j in eachindex(y)]), y[i])
            end
        end
        return h(x)
    end

    plain(f::ToyTau, v) = length(v) == 3 ? toy(f.a, f.b, f.c, v[1], v[2], v[3]) :
        (toy(f.a, f.b, f.c, 2v[1], 4v[3], 2v[6]) + toy(f.a, f.b, f.c, 2v[2], 4v[5], 2v[7])) / 2
    function plain(f::ToyCoupled, v)
        length(v) == 3 && return toy(f.a, f.b, f.c, v[1], v[2], v[3])
        n = v[1] + v[2]
        ζ = (v[1] - v[2]) / n
        return (1 + f.d * ζ^2) * toy(f.a, f.b, f.c, n, v[3] + 2v[4] + v[5], v[6] + v[7])
    end

    setprecision(BigFloat, 256) do
        for f in (ToyTau(BigFloat), ToyCoupled(BigFloat)), x in ((0.3, 0.02, 0.5), ((0.2, 0.1), (0.01, 0.002, 0.005), (0.25, 0.15)))
            bx = map(v -> v isa Tuple ? map(big, v) : big(v), x)
            got = xc_derivatives(f, Val(4), bx...)
            v = collect(BigFloat, Iterators.flatten(map(flat, bx)))
            nρ = x[1] isa Tuple ? 2 : 1
            lay = make_layout(nρ, nρ == 2 ? 3 : 1, 4, nρ)
            @test length(lay) == length(got)
            for (αs, field) in zip(lay, values(got))
                @test length(αs) == length(flat(field))
                for (α, g) in zip(αs, flat(field))
                    w = nested(u -> plain(f, u), v, α)
                    @test iszero(w) ? iszero(g) : abs(g - w) <= 1.0e-60 * abs(w)
                end
            end
        end
    end
end

# A function of τα + τβ has the same entry for every split of its τ derivatives between τα and τβ:
# the two share one seed scale, so their series coefficients are equal, bit for bit (`==`).
@testitem "a functional of τα + τβ gives equal τα and τβ entries" setup = [MGGAFixtures, PerEntry] begin
    using .MGGAFixtures: ToyCoupled
    using .PerEntry: make_layout, flat
    for T in (Float64, Float32), K in 1:3
        f = ToyCoupled(T)
        for x in (((0.2, 0.1), (0.01, 0.002, 0.005), (0.25, 0.15)), ((0.5, 1.0e-6), (0.3, 0.0, 1.0e-12), (1.0e-20, 2.0)))
            r = xc_derivatives(f, Val(K), map(v -> map(T, v), x)...)
            @test r.vtau[1] == r.vtau[2]
            seen = Dict{NTuple{6, Int}, T}()
            for (αs, field) in zip(make_layout(2, 3, K, 2), values(r)), (α, g) in zip(αs, flat(field))
                key = (α[1:5]..., α[6] + α[7])
                @test get!(seen, key, g) == g
            end
        end
    end
end

@testitem "meta-GGA input checks" setup = [MGGAFixtures] begin
    using .MGGAFixtures: ToyTau, ToyCoupled
    f = ToyTau()
    ρ, σ, τ = 0.3, 0.02, 0.5
    ρp, σp, τp = (0.2, 0.1), (0.01, 0.002, 0.005), (0.25, 0.15)
    @test_throws "xc: τ = -1.0e-300 is negative" xc_derivatives(f, Val(1), ρ, σ, -1.0e-300)
    @test_throws "xc: τ = NaN is not finite" xc_derivatives(f, Val(1), ρ, σ, NaN)
    @test_throws "xc: τ = Inf is not finite" xc_derivatives(f, Val(1), ρ, σ, Inf)
    @test_throws "xc: τα = -1.0e-300 is negative" xc_derivatives(f, Val(1), ρp, σp, (-1.0e-300, 0.15))
    @test_throws "xc: τβ = -Inf is not finite" xc_derivatives(f, Val(1), ρp, σp, (0.25, -Inf))
    @test_throws "xc: τ = -1.0e-300 is negative" energy_density(f, ρ, σ, -1.0e-300)
    @test_throws "xc: ρ = -1.0e-300 is negative" xc_derivatives(f, Val(1), -1.0e-300, σ, τ)
    @test_throws "xc: σ = NaN is not finite" xc_derivatives(f, Val(1), ρ, NaN, τ)
    @test_throws "xc: σαβ = 0.1 exceeds" xc_derivatives(f, Val(1), ρp, (0.01, 0.1, 0.005), τp)
    # −0.0 is zero, and τ below the von Weizsäcker bound σ/(8ρ) is accepted.
    @test xc_derivatives(f, Val(1), ρ, σ, -0.0).e isa Float64
    @test xc_derivatives(f, Val(1), ρp, σp, (-0.0, 0.0)).e isa Float64
    @test xc_derivatives(f, Val(1), ρ, σ, σ / (16ρ)).e isa Float64
    # The (ρ, σ) form of a GGA is refused with the form a meta-GGA takes.
    @test_throws ArgumentError xc_derivatives(f, Val(1), ρ, σ)
    @test_throws "xc: a meta-GGA takes (ρ, σ, τ)" xc_derivatives(f, Val(1), ρ, σ)
    @test_throws "xc: a meta-GGA takes (ρ, σ, τ)" xc_derivatives(f, Val(1), ρp, σp)
    @test_throws "xc: a meta-GGA takes (ρ, σ, τ)" energy_density(f, ρ, σ)
end

# The loop's input test agrees with the input checks on τ: `_inputs_ok` is false and the excess is
# positive exactly where `_check_inputs` throws, and where the excess is at most zero and the keys
# within their limits `_inputs_ok` holds.
@testitem "meta-GGA loop input test agrees with the checks" setup = [MGGAFixtures] begin
    using .MGGAFixtures: ToyTau, ToyCoupled
    throws(f, k, x...) =
    try
        PureXC._check_inputs(f, k, x...)
        false
    catch err
        err isa ArgumentError || rethrow()
        true
    end
    passes(f, k, x...) = PureXC._inputs_excess(f, k, x...) <= 0 &&
        all(map(<=, map(UInt64, PureXC._inputs_key(f, k, x...)), map(UInt64, PureXC._inputs_key_limit(f, k, x...))))
    for T in (Float32, Float64), f in (ToyTau(T), ToyCoupled(T))
        k = Val(2)
        # −1e-300 is −0.0 in Float32; its smallest negative subnormal stands for it there.
        tiny = T === Float64 ? -1.0e-300 : -nextfloat(0.0f0)
        ρ, σ = T(0.3), T(0.02)
        ρp, σp = (T(0.2), T(0.1)), (T(0.01), T(0.002), T(0.005))
        for bad in (tiny, T(-Inf), T(NaN), T(Inf))
            for x in ((ρ, σ, bad), (ρp, σp, (bad, T(0.15))), (ρp, σp, (T(0.25), bad)))
                @test throws(f, k, x...)
                @test !PureXC._inputs_ok(f, k, x...)
                @test PureXC._inputs_excess(f, k, x...) > 0
                @test !passes(f, k, x...)
            end
        end
        for good in (T(-0.0), T(0), T(1.0e-30), σ / (16ρ), T(1.0e30))
            for x in ((ρ, σ, good), (ρp, σp, (good, T(0.15))), (ρp, σp, (T(0.25), good)))
                @test !throws(f, k, x...)
                @test PureXC._inputs_ok(f, k, x...)
                @test passes(f, k, x...)
            end
        end
        # σαβ beyond its bound fails both; a negative σαβ within it passes both.
        @test throws(f, k, ρp, (T(0.01), T(0.1), T(0.005)), (T(0.25), T(0.15)))
        @test !PureXC._inputs_ok(f, k, ρp, (T(0.01), T(0.1), T(0.005)), (T(0.25), T(0.15)))
        @test !passes(f, k, ρp, (T(0.01), T(0.1), T(0.005)), (T(0.25), T(0.15)))
        @test passes(f, k, ρp, (T(0.01), T(-0.005), T(0.005)), (T(0.25), T(0.15)))
        # A negative density or σ fails its key.
        @test !passes(f, k, tiny, σ, T(0.5))
        @test !passes(f, k, ρ, tiny, T(0.5))
        @test !passes(f, k, (ρp[1], tiny), σp, (T(0.25), T(0.15)))
        @test !passes(f, k, ρp, (T(0.01), T(0.002), tiny), (T(0.25), T(0.15)))
    end
end

# The family's density limit: n_max of `_gga_density_max` at each order, below which the σ and τ
# seed scales are finite. At n_max the inputs pass, the loop's input test passes and no output is
# NaN; the next float above it, restricted or as a polarized total, throws and fails the loop's test.
@testitem "meta-GGA domain limits" setup = [MGGAFixtures] begin
    using .MGGAFixtures: ToyTau, ToyCoupled
    flat(x) = x isa Tuple ? x : (x,)
    passes(f, k, x...) = PureXC._inputs_excess(f, k, x...) <= 0 &&
        all(map(<=, map(UInt64, PureXC._inputs_key(f, k, x...)), map(UInt64, PureXC._inputs_key_limit(f, k, x...))))
    for T in (Float32, Float64), K in 0:3, build in (ToyTau, ToyCoupled)
        f = build(T)
        n = PureXC._gga_density_max(T, Val(K))
        z = zero(T)
        for x in ((n, z, z), ((n / 2, n / 2), (z, z, z), (z, z)), (n, T(1), T(1)))
            @test PureXC._inputs_ok(f, Val(K), x...)
            @test isnothing(PureXC._check_inputs(f, Val(K), x...))
            @test passes(f, Val(K), x...)
            @test all(isfinite, PureXC._seed_scales(f, Val(K), x...))
            @test !any(v -> any(isnan, flat(v)), values(xc_derivatives(f, Val(K), x...)))
        end
        for x in ((nextfloat(n), z, z), ((n, n), (z, z, z), (z, z)))
            @test !PureXC._inputs_ok(f, Val(K), x...)
            @test !passes(f, Val(K), x...)
            @test_throws "xc: total density" xc_derivatives(f, Val(K), x...)
        end
    end
end

# τ is decided in the domain type R, the promotion of the functional's and the inputs' types, as σ
# is: a Float32 functional given a Float64 τ beyond floatmax(Float32) is evaluated in Float64, with
# finite outputs, and only a τ that is not finite in R is rejected.
@testitem "meta-GGA τ in a wider input type" setup = [MGGAFixtures] begin
    using .MGGAFixtures: ToyTau
    f = ToyTau(Float32)
    passes(f, k, x...) = PureXC._inputs_excess(f, k, x...) <= 0 &&
        all(map(<=, map(UInt64, PureXC._inputs_key(f, k, x...)), map(UInt64, PureXC._inputs_key_limit(f, k, x...))))
    for x in ((0.3f0, 0.02f0, 1.0e39), ((0.2f0, 0.1f0), (0.01f0, 0.0f0, 0.005f0), (1.0e39, 0.15)))
        @test PureXC._domain_type(f, (Iterators.flatten(x)...,)) === Float64
        @test PureXC._inputs_ok(f, Val(1), x...)
        @test passes(f, Val(1), x...)
        r = xc_derivatives(f, Val(1), x...)
        @test r.e isa Float64
        @test all(v -> all(isfinite, v isa Tuple ? v : (v,)), values(r))
    end
    for x in ((0.3f0, 0.02f0, Inf), ((0.2f0, 0.1f0), (0.01f0, 0.0f0, 0.005f0), (0.25, Inf)))
        @test !PureXC._inputs_ok(f, Val(1), x...)
        @test !passes(f, Val(1), x...)
        @test_throws "is not finite" xc_derivatives(f, Val(1), x...)
    end
end


@testitem "meta-GGA result types and xc_outputs" setup = [MGGAFixtures] begin
    using .MGGAFixtures: ToyTau
    @test (@inferred xc_derivatives(ToyTau(), Val(2), 0.3f0, 0.02f0, 0.5f0)).v2tau2 isa Float64
    r = @inferred xc_derivatives(ToyTau(Float32), Val(2), (0.2f0, 0.1f0), (0.01f0, 0.0f0, 0.005f0), (0.25f0, 0.15f0))
    @test all(v -> v isa NTuple{<:Any, Float32} || v isa Float32, values(r))
    @test energy_density(ToyTau(), 0.3, 0.02, 0.5) == xc_derivatives(ToyTau(), Val(0), 0.3, 0.02, 0.5).e
    n = 4
    out = xc_outputs(ToyTau(), Val(2), fill(0.3, n), fill(0.02, n), fill(0.5, n))
    @test keys(out) == keys(xc_derivatives(ToyTau(), Val(2), 0.3, 0.02, 0.5))
    @test all(a -> size(a) == (1, n), values(out))
    outp = xc_outputs(ToyTau(), Val(2), fill(0.2, 2, n), fill(0.01, 3, n), fill(0.25, 2, n))
    @test map(a -> size(a, 1), (outp.vtau, outp.v2rhotau, outp.v2sigmatau, outp.v2tau2)) == (2, 4, 6, 3)
    @test all(a -> size(a, 2) == n, values(outp))
    @test_throws DimensionMismatch xc_outputs(ToyTau(), Val(1), fill(0.3, n), fill(0.02, n), fill(0.5, n + 1))
    @test_throws DimensionMismatch xc_outputs(ToyTau(), Val(1), fill(0.2, 2, n), fill(0.01, 3, n), fill(0.25, 3, n))
    @test_throws DimensionMismatch xc_outputs(ToyTau(), Val(1), fill(0.2, 2, n), fill(0.01, 3, n), fill(0.25, 2, n + 1))
    @test_throws DimensionMismatch xc_outputs(ToyTau(), Val(1), fill(0.2, 2, n), fill(0.01, 3, n), fill(0.25, n))
end

# A parameter carried as a Taylor variable: e = c·ρ·σ·τ with c = 2 + u.
@testitem "meta-GGA energy_density with a Taylor parameter" begin
    using PureTaylor
    struct _ParamMGGA{T} <: PureXC.AbstractMGGA{T}
        c::T
        thresholds::PureXC.Thresholds{Float64}
        tau_threshold::Float64
    end
    PureXC._energy_density(f::_ParamMGGA, ρ, σ, τ) = f.c * ρ * σ * τ
    PureXC._energy_density(f::_ParamMGGA, ρ::Tuple, σ::Tuple, τ::Tuple) = f.c * (ρ[1] + ρ[2]) * (σ[1] + 2 * σ[2] + σ[3]) * (τ[1] + τ[2])
    PureXC._cutoff(::_ParamMGGA, ρ, σ, τ) = false
    f = _ParamMGGA(variable(Val(1), Val(1), Val(1), 2.0), PureXC.Thresholds{Float64}(1.0e-15, 1.0e-20, eps(Float64)), 1.0e-20)
    # Exact: e = 2·3·0.5·0.25 = 0.75 and ∂e/∂c = 0.375, products of dyadic rationals.
    @test derivatives(energy_density(f, 3.0, 0.5, 0.25), (1.0,)) == (0.75, 0.375)
    @test derivatives(energy_density(f, (1.0, 2.0), (0.25, 0.0, 0.25), (0.125, 0.125)), (1.0,)) == (0.75, 0.375)
    @test_throws "xc: " energy_density(f, 3.0, 0.5, -0.25)
    @test_throws "xc: " xc_derivatives(f, Val(0), 3.0, 0.5, 0.25)
    @test_throws "xc: " xc_derivatives(f, Val(1), (1.0, 2.0), (0.25, 0.0, 0.25), (0.125, 0.125))
end

@testitem "meta-GGA xc_derivatives allocates nothing" tags = [:checks] setup = [MGGAFixtures] begin
    using StrictModeTest
    using .MGGAFixtures: ToyTau, ToyCoupled
    for f in (ToyTau(), ToyCoupled())
        xc_derivatives(f, Val(2), (0.2, 0.1), (0.01, 0.002, 0.005), (0.25, 0.15))
        # @test_noalloc throws a StrictViolation unless AllocCheck proves the call allocation-free.
        @test (@test_noalloc xc_derivatives(f, Val(2), (0.2, 0.1), (0.01, 0.002, 0.005), (0.25, 0.15))) isa NamedTuple
        xc_derivatives(f, Val(2), 0.3, 0.02, 0.5)
        @test (@test_noalloc xc_derivatives(f, Val(2), 0.3, 0.02, 0.5)) isa NamedTuple
    end
end

@testmodule MGGASeeds begin
    using PureXC
    using Test

    # The densities and τ of the seed items: n from n_thr to 1e3, and τ = τα + τβ from τ_thr to
    # 1e6·τ_unif(n) (τ_unif from `tau_unif` of MGGAFixtures, passed as `tu`).
    densities() = (1.0e-15, 1.0e-9, 1.0e-3, 1.0, 1.0e3)
    taus(n, tu) = unique((1.0e-20, Float64(tu(n)), Float64(1.0e6 * tu(n))))

    # The σ of reduced gradient 1 at the total density n, 4(3π²)^(2/3)·n^(8/3).
    sigma_size(n) = Float64(4 * cbrt(3 * big(π)^2)^2 * cbrt(big(n))^8)

    # Restricted (n, σ, τ) and polarized ((0.7n, 0.3n), (0.3, 0.1, 0.2)·σ, (0.6τ, 0.4τ)) inputs in T.
    function points(::Type{T}, tu) where {T}
        pts = Any[]
        for n in densities(), τ in taus(n, tu)
            σ = sigma_size(n)
            push!(pts, (T(n), T(σ), T(τ)))
            push!(pts, ((T(0.7n), T(0.3n)), (T(0.3σ), T(0.1σ), T(0.2σ)), (T(0.6τ), T(0.4τ))))
        end
        return pts
    end

    # Bound (b): each entry within N·eps(T), N = 8(K + 1)·κ + δ_p/eps(T) (`float32_bound` of PerEntry,
    # whose first form is the rounding count c·R with c = 8 roundings per Taylor layer and R = K + 1
    # layers, times the entry's condition κ in its inputs; the parameters are exact in Float32, so δ_p
    # is 0). In Float64 the same N in eps(Float64). Above `_float32_max_order` a Float32 call is
    # evaluated in Float64 and judged with the second form of `float32_bound`. An error of 0 passes,
    # as in `entries_ok` (an exact zero entry has no condition number). PE is PerEntry and MF
    # MGGAFixtures, whose `perentry!(PE)` the caller has run.
    function check(::Val{K}, PE::Module, MF::Module) where {K}
        for T in (Float64, Float32), build in (MF.ToyTau, MF.ToyCoupled), x in points(T, MF.tau_unif)
            f = build(T)
            ok = PE.with_exact_cache() do
                err = PE.entry_errors(f, Val(K), x...)
                N = T === Float64 ? PE.float32_bound(f, Val(K), x...; in_float32 = true) : PE.float32_bound(f, Val(K), x...)
                all(iszero(e) || e <= b * eps(T) for (fe, fb) in zip(values(err), values(N)) for (e, b) in zip(PE.flat(fe), PE.flat(fb)))
            end
            ok || println("meta-GGA seeds: ", nameof(build), "{", T, "} K = ", K, " at ", x)
            @test ok
        end
        return nothing
    end
end

@testitem "meta-GGA seeds per entry at orders 0 to 3" setup = [MGGAFixtures, MGGASeeds, PerEntry] begin
    MGGAFixtures.perentry!(PerEntry)
    for K in 0:3
        MGGASeeds.check(Val(K), PerEntry, MGGAFixtures)
    end
end

# Above order 3, one item per order: `runtests.jl` runs each in a Julia process of its own
# (`SWEEP_ALONE`), so that the compiled code of one order is released before the next compiles.
@testitem "meta-GGA seeds per entry at order 4" tags = [:sweep] setup = [MGGAFixtures, MGGASeeds, PerEntry] begin
    MGGAFixtures.perentry!(PerEntry)
    MGGASeeds.check(Val(4), PerEntry, MGGAFixtures)
end

@testitem "meta-GGA seeds per entry at order 5" tags = [:sweep] setup = [MGGAFixtures, MGGASeeds, PerEntry] begin
    MGGAFixtures.perentry!(PerEntry)
    MGGASeeds.check(Val(5), PerEntry, MGGAFixtures)
end

@testitem "meta-GGA seeds per entry at order 6" tags = [:sweep] setup = [MGGAFixtures, MGGASeeds, PerEntry] begin
    MGGAFixtures.perentry!(PerEntry)
    MGGASeeds.check(Val(6), PerEntry, MGGAFixtures)
end

@testitem "meta-GGA seeds per entry at order 7" tags = [:sweep] setup = [MGGAFixtures, MGGASeeds, PerEntry] begin
    MGGAFixtures.perentry!(PerEntry)
    MGGASeeds.check(Val(7), PerEntry, MGGAFixtures)
end

@testitem "meta-GGA seeds per entry at order 8" tags = [:sweep] setup = [MGGAFixtures, MGGASeeds, PerEntry] begin
    MGGAFixtures.perentry!(PerEntry)
    MGGASeeds.check(Val(8), PerEntry, MGGAFixtures)
end

@testitem "meta-GGA seeds per entry at order 9" tags = [:sweep] setup = [MGGAFixtures, MGGASeeds, PerEntry] begin
    MGGAFixtures.perentry!(PerEntry)
    MGGASeeds.check(Val(9), PerEntry, MGGAFixtures)
end

@testitem "meta-GGA seeds per entry at order 10" tags = [:sweep] setup = [MGGAFixtures, MGGASeeds, PerEntry] begin
    MGGAFixtures.perentry!(PerEntry)
    MGGASeeds.check(Val(10), PerEntry, MGGAFixtures)
end
