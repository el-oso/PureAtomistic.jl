# Test-only meta-GGAs for the τ input of the point layer. Both are defined at positive densities.
@testmodule MGGAFixtures begin
    using PureXC
    using PureXC: PureTaylor
    using PureTaylor: Taylor, fast_cbrt

    # The cube root of a series, or of a plain number (BigFloat, a ForwardDiff dual). The toys are
    # inlined, as the package's functionals are, so that the point loops of the array layer vectorize.
    @inline tcbrt(x::Taylor) = fast_cbrt(x)
    tcbrt(x) = cbrt(x)

    # e(n, σ, τ) = n^(5/3)·(a + b·τ/n^(5/3) + c·σ/n^(8/3))², with σ/n^(8/3) formed as (σ/n)/n^(5/3):
    # in Float32 at n = 1e-15, n^(8/3) and the products of the expanded square are below floatmin.
    @inline function toy(a, b, c, n, σ, τ)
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
    @inline PureXC._energy_density(f::ToyTau, ρ, σ, τ) = toy(f.a, f.b, f.c, ρ, σ, τ)
    @inline PureXC._energy_density(f::ToyTau, ρ::Tuple, σ::Tuple, τ::Tuple) =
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
    @inline PureXC._energy_density(f::ToyCoupled, ρ, σ, τ) = toy(f.a, f.b, f.c, ρ, σ, τ)
    @inline function PureXC._energy_density(f::ToyCoupled, ρ::Tuple, σ::Tuple, τ::Tuple)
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

# Order 4. Runs only with PUREXC_SWEEP=1.
@testitem "meta-GGA seeds per entry at order 4" tags = [:sweep] setup = [MGGAFixtures, MGGASeeds, PerEntry] begin
    MGGAFixtures.perentry!(PerEntry)
    MGGASeeds.check(Val(4), PerEntry, MGGAFixtures)
end

# Inputs of the array layer for the toys: n points with positive densities (the toys are defined
# there), σ within its bounds, τ from 0 (point 1) to above the uniform-gas value, and τ below the
# von Weizsäcker bound σ/(8ρ) at point 2.
@testmodule MGGAArrays begin
    using PureXC
    using Random
    using ..MGGAFixtures: ToyTau, ToyCoupled

    # The toys, an XC of the two, the XC of two ToyTau of the sum item, and the shipped meta-GGAs.
    second(::Type{T}) where {T} = ToyTau{T}(0.5, -0.25, 0.03125, ToyTau(T).thresholds, 1.0e-20)
    functionals(T) = (ToyTau(T), ToyCoupled(T), XC(((1, ToyTau(T)), (0.5, ToyCoupled(T)))), XC(((1, ToyTau(T)), (0.5, second(T)))), tpss_x(T), tpss_c(T), scan_c(T), m06l_c(T))

    # With `thresholds`, the points at the density thresholds that the shipped meta-GGAs accept and the
    # toys do not (they divide by the density): a zero density at point 3, a density below n_thr at
    # point 4 and, polarized, an empty β channel at point 5.
    function inputs(::Type{T}, n; polarized, thresholds = false) where {T}
        rng = MersenneTwister(7)
        if polarized
            ρ = T.(0.01 .+ 2 .* rand(rng, 2, n))
            σ = T.(rand(rng, 3, n))
            σ[2, :] .= T(-0.5) .* sqrt.(σ[1, :] .* σ[3, :])
            τ = T.(2 .* rand(rng, 2, n))
            τ[:, 1] .= 0
            n >= 2 && (τ[:, 2] .= σ[[1, 3], 2] ./ (16 .* ρ[:, 2]))
            n >= 5 && thresholds && (ρ[:, 3] .= 0; ρ[:, 4] .= T(4.0e-16); ρ[2, 5] = 0; σ[2:3, 5] .= 0; τ[2, 5] = 0)
            return ρ, σ, τ
        end
        ρ = T.(0.01 .+ 2 .* rand(rng, n))
        σ = T.(rand(rng, n))
        τ = T.(2 .* rand(rng, n))
        τ[1] = 0
        n >= 2 && (τ[2] = σ[2] / (16 * ρ[2]))
        n >= 5 && thresholds && (ρ[3] = 0; ρ[4] = T(1.0e-15))
        return ρ, σ, τ
    end

    # Whether a functional is a toy (or a sum with one), which has no density thresholds.
    istoy(f) = f isa ToyTau || f isa ToyCoupled
    istoy(f::PureXC.XC) = any(t -> istoy(t[2]), f.terms)

    pt(x::AbstractVector, i) = x[i]
    pt(x::AbstractMatrix, i) = Tuple(x[:, i])

    # Whether a filled output equals the point calls at every point, exactly.
    function agrees(out, f, k, ρ, σ, τ)
        ok = true
        for i in axes(ρ, ndims(ρ))
            r = xc_derivatives(f, k, pt(ρ, i), pt(σ, i), pt(τ, i))
            for n in keys(r)
                a = out[n]
                ok &= (r[n] isa Real ? a[first(axes(a, 1)), i] : Tuple(a[:, i])) == r[n]
            end
        end
        return ok
    end
end

@testitem "meta-GGA array layer equals the point calls" setup = [MGGAFixtures, MGGAArrays] begin
    using OffsetArrays
    using .MGGAArrays: functionals, inputs, agrees, istoy
    for T in (Float64, Float32), polarized in (false, true), f in functionals(T), K in 0:(istoy(f) || f isa PureXC.TPSSExchange ? 3 : 2)
        x = inputs(T, 30; polarized, thresholds = !istoy(f))
        k = Val(K)
        out = xc_outputs(f, k, x...)
        @test xc_evaluate!(out, f, k, x...) === out
        @test agrees(out, f, k, x...)
        # Views of a larger buffer with a stride, inputs and outputs.
        sv(a) = view(ndims(a) == 2 ? hcat(a, a) : vcat(a, a), ntuple(d -> d == ndims(a) ? (1:2:60) : Colon(), ndims(a))...)
        xv = map(sv, x)
        outv = map(sv, xc_outputs(f, k, xv...))
        xc_evaluate!(outv, f, k, xv...)
        @test agrees(outv, f, k, xv...)
        # OffsetArrays: offset points, and an offset spin dimension.
        xo = map(a -> ndims(a) == 1 ? OffsetArray(a, 6) : OffsetArray(a, -1, 6), x)
        outo = map(a -> OffsetArray(a, 3, 6), xc_outputs(f, k, x...))
        xc_evaluate!(outo, f, k, xo...)
        @test all(n -> parent(outo[n]) == out[n], keys(out))
        @test axes(xc_outputs(f, k, xo...).e, 2) == axes(xo[1], ndims(xo[1]))
        # Reshaped views of vectors.
        rs(a) = reshape(view(vec(copy(a)), :), size(a))
        xr = map(rs, x)
        outr = map(rs, xc_outputs(f, k, x...))
        xc_evaluate!(outr, f, k, xr...)
        @test all(n -> outr[n] == out[n], keys(out))
        # Several blocks of points, the last one ragged.
        y = inputs(T, 209; polarized, thresholds = !istoy(f))
        @test agrees(xc_evaluate!(xc_outputs(f, k, y...), f, k, y...), f, k, y...)
    end
end

# The dense loop (`Array`s) and the checked loop (views of them) give the same outputs, bit for
# bit, at point counts that are not multiples of the vector width times the interleave count, and
# over several blocks of the raised-seed test.
@testitem "meta-GGA dense and checked loops agree" setup = [MGGAFixtures, MGGAArrays] begin
    using .MGGAArrays: functionals, inputs, istoy
    for T in (Float64, Float32), polarized in (false, true), f in functionals(T), K in 0:2, n in (1, 7, 63, 65, 16385)
        x = inputs(T, n; polarized, thresholds = !istoy(f))
        k = Val(K)
        dense = xc_evaluate!(xc_outputs(f, k, x...), f, k, x...)
        xv = map(a -> view(a, axes(a)...), x)
        checked = xc_evaluate!(xc_outputs(f, k, xv...), f, k, xv...)
        @test isequal(dense, checked)
    end
end

@testitem "meta-GGA array layer rejects mismatched τ and outputs over τ" setup = [MGGAFixtures, MGGAArrays] begin
    using .MGGAFixtures: ToyTau
    using .MGGAArrays: inputs
    f = ToyTau()
    ρ, σ, τ = inputs(Float64, 10; polarized = false)
    out = xc_outputs(f, Val(1), ρ, σ, τ)
    @test_throws "ρ and τ must have the same axes" xc_evaluate!(out, f, Val(1), ρ, σ, τ[1:9])
    @test_throws "must all be vectors" xc_evaluate!(out, f, Val(1), ρ, σ, reshape(repeat(τ, 2), 2, :))
    @test_throws "xc: an output shares memory" xc_evaluate!(merge(out, (; vtau = reshape(τ, 1, :))), f, Val(1), ρ, σ, τ)
    @test_throws "xc: an output shares memory" xc_evaluate!(merge(out, (; e = reshape(view(τ, :), 1, :))), f, Val(1), ρ, σ, τ)
    ρp, σp, τp = inputs(Float64, 10; polarized = true)
    outp = xc_outputs(f, Val(1), ρp, σp, τp)
    @test_throws DimensionMismatch xc_evaluate!(outp, f, Val(1), ρp, σp, τp[:, 1:9])
    @test_throws "a polarized τ has two rows" xc_evaluate!(outp, f, Val(1), ρp, σp, τp[1:1, :])
    @test_throws "must all be vectors" xc_evaluate!(outp, f, Val(1), ρp, σp, τ)
    @test_throws "xc: an output shares memory" xc_evaluate!(merge(outp, (; vrho = τp)), f, Val(1), ρp, σp, τp)
    @test_throws "xc: an output shares memory" xc_evaluate!(merge(outp, (; vtau = view(τp, :, :))), f, Val(1), ρp, σp, τp)
    # Disjoint rows of one matrix are not shared memory.
    buf = zeros(4, 10)
    @test xc_evaluate!(merge(outp, (; vrho = view(buf, 1:2, :), vtau = view(buf, 3:4, :))), f, Val(1), ρp, σp, τp) isa NamedTuple
end

# An invalid τ at a point throws the message of `xc_derivatives` for the first invalid point, from
# the dense loop and from the checked one.
@testitem "meta-GGA array layer throws the input error of the first invalid τ" setup = [MGGAFixtures, MGGAArrays] begin
    using .MGGAArrays: functionals, inputs, istoy
    for T in (Float64, Float32), f in functionals(T)
        ρ, σ, τ = inputs(T, 70; polarized = false, thresholds = !istoy(f))
        τ[66], τ[68] = T(-1), T(NaN)
        @test_throws "xc: τ = -1.0 is negative" xc_evaluate!(xc_outputs(f, Val(1), ρ, σ, τ), f, Val(1), ρ, σ, τ)
        @test_throws "xc: τ = -1.0 is negative" xc_evaluate!(xc_outputs(f, Val(1), ρ, σ, τ), f, Val(1), ρ, σ, view(τ, :))
        ρp, σp, τp = inputs(T, 70; polarized = true, thresholds = !istoy(f))
        τp[2, 66], τp[1, 68] = T(-Inf), T(-1)
        @test_throws "xc: τβ = -Inf is not finite" xc_evaluate!(xc_outputs(f, Val(1), ρp, σp, τp), f, Val(1), ρp, σp, τp)
        @test_throws "xc: τβ = -Inf is not finite" xc_evaluate!(xc_outputs(f, Val(1), ρp, σp, τp), f, Val(1), ρp, σp, view(τp, :, :))
    end
end

@testitem "meta-GGA array layer allocates nothing" tags = [:checks] setup = [MGGAFixtures, MGGAArrays] begin
    using StrictModeTest
    using .MGGAArrays: functionals, inputs, istoy
    # A function barrier, so that `@allocated` measures the call alone.
    allocated(out, f, k, x) = @allocated xc_evaluate!(out, f, k, x...)
    for T in (Float64, Float32), polarized in (false, true), f in functionals(T), wrap in (identity, a -> view(a, axes(a)...))
        ρ, σ, τ = map(wrap, inputs(T, 50; polarized, thresholds = !istoy(f)))
        out = xc_outputs(f, Val(2), ρ, σ, τ)
        xc_evaluate!(out, f, Val(2), ρ, σ, τ)
        @test allocated(out, f, Val(2), (ρ, σ, τ)) == 0
        # @test_noalloc throws a StrictViolation unless AllocCheck proves the call allocation-free.
        @test (@test_noalloc xc_evaluate!(out, f, Val(2), ρ, σ, τ)) === out
    end
    # Outputs that are views, OffsetArrays and reshapes, for one toy and one shipped meta-GGA.
    using OffsetArrays
    using .MGGAFixtures: ToyTau
    for T in (Float64, Float32), polarized in (false, true), f in (ToyTau(T), tpss_x(T))
        x = inputs(T, 50; polarized, thresholds = !istoy(f))
        for outwrap in (a -> view(a, axes(a)...), a -> OffsetArray(a, 0, 0), a -> reshape(view(vec(a), :), size(a)))
            out = map(outwrap, xc_outputs(f, Val(2), x...))
            xc_evaluate!(out, f, Val(2), x...)
            @test allocated(out, f, Val(2), x) == 0
            @test (@test_noalloc xc_evaluate!(out, f, Val(2), x[1], x[2], x[3])) === out
        end
    end
end

@testitem "meta-GGA XC family, arity and sum of its terms" setup = [MGGAFixtures, MGGAArrays] begin
    using .MGGAFixtures: ToyTau, ToyCoupled
    using .MGGAArrays: inputs, second
    xc = XC(((1, ToyTau()), (0.5, ToyCoupled())))
    @test family(xc) === :mgga
    @test family(XC(((1, xc), (1, ToyTau())))) === :mgga
    @test family(pbe()) === :gga && family(XC(((1, lda_x()),))) === :lda
    for mixed in (((1, ToyTau()), (1, lda_x())), ((1, pbe_x()), (1, ToyTau())), ((1, pbe()), (1, ToyTau())), ((1, xc), (1, lda_x())))
        @test_throws "xc: an XC of meta-GGA terms cannot hold an LDA or GGA term" XC(mixed)
    end
    x = (0.3, 0.02, 0.5)
    xp = ((0.2, 0.1), (0.01, 0.002, 0.005), (0.25, 0.15))
    @test_throws "xc: an XC of meta-GGA terms takes (ρ, σ, τ)" xc_derivatives(xc, Val(1), x[1], x[2])
    @test_throws "xc: an XC of meta-GGA terms takes (ρ, σ, τ)" xc_derivatives(xc, Val(1), xp[1])
    @test_throws "xc: an XC of meta-GGA terms takes (ρ, σ, τ)" energy_density(xc, x[1], x[2])
    @test_throws "xc: an XC with a GGA term takes ρ or (ρ, σ), not τ" xc_derivatives(pbe(), Val(1), x...)
    @test_throws "xc: an XC of LDA terms takes ρ alone" xc_derivatives(XC(((1, lda_x()),)), Val(1), x...)
    @test_throws "xc: τ = -1.0 is negative" xc_derivatives(xc, Val(1), x[1], x[2], -1.0)
    @test_throws "xc: τα = NaN is not finite" xc_derivatives(xc, Val(1), xp[1], xp[2], (NaN, 0.15))

    # The loop's input test of an XC agrees with `_check_inputs` on every invalid τ.
    throws(f, k, x...) =
    try
        PureXC._check_inputs(f, k, x...)
        false
    catch err
        err isa ArgumentError || rethrow()
        true
    end
    for T in (Float32, Float64)
        f = XC(((1, ToyTau(T)), (0.5, ToyCoupled(T))))
        tiny = T === Float64 ? -1.0e-300 : -nextfloat(0.0f0)
        ρ, σ = T(0.3), T(0.02)
        ρp, σp = (T(0.2), T(0.1)), (T(0.01), T(0.002), T(0.005))
        for bad in (tiny, T(-Inf), T(NaN)), y in ((ρ, σ, bad), (ρp, σp, (bad, T(0.15))), (ρp, σp, (T(0.25), bad)))
            @test throws(f, Val(2), y...)
            @test !PureXC._inputs_ok(f, Val(2), y...)
            @test PureXC._inputs_excess(f, Val(2), y...) > 0
        end
        for y in ((ρ, σ, T(0.5)), (ρp, σp, (T(0.25), T(0.15))))
            @test !throws(f, Val(2), y...)
            @test PureXC._inputs_ok(f, Val(2), y...)
            @test PureXC._inputs_excess(f, Val(2), y...) <= 0
        end
    end

    # An XC of two ToyTau equals its weighted terms, each evaluated in the evaluation type of the XC
    # and the sum rounded once to the result type. Exact: the XC forms the same operations, 1·a
    # and 0.5·b exact, one rounding of the sum, then one to T.
    for T in (Float64, Float32), polarized in (false, true), K in 0:2
        a, b = ToyTau(T), second(T)
        f = XC(((1, a), (0.5, b)))
        S = PureXC._evaluation_type(f, T, Val(K))
        ae, be = PureXC._functional_in(a, T, S), PureXC._functional_in(b, T, S)
        y = inputs(T, 20; polarized)
        out = xc_evaluate!(xc_outputs(f, Val(K), y...), f, Val(K), y...)
        oa = xc_evaluate!(xc_outputs(ae, Val(K), y...), ae, Val(K), y...)
        ob = xc_evaluate!(xc_outputs(be, Val(K), y...), be, Val(K), y...)
        @test all(n -> out[n] == T.(oa[n] .+ T(0.5) .* ob[n]), keys(out))
        p = map(v -> v isa AbstractVector ? v[7] : Tuple(v[:, 7]), y)
        @test energy_density(f, p...) == energy_density(a, p...) + T(0.5) * energy_density(b, p...)
    end
end

# The dense point loop of the toys and of an XC of them computes in vectors: at the host's full
# width on a vetted host (see CodeShape), and with no call left in the function. At polarized order
# 2 the loop of every toy and of the XC is scalar: the toys' series in the seven polarized variables
# has 36 coefficients, above PureTaylor's `_INLINE_MAX` of 21, so the extraction of its derivatives
# (`_derivatives`) stays a call. The item asserts that they are scalar, so that it fails when that
# changes and the exclusion goes. The exclusion covers these test-only toys alone. The IR comes
# from a child process at `--check-bounds=auto` without coverage (see "array loop vectorizes"); the
# toys are the body of `MGGAFixtures`, parsed from this file.
@testitem "meta-GGA dense loop vectorizes" setup = [CodeShape] begin
    using .CodeShape
    script = """
    using PureXC, InteractiveUtils
    iszero(Base.JLOptions().check_bounds) || error("the child process does not run with --check-bounds=auto")
    iszero(Base.JLOptions().code_coverage) || error("the child process runs with code coverage")
    src = Meta.parseall(read($(repr(@__FILE__)), String))
    isfixture(e) = e isa Expr && e.head === :macrocall && e.args[1] === Symbol("@testmodule") && e.args[3] === :MGGAFixtures
    M = Module(:MGGAFixtures)
    Core.eval(M, only(filter(isfixture, src.args)).args[4])
    for T in (Float64, Float32), (name, f) in (("ToyTau", M.ToyTau(T)), ("ToyCoupled", M.ToyCoupled(T)), ("XC", XC(((1, M.ToyTau(T)), (0.5, M.ToyCoupled(T)))))), polarized in (false, true), K in 0:2
        x = polarized ? (rand(T, 2, 64), rand(T, 3, 64), rand(T, 2, 64)) : (rand(T, 64), rand(T, 64), rand(T, 64))
        out = xc_outputs(f, Val(K), x...)
        R, _ = PureXC._loop_functional(f, Val(K), x...)
        io = IOBuffer()
        code_llvm(io, PureXC._evaluate_points!, Base.typesof(out, f, Val(K), x...); optimize = true, debuginfo = :none)
        println("CASE\\t", name, " ", polarized ? "polarized" : "restricted", " ", K, " ", T, "\\t", PureXC._evaluation_type(f, R, Val(K)))
        print(String(take!(io)))
    end
    println("CASE\\tend\\tend")
    """
    out = read(`$(Base.julia_cmd()) --color=no --check-bounds=auto --code-coverage=none --project=$(Base.active_project()) -e $script`, String)
    parts = split(out, r"^CASE\t"m)[2:end]
    cases = [(first(split(p, '\n'; limit = 2)), last(split(p, '\n'; limit = 2))) for p in parts[1:(end - 1)]]
    @test length(cases) == 2 * 3 * 6
    bits = CodeShape.vector_bits(CodeShape.isa_key())
    vetted = CodeShape.host_key() in CodeShape.VETTED
    for (head, ir) in cases
        key, evaltype = split(head, '\t')
        E = evaltype == "Float64" ? Float64 : Float32
        regions = CodeShape.vector_regions(ir)
        if occursin(" polarized 2 ", key)
            scalar = isempty(regions) && occursin(r"call [^@\n]*@j__derivatives_\d+", ir)
            scalar || println("meta-GGA dense loop at polarized order 2 no longer scalar: ", key)
            @test scalar
            continue
        end
        ok = any(>=(2), CodeShape.arithmetic_lanes(regions, E)) && (!vetted || CodeShape.vectorized_at(regions, E, bits)) &&
            !occursin(r"call [^@\n]*@j_", ir)
        ok || println("meta-GGA dense loop not vectorized: ", key)
        @test ok
    end
end

# The default-seed derivatives of a meta-GGA that no point loop evaluates at default seeds (the loop
# does so only for a functional that may raise a seed, and then only polarized) are its derivatives
# with no flag raised: the generic methods, through ToyTau and ToyCoupled at every order including
# the outlined ones above 3, and the polarized method of SCAN exchange.
@testitem "meta-GGA derivatives at the default seeds equal the derivatives" setup = [MGGAFixtures] begin
    using .MGGAFixtures: ToyTau, ToyCoupled
    for T in (Float64, Float32), f in (ToyTau(T), ToyCoupled(T), scan_x(T)), K in 0:(f isa PureXC.SCANExchange ? 2 : 4)
        for x in ((T(0.3), T(0.02), T(0.5)), ((T(0.2), T(0.1)), (T(0.01), T(0.002), T(0.005)), (T(0.25), T(0.15))))
            r, flag = PureXC._derivatives_default(f, Val(K), x...)
            @test !flag
            @test isequal(r, PureXC._derivatives_at(f, Val(K), x...))
        end
    end
end

# SCAN correlation at plain numbers, where its energy density takes the plain-number paths.
@testitem "scan_c energy density at plain numbers" begin
    using PureTaylor
    f = scan_c()
    for x in ((0.3, 0.02, 0.5), ((0.2, 0.1), (0.01, 0.002, 0.005), (0.25, 0.15)))
        @test energy_density(f, x...) ≈ xc_derivatives(f, Val(0), x...).e rtol = 1.0e-12
    end
    @test PureXC._energy_density(f, 0.3, 0.02, 0.5) ≈ energy_density(f, 0.3, 0.02, 0.5) rtol = 1.0e-12
    for x in (0.0, 1.0e-3, 0.5, 40.0)
        @test PureXC._scan_c_om14(x) ≈ value(PureXC._scan_c_om14(variable(Val(1), Val(1), Val(1), x))) rtol = 1.0e-14
    end
    # Rule 1 at a polarized point: the exact sum of the channels below the density threshold.
    thr = f.thresholds.density
    @test PureXC._cutoff(f, (thr / 4, thr / 4), (0.0, 0.0, 0.0), (0.0, 0.0))
    @test !PureXC._cutoff(f, (thr, thr), (0.0, 0.0, 0.0), (0.0, 0.0))
end
