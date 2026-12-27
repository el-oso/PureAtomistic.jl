@testitem "the input predicate agrees with the input checks" setup = [ArrayFixtures] begin
    using .ArrayFixtures
    using Random
    # Whether `_check_inputs` accepts the inputs, from whether it throws.
    function accepted(f, k, x...)
        try
            PureXC._check_inputs(f, k, x...)
        catch err
            err isa ArgumentError || rethrow()
            return false
        end
        return true
    end
    # Edge values of every condition: signs (−0.0, −1e-300), finiteness, the density thresholds
    # (1e-15, 1e-12) and limits (2^45, 2^95, 2^381, 2^731, 2^767 and the powers of two above them),
    # σ floors (1e-40, 1e-32), large reduced gradients and Float32 subnormals.
    ρs = (
        0.0, -0.0, -1.0e-300, 1.0e-300, 1.0e-16, 2.0e-15, 1.0e-12, 1.5e-12, 0.3, 1.0e3, 2.0^45, 2.0^46,
        2.0^95, 2.0^96, 2.0^381, 2.0^382, 2.0^731, 2.0^732, 2.0^767, 2.0^768, floatmax(Float64), Inf, -Inf, NaN,
    )
    σs = (
        0.0, -0.0, -1.0e-300, 1.0e-45, 1.0e-40, 1.0e-32, 1.0e-20, 0.01, 1.0, 1.0e10, 1.0e40, 1.0e300,
        floatmax(Float64), Inf, -Inf, NaN,
    )
    rng = Xoshiro(20261123)
    for T in (Float64, Float32), f in ArrayFixtures.functionals(T), K in (0, 1, 2, 3, 4)
        k = Val(K)
        conv(x) = convert(T, x)
        if ArrayFixtures.isgga(f)
            for ρ in ρs, σ in σs
                @test PureXC._inputs_ok(f, k, conv(ρ), conv(σ)) == accepted(f, k, conv(ρ), conv(σ))
            end
            for _ in 1:400
                ρ = conv.((rand(rng, ρs), rand(rng, ρs)))
                aa, bb = conv(rand(rng, σs)), conv(rand(rng, σs))
                # σαβ from the edge set, or at and just beyond ±√(σαα σββ).
                edge = sqrt(abs(aa)) * sqrt(abs(bb))
                ab = conv(rand(rng, (rand(rng, σs), -rand(rng, σs), edge, -edge, edge * (1 + 16 * eps(T)), -edge * (1 + 16 * eps(T)))))
                σ = (aa, ab, bb)
                @test PureXC._inputs_ok(f, k, ρ, σ) == accepted(f, k, ρ, σ)
            end
        else
            for ρ in ρs
                @test PureXC._inputs_ok(f, k, conv(ρ)) == accepted(f, k, conv(ρ))
            end
            for ρa in ρs, ρb in ρs
                ρ = (conv(ρa), conv(ρb))
                @test PureXC._inputs_ok(f, k, ρ) == accepted(f, k, ρ)
            end
        end
    end
end

# The input test of the dense loop (`_inputs_excess` and `_inputs_key`, merged by `_merged_test`) must

# imply `_inputs_ok` at every input (for an LDA: be equivalent to it, except at −0.0): checked

# at random densities over the whole exponent range of the type with σ components whose reduced

# gradients fall near every domain limit, and at edge values. It must also pass at ordinary inputs,

# so that the dense loop does not fall back to `_all_inputs_ok` there.

@testitem "the loop's input excess implies the input predicate" setup = [ArrayFixtures] begin
    using .ArrayFixtures
    using Random
    # The dense loop's test at one point, as the loop forms it (`_merged_test`).
    function pass(f, k, x...)
        e, key = PureXC._inputs_excess(f, k, x...), PureXC._inputs_key(f, k, x...)
        limits = PureXC._merged_limits(PureXC._merged_type(e, key), PureXC._inputs_key_limit(f, k, x...))
        return PureXC._merged_test(e, key, limits) <= limits[1]
    end
    rng = Xoshiro(20261205)
    for T in (Float64, Float32)
        emin, emax = exponent(floatmin(T)) - precision(T), exponent(floatmax(T))
        edges = T[0, -0.0, 1.0e-16, 2.0e-15, 1.0e-14, 1.0e-12, 1.5e-12, 1.0e-40, 1.0e-32, floatmax(T), Inf, -1, NaN]
        # A random mantissa in [1, 2), 1 or 2 − eps, times 2^e.
        num(e) = ldexp(rand(rng, (one(T), prevfloat(T(2)), one(T) + rand(rng, T))), clamp(e, emin, emax))
        # A density, mostly a random power of two of the type.
        density() = rand(rng) < 0.1 ? rand(rng, edges) : num(rand(rng, emin:emax))
        # A σ component whose reduced gradient σ/n^(p/3) at the density n lies near 2^d, with p 7 or 8 and
        # d over the range of the domain limits; or an edge value.
        component(n) = rand(rng) < 0.1 ? rand(rng, edges) : num(fld(rand(rng, 7:8) * exponent(isfinite(n) ? max(abs(n), floatmin(T)) : one(T)), 3) + rand(rng, -16:(emax + 8)))
        # `pbeint_x` tests σαβ at order 2 by `_sigma_ab_in_range`.
        for f in Iterators.flatten((ArrayFixtures.functionals(T), (math_functional(Val(:pbeint_x), T),))), K in (0, 1, 2, 3, 4)
            k = Val(K)
            bad = 0
            if !ArrayFixtures.isgga(f)
                # Equal, except that −0.0 is left to `_inputs_ok`.
                lda_bad(ρ) = pass(f, k, ρ...) != (PureXC._inputs_ok(f, k, ρ...) & !any(x -> x === -zero(T), Iterators.flatten(ρ)))
                for _ in 1:10_000
                    bad += lda_bad((density(),)) + lda_bad(((density(), density()),))
                end
                @test bad == 0
                continue
            end
            for _ in 1:10_000
                ρ = density()
                σ = component(ρ)
                bad += pass(f, k, ρ, σ) & !PureXC._inputs_ok(f, k, ρ, σ)
                ρ = (density(), density())
                aa, bb = component(ρ[1]), component(ρ[2])
                edge = sqrt(abs(aa)) * sqrt(abs(bb))
                ab = T(rand(rng, (component(ρ[1]), -component(ρ[2]), min(aa, bb), -min(aa, bb), edge, -edge, prevfloat(edge), nextfloat(edge), edge * (1 + 8 * eps(T)), edge * (1 + 16 * eps(T)))))
                σ = (aa, ab, bb)
                bad += pass(f, k, ρ, σ) & !PureXC._inputs_ok(f, k, ρ, σ)
            end
            @test bad == 0
            # The valid points of the array suite above the density thresholds.
            ρ0, σ0 = ArrayFixtures.inputs(T, 400; polarized = false)
            @test all(j -> pass(f, k, ρ0[j], σ0[j]), 4:400)
            ρ1, σ1 = ArrayFixtures.inputs(T, 400; polarized = true)
            @test all(j -> pass(f, k, (ρ1[1, j], ρ1[2, j]), (σ1[1, j], σ1[2, j], σ1[3, j])), 5:400)
            # σαβ at ±√σαα·√σββ, as a computed geometric mean gives it, down to a subnormal σαα in Float32.
            sure = map(1:1000) do _
                aa, bb = T(exp10(81 * rand(rng) - 44)), T(exp10(60 * rand(rng) - 30))
                edge = sqrt(aa) * sqrt(bb)
                PureXC._sigma_ab_sure(aa, edge, bb) & PureXC._sigma_ab_sure(aa, -edge, bb)
            end
            @test all(sure)
        end
    end
    # The same for the meta-GGAs whose reduced gradient has a limit, with τ over the exponent range and at the bound σ/(8n) of rule 4,
    # and for the sums that contain them.
    let
        function pass(f, k, x...)
            e, key = PureXC._inputs_excess(f, k, x...), PureXC._inputs_key(f, k, x...)
            return (e <= 0) & all(map(<=, key, PureXC._inputs_key_limit(f, k, x...)))
        end
        rng = Xoshiro(20261226)
        for T in (Float64, Float32)
            emin, emax = exponent(floatmin(T)) - precision(T), exponent(floatmax(T))
            edges = T[0, -0.0, 1.0e-16, 1.0e-12, 1.5e-12, 1.0e-40, floatmax(T), Inf, -1, NaN]
            num(e) = ldexp(rand(rng, (one(T), prevfloat(T(2)), one(T) + rand(rng, T))), clamp(e, emin, emax))
            number() = rand(rng) < 0.05 ? rand(rng, edges) : num(rand(rng, emin:emax))
            finite(n) = isfinite(n) ? max(abs(n), floatmin(T)) : one(T)
            # σ with s² near 2^d, d up to the largest limit, and τ far above or near σ/(8n).
            gradient(n) = rand(rng) < 0.05 ? rand(rng, edges) : num(fld(8 * exponent(finite(n)), 3) + rand(rng, -16:(emax + 8)))
            kinetic(n, σ) = rand(rng, Bool) ? number() : T(rand(rng, (0.5, 1, 2, 100))) * (σ / 8 / finite(n))
            for f in (tpss_x(T), tpss(T), scan_x(T), scan(T), m06l_x(T), m06l_c(T), m06l(T), m062x_x(T), m062x_c(T)), K in 0:4
                k = Val(K)
                bad, sure, valid = 0, 0, 0
                for _ in 1:4_000
                    n = number()
                    σ = gradient(n)
                    x = (n, σ, kinetic(n, σ))
                    bad += pass(f, k, x...) & !PureXC._inputs_ok(f, k, x...)
                    sure += pass(f, k, x...)
                    valid += PureXC._inputs_ok(f, k, x...)
                    a, b = number(), number()
                    aa, bb = gradient(a), gradient(b)
                    y = ((a, b), (aa, rand(rng, (-1, 1, 0)) * min(aa, bb), bb), (kinetic(a, aa), kinetic(b, bb)))
                    bad += pass(f, k, y...) & !PureXC._inputs_ok(f, k, y...)
                end
                @test iszero(bad)
                # The comparisons accept most valid points of this draw, so that the implication is not empty.
                @test 2 * sure > valid > 0
            end
        end
    end
end

# Where the loop's quick test fails at a valid point, `xc_evaluate!` applies the exact test to all points: the outputs are the same and the
# call takes up to five times as long, so only this shows it. The points are those of the oracle grid, from which the speed bench draws.
@testitem "the loop's quick input test passes at the valid points of the oracle grid" begin
    Base.include(@__MODULE__, joinpath(@__DIR__, "libxc", "grid.jl"))
    function quick(f, k, x...)
        e, key = PureXC._inputs_excess(f, k, x...), PureXC._inputs_key(f, k, x...)
        limits = PureXC._merged_limits(PureXC._merged_type(e, key), PureXC._inputs_key_limit(f, k, x...))
        return PureXC._merged_test(e, key, limits) <= limits[1]
    end
    for spin in (:restricted, :polarized), T in (Float64, Float32)
        grid(family) = [map(y -> T.(y), p) for p in grid_points(family, spin)]
        for (family, f) in ((:gga, pbe_c(T)), (:mgga, tpss_c(T)), (:gga, math_functional(Val(:pbeint_x), T))), K in 0:2
            k = Val(K)
            points = filter(p -> is_above(p, thresholds_of(f)) && PureXC._inputs_ok(f, k, p...), grid(family))
            @test length(points) > 100
            @test all(p -> quick(f, k, p...), points)
        end
        # The array call of a potential has a test of its own.
        @test all(p -> PureXC._potential_key(T, p...) <= PureXC._ubits(floatmax(T)), filter(p -> is_above(p, thresholds_of(pbe_c(T))), grid(:gga)))
    end
end

# Other number types: inputs that are not IEEE floats take the excess of `_inputs_ok` (−1 or 1) and

# keys zero with the limits typemax(UInt64); a functional whose domain type is not an IEEE float

# (BigFloat) is never sure of a reduced-gradient limit, so that `_inputs_ok` decides.

@testitem "the loop's input test of other number types" begin
    using PureXC
    P = PureXC
    for f in (pbe_x(), lyp_c(), lda_x())
        x = P.family(f) == :gga ? (big(1.0), big(0.5)) : (big(1.0),)
        bad = P.family(f) == :gga ? (big(-1.0), big(0.5)) : (big(-1.0),)
        @test P._inputs_excess(f, Val(1), x...) == -1
        @test P._inputs_excess(f, Val(1), bad...) == 1
        @test P._inputs_key(f, Val(1), x...) == (0, 0)
        @test P._inputs_key_limit(f, Val(1), x...) == (typemax(UInt64), typemax(UInt64))
    end
    for f in (pbe_x(BigFloat), pbe_c(BigFloat), lyp_c(BigFloat))
        @test P._inputs_ok(f, Val(1), 1.0, 0.5)
        @test P._inputs_excess(f, Val(1), 1.0, 0.5) > 0
    end
end

@testitem "array layer reports a predicate that disagrees with the checks" begin
    using PureXC
    # A functional whose predicate, and the input test of the dense loop, reject every point that its
    # checks accept.
    struct _Disagreeing <: PureXC.AbstractLDA{Float64}
        thresholds::PureXC.Thresholds{Float64}
    end
    PureXC._energy_density(::_Disagreeing, ρ) = ρ
    PureXC._cutoff(::_Disagreeing, ρ) = false
    PureXC._inputs_ok(::_Disagreeing, ::Val, ρ::Real) = false
    PureXC._inputs_excess(::_Disagreeing, ::Val, ρ::Float64) = Int32(1)
    f = _Disagreeing(PureXC.Thresholds{Float64}(1.0e-15, 0.0, eps(Float64)))
    ρ = [0.1, 0.2]
    @test_throws "xc: _inputs_ok rejects a point that _check_inputs accepts" xc_evaluate!(xc_outputs(f, Val(0), ρ), f, Val(0), ρ)
end


# The test inside the point loop accepts exactly the points `_check_inputs` accepts: the edge

# values of "the input predicate agrees with the input checks", each as the last point of an array

# of valid points (in the ragged last block of 70 points), make the call throw exactly where

# `_check_inputs` throws, with its error.

@testitem "the loop's input test agrees with the input checks" setup = [ArrayFixtures, InvalidFixtures] begin
    using .ArrayFixtures, .InvalidFixtures
    using Random
    ρs = (
        0.0, -0.0, -1.0e-300, 1.0e-300, 1.0e-16, 2.0e-15, 1.0e-12, 1.5e-12, 0.3, 1.0e3, 2.0^45, 2.0^46,
        2.0^95, 2.0^96, 2.0^381, 2.0^382, 2.0^767, 2.0^768, floatmax(Float64), Inf, -Inf, NaN,
    )
    σs = (
        0.0, -0.0, -1.0e-300, 1.0e-45, 1.0e-40, 1.0e-32, 1.0e-20, 0.01, 1.0, 1.0e10, 1.0e40, 1.0e300,
        floatmax(Float64), Inf, -Inf, NaN,
    )
    n = 70
    rng = Xoshiro(20261205)
    for T in (Float64, Float32), polarized in (false, true)
        ρ0, σ0 = ArrayFixtures.inputs(T, n; polarized)
        conv(x) = convert(T, x)
        points = if polarized
            map(1:300) do _
                aa, bb = conv(rand(rng, σs)), conv(rand(rng, σs))
                edge = sqrt(abs(aa)) * sqrt(abs(bb))
                ab = conv(rand(rng, (rand(rng, σs), -rand(rng, σs), edge, -edge, edge * (1 + 16 * eps(T)), -edge * (1 + 16 * eps(T)))))
                (conv.((rand(rng, ρs), rand(rng, ρs))), (aa, ab, bb))
            end
        else
            vec([(conv(ρ), conv(σ)) for ρ in ρs, σ in σs])
        end
        for (ρj, σj) in points
            ρ, σ = copy(ρ0), copy(σ0)
            polarized ? (ρ[:, n] .= ρj; σ[:, n] .= σj) : (ρ[n] = ρj; σ[n] = σj)
            for f in ArrayFixtures.loop_functionals(T), K in 0:3
                got, expected = InvalidFixtures.errors(f, Val(K), ρ, σ, :dense)
                @test got == expected
            end
        end
    end
end

# The input excess of every meta-GGA with a limit on the reduced gradient at one valid point and at one whose gradient is far above
# every limit, where the input predicate may still accept a point: the excess decides only that a point is valid.
@testitem "the input excess of the meta-GGAs at a valid and a steep point" begin
    using PureXC
    excess(f, k, x...) = PureXC._inputs_excess(f, k, x...)
    for T in (Float64, Float32), f in (tpss_x(T), scan_x(T), m062x_x(T), m062x_c(T)), k in (Val(0), Val(2))
        @test excess(f, k, T(0.3), T(0.02), T(0.1)) <= 0
        @test excess(f, k, (T(0.2), T(0.1)), (T(0.01), T(-0.002), T(0.003)), (T(0.1), T(0.05))) <= 0
        n, g = T(1.0e-3), floatmax(T) / 4
        @test excess(f, k, n, g, g) > 0
        @test excess(f, k, (n, n), (g, zero(T), g), (g, g)) > 0
    end
end

@testitem "the cube roots of constants are those of 256 bits rounded" begin
    using PureXC
    roots = (PureXC._cbrt_3pi2, PureXC._cbrt_6pi2, PureXC._cbrt_3_over_pi, PureXC._cbrt_6_over_pi, PureXC._cbrt_3_over_4pi, PureXC._cbrt_16)
    cubes = (3 * big(π)^2, 6 * big(π)^2, 3 / big(π), 6 / big(π), 3 / (4 * big(π)), big(16))
    for (root, cube) in zip(roots, cubes)
        @test root(BigFloat)^3 ≈ cube
        for T in (Float64, Float32)
            @test root(T) isa T
            @test abs(root(T) - root(BigFloat)) <= 2 * eps(root(T))
        end
    end
end
