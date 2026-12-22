@testmodule InvalidFixtures begin
    using PureXC
    using OffsetArrays

    isgga(f) = PureXC.family(f) == :gga
    pt(ρ::AbstractVector, i) = ρ[i]
    pt(ρ::AbstractMatrix, i) = Tuple(ρ[:, i])

    # The error a call throws, as (type, message), or `nothing` when it returns.
    function thrown(g)
        try
            g()
        catch err
            return (typeof(err), sprint(showerror, err))
        end
        return nothing
    end

    # The inputs of point j as the arguments of the point layer.
    point(f, ρ, σ, j) = isgga(f) ? (pt(ρ, j), pt(σ, j)) : (pt(ρ, j),)

    # The arrays of a call in three kinds: `Array`s (the dense loop), views and `OffsetArray`s (the
    # loop with checked loads; the point axis offset by 5).
    function wrap(kind, x)
        kind === :dense && return x
        kind === :view && return map(a -> view(a, axes(a)...), x)
        return map(a -> a isa AbstractVector ? OffsetArray(a, 5) : OffsetArray(a, 0, 5), x)
    end

    # The error of `xc_evaluate!` on the inputs (ρ, σ) as arrays of the given kind, and that of
    # `_check_inputs` at the points in order (the first point it rejects), or `nothing` for each.
    function errors(f, k, ρ, σ, kind)
        x = wrap(kind, isgga(f) ? (ρ, σ) : (ρ,))
        out = xc_outputs(f, k, x...)
        got = thrown(() -> xc_evaluate!(out, f, k, x...))
        expected = nothing
        for j in axes(ρ, ndims(ρ))
            expected = thrown(() -> PureXC._check_inputs(f, k, point(f, ρ, σ, j)...))
            isnothing(expected) || break
        end
        return got, expected
    end

    # Invalid values of one input component, for a type T: signs, finiteness, the density limits
    # (2^382 beyond n_max of the GGAs alone in Float64, 2^768 beyond that of every functional;
    # 2^46 and 2^96 in Float32) and a reduced gradient beyond the limits (σ of 1e300 or 1e36 at a
    # density near 1e-3).
    big_density(T) = T === Float32 ? (2.0f0^46, 2.0f0^96) : (2.0^382, 2.0^768)
    big_sigma(T) = T === Float32 ? 1.0f36 : 1.0e300

    # The cases of a spin case: (name, function that sets the bad value at point j of copies of ρ, σ).
    function cases(T, polarized)
        c = Pair{String, Function}[]
        for (name, v) in (("negative", T(-1)), ("NaN", T(NaN)), ("infinite", T(Inf)))
            if polarized
                push!(c, "ρα $name" => (ρ, σ, j) -> (ρ[1, j] = v))
                push!(c, "ρβ $name" => (ρ, σ, j) -> (ρ[2, j] = v))
                push!(c, "σαα $name" => (ρ, σ, j) -> (σ[1, j] = v))
                name == "negative" || push!(c, "σαβ $name" => (ρ, σ, j) -> (σ[2, j] = v))
                push!(c, "σββ $name" => (ρ, σ, j) -> (σ[3, j] = v))
            else
                push!(c, "ρ $name" => (ρ, σ, j) -> (ρ[j] = v))
                push!(c, "σ $name" => (ρ, σ, j) -> (σ[j] = v))
            end
        end
        for (i, n) in enumerate(big_density(T))
            push!(c, "density limit $i" => (ρ, σ, j) -> (polarized ? (ρ[:, j] .= n / 2) : (ρ[j] = n)))
        end
        push!(c, "reduced gradient limit" => (ρ, σ, j) -> (polarized ? (ρ[:, j] .= T(1.0e-3); σ[:, j] .= (big_sigma(T), 0, big_sigma(T))) : (ρ[j] = T(1.0e-3); σ[j] = big_sigma(T))))
        polarized && push!(c, "σαβ beyond its bound" => (ρ, σ, j) -> (σ[2, j] = 2 * sqrt(σ[1, j] * σ[3, j])))
        return c
    end
end

# Input arrays of element types other than the functional's, and ρ and σ of different types: the

# dense loop tests the keys of ρ and σ in the domain type of the call (Float64 for a Float64

# functional on Float32 or Float16 arrays). Every invalid case, as the last point of 70, throws the

# error of `_check_inputs`, restricted and polarized, orders 0 to 2, with `Array` and view inputs;

# valid inputs evaluate, and the dense loop's outputs equal (==) those of the loop with checked loads.

@testitem "the loop's input test on mixed input and functional types" setup = [ArrayFixtures, InvalidFixtures] begin
    using .ArrayFixtures, .InvalidFixtures
    n = 70
    # A second key limit below the first would pass every second key between them.
    @test_throws "below the first" PureXC._merged_limits(UInt64, (UInt64(10), UInt64(5)))
    types = ((Float32, Float32), (Float64, Float32), (Float32, Float64), (Float16, Float16), (Float16, Float32))
    for F in (Float64, Float32), (Tρ, Tσ) in types, polarized in (false, true)
        ρ0, _ = ArrayFixtures.inputs(Tρ, n; polarized)
        _, σ0 = ArrayFixtures.inputs(Tσ, n; polarized)
        for f in ArrayFixtures.loop_functionals(F), K in 0:2
            x = ArrayFixtures.isgga(f) ? (ρ0, σ0) : (ρ0,)
            out = xc_outputs(f, Val(K), x...)
            @test isnothing(InvalidFixtures.thrown(() -> xc_evaluate!(out, f, Val(K), x...)))
            xv = map(a -> view(a, axes(a)...), x)
            outv = xc_outputs(f, Val(K), xv...)
            xc_evaluate!(outv, f, Val(K), xv...)
            @test all(out[m] == outv[m] for m in keys(out))
        end
        for (name, set!) in InvalidFixtures.cases(Tσ, polarized)
            ρ, σ = copy(ρ0), copy(σ0)
            set!(ρ, σ, n)
            for f in ArrayFixtures.loop_functionals(F), K in 0:2, kind in (:dense, :view)
                got, expected = InvalidFixtures.errors(f, Val(K), ρ, σ, kind)
                @test got == expected
                startswith(name, "σ") && ArrayFixtures.isgga(f) && @test !isnothing(got)
            end
        end
    end
end

# The same on the oracle grid, in Float64 and rounded to Float32, at orders 0 to 2: every fifth point
# `_check_inputs` accepts, with the first and the last, evaluates together without an error, and each
# point it rejects, as the last of an array of accepted points, throws its error. The loop path does not
# depend on the kernel, so the whole grid is not needed.
@testitem "the loop's input test agrees with the input checks on the grid" tags = [:exhaustive] setup = [ArrayFixtures, InvalidFixtures, Order3Fixtures] begin
    using .ArrayFixtures, .InvalidFixtures, .Order3Fixtures
    columns(ps, i) = ps[1][i] isa Tuple ? reduce(hcat, [collect(p[i]) for p in ps]) : [p[i] for p in ps]
    for T in (Float64, Float32), spin in (:restricted, :polarized), f in ArrayFixtures.functionals(T)
        family = ArrayFixtures.isgga(f) ? :gga : :lda
        pts = Order3Fixtures.grid_points(family, spin)
        T === Float32 && (pts = map(Order3Fixtures.to_float32, pts))
        for K in 0:2
            ok = [isnothing(InvalidFixtures.thrown(() -> PureXC._check_inputs(f, Val(K), p...))) for p in pts]
            good = pts[ok]
            good = good[sort!(union(1:5:length(good), (1, length(good))))]
            x = ntuple(i -> columns(good, i), length(good[1]))
            out = xc_outputs(f, Val(K), x...)
            @test isnothing(InvalidFixtures.thrown(() -> xc_evaluate!(out, f, Val(K), x...)))
            head = good[1:min(end, 66)]
            for p in pts[.!ok]
                ps = [head; [p]]
                y = ntuple(i -> columns(ps, i), length(p))
                σ = length(y) == 2 ? y[2] : y[1]
                got, expected = InvalidFixtures.errors(f, Val(K), y[1], σ, :dense)
                @test got == expected
                @test !isnothing(got)
            end
        end
    end
end
