@testmodule ArrayFixtures begin
    using PureXC
    using Random

    # Every shipped functional: the point functionals and the composites pbe, b3lyp, b2plyp, dsd_pbep86
    # and mpw2plyp.
    functionals(T) = (
        lda_x(T), lda_c_pw(T), lda_c_pw_mod(T), lda_c_vwn(T), lda_c_vwn_rpa(T), lda_c_pz(T), pbe_x(T), pbe_c(T), b88_x(T), lyp_c(T), p86_c(T), mpw91_x(T), pbe(T), b3lyp(T), b2plyp(T), dsd_pbep86(T), mpw2plyp(T),
    )
    # One functional per code path of the point loop's input test: an LDA, a GGA with reduced-gradient
    # limits, and a sum of an LDA and a GGA term (the merged keys and limits of a sum). The domain code
    # of each shipped functional is checked per point by "the input predicate agrees with the input
    # checks" and "the loop's input excess implies the input predicate".
    loop_functionals(T) = (lda_x(T), lyp_c(T), XC(((1, lda_x(T)), (1, lyp_c(T)))))
    isgga(f) = PureXC.family(f) == :gga

    # n ≥ 4 points: restricted vectors, polarized matrices with σαβ inside its bound. Point 1 has
    # zero density, point 2 a nonzero density below every density threshold (1e-15, 1e-14 and 1e-12),
    # point 3 one between them (below that of pbe_c only); polarized, point 4 has an empty β
    # channel (ρβ = σαβ = σββ = 0). In Float32, the σ components of point 3 are 1e-30 and 5e-31
    # (σαβ), so that its reduced gradient lies inside the domain limit of b88_x at orders 1 and 2
    # (s² at most 2.8e14); with σ near 1 it is about 5e32.
    function inputs(T, n; polarized)
        rng = MersenneTwister(5)
        if polarized
            ρ = T.(0.01 .+ 2 .* rand(rng, 2, n))
            g = T.(0.05 .+ rand(rng, 3, n))
            g[2, :] .= T(0.5) .* sqrt.(g[1, :] .* g[3, :])
            ρ[:, 1] .= 0
            g[:, 1] .= 0
            ρ[:, 2] .= T(1.0e-16)
            ρ[:, 3] .= T(1.0e-13)
            T === Float32 && (g[:, 3] .= (1.0f-30, 5.0f-31, 1.0f-30))
            ρ[2, 4] = 0
            g[2:3, 4] .= 0
            return ρ, g
        end
        ρ = T.(0.01 .+ 2 .* rand(rng, n))
        σ = T.(0.05 .+ rand(rng, n))
        ρ[1] = 0
        σ[1] = 0
        ρ[2] = T(1.0e-16)
        ρ[3] = T(1.0e-13)
        T === Float32 && (σ[3] = 1.0f-30)
        return ρ, σ
    end

    pt(ρ::AbstractVector, i) = ρ[i]
    pt(ρ::AbstractMatrix, i) = Tuple(ρ[:, i])

    # The expected field values of point i, as a Tuple or a number.
    function reference(f, k, ρ, σ, i)
        isgga(f) ? xc_derivatives(f, k, pt(ρ, i), pt(σ, i)) : xc_derivatives(f, k, pt(ρ, i))
    end

    # Compare a filled output with the point calls, exactly.
    function agrees(out, f, k, ρ, σ, pts)
        ok = true
        for i in pts
            r = reference(f, k, ρ, σ, i)
            for n in keys(r)
                a = out[n]
                got = r[n] isa Real ? a[1, i] : Tuple(a[:, i])
                ok &= got == r[n]
            end
        end
        return ok
    end

    call(f, k, ρ, σ) = isgga(f) ? (f, k, ρ, σ) : (f, k, ρ)
end

@testitem "array layer equals the point calls" setup = [ArrayFixtures] begin
    using .ArrayFixtures
    for T in (Float64, Float32), polarized in (false, true), f in ArrayFixtures.functionals(T), K in 0:3
        ρ, σ = ArrayFixtures.inputs(T, 40; polarized)
        args = ArrayFixtures.call(f, Val(K), ρ, σ)
        out = xc_outputs(args...)
        @test xc_evaluate!(out, args...) === out
        @test ArrayFixtures.agrees(out, f, Val(K), ρ, σ, axes(ρ, ndims(ρ)))
    end
end

@testitem "array layer on OffsetArray and view inputs" setup = [ArrayFixtures] begin
    using .ArrayFixtures
    using OffsetArrays
    for polarized in (false, true), f in ArrayFixtures.functionals(Float64)
        ρ, σ = ArrayFixtures.inputs(Float64, 30; polarized)
        args = ArrayFixtures.call(f, Val(2), ρ, σ)
        base = xc_evaluate!(xc_outputs(args...), args...)
        # Offset points; the spin dimension is offset as well.
        ro = polarized ? OffsetArray(ρ, -1, 6) : OffsetArray(ρ, 6)
        so = polarized ? OffsetArray(σ, 4, 6) : OffsetArray(σ, 6)
        argso = ArrayFixtures.call(f, Val(2), ro, so)
        out = xc_outputs(argso...)
        xc_evaluate!(out, argso...)
        for n in keys(base)
            @test axes(out[n], 2) == axes(ro, ndims(ro))
            @test parent(out[n]) == base[n]
        end
        # Views of a larger buffer, with a stride.
        big = polarized ? hcat(ρ, ρ) : vcat(ρ, ρ)
        gig = polarized ? hcat(σ, σ) : vcat(σ, σ)
        rv = polarized ? view(big, :, 1:2:60) : view(big, 1:2:60)
        sv = polarized ? view(gig, :, 1:2:60) : view(gig, 1:2:60)
        argsv = ArrayFixtures.call(f, Val(2), rv, sv)
        outv = xc_evaluate!(xc_outputs(argsv...), argsv...)
        argsc = ArrayFixtures.call(f, Val(2), collect(rv), collect(sv))
        copy_out = xc_evaluate!(xc_outputs(argsc...), argsc...)
        for n in keys(base)
            @test outv[n] == copy_out[n]
        end
    end
end

# The inputs are checked inside the point loop, and the call throws after it: the outputs are then
# unspecified, and the docstring says so.
@testitem "xc_evaluate! documents unspecified outputs after a throw" begin
    using PureXC
    doc = string(@doc xc_evaluate!)
    @test occursin("the contents of the output arrays are then unspecified", doc)
end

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

# For every shipped functional and composite, every invalid input throws the error of
# `_check_inputs` at the first invalid point, at orders 0 to 2, Float64 and Float32, restricted and
# polarized, with the invalid point first, in the middle, and in the ragged last block of the loop
# (209 points: blocks of 64, the last of 17), and with `Array`, view and `OffsetArray` inputs.
@testitem "array layer throws the input error of the first invalid point" setup = [ArrayFixtures, InvalidFixtures] begin
    using .ArrayFixtures, .InvalidFixtures
    n = 209
    @test PureXC._block_shift(n) == 6
    invalid = Dict{String, Int}()
    for T in (Float64, Float32), polarized in (false, true)
        ρ0, σ0 = ArrayFixtures.inputs(T, n; polarized)
        for (name, set!) in InvalidFixtures.cases(T, polarized), j in (1, 105, 200, n)
            ρ, σ = copy(ρ0), copy(σ0)
            set!(ρ, σ, j)
            for f in ArrayFixtures.loop_functionals(T), K in 0:2, kind in (:dense, :view, :offset)
                got, expected = InvalidFixtures.errors(f, Val(K), ρ, σ, kind)
                @test got == expected
                isnothing(expected) || (invalid[name] = get(invalid, name, 0) + 1)
            end
        end
    end
    # Every case is invalid for some functional.
    for T in (Float64, Float32), polarized in (false, true), (name, _) in InvalidFixtures.cases(T, polarized)
        @test get(invalid, name, 0) > 0
    end
    # Two invalid points: the error names the first.
    for T in (Float64, Float32), polarized in (false, true), f in ArrayFixtures.loop_functionals(T), kind in (:dense, :view)
        ρ, σ = ArrayFixtures.inputs(T, n; polarized)
        polarized ? (ρ[1, 150] = T(NaN); ρ[2, 30] = -1) : (ρ[150] = T(NaN); ρ[30] = -1)
        got, expected = InvalidFixtures.errors(f, Val(1), ρ, σ, kind)
        @test got == expected
        @test occursin("negative", expected[2])
    end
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

# Point axes near the top of `Int`: the blocks of the loop with checked loads and of its raised-point
# pass end at the last point without overflowing, so that every point is evaluated and an invalid one
# throws. For b88_x the last point raises a seed at order 1 (y above 2^639), in the last block.
@testitem "array layer on OffsetArrays near the top of Int" setup = [ArrayFixtures] begin
    using .ArrayFixtures
    using OffsetArrays
    for offset in (2^62, typemax(Int) - 100, typemax(Int) - 70), f in (lda_x(), b88_x(), pbe_c(), pbe()), K in 0:2
        ρ0, σ0 = ArrayFixtures.inputs(Float64, 70; polarized = false)
        if f isa PureXC.B88Exchange && K == 1
            ρ0[70], σ0[70] = 1.0, 1.0e206
            @test PureXC._seeds_raised(f, Val(1), ρ0[70], σ0[70])
        end
        x = ArrayFixtures.isgga(f) ? (ρ0, σ0) : (ρ0,)
        xo = map(a -> OffsetArray(a, offset), x)
        ref = xc_outputs(f, Val(K), x...)
        xc_evaluate!(ref, f, Val(K), x...)
        out = xc_outputs(f, Val(K), xo...)
        foreach(a -> fill!(a, 7), values(out))
        xc_evaluate!(out, f, Val(K), xo...)
        @test all(parent(out[m]) == ref[m] for m in keys(out))
        ρb = copy(xo[1])
        ρb[offset + 3] = -1
        @test_throws "xc: ρ = -1.0 is negative" xc_evaluate!(out, f, Val(K), ρb, Base.tail(xo)...)
    end
end

# The same on the whole oracle grid, in Float64 and rounded to Float32, at orders 0 to 3: the
# points `_check_inputs` accepts evaluate together without an error, and each point it rejects,
# as the last of an array of accepted points, throws its error.
@testitem "the loop's input test agrees with the input checks on the whole grid" tags = [:exhaustive] setup = [ArrayFixtures, InvalidFixtures, Order3Fixtures] begin
    using .ArrayFixtures, .InvalidFixtures, .Order3Fixtures
    columns(ps, i) = ps[1][i] isa Tuple ? reduce(hcat, [collect(p[i]) for p in ps]) : [p[i] for p in ps]
    for T in (Float64, Float32), spin in (:restricted, :polarized), f in ArrayFixtures.functionals(T)
        family = ArrayFixtures.isgga(f) ? :gga : :lda
        pts = Order3Fixtures.grid_points(family, spin)
        T === Float32 && (pts = map(Order3Fixtures.to_float32, pts))
        for K in 0:3
            ok = [isnothing(InvalidFixtures.thrown(() -> PureXC._check_inputs(f, Val(K), p...))) for p in pts]
            good = pts[ok]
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

# Valid inputs over several blocks of the loop and a ragged last block (209 points), restricted
# and polarized, as `Array`s and as views: the outputs equal the point calls (==).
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

@testitem "array layer rejects mismatched axes" setup = [ArrayFixtures] begin
    using .ArrayFixtures
    f = pbe_x()
    ρ, σ = ArrayFixtures.inputs(Float64, 10; polarized = false)
    out = xc_outputs(f, Val(1), ρ, σ)
    @test_throws DimensionMismatch xc_evaluate!(out, f, Val(1), ρ, σ[1:9])
    @test_throws DimensionMismatch xc_evaluate!(map(a -> a[:, 1:9], out), f, Val(1), ρ, σ)
    @test_throws "must both be vectors" xc_evaluate!(out, f, Val(1), ρ, reshape(repeat(σ, 3), 3, :))
    ρp, σp = ArrayFixtures.inputs(Float64, 10; polarized = true)
    outp = xc_outputs(f, Val(1), ρp, σp)
    @test_throws DimensionMismatch xc_evaluate!(outp, f, Val(1), ρp, σp[:, 1:9])
    @test_throws "two rows" xc_evaluate!(outp, f, Val(1), ρp[1:1, :], σp)
    @test_throws "three rows" xc_evaluate!(outp, f, Val(1), ρp, σp[1:2, :])
    @test_throws "rows, the field has" xc_evaluate!(merge(outp, (; vrho = outp.vrho[1:1, :])), f, Val(1), ρp, σp)
    @test_throws "which differ" xc_evaluate!((; e = out.e), f, Val(1), ρ, σ)
end

# A Float32 pbe above its `_float32_max_order` evaluates its terms in Float64, each the default
# functional of its type (`PureXC._functional_in`), and rounds their sum once; it equals that
# rounding, not the sum of the Float32 terms.
@testitem "pbe equals the sum of its terms" setup = [ArrayFixtures] begin
    using .ArrayFixtures
    for T in (Float64, Float32), polarized in (false, true), K in 0:3
        f = pbe(T)
        S = PureXC._evaluation_type(f, T, Val(K))
        x, c = PureXC._functional_in(pbe_x(T), T, S), PureXC._functional_in(pbe_c(T), T, S)
        ρ, σ = ArrayFixtures.inputs(T, 20; polarized)
        out = xc_evaluate!(xc_outputs(f, Val(K), ρ, σ), f, Val(K), ρ, σ)
        ox = xc_evaluate!(xc_outputs(x, Val(K), ρ, σ), x, Val(K), ρ, σ)
        oc = xc_evaluate!(xc_outputs(c, Val(K), ρ, σ), c, Val(K), ρ, σ)
        for n in keys(out)
            @test out[n] == T.(ox[n] + oc[n])
        end
        i = 7
        pρ = polarized ? Tuple(ρ[:, i]) : ρ[i]
        pσ = polarized ? Tuple(σ[:, i]) : σ[i]
        @test energy_density(f, pρ, pσ) == energy_density(pbe_x(T), pρ, pσ) + energy_density(pbe_c(T), pρ, pσ)
    end
    # Weights scale the terms.
    f = XC(((2, pbe_x()), (0.5, pbe_c())))
    @test xc_derivatives(f, Val(1), 0.3, 0.02).vrho == 2 * xc_derivatives(pbe_x(), Val(1), 0.3, 0.02).vrho + 0.5 * xc_derivatives(pbe_c(), Val(1), 0.3, 0.02).vrho
    @test PureXC.family(f) == :gga && PureXC.kind(f) == :exchange_correlation
    # A sum of an LDA and a GGA is a GGA. Oracle: the two terms, the LDA at ρ alone. Bound (b):
    # 2·eps(Float64) relative to |w₁·r₁| + |w₂·r₂|, c = 1 and m = 2 terms (one rounding of the sum,
    # the weights 1 exact); a σ field is pbe_c's alone.
    m = XC(((1, lda_x()), (1, pbe_c())))
    @test PureXC.family(m) === :gga
    for (ρ, σ) in ((0.3, 0.02), ((0.3, 0.1), (0.02, 0.005, 0.01))), K in 0:3
        r = xc_derivatives(m, Val(K), ρ, σ)
        l, c = xc_derivatives(lda_x(), Val(K), ρ), xc_derivatives(pbe_c(), Val(K), ρ, σ)
        for n in keys(r)
            a = n in keys(l) ? l[n] : zero.(c[n])
            @test all(abs.(big.(r[n]) .- (big.(a) .+ big.(c[n]))) .<= 2 * eps(Float64) .* (abs.(big.(a)) .+ abs.(big.(c[n]))))
        end
    end
    @test_throws "at least one term" XC(())
    @test_throws "xc: ρ" xc_derivatives(pbe(), Val(1), -1.0, 0.1)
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

# The terms are summed in their evaluation type and each output is rounded once. pbe(Float32) at
# order 4 is evaluated in Float64 (above `_float32_max_order`); at (1f-10, 8.247848f-32) the terms
# of v4rho3sigma round to +Inf32 (pbe_x) and -Inf32 (pbe_c), while their sum is -5.96e36. Oracle:
# the default pbe in BigFloat (256 bits) with the Float32 thresholds, `PureXC._widened`, the function
# pbe(Float32) evaluates at order 4. Bound (c): eps(Float32) relative, measured 0.15 eps(Float32). Every other output is finite, or the infinity of the sign of its
# exact value where that exceeds floatmax(Float32).
@testitem "pbe(Float32) sums its terms before rounding" begin
    ρ, σ = 1.0f-10, 8.247848f-32
    r = xc_derivatives(pbe(Float32), Val(4), ρ, σ)
    @test xc_derivatives(pbe_x(Float32), Val(4), ρ, σ).v4rho3sigma == Inf32
    @test xc_derivatives(pbe_c(Float32), Val(4), ρ, σ).v4rho3sigma == -Inf32
    b = setprecision(BigFloat, 256) do
        PureXC._xc_derivatives_unchecked(PureXC._widened(pbe(Float32), BigFloat), Val(4), big(ρ), big(σ))
    end
    @test isfinite(r.v4rho3sigma)
    @test abs(big(r.v4rho3sigma) - b.v4rho3sigma) <= eps(Float32) * abs(b.v4rho3sigma)
    for n in keys(r)
        g, w = getfield(r, n), getfield(b, n)
        @test abs(w) <= floatmax(Float32) ? isfinite(g) : (isinf(g) && sign(g) == sign(w))
    end
end

# pbe(Float32) above its `_float32_max_order`, 0, evaluates pbe_x and pbe_c in Float64 and rounds
# each output once. Called alone at order 3, pbe_x(Float32) is evaluated in Float32 and
# pbe_c(Float32) in Float64 and rounded once (their `_float32_max_order`, 3 and 1); at the entries
# `order3_entries` counts the Float32 sum of the two is NaN, or an infinity where the exact value fits:
# on the Libxc oracle grid (`test/libxc/grid.jl`) in Float32, 823 entries (restricted) and 8986
# (polarized). Oracle: the default pbe in BigFloat (256 bits) with the Float32 thresholds,
# `PureXC._widened(pbe(Float32), BigFloat)`, the function pbe(Float32) evaluates above order 0. Bound: every such
# entry of pbe(Float32) is consistent, and within eps(Float32) relative after floatmin(Float32)
# absolute (one rounding is eps(Float32)/2); measured 0.47 (restricted) and 0.41 (polarized).
@testmodule Order3Fixtures begin
    using PureXC
    include(joinpath(pkgdir(PureXC), "test", "libxc", "grid.jl"))

    components(x) = x isa Tuple ? x : (x,)
    to_float32(p) = map(x -> x isa Tuple ? map(Float32, x) : Float32(x), p)
    to_big(p) = map(x -> x isa Tuple ? map(big, x) : big(x), p)

    # An output g is consistent with its exact value w when it is finite and w fits in Float32, or
    # is the infinity of the sign of w where |w| exceeds floatmax(Float32).
    consistent(g, w) = isfinite(g) ? abs(w) <= floatmax(Float32) : (isinf(g) && abs(w) > floatmax(Float32) && sign(g) == sign(w))

    # Over the Float32 grid points `pts` accepted at order 3, the entries at which the Float32 sum
    # of the outputs of pbe_x(Float32) and pbe_c(Float32), each called alone, is not consistent with the
    # exact value of pbe(Float32). Returns their number, the number of those entries at which
    # pbe(Float32) is not consistent, and the largest error of pbe(Float32) there,
    # max(|g − w| − floatmin(Float32), 0)/(eps(Float32)·|w|), over its finite entries.
    function order3_entries(pts)
        f, fx, fc = pbe(Float32), pbe_x(Float32), pbe_c(Float32)
        fb = PureXC._widened(f, BigFloat)
        n, bad, worst = 0, 0, 0.0
        for q in pts
            PureXC._inputs_ok(f, Val(3), q...) || continue
            r, rx, rc = xc_derivatives(f, Val(3), q...), xc_derivatives(fx, Val(3), q...), xc_derivatives(fc, Val(3), q...)
            b = setprecision(BigFloat, 256) do
                PureXC._xc_derivatives_unchecked(fb, Val(3), to_big(q)...)
            end
            for name in keys(r)
                g, gx, gc, w = map(components ∘ Base.Fix2(getfield, name), (r, rx, rc, b))
                for i in eachindex(w, g, gx, gc)
                    consistent(gx[i] + gc[i], w[i]) && continue
                    n += 1
                    consistent(g[i], w[i]) || (bad += 1)
                    isfinite(g[i]) || continue
                    d = max(abs(big(g[i]) - w[i]) - big(floatmin(Float32)), 0)
                    worst = max(worst, Float64(d / (big(eps(Float32)) * abs(w[i]))))
                end
            end
        end
        return (; n, bad, worst)
    end
end

# Every fourth grid point: 209 entries (restricted) and 2252 (polarized).
@testitem "pbe(Float32) at order 3 sums its terms in Float64" setup = [Order3Fixtures] begin
    using .Order3Fixtures
    for (spin, count) in ((:restricted, 209), (:polarized, 2252))
        pts = map(Order3Fixtures.to_float32, Order3Fixtures.grid_points(:gga, spin))[begin:4:end]
        r = Order3Fixtures.order3_entries(pts)
        @test r.n == count
        @test r.bad == 0
        @test r.worst <= 1
    end
end

@testitem "pbe(Float32) at order 3 on the whole grid" tags = [:exhaustive] setup = [Order3Fixtures] begin
    using .Order3Fixtures
    for (spin, count) in ((:restricted, 823), (:polarized, 8986))
        r = Order3Fixtures.order3_entries(map(Order3Fixtures.to_float32, Order3Fixtures.grid_points(:gga, spin)))
        @test r.n == count
        @test r.bad == 0
        @test r.worst <= 1
    end
end

@testitem "zk divides by the density" begin
    @test zk(-0.5, 2.0) == -0.25
    @test zk(-0.5, 0.0) == 0.0
    @test zk(-0.5, (1.0, 1.0)) == -0.25
    @test zk(1.0f0, 0.0f0) isa Float32
end

@testitem "array layer allocates nothing" tags = [:checks] setup = [ArrayFixtures] begin
    using .ArrayFixtures
    using StrictModeTest
    for T in (Float64, Float32), polarized in (false, true), f in ArrayFixtures.functionals(T)
        ρ, σ = ArrayFixtures.inputs(T, 50; polarized)
        k = Val(1)
        args = ArrayFixtures.call(f, k, ρ, σ)
        out = xc_outputs(args...)
        xc_evaluate!(out, args...)
        # @test_noalloc throws a StrictViolation unless AllocCheck proves the call allocation-free.
        if ArrayFixtures.isgga(f)
            @test (@test_noalloc xc_evaluate!(out, f, k, ρ, σ)) === out
        else
            @test (@test_noalloc xc_evaluate!(out, f, k, ρ)) === out
        end
    end
    # The dense point loop that `xc_evaluate!` calls.
    f = pbe_x()
    ρ, σ = ArrayFixtures.inputs(Float64, 50; polarized = false)
    out = xc_outputs(f, Val(1), ρ, σ)
    PureXC._evaluate_points!(out, f, Val(1), ρ, σ)
    @test_noalloc PureXC._evaluate_points!(out, f, Val(1), ρ, σ)
end

# Outputs that are not `Matrix`es take the checked point loop: views, `OffsetArray`s (with offset
# inputs, since the point axes must match) and reshaped views of a vector.
@testitem "array layer allocates nothing on view, OffsetArray and reshape outputs" tags = [:checks] setup = [ArrayFixtures] begin
    using .ArrayFixtures
    using OffsetArrays
    using StrictModeTest
    # A function barrier, so that `@allocated` measures the call alone.
    allocated(out, args) = @allocated xc_evaluate!(out, args...)
    function wrapped(kind, out, args)
        kind === :view && return map(a -> view(a, :, :), out), args
        kind === :reshape && return map(a -> reshape(view(vec(copy(a)), :), size(a)), out), args
        x = map(a -> OffsetArray(a, ntuple(_ -> 3, ndims(a))...), args[3:end])
        return map(a -> OffsetArray(a, 3, 3), out), (args[1], args[2], x...)
    end
    for T in (Float64, Float32), polarized in (false, true), f in ArrayFixtures.functionals(T), K in (0, 2)
        ρ, σ = ArrayFixtures.inputs(T, 6; polarized)
        dense = ArrayFixtures.call(f, Val(K), ρ, σ)
        for kind in (:view, :offset, :reshape)
            out, args = wrapped(kind, xc_outputs(dense...), dense)
            @test xc_evaluate!(out, args...) === out
            @test allocated(out, args) == 0
            # @test_noalloc throws a StrictViolation unless AllocCheck proves the call allocation-free.
            if ArrayFixtures.isgga(f)
                @test (@test_noalloc xc_evaluate!(out, f, Val(K), args[3], args[4])) === out
            else
                @test (@test_noalloc xc_evaluate!(out, f, Val(K), args[3])) === out
            end
        end
    end
end

@testitem "array loop vectorizes" begin
    # The IR comes from a child process started with `--check-bounds=auto` and `--code-coverage=none`,
    # the settings of a normal session: the suite runs under `--check-bounds=yes`, which keeps every
    # bounds check, and under coverage a counter update in the loop body; either prevents the
    # vectorization this item checks.
    script = """
    using PureXC, InteractiveUtils
    Base.JLOptions().check_bounds == 0 || error("the child process does not run with --check-bounds=auto")
    Base.JLOptions().code_coverage == 0 || error("the child process runs with code coverage")
    ρ, σ = rand(64) .+ 0.1, rand(64)
    ρp, σp = rand(2, 64) .+ 0.1, rand(3, 64)
    # The point loops of xc_evaluate!: the dense loop of `Array`s, restricted and polarized, and the
    # loop with checked loads that other arrays (here a view) take, for pbe_x at order 1; the dense
    # restricted loop at order 2 of lda_c_pw, pbe_x and pbe_c; and the dense polarized loop at order 2
    # of pbe_x, b88_x and mpw91_x.
    for (loop, f, k, x) in (
            (PureXC._evaluate_points!, pbe_x(), Val(1), (ρ, σ)), (PureXC._evaluate_points!, pbe_x(), Val(1), (ρp, σp)),
            (PureXC._evaluate_points_checked!, pbe_x(), Val(1), (view(ρ, :), σ)),
            (PureXC._evaluate_points!, lda_c_pw(), Val(2), (ρ,)), (PureXC._evaluate_points!, pbe_x(), Val(2), (ρ, σ)),
            (PureXC._evaluate_points!, pbe_c(), Val(2), (ρ, σ)), (PureXC._evaluate_points!, pbe_x(), Val(2), (ρp, σp)),
            (PureXC._evaluate_points!, b88_x(), Val(2), (ρp, σp)), (PureXC._evaluate_points!, mpw91_x(), Val(2), (ρp, σp)),
        )
        out = xc_outputs(f, k, x...)
        code_llvm(stdout, loop, typeof.((out, f, k, x...)); optimize = true, debuginfo = :none)
        println("END OF LOOP")
    end
    """
    out = read(`$(Base.julia_cmd()) --color=no --check-bounds=auto --code-coverage=none --project=$(Base.active_project()) -e $script`, String)
    irs = split(out, "END OF LOOP")[1:9]
    # `vector.body` is the block the loop vectorizer emits; a vector of doubles (`<2 x double>` on
    # 128-bit SIMD, `<4 x double>` on AVX2) alone also appears when only the SLP vectorizer has
    # combined scalar operations. At order 2 the Taylor operations of
    # PureTaylor must be inlined (`_INLINE_MAX`): a call to a Julia function in the loop keeps it
    # scalar. mpw91_x (the last loop) tests its points for another form inside the loop: the one call
    # in its function is to `_any_raised`, which runs after the loop, and only where the loop has
    # reported such a point.
    for (i, ir) in enumerate(irs)
        @test occursin("vector.body", ir)
        @test occursin(r"<\d+ x double>", ir)
        calls = [m.match for m in eachmatch(r"call [^@\n]*@j_[^(\s]*", ir)]
        @test i == length(irs) ? all(c -> occursin(r"@j__any_raised_\d+$", c), calls) : isempty(calls)
    end
end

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
        for f in ArrayFixtures.functionals(T), K in (0, 1, 2, 3, 4)
            k = Val(K)
            bad = 0
            if !ArrayFixtures.isgga(f)
                # Equal, except that −0.0 is left to `_inputs_ok`.
                lda_bad(ρ) = pass(f, k, ρ...) != (PureXC._inputs_ok(f, k, ρ...) & !any(x -> x === -zero(T), Iterators.flatten(ρ)))
                for _ in 1:100_000
                    bad += lda_bad((density(),)) + lda_bad(((density(), density()),))
                end
                @test bad == 0
                continue
            end
            for _ in 1:100_000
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
            # σαβ at ±√σαα·√σββ, as a computed geometric mean gives it.
            sure = map(1:1000) do _
                aa, bb = T(exp10(60 * rand(rng) - 30)), T(exp10(60 * rand(rng) - 30))
                edge = sqrt(aa) * sqrt(bb)
                PureXC._sigma_ab_sure(aa, edge, bb) & PureXC._sigma_ab_sure(aa, -edge, bb)
            end
            @test all(sure)
        end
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

@testitem "array layer rejects outputs that share memory" setup = [ArrayFixtures] begin
    using .ArrayFixtures
    msg = "xc: an output shares memory with an input or another output"
    n = 64
    # Two Arrays over one buffer at different offsets: ρ is its first n numbers and vrho the n numbers
    # from n ÷ 2 on. Every number is 42.0, a valid density and the sentinel of the outputs.
    for f in (lda_x(), pbe_x())
        buf = fill(42.0, 2n)
        σ = fill(0.5, n)
        e = fill(42.0, 1, n)
        GC.@preserve buf begin
            ρ = unsafe_wrap(Array, pointer(buf), n)
            vrho = unsafe_wrap(Array, pointer(buf, n ÷ 2 + 1), (1, n))
            args = ArrayFixtures.call(f, Val(1), ρ, σ)
            out = merge(xc_outputs(args...), (; e, vrho))
            map(a -> fill!(a, 42.0), out)
            @test_throws msg xc_evaluate!(out, args...)
            @test all(a -> all(==(42.0), a), out)
            @test all(==(42.0), buf)
            # Two outputs over the buffer at different offsets, the input apart.
            ρs = fill(0.3, n)
            args = ArrayFixtures.call(f, Val(1), ρs, σ)
            e2 = unsafe_wrap(Array, pointer(buf, 3), (1, n))
            out = merge(xc_outputs(args...), (; e = e2, vrho))
            map(a -> fill!(a, 42.0), out)
            @test_throws msg xc_evaluate!(out, args...)
            @test all(a -> all(==(42.0), a), out)
        end
    end
    for f in (lda_x(), pbe_c(), pbe()), polarized in (false, true)
        ρ, σ = ArrayFixtures.inputs(Float64, 12; polarized)
        args = ArrayFixtures.call(f, Val(1), ρ, σ)
        out = map(a -> fill!(a, 42.0), xc_outputs(args...))
        # An output that is an input (polarized) or shares its memory through `reshape` (restricted).
        same = merge(out, (; vrho = polarized ? ρ : reshape(ρ, 1, :)))
        ρ0 = copy(ρ)
        @test_throws msg xc_evaluate!(same, args...)
        @test ρ == ρ0
        @test all(a -> all(==(42.0), a), out)
        # Two outputs that are one array, and two overlapping views of one matrix.
        twice = merge(out, (; e = polarized ? view(out.vrho, 1:1, :) : out.vrho))
        @test_throws msg xc_evaluate!(twice, args...)
        if polarized
            M = fill(42.0, 3, 12)
            views = merge(out, (; e = view(M, 2:2, :), vrho = view(M, 1:2, :)))
            @test_throws msg xc_evaluate!(views, args...)
            @test all(==(42.0), M)
        end
        @test all(a -> all(==(42.0), a), out)
    end
end

@testitem "array layer rejects outputs that share memory through wrappers" begin
    using OffsetArrays
    msg = "xc: an output shares memory with an input or another output"
    n = 64
    # Every number is 42.0, a valid input and the sentinel of the outputs: a rejected call leaves
    # every input and output all 42.0.
    function rejects(out, f, x...)
        map(a -> fill!(a, 42.0), out)
        @test_throws msg xc_evaluate!(out, f, Val(1), x...)
        @test all(a -> all(==(42.0), a), out)
        @test all(a -> all(==(42.0), a), x)
        return nothing
    end
    f = lda_x()
    buf = fill(42.0, 2n)
    GC.@preserve buf begin
        vrho = unsafe_wrap(Array, pointer(buf, n ÷ 2 + 1), (1, n))
        # A reshape of a view of the buffer as ρ.
        ρ = reshape(view(reshape(buf, n, 2), :, 1:1), n)
        rejects(merge(xc_outputs(f, Val(1), ρ), (; vrho)), f, ρ)
        # OffsetArrays of Arrays over the buffer as ρ and vrho.
        ρo = OffsetArray(unsafe_wrap(Array, pointer(buf), n), 0)
        rejects(merge(xc_outputs(f, Val(1), ρo), (; vrho = OffsetArray(vrho, 0, 0))), f, ρo)
        # A Memory over the buffer as ρ, and a reshape of one as vrho.
        mem = unsafe_wrap(Memory{Float64}, pointer(buf), n)
        rejects(merge(xc_outputs(f, Val(1), fill(1.0, n)), (; vrho)), f, mem)
        vm = reshape(unsafe_wrap(Memory{Float64}, pointer(buf, n ÷ 2 + 1), n), 1, n)
        rejects(merge(xc_outputs(f, Val(1), fill(1.0, n)), (; vrho = vm)), f, unsafe_wrap(Array, pointer(buf), n))
        @test all(==(42.0), buf)
    end
    # A reinterpretation of complex numbers as ρ.
    cbuf = fill(complex(42.0, 42.0), n)
    GC.@preserve cbuf begin
        ρc = reinterpret(Float64, view(cbuf, 1:(n ÷ 2)))
        vc = unsafe_wrap(Array, Ptr{Float64}(pointer(cbuf)) + 8 * (n ÷ 2), (1, n))
        rejects(merge(xc_outputs(f, Val(1), fill(1.0, n)), (; vrho = vc)), f, ρc)
        @test all(==(complex(42.0, 42.0)), cbuf)
    end
    # Rows of a PermutedDimsArray over a view with repeated indices: row 2 is A[1:n] (or A[2:n+1]),
    # as row 1 is, so index sets of P prove nothing.
    for shift in (0, 1)
        A = fill(42.0, n + 1)
        P = PermutedDimsArray(reshape(view(A, vcat(1:n, (1 + shift):(n + shift))), n, 2), (2, 1))
        rejects(merge(xc_outputs(f, Val(1), fill(1.0, n)), (; vrho = view(P, 2:2, :))), f, view(P, 1, :))
        rejects(merge(xc_outputs(f, Val(1), fill(1.0, n)), (; e = view(P, 1:1, :), vrho = view(P, 2:2, :))), f, fill(42.0, n))
        @test all(==(42.0), A)
    end
    # Rows of a reshape of a view with repeated indices.
    x = fill(42.0, 2)
    Pa = reshape(view(x, [1, 1, 2, 2]), 2, 2)
    rejects((; e = view(Pa, 1:1, :), vrho = view(Pa, 2:2, :)), f, fill(42.0, 2))
    @test all(==(42.0), x)
    # Polarized: an OffsetArray vsigma over σ at an offset, and a transposed vrho over ρ at an offset.
    fc = pbe_c()
    sbuf = fill(42.0, 6n)
    ρbuf = fill(42.0, 4n)
    GC.@preserve sbuf ρbuf begin
        σw = unsafe_wrap(Array, pointer(sbuf), (3, n))
        ρw = unsafe_wrap(Array, pointer(ρbuf), (2, n))
        vs = OffsetArray(unsafe_wrap(Array, pointer(sbuf, 3 * (n ÷ 2) + 1), (3, n)), 0, 0)
        rejects(merge(xc_outputs(fc, Val(1), ρw, σw), (; vsigma = vs)), fc, ρw, σw)
        vr = transpose(unsafe_wrap(Array, pointer(ρbuf, 3), (n, 2)))
        rejects(merge(xc_outputs(fc, Val(1), ρw, σw), (; vrho = vr)), fc, ρw, σw)
        @test all(==(42.0), sbuf) && all(==(42.0), ρbuf)
    end
    # Wrappers over disjoint parts of one buffer pass when their roots do not intersect.
    buf = fill(42.0, 2n)
    GC.@preserve buf begin
        ρo = OffsetArray(unsafe_wrap(Array, pointer(buf), n), 0)
        out = merge(xc_outputs(f, Val(1), ρo), (; vrho = transpose(unsafe_wrap(Array, pointer(buf, n + 1), n))))
        xc_evaluate!(out, f, Val(1), ρo)
        ref = xc_evaluate!(xc_outputs(f, Val(1), fill(42.0, n)), f, Val(1), fill(42.0, n))
        @test collect(out.vrho) == ref.vrho && collect(out.e) == ref.e
        @test all(==(42.0), view(buf, 1:n))
    end
end


@testitem "array layer accepts disjoint views of one array as outputs" setup = [ArrayFixtures] begin
    using .ArrayFixtures
    using OffsetArrays
    n = 20
    for f in (lda_x(), pbe_x(), pbe_c(), pbe()), polarized in (false, true)
        ρ, σ = ArrayFixtures.inputs(Float64, n; polarized)
        args = ArrayFixtures.call(f, Val(1), ρ, σ)
        ref = xc_evaluate!(xc_outputs(args...), args...)
        rows = map(a -> size(a, 1), values(ref))
        starts = cumsum((1, rows...))
        # Each field a different block of rows of one matrix.
        R = fill(NaN, sum(rows), n)
        outr = NamedTuple{keys(ref)}(ntuple(i -> view(R, starts[i]:(starts[i + 1] - 1), :), length(rows)))
        xc_evaluate!(outr, args...)
        @test all(m -> outr[m] == ref[m], keys(ref))
        # Each field a different block of columns of one matrix.
        C = fill(NaN, maximum(rows), length(rows) * n)
        outc = NamedTuple{keys(ref)}(ntuple(i -> view(C, 1:rows[i], ((i - 1) * n + 1):(i * n)), length(rows)))
        xc_evaluate!(outc, args...)
        @test all(m -> outc[m] == ref[m], keys(ref))
    end
    # A restricted input that is row 1 of a matrix and an output that is row 2.
    f = lda_x()
    ρ, _ = ArrayFixtures.inputs(Float64, n; polarized = false)
    B = vcat(ρ', fill(NaN, 1, n))
    ref = xc_evaluate!(xc_outputs(f, Val(0), ρ), f, Val(0), ρ)
    out = (; e = view(B, 2:2, :))
    xc_evaluate!(out, f, Val(0), view(B, 1, :))
    @test out.e == ref.e
    # An OffsetArray input with its OffsetArray outputs, and a view input of a buffer.
    ro = OffsetArray(ρ, 6)
    outo = xc_evaluate!(xc_outputs(f, Val(1), ro), f, Val(1), ro)
    @test parent(outo.vrho) == xc_evaluate!(xc_outputs(f, Val(1), ρ), f, Val(1), ρ).vrho
    big = vcat(ρ, ρ)
    rv = view(big, 1:2:(2n))
    @test xc_evaluate!(xc_outputs(f, Val(1), rv), f, Val(1), rv).vrho == xc_evaluate!(xc_outputs(f, Val(1), collect(rv)), f, Val(1), collect(rv)).vrho
end

@testitem "overlap test of views and Arrays" begin
    using PureXC: _overlaps
    using OffsetArrays
    n = 16
    buf = zeros(2n)
    A = rand(4, n)
    # Views of one parent: exact for integers and ranges, in every dimension.
    @test !_overlaps(view(A, 1:2, :), view(A, 3:4, :))
    @test _overlaps(view(A, 1:2, :), view(A, 2:3, :))
    @test !_overlaps(view(A, 1:2:4, :), view(A, 2:2:4, :))
    @test !_overlaps(view(A, 1, :), view(A, 2:4, :))
    @test !_overlaps(view(A, :, 1:4), view(A, :, n:-1:5))
    @test _overlaps(view(A, :, 1:4), view(A, :, n:-1:4))
    # Another index type counts as intersecting in its dimension; different numbers of indices count
    # as overlapping.
    @test _overlaps(view(A, [1, 2], :), view(A, [3, 4], :))
    @test !_overlaps(view(A, [1, 2], 1:2), view(A, [3, 4], 3:4))
    @test _overlaps(view(A, 1:2:8), view(A, 2:2:4, 1:2))
    # An empty array shares memory with nothing.
    @test !_overlaps(A, view(A, 1:0, :))
    GC.@preserve buf begin
        P = unsafe_wrap(Array, pointer(buf), n)
        Q = unsafe_wrap(Array, pointer(buf, n ÷ 2 + 1), n)
        @test _overlaps(P, Q) && _overlaps(Q, P)
        @test !_overlaps(P, unsafe_wrap(Array, pointer(buf, n + 1), n))
        # Views of different parents: disjoint address spans, else the parents.
        @test !_overlaps(view(P, 1:4), view(Q, (n - 3):n))
        @test !_overlaps(view(P, 1:2:7), Q)
        @test _overlaps(view(P, n:-1:1), Q)
        @test _overlaps(view(P, n:-1:(n - 1)), view(Q, (n ÷ 2 - 1):(n ÷ 2)))
        @test _overlaps(view(P, (n ÷ 2 + 1):2:n), view(Q, 2:2:n))
    end
    @test !_overlaps(view(A, 1:2, :), rand(2, n))
    @test _overlaps(view(A, 1:2, :), A)
    # Index sets of a parent that is not an Array prove nothing: rows 1 and 2 of Pa are both x.
    x = rand(2)
    Pa = reshape(view(x, [1, 1, 2, 2]), 2, 2)
    @test _overlaps(view(Pa, 1:1, :), view(Pa, 2:2, :))
    # Wrappers of disjoint parts of one Array count as overlapping.
    @test _overlaps(view(A, 1:1, :), reshape(view(A, 2, :), 1, n))
    @test _overlaps(OffsetArray(view(A, 1:1, :), 0, 0), view(A, 2:2, :))
    # Roots without a known address range are tested by their Base.dataids.
    @test !_overlaps(1:n, A)
    # Index sets out of bounds of the parent prove nothing: row 3 of a 2-row matrix is row 1 shifted
    # by one column.
    B = rand(2, 2n)
    @test _overlaps(view(B, 1, 1:n), Base.unsafe_view(B, 3:3, 1:n))
    @test !_overlaps(view(B, 1, 1:n), view(B, 2:2, 1:n))
    # A range of step zero selects its first value.
    z = StepRangeLen(1, 0, n)
    @test !_overlaps(view(B, 1:1, z), view(B, 2:2, 1:n))
    @test _overlaps(view(B, 1:1, z), view(B, 1:1, 1:1))
    @test !_overlaps(view(B, 1:1, z), view(B, 1:1, 2:n))
end

@testitem "array layer rejects overlap through array types without an Array root" begin
    using SparseArrays
    using PureXC: _overlaps
    msg = "xc: an output shares memory with an input or another output"
    n = 16
    f = lda_x()
    ref = xc_evaluate!(xc_outputs(f, Val(1), fill(42.0, n)), f, Val(1), fill(42.0, n))
    # Every number is 42.0, a valid input and the sentinel of the outputs.
    function rejects(out, x...)
        map(a -> fill!(a, 42.0), out)
        @test_throws msg xc_evaluate!(out, f, Val(1), x...)
        @test all(a -> all(==(42.0), a), out)
        @test all(a -> all(==(42.0), a), x)
        return nothing
    end
    # isbits arrays over raw pointers: one with `pointer` and `strides` (no `Base.elsize`), a matrix
    # type with all three, one with `Base.dataids` alone, and one with none of them.
    struct PtrVec <: AbstractVector{Float64}
        p::Ptr{Float64}
        n::Int
    end
    Base.size(a::PtrVec) = (a.n,)
    Base.getindex(a::PtrVec, i::Int) = unsafe_load(a.p, i)
    Base.setindex!(a::PtrVec, v, i::Int) = unsafe_store!(a.p, v, i)
    Base.pointer(a::PtrVec) = a.p
    Base.strides(::PtrVec) = (1,)
    struct PtrMat <: DenseMatrix{Float64}
        p::Ptr{Float64}
        sz::NTuple{2, Int}
    end
    Base.size(a::PtrMat) = a.sz
    Base.getindex(a::PtrMat, i::Int, j::Int) = unsafe_load(a.p, i + (j - 1) * a.sz[1])
    Base.setindex!(a::PtrMat, v, i::Int, j::Int) = unsafe_store!(a.p, v, i + (j - 1) * a.sz[1])
    Base.unsafe_convert(::Type{Ptr{Float64}}, a::PtrMat) = a.p
    Base.elsize(::Type{PtrMat}) = sizeof(Float64)
    struct IdVec <: AbstractVector{Float64}
        p::Ptr{Float64}
        n::Int
    end
    Base.size(a::IdVec) = (a.n,)
    Base.getindex(a::IdVec, i::Int) = unsafe_load(a.p, i)
    Base.setindex!(a::IdVec, v, i::Int) = unsafe_store!(a.p, v, i)
    Base.dataids(a::IdVec) = (UInt(a.p),)
    struct BareVec <: AbstractVector{Float64}
        p::Ptr{Float64}
        n::Int
    end
    Base.size(a::BareVec) = (a.n,)
    Base.getindex(a::BareVec, i::Int) = unsafe_load(a.p, i)
    Base.setindex!(a::BareVec, v, i::Int) = unsafe_store!(a.p, v, i)
    buf = fill(42.0, 3n)
    GC.@preserve buf begin
        vrho = unsafe_wrap(Array, pointer(buf, n ÷ 2 + 1), (1, n))
        out1 = merge(xc_outputs(f, Val(1), fill(1.0, n)), (; vrho))
        # Address ranges from `pointer` and `strides`, at an offset.
        rejects(out1, PtrVec(pointer(buf), n))
        rejects(merge(xc_outputs(f, Val(1), fill(1.0, n)), (; vrho = PtrMat(pointer(buf, 3), (1, n)))), unsafe_wrap(Array, pointer(buf), n))
        rejects(merge(xc_outputs(f, Val(1), fill(1.0, n)), (; e = PtrMat(pointer(buf), (1, n)), vrho = PtrMat(pointer(buf, 2), (1, n)))), fill(42.0, n))
        # Base.dataids of an isbits root, compared directly: IdVec at the start of the buffer names
        # the buffer's memory, as the Array does.
        rejects(merge(xc_outputs(f, Val(1), fill(1.0, n)), (; vrho = view(reshape(buf, 1, :), :, 1:n))), IdVec(pointer(buf), n))
        # Pointer types apart from the outputs are accepted.
        far = fill(42.0, n)
        GC.@preserve far begin
            out = xc_outputs(f, Val(1), far)
            xc_evaluate!(out, f, Val(1), PtrVec(pointer(far), n))
            @test out == ref
            out = merge(xc_outputs(f, Val(1), far), (; vrho = PtrMat(pointer(buf, 2n + 1), (1, n))))
            xc_evaluate!(out, f, Val(1), far)
            @test collect(out.vrho) == ref.vrho
        end
        # Limits: dataids name an identity, not an address range, and a type that exposes neither
        # its memory nor dataids is its own identity.
        @test !_overlaps(IdVec(pointer(buf), n), vrho)
        @test !_overlaps(BareVec(pointer(buf), n), vrho)
        @test all(==(42.0), view(buf, 1:2n))
    end
    # Wrappers that define Base.dataids and no parent.
    struct Wrap <: AbstractVector{Float64}
        data::Vector{Float64}
    end
    Base.size(a::Wrap) = size(a.data)
    Base.getindex(a::Wrap, i::Int) = a.data[i]
    Base.setindex!(a::Wrap, v, i::Int) = (a.data[i] = v)
    Base.dataids(a::Wrap) = Base.dataids(a.data)
    struct WrapM <: AbstractMatrix{Float64}
        data::Matrix{Float64}
    end
    Base.size(a::WrapM) = size(a.data)
    Base.getindex(a::WrapM, i::Int, j::Int) = a.data[i, j]
    Base.setindex!(a::WrapM, v, i::Int, j::Int) = (a.data[i, j] = v)
    Base.dataids(a::WrapM) = Base.dataids(a.data)
    x = fill(42.0, n)
    rejects(merge(xc_outputs(f, Val(1), x), (; vrho = reshape(x, 1, n))), Wrap(x))
    rejects(merge(xc_outputs(f, Val(1), x), (; e = WrapM(reshape(x, 1, n)))), x)
    o = fill(42.0, 1, n)
    rejects((; e = WrapM(o), vrho = o), fill(42.0, n))
    # SparseArrays defines Base.dataids of a SparseVector: its index and value arrays.
    s = sparsevec(collect(1:n), fill(42.0, n))
    rejects(merge(xc_outputs(f, Val(1), x), (; e = reshape(nonzeros(s), 1, n))), s)
    # A matrix whose `parent` is not an array: the check stops at the matrix, which answers by its
    # own Base.dataids. Without a dataids method that is its objectid, and the overlap with the
    # memory it holds goes undetected, as the docstring states; with one, it is rejected.
    struct Box
        v::Vector{Float64}
    end
    Base.parent(b::Box) = b
    struct BoxMat{D} <: AbstractMatrix{Float64}
        b::Box
    end
    Base.size(w::BoxMat) = (1, length(w.b.v))
    Base.getindex(w::BoxMat, i::Int, j::Int) = w.b.v[j]
    Base.setindex!(w::BoxMat, v, i::Int, j::Int) = (w.b.v[j] = v)
    Base.parent(w::BoxMat) = w.b
    Base.dataids(w::BoxMat{true}) = Base.dataids(w.b.v)
    docs = Base.Docs.meta(PureXC)[Base.Docs.Binding(PureXC, :xc_evaluate!)].docs
    doc = replace(join(only(values(docs)).text), r"\s+" => " ")
    @test occursin("the last `AbstractArray` of the chain when a `parent` returns something that is not an `AbstractArray`", doc)
    @test occursin("(a `parent` that returns something other than an `AbstractArray` counts as none)", doc)
    y = fill(42.0, n)
    # A lazy input is a root with no address range; it is compared by Base.dataids.
    r = StepRangeLen(42.0, 0.0, n)
    @test isnothing(PureXC._extent(PureXC._root(r)))
    @test xc_evaluate!(xc_outputs(f, Val(1), r), f, Val(1), r) == ref
    @test PureXC._root(BoxMat{false}(Box(y))) isa BoxMat{false}
    @test !_overlaps(BoxMat{false}(Box(y)), y)
    rejects((; e = BoxMat{true}(Box(y)), vrho = fill(42.0, 1, n)), y)
    # A `parent` that returns an object with no `parent` method ends the chain at the matrix for
    # all three walkers: none calls `parent` on the object (which would throw a MethodError).
    struct Box2
        v::Vector{Float64}
    end
    struct Box2Mat <: AbstractMatrix{Float64}
        b::Box2
    end
    Base.size(w::Box2Mat) = (1, length(w.b.v))
    Base.getindex(w::Box2Mat, i::Int, j::Int) = w.b.v[j]
    Base.setindex!(w::Box2Mat, v, i::Int, j::Int) = (w.b.v[j] = v)
    Base.parent(w::Box2Mat) = w.b
    @test !hasmethod(parent, Tuple{Box2})
    w = Box2Mat(Box2(fill(42.0, n)))
    @test PureXC._root(w) === w
    @test PureXC._views_in_bounds(w)
    @test PureXC._injective(w)
    out = merge(xc_outputs(f, Val(1), y), (; e = w))
    xc_evaluate!(out, f, Val(1), y)
    @test w == ref.e
    @test out.vrho == ref.vrho
end

@testitem "array layer rejects views that leave their parent or overlap themselves" begin
    msg = "xc: an output shares memory with an input or another output"
    n = 16
    f = lda_x()
    ref = xc_evaluate!(xc_outputs(f, Val(1), fill(42.0, n)), f, Val(1), fill(42.0, n))
    function rejects(out, x...)
        map(a -> fill!(a, 42.0), out)
        @test_throws msg xc_evaluate!(out, f, Val(1), x...)
        @test all(a -> all(==(42.0), a), out)
        @test all(a -> all(==(42.0), a), x)
        return nothing
    end
    # An unchecked view out of bounds: row 3 of a 2-row matrix lies on row 1, one column on.
    A = fill(42.0, 2, 2n)
    # With bounds checks forced, any access to it outside the call throws a BoundsError.
    @test_throws "xc: an array view lies outside its parent" xc_evaluate!((; e = Base.unsafe_view(A, 3:3, 1:n), vrho = fill(42.0, 1, n)), f, Val(1), view(A, 1, 1:n))
    @test all(==(42.0), A)
    # Outputs whose points share an address: a column index of step zero (on the input's row and
    # on another), a repeated column index, and a view of such a view.
    z = StepRangeLen(1, 0, n)
    rejects(merge(xc_outputs(f, Val(1), fill(1.0, n)), (; vrho = view(A, 1:1, z))), view(A, 1, 1:n))
    rejects(merge(xc_outputs(f, Val(1), fill(1.0, n)), (; vrho = view(A, 2:2, z))), view(A, 1, 1:n))
    rejects(merge(xc_outputs(f, Val(1), fill(1.0, n)), (; e = view(A, 2:2, [1:(n - 1); 1]))), fill(42.0, n))
    rejects(merge(xc_outputs(f, Val(1), fill(1.0, n)), (; e = view(view(A, 2:2, [1:(n - 1); 1]), :, 1:n))), fill(42.0, n))
    @test all(==(42.0), A)
    # A view that stores an index which is neither an integer nor an array (the SubArray
    # constructor keeps a Float64, which `setindex!` on the view refuses) counts as overlapping
    # itself.
    P = fill(42.0, 3, 1, n)
    vf = SubArray(P, (2.0, 1:1, 1:n))
    @test parentindices(vf)[1] === 2.0
    @test_throws msg xc_evaluate!(merge(xc_outputs(f, Val(1), fill(1.0, n)), (; e = vf)), f, Val(1), fill(42.0, n))
    @test all(==(42.0), P)
    # An input with a column index of step zero reads one point n times; an output on another row
    # is apart from it.
    x = fill(42.0, n)
    B = vcat(x', fill(NaN, 1, n))
    out = merge(xc_outputs(f, Val(1), x), (; vrho = view(B, 2:2, 1:n)))
    xc_evaluate!(out, f, Val(1), view(B, 1, z))
    @test out == ref
    # Distinct vector indices are accepted.
    C = fill(NaN, 2, n)
    out = merge(xc_outputs(f, Val(1), x), (; vrho = view(C, 2:2, reverse(1:n) |> collect)))
    xc_evaluate!(out, f, Val(1), x)
    @test out == ref
end
@testitem "array layer rejects views out of bounds of their parent" begin
    using OffsetArrays
    msg = "xc: an array view lies outside its parent"
    n = 16
    f = lda_x()
    # One Memory holds two Arrays: A on its first n elements and B on the next n. Indices n+1:2n of
    # A, unchecked, are the elements of B. All numbers are 42.0, a valid input and the sentinel.
    M = fill!(Memory{Float64}(undef, 2n), 42.0)
    A = Base.wrap(Array, memoryref(M, 1), (n,))
    B = Base.wrap(Array, memoryref(M, n + 1), (1, n))
    function rejects(out, x...)
        @test_throws msg xc_evaluate!(out, f, Val(1), x...)
        @test all(==(42.0), M)
        return nothing
    end
    # Not read by the test outside the call: with bounds checks forced, such a read throws.
    unsafe_in = Base.unsafe_view(A, (n + 1):(2n))
    out = merge(xc_outputs(f, Val(1), A), (; vrho = B))
    # An input view out of bounds, directly, under a wrapper, and under an in-bounds view.
    rejects(out, unsafe_in)
    rejects(out, OffsetArray(unsafe_in, 0))
    rejects(out, view(unsafe_in, 1:n))
    rejects(merge(xc_outputs(f, Val(1), A), (; vrho = reshape(view(B, 1, :), 1, n))), reshape(unsafe_in, n))
    # An output view out of bounds, directly and under a wrapper; the input is in bounds.
    unsafe_out = Base.unsafe_view(reshape(A, 1, n), 1:1, (n + 1):(2n))
    rejects(merge(xc_outputs(f, Val(1), A), (; vrho = unsafe_out)), view(B, 1, :))
    rejects(merge(xc_outputs(f, Val(1), A), (; e = OffsetArray(unsafe_out, 0, 0))), fill(42.0, n))
    # In-bounds views of the same arrays are accepted.
    out = xc_outputs(f, Val(1), A)
    ref = xc_evaluate!(xc_outputs(f, Val(1), A), f, Val(1), fill(42.0, n))
    xc_evaluate!(merge(out, (; vrho = B)), f, Val(1), view(A, 1:n))
    @test B == ref.vrho
end

@testitem "array layer rejects outputs whose root repeats an address by a zero stride" begin
    using PureXC: _self_overlaps
    msg = "xc: an output shares memory with an input or another output"
    n = 16
    f = lda_x()
    ref = xc_evaluate!(xc_outputs(f, Val(1), fill(42.0, n)), f, Val(1), fill(42.0, n))
    # A matrix over a raw pointer with the strides it is given.
    struct StridedPtr <: AbstractMatrix{Float64}
        p::Ptr{Float64}
        sz::NTuple{2, Int}
        st::NTuple{2, Int}
    end
    Base.size(a::StridedPtr) = a.sz
    Base.strides(a::StridedPtr) = a.st
    Base.pointer(a::StridedPtr) = a.p
    Base.elsize(::Type{StridedPtr}) = sizeof(Float64)
    Base.getindex(a::StridedPtr, i::Int, j::Int) = unsafe_load(a.p, 1 + (i - 1) * a.st[1] + (j - 1) * a.st[2])
    Base.setindex!(a::StridedPtr, v, i::Int, j::Int) = unsafe_store!(a.p, v, 1 + (i - 1) * a.st[1] + (j - 1) * a.st[2])
    buf = fill(42.0, n)
    x = fill(42.0, n)
    GC.@preserve buf begin
        # Every point of e at one address.
        out = merge(xc_outputs(f, Val(1), x), (; e = StridedPtr(pointer(buf), (1, n), (1, 0))))
        @test_throws msg xc_evaluate!(out, f, Val(1), x)
        @test all(==(42.0), buf) && all(==(42.0), x)
        # A zero stride in a dimension of length 1 repeats no address.
        @test !_self_overlaps(StridedPtr(pointer(buf), (1, n), (0, 1)))
        @test _self_overlaps(StridedPtr(pointer(buf), (2, n), (0, 1)))
        out = merge(xc_outputs(f, Val(1), x), (; vrho = StridedPtr(pointer(buf), (1, n), (0, 1))))
        xc_evaluate!(out, f, Val(1), x)
        @test buf == vec(ref.vrho)
    end
end

@testitem "plain disjoint Arrays take the dense point loop" setup = [ArrayFixtures] begin
    using .ArrayFixtures
    # The dense method of `_evaluate_points!` has no other branch, so plain Arrays that pass the
    # overlap check run the dense loop; a view runs the checked loop.
    for f in ArrayFixtures.functionals(Float64), polarized in (false, true)
        ρ, σ = ArrayFixtures.inputs(Float64, 12; polarized)
        args = ArrayFixtures.call(f, Val(1), ρ, σ)
        out = xc_outputs(args...)
        @test isnothing(PureXC._check_no_overlap(values(out), args[3:end]))
        dense = which(PureXC._evaluate_points!, typeof.((out, args...)))
        vargs = (args[1], args[2], view(args[3], axes(args[3])...), args[4:end]...)
        checked = which(PureXC._evaluate_points!, typeof.((out, vargs...)))
        generic = which(PureXC._evaluate_points!, Tuple{NamedTuple, Any, Val, AbstractArray})
        @test checked === generic && dense !== generic
        xc_evaluate!(out, args...)
        @test ArrayFixtures.agrees(out, f, Val(1), ρ, σ, axes(ρ, ndims(ρ)))
    end
end

# Outputs that are views with a logical index over the points, and a GGA without domain limits
# (its input predicate is the default); exact: the same point calls.
@testitem "array layer on logical-index output views and a GGA without domain limits" setup = [TestFunctionals] begin
    using .TestFunctionals: _TestGGA
    f = lda_x()
    ρ = [0.1, 0.2, 0.3]
    mask = [true, false, true, false, true]
    out = (; e = view(fill(NaN, 1, 5), :, mask), vrho = view(fill(NaN, 1, 5), :, mask))
    @test xc_evaluate!(out, f, Val(1), ρ) === out
    for j in eachindex(ρ)
        r = xc_derivatives(f, Val(1), ρ[j])
        @test (out.e[1, j], out.vrho[1, j]) == (r.e, r.vrho)
    end
    g = _TestGGA()
    σ = [0.5, 0.25, 0.125]
    outg = xc_evaluate!(xc_outputs(g, Val(1), ρ, σ), g, Val(1), ρ, σ)
    for j in eachindex(ρ)
        r = xc_derivatives(g, Val(1), ρ[j], σ[j])
        @test (outg.e[1, j], outg.vrho[1, j], outg.vsigma[1, j]) == (r.e, r.vrho, r.vsigma)
    end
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
        (pbe_x(Float32), Float32, 1:3, 1:3), (pbe_c(Float32), Float32, 1:1, 1:1),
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

# Polarized pbe_c flags the points where rule 4 replaces the factor of the smaller channel and H
# takes its split form (y ≤ 1, X > 1) at the default seeds from order 3, and the array layer
# evaluates them again in that form (`_pbe_c_rule4_split`): among ordinary points, full
# polarization in either channel at n = 1e70 and t² ≈ 1e10 (Float64) and at n = 1 and t² ≈ 1
# (Float32), at orders 1 to 4, equal to the point calls exactly. `pbe`, which sums pbe_x and pbe_c,
# likewise.
@testitem "array layer evaluates the rule-4 split points of pbe_c again" setup = [ArrayFixtures] begin
    using .ArrayFixtures
    split_points(::Type{Float64}) = (((1.0e70, 0.0), (2.1384073882139547e174, 0.0, 0.0)), ((0.0, 1.0e70), (0.0, 0.0, 2.1384073882139547e174)))
    split_points(::Type{Float32}) = (((1.0f-13, 1.0f0), (2.4814777f0, 2.4814777f0, 2.4814777f0)), ((1.0f0, 0.0f0), (2.4814777f0, 2.4814777f0, 2.4814777f0)))
    for T in (Float64, Float32), K in 1:4
        ρ, σ = ArrayFixtures.inputs(T, 12; polarized = true)
        for (j, (r, s)) in zip((5, 9), split_points(T))
            ρ[:, j] .= r
            σ[:, j] .= s
        end
        for f in (pbe_c(T), pbe(T))
            out = xc_evaluate!(xc_outputs(f, Val(K), ρ, σ), f, Val(K), ρ, σ)
            @test ArrayFixtures.agrees(out, f, Val(K), ρ, σ, axes(ρ, 2))
        end
        # At order 3 the points take the split form: the default path flags them. Below order 3
        # in Float64 nothing flags them (`_may_raise` is false there).
        for j in (5, 9)
            flagged = last(PureXC._gga_derivatives_default(pbe_c(T), Val(K), Tuple(ρ[:, j]), Tuple(σ[:, j])))
            K == 3 && @test flagged
            T === Float64 && K < 3 && @test !flagged && !PureXC._may_raise(pbe_c(T), T, Val(K))
        end
    end
end

# The array layer at the points of the "per-entry accuracy at the reproducer points" items of
# `lda_tests.jl`, `vwn_tests.jl`, `pbe_tests.jl` and `blyp_tests.jl`, each functional's points of
# one type and spin case in one call, with a point cut off by rule 1 and a point with a raised (or,
# for the per-channel exchange, dropped) channel in the same call, at orders 0 to 4 and, in
# Float32 above `_float32_max_order`, evaluated in Float64. Each output
# entry of `xc_evaluate!` into `Array`, `view`, `OffsetArray` and `reshape` outputs equals the
# entry of `xc_derivatives` at that point.
@testitem "array layer equals the point calls at the reproducer points" begin
    using OffsetArrays
    z, z32 = (0.0, 0.0, 0.0), (0.0f0, 0.0f0, 0.0f0)
    reproducers = (
        (lda_x, Float32) => (Float32[1.4470649f-8], [(114.82279f0, 0.00011482279f0)]),
        (lda_c_pw, Float64) => (Float64[], [(1.0, 1.0e-12), (1.0e-6, 1.0e10), (1.0e11, 1.0e27), (10.0, 1.5e-15)]),
        (lda_c_pw, Float32) => (Float32[], [(9.999999f-8, 9.999999f-15), (3.1619615f-7, 3.1619613f-11), (3.0f-15, 3.1622776f-14), (2.5f-16, 7.5f-16)]),
        (lda_c_pw_mod, Float32) => (Float32[], [(3.0f-15, 3.1622776f-14)]),
        (lda_c_vwn, Float64) => (Float64[], [(1.0, 0.0), (0.01, 0.0)]),
        (lda_c_vwn, Float32) => (Float32[1.0f-14], [(1.0f0, 1.0f-6), (1.1345487f-10, 3.781829f-11), (1.0f10, 1.0f4)]),
        (lda_c_vwn_rpa, Float64) => (Float64[], [(1.0, 0.0)]),
        (lda_c_vwn_rpa, Float32) => (Float32[1.0f-15], [(1.0f0, 1.0f-6), (8.92f-9, 0.0f0), (1.0f-8, 1.0f-13), (1.0f-8, 1.0f-11)]),
        (pbe_x, Float64) => ([(1.0, 46.73884442818695)], []),
        (pbe_x, Float32) => ([(2.000002f-15, 2.4308328f-14), (3.0f-15, 7.166888f-14), (2.2166304f-7, 6.889527f-16)], [((1.0f0, 1.0f-12), (1.0f-3, 0.0f0, 1.0f-6))]),
        (pbe_c, Float64) => (
            [], [
                ((2.147483647999939e9, 6.109619140625e-5), (1.152921504606847e18, 0.0, 0.0)),
                ((1.4204504251974006e64, 1.4204504251974006e50), (3.7388426568391437e142, 4.027546160232613e123, 1.7354170326619704e105)),
                ((1.0e70, 0.0), (2.1384073882139547e174, 0.0, 0.0)), ((0.0, 1.0e70), (0.0, 0.0, 2.1384073882139547e174)),
                ((1.0e60, 0.0), (9.925607854848956e150, 0.0, 0.0)),
            ],
        ),
        (pbe_c, Float32) => (
            [(1.0f-12, 8.26064f-22), (0.016639212f0, 4.1918862f-5)], [
                ((2.25f-12, 7.5f-13), (8.585868f-21, 1.4560541f-21, 9.87713f-22)),
                ((1.0f0, 1.0f-4), z32), ((8.796093f12, 2.7815688f6), (2.0035498f36, 2.1582586f27, 9.299654f18)),
                ((0.00390625f0, 0.000390625f0), (2.246057f-8, 5.212637f-10, 4.8389834f-11)),
            ],
        ),
        (b88_x, Float32) => (
            [(1.0f0, 1.077574f16), (1.0f0, 1.4810064f27), (1.0f0, 9800.479f0), (1.0f0, 6.4228416f8)],
            [((9.094947f-13, 1.0001001f-15), (9.57078f0, 0.0f0, 0.0f0)), ((2.000002f-15, 1.5000001f-15), z32)],
        ),
        (lyp_c, Float64) => (
            [(4.073802778041122e-11, 0.0)], [
                ((6.203818848886622e110, 1.5e-14), z), ((1.0e30, 1.0e18), z),
                ((1.0e82, 0.0), (1.7769450231950482e232, -1.242617654720297e232, 1.7769450231950482e232)),
                ((1.0e62, 0.0), (8.247848177605938e178, -5.767720230599832e178, 8.247848177605938e178)),
                ((3.120861012569055e83, 0.0), z), ((1.0e102, 0.0), z), ((1.0e40, 2.0e-14), z), ((0.125, 6.2e113), z),
                ((9.948001165707006e24, 9.948001165707006e12), z),
            ],
        ),
        (lyp_c, Float32) => (
            [(1.3640536f-7, 1887.5183f0), (1.2589254f-8, 0.0f0)], [
                ((1.0f12, 1.0f6), z32),
                ((1.0f12, 0.0f0), (3.828312f35, -2.6771386f35, 3.828312f35)), ((1.0f9, 0.0f0), (3.828312f25, -2.6771386f25, 3.828312f25)),
                ((1.0f12, 0.0f0), z32), ((1.5506774f0, 0.00015506774f0), (1.6397583f38, 1.6397551f38, 1.6397583f38)),
            ],
        ),
    )
    gga(f) = PureXC.family(f) == :gga
    # A point cut off by rule 1 and a point with an empty β channel (raised to n_thr, or dropped).
    function extras(f, T, polarized)
        t = f.thresholds.density
        if polarized
            return gga(f) ? [((t / 4, t / 4), (one(T), zero(T), one(T))), ((one(T), zero(T)), (one(T), zero(T), zero(T)))] : [(t / 4, t / 4), (one(T), zero(T))]
        end
        return gga(f) ? [(t / 4, one(T))] : [t / 4]
    end
    pointcall(f, k, p) = gga(f) ? xc_derivatives(f, k, p...) : xc_derivatives(f, k, p)
    accepted(f, k, p) = try
        pointcall(f, k, p)
        true
    catch err
        err isa ArgumentError || rethrow()
        false
    end
    function inputs(f, pts, polarized)
        n = length(pts)
        g = gga(f)
        ρs = g ? first.(pts) : pts
        ρ = polarized ? [ρs[j][i] for i in 1:2, j in 1:n] : collect(ρs)
        g || return (ρ,)
        σs = last.(pts)
        return (ρ, polarized ? [σs[j][i] for i in 1:3, j in 1:n] : collect(σs))
    end
    wrap(kind, a) = kind === :array ? a : kind === :view ? view(a, :, :) : kind === :offset ? OffsetArray(a, 3, -2) : reshape(view(vec(a), :), size(a))
    for ((build, T), (res, pol)) in reproducers
        f = build(T)
        orders = 0:4
        for (polarized, given) in ((false, res), (true, pol))
            isempty(given) && continue
            all_pts = [collect(given); extras(f, T, polarized)]
            covered = falses(length(all_pts))
            for K in orders
                k = Val(K)
                inside = map(p -> accepted(f, k, p), all_pts)
                covered .|= inside
                # Both extra points are in every call; a point beyond a domain limit of order K is
                # left out of that order's call.
                @test inside[(end - 1):end] == [true, true]
                pts = all_pts[inside]
                args = inputs(f, pts, polarized)
                ref = [pointcall(f, k, p) for p in pts]
                for kind in (:array, :view, :offset, :reshape)
                    out = map(a -> wrap(kind, a), xc_outputs(f, k, args...))
                    xin = kind === :offset ? map(a -> ndims(a) == 1 ? OffsetArray(a, -2) : OffsetArray(a, 3, -2), args) : args
                    @test xc_evaluate!(out, f, k, xin...) === out
                    @test all(keys(out)) do nm
                        all(enumerate(axes(out[nm], 2))) do (j, c)
                            all(r -> out[nm][r, c] == (ref[j][nm] isa Tuple ? ref[j][nm] : (ref[j][nm],))[r - firstindex(out[nm], 1) + 1], axes(out[nm], 1))
                        end
                    end
                end
            end
            # Every reproducer point is in the call of at least one order.
            @test all(covered)
        end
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

@testitem "dense loop: interleave hint leaves results bit-identical" setup = [ArrayFixtures] begin
    using .ArrayFixtures
    # A `view` input takes the checked loop, which carries no interleave hint.
    for T in (Float64, Float32), polarized in (false, true), f in (lda_x(T), pbe_x(T), pbe_c(T), b88_x(T), lyp_c(T), mpw91_x(T), pbe(T), mpw2plyp(T)), K in 0:2, n in (1, 7, 63, 65, 16385)
        ρ, σ = ArrayFixtures.inputs(T, max(n, 4); polarized)
        ρ = selectdim(ρ, ndims(ρ), 1:n) |> copy
        σ = selectdim(σ, ndims(σ), 1:n) |> copy
        args = ArrayFixtures.call(f, Val(K), ρ, σ)
        out = xc_evaluate!(xc_outputs(args...), args...)
        vargs = (args[1], args[2], map(a -> view(a, axes(a)...), args[3:end])...)
        outv = xc_evaluate!(xc_outputs(vargs...), vargs...)
        # The checked loop and the dense loop of polarized lyp_c at order 2 in Float32 differ in the
        # sign of a zero (-0.0 against 0.0) in `v2rhosigma` at a point whose gradient components are
        # at most 1e-30; adding +0.0 maps -0.0 to 0.0 there and changes no other value.
        signed = polarized && T === Float32 && K == 2 && f isa typeof(lyp_c(T))
        @test all(keys(out)) do nm
            z = signed && nm === :v2rhosigma ? zero(T) : -zero(T)
            isequal(outv[nm] .+ z, out[nm] .+ z)
        end
    end
end

@testitem "vector width and interleave count by instruction-set level" begin
    levels = Base.BinaryPlatforms.arch_march_isa_mapping["x86_64"]
    isa_of(name) = last(p for p in levels if p.first == name).second
    lowest = first(levels).second
    @test PureXC._vector_bits(:aarch64, nothing) == 128
    @test PureXC._vector_bits(:x86_64, lowest) == 128
    @test PureXC._vector_bits(:x86_64, isa_of("avx2")) == 256
    @test PureXC._vector_bits(:x86_64, isa_of("avx512")) == 512
    @test PureXC._vector_bits() in (128, 256, 512)

    ρ = ones(4)
    ρ2 = ones(2, 4)
    f = PureXC.lda_x(Float64)
    k0, k1, k2 = Val(0), Val(1), Val(2)
    # 128-bit vectors: 4 chains at orders 0 and 1, none above.
    @test PureXC._interleave_count(128, f, k0, ρ) === Val(4)
    @test PureXC._interleave_count(128, f, k1, ρ) === Val(4)
    @test PureXC._interleave_count(128, f, k2, ρ) === Val(1)
    # Wider vectors: 4 ÷ (K + 1) for a point functional, at least 1.
    @test PureXC._interleave_count(256, f, k0, ρ) === Val(4)
    @test PureXC._interleave_count(256, f, k1, ρ) === Val(2)
    @test PureXC._interleave_count(512, f, k2, ρ) === Val(1)
    # A composite also divides by the number of density components.
    c = PureXC.pbe(Float64)
    @test PureXC._interleave_count(256, c, k0, ρ) === Val(4)
    @test PureXC._interleave_count(256, c, k0, ρ2) === Val(2)
    @test PureXC._interleave_count(f, k1, ρ) === PureXC._interleave_count(PureXC._VECTOR_BITS, f, k1, ρ)
    # pbe() and tpss() in Float64, polarized at order 1: two chains on 128-bit vectors.
    for x in (PureXC.pbe(Float64), PureXC.tpss(Float64))
        @test PureXC._interleave_count(x, k1, ρ2) === (PureXC._VECTOR_BITS <= 128 ? Val(2) : PureXC._wide_interleave(x, k1, Val(2)))
    end
end

@testitem "interleave macro marks the loop with each count" begin
    loopinfos(e) = e isa Expr ? vcat(e.head === :loopinfo ? [e] : Expr[], reduce(vcat, loopinfos.(e.args); init = Expr[])) : Expr[]
    counts(e) = sort!([last(li.args)[2] for li in loopinfos(e) if last(li.args) isa Tuple])
    ex = macroexpand(PureXC, Meta.parse("PureXC.@interleave count Base.@simd ivdep for i in 1:n; s += i; end"))
    @test counts(ex) == [2, 4]
    @test length(loopinfos(ex)) == 3  # counts 4, 2 and the plain loop
    @test all(li -> li.args[1] === Symbol("julia.simdloop"), loopinfos(ex))

    @eval function interleaved_sum(count, n)
        s = 0
        PureXC.@interleave count Base.@simd ivdep for i in 1:n
            s += i
        end
        return s
    end
    for count in (Val(1), Val(2), Val(4))
        @test interleaved_sum(count, 100) == 5050
    end
end

# `@marked` adds its name to the loop metadata of the `@simd` loop and to nothing else, and refuses
# a loop without loop metadata.
@testitem "marked macro names the loop" begin
    loopinfos(e) = e isa Expr ? vcat(e.head === :loopinfo ? [e] : Expr[], reduce(vcat, loopinfos.(e.args); init = Expr[])) : Expr[]
    ex = macroexpand(PureXC, Meta.parse("PureXC.@marked chunk Base.@simd ivdep for i in 1:n; s += i; end"))
    plain = macroexpand(PureXC, Meta.parse("Base.@simd ivdep for i in 1:n; s += i; end"))
    infos = loopinfos(ex)
    @test length(infos) == 1
    @test infos[1].args == [only(loopinfos(plain)).args..., (Symbol("purexc.chunk"),)]
    @test_throws "@marked: no loop metadata in the expansion of the loop" macroexpand(PureXC, Meta.parse("PureXC.@marked chunk for i in 1:n; s += i; end"))
    @eval function marked_sum(n)
        s = 0
        PureXC.@marked chunk Base.@simd ivdep for i in 1:n
            s += i
        end
        return s
    end
    @test marked_sum(100) == 5050
end

# The points of the Libxc oracle grid (`test/libxc/grid.jl`) in the type T, polarized with the
# points near full polarization and, for a functional with an lyp_c term, the sweep of `lyp_sweep`,
# that `f` accepts at order K, split by whether a functional the point loop tests raises a seed
# there (`_any_seeds_raised`). The arrays hold N points: blocks of 512 points (`_block_shift`), each
# several chunks of `_RAISED_CHUNK` points. A `view` input takes the checked loop, whose raised pass
# tests and evaluates the points one by one.
@testmodule RaisedFixtures begin
    using PureXC
    include(joinpath(pkgdir(PureXC), "test", "libxc", "grid.jl"))

    const N = 20000
    point(p) = p isa Tuple ? p : (p,)
    in_type(T, p) = map(v -> v isa Tuple ? T.(v) : T(v), point(p))

    function split_points(f, K, T, polarized)
        fs = PureXC._raise_tested(f, Val(K), T)
        family = PureXC.family(f)
        pts = polarized ? [grid_points(family, :polarized); near_polarized_points(family)] : grid_points(family, :restricted)
        polarized && has_lyp(f) && append!(pts, lyp_sweep(T, K))
        xs = [in_type(T, p) for p in pts]
        filter!(x -> all(v -> all(isfinite, v), x) && PureXC._inputs_ok(f, Val(K), x...), xs)
        raised = [PureXC._any_seeds_raised(fs, Val(K), x...) for x in xs]
        return xs[raised], xs[.!raised]
    end

    has_lyp(f::PureXC.XC) = any(t -> has_lyp(t[2]), f.terms)
    has_lyp(f) = f isa PureXC.LYPCorrelation

    # Polarized points over total densities from 1e-12 to 1e114 and reduced gradients up to the
    # limit of lyp_c at order K, among them nearly polarized points at large densities, where
    # lyp_c raises the seed of the smaller channel and takes its split path (where
    # `_raised_split` holds), in Float64 at orders 1 to 3 and in Float32 at order 1.
    function lyp_sweep(T, K)
        f = lyp_c(T)
        thr = Float64(f.thresholds.density)
        nmax = Float64(PureXC._gga_density_max(f, T, Val(K)))
        lim = exponent(PureXC._lyp_c_s2_max(T, Val(K)))
        pts = Any[]
        for n in [exp10.(-12:20); exp10.(24:6:114)], q in [-4:8:lim; lim]
            thr < n <= nmax || continue
            g = 2.0^q * PureXC._pbe_x_c3(Float64) * n^(8 / 3)
            push!(
                pts, ((n / 2, n / 2), (g / 4, g / 4, g / 4)), ((0.75n, 0.25n), (g / 2, 0.0, g / 8)),
                ((n * (1 - 1.0e-6), n * 1.0e-6), (g, 0.0, 0.0)), ((n, 2thr), (g, 0.0, 0.0)), ((n, 0.0), (g, 0.0, g)),
            )
        end
        return pts
    end

    column(v::Tuple) = collect(v)
    column(v::Real) = v
    function arrays(pts, T)
        polarized = pts[1][1] isa Tuple
        return ntuple(length(pts[1])) do i
            polarized ? reduce(hcat, (column(p[i]) for p in pts)) : T[p[i] for p in pts]
        end
    end

    # The dense and checked loops of polarized lyp_c in Float32 at order 2 differ in the sign of a
    # zero of `v2rhosigma` at points of `lyp_sweep` (as in the item "dense loop: interleave hint
    # leaves results bit-identical"); adding +0.0 maps -0.0 to 0.0 there and changes no other value.
    function dense_equals_checked(f, K, x)
        out = xc_evaluate!(xc_outputs(f, Val(K), x...), f, Val(K), x...)
        v = map(a -> view(a, axes(a)...), x)
        outv = xc_evaluate!(xc_outputs(f, Val(K), v...), f, Val(K), v...)
        T = eltype(x[1])
        signed = x[1] isa AbstractMatrix && T === Float32 && K == 2 && has_lyp(f)
        return all(keys(out)) do nm
            z = signed && nm === :v2rhosigma ? zero(T) : -zero(T)
            isequal(out[nm] .+ z, outv[nm] .+ z)
        end
    end

    # Orders 0 to 2 of every functional, and order 3 of polarized lyp_c and its hybrids.
    cases() = [
        (f, K, T, polarized) for T in (Float64, Float32) for polarized in (false, true)
            for f in (lda_x(T), lda_c_pw(T), lda_c_vwn(T), lda_c_pz(T), pbe_x(T), pbe_c(T), b88_x(T), lyp_c(T), p86_c(T), mpw91_x(T), pbe(T), b3lyp(T), b2plyp(T), dsd_pbep86(T), mpw2plyp(T))
            for K in (polarized && has_lyp(f) ? (0:3) : (0:2)) if !isempty(PureXC._raise_tested(f, Val(K), T))
    ]
end

@testitem "raised pass: all points raised" setup = [RaisedFixtures] begin
    using .RaisedFixtures
    tested = Ref(0)
    for (f, K, T, polarized) in RaisedFixtures.cases()
        raised, _ = RaisedFixtures.split_points(f, K, T, polarized)
        isempty(raised) && continue
        tested[] += 1
        x = RaisedFixtures.arrays(raised[mod1.(1:RaisedFixtures.N, length(raised))], T)
        @test RaisedFixtures.dense_equals_checked(f, K, x)
    end
    @test tested[] >= 20
end

@testitem "raised pass: one raised point per block" setup = [RaisedFixtures] begin
    using .RaisedFixtures
    N = RaisedFixtures.N
    len = 1 << PureXC._block_shift(N)
    tested = Ref(0)
    for (f, K, T, polarized) in RaisedFixtures.cases()
        raised, plain = RaisedFixtures.split_points(f, K, T, polarized)
        (isempty(raised) || isempty(plain)) && continue
        tested[] += 1
        pts = plain[mod1.(1:N, length(plain))]
        for (b, a) in enumerate(1:len:N)
            pts[min(a + (131 * b) % len, N)] = raised[mod1(b, length(raised))]
        end
        @test RaisedFixtures.dense_equals_checked(f, K, RaisedFixtures.arrays(pts, T))
    end
    @test tested[] >= 10
end

# Arrays of 4096 and 8192 points, blocks of 64 and 128 points (`_block_shift`), each one chunk of
# the raised pass, in which every third point raises a seed: chunks where more than one point and
# fewer than all raise one.
@testitem "raised pass: mixed chunks of small blocks" setup = [RaisedFixtures] begin
    using .RaisedFixtures
    tested = Ref(0)
    for (f, K, T, polarized) in RaisedFixtures.cases()
        raised, plain = RaisedFixtures.split_points(f, K, T, polarized)
        (isempty(raised) || isempty(plain)) && continue
        tested[] += 1
        for n in (4096, 8192)
            @test 1 << PureXC._block_shift(n) == n ÷ 64
            pts = [j % 3 == 0 ? raised[mod1(j ÷ 3, length(raised))] : plain[mod1(j, length(plain))] for j in 1:n]
            @test RaisedFixtures.dense_equals_checked(f, K, RaisedFixtures.arrays(pts, T))
        end
    end
    @test tested[] >= 10
end

# Arrays of 16384 copies of one polarized lyp_c point where `_raised_split` holds: blocks and
# chunks of the raised pass of 256 points, every point of each a split point, so that the pass
# evaluates whole chunks by `_xc_derivatives_unchecked`. Equal to the loop with checked loads and
# to the point call.
@testitem "raised pass: every point of a chunk splits" setup = [RaisedFixtures] begin
    using .RaisedFixtures
    for T in (Float64, Float32)
        f = lyp_c(T)
        K = 1
        fs = PureXC._raise_tested(f, Val(K), T)
        raised, _ = RaisedFixtures.split_points(f, K, T, true)
        splits = filter(x -> PureXC._any_raised_split(fs, Val(K), x...), raised)
        @test !isempty(splits)
        p = first(splits)
        N = 64 * PureXC._RAISED_CHUNK
        @test 1 << PureXC._block_shift(N) == PureXC._RAISED_CHUNK
        x = RaisedFixtures.arrays(fill(p, N), T)
        @test RaisedFixtures.dense_equals_checked(f, K, x)
        out = xc_evaluate!(xc_outputs(f, Val(K), x...), f, Val(K), x...)
        r = xc_derivatives(f, Val(K), p...)
        @test all(nm -> all(j -> vec(out[nm][:, j]) == [r[nm]...], 1:N), keys(out))
    end
end
