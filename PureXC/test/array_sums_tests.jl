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

# A Float32 pbe above its `_float32_max_order` evaluates its terms in Float64, each the default

# functional of its type (`PureXC._functional_in`), and rounds their sum once; it equals that

# rounding, not the sum of the Float32 terms.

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


# Valid inputs over several blocks of the loop and a ragged last block (209 points), restricted

# and polarized, as `Array`s and as views: the outputs equal the point calls (==).
