# The angular quadrature of `DFT`: octahedral orbits and the Lebedev-type rules.

@testitem "orbit points: kinds" begin
    using QuantumEngine.DFT: orbit_points
    # Parameters (a, b) per kind; c = √(1 - a² - b²) for kind 6.
    params = ((0.0, 0.0), (0.0, 0.0), (0.0, 0.0), (0.3, sqrt(1 - 2 * 0.3^2)), (0.6, 0.8), (0.2, 0.5))
    sizes = (6, 12, 8, 24, 24, 48)
    cases = [(T, kind) for T in (Float64, Float32) for kind in 1:6]
    Ps = [orbit_points(kind, T.(params[kind])...) for (T, kind) in cases]
    @test isempty([c for (c, P) in zip(cases, Ps) if eltype(P) != c[1]])
    @test isempty([c for (c, P) in zip(cases, Ps) if size(P) != (3, sizes[c[2]])])
    @test isempty([c for (c, P) in zip(cases, Ps) if !allunique(eachcol(P))])
    # Measured largest |‖x‖ - 1| over the six kinds: 0.5 eps in both types; bound 1 eps.
    @test isempty([c for (c, P) in zip(cases, Ps) if !all(abs(hypot(x[1], x[2], x[3]) - 1) <= eps(c[1]) for x in eachcol(P))])
    # The orbit is closed under every permutation and sign change of the coordinates.
    # Adding zero turns -0.0 into 0.0, which `Set` keeps apart.
    unclosed = Tuple{DataType,Int}[]
    for ((T, kind), P) in zip(cases, Ps)
        pts = Set(Tuple.(eachcol(P)))
        all((sg[1] * x[perm[1]] + zero(T), sg[2] * x[perm[2]] + zero(T), sg[3] * x[perm[3]] + zero(T)) in pts for x in pts, perm in ((1, 2, 3), (2, 3, 1), (3, 1, 2), (2, 1, 3)), sg in ((1, 1, 1), (-1, 1, 1), (1, -1, -1))) || push!(unclosed, (T, kind))
    end
    @test isempty(unclosed)
end

@testitem "orbit points: generic indexing" begin
    using QuantumEngine.DFT: orbit_points, orbit_points!
    using OffsetArrays: OffsetArray
    for (kind, a, b, n) in ((1, 0.0, 0.0, 6), (4, 0.3, sqrt(1 - 2 * 0.3^2), 24), (6, 0.2, 0.5, 48))
        P0 = orbit_points(kind, a, b)
        big = zeros(5, n + 4)
        orbit_points!(view(big, 2:4, 3:(n + 2)), kind, a, b)
        @test big[2:4, 3:(n + 2)] == P0
        O = OffsetArray(zeros(3, n), 0:2, -3:(n - 4))
        orbit_points!(O, kind, a, b)
        @test collect(O) == P0
        @test axes(O) == (0:2, -3:(n - 4))
    end
end

@testitem "orbit points: errors" begin
    using QuantumEngine.DFT: orbit_points, orbit_points!
    @test_throws "dft: orbit kind 7 is not one of" orbit_points(7, 0.1, 0.2)
    @test_throws "dft: orbit kind 0 is not one of" orbit_points(0, 0.1, 0.2)
    @test_throws "dft: an orbit of kind 4 has 24 points" orbit_points!(zeros(3, 12), 4, 0.3, 0.9)
    # (a, a, a) is the (1,1,1) orbit: 8 distinct points, not 24.
    @test_throws "dft: the parameters give 8 points for orbit kind 4, not 24" orbit_points(4, 1 / sqrt(3), 1 / sqrt(3))
end

@testitem "orbit points: allocation-free" tags = [:checks] begin
    using QuantumEngine.DFT: orbit_points!
    using StrictModeTest
    for T in (Float64, Float32), (kind, n) in ((1, 6), (2, 12), (3, 8), (4, 24), (5, 24), (6, 48))
        P = zeros(T, 3, n)
        @test (@test_noalloc orbit_points!(P, kind, T(0.2), T(0.5))) === P
    end
end

@testmodule LebedevCheck begin
    using Test
    using QuantumEngine.DFT: DFT, lebedev_rule, orbit_points!
    using QuantumEngine: QuantumEngine
    using Random: Xoshiro

    # The solver script: its kernels in `LebedevKernels` and the exact-arithmetic helpers.
    Base.include(@__MODULE__, joinpath(pkgdir(QuantumEngine), "test", "scans", "lebedev_solve.jl"))

    # The orbit counts (n1, ..., n6) of each rule.
    const COUNTS = Dict(
        6 => (1, 0, 0, 0, 0, 0), 26 => (1, 1, 1, 0, 0, 0), 38 => (1, 0, 1, 0, 1, 0), 50 => (1, 1, 1, 1, 0, 0), 86 => (1, 0, 1, 2, 1, 0),
        110 => (1, 0, 1, 3, 1, 0), 146 => (1, 1, 1, 3, 0, 1),
        194 => (1, 1, 1, 4, 1, 1), 302 => (1, 0, 1, 6, 2, 2), 350 => (1, 0, 1, 6, 2, 3), 434 => (1, 1, 1, 7, 2, 4),
        590 => (1, 0, 1, 9, 3, 6), 770 => (1, 1, 1, 10, 3, 9),
    )

    # All real spherical harmonics Y_lm, l ≤ lmax, orthonormal on the unit sphere, at the point (x, y, z):
    # the Legendre recurrence in l at fixed m on the polynomial part of Y_lm, times Re and Im of (x + iy)^m.
    function harmonics(lmax, x::T, y::T, z::T) where {T}
        out = T[]
        cm, sm = one(T), zero(T)
        pmm = inv(sqrt(4 * T(pi)))
        for m in 0:lmax
            if m > 0
                cm, sm = cm * x - sm * y, sm * x + cm * y
                pmm *= sqrt(T(2m + 1) / (2m))
            end
            plm = Dict{Int, T}(m => pmm)
            m + 1 <= lmax && (plm[m + 1] = z * sqrt(T(2m + 3)) * pmm)
            for l in (m + 2):lmax
                a = sqrt(T(4l^2 - 1) / (l^2 - m^2))
                b = sqrt(T((l - 1)^2 - m^2) / (4(l - 1)^2 - 1))
                plm[l] = a * (z * plm[l - 1] - b * plm[l - 2])
            end
            for l in m:lmax
                m == 0 ? push!(out, plm[l]) : push!(out, sqrt(T(2)) * plm[l] * cm, sqrt(T(2)) * plm[l] * sm)
            end
        end
        out
    end

    # Largest |Σ wᵢ Y_lm(xᵢ) - δ_l0 / √(4π)| over l ≤ lmax, for points P and weights w, in BigFloat.
    function moment_error(P, w, lmax)
        e = zero(BigFloat)
        total = zeros(BigFloat, (lmax + 1)^2)
        for i in axes(P, 2)
            total .+= BigFloat(w[i]) .* harmonics(lmax, BigFloat(P[1, i]), BigFloat(P[2, i]), BigFloat(P[3, i]))
        end
        total[1] -= inv(sqrt(4 * BigFloat(pi)))
        maximum(abs, total)
    end

    # The rule from the stored parameters, in BigFloat.
    function bigfloat_rule(order)
        orbits = DFT.LEBEDEV_ORBITS[order]
        P = Matrix{BigFloat}(undef, 3, order)
        w = Vector{BigFloat}(undef, order)
        c = 1
        for (kind, a, b, v) in orbits
            n = SIZES[kind]
            orbit_points!(view(P, :, c:(c + n - 1)), kind, parse(BigFloat, a), parse(BigFloat, b))
            w[c:(c + n - 1)] .= parse(BigFloat, v)
            c += n
        end
        P, w
    end

    # The measures of one rule: the largest weight-sum and harmonic error of the BigFloat rule built from
    # the stored parameters, and of the rule in each working type evaluated exactly (BigFloat sums of its
    # rounded points and weights), in units of eps of the type; the smallest weight.
    function measures(order)
        degree = DFT.LEBEDEV_DEGREE[order]
        P, w = bigfloat_rule(order)
        out = (; stored = Float64(moment_error(P, w, degree)), stored_sum = Float64(abs(sum(w) - 1)))
        for T in (Float64, Float32)
            Pt, wt = lebedev_rule(order, T)
            e = Float64(moment_error(Pt, wt, degree)) / eps(T)
            s = Float64(abs(sum(BigFloat.(wt)) - 1)) / eps(T)
            out = merge(out, NamedTuple{(Symbol(T, :_moments), Symbol(T, :_sum))}((e, s)))
        end
        merge(out, (; minweight = Float64(minimum(w)), degree))
    end

    # The solver's view of a stored rule: orbit kinds, equation pairs, sphere means, the orthonormalizing
    # matrix and the unknowns (weight and squared coordinates of each orbit).
    function solver_inputs(order)
        L, _ = ROWS[order]
        orbits = DFT.LEBEDEV_ORBITS[order]
        ks = Int[o[1] for o in orbits]
        prs = pairs_ij(L)
        means = Float64[Float64(exact_mean(i, j)) for (i, j) in prs]
        u = Float64[]
        for (kd, a, b, v) in orbits
            push!(u, parse(Float64, v))
            kd == 4 && push!(u, parse(Float64, a)^2)
            kd == 5 && push!(u, parse(Float64, a)^2)
            kd == 6 && push!(u, parse(Float64, a)^2, parse(Float64, b)^2)
        end
        return ks, prs, means, orthobasis(prs), u
    end

    # The exactness proof of one rule: positive weights summing to 1, and every real spherical harmonic
    # of degree ≤ the rule's degree integrated to its exact value, from the stored parameters in
    # BigFloat (error bound 4e-30: the parameters have 30 digits; measured largest 2.0e-30 over the
    # rules) and for the rule in each working type, the sums evaluated exactly in BigFloat (bound
    # 2 eps of the type; measured largest 1.07 eps; weight sum within 1 eps, measured largest 0.32).
    function check_rule(order, degree)
        m = measures(order)
        @test m.degree == degree
        if !(m.minweight > 0 && m.stored <= 4.0e-30 && m.stored_sum <= 4.0e-30 && m.Float64_moments <= 2 && m.Float32_moments <= 2)
            ks, prs, means, C, u = solver_inputs(order)
            @error "rule $order misses degree $degree" orbit = worst_orbit(ks, prs, means, C, u)
        end
        @test m.minweight > 0
        @test m.stored_sum <= 4.0e-30
        @test m.stored <= 4.0e-30
        for T in (Float64, Float32)
            @test m[Symbol(T, :_moments)] <= 2
            @test m[Symbol(T, :_sum)] <= 1
        end
    end
end

@testitem "lebedev: orbit counts" setup = [LebedevCheck] begin
    using QuantumEngine.DFT: DFT, lebedev_rule, lebedev_orders
    @test lebedev_orders() == sort(collect(keys(LebedevCheck.COUNTS)))
    @test sort(collect(keys(DFT.LEBEDEV_DEGREE))) == lebedev_orders()
    bad_counts, bad_order, bad_type, bad_size, bad_unique, bad_sphere, bad_closed = ntuple(_ -> Tuple{Int,DataType}[], 7)
    for order in lebedev_orders(), T in (Float64, Float32)
        orbits = DFT.LEBEDEV_ORBITS[order]
        counts = ntuple(k -> count(o -> o[1] == k, orbits), 6)
        counts == LebedevCheck.COUNTS[order] || push!(bad_counts, (order, T))
        order == sum(counts .* LebedevCheck.LebedevKernels.SIZES) || push!(bad_order, (order, T))
        P, w = lebedev_rule(order, T)
        (eltype(P) == T && eltype(w) == T) || push!(bad_type, (order, T))
        (size(P) == (3, order) && length(w) == order) || push!(bad_size, (order, T))
        allunique(eachcol(P)) || push!(bad_unique, (order, T))
        # The points lie on the unit sphere to the rounding of the working type: measured largest
        # |‖x‖ - 1| over all rules is below 1 eps in both types; bound 2 eps.
        all(abs(hypot(x[1], x[2], x[3]) - 1) <= 2 * eps(T) for x in eachcol(P)) || push!(bad_sphere, (order, T))
        # The rule is invariant under the 48 octahedral operations: every point's image is a point.
        pts = Set(Tuple.(eachcol(P)))
        all((sg[1] * x[perm[1]] + zero(T), sg[2] * x[perm[2]] + zero(T), sg[3] * x[perm[3]] + zero(T)) in pts for x in eachcol(P), perm in ((1, 2, 3), (2, 3, 1), (2, 1, 3)), sg in ((1, 1, 1), (-1, 1, -1))) || push!(bad_closed, (order, T))
    end
    @test isempty(bad_counts)
    @test isempty(bad_order)
    @test isempty(bad_type)
    @test isempty(bad_size)
    @test isempty(bad_unique)
    @test isempty(bad_sphere)
    @test isempty(bad_closed)
end

@testitem "lebedev: unknown order" begin
    using QuantumEngine.DFT: lebedev_rule, lebedev_orders
    @test_throws "dft: no Lebedev rule with 27 points; the valid orders are $(join(lebedev_orders(), ", "))" lebedev_rule(27, Float64)
    @test_throws ArgumentError lebedev_rule(0, Float32)
end

@testitem "lebedev: built once" begin
    using QuantumEngine.DFT: lebedev_rule
    for T in (Float64, Float32)
        @test lebedev_rule(110, T) === lebedev_rule(110, T)
    end
    @test lebedev_rule(110, Float64) !== lebedev_rule(110, Float32)
end

@testitem "lebedev: 6" setup = [LebedevCheck] begin
    LebedevCheck.check_rule(6, 3)
end

@testitem "lebedev: 26" setup = [LebedevCheck] begin
    LebedevCheck.check_rule(26, 7)
end

@testitem "lebedev: 38" setup = [LebedevCheck] begin
    LebedevCheck.check_rule(38, 9)
end

@testitem "lebedev: 146" setup = [LebedevCheck] begin
    LebedevCheck.check_rule(146, 19)
end

@testitem "lebedev: 50" setup = [LebedevCheck] begin
    LebedevCheck.check_rule(50, 11)
end

@testitem "lebedev: 86" setup = [LebedevCheck] begin
    LebedevCheck.check_rule(86, 15)
end

@testitem "lebedev: 110" setup = [LebedevCheck] begin
    LebedevCheck.check_rule(110, 17)
end

@testitem "lebedev: 194" setup = [LebedevCheck] begin
    LebedevCheck.check_rule(194, 23)
end

@testitem "lebedev: 302" setup = [LebedevCheck] begin
    LebedevCheck.check_rule(302, 29)
end

@testitem "lebedev: 350" setup = [LebedevCheck] begin
    LebedevCheck.check_rule(350, 31)
end

@testitem "lebedev: 434" setup = [LebedevCheck] begin
    LebedevCheck.check_rule(434, 35)
end

@testitem "lebedev: 590" setup = [LebedevCheck] begin
    LebedevCheck.check_rule(590, 41)
end

@testitem "lebedev: 770" setup = [LebedevCheck] begin
    LebedevCheck.check_rule(770, 47)
end

@testitem "lebedev: the moment check rejects a perturbed rule" setup = [LebedevCheck] begin
    using QuantumEngine.DFT: lebedev_rule
    P, w = lebedev_rule(110, Float64)
    w2 = copy(w)
    w2[1] *= 1 + 1.0e-9
    w2[7] *= 1 - 1.0e-9
    @test LebedevCheck.moment_error(P, w, 17) <= 2 * eps()
    @test LebedevCheck.moment_error(P, w2, 17) > 1.0e-12
    # A rule asked for more than its degree is not exact: the degree-17 rule fails at degree 25.
    @test LebedevCheck.moment_error(P, w, 25) > 1.0e-4
end

@testitem "lebedev solver: names the orbit with the largest residual" setup = [LebedevCheck] begin
    bad_weight = Tuple{Int,Int}[]
    bad_param = Tuple{Int,Int}[]
    for order in (110, 302)
        ks, prs, means, C, u = LebedevCheck.solver_inputs(order)
        pos = LebedevCheck.orbit_positions(ks)
        for k in eachindex(ks)
            # An error in the weight of orbit k, and in its first parameter where it has one.
            w = copy(u)
            w[pos[k]] *= 1 + 1.0e-6
            LebedevCheck.worst_orbit(ks, prs, means, C, w) == k || push!(bad_weight, (order, k))
            if LebedevCheck.LebedevKernels.NPARAM[ks[k]] >= 1
                x = copy(u)
                x[pos[k] + 1] *= 1 + 1.0e-6
                LebedevCheck.worst_orbit(ks, prs, means, C, x) == k || push!(bad_param, (order, k))
            end
        end
    end
    @test isempty(bad_weight)
    @test isempty(bad_param)
end

@testitem "lebedev solver: kernels hold the StrictMode policy" tags = [:checks] setup = [LebedevCheck] begin
    using StrictModeTest: test_signatures
    using Random: Xoshiro
    K = LebedevCheck.LebedevKernels
    V = Vector{Float64}
    KS = Vector{Int}
    PR = Vector{Tuple{Int, Int}}
    M = Matrix{Float64}
    sigs = Any[
        (K.orbit_invariants, (Int, Float64, Float64)), (K.orbit_positions, (KS,)),
        (K.residual_jacobian, (KS, PR, V, V)), (K.orthogonal_residual, (KS, PR, V, M, V)),
        (K.lm, (KS, PR, V, M, V, Int)), (K.newton, (KS, PR, V, V, Float64, Int)),
        (K.admissible, (KS, V)), (K.randomstart, (Xoshiro, KS)), (K.worst_orbit, (KS, PR, V, M, V)),
    ]
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
end

@testitem "lebedev: any floating-point type" begin
    using QuantumEngine.DFT: lebedev_rule
    P, w = lebedev_rule(26, BigFloat)
    @test eltype(P) == BigFloat && eltype(w) == BigFloat
    @test abs(sum(w) - 1) < 1.0e-29
    @test all(abs(sum(abs2, x) - 1) < 1.0e-29 for x in eachcol(P))
    # The rule agrees with the Float64 rule to its rounding.
    P64, w64 = lebedev_rule(26, Float64)
    @test maximum(abs.(Float64.(P) .- P64)) <= eps()
    # Types other than Float32 and Float64 are not cached.
    @test lebedev_rule(26, BigFloat)[1] !== P
    @test_throws "dft: no Lebedev rule with 27 points" lebedev_rule(27, BigFloat)
end
