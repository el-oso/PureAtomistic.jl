# The Hermite expansion coefficients `hermite_E!` and the shell-pair data `ShellPairData` of
# `Integrals`: the product identity in BigFloat, Float64 rounding, the component scale, the layout,
# the prefactor convention, the errors, generic indexing and allocation.

# Oracle: the defining identity (x−A)^i (x−B)^j exp(−a(x−A)² − b(x−B)²) = Σ_t E_t^{ij} Λ_t(x),
# with Λ_t = ∂^t/∂P^t exp(−p(x−P)²) = (√p)^t H_t(√p(x−P)) exp(−p(x−P)²) and H_t the physicists'
# Hermite polynomial. Class (b): 256-bit arithmetic; the right side sums at most 11 terms
# (t ≤ la + lb = 10), each a coefficient built from at most ~50 recursion terms times Λ_t, and the
# item asserts that every term is at most 1e6 in magnitude, so 2^-200 leaves over 30 bits of margin.
@testitem "hermite E: product identity" begin
    using QuantumEngine.Integrals: hermite_E!
    setprecision(BigFloat, 256) do
        a, b = big"0.3", big"1.7"
        A, B = big"0.6", big"-0.3"
        XAB = A - B
        p = a + b
        P = (a * A + b * B) / p
        function Λ(t, x)
            u = sqrt(p) * (x - P)
            h0, h1 = one(u), 2u
            H = t == 0 ? h0 : h1
            for n in 1:(t - 1)
                h0, h1 = h1, 2u * h1 - 2n * h0
                H = h1
            end
            return sqrt(p)^t * H * exp(-p * (x - P)^2)
        end
        xs = P .+ BigFloat[-1.5, -1, -0.5, 0, 0.3, 0.8, 1.4]
        failures = String[]
        maxterm = big(0)
        for la in 0:5, lb in 0:5
            E = hermite_E!(zeros(BigFloat, la + 1, lb + 1, la + lb + 1), la, lb, a, b, XAB)
            for i in 0:la, j in 0:lb, x in xs
                lhs = (x - A)^i * (x - B)^j * exp(-a * (x - A)^2 - b * (x - B)^2)
                rhs = big(0)
                for t in 0:(i + j)
                    term = E[i + 1, j + 1, t + 1] * Λ(t, x)
                    maxterm = max(maxterm, abs(term))
                    rhs += term
                end
                abs(lhs - rhs) <= big(2.0)^-200 * max(1, abs(lhs)) ||
                    push!(failures, "la = $la, lb = $lb, i = $i, j = $j, x = $(Float64(x))")
            end
            # Entries outside 0 ≤ t ≤ i + j are zero.
            @test all(iszero(E[i + 1, j + 1, t + 1]) for i in 0:la, j in 0:lb, t in 0:(la + lb) if t > i + j)
        end
        isempty(failures) || foreach(println, first(failures, 20))
        @test isempty(failures)
        @test maxterm <= 1.0e6
    end
end

# Oracle: the same function in 256-bit BigFloat on the same inputs. Class (b): each step of the
# recursion adds at most 3 roundings relative to the sum of the absolute values of its terms, over
# at most la + lb steps, plus the rounding of E00 (the default form at a small exponent argument,
# ab/p · XAB² ≤ 0.35 for every input here); S_abs is the recursion run on absolute values.
@testitem "hermite E: Float64 rounding" begin
    using QuantumEngine.Integrals: hermite_E!
    function E_abs(la, lb, a, b, XAB, E00)
        p = a + b
        h = 1 / (2p)
        xa = abs(b / p * XAB)
        xb = abs(a / p * XAB)
        E = zeros(BigFloat, la + 1, lb + 1, la + lb + 1)
        E[1, 1, 1] = abs(E00)
        for i in 0:(la - 1), t in 0:(i + 1)
            v = xa * E[i + 1, 1, t + 1]
            t >= 1 && (v += h * E[i + 1, 1, t])
            t + 1 <= i && (v += (t + 1) * E[i + 1, 1, t + 2])
            E[i + 2, 1, t + 1] = v
        end
        for i in 0:la, j in 0:(lb - 1), t in 0:(i + j + 1)
            v = xb * E[i + 1, j + 1, t + 1]
            t >= 1 && (v += h * E[i + 1, j + 1, t])
            t + 1 <= i + j && (v += (t + 1) * E[i + 1, j + 1, t + 2])
            E[i + 1, j + 2, t + 1] = v
        end
        return E
    end
    failures = String[]
    setprecision(BigFloat, 256) do
        for (a, b, XAB) in ((0.3, 1.7, 0.9), (0.5, 1.2, -0.7), (130.7, 0.17, 1.4), (0.02, 0.05, -3.0))
            for la in 0:5, lb in 0:5
                for default in (true, false)
                    E00 = default ? exp(-a * b / (a + b) * XAB^2) : 1.0
                    n = (la + 1, lb + 1, la + lb + 1)
                    F = default ? hermite_E!(zeros(n), la, lb, a, b, XAB) : hermite_E!(zeros(n), la, lb, a, b, XAB, 1.0)
                    Ebig = default ? hermite_E!(zeros(BigFloat, n), la, lb, big(a), big(b), big(XAB)) :
                        hermite_E!(zeros(BigFloat, n), la, lb, big(a), big(b), big(XAB), big(1.0))
                    S = E_abs(la, lb, big(a), big(b), big(XAB), default ? exp(-big(a) * big(b) / (big(a) + big(b)) * big(XAB)^2) : big(1.0))
                    for I in eachindex(F)
                        abs(F[I] - Ebig[I]) <= 4 * eps(Float64) * (la + lb + 1) * S[I] ||
                            push!(failures, "a = $a, b = $b, XAB = $XAB, la = $la, lb = $lb, $I")
                    end
                end
            end
        end
    end
    isempty(failures) || foreach(println, first(failures, 20))
    @test isempty(failures)
end

# Oracle: the ratio primitive_norm(α, lx, ly, lz)/primitive_norm(α, l, 0, 0) is
# sqrt((2l−1)!!/((2lx−1)!!(2ly−1)!!(2lz−1)!!)), with no α in it. Class (b): each norm carries at
# most 4 roundings that differ between the two exponents, so the two ratios agree within 4 eps
# relative; the stored `comp_scale` is the same ratio at α = 1.
@testitem "pair data: component scale is exponent-independent" begin
    using QuantumEngine.Basis: Shell, BasisSet, ncart, cartesian_component, primitive_norm, ao_range
    using QuantumEngine.Integrals: ShellPairData
    using StaticArrays: SVector
    for l in 0:5, c in 1:ncart(l)
        lx, ly, lz = cartesian_component(l, c)
        r1 = primitive_norm(0.3, lx, ly, lz) / primitive_norm(0.3, l, 0, 0)
        r2 = primitive_norm(41.0, lx, ly, lz) / primitive_norm(41.0, l, 0, 0)
        @test abs(r1 - r2) <= 4 * eps(Float64) * abs(r1)
    end
    offsets = cumsum([0; [ncart(l) for l in 0:5]])
    shells = [Shell(SVector(0.0, 0.0, 0.0), 1, l, [0.7], [1.0], offsets[l + 1]) for l in 0:5]
    sp = ShellPairData(BasisSet(shells, offsets[end], "t"))
    for s in shells, c in 1:ncart(s.l)
        lx, ly, lz = cartesian_component(s.l, c)
        r = primitive_norm(0.3, lx, ly, lz) / primitive_norm(0.3, s.l, 0, 0)
        @test abs(sp.comp_scale[ao_range(s)[c]] - r) <= 4 * eps(Float64) * abs(r)
    end
end

# Exact by construction: counts and ranges.
@testitem "pair data: layout" setup = [Fixtures] begin
    using QuantumEngine.Basis: shell_pairs
    using QuantumEngine.Integrals: ShellPairData, pair_index
    for T in (Float64, Float32)
        bs = build_basis(Fixtures.water_eri(), "sto-3g", T)
        K = [length(s.exponents) for s in bs.shells]
        npp = sum(K[i] * K[j] for (i, j) in shell_pairs(bs))
        for d in (0, 1)
            sp = ShellPairData(bs; deriv_order = d)
            @test sp.deriv_order == d
            @test length(sp.zeta) == length(sp.P) == length(sp.Kab) == length(sp.exparg) == npp
            @test length(sp.E_offset) == npp + 1
            @test sp.E_offset[1] == 0
            @test sp.E_offset[end] == length(sp.E)
            @test size(sp.Q) == (length(bs.shells), length(bs.shells))
            @test iszero(sp.Q)
            @test length(sp.comp_scale) == bs.nao
            @test length(sp.prim_range) == length(shell_pairs(bs))
            next = 1
            for (n, (i, j)) in enumerate(shell_pairs(bs))
                @test pair_index(i, j) == n
                r = sp.prim_range[pair_index(i, j)]
                @test r == next:(next + K[i] * K[j] - 1)
                next = last(r) + 1
                la, lb = bs.shells[i].l, bs.shells[j].l
                for k in r
                    @test sp.E_offset[k + 1] - sp.E_offset[k] == 3 * (la + d + 1) * (lb + d + 1) * (la + lb + 2d + 1)
                end
            end
            @test next == npp + 1
        end
    end
end

# The stored tables have E_0^{00} == 1 on each axis (built with E00 = 1). Oracle: the closed-form
# overlap of two normalized s primitives, (2√(αβ)/(α+β))^{3/2} exp(−μR²) with μ = αβ/(α+β), times
# their contraction coefficients. Both sides evaluate exp at the same Float64 argument μR²
# (computed in the same order), so the difference counts the prefactor roundings only. Class (b):
# at most 16 roundings between the two products, each at most eps/2 relative.
@testitem "pair data: the exponential is in Kab only" setup = [Fixtures] begin
    using QuantumEngine.Integrals: ShellPairData, pair_index
    bs = build_basis(Fixtures.water_eri(), "sto-3g")
    for d in (0, 1)
        sp = ShellPairData(bs; deriv_order = d)
        for (i, j) in QuantumEngine.Basis.shell_pairs(bs), k in sp.prim_range[pair_index(i, j)]
            la, lb = bs.shells[i].l, bs.shells[j].l
            n = (la + d + 1) * (lb + d + 1) * (la + lb + 2d + 1)
            for ax in 0:2
                @test sp.E[sp.E_offset[k] + ax * n + 1] == 1
            end
        end
    end
    sp = ShellPairData(bs)
    # Shell 4 is the 1s shell of the first H, shell 1 the 1s shell of O.
    sH, sO = bs.shells[4], bs.shells[1]
    @test sH.l == 0 && sO.l == 0 && sH.atom == 2 && sO.atom == 1
    r = sp.prim_range[pair_index(4, 1)]
    prims = [(pa, pb) for pa in eachindex(sH.exponents) for pb in eachindex(sO.exponents)]
    @test length(prims) == length(r)
    for (k, (pa, pb)) in zip(r, prims)
        α, β = sH.exponents[pa], sO.exponents[pb]
        AB = sH.center - sO.center
        R2 = AB[1] * AB[1] + AB[2] * AB[2] + AB[3] * AB[3]
        μ = α * β / (α + β)
        S = (2 * sqrt(α * β) / (α + β))^(3 / 2) * exp(-(μ * R2))
        ref = sH.coefficients[pa] * sO.coefficients[pb] * S
        Ex, Ey, Ez = (sp.E[sp.E_offset[k] + ax + 1] for ax in 0:2)
        val = sp.Kab[k] * Ex * Ey * Ez * (π / sp.zeta[k])^(3 / 2)
        @test abs(val - ref) <= 16 * eps(Float64) * abs(ref)
    end
end

@testitem "hermite E: errors" begin
    using QuantumEngine.Integrals: hermite_E!
    @test_throws "integrals: hermite_E! needs a 4×3×6 array, got 3×3×6" hermite_E!(zeros(3, 3, 6), 3, 2, 0.5, 1.2, 0.7)
    @test_throws "integrals: hermite_E! needs a 4×3×6 array, got 3×3×6" hermite_E!(zeros(Float32, 3, 3, 6), 3, 2, 0.5f0, 1.2f0, 0.7f0)
    @test_throws DimensionMismatch hermite_E!(zeros(4, 3, 5), 3, 2, 0.5, 1.2, 0.7, 1.0)
    @test_throws "integrals: hermite_E! needs la, lb ≥ 0, got -1 and 2" hermite_E!(zeros(4, 3, 6), -1, 2, 0.5, 1.2, 0.7)
    @test_throws "integrals: hermite_E! needs la, lb ≥ 0, got 1 and -1" hermite_E!(zeros(Float32, 4, 3, 6), 1, -1, 0.5f0, 1.2f0, 0.7f0)
end

@testitem "pair data: errors" setup = [Fixtures] begin
    using QuantumEngine.Basis: Shell, BasisSet
    using QuantumEngine.Integrals: ShellPairData
    using StaticArrays: SVector
    for T in (Float64, Float32)
        z = SVector{3, T}(0, 0, 0)
        bs = BasisSet([Shell(z, 1, 0, T[1], T[1], 0), Shell(z, 1, 6, T[1], T[1], 1)], 29, "t")
        @test_throws "integrals: l = 6 is above the supported l ≤ 5" ShellPairData(bs)
        # The angular-momentum check comes before the deriv_order check.
        @test_throws "integrals: l = 6 is above the supported l ≤ 5" ShellPairData(bs; deriv_order = 2)
        ok = build_basis(Fixtures.water_eri(), "sto-3g", T)
        @test_throws "integrals: deriv_order must be 0 or 1, got 2" ShellPairData(ok; deriv_order = 2)
        @test_throws "integrals: deriv_order must be 0 or 1, got -1" ShellPairData(ok; deriv_order = -1)
    end
end

# `hermite_E!` declares one-based indexing; a view is accepted and gives the same values, and the
# entries of a larger array beyond the needed block are zero.
@testitem "hermite E: generic indexing" begin
    using QuantumEngine.Integrals: hermite_E!
    using OffsetArrays: OffsetArray
    ref = hermite_E!(zeros(4, 3, 6), 3, 2, 0.5, 1.2, 0.7)
    @test_throws ArgumentError hermite_E!(OffsetArray(zeros(4, 3, 6), -1, 0, 0), 3, 2, 0.5, 1.2, 0.7)
    v = view(fill(NaN, 6, 5, 8), 2:5, 1:3, 1:6)
    @test hermite_E!(v, 3, 2, 0.5, 1.2, 0.7) === v
    @test v == ref
    big_E = fill(NaN, 5, 4, 7)
    hermite_E!(big_E, 3, 2, 0.5, 1.2, 0.7)
    @test big_E[1:4, 1:3, 1:6] == ref
    @test all(iszero, big_E[5, :, :]) && all(iszero, big_E[:, 4, :]) && all(iszero, big_E[:, :, 7])
end

@testitem "hermite E: allocation-free" begin
    using QuantumEngine.Integrals: hermite_E!
    using StrictModeTest
    E = zeros(4, 3, 6)
    E32 = zeros(Float32, 4, 3, 6)
    ref = hermite_E!(zeros(4, 3, 6), 3, 2, 0.5, 1.2, 0.7)
    ref1 = hermite_E!(zeros(4, 3, 6), 3, 2, 0.5, 1.2, 0.7, 1.0)
    # @test_noalloc throws a StrictViolation unless AllocCheck proves the call allocation-free.
    @test (@test_noalloc hermite_E!(E, 3, 2, 0.5, 1.2, 0.7)) == ref
    @test (@test_noalloc hermite_E!(E, 3, 2, 0.5, 1.2, 0.7, 1.0)) == ref1
    @test (@test_noalloc hermite_E!(E32, 3, 2, 0.5f0, 1.2f0, 0.7f0)) isa Array{Float32, 3}
    @test (@test_noalloc hermite_E!(E32, 3, 2, 0.5f0, 1.2f0, 0.7f0, 1.0f0)) isa Array{Float32, 3}
end
