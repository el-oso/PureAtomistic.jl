# The shell-quartet electron-repulsion integrals and Schwarz bounds of `Integrals`: the oracle's
# water STO-3G literals, the 8-fold permutational symmetry, the Schwarz bounds, screened quartets,
# h shells, extreme exponents and Boys arguments, the l = 6 error, allocation, buffers and the
# thresholds.

# The rounding bound of the McMurchie–Davidson sum, from a copy of its contraction loop over
# absolute values.
@testmodule ERIBound begin
    using QuantumEngine.Basis: ncart, cartesian_component
    using QuantumEngine.Integrals: eri_shell_quartet!, hermite_R!, hermite_R_length, hermite_index, pair_index

    export bound_terms, check_8fold

    # |E_{tuv}| of the primitive pair `k` of the shells `(a, b)`, a matrix over (Hermite slot,
    # component pair `ia + (jb − 1) ncart(lb)`). The tables of the pair are stored for the shell
    # pair (max(a, b), min(a, b)).
    function abs_E(pd, k, a, b, la, lb)
        swap = a < b
        l1, l2 = swap ? (lb, la) : (la, lb)
        d = pd.deriv_order
        n1, n2, n3 = l1 + d + 1, l2 + d + 1, l1 + l2 + 2d + 1
        e(ax, i1, i2, t) = pd.E[pd.E_offset[k] + (ax - 1) * n1 * n2 * n3 + i1 + i2 * n1 + t * n1 * n2 + 1]
        M = zeros(binomial(la + lb + 3, 3), ncart(la) * ncart(lb))
        for jb in 1:ncart(lb), ia in 1:ncart(la)
            A, B = cartesian_component(la, ia), cartesian_component(lb, jb)
            for t in 0:(A[1] + B[1]), u in 0:(A[2] + B[2]), v in 0:(A[3] + B[3])
                c = 1.0
                for (ax, n) in ((1, t), (2, u), (3, v))
                    c *= swap ? e(ax, B[ax], A[ax], n) : e(ax, A[ax], B[ax], n)
                end
                M[hermite_index(t, u, v), ia + (jb - 1) * ncart(la)] = abs(c)
            end
        end
        return M
    end

    # The (t, u, v) of each Hermite slot with t + u + v ≤ L.
    function slots(L)
        s = Vector{NTuple{3, Int}}(undef, binomial(L + 3, 3))
        for n in 0:L, t in 0:n, u in 0:(n - t)
            s[hermite_index(t, u, n - t - u)] = (t, u, n - t - u)
        end
        return s
    end

    """
        bound_terms(eng, a, b, c, d) -> (N, S)

    For the quartet (ab|cd) of `eng`: `N`, the number of primitive-quartet products
    `pref · E^{ab}_h · R_{h+h′} · E^{cd}_{h′}` summed into each element, and `S[i, j, k, l]`, the
    sum of their absolute values times the component scales of the four functions. The
    primitive quartets the engine's exponent and prefactor cuts skip are left out.
    """
    function bound_terms(eng, a, b, c, d)
        pd, th, sh = eng.pairs, eng.thresholds, eng.basis.shells
        la, lb, lc, ld = sh[a].l, sh[b].l, sh[c].l, sh[d].l
        Lab, Lcd = la + lb, lc + ld
        sab, scd = slots(Lab), slots(Lcd)
        nab, ncd = ncart(la) * ncart(lb), ncart(lc) * ncart(ld)
        R = zeros(hermite_R_length(Lab + Lcd))
        F = zeros(Lab + Lcd + 1)
        S = zeros(nab, ncd)
        N = 0
        for kab in pd.prim_range[pair_index(max(a, b), min(a, b))], kcd in pd.prim_range[pair_index(max(c, d), min(c, d))]
            pd.exparg[kab] + pd.exparg[kcd] > th.exponent_cut && continue
            p, q = pd.zeta[kab], pd.zeta[kcd]
            pref = 2 * π^2.5 / (p * q * sqrt(p + q)) * pd.Kab[kab] * pd.Kab[kcd]
            abs(pref) < th.prefactor && continue
            hermite_R!(R, F, Lab + Lcd, p * q / (p + q), pd.P[kab] - pd.P[kcd])
            Rm = [abs(pref * R[hermite_index((x .+ y)...)]) for x in sab, y in scd]
            Ea = abs_E(pd, kab, a, b, la, lb)
            Ec = abs_E(pd, kcd, c, d, lc, ld)
            tmp = zeros(length(sab), ncd)
            for kl in 1:ncd, h2 in eachindex(scd), h1 in eachindex(sab)
                tmp[h1, kl] += Rm[h1, h2] * Ec[h2, kl]
            end
            for kl in 1:ncd, ij in 1:nab, h1 in eachindex(sab)
                S[ij, kl] += Ea[h1, ij] * tmp[h1, kl]
            end
            N += length(sab) * length(scd)
        end
        S4 = reshape(S, ncart(la), ncart(lb), ncart(lc), ncart(ld))
        cs = pd.comp_scale
        for I in CartesianIndices(S4)
            i, j, k, l = Tuple(I)
            S4[I] *= cs[sh[a].ao_offset + i] * cs[sh[b].ao_offset + j] * cs[sh[c].ao_offset + k] * cs[sh[d].ao_offset + l]
        end
        return N, S4
    end

    """
        check_8fold(eng, ws, a, b, c, d) -> Bool

    Whether the eight index permutations of (ab|cd) are finite and agree with (ab|cd) within the
    class (b) rounding bound `8 eps · N · S` of [`bound_terms`](@ref), element by element.
    """
    function check_8fold(eng, ws, a, b, c, d)
        sh = eng.basis.shells
        n(x) = ncart(sh[x].l)
        quartet(w, x, y, z) = eri_shell_quartet!(zeros(n(w), n(x), n(y), n(z)), ws, eng, w, x, y, z)
        ref = quartet(a, b, c, d)
        N, S = bound_terms(eng, a, b, c, d)
        tol = 8 * eps(Float64) * N .* S
        ok = true
        for (s, p) in (
                ((a, b, c, d), (1, 2, 3, 4)), ((b, a, c, d), (2, 1, 3, 4)), ((a, b, d, c), (1, 2, 4, 3)),
                ((b, a, d, c), (2, 1, 4, 3)), ((c, d, a, b), (3, 4, 1, 2)), ((d, c, a, b), (4, 3, 1, 2)),
                ((c, d, b, a), (3, 4, 2, 1)), ((d, c, b, a), (4, 3, 2, 1)),
            )
            X = quartet(s...)
            ok &= all(isfinite, X)
            ok &= all(abs.(X .- permutedims(ref, p)) .<= permutedims(tol, p))
        end
        return ok
    end
end

@testitem "eri: oracle literals" setup = [Fixtures] begin
    using QuantumEngine.Basis: ncart, cartesian_component
    using QuantumEngine.Integrals: MDEngine, eri_shell_quartet!
    bs = build_basis(Fixtures.water_eri(), "sto-3g")
    @test [s.l for s in bs.shells] == [0, 0, 1, 0, 0]
    @test [s.atom for s in bs.shells] == [1, 1, 1, 2, 3]
    @test cartesian_component(1, 1) == (1, 0, 0)
    eng = MDEngine(bs)
    ws = eng.workspaces[1]
    q(a, b, c, d) = eri_shell_quartet!(zeros(ncart.((bs.shells[a].l, bs.shells[b].l, bs.shells[c].l, bs.shells[d].l))...), ws, eng, a, b, c, d)
    # Class (a): the oracle's own tolerance, 1e-6 (`tests/integrals/test_eri_compare.rs:80-82`).
    @test abs(q(1, 1, 1, 1)[1, 1, 1, 1] - 4.7850654) <= 1.0e-6
    @test abs(q(1, 1, 2, 1)[1, 1, 1, 1] - 0.74138035) <= 1.0e-6
    @test abs(q(1, 1, 4, 1)[1, 1, 1, 1] - 0.17176253) <= 1.0e-6
    @test abs(q(1, 1, 5, 1)[1, 1, 1, 1] - 0.17176253) <= 1.0e-6
    # Unasserted PySCF literal, printed by `tests/integrals/test_eri_simple.rs:6-27`; same value
    # from libcint 6.1.2 and GaussianBasis.jl. A one-center quartet: the Boys argument is 0.
    @test abs(q(1, 1, 3, 3)[1, 1, 1, 1] - 1.11581381) <= 1.0e-6
end

# Class (b): 8 eps · N · S_abs, element by element (ERIBound).
@testitem "eri: 8-fold symmetry" setup = [Fixtures, ERIBound] begin
    using QuantumEngine.Integrals: MDEngine
    using Random: MersenneTwister
    bs = build_basis(Fixtures.water(), "6-31g")
    eng = MDEngine(bs)
    ws = eng.workspaces[1]
    rng = MersenneTwister(7)
    n = length(bs.shells)
    bad = NTuple{4, Int}[]
    for _ in 1:200
        a, b, c, d = rand(rng, 1:n, 4)
        check_8fold(eng, ws, a, b, c, d) || push!(bad, (a, b, c, d))
    end
    @test isempty(bad)
end

# `==`: the bound and the test compute the same diagonal quartets with the same arithmetic.
@testitem "eri: Schwarz bounds" setup = [Fixtures] begin
    using QuantumEngine.Basis: ncart, Shell, BasisSet
    using QuantumEngine.Integrals: MDEngine, eri_shell_quartet!, schwarz_bounds, IntegralThresholds, pair_index
    using StaticArrays: SVector
    uncut = IntegralThresholds(prefactor = 0.0, exponent_cut = floatmax(Float64))
    bs = build_basis(Fixtures.water(), "6-31g")
    eng = MDEngine(bs)
    # The reference integrals come from an engine without the prefactor and exponent cuts.
    ref = MDEngine(bs; thresholds = uncut)
    ws = ref.workspaces[1]
    Q = schwarz_bounds(eng)
    @test Q === eng.pairs.Q
    n = length(bs.shells)
    @test size(Q) == (n, n)
    function matches(a, b)
        na, nb = ncart(bs.shells[a].l), ncart(bs.shells[b].l)
        buf = eri_shell_quartet!(zeros(na, nb, na, nb), ws, ref, a, b, a, b)
        return Q[a, b] == sqrt(maximum(abs, [buf[i, j, i, j] for i in 1:na, j in 1:nb]))
    end
    @test all(matches(a, b) for a in 1:n, b in 1:n)
    @test Q == Q'
    # Two s shells 4 bohr apart: exparg_AB = (5 · 5 / 10) · 16 = 40, so (ab|ab) has exponent
    # argument 80 > exponent_cut and the engine cuts it to zero, while the exact value is about
    # e^-80 and its bound must not be zero.
    far = BasisSet([Shell(SVector(0.0, 0.0, 0.0), 1, 0, [5.0], [1.0], 0), Shell(SVector(0.0, 0.0, 4.0), 2, 0, [5.0], [1.0], 1)], 2, "ss")
    efar = MDEngine(far)
    k = only(efar.pairs.prim_range[pair_index(2, 1)])
    @test efar.pairs.exparg[k] + efar.pairs.exparg[k] > efar.thresholds.exponent_cut
    @test iszero(eri_shell_quartet!(fill(NaN, 1, 1, 1, 1), efar.workspaces[1], efar, 2, 1, 2, 1)[1])
    rfar = MDEngine(far; thresholds = uncut)
    exact = eri_shell_quartet!(zeros(1, 1, 1, 1), rfar.workspaces[1], rfar, 2, 1, 2, 1)[1]
    @test exact > 0
    @test schwarz_bounds(efar)[2, 1] == sqrt(exact) > 0
end

@testitem "eri: screened quartets are exact zeros" begin
    using QuantumEngine.Basis: Shell, BasisSet
    using QuantumEngine.Integrals: MDEngine, eri_shell_quartet!, pair_index
    using StaticArrays: SVector
    A = SVector(0.0, 0.0, 0.0)
    B = SVector(0.0, 0.0, 12.0)
    bs = BasisSet([Shell(A, 1, 0, [5.0], [1.0], 0), Shell(B, 2, 0, [5.0], [1.0], 1)], 2, "ss")
    eng = MDEngine(bs)
    ws = eng.workspaces[1]
    pd = eng.pairs
    k = only(pd.prim_range[pair_index(2, 1)])
    # exparg_AB = (5 · 5 / 10) · 144 = 360, exact in Float64.
    @test pd.exparg[k] + pd.exparg[k] == 720.0
    @test pd.exparg[k] + pd.exparg[k] > eng.thresholds.exponent_cut
    buf = eri_shell_quartet!(fill(NaN, 1, 1, 1, 1), ws, eng, 1, 2, 1, 2)
    @test all(iszero, buf)
    # (AA|BB) has exparg 0 on both pairs and is not cut.
    @test pd.exparg[only(pd.prim_range[pair_index(1, 1)])] == 0
    @test eri_shell_quartet!(zeros(1, 1, 1, 1), ws, eng, 1, 1, 2, 2)[1] > 0
end

@testitem "eri: h shells and extreme exponents" setup = [ERIBound, BoysReference] begin
    using QuantumEngine.Basis: Shell, BasisSet, contraction_renorm
    using QuantumEngine.Integrals: MDEngine, eri_shell_quartet!, pair_index
    using StaticArrays: SVector
    O = SVector(0.0, 0.0, 0.0)
    H = SVector(1.43, 0.0, 1.11)
    # An h shell (l = 5) on O and an s shell on H: (hh|hh) and (hs|hs), class (b) as in
    # "eri: 8-fold symmetry".
    e = [2.1, 0.6]
    c = [0.4, 0.7] .* contraction_renorm(e, [0.4, 0.7], 5)
    hs = BasisSet([Shell(O, 1, 5, e, c, 0), Shell(H, 2, 0, [0.9], [1.0], 21)], 22, "hs")
    eng = MDEngine(hs)
    ws = eng.workspaces[1]
    @test check_8fold(eng, ws, 1, 1, 1, 1)
    @test check_8fold(eng, ws, 1, 2, 1, 2)
    # An O s exponent of 1.0e5 and a diffuse H s exponent of 0.01: every quartet.
    ext = BasisSet([Shell(O, 1, 0, [1.0e5], [1.0], 0), Shell(H, 2, 0, [0.01], [1.0], 1)], 2, "ext")
    eng = MDEngine(ext)
    ws = eng.workspaces[1]
    @test all(check_8fold(eng, ws, a, b, c, d) for a in 1:2, b in 1:2, c in 1:2, d in 1:2)
    # Boys arguments t = 0, 35.99 and 250: single-primitive s shells of exponent 1 on A and C,
    # (AA|CC), p = q = 2, α = 1 and t = |AC|². The closed form `2π^{5/2}/(pq√(p+q)) Kab Kcd F_0(t)`
    # in 256-bit BigFloat from the Float64 pair data, with F_0 from `boys_big`. Class (b): 16 eps
    # relative, as the one-electron s-s closed forms: the Boys function ≤ 9 ulp, the prefactor and
    # its square root a few roundings, the Boys argument 4 (asserted below).
    for t in (0.0, 35.99, 250.0)
        C = SVector(0.0, sqrt(t), 0.0)
        bs = BasisSet([Shell(O, 1, 0, [1.0], [1.0], 0), Shell(C, 2, 0, [1.0], [1.0], 1)], 2, "ac")
        local eng = MDEngine(bs)
        pd = eng.pairs
        k1 = only(pd.prim_range[pair_index(1, 1)])
        k2 = only(pd.prim_range[pair_index(2, 2)])
        p, q = pd.zeta[k1], pd.zeta[k2]
        α = p * q / (p + q)
        @test (p, q, α) == (2.0, 2.0, 1.0)
        @test abs(α * sum(abs2, pd.P[k1] - pd.P[k2]) - t) <= 4 * eps(Float64) * t
        v = eri_shell_quartet!(zeros(1, 1, 1, 1), eng.workspaces[1], eng, 1, 1, 2, 2)[1]
        @test isfinite(v)
        ref = setprecision(BigFloat, 256) do
            tb = big(α) * sum(abs2, big.(pd.P[k1]) .- big.(pd.P[k2]))
            2 * big(π)^(big(5) / 2) / (big(p) * big(q) * sqrt(big(p) + big(q))) * big(pd.Kab[k1]) *
                big(pd.Kab[k2]) * boys_big(0, tb)
        end
        @test abs(v - ref) <= 16 * eps(Float64) * abs(ref)
    end
end

@testitem "eri: l = 6 is rejected" begin
    using QuantumEngine.Basis: Shell, BasisSet
    using QuantumEngine.Integrals: MDEngine
    using StaticArrays: SVector
    z = SVector(0.0, 0.0, 0.0)
    h6 = BasisSet([Shell(z, 1, 0, [1.0], [1.0], 0), Shell(z, 1, 6, [1.0], [1.0], 1)], 29, "t")
    @test_throws "integrals: l = 6 is above the supported l ≤ 5" MDEngine(h6)
end

@testitem "eri: allocation-free" tags = [:checks] setup = [Fixtures] begin
    using QuantumEngine.Basis: ncart
    using QuantumEngine.Integrals: MDEngine, eri_shell_quartet!
    using StrictModeTest
    for T in (Float64, Float32)
        for (mol, name, l) in ((Fixtures.water(), "6-31g", 1), (Fixtures.water_eri(), "cc-pvtz", 2), (Fixtures.water_eri(), "cc-pvtz", 3))
            bs = build_basis(mol, name, T)
            eng = MDEngine(bs)
            ws = eng.workspaces[1]
            a = findfirst(s -> s.l == l, bs.shells)
            n = ncart(l)
            buf = zeros(T, n, n, n, n)
            # @test_noalloc throws a StrictViolation unless AllocCheck proves the call allocation-free.
            @test (@test_noalloc eri_shell_quartet!(buf, ws, eng, a, a, a, a)) === buf
            @test all(isfinite, buf)
        end
    end
end

# A one-based view gives `==` the Array result; an offset buffer, a buffer of the wrong size and a
# workspace too small for the quartet are errors.
@testitem "eri: buffers and errors" setup = [Fixtures] begin
    using QuantumEngine.Integrals: MDEngine, ERIWorkspace, eri_shell_quartet!
    using OffsetArrays: OffsetArray
    for T in (Float64, Float32)
        bs = build_basis(Fixtures.water_eri(), "sto-3g", T)
        eng = MDEngine(bs)
        ws = eng.workspaces[1]
        @test ws.L == 4
        ref = eri_shell_quartet!(zeros(T, 3, 3, 3, 1), ws, eng, 3, 3, 3, 1)
        big_buf = fill(T(NaN), 4, 5, 3, 2)
        v = view(big_buf, 2:4, 3:5, 1:3, 2:2)
        @test eri_shell_quartet!(v, ws, eng, 3, 3, 3, 1) === v
        @test v == ref
        @test all(isnan, big_buf[1, :, :, :]) && all(isnan, big_buf[:, 1:2, :, :]) && all(isnan, big_buf[:, :, :, 1])
        @test_throws ArgumentError eri_shell_quartet!(OffsetArray(zeros(T, 3, 3, 3, 1), 0:2, 0:2, 0:2, 0:0), ws, eng, 3, 3, 3, 1)
        @test_throws "integrals: ERI block is 3×3×3×1, the quartet needs 3×3×3×3" eri_shell_quartet!(zeros(T, 3, 3, 3, 1), ws, eng, 3, 3, 3, 3)
        @test_throws "integrals: the ERI workspace holds l ≤ 0, the quartet has a shell with l = 1" eri_shell_quartet!(zeros(T, 3, 3, 3, 1), ERIWorkspace(3, T), eng, 3, 3, 3, 1)
        @test_throws "integrals: ERI workspace order L = -1 is negative" ERIWorkspace(-1, T)
    end
end

@testitem "eri: thresholds" setup = [Fixtures] begin
    using QuantumEngine.Integrals: IntegralThresholds, MDEngine
    using PureTaylor: PureTaylor
    eng = MDEngine(build_basis(Fixtures.water(), "sto-3g", Float32); thresholds = IntegralThresholds(schwarz = 1.0e-10))
    @test eng.thresholds isa IntegralThresholds{Float32}
    @test eng.thresholds.schwarz === 1.0f-10
    @test_throws "integrals: threshold density must be finite and ≥ 0, got Inf" MDEngine(
        build_basis(Fixtures.water(), "sto-3g", Float32); thresholds = IntegralThresholds(density = 1.0e300),
    )
    @test_throws "integrals: threshold schwarz must be finite and ≥ 0, got -1.0" IntegralThresholds(schwarz = -1.0)
    @test_throws "integrals: threshold schwarz must be finite and ≥ 0, got -1.0" IntegralThresholds{Float32}(schwarz = -1.0f0)
    @test IntegralThresholds(density = 0.0) isa IntegralThresholds{Float64}
    @test IntegralThresholds{Float32}().exponent_cut === 45.0f0
    th = IntegralThresholds()
    @test (th.schwarz, th.density, th.primitive, th.prefactor, th.exponent_cut) == (1.0e-12, 1.0e-12, 1.0e-15, 1.0e-18, 45.0)
    @test_throws "integrals: threshold density must be finite and ≥ 0, got Inf" IntegralThresholds(density = Inf)
    @test_throws "integrals: threshold primitive must be finite and ≥ 0, got NaN" IntegralThresholds(primitive = NaN)
    @test_throws "integrals: threshold prefactor must be finite and ≥ 0, got -1.0" IntegralThresholds(prefactor = -1)
    @test_throws "integrals: threshold exponent_cut must be finite and ≥ 0, got -45.0" IntegralThresholds{Float32}(exponent_cut = -45)
    # A Taylor threshold that is not a constant reports its value.
    S = PureTaylor.Taylor{1, 1, 1, Float64, 2}
    @test_throws "integrals: threshold schwarz must be finite and ≥ 0, got -1.0" IntegralThresholds{S}(schwarz = S((-1.0, 2.0)))
end

# `==`: the kernels for all-s quartets and for shell pairs with l ≤ 1 repeat the arithmetic of the
# general loop in the same order. Every ordered quartet of water/6-31G covers the 16 angular-momentum
# combinations, each pair in both orientations. The 14-primitive s and p shells give p-p ket pairs of
# 196 primitives, more than the workspace's ket blocks hold at once. The density-fitting sides
# (shell|shell and pair|shell, `_ShellSide`) reach the same kernels and are compared too, in Float64
# and Float32.
@testitem "eri: s and p kernels equal the general loop" setup = [Fixtures] begin
    using QuantumEngine.Basis: Shell, BasisSet
    using QuantumEngine.Integrals: MDEngine, pair_index, _PairSide, _ShellSide, _md_block!, _md_block_general!, _ncomp
    using StaticArrays: SVector
    function same(ws, eng, bra, ket)
        n1, n2 = _ncomp(bra), _ncomp(ket)
        X = copy(_md_block!(ws, bra, ket, eng.thresholds, eng.boys)[1:n1, 1:n2])
        Y = _md_block_general!(ws, bra, ket, eng.thresholds, eng.boys)[1:n1, 1:n2]
        return X == Y && all(isfinite, X)
    end
    function compare(bs)
        eng = MDEngine(bs)
        ws = eng.workspaces[1]
        pd = eng.pairs
        shells = bs.shells
        side(a, b) = _PairSide(pd, pd.prim_range[pair_index(max(a, b), min(a, b))], shells[a].l, shells[b].l, a < b)
        seen = Set{NTuple{4, Int}}()
        bad = NTuple{4, Int}[]
        ribad = NTuple{3, Int}[]
        for a in eachindex(shells), b in eachindex(shells)
            same(ws, eng, _ShellSide(shells[a]), _ShellSide(shells[b])) || push!(ribad, (a, b, 0))
            for c in eachindex(shells)
                same(ws, eng, side(a, b), _ShellSide(shells[c])) || push!(ribad, (a, b, c))
            end
        end
        for a in eachindex(shells), b in eachindex(shells), c in eachindex(shells), d in eachindex(shells)
            same(ws, eng, side(a, b), side(c, d)) || push!(bad, (a, b, c, d))
            push!(seen, (shells[a].l, shells[b].l, shells[c].l, shells[d].l))
        end
        return bad, ribad, seen, length(ws.Ecd), pd
    end
    for T in (Float64, Float32)
        bad, ribad, seen, _, _ = compare(build_basis(Fixtures.water(), "6-31g", T))
        @test isempty(bad)
        @test isempty(ribad)
        @test length(seen) == 16
        ex = [0.05 * 2.0^k for k in 0:13]
        co = fill(1 / 14, 14)
        A, B = SVector(0.0, 0.0, 0.0), SVector(0.3, -0.4, 1.2)
        shells = [Shell{T}(A, 1, 0, ex, co, 0), Shell{T}(A, 1, 1, ex, co, 1), Shell{T}(B, 2, 1, ex, co, 4)]
        bad, ribad, seen, len, pd = compare(BasisSet{T}(shells, 7, "t"))
        @test isempty(bad)
        @test isempty(ribad)
        @test length(pd.prim_range[pair_index(2, 2)]) == 196
        @test length(seen) == 16
        @test 196 * 10 * 9 > len
    end
end
