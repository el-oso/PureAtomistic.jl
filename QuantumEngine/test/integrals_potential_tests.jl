# The potential of a density at many points, its adjoint, its field and its gradient over the basis
# functions: against the attraction of a unit point charge, finite differences, translational invariance, and across paths and
# worker counts.

@testmodule PotentialCheck begin
    using QuantumEngine
    using QuantumEngine.Integrals: PotentialWorkspace, potential!, potential_fock!, field!, potential_gradient!
    using QuantumEngine.Basis: Shell, BasisSet
    using StaticArrays: SVector
    using Random: Xoshiro

    # `n` points around the molecule, 1 to 8 bohr from the origin, the first one on the origin.
    function points(n, T = Float64)
        rng = Xoshiro(20261222)
        X = zeros(T, 3, n)
        for i in 2:n
            u = randn(rng, 3)
            X[:, i] = (1 + 7 * rand(rng)) .* u ./ sqrt(sum(abs2, u))
        end
        return X
    end

    symmetric(n, T = Float64) = (A = randn(Xoshiro(7), T, n, n); (A + A') / 2)

    # Two centers with contracted s, p, d and f shells.
    function high_l(T = Float64, shift = 0)
        A, B = SVector{3, T}(0.1, -0.2, 0.3), SVector{3, T}(0.9 + shift, 0.7, -0.4)
        shells = Shell{T}[]
        off = 0
        for (c, atom) in ((A, 1), (B, 2)), l in 0:3
            push!(shells, Shell{T}(c, atom, l, T[1.1, 0.4], T[0.6, 0.5], off))
            off += (l + 1) * (l + 2) ÷ 2
        end
        return BasisSet(shells, off, "spdf")
    end

    # The four results on `bs` at `X`: potential, Fock matrix, field and gradient.
    function results(bs::BasisSet{T}, P, q, X; natom, kw...) where {T}
        ws = PotentialWorkspace(bs, size(X, 2); kw...)
        try
            v = potential!(zeros(T, size(X, 2)), bs, P, X, ws)
            F = potential_fock!(zeros(T, bs.nao, bs.nao), bs, q, X, ws)
            E = field!(zeros(T, 3, size(X, 2)), bs, P, X, ws)
            G = potential_gradient!(zeros(T, natom, 3), bs, P, q, X, ws)
            return (; v, F, E, G)
        finally
            close(ws)
        end
    end
end

# Each value sums products over the primitive pairs that the attraction of a unit point charge sums as well, so the two agree
# to rounding of Σ|P E|.
@testitem "potential: matches esp_matrix" setup = [PotentialCheck, Fixtures] begin
    using StaticArrays: SVector
    for (bs, natom) in ((build_basis(Fixtures.water(), "6-31g*"), 3), (PotentialCheck.high_l(), 2)), memory_limit_bytes in (512_000_000, 0)
        X = PotentialCheck.points(20)
        P = PotentialCheck.symmetric(bs.nao)
        q = collect(range(-1, 2; length = 20))
        r = PotentialCheck.results(bs, P, q, X; natom, memory_limit_bytes)
        Es = [Fixtures.esp_matrix(bs, SVector{3}(X[:, i])) for i in 1:20]
        @test all(i -> abs(r.v[i] - sum(P .* Es[i])) <= 64eps() * sum(abs.(P .* Es[i])), 1:20)
        @test all(abs.(r.F - sum(q .* Es)) .<= 64eps() * sum(abs.(q) .* map(E -> abs.(E), Es)) .+ 64eps())
        @test r.F == r.F'
    end
end

@testitem "potential: fock transpose" setup = [PotentialCheck, Fixtures] begin
    using Random: Xoshiro
    using QuantumEngine.Integrals: PotentialWorkspace, potential!, potential_fock!
    bs = build_basis(Fixtures.water(), "6-31g*")
    X = PotentialCheck.points(20)
    P, q = PotentialCheck.symmetric(bs.nao), collect(range(-1, 2; length = 20))
    r = PotentialCheck.results(bs, P, q, X; natom = 3)
    @test abs(q' * r.v - sum(P .* r.F)) <= 64eps() * sum(abs.(P .* r.F))
    # Only the symmetric part of a density contributes, and the matrix is added to F.
    ws = PotentialWorkspace(bs, 20)
    A = randn(Xoshiro(9), bs.nao, bs.nao)
    @test potential!(zeros(20), bs, P + A - A', X, ws) ≈ r.v rtol = 1.0e-13
    @test potential_fock!(copy(P), bs, q, X, ws) ≈ P + r.F rtol = 1.0e-14
    # New points give new integrals; the old ones come back with the old points.
    @test potential!(zeros(20), bs, P, X .+ 1, ws) != r.v
    @test potential!(zeros(20), bs, P, X, ws) == r.v
end

@testitem "potential: paths agree" setup = [PotentialCheck, Fixtures] begin
    using QuantumEngine.Integrals: PotentialWorkspace
    bs = build_basis(Fixtures.water(), "6-31g*")
    n = 20
    X = PotentialCheck.points(n)
    P, q = PotentialCheck.symmetric(bs.nao), collect(range(-1, 2; length = n))
    @test PotentialWorkspace(bs, n).in_core
    @test !PotentialWorkspace(bs, n; memory_limit_bytes = 0).in_core
    core = PotentialCheck.results(bs, P, q, X; natom = 3)
    # Both paths sum the same products in another order: rounding over the about 100 primitive pairs of a value.
    for block in (1, 7, n)
        parts = [r:min(r + block - 1, n) for r in 1:block:n]
        rs = [PotentialCheck.results(bs, P, q[r], X[:, r]; natom = 3, memory_limit_bytes = 0) for r in parts]
        @test reduce(vcat, r.v for r in rs) ≈ core.v rtol = 1.0e-13
        @test sum(r.F for r in rs) ≈ core.F rtol = 1.0e-13
        @test reduce(hcat, r.E for r in rs) ≈ core.E rtol = 1.0e-13
        @test sum(r.G for r in rs) ≈ core.G rtol = 1.0e-13
    end
end

# The field against differences along the points and the gradient against differences along the atoms,
# within the Richardson bound of `fd_reference`; f shells at one coordinate.
@testitem "potential: field and gradient" setup = [PotentialCheck, Fixtures, FDHessian] begin
    using .FDHessian: fd_reference, with_positions
    n, h = 5, 1.0e-3
    X = PotentialCheck.points(n)
    q = [0.3, -1.0, 0.7, 0.2, -0.4]
    function check(basis_at, natom, coordinates)
        bs = basis_at(1, 1, 0.0)
        P = PotentialCheck.symmetric(bs.nao)
        value(b, Y) = PotentialCheck.results(b, P, q, Y; natom).v
        r = PotentialCheck.results(bs, P, q, X; natom)
        # The rounding of v: the values are sums of magnitude Σ|P E|, bounded by |P|₁ times the largest entry.
        δ = 64eps() * sum(abs, P) * 10
        for k in 1:3
            e = zeros(3)
            e[k] = 1
            D(s) = (value(bs, X .+ s .* e) - value(bs, X .- s .* e)) ./ 2s
            R, bound = fd_reference(D(h), D(2h), D(4h), δ, h)
            @test all(abs.(r.E[k, :] - R) .<= bound)
            @test maximum(bound) < 1.0e-6
        end
        for (a, k) in coordinates
            D(s) = [(q' * value(basis_at(a, k, s), X) - q' * value(basis_at(a, k, -s), X)) / 2s]
            R, bound = fd_reference(D(h), D(2h), D(4h), δ, h)
            @test abs(r.G[a, k] - R[1]) <= bound[1]
        end
        return
    end
    water = Fixtures.water()
    function moved(a, k, s)
        Y = [water.atoms[c].position[j] for j in 1:3, c in 1:3]
        Y[k, a] += s
        return build_basis(with_positions(water, Y), "sto-3g")
    end
    check(moved, 3, [(a, k) for a in 1:3 for k in 1:3])
    check((a, k, s) -> PotentialCheck.high_l(Float64, s), 2, [(2, 1)])
end

@testitem "potential: translation" setup = [PotentialCheck, Fixtures] begin
    for (bs, natom) in ((build_basis(Fixtures.water(), "6-31g*"), 3), (PotentialCheck.high_l(), 2))
        X = PotentialCheck.points(20)
        q = collect(range(-1, 2; length = 20))
        r = PotentialCheck.results(bs, PotentialCheck.symmetric(bs.nao), q, X; natom)
        # Moving every center and every point together changes nothing.
        @test maximum(abs, vec(sum(r.G; dims = 1)) + r.E * q) <= 1.0e-12 * max(1, maximum(abs, r.G))
    end
end

@testitem "potential: threads" setup = [PotentialCheck, Fixtures] begin
    using QuantumEngine.Integrals: PotentialWorkspace, potential!, field!
    bs = build_basis(Fixtures.water(), "6-31g*")
    X = PotentialCheck.points(20)
    P, q = PotentialCheck.symmetric(bs.nao), collect(range(-1, 2; length = 20))
    for memory_limit_bytes in (512_000_000, 0)
        serial = PotentialCheck.results(bs, P, q, X; natom = 3, memory_limit_bytes)
        for nworkers in 2:min(4, Threads.nthreads(:default)), _ in 1:3
            @test PotentialCheck.results(bs, P, q, X; natom = 3, memory_limit_bytes, nworkers) == serial
        end
    end
    if Threads.nthreads(:default) >= 2
        # A closed workspace still serves the integrals it holds.
        ws = PotentialWorkspace(bs, 20; nworkers = 2)
        v = potential!(zeros(20), bs, P, X, ws)
        close(ws)
        @test potential!(zeros(20), bs, P, X, ws) == v
        @test_throws "integrals: these ChunkWorkers are closed" field!(zeros(3, 20), bs, P, X, ws)
        @test_throws "integrals: these ChunkWorkers are closed" potential!(zeros(20), bs, P, X .+ 1, ws)
    end
end

@testitem "potential: Float32 and axes" setup = [PotentialCheck, Fixtures] begin
    using OffsetArrays: OffsetArray
    using QuantumEngine.Integrals: PotentialWorkspace, potential!, potential_fock!, field!, potential_gradient!
    bs, bs32 = PotentialCheck.high_l(), PotentialCheck.high_l(Float32)
    X = PotentialCheck.points(7)
    P, q = PotentialCheck.symmetric(bs.nao), collect(range(-1, 2; length = 7))
    r = PotentialCheck.results(bs, P, q, X; natom = 2)
    r32 = PotentialCheck.results(bs32, Float32.(P), Float32.(q), Float32.(X); natom = 2)
    # Float32 rounding (6e-8) over a few hundred products per value.
    for name in (:v, :F, :E, :G)
        @test eltype(r32[name]) == Float32
        @test r32[name] ≈ r[name] rtol = 1.0e-5
    end
    ws = PotentialWorkspace(bs, 7)
    Po, qo, Xo = OffsetArray(P, -3, 4), OffsetArray(q, 2), OffsetArray(X, 0, -9)
    n = bs.nao
    v = potential!(OffsetArray(zeros(7), 5), bs, Po, Xo, ws)
    F = potential_fock!(OffsetArray(zeros(n, n), 1, 2), bs, qo, Xo, ws)
    E = field!(OffsetArray(zeros(3, 7), -1, 1), bs, Po, Xo, ws)
    G = potential_gradient!(OffsetArray(zeros(2, 3), 3, 3), bs, Po, qo, Xo, ws)
    @test parent(v) == r.v && parent(F) == r.F && parent(E) == r.E && parent(G) == r.G
    @test axes(v) == (6:12,)
    @test potential!(view(zeros(9), 2:8), bs, view(P, :, :), view(X, :, 1:7), ws) == r.v
end

@testitem "potential: errors" setup = [PotentialCheck, Fixtures] begin
    using QuantumEngine.Integrals: PotentialWorkspace, potential!, potential_fock!, field!, potential_gradient!
    bs = build_basis(Fixtures.water(), "sto-3g")
    ws = PotentialWorkspace(bs, 4)
    P, X = zeros(7, 7), PotentialCheck.points(4)
    @test_throws "integrals: PotentialWorkspace needs npoints ≥ 0, got -1" PotentialWorkspace(bs, -1)
    @test_throws "integrals: nworkers must be ≥ 1, got 0" PotentialWorkspace(bs, 4; nworkers = 0)
    @test_throws "integrals: v has 3 entries for 4 points" potential!(zeros(3), bs, P, X, ws)
    @test_throws "integrals: P is 6×7, the basis has 7 functions" potential!(zeros(4), bs, zeros(6, 7), X, ws)
    @test_throws "integrals: the points are 3×5, the workspace takes 3×4" potential!(zeros(4), bs, P, zeros(3, 5), ws)
    @test_throws "integrals: the PotentialWorkspace was built for another basis set" potential!(zeros(4), build_basis(Fixtures.water(), "sto-3g"), P, X, ws)
    @test_throws "integrals: F is 7×6, the basis has 7 functions" potential_fock!(zeros(7, 6), bs, zeros(4), X, ws)
    @test_throws "integrals: q has 5 entries for 4 points" potential_fock!(P, bs, zeros(5), X, ws)
    @test_throws "integrals: E is 3×3, the workspace takes 3×4" field!(zeros(3, 3), bs, P, X, ws)
    @test_throws "integrals: G is 2×3, the basis needs 3×3" potential_gradient!(zeros(2, 3), bs, P, zeros(4), X, ws)
end

# A stack of densities, or of sets of charges, in passes of any size, in core and not, on arrays with other axes.
@testitem "potential: stacks" setup = [Fixtures] begin
    using QuantumEngine.Integrals: PotentialWorkspace, potential!, potential_fock!
    using OffsetArrays: OffsetArray
    using Random: Xoshiro
    rng = Xoshiro(5)
    bs = build_basis(Fixtures.water(), "6-31g")
    n, np, m = bs.nao, 9, 5
    points = 6 .* rand(rng, 3, np) .- 3
    P, Q = randn(rng, n, n, m), randn(rng, np, m)
    one = PotentialWorkspace(bs, np)
    V = reduce(hcat, [potential!(zeros(np), bs, P[:, :, k], points, one) for k in 1:m])
    F = reduce((A, B) -> cat(A, B; dims = 3), [potential_fock!(ones(n, n), bs, Q[:, k], points, one) for k in 1:m])
    for nblock in (1, 2, 5, 7), memory_limit_bytes in (0, 10^8), nworkers in 1:min(2, Threads.nthreads(:default))
        ws = PotentialWorkspace(bs, np; nblock, memory_limit_bytes, nworkers)
        @test potential!(zeros(np, m), bs, P, points, ws) ≈ V rtol = 1.0e-13
        @test potential_fock!(ones(n, n, m), bs, Q, points, ws) ≈ F rtol = 1.0e-13
        @test parent(potential!(OffsetArray(zeros(np, m), 1, 2), bs, OffsetArray(P, 0, 1, 3), points, ws)) ≈ V rtol = 1.0e-13
        @test parent(potential_fock!(OffsetArray(ones(n, n, m), 1, 0, 2), bs, OffsetArray(Q, 2, 1), points, ws)) ≈ F rtol = 1.0e-13
        # One density after a stack.
        @test potential!(zeros(np), bs, P[:, :, 1], points, ws) ≈ V[:, 1] rtol = 1.0e-13
        close(ws)
    end
    @test_throws "nblock must be ≥ 1, got 0" PotentialWorkspace(bs, np; nblock = 0)
    @test_throws "V is 9×4, 5 densities at 9 points need 9×5" potential!(zeros(np, m - 1), bs, P, points, one)
    @test_throws "4 matrices of 13×13 for 5 sets of 9 charges" potential_fock!(zeros(n, n, m - 1), bs, Q, points, one)
end
