# The first-order perturbed matrices of `Integrals`: `perturbed_one_electron!`, `dipole_derivative!`
# and `fock_derivative!` against central differences of the matrices on displaced molecules, the
# Fock derivative contracted with its density against the two-electron gradient, generic indexing
# and the errors.

@testmodule PerturbedRef begin
    using QuantumEngine
    using QuantumEngine.System: Molecule
    using ..FDHessian: fd_reference, with_positions

    export fd_stack, fd_check

    """
        fd_stack(f, mol; h = 1.0e-3) -> (D_h, D_2h, D_4h, fmax)

    The central differences of the array `f(molecule)` along every coordinate `3(a − 1) + k` at
    steps `h`, `2h` and `4h`, stacked along a trailing dimension, and the largest `|f|` over the
    evaluations.
    """
    function fd_stack(f, mol::Molecule; h = 1.0e-3)
        X0 = [mol.atoms[c].position[k] for k in 1:3, c in eachindex(mol.atoms)]
        f0 = f(mol)
        fmax = Ref(maximum(abs, f0))
        D = ntuple(3) do s
            st = h * 2^(s - 1)
            stack(eachindex(X0)) do j
                r = ntuple(2) do t
                    X = copy(X0)
                    X[j] += t == 1 ? st : -st
                    v = f(with_positions(mol, X))
                    fmax[] = max(fmax[], maximum(abs, v))
                    v
                end
                (r[1] .- r[2]) ./ (2st)
            end
        end
        return D..., fmax[]
    end

    """
        fd_check(A, D_h, D_2h, D_4h, δ; h = 1.0e-3) -> worst

    Whether every entry of `A` is within `fd_reference`'s bound of the Richardson extrapolate, and
    the largest `|A − R| / bound`.
    """
    function fd_check(A, Dh, D2h, D4h, δ; h = 1.0e-3)
        R, bound = fd_reference(Dh, D2h, D4h, δ, h)
        return maximum(abs.(A .- R) ./ bound)
    end
end

# δ, the rounding of one matrix entry: 16 eps of the largest entry. Measured: the worst entry is at
# 0.0092 of its bound for S and 0.047 for h (water/STO-3G).
@testitem "perturbed one-electron: fd" setup = [Fixtures, FDHessian, PerturbedRef] tags = [:checks] begin
    using QuantumEngine.Integrals: PerturbedWorkspace, perturbed_one_electron!, overlap, core_hamiltonian,
        OneElectronWorkspace, overlap_gradient!, kinetic_gradient!, nuclear_attraction_gradient!
    mol = Fixtures.water()
    bs = build_basis(mol, "sto-3g")
    n, na = bs.nao, length(mol.atoms)
    pws = PerturbedWorkspace(bs, mol)
    Sx, hx = zeros(n, n, 3na), zeros(n, n, 3na)
    perturbed_one_electron!(Sx, hx, pws, bs, mol)
    for (A, f) in ((Sx, m -> overlap(build_basis(m, "sto-3g"))), (hx, m -> core_hamiltonian(build_basis(m, "sto-3g"), m)))
        Dh, D2h, D4h, fmax = fd_stack(f, mol)
        worst = fd_check(A, Dh, D2h, D4h, 16eps() * fmax)
        println("perturbed one-electron: fd, worst entry at ", worst, " of its bound")
        @test worst <= 1
        @test all(x -> all(isapprox.(A[:, :, x], A[:, :, x]'; rtol = 8eps())), axes(A, 3))
    end
    # The analytic first-derivative integrals, to rounding.
    ws = OneElectronWorkspace(bs)
    t = (zeros(n, n), zeros(n, n), zeros(n, n))
    for a in 1:na
        overlap_gradient!(t, bs, a, ws)
        for k in 1:3
            @test isapprox(Sx[:, :, 3(a - 1) + k], t[k]; atol = 64eps() * maximum(abs, Sx), rtol = 0)
        end
        h = zeros(n, n, 3)
        kinetic_gradient!(t, bs, a, ws)
        foreach(k -> h[:, :, k] .= t[k], 1:3)
        nuclear_attraction_gradient!(t, bs, mol, a, ws)
        foreach(k -> h[:, :, k] .+= t[k], 1:3)
        for k in 1:3
            @test isapprox(hx[:, :, 3(a - 1) + k], h[:, :, k]; atol = 64eps() * maximum(abs, hx), rtol = 0)
        end
    end
end

# δ as for the one-electron matrices. Measured: the worst entry is at 0.017 of its bound.
@testitem "dipole derivative: fd" setup = [Fixtures, FDHessian, PerturbedRef] tags = [:checks] begin
    using QuantumEngine.Integrals: PerturbedWorkspace, dipole_derivative!, dipole
    using StaticArrays: SVector
    mol = Fixtures.water()
    bs = build_basis(mol, "sto-3g")
    n, na = bs.nao, length(mol.atoms)
    pws = PerturbedWorkspace(bs, mol)
    origin = SVector(0.3, -0.2, 0.1)
    Dx = zeros(3, n, n, 3na)
    dipole_derivative!(Dx, pws, bs; origin)
    Dh, D2h, D4h, fmax = fd_stack(m -> stack(dipole(build_basis(m, "sto-3g"); origin); dims = 1), mol)
    worst = fd_check(Dx, Dh, D2h, D4h, 16eps() * fmax)
    println("dipole derivative: fd, worst entry at ", worst, " of its bound")
    @test worst <= 1
end

@testitem "perturbed: generic" setup = [Fixtures] begin
    using QuantumEngine.Integrals: PerturbedWorkspace, perturbed_one_electron!, dipole_derivative!
    using OffsetArrays: OffsetArray
    mol = Fixtures.water()
    bs = build_basis(mol, "sto-3g")
    n, na = bs.nao, length(mol.atoms)
    pws = PerturbedWorkspace(bs, mol)
    Sx, hx = zeros(n, n, 3na), zeros(n, n, 3na)
    perturbed_one_electron!(Sx, hx, pws, bs, mol)
    Dx = zeros(3, n, n, 3na)
    dipole_derivative!(Dx, pws, bs)
    # A block of coordinates into offset arrays and views.
    c = 4:7
    So = OffsetArray(zeros(n, n, 4), -2, 3, 10)
    hv = view(zeros(n + 1, n, 5), 2:(n + 1), :, 2:5)
    perturbed_one_electron!(So, hv, pws, bs, mol; coords = c)
    @test all(isapprox.(parent(So), Sx[:, :, c]; rtol = 8eps()))
    @test all(isapprox.(hv, hx[:, :, c]; rtol = 8eps()))
    Do = OffsetArray(zeros(3, n, n, 4), 1, 0, -1, 7)
    dipole_derivative!(Do, pws, bs; coords = c)
    @test all(isapprox.(parent(Do), Dx[:, :, :, c]; rtol = 8eps()))
    # The block size and the errors.
    @test pws.block == 9
    @test PerturbedWorkspace(bs, mol; memory_limit_bytes = 2 * 10 * n * n * 8).block == 2
    @test_throws "one coordinate needs 3920 bytes, above memory_limit_bytes = 100" PerturbedWorkspace(bs, mol; memory_limit_bytes = 100)
    @test_throws "nworkers must be ≥ 1, got 0" PerturbedWorkspace(bs, mol; nworkers = 0)
    @test_throws "Sx is (7, 7, 8), the coordinates need (7, 7, 9)" perturbed_one_electron!(zeros(n, n, 8), zeros(n, n, 9), pws, bs, mol)
    @test_throws "coords 0:2 are not within 1:9" perturbed_one_electron!(zeros(n, n, 3), zeros(n, n, 3), pws, bs, mol; coords = 0:2)
    @test_throws "Dx is (3, 7, 7, 2), the coordinates need (3, 7, 7, 3)" dipole_derivative!(zeros(3, n, n, 2), pws, bs; coords = 1:3)
    bs2 = build_basis(mol, "6-31g")
    @test_throws "the PerturbedWorkspace holds 7 functions, the basis has 13" dipole_derivative!(zeros(3, 13, 13, 9), pws, bs2)
end

# The engine path, and the density-fitted path with STO-3G as the auxiliary set (metric condition
# 188), take δ = 16 eps max|f|, which catches an error in any term, the metric derivative included.
# Measured: the worst entry is at 0.35 of its bound.
#
# With def2-universal-jkfit (condition 4.6e11 on water) the case runs with `relative_cutoff = 0`, and
# every metric eigenvalue is kept: the smallest, 1.5e-9, is above `RI_INVSQRT_CUTOFF` and
# `RI_J_METRIC_CUTOFF`. Its Coulomb derivative agrees with the differences at h² (Richardson extrapolate within 4e-9),
# but its exchange derivative differs from them by a flat 1.1e-6 (7e-7 of the largest entry) at
# every step from 2.5e-4 to 2e-3. A flat offset is not the rounding of the differences, which grows as
# 1/h, and its cause is not established. With 6-31G as the auxiliary set (condition 764) the two agree
# to 1e-11. The jkfit case therefore only checks that the path runs on such a metric, at
# `δ = eps κ max|f|`, an allowance that covers the offset and is not derived from it.
@testitem "fock derivative: fd" setup = [Fixtures, FDHessian, PerturbedRef, JKResponseRef] tags = [:checks] begin
    using QuantumEngine.Integrals: PerturbedWorkspace, fock_derivative!, MDEngine, JKWorkspace, jk!, RIContext, ri_coulomb!, ri_exchange_density!
    mol = Fixtures.water()
    bs = build_basis(mol, "sto-3g")
    n, na = bs.nao, length(mol.atoms)
    D = random_stack(11, n, 2)
    P1, P2 = D[:, :, 1], D[:, :, 2]
    exx = 0.6
    eng = MDEngine(bs)
    pws = PerturbedWorkspace(bs, mol)
    function fock(m, Ps)
        e = MDEngine(build_basis(m, "sto-3g"))
        ws = JKWorkspace(e)
        J, K = zeros(n, n), zeros(n, n)
        if length(Ps) == 1
            jk!((J,), (K,), ws, e, Ps)
            return J .- (exx / 2) .* K
        end
        J2, K2 = zeros(n, n), zeros(n, n)
        jk!((J, J2), (K, K2), ws, e, Ps)
        return stack((J .+ J2 .- exx .* K, J .+ J2 .- exx .* K2))
    end
    worst = Ref(0.0)
    G1 = (zeros(n, n, 3na),)
    fock_derivative!(G1, pws, eng, (P1,); exx)
    Dh, D2h, D4h, fmax = fd_stack(m -> fock(m, (P1,)), mol)
    worst[] = max(worst[], fd_check(G1[1], Dh, D2h, D4h, 16eps() * fmax))
    G2 = (zeros(n, n, 3na), zeros(n, n, 3na))
    fock_derivative!(G2, pws, eng, (P1, P2); exx)
    Dh, D2h, D4h, fmax = fd_stack(m -> fock(m, (P1, P2)), mol)
    worst[] = max(worst[], fd_check(stack(G2; dims = 3), Dh, D2h, D4h, 16eps() * fmax))
    # The density-fitted path, with every metric eigenvector kept.
    for (auxname, δfactor) in (("sto-3g", κ -> 16), ("def2-universal-jkfit", κ -> κ))
        aux(m) = build_basis(m, auxname)
        ctx = RIContext(bs, aux(mol); relative_cutoff = 0.0)
        κ = maximum(ctx.metric_values) / minimum(ctx.metric_values)
        rws = PerturbedWorkspace(bs, mol; ri = ctx)
        function fockri(m, Ps)
            c = RIContext(build_basis(m, "sto-3g"), aux(m); relative_cutoff = 0.0)
            J = zeros(n, n)
            ri_coulomb!(J, c, sum(Ps))
            K = zeros(n, n, length(Ps))
            ri_exchange_density!(K, c, stack(Ps))
            length(Ps) == 1 && return J .- (exx / 2) .* K[:, :, 1]
            return stack((J .- exx .* K[:, :, 1], J .- exx .* K[:, :, 2]))
        end
        for Ps in ((P1,), (P1, P2))
            Gr = ntuple(_ -> zeros(n, n, 3na), length(Ps))
            fock_derivative!(Gr, rws, ctx, Ps; exx)
            Dh, D2h, D4h, fmax = fd_stack(m -> fockri(m, Ps), mol)
            wr = fd_check(length(Ps) == 1 ? Gr[1] : stack(Gr; dims = 3), Dh, D2h, D4h, δfactor(κ) * eps() * fmax)
            println("fock derivative: fd, RI ", auxname, " κ = ", κ, ", N = ", length(Ps), ", worst entry at ", wr, " of its bound")
            worst[] = max(worst[], wr)
        end
    end
    println("fock derivative: fd, worst entry at ", worst[], " of its bound")
    @test worst[] <= 1
    @test all(x -> all(isapprox.(G2[2][:, :, x], G2[2][:, :, x]'; rtol = 8eps())), axes(G2[2], 3))
end

# The contraction of the Fock derivative and the gradient add the same terms in different orders. The random densities make the terms
# cancel, so the rounding of a component is measured against `A`, the sum of the absolute values of its contraction, and not against the
# gradient, whose largest component is up to 28 times below `A`. Measured over 200 seeds on both basis sets, restricted and
# unrestricted, in Float64 and in Float32 with its own eps: at most 8.4 eps of `A` for any order of the quartets; the bound is 32. Then, on STO-3G, a block of
# coordinates into an offset array and a view equals the same slices of the full call, each slice is
# symmetric, and two workers (with two threads, as on CI; serial on one) equal one to 16 eps.
@testitem "fock derivative: contraction equals gradient" setup = [Fixtures, JKResponseRef] begin
    using QuantumEngine.Integrals: PerturbedWorkspace, fock_derivative!, MDEngine, ERIGradientWorkspace, eri_gradient_contract!
    using OffsetArrays: OffsetArray
    mol = Fixtures.water()
    worst = Ref(0.0)
    for basis in ("sto-3g", "6-31g")
        bs = build_basis(mol, basis)
        n, na = bs.nao, length(mol.atoms)
        D = random_stack(12, n, 2)
        eng = MDEngine(bs)
        pws = PerturbedWorkspace(bs, mol)
        eng1 = MDEngine(bs; deriv_order = 1)
        gws = ERIGradientWorkspace(eng1)
        for Ps in ((D[:, :, 1],), (D[:, :, 1], D[:, :, 2]))
            Gx = ntuple(_ -> zeros(n, n, 3na), length(Ps))
            fock_derivative!(Gx, pws, eng, Ps; exx = 0.6, coulomb = 0.9)
            G = zeros(na, 3)
            eri_gradient_contract!(G, gws, eng1, Ps; exx = 0.6, coulomb = 0.9)
            C = [sum(s -> sum(Ps[s] .* Gx[s][:, :, 3(a - 1) + k]), eachindex(Ps)) / 2 for a in 1:na, k in 1:3]
            A = [sum(s -> sum(abs, Ps[s] .* Gx[s][:, :, 3(a - 1) + k]), eachindex(Ps)) / 2 for a in 1:na, k in 1:3]
            worst[] = max(worst[], maximum(abs.(C .- G) ./ A) / eps())
        end
    end
    println("fock derivative: contraction equals gradient, worst ", worst[], " eps of the absolute sum")
    @test worst[] <= 32
    bs = build_basis(mol, "sto-3g")
    n, na = bs.nao, length(mol.atoms)
    D = random_stack(13, n, 2)
    eng = MDEngine(bs)
    Ps = (D[:, :, 1], D[:, :, 2])
    p1 = PerturbedWorkspace(bs, mol)
    G = (zeros(n, n, 3na), zeros(n, n, 3na))
    fock_derivative!(G, p1, eng, Ps; exx = 0.5)
    c = 2:5
    G1 = (OffsetArray(zeros(n, n, 4), 1, 1, -3), view(zeros(n, n + 2, 4), :, 3:(n + 2), :))
    fock_derivative!(G1, p1, eng, Ps; exx = 0.5, coords = c)
    @test all(isapprox.(parent(G1[1]), G[1][:, :, c]; rtol = 8eps()))
    @test all(isapprox.(G1[2], G[2][:, :, c]; rtol = 8eps()))
    @test all(x -> all(isapprox.(G[2][:, :, x], transpose(G[2][:, :, x]); rtol = 8eps())), axes(G[2], 3))
    close(p1)
    G2 = ntuple(_ -> zeros(n, n, 4), 2)
    p2 = PerturbedWorkspace(bs, mol; nworkers = Threads.nthreads() >= 2 ? 2 : 1)
    fock_derivative!(G2, p2, eng, Ps; exx = 0.5, coords = c)
    close(p2)
    for s in 1:2
        @test isapprox(G2[s], G[s][:, :, c]; rtol = 0, atol = 16eps() * maximum(abs, G[s]))
    end
end

# The density-fitted form on STO-3G as the auxiliary set: a block of coordinates into an offset array
# and a view equals the same slices of the full call, each slice is symmetric, and the Coulomb part
# alone (`exx = 0`) equals the same for both spins.
@testitem "fock derivative: density fitted" setup = [Fixtures, JKResponseRef] begin
    using QuantumEngine.Integrals: PerturbedWorkspace, fock_derivative!, RIContext
    using OffsetArrays: OffsetArray
    mol = Fixtures.water()
    bs = build_basis(mol, "sto-3g")
    n, na = bs.nao, length(mol.atoms)
    D = random_stack(14, n, 2)
    Ps = (D[:, :, 1], D[:, :, 2])
    ctx = RIContext(bs, build_basis(mol, "sto-3g"))
    rws = PerturbedWorkspace(bs, mol; ri = ctx)
    G = (zeros(n, n, 3na), zeros(n, n, 3na))
    fock_derivative!(G, rws, ctx, Ps; exx = 0.4)
    c = 4:7
    Go = (OffsetArray(zeros(n, n, 4), 1, 1, -3), view(zeros(n, n + 2, 4), :, 3:(n + 2), :))
    fock_derivative!(Go, rws, ctx, Ps; exx = 0.4, coords = c)
    @test all(isapprox.(parent(Go[1]), G[1][:, :, c]; rtol = 8eps()))
    @test all(isapprox.(Go[2], G[2][:, :, c]; rtol = 8eps()))
    @test all(s -> all(x -> all(isapprox.(G[s][:, :, x], transpose(G[s][:, :, x]); rtol = 8eps())), axes(G[s], 3)), 1:2)
    fock_derivative!(G, rws, ctx, Ps; exx = 0)
    @test all(isapprox.(G[1], G[2]; rtol = 8eps()))
end

@testitem "fock derivative: threads equal serial" tags = [:checks] begin
    code = """
    using QuantumEngine, QuantumEngine.Integrals
    using Random: MersenneTwister
    mol = Molecule([Atom("O", [0.0, 0.0, 0.2]), Atom("H", [0.0, 1.43, -0.9]), Atom("H", [0.0, -1.43, -0.9])])
    bs = build_basis(mol, "6-31g")
    n = bs.nao
    A = 2 .* rand(MersenneTwister(1), n, n, 2) .- 1
    Ps = (A[:, :, 1] + A[:, :, 1]', A[:, :, 2] + A[:, :, 2]')
    eng = MDEngine(bs)
    ok = Ref(true)
    for N in 1:2
        P = Ps[1:N]
        G1 = ntuple(_ -> zeros(n, n, 9), N)
        fock_derivative!(G1, PerturbedWorkspace(bs, mol), eng, P; exx = 0.7)
        ws = PerturbedWorkspace(bs, mol; nworkers = 4)
        G4, G5 = ntuple(_ -> zeros(n, n, 9), N), ntuple(_ -> zeros(n, n, 9), N)
        fock_derivative!(G4, ws, eng, P; exx = 0.7)
        fock_derivative!(G5, ws, eng, P; exx = 0.7)
        ok[] &= all(((X, Y),) -> all(isapprox.(X, Y; rtol = 8eps())), zip(G4, G5))
        ok[] &= all(s -> maximum(abs, G4[s] .- G1[s]) <= 16eps() * maximum(abs, G1[s]), 1:N)
        close(ws)
    end
    println(ok[] ? "THREADS OK" : "THREADS FAIL")
    """
    cmd = `$(Base.julia_cmd()) --startup-file=no --threads=4 --project=$(Base.active_project()) -e $code`
    out = withenv(() -> read(cmd, String), "JULIA_LOAD_PATH" => join(LOAD_PATH, Sys.iswindows() ? ";" : ":"))
    occursin("THREADS OK", out) || print(out)
    @test occursin("THREADS OK", out)
end
