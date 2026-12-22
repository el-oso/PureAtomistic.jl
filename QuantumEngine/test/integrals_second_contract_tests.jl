# The fixed-density second derivatives of `Integrals`: the ERI contraction against central
# differences of `eri_gradient_contract!` at fixed densities, its translational sum rule, its screen
# and its threads; the RI contraction against central differences of the RI gradient of the same
# energy; the one-electron contraction against central differences of the one-electron gradients;
# the nuclear repulsion Hessian in closed form; allocation, signatures and errors.

@testmodule SecondContract begin
    using QuantumEngine
    using QuantumEngine.Basis: basis_search_paths
    using QuantumEngine.Integrals: MDEngine, ERIGradientWorkspace, eri_gradient_contract!, RIContext, ERIWorkspace,
        three_center!, ri_three_center_gradient!, ri_two_center_gradient!, OneElectronWorkspace, overlap_gradient!,
        kinetic_gradient!, nuclear_attraction_gradient!, pair_index
    using LinearAlgebra: Diagonal
    using StrictMode: @strict_policy

    export symmetric_random, eri_gradient, ri_gradient, one_electron_gradient, aux_basis, as_vector

    symmetric_random(rng, n) = (A = rand(rng, n, n) .- 0.5; (A .+ A') ./ 2)

    """The gradient matrix `G[atom, k]` as the vector of coordinates `3(atom − 1) + k`."""
    as_vector(G) = vec(permutedims(G))

    """`eri_gradient_contract!` on `mol`/`basis` at the densities `Ps` held fixed, as a vector."""
    function eri_gradient(mol, basis, Ps; exx, coulomb = 1)
        e = MDEngine(build_basis(mol, basis); deriv_order = 1)
        G = zeros(length(mol.atoms), 3)
        eri_gradient_contract!(G, ERIGradientWorkspace(e), e, Ps; exx, coulomb)
        return as_vector(G)
    end

    const ORACLE_PATHS = [joinpath(pkgdir(QuantumEngine), "test", "oracle", "basis")]
    aux_basis(mol, name) = build_basis(mol, name; paths = vcat(basis_search_paths(), ORACLE_PATHS))

    """
        ri_gradient(mol, basis, auxname, Xs; exx, coulomb) -> (g, κ)

    The gradient of the density-fitted energy of `ri_hessian_contract!` at the orbital factors `Xs`
    held fixed, from the weights `Γ` and `Γ₂` formed here with dense algebra and
    `ri_three_center_gradient!` and `ri_two_center_gradient!`, and the condition number `κ` of the
    metric.
    """
    function ri_gradient(mol, basis, auxname, Xs; exx, coulomb)
        bs = build_basis(mol, basis)
        aux = aux_basis(mol, auxname)
        ctx = RIContext(bs, aux; deriv_order = 1)
        n, naux = bs.nao, aux.nao
        np = n * (n + 1) ÷ 2
        B = zeros(np, naux)
        three_center!(B, ERIWorkspace(ctx.eng, aux), ctx.eng, aux)
        Vplus = ctx.metric_vectors * Diagonal(ctx.inv_metric) * ctx.metric_vectors'
        Vminus = ctx.Vinvhalf * ctx.Vinvhalf
        N = length(Xs)
        P = (N == 1 ? 2.0 : 1.0) * sum(X * X' for X in Xs)
        pp = [μ == ν ? P[μ, ν] : 2P[μ, ν] for μ in 1:n for ν in 1:μ]
        d = Vplus * (B' * pp)
        Γ = coulomb * pp * d'
        Γ2 = -coulomb / 2 * d * d'
        w = N == 1 ? exx : exx / 2
        unpack(v) = [v[pair_index(max(μ, ν), min(μ, ν))] for μ in 1:n, ν in 1:n]
        for X in Xs
            no = size(X, 2)
            R = zeros(no, no, naux)
            for A in 1:naux
                R[:, :, A] = X' * unpack(B[:, A]) * X
            end
            D = reshape(R, no^2, naux) * Vminus
            Γ2 += w * D' * D
            for A in 1:naux
                M = X * reshape(D[:, A], no, no) * X'
                for μ in 1:n, ν in 1:μ
                    Γ[pair_index(μ, ν), A] -= (μ == ν ? 2 : 4) * w * M[μ, ν]
                end
            end
        end
        G = zeros(length(mol.atoms), 3)
        ri_three_center_gradient!(G, ctx, Γ)
        ri_two_center_gradient!(G, ctx, Γ2)
        κ = maximum(ctx.metric_values) / minimum(ctx.metric_values)
        close(ctx)
        return as_vector(G), κ
    end

    """`Σ P ∂h − Σ W ∂S` on `mol`/`basis` at `P` and `W` held fixed, as a vector."""
    function one_electron_gradient(mol, basis, P, W)
        bs = build_basis(mol, basis)
        n = bs.nao
        ow = OneElectronWorkspace(bs)
        g = zeros(3length(mol.atoms))
        d = (zeros(n, n), zeros(n, n), zeros(n, n))
        for a in eachindex(mol.atoms)
            overlap_gradient!(d, bs, a, ow)
            for k in 1:3
                g[3(a - 1) + k] -= sum(W .* d[k])
            end
            kinetic_gradient!(d, bs, a, ow)
            for k in 1:3
                g[3(a - 1) + k] += sum(P .* d[k])
            end
            nuclear_attraction_gradient!(d, bs, mol, a, ow)
            for k in 1:3
                g[3(a - 1) + k] += sum(P .* d[k])
            end
        end
        return g
    end

    @strict_policy (:typestable, :noboxing)
    @strict_policy :noalloc only = r"!$"
end

# Against `fd_reference` of central differences of `eri_gradient_contract!` at h = 1e-3, 2e-3, 4e-3
# with the densities held, on water/STO-3G and, for one density, on H3O+/STO-3G, whose quartets on
# four atoms take three evaluations. The rounding `δ` of one gradient component is taken as `64 eps`
# times the largest gradient component; the measured largest `|H − R| / bound` is 0.16.
@testitem "eri hessian contract: fd of gradient contract" setup = [Fixtures, FDHessian, SecondContract] begin
    using QuantumEngine.Integrals: MDEngine, ERIHessianWorkspace, eri_hessian_contract!
    using Random: MersenneTwister
    mol = Fixtures.water()
    bs = build_basis(mol, "sto-3g")
    n = bs.nao
    rng = MersenneTwister(7)
    P1, P2 = symmetric_random(rng, n), symmetric_random(rng, n)
    eng = MDEngine(bs)
    ws = ERIHessianWorkspace(eng)
    h = 1.0e-3
    worst = Ref(0.0)
    m4 = Fixtures.h3o_plus()
    b4 = build_basis(m4, "sto-3g")
    e4 = MDEngine(b4)
    cases = (
        (mol, eng, ws, (P1,), 0.0), (mol, eng, ws, (P1,), 1.0), (mol, eng, ws, (P1, P2), 0.0), (mol, eng, ws, (P1, P2), 1.0),
        (m4, e4, ERIHessianWorkspace(e4), (symmetric_random(rng, b4.nao),), 1.0),
    )
    for (m0, en, w, Ps, exx) in cases
        nc = 3 * length(m0.atoms)
        H = zeros(nc, nc)
        @test eri_hessian_contract!(H, w, en, Ps; exx) === H
        g(m) = (0.0, eri_gradient(m, "sto-3g", Ps; exx))
        D = map(s -> fd_hessian(g, m0; h = s)[1], (h, 2h, 4h))
        δ = 64 * eps(Float64) * maximum(abs, g(m0)[2])
        R, bound = fd_reference(D..., δ, h)
        @test all(abs.(H .- R) .<= bound)
        worst[] = max(worst[], maximum(abs.(H .- R) ./ bound))
    end
    println("eri hessian contract: largest |H − R| / bound = ", worst[])
end

# Every row block sums to zero over the column atoms: the blocks of the fixed atom of each quartet
# come from translational invariance, so the sums vanish to rounding, `16 eps ‖H‖` (Frobenius).
@testitem "eri hessian contract: translational sum rule" setup = [Fixtures, SecondContract] begin
    using QuantumEngine.Integrals: MDEngine, ERIHessianWorkspace, eri_hessian_contract!
    using LinearAlgebra: norm
    using Random: MersenneTwister
    mol = Fixtures.water()
    na = length(mol.atoms)
    bs = build_basis(mol, "sto-3g")
    rng = MersenneTwister(11)
    P1, P2 = symmetric_random(rng, bs.nao), symmetric_random(rng, bs.nao)
    eng = MDEngine(bs)
    ws = ERIHessianWorkspace(eng)
    for (Ps, exx) in (((P1,), 0.25), ((P1, P2), 1.0))
        H = eri_hessian_contract!(zeros(3na, 3na), ws, eng, Ps; exx)
        sums = [sum(H[3(a - 1) + k, 3(b - 1) + l] for b in 1:na) for a in 1:na, k in 1:3, l in 1:3]
        @test all(abs.(sums) .<= 16 * eps(Float64) * norm(H))
    end
end

# The chunked path with two workers (one thread each) on water/STO-3G: the 12 fixed chunks are folded
# in the same order as in the serial path, so the result agrees to the rounding of a repeat, 8 eps.
@testitem "eri hessian contract: two workers" setup = [Fixtures, SecondContract] begin
    using QuantumEngine.Integrals: MDEngine, ERIHessianWorkspace, eri_hessian_contract!
    using Random: MersenneTwister
    if Threads.nthreads() >= 2
        mol = Fixtures.water()
        na = length(mol.atoms)
        bs = build_basis(mol, "sto-3g")
        P = symmetric_random(MersenneTwister(12), bs.nao)
        eng = MDEngine(bs)
        H1 = eri_hessian_contract!(zeros(3na, 3na), ERIHessianWorkspace(eng), eng, (P,); exx = 0.5)
        ws2 = ERIHessianWorkspace(eng; nworkers = 2)
        H2 = eri_hessian_contract!(zeros(3na, 3na), ws2, eng, (P,); exx = 0.5)
        close(ws2)
        @test all(isapprox.(H2, H1; rtol = 8eps()))
    else
        @test_skip "needs two threads"
    end
end

# The Schwarz and density screens at their cut (1e-17 with the default thresholds), against every
# quartet kept (thresholds 0), on a water dimer 6 Å apart/STO-3G at its SCF density: the contribution
# they drop is at most `eps ‖H‖` (measured 0.13 `eps ‖H‖`).
@testitem "eri hessian contract: screen" setup = [Fixtures, SecondContract] begin
    using QuantumEngine.Integrals: MDEngine, IntegralThresholds, ERIHessianWorkspace, eri_hessian_contract!
    using QuantumEngine.SCF: run_scf, RestrictedReference, HartreeFock, PackedJK
    using QuantumEngine.Units: ANGSTROM_TO_BOHR
    using LinearAlgebra: norm
    w = Fixtures.water()
    shift = [0.0, 0.0, 6.0 * ANGSTROM_TO_BOHR]
    mol = Molecule(vcat(w.atoms, [Atom(a.symbol, collect(a.position) .+ shift) for a in w.atoms]))
    na = length(mol.atoms)
    bs = build_basis(mol, "sto-3g")
    P = run_scf(RestrictedReference(), mol, bs, HartreeFock(PackedJK())).density[1]
    ref = MDEngine(bs; thresholds = IntegralThresholds{Float64}(schwarz = 0.0, density = 0.0))
    H0 = eri_hessian_contract!(zeros(3na, 3na), ERIHessianWorkspace(ref), ref, (P,); exx = 1)
    eng = MDEngine(bs)
    ws = ERIHessianWorkspace(eng)
    H = eri_hessian_contract!(zeros(3na, 3na), ws, eng, (P,); exx = 1)
    @test ws.nschwarz + ws.ndensity > 0
    dropped = maximum(abs.(H .- H0))
    println("eri hessian contract: screened ", ws.nschwarz, " + ", ws.ndensity, " quartets, dropped ", dropped, " = ", dropped / (eps(Float64) * norm(H0)), " eps ‖H‖")
    @test dropped <= eps(Float64) * norm(H0)
end

# Against `fd_reference` of central differences of the RI gradient of the same energy (built in the
# test from `ri_three_center_gradient!` and `ri_two_center_gradient!`) with the orbital factors held,
# on every RI path, restricted and (RIJK) unrestricted.
#
# The tolerance is that of the reference, not of the analytic value. The reference divides gradients
# by the step, and the rounding `δ` of one gradient component is what `fd_reference` charges for.
# The test gradient applies the pseudo-inverse of the metric `V` to fitted vectors, so its relative
# rounding is about `eps κ(V)`; hence `δ = eps κ(V) max|g|`, an allowance for the reference only.
#
# With STO-3G as the auxiliary set the metric is well conditioned: that item uses the tolerance of the
# other contractions, `δ = 64 eps max|g|`, and catches an error in any term, the metric derivative
# included. The fitting sets are ill conditioned (`κ` near 1e6 for oracle-def2-svp-jkfit, 5e11 for
# def2-universal-jkfit, measured), so their item takes `δ = eps κ max|g|`, which only checks that the
# contraction runs and agrees on such metrics. Both items print `κ` and the measured largest
# `|H − R|` against the allowed bound.
@testmodule RIHessianFD begin
    using Test, QuantumEngine
    using QuantumEngine.Integrals: RIContext, RIHessianWorkspace, ri_hessian_contract!
    using Random: MersenneTwister
    using ..Fixtures, ..FDHessian, ..SecondContract
    function check(auxname, h, δfactor)
        mol = Fixtures.water()
        na = length(mol.atoms)
        bs = build_basis(mol, "sto-3g")
        n = bs.nao
        rng = MersenneTwister(5)
        Xa, Xb = rand(rng, n, 3) .- 0.5, rand(rng, n, 2) .- 0.5
        cases = (((Xa,), 1.0, 0.0), ((Xa,), 0.0, 1.0), ((Xa,), 1.0, 1.0), ((Xa, Xb), 1.0, 1.0))
        ctx = RIContext(bs, SecondContract.aux_basis(mol, auxname))
        ws = RIHessianWorkspace(ctx, 3)
        worst, κmax = 0.0, 0.0
        for (Xs, coulomb, exx) in cases
            H = zeros(3na, 3na)
            @test ri_hessian_contract!(H, ctx, ws, Xs; exx, coulomb) === H
            g(m) = (0.0, SecondContract.ri_gradient(m, "sto-3g", auxname, Xs; exx, coulomb)[1])
            D = map(s -> FDHessian.fd_hessian(g, mol; h = s)[1], (h, 2h, 4h))
            g0, κ = SecondContract.ri_gradient(mol, "sto-3g", auxname, Xs; exx, coulomb)
            R, bound = FDHessian.fd_reference(D..., eps(Float64) * δfactor(κ) * maximum(abs, g0), h)
            @test all(abs.(H .- R) .<= bound)
            worst = max(worst, maximum(abs.(H .- R) ./ bound))
            κmax = max(κmax, κ)
        end
        close(ctx)
        println("ri hessian contract: ", auxname, " κ = ", κmax, ", largest |H − R| / allowed = ", worst)
        return nothing
    end
end

@testitem "ri hessian contract: fd" setup = [Fixtures, FDHessian, SecondContract, RIHessianFD] begin
    RIHessianFD.check("sto-3g", 1.0e-3, κ -> 64)
end

@testitem "ri hessian contract: fd ill-conditioned" setup = [Fixtures, FDHessian, SecondContract, RIHessianFD] begin
    RIHessianFD.check("def2-universal-jkfit", 1.0e-2, κ -> κ)
end

# The second ill-conditioned auxiliary basis runs in the full suite, not on every push.
@testitem "ri hessian contract: fd ill-conditioned, oracle basis" setup = [Fixtures, FDHessian, SecondContract, RIHessianFD] begin
    RIHessianFD.check("oracle-def2-svp-jkfit", 1.0e-3, κ -> κ)
end
# Against `fd_reference` of central differences of `Σ P ∂h − Σ W ∂S` at h = 1e-3, 2e-3, 4e-3 with
# `P` and `W` held, `δ = 64 eps` times the largest gradient component.
@testitem "one-electron hessian contract: fd" setup = [Fixtures, FDHessian, SecondContract] begin
    using QuantumEngine.Integrals: HessianWorkspace, one_electron_hessian_contract!
    using Random: MersenneTwister
    mol = Fixtures.water()
    na = length(mol.atoms)
    bs = build_basis(mol, "sto-3g")
    rng = MersenneTwister(3)
    P, W = symmetric_random(rng, bs.nao), symmetric_random(rng, bs.nao)
    H = zeros(3na, 3na)
    @test one_electron_hessian_contract!(H, HessianWorkspace(bs), bs, mol, P, W) === H
    g(m) = (0.0, one_electron_gradient(m, "sto-3g", P, W))
    h = 1.0e-3
    D = map(s -> fd_hessian(g, mol; h = s)[1], (h, 2h, 4h))
    R, bound = fd_reference(D..., 64 * eps(Float64) * maximum(abs, g(mol)[2]), h)
    @test all(abs.(H .- R) .<= bound)
    println("one-electron hessian contract: largest |H − R| / bound = ", maximum(abs.(H .- R) ./ bound))
end

# Two unit charges a distance r apart along z: the zz entries are 2/r³ on each atom and −2/r³ across,
# the xx and yy entries −1/r³ and 1/r³, within 4 eps of each; a point charge adds to its atom's block
# alone.
@testitem "nuclear repulsion hessian: closed form" begin
    using QuantumEngine.Integrals: nuclear_repulsion_hessian!
    using StaticArrays: SVector
    r = 1.7
    mol = Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, r])])
    H = nuclear_repulsion_hessian!(zeros(6, 6), mol)
    ref = zeros(6, 6)
    for (k, c) in ((1, -1.0), (2, -1.0), (3, 2.0))
        ref[k, k] = ref[3 + k, 3 + k] = c / r^3
        ref[k, 3 + k] = ref[3 + k, k] = -c / r^3
    end
    @test all(abs.(H .- ref) .<= 4 * eps(Float64) .* abs.(ref))
    pc = Molecule([Atom("H", [0.0, 0.0, 0.0])]; point_charges = [PointCharge(-1.0, SVector(0.0, 0.0, r))])
    Hp = nuclear_repulsion_hessian!(zeros(3, 3), pc)
    @test all(abs.(Hp .+ ref[1:3, 1:3]) .<= 4 * eps(Float64) .* abs.(ref[1:3, 1:3]))
    @test_throws "integrals: H is 5×6, the molecule needs 6×6" nuclear_repulsion_hessian!(zeros(5, 6), mol)
    @test_throws "integrals: atoms 1 and 2 coincide" nuclear_repulsion_hessian!(zeros(6, 6), Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, 0.0])]))
end

@testitem "second contract: generic indexing and errors" setup = [Fixtures, SecondContract] begin
    using QuantumEngine.Integrals: MDEngine, ERIHessianWorkspace, eri_hessian_contract!, RIContext, RIHessianWorkspace,
        ri_hessian_contract!, HessianWorkspace, one_electron_hessian_contract!, nuclear_repulsion_hessian!
    using OffsetArrays: OffsetArray
    using Random: MersenneTwister
    mol = Fixtures.water()
    bs = build_basis(mol, "sto-3g")
    n = bs.nao
    rng = MersenneTwister(2)
    P, W = symmetric_random(rng, n), symmetric_random(rng, n)
    X = rand(rng, n, 2) .- 0.5
    eng = MDEngine(bs)
    ews = ERIHessianWorkspace(eng)
    ctx = RIContext(bs, aux_basis(mol, "def2-universal-jkfit"))
    rws = RIHessianWorkspace(ctx, 2)
    hw = HessianWorkspace(bs)
    off(A) = OffsetArray(copy(A), -3, 4)
    fills = (
        (H, M, Y) -> eri_hessian_contract!(H, ews, eng, (M,); exx = 0.5),
        (H, M, Y) -> ri_hessian_contract!(H, ctx, rws, (Y,); exx = 1),
        (H, M, Y) -> one_electron_hessian_contract!(H, hw, bs, mol, M, M),
        (H, M, Y) -> nuclear_repulsion_hessian!(H, mol),
    )
    for f in fills
        ref = f(zeros(9, 9), P, X)
        O = f(off(zeros(9, 9)), off(P), off(X))
        @test all(isapprox.(parent(O), ref; rtol = 8eps()))
        big = fill(7.0, 11, 11)
        big[2:10, 2:10] .= 0.0
        f(view(big, 2:10, 2:10), view(copy(P), :, :), view(copy(X), :, :))
        @test all(isapprox.(big[2:10, 2:10], ref; rtol = 8eps())) && isapprox(big[1, 1], 7.0; rtol = 8eps()) && isapprox(big[11, 11], 7.0; rtol = 8eps())
    end
    @test_throws "integrals: H is 6×6, it must be 3N × 3N with N ≥ 3 atoms" eri_hessian_contract!(zeros(6, 6), ews, eng, (P,); exx = 1)
    @test_throws "integrals: eri_hessian_contract! takes one or two densities, got 3" eri_hessian_contract!(zeros(9, 9), ews, eng, (P, P, P); exx = 1)
    @test_throws "integrals: density 2 is $(n - 1)×$(n), the basis has $(n) functions" eri_hessian_contract!(zeros(9, 9), ews, eng, (P, P[2:end, :]); exx = 1)
    @test_throws "integrals: the ERIHessianWorkspace belongs to another engine" eri_hessian_contract!(zeros(9, 9), ews, MDEngine(bs), (P,); exx = 1)
    @test_throws "integrals: nworkers must be in 1:12, got 0" ERIHessianWorkspace(eng; nworkers = 0)
    @test_throws "above memory_limit_bytes = 1" ERIHessianWorkspace(eng; memory_limit_bytes = 1)
    @test_throws "integrals: orbital factor 1 has 2 columns, above nocc_max = 1" ri_hessian_contract!(zeros(9, 9), ctx, RIHessianWorkspace(ctx, 1), (X,); exx = 1)
    @test_throws "integrals: orbital factor 1 is $(n - 1)×2, the basis has $(n) functions" ri_hessian_contract!(zeros(9, 9), ctx, rws, (X[2:end, :],); exx = 1)
    @test_throws "integrals: ri_hessian_contract! takes one or two orbital factors, got 3" ri_hessian_contract!(zeros(9, 9), ctx, rws, (X, X, X); exx = 1)
    @test_throws "above memory_limit_bytes = 1" RIHessianWorkspace(ctx, 2; memory_limit_bytes = 1)
    @test_throws "integrals: nocc_max must be ≥ 0, got -1" RIHessianWorkspace(ctx, -1)
    @test_throws "integrals: H is 6×6, the molecule needs 9×9" one_electron_hessian_contract!(zeros(6, 6), hw, bs, mol, P, W)
    @test_throws "integrals: matrix 2 is $(n - 1)×$(n), the basis has $(n) functions" one_electron_hessian_contract!(zeros(9, 9), hw, bs, mol, P, W[2:end, :])
    @test_throws "integrals: the workspace holds l ≤ 1, the basis has a shell with l = 2" one_electron_hessian_contract!(
        zeros(9, 9), hw, build_basis(mol, "6-31g*"), mol, zeros(build_basis(mol, "6-31g*").nao, build_basis(mol, "6-31g*").nao),
        zeros(build_basis(mol, "6-31g*").nao, build_basis(mol, "6-31g*").nao)
    )
    @test_throws "integrals: the ERIHessianWorkspace is in use by another call; a workspace serves one call at a time" begin
        @atomic ews.busy = true
        try
            eri_hessian_contract!(zeros(9, 9), ews, eng, (P,); exx = 1)
        finally
            @atomic ews.busy = false
        end
    end
    close(ews)
    close(ctx)
end

# The threaded ERI contraction at 4 workers against the serial one, within 8 eps, in a child process with
# four threads.
@testitem "eri hessian contract: threads equal serial" tags = [:checks] begin
    using QuantumEngine
    child = joinpath(pkgdir(QuantumEngine), "test", "threads", "second_contract_child.jl")
    cmd = `$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) $child`
    env = ("JULIA_NUM_THREADS" => "4", "JULIA_LOAD_PATH" => join(LOAD_PATH, Sys.iswindows() ? ";" : ":"))
    buf = IOBuffer()
    run(pipeline(ignorestatus(addenv(cmd, env...)); stdout = buf, stderr = buf))
    out = String(take!(buf))
    ok = occursin("DONE eri hessian threads\n", out) && !occursin("FAIL", out)
    ok || print(out)
    @test ok
end
