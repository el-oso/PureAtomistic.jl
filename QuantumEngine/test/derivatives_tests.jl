# First-derivative integrals of `Integrals`: the one-electron gradients, the contracted ERI
# gradient and the two density-fitting gradients against central differences, translational
# invariance, generic indexing, allocation and the errors.

# Central differences on water/6-31G* (spec, class (b)): per element,
# `|D − D_h| ≤ (4/3)|D_h − D_{h/2}| + 4 eps · max|f| / h`, the first term the Richardson estimate
# of the `h²/6 f'''` truncation and the second the rounding of the difference quotient.
@testmodule DerivRef begin
    using QuantumEngine
    using QuantumEngine.System: Atom, Molecule

    export displaced, central, fd_ok, H, aux_paths

    const H = 1.0e-4

    """The search path of the vendored placeholder of the oracle's def2-SVP-JKFIT."""
    aux_paths() = [joinpath(pkgdir(QuantumEngine), "test", "oracle", "basis")]

    """`mol` with atom `a` moved by `δ` along axis `k`."""
    function displaced(mol, a, k, δ)
        atoms = [
            Atom(x.symbol, n == a ? [x.position[i] + (i == k ? δ : 0.0) for i in 1:3] : collect(x.position))
                for (n, x) in enumerate(mol.atoms)
        ]
        return Molecule(atoms)
    end

    """
        central(f, mol, a, k) -> (D_h, D_h2, fmax)

    The central differences of `f(molecule)` at `h = H` and `h = H/2` for atom `a`, axis `k`, and
    the largest `|f|` over the four evaluations (`f` returns an array or a number).
    """
    function central(f, mol, a, k)
        fp, fm = f(displaced(mol, a, k, H)), f(displaced(mol, a, k, -H))
        fp2, fm2 = f(displaced(mol, a, k, H / 2)), f(displaced(mol, a, k, -H / 2))
        fmax = maximum(x -> maximum(abs, x), (fp, fm, fp2, fm2))
        return (fp .- fm) ./ (2H), (fp2 .- fm2) ./ H, fmax
    end

    """Whether `D` meets the class (b) bound against `(D_h, D_h2, fmax)` in every element."""
    function fd_ok(D, Dh, Dh2, fmax)
        ok = all(abs.(D .- Dh) .<= (4 / 3) .* abs.(Dh .- Dh2) .+ 4 * eps(Float64) * fmax / H)
        ok || println("FD bound fails: max |D − D_h| = ", maximum(abs, D .- Dh))
        return ok
    end
end

@testitem "derivatives: one-electron against finite differences" setup = [Fixtures, DerivRef] begin
    using QuantumEngine.Integrals: OneElectronWorkspace, overlap, kinetic, nuclear_attraction,
        overlap_gradient!, kinetic_gradient!, nuclear_attraction_gradient!
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g*")
    n = bs.nao
    ws = OneElectronWorkspace(bs)
    dX = (zeros(n, n), zeros(n, n), zeros(n, n))
    bad_S, bad_T, bad_V, bad_V_fixed = ntuple(_ -> Tuple{Int, Int}[], 4)
    for a in eachindex(mol.atoms), k in 1:3
        overlap_gradient!(dX, bs, a, ws)
        fd_ok(dX[k], central(m -> overlap(build_basis(m, "6-31g*")), mol, a, k)...) || push!(bad_S, (a, k))
        kinetic_gradient!(dX, bs, a, ws)
        fd_ok(dX[k], central(m -> kinetic(build_basis(m, "6-31g*")), mol, a, k)...) || push!(bad_T, (a, k))
        # With the operator derivative the nuclei move with the basis; without it they stay.
        nuclear_attraction_gradient!(dX, bs, mol, a, ws)
        fd_ok(dX[k], central(m -> nuclear_attraction(build_basis(m, "6-31g*"), m), mol, a, k)...) || push!(bad_V, (a, k))
        nuclear_attraction_gradient!(dX, bs, mol, a, ws; include_operator_derivative = false)
        fd_ok(dX[k], central(m -> nuclear_attraction(build_basis(m, "6-31g*"), mol), mol, a, k)...) || push!(bad_V_fixed, (a, k))
    end
    @test isempty(bad_S)
    @test isempty(bad_T)
    @test isempty(bad_V)
    @test isempty(bad_V_fixed)
end

# E₂ from `jk!` with every screen off on both sides, so that no screen makes E₂ jump with the
# geometry; the kernel's exponent and prefactor cuts remain, and the terms they drop are below
# exp(−45) relative, about seven orders under the 4 eps · max|f| / h term.
@testitem "derivatives: ERI contraction against finite differences" setup = [Fixtures, DerivRef] begin
    using QuantumEngine.Integrals: MDEngine, JKWorkspace, IntegralThresholds, jk!, ERIGradientWorkspace,
        eri_gradient_contract!
    using LinearAlgebra: dot
    using Random: MersenneTwister
    mol = Fixtures.water()
    th = IntegralThresholds{Float64}(schwarz = 0.0, density = 0.0, primitive = 0.0)
    bs = build_basis(mol, "6-31g*")
    n = bs.nao
    rng = MersenneTwister(14)
    sym(A) = (A + A') / 2
    P1, P2 = sym(rand(rng, n, n) .- 0.5), sym(rand(rng, n, n) .- 0.5)
    # (½ tr(Pt Jt), tr(P1 K1) [+ tr(P2 K2)]) at a geometry, Pt the total density.
    function parts(m, Ps)
        eng = MDEngine(build_basis(m, "6-31g*"); thresholds = th)
        Js = map(_ -> zeros(n, n), Ps)
        Ks = map(_ -> zeros(n, n), Ps)
        jk!(Js, Ks, JKWorkspace(eng), eng, Ps)
        return [dot(sum(Ps), sum(Js)) / 2, sum(dot(P, K) for (P, K) in zip(Ps, Ks))]
    end
    eng = MDEngine(bs; thresholds = th, deriv_order = 1)
    gws = ERIGradientWorkspace(eng)
    bad = Tuple{Int, Real, Int, Int}[]
    for (i, (Ps, c)) in enumerate((((P1,), 1 / 4), ((P1, P2), 1 / 2)))
        fd = [central(m -> parts(m, Ps), mol, a, k) for a in eachindex(mol.atoms), k in 1:3]
        for exx in (0, 0.25, 1)
            G = zeros(length(mol.atoms), 3)
            eri_gradient_contract!(G, gws, eng, Ps; exx)
            for a in eachindex(mol.atoms), k in 1:3
                Dh, Dh2, fmax = fd[a, k]
                E(v) = v[1] - exx * c * v[2]
                fd_ok(G[a, k], E(Dh), E(Dh2), fmax * (1 + exx * c)) || push!(bad, (i, exx, a, k))
            end
        end
    end
    @test isempty(bad)
end

@testitem "derivatives: RI against finite differences" setup = [Fixtures, DerivRef] begin
    using QuantumEngine.Integrals: RIContext, ERIWorkspace, three_center!, two_center,
        ri_three_center_gradient!, ri_two_center_gradient!
    using LinearAlgebra: dot
    using Random: MersenneTwister
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g*")
    aux = build_basis(mol, "oracle-def2-svp-jkfit"; paths = aux_paths())
    n, naux = bs.nao, aux.nao
    np = n * (n + 1) ÷ 2
    rng = MersenneTwister(15)
    # Nonnegative weights: the rounding term 4 eps · max|f| / h takes max|f| as the scale of the
    # summed terms, which a sum with cancelling signs would understate.
    Γ = rand(rng, np, naux)
    Γ2 = rand(rng, naux, naux)
    function f3(m)
        b, x = build_basis(m, "6-31g*"), build_basis(m, "oracle-def2-svp-jkfit"; paths = aux_paths())
        ctx = RIContext(b, x; memory_limit_bytes = 0)
        B = zeros(np, naux)
        three_center!(B, ERIWorkspace(ctx.eng, x), ctx.eng, x)
        return dot(Γ, B)
    end
    f2(m) = dot(Γ2, two_center(build_basis(m, "oracle-def2-svp-jkfit"; paths = aux_paths())))
    ctx = RIContext(bs, aux; deriv_order = 1)
    G3, G2 = zeros(3, 3), zeros(3, 3)
    ri_three_center_gradient!(G3, ctx, Γ)
    ri_two_center_gradient!(G2, ctx, Γ2)
    bad_3 = [(a, k) for a in 1:3 for k in 1:3 if !fd_ok(G3[a, k], central(f3, mol, a, k)...)]
    bad_2 = [(a, k) for a in 1:3 for k in 1:3 if !fd_ok(G2[a, k], central(f2, mol, a, k)...)]
    @test isempty(bad_3)
    @test isempty(bad_2)
end

# Class (b): `|Σ_atoms ∂X/∂R| ≤ 8 eps · N · S_abs`, N and S_abs the count and the absolute sum of
# the contributions the test adds. For S and T a contribution is one atom's derivative matrix; for
# V it is one atom's basis-function term (`include_operator_derivative = false`) or its operator
# term (the difference), since the operator term of a nucleus is large where it cancels inside
# that atom's derivative; for the ERI gradient it is one center's term of one shell quartet, from
# the quartet routine the contraction adds into `G`.
# The routines derive one center's term from the others (the bra of S and T from the ket, the bra
# term of V from the rest, B and D of an ERI quartet from A, C and the bra translation), so these
# sums are zero by construction: the item checks the signs of the assembly and the rounding. The
# finite-difference items check each atom's derivative on its own.
@testitem "derivatives: translational invariance" setup = [Fixtures] begin
    using QuantumEngine.Integrals: OneElectronWorkspace, overlap_gradient!, kinetic_gradient!,
        nuclear_attraction_gradient!, MDEngine, ERIGradientWorkspace, eri_gradient_contract!
    using QuantumEngine: Integrals
    using Random: MersenneTwister
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g*")
    n = bs.nao
    ws = OneElectronWorkspace(bs)
    na = length(mol.atoms)
    new3() = (zeros(n, n), zeros(n, n), zeros(n, n))
    # Each entry: the contributions of atom `a` to component `k`.
    parts(g!) = (a, k) -> (d = new3(); g!(d, a); (d[k],))
    function vparts(a, k)
        full, basis = new3(), new3()
        nuclear_attraction_gradient!(full, bs, mol, a, ws)
        nuclear_attraction_gradient!(basis, bs, mol, a, ws; include_operator_derivative = false)
        return (basis[k], full[k] .- basis[k])
    end
    bad_sum = Tuple{Int, Int}[]
    for (h, contributions) in enumerate(
            (parts((d, a) -> overlap_gradient!(d, bs, a, ws)), parts((d, a) -> kinetic_gradient!(d, bs, a, ws)), vparts),
        )
        for k in 1:3
            total, sabs, N = zeros(n, n), zeros(n, n), 0
            for a in 1:na, c in contributions(a, k)
                total .+= c
                sabs .+= abs.(c)
                N += 1
            end
            all(abs.(total) .<= 8 * eps(Float64) * N .* sabs) || push!(bad_sum, (h, k))
        end
    end
    @test isempty(bad_sum)
    eng = MDEngine(bs; deriv_order = 1)
    gws = ERIGradientWorkspace(eng)
    rng = MersenneTwister(16)
    P = rand(rng, n, n) .- 0.5
    P = P + P'
    bad_eri_sum = Tuple{Float64, Int}[]
    for (Ps, exx) in (((P,), 0.25), ((P, P'), 1.0))
        G = zeros(na, 3)
        eri_gradient_contract!(G, gws, eng, Ps; exx)
        N, sabs = 0, zeros(3)
        shells = bs.shells
        for a in eachindex(shells), b in 1:a, c in 1:a, d in 1:(c == a ? b : c)
            wt = (a == b ? 0.5 : 1.0) * (c == d ? 0.5 : 1.0) * ((a == c && b == d) ? 0.5 : 1.0)
            dA, dP, dC = Integrals._eri_quartet_gradient!(gws.scratch[1], eng, Ps, exx, 1.0, a, b, c, d, wt)
            N += 4
            sabs .+= abs.(dA) .+ abs.(dP .- dA) .+ abs.(dC) .+ abs.(dP .+ dC)
        end
        for k in 1:3
            abs(sum(G[:, k])) <= 8 * eps(Float64) * N * sabs[k] || push!(bad_eri_sum, (exx, k))
        end
    end
    @test isempty(bad_eri_sum)
end

@testitem "derivatives: generic indexing" setup = [Fixtures] begin
    using QuantumEngine.Integrals: OneElectronWorkspace, overlap_gradient!, kinetic_gradient!,
        nuclear_attraction_gradient!, MDEngine, ERIGradientWorkspace, eri_gradient_contract!, RIContext,
        ri_three_center_gradient!, ri_two_center_gradient!
    using OffsetArrays: OffsetArray
    using Random: MersenneTwister
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    aux = build_basis(mol, "oracle-def2-svp-jkfit"; paths = [joinpath(pkgdir(QuantumEngine), "test", "oracle", "basis")])
    n, naux = bs.nao, aux.nao
    np = n * (n + 1) ÷ 2
    rng = MersenneTwister(17)
    P = rand(rng, n, n) .- 0.5
    P = P + P'
    Γ = rand(rng, np, naux)
    Γ2 = rand(rng, naux, naux)
    off(A) = OffsetArray(copy(A), -2, 5)
    big(A) = (B = zeros(size(A) .+ 2); B[2:(end - 1), 2:(end - 1)] .= A; B)
    vw(B) = view(B, 2:(size(B, 1) - 1), 2:(size(B, 2) - 1))
    ws = OneElectronWorkspace(bs)
    bad_offset = Int[]
    bad_view = Int[]
    for (h, g!) in enumerate(
            (
                (d, a) -> overlap_gradient!(d, bs, a, ws), (d, a) -> kinetic_gradient!(d, bs, a, ws),
                (d, a) -> nuclear_attraction_gradient!(d, bs, mol, a, ws),
            )
        )
        ref = (zeros(n, n), zeros(n, n), zeros(n, n))
        g!(ref, 2)
        o = (off(ref[1]), off(ref[2]), off(ref[3]))
        foreach(x -> fill!(x, 7.0), o)
        g!(o, 2)
        all(parent(o[k]) == ref[k] for k in 1:3) || push!(bad_offset, h)
        bigs = (zeros(n + 2, n + 2), zeros(n + 2, n + 2), zeros(n + 2, n + 2))
        g!(map(vw, bigs), 2)
        all(parent(vw(bigs[k])) === bigs[k] && bigs[k][2:(end - 1), 2:(end - 1)] == ref[k] for k in 1:3) || push!(bad_view, h)
    end
    @test isempty(bad_offset)
    @test isempty(bad_view)
    eng = MDEngine(bs; deriv_order = 1)
    gws = ERIGradientWorkspace(eng)
    ctx = RIContext(bs, aux; deriv_order = 1)
    G0 = rand(rng, 3, 3)
    bad_offset_out = Int[]
    bad_view_out = Int[]
    for (h, run) in enumerate(
            (
                G -> eri_gradient_contract!(G, gws, eng, (P,); exx = 0.5),
                G -> eri_gradient_contract!(G, gws, eng, (off(P),); exx = 0.5),
                G -> eri_gradient_contract!(G, gws, eng, (vw(big(P)),); exx = 0.5),
                G -> ri_three_center_gradient!(G, ctx, Γ), G -> ri_three_center_gradient!(G, ctx, off(Γ)),
                G -> ri_three_center_gradient!(G, ctx, vw(big(Γ))), G -> ri_two_center_gradient!(G, ctx, Γ2),
                G -> ri_two_center_gradient!(G, ctx, off(Γ2)), G -> ri_two_center_gradient!(G, ctx, vw(big(Γ2))),
            )
        )
        ref = copy(G0)
        run(ref)
        o = off(G0)
        run(o)
        parent(o) == ref || push!(bad_offset_out, h)
        B = big(G0)
        run(vw(B))
        B[2:(end - 1), 2:(end - 1)] == ref || push!(bad_view_out, h)
    end
    @test isempty(bad_offset_out)
    @test isempty(bad_view_out)
    # The two-density form reads each density through its own axes too.
    ref = copy(G0)
    eri_gradient_contract!(ref, gws, eng, (P, 2P); exx = 1)
    o = copy(G0)
    eri_gradient_contract!(o, gws, eng, (off(P), vw(big(2P))); exx = 1)
    @test o == ref
end

# The sweep of `test/strict/check.jl` compiles no unkeyworded call of `eri_gradient_contract!`; the proof
# covers the call with the `exx` keyword in both precisions.
@testitem "derivatives: eri_gradient_contract! is allocation-free" tags = [:checks] setup = [Fixtures] begin
    using QuantumEngine.Integrals: MDEngine, ERIGradientWorkspace, eri_gradient_contract!
    using StrictModeTest
    mol = Fixtures.water()
    for T in (Float64, Float32)
        bs = build_basis(mol, "6-31g*", T)
        eng = MDEngine(bs; deriv_order = 1)
        gws = ERIGradientWorkspace(eng)
        G = zeros(T, 3, 3)
        P = fill(T(0.01), bs.nao, bs.nao)
        @test (@test_noalloc eri_gradient_contract!(G, gws, eng, (P,); exx = 0.25)) === G
        @test (@test_noalloc eri_gradient_contract!(G, gws, eng, (P, P); exx = 1)) === G
        @test all(isfinite, G)
    end
end

# Every worker count sums the same chunks in the same order; two different densities show a chunk job that mixes the spin channels up.
@testitem "derivatives: eri_gradient_contract! workers" setup = [Fixtures] begin
    using QuantumEngine.Integrals: MDEngine, ERIGradientWorkspace, eri_gradient_contract!
    eng = MDEngine(build_basis(Fixtures.water(), "6-31g", Float64); deriv_order = 1)
    same(a, b) = all(isapprox.(a, b; rtol = 8 * eps()))
    n = eng.basis.nao
    # Only the lower triangle of a density counts, for every worker count.
    Pa = [i >= j ? 1 / (1 + i - j) : 7.0 for i in 1:n, j in 1:n]
    Pb = [0.3 / (1 + (i - j)^2) for i in 1:n, j in 1:n]
    one, one2 = zeros(3, 3), zeros(3, 3)
    serial = ERIGradientWorkspace(eng)
    eri_gradient_contract!(one, serial, eng, (Pa,); exx = 0.25)
    eri_gradient_contract!(one2, serial, eng, (Pa, Pb); exx = 1)
    symmetric = zeros(3, 3)
    eri_gradient_contract!(symmetric, serial, eng, ([Pa[max(i, j), min(i, j)] for i in 1:n, j in 1:n],); exx = 0.25)
    @test same(one, symmetric)
    close(serial)
    @test_throws "integrals: nworkers must be in 1:24, got 25" ERIGradientWorkspace(eng; nworkers = 25)
    @test_throws "integrals: nworkers must be in 1:24, got 0" ERIGradientWorkspace(eng; nworkers = 0)
    for w in 2:min(4, Threads.nthreads(:default))
        gws = ERIGradientWorkspace(eng; nworkers = w)
        G, G2 = zeros(3, 3), zeros(3, 3)
        eri_gradient_contract!(G, gws, eng, (Pa,); exx = 0.25)
        eri_gradient_contract!(G2, gws, eng, (Pa, Pb); exx = 1)
        close(gws)
        close(gws)
        @test same(G, one)
        @test same(G2, one2)
        @test_throws ArgumentError eri_gradient_contract!(G, gws, eng, (Pa,); exx = 0.25)
    end
end

@testitem "derivatives: ri_three_center_gradient! workers" setup = [Fixtures] begin
    using QuantumEngine.Integrals: RIContext, ThreeCenterGradientWorkspace, ri_three_center_gradient!
    mol = Fixtures.water()
    bs, aux = build_basis(mol, "6-31g", Float64), build_basis(mol, "def2-universal-jkfit", Float64)
    ctx = RIContext(bs, aux; deriv_order = 1)
    Γ = [1 / (1 + abs(i - 2j)) for i in axes(ctx.B, 1), j in axes(ctx.B, 2)]
    reference = ri_three_center_gradient!(zeros(3, 3), ctx, Γ)
    one = ThreeCenterGradientWorkspace(ctx)
    serial = ri_three_center_gradient!(zeros(3, 3), one, Γ)
    close(one)
    @test maximum(abs, serial - reference) < 1.0e-12 * maximum(abs, reference)
    # A block of shells reads the leading columns of the weight.
    s, c = 3:4, aux.shells[3].ao_offset
    cols = (c + 1):aux.shells[5].ao_offset
    part = ri_three_center_gradient!(zeros(3, 3), ctx, Γ[:, cols]; shells = s)
    @test maximum(abs, ri_three_center_gradient!(zeros(3, 3), one, Γ[:, (c + 1):end]; shells = s) - part) < 1.0e-12 * maximum(abs, part)
    @test_throws "integrals: Γ is" ri_three_center_gradient!(zeros(3, 3), one, Γ[:, 1:2])
    @test_throws "integrals: shells 0:1 are not auxiliary shells" ri_three_center_gradient!(zeros(3, 3), one, Γ; shells = 0:1)
    @test_throws "integrals: nworkers must be in 1:24, got 0" ThreeCenterGradientWorkspace(ctx; nworkers = 0)
    for w in 2:min(4, Threads.nthreads(:default))
        ws = ThreeCenterGradientWorkspace(ctx; nworkers = w)
        @test all(isapprox.(ri_three_center_gradient!(zeros(3, 3), ws, Γ), serial; rtol = 8 * eps()))
        close(ws)
        @test_throws ArgumentError ri_three_center_gradient!(zeros(3, 3), ws, Γ)
    end
end

@testitem "derivatives: errors" setup = [Fixtures] begin
    using QuantumEngine.Integrals: OneElectronWorkspace, overlap_gradient!, kinetic_gradient!,
        nuclear_attraction_gradient!, MDEngine, ERIGradientWorkspace, eri_gradient_contract!, RIContext,
        ri_three_center_gradient!, ri_two_center_gradient!
    mol = Fixtures.water()
    for T in (Float64, Float32)
        bs = build_basis(mol, "6-31g", T)
        aux = build_basis(mol, "oracle-def2-svp-jkfit", T; paths = [joinpath(pkgdir(QuantumEngine), "test", "oracle", "basis")])
        n, naux = bs.nao, aux.nao
        np = n * (n + 1) ÷ 2
        # The derivative order of the engine and of the context.
        @test_throws "integrals: ERI gradients need an MDEngine built with deriv_order = 1" ERIGradientWorkspace(MDEngine(bs))
        ctx0 = RIContext(bs, aux)
        G = zeros(T, 3, 3)
        @test_throws "integrals: RI gradients need an RIContext built with deriv_order = 1" ri_three_center_gradient!(G, ctx0, zeros(T, np, naux))
        @test_throws "integrals: RI gradients need an RIContext built with deriv_order = 1" ri_two_center_gradient!(G, ctx0, zeros(T, naux, naux))
        # Sizes, atoms and workspaces.
        ws = OneElectronWorkspace(bs)
        d = (zeros(T, n, n), zeros(T, n, n), zeros(T, n, n))
        bad = (zeros(T, n, n), zeros(T, n, n), zeros(T, n - 1, n))
        @test_throws "integrals: dS is $(n - 1)×$(n), the basis has $(n) functions" overlap_gradient!(bad, bs, 1, ws)
        @test_throws "integrals: dT is $(n - 1)×$(n), the basis has $(n) functions" kinetic_gradient!(bad, bs, 1, ws)
        @test_throws "integrals: dV is $(n - 1)×$(n), the basis has $(n) functions" nuclear_attraction_gradient!(bad, bs, mol, 1, ws)
        @test_throws "integrals: atom must be ≥ 1, got 0" overlap_gradient!(d, bs, 0, ws)
        @test_throws "integrals: atom 4 is not an atom of the molecule, which has 3" nuclear_attraction_gradient!(d, bs, mol, 4, ws)
        eng = MDEngine(bs; deriv_order = 1)
        gws = ERIGradientWorkspace(eng)
        P = zeros(T, n, n)
        @test_throws "integrals: the ERIGradientWorkspace belongs to another engine" eri_gradient_contract!(G, gws, MDEngine(bs; deriv_order = 1), (P,); exx = 0)
        @test_throws "integrals: eri_gradient_contract! takes one or two densities, got 3" eri_gradient_contract!(G, gws, eng, (P, P, P); exx = 0)
        @test_throws "integrals: density 2 is 2×2, the basis has $(n) functions" eri_gradient_contract!(G, gws, eng, (P, P[1:2, 1:2]); exx = 0)
        @test_throws "integrals: G is 2×3, the basis sets have functions on atoms up to 3" eri_gradient_contract!(zeros(T, 2, 3), gws, eng, (P,); exx = 0)
        @test_throws "integrals: G is 3×2, the basis sets have functions on atoms up to 3" eri_gradient_contract!(zeros(T, 3, 2), gws, eng, (P,); exx = 0)
        ctx = RIContext(bs, aux; deriv_order = 1)
        @test_throws "integrals: Γ is 2×$(naux), the basis sets need $(np)×$(naux)" ri_three_center_gradient!(G, ctx, zeros(T, 2, naux))
        @test_throws "integrals: Γ2 is 2×2, the auxiliary basis has $(naux) functions" ri_two_center_gradient!(G, ctx, zeros(T, 2, 2))
        @test_throws "integrals: G is 2×3, the basis sets have functions on atoms up to 3" ri_two_center_gradient!(zeros(T, 2, 3), ctx, zeros(T, naux, naux))
    end
end
