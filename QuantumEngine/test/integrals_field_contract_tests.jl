# `field_gradient_contract!` against the polarization identity on `eri_gradient_contract!`, its
# screens, generic indexing, errors and threads.

@testmodule FieldContractRef begin
    using QuantumEngine
    using QuantumEngine.Integrals: MDEngine, ERIGradientWorkspace, FieldGradientWorkspace, IntegralThresholds,
        eri_gradient_contract!
    using Random: MersenneTwister

    export random_set, none, engines, identity_reference, quartet_abs_sums, PAIRS

    const PAIRS = ((1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3))

    """`(P0, P1, P2)`, each a tuple of `nch` symmetric arrays with entries of magnitude below 1."""
    function random_set(seed, n, nch)
        rng = MersenneTwister(seed)
        sym(A) = (A .+ permutedims(A, (2, 1, 3))) ./ 2
        mk(k) = ntuple(_ -> sym(2 .* rand(rng, n, n, k) .- 1), nch)
        P0 = map(A -> A[:, :, 1], mk(1))
        return (P0, mk(3), mk(6))
    end

    none() = IntegralThresholds{Float64}(schwarz = 0.0, density = 0.0, primitive = 0.0)

    function engines(bs; thresholds = none())
        eng = MDEngine(bs; thresholds, deriv_order = 1)
        return eng, ERIGradientWorkspace(eng), FieldGradientWorkspace(eng)
    end

    # The gradient of the energy form Q of the channel tuple `Ps`.
    function qgrad(eng, gws, natom, Ps, exx, coulomb)
        G = zeros(natom, 3)
        return eri_gradient_contract!(G, gws, eng, Ps; exx, coulomb)
    end

    # b(A, B) = Q[A + B] − Q[A] − Q[B] from three calls, A and B tuples of channel matrices.
    function bil(eng, gws, natom, A, B, exx, coulomb)
        return qgrad(eng, gws, natom, map(+, A, B), exx, coulomb) .- qgrad(eng, gws, natom, A, exx, coulomb) .-
            qgrad(eng, gws, natom, B, exx, coulomb)
    end

    """The six `b(P2_ij, P0) + b(P1_i, P1_j)` from the polarization identity, `natom × 3 × 6`."""
    function identity_reference(eng, gws, natom, (P0, P1, P2), exx, coulomb)
        R = zeros(natom, 3, 6)
        for (p, (i, j)) in enumerate(PAIRS)
            R[:, :, p] .= bil(eng, gws, natom, map(A -> A[:, :, p], P2), P0, exx, coulomb) .+
                bil(eng, gws, natom, map(A -> A[:, :, i], P1), map(A -> A[:, :, j], P1), exx, coulomb)
        end
        return R
    end

    """`(4 nq, Σ|contribution|)` of the quartet derivatives of the energy form of `Ps`, summed over the atoms, per axis."""
    function quartet_abs_sums(eng, gws, Ps, exx, coulomb)
        shells = eng.basis.shells
        sabs = zeros(3)
        N = 0
        for a in eachindex(shells), b in 1:a, c in 1:a, d in 1:(c == a ? b : c)
            wt = (a == b ? 0.5 : 1.0) * (c == d ? 0.5 : 1.0) * ((a == c && b == d) ? 0.5 : 1.0)
            dA, dP, dC = QuantumEngine.Integrals._eri_quartet_gradient!(gws.scratch[1], eng, Ps, exx, coulomb, a, b, c, d, wt)
            N += 4
            sabs .+= abs.(dA) .+ abs.(dP .- dA) .+ abs.(dC) .+ abs.(dP .+ dC)
        end
        return N, sabs
    end
end

# Each side is a sum of signed quartet contributions, whose rounding error is at most
# `8 eps N Σ|contribution|` (N the number of contributions, as in "derivatives: ERI contraction sums
# to zero"). The identity side adds the six Q terms of a pair (Q[A + B], Q[A], Q[B] for each of its
# two bilinear forms) and the field side one sum with the combined weights, so the bound is
# `8 eps N` times the sum of the six terms' `Σ|contribution|`, per axis.
@testitem "field contract: polarization identity" setup = [Fixtures, FieldContractRef] begin
    using QuantumEngine.Integrals: field_gradient_contract!
    cases = (
        ("water", Fixtures.water(), "sto-3g"), ("nh3+", Fixtures.nh3_cation(), "sto-3g"), ("water d", Fixtures.water(), "6-31g*"),
    )
    worst = Ref(0.0)
    bad = Tuple[]
    for (name, mol, basis) in cases, nch in (1, 2), exx in (0.0, 0.25, 1.0), coulomb in (0.0, 1.0)
        name == "water d" && (nch == 2 || exx != 0.25 || coulomb != 1.0) && continue
        bs = build_basis(mol, basis)
        eng, gws, fws = engines(bs)
        natom = length(mol.atoms)
        set = random_set(11, bs.nao, nch)
        P0, P1, P2 = set
        R = identity_reference(eng, gws, natom, set, exx, coulomb)
        G = zeros(natom, 3, 6)
        field_gradient_contract!(G, fws, eng, P0, P1, P2; exx, coulomb)
        for (p, (i, j)) in enumerate(PAIRS)
            a2, a0 = map(A -> A[:, :, p], P2), P0
            a1, b1 = map(A -> A[:, :, i], P1), map(A -> A[:, :, j], P1)
            terms = (map(+, a2, a0), a2, a0, map(+, a1, b1), a1, b1)
            N, sabs = 0, zeros(3)
            for Ps in terms
                n, s = quartet_abs_sums(eng, gws, Ps, exx, coulomb)
                N = n
                sabs .+= s
            end
            for k in 1:3
                tol = 8 * eps() * N * sabs[k]
                err = maximum(abs, G[:, k, p] .- R[:, k, p]; init = 0.0)
                worst[] = max(worst[], iszero(tol) ? 0.0 : err / tol)
                err <= tol || push!(bad, (name, nch, exx, coulomb, p, k, err, tol))
            end
        end
    end
    @info "field contract identity: worst error / bound" worst[]
    @test isempty(bad)
end

# Default thresholds skip a shell quartet whose Schwarz product, or that product times the largest
# density element of its blocks, is below `schwarz = density = 1e-12`; the integrals of such a
# quartet are below that bound, and the derivative of an integral is its shell quartet with one
# `l` raised, times at most `2 α_max + l_max`. The difference to the unscreened result is therefore
# at most the number of skipped quartets, times 1e-12, times that factor, times the largest weight of a
# quartet in the six sums (`16 max|P|²` per product pair, six terms), taking `max|P| = 1`. Two waters
# 16 bohr apart make the Schwarz screen skip (asserted).
@testitem "field contract: screens" setup = [Fixtures, FieldContractRef] begin
    using QuantumEngine.Integrals: field_gradient_contract!, IntegralThresholds
    w = Fixtures.water()
    far = [Atom(a.symbol, a.position .+ [0.0, 0.0, 16.0]) for a in w.atoms]
    mol = Molecule(vcat(w.atoms, far))
    bs = build_basis(mol, "sto-3g")
    natom = length(mol.atoms)
    P0, P1, P2 = random_set(5, bs.nao, 2)
    G0, Gs = zeros(natom, 3, 6), zeros(natom, 3, 6)
    eng0, _, fws0 = engines(bs)
    engs, _, fwss = engines(bs; thresholds = IntegralThresholds{Float64}())
    field_gradient_contract!(G0, fws0, eng0, P0, P1, P2; exx = 0.25)
    field_gradient_contract!(Gs, fwss, engs, P0, P1, P2; exx = 0.25)
    nsh = length(bs.shells)
    Q = engs.pairs.Q
    nskip = count(Q[a, b] * Q[c, d] < 1.0e-12 for a in 1:nsh for b in 1:a for c in 1:a for d in 1:(c == a ? b : c))
    @test nskip > 0
    amax = maximum(maximum(s.exponents) for s in bs.shells)
    lmax = maximum(s.l for s in bs.shells)
    bound = nskip * 1.0e-12 * (2amax + lmax) * 16 * 6
    diff = maximum(abs, Gs .- G0)
    @info "field contract screens: skipped quartets, difference, bound" nskip diff bound
    @test diff <= bound
    # One density of the first or second order at a time, with a zero-order density so small that a screen by it alone would drop every quartet. Each
    # skipped quartet has a product of integral bound and largest density below the threshold; `nall` counts all as skipped.
    nall, thr = count(true for a in 1:nsh for b in 1:a for c in 1:a for d in 1:(c == a ? b : c)), max(engs.thresholds.schwarz, engs.thresholds.density)
    for slot in 1:9
        A0, s = map(P -> 1.0e-6 .* P, P0), slot <= 3 ? 1.0 : 1.0e6
        A1, A2 = map(zero, P1), map(zero, P2)
        for σ in 1:2
            slot <= 3 ? (A1[σ][:, :, slot] = P1[σ][:, :, slot]) : (A2[σ][:, :, slot - 3] = s .* P2[σ][:, :, slot - 3])
        end
        fill!(G0, 0)
        fill!(Gs, 0)
        field_gradient_contract!(G0, fws0, eng0, A0, A1, A2; exx = 0.25)
        field_gradient_contract!(Gs, fwss, engs, A0, A1, A2; exx = 0.25)
        partner = 2 * maximum(P -> maximum(abs, P), slot <= 3 ? A1 : A0)
        @test maximum(abs, Gs .- G0) <= nall * thr * (2amax + lmax) * 16 * partner
        @test maximum(abs, G0) > 1.0e-2
    end
end

@testitem "field contract: generic and errors" setup = [Fixtures, FieldContractRef] begin
    using QuantumEngine.Integrals: field_gradient_contract!, FieldGradientWorkspace, MDEngine
    using OffsetArrays: OffsetArray
    mol = Fixtures.water()
    bs = build_basis(mol, "sto-3g")
    n = bs.nao
    eng, _, fws = engines(bs)
    P0, P1, P2 = random_set(3, n, 2)
    off(A) = OffsetArray(copy(A), ntuple(d -> (-2, 5, 3)[d], ndims(A)))
    # The array inside a frame of two extra rows and columns, as a view of its interior.
    function framed(A)
        B = zeros(n + 2, n + 2, size(A)[3:end]...)
        B[2:(n + 1), 2:(n + 1), ntuple(_ -> :, ndims(A) - 2)...] .= A
        return view(B, 2:(n + 1), 2:(n + 1), ntuple(_ -> :, ndims(A) - 2)...)
    end
    G0 = rand(3, 3, 6)
    ref = copy(G0)
    field_gradient_contract!(ref, fws, eng, P0, P1, P2; exx = 0.3)
    o = OffsetArray(copy(G0), -1, 4, 2)
    field_gradient_contract!(o, fws, eng, map(off, P0), map(off, P1), map(off, P2); exx = 0.3)
    @test parent(o) == ref
    B = zeros(5, 5, 6)
    B[2:4, 2:4, :] .= G0
    field_gradient_contract!(view(B, 2:4, 2:4, :), fws, eng, map(framed, P0), map(framed, P1), map(framed, P2); exx = 0.3)
    @test B[2:4, 2:4, :] == ref
    G = zeros(3, 3, 6)
    @test_throws "belongs to another engine" field_gradient_contract!(G, fws, MDEngine(bs; deriv_order = 1), P0, P1, P2; exx = 0)
    @test_throws "one or two spin channels" field_gradient_contract!(G, fws, eng, (P0[1], P0[1], P0[1]), (P1[1], P1[1], P1[1]), (P2[1], P2[1], P2[1]); exx = 0)
    @test_throws "P0 of channel 2" field_gradient_contract!(G, fws, eng, (P0[1], zeros(n - 1, n)), P1, P2; exx = 0)
    @test_throws "P1 of channel 1" field_gradient_contract!(G, fws, eng, P0, (zeros(n, n, 2), P1[2]), P2; exx = 0)
    @test_throws "P2 of channel 2" field_gradient_contract!(G, fws, eng, P0, P1, (P2[1], zeros(n, n, 5)); exx = 0)
    @test_throws "it needs at least 3×3×6" field_gradient_contract!(zeros(2, 3, 6), fws, eng, P0, P1, P2; exx = 0)
    @test_throws "it needs at least 3×3×6" field_gradient_contract!(zeros(3, 3, 5), fws, eng, P0, P1, P2; exx = 0)
    @test_throws "deriv_order = 1" FieldGradientWorkspace(MDEngine(bs))
    @test_throws "nworkers must be ≥ 1" FieldGradientWorkspace(eng; nworkers = 0)
end

@testitem "field contract: threads" tags = [:checks] begin
    code = """
    using QuantumEngine, QuantumEngine.Integrals
    using Random: MersenneTwister
    mol = Molecule([Atom("O", [0.0, 0.0, 0.2]), Atom("H", [0.0, 1.43, -0.9]), Atom("H", [0.0, -1.43, -0.9])])
    bs = build_basis(mol, "6-31g")
    n = bs.nao
    rng = MersenneTwister(1)
    sym(A) = (A .+ permutedims(A, (2, 1, 3))) ./ 2
    P0 = (sym(2 .* rand(rng, n, n, 1) .- 1)[:, :, 1],)
    P1 = (sym(2 .* rand(rng, n, n, 3) .- 1),)
    P2 = (sym(2 .* rand(rng, n, n, 6) .- 1),)
    eng = MDEngine(bs; deriv_order = 1)
    # A function, so that @allocated measures the call and not the dispatch on untyped globals.
    alloc(G, ws, eng, P0, P1, P2) = @allocated field_gradient_contract!(G, ws, eng, P0, P1, P2; exx = 0.25)
    G1 = zeros(3, 3, 6)
    field_gradient_contract!(G1, FieldGradientWorkspace(eng), eng, P0, P1, P2; exx = 0.25)
    ws = FieldGradientWorkspace(eng; nworkers = 4)
    G4, G5 = zeros(3, 3, 6), zeros(3, 3, 6)
    field_gradient_contract!(G4, ws, eng, P0, P1, P2; exx = 0.25)
    field_gradient_contract!(G5, ws, eng, P0, P1, P2; exx = 0.25)
    ok = G4 == G5 == G1
    alloc(G5, ws, eng, P0, P1, P2)
    ok &= iszero(alloc(G5, ws, eng, P0, P1, P2))
    close(ws)
    println(ok ? "THREADS OK" : "THREADS FAIL")
    """
    cmd = `$(Base.julia_cmd()) --startup-file=no --threads=4 --project=$(Base.active_project()) -e $code`
    out = withenv(() -> read(cmd, String), "JULIA_LOAD_PATH" => join(LOAD_PATH, Sys.iswindows() ? ";" : ":"))
    occursin("THREADS OK", out) || print(out)
    @test occursin("THREADS OK", out)
end
