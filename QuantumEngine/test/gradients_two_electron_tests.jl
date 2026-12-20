# The two-electron gradient of `Gradients` on every J/K path of the SCF: the `coulomb` keyword of the ERI
# gradient, the auxiliary-shell blocks of the RI kernels, the exchange convention of the fitted
# energy, the exact paths against Taylor numbers, every path against central differences of the
# energy the SCF's own builder evaluates at fixed orbitals, the blocked form, an open shell, Float32,
# generic indexing, the errors and the StrictMode policy.

@testmodule TwoElectron begin
    using QuantumEngine
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.Units: ANGSTROM_TO_BOHR
    using QuantumEngine.SCF: SCFState, SCFOptions, resume_scf, HartreeFock, fock_builder, fock!, exact_exchange,
        RestrictedReference, UnrestrictedReference, DirectJK, PackedJK, RIJ, RIJK, RIK
    using QuantumEngine.Gradients: TwoElectronGradientWorkspace, two_electron_gradient!
    using QuantumEngine.Basis: basis_search_paths

    export PATHS, PATH_AUX, aux_for, path_of, converged, fixed_components, fixed_energy, gradient_of, oh_radical, fd_check

    const PATHS = (:direct, :packed, :rij, :rijk, :rik)
    const PATH_AUX = (
        (:direct, "def2-universal-jkfit"), (:packed, "def2-universal-jkfit"), (:rij, "def2-universal-jkfit"), (:rijk, "def2-universal-jkfit"), (:rik, "def2-universal-jkfit"),
        (:rij, "oracle-def2-svp-jkfit"), (:rijk, "oracle-def2-svp-jkfit"), (:rik, "oracle-def2-svp-jkfit"),
    )

    # The fitting sets: the universal def2 set and the second, well-conditioned set of the oracle capture.
    const ORACLE_PATHS = [joinpath(pkgdir(QuantumEngine), "test", "oracle", "basis")]
    aux_for(mol, T = Float64; auxname = "def2-universal-jkfit") = build_basis(mol, auxname, T; paths = vcat(basis_search_paths(), ORACLE_PATHS))

    function path_of(name::Symbol, mol, aux = aux_for(mol))
        name === :direct && return DirectJK()
        name === :packed && return PackedJK()
        name === :rij && return RIJ(aux)
        name === :rijk && return RIJK(aux)
        name === :rik && return RIK(aux)
        error("path_of: unknown path $name")
    end

    """
        oh_radical() -> Molecule{Float64}

    The doublet OH radical along z, O at the origin and H at 0.9697 Å (the experimental bond length
    of the ground state, NIST diatomic constants), in bohr.
    """
    oh_radical() = Molecule([Atom("O", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, 0.9697 * ANGSTROM_TO_BOHR])]; multiplicity = 2)

    """
        converged(mol, name; ref, basis, aux) -> (scf, builder, bs)

    The run of `HartreeFock(path_of(name, mol))` at tight tolerances, its result and its (closed) builder.
    """
    function converged(mol, name::Symbol; ref = RestrictedReference(), basis = "6-31g", auxname = "def2-universal-jkfit", aux = aux_for(mol; auxname))
        bs = build_basis(mol, basis)
        # The fitted exchange of `RIJK` and `RIK` applies a metric inverse, which turns the 1e-16
        # rounding of the orbitals into an energy change (2.6e-11 Ha measured without the relative
        # metric cutoff), so those paths converge `|ΔE|` to 1e-10. The other paths converge to 1e-12.
        etol = name in (:rijk, :rik) ? 1.0e-10 : 1.0e-12
        opts = SCFOptions(max_iterations = 200, energy_tol = etol, commutator_tol = 1.0e-9, density_tol = 1.0e-10)
        st = SCFState(ref, mol, bs, HartreeFock(path_of(name, mol, aux)); options = opts)
        scf = try
            resume_scf(st)
        finally
            close(st)
        end
        return scf, st.builder, bs
    end

    """
        fixed_energy(mol, name, ref, scf; basis, aux_name, a_x) -> Float64

    `coulomb + a_x · exchange` of the SCF builder of path `name` on `mol` (its basis functions and
    auxiliary functions at the geometry of `mol`), evaluated by `fock!` at the density, orbitals and
    occupations of `scf`: the energy `two_electron_gradient!` differentiates.
    """
    function fixed_components(mol, name::Symbol, ref, scf; basis = "6-31g", auxname = "def2-universal-jkfit")
        bs = build_basis(mol, basis)
        n = bs.nao
        z = zeros(n, n)
        method = HartreeFock(path_of(name, mol, aux_for(mol; auxname)))
        b = if name in (:rijk, :rik)
            fock_builder(method, ref, bs, mol, z, z; nworkers = 1, memory_limit_bytes = 512_000_000, max_occupied = n)
        else
            fock_builder(method, ref, bs, mol, z, z; nworkers = 1, memory_limit_bytes = 512_000_000)
        end
        try
            return fock!(map(similar, scf.density), b, scf.density, scf.mo_coefficients, scf.occupations)
        finally
            close(b)
        end
    end

    function fixed_energy(mol, name::Symbol, ref, scf; a_x = 1.0, kw...)
        c = fixed_components(mol, name, ref, scf; kw...)
        return c.coulomb + a_x * c.exchange
    end

    function moved(mol, a, k, s)
        atoms = [Atom(x.symbol, [x.position[i] + (n == a && i == k ? s : 0.0) for i in 1:3]) for (n, x) in enumerate(mol.atoms)]
        return Molecule(atoms; multiplicity = mol.multiplicity)
    end

    """The gradient of `scf` on path `name` with the exchange fraction `a_x` (`natom × 3`)."""
    function gradient_of(scf, b, bs, mol, a_x; kw...)
        ws = b isa QuantumEngine.SCF.HFBuilder ? TwoElectronGradientWorkspace(b, bs) : TwoElectronGradientWorkspace(b, bs; kw...)
        try
            G = zeros(length(mol.atoms), 3)
            two_electron_gradient!(G, ws, scf, a_x)
            return G
        finally
            close(ws)
        end
    end

    """
        fd_check(E, G, atoms; u = 4e-3, sigma = 1e-11, other = nothing) -> (worst, ratio, noise)

    The 7-point central difference `g₇` of `E(a, k, s)` (the energy with coordinate `k` of atom `a`
    moved by `s` bohr) at the steps `s = j u`, `j = −3:3`, for each `(a, k)` of `atoms`. `worst` is the
    largest `|G − g₇|`, `ratio` the largest of `|G − g₇| / (2 (t + δ))` with `t = |g₇ − g₅|` (`g₅` the
    5-point difference at the same `u`, an upper estimate of the truncation error of `g₇`) and `δ` the
    noise of the energy evaluation in the slope: `√(2 (45² + 9² + 1)) / (60 u)` times the largest of
    the residual of the degree-5 polynomial through the seven energies, `sigma` (the scatter of the
    energy about a straight line over points 1e-7 bohr apart, measured at 4e-12 to 8e-12 Ha for the
    RIJK and RIK water energies and bounded by `sigma` for the other paths), and `δE`, the largest
    difference between `E` and `other` (the energy of a second converged run from another starting
    guess) at the seven points of the first coordinate only. `noise` is the largest `δ`.
    """
    function fd_check(E, G, atoms; u = 4.0e-3, sigma = 1.0e-11, other = nothing)
        worst, ratio, noise = 0.0, 0.0, 0.0
        js = collect(-3:3)
        Vd = [float(j)^p for j in js, p in 0:5]
        slope = sqrt(2 * (45^2 + 9^2 + 1)) / (60u)
        δE = 0.0
        if other !== nothing
            a, k = first(atoms)
            δE = maximum(abs(E(a, k, j * u) - other(a, k, j * u)) for j in js)
        end
        for (a, k) in atoms
            es = [E(a, k, j * u) for j in js]
            g5 = (8 * (es[5] - es[3]) - (es[6] - es[2])) / (12u)
            g7 = (45 * (es[5] - es[3]) - 9 * (es[6] - es[2]) + (es[7] - es[1])) / (60u)
            t = abs(g7 - g5)
            δ = slope * max(maximum(abs, es .- Vd * (Vd \ es)), sigma, δE)
            d = abs(G[a, k] - g7)
            worst = max(worst, d)
            ratio = max(ratio, d / (2 * (t + δ)))
            noise = max(noise, δ)
        end
        return worst, ratio, noise
    end
end

@testitem "ri blocks: three-center blocks and shell ranges" setup = [Fixtures, TwoElectron] begin
    using QuantumEngine.Integrals: RIContext, ERIWorkspace, three_center!, three_center_block!, ri_three_center_gradient!
    using Random: MersenneTwister
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g*")
    aux = TwoElectron.aux_for(mol)
    n, naux = bs.nao, aux.nao
    np = n * (n + 1) ÷ 2
    ctx = RIContext(bs, aux; deriv_order = 1, memory_limit_bytes = 0)
    ws = ERIWorkspace(ctx.eng, aux)
    B = zeros(np, naux)
    three_center!(B, ws, ctx.eng, aux)
    # A partition of the shells into three ranges: each block is the matching columns, `==`, and the sum of
    # the gradients of the blocks is the gradient of the whole up to summation order.
    ns = length(aux.shells)
    parts = [1:(ns ÷ 3), (ns ÷ 3 + 1):(2ns ÷ 3), (2ns ÷ 3 + 1):ns]
    rng = MersenneTwister(31)
    Γ = rand(rng, np, naux)
    Gfull = zeros(3, 3)
    ri_three_center_gradient!(Gfull, ctx, Γ)
    Gsum = zeros(3, 3)
    for r in parts
        first_col = aux.shells[first(r)].ao_offset + 1
        last_col = aux.shells[last(r)].ao_offset + QuantumEngine.Basis.ncart(aux.shells[last(r)].l)
        cols = first_col:last_col
        Bb = zeros(np, length(cols))
        three_center_block!(Bb, ws, ctx.eng, aux, r)
        @test Bb == B[:, cols]
        ri_three_center_gradient!(Gsum, ctx, Γ[:, cols]; shells = r)
    end
    # Class (c): the same terms summed in the same order within each column, so measured 0; pinned at 1e-12.
    println("ri blocks: max |Gsum - Gfull| = ", maximum(abs.(Gsum .- Gfull)))
    @test maximum(abs.(Gsum .- Gfull)) <= 1.0e-12
    @test_throws "integrals: shells 1:$(ns + 1) are not auxiliary shells 1:$(ns)" three_center_block!(zeros(np, naux), ws, ctx.eng, aux, 1:(ns + 1))
    @test_throws "integrals: three-center B is $(np)×3" three_center_block!(zeros(np, 3), ws, ctx.eng, aux, 1:ns)
    @test_throws "integrals: Γ is $(np)×$(naux), the basis sets need $(np)×$(aux.shells[1].ao_offset + 1)" ri_three_center_gradient!(zeros(3, 3), ctx, Γ; shells = 1:1)
end

# `coulomb = 0` is the exchange gradient alone, `coulomb = 1` the default.
@testitem "eri gradient: coulomb keyword" setup = [Fixtures] begin
    using QuantumEngine.Integrals: MDEngine, ERIGradientWorkspace, ERIWorkspace, RIContext, eri_gradient_contract!, three_center_block!, ri_three_center_gradient!
    using QuantumEngine.Basis: ncart
    using Random: MersenneTwister
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g*")
    n = bs.nao
    rng = MersenneTwister(32)
    sym(A) = (A + A') / 2
    P1, P2 = sym(rand(rng, n, n) .- 0.5), sym(rand(rng, n, n) .- 0.5)
    eng = MDEngine(bs; deriv_order = 1)
    gws = ERIGradientWorkspace(eng)
    for Ps in ((P1,), (P1, P2)), x in (0.25, 1.0)
        G0, G1, G1b, Gx, Gk = (zeros(3, 3) for _ in 1:5)
        eri_gradient_contract!(G0, gws, eng, Ps; exx = x)
        eri_gradient_contract!(G1, gws, eng, Ps; exx = x, coulomb = 1)
        @test G0 == G1
        eri_gradient_contract!(G1b, gws, eng, Ps; exx = 0)
        eri_gradient_contract!(Gk, gws, eng, Ps; exx = x, coulomb = 0)
        # (exx = x) − (exx = 0) is the exchange term computed with the Coulomb term in it, so it differs by
        # the rounding of those Coulomb terms. Measured largest difference: 6.9e-14 (class (c), pinned at
        # 1e-12, the rounding of terms of the size of |G0|).
        @test maximum(abs.(Gk .- (G0 .- G1b))) <= 1.0e-12
        # The exchange term alone is not the Coulomb term: it is not zero.
        @test maximum(abs, Gk) > 1.0e-3
        eri_gradient_contract!(Gx, gws, eng, Ps; exx = x, coulomb = 2)
        @test maximum(abs.(Gx .- (2 .* G1b .+ (G0 .- G1b)))) <= 1.0e-12
    end
end

# The SCF's exchange energy on a fitted path is `−a_x f Σ_σ Σ_ij r_ijᵀ V⁻ r_ij` with
# `V⁻ = Vinvhalf²`, `r_ij[A] = (ij|A)` over the occupied orbitals scaled by `√(n/g)`.
@testitem "ri exchange: energy convention" setup = [Fixtures, TwoElectron] begin
    using QuantumEngine.Integrals: RIContext
    using QuantumEngine.SCF: RestrictedReference, UnrestrictedReference
    function direct_exchange(scf, bs, aux, ref, f)
        ctx = RIContext(bs, aux; max_occupied = 0)
        Vm = ctx.Vinvhalf * ctx.Vinvhalf
        n = bs.nao
        g = ref isa RestrictedReference ? 2 : 1
        E, S = 0.0, 0.0
        for σ in eachindex(scf.density)
            C, occ = scf.mo_coefficients[σ], scf.occupations[σ]
            Cs = hcat((sqrt(occ[i] / g) .* C[:, i] for i in eachindex(occ) if occ[i] > 0)...)
            nocc = size(Cs, 2)
            R = zeros(nocc^2, aux.nao)
            for A in 1:aux.nao
                M = zeros(n, n)
                p = 0
                for μ in 1:n, ν in 1:μ
                    p += 1
                    M[μ, ν] = M[ν, μ] = ctx.B[p, A]
                end
                R[:, A] = vec(Cs' * M * Cs)
            end
            E += sum(R .* (R * Vm))
            S += sum(abs.(R) .* (abs.(R) * abs.(Vm)))
        end
        return -f * E, f * S
    end
    for (mol, ref, f) in (
            (Fixtures.water(), RestrictedReference(), 1.0), (TwoElectron.oh_radical(), UnrestrictedReference(), 0.5),
        )
        mol_aux = TwoElectron.aux_for(mol)
        scf, b, bs = TwoElectron.converged(mol, :rijk; ref)
        E, S = direct_exchange(scf, bs, mol_aux, ref, f)
        # The exchange component `fock!` returns at the converged orbitals: the builder the SCF iterates.
        # Class (b): the two evaluations sum the same `Σ |R| |V⁻¹| |R|` terms in different orders, so they
        # differ by at most `8 eps S` with `S` that sum of absolute values (the entries of `V⁻¹` reach 5e8,
        # so `S` is 6e-5/eps); measured |E_direct − E_fock| / (eps S) = 0.04 (water).
        c = TwoElectron.fixed_components(mol, :rijk, ref, scf)
        println("ri exchange convention: |E_direct − E_fock| / (eps S) = ", abs(E - c.exchange) / (eps(Float64) * S))
        @test abs(E - c.exchange) <= 8 * eps(Float64) * S
    end
end

@testitem "two-electron gradient: taylor" setup = [Fixtures, TwoElectron, HessRef] begin
    using PureTaylor: coefficient
    mol = Fixtures.water()
    na = length(mol.atoms)
    N = 3na
    bad = Tuple[]
    for name in (:direct, :packed)
        scf, b, bs = TwoElectron.converged(mol, name)
        P = scf.density[1]
        EJ, EK, nterms, sabsJ, sabsK = eri_sums(taylor_basis(bs, na, Val(1)), P)
        for a_x in (0.25, 1.0)
            G = TwoElectron.gradient_of(scf, b, bs, mol, a_x)
            E2 = EJ - a_x * EK
            for a in 1:na, k in 1:3
                u = 3(a - 1) + k
                # Class (b): 8 eps N S_abs, N terms and S_abs their absolute first-order sum.
                bound = 8 * eps(Float64) * nterms * (sabsJ[u] + a_x * sabsK[u])
                abs(coefficient(E2, gradient_slot(N, u)) - G[a, k]) <= bound || push!(bad, (name, a_x, a, k))
            end
        end
    end
    @test isempty(bad)
end

# Each path's gradient against central differences of the energy its own builder evaluates at the
# fixed orbitals of the converged run, by the 7-point stencil at u = 4e-3 bohr. The bound:
# |G − g_FD| ≤ 2 (t + δ), t the difference of the 7- and 5-point stencils and δ the noise of the energy
# evaluation in the slope (`fd_check`).
@testitem "two-electron gradient: fd" setup = [Fixtures, TwoElectron] begin
    using QuantumEngine.SCF: RestrictedReference
    mol = Fixtures.water()
    coords = ((1, 1), (2, 2), (3, 3))
    for (name, auxname) in TwoElectron.PATH_AUX
        scf, b, bs = TwoElectron.converged(mol, name; basis = "6-31g*", auxname)
        for a_x in (1.0, 0.25)
            G = TwoElectron.gradient_of(scf, b, bs, mol, a_x)
            E(a, k, s) = TwoElectron.fixed_energy(TwoElectron.moved(mol, a, k, s), name, RestrictedReference(), scf; basis = "6-31g*", a_x, auxname)
            worst, ratio, noise = TwoElectron.fd_check(E, G, coords)
            println("two-electron fd: $(name) $(auxname) a_x = $(a_x): max |G − g_FD| = $(worst), ratio to bound = $(ratio), δE/h = $(noise)")
            # The energy noise stays below 1e-7 on every cell, so the bound with the measured noise
            # is tight.
            @test ratio <= 1
            @test noise < 1.0e-7
            # Translational invariance, exact by construction up to rounding (1e-10).
            @test maximum(abs, sum(G; dims = 1)) <= 1.0e-10
        end
    end
end

# The gradient omits the projector term of the eigenvalues the metric cutoff discards. At the default
# relative cutoff of the exchange metric (2 eigenvalues of `def2-universal-jkfit` on water) the
# gap to the 7-point finite differences of the fitted energy is measured at most 4.7e-9 Ha/bohr; a cut
# for which the missing term matters raises it above 1e-8 (twice the measured maximum, a tenth of the
# 1e-6 spec bound).
@testitem "two-electron gradient: default cut" setup = [Fixtures, TwoElectron] begin
    using QuantumEngine.SCF: RestrictedReference, UnrestrictedReference
    using LinearAlgebra: eigvals, Symmetric
    cells = (
        (Fixtures.water(), RestrictedReference(), ((1, 1), (2, 2), (3, 3))),
        (TwoElectron.oh_radical(), UnrestrictedReference(), ((1, 3), (2, 3), (2, 1))),
    )
    for (mol, ref, coords) in cells, name in (:rij, :rijk, :rik)
        scf, b, bs = TwoElectron.converged(mol, name; ref, basis = "6-31g*")
        # Vinvhalf = U diag(λ^{-1/2} or 0) Uᵀ: its zero eigenvalues are the discarded ones.
        name === :rij || @test count(<(1.0e-6), eigvals(Symmetric(b.ctx.Vinvhalf))) >= (length(mol.atoms) == 3 ? 2 : 1)
        G = TwoElectron.gradient_of(scf, b, bs, mol, 1.0)
        E(a, k, s) = TwoElectron.fixed_energy(TwoElectron.moved(mol, a, k, s), name, ref, scf; basis = "6-31g*")
        worst, ratio, noise = TwoElectron.fd_check(E, G, coords)
        println("two-electron default cut: $(name) $(length(mol.atoms)) atoms: max |G − g_FD| = $(worst), δE/h = $(noise)")
        @test worst <= 1.0e-8
    end
end

# The relative cutoff acts on the exchange metric only: the J side (`inv_metric`, `ri_coulomb!`) is
# bit-identical to the context built without it, and the exchange metric differs.
@testitem "two-electron gradient: relative cut leaves J unchanged" setup = [Fixtures, TwoElectron] begin
    using QuantumEngine.Integrals: RIContext, ri_coulomb!
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g*")
    aux = TwoElectron.aux_for(mol)
    ctx = RIContext(bs, aux)
    ctx0 = RIContext(bs, aux; relative_cutoff = 0.0)
    @test ctx.metric_values == ctx0.metric_values
    @test ctx.inv_metric == ctx0.inv_metric
    @test ctx.Vinvhalf != ctx0.Vinvhalf
    n = bs.nao
    P = [1 / (1 + abs(i - j)) for i in 1:n, j in 1:n]
    @test ri_coulomb!(zeros(n, n), ctx, P) == ri_coulomb!(zeros(n, n), ctx0, P)
end

# The gradient workspace builds its context with the cutoff of the path, and the signatures that carry
# the cutoff are type-stable and do not box.
@testitem "two-electron gradient: path cutoff" tags = [:checks] setup = [Fixtures, TwoElectron] begin
    using QuantumEngine.SCF: RestrictedReference, HartreeFock, RIJ, RIJK, RIK, fock_builder
    using QuantumEngine.Integrals: RIContext, _ri_metric, boys!, RI_RELATIVE_CUTOFF
    using QuantumEngine.Gradients: TwoElectronGradientWorkspace
    using StrictModeTest: test_signatures
    using Test: @inferred
    using LinearAlgebra: eigvals, Symmetric
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    aux = TwoElectron.aux_for(mol)
    n = bs.nao
    z = zeros(n, n)
    for rc in (0.0, RI_RELATIVE_CUTOFF), mk in (RIJ, RIJK, RIK)
        path = @inferred mk(aux; relative_cutoff = rc)
        @test path.relative_cutoff == rc
        kw = mk === RIJ ? (; nworkers = 1, memory_limit_bytes = 512_000_000) : (; nworkers = 1, memory_limit_bytes = 512_000_000, max_occupied = n)
        b = @inferred fock_builder(HartreeFock(path), RestrictedReference(), bs, mol, z, z; kw...)
        ws = TwoElectronGradientWorkspace(b, bs)
        @test ws.ri.ctx.Vinvhalf == b.ctx.Vinvhalf
        @test ws.ri.ctx.Vinvhalf == RIContext(bs, aux; relative_cutoff = rc).Vinvhalf
        close(ws)
        close(b)
    end
    # Only the relative cutoff makes the exchange metric singular on this set.
    @test iszero(count(<(1.0e-6), eigvals(Symmetric(RIContext(bs, aux; relative_cutoff = 0.0).Vinvhalf))))
    @test (@inferred RIContext(bs, aux; relative_cutoff = 0.0)) isa RIContext
    sigs = Any[
        (RIJ, (typeof(aux), Float64)), (RIJK, (typeof(aux), Float64)), (RIK, (typeof(aux), Float64)),
        (_ri_metric, (Type{Float64}, typeof(aux), typeof(boys!), Float64)),
    ]
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
end

@testitem "two-electron gradient: open shell" setup = [Fixtures, TwoElectron] begin
    using QuantumEngine.SCF: UnrestrictedReference
    mol = TwoElectron.oh_radical()
    coords = ((1, 3), (2, 3), (2, 1))
    for name in (:direct, :rij, :rijk, :rik)
        scf, b, bs = TwoElectron.converged(mol, name; ref = UnrestrictedReference(), basis = "6-31g*")
        G = TwoElectron.gradient_of(scf, b, bs, mol, 1.0)
        E(a, k, s) = TwoElectron.fixed_energy(TwoElectron.moved(mol, a, k, s), name, UnrestrictedReference(), scf; basis = "6-31g*")
        worst, ratio, noise = TwoElectron.fd_check(E, G, coords)
        println("two-electron fd: OH $(name): max |G − g_FD| = $(worst), ratio to bound = $(ratio), δE/h = $(noise)")
        @test ratio <= 1
        @test maximum(abs, sum(G; dims = 1)) <= 1.0e-10
    end
end

# The blocked form differentiates the same fitted energy: in-core, in-core read in blocks, and a direct
# context (its three-center integrals recomputed per block) agree.
@testitem "two-electron gradient: ri blocked" setup = [Fixtures, TwoElectron] begin
    using QuantumEngine.Gradients: Gradients, RIGradientWorkspace, TwoElectronGradientWorkspace, two_electron_gradient!
    using QuantumEngine.Integrals: RIContext
    mol = Fixtures.water()
    for name in (:rijk, :rij, :rik)
        scf, b, bs = TwoElectron.converged(mol, name)
        aux = b.path.aux
        nocc = size(b.Cs[1], 2)
        n, naux = bs.nao, aux.nao
        run(ws) = (G = zeros(3, 3); two_electron_gradient!(G, ws, scf, 1.0); G)
        ws1 = TwoElectronGradientWorkspace(b, bs)
        @test length(ws1.ri.blocks) == 1
        G1 = run(ws1)
        # A budget of the fixed buffers plus a third of the weight columns: at least three blocks.
        fixed = Gradients._ri_fixed_bytes(Float64, n, naux, nocc, true)
        limit = Int(fixed + (n * (n + 1) ÷ 2) * 8 * cld(naux, 3))
        ws3 = TwoElectronGradientWorkspace(b, bs; memory_limit_bytes = limit)
        @test ws3.ri.ctx.in_core
        @test length(ws3.ri.blocks) >= 3
        @test sum(length, ws3.ri.cols) == naux
        G3 = run(ws3)
        # A direct context under the same budget.
        ctxd = RIContext(bs, aux; deriv_order = 1, max_occupied = 0, memory_limit_bytes = 0)
        rwd = RIGradientWorkspace(ctxd, nocc; memory_limit_bytes = 10^9)
        @test !ctxd.in_core
        wsd = TwoElectronGradientWorkspace{Float64, typeof(b.path), typeof(ws1.exact), typeof(rwd)}(b.path, ws1.exact, rwd)
        Gd = run(wsd)
        rwd3 = RIGradientWorkspace(ctxd, nocc; memory_limit_bytes = Int(Gradients._ri_fixed_bytes(Float64, n, naux, nocc, false) + 2 * (n * (n + 1) ÷ 2) * 8 * cld(naux, 3)))
        @test length(rwd3.blocks) >= 3
        Gd3 = run(TwoElectronGradientWorkspace{Float64, typeof(b.path), typeof(ws1.exact), typeof(rwd3)}(b.path, ws1.exact, rwd3))
        # Class (c): the same terms summed in different orders; measured largest difference 3.2e-15, pinned at 1e-12.
        @test all(G -> maximum(abs.(G .- G1)) <= 1.0e-12, (G3, Gd, Gd3))
        close(ws3); close(rwd); close(rwd3)
    end
end

@testitem "two-electron gradient: float32" setup = [Fixtures, TwoElectron] begin
    using QuantumEngine.SCF: SCFResult, EnergyComponents, IterationRecord, RestrictedReference, HartreeFock, SCFState, SCFOptions, resume_scf
    mol = Fixtures.water()
    # The Float32 result is the Float64 result rounded, so that both gradients differentiate the same
    # energy; the Float32 metric of `def2-universal-jkfit` (condition number 4.6e11, measured) is rejected, so the second set is used.
    path_aux(T) = build_basis(mol, "oracle-def2-svp-jkfit", T; paths = [joinpath(pkgdir(QuantumEngine), "test", "oracle", "basis")])
    for name in (:direct, :rijk)
        bs64, bs32 = build_basis(mol, "6-31g"), build_basis(mol, "6-31g", Float32)
        mk(bs, T) = name === :direct ? HartreeFock(QuantumEngine.SCF.DirectJK()) : HartreeFock(QuantumEngine.SCF.RIJK(path_aux(T)))
        st64 = SCFState(RestrictedReference(), mol, bs64, mk(bs64, Float64); options = SCFOptions(energy_tol = 1.0e-10))
        scf64 = resume_scf(st64)
        st32 = SCFState(RestrictedReference(), mol, bs32, mk(bs32, Float32); options = SCFOptions{Float32}())
        close(st32)
        r = scf64
        f(x) = map(a -> Float32.(a), x)
        scf32 = SCFResult{RestrictedReference, 1, Float32}(
            r.reference, Float32(r.energy), r.iterations, f(r.density), f(r.fock), f(r.mo_coefficients), f(r.mo_energies),
            f(r.occupations), r.n_alpha, r.n_beta, EnergyComponents{Float32}(Float32.(Tuple(getfield(r.energy_components, k) for k in fieldnames(EnergyComponents)))...),
            IterationRecord{Float32}[],
        )
        G64 = TwoElectron.gradient_of(scf64, st64.builder, bs64, mol, 1.0)
        mol32 = QuantumEngine.System.Molecule([QuantumEngine.System.Atom(a.symbol, Float32.(a.position)) for a in mol.atoms])
        ws32 = QuantumEngine.Gradients.TwoElectronGradientWorkspace(st32.builder, bs32)
        G32 = zeros(Float32, 3, 3)
        QuantumEngine.Gradients.two_electron_gradient!(G32, ws32, scf32, 1.0f0)
        close(ws32); close(st64)
        # Class (c): measured max |G32 − G64| 1.1e-6 (direct) and 1.75e-3 (RIJK). The pins, 1e-5 and
        # 5e-3, are regression pins, not accuracy claims. The fit's metric has condition number 1.1e6,
        # so its Float32 inverse carries relative error ≈ cond · eps(Float32) = 0.13 on the fitted terms.
        println("two-electron float32: $(name) max |G32 − G64| = ", maximum(abs.(Float64.(G32) .- G64)))
        @test maximum(abs.(Float64.(G32) .- G64)) <= (name === :direct ? 1.0e-5 : 5.0e-3)
        @test eltype(G32) === Float32
    end
end

@testitem "two-electron gradient: generic indexing" setup = [Fixtures, TwoElectron] begin
    using OffsetArrays: OffsetArray
    mol = Fixtures.water()
    for name in (:direct, :rijk)
        scf, b, bs = TwoElectron.converged(mol, name)
        ws = QuantumEngine.Gradients.TwoElectronGradientWorkspace(b, bs)
        G0 = rand(3, 3)
        ref = copy(G0)
        QuantumEngine.Gradients.two_electron_gradient!(ref, ws, scf, 1.0)
        o = OffsetArray(copy(G0), -2, 5)
        QuantumEngine.Gradients.two_electron_gradient!(o, ws, scf, 1.0)
        @test parent(o) == ref
        B = zeros(5, 5)
        B[2:4, 2:4] .= G0
        QuantumEngine.Gradients.two_electron_gradient!(view(B, 2:4, 2:4), ws, scf, 1.0)
        @test B[2:4, 2:4] == ref
        close(ws)
    end
end

@testitem "two-electron gradient: errors" setup = [Fixtures, TwoElectron] begin
    using QuantumEngine.Gradients: RIGradientWorkspace, TwoElectronGradientWorkspace, two_electron_gradient!
    using QuantumEngine.Integrals: RIContext
    mol = Fixtures.water()
    scf, b, bs = TwoElectron.converged(mol, :rijk)
    aux = b.path.aux
    ctx0 = RIContext(bs, aux; max_occupied = 0)
    @test_throws "gradients: the RI gradient needs an RIContext built with deriv_order = 1" RIGradientWorkspace(ctx0, 5)
    ctx1 = RIContext(bs, aux; deriv_order = 1, max_occupied = 0)
    @test_throws "gradients: nocc_max must be ≥ 0, got -1" RIGradientWorkspace(ctx1, -1)
    @test_throws "gradients: the RI gradient needs at least" RIGradientWorkspace(ctx1, 5; memory_limit_bytes = 1000)
    small = TwoElectronGradientWorkspace(b, bs)
    ws1 = RIGradientWorkspace(ctx1, 1)
    wsx = TwoElectronGradientWorkspace{Float64, typeof(b.path), typeof(small.exact), typeof(ws1)}(b.path, small.exact, ws1)
    @test_throws "gradients: the SCF result has more than the 1 occupied orbitals the workspace holds" two_electron_gradient!(zeros(3, 3), wsx, scf, 1.0)
    ws = TwoElectronGradientWorkspace(b, bs)
    bad = QuantumEngine.SCF.SCFResult{QuantumEngine.SCF.RestrictedReference, 1, Float64}(
        scf.reference, scf.energy, scf.iterations, (zeros(3, 3),), scf.fock, scf.mo_coefficients, scf.mo_energies, scf.occupations,
        scf.n_alpha, scf.n_beta, scf.energy_components, scf.history,
    )
    @test_throws "gradients: the density must be 13 × 13, got 3 × 3" two_electron_gradient!(zeros(3, 3), ws, bad, 1.0)
    close(ws); close(wsx)
end

# The fitted K differentiates `V⁻` as the inverse of the metric; the eigenvalues the cutoff discards
# would add a projector term. Benzene/6-31G with def2-universal-jkfit has condition number 6.2e14; the
# gradient is held to 1e-6 Ha/bohr against central differences.
@testitem "two-electron gradient: ri projector term" tags = [:slow] setup = [Fixtures, TwoElectron] begin
    using QuantumEngine.SCF: RestrictedReference
    mol = Fixtures.benzene()
    scf, b, bs = TwoElectron.converged(mol, :rijk)
    G = TwoElectron.gradient_of(scf, b, bs, mol, 1.0)
    E(a, k, s) = TwoElectron.fixed_energy(TwoElectron.moved(mol, a, k, s), :rijk, RestrictedReference(), scf)
    worst, ratio, noise = TwoElectron.fd_check(E, G, ((1, 1), (1, 3), (7, 2)))
    println("two-electron benzene RIJK projector check: max |G − g_FD| = $(worst), ratio = $(ratio), δE/h = $(noise)")
    @test worst <= 1.0e-6
end

@testitem "two-electron gradient: StrictMode policy" tags = [:checks] setup = [Fixtures, TwoElectron] begin
    using QuantumEngine.Gradients: Gradients, TwoElectronGradientWorkspace, two_electron_gradient!
    using QuantumEngine.Integrals: MDEngine, ERIGradientWorkspace, ERIWorkspace, RIContext, eri_gradient_contract!, three_center_block!, ri_three_center_gradient!
    using QuantumEngine.Basis: ncart
    using StrictModeTest: test_signatures, @test_noalloc
    mol = Fixtures.water()
    for name in (:direct, :rij, :rijk, :rik)
        scf, b, bs = TwoElectron.converged(mol, name)
        ws = TwoElectronGradientWorkspace(b, bs)
        G = zeros(3, 3)
        @test (@test_noalloc two_electron_gradient!(G, ws, scf, 1.0)) === G
        close(ws)
    end
    # The per-quartet kernel with the `coulomb` argument, Float64 and Float32.
    for T in (Float64, Float32)
        bs = build_basis(mol, "6-31g", T)
        eng = MDEngine(bs; deriv_order = 1)
        gws = ERIGradientWorkspace(eng)
        n = bs.nao
        P = fill(T(0.01), n, n)
        @test (@test_noalloc QuantumEngine.Integrals._eri_quartet_gradient!(gws.scratch, eng, (P,), T(0.5), T(1), 3, 2, 2, 1, T(1)))[1] isa Any
        sigs = Any[(QuantumEngine.Integrals._eri_quartet_gradient!, (typeof(gws.scratch), typeof(eng), Tuple{Matrix{T}}, T, T, Int, Int, Int, Int, T))]
        @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing, :noalloc)))
        # The exact kernel with `coulomb`, the auxiliary-block integrals and the block gradient.
        G = zeros(T, 3, 3)
        contract!(G, gws, eng, P) = eri_gradient_contract!(G, gws, eng, (P,); exx = T(0.5), coulomb = T(0))
        @test (@test_noalloc contract!(G, gws, eng, P)) === G
        aux = TwoElectron.aux_for(mol, T; auxname = "oracle-def2-svp-jkfit")
        ctx = RIContext(bs, aux; deriv_order = 1, max_occupied = 0)
        ews = ERIWorkspace(ctx.eng, aux)
        np = n * (n + 1) ÷ 2
        ncols = aux.shells[1].ao_offset + ncart(aux.shells[1].l)
        Bb = zeros(T, np, ncols)
        @test (@test_noalloc three_center_block!(Bb, ews, ctx.eng, aux, 1:1)) === Bb
        block_gradient!(G, ctx, Γ) = ri_three_center_gradient!(G, ctx, Γ; shells = 1:1)
        @test (@test_noalloc block_gradient!(G, ctx, Bb)) === G
        sigs = Any[
            (three_center_block!, (Matrix{T}, typeof(ews), typeof(ctx.eng), typeof(aux), UnitRange{Int})),
            (ri_three_center_gradient!, (Matrix{T}, typeof(ctx), Matrix{T})),
            (contract!, (Matrix{T}, typeof(gws), typeof(eng), Matrix{T})),
        ]
        @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
    end
end
