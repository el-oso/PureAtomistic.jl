# The MP2 densities and the MP2 nuclear gradient of `Correlation`.

@testmodule MP2GradRef begin
    using QuantumEngine
    using QuantumEngine.Correlation: MOIntegrals, FrozenCore, MP2BlocksWorkspace, _mp2_blocks!

    export blocks, random_spins

    ints(ov) = MOIntegrals(ov, similar(ov, 0, 0, 0), similar(ov, 0, 0, 0))
    flat(ov) = reshape(ov, size(ov, 1) * size(ov, 2), size(ov, 3))

    """
        blocks(ovs, εs, f; c = (1, 1), nworkers = 1) -> (E, MP2BlocksWorkspace)

    The scaled MP2 energy and the density blocks of one (restricted) or two (α, β) `ov` blocks over all occupied orbitals.
    """
    function blocks(ovs, εs, f; c = (1.0, 1.0), nworkers = 1)
        T = eltype(ovs[1])
        ws = MP2BlocksWorkspace{T}(length(ovs) == 1 ? ints(ovs[1]) : ints.(ovs), FrozenCore(f); nworkers)
        E = length(ovs) == 1 ? _mp2_blocks!(ws, (flat(ovs[1]), flat(ovs[1])), ints(ovs[1]), εs[1], T.(c)) :
            _mp2_blocks!(ws, flat.(ovs), ints.(ovs), εs, T.(c))
        close(ws)
        return E, ws
    end

    # Integrals and orbital energies of two spins, 3 and 2 occupied and 4 and 5 virtual orbitals.
    function random_spins(rng)
        ovs = (0.1 .* randn(rng, 4, 3, 7), 0.1 .* randn(rng, 5, 2, 7))
        return ovs, ([-2.0, -0.9, -0.5, 0.3, 0.5, 0.9, 1.4], [-1.9, -0.6, 0.25, 0.4, 0.6, 1.0, 1.5])
    end
end

@testitem "mp2 density: traces" setup = [MP2GradRef] begin
    using LinearAlgebra: tr
    using Random: Xoshiro
    using QuantumEngine.Correlation: MP2Workspace, mp2_energy!, FrozenCore
    ovs, εs = random_spins(Xoshiro(1))
    for n in 1:2, f in 0:1
        o = Tuple(ov[:, (f + 1):end, :] for ov in ovs[1:n])
        mo = n == 1 ? MP2GradRef.ints(o[1]) : MP2GradRef.ints.(o)
        e = mp2_energy!(MP2Workspace{Float64}(mo), mo, n == 1 ? εs[1] : εs, FrozenCore(f))
        for (c, ref) in (((1.0, 1.0), e.E_corr), ((1.2, 1 / 3), 1.2 * e.E_os + e.E_ss / 3))
            E, ws = blocks(ovs[1:n], εs[1:n], f; c)
            # Class (c), here and in the next line: measured 1.4e-17.
            @test abs(E - ref) < 1.0e-15
            @test abs(sum(tr(ws.oo[s]) + tr(ws.vv[s]) for s in 1:n)) < 1.0e-15
            @test tr(ws.vv[1]) > 0
            @test all(iszero, ws.oo[1][:, 1:f]) && all(iszero, ws.Γ[1][:, 1:f, :])
            @test all(maximum(abs, ws.oo[s] - ws.oo[s]') < 1.0e-15 && maximum(abs, ws.vv[s] - ws.vv[s]') < 1.0e-15 for s in 1:n)
        end
    end
end

# One electron pair, one virtual orbital: `P_aa = 2t²`, `P_ii = −2t²`.
@testitem "mp2 density: two electrons" setup = [Fixtures, MP2Ref, MP2GradRef] begin
    using QuantumEngine.SCF: RestrictedReference
    using QuantumEngine.Integrals: RIContext
    using QuantumEngine.Correlation: ri_mo_integrals
    mol = Fixtures.h2()
    bs = build_basis(mol, "sto-3g")
    r = hf(RestrictedReference(), mol, "sto-3g")
    ov = ri_mo_integrals(RIContext(bs, build_basis(mol, "def2-universal-jkfit")), r.mo_coefficients[1], 1, 1).ov
    ε = r.mo_energies[1]
    t = sum(abs2, ov) / (2 * (ε[1] - ε[2]))
    E, ws = blocks((ov,), (ε,), 0)
    @test isapprox(ws.vv[1][1, 1], 2 * t^2; rtol = 8 * eps())
    @test isapprox(ws.oo[1][1, 1], -2 * t^2; rtol = 8 * eps())
    @test isapprox(E, t * sum(abs2, ov); rtol = 8 * eps())
end

# `∂E/∂ε_p = P_pp`, with the energy's explicit sums as the independent side: central differences of `mp2_energy!`.
@testitem "mp2 density: orbital energies" setup = [MP2GradRef] begin
    using Random: Xoshiro
    using QuantumEngine.Correlation: MP2Workspace, mp2_energy!, FrozenCore
    ovs, εs = random_spins(Xoshiro(2))
    c, f = (1.2, 1 / 3), 1
    for n in 1:2
        o = Tuple(ov[:, (f + 1):end, :] for ov in ovs[1:n])
        mo = n == 1 ? MP2GradRef.ints(o[1]) : MP2GradRef.ints.(o)
        function energy(s, p, h)
            x = copy.(εs)
            x[s][p] += h
            e = mp2_energy!(MP2Workspace{Float64}(mo), mo, n == 1 ? x[1] : x, FrozenCore(f))
            return c[1] * e.E_os + c[2] * e.E_ss
        end
        _, ws = blocks(ovs[1:n], εs[1:n], f; c)
        for s in 1:n, p in eachindex(εs[s])
            no = size(ovs[s], 2)
            P = p <= no ? ws.oo[s][p, p] : ws.vv[s][p - no, p - no]
            # Fourth-order central difference, truncation `h⁴ f⁗/30` and rounding `eps |E|/h`: measured 2.3e-14, here and in the next item.
            h = 1.0e-3
            d = (8 * (energy(s, p, h) - energy(s, p, -h)) - (energy(s, p, 2h) - energy(s, p, -2h))) / 12h
            @test abs(d - P) < 1.0e-12
        end
    end
end

# The off-diagonal elements: the energy of rotated orbitals with a Fock matrix `ε + h (e_pq + e_qp)/2` changes by `h P_pq`.
@testitem "mp2 density: off-diagonal elements" setup = [MP2GradRef] begin
    using LinearAlgebra: Diagonal, Symmetric, eigen
    using Random: Xoshiro
    ovs, εs = random_spins(Xoshiro(3))
    for n in 1:2
        _, ws = blocks(ovs[1:n], εs[1:n], 0)
        for s in 1:n
            nv, no, nq = size(ovs[s])
            function energy(space, p, q, h)
                rng = space === :oo ? (1:no) : ((no + 1):(no + nv))
                F = Matrix(Diagonal(εs[s][rng]))
                F[p, q] += h / 2
                F[q, p] += h / 2
                e = eigen(Symmetric(F))
                ε, ov = copy.(εs), copy.(ovs)
                ε[s][rng] = e.values
                for P in 1:nq
                    ov[s][:, :, P] = space === :oo ? ovs[s][:, :, P] * e.vectors : e.vectors' * ovs[s][:, :, P]
                end
                return blocks(ov[1:n], ε[1:n], 0)[1]
            end
            for (space, p, q, P) in ((:oo, 1, 2, ws.oo[s]), (:vv, 1, 3, ws.vv[s]), (:vv, 4, 2, ws.vv[s]))
                h = 1.0e-3
                d = (8 * (energy(space, p, q, h) - energy(space, p, q, -h)) - (energy(space, p, q, 2h) - energy(space, p, q, -2h))) / 12h
                @test abs(d - P[p, q]) < 1.0e-12
            end
        end
    end
end

@testitem "mp2 density: errors and Float32" setup = [MP2GradRef] begin
    using Random: Xoshiro
    using QuantumEngine.Correlation: MP2BlocksWorkspace, FrozenCore
    ovs, εs = random_spins(Xoshiro(4))
    E, ws = blocks(ovs, εs, 1)
    E32, ws32 = blocks(map(x -> Float32.(x), ovs), map(x -> Float32.(x), εs), 1)
    # Class (b): a few hundred terms of one size, summed in Float32.
    @test E32 isa Float32 && abs(E32 - E) < 10 * eps(Float32) * abs(E)
    @test maximum(abs, ws32.vv[1] - ws.vv[1]) < 20 * eps(Float32) * maximum(abs, ws.vv[1])
    @test_throws "correlation: 3 frozen orbitals leave none of the 3 occupied ones active" MP2BlocksWorkspace{Float64}(MP2GradRef.ints(ovs[1]), FrozenCore(3))
    @test_throws "correlation: the α and β integrals have 7 and 6 auxiliary functions" MP2BlocksWorkspace{Float64}((MP2GradRef.ints(ovs[1]), MP2GradRef.ints(ovs[2][:, :, 1:6])), FrozenCore(0))
end

@testmodule MP2FD begin
    using QuantumEngine
    using QuantumEngine.SCF: SCFState, resume_scf, SCFOptions, RestrictedReference, UnrestrictedReference, HartreeFock, PackedJK, WithField, SADGuess, DefaultGuess
    using QuantumEngine.Integrals: RIContext
    using QuantumEngine.Correlation: FrozenCore, MP2GradientWorkspace, mp2_relaxed_density!, mp2_gradient!, MP2Evaluator, ri_mo_integrals, mp2
    using QuantumEngine: Correlation, Gradients
    using QuantumEngine.Gradients: Evaluator, GradientResult, GradientWorkspace
    using StaticArrays: SVector

    export OPTIONS, reference, relaxed, field_energy, evaluator, moved, fd_gradient, scaled

    # The MP2 energy is of first order in the orbital error, so the commutator is converged to 1e-10.
    const OPTIONS = SCFOptions(energy_tol = 1.0e-12, commutator_tol = 1.0e-10, density_tol = 1.0e-11, max_iterations = 300)
    reference(mol) = mol.multiplicity == 1 ? RestrictedReference() : UnrestrictedReference()

    """
        relaxed(mol, basis, f; jk = PackedJK(), aux = "def2-universal-jkfit", c = (1, 1)) -> (scf, ws)

    The converged Hartree–Fock run of `mol` and the workspace holding its relaxed MP2 density.
    """
    function relaxed(mol, basis, f; jk = PackedJK(), aux = "def2-universal-jkfit", c = (1, 1), nworkers = 1)
        bs = build_basis(mol, basis)
        ctx = RIContext(bs, build_basis(mol, aux))
        st = SCFState(reference(mol), mol, bs, HartreeFock(jk); options = OPTIONS)
        scf = resume_scf(st)
        ws = MP2GradientWorkspace(scf, st.builder, ctx, mol; frozen = FrozenCore(f), nworkers)
        mp2_relaxed_density!(ws, scf; c, response_tol = 1.0e-11)
        close(ws)
        close(st)
        return scf, ws
    end

    # The MP2 correlation energy of `mol` with every orbital relaxed in the electric field `F`.
    function field_energy(mol, basis, f, F)
        bs = build_basis(mol, basis)
        ctx = RIContext(bs, build_basis(mol, "def2-universal-jkfit"))
        st = SCFState(reference(mol), mol, bs, WithField(HartreeFock(PackedJK()), SVector{3}(F)); options = OPTIONS)
        r = resume_scf(st)
        close(st)
        ns = length(r.mo_coefficients) == 1 ? (r.n_alpha,) : (r.n_alpha, r.n_beta)
        mos = Tuple(ri_mo_integrals(ctx, r.mo_coefficients[s], ns[s], bs.nao - ns[s]; frozen = FrozenCore(f)) for s in eachindex(ns))
        return mp2(r, length(mos) == 1 ? mos[1] : mos; frozen = FrozenCore(f)).E_corr
    end

    # The Hartree–Fock energy plus the MP2 parts scaled by `c`, and its gradient. `change` edits the workspace between the density and the gradient;
    # `blocked` leaves the workspaces the memory of about a third of the auxiliary functions at a time.
    function scaled(mol, basis, f, c = (1, 1); jk = PackedJK(), change = (ws, scf) -> nothing, blocked = false)
        bs = build_basis(mol, basis)
        ctx = RIContext(bs, build_basis(mol, "def2-universal-jkfit"); deriv_order = 1)
        st = SCFState(reference(mol), mol, bs, HartreeFock(jk); options = OPTIONS)
        scf = resume_scf(st)
        limits = blocked ? tight_limits(scf, st.builder, bs, ctx.aux.nao) : (512_000_000, 512_000_000)
        ws = MP2GradientWorkspace(scf, st.builder, ctx, mol; frozen = FrozenCore(f), memory_limit_bytes = limits[1])
        d = mp2_relaxed_density!(ws, scf; c, response_tol = 1.0e-11)
        close(ws)
        close(st)
        change(ws, scf)
        gws = GradientWorkspace(mol, bs, st.builder; memory_limit_bytes = limits[2])
        blocked && (length(ws.nuclear.blocks) > 1 && length(gws.two.ri.blocks) > 1 || error("the workspaces hold every auxiliary function at once"))
        res = mp2_gradient!(GradientResult{Float64}(length(mol.atoms)), ws, gws, scf)
        close(gws)
        return scf.energy + d.E, res.total
    end

    # Limits at which the weights of a third of the auxiliary functions fit, in the MP2 workspace and in the one of the Hartree–Fock gradient.
    function tight_limits(scf, builder, bs, naux)
        n, N = bs.nao, length(scf.density)
        no = N == 1 ? (scf.n_alpha,) : (scf.n_alpha, scf.n_beta)
        nv = map(k -> n - k, no)
        columns = (n * (n + 1) ÷ 2) * 8 * cld(naux, 3)
        need = Correlation._mp2_gradient_bytes(Float64, n, naux, no, nv, 1) + Correlation._mp2_nuclear_bytes(Float64, n, naux, sum(map(*, no, nv))) +
            Gradients.cross_workspace_bytes(builder, bs, N)
        # A context out of core holds the integrals of a block beside its weights.
        return Int(need) + 2columns, Int(Gradients._ri_fixed_bytes(Float64, n, naux, maximum(no), true)) + 2columns
    end

    evaluator(basis; jk = PackedJK(), frozen = nothing, aux_basis = "def2-universal-jkfit") =
        MP2Evaluator(Evaluator(HartreeFock(jk), basis; scf_options = OPTIONS); frozen, aux_basis)

    function moved(mol, x, h)
        atoms = collect(mol.atoms)
        A, k = fldmod1(x, 3)
        a = atoms[A]
        atoms[A] = Atom(a.symbol, collect(a.position) .+ h .* (1:3 .== k))
        return Molecule(atoms; charge = mol.charge, multiplicity = mol.multiplicity)
    end

    # The gradient by the three-step central differences of `fd_reference` of the evaluator's energy, and its bound.
    function fd_gradient(fd_reference, ev, mol, coordinates; h = 2.0e-3, δ = 5.0e-12)
        D(x, s) = (ev(moved(mol, x, s))[1] - ev(moved(mol, x, -s))[1]) / 2s
        return fd_reference([D(x, h) for x in coordinates], [D(x, 2h) for x in coordinates], [D(x, 4h) for x in coordinates], δ, h)
    end
end

# Class (b), the bound of `fd_reference`: the energy's change in a field `F` is `F · tr(P² D)`, which tests `P²` alone.
@testitem "mp2 density: dipole" setup = [Fixtures, FDHessian, MP2FD] begin
    using QuantumEngine.Integrals: dipole
    using LinearAlgebra: dot
    for (mol, basis, f, k) in (
            (Fixtures.water(), "sto-3g", 0, 3), (Fixtures.water(), "sto-3g", 1, 3), (Fixtures.water(), "6-31g", 1, 3), (Fixtures.oh_radical(), "sto-3g", 1, 3),
            (Fixtures.h3o_plus(), "sto-3g", 0, 1), (Fixtures.h3o_plus(), "sto-3g", 1, 2), (Fixtures.nh3_cation(), "sto-3g", 0, 2), (Fixtures.nh3_cation(), "sto-3g", 1, 1),
        )
        _, ws = relaxed(mol, basis, f)
        D = dipole(build_basis(mol, basis))[k]
        d = sum(P -> dot(P, D), ws.density.P)
        h = 2.0e-3
        E(s) = field_energy(mol, basis, f, s .* (1:3 .== k))
        diff(s) = (E(s) - E(-s)) / 2s
        R, bound = FDHessian.fd_reference([diff(h)], [diff(2h)], [diff(4h)], 5.0e-12, h)
        @test abs(d - R[1]) < bound[1]
        @test abs(d) > 1.0e-3
    end
end

# The occupied–virtual block of `W²` in the form without the response equation,
# `½P_ai(ε_a + ε_i) + ½h(L^v + L^o + G[P²])_ai`, equals the block built with it.
@testitem "mp2 density: w symmetric" setup = [Fixtures, MP2FD] begin
    using LinearAlgebra: tr
    for (mol, h) in ((Fixtures.water(), 2), (Fixtures.oh_radical(), 1), (Fixtures.h3o_plus(), 2), (Fixtures.nh3_cation(), 1))
        scf, ws = relaxed(mol, "sto-3g", 1)
        d = ws.density
        for σ in eachindex(d.P)
            C, ε = scf.mo_coefficients[σ], scf.mo_energies[σ]
            no = size(ws.Lo[σ], 2)
            Gvo = C[:, (no + 1):end]' * ws.V[σ][:, :, 1] * C[:, 1:no]
            P, W = ws.Pmo[σ][(no + 1):end, 1:no], ws.Wmo[σ][(no + 1):end, 1:no]
            other = P .* (ε[(no + 1):end] .+ ε[1:no]') ./ 2 .+ h .* (ws.Lv[σ] .+ ws.Lo[σ] .+ Gvo) ./ 2
            # Class (c): the response is solved to 1e-11 relative; measured 2.7e-14.
            @test maximum(abs, other - W) < 1.0e-12
            @test iszero(maximum(abs, d.P[σ] - d.P[σ]')) && iszero(maximum(abs, d.W[σ] - d.W[σ]'))
        end
    end
end

@testitem "mp2 density: rhf equals uhf" setup = [Fixtures, MP2FD] begin
    using QuantumEngine.SCF: SCFState, resume_scf, UnrestrictedReference, HartreeFock, PackedJK
    using QuantumEngine.Integrals: RIContext
    using QuantumEngine.Correlation: FrozenCore, MP2GradientWorkspace, mp2_relaxed_density!
    for mol in (Fixtures.water(), Fixtures.h3o_plus())
        bs = build_basis(mol, "sto-3g")
        _, r = relaxed(mol, "sto-3g", 1; c = (1.2, 1 / 3))
        st = SCFState(UnrestrictedReference(), mol, bs, HartreeFock(PackedJK()); options = OPTIONS)
        scf = resume_scf(st)
        u = MP2GradientWorkspace(scf, st.builder, RIContext(bs, build_basis(mol, "def2-universal-jkfit")), mol; frozen = FrozenCore(1))
        mp2_relaxed_density!(u, scf; c = (1.2, 1 / 3), response_tol = 1.0e-11)
        # Class (c): two SCF runs with the commutator at 1e-10; measured 1.4e-13, 1.4e-12 and 7.9e-13.
        @test abs(r.density.E - u.density.E) < 1.0e-11
        @test maximum(abs, r.density.P[1] - sum(u.density.P)) < 1.0e-10
        @test maximum(abs, r.density.W[1] - sum(u.density.W)) < 1.0e-10
    end
end

@testitem "mp2 gradient: h2" setup = [Fixtures, FDHessian, MP2FD] begin
    mol = Fixtures.h2()
    ev = evaluator("6-31g")
    E, G = ev(mol)
    R, bound = fd_gradient(FDHessian.fd_reference, ev, mol, [6])
    @test abs(G[6] - R[1]) < bound[1]
end

@testitem "mp2 gradient: water" setup = [Fixtures, FDHessian, MP2FD] begin
    using QuantumEngine.Correlation: FrozenCore
    mol = Fixtures.water()
    # With and without the frozen core in STO-3G, and with it in 6-31G: z of oxygen, y and z of one hydrogen.
    for (basis, f) in (("sto-3g", 1), ("sto-3g", 0), ("6-31g", 1))
        ev = evaluator(basis; frozen = FrozenCore(f))
        _, G = ev(mol)
        xs = [3, 5, 6]
        R, bound = fd_gradient(FDHessian.fd_reference, ev, mol, xs)
        @test all(abs.(G[xs] - R) .< bound)
        # Class (b): the net force, and the components that vanish for a planar molecule, are sums of a few hundred terms of size ≤ 1; measured 4.5e-15.
        @test maximum(abs, sum(G; dims = 2)) < 256 * eps()
        @test maximum(abs, G[1, :]) < 256 * eps()
    end
end

# The gradient without the frozen–active block of `P²` misses the finite difference of the energy by far more than the bound of "mp2 gradient: water".
@testitem "mp2 gradient: frozen core load-bearing" setup = [Fixtures, FDHessian, MP2FD] begin
    mol = Fixtures.water()
    energy(m) = scaled(m, "sto-3g", 1)
    _, G = energy(mol)
    R, bound = fd_gradient(FDHessian.fd_reference, energy, mol, [3])
    @test abs(G[3] - R[1]) < bound[1]
    function without_block(ws, scf)
        Pmo = zero(ws.Pmo[1])
        Pmo[1:1, 2:5] = ws.Pmo[1][1:1, 2:5]
        Pmo[2:5, 1:1] = ws.Pmo[1][2:5, 1:1]
        C = scf.mo_coefficients[1]
        ws.density.P[1] .-= C * Pmo * C'
        return nothing
    end
    _, G0 = scaled(mol, "sto-3g", 1; change = without_block)
    @test abs(G0[3] - R[1]) > 100 * bound[1]
end

# Degenerate π orbitals: no denominator between two occupied or two virtual orbitals appears.
@testitem "mp2 gradient: n2" setup = [Fixtures, FDHessian, MP2FD] begin
    mol = Fixtures.n2()
    ev = evaluator("sto-3g")
    _, G = ev(mol)
    @test all(isfinite, G)
    R, bound = fd_gradient(FDHessian.fd_reference, ev, mol, [6])
    @test abs(G[6] - R[1]) < bound[1]
    @test maximum(abs, G[1:2, :]) < 256 * eps()    # class (b): measured 4.2e-16
end

# No element of symmetry, restricted (H3O+) and unrestricted (NH3+), with and without a frozen core: components of every atom, so that no
# term of the density or of the response can hide behind a zero.
@testitem "mp2 gradient: no symmetry" setup = [Fixtures, FDHessian, MP2FD] begin
    for mol in (Fixtures.h3o_plus(), Fixtures.nh3_cation())
        ev = evaluator("sto-3g")
        _, G = ev(mol)
        R, bound = fd_gradient(FDHessian.fd_reference, ev, mol, [2, 7])
        @test all(abs.(G[[2, 7]] - R) .< bound)
    end
end

@testitem "mp2 gradient: no symmetry, every atom" setup = [Fixtures, FDHessian, MP2FD] begin
    using QuantumEngine.Correlation: FrozenCore
    for mol in (Fixtures.h3o_plus(), Fixtures.nh3_cation()), f in 0:1
        ev = evaluator("sto-3g"; frozen = FrozenCore(f))
        _, G = ev(mol)
        xs = [1, 2, 6, 7, 11]
        R, bound = fd_gradient(FDHessian.fd_reference, ev, mol, xs)
        @test all(abs.(G[xs] - R) .< bound)
        @test minimum(abs, G[xs]) > 1.0e-4
    end
end

# The spin-scaled energy of a double hybrid's PT2 term, `c_os E_os + c_ss E_ss`.
@testitem "mp2 gradient: spin scaling" setup = [Fixtures, FDHessian, MP2FD] begin
    for mol in (Fixtures.h3o_plus(), Fixtures.nh3_cation())
        energy(m) = scaled(m, "sto-3g", 1, (1.2, 1 / 3))
        _, G = energy(mol)
        R, bound = fd_gradient(FDHessian.fd_reference, energy, mol, [2, 7])
        @test all(abs.(G[[2, 7]] - R) .< bound)
    end
end

@testitem "mp2 gradient: oh" setup = [Fixtures, FDHessian, MP2FD] begin
    mol = Fixtures.oh_radical()
    ev = evaluator("sto-3g")
    _, G = ev(mol)
    R, bound = fd_gradient(FDHessian.fd_reference, ev, mol, [6])
    @test abs(G[6] - R[1]) < bound[1]
end

# Every J/K path of the Hartree–Fock part, restricted (H3O+) and unrestricted (NH3+), both without symmetry, each against the energy of its own path.
@testitem "mp2 gradient: paths" setup = [Fixtures, FDHessian, MP2FD] begin
    using QuantumEngine.SCF: DirectJK, RIJ, RIJK, RIK
    for mol in (Fixtures.h3o_plus(), Fixtures.nh3_cation())
        aux = build_basis(mol, "def2-universal-jkfit")
        for jk in (DirectJK(), RIJ(aux), RIJK(aux), RIK(aux))
            ev = evaluator("sto-3g"; jk)
            _, G = ev(mol)
            R, bound = fd_gradient(FDHessian.fd_reference, ev, mol, [7])
            # The fitted paths leave out the derivative of the projector onto the kept metric eigenvalues: below 1e-8 for
            # Hartree–Fock ("two-electron gradient: default cut").
            @test abs(G[7] - R[1]) < bound[1] + (jk isa DirectJK ? 0.0 : 1.0e-8)
        end
    end
end

# The auxiliary functions in several blocks, in the cross term and in the terms of the correlation integrals, against all at once.
@testitem "mp2 gradient: blocks of auxiliary functions" setup = [Fixtures, MP2FD] begin
    using QuantumEngine.SCF: RIJK
    for mol in (Fixtures.h3o_plus(), Fixtures.nh3_cation())
        jk = RIJK(build_basis(mol, "def2-universal-jkfit"))
        E, G = scaled(mol, "sto-3g", 1; jk)
        Eb, Gb = scaled(mol, "sto-3g", 1; jk, blocked = true)
        # Class (c): the same SCF, the sums in another order.
        @test abs(E - Eb) < 1.0e-12 && maximum(abs, G - Gb) < 1.0e-11
    end
end

# Float32 against Float64 on one fitting set, through the evaluator: the energy, the density and the gradient.
@testitem "mp2 gradient: Float32" setup = [Fixtures, MP2FD] begin
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.SCF: SCFOptions, HartreeFock, PackedJK
    using QuantumEngine.Correlation: MP2Evaluator
    for mol in (Fixtures.water(), Fixtures.nh3_cation())
        run(T) = MP2Evaluator(Evaluator(HartreeFock(PackedJK()), "sto-3g"; scf_options = SCFOptions{T}(; max_iterations = 200)); aux_basis = "sto-3g")(mol)
        (E, G), (E32, G32) = run(Float64), run(Float32)
        @test E32 isa Float32 && eltype(G32) === Float32
        # Class (c), an SCF run in each type: measured 2.2e-7 relative and 4.0e-6 Ha/bohr.
        @test abs(E32 - E) < 3.0e-6 * abs(E) && maximum(abs, G32 - G) < 5.0e-5
    end
end

# Net force and torque of a bent water molecule in a general orientation.
@testitem "mp2 gradient: sum rules" setup = [Fixtures, MP2FD] begin
    using LinearAlgebra: cross
    mol = Molecule([Atom("O", [0.1, -0.2, 0.3]), Atom("H", [1.5, 0.4, 0.9]), Atom("H", [-0.7, 1.1, -0.8])])
    _, G = evaluator("sto-3g")(mol)
    torque = sum(cross(collect(mol.atoms[A].position), G[:, A]) for A in 1:3)
    @test maximum(abs, sum(G; dims = 2)) < 256 * eps()    # class (b): measured 1.2e-15
    # Class (c): the basis is invariant to rotation, and the SCF commutator is converged to 1e-10; measured 8.8e-12.
    @test maximum(abs, torque) < 1.0e-10
end

@testitem "mp2 opt: h2" setup = [Fixtures, MP2FD] begin
    using QuantumEngine.Geometry: optimize, OptimizationOptions
    ev = evaluator("6-31g")
    mol = Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, 1.4])])
    r = optimize(ev, mol; options = OptimizationOptions{Float64}(; grad_tol = 1.0e-6, rms_grad_tol = 1.0e-6, energy_tol = 1.0e-10))
    d = sqrt(sum(abs2, r.geometry[:, 1] .- r.geometry[:, 2]))
    @test abs(d - 1.39) < 0.02
    # A stationary point: the energy rises on both sides.
    at(x) = ev(Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, x])]))[1]
    @test at(d) < at(d - 0.01) && at(d) < at(d + 0.01)
end

@testitem "mp2 gradient: metric cutoff and errors" setup = [Fixtures, MP2FD] begin
    using QuantumEngine.Errors: NotImplemented
    using QuantumEngine.SCF: run_scf, RestrictedOpenReference, HartreeFock, KohnSham, PackedJK
    using QuantumEngine.Integrals: RIContext
    using QuantumEngine.Gradients: Evaluator, GradientResult, GradientWorkspace
    using QuantumEngine: Gradients
    using QuantumEngine.Correlation: FrozenCore, MP2Evaluator, MP2GradientWorkspace, mp2_gradient!, dropped_metric_eigenvalues
    mol = Fixtures.water()
    bs, aux = build_basis(mol, "sto-3g"), build_basis(mol, "def2-universal-jkfit")
    @test iszero(dropped_metric_eigenvalues(RIContext(bs, aux; relative_cutoff = 0.0)))
    cut = RIContext(bs, aux; relative_cutoff = 1.0e-3)
    n = count(<=(1.0e-3 * maximum(1 ./ cut.inv_metric[cut.inv_metric .> 0])), 1 ./ cut.inv_metric[cut.inv_metric .> 0])
    @test dropped_metric_eigenvalues(cut) >= n > 0
    ev = evaluator("sto-3g")
    ev(mol)
    @test ev.dropped == dropped_metric_eigenvalues(RIContext(bs, aux))

    scf, ws = relaxed(mol, "sto-3g", 1)
    builder = QuantumEngine.SCF.fock_builder(HartreeFock(PackedJK()), scf.reference, bs, mol, zeros(7, 7), zeros(7, 7); nworkers = 1, memory_limit_bytes = 10^8)
    gws = GradientWorkspace(mol, bs, builder)
    @test_throws "correlation: the MP2 gradient needs an RIContext built with deriv_order = 1" mp2_gradient!(GradientResult{Float64}(3), ws, gws, scf)
    close(gws)
    ctx = RIContext(bs, aux; deriv_order = 1)
    @test_throws "above memory_limit_bytes = 1000" MP2GradientWorkspace(scf, builder, ctx, mol; memory_limit_bytes = 1000)
    @test_throws "correlation: 5 frozen orbitals leave none of the 5 occupied ones active" MP2GradientWorkspace(scf, builder, ctx, mol; frozen = FrozenCore(5))
    h = Fixtures.h_atom()
    ro = run_scf(RestrictedOpenReference(), h, build_basis(h, "sto-3g"), HartreeFock(PackedJK()))
    @test_throws "correlation: the MP2 density is not defined on a restricted open-shell result" MP2GradientWorkspace(ro, builder, ctx, h)
    ks = Evaluator(KohnSham(QuantumEngine.DFT.resolve_functional(Val(:pbe), Float64), PackedJK()), "sto-3g")
    @test_throws NotImplemented MP2Evaluator(ks)
    @test Gradients.mp2_evaluator(ev.ev, "sto-3g").aux_basis.name == "sto-3g"
end
