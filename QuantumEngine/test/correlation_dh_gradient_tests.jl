# The gradient of the double hybrids: the relaxed PT2 density on Kohn–Sham orbitals against the PT2 energy in an electric field, the gradient against
# finite differences of the energy, and the Hartree–Fock limit of a functional without a semilocal part.

@testmodule DHFD begin
    using QuantumEngine
    using QuantumEngine.SCF: SCFState, resume_scf, SCFOptions, RestrictedReference, UnrestrictedReference, KohnSham, HartreeFock, PackedJK, WithField
    using QuantumEngine.DFT: XCSecondWorkspace, build_grid, grid_level_spec, pt2, resolve_functional, xc_kernel_contract!, xc_potential_gradient!
    using QuantumEngine.Integrals: RIContext
    using QuantumEngine.Correlation: FrozenCore, MP2GradientWorkspace, mp2_relaxed_density!, ri_mo_integrals, double_hybrid_energy, frozen_core, mp2_gradient!
    using QuantumEngine.SCF: solve_response!, response_apply!
    using QuantumEngine.Gradients: Gradients, GradientWorkspace, GradientResult
    using QuantumEngine.DFT: XCSpec
    using PureXC: PureXC, XC, pbe_x, p86_c
    using StaticArrays: SVector

    const AUX = "def2-universal-jkfit"
    # The PT2 energy is of first order in the orbital error, so the commutator is converged to 1e-10.
    const OPTIONS = SCFOptions(energy_tol = 1.0e-12, commutator_tol = 1.0e-10, density_tol = 1.0e-11, max_iterations = 300)
    reference(mol) = mol.multiplicity == 1 ? RestrictedReference() : UnrestrictedReference()
    method(spec, jk = PackedJK()) = KohnSham(spec, jk; grid = grid_level_spec(0))

    """
        continuous_dsd() -> XCSpec

    DSD-PBEP86 with a P86 correlation whose Perdew–Zunger part is continuous. The energy per electron of Perdew and Zunger has two branches that meet at
    `r_s = 1`; with their printed constants it jumps there by 3.2e-5 Ha (`PureXC/specs/lda/lda_c_pz.md`, section 8), so the energy of a grid jumps
    when the density of a point passes `n = 3/(4π)`, and no finite difference converges to a derivative. Here the constants `B` and `D` of the branch `r_s < 1` are those that make
    the value and the slope continuous. Every formula and code path is that of DSD-PBEP86.
    """
    function continuous_dsd()
        p = p86_c()
        # `(γ, β₁, β₂, A, B, C, D)`: `γ/(1 + β₁ √r + β₂ r)` above 1, `A ln r + B + C r ln r + D r` below.
        function join_branches((γ, β1, β2, A, _, C, _))
            q = 1 + β1 + β2
            D = -γ * (β1 / 2 + β2) / q^2 - A - C
            return (γ, β1, β2, A, γ / q - D, C, D)
        end
        pz = PureXC.PZ81Correlation{Float64}(join_branches(p.pz.U), join_branches(p.pz.P), p.pz.thresholds)
        c = PureXC.P86Correlation{Float64}(p.a, p.b, p.α, p.β, p.γ, p.δ, p.ftilde, pz, p.thresholds)
        return XCSpec(:dsd_continuous, XC(((0.3, pbe_x()), (0.43, c)); exx = 0.7, pt2 = (0.53, 0.25)), :gga)
    end

    """
        relaxed(mol, basis, spec, f) -> (scf, ws)

    The converged Kohn–Sham run of `mol` with the double hybrid `spec` on grid level 0, and the workspace holding its relaxed PT2 density
    with `f` frozen orbitals.
    """
    function relaxed(mol, basis, spec, f)
        bs = build_basis(mol, basis)
        st = SCFState(reference(mol), mol, bs, method(spec); options = OPTIONS)
        scf = resume_scf(st)
        xc = XCSecondWorkspace(spec, build_grid(mol, bs, grid_level_spec(0)), bs, mol; nmax = 1)
        ws = MP2GradientWorkspace(scf, st.builder, RIContext(bs, build_basis(mol, AUX)), mol; frozen = FrozenCore(f), xc)
        mp2_relaxed_density!(ws, scf; c = pt2(spec), response_tol = 1.0e-11)
        close(ws)
        close(st)
        return scf, ws
    end

    # The PT2 energy of the run `r` in the basis `bs`, scaled by the fractions of `spec`, and the total energy.
    function energies(r, spec, bs, mol, f)
        ctx = RIContext(bs, build_basis(mol, AUX))
        ns = length(r.mo_coefficients) == 1 ? (r.n_alpha,) : (r.n_alpha, r.n_beta)
        mos = Tuple(ri_mo_integrals(ctx, r.mo_coefficients[s], ns[s], bs.nao - ns[s]; frozen = f) for s in eachindex(ns))
        return double_hybrid_energy(r, spec, length(mos) == 1 ? mos[1] : mos; frozen = f)
    end

    # The total energy of `mol`, `(E,)`: the function the finite differences take.
    function energy(mol, basis, spec; jk = PackedJK(), frozen = frozen_core(mol))
        bs = build_basis(mol, basis)
        st = SCFState(reference(mol), mol, bs, method(spec, jk); options = OPTIONS)
        r = resume_scf(st)
        close(st)
        return (energies(r, spec, bs, mol, frozen).E_total,)
    end

    # `(E, G)` of the double hybrid through `mp2_energy_gradient`.
    function gradient(mol, basis, spec; jk = PackedJK(), frozen = nothing, ref = reference(mol))
        bs = build_basis(mol, basis)
        st = SCFState(ref, mol, bs, method(spec, jk); options = OPTIONS)
        r = resume_scf(st)
        close(st)
        g = Gradients.mp2_energy_gradient(mol, bs, r, st.builder, build_basis(mol, AUX); frozen, c = pt2(spec))
        return g.energy, g.gradient.total
    end

    # The rounding of the energy: a sum over the `50 · 110` points of every atom, `npts eps` times its size, taken as 10 Ha.
    rounding(mol) = 5500 * length(mol.atoms) * eps() * 10

    # The gradient with one use of the kernel left out: `:rhs`, `:response`, `:weighted` or `:potential`; `:none` leaves out nothing. The operator is
    # linear, so each change of the orbital response `ΔU` moves `P²` by `C_v ΔU C_oᵀ + h.c.` and `W²` by `h G[ΔP²]_ij` and `ε_i ΔP²_ai`. Restricted.
    function without(mol, basis, spec, what)
        bs = build_basis(mol, basis)
        st = SCFState(reference(mol), mol, bs, method(spec); options = OPTIONS)
        r = resume_scf(st)
        close(st)
        grid = build_grid(mol, bs, grid_level_spec(0))
        xc = XCSecondWorkspace(spec, grid, bs, mol; nmax = 1)
        ws = MP2GradientWorkspace(r, st.builder, RIContext(bs, build_basis(mol, AUX); deriv_order = 1), mol; frozen = frozen_core(mol), xc)
        d = mp2_relaxed_density!(ws, r; c = pt2(spec), response_tol = 1.0e-11)
        C, no = r.mo_coefficients[1], r.n_alpha
        Co, Cv = C[:, 1:no], C[:, (no + 1):end]
        kernel(D) = xc_kernel_contract!(zeros(bs.nao, bs.nao, 1), xc, r.density[1], reshape(D, bs.nao, bs.nao, 1))[:, :, 1]
        function respond!(ΔU)
            ΔP = Cv * ΔU * Co'
            ΔP += ΔP'
            V = (zeros(bs.nao, bs.nao, 1),)
            response_apply!(V, ws.rws, (reshape(ΔP, bs.nao, bs.nao, 1),))
            Wvo = Cv * (ΔU .* r.mo_energies[1][1:no]') * Co'
            d.P[1] .+= ΔP
            d.W[1] .+= 2 .* Co * (Co' * V[1][:, :, 1] * Co) * Co' .+ Wvo .+ Wvo'
            xc_potential_gradient!(fill!(ws.v.Gxc, 0), xc, r.density[1], d.P[1])
            return nothing
        end
        if what === :rhs
            P = copy(ws.v.Pmo[1])
            P[1:no, (no + 1):end] .= 0
            P[(no + 1):end, 1:no] .= 0
            rhs = (reshape(2 .* Cv' * kernel(C * P * C') * Co, :, no, 1),)
            U = (zero(rhs[1]),)
            solve_response!(U, ws.rws, rhs; tol = 1.0e-11)
            respond!(U[1][:, :, 1])
        elseif what === :response
            weights, rhs, U = copy(grid.weights), map(copy, ws.v.rhs), map(zero, ws.v.U)
            fill!(grid.weights, 0)
            solve_response!(U, ws.rws, rhs; tol = 1.0e-11)
            copyto!(grid.weights, weights)
            respond!(U[1][:, :, 1] - ws.v.U[1][:, :, 1])
        elseif what === :weighted
            d.W[1] .-= 2 .* Co * (Co' * kernel(d.P[1]) * Co) * Co'
        elseif what === :potential
            fill!(ws.v.Gxc, 0)
        end
        gws = GradientWorkspace(mol, bs, st.builder; pt2_elsewhere = true)
        res = mp2_gradient!(GradientResult{Float64}(length(mol.atoms)), ws, gws, r)
        close(gws)
        close(ws)
        return res.total
    end

    # The scaled PT2 energy with every orbital relaxed in the electric field `F`.
    function field_energy(mol, basis, spec, f, F)
        bs = build_basis(mol, basis)
        st = SCFState(reference(mol), mol, bs, WithField(method(spec), SVector{3}(F)); options = OPTIONS)
        r = resume_scf(st)
        close(st)
        return energies(r, spec, bs, mol, FrozenCore(f)).E_pt2
    end
end

# A directional finite difference of the energy of a double hybrid against the projection of its analytic gradient.
@testmodule DHDirectional begin
    using ..DHFD: rounding
    using ..DirFD
    using ..FDHessian

    """
        directional(energy, mol, G; h = 2.0e-3) -> (g, R, bound)

    The projection `g` of the gradient `G` (3 × natom) on `DirFD.direction(mol)`, and the finite-difference reference `R` of the same directional derivative of
    `energy(mol)[1]` with its bound, from the three central differences of `fd_reference` (six energies). The direction `d` (natom × 3) defaults to one that has an unequal nonzero component on every
    coordinate, so a wrong entry of any atom's gradient moves the projection.
    """
    function directional(energy, mol, G; h = 2.0e-3, d = DirFD.direction(mol))
        D(s) = (energy(DirFD.displaced(mol, d, s))[1] - energy(DirFD.displaced(mol, d, -s))[1]) / 2s
        R, bound = FDHessian.fd_reference([D(h)], [D(2h)], [D(4h)], rounding(mol), h)
        return sum(G .* permutedims(d)), only(R), only(bound)
    end
end

# Class (b), the bound of `fd_reference`: the energy's change in a field `F` is `F · tr(P² D)`, which tests `P²` alone.
@testitem "dh density: dipole" setup = [Fixtures, FDHessian, DHFD] tags = [:checks] begin
    using QuantumEngine.System: PointCharge
    using StaticArrays: SVector
    using QuantumEngine.Integrals: dipole
    using QuantumEngine.DFT: resolve_functional
    using LinearAlgebra: dot
    # The two π orbitals of the free OH radical differ by the anisotropy of the grid only, and the SCF does not settle on one of them (‖[F, P]‖ = 3.6e-6
    # after 300 iterations), so its response has no well-defined solution either. A point charge beside the axis separates them; the molecule stays a doublet with a π hole.
    oh = Molecule(Fixtures.oh_radical().atoms; multiplicity = 2, point_charges = [PointCharge(0.5, SVector(5.0, 0.0, 0.5))])
    for (mol, spec) in ((Fixtures.water(), resolve_functional(Val(:b2plyp))), (oh, DHFD.continuous_dsd())), f in 0:1
        _, ws = DHFD.relaxed(mol, "sto-3g", spec, f)
        D = dipole(build_basis(mol, "sto-3g"))[3]
        d = sum(P -> dot(P, D), ws.v.density.P)
        h = 2.0e-3
        E(s) = DHFD.field_energy(mol, "sto-3g", spec, f, (0.0, 0.0, s))
        diff(s) = (E(s) - E(-s)) / 2s
        R, bound = FDHessian.fd_reference([diff(h)], [diff(2h)], [diff(4h)], 5.0e-12, h)
        println("dh density $(spec.name), $(f) frozen: tr(P² D) = $(d), difference $(d - R[1]), bound $(bound[1])")
        @test abs(d - R[1]) < bound[1]
        @test abs(d) > 1.0e-3
    end
end

# A functional whose semilocal part has weight zero, with full exact exchange, is Hartree–Fock plus MP2.
@testitem "dh density: mp2 limit" setup = [Fixtures, MP2FD, DHFD] tags = [:checks] begin
    using QuantumEngine.DFT: XCSpec
    using PureXC: XC, pbe_x
    spec = XCSpec(:hf_limit, XC(((0.0, pbe_x()),); exx = 1, pt2 = (1, 1)), :gga)
    for mol in (Fixtures.h3o_plus(), Fixtures.nh3_cation())
        r, ws = DHFD.relaxed(mol, "sto-3g", spec, 1)
        r0, ws0 = MP2FD.relaxed(mol, "sto-3g", 1)
        d, d0 = ws.v.density, ws0.v.density
        dP = maximum(maximum(abs, a - b) for (a, b) in zip(d.P, d0.P))
        dW = maximum(maximum(abs, a - b) for (a, b) in zip(d.W, d0.W))
        println("dh density, Hartree–Fock limit: ΔE $(d.E - d0.E), max |ΔP| $(dP), max |ΔW| $(dW)")
        # Class (c), as in "mp2 density: rhf equals uhf": two SCF runs with the commutator at 1e-10. Here both take the same steps; measured 0.
        @test abs(r.energy - r0.energy) < 1.0e-11 * abs(r0.energy)
        @test abs(d.E - d0.E) < 1.0e-11
        @test dP < 1.0e-10
        @test dW < 1.0e-10
    end
end

@testitem "dh density: errors" setup = [Fixtures] tags = [:checks] begin
    using QuantumEngine.SCF: SCFState, resume_scf, RestrictedReference, KohnSham, HartreeFock, PackedJK
    using QuantumEngine.DFT: XCSecondWorkspace, build_grid, grid_level_spec, resolve_functional
    using QuantumEngine.Integrals: RIContext
    using QuantumEngine.Correlation: MP2GradientWorkspace
    mol = Fixtures.h2()
    bs = build_basis(mol, "sto-3g")
    ctx = RIContext(bs, build_basis(mol, "def2-universal-jkfit"))
    spec, grid = resolve_functional(Val(:b2plyp)), grid_level_spec(0)
    xc = XCSecondWorkspace(spec, build_grid(mol, bs, grid), bs, mol; nmax = 1)
    ks = SCFState(RestrictedReference(), mol, bs, KohnSham(spec, PackedJK(); grid))
    @test_throws "scf: a Kohn–Sham builder needs the exchange-correlation kernel workspace `xc`" MP2GradientWorkspace(resume_scf(ks), ks.builder, ctx, mol)
    close(ks)
    hf = SCFState(RestrictedReference(), mol, bs, HartreeFock(PackedJK()))
    @test_throws "scf: a Hartree–Fock builder takes no exchange-correlation kernel workspace" MP2GradientWorkspace(resume_scf(hf), hf.builder, ctx, mol; xc)
    close(hf)
end

# Class (b), the bound of `fd_reference`, in every finite-difference item below; the grid is rebuilt at each geometry.
@testitem "dh gradient: no symmetry" setup = [Fixtures, FDHessian, MP2FD, DHFD] tags = [:checks] begin
    using QuantumEngine.DFT: resolve_functional
    mol, spec, xs = Fixtures.h3o_plus(), resolve_functional(Val(:b2plyp)), [2, 7]
    E, G = DHFD.gradient(mol, "sto-3g", spec)
    @test isapprox(E, DHFD.energy(mol, "sto-3g", spec)[1]; rtol = DHFD.rounding(mol) / abs(E))
    R, bound = fd_gradient(FDHessian.fd_reference, m -> DHFD.energy(m, "sto-3g", spec), mol, xs; δ = DHFD.rounding(mol))
    println("dh gradient b2plyp: G − R = $(G[xs] - R), bound $(bound)")
    @test all(abs.(G[xs] - R) .< bound)
    # Every term is added to one atom and subtracted from another. Class (c): measured 7.8e-15.
    @test maximum(abs, sum(G; dims = 2)) < 5.0e-13
end

@testitem "dh gradient: all coordinates" setup = [Fixtures, FDHessian, MP2FD, DHFD, DirFD, DHDirectional] tags = [:checks] begin
    using QuantumEngine.DFT: resolve_functional
    using QuantumEngine.Correlation: FrozenCore
    mol, spec = Fixtures.h3o_plus(), resolve_functional(Val(:b2plyp))
    for frozen in (FrozenCore(1), FrozenCore(0))
        _, G = DHFD.gradient(mol, "sto-3g", spec; frozen)
        g, R, bound = DHDirectional.directional(m -> DHFD.energy(m, "sto-3g", spec; frozen), mol, G)
        println("dh gradient b2plyp, $(frozen): G·d − R = $(g - R), bound $(bound)")
        @test abs(g - R) < bound
    end
end

# DSD-PBEP86 has different factors for the two spin parts, and the ammonia cation is unrestricted.
@testitem "dh gradient: dsd" setup = [Fixtures, FDHessian, MP2FD, DHFD, DirFD, DHDirectional] tags = [:checks] begin
    using QuantumEngine.Correlation: FrozenCore
    using QuantumEngine.DFT: resolve_functional, pt2
    mol = Fixtures.nh3_cation()
    @test pt2(resolve_functional(Val(:dsd_pbep86)))[1] != pt2(resolve_functional(Val(:dsd_pbep86)))[2]
    # The default frozen core, and every electron correlated.
    spec = DHFD.continuous_dsd()
    for frozen in (FrozenCore(1), FrozenCore(0))
        _, G = DHFD.gradient(mol, "sto-3g", spec; frozen)
        g, R, bound = DHDirectional.directional(m -> DHFD.energy(m, "sto-3g", spec; frozen), mol, G)
        println("dh gradient $(spec.name), NH3+, $(frozen): G·d − R = $(g - R), bound $(bound)")
        @test abs(g - R) < bound
    end
    # The published functional against the continuous one: their energies per electron differ by at most 3.2e-5 Ha, weighted with 0.43. Class (c): the gradients
    # differ by 2.7e-7, while the published functional is 2.3e-5 from its own finite difference, whose energies jump.
    spec = resolve_functional(Val(:dsd_pbep86))
    _, G = DHFD.gradient(mol, "sto-3g", spec)
    _, C = DHFD.gradient(mol, "sto-3g", DHFD.continuous_dsd())
    # The energies of the published functional jump with the orbital occupations, so the check is along the first atom alone, the coordinates on which the old check asserted the discrepancy.
    d = zeros(length(mol.atoms), 3)
    d[1, :] = [1.0, 2.0, 3.0] / sqrt(14)
    g, R, bound = DHDirectional.directional(m -> DHFD.energy(m, "sto-3g", spec), mol, G; d)
    println("dh gradient dsd_pbep86, NH3+: max |G − continuous| = $(maximum(abs, G - C)), |G·d − R| = $(abs(g - R)), $(abs(g - R) / bound) bounds")
    @test abs(g - R) / bound > 10
    @test maximum(abs, G - C) < 5.0e-6
end

@testitem "dh gradient: mpw2plyp" setup = [Fixtures, FDHessian, MP2FD, DHFD] tags = [:checks] begin
    using QuantumEngine.DFT: resolve_functional
    mol, spec = Fixtures.h2(), resolve_functional(Val(:mpw2plyp))
    _, G = DHFD.gradient(mol, "6-31g", spec)
    R, bound = fd_gradient(FDHessian.fd_reference, m -> DHFD.energy(m, "6-31g", spec), mol, [6]; δ = DHFD.rounding(mol))
    println("dh gradient mpw2plyp, H2: G − R = $(G[6] - R[1]), bound $(bound[1])")
    @test abs(G[6] - R[1]) < bound[1]
end

@testitem "dh gradient: paths" setup = [Fixtures, FDHessian, MP2FD, DHFD] tags = [:checks] begin
    using QuantumEngine.DFT: resolve_functional
    using QuantumEngine.SCF: PackedJK, DirectJK, RIJ, RIJK, RIK
    mol, spec = Fixtures.water(), resolve_functional(Val(:b2plyp))
    # The fitted paths rebuild their auxiliary basis set with the molecule.
    paths = (_ -> PackedJK(), _ -> DirectJK(), m -> RIJ(build_basis(m, DHFD.AUX)), m -> RIJK(build_basis(m, DHFD.AUX)), m -> RIK(build_basis(m, DHFD.AUX)))
    for (path, x) in zip(paths, (3, 5, 6, 3, 5))
        _, G = DHFD.gradient(mol, "sto-3g", spec; jk = path(mol))
        R, bound = fd_gradient(FDHessian.fd_reference, m -> DHFD.energy(m, "sto-3g", spec; jk = path(m)), mol, [x]; δ = DHFD.rounding(mol))
        println("dh gradient $(nameof(typeof(path(mol)))), coordinate $(x): G − R = $(G[x] - R[1]), bound $(bound[1])")
        @test abs(G[x] - R[1]) < bound[1]
    end
end

@testitem "dh gradient: every term load-bearing" setup = [Fixtures, FDHessian, MP2FD, DHFD] tags = [:checks] begin
    using QuantumEngine.DFT: resolve_functional
    mol, spec, xs = Fixtures.water(), resolve_functional(Val(:b2plyp)), [3, 5, 6]
    R, bound = fd_gradient(FDHessian.fd_reference, m -> DHFD.energy(m, "sto-3g", spec), mol, xs; δ = DHFD.rounding(mol))
    @test all(abs.(DHFD.without(mol, "sto-3g", spec, :none)[xs] - R) .< bound)
    for what in (:rhs, :response, :weighted, :potential)
        w = maximum(abs.(DHFD.without(mol, "sto-3g", spec, what)[xs] - R) ./ bound)
        println("dh gradient without the kernel in $(what): $(w) bounds")
        @test w > 10
    end
end

@testitem "dh gradient: mp2 limit" setup = [Fixtures, MP2FD, DHFD] tags = [:checks] begin
    using QuantumEngine.DFT: XCSpec
    using PureXC: XC, pbe_x
    spec = XCSpec(:hf_limit, XC(((0.0, pbe_x()),); exx = 1, pt2 = (1, 1)), :gga)
    for mol in (Fixtures.h3o_plus(), Fixtures.nh3_cation())
        E, G = DHFD.gradient(mol, "sto-3g", spec)
        E0, G0 = MP2FD.evaluator("sto-3g")(mol)
        println("dh gradient, Hartree–Fock limit: ΔE $(E - E0), max |ΔG| $(maximum(abs, G - G0))")
        # Both take the same steps and give the same bits (measured 0); the bounds are those of two responses solved to 1e-8.
        @test abs(E - E0) < 1.0e-10
        @test maximum(abs, G - G0) < 1.0e-8
    end
end

@testitem "dh gradient: rhf equals uhf" setup = [Fixtures, DHFD] tags = [:checks] begin
    using QuantumEngine.DFT: resolve_functional
    using QuantumEngine.SCF: UnrestrictedReference
    mol = Fixtures.h3o_plus()
    for word in (:b2plyp, :dsd_pbep86)
        spec = resolve_functional(Val(word))
        E, G = DHFD.gradient(mol, "sto-3g", spec)
        Eu, Gu = DHFD.gradient(mol, "sto-3g", spec; ref = UnrestrictedReference())
        println("dh gradient $(word): ΔE $(E - Eu), max |ΔG| $(maximum(abs, G - Gu))")
        # Class (c): two SCF runs with the commutator at 1e-10 and two responses solved to 1e-8; measured 1.3e-13 and 8.4e-13.
        @test abs(E - Eu) < 1.0e-11
        @test maximum(abs, G - Gu) < 5.0e-11
    end
end

@testitem "dh gradient: sum rules" setup = [Fixtures, DHFD] tags = [:checks] begin
    using QuantumEngine.DFT: resolve_functional
    using LinearAlgebra: cross
    for (mol, word) in ((Fixtures.h3o_plus(), :b2plyp), (Fixtures.nh3_cation(), :dsd_pbep86))
        _, G = DHFD.gradient(mol, "sto-3g", resolve_functional(Val(word)))
        torque = sum(cross(collect(a.position), G[:, k]) for (k, a) in enumerate(mol.atoms))
        println("dh gradient $(word): net force $(vec(sum(G; dims = 2))), net torque $(torque)")
        # Class (c): measured 7.8e-15.
        @test maximum(abs, sum(G; dims = 2)) < 5.0e-13
        # The grid keeps its axes when the molecule turns, so the torque is the rotational error of grid level 0. Class (c): measured 2.6e-4 and 1.2e-4.
        @test maximum(abs, torque) < 2.5e-3
    end
end

@testitem "dh gradient: refused" setup = [Fixtures, DHFD] tags = [:checks] begin
    using QuantumEngine.SCF: SCFState, resume_scf, RestrictedReference, KohnSham, PackedJK, HartreeFock, WithField
    using StaticArrays: SVector
    using QuantumEngine.DFT: resolve_functional, grid_level_spec
    using QuantumEngine.Gradients: GradientWorkspace, mp2_energy_gradient
    using QuantumEngine.Errors: NotImplemented
    mol, spec, grid = Fixtures.h2(), resolve_functional(Val(:b2plyp)), grid_level_spec(0)
    bs, aux = build_basis(mol, "sto-3g"), build_basis(mol, DHFD.AUX)
    st = SCFState(RestrictedReference(), mol, bs, KohnSham(spec, PackedJK(); grid))
    r = resume_scf(st)
    close(st)
    @test_throws NotImplemented GradientWorkspace(mol, bs, st.builder)
    @test_throws "correlation: the exchange-correlation kernel of the orbital response needs" mp2_energy_gradient(mol, bs, r, st.builder, aux; memory_limit_bytes = 400_000)
    field = SCFState(RestrictedReference(), mol, bs, WithField(HartreeFock(PackedJK()), SVector(0.0, 0.0, 1.0e-3)))
    rf = resume_scf(field)
    close(field)
    @test_throws "correlation: the MP2 gradient takes an HFBuilder or a KSBuilder, not a FieldBuilder" mp2_energy_gradient(mol, bs, rf, field.builder, aux)
    @test_throws "correlation: the fitted integrals of the MP2 gradient do not fit" mp2_energy_gradient(mol, bs, r, st.builder, aux; memory_limit_bytes = 500)
end

@testitem "dh gradient: float32" setup = [Fixtures, DHFD] tags = [:checks] begin
    using QuantumEngine.SCF: SCFState, resume_scf, RestrictedReference, SCFOptions
    using QuantumEngine.DFT: resolve_functional, pt2
    using QuantumEngine.Gradients: mp2_energy_gradient
    mol = Fixtures.water()
    function run(::Type{T}) where {T}
        spec, bs = resolve_functional(Val(:b2plyp), T), build_basis(mol, "sto-3g", T)
        st = SCFState(RestrictedReference(), mol, bs, DHFD.method(spec); options = SCFOptions{T}())
        r = resume_scf(st)
        close(st)
        # The Coulomb metric of a JK fitting set is not positive definite in Float32, so the orbital basis is the auxiliary basis as well.
        g = mp2_energy_gradient(mol, bs, r, st.builder, bs; c = pt2(spec))
        return g.energy, g.gradient.total
    end
    (E, G), (E32, G32) = run(Float64), run(Float32)
    d = maximum(abs, G32 - G)
    println("dh gradient float32: ΔE $(E32 - E), max |ΔG| $(d)")
    @test E32 isa Float32 && eltype(G32) === Float32
    # Class (c), an SCF run in each type: measured 2.5e-5 Ha and 4.4e-6 Ha/bohr.
    @test abs(E32 - E) < 3.0e-4
    @test d < 5.0e-5
end

# The memory count against the workspace itself.
@testitem "dh gradient: kernel memory" setup = [Fixtures, DHFD] tags = [:checks] begin
    using QuantumEngine.DFT: XCSecondWorkspace, xc_second_bytes, build_grid, grid_level_spec, pt2, resolve_functional
    using QuantumEngine.SCF: SCFState, resume_scf, RestrictedReference
    using QuantumEngine.Gradients: mp2_energy_gradient
    using QuantumEngine.Correlation: _mp2_workspace_bytes, _response_kernel
    using QuantumEngine.Integrals: RIContext
    for (mol, basis) in ((Fixtures.water(), "sto-3g"), (Fixtures.benzene(), "6-31g")), nworkers in 1:min(2, Threads.nthreads())
        bs = build_basis(mol, basis)
        grid = build_grid(mol, bs, grid_level_spec(0))
        ws = XCSecondWorkspace(resolve_functional(Val(:b2plyp)), grid, bs, mol; nworkers, nmax = 1)
        # Without the grid, the basis set and the molecule, which the run holds already.
        held = Base.summarysize(ws) - Base.summarysize((grid, bs, mol))
        n = xc_second_bytes(Float64, bs.nao, length(mol.atoms), grid.max_batch; nworkers, nmax = 1)
        close(ws)
        println("kernel workspace, $(length(mol.atoms)) atoms, $(nworkers) workers: $(held) bytes, counted $(n)")
        # Measured counts of 0.989 and 1.003 times the bytes held; the buffers of the Becke workspace are counted generously.
        @test 0.95 * held < n < 1.1 * held
    end
    # A limit just below and just at what keeps the kernel at the grid points: the same gradient, and no error of the smaller one.
    mol, spec = Fixtures.water(), resolve_functional(Val(:b2plyp))
    bs, aux = build_basis(mol, "sto-3g"), build_basis(mol, DHFD.AUX)
    st = SCFState(RestrictedReference(), mol, bs, DHFD.method(spec); options = DHFD.OPTIONS)
    r = resume_scf(st)
    grid = st.builder.xc.ws.job.grid
    kernel(limit, reserve) = _response_kernel(st.builder.xc, bs, mol, 1, limit, 1, reserve)
    own = Int(xc_second_bytes(Float64, bs.nao, 3, grid.max_batch; nworkers = 1, nmax = 1))
    table = 8 * sizeof(grid.weights)
    for (limit, kept) in ((own + table + 999, false), (own + table + 1000, true))
        xc, left = kernel(limit, 1000)
        @test (!isempty(xc.job.table), left) == (kept, kept ? 1000 : table + 999)
        close(xc)
    end
    ctx = RIContext(bs, aux; deriv_order = 1)
    reserve = Int(4 * _mp2_workspace_bytes(ctx, st.builder, bs.nao, (5,), (2,), 1))
    close(ctx)
    a, b = (mp2_energy_gradient(mol, bs, r, st.builder, aux; c = pt2(spec), memory_limit_bytes = own + table + reserve + d).gradient.total for d in (-1, 0))
    @test isapprox(a, b; rtol = 1.0e-12)
    close(st)
end

# The kernel and the response share the workers of the gradient, and every pool gives its threads back, also after an error.
@testitem "dh gradient: workers" setup = [Fixtures, DHFD] tags = [:checks] begin
    using QuantumEngine.DFT: resolve_functional, pt2, XCGradientWorkspace
    using QuantumEngine.SCF: SCFState, resume_scf, RestrictedReference
    using QuantumEngine.Gradients: mp2_energy_gradient
    using QuantumEngine.Correlation: _response_workers
    using QuantumEngine.Integrals: _HELD_THREADS
    @test all(n -> sum(_response_workers(0, n)) - 2 == max(n - 1, 0) && all(>=(1), _response_workers(0, n)), 1:8)
    @test all(n -> _response_workers(nothing, n) == (1, n), 1:8)
    if Threads.nthreads() >= 2
        mol, spec = Fixtures.h3o_plus(), resolve_functional(Val(:b2plyp))
        bs, aux = build_basis(mol, "sto-3g"), build_basis(mol, DHFD.AUX)
        st = SCFState(RestrictedReference(), mol, bs, DHFD.method(spec); options = DHFD.OPTIONS)
        r = resume_scf(st)
        close(st)
        held = _HELD_THREADS[]
        a, b = (mp2_energy_gradient(mol, bs, r, st.builder, aux; c = pt2(spec), nworkers).gradient.total for nworkers in 1:2)
        println("dh gradient: two workers max |ΔG| = $(maximum(abs, a - b))")
        # Class (b): sums over the points of the grid in another order, `npts eps` times terms of size 1.
        @test maximum(abs, a - b) < DHFD.rounding(mol)
        @test _HELD_THREADS[] == held
        # The integrals, the kernel and the density in turn do not fit.
        for memory_limit_bytes in (1000, 1_500_000, 2_950_000)
            @test_throws ArgumentError mp2_energy_gradient(mol, bs, r, st.builder, aux; c = pt2(spec), nworkers = 2, memory_limit_bytes)
            @test _HELD_THREADS[] == held
        end
    end
end
