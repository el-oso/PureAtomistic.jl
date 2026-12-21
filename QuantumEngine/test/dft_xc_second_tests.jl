# The second-order exchange-correlation terms: the kernel contracted with perturbed density
# matrices, against central differences of the XC potential matrix along each perturbation.

@testmodule XCSecondCheck begin
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: run_scf, RestrictedReference, UnrestrictedReference, HartreeFock, DirectJK, SCFOptions
    using QuantumEngine.DFT: build_grid, grid_level_spec, resolve_functional, XCWorkspace, xc_energy_potential!,
        XCSecondWorkspace, xc_kernel_contract!

    export setup_rhf, setup_uhf, perturbations, vxc, fd_kernel, kernel

    const OPTIONS = SCFOptions(energy_tol = 1.0e-10, max_iterations = 200)

    # The basis, the level-1 grid and the converged Hartree–Fock run of `mol`: the kernel is checked at
    # whatever density it is given, the run only supplies a realistic one.
    function setup_rhf(mol)
        bs = build_basis(mol, "sto-3g")
        return bs, build_grid(mol, bs, grid_level_spec(1)), run_scf(RestrictedReference(), mol, bs, HartreeFock(DirectJK()); options = OPTIONS)
    end
    function setup_uhf(mol)
        bs = build_basis(mol, "sto-3g")
        return bs, build_grid(mol, bs, grid_level_spec(1)), run_scf(UnrestrictedReference(), mol, bs, HartreeFock(DirectJK()); options = OPTIONS)
    end

    # Three perturbed density matrices of the orbitals `C` with `nocc` occupied: two response densities
    # `C_v U C_oᵀ + h.c.` of fixed amplitudes `U` (the form of the coupled-perturbed equations) and one
    # reweighting of the occupied orbitals.
    function perturbations(C, nocc)
        nao = size(C, 1)
        Co = C[:, 1:nocc]
        Cv = C[:, (nocc + 1):end]
        D = zeros(nao, nao, 3)
        for k in 1:2
            U = [0.1 * sin(3i + 5j + 7k) for i in axes(Cv, 2), j in axes(Co, 2)]
            X = Cv * U * Co'
            D[:, :, k] = X + X'
        end
        d = [0.2 * cos(2i) for i in 1:nocc]
        D[:, :, 3] = Co * (d .* Co')
        return D
    end

    # The XC potential of `method` at `P` (closed shell) or `(Pα, Pβ)`, the latter as `[Vα; Vβ]`.
    function vxc(method, grid, bs, P)
        ws = XCWorkspace{Float64}(resolve_functional(Val(method), Float64), grid, bs)
        V = zeros(bs.nao, bs.nao)
        xc_energy_potential!(V, ws, P)
        close(ws)
        return V
    end
    function vxc(method, grid, bs, Pα, Pβ)
        ws = XCWorkspace{Float64}(resolve_functional(Val(method), Float64), grid, bs)
        Vα, Vβ = zeros(bs.nao, bs.nao), zeros(bs.nao, bs.nao)
        xc_energy_potential!(Vα, Vβ, ws, Pα, Pβ)
        close(ws)
        return vcat(Vα, Vβ)
    end

    # `reference` (`FDHessian.fd_reference`) applied to the derivative of `V(ε)` at 0 from central differences at `h`, `2h`
    # and `4h`, and its bound. `δ`, the rounding of one potential entry, is that of a sum over the
    # `npts` grid points, `npts eps` times the sum of the magnitudes of its terms, with that sum taken
    # as the largest entry of the potential.
    function fd_kernel(reference, V, npts, h)
        Ds = map((h, 2h, 4h)) do s
            (V(s) .- V(-s)) ./ (2s)
        end
        δ = npts * eps() * maximum(abs, V(0.0))
        return reference(Ds..., δ, h)
    end

    # `xc_kernel_contract!` of `method` with `nmax` and `nworkers`.
    function kernel(method, grid, bs, mol, P, D; nmax = 8, nworkers = 1)
        ws = XCSecondWorkspace{Float64}(resolve_functional(Val(method), Float64), grid, bs, mol; nmax, nworkers)
        V = similar(D)
        xc_kernel_contract!(V, ws, P, D)
        close(ws)
        return V
    end
    function kernel(method, grid, bs, mol, Pα, Pβ, Dα, Dβ; nmax = 8)
        ws = XCSecondWorkspace{Float64}(resolve_functional(Val(method), Float64), grid, bs, mol; nmax)
        Vα, Vβ = similar(Dα), similar(Dβ)
        xc_kernel_contract!(Vα, Vβ, ws, Pα, Pβ, Dα, Dβ)
        close(ws)
        return Vα, Vβ
    end
end

@testitem "xc kernel contract: fd of vxc" setup = [Fixtures, FDHessian, XCSecondCheck] begin
    using QuantumEngine.SCF: total_density
    using OffsetArrays: OffsetArray
    mol = Fixtures.water()
    bs, grid, r = XCSecondCheck.setup_rhf(mol)
    P = total_density(r)
    D = XCSecondCheck.perturbations(r.mo_coefficients[1], r.n_alpha)
    npts = length(grid.weights)
    # Within the bound of `fd_reference` for every entry; measured max |K − R| / bound 1.8e-5 (LDA) and
    # 2.6e-5 (PBE), so the rounding term of the bound dominates.
    for method in (:lda, :pbe)
        K = XCSecondCheck.kernel(method, grid, bs, mol, P, D)
        worst = 0.0
        for k in axes(D, 3)
            R, bound = XCSecondCheck.fd_kernel(FDHessian.fd_reference, s -> XCSecondCheck.vxc(method, grid, bs, P .+ s .* D[:, :, k]), npts, 1.0e-3)
            worst = max(worst, maximum(abs.(K[:, :, k] .- R) ./ bound))
            @test all(abs.(K[:, :, k] .- R) .<= bound)
        end
        println("xc kernel contract $(method): max |K − R| / bound = $(worst)")
        # One density per pass against eight (the default): each density is contracted on its own in
        # the same order, so the measured difference is 0 and the check is `==`.
        @test XCSecondCheck.kernel(method, grid, bs, mol, P, D; nmax = 1) == K
        # Two workers reduce their sums in another order: class (c); measured 8.7e-18 (LDA) and 2.1e-17
        # (PBE) against max |K| ≈ 0.04.
        if Threads.nthreads() >= 2
            d2 = maximum(abs, XCSecondCheck.kernel(method, grid, bs, mol, P, D; nworkers = 2) .- K)
            println("xc kernel contract $(method): two workers max |ΔK| = $(d2)")
            @test d2 <= 1.0e-13 * maximum(abs, K)
        end
        # Offset axes on every argument give the same numbers.
        Do = OffsetArray(D, -1, 3, 10)
        Ko = XCSecondCheck.kernel(method, grid, bs, mol, OffsetArray(P, 2, -2), Do)
        @test axes(Ko) == axes(Do)
        @test parent(Ko) == K
    end
end

@testitem "xc kernel contract: tpss" setup = [Fixtures, FDHessian, XCSecondCheck] begin
    using QuantumEngine.SCF: total_density
    mol = Fixtures.water()
    bs, grid, r = XCSecondCheck.setup_rhf(mol)
    P = total_density(r)
    D = XCSecondCheck.perturbations(r.mo_coefficients[1], r.n_alpha)
    npts = length(grid.weights)
    # Measured max |K − R| / bound 2.9e-5.
    K = XCSecondCheck.kernel(:tpss, grid, bs, mol, P, D)
    ratios = Float64[]
    for k in axes(D, 3)
        R, bound = XCSecondCheck.fd_kernel(FDHessian.fd_reference, s -> XCSecondCheck.vxc(:tpss, grid, bs, P .+ s .* D[:, :, k]), npts, 1.0e-3)
        push!(ratios, maximum(abs.(K[:, :, k] .- R) ./ bound))
        @test all(abs.(K[:, :, k] .- R) .<= bound)
    end
    println("xc kernel contract tpss: max |K − R| / bound = $(maximum(ratios))")
end

@testitem "xc kernel contract: unrestricted pbe" setup = [Fixtures, FDHessian, XCSecondCheck] begin
    using QuantumEngine.SCF: total_density
    # OH UHF: each spin pair against the difference of [Vα; Vβ] along it.
    mol = Fixtures.oh_radical()
    bs, grid, r = XCSecondCheck.setup_uhf(mol)
    Pα, Pβ = r.density
    Dα = XCSecondCheck.perturbations(r.mo_coefficients[1], r.n_alpha)
    Dβ = XCSecondCheck.perturbations(r.mo_coefficients[2], r.n_beta)
    npts = length(grid.weights)
    # Measured max |K − R| / bound 3.4e-5 (PBE), 2.3e-5 (TPSS).
    for method in (:pbe, :tpss)
        Kα, Kβ = XCSecondCheck.kernel(method, grid, bs, mol, Pα, Pβ, Dα, Dβ)
        worst = 0.0
        for k in axes(Dα, 3)
            R, bound = XCSecondCheck.fd_kernel(FDHessian.fd_reference, s -> XCSecondCheck.vxc(method, grid, bs, Pα .+ s .* Dα[:, :, k], Pβ .+ s .* Dβ[:, :, k]), npts, 1.0e-3)
            Kk = vcat(Kα[:, :, k], Kβ[:, :, k])
            worst = max(worst, maximum(abs.(Kk .- R) ./ bound))
            @test all(abs.(Kk .- R) .<= bound)
        end
        println("xc kernel contract unrestricted $(method): max |K − R| / bound = $(worst)")
        @test XCSecondCheck.kernel(method, grid, bs, mol, Pα, Pβ, Dα, Dβ; nmax = 1) == (Kα, Kβ)
    end
    # A closed shell through the spin path: Pα = Pβ = P/2 and Dα = Dβ = D/2 give the restricted
    # kernel in each spin; the same terms summed in another order (class (c)). Measured max |Kσ − K|
    # 7e-18 (LDA, PBE) and 2.8e-17 (TPSS) against max |K| ≈ 0.04, a relative 6e-16.
    mol = Fixtures.water()
    bs, grid, r = XCSecondCheck.setup_rhf(mol)
    P = total_density(r)
    D = XCSecondCheck.perturbations(r.mo_coefficients[1], r.n_alpha)
    for method in (:lda, :pbe, :tpss)
        K = XCSecondCheck.kernel(method, grid, bs, mol, P, D)
        Kα, Kβ = XCSecondCheck.kernel(method, grid, bs, mol, P ./ 2, P ./ 2, D ./ 2, D ./ 2)
        d = max(maximum(abs, Kα .- K), maximum(abs, Kβ .- K))
        println("xc kernel contract closed shell $(method): max |Kσ − K| = $(d), max |K| = $(maximum(abs, K))")
        @test d <= 1.0e-12 * maximum(abs, K)
    end
end

@testitem "xc kernel contract: errors" setup = [Fixtures] begin
    using QuantumEngine: build_basis
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.DFT: build_grid, grid_level_spec, resolve_functional, XCSecondWorkspace, xc_kernel_contract!
    mol = Fixtures.water()
    bs = build_basis(mol, "sto-3g")
    grid = build_grid(mol, bs, grid_level_spec(1))
    spec = resolve_functional(Val(:pbe), Float64)
    @test_throws "dft: nmax must be at least 1, got 0" XCSecondWorkspace(spec, grid, bs, mol; nmax = 0)
    @test_throws "dft: a shell of the basis is on atom 3, but the molecule has 2 atoms" XCSecondWorkspace(spec, grid, bs, Molecule(mol.atoms[1:2]; multiplicity = 2))
    moved = Molecule([Atom(a.symbol, a.position .+ [0.0, 0.0, 0.01]) for a in mol.atoms])
    @test_throws "dft: a shell of atom 1 is centered at" XCSecondWorkspace(spec, grid, bs, moved)
    @test_throws "dft: nworkers must be at least 1, got 0" XCSecondWorkspace(spec, grid, bs, mol; nworkers = 0)
    @test_throws "dft: the exchange-correlation kernel supports the families lda, gga and mgga, not none (method rhf)" XCSecondWorkspace(resolve_functional(Val(:rhf), Float64), grid, bs, mol)
    @test_throws "but the workspace is for Float32" XCSecondWorkspace{Float32}(spec, grid, bs, mol)
    ws = XCSecondWorkspace(spec, grid, bs, mol)
    n = bs.nao
    P = zeros(n, n)
    @test_throws "dft: V must be $n × $n × K, got 6 × $n × 2" xc_kernel_contract!(zeros(6, n, 2), ws, P, zeros(n, n, 2))
    @test_throws "dft: V must have the third axis of the densities" xc_kernel_contract!(zeros(n, n, 3), ws, P, zeros(n, n, 2))
    @test_throws "dft: the density matrix must be" xc_kernel_contract!(zeros(n, n, 2), ws, zeros(n, 2), zeros(n, n, 2))
    @test_throws "dft: Dβ must have the third axis" xc_kernel_contract!(zeros(n, n, 2), zeros(n, n, 2), ws, P, P, zeros(n, n, 2), zeros(n, n, 1))
    close(ws)
end
