# The second-order exchange-correlation terms: the kernel contracted with perturbed density
# matrices, against central differences of the XC potential matrix along each perturbation.

@testmodule XCSecondCheck begin
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: run_scf, RestrictedReference, UnrestrictedReference, HartreeFock, DirectJK, SCFOptions
    using QuantumEngine.DFT: build_grid, grid_level_spec, AtomicGridSpec, resolve_functional, XCWorkspace, xc_energy_potential!,
        XCSecondWorkspace, xc_kernel_contract!

    export setup_rhf, setup_uhf, perturbations, vxc, fd_kernel, kernel

    const OPTIONS = SCFOptions(energy_tol = 1.0e-10, max_iterations = 200)

    # The basis, a grid and the converged Hartree–Fock run of `mol`: the kernel is checked at
    # whatever density it is given, the run only supplies a realistic one, and on any grid the contraction is the exact derivative of the potential on that grid.
    function setup_rhf(mol, grid = AtomicGridSpec(20, 50))
        bs = build_basis(mol, "sto-3g")
        return bs, build_grid(mol, bs, grid), run_scf(RestrictedReference(), mol, bs, HartreeFock(DirectJK()); options = OPTIONS)
    end
    function setup_uhf(mol)
        bs = build_basis(mol, "sto-3g")
        return bs, build_grid(mol, bs, AtomicGridSpec(20, 50)), run_scf(UnrestrictedReference(), mol, bs, HartreeFock(DirectJK()); options = OPTIONS)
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
    # Within the bound of `fd_reference` for every entry; measured max |K − R| / bound 3.5e-4 (LDA) and
    # 1.8e-4 (PBE), so the rounding term of the bound dominates.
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
        # the same order, so the check takes the rounding of a repeat, 8 eps.
        @test all(isapprox.(XCSecondCheck.kernel(method, grid, bs, mol, P, D; nmax = 1), K; rtol = 8eps()))
        # Two workers reduce their sums in another order: class (c); measured 6.9e-18 (LDA) and 6.9e-18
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
        @test all(isapprox.(parent(Ko), K; rtol = 8eps()))
    end
end

@testitem "xc kernel contract: tpss" setup = [Fixtures, FDHessian, XCSecondCheck] begin
    using QuantumEngine.SCF: total_density
    mol = Fixtures.water()
    bs, grid, r = XCSecondCheck.setup_rhf(mol)
    P = total_density(r)
    D = XCSecondCheck.perturbations(r.mo_coefficients[1], r.n_alpha)
    npts = length(grid.weights)
    # Measured max |K − R| / bound 3.4e-4.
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
    # Measured max |K − R| / bound 4.9e-4 (PBE), 3.0e-4 (TPSS).
    for method in (:pbe, :tpss, :b2plyp, :dsd_pbep86, :mpw2plyp)
        Kα, Kβ = XCSecondCheck.kernel(method, grid, bs, mol, Pα, Pβ, Dα, Dβ)
        worst = 0.0
        for k in axes(Dα, 3)
            R, bound = XCSecondCheck.fd_kernel(FDHessian.fd_reference, s -> XCSecondCheck.vxc(method, grid, bs, Pα .+ s .* Dα[:, :, k], Pβ .+ s .* Dβ[:, :, k]), npts, 1.0e-3)
            Kk = vcat(Kα[:, :, k], Kβ[:, :, k])
            worst = max(worst, maximum(abs.(Kk .- R) ./ bound))
            @test all(abs.(Kk .- R) .<= bound)
        end
        println("xc kernel contract unrestricted $(method): max |K − R| / bound = $(worst)")
        @test all(((X, Y),) -> all(isapprox.(X, Y; rtol = 8eps())), zip(XCSecondCheck.kernel(method, grid, bs, mol, Pα, Pβ, Dα, Dβ; nmax = 1), (Kα, Kβ)))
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

# In Float32 the second derivatives of B88 overflow in the far tail of the density.
@testitem "xc kernel contract: float32" setup = [Fixtures, XCSecondCheck] tags = [:checks] begin
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: total_density
    using QuantumEngine.DFT: build_grid, grid_level_spec, resolve_functional, XCSecondWorkspace, xc_kernel_contract!, _drop_overflow!
    using PureXC: xc_evaluate!
    mol = Fixtures.water()
    bs, grid, r = XCSecondCheck.setup_rhf(mol, grid_level_spec(1))
    P = total_density(r)
    D = XCSecondCheck.perturbations(r.mo_coefficients[1], r.n_alpha)
    bs32 = build_basis(mol, "sto-3g", Float32)
    grid32 = build_grid(mol, bs32, grid_level_spec(1), Float32)
    for method in (:pbe, :blyp)
        K = XCSecondCheck.kernel(method, grid, bs, mol, P, D)
        ws = XCSecondWorkspace(resolve_functional(Val(method), Float32), grid32, bs32, mol)
        K32 = xc_kernel_contract!(zeros(Float32, size(D)), ws, Float32.(P), Float32.(D))
        close(ws)
        d = maximum(abs, K32 - K) / maximum(abs, K)
        println("xc kernel contract float32 $(method): max |K32 − K| / max |K| = $(d)")
        @test d < 1.0e-4
    end
    # One point of the tail, `ρ = 2.6e-15` and `|∇ρ| = 1e-14`, beside an ordinary one: the second derivative itself is above the largest Float32.
    ρ, σ = [2.6e-15, 0.1], [1.0e-28, 0.01]
    out(T) = (; e = zeros(T, 1, 2), vrho = zeros(T, 1, 2), vsigma = zeros(T, 1, 2), v2rho2 = zeros(T, 1, 2), v2rhosigma = zeros(T, 1, 2), v2sigma2 = zeros(T, 1, 2))
    o, o32 = out(Float64), out(Float32)
    xc_evaluate!(o, resolve_functional(Val(:blyp)).functional, Val(2), ρ, σ)
    xc_evaluate!(o32, resolve_functional(Val(:blyp), Float32).functional, Val(2), Float32.(ρ), Float32.(σ))
    println("xc second float32: v2sigma2 of BLYP in the tail $(o.v2sigma2[1]) and $(o32.v2sigma2[1])")
    @test floatmax(Float32) < o.v2sigma2[1] < 0.01 / sqrt(σ[1])^3
    @test !isfinite(o32.v2sigma2[1])
    second = (:v2rho2, :v2rhosigma, :v2sigma2)
    kept, kept32 = deepcopy(o), deepcopy(o32)
    _drop_overflow!(o, Val(:gga))
    _drop_overflow!(o32, Val(:gga))
    for k in second
        @test isapprox(o[k], kept[k]; rtol = 8 * eps())
        @test iszero(o32[k][1]) && isapprox(o32[k][2], kept32[k][2]; rtol = 8 * eps(Float32))
        # Class (c): one ordinary point in each type.
        @test isapprox(o32[k][2], o[k][2]; rtol = 1.0e-4)
    end
end

# A triplet, against the two-spin form along `(D/2, −D/2)`, which "xc kernel contract: unrestricted pbe" checks by finite differences; and the kernel that a
# workspace keeps, in an order in which a table of another kernel or of another density would be read if it were not filled again.
@testitem "xc kernel contract: triplet and kept kernel" setup = [Fixtures, XCSecondCheck] tags = [:checks] begin
    using QuantumEngine.SCF: total_density
    using QuantumEngine.DFT: resolve_functional, XCSecondWorkspace, xc_hessian_fixed!, xc_kernel_contract!, xc_potential_gradient!
    mol = Fixtures.water()
    bs, grid, r = XCSecondCheck.setup_rhf(mol)
    P = total_density(r)
    D = XCSecondCheck.perturbations(r.mo_coefficients[1], r.n_alpha)
    Q = P .+ 0.01 .* D[:, :, 3]
    for method in (:lda, :pbe, :tpss)
        spec = resolve_functional(Val(method), Float64)
        fresh(; keep = 0, nmax = 4, nworkers = 1) = XCSecondWorkspace{Float64}(spec, grid, bs, mol; keep, nmax, nworkers)
        closed(ws, P, triplet) = xc_kernel_contract!(similar(D), ws, P, D; triplet)
        function pair(ws, P)
            V, W = similar(D), similar(D)
            xc_kernel_contract!(V, W, ws, P ./ 2, P ./ 2, D ./ 2, D ./ -2)
            return V, W
        end
        V, W = pair(fresh(), P)
        T = closed(fresh(), P, true)
        d = maximum(abs, T - V) / maximum(abs, V)
        println("xc kernel contract $(method): triplet against the two-spin form $(d), the two spins $(maximum(abs, V + W) / maximum(abs, V))")
        # Class (a): the same sum over the points; the largest entry is a sum of terms of one sign near the nuclei.
        @test d < 1.0e-12
        S = closed(fresh(), P, false)
        TQ = closed(fresh(), Q, true)
        # The traced gradient of one and of two spin densities, which reads the same kernel. The references have the worker count of the run, whose sums over the
        # points then have the same order, so repeats compare within the rounding of the last bits.
        traced(ws, P) = xc_potential_gradient!(zeros(3, 3), ws, P, D[:, :, 1])
        traced_pair(ws, P) = xc_potential_gradient!(zeros(3, 3), ws, P ./ 2, P ./ 2, D[:, :, 1], D[:, :, 2])
        function once(f, nworkers, P)
            w = fresh(; nworkers)
            value = f(w, P)
            close(w)
            return value
        end
        # The meta-GGA kernel takes every combination of kept densities and workers; the other two functionals one combination each, the one with the most state.
        combos = method === :tpss ? ((1, 1), (1, 2), (2, 1), (2, 2)) : ((2, 2),)
        refs = Dict(n => (once(traced, n, P), once(traced, n, Q), once(traced_pair, n, P)) for n in unique(last.(combos)))
        for (keep, nworkers) in combos
            ws = fresh(; keep, nmax = 2, nworkers)
            G, GQ, G2 = refs[nworkers]
            @test closed(ws, P, true) ≈ T rtol = 1.0e-13
            again = closed(ws, P, true)
            @test again == closed(ws, P, true)
            @test closed(ws, P, false) ≈ S rtol = 1.0e-13
            @test closed(ws, P, true) == again
            @test pair(ws, P)[1] ≈ V rtol = 1.0e-13
            @test pair(ws, P)[1] ≈ V rtol = 1.0e-13
            @test closed(ws, Q, true) ≈ TQ rtol = 1.0e-13
            # A pair whose β density alone changes.
            β = (P ./ 2, Q ./ 2)
            V1, V2 = (similar(D), similar(D)), (similar(D), similar(D))
            xc_kernel_contract!(V1..., ws, P ./ 2, β[1], D ./ 2, D ./ -2)
            xc_kernel_contract!(V1..., ws, P ./ 2, β[2], D ./ 2, D ./ -2)
            xc_kernel_contract!(V2..., fresh(), P ./ 2, β[2], D ./ 2, D ./ -2)
            @test V1[1] ≈ V2[1] rtol = 1.0e-13
            # The Hessian at another density voids the kept kernel.
            xc_hessian_fixed!(zeros(9, 9), ws, P)
            @test closed(ws, P, true) == again
            for (A, B) in ((P, G), (Q, GQ), (P, G))
                @test traced(ws, A) ≈ B rtol = 8eps()
            end
            @test closed(ws, P, false) ≈ S rtol = 1.0e-13
            @test traced(ws, P) ≈ G rtol = 8eps()
            @test traced_pair(ws, P) ≈ G2 rtol = 8eps()
            @test closed(ws, P, true) == again
            @test traced(ws, P) ≈ G rtol = 8eps()
            close(ws)
        end
        # Two spin densities that differ, then another β density alone: the kept kernel against a workspace that keeps none.
        A, B = P ./ 2 .+ 0.01 .* D[:, :, 3], P ./ 2
        ws = fresh(; keep = 2, nmax = 2)
        for β in (B, A, B)
            kept, none = map((ws, fresh())) do w
                V, W = similar(D), similar(D)
                xc_kernel_contract!(V, W, w, A, β, D, -D)
                (V, W, xc_potential_gradient!(zeros(3, 3), w, A, β, D[:, :, 1], D[:, :, 2]))
            end
            @test all(isapprox.(kept, none; rtol = 1.0e-13))
        end
        close(ws)
    end
end

@testitem "xc kernel contract: errors" setup = [Fixtures] begin
    using QuantumEngine: build_basis
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.DFT: build_grid, AtomicGridSpec, resolve_functional, XCSecondWorkspace, xc_kernel_contract!
    mol = Fixtures.water()
    bs = build_basis(mol, "sto-3g")
    grid = build_grid(mol, bs, AtomicGridSpec(20, 50))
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
    @test_throws "dft: terms must be Val(:all), Val(:kernel) or Val(:gradient), got Val(:hessian)" XCSecondWorkspace{Float64}(spec, grid, bs, mol, Val(:hessian))
    alone = XCSecondWorkspace(spec, grid, bs, mol, Val(:kernel))
    Q, D = [Float64(i == j) for i in 1:n, j in 1:n], [1.0 / (i + j) for i in 1:n, j in 1:n, _ in 1:1]
    @test xc_kernel_contract!(similar(D), alone, Q, D) == xc_kernel_contract!(similar(D), ws, Q, D)
    @test_throws "dft: a workspace of Val(:kernel) contracts the kernel only" QuantumEngine.DFT.xc_hessian_fixed!(zeros(9, 9), alone, P)
    close(alone)
    both = XCSecondWorkspace(spec, grid, bs, mol, Val(:gradient))
    @test xc_kernel_contract!(similar(D), both, Q, D) == xc_kernel_contract!(similar(D), ws, Q, D)
    traced(ws) = QuantumEngine.DFT.xc_potential_gradient!(zeros(3, 3), ws, Q, D[:, :, 1])
    @test traced(both) == traced(ws)
    @test_throws "dft: a workspace of Val(:gradient) contracts the kernel and the traced gradient only" QuantumEngine.DFT.xc_hessian_fixed!(zeros(9, 9), both, P)
    close(both)
    @test_throws "dft: keep must be 0, 1 or 2, got 3" XCSecondWorkspace{Float64}(spec, grid, bs, mol; keep = 3)
    close(ws)
end

# The nuclear derivatives at a fixed density matrix: the potential matrix and the Hessian of the
# energy, against central differences on displaced molecules with the basis and the grid rebuilt.
@testmodule XCDerivCheck begin
    using QuantumEngine: build_basis
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.SCF: run_scf, RestrictedReference, UnrestrictedReference, HartreeFock, DirectJK, SCFOptions, total_density
    using QuantumEngine.DFT: build_grid, grid_level_spec, resolve_functional, XCWorkspace, xc_energy_potential!,
        XCGradientWorkspace, xc_gradient!, XCSecondWorkspace, xc_potential_derivative!, xc_hessian_fixed!

    # Water moved off its symmetry planes (as `XCGradCheck.skew`), so no derivative is zero by symmetry,
    # and its Hartree–Fock density in STO-3G: the derivatives are checked at whatever density they are
    # given, the run only supplies a realistic one.
    const MOL = Ref{Any}(nothing)
    const DENSITY = Ref{Any}(nothing)
    function water(w)
        if isnothing(MOL[])
            m = Molecule([Atom(x.symbol, [x.position[i] + 0.1 * sin(3n + i) for i in 1:3]) for (n, x) in enumerate(w.atoms)])
            MOL[] = m
            bs = build_basis(m, "sto-3g")
            DENSITY[] = total_density(run_scf(RestrictedReference(), m, bs, HartreeFock(DirectJK()); options = SCFOptions(energy_tol = 1.0e-10)))
        end
        return MOL[], DENSITY[]
    end

    # The OH radical moved off its axis and its UHF spin densities in STO-3G.
    const OH = Ref{Any}(nothing)
    const SPIN_DENSITY = Ref{Any}(nothing)
    function oh(w)
        if isnothing(OH[])
            m = Molecule(
                [Atom(x.symbol, [x.position[i] + 0.1 * sin(3n + i) for i in 1:3]) for (n, x) in enumerate(w.atoms)];
                multiplicity = w.multiplicity, charge = w.charge,
            )
            OH[] = m
            bs = build_basis(m, "sto-3g")
            d = run_scf(UnrestrictedReference(), m, bs, HartreeFock(DirectJK()); options = SCFOptions(energy_tol = 1.0e-10)).density
            SPIN_DENSITY[] = (d[1], d[2])
        end
        return OH[], SPIN_DENSITY[]
    end

    function moved(mol, x, s)
        a, k = (x - 1) ÷ 3 + 1, (x - 1) % 3 + 1
        return Molecule(
            [Atom(y.symbol, [y.position[i] + (n == a && i == k ? s : 0.0) for i in 1:3]) for (n, y) in enumerate(mol.atoms)];
            multiplicity = mol.multiplicity, charge = mol.charge,
        )
    end

    setup(mol, level) = (bs = build_basis(mol, "sto-3g"); (bs, build_grid(mol, bs, grid_level_spec(level))))

    function vxc(mol, method, level, P)
        bs, grid = setup(mol, level)
        ws = XCWorkspace{Float64}(resolve_functional(Val(method), Float64), grid, bs)
        V = zeros(bs.nao, bs.nao)
        xc_energy_potential!(V, ws, P)
        close(ws)
        return V, length(grid.weights)
    end
    # Separate spins (`P` a pair): `[Vα; Vβ]`.
    function vxc(mol, method, level, P::Tuple)
        bs, grid = setup(mol, level)
        ws = XCWorkspace{Float64}(resolve_functional(Val(method), Float64), grid, bs)
        Vα, Vβ = zeros(bs.nao, bs.nao), zeros(bs.nao, bs.nao)
        xc_energy_potential!(Vα, Vβ, ws, P...)
        close(ws)
        return vcat(Vα, Vβ), length(grid.weights)
    end

    # The gradient in coordinate order `3(a − 1) + k`, and the largest magnitude of its two terms.
    function gradient(mol, method, level, P)
        bs, grid = setup(mol, level)
        ws = XCGradientWorkspace{Float64}(resolve_functional(Val(method), Float64), grid, bs, mol)
        G = zeros(length(mol.atoms), 3)
        P isa Tuple ? xc_gradient!(G, ws, P...) : xc_gradient!(G, ws, P)
        scale = maximum(abs, ws.xc) + maximum(abs, ws.xc_weight)
        close(ws)
        return vec(permutedims(G)), scale, length(grid.weights)
    end

    function potential_derivative(mol, method, level, P; nmax = 8, nworkers = 1, coords = 1:(3 * length(mol.atoms)))
        bs, grid = setup(mol, level)
        ws = XCSecondWorkspace{Float64}(resolve_functional(Val(method), Float64), grid, bs, mol; nmax, nworkers)
        if P isa Tuple
            Vα, Vβ = zeros(bs.nao, bs.nao, length(coords)), zeros(bs.nao, bs.nao, length(coords))
            xc_potential_derivative!(Vα, Vβ, ws, P...; coords)
            close(ws)
            return vcat(Vα, Vβ)
        end
        Vx = zeros(bs.nao, bs.nao, length(coords))
        xc_potential_derivative!(Vx, ws, P; coords)
        close(ws)
        return Vx
    end

    # The Hessian and its three terms.
    function hessian(mol, method, level, P; nworkers = 1)
        bs, grid = setup(mol, level)
        ws = XCSecondWorkspace{Float64}(resolve_functional(Val(method), Float64), grid, bs, mol; nworkers)
        n3 = 3 * length(mol.atoms)
        H = zeros(n3, n3)
        P isa Tuple ? xc_hessian_fixed!(H, ws, P...) : xc_hessian_fixed!(H, ws, P)
        terms = copy(ws.hessian)
        close(ws)
        return H, terms
    end

    # `fd_reference` of the derivative of `f(s)` (an array) at 0 from central differences at `h`, `2h`
    # and `4h`, with the rounding `δ` of one entry.
    function fd(reference, f, δ, h)
        Ds = map((h, 2h, 4h)) do s
            (f(s) .- f(-s)) ./ (2s)
        end
        return reference(Ds..., δ, h)
    end

    # The reference Hessian columns `xs` (the derivative of the gradient along each coordinate; all by
    # default) and their bound, cached per system, method, level and columns. `δ` is the rounding of a
    # gradient component, a sum over the grid points: `npts eps` times the larger of its two terms'
    # magnitudes.
    const HREF = Dict{Tuple{Symbol, Symbol, Int, Vector{Int}}, Tuple{Matrix{Float64}, Matrix{Float64}}}()
    function hessian_reference(reference, method, level; system = :water, xs = nothing, h = 1.0e-3)
        mol, P = system === :water ? (MOL[], DENSITY[]) : (OH[], SPIN_DENSITY[])
        cols = isnothing(xs) ? collect(1:(3 * length(mol.atoms))) : collect(xs)
        get!(HREF, (system, method, level, cols)) do
            g0, scale, npts = gradient(mol, method, level, P)
            δ = npts * eps() * scale
            R = zeros(length(g0), length(cols))
            B = zeros(length(g0), length(cols))
            for (i, x) in pairs(cols)
                r, b = fd(reference, s -> gradient(moved(mol, x, s), method, level, P)[1], δ, h)
                R[:, i] = r
                B[:, i] = b
            end
            (R, B)
        end
    end
end

@testitem "xc potential derivative: fd" setup = [Fixtures, FDHessian, XCDerivCheck] begin
    using OffsetArrays: OffsetArray
    mol, P = XCDerivCheck.water(Fixtures.water())
    n3 = 3 * length(mol.atoms)
    # Within the bound of `fd_reference` for every entry; measured max |Vx − R| / bound 7.5e-5 (LDA) and
    # 5.3e-5 (PBE), so the rounding term of the bound dominates.
    for method in (:lda, :pbe)
        Vx = XCDerivCheck.potential_derivative(mol, method, 0, P)
        V0, npts = XCDerivCheck.vxc(mol, method, 0, P)
        # The rounding of one potential entry: a sum over the grid points, `npts eps` times its
        # largest entry.
        δ = npts * eps() * maximum(abs, V0)
        worst = 0.0
        for x in 1:n3
            R, bound = XCDerivCheck.fd(FDHessian.fd_reference, s -> XCDerivCheck.vxc(XCDerivCheck.moved(mol, x, s), method, 0, P)[1], δ, 1.0e-3)
            worst = max(worst, maximum(abs.(Vx[:, :, x] .- R) ./ bound))
            @test all(abs.(Vx[:, :, x] .- R) .<= bound)
        end
        println("xc potential derivative $(method): max |Vx − R| / bound = $(worst)")
        # The three components of all atoms sum to zero (translation); class (c), measured 3.1e-16
        # against max |Vx| ≈ 1, pinned at 1e-12 max |Vx|.
        for k in 1:3
            s = maximum(abs, sum(Vx[:, :, k:3:n3]; dims = 3))
            println("xc potential derivative $(method): translational sum $(k) = $(s)")
            @test s <= 1.0e-12 * maximum(abs, Vx)
        end
        # One coordinate per pass gives the same numbers, and so does a part of the coordinates.
        @test all(isapprox.(XCDerivCheck.potential_derivative(mol, method, 0, P; nmax = 1), Vx; rtol = 8eps()))
        @test all(isapprox.(XCDerivCheck.potential_derivative(mol, method, 0, P; coords = 4:6), Vx[:, :, 4:6]; rtol = 8eps()))
        # Offset axes.
        Po = OffsetArray(P, 2, -2)
        bs, grid = XCDerivCheck.setup(mol, 0)
        ws = XCDerivCheck.XCSecondWorkspace{Float64}(XCDerivCheck.resolve_functional(Val(method), Float64), grid, bs, mol)
        Vo = OffsetArray(zeros(size(Vx)), -1, 3, 10)
        XCDerivCheck.xc_potential_derivative!(Vo, ws, Po)
        @test all(isapprox.(parent(Vo), Vx; rtol = 8eps()))
        @test_throws "dft: Vx must have one slice per coordinate, 9, got 2" XCDerivCheck.xc_potential_derivative!(zeros(size(P)..., 2), ws, P)
        @test_throws "dft: coords must lie in 1:9, got 8:10" XCDerivCheck.xc_potential_derivative!(zeros(size(P)..., 3), ws, P; coords = 8:10)
        close(ws)
    end
end

@testitem "xc hessian fixed: fd of xc gradient" setup = [Fixtures, FDHessian, XCDerivCheck] begin
    using OffsetArrays: OffsetArray
    mol, P = XCDerivCheck.water(Fixtures.water())
    for method in (:lda, :pbe)
        # Measured max |H − R| / bound 8.7e-4 (LDA) and 1.4e-3 (PBE).
        H, terms = XCDerivCheck.hessian(mol, method, 0, P)
        R, bound = XCDerivCheck.hessian_reference(FDHessian.fd_reference, method, 0)
        println("xc hessian fixed $(method): max |H − R| / bound = $(maximum(abs.(H .- R) ./ bound)), max |H| = $(maximum(abs, H))")
        @test all(abs.(H .- R) .<= bound)
        # The sum of the terms, symmetric up to rounding (class (c), pinned at 1e-12 max |H|).
        @test H ≈ sum(terms; dims = 3)[:, :, 1] rtol = 1.0e-14
        @test maximum(abs, H .- H') <= 1.0e-12 * maximum(abs, H)
        # Accumulates into H, through its axes.
        bs, grid = XCDerivCheck.setup(mol, 0)
        ws = XCDerivCheck.XCSecondWorkspace{Float64}(XCDerivCheck.resolve_functional(Val(method), Float64), grid, bs, mol)
        Ho = OffsetArray(copy(H), -1, 4)
        XCDerivCheck.xc_hessian_fixed!(Ho, ws, OffsetArray(P, 3, 0))
        @test all(isapprox.(parent(Ho), 2 .* H; rtol = 8eps()))
        @test_throws "dft: H must be 9 × 9, got 3 × 9" XCDerivCheck.xc_hessian_fixed!(zeros(3, 9), ws, P)
        close(ws)
    end
end

@testitem "xc hessian fixed: translational sum rule" setup = [Fixtures, XCDerivCheck] begin
    mol, P = XCDerivCheck.water(Fixtures.water())
    for method in (:lda, :pbe)
        H, terms = XCDerivCheck.hessian(mol, method, 0, P)
        for t in 1:3
            M = terms[:, :, t]
            # Measured at most 1.7e-15 against max |H| ≈ 0.46; pinned at 1e-12 max |H|.
            r = maximum(abs, [sum(M[i, k:3:end]) for i in axes(M, 1), k in 1:3])
            println("xc hessian fixed $(method) term $(t): max row sum = $(r), max entry = $(maximum(abs, M))")
            @test r <= 1.0e-12 * maximum(abs, H)
        end
    end
end

@testitem "xc hessian fixed: weight terms load-bearing" setup = [Fixtures, FDHessian, XCDerivCheck] begin
    # Each term is unchanged by a rigid translation on its own, so the sum rule cannot see a dropped
    # weight term; the reference can.
    # Measured factors 1.3e8 (without the weight second derivatives) and 2.7e8 (without the cross terms).
    mol, P = XCDerivCheck.water(Fixtures.water())
    H, terms = XCDerivCheck.hessian(mol, :pbe, 0, P)
    R, bound = XCDerivCheck.hessian_reference(FDHessian.fd_reference, :pbe, 0)
    for (name, Hd) in (("weight second derivatives", H .- terms[:, :, 3]), ("cross terms", H .- terms[:, :, 2]))
        f = maximum(abs.(Hd .- R) ./ bound)
        println("xc hessian fixed without the $(name): max |H − R| / bound = $(f)")
        @test f > 10
    end
end

@testitem "xc hessian fixed: tpss" tags = [:checks] setup = [Fixtures, FDHessian, XCDerivCheck] begin
    # Measured max |H − R| / bound 1.8e-3, and max |Vx − R| / bound 9.2e-5 for the potential derivative.
    mol, P = XCDerivCheck.water(Fixtures.water())
    H, _ = XCDerivCheck.hessian(mol, :tpss, 0, P)
    R, bound = XCDerivCheck.hessian_reference(FDHessian.fd_reference, :tpss, 0)
    println("xc hessian fixed tpss: max |H − R| / bound = $(maximum(abs.(H .- R) ./ bound))")
    @test all(abs.(H .- R) .<= bound)
    Vx = XCDerivCheck.potential_derivative(mol, :tpss, 0, P)
    V0, npts = XCDerivCheck.vxc(mol, :tpss, 0, P)
    δ = npts * eps() * maximum(abs, V0)
    ratios = Float64[]
    for x in axes(Vx, 3)
        Rv, bv = XCDerivCheck.fd(FDHessian.fd_reference, s -> XCDerivCheck.vxc(XCDerivCheck.moved(mol, x, s), :tpss, 0, P)[1], δ, 1.0e-3)
        push!(ratios, maximum(abs.(Vx[:, :, x] .- Rv) ./ bv))
        @test all(abs.(Vx[:, :, x] .- Rv) .<= bv)
    end
    println("xc potential derivative tpss: max |Vx − R| / bound = $(maximum(ratios))")
end

@testitem "xc second: threads equal serial" tags = [:checks] setup = [Fixtures, XCDerivCheck] begin
    if Threads.nthreads() >= 2
        mol, P = XCDerivCheck.water(Fixtures.water())
        for method in (:pbe, :tpss)
            H, _ = XCDerivCheck.hessian(mol, method, 0, P)
            H2, _ = XCDerivCheck.hessian(mol, method, 0, P; nworkers = 2)
            Vx = XCDerivCheck.potential_derivative(mol, method, 0, P)
            V2 = XCDerivCheck.potential_derivative(mol, method, 0, P; nworkers = 2)
            # The workers' sums are reduced in another order: class (c); measured 1.0e-15 (PBE) and 1.4e-15
            # (TPSS) for H against max |H| ≈ 0.46, and 2.8e-16 for Vx; pinned at 1e-13 relative.
            println("xc second $(method) two workers: max |ΔH| = $(maximum(abs, H2 .- H)), max |ΔVx| = $(maximum(abs, V2 .- Vx))")
            @test maximum(abs, H2 .- H) <= 1.0e-13 * maximum(abs, H)
            @test maximum(abs, V2 .- Vx) <= 1.0e-13 * maximum(abs, Vx)
        end
    end
end

@testitem "xc second: pbe sum rules" setup = [Fixtures, FDHessian, XCSecondCheck, XCDerivCheck] begin
    # Restricted PBE on the skewed water: one workspace for the kernel contraction, the potential
    # derivative, its trace with a density and the Hessian, each against one column of its finite-difference reference (the trace against the matrices), with
    # the translational sum rules and the main argument errors.
    using QuantumEngine.DFT: resolve_functional, XCSecondWorkspace, xc_kernel_contract!, xc_potential_derivative!, xc_potential_gradient!, xc_hessian_fixed!, xc_second_bytes
    mol, P = XCDerivCheck.water(Fixtures.water())
    bs, grid = XCDerivCheck.setup(mol, 0)
    n, n3, npts = bs.nao, 3 * length(mol.atoms), length(grid.weights)
    ws = XCSecondWorkspace(resolve_functional(Val(:pbe), Float64), grid, bs, mol)
    # The count of the bytes the workspace holds beside the grid, the basis set and the molecule.
    held = Base.summarysize(ws) - Base.summarysize((grid, bs, mol))
    @test 0.95 * held < xc_second_bytes(Float64, n, length(mol.atoms), grid.max_batch; nworkers = 1, nmax = 8) < 1.1 * held
    # The kernel along one symmetric perturbation; measured max |K − R| / bound 7.1e-6.
    D = reshape([0.1 * (sin(i + 2j) + sin(j + 2i)) for i in 1:n, j in 1:n], n, n, 1)
    K = similar(D)
    xc_kernel_contract!(K, ws, P, D)
    R, bound = XCSecondCheck.fd_kernel(FDHessian.fd_reference, s -> XCSecondCheck.vxc(:pbe, grid, bs, P .+ s .* D[:, :, 1]), npts, 1.0e-3)
    println("xc second pbe kernel: max |K − R| / bound = $(maximum(abs.(K[:, :, 1] .- R) ./ bound))")
    @test all(abs.(K[:, :, 1] .- R) .<= bound)
    # The spin form at Pα = Pβ = P/2 and Dα = Dβ = D/2 gives the restricted kernel in each spin, the
    # same terms summed in another order (class (c)); measured 2.6e-18 against max |K| ≈ 0.019,
    # pinned at 1e-12 max |K|.
    Kα, Kβ = similar(D), similar(D)
    xc_kernel_contract!(Kα, Kβ, ws, P ./ 2, P ./ 2, D ./ 2, D ./ 2)
    dK = max(maximum(abs, Kα .- K), maximum(abs, Kβ .- K))
    println("xc second pbe kernel closed shell: max |Kσ − K| = $(dK), max |K| = $(maximum(abs, K))")
    @test dK <= 1.0e-12 * maximum(abs, K)
    # The potential derivative: the components of all atoms sum to zero (class (c), measured
    # 2.0e-16 against max |Vx| ≈ 1, pinned at 1e-12 max |Vx|), and the slice of the y coordinate of
    # the first hydrogen within its bound (measured 1.5e-5 of it).
    Vx = zeros(n, n, n3)
    xc_potential_derivative!(Vx, ws, P)
    s = maximum(k -> maximum(abs, sum(Vx[:, :, k:3:n3]; dims = 3)), 1:3)
    println("xc second pbe potential derivative: max translational sum = $(s)")
    @test s <= 1.0e-12 * maximum(abs, Vx)
    V0, _ = XCDerivCheck.vxc(mol, :pbe, 0, P)
    Rv, bv = XCDerivCheck.fd(FDHessian.fd_reference, h -> XCDerivCheck.vxc(XCDerivCheck.moved(mol, 5, h), :pbe, 0, P)[1], npts * eps() * maximum(abs, V0), 1.0e-3)
    println("xc second pbe potential derivative: coordinate 5, max |Vx − R| / bound = $(maximum(abs.(Vx[:, :, 5] .- Rv) ./ bv))")
    @test all(abs.(Vx[:, :, 5] .- Rv) .<= bv)
    # The spin form at Pα = Pβ = P/2 gives the restricted slices in each spin (class (c)); measured
    # 2.8e-17, pinned at 1e-12 max |Vx|.
    Vxα, Vxβ = zeros(n, n, n3), zeros(n, n, n3)
    xc_potential_derivative!(Vxα, Vxβ, ws, P ./ 2, P ./ 2)
    dV = max(maximum(abs, Vxα .- Vx), maximum(abs, Vxβ .- Vx))
    println("xc second pbe potential derivative closed shell: max |Vxσ − Vx| = $(dV)")
    @test dV <= 1.0e-12 * maximum(abs, Vx)
    # `tr(D ∂V/∂X)` in one pass equals the traces with the matrices, both spin forms; class (b), a sum over the grid
    # points: `npts eps` times the magnitudes of the terms.
    G, Gs = zeros(n3 ÷ 3, 3), zeros(n3 ÷ 3, 3)
    xc_potential_gradient!(G, ws, P, D[:, :, 1])
    terms = dropdims(sum(abs, ws.gradient; dims = 3); dims = 3)
    xc_potential_gradient!(Gs, ws, P ./ 2, P ./ 2, D[:, :, 1] ./ 2, D[:, :, 1] ./ 2)
    for x in 1:n3
        A, k = fldmod1(x, 3)
        t = D[:, :, 1] .* Vx[:, :, x]
        b = npts * eps() * (terms[A, k] + sum(abs, t))
        @test abs(G[A, k] - sum(t)) <= b
        @test abs(Gs[A, k] - sum(t)) <= b
    end
    # The Hessian: each term's rows sum to zero over each direction (measured 1.7e-15 against
    # max |H| ≈ 0.46, pinned at 1e-12 max |H|), symmetric, and column 5 within its bound (measured
    # 8.0e-4 of it).
    H = zeros(n3, n3)
    xc_hessian_fixed!(H, ws, P)
    r = maximum(t -> maximum(abs, [sum(ws.hessian[i, k:3:end, t]) for i in axes(ws.hessian, 1), k in 1:3]), 1:3)
    println("xc second pbe hessian: max row sum = $(r), max |H| = $(maximum(abs, H))")
    @test r <= 1.0e-12 * maximum(abs, H)
    @test maximum(abs, H .- H') <= 1.0e-12 * maximum(abs, H)
    Rh, bh = XCDerivCheck.hessian_reference(FDHessian.fd_reference, :pbe, 0; xs = 5:5)
    println("xc second pbe hessian: column 5, max |H − R| / bound = $(maximum(abs.(H[:, 5:5] .- Rh) ./ bh))")
    @test all(abs.(H[:, 5:5] .- Rh) .<= bh)
    # The spin form at Pα = Pβ = P/2 gives the restricted Hessian (class (c)); measured 7.8e-16,
    # pinned at 1e-12 max |H|.
    Hs = zeros(n3, n3)
    xc_hessian_fixed!(Hs, ws, P ./ 2, P ./ 2)
    println("xc second pbe hessian closed shell: max |Hσ − H| = $(maximum(abs, Hs .- H))")
    @test maximum(abs, Hs .- H) <= 1.0e-12 * maximum(abs, H)
    @test_throws "dft: V must be $n × $n × K, got 6 × $n × 2" xc_kernel_contract!(zeros(6, n, 2), ws, P, zeros(n, n, 2))
    @test_throws "dft: Vx must have one slice per coordinate, 9, got 2" xc_potential_derivative!(zeros(n, n, 2), ws, P)
    @test_throws "dft: coords must lie in 1:9, got 8:10" xc_potential_derivative!(zeros(n, n, 3), ws, P; coords = 8:10)
    @test_throws "dft: H must be 9 × 9, got 3 × 9" xc_hessian_fixed!(zeros(3, 9), ws, P)
    close(ws)
end

@testitem "xc potential derivative: unrestricted" setup = [Fixtures, FDHessian, XCDerivCheck] begin
    # OH UHF, PBE: [Vxα; Vxβ] against the differences of [Vα; Vβ] on displaced molecules.
    # Measured max |Vx − R| / bound 1.1e-4.
    mol, P = XCDerivCheck.oh(Fixtures.oh_radical())
    Vx = XCDerivCheck.potential_derivative(mol, :pbe, 0, P)
    V0, npts = XCDerivCheck.vxc(mol, :pbe, 0, P)
    δ = npts * eps() * maximum(abs, V0)
    ratios = Float64[]
    for x in axes(Vx, 3)
        R, bound = XCDerivCheck.fd(FDHessian.fd_reference, s -> XCDerivCheck.vxc(XCDerivCheck.moved(mol, x, s), :pbe, 0, P)[1], δ, 1.0e-3)
        push!(ratios, maximum(abs.(Vx[:, :, x] .- R) ./ bound))
        @test all(abs.(Vx[:, :, x] .- R) .<= bound)
    end
    println("xc potential derivative unrestricted pbe: max |Vx − R| / bound = $(maximum(ratios))")
    @test all(isapprox.(XCDerivCheck.potential_derivative(mol, :pbe, 0, P; nmax = 1), Vx; rtol = 8eps()))
    # A closed shell through the spin path: Pα = Pβ = P/2 gives the restricted derivative in each
    # spin, the same terms summed in another order (class (c)); measured at most 5.6e-17 against
    # max |Vx| ≈ 0.22, pinned at 1e-12 max |Vx|.
    wmol, Pw = XCDerivCheck.water(Fixtures.water())
    n = size(Pw, 1)
    for method in (:lda, :pbe, :tpss)
        Vr = XCDerivCheck.potential_derivative(wmol, method, 0, Pw)
        Vs = XCDerivCheck.potential_derivative(wmol, method, 0, (Pw ./ 2, Pw ./ 2))
        d = max(maximum(abs, Vs[1:n, :, :] .- Vr), maximum(abs, Vs[(n + 1):end, :, :] .- Vr))
        println("xc potential derivative closed shell $(method): max |Vxσ − Vx| = $(d), max |Vx| = $(maximum(abs, Vr))")
        @test d <= 1.0e-12 * maximum(abs, Vr)
    end
end

@testitem "xc hessian fixed: unrestricted" setup = [Fixtures, FDHessian, XCDerivCheck] begin
    # OH UHF, PBE, against the differences of the spin form of `xc_gradient!`.
    # Measured max |H − R| / bound 2.5e-3; the row sums of each term measured 0.
    mol, P = XCDerivCheck.oh(Fixtures.oh_radical())
    H, terms = XCDerivCheck.hessian(mol, :pbe, 0, P)
    R, bound = XCDerivCheck.hessian_reference(FDHessian.fd_reference, :pbe, 0; system = :oh)
    println("xc hessian fixed unrestricted pbe: max |H − R| / bound = $(maximum(abs.(H .- R) ./ bound)), max |H| = $(maximum(abs, H))")
    @test all(abs.(H .- R) .<= bound)
    for t in 1:3
        r = maximum(abs, [sum(terms[i, k:3:end, t]) for i in axes(terms, 1), k in 1:3])
        println("xc hessian fixed unrestricted term $(t): max row sum = $(r)")
        @test r <= 1.0e-12 * maximum(abs, H)
    end
    # A closed shell through the spin path gives the restricted Hessian (class (c)); measured at most
    # 1.2e-15 against max |H| ≈ 0.47, pinned at 1e-12 max |H|.
    wmol, Pw = XCDerivCheck.water(Fixtures.water())
    for method in (:lda, :pbe, :tpss)
        Hr, _ = XCDerivCheck.hessian(wmol, method, 0, Pw)
        Hs, _ = XCDerivCheck.hessian(wmol, method, 0, (Pw ./ 2, Pw ./ 2))
        d = maximum(abs, Hs .- Hr)
        println("xc hessian fixed closed shell $(method): max |Hσ − H| = $(d), max |H| = $(maximum(abs, Hr))")
        @test d <= 1.0e-12 * maximum(abs, Hr)
    end
end

@testitem "xc hessian fixed: unrestricted tpss" setup = [Fixtures, FDHessian, XCDerivCheck] begin
    # Measured max |H − R| / bound 4.0e-3.
    mol, P = XCDerivCheck.oh(Fixtures.oh_radical())
    H, _ = XCDerivCheck.hessian(mol, :tpss, 0, P)
    R, bound = XCDerivCheck.hessian_reference(FDHessian.fd_reference, :tpss, 0; system = :oh)
    println("xc hessian fixed unrestricted tpss: max |H − R| / bound = $(maximum(abs.(H .- R) ./ bound))")
    @test all(abs.(H .- R) .<= bound)
end

@testmodule BeckeSecondCheck begin
    using QuantumEngine
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: build_grid, grid_level_spec, resolve_functional, XCSecondWorkspace, BeckeWorkspace, _becke_refresh!,
        _becke_inverse_distances!, _becke_load_point!, _becke_point!, _becke_atom_vectors!, _becke_pair!, _becke_pair_add!, _becke_second!
    Base.include(@__MODULE__, joinpath(pkgdir(QuantumEngine), "test", "scans", "becke_second_series.jl"))

    # A worker of `mol` in `T`, the series worker for the same nuclei and the level-1 grid.
    function setup(mol, ::Type{T}) where {T}
        bs = build_basis(mol, "sto-3g", T)
        grid = build_grid(mol, bs, grid_level_spec(1), T)
        ws = XCSecondWorkspace{T}(resolve_functional(Val(:lda), T), grid, bs, mol)
        w = ws.job.workers[1]
        _becke_refresh!(w.bw, mol)
        _becke_inverse_distances!(w.bw)
        ref = BeckeSecondSeries.Work{T}(BeckeWorkspace{T}(length(mol.atoms)))
        _becke_refresh!(ref.bw, mol)
        return (; ws, w, ref, grid)
    end

    # Every `stride`-th grid point with a nonzero weight.
    sample(grid, stride) = [ip for ip in 1:stride:length(grid.weights) if !iszero(grid.weights[ip])]

    # The weight and its derivatives at `ip` from the series reference and from `_becke_second!`.
    function both(c, ip)
        h = c.grid.atom_of_point[ip]
        _becke_load_point!(c.ref.bw, c.grid.points, ip)
        _becke_point!(c.ref.bw, 3, true)
        wr = BeckeSecondSeries.weight_second!(c.ref, h)
        _becke_load_point!(c.w.bw, c.grid.points, ip)
        wn = _becke_second!(c.w, h)
        return h, wr, wn
    end

    # The 6 × 6 block of `M` in the coordinates of atoms `A` and `B`.
    block(M, A, B) = M[vcat((3A - 2):3A, (3B - 2):3B), vcat((3A - 2):3A, (3B - 2):3B)]
end

@testitem "becke second: weight derivatives against the six-variable series" tags = [:checks] setup = [Fixtures, BeckeSecondCheck] begin
    using QuantumEngine.DFT: _becke_second!, _becke_load_point!
    using StrictModeTest: test_signatures
    # Measured relative to the largest value: 1.0e-15 (Float64) and 6.0e-7 (Float32); pinned at 1e-12 and 1e-5.
    for (T, tol) in ((Float64, 1.0e-12), (Float32, 1.0e-5))
        c = BeckeSecondCheck.setup(Fixtures.water_dimer(), T)
        pts = BeckeSecondCheck.sample(c.grid, 389)
        errs = zeros(T, 3)
        scale = zeros(T, 3)
        for ip in pts
            h, wr, wn = BeckeSecondCheck.both(c, ip)
            iszero(wr) && (@test iszero(wn); continue)
            errs .= max.(errs, T[abs(wn - wr), maximum(abs, c.w.dw .- c.ref.dw), maximum(abs, c.w.S2 .- c.ref.S2)])
            scale .= max.(scale, T[abs(wr), maximum(abs, c.ref.dw), maximum(abs, c.ref.S2)])
        end
        println("becke second $(T): $(length(pts)) points, max |Δ| (w, ∇w, ∇∇w) = $(Float64.(errs)), max |value| = $(Float64.(scale))")
        @test all(errs .<= tol .* scale)
        sigs = Any[(_becke_second!, (typeof(c.w), Int))]
        @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
        # A point on a nucleus has no second derivative.
        _becke_load_point!(c.w.bw, reshape(T.(c.w.bw.pos[:, 1]), 3, 1), 1)
        @test_throws "a grid point lies on nucleus 1" _becke_second!(c.w, 1)
        close(c.ws)
    end
end

@testitem "becke second: pair factors and μ derivatives against PureTaylor" setup = [Fixtures, BeckeSecondCheck] begin
    using QuantumEngine.DFT: _becke_atom_vectors!, _becke_pair!, _becke_pair_add!, _becke_load_point!
    Series = BeckeSecondCheck.BeckeSecondSeries
    c = BeckeSecondCheck.setup(Fixtures.water_dimer(), Float64)
    n = length(Fixtures.water_dimer().atoms)
    errs = zeros(5)
    scale = zeros(5)
    g, H = zeros(6), zeros(6, 6)
    for ip in BeckeSecondCheck.sample(c.grid, 4001), A in 1:(n - 1), B in (A + 1):n
        _becke_load_point!(c.w.bw, c.grid.points, ip)
        _becke_atom_vectors!(c.w)
        _becke_pair!(c.w, A, B)
        _becke_load_point!(c.ref.bw, c.grid.points, ip)
        Series._becke_pair_series!(c.ref, A, B)
        Series.series_derivatives!(g, H, Series.mu_series(c.ref.bw, A, B))
        # ∇μ and ∇∇μ against the series in μ.
        M = zeros(3n, 3n)
        _becke_pair_add!(M, c.w, A, B, 0.0, 1.0)
        Mg = zeros(3n, 3n)
        _becke_pair_add!(Mg, c.w, A, B, 1.0, 0.0)
        # The factor and its first and second derivatives with the logarithmic derivatives of the cell A and B.
        t = c.w.pt[A, B]
        M2 = zeros(3n, 3n)
        _becke_pair_add!(M2, c.w, A, B, t * (c.w.kap[A, B] + c.w.lam[A, B]^2), t * c.w.lam[A, B])
        errs .= max.(
            errs, [
                maximum(abs, c.w.pg[:, A, B] .- g), maximum(abs, BeckeSecondCheck.block(M, A, B) .- H), maximum(abs, BeckeSecondCheck.block(Mg, A, B) .- g * g'),
                abs(t - c.ref.pt[A, B]) + abs(c.w.pt[B, A] - c.ref.pt[B, A]), maximum(abs, BeckeSecondCheck.block(M2, A, B) .- c.ref.ph[:, :, A, B]),
            ]
        )
        scale .= max.(scale, [maximum(abs, g), maximum(abs, H), maximum(abs, g * g'), 1.0, maximum(abs, c.ref.ph[:, :, A, B])])
    end
    println("becke second pair factors: max |Δ| (∇μ, ∇∇μ, ∇μ∇μᵀ, t, ∇∇t) = $errs, max |value| = $scale")
    # Measured relative 6.5e-13 (the second derivative of mu, of order 2e3); pinned at 1e-9.
    @test all(errs .<= 1.0e-9 .* scale)
    close(c.ws)
end
