# The gradient of the exchange-correlation potential traced with a second density matrix, against
# the traces with the matrices of `xc_potential_derivative!` and against central differences of
# `xc_gradient!` along that density.

@testmodule XCPotentialGradientCheck begin
    using Random: Xoshiro
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: run_scf, RestrictedReference, UnrestrictedReference, HartreeFock, DirectJK, SCFOptions
    using QuantumEngine.DFT: build_grid, grid_level_spec, resolve_functional, XCGradientWorkspace, xc_gradient!,
        XCSecondWorkspace, xc_potential_derivative!, xc_potential_gradient!

    # The molecule, its basis, its grid of level 0 and a Hartree–Fock run: the kernel is checked at
    # whatever density it is given, the run only supplies a realistic one.
    function system(mol, basis)
        bs = build_basis(mol, basis)
        ref = mol.multiplicity == 1 ? RestrictedReference() : UnrestrictedReference()
        scf = run_scf(ref, mol, bs, HartreeFock(DirectJK()); options = SCFOptions(energy_tol = 1.0e-10, max_iterations = 200))
        return (; mol, bs, grid = build_grid(mol, bs, grid_level_spec(0)), scf)
    end

    # A random symmetric matrix with entries of order 0.1.
    function random_symmetric(n, seed)
        A = randn(Xoshiro(seed), n, n) ./ 10
        return (A .+ A') ./ 2
    end

    spec(method, T = Float64) = resolve_functional(Val(method), T)

    # `f(ws)` with the second-order workspace of the system.
    function with_second(f, s, method; nworkers = 1, nmax = 8)
        ws = XCSecondWorkspace{Float64}(spec(method), s.grid, s.bs, s.mol; nworkers, nmax)
        try
            return f(ws)
        finally
            close(ws)
        end
    end

    # The result and its two terms for `densities`, `(P, D)` or `(Pα, Pβ, Dα, Dβ)`.
    contracted(s, method, densities; kw...) = with_second(s, method; kw...) do ws
        G = zeros(length(s.mol.atoms), 3)
        xc_potential_gradient!(G, ws, densities...)
        return G, copy(ws.gradient)
    end

    # The traces with the matrices `∂V/∂X` in the layout of the gradient, and `Σ_μν |D_μν ∂V_μν|`.
    trace(V, D) = permutedims(reshape([sum(D .* view(V, :, :, x)) for x in axes(V, 3)], 3, :))
    magnitude(V, D) = permutedims(reshape([sum(abs, D .* view(V, :, :, x)) for x in axes(V, 3)], 3, :))
    function traced(s, method, P, D)
        V = zeros(s.bs.nao, s.bs.nao, 3 * length(s.mol.atoms))
        with_second(ws -> xc_potential_derivative!(V, ws, P), s, method)
        return trace(V, D), magnitude(V, D)
    end
    function traced(s, method, Pα, Pβ, Dα, Dβ)
        Vα = zeros(s.bs.nao, s.bs.nao, 3 * length(s.mol.atoms))
        Vβ = similar(Vα)
        with_second(ws -> xc_potential_derivative!(Vα, Vβ, ws, Pα, Pβ), s, method)
        return trace(Vα, Dα) .+ trace(Vβ, Dβ), magnitude(Vα, Dα) .+ magnitude(Vβ, Dβ)
    end

    # The rounding of one component: a sum over the grid points, `npts eps` times the magnitudes of the
    # terms it is made of, the two terms of the contracted form and the products of the trace. The largest
    # difference measured is 7.6e-3 of it (3e-15 for components of 0.1).
    rounding(s, terms, m) = length(s.grid.weights) * eps() .* (abs.(terms[:, :, 1]) .+ abs.(terms[:, :, 2]) .+ m)

    # `xc_gradient!` at `densities` and the magnitude of its larger term.
    function gradient(s, method, densities)
        ws = XCGradientWorkspace{Float64}(spec(method), s.grid, s.bs, s.mol)
        try
            G = zeros(length(s.mol.atoms), 3)
            xc_gradient!(G, ws, densities...)
            return G, maximum(abs, ws.xc) + maximum(abs, ws.xc_weight)
        finally
            close(ws)
        end
    end
end

@testitem "xc potential gradient: matrices" setup = [Fixtures, XCGradCheck, XCPotentialGradientCheck] tags = [:checks] begin
    using QuantumEngine.SCF: total_density
    C = XCPotentialGradientCheck
    s = C.system(XCGradCheck.skew(Fixtures.water()), "6-31g")
    P, D = total_density(s.scf), C.random_symmetric(s.bs.nao, 1)
    for method in (:lda, :pbe, :b2plyp, :dsd_pbep86, :mpw2plyp, :tpss)
        G, terms = C.contracted(s, method, (P, D))
        R, m = C.traced(s, method, P, D)
        bound = C.rounding(s, terms, m)
        println("xc potential gradient $(method): max |G − R| = $(maximum(abs, G .- R)), max |G − R| / bound = $(maximum(abs.(G .- R) ./ bound)), max |R| = $(maximum(abs, R))")
        @test all(abs.(G .- R) .<= bound)
        # Each term is added to one atom and subtracted from another.
        @test all(abs.(sum(G; dims = 1)) .<= sum(bound; dims = 1))
    end
end

@testitem "xc potential gradient: spin" setup = [Fixtures, XCGradCheck, XCPotentialGradientCheck] tags = [:checks] begin
    using QuantumEngine.SCF: total_density
    C = XCPotentialGradientCheck
    s = C.system(XCGradCheck.skew(Fixtures.oh_radical()), "6-31g")
    n = s.bs.nao
    ds = (s.scf.density..., C.random_symmetric(n, 2), C.random_symmetric(n, 3))
    for method in (:lda, :pbe, :b2plyp, :dsd_pbep86, :mpw2plyp, :tpss)
        G, terms = C.contracted(s, method, ds)
        R, m = C.traced(s, method, ds...)
        bound = C.rounding(s, terms, m)
        println("xc potential gradient $(method), OH: max |G − R| / bound = $(maximum(abs.(G .- R) ./ bound)), max |R| = $(maximum(abs, R))")
        @test all(abs.(G .- R) .<= bound)
        @test all(abs.(sum(G; dims = 1)) .<= sum(bound; dims = 1))
    end
    # A closed shell through the spin form.
    s = C.system(XCGradCheck.skew(Fixtures.water()), "sto-3g")
    P, D = total_density(s.scf), C.random_symmetric(s.bs.nao, 4)
    for method in (:lda, :pbe, :tpss)
        G, terms = C.contracted(s, method, (P, D))
        Gs, _ = C.contracted(s, method, (P ./ 2, P ./ 2, D ./ 2, D ./ 2))
        _, m = C.traced(s, method, P, D)
        bound = C.rounding(s, terms, m)
        println("xc potential gradient $(method), closed shell: max |Gs − G| / bound = $(maximum(abs.(Gs .- G) ./ bound))")
        @test all(abs.(Gs .- G) .<= bound)
    end
end

@testitem "xc potential gradient: along the density" setup = [Fixtures, FDHessian, XCGradCheck, XCSecondCheck, XCPotentialGradientCheck] tags = [:checks] begin
    using QuantumEngine.SCF: total_density
    C = XCPotentialGradientCheck
    # `xc_gradient!` along the density: it uses first derivatives of the functional only. The
    # directions are response densities, which keep the density positive at the steps taken.
    function reference(s, method, P, D; h = 1.0e-3)
        g(x) = C.gradient(s, method, map((p, d) -> p .+ x .* d, P, D))[1]
        δ = length(s.grid.weights) * eps() * C.gradient(s, method, P)[2]
        Ds = map(x -> (g(x) .- g(-x)) ./ (2x), (h, 2h, 4h))
        return FDHessian.fd_reference(Ds..., δ, h)
    end
    water = C.system(XCGradCheck.skew(Fixtures.water()), "6-31g")
    oh = C.system(XCGradCheck.skew(Fixtures.oh_radical()), "6-31g")
    response(r, σ, n) = XCSecondCheck.perturbations(r.mo_coefficients[σ], n)[:, :, σ]
    r, u = water.scf, oh.scf
    cases = (
        (water, (total_density(r),), (response(r, 1, r.n_alpha),)),
        (oh, u.density, (response(u, 1, u.n_alpha), response(u, 2, u.n_beta))),
    )
    # Measured max |G − R| / bound 3.9e-3, so the rounding term of the bound dominates. DSD-PBEP86 is left out: the Perdew–Zunger energy inside P86 jumps at
    # r_s = 1 with its published constants, and so does the gradient along ε when the density of a point passes it (measured 2.5 times the bound on water).
    for (s, P, D) in cases, method in (:lda, :pbe, :b2plyp, :mpw2plyp, :tpss)
        G, terms = C.contracted(s, method, (P..., D...))
        R, bound = reference(s, method, P, D)
        println("xc potential gradient $(method), $(length(P)) spin: max |G − R| = $(maximum(abs, G .- R)), max |G − R| / bound = $(maximum(abs.(G .- R) ./ bound)), max |R| = $(maximum(abs, R))")
        @test all(abs.(G .- R) .<= bound)
        # Without the Becke term the result is no longer that derivative.
        w = maximum(abs.(terms[:, :, 1] .- R) ./ bound)
        # Measured 2.1e6 to 3.5e6 bounds.
        println("xc potential gradient $(method) without the Becke term: $(w) bounds")
        @test w > 1.0e4
    end
end

@testitem "xc potential gradient: generic and float32" setup = [Fixtures, XCGradCheck, XCPotentialGradientCheck] tags = [:checks] begin
    using QuantumEngine: build_basis
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.DFT: build_grid, grid_level_spec, XCSecondWorkspace, xc_potential_gradient!
    using QuantumEngine.SCF: total_density
    using OffsetArrays: OffsetArray
    C = XCPotentialGradientCheck
    s = C.system(XCGradCheck.skew(Fixtures.water()), "sto-3g")
    n = s.bs.nao
    P, D = total_density(s.scf), C.random_symmetric(n, 5)
    same(a, b) = all(isapprox.(a, b; rtol = 8 * eps()))
    G0, terms = C.contracted(s, :tpss, (P, D))
    ds = (P ./ 2, P ./ 2, D, D ./ 3)
    U0, uterms = C.contracted(s, :tpss, ds)
    C.with_second(s, :tpss; nmax = 1) do ws
        # The result is added to `G`, a repeat gives the same, and `nmax` does not enter.
        G = copy(G0)
        xc_potential_gradient!(G, ws, view(P, :, :), D)
        @test same(G, 2 .* G0)
        off(A) = OffsetArray(A, 2, -3)
        GO = OffsetArray(zeros(3, 3), -1:1, 4:6)
        xc_potential_gradient!(GO, ws, off(P), off(D))
        @test same(parent(GO), G0)
        fill!(GO, 0)
        xc_potential_gradient!(GO, ws, off.(ds)...)
        @test same(parent(GO), U0)
        @test_throws "dft: G must be 3 × 3, got 2 × 3" xc_potential_gradient!(zeros(2, 3), ws, P, D)
        @test_throws "dft: the second density matrix must be $n × $n, got 2 × 2" xc_potential_gradient!(zeros(3, 3), ws, P, zeros(2, 2))
        @test_throws "dft: the second β density matrix must be" xc_potential_gradient!(zeros(3, 3), ws, P, P, D, zeros(2, 2))
    end
    # Two workers add the same terms in another order.
    if Threads.nthreads() >= 2
        for (d, G1, t) in (((P, D), G0, terms), (ds, U0, uterms))
            _, m = C.traced(s, :tpss, d...)
            G2, _ = C.contracted(s, :tpss, d; nworkers = 2)
            @test same(C.contracted(s, :tpss, d; nworkers = 2)[1], G2)
            println("xc potential gradient: two workers max |ΔG| = $(maximum(abs, G2 .- G1))")
            @test all(abs.(G2 .- G1) .<= C.rounding(s, t, m))
        end
    end
    # Float32 against Float64 at the same densities; class (c), measured 4.0e-5 of the largest component.
    mol32 = Molecule([Atom(a.symbol, Float32.(a.position)) for a in s.mol.atoms])
    bs32 = build_basis(mol32, "sto-3g", Float32)
    grid32 = build_grid(mol32, bs32, grid_level_spec(0), Float32)
    for method in (:pbe, :tpss)
        G64, _ = C.contracted(s, method, (P, D))
        ws = XCSecondWorkspace{Float32}(C.spec(method, Float32), grid32, bs32, mol32)
        G32 = zeros(Float32, 3, 3)
        xc_potential_gradient!(G32, ws, Float32.(P), Float32.(D))
        close(ws)
        d = maximum(abs, Float64.(G32) .- G64)
        println("xc potential gradient float32 $(method): max |G32 − G64| = $(d), max |G64| = $(maximum(abs, G64))")
        @test d <= 4.0e-4 * maximum(abs, G64)
    end
end
