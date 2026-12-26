# The second derivatives of the solvation energy: the potential integrals at points that move with the atoms, the
# solvent's terms at a fixed density, its response operator, and the Hessian and frequencies of a solvated run.

# Functions of the nuclear positions at a density matrix that stays the same numbers while the basis set and the
# cavity move with the atoms.
@testmodule FrozenDensity begin
    using QuantumEngine
    using QuantumEngine.Integrals: PotentialWorkspace, potential!, potential_fock!, potential_gradient!, field!
    using QuantumEngine.Solvation: CavityOptions, build_cavity, CPCM, solvation_workspace, solvation_fock!, solvation_gradient!
    using ..FDHessian: fd_reference, with_positions

    export density, moved, differences, solvent, fock, gradient

    density(n) = [(μ == ν) + 1 / (1 + 2 * abs(μ - ν)) for μ in 1:n, ν in 1:n] ./ 3

    function moved(mol, x, s)
        X = [mol.atoms[c].position[k] for k in 1:3, c in eachindex(mol.atoms)]
        X[x] += s
        return with_positions(mol, X)
    end

    # The derivative of the array `f(mol)` along each nuclear coordinate, one column each, with its error bound; `δ`
    # bounds the rounding of one entry of `f`.
    function differences(f, mol, δ; h = 1.0e-3)
        n = 3 * length(mol.atoms)
        D(s) = reduce(hcat, [vec(f(moved(mol, x, s)) - f(moved(mol, x, -s))) / 2s for x in 1:n])
        return fd_reference(D(h), D(2h), D(4h), δ, h)
    end

    function solvent(mol, basis, o)
        bs = build_basis(mol, basis)
        pcm = CPCM(build_cavity(mol, o), 78.39)
        return bs, pcm, solvation_workspace(pcm, bs)
    end

    function fock(mol, basis, o, P)
        bs, pcm, ws = solvent(mol, basis, o)
        F = zeros(bs.nao, bs.nao)
        solvation_fock!(F, pcm, bs, P, mol, ws)
        return F
    end

    # `3 × natom`, in the order of the coordinates.
    function gradient(mol, basis, o, P)
        bs, pcm, ws = solvent(mol, basis, o)
        G = zeros(length(mol.atoms), 3)
        solvation_gradient!(G, pcm, bs, P, mol, ws)
        return permutedims(G)
    end
end

@testitem "potential derivatives: moving points" setup = [Fixtures, FDHessian, FrozenDensity] begin
    using .FrozenDensity
    using QuantumEngine.Integrals: PotentialWorkspace, potential!, potential_fock!, PotentialDerivativeWorkspace,
        potential_derivative!, potential_fock_derivative!, potential_hessian!
    using OffsetArrays: OffsetArray
    mol = Fixtures.water()
    # Two points on O, one on each H; one H point is close to the O nucleus.
    atom = [1, 1, 2, 3]
    offsets = [0.7 -1.1 0.2 -0.4; 0.3 0.5 -1.3 0.8; -1.2 0.9 0.6 1.1]
    points(m) = offsets + reduce(hcat, [m.atoms[a].position for a in atom])
    q = [0.4, -0.9, 0.7, 0.3]
    basis = "6-31g*"
    bs = build_basis(mol, basis)
    P = density(bs.nao)
    v(m) = (b = build_basis(m, basis); potential!(zeros(4), b, P, points(m), PotentialWorkspace(b, 4)))
    F(m) = (b = build_basis(m, basis); potential_fock!(zeros(b.nao, b.nao), b, q, points(m), PotentialWorkspace(b, 4)))
    ws = PotentialDerivativeWorkspace(bs, points(mol), atom, 3)
    dv = potential_derivative!(zeros(9, 4), bs, P, ws)
    R, bound = differences(v, mol, 1.0e-13)
    @test all(abs.(permutedims(dv) - R) .<= bound)
    dF = potential_fock_derivative!(zeros(bs.nao, bs.nao, 9), bs, q, ws)
    R, bound = differences(F, mol, 1.0e-14)
    @test all(abs.(reshape(dF, :, 9) - R) .<= bound)
    # The potential is the trace of the density with its matrix.
    @test [sum(P .* dF[:, :, x]) for x in 1:9] ≈ dv * q rtol = 1.0e-12
    function slope(m)
        b = build_basis(m, basis)
        return potential_derivative!(zeros(9, 4), b, P, PotentialDerivativeWorkspace(b, points(m), atom, 3)) * q
    end
    H = potential_hessian!(zeros(9, 9), bs, P, q, ws)
    R, bound = differences(slope, mol, 1.0e-13)
    @test all(abs.(H - R) .<= bound)
    @test maximum(bound) < 1.0e-6 * maximum(abs, H)
    @test H ≈ H' rtol = 1.0e-13
    if Threads.nthreads(:default) >= 2
        ws2 = PotentialDerivativeWorkspace(bs, points(mol), atom, 3; nworkers = 2)
        @test potential_derivative!(zeros(9, 4), bs, P, ws2) == dv
        @test potential_hessian!(zeros(9, 9), bs, P, q, ws2) == H
        close(ws2)
        @test potential_fock_derivative!(zeros(bs.nao, bs.nao, 9), bs, q, ws2) == dF
    end
    # Part of the coordinates, other axes and what an array holds before.
    part = potential_fock_derivative!(OffsetArray(ones(bs.nao, bs.nao, 3), -1, 2, 5), bs, OffsetArray(q, 1), ws; coords = 5:7)
    @test parent(part) ≈ dF[:, :, 5:7] .+ 1 rtol = 1.0e-13
    @test parent(potential_hessian!(OffsetArray(ones(9, 9), 1, 1), bs, P, q, ws)) ≈ H .+ 1 rtol = 1.0e-13
    @test parent(potential_derivative!(OffsetArray(ones(9, 4), 1, 1), bs, OffsetArray(P, 1, 1), ws)) == dv
    @test_throws "a point is on atom 4, there are 3 atoms" PotentialDerivativeWorkspace(bs, points(mol), [1, 1, 2, 4], 3)
    @test_throws "a shell is on atom 3, there are 2 atoms" PotentialDerivativeWorkspace(bs, points(mol), [1, 1, 2, 2], 2)
    @test_throws "with an atom for 3 points" PotentialDerivativeWorkspace(bs, points(mol), [1, 1, 2], 3)
    @test_throws "nworkers must be in 1:12, got 13" PotentialDerivativeWorkspace(bs, points(mol), atom, 3; nworkers = 13)
    @test_throws "coords 1:10 is outside 1:9" potential_fock_derivative!(dF, bs, q, ws; coords = 1:10)
    @test_throws "built for another basis set" potential_derivative!(dv, build_basis(mol, basis), P, ws)
    @test_throws "H is 9×8" potential_hessian!(zeros(9, 8), bs, P, q, ws)
    @test_throws "dv is 4×9" potential_derivative!(zeros(4, 9), bs, P, ws)
end

@testitem "solvation hessian: fixed density" setup = [Fixtures, FDHessian, FrozenDensity] begin
    using .FrozenDensity
    using QuantumEngine: PointCharge
    using QuantumEngine.Solvation: CavityOptions, SolvationDerivatives, solvation_hessian!, solvation_fock_derivative!
    using StaticArrays: SVector
    w = Fixtures.water_rhf_sto3g_min()
    P = density(7)
    for (switching, order) in ((:none, 50), (:iswig, 50)), charges in (PointCharge{Float64}[], [PointCharge(0.3, SVector(5.0, 0.0, 0.5))])
        mol = Molecule(w.atoms; point_charges = charges)
        o = CavityOptions(; switching, order)
        bs, pcm, ws = solvent(mol, "sto-3g", o)
        n = [solvent(moved(mol, x, s), "sto-3g", o)[2].cavity.atom for x in 1:9 for s in (-4.0e-3, 4.0e-3)]
        @test switching === :iswig || all(==(pcm.cavity.atom), n)
        sd = SolvationDerivatives(pcm, bs, P, mol, ws)
        H = solvation_hessian!(zeros(9, 9), sd, bs, P)
        R, bound = differences(m -> gradient(m, "sto-3g", o, P), mol, 1.0e-13)
        println("solvation hessian: fixed density, $switching, largest deviation $(maximum(abs, H - R)), bound $(maximum(bound))")
        @test all(abs.(H - R) .<= bound)
        @test maximum(bound) < 1.0e-5 * maximum(abs, H)
        @test H ≈ H' rtol = 1.0e-11
        # The energy does not change when the molecule moves as a whole, unless a charge stays behind.
        still = isempty(charges) ? maximum(maximum(abs, sum(H[:, k:3:9]; dims = 2)) for k in 1:3) : 0.0
        @test still < 1.0e-11 * maximum(abs, H)
        dF = solvation_fock_derivative!(zeros(7, 7, 9), sd, bs)
        R, bound = differences(m -> fock(m, "sto-3g", o, P), mol, 1.0e-14)
        @test all(abs.(reshape(dF, :, 9) - R) .<= bound)
        @test maximum(bound) < 1.0e-5 * maximum(abs, dF)
        @test solvation_fock_derivative!(ones(7, 7, 2), sd, bs; coords = 4:5) ≈ dF[:, :, 4:5] .+ 1 rtol = 1.0e-13
        close(sd)
        @test_throws "H is 9×8, the cavity needs 9×9" solvation_hessian!(zeros(9, 8), sd, bs, P)
    end
end

# One atom, ghosts beside an atom and alone, and Float32.
@testitem "solvation hessian: few spheres" setup = [Fixtures, FDHessian, FrozenDensity] begin
    using .FrozenDensity
    using QuantumEngine.Solvation: CavityOptions, SolvationDerivatives, solvation_hessian!, solvation_fock_derivative!, build_cavity, CPCM, solvation_workspace
    o = CavityOptions(; switching = :iswig, order = 26)
    function hess(mol, T = Float64)
        bs = build_basis(mol, "sto-3g", T)
        pcm = CPCM(build_cavity(mol, o, T), 78.39)
        sd = SolvationDerivatives(pcm, bs, T.(density(bs.nao)), mol, solvation_workspace(pcm, bs))
        n = 3 * length(mol.atoms)
        F = solvation_fock_derivative!(zeros(T, bs.nao, bs.nao, n), sd, bs)
        return solvation_hessian!(zeros(T, n, n), sd, bs, T.(density(bs.nao))), F
    end
    H, F = hess(Molecule([Atom("O", [0.1, 0.2, 0.3])]))
    @test maximum(abs, H) < 1.0e-12 && maximum(abs, F) < 1.0e-12
    H, F = hess(Molecule([Atom("H@", [0.0, 0.0, 0.0]), Atom("H@", [0.0, 0.0, 1.4])]))
    @test iszero(H) && iszero(F)
    mol = Molecule([Atom("O", [0.0, 0.0, 0.0]), Atom("H@", [0.3, 0.2, 1.8])])
    H, F = hess(mol)
    R, bound = differences(m -> gradient(m, "sto-3g", o, density(6)), mol, 1.0e-13)
    @test all(abs.(H - R) .<= bound)
    water = Fixtures.water()
    H, F = hess(water)
    H32, F32 = hess(water, Float32)
    @test H32 isa Matrix{Float32}
    @test H32 ≈ H rtol = 1.0e-3
    @test F32 ≈ F rtol = 1.0e-3
end

# The central differences of the gradient and dipole of a solvated run, at a tight SCF.
@testmodule SolvatedHessians begin
    using Test
    using QuantumEngine
    using QuantumEngine.Integrals: dipole
    using QuantumEngine.SCF: SCFOptions, HartreeFock, PackedJK, WithSolvation, RestrictedReference, UnrestrictedReference, run_scf, dipole_moment
    using QuantumEngine.Vibrations: hessian
    using ..SolvatedGradients: evaluator
    using ..FDHessian: fd_hessian, fd_reference

    export check

    # `δ` bounds the error of one gradient or dipole component of the reference runs.
    function check(mol, o; method = HartreeFock(PackedJK()), h = 5.0e-4, δ = 1.0e-11, scf...)
        tight = (; energy_tol = 1.0e-12, commutator_tol = 1.0e-11, density_tol = 1.0e-11, max_iterations = 500, scf...)
        ref = mol.multiplicity == 1 ? RestrictedReference() : UnrestrictedReference()
        function reference(m)
            bs = build_basis(m, "sto-3g")
            r = run_scf(ref, m, bs, WithSolvation(method, o); options = SCFOptions(; tight...))
            return (evaluator(o; method, tight...)(m)..., collect(dipole_moment(r, dipole(bs), m)))
        end
        hr = hessian(evaluator(o; method, energy_tol = 1.0e-12, scf...), mol)
        H = Matrix(hr.hessian)
        d = [fd_hessian(reference, mol; h = s) for s in (h, 2h, 4h)]
        R, bound = fd_reference(d[1][1], d[2][1], d[3][1], δ, h)
        Rμ, boundμ = fd_reference(d[1][2], d[2][2], d[3][2], δ, h)
        println("solvation hessian: total, $(o.cavity.switching), largest deviation $(maximum(abs, H - R)), bound $(maximum(bound)); polar tensor $(maximum(abs, hr.apt - Rμ)), $(maximum(boundμ))")
        @test all(abs.(H - R) .<= bound)
        @test all(abs.(hr.apt - Rμ) .<= boundμ)
        @test maximum(bound) < 1.0e-5
        E, G = evaluator(o; method, energy_tol = 1.0e-12, scf...)(mol)
        @test hr.energy ≈ E
        @test hr.gradient ≈ G
        return hr
    end
end

@testitem "solvation hessian: total" tags = [:checks] setup = [Fixtures, FDHessian, SolvatedGradients, SolvatedHessians] begin
    using .SolvatedGradients: options, evaluator, kept_points, displaced
    using QuantumEngine.Vibrations: hessian
    using QuantumEngine.SCF: SolvationOptions, SCFOptions, WithSolvation, HartreeFock, PackedJK
    using QuantumEngine.Gradients: Evaluator
    mol = Fixtures.water_rhf_sto3g_min()
    points = kept_points(mol, options())
    @test all(kept_points(displaced(mol, j, s), options()) == points for j in 1:9 for s in (-2.0e-3, 2.0e-3))
    for switching in (:none, :iswig)
        hr = SolvatedHessians.check(mol, options(; switching))
        # The gas-phase Hessian is another one, and the limit of a medium without polarization.
        gas = hessian(evaluator(SolvationOptions(); energy_tol = 1.0e-12), mol)
        thin = hessian(evaluator(options(; epsilon = 1 + 1.0e-12, switching); energy_tol = 1.0e-12), mol)
        @test maximum(abs, hr.hessian - gas.hessian) > 1.0e-3
        @test thin.hessian ≈ gas.hessian atol = 1.0e-10
        # The integrals at the points computed in each use, and on two threads.
        for (memory_limit_bytes, nworkers) in ((30_000, 1), (30_000, 4), (2^30, 4))
            nworkers <= Threads.nthreads(:default) || continue
            ev = Evaluator(WithSolvation(HartreeFock(PackedJK()), options(; switching)), "sto-3g"; scf_options = SCFOptions(; energy_tol = 1.0e-12, max_iterations = 200), memory_limit_bytes, nworkers)
            @test hessian(ev, mol).hessian ≈ hr.hessian atol = 1.0e-8
        end
    end
end

@testitem "solvation hessian: uhf" tags = [:checks] setup = [Fixtures, FDHessian, SolvatedGradients, SolvatedHessians] begin
    using .SolvatedGradients: options
    using QuantumEngine: PointCharge
    using StaticArrays: SVector
    # The external charge beside OH separates its two π orbitals.
    mol = Molecule(Fixtures.oh_radical().atoms; multiplicity = 2, point_charges = [PointCharge(0.3, SVector(5.0, 0.0, 0.5))])
    for switching in (:none, :iswig)
        SolvatedHessians.check(mol, options(; switching); newton_below = 1.0e-2)
    end
end

@testitem "solvation hessian: ks" tags = [:checks] setup = [Fixtures, FDHessian, SolvatedGradients, SolvatedHessians] begin
    using .SolvatedGradients: options
    using QuantumEngine.SCF: KohnSham, PackedJK, WithSolvation, SCFOptions
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.Vibrations: hessian
    using QuantumEngine.DFT: resolve_functional, AtomicGridSpec
    lda = KohnSham(resolve_functional(Val(:lda)), PackedJK(); grid = AtomicGridSpec(20, 50))
    mol, o = Fixtures.water_rhf_sto3g_min(), options(; switching = :iswig)
    hr = SolvatedHessians.check(mol, o; method = lda)
    # The integrals at the points kept and computed in each use, on four workers.
    for memory_limit_bytes in (30_000, 2^30)
        Threads.nthreads(:default) >= 4 || continue
        ev = Evaluator(WithSolvation(lda, o), "sto-3g"; scf_options = SCFOptions(; energy_tol = 1.0e-12, max_iterations = 200), memory_limit_bytes, nworkers = 4)
        @test hessian(ev, mol).hessian ≈ hr.hessian atol = 1.0e-8
    end
end

# The response operator with a solvent is symmetric, as the conjugate-gradient solver needs, and is the change of the
# Fock matrix, which is linear for Hartree–Fock.
@testitem "solvation hessian: response operator" setup = [Fixtures, SolvatedRuns] begin
    using QuantumEngine.SCF: RestrictedReference, UnrestrictedReference, HartreeFock, PackedJK, RIJ, RIJK, WithSolvation, SCFState, resume_scf,
        SCFOptions, ResponseWorkspace, response_apply!, fock!
    using QuantumEngine.Solvation: solvation_fock!
    using .SolvatedRuns: pcm
    using LinearAlgebra: dot
    using Random: Xoshiro
    rng = Xoshiro(7)
    symmetric(n) = (A = randn(rng, n, n); A + A')
    paths(mol) = (PackedJK(), RIJ(build_basis(mol, "sto-3g")), RIJK(build_basis(mol, "sto-3g")))
    for (ref, N, mol) in ((RestrictedReference(), 1, Fixtures.water()), (UnrestrictedReference(), 2, Fixtures.h3_ts_guess())), path in paths(mol)
        switching = path isa PackedJK ? :none : :iswig
        bs = build_basis(mol, "sto-3g")
        n = bs.nao
        st = SCFState(ref, mol, bs, WithSolvation(HartreeFock(path), pcm(; switching)); options = SCFOptions())
        scf = resume_scf(st)
        apply(b, D) = (rws = ResponseWorkspace(scf, b; nrhs = 2, memory_limit_bytes = 10^8); V = ntuple(_ -> zeros(n, n, 1), N); response_apply!(V, rws, map(d -> reshape(d, n, n, 1), D)); close(rws); map(v -> v[:, :, 1], V))
        A(D) = apply(st.builder, D)
        p, q = ntuple(_ -> symmetric(n), N), ntuple(_ -> symmetric(n), N)
        Ap, Aq = A(p), A(q)
        @test sum(map(dot, q, Ap)) ≈ sum(map(dot, p, Aq)) rtol = 1.0e-12
        # The solvent's part is the change of its matrix from `P` to `P + p`, the same for each spin.
        b = st.builder
        @test isnothing(QuantumEngine.SCF._xc_term(b))
        solvent(P) = (M = zeros(n, n); solvation_fock!(M, b.pcm[1], bs, sum(P), mol, b.ws[1]); M)
        change = solvent(map(+, scf.density, p)) - solvent(scf.density)
        @test all(isapprox(x - y, change; rtol = 1.0e-10) for (x, y) in zip(Ap, apply(b.inner, p)))
        # On the paths that build the exchange from the density the whole operator is the change of the Fock matrix.
        if !(path isa RIJK)
            occ, C = scf.occupations, scf.mo_coefficients
            F(P) = (M = ntuple(_ -> zeros(n, n), N); fock!(M, b, P, C, occ); M)
            F0, F1 = F(scf.density), F(map(+, scf.density, p))
            @test all(isapprox.(map(-, F1, F0), Ap; rtol = 1.0e-10))
        end
        close(st)
    end
end

# A point leaves the smooth cavity when its switching function falls below 1e-8; the Hessian jumps by no more than the
# terms of such a point, F (d ln F/dx)².
@testitem "solvation hessian: a point leaves" setup = [Fixtures, FDHessian, FrozenDensity] begin
    using .FrozenDensity
    using QuantumEngine.Solvation: CavityOptions, SolvationDerivatives, solvation_hessian!, build_cavity
    o = CavityOptions(; switching = :iswig, order = 50)
    h2(d) = Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("H", [0.48d, 0.6d, 0.64d])])
    count(d) = length(build_cavity(h2(d), o).atom)
    function hess(d)
        bs, pcm, ws = solvent(h2(d), "sto-3g", o)
        P = density(2)
        return solvation_hessian!(zeros(6, 6), SolvationDerivatives(pcm, bs, P, h2(d), ws), bs, P)
    end
    # The two neighboring numbers between which a point leaves.
    function bisect(a, b)
        na = count(a)
        while a < (a + b) / 2 < b
            m = (a + b) / 2
            count(m) == na ? (a = m) : (b = m)
        end
        return a, b
    end
    @test count(1.4) != count(1.6)
    a, b = bisect(1.4, 1.6)
    @test count(a) != count(b)
    jump = maximum(abs, hess(b) - hess(a))
    println("solvation hessian: a point leaves at $a bohr ($(count(a)) and $(count(b)) points), jump $jump of $(maximum(abs, hess(a)))")
    @test jump < 1.0e-5
end

# The oracle differentiates its solvated gradient numerically, in the hard cavity, and takes average atomic masses.
@testitem "solvation freq: input" tags = [:checks] begin
    using TOML
    using QuantumEngine.Vibrations: freq_from_input
    case = TOML.parsefile(joinpath(pkgdir(QuantumEngine), "test", "oracle", "references.toml"))["case"]["water_rhf_sto3g_pcm_freq"]
    captured = case["frequencies"]
    found = mktempdir() do dir
        path = joinpath(dir, "water.inp")
        write(path, case["input"])
        freq_from_input(path).analysis.frequencies_cm
    end
    println("solvation freq: input, oracle ", captured, ", found ", found)
    @test all(abs.(found - captured) .< 1)
    # At the minimum of the solvated energy.
    r = mktempdir() do dir
        path = joinpath(dir, "h2.inp")
        write(path, "run optfreq\nbasis sto-3g\nmethod rhf\nsolvation pcm\npcm_switching iswig\ngeometry bohr\nH 0 0 0\nH 0 0 1.5\nend\n")
        freq_from_input(path)
    end
    @test maximum(abs, r.hessian.gradient) < 5.0e-4
    @test only(r.analysis.frequencies_cm) > 1000
end

@testitem "solvation hessian: transition state from an input" tags = [:checks] begin
    using QuantumEngine.Vibrations: ts_from_input
    mktempdir() do dir
        text(extra) = "run ts\n$(extra)multiplicity 2\nbasis sto-3g\nmethod uhf\ngeometry bohr\nH 0 0 0\nH 0 0 1.73\nH 0 0 3.46\nend\n"
        run(name, extra) = (p = joinpath(dir, name); write(p, text(extra)); ts_from_input(p))
        wet, dry = run("wet.inp", "solvation pcm\npcm_switching iswig\n"), run("dry.inp", "")
        @test wet.converged && dry.converged
        @test wet.energy < dry.energy - 1.0e-5
    end
end

# Above the memory limit one pass over the integrals takes as many densities as fit it, on up to four workers.
@testitem "solvation hessian: memory limit" setup = [Fixtures, SolvatedRuns] begin
    using QuantumEngine.SCF: RestrictedReference, UnrestrictedReference, HartreeFock, PackedJK, WithSolvation, SCFState, resume_scf, SCFOptions,
        ResponseWorkspace, response_apply!, _response_continuum, _close_continuum
    using .SolvatedRuns: pcm
    using Random: Xoshiro
    symmetric(rng, n) = (A = randn(rng, n, n, 9); A + permutedims(A, (2, 1, 3)))
    function apply(ref, mol, limit, nworkers)
        bs = build_basis(mol, "sto-3g")
        n, N = bs.nao, ref isa RestrictedReference ? 1 : 2
        rng = Xoshiro(2)
        st = SCFState(ref, mol, bs, WithSolvation(HartreeFock(PackedJK()), pcm()); options = SCFOptions(; memory_limit_bytes = limit))
        scf = resume_scf(st)
        close(st)
        b, = _response_continuum(st.builder, 9, nworkers, limit)
        rws = ResponseWorkspace(scf, b; nrhs = 9, memory_limit_bytes = 10^8)
        V = ntuple(_ -> zeros(n, n, 9), N)
        response_apply!(V, rws, ntuple(_ -> symmetric(rng, n), N))
        close(rws)
        _close_continuum(b)
        return V, b
    end
    for (ref, mol) in ((RestrictedReference(), Fixtures.water()), (UnrestrictedReference(), Molecule(Fixtures.water().atoms; charge = 1, multiplicity = 2)))
        V, kept = apply(ref, mol, 10^8, 1)
        @test kept.ws[1].in_core
        blocks = Int[]
        for limit in (13_000, 30_000)
            W, b = apply(ref, mol, limit, min(4, Threads.nthreads(:default)))
            job = b.ws[1].job
            @test !b.ws[1].in_core
            @test sum(sizeof, (b.stack, b.charges, job.p, job.q, job.v, job.f, (s.D for s in job.scratch)..., (s.W for s in job.scratch)...)) <= limit
            @test all(isapprox.(W, V; rtol = 1.0e-12))
            push!(blocks, size(b.stack, 3))
        end
        @test 1 < blocks[1] < blocks[2] < 9
    end
end

# The evaluator of a solvated method keeps its basis set: the directory with the file, which holds 6-31G under the name
# `sto-3g`, is gone after its construction.
@testitem "solvation: reads its basis file once" tags = [:checks] setup = [Fixtures, FDHessian, SolvatedGradients] begin
    using .SolvatedGradients: options, evaluator
    using QuantumEngine.Vibrations: hessian
    mol = Fixtures.h2()
    ev = mktempdir() do dir
        cp(joinpath(pkgdir(QuantumEngine), "data", "basis_sets", "6-31g.gbs"), joinpath(dir, "sto-3g.gbs"))
        withenv(() -> evaluator(options(); basis = "sto-3g"), "QUANTUM_ENGINE_BASIS_DIR" => dir)
    end
    ref = evaluator(options(); basis = "6-31g")
    @test ev(mol) == ref(mol)
    @test hessian(ev, mol).hessian == hessian(ref, mol).hessian
    @test abs(ev(mol)[1] - evaluator(options(); basis = "sto-3g")(mol)[1]) > 1.0e-3
end
