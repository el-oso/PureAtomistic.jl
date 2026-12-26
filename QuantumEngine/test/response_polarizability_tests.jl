# The static polarizability of `Response` against central differences of the dipole moment in a field, the
# oracle's finite-field values, the closed form of H2/STO-3G and an atom.

@testmodule PolarRef begin
    using QuantumEngine
    using QuantumEngine.SCF: DensityGuess, SCFOptions, WithField, run_scf, dipole_moment
    using QuantumEngine.Integrals: dipole
    using StaticArrays: SVector

    export fd_polarizability

    """
        fd_polarizability(fd, r0, mol, bs, method; h = 2e-3, along = 1:3, fields = unit vectors of along) -> (R, bound)

    The product of `∂μ_i/∂E_j` with each field direction of `fields` (default: the columns `along`) by central differences of the converged dipole moment in the fields `±h`, `±2h` and `±4h`, with `fd = (fd_reference, rounding_scale)` and
    the run-to-run spread of the dipole moment between two self-consistent field tolerances as its error. The runs of the differences are
    converged further than both, and start from the density without a field, that of `r0`, and what the runs before them say about its change.
    """
    function fd_polarizability(fd, r0, mol, bs, method; h = 2.0e-3, along = 1:3, fields = [Float64.(1:3 .== j) for j in along])
        fd_reference, rounding_scale = fd
        D = dipole(bs)
        opts(e, k = 100e) = SCFOptions(; energy_tol = e, commutator_tol = k, density_tol = k, max_iterations = 300)
        run(f, o; kw...) = run_scf(r0.reference, mol, bs, WithField(method, SVector{3}(f)); options = o, kw...)
        μ(f, o) = collect(dipole_moment(run(f, o), D, mol))
        tight = opts(1.0e-12, 1.0e-11)
        # The dipole moments in the fields s F for s = h, −h, 2h, −2h, 4h and −4h. Each density is predicted by the parabola through those at 0, h and −h.
        function along_field(F)
            P0 = r0.density
            slope, curvature = zero.(P0), zero.(P0)
            values = Dict{Float64, Vector{Float64}}()
            for s in (h, -h, 2h, -2h, 4h, -4h)
                x = s / h
                r = run(s * F, tight; guess = DensityGuess(P0 .+ x .* slope .+ x^2 .* curvature, r0.mo_coefficients, r0.occupations))
                values[s] = collect(dipole_moment(r, D, mol))
                if s == h
                    slope = r.density .- P0
                elseif s == -h
                    slope, curvature = (slope .- (r.density .- P0)) ./ 2, (slope .+ (r.density .- P0)) ./ 2
                end
            end
            return values
        end
        values = along_field.(fields)
        unit(j) = Float64.(1:3 .== j)
        diff(s) = reduce(hcat, [(v[s] - v[-s]) / 2s for v in values])
        δ = maximum(maximum(abs, μ(h * unit(j), opts(1.0e-11)) - μ(h * unit(j), opts(1.0e-12))) for j in along)
        return fd_reference(diff(h), diff(2h), diff(4h), max(δ, rounding_scale(mol, bs.nao)[2] * eps()), h)
    end
end

# Closed and open shells, with and without exact exchange, within the bound of the finite differences and 1e-4 a₀³. The distorted H3O+ and
# NH3+ have no symmetry element, so every element of their matrices is tested. The solve to a relative residual of 1e-10 leaves the matrix
# symmetric to well below 1e-8.
@testitem "polarizability: finite field" tags = [:checks] setup = [Fixtures, FDHessian, PolarRef, TDARef] begin
    using QuantumEngine.SCF: HartreeFock, KohnSham, PackedJK, RestrictedReference, UnrestrictedReference
    using QuantumEngine.DFT: resolve_functional, AtomicGridSpec
    using QuantumEngine.Response: cphf_electric, polarizability, _polarizability
    using QuantumEngine.Integrals: dipole
    fd = (FDHessian.fd_reference, FDHessian.rounding_scale)
    water = Fixtures.water()
    cation = Molecule(water.atoms; charge = 1, multiplicity = 2)
    # The hole in the π shell of OH turns freely about the axis, so its response is defined for a field along the axis alone.
    oh = Molecule([Atom("O", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, 1.8324])]; multiplicity = 2)
    R, U = RestrictedReference(), UnrestrictedReference()
    grid = AtomicGridSpec(20, 50)
    for (mol, ref, basis, xc, along) in (
            (water, R, "6-31g", nothing, 1:3), (water, R, "sto-3g", :lda, 1:3), (water, R, "sto-3g", :pbe0, 1:3),
            (cation, U, "sto-3g", nothing, 1:3), (cation, U, "sto-3g", :pbe0, 1:3),
            (Fixtures.h3o_plus(), R, "sto-3g", :pbe0, 1:3), (Fixtures.nh3_cation(), U, "sto-3g", nothing, 1:3), (oh, U, "6-31g", nothing, 3:3),
        )
        r, b, _, bs = run = converged(mol; basis, xc, ref, grid)
        method = isnothing(xc) ? HartreeFock(PackedJK()) : KohnSham(resolve_functional(Val(xc), Float64), PackedJK(); grid)
        ref_α, bound = fd_polarizability(fd, r, mol, bs, method; along)
        # The unsymmetrized matrix of the response.
        α = _polarizability(cphf_electric(run...; tol = 1.0e-10), dipole(bs))
        println("polarizability: ", ref, " ", xc, " ", basis, ", largest difference ", maximum(abs, α[:, along] - ref_α), ", bound ", maximum(bound))
        @test all(abs.(α[:, along] - ref_α) .<= bound)
        @test maximum(abs, α[:, along] - ref_α) <= 1.0e-4
        @test maximum(abs, α - α') <= 1.0e-8
        @test polarizability(run...; tol = 1.0e-10) ≈ (α + α') / 2
        length(mol.atoms) == 4 && @test minimum(abs, [α[1, 2], α[1, 3], α[2, 3]]) > 1.0e-3
    end
end

# The two-level system: `U = −d/(A + B)`, `α_zz = 4 d²/(A + B)`, `A + B = ε_u − ε_g + 3(gu|gu) − (gg|uu)`, `d = ⟨g|z|u⟩`.
@testitem "polarizability: h2 closed form" setup = [Fixtures, TDARef] begin
    using QuantumEngine.Response: cphf_electric, polarizability
    using QuantumEngine.Integrals: MDEngine, mo_eri_ovov, mo_eri_oovv, dipole
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.SCF: HartreeFock, PackedJK
    r, b, mol, bs = run = converged(Fixtures.h2())
    C, ε = r.mo_coefficients[1], r.mo_energies[1]
    g, u, eng = C[:, 1:1], C[:, 2:2], MDEngine(bs)
    K, J, d = only(mo_eri_ovov(eng, g, u)), only(mo_eri_oovv(eng, g, u)), only(g' * dipole(bs)[3] * u)
    sum_AB = ε[2] - ε[1] + 3K - J
    α = polarizability(run...)
    @test α[3, 3] ≈ 4d^2 / sum_AB rtol = 1.0e-12
    @test maximum(abs, α - [0 0 0; 0 0 0; 0 0 α[3, 3]]) <= 1.0e-14
    fr = cphf_electric(run...)
    @test only(fr.U[1][:, :, 3]) ≈ -d / sum_AB rtol = 1.0e-12
    # The first-order Fock matrix is the derivative of the orbital equation: its virtual–occupied block balances `Δε U`.
    @test only(u' * fr.F[1][:, :, 3] * g) ≈ -(ε[2] - ε[1]) * only(fr.U[1][:, :, 3]) rtol = 1.0e-10
    ev = Evaluator(HartreeFock(PackedJK()), "sto-3g"; scf_options = TDARef.TIGHT)
    @test polarizability(ev, mol) ≈ α rtol = 1.0e-9
end

# The oracle's six self-consistent fields at ±0.001 a.u., printed with four decimals.
@testitem "polarizability: oracle" setup = [Fixtures, OracleHarness, TDARef] begin
    using QuantumEngine.Response: polarizability
    using .OracleHarness: reference_vector, tolerance
    case = "water_rhf_sto3g_spectroscopy"
    α = polarizability(converged(Fixtures.water_rhf_sto3g_min())...)
    ref = reshape(reference_vector(case, "polarizability"), 3, 3)
    println("polarizability: oracle ", case, ", largest difference ", maximum(abs, α - ref))
    @test maximum(abs, α - ref) <= tolerance(case, "polarizability")
end

# PBE water: all three components against finite fields within their bound, and against the oracle, whose values differ by (−5.4e-3, −5.1e-4,
# −9.4e-4) a₀³ in x, y and z. The oracle drops AOs of small value together with their gradients (docs/src/parity.md, "Kohn–Sham
# residuals against the oracle"), which changes its exchange-correlation energy by δ. The energy in a field is stationary in the density,
# so to first order in δ the polarizability changes by `−∂²δ/∂F²`, taken here by second differences of δ on our converged densities at the
# fields 0 and ±0.01, not by a self-consistent run with the oracle's rule. That gives (−4.1e-3, −5.4e-4, −9.7e-4): y and z agree with the oracle
# after it to 4e-5. In x 1.3e-3 stay; the cause is not established.
@testitem "polarizability: oracle, pbe" tags = [:checks] setup = [Fixtures, FDHessian, OracleHarness, PolarRef, TDARef, Screen] begin
    using QuantumEngine.Response: polarizability
    using QuantumEngine.SCF: run_scf, RestrictedReference, WithField, KohnSham, PackedJK
    using QuantumEngine.DFT: resolve_functional, grid_level_spec
    using StaticArrays: SVector
    using .OracleHarness: reference_vector, tolerance
    case = "water_pbe_631g_spectroscopy"
    s = 1 / 0.529177210903
    mol = Molecule([Atom("O", zeros(3)), Atom("H", s .* [0.75701483610432152, 0.0, 0.58593220669305246]), Atom("H", s .* [-0.75701483610432152, 0.0, 0.58593220669305246])])
    r, _, _, bs = run = converged(mol; basis = "6-31g", xc = :pbe)
    α = polarizability(run...; tol = 1.0e-10)
    m = KohnSham(resolve_functional(Val(:pbe), Float64), PackedJK(); grid = grid_level_spec(1))
    # One field direction with an unequal nonzero component on every axis: a wrong element of any column of α moves α n.
    n = [1.0, 2.0, 3.0] / sqrt(14)
    R, bound = fd_polarizability((FDHessian.fd_reference, FDHessian.rounding_scale), r, mol, bs, m; fields = [n])
    println("polarizability: oracle, pbe: largest difference to finite fields ", maximum(abs, α * n - vec(R)), ", bound ", maximum(bound))
    @test all(abs.(α * n - vec(R)) .<= vec(bound))
    ref = reshape(reference_vector(case, "polarizability"), 3, 3)
    function δ(F)
        rF = iszero(F) ? r : run_scf(RestrictedReference(), mol, bs, WithField(m, SVector{3}(F)); options = TIGHT)
        return Screen.exc(mol, :pbe, rF; screen = true) - Screen.exc(mol, :pbe, rF; screen = false)
    end
    h = 0.01
    δ0 = δ(zeros(3))
    shift = [-(δ(h .* (1:3 .== k)) - 2δ0 + δ(-h .* (1:3 .== k))) / h^2 for k in 1:3]
    gap = [ref[k, k] - α[k, k] for k in 1:3]
    println("polarizability: oracle, pbe: oracle − ours ", gap, ", from the screening ", shift)
    tol = tolerance(case, "polarizability")
    @test all(abs.(gap .- shift)[2:3] .<= tol)
    @test_broken abs(gap[1] - shift[1]) <= tol
    @test all(abs(ref[i, j] - α[i, j]) <= tol for i in 1:3 for j in 1:3 if i != j)
end

# A closed-shell atom is isotropic; a basis of s functions alone could not respond.
@testitem "polarizability: atom" setup = [TDARef] begin
    using QuantumEngine.Response: polarizability
    using LinearAlgebra: I
    α = polarizability(converged(Molecule([Atom("He", [0.0, 0.0, 0.0])]); basis = "def2-svp")...)
    @test α[1, 1] > 0.1
    @test α ≈ α[1, 1] * I atol = 1.0e-10
end

# What the response does not take is refused, through the evaluator before its self-consistent field.
@testitem "polarizability: errors" setup = [Fixtures, TDARef] begin
    using QuantumEngine.Response: ResponseOperator, cphf_electric, polarizability
    using QuantumEngine.Errors: SCFNotConverged
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.SCF: SCFOptions, HartreeFock, PackedJK
    h2 = Fixtures.h2()
    run = converged(h2)
    @test_throws SCFNotConverged cphf_electric(converged(Fixtures.water())...; maxiter = 1)
    @test_throws "above memory_limit_bytes = 100" cphf_electric(run...; memory_limit_bytes = 100)
    # The operator of a Kohn–Sham result holds the kernel of its functional, which a limit too small for the response closes.
    ks = converged(h2; xc = :lda)
    op = ResponseOperator(ks...; nmax = 1)
    @test op.rws.xc isa QuantumEngine.DFT.XCSecondWorkspace && iszero(op.rws.v.cx)
    close(op)
    @test_throws "above memory_limit_bytes = 100" ResponseOperator(ks...; nmax = 1, memory_limit_bytes = 100)
    # The kernel is kept at the grid points where the limit has room for it, and formed for each product where it has not.
    weights = op.rws.xc.job.grid.weights
    @test size(op.rws.xc.job.table, 2) == length(weights)
    tight = ResponseOperator(ks...; nmax = 1, memory_limit_bytes = 2 * sizeof(weights) - 1)
    @test isempty(tight.rws.xc.job.table)
    close(tight)
    smeared = SCFOptions(; max_iterations = 1, smearing = :fermi_dirac, smearing_width = 0.01)
    @test_throws "no smearing" polarizability(Evaluator(HartreeFock(PackedJK()), "sto-3g"; scf_options = smeared), h2)
end

# A double hybrid is refused by every response to its builder, and by the evaluator before a self-consistent field that one iteration
# would end with another error.
@testitem "response: double hybrid" tags = [:checks] setup = [Fixtures, TDARef] begin
    using QuantumEngine.Response: cphf_electric, polarizability, tddft
    using QuantumEngine.Errors: NotImplemented
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.SCF: SCFOptions, KohnSham, PackedJK
    using QuantumEngine.DFT: resolve_functional
    run = converged(Fixtures.h2(); xc = :b2plyp)
    ev = Evaluator(KohnSham(resolve_functional(Val(:b2plyp), Float64), PackedJK()), "sto-3g"; scf_options = SCFOptions(; max_iterations = 1))
    @test_throws "has a PT2 term, whose part of the response is not built" polarizability(ev, Fixtures.h2())
    @test_throws NotImplemented cphf_electric(run...)
    @test_throws NotImplemented tddft(run...)
end

# Two workers give the matrix of one to the residual of the solve, for the integrals alone and with the grid, and Float32 gives that of
# Float64 to its own residual √eps/2 and the rounding of the integrals.
@testitem "polarizability: workers and float32" tags = [:checks] setup = [Fixtures, TDARef] begin
    using QuantumEngine.Response: polarizability
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.SCF: HartreeFock, PackedJK, SCFOptions
    using Base.Threads: nthreads
    for xc in (nothing, :pbe0)
        run = converged(Fixtures.water(); xc)
        a = polarizability(run...; tol = 1.0e-10)
        @test polarizability(run...; tol = 1.0e-10, nworkers = min(2, nthreads())) ≈ a rtol = 1.0e-9
    end
    h2 = Molecule([Atom("H", Float32[0, 0, 0]), Atom("H", Float32[0, 0, 1.4])])
    single = polarizability(Evaluator(HartreeFock(PackedJK()), "sto-3g"; scf_options = SCFOptions{Float32}()), h2)
    double = polarizability(converged(Molecule([Atom("H", zeros(3)), Atom("H", [0.0, 0.0, 1.4])]))...)
    println("polarizability: float32, relative difference ", maximum(abs, single - double) / double[3, 3])
    @test eltype(single) === Float32
    @test single ≈ double rtol = 4 * sqrt(eps(Float32))
end

# A `KohnShamWord`, whose functional is chosen at run time, gives the states and the polarizability of the same functional's own type, and is refused for
# a double hybrid.
@testitem "response: kohn-sham word states" tags = [:checks] setup = [Fixtures, TDARef] begin
    using QuantumEngine.Response: polarizability, tddft, TDOptions
    using QuantumEngine.Errors: NotImplemented
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.SCF: SCFOptions, SCFState, resume_scf, KohnSham, KohnShamWord, KOHN_SHAM_WORDS, PackedJK, RestrictedReference
    using QuantumEngine.DFT: resolve_functional, grid_level_spec
    h2 = Fixtures.h2()
    bs = build_basis(h2, "6-31g")
    word(name) = KohnShamWord(findfirst(==(Val(name)), KOHN_SHAM_WORDS), PackedJK(); grid = grid_level_spec(1))
    function results(m)
        st = SCFState(RestrictedReference(), h2, bs, m; options = TIGHT)
        r = resume_scf(st)
        e = [x.energy for triplets in (false, true) for x in tddft(r, st.builder, h2, bs; options = TDOptions(; nstates = 2, triplets))]
        return e, polarizability(r, st.builder, h2, bs; tol = 1.0e-10)
    end
    e, α = results(KohnSham(resolve_functional(Val(:pbe0), Float64), PackedJK(); grid = grid_level_spec(1)))
    ew, αw = results(word(:pbe0))
    # Two runs to the same thresholds: the energies to the residual 1e-6 squared, the polarizability to its residual.
    @test ew ≈ e atol = 1.0e-9
    @test αw ≈ α rtol = 1.0e-8
    @test_throws NotImplemented polarizability(Evaluator(word(:b2plyp), "6-31g"; scf_options = SCFOptions(; max_iterations = 1)), h2)
end

# Fitted Coulomb integrals beyond the memory limit are formed anew in each product, by a serial builder beside the workers of the response.
@testitem "polarizability: fitted integrals beyond the memory limit" tags = [:checks] setup = [TDARef] begin
    using QuantumEngine.Response: polarizability
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.SCF: HartreeFock, RIJ, RIJK
    using Base.Threads: nthreads
    # Many functions and few electrons, so that the three-center integrals are the largest array.
    mol = Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("H", [1.4, 0.1, 0.0]), Atom("H", [0.2, 2.6, 0.3]), Atom("H", [1.5, 2.9, -0.4])])
    bs, aux = build_basis(mol, "6-31g**"), build_basis(mol, "def2-universal-jkfit")
    limit = bs.nao * (bs.nao + 1) ÷ 2 * aux.nao * sizeof(Float64) - 1
    ev(P, memory_limit_bytes, nworkers) = Evaluator(HartreeFock(P(aux)), "6-31g**"; scf_options = TIGHT, memory_limit_bytes, nworkers)
    α = polarizability(ev(RIJ, 2^31, 1), mol)
    for nworkers in 1:min(2, nthreads())
        @test polarizability(ev(RIJ, limit, nworkers), mol) ≈ α rtol = 1.0e-7
    end
    @test_throws "scf: the fitted exchange of the response needs an in-core RIContext" polarizability(ev(RIJK, limit, 1), mol)
end
