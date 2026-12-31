# The Tamm–Dancoff excitations of `Response`: Crawford's published values, the operator against the
# molecular-orbital integrals and against finite differences of the Fock matrix, the two solvers, and the
# transition properties in closed form, against their definition, and under reflection and rotation.

@testmodule TDARef begin
    using QuantumEngine
    using QuantumEngine.SCF: SCF, SCFState, resume_scf, HartreeFock, KohnSham, PackedJK, DirectJK, SCFOptions, RestrictedReference, UnrestrictedReference
    using QuantumEngine.DFT: resolve_functional, grid_level_spec
    using QuantumEngine.Response: tddft, TDOptions

    export TIGHT, converged, states, crawford_molecule, aux_basis, mo_eri_ovov, mo_eri_oovv

    Base.include(@__MODULE__, joinpath(pkgdir(QuantumEngine), "test", "mo_four.jl"))

    "`energy_tol` lies above the Float64 floor `32 eps |E|` of the heaviest molecule here (O2, |E| = 150 Ha: 1.07e-12)."
    const TIGHT = SCFOptions(; energy_tol = 2.0e-12, commutator_tol = 1.0e-10, density_tol = 1.0e-10, max_iterations = 300)
    aux_basis(mol) = build_basis(mol, "oracle-def2-svp-jkfit"; paths = [joinpath(pkgdir(QuantumEngine), "test", "oracle", "basis")])

    const RUNS = Dict{Any, Any}()
    """
        converged(mol; basis = "sto-3g", xc = nothing, ref = RestrictedReference(), path = PackedJK(), grid = grid_level_spec(1)) -> (r, builder, mol, bs)

    The converged result of `mol` and the builder of its run, built once per test process and argument set.
    """
    function converged(mol; basis = "sto-3g", xc = nothing, ref = RestrictedReference(), path = PackedJK(), grid = grid_level_spec(1))
        key = ([(a.Z, a.position) for a in mol.atoms], mol.charge, mol.multiplicity, basis, xc, ref, nameof(typeof(path)), grid)
        return get!(RUNS, key) do
            dir = joinpath(pkgdir(QuantumEngine), "test", "reference", "crawford")
            bs = basis == "sto-3g-emsl" ? build_basis(mol, basis; paths = [dir]) : build_basis(mol, basis)
            m = isnothing(xc) ? HartreeFock(path) : KohnSham(resolve_functional(Val(xc), Float64), path; grid)
            st = SCFState(ref, mol, bs, m; options = TIGHT)
            (resume_scf(st), st.builder, mol, bs)
        end
    end

    "`tddft` of a `converged` run with the options `o`."
    states(run; o...) = tddft(run...; options = TDOptions(; o...))

    "The molecule of a table of Crawford's values (bohr)."
    function crawford_molecule(t)
        rows = split.(split(strip(t["geometry"]), '\n'))
        return Molecule([Atom(String(r[1]), parse.(Float64, r[2:4])) for r in rows])
    end

end

# Every singlet and triplet root of configuration interaction singles of water, against ten printed decimals, with the
# basis-set digits of the published values.
@testitem "tda: crawford" setup = [Crawford, TDARef] begin
    t = Crawford.VALUES["water"]
    run = converged(crawford_molecule(t); basis = "sto-3g-emsl")
    @test run[1].energy ≈ t["scf"] atol = 1.0e-10
    S = states(run; nstates = 10, solver = :dense)
    Tr = states(run; nstates = 10, solver = :dense, triplets = true)
    all_roots = sort!([[e.energy for e in S]; repeat([e.energy for e in Tr], 3)])
    println("tda: crawford, largest difference ", maximum(abs, all_roots .- t["cis"]))
    @test maximum(abs, all_roots .- t["cis"]) <= 1.0e-8
    for (dense, triplets) in ((S, false), (Tr, true))
        low = states(run; nstates = 5, triplets)
        @test maximum(abs(a.energy - b.energy) for (a, b) in zip(low, dense)) <= 1.0e-8
    end
    @test all(e -> iszero(e.oscillator_strength) && iszero(e.rotatory_strength) && e.spin === :triplet, Tr)
    @test all(e -> e.spin === :singlet && isnothing(e.amplitudes_Y) && abs(sum(abs2, e.amplitudes_X[1]) - 1) < 1.0e-12, S)
end

# Methane has threefold and twofold degenerate roots. The iteration, which starts from unit vectors that do not follow
# the symmetry, finds every partner: its roots equal those of a dense diagonalization of the same matrix, built from
# the products with the unit vectors, at the rounding of the dense eigensolver, `2m eps ‖A‖_F`, when the residual
# `tol` leaves an error `tol²` over the gap below it.
@testitem "tda: degenerate" setup = [Crawford, TDARef] begin
    using QuantumEngine.Response: ResponseOperator
    using QuantumEngine.SCF: products!
    using LinearAlgebra: Symmetric, eigvals, norm, I
    r, b, mol, bs = run = converged(crawford_molecule(Crawford.VALUES["methane"]))
    for triplets in (false, true)
        op = ResponseOperator(r, b, mol, bs; triplet = triplets, nmax = 20)
        A = products!(zeros(20, 20), op, Matrix(1.0I, 20, 20))
        close(op)
        λ = eigvals(Symmetric((A + A') / 2))
        @test count(k -> λ[k + 1] - λ[k] < 1.0e-8, 1:19) >= 10
        e = states(run; nstates = 12, tol = 1.0e-9, triplets)
        d = maximum(abs(x.energy - y) for (x, y) in zip(e, λ))
        println("tda: degenerate, largest difference ", d, ", bound ", 40 * eps() * norm(A))
        @test d <= 40 * eps() * norm(A)
    end
end

# The matrices column by column against the molecular-orbital integrals of `mo_eri_ovov` and `mo_eri_oovv`.
@testitem "tda: operator" setup = [Fixtures, TDARef] begin
    using QuantumEngine.Integrals: MDEngine
    using QuantumEngine.Response: ResponseOperator
    using QuantumEngine.SCF: products!
    using LinearAlgebra: I
    r, b, mol, bs = converged(Fixtures.water())
    C, ε = r.mo_coefficients[1], r.mo_energies[1]
    no, nv = 5, 2
    ovov, oovv = mo_eri_ovov(MDEngine(bs), C[:, 1:no], C[:, 6:7]), mo_eri_oovv(MDEngine(bs), C[:, 1:no], C[:, 6:7])
    m = no * nv
    for (triplet, j) in ((false, 2.0), (true, 0.0))
        op = ResponseOperator(r, b, mol, bs; triplet, nmax = 4)
        A, ApB, AmB = zeros(m, m), zeros(m, m), zeros(m, m)
        products!(A, op, Matrix(1.0I, m, m))
        products!(ApB, AmB, op, Matrix(1.0I, m, m))
        close(op)
        Ar, Br = zeros(m, m), zeros(m, m)
        for j2 in 1:no, b2 in 1:nv, i in 1:no, a in 1:nv
            p, q = a + (i - 1) * nv, b2 + (j2 - 1) * nv
            Ar[p, q] = (p == q) * (ε[no + a] - ε[i]) + j * ovov[i, a, j2, b2] - oovv[i, j2, a, b2]
            Br[p, q] = j * ovov[i, a, j2, b2] - ovov[i, b2, j2, a]
        end
        @test maximum(abs, A - Ar) <= 1.0e-12
        @test maximum(abs, ApB - (Ar + Br)) <= 1.0e-12
        @test maximum(abs, AmB - (Ar - Br)) <= 1.0e-12
        @test maximum(abs, Br) > 0.01
    end
    op = ResponseOperator(r, b, mol, bs; nmax = 1)
    @test_throws "response: the trial vectors have the length 9, the space has the dimension 10" products!(zeros(9, 1), op, zeros(9, 1))
    @test_throws "response: the products are 10×2, the trial vectors 10×1" products!(zeros(10, 2), op, zeros(10, 1))
    @test_throws "response: nmax must be ≥ 1, got 0" ResponseOperator(r, b, mol, bs; nmax = 0)
    @test_throws "response: nworkers must be ≥ 1, got 0" ResponseOperator(r, b, mol, bs; nmax = 1, nworkers = 0)
end

# The operator on the density-fitted and direct paths and for an open shell with different α and β orbitals, against matrices from the
# two-electron integrals of the basis: `A ± B` from J, K and the antisymmetric K of each pair density, formed here on the path's own integrals.
@testitem "tda: operator, paths and open shell" setup = [Fixtures, JKRef, TDARef] begin
    using QuantumEngine.Integrals: MDEngine, ri_coulomb!, ri_exchange_density!
    using QuantumEngine.Response: ResponseOperator
    using QuantumEngine.SCF: products!, UnrestrictedReference, PackedJK, DirectJK, RIJ, RIJK, RIK
    using LinearAlgebra: I
    water = Fixtures.water()
    cation = Molecule(water.atoms; charge = 1, multiplicity = 2)
    aux = aux_basis(water)
    G, _ = eri_tensor(MDEngine(build_basis(water, "sto-3g"); thresholds = OFF))
    n = size(G, 1)
    exact_j(D) = [sum(G[μ, ν, λ, σ] * D[λ, σ] for λ in 1:n, σ in 1:n) for μ in 1:n, ν in 1:n]
    exact_k(D) = [sum(G[μ, λ, ν, σ] * D[λ, σ] for λ in 1:n, σ in 1:n) for μ in 1:n, ν in 1:n]
    for path in (PackedJK(), DirectJK(), RIJ(aux), RIJK(aux), RIK(aux)), (ref, mol) in ((RestrictedReference(), water), (UnrestrictedReference(), cation))
        r, b, _, bs = converged(mol; path, ref)
        N = length(r.occupations)
        J(D) = path isa Union{RIJ, RIJK} ? (X = zeros(n, n); ri_coulomb!(X, b.ctx[1], D); X) : exact_j(D)
        K(D) = path isa Union{RIJK, RIK} ? ri_exchange_density!(zeros(n, n, 1), b.ctx[1], reshape(D, n, n, 1))[:, :, 1] : exact_k(D)
        o = [findall(!iszero, r.occupations[σ]) for σ in 1:N]
        v = [findall(iszero, r.occupations[σ]) for σ in 1:N]
        Co, Cv = [r.mo_coefficients[σ][:, o[σ]] for σ in 1:N], [r.mo_coefficients[σ][:, v[σ]] for σ in 1:N]
        pairs = [(σ, a, i) for σ in 1:N for i in eachindex(o[σ]) for a in eachindex(v[σ])]
        m = length(pairs)
        P, M = zeros(m, m), zeros(m, m)
        for (q, (τ, d, j)) in enumerate(pairs)
            D = Cv[τ][:, d] * Co[τ][:, j]'
            # A restricted pair excites both spins.
            Js = (N == 1 ? 2 : 1) .* J(D .+ D')
            Ks, Ka = K(D .+ D'), K(D .- D')
            for (p, (σ, a, i)) in enumerate(pairs)
                x, y = Cv[σ][:, a], Co[σ][:, i]
                Δ = p == q ? r.mo_energies[σ][v[σ][a]] - r.mo_energies[σ][o[σ][i]] : 0.0
                P[p, q] = Δ + x' * Js * y - (σ == τ) * x' * Ks * y
                M[p, q] = Δ - (σ == τ) * x' * Ka * y
            end
        end
        op = ResponseOperator(r, b, mol, bs; nmax = 4)
        ApB, AmB = products!(zeros(m, m), zeros(m, m), op, Matrix(1.0I, m, m))
        close(op)
        # The fitted exchange has the rounding of a metric of condition 1e4 in it.
        @test maximum(abs, ApB - P) <= 1.0e-10
        @test maximum(abs, AmB - M) <= 1.0e-10
        @test maximum(abs, ApB - AmB) > 0.01
    end
end

# Davidson against the dense solver in a space several times larger than its seeds, on an exact and on a fitted path; water in its
# symmetric orientation has states of all four symmetries among them. `:auto` takes the iteration in this space.
@testitem "tda: dense equals davidson" setup = [Fixtures, TDARef] begin
    using QuantumEngine.SCF: PackedJK, RIJK
    using QuantumEngine.Errors: NumericalError
    mol = Fixtures.water()
    for path in (PackedJK(), RIJK(aux_basis(mol)))
        run = converged(mol; path, basis = "6-31g")
        a, b = states(run; nstates = 5, solver = :dense), states(run; nstates = 5)
        @test maximum(abs(x.energy - y.energy) for (x, y) in zip(a, b)) <= 1.0e-8
        @test maximum(abs(x.oscillator_strength - y.oscillator_strength) for (x, y) in zip(a, b)) <= 1.0e-6
        @test [x.energy for x in states(run; nstates = 5, solver = :auto)] == [x.energy for x in b]
    end
    # A state that does not converge is an error, in both iterations.
    run = converged(mol; basis = "6-31g")
    @test_throws "davidson: not converged within" states(run; nstates = 2, tol = 1.0e-13, max_iter = 1)
    @test_throws "response: not converged within" states(run; nstates = 2, tol = 1.0e-13, max_iter = 1, method = :rpa)
end

@testitem "tda: dense equals davidson, pbe" tags = [:checks] setup = [Fixtures, TDARef] begin
    run = converged(Fixtures.water(); basis = "6-31g", xc = :pbe)
    for triplets in (false, true)
        a, b = states(run; nstates = 10, solver = :dense, triplets), states(run; nstates = 10, triplets)
        @test maximum(abs(x.energy - y.energy) for (x, y) in zip(a, b)) <= 1.0e-8
    end
end

# The closed shell written as an unrestricted result has the singlets and the `M_S = 0` triplets together.
@testitem "tda: uhf equals rhf" setup = [Fixtures, TDARef] begin
    using QuantumEngine.SCF: SCF, UnrestrictedReference
    using QuantumEngine.Response: tddft, TDOptions
    r, b, mol, bs = run = converged(Fixtures.water())
    u = tddft(SCF._as_unrestricted(r), b, mol, bs; options = TDOptions(; nstates = 20, solver = :dense))
    S, Tr = states(run; nstates = 10, solver = :dense), states(run; nstates = 10, solver = :dense, triplets = true)
    both = sort!([S; Tr]; by = e -> e.energy)
    @test maximum(abs(x.energy - y.energy) for (x, y) in zip(u, both)) <= 1.0e-10
    @test maximum(abs(x.oscillator_strength - y.oscillator_strength) for (x, y) in zip(u, both)) <= 1.0e-8
    @test all(e -> e.spin === :unrestricted && abs(sum(X -> sum(abs2, X), e.amplitudes_X) - 1) < 1.0e-12, u)
    @test_throws "response: triplets are the states of a restricted result" tddft(SCF._as_unrestricted(r), b, mol, bs; options = TDOptions(; triplets = true))
end

# H2/STO-3G has one pair: `ω = ε_u − ε_g + 2(gu|gu) − (gg|uu)`, `μ = √2 ⟨g|z|u⟩`, `f = ⅔ ω μ²`.
@testitem "tda: small space" setup = [Fixtures, TDARef] begin
    using QuantumEngine.Response: tddft, TDOptions
    using QuantumEngine.Integrals: MDEngine, dipole
    using QuantumEngine.IO: Logger, Normal
    r, b, mol, bs = run = converged(Fixtures.h2())
    err = IOBuffer()
    e = only(tddft(run...; options = TDOptions(; nstates = 10), logger = Logger(err, err; verbosity = Normal)))
    @test occursin("response: 10 states were asked for, the space holds 1", String(take!(err)))
    C, ε = r.mo_coefficients[1], r.mo_energies[1]
    g, u, eng = C[:, 1:1], C[:, 2:2], MDEngine(bs)
    K, J = only(mo_eri_ovov(eng, g, u)), only(mo_eri_oovv(eng, g, u))
    @test e.energy ≈ ε[2] - ε[1] + 2K - J atol = 1.0e-13
    @test only(states(run; triplets = true)).energy ≈ ε[2] - ε[1] - J atol = 1.0e-13
    z = only(g' * dipole(bs)[3] * u)
    @test abs(e.transition_dipole[3]) ≈ sqrt(2) * abs(z) atol = 1.0e-13
    @test e.oscillator_strength ≈ 4 / 3 * e.energy * z^2 atol = 1.0e-13
    @test abs(e.rotatory_strength) <= 1.0e-15
    @test_throws "response: the dense solver needs 24 bytes" tddft(run...; options = TDOptions(; solver = :dense), memory_limit_bytes = 20)
    # The lowest triplets of methane are one state and a set of three.
    ch4 = Molecule([Atom("C", zeros(3)); [Atom("H", 1.183771681898 .* s) for s in ([1, -1, -1], [1, 1, 1], [-1, 1, -1], [-1, -1, 1])]])
    err = IOBuffer()
    lg = Logger(err, err; verbosity = Normal)
    tddft(converged(ch4)...; options = TDOptions(; nstates = 2, triplets = true), logger = lg)
    @test occursin("response: state 2 belongs to a degenerate set that goes on beyond the 2 states asked for", String(take!(err)))
    tddft(converged(ch4)...; options = TDOptions(; nstates = 4, triplets = true), logger = lg)
    @test isempty(String(take!(err)))
end

# `R = Im(⟨0|μ̂|n⟩ · ⟨n|m̂|0⟩)` with the Hermitian matrices `μ̂ = −r` and `m̂ = (i/2c) r × ∇` of one electron and
# the state `Σ X_ia (a†_aα a_iα + a†_aβ a_iβ)/√2 |0⟩`.
@testitem "tda: rotatory definition" setup = [Fixtures, TDARef] begin
    using QuantumEngine.Integrals: dipole, angular_momentum
    using QuantumEngine.Response: ROTATORY_CGS
    using QuantumEngine.Units: Units
    using LinearAlgebra: ishermitian, norm
    using StaticArrays: SVector
    r, b, mol, bs = run = converged(Fixtures.h2o2())
    C = r.mo_coefficients[1]
    no = r.n_alpha
    # CODATA 2018 inverse fine-structure constant.
    c = 137.035999084
    μ = [-(C' * D * C) .+ 0im for D in dipole(bs)]
    m = [im / (2c) .* (C' * L * C) for L in angular_momentum(bs; origin = SVector(0.0, 0.0, 0.0))]
    @test all(A -> norm(A - A') <= 1.0e-13 * norm(A), [μ; m])
    for e in states(run; nstates = 3)
        X = e.amplitudes_X[1]
        me = [sqrt(2) * sum(X[a, i] * M[i, no + a] for i in axes(X, 2), a in axes(X, 1)) for M in μ]
        mm = [sqrt(2) * sum(X[a, i] * M[no + a, i] for i in axes(X, 2), a in axes(X, 1)) for M in m]
        R = imag(sum(me .* mm))
        @test abs(R) > 1.0e-6
        @test e.rotatory_strength ≈ R rtol = 1.0e-9
        @test e.oscillator_strength ≈ 2 / 3 * e.energy * sum(abs2, me) rtol = 1.0e-9
    end
    # (e a₀)² in esu² cm²: the elementary charge is 4.80320471e-10 esu, the Bohr radius 5.29177211e-9 cm.
    @test ROTATORY_CGS ≈ (4.80320471e-10 * 5.29177211e-9)^2 / 1.0e-40 rtol = 1.0e-8
end

# The mirror image has the same energies and strengths and the opposite rotatory strengths; a rotated molecule has the
# same of all three; and a molecule with a mirror plane has none.
@testitem "tda: mirror and rotation" setup = [Fixtures, TDARef] begin
    using LinearAlgebra: qr, det
    mol = Fixtures.h2o2()
    move(A) = Molecule([Atom(a.symbol, A * a.position) for a in mol.atoms])
    a = states(converged(mol); nstates = 4)
    b = states(converged(move([-1.0 0 0; 0 1 0; 0 0 1])); nstates = 4)
    Q = Matrix(qr([0.3 0.8 -0.2; -0.5 0.4 0.9; 0.7 0.1 0.6]).Q)
    Q = det(Q) < 0 ? -Q : Q
    c = states(converged(move(Q)); nstates = 4)
    for (x, y, sign) in ((a, b, -1), (a, c, 1)), (p, q) in zip(x, y)
        @test p.energy ≈ q.energy atol = 1.0e-9
        @test p.oscillator_strength ≈ q.oscillator_strength atol = 1.0e-7
        @test p.rotatory_strength ≈ sign * q.rotatory_strength atol = 1.0e-7
    end
    @test maximum(abs(e.rotatory_strength) for e in a) > 1.0e-5
    @test all(e -> abs(e.rotatory_strength) <= 1.0e-10, states(converged(Fixtures.water()); nstates = 5))
end

@testmodule TripletKernel begin
    using Test
    using QuantumEngine
    using QuantumEngine.SCF: SCFState, KohnSham, PackedJK, UnrestrictedReference, ResponseWorkspace, response_apply!, fock!
    using QuantumEngine.DFT: resolve_functional, grid_level_spec, XCSecondWorkspace, XCSpec
    using ..TDARef: converged, TIGHT

    export triplet_check

    """
    The triplet operator of a `converged` Kohn–Sham run on a random response density `D` against the central differences
    (`fd_reference`) of the α Fock matrix of the unrestricted builder along `(D/2, −D/2)`, within the bound of `fd_reference` and 1e-6.
    """
    function triplet_check(fd_reference, mol, xc, rng)
        r, b, _, bs = converged(mol; xc)
        n = bs.nao
        t = b.xc.ws
        kernel = XCSecondWorkspace(XCSpec(t.name, t.job.f, t.family), t.job.grid, bs, mol)
        rws = ResponseWorkspace(r, b; nrhs = 1, memory_limit_bytes = 2^30, xc = kernel, triplet = true)
        st = SCFState(UnrestrictedReference(), mol, bs, KohnSham(resolve_functional(Val(xc), Float64), PackedJK(); grid = grid_level_spec(1)); options = TIGHT)
        C, no = r.mo_coefficients[1], r.n_alpha
        Y = C[:, (no + 1):end] * (rand(rng, n - no, no) .- 0.5) * C[:, 1:no]'
        D = 2 .* (Y .+ Y')
        o = [Float64.(1:n .<= no) for _ in 1:2]
        P = r.density[1] ./ 2
        function F(s)
            Fs = (zeros(n, n), zeros(n, n))
            fock!(Fs, st.builder, (P .+ s / 2 .* D, P .- s / 2 .* D), (C, C), (o[1], o[2]))
            return Fs[1]
        end
        h = 1.0e-3
        δ = length(t.job.grid.weights) * eps() * maximum(abs, F(0.0))
        R, bound = fd_reference(map(s -> (F(s) - F(-s)) / 2s, (h, 2h, 4h))..., δ, h)
        V = (zeros(n, n, 1),)
        response_apply!(V, rws, (reshape(D, n, n, 1),))
        err = maximum(abs, V[1][:, :, 1] - R)
        println("tda: triplet kernel ", xc, ", largest difference ", err, ", bound ", maximum(bound))
        @test all(abs.(V[1][:, :, 1] - R) .<= bound)
        @test err <= 1.0e-6
        @test maximum(abs, R) > 0.01
        close(rws)
        close(kernel)
        close(st)
        return nothing
    end
end

@testitem "tda: triplet kernel" setup = [Fixtures, FDHessian, TDARef, TripletKernel] begin
    using Random: Xoshiro
    triplet_check(FDHessian.fd_reference, Fixtures.h2(), :lda, Xoshiro(3))
end

@testitem "tda: triplet kernel, water" tags = [:checks] setup = [Fixtures, FDHessian, TDARef, TripletKernel] begin
    using Random: Xoshiro
    for xc in (:lda, :pbe, :pbe0)
        triplet_check(FDHessian.fd_reference, Fixtures.water(), xc, Xoshiro(3))
    end
end

# A hybrid functional: `A` from the kernel matrices, the molecular-orbital integrals and `c_x = 1/4`, for singlets
# and triplets; the kernel matrices come from `xc_kernel_contract!` on each orbital pair, projected in the test.
@testitem "tda: pbe0 scaling" tags = [:checks] setup = [Fixtures, TDARef] begin
    using QuantumEngine.Integrals: MDEngine
    using QuantumEngine.DFT: XCSecondWorkspace, XCSpec, xc_kernel_contract!
    using QuantumEngine.Response: ResponseOperator
    using QuantumEngine.SCF: products!
    using LinearAlgebra: I
    r, b, mol, bs = converged(Fixtures.water(); xc = :pbe0)
    C, ε, P = r.mo_coefficients[1], r.mo_energies[1], r.density[1]
    no, nv, n = 5, 2, 7
    m = no * nv
    ovov, oovv = mo_eri_ovov(MDEngine(bs), C[:, 1:no], C[:, 6:7]), mo_eri_oovv(MDEngine(bs), C[:, 1:no], C[:, 6:7])
    t = b.xc.ws
    kernel = XCSecondWorkspace(XCSpec(t.name, t.job.f, t.family), t.job.grid, bs, mol)
    # K_xc,σ[ia α] for σ = α, β from the pair densities symmetrized.
    fαα, fβα = zeros(m, m), zeros(m, m)
    for q in 1:m
        b2, j2 = mod1(q, nv), cld(q, nv)
        D = C[:, no + b2] * C[:, j2]'
        Dα, Va, Vb = reshape((D + D') / 2, n, n, 1), zeros(n, n, 1), zeros(n, n, 1)
        xc_kernel_contract!(Va, Vb, kernel, P / 2, P / 2, Dα, zero(Dα))
        fαα[:, q] = vec(C[:, 6:7]' * Va[:, :, 1] * C[:, 1:no])
        fβα[:, q] = vec(C[:, 6:7]' * Vb[:, :, 1] * C[:, 1:no])
    end
    close(kernel)
    for (triplet, j, s) in ((false, 2.0, 1), (true, 0.0, -1))
        op = ResponseOperator(r, b, mol, bs; triplet, nmax = 5)
        A = products!(zeros(m, m), op, Matrix(1.0I, m, m))
        close(op)
        Ar = fαα .+ s .* fβα
        for j2 in 1:no, b2 in 1:nv, i in 1:no, a in 1:nv
            p, q = a + (i - 1) * nv, b2 + (j2 - 1) * nv
            Ar[p, q] += (p == q) * (ε[no + a] - ε[i]) + j * ovov[i, a, j2, b2] - 0.25 * oovv[i, j2, a, b2]
        end
        @test maximum(abs, A - Ar) <= 1.0e-10
    end
end

# The unrestricted Kohn–Sham matrix in both solvers.
@testitem "tda: o2 pbe" tags = [:checks] setup = [Fixtures, TDARef] begin
    using QuantumEngine.SCF: UnrestrictedReference
    run = converged(Fixtures.o2_triplet(); basis = "6-31g", xc = :pbe, ref = UnrestrictedReference())
    a, b = states(run; nstates = 6, solver = :dense), states(run; nstates = 6)
    @test maximum(abs(x.energy - y.energy) for (x, y) in zip(a, b)) <= 1.0e-8
end

# The oracle's Tamm–Dancoff matrix `Δε + 2(ia|jb) − c_x (ij|ab) + 2(ia|f_ρρ|jb)`, rebuilt on our orbitals: `f_ρρ` the second density derivative of
# the functional alone, for PBE0 of the one hybrid functional the oracle takes from its library (`runners/mod.rs:262`, `dft/kernel.rs`), on 50 × 110 points per atom. For LDA the kernel is complete, so our own states
# are compared too. The oracle prints six decimals; what is left are the two programs' grids. Our grid of the same size differs from the
# oracle's in the radial rule or the partition by an amount that is measured here with our own grids: the change of the
# eigenvalues between 50 × 110 and 75 × 302 points. The rebuilt PBE0 energies lie 1.9e-4 to 6.5e-4 Ha below the oracle's, beyond that
# bound (7e-6); the cause is not established.
@testitem "tda: oracle" tags = [:checks] setup = [Fixtures, OracleHarness, TDARef] begin
    using QuantumEngine.Integrals: MDEngine
    using QuantumEngine.DFT: AOBatch, ao_values, evaluate_aos!, density!, batch_rho, batch_sigma, build_grid, grid_level_spec, resolve_functional, XCSpec
    using QuantumEngine.Units: ANGSTROM_TO_BOHR
    using PureXC: xc_outputs, xc_evaluate!
    using LinearAlgebra: Symmetric, eigvals
    using .OracleHarness: reference_vector
    function oracle_matrix(run, name, cx, level)
        r, _, mol, bs = run
        C, ε, no = r.mo_coefficients[1], r.mo_energies[1], r.n_alpha
        nv = size(C, 2) - no
        Co, Cv, eng = C[:, 1:no], C[:, (no + 1):end], MDEngine(bs)
        ovov, oovv = mo_eri_ovov(eng, Co, Cv), mo_eri_oovv(eng, Co, Cv)
        grid = build_grid(mol, bs, grid_level_spec(level))
        f = resolve_functional(Val(name), Float64).functional
        b = AOBatch{Float64}(bs.nao, grid.max_batch)
        K = zeros(nv * no, nv * no)
        for (range, shells) in zip(grid.batches, grid.shell_lists)
            evaluate_aos!(b, bs, grid.points, range, shells)
            density!(b, r.density[1])
            ρ, σ = batch_rho(b, Val(1)), batch_sigma(b, Val(1))
            x = name === :lda ? (ρ,) : (ρ, σ)
            out = xc_outputs(f, Val(2), x...)
            xc_evaluate!(out, f, Val(2), x...)
            φ, idx = ao_values(b), b.idx[1:b.nφ]
            o, v = Co[idx, :]' * φ, Cv[idx, :]' * φ
            Q = [v[a, p] * o[i, p] for a in 1:nv, i in 1:no, p in axes(φ, 2)]
            Q = reshape(Q, nv * no, :)
            w = [ρ[p] < 1.0e-12 ? 0.0 : 2 * grid.weights[range[p]] * out.v2rho2[p] for p in axes(φ, 2)]
            K .+= Q * (w .* Q')
        end
        for j in 1:no, d in 1:nv, i in 1:no, a in 1:nv
            p, q = a + (i - 1) * nv, d + (j - 1) * nv
            K[p, q] += (p == q) * (ε[no + a] - ε[i]) + 2 * ovov[i, a, j, d] - cx * oovv[i, j, a, d]
        end
        return eigvals(Symmetric((K + K') / 2))[1:10]
    end
    lda = Molecule([Atom("O", zeros(3)), Atom("H", ANGSTROM_TO_BOHR .* [0.757, 0.586, 0.0]), Atom("H", ANGSTROM_TO_BOHR .* [-0.757, 0.586, 0.0])])
    pbe0 = Molecule([Atom("O", zeros(3)), Atom("H", ANGSTROM_TO_BOHR .* [0.75701483610432152, 0.0, 0.58593220669305246]), Atom("H", ANGSTROM_TO_BOHR .* [-0.75701483610432152, 0.0, 0.58593220669305246])])
    for (case, mol, basis, xc, cx) in (("water_tda_lda_sto3g", lda, "sto-3g", :lda, 0.0), ("water_tda_pbe0_631g", pbe0, "6-31g", :pbe0, 0.25))
        run = converged(mol; basis, xc)
        ref = reference_vector(case, "tda_energies")
        coarse, fine = oracle_matrix(run, xc, cx, 0), oracle_matrix(run, xc, cx, 1)
        bound = maximum(abs, coarse - fine) + 5.0e-7
        println("tda: oracle ", case, ", rebuilt − oracle ", coarse .- ref, ", bound ", bound)
        if xc === :lda
            @test maximum(abs, coarse - ref) <= bound
        else
            @test_broken maximum(abs, coarse - ref) <= bound
        end
        if xc === :lda
            own = [e.energy for e in states(run; nstates = 10)]
            println("tda: oracle ", case, ", ours − oracle ", own .- ref)
            @test maximum(abs, own - ref) <= bound
        end
    end
end
