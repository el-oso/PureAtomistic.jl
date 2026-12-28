# The nuclear derivatives of the polarizability and the Raman activities of `Response`: the second-order response against second
# differences of the density in a field, the derivatives against central differences of the polarizability over displaced
# geometries, the sum rules of rigid motions, molecules whose modes have none, and the oracle.

@testmodule RamanRef begin
    using QuantumEngine
    using QuantumEngine.SCF: SCFOptions, HartreeFock, KohnSham, PackedJK, RIJ, RIK, RIJK
    using QuantumEngine.DFT: resolve_functional, grid_level_spec
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.Response: polarizability, polarizability_gradient

    export TIGHT, evaluator, fd_gradient, ks_evaluator, residual, ks_cases, ALPHA_GRADIENT_FILE

    # At a commutator of 1e-10 the differences of H2 with PBE miss the derivative by 8e-10 a₀², at 1e-12 by 7e-12.
    const TIGHT = SCFOptions(; energy_tol = 2.0e-12, commutator_tol = 1.0e-11, density_tol = 1.0e-11, max_iterations = 300)
    evaluator(basis = "sto-3g"; path = PackedJK(), options = TIGHT, aux_basis = "def2-universal-jkfit") =
        Evaluator(HartreeFock(path), basis; scf_options = options, aux_basis)
    "The same with the functional `xc` on the grid of level 1."
    ks_evaluator(xc, basis = "sto-3g"; path = PackedJK(), options = TIGHT, aux_basis = "6-31g") =
        Evaluator(KohnSham(resolve_functional(Val(xc), Float64), path; grid = grid_level_spec(1)), basis; scf_options = options, aux_basis)

    "The file of the finite-difference reference of `ks_cases`, written by the item \"raman: reference of the alpha gradient\"."
    const ALPHA_GRADIENT_FILE = joinpath(@__DIR__, "data", "raman_alpha_gradient.toml")

    "The molecules, functionals, bases and paths of \"raman: ks gradient of alpha\" as `(label, molecule, functional, basis, path)`; `water` is the water molecule of the fixtures."
    function ks_cases(water)
        h2 = Molecule([Atom("H", [0.1, -0.2, -0.7]), Atom("H", [0.0, 0.3, 0.6])])
        h2p = Molecule(h2.atoms; charge = 1, multiplicity = 2)
        cation = Molecule(water.atoms; charge = 1, multiplicity = 2)
        aux = build_basis(h2, "6-31g")
        exact = (
            ("h2", h2, :pbe, "6-31g"), ("h2+", h2p, :pbe, "6-31g"), ("h2+", h2p, :tpss, "6-31g"), ("water", water, :lda, "sto-3g"),
            ("water", water, :tpss, "sto-3g"), ("water+", cation, :pbe0, "sto-3g"),
        )
        fitted = ((:pbe0, RIJ), (:pbe0, RIK), (:pbe0, RIJK), (:pbe, RIK), (:pbe, RIJK))
        return [
            [("$name $xc $basis PackedJK", mol, xc, basis, PackedJK()) for (name, mol, xc, basis) in exact];
            [("h2 $xc 6-31g $(nameof(P))", h2, xc, "6-31g", P(aux)) for (xc, P) in fitted]
        ]
    end

    "The residual of the reference: 1e-11, but 1e-10 with RIJ and RIK, whose exact half drops products below 1e-12 and reaches no less (`solve_response!`)."
    residual(m) = QuantumEngine.SCF._path_kind(m.jk) in (QuantumEngine.SCF.FIT_J, QuantumEngine.SCF.FIT_K) ? 1.0e-10 : 1.0e-11

    """
        fd_gradient(fd, ev, loose, mol; h = 5e-3, coords = all) -> (R, bound)

    `∂α/∂X` along the coordinates `coords` by central differences of `polarizability(ev, mol)`, solved to the `residual` of its path, whose error in `α_ij` for `i ≠ j` is of first
    order in it, over displaced geometries, `fd = (fd_reference, with_positions)`, and the
    change of the polarizability between `ev` and the evaluator `loose` as its error.
    """
    function fd_gradient(fd, ev, loose, mol; h = 5.0e-3, coords = 1:(3 * length(mol.atoms)))
        fd_reference, with_positions = fd
        X0 = [mol.atoms[c].position[k] for k in 1:3, c in eachindex(mol.atoms)]
        at(e, x, s) = (X = copy(X0); X[x] += s; Matrix(polarizability(e, with_positions(mol, X); tol = residual(ev.method), maxiter = 100)))
        D(s) = stack([(at(ev, x, s) - at(ev, x, -s)) / 2s for x in coords])
        δ = max(maximum(abs, at(ev, first(coords), h) - at(loose, first(coords), h)), 1.0e-12)
        return fd_reference(D(h), D(2h), D(4h), δ, h)
    end
end

# `∂²P/∂F_i∂F_j` against second differences of the converged density in a field, extrapolated from the steps h, 2h and 4h. Each density
# has the error δ, the largest change between two tolerances over the three field directions, and a second difference at the step s at most
# `4δ/s²`, which `fd_reference` takes as `(4δ/h)/s`.
@testitem "field response: second order" tags = [:checks] setup = [Fixtures, FDHessian, TDARef] begin
    using QuantumEngine.SCF: run_scf, RestrictedReference, UnrestrictedReference, HartreeFock, PackedJK, WithField, ResponseWorkspace, SCFOptions
    using QuantumEngine.Response: cphf_electric, field_second_order, FIELD_PAIRS
    using StaticArrays: SVector
    water = Fixtures.water()
    cation = Molecule(water.atoms; charge = 1, multiplicity = 2)
    for (ref, mol) in ((RestrictedReference(), water), (UnrestrictedReference(), cation))
        r, b, _, bs = run = converged(mol; ref)
        rws = ResponseWorkspace(r, b; nrhs = 6, memory_limit_bytes = 2^30)
        second = field_second_order(rws, cphf_electric(run...; tol = 1.0e-10), r; tol = 1.0e-10)
        close(rws)
        o(e) = SCFOptions(; energy_tol = e, commutator_tol = 50e, density_tol = 50e, max_iterations = 300)
        # The runs of the error estimate at the smallest step are among those of the differences.
        densities = Dict{Any, Matrix{Float64}}()
        P(F, e = 2.0e-12) = get!(() -> reduce(vcat, run_scf(ref, mol, bs, WithField(HartreeFock(PackedJK()), SVector{3}(F)); options = o(e)).density), densities, (F, e))
        u(i) = Float64.(1:3 .== i)
        P0 = reduce(vcat, r.density)
        h = 4.0e-3
        # Two runs that stop at the same iteration differ by nothing; the rounding of a density of `nao` functions is left.
        δ = max(maximum(maximum(abs, P(h * u(i)) - P(h * u(i), 1.0e-11)) for i in 1:3), bs.nao * eps() * maximum(abs, P0))
        for (k, (i, j)) in enumerate(FIELD_PAIRS)
            D(s) = i == j ? (P(s * u(i)) - 2P0 + P(-s * u(i))) / s^2 :
                (P(s * (u(i) + u(j))) - P(s * (u(i) - u(j))) - P(s * (u(j) - u(i))) + P(-s * (u(i) + u(j)))) / 4s^2
            R, bound = FDHessian.fd_reference(D(h), D(2h), D(4h), 4δ / h, h)
            A = reduce(vcat, map(p -> p[:, :, k], second.P))
            println("field response: ", (i, j), ", largest difference ", maximum(abs, A - R), ", bound ", maximum(bound), ", largest value ", maximum(abs, A))
            @test all(abs.(A - R) .<= bound)
            # A wrong sign or factor of one term changes the matrix by the order of its size.
            @test maximum(bound) <= 1.0e-3 * maximum(abs, A)
        end
    end
end

@testitem "raman: gradient of alpha" setup = [Fixtures, FDHessian, RamanRef] begin
    using QuantumEngine.Response: polarizability_gradient
    using QuantumEngine.SCF: SCFOptions
    fd = (FDHessian.fd_reference, FDHessian.with_positions)
    ev, loose = evaluator("6-31g"), evaluator("6-31g"; options = SCFOptions(; energy_tol = 1.0e-11, commutator_tol = 1.0e-9, density_tol = 1.0e-9))
    mol = Molecule([Atom("H", [0.1, -0.2, -0.7]), Atom("H", [0.0, 0.3, 0.6])])
    dα = polarizability_gradient(ev, mol; tol = 1.0e-10)
    R, bound = fd_gradient(fd, ev, loose, mol)
    println("raman: h2, largest difference ", maximum(abs, dα - R), ", bound ", maximum(bound), ", largest value ", maximum(abs, dα))
    @test all(abs.(dα - R) .<= bound)
    @test maximum(bound) <= 1.0e-4 * maximum(abs, dα)
    @test dα == permutedims(dα, (2, 1, 3))
end

@testitem "raman: gradient of alpha, water and an open shell" tags = [:checks] setup = [Fixtures, FDHessian, RamanRef] begin
    using QuantumEngine.Response: polarizability_gradient
    using QuantumEngine.SCF: SCFOptions
    fd = (FDHessian.fd_reference, FDHessian.with_positions)
    ev, loose = evaluator(), evaluator(; options = SCFOptions(; energy_tol = 1.0e-11, commutator_tol = 1.0e-9, density_tol = 1.0e-9))
    water = Fixtures.water()
    # H3O+ and NH3+ are distorted, so no element vanishes by symmetry. The response of OH to a field across its axis is not defined (its π hole turns
    # freely), so the open shells are the cations.
    for mol in (water, Molecule(water.atoms; charge = 1, multiplicity = 2), Fixtures.h3o_plus(), Fixtures.nh3_cation())
        dα = polarizability_gradient(ev, mol; tol = 1.0e-10)
        R, bound = fd_gradient(fd, ev, loose, mol)
        println("raman: ", length(mol.atoms), " atoms, charge ", mol.charge, ", largest difference ", maximum(abs, dα - R), ", bound ", maximum(bound), ", largest value ", maximum(abs, dα))
        @test all(abs.(dα - R) .<= bound)
        @test maximum(bound) <= 1.0e-3 * maximum(abs, dα)
    end
end

# The density-fitted paths, whose integrals the derivative follows: each term of the two-electron energy is fitted or exact as the path has it. The
# auxiliary set 6-31G has a well-conditioned metric, of which the fit discards nothing; with the fitting sets the discarded part, which the derivative
# leaves out as the gradient does (docs/src/gradients.md), is seen at 5e-8 a₀².
@testitem "raman: gradient of alpha, fitted paths" tags = [:checks] setup = [Fixtures, FDHessian, RamanRef] begin
    using QuantumEngine.Response: polarizability_gradient
    using QuantumEngine.SCF: RIJ, RIK, RIJK, SCFOptions
    fd = (FDHessian.fd_reference, FDHessian.with_positions)
    water = Fixtures.water()
    cation = Molecule(water.atoms; charge = 1, multiplicity = 2)
    for (mol, paths) in ((water, (RIJ, RIK, RIJK)), (cation, (RIJK,))), P in paths
        path, aux_basis = P(build_basis(mol, "6-31g")), "6-31g"
        ev, loose = evaluator(; path, aux_basis), evaluator(; path, aux_basis, options = SCFOptions(; energy_tol = 1.0e-11, commutator_tol = 1.0e-9, density_tol = 1.0e-9))
        dα = polarizability_gradient(ev, mol; tol = 1.0e-10)
        R, bound = fd_gradient(fd, ev, loose, mol)
        println("raman: ", nameof(P), " charge ", mol.charge, ", largest difference ", maximum(abs, dα - R), ", bound ", maximum(bound), ", largest value ", maximum(abs, dα))
        @test all(abs.(dα - R) .<= bound)
        @test maximum(bound) <= 1.0e-3 * maximum(abs, dα)
    end
end

# The closed-shell case of the next item along the coordinate of the largest derivative; the sum over the atoms tests the others.
@testitem "raman: ks h2" setup = [Fixtures, FDHessian, RamanRef] begin
    using QuantumEngine.Response: polarizability_gradient
    using QuantumEngine.SCF: SCFOptions
    h2 = Molecule([Atom("H", [0.1, -0.2, -0.7]), Atom("H", [0.0, 0.3, 0.6])])
    ev, loose = ks_evaluator(:pbe, "6-31g"), ks_evaluator(:pbe, "6-31g"; options = SCFOptions(; energy_tol = 1.0e-11, commutator_tol = 1.0e-9, density_tol = 1.0e-9))
    dα = polarizability_gradient(ev, h2; tol = 1.0e-10)
    R, bound = fd_gradient((FDHessian.fd_reference, FDHessian.with_positions), ev, loose, h2; coords = 6:6)
    println("raman: ks h2, largest difference ", maximum(abs, dα[:, :, 6:6] - R), ", bound ", maximum(bound), ", largest value ", maximum(abs, dα))
    @test all(abs.(dα[:, :, 6:6] - R) .<= bound)
    @test maximum(bound) <= 1.0e-3 * maximum(abs, dα)
    @test maximum(abs, dα[:, :, 1:3] + dα[:, :, 4:6]) <= 1.0e-8 * maximum(abs, dα)
end

# Kohn–Sham: the moving grid, the potential and its field derivatives, and the exchange fraction, for each family, open shells, a spin channel without electrons (H2+), and
# a hybrid and a pure functional on the fitted paths, which form exchange with the fraction of the functional or not at all.
@testitem "raman: ks gradient of alpha" tags = [:checks] setup = [Fixtures, RamanRef] begin
    using QuantumEngine.Response: polarizability_gradient
    using TOML
    stored = TOML.parsefile(RamanRef.ALPHA_GRADIENT_FILE)
    cases = RamanRef.ks_cases(Fixtures.water())
    @test sort!([label for (label, _...) in cases]) == sort!(collect(keys(stored)))
    for (label, mol, xc, basis, path) in cases
        dα = polarizability_gradient(ks_evaluator(xc, basis; path), mol; tol = 1.0e-10)
        R, bound = (reshape(Vector{Float64}(stored[label][k]), size(dα)) for k in ("reference", "bound"))
        println("raman: ks ", label, ", largest difference ", maximum(abs, dα - R), ", bound ", maximum(bound), ", largest value ", maximum(abs, dα))
        @test all(abs.(dα - R) .<= bound)
        @test maximum(bound) <= 1.0e-3 * maximum(abs, dα)
    end
end

# The finite-difference reference of the item above: central differences of the polarizability over every displaced coordinate, extrapolated
# from the steps h, 2h and 4h with the bound of `fd_reference`. It takes about 20 minutes, so it runs only when named
# (`QUANTUMENGINE_TEST_ITEMS="raman: reference of the alpha gradient"`) and writes `test/data/raman_alpha_gradient.toml`; run it again
# when the SCF or the response solver changes the polarizability beyond the bound.
@testitem "raman: reference of the alpha gradient" tags = [:reference] setup = [Fixtures, FDHessian, RamanRef] begin
    using TOML
    fd = (FDHessian.fd_reference, FDHessian.with_positions)
    out = Dict{String, Any}()
    for (label, mol, xc, basis, path) in RamanRef.ks_cases(Fixtures.water())
        ev, loose = ks_evaluator(xc, basis; path), ks_evaluator(xc, basis; path, options = SCFOptions(; energy_tol = 1.0e-11, commutator_tol = 1.0e-9, density_tol = 1.0e-9))
        R, bound = fd_gradient(fd, ev, loose, mol)
        out[label] = Dict("size" => collect(size(R)), "reference" => vec(R), "bound" => vec(bound))
    end
    open(RamanRef.ALPHA_GRADIENT_FILE, "w") do io
        println(io, "# Finite differences of the polarizability for \"raman: ks gradient of alpha\"; written by \"raman: reference of the alpha gradient\".")
        TOML.print(io, out; sorted = true)
    end
    @test isfile(RamanRef.ALPHA_GRADIENT_FILE)
end

# The points of the grid move with the atoms and their weights change. A translation leaves α unchanged; the terms of the weights sum to zero over the atoms
# by themselves, so what shows them is the derivative without them, which misses the finite differences.
@testitem "raman: ks translation" tags = [:checks] setup = [Fixtures, RamanRef] begin
    using TOML
    using QuantumEngine.Response: Response, polarizability_gradient
    using QuantumEngine.DFT: xc_gradient_field!
    using QuantumEngine.SCF: SCFOptions, SCFState, resume_scf, RestrictedReference
    mol = Molecule([Atom("H", [0.1, -0.2, -0.7]), Atom("H", [0.0, 0.3, 0.6])])
    ev = ks_evaluator(:pbe, "6-31g")
    dα = polarizability_gradient(ev, mol; tol = 1.0e-10)
    moved(A) = maximum(abs(sum(A[i, j, 3(a - 1) + k] for a in 1:2)) for i in 1:3, j in 1:3, k in 1:3)
    @test moved(dα) <= 1.0e-8 * maximum(abs, dα)
    # Every term is invariant by itself, so this holds for wrong response matrices too; the finite differences below test those.
    # The same derivatives without the weight terms, which the field kernel keeps apart.
    bs = build_basis(mol, "6-31g")
    st = SCFState(RestrictedReference(), mol, bs, ev.method; options = TIGHT)
    scf = resume_scf(st)
    op = Response.ResponseOperator(scf, st.builder, mol, bs; nmax = 6)
    fr = Response.cphf_electric(scf, st.builder, mol, bs; tol = 1.0e-10)
    V = Response._second_potential(st.builder.xc, scf, fr, ev, mol, bs)
    second = Response.field_second_order(op.rws, fr, scf; tol = 1.0e-10, potential = V)
    close(op)
    ws = Response._field_kernel(st.builder.xc.ws, bs, mol, 1, 1, 2^30)
    xc_gradient_field!(zeros(2, 3, 6), ws, scf.density[1], fr.P[1], second.P[1])
    weights = ws.gradient[:, :, :, 2]
    without = copy(dα)
    for (q, (i, j)) in enumerate(Response.FIELD_PAIRS), a in 1:2, k in 1:3
        without[i, j, 3(a - 1) + k] += weights[a, k, q]
        i == j || (without[j, i, 3(a - 1) + k] += weights[a, k, q])
    end
    @test moved(without) <= 1.0e-8 * maximum(abs, dα)
    # The finite differences of "raman: ks gradient of alpha" for this molecule and functional.
    stored = TOML.parsefile(RamanRef.ALPHA_GRADIENT_FILE)["h2 pbe 6-31g PackedJK"]
    R, bound = (reshape(Vector{Float64}(stored[k]), size(dα)) for k in ("reference", "bound"))
    @test all(abs.(dα - R) .<= bound)
    @test maximum(abs, without - R) > 100 * maximum(bound)
end

# Float32 with a functional, whose third derivatives overflow at small densities and are dropped there: against Float64 at the same residual.
@testitem "raman: ks float32" tags = [:checks] setup = [Fixtures, RamanRef] begin
    using QuantumEngine.Response: polarizability_gradient
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.SCF: SCFOptions, KohnSham, PackedJK
    using QuantumEngine.DFT: resolve_functional, grid_level_spec
    water = Fixtures.water()
    single = Molecule([Atom(a.symbol, Float32.(a.position)) for a in water.atoms])
    for xc in (:pbe, :tpss)
        a = polarizability_gradient(ks_evaluator(xc), water)
        b = polarizability_gradient(Evaluator(KohnSham(resolve_functional(Val(xc), Float32), PackedJK(); grid = grid_level_spec(1)), "sto-3g"; scf_options = SCFOptions{Float32}()), single)
        println("raman: ks float32 ", xc, ", relative difference ", maximum(abs, a - b) / maximum(abs, a))
        @test eltype(b) === Float32
        # The solves stop at a relative residual of √eps/2 = 1.7e-4.
        @test maximum(abs, a - b) <= 1.0e-3 * maximum(abs, a)
    end
end

# A translation leaves α unchanged. A rotation by the generator `K` (`K r = n × r`) turns it: `Σ_a ∂α/∂R_a · (K R_a) = K α + α Kᵀ`.
# Both hold to the relative residual of the solves.
@testitem "raman: rigid motions" setup = [Fixtures, RamanRef] begin
    using QuantumEngine.Response: polarizability, polarizability_gradient
    ev = evaluator()
    mol = Fixtures.water()
    dα, α = polarizability_gradient(ev, mol; tol = 1.0e-10), polarizability(ev, mol)
    scale = maximum(abs, dα)
    for k in 1:3
        @test maximum(abs, sum(dα[:, :, 3(a - 1) + k] for a in 1:3)) <= 1.0e-8 * scale
        n = Float64.(1:3 .== k)
        K = [0 -n[3] n[2]; n[3] 0 -n[1]; -n[2] n[1] 0]
        turned = sum(dα[:, :, 3(a - 1) + c] * (K * mol.atoms[a].position)[c] for a in 1:3, c in 1:3)
        @test maximum(abs, turned - (K * α + α * K')) <= 1.0e-8 * scale
    end
    @test scale > 1
end

# The oracle's activities at the minimum of water come from nested central differences (`spectroscopy/raman.rs:31-104`): the dipole moment in
# fields of ±0.001 a.u., at displacements of ±0.01 bohr √amu along each mode of the average atomic weights. The same differences taken with our own
# runs give the activities the oracle's steps lead to. They agree with the analytic ones to 1e-5, and the b₂ mode with the oracle to its printed
# digits. The two a₁ modes differ by 1.3e-3 and −2.6e-4. A rotation of two orthonormal modes into each other, which the oracle's numerical Hessian can
# leave, changes each activity and not their sum. The sums agree; and the angle 1.45e-3 that the activities give moves our infrared intensities of the
# same two modes, by 0.052 km/mol each, to the oracle's, which enter the angle nowhere.
@testitem "raman: oracle" tags = [:checks] setup = [Fixtures, FDHessian, OracleHarness, RamanRef] begin
    using QuantumEngine.Response: polarizability_gradient, raman_activities
    using QuantumEngine.Vibrations: hessian, analyze, ir_intensities, VibrationalAnalysis
    using QuantumEngine.SCF: run_scf, RestrictedReference, WithField, HartreeFock, PackedJK, dipole_moment
    using QuantumEngine.Integrals: dipole
    using StaticArrays: SVector
    using .OracleHarness: reference_vector, tolerance
    case = "water_rhf_sto3g_spectroscopy"
    ev, mol = evaluator(), Fixtures.water_rhf_sto3g_min()
    hr = hessian(ev, mol)
    modes = analyze(hr, mol; average_masses = true)
    dα = polarizability_gradient(ev, mol)
    S = raman_activities(dα, modes)
    X0 = [mol.atoms[c].position[k] for k in 1:3, c in eachindex(mol.atoms)]
    function α(X)
        moved = FDHessian.with_positions(mol, X)
        bs = build_basis(moved, "sto-3g")
        μ(F) = collect(dipole_moment(run_scf(RestrictedReference(), moved, bs, WithField(HartreeFock(PackedJK()), SVector{3}(F)); options = TIGHT), dipole(bs), moved))
        return reduce(hcat, [(μ(1.0e-3 .* (1:3 .== j)) - μ(-1.0e-3 .* (1:3 .== j))) / 2.0e-3 for j in 1:3])
    end
    weights = [1 / sqrt(modes.masses[c]) for k in 1:3, c in eachindex(mol.atoms)]
    # `raman_activities` contracts with `q_xm/√m_x`, so a derivative along mode `m` is entered through its pseudo-inverse direction.
    nested = map(axes(modes.modes, 2)) do m
        q = reshape(modes.modes[:, m], 3, :)
        d = (α(X0 .+ 0.01 .* q .* weights) - α(X0 .- 0.01 .* q .* weights)) / 0.02
        dx = stack([d .* (modes.modes[x, m] * sqrt(modes.masses[cld(x, 3)])) for x in 1:9])
        raman_activities(dx, modes)[m]
    end
    ref = reference_vector(case, "raman_activities")
    println("raman: oracle ", ref, ", analytic ", S, ", the oracle's steps ", nested, ", oracle / nested − 1 ", ref ./ nested .- 1, ", nested / analytic − 1 ", nested ./ S .- 1)
    @test maximum(abs, nested ./ S .- 1) <= 2.0e-5
    # The activities of the same run in full precision (docs/src/response.md); the sum of the first two does not depend on the angle between them.
    full = [9.277478, 47.799732, 21.550902]
    @test all(abs.(full .- ref) .<= 5.0e-5)
    @test abs(sum(full[1:2]) - sum(nested[1:2])) <= 1.0e-5 * sum(full[1:2])
    @test abs(full[3] - nested[3]) <= 1.0e-5 * full[3]
    turned(θ) = begin
        q = copy(modes.modes)
        q[:, 1], q[:, 2] = cos(θ) .* modes.modes[:, 1] .+ sin(θ) .* modes.modes[:, 2], cos(θ) .* modes.modes[:, 2] .- sin(θ) .* modes.modes[:, 1]
        VibrationalAnalysis{Float64}(modes.frequencies_cm, q, modes.reduced_masses, modes.masses, modes.linear, modes.tr_eigenvalues, modes.projected_hessian)
    end
    slope = (raman_activities(dα, turned(1.0e-5))[1] - raman_activities(dα, turned(-1.0e-5))[1]) / 2.0e-5
    θ = (full[1] - S[1]) / slope
    ir, ir_turned = ir_intensities(hr, modes), ir_intensities(hr, turned(θ))
    println("raman: oracle, angle ", θ, ", infrared intensities ", ir, ", turned ", ir_turned, ", oracle ", reference_vector(case, "ir_intensities"))
    # Of the shift of 0.052 at most 8e-4 stay, the difference of the two programs' dipole derivatives (ours analytic, the oracle's by finite steps).
    @test maximum(abs, ir_turned[1:2] - reference_vector(case, "ir_intensities")[1:2]) <= 1.0e-3
    @test maximum(abs, ir[1:2] - reference_vector(case, "ir_intensities")[1:2]) > 0.05
    @test maximum(abs, S ./ ref .- 1) <= tolerance(case, "raman_activities")
end

# The oracle's activities of water PBE/6-31G by the same nested differences as for Hartree–Fock, at a geometry that is not a minimum of ours. Its
# polarizability differs from ours by up to 5.4e-3 a₀³, mostly because it drops orbitals of small value on the grid ("polarizability: oracle, pbe").
@testitem "raman: ks oracle" tags = [:checks] setup = [Fixtures, OracleHarness, RamanRef] begin
    using QuantumEngine.Response: polarizability_gradient, raman_activities
    using QuantumEngine.Vibrations: hessian, analyze
    using .OracleHarness: reference_vector
    s = 1 / 0.529177210903
    mol = Molecule([Atom("O", zeros(3)), Atom("H", s .* [0.75701483610432152, 0.0, 0.58593220669305246]), Atom("H", s .* [-0.75701483610432152, 0.0, 0.58593220669305246])])
    ev = ks_evaluator(:pbe, "6-31g")
    modes = analyze(hessian(ev, mol), mol; average_masses = true)
    S = raman_activities(polarizability_gradient(ev, mol), modes)
    ref = reference_vector("water_pbe_631g_spectroscopy", "raman_activities")
    println("raman: ks oracle ", ref, ", ours ", S, ", relative differences ", ref ./ S .- 1, ", frequencies ", modes.frequencies_cm)
    # The symmetric modes; measured −4.2e-4 and −4.7e-3 relative.
    @test maximum(abs, ref[1:2] ./ S[1:2] .- 1) <= 1.0e-2
    # The antisymmetric stretch, which no other mode mixes with: 43.05 of the oracle, 39.06 here (docs/src/parity.md).
    @test_broken abs(ref[3] / S[3] - 1) <= 1.0e-2
end

# N2 has one mode and it is active; of the four modes of CO2 only the symmetric stretch is.
@testitem "raman: selection rules" tags = [:checks] setup = [Fixtures, RamanRef] begin
    using QuantumEngine.Response: polarizability_gradient, raman_activities
    using QuantumEngine.Vibrations: hessian, analyze
    using QuantumEngine.SCF: SCFOptions
    # Carbon dioxide does not resolve the commutator of `TIGHT`.
    ev = evaluator(; options = SCFOptions(; energy_tol = 2.0e-12, commutator_tol = 1.0e-10, density_tol = 1.0e-10, max_iterations = 300))
    n2 = Molecule([Atom("N", [0.0, 0.0, -1.07]), Atom("N", [0.0, 0.0, 1.07])])
    S = raman_activities(polarizability_gradient(ev, n2; tol = 1.0e-10), analyze(hessian(ev, n2), n2))
    @test length(S) == 1 && S[1] > 1
    co2 = Fixtures.co2()
    va = analyze(hessian(ev, co2), co2)
    S = raman_activities(polarizability_gradient(ev, co2; tol = 1.0e-10), va)
    @test length(S) == 4
    stretch = argmax(S)
    println("raman: co2 ", va.frequencies_cm, " ", S)
    @test S[stretch] > 1
    # An activity is quadratic in the derivative, whose relative error is that of the solves.
    @test all(k -> k == stretch || S[k] <= 1.0e-14 * S[stretch], 1:4)
end

@testitem "raman: errors" setup = [Fixtures, RamanRef] begin
    using QuantumEngine.Response: polarizability_gradient, raman_activities
    using QuantumEngine.Vibrations: hessian, analyze
    using QuantumEngine.SCF: KohnShamWord, PackedJK, HartreeFock
    using QuantumEngine.Gradients: Evaluator
    mol = Fixtures.h2()
    va = analyze(hessian(evaluator(), mol), mol)
    @test_throws "response: the polarizability derivatives are 3×3×3, the analysis needs 3×3×6" raman_activities(zeros(3, 3, 3), va)
    @test_throws "not implemented (10 §Raman)" polarizability_gradient(Evaluator(KohnShamWord(1, PackedJK()), "sto-3g"), mol)
    @test_throws "response: the polarizability derivatives need" polarizability_gradient(Evaluator(HartreeFock(PackedJK()), "sto-3g"; memory_limit_bytes = 1000), mol)
    # A diagonal and an off-diagonal derivative by hand: one mode of H2 along z, both atoms of mass m moving by ∓1/√2.
    dα = zeros(3, 3, 6)
    dα[3, 3, 3], dα[3, 3, 6] = -1.0, 1.0
    dα[1, 2, 3] = dα[2, 1, 3] = -0.5
    dα[1, 2, 6] = dα[2, 1, 6] = 0.5
    m = va.masses[1]
    d = sqrt(2) / sqrt(m) * 0.529177210903^2
    @test only(raman_activities(dα, va)) ≈ 45 * (d / 3)^2 + 7 * (d^2 + 3 * (d / 2)^2) rtol = 1.0e-10
end
