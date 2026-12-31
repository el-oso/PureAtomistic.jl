# The calls whose compiled specializations the StrictMode gates judge. `check.jl` includes this file
# in a child process that loads only the package, so no test fixture adds a specialization of its
# own.
using QuantumEngine
using QuantumEngine.Errors: @msg
using StaticArrays: SVector, SMatrix
using LinearAlgebra: Symmetric, I
using PureTaylor: Taylor
using Random: Xoshiro

# Every error type that holds a message and `InputWarning`, each built from a plain message and
# from an interpolated one, rendered into an `IOBuffer` (`showerror` for the errors, `show` for the warning); then the
# element lookups and radius accessors of `Units`; then the atom and molecule constructors, the
# electron counts and the nuclear repulsion of `System` in Float64 and Float32; then the xyz
# writer and the xyz, PDB and CIF readers of `IO`; then the formatters and the logger of `IO`; then
# the Molden writer and reader and the Q-CHK container of `IO`; then the input types and the word
# lookups of `Input`; then the `.inp` parser; then the structured readers; then `parse_input` on a
# file of each format; then the shell geometry and the basis types of `Basis` in Float64 and
# Float32; then the `.gbs` and ECP JSON readers; then the basis names, the search path and the file
# lookup; then the molecular basis; then the Boys function of `Integrals` and erf and erfc of
# `Integrals.Special` in Float64 and Float32; then the Hermite coefficients, the shell-pair data and
# the Hermite Coulomb table of `Integrals` in Float64 and Float32; then the one-electron matrices
# and the core Hamiltonian of `Integrals` in Float64 and Float32; then the dipole, angular-momentum
# and ESP matrices of `Integrals` in Float64 and Float32; then the integral thresholds, the ERI
# engine, the shell-quartet ERIs and the Schwarz bounds of `Integrals` in Float64 and Float32; then the
# integral-direct J and K of `Integrals`, serial and threaded, and the threaded one-electron matrices,
# in Float64 and Float32; then the packed ERI store and its J and K, density fitting, and the MO
# transforms, in Float64 and Float32; then the second derivatives of `Integrals` in Float64; then the
# functional registry of `DFT`, with `FunctionalUnavailable`, in Float64 and Float32; then the
# options of `SCF`, their errors and the tolerance floors, and the result types and their densities,
# in Float64 and Float32; then the symmetric eigensolver of `SCF`, with matrix and view arguments and
# its errors, in Float64 and Float32; then the orthogonalizer, the Roothaan solve, the occupations,
# the density and the guesses of `SCF`, with matrix and view arguments and their errors, in Float64
# and Float32; then DIIS of `SCF`, with matrix and view arguments and its errors, in Float64 and
# Float32; then the Hartree–Fock Fock builders of `SCF`, packed and integral-direct, serial and
# threaded, with matrix and view arguments and their errors, in Float64 and Float32; then the
# density-fitted Fock builders of `SCF` and their runs, in Float64 and Float32; then the result type, the
# nuclear-repulsion gradient, the energy-weighted density and the one-electron and Pulay gradients of
# `Gradients`, on matrices and views, with their errors, in Float64 and Float32.
# One unrestricted state with the guess `g`: the loop, one more iteration, the stop predicate and the
# spin contamination with `S` as a matrix and a view. A function of its own, so that each call compiles
# for concrete argument types.
# The populations and the dipole moment of the result `r` on `bs` and `mol`, with `S`, `S½` and the
# dipole matrices as matrices and views, and their errors. A function of its own, called through
# `invokelatest`, so that each call is inferred and compiled for concrete argument types only.
function population_run(r, S::Matrix{T}, bs, mol) where {T}
    SCFm = QuantumEngine.SCF
    n = size(S, 1)
    Sh = sqrt(S)
    D = QuantumEngine.Integrals.dipole(bs)
    v(A) = view(A, 1:n, 1:n)
    for A in (S, v(S))
        SCFm.population(SCFm.Mulliken(), r, A, bs, mol)
        SCFm.population(SCFm.Lowdin(), r, A, bs, mol)
    end
    SCFm.population(SCFm.OracleDDAPC(), r, bs, mol)
    for kind in (SCFm.CHELPG(; spacing = 0.8, radii = :bondi), SCFm.MerzKollman(; density = 0.3, scales = (1.4, 1.8), radii = fill(1.4, length(mol.atoms))))
        x = SCFm.esp_points(kind, mol)
        SCFm.esp_charges(kind, r, bs, mol; nworkers = min(2, Threads.nthreads(:default)))
        SCFm.esp_charges(view(x, :, :), r, bs, mol; restraint = (0.0005, 0.1, false), equal = [[1, 2]], fixed = [3 => 0.1])
    end
    m32 = Molecule([Atom(a.symbol, T.(a.position)) for a in mol.atoms]; charge = mol.charge, multiplicity = mol.multiplicity)
    foreach(m -> SCFm.esp_points(SCFm.CHELPG(; spacing = 0.8), m), (mol, m32))
    SCFm.esp_charges(SCFm.MerzKollman(), r, bs, m32)
    for f in (
            () -> SCFm.CHELPG(; spacing = -1), () -> SCFm.CHELPG(; radii = :sas), () -> SCFm.MerzKollman(; scales = ()),
            () -> SCFm.esp_points(SCFm.CHELPG(; radii = [1.0]), mol), () -> SCFm.esp_charges(zeros(3, 0), r, bs, mol),
            () -> SCFm.esp_charges(SCFm.MerzKollman(), r, bs, mol; equal = [[1, 9]]),
        )
        try
            f()
        catch
        end
    end
    SCFm.population(SCFm.Bloechl(T(12)), r, bs, mol)
    SCFm.population(SCFm.DDAPC(SVector{3, T}(12, 13, 14); num_gauss = 2), r, bs, mol)
    SCFm.dipole_moment(r, D, mol)
    SCFm.dipole_moment(r, map(v, D), mol)
    SCFm.dipole_moment(r, D, mol; origin = SVector{3, T}(1, 0, 0))
    for f in (
            () -> SCFm.population(SCFm.Mulliken(), r, zeros(T, 2, 2), bs, mol),
            () -> SCFm.population(SCFm.Lowdin(), r, fill(T(NaN), n, n), bs, mol),
            () -> SCFm.population(SCFm.Mulliken(), r, S, bs, Molecule(mol.atoms[1:1])),
            () -> SCFm.dipole_moment(r, (D[1], D[2], zeros(T, 2, 2)), mol),
            () -> SCFm.population(SCFm.Bloechl(T(1)), r, bs, mol),
        )
        try
            f()
        catch e
            (e isa DimensionMismatch || e isa QuantumEngine.NumericalError) || rethrow()
        end
    end
    return nothing
end

function unrestricted_run(mol, bs, m, o, g, lg, S)
    SCFm = QuantumEngine.SCF
    U = SCFm.UnrestrictedReference()
    n = size(S, 1)
    st = SCFm.SCFState(U, mol, bs, m; options = o, guess = g)
    r = SCFm.resume_scf(st; logger = lg, cancel = Threads.Atomic{Bool}(false))
    SCFm.scf_step!(st)
    SCFm._converged(r.history, o, U)
    close(st)
    SCFm.spin_contamination(r, S)
    SCFm.spin_contamination(r, view(S, 1:n, 1:n))
    return nothing
end

# The restricted open-shell run of `mol` on `m`: `SCFState`, `resume_scf`, one more `scf_step!`, the
# stop predicate, `close`, the spin contamination, and the guesses and options it refuses.
function restricted_open_run(mol, bs, m, o, g, lg, S)
    SCFm = QuantumEngine.SCF
    RO = SCFm.RestrictedOpenReference()
    st = SCFm.SCFState(RO, mol, bs, m; options = o, guess = g)
    r = SCFm.resume_scf(st; logger = lg, cancel = Threads.Atomic{Bool}(false))
    SCFm.scf_step!(st)
    SCFm._converged(r.history, o, RO)
    close(st)
    SCFm.spin_contamination(r, S)
    SCFm.total_density(r)
    SCFm.alpha_density(r)
    SCFm.beta_density(r)
    return nothing
end

# The density-fitted Fock builders of `SCF` (RI-J, RI-J+RI-K, RI-K) in `T` on the vendored
# oracle-def2-svp-jkfit: `fock!` with one and two densities, on matrices and on views,
# `exact_exchange`, `on_iteration!`, `close`, a restricted and an unrestricted run, and the errors
# of each. A function of its own, called once per `T`, so that each call compiles for concrete
# argument types.
function ri_builder_run(::Type{T}, water, data) where {T}
    SCFm = QuantumEngine.SCF
    Integrals = QuantumEngine.Integrals
    orc = [joinpath(pkgdir(QuantumEngine), "test", "oracle", "basis")]
    bs = build_basis(water, "6-31g", T; paths = data)
    build_basis(water, QuantumEngine.Basis.BasisFile("6-31g"; paths = data), T)
    aux = build_basis(water, "oracle-def2-svp-jkfit", T; paths = orc)
    n = bs.nao
    S, H = Integrals.overlap(bs), Integrals.core_hamiltonian(bs, water)
    P = Matrix{T}(undef, n, n)
    C = Matrix{T}(undef, n, n)
    for j in 1:n, i in 1:n
        P[i, j] = T(1) / (i + j)
        C[i, j] = i == j ? one(T) : zero(T)
    end
    occ, occ1 = [T(k <= 5 ? 2 : 0) for k in 1:n], [T(k <= 5 ? 1 : 0) for k in 1:n]
    refs = (SCFm.RestrictedReference(), SCFm.UnrestrictedReference())
    for path in (SCFm.RIJ(aux), SCFm.RIJK(aux), SCFm.RIK(aux)), ref in refs
        ri_builder_calls(SCFm.HartreeFock(path), ref, bs, water, S, H, P, C, occ, occ1)
    end
    for m in (SCFm.HartreeFock(SCFm.DirectJK()), SCFm.HartreeFock(SCFm.RIJK(aux))), ref in refs
        field_builder_calls(m, ref, bs, water, S, H, P, C, occ, occ1)
    end
    bsd = build_basis(water, "6-31g*", T; paths = data)
    for m in (SCFm.HartreeFock(SCFm.DirectJK()), SCFm.HartreeFock(SCFm.RIJK(aux))), ref in refs
        hubbard_builder_calls(m, ref, bsd, water)
    end
    o = T === Float64 ? SCFm.SCFOptions(energy_tol = 1.0e-8) : SCFm.SCFOptions{Float32}()
    st = SCFm.SCFState(refs[1], water, bs, SCFm.HartreeFock(SCFm.RIJK(aux)); options = o)
    SCFm.resume_scf(st; logger = QuantumEngine.IO.Logger(devnull, devnull), cancel = Threads.Atomic{Bool}(false))
    SCFm.scf_step!(st)
    close(st)
    cation = Molecule(water.atoms; charge = 1, multiplicity = 2)
    SCFm.run_scf(refs[1], water, bs, SCFm.HartreeFock(SCFm.RIJK(aux)); options = o, guess = SCFm.SADGuess())
    SCFm.run_scf(refs[2], cation, bs, SCFm.HartreeFock(SCFm.RIJK(aux)); options = o, guess = SCFm.SADGuess(; spins = [1, 0, 0]))
    SCFm.run_scf(refs[2], cation, bs, SCFm.HartreeFock(SCFm.RIJ(aux)); options = o)
    SCFm.run_scf(refs[2], cation, bs, SCFm.HartreeFock(SCFm.RIK(aux)); options = o)
    og = T === Float64 ? SCFm.SCFOptions(max_iterations = 200, energy_tol = 1.0e-8) : SCFm.SCFOptions{Float32}(max_iterations = 200)
    for path in (SCFm.DirectJK(), SCFm.PackedJK(), SCFm.RIJ(aux), SCFm.RIJK(aux), SCFm.RIK(aux)), ref in refs
        two_electron_gradient_run(path, ref, ref isa SCFm.RestrictedReference ? water : cation, bs, og)
    end
    for ref in refs
        ks_gradient_run(ref, ref isa SCFm.RestrictedReference ? water : cation, bs, og, T)
    end
    for mol in (water, cation)
        evaluator_run(SCFm.HartreeFock(SCFm.DirectJK()), mol, og)
    end
    T === Float64 && evaluator_run(SCFm.HartreeFock(SCFm.RIJK(aux)), water, og)
    ks = SCFm.KohnSham(QuantumEngine.DFT.resolve_functional(Val(:pbe0), T), SCFm.PackedJK())
    for mol in (water, cation)
        evaluator_run(ks, mol, og)
    end
    return nothing
end

# The evaluator on `mol` twice (the second call starts from the first density), and for Hartree-Fock on
# the direct path in Float64 the gradient of an input file with its force output. A function of its own,
# so that each call compiles for concrete argument types.
function evaluator_run(m, mol, o)
    SCFm = QuantumEngine.SCF
    ev = QuantumEngine.Gradients.Evaluator(m, "sto-3g"; scf_options = o)
    ev(mol)
    ev(mol)
    QuantumEngine.Gradients.Evaluator(m, "sto-3g"; scf_options = o, dispersion = QuantumEngine.Dispersion.D3BJ(1.0, 0.8, 0.4, 4.5))(mol)
    if m isa SCFm.HartreeFock{SCFm.DirectJK} && o isa SCFm.SCFOptions{Float64} && mol.multiplicity == 1
        # The restricted and unrestricted references, each density-fitted path of the input, and the Kohn–Sham words of a
        # semilocal, a hybrid and a meta-GGA functional.
        mktempdir() do dir
            inp = joinpath(dir, "w.inp")
            for (mult, method, extra) in (
                    (1, "hf", ""), (2, "uhf", ""), (1, "hf", "density_fitting true\n"), (1, "hf", "density_fitting true\nri_k true\n"),
                    (1, "hf", "ri_k true\n"),
                    (1, "pbe", ""), (2, "pbe0", ""), (1, "tpss", "density_fitting true\n"),
                    (1, "mp2", ""), (2, "mp2", ""), (1, "mp2", "density_fitting true\n"), (1, "mp2", "density_fitting true\nri_k true\n"), (1, "mp2", "ri_k true\n"), (1, "pbe", "dispersion true\n"), (1, "b2plyp", ""), (2, "b2plyp", ""), (1, "b2plyp", "density_fitting true\n"),
                )
                third = mult == 2 ? "H 0 0 3.0\n" : ""
                write(inp, "multiplicity $mult\ngeometry bohr\nH 0 0 -0.7\nH 0 0 0.7\n$(third)end\nbasis sto-3g\nmethod $method\n$extra")
                QuantumEngine.Gradients.gradient_from_input(inp; output = joinpath(dir, "w.xyz"))
            end
        end
    end
    return nothing
end

# The Kohn-Sham gradient of a hybrid functional on the packed path: workspace, gradient, the one-call
# form and close.
function ks_gradient_run(ref, mol, bs, o, ::Type{T}) where {T}
    SCFm = QuantumEngine.SCF
    m = SCFm.KohnSham(QuantumEngine.DFT.resolve_functional(Val(:pbe0), T), SCFm.PackedJK())
    st = SCFm.SCFState(ref, mol, bs, m; options = o)
    r = SCFm.resume_scf(st; logger = QuantumEngine.IO.Logger(devnull, devnull), cancel = Threads.Atomic{Bool}(false))
    ws = QuantumEngine.Gradients.GradientWorkspace(mol, bs, st.builder)
    res = QuantumEngine.Gradients.GradientResult{T}(length(mol.atoms))
    QuantumEngine.Gradients.gradient!(res, ws, r)
    close(ws)
    QuantumEngine.Gradients.gradient(mol, bs, r, st.builder)
    QuantumEngine.Gradients.gradient(mol, bs, r, st.builder; dispersion = QuantumEngine.Dispersion.D3BJ(1.0, 0.8, 0.4, 4.5))
    try
        QuantumEngine.Gradients.gradient(mol, bs, r, st.builder; dispersion = true)
    catch e
        e isa ArgumentError || rethrow()
    end
    close(st)
    return res
end

# The two-electron gradient of the converged result of `path`: workspace, gradient (with and without
# exchange) and close. A function of its own, so that each call compiles for concrete argument types.
function two_electron_gradient_run(path, ref, mol, bs, o)
    SCFm = QuantumEngine.SCF
    st = SCFm.SCFState(ref, mol, bs, SCFm.HartreeFock(path); options = o)
    r = SCFm.resume_scf(st; logger = QuantumEngine.IO.Logger(devnull, devnull), cancel = Threads.Atomic{Bool}(false))
    ws = QuantumEngine.Gradients.TwoElectronGradientWorkspace(st.builder, bs)
    G = zeros(eltype(r.energy), length(mol.atoms), 3)
    QuantumEngine.Gradients.two_electron_gradient!(G, ws, r, SCFm.exact_exchange(st.builder))
    QuantumEngine.Gradients.two_electron_gradient!(G, ws, r, zero(eltype(G)))
    close(ws)
    hws = QuantumEngine.Gradients.GradientWorkspace(mol, bs, st.builder)
    res = QuantumEngine.Gradients.GradientResult{eltype(G)}(length(mol.atoms))
    QuantumEngine.Gradients.gradient!(res, hws, r)
    close(hws)
    QuantumEngine.Gradients.gradient(mol, bs, r, st.builder)
    QuantumEngine.Gradients.gradient(mol, bs, r, st.builder; dispersion = QuantumEngine.Dispersion.D3BJ(1.0, 0.8, 0.4, 4.5))
    try
        QuantumEngine.Gradients.gradient(mol, bs, r, st.builder; dispersion = true)
    catch e
        e isa ArgumentError || rethrow()
    end
    close(st)
    return G
end

# One builder of `m` in a uniform field and its `fock!` calls with one and two densities, for the
# strict proofs of the `FieldBuilder` specializations on each builder type and element type.
function field_builder_calls(m, ref, bs, mol, S, H, P::Matrix{T}, C, occ, occ1) where {T}
    SCFm = QuantumEngine.SCF
    n = size(P, 1)
    Fa, Fb = zeros(T, n, n), zeros(T, n, n)
    b = SCFm.fock_builder(SCFm.WithField(m, SVector(0.0, 0.0, 0.01)), ref, bs, mol, S, H; nworkers = 1, memory_limit_bytes = 10^8)
    SCFm.fock!((Fa,), b, (P,), (C,), (occ,))
    SCFm.fock!((Fa, Fb), b, (P, P), (C, C), (occ1, occ1))
    SCFm.exact_exchange(b)
    SCFm.on_iteration!(b, Fa, S, 1)
    close(b)
    return nothing
end

# One builder of `m` with a Hubbard U on O in a basis with d shells, and its `fock!` calls with one
# and two densities, for the strict proofs of the `HubbardBuilder` specializations on each builder
# type and element type.
function hubbard_builder_calls(m, ref, bs::QuantumEngine.Basis.BasisSet{T}, mol) where {T}
    SCFm = QuantumEngine.SCF
    Integrals = QuantumEngine.Integrals
    n = bs.nao
    S, H = Integrals.overlap(bs), Integrals.core_hamiltonian(bs, mol)
    P = Matrix{T}(undef, n, n)
    for j in 1:n, i in 1:n
        P[i, j] = T(1) / (i + j)
    end
    C = zeros(T, n, n)
    occ, occ1 = [T(k <= 5 ? 2 : 0) for k in 1:n], [T(k <= 5 ? 1 : 0) for k in 1:n]
    Fa, Fb = zeros(T, n, n), zeros(T, n, n)
    close(SCFm.fock_builder(SCFm.WithHubbard(m, ["O" => 0.15]; projection = :cartesian), ref, bs, mol, S, H; nworkers = 1, memory_limit_bytes = 10^8))
    b = SCFm.fock_builder(SCFm.WithHubbard(m, ["O" => 0.15]), ref, bs, mol, S, H; nworkers = 1, memory_limit_bytes = 10^8)
    SCFm.fock!((Fa,), b, (P,), (C,), (occ,))
    SCFm.fock!((Fa, Fb), b, (P, P), (C, C), (occ1, occ1))
    SCFm.exact_exchange(b)
    SCFm.on_iteration!(b, Fa, S, 1)
    close(b)
    return nothing
end

# One density-fitted builder of the method `m` and reference `ref`, its `fock!` calls and errors, and
# for the RI-K paths the `max_occupied` keyword and the builder's errors.
function ri_builder_calls(m, ref, bs, mol, S, H, P::Matrix{T}, C, occ, occ1) where {T}
    SCFm = QuantumEngine.SCF
    n = size(P, 1)
    Fa, Fb = zeros(T, n, n), zeros(T, n, n)
    vw(A) = view(A, 1:n, 1:n)
    b = SCFm.fock_builder(m, ref, bs, mol, S, H; nworkers = 1, memory_limit_bytes = 10^8)
    SCFm.fock!((Fa,), b, (P,), (C,), (occ,))
    SCFm.fock!((Fa, Fb), b, (P, P), (C, C), (occ1, occ1))
    SCFm.fock!((vw(Fa), vw(Fb)), b, (vw(P), vw(P)), (vw(C), vw(C)), (occ1, occ1))
    SCFm.exact_exchange(b)
    SCFm.on_iteration!(b, Fa, S, 1)
    for f in (
            () -> SCFm.fock!((Fa,), b, (P,), (C[:, 1:2],), (occ,)),
            () -> SCFm.fock!((Fa,), b, (P,), (C,), (fill(T(2), n),)),
            () -> SCFm.fock!((Fa,), b, (P,), (C,), (fill(T(NaN), n),)),
            () -> SCFm.fock!((Fa,), b, (P,), (C,), (fill(T(3), n),)),
            () -> SCFm.fock!((Fa,), b, (P,), (fill(T(NaN), n, n),), (occ,)),
            () -> SCFm.fock!((Fa,), b, (P,), (b.F[2],), (occ,)),
            () -> SCFm.fock!((b.Ptot,), b, (P,), (C,), (occ,)),
        )
        try
            f()
        catch e
            (e isa ArgumentError || e isa DimensionMismatch || e isa NumericalError) || rethrow()
        end
    end
    close(b)
    try
        SCFm.fock_builder(m, ref, bs, mol, S, H; nworkers = 4, memory_limit_bytes = 0)
    catch e
        e isa ArgumentError || rethrow()
    end
    m.jk isa SCFm.RIJ && return nothing
    close(SCFm.fock_builder(m, ref, bs, mol, S, H; nworkers = 1, memory_limit_bytes = 10^8, max_occupied = n))
    for f in (
            () -> SCFm.fock_builder(m, ref, bs, mol, S, H; nworkers = 1, memory_limit_bytes = 0),
            () -> SCFm.fock_builder(m, ref, bs, mol, S, H; nworkers = 1, memory_limit_bytes = 10^8, max_occupied = -1),
        )
        try
            f()
        catch e
            e isa ArgumentError || rethrow()
        end
    end
    return nothing
end

# The stability analysis of `SCF` in `T`: `stability` of a restricted (singlet, triplet) and an
# unrestricted result on every J/K path, `orbital_hessian_product!` on matrices and on views,
# `run_scf` with `stability = :check` and `:follow` on stretched H2 (STO-3G, 4 bohr: the unrestricted
# run follows its instability, the restricted one throws on its triplet instability), and the errors.
function stability_run(::Type{T}, water) where {T}
    SCFm = QuantumEngine.SCF
    orc = [joinpath(pkgdir(QuantumEngine), "test", "oracle", "basis")]
    R, U, RO = SCFm.RestrictedReference(), SCFm.UnrestrictedReference(), SCFm.RestrictedOpenReference()
    o = SCFm.SCFOptions{T}()
    lg = QuantumEngine.IO.Logger(devnull, devnull)
    cation = Molecule(water.atoms; charge = 1, multiplicity = 2)
    bs = build_basis(water, "sto-3g", T)
    aux = build_basis(water, "oracle-def2-svp-jkfit", T; paths = orc)
    for path in (SCFm.PackedJK(), SCFm.DirectJK(), SCFm.RIJ(aux), SCFm.RIJK(aux), SCFm.RIK(aux))
        m = SCFm.HartreeFock(path)
        for (ref, mol) in ((R, water), (U, cation), (RO, cation))
            st = SCFm.SCFState(ref, mol, bs, m; options = o)
            r = SCFm.resume_scf(st; logger = lg, cancel = Threads.Atomic{Bool}(false))
            for kind in (ref === R ? (:rhf_singlet, :rhf_triplet) : ref === U ? (:uhf,) : (:rohf,))
                SCFm.stability(r, mol, bs, m; kind, nroots = 2, options = o)
                ws = ref === RO ? SCFm.ROHFStabilityWorkspace(r, st.builder) : SCFm.StabilityWorkspace(r, st.builder; kind)
                k = length(ws.diagonal)
                SCFm.orbital_hessian_product!(zeros(T, k), ws, ones(T, k))
                SCFm.products!(zeros(T, k, 2), ws, ones(T, k, 2))
                SCFm.orbital_hessian_product!(view(zeros(T, k + 1), 2:(k + 1)), ws, view(ones(T, k + 1), 2:(k + 1)))
            end
            SCFm.stability(r, mol, bs, m)
            close(st)
        end
    end
    h2 = Molecule([Atom("H", T[0, 0, -2]), Atom("H", T[0, 0, 2])])
    bh = build_basis(h2, "sto-3g", T)
    m = SCFm.HartreeFock(SCFm.PackedJK())
    SCFm.run_scf(U, h2, bh, m; options = o, stability = :follow, logger = lg)
    SCFm.run_scf_follow(h2, bh, m; options = o, logger = lg)
    SCFm.run_scf_follow(water, bs, m; options = o, logger = lg)
    SCFm.run_scf(R, water, bs, m; options = o, stability = :check, logger = lg)
    SCFm.run_scf(R, water, bs, m; options = o, stability = :follow, logger = lg)
    r = SCFm.run_scf(R, water, bs, m; options = o)
    strc = SCFm.SCFState(RO, cation, bs, m; options = o)
    rro = SCFm.resume_scf(strc; logger = lg, cancel = Threads.Atomic{Bool}(false))
    for f in (
            () -> SCFm.run_scf(R, h2, bh, m; options = o, stability = :follow),
            () -> SCFm.run_scf(U, h2, bh, m; options = o, stability = :follow, max_follow = 0),
            () -> SCFm.run_scf(R, water, bs, m; stability = :yes),
            () -> SCFm.run_scf(R, water, bs, m; stability = :check, max_follow = -1),
            () -> SCFm.stability(r, water, bs, m; kind = :uhf),
            () -> SCFm.stability(rro, cation, bs, m; kind = :uhf),
            () -> SCFm.StabilityWorkspace(rro, strc.builder),
            () -> SCFm.run_scf(RO, cation, bs, m; options = o, stability = :check),
            () -> SCFm._analyze(rro, strc.builder, rro.fock, :check, 200, cation, bs, o, lg),
            () -> SCFm.stability(r, water, bs, m; nroots = 0),
            () -> SCFm.stability(r, water, bs, m; nroots = 100),
            () -> SCFm.stability(r, water, bs, m; max_products = 1),
            () -> SCFm.stability(r, water, bs, SCFm.WithField(m, SVector{3, T}(0, 0, 0.01))),
        )
        try
            f()
        catch e
            e isa Union{ArgumentError, DimensionMismatch, NumericalError, SCFNotConverged, NotImplemented} || rethrow()
        end
    end
    close(strc)
    return nothing
end

# The field-derivative contraction of `Integrals` in `T`: one and two spin channels on arrays and
# views, a serial and (with two default threads) a threaded workspace, and the errors.
function field_contract_run(::Type{T}, water) where {T}
    I = QuantumEngine.Integrals
    bs = build_basis(water, "6-31g*", T)
    eng = I.MDEngine(bs; deriv_order = 1)
    n = bs.nao
    P0 = T[0.01 * cos(i + j) for i in 1:n, j in 1:n]
    P1 = T[0.01 * cos(i + j + k) for i in 1:n, j in 1:n, k in 1:3]
    P2 = T[0.01 * cos(i + 2j + k) for i in 1:n, j in 1:n, k in 1:6]
    G = zeros(T, 3, 3, 6)
    ws = I.FieldGradientWorkspace(eng)
    I.field_gradient_contract!(G, ws, eng, (P0,), (P1,), (P2,); exx = 0.25)
    I.field_gradient_contract!(G, ws, eng, (P0, P0), (P1, P1), (P2, P2); exx = 1)
    I.field_gradient_contract!(G, ws, eng, (view(P0, :, :),), (view(P1, :, :, :),), (view(P2, :, :, :),); exx = 0, coulomb = 1)
    if Threads.nthreads(:default) >= 2
        wst = I.FieldGradientWorkspace(eng; nworkers = 2)
        I.field_gradient_contract!(G, wst, eng, (P0,), (P1,), (P2,); exx = 0.25)
        I.field_gradient_contract!(G, wst, eng, (P0, P0), (P1, P1), (P2, P2); exx = 0.25)
        close(wst)
    end
    for f in (
            () -> I.FieldGradientWorkspace(I.MDEngine(bs)), () -> I.FieldGradientWorkspace(eng; nworkers = 0),
            () -> I.field_gradient_contract!(G, ws, I.MDEngine(bs; deriv_order = 1), (P0,), (P1,), (P2,); exx = 0),
            () -> I.field_gradient_contract!(G, ws, eng, (P0, P0, P0), (P1, P1, P1), (P2, P2, P2); exx = 0),
            () -> I.field_gradient_contract!(G, ws, eng, (zeros(T, 1, 1),), (P1,), (P2,); exx = 0),
            () -> I.field_gradient_contract!(zeros(T, 1, 3, 6), ws, eng, (P0,), (P1,), (P2,); exx = 0),
        )
        try
            f()
        catch e
            e isa Union{ArgumentError, DimensionMismatch} || rethrow()
        end
    end
    return nothing
end

# The second derivatives in a field of the exchange-correlation potential and gradient of `DFT`, for one
# density and for spin densities, on one and two workers.
function xc_field_run(::Type{T}, water) where {T}
    DFTm = QuantumEngine.DFT
    bs = build_basis(water, "sto-3g", T)
    grid = DFTm.build_grid(water, bs, DFTm.grid_level_spec(0), T)
    n = bs.nao
    P = T[i == j ? 0.5 : 0.0 for i in 1:n, j in 1:n]
    P1, P2 = repeat(P, 1, 1, 3), repeat(P, 1, 1, 6)
    G = zeros(T, length(water.atoms), 3, 6)
    for name in (:lda, :pbe, :tpss), nworkers in 1:min(2, Threads.nthreads(:default))
        ws = DFTm.XCFieldWorkspace{T}(DFTm.resolve_functional(Val(name), T), grid, bs, water; nworkers, nspin = 2)
        DFTm.xc_second_potential!(similar(P2), ws, P, P1)
        DFTm.xc_second_potential!(similar(P2), similar(P2), ws, P, P, P1, P1)
        DFTm.xc_gradient_field!(G, ws, P, P1, P2)
        DFTm.xc_gradient_field!(G, ws, P, P, P1, P1, P2, P2)
        close(ws)
    end
    DFTm.XCFieldWorkspace(DFTm.resolve_functional(Val(:pbe), T), grid, bs, water)
    DFTm.xc_field_bytes(T, n, length(water.atoms), grid.max_batch)
    return nothing
end

# The coupled-perturbed response of `SCF` in `T`: on a restricted water and an unrestricted water
# cation (STO-3G) and every J/K path, the workspace, the operator, the right-hand side, the solver,
# the first-order density and energy-weighted density on arrays and on views, one perturbation per
# block, a threaded workspace, and the errors.
function response_run(::Type{T}, water) where {T}
    SCFm = QuantumEngine.SCF
    orc = [joinpath(pkgdir(QuantumEngine), "test", "oracle", "basis")]
    R, U = SCFm.RestrictedReference(), SCFm.UnrestrictedReference()
    o = SCFm.SCFOptions{T}()
    lg = QuantumEngine.IO.Logger(devnull, devnull)
    cation = Molecule(water.atoms; charge = 1, multiplicity = 2)
    bs = build_basis(water, "sto-3g", T)
    aux = build_basis(water, "oracle-def2-svp-jkfit", T; paths = orc)
    n, nx = bs.nao, 3
    sym(k) = (A = rand(T, n, n, k); A .+ permutedims(A, (2, 1, 3)))
    DFTm = QuantumEngine.DFT
    pbe, pbe0 = DFTm.resolve_functional(Val(:pbe), T), DFTm.resolve_functional(Val(:pbe0), T)
    hf(p) = (SCFm.HartreeFock(p), p, nothing)
    methods = (
        hf(SCFm.PackedJK()), hf(SCFm.DirectJK()), hf(SCFm.RIJ(aux)), hf(SCFm.RIJK(aux)), hf(SCFm.RIK(aux)),
        (SCFm.KohnSham(pbe, SCFm.PackedJK()), SCFm.PackedJK(), pbe), (SCFm.KohnSham(pbe0, SCFm.RIJK(aux)), SCFm.RIJK(aux), pbe0),
    )
    for (m, path, spec) in methods
        for (ref, mol) in ((R, water), (U, cation))
            st = SCFm.SCFState(ref, mol, bs, m; options = o)
            r = SCFm.resume_scf(st; logger = lg, cancel = Threads.Atomic{Bool}(false))
            N = length(r.density)
            xc = isnothing(spec) ? nothing : DFTm.XCSecondWorkspace{T}(spec, DFTm.build_grid(mol, bs, DFTm.grid_level_spec(1), T), bs, mol)
            for limit in (2^30, 0)
                lim = iszero(limit) ? 5 * nx * n * n * sizeof(T) + 6 * N * n * n * sizeof(T) : limit
                rws = SCFm.ResponseWorkspace(r, st.builder; nrhs = nx, memory_limit_bytes = lim, xc)
                vo = ntuple(σ -> zeros(T, size(rws.v.Cv[σ], 2), size(rws.v.Co[σ], 2), nx), N)
                Sx = sym(nx)
                Fx = ntuple(_ -> sym(nx), N)
                Q, Uo = map(copy, vo), map(copy, vo)
                Px, Wx, V = ntuple(_ -> zeros(T, n, n, nx), N), ntuple(_ -> zeros(T, n, n, nx), N), ntuple(_ -> zeros(T, n, n, nx), N)
                SCFm.response_rhs!(Q, rws, Fx, Sx)
                SCFm.solve_response!(Uo, rws, Q; tol = sqrt(eps(T)))
                SCFm.perturbed_density!(Px, rws, Uo, Sx)
                SCFm.energy_weighted_derivative!(Wx, rws, Px, Fx)
                SCFm.response_apply!(V, rws, Px)
                vw(A) = view(A, :, :, 1:nx)
                SCFm.response_rhs!(map(vw, Q), rws, map(vw, Fx), vw(Sx))
                SCFm.solve_response!(map(vw, Uo), rws, map(vw, Q); tol = sqrt(eps(T)), maxiter = 100)
                SCFm.perturbed_density!(map(vw, Px), rws, map(vw, Uo), vw(Sx))
                SCFm.energy_weighted_derivative!(map(vw, Wx), rws, map(vw, Px), map(vw, Fx))
                SCFm.response_apply!(map(vw, V), rws, map(vw, Px))
                for f in (
                        () -> SCFm.solve_response!(Uo, rws, Q; tol = T(1.0e-30), maxiter = 1),
                        () -> SCFm.solve_response!(Uo, rws, Q; tol = zero(T)),
                        () -> SCFm.solve_response!(Uo, rws, map(A -> zeros(T, size(A, 2), size(A, 1), nx + 1), vo)),
                        () -> SCFm.solve_response!(Uo, rws, map(A -> zeros(T, size(A, 2), size(A, 1), nx), vo)),
                        () -> SCFm.response_rhs!(Q, rws, Fx, zeros(T, n, n, 1)),
                        () -> SCFm.perturbed_density!(Px, rws, Uo, zeros(T, n, n, 1)),
                        () -> SCFm.energy_weighted_derivative!(Wx, rws, Px, map(A -> zeros(T, n, n, 1), Fx)),
                        () -> SCFm.response_apply!(map(A -> zeros(T, n, n, 1), V), rws, Px),
                    )
                    try
                        f()
                    catch e
                        e isa Union{ArgumentError, DimensionMismatch, NumericalError, SCFNotConverged} || rethrow()
                    end
                end
                close(rws)
            end
            if Threads.nthreads(:default) >= 2 && !(path isa SCFm.RIJK)
                tws = SCFm.ResponseWorkspace(r, st.builder; nrhs = nx, memory_limit_bytes = 2^30, nworkers = 2, xc)
                SCFm.response_apply!(ntuple(_ -> zeros(T, n, n, nx), N), tws, ntuple(_ -> sym(nx), N))
                close(tws)
            end
            for f in (
                    () -> SCFm.ResponseWorkspace(r, st.builder; nrhs = 0, memory_limit_bytes = 2^30),
                    () -> SCFm.ResponseWorkspace(r, st.builder; nrhs = 1, memory_limit_bytes = 2^30, nworkers = 0),
                    () -> SCFm.ResponseWorkspace(r, st.builder; nrhs = 1, memory_limit_bytes = 100),
                    () -> isnothing(xc) ? nothing : SCFm.ResponseWorkspace(r, st.builder; nrhs = 1, memory_limit_bytes = 2^30),
                )
                try
                    f()
                catch e
                    e isa ArgumentError || rethrow()
                end
            end
            isnothing(xc) || close(xc)
            close(st)
        end
    end
    RO = SCFm.RestrictedOpenReference()
    st = SCFm.SCFState(RO, cation, bs, SCFm.HartreeFock(SCFm.PackedJK()); options = o)
    r = SCFm.resume_scf(st; logger = lg, cancel = Threads.Atomic{Bool}(false))
    try
        SCFm.ResponseWorkspace(r, st.builder; nrhs = 1, memory_limit_bytes = 2^30)
    catch e
        e isa ArgumentError || rethrow()
    end
    close(st)
    return nothing
end

# The Newton iteration of `SCF` in `T`: an unrestricted run on the water cation (STO-3G) switched to
# Newton steps from its first iteration, on every J/K path, and the refusals of `newton_below`.
function newton_run(::Type{T}, water) where {T}
    SCFm = QuantumEngine.SCF
    orc = [joinpath(pkgdir(QuantumEngine), "test", "oracle", "basis")]
    R, U = SCFm.RestrictedReference(), SCFm.UnrestrictedReference()
    cation = Molecule(water.atoms; charge = 1, multiplicity = 2)
    bs = build_basis(water, "sto-3g", T)
    aux = build_basis(water, "oracle-def2-svp-jkfit", T; paths = orc)
    o = SCFm.SCFOptions{T}(newton_below = 10, max_iterations = 100)
    for path in (SCFm.PackedJK(), SCFm.DirectJK(), SCFm.RIJ(aux), SCFm.RIJK(aux), SCFm.RIK(aux))
        try
            SCFm.run_scf(U, cation, bs, SCFm.HartreeFock(path); options = o)
        catch e
            e isa Union{NumericalError, SCFNotConverged} || rethrow()
        end
        try
            SCFm.run_scf(SCFm.RestrictedOpenReference(), cation, bs, SCFm.HartreeFock(path); options = o)
        catch e
            e isa Union{NumericalError, SCFNotConverged} || rethrow()
        end
    end
    m = SCFm.HartreeFock(SCFm.PackedJK())
    for f in (
            () -> SCFm.run_scf(R, water, bs, m; options = o),
            () -> SCFm.run_scf(U, cation, bs, SCFm.WithField(m, SVector{3, T}(0, 0, 0.01)); options = o),
            () -> SCFm.run_scf(U, cation, bs, m; options = SCFm.SCFOptions{T}(newton_below = 10, smearing = :fermi_dirac, smearing_width = 0.01)),
        )
        try
            f()
        catch e
            e isa ArgumentError || rethrow()
        end
    end
    return nothing
end

# The input conversion of `SCF` in `T` on `mol`: the references, every J/K path, the mapped options,
# and the restart from a compatible and from an incompatible checkpoint. A function
# of its own, called once per `T`, so that each call compiles for concrete argument types.
function input_run(::Type{T}, mol) where {T}
    SCFm = QuantumEngine.SCF
    In = QuantumEngine.Input
    lg = QuantumEngine.IO.Logger(IOBuffer(), devnull; verbosity = QuantumEngine.IO.Normal)
    drop(r) = nothing
    cation = Molecule(mol.atoms; charge = 1, multiplicity = 2)
    tol = T === Float64 ? 1.0e-6 : 1.0e-3
    inp(mol; kw...) = In.InputFile(; atoms = mol.atoms, charge = mol.charge, multiplicity = mol.multiplicity, basis = "sto-3g", scf_convergence = tol, kw...)
    run(i, mol = mol; kw...) = SCFm.scf_from_input(drop, i, mol, build_basis(mol, "sto-3g", T), lg; kw...)
    run(inp(mol))
    run(inp(cation), cation)
    run(inp(mol; dispersion = true))
    try
        run(inp(mol; vdw_kernel = In.D3))
    catch e
        e isa NotImplemented || rethrow()
    end
    run(inp(mol; method = In.MethodSpec(In.HF, In.Unrestricted, (0, 0), 0.0)))
    run(inp(mol; method = In.MethodSpec(In.HF, In.Restricted, (0, 0), 0.0)))
    run(inp(cation; method = In.MethodSpec(In.HF, In.RestrictedOpen, (0, 0), 0.0)), cation)
    run(inp(mol; smearing = 5000.0, damping = 0.2, conv_tol_density = 10 * tol))
    if T === Float64
        field = SVector(0.0, 0.0, 0.01)
        run(inp(mol; electric_field = field))
        run(inp(cation; electric_field = field), cation)
        run(inp(mol; hubbard = [In.HubbardU("O", 4.0)], electric_field = field))
    end
    # Beryllium has no radius of its own, so its runs name it in a warning. A Float32 input resolves no SCF of that molecule.
    hydride = Molecule([Atom("Be", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, 2.5]), Atom("H", [0.0, 0.0, -2.5])])
    for m in (T === Float64 ? (mol, hydride) : (mol,)), (model, surface) in ((In.SMD, In.VdwSurface), (In.PCM, In.SMDSurface))
        run(inp(m; solvation = In.SolvationSpec(; model, surface)), m)
    end
    run(inp(mol); nworkers = 2, lenient = true)
    for g in (:sad, :gwh, :core)
        run(inp(mol; guess = g))
    end
    run(inp(cation; guess = :sad, guess_charges = zeros(Int, length(mol.atoms)), guess_spins = [1; zeros(Int, length(mol.atoms) - 1)]), cation)
    # The methods other than Hartree–Fock: functionals, MP2 and the post-Hartree–Fock methods that run (a double hybrid and MP2 with their
    # correlation energy, restricted and unrestricted), and those that throw (unavailable, meta-GGA, a grid
    # level outside 0–4, Libxc IDs, EOM-CCSD, CASSCF, plane waves, a restricted-open correlated run).
    for (m, level) in ((In.PBE, 1), (In.SCAN, 1), (In.TPSS, 1), (In.B2PLYP, 1), (In.PBE, 5), (In.LIBXC_GGA, 1), (In.MP2, 1), (In.RPA, 1), (In.BWS2, 1), (In.CCSD, 1), (In.CCSD_T, 1), (In.EOM_CCSD, 1), (In.CASSCF, 1), (In.PWDFT, 1))
        try
            run(inp(mol; method = In.MethodSpec(m, In.AutoReference, (0, 0), 0.0), grid_level = level))
        catch e
            e isa Union{NotImplemented, FunctionalUnavailable, ArgumentError, NumericalError} || rethrow()
            showerror(lg.out, e)
        end
    end
    if T === Float64
        for m in (In.MP2, In.B2PLYP, In.RPA, In.BWS2)
            run(inp(cation; method = In.MethodSpec(m, In.Unrestricted, (0, 0), 0.0)), cation)
            try
                run(inp(cation; method = In.MethodSpec(m, In.RestrictedOpen, (0, 0), 0.0)), cation)
            catch e
                e isa ArgumentError || rethrow()
                showerror(lg.out, e)
            end
        end
    end
    bs = build_basis(mol, "sto-3g", T)
    run(inp(mol); memory_limit_bytes = Int(QuantumEngine.Integrals._packed_eri_bytes(T, bs.nao)) - 1)
    if T === Float64
        run(inp(mol; use_ri_j = true))
        run(inp(mol; use_ri_j = true, use_ri_k = true, aux_basis = "def2-universal-jkfit"))
        run(inp(mol; use_ri_k = true))
    end
    path = tempname()
    r = SCFm.run_scf(SCFm.RestrictedReference(), mol, bs, SCFm.HartreeFock(SCFm.PackedJK()); options = SCFm.SCFOptions{T}(; (T === Float64 ? (energy_tol = 1.0e-8,) : (;))...))
    SCFm.write_checkpoint(path, r, mol, bs)
    run(inp(mol; checkpoint = path, load_checkpoint = true))
    other = build_basis(mol, "3-21g", T)
    SCFm.scf_from_input(drop, inp(mol; basis = "3-21g", checkpoint = path, load_checkpoint = true), mol, other, lg; lenient = true)
    rm(path)
    return nothing
end

# The word of a method spec: one return type for every method of the registry.
spec_name(spec) = spec.name
# The RI-MP2 of `Correlation` in `T` on `mol` (closed shell) and its cation (unrestricted), STO-3G
# with oracle-def2-svp-jkfit (whose metric is conditioned for Float32): the frozen core, the MO integrals with each block and from a view, the
# workspace serial and on two workers, the contraction with energies as a vector and a view, `mp2`
# of each reference, `close`, and the errors of each. A function of its own, called once per `T`.
function correlation_run(::Type{T}, mol) where {T}
    SCFm = QuantumEngine.SCF
    Co = QuantumEngine.Correlation
    bs = build_basis(mol, "sto-3g", T)
    orc = [joinpath(pkgdir(QuantumEngine), "test", "oracle", "basis")]
    ctx = QuantumEngine.Integrals.RIContext(bs, build_basis(mol, "oracle-def2-svp-jkfit", T; paths = orc))
    o = SCFm.SCFOptions{T}(; (T === Float64 ? (energy_tol = 1.0e-8,) : (;))...)
    fc = Co.frozen_core(mol)
    r = SCFm.run_scf(SCFm.RestrictedReference(), mol, bs, SCFm.HartreeFock(SCFm.PackedJK()); options = o)
    C, n = r.mo_coefficients[1], r.n_alpha
    mo = Co.ri_mo_integrals(ctx, C, n, bs.nao - n; frozen = fc)
    mo3 = Co.ri_mo_integrals(ctx, view(C, :, :), n, bs.nao - n; blocks = (:ov, :oo, :vv), frozen = fc)
    for w in 1:min(2, Threads.nthreads(:default))
        ws = Co.MP2Workspace{T}(mo; nworkers = w)
        Co.mp2_energy!(ws, mo, r.mo_energies[1], fc)
        Co.mp2_energy!(ws, mo, view(r.mo_energies[1], :), fc)
        close(ws)
    end
    Co.mp2(r, mo; frozen = fc)
    spec = QuantumEngine.DFT.resolve_functional(Val(:b2plyp), T)
    Co.double_hybrid_energy(r, spec, mo; frozen = fc)
    Co.double_hybrid_energy(r, spec, mo; frozen = fc, nworkers = 1)
    cation = Molecule(mol.atoms; charge = 1, multiplicity = 2)
    ru = SCFm.run_scf(SCFm.UnrestrictedReference(), cation, bs, SCFm.HartreeFock(SCFm.PackedJK()); options = o)
    mos = (
        Co.ri_mo_integrals(ctx, ru.mo_coefficients[1], ru.n_alpha, bs.nao - ru.n_alpha; frozen = fc),
        Co.ri_mo_integrals(ctx, ru.mo_coefficients[2], ru.n_beta, bs.nao - ru.n_beta; frozen = fc),
    )
    for w in 1:min(2, Threads.nthreads(:default))
        ws = Co.MP2Workspace{T}(mos; nworkers = w)
        Co.mp2_energy!(ws, mos, ru.mo_energies, fc)
        close(ws)
    end
    Co.mp2(ru, mos; frozen = fc)
    Co.double_hybrid_energy(ru, spec, mos; frozen = fc)
    for w in 1:min(2, Threads.nthreads(:default))
        Co.drpa(r, mo; frozen = fc, nworkers = w)
        Co.drpa(ru, mos; frozen = fc, nquad = 4, nworkers = w)
        ws = Co.DRPAWorkspace{T}(mo, 4; nworkers = w)
        Co.drpa_energy!(ws, mo, view(r.mo_energies[1], :), fc)
        close(ws)
        for variant in (:bws2, :pair)
            Co.bws2(r, mo; frozen = fc, variant, nworkers = w)
            Co.bws2(ru, mos; frozen = fc, variant, nworkers = w)
        end
    end
    for w in 1:min(2, Threads.nthreads(:default))
        cc = Co.ccsd(r, mo3; frozen = fc, nworkers = w)
        Co.ccsd_t(cc, r, mo3; frozen = fc, nworkers = w)
        Co.ccsd_t(view(cc.t1, :, :), view(cc.t2, :, :, :, :), r, mo3; frozen = fc)
        flat(x) = reshape(x.ov, size(x.ov, 1) * size(x.ov, 2), size(x.ov, 3))
        bw = Co.MP2BlocksWorkspace{T}(mo, Co.FrozenCore(1); nworkers = w)
        Co._mp2_blocks!(bw, (flat(mo), flat(mo)), mo, r.mo_energies[1][2:end])
        close(bw)
        bw = Co.MP2BlocksWorkspace{T}(mos, Co.FrozenCore(0); nworkers = w)
        Co._mp2_blocks!(bw, flat.(mos), mos, (ru.mo_energies[1][2:end], ru.mo_energies[2][2:end]), (T(1.2), T(1 / 3)))
        close(bw)
    end
    eri = QuantumEngine.Integrals.PackedERI(QuantumEngine.Integrals.MDEngine(bs); memory_limit_bytes = 10^8)
    Co.exact_mo_integrals(eri, C, n, bs.nao - n; frozen = fc, memory_limit_bytes = 10^8)
    Co.exact_mo_integrals(eri, view(C, :, :), n, bs.nao - n; memory_limit_bytes = 10^8)
    hyd = Molecule([Atom("H", [0.0, 0.0, 0.0])]; multiplicity = 2)
    ro = SCFm.run_scf(SCFm.RestrictedOpenReference(), hyd, build_basis(hyd, "sto-3g", T), SCFm.HartreeFock(SCFm.PackedJK()); options = o)
    for x in (r, ru), i in (:fitted, :exact)
        Co.mo_integrals(x, bs, build_basis(mol, "oracle-def2-svp-jkfit", T; paths = orc); integrals = i, frozen = fc)
    end
    aux = build_basis(mol, "oracle-def2-svp-jkfit", T; paths = orc)
    SCFm.correlation_energy(r, (0.27, 0.27), mol, bs, aux, 1)
    SCFm.correlation_energy(ru, (1.0, 1.0), cation, bs, aux, 1)
    # The gradient on every J/K path with a fitting set conditioned for Float32, then the evaluator.
    dctx = QuantumEngine.Integrals.RIContext(bs, aux; deriv_order = 1)
    Co.dropped_metric_eigenvalues(dctx)
    G = QuantumEngine.Gradients
    for jk in (SCFm.PackedJK(), SCFm.DirectJK(), SCFm.RIJ(aux), SCFm.RIJK(aux), SCFm.RIK(aux)), m in (mol, cation)
        ref = m === mol ? SCFm.RestrictedReference() : SCFm.UnrestrictedReference()
        st = SCFm.SCFState(ref, m, bs, SCFm.HartreeFock(jk); options = o)
        res = SCFm.resume_scf(st)
        close(st)
        gw = Co.MP2GradientWorkspace(res, st.builder, dctx, m; frozen = fc, response_workers = min(2, Threads.nthreads(:default)))
        Co.mp2_relaxed_density!(gw, res; response_tol = T === Float64 ? 1.0e-8 : 1.0e-4)
        Co.mp2_relaxed_density!(gw, res; c = (1.2, 1 / 3), response_tol = 1.0e-4)
        close(gw)
        gws = G.GradientWorkspace(m, bs, st.builder)
        Co.mp2_gradient!(G.GradientResult{T}(length(m.atoms)), gw, gws, res)
        close(gws)
    end
    for jk in (T === Float64 ? (SCFm.PackedJK(), SCFm.DirectJK(), SCFm.RIJ(aux), SCFm.RIJK(aux), SCFm.RIK(aux)) : (SCFm.PackedJK(), SCFm.DirectJK()))
        ev = Co.MP2Evaluator(G.Evaluator(SCFm.HartreeFock(jk), "sto-3g"; scf_options = o); aux_basis = "sto-3g")
        foreach(ev, (mol, mol, cation))
    end
    # The gradient of a double hybrid: the kernel of the functional in the response and the derivative of its potential.
    D = QuantumEngine.DFT
    dh, dgrid = D.resolve_functional(Val(:b2plyp), T), D.grid_level_spec(0)
    for (ref, m) in ((SCFm.RestrictedReference(), mol), (SCFm.UnrestrictedReference(), cation))
        st = SCFm.SCFState(ref, m, bs, SCFm.KohnSham(dh, SCFm.PackedJK(); grid = dgrid); options = o)
        res = SCFm.resume_scf(st)
        close(st)
        for nworkers in 1:min(2, Threads.nthreads(:default))
            G.mp2_energy_gradient(m, bs, res, st.builder, aux; frozen = fc, c = D.pt2(dh), nworkers)
        end
        Co.MP2Evaluator(G.Evaluator(SCFm.KohnSham(dh, SCFm.PackedJK(); grid = dgrid), "sto-3g"; scf_options = o); aux_basis = "sto-3g")(m)
        # As an input file asks for it: the word in a `WithSolvation` without a solvent.
        dhw = SCFm.KohnShamWord(SCFm._word_index(SCFm.KOHN_SHAM_WORDS, :b2plyp, 1), SCFm.PackedJK(); grid = dgrid)
        Co.MP2Evaluator(G.Evaluator(SCFm.WithSolvation(dhw, SCFm.SolvationOptions()), "sto-3g"; scf_options = o); aux_basis = "sto-3g")(m)
    end
    # The post-Hartree–Fock energies of an input, both references, and the cross term of a Kohn–Sham builder.
    lg = QuantumEngine.IO.Logger(IOBuffer(), IOBuffer())
    Kd = QuantumEngine.Input
    for (x, m, kinds) in ((r, mol, (Kd.RPA, Kd.BWS2, Kd.CCSD, Kd.CCSD_T)), (ru, cation, (Kd.RPA, Kd.BWS2))), kind in kinds
        SCFm.correlation_energy(x, kind, m, bs, aux, lg, 1, 2^30)
    end
    ks = SCFm.fock_builder(SCFm.KohnSham(QuantumEngine.DFT.resolve_functional(Val(:pbe0), T), SCFm.RIJK(aux)), SCFm.RestrictedReference(), bs, mol, zeros(T, bs.nao, bs.nao), zeros(T, bs.nao, bs.nao); nworkers = 1, memory_limit_bytes = 2^30, max_occupied = n)
    G.TwoElectronCrossWorkspace(ks, bs, length(mol.atoms), 1)
    G.cross_workspace_bytes(ks, bs, 1)
    close(ks)
    for f in (
            () -> Co.FrozenCore(-1),
            () -> Co.frozen_core(Molecule([Atom("Cs", [0.0, 0.0, 0.0])]; multiplicity = 2)),
            () -> Co.ri_mo_integrals(ctx, C, n, 1; blocks = (:vo,)),
            () -> Co.ri_mo_integrals(ctx, C, -1, 1),
            () -> Co.ri_mo_integrals(ctx, C, n, bs.nao),
            () -> Co.ri_mo_integrals(ctx, C, n, 1; frozen = Co.FrozenCore(n)),
            () -> Co.MP2Workspace{T}(mo; nworkers = 0),
            () -> Co.mp2_energy!(Co.MP2Workspace{T}(mo), mo, r.mo_energies[1][1:1], fc),
            () -> Co.mp2_energy!(Co.MP2Workspace{T}(Co.ri_mo_integrals(ctx, C, n, 1)), mo, r.mo_energies[1], fc),
            () -> Co.mp2(r, mo; frozen = Co.FrozenCore(0)),
            () -> Co.mp2(r, mo; frozen = Co.FrozenCore(n)),
            () -> Co.drpa(ro, mo; frozen = fc),
            () -> Co.DRPAWorkspace{T}(mo, 0),
            () -> Co.drpa_energy!(Co.DRPAWorkspace{T}(mo), mo, -r.mo_energies[1], fc),
            () -> Co.bws2(ro, mo; frozen = fc),
            () -> Co.bws2(r, mo; frozen = fc, variant = :none),
            () -> Co.bws2(r, mo; frozen = fc, maxiter = 1),
            () -> Co.exact_mo_integrals(eri, C, n, 1; memory_limit_bytes = 1),
            () -> Co.mo_integrals(r, bs, bs; integrals = :none),
            () -> Co.mo_integrals(ro, bs, bs),
            () -> Co.MP2GradientWorkspace(ro, nothing, dctx, hyd),
            () -> Co.MP2Evaluator(G.Evaluator(SCFm.WithSolvation(SCFm.HartreeFock(SCFm.PackedJK()), SCFm.SolvationOptions(; model = :cpcm)), "sto-3g"; scf_options = o)),
            () -> Co.MP2Evaluator(G.Evaluator(SCFm.KohnSham(D.resolve_functional(Val(:pbe), T), SCFm.PackedJK()), "sto-3g"; scf_options = o)),
            () -> Co.MP2Evaluator(G.Evaluator(SCFm.KohnShamWord(1, SCFm.PackedJK()), "sto-3g"; scf_options = o)),
            () -> SCFm._post_hf_term(ro, Kd.RPA, hyd, bs, aux, lg, 1, 2^30),
            () -> SCFm.correlation_energy(ru, Kd.CCSD, cation, bs, aux, lg, 1, 2^30),
            () -> Co.ccsd(ro, mo3; frozen = fc),
            () -> Co.ccsd(ru, mo3; frozen = fc),
            () -> Co.ccsd(r, mo; frozen = fc),
            () -> Co.ccsd(r, mo3; frozen = fc, maxiter = 1),
            () -> Co.ccsd_t(ones(T, 1, 1), ones(T, 1, 1, 1, 1), r, mo3; frozen = fc),
            () -> Co.ccsd_t(ones(T, 1, 1), ones(T, 1, 1, 1, 1), ro, mo3; frozen = fc),
            () -> Co.ccsd_t(ones(T, 1, 1), ones(T, 1, 1, 1, 1), ru, mo3; frozen = fc),
        )
        try
            f()
        catch e
            e isa Union{ArgumentError, DimensionMismatch, NumericalError, NotImplemented} || rethrow()
        end
    end
    return nothing
end

function workload_part_1()
    io = IOBuffer()
    sub = SubString("ab", 1, 1)
    for msg in ("m", @msg("m $(1) $(:s) $(2.5) $('c') $(true) $(sub)"))
        for e in (
                InputError("a.inp", 3, msg), InputError("a.inp", 0, msg), BasisError(msg),
                SCFNotConverged(msg), SCFCancelled(msg), OptimizationFailed(msg), NotImplemented("01 §Errors", msg),
                NumericalError(msg), QuantumEngine.Errors.JSONSyntaxError(3, "unexpected character"),
            )
            showerror(io, e)
        end
        show(io, InputWarning("a.inp", 3, :case, msg))
        show(io, InputWarning("a.inp", 0, :case, msg))
    end
    # The element lookups by symbol (String and SubString) and by Z, and the radius accessors.
    Units = QuantumEngine.Units
    for e in (element("Fe"), element("fe"), element(SubString("xCu", 2, 3)), element(26), element(Int32(6)))
        Units.covalent_radius(e)
        Units.bragg_slater_radius(e)
    end
    Units.bondi_radius(element("C"))
    Units.nelements()
    # Real atoms and each ghost spelling, built from Float64 and Float32 positions, and a molecule
    # of each with the default keywords and with a charge and multiplicity. The symbols are
    # `SubString`s, as a reader passes its tokens. A real atom, one with a mass and a ghost are also
    # built from `String` symbols.
    sym(s) = SubString(s, 1, ncodeunits(s))
    for T in (Float64, Float32)
        atoms = [
            Atom(sym("O"), T[0, 0, 0.2]), Atom(sym("H"), T[0, 1.4, -0.9]),
            Atom(sym("H"), T[0, -1.4, -0.9]; mass = 2), Atom(sym("O@"), T[0, 0, 3]),
            Atom(sym("BqH"), T[0, 1, 3]), Atom(sym("Bq-H"), T[0, -1, 3]),
        ]
        foreach(basis_element, atoms)
        foreach(basis_element, (Atom("O", T[0, 0, 0]), Atom("H", T[0, 0, 1]; mass = 2), Atom("O@", T[0, 0, 2])))
        for mol in (Molecule(atoms), Molecule(atoms; charge = 1, multiplicity = 2))
            nuclear_repulsion(mol)
            nelectrons(mol)
            nalpha(mol)
            nbeta(mol)
        end
    end
    # The molecule files: an xyz frame written from Float64 and from Float32 atoms; an xyz, a PDB
    # and a CIF file read strictly and, with every lenient case, leniently; then the error of an
    # unknown element in strict mode, rendered.
    for T in (Float64, Float32)
        write_xyz(io, [Atom("O", T[0, 0, 0.2]), Atom("H", T[0, 1.4, -0.9])]; comment = "w")
    end
    pdb_record(name, el) = "ATOM      1 " * rpad(name, 4) * " WAT A   1       0.000   0.000   0.117  1.00  0.00" * " "^10 * el
    pdb = join([pdb_record(" O", " O"), pdb_record(" H", " H")], "\n")
    pdb_lenient = join(
        [
            first(pdb_record(" O", " O"), 40), first(pdb_record("CL", "CL"), 66), pdb_record(" X", "Xx"),
            pdb_record(" X", "  "), replace(pdb_record(" O", "O "), "0.117" => "  nan"),
        ], "\n"
    )
    cif = "data_t\nloop_\n_atom_site_type_symbol\n_atom_site_Cartn_x\n_atom_site_Cartn_y\n_atom_site_Cartn_z\n"
    xyz = "2\r\nw\r\nO\t0 0 0.2\r\nH 0 1.4 -0.9\r\n"
    read_xyz(IOBuffer("\ufeff" * xyz * xyz))
    read_pdb(IOBuffer(pdb))
    read_cif(IOBuffer(cif * "Fe2+ 0.0 0.0 0.0\nO 1.5 0 0\n"))
    w = InputWarning[]
    read_xyz(IOBuffer("3\n\nXx 0 0 0\nH inf 0 1\n"); source = "a.xyz", lenient = true, warnings = w)
    read_pdb(IOBuffer(pdb_lenient); source = "a.pdb", lenient = true, warnings = w)
    read_cif(IOBuffer(cif * "O 0 0\nO x 0 0\nXx 0 nan 0\n"); source = "a.cif", lenient = true, warnings = w)
    read_cif(
        IOBuffer(cif * "O 0 0 0\nloop_\n_atom_site_label\n_atom_site_Cartn_x\nO1 0\n"); source = "a.cif", lenient = true,
        warnings = w,
    )
    try
        read_xyz(IOBuffer("1\nw\nXx 0 0 0\n"))
    catch e
        e isa InputError || rethrow()
        showerror(io, e)
    end
    # The Rust-compatible formatters; a logger built with the default and with a given verbosity,
    # writing to an `IOBuffer` with no log file (`devnull`), through each of its functions; the
    # verbosity of the input keyword; and the log and output paths.
    IOm = QuantumEngine.IO
    for x in (-76.301896228438, 2.5f-4)
        IOm.fmt_fixed(x, 20, 12)
        IOm.fmt_exp(x, 3)
        IOm.fmt_exp(x, 3; width = 8)
    end
    IOm.fmt_int(3, 3)
    IOm.fmt_str("O", 4)
    IOm.fmt_str(sym("O"), 4)
    for lg in (IOm.Logger(io, devnull), IOm.Logger(io, devnull; verbosity = IOm.High))
        IOm.log_print(lg, IOm.Normal, "line")
        IOm.log_success(lg, "ok")
        IOm.log_warning(lg, "w")
        IOm.log_error(lg, "e")
        IOm.log_heading(lg, "Final Results")
        IOm.log_section(lg, "Section")
        IOm.print_atom_table(lg, [Atom("O", [0, 0, 0.2]), Atom("H", [0, 1.4, -0.9])])
        IOm.print_atom_table(lg, [Atom("O", Float32[0, 0, 0.2])])
        IOm.print_total_energy(lg, -76.301896228438)
        IOm.report_optimization_step(lg, 3, -1.1167593075, 2.5e-4)
    end
    foreach(IOm.verbosity_from_input, (0, 1, 2))
    IOm.log_path("dir/h2.inp", nothing)
    IOm.log_path("h2.inp", "h2_test")
    IOm.check_outputs(@__FILE__, ("none.log", "none.xyz"))
    IOm.check_outputs(@__FILE__, ("none.log",))
    IOm.output_base("dir/h2.log")
    # The log stream of a run; its echo is on standard output, which this process does not read.
    mktempdir() do dir
        for echo in (false, true)
            # `QuantumEngine.IO` in full: a captured `IOm` would leave the calls in the closure unresolved.
            IOm.with_run_log(joinpath(dir, "run.log"); echo) do log
                write(log, "text\n")
                write(log, UInt8('\n'))
                QuantumEngine.IO.log_print(QuantumEngine.IO.Logger(devnull, log), QuantumEngine.IO.Normal, "line")
            end
        end
    end
    # The Molden data types in Float64 and Float32, written with and without beta orbitals and read
    # back, through the default and the `source` keyword; then a reader error, rendered.
    for T in (Float64, Float32)
        atoms = [Atom("O", T[0, 0, 0.2]), Atom("H", T[0, 1.4, -0.9])]
        shells = [IOm.MoldenShell(1, 0, T[130.7, 23.8], T[0.15, 0.53]), IOm.MoldenShell(1, 1, T[5.0], T[1.0]), IOm.MoldenShell(2, 0, T[3.4], T[0.15])]
        alpha = IOm.MoldenOrbitals(T[-20.2, 0.3], T[2, 0], ones(T, 5, 2))
        for beta in (nothing, alpha)
            m = IOBuffer()
            IOm.write_molden(m, IOm.MoldenData("w", atoms, shells, alpha, beta))
            seekstart(m)
            IOm.read_molden(m)
            seekstart(m)
            IOm.read_molden(m; source = "w.molden")
        end
    end
    try
        IOm.read_molden(IOBuffer("[Molden Format]\n[Atoms] nm\n"))
    catch e
        e isa InputError || rethrow()
        showerror(io, e)
    end
    # The Q-CHK container: groups of every dataset kind, written to a stream and a file, read back from a
    # stream, bytes and a path, every typed read, and a reader error and a lookup error, rendered.
    let
        Entries = Vector{Pair{String, IOm.QChkDataset}}
        grp = IOm.QChkGroup(
            "scf", Entries(["e" => IOm.QChkDataset(-1.5), "n" => IOm.QChkDataset(3), "s" => IOm.QChkDataset(1.5f0), "t" => IOm.QChkDataset("rhf")]),
            Entries(
                [
                    "p" => IOm.QChkDataset([1.0 2.0; 3.0 4.0]), "v" => IOm.QChkDataset(Float32[1, 2]),
                    "i" => IOm.QChkDataset([1, 2, 3]), "c" => IOm.QChkDataset(ones(2, 2, 2)), "name" => IOm.QChkDataset("w"),
                ]
            )
        )
        c = IOm.QChkContainer([grp])
        m = IOBuffer()
        IOm.write_qchk(m, c)
        bytes = take!(m)
        IOm.read_qchk(IOBuffer(bytes))
        IOm.read_qchk(IOBuffer(bytes); source = "w.qchk")
        back = IOm.read_qchk(bytes)
        path = tempname()
        IOm.write_qchk(path, c)
        IOm.read_qchk(path)
        rm(path)
        IOm.qchk_groups(back)
        IOm.qchk_datasets(back, "scf")
        IOm.qchk_attributes(back, "scf")
        IOm.read_dataset(back, "scf", "p", Matrix{Float64})
        IOm.read_dataset(back, "scf", "v", Vector{Float32})
        IOm.read_dataset(back, "scf", "i", Vector{Int})
        IOm.read_dataset(back, "scf", "c", Array{Float64, 3})
        IOm.read_dataset(back, "scf", "name", String)
        IOm.read_attribute(back, "scf", "e", Float64)
        IOm.read_attribute(back, "scf", "n", Int)
        IOm.read_attribute(back, "scf", "s", Float32)
        IOm.read_attribute(back, "scf", "t", String)
        back == c
        try
            IOm.read_dataset(back, "scf", "p", Matrix{Float32})
        catch e
            e isa ArgumentError || rethrow()
            showerror(io, e)
        end
        try
            IOm.read_qchk(bytes[1:(end - 1)])
        catch e
            e isa InputError || rethrow()
            showerror(io, e)
        end
    end
    return (; io, sub, sym, w)
end

function workload_part_2(io, sym, w)
    # The input types, built with their defaults and with keywords; each word lookup on a `String`
    # and on a `SubString` token, as the parsers pass it, and `method_word` on vectors and views of
    # each; and the word lists.
    In = QuantumEngine.Input
    m = In.MethodSpec(In.CASSCF, In.AutoReference, (4, 4), 0.0)
    sv = In.SolvationSpec(; model = In.SMD, solvent = In.Solvent("dcm"), epsilon = 9.0, custom_epsilon = true)
    oniom = In.ONIOMSpec(m, In.method_word(["hf"]), [1, 2], nothing, 1)
    for inp in (
            In.InputFile(),
            In.InputFile(;
                title = "t", method = m, solvation = sv, oniom, damping = 0.2,
                constraints = [In.Constraint(In.FreezeBond, (1, 2, 0, 0), 2.0)], hubbard = [In.HubbardU("Fe", 4.0)],
            ),
        )
        In.use_fock_damping(inp)
        In.ParsedInput(inp, InputWarning[])
    end
    In.SolvationSpec()
    # The solvent table: lookups on a `String` and a `SubString`, the record, the reader and the checks.
    for w in ("Di-chloro_methane", "unknown")
        In.solvent_index(w)
        In.solvent_index(SubString(w, 1))
    end
    In.Solvent("water")
    In.Solvent("water"; solvents = In.shipped_solvents())
    In.accepted_solvents(In.shipped_solvents())
    In.check_solvents(In.shipped_solvents())
    In.solvent_table()
    In.parse_solvents("water,h2o 78.355 1.3328 0.82 0.35 103.62 0 0\nmethanol 32.613 1.3288 0.43 0.47 31.77 0 0 # c\n")
    for bad in ("water", "water x 1 0 0 0 0 0", "Water 78.36 1 0 0 0 0 0", "water 1.0 1 0 0 0 0 0")
        try
            In.parse_solvents(bad)
        catch e
            e isa InputError || rethrow()
            showerror(io, e)
        end
    end
    for f in (() -> In.Solvent("lava"), () -> In.Solvent(:x, 1.0, 1, 0, 0, 0, 0, 0), () -> In.SolventRow(String[], In.WATER))
        try
            f()
        catch e
            e isa ArgumentError || rethrow()
        end
    end
    words = (
        In.run_mode_word, In.solvation_word, In.vdw_kernel_word, In.tddft_method_word,
        In.grid_word, In.irc_direction_word, In.thermostat_word, In.compute_mode_word, In.diis_word, In.population_word,
        In.surface_word, In.switching_word, In.hubbard_projection_word,
    )
    for w in ("Opt", sym("Di-chloro_methane"), "unknown")
        foreach(f -> f(w), words)
    end
    for toks in (["casscf(4,4)"], ["libxc_gga", "101", "130"], ["libxc_hgga", "402", "0.2"], ["UHF"], ["dft"])
        In.method_word(toks)
        In.method_word(view(toks, firstindex(toks):lastindex(toks)))
        st = sym.(toks)
        In.method_word(st)
        In.method_word(view(st, firstindex(st):lastindex(st)))
    end
    foreach(
        f -> f(), (
            In.accepted_run_modes, In.accepted_methods, In.accepted_solvation_models, In.accepted_solvents,
            In.accepted_vdw_kernels, In.accepted_tddft_methods, In.accepted_grids, In.accepted_irc_directions, In.accepted_thermostats,
            In.accepted_compute_modes, In.accepted_diis_methods, In.accepted_populations, In.accepted_surfaces, In.accepted_switchings, In.accepted_hubbard_projections,
        )
    )
    # The `.inp` parser on an input with every keyword and block, through its default and its
    # keyword call and on a `SubString`; the molecule of the result; the keyword list; and a parser
    # error, rendered.
    inp_text = """
    # water
    title "Water" # inline comment
    charge 0
    multiplicity 1
    run freq
    basis 6-31G*
    method libxc_hgga 402 0.2
    scf_convergence 1e-8
    max_iterations 75
    diis_method ediis
    hubbard_projection cartesian
    conv_tol_density 1e-7
    diis_reset 0.2
    damping 0.1
    smear 0.01
    grid fine
    level_shift 0.3
    autostabilize false
    robust true
    field 0 0 0.01
    ri_j true
    ri_k true
    aux_basis def2-SVP-JKFIT
    gpu false
    checkpoint run.chk
    restart true
    ts_target_mode 2
    ts_trust_radius 0.2
    neb_k 0.3
    neb_images 9
    climbing_image false
    temp 310
    press 2
    sigma 2
    dispersion true
    zora true
    f12 true
    f12_gamma 0.9
    f12_model F12a
    nbo true
    admm true
    admm_basis cfit
    ecp def2
    vdw_kernel d3bj
    solvation smd
    solvent dcm
    epsilon 9.0
    smd_grid 194
    output out.log
    verbosity 2
    export_molden true
    export_cube true
    export_wfx true
    population mulliken lowdin
    bader_method grid
    cutoff 400
    kpoints 2 2 2
    dos_k_grid 4 4 4
    dos_sigma 0.2
    kpath G X
    oniom_model_charge 0
    oniom_model_multiplicity 1
    freeze_atom 0
    freeze_bond 0 1 1.8
    freeze_angle 1 0 2 104.5
    freeze_dihedral 0 1 2 3
    irc_step 0.05
    irc_points 12
    irc_direction fwd
    nstates 5
    tddft_method rpa
    soc true
    triplets true
    dmft true
    dmft_temp 100
    dmft_n_freq 512
    dmft_n_bath 6
    geometry angstrom
    O  0.0000  0.0000  0.1173
    H  0.0000  0.7572 -0.4692
    H  0.0000 -0.7572 -0.4692
    He 0 0 3
    Bq 0 0 2 0.5
    end
    product_geometry bohr
    O 0 0 0
    end
    charges
    0.5 0 0 3
    end
    hubbard
    O 4.0
    end
    fragments
    0 ; 1,2
    end
    cell
    5 0 0
    0 5 0
    0 0 5
    end
    pbc
    true true false
    end
    oniom
    high pbe0
    low hf
    model_atoms 0
    end
    """
    return (; In, inp_text, m)
end

function workload_part_3(In, inp_text, io)
    for p in (parse_inp(inp_text), parse_inp(inp_text; source = "w.inp", lenient = false), parse_inp(SubString(inp_text, 1)))
        molecule(p.input)
    end
    QuantumEngine.Input.overridden(d -> (d.basis = "3-21g"; nothing), parse_inp(inp_text).input; source = "w.inp")
    parse_inp("run md\ntime_step 1\nmax_steps 2\nthermostat nhc\nthermostat_chain_length 3\nthermostat_tau 9\nremove_drift true\nmd_seed 1\ntrajectory_file t.xyz\ngeometry\nHe 0 0 0\nend\n")
    parse_json("{\"geometry\": [{\"symbol\": \"He\", \"position\": [0, 0, 0]}], \"bomd\": {\"time_step\": 1, \"max_steps\": 2, \"temperature\": 9, \"thermostat\": \"nhc\", \"thermostat_chain_length\": 3, \"thermostat_tau\": 9, \"remove_drift\": true, \"md_seed\": 1, \"trajectory_file\": \"t.xyz\"}}")
    parse_inp("title t\nsolvation pcm\nepsilon 4\npcm_radii 1.1\nfragments 0;1,2\ngeometry\nO 0 0 0\nH 0 0 1\nH 0 1 0\nend\n")
    # Lenient reading: fallbacks, missing values, the solvation read in order, and a keyword and a
    # block opener inside a block.
    lenient_text = """
    dispersion False
    damping abc
    grid 7
    field 0.1 x 0.3
    kpoints 2 x 2
    population foo
    tddft_method foo
    pcm_radii 1.1
    solvation pcm
    solvent
    epsilon
    pcm_grid
    method casscf(4)
    nbo
    output
    oniom_model_charge
    geometry
    Foo@ 0 0 0
    O 0 0 0
    charge 0
    H 0 0 1
    H 0 1 0
    pbc
    1 T F
    end
    hubbard
    O 4.0
    O 5.0
    """
    molecule(parse_inp(lenient_text; source = "w.inp", lenient = true).input)
    In.accepted_keywords()
    try
        parse_inp("charge 0\n")
    catch e
        e isa InputError || rethrow()
        showerror(io, e)
    end
    # Structured input: a JSON text with every section, read through the default and the keyword
    # calls; a tree built with each `Node` constructor and read strictly and, with every lenient
    # case, leniently; and a walker error, rendered.
    json_text = """
    {"title": "w", "charge": 0, "multiplicity": 1, "basis": "STO-3G", "method": "b3lyp", "mode": "opt",
     "dispersion": true, "zora": false, "hubbard": {"O": 4.0}, "vdw_kernel": "d3bj", "unit": "angstrom",
     "scf": {"max_iter": 75, "conv_energy": 1e-8, "use_ri_j": true, "use_ri_k": false, "aux_basis": "jk",
             "gpu": true, "diis_method": "ediis", "verbosity": 2, "checkpoint": "a.chk",
             "load_checkpoint": false, "damping": 0.1, "smearing": 0.0, "grid": 2, "auto_stabilize": true,
             "robust_convergence": false, "level_shift": 0.2, "field": [0.0, 0.0, 0.01], "pw_cutoff": 300.0,
             "lattice": [[5.0, 0, 0], [0, 5.0, 0], [0, 0, 5.0]], "pbc": [true, true, false], "admm": true,
             "admm_basis": "cfit", "population": ["mulliken"], "kpoints": [2, 2, 2], "kpath": ["G", "X"],
             "use_dmft": true, "dmft_options": {"temperature": 500.0, "n_matsubara": 64, "n_bath": 2,
             "u_map": {"O": 4.0}, "j_map": {"O": 0.9}}},
     "solvation": {"model": "smd", "solvent": "water", "grid_order": 110, "probe_radius": 0.4},
     "oniom": {"high": "pbe0", "low": "hf", "model_atoms": [0], "model_charge": 0, "model_multiplicity": 1},
     "tddft": {"num_states": 3, "method": "tda", "soc": false, "triplets": true},
     "exports": {"molden": true, "cube": false, "wfx": true}, "f12": {"gamma": 1.1, "model": "F12a"},
     "f12_model": "F12b", "irc_step_size": 0.1, "irc_max_points": 20, "irc_direction": "both",
     "constraints": [{"freeze_atom": 0}, {"freeze_bond": [0, 1], "target": 1.8}, {"freeze_angle": [1, 0, 2], "target": 104.5}],
     "geometry": [{"symbol": "O", "position": [0.0, 0.0, 0.1173]}, {"symbol": "H", "x": 0.0, "y": 0.7572, "z": -0.4692},
                  {"symbol": "H", "position": [0.0, -0.7572, -0.4692]}]}
    """
    for p in (parse_json(json_text), parse_json(json_text; source = "w.json", lenient = false))
        molecule(p.input)
    end
    In.json_node(SubString(json_text, 1))
    N = In.Node
    atom(s, z) = N(["symbol", "position"], [N(s), N(N[N(0.0), N(0), N(z)])])
    tree = N(
        ["geometry", "unit", "title", "f12", "solvation", "scf", "mode", "constraints", "tddft", "method", "lattice"],
        [
            N(N[atom("H", -0.7), N(["symbol", "x", "y"], [N("H"), N(0.0), N("y")])]), N("nm"), N(1), N(1.5),
            N(["model", "surface", "epsilon", "radii_scaling"], [N("pcm"), N("blob"), N(4), N(nothing)]),
            N(["max_iter", "foo", "field", "kpoints", "damping"], [N(true), N(1), N(N[N(1.0)]), N(N[N(1), N(-0.5), N(1)]), N(NaN)]),
            N("zzz"), N(N[N(["freeze_bond"], [N(N[N("a")])]), N(["freeze_angle", "target"], [N(N[N(0), N(1), N(2), N(3)]), N(90.0)])]),
            N(["method"], [N("cis")]), N("casscf"), N(N[N(N[N(1.0), N(0.0)]), N(N[N(0.0), N(1.0), N(0.0)]), N(N[N(0.0), N(0.0), N(1.0)])]),
        ],
    )
    for lenient in (false, true)
        try
            In.parse_structured(tree; source = "w.json", lenient)
        catch e
            e isa InputError || rethrow()
            showerror(io, e)
        end
    end
    In.parse_structured(N(["geometry"], [N(N[atom("H", -0.7), atom("H", 0.7)])]); source = "w.json")
    # Structured input from a `Dict`: every value kind, through `parse_dict` in both modes and
    # `node` with and without a source; and each `node` error rendered.
    h2 = Any[Dict{String, Any}("symbol" => "H", "position" => Any[0.0, 0, Int32(-1)]), Dict("symbol" => "H", "x" => 0.0f0, "y" => 0.0, "z" => 0.7)]
    d = Dict{String, Any}(
        "title" => SubString("xw", 2), "charge" => Int8(0), "zora" => false, "unit" => "bohr", "f12_model" => nothing,
        "aux" => missing, "hubbard" => Dict("O" => 4.0), "geometry" => h2,
    )
    for lenient in (false, true)
        try
            parse_dict(d; source = "w.yaml", lenient)
        catch e
            e isa InputError || rethrow()
            showerror(io, e)
        end
    end
    parse_dict(Dict{String, Any}("unit" => "bohr", "geometry" => h2); source = "w.yaml")
    In.node(d)
    In.node(d; source = "w.yaml")
    # Every concrete dictionary and vector type the reader tells apart, and each scalar type.
    In.node(
        Dict{String, Any}(
            "n" => nothing, "m" => missing, "b" => true, "i8" => Int8(1), "i16" => Int16(1), "i32" => Int32(1),
            "u8" => UInt8(1), "u16" => UInt16(1), "u32" => UInt32(1), "u64" => UInt64(1), "i128" => Int128(1),
            "u128" => UInt128(1), "big" => big(1), "f16" => Float16(1), "f32" => 1.0f0, "ss" => SubString("xy", 2),
            "vf" => [1.0], "vi" => [1], "vs" => ["a"], "vb" => [true], "vvf" => [[1.0]], "vva" => Vector{Any}[[1]],
            "vd" => [Dict{String, Any}("k" => 1)], "vda" => [Dict{Any, Any}("k" => 1)],
            "df" => Dict("k" => 1.0), "di" => Dict("k" => 1), "ds" => Dict("k" => "v"), "db" => Dict("k" => true),
            "dia" => Dict{Any, Any}(SubString("kk", 1, 1) => 1), "id" => IdDict{Any, Any}("k" => 1),
        ),
    )
    for bad in (
            Dict{Any, Any}(1 => 2), Dict("a" => Dict(:k => 1)), Dict("a" => 'c'), Dict("a" => Int128(2)^70),
            IdDict{Any, Any}("a" => 1, SubString("ab", 1, 1) => 2), Dict("a" => Dict(:k => 1.0)),
            Dict("a" => Dict(:k => "v")), Dict("a" => Dict{Symbol, Any}(:k => 1)), Dict{Any, Any}(true => 1),
            Dict{Any, Any}(1.5 => 1), Dict{Any, Any}('c' => 1), Dict{Any, Any}((1, 2) => 1), Dict{Any, Any}(SubString("ab", 1, 1) => 1, "a" => 2),
            Dict("a" => big"1.5"), Dict("a" => (1, 2)), Dict("a" => Dict("k" => [1.0])), Dict("a" => view([1, 2], 1:1)),
            Dict("a" => Dict("k" => 1)), Dict{String, Any}("a" => UInt64(2)^63), Dict{String, Any}("a" => big(2)^70),
            Dict{String, Any}("a" => Any[UInt128(2)^70]), Dict("a" => Dict{Any, Any}(:k => 1)),
        )
        try
            In.node(bad)
        catch e
            e isa InputError || rethrow()
            showerror(io, e)
        end
    end
    return (; atom, d, json_text)
end

function workload_part_4(In, io, json_text, sub)
    # Input files by extension: `.inp`, JSON, a YAML path (refused) and the molecule files, a multi-frame xyz in both
    # modes, an xyz frame of no atoms in both modes, a directory, and the format lookup on a
    # `SubString`.
    dir = mktempdir()
    files = (
        "w.inp" => "geometry bohr\nH 0 0 -0.7\nH 0 0 0.7\nend\n",
        "w.json" => json_text,
        "w.yaml" => "unit: bohr\n",
        "w.xyz" => "2\nh2\nH 0 0 0\nH 0 0 0.74\n",
        "f.xyz" => "1\na\nH 0 0 0\n1\nb\nH 0 0 1\n",
        "e.xyz" => "0\nempty\n",
        "w.pdb" => "ATOM      1  H   HOH A   1       0.000   0.000   0.000  1.00  0.00           H\n",
        "w.cif" => "data_w\nloop_\n_atom_site_type_symbol\n_atom_site_Cartn_x\n_atom_site_Cartn_y\n_atom_site_Cartn_z\nH 0 0 0\n",
    )
    for (name, text) in files
        path = joinpath(dir, name)
        write(path, text)
        for lenient in (false, true)
            try
                parse_input(path; lenient)
            catch e
                e isa InputError || rethrow()
                showerror(io, e)
            end
        end
        name in ("f.xyz", "e.xyz", "w.yaml") || parse_input(path)
    end
    # A directory, which is rejected before it is read.
    sub = mkpath(joinpath(dir, "d.xyz"))
    for path in (sub, joinpath(dir, "d.xyz", "")), lenient in (false, true)
        try
            parse_input(path; lenient)
        catch e
            e isa InputError || rethrow()
            showerror(io, e)
        end
    end
    In.input_format(SubString("xw.JSON", 2))
    rm(dir; recursive = true)
    # The shell geometry helpers, each of the seven basis types built in Float64 and Float32, the AO
    # ranges, and the shell pairs iterated, counted and typed.
    B = QuantumEngine.Basis
    for T in (Float64, Float32)
        B.ncart(2)
        B.cartesian_component(3, 5)
        B.primitive_norm(T(0.8), 1, 1, 0)
        e, c = T[3.425250914, 0.6239137298], T[0.1543289673, 0.5353281423]
        B.contraction_renorm(e, c, 1)
        p = B.Primitive(T(0.8), T(0.5))
        sp = B.ShellSpec(1, [p], 3)
        ch = B.ECPChannel(0, [1], T[1.5], T[-2.0])
        B.ElementBasis("Na", [sp], B.ECPPotential("Na", 10, 0, [ch]))
        r = SVector{3, T}(0, 0, 0)
        shells = [B.Shell(r, 1, 0, e, c, 0), B.Shell(r, 1, 1, e, c, 1)]
        bs = B.BasisSet(shells, 4, "w")
        foreach(B.ao_range, bs.shells)
        pairs = B.shell_pairs(bs)
        length(pairs)
        eltype(pairs)
        foreach(identity, pairs)
    end
    # The `.gbs` reader on an `IOBuffer` (a file with S, SP and D shells and an ECP section) and on a
    # temporary file, through the default and the `source` keyword; then one input of each reader
    # error, rendered.
    gbs = "****\n! c\nH 0\nS 2 1.00\n 0.34D+01 0.15D+00\n 0.62 0.53\n****\nNA 0\nS 1 1.00\n 0.5 1.0\n" *
        "SP 1 1.00\n 0.5 0.3 0.7\nD 1 1.00\n 0.8 1.0\n****\nNA 0\nNA-ECP 1 10\np potential\n1\n" *
        "1 175.5 -10.0\ns-p potential\n1\n0 243.4 3.0\n"
    B.parse_gbs(IOBuffer(gbs))
    B.parse_gbs(IOBuffer(gbs); source = "w.gbs")
    gdir = mktempdir()
    gpath = joinpath(gdir, "w.gbs")
    write(gpath, gbs)
    B.read_element_basis(gpath, "Na")
    # A basis block left open at EOF, with `d` exponent markers.
    B.parse_gbs(IOBuffer("C 0\nS 1 1.00\n 0.5d+00 0.1d+01\nSP 1 1.00\n 0.5 0.3 0.7\n"); source = "w.gbs")
    ecp_head = "NA 0\nNA-ECP 1 10\n"
    for bad in (
            "Xx 0\n", "H 0\nQ 1\n", "H 0\nS\n", "H 0\nS x\n", "H 0\nS 1 1.2\n", "H 0\nS 1\n 1.0\n",
            "H 0\nS 1\n x 1\n", "H 0\nS 2\n 1 1\n****\n", "H 0\nS 1\n -1 1\n", "H 0\nS 1\n 1 NaN\n",
            "C 0\nSP 1\n 1 1 Inf\n", "H 0\nS 1\n 1 0\n****\n", "S 3 1.00\n", "C 0\n****\n", "C 0\n",
            "C 0\nS 1\n 1 1\nN 0\n", "C 0\nS 1\n 1 1\n****\nC 0\nS 1\n 1 1\n****\n", "C 0\nP 2\n 1 1\n",
            "NA 0\nMG-ECP 1 10\n", "NA 0\nNA-ECP 7 10\n", ecp_head * "x\n", ecp_head * "p potential\nx\n",
            ecp_head * "p potential\n1\n1 1\n", ecp_head * "p potential\n1\n1.5 1 1\n",
            ecp_head * "p potential\n1\n1 x 1\n", ecp_head * "p potential\n2\n1 1 1\n****\n",
            ecp_head * "p potential\n2\n1 1 1\n", ecp_head * "p potential\n1\n1 1 1\n****\n",
            ecp_head * "p potential\n1\n1 1 1\n", ecp_head * "p potential\n", ecp_head * "p potential\n1\n1 1 1\n" * ecp_head,
            "C 0\nSP 1\n 1 1\n", "H 0\nS 1\n 1e300 1\n", "H 0\nS 1\n 1 1e200\n", "NA 0\nNA-ECP 1 12\n",
            ecp_head * "p potential\n1\n1 NaN 1\n", ecp_head * "p potential\n1\n1 -2 1\n",
            ecp_head * "p potential\n1\n1 1 Inf\n", ecp_head * "p potential\n1\n-1 1 1\n",
        )
        try
            B.parse_gbs(IOBuffer(bad); source = "w.gbs")
        catch e
            e isa BasisError || rethrow()
            showerror(io, e)
        end
    end
    try
        B.read_element_basis(gpath, "Xe")
    catch e
        e isa BasisError || rethrow()
        showerror(io, e)
    end
    # The ECP JSON reader on an `IOBuffer`, through the default and the `source` keyword, and on a
    # temporary file; then one input of each reader error, rendered.
    ecp = """[{"symbol": "br", "z_core": 28, "l_max": 1, "projectors": [
    {"l": 0, "primitives": [{"n": 2, "alpha": 2.85, "coeff": 14}]},
    {"l": 1, "primitives": [{"n": 2, "alpha": 1e400, "coeff": 8.6}]}]}]"""
    QuantumEngine.IO.parse_json_value(ecp)
    for out in (IOBuffer(), devnull)
        QuantumEngine.IO.write_json(out, QuantumEngine.IO.parse_json_value("[null, true, 1, 1.5, 123456789012345678901, {\"a\": \"b\\n\\\"\"}]"))
    end
    QuantumEngine.IO.parse_json_value(SubString(ecp, 1))
    B.parse_ecp_json(IOBuffer(replace(ecp, "1e400" => "2.15")))
    B.parse_ecp_json(IOBuffer(replace(ecp, "1e400" => "2.15")); source = "w.json")
    jpath = joinpath(gdir, "w.json")
    write(jpath, replace(ecp, "1e400" => "2.15"))
    B.read_ecp_json(jpath)
    for bad in (
            ecp, "{}", "[{", "[3]", "[{\"symbol\": \"Br\", \"symbol\": 1}]", "[{\"zcore\": 1}]", "[{}]",
            replace(ecp, "\"br\"" => "\"Xx\""), replace(ecp, "\"br\"" => "true"), replace(ecp, "28" => "-1"), replace(ecp, "28" => "36"), replace(ecp, "\"n\": 2" => "\"n\": -1"; count = 1),
            replace(ecp, "28" => "99999999999999999999"), replace(ecp, "28" => "null"),
            replace(ecp, "\"l\": 1" => "\"l\": 5"), replace(ecp, "\"alpha\": 2.85" => "\"alpha\": \"x\""), replace(ecp, "\"alpha\": 2.85" => "\"alpha\": -1.5"),
            replace(ecp, "[{\"l\"" => "{\"l\""; count = 1), "[" * ecp[2:(end - 1)] * ", " * ecp[2:(end - 1)] * "]",
        )
        try
            B.parse_ecp_json(IOBuffer(bad); source = "w.json")
        catch e
            e isa BasisError || rethrow()
            showerror(io, e)
        end
    end
    # The basis names on `String` and `SubString{String}` names, the search path through its default
    # and its keyword call, and the file lookup: found, not found and with a path separator, rendered.
    for name in ("6-31G**", SubString(" def2-SVP-JKFIT ", 2))
        B.normalize_basis_name(name)
        B.candidate_stems(name)
        B.stem_variants(name)
    end
    return (; B, gdir)
end

function workload_part_5(B, atom, d, gdir, io)
    B.basis_search_paths()
    B.basis_search_paths(env = Dict("QUANTUM_ENGINE_BASIS_DIR" => gdir), exe_dir = gdir)
    B.locate_basis_file("W"; paths = [gdir])
    for name in ("absent-basis", "../w")
        try
            B.locate_basis_file(name)
        catch e
            e isa BasisError || rethrow()
            showerror(io, e)
        end
    end
    # The molecular basis of water in 6-31g, in Float64 through the default method and its keyword
    # call and in Float32, with and without a logger, and with the note for the oracle's placeholder
    # name; then one input of each build error, rendered.
    data = [joinpath(pkgdir(QuantumEngine), "data", "basis_sets")]
    water = Molecule([Atom("O", [0.0, 0.0, 0.22]), Atom("H", [0.0, 1.43, -0.89]), Atom("H", [0.0, -1.43, -0.89])])
    lg = QuantumEngine.IO.Logger(io, devnull)
    build_basis(water, "6-31g")
    build_basis(water, "6-31g"; paths = data, logger = lg)
    build_basis(water, SubString(" def2-SVP-JKFIT", 2); paths = data, logger = lg)
    build_basis(water, "6-31g", Float32; paths = data)
    build_basis(water, "6-31g", Float32; paths = data, logger = lg)
    write(joinpath(gdir, "big.gbs"), "H 0\nS 1 1.00\n 1e39 1.0\n****\n")
    write(joinpath(gdir, "cbig.gbs"), "H 0\nS 2 1.00\n 1.0 1e20\n 2.0 1e20\n****\n")
    h = Molecule([Atom("H", [0.0, 0.0, 0.0])])
    for (mol, name, T, paths) in (
            (Molecule([Atom("Xe", [0.0, 0.0, 0.0])]), "6-31g", Float64, data),
            (Molecule([Atom("Ag", [0.0, 0.0, 0.0])]), "def2-universal-jkfit", Float64, data),
            (Molecule([Atom("Na", [0.0, 0.0, 0.0])]), "lanl2dz", Float64, data),
            (h, "big", Float32, [gdir]), (h, "cbig", Float32, [gdir]),
        )
        try
            build_basis(mol, name, T; paths)
        catch e
            (e isa BasisError || e isa QuantumEngine.NotImplemented) || rethrow()
            showerror(io, e)
        end
    end
    rm(gdir; recursive = true)
    # The Boys function in Float64 and Float32, below and above BOYS_T_LARGE; then one input of each
    # error, including the method for other number types.
    for t in (2.5, 40.0)
        boys!(zeros(17), 16, t)
        boys!(zeros(Float32, 17), 16, Float32(t))
        boys(16, t)
        boys(16, Float32(t))
    end
    for (F, n, t) in ((zeros(30), 23, 1.0), (zeros(3), -1, 1.0), (zeros(3), 2, -1.0), (zeros(4), 8, 1.0))
        try
            boys!(F, n, t)
        catch e
            e isa Union{ArgumentError, DimensionMismatch} || rethrow()
        end
    end
    for (F, t) in ((zeros(BigFloat, 3), big(1.0)), (zeros(3), 1.0f0))
        try
            boys!(F, 2, t)
        catch e
            e isa ArgumentError || rethrow()
        end
    end
    # erf and erfc of `Integrals.Special` in Float64 and Float32, in each interval of each, and NaN.
    for x in (0.25, -0.25, 1.5, -1.5, 5.0, -5.0, 7.0, 30.0, -30.0, NaN)
        QuantumEngine.Integrals.Special.erf(x)
        QuantumEngine.Integrals.Special.erfc(x)
        QuantumEngine.Integrals.Special.erf(Float32(x))
        QuantumEngine.Integrals.Special.erfc(Float32(x))
    end
    # The Hermite coefficients in Float64 and Float32 with the default and an explicit E00, and
    # their two errors; then the shell-pair data of water in 6-31g in Float64 and Float32 at both
    # derivative orders, and its two errors.
    Integrals = QuantumEngine.Integrals
    # The Float64 integral thresholds through the call without a type parameter.
    Integrals.IntegralThresholds()
    Integrals.IntegralThresholds(; density = 0.0)
    for T in (Float64, Float32)
        E = zeros(T, 4, 3, 6)
        Integrals.hermite_E!(E, 3, 2, T(0.5), T(1.2), T(0.7))
        Integrals.hermite_E!(E, 3, 2, T(0.5), T(1.2), T(0.7), one(T))
        for (la, lb) in ((4, 2), (-1, 2))
            try
                Integrals.hermite_E!(E, la, lb, T(0.5), T(1.2), T(0.7))
            catch e
                e isa Union{ArgumentError, DimensionMismatch} || rethrow()
            end
        end
        bs = build_basis(water, "6-31g", T; paths = data)
        Integrals.ShellPairData(bs)
        Integrals.ShellPairData(bs; deriv_order = 1)
        z = SVector{3, T}(0, 0, 0)
        h = QuantumEngine.Basis.BasisSet([QuantumEngine.Basis.Shell(z, 1, 6, T[1], T[1], 0)], 28, "h")
        for (b, d) in ((bs, 2), (h, 0))
            try
                Integrals.ShellPairData(b; deriv_order = d)
            catch e
                e isa ArgumentError || rethrow()
            end
        end
        Integrals.pair_index(3, 2)
        # The Hermite Coulomb table with the default and an explicit Boys function, its index and
        # length, and its four errors.
        PC = SVector{3, T}(0.3, -0.5, 1.1)
        R = zeros(T, Integrals.hermite_R_length(8))
        F = zeros(T, 9)
        Integrals.hermite_R!(R, F, 8, T(0.8), PC)
        Integrals.hermite_R!(R, F, 8, T(0.8), PC, Integrals.boys!)
        Integrals.hermite_index(2, 1, 0)
        for (Rs, Fs, L) in ((R, F, 23), (R, F, -1), (zeros(T, 4), F, 8), (R, zeros(T, 4), 8))
            try
                Integrals.hermite_R!(Rs, Fs, L, T(0.8), PC)
            catch e
                e isa Union{ArgumentError, DimensionMismatch} || rethrow()
            end
        end
        # The one-electron workspace through its default and its keyword call, the workspace
        # forms and the allocating forms of the overlap, kinetic and nuclear-attraction matrices,
        # the core Hamiltonian, and their two errors.
        ws = Integrals.OneElectronWorkspace(bs)
        Integrals.OneElectronWorkspace(bs; boys = Integrals.boys!)
        M = zeros(T, bs.nao, bs.nao)
        Integrals.overlap!(M, bs, ws)
        Integrals.kinetic!(M, bs, ws)
        Integrals.nuclear_attraction!(M, bs, water, ws)
        Integrals.overlap(bs)
        Integrals.kinetic(bs)
        Integrals.nuclear_attraction(bs, water)
        Integrals.core_hamiltonian(bs, water)
        for f in (() -> Integrals.OneElectronWorkspace(h), () -> Integrals.overlap!(zeros(T, 2, 2), bs, ws))
            try
                f()
            catch e
                e isa Union{ArgumentError, DimensionMismatch} || rethrow()
            end
        end
        # The dipole with its default and an explicit origin, the angular momentum, and the ESP
        # matrix with its default and an explicit Boys function.
        o = SVector{3, T}(0.1, -0.2, 0.3)
        Integrals.dipole(bs)
        Integrals.dipole(bs; origin = o)
        Integrals.angular_momentum(bs; origin = o)
        Integrals.esp_matrix(bs, o)
        Integrals.esp_matrix(bs, o; boys = Integrals.boys!)
        # The integral thresholds through the positional and keyword calls, the ERI engine through its
        # default and keyword calls, the shell-quartet ERIs for (pp|pp) and (dd|dd), the Schwarz
        # bounds, and the three ERI errors.
        Integrals.IntegralThresholds{T}()
        Integrals.IntegralThresholds{T}(; schwarz = 1.0e-10)
        Integrals.IntegralThresholds{T}(1.0e-12, 1.0e-12, 1.0e-15, 1.0e-18, 45)
        eng = Integrals.MDEngine(bs)
        Integrals.MDEngine(bs; thresholds = Integrals.IntegralThresholds{T}(), boys = Integrals.boys!, deriv_order = 1)
        Integrals.schwarz_bounds(eng)
        ews = Integrals.ERIWorkspace(4, T)
        ip = findfirst(s -> s.l == 1, bs.shells)::Int
        Integrals.eri_shell_quartet!(zeros(T, 3, 3, 3, 3), ews, eng, ip, ip, ip, ip)
        bsd = build_basis(water, "6-31g*", T; paths = data)
        engd = Integrals.MDEngine(bsd)
        id = findfirst(s -> s.l == 2, bsd.shells)::Int
        Integrals.eri_shell_quartet!(zeros(T, 6, 6, 6, 6), engd.workspaces[1], engd, id, id, id, id)
        for f in (
                () -> Integrals.eri_shell_quartet!(zeros(T, 1, 1, 1, 1), ews, eng, ip, ip, ip, ip),
                () -> Integrals.ERIWorkspace(-1, T), () -> Integrals.IntegralThresholds{T}(; schwarz = -1),
            )
            try
                f()
            catch e
                e isa Union{ArgumentError, DimensionMismatch} || rethrow()
            end
        end
        # The J/K workspace; `jk!` with one and two densities and without K, `coulomb!` and
        # `exchange!`; and their errors: another engine, a density of the wrong size and three
        # densities.
        jws = Integrals.JKWorkspace(eng)
        n = bs.nao
        P = Matrix{T}(undef, n, n)
        for j in 1:n, i in 1:n
            P[i, j] = T(1) / (i + j)
        end
        J, K, J2, K2 = zeros(T, n, n), zeros(T, n, n), zeros(T, n, n), zeros(T, n, n)
        Integrals.jk!((J,), (K,), jws, eng, (P,))
        Integrals.jk!((J,), (K,), jws, eng, (P,); want_K = false)
        Integrals.jk!((J, J2), (K, K2), jws, eng, (P, P))
        Integrals.coulomb!(J, jws, eng, P)
        Integrals.exchange!(K, jws, eng, P)
        for f in (
                () -> Integrals.jk!((J,), (K,), jws, engd, (P,)), () -> Integrals.coulomb!(J, jws, engd, P),
                () -> Integrals.exchange!(K, jws, engd, P), () -> Integrals.jk!((J,), (K,), jws, eng, (K2[1:2, 1:2],)),
                () -> Integrals.jk!((J, J, J), (K, K, K), jws, eng, (P, P, P)),
            )
            try
                f()
            catch e
                e isa Union{ArgumentError, DimensionMismatch} || rethrow()
            end
        end
        # The threaded J/K and one-electron workspaces on two workers, when the process has two
        # default threads (`check.jl` requires them): `jk!` with one and two densities and without
        # K, `coulomb!`, `exchange!`, the one-electron matrices and `close`; the serial `close`;
        # and the constructors' errors.
        if Threads.nthreads(:default) >= 2
            tws = Integrals.JKWorkspace(eng; nworkers = 2)
            Integrals.jk!((J,), (K,), tws, eng, (P,))
            Integrals.jk!((J,), (K,), tws, eng, (P,); want_K = false)
            Integrals.jk!((J, J2), (K, K2), tws, eng, (P, P))
            Integrals.coulomb!(J, tws, eng, P)
            Integrals.exchange!(K, tws, eng, P)
            close(tws)
            tow = Integrals.OneElectronWorkspace(bs; nworkers = 2)
            Integrals.overlap!(M, bs, tow)
            Integrals.kinetic!(M, bs, tow)
            Integrals.nuclear_attraction!(M, bs, water, tow)
            close(tow)
        end
        close(jws)
        close(ws)
        for f in (
                () -> Integrals.JKWorkspace(eng; nworkers = 0), () -> Integrals.JKWorkspace(eng; nworkers = 2, memory_limit_bytes = 1),
                () -> Integrals.JKWorkspace(eng; nworkers = 10^6), () -> Integrals.OneElectronWorkspace(bs; nworkers = 0),
                () -> Integrals.OneElectronWorkspace(bs; nworkers = 2, memory_limit_bytes = 1),
                () -> Integrals.OneElectronWorkspace(bs; nworkers = 10^6),
            )
            try
                f()
            catch e
                e isa ArgumentError || rethrow()
            end
        end
        # The packed ERI store; its `jk!` with one and two densities and without K; and its errors:
        # the memory limit, a density of the wrong size and three densities.
        store = Integrals.PackedERI(eng; memory_limit_bytes = 10^7)
        Integrals.jk!((J,), (K,), store, (P,))
        Integrals.jk!((J,), (K,), store, (P,); want_K = false)
        Integrals.jk!((J, J2), (K, K2), store, (P, P))
        for f in (
                () -> Integrals.PackedERI(eng; memory_limit_bytes = 10), () -> Integrals.jk!((J,), (K,), store, (K2[1:2, 1:2],)),
                () -> Integrals.jk!((J, J, J), (K, K, K), store, (P, P, P)),
            )
            try
                f()
            catch e
                e isa Union{ArgumentError, DimensionMismatch} || rethrow()
            end
        end
        # The packed J/K workspace, serial and (with two default threads) threaded on two workers,
        # with the threaded build of the store: `jk!` with one and two densities and without K,
        # `park!`, `unpark!`, `close`; and the errors: the worker count, the memory limit, the
        # density count and a density of the wrong size.
        pws = Integrals.PackedJKWorkspace(store)
        Integrals.jk!((J,), (K,), pws, (P,))
        close(pws)
        if Threads.nthreads(:default) >= 2
            Integrals.PackedERI(eng; memory_limit_bytes = 10^7, nworkers = 2)
            tpw = Integrals.PackedJKWorkspace(store; nworkers = 2)
            Integrals.jk!((J,), (K,), tpw, (P,))
            Integrals.jk!((J,), (K,), tpw, (P,); want_K = false)
            Integrals.jk!((J, J2), (K, K2), tpw, (P, P))
            Integrals.park!(tpw)
            Integrals.unpark!(tpw)
            for f in (() -> Integrals.jk!((J, J, J), (K, K, K), tpw, (P, P, P)), () -> Integrals.jk!((J,), (K,), tpw, (K2[1:2, 1:2],)))
                try
                    f()
                catch e
                    e isa Union{ArgumentError, DimensionMismatch} || rethrow()
                end
            end
            close(tpw)
        end
        for f in (
                () -> Integrals.PackedJKWorkspace(store; nworkers = 0), () -> Integrals.PackedJKWorkspace(store; nworkers = 2, memory_limit_bytes = 1),
                () -> Integrals.PackedJKWorkspace(store; nworkers = 10^6), () -> Integrals.PackedERI(eng; memory_limit_bytes = 10^7, nworkers = 0),
            )
            try
                f()
            catch e
                e isa ArgumentError || rethrow()
            end
        end
        # Density fitting: the metric with its default and an explicit Boys function, the
        # three-center integrals, the in-core and the direct context through the default and the
        # keyword calls with their J, K and `close`; the threaded direct and in-core contexts on two
        # workers, when the process has two default threads; and the errors: the
        # worker and orbital counts, an orbital matrix too wide, a density of the wrong size, a
        # three-center workspace too small, and (Float32) a metric too ill-conditioned.
        orc = [joinpath(pkgdir(QuantumEngine), "test", "oracle", "basis")]
        aux = build_basis(water, "oracle-def2-svp-jkfit", T; paths = orc)
        Integrals.two_center(aux)
        Integrals.two_center(aux; boys = Integrals.boys!)
        np = n * (n + 1) ÷ 2
        Integrals.three_center!(zeros(T, np, aux.nao), Integrals.ERIWorkspace(eng, aux), eng, aux)
        Cocc = P[:, 1:3]
        ric = Integrals.RIContext(bs, aux)
        rid = Integrals.RIContext(
            bs, aux; memory_limit_bytes = 0, max_occupied = 4, boys = Integrals.boys!,
            deriv_order = 0, nworkers = 1,
        )
        for ctx in (ric, rid)
            Integrals.ri_coulomb!(J, ctx, P)
            Integrals.ri_exchange!(K, ctx, Cocc)
        end
        if Threads.nthreads(:default) >= 2
            rit = Integrals.RIContext(bs, aux; memory_limit_bytes = 0, nworkers = 2)
            Integrals.ri_coulomb!(J, rit, P)
            Integrals.ri_exchange!(K, rit, Cocc)
            close(rit)
            close(Integrals.RIContext(bs, aux; nworkers = 2))
        end
        for f in (
                () -> Integrals.RIContext(bs, aux; nworkers = 0),
                () -> Integrals.RIContext(bs, aux; max_occupied = -1), () -> Integrals.ri_exchange!(K, rid, P),
                () -> Integrals.ri_coulomb!(J, ric, K2[1:2, 1:2]), () -> Integrals.ri_exchange!(K, ric, K2[1:2, 1:2]),
                () -> Integrals.three_center!(zeros(T, np, aux.nao), Integrals.ERIWorkspace(1, T), eng, aux),
                () -> T === Float32 && Integrals.RIContext(bs, build_basis(water, "def2-universal-jkfit", T; paths = data)),
            )
            try
                f()
            catch e
                e isa Union{ArgumentError, DimensionMismatch, NotImplemented} || rethrow()
            end
        end
        # The MO transforms: (ia|jb) and (ij|ab) on the engine, the density-fitted MO tensor on the
        # in-core and the direct context, and the error of a coefficient matrix without nao rows.
        Cvir = P[:, 4:5]
        Integrals.mo_eri_ovov(eng, Cocc, Cvir)
        Integrals.mo_eri_oovv(eng, Cocc, Cvir)
        Integrals.ri_mo_tensor(ric, Cocc, Cvir)
        Integrals.ri_mo_tensor(rid, Cocc, Cvir)
        for f in (
                () -> Integrals.mo_eri_ovov(eng, Cocc[1:2, :], Cvir), () -> Integrals.mo_eri_oovv(eng, Cocc, Cvir[1:2, :]),
                () -> Integrals.ri_mo_tensor(ric, Cocc[1:2, :], Cvir), () -> Integrals.ri_mo_tensor(ric, Cocc, Cvir[1:2, :]),
            )
            try
                f()
            catch e
                e isa Union{ArgumentError, DimensionMismatch} || rethrow()
            end
        end
        # The first derivatives: the one-electron gradients on a serial and, with two default threads, a
        # threaded workspace, with and without the operator term; the ERI gradient workspace and its
        # contraction with one and two densities; the RI gradients; and their errors: an engine and a
        # context of derivative order 0, an atom outside the molecule, another engine, and a G, a Γ and
        # a Γ2 of the wrong size.
        nd = bsd.nao
        wsd = Integrals.OneElectronWorkspace(bsd)
        dX = (zeros(T, nd, nd), zeros(T, nd, nd), zeros(T, nd, nd))
        Integrals.overlap_gradient!(dX, bsd, 1, wsd)
        Integrals.kinetic_gradient!(dX, bsd, 2, wsd)
        Integrals.nuclear_attraction_gradient!(dX, bsd, water, 1, wsd)
        Integrals.nuclear_attraction_gradient!(dX, bsd, water, 2, wsd; include_operator_derivative = false)
        if Threads.nthreads(:default) >= 2
            wst = Integrals.OneElectronWorkspace(bsd; nworkers = 2)
            Integrals.overlap_gradient!(dX, bsd, 1, wst)
            Integrals.kinetic_gradient!(dX, bsd, 1, wst)
            Integrals.nuclear_attraction_gradient!(dX, bsd, water, 1, wst)
            close(wst)
        end
        engg = Integrals.MDEngine(bsd; deriv_order = 1)
        gws = Integrals.ERIGradientWorkspace(engg)
        G = zeros(T, 3, 3)
        Pd = fill(T(0.01), nd, nd)
        Integrals.eri_gradient_contract!(G, gws, engg, (Pd,); exx = 0.25)
        Integrals.eri_gradient_contract!(G, gws, engg, (Pd, Pd); exx = 1)
        if Threads.nthreads(:default) >= 2
            gwt = Integrals.ERIGradientWorkspace(engg; nworkers = 2)
            Integrals.eri_gradient_contract!(G, gwt, engg, (Pd,); exx = 0.25)
            Integrals.eri_gradient_contract!(G, gwt, engg, (Pd, Pd); exx = 1)
            close(gwt)
        end
        rig = Integrals.RIContext(bs, aux; deriv_order = 1)
        Integrals.ri_three_center_gradient!(G, rig, fill(T(0.01), np, aux.nao))
        for w in 1:min(2, Threads.nthreads(:default))
            tws = Integrals.ThreeCenterGradientWorkspace(rig; nworkers = w)
            Integrals.ri_three_center_gradient!(G, tws, fill(T(0.01), np, aux.nao))
            close(tws)
        end
        Integrals.ri_two_center_gradient!(G, rig, fill(T(0.01), aux.nao, aux.nao))
        for f in (
                () -> Integrals.ERIGradientWorkspace(eng), () -> Integrals.ri_two_center_gradient!(G, ric, zeros(T, 1, 1)),
                () -> Integrals.nuclear_attraction_gradient!(dX, bsd, water, 4, wsd), () -> Integrals.overlap_gradient!(dX, bsd, 0, wsd),
                () -> Integrals.eri_gradient_contract!(G, gws, engd, (Pd,); exx = 0),
                () -> Integrals.eri_gradient_contract!(zeros(T, 1, 3), gws, engg, (Pd,); exx = 0),
                () -> Integrals.ri_three_center_gradient!(G, rig, zeros(T, 1, 1)), () -> Integrals.ri_two_center_gradient!(G, rig, zeros(T, 1, 1)),
            )
            try
                f()
            catch e
                e isa Union{ArgumentError, DimensionMismatch} || rethrow()
            end
        end
        # The multi-density J/K on the engine and on the packed store, serial and (with two default
        # threads) on two workers, with and without K, symmetric and antisymmetric, and `close`; the
        # density-fitted exchange of a density stack; and their errors: the function count, `nmax`,
        # the worker count, another source, too many densities, mismatched axes and a direct context.
        Ds = zeros(T, n, n, 2)
        Ds[:, :, 1] .= P
        Ds[:, :, 2] .= P
        Js, Ks = zeros(T, n, n, 2), zeros(T, n, n, 2)
        for src in (eng, store)
            rws = Integrals.JKResponseWorkspace(src, n; nmax = 2)
            Integrals.jk_response!(Js, Ks, rws, src, Ds)
            Integrals.jk_response!(Js, Ks, rws, src, Ds; want_K = false)
            Integrals.jk_response!(Js, Ks, rws, src, Ds; antisymmetric = true)
            Integrals.jk_response!(Js, Ks, rws, src, view(Ds, :, :, 1:2); want_K = true, antisymmetric = false)
            close(rws)
            if Threads.nthreads(:default) >= 2
                trws = Integrals.JKResponseWorkspace(src, n; nmax = 2, nworkers = 2)
                Integrals.jk_response!(Js, Ks, trws, src, Ds)
                Integrals.jk_response!(Js, Ks, trws, src, Ds; want_K = false)
                close(trws)
            end
            for f in (
                    () -> Integrals.JKResponseWorkspace(src, n + 1; nmax = 2), () -> Integrals.JKResponseWorkspace(src, n; nmax = 0),
                    () -> Integrals.JKResponseWorkspace(src, n; nmax = 1, nworkers = 0),
                    () -> Integrals.jk_response!(Js, Ks, Integrals.JKResponseWorkspace(src, n; nmax = 1), src, Ds),
                    () -> Integrals.jk_response!(Js, Ks, Integrals.JKResponseWorkspace(src, n; nmax = 2), src, zeros(T, n, n, 1)),
                )
                try
                    f()
                catch e
                    e isa Union{ArgumentError, DimensionMismatch} || rethrow()
                end
            end
        end
        Integrals.ri_exchange_density!(Ks, ric, Ds)
        for f in (() -> Integrals.ri_exchange_density!(Ks, rid, Ds), () -> Integrals.ri_exchange_density!(Js[:, :, 1:1], ric, Ds))
            try
                f()
            catch e
                e isa Union{ArgumentError, DimensionMismatch} || rethrow()
            end
        end
        # The first-order perturbed matrices: the workspace with a density-fitting context, the
        # one-electron, dipole and Fock derivatives on the engine and the context with one and two
        # densities, into arrays and views of a coordinate block; a workspace on two workers (with
        # two default threads); and the errors: the memory limit, the worker count, a context the
        # workspace was not built for, the array sizes, the coordinates and a block too long.
        nc = 3 * length(water.atoms)
        pws = Integrals.PerturbedWorkspace(bs, water; ri = ric)
        Sx, hx = zeros(T, n, n, nc), zeros(T, n, n, nc)
        Integrals.perturbed_one_electron!(Sx, hx, pws, bs, water)
        Integrals.perturbed_one_electron!(view(Sx, :, :, 1:2), view(hx, :, :, 1:2), pws, bs, water; coords = 4:5)
        Dx = zeros(T, 3, n, n, nc)
        Integrals.dipole_derivative!(Dx, pws, bs)
        Integrals.dipole_derivative!(view(Dx, :, :, :, 1:2), pws, bs; origin = SVector{3, T}(1, 0, 0), coords = 2:3)
        Gx1, Gx2 = (zeros(T, n, n, nc),), (zeros(T, n, n, nc), zeros(T, n, n, nc))
        Integrals.fock_derivative!(Gx1, pws, eng, (P,); exx = 1)
        Integrals.fock_derivative!(Gx2, pws, eng, (P, P); exx = 1, coulomb = 0)
        Integrals.fock_derivative!((view(Gx1[1], :, :, 1:3),), pws, eng, (P,); exx = 0, coords = 1:3)
        Integrals.fock_derivative!(Gx1, pws, ric, (P,); exx = 1)
        Integrals.fock_derivative!(Gx2, pws, ric, (P, P); exx = 1)
        close(pws)
        if Threads.nthreads(:default) >= 2
            tpws = Integrals.PerturbedWorkspace(bs, water; nworkers = 2)
            Integrals.fock_derivative!(Gx1, tpws, eng, (P,); exx = 1)
            Integrals.fock_derivative!(Gx2, tpws, eng, (P, P); exx = 1)
            close(tpws)
        end
        pw1 = Integrals.PerturbedWorkspace(bs, water; memory_limit_bytes = 10 * n * n * sizeof(T))
        for f in (
                () -> Integrals.PerturbedWorkspace(bs, water; memory_limit_bytes = 1), () -> Integrals.PerturbedWorkspace(bs, water; nworkers = 0),
                () -> Integrals.fock_derivative!(Gx1, pw1, ric, (P,); exx = 1), () -> Integrals.fock_derivative!(Gx1, pw1, eng, (P,); exx = 1),
                () -> Integrals.perturbed_one_electron!(Sx, zeros(T, 1, 1, 1), pw1, bs, water),
                () -> Integrals.dipole_derivative!(Dx, pw1, bs; coords = 0:1),
            )
            try
                f()
            catch e
                e isa Union{ArgumentError, DimensionMismatch} || rethrow()
            end
        end
        # The second derivatives in Float64: the hessian workspace and its three forms, the nuclear one
        # on one atom and across two (in both orders), with and without the operator term; the
        # convenience forms; their errors; and the shell-quartet ERIs of an engine whose basis set has
        # centers that are second-order Taylor numbers in the coordinates of atoms 1 and 2.
        if T === Float64
            hw = Integrals.HessianWorkspace(bsd)
            d2 = ntuple(_ -> zeros(T, nd, nd), 9)
            Integrals.overlap_hessian!(d2, bsd, 1, 2, hw)
            Integrals.kinetic_hessian!(d2, bsd, 2, 2, hw)
            Integrals.nuclear_attraction_hessian!(d2, bsd, water, 1, 1, hw)
            Integrals.nuclear_attraction_hessian!(d2, bsd, water, 1, 2, hw)
            Integrals.nuclear_attraction_hessian!(d2, bsd, water, 3, 1, hw; include_operator_derivative = false)
            Integrals.overlap_hessian(bs, 1, 2)
            Integrals.kinetic_hessian(bs, 1, 1)
            Integrals.nuclear_attraction_hessian(bs, water, 2, 3)
            Integrals.nuclear_attraction_hessian(bs, water, 2, 2; include_operator_derivative = false)
            for f in (
                    () -> Integrals.overlap_hessian!(d2, bsd, 0, 1, hw), () -> Integrals.kinetic_hessian!(d2, bs, 1, 1, hw),
                    () -> Integrals.nuclear_attraction_hessian!(d2, bsd, water, 1, 4, hw),
                    () -> Integrals.boys!(zeros(Taylor{1, 2, 1, T, 3}, 1), 22, Taylor{1, 2, 1, T, 3}((T(1), T(1), T(0)))),
                )
                try
                    f()
                catch e
                    e isa Union{ArgumentError, DimensionMismatch} || rethrow()
                end
            end
            S6 = Taylor{6, 2, 63, T, 28}
            seed(x, a, k) = S6(ntuple(j -> j == 1 ? x : (a <= 2 && j == 1 + 3(a - 1) + k ? one(T) : zero(T)), 28))
            tshells = [
                QuantumEngine.Basis.Shell{S6}(
                    SVector{3, S6}(ntuple(k -> seed(s.center[k], s.atom, k), 3)), s.atom, s.l, S6.(s.exponents),
                    S6.(s.coefficients), s.ao_offset
                ) for s in bs.shells
            ]
            eng6 = Integrals.MDEngine(QuantumEngine.Basis.BasisSet(tshells, bs.nao, bs.name))
            Integrals.eri_shell_quartet!(zeros(S6, 3, 1, 3, 1), eng6.workspaces[1], eng6, 3, 1, 3, 1)
            Integrals.eri_shell_quartet!(zeros(S6, 1, 1, 1, 1), eng6.workspaces[1], eng6, 1, 6, 2, 8)
        end
        # The fixed-density second derivatives, in each precision: the ERI contraction with one and
        # two densities, serially and on two workers; the RI contraction on the RIJ, RIK and RIJK
        # paths; the one-electron and nuclear-repulsion ones; their errors.
        wT = Molecule([Atom(a.symbol, T.(a.position)) for a in water.atoms])
        Hh = zeros(T, 9, 9)
        Ph = fill(T(0.01), n, n)
        Xh = fill(T(0.1), n, 2)
        ehw = Integrals.ERIHessianWorkspace(eng)
        Integrals.eri_hessian_contract!(Hh, ehw, eng, (Ph,); exx = 1)
        Integrals.eri_hessian_contract!(Hh, ehw, eng, (Ph, Ph); exx = 0.25, coulomb = 0)
        if Threads.nthreads(:default) >= 2
            ehw2 = Integrals.ERIHessianWorkspace(eng; nworkers = 2)
            Integrals.eri_hessian_contract!(Hh, ehw2, eng, (Ph,); exx = 1)
            close(ehw2)
        end
        close(ehw)
        rhw = Integrals.RIHessianWorkspace(ric, 2)
        Integrals.ri_hessian_contract!(Hh, ric, rhw, (Xh,); exx = 0)
        Integrals.ri_hessian_contract!(Hh, ric, rhw, (Xh,); exx = 1, coulomb = 0)
        Integrals.ri_hessian_contract!(Hh, ric, rhw, (Xh,); exx = 1)
        Integrals.ri_hessian_contract!(Hh, ric, rhw, (Xh, Xh); exx = 1)
        Integrals.one_electron_hessian_contract!(Hh, Integrals.HessianWorkspace(bs), bs, wT, Ph, Ph)
        Integrals.nuclear_repulsion_hessian!(Hh, wT)
        for f in (
                () -> Integrals.eri_hessian_contract!(zeros(T, 6, 6), ehw, eng, (Ph,); exx = 1),
                () -> Integrals.ri_hessian_contract!(Hh, ric, rhw, (Xh, Xh, Xh); exx = 1),
                () -> Integrals.RIHessianWorkspace(ric, 2; memory_limit_bytes = 1),
                () -> Integrals.ERIHessianWorkspace(eng; nworkers = 0),
                () -> Integrals.one_electron_hessian_contract!(zeros(T, 6, 6), Integrals.HessianWorkspace(bs), bs, wT, Ph, Ph),
                () -> Integrals.nuclear_repulsion_hessian!(zeros(T, 6, 6), wT),
            )
            try
                f()
            catch e
                e isa Union{ArgumentError, DimensionMismatch} || rethrow()
            end
        end
        close(rig)
        close(ric)
        close(rid)
    end
    return (; Integrals, data, lg, water)
end

function workload_part_6(data, io, m, water)
    # The functional registry of `DFT` in Float64 and Float32: each available method by `Val`, with
    # its fractions, and by `Symbol` through a function of one return type; then the methods whose
    # functionals PureXC does not have and an unknown word, by `Symbol`, with their errors rendered.
    DFTm = QuantumEngine.DFT
    DFTm.available_functionals()
    for T in (Float64, Float32)
        for m in DFTm.available_functionals()
            spec = DFTm.resolve_functional(Val(m), T)
            DFTm.exx(spec)
            DFTm.pt2(spec)
            DFTm.resolve_functional(spec_name, m, T)
        end
        for m in (:scan, :b97x_d, :foo)
            try
                DFTm.resolve_functional(spec_name, m, T)
            catch e
                e isa Union{FunctionalUnavailable, ArgumentError} || rethrow()
                showerror(io, e)
            end
        end
    end
    # The radial and angular quadrature of `DFT` in Float64 and Float32: the Mura–Knowles nodes into
    # caller vectors and into new ones, the grid levels and the error of an undefined level, every
    # Lebedev rule, every orbit kind into a preallocated matrix and into a new one, and the errors of
    # an unknown order, orbit kind and orbit size, rendered.
    for T in (Float64, Float32)
        rr, ww = zeros(T, 75), zeros(T, 75)
        DFTm.mura_knowles_radial!(rr, ww, 75, T(2.5))
        DFTm.mura_knowles_radial(40, T(2.5))
        for order in DFTm.lebedev_orders()
            DFTm.lebedev_rule(order, T)
        end
        for (kind, n) in ((1, 6), (2, 12), (3, 8), (4, 24), (5, 24), (6, 48))
            DFTm.orbit_points!(zeros(T, 3, n), kind, T(0.2), T(0.5))
            DFTm.orbit_points(kind, T(0.2), T(0.5))
        end
        for f in (
                () -> DFTm.lebedev_rule(7, T), () -> DFTm.orbit_points(7, T(0.2), T(0.5)),
                () -> DFTm.orbit_points!(zeros(T, 3, 5), 4, T(0.2), T(0.5)),
                () -> DFTm.orbit_points(4, T(0.5), T(0.5)), () -> DFTm.mura_knowles_radial!(zeros(T, 3), zeros(T, 4), 3, T(1)),
                () -> DFTm.mura_knowles_radial!(zeros(T, 4), zeros(T, 4), 3, T(1)),
            )
            try
                f()
            catch e
                e isa Union{ArgumentError, DimensionMismatch} || rethrow()
                showerror(io, e)
            end
        end
    end
    DFTm.lebedev_orders()
    for level in 0:5
        try
            DFTm.grid_level_spec(level)
        catch e
            e isa ArgumentError || rethrow()
            showerror(io, e)
        end
    end
    # The pruning schedule of `DFT`: the scheme, its order at every radial region in both radius types,
    # the specs that use it and the errors of a rule size without a schedule or without a table, rendered.
    scheme = DFTm.nwchem_default()
    for T in (Float64, Float32), Z in (1, 8, 14), r in (0.01, 0.4, 1.0, 3.0, 9.0), parent in (38, 50, 434)
        DFTm.pruned_order(scheme, Z, T(r), parent)
    end
    spec_p = DFTm.AtomicGridSpec(20, 434; pruning = scheme)
    DFTm.AtomicGridSpec(20, 110)
    for f in (
            () -> DFTm.AtomicGridSpec(20, 302; pruning = scheme), () -> DFTm.AtomicGridSpec(20, 100; pruning = scheme),
            () -> DFTm.pruned_order(scheme, 1, 1.0, 100), () -> DFTm.pruned_order(scheme, 40, 1.0, 434),
        )
        try
            f()
        catch e
            e isa ArgumentError || rethrow()
            showerror(io, e)
        end
    end
    # The double-exponential radial rule and the shell partitions of `DFT`: the nodes into caller vectors
    # and into new ones in both types, the SG-2-like and SG-3-like specs of every element and their
    # tables, a partition spec, and the errors of an (n, a) without a table, a node count that does not
    # match the grid, a partition with the wrong shell count or full rule, and mismatched vectors, rendered.
    for T in (Float64, Float32)
        rule = DFTm.DE2Radial(75, 2.2)
        DFTm.double_exponential_radial!(zeros(T, 75), zeros(T, 75), rule)
        DFTm.double_exponential_radial(rule, T)
    end
    DFTm.sg2_like_specs()
    DFTm.sg3_like_specs()
    DFTm.sg2_like(8)
    DFTm.sg3_like(2)
    part = DFTm.ShellPartition(:part, ((110, 3), (302, 2)))
    pspec = DFTm.AtomicGridSpec(5, 302; pruning = part)
    hash(part) + hash(pspec)
    pspec == DFTm.AtomicGridSpec(5, 302; pruning = part) && part == part
    DFTm.AtomicGridSpec(75, 302; radial = DFTm.DE2Radial(75, 2.2))
    for f in (
            () -> DFTm.DE2Radial(75, 9.9), () -> DFTm.AtomicGridSpec(80, 302; radial = DFTm.DE2Radial(75, 2.2)),
            () -> DFTm.AtomicGridSpec(6, 302; pruning = part), () -> DFTm.AtomicGridSpec(5, 590; pruning = part),
            () -> DFTm.double_exponential_radial!(zeros(75), zeros(74), DFTm.DE2Radial(75, 2.2)),
            () -> DFTm.double_exponential_radial!(zeros(74), zeros(74), DFTm.DE2Radial(75, 2.2)),
        )
        try
            f()
        catch e
            e isa Union{ArgumentError, DimensionMismatch} || rethrow()
            showerror(io, e)
        end
    end
    # The Becke partition and the molecular grid of `DFT` in Float64 and Float32: the weights and their
    # nuclear derivative, the shell extents and the grid at one and two workers with the keyword and
    # the positional type, and the errors, rendered.
    spec0 = DFTm.grid_level_spec(0)
    for T in (Float64, Float32)
        bsd = build_basis(water, "6-31g", T; paths = data)
        wsb = DFTm.BeckeWorkspace{T}(3)
        pb = T[0.1 0.5 -1.0; 0.2 0.0 0.3; 0.3 -0.4 1.5]
        DFTm.becke_weights!(zeros(T, 3, 3), water, pb, wsb)
        DFTm.becke_weights!(zeros(T, 3, 3), water, pb, wsb; smoothing = 2, size_adjust = false)
        DFTm.becke_weight_gradient!(zeros(T, 3, 3, 3, 3), water, pb, wsb)
        DFTm.becke_weight_gradient!(zeros(T, 3, 3, 3, 3), water, pb, wsb; smoothing = 2, size_adjust = false)
        DFTm.becke_weight_gradient_contract!(zeros(T, 3, 3), water, pb, [1, 2, 3], T[0.5, 0.0, 0.0], wsb)
        DFTm.becke_weight_gradient_contract!(zeros(T, 3, 3), water, pb, [1, 2, 3], T[0.5, 0.0, 0.0], wsb; smoothing = 2, size_adjust = false)
        DFTm.BeckeWorkspace(water)
        DFTm.shell_extents(bsd)
        DFTm.build_grid(water, bsd, spec0, T)
        Threads.nthreads(:default) >= 2 && DFTm.build_grid(water, bsd, spec0, T; nworkers = 2, max_batch = 64)
        DFTm.build_grid(water, bsd, spec0; T)
        DFTm.build_grid(water, bsd, spec_p, T)
        DFTm.build_grid(water, bsd, DFTm.sg2_like_specs(), T)
        # AO values and gradients on a batch, with and without gradients, and the batch errors.
        pa = T[0.1 0.5 -1.0 0.3; 0.2 0.0 0.3 0.1; 0.3 -0.4 1.5 -0.2]
        ab = DFTm.AOBatch{T}(bsd.nao, 4)
        DFTm.evaluate_aos!(ab, bsd, pa, 1:4, collect(1:length(bsd.shells)))
        DFTm.evaluate_aos!(ab, bsd, pa, 2:3, [2, 1]; derivatives = 0)
        DFTm.ao_values(ab)
        DFTm.ao_gradient(ab, 2)
        DFTm.AOBatch{T}(bsd.nao, 4; derivatives = 0)
        let ah = DFTm.AOBatch{T}(bsd.nao, 4; derivatives = 2)
            DFTm.evaluate_aos!(ah, bsd, pa, 1:4, collect(eachindex(bsd.shells)))
            DFTm.evaluate_aos!(ah, bsd, pa, 1:4, collect(eachindex(bsd.shells)); derivatives = 1)
            DFTm.ao_hessian(ah, 5)
        end
        # Densities on the batch, restricted and polarized, and the XC energy and potential on a grid.
        let Pd = T[i == j ? 0.5 : 0.0 for i in Base.OneTo(bsd.nao), j in Base.OneTo(bsd.nao)], abd = DFTm.AOBatch{T}(bsd.nao, 4)
            DFTm.evaluate_aos!(abd, bsd, pa, 1:4, collect(1:length(bsd.shells)))
            DFTm.density!(abd, Pd); DFTm.density!(abd, Pd, Pd)
            DFTm.kinetic_energy_density!(abd, Pd); DFTm.kinetic_energy_density!(abd, Pd, Pd)
            for v in (Val(1), Val(2))
                DFTm.batch_rho(abd, v); DFTm.batch_sigma(abd, v); DFTm.batch_tau(abd, v); DFTm.batch_gradient(abd, v)
            end
            gx = DFTm.build_grid(water, bsd, spec0, T)
            for name in (:lda, :pbe, :tpss)
                wx = DFTm.XCWorkspace{T}(DFTm.resolve_functional(Val(name), T), gx, bsd)
                DFTm.xc_energy_potential!(zeros(T, bsd.nao, bsd.nao), wx, Pd)
                DFTm.xc_energy_potential!(zeros(T, bsd.nao, bsd.nao), zeros(T, bsd.nao, bsd.nao), wx, Pd, Pd)
                # The same with the densities and the potential from a device.
                push!(wx.job.device, QuantumEngine.Integrals.DeviceTask{T}(WorkloadXCDevice(), DFTm._device_host(DFTm.XCPoints(gx), wx.job.P, wx.job.Pβ, wx.job.workers[1].V, wx.job.workers[1].Vβ)))
                DFTm.xc_energy_potential!(zeros(T, bsd.nao, bsd.nao), wx, Pd)
                DFTm.xc_energy_potential!(zeros(T, bsd.nao, bsd.nao), zeros(T, bsd.nao, bsd.nao), wx, Pd, Pd)
                close(wx)
            end
            if Threads.nthreads(:default) >= 2
                wx = DFTm.XCWorkspace{T}(DFTm.resolve_functional(Val(:pbe), T), gx, bsd; nworkers = 2)
                DFTm.xc_energy_potential!(zeros(T, bsd.nao, bsd.nao), wx, Pd)
                DFTm.xc_energy_potential!(zeros(T, bsd.nao, bsd.nao), zeros(T, bsd.nao, bsd.nao), wx, Pd, Pd)
                close(wx)
            end
            # The exchange-correlation gradient, with and without the Becke term, on one and two workers.
            for name in (:lda, :pbe)
                gw = DFTm.XCGradientWorkspace{T}(DFTm.resolve_functional(Val(name), T), gx, bsd, water)
                Gx = zeros(T, length(water.atoms), 3)
                DFTm.xc_gradient!(Gx, gw, Pd)
                DFTm.xc_gradient!(Gx, gw, Pd; include_weight_derivative = false)
                DFTm.xc_gradient!(Gx, gw, Pd, Pd)
                close(gw)
            end
            if Threads.nthreads(:default) >= 2
                gw = DFTm.XCGradientWorkspace{T}(DFTm.resolve_functional(Val(:pbe), T), gx, bsd, water; nworkers = 2)
                DFTm.xc_gradient!(zeros(T, length(water.atoms), 3), gw, Pd)
                DFTm.xc_gradient!(zeros(T, length(water.atoms), 3), gw, Pd, Pd)
                close(gw)
            end
            # The XC kernel contracted with perturbed densities, restricted and unrestricted, on one
            # and two workers.
            Dd = repeat(Pd, 1, 1, 3)
            for name in (:lda, :pbe, :tpss)
                ks = DFTm.XCSecondWorkspace{T}(DFTm.resolve_functional(Val(name), T), gx, bsd, water; nmax = 2, keep = 2)
                DFTm.xc_kernel_contract!(similar(Dd), ks, Pd, Dd)
                DFTm.xc_kernel_contract!(similar(Dd), ks, Pd, Dd; triplet = true)
                DFTm.xc_kernel_contract!(similar(Dd), similar(Dd), ks, Pd, Pd, Dd, Dd)
                DFTm.xc_potential_gradient!(zeros(T, length(water.atoms), 3), ks, Pd, Pd)
                DFTm.xc_potential_gradient!(zeros(T, length(water.atoms), 3), ks, Pd, Pd, Pd, Pd)
                close(ks)
            end
            DFTm.XCSecondWorkspace(DFTm.resolve_functional(Val(:pbe), T), gx, bsd, water)
            if Threads.nthreads(:default) >= 2
                ks = DFTm.XCSecondWorkspace{T}(DFTm.resolve_functional(Val(:pbe), T), gx, bsd, water; nworkers = 2)
                DFTm.xc_kernel_contract!(similar(Dd), ks, Pd, Dd)
                DFTm.xc_potential_gradient!(zeros(T, length(water.atoms), 3), ks, Pd, Pd)
                DFTm.xc_potential_gradient!(zeros(T, length(water.atoms), 3), ks, Pd, Pd, Pd, Pd)
                DFTm.xc_kernel_contract!(similar(Dd), similar(Dd), ks, Pd, Pd, Dd, Dd)
                DFTm.xc_potential_derivative!(zeros(T, bsd.nao, bsd.nao, 9), ks, Pd)
                DFTm.xc_potential_derivative!(zeros(T, bsd.nao, bsd.nao, 9), zeros(T, bsd.nao, bsd.nao, 9), ks, Pd, Pd)
                DFTm.xc_hessian_fixed!(zeros(T, 9, 9), ks, Pd)
                DFTm.xc_hessian_fixed!(zeros(T, 9, 9), ks, Pd, Pd)
                close(ks)
            end
            # The nuclear derivatives of the potential and the Hessian at a fixed density.
            for name in (:lda, :pbe, :tpss)
                ks = DFTm.XCSecondWorkspace{T}(DFTm.resolve_functional(Val(name), T), gx, bsd, water; nmax = 2)
                DFTm.xc_potential_derivative!(zeros(T, bsd.nao, bsd.nao, 9), ks, Pd)
                DFTm.xc_potential_derivative!(zeros(T, bsd.nao, bsd.nao, 3), ks, Pd; coords = 4:6)
                DFTm.xc_hessian_fixed!(zeros(T, 9, 9), ks, Pd)
                DFTm.xc_potential_derivative!(zeros(T, bsd.nao, bsd.nao, 9), zeros(T, bsd.nao, bsd.nao, 9), ks, Pd, Pd)
                DFTm.xc_potential_derivative!(zeros(T, bsd.nao, bsd.nao, 3), zeros(T, bsd.nao, bsd.nao, 3), ks, Pd, Pd; coords = 4:6)
                DFTm.xc_hessian_fixed!(zeros(T, 9, 9), ks, Pd, Pd)
                close(ks)
            end
        end
        for f in (
                () -> DFTm.BeckeWorkspace{T}(0), () -> DFTm.becke_weights!(zeros(T, 3, 3), water, zeros(T, 2, 3), wsb),
                () -> DFTm.becke_weights!(zeros(T, 3, 2), water, pb, wsb), () -> DFTm.becke_weights!(zeros(T, 3, 3), water, pb, wsb; smoothing = -1),
                () -> DFTm.becke_weight_gradient!(zeros(T, 3, 3, 3, 2), water, pb, wsb),
                () -> DFTm.becke_weight_gradient_contract!(zeros(T, 2, 3), water, pb, [1, 2, 3], T[1, 1, 1], wsb),
                () -> DFTm.becke_weight_gradient_contract!(zeros(T, 3, 3), water, pb, [1, 2], T[1, 1, 1], wsb),
                () -> DFTm.becke_weight_gradient_contract!(zeros(T, 3, 3), water, pb, [1, 2, 4], T[1, 1, 1], wsb),
                () -> DFTm.becke_weights!(zeros(T, 3, 3), Molecule([Atom("H", [0.0, 0.0, 0.0])]), pb, wsb),
                () -> DFTm.becke_weights!(zeros(T, 2, 3), Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("Xe", [0.0, 0.0, 3.0])]), pb, DFTm.BeckeWorkspace{T}(2)),
                () -> DFTm.build_grid(water, bsd, spec0, T; nworkers = 0), () -> DFTm.build_grid(water, bsd, spec0, T; max_batch = 0),
                () -> DFTm.AOBatch{T}(-1, 4), () -> DFTm.AOBatch{T}(5, 0), () -> DFTm.AOBatch{T}(5, 4; max_primitives = 0),
                () -> DFTm.AOBatch{T}(5, 4; derivatives = 3), () -> DFTm.evaluate_aos!(ab, bsd, zeros(T, 2, 4), 1:4, [1]),
                () -> DFTm.evaluate_aos!(ab, bsd, pa, 1:5, [1]), () -> DFTm.evaluate_aos!(ab, bsd, pa, 1:3, [1]),
                () -> DFTm.evaluate_aos!(ab, bsd, pa, 1:4, [0]), () -> DFTm.evaluate_aos!(ab, bsd, pa, 1:4, repeat(collect(1:length(bsd.shells)), 2)),
                () -> DFTm.evaluate_aos!(DFTm.AOBatch{T}(bsd.nao, 4; derivatives = 0), bsd, pa, 1:4, [1]; derivatives = 1),
                () -> DFTm.evaluate_aos!(ab, bsd, pa, 1:4, [1]; derivatives = 2), () -> DFTm.evaluate_aos!(ab, bsd, pa, 1:4, [1]; derivatives = 3),
            )
            try
                f()
            catch e
                e isa Union{ArgumentError, DimensionMismatch} || rethrow()
                showerror(io, e)
            end
        end
    end
    # The options of `SCF` through the default and keyword constructors, with given and omitted
    # tolerances; each validation error, through the keyword and the positional constructor, and a type
    # without floors; the floors; and a restricted and an unrestricted result with its densities, and
    # the size and element-type errors of a result.
    SCFm = QuantumEngine.SCF
    SCFm.SCFOptions()
    SCFm.SCFOptions(energy_tol = 1.0e-8)
    return (; SCFm)
end

function workload_part_7(SCFm)
    # A type without tolerance floors.
    try
        SCFm.SCFOptions{Float16}()
    catch e
        e isa ArgumentError || rethrow()
    end
    for T in (Float64, Float32)
        SCFm.SCFOptions{T}()
        SCFm.SCFOptions{T}(energy_tol = T(1.0e-4), commutator_tol = T(1.0e-3), density_tol = T(1.0e-3))
        SCFm.SCFOptions{T}(smearing = :gaussian, smearing_width = T(0.01), diis = :ediis, damping = T(0.5))
        for f in (
                () -> SCFm.SCFOptions{T}(max_iterations = 0), () -> SCFm.SCFOptions{T}(diis = :foo),
                () -> SCFm.SCFOptions{T}(energy_tol = T(-1), commutator_tol = T(1), density_tol = T(1)),
                () -> SCFm.SCFOptions{T}(energy_tol = T(1)), () -> SCFm.SCFOptions{T}(diis_subspace = 1),
                () -> SCFm.SCFOptions{T}(diis_start = (3, -1)), () -> SCFm.SCFOptions{T}(damping = T(1)),
                () -> SCFm.SCFOptions{T}(level_shift = T(-1)), () -> SCFm.SCFOptions{T}(diis_reset_threshold = T(0)),
                () -> SCFm.SCFOptions{T}(smearing = :fd), () -> SCFm.SCFOptions{T}(smearing_width = T(-1)),
                () -> SCFm.SCFOptions{T}(smearing = :fermi_dirac), () -> SCFm.SCFOptions{T}(nworkers = 0),
                () -> SCFm.SCFOptions{T}(memory_limit_bytes = -1),
                () -> SCFm.SCFOptions{T}(rohf_canonicalization = (T(0.5), T(NaN), T(0.5))),
                () -> SCFm.SCFOptions{T}(rohf_canonicalization = (0.5, 0.5)),
                () -> SCFm.SCFOptions{T}(50, T(-1), T(-1), T(-1), true, true, :cdiis, 6, (3, 2), 0, 0, true, false, 0.1, 0.99, :none, 0, 1, 0, false, (0.5, 0.5, 0.5), 0),
                () -> SCFm.SCFOptions{T}(newton_below = T(NaN)),
            )
            try
                f()
            catch e
                e isa ArgumentError || rethrow()
            end
        end
        SCFm.energy_floor(T, T(-76))
        SCFm.commutator_floor(T, 13, T(2), T(3), T(5))
        SCFm.density_floor(T, 13, T(2))
        SCFm.overlap_tol(T, 13, T(3))
        SCFm.overlap_tol(T, 13, T(3); tol = 1.0e-6)
        ec = SCFm.EnergyComponents{T}(ntuple(i -> T(i), 10)...)
        SCFm.total(ec)
        hist = [SCFm.IterationRecord{T}(1, T(-1), T(-1), T(0.1), T(0.1), false)]
        P, v = ones(T, 2, 2), zeros(T, 2)
        r = SCFm.SCFResult(SCFm.RestrictedReference(), T(-1), 1, (P,), (P,), (P,), (v,), (v,), 1, 1, ec, hist)
        u = SCFm.SCFResult(SCFm.UnrestrictedReference(), T(-1), 1, (P, P), (P, P), (P, P), (v, v), (v, v), 1, 1, ec, hist)
        for x in (r, u)
            SCFm.nspin(x.reference)
            SCFm.total_density(x)
            SCFm.alpha_density(x)
            SCFm.beta_density(x)
        end
        SCFm.SCFSummary{T}(T(-1), 1, 1, 1, 1)
        try
            SCFm.SCFResult{SCFm.RestrictedReference, 2, T}(SCFm.RestrictedReference(), T(-1), 1, (P, P), (P, P), (P, P), (v, v), (v, v), 1, 1, ec, hist)
        catch e
            e isa ArgumentError || rethrow()
        end
        # A matrix of the other precision.
        Q = ones(T === Float64 ? Float32 : Float64, 2, 2)
        try
            SCFm.SCFResult(SCFm.RestrictedReference(), T(-1), 1, (Q,), (P,), (P,), (v,), (v,), 1, 1, ec, hist)
        catch e
            e isa ArgumentError || rethrow()
        end
    end
    # The symmetric eigensolver of `SCF` on a matrix and on views, with the workspace's own
    # outputs, and its size, workspace and non-finite-input errors.
    for T in (Float64, Float32)
        A = T[2 1 0; 1 3 1; 0 1 4]
        ews = SCFm.EigenWorkspace{T}(3)
        SCFm.symmetric_eigen!(zeros(T, 3), zeros(T, 3, 3), A, ews)
        SCFm.symmetric_eigen!(ews.λ, ews.V, A, ews)
        M = zeros(T, 4, 4)
        SCFm.symmetric_eigen!(view(zeros(T, 4), 2:4), view(M, 2:4, 1:3), view(M, 1:3, 2:4), ews)
        for f in (
                () -> SCFm.symmetric_eigen!(zeros(T, 2), zeros(T, 3, 3), A, ews),
                () -> SCFm.symmetric_eigen!(zeros(T, 3), zeros(T, 3, 2), A, ews),
                () -> SCFm.symmetric_eigen!(zeros(T, 3), zeros(T, 3, 3), zeros(T, 2, 3), ews),
            )
            try
                f()
            catch e
                e isa DimensionMismatch || rethrow()
            end
        end
        try
            SCFm.symmetric_eigen!(zeros(T, 3), zeros(T, 3, 3), fill(T(NaN), 3, 3), ews)
        catch e
            e isa NumericalError || rethrow()
        end
        try
            SCFm.EigenWorkspace{T}(-1)
        catch e
            e isa ArgumentError || rethrow()
        end
    end
    # The orthogonalizer, the Roothaan solve, the occupations, the density and the guesses of `SCF`
    # on matrices and on views (the density through both of its reading paths), the guess types,
    # and their errors.
    for T in (Float64, Float32)
        n = 5
        S = T[i == j ? 1 + T(0.1) : T(0.1) for i in 1:n, j in 1:n]
        H = T[i == j ? -T(i) : T(0.05) for i in 1:n, j in 1:n]
        ws = SCFm.EigenWorkspace{T}(n)
        X, Sh, C, ε, occ, P = zeros(T, n, n), zeros(T, n, n), zeros(T, n, n), zeros(T, n), zeros(T, n), zeros(T, n, n)
        SCFm.lowdin_orthogonalizer!(X, Sh, S, ws)
        SCFm.lowdin_orthogonalizer!(X, Sh, S, ws; tol = 1.0e-9, lenient = true)
        M = zeros(T, n + 1, n + 1)
        vX, vC, vε = view(M, 2:(n + 1), 1:n), view(zeros(T, n + 1, n), 2:(n + 1), 1:n), view(zeros(T, n + 1), 2:(n + 1))
        SCFm.lowdin_orthogonalizer!(vX, view(zeros(T, n, n + 1), 1:n, 2:(n + 1)), view(copy(S), 1:n, 1:n), ws)
        SCFm.roothaan!(C, ε, H, X, ws)
        SCFm.roothaan!(vC, vε, view(H, 1:n, 1:n), vX, ws)
        SCFm.occupations!(occ, ε, 4, 2, SCFm.SCFOptions{T}(), ws)
        SCFm.occupations!(view(zeros(T, n + 1), 2:(n + 1)), vε, 3, 1, SCFm.SCFOptions{T}(), ws)
        for kind in (:fermi_dirac, :gaussian)
            so = SCFm.SCFOptions{T}(smearing = kind, smearing_width = T(0.01))
            SCFm.occupations!(occ, ε, 4, 2, so, ws)
            SCFm.occupations!(view(zeros(T, n + 1), 2:(n + 1)), vε, 3, 1, so, ws)
            SCFm.occupations!(occ, ε, 0, 2, so, ws)
        end
        SCFm.density!(P, C, occ, ws)
        SCFm.density!(P, C, T[0, 2, 0, 1, 0], ws)
        SCFm.density!(view(zeros(T, n + 1, n + 1), 2:(n + 1), 1:n), vC, view(occ, 1:n), ws)
        SCFm.gwh_guess!(C, ε, H, S, X, ws)
        SCFm.gwh_guess!(vC, vε, view(H, 1:n, 1:n), view(S, 1:n, 1:n), vX, ws)
        SCFm.core_guess!(C, ε, H, X, ws)
        SCFm.core_guess!(C, ε, H, X, ws; beta_break = 0.99)
        SCFm.core_guess!(vC, vε, view(H, 1:n, 1:n), vX, ws; beta_break = T(0.99))
        SCFm.DefaultGuess(), SCFm.GWHGuess(), SCFm.CoreGuess()
        SCFm.DensityGuess((P,), (C,), (occ,))
        SCFm.DensityGuess{2, T}((P, P), (C, C), (occ, occ))
        # The restricted open-shell effective Fock operator, its gradient and the energy-weighted
        # density, on matrices and on views, and their errors.
        FR, R, E, W = zeros(T, n, n), zeros(T, n, n), zeros(T, n, n), zeros(T, n, n)
        can = (T(0.5), T(0.5), T(0.5))
        SCFm.nspin(SCFm.RestrictedOpenReference())
        SCFm.rohf_fock!(FR, R, H, S, C, X, 2, 1, can, ws)
        SCFm.rohf_fock!(vX, view(R, 1:n, 1:n), view(H, 1:n, 1:n), view(S, 1:n, 1:n), vC, view(FR, 1:n, 1:n), 2, 1, can, ws)
        SCFm.rohf_gradient!(E, R, 2, 1)
        SCFm.rohf_gradient!(view(E, 1:n, 1:n), view(R, 1:n, 1:n), 2, 1)
        SCFm.energy_weighted_density!(W, (C,), (H,), (occ,), ws)
        SCFm.energy_weighted_density!(W, (C, C), (H, S), (occ, occ), ws)
        SCFm.energy_weighted_density!(view(W, 1:n, 1:n), (vC, vC), (view(H, 1:n, 1:n), view(S, 1:n, 1:n)), (view(occ, 1:n), view(occ, 1:n)), ws)
        for f in (
                () -> SCFm.rohf_fock!(FR, R, H, S, C, X, n, 1, can, ws),
                () -> SCFm.rohf_fock!(FR, R, zeros(T, 2, 2), S, C, X, 2, 1, can, ws),
                () -> SCFm.rohf_fock!(FR, R, fill(T(NaN), n, n), S, C, X, 2, 1, can, ws),
                () -> SCFm.rohf_gradient!(E, R, -1, 1),
                () -> SCFm.energy_weighted_density!(W, (C,), (H,), (zeros(T, 2),), ws),
                () -> SCFm.energy_weighted_density!(W, (C,), (fill(T(NaN), n, n),), (occ,), ws),
            )
            try
                f()
            catch e
                (e isa ArgumentError || e isa DimensionMismatch || e isa NumericalError) || rethrow()
            end
        end
        for f in (
                () -> SCFm.lowdin_orthogonalizer!(X, Sh, T[1 0; 0 -1], ws),
                () -> SCFm.lowdin_orthogonalizer!(zeros(T, 2, 2), zeros(T, 2, 2), T[1 0; 0 -1], SCFm.EigenWorkspace{T}(2)),
                () -> SCFm.lowdin_orthogonalizer!(zeros(T, 2, 2), zeros(T, 2, 2), T[1 0; 0 0], SCFm.EigenWorkspace{T}(2)),
                () -> SCFm.roothaan!(C, ε, fill(T(NaN), n, n), X, ws),
                () -> SCFm.density!(P, fill(T(NaN), n, n), occ, ws),
                () -> SCFm.occupations!(occ, fill(T(NaN), n), 4, 2, SCFm.SCFOptions{T}(), ws),
                () -> SCFm.occupations!(occ, fill(T(1.0e30), n), 1, 1, SCFm.SCFOptions{T}(smearing = :fermi_dirac, smearing_width = T(0.01)), ws),
            )
            try
                f()
            catch e
                (e isa NumericalError || e isa DimensionMismatch) || rethrow()
            end
        end
        for f in (
                () -> SCFm.occupations!(occ, ε, 3, 2, SCFm.SCFOptions{T}(), ws),
                () -> SCFm.occupations!(occ, occ, 4, 2, SCFm.SCFOptions{T}(), ws),
                () -> SCFm.DensityGuess((P,), (C,), (zeros(T, 2),)),
                () -> SCFm.DensityGuess((P,), (Float16.(C),), (occ,)),
            )
            try
                f()
            catch e
                (e isa ArgumentError || e isa DimensionMismatch) || rethrow()
            end
        end
    end
    return
end

function workload_part_8(Integrals, SCFm, d, data, io, lg, m, w, water)
    # DIIS of `SCF` on matrices and on views: pushes past the cap and through the pruning rule, an
    # extrapolation, a rejected one, the reset, and the errors.
    for T in (Float64, Float32)
        n = 3
        d = SCFm.DIIS{T}(n, 4)
        for k in 1:6
            e = zeros(T, n, n)
            e[k % n + 1, 1] = T(k)
            push!(d, fill(T(k), n, n), e)
        end
        push!(d, view(zeros(T, n + 1, n + 1), 2:(n + 1), 1:n), view(fill(T(0.001), n + 1, n), 2:(n + 1), 1:n))
        F = zeros(T, n, n)
        SCFm.extrapolate!(F, d)
        SCFm.extrapolate!(view(zeros(T, n + 1, n + 1), 2:(n + 1), 1:n), d)
        length(d)
        SCFm.reset!(d, 1)
        SCFm.extrapolate!(F, d)
        r = SCFm.DIIS{T}(n, 4)
        e = zeros(T, n, n)
        e[1, 2] = 1
        push!(r, ones(T, n, n), e)
        e[3, 1] = T(0.01)
        e[1, 2] = T(1.1)
        push!(r, -ones(T, n, n), e)
        SCFm.extrapolate!(F, r)
        SCFm._lu_solve!(zeros(T, 2, 2), zeros(T, 2), zeros(Int, 2))
        for f in (
                () -> SCFm.DIIS{T}(-1, 4), () -> SCFm.DIIS{T}(n, 1), () -> SCFm.reset!(d, -1),
                () -> push!(d, zeros(T, 2, 2), zeros(T, n, n)), () -> SCFm.extrapolate!(zeros(T, 2, 2), d),
                () -> push!(d, reshape(view(d.F, :, 1), n, n), zeros(T, n, n)),
                () -> SCFm.extrapolate!(reshape(d.out, n, n), d), () -> push!(d, fill(T(NaN), n, n), zeros(T, n, n)),
            )
            try
                f()
            catch e
                (e isa ArgumentError || e isa DimensionMismatch || e isa NumericalError) || rethrow()
            end
        end
    end
    # The Hartree–Fock Fock builders of `SCF`, packed and integral-direct (serial, and threaded on two
    # workers when the process has two default threads): `fock!` with one and two densities, on
    # matrices and on views, `exact_exchange`, `on_iteration!`, `close`, and the errors of both.
    for T in (Float64, Float32)
        bs = build_basis(water, "6-31g", T; paths = data)
        n = bs.nao
        S, H = Integrals.overlap(bs), Integrals.core_hamiltonian(bs, water)
        P = Matrix{T}(undef, n, n)
        for j in 1:n, i in 1:n
            P[i, j] = T(1) / (i + j)
        end
        C, occ = zeros(T, n, n), zeros(T, n)
        Fa, Fb = zeros(T, n, n), zeros(T, n, n)
        vw(A) = view(A, 1:n, 1:n)
        refs = (SCFm.RestrictedReference(), SCFm.UnrestrictedReference())
        paths = Threads.nthreads(:default) >= 2 ? ((SCFm.PackedJK(), 1), (SCFm.DirectJK(), 1), (SCFm.DirectJK(), 2)) :
            ((SCFm.PackedJK(), 1), (SCFm.DirectJK(), 1))
        for (path, w) in paths
            b = SCFm.fock_builder(SCFm.HartreeFock(path), refs[w], bs, water, S, H; nworkers = w, memory_limit_bytes = 10^8)
            SCFm.fock!((Fa,), b, (P,), (C,), (occ,))
            SCFm.fock!((Fa, Fb), b, (P, P), (C, C), (occ, occ))
            SCFm.fock!((vw(Fa), vw(Fb)), b, (vw(P), vw(P)), (vw(C), vw(C)), (occ, occ))
            SCFm.exact_exchange(b)
            SCFm.on_iteration!(b, Fa, S, 1)
            for f in (
                    () -> SCFm.fock!((Fa,), b, (P[1:2, 1:2],), (C,), (occ,)),
                    () -> SCFm.fock!((Fa, Fb, Fa), b, (P, P, P), (C, C, C), (occ, occ, occ)),
                    () -> SCFm.fock!((b.H,), b, (P,), (C,), (occ,)),
                    () -> SCFm.fock!((Fa, Fa), b, (P, P), (C, C), (occ, occ)),
                    () -> SCFm.fock!((Fa, Fb), b, (P, b.P[1]), (C, C), (occ, occ)),
                    () -> SCFm.fock!((Fa,), b, (fill(T(NaN), n, n),), (C,), (occ,)),
                )
                try
                    f()
                catch e
                    (e isa ArgumentError || e isa DimensionMismatch || e isa NumericalError) || rethrow()
                end
            end
            close(b)
        end
        # The Kohn-Sham builders of `SCF`: a hybrid, a gradient-corrected functional with both pools,
        # and the Hartree-Fock limit; their errors.
        for (name, jkp, w) in ((:pbe0, SCFm.PackedJK(), 1), (:pbe, SCFm.DirectJK(), 3), (:rhf, SCFm.PackedJK(), 1))
            if w > Threads.nthreads(:default) + 1
                continue
            end
            kb = SCFm.fock_builder(
                SCFm.KohnSham(QuantumEngine.DFT.resolve_functional(Val(name), T), jkp), refs[1], bs, water, S, H; nworkers = w, memory_limit_bytes = 10^8,
            )
            SCFm.fock!((Fa,), kb, (P,), (C,), (occ,))
            SCFm.fock!((Fa, Fb), kb, (P, P), (C, C), (occ, occ))
            SCFm.exact_exchange(kb)
            SCFm.on_iteration!(kb, Fa, S, 1)
            if !isnothing(kb.xc)
                try
                    SCFm.fock!((kb.xc.V[1],), kb, (P,), (C,), (occ,))
                catch e
                    e isa ArgumentError || rethrow()
                end
            end
            close(kb)
        end
        if Threads.nthreads(:default) >= 2
            close(SCFm.fock_builder(SCFm.HartreeFock(SCFm.PackedJK()), refs[1], bs, water, S, H; nworkers = 2, memory_limit_bytes = 10^8))
        end
        for f in (
                () -> SCFm.fock_builder(SCFm.HartreeFock(SCFm.PackedJK()), refs[1], bs, water, S, H; nworkers = 2, memory_limit_bytes = 10),
                () -> SCFm.fock_builder(SCFm.HartreeFock(SCFm.DirectJK()), refs[1], bs, water, S, H; nworkers = 0, memory_limit_bytes = 10^8),
                () -> SCFm.fock_builder(SCFm.HartreeFock(SCFm.DirectJK()), refs[1], bs, water, S, H[1:2, :]; nworkers = 1, memory_limit_bytes = 10^8),
                () -> SCFm.fock_builder(SCFm.HartreeFock(SCFm.PackedJK()), refs[1], bs, water, S, fill(T(NaN), n, n); nworkers = 1, memory_limit_bytes = 10^8),
            )
            try
                f()
            catch e
                (e isa ArgumentError || e isa DimensionMismatch || e isa NumericalError) || rethrow()
            end
        end
    end
    # The density-fitted Fock builders of `SCF`, one call per element type so that each compiles for
    # its own type.
    ri_builder_run(Float64, water, data)
    ri_builder_run(Float32, water, data)
    # The stability analysis of `SCF`, one call per element type.
    stability_run(Float64, water)
    stability_run(Float32, water)

    field_contract_run(Float64, water)
    field_contract_run(Float32, water)
    xc_field_run(Float64, water)
    xc_field_run(Float32, water)
    response_run(Float64, water)
    response_run(Float32, water)
    # The Newton iteration of `SCF`, one call per element type.
    newton_run(Float64, water)
    newton_run(Float32, water)
    # The input conversion of `SCF`, one call per element type.
    input_run(Float64, water)
    input_run(Float32, Molecule([Atom("H", [0.0, 0.0, -0.7]), Atom("H", [0.0, 0.0, 0.7])]))
    # The RI-MP2 of `Correlation`, one call per element type.
    correlation_run(Float64, water)
    correlation_run(Float32, water)
    # The restricted run of `SCF`: states with each guess and with S and H given as matrices and
    # views, the iteration, the mixing, the loop with a logger, the whole run, the stop predicate,
    # the sign-flip count, and the errors of each.
    for T in (Float64, Float32)
        bs = build_basis(water, "sto-3g", T; paths = data)
        n = bs.nao
        S, H = Integrals.overlap(bs), Integrals.core_hamiltonian(bs, water)
        R = SCFm.RestrictedReference()
        o = T === Float64 ? SCFm.SCFOptions(energy_tol = 1.0e-8) : SCFm.SCFOptions{Float32}()
        lg = QuantumEngine.IO.Logger(io, devnull; verbosity = QuantumEngine.IO.Normal)
        for path in (SCFm.DirectJK(), SCFm.PackedJK())
            m = SCFm.HartreeFock(path)
            st = SCFm.SCFState(R, water, bs, m; options = o)
            r = SCFm.resume_scf(st; logger = lg, cancel = Threads.Atomic{Bool}(false))
            SCFm.scf_step!(st)
            SCFm._converged(r.history, o, R)
            close(st)
            g = SCFm.DensityGuess(r.density, r.mo_coefficients, r.occupations)
            SCFm.run_scf(R, water, bs, m; options = o, guess = g, S = view(S, 1:n, 1:n), H = H, logger = lg)
            SCFm.run_scf(R, water, bs, m; options = o, guess = SCFm.CoreGuess(), S = S)
            SCFm.run_scf(R, water, bs, m; options = o, guess = SCFm.SADGuess())
            SCFm.mix!(zeros(T, n, n), S, H, 3, true, false)
            SCFm.mix!(zeros(T, n, n), S, H, 3, true, false, T(0.5))
        end
        s = SCFm.Stabilizer{T}()
        SCFm._count_sign_flip!(s, 2, T(1))
        SCFm._count_sign_flip!(s, 3, T(-1))
        m = SCFm.HartreeFock(SCFm.DirectJK())
        # Damping, the level shift and the stabilizer: a damped and shifted run, the shift on
        # matrices and views, and the stabilizer's triggers on one and two DIIS.
        od = T === Float64 ? SCFm.SCFOptions(energy_tol = 1.0e-8, damping = 0.2, level_shift = 0.1) :
            SCFm.SCFOptions{Float32}(damping = 0.2f0, level_shift = 0.1f0)
        SCFm.run_scf(R, water, bs, m; options = od)
        ews = SCFm.EigenWorkspace{T}(n)
        SCFm.level_shift!(zeros(T, n, n), S, H, T(0.2), ews)
        SCFm.level_shift!(view(zeros(T, n, n), 1:n, 1:n), view(S, 1:n, 1:n), view(H, 1:n, 1:n), T(0.2), ews)
        for d in ((SCFm.DIIS{T}(n, 8),), (SCFm.DIIS{T}(n, 8), SCFm.DIIS{T}(n, 8)))
            SCFm.stabilize!(s, d, T(-70), T(-76), 6, o)
            SCFm.stabilize!(SCFm.Stabilizer{T}(), d, T(-76), T(-76), 6, SCFm.SCFOptions{T}(robust = true))
        end
        SCFm._total_shift(o, s, true)
        SCFm._total_damping(o, s)
        SCFm._oscillating(s, T(1))
        # The unrestricted run: the doublet water cation with each guess, on both J/K paths, damped and
        # shifted, the loop, the stop predicate, and the spin contamination with its errors; the
        # populations and the dipole moment of it and of a restricted result.
        U = SCFm.UnrestrictedReference()
        cation = Molecule(water.atoms; charge = 1, multiplicity = 2)
        for path in (SCFm.DirectJK(), SCFm.PackedJK())
            unrestricted_run(cation, bs, SCFm.HartreeFock(path), o, SCFm.DefaultGuess(), lg, S)
            unrestricted_run(cation, bs, SCFm.HartreeFock(path), o, SCFm.GWHGuess(), lg, S)
            unrestricted_run(cation, bs, SCFm.HartreeFock(path), o, SCFm.CoreGuess(), lg, S)
            unrestricted_run(cation, bs, SCFm.HartreeFock(path), o, SCFm.SADGuess(; spins = [1, 0, 0]), lg, S)
            restricted_open_run(cation, bs, SCFm.HartreeFock(path), o, SCFm.DefaultGuess(), lg, S)
            restricted_open_run(cation, bs, SCFm.HartreeFock(path), o, SCFm.CoreGuess(), lg, S)
        end
        RO = SCFm.RestrictedOpenReference()
        for f in (
                () -> SCFm.SCFState(RO, cation, bs, m; options = SCFm.SCFOptions{T}(smearing = :fermi_dirac, smearing_width = T(0.01))),
                () -> SCFm.SCFState(RO, cation, bs, m; options = o, guess = SCFm.SADGuess()),
            )
            try
                f()
            catch e
                e isa ArgumentError || rethrow()
            end
        end
        # The restricted open-shell Kohn-Sham run, and its refusal of a double hybrid.
        restricted_open_run(cation, bs, SCFm.KohnSham(QuantumEngine.DFT.resolve_functional(Val(:pbe), T), SCFm.DirectJK()), o, SCFm.DefaultGuess(), lg, S)
        try
            SCFm.SCFState(RO, cation, bs, SCFm.KohnSham(QuantumEngine.DFT.resolve_functional(Val(:b2plyp), T), SCFm.DirectJK()); options = o)
        catch e
            e isa QuantumEngine.Errors.NotImplemented || rethrow()
        end
        ru = SCFm.run_scf(U, cation, bs, m; options = od)
        SCFm.run_scf(U, cation, bs, m; options = o, guess = SCFm.DensityGuess(ru.density, ru.mo_coefficients, ru.occupations))
        population_run(ru, S, bs, cation)
        population_run(SCFm.run_scf(R, water, bs, m; options = o), S, bs, water)
        # The checkpoint: a restricted, an unrestricted and a restricted open-shell result written and read back, the
        # compatibility check, and each of its errors.
        let path = tempname(), rc = SCFm.run_scf(R, water, bs, m; options = o)
            SCFm.write_checkpoint(path, ru, cation, bs)
            su = SCFm.read_checkpoint(path, U, T)
            SCFm.compatible(su, cation, bs, U)
            SCFm.write_checkpoint(path, SCFm.run_scf(RO, cation, bs, m; options = o), cation, bs)
            SCFm.compatible(SCFm.read_checkpoint(path, RO, T), cation, bs, RO)
            SCFm.write_checkpoint(path, ru, cation, bs)
            SCFm.write_checkpoint(path, rc, water, bs)
            sr = SCFm.read_checkpoint(path, R, T)
            SCFm.compatible(sr, water, bs, R)
            SCFm.BasisRecord(bs) == sr[3]
            for f in (
                    () -> SCFm.read_checkpoint(path, U, T),
                    () -> SCFm.read_checkpoint(path, RO, T),
                    () -> SCFm.read_checkpoint(path, R, T === Float64 ? Float32 : Float64),
                    () -> SCFm.compatible(sr, cation, bs, R),
                    () -> SCFm.compatible(sr, water, bs, U),
                    () -> SCFm.write_checkpoint(path, rc, water, QuantumEngine.Basis.BasisSet(bs.shells[1:1], 1, "x")),
                )
                try
                    f()
                catch e
                    e isa Union{ArgumentError, DimensionMismatch} || rethrow()
                end
            end
            rm(path)
        end

        for f in (
                () -> SCFm.spin_contamination(ru, zeros(T, 2, 2)),
                () -> SCFm.spin_contamination(ru, fill(T(NaN), n, n)),
                () -> SCFm.spin_contamination(
                    SCFm.SCFResult(
                        U, ru.energy, ru.iterations, ru.density, ru.fock, ru.mo_coefficients, ru.mo_energies,
                        (fill(T(0.5), n), ru.occupations[2]), ru.n_alpha, ru.n_beta, ru.energy_components, ru.history,
                    ), S,
                ),
            )
            try
                f()
            catch e
                (e isa ArgumentError || e isa DimensionMismatch || e isa NumericalError) || rethrow()
            end
        end
        for f in (
                () -> SCFm.run_scf(R, water, bs, m; options = SCFm.SCFOptions{T}(max_iterations = 1, energy_tol = T(1.0e-4), commutator_tol = T(1.0e-2), density_tol = T(1.0e-2))),
                () -> SCFm.run_scf(R, water, bs, m; options = o, cancel = Threads.Atomic{Bool}(true)),
                () -> SCFm.run_scf(R, water, bs, m; options = SCFm.SCFOptions{T}(energy_tol = T(1.0e-30), commutator_tol = T(1), density_tol = T(1))),
                () -> SCFm.run_scf(R, water, bs, m; options = SCFm.SCFOptions{T}(energy_tol = T(1), commutator_tol = T(1.0e-30), density_tol = T(1))),
                () -> SCFm.run_scf(R, water, bs, m; options = SCFm.SCFOptions{T}(energy_tol = T(1), commutator_tol = T(1), density_tol = T(1.0e-30))),
                () -> SCFm.SCFState(R, water, bs, m; options = SCFm.SCFOptions{T}(diis = :ediis)),
                () -> SCFm.level_shift!(zeros(T, 2, 2), S, H, T(0.2), SCFm.EigenWorkspace{T}(n)),
                () -> SCFm.level_shift!(zeros(T, n, n), S, fill(T(NaN), n, n), T(0.2), SCFm.EigenWorkspace{T}(n)),
                () -> SCFm.level_shift!(zeros(T, n, n), S, H, T(NaN), SCFm.EigenWorkspace{T}(n)),
                () -> SCFm.level_shift!(fill(T(NaN), n, n), S, H, T(0.2), SCFm.EigenWorkspace{T}(n)),
                () -> SCFm.mix!(zeros(T, n, n), S, H, 1, false, false, T(1)),
                () -> SCFm.run_scf(R, water, bs, m; options = SCFm.SCFOptions{T}(smearing = :gaussian, smearing_width = T(0.1))),
                () -> SCFm.SCFState(R, Molecule(water.atoms; charge = 1, multiplicity = 2), bs, m; options = o),
                () -> SCFm.SCFState(R, water, bs, m; options = o, S = zeros(T, 2, 2)),
                () -> SCFm.SCFState(R, water, bs, m; options = o, guess = SCFm.DensityGuess((S, S), (S, S), (zeros(T, n), zeros(T, n)))),
                () -> SCFm.SCFState(R, water, bs, m; options = o, guess = SCFm.DensityGuess((S[1:2, 1:2],), (S[1:2, 1:2],), (zeros(T, 2),))),
                () -> SCFm.mix!(zeros(T, n, n), zeros(T, 2, 2), H, 1, false, false),
                () -> SCFm.SCFState(R, water, bs, m; options = o, guess = SCFm.SADGuess(; spins = [0, 1, 0])),
                () -> SCFm.SCFState(R, water, bs, m; options = o, guess = SCFm.SADGuess(; charges = [0])),
                () -> SCFm.ground_state_configuration(37, 0),
            )
            try
                f()
            catch e
                e isa Union{ArgumentError, DimensionMismatch, NumericalError, SCFNotConverged, SCFCancelled, NotImplemented} ||
                    rethrow()
            end
        end
    end
    # The result type, the nuclear-repulsion gradient with point charges and the energy-weighted
    # density of `Gradients`, on matrices and views, and their errors, rendered.
    GRm = QuantumEngine.Gradients
    for T in (Float64, Float32)
        q = [PointCharge(T(-0.5), SVector{3, T}(3, 0, 0))]
        molg = Molecule([Atom(a.symbol, T.(a.position)) for a in water.atoms]; point_charges = q)
        GRm.GradientResult{T}(3)
        G = zeros(T, 4, 4)
        GRm.nuclear_repulsion_gradient!(view(G, 1:3, 1:3), molg)
        GRm.nuclear_repulsion_gradient!(zeros(T, 3, 3), molg)
        C = T[i == j ? 1 : 0 for i in 1:4, j in 1:3]
        e, o = T[-1, 0.5, 1], T[2, 0, 0]
        GRm.energy_weighted_density!(zeros(T, 4, 4), zeros(T, 4, 6), C, e, o, 2)
        GRm.energy_weighted_density!(view(zeros(T, 5, 5), 1:4, 1:4), zeros(T, 4, 6), view(C, 1:4, 1:3), e, o, 2)
        bsg = build_basis(molg, "sto-3g", T)
        gwg = GRm.OneElectronGradientWorkspace(bsg)
        Pg = fill(T(0.1), bsg.nao, bsg.nao)
        GRm.one_electron_gradient!(zeros(T, 3, 3), gwg, Pg, molg)
        GRm.one_electron_gradient!(view(zeros(T, 4, 4), 1:3, 1:3), gwg, view(Pg, 1:bsg.nao, 1:bsg.nao), molg)
        GRm.pulay_gradient!(zeros(T, 3, 3), gwg, Pg)
        GRm.pulay_gradient!(view(zeros(T, 4, 4), 1:3, 1:3), gwg, view(Pg, 1:bsg.nao, 1:bsg.nao))
        nt = (nuclear = zeros(T, 3, 2),)
        for f in (
                () -> GRm.GradientResult{T}(-1), () -> GRm.GradientResult{T, typeof(nt)}(zeros(T, 3, 3), nt),
                () -> GRm.GradientResult{T, typeof(nt)}(zeros(T, 2, 2), nt),
                () -> GRm.nuclear_repulsion_gradient!(zeros(T, 2, 3), molg),
                () -> GRm.nuclear_repulsion_gradient!(zeros(T, 4, 3), Molecule([molg.atoms; molg.atoms[1]])),
                () -> GRm.nuclear_repulsion_gradient!(zeros(T, 3, 3), Molecule(molg.atoms; point_charges = [PointCharge(one(T), molg.atoms[1].position)])),
                () -> GRm.energy_weighted_density!(zeros(T, 4, 4), zeros(T, 4, 6), C, e, o, 3),
                () -> GRm.energy_weighted_density!(zeros(T, 4, 4), zeros(T, 4, 6), C, T[1], o, 2),
                () -> GRm.energy_weighted_density!(zeros(T, 3, 4), zeros(T, 4, 6), C, e, o, 2),
                () -> GRm.energy_weighted_density!(zeros(T, 4, 4), zeros(T, 4, 1), C, e, o, 2),
                () -> GRm.one_electron_gradient!(zeros(T, 2, 3), gwg, Pg, molg),
                () -> GRm.one_electron_gradient!(zeros(T, 3, 3), gwg, zeros(T, 2, 2), molg),
                () -> GRm.pulay_gradient!(zeros(T, 3, 2), gwg, Pg),
                () -> GRm.pulay_gradient!(zeros(T, 3, 3), gwg, zeros(T, 2, 2)),
            )
            try
                f()
            catch err
                err isa Union{ArgumentError, DimensionMismatch} || rethrow()
                showerror(io, err)
            end
        end
    end
    return
end

# Evaluators of the optimizer workload: the all-pairs Morse potential `De (1 − exp(−(r − re)))²`
# (its gradient written into a buffer for three atoms, so a call allocates nothing and the
# optimizer's `:noalloc` steps are judged on their own code), and an evaluator that always throws.
# The model of the transition-state workload: `½ ζᵀKζ + c (uᵀζ)⁴` with `ζ = vec(X − X0)`.
struct WorkloadQuartic{T}
    K::Matrix{T}
    u::Vector{T}
    c::T
    X0::Matrix{T}
end

function (q::WorkloadQuartic{T})(mol::Molecule{T}) where {T}
    n = length(mol.atoms)
    ζ = zeros(T, 3n)
    for a in 1:n, k in 1:3
        ζ[3 * (a - 1) + k] = mol.atoms[a].position[k] - q.X0[k, a]
    end
    Kζ = q.K * ζ
    t = sum(q.u .* ζ)
    g = Kζ .+ 4 * q.c * t^3 .* q.u
    return T(0.5) * sum(ζ .* Kζ) + q.c * t^4, reshape(g, 3, n)
end

struct WorkloadMorse{T}
    De::T
    re::T
    G::Matrix{T}
end
WorkloadMorse{T}(De, re) where {T} = WorkloadMorse{T}(De, re, zeros(T, 3, 3))

function (m::WorkloadMorse{T})(mol::Molecule{T}) where {T}
    n = length(mol.atoms)
    G = m.G
    fill!(G, zero(T))
    E = zero(T)
    for j in 1:n, i in 1:(j - 1)
        d = mol.atoms[i].position - mol.atoms[j].position
        r = sqrt(sum(abs2, d))
        ex = exp(-(r - m.re))
        E += m.De * (1 - ex)^2
        g = 2 * m.De * (1 - ex) * ex / r
        for k in 1:3
            G[k, i] += g * d[k]
            G[k, j] -= g * d[k]
        end
    end
    return E, G
end

mutable struct WorkloadFail{F}
    inner::F
    n::Int
    calls::Int
end
WorkloadFail(inner, n) = WorkloadFail(inner, n, 0)
function (f::WorkloadFail)(mol)
    f.calls += 1
    f.calls == f.n && throw(ErrorException("workload failure"))
    return f.inner(mol)
end

# The Coulomb energy of point charges on the atoms, generic in the position type so that `hessian`
# can pass PureTaylor series, with the dipole when `D`.
struct WorkloadCharges{T, D}
    q::Vector{T}
end
function (w::WorkloadCharges{T, D})(mol::Molecule{S}) where {T, D, S}
    n = length(mol.atoms)
    E = zero(S)
    G = zeros(S, 3, n)
    μ = zeros(S, 3)
    for (j, b) in enumerate(mol.atoms)
        for k in 1:3
            μ[k] += w.q[j] * b.position[k]
        end
        for (i, a) in enumerate(mol.atoms)
            i < j || continue
            d = a.position - b.position
            r = sqrt(sum(abs2, d))
            E += w.q[i] * w.q[j] / r
            f = w.q[i] * w.q[j] / r^3
            for k in 1:3
                G[k, i] -= f * d[k]
                G[k, j] += f * d[k]
            end
        end
    end
    return D ? (E, G, μ) : (E, G)
end

# A harmonic well at the origin: the evaluator of the nudged elastic band workload.
struct NEBWell{T}
    k::T
end
function (w::NEBWell{T})(mol::Molecule{T}) where {T}
    G = zeros(T, 3, length(mol.atoms))
    for (c, a) in enumerate(mol.atoms), j in 1:3
        G[j, c] = w.k * a.position[j]
    end
    return sum(abs2, G) / (2 * w.k), G
end

# The options, state, convergence test, log line and trajectory frame of `Geometry`, in Float64 and
# Float32, with their errors.
function workload_geometry(io, water)
    Gm = QuantumEngine.Geometry
    for T in (Float64, Float32)
        opts = Gm.OptimizationOptions{T}()
        Gm.OptimizationOptions{T}(; require_all = false)
        state = Gm.OptimizationState(zeros(T, 3, 3), T(-76.5), fill(T(1.0e-5), 3, 3))
        Gm.converged(opts, state)
        Gm.converged(Gm.OptimizationOptions{T}(; require_all = false), state)
        Gm.write_opt_line(io, 3, T(-1.1167143252), T(4.024e-2))
        # The nudged elastic band: the initial band, the serial and the per-image-evaluator forms
        # (with and without the climbing image), and the errors.
        nr = Molecule([Atom("H", T[0, 0, 0]), Atom("H", T[0, 0, 1])])
        np = Molecule([Atom("H", T[0, 0, 0]), Atom("H", T[0, 0, 2])])
        well = NEBWell{T}(T(1))
        Gm.interpolate_images(nr, np, 3)
        Gm.neb(well, nr, np; nimages = 5, options = Gm.NEBOptions{T}(; max_steps = 3))
        Gm.neb(fill(well, 3), nr, np; nimages = 5, climbing = false, options = Gm.NEBOptions{T}(; max_steps = 3))
        Gm.neb(well, nr, np; nimages = 3)
        band = Gm.interpolate_images(nr, np, 3)
        for f in (
                () -> Gm.interpolate_images(nr, nr, 3),
                () -> Gm.interpolate_images(nr, np, 2),
                () -> Gm.interpolate_images(nr, Molecule([Atom("H", T[0, 0, 0]), Atom("He", T[0, 0, 1])]), 3),
                () -> Gm.interpolate_images(nr, Molecule([Atom("H", T[0, 0, 0])]), 3),
                () -> Gm.interpolate_images(nr, Molecule(np.atoms; charge = 1), 3),
                () -> Gm.neb(well, nr, np; nimages = 5, k = T(-1)),
                () -> Gm.neb(fill(well, 1), nr, np; nimages = 5),
                () -> Gm.neb(well, nr, np; memory_limit_bytes = 1),
                () -> Gm.neb(mol -> (T(0), zeros(T, 3, 1)), nr, np),
                () -> Gm.NEBOptions{T}(; step = zero(T)),
                () -> Gm.NEBOptions{T}(; max_steps = 0),
                () -> Gm.neb_force!(zeros(T, 3, 2), 1, band, zeros(T, 3), [zeros(T, 3, 2) for _ in 1:3], T(0.1), false),
                () -> Gm.neb_force!(zeros(T, 3, 3), 2, band, zeros(T, 3), [zeros(T, 3, 2) for _ in 1:3], T(0.1), false),
            )
            try
                f()
            catch err
                err isa Union{ArgumentError, DimensionMismatch} || rethrow()
                showerror(io, err)
            end
        end
        # The redundant internals of water and of a four-atom chain with a torsion: build, B-matrix,
        # pseudo-inverse, values and back-transformation, and the errors.
        chain = Molecule(
            [
                Atom("O", T[0, 0, 0]), Atom("O", T[0, 0, 2.7]),
                Atom("H", T[1.7, 0, -0.3]), Atom("H", T[-1.0, 1.4, 3.0]),
            ]
        )
        for m in (Molecule([Atom(a.symbol, T.(a.position)) for a in water.atoms]), chain)
            ri = Gm.internals(m)
            X = Gm._coordinates(m)
            Gm.internals(m; torsions = false)
            Gm.bmatrix(ri, m)
            Gm.bmatrix!(ri, X)
            Gm.ginverse!(ri)
            # A repeated primitive row: the Cholesky inverse is rejected and the eigen path runs.
            rd = Gm.internals(m)
            rd.B[end, :] .= rd.B[1, :]
            Gm.ginverse!(rd)
            Gm.primitive_values!(zeros(T, length(ri.primitives)), ri, X)
            Gm.back_transform!(X, ri, fill(T(0.01), length(ri.primitives)))
            Gm.back_transform!(X, ri, fill(T(0.01), length(ri.primitives)); maxiter = 0, tol = 1.0e-4)
            for f in (
                    () -> Gm.bmatrix!(ri, zeros(T, 3, 1)),
                    () -> Gm.primitive_values!(zeros(T, 1), ri, X),
                    () -> Gm.back_transform!(X, ri, zeros(T, 1)),
                )
                try
                    f()
                catch err
                    err isa DimensionMismatch || rethrow()
                    showerror(io, err)
                end
            end
        end
        try
            Gm.internals(Molecule([Atom("C", T[0, 0, 0]), Atom("O", T[0, 0, 2.2]), Atom("O", T[0, 0, -2.2])]))
        catch err
            err isa ArgumentError || rethrow()
            showerror(io, err)
        end
        # The simplified Lindh model Hessian: allocating and in place, a single atom, and the errors.
        mw = Molecule([Atom(a.symbol, T.(a.position)) for a in water.atoms])
        Gm.model_hessian(mw, Val(:lindh_simplified))
        Gm.model_hessian(Molecule([Atom("H", T[0, 0, 0])]), Val(:lindh_simplified))
        Gm.model_hessian!(zeros(T, 9, 9), Gm.ModelHessianWorkspace{T}(3), mw, Val(:lindh_simplified))
        # The Lindh model: allocating, in place with and without screening, a single atom, and the errors.
        Gm.model_hessian(mw, Val(:lindh))
        Gm.model_hessian(Molecule([Atom("H", T[0, 0, 0])]), Val(:lindh))
        Gm.model_hessian!(zeros(T, 9, 9), Gm.LindhWorkspace{T}(3), mw, Val(:lindh); screen = false)
        Gm.model_hessian!(zeros(T, 9, 9), Gm.LindhWorkspace{T}(3), mw, Val(:lindh))
        for f in (
                () -> Gm.model_hessian(mw, Val(:lindh_simplified); memory_limit_bytes = 1),
                () -> Gm.model_hessian(mw, Val(:lindh); memory_limit_bytes = 1),
                () -> Gm.LindhWorkspace{T}(-1),
                () -> Gm.model_hessian!(zeros(T, 9, 8), Gm.LindhWorkspace{T}(3), mw, Val(:lindh)),
                () -> Gm.model_hessian!(zeros(T, 6, 6), Gm.LindhWorkspace{T}(2), mw, Val(:lindh)),
                () -> Gm.internals(mw; memory_limit_bytes = 1),
                () -> Gm.ModelHessianWorkspace{T}(-1),
                () -> Gm.model_hessian!(zeros(T, 9, 8), Gm.ModelHessianWorkspace{T}(3), mw, Val(:lindh_simplified)),
                () -> Gm.model_hessian!(zeros(T, 6, 6), Gm.ModelHessianWorkspace{T}(2), mw, Val(:lindh_simplified)),
                () -> Gm.model_hessian(Molecule([Atom("H", T[0, 0, 0]), Atom("H", T[0, 0, 0])]), Val(:lindh_simplified)),
            )
            try
                f()
            catch err
                err isa Union{ArgumentError, DimensionMismatch} || rethrow()
                showerror(io, err)
            end
        end
        # The redundant-internal optimizer: runs on a Morse evaluator with and without log and
        # trajectory, the step limit, a topology change, the bound step on its own, and the errors.
        stiff = WorkloadMorse{T}(T(2.0), T(1.9))
        Gm.optimize(stiff, mw)
        Gm.optimize(stiff, mw; log = io, trajectory = io, options = Gm.OptimizationOptions{T}(; max_steps = 2, require_all = false))
        Gm.optimize(stiff, mw; optimizer = Gm.RICOptimizer{T}(; torsions = false, caps = (0.1, 0.2)))
        apart = Molecule([Atom("C", T[0, 0, 0]), Atom("C", T[3.5, 0, 0]), Atom("C", T[1.4, 3.3, 0])])
        Gm.optimize(WorkloadMorse{T}(T(0.2), T(4.2)), apart)
        bound = Gm._bind(Gm.RICOptimizer{T}(), stiff, mw, Gm.OptimizationOptions{T}(), 2^31)
        ev0 = stiff(mw)
        Gm.step!(bound, Gm.OptimizationState(Gm._coordinates(mw), ev0[1], ev0[2]))
        Gm.converged(bound, Gm.OptimizationState(Gm._coordinates(mw), ev0[1], ev0[2]))
        for f in (
                () -> Gm.optimize(WorkloadFail(stiff, 1), mw),
                () -> Gm.optimize(WorkloadFail(stiff, 2), mw),
                () -> Gm.optimize(stiff, mw; memory_limit_bytes = 1),
                let G = zeros(T, 3, 3)
                    () -> Gm.optimize(m -> (T(NaN), G), mw)
                end,
                let G = zeros(T, 3, 2)
                    () -> Gm.optimize(m -> (T(0), G), mw)
                end,
                () -> Gm.step!(Gm.RICOptimizer{T}(), Gm.OptimizationState(zeros(T, 3, 3), T(0), zeros(T, 3, 3))),
                () -> Gm.step!(bound, Gm.OptimizationState(zeros(T, 3, 2), T(0), zeros(T, 3, 2))),
                () -> Gm.RICOptimizer{T}(; caps = (0.3,)),
                () -> Gm.RICOptimizer{T}(; initial_inverse = (2.0, 0.0, 8.0)),
            )
            try
                f()
            catch err
                err isa Union{ArgumentError, DimensionMismatch, ErrorException, Gm.OptimizationStepError} || rethrow()
                showerror(io, err)
            end
        end
        # The Cartesian optimizers: runs with and without log, trajectory and the oracle's criteria,
        # the bound step on its own, and the errors.
        for opt in (Gm.CartesianBFGS{T}(), Gm.CartesianLBFGS{T}())
            Gm.optimize(stiff, mw; optimizer = opt)
            Gm.optimize(stiff, mw; optimizer = opt, log = io, trajectory = io, options = Gm.OptimizationOptions{T}(; max_steps = 2, require_all = false))
            cbound = Gm._bind(opt, stiff, mw, Gm.OptimizationOptions{T}(), 2^31)
            Gm.step!(cbound, Gm.OptimizationState(Gm._coordinates(mw), ev0[1], ev0[2]))
            Gm.converged(cbound, Gm.OptimizationState(Gm._coordinates(mw), ev0[1], ev0[2]))
            Gm._rebuild(cbound, Gm._coordinates(mw), 2^31)
        end
        for f in (
                () -> Gm.CartesianBFGS{T}(; initial_hessian = :identity),
                () -> Gm.CartesianLBFGS{T}(; m = 0),
                () -> Gm.step!(Gm.CartesianBFGS{T}(), Gm.OptimizationState(zeros(T, 3, 3), T(0), zeros(T, 3, 3))),
                () -> Gm.step!(Gm.CartesianLBFGS{T}(), Gm.OptimizationState(zeros(T, 3, 3), T(0), zeros(T, 3, 3))),
                () -> Gm.optimize(stiff, mw; optimizer = Gm.CartesianBFGS{T}(), memory_limit_bytes = 1),
                () -> Gm.optimize(stiff, mw; optimizer = Gm.CartesianLBFGS{T}(), memory_limit_bytes = 1),
            )
            try
                f()
            catch err
                err isa ArgumentError || rethrow()
                showerror(io, err)
            end
        end
        # Constraints: conversion from the input, the rows, the constrained step (allocating and in
        # place, and from the inverse Hessian), the restore, constrained runs with frozen atoms and
        # with bond, angle and dihedral rows, and the errors.
        In = QuantumEngine.Input
        cmol = Molecule([Atom(a.symbol, T.(a.position)) for a in chain.atoms])
        Xc = Gm._coordinates(cmol)
        cs = [
            Gm.Constraint(In.Constraint(In.FreezeAtom, (1, 0, 0, 0), nothing), cmol),
            Gm.Constraint(In.Constraint(In.FreezeBond, (1, 3, 0, 0), 1.9), cmol),
            Gm.Constraint(In.Constraint(In.FreezeAngle, (3, 1, 2, 0), nothing), cmol),
            Gm.Constraint(In.Constraint(In.FreezeDihedral, (3, 1, 2, 4), nothing), cmol),
        ]
        cws = Gm.ConstraintWorkspace{T}(4, 6)
        Gm.constraint_rows!(cws.Bc, cws.r, cs, Xc)
        Gm.restore_constraints!(copy(Xc), cs, cws)
        Gm.restore_constraints!(copy(Xc), cs, cws; maxiter = 2, tol = T(1.0e-3))
        Hc = Matrix{T}(undef, 12, 12)
        for j in 1:12, i in 1:12
            Hc[i, j] = i == j ? T(2) : zero(T)
        end
        Gm.constrained_step!(zeros(T, 12), Gm.ConstrainedStepWorkspace{T}(12, 6), Hc, ones(T, 12), cws.Bc, cws.r)
        Gm.constrained_step(Hc, ones(T, 12), cws.Bc, cws.r)
        Gm.range_space_step!(zeros(T, 12), Gm.RangeSpaceWorkspace{T}(12, 6), Hc, ones(T, 12), cs, cws.Bc, cws.r)
        # The P-RFO step (a followed mode with a gradient, at a minimum and at an index-one point), the
        # Bofill update (a generic pair, an exact secant pair and a zero step) and the trust radius.
        pws = Gm.PRFOWorkspace{T}(3)
        pb, pV, pg, ph = T[-1, 0.5, 2], T[0.6 0 -0.8; 0 1 0; 0.8 0 0.6], T[0.3, -0.2, 0.1], zeros(T, 3)
        Gm.prfo_step!(ph, pws, pb, pV, pg, 1, T(0.5))
        Gm.prfo_step!(ph, pws, pb, pV, pg, 2, T(0.05))
        Gm.prfo_step!(ph, pws, T[1, 2, 3], pV, zeros(T, 3), 1, T(0.3))
        Gm.prfo_step!(ph, pws, T[1, 2, 3], pV, zeros(T, 3), 1, T(0.3); kick = true)
        Gm.prfo_step!(ph, pws, T[-1, 2, 3], pV, zeros(T, 3), 1, T(0.3); kick = true)
        Gm.prfo_step!(ph, pws, T[2, 2, 3], pV, T[1.0e-7, 0.5, 0], 1, T(0.3); force_floor = T(1.0e-3), tau = T(1.0e-6))
        Gm.prfo_step!(ph, pws, T[2, 2, 3], pV, T[1.0e-7, 0.5, 0], 1, T(0.3); kick = true, force_floor = T(1.0e-3), tau = T(1.0e-6))
        Gm.prfo_step!(ph, pws, T[-1, 2, 3], pV, T[1.0e-7, 0.5, 0], 1, T(0.3); force_floor = T(1.0e-3), tau = T(1.0e-6))
        Gm.prfo_step!(ph, pws, pb, pV, zeros(T, 3), 1, T(0.3))
        Gm.prfo_step!(zeros(T, 1), Gm.PRFOWorkspace{T}(1), T[-1], ones(T, 1, 1), T[0.2], 1, T(0.3))
        Gm.prfo_step!(ph, pws, T[-2, -1, 3], T[1 0 0; 0 1 0; 0 0 1], T[0.7, 1.0e-5, 0.5], 1, T(0.5))
        pH = T[2 0.1 0; 0.1 1 0.2; 0 0.2 3]
        Gm.bofill_update!(pH, pws, T[0.1, -0.2, 0.3], T[0.3, 0.1, -0.4])
        Gm.bofill_update!(pH, pws, T[0.1, -0.2, 0.3], pH * T[0.1, -0.2, 0.3])
        Gm.bofill_update!(pH, pws, zeros(T, 3), ones(T, 3))
        for ratio in T[0.1, 3, 1, 0.5]
            Gm._trust_update(T(0.1), ratio, T(0.1))
        end
        Gm._trust_update(T(0.1), T(1), T(0.1); tmax = T(0.15))
        # The transition-state search: P-RFO from the exact Hessian and from the model, with the log and
        # the trajectory, with a frozen atom and a bond held, and the errors; the highest point of a line.
        Kq = T(2) * Matrix{T}(I, 12, 12)
        uq = T[sin(i) for i in 1:12]
        uq ./= sqrt(sum(abs2, uq))
        Kq .-= 3 .* (uq * uq')
        qmodel = WorkloadQuartic{T}(Kq, uq, T(0.5), Xc)
        qhess(m) = copy(Kq)
        qstart = Molecule([Atom(a.symbol, T[cmol.atoms[i].position[k] + T(0.2) * uq[3 * (i - 1) + k] for k in 1:3]) for (i, a) in enumerate(cmol.atoms)])
        Gm.saddle_point(qmodel, qhess, qstart)
        Gm.saddle_point(qmodel, nothing, qstart; hessian = :model)
        Gm.saddle_point(qmodel, qhess, qstart; log = io, trajectory = io, options = Gm.OptimizationOptions{T}(; max_steps = 2, require_all = false))
        Gm.saddle_point(qmodel, qhess, qstart; mode = 2, trust = T(0.05), max_trust = T(0.2), constraints = cs[1:1], options = Gm.OptimizationOptions{T}(; max_steps = 3))
        Gm.saddle_point(qmodel, qhess, qstart; constraints = cs[2:2], options = Gm.OptimizationOptions{T}(; max_steps = 3))
        Gm.saddle_point(qmodel, qhess, cmol; options = Gm.OptimizationOptions{T}(; max_steps = 3))
        Gm.saddle_point(qmodel, nothing, cmol; hessian = :model)
        Gm.lst_maximum(qmodel, cmol, qstart)
        Gm.lst_maximum(qmodel, cmol, qstart; npoints = 5)
        Gm.SaddleResult{T}(true, :converged, T(0), zeros(T, 3, 2), 1, 1, T[0], T[0], zeros(T, 6, 6), 1)
        # The reaction coordinate: both directions, one direction, the model Hessian, the stop rules, the step, the
        # writers and the errors.
        bond = (Xc[:, 2] - Xc[:, 1]) / sqrt(sum(abs2, Xc[:, 2] - Xc[:, 1]))
        wq = zeros(T, 12)
        wq[1:3] = -bond / sqrt(T(2))
        wq[4:6] = bond / sqrt(T(2))
        Kw = T(2) * Matrix{T}(I, 12, 12) - 3 * (wq * wq')
        imodel = WorkloadQuartic{T}(Kw, wq, T(0.5), Xc)
        ihess(m) = copy(Kw)
        iflip = Ref(false)
        shifted = function (m)
            e, g = imodel(m)
            iflip[] = !iflip[]
            return iflip[] ? e : e + T(0.01), g
        end
        iw = Gm.IRCWorkspace{T}(2)
        isq = T[1, 2]
        Gm.irc_step!(zeros(T, 3, 2), iw, T[0.3 0.1; -0.1 0.4; 0.2 -0.2], isq, T(0.1))
        Gm.irc_quadratic_step!(copy(Xc), Gm.IRCQuadraticWorkspace{T}(4), Kw, T[0.3 0.1 0 0.2; -0.1 0.4 0.1 0; 0.2 -0.2 0 0.1], ones(T, 4), T(0.1))
        ires = Gm.irc(imodel, ihess, cmol; max_points = 3)
        Gm.irc(imodel, ihess, cmol; rule = :euler, max_points = 3)
        Gm.irc(imodel, ihess, cmol; hessian_every = 1, max_points = 3)
        Gm.irc(imodel, ihess, cmol; hessian_every = 0, max_points = 3)
        Gm.irc(imodel, ihess, cmol; direction = :forward, max_points = 2)
        Gm.irc(imodel, ihess, cmol; direction = :backward, step = T(0.2), max_points = 2)
        Gm.irc(imodel, nothing, cmol; hessian = :model, max_points = 2)
        Gm.irc(imodel, ihess, cmol; grad_tol = T(1.0e3), max_points = 2)
        Gm.irc(imodel, ihess, cmol; step = T(0.5), max_points = 12)
        Gm.irc(imodel, ihess, cmol; branch_evaluator = () -> imodel, max_points = 2)
        Gm.irc(imodel, ihess, cmol; energy_tol = T(1.0e-3), max_points = 2)
        Gm.write_irc_xyz(io, ires, cmol)
        Gm.write_irc_csv(io, ires)
        Gm.IRCResult{T}(T[0], T[0], T[0], [zeros(T, 3, 2)], 1, (:none, :none), T[0])
        for f in (
                () -> Gm.irc(imodel, ihess, cmol; direction = :up),
                () -> Gm.irc(imodel, ihess, cmol; rule = :rk4),
                () -> Gm.irc(imodel, ihess, cmol; hessian_every = -1),
                () -> Gm.irc_quadratic_step!(copy(Xc), Gm.IRCQuadraticWorkspace{T}(4), Kw, zeros(T, 3, 4), ones(T, 4), T(0.1)),
                () -> Gm.irc(imodel, ihess, cmol; hessian = :lindh),
                () -> Gm.irc(imodel, ihess, cmol; step = T(0)),
                () -> Gm.irc(imodel, ihess, cmol; grad_tol = T(0)),
                () -> Gm.irc(imodel, ihess, cmol; max_points = 0),
                () -> Gm.irc(imodel, ihess, cmol; energy_tol = T(0)),
                () -> Gm.irc(shifted, ihess, cmol; max_points = 2),
                () -> Gm.irc(imodel, nothing, cmol),
                () -> Gm.irc(imodel, m -> Kq .* 0 .+ 1, cmol),
                () -> Gm.irc(m -> (T(NaN), zeros(T, 3, 4)), ihess, cmol),
                () -> Gm.irc_step!(zeros(T, 3, 2), iw, zeros(T, 3, 2), isq, T(0.1)),
                () -> Gm.irc_step!(zeros(T, 3, 2), iw, ones(T, 3, 2), isq, T(0)),
                () -> Gm.irc_step!(zeros(T, 3, 2), iw, ones(T, 3, 2), T[1, 2, 3], T(0.1)),
                () -> Gm.write_irc_xyz(io, ires, Molecule(cmol.atoms[1:2])),
                () -> Gm.IRCWorkspace{T}(-1),
            )
            try
                f()
            catch err
                err isa Union{ArgumentError, DimensionMismatch, ErrorException, Gm.OptimizationStepError} || rethrow()
                showerror(io, err)
            end
        end
        for f in (
                () -> Gm.saddle_point(qmodel, qhess, qstart; hessian = :lindh),
                () -> Gm.saddle_point(qmodel, qhess, qstart; mode = 0),
                () -> Gm.saddle_point(qmodel, qhess, qstart; mode = 20),
                () -> Gm.saddle_point(qmodel, qhess, qstart; trust = T(0.5)),
                () -> Gm.saddle_point(qmodel, qhess, qstart; memory_limit_bytes = 1),
                () -> Gm.saddle_point(qmodel, qhess, qstart; constraints = [cs[2], cs[2]]),
                () -> Gm.saddle_point(qmodel, m -> zeros(T, 3, 3), qstart),
                () -> Gm.saddle_point(m -> (T(NaN), zeros(T, 3, 4)), qhess, qstart),
                () -> Gm.lst_maximum(qmodel, cmol, qstart; npoints = 2),
                () -> Gm.lst_maximum(m -> (T(NaN), nothing), cmol, qstart),
                () -> Gm.ReducedWorkspace{T}(-1, 0),
            )
            try
                f()
            catch err
                err isa Union{ArgumentError, DimensionMismatch, ErrorException, Gm.OptimizationStepError} || rethrow()
                showerror(io, err)
            end
        end
        for f in (
                () -> Gm.PRFOWorkspace{T}(-1),
                () -> Gm.prfo_step!(ph, pws, pb, pV, pg, 4, T(1)),
                () -> Gm.prfo_step!(ph, pws, pb, pV, pg, 1, T(0)),
                () -> Gm.prfo_step!(zeros(T, 2), pws, pb, pV, pg, 1, T(1)),
                () -> Gm.prfo_step!(ph, pws, pb, pV, T[NaN, 0, 0], 1, T(1)),
                () -> Gm._trust_update(T(0.1), T(NaN), T(0.1)),
                () -> Gm.bofill_update!(zeros(T, 2, 2), pws, ones(T, 3), ones(T, 3)),
            )
            try
                f()
            catch err
                err isa Union{ArgumentError, DimensionMismatch} || rethrow()
                showerror(io, err)
            end
        end
        Gm.optimize(stiff, mw; constraints = cs[1:1])
        Gm.optimize(stiff, mw; constraints = [Gm.Constraint(In.Constraint(In.FreezeBond, (1, 2, 0, 0), 1.9), mw)])
        Gm.optimize(stiff, mw; constraints = cs[1:1], optimizer = Gm.CartesianBFGS{T}())
        Gm.optimize(stiff, mw; constraints = [Gm.Constraint(In.Constraint(In.FreezeBond, (1, 2, 0, 0), 1.9), mw)], optimizer = Gm.CartesianBFGS{T}())
        try
            Gm.optimize(stiff, mw; constraints = cs[1:1], optimizer = Gm.CartesianLBFGS{T}())
        catch err
            err isa ArgumentError || rethrow()
            showerror(io, err)
        end
        for f in (
                () -> Gm.Constraint(In.Constraint(In.FreezeBond, (1, 5, 0, 0), nothing), cmol),
                () -> Gm.Constraint(In.Constraint(In.FreezeBond, (2, 2, 0, 0), nothing), cmol),
                () -> Gm.constraint_rows!(zeros(T, 5, 12), cws.r, cs, Xc),
                () -> Gm.restore_constraints!(copy(Xc), cs[2:2], cws),
                () -> Gm.constrained_step!(zeros(T, 11), Gm.ConstrainedStepWorkspace{T}(12, 6), Hc, ones(T, 12), cws.Bc, cws.r),
                () -> Gm.constrained_step(Hc, ones(T, 12), zeros(T, 2, 12), ones(T, 2)),
                () -> Gm.ConstrainedStepWorkspace{T}(-1, 2),
                () -> Gm.range_space_step!(zeros(T, 11), Gm.RangeSpaceWorkspace{T}(12, 6), Hc, ones(T, 12), cs, cws.Bc, cws.r),
                () -> Gm.range_space_step!(zeros(T, 12), Gm.RangeSpaceWorkspace{T}(12, 2), Hc, ones(T, 12), [cs[2], cs[2]], zeros(T, 2, 12), ones(T, 2)),
                () -> Gm.RangeSpaceWorkspace{T}(-1, 2),
                () -> Gm.ConstraintWorkspace{T}(4, 6; memory_limit_bytes = 1),
                () -> Gm.optimize(stiff, mw; constraints = [cs[2], cs[2]]),
                () -> Gm.RICOptimizer{T}(; rigid_weight = 0),
            )
            try
                f()
            catch err
                err isa Union{ArgumentError, DimensionMismatch} || rethrow()
                showerror(io, err)
            end
        end
        for f in (
                () -> Gm.OptimizationOptions{T}(; max_steps = 0),
                () -> Gm.OptimizationOptions{T}(; grad_tol = zero(T)),
                () -> Gm.OptimizationState(zeros(T, 3, 2), T(0), zeros(T, 3, 3)),
            )
            try
                f()
            catch err
                err isa Union{ArgumentError, DimensionMismatch} || rethrow()
                showerror(io, err)
            end
        end
    end
    Gm.write_trajectory_frame(io, water, zeros(3, 3), -76.5)
    try
        Gm.write_trajectory_frame(io, water, zeros(3, 2), -76.5)
    catch err
        err isa DimensionMismatch || rethrow()
        showerror(io, err)
    end
    return nothing
end

# The SCF Hessian of H2 (restricted) and H3 (unrestricted), HF/STO-3G on every J/K path, and the
# error of a functional whose Hessian is not built. A function of its own, so that each call compiles for
# concrete argument types.
function scf_hessian_run(::Type{T}) where {T}
    SCFm = QuantumEngine.SCF
    Vb = QuantumEngine.Vibrations
    o = T === Float64 ? SCFm.SCFOptions(energy_tol = 1.0e-10) : SCFm.SCFOptions{Float32}(max_iterations = 200)
    tol = T === Float64 ? 1.0e-8 : 1.0e-4
    h2 = Molecule([Atom("H", T[0, 0, 0]), Atom("H", T[0, 0, 1.4])])
    h3 = Molecule([Atom("H", T[0, 0, z]) for z in (0, 2.7, 5.4)]; multiplicity = 2)
    for path in (SCFm.PackedJK(), SCFm.DirectJK()), mol in (h2, h3)
        Vb.hessian(QuantumEngine.Gradients.Evaluator(SCFm.HartreeFock(path), "sto-3g"; scf_options = o), mol; response_tol = tol)
    end
    Vb.hessian(QuantumEngine.Gradients.Evaluator(SCFm.HartreeFock(SCFm.PackedJK()), "sto-3g"; scf_options = o, dispersion = true), h2; response_tol = tol, dipole = false)
    # The fitted paths in Float64 only, which bounds the memory and the compile time of the workload.
    if T === Float64
        for path in (SCFm.RIJ, SCFm.RIJK, SCFm.RIK), mol in (h2, h3)
            jk = path(build_basis(mol, "def2-universal-jkfit", T))
            Vb.hessian(QuantumEngine.Gradients.Evaluator(SCFm.HartreeFock(jk), "sto-3g"; scf_options = o), mol; response_tol = tol)
        end
    end
    try
        Vb.hessian(QuantumEngine.Gradients.Evaluator(SCFm.KohnSham(QuantumEngine.DFT.resolve_functional(Val(:b2plyp), T), SCFm.PackedJK()), "sto-3g"; scf_options = o), h2)
    catch e
        e isa QuantumEngine.Errors.NotImplemented || rethrow()
    end
    for name in (:lda, :pbe0, :tpss)
        ks = SCFm.KohnSham(QuantumEngine.DFT.resolve_functional(Val(name), T), SCFm.PackedJK())
        # The unrestricted TPSS second derivatives return NaN in Float32 on this H3, so that call is not
        # made until they are fixed.
        for mol in (name === :tpss && T === Float32 ? (h2,) : (h2, h3))
            Vb.hessian(QuantumEngine.Gradients.Evaluator(ks, "sto-3g"; scf_options = o), mol; response_tol = tol)
        end
    end
    # The method an input builds: a Kohn-Sham word, which compiles the Hessian of every word.
    word(name) = findfirst(==(Val(name)), SCFm.KOHN_SHAM_WORDS)
    for mol in (h2, h3)
        Vb.hessian(QuantumEngine.Gradients.Evaluator(SCFm.KohnShamWord(word(:lda), SCFm.PackedJK()), "sto-3g"; scf_options = o), mol; response_tol = tol)
    end
    try
        Vb.hessian(QuantumEngine.Gradients.Evaluator(SCFm.KohnShamWord(word(:b2plyp), SCFm.PackedJK()), "sto-3g"; scf_options = o), h2)
    catch e
        e isa QuantumEngine.Errors.NotImplemented || rethrow()
    end
    return nothing
end

# The masses, principal moments and linear test of `Vibrations` in Float64 and Float32, with the
# errors.
function workload_vibrations(io, water)
    Vb = QuantumEngine.Vibrations
    for T in (Float64, Float32)
        mol = Molecule([Atom(a.symbol, T.(a.position)) for a in water.atoms])
        m = Vb.masses(mol)
        Vb.masses(mol; average = true)
        moments = Vb.principal_moments(mol, m)
        Vb._islinear(moments, sqrt(eps(T)))
        line = Molecule([Atom("H", T[0, 0, 0]), Atom("H", T[0, 0, 1.4])])
        Vb._islinear(Vb.principal_moments(line, Vb.masses(line)), sqrt(eps(T)))
        atom = Molecule([Atom("H", T[0, 0, 0])])
        Vb._islinear(Vb.principal_moments(atom, Vb.masses(atom)), sqrt(eps(T)))
        Hw = Matrix{T}(undef, 9, 9)
        for j in 1:9, i in 1:9
            Hw[i, j] = T(cos(i + j) + (i == j ? 4 : 0))
        end
        Vb.hessian(WorkloadCharges{T, false}(T[0.8, -0.4, -0.4]), mol)
        Vb.hessian(WorkloadCharges{T, true}(T[0.8, -0.4, -0.4]), mol)
        scf_hessian_run(T)
        Vb.analyze(Hw, mol)
        Vb.analyze(Hw, mol; project = false, average_masses = true)
        Vb.analyze(Vb.HessianResult{T}(Symmetric(Hw), T(-76), zeros(T, 3, 3), zeros(T, 0, 0), zero(T), 0, :generic_ad), mol)
        Vb.analyze(zeros(T, 3, 3), atom)
        ν = T[1600, 3650, 3750]
        Vb.thermochemistry(ν, mol, T(-76))
        Vb.thermochemistry(ν, mol, T(-76); average_masses = true, symmetry_number = 2)
        Vb.thermochemistry(T[], atom, T(-0.5))
        n = 3 * length(mol.atoms)
        va = Vb.VibrationalAnalysis{T}(ν, zeros(T, n, 3), ones(T, 3), m, false, zeros(T, 6), Symmetric(zeros(T, n, n)))
        Vb.thermochemistry(va, mol, T(-76); temperature = 310)
        apt = zeros(T, 3, n)
        Vb.ir_intensities(apt, va)
        Vb.ir_intensities(Vb.HessianResult{T}(Symmetric(zeros(T, n, n)), T(-76), zeros(T, 3, length(mol.atoms)), apt, zero(T), 0, :generic_ad), va)
        for f in (
                () -> Vb.masses(Molecule([Atom("H", T[0, 0, 0]), Atom("BqO", T[0, 0, 1])])),
                () -> Vb.principal_moments(mol, m[1:2]),
                () -> Vb.thermochemistry(T[1600], mol, T(-76); temperature = 0),
                () -> Vb.ir_intensities(zeros(T, 3, 3), va),
                () -> Vb.analyze(zeros(T, 3, 3), mol),
                () -> Vb.hessian(WorkloadCharges{T, false}(T[1, 1]), Molecule([Atom("H", T[0, 0, 0]), Atom("BqH", T[0, 0, 1.4])])),
            )
            try
                f()
            catch err
                err isa Union{ArgumentError, DimensionMismatch} || rethrow()
                showerror(io, err)
            end
        end
    end
    return nothing
end

# The tables of the frequency run in Float64 and Float32, and the run of `freq` and `optfreq` inputs with their
# errors.
function workload_frequency_input()
    Vb = QuantumEngine.Vibrations
    for T in (Float64, Float32)
        ν = T[-1200, 30, 1500, 3650]
        va = Vb.VibrationalAnalysis{T}(ν, zeros(T, 9, 4), ones(T, 4), ones(T, 3), false, zeros(T, 5), Symmetric(zeros(T, 9, 9)))
        th = Vb.Thermochemistry{T}(298.15, 101325, -0.02, -74.9, -74.8, -74.95, (trans = T(144), rot = T(28), vib = T(0.003), elec = T(0), total = T(173)))
        io = IOBuffer()
        Vb.write_frequency_table(io, va)
        Vb.write_thermo_report(io, th)
        Vb.write_ir_table(io, va, T[1, 2, 3, 4])
        try
            Vb.write_ir_table(io, va, T[1])
        catch err
            err isa DimensionMismatch || rethrow()
            showerror(io, err)
        end
    end
    mktempdir() do dir
        path = joinpath(dir, "h2.inp")
        text = "run_mode freq\nsymmetry_number 2\ngeometry bohr\nH 0 0 -0.673\nH 0 0 0.673\nend\nbasis sto-3g\nmethod hf\n"
        write(path, text)
        Vb.freq_from_input(path)
        Vb.freq_from_input(path; output = joinpath(dir, "b.log"), nworkers = 2)
        write(path, replace(text, "run_mode freq" => "run_mode optfreq\nmax_iterations 30"))
        Vb.freq_from_input(path)
        stalled = replace(text, "run_mode freq" => "run_mode optfreq\nmax_iterations 4", "0.673" => "0.9")
        for (changed, kw) in (
                (text, (; output = path)), (replace(text, "run_mode freq" => "run_mode single_point"), (;)),
                (replace(text, "method hf" => "method mp2"), (;)), (replace(text, "method hf" => "method hf\ndensity_fitting true"), (;)), (stalled, (;)),
            )
            write(path, changed)
            try
                Vb.freq_from_input(path; kw...)
            catch err
                err isa Union{ArgumentError, QuantumEngine.Errors.NotImplemented, QuantumEngine.Errors.OptimizationFailed} || rethrow()
            end
        end
    end
    return nothing
end

# The grids, the density evaluators and the cube files of `Analysis` in Float64 and Float32, with the
# errors.
function workload_analysis(io)
    An = QuantumEngine.Analysis
    DFTm = QuantumEngine.DFT
    SCFm = QuantumEngine.SCF
    for T in (Float64, Float32)
        mol = Molecule([Atom("H", T[0, 0, -0.7]), Atom("H", T[0, 0, 0.7])])
        bs = build_basis(mol, "sto-3g", T)
        o = SCFm.SCFOptions{T}(; max_iterations = 100)
        hf = SCFm.HartreeFock(SCFm.PackedJK())
        SCFm.atomic_densities(mol, bs)
        g = An.cube_grid(mol; resolution = T(2), margin = 6)
        An.cube_grid(mol; resolution = T(2))
        An.cube_grid(mol, (3, 3, 3))
        An.CubeGrid(T[0, 0, 0], T[1, 1, 1], (1, 2, 3))
        An.gridpoint(g, length(g))
        X = T[0.1 0.5; 0.2 0.0; 0.3 -0.4]
        nw = min(2, Threads.nthreads(:default))
        for ref in (SCFm.RestrictedReference(), SCFm.UnrestrictedReference(), SCFm.RestrictedOpenReference())
            scf = SCFm.run_scf(ref, mol, bs, hf; options = o)
            for points in (g, X)
                An.evaluate_density(scf, bs, points)
                An.evaluate_density(scf, bs, points; derivatives = 2, tau = true, nworkers = nw)
            end
            f = An.DensityAt(scf, bs)
            f(X)
            An.critical_points(scf, bs, mol; resolution = T(0.6), tol = 1.0e-5, nworkers = nw)
            cps = An.critical_points(f, mol; tol = 1.0e-5)
            An.critical_points(f, mol; seeds = [T[0, 0, 0.1], T[0, NaN, 0]], tol = 1.0e-5)
            An.bond_paths(cps, f, mol)
            An.poincare_hopf(cps)
            foreach(An.hydrogen_bond_energy, cps)
            fields = An.evaluate_density(scf, bs, g; derivatives = 2, tau = true)
            for method in (:near_grid, :grid_bader), n in (1, nw)
                p = An.basins(sum(fields.rho), g, mol; method, nworkers = n)
                An.basin_properties(fields, p, mol, bs)
                An.basin_properties(fields, p, mol, bs; raw = false, nworkers = n)
                An.delocalization_indices(scf, bs, p; raw = true, nworkers = n)
                An.delocalization_indices(scf, bs, p, T[1, 1]; raw = false, nworkers = n)
                An.basin_lagrangian(scf, bs, p; nworkers = n)
            end
            values = An.elf(fields)
            An.elf(fields; damping = 0.002)
            index = An.nci(fields, g; s_max = 50, classes = 0.001)
            An.nci(fields, g)
            mktempdir(dir -> An.write_nci_files(dir, index, mol))
            An.elf_basins(values isa Tuple ? values[1] : values, fields, g, mol, bs, zeros(T, 2); nworkers = nw)
            An.hirshfeld_charges(scf, bs, mol; grid = DFTm.AtomicGridSpec(10, 26), nworkers = nw)
            An.hirshfeld_charges(scf, bs, mol; grid = Dict(1 => DFTm.AtomicGridSpec(10, 26)))
            map_of_slopes = An.igmh(scf, bs, mol, g; nworkers = nw)
            An.igmh(scf, bs, mol, g, [[1], [2]])
            mktempdir(dir -> An.write_igmh_files(dir, map_of_slopes, mol))
            for partition in (:near_grid, :grid_bader)
                a = An.analyze_density(scf, bs, mol; resolution = T(0.6), partition, nworkers = nw)
                foreach(f -> f(io, a), (An.write_ext, An.write_int, An.write_sum, An.write_sumviz))
                foreach(format -> An.report(a; format), (:markdown, :csv, :json))
                mktempdir(dir -> (An.write_reports(joinpath(dir, "a"), a); An.write_reports(joinpath(dir, "b"), a; what = (:ext,))))
            end
            if ref isa SCFm.RestrictedReference
                S = QuantumEngine.Integrals.overlap(bs)
                An.condensed_fukui(scf, S, bs, mol)
                An.condensed_fukui(scf, S, bs, mol; scheme = :lowdin)
                dual = An.dual_descriptor(scf, bs, g; nworkers = nw)
                mktempdir(dir -> An.write_dual_files(dir, dual, mol))
            end
        end
        P = T[0.6 0.6; 0.6 0.6]
        b = DFTm.AOBatch{T}(bs.nao, 2; derivatives = 2)
        DFTm.evaluate_aos!(b, bs, X, 1:2, [1, 2])
        DFTm.density_hessian!(zeros(T, 6, 2), b, P)
        DFTm.density_fields!(zeros(T, 6, 2), b, P, false)
        ρ = An.evaluate_density((P,), bs, g).rho[1]
        p = An.basins(ρ, g, mol)
        fields = An.evaluate_density((P,), bs, g; derivatives = 2, tau = true)
        An.nci(An.evaluate_density(An.promolecular_density(mol, bs), bs, g; derivatives = 2), g)
        free = An.FreeAtoms(mol, bs)
        An.hirshfeld_weights!(zeros(T, 2, 2), free, X)
        An.hirshfeld_weights!(zeros(T, 2, 2), zeros(T, 3, 2, 2), free, X)
        An.hirshfeld_weights!(zeros(T, 2, 1), zeros(T, 3, 2, 1), free, T[99; 0; 0;;])
        An.grid_partition(-ρ, g, :near_grid; mask = ρ .>= T(1.0e-4))
        An.grid_partition(view(ρ, 1:length(g)), g, :grid_bader; mask = fill(true, length(g)))
        An.write_cube(io, mol, g, ρ)
        mktempdir() do dir
            path = joinpath(dir, "h2.cube")
            An.write_cube(path, mol, g, ρ; title = "H2", subtitle = "")
            An.read_cube(path)
        end
        An.read_cube(IOBuffer("a\nb\n-1 0 0 0\n1 1 0 0\n1 0 1 0\n1 0 0 1\n1 1 0 0 0\n1 1\n2.5\n"))
        hex = Molecule([Atom(k == 1 ? "N" : k == 2 ? "B" : "C", T[1.4 * cos(k * pi / 3), 1.4 * sin(k * pi / 3), 0] .* T(1.9)) for k in 1:6])
        cc = Molecule([Atom("C", T[1.4 * cos(k * pi / 3), 1.4 * sin(k * pi / 3), 0] .* T(1.9)) for k in 1:6])
        radii = zeros(T, 2)
        let li2 = Molecule([Atom("Li", T[0, 0, 0]), Atom("Li", T[0, 0, 5])])
            An.core_radii(li2, build_basis(li2, "sto-3g", T))
        end
        An.homa(hex)
        An.homa(cc)
        An.homa(cc; bonds = [(k, mod1(k + 1, 6)) for k in 1:6])
        An.homa(cc; bonds = [[1, 2], [2, 3]])
        whole = An.analyze_density(SCFm.run_scf(SCFm.RestrictedReference(), mol, bs, hf; options = o), bs, mol; resolution = T(0.6))
        for f in (
                () -> An.report(whole; format = :other), () -> An.write_reports("a", whole; what = (:other,)),
                () -> An.analyze_density(SCFm.run_scf(SCFm.RestrictedReference(), mol, bs, hf; options = o), bs, Molecule([Atom("H", T[0, 0, 0])]; multiplicity = 2)),
                () -> An.CubeGrid{T}(T[0, 0, 0], T[1, 0, 1], (1, 1, 1)), () -> An.gridpoint(g, 0),
                () -> An.cube_grid(mol; resolution = 0), () -> An.cube_grid(mol, (1, 1, 1)),
                () -> An.evaluate_density((P,), bs, g; memory_limit_bytes = 1), () -> An.evaluate_density((P,), bs, X; memory_limit_bytes = 1),
                () -> An.evaluate_density((P,), bs, g; memory_limit_bytes = 100), () -> An.evaluate_density((P, P, P), bs, g),
                () -> An.evaluate_density((zeros(T, 3, 3),), bs, X), () -> An.DensityAt((P,), bs)(zeros(T, 3, 300)),
                () -> DFTm.density_hessian!(zeros(T, 6, 1), b, P), () -> An.write_cube(io, mol, g, ρ[1:2]),
                () -> An.evaluate_density((P,), bs, T[0 NaN; 0 0; 0 0]), () -> An.evaluate_density((P,), bs, T[0 NaN; 0 0; 0 0]; nworkers = nw),
                () -> An.DensityAt((P,), bs)(T[Inf; 0; 0;;]), () -> An.read_cube(IOBuffer("a\nb\n-9223372036854775808 0 0 0\n")),
                () -> An.read_cube(IOBuffer("a\nb\n1 0 0 0\n-1 1 0 0\n")),
                () -> An.homa(Molecule([Atom("C", T[0, 0, 0]), Atom("C", T[NaN, 0, 0])])),
                () -> An.critical_points(An.DensityAt((P,), bs), mol; tol = 0), () -> An.critical_points(An.DensityAt((P,), bs), mol; seeds = [T[0, 0]]),
                () -> An.bond_paths(An.critical_points(An.DensityAt((P,), bs), mol; tol = 1.0e-5), An.DensityAt((P,), bs), mol; step = 0),
                () -> An.bond_paths(An.critical_points(An.DensityAt((P,), bs), mol; tol = 1.0e-5), An.DensityAt((P,), bs), mol; max_steps = -1),
                () -> An.bond_paths(An.critical_points(An.DensityAt((P,), bs), mol; tol = 1.0e-5), An.DensityAt((P,), bs), Molecule([Atom("H@", T[0, 0, 0])])),
                () -> An.critical_points(SCFm.run_scf(SCFm.RestrictedReference(), mol, bs, hf; options = o), bs, mol; memory_limit_bytes = 1),
                () -> An.grid_partition(ρ, g, :other; mask = trues(length(g))), () -> An.grid_partition(ρ, g, :near_grid; mask = trues(1)),
                () -> An.grid_partition(ρ .* T(NaN), g, :near_grid; mask = trues(length(g))), () -> An.basins(ρ[1:2], g, mol),
                () -> An.basins(ρ, g, Molecule([Atom("H@", T[0, 0, 0])])), () -> An.BasinPartition{T}(p.labels[1:1], g, :near_grid, 2),
                () -> An.basin_properties(fields, p, mol, bs; nworkers = 0), () -> An.elf_basins(ρ, fields, An.CubeGrid{T}(T[-1, -1, -1], T[1, 1, 1], g.n), mol, bs, radii),
                () -> An.basin_properties(fields, p, cc, bs), () -> An.basin_properties(An.evaluate_density((P,), bs, X; tau = true), p, mol, bs),
                () -> An.basin_properties(An.evaluate_density((P,), bs, g), p, mol, bs),
                () -> An.basin_properties(An.evaluate_density((P .* T(1.0e-3),), bs, g; tau = true), p, mol, bs),
                () -> An.delocalization_indices(SCFm.run_scf(SCFm.RestrictedReference(), mol, bs, hf; options = o), bs, p; raw = true, memory_limit_bytes = 1),
                () -> An.delocalization_indices(SCFm.run_scf(SCFm.RestrictedReference(), mol, bs, hf; options = o), bs, An.BasinPartition{T}(p.labels, g, :near_grid, 1)),
                () -> An.delocalization_indices(SCFm.run_scf(SCFm.RestrictedReference(), mol, bs, hf; options = o), bs, p),
                () -> An.delocalization_indices(SCFm.run_scf(SCFm.RestrictedReference(), mol, bs, hf; options = o), bs, p, T[1, 1]; raw = true),
                () -> An.delocalization_indices(SCFm.run_scf(SCFm.RestrictedReference(), mol, bs, hf; options = o), bs, p, T[1]),
                () -> An.delocalization_indices(SCFm.run_scf(SCFm.RestrictedReference(), mol, bs, hf; options = o), bs, p, T[9, 9]),
                () -> An.delocalization_indices(SCFm.run_scf(SCFm.RestrictedReference(), mol, bs, hf; options = SCFm.SCFOptions{T}(; smearing = :fermi_dirac, smearing_width = 0.2)), bs, p, T[1, 1]),
                () -> An.basin_lagrangian((P,), bs, p; memory_limit_bytes = 1), () -> An.basin_lagrangian((P, P, P), bs, p),
                () -> An.basin_lagrangian((P,), bs, An.BasinPartition{T}(p.labels, g, :near_grid, 1)),
                () -> An.nci(An.evaluate_density((P,), bs, g), g), () -> An.nci(fields, An.CubeGrid{T}(T[0, 0, 0], T[1, 1, 1], (1, 1, 1))),
                () -> An.nci(fields, g; rho_range = (1, 0)), () -> An.nci(fields, g; s_max = -1), () -> An.nci(fields, g; classes = -1),
                () -> An.nci(An.DensityFields{T, 1}(fields.rho, fields.grad, (fields.hess[1] .* T(NaN),), fields.tau), g),
                () -> An.elf(An.evaluate_density((P,), bs, g)), () -> An.elf(fields; damping = 0),
                () -> An.elf(An.DensityFields{T, 1}(fields.rho, fields.grad, fields.hess, (zero(ρ),))),
                () -> An.elf_basins(ρ[1:2], fields, g, mol, bs, radii), () -> An.elf_basins(ρ, An.evaluate_density((P,), bs, X), g, mol, bs, radii),
                () -> An.elf_basins(ρ, fields, g, mol, bs, radii; rho_floor = -1), () -> An.elf_basins(ρ, fields, g, mol, bs, radii[1:1]), () -> An.elf_basins(ρ, fields, g, Molecule([Atom("H", T[99, 0, 0])]), bs, radii[1:1]),
                () -> An.core_radii(Molecule([Atom("K", T[0, 0, 0])]), bs), () -> An.core_radii(Molecule([Atom("Li", T[0, 0, 0])]), bs),
                () -> An.dual_descriptor(SCFm.run_scf(SCFm.UnrestrictedReference(), mol, bs, hf; options = o), bs, g),
                () -> An.condensed_fukui(SCFm.run_scf(SCFm.RestrictedReference(), mol, bs, hf; options = o), zeros(T, 2, 2), bs, mol; scheme = :other),
                () -> An.FreeAtoms(mol, bs; derivatives = 2), () -> An.FreeAtoms(Molecule([Atom("H", T[0, 0, 0])]; multiplicity = 2), bs),
                () -> An.FreeAtoms(Molecule([Atom("H@", T[0, 0, 0]), Atom("H@", T[0, 0, 1])]), bs),
                () -> An.hirshfeld_weights!(zeros(T, 2, 1), free, X), () -> An.hirshfeld_weights!(zeros(T, 2, 2), zeros(T, 3, 2, 1), free, X),
                () -> An.hirshfeld_weights!(zeros(T, 2, 2), zeros(T, 3, 2, 2), An.FreeAtoms(mol, bs; derivatives = 0), X),
                () -> An.hirshfeld_weights!(zeros(T, 2, 300), free, zeros(T, 3, 300)),
                () -> An.igmh(SCFm.run_scf(SCFm.RestrictedReference(), mol, bs, hf; options = o), bs, mol, g, Vector{Int}[]),
                () -> An.igmh(SCFm.run_scf(SCFm.RestrictedReference(), mol, bs, hf; options = o), bs, mol, g, [[1], Int[]]),
                () -> An.igmh(SCFm.run_scf(SCFm.RestrictedReference(), mol, bs, hf; options = o), bs, mol, g, [[1, 1]]),
                () -> An.igmh(SCFm.run_scf(SCFm.RestrictedReference(), mol, bs, hf; options = o), bs, mol, g, [[3]]),
                () -> An.homa(cc; bonds = [(1, 7)]), () -> An.homa(cc; bonds = [(2, 2)]), () -> An.homa(cc; bonds = [(1, 2, 3)]),
                () -> An.homa(Molecule([Atom("C", T[0, 0, 0]), Atom("H@", T[1, 0, 0])]); bonds = [(1, 2)]),
            )
            try
                f()
            catch e
                e isa Union{ArgumentError, DimensionMismatch, InputError, QuantumEngine.NumericalError} || rethrow()
                showerror(io, e)
            end
        end
    end
    workload_analysis_input()
    return nothing
end

# The analysis of input files: closed and open shells, one with the cube file, and the refusals.
function workload_analysis_input()
    An = QuantumEngine.Analysis
    h2 = "basis sto-3g\ngeometry bohr\nH 0 0 -0.7\nH 0 0 0.7\nend\n"
    mktempdir() do dir
        path = joinpath(dir, "h2.inp")
        write(path, "multiplicity 1\nexport_cube true\nexport_molden true\ncheckpoint $(joinpath(dir, "a.qchk"))\nmethod rhf\ndispersion true\n" * h2)
        An.analysis_from_input(path; resolution = 0.6, what = (:qtaim,))
        An.analysis_from_input(path; what = (), output = joinpath(dir, "b.log"))
        write(path, "charge 1\nmultiplicity 2\nexport_molden true\nbader_method grid\nmethod uhf\n" * h2)
        An.analysis_from_input(path; resolution = 0.6)
        for memory_limit_bytes in (1, 639)
            try
                An.analysis_from_input(path; resolution = 5, memory_limit_bytes)
            catch e
                e isa ArgumentError || rethrow()
            end
        end
        for (method, line) in (("mp2", ""), ("rhf", "smearing 300\n"), ("rhf", "ecp def2\n"), ("rhf", "export_wfx true\n"), ("rhf", "nbo true\n"), ("rhf", "ts_trust_radius 0.3\n"), ("rhf", "pw_cutoff 20\n"))
            write(path, "multiplicity 1\nmethod $method\n" * line * h2)
            try
                An.analysis_from_input(path)
            catch e
                e isa Union{ArgumentError, QuantumEngine.Errors.NotImplemented} || rethrow()
            end
        end
    end
    return nothing
end

# The geometry runs of input files: a closed-shell optimization on the exact path (Hartree-Fock and a
# Kohn-Sham word, with a constraint and a Cartesian optimizer), an open-shell band, and the missing product.
function workload_geometry_input()
    Gm = QuantumEngine.Geometry
    mktempdir() do dir
        h2 = joinpath(dir, "h2.inp")
        for method in ("hf", "pbe\ndispersion true", "mp2", "b2plyp\ndispersion true")
            write(h2, "multiplicity 1\nfreeze_bond 0 1 1.5\ngeometry bohr\nH 0 0 -0.8\nH 0 0 0.8\nend\nbasis sto-3g\nmethod $method\n")
            Gm.optimize_from_input(h2; options = Gm.OptimizationOptions{Float64}(; max_steps = 2))
        end
        write(h2, "multiplicity 1\ngeometry bohr\nH 0 0 -0.8\nH 0 0 0.8\nend\nbasis sto-3g\nmethod hf\ndensity_fitting true\n")
        Gm.optimize_from_input(h2; output = joinpath(dir, "b.log"), optimizer = Gm.CartesianBFGS{Float64}(), options = Gm.OptimizationOptions{Float64}(; max_steps = 2))
        h3 = joinpath(dir, "h3.inp")
        write(
            h3, "multiplicity 2\nneb_images 3\ngeometry bohr\nH 0 0 0\nH 0 0 1.4\nH 0 0 5.4\nend\nproduct_geometry bohr\nH 0 0 0\nH 0 0 4.0\nH 0 0 5.4\nend\nbasis sto-3g\nmethod uhf\n",
        )
        Gm.neb_from_input(h3)
        # A search on an SCF evaluator of the input path, whose Hessian model is the Lindh model.
        let inp = QuantumEngine.Input.parse_input(h3).input
            Gm._with_input_evaluator(inp, 1, 512_000_000, Gm.NEB_NEWTON_BELOW) do make
                QuantumEngine.Geometry.saddle_point(make(), nothing, QuantumEngine.Input.molecule(inp); hessian = :model, options = QuantumEngine.Geometry.OptimizationOptions{Float64}(; max_steps = 2))
            end
        end
        h3s = "multiplicity 2\ngeometry bohr\nH 0 0 0\nH 0 0 1.73\nH 0 0 3.46\nend\nbasis sto-3g\nmethod uhf\n"
        # Without keywords: the sweep lists the signatures `(String)` and `(InputFile, String)` only when a call compiles them.
        write(h3, "run ts\nmax_iterations 20\nfreeze_atom 0\n" * h3s)
        QuantumEngine.Vibrations.ts_from_input(h3)
        write(h3, "run ts\nmax_iterations 20\n" * h3s)
        QuantumEngine.Vibrations.ts_from_input(h3; output = joinpath(dir, "ts.log"), hessian = :model, options = Gm.OptimizationOptions{Float64}(; max_steps = 2))
        write(h3, "run irc\nirc_points 2\n" * h3s)
        QuantumEngine.Vibrations.irc_from_input(h3)
        for method in ("hf", "pbe")
            write(h2, "run md\nmax_steps 3\ngeometry bohr\nH 0 0 -0.8\nH 0 0 0.8\nend\nbasis sto-3g\nmethod $method\n")
            QuantumEngine.Dynamics.md_from_input(h2)
            QuantumEngine.Dynamics.md_from_input(h2; output = joinpath(dir, "md.log"))
        end
        write(h2, "run md\nmax_steps 3\ngeometry bohr\nH 0 0 -0.8\nH 0 0 0.8\nend\nbasis sto-3g\nmethod b2plyp\n")
        try
            QuantumEngine.Dynamics.md_from_input(h2)
        catch e
            e isa NotImplemented || rethrow()
        end
        write(h2, "multiplicity 1\ngeometry bohr\nH 0 0 -0.8\nH 0 0 0.8\nend\nbasis sto-3g\nmethod hf\n")
        try
            Gm.neb_from_input(h2)
        catch err
            err isa ArgumentError || rethrow()
        end
    end
    return nothing
end

# Molecular dynamics: the PureAtomistic system and potential of a molecule in Float64 and Float32, with
# their errors, and two steps on a Hartree-Fock evaluator.
function workload_dynamics(io)
    Dy = QuantumEngine.Dynamics
    PA = Dy.PureAtomistic
    Gr = QuantumEngine.Gradients
    S = QuantumEngine.SCF
    for T in (Float64, Float32)
        mol = Molecule([Atom("H", T[0, 0, -0.7]), Atom("H", T[0, 0, 0.7])])
        ev = Gr.Evaluator(S.HartreeFock(S.PackedJK()), "sto-3g"; scf_options = S.SCFOptions{T}())
        p = Dy.EvaluatorPotential(ev, mol)
        PA.cutoff(p)
        sys = Dy.molecule_system(mol)
        sim = PA.Simulation(sys, p, PA.VelocityVerlet(0.5); rng = Xoshiro(1))
        PA.run!(sim, 2)
        ghost = Molecule([Atom("H", T[0, 0, 0]), Atom("H@", T[0, 0, 1.4])])
        for f in (
                () -> Dy.EvaluatorPotential(ev, ghost),
                () -> Dy.molecule_system(ghost; masses = T[1, 1]),
                () -> Dy.molecule_system(mol; masses = T[1]),
                () -> PA.energy_forces!(p, zeros(T, 3, 3), sys.cell),
            )
            try
                f()
            catch err
                err isa Union{ArgumentError, DimensionMismatch} || rethrow()
                showerror(io, err)
            end
        end
        for thermostat in (:nve, :nhc, :csvr, :berendsen)
            Dy.run_md(ev, mol; options = Dy.MDOptions(; nsteps = 2, thermostat))
        end
        still = zeros(T, 3, 2)
        mktempdir() do dir
            Dy.run_md(ev, mol; options = Dy.MDOptions(; nsteps = 1, thermostat = :nve, trajectory_path = joinpath(dir, "a.xyz")), velocities = still)
        end
        for f in (
                () -> Dy.run_md(ev, ghost),
                () -> Dy.run_md(m -> error("no energy"), mol; options = Dy.MDOptions(; nsteps = 1)),
                () -> Dy.run_md(ev, mol; velocities = still .+ 1),
                () -> Dy.run_md(ev, mol; velocities = zeros(T, 3, 3)),
                () -> Dy.MDOptions(; thermostat = :nose_hoover),
                () -> Dy.MDOptions(; thermostat = :none),
                () -> Dy.MDOptions(; dt_fs = 0),
            )
            try
                f()
            catch err
                err isa Union{ArgumentError, DimensionMismatch, Dy.MDStepError, NotImplemented} || rethrow()
                showerror(io, err)
            end
        end
    end
    return nothing
end

# The response of a solvated run on the density-fitted paths, and the solvated Hessian of H2 and H3, Hartree–Fock and LDA,
# with the point integrals in core and not. Called as `solvation_derivatives_run` is.
function solvated_response_run(::Type{T}) where {T}
    S = QuantumEngine.SCF
    Sol = QuantumEngine.Solvation
    hf = S.HartreeFock(S.PackedJK())
    lda = S.KohnSham(QuantumEngine.DFT.resolve_functional(Val(:lda), T), S.PackedJK(); grid = QuantumEngine.DFT.grid_level_spec(1))
    h2 = Molecule([Atom("H", [0, 0, 0]), Atom("H", [0, 0, 1.4])])
    h2p = Molecule(h2.atoms; charge = 1, multiplicity = 2)
    h3 = Molecule([Atom("H", [0, 0, z]) for z in (0, 2.7, 5.4)]; multiplicity = 2)
    bs = QuantumEngine.build_basis(h2, "sto-3g", T)
    solvent = S.SolvationOptions(; model = :cpcm, cavity = Sol.CavityOptions(; order = 110, switching = :iswig))
    for path in (S.RIJ(bs), S.RIK(bs), S.RIJK(bs)), (ref, m) in ((S.RestrictedReference(), h2), (S.UnrestrictedReference(), h2p))
        st = S.SCFState(ref, m, bs, S.WithSolvation(S.HartreeFock(path), solvent); options = S.SCFOptions{T}())
        r = S.resume_scf(st)
        rws = S.ResponseWorkspace(r, st.builder; nrhs = 1, memory_limit_bytes = 10^7)
        A = ntuple(_ -> ones(T, 2, 2, 1), length(r.density))
        S.response_apply!(map(zero, A), rws, A)
        close(rws)
        close(st)
    end
    smd = S.SolvationOptions(; model = :smd, cavity = Sol.CavityOptions(; order = 50, switching = :iswig))
    for (memory_limit_bytes, o) in ((10^7, solvent), (4000, solvent), (10^7, smd)), m in (h2, h3), inner in (hf, lda)
        ev = QuantumEngine.Gradients.Evaluator(S.WithSolvation(inner, o), "sto-3g"; scf_options = S.SCFOptions{T}(; max_iterations = 200), memory_limit_bytes)
        QuantumEngine.Vibrations.hessian(ev, m; response_tol = T === Float64 ? 1.0e-8 : 1.0e-4)
    end
    return nothing
end

# The solvated Fock builders and runs, restricted and unrestricted, hard and smooth, with the integrals in
# core and not, serial and threaded, on matrices and views, and the inert model, in Float64 and Float32.
function workload_solvated_scf()
    S = QuantumEngine.SCF
    Sol = QuantumEngine.Solvation
    hf = S.HartreeFock(S.PackedJK())
    for T in (Float64, Float32)
        mol = Molecule([Atom("H", T[0, 0, 0]), Atom("H", T[0, 0, 1.4])])
        # A threaded one-electron workspace takes a molecule in Float64.
        mol64 = Molecule([Atom(a.symbol, Float64.(a.position)) for a in mol.atoms])
        bs = QuantumEngine.build_basis(mol, "sto-3g", T)
        Base.invokelatest(solvated_response_run, T)
        SH = (QuantumEngine.Integrals.overlap(bs), QuantumEngine.Integrals.core_hamiltonian(bs, mol))
        for switching in (:none, :iswig), (ref, N) in ((S.RestrictedReference(), 1), (S.UnrestrictedReference(), 2))
            o = S.SolvationOptions(; model = :cpcm, cavity = Sol.CavityOptions(; order = 26, switching))
            if N == 2
                # Newton steps from the first iteration on, with the response integrals in core and not.
                h3 = Molecule([Atom("H", T[0, 0, 0]), Atom("H", T[0, 0, 1.4]), Atom("H", T[0, 0, 3.2])]; multiplicity = 2)
                b3 = QuantumEngine.build_basis(h3, "sto-3g", T)
                for r in (ref, S.RestrictedOpenReference()), memory_limit_bytes in (10^8, 1000)
                    options = S.SCFOptions{T}(; max_iterations = 50, newton_below = 10, memory_limit_bytes)
                    S.run_scf(r, h3, b3, S.WithSolvation(hf, o); options)
                end
            end
            for m in (S.WithSolvation(hf, o), S.WithSolvation(hf, S.SolvationOptions()), S.WithField(S.WithSolvation(hf, o), SVector(0.0, 0.0, 0.1)))
                S.run_scf(ref, mol, bs, m; options = S.SCFOptions{T}(; max_iterations = 30))
                m isa S.WithField || QuantumEngine.Gradients.Evaluator(m, "sto-3g"; scf_options = S.SCFOptions{T}(; max_iterations = 30), nworkers = 2)(mol64)
                for (nworkers, memory_limit_bytes) in ((1, 10^6), (2, 10^6), (2, 500))
                    m isa S.WithField && continue
                    close(QuantumEngine.Gradients._gradient_builder(m, ref, bs, mol, zeros(T, 2, 2), nworkers, memory_limit_bytes, 1))
                    b = S.fock_builder(m, ref, bs, mol, SH...; nworkers, memory_limit_bytes)
                    P, C, occ = ntuple(_ -> ones(T, 2, 2) / 4, N), ntuple(_ -> ones(T, 2, 2), N), ntuple(_ -> ones(T, 2), N)
                    F = ntuple(_ -> zeros(T, 2, 2), N)
                    S.fock!(F, b, P, C, occ)
                    v(A) = view(A, axes(A)...)
                    S.fock!(map(v, F), b, map(v, P), map(v, C), map(v, occ))
                    S.exact_exchange(b)
                    QuantumEngine.Integrals.park!(b)
                    QuantumEngine.Integrals.unpark!(b)
                    close(b)
                end
            end
        end
    end
    return nothing
end

# The potential of a density at points and its adjoint, field and gradient, in core and not, serial and
# threaded, on arrays and views, with s to d shells, in Float64 and Float32.
function workload_potential()
    I = QuantumEngine.Integrals
    for T in (Float64, Float32)
        mol = Molecule([Atom("O", T[0, 0, 0]), Atom("H", T[0, 0, 1.8])])
        bs = QuantumEngine.build_basis(mol, "6-31g*", T)
        X, P = T[0 1 2; 3 0 1; 1 1 4], zeros(T, bs.nao, bs.nao)
        for memory_limit_bytes in (10^6, 0), nworkers in (1, 2)
            ws = I.PotentialWorkspace(bs, 3; nworkers, memory_limit_bytes)
            for a in (identity, A -> view(A, axes(A)...))
                v = I.potential!(a(zeros(T, 3)), bs, a(P), a(X), ws)
                I.potential_fock!(a(zeros(T, bs.nao, bs.nao)), bs, v, a(X), ws)
                I.field!(a(zeros(T, 3, 3)), bs, a(P), a(X), ws)
                I.potential_gradient!(a(zeros(T, 2, 3)), bs, a(P), v, a(X), ws)
            end
            close(ws)
        end
    end
    return nothing
end

# The derivatives of the solvent's terms on the water of `workload_solvation`. A function of its own, so that each call
# compiles for concrete argument types.
function solvation_derivatives_run(::Type{T}, pcm, bs, ws) where {T}
    Sol = QuantumEngine.Solvation
    mol = Molecule([Atom("O", [0, 0, 0]), Atom("H", [0, 0, 1.8]), Atom("H@", [0, 1.8, 0])])
    P = ones(T, bs.nao, bs.nao)
    sd = Sol.SolvationDerivatives(pcm, bs, P, mol, ws; nworkers = 2)
    for H in (zeros(T, 9, 9), view(zeros(T, 9, 9), :, :))
        Sol.solvation_hessian!(H, sd, bs, P)
    end
    close(sd)
    F = zeros(T, bs.nao, bs.nao, 9)
    Sol.solvation_fock_derivative!(F, sd, bs)
    Sol.solvation_fock_derivative!(view(F, :, :, 1:2), sd, bs; coords = 4:5)
    return nothing
end

# The SMD surface term and its derivatives on a cluster of the elements of the model, with a ghost.
function smd_run(::Type{T}) where {T}
    Sol = QuantumEngine.Solvation
    solvents = QuantumEngine.Input.solvent_table()
    symbols = ("N", "C", "C", "O", "O", "P", "H", "H", "Cl", "F", "H@")
    mol = Molecule([Atom(s, T[1.9 * (k % 3), 1.8 * (k % 4), 0.7 * k]) for (k, s) in enumerate(symbols)])
    n = length(symbols)
    for name in ("water", "ethanol")
        Sol.smd_radii(mol, solvents[name])
        Sol.smd_has_radius(4)
        Sol.smd_surface_tensions(mol, solvents[name])
        t = Sol.smd_surface_term(mol, solvents[name])
        for a in (identity, A -> view(A, axes(A)...))
            Sol.smd_surface_gradient!(a(zeros(T, n, 3)), t)
            Sol.smd_surface_hessian!(a(zeros(T, 3n, 3n)), t)
        end
    end
    return nothing
end

# The cavities and surface charges of `Solvation`, hard and smooth, with each choice of radii, on a
# vector and a view of the potential, serial and threaded, in Float64 and Float32.
function workload_solvation()
    Sol = QuantumEngine.Solvation
    for T in (Float64, Float32)
        Base.invokelatest(smd_run, T)
        mol = Molecule([Atom("O", T[0, 0, 0]), Atom("H", T[0, 0, 1.8]), Atom("H@", T[0, 1.8, 0])])
        for switching in (:none, :iswig), radii in (:bondi, :sas, :smd, T[3, 2, 2])
            cavity = Sol.build_cavity(mol, Sol.CavityOptions(; radii, order = 6, switching))
            pcm = Sol.CPCM(cavity, 80; nworkers = 2)
            V = ones(T, length(pcm.q))
            Sol.solve_charges!(pcm, V)
            Sol.solve_charges!(pcm, view(V, :))
            areas = Sol.surface_areas(mol, T[3, 2, 2], 6; switching)
            aws = Sol.AreaWorkspace(6, 3, T)
            Sol.surface_area_gradient!(zeros(T, 3, 3), areas, mol, T[3, 2, 2], aws)
            Sol.surface_area_gradient!(view(zeros(T, 3, 3), :, :), view(areas, :), mol, view(T[3, 2, 2], :), aws)
            Sol.surface_area_hessian!(zeros(T, 9, 9), areas, mol, T[3, 2, 2], aws)
            Sol.surface_area_hessian!(view(zeros(T, 9, 9), :, :), view(areas, :), mol, view(T[3, 2, 2], :), aws)
            bs = QuantumEngine.build_basis(mol, "sto-3g", T)
            ws = Sol.solvation_workspace(pcm, bs; memory_limit_bytes = 0)
            Base.invokelatest(solvation_derivatives_run, T, pcm, bs, ws)
            for a in (identity, A -> view(A, axes(A)...))
                P, F = a(ones(T, bs.nao, bs.nao)), a(zeros(T, bs.nao, bs.nao))
                Sol.solvation_fock!(F, pcm, bs, P, mol, ws)
                for in_core in (0, 10^7)
                    stacks = Sol.solvation_workspace(pcm, bs; memory_limit_bytes = in_core, nblock = 2)
                    Sol.solvation_response!(zeros(T, bs.nao, bs.nao, 3), pcm, bs, ones(T, bs.nao, bs.nao, 3), stacks, zeros(T, length(pcm.q), 3))
                end
                Sol.solvation_gradient!(a(zeros(T, 3, 3)), pcm, bs, P, mol, ws)
            end
        end
        Sol.build_cavity(mol, Sol.CavityOptions(; scale = 1.1, order = 6), T === Float64 ? Float32 : Float64)
    end
    return nothing
end

# The excited states, the polarizability and `⟨S²⟩` of `Response` in `T`: Hartree–Fock on an exact and a fitted path and a
# hybrid functional, restricted (`h2`) and unrestricted (its triplet), by each method and solver, and the errors.
function response_states_run(::Type{T}, h2, triplet) where {T}
    Re, SCFm, DFTm = QuantumEngine.Response, QuantumEngine.SCF, QuantumEngine.DFT
    lg = QuantumEngine.IO.Logger(devnull, devnull)
    R, U = SCFm.RestrictedReference(), SCFm.UnrestrictedReference()
    bs = build_basis(h2, "6-31g", T)
    aux = build_basis(h2, "oracle-def2-svp-jkfit", T; paths = [joinpath(pkgdir(QuantumEngine), "test", "oracle", "basis")])
    pbe0 = SCFm.KohnSham(DFTm.resolve_functional(Val(:pbe0), T), SCFm.PackedJK(); grid = DFTm.grid_level_spec(0))
    for m in (SCFm.HartreeFock(SCFm.PackedJK()), SCFm.HartreeFock(SCFm.DirectJK()), SCFm.HartreeFock(SCFm.RIJK(aux)), pbe0), (ref, mol) in ((R, h2), (U, triplet))
        st = SCFm.SCFState(ref, mol, bs, m; options = SCFm.SCFOptions{T}())
        r = SCFm.resume_scf(st; logger = lg, cancel = Threads.Atomic{Bool}(false))
        b = st.builder
        for method in (ref === R ? (:tda, :rpa) : (:tda, :rpa, :spin_flip)), solver in (:davidson, :dense), triplets in (ref === R ? (false, true) : (false,))
            e = Re.tddft(r, b, mol, bs; options = Re.TDOptions{T}(; nstates = 2, method, solver, triplets), logger = lg)
            method === :spin_flip && Re.spin_square(e[1], r, QuantumEngine.Integrals.overlap(bs))
        end
        Re.polarizability(r, b, mol, bs)
        # The stability of a Kohn–Sham result; `stability_run` covers Hartree–Fock.
        m === pbe0 && SCFm.stability(r, mol, bs, m; nroots = 1)
        for f in (
                () -> Re.tddft(r, b, mol, bs; options = Re.TDOptions{T}(; method = :spin_flip, triplets = true, solver = :dense), memory_limit_bytes = 8),
                () -> Re.tddft(r, b, mol, bs; options = Re.TDOptions{T}(; triplets = true, solver = :dense), memory_limit_bytes = 8),
                () -> Re.tddft(r, b, mol, bs; options = Re.TDOptions{T}(; max_iter = 1, nstates = 1, tol = eps(T)^2)),
                () -> Re.ResponseOperator(r, b, mol, bs; nmax = 0),
            )
            try
                f()
            catch e
                e isa Union{ArgumentError, DimensionMismatch, NumericalError} || rethrow()
            end
        end
        close(st)
    end
    far = Molecule([Atom("H", T[0, 0, -3]), Atom("H", T[0, 0, 3])])
    SCFm.run_scf_follow(far, build_basis(far, "sto-3g", T), pbe0; logger = lg)
    SCFm.run_scf(U, h2, bs, pbe0; stability = :check, logger = lg)
    # A space larger than the seeds, a restart, and an unstable reference.
    water = Molecule([Atom("O", T[0, 0, 0.2217]), Atom("H", T[0, 1.4309, -0.8867]), Atom("H", T[0, -1.4309, -0.8867])])
    bw, bf = build_basis(water, "sto-3g", T), build_basis(far, "sto-3g", T)
    for (mol, b) in ((water, bw), (far, bf))
        st = SCFm.SCFState(R, mol, b, SCFm.HartreeFock(SCFm.PackedJK()); options = SCFm.SCFOptions{T}())
        r = SCFm.resume_scf(st; logger = lg, cancel = Threads.Atomic{Bool}(false))
        for solver in (:auto, :davidson, :dense)
            try
                Re.tddft(r, st.builder, mol, b; options = Re.TDOptions{T}(; nstates = 1, method = :rpa, triplets = true, solver))
            catch e
                e isa NumericalError || rethrow()
            end
        end
        mol === water || continue
        op = Re.ResponseOperator(r, st.builder, mol, b; nmax = 4)
        Re._paired_davidson(op, 1, sqrt(eps(T)), 200, 6)
        close(op)
    end
    ev = QuantumEngine.Gradients.Evaluator(SCFm.HartreeFock(SCFm.PackedJK()), "sto-3g"; scf_options = SCFm.SCFOptions{T}())
    Re.polarizability(ev, h2)
    Re.polarizability(ev, triplet)
    return nothing
end

# The polarizability derivatives and Raman activities of closed and open shells on both exact paths, and their refusals.
function raman_run(::Type{T}, h2, triplet) where {T}
    Re, SCFm, G = QuantumEngine.Response, QuantumEngine.SCF, QuantumEngine.Gradients
    ev(m; kw...) = G.Evaluator(m, "sto-3g"; scf_options = SCFm.SCFOptions{T}(), kw...)
    for path in (SCFm.PackedJK(), SCFm.DirectJK())
        e = ev(SCFm.HartreeFock(path))
        dα = Re.polarizability_gradient(e, h2)
        Re.polarizability_gradient(e, triplet)
        Re.raman_activities(dα, QuantumEngine.Vibrations.analyze(QuantumEngine.Vibrations.hessian(e, h2), h2))
    end
    for xc in (:pbe0, :tpss), mol in (h2, triplet)
        Re.polarizability_gradient(ev(SCFm.KohnSham(QuantumEngine.DFT.resolve_functional(Val(xc), T), SCFm.PackedJK())), mol)
    end
    for path in (SCFm.RIJ, SCFm.RIK, SCFm.RIJK), mol in (h2, triplet)
        Re.polarizability_gradient(ev(SCFm.HartreeFock(path(build_basis(h2, "sto-3g", T)))), mol)
        Re.polarizability_gradient(ev(SCFm.KohnSham(QuantumEngine.DFT.resolve_functional(Val(:pbe0), T), path(build_basis(h2, "sto-3g", T)))), mol)
    end
    va = QuantumEngine.Vibrations.VibrationalAnalysis{T}(T[4000], fill(T(1 / sqrt(2)), 6, 1), T[1], T[1, 1], true, zeros(T, 5), Symmetric(zeros(T, 6, 6)))
    for f in (
            () -> Re.raman_activities(zeros(T, 3, 3, 3), va),
            () -> Re.polarizability_gradient(ev(SCFm.KohnSham(QuantumEngine.DFT.resolve_functional(Val(:b2plyp), T), SCFm.PackedJK())), h2),
            () -> Re.polarizability_gradient(ev(SCFm.HartreeFock(SCFm.PackedJK()); memory_limit_bytes = 1000), h2),
        )
        try
            f()
        catch err
            err isa Union{ArgumentError, DimensionMismatch, QuantumEngine.Errors.NotImplemented} || rethrow()
        end
    end
    return nothing
end

# The excited-state analysis of `Response` in both precisions: natural transition orbitals of restricted,
# unrestricted, spin-flip and full-response amplitudes made by hand, the spectra and their text.
function workload_response(io)
    Re, SCFm = QuantumEngine.Response, QuantumEngine.SCF
    for T in (Float64, Float32)
        h2 = Molecule([Atom("H", T[0, 0, -0.7]), Atom("H", T[0, 0, 0.7])])
        triplet = Molecule(h2.atoms; multiplicity = 3)
        bs = build_basis(h2, "sto-3g", T)
        o, m = SCFm.SCFOptions{T}(), SCFm.HartreeFock(SCFm.PackedJK())
        r = SCFm.run_scf(SCFm.RestrictedReference(), h2, bs, m; options = o)
        u = SCFm.run_scf(SCFm.UnrestrictedReference(), h2, bs, m; options = o)
        t = SCFm.run_scf(SCFm.UnrestrictedReference(), triplet, bs, m; options = o)
        state(X, Y, spin) = Re.Excitation{T, length(X)}(T(0.5), X, Y, T(0.1), T(0.01), zero(SVector{3, T}), spin)
        x = fill(T(-1), 1, 1)
        s = state((x,), nothing, :singlet)
        rpa = state((x,), (x / 10,), :singlet)
        pair = state((x / 2, x / 2), nothing, :unrestricted)
        flip = state((T[0.6 0.8; -0.8 0.6], zeros(T, 0, 0)), nothing, :spin_flip)
        for (e, scf) in ((s, r), (rpa, r), (pair, u), (flip, t))
            Re.nto(e, scf, bs, h2)
        end
        response_states_run(T, h2, triplet)
        raman_run(T, h2, triplet)
        for broadening in (:gaussian, :lorentzian)
            Re.uv_spectrum([s], T[80, 90]; broadening)
            Re.ecd_spectrum([s], T[80, 90]; broadening, width = 10)
        end
        lines = Re.koopmans_pes(r)
        Re.koopmans_pes(u)
        curve = Re.broaden(map(first, lines), map(last, lines), T[10, 20]; width = 0.2)
        Re.write_spectrum_csv(io, "Binding_Energy_eV", "Intensity", T[10, 20], curve)
        Re.TDOptions{T}(; nstates = 3, method = :rpa)
        for f in (
                () -> Re.TDOptions{T}(; nstates = 0), () -> Re.TDOptions{T}(; method = :cis), () -> Re.TDOptions{T}(; tol = 0),
                () -> Re.TDOptions{T}(; max_iter = 0), () -> Re.TDOptions{T}(; solver = :qr), () -> Re.nto(pair, r, bs, h2),
                () -> Re.nto(state((zeros(T, 2, 2),), nothing, :singlet), r, bs, h2),
                () -> Re.nto(state((zeros(T, 1, 1),), nothing, :singlet), r, bs, h2),
                () -> Re.broaden(T[1], T[1], T[1]; broadening = :box, width = 1), () -> Re.broaden(T[1], T[1], T[1]; width = 0),
                () -> Re.broaden(T[1], T[1, 2], T[1]; width = 1), () -> Re.write_spectrum_csv(io, "x", "y", T[1], T[1, 2]),
            )
            try
                f()
            catch e
                e isa Union{ArgumentError, DimensionMismatch} || rethrow()
            end
        end
    end
    return nothing
end

# An energy and gradient of springs between consecutive atoms, as a layer of the ONIOM evaluator.
struct EmbeddingSprings{T}
    k::T
end
function (m::EmbeddingSprings{T})(mol) where {T}
    G = zeros(T, 3, length(mol.atoms))
    E = zero(T)
    for i in 2:length(mol.atoms)
        d = mol.atoms[i].position - mol.atoms[i - 1].position
        E += m.k * sum(abs2, d) / 2
        for c in 1:3
            G[c, i] += m.k * d[c]
            G[c, i - 1] -= m.k * d[c]
        end
    end
    return E, G
end

# The ONIOM evaluator over model layers and over Hartree-Fock, its partition with cut bonds, and the errors.
function workload_oniom(io, ::Type{T}) where {T}
    Em, G = QuantumEngine.Embedding, QuantumEngine.Gradients
    lg = QuantumEngine.IO.Logger(io, devnull)
    chain = Molecule([Atom(s, T[2.7i, 0.3 * isodd(i), 0]) for (i, s) in enumerate(("C", "C", "O", "C"))])
    p = Em.ONIOMPartition(chain, [2]; logger = lg)
    Em.ONIOMPartition(chain, 2:3)
    ev = Em.ONIOMEvaluator(EmbeddingSprings{T}(0.3), EmbeddingSprings{T}(0.2), EmbeddingSprings{T}(0.2), p)
    ev(chain)
    Em.oniom_gradient!(zeros(T, 3, 4), p, zeros(T, 3, 3), zeros(T, 3, 3))
    pair = Molecule([Atom("H", T[x, 0, z]) for x in (0, 5) for z in (-0.7, 0.7)])
    layer() = G.Evaluator(QuantumEngine.SCF.HartreeFock(QuantumEngine.SCF.PackedJK()), "sto-3g"; scf_options = QuantumEngine.SCF.SCFOptions{T}())
    Em.ONIOMEvaluator(layer(), layer(), layer(), Em.ONIOMPartition(pair, [1, 2]))(pair)
    failing(mol) = mol.multiplicity == 1 ? throw(QuantumEngine.SCFNotConverged("no")) : (zero(T), zeros(T, 3, length(mol.atoms)))
    for f in (
            () -> Em.ONIOMPartition(chain, Int[]), () -> Em.ONIOMPartition(chain, [9]), () -> Em.ONIOMPartition(chain, [1, 1]),
            () -> Em.ONIOMPartition(chain, [1]), () -> ev(pair), () -> Em.oniom_gradient!(zeros(T, 3, 3), p, zeros(T, 3, 3), zeros(T, 3, 3)),
            () -> Em.oniom_gradient!(zeros(T, 3, 4), p, zeros(T, 3, 2), zeros(T, 3, 3)), () -> Em.ONIOMEvaluator(failing, failing, failing, p)(chain),
        )
        try
            f()
        catch err
            err isa Union{ArgumentError, DimensionMismatch, QuantumEngine.SCFNotConverged} || rethrow()
            showerror(io, err)
        end
    end
    return nothing
end

# The counterpoise and ONIOM runs of input files, an MP2 layer, and the refusals.
function workload_embedding_input(io)
    Em = QuantumEngine.Embedding
    pair = "basis sto-3g\ngeometry bohr\nH 0 0 -0.7\nH 0 0 0.7\nH 5 0 -0.7\nH 5 0 0.7\nend\n"
    chain = "basis sto-3g\ngeometry angstrom\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\nend\n"
    layers(high, atoms) = "oniom\nhigh $high\nlow hf\nmodel_atoms $atoms\nend\n"
    mktempdir() do dir
        path = joinpath(dir, "a.inp")
        run(f, text; kw...) = (write(path, text); f(path; kw...))
        run(Em.bsse_from_input, "run_mode bsse\nmethod hf\nfragments 0,1;2,3\n" * pair)
        run(Em.bsse_from_input, "run_mode bsse\nmethod uhf\nfragments 0,1;2,3\nfragment_charges 1 -1\nfragment_multiplicities 2 2\n" * pair; output = joinpath(dir, "b.log"))
        run(Em.oniom_from_input, pair * layers("pbe", "0 1"))
        run(Em.oniom_from_input, pair * layers("hf", "0 1"); output = joinpath(dir, "b.log"))
        run(Em.oniom_optimize_from_input, "run_mode opt\n" * chain * layers("mp2", "0 1"))
        run(Em.oniom_optimize_from_input, "run_mode opt\n" * chain * layers("pbe", "0 1"); output = joinpath(dir, "c.log"))
        for (f, text) in (
                (Em.bsse_from_input, pair), (Em.bsse_from_input, "run_mode bsse\n" * pair), (Em.oniom_from_input, pair),
                (Em.oniom_optimize_from_input, pair * layers("hf", "0 1")), (Em.oniom_from_input, "solvation pcm\n" * pair * layers("hf", "0 1")),
                (Em.bsse_from_input, "run_mode bsse\nfragments 0,1;2,3\nfragment_charges 1\n" * pair),
                (QuantumEngine.Input.parse_input, "fragments 0,1;2,3\nfragment_multiplicities 1 1 1\n" * pair),
            )
            try
                run(f, text)
            catch err
                err isa Union{ArgumentError, NotImplemented, QuantumEngine.InputError} || rethrow()
                showerror(io, err)
            end
        end
        QuantumEngine.Input.parse_dict(
            Dict{String, Any}(
                "basis" => "sto-3g", "geometry" => [Dict{String, Any}("symbol" => "H", "position" => [0.0, 0.0, z]) for z in (0.0, 2.0)],
                "fragments" => [[0], [1]], "fragment_charges" => [0, 0], "fragment_multiplicities" => [2, 2], "multiplicity" => 1,
            )
        )
    end
    return nothing
end

# The counterpoise energies of a pair of hydrogen molecules with charges and a guess per atom, and the errors.
function workload_embedding(io)
    Em, In = QuantumEngine.Embedding, QuantumEngine.Input
    workload_oniom(io, Float64)
    workload_oniom(io, Float32)
    workload_embedding_input(io)
    atoms = [Atom("H", [x, 0.0, z]) for x in (0.0, 4.0) for z in (-0.7, 0.7)]
    inp = In.InputFile(;
        atoms, basis = "sto-3g", point_charges = [PointCharge(0.5, SVector(0.0, 3.0, 1.0))], guess = :sad, guess_charges = zeros(Int, 4), guess_spins = zeros(Int, 4),
    )
    Em.counterpoise(inp, [[1, 2], [3, 4]])
    Em.counterpoise(inp, [Em.Fragment([1, 2], 0, 1), Em.Fragment([3, 4], 0, 1)]; logger = QuantumEngine.IO.Logger(io, devnull), nworkers = 1, memory_limit_bytes = 10^8)
    checkpoint = In.modified(d -> (d.load_checkpoint = true; nothing), inp)
    ion = In.modified(d -> (d.charge = 1; d.multiplicity = 2; nothing), inp)
    for (i, fragments) in (
            (inp, [[1, 2]]), (inp, [[1, 2], [2, 3]]), (inp, [[1, 2], [3]]), (inp, [[1, 2, 3, 4], Int[]]), (inp, [[1, 2], [3, 9]]),
            (inp, [Int[1, 2, 3], Int[4]]), (checkpoint, [[1, 2], [3, 4]]), (ion, [[1, 2], [3, 4]]),
        )
        try
            Em.counterpoise(i, fragments)
        catch err
            err isa ArgumentError || rethrow()
            showerror(io, err)
        end
    end
    try
        Em.counterpoise(inp, [Em.Fragment([1, 2], 1, 2), Em.Fragment([3, 4], 0, 1)])
    catch err
        err isa ArgumentError || rethrow()
        showerror(io, err)
    end
    return nothing
end

# The excited states of an input file, singlets with triplets and spin flip, its tables, and its refusals.
function workload_response_input()
    Re = QuantumEngine.Response
    mktempdir() do dir
        path = joinpath(dir, "h2.inp")
        text = "run tddft\nnum_tddft_states 1\ntddft_triplets true\ngeometry bohr\nH 0 0 -0.7\nH 0 0 0.7\nend\nbasis sto-3g\nmethod hf\n"
        write(path, text)
        Re.tddft_from_input(path)
        Re.tddft_from_input(path; output = joinpath(dir, "b.log"), nworkers = 2)
        for (from, to) in (("tddft_triplets true", "tddft_method spin_flip\nmultiplicity 3"), ("tddft_triplets true", "multiplicity 3"), ("tddft_triplets true", "tddft_method rpa"))
            write(path, replace(text, from => to))
            Re.tddft_from_input(path)
        end
        for (from, to) in (
                ("run tddft", "run tddft\ntddft_method spin_flip"), ("run tddft", "run freq"), ("run tddft", "run tddft\ncompute_soc true"),
                ("method hf", "method pbe"), ("method hf", "method b2plyp"), ("method hf", "method mp2"), ("method hf", "method uhf"), ("num_tddft_states 1", "num_tddft_states 0"),
                ("tddft_triplets true", "tddft_triplets true\ntddft_method spin_flip\nmultiplicity 3"),
            )
            write(path, replace(text, from => to))
            try
                Re.tddft_from_input(path)
            catch err
                err isa Union{ArgumentError, QuantumEngine.Errors.NotImplemented} || rethrow()
            end
        end
        all_spectra = replace(text, "run tddft" => "run_mode spectroscopy", "tddft_triplets true\n" => "")
        write(path, all_spectra)
        Re.spectroscopy_from_input(path)
        Re.spectroscopy_from_input(path; output = joinpath(dir, "c.log"), nworkers = 2)
        write(path, replace(all_spectra, "method hf" => "method hf\ncharge 1\nmultiplicity 2"))
        Re.spectroscopy_from_input(path)
        for (from, to) in (("spectroscopy", "spectroscopy\ncompute_soc true"), ("method hf", "method pbe"), ("method hf", "method mp2"), ("run_mode spectroscopy", "run tddft"))
            write(path, replace(all_spectra, from => to))
            try
                Re.spectroscopy_from_input(path)
            catch err
                err isa Union{ArgumentError, QuantumEngine.Errors.NotImplemented} || rethrow()
            end
        end
    end
    return nothing
end

function workload_part_9(io)
    return take!(io)
end

# The D3(BJ) energy, gradient and Hessian of a molecule with a ghost atom, and the errors.
function dispersion_run(::Type{T}, water) where {T}
    D = QuantumEngine.Dispersion
    mol = Molecule([water.atoms; Atom("Bq-C", [0.0, 0.0, 9.0])])
    d3 = D.d3_parameters(:pbe, T)
    D.d3_parameters(:hf)
    D.D3BJ(1, 0.5, 0.25f0, 4)
    n = length(mol.atoms)
    ws = D.D3Workspace{T}(mol; hessian = true)
    D.dispersion_energy(d3, mol)
    D.dispersion_energy!(ws, d3, mol)
    for (G, H) in ((zeros(T, 3, n), zeros(T, 3n, 3n)), (view(zeros(T, 3, n), :, :), view(zeros(T, 3n, 3n), :, :)))
        D.dispersion_gradient!(G, ws, d3, mol)
        D.dispersion_hessian!(H, ws, d3, mol)
    end
    for f in (
            () -> D.d3_parameters(:lda, T), () -> D.D3BJ(1.0, NaN, 0.4, 4.0), () -> D.dispersion_energy!(ws, d3, water),
            () -> D.D3Workspace{T}(Molecule([Atom("Ra", [0.0, 0.0, 0.0])])),
        )
        try
            f()
        catch e
            e isa Union{ArgumentError, DimensionMismatch} || rethrow()
        end
    end
    return nothing
end

# A job for the device task; its work allocates, as a launch does.
struct WorkloadDevice end
QuantumEngine.Integrals.device_work(::WorkloadDevice, host::Vector{Matrix{T}}, phase::Int) where {T} = (copyto!(host[2], T(phase) .* host[1]); nothing)

# The device of an exchange-correlation workspace: a uniform density, and no potential.
struct WorkloadXCDevice end
function QuantumEngine.Integrals.device_work(::WorkloadXCDevice, host::Vector{Matrix{T}}, phase::Int) where {T}
    phase <= 2 ? fill!(host[2 + phase], T(0.1)) : foreach(V -> fill!(V, zero(T)), host[7:8])
    return nothing
end

# The device of a fitting context: no J and no K.
struct WorkloadRIDevice end
QuantumEngine.Integrals.device_work(::WorkloadRIDevice, host::Vector{Matrix{T}}, phase::Int) where {T} = (fill!(host[2], zero(T)); nothing)

# The backend that makes the two devices.
struct WorkloadBackend end
QuantumEngine.Integrals.check_device(::WorkloadBackend, ::Type{<:AbstractFloat}) = nothing
function QuantumEngine.Integrals.ri_device(::WorkloadBackend, ctx::QuantumEngine.Integrals.RIContext{T}; device_memory_limit_bytes::Int = 2^31) where {T <: AbstractFloat}
    n = ctx.eng.basis.nao
    return [QuantumEngine.Integrals.DeviceTask{T}(WorkloadRIDevice(), QuantumEngine.Integrals._ri_device_host(T, n, ctx.max_occupied))]
end
QuantumEngine.DFT.xc_device(::WorkloadBackend, grid::QuantumEngine.DFT.MolecularGrid{T}, ::QuantumEngine.DFT.BasisSet, host::Vector{Matrix{T}}; tau::Bool = false, device_memory_limit_bytes::Int = 2^31) where {T <: AbstractFloat} =
    [QuantumEngine.Integrals.DeviceTask{T}(WorkloadXCDevice(), host)]

# A run of an input on that backend: Hartree-Fock with a fitted J and K, and PBE with the potential from the device. Its numbers mean nothing, so
# it may end without converging. The builder of `OnDevice` and what the run logs are compiled for every method that takes the decorator.
function workload_on_device()
    SCFm, In = QuantumEngine.SCF, QuantumEngine.Input
    mol = QuantumEngine.Molecule([QuantumEngine.Atom("H", [0.0, 0.0, -0.7]), QuantumEngine.Atom("H", [0.0, 0.0, 0.7])])
    lg = QuantumEngine.IO.Logger(devnull, devnull)
    pbe = In.MethodSpec(In.PBE, In.AutoReference, (0, 0), 0.0)
    for (mode, kw) in ((In.Hybrid, (; method = pbe)), (In.GPU, (; use_ri_j = true, use_ri_k = true)))
        inp = In.InputFile(; atoms = mol.atoms, basis = "sto-3g", max_iterations = 3, compute_mode = mode, kw...)
        try
            SCFm.scf_from_input(r -> nothing, inp, mol, QuantumEngine.build_basis(mol, "sto-3g"), lg; backend = WorkloadBackend())
        catch e
            e isa Union{QuantumEngine.SCFNotConverged, QuantumEngine.NumericalError} || rethrow()
        end
    end
    for T in (Float64, Float32)
        bs = QuantumEngine.build_basis(mol, "sto-3g", T)
        z = zeros(T, bs.nao, bs.nao)
        for m in (SCFm.KohnSham(QuantumEngine.DFT.resolve_functional(Val(:pbe0), T), SCFm.PackedJK()), SCFm.KohnShamWord(2, SCFm.PackedJK()))
            b = SCFm.fock_builder(SCFm.OnDevice(m, WorkloadBackend()), SCFm.RestrictedReference(), bs, mol, z, z; nworkers = 1, memory_limit_bytes = 10^8)
            SCFm._host_batches(b)
            SCFm._log_device(lg, b, true)
            close(b)
        end
    end
    return nothing
end

function workload_device()
    for T in (Float64, Float32)
        d = QuantumEngine.Integrals.DeviceTask{T}(WorkloadDevice(), [ones(T, 2, 2), zeros(T, 2, 2)])
        QuantumEngine.Integrals.run_device!(d, 1)
        close(d)
    end
    return nothing
end

# Each part is called through `invokelatest`, so inferring this function does not infer the
# parts: each compiles when it runs, and the compiler's memory for one part is released before the
# next, which keeps the peak of the run below that of one function holding every part.
function run_workload()
    # Prints the seconds of each part, so that the part that dominates the run is visible.
    part(name, f, args...) = (t = time(); r = Base.invokelatest(f, args...); println("TIME workload_", name, " ", round(time() - t; digits = 1)); r)
    (; io, sub, sym, w) = part("1", workload_part_1)
    (; In, inp_text, m) = part("2", workload_part_2, io, sym, w)
    (; atom, d, json_text) = part("3", workload_part_3, In, inp_text, io)
    (; B, gdir) = part("4", workload_part_4, In, io, json_text, sub)
    (; Integrals, data, lg, water) = part("5", workload_part_5, B, atom, d, gdir, io)
    (; SCFm) = part("6", workload_part_6, data, io, m, water)
    part("7", workload_part_7, SCFm)
    part("8", workload_part_8, Integrals, SCFm, d, data, io, lg, m, w, water)
    part("geometry", workload_geometry, io, water)
    part("vibrations", workload_vibrations, io, water)
    part("frequency_input", workload_frequency_input)
    part("analysis", workload_analysis, io)
    part("geometry_input", workload_geometry_input)
    part("dynamics", workload_dynamics, io)
    part("potential", workload_potential)
    part("solvation", workload_solvation)
    part("device", workload_device)
    part("on_device", workload_on_device)
    foreach(T -> part("dispersion_$T", dispersion_run, T, water), (Float64, Float32))
    part("solvated_scf", workload_solvated_scf)
    part("response", workload_response, io)
    part("response_input", workload_response_input)
    part("embedding", workload_embedding, io)
    return part("9", workload_part_9, io)
end
