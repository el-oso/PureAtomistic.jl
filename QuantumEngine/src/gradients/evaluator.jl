# The energy-and-gradient evaluator of a method on a molecule, and the gradient of an input file with
# its forces written as an extended XYZ frame.

"""
    Evaluator(method, basis_name; aux_basis = "def2-universal-jkfit", dispersion = false, scf_options = SCFOptions(),
              nworkers = scf_options.nworkers, memory_limit_bytes = scf_options.memory_limit_bytes,
              unrestricted = false, guess = DefaultGuess())

The energy and nuclear gradient of `method` (a `HartreeFock`, a `KohnSham` or a `KohnShamWord` on `PackedJK`, `DirectJK`,
`RIJ`, `RIJK` or `RIK`, or one of them in a [`WithSolvation`](@ref QuantumEngine.SCF.WithSolvation)) in the basis set `basis_name`. `ev(mol)` returns `(E, G)`: the energy in Ha
and the gradient `G` in Ha/bohr (`3 × natom`) of `mol`. The constructor finds and reads the
basis-set files ([`basis_search_paths`](@ref QuantumEngine.Basis.basis_search_paths) at that time); each call places the shells
on `mol`, runs the SCF with `scf_options` and then [`gradient!`](@ref); the reference is restricted for a singlet and
unrestricted otherwise, or unrestricted for every `mol` with `unrestricted = true`. A density-fitted `method` keeps its path and relative cutoff, and its auxiliary
basis set, `aux_basis`, is placed on every `mol`. `dispersion` adds the D3(BJ) energy and its gradient to both: `true` with the published parameters of the method
([`d3_parameters`](@ref QuantumEngine.Dispersion.d3_parameters), which throws for a method without any), or a [`D3BJ`](@ref QuantumEngine.Dispersion.D3BJ).

The SCF starts from the converged density of the previous call when `mol` has the same element
symbols in the same order, the same charge and the same multiplicity (a [`DensityGuess`](@ref
QuantumEngine.SCF.DensityGuess)), and from `guess` otherwise (`DefaultGuess()`, `GWHGuess()`, `CoreGuess()` or a [`SADGuess`](@ref QuantumEngine.SCF.SADGuess)). The integral engines and
Fock builders hold the shell centers of the basis set, so the workspaces of the SCF and of the
gradient are built on every call; the gradient result is allocated per call. `nworkers` is an upper limit: each call takes
[`run_workers`](@ref QuantumEngine.SCF.run_workers), one worker for a few shells without a grid, and leaves the number in `ev.workers`.

`ev.path` is the J/K path of the last call (a density-fitted path states whether its three-center
tensor was held in core or computed in blocks within `memory_limit_bytes`, for the SCF and for the
gradient), and `ev.iterations` its SCF iteration count. The converged result of the last call is kept for [`log_final_point`](@ref). A run that does not converge throws
`SCFNotConverged` and leaves the starting guess of the next call unchanged.

Throws `NotImplemented` for a method with a field or Hubbard term, whose gradient
is not built, and a `BasisError` for a basis set without a readable file.
"""
mutable struct Evaluator{T <: AbstractFloat, M <: AbstractMethod}
    method::M
    basis::BasisFile
    aux::Vector{BasisFile}      # one file for a density-fitted method, none otherwise
    dispersion::Vector{Dispersion.D3BJ{T}}      # one element with dispersion, none otherwise
    options::SCFOptions{T}
    nworkers::Int
    memory_limit_bytes::Int
    symbols::Vector{String}
    charge::Int
    multiplicity::Int
    guess1::Vector{DensityGuess{1, T}}
    guess2::Vector{DensityGuess{2, T}}
    path::String
    iterations::Int
    workers::Int
    const unrestricted::Bool
    const start::StartGuess{1, T}
    last1::Vector{SCFResult{RestrictedReference, 1, T}}       # the result of the last call: one element in one of the two vectors
    last2::Vector{SCFResult{UnrestrictedReference, 2, T}}
    const published::Bool       # whether `dispersion` was asked for by `true`, with the published parameters of the method
end

_check_method(::Union{HartreeFock, KohnSham, KohnShamWord}) = nothing
_check_method(m::WithSolvation) = _check_method(m.method)
_check_method(m::AbstractMethod) =
    throw(NotImplemented("06-gradients §decorators", @msg("the gradient of a $(nameof(typeof(m))) method is not built")))

# The auxiliary basis file of a method on a density-fitted path, none for an exact one.
_aux_files(jk::AbstractJKPath, name::AbstractString) = _exact_path(jk) ? BasisFile[] : BasisFile[BasisFile(name)]
_aux_files(m::Union{HartreeFock, KohnSham, KohnShamWord}, name::AbstractString) = _aux_files(m.jk, name)
_aux_files(m::WithSolvation, name::AbstractString) = _aux_files(m.method, name)

function Evaluator(
        method::AbstractMethod, basis_name::AbstractString; aux_basis::AbstractString = "def2-universal-jkfit",
        dispersion::Union{Bool, Dispersion.D3BJ} = false, scf_options::SCFOptions{T} = SCFOptions(), nworkers::Integer = scf_options.nworkers,
        memory_limit_bytes::Integer = scf_options.memory_limit_bytes, unrestricted::Bool = false,
        guess::Union{DefaultGuess, GWHGuess, CoreGuess, SADGuess, StartGuess{1, T}} = DefaultGuess(),
    ) where {T <: AbstractFloat}
    _check_method(method)
    nworkers >= 1 || throw(ArgumentError(@msg("gradients: nworkers must be ≥ 1, got $(nworkers)")))
    options = _with_resources(scf_options, Int(nworkers), Int(memory_limit_bytes))
    placed = _method_for(method, BasisSet{T}[])
    return Evaluator{T, typeof(placed)}(
        placed, BasisFile(basis_name), _aux_files(method, aux_basis), _dispersion_choice(T, method, dispersion), options, Int(nworkers), Int(memory_limit_bytes),
        String[], 0, 0, DensityGuess{1, T}[], DensityGuess{2, T}[], "", 0, 0, unrestricted, SCF._start_guess(guess, RestrictedReference(), T),
        SCFResult{RestrictedReference, 1, T}[], SCFResult{UnrestrictedReference, 2, T}[], dispersion === true,
    )
end

# `ev` with `n` workers; the two share the density and the result of the previous call.
function _with_workers(ev::Evaluator{T, M}, n::Int) where {T, M}
    n == ev.nworkers && return ev
    return Evaluator{T, M}(
        ev.method, ev.basis, ev.aux, ev.dispersion, _with_resources(ev.options, n, ev.memory_limit_bytes), n, ev.memory_limit_bytes, ev.symbols, ev.charge,
        ev.multiplicity, ev.guess1, ev.guess2, ev.path, ev.iterations, n, ev.unrestricted, ev.start, ev.last1, ev.last2, ev.published,
    )
end

# Whether the evaluator runs `mol` with the unrestricted reference: asked for, or no singlet.
_runs_unrestricted(ev::Evaluator, mol::Molecule) = ev.unrestricted || mol.multiplicity != 1

# The guess of a run without a previous density, for the spin channels of `ref`.
_first_guess(ev::Evaluator{T}, ref::AbstractReference) where {T} =
    StartGuess{nspin(ref), T}(ev.start.kind, ev.start.charges, ev.start.spins, DensityGuess{nspin(ref), T}[])

# The method `m` with its J/K path as a value on the auxiliary basis sets `aux`: none in an evaluator, whose calls place them on their molecule.
_method_for(m::AbstractMethod, aux::Vector{BasisSet{T}}) where {T} = SCF._with_path(jk -> JKPath{T}(_path_kind(jk), aux, _path_cutoff(jk)), m)
_method_for(m::AbstractMethod, mol::Molecule, aux::Vector{BasisFile}, ::Type{T}) where {T} = _method_for(m, BasisSet{T}[build_basis(mol, file, T) for file in aux])

function _same_atoms(ev::Evaluator, mol::Molecule)
    length(ev.symbols) == length(mol.atoms) && ev.charge == mol.charge && ev.multiplicity == mol.multiplicity || return false
    for (s, a) in zip(ev.symbols, mol.atoms)
        s == a.symbol || return false
    end
    return true
end

function (ev::Evaluator{T})(mol::Molecule) where {T}
    isempty(ev.dispersion) || Dispersion.check_elements(mol)
    bs = build_basis(mol, ev.basis, T)
    method = _method_for(ev.method, mol, ev.aux, T)
    warm = _same_atoms(ev, mol)
    ev.workers = run_workers(method, bs, ev.nworkers)
    if _runs_unrestricted(ev, mol)
        return _evaluate(ev, UnrestrictedReference(), mol, bs, method, warm, ev.guess2)
    else
        return _evaluate(ev, RestrictedReference(), mol, bs, method, warm, ev.guess1)
    end
end

# `store` holds the converged density of the previous run, or nothing, of the spin-channel count of `ref`.
function _evaluate(ev::Evaluator, ref, mol, bs, method, warm::Bool, store)
    if warm && !isempty(store)
        return _run(ev, ref, mol, bs, method, store[1], store)
    else
        return _run(ev, ref, mol, bs, method, _first_guess(ev, ref), store)
    end
end

function _run(ev::Evaluator{T}, ref, mol, bs::BasisSet{T}, method, guess, store) where {T}
    st = SCFState(ref, mol, bs, method; options = _with_resources(ev.options, ev.workers, ev.memory_limit_bytes), guess)
    try
        scf = resume_scf(st)
        # The gradient reads the builder's fields but not its workers, whose threads the gradient
        # workspace needs; `close` leaves the fields readable and a second `close` does nothing.
        close(st)
        return _differentiate(ev, mol, bs, st.builder, scf, store)
    finally
        close(st)
    end
end

function _differentiate(ev::Evaluator{T}, mol, bs, builder, scf::SCFResult{R, N, T}, store) where {T, R, N}
    gws = GradientWorkspace(mol, bs, builder; nworkers = ev.workers, memory_limit_bytes = ev.memory_limit_bytes)
    try
        res = GradientResult{T}(length(mol.atoms))
        gradient!(res, gws, scf)
        E = scf.energy + _with_dispersion(res, ev.dispersion, mol)
        _remember(ev, mol, _path_label(builder, gws), scf, store)
        return (E, res.total)
    finally
        close(gws)
    end
end

# Records the converged run of `mol`: its J/K path, iterations and result, and its density as the starting guess of the next call, which reads
# the arrays of the result and writes to none.
function _remember(ev::Evaluator{T}, mol::Molecule, path::String, scf::SCFResult{R, N, T}, store) where {T, R, N}
    ev.path = path
    ev.iterations = scf.iterations
    resize!(ev.symbols, length(mol.atoms))
    for (i, a) in enumerate(mol.atoms)
        ev.symbols[i] = a.symbol
    end
    ev.charge = mol.charge
    ev.multiplicity = mol.multiplicity
    empty!(store)
    push!(store, DensityGuess{N, T}(scf.density, scf.mo_coefficients, scf.occupations))
    empty!(ev.last1)
    empty!(ev.last2)
    _keep(ev, scf)
    return nothing
end
_keep(ev::Evaluator{T}, scf::SCFResult{RestrictedReference, 1, T}) where {T} = (push!(ev.last1, scf); nothing)
_keep(ev::Evaluator{T}, scf::SCFResult{UnrestrictedReference, 2, T}) where {T} = (push!(ev.last2, scf); nothing)

# The evaluator that runs the self-consistent field of an evaluator; `Correlation` has the method of MP2.
_scf_evaluator(ev::Evaluator) = ev

"""
    log_final_point(lg::Logger, evaluator, e::Real, mol::Molecule, inp::InputFile, files::Vector{String}, nworkers::Int) -> nothing

Write the last lines of the log of a run of `inp` that ends at `mol` with the energy `e` (Ha): the energy, the tables of the final results
([`write_results`](@ref QuantumEngine.SCF.write_results)) with the charges that the `population` of `inp` names, and the names of the `files`
([`log_run_end`](@ref QuantumEngine.IO.log_run_end)). `mol` must be the molecule of the last call of `evaluator`, whose converged result the tables show, so that
no self-consistent field runs again. For a method with a correlation energy they are those of its reference, and a line says so.
"""
function log_final_point(lg::Logger, evaluator, e::Real, mol::Molecule, inp::Input.InputFile, files::Vector{String}, nworkers::Int)
    log_heading(lg, "Final Results")
    print_total_energy(lg, e)
    SCF._is_correlated(inp) && log_print(lg, Normal, "  The tables below hold the orbitals of the reference, without the correlation.")
    log_print(lg, Normal, "")
    lg.verbosity >= Normal && _write_last_result(lg.log, _scf_evaluator(evaluator), mol, inp.population)
    log_run_end(lg, files, nworkers)
    return nothing
end
function _write_last_result(io::Base.IO, ev::Evaluator{T}, mol::Molecule, population::Vector{Input.PopulationKind}) where {T}
    bs = build_basis(mol, ev.basis, T)
    foreach(scf -> write_results(io, scf, bs, mol; population), ev.last1)
    foreach(scf -> write_results(io, scf, bs, mol; population), ev.last2)
    return nothing
end

_path_label(b::KSBuilder, gws::GradientWorkspace) = _path_label(b.hf, gws)
_path_label(b::SolvationBuilder, gws::GradientWorkspace) = _path_label(b.inner, gws)
function _path_label(b::HFBuilder, gws::GradientWorkspace)
    _exact_path(b.path) && return SCF._path_name(b.path)
    scf_core = b.ctx[1].in_core ? "in core" : "blocked"
    grad_core = gws.two.ri[1].ctx.in_core ? "in core" : "blocked"
    return ((((SCF._path_name(b.path) * ": SCF ") * scf_core) * ", gradient ") * grad_core)
end

# Whether the input's method has a density-fitted MP2 energy, scaled in a double hybrid.
_has_mp2(inp::Input.InputFile) = !all(iszero, SCF._pt2_fractions(inp))

# Throws `NotImplemented` for every input whose energy the gradient does not differentiate: a correlated method other than
# MP2 and the double hybrids, an electric field, a Hubbard U that selects an orbital, a restricted open-shell reference, and
# what `scf_from_input` does not build.
function _check_gradient_input(inp::Input.InputFile, mol::Molecule, bs::BasisSet)
    SCF._check_input_built(inp)
    SCF._check_no_export(inp)
    kind = inp.method.kind
    kind in (Input.RPA, Input.BWS2, Input.CCSD, Input.CCSD_T) &&
        throw(NotImplemented("09-post-hf §gradients", @msg("the gradient of method $(lowercase(string(Symbol(kind)))) is not built")))
    if _has_mp2(inp)
        inp.solvation.model === Input.NoSolvation || throw(NotImplemented("11-solvation §MP2 gradient", "the MP2 gradient in a solvent is not built"))
        # An unrestricted reference of a singlet can break the spin symmetry; the restricted one cannot.
        inp.method.reference === Input.Unrestricted && mol.multiplicity == 1 &&
            throw(NotImplemented("09-post-hf §gradients", "the MP2 gradient of a singlet takes the restricted reference"))
    end
    isnothing(inp.electric_field) ||
        throw(NotImplemented("06-gradients §decorators", "the gradient of a run in an electric field is not built"))
    any(h -> abs(h.U) >= 1.0e-10 && SCF._hubbard_selects(h.symbol, mol, bs), inp.hubbard) &&
        throw(NotImplemented("06-gradients §decorators", "the gradient of a run with a Hubbard U is not built"))
    inp.method.reference === Input.RestrictedOpen &&
        throw(NotImplemented("06-gradients §ROHF", "the gradient of a restricted open-shell result is not built"))
    return nothing
end

"""
    gradient_from_input(path; output, nworkers = 1, memory_limit_bytes = 512_000_000) -> GradientResult

Read the input file `path` ([`Input.parse_input`](@ref QuantumEngine.Input.parse_input)), run the SCF it
asks for with [`scf_from_input`](@ref QuantumEngine.SCF.scf_from_input) and its gradient, and write the
energy and the forces `F = −G` to the file `output` as one extended XYZ frame: the atom lines hold the
species, `pos` (Å) and `forces` (eV/Å) as `Properties=species:S:1:pos:R:3:forces:R:3` says, the comment
line the `energy` (eV) and `pbc="F F F"`, the units of `PureAtomistic`'s extended XYZ reader and of the
`PureMLIP` models. The result is the [`GradientResult`](@ref) in Ha/bohr.

The method is Hartree–Fock, MP2 (Hartree–Fock plus the density-fitted correlation energy, with the default frozen core) or a restricted or unrestricted Kohn–Sham
functional of the LDA, GGA, hybrid, meta-GGA or double-hybrid family, on the grid of the input's `grid_level`, in the solvent of the input (C-PCM or SMD) when it asks for one (not with an MP2 energy) and with its D3(BJ) dispersion; the
reference is that of `scf_from_input`. A
Kohn–Sham input builds the method as the SCF does, a `KohnShamWord` of the functional's registry word, and
its gradient dispatches on the slots of the builder's exchange-correlation term. Throws `NotImplemented`
for every input whose energy this gradient does not differentiate: the correlated methods other than MP2 and the double hybrids,
an electric field, a Hubbard U, a restricted open-shell reference and
what `scf_from_input` does not build (a van der Waals kernel other than D3(BJ) among them); an `ArgumentError` for MP2 or a double hybrid with a field, a Hubbard U, a smearing or a restricted open-shell reference, for a dispersion correction of a method without published parameters, and one when `output` is
the input file; all of them throw before the SCF runs and no file is written.

An input that is parsed already is given before its path, `gradient_from_input(inp::InputFile, path; ...)`: `path` then only names the outputs.
"""
gradient_from_input(path::AbstractString; kw...) = gradient_from_input(Input.parse_input(path).input, path; kw...)
function gradient_from_input(
        inp::Input.InputFile, path::AbstractString; output::AbstractString, nworkers::Integer = 1, memory_limit_bytes::Integer = 512_000_000,
    )
    check_outputs(path, (String(output),))
    mol = Input.molecule(inp)
    bs = build_basis(mol, inp.basis)
    r = inp.method.reference
    _check_gradient_input(inp, mol, bs)
    if r === Input.Restricted || (r === Input.AutoReference && mol.multiplicity == 1)
        return _input_gradient(RestrictedReference(), inp, mol, bs, output, Int(nworkers), Int(memory_limit_bytes))
    else
        return _input_gradient(UnrestrictedReference(), inp, mol, bs, output, Int(nworkers), Int(memory_limit_bytes))
    end
end

"""
    mp2_evaluator(ev::Evaluator, aux_basis::String) -> evaluator

The energy-and-gradient evaluator of Hartree–Fock plus density-fitted MP2, or of a double hybrid, on the evaluator `ev`, with the default frozen core of each molecule. The method is that
of `QuantumEngine.Correlation`, which sits above `Gradients`.
"""
function mp2_evaluator end

"""
    mp2_energy_gradient(mol, bs, scf::SCFResult, builder, aux::BasisSet; frozen = nothing, c = (1, 1), nworkers = 1, memory_limit_bytes = 512_000_000)
        -> (; energy, gradient, correlation_energy, dropped, path)

The energy of the converged Hartree–Fock or Kohn–Sham result `scf` plus its density-fitted MP2 energy, whose opposite-spin and same-spin parts are scaled by `c`, and the
[`GradientResult`](@ref) of the sum, on the J/K path of `builder`, whose workers have stopped, fitted in `aux`. On Kohn–Sham orbitals the response takes the kernel of the functional on the builder's grid, and a double hybrid needs its own fractions `c = pt2(spec)`: the default is that of MP2, also for a functional without a PT2 term, except that the builder of a `KohnShamWord` without one is refused. The builder
of a field, a Hubbard term or a solvent is refused. The method is that of `QuantumEngine.Correlation`; see [`mp2_evaluator`](@ref).
"""
function mp2_energy_gradient end

function _input_gradient(ref, inp, mol, bs::BasisSet{T}, output, nworkers::Int, memory_limit_bytes::Int) where {T}
    box = SCFResult{typeof(ref), nspin(ref), T}[]
    logger = Logger(devnull, devnull; verbosity = Silent)
    mp2 = _has_mp2(inp)
    if mp2
        # The SCF alone: the MP2 energy comes with its density.
        options = SCF._input_options(T, inp, bs.nao, nworkers, memory_limit_bytes, false)
        plan = SCF._input_plan(inp, mol, bs, logger, true)
        SCF._stage_reference(r -> (push!(box, r); nothing), plan, inp, mol, bs, logger, options, Threads.Atomic{Bool}(false), nothing)
    else
        plan = SCF._input_plan(inp, mol, bs, logger, false)
        scf_from_input(r -> (push!(box, r); nothing), inp, mol, bs, logger; nworkers, memory_limit_bytes)
    end
    # The single result is indexed: `only` is not inferred through its iteration state.
    isone(length(box)) || throw(ErrorException(@msg("gradients: the SCF of the input reported $(length(box)) results, expected 1")))
    scf = box[1]
    # The gradient needs the J/K path and its occupied-orbital capacity, not the Fock builder of the run, which
    # has been closed: a builder of the same path is built on zero one-electron matrices. The exact paths take
    # `DirectJK`, whose two-electron gradient is that of `PackedJK`.
    nocc = inp.smearing != 0 ? bs.nao : nalpha(mol)
    # The orbital response of MP2 contracts the integrals many times. Without fitting any other gradient takes the direct path.
    limit = mp2 ? memory_limit_bytes : 0
    jk = SCF._input_path(plan, inp, bs, nworkers, limit)
    return _input_method(ref, jk, plan, inp, mol, bs, scf, output, nworkers, memory_limit_bytes, nocc)
end

# Hartree–Fock, MP2, a double hybrid, or Kohn–Sham with the plan's word and grid, on the path `jk`: each its own call, as a method of
# either type held in a local would not be inferred.
function _input_method(ref, jk, plan, inp, mol, bs, scf, output, nworkers, memory_limit_bytes, nocc)
    if _has_mp2(inp)
        c = SCF._pt2_fractions(inp)
        iszero(plan.word) && return _write_mp2_gradient(ref, HartreeFock(jk), c, plan, mol, bs, scf, output, nworkers, memory_limit_bytes, nocc)
        return _write_mp2_gradient(ref, KohnShamWord(plan.word, jk; grid = plan.grid), c, plan, mol, bs, scf, output, nworkers, memory_limit_bytes, nocc)
    end
    if iszero(plan.word)
        return _write_gradient(ref, WithSolvation(HartreeFock(jk), plan.solvation), plan, mol, bs, scf, output, nworkers, memory_limit_bytes, nocc)
    end
    method = WithSolvation(KohnShamWord(plan.word, jk; grid = plan.grid), plan.solvation)
    return _write_gradient(ref, method, plan, mol, bs, scf, output, nworkers, memory_limit_bytes, nocc)
end

function _write_mp2_gradient(ref, method, c::NTuple{2, Float64}, plan, mol, bs::BasisSet{T}, scf, output, nworkers, memory_limit_bytes, nocc) where {T}
    builder = _gradient_builder(method, ref, bs, mol, zeros(T, bs.nao, bs.nao), nworkers, memory_limit_bytes, nocc)
    close(builder)
    r = mp2_energy_gradient(mol, bs, scf, builder, plan.aux[1]; c, nworkers, memory_limit_bytes)
    E = r.energy + _with_dispersion(r.gradient, plan.dispersion, mol)
    _write_forces(output, mol, E, r.gradient.total)
    return r.gradient
end

function _write_gradient(ref, method, plan, mol, bs::BasisSet{T}, scf, output, limit, memory_limit_bytes, nocc) where {T}
    n = bs.nao
    nworkers = run_workers(method, bs, limit)
    builder = _gradient_builder(method, ref, bs, mol, zeros(T, n, n), nworkers, memory_limit_bytes, nocc)
    try
        res = gradient(mol, bs, scf, builder; nworkers, memory_limit_bytes)
        E = scf.energy + _with_dispersion(res, plan.dispersion, mol)
        _write_forces(output, mol, E, res.total)
        return res
    finally
        close(builder)
    end
end

_gradient_builder(m::HartreeFock, ref, bs, mol, Z, nworkers, memory_limit_bytes, nocc) =
    fock_builder(m, ref, bs, mol, Z, Z; nworkers = _exact_path(m.jk) ? 1 : nworkers, memory_limit_bytes, max_occupied = nocc)
_gradient_builder(m::KohnShamWord, ref, bs, mol, Z, nworkers, memory_limit_bytes, nocc) =
    fock_builder(m, ref, bs, mol, Z, Z; nworkers, memory_limit_bytes, max_occupied = nocc)
# The solvated builder wraps the one of its method; the gradient reads its continuum and not its integrals.
_gradient_builder(m::WithSolvation, ref, bs, mol, Z, nworkers, memory_limit_bytes, nocc) =
    _with_continuum(m, _gradient_builder(m.method, ref, bs, mol, Z, nworkers, memory_limit_bytes, nocc), bs, mol)

# One extended XYZ frame: positions in Å, the energy in eV and the forces `−G` in eV/Å.
function _write_forces(output::AbstractString, mol::Molecule, energy::Real, G::AbstractMatrix)
    io = open(output, "w")
    try
        print(io, length(mol.atoms))
        print(io, '\n')
        print(io, "Properties=species:S:1:pos:R:3:forces:R:3 energy=")
        print(io, Float64(energy) * HARTREE_TO_EV)
        print(io, " pbc=\"F F F\"\n")
        for (A, a) in enumerate(mol.atoms)
            print(io, a.symbol)
            p = a.position
            _put(io, Float64(p[1]) * BOHR_TO_ANGSTROM)
            _put(io, Float64(p[2]) * BOHR_TO_ANGSTROM)
            _put(io, Float64(p[3]) * BOHR_TO_ANGSTROM)
            for k in 1:3
                _put(io, -Float64(G[k, A]) * HARTREE_TO_EV / BOHR_TO_ANGSTROM)
            end
            print(io, '\n')
        end
    finally
        close(io)
    end
    return nothing
end

# A space and `x`, as separate calls: a call with several arguments iterates its argument tuple at run time.
function _put(io::Base.IO, x::Float64)
    print(io, ' ')
    print(io, x)
    return nothing
end
