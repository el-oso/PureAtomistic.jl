# The library paths of the counterpoise and ONIOM runs of an input file.

# The fragments of the input, neutral singlets when it gives neither charges nor multiplicities.
function _input_fragments(inp::InputFile)
    atoms, charges, multiplicities = inp.fragments, inp.fragment_charges, inp.fragment_multiplicities
    isempty(atoms) && throw(ArgumentError("embedding: the input has no fragments"))
    isempty(charges) && isempty(multiplicities) && return _neutral_fragments(inp, atoms)
    return [Fragment(a, isempty(charges) ? 0 : charges[k], isempty(multiplicities) ? 1 : multiplicities[k]) for (k, a) in enumerate(atoms)]
end

_log_file(path::AbstractString, inp::InputFile, output::Union{Nothing, AbstractString}) =
    log_path(path, isnothing(output) ? inp.output : String(output))

# A line of the oracle's summaries: the label and the energy with 12 decimals.
_energy_line(logger::Logger, label::String, E::Real, unit::String) = log_print(logger, Normal, label * fmt_fixed(E, 20, 12) * " " * unit)

"""
    bsse_from_input(path; output = nothing, echo = false, nworkers = 1, memory_limit_bytes = 512_000_000) -> CounterpoiseResult

The counterpoise-corrected interaction energy ([`counterpoise`](@ref)) of the `fragments` of the input file `path`, whose run
mode is `bsse`, with their `fragment_charges` and `fragment_multiplicities`. Without either every fragment is a neutral singlet, and
the system has to be one too.

The log goes to the file named by the input's `output` setting or `output` (`<input>.log` by default): the log of every
run, then the oracle's summary lines with 12 decimals. The input file is not written to: an output of its name throws an `ArgumentError`, as
do another run mode and what `counterpoise` refuses, before any run.

An input that is parsed already is given before its path, `bsse_from_input(inp::InputFile, path; ...)`: `path` then only names the outputs.
With `echo` the log also goes to standard output.
"""
bsse_from_input(path::AbstractString; kw...) = bsse_from_input(Input.parse_input(path).input, path; kw...)
function bsse_from_input(
        inp::InputFile, path::AbstractString; output::Union{Nothing, AbstractString} = nothing, echo::Bool = false, nworkers::Integer = 1, memory_limit_bytes::Integer = 512_000_000,
    )
    inp.run_mode === Input.BSSE || throw(ArgumentError(@msg("embedding: bsse_from_input runs an input of the run mode BSSE, got $(string(Symbol(inp.run_mode)))")))
    fragments = _input_fragments(inp)
    _check_fragments(inp, fragments)
    nworkers >= 1 || throw(ArgumentError(@msg("embedding: nworkers must be at least 1, got $(Int(nworkers))")))
    logfile = _log_file(path, inp, output)
    check_outputs(path, (logfile,))
    return with_run_log(logfile; echo) do io
        logger = Logger(devnull, io; verbosity = verbosity_from_input(inp.verbosity))
        res = counterpoise(inp, fragments; logger, nworkers, memory_limit_bytes)
        log_print(logger, Normal, "\nBSSE Summary:")
        _energy_line(logger, "  Dimer Energy (E_AB):      ", res.complex, "Hartree")
        _energy_line(logger, "  Sum Isolated Fragments:   ", sum(res.isolated), "Hartree")
        _energy_line(logger, "  Raw Binding Energy:       ", res.raw, "Hartree")
        _energy_line(logger, "  Total BSSE Correction:    ", res.correction, "Hartree (" * fmt_fixed(res.correction * HARTREE_TO_KCAL, 1, 2) * " kcal/mol)")
        _energy_line(logger, "  Corrected Binding Energy: ", res.corrected, "Hartree")
        log_run_end(logger, String[], Int(nworkers))
        return res
    end
end

"""
    ONIOMResult{T}

The result of [`oniom_from_input`](@ref): the ONIOM `energy` and its three parts `energies`, `(; high_model, low_real, low_model)`, in Ha.
"""
struct ONIOMResult{T <: AbstractFloat}
    energy::T
    energies::@NamedTuple{high_model::T, low_real::T, low_model::T}
end

const _HF_LAYER = Evaluator{Float64, WithSolvation{HartreeFock{JKPath{Float64}}}}
const _KS_LAYER = Evaluator{Float64, WithSolvation{KohnShamWord{JKPath{Float64}}}}
const _LayerSlots = Tuple{Vector{_HF_LAYER}, Vector{_KS_LAYER}, Vector{MP2Evaluator{Float64, _HF_LAYER}}}

# The evaluator of one layer of an input: a slot for every type of evaluator that an input can ask for, with one of them filled.
# The type does not depend on the input, so an ONIOM run compiles once for all combinations of layers, and the slots have the
# types of the evaluators of `optimize_from_input`, whose compiled code they share.
struct _LayerEvaluator
    slots::_LayerSlots
end
_LayerEvaluator() = _LayerEvaluator(ntuple(k -> fieldtype(_LayerSlots, k)(), Val(fieldcount(_LayerSlots))))

(ev::_LayerEvaluator)(mol::Molecule) = _call_slot(ev.slots, mol)
_call_slot(slots::Tuple, mol::Molecule) = isempty(first(slots)) ? _call_slot(Base.tail(slots), mol) : first(slots)[1](mol)
_call_slot(::Tuple{}, ::Molecule) = throw(ArgumentError("embedding: the layer has no evaluator"))

_fill_slot(slots::Tuple{Vector{E}, Vararg}, ev::E) where {E} = (push!(first(slots), ev); nothing)
_fill_slot(slots::Tuple, ev) = _fill_slot(Base.tail(slots), ev)

# The evaluator of the input `inp` of one layer, after the refusals of `gradient_from_input`.
function _layer_evaluator(inp::InputFile, nworkers::Int, memory_limit_bytes::Int)
    layer = _LayerEvaluator()
    fill(make) = _fill_slot(layer.slots, make())
    inp.method.kind === Input.MP2 ? _with_mp2_evaluator(fill, inp, nworkers, memory_limit_bytes) :
        _with_input_evaluator(fill, inp, nworkers, memory_limit_bytes, 0.0)
    return layer
end

# The inputs of the three runs, `(high_model, low_real, low_model)`. A link has no charge or spin of a guess given per atom.
function _layer_inputs(inp::InputFile, spec::Input.ONIOMSpec, p::ONIOMPartition, mol::Molecule)
    model = model_molecule(p, mol)
    on_model(v::Vector{Int}) = isempty(v) ? v : [v[p.model]; zeros(Int, length(p.links))]
    layer(method) = Input.modified(inp) do d
        d.atoms = model.atoms
        d.charge = model.charge
        d.multiplicity = model.multiplicity
        d.guess_charges = on_model(inp.guess_charges)
        d.guess_spins = on_model(inp.guess_spins)
        d.constraints = Input.Constraint[]
        d.method = method
        return nothing
    end
    low_real = Input.modified(inp) do d
        d.method = spec.low
        return nothing
    end
    return layer(spec.high), low_real, layer(spec.low)
end

# What both ONIOM runs of the input `inp`, read from `path`, start with, after every check that needs no run: the log file, the partition with the
# text of its warnings, and the inputs of the three layers. `mode` is the run mode the caller runs, `other` the function for the other one.
function _oniom_setup(inp::InputFile, path::AbstractString, output::Union{Nothing, AbstractString}, nworkers::Integer, mode::Input.RunMode, name::String, other::String)
    nworkers >= 1 || throw(ArgumentError(@msg("embedding: nworkers must be at least 1, got $(Int(nworkers))")))
    spec = inp.oniom
    isnothing(spec) && throw(ArgumentError("embedding: the input has no oniom block"))
    inp.run_mode === mode ||
        throw(ArgumentError(@msg("embedding: $(name) runs an input of the run mode $(string(Symbol(mode))), got $(string(Symbol(inp.run_mode))); $(other)")))
    inp.solvation.model === Input.NoSolvation || throw(NotImplemented("14-embedding §ONIOM", "an ONIOM calculation in a solvent is requested"))
    inp.load_checkpoint && throw(ArgumentError("embedding: an ONIOM run takes no checkpoint: its runs have different atoms and methods"))
    mol = Input.molecule(inp)
    # The warnings of the partition go to the log, which opens after the checks.
    notes = IOBuffer()
    p = ONIOMPartition(
        mol, spec.model_atoms; logger = Logger(devnull, notes), charge = something(spec.model_charge, mol.charge), multiplicity = something(spec.model_multiplicity, mol.multiplicity),
    )
    high, real, low = _layer_inputs(inp, spec, p, mol)
    for (layer, what) in ((high, "the high level of the model system"), (real, "the low level of the whole molecule"), (low, "the low level of the model system"))
        _check_run(layer, what)
    end
    return (; spec, mol, p, notes = String(take!(notes)), high, real, low, logfile = _log_file(path, inp, output))
end

"""
    oniom_from_input(path; output = nothing, echo = false, nworkers = 1, memory_limit_bytes = 512_000_000) -> ONIOMResult

The two-layer ONIOM energy of the `oniom` block of the input file `path`, whose run mode is `sp`: the `high` and `low` methods, the model atoms
and, when they differ from those of the whole molecule, the charge and multiplicity of the model system. Basis set, grid, density
fitting and external point charges are those of the input for all three runs. Each is a run of [`scf_from_input`](@ref
QuantumEngine.SCF.scf_from_input), so every method it runs can be a layer, correlated ones too, and so can a field and a Hubbard U.
[`oniom_optimize_from_input`](@ref) is the function for the run mode `opt`.

The log goes to the file named by the input's `output` setting or `output` (`<input>.log` by default), with the oracle's lines of the
energy components in 12 decimals. Before any run an `ArgumentError` is thrown for an input without an `oniom` block, for another run
mode, for `load_checkpoint`, and for an output that would overwrite the input file, and `NotImplemented` for a solvent (a cavity of its own for
each layer is not built) and for what a layer does not support. A layer that
asks for a restricted reference and is no singlet throws an `ArgumentError`.

An input that is parsed already is given before its path, `oniom_from_input(inp::InputFile, path; ...)`: `path` then only names the outputs.
With `echo` the log also goes to standard output.
"""
oniom_from_input(path::AbstractString; kw...) = oniom_from_input(Input.parse_input(path).input, path; kw...)
function oniom_from_input(
        inp::InputFile, path::AbstractString; output::Union{Nothing, AbstractString} = nothing, echo::Bool = false, nworkers::Integer = 1, memory_limit_bytes::Integer = 512_000_000,
    )
    s = _oniom_setup(inp, path, output, nworkers, Input.SinglePoint, "oniom_from_input", "oniom_optimize_from_input runs Optimization")
    check_outputs(path, (s.logfile,))
    return with_run_log(s.logfile; echo) do io
        logger = Logger(devnull, io; verbosity = verbosity_from_input(inp.verbosity))
        _log_partition(logger, s.spec, s.p, s.notes)
        res = _oniom_point(s.high, s.real, s.low, logger, Int(nworkers), Int(memory_limit_bytes))
        log_run_end(logger, String[], Int(nworkers))
        return res
    end
end

"""
    oniom_optimize_from_input(path; output = nothing, optimizer = RICOptimizer{Float64}(), options = OptimizationOptions{Float64}(),
                              echo = false, nworkers = 1, memory_limit_bytes = 512_000_000) -> OptimizationResult

Minimize the two-layer ONIOM energy of the `oniom` block of the input file `path`, whose run mode is `opt`, by `optimizer` and `options`, subject to the
constraints of the input: [`optimize`](@ref QuantumEngine.Geometry.optimize) on an [`ONIOMEvaluator`](@ref). The layers are methods with a gradient:
Hartree–Fock, the Kohn–Sham functionals without a PT2 term, and MP2. The other settings, the log and the refusals are those of
[`oniom_from_input`](@ref), the function for the run mode `sp`. The log ends with the energy components at the final geometry, and the frames of the
steps go to its name with the extension `.xyz`.

An input that is parsed already is given before its path, `oniom_optimize_from_input(inp::InputFile, path; ...)`: `path` then only names the outputs.
With `echo` the log also goes to standard output.
"""
oniom_optimize_from_input(path::AbstractString; kw...) = oniom_optimize_from_input(Input.parse_input(path).input, path; kw...)
function oniom_optimize_from_input(
        inp::InputFile, path::AbstractString; output::Union{Nothing, AbstractString} = nothing, optimizer = RICOptimizer{Float64}(),
        options::OptimizationOptions{Float64} = OptimizationOptions{Float64}(), echo::Bool = false, nworkers::Integer = 1, memory_limit_bytes::Integer = 512_000_000,
    )
    s = _oniom_setup(inp, path, output, nworkers, Input.Optimization, "oniom_optimize_from_input", "oniom_from_input runs SinglePoint")
    trajectory = output_base(s.logfile) * ".xyz"
    check_outputs(path, (s.logfile, trajectory))
    nw, mem = Int(nworkers), Int(memory_limit_bytes)
    ev = _Recorded(ONIOMEvaluator(_layer_evaluator(s.high, nw, mem), _layer_evaluator(s.low, nw, mem), _layer_evaluator(s.real, nw, mem), s.p))
    constraints = Constraint{Float64}[Constraint(c, s.mol) for c in inp.constraints]
    return with_run_log(s.logfile; echo) do io
        logger = Logger(devnull, io; verbosity = verbosity_from_input(inp.verbosity))
        _log_partition(logger, s.spec, s.p, s.notes)
        final = open(trajectory, "w") do traj
            res = optimize(ev, s.mol; optimizer, constraints, options, log = io, trajectory = traj, memory_limit_bytes = mem)
            # The last evaluation can be a step the optimizer refused, so the components are those of the evaluation with the final energy.
            _log_energies(logger, ev.energies[findlast(e -> isequal(_total(e), res.energy), ev.energies)::Int])
            return res
        end
        log_run_end(logger, [trajectory], nw)
        return final
    end
end

_total(e) = e.high_model + e.low_real - e.low_model

# An ONIOM evaluator that keeps the energy components of every evaluation.
struct _Recorded{E <: ONIOMEvaluator}
    evaluator::E
    energies::Vector{@NamedTuple{high_model::Float64, low_real::Float64, low_model::Float64}}
end
_Recorded(ev::ONIOMEvaluator) = _Recorded{typeof(ev)}(ev, fieldtype(_Recorded{typeof(ev)}, :energies)())

function (r::_Recorded)(mol::Molecule)
    E, G = r.evaluator(mol)
    push!(r.energies, r.evaluator.energies)
    return E, G
end

function _oniom_point(high::InputFile, real::InputFile, low::InputFile, logger::Logger, nworkers::Int, memory_limit_bytes::Int)
    log_print(logger, Normal, "\n--- Step 1: Real System (Low Level) ---")
    low_real = _run_energy(real, logger, nworkers, memory_limit_bytes)
    log_print(logger, Normal, "\n--- Step 2: Model System (High Level) ---")
    high_model = _run_energy(high, logger, nworkers, memory_limit_bytes)
    log_print(logger, Normal, "\n--- Step 3: Model System (Low Level) ---")
    energies = (; high_model, low_real, low_model = _run_energy(low, logger, nworkers, memory_limit_bytes))
    _log_energies(logger, energies)
    return ONIOMResult{Float64}(_total(energies), energies)
end

function _log_partition(logger::Logger, spec::Input.ONIOMSpec, p::ONIOMPartition, notes::String)
    log_print(logger, Normal, "ONIOM Multi-Layer Calculation")
    log_print(logger, Normal, "High Level: " * string(Symbol(spec.high.kind)))
    log_print(logger, Normal, "Low Level:  " * string(Symbol(spec.low.kind)))
    # Atom indices are 0-based in files.
    log_print(logger, Normal, "Model Atoms: [" * _index_list(p.model .- 1) * "]")
    log_print(logger, Normal, @msg("Link Atoms: $(length(p.links))"))
    isempty(notes) || log_print(logger, Normal, String(chomp(notes)))
    return nothing
end

function _log_energies(logger::Logger, e)
    log_print(logger, Normal, "\n--- ONIOM Energy Components ---")
    _energy_line(logger, "  Step 1 (Real, Low):   ", e.low_real, "Ha")
    _energy_line(logger, "  Step 2 (Model, High): ", e.high_model, "Ha")
    _energy_line(logger, "  Step 3 (Model, Low):  ", e.low_model, "Ha")
    _energy_line(logger, "Final ONIOM Energy:     ", _total(e), "Ha")
    return nothing
end
