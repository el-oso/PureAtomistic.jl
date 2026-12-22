# The library path of the geometry runs of an input file: the evaluator the input describes, the
# constraints and band settings it carries, and the files the oracle names for the run.

# The Newton-CG switch of the SCF of an open-shell band: the Roothaan-DIIS iteration of the images of an
# open-shell reaction path can stall above the commutator threshold.
const NEB_NEWTON_BELOW = 1.0e-2

# `stage(make)` with `make() -> Evaluator` building a fresh evaluator of the input's method on the J/K path
# `jk`. Each method and path is its own call, so no local holds one of several types.
function _input_evaluator(stage::F, jk, plan, inp::Input.InputFile, options, nworkers::Int, memory_limit_bytes::Int) where {F}
    aux = something(inp.aux_basis, SCF.AUX_BASIS_DEFAULT)
    if iszero(plan.word)
        return stage(() -> Evaluator(WithSolvation(HartreeFock(jk), plan.solvation), inp.basis; aux_basis = aux, scf_options = options, nworkers, memory_limit_bytes))
    end
    method = WithSolvation(KohnShamWord(plan.word, jk; grid = plan.grid), plan.solvation)
    return stage(() -> Evaluator(method, inp.basis; aux_basis = aux, scf_options = options, nworkers, memory_limit_bytes))
end

# The J/K path the input asks for: density fitting where it says so, else the packed exact path when its
# integral storage fits the memory limit, else the direct one.
function _input_path(stage::F, plan, inp::Input.InputFile, bs::BasisSet, options, nworkers::Int, memory_limit_bytes::Int) where {F}
    if inp.use_ri_j && inp.use_ri_k
        return _input_evaluator(stage, RIJK(plan.aux[1]), plan, inp, options, nworkers, memory_limit_bytes)
    elseif inp.use_ri_j
        return _input_evaluator(stage, RIJ(plan.aux[1]), plan, inp, options, nworkers, memory_limit_bytes)
    elseif inp.use_ri_k
        return _input_evaluator(stage, RIK(plan.aux[1]), plan, inp, options, nworkers, memory_limit_bytes)
    elseif SCF._packed_fits(Float64, bs, nworkers, memory_limit_bytes)
        return _input_evaluator(stage, PackedJK(), plan, inp, options, nworkers, memory_limit_bytes)
    else
        return _input_evaluator(stage, DirectJK(), plan, inp, options, nworkers, memory_limit_bytes)
    end
end

"""
    _with_input_evaluator(stage, inp::InputFile, nworkers, memory_limit_bytes, newton_below, min_iterations = 0)

`stage(make)` for the evaluator factory `make` of `inp`, after the refusals of `gradient_from_input`. The SCF may
take the input's `max_iterations`, but at least `min_iterations`. A building block of the `_from_input` runs of
other modules, not an interface for users.
"""
function _with_input_evaluator(stage::F, inp::Input.InputFile, nworkers::Int, memory_limit_bytes::Int, newton_below::Float64, min_iterations::Int = 0) where {F}
    nworkers >= 1 || throw(ArgumentError(@msg("geometry: nworkers must be at least 1, got $(nworkers)")))
    mol = Input.molecule(inp)
    bs = build_basis(mol, inp.basis)
    Gradients._check_gradient_input(inp, mol, bs)
    options = SCF._input_options(Float64, inp, bs.nao, nworkers, memory_limit_bytes, false; newton_below, min_iterations)
    plan = SCF._input_plan(inp, mol, bs, Logger(devnull, devnull; verbosity = Silent), false)
    return _input_path(stage, plan, inp, bs, options, nworkers, memory_limit_bytes)
end

# The log file of the run, as the oracle names it: the input's `output` setting or `<input>.log`.
_log_file(path::AbstractString, inp::Input.InputFile, output::Nothing) = log_path(path, inp.output)
_log_file(path::AbstractString, inp::Input.InputFile, output::AbstractString) = log_path(path, String(output))

function _write_band(file::AbstractString, mol::Molecule, res::NEBResult)
    open(file, "w") do io
        for k in eachindex(res.images)
            write_xyz(io, _moved_atoms(mol, res.images[k]); comment = "NEB Image E=" * fmt_fixed(res.energies[k], 1, 8))
        end
    end
    return nothing
end

"""
    optimize_from_input(path; output = nothing, optimizer = RICOptimizer{Float64}(),
                        options = OptimizationOptions{Float64}(), nworkers = 1,
                        memory_limit_bytes = 512_000_000) -> OptimizationResult

Minimize the energy of the molecule of the input file `path` with the method, basis set and SCF settings
the input names, by `optimizer` and `options`, subject to its `freeze_atom`, `freeze_bond`, `freeze_angle`
and `freeze_dihedral` constraints. The energy and gradient come from an [`Evaluator`](@ref
QuantumEngine.Gradients.Evaluator) of the input's method on the exact or density-fitted J/K path it asks
for, whose SCF starts from the density of the previous step. The inputs the gradient does not
differentiate throw `NotImplemented` before any SCF, as for [`gradient_from_input`](@ref
QuantumEngine.Gradients.gradient_from_input).

The log, one [`write_opt_line`](@ref) per step, goes to the file named by the input's `output` setting or
`output` (`<input>.log` by default), and the xyz frames of the steps to the same name with the extension
`.xyz`; the oracle writes the same log and no trajectory. A run
whose log or trajectory would overwrite the input file throws an `ArgumentError` before it starts.
"""
function optimize_from_input(
        path::AbstractString; output::Union{Nothing, AbstractString} = nothing, optimizer = RICOptimizer{Float64}(),
        options::OptimizationOptions{Float64} = OptimizationOptions{Float64}(), nworkers::Integer = 1,
        memory_limit_bytes::Integer = 512_000_000,
    )
    inp = Input.parse_input(path).input
    mol = Input.molecule(inp)
    constraints = Constraint{Float64}[Constraint(c, mol) for c in inp.constraints]
    logfile = _log_file(path, inp, output)
    trajectory = output_base(logfile) * ".xyz"
    check_outputs(path, (logfile, trajectory))
    mem = Int(memory_limit_bytes)
    return open(logfile, "w") do log
        open(trajectory, "w") do traj
            _with_input_evaluator(inp, Int(nworkers), mem, 0.0) do make
                optimize(make(), mol; optimizer, constraints, options, log, trajectory = traj, memory_limit_bytes = mem)
            end
        end
    end
end

"""
    neb_from_input(path; output = nothing, nworkers = 1, memory_limit_bytes = 512_000_000) -> NEBResult

The nudged elastic band between the `geometry` and the `product_geometry` of the input file `path`, with the
input's `neb_images`, `neb_k` and `climbing_image`, the oracle's 30 steps of 0.1 ([`NEBOptions`](@ref)) and
the method, basis set and SCF settings of the input. Each interior image has its own
[`Evaluator`](@ref QuantumEngine.Gradients.Evaluator), so the images are evaluated as tasks and each SCF
starts from the density of its image's previous step; an open-shell band turns the SCF's Newton-CG switch on
(`newton_below = 1e-2`). Throws an `ArgumentError` when the input has no `product_geometry` block.

The final band is written to the log file's base name with the extension `.neb.xyz`, one frame per image
with the comment `NEB Image E=<energy>`, as the oracle writes it. A band file that would overwrite the input
file throws an `ArgumentError` before the run.
"""
function neb_from_input(
        path::AbstractString; output::Union{Nothing, AbstractString} = nothing, nworkers::Integer = 1,
        memory_limit_bytes::Integer = 512_000_000,
    )
    inp = Input.parse_input(path).input
    isempty(inp.product_atoms) && throw(ArgumentError(@msg("geometry: neb_from_input needs a product_geometry block in $(path)")))
    reactant = Input.molecule(inp)
    product = Molecule(inp.product_atoms; charge = inp.charge, multiplicity = inp.multiplicity)
    nimages = inp.neb_images
    nimages >= 3 || throw(ArgumentError(@msg("geometry: a band needs at least 3 images, got $(nimages)")))
    band = output_base(_log_file(path, inp, output)) * ".neb.xyz"
    check_outputs(path, (band,))
    newton = inp.multiplicity > 1 ? NEB_NEWTON_BELOW : 0.0
    mem = Int(memory_limit_bytes)
    res = _with_input_evaluator(inp, Int(nworkers), mem, newton) do make
        evaluators = [make() for _ in 1:(nimages - 2)]
        neb(evaluators, reactant, product; nimages, k = inp.neb_k, climbing = inp.climbing_image, memory_limit_bytes = mem)
    end
    _write_band(band, reactant, res)
    return res
end
