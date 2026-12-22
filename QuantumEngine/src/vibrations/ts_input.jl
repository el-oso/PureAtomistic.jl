# The library path of the transition-state search and of the reaction path of an input file. They live here and
# not in `Geometry` because the exact Hessian they start from is this module's.

# The Hessian evaluator of `saddle_point` and `irc` on the SCF evaluator `ev`.
_exact_hessian_of(ev::Evaluator) = m -> hessian(ev, m; dipole = false).hessian

# The Newton-CG switch of the SCF: on for an open-shell molecule, as for the band of `neb_from_input`.
_ts_newton_below(inp::Input.InputFile) = inp.multiplicity > 1 ? NEB_NEWTON_BELOW : 0.0

# Checked before a run opens its outputs, which would empty the files of an earlier run.
_check_start_hessian(hessian::Symbol) = hessian in (:exact, :model) ||
    throw(ArgumentError(@msg("vibrations: hessian must be :exact or :model, got :$(hessian)")))

_irc_direction(d::Input.IRCDirection) = d === Input.Forward ? :forward : d === Input.Backward ? :backward : :both

"""
    ts_from_input(path; output = nothing, hessian = :exact, options = nothing, nworkers = 1,
                  memory_limit_bytes = 512_000_000) -> SaddleResult

The transition-state search ([`saddle_point`](@ref QuantumEngine.Geometry.saddle_point)) of the input file `path`,
whose run mode is `ts`: from the input's geometry, with its method, basis set and SCF settings and subject to its
`freeze_atom`, `freeze_bond`, `freeze_angle` and `freeze_dihedral` constraints. With `hessian = :exact` the search
starts from the exact SCF Hessian ([`hessian`](@ref)) of the start geometry, for an input with Hartree–Fock and
no density fitting; any other method throws `NotImplemented` before any SCF. With `hessian = :model` it starts from the
simplified Lindh model, for every method that has a gradient. `options = nothing` stands for the default
[`OptimizationOptions`](@ref QuantumEngine.Geometry.OptimizationOptions) with the input's `max_iterations` as `max_steps`,
as in the oracle. The SCF of each step starts from the density of the previous one; for an open-shell molecule its
Newton-CG switch is on (`newton_below = 1e-2`).

The log, one [`write_opt_line`](@ref QuantumEngine.Geometry.write_opt_line) per step, goes to the file named by the
input's `output` setting or `output` (`<input>.log` by default), and the xyz frames of the steps to the same name with
the extension `.xyz`; the oracle writes no trajectory.

Throws an `ArgumentError` before the run for another run mode, for another `hessian` and when an output is the input file.
"""
function ts_from_input(
        path::AbstractString; output::Union{Nothing, AbstractString} = nothing, hessian::Symbol = :exact,
        options::Union{Nothing, OptimizationOptions{Float64}} = nothing, nworkers::Integer = 1,
        memory_limit_bytes::Integer = 512_000_000,
    )
    _check_start_hessian(hessian)
    inp = Input.parse_input(path).input
    logfile = log_path(path, isnothing(output) ? inp.output : String(output))
    trajectory = output_base(logfile) * ".xyz"
    check_outputs(path, (logfile, trajectory))
    inp.run_mode === Input.TransitionState ||
        throw(ArgumentError(@msg("vibrations: ts_from_input needs an input with `run ts`, got $(path)")))
    mol = Input.molecule(inp)
    constraints = Constraint{Float64}[Constraint(c, mol) for c in inp.constraints]
    opts = isnothing(options) ? OptimizationOptions{Float64}(; max_steps = inp.max_iterations) : options
    mem = Int(memory_limit_bytes)
    return _with_input_evaluator(inp, Int(nworkers), mem, _ts_newton_below(inp)) do make
        ev = make()
        hessian === :exact && _check_scf_hessian(ev.method)
        open(logfile, "w") do log
            open(trajectory, "w") do traj
                saddle_point(ev, _exact_hessian_of(ev), mol; hessian, constraints, options = opts, log, trajectory = traj, memory_limit_bytes = mem)
            end
        end
    end
end

"""
    irc_from_input(path; output = nothing, rule = :quadratic, hessian = :exact, nworkers = 1, memory_limit_bytes = 512_000_000)
        -> IRCResult

The intrinsic reaction coordinate ([`irc`](@ref QuantumEngine.Geometry.irc)) of the input file `path`, whose run mode is
`irc` and whose geometry is the transition state, with the input's `irc_step_size`, `irc_max_points` and
`irc_direction` and its method, basis set and SCF settings. `rule` is the step rule of `irc`, `:euler` the oracle's. `hessian` is as for [`ts_from_input`](@ref). Each branch has
its own evaluator, so no SCF state is shared between branches.

The path goes to `<name>_irc_path.xyz` and its profile to `<name>_irc_profile.csv`, `<name>` the log's name (the input's
`output` setting or `output`, `<input>.log` by default) without its extension, in the oracle's formats. No log is written.

Throws an `ArgumentError` before the run for another run mode, for another `hessian`, for an input with constraints, which `irc` does not
take, and when an output is the input file.
"""
function irc_from_input(
        path::AbstractString; output::Union{Nothing, AbstractString} = nothing, rule::Symbol = :quadratic,
        hessian::Symbol = :exact, nworkers::Integer = 1, memory_limit_bytes::Integer = 512_000_000,
    )
    _check_start_hessian(hessian)
    inp = Input.parse_input(path).input
    base = output_base(log_path(path, isnothing(output) ? inp.output : String(output)))
    xyz, csv = base * "_irc_path.xyz", base * "_irc_profile.csv"
    check_outputs(path, (xyz, csv))
    inp.run_mode === Input.IRC ||
        throw(ArgumentError(@msg("vibrations: irc_from_input needs an input with `run irc`, got $(path)")))
    isempty(inp.constraints) ||
        throw(ArgumentError(@msg("vibrations: irc_from_input takes no constraints, got $(length(inp.constraints)) in $(path)")))
    mol = Input.molecule(inp)
    res = _with_input_evaluator(inp, Int(nworkers), Int(memory_limit_bytes), _ts_newton_below(inp)) do make
        ev = make()
        hessian === :exact && _check_scf_hessian(ev.method)
        irc(
            ev, _exact_hessian_of(ev), mol; rule, hessian, step = inp.irc_step_size, max_points = inp.irc_max_points,
            direction = _irc_direction(inp.irc_direction), branch_evaluator = make,
        )
    end
    open(io -> write_irc_xyz(io, res, mol), xyz, "w")
    open(io -> write_irc_csv(io, res), csv, "w")
    return res
end
