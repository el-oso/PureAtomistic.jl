# The run of a command: the input function of its run mode, the text of an error and the exit code.

"""
    exit_code(e::Exception) -> Int

The exit code of the command line for the error `e`: 1 for the input, the command line and the files, 2 for a calculation that failed,
3 for what is not implemented. The error of a step of an optimization or of a dynamics run has the code of its cause when that is 1
or 3, else 2. Any other type is a defect of the program and gives 1.
"""
function exit_code(@nospecialize(e::Exception))
    (e isa NotImplemented || e isa FunctionalUnavailable) && return 3
    (e isa SCFNotConverged || e isa SCFCancelled || e isa OptimizationFailed || e isa NumericalError) && return 2
    e isa MDStepError && return exit_code(e.cause)
    e isa OptimizationStepError && return exit_code(e.cause)
    return 1
end

# The types of an error that ends in one line; any other is a defect and is rethrown.
const _Reported = Union{
    ArgumentError, InputError, BasisError, JSONSyntaxError, SCFNotConverged, SCFCancelled, OptimizationFailed, NumericalError, NotImplemented,
    FunctionalUnavailable, SystemError, Base.IOError, MDStepError, OptimizationStepError,
}

# The message of `e`, or "" for a type that is a defect of the program. `showerror` is called on each concrete type, since a
# call on an `Exception` is a runtime dispatch.
function _error_text(@nospecialize(e::Exception))
    io = IOBuffer()
    if e isa ArgumentError
        m = e.msg
        m isa String || return ""
        write(io, m)
    elseif e isa InputError
        showerror(io, e)
    elseif e isa BasisError
        showerror(io, e)
    elseif e isa JSONSyntaxError
        showerror(io, e)
    elseif e isa SCFNotConverged
        showerror(io, e)
    elseif e isa SCFCancelled
        showerror(io, e)
    elseif e isa OptimizationFailed
        showerror(io, e)
    elseif e isa NumericalError
        showerror(io, e)
    elseif e isa NotImplemented
        showerror(io, e)
    elseif e isa FunctionalUnavailable
        showerror(io, e)
    elseif e isa SystemError
        write(io, @msg("io: $(e.prefix): $(Libc.strerror(e.errnum))"))
    elseif e isa Base.IOError
        write(io, @msg("io: $(e.msg)"))
    elseif e isa MDStepError
        cause = _error_text(e.cause)
        isempty(cause) && return ""
        write(io, @msg("dynamics: step $(e.step) failed: $(cause)"))
    elseif e isa OptimizationStepError
        cause = _error_text(e.cause)
        isempty(cause) && return ""
        showerror(io, e.failure)
        write(io, ": ")
        write(io, cause)
    else
        return ""
    end
    return String(take!(io))
end

function _write_error_line(text::String)
    write(Core.stderr, text)
    write(Core.stderr, "\n")
    return nothing
end

# The options that a run takes beside the input file. The input functions read the settings from the file themselves, so an option that
# changes one is refused, not dropped.
const _RUN_OPTIONS = ["analytical-hessian", "sumviz", "resolution", "output", "memory-limit"]

function _check_options(a::Arguments)
    for name in a.given
        name in _RUN_OPTIONS || throw(NotImplemented("17-cli-build", @msg("--$(name): give this setting in the input file")))
    end
    return nothing
end

# The log of a report run, whose name gives that of the report beside it: from --output, or the log of the input file.
function _report_log(a::Arguments)
    out = a.output
    isnothing(out) && return log_path(a.file, Input.parse_input(a.file).input.output)
    ext = a.command === :aimext ? ".ext" : ".int"
    base = output_base(out)
    base * ext == out || throw(ArgumentError(@msg("cli: the report of `$(a.command)` is a file `*$(ext)`, got --output `$(out)`")))
    return base * ".log"
end

# One function for each kind of run, called with concrete arguments: each returns the exit code.
@noinline function _run_reports(a::Arguments, nworkers::Int, memory_limit_bytes::Int)
    what = a.command === :aimext ? :ext : a.command === :aimint ? :int : :qtaim
    analysis_from_input(a.file; output = _report_log(a), resolution = something(a.resolution, 0.15), what = (what,), nworkers, memory_limit_bytes)
    return 0
end
@noinline _run_point(path::String, nworkers::Int, memory_limit_bytes::Int) =
    (analysis_from_input(path; what = (), nworkers, memory_limit_bytes); 0)
@noinline _run_oniom(path::String, nworkers::Int, memory_limit_bytes::Int) = (oniom_from_input(path; nworkers, memory_limit_bytes); 0)
@noinline _run_oniom_optimize(path::String, nworkers::Int, memory_limit_bytes::Int) =
    _converged(oniom_optimize_from_input(path; nworkers, memory_limit_bytes).converged)
@noinline _run_optimize(path::String, nworkers::Int, memory_limit_bytes::Int) =
    _converged(optimize_from_input(path; nworkers, memory_limit_bytes).converged)
@noinline _run_ts(path::String, nworkers::Int, memory_limit_bytes::Int) = _converged(ts_from_input(path; nworkers, memory_limit_bytes).converged)
@noinline _run_freq(path::String, nworkers::Int, memory_limit_bytes::Int) = (freq_from_input(path; nworkers, memory_limit_bytes); 0)
@noinline _run_md(path::String, nworkers::Int, memory_limit_bytes::Int) = (md_from_input(path; nworkers, memory_limit_bytes); 0)
@noinline _run_tddft(path::String, nworkers::Int, memory_limit_bytes::Int) = (tddft_from_input(path; nworkers, memory_limit_bytes); 0)
@noinline _run_spectroscopy(path::String, nworkers::Int, memory_limit_bytes::Int) =
    (spectroscopy_from_input(path; nworkers, memory_limit_bytes); 0)
@noinline _run_bsse(path::String, nworkers::Int, memory_limit_bytes::Int) = (bsse_from_input(path; nworkers, memory_limit_bytes); 0)

# A band takes a fixed number of steps and a path a largest number of points; neither promises to end by itself.
@noinline function _run_neb(path::String, nworkers::Int, memory_limit_bytes::Int)
    neb_from_input(path; nworkers, memory_limit_bytes).converged || _write_error_line("warning: the band is not converged")
    return 0
end
@noinline function _run_irc(path::String, nworkers::Int, memory_limit_bytes::Int)
    :max_points in irc_from_input(path; nworkers, memory_limit_bytes).reasons && _write_error_line("warning: a branch of the path ends at its last point, not at a minimum")
    return 0
end

function _converged(converged::Bool)
    converged || _write_error_line("optimization: not converged after the last step")
    return converged ? 0 : 2
end

# Runs the input file by the function of its run mode, or of `md` when `dynamics` is set.
function _run_file(path::String, dynamics::Bool, nworkers::Int, memory_limit_bytes::Int)
    inp = Input.parse_input(path).input
    (inp.export_molden || inp.export_wfx) && throw(NotImplemented("17-cli-build", "the settings `export_molden` and `export_wfx`"))
    mode = dynamics ? Input.MolecularDynamics : inp.run_mode
    if mode === Input.SinglePoint
        isnothing(inp.oniom) || return _run_oniom(path, nworkers, memory_limit_bytes)
        return _run_point(path, nworkers, memory_limit_bytes)
    elseif mode === Input.Optimization
        isnothing(inp.oniom) || return _run_oniom_optimize(path, nworkers, memory_limit_bytes)
        return _run_optimize(path, nworkers, memory_limit_bytes)
    end
    mode === Input.QTAIM && return _run_reports(Arguments(; command = :aimqb, file = path), nworkers, memory_limit_bytes)
    mode === Input.TransitionState && return _run_ts(path, nworkers, memory_limit_bytes)
    mode === Input.NEB && return _run_neb(path, nworkers, memory_limit_bytes)
    mode === Input.IRC && return _run_irc(path, nworkers, memory_limit_bytes)
    (mode === Input.Frequency || mode === Input.OptFreq) && return _run_freq(path, nworkers, memory_limit_bytes)
    mode === Input.MolecularDynamics && return _run_md(path, nworkers, memory_limit_bytes)
    mode === Input.TDDFT && return _run_tddft(path, nworkers, memory_limit_bytes)
    mode === Input.Spectroscopy && return _run_spectroscopy(path, nworkers, memory_limit_bytes)
    mode === Input.BSSE && return _run_bsse(path, nworkers, memory_limit_bytes)
    (mode === Input.Bands || mode === Input.DOS) && throw(NotImplemented("15-planewaves", "the run modes `bands` and `dos`"))
    mode === Input.NMR && throw(NotImplemented("24 magnetic properties", "the run mode `nmr`"))
    throw(NotImplemented("13-analysis", "the run mode `nbo`"))
end

# Runs the command `a` and returns its exit code.
function _run(a::Arguments)
    if a.command === :version || a.command === :help
        write(Core.stdout, a.command === :help ? usage(a.topic) : "quantum_engine " * VERSION * "\n")
        return 0
    end
    _check_options(a)
    nworkers = Threads.nthreads()
    memory_limit_bytes = something(a.memory_limit, 512_000_000)
    a.command in _RUNS && return _run_file(a.file, a.command === :md, nworkers, memory_limit_bytes)
    return _run_reports(a, nworkers, memory_limit_bytes)
end

"""
    run_command(args::Vector{String}) -> Cint

Run the command line `args` ([`parse_arguments`](@ref)) and return its exit code ([`exit_code`](@ref)): 0, 1 for the input, 2 for a
calculation that failed or an optimization that did not converge, 3 for what is not implemented. The run is the function of the input's run
mode, with one worker per thread of Julia; it writes its log beside the input. An error is one line on standard error. An error of a type
that the package does not throw is a defect and leaves the function with its backtrace.
"""
function run_command(args::Vector{String})
    try
        return Cint(_run(parse_arguments(args)))
    catch e
        e isa _Reported || rethrow()
        text = _error_text(e)
        isempty(text) && rethrow()
        _write_error_line(text)
        return Cint(exit_code(e))
    end
end
