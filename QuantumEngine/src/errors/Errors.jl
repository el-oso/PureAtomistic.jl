"""
    QuantumEngine.Errors

The error types of QuantumEngine and the record of a lenient-mode warning. Each `showerror` method
prints the message after a prefix that names its kind (`input:`, `basis:`, `scf:`, …). Messages are
`String`s built at the throw site; `@msg` builds an interpolated one.
"""
module Errors

using StrictMode: @strict_policy

# The text of one interpolated message part. A part of any other type is a `MethodError` when the
# message is built. Each method is a single concrete call, so a message builds without boxing.
_part(x::String) = x
_part(x::SubString{String}) = String(x)
_part(x::Symbol) = String(x)
_part(x::Char) = String([x])
_part(x::Bool) = x ? "true" : "false"
_part(x::Integer) = string(x)
_part(x::Float64) = string(x)

"""
    @msg("text \$(x) text")

Build an error or warning message as a `String`. Each interpolated part goes through a method of
`Errors._part`, defined for `String`, `SubString{String}`, `Symbol`, `Char`, `Bool`, any `Integer` and
`Float64`; the printed text is that of ordinary interpolation. Write the call with parentheses, as
a macro argument inside a call would otherwise take the arguments that follow it. A string with no
interpolation is returned as it is.
"""
macro msg(ex)
    ex isa String && return ex
    (ex isa Expr && ex.head === :string) || throw(ArgumentError("@msg: expected a string literal"))
    parts = Any[ex.args[i] isa String ? ex.args[i] : Expr(:call, GlobalRef(@__MODULE__, :_part), esc(ex.args[i])) for i in eachindex(ex.args)]
    return Expr(:call, GlobalRef(Base, :string), parts...)
end

"""
    QuantumEngineError <: Exception

The supertype of every error QuantumEngine throws besides `ArgumentError`.
"""
abstract type QuantumEngineError <: Exception end

"""
    InputError(source, line, msg)

An input file `source` is invalid at line `line`; `line == 0` when the error has no line (a
structured input, or the file as a whole). Prints `input: <source>:<line>: <msg>`, or
`input: <source>: <msg>` for line 0.
"""
struct InputError <: QuantumEngineError
    source::String
    line::Int
    msg::String
    InputError(source::AbstractString, line::Integer, msg::AbstractString) = new(source, line, String(msg))
end

"""
    BasisError(msg)

A basis set cannot be read or has no shells for an element. Prints `basis: <msg>`.
"""
struct BasisError <: QuantumEngineError
    msg::String
    BasisError(msg::AbstractString) = new(String(msg))
end

"""
    SCFNotConverged(msg)

A self-consistent field iteration did not converge. Prints `scf: <msg>`.
"""
struct SCFNotConverged <: QuantumEngineError
    msg::String
    SCFNotConverged(msg::AbstractString) = new(String(msg))
end

"""
    SCFCancelled(msg)

A self-consistent field run was cancelled by its caller. Prints `scf: <msg>`.
"""
struct SCFCancelled <: QuantumEngineError
    msg::String
    SCFCancelled(msg::AbstractString) = new(String(msg))
end

"""
    OptimizationFailed(msg)

A geometry optimization did not converge or cannot continue. Prints `optimization: <msg>`.
"""
struct OptimizationFailed <: QuantumEngineError
    msg::String
    OptimizationFailed(msg::AbstractString) = new(String(msg))
end

"""
    NotImplemented(section, msg)

A requested feature is not built. `section` names the specification section that describes it,
and `msg` the request and, where relevant, the oracle behavior it replaces. Prints
`not implemented (<section>): <msg>`.

It is a different binding from TypeContracts' trait type of the same name.
"""
struct NotImplemented <: QuantumEngineError
    section::String
    msg::String
    NotImplemented(section::AbstractString, msg::AbstractString) = new(section, String(msg))
end

"""
    FunctionalUnavailable(name, missing, steps)

The method `name` (a `Symbol`) needs parts that QuantumEngine does not have yet: `missing` lists
them (a `Vector{String}`) and `steps` names the step-05 task that adds them, or says that none does.
Prints `dft: method <name> needs <missing, comma-separated> (<steps>)`.
"""
struct FunctionalUnavailable <: QuantumEngineError
    name::Symbol
    missing::Vector{String}
    steps::String
    FunctionalUnavailable(name::Symbol, missing::Vector{String}, steps::AbstractString) = new(name, missing, String(steps))
end

"""
    JSONSyntaxError(position, what)

JSON text is invalid: `position` is the 1-based byte index of the first byte the reader cannot
accept, and `what` says why. Prints `json: invalid JSON at byte position <position>: <what>`.
"""
struct JSONSyntaxError <: QuantumEngineError
    position::Int
    what::String
    JSONSyntaxError(position::Integer, what::AbstractString) = new(position, what)
end

"""
    NumericalError(msg)

A computation produced a non-finite or otherwise unusable value. Prints `numerical: <msg>`.
"""
struct NumericalError <: QuantumEngineError
    msg::String
    NumericalError(msg::AbstractString) = new(String(msg))
end

"""
    InputWarning(source, line, case, msg)

The record of one input that lenient mode accepted where strict mode throws an `InputError`:
the file `source`, the line `line` (0 when there is none), the `case` that names the accepted
behavior, and the message. It is not an exception; `show` prints it as the `InputError` with the
same source, line and message is shown: `input: <source>:<line>: <msg>`, or
`input: <source>: <msg>` for line 0.
"""
struct InputWarning
    source::String
    line::Int
    case::Symbol
    msg::String
    InputWarning(source::AbstractString, line::Integer, case::Symbol, msg::AbstractString) =
        new(source, line, case, String(msg))
end

# `<source>:<line>: ` or, for line 0, `<source>: `.
function _write_location(io::Base.IO, source::String, line::Int)
    write(io, source)
    if line != 0
        write(io, ":")
        print(io, line)
    end
    write(io, ": ")
    return nothing
end

# The methods below write one piece per call: a varargs `print(io, a, b, …)` boxes its arguments.
function Base.showerror(io::Base.IO, e::InputError)
    write(io, "input: ")
    _write_location(io, e.source, e.line)
    write(io, e.msg)
    return nothing
end

function Base.showerror(io::Base.IO, e::BasisError)
    write(io, "basis: ")
    write(io, e.msg)
    return nothing
end

function Base.showerror(io::Base.IO, e::SCFNotConverged)
    write(io, "scf: ")
    write(io, e.msg)
    return nothing
end

function Base.showerror(io::Base.IO, e::SCFCancelled)
    write(io, "scf: ")
    write(io, e.msg)
    return nothing
end

function Base.showerror(io::Base.IO, e::OptimizationFailed)
    write(io, "optimization: ")
    write(io, e.msg)
    return nothing
end

function Base.showerror(io::Base.IO, e::NotImplemented)
    write(io, "not implemented (")
    write(io, e.section)
    write(io, "): ")
    write(io, e.msg)
    return nothing
end

function Base.showerror(io::Base.IO, e::FunctionalUnavailable)
    write(io, "dft: method ")
    write(io, e.name)
    write(io, " needs ")
    for i in eachindex(e.missing)
        i == firstindex(e.missing) || write(io, ", ")
        write(io, e.missing[i])
    end
    write(io, " (")
    write(io, e.steps)
    write(io, ")")
    return nothing
end

function Base.showerror(io::Base.IO, e::JSONSyntaxError)
    write(io, "json: invalid JSON at byte position ")
    print(io, e.position)
    write(io, ": ")
    write(io, e.what)
    return nothing
end

function Base.showerror(io::Base.IO, e::NumericalError)
    write(io, "numerical: ")
    write(io, e.msg)
    return nothing
end

function Base.show(io::Base.IO, w::InputWarning)
    write(io, "input: ")
    _write_location(io, w.source, w.line)
    write(io, w.msg)
    return nothing
end

export @msg, QuantumEngineError, InputError, BasisError, SCFNotConverged, SCFCancelled, OptimizationFailed,
    NotImplemented, FunctionalUnavailable, NumericalError, InputWarning, JSONSyntaxError


# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
