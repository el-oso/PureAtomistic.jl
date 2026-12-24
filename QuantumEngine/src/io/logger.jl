"""
    Verbosity

The output levels `Silent < Low < Normal < High`. A line of level `level` is written when the
logger's verbosity is at least `level`.
"""
@enum Verbosity Silent = 0 Low = 1 Normal = 2 High = 3

@doc "`Silent::Verbosity`: the lowest level; a logger at `Silent` writes only the lines of level `Silent`." Silent
@doc "`Low::Verbosity`: the level of input verbosity 0." Low
@doc "`Normal::Verbosity`: the level of input verbosity 1." Normal
@doc "`High::Verbosity`: the highest level, that of input verbosity 2 or more." High

"""
    verbosity_from_input(v::Integer) -> Verbosity

The logger level of the input keyword `verbosity`, as the oracle maps it: 0 is `Low`, 1 is
`Normal` and 2 or more is `High`. Throws an `ArgumentError` for a negative `v`.
"""
function verbosity_from_input(v::Integer)
    v >= 0 || throw(ArgumentError(@msg("io: verbosity must be ≥ 0, got $(v)")))
    return v == 0 ? Low : v == 1 ? Normal : High
end

"""
    Logger{A<:Base.IO, B<:Base.IO}

The output of a run: every line goes to the stream `out` (standard output in a run) and to the
log stream `log`, and both are flushed after each line.

    Logger(out, log; verbosity = Normal)

builds a logger that writes the lines of level `verbosity` and below. Pass `devnull` as `log`
for a run without a log file.
"""
struct Logger{A <: Base.IO, B <: Base.IO}
    out::A
    log::B
    verbosity::Verbosity
end

Logger(out::Base.IO, log::Base.IO; verbosity::Verbosity = Normal) = Logger(out, log, verbosity)

function _write_line(io::Base.IO, msg::AbstractString)
    write(io, msg)
    write(io, '\n')
    flush(io)
    return nothing
end

"""
    log_print(lg::Logger, level::Verbosity, msg::AbstractString) -> nothing

Writes the line `msg` to both streams of `lg` when `lg.verbosity >= level`, and flushes them.
"""
function log_print(lg::Logger, level::Verbosity, msg::AbstractString)
    lg.verbosity >= level || return nothing
    _write_line(lg.out, msg)
    _write_line(lg.log, msg)
    return nothing
end

"""
    log_success(lg::Logger, msg::AbstractString) -> nothing

Writes `"✓ " * msg` at level `Normal`.
"""
log_success(lg::Logger, msg::AbstractString) = log_print(lg, Normal, "✓ " * msg)

"""
    log_warning(lg::Logger, msg::AbstractString) -> nothing

Writes `"⚠ Warning: " * msg` at level `Normal`.
"""
log_warning(lg::Logger, msg::AbstractString) = log_print(lg, Normal, "⚠ Warning: " * msg)

"""
    log_error(lg::Logger, msg::AbstractString) -> nothing

Writes `"❌ Error: " * msg` at level `Low`.
"""
log_error(lg::Logger, msg::AbstractString) = log_print(lg, Low, "❌ Error: " * msg)

"""
    log_heading(lg::Logger, title::AbstractString) -> nothing

Writes `title` in upper case in a double-lined box, with a blank line before and after, at level
`Normal`. The box is `ncodeunits(title) + 4` characters wide inside: the oracle counts the bytes
of the title.
"""
log_heading(lg::Logger, title::AbstractString) = (log_box(lg, uppercase(title)); log_print(lg, Normal, ""))

"""
    log_box(lg::Logger, text::AbstractString) -> nothing

Writes a blank line and `text` as it is in the box of [`log_heading`](@ref) at level `Normal`.
"""
function log_box(lg::Logger, text::AbstractString)
    line = "═"^(ncodeunits(text) + 4)
    log_print(lg, Normal, "\n╔" * line * "╗")
    log_print(lg, Normal, "║  " * text * "  ║")
    log_print(lg, Normal, "╚" * line * "╝")
    return nothing
end

"""
    log_section(lg::Logger, title::AbstractString) -> nothing

Writes a blank line, `title`, a line of `-` as long as `title` has bytes, and a blank line, at
level `Normal`.
"""
function log_section(lg::Logger, title::AbstractString)
    log_print(lg, Normal, "\n" * title)
    log_print(lg, Normal, "-"^ncodeunits(title) * "\n")
    return nothing
end

"""
    print_atom_table(lg::Logger, atoms::AbstractVector{<:Atom}) -> nothing

Writes the oracle's atom table at level `Normal`: a header line, a rule, one row per atom with
its number (counting from 1 in iteration order), its symbol and its position in bohr and in Å,
and a blank line.
"""
function print_atom_table(lg::Logger, atoms::AbstractVector{<:Atom})
    log_print(
        lg, Normal,
        "  Atom         X [Bohr]       Y [Bohr]       Z [Bohr]      X [Ang]        Y [Ang]        Z [Ang]",
    )
    log_print(lg, Normal, "  " * "─"^95)
    for (i, a) in enumerate(atoms)
        row = "  " * fmt_int(i, 2) * " " * fmt_str(a.symbol, 4)
        for c in a.position
            row *= "   " * fmt_fixed(c, 12, 8)
        end
        for c in a.position
            row *= "   " * fmt_fixed(c * oftype(c, BOHR_TO_ANGSTROM), 12, 8)
        end
        log_print(lg, Normal, row)
    end
    log_print(lg, Normal, "")
    return nothing
end

"""
    print_total_energy(lg::Logger, e::Real) -> nothing

Writes the oracle's final energy line, `"  Total Energy:  "`, `e` in Hartree as `{:20.12}` and
`" Hartree"`, at level `Normal`.
"""
print_total_energy(lg::Logger, e::Real) =
    log_print(lg, Normal, "  Total Energy:  " * fmt_fixed(e, 20, 12) * " Hartree")

"""
    log_run_end(lg::Logger, files::Vector{String}, nworkers::Int) -> nothing

Writes the last lines of a run at level `Normal`: the number of worker threads it was given and the `files` it wrote beside the log.
"""
function log_run_end(lg::Logger, files::Vector{String}, nworkers::Int)
    log_print(lg, Normal, "  Worker threads: " * fmt_int(nworkers, 0))
    for file in files
        log_success(lg, "Wrote " * file)
    end
    return nothing
end

"""
    log_final_results(lg::Logger, e::Real, files::Vector{String}, nworkers::Int) -> nothing
    log_final_results(lg::Logger, e::Real, atoms::AbstractVector{<:Atom}, files::Vector{String}, nworkers::Int) -> nothing

Writes the heading of the final results, the total energy `e` in Hartree ([`print_total_energy`](@ref)), with `atoms` the oracle's table of the final
coordinates ([`print_atom_table`](@ref)), and the last lines of the run ([`log_run_end`](@ref)).
"""
function log_final_results(lg::Logger, e::Real, files::Vector{String}, nworkers::Int)
    log_heading(lg, "Final Results")
    print_total_energy(lg, e)
    log_run_end(lg, files, nworkers)
    return nothing
end
function log_final_results(lg::Logger, e::Real, atoms::AbstractVector{<:Atom}, files::Vector{String}, nworkers::Int)
    log_heading(lg, "Final Results")
    print_total_energy(lg, e)
    log_print(lg, Normal, "")
    log_section(lg, "Final Coordinates (Bohr/Angstrom)")
    print_atom_table(lg, atoms)
    log_run_end(lg, files, nworkers)
    return nothing
end

"""
    report_optimization_step(lg::Logger, step::Integer, e::Real, gnorm::Real) -> nothing

Writes the oracle's geometry-optimization line `"[OPT] Step {:3}: E = {:17.10} |grad| = {:.3e}"`
for step `step`, energy `e` and gradient norm `gnorm`, at level `Normal`.
"""
report_optimization_step(lg::Logger, step::Integer, e::Real, gnorm::Real) = log_print(
    lg, Normal, "[OPT] Step " * fmt_int(step, 3) * ": E = " * fmt_fixed(e, 17, 10) * " |grad| = " * fmt_exp(gnorm, 3)
)

"""
    is_path_separator(b::UInt8) -> Bool

Whether the code unit `b` separates path components, as for `basename`: `/`, and on Windows also
`\\`. In UTF-8 these bytes occur only as those characters, so a path can be scanned byte by byte.
"""
is_path_separator(b::UInt8) = b == UInt8('/') || (Sys.iswindows() && b == UInt8('\\'))

# The path `path` without its extension, as Rust's `Path::with_extension("")` strips it from a
# path that has a file name: the extension starts at the last `.` of the file name, except at the
# file name's first character (`.hidden` has none). A path with no file name (empty, ending in a
# separator, or with last component `.` or `..`) throws. The scan reads bytes: `splitext`
# boxes (a runtime tuple index).
function _without_extension(path::AbstractString)
    s = String(path)
    n = ncodeunits(s)
    start = n + 1
    while start > 1 && !is_path_separator(codeunit(s, start - 1))
        start -= 1
    end
    len = n - start + 1
    if len == 0 || (codeunit(s, n) == UInt8('.') && (len == 1 || (len == 2 && codeunit(s, start) == UInt8('.'))))
        throw(ArgumentError(@msg("io: path has no file name: $(repr(path))")))
    end
    for k in n:-1:(start + 1)
        codeunit(s, k) == UInt8('.') && return String(SubString(s, 1, k - 1))
    end
    return s
end

"""
    log_path(input_path::AbstractString, output::Union{Nothing, String}) -> String

The log file of a run: `output` when the input names one, else `input_path` with its extension
replaced by `.log` (or `.log` appended when it has none), next to the input. Throws an
`ArgumentError` when `output` is `nothing` and `input_path` has no file name.
"""
log_path(input_path::AbstractString, output::Union{Nothing, String}) =
    isnothing(output) ? _without_extension(input_path) * ".log" : output

"""
    output_base(log_path::AbstractString) -> String

`log_path` without its extension: the base name of the other files a run writes. Throws an
`ArgumentError` when `log_path` has no file name.
"""
output_base(log_path::AbstractString) = _without_extension(log_path)

"""
    check_outputs(input::AbstractString, outputs::NTuple{N, String}) -> nothing

Refuse to write the files `outputs` of a run of the file `input` when one of them is `input` itself, under
any name (links and relative paths are resolved), or when two of them have one name: throws an
`ArgumentError`. A run calls it before it computes or opens anything.
"""
function check_outputs(input::AbstractString, outputs::NTuple{N, String}) where {N}
    for (k, file) in enumerate(outputs)
        ispath(file) && samefile(file, input) &&
            throw(ArgumentError(@msg("io: the output $(file) would overwrite the input file $(input); name another output")))
        for j in 1:(k - 1)
            file == outputs[j] && throw(ArgumentError(@msg("io: two outputs of the run have the name $(file)")))
        end
    end
    return nothing
end
