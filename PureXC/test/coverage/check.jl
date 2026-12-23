# Line-coverage gate. Run after the suite with coverage enabled:
#   julia --project=PureXC/test/coverage PureXC/test/coverage/check.jl
# Every file under the root must have at least FLOOR of its coverable lines covered, and every
# method of every public function and type defined under the root must have a covered line, except
# as the ratchet below records.
# Exits non-zero on any violation.
using CoverageTools, Logging, TOML
include(joinpath(@__DIR__, "constant_methods.jl"))

const PKG = normpath(joinpath(@__DIR__, "..", ".."))
const FLOOR = 0.75
# Option: --root <dir> (default src) names the folder of .cov files to judge.
function option(name, default)
    i = findfirst(==(name), ARGS)
    isnothing(i) && return default
    i < length(ARGS) || error("$name needs a value")
    return ARGS[i + 1]
end
const SRC = joinpath(PKG, option("--root", "src"))
# Folders the gate leaves out (the key `excluded` of the ratchet file, which says why). `--report <folder>` prints the line
# coverage of the files below one folder that ran and judges nothing.
const REPORT = option("--report", "")
const RATCHET_FILE = joinpath(@__DIR__, "ratchet_$(basename(rstrip(SRC, '/'))).toml")
const RATCHET = isfile(RATCHET_FILE) ? TOML.parsefile(RATCHET_FILE) : Dict{String, Any}()
const EXCLUDED = Vector{String}(get(RATCHET, "excluded", String[]))

# process_folder merges the .cov files of every process; a source file without
# a .cov file reports all its coverable lines as uncovered.
measured = Dict{String, Float64}()
lines = Dict{String, Vector{Int}}()
quiet = ConsoleLogger(stderr, Logging.Warn)
for fc in with_logger(() -> CoverageTools.process_folder(SRC), quiet)
    any(d -> startswith(relpath(fc.filename, PKG), d * "/"), isempty(REPORT) ? EXCLUDED : String[]) && continue
    isempty(REPORT) || (startswith(relpath(fc.filename, PKG), REPORT * "/") && any(x -> !isnothing(x) && x > 0, fc.coverage)) || continue
    covered, total = ConstantMethods.summary(String(fc.source), Int[isnothing(x) ? -1 : x for x in fc.coverage])
    measured[relpath(fc.filename, PKG)] = total == 0 ? 1.0 : covered / total # noidiom
    lines[abspath(fc.filename)] = Int[isnothing(x) ? -1 : x for x in fc.coverage]
end
isempty(measured) && error("no source files found under $SRC")
if !isempty(REPORT)
    fractions = sort!(collect(values(measured)))
    foreach(f -> println(rpad(f, 50), round(measured[f]; digits = 4)), sort!(collect(keys(measured)); by = f -> measured[f]))
    println("\n", length(fractions), " files, median ", round(fractions[(end + 1) ÷ 2]; digits = 4), ", ", count(<(FLOOR), fractions), " below ", FLOOR)
    exit(0)
end

# The ratchet (`ratchet_<root folder name>.toml`, absent means empty) lowers the floor of the files in
# its `floors` table to their recorded coverage and accepts the public methods in `uncovered` (by
# label without location) until tests cover them. A floor may only rise: a file that has reached
# FLOOR, or exceeds its recorded figure by more than RAISE, is reported as a warning to raise or remove
# its entry; coverage below the entry fails, and so does an accepted method that is now covered.
const RAISE = 0.01
const FLOORS = Dict{String, Float64}(get(RATCHET, "floors", Dict{String, Any}()))
const ACCEPTED = Set{String}(get(RATCHET, "uncovered", String[]))

failures = String[]
warnings = String[]
for file in sort!(collect(keys(measured)))
    frac = measured[file]
    lim = min(FLOOR, get(FLOORS, file, FLOOR))
    frac < lim && push!(failures, "$file: coverage $(round(frac; digits = 4)) is below the floor $lim")
    if haskey(FLOORS, file) && (frac >= FLOOR || frac > FLOORS[file] + RAISE)
        push!(warnings, "$file: coverage $(round(frac; digits = 4)) exceeds its ratchet entry $(FLOORS[file]); raise or remove it in $(basename(RATCHET_FILE))")
    end
    println(rpad(file, 40), round(frac; digits = 4))
end
for file in sort!(collect(setdiff(keys(FLOORS), keys(measured))))
    push!(failures, "$file: ratchet entry for a file that is not measured; remove it from $(basename(RATCHET_FILE))")
end

# Public API: every method of a public function or type defined under SRC has a covered line in
# its body, which runs from the method's line to the line before the next method in the same file.
# Methods with no coverable line in that range are not judged, nor are one-line methods whose body
# is a literal (`f() = 3`), for which Julia records no count.
module PublicApi

    using StrictMode: @strict_policy

    struct PublicMethod
        label::String
        file::String
        line::Int
    end

    const Lines = Dict{String, Vector{Int}}

    # The last line of the body of a method that starts at `line`: the line before the next start in
    # `starts`, or the end of the file at `n`.
    function body_end(starts::Vector{Int}, line::Int, n::Int)
        last = n
        for s in starts
            s > line && (last = min(last, s - 1))
        end
        return last
    end

    # Counts are -1 on lines that are not coverable. 0 if no line in `first:last` is coverable, 1 if some are and none ran, 2 if one ran.
    function body_state(cov::Vector{Int}, first::Int, last::Int)
        state = 0
        for i in first:last
            c = cov[i]
            c < 0 && continue
            state = max(state, c > 0 ? 2 : 1)
        end
        return state
    end

    # The labels of the public methods in `pubs` that have coverable lines in their body and none run.
    # `starts` holds the start line of every method of the package, per file.
    function uncovered(pubs::Vector{PublicMethod}, starts::Dict{String, Vector{Int}}, lines::Lines)
        failures = String[]
        for p in pubs
            haskey(lines, p.file) || continue
            cov = lines[p.file]
            last = haskey(starts, p.file) ? body_end(starts[p.file], p.line, length(cov)) : length(cov)
            body_state(cov, p.line, last) == 1 && push!(failures, p.label)
        end
        return failures
    end

    @strict_policy (:typestable, :noboxing)

end

# Reflection cannot be typed statically, so the walk over the loaded package stays at script level
# and hands plain data to PublicApi. The package is loaded to find its public names; the extension
# files are judged with the extension's trigger package loaded as well.
root = Base.require(Main, Symbol(basename(rstrip(PKG, '/'))))
startswith(relpath(SRC, PKG), "ext") && Base.require(Main, :KernelAbstractions)
starts = Dict{String, Vector{Int}}()
pubs = PublicApi.PublicMethod[]
seen = Set{Module}()
sources = Dict{String, Vector{String}}()
pending = Tuple{Module, Bool}[(root, true), (Base, false)]
while !isempty(pending)
    mod, reachable = pop!(pending)
    mod in seen && continue
    push!(seen, mod)
    for name in names(mod; all = true)
        isdefined(mod, name) || continue
        value = getglobal(mod, name)
        if value isa Module
            parentmodule(value) === mod && push!(pending, (value, reachable && Base.ispublic(mod, name)))
        elseif value isa Function || value isa Type
            ispub = reachable && Base.ispublic(mod, name)
            for m in methods(value)
                file = String(m.file)
                startswith(file, SRC) || continue
                any(d -> startswith(relpath(file, PKG), d * "/"), EXCLUDED) && continue
                push!(get!(Vector{Int}, starts, file), Int(m.line))
                ispub || continue
                source = get!(() -> readlines(file), sources, file)
                ConstantMethods.is_constant_method(source[m.line]) && continue
                sig = join(Base.unwrap_unionall(m.sig).parameters[2:end], ", ")
                label = "public method not covered: $mod.$name($sig) at $(relpath(file, PKG)):$(m.line)"
                push!(pubs, PublicApi.PublicMethod(label, file, Int(m.line)))
            end
        end
    end
end
# A label ends in " at <file>:<line>"; the ratchet names a method without that location.
method_key(label) = first(split(label, " at "))
open_methods = unique!(sort!(Base.invokelatest(PublicApi.uncovered, pubs, starts, lines)))
append!(failures, filter(l -> method_key(l) ∉ ACCEPTED, open_methods))
for key in sort!(collect(setdiff(ACCEPTED, method_key.(open_methods))))
    push!(failures, "$key: accepted in $(basename(RATCHET_FILE)) but covered or gone; remove it")
end

if !isempty(warnings)
    println(stderr, "\nCoverage warnings (raise the entries):")
    foreach(w -> println(stderr, "  ", w), warnings)
end
if !isempty(failures)
    println(stderr, "\nCoverage gate failed:")
    foreach(f -> println(stderr, "  ", f), failures)
    exit(1)
end
println("\nCoverage gate passed for $(length(measured)) files.")
