# Run in a fresh process by the testmodule `StrictRun` of `strict_tests.jl`, whose items read its
# output. Loads the package, runs the workload of `workload.jl`, and judges every compiled
# specialization of the package with StrictMode's scan (`audit` with `sweep = true`): `:typestable` and
# `:noboxing` on every function, `:noalloc` on names ending in `!`. The scan also covers the methods
# a module adds to functions it does not own. A finding is a failure, with two exceptions that are
# counted and named:
#   - `PROOFS` lists `!` functions whose scan finding is false or not established. AllocCheck proves
#     every compiled specialization of each (`test_compiled`), and the scan skips the function.
#     Every entry has been reported to StrictMode as a divergence of the scan from the proof.
#   - `EVALUATOR_FUNCTIONS` of `Geometry` allocate by construction when they hold a
#     `Gradients.Evaluator`, which builds the basis, the SCF and the gradient workspaces on every call.
#     `:noalloc` is judged on them over the allocation-free model evaluators; the skipped findings are
#     printed as `SKIPPED`. The functions that call the evaluator, `EVALUATOR_CALLERS`, are also skipped
#     when the optimizer holds the layers of an ONIOM input (`Embedding._LayerEvaluator`), whose SCF runs
#     allocate the same. `exempt` names functions, not signatures, so the rule filters findings.
# Then the failing control is defined in `Errors`: a type-unstable, boxing and allocating function and
# `showerror` method, the same allocating on a `!` name, and a `!` function the scan flags wrongly; its
# workload runs, the line `CONTROL` is printed and `Errors` is judged again. The scan job
# (`QUANTUMENGINE_SCAN=1`) also proves the `KEY_KERNELS` with AllocCheck.
#
# Output lines:
#   CHECK_BOUNDS <0 for the default bounds checking, the code that users run>
#   SHARD_MODULES <the modules this process judges>
#   WATCHED_IN <function> <module that defines it>
#   KEY_KERNELS <key kernels in all> <key kernels of this process>
#   TIME <section> <seconds>
#   TIME calls_<module>, exemptions_<module>, scan_<module> <seconds>  (the loops of the sections `calls` and `scan`)
#   POLICY <module> <declared guarantees>
#   FAIL scan <guarantee> <function><specialization> | [✗ <guarantee> <code>] <reason>
#   PROVED noalloc <function> <specialization>
#   FAIL proof noalloc <function> <specialization> | <reason>
#   JUDGED <guarantee> <status> <function><signature>  (each judged specialization of a function in `WATCHED`)
#   CHECKED scan <guarantee> <specializations judged and passing>
#   UNJUDGED <findings the scan could not establish, skipped ones included>
#   SKIPPED noalloc <findings> <their functions>
#   FALSE_FINDING <failing findings of the control's `!` function without its proof>
#   CALLS <module> <findings>                    (`test_calls`; a violation is a `FAIL calls <module>` line)
#   EXEMPT <module> <exemptions no longer needed>  (`test_exemptions`)
#   REASONED <true|false>                        (every exemption states its reason)
using StrictMode, StrictModeTest
StrictMode.assert_enabled()
# The workload runs the threaded workspaces only on two default threads or more.
Threads.nthreads(:default) >= 2 || error("check.jl needs two default threads (--threads=2)")

println("CHECK_BOUNDS ", Base.JLOptions().check_bounds)
const T0 = Ref(time())
function lap(name)
    println("TIME ", name, " ", round(time() - T0[]; digits = 1))
    return T0[] = time()
end
include(joinpath(@__DIR__, "workload.jl"))
lap("load")

const P = QuantumEngine
# The scan reads at most this many bodies of one call tree and reports a larger tree as not
# established (SM0207); `SCF.scf_from_input` reaches about 1800 and the command line `_run` about 20000.
# StrictMode has no public setting for the budget; a later StrictMode release with one replaces these lines.
StrictMode._SCAN_BODY_BUDGET[] = 20_000
clear_cache!()  # no result cut at the default budget is reused
const MODULES = (P.Errors, P.Units, P.System, P.IO, P.Input, P.Basis, P.Integrals, P.Integrals.Special, P.DFT, P.Solvation, P.Dispersion, P.SCF, P.Correlation, P.Gradients, P.Geometry, P.Vibrations, P.Analysis, P.Response, P.Dynamics, P.Embedding, P.CLI)
const IN_SHARD = MODULES

println("SHARD_MODULES ", join(nameof.(IN_SHARD), ","))
const GUARANTEES = (:typestable, :noalloc, :noboxing)
# `:noalloc` is judged only on functions whose names end in `!`.
const BANG = r"!$"
const EVALUATOR_FUNCTIONS = (:_accept!, :_constrained_internal_step!, :_evaluate!, :_followed_mode!, :_line_search!, :_load_gradient!, :_refresh!, :_set_atoms!, :_step!, :_step_pair!, :step!)
# The functions among them that call the evaluator, directly or through one another.
const EVALUATOR_CALLERS = (:_evaluate!, :_line_search!, :_step!, :step!)
oneline(err) = replace(sprint(showerror, err), '\n' => " | ")

# `(module, function name)` of the `!` functions proved instead of scanned.
const PROOFS = Tuple{Module, Symbol}[]
const SKIPPED = StrictMode.StrictFinding[]

# A module whose `!` methods all extend functions it does not own is not judged for `:noalloc`:
# `Dynamics.EvaluatorPotential.energy_forces!` runs an SCF, which allocates its workspaces.
has_bang(M) = any(n -> occursin(BANG, string(n)) && isdefined(M, n) && getfield(M, n) isa Function, names(M; all = true))

# StrictMode rejects an `only` filter that matches no function with a method in the module.
function scan(M, guarantees; kwargs...)
    return try
        audit(M; sweep = true, guarantees, dispatch_suggest = false, kwargs...)
    catch err
        err isa ArgumentError || rethrow()
        StrictMode.StrictFinding[]
    end
end

# The functions whose judged signatures are printed, so that a test can name what the scan covers.
const WATCHED = (:optimize_from_input, :neb_from_input, :ts_from_input, :log_box, :log_summary, :run_logger, :write_results, :log_final_point, :_remember, :_log_band_end, :write_irc_table, :_log_irc_settings)
# The module that defines each of them, so that a test expects its judged rows in the shard that holds the module.
for n in WATCHED, M in MODULES
    isdefined(M, n) && getfield(M, n) isa Function && parentmodule(getfield(M, n)) === M && println("WATCHED_IN ", n, " ", nameof(M))
end
# The body of a function with keywords is judged under the name `#function#number`; a function that is only called with keywords has no other row.
const KEYWORD_BODY = r"^#(.+)#\d+$"
# `QE_STRICT_LIST=<path>` appends one tab-separated row per judged specialization: module, guarantee, status, function, signature.
const LIST_PATH = get(ENV, "QE_STRICT_LIST", "")

# The compiled specializations of a module fall into classes, and one representative of each class is
# judged and call-checked. A class is a method, the floating-point types in the argument types, and the
# family of the functional where an `XC` is an argument; another basis, closure, tuple length or a second
# functional of the same family does not make a class of its own. The representative is the specialization
# with the smallest printed signature.
const PXC = parentmodule(P.DFT.XC)
const FLOAT_TYPES = r"Float16|Float32|Float64|BigFloat"

# 1 for LDA, 2 for GGA, 3 for meta-GGA terms; an `XC` that holds terms is the highest of them.
function term_rank(C)
    C isa DataType || return 1
    C <: PXC.XC && return xc_rank(C)
    C <: PXC.AbstractMGGA && return 3
    C <: PXC.AbstractGGA && return 2
    return 1
end
function xc_rank(T::DataType)
    terms = T.parameters[2]
    terms isa DataType && !isempty(terms.parameters) || return 1
    return maximum(t -> term_rank(t.parameters[2]), terms.parameters; init = 1)
end
# The families of the `XC` types among the arguments, a nonlocal correlation (`nlc`) as a family of its own.
function xc_families!(out, T)
    T isa DataType || return out
    if T <: PXC.XC
        push!(out, string(xc_rank(T), T.parameters[4] === Nothing ? "" : "nlc"))
        return out
    end
    for p in T.parameters
        p isa Type && xc_families!(out, p)
    end
    return out
end

function class_key(f, types)
    s = string(Tuple(types))
    floats = join(sort!(unique([m.match for m in eachmatch(FLOAT_TYPES, s)])), "+")
    families = join(sort!(unique(foldl((o, T) -> xc_families!(o, T), types; init = String[]))), "+")
    m = try
        which(f, Tuple(types))
    catch
        nothing
    end
    return (m, floats, families), s
end

# The items `(f, types, guarantees)` of `StrictMode._compiled_items`, one per class.
function representatives(items)
    best = Dict{Any, Tuple{String, Any}}()
    for it in items
        key, s = class_key(it[1], it[2])
        cur = get(best, key, nothing)
        (isnothing(cur) || s < cur[1]) && (best[key] = (s, it))
    end
    return [v[2] for v in sort!(collect(values(best)); by = first)]
end

# The representatives of the compiled specializations of each module, read once after the workload.
const CLASSES = Dict{Module, Vector{Any}}()

function compiled_items(M, guarantees; kwargs...)
    return try
        StrictMode._compiled_items(M; guarantees, kwargs...)
    catch err
        err isa ArgumentError || rethrow()
        Any[]
    end
end

# The declared scope of the module and the representatives of its compiled specializations, judged by the scan.
function scan_classes(M, items)
    fs = audit(M; guarantees = items.guarantees, dispatch_suggest = false)
    append!(fs, StrictMode._map_findings(StrictMode._scan_findings, items.reps))
    return fs
end

function judge(M)
    t = time()
    names = [n for (m, n) in PROOFS if m === M]
    fs = scan_classes(M, (; guarantees = (:typestable, :noboxing), reps = CLASSES[M]))
    gs = StrictMode.StrictFinding[]
    if has_bang(M)
        reps = representatives(compiled_items(M, (:noalloc,); only = BANG, exempt = f -> f isa Function && nameof(f) in names))
        gs = scan_classes(M, (; guarantees = (:noalloc,), reps))
    end
    skip(f) = M === P.Geometry && (
        (Symbol(f.func) in EVALUATOR_FUNCTIONS && occursin("Gradients.Evaluator", f.signature)) ||
            (Symbol(f.func) in EVALUATOR_CALLERS && occursin("Embedding._LayerEvaluator", f.signature))
    )
    append!(SKIPPED, filter(skip, gs))
    append!(fs, filter(!skip, gs))
    isempty(LIST_PATH) || open(LIST_PATH, "a") do io
        for f in fs
            println(io, nameof(M), "\t", f.guarantee, "\t", f.status, "\t", f.func, "\t", f.signature)
        end
    end
    # Open finding, not an exemption: the policy in `src` still reports it at installation. `main` and
    # `run_command` hold the handler that turns an error into a line and an exit code; the scan counts
    # every error construction below a handler that returns as live code (a `BoundsError` with an `Any`
    # argument, the `KeyError` of a dictionary lookup), so it reports boxing for the whole program.
    # It is printed as OPEN and stays until StrictMode decides whether those count.
    is_open(f) = M === P.CLI && f.func in ("main", "run_command") && f.guarantee === :noboxing && f.status === :fail
    for f in filter(is_open, fs)
        println("OPEN scan ", f.guarantee, " ", f.func, f.signature, " | ", f.code)
    end
    filter!(!is_open, fs)
    for f in fs
        name = replace(f.func, KEYWORD_BODY => s"\1")
        Symbol(name) in WATCHED && println("JUDGED ", f.guarantee, " ", f.status, " ", name, f.signature)
        f.status === :fail && println("FAIL scan ", f.guarantee, " ", f.func, f.signature, " | [✗ ", f.guarantee, " ", f.code, "] ", f.reason)
    end
    for n in names
        try
            test_compiled(M; guarantees = (:noalloc,), only = Regex("^" * string(n) * "\$"))
            println("PROVED noalloc ", n, " (all compiled specializations)")
        catch err
            err isa StrictMode.StrictViolation || rethrow()
            println("FAIL proof noalloc ", n, " | ", oneline(err))
        end
    end
    println("TIME scan_", nameof(M), " ", round(time() - t; digits = 1))
    return fs
end

function judge_all(modules)
    fs = reduce(vcat, judge.(modules))
    for g in GUARANTEES
        println("CHECKED scan ", g, " ", count(f -> f.guarantee === g && f.status === :pass, fs))
    end
    println("UNJUDGED ", count(f -> f.code === :SM0207, vcat(fs, SKIPPED)))
    println("SKIPPED noalloc ", length(SKIPPED), " ", join(sort!(unique(Symbol(f.func) for f in SKIPPED)), ","))
    return lap("scan")
end

# Atoms built from `String` symbols in both precisions are compiled before the workload.
for T in (Float64, Float32)
    P.Atom("O", T[0, 0, 0])
    P.Atom("H", T[0, 0, 1]; mass = 2)
    P.Atom("O@", T[0, 0, 2])
end
run_workload()
lap("workload")
for M in MODULES
    println("POLICY ", nameof(M), " ", join(StrictMode.module_policy(M), ","))
end

# The exemptions registry is shared by every loaded package, and `test_exemptions` checks a name-matched
# exemption of a dependency (such as PureAtomistic's `:_` for keyword bodies) against the keyword
# constructors of each module here, so only findings for an exemption declared in QuantumEngine count.
const QE_SRC = joinpath(pkgdir(QuantumEngine), "src")

# The methods defined in the module that have no compiled specialization: `(function, file:line)`, and the number of methods defined.
function uncompiled_methods(M)
    out = Tuple{String, String}[]
    total = 0
    for n in names(M; all = true)
        isdefined(M, n) || continue
        f = getfield(M, n)
        f isa Function || continue
        for m in methods(f)
            m.module === M || continue
            total += 1
            isempty(StrictMode._specializations(m)) && push!(out, (string(n), string(m.file, ":", m.line)))
        end
    end
    return out, total
end

# `test_calls` of one representative per class: the report of an unresolved call, as `test_calls` makes it.
function check_calls(M, reps)
    for (f, types, _) in reps
        types = Tuple(types)
        for rep in StrictModeTest._call_reports("test_calls", f, types, M)
            println("FAIL calls ", nameof(M), " | ", StrictMode._func_name(f), StrictMode._sig_string(types), " | ", oneline(rep))
        end
    end
    return length(reps)
end

# The most methods of a module that may have no compiled specialization after the workload. The count is
# printed with the other lap counts; a module above its maximum fails, so a new method that no workload call
# reaches is noticed. Methods that are always inlined have no specialization either, so the maxima are not zero.
const UNCOMPILED_MAX = Dict(
    :Errors => 0, :Units => 2, :System => 0, :IO => 2, :Input => 2, :Basis => 0, :Integrals => 28, :Special => 0, :DFT => 15, :Solvation => 4,
    :Dispersion => 0, :SCF => 77, :Correlation => 43, :Gradients => 5, :Geometry => 9, :Vibrations => 1, :Analysis => 19, :Response => 17,
    :Dynamics => 0, :Embedding => 1, :CLI => 0,
)

# No compiled specialization of a submodule carries an unresolved call (`test_calls`), and every
# exemption is still needed (`test_exemptions`). Both read the specializations the workload compiled.
for M in IN_SHARD
    t = time()
    items = compiled_items(M, (:typestable, :noboxing))
    CLASSES[M] = representatives(items)
    println("CLASSES ", nameof(M), " ", length(items), " ", length(CLASSES[M]))
    n = check_calls(M, CLASSES[M])
    un, total = uncompiled_methods(M)
    println("UNCOMPILED ", nameof(M), " ", length(un), " ", total)
    length(un) > UNCOMPILED_MAX[nameof(M)] && println("FAIL uncompiled ", nameof(M), " | ", length(un), " methods have no compiled specialization, more than ", UNCOMPILED_MAX[nameof(M)])
    isempty(LIST_PATH) || open(io -> foreach(u -> println(io, nameof(M), "\tuncompiled\t-\t", u[1], "\t", u[2]), un), LIST_PATH, "a")
    println("CALLS ", nameof(M), " ", n)
    println("TIME calls_", nameof(M), " ", round(time() - t; digits = 1))
    t = time()
    println("EXEMPT ", nameof(M), " ", count(f -> startswith(f.file, QE_SRC), test_exemptions(M)))
    println("TIME exemptions_", nameof(M), " ", round(time() - t; digits = 1))
end
println("REASONED ", all(e -> !isempty(e.reason), StrictMode.exemptions()))
lap("calls")
judge_all(IN_SHARD)

# The inner-loop `!` kernels where zero allocation matters most, one `Float64` signature each in the
# types of a real run: the ERI quartet kernel, the J/K digestion loop, the RI three-center sweep and
# MO transform, the one-electron matrices and their gradient, and the grid kernels of the Kohn-Sham
# step. A signature is a thunk returning the tuple of argument types, or a predicate that selects among
# the compiled specializations by their argument types (the first in sorted order of their names).
const KEY_KERNELS = (
    (:Integrals, :eri_shell_quartet!, () -> (SubArray{Float64, 4, Array{Float64, 4}, NTuple{4, UnitRange{Int}}, false}, P.Integrals.ERIWorkspace{Float64}, P.Integrals.MDEngine{Float64, typeof(P.Integrals.boys!)}, Int, Int, Int, Int)),
    (:Integrals, :_quartets!, () -> (Tuple{Matrix{Float64}}, Tuple{Matrix{Float64}}, P.Integrals.ERIWorkspace{Float64}, Array{Float64, 4}, P.Integrals.MDEngine{Float64, typeof(P.Integrals.boys!)}, Tuple{Matrix{Float64}}, Matrix{Float64}, P.Integrals._JKScreen, Val{true}, Val{true}, Int, Int)),
    (:Integrals, :three_center!, () -> (Matrix{Float64}, P.Integrals.ERIWorkspace{Float64}, P.Integrals.MDEngine{Float64, typeof(P.Integrals.boys!)}, P.BasisSet{Float64})),
    (:Integrals, :_ri_mo_column!, () -> (Array{Float64, 3}, P.Integrals._MOPairWork{Float64}, Int, Matrix{Float64}, Matrix{Float64})),
    (:Integrals, :kinetic!, () -> (Matrix{Float64}, P.BasisSet{Float64}, P.Integrals.OneElectronWorkspace{Float64, typeof(P.Integrals.boys!)})),
    (:Gradients, :one_electron_gradient!, () -> (Matrix{Float64}, P.Gradients.OneElectronGradientWorkspace{Float64, typeof(P.Integrals.boys!), P.BasisSet{Float64}}, Matrix{Float64}, P.Molecule{Float64, Vector{P.Atom{Float64}}})),
    (:DFT, :evaluate_aos!, () -> (P.DFT.AOBatch{Float64}, P.BasisSet{Float64}, Matrix{Float64}, UnitRange{Int}, Vector{Int})),
    (:DFT, :density!, () -> (P.DFT.AOBatch{Float64}, Matrix{Float64})),
    (:DFT, :_xc_batch!, tt -> tt[1] <: P.DFT._XCWorker{Float64}),
    (:Gradients, :_xc_terms!, tt -> tt[3] == Matrix{Float64} && tt[4] <: P.SCF.SCFResult{P.SCF.RestrictedReference, 1, Float64}),
)

function key_signature(f, spec::Function)
    applicable(spec) && return spec()
    sigs = [Tuple(mi.specTypes.parameters[2:end]) for m in methods(f) for mi in Base.specializations(m) if mi isa Core.MethodInstance && mi.specTypes isa DataType && Base.isdispatchtuple(mi.specTypes)]
    sigs = sort!(filter(spec, sigs); by = string)
    isempty(sigs) && error("no compiled specialization matches")
    return first(sigs)
end

# The kernels of the modules of this shard.
const SHARD_KEYS = filter(k -> any(M -> nameof(M) === k[1], IN_SHARD), KEY_KERNELS)
println("KEY_KERNELS ", length(KEY_KERNELS), " ", length(SHARD_KEYS))

function prove_key_kernels()
    for (M, name, spec) in SHARD_KEYS
        try
            f = getfield(getfield(P, M), name)
            tt = key_signature(f, spec)
            test_signatures([(f, tt)]; guarantees = (:noalloc,))
            println("PROVED noalloc ", name, " ", Tuple{tt...})
        catch err
            println("FAIL proof noalloc ", name, " | ", oneline(err))
        end
        lap("key_" * string(name))
    end
    return nothing
end
get(ENV, "QUANTUMENGINE_SCAN", "") == "1" && prove_key_kernels()

# The failing control: a struct of `Errors` with an abstractly typed field; functions on it that are
# type-unstable, allocate and box, one of them with a name ending in `!`; a type-unstable `showerror`
# method, which `Errors` adds to a function it does not own; and a `!` function that the scan reports
# as allocating although it does not. The scan still reports that function when its proof is not
# used, so the proof is still needed (`FALSE_FINDING`).
println("CONTROL")
@eval P.Errors struct _Control <: Exception
    x::Real
end
@eval P.Errors _control_value(c::_Control) = [c.x][1] * c.x
@eval P.Errors _control_value!(c::_Control) = [c.x][1] * c.x
@eval P.Errors Base.showerror(io::Base.IO, c::_Control) = print(io, c.x * c.x)
@eval P.Errors _control_clear!(v::Vector{Float64}) = (a = zeros(2); a[1] = v[1]; v[2] = a[1]; nothing)

c = P.Errors._Control(2.0)
P.Errors._control_value(c)
P.Errors._control_value!(c)
showerror(IOBuffer(), c)
P.Errors._control_clear!(zeros(2))
println("FALSE_FINDING ", count(f -> f.status === :fail, scan(P.Errors, (:noalloc,); only = r"^_control_clear!$")))
push!(PROOFS, (P.Errors, :_control_clear!))
# The control inside a class. One method with two compiled specializations is one class, judged on
# the one whose printed signature is smallest. `_control_member` carries the three defects (an
# abstractly typed field read: unstable and boxing; an allocation in a `!` function) in that member, so the scan
# must report them. `_control_hidden` carries the same defect only in the other member: the scan does not
# see it, which is the limit of judging one representative per class.
@eval P.Errors struct _ControlM1
    v::Vector{Real}
end
@eval P.Errors struct _ControlM2
    v::Vector{Float64}
end
@eval P.Errors struct _ControlH1
    v::Vector{Float64}
end
@eval P.Errors struct _ControlH2
    v::Vector{Real}
end
@eval P.Errors _control_member(c::Union{_ControlM1, _ControlM2}) = c.v[1] * c.v[1]
@eval P.Errors _control_member!(c::Union{_ControlM1, _ControlM2}) = [c.v[1]][1] * c.v[1]
@eval P.Errors _control_hidden(c::Union{_ControlH1, _ControlH2}) = c.v[1] * c.v[1]
for c in (P.Errors._ControlM1(Real[2.0]), P.Errors._ControlM2([2.0]))
    P.Errors._control_member(c)
    P.Errors._control_member!(c)
end
for c in (P.Errors._ControlH1([2.0]), P.Errors._ControlH2(Real[2.0]))
    P.Errors._control_hidden(c)
end
CLASSES[P.Errors] = representatives(compiled_items(P.Errors, (:typestable, :noboxing)))
judge_all((P.Errors,))
