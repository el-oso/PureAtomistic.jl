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
# established (SM0207); `SCF.scf_from_input` reaches about 1800. StrictMode has no public setting
# for the budget; a later StrictMode release with one replaces these lines.
StrictMode._SCAN_BODY_BUDGET[] = 5000
clear_cache!()  # no result cut at the default budget is reused
const MODULES = (P.Errors, P.Units, P.System, P.IO, P.Input, P.Basis, P.Integrals, P.Integrals.Special, P.DFT, P.Solvation, P.Dispersion, P.SCF, P.Correlation, P.Gradients, P.Geometry, P.Vibrations, P.Analysis, P.Response, P.Dynamics, P.Embedding)
# The modules judged by one process: all of them, or those of one of the two shards that `QE_STRICT_SHARD=1` or `2` selects.
# The load and the workload are the same in each; the scan, `test_calls` and `test_exemptions` loops are split.
const SHARDS = (
    (:Errors, :Units, :System, :Basis, :SCF, :Correlation, :Gradients, :Geometry, :Embedding, :Dynamics, :Dispersion),
    (:IO, :Input, :Integrals, :Special, :DFT, :Solvation, :Vibrations, :Analysis, :Response),
)
const SHARD = get(ENV, "QE_STRICT_SHARD", "")
SHARD in ("", "1", "2") || error("QE_STRICT_SHARD=$SHARD is not a shard: 1 or 2, or unset for all")
const IN_SHARD = isempty(SHARD) ? MODULES : Tuple(M for M in MODULES if nameof(M) in SHARDS[parse(Int, SHARD)])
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

function judge(M)
    t = time()
    fs = scan(M, (:typestable, :noboxing))
    names = [n for (m, n) in PROOFS if m === M]
    gs = has_bang(M) ? scan(M, (:noalloc,); only = BANG, exempt = f -> f isa Function && nameof(f) in names) : StrictMode.StrictFinding[]
    skip(f) = M === P.Geometry && (
        (Symbol(f.func) in EVALUATOR_FUNCTIONS && occursin("Gradients.Evaluator", f.signature)) ||
            (Symbol(f.func) in EVALUATOR_CALLERS && occursin("Embedding._LayerEvaluator", f.signature))
    )
    append!(SKIPPED, filter(skip, gs))
    append!(fs, filter(!skip, gs))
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

# No compiled specialization of a submodule carries an unresolved call (`test_calls`), and every
# exemption is still needed (`test_exemptions`). Both read the specializations the workload compiled.
for M in IN_SHARD
    t = time()
    n = try
        length(test_calls(M))
    catch err
        err isa StrictMode.StrictViolation || rethrow()
        println("FAIL calls ", nameof(M), " | ", oneline(err))
        0
    end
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
judge_all((P.Errors,))
