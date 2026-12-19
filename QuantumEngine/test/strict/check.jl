# Run in a fresh process by the testmodule `StrictRun` of `strict_tests.jl`, whose items "StrictMode
# policy holds in QuantumEngine" and "StrictMode gates reject the failing control" both read its
# output. Loads the package and runs the workload of `workload.jl`, then judges every compiled
# specialization of the package (the package section). Then it defines the failing control in
# `Errors` (a method of an unlisted Base function, `abs2`, and a type-unstable, allocating and boxed
# function and `showerror` method, and the allocating functions `_control_value` and
# `_control_value!`), runs the control's workload, prints the line `CONTROL` and judges `Errors`, the
# module the control lives in, and the methods the package adds to functions it does not own again
# (the control section). The package section is judged before the control exists, so no control
# method or specialization reaches it.
#
# Each guarantee is judged by two engines. The scan that `@strict_policy` itself applies (`audit`
# with `sweep = true`) judges `:noalloc` and `:noboxing` on every compiled specialization of the
# package. The proof (JET for `:typestable`, AllocCheck for `:noboxing`, through `test_signatures`)
# judges the compiled specializations of the entry points (`entry_regex`), which cover the call tree
# under each; the `:noboxing` proof skips a signature whose specialization is called inside the
# call tree of another proved signature (`tree_roots`). `:noalloc` is judged only on functions whose names end in `!`, as the package policy
# states, and only by the scan here: the tests of the kernels carry `@test_noalloc` proofs.
#
# The module sweeps judge the functions the package owns, one submodule at a time; the top module
# owns no functions and is not swept. The methods the package adds to functions it does not own are
# judged afterwards, each compiled specialization against the guarantees `OTHER_METHODS` lists for
# it, with JET (`test_signatures`).
#
# Prints one line per finding and a summary line per gate, summed over the swept modules. Each
# finding's text carries the guarantee and code the finding itself reports, as
# `[✗ <guarantee> <code>]`:
#   POLICY <module> <declared guarantees>       (package section only)
#   FAIL <engine> <guarantee> <finding>
#   CHECKED <engine> <guarantee> <signatures judged and passing; exempt ones are not counted>
#   FAIL other <guarantee> <specialization> | <finding>
#   FAIL unlisted other <method signature>
#   CHECKED other <guarantee> <specializations>
#   JUDGED other <function>                      (each function of OTHER_METHODS with a specialization)
#   CALLS <module> <findings>                    (`test_calls`; a violation is a `FAIL calls <module>` line)
#   EXEMPT <module> <exemptions no longer needed>  (`test_exemptions`)
#   REASONED <true|false>                        (every exemption states its reason)
#   COVERED <function> <n>                       (specializations of an evaluator or gradient helper inside the proved call trees)
#   TIME <phase> <seconds>                       (the duration of a phase)
#   CONTROL                                      (the line between the two sections)
using StrictMode, StrictModeTest
StrictMode.assert_enabled()
# The workload runs the threaded workspaces only on two default threads or more.
Threads.nthreads(:default) >= 2 || error("check.jl needs two default threads (--threads=2)")
include(joinpath(@__DIR__, "workload.jl"))

const P = QuantumEngine

# The scan reads at most this many bodies of one call tree; a larger tree is not judged (SM0207),
# and the callees read inside that walk are reported as unjudged to every caller. `SCF.scf_from_input`
# reaches every reference, Fock-builder path, guess and field branch of the input conversion (about
# 1800 bodies), so the budget is set above the largest tree of the package.
StrictMode._SCAN_BODY_BUDGET[] = 5000

const MODULES = (P.Errors, P.Units, P.System, P.IO, P.Input, P.Basis, P.Integrals, P.Integrals.Special, P.DFT, P.SCF, P.Correlation, P.Gradients, P.Geometry)
const GUARANTEES = (:typestable, :noalloc, :noboxing)
# `:noalloc` is judged only on functions whose names end in `!`.
const NOALLOC_ONLY = r"!$"
only_for(g) = g === :noalloc ? NOALLOC_ONLY : nothing
# StrictMode rejects an `only` filter that matches no function, so `:noalloc` is judged in the modules
# that define a function whose name matches it.
has_noalloc_names(M) = any(n -> occursin(NOALLOC_ONLY, string(n)) && isdefined(M, n) && getfield(M, n) isa Function, names(M; all = true))
modules_for(g, modules) = g === :noalloc ? filter(has_noalloc_names, collect(modules)) : collect(modules)
oneline(err) = replace(sprint(showerror, err), '\n' => " | ")

# Runs `f()` and prints `TIME <label> <seconds>`.
function timed(f, label)
    t = time()
    r = f()
    println("TIME ", label, " ", round(time() - t; digits = 1))
    return r
end

# The entry points the proofs judge: the exported and public functions of a module, which are its
# public calls and the kernels the oracle gate times, every in-place (`!`) kernel, and the functions of `EXTRA_ENTRIES`. The
# proofs analyze the call tree under each.
# The helpers of the evaluator and the gradient are entry points of `Gradients`, and the constructors of
# the exchange-correlation workspaces of `DFT`.
const EXTRA_ENTRIES = Dict{Symbol, Vector{Symbol}}(
    :Gradients => [
        :_xc_workspace, :_same_atoms, :_method_for, :_jk_for, :_check_method, :_with_resources, :_path_label, :_evaluate, :_run, :_differentiate,
        :_write_forces, :_put, :_write_gradient, :_gradient_builder, :_input_gradient, :Evaluator,
    ],
    :DFT => [:XCWorkspace, :XCGradientWorkspace],
)
function entry_regex(M)
    ns = [n for n in names(M) if isdefined(M, n) && getfield(M, n) isa Function && parentmodule(getfield(M, n)) === M]
    # The in-place kernels (`!` names) the workload runs, internal or not, are the hot paths.
    append!(ns, [n for n in names(M; all = true) if endswith(string(n), "!") && !startswith(string(n), "#") && isdefined(M, n) && getfield(M, n) isa Function && parentmodule(getfield(M, n)) === M && n ∉ ns])
    append!(ns, get(EXTRA_ENTRIES, nameof(M), Symbol[]))
    isempty(ns) && return nothing
    return Regex("^(?:" * join(ns, "|") * ")\$")
end

# One compiled specialization of an entry point per precision, `Float32` or not, stands for the others:
# the proofs analyze the call tree under it, and the scan judges every other specialization. A
# specialization that never returns (an error probe) has no returning path to prove, and the body of a
# keyword-argument call (`#name#k`) is judged through the call that runs it; both are left out.
has_float32(T) = T === Float32 || (T isa DataType && any(has_float32, T.parameters)) || (T isa Union && any(has_float32, Base.uniontypes(T)))

# The functions of `REFINED` are the evaluator and the gradient, whose bodies branch on the reference
# and the J/K path: their kind adds the package types among the argument types and, recursively, among
# their type parameters (`RestrictedReference`, `HartreeFock{RIJ}`, ...), so each reference and each
# path has its own proof.
const REFINED = (
    :_xc_workspace, :_same_atoms, :_method_for, :_jk_for, :_check_method, :_with_resources, :_path_label, :_evaluate, :_run, :_differentiate,
    :_write_forces, :_put, :_write_gradient, :_gradient_builder, :_input_gradient, :Evaluator, :GradientWorkspace, :gradient, :gradient!,
)
is_package_type(T) = T isa DataType && Base.moduleroot(parentmodule(T)) === P
package_name(T) = string(nameof(T), "{", join(sort!([package_name(p) for p in T.parameters if is_package_type(p)]), ","), "}")
package_types(tt) = Tuple(sort!([package_name(T) for T in tt if is_package_type(T)]))
# The name of the function `f`, or of the type of a callable struct (`StrictMode` hands a callable
# struct's method over as a `_Callable{type}` that holds no instance).
fname(f) = f isa Function ? nameof(f) : nameof(StrictMode._ftype(f))
method_instance(f, tt) = Base.specialize_method(Base._which(StrictMode._sigtype(f, tt); world = Base.get_world_counter()))
function signature_kind(f, tt)
    refined = fname(f) in REFINED
    return (typeof(f), any(has_float32, tt), refined ? package_types(tt) : ())
end

# The method instances that the optimized code of `specTypes` calls directly (`:invoke`); a call that
# inlines is part of the caller's own code.
const INVOKED = IdDict{Any, Vector{Core.MethodInstance}}()
function invoked(specTypes)
    return get!(INVOKED, specTypes) do
        out = Core.MethodInstance[]
        for (ci, _) in Base.code_typed_by_type(specTypes; optimize = true), st in ci.code
            (st isa Expr && st.head === :invoke) || continue
            t = st.args[1]
            mi = t isa Core.CodeInstance ? t.def : t
            mi isa Core.MethodInstance && push!(out, mi)
        end
        return out
    end
end

# Every method instance in the call tree under `root`.
function call_tree(root::Core.MethodInstance)
    seen = Base.IdSet{Core.MethodInstance}()
    todo = [root]
    while !isempty(todo)
        for c in invoked(pop!(todo).specTypes)
            c in seen || (push!(seen, c); push!(todo, c))
        end
    end
    return seen
end

# The signatures of `sigs` whose compiled specialization is not called inside the call tree of another
# signature. The allocation proof analyzes the code of the whole tree under a signature, so the
# signature of a specialization inside that tree is judged by the proof of the signature above it. Of
# two signatures that call each other, the earlier one is kept.
function tree_roots(sigs)
    mis = [method_instance(f, tt) for (f, tt) in sigs]
    trees = [call_tree(mi) for mi in mis]
    covered(s) = any(t -> t != s && mis[s] in trees[t] && (!(mis[t] in trees[s]) || t < s), eachindex(mis))
    return sigs[[!covered(s) for s in eachindex(mis)]]
end

# The representative compiled specializations of the entry points of `modules` that `g` is judged on;
# for `:noboxing`, which AllocCheck proves over the whole call tree, only those that no other
# signature's tree contains.
function proof_signatures(g, modules)
    kinds = Set{Any}()
    sigs = Any[]
    for M in modules
        only = entry_regex(M)
        isnothing(only) && continue
        for (f, tt, _) in StrictMode._compiled_items(M; guarantees = (g,), only)
            startswith(string(fname(f)), "#") && continue
            all(==(Union{}), StrictMode._base_return_types(f, tt)) && continue
            k = signature_kind(f, tt)
            k in kinds || (push!(kinds, k); push!(sigs, (f, tt)))
        end
    end
    return g === :noboxing ? tree_roots(sigs) : sigs
end

# The proofs (JET for `:typestable`, AllocCheck for `:noboxing`, through `test_signatures`) judge the
# entry points; the scan judges every compiled specialization for `:noalloc` and `:noboxing`.
# `:noalloc` is judged only by the scan: the tests carry `@test_noalloc` proofs on the hot paths.
# Prints `COVERED <function> <n>` for each function of the evaluator and the gradient: the number of its
# specializations inside the call trees of the signatures the allocation proof analyzes.
function print_covered(sigs)
    mis = Base.IdSet{Core.MethodInstance}()
    for (f, tt) in sigs
        mi = method_instance(f, tt)
        push!(mis, mi)
        union!(mis, call_tree(mi))
    end
    for name in REFINED
        name in (:Evaluator, :GradientWorkspace) && continue
        println("COVERED ", name, " ", count(mi -> mi.def isa Method && mi.def.module === P.Gradients && mi.def.name === name, mis))
    end
    return nothing
end

function judge_modules(modules)
    for g in (:typestable, :noboxing)
        n = try
            sigs = timed(() -> proof_signatures(g, modules), "select $g")
            g === :noboxing && length(modules) > 1 && print_covered(sigs)
            timed(() -> test_signatures(sigs; guarantees = (g,)), "proof $g ($(length(sigs)) signatures)")
            length(sigs)
        catch err
            err isa StrictMode.StrictViolation || rethrow()
            println("FAIL proof ", g, " ", oneline(err))
            0
        end
        println("CHECKED proof ", g, " ", n)
    end

    for g in (:noalloc, :noboxing)
        n = 0
        for M in modules_for(g, modules)
            fs = timed(() -> audit(M; sweep = true, guarantees = (g,), only = only_for(g), dispatch_suggest = false), "scan $g $(nameof(M))")
            for f in fs
                f.status === :fail && println("FAIL scan ", g, " ", f.func, f.signature, " | [✗ ", f.guarantee, " ", f.code, "] ", f.reason)
            end
            n += count(f -> f.status === :pass, fs)
        end
        println("CHECKED scan ", g, " ", n)
    end
    return nothing
end

# Every function of another package the package adds methods to, with the guarantees its methods
# are held to here. A method of a function missing here fails the item, so a new one is listed when
# it is written. The module sweeps hold `showerror` and `show` to every guarantee, and this
# listing judges their type stability a second time.
# `iterate`, `length` and `eltype` of `Basis.ShellPairs` are held to type stability here; `@test_noalloc` proves that iterating it
# allocates nothing. `close` of the threaded workspaces of `Integrals` and of their worker pool
# stops worker tasks and is held to type stability here. `length` and `push!` of `SCF.DIIS` are held
# to type stability here; `push!` forwards to `_push!`, which the module sweep holds to every
# guarantee, `:noalloc` included.
# The `==` methods of `IO.QChkDataset`, `IO.QChkGroup` and `IO.QChkContainer` extend `Base.:(==)`, so
# the listing is how the sweep names them; they are held to type stability here. The `hash` methods of
# `DFT.ShellPartition` and `DFT.AtomicGridSpec` are held to it likewise.
const OTHER_FUNCTIONS = (Base.showerror, Base.show, Base.iterate, Base.length, Base.eltype, Base.close, Base.push!, Base.:(==), Base.hash)
const OTHER_GUARANTEES = (:typestable,)
const OTHER_METHODS = Dict{Any, Tuple{Vararg{Symbol}}}(f => OTHER_GUARANTEES for f in OTHER_FUNCTIONS)

# Methods that `@enum` writes into the defining module (`Base.Enums.namemap`,
# `Base.Enums._enum_hash`, `instances`, `typemin`, `typemax`); no listing names them.
const ENUM_FUNCTIONS = (Base.Enums.namemap, Base.Enums._enum_hash, instances, typemin, typemax)

# The function of method `m` when the package does not own it, `:swept` for a function the
# package owns, or `:skip` for a method that no listing can name (keyword sorters, constructors,
# the methods `@enum` writes, and the methods `@contract` and `@verify` write into TypeContracts'
# own functions, which hold the contract's specification and are never called by the package).
function other_function(m::Method)
    ft = Base.unwrap_unionall(m.sig).parameters[1]
    (ft === typeof(Core.kwcall) || ft <: Type) && return :skip
    isdefined(ft, :instance) || return :skip
    f = ft.instance
    f in ENUM_FUNCTIONS && return :skip
    nameof(Base.moduleroot(parentmodule(f))) === :TypeContracts && return :skip
    return Base.moduleroot(parentmodule(f)) === P ? :swept : f
end

function judge_other_methods()
    nother = Dict(g => 0 for g in OTHER_GUARANTEES)
    judged = Set{Any}()
    Base.visit(Core.methodtable) do m
        m isa Method && Base.moduleroot(m.module) === P || return nothing
        f = other_function(m)
        f in (:skip, :swept) && return nothing
        gs = get(OTHER_METHODS, f, nothing)
        if isnothing(gs)
            println("FAIL unlisted other ", m.sig)
            return nothing
        end
        for mi in Base.specializations(m)
            (mi.specTypes isa DataType && Base.isdispatchtuple(mi.specTypes)) || continue
            sig = (f, Tuple(mi.specTypes.parameters[2:end]))
            push!(judged, f)
            for g in gs
                nother[g] += 1
                try
                    test_signatures([sig]; guarantees = (g,))
                catch err
                    err isa StrictMode.StrictViolation || rethrow()
                    println("FAIL other ", g, " ", mi.specTypes, " | ", oneline(err))
                end
            end
        end
        return nothing
    end
    for g in OTHER_GUARANTEES
        println("CHECKED other ", g, " ", nother[g])
    end
    for f in judged
        println("JUDGED other ", nameof(f))
    end
    return nothing
end

# The package section.
function package_section()
    # Atoms built from `String` symbols in both precisions are compiled before the workload.
    for T in (Float64, Float32)
        P.Atom("O", T[0, 0, 0])
        P.Atom("H", T[0, 0, 1]; mass = 2)
        P.Atom("O@", T[0, 0, 2])
    end
    timed(run_workload, "workload")
    for M in MODULES
        println("POLICY ", nameof(M), " ", join(StrictMode.module_policy(M), ","))
    end

    # No compiled specialization of a submodule carries an unresolved call (`test_calls`; the top module
    # owns no functions and is not swept), and every exemption is still needed (`test_exemptions`). Both
    # read the specializations the workload compiled, so they run before the judging below adds none.
    for M in MODULES
        n = try
            length(test_calls(M))
        catch err
            err isa StrictMode.StrictViolation || rethrow()
            println("FAIL calls ", nameof(M), " | ", oneline(err))
            0
        end
        println("CALLS ", nameof(M), " ", n)
        println("EXEMPT ", nameof(M), " ", length(test_exemptions(M)))
    end
    println("REASONED ", all(e -> !isempty(e.reason), StrictMode.exemptions()))
    timed(() -> judge_modules(MODULES), "judge modules")
    timed(judge_other_methods, "judge other")
    return nothing
end

# The control section. The failing control of the listing: a method of a Base function that
# `OTHER_METHODS` does not list, on a type of the package. The failing control of the gates: a
# struct of `Errors` with an abstractly typed field, a function on it that is type-unstable,
# allocates and boxes, a second such function whose name ends in `!` (the only names `:noalloc` is
# judged on), and a `showerror` method that is type-unstable.
function control_calls()
    abs2(P.Errors._ControlReal(2.0))
    c = P.Errors._Control(2.0)
    P.Errors._control_value(c)
    P.Errors._control_value!(c)
    showerror(IOBuffer(), c)
    return nothing
end

function control_section()
    EXTRA_ENTRIES[:Errors] = [:_control_value, :_control_value!]
    @eval P.Errors struct _ControlReal
        x::Float64
    end
    @eval P.Errors Base.abs2(c::_ControlReal) = c.x * c.x
    @eval P.Errors struct _Control <: Exception
        x::Real
    end
    @eval P.Errors _control_value(c::_Control) = [c.x][1] * c.x
    @eval P.Errors _control_value!(c::_Control) = [c.x][1] * c.x
    @eval P.Errors Base.showerror(io::Base.IO, c::_Control) = print(io, c.x * c.x)
    Base.invokelatest(control_calls)
    Base.invokelatest(judge_modules, (P.Errors,))
    Base.invokelatest(judge_other_methods)
    return nothing
end

# Included from another script, the file only defines the functions.
if abspath(PROGRAM_FILE) == @__FILE__
    package_section()
    println("CONTROL")
    control_section()
end
