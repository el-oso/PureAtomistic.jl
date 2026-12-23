# The entry of the trimmed executable `quantum_engine`: the command line of `QuantumEngine.CLI` (`quantum_engine --help`) with the basis
# files of the bundle. Run untrimmed (`julia --project=juliac juliac/entry.jl run FILE`) it does the same with those of the package.
using QuantumEngine.CLI: CLI

# Julia's method splats its arguments into the message, which does not trim for `eachindex` over three or more arrays. JuliaC's own
# replacement takes an index style as its first argument, where Julia 1.13 passes a string, so it never applies. Only the build
# defines this method: in any other process it would invalidate the compiled code of the package.
if Base.generating_output()
    @eval Base @noinline throw_eachindex_mismatch_indices(indices_str, indsA, indsBs...) =
        throw(DimensionMismatch("all inputs to eachindex must have the same indices"))
end

module Bundle

    using StrictMode: @strict_policy

    # Sets `QUANTUM_ENGINE_BASIS_DIR`, when it is unset or empty, to the `basis_sets/` beside the directory `bindir` of the program, if there is one.
    function use_basis_files(bindir::String)
        dir = joinpath(bindir, "..", "basis_sets")
        if isempty(get(ENV, "QUANTUM_ENGINE_BASIS_DIR", "")) && isdir(dir)
            ENV["QUANTUM_ENGINE_BASIS_DIR"] = dir
        end
        return nothing
    end

    # Last statement: the policy checks the method defined above it. The module owns no name ending in !.
    @strict_policy (:typestable, :noboxing)

end

# JuliaC needs `main` in `Main`, outside a module; both functions it calls are under the policy. `Sys.BINDIR` is the `bin/` of the bundle,
# unless the variable `JULIA_BINDIR` names another directory.
function (@main)(args::Vector{String})::Cint
    Bundle.use_basis_files(Sys.BINDIR)
    return CLI.run_command(args)
end
