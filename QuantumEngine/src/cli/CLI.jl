"""
    QuantumEngine.CLI

The command line `quantum_engine`: `parse_arguments` reads the words into `Arguments`, `usage` writes the help text from the same
option table, `run_command` runs the input file by the function of its run mode and returns the exit code, and `exit_code` is the
code of an error. The module computes nothing itself; `main` is the entry of the app.
"""
module CLI

using Base.Libc.Libdl: dlsym_e
using LinearAlgebra: BLAS
using StaticArrays: SVector
using StrictMode: @strict_policy
using ..Errors: @msg, BasisError, FunctionalUnavailable, InputError, InputWarning, JSONSyntaxError, NotImplemented, NumericalError, OptimizationFailed,
    SCFCancelled, SCFNotConverged
using ..IO: is_decimal_int, log_path, output_base, parse_coordinate
import ..Input
using ..Input: ComputeMode, HubbardU, InputFile, MethodSpec, RunMode, VdwKernel
using ..DFT: ONE_BLAS_THREAD
using ..Units: element
using ..Analysis: _checked_input, analysis_from_input
using ..Geometry: OptimizationStepError, _moved_atoms, neb_from_input, optimize_from_input
using ..Vibrations: freq_from_input, irc_from_input, ts_from_input
using ..Response: spectroscopy_from_input, tddft_from_input
using ..Dynamics: MDStepError, md_from_input
using ..Embedding: bsse_from_input, oniom_from_input, oniom_optimize_from_input

const VERSION = string(pkgversion(parentmodule(@__MODULE__))::VersionNumber)

include("arguments.jl")
include("run.jl")

public Arguments, parse_arguments, apply_overrides, usage, exit_code, run_command

# Whether OpenBLAS serves `dgemm_`: the forward of the trampoline library is OpenBLAS's own function. A second library can take the forward while
# OpenBLAS stays loaded. This reads the C configuration itself, because `BLAS.lbt_get_config` boxes.
function _openblas_serves()
    forward = BLAS.lbt_get_forward("dgemm_", :ilp64)
    libraries = unsafe_load(ccall((:lbt_get_config, BLAS.libblastrampoline), Ptr{BLAS.lbt_config_t}, ())).loaded_libs
    k = 1
    # The list of libraries ends with a null pointer.
    while (entry = unsafe_load(libraries, k)) != C_NULL
        library = unsafe_load(entry)
        if occursin("openblas", unsafe_string(library.libname))
            dlsym_e(library.handle, "dgemm_" * unsafe_string(library.suffix)) == forward && return true
        end
        k += 1
    end
    return false
end

# Whether the workers of an exchange-correlation term take one BLAS thread: when OpenBLAS serves the matrix products and no variable that
# it reads its number of threads from is set.
_one_blas_thread() =
    !any(name -> haskey(ENV, name), ("OPENBLAS_NUM_THREADS", "GOTO_NUM_THREADS", "OMP_NUM_THREADS")) && _openblas_serves()

function (@main)(args::Vector{String})
    ONE_BLAS_THREAD[] = _one_blas_thread()
    return run_command(args)
end

# Compiles every run mode into the package image: without it the first command of each process, `version` included, compiles them all.
@assert precompile(main, (Vector{String},))

# Last statement: the policy checks the methods defined above it. The module owns no name ending in !.
@strict_policy (:typestable, :noboxing)

end
