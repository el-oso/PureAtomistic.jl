"""
    QuantumEngine.CLI

The command line `quantum_engine`: `parse_arguments` reads the words into `Arguments`, `usage` writes the help text from the same
option table, `run_command` runs the input file by the function of its run mode and returns the exit code, and `exit_code` is the
code of an error. The module computes nothing itself; `main` is the entry of the app.
"""
module CLI

using StaticArrays: SVector
using StrictMode: @strict_policy
using ..Errors: @msg, BasisError, FunctionalUnavailable, InputError, InputWarning, JSONSyntaxError, NotImplemented, NumericalError, OptimizationFailed,
    SCFCancelled, SCFNotConverged
using ..IO: is_decimal_int, log_path, output_base, parse_coordinate
import ..Input
using ..Input: ComputeMode, HubbardU, InputFile, MethodSpec, RunMode, VdwKernel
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

(@main)(args::Vector{String}) = run_command(args)

# Compiles every run mode into the package image: without it the first command of each process, `version` included, compiles them all.
@assert precompile(main, (Vector{String},))

# Last statement: the policy checks the methods defined above it. The module owns no name ending in !.
@strict_policy (:typestable, :noboxing)

end
