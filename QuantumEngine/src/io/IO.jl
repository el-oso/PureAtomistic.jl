"""
    QuantumEngine.IO

Molecule files and output. The xyz reader (every frame) and writer, and the PDB and CIF readers:
each reader reads in strict mode by default, where every input the oracle accepts silently but
that is not valid is an `InputError`, or in lenient mode, where it takes the oracle's value and
records an `InputWarning`. Positions are in bohr; the files hold Å. The `Logger`, which writes
each line to standard output and to the log file, the oracle's fixed output lines, and the
Rust-compatible number formats they are built from. The Molden data types, with their writer and
reader. `RunLog`, the log stream of a run, which can also write to standard output. The Q-CHK checkpoint container, a flat binary tree of named groups of typed datasets and
attributes.
"""
module IO

using StaticArrays: SVector
using Parsers: Parsers
using Printf: @sprintf
using StrictMode: @strict_policy
using ..Errors: @msg, InputError, InputWarning, JSONSyntaxError
using ..Units: ANGSTROM_TO_BOHR, BOHR_TO_ANGSTROM, element
using ..System: System, Atom

include("lines.jl")
include("xyz.jl")
include("pdb.jl")
include("cif.jl")
include("format.jl")
include("logger.jl")
include("runlog.jl")
include("molden.jl")
include("json.jl")
include("container.jl")

export XYZFrame, read_xyz, write_xyz, read_pdb, read_cif
export Verbosity, Silent, Low, Normal, High, verbosity_from_input, Logger, log_print, log_success,
    log_warning, log_error, log_heading, log_box, log_section, print_atom_table, print_total_energy, log_final_results, log_run_end,
    report_optimization_step
public input_line, is_decimal_int, reject_or_warn, parse_coordinate, is_path_separator, fmt_fixed, fmt_exp, fmt_int, fmt_str, FORMAT_PRECISIONS, log_path, output_base, check_outputs
public RunLog, with_run_log
public MoldenShell, MoldenOrbitals, MoldenData, write_molden, read_molden
public JSONKind, JSONValue, parse_json_value, write_json
public QChkDataset, QChkGroup, QChkContainer, write_qchk, read_qchk, read_dataset, read_attribute, qchk_groups, qchk_datasets, qchk_attributes


# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
