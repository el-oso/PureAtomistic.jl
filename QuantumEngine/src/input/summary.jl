# The head of the log of a run.

"""
    log_summary(lg::Logger, inp::InputFile, mol::Molecule, mode::RunMode) -> nothing

Write the head of the log of a run of `inp` in the mode `mode` at level `Normal`: the title, the method with its reference, the basis set, the electrons, the
multiplicity and the charge of `mol`, the dispersion correction, the mode, the energy threshold of the self-consistent field and the processor, then the atoms of `mol`
([`print_atom_table`](@ref QuantumEngine.IO.print_atom_table)). The lines are the oracle's, which writes `RHF` for an unrestricted Hartree–Fock reference as well.
An input without a title has no line for it.
"""
function log_summary(lg::Logger, inp::InputFile, mol::Molecule, mode::RunMode)
    log_heading(lg, "Calculation Summary")
    line(label, value) = log_print(lg, Normal, fmt_str(label, 14) * value)
    isempty(inp.title) || line("Title:", inp.title)
    line("Method:", isnothing(inp.oniom) ? _method_title(inp) : "ONIOM")
    line("Basis Set:", inp.basis)
    line("Electrons:", fmt_int(nelectrons(mol), 0))
    line("Multiplicity:", fmt_int(mol.multiplicity, 0))
    line("Charge:", fmt_int(mol.charge, 0))
    line("Dispersion:", inp.dispersion || inp.vdw_kernel === D3BJ ? "D3(BJ)" : "None")
    line("Run Mode:", mode === TransitionState ? "TransitionStateSearch" : mode === NEB ? "NudgedElasticBand" : String(Symbol(mode)))
    line("Convergence:", fmt_exp(inp.scf_convergence, 1))
    line("Acceleration:", String(Symbol(inp.compute_mode)))
    log_section(lg, "Initial Geometry (Bohr)")
    print_atom_table(lg, mol.atoms)
    return nothing
end

"""
    run_logger(log::IO, inp::InputFile, mol::Molecule, mode::RunMode) -> Logger

The logger of a run of `inp` on its open log, at the input's verbosity, after it has written the head of the log ([`log_summary`](@ref)).
"""
function run_logger(log::Base.IO, inp::InputFile, mol::Molecule, mode::RunMode)
    lg = Logger(devnull, log; verbosity = verbosity_from_input(inp.verbosity))
    log_summary(lg, inp, mol, mode)
    return lg
end

# The method of `inp` as the oracle names it, with the reference that runs.
function _method_title(inp::InputFile)
    kind, reference = inp.method.kind, inp.method.reference
    r = reference === RestrictedOpen ? "ROHF" : reference === Unrestricted || (reference === AutoReference && inp.multiplicity != 1) ? "UHF" : "RHF"
    kind === HF && return r
    kind === MP2 && return "RI-MP2 (on " * r * ")"
    kind === BWS2 && return "BWs2 (Size-Consistent Brillouin-Wigner)"
    kind === CCSD && return "RI-CCSD (on " * r * ")"
    kind === CCSD_T && return "RI-CCSD(T) (on " * r * ")"
    kind === RPA && return r == "RHF" ? "RI-RPA (on PBE0-RHF/RKS)" : "RI-RPA (on PBE0-UHF/UKS)"
    kind === B2PLYP && return "B2PLYP Double Hybrid"
    kind === MPW2PLYP && return "mPW2PLYP Double Hybrid"
    kind === DSD_PBEP86 && return "DSD-PBEP86 Double Hybrid"
    return String(Symbol(kind))
end
