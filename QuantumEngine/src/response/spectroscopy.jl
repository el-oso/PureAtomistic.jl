# All spectra of an input file from one self-consistent field, with the oracle's tables and files.

"""
    write_raman_table(io, va::VibrationalAnalysis, S)

Write the oracle's table of Raman activities `S` (Å⁴/amu, one per mode of `va`): the vibrations above 50 cm⁻¹ with their mode numbers in
[`write_frequency_table`](@ref QuantumEngine.Vibrations.write_frequency_table) and frequencies.
"""
write_raman_table(io::Base.IO, va::VibrationalAnalysis, S::AbstractVector) = _write_mode_table(io, va, S, "RAMAN SCATTERING ACTIVITIES", " Activity ")

"""
    write_polarizability_table(io, α)

Write the oracle's table of the static polarizability `α` (a₀³, `3 × 3`) and a third of its trace.
"""
function write_polarizability_table(io::Base.IO, α::AbstractMatrix{<:AbstractFloat})
    size(α) == (3, 3) || throw(DimensionMismatch(@msg("response: the polarizability is $(size(α, 1))×$(size(α, 2)), not 3×3")))
    Base.require_one_based_indexing(α)
    write(io, "\n╔══════════════════════════════════════════╗\n║       STATIC POLARIZABILITY TENSOR       ║\n╠══════════════════════════════════════════╣\n")
    write(io, "║      x           y           z           ║\n")
    for (i, axis) in enumerate(("x", "y", "z"))
        write(io, "║ ", axis, " │", fmt_fixed(α[i, 1], 10, 4), " │", fmt_fixed(α[i, 2], 10, 4), " │", fmt_fixed(α[i, 3], 10, 4), " ║\n")
    end
    write(io, "╠══════════════════════════════════════════╣\n║ Isotropic: ", fmt_fixed((α[1, 1] + α[2, 2] + α[3, 3]) / 3, 23, 4), " ║\n")
    write(io, "╚══════════════════════════════════════════╝\n")
    return nothing
end

"""
    write_pes_table(io, lines)

Write the oracle's list of photoelectron lines, pairs of a binding energy (eV) and an intensity, as [`koopmans_pes`](@ref) returns them.
"""
function write_pes_table(io::Base.IO, lines::AbstractVector{<:Tuple{AbstractFloat, AbstractFloat}})
    write(io, "\n╔══════════════════════════════════════════════════════════╗\n║     Photoelectron Spectrum (PES) - Koopmans' Theorem     ║\n")
    write(io, "╚══════════════════════════════════════════════════════════╝\n\nState   Binding Energy (eV)   Intensity\n", "-"^39, "\n")
    for (k, (energy, intensity)) in enumerate(lines)
        write(io, fmt_int(k, 5), fmt_fixed(energy, 18, 4), fmt_fixed(intensity, 12, 4), "\n")
    end
    return nothing
end

# The lines `(x, y)` in `<base>.<kind>_peaks.csv` and their curve of the given line shape on `grid` in `<base>.<kind>_curve.csv`.
function _write_lines(
        base::String, kind::String, xname::String, peak::String, curve::String, x::Vector{Float64}, y::Vector{Float64}, grid::Vector{Float64},
        broadening::Symbol, width::Float64,
    )
    open(io -> write_spectrum_csv(io, xname, peak, x, y), base * "." * kind * "_peaks.csv", "w")
    open(io -> write_spectrum_csv(io, xname, curve, grid, broaden(x, y, grid; broadening, width)), base * "." * kind * "_curve.csv", "w")
    return nothing
end

const _SPECTRA = ("ir", "raman", "pes", "uv", "ecd")

# The run by the type of the input's method, as `_tddft_run`.
_spectroscopy_run(::AbstractMethod, ev::Evaluator{Float64}, inp::Input.InputFile, mol::Molecule{Float64}, logfile::String, echo::Bool) =
    throw(NotImplemented("10 §input", @msg("response: the spectra of an input file are built for Hartree–Fock and Kohn–Sham methods, not for the method $(lowercase(string(Symbol(inp.method.kind))))")))
function _spectroscopy_run(m::WithSolvation, ev::Evaluator{Float64}, inp::Input.InputFile, mol::Molecule{Float64}, logfile::String, echo::Bool)
    m.options.model === :none ||
        throw(NotImplemented("10 §solvent", "response: excited states in a solvent are not built: they need the response of the solvent's electrons alone"))
    return _spectroscopy_run(m.method, ev, inp, mol, logfile, echo)
end
function _spectroscopy_run(m::Union{HartreeFock, KohnShamWord}, ev::Evaluator{Float64}, inp::Input.InputFile, mol::Molecule{Float64}, logfile::String, echo::Bool)
    _check_scf_hessian(ev, mol)
    bs = build_basis(mol, ev.basis, Float64)
    method = _method_for(m, mol, ev.aux, Float64)
    limited = _with_workers(ev, run_workers(method, bs, ev.nworkers))
    # One branch per reference, so that each call below is concretely typed.
    _runs_unrestricted(ev, mol) && return _spectroscopy_run(UnrestrictedReference(), limited, method, inp, mol, bs, logfile, echo, ev.nworkers)
    return _spectroscopy_run(RestrictedReference(), limited, method, inp, mol, bs, logfile, echo, ev.nworkers)
end

function _spectroscopy_run(ref::Union{RestrictedReference, UnrestrictedReference}, ev::Evaluator{Float64}, method, inp::Input.InputFile, mol::Molecule{Float64}, bs::BasisSet{Float64}, logfile::String, echo::Bool, nworkers::Int)
    _check_raman_memory(ref, ev, bs)
    # The Hessian reads fitted integrals from memory, on every path.
    scf, builder = _converged_run(ref, ev, method, mol, bs, _check_in_core)
    H, E, G, apt, residual, iterations = _scf_hessian(ev, mol, bs, builder, scf, 1.0e-8, 50, true)
    hr = HessianResult{Float64}(Symmetric((H .+ transpose(H)) ./ 2), E, G, apt, residual, iterations, :scf)
    va = analyze(hr, mol; average_masses = true)
    ir = ir_intensities(hr, va)
    α, dα = _field_derivatives(scf, builder, ev, mol, bs, 1.0e-8, 50)
    raman = raman_activities(dα, va)
    lines = koopmans_pes(scf)
    options = TDOptions{Float64}(; nstates = inp.tddft_states)
    base = output_base(logfile)
    text = IOBuffer()
    logger = Logger(devnull, text; verbosity = verbosity_from_input(inp.verbosity))
    log_print(logger, Normal, "  Ground State Energy: " * fmt_fixed(E, 18, 10) * " Hartree")
    states = tddft(scf, builder, mol, bs; options, logger, nworkers = ev.nworkers, memory_limit_bytes = ev.memory_limit_bytes)
    write_pes_table(text, lines)
    _write_orbital_table(text, states, scf, bs, mol)
    write_frequency_table(text, va)
    write_ir_table(text, va, ir)
    write_raman_table(text, va, raman)
    log_print(logger, Normal, "\nVibrational circular dichroism and Raman optical activity are not computed (roadmap step 24).")
    write_polarizability_table(text, (α + transpose(α)) / 2)
    write_uv_table(text, states)
    shown = [m for m in eachindex(va.frequencies_cm) if va.frequencies_cm[m] >= MODE_TR_CM1]
    ν, wavenumbers = va.frequencies_cm[shown], collect(400.0:2.0:4000.0)
    _write_lines(base, "ir", "Frequency_cm-1", "Intensity_km_mol", "Absorbance_a_u", ν, ir[shown], wavenumbers, :lorentzian, 8.0)
    _write_lines(base, "raman", "Frequency_cm-1", "Activity_A4_amu", "Intensity_a_u", ν, raman[shown], wavenumbers, :lorentzian, 8.0)
    _write_lines(base, "pes", "Binding_Energy_eV", "Intensity", "Photoelectron_Current_a_u", map(first, lines), map(last, lines), collect(5.0:0.05:35.0), :gaussian, 0.2)
    _write_spectra(base, states)
    files = String[base * "." * kind * part for kind in _SPECTRA for part in ("_peaks.csv", "_curve.csv")]
    log_final_results(logger, E, files, nworkers)
    _write_text(logfile, text, echo)
    return (;
        energy = E, hessian = hr, analysis = va, ir_intensities = ir, raman_activities = raman, polarizability = (α + transpose(α)) / 2,
        photoelectron_lines = lines, excitation_energies = Float64[e.energy for e in states],
        oscillator_strengths = Float64[e.oscillator_strength for e in states], rotatory_strengths = Float64[e.rotatory_strength for e in states],
    )
end

"""
    spectroscopy_from_input(path; output = nothing, echo = false, nworkers = 1, memory_limit_bytes = 512_000_000)
        -> (; energy, hessian, analysis, ir_intensities, raman_activities, polarizability, photoelectron_lines, excitation_energies, oscillator_strengths, rotatory_strengths)

All spectra of the input file `path` (`run_mode spectroscopy`) from one self-consistent field, converged as for the frequencies of
[`freq_from_input`](@ref QuantumEngine.Vibrations.freq_from_input): the Hessian and its harmonic analysis with average atomic weights, the infrared intensities (km/mol), the Raman
activities (Å⁴/amu, [`raman_activities`](@ref)), the static polarizability (a₀³), the photoelectron lines ([`koopmans_pes`](@ref)), and
`num_tddft_states` excited singlets (or states of an open shell) of the input's own method in the Tamm–Dancoff approximation ([`tddft`](@ref)), energies in Ha.

The log goes to the file named by the input's `output` setting or `output` (`<input>.log` by default), with a table of each, the energy and the names of the files. Beside it, with the log's name in place
of `<base>`, `<base>.<kind>_peaks.csv` holds the lines and `<base>.<kind>_curve.csv` their curve, for the kinds `ir`, `raman`, `pes`, `uv` and `ecd`, in the
oracle's layout, grids and line widths. Vibrational circular dichroism and Raman optical activity are not computed, and the log says so.

The files are written when every result is there, over those of an earlier run. Throws, before anything is computed, an `ArgumentError` for another run mode, for no states, for another
`tddft_method` than `tda`, for `tddft_triplets`, for smearing and for an output that would overwrite the input, and `NotImplemented` for `run nmr`, for `compute_soc`, for a double hybrid, for a method other than Hartree–Fock and Kohn–Sham and for a
solvent; and, before the self-consistent field, an `ArgumentError` when the matrices or the fitted integrals do not fit below `memory_limit_bytes`.

An input that is parsed already is given before its path, `spectroscopy_from_input(inp::InputFile, path; ...)`: `path` then only names the outputs.
With `echo` the log also goes to standard output.
"""
spectroscopy_from_input(path::AbstractString; kw...) = spectroscopy_from_input(Input.parse_input(path).input, path; kw...)
function spectroscopy_from_input(inp::Input.InputFile, path::AbstractString; output::Union{Nothing, AbstractString} = nothing, echo::Bool = false, nworkers::Integer = 1, memory_limit_bytes::Integer = 512_000_000)
    inp.run_mode === Input.NMR && throw(NotImplemented("24 §NMR", "response: the NMR shieldings of run nmr are not built"))
    inp.run_mode === Input.Spectroscopy ||
        throw(ArgumentError(@msg("response: spectroscopy_from_input runs the mode spectroscopy, the input asks for $(string(inp.run_mode))")))
    inp.tddft_states >= 1 || throw(ArgumentError(@msg("response: num_tddft_states must be at least 1, got $(inp.tddft_states)")))
    inp.tddft_method === Input.TDA && !inp.tddft_triplets ||
        throw(ArgumentError("response: run_mode spectroscopy gives the singlets of the Tamm–Dancoff approximation; run tddft takes tddft_method and tddft_triplets"))
    inp.compute_soc && throw(NotImplemented("20 §spin-orbit coupling", "response: the spin-orbit couplings of compute_soc are not built"))
    logfile = log_path(path, isnothing(output) ? inp.output : String(output))
    base = output_base(logfile)
    check_outputs(path, (logfile, ntuple(k -> base * "." * _SPECTRA[(k + 1) ÷ 2] * (isodd(k) ? "_peaks.csv" : "_curve.csv"), Val(10))...))
    mol = Input.molecule(inp)
    return _with_input_evaluator(inp, Int(nworkers), Int(memory_limit_bytes), 0.0) do make
        ev = make()
        ev.options = _frequency_options(ev.options, inp.conv_tol_density)
        _spectroscopy_run(ev.method, ev, inp, mol, logfile, echo)
    end
end
