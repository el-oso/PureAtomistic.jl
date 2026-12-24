# The frequency run of an input file and the oracle's tables.

# The SCF threshold of a frequency run: the second derivatives are read from the converged SCF, whatever the
# input's `scf_convergence` asks for.
const FREQ_SCF_TOL = 1.0e-10

# The magnitude, in cm⁻¹, below which the oracle labels a mode a translation or rotation and above which
# an imaginary frequency counts as an imaginary mode.
const MODE_TR_CM1 = 50.0

# kcal/mol per Ha, and J per cal, as the oracle's report converts them.
const THERMO_KCAL_PER_HARTREE = 627.509
const THERMO_JOULE_PER_CAL = 4.184

# The pressure of one atmosphere in Pa.
const ATM_PA = 101325

# Every eigenpair of the projected Hessian that `va` holds, ascending in eigenvalue: `(λ, ν, vib)` with the
# eigenvalue `λ` in Ha/(bohr² amu), its frequency `ν` in cm⁻¹ and `vib` the index of its mode in
# `va.frequencies_cm`, 0 for a rigid motion. A tie keeps the vibrations first.
function _mode_rows(va::VibrationalAnalysis{T}) where {T}
    nv, nt = length(va.frequencies_cm), length(va.tr_eigenvalues)
    λ = Vector{T}(undef, nv + nt)
    ν = Vector{T}(undef, nv + nt)
    vib = zeros(Int, nv + nt)
    for k in 1:nv
        f = va.frequencies_cm[firstindex(va.frequencies_cm) + k - 1]
        λ[k] = sign(f) * (f / T(FREQ_CM1))^2
        ν[k] = f
        vib[k] = k
    end
    for k in 1:nt
        l = va.tr_eigenvalues[firstindex(va.tr_eigenvalues) + k - 1]
        λ[nv + k] = l
        ν[nv + k] = sign(l) * sqrt(abs(l)) * T(FREQ_CM1)
    end
    order = sortperm(λ; alg = MergeSort)
    return λ[order], ν[order], vib[order]
end

function _mode_type(ν::Real)
    abs(ν) < MODE_TR_CM1 && return "T/R   "
    return ν < 0 ? "Im    " : "Vib   "
end

"""
    write_frequency_table(io, va::VibrationalAnalysis)

Write the oracle's table of vibrational frequencies: a row for every eigenpair of the projected
Hessian, ascending in eigenvalue, with the mode number, the frequency (cm⁻¹), its type (`T/R` below
50 cm⁻¹ in magnitude, `Im` for an imaginary mode, else `Vib`) and the eigenvalue (Ha/(bohr² amu)),
then the verdict on the stationary point: no frequency below −50 cm⁻¹ is a minimum, one a transition
state, more a higher-order saddle point. The rows of the rigid motions are the `tr_eigenvalues` of
`va`, whose values are numerical noise; an analysis without them lists the vibrations alone.
"""
function write_frequency_table(io::Base.IO, va::VibrationalAnalysis)
    λ, ν, _ = _mode_rows(va)
    write(io, "\n╔════════════════════════════════════════════════════╗\n")
    write(io, "║            VIBRATIONAL FREQUENCIES                 ║\n")
    write(io, "╠══════╤══════════════════╤══════════╤═══════════════╣\n")
    write(io, "║ Mode │ Frequency (cm^-1) │  Type    │  Eigenvalue   ║\n")
    write(io, "╟──────┼──────────────────┼──────────┼───────────────╢\n")
    nimag = 0
    for i in eachindex(ν)
        write(io, "║ ", fmt_int(i, 4), " │ ", fmt_fixed(ν[i], 16, 4), " │ ", fmt_str(_mode_type(ν[i]), 8), " │ ", fmt_fixed(λ[i], 13, 6), " ║\n")
        ν[i] < -MODE_TR_CM1 && (nimag += 1)
    end
    write(io, "╚══════╧══════════════════╧══════════╧═══════════════╝\n")
    if iszero(nimag)
        write(io, "✓ Local Minimum verified (zero imaginary frequencies).\n")
    elseif isone(nimag)
        write(io, "✓ Transition State verified (exactly one imaginary frequency).\n")
    else
        write(io, "⚠ Warning: Higher-order saddle point found (", string(nimag), " imaginary frequencies).\n")
    end
    return nothing
end

"""
    write_thermo_report(io, th::Thermochemistry)

Write the oracle's thermochemistry report: the temperature (K) and pressure (atm), the zero-point
energy, internal energy, enthalpy and Gibbs energy in Ha and kcal/mol, and the translational,
rotational, vibrational, electronic and total entropy in J/(mol K) and cal/(mol K).
"""
function write_thermo_report(io::Base.IO, th::Thermochemistry)
    write(io, "\n╔══════════════════════════════════════════════════════╗\n")
    write(io, "║          THERMOCHEMICAL ANALYSIS (RRHO)              ║\n")
    write(io, "╠══════════════════════════════════════════════════════╣\n")
    write(io, "║ Temperature:  ", fmt_fixed(th.temperature, 10, 2), " K                            ║\n")
    write(io, "║ Pressure:     ", fmt_fixed(th.pressure / ATM_PA, 10, 2), " atm                          ║\n")
    write(io, "╠══════════════════════════════════════════════════════╣\n")
    write(io, "║ Energy Components           Hartree      kcal/mol    ║\n")
    write(io, "╟──────────────────────────────────────────────────────╢\n")
    for (label, E) in (
            ("Zero-Point Energy (ZPE)  ", th.zpe), ("Internal Energy (U)      ", th.U),
            ("Enthalpy (H)             ", th.H), ("Gibbs Free Energy (G)    ", th.G),
        )
        write(io, "║ ", label, fmt_fixed(E, 11, 6), "  ", fmt_fixed(E * THERMO_KCAL_PER_HARTREE, 12, 3), " ║\n")
    end
    write(io, "╠══════════════════════════════════════════════════════╣\n")
    write(io, "║ Entropy Components (S)      J/(mol·K)   cal/(mol·K)  ║\n")
    write(io, "╟──────────────────────────────────────────────────────╢\n")
    for (label, S) in (
            ("Translational            ", th.S.trans), ("Rotational               ", th.S.rot),
            ("Vibrational              ", th.S.vib), ("Electronic               ", th.S.elec),
        )
        write(io, "║ ", label, fmt_fixed(S, 11, 4), "  ", fmt_fixed(S / THERMO_JOULE_PER_CAL, 12, 4), " ║\n")
    end
    write(io, "╟──────────────────────────────────────────────────────╢\n")
    write(io, "║ TOTAL ENTROPY            ", fmt_fixed(th.S.total, 11, 4), "  ", fmt_fixed(th.S.total / THERMO_JOULE_PER_CAL, 12, 4), " ║\n")
    write(io, "╚══════════════════════════════════════════════════════╝\n")
    return nothing
end

"""
    write_ir_table(io, va::VibrationalAnalysis, I::AbstractVector)

Write the oracle's table of infrared intensities: a row for every mode of `va` at 50 cm⁻¹ or above, with
the number of its row in [`write_frequency_table`](@ref), its frequency (cm⁻¹) and its intensity
`I[m]` (km/mol), `I` holding one intensity per mode of `va` as [`ir_intensities`](@ref) returns them.
Throws a `DimensionMismatch` when `I` has another length.
"""
write_ir_table(io::Base.IO, va::VibrationalAnalysis, I::AbstractVector) =
    _write_mode_table(io, va, I, "INFRARED (IR) INTENSITIES  ", " Intensity")

# One value per mode of `va` in the oracle's layout: the vibrations above 50 cm⁻¹, each with the number of its row in the table of
# frequencies. `title` has 27 characters and `column` 10.
function _write_mode_table(io::Base.IO, va::VibrationalAnalysis, I::AbstractVector, title::String, column::String)
    Base.require_one_based_indexing(I)
    length(I) == length(va.frequencies_cm) ||
        throw(DimensionMismatch(@msg("vibrations: $(length(I)) intensities for $(length(va.frequencies_cm)) modes")))
    _, ν, vib = _mode_rows(va)
    write(io, "\n╔════════════════════════════════════════════════════╗\n")
    write(io, "║          ", title, "               ║\n")
    write(io, "╠══════╤══════════════════╤═════════════╤════════════╣\n")
    write(io, "║ Mode │ Frequency (cm^-1) │  Type       │ ", column, " ║\n")
    write(io, "╟──────┼──────────────────┼─────────────┼────────────╢\n")
    for i in eachindex(ν)
        (iszero(vib[i]) || ν[i] < MODE_TR_CM1) && continue
        write(io, "║ ", fmt_int(i, 4), " │ ", fmt_fixed(ν[i], 16, 4), " │ Vibrational │ ", fmt_fixed(I[vib[i]], 10, 4), " ║\n")
    end
    write(io, "╚══════╧══════════════════╧═════════════╧════════════╝\n")
    return nothing
end

# The run header of the oracle's thermochemistry section: the conditions of the report and the molecule's
# symmetry number and multiplicity.
function _write_thermo_conditions(io::Base.IO, th::Thermochemistry, symmetry_number::Real, multiplicity::Integer)
    write(io, "\n╔════════════════════════════════════════╗\n")
    write(io, "║          THERMOCHEMISTRY (RRHO)        ║\n")
    write(io, "╚════════════════════════════════════════╝\n")
    write(io, "Conditions: T = ", fmt_fixed(th.temperature, 0, 2), " K, P = ", fmt_fixed(th.pressure / ATM_PA, 0, 2), " atm\n")
    write(io, "Symmetry Number: ", fmt_fixed(symmetry_number, 0, 1), "\n")
    write(io, "Multiplicity:    ", string(multiplicity), "\n")
    return nothing
end

# `o` with the thresholds that `scf_convergence = FREQ_SCF_TOL` gives, `density_tol` being the input's
# `conv_tol_density`.
function _frequency_options(o::SCFOptions{T}, density_tol::Union{Nothing, Float64}) where {T}
    e, c, d, _ = SCF._tolerances(T, FREQ_SCF_TOL, nothing, density_tol)
    vals = map(
        f -> f === :energy_tol ? e : f === :commutator_tol ? c : f === :density_tol ? d : getfield(o, f),
        fieldnames(SCFOptions{T}),
    )
    return SCFOptions{T}(vals...)
end

# `mol` with its atoms moved to the columns of `X` (bohr).
function _moved(mol::Molecule{T}, X::AbstractMatrix) where {T}
    atoms = mol.atoms
    size(X) == (3, length(atoms)) ||
        throw(DimensionMismatch(@msg("vibrations: the geometry is $(size(X, 1)) × $(size(X, 2)) for $(length(atoms)) atoms")))
    moved = Vector{Atom{T}}(undef, length(atoms))
    for (c, a) in enumerate(atoms)
        moved[c] = Atom{T}(a.Z, a.symbol, SVector{3, T}(X[1, c], X[2, c], X[3, c]), a.ghost, a.mass)
    end
    return Molecule(moved; charge = mol.charge, multiplicity = mol.multiplicity, point_charges = mol.point_charges)
end

# The geometry the frequencies are taken at: `mol`, or for `optfreq` the minimum the optimization of the
# oracle's `optfreq` settings finds, its steps logged to `log`.
function _frequency_geometry(ev, inp::Input.InputFile, mol::Molecule{Float64}, log::Base.IO)
    constraints = Geometry.Constraint{Float64}[Geometry.Constraint(c, mol) for c in inp.constraints]
    options = Geometry.OptimizationOptions{Float64}(; max_steps = inp.max_iterations, grad_tol = 5.0e-4, require_all = false)
    res = Geometry.optimize(
        ev, mol; optimizer = Geometry.RICOptimizer{Float64}(), constraints, options, log, memory_limit_bytes = ev.memory_limit_bytes,
    )
    res.converged ||
        throw(OptimizationFailed(@msg("geometry: the optimization of optfreq did not converge in $(res.steps) steps; no frequencies are computed")))
    return _moved(mol, res.geometry)
end

function _frequency_run(ev, inp::Input.InputFile, mol::Molecule{Float64}, logfile::String, echo::Bool, nworkers::Int)
    _check_scf_hessian(ev, mol)
    optfreq = inp.run_mode === Input.OptFreq
    at = optfreq ? with_run_log(log -> (Input.run_logger(log, inp, mol, inp.run_mode); _frequency_geometry(ev, inp, mol, log)), logfile; echo) : mol
    ev.options = _frequency_options(ev.options, inp.conv_tol_density)
    hr = hessian(ev, at)
    va = analyze(hr, at; average_masses = true)
    th = thermochemistry(va, at, hr.energy; temperature = inp.temperature, P_atm = inp.pressure, symmetry_number = inp.symmetry_number)
    ir = ir_intensities(hr, va)
    # Without an optimization the log is opened when every result is there, so that a run that fails leaves an earlier log as it is.
    with_run_log(logfile; echo, append = optfreq) do io
        optfreq || Input.run_logger(io, inp, mol, inp.run_mode)
        write_frequency_table(io, va)
        _write_thermo_conditions(io, th, inp.symmetry_number, at.multiplicity)
        write_thermo_report(io, th)
        write_ir_table(io, va, ir)
        log_final_results(_run_logger(io, inp), hr.energy, String[], nworkers)
    end
    return (; hessian = hr, analysis = va, thermo = th, ir, atoms = at.atoms)
end

"""
    freq_from_input(path; output = nothing, echo = false, nworkers = 1, memory_limit_bytes = 512_000_000)
        -> (; hessian, analysis, thermo, ir, atoms)

The vibrational frequencies of the input file `path`, for the run modes `freq` and `optfreq`: the Hessian
([`hessian`](@ref)) of the method, basis set and SCF settings the input names, at the input geometry or,
for `optfreq`, at the minimum found by a [`RICOptimizer`](@ref QuantumEngine.Geometry.RICOptimizer)
under the oracle's settings (largest gradient component below `5e-4`, at most `max_iterations` steps, the
oracle's stopping rule, the input's constraints); its harmonic analysis ([`analyze`](@ref)) with the
standard atomic weights; the thermochemistry ([`thermochemistry`](@ref)) at the input's
`temperature`, `pressure` and `symmetry_number`; and the infrared intensities ([`ir_intensities`](@ref)).
The SCF of the Hessian converges to `1e-10` of the energy, as the oracle's displaced SCFs do, whatever
the input's `scf_convergence`. The result is a named tuple of the [`HessianResult`](@ref),
[`VibrationalAnalysis`](@ref), [`Thermochemistry`](@ref), the intensities in km/mol and the `atoms` at the geometry of the Hessian.
Hartree–Fock and Kohn–Sham methods run, with and without density fitting; an input of a double hybrid or MP2
throws `NotImplemented`. The rigid motions of the molecule are projected out also when the input holds point charges, which fix it
in place; `analyze(r.hessian, mol; project = false)` keeps them.

The log goes to the file named by the input's `output` setting or `output` (`<input>.log` by default): the summary of the input, for
`optfreq` the oracle's `[OPT]` line of each optimization step, then, for both modes, the tables of
[`write_frequency_table`](@ref), the thermochemistry section of the oracle, [`write_thermo_report`](@ref)
and [`write_ir_table`](@ref), and last the energy at that geometry. A run whose log would overwrite the input file throws an `ArgumentError`
before it starts.

Throws an `ArgumentError` for another run mode, an `OptimizationFailed` when the optimization of `optfreq`
does not converge, and `NotImplemented` for an input whose Hessian is not built (as [`hessian`](@ref)) or
whose gradient is not (as [`gradient_from_input`](@ref QuantumEngine.Gradients.gradient_from_input)).

An input that is parsed already is given before its path, `freq_from_input(inp::InputFile, path; ...)`: `path` then only names the outputs.
With `echo` the log also goes to standard output.
"""
freq_from_input(path::AbstractString; kw...) = freq_from_input(Input.parse_input(path).input, path; kw...)
function freq_from_input(
        inp::Input.InputFile, path::AbstractString; output::Union{Nothing, AbstractString} = nothing, echo::Bool = false, nworkers::Integer = 1,
        memory_limit_bytes::Integer = 512_000_000,
    )
    inp.run_mode === Input.Frequency || inp.run_mode === Input.OptFreq ||
        throw(ArgumentError(@msg("vibrations: freq_from_input runs the modes freq and optfreq, the input asks for $(string(inp.run_mode))")))
    logfile = log_path(path, isnothing(output) ? inp.output : String(output))
    check_outputs(path, (logfile,))
    mol = Input.molecule(inp)
    return Geometry._with_input_evaluator(inp, Int(nworkers), Int(memory_limit_bytes), 0.0) do make
        _frequency_run(make(), inp, mol, logfile, echo, Int(nworkers))
    end
end
