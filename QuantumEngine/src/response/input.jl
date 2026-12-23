# The excited states of an input file and the oracle's tables and files of them.

const _UV_HEAD = """

╔════════════════════════════════════════════════════════════════════════════════════════╗
║              ELECTRONIC EXCITATION & CIRCULAR DICHROISM (UV-VIS / ECD)                 ║
╠═══════╤══════════════════╤═════════════╤════════╤═════════════════╤════════════════════╣
║ State │ Energy (Hartree) │ Energy (eV) │ λ (nm) │ Osc. Strength f │ Rot. Strength R    ║
╟───────┼──────────────────┼─────────────┼────────┼─────────────────┼────────────────────╢
"""
const _UV_FOOT = "╚═══════╧══════════════════╧═════════════╧════════╧═════════════════╧════════════════════╝\n"

# The energy of a state in eV, and the wavelength (nm) the oracle's tables and files give it: 0 at or below 1e-4 eV.
_state_ev(e::Excitation) = Float64(e.energy) * HARTREE_TO_EV
_state_nm(e::Excitation) = _state_ev(e) > 1.0e-4 ? UV_EV_NM / _state_ev(e) : 0.0
_rotatory_cgs(e::Excitation) = Float64(e.rotatory_strength) * ROTATORY_CGS

"""
    write_uv_table(io, states)

Write the oracle's table of excited states: per state its number, energy (Ha and eV), wavelength (nm), oscillator strength and
rotatory strength, here in 10⁻⁴⁰ cgs units.
"""
function write_uv_table(io::Base.IO, states::AbstractVector{<:Excitation})
    write(io, _UV_HEAD)
    for (k, e) in enumerate(states)
        write(
            io, "║ ", fmt_int(k, 5), " │ ", fmt_fixed(Float64(e.energy), 16, 6), " │ ", fmt_fixed(_state_ev(e), 11, 4), " │ ", fmt_fixed(_state_nm(e), 6, 1),
            " │ ", fmt_fixed(Float64(e.oscillator_strength), 15, 4), " │ ", fmt_fixed(_rotatory_cgs(e), 18, 4), " ║\n",
        )
    end
    write(io, _UV_FOOT)
    return nothing
end

# The oracle's label of a transition, by its thresholds of the participation ratio, the distance of the centroids (Å) and the
# overlap of the moduli.
function _transition_label(ratio::Float64, distance::Float64, overlap::Float64)
    ratio > 1.85 && return "🌐 Collective / Multiconfigurational Transition"
    (distance > 2.5 || overlap < 0.15) && return "⚡ Charge-Transfer (CT) Transition"
    (overlap > 0.45 && distance < 1.2) && return "🔹 Localized Valence (π→π* / n→π*) Transition"
    return "🔸 Semi-Local / Mixed Valence Transition"
end

"""
    write_nto_table(io, states, ntos, nocc, nvirt, npairs = nocc * nvirt)

Write the oracle's summary of the natural transition orbitals `ntos` of `states`, excitations from `nocc` occupied to `nvirt` virtual orbitals (of the α spin when the result
is unrestricted, whose `npairs` counts both spins): per state its energy (eV), wavelength (nm) and
oscillator strength, the largest three weights as percentages, the participation ratio, the distance of the centroids of the
dominant pair (Å) and the oracle's label of the transition.
"""
function write_nto_table(io::Base.IO, states::AbstractVector{<:Excitation}, ntos::AbstractVector{<:NTOResult}, nocc::Int, nvirt::Int, npairs::Int = nocc * nvirt)
    length(states) == length(ntos) ||
        throw(DimensionMismatch(@msg("response: $(length(states)) states and $(length(ntos)) sets of transition orbitals do not match")))
    line = "║ " * "─"^93 * "\n"
    write(io, "\n╔═══════════════════════════════════════════════════════════════════════════╗\n║    NATURAL TRANSITION ORBITAL (NTO) ANALYSIS (TD-DFT)                     ║\n╠═══════════════════════════════════════════════════════════════════════════╣\n")
    write(io, "║ Molecular Orbitals: ", string(nocc), " Occ, ", string(nvirt), " Virt (", string(npairs), " Canonical Pairs) | ", string(length(states)), " Excited States\n")
    write(io, "║\n║ NATURAL TRANSITION ORBITAL (NTO) SUMMARY\n", line)
    write(io, "║ State   Energy(eV)   λ(nm)     f_osc    Dominant NTO Pair Weights (%)   PR_NTO   d_CT(Å)   Assignment\n", line)
    for (k, (e, n)) in enumerate(zip(states, ntos))
        weights = sort!(Float64[w for σ in eachindex(n.weights) for w in n.weights[σ]]; rev = true)
        total = sum(weights)
        shown = ""
        for (p, w) in enumerate(weights)
            p <= 3 || break
            shown *= (p == 1 ? "#" : ", #") * string(p) * " (" * fmt_fixed(100 * w / total, 0, 1) * "%)"
        end
        distance, ratio = Float64(n.distance) * BOHR_TO_ANGSTROM, Float64(n.participation_ratio)
        write(
            io, "║ S_", fmt_str(string(k), 2), "    ", fmt_fixed(_state_ev(e), 8, 3), "  ", fmt_fixed(_state_nm(e), 7, 1), "  ",
            fmt_fixed(Float64(e.oscillator_strength), 8, 4), "   ", fmt_str(shown, 28), "   ", fmt_fixed(ratio, 5, 2), "   ", fmt_fixed(distance, 5, 2), "   ",
            _transition_label(ratio, distance, Float64(n.overlap)), "\n",
        )
    end
    write(io, "╚═══════════════════════════════════════════════════════════════════════════╝\n")
    return nothing
end

const _SF_HEAD = """

╔═══════════════════════════════════════════════════════════════════════════════════════════════════╗
║                         SPIN-FLIP TD-DFT (SF-TDDFT) STATES & BIRADICALS                           ║
╠═══════╦════════════════╦═════════════╦══════════════╦════════════════╦═══════════════════════════╣
║ State ║ Exc. E (eV)    ║ Rel. E (eV) ║ <S²>         ║ Multiplicity   ║ Assignment                ║
╠═══════╬════════════════╬═════════════╬══════════════╬════════════════╬═══════════════════════════╣
"""
const _SF_FOOT = "╚═══════╩════════════════╩═════════════╩══════════════╩════════════════╩═══════════════════════════╝\n\n"

# The multiplicity `√(1 + 4⟨S²⟩)`.
_multiplicity(s2::Float64) = sqrt(1 + 4 * max(s2, 0.0))

"""
    write_spin_flip_table(io, states, s2)

Write the oracle's table of spin-flip states: per state its energy and the energy above the first state (eV), its `⟨S²⟩` from `s2`, the
multiplicity `√(1 + 4⟨S²⟩)`, and the assignment, a singlet below 1.4, a triplet above 2.6 and mixed between.
"""
function write_spin_flip_table(io::Base.IO, states::AbstractVector{<:Excitation}, s2::AbstractVector{Float64})
    _check_spin_squares(states, s2)
    write(io, _SF_HEAD)
    singlets = triplets = 0
    for (k, (e, s)) in enumerate(zip(states, s2))
        m = _multiplicity(s)
        if m < 1.4
            label = "Singlet (S" * string(singlets) * ")"
            singlets += 1
        elseif m > 2.6
            triplets += 1
            label = "Triplet (T" * string(triplets) * ")"
        else
            label = "Biradical / Mixed"
        end
        write(
            io, "║ ", fmt_int(k, 5), " ║ ", fmt_fixed(_state_ev(e), 14, 4), " ║ ", fmt_fixed(_state_ev(e) - _state_ev(first(states)), 11, 4), " ║ ", fmt_fixed(s, 12, 4),
            " ║ ", fmt_fixed(m, 14, 2), " ║ ", fmt_str(label, 25), " ║\n",
        )
    end
    write(io, _SF_FOOT)
    return nothing
end

_check_spin_squares(states, s2) = length(states) == length(s2) ||
    throw(DimensionMismatch(@msg("response: $(length(states)) states and $(length(s2)) values of ⟨S²⟩ do not match")))

# The rows of the oracle's `.sf_states.csv`.
function _write_spin_flip_csv(io::Base.IO, states::AbstractVector{<:Excitation}, s2::Vector{Float64})
    _check_spin_squares(states, s2)
    write(io, "state,excitation_energy_ev,relative_energy_ev,s2,multiplicity\n")
    for (k, (e, s)) in enumerate(zip(states, s2))
        write(
            io, string(k), ",", fmt_fixed(_state_ev(e), 0, 6), ",", fmt_fixed(_state_ev(e) - _state_ev(first(states)), 0, 6), ",", fmt_fixed(s, 0, 4), ",",
            fmt_fixed(_multiplicity(s), 0, 2), "\n",
        )
    end
    return nothing
end

# The peaks and the curve (15 nm Gaussians, 200 to 800 nm at 601 points) of the absorption and the circular-dichroism spectrum.
function _write_spectra(base::String, states::AbstractVector{<:Excitation})
    files = String[]
    x = Float64[_state_nm(e) for e in states]
    grid = collect(200.0:1.0:800.0)
    f, R = Float64[Float64(e.oscillator_strength) for e in states], Float64[_rotatory_cgs(e) for e in states]
    for (kind, y, peak, curve) in (("uv", f, "Oscillator_Strength_f", "Absorbance_a_u"), ("ecd", R, "Rotatory_Strength_R_10m40cgs", "Delta_Epsilon_a_u"))
        open(io -> write_spectrum_csv(io, "Wavelength_nm", peak, x, y), base * "." * kind * "_peaks.csv", "w")
        open(io -> write_spectrum_csv(io, "Wavelength_nm", curve, grid, broaden(x, y, grid; width = 15.0)), base * "." * kind * "_curve.csv", "w")
        push!(files, base * "." * kind * "_peaks.csv", base * "." * kind * "_curve.csv")
    end
    return files
end

function _input_options(inp::Input.InputFile, triplets::Bool, exchange::Union{Nothing, Float64})
    method = inp.tddft_method === Input.SpinFlip ? :spin_flip : inp.tddft_method === Input.RPA_TD ? :rpa : :tda
    return TDOptions{Float64}(; nstates = inp.tddft_states, method, triplets, spin_flip_exchange = exchange)
end

# Whether the input's run takes the restricted reference.
_restricted_input(inp::Input.InputFile) = inp.multiplicity == 1 && inp.method.reference !== Input.Unrestricted

# The settings that a run would refuse only after its self-consistent field, or would not follow.
function _check_tddft_input(inp::Input.InputFile)
    inp.tddft_states >= 1 || throw(ArgumentError(@msg("response: num_tddft_states must be at least 1, got $(inp.tddft_states)")))
    flip = inp.tddft_method === Input.SpinFlip
    flip && inp.multiplicity == 1 && throw(ArgumentError("response: spin flip starts from an unrestricted reference of high spin, the input has multiplicity 1"))
    flip && inp.tddft_triplets && throw(ArgumentError("response: tddft_triplets has no meaning for spin flip, whose states have their own ⟨S²⟩"))
    inp.tddft_triplets && !_restricted_input(inp) &&
        throw(ArgumentError("response: tddft_triplets needs a restricted reference; an unrestricted one gives its states of both spins together"))
    inp.compute_soc && throw(NotImplemented("20 §spin-orbit coupling", "response: the spin-orbit couplings of compute_soc are not built"))
    # The result and the log give the energy of the self-consistent field, which holds no dispersion.
    (inp.dispersion || !isnothing(inp.vdw_kernel)) &&
        throw(NotImplemented("14-embedding §dispersion", "response: excited states with a dispersion correction are not built: it shifts the ground state and all states alike"))
    return nothing
end

# The run by the type of the input's method, so that a method whose response is not built is refused before anything is computed.
_tddft_run(::AbstractMethod, ev::Evaluator{Float64}, inp::Input.InputFile, mol::Molecule{Float64}, logfile::String, echo::Bool) =
    throw(NotImplemented("10 §input", @msg("response: the excited states of an input file are built for Hartree–Fock and Kohn–Sham methods, not for the method $(lowercase(string(Symbol(inp.method.kind))))")))
function _tddft_run(m::WithSolvation, ev::Evaluator{Float64}, inp::Input.InputFile, mol::Molecule{Float64}, logfile::String, echo::Bool)
    m.options.model === :none ||
        throw(NotImplemented("10 §solvent", "response: excited states in a solvent are not built: they need the response of the solvent's electrons alone"))
    return _tddft_run(m.method, ev, inp, mol, logfile, echo)
end
function _tddft_run(m::Union{HartreeFock, KohnShamWord}, ev::Evaluator{Float64}, inp::Input.InputFile, mol::Molecule{Float64}, logfile::String, echo::Bool)
    _check_method(m)
    bs = build_basis(mol, ev.basis, Float64)
    method = _method_for(m, mol, ev.aux, Float64)
    # One branch per reference, so that each call below is concretely typed.
    _runs_unrestricted(ev, mol) && return _tddft_run(UnrestrictedReference(), ev, method, inp, mol, bs, logfile, echo)
    return _tddft_run(RestrictedReference(), ev, method, inp, mol, bs, logfile, echo)
end

# The log is written to memory and to its file only when every result is there, so a run that fails leaves the files of an earlier one as they are.
function _tddft_run(ref::Union{RestrictedReference, UnrestrictedReference}, ev::Evaluator{Float64}, method, inp::Input.InputFile, mol::Molecule{Float64}, bs::BasisSet{Float64}, logfile::String, echo::Bool)
    scf, builder = _converged_run(ref, ev, method, mol, bs)
    text = IOBuffer()
    logger = Logger(devnull, text; verbosity = verbosity_from_input(inp.verbosity))
    log_print(logger, Normal, "  Ground State Energy: " * fmt_fixed(scf.energy, 18, 10) * " Hartree")
    inp.tddft_method === Input.SpinFlip && return _spin_flip_states(text, logger, scf, builder, ev, inp, mol, bs, logfile, echo)
    return _input_states(text, logger, scf, builder, ev, inp, mol, bs, logfile, echo)
end

# The spin-flip states with their table and file.
function _spin_flip_states(text::IOBuffer, logger::Logger, scf::SCFResult, builder, ev::Evaluator, inp::Input.InputFile, mol::Molecule, bs::BasisSet, logfile::String, echo::Bool)
    pure = iszero(exact_exchange(builder))
    pure && log_warning(logger, "Pure DFT functional has vanishing collinear spin-flip kernel; using standard Hartree-Fock exchange (exx = 0.50) for SF coupling.")
    options = _input_options(inp, false, pure ? 0.5 : nothing)
    states = tddft(scf, builder, mol, bs; options, logger, nworkers = ev.nworkers, memory_limit_bytes = ev.memory_limit_bytes)
    s2 = _spin_squares(states, scf, bs)
    write_spin_flip_table(text, states, s2)
    csv = output_base(logfile) * ".sf_states.csv"
    open(f -> _write_spin_flip_csv(f, states, s2), csv, "w")
    log_final_results(logger, scf.energy, [csv], ev.nworkers)
    _write_text(logfile, text, echo)
    return _input_result(scf, states, empty(states), s2)
end

_write_text(file::String, text::IOBuffer, echo::Bool) = (bytes = take!(text); with_run_log(io -> write(io, bytes), file; echo); nothing)

# What an input run returns: numbers of one type for restricted and unrestricted references.
_input_result(scf::SCFResult, states, triplets, s2::Vector{Float64}) = (;
    energy = scf.energy, excitation_energies = Float64[e.energy for e in states], oscillator_strengths = Float64[e.oscillator_strength for e in states],
    rotatory_strengths = Float64[e.rotatory_strength for e in states], triplet_energies = Float64[e.energy for e in triplets], spin_squares = s2,
)

# The table of the transition orbitals of `states`, all on one grid.
function _write_orbital_table(io::Base.IO, states::AbstractVector{<:Excitation}, scf::SCFResult, bs::BasisSet, mol::Molecule)
    grid = build_grid(mol, bs, grid_level_spec(1), Float64)
    occupied = map(occ -> count(>(0), occ), scf.occupations)
    virtual = map((occ, no) -> length(occ) - no, scf.occupations, occupied)
    return write_nto_table(io, states, [nto(e, scf, bs, mol; grid) for e in states], occupied[1], virtual[1], sum(map(*, occupied, virtual)))
end

# The other states with their transition orbitals and spectra, and the triplets the input asks for.
function _input_states(text::IOBuffer, logger::Logger, scf::SCFResult, builder, ev::Evaluator, inp::Input.InputFile, mol::Molecule, bs::BasisSet, logfile::String, echo::Bool)
    solve(triplets::Bool) =
        tddft(scf, builder, mol, bs; options = _input_options(inp, triplets, nothing), logger, nworkers = ev.nworkers, memory_limit_bytes = ev.memory_limit_bytes)
    states = solve(false)
    triplets = inp.tddft_triplets ? solve(true) : empty(states)
    _write_orbital_table(text, states, scf, bs, mol)
    write_uv_table(text, states)
    if inp.tddft_triplets
        write(text, "\nTriplet states:\n")
        write_uv_table(text, triplets)
    end
    files = _write_spectra(output_base(logfile), states)
    log_final_results(logger, scf.energy, files, ev.nworkers)
    _write_text(logfile, text, echo)
    return _input_result(scf, states, triplets, Float64[])
end

_spin_squares(states, scf::SCFResult{UnrestrictedReference}, bs::BasisSet) = (S = overlap(bs); Float64[spin_square(e, scf, S) for e in states])
_spin_squares(states, scf::SCFResult, bs::BasisSet) = Float64[]

"""
    tddft_from_input(path; output = nothing, echo = false, nworkers = 1, memory_limit_bytes = 512_000_000)
        -> (; energy, excitation_energies, oscillator_strengths, rotatory_strengths, triplet_energies, spin_squares)

The excited states of the input file `path` (`run tddft`): the self-consistent field of the method, basis set and settings the input names, restricted
for a singlet unless the input asks for `uhf`, and unrestricted otherwise, and `num_tddft_states` states by its `tddft_method` ([`tddft`](@ref)), with `tddft_triplets` the triplet
states of a closed shell as well. The result holds the energy of the self-consistent field, the excitation energies (Ha), oscillator and
rotatory strengths (atomic units) of the states, the energies of the triplets and the `⟨S²⟩` of spin-flip states; the last two are empty for a run without them.

The log goes to the file named by the input's `output` setting or `output` (`<input>.log` by default): the summary of the natural transition orbitals of the states
([`write_nto_table`](@ref)) and the table of the states ([`write_uv_table`](@ref)), or for spin flip the table of
[`write_spin_flip_table`](@ref), and last the energy of the self-consistent field and the names of the files. Beside it, with the log's name in place of `<base>`, `<base>.uv_peaks.csv`, `<base>.uv_curve.csv`, `<base>.ecd_peaks.csv` and
`<base>.ecd_curve.csv`, or for spin flip `<base>.sf_states.csv`, in the oracle's layout ([`write_spectrum_csv`](@ref)). Rotatory strengths are written in the 10⁻⁴⁰ cgs units
that the files' heading names; the oracle writes atomic units there and the opposite sign. The files are written when every result is there, over those of an earlier run. Spin flip with a functional without exact exchange takes the fraction 0.5, with a warning in the log.

Throws, before anything is computed, an `ArgumentError` for another run mode, for an output that would overwrite the input, for no states, for smearing, and for spin flip or
`tddft_triplets` on a reference that has no such states; and `NotImplemented` for `compute_soc`, a restart from a checkpoint, a solvent, an electric field, a Hubbard U, dispersion, a double hybrid and a method other than
Hartree–Fock and Kohn–Sham. A run whose field or states do not converge, or whose reference is unstable for `rpa`, throws the errors of [`tddft`](@ref) and writes nothing.

An input that is parsed already is given before its path, `tddft_from_input(inp::InputFile, path; ...)`: `path` then only names the outputs.
With `echo` the log also goes to standard output.
"""
tddft_from_input(path::AbstractString; kw...) = tddft_from_input(Input.parse_input(path).input, path; kw...)
function tddft_from_input(inp::Input.InputFile, path::AbstractString; output::Union{Nothing, AbstractString} = nothing, echo::Bool = false, nworkers::Integer = 1, memory_limit_bytes::Integer = 512_000_000)
    inp.run_mode === Input.TDDFT ||
        throw(ArgumentError(@msg("response: tddft_from_input runs the mode tddft, the input asks for $(string(inp.run_mode))")))
    _check_tddft_input(inp)
    logfile = log_path(path, isnothing(output) ? inp.output : String(output))
    base = output_base(logfile)
    check_outputs(path, (logfile, base * ".uv_peaks.csv", base * ".uv_curve.csv", base * ".ecd_peaks.csv", base * ".ecd_curve.csv", base * ".sf_states.csv"))
    mol = Input.molecule(inp)
    return _with_input_evaluator(inp, Int(nworkers), Int(memory_limit_bytes), 0.0) do make
        ev = make()
        _tddft_run(ev.method, ev, inp, mol, logfile, echo)
    end
end
