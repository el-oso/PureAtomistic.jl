# The conversion of a parsed input file into a self-consistent field run. A choice that fixes a type
# of a hot loop (the reference, Hartree–Fock or Kohn–Sham) is an `if` whose branches
# call the next stage, so every stage is a generic function with a concrete return type. Everything
# else the input fixes (the J/K path, the Hubbard U, the field, the Kohn–Sham word, the grid, the starting guess
# and the auxiliary basis) is a value of one type, computed once.

const AUX_BASIS_DEFAULT = "def2-universal-jkfit"

# The density-functional methods: each is the registry word of its lowercased name.
const DFT_METHODS = (
    Input.LDA, Input.PBE, Input.BLYP, Input.SCAN, Input.TPSS, Input.M06L, Input.M062X, Input.PBE0, Input.B3LYP,
    Input.B88_VDW, Input.PBE_VDW, Input.B97X_D, Input.WB97M_V, Input.B2PLYP, Input.MPW2PLYP, Input.DSD_PBEP86,
)

# The functionals named by Libxc IDs: no functional is looked up by its Libxc ID.
const LIBXC_METHODS = (Input.LIBXC_GGA, Input.LIBXC_MGGA, Input.LIBXC_HGGA, Input.LIBXC_HMGGA)

# The correlated methods other than MP2 and the double hybrids; `RPA` runs on the orbitals of PBE0, the others on Hartree–Fock ones.
const POST_HF_METHODS = (Input.RPA, Input.BWS2, Input.CCSD, Input.CCSD_T)

_method_word(m::Input.MethodKind) = Symbol(lowercase(String(Symbol(m))))

# The family of a functional's spec.
_run_family(spec) = spec.family

# The opposite-spin and same-spin fractions of the PT2 term of the method: the functional's for a
# double hybrid, 1 and 1 for MP2 (the unscaled correlation energy), 0 and 0 for everything else.
function _pt2_fractions(inp::Input.InputFile)
    m = inp.method.kind
    m === Input.MP2 && return (1.0, 1.0)
    m in DFT_METHODS || return (0.0, 0.0)
    return resolve_functional(spec -> map(Float64, pt2(spec)), _method_word(m))
end

# The method of the input. Hartree–Fock and MP2 (Hartree–Fock followed by the correlation energy)
# run. A density functional is resolved in the registry, which throws `FunctionalUnavailable` for
# one QuantumEngine cannot evaluate, and its grid level is checked by `grid_level_spec`; a
# functional of the LDA, GGA and meta-GGA families runs as Kohn–Sham, a double hybrid with its PT2
# term. The other methods name the step that builds them. A correlation energy needs a restricted or
# unrestricted reference and no Hubbard U or field, whose orbitals it would not be the correlation of.
function _check_method_built(inp::Input.InputFile)
    m = inp.method.kind
    m === Input.HF && return nothing
    word = _method_word(m)
    if m in DFT_METHODS
        resolve_functional(_run_family, word)
        grid_level_spec(inp.grid_level)
        _check_correlated(inp, word)
        return nothing
    end
    m in LIBXC_METHODS && throw(FunctionalUnavailable(word, ["a functional lookup by Libxc ID"], "not scheduled in step 05"))
    if m === Input.MP2
        _check_correlated(inp, word)
        return nothing
    end
    m === Input.PWDFT && throw(NotImplemented("15-planewaves", "plane-wave DFT is requested"))
    if m in POST_HF_METHODS
        _check_correlated(inp, word)
        r = inp.method.reference
        unrestricted = r === Input.Unrestricted || (r === Input.AutoReference && inp.multiplicity != 1)
        (m === Input.CCSD || m === Input.CCSD_T) && unrestricted &&
            throw(NotImplemented("22 coupled-cluster extensions", @msg("method $(word) of an unrestricted reference is requested")))
        m === Input.RPA && grid_level_spec(inp.grid_level)
        return nothing
    end
    m in (Input.MP2_F12, Input.CCSD_F12, Input.CCSD_T_F12, Input.EOM_CCSD) &&
        throw(NotImplemented("22 coupled-cluster extensions", @msg("method $(word) is requested")))
    throw(NotImplemented("23 multireference and local correlation", @msg("method $(word) is requested")))
end

# Whether the input's method adds a correlation energy to its SCF energy.
function _is_correlated(inp::Input.InputFile)
    c = _pt2_fractions(inp)
    return !(iszero(c[1]) && iszero(c[2])) || inp.method.kind in POST_HF_METHODS
end

function _check_correlated(inp::Input.InputFile, word::Symbol)
    _is_correlated(inp) || return nothing
    inp.method.reference === Input.RestrictedOpen &&
        throw(ArgumentError(@msg("scf: method $(word) has a correlation energy, which needs a restricted or unrestricted reference")))
    (isempty(inp.hubbard) && isnothing(inp.electric_field)) ||
        throw(ArgumentError(@msg("scf: method $(word) has a correlation energy, which is not defined with a Hubbard U or an electric field")))
    iszero(inp.smearing) ||
        throw(ArgumentError(@msg("scf: method $(word) has a correlation energy, which needs integer occupations and not a smearing")))
    return nothing
end

# The D3(BJ) parameters of the input's method, a vector of one element, or of none when the input asks for no dispersion: `dispersion true` and
# `vdw_kernel d3bj` are the same. A method without published parameters throws.
function _input_dispersion(inp::Input.InputFile, ::Type{T}) where {T}
    kernel = inp.vdw_kernel
    isnothing(kernel) || kernel === Input.D3BJ ||
        throw(NotImplemented("14-embedding §dispersion", @msg("the van der Waals kernel $(kernel === Input.B97X_D_DISP ? "b97x-d" : lowercase(string(Symbol(kernel)))) is requested; only D3(BJ) is built")))
    return inp.dispersion || kernel === Input.D3BJ ? Dispersion.D3BJ{T}[Dispersion.d3_parameters(_method_word(inp.method.kind), T)] : Dispersion.D3BJ{T}[]
end

# The D3(BJ) energy of `mol` with the parameters `_input_dispersion` returns, zero without any.
function _dispersion_energy(dispersion::Vector{Dispersion.D3BJ{T}}, mol::Molecule) where {T}
    E = zero(T)
    for d3 in dispersion
        E += Dispersion.dispersion_energy(d3, mol)
    end
    return E
end

"""
    check_unused(inp::InputFile) -> nothing

Refuse the settings of `inp` that no run acts on, so that none is dropped without a message: `export_wfx` and `nbo`, with a `NotImplemented`,
and, with an `ArgumentError`, a value other than the default of `ts_target_mode` and `ts_trust_radius`, and of the plane-wave settings `kpoints`,
`kpath`, `dos_k_grid`, `dos_sigma`, `pw_cutoff` and `pbc` of an input without a lattice. Every function that runs an input calls it before it computes.
"""
function check_unused(inp::Input.InputFile)
    inp.export_wfx && throw(NotImplemented("17-cli-build", "export_wfx is requested; export_molden writes the orbitals"))
    inp.nbo && throw(NotImplemented("13-analysis", "the natural atomic orbitals of nbo are requested"))
    (inp.ts_target_mode == _UNSET.ts_target_mode && inp.ts_trust_radius == _UNSET.ts_trust_radius) ||
        throw(ArgumentError("scf: ts_target_mode and ts_trust_radius have no effect: the search follows the lowest mode and sets its own trust radius"))
    if isnothing(inp.lattice)
        unset = inp.kpoints == _UNSET.kpoints && isempty(inp.kpath) && inp.dos_k_grid == _UNSET.dos_k_grid && inp.dos_sigma == _UNSET.dos_sigma &&
            isnothing(inp.pw_cutoff) && inp.pbc == _UNSET.pbc
        unset || throw(ArgumentError("scf: kpoints, kpath, dos_kgrid, dos_sigma, pw_cutoff and pbc need a lattice, which the input does not give"))
    end
    return nothing
end
const _UNSET = Input.InputFile()

# Refuses the exports in a run that writes none; `Analysis.analysis_from_input` writes them.
_check_no_export(inp::Input.InputFile) = inp.export_molden || inp.export_cube ?
    throw(NotImplemented("17-cli-build", "export_molden and export_cube are requested; this run writes neither, a single point does (Analysis.analysis_from_input)")) : nothing

# The mode as an input file writes it.
_mode_word(m::Input.ComputeMode) = m === Input.GPU ? "gpu" : m === Input.Hybrid ? "hybrid" : "cpu"

# A device is reached through the caller, who loads its package: the extension that drives it is not in this module. A run that takes no
# `backend` refuses the mode, so that none is computed on the CPU without a message.
function _check_compute_mode(mode::Input.ComputeMode, takes_backend::Bool, has_backend::Bool)
    mode === Input.CPU && return nothing
    takes_backend ||
        throw(ArgumentError(@msg("scf: compute_mode $(_mode_word(mode)) is supported for a single-point energy only; from Julia, run_scf with OnDevice(method, backend) runs any SCF on a device")))
    has_backend ||
        throw(ArgumentError(@msg("scf: compute_mode $(_mode_word(mode)) needs a backend: load AMDGPU, CUDA or Metal and pass its backend, such as backend = ROCBackend()")))
    return nothing
end

# The conversions of the input file that no code of this build implements throw `NotImplemented`. A caller that can hand a `backend` to
# the SCF says so with `takes_backend`, and with `has_backend` whether it was given one.
function _check_input_built(inp::Input.InputFile, takes_backend::Bool = false, has_backend::Bool = false)
    check_unused(inp)
    _check_method_built(inp)
    inp.use_ecp && throw(
        NotImplemented("14-embedding §ECP", "an effective core potential is requested; the core Hamiltonian has no ECP terms")
    )
    _input_dispersion(inp, Float64)
    inp.use_dmft && throw(NotImplemented("25 DMFT and IQA", "dynamical mean-field theory is requested"))
    inp.admm && throw(NotImplemented("04-scf §ADMM", "the auxiliary density matrix method is requested"))
    inp.diis_method === Input.CDIIS ||
        throw(NotImplemented("04-scf §EDIIS", @msg("diis method $(Symbol(inp.diis_method)) is requested; only CDIIS is built")))
    _check_compute_mode(inp.compute_mode, takes_backend, has_backend)
    inp.lattice === nothing || throw(NotImplemented("15-planewaves", "a periodic lattice is requested"))
    inp.use_f12 && throw(NotImplemented("22 coupled-cluster extensions", "an explicitly correlated method is requested"))
    inp.oniom === nothing || throw(NotImplemented("14-embedding §ONIOM", "an ONIOM calculation is requested; Embedding.oniom_from_input and oniom_optimize_from_input run it"))
    inp.zora && throw(NotImplemented("99-open-questions §Q-SCOPE", "a ZORA calculation is requested; ZORA is deferred until after the core steps"))
    return nothing
end

# The three thresholds of the input in `T` for a basis of `nao` functions. `Float64` leaves the
# commutator threshold, and the density threshold the input does not give, to the options' defaults.
# Another type, which needs all three, follows the same rule with the 1e-5 cap raised to the
# thresholds the type's floors resolve: the commutator and density floors of a basis of `nao`
# functions with unit norms, times `FLOOR_MULTIPLE`.
function _input_tolerances(::Type{T}, inp::Input.InputFile, nao::Int) where {T <: AbstractFloat}
    e = inp.scf_convergence
    d = inp.conv_tol_density
    if T === Float64
        t = _tolerances(T, e, nothing, d)
        return (t[1], t[2], t[3])
    end
    cap_c = max(1.0e-5, Float64(FLOOR_MULTIPLE * commutator_floor(T, nao, 1, 1, 1)))
    cap_d = max(1.0e-5, Float64(FLOOR_MULTIPLE * density_floor(T, nao, 1)))
    return (T(e), T(min(100 * e, cap_c)), T(d === nothing ? min(10 * e, cap_d) : d))
end

# The options of a run of the input `inp` in a basis of `nao` functions in `T`. Smearing is
# Fermi–Dirac with `k_B T` in Ha for the input's temperature in K. The run may take at least `min_iterations`.
function _input_options(
        ::Type{T}, inp::Input.InputFile, nao::Int, nworkers::Int, memory_limit_bytes::Int, lenient::Bool; newton_below::Real = 0, min_iterations::Int = 0,
    ) where {T <: AbstractFloat}
    e, c, d = _input_tolerances(T, inp, nao)
    smeared = inp.smearing != 0
    return SCFOptions{T}(;
        max_iterations = max(inp.max_iterations, min_iterations), energy_tol = e, commutator_tol = c, density_tol = d,
        diis = :cdiis, damping = Input.use_fock_damping(inp) ? T(inp.damping) : zero(T), level_shift = inp.level_shift,
        auto_stabilize = inp.auto_stabilize, robust = inp.robust_convergence,
        diis_reset_threshold = inp.diis_reset_threshold, smearing = smeared ? :fermi_dirac : :none,
        smearing_width = smeared ? T(BOLTZMANN_K / HARTREE_TO_JOULE * inp.smearing) : zero(T), nworkers,
        memory_limit_bytes, lenient, newton_below = T(newton_below),
    )
end

"""
    scf_from_input(f, inp::InputFile, mol::Molecule, bs::BasisSet{T}, logger::Logger;
                   nworkers = 1, memory_limit_bytes = 512_000_000, lenient = false,
                   cancel = Threads.Atomic{Bool}(false), backend = nothing, device_memory_limit_bytes = 2^31) -> SCFSummary{T}

Runs the Hartree–Fock or Kohn–Sham calculation that the input `inp` asks for on `mol` in `bs`, calls `f(result)`
on the full [`SCFResult`](@ref) (`f` returns `nothing`) and returns its [`SCFSummary`](@ref).

The input's `scf_convergence` is the energy threshold, `conv_tol_density` the density threshold,
and `max_iterations`, `damping`, `level_shift`, `auto_stabilize`, `robust_convergence` and
`diis_reset_threshold` are the options of the same names. The commutator threshold, and the density
threshold when the input gives none, are the options' defaults for `Float64`. Another type takes
100 and 10 times `scf_convergence`, each capped at the larger of `1e-5` and `FLOOR_MULTIPLE` times
the type's floor for a basis of unit norms (the cap of the `Float64` defaults is `1e-5`); a
threshold below the floor of the system then throws as in `SCFState`. A `smearing` temperature in K
is Fermi–Dirac smearing of width `BOLTZMANN_K / HARTREE_TO_JOULE · T` Ha. `lenient` is the option of
that name, and also lets an incompatible restart checkpoint fall back to the input's guess.

The reference is that of `inp.method`: restricted, unrestricted, or, for `AutoReference`, restricted
for a singlet `mol` and unrestricted otherwise.

The J/K path: `use_ri_j` and `use_ri_k` give `RIJK`, `use_ri_j` alone `RIJ` and `use_ri_k` alone
`RIK`, on `inp.aux_basis` (`def2-universal-jkfit`, with a logged note, when the input names none).
Without density fitting the path is `PackedJK` when the packed integral store and, with
`nworkers > 1`, the buffers of its workspace fit `memory_limit_bytes`, and `DirectJK` otherwise. The chosen path is logged at
`Normal`. `nworkers` is an upper limit: the SCF takes [`run_workers`](@ref QuantumEngine.SCF.run_workers), and a smaller number is logged at `Normal`. With `inp.hubbard` the method is [`WithHubbard`](@ref) with each U converted from eV to
hartree by `HARTREE_TO_EV`, a U below 1e-10 eV in magnitude dropped as the oracle drops it, on the orbitals
`inp.hubbard_projection` names, each applied U and the projection logged at `Normal`, and a U whose symbol names no non-ghost atom with a d or f shell in
`bs` logged as a warning naming the symbol and the basis and not applied. With `inp.electric_field` the method, so decorated, is
[`WithField`](@ref) in that field, logged at `Normal` too, with a note for a charged molecule, whose energy in a field depends on the origin. With a solvation model the method, so
decorated, is in the solvent of [`WithSolvation`](@ref): with `pcm` the C-PCM of the input's `epsilon`, `radii_scaling`, `grid_order`,
`surface` and `switching`, logged at `Normal` with, after the run, the line `  Solv Energy:` of the oracle; with `smd` the SMD model of the
input's `solvent`, `probe_radius`, `grid_order` and `switching`, with, after the run, the report of the oracle's layout (the descriptors of the solvent, the
electrostatic and the surface energy, and the area and surface tension of each atom). With `inp.dispersion` or the `vdw_kernel` `D3BJ` the D3(BJ) energy with the published parameters of the
method ([`d3_parameters`](@ref QuantumEngine.Dispersion.d3_parameters)) is added to the summary's `energy`, which also holds it as `dispersion_energy`, and logged in the line `  Disp Energy:`; the
`SCFResult` does not hold it. A method without such parameters and an element without reference data throw an `ArgumentError` before the run.

With `compute_mode` `gpu` or `hybrid` the method is [`OnDevice`](@ref) of the KernelAbstractions `backend`, with
`device_memory_limit_bytes` for each of its devices: `hybrid` forms the exchange-correlation potential there, `gpu` the density-fitted J and K as well. The log names the
parts on the device and those on the CPU. An `ArgumentError` is thrown for such a mode without a `backend`, for a `backend` with
`compute_mode cpu`, and for a run with nothing to offload. The starting guess and the correlation energies run on the CPU.

The starting guess is that of `inp.guess`: `:default` [`DefaultGuess`](@ref), `:gwh`
[`GWHGuess`](@ref), `:core` [`CoreGuess`](@ref), and `:sad` [`SADGuess`](@ref) with the per-atom
`guess_charges` and `guess_spins` (zero on every atom when empty); any other value throws an
`ArgumentError`.

With `inp.load_checkpoint` the run starts from the checkpoint file `inp.checkpoint` when it is
[`compatible`](@ref) with `mol`, `bs` and the reference. A missing, unreadable or corrupt file
always throws the error of the read. An incompatible one throws the error of the mismatch, or,
under `lenient`, logs a warning (`"starting from the g guess"`, `g` the input's `guess`) and
starts from the input's guess. The file `inp.checkpoint` is read for the restart and never
written by this function.

The input's `nbo` and `fragments` belong to the driver and are not read here. The fields the
function reads, those it leaves to the driver and those it rejects are listed in
`test/scf_input_tests.jl`, which fails when a field of `InputFile` is in none of them.

A density-functional method (`LDA` to `DSD_PBEP86` of `MethodKind`, without `RPA`) is the
registry word of its lowercased name: [`resolve_functional`](@ref QuantumEngine.DFT.resolve_functional) throws `FunctionalUnavailable`
for one whose functional QuantumEngine cannot evaluate, and [`grid_level_spec`](@ref QuantumEngine.DFT.grid_level_spec) an
`ArgumentError` for a `grid_level` outside 0–4. A functional named by Libxc IDs (`LIBXC_GGA`, `LIBXC_MGGA`, `LIBXC_HGGA`,
`LIBXC_HMGGA`) throws `FunctionalUnavailable`. A functional of the LDA and GGA families runs as
[`KohnSham`](@ref) on the path and the grid of `grid_level` (the Hubbard and field decorators wrap it as they
wrap Hartree–Fock); a meta-GGA throws `NotImplemented` (`"05-dft §meta-GGA"`).

`MP2` runs Hartree–Fock and a double hybrid its Kohn–Sham run, then both add their correlation
energy, [`correlation_energy`](@ref QuantumEngine.SCF.correlation_energy): the density-fitted MP2
parts in the auxiliary basis of the input (`def2-universal-jkfit` by default, which is what the
oracle's def2-SVP-JKFIT name resolves to) with the default frozen core of `mol`, scaled by
`(1, 1)` for MP2 and by the functional's `(c_os, c_ss)` for a double hybrid. The summary's `energy` is the total and its
`correlation_energy` the added term. A restricted-open reference, a Hubbard U, an electric field or a smearing with
either throws an `ArgumentError`. In a solvent the correlation energy is that of the orbitals and orbital energies
of the solvated run, added to its energy (the PTE scheme, perturbation theory on the energy only: the surface charges do not
respond to the correlation), which is logged at `Normal`.

`BWS2`, `CCSD` and `CCSD_T` run Hartree–Fock and `RPA` the PBE0 functional on the grid of `grid_level`, then add their correlation energy in the same
auxiliary basis and frozen core, under the same conditions, and write its lines to `logger`. `CCSD` adds no triples; `CCSD_T` adds them, and `correlation_energy` holds both
parts. For `RPA` the summary's `energy` is the Kohn–Sham energy plus the RPA correlation; the log also gives the sum with the
Hartree–Fock energy of the PBE0 orbitals, which holds no other correlation.

Throws `NotImplemented` for an input that asks for what is not built: a meta-GGA (above), coupled cluster of an unrestricted
reference, EOM-CCSD and the F12 methods (`"22 coupled-cluster extensions"`), CASSCF and DLPNO-MP2 (`"23 multireference and local correlation"`), plane-wave DFT (`"15-planewaves"`), an effective core potential (`"14-embedding §ECP"`), a van der Waals kernel other than D3(BJ) (`"14-embedding §dispersion"`), DMFT (`"25 DMFT and IQA"`), ADMM
(`"04-scf §ADMM"`), EDIIS (`"04-scf §EDIIS"`) and a
lattice (`"15-planewaves"`), F12 (`"22 coupled-cluster extensions"`), ONIOM (`"14-embedding §ONIOM"`) and ZORA (`"99-open-questions §Q-SCOPE"`); an `ArgumentError` when `load_checkpoint` is set and the input names no
checkpoint; and the errors of [`run_scf`](@ref).
"""
function scf_from_input(
        f::F, inp::Input.InputFile, mol::Molecule, bs::BasisSet{T}, logger::Logger;
        nworkers::Int = 1, memory_limit_bytes::Int = 512_000_000, lenient::Bool = false,
        cancel::Threads.Atomic{Bool} = Threads.Atomic{Bool}(false),
        backend::D = nothing, device_memory_limit_bytes::Int = 2^31,
    ) where {F, T <: AbstractFloat, D}
    _check_input_built(inp, true, !isnothing(backend))
    inp.compute_mode === Input.CPU && !isnothing(backend) &&
        throw(ArgumentError("scf: a backend is given, but the input has compute_mode cpu; set compute_mode gpu or hybrid"))
    options = _input_options(T, inp, bs.nao, nworkers, memory_limit_bytes, lenient)
    c = _pt2_fractions(inp)
    correlated = _is_correlated(inp)
    kind = inp.method.kind
    E_c = Ref(zero(T))
    plan = _input_plan(inp, mol, bs, logger, correlated)
    isempty(plan.dispersion) || Dispersion.check_elements(mol)
    correlated && plan.solvation.model !== :none &&
        log_print(logger, Normal, "scf: correlation in the solvent by the PTE scheme: the solvated orbitals and orbital energies, no response of the surface charges")
    # One callback type for every method: each type of it would compile every later stage again.
    summary = _stage_reference(plan, inp, mol, bs, logger, options, cancel, _run_device(backend, inp.compute_mode, device_memory_limit_bytes)) do result
        f(result)::Nothing
        if kind in POST_HF_METHODS
            E_c[] = _post_hf_term(result, kind, mol, bs, plan.aux[1], logger, nworkers, memory_limit_bytes)::T
        elseif correlated
            E_c[] = _pt2_term(result, c, mol, bs, plan.aux[1], nworkers)::T
        end
        return nothing
    end
    E_d = _dispersion_energy(plan.dispersion, mol)
    if !isempty(plan.dispersion)
        log_print(logger, Normal, "  Disp Energy:   " * fmt_fixed(E_d, 20, 12) * " Hartree")
    end
    return SCFSummary{T}(summary.energy + E_c[] + E_d, summary.iterations, summary.n_alpha, summary.n_beta, summary.nspin, E_c[], E_d)
end

# The correlation energy of a result; a restricted open-shell result has none (the input is refused
# before the run), so it is a throw and `correlation_energy` is never compiled for it.
_pt2_term(result::SCFResult{<:Union{RestrictedReference, UnrestrictedReference}}, c, mol, bs, aux, nworkers) =
    correlation_energy(result, c, mol, bs, aux, nworkers)
_pt2_term(::SCFResult{RestrictedOpenReference, N, T}, c, mol, bs, aux, nworkers) where {N, T} =
    throw(ArgumentError("scf: a correlation energy needs a restricted or unrestricted reference"))
_post_hf_term(result::SCFResult{<:Union{RestrictedReference, UnrestrictedReference}}, kind, mol, bs, aux, logger, nworkers, limit) =
    correlation_energy(result, kind, mol, bs, aux, logger, nworkers, limit)
_post_hf_term(::SCFResult{RestrictedOpenReference, N, T}, kind, mol, bs, aux, logger, nworkers, limit) where {N, T} =
    throw(ArgumentError("scf: a correlation energy needs a restricted or unrestricted reference"))

# What the input fixes once per run, as values of one type each: the Hubbard U and its projection, the field, the
# index of the Kohn–Sham word (0 for the methods on Hartree–Fock orbitals), the grid, the solvation, the D3(BJ) parameters as a vector of at most
# one element, and the auxiliary basis as
# a vector of one element when density fitting or a correlation energy needs it, else of none.
struct _InputPlan{T <: AbstractFloat}
    hubbard::Vector{Pair{String, Float64}}
    projection::Symbol
    field::SVector{3, Float64}
    word::Int
    grid::AtomicGridSpec
    solvation::SolvationOptions
    dispersion::Vector{Dispersion.D3BJ{T}}
    aux::Vector{BasisSet{T}}
end

function _input_plan(inp::Input.InputFile, mol::Molecule, bs::BasisSet{T}, logger::Logger, correlated::Bool) where {T}
    m = inp.method.kind
    hf = m in (Input.HF, Input.MP2, Input.BWS2, Input.CCSD, Input.CCSD_T)
    word = hf ? 0 : _word_index(KOHN_SHAM_WORDS, m === Input.RPA ? :pbe0 : _method_word(m), 1)
    grid = hf ? grid_level_spec(1) : grid_level_spec(inp.grid_level)
    needs_aux = correlated || inp.use_ri_j || inp.use_ri_k
    aux = needs_aux ? [_aux_basis(inp, mol, T, logger)] : BasisSet{T}[]
    return _InputPlan{T}(_input_hubbard(inp, mol, bs, logger), inp.hubbard_projection, _input_field(inp, mol, logger), word, grid, _input_solvation(inp, mol, logger), _input_dispersion(inp, T), aux)
end

# The Hubbard U of the input (an empty set when off). Each U is converted from eV as the oracle
# converts it, and a U below 1e-10 eV in magnitude is dropped, as the oracle skips it
# (`hubbard.rs:57-59`). A U whose symbol names no non-ghost atom with a d or f shell in `bs` adds
# nothing, as in the oracle; it is logged as a warning instead of applied.
function _input_hubbard(inp::Input.InputFile, mol::Molecule, bs::BasisSet, logger::Logger)
    U = Pair{String, Float64}[]
    for h in inp.hubbard
        abs(h.U) >= 1.0e-10 || continue
        if _hubbard_selects(h.symbol, mol, bs)
            log_print(logger, Normal, @msg("scf: Hubbard U $(h.symbol) $(h.U) eV"))
            push!(U, h.symbol => h.U / HARTREE_TO_EV)
        else
            log_warning(
                logger,
                @msg("scf: Hubbard U $(h.symbol) $(h.U) eV selects no orbital: no atom $(h.symbol) has a d or f shell in basis $(bs.name)"),
            )
        end
    end
    isempty(U) || log_print(logger, Normal, @msg("scf: Hubbard U on the $(inp.hubbard_projection) d and f orbitals"))
    return U
end

# The field of the input, zero when off.
function _input_field(inp::Input.InputFile, mol::Molecule, logger::Logger)
    field = inp.electric_field
    isnothing(field) && return zero(SVector{3, Float64})
    log_print(logger, Normal, @msg("scf: uniform electric field ($(field[1]), $(field[2]), $(field[3])) au"))
    iszero(mol.charge) || log_print(
        logger, Normal, @msg("scf: the molecule has charge $(mol.charge); its energy in the field depends on the origin of the coordinates"),
    )
    return SVector{3, Float64}(field)
end

# Names in one warning the elements of `mol` that have the default radius of the SMD model.
function _warn_default_radii(mol::Molecule, logger::Logger)
    names, seen = "", falses(nelements())
    for a in mol.atoms
        (a.ghost || smd_has_radius(a.Z) || seen[a.Z]) && continue
        seen[a.Z] = true
        names *= (isempty(names) ? "" : ", ") * a.symbol
    end
    isempty(names) || log_warning(
        logger, @msg("scf: neither the SMD model nor Bondi has a radius for $(names); the model's default of 2 Å is used")
    )
    return nothing
end

# The solvation of the input, the inert model when it asks for none.
function _input_solvation(inp::Input.InputFile, mol::Molecule, logger::Logger)
    s = inp.solvation
    s.model === Input.NoSolvation && return SolvationOptions()
    switching = s.switching === Input.ISWIG ? :iswig : :none
    if s.model === Input.SMD
        epsilon = s.custom_epsilon ? s.epsilon : s.solvent.epsilon
        log_print(logger, Normal, @msg("scf: SMD solvation in $(s.solvent.name), epsilon $(epsilon), $(s.grid_order) points per sphere, switching $(switching)"))
        _warn_default_radii(mol, logger)
        cavity = CavityOptions(; order = s.grid_order, switching)
        return SolvationOptions(; model = :smd, s.solvent, epsilon, cavity, solvent_radius = s.probe_radius)
    end
    radii = s.surface === Input.VdwSurface ? :bondi : s.surface === Input.SASSurface ? :sas : :smd
    radii === :smd && _warn_default_radii(mol, logger)
    cavity = CavityOptions(; radii, scale = s.radii_scaling, order = s.grid_order, switching)
    log_print(logger, Normal, @msg("scf: C-PCM solvation, epsilon $(s.epsilon), $(s.grid_order) points per sphere, switching $(switching)"))
    return SolvationOptions(; model = :cpcm, s.epsilon, cavity)
end

# What `OnDevice` takes besides the method, `nothing` for a run on the CPU.
_run_device(::Nothing, ::Input.ComputeMode, ::Int) = nothing
_run_device(backend, mode::Input.ComputeMode, limit::Int) = (; backend, offload_jk = mode === Input.GPU, device_memory_limit_bytes = limit)

_on_device(m::AbstractMethod, ::Nothing) = m
_on_device(m::AbstractMethod, device::NamedTuple) = OnDevice(m, device.backend; device.offload_jk, device.device_memory_limit_bytes)

# The reference of the input, then the starting guess, which has the reference's spin channels.
function _stage_reference(
        f::F, plan::_InputPlan{T}, inp::Input.InputFile, mol::Molecule, bs::BasisSet{T}, logger::Logger,
        options::SCFOptions{T}, cancel::Threads.Atomic{Bool}, device::D,
    ) where {F, T, D}
    r = inp.method.reference
    if r === Input.Restricted || (r === Input.AutoReference && mol.multiplicity == 1)
        ref = RestrictedReference()
        return _stage_path(f, ref, _input_guess(inp, ref, mol, bs, logger, options.lenient), plan, inp, mol, bs, logger, options, cancel, device)
    elseif r === Input.RestrictedOpen
        ref = RestrictedOpenReference()
        return _stage_path(f, ref, _input_guess(inp, ref, mol, bs, logger, options.lenient), plan, inp, mol, bs, logger, options, cancel, device)
    else
        ref = UnrestrictedReference()
        return _stage_path(f, ref, _input_guess(inp, ref, mol, bs, logger, options.lenient), plan, inp, mol, bs, logger, options, cancel, device)
    end
end

function _aux_basis(inp::Input.InputFile, mol::Molecule, ::Type{T}, logger::Logger) where {T}
    name = inp.aux_basis
    if name === nothing
        log_print(logger, Normal, @msg("scf: aux_basis is not given; using $(AUX_BASIS_DEFAULT)"))
        return build_basis(mol, AUX_BASIS_DEFAULT, T; logger)
    end
    return build_basis(mol, name, T; logger)
end

# Whether the packed store of the basis and the buffers of its workspace at `nworkers` fit the
# memory limit.
_packed_fits(::Type{T}, bs::BasisSet, nworkers::Int, memory_limit_bytes::Int) where {T} =
    _packed_jk_bytes(T, bs.nao, nworkers) <= memory_limit_bytes

# The J/K path of the input: density-fitted where it asks for that, else the packed store when it fits the memory limit.
function _input_path(plan::_InputPlan{T}, inp::Input.InputFile, bs::BasisSet{T}, nworkers::Int, memory_limit_bytes::Int) where {T}
    inp.use_ri_j && inp.use_ri_k && return JKPath{T}(RIJK(plan.aux[1]))
    inp.use_ri_j && return JKPath{T}(RIJ(plan.aux[1]))
    inp.use_ri_k && return JKPath{T}(RIK(plan.aux[1]))
    return _packed_fits(T, bs, nworkers, memory_limit_bytes) ? JKPath{T}(PackedJK()) : JKPath{T}(DirectJK())
end

function _stage_path(
        f::F, ref::AbstractReference, start::StartGuess, plan::_InputPlan{T}, inp::Input.InputFile, mol::Molecule,
        bs::BasisSet{T}, logger::Logger, options::SCFOptions{T}, cancel::Threads.Atomic{Bool}, device::D,
    ) where {F, T, D}
    path = _input_path(plan, inp, bs, options.nworkers, options.memory_limit_bytes)
    log_print(logger, Normal, @msg("scf: J/K path $(_path_name(path))"))
    return _stage_leaf(f, ref, path, start, plan, mol, bs, logger, options, cancel, device)
end

# The starting guess of the input's checkpoint as a vector of one element, or an empty one when
# `lenient` and the checkpoint is incompatible with `mol`, `bs` and `ref`, which it logs. A vector
# keeps the return type concrete, which a `Union` with `Nothing` does not under the policy's
# `:typestable`. An unreadable file throws.
function _restart_guess(
        inp::Input.InputFile, ref::AbstractReference, mol::Molecule, bs::BasisSet{T}, logger::Logger, lenient::Bool,
    ) where {T}
    path = inp.checkpoint
    path === nothing && throw(ArgumentError("scf: load_checkpoint is set but the input names no checkpoint"))
    stored = read_checkpoint(path, ref, T)
    why = incompatibility(stored, mol, bs, ref)
    isempty(why) && return [stored[1]]
    lenient || throw(ArgumentError(why))
    log_warning(logger, @msg("scf: checkpoint $(path) is not used: $(why); starting from the $(inp.guess) guess"))
    return DensityGuess{nspin(ref), T}[]
end

# The one place the method's type is chosen: Hartree–Fock, or Kohn–Sham with the plan's word and
# grid, each on the device of the run, if it has one, and decorated with the plan's Hubbard U, field and solvation.
function _stage_leaf(
        f::F, ref::AbstractReference, path::JKPath{T}, start::StartGuess, plan::_InputPlan{T}, mol::Molecule,
        bs::BasisSet{T}, logger::Logger, options::SCFOptions{T}, cancel::Threads.Atomic{Bool}, device::D,
    ) where {F, T, D}
    if iszero(plan.word)
        method = WithSolvation(WithField(WithHubbard(_on_device(HartreeFock(path), device), plan.hubbard; plan.projection), plan.field), plan.solvation)
        return _stage_run(f, ref, method, start, mol, bs, logger, options, cancel)
    end
    method = WithSolvation(WithField(WithHubbard(_on_device(KohnShamWord(plan.word, path; grid = plan.grid), device), plan.hubbard; plan.projection), plan.field), plan.solvation)
    return _stage_run(f, ref, method, start, mol, bs, logger, options, cancel)
end

# The position of the registry word `word` among `words`.
_word_index(::Tuple{}, word::Symbol, k::Int) = throw(ArgumentError(@msg("scf: method $(word) is not a Kohn–Sham word")))
_word_index(words::Tuple, word::Symbol, k::Int) = _val_symbol(first(words)) === word ? k : _word_index(Base.tail(words), word, k + 1)

# The starting guess: the checkpoint's when the input restarts and it is usable, else the input's.
function _input_guess(
        inp::Input.InputFile, ref::AbstractReference, mol::Molecule, bs::BasisSet{T}, logger::Logger, lenient::Bool,
    ) where {T}
    N = nspin(ref)
    guesses = inp.load_checkpoint ? _restart_guess(inp, ref, mol, bs, logger, lenient) : DensityGuess{N, T}[]
    isempty(guesses) || return StartGuess{N, T}(DENSITY_GUESS, Int[], Int[], [guesses[begin]])
    return _word_guess(inp, StartGuess{N, T})
end

# The guess that the input names.
function _word_guess(inp::Input.InputFile, ::Type{StartGuess{N, T}}) where {N, T}
    inp.guess === :sad && return StartGuess{N, T}(SAD_GUESS, copy(inp.guess_charges), copy(inp.guess_spins), DensityGuess{N, T}[])
    inp.guess === :gwh && return StartGuess{N, T}(GWH_GUESS)
    inp.guess === :core && return StartGuess{N, T}(CORE_GUESS)
    inp.guess === :default && return StartGuess{N, T}(DEFAULT_GUESS)
    throw(ArgumentError(@msg("scf: unknown guess :$(inp.guess) (expected :default, :sad, :gwh or :core)")))
end

_smd_energy(label::String, E::Float64) =
    "  " * fmt_str(label, 36) * fmt_fixed(E, 14, 8) * " Hartree (" * fmt_fixed(E * HARTREE_TO_KCAL, 10, 4) * " kcal/mol)"

# The report of an SMD run whose solvation term is `total`: that of the oracle (runners/context.rs:31-45), whose
# electrostatic energy is, as here, the reaction-field term of the solvated run, without the distortion of the solute.
function _log_smd(logger::Logger, mol::Molecule, o::SolvationOptions, total::Float64)
    s, t = o.solvent, smd_surface_term(mol, o.solvent; o.solvent_radius)
    line(text) = log_print(logger, Normal, text)
    line(@msg("SMD Solvation Model Results (Solvent: $(s.name))"))
    line("  Solvent Dielectric Constant (ε):   " * fmt_fixed(o.epsilon, 12, 2))
    line("  Refractive Index (n_20^D):          " * fmt_fixed(s.n, 12, 4))
    line("  Surface Tension (γ):                " * fmt_fixed(s.gamma, 12, 2) * " cal/(mol·Å²)")
    line(
        "  Acidity (α): " * fmt_fixed(s.alpha, 6, 2) * "   Basicity (β): " * fmt_fixed(s.beta, 6, 2) *
            "   Aromaticity (φ): " * fmt_fixed(s.phi, 6, 3) * "   Halogenicity (ψ): " * fmt_fixed(s.psi, 6, 3)
    )
    line(_smd_energy("Electrostatic Energy (q·V/2):", total - t.energy))
    line(_smd_energy("Non-electrostatic Energy (G_CDS):", t.energy))
    line(_smd_energy("Solvation Term of the Energy:", total))
    line("  Total Solvent-Accessible Surface:   " * fmt_fixed(sum(t.areas), 12, 4) * " Å²")
    line("  Molecular Surface Tension (σ_M):    " * fmt_fixed(t.molecular, 12, 4) * " cal/(mol·Å²)")
    line("  Atom   Element      SASA (Å²)    σ_k (cal/(mol·Å²))")
    for (k, (a, A, σ)) in enumerate(zip(mol.atoms, t.areas, t.tensions))
        line("  " * fmt_int(k, 4) * "   " * fmt_str(a.symbol, 6) * "     " * fmt_fixed(A, 10, 4) * "     " * fmt_fixed(σ, 12, 4))
    end
    return nothing
end

function _stage_run(
        f::F, ref::AbstractReference, method::WithSolvation, guess::StartGuess, mol::Molecule, bs::BasisSet{T},
        logger::Logger, options::SCFOptions{T}, cancel::Threads.Atomic{Bool},
    ) where {F, T}
    nw = run_workers(method, bs, options.nworkers)
    nw == options.nworkers || log_print(logger, Normal, @msg("scf: $(nw) of at most $(options.nworkers) workers: the basis set has $(length(bs.shells)) shells"))
    result = run_scf(ref, mol, bs, method; options = _with_resources(options, nw, options.memory_limit_bytes), guess, logger, cancel)
    solvation = Float64(result.energy_components.solvation)
    method.options.model === :cpcm && log_print(logger, Normal, "  Solv Energy:   " * fmt_fixed(solvation, 20, 12) * " Hartree")
    method.options.model === :smd && _log_smd(logger, mol, method.options, solvation)
    f(result)::Nothing
    return SCFSummary{T}(result.energy, result.iterations, result.n_alpha, result.n_beta, nspin(ref))
end
