# The correlation energies of an input file: the methods of `SCF.correlation_energy` that `scf_from_input` calls for the direct RPA, BW-s2,
# CCSD and CCSD(T), on density-fitted integrals with the default frozen core.

# One energy line in the oracle's format: the label, the value with 10 decimals ending in column 43, the unit.
_energy_line(label::String, E::Real) = label * fmt_fixed(E, 43 - length(label), 10) * " Hartree"

# The energies of an MP2-like list of `(label, energy)` pairs, one line each.
function _log_energies(logger::Logger, lines::Vector{Tuple{String, Float64}})
    for (label, E) in lines
        log_print(logger, Normal, _energy_line(label, E))
    end
    return nothing
end

function SCF.correlation_energy(
        result::SCFResult{RestrictedReference, 1, T}, kind::Input.MethodKind, mol::Molecule, bs::BasisSet{T}, aux::BasisSet{T}, logger::Logger,
        nworkers::Int, memory_limit_bytes::Int,
    ) where {T}
    frozen = frozen_core(mol)
    C, no = result.mo_coefficients[1], result.n_alpha
    nv = size(C, 2) - no
    ctx = RIContext(bs, aux; memory_limit_bytes)
    if kind === Input.CCSD || kind === Input.CCSD_T
        mo = ri_mo_integrals(ctx, C, no, nv; blocks = (:ov, :oo, :vv), frozen)
        return _cc_energy(result, mo, frozen, kind === Input.CCSD_T, logger, nworkers, memory_limit_bytes)
    end
    return _pair_or_rpa_energy(result, ri_mo_integrals(ctx, C, no, nv; frozen), frozen, kind, logger, nworkers, memory_limit_bytes)
end

function SCF.correlation_energy(
        result::SCFResult{UnrestrictedReference, 2, T}, kind::Input.MethodKind, mol::Molecule, bs::BasisSet{T}, aux::BasisSet{T}, logger::Logger,
        nworkers::Int, memory_limit_bytes::Int,
    ) where {T}
    frozen = frozen_core(mol)
    ctx = RIContext(bs, aux; memory_limit_bytes)
    Ca, Cb = result.mo_coefficients
    mo = (
        ri_mo_integrals(ctx, Ca, result.n_alpha, size(Ca, 2) - result.n_alpha; frozen),
        ri_mo_integrals(ctx, Cb, result.n_beta, size(Cb, 2) - result.n_beta; frozen),
    )
    return _pair_or_rpa_energy(result, mo, frozen, kind, logger, nworkers, memory_limit_bytes)
end

function _cc_energy(result::SCFResult, mo::MOIntegrals{T}, frozen::FrozenCore, triples::Bool, logger::Logger, nworkers::Int, memory_limit_bytes::Int) where {T}
    cc = ccsd(result, mo; frozen, nworkers, memory_limit_bytes)
    E = cc.E_corr
    lines = [("  CCSD Correlation:", Float64(E)), ("  Total CCSD Energy:", Float64(result.energy + E))]
    if triples
        E_T = ccsd_t(cc, result, mo; frozen, nworkers, memory_limit_bytes)
        E += E_T
        push!(lines, ("  (T) Correction:", Float64(E_T)), ("  Total CCSD(T) Energy:", Float64(result.energy + E)))
    end
    _log_energies(logger, lines)
    return E
end

function _pair_or_rpa_energy(result::SCFResult, mo, frozen::FrozenCore, kind::Input.MethodKind, logger::Logger, nworkers::Int, memory_limit_bytes::Int)
    if kind === Input.BWS2
        e = bws2(result, mo; frozen, nworkers, memory_limit_bytes)
        _log_energies(
            logger, [
                ("  Standard MP2 Energy:", Float64(e.E_mp2)), ("  Standard BW2 Energy:", Float64(e.E_bw2)),
                ("  Modified BWs2 Corr:", Float64(e.E_corr)), ("  Total BWs2 Energy:", Float64(result.energy + e.E_corr)),
            ]
        )
        return e.E_corr
    end
    kind === Input.RPA || throw(ArgumentError(@msg("correlation: no correlation energy for method $(string(Symbol(kind)))")))
    E = drpa(result, mo; frozen, nworkers, memory_limit_bytes)
    _log_energies(
        logger, [
            ("  RPA Correlation:", Float64(E)), ("  Total RPA Energy:", Float64(result.energy + E)),
            ("  Total EXX+RPA Energy:", Float64(_exact_exchange_energy(result) + E)),
        ]
    )
    return E
end

# The Hartree–Fock energy of the orbitals of a PBE0 run: its one-electron, Coulomb, nuclear and solvation energies and its exchange energy, which carries PBE0's
# exact-exchange fraction 1/4, in full. The functional's own terms are left out.
function _exact_exchange_energy(result::SCFResult{R, N, T}) where {R, N, T}
    c = result.energy_components
    return c.one_electron + c.coulomb + 4 * c.exchange + c.nuclear + c.solvation
end
