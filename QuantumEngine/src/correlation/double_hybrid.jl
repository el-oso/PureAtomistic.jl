"""
    double_hybrid_energy(scf::SCFResult, spec::XCSpec, mo; frozen::FrozenCore, nworkers = 1) -> (E_total, E_pt2)

The double-hybrid energy of a converged Kohn–Sham run: `E_pt2 = c_os E_os + c_ss E_ss`, the
opposite-spin and same-spin parts of [`mp2`](@ref) on the run's orbitals scaled by
`(c_os, c_ss) = pt2(spec)`, and `E_total = scf.energy + E_pt2`. `scf.energy` is the Kohn–Sham part,
whose exchange and correlation weights already carry the double hybrid's `1 − c`. `mo`, `frozen`
and `nworkers` are those of `mp2`, which throws their errors.
"""
function double_hybrid_energy(scf::SCFResult{R, N, T}, spec::XCSpec, mo; frozen::FrozenCore, nworkers::Int = 1) where {R, N, T}
    c_os, c_ss = pt2(spec)
    e = mp2(scf, mo; frozen, nworkers)
    E_pt2 = T(c_os) * e.E_os + T(c_ss) * e.E_ss
    return (E_total = scf.energy + E_pt2, E_pt2)
end

# The methods of `SCF.correlation_energy`, which `scf_from_input` calls for MP2 (`c = (1, 1)`) and
# the double hybrids: the density-fitted MP2 parts on the default frozen core, scaled as
# `double_hybrid_energy` scales them. The contexts give no exchange, so they hold no occupied-orbital
# buffers (`max_occupied = 0`).
function SCF.correlation_energy(
        result::SCFResult{RestrictedReference, 1, T}, c::NTuple{2, Float64}, mol::Molecule, bs::BasisSet{T}, aux::BasisSet{T}, nworkers::Int,
    ) where {T}
    frozen = frozen_core(mol)
    C = result.mo_coefficients[1]
    mo = ri_mo_integrals(RIContext(bs, aux; max_occupied = 0), C, result.n_alpha, size(C, 2) - result.n_alpha; frozen)
    e = mp2(result, mo; frozen, nworkers)
    return T(c[1]) * e.E_os + T(c[2]) * e.E_ss
end

function SCF.correlation_energy(
        result::SCFResult{UnrestrictedReference, 2, T}, c::NTuple{2, Float64}, mol::Molecule, bs::BasisSet{T}, aux::BasisSet{T}, nworkers::Int,
    ) where {T}
    frozen = frozen_core(mol)
    ctx = RIContext(bs, aux; max_occupied = 0)
    Ca, Cb = result.mo_coefficients
    mo = (
        ri_mo_integrals(ctx, Ca, result.n_alpha, size(Ca, 2) - result.n_alpha; frozen),
        ri_mo_integrals(ctx, Cb, result.n_beta, size(Cb, 2) - result.n_beta; frozen),
    )
    e = mp2(result, mo; frozen, nworkers)
    return T(c[1]) * e.E_os + T(c[2]) * e.E_ss
end
