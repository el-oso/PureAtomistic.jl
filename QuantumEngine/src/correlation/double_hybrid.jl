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
