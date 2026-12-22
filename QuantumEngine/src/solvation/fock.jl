# The coupling of the surface charges to a density: the potential of the solute at the surface and the
# solvent's term of the Fock matrix.

"""
    solvation_workspace(pcm::CPCM, bs::BasisSet; nworkers = 1, memory_limit_bytes = 512_000_000, nblock = 1) -> PotentialWorkspace

The [`PotentialWorkspace`](@ref QuantumEngine.Integrals.PotentialWorkspace) of `bs` on the points of
`pcm`'s cavity. When the integrals fit `memory_limit_bytes` they are computed here on `nworkers`
threads, which are free again when the call returns. Above the limit the workspace keeps
`nworkers − 1` threads until it is closed.
`nblock` is the number of densities of one pass over the integrals.
"""
function solvation_workspace(pcm::CPCM{T}, bs::BasisSet{T}; nworkers::Int = 1, memory_limit_bytes::Int = 512_000_000, nblock::Int = 1) where {T}
    points = pcm.cavity.points
    ws = PotentialWorkspace(bs, size(points, 2); nworkers, memory_limit_bytes, nblock)
    ws.in_core || return ws
    try
        compute_integrals!(ws, bs, points)
    finally
        close(ws)
    end
    return ws
end

# `-x` into `y`, which may be `x`.
function _negate!(y::Vector, x::Vector)
    for i in eachindex(y, x)
        y[i] = -x[i]
    end
    return y
end

# Subtracts `v` from the potential of the nuclei and point charges of `mol` at the points and writes the
# difference, the potential of the solute, into `V`.
function _solute_potential!(V::Vector{T}, v::Vector{T}, points::Matrix{T}, mol::Molecule) where {T}
    for i in eachindex(V, v)
        s = _point(points, i)
        x = -v[i]
        for a in mol.atoms
            a.ghost || (x += T(a.Z) / sqrt(sum(abs2, SVector{3, T}(a.position) - s)))
        end
        for c in mol.point_charges
            x += T(c.charge) / sqrt(sum(abs2, SVector{3, T}(c.position) - s))
        end
        V[i] = x
    end
    return V
end

"""
    solvation_fock!(F::AbstractMatrix, pcm::CPCM, bs::BasisSet, P::AbstractMatrix, mol::Molecule, ws::PotentialWorkspace) -> G

Solve for the surface charges of `pcm` in the potential of the solute, the nuclei and external point
charges of `mol` and the electrons of the total density matrix `P`,

    V_i = Σ_A Z_A/|R_A − s_i| − Σ_μν P_μν ⟨μ|1/|r − s_i||ν⟩,

add the solvent's term `−Σ_i q_i ⟨μ|1/|r − s_i||ν⟩` to `F`, and return the solvation energy
`G = ½ q·V`. The term is the derivative of `G` with respect to `P`. `ws` is the
[`solvation_workspace`](@ref) of `pcm` and `bs`. An empty cavity adds nothing and gives 0. Throws the
errors of [`potential!`](@ref QuantumEngine.Integrals.potential!).
"""
function solvation_fock!(F::AbstractMatrix, pcm::CPCM{T}, bs::BasisSet{T}, P::AbstractMatrix, mol::Molecule, ws::PotentialWorkspace{T}) where {T}
    isempty(pcm.q) && return zero(T)
    points = pcm.cavity.points
    potential!(pcm.work, bs, P, points, ws)
    _solute_potential!(pcm.V, pcm.work, points, mol)
    G = solve_charges!(pcm, pcm.V)
    _negate!(pcm.work, pcm.q)
    potential_fock!(F, bs, pcm.work, points, ws)
    return G
end

"""
    solvation_response!(G::AbstractMatrix, pcm::CPCM, bs::BasisSet, D::AbstractMatrix, ws::PotentialWorkspace) -> G

Add to `G` the change of [`solvation_fock!`](@ref)'s matrix when the total density matrix changes by the
symmetric `D`: `−Σ_i q̃_i ⟨μ|1/|r − s_i||ν⟩` with `A q̃ = f Σ_μν D_μν ⟨μ|1/|r − s_i||ν⟩`. The solvent's matrix is
an affine function of the density, so this is the change for a `D` of any size. The charges and the
potential in `pcm` are those of `D` afterwards. Errors as for [`solvation_fock!`](@ref).
"""
function solvation_response!(G::AbstractMatrix, pcm::CPCM{T}, bs::BasisSet{T}, D::AbstractMatrix, ws::PotentialWorkspace{T}) where {T}
    isempty(pcm.q) && return G
    points = pcm.cavity.points
    potential!(pcm.work, bs, D, points, ws)
    _negate!(pcm.work, pcm.work)
    solve_charges!(pcm, pcm.work)
    _negate!(pcm.work, pcm.q)
    potential_fock!(G, bs, pcm.work, points, ws)
    return G
end

"""
    solvation_response!(G::AbstractArray{<:Any,3}, pcm::CPCM, bs::BasisSet, D::AbstractArray{<:Any,3}, ws::PotentialWorkspace, V::AbstractMatrix) -> G

The method above for each of the densities `D[:, :, k]` and matrices `G[:, :, k]`, in passes over the integrals of
`ws`'s `nblock` densities. `V` is scratch, a column of one number per surface point for each density; `pcm` keeps its
charges.
"""
function solvation_response!(
        G::AbstractArray{<:Any, 3}, pcm::CPCM{T}, bs::BasisSet{T}, D::AbstractArray{<:Any, 3}, ws::PotentialWorkspace{T}, V::AbstractMatrix{T}
    ) where {T}
    isempty(pcm.q) && return G
    points = pcm.cavity.points
    potential!(V, bs, D, points, ws)
    # −f A⁻¹ v: the negative of the induced charges, which are those of the potential −v of the electrons.
    _solve_block!(V, pcm)
    potential_fock!(G, bs, V, points, ws)
    return G
end
