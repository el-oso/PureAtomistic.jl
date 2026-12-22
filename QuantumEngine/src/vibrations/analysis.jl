# The harmonic vibrational analysis.

"""
    FREQ_CM1

The wavenumber, in cm⁻¹, of a mass-weighted Hessian eigenvalue of 1 Ha/(bohr² amu):
`√(E_h / (a₀² amu)) / (2π c · 100)` with `E_h`, `a₀`, `amu` and `c` from `Units`.
"""
const FREQ_CM1 = sqrt(Units.HARTREE_TO_JOULE / (Units.BOHR_TO_METER^2 * Units.AMU_TO_KG)) / (2π * Units.SPEED_OF_LIGHT * 100)

"""
    analyze(H::AbstractMatrix, mol; project = true, average_masses = false,
            linear_tol = sqrt(eps(T))) -> VibrationalAnalysis{T}
    analyze(hr::HessianResult, mol; kw...) -> VibrationalAnalysis{T}

The harmonic analysis of the Cartesian Hessian `H` (`3N × 3N`, Ha/bohr², coordinate
`3(a − 1) + k` for atom `a`, axis `k`) of `mol`, with the masses of [`masses`](@ref)
(`average_masses = true`: the standard atomic weights).

`H` is mass weighted, `K = M^{-1/2} H M^{-1/2}`. With `project = true` the rigid motions are
projected out, `K ← P K P` with `P = I − D Dᵀ` and `D` the orthonormal mass-weighted translations and
rotations about the principal axes through the center of mass: 3 rotations, 2 for a linear molecule
(`_islinear` with `linear_tol`; the rotation about the molecular axis is dropped), none for one
atom. Of the eigenpairs of `K`, the `3N − 6` (`3N − 5`, `0`) that overlap least with `D` are the
vibrations, in ascending order of eigenvalue, and the eigenvalues of the others are
`tr_eigenvalues`; with `project = false` every eigenpair is a mode and `tr_eigenvalues` is empty. External point charges hold a
molecule in place, so its rigid motions then have frequencies of their own, which the projection takes out.

A mode's frequency is `sign(λ) √|λ| FREQ_CM1` cm⁻¹ (negative for an imaginary mode); its column of
`modes` is the mass-weighted unit vector `q`, signed so that its component of largest magnitude
(the first, on ties) is positive; its reduced mass is `1 / Σ_j q_j² / m_j` (amu), `m_j` the mass of
the atom of coordinate `j`. `H` must be symmetric: its asymmetric part is not checked, and the
eigensolver reads one triangle of the projected matrix. Throws a `DimensionMismatch` when `H` is
not `3N × 3N`.
"""
function analyze(
        H::AbstractMatrix, mol::Molecule{T}; project::Bool = true, average_masses::Bool = false,
        linear_tol = sqrt(eps(T)),
    ) where {T}
    Base.require_one_based_indexing(H)
    m = masses(mol; average = average_masses)
    natom = length(m)
    n = 3natom
    size(H) == (n, n) ||
        throw(DimensionMismatch(@msg("vibrations: the Hessian is $(size(H, 1)) × $(size(H, 2)), $(natom) atoms need $(n) × $(n)")))
    K = Matrix{T}(undef, n, n)
    _mass_weight!(K, H, m)
    moments = principal_moments(mol, m)
    linear = _islinear(moments, T(linear_tol))
    D = _rigid_motions(mol, m, linear)
    if project
        ws = (W = Matrix{T}(undef, n, size(D, 2)), C = Matrix{T}(undef, size(D, 2), size(D, 2)), V = Matrix{T}(undef, n, size(D, 2)))
        _project!(K, D, ws)
    end
    # The QL solver of `SCF`: on Hessians of 9 to 93 coordinates it is 2.5 to 2.9 times faster than
    # LAPACK's `eigen` through LinearAlgebra.
    ews = EigenWorkspace{T}(n)
    symmetric_eigen!(ews.λ, ews.V, K, ews)
    λ, Q = ews.λ, ews.V
    if project
        nvib = n - size(D, 2)
        overlap = vec(sum(abs2, D' * Q; dims = 1))
        order = sortperm(overlap)
        vib = sort!(order[1:nvib])
        tr = λ[sort!(order[(nvib + 1):n])]
    else
        vib = collect(1:n)
        tr = T[]
    end
    modes = Q[:, vib]
    for c in axes(modes, 2)
        _sign_mode!(view(modes, :, c))
    end
    freqs = T[sign(l) * sqrt(abs(l)) * T(FREQ_CM1) for l in λ[vib]]
    μ = T[inv(sum(modes[j, c]^2 / m[(j - 1) ÷ 3 + 1] for j in 1:n)) for c in axes(modes, 2)]
    return VibrationalAnalysis{T}(freqs, modes, μ, m, linear, tr, Symmetric(K))
end

analyze(hr::HessianResult, mol::Molecule; kw...) = analyze(hr.hessian, mol; kw...)

"""
    _mass_weight!(K, H, m) -> K

`K[i, j] = H[i, j] / √(m_a m_b)` with `a` and `b` the atoms of coordinates `i` and `j`.
"""
function _mass_weight!(K::AbstractMatrix, H::AbstractMatrix, m::AbstractVector)
    Base.require_one_based_indexing(K, H, m)
    # One weight per atom pair; the 3 × 3 block of the pair shares it.
    for b in eachindex(m), a in eachindex(m)
        w = inv(sqrt(m[a] * m[b]))
        for j in (3b - 2):3b, i in (3a - 2):3a
            K[i, j] = H[i, j] * w
        end
    end
    return K
end

"""
    _project!(K, D, ws) -> K

`K ← P K P` with `P = I − D Dᵀ` for the orthonormal columns `D`: `K − D Wᵀ − W Dᵀ + D C Dᵀ` with
`W = K D` and `C = Dᵀ K D`, in the scratch `ws = (; W, C, V)` (`W`, `V`: `n × d`; `C`: `d × d`).
"""
function _project!(K::AbstractMatrix, D::AbstractMatrix, ws)
    Base.require_one_based_indexing(K, D)
    W, C, V = ws.W, ws.C, ws.V
    mul!(W, K, D)
    mul!(C, D', W)
    mul!(V, D, C)
    # K − D Wᵀ − W Dᵀ + V Dᵀ, V = D C.
    mul!(K, D, W', -1, 1)
    mul!(K, W, D', -1, 1)
    mul!(K, V, D', 1, 1)
    return K
end

# The orthonormal mass-weighted rigid motions of `mol` (`3N × d`): the 3 translations `√m_a e_k / √M`
# and the rotations about the principal axes `u` through the center of mass, `√m_a (u × r_a) / √I`,
# 2 for a linear molecule (the axis of the smallest moment dropped) and none for one atom. The
# rotations about principal axes are orthogonal to each other and to the translations.
function _rigid_motions(mol::Molecule{T}, m::AbstractVector, linear::Bool) where {T}
    Base.require_one_based_indexing(m)
    atoms = mol.atoms
    natom = length(m)
    M = sum(m)
    msum = zero(SVector{3, T})
    for (j, i) in enumerate(eachindex(atoms))
        msum += m[j] * atoms[i].position
    end
    c = msum / M
    r = Vector{SVector{3, T}}(undef, natom)
    for (j, i) in enumerate(eachindex(atoms))
        r[j] = atoms[i].position - c
    end
    I = zero(SMatrix{3, 3, T})
    for a in 1:natom
        I += m[a] * (sum(abs2, r[a]) * SMatrix{3, 3, T}(1, 0, 0, 0, 1, 0, 0, 0, 1) - r[a] * r[a]')
    end
    axes_ = eigen(Symmetric(I))
    nrot = natom == 1 ? 0 : linear ? 2 : 3
    D = zeros(T, 3natom, 3 + nrot)
    for k in 1:3, a in 1:natom
        D[3(a - 1) + k, k] = sqrt(m[a] / M)
    end
    for (p, ax) in enumerate((4 - nrot):3)
        u = SVector{3, T}(axes_.vectors[1, ax], axes_.vectors[2, ax], axes_.vectors[3, ax])
        for a in 1:natom
            v = sqrt(m[a]) * cross(u, r[a])
            for k in 1:3
                D[3(a - 1) + k, 3 + p] = v[k]
            end
        end
        col = view(D, :, 3 + p)
        col ./= norm(col)
    end
    return D
end

# Scales the mode `q` by −1 when its component of largest magnitude (the first, on ties) is negative.
function _sign_mode!(q::AbstractVector)
    best = firstindex(q)
    for i in eachindex(q)
        abs(q[i]) > abs(q[best]) && (best = i)
    end
    q[best] < 0 && (q .= .-q)
    return q
end
