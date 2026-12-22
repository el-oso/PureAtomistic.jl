# The gradient of the solvation energy at a fixed density.
#
# The charges make q·V + qᵀA q/(2f) stationary, and its value there is G = ½ q·V, so the derivative of G
# is qᵀ dV + qᵀ dA q/(2f) at fixed q. The points move with their atoms. The derivatives of the pair
# functions of `A` and of the switching function are PureTaylor series in the distance or its square.

# Beyond this argument `1 − erf(x)` is below half an ulp of 1 in Float64.
const ERF_ONE = 6

# erf(x) = 2x/√π F₀(x²) from the table of the Boys function. `Special.erf` computes in double-double for the last ulp,
# which the switching function does not need.
_erf(x::T) where {T <: AbstractFloat} = abs(x) > ERF_ONE ? copysign(one(T), x) : 2 / sqrt(T(π)) * x * boys(0, x^2)
_erf_series(x::T, ::Val{1}) where {T} = (_erf(x), 2 / sqrt(T(π)) * fast_exp(-x^2))
_erf_series(x::T, ::Val{2}) where {T} = ((e, d) = _erf_series(x, Val(1)); (e, d, -x * d))

# The series of erf and of the Boys function F₀ (dF_m/dt = −F_{m+1}) of a Taylor number.
function _erf(a::Taylor{N, K, M, T}) where {N, K, M, T}
    x = value(a)
    abs(x) > ERF_ONE && return copysign(one(T), x) * one(a)
    return compose(a, _erf_series(x, Val(K)), one(T))
end

_boys0_series(x::T, ::Val{1}) where {T} = (boys(0, x), -boys(1, x))
_boys0_series(x::T, ::Val{2}) where {T} = (boys(0, x), -boys(1, x), boys(2, x) / 2)

_boys0(x::AbstractFloat) = boys(0, x)
_boys0(a::Taylor{N, K, M, T}) where {N, K, M, T} = compose(a, _boys0_series(value(a), Val(K)), one(T))

# The factor `_outside(ζ, R, r)` and its derivative along the distance `r`.
function _outside_slope(ζ::T, R::T, r::T) where {T}
    w = _outside(ζ, R, variable(Val(1), Val(1), Val(1), r))
    return value(w), coefficient(w, (1,))
end

# The entry `A_ij` as a series, for `r2` the series of the squared distance of its points.
_pair_series(cavity::Cavity, i::Int, j::Int, r2::Taylor) =
    _is_smooth(cavity) && _overlap(cavity.zeta[i], cavity.zeta[j], value(r2)) ?
    _gaussian_coulomb(_joint_exponent(cavity.zeta[i], cavity.zeta[j]), r2) : inv(sqrt(r2))

# The derivative along `d = s_i − s_j` of `A_ij`.
_pair_derivative(cavity::Cavity, i::Int, j::Int, d::SVector{3}) =
    2 * coefficient(_pair_series(cavity, i, j, variable(Val(1), Val(1), Val(1), sum(abs2, d))), (1,)) * d

@inline function _add_row!(G::AbstractMatrix, a::Int, x::SVector{3})
    o1, o2 = firstindex(G, 1) - 1, firstindex(G, 2) - 1
    for k in 1:3
        G[o1 + a, o2 + k] += x[k]
    end
    return nothing
end

# Adds `qᵀ dA q/(2f)`: the pairs of points of different atoms and, for the smooth cavity, the diagonal
# `A_ii = ζ_i √(2/π)/F_i`, whose derivative is `−A_ii dF_i/F_i`.
function _surface_gradient!(G::AbstractMatrix, pcm::CPCM{T}, mol::Molecule) where {T}
    cavity, q = pcm.cavity, pcm.q
    for j in eachindex(q)
        b = cavity.atom[j]
        s = _point(cavity.points, j)
        force = zero(SVector{3, T})
        for i in eachindex(q)
            a = cavity.atom[i]
            # Each pair of atoms once; the distance of two points of one atom is fixed.
            a > b || continue
            x = q[i] * _pair_derivative(cavity, i, j, _point(cavity.points, i) - s)
            _add_row!(G, a, (q[j] / pcm.f) * x)
            force += x
        end
        _add_row!(G, b, -(q[j] / pcm.f) * force)
        _is_smooth(cavity) && _switching_gradient!(G, pcm, mol, j)
    end
    return nothing
end

function _switching_gradient!(G::AbstractMatrix, pcm::CPCM{T}, mol::Molecule, j::Int) where {T}
    cavity = pcm.cavity
    b, ζ = cavity.atom[j], cavity.zeta[j]
    s = _point(cavity.points, j)
    c = -pcm.q[j]^2 * _self_interaction(cavity, j) / (2 * pcm.f)
    for (a, atom) in enumerate(mol.atoms)
        R = cavity.radii[a]
        (a == b || iszero(R)) && continue
        # dF/F over the product of the factors of the spheres.
        d = s - SVector{3, T}(atom.position)
        r = sqrt(sum(abs2, d))
        w, slope = _outside_slope(ζ, R, r)
        x = (c * slope / (w * r)) * d
        _add_row!(G, b, x)
        _add_row!(G, a, -x)
    end
    return nothing
end

# Adds `Σ_i q_i ∂/∂R Σ_A Z_A/|R_A − s_i|`; the point charges of `mol` stay, and a nucleus keeps its
# distance to the points of its own atom.
function _nuclear_gradient!(G::AbstractMatrix, pcm::CPCM{T}, mol::Molecule) where {T}
    cavity = pcm.cavity
    for i in eachindex(pcm.q)
        b = cavity.atom[i]
        s = _point(cavity.points, i)
        for (a, atom) in enumerate(mol.atoms)
            (atom.ghost || a == b) && continue
            d = SVector{3, T}(atom.position) - s
            x = (pcm.q[i] * T(atom.Z) / sqrt(sum(abs2, d))^3) * d
            _add_row!(G, a, -x)
            _add_row!(G, b, x)
        end
        for c in mol.point_charges
            d = SVector{3, T}(c.position) - s
            _add_row!(G, b, (pcm.q[i] * T(c.charge) / sqrt(sum(abs2, d))^3) * d)
        end
    end
    return nothing
end

"""
    solvation_gradient!(G::AbstractMatrix, pcm::CPCM, bs::BasisSet, P::AbstractMatrix, mol::Molecule, ws::PotentialWorkspace) -> E

Add to row `a`, column `k` of the `natom × 3` matrix `G` the derivative of the solvation energy of
[`solvation_fock!`](@ref) with respect to coordinate `k` of atom `a` at the fixed total density matrix
`P`, and return the energy. Every point moves with its atom, and the external point charges of `mol`
stay. With `q` the charges, solved for here, the derivative is `qᵀ dV + qᵀ dA q/(2f)`; no response of the
charges enters. For a hard cavity the set of points is held fixed: the energy jumps where a point is
covered or uncovered, and the gradient does not know it. For a smooth cavity the derivatives of the
switching function are included, and the gradient is that of the energy everywhere.

`mol` is the molecule the cavity was built for, and `ws` a `PotentialWorkspace` of `bs` for the points of
the cavity. The integrals are computed on its workers; the terms of the surface and the nuclei run on
the calling thread. Throws a `DimensionMismatch` for a `G` or `mol` of another number of atoms, and the
errors of [`potential!`](@ref QuantumEngine.Integrals.potential!).
"""
function solvation_gradient!(G::AbstractMatrix, pcm::CPCM{T}, bs::BasisSet{T}, P::AbstractMatrix, mol::Molecule, ws::PotentialWorkspace{T}) where {T}
    cavity = pcm.cavity
    nat = length(cavity.radii)
    size(G) == (nat, 3) && length(mol.atoms) == nat ||
        throw(DimensionMismatch(@msg("solvation: the cavity has $(nat) atoms, the molecule $(length(mol.atoms)), and G is $(size(G, 1))×$(size(G, 2))")))
    isempty(pcm.q) && return zero(T)
    points = cavity.points
    potential!(pcm.work, bs, P, points, ws)
    _solute_potential!(pcm.V, pcm.work, points, mol)
    E = solve_charges!(pcm, pcm.V)
    _nuclear_gradient!(G, pcm, mol)
    _surface_gradient!(G, pcm, mol)
    # The electrons' potential is −v: with the charges −q, the centers and then the points.
    _negate!(pcm.work, pcm.q)
    potential_gradient!(G, bs, P, pcm.work, points, ws)
    field!(pcm.field, bs, P, points, ws)
    for i in eachindex(pcm.q)
        _add_row!(G, cavity.atom[i], pcm.work[i] * _point(pcm.field, i))
    end
    return E
end
