# The second derivatives of the solvation energy at a fixed density, and the first derivatives of the
# solvent's matrix, along the coordinates x = 3(a − 1) + k of the nuclei; the points move with their atoms.
#
# The solvation energy G is the stationary value of L = q·V + qᵀA q/(2f) over the charges. With the residual
# w^x = V^x + A^x q/f of the stationarity condition at fixed charges, the charges change by q^x = −f A⁻¹ w^x and
# G^xy = q·V^xy + qᵀA^xy q/(2f) + w^x·q^y. The solvent's matrix −Σ_i q_i E_i has the derivative
# −Σ_i (q^x_i E_i + q_i E^x_i).

"""
    SolvationDerivatives{T}
    SolvationDerivatives(pcm::CPCM{T}, bs::BasisSet{T}, P::AbstractMatrix, mol::Molecule{Float64}, ws::PotentialWorkspace{T}; nworkers = 1)

The surface charges `q` of `pcm` in the potential of `mol` and the total density matrix `P`, and the negative of their
derivatives along the nuclear coordinates at the fixed `P`, `minus_dq` (`npoints × 3natom`), for [`solvation_hessian!`](@ref) and
[`solvation_fock_derivative!`](@ref). `mol` is the molecule the cavity was built for and `ws` the
[`solvation_workspace`](@ref) of `pcm` and `bs`. The derivatives of the integrals run on `nworkers` threads, which are
kept until `close`. Throws the errors of [`solvation_gradient!`](@ref) and of
[`PotentialDerivativeWorkspace`](@ref QuantumEngine.Integrals.PotentialDerivativeWorkspace).
"""
struct SolvationDerivatives{T <: AbstractFloat}
    pcm::CPCM{T}
    mol::Molecule{Float64, Vector{Atom{Float64}}}
    ws::PotentialWorkspace{T}
    dws::PotentialDerivativeWorkspace{T}
    q::Vector{T}
    minus_dq::Matrix{T}
    relaxation::Matrix{T}           # w^x·q^y
    work::Vector{T}
    dΛ::Vector{SVector{3, T}}       # of one point: the derivatives of the logarithm of its switching function
end

function SolvationDerivatives(
        pcm::CPCM{T}, bs::BasisSet{T}, P::AbstractMatrix, mol::Molecule{Float64, Vector{Atom{Float64}}}, ws::PotentialWorkspace{T}; nworkers::Int = 1
    ) where {T <: AbstractFloat}
    cavity = pcm.cavity
    nat, n = length(cavity.radii), length(pcm.q)
    length(mol.atoms) == nat ||
        throw(DimensionMismatch(@msg("solvation: the cavity has $(nat) atoms, the molecule $(length(mol.atoms))")))
    potential!(pcm.work, bs, P, cavity.points, ws)
    _solute_potential!(pcm.V, pcm.work, cavity.points, mol)
    solve_charges!(pcm, pcm.V)
    dws = PotentialDerivativeWorkspace(bs, cavity.points, cavity.atom, nat; nworkers)
    w = Matrix{T}(undef, n, 3nat)
    try
        potential_derivative!(transpose(w), bs, P, dws)
    catch
        close(dws)
        rethrow()
    end
    for i in eachindex(w)
        w[i] = -w[i]
    end
    _nuclear_derivative!(w, cavity, mol)
    _surface_derivative!(w, pcm, mol)
    dq = copy(w)
    _solve_block!(dq, pcm)
    relaxation = transpose(w) * dq
    for i in eachindex(dq)
        dq[i] = -dq[i]
    end
    return SolvationDerivatives{T}(pcm, mol, ws, dws, copy(pcm.q), dq, relaxation, zeros(T, n), zeros(SVector{3, T}, nat))
end

"""
    close(sd::SolvationDerivatives) -> nothing

Free the threads of `sd`; [`solvation_fock_derivative!`](@ref) still works.
"""
Base.close(sd::SolvationDerivatives) = close(sd.dws)

# `−f A⁻¹ w` into `w`, column by column.
function _solve_block!(w::AbstractMatrix{T}, pcm::CPCM{T}) where {T}
    isempty(w) && return w
    for i in eachindex(w)
        w[i] *= -pcm.f
    end
    if _is_smooth(pcm.cavity)
        potrs!('L', pcm.factor, w)
    else
        sytrs!('L', pcm.factor, pcm.pivots, w)
    end
    return w
end

# Adds `c x[k]` to the derivative of the quantity of point `i` along the axis `k` of atom `a`.
@inline function _add_point!(w::Matrix{T}, i::Int, a::Int, c::T, x::SVector{3, T}) where {T}
    for k in 1:3
        w[i, 3(a - 1) + k] += c * x[k]
    end
    return nothing
end

# Adds the derivative of the potential of the nuclei and point charges at each point. A nucleus keeps its distance to
# the points of its own atom, and the point charges stay.
function _nuclear_derivative!(w::Matrix{T}, cavity::Cavity{T}, mol::Molecule) where {T}
    for i in axes(w, 1)
        b, s = cavity.atom[i], _point(cavity.points, i)
        for (a, atom) in enumerate(mol.atoms)
            (atom.ghost || a == b) && continue
            d = SVector{3, T}(atom.position) - s
            c = T(atom.Z) / sqrt(sum(abs2, d))^3
            _add_point!(w, i, b, c, d)
            _add_point!(w, i, a, -c, d)
        end
        for charge in mol.point_charges
            d = SVector{3, T}(charge.position) - s
            _add_point!(w, i, b, T(charge.charge) / sqrt(sum(abs2, d))^3, d)
        end
    end
    return nothing
end

# Adds `A^x q/f`.
function _surface_derivative!(w::Matrix{T}, pcm::CPCM{T}, mol::Molecule) where {T}
    cavity, q, f = pcm.cavity, pcm.q, pcm.f
    for j in eachindex(q)
        b, s = cavity.atom[j], _point(cavity.points, j)
        for i in (j + 1):length(q)
            a = cavity.atom[i]
            a == b && continue
            g = _pair_derivative(cavity, i, j, _point(cavity.points, i) - s)
            _add_point!(w, i, a, q[j] / f, g)
            _add_point!(w, i, b, -q[j] / f, g)
            _add_point!(w, j, a, q[i] / f, g)
            _add_point!(w, j, b, -q[i] / f, g)
        end
        _is_smooth(cavity) || continue
        c = -_self_interaction(cavity, j) * q[j] / f
        for a in eachindex(cavity.radii)
            (a == b || iszero(cavity.radii[a])) && continue
            g, = _log_factor(cavity, j, a, s - SVector{3, T}(mol.atoms[a].position))
            _add_point!(w, j, b, c, g)
            _add_point!(w, j, a, -c, g)
        end
    end
    return nothing
end

# Of the factor `_outside(ζ, R, |d|)`: the value, the gradient along `d` and the second derivatives, by a series in the
# distance.
function _factor_derivatives(ζ::T, R::T, d::SVector{3, T}) where {T}
    r = sqrt(sum(abs2, d))
    w = _outside(ζ, R, variable(Val(1), Val(2), Val(1), r))
    f1, f2 = coefficient(w, (1,)), 2 * coefficient(w, (2,))
    I3 = one(SMatrix{3, 3, T})
    # Near the center of the sphere, where the factor is flat, `f1/r` is a quotient of rounding errors; its limit is `f2`.
    ζ * r < cbrt(eps(T)) && return value(w), f2 * d, f2 * I3
    u = d / r
    return value(w), f1 * u, (f2 - f1 / r) * (u * u') + (f1 / r) * I3
end

# The gradient and the second derivatives of the logarithm of the factor of the sphere of atom `a` in the switching
# function of point `j`, which is at `d` from the sphere's center.
function _log_factor(cavity::Cavity{T}, j::Int, a::Int, d::SVector{3, T}) where {T}
    f, g, h = _factor_derivatives(cavity.zeta[j], cavity.radii[a], d)
    l = g / f
    return l, h / f - l * l'
end

# Adds `c h` to the block of the axes of atoms `a` and `b`.
@inline function _add_block!(H::AbstractMatrix, a::Int, b::Int, c, h::SMatrix{3, 3})
    o1, o2 = firstindex(H, 1) - 1 + 3(a - 1), firstindex(H, 2) - 1 + 3(b - 1)
    for l in 1:3, k in 1:3
        H[o1 + k, o2 + l] += c * h[k, l]
    end
    return nothing
end

# Adds `c` times the second derivatives of a function of the vector between atoms `a` and `b`, whose matrix is `h`.
function _add_pair!(H::AbstractMatrix, a::Int, b::Int, c, h::SMatrix{3, 3})
    _add_block!(H, a, a, c, h)
    _add_block!(H, b, b, c, h)
    _add_block!(H, a, b, -c, h)
    _add_block!(H, b, a, -c, h)
    return nothing
end

# The second derivatives along `d` of a function of `|d|²`, given as its series in `|d|²`.
_radial_hessian(a::Taylor{1, 2}, d::SVector{3, T}) where {T} =
    8 * coefficient(a, (2,)) * (d * d') + 2 * coefficient(a, (1,)) * one(SMatrix{3, 3, T})

_squared(d::SVector{3}) = variable(Val(1), Val(2), Val(1), sum(abs2, d))

# Adds `Σ_i q_i` times the second derivatives of the potential of the nuclei and point charges at point `i`.
function _nuclear_hessian!(H::AbstractMatrix, cavity::Cavity{T}, q::Vector{T}, mol::Molecule) where {T}
    for i in eachindex(q)
        b, s = cavity.atom[i], _point(cavity.points, i)
        for (a, atom) in enumerate(mol.atoms)
            (atom.ghost || a == b) && continue
            d = SVector{3, T}(atom.position) - s
            _add_pair!(H, a, b, q[i] * T(atom.Z), _radial_hessian(inv(sqrt(_squared(d))), d))
        end
        for charge in mol.point_charges
            d = SVector{3, T}(charge.position) - s
            _add_block!(H, b, b, q[i] * T(charge.charge), _radial_hessian(inv(sqrt(_squared(d))), d))
        end
    end
    return nothing
end

# Adds `qᵀA^xy q/(2f)`. For the smooth cavity `A_jj ∝ 1/F_j = exp(−Λ)`, `Λ` the sum of the `ln f` over the spheres.
function _surface_hessian!(H::AbstractMatrix, sd::SolvationDerivatives{T}) where {T}
    cavity, q, f, mol, dΛ = sd.pcm.cavity, sd.q, sd.pcm.f, sd.mol, sd.dΛ
    for j in eachindex(q)
        b, s = cavity.atom[j], _point(cavity.points, j)
        for i in (j + 1):length(q)
            a = cavity.atom[i]
            a == b && continue
            d = _point(cavity.points, i) - s
            _add_pair!(H, a, b, q[i] * q[j] / f, _radial_hessian(_pair_series(cavity, i, j, _squared(d)), d))
        end
        _is_smooth(cavity) || continue
        c = q[j]^2 * _self_interaction(cavity, j) / (2 * f)
        fill!(dΛ, zero(SVector{3, T}))
        for a in eachindex(cavity.radii)
            (a == b || iszero(cavity.radii[a])) && continue
            g, h = _log_factor(cavity, j, a, s - SVector{3, T}(mol.atoms[a].position))
            dΛ[b] += g
            dΛ[a] -= g
            _add_pair!(H, a, b, -c, h)
        end
        for b2 in eachindex(dΛ), a in eachindex(dΛ)
            (iszero(dΛ[a]) || iszero(dΛ[b2])) && continue
            _add_block!(H, a, b2, c, dΛ[a] * dΛ[b2]')
        end
    end
    return nothing
end

"""
    solvation_hessian!(H::AbstractMatrix, sd::SolvationDerivatives, bs::BasisSet, P::AbstractMatrix) -> H

Add to the `3natom × 3natom` matrix `H` the second derivatives of the solvation energy along the nuclear coordinates
`3(a − 1) + k` at the fixed density matrix `P` of `sd`: the derivative of [`solvation_gradient!`](@ref), the change of the
surface charges included. Every point moves with its atom, and the external point charges stay. For a hard cavity the
set of points is held fixed, as in the gradient. Throws a `DimensionMismatch` for an `H` or `P` of another size.
"""
function solvation_hessian!(H::AbstractMatrix, sd::SolvationDerivatives{T}, bs::BasisSet{T}, P::AbstractMatrix) where {T}
    n = size(sd.relaxation, 1)
    size(H) == (n, n) || throw(DimensionMismatch(@msg("solvation: H is $(size(H, 1))×$(size(H, 2)), the cavity needs $(n)×$(n)")))
    for i in eachindex(sd.q)
        sd.work[i] = -sd.q[i]
    end
    potential_hessian!(H, bs, P, sd.work, sd.dws)
    _nuclear_hessian!(H, sd.pcm.cavity, sd.q, sd.mol)
    _surface_hessian!(H, sd)
    for (i, x) in zip(eachindex(H), sd.relaxation)
        H[i] += x
    end
    return H
end

"""
    solvation_fock_derivative!(F::AbstractArray{<:Any,3}, sd::SolvationDerivatives, bs::BasisSet; coords = 1:3natom) -> F

Add to `F[:, :, j]` the derivative of the solvent's matrix of [`solvation_fock!`](@ref) along the nuclear coordinate
`coords[j]` at the fixed density matrix of `sd`. The basis functions and the points move with their atoms, and the
surface charges follow. Throws a `DimensionMismatch` for an `F` that is not `nao × nao × length(coords)`.
"""
function solvation_fock_derivative!(F::AbstractArray{<:Any, 3}, sd::SolvationDerivatives{T}, bs::BasisSet{T}; coords::UnitRange{Int} = 1:size(sd.minus_dq, 2)) where {T}
    _negate!(sd.work, sd.q)
    potential_fock_derivative!(F, bs, sd.work, sd.dws; coords)
    isempty(sd.q) && return F
    potential_fock!(F, bs, view(sd.minus_dq, :, coords), sd.pcm.cavity.points, sd.ws)
    return F
end
