"""
    OneElectronGradientWorkspace{T,F,B}
    OneElectronGradientWorkspace(bs::BasisSet{T}; boys = boys!, nworkers = 1) -> OneElectronGradientWorkspace{T}

Scratch of [`one_electron_gradient!`](@ref) and [`pulay_gradient!`](@ref) on the basis set `bs`,
which it keeps: a `OneElectronWorkspace` (carrying `boys` and `nworkers`, as for `Integrals`) and
the three `nao × nao` derivative matrices of each of the kinetic, nuclear-attraction and overlap
integrals. The calls that use it must pass density matrices of the same basis set; a threaded
workspace (`nworkers > 1`) serves one call at a time and its workers are stopped by `close`.
"""
struct OneElectronGradientWorkspace{T <: AbstractFloat, F, B <: BasisSet{T}}
    basis::B
    ws::OneElectronWorkspace{T, F}
    dT::NTuple{3, Matrix{T}}
    dV::NTuple{3, Matrix{T}}
    dS::NTuple{3, Matrix{T}}
end

function OneElectronGradientWorkspace(bs::BasisSet{T}; boys::F = Integrals.boys!, nworkers::Integer = 1) where {T <: AbstractFloat, F}
    ws = OneElectronWorkspace(bs; boys, nworkers = Int(nworkers))
    n = bs.nao
    mats() = ntuple(_ -> zeros(T, n, n), 3)
    return OneElectronGradientWorkspace{T, typeof(boys), typeof(bs)}(bs, ws, mats(), mats(), mats())
end

Base.close(gw::OneElectronGradientWorkspace) = (close(gw.ws); nothing)

# `Σ_μν P_μν X_μν` of the symmetric matrices `P` and `X` from the entries on and below the
# diagonal, `Σ_μ P_μμ X_μμ + 2 Σ_{μ>ν} P_μν X_μν`; `P` may have any axes.
function _lower_dot(P::AbstractMatrix, X::Matrix{T}) where {T}
    r0 = firstindex(P, 1) - 1
    c0 = firstindex(P, 2) - 1
    s = zero(T)
    for ν in axes(X, 2)
        s += T(P[r0 + ν, c0 + ν]) * X[ν, ν]
        t = zero(T)
        for μ in (ν + 1):size(X, 1)
            t += T(P[r0 + μ, c0 + ν]) * X[μ, ν]
        end
        s += 2t
    end
    return s
end

# Throws unless `G` has 1-based axes, 3 columns and `natoms` rows (`exact`) or at least as many rows as
# the highest atom a shell sits on, and `D` is `nao × nao`.
function _check_contraction(G::AbstractMatrix, natoms::Int, exact::Bool, D::AbstractMatrix, gw::OneElectronGradientWorkspace, name::String)
    Base.require_one_based_indexing(G)
    top = 0
    for s in gw.basis.shells
        top = max(top, s.atom)
    end
    need = exact ? natoms : top
    top <= natoms ||
        throw(DimensionMismatch(@msg("gradients: the basis set has functions on atom $(top), above the $(natoms) atoms given")))
    (size(G, 2) == 3 && (exact ? size(G, 1) == need : size(G, 1) >= need)) ||
        throw(DimensionMismatch(@msg("gradients: G must be $(need) × 3 for $(need) atoms, got $(size(G, 1)) × $(size(G, 2))")))
    n = gw.basis.nao
    size(D) == (n, n) ||
        throw(DimensionMismatch(@msg("gradients: $(name) must be $(n) × $(n) for the workspace's basis set, got $(size(D, 1)) × $(size(D, 2))")))
    return nothing
end

"""
    one_electron_gradient!(G::AbstractMatrix{T}, gw::OneElectronGradientWorkspace{T}, P::AbstractMatrix,
                           mol::Molecule) -> G

Add to `G` the gradient of `Σ_μν P_μν (T + V)_μν` at the fixed density matrix `P`: row `a`, column
`k` receives `Σ P ⋅ ∂(T + V)/∂R_{a,k}`, the dependences being the basis-function centers and the
nuclei of `mol` (the nuclear-attraction operator of every nucleus and point charge, the point
charges themselves staying fixed). `G` is `natom × 3` with 1-based axes, `P` is `nao × nao` of any
axes and symmetric (the contraction reads its lower triangle and doubles the off-diagonal terms),
and `gw` holds the basis set of `mol`. Per atom one call each of `kinetic_gradient!` and
`nuclear_attraction_gradient!`, then the contraction. Without point charges the rows of `G` sum to
zero (translational invariance).

Throws a `DimensionMismatch` unless `G` and `P` have the sizes above and `mol` has an atom for every
atom the basis set has functions on, and an `ArgumentError` for a `G` with other than 1-based axes.
"""
function one_electron_gradient!(
        G::AbstractMatrix{T}, gw::OneElectronGradientWorkspace{T}, P::AbstractMatrix, mol::Molecule
    ) where {T <: AbstractFloat}
    na = length(mol.atoms)
    _check_contraction(G, na, true, P, gw, "P")
    for a in 1:na
        kinetic_gradient!(gw.dT, gw.basis, a, gw.ws)
        nuclear_attraction_gradient!(gw.dV, gw.basis, mol, a, gw.ws)
        for k in 1:3
            G[a, k] += _lower_dot(P, gw.dT[k]) + _lower_dot(P, gw.dV[k])
        end
    end
    return G
end

"""
    pulay_gradient!(G::AbstractMatrix{T}, gw::OneElectronGradientWorkspace{T}, W::AbstractMatrix) -> G

Subtract from `G` the overlap term of the gradient at the energy-weighted density `W` (see
[`energy_weighted_density!`](@ref)): row `a`, column `k` receives `−Σ W ⋅ ∂S/∂R_{a,k}`. `G` is
`natom × 3` with 1-based axes (a row of an atom without basis functions receives zero), and `W` is
`nao × nao` of any axes and symmetric, read as for [`one_electron_gradient!`](@ref).

Throws a `DimensionMismatch` unless `G` has 3 columns and a row for every atom the basis set has
functions on, and `W` is `nao × nao`, and an `ArgumentError` for a `G` with other than 1-based axes.
"""
function pulay_gradient!(G::AbstractMatrix{T}, gw::OneElectronGradientWorkspace{T}, W::AbstractMatrix) where {T <: AbstractFloat}
    _check_contraction(G, size(G, 1), false, W, gw, "W")
    for a in axes(G, 1)
        overlap_gradient!(gw.dS, gw.basis, a, gw.ws)
        for k in 1:3
            G[a, k] -= _lower_dot(W, gw.dS[k])
        end
    end
    return G
end
