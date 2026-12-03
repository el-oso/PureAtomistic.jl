# Hermite expansion coefficients of a Gaussian product, after Helgaker, Jørgensen & Olsen,
# Molecular Electronic-Structure Theory (2000), §9.5 (eqs. 9.5.6–9.5.7).

"""
    hermite_E!(E::AbstractArray{T,3}, la::Int, lb::Int, a::T, b::T, XAB::T,
               E00::T = exp(-a * b / (a + b) * XAB^2)) where {T<:AbstractFloat} -> E

Write the Hermite expansion coefficients of one Cartesian axis into `E`, and return `E`:
`E[i+1, j+1, t+1] = E_t^{ij}` for `0 ≤ i ≤ la`, `0 ≤ j ≤ lb` and `0 ≤ t ≤ i + j`, with every
other entry of `E` set to zero. The coefficients expand the product of two Gaussians with
exponents `a` and `b` centered at `A` and `B`, `XAB = A − B`, in Hermite Gaussians
`Λ_t = ∂^t/∂P^t exp(−p(x − P)²)` with `p = a + b` and `P = (aA + bB)/p`:

    (x − A)^i (x − B)^j exp(−a(x − A)² − b(x − B)²) = Σ_t E_t^{ij} Λ_t(x).

The recursion starts from `E_0^{00} = E00` and runs
`E_t^{i+1,j} = E_{t−1}^{ij}/(2p) − (b/p) XAB E_t^{ij} + (t + 1) E_{t+1}^{ij}` up in `i` at
`j = 0`, then `E_t^{i,j+1} = E_{t−1}^{ij}/(2p) + (a/p) XAB E_t^{ij} + (t + 1) E_{t+1}^{ij}` up in
`j`. Every coefficient is linear in `E00`: the default gives the full coefficients, and
`E00 = one(T)` gives them divided by `exp(−ab/p · XAB²)`.

`E` must be one-based (`Base.require_one_based_indexing`) and at least
`(la + 1) × (lb + 1) × (la + lb + 1)`; a smaller `E` throws a `DimensionMismatch`, and a negative
`la` or `lb` an `ArgumentError`.
"""
function hermite_E!(
        E::AbstractArray{T, 3}, la::Int, lb::Int, a::T, b::T, XAB::T, E00::T = exp(-a * b / (a + b) * XAB^2)
    ) where {T <: AbstractFloat}
    Base.require_one_based_indexing(E)
    (la >= 0 && lb >= 0) ||
        throw(ArgumentError(@msg("integrals: hermite_E! needs la, lb ≥ 0, got $(la) and $(lb)")))
    n1, n2, n3 = size(E)
    (n1 >= la + 1 && n2 >= lb + 1 && n3 >= la + lb + 1) || throw(
        DimensionMismatch(
            @msg("integrals: hermite_E! needs a $(la + 1)×$(lb + 1)×$(la + lb + 1) array, got $(n1)×$(n2)×$(n3)")
        )
    )
    fill!(E, zero(T))
    p = a + b
    h = one(T) / (2p)
    XPA = -(b / p) * XAB
    XPB = (a / p) * XAB
    E[1, 1, 1] = E00
    # Up in i at j = 0: E_t^{i+1,0} from E^{i,0}, for t = 0:i+1.
    for i in 0:(la - 1)
        for t in 0:(i + 1)
            v = XPA * E[i + 1, 1, t + 1]
            t >= 1 && (v += h * E[i + 1, 1, t])
            t + 1 <= i && (v += (t + 1) * E[i + 1, 1, t + 2])
            E[i + 2, 1, t + 1] = v
        end
    end
    # Up in j for each i: E_t^{i,j+1} from E^{i,j}, for t = 0:i+j+1.
    for i in 0:la, j in 0:(lb - 1)
        for t in 0:(i + j + 1)
            v = XPB * E[i + 1, j + 1, t + 1]
            t >= 1 && (v += h * E[i + 1, j + 1, t])
            t + 1 <= i + j && (v += (t + 1) * E[i + 1, j + 1, t + 2])
            E[i + 1, j + 2, t + 1] = v
        end
    end
    return E
end
