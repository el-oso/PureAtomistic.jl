# The oracle's mixing schedule and the stabilizer record of a self-consistent field run.

"""
    Stabilizer{T}()

The convergence-stabilizer record of a run: `sign_flips`, the count of consecutive sign changes of
the energy change ΔE, and `last_sign` (−1, 0 or +1), the sign of the last ΔE that counted;
`jumps` and `oscillations`, the trigger counts; `damping` and `shift`, the damping and level shift
the stabilizer adds. Every field starts at zero. [`scf_step!`](@ref) updates `sign_flips` and
`last_sign` by the oracle's rule, which only a ΔE of an iteration after the second (0-based
`iter > 1`) with `|ΔE| > 1e-9` changes: +1 when its sign differs from a nonzero `last_sign`,
otherwise reset to 0, and `last_sign` set to its sign.
"""
mutable struct Stabilizer{T}
    sign_flips::Int
    last_sign::Int
    jumps::Int
    oscillations::Int
    damping::T
    shift::T
end

Stabilizer{T}() where {T} = Stabilizer{T}(0, 0, 0, 0, zero(T), zero(T))

# The smallest |ΔE| (Ha) that updates the sign-flip count, the oracle's constant.
const SIGN_FLIP_MIN_DE = 1.0e-9

# The sign-flip rule of `Stabilizer` for the energy change `dE` of the 0-based iteration `iter`.
function _count_sign_flip!(s::Stabilizer{T}, iter::Int, dE::T) where {T}
    if iter > 1 && abs(dE) > T(SIGN_FLIP_MIN_DE)
        sgn = dE > 0 ? 1 : -1
        s.sign_flips = (s.last_sign != 0 && sgn != s.last_sign) ? s.sign_flips + 1 : 0
        s.last_sign = sgn
    end
    return s
end

"""
    mix!(Fp::Matrix{T}, F::Matrix{T}, H::Matrix{T}, iter::Int, attempted::Bool, used::Bool) -> Fp

The oracle's Fock mixing for the 0-based iteration `iter`, in place: `Fp` holds the previous mixed
Fock matrix on entry and the new one on return. `F` is the Fock matrix of the iteration, or its
DIIS extrapolation when `used`; `attempted` says that DIIS tried to extrapolate this iteration.
Entry by entry, with `F_m = ½F + ½Fp` when the extrapolation was attempted and failed and
`F_m = F` otherwise, the result is `½F_m + ½H` at iteration 0, `F_m` when the extrapolation was
used, `0.7F_m + 0.3Fp` at iterations 1 and 2, and `½F_m + ½Fp` after them. Allocates nothing.

Throws a `DimensionMismatch` when `Fp`, `F` and `H` do not have the same axes.
"""
function mix!(Fp::Matrix{T}, F::Matrix{T}, H::Matrix{T}, iter::Int, attempted::Bool, used::Bool) where {T}
    (axes(Fp) == axes(F) && axes(Fp) == axes(H)) ||
        throw(DimensionMismatch(@msg("scf: mix! needs Fp, F and H of one size, got $(size(Fp, 1)) × $(size(Fp, 2)), $(size(F, 1)) × $(size(F, 2)) and $(size(H, 1)) × $(size(H, 2))")))
    half, a, b = T(0.5), T(0.7), T(0.3)
    failed = attempted & !used
    for k in eachindex(Fp, F, H)
        fk, pk = F[k], Fp[k]
        fm = failed ? half * fk + half * pk : fk
        Fp[k] = iter == 0 ? half * fm + half * H[k] : used ? fm : iter < 3 ? a * fm + b * pk : half * fm + half * pk
    end
    return Fp
end
