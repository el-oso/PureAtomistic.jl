# The AO values, gradients and second derivatives on a batch of points by automatic
# differentiation: `evaluate_ad!` runs the AO on second-order Taylor numbers (PureTaylor) in the
# three offsets of the point. It is the reference of the closed form in `DFT.evaluate_aos!`
# (`derivatives = 2`), which is faster on the batches of a grid. The second derivatives are stored
# in the order xx, xy, xz, yy, yz, zz. Its radial loop `radial_ad!` passes the code-shape check on
# x86-64 (vectorized, no calls); on aarch64 it is scalar with 5 calls. It is the test reference
# only and is not timed again.
module AOHessianForms

using StrictMode: @strict_policy
using PureTaylor: Taylor, variable, value, coefficient, fast_exp
using QuantumEngine.DFT: _component_norm
using QuantumEngine.Basis: ncart, cartesian_component, BasisSet

const T1{T} = Taylor{3, 2, 1, T, 3}
const T2{T} = Taylor{3, 2, 2, T, 3}
const T4{T} = Taylor{3, 2, 4, T, 3}
const T7{T} = Taylor{3, 2, 7, T, 10}

# The argument below which `exp` is taken as zero, inside the domain of the scalar `fast_exp`.
_exp_floor(::Type{Float64}) = -700.0
_exp_floor(::Type{Float32}) = -85.0f0

struct Scratch{T <: AbstractFloat}
    φ::Matrix{T}
    ∇φ::Array{T, 3}
    H::Array{T, 3}
    r2T::Vector{T7{T}}
    RT::Vector{T7{T}}
    px::Vector{T1{T}}
    py::Vector{T2{T}}
    pz::Vector{T4{T}}
end
Scratch{T}(nao, max_batch) where {T} = Scratch{T}(
    zeros(T, nao, max_batch), zeros(T, nao, max_batch, 3), zeros(T, nao, max_batch, 6),
    zeros(T7{T}, max_batch), zeros(T7{T}, max_batch), zeros(T1{T}, 8), zeros(T2{T}, 8), zeros(T4{T}, 8),
)

# The exponent and the contraction coefficient times the primitive normalization of primitive `k`,
# as `DFT.evaluate_aos!` forms them.
function _prim_coef(::Type{T}, sh, k::Int, l::Int) where {T}
    a = T(sh.exponents[k])
    s = sqrt(2a / T(π))
    q = one(T)
    for _ in 1:l
        q *= 4a
    end
    return a, T(sh.coefficients[k]) * (s * sqrt(s) * sqrt(q))
end

# RT[p] = Σ_k c_k exp(-α_k r²) on the Taylor numbers r2T[p] of the first `n` points.
function radial_ad!(sc::Scratch{T}, sh, np::Int, n::Int, l::Int) where {T}
    fill!(sc.RT, zero(T7{T}))
    lo = _exp_floor(T)
    for k in 1:np
        a, c = _prim_coef(T, sh, k, l)
        for p in 1:n
            t = -a * sc.r2T[p]
            e = ifelse(value(t) < lo, zero(T7{T}), fast_exp(t))
            sc.RT[p] += c * e
        end
    end
    return nothing
end

function shell_ad!(sc::Scratch{T}, sh, points, range, off::Int) where {T}
    l = sh.l
    n = length(range)
    for (jp, p) in enumerate(range)
        x = variable(Val(3), Val(2), Val(1), T(points[1, p]) - T(sh.center[1]))
        y = variable(Val(3), Val(2), Val(2), T(points[2, p]) - T(sh.center[2]))
        z = variable(Val(3), Val(2), Val(3), T(points[3, p]) - T(sh.center[3]))
        sc.r2T[jp] = x * x + y * y + z * z
    end
    radial_ad!(sc, sh, length(sh.exponents), n, l)
    for (jp, p) in enumerate(range)
        x = variable(Val(3), Val(2), Val(1), T(points[1, p]) - T(sh.center[1]))
        y = variable(Val(3), Val(2), Val(2), T(points[2, p]) - T(sh.center[2]))
        z = variable(Val(3), Val(2), Val(3), T(points[3, p]) - T(sh.center[3]))
        sc.px[1] = one(T1{T})
        sc.py[1] = one(T2{T})
        sc.pz[1] = one(T4{T})
        for m in 1:l
            sc.px[m + 1] = sc.px[m] * x
            sc.py[m + 1] = sc.py[m] * y
            sc.pz[m + 1] = sc.pz[m] * z
        end
        RT = sc.RT[jp]
        for i in 1:ncart(l)
            lx, ly, lz = cartesian_component(l, i)
            g = _component_norm(T, lx, ly, lz) * (sc.px[lx + 1] * sc.py[ly + 1] * sc.pz[lz + 1]) * RT
            sc.φ[off + i, jp] = value(g)
            sc.∇φ[off + i, jp, 1] = coefficient(g, (1, 0, 0))
            sc.∇φ[off + i, jp, 2] = coefficient(g, (0, 1, 0))
            sc.∇φ[off + i, jp, 3] = coefficient(g, (0, 0, 1))
            sc.H[off + i, jp, 1] = 2 * coefficient(g, (2, 0, 0))
            sc.H[off + i, jp, 2] = coefficient(g, (1, 1, 0))
            sc.H[off + i, jp, 3] = coefficient(g, (1, 0, 1))
            sc.H[off + i, jp, 4] = 2 * coefficient(g, (0, 2, 0))
            sc.H[off + i, jp, 5] = coefficient(g, (0, 1, 1))
            sc.H[off + i, jp, 6] = 2 * coefficient(g, (0, 0, 2))
        end
    end
    return nothing
end

"""
    evaluate_ad!(scratch, bs, points, range, shells) -> scratch

The values, gradients and second derivatives of the AOs of `shells` at `points[:, range]` into
`scratch.φ`, `scratch.∇φ` and `scratch.H`, the rows in shell order as `DFT.evaluate_aos!`.
"""
function evaluate_ad!(sc::Scratch{T}, bs::BasisSet, points::Matrix{T}, range::UnitRange{Int}, shells::Vector{Int}) where {T}
    off = 0
    for s in shells
        sh = bs.shells[s]
        shell_ad!(sc, sh, points, range, off)
        off += ncart(sh.l)
    end
    return sc
end

# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
