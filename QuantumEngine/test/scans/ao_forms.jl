# Alternative loop form of the AO evaluation, timed against `DFT.evaluate_aos!`: the radial sums are
# taken primitive by primitive over all points of the batch into arrays, then each component is
# assembled in a loop over the points. The exponential is the package's vectorizing `_vexp`.
module AOForms

using StrictMode: @strict_policy
using QuantumEngine.DFT: AOBatch, _vexp
using QuantumEngine.Basis: ncart, cartesian_component, BasisSet

struct Scratch{T <: AbstractFloat}
    r2::Vector{T}
    R::Vector{T}
    S::Vector{T}
    pw::Array{T, 3}
end
Scratch{T}(max_batch) where {T} = Scratch{T}(zeros(T, max_batch), zeros(T, max_batch), zeros(T, max_batch), zeros(T, max_batch, 7, 3))

function radial!(sc::Scratch{T}, sh, np::Int, n::Int, l::Int) where {T}
    fill!(sc.R, zero(T))
    fill!(sc.S, zero(T))
    for k in 1:np
        a = T(sh.exponents[k])
        s = sqrt(2a / T(π))
        q = one(T)
        for _ in 1:l
            q *= 4a
        end
        c = T(sh.coefficients[k]) * (s * sqrt(s) * sqrt(q))
        dc = -2a * c
        for p in 1:n
            e = _vexp(-a * sc.r2[p])
            sc.R[p] += c * e
            sc.S[p] += dc * e
        end
    end
    return nothing
end

function shell!(b::AOBatch{T}, sc::Scratch{T}, sh, points, range, off::Int, deriv::Int) where {T}
    l = sh.l
    n = length(range)
    np = length(sh.exponents)
    for (jp, p) in enumerate(range)
        x = T(points[1, p]) - T(sh.center[1])
        y = T(points[2, p]) - T(sh.center[2])
        z = T(points[3, p]) - T(sh.center[3])
        sc.r2[jp] = x * x + y * y + z * z
        sc.pw[jp, 1, 1] = one(T)
        sc.pw[jp, 1, 2] = one(T)
        sc.pw[jp, 1, 3] = one(T)
        for m in 1:(l + 1)
            sc.pw[jp, m + 1, 1] = sc.pw[jp, m, 1] * x
            sc.pw[jp, m + 1, 2] = sc.pw[jp, m, 2] * y
            sc.pw[jp, m + 1, 3] = sc.pw[jp, m, 3] * z
        end
    end
    radial!(sc, sh, np, n, l)
    for i in 1:ncart(l)
        lx, ly, lz = cartesian_component(l, i)
        df = 1
        for m in (lx, ly, lz)
            k = 2m - 1
            while k > 1
                df *= k
                k -= 2
            end
        end
        f = inv(sqrt(T(df)))
        for jp in 1:n
            mono = sc.pw[jp, lx + 1, 1] * sc.pw[jp, ly + 1, 2] * sc.pw[jp, lz + 1, 3]
            b.φ[off + i, jp] = f * mono * sc.R[jp]
            if deriv == 1
                gx = (lx > 0 ? lx * sc.pw[jp, lx, 1] * sc.pw[jp, ly + 1, 2] * sc.pw[jp, lz + 1, 3] * sc.R[jp] : zero(T)) +
                    sc.pw[jp, lx + 2, 1] * sc.pw[jp, ly + 1, 2] * sc.pw[jp, lz + 1, 3] * sc.S[jp]
                gy = (ly > 0 ? ly * sc.pw[jp, lx + 1, 1] * sc.pw[jp, ly, 2] * sc.pw[jp, lz + 1, 3] * sc.R[jp] : zero(T)) +
                    sc.pw[jp, lx + 1, 1] * sc.pw[jp, ly + 2, 2] * sc.pw[jp, lz + 1, 3] * sc.S[jp]
                gz = (lz > 0 ? lz * sc.pw[jp, lx + 1, 1] * sc.pw[jp, ly + 1, 2] * sc.pw[jp, lz, 3] * sc.R[jp] : zero(T)) +
                    sc.pw[jp, lx + 1, 1] * sc.pw[jp, ly + 1, 2] * sc.pw[jp, lz + 2, 3] * sc.S[jp]
                b.∇φ[off + i, jp, 1] = f * gx
                b.∇φ[off + i, jp, 2] = f * gy
                b.∇φ[off + i, jp, 3] = f * gz
            end
        end
    end
    return nothing
end

"""
    evaluate!(batch, scratch, bs, points, range, shells, deriv)

The same block as `DFT.evaluate_aos!`, in the primitive-major form.
"""
function evaluate!(b::AOBatch{T}, sc::Scratch{T}, bs::BasisSet, points::Matrix{T}, range::UnitRange{Int}, shells::Vector{Int}, deriv::Int) where {T}
    off = 0
    for s in shells
        sh = bs.shells[s]
        shell!(b, sc, sh, points, range, off, deriv)
        off += ncart(sh.l)
    end
    b.nφ = off
    b.npts = length(range)
    return b
end

# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
