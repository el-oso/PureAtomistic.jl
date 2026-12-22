# Two forms of the second-order change of the XC derivatives at a grid point along three first-order
# densities: `taylor_points!` composes PureXC's derivatives with second-order Taylor numbers
# (PureTaylor) in the three field components, `contract_points!` writes the chain rule out. Both take
# the derivatives of the energy density with respect to its `n` inputs as dense arrays (`v1[i, p]`,
# `v2[i, j, p]`, `v3[i, j, k, p]`) and the changes of the inputs as derivatives in the order
# x, y, z, xx, xy, xz, yy, yz, zz (`y[α, i, p]`), and give the changes of `v1` in that layout.
#
# On an Apple M6 (Julia 1.13, one thread, Float64) a point takes 9, 70 and 473 ns by `taylor_points!` and 3, 49 and
# 271 ns by `contract_points!` for n = 1, 3 and 7 inputs (LDA, closed-shell and spin-polarized meta-GGA), at most 3 % of the time
# `DFT.xc_gradient_field!` takes per point (1.3, 2.4 and 7.9 µs on water in STO-3G). `DFT` uses the Taylor form, whose
# chain rule is that of the arithmetic.
module XCFieldForms

using StrictMode: @strict_policy, @strict_function
using PureTaylor: Taylor

const T10{T} = Taylor{3, 2, 7, T, 10}

@inline _series(a::T, y::Array{T, 3}, i::Int, p::Int) where {T} = T10{T}(
    (a, y[1, i, p], y[2, i, p], y[3, i, p], y[4, i, p] / 2, y[5, i, p], y[6, i, p], y[7, i, p] / 2, y[8, i, p], y[9, i, p] / 2)
)

# `v_i(F) = v_i + Σ_j δ_j (v_ij + ½ Σ_k v_ijk δ_k)`, `δ_j` the change of the input `j`.
function taylor_points!(out::Array{T, 3}, v1::Matrix{T}, v2::Array{T, 3}, v3::Array{T, 4}, y::Array{T, 3}, ::Val{n}) where {T <: AbstractFloat, n}
    for p in axes(y, 3)
        δ = ntuple(i -> _series(zero(T), y, i, p), Val(n))
        for i in 1:n
            s = zero(T10{T})
            for j in 1:n
                t = zero(T10{T})
                for k in 1:n
                    t += δ[k] * v3[i, j, k, p]
                end
                s += δ[j] * (t * T(0.5) + v2[i, j, p])
            end
            for α in 1:9
                f = α == 4 || α == 7 || α == 9 ? T(2) : one(T)
                out[α, i, p] = f * s.c[α + 1]
            end
        end
    end
    return nothing
end

# `v_i^a = Σ_j v_ij y_j^a`, `v_i^ab = Σ_j v_ij y_j^ab + Σ_jk v_ijk y_j^a y_k^b`.
function contract_points!(out::Array{T, 3}, v1::Matrix{T}, v2::Array{T, 3}, v3::Array{T, 4}, y::Array{T, 3}, ::Val{n}) where {T <: AbstractFloat, n}
    for p in axes(y, 3), i in 1:n
        s = ntuple(_ -> zero(T), Val(9))
        for j in 1:n
            t1, t2, t3 = zero(T), zero(T), zero(T)
            for k in 1:n
                c = v3[i, j, k, p]
                t1 += c * y[1, k, p]
                t2 += c * y[2, k, p]
                t3 += c * y[3, k, p]
            end
            v = v2[i, j, p]
            a1, a2, a3 = y[1, j, p], y[2, j, p], y[3, j, p]
            s = s .+ (
                v * a1, v * a2, v * a3,
                v * y[4, j, p] + t1 * a1, v * y[5, j, p] + t1 * a2, v * y[6, j, p] + t1 * a3,
                v * y[7, j, p] + t2 * a2, v * y[8, j, p] + t2 * a3, v * y[9, j, p] + t3 * a3,
            )
        end
        for α in 1:9
            out[α, i, p] = s[α]
        end
    end
    return nothing
end

for T in (Float64, Float32), n in (1, 3, 7), f in (:taylor_points!, :contract_points!)
    @eval @strict_function signatures = [(Array{$T, 3}, Matrix{$T}, Array{$T, 3}, Array{$T, 4}, Array{$T, 3}, Val{$n})] $f
end

@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
