# Atomic orbital values and their first and second derivatives on a batch of grid points.

# The largest angular momentum of the Cartesian component table of `Basis`.
const AO_LMAX = 5
# Components of the largest shell.
const AO_MAX_COMPONENTS = (AO_LMAX + 1) * (AO_LMAX + 2) ÷ 2

"""
    AOBatch{T}(nao, max_batch; derivatives = 1, max_primitives = 32)

The buffers of the AOs on one batch of at most `max_batch` points of a basis of `nao` functions:
`φ` (`nao × max_batch`); for `derivatives ≥ 1`, `∇φ` (`nao × max_batch × 3`, the Cartesian
component last, so each component is a strided matrix); for `derivatives = 2`, `∇∇φ`
(`nao × max_batch × 6`, the second derivatives xx, xy, xz, yy, yz, zz last); the AO indices `idx` of
the rows in use, the sizes `nφ` and `npts` of the block in use and the number `point_index` of each of
its grid points, which errors name, set by [`evaluate_aos!`](@ref); and the buffers of [`density!`](@ref): the gathered
density matrix, the product with the AOs, and the densities of the block (restricted: vectors `ρ`,
`σ`, `τ` and the gradient `gρ`; polarized: the matrices `ρs`, `σs`, `τs` of PureXC's layout and
`gρs`). `max_primitives` bounds the contraction length of the shells it evaluates. `derivatives` is
0 (values), 1 (values and gradients) or 2 (values, gradients and second derivatives).
"""
mutable struct AOBatch{T <: AbstractFloat}
    φ::Matrix{T}
    ∇φ::Array{T, 3}
    ∇∇φ::Array{T, 3}
    idx::Vector{Int}
    nφ::Int
    npts::Int
    derivatives::Int
    alpha::Vector{T}
    coef::Vector{T}
    dcoef::Vector{T}
    ddcoef::Vector{T}
    comp::Vector{T}
    lxyz::Matrix{Int}
    pw::Matrix{T}
    r2::Vector{T}
    R::Vector{T}
    S::Vector{T}
    U::Vector{T}
    point_index::Vector{Int}
    P::Matrix{T}
    X::Matrix{T}
    ρ::Vector{T}
    σ::Vector{T}
    τ::Vector{T}
    gρ::Matrix{T}
    ρs::Matrix{T}
    σs::Matrix{T}
    τs::Matrix{T}
    gρs::Array{T, 3}
    function AOBatch{T}(nao, max_batch; derivatives = 1, max_primitives = 32) where {T}
        nao >= 0 || throw(ArgumentError(@msg("dft: nao must be ≥ 0, got $nao")))
        max_batch >= 1 || throw(ArgumentError(@msg("dft: max_batch must be at least 1, got $max_batch")))
        max_primitives >= 1 || throw(ArgumentError(@msg("dft: max_primitives must be at least 1, got $max_primitives")))
        derivatives in (0, 1, 2) ||
            throw(ArgumentError(@msg("dft: derivatives must be 0, 1 or 2, got $derivatives")))
        np = Int(max_primitives)
        grad = derivatives >= 1
        hess = derivatives == 2
        return new{T}(
            zeros(T, nao, max_batch), zeros(T, grad ? nao : 0, grad ? max_batch : 0, grad ? 3 : 0),
            zeros(T, hess ? nao : 0, hess ? max_batch : 0, hess ? 6 : 0), zeros(Int, nao),
            0, 0, Int(derivatives), zeros(T, np), zeros(T, np), zeros(T, np), zeros(T, hess ? np : 0), zeros(T, AO_MAX_COMPONENTS),
            zeros(Int, 3, AO_MAX_COMPONENTS), zeros(T, AO_LMAX + 3, 3),
            zeros(T, max_batch), zeros(T, max_batch), zeros(T, max_batch), zeros(T, hess ? max_batch : 0),
            zeros(Int, max_batch), zeros(T, nao, nao), zeros(T, nao, max_batch), zeros(T, max_batch), zeros(T, max_batch), zeros(T, max_batch),
            zeros(T, 3, max_batch), zeros(T, 2, max_batch), zeros(T, 3, max_batch), zeros(T, 2, max_batch), zeros(T, 3, 2, max_batch)
        )
    end
end

"""
    ao_values(batch) -> SubArray

The `nφ × npts` block of `batch.φ` in use.
"""
ao_values(b::AOBatch) = view(b.φ, 1:b.nφ, 1:b.npts)

"""
    ao_gradient(batch, c) -> SubArray

The `nφ × npts` block of the derivative of the AOs with respect to coordinate `c` (1, 2 or 3).
"""
ao_gradient(b::AOBatch, c::Integer) = view(b.∇φ, 1:b.nφ, 1:b.npts, c)

"""
    ao_hessian(batch, k) -> SubArray

The `nφ × npts` block of the second derivative of the AOs of component `k`: 1 to 6 for xx, xy, xz,
yy, yz, zz.
"""
ao_hessian(b::AOBatch, k::Integer) = view(b.∇∇φ, 1:b.nφ, 1:b.npts, k)

# exp(x) for x ≤ 0 as arithmetic that vectorizes: x = n ln2 + r with |r| ≤ ln2/2 (ln2 split in
# two parts so n·ln2_hi is exact), a Taylor polynomial of exp(r), and 2^n built in the exponent
# bits. The result is within 1 eps of the exact value (tested; measured 0.65 eps); it is 0 below the argument where
# exp underflows, where the correctly rounded value is subnormal or 0.
@inline function _vexp(x::Float64)
    xc = max(x, -700.0)
    n = round(xc * 1.4426950408889634)
    r = muladd(n, -0.6931471803691238, xc)
    r = muladd(n, -1.9082149292705877e-10, r)
    p = 1.6059043836821613e-10
    p = muladd(p, r, 2.08767569878681e-9)
    p = muladd(p, r, 2.505210838544172e-8)
    p = muladd(p, r, 2.755731922398589e-7)
    p = muladd(p, r, 2.7557319223985893e-6)
    p = muladd(p, r, 2.48015873015873e-5)
    p = muladd(p, r, 1.984126984126984e-4)
    p = muladd(p, r, 1.388888888888889e-3)
    p = muladd(p, r, 8.333333333333333e-3)
    p = muladd(p, r, 4.1666666666666664e-2)
    p = muladd(p, r, 1.6666666666666666e-1)
    p = muladd(p, r, 0.5)
    p = muladd(p, r, 1.0)
    p = muladd(p, r, 1.0)
    y = p * reinterpret(Float64, (unsafe_trunc(Int64, n) + 1023) << 52)
    return ifelse(x < -700.0, 0.0, y)
end

@inline function _vexp(x::Float32)
    xc = max(x, -87.0f0)
    n = round(xc * 1.442695f0)
    r = muladd(n, -0.693145751953125f0, xc)
    r = muladd(n, -1.4286068203094173f-6, r)
    p = 1.984127f-4
    p = muladd(p, r, 1.3888889f-3)
    p = muladd(p, r, 8.333334f-3)
    p = muladd(p, r, 4.1666668f-2)
    p = muladd(p, r, 1.6666667f-1)
    p = muladd(p, r, 0.5f0)
    p = muladd(p, r, 1.0f0)
    p = muladd(p, r, 1.0f0)
    y = p * reinterpret(Float32, (unsafe_trunc(Int32, n) + Int32(127)) << 23)
    return ifelse(x < -87.0f0, 0.0f0, y)
end

# Other float types use `exp`.
@inline _vexp(x) = exp(x)

# `R[p] = Σ_k coef[k] exp(-alpha[k] r2[p])` and `S[p] = Σ_k dcoef[k] exp(-alpha[k] r2[p])` for the
# first `n` points: the primitives in the outer loop, so each inner loop over the points is
# arithmetic only and vectorizes.
function _ao_radial!(
        R::Vector{T}, S::Vector{T}, r2::Vector{T}, alpha::Vector{T}, coef::Vector{T}, dcoef::Vector{T},
        np::Int, n::Int
    ) where {T}
    fill!(R, zero(T))
    fill!(S, zero(T))
    for k in 1:np
        a = alpha[k]
        c = coef[k]
        dc = dcoef[k]
        for p in 1:n
            e = _vexp(-a * r2[p])
            R[p] += c * e
            S[p] += dc * e
        end
    end
    return nothing
end

# The factor `1/sqrt((2lx-1)!!(2ly-1)!!(2lz-1)!!)` of a component's normalization.
function _component_norm(::Type{T}, lx::Int, ly::Int, lz::Int) where {T}
    d = 1
    for m in (lx, ly, lz)
        n = 2m - 1
        while n > 1
            d *= n
            n -= 2
        end
    end
    return inv(sqrt(T(d)))
end

# `R[p]`, `S[p]` as `_ao_radial!` forms them and `U[p] = Σ_k ddcoef[k] exp(-alpha[k] r2[p])`.
function _ao_radial2!(
        R::Vector{T}, S::Vector{T}, U::Vector{T}, r2::Vector{T}, alpha::Vector{T}, coef::Vector{T},
        dcoef::Vector{T}, ddcoef::Vector{T}, np::Int, n::Int
    ) where {T}
    fill!(R, zero(T))
    fill!(S, zero(T))
    fill!(U, zero(T))
    for k in 1:np
        a = alpha[k]
        c = coef[k]
        dc = dcoef[k]
        ddc = ddcoef[k]
        for p in 1:n
            e = _vexp(-a * r2[p])
            R[p] += c * e
            S[p] += dc * e
            U[p] += ddc * e
        end
    end
    return nothing
end

# The primitive coefficients and components of shell `sh` and the squared distances of the points
# `range` from its center, into the scratch of the batch.
@inline function _shell_setup!(b::AOBatch{T}, sh, points, range) where {T}
    l = sh.l
    np = length(sh.exponents)
    for k in 1:np
        a = T(sh.exponents[k])
        s = sqrt(2a / T(π))
        q = one(T)
        for _ in 1:l
            q *= 4a
        end
        b.alpha[k] = a
        b.coef[k] = T(sh.coefficients[k]) * (s * sqrt(s) * sqrt(q))
        b.dcoef[k] = -2a * b.coef[k]
    end
    for i in 1:ncart(l)
        lx, ly, lz = cartesian_component(l, i)
        b.lxyz[1, i] = lx
        b.lxyz[2, i] = ly
        b.lxyz[3, i] = lz
        b.comp[i] = _component_norm(T, lx, ly, lz)
    end
    cx = T(sh.center[1])
    cy = T(sh.center[2])
    cz = T(sh.center[3])
    for (jp, p) in enumerate(range)
        x = T(points[1, p]) - cx
        y = T(points[2, p]) - cy
        z = T(points[3, p]) - cz
        b.r2[jp] = x * x + y * y + z * z
    end
    return nothing
end

# The shell `sh` into rows `off+1:off+ncart` of the batch over the points `range`.
function _evaluate_shell!(b::AOBatch{T}, sh, points, range, off::Int, deriv::Int) where {T}
    l = sh.l
    n = ncart(l)
    np = length(sh.exponents)
    _shell_setup!(b, sh, points, range)
    cx = T(sh.center[1])
    cy = T(sh.center[2])
    cz = T(sh.center[3])
    _ao_radial!(b.R, b.S, b.r2, b.alpha, b.coef, b.dcoef, np, length(range))
    for (jp, p) in enumerate(range)
        x = T(points[1, p]) - cx
        y = T(points[2, p]) - cy
        z = T(points[3, p]) - cz
        R = b.R[jp]
        S = b.S[jp]
        b.pw[1, 1] = one(T)
        b.pw[1, 2] = one(T)
        b.pw[1, 3] = one(T)
        for m in 1:(l + 1)
            b.pw[m + 1, 1] = b.pw[m, 1] * x
            b.pw[m + 1, 2] = b.pw[m, 2] * y
            b.pw[m + 1, 3] = b.pw[m, 3] * z
        end
        for i in 1:n
            lx = b.lxyz[1, i]
            ly = b.lxyz[2, i]
            lz = b.lxyz[3, i]
            f = b.comp[i]
            mono = b.pw[lx + 1, 1] * b.pw[ly + 1, 2] * b.pw[lz + 1, 3]
            b.φ[off + i, jp] = f * mono * R
            if deriv == 1
                # d/dx [x^lx y^ly z^lz R(r)] = lx x^(lx-1) y^ly z^lz R + x^(lx+1) y^ly z^lz S, S = R'(r)/r.
                gx = (lx > 0 ? lx * b.pw[lx, 1] * b.pw[ly + 1, 2] * b.pw[lz + 1, 3] * R : zero(T)) +
                    b.pw[lx + 2, 1] * b.pw[ly + 1, 2] * b.pw[lz + 1, 3] * S
                gy = (ly > 0 ? ly * b.pw[lx + 1, 1] * b.pw[ly, 2] * b.pw[lz + 1, 3] * R : zero(T)) +
                    b.pw[lx + 1, 1] * b.pw[ly + 2, 2] * b.pw[lz + 1, 3] * S
                gz = (lz > 0 ? lz * b.pw[lx + 1, 1] * b.pw[ly + 1, 2] * b.pw[lz, 3] * R : zero(T)) +
                    b.pw[lx + 1, 1] * b.pw[ly + 1, 2] * b.pw[lz + 2, 3] * S
                b.∇φ[off + i, jp, 1] = f * gx
                b.∇φ[off + i, jp, 2] = f * gy
                b.∇φ[off + i, jp, 3] = f * gz
            end
        end
    end
    return nothing
end

# The shell `sh` with its second derivatives: the values and gradients by the arithmetic of
# `_evaluate_shell!`, so they are identical to its results, and, with `U = Σ_k 4α_k² c_k exp(-α_k r²)`
# and P = x^lx y^ly z^lz,
#     ∂²(P R)/∂x² = ∂²P/∂x² R + (2lx + 1) P S + x² P U,
#     ∂²(P R)/∂x∂y = ∂²P/∂x∂y R + (y ∂P/∂x + x ∂P/∂y) S + x y P U.
function _evaluate_shell_hessian!(b::AOBatch{T}, sh, points, range, off::Int) where {T}
    l = sh.l
    n = ncart(l)
    np = length(sh.exponents)
    _shell_setup!(b, sh, points, range)
    for k in 1:np
        b.ddcoef[k] = -2 * b.alpha[k] * b.dcoef[k]
    end
    cx = T(sh.center[1])
    cy = T(sh.center[2])
    cz = T(sh.center[3])
    _ao_radial2!(b.R, b.S, b.U, b.r2, b.alpha, b.coef, b.dcoef, b.ddcoef, np, length(range))
    pw = b.pw
    for (jp, p) in enumerate(range)
        x = T(points[1, p]) - cx
        y = T(points[2, p]) - cy
        z = T(points[3, p]) - cz
        R = b.R[jp]
        S = b.S[jp]
        U = b.U[jp]
        pw[1, 1] = one(T)
        pw[1, 2] = one(T)
        pw[1, 3] = one(T)
        for m in 1:(l + 2)
            pw[m + 1, 1] = pw[m, 1] * x
            pw[m + 1, 2] = pw[m, 2] * y
            pw[m + 1, 3] = pw[m, 3] * z
        end
        for i in 1:n
            lx = b.lxyz[1, i]
            ly = b.lxyz[2, i]
            lz = b.lxyz[3, i]
            f = b.comp[i]
            X0, Y0, Z0 = pw[lx + 1, 1], pw[ly + 1, 2], pw[lz + 1, 3]
            X1, Y1, Z1 = pw[lx + 2, 1], pw[ly + 2, 2], pw[lz + 2, 3]
            mono = X0 * Y0 * Z0
            b.φ[off + i, jp] = f * mono * R
            gx = (lx > 0 ? lx * pw[lx, 1] * Y0 * Z0 * R : zero(T)) + X1 * Y0 * Z0 * S
            gy = (ly > 0 ? ly * X0 * pw[ly, 2] * Z0 * R : zero(T)) + X0 * Y1 * Z0 * S
            gz = (lz > 0 ? lz * X0 * Y0 * pw[lz, 3] * R : zero(T)) + X0 * Y0 * Z1 * S
            b.∇φ[off + i, jp, 1] = f * gx
            b.∇φ[off + i, jp, 2] = f * gy
            b.∇φ[off + i, jp, 3] = f * gz
            # dX = ∂(x^lx)/∂x and ddX = ∂²(x^lx)/∂x², likewise for y and z.
            dX = lx > 0 ? lx * pw[lx, 1] : zero(T)
            dY = ly > 0 ? ly * pw[ly, 2] : zero(T)
            dZ = lz > 0 ? lz * pw[lz, 3] : zero(T)
            ddX = lx > 1 ? lx * (lx - 1) * pw[lx - 1, 1] : zero(T)
            ddY = ly > 1 ? ly * (ly - 1) * pw[ly - 1, 2] : zero(T)
            ddZ = lz > 1 ? lz * (lz - 1) * pw[lz - 1, 3] : zero(T)
            b.∇∇φ[off + i, jp, 1] = f * (ddX * Y0 * Z0 * R + (2lx + 1) * mono * S + pw[lx + 3, 1] * Y0 * Z0 * U)
            b.∇∇φ[off + i, jp, 2] = f * (dX * dY * Z0 * R + (dX * Y1 + X1 * dY) * Z0 * S + X1 * Y1 * Z0 * U)
            b.∇∇φ[off + i, jp, 3] = f * (dX * Y0 * dZ * R + (dX * Z1 + X1 * dZ) * Y0 * S + X1 * Y0 * Z1 * U)
            b.∇∇φ[off + i, jp, 4] = f * (X0 * ddY * Z0 * R + (2ly + 1) * mono * S + X0 * pw[ly + 3, 2] * Z0 * U)
            b.∇∇φ[off + i, jp, 5] = f * (X0 * dY * dZ * R + (dY * Z1 + Y1 * dZ) * X0 * S + X0 * Y1 * Z1 * U)
            b.∇∇φ[off + i, jp, 6] = f * (X0 * Y0 * ddZ * R + (2lz + 1) * mono * S + X0 * Y0 * pw[lz + 3, 3] * U)
        end
    end
    return nothing
end

"""
    evaluate_aos!(batch, bs, points, range, shells; derivatives = batch.derivatives) -> batch

Fill `batch` with the values (for `derivatives ≥ 1` also the gradients, and for `derivatives = 2`
the second derivatives) of the AOs of the shells
`shells` (indices into `bs.shells`, the rows in that order, each shell's components in the Cartesian
order of `Basis`) at the points `points[:, range]`, each AO normalized as the integrals are:
`Σ_k c_k N(α_k, lx, ly, lz) x^lx y^ly z^lz exp(-α_k r²)`. Row `i` of the block in use is the AO
`batch.idx[i]` of `bs`, and column `j` the point `range[j]`; `batch.nφ` and `batch.npts` are the
sizes. The values and gradients do not depend on `derivatives`. Allocation-free. Throws an
`ArgumentError` for `derivatives` outside 0 to 2 or above the batch's, a shell index outside the
basis, a shell with more primitives than `max_primitives` or an `l` above 5, and a
`DimensionMismatch` for points without 3 rows indexed from 1, a range outside the points, or a
block larger than the batch.

The second derivatives are in closed form: the radial factor and its first two derivatives in `r²`
summed once per primitive over the points, times the derivatives of the Cartesian monomial.
The same AO evaluated on second-order Taylor numbers (PureTaylor), the reference of the tests,
takes 1.2 to 1.5 times as long per batch on the level-1 grids of water and benzene in 6-31G and of
water in 6-31G*.
"""
function evaluate_aos!(
        b::AOBatch{T}, bs::BasisSet, points::AbstractMatrix, range::AbstractUnitRange{<:Integer},
        shells::AbstractVector{<:Integer}; derivatives::Integer = b.derivatives
    ) where {T}
    axes(points, 1) == Base.OneTo(3) ||
        throw(DimensionMismatch(@msg("dft: points must have 3 rows indexed from 1, but its first axis is $(string(axes(points, 1)))")))
    (isempty(range) || (first(range) in axes(points, 2) && last(range) in axes(points, 2))) ||
        throw(DimensionMismatch(@msg("dft: the point range $(first(range)):$(last(range)) is outside the points $(string(axes(points, 2)))")))
    length(range) <= size(b.φ, 2) ||
        throw(DimensionMismatch(@msg("dft: the batch holds $(size(b.φ, 2)) points but the range has $(length(range))")))
    0 <= derivatives <= 2 || throw(ArgumentError(@msg("dft: derivatives must be 0, 1 or 2, got $derivatives")))
    derivatives <= b.derivatives ||
        throw(ArgumentError(@msg("dft: derivatives = $derivatives needs a batch built with derivatives ≥ $derivatives; this one has $(b.derivatives)")))
    nshell = length(bs.shells)
    off = 0
    for s in shells
        1 <= s <= nshell || throw(ArgumentError(@msg("dft: shell $s is outside the basis of $nshell shells")))
        sh = bs.shells[s]
        sh.l <= AO_LMAX || throw(ArgumentError(@msg("dft: shell $s has l = $(sh.l); the AO evaluation supports l ≤ $AO_LMAX")))
        length(sh.exponents) <= length(b.alpha) ||
            throw(ArgumentError(@msg("dft: shell $s has $(length(sh.exponents)) primitives but the batch allows $(length(b.alpha))")))
        n = ncart(sh.l)
        off + n <= size(b.φ, 1) ||
            throw(DimensionMismatch(@msg("dft: the shells hold more than the $(size(b.φ, 1)) AOs of the batch")))
        if derivatives == 2
            _evaluate_shell_hessian!(b, sh, points, range, off)
        else
            _evaluate_shell!(b, sh, points, range, off, Int(derivatives))
        end
        for i in 1:n
            b.idx[off + i] = sh.ao_offset + i
        end
        off += n
    end
    b.nφ = off
    b.npts = length(range)
    for (j, p) in enumerate(range)
        b.point_index[j] = p
    end
    return b
end
