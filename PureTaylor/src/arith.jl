import Base: +, -, *, /, ^, inv, literal_pow, zero, one, isfinite, isnan

# The unrolled body of `_addsub`.
function _addsub_unrolled_body(N, K, M1, M2, sgn)
    M = M1 | M2
    pos1 = Dict(α => j for (j, α) in enumerate(stored_indices(Val(N), Val(K), Val(M1))))
    pos2 = Dict(α => j for (j, α) in enumerate(stored_indices(Val(N), Val(K), Val(M2))))
    terms = map(stored_indices(Val(N), Val(K), Val(M))) do α
        in1, in2 = haskey(pos1, α), haskey(pos2, α)
        x = in1 ? :(a.c[$(pos1[α])]) : nothing
        y = in2 ? :(b.c[$(pos2[α])]) : nothing
        x === nothing && y === nothing ? :(zero(T)) :
            x === nothing ? (sgn == 1 ? y : :(-$y)) : y === nothing ? x : Expr(:call, sgn == 1 ? :+ : :-, x, y)
    end
    L = length(terms)
    return quote
        $(Expr(:meta, :inline))
        Taylor{N, K, $M, T, $L}($(Expr(:tuple, terms...)))
    end
end

# Coefficient-wise sum or difference over the union mask. The generated body is marked inline so
# the coefficient tuples stay in registers; above `_UNROLL_MAX` coefficients it is `_addsub_loop`.
@generated function _addsub(a::Taylor{N, K, M1, T, L1}, b::Taylor{N, K, M2, T, L2}, ::Val{sgn}) where {N, K, M1, M2, T, L1, L2, sgn}
    _use_loop(length(stored_indices(Val(N), Val(K), Val(M1 | M2))), T) && return :(_addsub_loop(a, b, Val($sgn)))
    return _addsub_unrolled_body(N, K, M1, M2, sgn)
end

# The unrolled form at any size; the tests compare it with the loop form.
@generated _addsub_unrolled(a::Taylor{N, K, M1, T, L1}, b::Taylor{N, K, M2, T, L2}, ::Val{sgn}) where {N, K, M1, M2, T, L1, L2, sgn} =
    _addsub_unrolled_body(N, K, M1, M2, sgn)

# Positions in `a` and `b` (0 where not stored) of each multi-index of the union mask.
@generated function _addsub_table(::Val{N}, ::Val{K}, ::Val{M1}, ::Val{M2}) where {N, K, M1, M2}
    pos1 = Dict(α => j for (j, α) in enumerate(stored_indices(Val(N), Val(K), Val(M1))))
    pos2 = Dict(α => j for (j, α) in enumerate(stored_indices(Val(N), Val(K), Val(M2))))
    idx = stored_indices(Val(N), Val(K), Val(M1 | M2))
    return (_int32_tuple(get(pos1, α, 0) for α in idx), _int32_tuple(get(pos2, α, 0) for α in idx))
end

# `_addsub` by a loop: entry by entry when both masks are the same, otherwise over `_addsub_table`.
# Inlined for an `isbits` coefficient type, so that the sum is written once into the caller's result
# rather than copied out of a function: a sum of two 3003-coefficient series takes 0.87 µs inlined
# and 1.14 µs not (Apple M6). For other types, such as `BigFloat`, the copy is of references, and
# the sum is not inlined: inlined, the BigFloat comparisons of PureXC's `blyp_sweep_tests.jl` peak
# at 5.5 GB instead of 4.7 GB.
@inline _addsub_loop(a::Taylor{N, K, M1, T}, b::Taylor{N, K, M2, T}, v::Val) where {N, K, M1, M2, T} =
    isbitstype(T) ? _addsub_loop_body(a, b, v) : _addsub_loop_outlined(a, b, v)

@noinline _addsub_loop_outlined(a, b, v) = _addsub_loop_body(a, b, v)

@inline function _addsub_loop_body(a::Taylor{N, K, M1, T}, b::Taylor{N, K, M2, T}, ::Val{sgn}) where {N, K, M1, M2, T, sgn}
    c = _with_scratch(T, Val(_nstored(Val(K), Val(M1 | M2))), Val(:tuple), a.c, b.c, ()) do s, x, y, _
        if M1 == M2
            for j in eachindex(x, y)
                _store!(s, j, sgn == 1 ? x[j] + y[j] : x[j] - y[j])
            end
        else
            pos1, pos2 = _addsub_table(Val(N), Val(K), Val(M1), Val(M2))
            for j in eachindex(pos1, pos2)
                _store!(s, j, _addsub_coefficient(x, y, Int(pos1[j]), Int(pos2[j]), Val(sgn), T))
            end
        end
    end
    return Taylor{N, K, M1 | M2, T, length(c)}(c)
end

# One coefficient of `_addsub_loop`, from the positions `i` in `x` and `k` in `y` (0 where not stored).
@inline function _addsub_coefficient(x, y, i::Int, k::Int, ::Val{sgn}, ::Type{T}) where {sgn, T}
    iszero(i) && iszero(k) && return zero(T)
    iszero(i) && return sgn == 1 ? y[k] : -y[k]
    iszero(k) && return x[i]
    return sgn == 1 ? x[i] + y[k] : x[i] - y[k]
end

+(a::Taylor, b::Taylor) = _addsub(a, b, Val(1))
-(a::Taylor, b::Taylor) = _addsub(a, b, Val(-1))
-(a::Taylor{N, K, M, T, L}) where {N, K, M, T, L} = Taylor{N, K, M, T, L}(ntuple(i -> -a.c[i], Val(L)))

# Scalar sums change only the value. The tuples are built with `ntuple(f, Val(L))`: `map` over a
# tuple longer than 32 allocates, and AllocCheck cannot prove that splatting one does not.
function +(a::Taylor{N, K, M, T, L}, r::Real) where {N, K, M, T, L}
    s = convert(T, r)
    return Taylor{N, K, M, T, L}(ntuple(i -> i == 1 ? a.c[1] + s : a.c[i], Val(L)))
end
+(r::Real, a::Taylor) = a + r
function -(a::Taylor{N, K, M, T, L}, r::Real) where {N, K, M, T, L}
    s = convert(T, r)
    return Taylor{N, K, M, T, L}(ntuple(i -> i == 1 ? a.c[1] - s : a.c[i], Val(L)))
end
function -(r::Real, a::Taylor{N, K, M, T, L}) where {N, K, M, T, L}
    s = convert(T, r)
    return Taylor{N, K, M, T, L}(ntuple(i -> i == 1 ? s - a.c[1] : -a.c[i], Val(L)))
end

zero(a::Taylor) = zero(typeof(a))
zero(::Type{Taylor{N, K, M, T, L}}) where {N, K, M, T, L} = Taylor{N, K, M, T, L}(ntuple(_ -> zero(T), Val(L)))
one(a::Taylor) = one(typeof(a))
one(::Type{Taylor{N, K, M, T, L}}) where {N, K, M, T, L} = Taylor{N, K, M, T, L}(ntuple(i -> i == 1 ? one(T) : zero(T), Val(L)))

isfinite(a::Taylor) = all(isfinite, a.c)
isnan(a::Taylor) = any(isnan, a.c)

# The unrolled body of `mul_truncated`: each output coefficient is one straight-line `_fma` chain
# over the pairs of stored indices that sum to it, inlined so the tuples stay in registers.
function _mul_unrolled_body(N, K, M1, M2, skip0, D)
    M = M1 | M2
    idx1 = stored_indices(Val(N), Val(K), Val(M1))
    pos2 = Dict(α => j for (j, α) in enumerate(stored_indices(Val(N), Val(K), Val(M2))))
    terms = map(stored_indices(Val(N), Val(K), Val(M))) do α
        acc = nothing
        sum(α) <= D || return :(zero(T))
        for (i, β) in enumerate(idx1)
            skip0 && i == 1 && continue
            all(β .<= α) || continue
            γ = α .- β
            haskey(pos2, γ) || continue
            x, y = :(a.c[$i]), :(b.c[$(pos2[γ])])
            acc = acc === nothing ? :($x * $y) : :(_fma($x, $y, $acc))
        end
        return acc === nothing ? :(zero(T)) : acc
    end
    L = length(terms)
    return quote
        $(Expr(:meta, :inline))
        Taylor{N, K, $M, T, $L}($(Expr(:tuple, terms...)))
    end
end

# The product `a·b` restricted to total degree ≤ D (higher coefficients are zero), over the union
# mask; `a`'s constant term is left out when `skip0`. Unrolled up to `_UNROLL_MAX` coefficients,
# `_mul_loop` above.
@generated function mul_truncated(
        a::Taylor{N, K, M1, T, L1}, b::Taylor{N, K, M2, T, L2}, ::Val{skip0}, ::Val{D}
    ) where {N, K, M1, M2, T, L1, L2, skip0, D}
    _use_loop(length(stored_indices(Val(N), Val(K), Val(M1 | M2))), T) && return :(_mul_loop(a, b, $skip0, $D))
    return _mul_unrolled_body(N, K, M1, M2, skip0, D)
end

# The unrolled form at any size; the tests compare it with the loop form.
@generated _mul_unrolled(
    a::Taylor{N, K, M1, T, L1}, b::Taylor{N, K, M2, T, L2}, ::Val{skip0}, ::Val{D}
) where {N, K, M1, M2, T, L1, L2, skip0, D} = _mul_unrolled_body(N, K, M1, M2, skip0, D)

# Bit d is set when `pred` holds for every coefficient of degree d of the series x of mask M (a
# coefficient tuple, or a series in a scratch array). It is 0 for a coefficient type without
# `_skippable` and for K > 63, so that no product is left out.
@inline function _block_bits(pred::P, x, ::Val{N}, ::Val{K}, ::Val{M}, ::Type{T}) where {P, N, K, M, T}
    bits = UInt64(0)
    _skippable(T) && K <= 63 || return bits
    starts = _degree_starts(Val(N), Val(K), Val(M))
    for d in 0:K
        all_d = true
        for j in starts[d + 1]:(starts[d + 2] - 1)
            pred(_entry(x, j)) || (all_d = false; break)
        end
        bits |= UInt64(all_d) << d
    end
    return bits
end

# The blocks of a factor whose coefficients all have the sign bit clear, and those whose
# coefficients all have it set, for `_plus_mask`.
@inline _sign_bits(x, vn::Val, vk::Val, vm::Val, ::Type{T}) where {T} =
    (_block_bits(!signbit, x, vn, vk, vm, T), _block_bits(signbit, x, vn, vk, vm, T))

# The flags (zero blocks, finite blocks) of the two factors x (mask M1) and y (mask M2) of a product
# for `_skip_mask`. The finite blocks of one factor matter only where the other has a zero block,
# and are left 0 otherwise.
@inline function _block_flags(x, y, vn::Val, vk::Val, vm1::Val, vm2::Val, ::Type{T}) where {T}
    zx, zy = _block_bits(iszero, x, vn, vk, vm1, T), _block_bits(iszero, y, vn, vk, vm2, T)
    fx = iszero(zy) ? UInt64(0) : _block_bits(isfinite, x, vn, vk, vm1, T)
    fy = iszero(zx) ? UInt64(0) : _block_bits(isfinite, y, vn, vk, vm2, T)
    return (zx, fx), (zy, fy)
end

# `mul_truncated` by `_mul_into!` on the coefficient tuples.
@noinline function _mul_loop(a::Taylor{N, K, M1, T}, b::Taylor{N, K, M2, T}, skip0::Bool, D::Int) where {N, K, M1, M2, T}
    c = _with_scratch(T, Val(_nstored(Val(K), Val(M1 | M2))), Val(:tuple), a.c, b.c, (skip0, D)) do s, x, y, (skip0, D)
        _mul_into!(s, x, y, Val(N), Val(K), Val(M1), Val(M2), T, skip0, D)
    end
    return Taylor{N, K, M1 | M2, T, length(c)}(c)
end

# x·y to degree D, without the products of x's constant term when `skip0`, for x of mask M1 and y
# of mask M2 (coefficient tuples or series in a scratch array), written to `dest` over the union
# mask: by `_mul_linear!` when one factor is linear (zero coefficients from degree 2) and the
# coefficients of the other up to degree K - 2 are finite, otherwise by `_mul_chains!`. Both give
# the `_fma` chain of each coefficient of the unrolled form, without the products of a block of
# exact zeros with a block of finite numbers (`_skip_mask`); a chain starts from -0, and
# `_fma(x, y, -0)` is x·y rounded once, with the sign of x·y when it is zero. A left-out product
# changes a coefficient only where it is a zero, in its sign, and only a -0 can be wrong; such a
# coefficient is formed again by its full chain (`_chain_steps`; after `_mul_linear!`,
# `_full_negative_zeros!`). The results are those of the unrolled form, bit for bit. Not inlined: the product takes the same time either way (Apple M6, 3 and 5
# variables, orders 5 to 10), and its callers compile without a copy of it.
@noinline function _mul_into!(dest, x, y, vn::Val{N}, vk::Val{K}, vm1::Val{M1}, vm2::Val{M2}, ::Type{T}, skip0::Bool, D::Int) where {N, K, M1, M2, T}
    fx, fy = _block_flags(x, y, vn, vk, vm1, vm2, T)
    high, low = ~UInt64(3) & ((UInt64(2) << K) - UInt64(1)), (UInt64(1) << (K - 1)) - UInt64(1)
    full = !skip0 && D >= K && K <= 63
    if full && fy[1] & high == high && fx[2] & low == low
        _mul_linear!(dest, y, x, vn, vk, vm2, vm1, T, Val(false), fy, fx)
        _full_negative_zeros!(dest, x, y, vn, vk, vm1, vm2, T)
    elseif full && fx[1] & high == high && fy[2] & low == low
        _mul_linear!(dest, x, y, vn, vk, vm1, vm2, T, Val(true), fx, fy)
        _full_negative_zeros!(dest, x, y, vn, vk, vm1, vm2, T)
    else
        _mul_chains!(dest, x, y, vn, vk, vm1, vm2, T, skip0, D, fx, fy)
    end
    return nothing
end

# For the product of a factor x (mask Mx) with a linear factor (mask Ml), over the union mask M: for
# v = 1, …, N, the pairs (j, i) of the position j of α in M and the position i of α - e_v in x, for
# every α with α_v ≥ 1 and α - e_v stored in x, in increasing j; for v = 0, those of α in M and in
# x. The pairs of v are `pairs[offs[v + 1]:offs[v + 2] - 1]`, packed as in `_chain_plan` (without
# `_TwoPairs`), and those with |α| ≥ d start at `pairs[starts[(K + 2)·v + d + 1]]`. `lin[v]` is the
# position of e_v in the linear factor, 0 where it is not stored.
@generated function _shift_plan(::Val{N}, ::Val{K}, ::Val{Mx}, ::Val{Ml}) where {N, K, Mx, Ml}
    # The tables of `_shift_plan` as vectors (pairs as UInt64, with the shift S), and whether the
    # positions are within the series.
    function tables(idxx::Vector{Vector{Int}}, idxl::Vector{Vector{Int}}, idx::Vector{Vector{Int}}, N::Int, K::Int, Ml::Int)
        posx = Dict(β => i for (i, β) in enumerate(idxx))
        posl = Dict(γ => k for (k, γ) in enumerate(idxl))
        S = length(idx) <= 1 << 16 ? 16 : 32
        unit(v) = [Int(k == v) for k in 1:N]
        offs, starts, pairs = [1], Int[], UInt64[]
        for v in 0:N
            degrees = Int[]
            if v == 0 || isodd(Ml >> (v - 1))
                for (j, α) in enumerate(idx)
                    β = α .- unit(v)
                    all(>=(0), β) && haskey(posx, β) || continue
                    push!(pairs, UInt64(j - 1) << S | UInt64(posx[β] - 1))
                    push!(degrees, sum(α))
                end
            end
            append!(starts, offs[end] .+ [count(<(d), degrees) for d in 0:(K + 1)])
            push!(offs, length(pairs) + 1)
        end
        # The kernel reads these positions without bounds checks (see `_lane_step`).
        mask = (UInt64(1) << S) - UInt64(1)
        consistent = all(p -> p >> S < length(idx) && p & mask < length(idxx), pairs)
        lin = [get(posl, unit(v), 0) for v in 1:N]
        return (; offs, starts, pairs, shift = S, lin, consistent)
    end
    vec(M) = Vector{Int}[collect(α) for α in stored_indices(Val(N), Val(K), Val(M))]
    t = tables(vec(Mx), vec(Ml), vec(Mx | Ml), N, K, Ml)
    t.consistent || error("PureTaylor: inconsistent shift plan for N = $N, K = $K, masks $Mx and $Ml")
    pairs = t.shift == 16 ? Tuple(UInt32.(t.pairs)) : Tuple(t.pairs)
    return (; offs = _int32_tuple(t.offs), starts = _int32_tuple(t.starts), pairs, lin = _int32_tuple(t.lin))
end


# x·l over the union mask for a linear factor l (mask Ml), written to `dest`, with the `_fma` chain
# of each coefficient that `_mul_chains!` forms when every product with a coefficient of degree ≥ 2
# of l is left out. The chain of α runs over the positions of the first factor in increasing
# order: with l first (`lfirst`), its constant term and then e_1, …, e_N; with l second, e_N, …,
# e_1 and then its constant term. Where the coefficients of x below degree z are zero (`fx`), the
# terms with them and a finite coefficient of l are left out, as `_skip_mask` leaves them out.
function _mul_linear!(dest, l, x, ::Val{N}, ::Val{K}, ::Val{Ml}, ::Val{Mx}, ::Type{T}, ::Val{lfirst}, fl, fx) where {N, K, Ml, Mx, T, lfirst}
    plan = _shift_plan(Val(N), Val(K), Val(Mx), Val(Ml))
    for j in 1:_nstored(Val(K), Val(Mx | Ml))
        _store!(dest, j, -zero(T))
    end
    z = min(trailing_ones(fx[1]), K + 1)
    lfirst && _shift_term!(dest, x, _entry(l, 1), plan, 0, z, Val(K), Val(lfirst))
    for w in 1:N
        v = lfirst ? w : N + 1 - w
        p = Int(plan.lin[v])
        iszero(p) || _shift_term!(dest, x, _entry(l, p), plan, v, z + 1, Val(K), Val(lfirst))
    end
    lfirst || _shift_term!(dest, x, _entry(l, 1), plan, 0, z, Val(K), Val(lfirst))
    return nothing
end

# The terms of variable v of `_shift_plan` (v = 0: the constant term of l) with the coefficient y of
# l, from the outputs of degree d0 when y is finite (the outputs below read zeros of x).
@inline function _shift_term!(dest, x, y::T, plan, v::Int, d0::Int, ::Val{K}, ::Val{yfirst}) where {T, K, yfirst}
    q0 = _skippable(T) && isfinite(y) ? Int(plan.starts[(K + 2) * v + min(d0, K + 1) + 1]) : Int(plan.offs[v + 1])
    return _shift_fma!(dest, x, y, plan.pairs, q0, Int(plan.offs[v + 2]), Val(yfirst))
end

# dest[j] = _fma(y, x[i], dest[j]) (y first, `yfirst`) or _fma(x[i], y, dest[j]) for the pairs
# (j, i) at positions `q0:q1 - 1`. The reads of `pairs` and x and the reads and writes of `dest` are
# not bounds-checked: `_shift_plan` checks every j against the size of the union mask (the size of
# `dest`) and every i against that of x when it is generated, and q runs within its pairs. Measured
# on Apple M6 with these annotations removed and everything else equal (median of 3 interleaved
# rounds): d·s (a dense series times a linear one) takes 1.30 times as long at 5 variables, order
# 10; PureXC's `xc_derivatives` of polarized pbe_c 1.05, 1.02, 1.02, 1.02 and 1.03 times as long at
# orders 6 to 10.
@inline function _shift_fma!(dest, x, y::T, pairs, q0::Int, q1::Int, ::Val{yfirst}) where {T, yfirst}
    for q in q0:(q1 - 1)
        j, i = _pair(@inbounds pairs[q])
        xi = @inbounds _entry(x, i)
        acc = @inbounds _load(dest, j)
        @inbounds _store!(dest, j, yfirst ? _fma(y, xi, acc) : _fma(xi, y, acc))
    end
    return nothing
end

# After `_mul_linear!` for x·y: the groups of `_chain_plan` with a -0 output are formed again by
# their full chains, as in `_chain_steps`.
function _full_negative_zeros!(dest, x, y, ::Val{N}, ::Val{K}, ::Val{M1}, ::Val{M2}, ::Type{T}) where {N, K, M1, M2, T}
    _has_negative_zero_entry(dest, _nstored(Val(K), Val(M1 | M2))) || return nothing
    plan = _chain_plan(Val(N), Val(K), Val(M1), Val(M2))
    W = _lanes(plan)
    q, r = 1, 1
    for g in eachindex(plan.deg)
        e = Int(plan.deg[g])
        q1 = q + W * Int(plan.seg[r + e + 1])
        if _has_negative_zero(ntuple(l -> _load(dest, Int(plan.out[W * (g - 1) + l])), Val(W)))
            acc = _lane_steps(ntuple(_ -> -zero(T), Val(W)), x, y, plan.pairs, q, q1, 0)
            for l in 1:W
                _store!(dest, Int(plan.out[W * (g - 1) + l]), acc[l])
            end
        end
        q = q1
        r += e + 2
    end
    return nothing
end

# The chains run over the positions of x in `multi_indices` order, so the chains of a coefficient and
# of its variable-swapped mirror visit the mirrored terms in a different order: the product of two
# mirror-symmetric series is not mirror-symmetric bit for bit at mixed coefficients such as (1, 2).
# The chains of `_chain_plan` for x·y, written to `dest`; see `_mul_into!`. A coefficient without
# pairs, or of degree above D, is `zero(T)`, as in the unrolled form.
function _mul_chains!(dest, x, y, ::Val{N}, ::Val{K}, ::Val{M1}, ::Val{M2}, ::Type{T}, skip0::Bool, D::Int, fx, fy) where {N, K, M1, M2, T}
    plan = _chain_plan(Val(N), Val(K), Val(M1), Val(M2))
    W = _lanes(plan)
    # Without a zero block in either factor, every product is kept and each chain is one loop.
    dense = iszero(fx[1]) && iszero(fy[1])
    # The full product writes every coefficient (each has a pair, and each group stores its chains);
    # otherwise the coefficients without a stored chain are zero.
    if skip0 || D < K
        for j in 1:_nstored(Val(K), Val(M1 | M2))
            _store!(dest, j, zero(T))
        end
    end
    sx = dense ? (UInt64(0), UInt64(0)) : _sign_bits(x, Val(N), Val(K), Val(M1), T)
    sy = dense ? (UInt64(0), UInt64(0)) : _sign_bits(y, Val(N), Val(K), Val(M2), T)
    q, r = 1, 1
    for g in eachindex(plan.deg)
        e = Int(plan.deg[g])
        e > D && break
        acc = ntuple(_ -> -zero(T), Val(W))
        q0 = skip0 ? q + W * Int(plan.seg[r + 1]) : q
        q1 = q + W * Int(plan.seg[r + e + 1])
        started = q1 > q0
        skip = dense ? UInt64(0) : _skip_mask(fx, fy, e)
        plus = iszero(skip) ? UInt64(0) : _plus_mask(sx, sy, e)
        acc = _chain_steps(acc, x, y, plan.pairs, 0, plan.seg, r, q, q0, q1, Int(skip0), e, skip, plus)
        q = q1
        r += e + 2
        if started
            for l in 1:W
                _store!(dest, Int(plan.out[W * (g - 1) + l]), acc[l])
            end
        end
    end
    return nothing
end

# The Taylor operations (`*`, `inv`, `compose`, `power_series` and the `fast_*` series methods) are
# inlined into their callers when their series have at most `_INLINE_MAX` coefficients. Left to the
# compiler, the `_fma` chains make each of them exceed the inlining threshold; the out-of-line calls
# then cost up to 2.1 times at order 2 in a caller that evaluates a series functional over many
# points, and keep its loop from vectorizing. Above `_INLINE_MAX` the unrolled kernels are not forced
# inline: their code grows with the square of the number of coefficients. Polarized `lda_c_pw` at
# order 10, compiled and called once in a fresh process, takes 59.61 s with the operations forced
# inline at every size, against 3.42 s without forced inlining.
@inline *(a::Taylor{N, K, M, T, L}, b::Taylor) where {N, K, M, T, L} =
    _mul_operation(Val(max(L, length(b.c)) <= _INLINE_MAX), a, b)
@inline _mul_operation(::Val{true}, a::Taylor{N, K}, b) where {N, K} = mul_truncated(a, b, Val(false), Val(K))
_mul_operation(::Val{false}, a::Taylor{N, K}, b) where {N, K} = mul_truncated(a, b, Val(false), Val(K))
# The products with a scalar, and `r / a` below, are forced inline at every size: their code
# grows only linearly with the number of coefficients, and in a long series functional the
# compiler otherwise leaves them out of line, which keeps a loop over points from vectorizing.
@inline function *(a::Taylor{N, K, M, T, L}, r::Real) where {N, K, M, T, L}
    s = convert(T, r)
    return Taylor{N, K, M, T, L}(ntuple(i -> a.c[i] * s, Val(L)))
end
@inline *(r::Real, a::Taylor) = a * r

# Division a/b solves b·c = a degree by degree: c_α = (a_α − Σ_{0<β≤α} b_β c_{α−β}) / b₀, in the
# order of the stored multi-indices of the union mask (graded by total degree, so each c_{α−β} is
# formed before c_α), with the sum one `_fma` chain over the pairs of `b` and `c` with β ≠ 0. The
# recurrence is used rather than a·inv(b) with inv(b) the geometric series 1/(b₀(1 + u)),
# u = (b − b₀)/b₀, composed by Horner's rule: where the coefficients of u exceed 1 in size, the
# powers of u are much larger than their sum. Measured on a denominator of pbe_c in PureXC, whose
# first coefficient of u is 2.4: the terms of the composed series exceed the order-8 coefficient of
# the quotient by 5060 times, those of the recurrence by 4.5 times.

# The error for a coefficient type whose quotient has another type, as for integer coefficients.
_div_type_error(T, Q) = :(throw(ArgumentError($("PureTaylor: the series of a Taylor with coefficient type $T needs coefficients of type $Q; seed the variables with floating-point or Rational values"))))

# The unrolled body of `_div`; with `reciprocal`, of `_fast_div`: every coefficient is multiplied by
# 1/b₀ in place of a division by b₀.
function _div_unrolled_body(N, K, M1, M2; reciprocal = false)
    M = M1 | M2
    pos1 = Dict(α => j for (j, α) in enumerate(stored_indices(Val(N), Val(K), Val(M1))))
    idx2 = stored_indices(Val(N), Val(K), Val(M2))
    idx = stored_indices(Val(N), Val(K), Val(M))
    posc = Dict(α => j for (j, α) in enumerate(idx))
    c = [Symbol(:c_, j) for j in eachindex(idx)]
    body = Expr(:block, Expr(:meta, :inline))
    reciprocal && push!(body.args, :(r = inv(b.c[1])))
    for (j, α) in enumerate(idx)
        acc = nothing
        for (i, β) in enumerate(idx2)
            i == 1 && continue
            all(β .<= α) || continue
            k = get(posc, α .- β, 0)
            iszero(k) && continue
            x, y = :(b.c[$i]), c[k]
            acc = acc === nothing ? :($x * $y) : :(_fma($x, $y, $acc))
        end
        num = haskey(pos1, α) ? :(a.c[$(pos1[α])]) : :(zero(T))
        num = acc === nothing ? num : :($num - $acc)
        push!(body.args, reciprocal ? :($(c[j]) = $num * r) : :($(c[j]) = $num / b.c[1]))
    end
    push!(body.args, :(Taylor{N, K, $M, T, $(length(idx))}($(Expr(:tuple, c...)))))
    return body
end

# a/b over the union mask, by the recurrence above: unrolled up to `_UNROLL_MAX` coefficients,
# `_div_loop` above.
@generated function _div(a::Taylor{N, K, M1, T, L1}, b::Taylor{N, K, M2, T, L2}) where {N, K, M1, M2, T, L1, L2}
    Q = Base.promote_op(/, T, T)
    isconcretetype(T) && Q !== T && return _div_type_error(T, Q)
    _use_loop(length(stored_indices(Val(N), Val(K), Val(M1 | M2))), T) && return :(_div_loop(a, b))
    return _div_unrolled_body(N, K, M1, M2)
end

# a/b with one division: for 1/b₀, or for the value where that is the only coefficient.
@generated function _fast_div(a::Taylor{N, K, M1, T, L1}, b::Taylor{N, K, M2, T, L2}) where {N, K, M1, M2, T <: AbstractFloat, L1, L2}
    _use_loop(length(stored_indices(Val(N), Val(K), Val(M1 | M2))), T) && return :(_div_loop(a, b))
    return _div_unrolled_body(N, K, M1, M2; reciprocal = length(stored_indices(Val(N), Val(K), Val(M1 | M2))) > 1)
end

# The unrolled form at any size; the tests compare it with the loop form.
@generated _div_unrolled(a::Taylor{N, K, M1, T, L1}, b::Taylor{N, K, M2, T, L2}) where {N, K, M1, M2, T, L1, L2} =
    _div_unrolled_body(N, K, M1, M2)

# `_div` by a loop: the chains of `_chain_plan` for b times the result, without the segment of b's
# constant term, started from -0 as in `_mul_loop`, and the positions of a in the union mask from
# `_addsub_table`. A coefficient reads only coefficients of lower degree, and the groups of the plan
# are in increasing degree, so each one is in the scratch array when it is read.
@noinline function _div_loop(a::Taylor{N, K, M1, T}, b::Taylor{N, K, M2, T}) where {N, K, M1, M2, T}
    c = _with_scratch(T, Val(_nstored(Val(K), Val(M1 | M2))), Val(:tuple), a.c, b.c, ()) do s, x, y, _
        _div_chains!(s, x, y, Val(N), Val(K), Val(M1), Val(M2), T)
    end
    return Taylor{N, K, M1 | M2, T, length(c)}(c)
end

function _div_chains!(s, x, y, ::Val{N}, ::Val{K}, ::Val{M1}, ::Val{M2}, ::Type{T}) where {N, K, M1, M2, T}
    plan = _chain_plan(Val(N), Val(K), Val(M2), Val(M1 | M2))
    pos1, _ = _addsub_table(Val(N), Val(K), Val(M1), Val(M2))
    W = _lanes(plan)
    q, r = 1, 1
    for g in eachindex(plan.deg)
        e = Int(plan.deg[g])
        q0, q1 = q + W * Int(plan.seg[r + 1]), q + W * Int(plan.seg[r + e + 1])
        started = q1 > q0
        acc = _lane_steps(ntuple(_ -> -zero(T), Val(W)), y, s, plan.pairs, q0, q1, 0)
        q = q1
        r += e + 2
        for l in 1:W
            j = Int(plan.out[W * (g - 1) + l])
            p = Int(pos1[j])
            num = iszero(p) ? zero(T) : x[p]
            _store!(s, j, (started ? num - acc[l] : num) / y[1])
        end
    end
    return nothing
end

# Inlined, like `*`.
@inline inv(a::Taylor{N, K, M, T, L}) where {N, K, M, T, L} = _inv_operation(Val(L <= _INLINE_MAX), a)
@inline _inv_operation(::Val{true}, a) = _div(one(a), a)
_inv_operation(::Val{false}, a) = _div(one(a), a)

# Inlined, like `*`.
@inline /(a::Taylor{N, K, M, T, L}, b::Taylor) where {N, K, M, T, L} = _div_operation(Val(max(L, length(b.c)) <= _INLINE_MAX), a, b)
@inline _div_operation(::Val{true}, a, b) = _div(a, b)
_div_operation(::Val{false}, a, b) = _div(a, b)
/(a::Taylor{N, K, M, T}, r::Real) where {N, K, M, T} = a * inv(convert(T, r))
@inline /(r::Real, a::Taylor) = r * inv(a)

"""
    fast_div(a, b), fast_inv(b)

`a / b` and `inv(b)`, for series with one division: each coefficient is multiplied by the reciprocal of `value(b)`, so the
value has a second rounding where the series has more coefficients than its value. Domain: `value(b)` and its reciprocal
normal numbers, unchecked. `public`, not exported.
"""
@inline fast_div(a::Taylor{N, K, M, T, L}, b::Taylor) where {N, K, M, T <: AbstractFloat, L} =
    _fast_div_operation(Val(max(L, length(b.c)) <= _INLINE_MAX), a, b)
@inline _fast_div_operation(::Val{true}, a, b) = _fast_div(a, b)
_fast_div_operation(::Val{false}, a, b) = _fast_div(a, b)
@inline fast_div(a::Taylor, b::Taylor) = a / b
@inline fast_div(a::Real, b::Taylor) = a * fast_inv(b)
@inline fast_div(a, b) = a / b
@inline fast_inv(b::Taylor) = fast_div(one(b), b)
@inline fast_inv(b) = inv(b)

# Product of `|n|` copies of `a` by repeated squaring; `isodd` and `÷ 2` act on the magnitude, so a
# negative `n` (including `typemin`) is handled without negating it.
function _pow_abs(a::Taylor, n::Integer)
    r, x = one(a), a
    while !iszero(n)
        isodd(n) && (r *= x)
        n = n ÷ 2
        iszero(n) || (x *= x)
    end
    return r
end

^(a::Taylor, n::Integer) = n < 0 ? inv(_pow_abs(a, n)) : _pow_abs(a, n)

# The unrolled body of `literal_pow` for an integer `n ≠ 0`: repeated squaring of the literal
# exponent. With `inline`, the body carries the inline hint (see `_INLINE_MAX`).
function _literal_pow_unrolled_body(n, inline = false)
    m = abs(n)
    body = Expr(:block, inline ? Expr(:meta, :inline) : nothing, :(x = a))
    r = nothing
    while true
        if isodd(m)
            push!(body.args, r === nothing ? :(r = x) : :(r = r * x))
            r = :r
        end
        m ÷= 2
        m == 0 && break
        push!(body.args, :(x = x * x))
    end
    push!(body.args, n < 0 ? :(inv(r)) : :r)
    return body
end

@generated function literal_pow(::typeof(^), a::Taylor{N, K, M, T, L}, ::Val{n}) where {N, K, M, T, L, n}
    # Julia lowers only integer literals to literal_pow; any other exponent is the general power.
    n isa Integer || return :(a^$n)
    n == 0 && return :(one(a))
    _use_loop(L, T) && return :(_literal_pow_loop(a, Val($n)))
    return _literal_pow_unrolled_body(n, L <= _INLINE_MAX)
end

# The unrolled form at any size, for an integer `n ≠ 0`; the tests compare it with the loop form.
@generated _literal_pow_unrolled(::typeof(^), a::Taylor{N, K, M, T, L}, ::Val{n}) where {N, K, M, T, L, n} =
    _literal_pow_unrolled_body(n, L <= _INLINE_MAX)

# `literal_pow` by a loop over the bits of `|n|`, for an integer `n ≠ 0`, with the products of the
# unrolled form in the same order: `r` starts as the first factor rather than as one.
function _literal_pow_loop(a::Taylor, ::Val{n}) where {n}
    m = abs(n)
    x, r, started = a, a, false
    while true
        if isodd(m)
            r = started ? r * x : x
            started = true
        end
        m ÷= 2
        iszero(m) && break
        x = x * x
    end
    return n < 0 ? inv(r) : r
end
