# Loop forms of the coefficient kernels. A kernel whose generated straight-line code grows with the
# number of stored coefficients unrolls only up to `_UNROLL_MAX` output coefficients; above that it
# runs a loop over index tables that are computed when the method is generated and returned as
# constant tuples, so that its compiled code has a fixed size and its stack frame holds the result
# and a scratch array of O(L) entries. Each loop form performs the same arithmetic in the same order
# as the unrolled form, except that the product kernels leave out products of a block of exact zeros
# with a block of finite numbers (`_skip_mask`). The two forms therefore give equal results (`==`),
# bit for bit when no such block occurs; a zero result may differ in its sign. The coefficient kernels
# accumulate with `_fma`, not `muladd`: `muladd` lets LLVM fuse each multiply-add or not, decided at
# each call site, so the same kernel would round differently inlined, out of line, unrolled and
# looped.

# x·y + z with one rounding where the coefficient type has an `fma` that rounds once (the IEEE floats
# and BigFloat), so that every code path gives identical results. Other coefficient types (a Taylor of
# Taylors, a custom Real) have no such method and use the plain expression.
_fma(x::T, y::T, z::T) where {T <: Union{Float16, Float32, Float64, BigFloat}} = fma(x, y, z)
_fma(x, y, z) = x * y + z

# Measured on Apple M6, Julia 1.13, as unrolled time over loop time: the product 0.06 at L = 21,
# 0.18 at L = 126 and 0.26 at L = 252; the quotient 0.09, 0.22 and 0.27; the sum 0.36, 0.32 and
# 0.36; `compose` 0.18 at L = 21 and 0.17 at L = 126. The loop forms are slower at every size up to
# the threshold, so there is no crossover in run time below it. The threshold is set by compile
# time: one unrolled product compiles in 0.15 to 0.19 s at L = 126 and in 0.48 s at L = 165.
# Polarized pbe_c of PureXC (series of up to 165 coefficients in three variables, through
# `substitute` to five), compiled and called once in a fresh process at order 8, takes 15.5 s with
# this value and 25.0 s with 165, for an evaluation 1.4 times faster (79 against 109 µs); measured
# with a 1-minute load average of 5 to 6 on the 12 cores. Every series of PureXC at orders 0 to 2
# (at most 21 coefficients) stays unrolled.
const _UNROLL_MAX = 126

# The most coefficients of a series for which the Taylor operations are forced inline (`compose`;
# see arith.jl). Forced inlining of the unrolled kernels compiles in time and memory that grow with
# the number of coefficients and the order: polarized `lda_c_pw` at order 10 (66 coefficients),
# compiled and called once in a fresh process, takes 59.61 s with the Taylor operations forced
# inline at every size, against 3.42 s without forced inlining. The value is the number of
# coefficients of the largest series that PureXC evaluates at orders 0 to 2.
const _INLINE_MAX = 21

# Whether a kernel with `n` output coefficients uses its loop form.
_use_loop(n::Integer) = n > _UNROLL_MAX

# The stack arrays below are `Ref`s written through a pointer. LLVM places such a `Ref` on the stack,
# which the proofs of `:noalloc` (AllocCheck, on every kernel that calls these functions) establish;
# the value-free scan of `@strict_policy` counts the pointer write as an escape, so these three
# functions are exempt from its `:noalloc` scan (see `PureTaylor.jl`). They are not inlined, so that
# each `Ref` is a statement of one of these exempt functions and of no caller.

# The tuple (f(1), f(2), …, f(L)) of type NTuple{L,T}, built by a loop. For an isbits T the entries
# are written to a stack array; any other T goes through a Vector.
@noinline function _loop_tuple(f::F, ::Type{T}, ::Val{L}) where {F, T, L}
    if isbitstype(T)
        r = Ref{NTuple{L, T}}()
        GC.@preserve r begin
            p = Ptr{T}(pointer_from_objref(r))
            for j in 1:L
                unsafe_store!(p, convert(T, f(j))::T, j)
            end
        end
        return r[]
    else
        v = Vector{T}(undef, L)
        for j in eachindex(v)
            v[j] = f(j)
        end
        return (v...,)::NTuple{L, T}
    end
end

# The tuple (x₁, …, x_L) with x₁ = x and xⱼ = g(xⱼ₋₁, j - 1), built by a loop.
@noinline function _loop_recurrence(g::G, x::T, ::Val{L}) where {G, T, L}
    if isbitstype(T)
        r = Ref{NTuple{L, T}}()
        GC.@preserve r begin
            p = Ptr{T}(pointer_from_objref(r))
            unsafe_store!(p, x, 1)
            for j in 2:L
                x = g(x, j - 1)::T
                unsafe_store!(p, x, j)
            end
        end
        return r[]
    else
        v = Vector{T}(undef, L)
        v[1] = x
        for j in 2:L
            v[j] = x = g(x, j - 1)::T
        end
        return (v...,)::NTuple{L, T}
    end
end

# A scratch array of `L` entries of type `T`: on the stack for an isbits T, a Vector otherwise. It is
# read and written with `_load` and `_store!` inside `_with_scratch`. Both check the index like
# `getindex` and `setindex!`: the check is a `@boundscheck`, elided only inside `@inbounds`.
struct _StackScratch{T, L}
    p::Ptr{T}
end

@noinline function _with_scratch(f::F, ::Type{T}, ::Val{L}) where {F, T, L}
    if isbitstype(T)
        r = Ref{NTuple{L, T}}()
        return GC.@preserve r f(_StackScratch{T, L}(Ptr{T}(pointer_from_objref(r))))
    else
        return f(Vector{T}(undef, L))
    end
end

# `f(s, x, y, extra)` on a scratch array s. The operands are arguments rather than captures of `f`:
# a closure over two coefficient tuples is a copy of both, made at every call.
@noinline function _with_scratch(f::F, ::Type{T}, ::Val{L}, x, y, extra::Tuple) where {F, T, L}
    if isbitstype(T)
        r = Ref{NTuple{L, T}}()
        return GC.@preserve r f(_StackScratch{T, L}(Ptr{T}(pointer_from_objref(r))), x, y, extra)
    else
        return f(Vector{T}(undef, L), x, y, extra)
    end
end

# `f(s, x, y, extra)` writes every entry of the scratch array s, which is then returned as an
# NTuple{L,T}; the operands are arguments, as above.
@noinline function _with_scratch(f::F, ::Type{T}, ::Val{L}, ::Val{:tuple}, x, y, extra::Tuple) where {F, T, L}
    if isbitstype(T)
        r = Ref{NTuple{L, T}}()
        GC.@preserve r f(_StackScratch{T, L}(Ptr{T}(pointer_from_objref(r))), x, y, extra)
        return r[]
    else
        v = Vector{T}(undef, L)
        f(v, x, y, extra)
        return (v...,)::NTuple{L, T}
    end
end

Base.@propagate_inbounds function _load(s::_StackScratch{T, L}, i::Integer) where {T, L}
    @boundscheck 1 <= i <= L || throw(BoundsError(s, i))
    return unsafe_load(s.p, i)
end
Base.@propagate_inbounds function _store!(s::_StackScratch{T, L}, i::Integer, x::T) where {T, L}
    @boundscheck 1 <= i <= L || throw(BoundsError(s, i))
    unsafe_store!(s.p, x, i)
    return nothing
end
Base.@propagate_inbounds _load(v::Vector, i::Integer) = v[i]
Base.@propagate_inbounds _store!(v::Vector{T}, i::Integer, x::T) where {T} = (v[i] = x; nothing)

# The entries `off + 1:off + n` of scratch `s` as an NTuple{n}, by a loop.
@inline _scratch_tuple(s, ::Type{T}, off::Int, ::Val{n}) where {T, n} = _loop_tuple(j -> _load(s, off + j), T, Val(n))

# Positions in a table are stored as Int32, which halves the size of the constant tuples.
_int32_tuple(v) = Tuple(Int32(x) for x in v)

# The total degree of each stored multi-index of a Taylor{N,K,M}.
@generated _degrees(::Val{N}, ::Val{K}, ::Val{M}) where {N, K, M} =
    _int32_tuple(sum(α) for α in stored_indices(Val(N), Val(K), Val(M)))

# The number of coefficients of a Taylor{N,K,M}, as a constant of the compiled code.
@generated _nstored(::Val{K}, ::Val{M}) where {K, M} = binomial(count_ones(M) + K, K)

# The positions at which each total degree starts among the stored multi-indices of a Taylor{N,K,M}:
# degree d occupies `starts[d + 1]:starts[d + 2] - 1`.
@generated function _degree_starts(::Val{N}, ::Val{K}, ::Val{M}) where {N, K, M}
    degree = [sum(α) for α in stored_indices(Val(N), Val(K), Val(M))]
    return _int32_tuple(something(findfirst(>=(d), degree), length(degree) + 1) for d in 0:(K + 1))
end

# The largest number of lanes of a group of `_chain_plan`. The chain of one output is a sequential
# `_fma` chain; a group runs the independent chains of its lanes together, so that the latency of
# one multiply-add overlaps with the others. Measured on Apple M-series on the 5-variable order-10
# product: 0.42 ns per multiply-add with one chain at a time, 0.22 ns with 4 lanes; 6 and 8 lanes
# are no faster, as the loads of the pairs and coefficients then bound the loop.
const _LANES = 4

# The chains of the product of `a` (mask M1) and `b` (mask M2): for each multi-index α of the union
# mask, the pairs (i, k) of positions in `a` and `b` whose multi-indices β and α - β sum to α, in
# increasing i. A chain falls into segments by the degree of β, 0 to |α| in increasing order, since
# positions are graded by degree. The outputs are grouped in W lanes (`lanes = Val(W)`, W of 1, 2 or
# `_LANES`, chosen below): the outputs of one group have the same degree and the same number of
# pairs in each segment, so their chains advance together. A class of such outputs whose size is
# not a multiple of W fills its last group by repeating its last output; the repeated lane computes
# the same value and stores it to the same position. Groups are in increasing degree.
#
# `out[W·(g-1) + l]` is the output position of lane l of group g and `deg[g]` the degree e of its
# outputs. `seg` holds, group after group, the e + 2 numbers of steps before each segment and in all:
# with r the position of the group's first number, segment d is steps `seg[r + d] + 1:seg[r + d + 1]`
# of the group. `gstart[e + 1]` is (g, q, r) for the first group g of degree ≥ e, e = 0, …, K + 1:
# the positions of its first pair and its first number (g past the last group when there is none).
# `pairs` holds, group after group, segment after segment and step after step, the
# pair of each lane, packed as `(i - 1) << S | (k′ - 1)`: with S = 16 when both fields are below 2^16,
# two lanes to a `_TwoPairs` word, and otherwise with S = 32, one lane to a `UInt64`. k′ is k, or
# with `rows` the position `_version_rows(Val(N), Val(K), Val(M2))[k] - |α - β| + 1`, from which
# `_compose_loop` reads the versions of coefficient k.
@generated function _chain_plan(::Val{N}, ::Val{K}, ::Val{M1}, ::Val{M2}, ::Val{rows} = Val(false)) where {N, K, M1, M2, rows}
    idx1 = stored_indices(Val(N), Val(K), Val(M1))
    idx2 = stored_indices(Val(N), Val(K), Val(M2))
    pos2 = Dict(γ => k for (k, γ) in enumerate(idx2))
    chains = map(stored_indices(Val(N), Val(K), Val(M1 | M2))) do α
        ch = [(i, pos2[α .- β]) for (i, β) in enumerate(idx1) if all(β .<= α) && haskey(pos2, α .- β)]
        (sum(α), [count(p -> sum(idx1[p[1]]) == d, ch) for d in 0:sum(α)], ch)
    end
    classes = Dict{Tuple{Int, Vector{Int}}, Vector{Int}}()
    order = Tuple{Int, Vector{Int}}[]
    for (j, (e, lengths, _)) in enumerate(chains)
        key = (e, lengths)
        haskey(classes, key) || (classes[key] = Int[]; push!(order, key))
        push!(classes[key], j)
    end
    sort!(order; by = first)
    # The number of lanes W of least estimated time: the pairs with the repeated lanes, times the
    # time of a pair relative to 4 lanes, measured on Apple M6 on the 5-variable order-10 product:
    # 1.75 with one lane (the latency of the chain), 1.25 with two, 1 with four (0.42, 0.29 and 0.24
    # ns per pair). One variable (a single output of each degree) takes one lane.
    work(w) = sum(cld(length(classes[key]), w) * w * sum(key[2]) for key in order)
    W = argmin(w -> work(w) * (w == 1 ? 1.75 : w == 2 ? 1.25 : 1.0), (_LANES, 2, 1))
    deg2 = [sum(γ) for γ in idx2]
    second = rows ? cumsum([0; [K - g + 1 for g in deg2]])[1:(end - 1)] .- deg2 .+ 1 : collect(eachindex(idx2))
    U, S = max(length(idx1), maximum(second)) <= 1 << 16 ? (UInt32, 16) : (UInt64, 32)
    out, deg, seg, pairs = Int[], Int[], Int[], U[]
    gstart = Tuple{Int, Int, Int}[]
    for (e, lengths) in order
        js = classes[(e, lengths)]
        starts = cumsum([0; lengths])
        while length(gstart) <= e
            push!(gstart, (length(deg) + 1, length(pairs) + 1, length(seg) + 1))
        end
        for g in 1:cld(length(js), W)
            lanes = [js[min(W * (g - 1) + l, length(js))] for l in 1:W]
            append!(out, lanes)
            push!(deg, e)
            append!(seg, starts)
            for (d, n) in enumerate(lengths), t in 1:n, l in 1:W
                i, k = chains[lanes[l]][3][starts[d] + t]
                push!(pairs, U(i - 1) << S | U(second[k] - 1))
            end
        end
    end
    while length(gstart) <= K + 1
        push!(gstart, (length(deg) + 1, length(pairs) + 1, length(seg) + 1))
    end
    # The kernels read these positions without bounds checks (see `_lane_step`): with `rows`, the
    # reads are at k′ + V for versions V ≤ K - 1.
    limit = rows ? sum(K - g + 1 for g in deg2) - K + 1 : length(idx2)
    total = sum(seg[sum(deg[1:g]) + 2g] for g in eachindex(deg); init = 0)
    all(p -> p >> S < length(idx1) && p & (U(1) << S - U(1)) < limit, pairs) && length(pairs) == W * total ||
        error("PureTaylor: inconsistent chain plan for N = $N, K = $K, masks $M1 and $M2")
    # One 64-bit load reads the pairs of two lanes.
    packed = U === UInt32 && iseven(W) ? Tuple(_TwoPairs(UInt64(pairs[j]) | UInt64(pairs[j + 1]) << 32) for j in 1:2:length(pairs)) : Tuple(pairs)
    return (;
        out = _int32_tuple(out), deg = _int32_tuple(deg), seg = _int32_tuple(seg), pairs = packed,
        gstart = Tuple(Int32.(g) for g in gstart), lanes = Val(W),
    )
end

# The number of lanes of a plan of `_chain_plan`, as a constant of the compiled code.
_lanes(plan) = _lanes(plan.lanes)
_lanes(::Val{W}) where {W} = W

# The packed pairs of two lanes of `_chain_plan`, the first in the low 32 bits.
struct _TwoPairs
    w::UInt64
end

# The versions of the coefficients of a Taylor{N,K,M} in `_compose_loop`: coefficient j, of degree g,
# has versions g to K at positions `rows[j] + 1` to `rows[j] + K - g + 1`, `_version_size` in all.
@generated function _version_rows(::Val{N}, ::Val{K}, ::Val{M}) where {N, K, M}
    n = [K - sum(α) + 1 for α in stored_indices(Val(N), Val(K), Val(M))]
    return _int32_tuple(cumsum([0; n])[1:(end - 1)])
end
@generated _version_size(::Val{N}, ::Val{K}, ::Val{M}) where {N, K, M} =
    sum(K - sum(α) + 1 for α in stored_indices(Val(N), Val(K), Val(M)))

# The positions (i, k) of a packed pair of `_chain_plan`.
@inline _pair(p::UInt32) = (Int(p >> 16) + 1, Int(p & 0xffff) + 1)
@inline _pair(p::UInt64) = (Int(p >> 32) + 1, Int(p & 0xffffffff) + 1)

# The entries `off + 1`, `off + 2`, … of the scratch array `s`, read and written as entries 1, 2, ….
struct _Shifted{S}
    s::S
    off::Int
end
Base.@propagate_inbounds _load(v::_Shifted, i::Integer) = _load(v.s, v.off + i)
Base.@propagate_inbounds _store!(v::_Shifted, i::Integer, x) = _store!(v.s, v.off + i, x)

# Entry i of a coefficient tuple or of a scratch array.
Base.@propagate_inbounds _entry(x::Tuple, i::Int) = x[i]
Base.@propagate_inbounds _entry(s, i::Int) = _load(s, i)

# One step of the chains of a group: lane l reads the pair (i, k) at `pairs[q + l - 1]` and
# multiplies entry i of `x` with entry `k + off` of `y` into its accumulator, or, when the
# accumulator of a lane is a C-tuple (the versions of `_compose_loop`), with entries `k + off + v`,
# v = 1, …, C, into its entries v.
#
# The reads are not bounds-checked (outside `--check-bounds=yes`): the positions are those of
# `_chain_plan`, which checks them against the sizes of both inputs when it is generated, and its
# callers keep q within the pairs of the segments they walk. The check costs a compare and a branch
# per read: measured on Apple M6 with `--check-bounds=yes`, at 5 variables, order 10, the product of
# two dense series takes 1.35 to 1.4 times as long, `exp` 1.7 to 1.85 times and `log` 1.5 to 1.6
# times (two runs each). The positions of every table are tested by the item "loop tables hold
# positions within their series" (test/loop_tests.jl). Written out lane by lane, without a
# closure: a closure over the coefficient tuples and `pairs` that the compiler does not inline
# copies them at every step.
@generated function _lane_step(acc::NTuple{W}, x, y, pairs, q::Int, off::Int) where {W}
    A = eltype(acc)
    body = Expr(:block, Expr(:meta, :inline))
    lanes = map(1:W) do l
        i, k, xi = Symbol(:i, l), Symbol(:k, l), Symbol(:x, l)
        if eltype(pairs) === _TwoPairs
            # Pair q + l - 1 is in word (q + l) ÷ 2 for odd l (q is odd: W is even).
            p = isodd(l) ? :(@inbounds(pairs[(q + $l) >> 1]).w % UInt32) : :((@inbounds(pairs[(q + $(l - 1)) >> 1]).w >> 32) % UInt32)
        else
            p = :(@inbounds pairs[q + $(l - 1)])
        end
        push!(body.args, :(($i, $k) = _pair($p)), :($xi = @inbounds _entry(x, $i)))
        A <: Tuple || return :(_fma($xi, @inbounds(_entry(y, $k + off)), acc[$l]))
        return Expr(:tuple, (:(_fma($xi, @inbounds(_entry(y, $k + off + $v)), acc[$l][$v])) for v in 1:fieldcount(A))...)
    end
    push!(body.args, Expr(:tuple, lanes...))
    return body
end

# The steps of the chains of a group from pair `q0` to before pair `q1`.
@inline function _lane_steps(acc::NTuple{W}, x, y, pairs, q0::Int, q1::Int, off::Int) where {W}
    for q in q0:W:(q1 - 1)
        acc = _lane_step(acc, x, y, pairs, q, off)
    end
    return acc
end

# The steps of the segments `d0:e` (e ≤ 63) of a group whose numbers start at `seg[r]` and whose
# first pair is at `q`, without the segments whose bit is set in `skip`; each run of adjacent kept
# segments is one loop.
@inline function _segment_steps(acc::NTuple{W}, x, y, pairs, off::Int, seg, r::Int, q::Int, d0::Int, e::Int, skip::UInt64) where {W}
    keep = ~skip & ((UInt64(2) << e) - UInt64(1)) & ~((UInt64(1) << d0) - UInt64(1))
    while !iszero(keep)
        d1 = trailing_zeros(keep)
        d2 = d1 + trailing_ones(keep >> d1)
        acc = _lane_steps(acc, x, y, pairs, q + W * Int(seg[r + d1]), q + W * Int(seg[r + d2]), off)
        keep &= ~((UInt64(1) << d2) - UInt64(1))
    end
    return acc
end

# Whether coefficient type T has the `iszero` and `isfinite` that `_block_flags` reads.
_skippable(::Type{T}) where {T} = T <: Union{AbstractFloat, Rational, Integer}

# The segments of a chain of degree e ≤ 63 whose products can be left out, from the `_block_flags`
# `fa` and `fb` of the two factors: bit d is set when the coefficients of degree d of the first
# factor are zero and those of degree e - d of the second finite, or the other way round. A product
# of an exact zero and a finite number is a zero, and adding it to a sum leaves the sum unchanged
# except for the sign of a zero sum. A zero times an infinity or a NaN is a NaN and is kept.
@inline function _skip_mask(fa, fb, e::Int)
    zero_a, finite_a = fa
    zero_b, finite_b = fb
    s = UInt(63 - e) & 0x3f
    # Bit d of `bitreverse(x) >>> s` is bit e - d of x.
    skip = (zero_a & (bitreverse(finite_b) >>> s)) | ((bitreverse(zero_b) >>> s) & finite_a)
    return skip & ((UInt64(2) << (UInt(e) & 0x3f)) - UInt64(1))
end
