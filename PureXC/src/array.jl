# The array layer: a functional evaluated at every point of an array of inputs.
#
# Restricted inputs are vectors (ρ[, σ]). Polarized inputs are matrices with the spin on dimension
# 1: ρ is 2 × n and σ is 3 × n, in the order (α, β) and (αα, αβ, ββ). An output field is a matrix
# whose first dimension has one row per component of the field (1 for a scalar field) and whose
# last axis is the point axis of the inputs.

@inline function _point(x::AbstractMatrix, j, ::Val{N}) where {N}
    i = first(axes(x, 1))
    return ntuple(t -> x[i + t - 1, j], Val(N))
end

# The restricted loads and all stores of the point loop use `@inbounds`: its indices come from
# `_points(ρ)`, and `_check_axes` and `_check_out` have established beforehand that every input and
# output field has those points (and the row counts the loop reads). A bounds check in the loop is an
# early exit that keeps LLVM from vectorizing it. The polarized loads (`_point`) keep their checks:
# measured on Apple M-series, Julia 1.13, 4096 points, `@inbounds` there makes polarized pbe_x at
# order 1 slower (36.6 against 29.1 ns per point) and changes lda_x and pbe_x at orders 0 to 2 by at
# most 2%. On the tuple stores it makes polarized lda_x at order 1 faster (4.0 against 4.6 ns).

# The points of an input: its indices restricted, its columns polarized.
_points(x::AbstractVector) = eachindex(x)
_points(x::AbstractMatrix) = axes(x, 2)

# The inputs of point j as the arguments of `_xc_derivatives_unchecked`.
@inline _inputs(ρ::AbstractVector, j) = (@inbounds(ρ[j]),)
@inline _inputs(ρ::AbstractMatrix, j) = (_point(ρ, j, Val(2)),)
@inline _inputs(ρ::AbstractVector, σ::AbstractVector, j) = (@inbounds(ρ[j]), @inbounds(σ[j]))
@inline _inputs(ρ::AbstractMatrix, σ::AbstractMatrix, j) = (_point(ρ, j, Val(2)), _point(σ, j, Val(3)))

@noinline _throw_axes(msg) = throw(DimensionMismatch(msg))

function _check_axes(ρ::AbstractVector)
    return nothing
end
function _check_axes(ρ::AbstractMatrix)
    size(ρ, 1) == 2 || _throw_axes(lazy"xc: a polarized ρ has two rows (α, β), got $(size(ρ, 1))")
    return nothing
end
function _check_axes(ρ::AbstractVector, σ::AbstractVector)
    axes(ρ) == axes(σ) || _throw_axes(lazy"xc: ρ and σ must have the same axes: $(axes(ρ)) vs $(axes(σ))")
    return nothing
end
function _check_axes(ρ::AbstractMatrix, σ::AbstractMatrix)
    _check_axes(ρ)
    size(σ, 1) == 3 || _throw_axes(lazy"xc: a polarized σ has three rows (αα, αβ, ββ), got $(size(σ, 1))")
    axes(ρ, 2) == axes(σ, 2) || _throw_axes(lazy"xc: ρ and σ must have the same points: $(axes(ρ, 2)) vs $(axes(σ, 2))")
    return nothing
end
function _check_axes(ρ::AbstractArray, σ::AbstractArray)
    _throw_axes("xc: ρ and σ must both be vectors (restricted) or both be matrices (polarized)")
end

_ncomp(::Type{<:Real}) = 1
_ncomp(::Type{T}) where {T <: Tuple} = fieldcount(T)

# The row counts of a polarized ρ and σ are checked by `_check_axes`.
_point_input_type(x::AbstractVector, ::Val) = eltype(x)
_point_input_type(x::AbstractMatrix, ::Val{N}) where {N} = NTuple{N, eltype(x)}
_point_input_types(ρ) = (_point_input_type(ρ, Val(2)),)
_point_input_types(ρ, σ) = (_point_input_type(ρ, Val(2)), _point_input_type(σ, Val(3)))

# The result type of one point: a `NamedTuple` type.
function _point_type(f, k::Val, x::Vararg{AbstractArray, N}) where {N}
    R = Base.promote_op(_xc_derivatives_unchecked, typeof(f), typeof(k), _point_input_types(x...)...)
    isconcretetype(R) || throw(ArgumentError(lazy"xc: the result type $R of $(typeof(f)) is not concrete"))
    return R
end

# Each output field is a matrix with one row per component and the points of the inputs as columns.
# Field by field in generated code, so that each `_check_field` call has the concrete type of its
# output field and of its component type.
@generated function _check_out(out::NamedTuple{names}, ::Type{R}, ρ::AbstractArray) where {names, R <: NamedTuple}
    if fieldnames(R) != names
        msg = "xc: out has the fields $names, which differ from those of the derivatives $(fieldnames(R))"
        return :(throw(ArgumentError($msg)))
    end
    checks = (:(_check_field($(QuoteNode(n)), out.$n, $(fieldtype(R, n)), ρ, pts)) for n in names)
    return Expr(:block, :(pts = _points(ρ)), checks..., :(return nothing))
end

function _check_field(n, a, ::Type{T}, ρ, pts) where {T}
    c = _ncomp(T)
    a isa AbstractMatrix || _throw_axes(lazy"xc: output $n must be a matrix, got $(typeof(a))")
    size(a, 1) == c || _throw_axes(lazy"xc: output $n has $(size(a, 1)) rows, the field has $c components")
    axes(a, 2) == pts || _throw_axes(lazy"xc: output $n has point axis $(axes(a, 2)), the inputs have $pts")
    return nothing
end

@inline _store!(a::AbstractMatrix, v::Real, j) = (@inbounds(a[first(axes(a, 1)), j] = v); nothing)
@inline function _store!(a::AbstractMatrix, v::Tuple, j)
    i = first(axes(a, 1))
    for t in eachindex(v)
        @inbounds a[i + t - 1, j] = v[t]
    end
    return nothing
end

# Field by field in generated code, so that no `map` over a large NamedTuple is compiled.
@generated function _store_all!(out::NamedTuple{names}, r::NamedTuple{names}, j) where {names}
    return Expr(:block, (:(_store!(out.$n, r.$n, j)) for n in names)..., :(return nothing))
end

# Every point is first tested by the branch-free `_inputs_ok`, which vectorizes; only when a point
# fails are the points checked again in order by `_check_inputs`, which throws at the first invalid
# one. `_inputs_ok` is the negation of the throwing conditions of `_check_inputs`, so the second
# pass always throws; if it does not, the two disagree and that is an error of the package.
function _validate(f, k::Val, x::Vararg{AbstractArray, N}) where {N}
    _all_inputs_ok(f, k, x...) && return nothing
    for j in _points(x[1])
        _check_inputs(f, k, _inputs(x..., j)...)
    end
    throw(ErrorException("xc: _inputs_ok rejects a point that _check_inputs accepts"))
end

function _all_inputs_ok(f, k::Val, x::Vararg{AbstractArray, N}) where {N}
    ok = true
    for j in _points(x[1])
        ok &= _inputs_ok(f, k, _inputs(x..., j)...)
    end
    return ok
end

# Dense inputs read through raw pointers, as in the dense point loop; the same checks have
# established the index range.
function _all_inputs_ok(f, k::Val, ρ::Array{<:Base.IEEEFloat}, σ::Vararg{Array{<:Base.IEEEFloat}, M}) where {M}
    ok = true
    n = size(ρ, ndims(ρ))
    GC.@preserve ρ σ begin
        px = map(pointer, (ρ, σ...))
        @simd for j in Base.OneTo(n)
            ok &= _inputs_ok(f, k, _dense_inputs(px, (ρ, σ...), j)...)
        end
    end
    return ok
end

"""
    xc_evaluate!(out, f, Val(k), ρ)
    xc_evaluate!(out, f, Val(k), ρ, σ)

Write the energy per volume of the functional `f` and its derivatives to order `k`
(`xc_derivatives`) at every point of the arrays ρ (and σ) into the arrays of the `NamedTuple`
`out`, which has exactly the fields of `xc_derivatives`. Restricted inputs are vectors; polarized
inputs are a `2 × n` matrix ρ and a `3 × n` matrix σ with the spin on dimension 1. Each output
field is a matrix with one row per component of the field (see `xc_derivatives`; one row for a
scalar field) and the point axis of the inputs as its columns. All inputs are validated before the first
output is written; an invalid input throws the `ArgumentError` of `xc_derivatives`, and
mismatched axes throw a `DimensionMismatch`.

Every view, at any level between an input or output and its root, must lie in bounds of its
parent: a view whose indices fail `checkbounds(Bool, parent, indices...)` (one made by
`Base.unsafe_view`) makes `xc_evaluate!` throw `ArgumentError("xc: an array view lies outside its
parent")` before writing anything.

No output may share memory with an input or with another output: if one does, `xc_evaluate!`
throws `ArgumentError("xc: an output shares memory with an input or another output")` before
writing anything. The same error is thrown for an output that overlaps itself: a view, at any level
between the output and its root, whose indices repeat a value (a repeated vector index, a range of
step zero), or a root that defines `strides` with a stride of zero in a dimension of length greater
than one, so that two points may write one address.

Every argument is resolved through `parent` to its root array: the array that is its own parent, or
the last `AbstractArray` of the chain when a `parent` returns something that is not an
`AbstractArray`. When both roots have a known address range (an `Array` or `Memory` of a bits type,
or a root of a bits type that defines `strides` and whose `pointer` returns a `Ptr`), arrays whose
roots occupy disjoint address ranges are accepted, and arrays over one storage are accepted only
when the test is exact: `Array`s and views of an `Array` indexed by integers and ranges whose
address spans are disjoint, or views of the same `Array` whose integer or range indices are in
bounds and select disjoint sets in some dimension (an `Array` stores each index at its own address),
so disjoint rows or column blocks of one matrix are accepted. Any other array over the same storage
is rejected, even when its elements are disjoint: a `reshape`, `transpose`, `OffsetArray` or other
wrapper of one part of a buffer against another part, and views of one `Array` that differ only in
vector or logical indices. When either root has no known address range, the two roots share memory
when their `Base.dataids` have a value in common. An array type that holds memory it does not expose
through `parent`, `pointer` and `strides` must therefore define `parent` returning an
`AbstractArray` over that memory, or `Base.dataids`: without either (a `parent` that returns
something other than an `AbstractArray` counts as none), its `dataids` is its own `objectid`, and an
overlap with its memory goes undetected. Two arrays over the same file mapped twice, at two
addresses, cannot be detected.
"""
function xc_evaluate!(out::NamedTuple, f::AbstractFunctional, k::Val, ρ::AbstractArray, σ::Vararg{AbstractArray, M}) where {M}
    _check_axes(ρ, σ...)
    _check_out(out, _point_type(f, k, ρ, σ...), ρ)
    _check_views_in_bounds(values(out)..., ρ, σ...)
    _check_no_overlap(values(out), (ρ, σ...))
    _validate(f, k, ρ, σ...)
    _evaluate_points!(out, f, k, ρ, σ...)
    return out
end

# The point loop, after the axes, the outputs and the inputs have been checked.
_evaluate_points!(out::NamedTuple, f, k::Val, x::Vararg{AbstractArray, N}) where {N} = _evaluate_points_checked!(out, f, k, x...)

# The result type R of the points of `f` and the functional `fe` the point loop evaluates: `f` in its
# evaluation type (`_functional_in`), converted once before the loop. The outputs of `fe` rounded to
# R are the outputs of `f`. Converting inside the loop runs the constructor of each converted
# functional at every point, and its checks (a throw) and stored logarithm (a call) keep LLVM from
# vectorizing the loop.
@inline function _loop_functional(f, k::Val, x::Vararg{AbstractArray, N}) where {N}
    R = promote_type(_number_type(f), map(eltype, x)...)
    return R, _functional_in(f, R, _evaluation_type(f, R, k))
end

# The loops at the default seeds. Where a functional that `fe` evaluates can raise a seed
# (`_raise_tested` is not empty), the points are first evaluated at the default seeds
# (`_xc_derivatives_default`) and tested, free of branches so that the loop still vectorizes: by
# `_seeds_raised` from the inputs, or, for a functional for which `_raise_flagged` holds, by the flag
# `_xc_derivatives_default` returns. Wherever the test is false those outputs are those of
# `_xc_derivatives_unchecked`, bit for bit. The test runs inside the loop at the default seeds,
# where it shares the work of the point, or, where `_test_in_loop` is false for every tested
# functional and none is flagged, in a loop of its own before it (in a sum of terms the loop at the
# default seeds is larger, and one term that tests inside it keeps the test there). The mask of
# `_any_raised` marks the blocks of points that hold a point where the test is true: with a flagged
# functional the loop at the default seeds forms it; otherwise `_any_raised` does, in the loop of its
# own or, after a loop that tests inside, only where the test held at some point. A second loop
# (`_raised_points_checked!`, `_raised_points_dense!`) tests the points of each marked block again by
# `_seeds_raised`, which is true at every point for a flagged functional, and overwrites the outputs
# of each point where it holds with those of `_xc_derivatives_unchecked`, so that the cost of a
# raised point is that of its block. Elsewhere the loop runs once, with
# `_xc_derivatives_unchecked`.
@inline _tested_functionals(fe, k::Val, x::Vararg{AbstractArray, N}) where {N} =
    _raise_tested(fe, k, promote_type(map(eltype, x)...))

@inline _any_test_in_loop(fs::Tuple{}, k::Val) = false
@inline _any_test_in_loop(fs::Tuple, k::Val) = _test_in_loop(fs[1], k) | _any_test_in_loop(Base.tail(fs), k)

# Whether `xc_evaluate!` tests the points of `f` for a raised seed (`_seeds_raised`) inside the loop
# at the default seeds (true), or in a loop of its own before it (false), where `f` is the only
# tested functional or every one prefers its own loop: true unless a functional defines a method.
@inline _test_in_loop(f, ::Val) = true

# The smallest s ≥ 6 with 64·2^s ≥ n: n points in blocks of 2^s fill at most the 64 bits of a mask,
# and a block holds at least 64 points, so that the loop over a block keeps the speed of a loop over
# all points.
@inline function _block_shift(n::Int)
    m = cld(n, 64)
    return max(6, m <= 1 ? 0 : 64 - leading_zeros(m - 1))
end

# The mask of the blocks of 2^s points (`_block_shift`), bit b for the points from 2^s·b on, that
# hold a point where `_seeds_raised` holds for one of `fs`; zero where there is none.
function _any_raised(fs, k::Val, x::Vararg{AbstractArray, N}) where {N}
    pts = _points(x[1])
    s = _block_shift(length(pts))
    mask = UInt64(0)
    for j in pts
        mask |= UInt64(_any_seeds_raised(fs, k, _inputs(x..., j)...)) << ((j - first(pts)) >> s)
    end
    return mask
end

# Dense inputs read through raw pointers, as in `_all_inputs_ok`, block by block.
function _any_raised(fs, k::Val, ρ::Array{<:Base.IEEEFloat}, σ::Vararg{Array{<:Base.IEEEFloat}, M}) where {M}
    n = size(ρ, ndims(ρ))
    s = _block_shift(n)
    mask = UInt64(0)
    GC.@preserve ρ σ begin
        px = map(pointer, (ρ, σ...))
        for b in 0:(cld(n, 1 << s) - 1)
            raised = false
            @simd for j in (1 + (b << s)):min((b + 1) << s, n)
                raised |= _any_seeds_raised(fs, k, _dense_inputs(px, (ρ, σ...), j)...)
            end
            mask |= UInt64(raised) << b
        end
    end
    return mask
end

@inline _point_derivatives(::Tuple{}, fe, k, x::Vararg{Any, N}) where {N} = (_xc_derivatives_unchecked(fe, k, x...), false)
@inline _point_derivatives(::Tuple, fe, k, x::Vararg{Any, N}) where {N} = _xc_derivatives_default(fe, k, x...)
@inline _point_raised(::Val{true}, fs, k, x::Vararg{Any, N}) where {N} = _any_inputs_raised(fs, k, x...)
@inline _point_raised(::Val{false}, fs, k, x::Vararg{Any, N}) where {N} = false

# Whether `_raise_flagged` holds for one of `fs`: a function of the types.
@inline _any_flagged(fs::Tuple{}) = false
@inline _any_flagged(fs::Tuple) = _raise_flagged(fs[1]) | _any_flagged(Base.tail(fs))

# The point loop with checked loads.
function _evaluate_points_checked!(out::NamedTuple, f, k::Val, ρ::AbstractArray, σ::Vararg{AbstractArray, M}) where {M}
    R, fe = _loop_functional(f, k, ρ, σ...)
    fs = _tested_functionals(fe, k, ρ, σ...)
    if fs isa Tuple{}
        _point_loop_checked!(out, R, fe, k, (), Val(false), ρ, σ...)
    elseif _any_flagged(fs)
        mask = _point_loop_masked_checked!(out, R, fe, k, fs, ρ, σ...)
        iszero(mask) || _raised_points_checked!(out, R, fe, k, fs, mask, ρ, σ...)
    elseif _any_test_in_loop(fs, k)
        _point_loop_checked!(out, R, fe, k, fs, Val(true), ρ, σ...) &&
            _raised_points_checked!(out, R, fe, k, fs, _any_raised(fs, k, ρ, σ...), ρ, σ...)
    else
        mask = _any_raised(fs, k, ρ, σ...)
        _point_loop_checked!(out, R, fe, k, fs, Val(false), ρ, σ...)
        iszero(mask) || _raised_points_checked!(out, R, fe, k, fs, mask, ρ, σ...)
    end
    return nothing
end

# The outputs of `_xc_derivatives_unchecked` at every point of a block marked in `mask` where
# `_seeds_raised` holds for one of `fs`; the other points are left as they are.
@noinline function _raised_points_checked!(out::NamedTuple, ::Type{R}, fe, k::Val, fs::Tuple, mask::UInt64, ρ::AbstractArray, σ::Vararg{AbstractArray, M}) where {R, M}
    pts = _points(ρ)
    s = _block_shift(length(pts))
    while !iszero(mask)
        b = trailing_zeros(mask)
        mask &= mask - one(mask)
        a = first(pts) + (b << s)
        for j in a:min(a + (1 << s) - 1, last(pts))
            x = _inputs(ρ, σ..., j)
            _any_seeds_raised(fs, k, x...) && _store_all!(out, _outputs_in(R, _xc_derivatives_unchecked(fe, k, x...)), j)
        end
    end
    return nothing
end

# With `fs` empty, `_xc_derivatives_unchecked` at every point; otherwise `_xc_derivatives_default`.
# Returns whether the test `_any_inputs_raised` (where `test`) or the flag of
# `_xc_derivatives_default` holds at some point.
@inline function _point_loop_checked!(out::NamedTuple, ::Type{R}, fe, k::Val, fs::Tuple, test::Val, ρ::AbstractArray, σ::Vararg{AbstractArray, M}) where {R, M}
    raised = false
    for j in _points(ρ)
        x = _inputs(ρ, σ..., j)
        r, flag = _point_derivatives(fs, fe, k, x...)
        _store_all!(out, _outputs_in(R, r), j)
        raised |= flag | _point_raised(test, fs, k, x...)
    end
    return raised
end

# `_point_loop_checked!` with the test, for a tested functional whose default path flags its
# points (`_any_flagged`): the flag cannot be formed again from the inputs, so the loop returns the
# mask of the blocks of `_any_raised` that hold a point where the test or the flag holds.
@inline function _point_loop_masked_checked!(out::NamedTuple, ::Type{R}, fe, k::Val, fs::Tuple, ρ::AbstractArray, σ::Vararg{AbstractArray, M}) where {R, M}
    pts = _points(ρ)
    s = _block_shift(length(pts))
    mask = UInt64(0)
    for j in pts
        x = _inputs(ρ, σ..., j)
        r, flag = _point_derivatives(fs, fe, k, x...)
        _store_all!(out, _outputs_in(R, r), j)
        mask |= UInt64(flag | _point_raised(Val(true), fs, k, x...)) << ((j - first(pts)) >> s)
    end
    return mask
end

# The dense point loop: inputs and outputs are `Array`s of IEEE floats, read and written through
# raw pointers under `@simd ivdep`, which lets LLVM vectorize the polarized loop (its checked loads
# keep it scalar). The iterations are independent: `_check_no_overlap` has established that no
# output shares memory with an input or with another output. Every index is in range: `_check_axes`
# and `_check_out` have established that restricted inputs are vectors, a polarized ρ has 2 rows
# and σ 3, and each output field has `c` rows (its number of components), all over the same
# n = size(ρ, ndims(ρ)) points; an `Array` stores column j of a c-row matrix at the linear indices
# c(j − 1) + 1 to c·j.
function _evaluate_points!(
        out::NamedTuple{names, <:Tuple{Vararg{Matrix{<:Base.IEEEFloat}}}}, f, k::Val,
        ρ::Array{<:Base.IEEEFloat}, σ::Vararg{Array{<:Base.IEEEFloat}, M}
    ) where {names, M}
    R, fe = _loop_functional(f, k, ρ, σ...)
    fs = _tested_functionals(fe, k, ρ, σ...)
    if fs isa Tuple{}
        _point_loop_dense!(out, R, fe, k, (), Val(false), ρ, σ...)
    elseif _any_flagged(fs)
        mask = _point_loop_masked_dense!(out, R, fe, k, fs, ρ, σ...)
        iszero(mask) || _raised_points_dense!(out, R, fe, k, fs, mask, ρ, σ...)
    elseif _any_test_in_loop(fs, k)
        _point_loop_dense!(out, R, fe, k, fs, Val(true), ρ, σ...) &&
            _raised_points_dense!(out, R, fe, k, fs, _any_raised(fs, k, ρ, σ...), ρ, σ...)
    else
        mask = _any_raised(fs, k, ρ, σ...)
        _point_loop_dense!(out, R, fe, k, fs, Val(false), ρ, σ...)
        iszero(mask) || _raised_points_dense!(out, R, fe, k, fs, mask, ρ, σ...)
    end
    return nothing
end

# `_raised_points_checked!` through raw pointers, as in `_point_loop_dense!`.
@noinline function _raised_points_dense!(out::NamedTuple, ::Type{R}, fe, k::Val, fs::Tuple, mask::UInt64, ρ::Array, σ::Vararg{Array, M}) where {R, M}
    n = size(ρ, ndims(ρ))
    s = _block_shift(n)
    GC.@preserve out ρ σ begin
        po = map(pointer, values(out))
        px = map(pointer, (ρ, σ...))
        while !iszero(mask)
            b = trailing_zeros(mask)
            mask &= mask - one(mask)
            a = 1 + (b << s)
            for j in a:min(a + (1 << s) - 1, n)
                x = _dense_inputs(px, (ρ, σ...), j)
                _any_seeds_raised(fs, k, x...) && _store_all_dense!(fe, po, _outputs_in(R, _xc_derivatives_unchecked(fe, k, x...)), j)
            end
        end
    end
    return nothing
end

@inline function _point_loop_dense!(out::NamedTuple, ::Type{R}, fe, k::Val, fs::Tuple, test::Val, ρ::Array, σ::Vararg{Array, M}) where {R, M}
    n = size(ρ, ndims(ρ))
    raised = false
    GC.@preserve out ρ σ begin
        po = map(pointer, values(out))
        px = map(pointer, (ρ, σ...))
        @simd ivdep for j in Base.OneTo(n)
            x = _dense_inputs(px, (ρ, σ...), j)
            r, flag = _point_derivatives(fs, fe, k, x...)
            _store_all_dense!(fe, po, _outputs_in(R, r), j)
            raised |= flag | _point_raised(test, fs, k, x...)
        end
    end
    return raised
end

# `_point_loop_masked_checked!` through raw pointers, as in `_point_loop_dense!`, with one loop per
# block of `_any_raised` and a Bool reduction in each: a mask bit shifted by the block of each point
# inside one loop over all points keeps that loop from vectorizing.
@inline function _point_loop_masked_dense!(out::NamedTuple, ::Type{R}, fe, k::Val, fs::Tuple, ρ::Array, σ::Vararg{Array, M}) where {R, M}
    n = size(ρ, ndims(ρ))
    s = _block_shift(n)
    mask = UInt64(0)
    GC.@preserve out ρ σ begin
        po = map(pointer, values(out))
        px = map(pointer, (ρ, σ...))
        for b in 0:(cld(n, 1 << s) - 1)
            raised = false
            @simd ivdep for j in (1 + (b << s)):min((b + 1) << s, n)
                x = _dense_inputs(px, (ρ, σ...), j)
                r, flag = _point_derivatives(fs, fe, k, x...)
                _store_all_dense!(fe, po, _outputs_in(R, r), j)
                raised |= flag | _point_raised(Val(true), fs, k, x...)
            end
            mask |= UInt64(raised) << b
        end
    end
    return mask
end

# Whether every view between an array and its root, at any level, indexes its parent in bounds. A
# view out of bounds (`Base.unsafe_view`) reaches addresses outside the storage of its root, which
# the root's address range in the overlap check does not cover.
@noinline _throw_view_bounds() = throw(ArgumentError("xc: an array view lies outside its parent"))

# `N` makes Julia specialize on the number of arrays; without it the call is dynamic and allocates.
_check_views_in_bounds(xs::Vararg{AbstractArray, N}) where {N} = (all(_views_in_bounds, xs) || _throw_view_bounds(); nothing)

# The next array of the parent chain of `a`, or `nothing` when `a` is its root: when it is its own
# parent, or when its `parent` is not an `AbstractArray` (storage the checks cannot read). The
# walkers `_views_in_bounds`, `_injective` and `_root` all step through it, so they end the chain
# at the same array.
_next_parent(a) = _next_parent(a, parent(a))
_next_parent(a::T, p::T) where {T} = p === a ? nothing : p
_next_parent(a, p) = p isa AbstractArray ? p : nothing

_views_in_bounds(a) = (p = _next_parent(a); isnothing(p) || _views_in_bounds(p))
_views_in_bounds(a::Union{Array, Memory}) = true
_views_in_bounds(a::SubArray) = checkbounds(Bool, parent(a), parentindices(a)...) && _views_in_bounds(parent(a))

# Whether an output shares memory with an input or with another output, checked pair by pair. Each
# array is first resolved through `parent`, repeatedly, to its root: the array that is its own parent,
# which holds the elements of every wrapper and view above it, or the last `AbstractArray` of the
# chain when its `parent` is not an `AbstractArray`.
#
# - When both roots have a known address range, roots whose ranges do not intersect share no
#   memory. The range of an `Array` or `Memory` of a bits type is [pointer, pointer + length ·
#   elsize); that of another root of a bits type that defines `strides` and whose `pointer` is a
#   `Ptr` spans its elements' addresses as `pointer`, `strides` and the element size give them. A
#   `pointer` that throws (a `DenseArray` type that defines no conversion to `Ptr`) throws here.
#   When the ranges intersect, the pair is disjoint only if one of two exact tests proves it:
#   - both arrays are strided memory of an `Array` (the `Array` itself, or a view of an `Array`
#     indexed by integers and ranges, where every element's address follows from `pointer` and
#     `strides`) and their address spans, from the lowest to the highest address of an element, do
#     not intersect;
#   - both are views of the same `Array` object with the same number of indices, all in bounds of
#     the `Array`, and in some dimension both indices are integers or ranges of integers that select
#     disjoint sets. An `Array` stores each index in bounds at its own address, so disjoint index
#     sets select disjoint memory; an index out of bounds (`Base.unsafe_view`) may reach the
#     address of another in-bounds index. Through any other parent (a `reshape`, a
#     `PermutedDimsArray`, a view with repeated indices) several indices may reach one address, so
#     index sets prove nothing there.
#   Every other pair whose root ranges intersect counts as sharing memory. Some disjoint arrays are
#   therefore rejected: a `reshape`, `transpose`, `adjoint`, `OffsetArray` or other wrapper of one
#   part of a buffer against another part of it, and views of one `Array` whose index sets differ
#   only in dimensions indexed by vectors of integers or logical masks.
# - When either root has no known address range, the roots share memory when their `Base.dataids`
#   have a value in common. The tuples are compared directly: `Base.mightalias` answers false for
#   any isbits array, whatever memory it points to.
#
# An output overlaps itself when a view between it and its root, at any level, has an index out of
# bounds of its parent or an index that repeats a value, or when its root defines `strides` with a
# stride of zero in a dimension of length greater than one. Other wrappers are taken to map distinct
# indices to distinct elements of their parent, and other strides of a root to give distinct
# addresses. An empty array shares memory with nothing.
@noinline _throw_overlap() = throw(ArgumentError("xc: an output shares memory with an input or another output"))

function _check_no_overlap(outs::Tuple, ins::Tuple)
    _any_overlap(outs, ins) && _throw_overlap()
    return nothing
end

_any_overlap(::Tuple{}, ins::Tuple) = false
_any_overlap(outs::Tuple, ins::Tuple) =
    _self_overlaps(first(outs)) || _overlaps_any(first(outs), ins) ||
    _overlaps_any(first(outs), Base.tail(outs)) || _any_overlap(Base.tail(outs), ins)

_self_overlaps(a::AbstractArray) = !(isempty(a) || _injective(a))

# Whether distinct indices of `a` reach distinct elements of its root.
_injective(a) = (p = _next_parent(a); isnothing(p) ? _root_injective(a) : _injective(p))
_injective(a::Union{Array, Memory}) = true
function _injective(a::SubArray)
    i = parentindices(a)
    return checkbounds(Bool, parent(a), i...) && all(_injective_index, i) && _injective(parent(a))
end

# A root that defines `strides` and has a stride of zero in a dimension of length greater than one
# stores several indices at one address.
_root_injective(a) =
    !hasmethod(strides, Tuple{typeof(a)}) || all(((n, s),) -> n <= 1 || !iszero(s), zip(size(a), strides(a)))

_injective_index(i) = false
_injective_index(::Union{Integer, CartesianIndex}) = true
_injective_index(r::AbstractRange) = length(r) <= 1 || !iszero(step(r))
_injective_index(v::AbstractArray) = allunique(v)

_overlaps_any(a, ::Tuple{}) = false
_overlaps_any(a, xs::Tuple) = _overlaps(a, first(xs)) || _overlaps_any(a, Base.tail(xs))

_overlaps(a::AbstractArray, b::AbstractArray) = !(isempty(a) || isempty(b)) && _shares(a, b)

function _shares(a, b)
    ra, rb = _root(a), _root(b)
    sa, sb = _extent(ra), _extent(rb)
    (isnothing(sa) || isnothing(sb)) && return _ids_intersect(Base.dataids(ra), Base.dataids(rb))
    _spans_intersect(sa, sb) || return false
    _spans_disjoint(a, b) && return false
    return !_views_disjoint(a, b)
end

# The root of an array, reached through `parent`: the array that is its own parent, or the last
# array of the chain whose `parent` is not an `AbstractArray` (storage the check cannot read).
_root(a) = (p = _next_parent(a); isnothing(p) ? a : _root(p))
_root(a::Union{Array, Memory}) = a

_ids_intersect(x::Tuple, y::Tuple) = any(i -> any(==(i), y), x)

# The address range [lo, hi) of the storage of a root, or `nothing`: an `Array` or `Memory` of a
# bits type (`sizeof` of either is its length times its element size), or a nonempty root of a bits
# type that defines `strides` and whose `pointer` is a `Ptr`, with the element size `Base.elsize` of
# its type, or `sizeof` of its element type when the type defines no `Base.elsize`.
function _extent(a::Union{Array, Memory})
    isbitstype(eltype(a)) || return nothing
    p = UInt(pointer(a))
    return (p, p + UInt(sizeof(a)))
end
function _extent(a::AbstractArray)
    (!isempty(a) && isbitstype(eltype(a)) && hasmethod(strides, Tuple{typeof(a)})) || return nothing
    p = pointer(a)
    p isa Ptr || return nothing
    es = hasmethod(Base.elsize, Tuple{Type{typeof(a)}}) ? Base.elsize(typeof(a)) : sizeof(eltype(a))
    return _strided_span(UInt(p), size(a), strides(a), UInt(es))
end

# The address span [lo, hi) of the elements of strided `Array` memory of a bits type, or `nothing`.
_span(a) = nothing
_span(a::Array) = _extent(a)
function _span(a::SubArray{<:Any, <:Any, <:Array, <:Tuple{Vararg{Union{Int, AbstractRange{Int}}}}})
    isbitstype(eltype(a)) || return nothing
    return _strided_span(UInt(pointer(a)), size(a), strides(a), UInt(Base.elsize(parent(a))))
end

# The span [lo, hi) of the addresses of the elements of a nonempty strided array whose first
# element is at p, with element size es (bytes) and strides in elements.
function _strided_span(p::UInt, sz::Tuple, st::Tuple, es::UInt)
    lo = hi = p
    for (n, s) in zip(sz, st)
        d = UInt(n - 1) * UInt(abs(s)) * es
        s < 0 ? (lo -= d) : (hi += d)
    end
    return (lo, hi + es)
end

_spans_intersect(sa::Tuple, sb::Tuple) = sa[1] < sb[2] && sb[1] < sa[2]
function _spans_disjoint(a, b)
    sa, sb = _span(a), _span(b)
    return !(isnothing(sa) || isnothing(sb)) && !_spans_intersect(sa, sb)
end

# Whether a and b are views of the same `Array` that select disjoint index sets.
_views_disjoint(a, b) = false
function _views_disjoint(a::SubArray{<:Any, <:Any, <:Array}, b::SubArray{<:Any, <:Any, <:Array})
    ia, ib = parentindices(a), parentindices(b)
    return parent(a) === parent(b) && length(ia) == length(ib) &&
        checkbounds(Bool, parent(a), ia...) && checkbounds(Bool, parent(b), ib...) && _indices_disjoint(ia, ib)
end

# Whether index tuples of equal length select disjoint sets: disjoint in at least one dimension.
_indices_disjoint(i::Tuple{Any, Vararg}, j::Tuple{Any, Vararg}) =
    _disjoint(first(i), first(j)) || _indices_disjoint(Base.tail(i), Base.tail(j))
_indices_disjoint(::Tuple, ::Tuple) = false

const _IntIndex = Union{Integer, AbstractRange{<:Integer}}
_disjoint(i, j) = false
_disjoint(i::_IntIndex, j::_IntIndex) = isempty(intersect(_steps(i), _steps(j)))
_steps(i::Integer) = StepRange{Int, Int}(i, 1, i)
# A range of step zero selects its first value alone (none when empty).
_steps(r::AbstractRange{<:Integer}) =
    isempty(r) ? StepRange{Int, Int}(1, 1, 0) :
    iszero(step(r)) ? _steps(first(r)) : StepRange{Int, Int}(first(r), step(r), last(r))

# The inputs of point j through the pointers p of the inputs: numbers of vectors (restricted),
# columns of a 2-row ρ and a 3-row σ (polarized).
@inline _dense_inputs(p::Tuple, ::Tuple{Vector}, j) = (unsafe_load(p[1], j),)
@inline _dense_inputs(p::Tuple, ::Tuple{Vector, Vector}, j) = (unsafe_load(p[1], j), unsafe_load(p[2], j))
@inline _dense_inputs(p::Tuple, ::Tuple{Matrix}, j) = (_dense_column(p[1], Val(2), j),)
@inline _dense_inputs(p::Tuple, ::Tuple{Matrix, Matrix}, j) = (_dense_column(p[1], Val(2), j), _dense_column(p[2], Val(3), j))
@inline _dense_column(p::Ptr, ::Val{N}, j) where {N} = ntuple(t -> unsafe_load(p, N * (j - 1) + t), Val(N))

@inline _store_dense!(p::Ptr, v::Real, j) = (unsafe_store!(p, v, j); nothing)
@inline function _store_dense!(p::Ptr, v::Tuple, j)
    c = length(v)
    for t in eachindex(v)
        unsafe_store!(p, v[t], c * (j - 1) + t)
    end
    return nothing
end

@generated function _store_all_dense!(p::Tuple, r::NamedTuple{names}, j) where {names}
    return Expr(:block, Expr(:meta, :inline), (:(_store_dense!(p[$i], r.$(names[i]), j)) for i in eachindex(names))..., :(return nothing))
end

# The stores of `_store_all_dense!` for the loop functional fe. For `PBEExchange` and `B88Exchange`
# they go round robin over the fields (component t of every field before component t + 1 of any):
# their polarized outputs from order 2 hold runs of constant zeros (the derivatives that mix the two
# channels of an exchange summed over them), which stored field by field LLVM merges into a memset
# that keeps the point loop from vectorizing.
@inline _store_all_dense!(fe, p::Tuple, r::NamedTuple, j) = _store_all_dense!(p, r, j)
@inline _store_all_dense!(::Union{PBEExchange, B88Exchange}, p::Tuple, r::NamedTuple, j) = _store_round_robin_dense!(p, r, j)

@generated function _store_round_robin_dense!(p::Tuple, r::NamedTuple{names, V}, j) where {names, V}
    nc(T) = T <: Tuple ? fieldcount(T) : 0
    stores = Expr[]
    for t in 0:maximum(i -> nc(fieldtype(V, i)), eachindex(names); init = 0), i in eachindex(names)
        c = nc(fieldtype(V, i))
        if c == 0
            t == 0 && push!(stores, :(unsafe_store!(p[$i], r.$(names[i]), j)))
        elseif 1 <= t <= c
            push!(stores, :(unsafe_store!(p[$i], r.$(names[i])[$t], $c * (j - 1) + $t)))
        end
    end
    return Expr(:block, Expr(:meta, :inline), stores..., :(return nothing))
end

"""
    xc_outputs(f, Val(k), ρ)
    xc_outputs(f, Val(k), ρ, σ)

The `NamedTuple` of arrays that `xc_evaluate!` fills, allocated with `similar` so that the array
type and the point axis follow the inputs.
"""
function xc_outputs(f::AbstractFunctional, k::Val, ρ::AbstractArray, σ::Vararg{AbstractArray, M}) where {M}
    _check_axes(ρ, σ...)
    return _outputs_like(_point_type(f, k, ρ, σ...), ρ)
end

@generated function _outputs_like(::Type{NamedTuple{names, V}}, ρ::AbstractArray) where {names, V}
    fields = map(1:length(names)) do i
        t = fieldtype(V, i)
        R = t <: Tuple ? eltype(t) : t
        c = _ncomp(t)
        :(similar(ρ, $R, (Base.OneTo($c), axes(ρ, ndims(ρ)))))
    end
    return :(NamedTuple{$names}($(Expr(:tuple, fields...))))
end

@strict_exempt :noalloc xc_outputs reason = "returns newly allocated output arrays"
@strict_exempt :noalloc _outputs_like reason = "returns newly allocated output arrays"
