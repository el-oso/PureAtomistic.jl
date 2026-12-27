# The array layer: a functional evaluated at every point of an array of inputs.
#
# Restricted inputs are vectors (ρ[, σ[, τ]]). Polarized inputs are matrices with the spin on
# dimension 1: ρ and τ are 2 × n and σ is 3 × n, in the order (α, β) and (αα, αβ, ββ). An output
# field is a matrix whose first dimension has one row per component of the field (1 for a scalar
# field) and whose last axis is the point axis of the inputs.

@inline function _point(x::AbstractMatrix, j, ::Val{N}) where {N}
    i = first(axes(x, 1))
    return ntuple(t -> x[i + t - 1, j], Val(N))
end

# The restricted loads of ρ and σ and all stores of the point loop use `@inbounds`: its indices come from
# `_points(ρ)`, and `_check_axes` and `_check_out` have established beforehand that every input and
# output field has those points (and the row counts the loop reads). A bounds check in the loop is an
# early exit that keeps LLVM from vectorizing it. The polarized loads (`_point`) keep their checks:
# measured on Apple M-series, Julia 1.13, 4096 points, `@inbounds` there makes polarized pbe_x at
# order 1 slower (36.6 against 29.1 ns per point) and changes lda_x and pbe_x at orders 0 to 2 by at
# most 2%. On the tuple stores it makes polarized lda_x at order 1 faster (4.0 against 4.6 ns). The
# restricted τ load keeps its check: no measurement shows `@inbounds` there to be faster.

# The points of an input: its indices restricted, its columns polarized.
_points(x::AbstractVector) = eachindex(x)
_points(x::AbstractMatrix) = axes(x, 2)

# The inputs of point j as the arguments of `_xc_derivatives_unchecked`.
@inline _inputs(ρ::AbstractVector, j) = (@inbounds(ρ[j]),)
@inline _inputs(ρ::AbstractMatrix, j) = (_point(ρ, j, Val(2)),)
@inline _inputs(ρ::AbstractVector, σ::AbstractVector, j) = (@inbounds(ρ[j]), @inbounds(σ[j]))
@inline _inputs(ρ::AbstractMatrix, σ::AbstractMatrix, j) = (_point(ρ, j, Val(2)), _point(σ, j, Val(3)))
@inline _inputs(ρ::AbstractVector, σ::AbstractVector, τ::AbstractVector, j) = (_inputs(ρ, σ, j)..., τ[j])
@inline _inputs(ρ::AbstractMatrix, σ::AbstractMatrix, τ::AbstractMatrix, j) = (_inputs(ρ, σ, j)..., _point(τ, j, Val(2)))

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
function _check_axes(ρ::AbstractVector, σ::AbstractVector, τ::AbstractVector)
    _check_axes(ρ, σ)
    axes(ρ) == axes(τ) || _throw_axes(lazy"xc: ρ and τ must have the same axes: $(axes(ρ)) vs $(axes(τ))")
    return nothing
end
function _check_axes(ρ::AbstractMatrix, σ::AbstractMatrix, τ::AbstractMatrix)
    _check_axes(ρ, σ)
    size(τ, 1) == 2 || _throw_axes(lazy"xc: a polarized τ has two rows (α, β), got $(size(τ, 1))")
    axes(ρ, 2) == axes(τ, 2) || _throw_axes(lazy"xc: ρ and τ must have the same points: $(axes(ρ, 2)) vs $(axes(τ, 2))")
    return nothing
end
function _check_axes(ρ::AbstractArray, σ::AbstractArray, τ::AbstractArray)
    _throw_axes("xc: ρ, σ and τ must all be vectors (restricted) or all be matrices (polarized)")
end

_ncomp(::Type{<:Real}) = 1
_ncomp(::Type{T}) where {T <: Tuple} = fieldcount(T)

# The row counts of a polarized ρ and σ are checked by `_check_axes`.
_point_input_type(x::AbstractVector, ::Val) = eltype(x)
_point_input_type(x::AbstractMatrix, ::Val{N}) where {N} = NTuple{N, eltype(x)}
_point_input_types(ρ) = (_point_input_type(ρ, Val(2)),)
_point_input_types(ρ, σ) = (_point_input_type(ρ, Val(2)), _point_input_type(σ, Val(3)))
_point_input_types(ρ, σ, τ) = (_point_input_type(ρ, Val(2)), _point_input_type(σ, Val(3)), _point_input_type(τ, Val(2)))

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
    return CodeGen._check_out(names, R)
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
    return CodeGen._store_all(names)
end

# The point loops test every point as they evaluate it: the checked loop by the branch-free
# `_inputs_ok` of `f`, reduced with `&`; the dense loop by `_inputs_excess` and `_inputs_key`, merged
# and reduced with `max`, which imply `_inputs_ok` at every point where they pass. Where the test
# fails at some point, `xc_evaluate!` tests every point by `_inputs_ok` (`_all_inputs_ok`), and where
# that fails too, the points are checked again in order by `_check_inputs`, which throws at the first
# invalid one with its message. `_inputs_ok` is the negation of the throwing conditions of
# `_check_inputs`, so that pass always throws; if it does not, the two disagree and that is an error
# of the package.
@noinline function _all_inputs_ok(f, k::Val, x::Vararg{AbstractArray, N}) where {N}
    ok = true
    for j in _points(x[1])
        ok &= _inputs_ok(f, k, _inputs(x..., j)...)
    end
    return ok
end

@noinline function _throw_invalid(f, k::Val, x::Vararg{AbstractArray, N}) where {N}
    for j in _points(x[1])
        _check_inputs(f, k, _inputs(x..., j)...)
    end
    throw(ErrorException("xc: _inputs_ok rejects a point that _check_inputs accepts"))
end

"""
    xc_evaluate!(out, f, Val(k), ρ)
    xc_evaluate!(out, f, Val(k), ρ, σ)
    xc_evaluate!(out, f, Val(k), ρ, σ, τ)

Write the energy per volume of the functional `f` and its derivatives to order `k`
(`xc_derivatives`) at every point of the arrays ρ (and σ, and for a meta-GGA τ) into the arrays of
the `NamedTuple` `out`, which has exactly the fields of `xc_derivatives`. Restricted inputs are
vectors; polarized inputs are a `2 × n` matrix ρ, a `3 × n` matrix σ and a `2 × n` matrix τ with
the spin on dimension 1. Each output field is a matrix with one row per component of the field
(see `xc_derivatives`; one row for a scalar field) and the point axis of the inputs as its
columns. Mismatched axes throw a `DimensionMismatch` before any output is written. The input
points are checked as they are evaluated: an invalid input throws the `ArgumentError` of
`xc_derivatives` for the first invalid point, and
the contents of the output arrays are then unspecified (some or all points may have been written).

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
    _check_views_in_bounds(out, ρ, σ...)
    _check_no_overlap(_fields(out), (ρ, σ...))
    _inputs_pass(_evaluate_points!(out, f, k, ρ, σ...)) || _all_inputs_ok(f, k, ρ, σ...) || _throw_invalid(f, k, ρ, σ...)
    return out
end

# The point loop, after the axes and the outputs have been checked. Returns the maximum over the
# points of the loop's input test as one unsigned integer (`_merged_test`; the checked loop: 0 where
# every point passes `_inputs_ok`, 1 elsewhere) and its limit, which pass (`_inputs_pass`) where the
# test holds at every point; where they do not, the caller decides by `_all_inputs_ok`, and where a
# point is invalid the outputs are unspecified. The caller compares the maximum: in the function of
# the loop, LLVM rewrites the reduction and the comparison into a form its loop vectorizer rejects
# (the loop of pbe(Float32) then runs scalar, measured on Apple M-series), so neither function is
# inlined into the other.
@noinline _evaluate_points!(out::NamedTuple, f, k::Val, x::Vararg{AbstractArray, N}) where {N} =
    (UInt32(!_evaluate_points_checked!(out, f, k, x...)), UInt32(0))

@inline _inputs_pass((test, limit)::Tuple) = test <= limit

# The input test of the dense loop at one point as one unsigned integer of type U: the excess e (see
# `_inputs_excess`) as reinterpret(U, max(e, −L)) + L, the first key as it is, and the second key
# lowered by D = lim₂ − lim₁ (and raised to it first, so that it does not wrap around), of which the
# largest is at most L = lim₁ exactly where e ≤ 0 and each key is at most its limit lim₁, lim₂. U is
# at least as wide as e, and L < 2^(w − 1) for U of w bits, so that e + L does not wrap around (e is
# below 2^(w − 1) as well). Where no key has a limit (lim₁ = typemax(UInt64), the keys are zero), L
# is 2^(w − 2). `_merged_limits` gives L and D; it requires lim₂ ≥ lim₁, since with D = 0 a second key
# between lim₂ and lim₁ would pass.
@inline function _merged_test(e::Signed, key::Tuple, (L, D)::Tuple{U, U}) where {U <: Unsigned}
    ue = reinterpret(U, max(signed(U)(e), -signed(L))) + L
    return max(U(key[1]), max(U(key[2]), D) - D, ue)
end

@inline _merged_type(e::Signed, key::Tuple) = promote_type(typeof(key[1]), typeof(key[2]), unsigned(typeof(e)))

@inline function _merged_limits(::Type{U}, lim::Tuple) where {U <: Unsigned}
    l1, l2 = UInt64(lim[1]), UInt64(lim[2])
    l2 >= l1 || _throw_merged_limits(l1, l2)
    L = l1 == typemax(UInt64) ? one(U) << (8 * sizeof(U) - 2) : U(l1)
    return L, U(min(l2 - l1, UInt64(typemax(U))))
end

@noinline _throw_merged_limits(l1::UInt64, l2::UInt64) =
    throw(ArgumentError(lazy"xc: the second key limit $l2 of the loop's input test is below the first, $l1"))

# The result type R of the points of `f` and the functional `fe` the point loop evaluates: `f` in its
# evaluation type (`_functional_in`), converted once before the loop. The outputs of `fe` rounded to
# R are the outputs of `f`. Converting inside the loop runs the constructor of each converted
# functional at every point, and its checks (a throw) and stored logarithm (a call) keep LLVM from
# vectorizing the loop.
@inline function _loop_functional(f, k::Val, x::Vararg{AbstractArray, N}) where {N}
    R = promote_type(_number_type(f), map(eltype, x)...)
    return R, _functional_in(f, R, _evaluation_type(f, R, k))
end

# The functionals whose evaluators leave out the rule for equal channels at order 1 in the IEEE types: it costs their point loops up to 16 %
# of the time, and their mirrored entries have equal bits without it, since they come from the same operations or from products and
# two-term sums that do not depend on the order of the channels. The test "spin symmetry: the point loop at equal channels" decides: a
# functional whose entries differ there keeps the rule. That is so for
# - wb97x_d and wb97m_v, which form the opposite-spin energy from the larger and the smaller channel, by different operations (in wb97m_v
#   this is not the only step whose rounding depends on the channel);
# - lyp_c, which adds its three gradient terms from αα to ββ and takes n_σ/n of the larger channel as 1 − x_min;
# - tpss_c, at order 2, which adds the three terms of |v∇n_α − u∇n_β|² from αα to ββ (for v2sigma2 another step matters too);
# - scan_c, which uses different forms for the powers of n_σ/n of the two channels; at order 1 on aarch64 it
#   has a rule of its own that compares the densities alone (`_scan_c_mirrored`).
# The other functionals keep it because their loops are not faster at every order without it (Apple M-series), and a sum applies it to its
# terms (`_mirror_term`). scan_x is with scan_c (`_SCAN_UNRULED`).
const _EqualChannels{T} = Union{PW92Correlation{T}, VWNCorrelation{T}, VWNRPACorrelation{T}, PBECorrelation{T}, M06Exchange{T}}
@inline _ruled_fields(::_EqualChannels{<:Base.IEEEFloat}, ::Val{1}) = Val(())

# One loop over the points evaluates each point, tests its inputs (see `_throw_invalid`) and, where a
# functional that `fe` evaluates can raise a seed (`_raise_tested` is not empty), tests whether it
# raises one. The points are then evaluated at the default seeds (`_xc_derivatives_default`) and
# tested free of branches, so that the loop still vectorizes: by
# `_seeds_raised` from the inputs, or, for a functional for which `_raise_flagged` holds, by the flag
# `_xc_derivatives_default` returns. Wherever the test is false those outputs are those of
# `_xc_derivatives_unchecked`: in Float32 bit for bit for every generated functional at orders 0 to 2, and in Float64 but for the
# polarized first derivatives of hse03_xc, hse06_xc, hse12_xc, hse12s_xc and lc_wpbe_xc, of which about 1 % differ, by less than
# 2 eps, depending on the CPU. The loop runs block by block, blocks of 2^s points
# (`_block_shift`), with one reduction of the test in each: a mask bit shifted by the block of
# each point inside one loop over all points keeps that loop from vectorizing. Bit b of the mask
# the loop returns marks block b when it holds a point where the test is true. After the loop (the
# checked loop: when every input is valid), a second loop (`_raised_points_checked!`,
# `_raised_points_dense!`) tests the points of each marked block again by `_seeds_raised`, which is
# true at every point for a flagged functional, and overwrites the outputs of each point where it
# holds with those of `_xc_derivatives_unchecked`, so that the cost of a raised point is that of its
# block. Where no functional is tested the loop runs once over all points, with
# `_xc_derivatives_unchecked`.
@inline _tested_functionals(fe, k::Val, x::Vararg{AbstractArray, N}) where {N} =
    _raise_tested(fe, k, promote_type(map(eltype, x)...))

# The smallest s ≥ 6 with 64·2^s ≥ n: n points in blocks of 2^s fill at most the 64 bits of a mask,
# and a block holds at least 64 points, so that the loop over a block keeps the speed of a loop over
# all points.
@inline function _block_shift(n::Int)
    m = cld(n, 64)
    return max(6, m <= 1 ? 0 : 64 - leading_zeros(m - 1))
end

# The block shift of the point loop: `_block_shift` where functionals are tested, and one block of
# all points (2^62 is above the length of any array) where none is.
@inline _loop_shift(::Tuple{}, n::Int) = 62
@inline _loop_shift(::Tuple, n::Int) = _block_shift(n)

@inline _point_derivatives(::Tuple{}, fe, k, x::Vararg{Any, N}) where {N} = (_xc_derivatives_unchecked(fe, k, x...), false)
@inline _point_derivatives(::Tuple, fe, k, x::Vararg{Any, N}) where {N} = _xc_derivatives_default(fe, k, x...)

# The inputs at which the checked loop evaluates a point: the inputs where they are valid, and ones
# elsewhere, so that the functional is never evaluated at an input it rejects (an evaluation in a
# generic number type, `BigFloat` for one, may throw there).
@inline _valid_inputs(ok::Bool, x::Tuple) = map(v -> ifelse(ok, v, _one_like(v)), x)
@inline _one_like(v::Real) = one(v)
@inline _one_like(v::Tuple) = map(one, v)

# The point loop with checked loads; returns whether every point passes `_inputs_ok`. It is not
# inlined, so that the conversion of its result stays outside the function of the loop (see
# `_evaluate_points!`).
@noinline function _evaluate_points_checked!(out::NamedTuple, f, k::Val, ρ::AbstractArray, σ::Vararg{AbstractArray, M}) where {M}
    R, fe = _loop_functional(f, k, ρ, σ...)
    fs = _tested_functionals(fe, k, ρ, σ...)
    ok, mask = _point_loop_checked!(out, R, f, fe, k, fs, ρ, σ...)
    ok & !iszero(mask) && _raised_points_checked!(out, R, fe, k, fs, mask, ρ, σ...)
    return ok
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
        for j in a:(a + min((1 << s) - 1, last(pts) - a))
            x = _inputs(ρ, σ..., j)
            _any_seeds_raised(fs, k, x...) && _store_all!(out, _outputs_in(R, _xc_derivatives_unchecked(fe, k, x...)), j)
        end
    end
    return nothing
end

# Whether every point passes `_inputs_ok` of `f`, and the mask of the blocks that hold a point where
# the flag of `_xc_derivatives_default` or the test `_any_inputs_raised` holds.
@inline function _point_loop_checked!(out::NamedTuple, ::Type{R}, f, fe, k::Val, fs::Tuple, ρ::AbstractArray, σ::Vararg{AbstractArray, M}) where {R, M}
    pts = _points(ρ)
    s = _loop_shift(fs, length(pts))
    ok = true
    mask = UInt64(0)
    for b in 0:(cld(length(pts), 1 << s) - 1)
        raised = false
        a = first(pts) + (b << s)
        for j in a:(a + min((1 << s) - 1, last(pts) - a))
            x = _inputs(ρ, σ..., j)
            okj = _inputs_ok(f, k, x...)
            xv = _valid_inputs(okj, x)
            r, flag = _point_derivatives(fs, fe, k, xv...)
            _store_all!(out, _outputs_in(R, r), j)
            ok &= okj
            raised |= flag | _any_inputs_raised(fs, k, xv...)
        end
        mask |= UInt64(raised) << b
    end
    return ok, mask
end

"""
    @interleave count @simd ivdep for ... end

Expand the `@simd ivdep` loop with LLVM's interleave count `count` (a `Val{1}`, `Val{2}`, `Val{4}` or `Val{8}`)
in its loop metadata; `Val{1}` leaves the loop as `@simd ivdep` emits it. The count is a type, so
the branches fold at compile time.
"""
macro interleave(count, loop)
    return CodeGen._interleave(__module__, count, loop)
end

# The vector width in bits of the host's instruction-set level: 512 with AVX-512, 256 with AVX2, and
# 128 otherwise (NEON on aarch64). The interleave count below distinguishes only 128 from wider. It
# is read from the host CPU when the package is compiled, so that the count is a compile-time
# constant of each loop; a package image used on another CPU keeps the value it was compiled with,
# which changes the speed of the loops, not their results.
function _vector_bits(arch::Symbol, isa)
    arch === :x86_64 || return 128
    levels = Base.BinaryPlatforms.arch_march_isa_mapping["x86_64"]
    any(p -> p.first == "avx512" && isa >= p.second, levels) && return 512
    any(p -> p.first == "avx2" && isa >= p.second, levels) && return 256
    return 128
end

_vector_bits() = _vector_bits(Sys.ARCH, Sys.ARCH === :x86_64 ? Base.BinaryPlatforms.CPUID.cpu_isa() : nothing)

const _VECTOR_BITS = _vector_bits()

# The interleave count of the point loops: `_narrow_interleave` on 128-bit vectors, `_wide_interleave`
# on wider ones.
_interleave_count(f, k::Val, ρ::Array) = _interleave_count(_VECTOR_BITS, f, k, ρ)

function _interleave_count(bits::Integer, f, ::Val{K}, ::Array{<:Any, N}) where {K, N}
    bits <= 128 && return _narrow_interleave(f, Val(K))
    return _wide_interleave(f, Val(K), Val(N))
end

# The count on 128-bit vectors: 4 at orders 0 and 1, none above. A kernel whose measured speed differs
# adds a more specific method.
_narrow_interleave(f, ::Val{K}) where {K} = Val(K <= 1 ? 4 : 1)

# The count on vectors wider than 128 bits, by the order K and the number of density components N
# (1 restricted, 2 polarized): 4 divided by the kernel size, at least 1, where the size is the order
# plus one, times N for a composite functional. The smallest kernels take four chains, the next size
# two, and larger ones the loop as the vectorizer emits it: more chains slow the larger composite
# kernels. A kernel whose measured speed differs adds a more specific method.
_wide_interleave(f, ::Val{K}, ::Val{N}) where {K, N} = Val(max(4 ÷ ((K + 1) * (f isa XC ? N : 1)), 1))

"""
    @marked name @simd ivdep for ... end

Expand the `@simd ivdep` loop and add the entry `!{!"purexc.<name>"}` to its loop metadata. No LLVM
pass reads this entry; the vectorized loop keeps it, which lets the code-shape tests
(`test/codeshape_tests.jl`) tell that loop apart from the others of its function in the optimized IR.
The name `chunk` also adds the hint `llvm.loop.vectorize.enable`, which makes LLVM vectorize the loop
where its cost model prefers the scalar one. With every other name the code is that of the plain loop.
"""
macro marked(name::Symbol, loop)
    return CodeGen._marked(__module__, name, loop)
end

# The dense point loop: inputs and outputs are `Array`s of IEEE floats, read and written through
# raw pointers under `@simd ivdep`, which lets LLVM vectorize the polarized loop (its checked loads
# keep it scalar). The iterations are independent: `_check_no_overlap` has established that no
# output shares memory with an input or with another output. Every index is in range: `_check_axes`
# and `_check_out` have established that restricted inputs are vectors, a polarized ρ and τ have 2
# rows and σ 3, and each output field has `c` rows (its number of components), all over the same
# n = size(ρ, ndims(ρ)) points; an `Array` stores column j of a c-row matrix at the linear indices
# c(j − 1) + 1 to c·j (the loop indexes from 1, as every `Array` does). The functional is evaluated
# at every point as loaded, valid or not, in the point loop and in the raised-point pass: at the
# IEEE types its kernels return a value at any input, and the call throws after the loop.
@noinline function _evaluate_points!(
        out::NamedTuple{names, <:Tuple{Vararg{Matrix{<:Base.IEEEFloat}}}}, f, k::Val,
        ρ::Array{<:Base.IEEEFloat}, σ::Vararg{Array{<:Base.IEEEFloat}, M}
    ) where {names, M}
    _require_one_based_indexing(out, ρ, σ...)
    R, fe = _loop_functional(f, k, ρ, σ...)
    fs = _tested_functionals(fe, k, ρ, σ...)
    test, limit, mask = _point_loop_dense!(out, R, f, fe, k, fs, ρ, σ...)
    iszero(mask) && return test, limit
    if _any_raised_scalar(fs, k, typeof(first(_zero_inputs((ρ, σ...)))))
        _raised_points_fused!(out, R, fe, k, fs, mask, ρ, σ...)
    else
        _raised_points_dense!(out, R, fe, k, fs, mask, ρ, σ...)
    end
    return test, limit
end

# The number of points of a chunk of `_raised_points_dense!`. Its buffers, which do not escape, stay
# on the stack below 2 KiB each (Julia 1.13 allocates a `Memory` of 2 KiB on the heap).
const _RAISED_CHUNK = 256

# `_raised_points_checked!` through raw pointers, as in `_point_loop_dense!`, chunk by chunk of
# `_RAISED_CHUNK` points of each marked block, in four steps.
#
# 1. A loop over the chunk writes to a byte buffer, for each point, whether `_seeds_raised` holds
#    (bit 0) and whether `_raised_split_possible` does (bit 2), and counts both
#    (`_any_seeds_raised_split`). It vectorizes.
# 2. Unless `_seeds_raised` holds at every point, a scalar loop writes the offsets in the chunk of
#    the points where it holds to an `Int32` buffer.
# 3. A loop over the points where bit 2 holds writes `_raised_split` to bit 1; then a scalar loop
#    evaluates the points where bit 1 holds by `_xc_derivatives_unchecked` and keeps the offsets of
#    the others. Each point is evaluated once.
# 4. A loop evaluates the remaining points by `_xc_derivatives_raised`, which has no branch, so that
#    it vectorizes: over the chunk itself where every point is in it (contiguous loads and stores
#    cost less than gathered ones), and over the gathered offsets otherwise.
#
# The scalar evaluation loops are functions of their own: inside `_raised_points_dense!`, LLVM
# compiles the same loop 3.5 ns per point slower for mpw91_x at order 0 in Float64 (measured). The
# offsets are distinct, so the iterations are independent (`ivdep`). The buffers are read and
# written through pointers: a checked index into a buffer, which `--check-bounds=yes` imposes even
# under `@inbounds`, keeps a `BoundsError` path that holds it, and Julia then allocates it on the
# heap (1088 bytes per call, measured), where `xc_evaluate!` allocates nothing. The evaluation
# loops carry `@marked chunk` and `@marked gathered` for the code-shape tests. Two choices keep the
# loop over gathered points vectorized at the full register width (measured on Apple M-series,
# Julia 1.13): the offsets are `Int32`, since LLVM caps the vector width by the widest type the
# loop loads, and `Int` offsets halve it for Float32; and the stores are those of
# `_store_round_robin_dense!`, one per component at a constant offset, since with the loop of
# `_store_dense!` over a tuple field the loop stays scalar (polarized lyp_c at order 1).
@noinline function _raised_points_dense!(out::NamedTuple, ::Type{R}, fe, k::Val, fs::Tuple, mask::UInt64, ρ::Array, σ::Vararg{Array, M}) where {R, M}
    n = size(ρ, ndims(ρ))
    s = _block_shift(n)
    x = (ρ, σ...)
    X = typeof(first(_zero_inputs(x)))
    split = _any_may_raised_split(fs, k, X)
    idx = Memory{Int32}(undef, _RAISED_CHUNK)
    code = Memory{UInt8}(undef, _RAISED_CHUNK)
    splits = Memory{Int32}(undef, _RAISED_CHUNK)
    GC.@preserve out ρ σ idx code splits begin
        po = _pointers(_fields(out))
        px = map(pointer, x)
        pidx = pointer(idx)
        pc = pointer(code)
        psplit = pointer(splits)
        while !iszero(mask)
            b = trailing_zeros(mask)
            mask &= mask - one(mask)
            a = 1 + (b << s)
            e = min(a + (1 << s) - 1, n)
            for c in a:_RAISED_CHUNK:e
                l = min(_RAISED_CHUNK, e - c + 1)
                m = 0
                nq = 0
                @simd ivdep for i in Base.OneTo(l)
                    r, p = _any_seeds_raised_split(fs, k, _dense_inputs(px, x, c + i - 1)...)
                    p &= split & r
                    unsafe_store!(pc, UInt8(r) | (UInt8(p) << 2), i)
                    m += r
                    nq += p
                end
                whole = m == l
                if !whole
                    q = 0
                    for i in Base.OneTo(l)
                        unsafe_store!(pidx, (i - 1) % Int32, q + 1)
                        q += unsafe_load(pc, i) & 0x01
                    end
                end
                np = 0
                if !iszero(nq)
                    z = 0
                    for t in Base.OneTo(m)
                        o = whole ? (t - 1) % Int32 : unsafe_load(pidx, t)
                        unsafe_store!(psplit, o, z + 1)
                        z += (unsafe_load(pc, Int(o) + 1) >> 2) & 0x01
                    end
                    @simd ivdep for t in Base.OneTo(z)
                        o = Int(unsafe_load(psplit, t))
                        r = _any_raised_split(fs, k, _dense_inputs(px, x, c + o)...)
                        unsafe_store!(pc, 0x01 | (UInt8(r) << 1), o + 1)
                        np += r
                    end
                end
                if !iszero(np)
                    if np == l
                        _unchecked_points!(po, px, x, R, fe, k, c, l)
                        continue
                    else
                        q = 0
                        z = 0
                        for t in Base.OneTo(m)
                            o = whole ? (t - 1) % Int32 : unsafe_load(pidx, t)
                            sp = (unsafe_load(pc, Int(o) + 1) >> 1) & 0x01
                            unsafe_store!(pidx, o, q + 1)
                            unsafe_store!(psplit, o, z + 1)
                            q += 1 - sp
                            z += sp
                        end
                        _unchecked_points!(po, px, x, R, fe, k, c, psplit, z)
                        whole = false
                        m = q
                    end
                end
                if whole
                    @marked chunk @simd ivdep for j in c:(c + l - 1)
                        _raised_point!(po, px, x, R, fe, k, j)
                    end
                else
                    @marked gathered @simd ivdep for t in Base.OneTo(m)
                        _raised_point!(po, px, x, R, fe, k, c + Int(unsafe_load(pidx, t)))
                    end
                end
            end
        end
    end
    return nothing
end

# The raised pass where `_raised_scalar` holds for a tested functional, whose evaluation stays
# scalar: one loop per marked block tests each point and evaluates it by
# `_xc_derivatives_unchecked` where `_seeds_raised` holds. The test then costs little beside the
# evaluation, while a pass of its own costs it in full (mpw2plyp at order 1 in Float64: 3.7 ns per
# point, of 101.8 for the loop, measured).
@noinline function _raised_points_fused!(out::NamedTuple, ::Type{R}, fe, k::Val, fs::Tuple, mask::UInt64, ρ::Array, σ::Vararg{Array, M}) where {R, M}
    n = size(ρ, ndims(ρ))
    s = _block_shift(n)
    GC.@preserve out ρ σ begin
        po = _pointers(_fields(out))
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

# The outputs of `_xc_derivatives_unchecked` at the l points from c, and at the z offsets from c at
# `pidx`.
@noinline function _unchecked_points!(po::Tuple, px::Tuple, x::Tuple, ::Type{R}, fe, k::Val, c::Int, l::Int) where {R}
    for j in c:(c + l - 1)
        _store_all_dense!(fe, po, _outputs_in(R, _xc_derivatives_unchecked(fe, k, _dense_inputs(px, x, j)...)), j)
    end
    return nothing
end
@noinline function _unchecked_points!(po::Tuple, px::Tuple, x::Tuple, ::Type{R}, fe, k::Val, c::Int, pidx::Ptr{Int32}, z::Int) where {R}
    for t in Base.OneTo(z)
        j = c + Int(unsafe_load(pidx, t))
        _store_all_dense!(fe, po, _outputs_in(R, _xc_derivatives_unchecked(fe, k, _dense_inputs(px, x, j)...)), j)
    end
    return nothing
end

# Stores the outputs of `_xc_derivatives_raised` at point j.
@inline function _raised_point!(po::Tuple, px::Tuple, x::Tuple, ::Type{R}, fe, k::Val, j::Int) where {R}
    _store_round_robin_dense!(po, _outputs_in(R, _xc_derivatives_raised(fe, k, _dense_inputs(px, x, j)...)), j)
    return nothing
end

# `_point_loop_checked!` through raw pointers, with the input test `_inputs_excess` and
# `_inputs_key` merged into one unsigned integer (`_merged_test`) and reduced by `max`, so that the
# loop carries one reduction for it: three reductions (the excess and two keys) make the loop of
# b3lyp at order 2 about 18 % slower on x86 (AVX-512). The maximum starts at 0 in the type of the
# test at zero inputs, so that its type does not change in the loop. The raised test is reduced as
# an integer, `|` of 0 and 1, and each block runs over `Base.OneTo` of its length. The block loop
# carries the same interleave hint as the loop below (see `_interleave_count`).
@inline function _point_loop_dense!(out::NamedTuple, ::Type{R}, f, fe, k::Val, fs::Tuple, ρ::Array, σ::Vararg{Array, M}) where {R, M}
    n = size(ρ, ndims(ρ))
    s = _loop_shift(fs, n)
    z = _zero_inputs((ρ, σ...))
    U = _merged_type(_inputs_excess(f, k, z...), _inputs_key(f, k, z...))
    limits = _merged_limits(U, _inputs_key_limit(f, k, z...))
    test = zero(U)
    mask = UInt64(0)
    GC.@preserve out ρ σ begin
        po = _pointers(_fields(out))
        px = map(pointer, (ρ, σ...))
        for b in 0:(cld(n, 1 << s) - 1)
            raised = UInt32(0)
            a = b << s
            @interleave _interleave_count(fe, k, ρ) @simd ivdep for i in Base.OneTo(min(1 << s, n - a))
                j = a + i
                x = _dense_inputs(px, (ρ, σ...), j)
                r, flag = _point_derivatives(fs, fe, k, x...)
                _store_all_dense!(fe, po, _outputs_in(R, r), j)
                test = max(test, _merged_test(_inputs_excess(f, k, x...), _inputs_key(f, k, x...), limits))
                raised |= UInt32(flag | _any_inputs_raised(fs, k, x...))
            end
            mask |= UInt64(raised) << b
        end
    end
    return test, limits[1], mask
end

# Where no functional is tested, one loop over all points with no block structure: an outer loop over
# blocks around it slows the loop of b88_x by about 15 % (Apple M-series).
@inline function _point_loop_dense!(out::NamedTuple, ::Type{R}, f, fe, k::Val, fs::Tuple{}, ρ::Array, σ::Vararg{Array, M}) where {R, M}
    n = size(ρ, ndims(ρ))
    z = _zero_inputs((ρ, σ...))
    U = _merged_type(_inputs_excess(f, k, z...), _inputs_key(f, k, z...))
    limits = _merged_limits(U, _inputs_key_limit(f, k, z...))
    test = zero(U)
    GC.@preserve out ρ σ begin
        po = _pointers(_fields(out))
        px = map(pointer, (ρ, σ...))
        @interleave _interleave_count(fe, k, ρ) @simd ivdep for j in Base.OneTo(n)
            x = _dense_inputs(px, (ρ, σ...), j)
            _store_all_dense!(fe, po, _outputs_in(R, _xc_derivatives_unchecked(fe, k, x...)), j)
            test = max(test, _merged_test(_inputs_excess(f, k, x...), _inputs_key(f, k, x...), limits))
        end
    end
    return test, limits[1], UInt64(0)
end

# Whether every view between an array and its root, at any level, indexes its parent in bounds. A
# view out of bounds (`Base.unsafe_view`) reaches addresses outside the storage of its root, which
# the root's address range in the overlap check does not cover.
@noinline _throw_view_bounds() = throw(ArgumentError("xc: an array view lies outside its parent"))

# `N` makes Julia specialize on the number of arrays; without it the call is dynamic and allocates.
_check_views_in_bounds(xs::Vararg{AbstractArray, N}) where {N} = (all(_views_in_bounds, xs) || _throw_view_bounds(); nothing)
# The outputs are checked apart from the inputs: restricted ones are of two types, and `all` over a mixed tuple
# of that length (20 outputs of a meta-GGA at order 3) is a dynamic call.
function _check_views_in_bounds(out::NamedTuple, xs::Vararg{AbstractArray, N}) where {N}
    all(_views_in_bounds, _fields(out)) || _throw_view_bounds()
    return _check_views_in_bounds(xs...)
end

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

# A tuple of more than 32 outputs (the 35 of a meta-GGA at order 4) is split in halves: `Base.tail` and
# a splat of a tuple that long are not inferred.
_any_overlap(outs::Tuple, ins::Tuple) = _any_overlap(Val(length(outs) > 32), outs, ins)
_any_overlap(::Val{false}, ::Tuple{}, ins::Tuple) = false
_any_overlap(::Val{false}, outs::Tuple, ins::Tuple) =
    _self_overlaps(first(outs)) || _overlaps_any(first(outs), ins) ||
    _overlaps_any(first(outs), Base.tail(outs)) || _any_overlap(Base.tail(outs), ins)
function _any_overlap(::Val{true}, outs::Tuple, ins::Tuple)
    h = length(outs) ÷ 2
    a = ntuple(i -> outs[i], Val(h))
    b = ntuple(i -> outs[h + i], Val(length(outs) - h))
    return _any_overlap(a, ins) || _any_overlap(b, ins) || any(x -> _overlaps_any(x, b), a)
end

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
# columns of a 2-row ρ, a 3-row σ and a 2-row τ (polarized).
@inline _dense_inputs(p::Tuple, ::Tuple{Vector}, j) = (unsafe_load(p[1], j),)
@inline _dense_inputs(p::Tuple, ::Tuple{Vector, Vector}, j) = (unsafe_load(p[1], j), unsafe_load(p[2], j))
@inline _dense_inputs(p::Tuple, ::Tuple{Matrix}, j) = (_dense_column(p[1], Val(2), j),)
@inline _dense_inputs(p::Tuple, ::Tuple{Matrix, Matrix}, j) = (_dense_column(p[1], Val(2), j), _dense_column(p[2], Val(3), j))
@inline _dense_inputs(p::Tuple, ::Tuple{Vector, Vector, Vector}, j) = (unsafe_load(p[1], j), unsafe_load(p[2], j), unsafe_load(p[3], j))
@inline _dense_inputs(p::Tuple, ::Tuple{Matrix, Matrix, Matrix}, j) =
    (_dense_column(p[1], Val(2), j), _dense_column(p[2], Val(3), j), _dense_column(p[3], Val(2), j))
@inline _dense_inputs(p::Tuple, ::NTuple{4, Vector}, j) = (unsafe_load(p[1], j), unsafe_load(p[2], j), unsafe_load(p[3], j), unsafe_load(p[4], j))
@inline _dense_inputs(p::Tuple, ::NTuple{4, Matrix}, j) =
    (_dense_column(p[1], Val(2), j), _dense_column(p[2], Val(3), j), _dense_column(p[3], Val(2), j), _dense_column(p[4], Val(2), j))

# Zeros of the types `_dense_inputs` returns for the arrays x.
@inline _zero_inputs(x::Tuple{Vector}) = (zero(eltype(x[1])),)
@inline _zero_inputs(x::Tuple{Vector, Vector}) = (zero(eltype(x[1])), zero(eltype(x[2])))
@inline _zero_inputs(x::NTuple{4, Vector}) = map(zero ∘ eltype, x)
@inline _zero_inputs(x::NTuple{4, Matrix}) = map((a, m) -> ntuple(_ -> zero(eltype(a)), m), x, (Val(2), Val(3), Val(2), Val(2)))
@inline _zero_inputs(x::Tuple{Matrix}) = (ntuple(_ -> zero(eltype(x[1])), Val(2)),)
@inline _zero_inputs(x::Tuple{Matrix, Matrix}) = (ntuple(_ -> zero(eltype(x[1])), Val(2)), ntuple(_ -> zero(eltype(x[2])), Val(3)))
@inline _zero_inputs(x::Tuple{Vector, Vector, Vector}) = (zero(eltype(x[1])), zero(eltype(x[2])), zero(eltype(x[3])))
@inline _zero_inputs(x::Tuple{Matrix, Matrix, Matrix}) = (_zero_inputs((x[1], x[2]))..., ntuple(_ -> zero(eltype(x[3])), Val(2)))
# The outputs of a named tuple of more than 32 fields (the 35 of a meta-GGA at order 4) are handled
# through `ntuple`: `values` of such a named tuple, `map` over such a tuple and a splat of it are not
# inferred. Shorter ones use `values`, `map` and splats.
@inline _long(::NamedTuple{names}) where {names} = Val(length(names) > 32)
@inline _fields(out::NamedTuple) = _fields(_long(out), out)
@inline _fields(::Val{false}, out::NamedTuple) = values(out)
@inline _fields(::Val{true}, out::NamedTuple) = ntuple(i -> getfield(out, i), Val(nfields(out)))
@inline _pointers(t::Tuple) = _pointers(Val(length(t) > 32), t)
@inline _pointers(::Val{false}, t::Tuple) = map(pointer, t)
@inline _pointers(::Val{true}, t::Tuple) = ntuple(i -> pointer(t[i]), Val(length(t)))
@inline _require_one_based_indexing(out::NamedTuple, xs::Vararg{AbstractArray, N}) where {N} = _require_one_based_indexing(_long(out), out, xs...)
@inline _require_one_based_indexing(::Val{false}, out::NamedTuple, xs::Vararg{AbstractArray, N}) where {N} = Base.require_one_based_indexing(values(out)..., xs...)
@inline function _require_one_based_indexing(::Val{true}, out::NamedTuple, xs::Vararg{AbstractArray, N}) where {N}
    foreach(Base.require_one_based_indexing, _fields(out))
    return Base.require_one_based_indexing(xs...)
end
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
    return CodeGen._store_all_dense(names)
end

# The stores of `_store_all_dense!` for the loop functional fe. For `PBEExchange`, `B88Exchange`,
# `MPW91Exchange`, `TPSSExchange`, `WB97XD` and `WB97MV`, and an XC with a term that needs it
# (`_round_robin_stores`), they go round robin over the fields (component t of every field before
# component t + 1 of any): their polarized outputs hold runs of constant zeros (the derivatives that mix
# the two channels of an exchange summed over them, or that belong to σαβ, on which the ωB97 functionals
# do not depend), which stored field by field LLVM merges into a memset that keeps the point loop from
# vectorizing.
@inline _store_all_dense!(fe, p::Tuple, r::NamedTuple, j) = _store_all_dense!(Val(_round_robin_stores(fe)), p, r, j)
@inline _store_all_dense!(::Val{false}, p::Tuple, r::NamedTuple, j) = _store_all_dense!(p, r, j)
@inline _store_all_dense!(::Val{true}, p::Tuple, r::NamedTuple, j) = _store_round_robin_dense!(p, r, j)

_round_robin_stores(f) = false
_round_robin_stores(::Union{PBEExchange, B88Exchange, MPW91Exchange, TPSSExchange, WB97XD, WB97MV}) = true

@generated function _store_round_robin_dense!(p::Tuple, r::NamedTuple{names, V}, j) where {names, V}
    return CodeGen._store_round_robin_dense(names, V)
end

"""
    xc_outputs(f, Val(k), ρ)
    xc_outputs(f, Val(k), ρ, σ)
    xc_outputs(f, Val(k), ρ, σ, τ)

The `NamedTuple` of arrays that `xc_evaluate!` fills, allocated with `similar` so that the array
type and the point axis follow the inputs.
"""
function xc_outputs(f::AbstractFunctional, k::Val, ρ::AbstractArray, σ::Vararg{AbstractArray, M}) where {M}
    _check_axes(ρ, σ...)
    return _outputs_like(_point_type(f, k, ρ, σ...), ρ)
end

@generated function _outputs_like(::Type{NamedTuple{names, V}}, ρ::AbstractArray) where {names, V}
    return CodeGen._outputs_like(names, V, _ncomp)
end
