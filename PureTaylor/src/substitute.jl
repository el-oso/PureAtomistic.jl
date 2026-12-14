# The loop form of `substitute`. Every series of the unrolled form (the nilpotent parts hᵢ, the
# monomials and the partial sums) has its own mask; here each one is held in a scratch array: hᵢ and
# the monomials in the layout of their own mask, the partial sum in the layout of the mask of the
# result, where the entries outside the mask of a partial sum are zero. Each step performs the
# arithmetic of the corresponding unrolled statement on the entries of its masks, in the same
# order; the products are those of `_mul_into!`, which leave out the products of a block of exact
# zeros with a block of finite numbers (the coefficients of a monomial of degree d below degree d
# are such zeros), so a zero coefficient may differ in its sign from the unrolled form.

# For each variable i of E, the mask of the nilpotent part hᵢ = u[i] - value(u[i]), or -1 when
# variable i does not enter: u[i] is a plain number, or E does not depend on variable i.
function _substitute_masks(N, M, u)
    return ntuple(N) do i
        P = u.parameters[i]
        P <: Taylor && isodd(M >> (i - 1)) ? P.parameters[3] : -1
    end
end

# The steps of the loop form of `substitute`, computed when the method is generated, or `nothing`
# when the result is the constant term alone. Fields:
#   h      (i, offset) for each hᵢ: copy hᵢ to the scratch entries offset + 1:offset + length;
#   steps  (1, v, out, a, b, …): the product of the monomials at offsets a and b, of the masks
#          `products[v]`, written at offset out; (2, v, m, j, D, A, …): the term
#          _scale_from(monomial, E.c[j], D) of the monomial at offset m, of the mask and kind
#          `terms[v]`, added to the partial sum of mask A (see `_substitute_term!`); or
#          (3, v, a, b, j, D, A, …): both, for the product of the monomials at offsets a and b, of
#          the disjoint masks and the kind `outers[v]`, when the term is its only use;
#   S      the scratch entries for hᵢ and the monomials (the partial sum follows them);
#   Mall, Lall  the mask and the length of the result.
function _substitute_plan(N, K, M, N2, umasks)
    len(mask) = binomial(count_ones(mask) + K, K)
    mmask = Int[]
    ops = Tuple[]
    hid = map(1:N) do i
        umasks[i] < 0 && return 0
        push!(mmask, umasks[i])
        push!(ops, (:h, length(mmask), i))
        return length(mmask)
    end
    # The monomials of the unrolled form, by the same recursion.
    memo = Dict{NTuple{N, Int}, Int}()
    function mono(α)
        haskey(memo, α) && return memo[α]
        i = findlast(>(0), α)
        power = ntuple(k -> k == i ? α[i] : 0, N)
        if α == power
            α[i] == 1 && return memo[α] = hid[i]
            a = mono(power .- ntuple(k -> k == i, N))
            b = hid[i]
        else
            a = mono(α .- power)
            b = mono(power)
        end
        push!(mmask, mmask[a] | mmask[b])
        push!(ops, (:p, length(mmask), a, b))
        return memo[α] = length(mmask)
    end
    for (j, α) in enumerate(stored_indices(Val(N), Val(K), Val(M)))
        j == 1 && continue
        any(i -> α[i] > 0 && iszero(hid[i]), 1:N) && continue
        push!(ops, (:t, mono(α), j, sum(α)))
    end
    termops = filter(op -> op[1] === :t, ops)
    isempty(termops) && return nothing
    Mall = reduce(|, (mmask[op[2]] for op in termops))
    idxw = stored_indices(Val(N2), Val(K), Val(Mall))

    # Scratch offsets: a monomial's entries are reused, by one of the same length, after its last use.
    operands(op) = op[1] === :p ? (op[3], op[4]) : op[1] === :t ? (op[2],) : ()
    last = Dict{Int, Int}()
    for (s, op) in enumerate(ops), id in operands(op)
        last[id] = s
    end
    free = Dict{Int, Vector{Int}}()
    top = 0
    offset = Dict{Int, Int}()
    function alloc(id)
        n = len(mmask[id])
        pool = get!(free, n, Int[])
        if isempty(pool)
            offset[id] = top
            top += n
        else
            offset[id] = pop!(pool)
        end
        return offset[id]
    end
    release(id, s) = get(last, id, 0) <= s && push!(free[len(mmask[id])], offset[id])

    products, terms, outers = Tuple{Int, Int}[], Tuple{Int, Int}[], Tuple{Int, Int, Int}[]
    variant(list, key) = something(findfirst(==(key), list), (push!(list, key); length(list)))

    h = Tuple{Int, Int}[]
    steps = NTuple{8, Int}[]
    A = 0
    # The kind of a term of mask B (see `_substitute_term!`): 0, the first; 1, every coefficient
    # within the partial sum (B ⊆ A); 2, some within it and some not.
    kind(B) = iszero(A) ? 0 : iszero(B & ~A) ? 1 : 2
    s = 0
    while s < length(ops)
        s += 1
        op = ops[s]
        if op[1] === :h
            push!(h, (op[3], alloc(op[2])))
            release(op[2], s)
        elseif op[1] === :p
            id, a, b = op[2], op[3], op[4]
            Ma, Mb = mmask[a], mmask[b]
            if iszero(Ma & Mb) && s < length(ops) && ops[s + 1][1] === :t && ops[s + 1][2] == id && last[id] == s + 1
                # A product of factors over disjoint variables whose only use is the next term.
                _, _, j, D = ops[s + 1]
                push!(steps, (3, variant(outers, (Ma, Mb, kind(Ma | Mb))), offset[a], offset[b], j, D, A, 0))
                A |= Ma | Mb
                release(a, s)
                a == b || release(b, s)
                s += 1
                continue
            end
            out = alloc(id)
            push!(steps, (1, variant(products, (Ma, Mb)), out, offset[a], offset[b], 0, 0, 0))
            release(a, s)
            a == b || release(b, s)
            release(id, s)
        else
            m, j, D = op[2], op[3], op[4]
            B = mmask[m]
            push!(steps, (2, variant(terms, (B, kind(B))), offset[m], j, D, A, 0, 0))
            A |= B
            release(m, s)
        end
    end
    # The kernels read and write the scratch entries of these offsets without bounds checks (see
    # `_lane_step`): every series lies within the S entries before the partial sum.
    all(((i, o),) -> o + len(umasks[i]) <= top, h) && all(o -> 0 <= o <= top, values(offset)) &&
        all(id -> offset[id] + len(mmask[id]) <= top, keys(offset)) ||
        error("PureTaylor: inconsistent substitute plan")
    return (;
        h = Tuple(h), steps = Tuple(steps), products = Tuple(products), terms = Tuple(terms), outers = Tuple(outers),
        S = top, Mall, Lall = length(idxw),
    )
end

# The body of `substitute`: the loop form `_substitute_loop` when `loop` is true and the result or
# `E` has more than `_UNROLL_MAX` coefficients, otherwise the unrolled form.
function _substitute_body(N, K, M, L, u, loop)
    # The number of new variables, from the Taylor elements of `u`; they must agree.
    news = unique(P.parameters[1] for P in u.parameters if P <: Taylor)
    length(news) == 1 ||
        return :(throw(ArgumentError($("PureTaylor: substitute needs at least one Taylor number in u, all over the same number of variables; got $(Tuple(news))"))))
    N2 = only(news)
    if loop
        plan = _substitute_plan(N, K, M, N2, _substitute_masks(N, M, u))
        if !isnothing(plan) && (_use_loop(L) || _use_loop(plan.Lall))
            return Expr(:block, Expr(:meta, :noinline), :(_substitute_loop(E, u)))
        end
    end
    body = Expr(:block, Expr(:meta, :inline))
    # h[i]: the nilpotent part of u[i], or nothing for a plain number (its increment is zero).
    h = map(1:N) do i
        u.parameters[i] <: Taylor && isodd(M >> (i - 1)) || return nothing
        s = Symbol(:h, i)
        push!(body.args, :($s = u[$i] - value(u[$i])))
        return s
    end
    # Each monomial Π hᵢ^αᵢ is built once: a power of one variable from the next lower power, any
    # other monomial as the monomial without its last variable times that variable's power.
    monomials = Dict{NTuple{N, Int}, Symbol}()
    function monomial(α)
        haskey(monomials, α) && return monomials[α]
        i = findlast(>(0), α)
        power = ntuple(k -> k == i ? α[i] : 0, N)
        if α == power
            α[i] == 1 && return monomials[α] = h[i]
            rhs = :($(monomial(power .- ntuple(k -> k == i, N))) * $(h[i]))
        else
            rhs = :($(monomial(α .- power)) * $(monomial(power)))
        end
        s = Symbol(:m_, join(α, '_'))
        push!(body.args, :($s = $rhs))
        return monomials[α] = s
    end
    # The sum, one fresh name per partial sum so that each has a single type.
    acc = nothing
    for (j, α) in enumerate(stored_indices(Val(N), Val(K), Val(M)))
        j == 1 && continue
        any(i -> α[i] > 0 && isnothing(h[i]), 1:N) && continue
        term = :(_scale_from($(monomial(α)), E.c[$j], Val($(sum(α)))))
        s = Symbol(:s_, j)
        push!(body.args, :($s = $(isnothing(acc) ? term : :($acc + $term))))
        acc = s
    end
    push!(body.args, isnothing(acc) ? :(constant(Val($N2), Val(K), E.c[1])) : :($acc + E.c[1]))
    return body
end

"""
    substitute(E::Taylor{N,K}, u)

Change of variables. `E` is a series whose `N` variables are increments of `N` quantities; `u[i]` is the
`i`-th quantity as a `Taylor{N2,K}` over new variables, or a plain number for a quantity that does not
change. At least one `u[i]` is a `Taylor`, and all of them have the same `N2`. The result is
`Σ_α c_α · Π_i (u[i] - value(u[i]))^α_i` over the coefficients `c_α` of `E`, a `Taylor{N2,K}` over
the new variables. The values of `u` are not used: `E` is taken to be expanded around them. When variable
`i` of `E` was seeded with a scale `s` (`variable(…, x, s)`), it is the increment divided by `s`, so
pass `u[i] / s`.
"""
@generated function substitute(
        E::Taylor{N, K, M, T, L}, u::Tuple{Vararg{Union{Taylor{<:Any, K, <:Any, T}, T}, N}}
    ) where {N, K, M, T, L}
    return _substitute_body(N, K, M, L, u, true)
end

# The unrolled form at any size; the tests compare it with the loop form.
@generated function _substitute_unrolled(
        E::Taylor{N, K, M, T, L}, u::Tuple{Vararg{Union{Taylor{<:Any, K, <:Any, T}, T}, N}}
    ) where {N, K, M, T, L}
    return _substitute_body(N, K, M, L, u, false)
end

# The unrolled body of `_scale_from`.
function _scale_from_unrolled_body(N, K, M, D)
    terms = map(enumerate(stored_indices(Val(N), Val(K), Val(M)))) do (j, α)
        sum(α) < D ? :(zero(T)) : :(m.c[$j] * r)
    end
    return quote
        $(Expr(:meta, :inline))
        Taylor{N, K, M, T, L}($(Expr(:tuple, terms...)))
    end
end

# r·m for a series m with no terms below degree D, such as a monomial of degree D in increments:
# the coefficients below degree D are zero without a product, so an infinite r (a coefficient whose
# value is beyond the range of T) does not reach them as 0·Inf. Unrolled up to `_UNROLL_MAX`
# coefficients, `_scale_from_loop` above.
@generated function _scale_from(m::Taylor{N, K, M, T, L}, r::T, ::Val{D}) where {N, K, M, T, L, D}
    _use_loop(L, T) && return :(_scale_from_loop(m, r, $D))
    return _scale_from_unrolled_body(N, K, M, D)
end

# The unrolled form at any size; the tests compare it with the loop form.
@generated _scale_from_unrolled(m::Taylor{N, K, M, T, L}, r::T, ::Val{D}) where {N, K, M, T, L, D} =
    _scale_from_unrolled_body(N, K, M, D)

# `_scale_from` by a loop over the degrees of the stored multi-indices.
@noinline function _scale_from_loop(m::Taylor{N, K, M, T, L}, r::T, D::Int) where {N, K, M, T, L}
    c = _with_scratch(T, Val(L), Val(:tuple), m.c, r, (D,)) do s, c, r, (D,)
        # The table is read here, not captured by a closure: a capture is a copy.
        degree = _degrees(Val(N), Val(K), Val(M))
        for j in eachindex(c, degree)
            _store!(s, j, degree[j] < D ? zero(T) : c[j] * r)
        end
    end
    return Taylor{N, K, M, T, L}(c)
end

@generated function _substitute_loop(E::Taylor{N, K, M, T, L}, u::Tuple) where {N, K, M, T, L}
    N2 = only(unique(P.parameters[1] for P in u.parameters if P <: Taylor))
    plan = _substitute_plan(N, K, M, N2, _substitute_masks(N, M, u))
    hoff = ntuple(i -> something(get(Dict(plan.h), i, nothing), -1), N)
    return quote
        $(Expr(:meta, :noinline))
        c = _substitute_run(
            E, u, $hoff, $(plan.steps), Val($(plan.products)), Val($(plan.terms)), Val($(plan.outers)), Val($N2),
            Val($(plan.Mall)), Val($(plan.S)), Val($(plan.Lall)),
        )
        return Taylor{$N2, K, $(plan.Mall), T, $(plan.Lall)}(c) + E.c[1]
    end
end

# The coefficients of the partial sum after the last step of `_substitute_plan`.
function _substitute_run(
        E::Taylor{N, K, M, T}, u, hoff, steps, products, terms, outers, n2::Val, mall::Val, ::Val{S}, ::Val{Lall}
    ) where {N, K, M, T, S, Lall}
    return _with_scratch(T, Val(S + Lall)) do s
        for p in 1:Lall
            _store!(s, S + p, zero(T))
        end
        _substitute_h!(s, hoff, u)
        _substitute_steps!(s, E, steps, products, terms, outers, n2, mall, S)
        return _scratch_tuple(s, T, S, Val(Lall))
    end
end

# hᵢ = uᵢ - value(uᵢ) for each i with an offset ≥ 0, written to the scratch entries offset + 1:offset +
# length; the tuples are walked head first, so each uᵢ keeps its own type.
_substitute_h!(s, ::Tuple{}, ::Tuple{}) = nothing
function _substitute_h!(s, hoff::Tuple, u::Tuple)
    _substitute_h1!(s, first(hoff), first(u))
    return _substitute_h!(s, Base.tail(hoff), Base.tail(u))
end
_substitute_h1!(s, offset::Int, ::Real) = nothing
function _substitute_h1!(s, offset::Int, ui::Taylor{N, K, M, T, L}) where {N, K, M, T, L}
    offset < 0 && return nothing
    for q in 1:L
        _store!(s, offset + q, isone(q) ? ui.c[1] - value(ui) : ui.c[q])
    end
    return nothing
end

# The products and the terms of `_substitute_plan`, in order, on the scratch array `s` whose partial
# sum starts after entry `acc`. A step names its masks by their position v in `products` or
# `terms`; the code below is a chain of comparisons of v with each position, so that each step runs
# the kernel compiled for its masks.
@generated function _substitute_steps!(
        s, E::Taylor{N, K, M, T}, steps, ::Val{products}, ::Val{terms}, ::Val{outers}, ::Val{N2}, ::Val{Mall}, acc::Int
    ) where {N, K, M, T, products, terms, outers, N2, Mall}
    product = :(nothing)
    for (v, (Ma, Mb)) in reverse(collect(enumerate(products)))
        call = :(_mul_into!(_Shifted(s, st[3]), _Shifted(s, st[4]), _Shifted(s, st[5]), Val($N2), Val(K), Val($Ma), Val($Mb), T, false, K))
        product = :(st[2] == $v ? $call : $product)
    end
    term = :(nothing)
    for (v, (B, kind)) in reverse(collect(enumerate(terms)))
        call = :(_substitute_term!(_Shifted(s, acc), _Shifted(s, st[3]), E.c[st[4]], st[5], st[6], Val($N2), Val(K), Val($B), Val($Mall), Val($kind)))
        term = :(st[2] == $v ? $call : $term)
    end
    outer = :(nothing)
    for (v, (Ma, Mb, kind)) in reverse(collect(enumerate(outers)))
        call = :(_outer_term!(_Shifted(s, acc), _Shifted(s, st[3]), _Shifted(s, st[4]), E.c[st[5]], st[6], st[7], Val($N2), Val(K), Val($Ma), Val($Mb), Val($Mall), Val($kind)))
        outer = :(st[2] == $v ? $call : $outer)
    end
    return quote
        for st in steps
            st[1] == 1 ? $product : st[1] == 2 ? $term : $outer
        end
        return nothing
    end
end

# The positions, among the stored multi-indices of mask Mall, of those of mask B ⊆ Mall, and the mask
# of the variables of each multi-index of Mall.
@generated _term_positions(::Val{N}, ::Val{K}, ::Val{B}, ::Val{Mall}) where {N, K, B, Mall} =
    _int32_tuple(findfirst(==(α), stored_indices(Val(N), Val(K), Val(Mall))) for α in stored_indices(Val(N), Val(K), Val(B)))
@generated _supports(::Val{N}, ::Val{K}, ::Val{M}) where {N, K, M} =
    Tuple(reduce(|, (α[i] > 0 ? 1 << (i - 1) : 0 for i in 1:N); init = 0) for α in stored_indices(Val(N), Val(K), Val(M)))

# The partial sum `acc` (mask A, in the layout of mask Mall) plus `_scale_from(m, r, Val(D))` for the
# monomial m of mask B: coefficient q of m, at position p of `acc`, contributes t = m[q]·r, or
# `zero(T)` below degree D (`_add_term!`). The reads of `pos`, `supp` and m and the reads and writes
# of `acc` here, in `_outer_term!` and in `_add_term!` are not bounds-checked: the positions are those
# of the masks (`_term_positions` and `_outer_plan`, generated from them), within the series that
# `_substitute_plan` places in the scratch array, whose offsets it checks when it is generated.
# Measured on Apple M6 with these annotations removed and everything else equal (median of 3
# interleaved rounds): the substitution of test/loop_tests.jl at order 10 (3 variables into 5) takes
# 1.41 times as long; PureXC's `xc_derivatives` of polarized pbe_c 1.22, 1.23, 1.25, 1.29 and 1.33
# times as long at orders 6 to 10.
function _substitute_term!(acc, m, r::T, D::Int, A::Int, ::Val{N}, ::Val{K}, ::Val{B}, ::Val{Mall}, vkind::Val) where {T, N, K, B, Mall}
    pos = _term_positions(Val(N), Val(K), Val(B), Val(Mall))
    supp = _supports(Val(N), Val(K), Val(Mall))
    qD = Int(_degree_starts(Val(N), Val(K), Val(B))[min(max(D, 0), K + 1) + 1])
    for q in 1:_nstored(Val(K), Val(B))
        p = B == Mall ? q : Int(@inbounds pos[q])
        t = q < qD ? zero(T) : @inbounds(_load(m, q)) * r
        _add_term!(acc, p, t, A, supp, vkind)
    end
    return nothing
end

# The term of the product m = x·y of factors over the disjoint masks Ma and Mb, added to the partial
# sum as by `_substitute_term!` without storing m: coefficient q of m has one pair (i, k), so the
# unrolled chain is m[q] = x[i]·y[k].
function _outer_term!(acc, x, y, r::T, D::Int, A::Int, ::Val{N}, ::Val{K}, ::Val{Ma}, ::Val{Mb}, ::Val{Mall}, vkind::Val) where {T, N, K, Ma, Mb, Mall}
    B = Ma | Mb
    pairs = _outer_plan(Val(N), Val(K), Val(Ma), Val(Mb))
    pos = _term_positions(Val(N), Val(K), Val(B), Val(Mall))
    supp = _supports(Val(N), Val(K), Val(Mall))
    qD = Int(_degree_starts(Val(N), Val(K), Val(B))[min(max(D, 0), K + 1) + 1])
    for q in 1:_nstored(Val(K), Val(B))
        p = B == Mall ? q : Int(@inbounds pos[q])
        if q < qD
            t = zero(T)
        else
            i, k = _pair(@inbounds pairs[q])
            t = (@inbounds(_load(x, i)) * @inbounds(_load(y, k))) * r
        end
        _add_term!(acc, p, t, A, supp, vkind)
    end
    return nothing
end

# acc[p] for the term t of kind 0 (the first term): t; kind 1 (every coefficient of the term's mask
# within the partial sum's mask A): acc[p] + t; kind 2: acc[p] + t where the variables of
# multi-index p lie in A and t elsewhere, as the sum of two series over different masks has it.
@inline function _add_term!(acc, p::Int, t, A::Int, supp, ::Val{kind}) where {kind}
    x = if iszero(kind)
        t
    elseif isone(kind) || iszero(@inbounds(supp[p]) & ~A)
        @inbounds(_load(acc, p)) + t
    else
        t
    end
    @inbounds _store!(acc, p, x)
    return nothing
end

# For x of mask Ma times y of mask Mb, Ma and Mb disjoint: the positions (i, k) in x and y of the one
# pair of each multi-index of Ma | Mb, packed as in `_chain_plan` (without `_TwoPairs`).
@generated function _outer_plan(::Val{N}, ::Val{K}, ::Val{Ma}, ::Val{Mb}) where {N, K, Ma, Mb}
    idxa, idxb = stored_indices(Val(N), Val(K), Val(Ma)), stored_indices(Val(N), Val(K), Val(Mb))
    posa = Dict(β => i for (i, β) in enumerate(idxa))
    posb = Dict(γ => k for (k, γ) in enumerate(idxb))
    U, S = max(length(idxa), length(idxb)) <= 1 << 16 ? (UInt32, 16) : (UInt64, 32)
    pairs = map(stored_indices(Val(N), Val(K), Val(Ma | Mb))) do α
        β = ntuple(i -> isodd(Ma >> (i - 1)) ? α[i] : 0, N)
        U(posa[β] - 1) << S | U(posb[α .- β] - 1)
    end
    # The kernel reads these positions without bounds checks (see `_lane_step`).
    iszero(Ma & Mb) && all(p -> p >> S < length(idxa) && p & (U(1) << S - U(1)) < length(idxb), pairs) ||
        error("PureTaylor: inconsistent outer plan for N = $N, K = $K, masks $Ma and $Mb")
    return Tuple(pairs)
end
