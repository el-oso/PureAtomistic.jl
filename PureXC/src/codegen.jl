"""
    PureXC.CodeGen

The code that writes code: the bodies of PureXC's generated functions' generators and of its
macros. A function named after a generated function or macro returns the expression that it
returns (a name ending in `!` drops the `!`); the others are their helpers. None of this code runs
in the generated code itself, only when a function is generated or a macro expands.
"""
module CodeGen

using PureTaylor: PureTaylor, Taylor
using StrictMode: @strict_policy

# The entry points PureXC's generators and macros call, qualified as `CodeGen._name`. They are not
# part of PureXC's API.
public _seed, _outputs, _outputs_laplacian, _laplacian_merge, _expanded, _math_sum, _outputs_in, _mirrored, _lda_in_gga, _weighted, _sum, _check_out, _store_all,
    _store_all_dense, _store_round_robin_dense, _without_tau, _only_tau, _outputs_like, _math_in, _interleave, _marked,
    _tpss_c_chain, _m06_c_scaled, _scan_c_merge, _tpss_x_merge, _p86_expand,
    _p86_shifted_derivatives, _pbe_x_merge, _pbe_x_embed, _pbe_c_mu_series, _lyp_finite,
    _lyp_all_finite, _mpw91_pow_coefficients, _mpw91_h_scaled, _b88_phi, _b88_h_centered,
    _b88_h_poly, _b88_h_recurrence

# --- driver.jl --------------------------------------------------------------------------------

_seed(K, N) = Expr(:tuple, (:(variable(Val($N), Val($K), Val($i), x[$i], s[$i])) for i in 1:N)...)

# Multisets of size m over 1:n as nondecreasing index tuples, in lexicographic order.
multisets(n, m) = iszero(m) ? [()] : [(i, r...) for i in 1:n for r in multisets(n, m - 1) if isempty(r) || r[1] >= i]

# How many times each of 1:n occurs in `seq`.
counts(seq, n) = ntuple(i -> count(==(i), seq), n)

exponent(x) = x > 1 ? x : ""

# The position of each multi-index in `PureTaylor.multi_indices` order over N variables to order K.
positions(N, K) = Dict(α => j for (j, α) in enumerate(PureTaylor.multi_indices(Val(N), Val(K))))

function _outputs(K, nρ, nσ, L)
    N = nρ + nσ
    pos = positions(N, K)
    length(pos) == L || error("PureXC: $L derivatives given for $N variables at order $K")
    names = Symbol[:e]
    vals = Any[:(d[$(pos[ntuple(_ -> 0, N)])])]
    for j in 1:K, a in j:-1:0
        b = j - a
        b > 0 && iszero(nσ) && continue
        push!(names, Symbol("v", j > 1 ? j : "", a > 0 ? "rho" : "", a > 1 ? a : "", b > 0 ? "sigma" : "", b > 1 ? b : ""))
        αs = [(counts(r, nρ)..., counts(s, nσ)...) for r in multisets(nρ, a) for s in multisets(nσ, b)]
        terms = [:(d[$(pos[α])]) for α in αs]
        push!(vals, nρ == 1 ? only(terms) : Expr(:tuple, terms...))
    end
    return :(NamedTuple{$(Tuple(names))}($(Expr(:tuple, vals...))))
end

function _outputs(K, nρ, nσ, nτ, L)
    N = nρ + nσ + nτ
    pos = positions(N, K)
    length(pos) == L || error("PureXC: $L derivatives given for $N variables at order $K")
    names = Symbol[:e]
    vals = Any[:(d[$(pos[ntuple(_ -> 0, N)])])]
    for j in 1:K, a in j:-1:0, b in (j - a):-1:0
        c = j - a - b
        push!(names, Symbol("v", exponent(j), a > 0 ? "rho" : "", exponent(a), b > 0 ? "sigma" : "", exponent(b), c > 0 ? "tau" : "", exponent(c)))
        αs = [(counts(r, nρ)..., counts(s, nσ)..., counts(t, nτ)...) for r in multisets(nρ, a) for s in multisets(nσ, b) for t in multisets(nτ, c)]
        terms = [:(d[$(pos[α])]) for α in αs]
        push!(vals, nρ == 1 ? only(terms) : Expr(:tuple, terms...))
    end
    return :(NamedTuple{$(Tuple(names))}($(Expr(:tuple, vals...))))
end

# The output fields of a functional of the density, σ, the Laplacian and τ, over `nρ`, `nσ`, `nl` and `nτ`
# variables, named and ordered as those of a meta-GGA with `lapl` between `sigma` and `tau`.
function _outputs_laplacian(K, nρ, nσ, nl, nτ, L)
    N = nρ + nσ + nl + nτ
    pos = positions(N, K)
    length(pos) == L || error("PureXC: $L derivatives given for $N variables at order $K")
    names = Symbol[:e]
    vals = Any[:(d[$(pos[ntuple(_ -> 0, N)])])]
    for j in 1:K, a in j:-1:0, b in (j - a):-1:0, c in (j - a - b):-1:0
        t = j - a - b - c
        push!(names, Symbol("v", exponent(j), a > 0 ? "rho" : "", exponent(a), b > 0 ? "sigma" : "", exponent(b), c > 0 ? "lapl" : "", exponent(c), t > 0 ? "tau" : "", exponent(t)))
        αs = [(counts(r, nρ)..., counts(s, nσ)..., counts(l, nl)..., counts(u, nτ)...) for r in multisets(nρ, a) for s in multisets(nσ, b) for l in multisets(nl, c) for u in multisets(nτ, t)]
        terms = [:(d[$(pos[α])]) for α in αs]
        push!(vals, nρ == 1 ? only(terms) : Expr(:tuple, terms...))
    end
    return :(NamedTuple{$(Tuple(names))}($(Expr(:tuple, vals...))))
end

# The entries of `r` without, and only, the fields named for a derivative by τ.
_without_tau(names) = _entries(filter(n -> !occursin("tau", String(n)), names))
_only_tau(names) = _entries(filter(n -> occursin("tau", String(n)), names))
_entries(names) = :(NamedTuple{$names}($(Expr(:tuple, (:(getfield(r, $(QuoteNode(n)))) for n in names)...))))

# The derivatives over (ρα, ρβ, σαα, σαβ, σββ, lα, lβ, τα, τβ) of a sum of two channel terms, from those of the
# α term over (ρα, σαα, lα, τα), `a`, and of the β term over (ρβ, σββ, lβ, τβ), `b`.
# The derivatives to order K in all inputs from those d in M variables: input i enters as c times the variable j of
# `sources[i]` = (j, c), or not at all for j = 0.
function _expanded(K, sources, M, L)
    pos = positions(M, K)
    length(pos) == L || error("PureXC: $L derivatives given for $M variables at order $K")
    terms = map(PureTaylor.multi_indices(Val(length(sources)), Val(K))) do α
        any(i -> α[i] > 0 && iszero(sources[i][1]), eachindex(α)) && return :(zero(d[1]))
        j = pos[ntuple(m -> sum(Int[α[i] for i in eachindex(α) if sources[i][1] == m]), M)]
        c = prod(sources[i][2]^α[i] for i in eachindex(α))
        return isone(c) ? :(d[$j]) : :($c * d[$j])
    end
    return Expr(:block, Expr(:meta, :inline), Expr(:tuple, terms...))
end
# g(a[1], rest[1][1], …, rest[M][1]) + … + g(a[N], rest[1][N], …, rest[M][N]).
function _math_sum(N::Int, M::Int)
    s = _math_term(1, M)
    for k in 2:N
        s = Expr(:call, :+, s, _math_term(k, M))
    end
    return Expr(:block, Expr(:meta, :inline), s)
end
function _math_term(k::Int, M::Int)
    x = Expr(:call, :g, :(a[$k]))
    for m in 1:M
        push!(x.args, :(rest[$m][$k]))
    end
    return x
end
function _laplacian_merge(K)
    pos = positions(4, K)
    terms = map(PureTaylor.multi_indices(Val(9), Val(K))) do α
        if all(iszero, α)
            :(a[$(pos[(0, 0, 0, 0)])] + b[$(pos[(0, 0, 0, 0)])])
        elseif all(iszero, (α[2], α[4], α[5], α[7], α[9]))
            :(a[$(pos[(α[1], α[3], α[6], α[8])])])
        elseif all(iszero, (α[1], α[3], α[4], α[6], α[8]))
            :(b[$(pos[(α[2], α[5], α[7], α[9])])])
        else
            :(zero(a[1]))
        end
    end
    return Expr(:tuple, terms...)
end

_outputs_in(names) = :(NamedTuple{names}($(Expr(:tuple, (:(_output_in(R, r.$n)) for n in names)...))))

# Each entry of the `NamedTuple` x converted by itself: its entries differ in type.
_math_in(names) = :(NamedTuple{names}($(Expr(:tuple, (:(_math_in(P, x.$n)) for n in names)...))))

# The entry of a polarized output field that mirrors each entry under α↔β. A field named
# `v[j]rho[a]sigma[b]lapl[c]tau[d]` is a tuple over the product of the multisets of its groups (ρ, ∇²ρ
# and τ over the two spins, σ over αα, αβ, ββ), outer to inner in that order, each in lexicographic order
# (`_outputs`). α↔β swaps the spin indices 1 and 2 of ρ, ∇²ρ and τ and the σ indices 1 and 3.
function mirror_permutation(name::Symbol, L)
    groups = [(Symbol(m[1]), isempty(m[2]) ? 1 : parse(Int, m[2])) for m in eachmatch(r"(rho|sigma|lapl|tau)(\d*)", replace(String(name), r"^v\d*" => ""))]
    sets = [multisets(g === :sigma ? 3 : 2, e) for (g, e) in groups]
    labels(s) = isempty(s) ? [()] : [(a, r...) for a in s[1] for r in labels(s[2:end])]
    ls = labels(sets)
    length(ls) == L || error("PureXC: field $name has $L entries, not $(length(ls))")
    index = Dict(l => k for (k, l) in enumerate(ls))
    mirror(g, t) = Tuple(sort!([g === :sigma ? 4 - i : 3 - i for i in t]))
    return [index[ntuple(j -> mirror(groups[j][1], l[j]), length(groups))] for l in ls]
end

# The expression, in the variables `r` (a NamedTuple of the given field `names` and `types`) and
# `tie`, of `r` with each entry that has a mirror before it replaced by that entry where `tie`.
function _mirrored(names, types)
    fields = map(zip(names, types)) do (n, T)
        T <: Tuple || return :(r.$n)
        perm = mirror_permutation(n, fieldcount(T))
        return Expr(:tuple, (perm[i] < i ? :(ifelse(tie, r.$n[$(perm[i])], r.$n[$i])) : :(r.$n[$i]) for i in eachindex(perm))...)
    end
    return :(NamedTuple{names}($(Expr(:tuple, fields...))))
end

# --- composite.jl -----------------------------------------------------------------------------

# The number of multisets of size m over n elements.
nsets(n, m) = binomial(n + m - 1, m)

function _lda_in_gga(K, nρ, names)
    nσ = nρ == 1 ? 1 : 3
    length(names) == K + 1 || error("PureXC: $(length(names)) LDA fields for order $K")
    fields = Symbol[:e]
    vals = Any[:(r.e)]
    z = :(zero(typeof(r.e)))
    for j in 1:K, a in j:-1:0
        b = j - a
        name = Symbol("v", j > 1 ? j : "", a > 0 ? "rho" : "", a > 1 ? a : "", b > 0 ? "sigma" : "", b > 1 ? b : "")
        push!(fields, name)
        if iszero(b)
            name in names || error("PureXC: the LDA outputs have no field $name")
            push!(vals, :(r.$name))
        else
            push!(vals, nρ == 1 ? z : Expr(:tuple, ntuple(_ -> z, nsets(nρ, a) * nsets(nσ, b))...))
        end
    end
    return :(NamedTuple{$(Tuple(fields))}($(Expr(:tuple, vals...))))
end

_weighted(names) = Expr(:block, Expr(:meta, :inline), :(NamedTuple{$names}($(Expr(:tuple, (:(_scale(w, r.$n)) for n in names)...)))))

_sum(names) = Expr(:block, Expr(:meta, :inline), :(NamedTuple{$names}($(Expr(:tuple, (:(_plus(a.$n, b.$n)) for n in names)...)))))

# --- array.jl ---------------------------------------------------------------------------------

function _check_out(names, R)
    if fieldnames(R) != names
        msg = "xc: out has the fields $names, which differ from those of the derivatives $(fieldnames(R))"
        return :(throw(ArgumentError($msg)))
    end
    checks = (:(_check_field($(QuoteNode(n)), out.$n, $(fieldtype(R, n)), ρ, pts)) for n in names)
    return Expr(:block, :(pts = _points(ρ)), checks..., :(return nothing))
end

_store_all(names) = Expr(:block, (:(_store!(out.$n, r.$n, j)) for n in names)..., :(return nothing))

_store_all_dense(names) = Expr(:block, Expr(:meta, :inline), (:(_store_dense!(p[$i], r.$(names[i]), j)) for i in eachindex(names))..., :(return nothing))

# The number of components of an output entry of type T: its length for a tuple, 0 for a scalar.
ncomponents(T) = T <: Tuple ? fieldcount(T) : 0

function _store_round_robin_dense(names, V)
    stores = Expr[]
    for t in 0:maximum(i -> ncomponents(fieldtype(V, i)), eachindex(names); init = 0), i in eachindex(names)
        c = ncomponents(fieldtype(V, i))
        if iszero(c)
            iszero(t) && push!(stores, :(unsafe_store!(p[$i], r.$(names[i]), j)))
        elseif 1 <= t <= c
            push!(stores, :(unsafe_store!(p[$i], r.$(names[i])[$t], $c * (j - 1) + $t)))
        end
    end
    return Expr(:block, Expr(:meta, :inline), stores..., :(return nothing))
end

# The allocation of the output array of one entry of type t, of ncomp(t) components.
function output_array(t, ncomp)
    R = t <: Tuple ? eltype(t) : t
    c = ncomp(t)
    return :(similar(ρ, $R, (Base.OneTo($c), axes(ρ, ndims(ρ)))))
end

_outputs_like(names, V, ncomp) = :(NamedTuple{$names}($(Expr(:tuple, map(i -> output_array(fieldtype(V, i), ncomp), eachindex(names))...))))

# The expansion `e` with the entry `(Symbol("llvm.loop.interleave.count"), c)` appended to each of
# its loop metadata expressions.
function with_count(e, c)
    e isa Expr || return e
    e.head === :loopinfo && return Expr(:loopinfo, e.args..., (Symbol("llvm.loop.interleave.count"), c))
    return Expr(e.head, map(x -> with_count(x, c), e.args)...)
end

function _interleave(mod, count, loop)
    plain = macroexpand(mod, loop)
    c = gensym(:count)
    return quote
        $c = $(esc(count))
        if $c isa Val{8}
            $(esc(with_count(plain, 8)))
        elseif $c isa Val{4}
            $(esc(with_count(plain, 4)))
        elseif $c isa Val{2}
            $(esc(with_count(plain, 2)))
        else
            $(esc(plain))
        end
    end
end

# The expansion `e` with the entry `(Symbol("purexc.", name),)` appended to each of its loop
# metadata expressions; `found[]` is set when there is one. The loop over a whole chunk of raised points
# (`chunk`) also asks LLVM to vectorize it: LLVM's cost model takes the scalar loop of mpw91_x at order 0,
# which needs 40.0 ns per point where the vector loop needs 33.7 (polarized, Float64, Apple M-series).
mark(e, name, found) = e
function mark(e::Expr, name, found)
    if e.head === :loopinfo
        found[] = true
        vectorize = name === :chunk ? ((Symbol("llvm.loop.vectorize.enable"), true),) : ()
        return Expr(:loopinfo, e.args..., (Symbol("purexc.", name),), vectorize...)
    end
    return Expr(e.head, map(x -> mark(x, name, found), e.args)...)
end

function _marked(mod, name, loop)
    found = Ref(false)
    ex = mark(macroexpand(mod, loop), name, found)
    found[] || error("@marked: no loop metadata in the expansion of the loop")
    return esc(ex)
end

# --- mgga/tpss_c.jl ---------------------------------------------------------------------------

# The multi-indices over n variables to order K whose coefficients a Taylor series of mask M
# stores: those in which every variable outside the mask has exponent zero.
stored(n, M, K) = filter(α -> all(i -> iszero(α[i]) || isodd(M >> (i - 1)), 1:n), PureTaylor.multi_indices(Val(n), Val(K)))

unit(n, i) = ntuple(k -> Int(k == i), n)

# The expressions of the coefficient α of G and of u[a], `nothing` where the series stores none.
gcoefficient(α, posg) = haskey(posg, α) ? :(G.c[$(posg[α])]) : nothing
ucoefficient(a, α, posu) = haskey(posu[a], α) ? :(u[$a].c[$(posu[a][α])]) : nothing

# A product and a sum of coefficient expressions, in which `nothing` is a zero.
mul(x, y) = isnothing(x) || isnothing(y) ? nothing : :($x * $y)
function add(ts)
    ts = filter(!isnothing, ts)
    return isempty(ts) ? nothing : length(ts) == 1 ? ts[1] : Expr(:call, :+, ts...)
end

function _tpss_c_chain(K, NG, MG, U, N)
    posg = Dict(α => j for (j, α) in enumerate(stored(NG, MG, K)))
    posu = map(P -> Dict(α => j for (j, α) in enumerate(stored(P.parameters[1], P.parameters[3], K))), U.parameters)
    gc(α) = gcoefficient(α, posg)
    uc(a, α) = ucoefficient(a, α, posu)
    A = length(U.parameters)
    terms = map(PureTaylor.multi_indices(Val(N), Val(K))) do β
        iszero(sum(β)) && return :(G.c[1])
        i, j = findfirst(>(0), β), findlast(>(0), β)
        ts = Any[mul(gc(unit(NG, a)), uc(a, β)) for a in 1:A]
        if sum(β) == 2
            for a in 1:A, b in a:A
                ai, aj, bi, bj = uc(a, unit(N, i)), uc(a, unit(N, j)), uc(b, unit(N, i)), uc(b, unit(N, j))
                p = a == b ? (i == j ? mul(ai, aj) : mul(2, mul(ai, aj))) :
                    i == j ? mul(ai, bj) : add([mul(ai, bj), mul(aj, bi)])
                push!(ts, mul(gc(unit(NG, a) .+ unit(NG, b)), p))
            end
        end
        c = add(ts)
        isnothing(c) && return :(zero(eltype(G.c)))
        sum(β) == 1 && return :($c * is[$i])
        return i == j ? :($c * ((2 * is[$i]) * is[$i])) : :($c * (is[$i] * is[$j]))
    end
    return Expr(:block, Expr(:meta, :inline), Expr(:tuple, terms...))
end

# --- mgga/m06_c.jl ----------------------------------------------------------------------------

function _m06_c_scaled(K, N, z)
    terms = map(enumerate(PureTaylor.multi_indices(Val(N), Val(K)))) do (q, β)
        iszero(sum(β)) && return :(d[$q])
        β[z] > 0 && return :(zero(d[$q]))
        i, j = findfirst(>(0), β), findlast(>(0), β)
        return sum(β) == 1 ? :(d[$q] * is[$i]) : :((d[$q] * is[$i]) * is[$j])
    end
    return Expr(:block, Expr(:meta, :inline), Expr(:tuple, terms...))
end

# --- mgga/scan_c.jl, mgga/tpss_x.jl -----------------------------------------------------------

function _scan_c_merge(K)
    pos = positions(4, K)
    terms = map(PureTaylor.multi_indices(Val(7), Val(K))) do α
        j = pos[(α[1], α[2], α[3] + α[4] + α[5], α[6] + α[7])]
        iszero(α[4]) ? :(d[$j]) : :($(2^α[4]) * d[$j])
    end
    return Expr(:block, Expr(:meta, :inline), Expr(:tuple, terms...))
end

function _tpss_x_merge(K)
    pos = positions(3, K)
    terms = map(PureTaylor.multi_indices(Val(7), Val(K))) do α
        if all(iszero, α)
            :(a[$(pos[(0, 0, 0)])] + b[$(pos[(0, 0, 0)])])
        elseif all(iszero, (α[2], α[4], α[5], α[7]))
            :(a[$(pos[(α[1], α[3], α[6])])])
        elseif all(iszero, (α[1], α[3], α[4], α[6]))
            :(b[$(pos[(α[2], α[5], α[7])])])
        else
            :(zero(a[1]))
        end
    end
    return Expr(:tuple, terms...)
end

# --- gga/p86_c.jl -----------------------------------------------------------------------------

function _p86_expand(K, L)
    pos = positions(3, K)
    length(pos) == L || error("PureXC: $L derivatives given for 3 variables at order $K")
    terms = Any[]
    for α in PureTaylor.multi_indices(Val(5), Val(K))
        j = pos[(α[1], α[2], α[3] + α[4] + α[5])]
        push!(terms, iszero(α[4]) ? :(d[$j]) : :($(2^α[4]) * d[$j]))
    end
    return Expr(:block, Expr(:meta, :inline), Expr(:tuple, terms...))
end

function _p86_shifted_derivatives(N, K)
    terms = Any[]
    for α in PureTaylor.multi_indices(Val(N), Val(K))
        fac = prod(i -> factorial(α[i]), 1:N)
        push!(terms, :(_p86_shifted_entry(PureTaylor.coefficient(a, $α) * $fac, $α, is, shift)))
    end
    return Expr(:block, Expr(:meta, :inline), Expr(:tuple, terms...))
end

# --- gga/pbe_x.jl -----------------------------------------------------------------------------

function _pbe_x_merge(K)
    pos = positions(2, K)
    terms = map(PureTaylor.multi_indices(Val(5), Val(K))) do α
        if all(iszero, α)
            :(a[$(pos[(0, 0)])] + b[$(pos[(0, 0)])])
        elseif all(iszero, (α[2], α[4], α[5]))
            :(a[$(pos[(α[1], α[3])])])
        elseif all(iszero, (α[1], α[3], α[4]))
            :(b[$(pos[(α[2], α[5])])])
        else
            :(zero(a[1]))
        end
    end
    return Expr(:tuple, terms...)
end

function _pbe_x_embed(i, j, M)
    i < j || error("PureXC: _pbe_x_embed needs i < j")
    M5 = (isodd(M) ? 1 << (i - 1) : 0) | (isodd(M >> 1) ? 1 << (j - 1) : 0)
    return :(Taylor{5, K, $M5, T, L}(a.c))
end

# --- gga/pbe_c.jl -----------------------------------------------------------------------------

# The generalized binomial coefficient (a choose m) for an integer a, as a rational.
binom(a, m) = prod((a - q) // (q + 1) for q in 0:(m - 1); init = 1 // 1)

# The expression of the coefficient α of the series that `_pbe_c_mu_series` returns.
function mu_coefficient(α, pos, T)
    terms = Any[]
    for l in 0:α[1]
        c = binom(1 - α[2], α[1] - l)
        iszero(c) && continue
        β = (l, Base.tail(α)...)
        push!(terms, c == 1 ? :(w.c[$(pos[β])]) : :($(T(Integer(c))) * w.c[$(pos[β])]))
    end
    return :(s * $(Expr(:call, :+, terms...)))
end

function _pbe_c_mu_series(N, K, M, T, L)
    idx = stored(N, M, K)
    length(idx) == L || error("PureXC: $L coefficients for the mask $M")
    pos = Dict(α => p for (p, α) in enumerate(idx))
    return Expr(:block, Expr(:meta, :inline), :($(Taylor{N, K, M, T, L})($(Expr(:tuple, (mu_coefficient(α, pos, T) for α in idx)...)))))
end

# --- gga/lyp_c.jl -----------------------------------------------------------------------------

_lyp_finite(names) = :(NamedTuple{names}($(Expr(:tuple, (:(_lyp_finite(d.$n, u.$n)) for n in names)...))))

_lyp_all_finite(names) = foldl((a, b) -> :($a & $b), (:(_lyp_all_finite(d.$n)) for n in names))

# --- gga/mpw91_x.jl ---------------------------------------------------------------------------

function _mpw91_pow_coefficients(K)
    d = [Symbol(:d, k) for k in 0:K]
    body = Expr(:block, Expr(:meta, :inline), :($(d[1]) = t * p0))
    K >= 1 && push!(body.args, :($(d[2]) = h * t))
    K >= 2 && push!(body.args, :(r = inv(p0)))
    for k in 2:K
        push!(body.args, :($(d[k + 1]) = $(d[k]) * ((h - $(k - 1)) / $k) * r))
    end
    push!(body.args, Expr(:tuple, d...))
    return body
end

function _mpw91_h_scaled(K)
    c = [Symbol(:c, j) for j in 0:K]
    body = Expr(:block, Expr(:meta, :inline))
    push!(
        body.args, quote
            r = fast_sqrt(1 + q)
            sp = fast_sqrt(c6) * fast_exp(ly / 2)
            $(c[1]) = (ly / 2 + fast_log(c6) / 2 + fast_log1p(r)) / sp
        end
    )
    K >= 1 && push!(body.args, :($(c[2]) = (inv(sp * r) - $(c[1])) / 2))
    K >= 2 && push!(body.args, :(dd = 4 * (1 + q)))
    for j in 0:(K - 2)
        push!(
            body.args,
            :($(c[j + 3]) = (-$(j + 1) * ($(4j) * (2 + q) + 8 + 6 * q) * $(c[j + 2]) - $((2j + 1)^2) * $(c[j + 1])) / ($((j + 1) * (j + 2)) * dd))
        )
    end
    push!(body.args, Expr(:tuple, c...))
    return body
end

# --- gga/b88_x.jl -----------------------------------------------------------------------------

# The rational x as a literal of type T: the value itself for an isbits T, else the quotient of
# its numerator and denominator converted to T.
literal(x, T) = isbitstype(T) ? T(x) : :($T($(numerator(x))) / $T($(denominator(x))))

function _b88_phi(T, K)
    g = [Symbol(:g, j) for j in 0:K]
    h = [Symbol(:h, j) for j in 0:K]
    D = [Symbol(:D, j) for j in 0:K]
    r = [Symbol(:r, j) for j in 0:K]
    body = Expr(:block, Expr(:meta, :inline))
    push!(
        body.args, quote
            x = fast_sqrt(y0)
            s = fast_sqrt(1 + y0)
            u = inv(x)
            q = inv(y0)
            γβ = γ * β
            $(h[1]) = 1 + q
            $(g[1]) = x / s
            $(D[1]) = u + γβ * fast_log1p(x + y0 / (1 + s))
        end
    )
    for j in 1:K
        push!(body.args, :($(h[j + 1]) = q * $(literal((-2)^j // factorial(j), T))))
    end
    for k in 1:(K - 1)
        terms = [:($(literal(j // 2 - k, T)) * $(h[j + 1]) * $(g[k - j + 1])) for j in 1:k]
        push!(body.args, :($(g[k + 1]) = $(Expr(:call, :+, terms...)) / ($(T(k)) * $(h[1]))))
    end
    for k in 1:K
        push!(body.args, :($(D[k + 1]) = u * $(literal((-1)^k // factorial(k), T)) + γβ * $(g[k]) / $(T(k))))
    end
    push!(body.args, :($(r[1]) = inv($(D[1]))))
    for k in 1:K
        terms = [:($(D[j + 1]) * $(r[k - j + 1])) for j in 1:k]
        push!(body.args, :($(r[k + 1]) = -$(r[1]) * $(Expr(:call, :+, terms...))))
    end
    push!(body.args, Expr(:tuple, (:(β * $(r[k + 1])) for k in 0:K)...))
    return body
end

# d₀ … d_n of `b88_h_center_terms` at y = y_c, in the precision of y.
function b88_h_center_recurrence(d, y, n)
    t = sqrt(y)
    d[1] = asinh(t) / t
    n >= 1 && (d[2] = (1 / sqrt(1 + y) - d[1]) / (2y))
    for j in 0:(n - 2)
        d[j + 3] = (-(j + 1) * (4j * (1 + 2y) + 6 + 8y) * d[j + 2] - (2j + 1)^2 * d[j + 1]) / (((j + 1) * (j + 2) * 4y) * (1 + y))
    end
    return d
end

"""
    b88_h_center_terms(n, y_s)

The Taylor coefficients d_m = h⁽ᵐ⁾(y_c)/m!, m = 0, …, n, of h at y_c = y_s/2 in 512-bit BigFloat:
d₀ and d₁ in closed form and the forward recurrence of `_b88_h_recurrence`, whose growth
((1 + y_c)/y_c)ᵐ ≈ 4.2ᵐ leaves more than 300 bits at m ≤ 60.
"""
function b88_h_center_terms(n, y_s)
    return setprecision(BigFloat, 512) do
        b88_h_center_recurrence(Vector{BigFloat}(undef, n + 1), BigFloat(y_s) / 2, n)
    end
end

function _b88_h_centered(T, K, terms, y_s)
    M = [terms(T, j) for j in 1:K]
    d = b88_h_center_terms(K + maximum(M; init = 0), y_s)
    w(j, i) = T(d[j + i + 1] * binomial(big(j + i), big(j)))
    cs = [:(_b88_h_poly(x, x2, x4, $(Expr(:tuple, (w(j, i) for i in 0:M[j])...)))) for j in 1:K]
    return quote
        $(Expr(:meta, :inline))
        x = y0 - $(T(y_s / 2))
        x2 = x * x
        x4 = x2 * x2
        $(Expr(:tuple, cs...))
    end
end

# The Horner chain in x⁴ of the coefficients w[r + 1], w[r + 5], … of an L-tuple w.
function horner_chain(r, L)
    idx = (r + 1):4:L
    isempty(idx) && return :(zero(x))
    ex = :(w[$(last(idx))])
    for i in reverse(idx[1:(end - 1)])
        ex = :(muladd(x4, $ex, w[$i]))
    end
    return ex
end

function _b88_h_poly(L)
    return quote
        $(Expr(:meta, :inline))
        muladd(x2, muladd(x, $(horner_chain(3, L)), $(horner_chain(2, L))), muladd(x, $(horner_chain(1, L)), $(horner_chain(0, L))))
    end
end

function _b88_h_recurrence(T, K)
    c = [Symbol(:c, j) for j in 0:K]
    body = Expr(:block, Expr(:meta, :inline))
    push!(
        body.args, quote
            t = fast_sqrt(y0)
            r = fast_sqrt(1 + y0)
            $(c[1]) = fast_log1p(t + y0 / (1 + r)) / t
        end
    )
    K >= 1 && push!(body.args, :($(c[2]) = (inv(r) - $(c[1])) / (2 * y0)))
    K >= 2 && push!(body.args, :(d = 4 * y0 * (1 + y0)))
    for j in 0:(K - 2)
        push!(
            body.args,
            :($(c[j + 3]) = (-$(T(j + 1)) * ($(T(4j)) * (1 + 2 * y0) + 6 + 8 * y0) * $(c[j + 2]) - $(T((2j + 1)^2)) * $(c[j + 1])) / ($(T((j + 1) * (j + 2))) * d))
        )
    end
    push!(body.args, Expr(:tuple, c...))
    return body
end

# Last statement: the policy checks the methods defined above it. No name here ends in !, so
# no line judges :noalloc.
@strict_policy (:typestable, :noboxing)

end
