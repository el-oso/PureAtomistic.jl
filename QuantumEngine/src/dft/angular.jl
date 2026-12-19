# The angular quadrature of the atomic grids: octahedral orbits and the Lebedev-type rules built
# from them. The orbit tables are in data/lebedev_orbits.jl.

include("data/lebedev_orbits.jl")

# Points per orbit kind: (1,0,0), (1,1,0)/√2, (1,1,1)/√3, (a,a,b), (a,b,0), (a,b,c).
const ORBIT_SIZE = (6, 12, 8, 24, 24, 48)

# The coordinate permutations of an orbit's base point.
const ORBIT_PERMS = ((1, 2, 3), (1, 3, 2), (2, 1, 3), (2, 3, 1), (3, 1, 2), (3, 2, 1))

# The number of points of an orbit kind; throws for a kind that does not exist.
function orbit_size(kind::Integer)
    1 <= kind <= 6 || throw(ArgumentError(@msg("dft: orbit kind $kind is not one of 1, 2, 3, 4, 5, 6")))
    return ORBIT_SIZE[kind]
end

# The absolute values (u, v, w) of the base point of an orbit.
function orbit_base(kind::Integer, a::T, b::T) where {T <: AbstractFloat}
    kind == 1 && return (one(T), zero(T), zero(T))
    kind == 2 && return (inv(sqrt(T(2))), inv(sqrt(T(2))), zero(T))
    kind == 3 && return (inv(sqrt(T(3))), inv(sqrt(T(3))), inv(sqrt(T(3))))
    kind == 4 && return (a, a, b)
    kind == 5 && return (a, b, zero(T))
    return (a, b, sqrt(1 - a^2 - b^2))
end

"""
    orbit_points!(P, kind, a, b) -> P

Write the points of one octahedral orbit into the columns of the `3 × N` matrix `P`, `N` being
6, 12, 8, 24, 24 or 48 for `kind` 1–6: the permutations and sign changes of `(1,0,0)`,
`(1,1,0)/√2`, `(1,1,1)/√3`, `(a,a,b)`, `(a,b,0)` and `(a,b,c)` with `c = √(1 - a² - b²)`.
`a` and `b` are used by the kinds that have them. Each point is written once; parameters that make
two points of the orbit coincide throw an `ArgumentError`. Allocation-free.
"""
function orbit_points!(P::AbstractMatrix{T}, kind::Integer, a, b) where {T <: AbstractFloat}
    n = orbit_size(kind)
    size(P) == (3, n) || throw(DimensionMismatch(@msg("dft: an orbit of kind $kind has $n points, but P is $(size(P, 1)) × $(size(P, 2))")))
    base = orbit_base(kind, T(a), T(b))
    r0 = first(axes(P, 1))
    c = first(axes(P, 2))
    count = 0
    for ip in eachindex(ORBIT_PERMS)
        p = ORBIT_PERMS[ip]
        t = (base[p[1]], base[p[2]], base[p[3]])
        # A permutation that gives the same point as an earlier one is skipped.
        dup = false
        for jp in 1:(ip - 1)
            q = ORBIT_PERMS[jp]
            dup |= (base[q[1]], base[q[2]], base[q[3]]) == t
        end
        dup && continue
        for s in 0:7
            # A zero coordinate has no sign change.
            skip = false
            for d in 1:3
                skip |= iszero(t[d]) && isodd(s >> (d - 1))
            end
            skip && continue
            count += 1
            count > n && throw(ArgumentError(@msg("dft: the parameters give more than $n points for orbit kind $kind")))
            for d in 1:3
                sg = isodd(s >> (d - 1)) ? -one(T) : one(T)
                P[r0 + d - 1, c + count - 1] = sg * t[d]
            end
        end
    end
    count == n || throw(ArgumentError(@msg("dft: the parameters give $count points for orbit kind $kind, not $n")))
    return P
end

"""
    orbit_points(kind, a, b) -> P

The `3 × N` matrix of the points of one octahedral orbit, of type `float(promote_type(typeof(a), typeof(b)))`;
see [`orbit_points!`](@ref).
"""
function orbit_points(kind::Integer, a, b)
    T = float(promote_type(typeof(a), typeof(b)))
    return orbit_points!(Matrix{T}(undef, 3, orbit_size(kind)), kind, a, b)
end

"""
    lebedev_orders() -> Vector{Int}

The numbers of points of the available rules, in increasing order.
"""
lebedev_orders() = sort!(collect(keys(LEBEDEV_ORBITS)))

# The rule of `order` points from the orbit tables, in type `T`.
function build_lebedev(order::Int, ::Type{T}) where {T <: AbstractFloat}
    orbits = LEBEDEV_ORBITS[order]
    points = Matrix{T}(undef, 3, order)
    weights = Vector{T}(undef, order)
    c = 1
    for (kind, a, b, v) in orbits
        n = orbit_size(kind)
        orbit_points!(view(points, :, c:(c + n - 1)), kind, parse(T, a), parse(T, b))
        fill!(view(weights, c:(c + n - 1)), parse(T, v))
        c += n
    end
    c == order + 1 || throw(ArgumentError(@msg("dft: the orbits of the rule with $order points hold $(c - 1) points")))
    return points, weights
end

function check_lebedev_order(order::Integer)
    haskey(LEBEDEV_ORBITS, order) || throw(ArgumentError(@msg("dft: no Lebedev rule with $order points; the valid orders are $(join(lebedev_orders(), ", "))")))
    return nothing
end

const LEBEDEV_LOCK = ReentrantLock()
const LEBEDEV64 = Dict{Int, Tuple{Matrix{Float64}, Vector{Float64}}}()
const LEBEDEV32 = Dict{Int, Tuple{Matrix{Float32}, Vector{Float32}}}()
lebedev_cache(::Type{Float64}) = LEBEDEV64
lebedev_cache(::Type{Float32}) = LEBEDEV32

"""
    lebedev_rule(order, T) -> (points, weights)

The octahedrally symmetric quadrature rule with `order` points on the unit sphere, in type `T`:
`points` is `3 × order`, and `weights` are positive and sum to 1, so that `Σ wᵢ f(xᵢ)` approximates
the mean of `f` over the sphere. For `Float64` and `Float32` the rule is built once per `(order, T)`
and the arrays it returns are shared: do not modify them. Any other `AbstractFloat` (for example
`BigFloat`, which carries the tables' 30 digits) gets a new rule on every call. An `order` without a
table throws an `ArgumentError` that lists the valid ones (see [`lebedev_orders`](@ref)).
"""
function lebedev_rule(order::Integer, ::Type{T}) where {T <: AbstractFloat}
    check_lebedev_order(order)
    return build_lebedev(Int(order), T)
end

function lebedev_rule(order::Integer, ::Type{T}) where {T <: Union{Float32, Float64}}
    check_lebedev_order(order)
    return @lock LEBEDEV_LOCK get!(() -> build_lebedev(Int(order), T), lebedev_cache(T), Int(order))
end
