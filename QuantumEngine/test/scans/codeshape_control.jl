# The control kernels of the code-shape check (`test/codeshape_tests.jl`): a point loop that
# vectorizes and one that calls a function the optimizer keeps out of line, so that the check is
# shown to pass the first and to report the second.
module CodeShapeControl

using StrictMode: @strict_function, @strict_policy

"""
    axpy_points!(y, a, x)

`y[i] = a x[i] + y[i]` over the points: a loop of one fused multiply-add per point.
"""
function axpy_points!(y::Vector{T}, a::T, x::Vector{T}) where {T <: AbstractFloat}
    length(y) == length(x) || throw(DimensionMismatch("codeshape control: y and x differ in length"))
    for i in eachindex(y)
        y[i] = muladd(a, x[i], y[i])
    end
    return y
end

# Kept out of line, so that the loop of `opaque_points!` holds a call.
@noinline _opaque(x::T) where {T <: AbstractFloat} = x * x + one(T)

"""
    opaque_points!(y, x)

`y[i] = x[i]² + 1` over the points through a function call per point: a loop that does not
vectorize.
"""
function opaque_points!(y::Vector{T}, x::Vector{T}) where {T <: AbstractFloat}
    length(y) == length(x) || throw(DimensionMismatch("codeshape control: y and x differ in length"))
    for i in eachindex(y)
        y[i] = _opaque(x[i])
    end
    return y
end

# A policy checks concrete signatures at load; these are the instantiations of the generic functions
# it checks.
@strict_function signatures = [(Vector{Float64}, Float64, Vector{Float64}), (Vector{Float32}, Float32, Vector{Float32})] axpy_points!
@strict_function signatures = [(Vector{Float64}, Vector{Float64}), (Vector{Float32}, Vector{Float32})] opaque_points!
@strict_function signatures = [(Float64,), (Float32,)] _opaque

# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
