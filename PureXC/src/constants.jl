# The cube roots of constants in the formulas, in the number type R. The library of a graphics card brings its own `cbrt`, a
# function that its compiler does not evaluate at a constant, so a formula that called `cbrt` here would form the root at every
# point. For `Float64` and `Float32` each root is therefore a literal, the value of the general method in that type.
@inline _cbrt_3pi2(::Type{R}) where {R} = cbrt(3 * convert(R, π)^2)
@inline _cbrt_6pi2(::Type{R}) where {R} = cbrt(6 * convert(R, π)^2)
@inline _cbrt_3_over_pi(::Type{R}) where {R} = cbrt(3 / convert(R, π))
@inline _cbrt_6_over_pi(::Type{R}) where {R} = cbrt(6 / convert(R, π))
@inline _cbrt_3_over_4pi(::Type{R}) where {R} = cbrt(3 / (4 * convert(R, π)))
@inline _cbrt_16(::Type{R}) where {R} = cbrt(convert(R, 16))

for root in (_cbrt_3pi2, _cbrt_6pi2, _cbrt_3_over_pi, _cbrt_6_over_pi, _cbrt_3_over_4pi, _cbrt_16), R in (Float64, Float32)
    @eval @inline $(nameof(root))(::Type{$R}) = $(root(R))
end
