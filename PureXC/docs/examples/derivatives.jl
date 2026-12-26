# # Higher derivatives, Float32 and parameter derivatives
#
# This example asks for second derivatives, uses single precision, and differentiates the
# energy with respect to a parameter of a functional.

using PureXC

# ## Second derivatives
#
# `Val(2)` returns the kernel as well. The field names follow the output table of the manual.

f = pbe()
xc_derivatives(f, Val(2), 0.3, 0.1)

# Orders above 2 work the same way, for example `Val(3)`.

# ## Float32
#
# A functional and its inputs can be `Float32`. The results are `Float32`.

f32 = pbe(Float32)
r32 = xc_derivatives(f32, Val(1), 0.3f0, 0.1f0)
typeof(r32.e), r32

# At some orders PureXC computes in `Float64` and rounds once to `Float32`.

# ## A derivative with respect to a parameter
#
# A functional holds its parameters. If a parameter is a `Taylor` number, `energy_density`
# also returns the derivatives with respect to it. This computes ∂e/∂κ of PBE exchange, where
# κ is a parameter of its enhancement factor.

using PureTaylor
f0 = pbe_x()
κ = variable(Val(1), Val(1), Val(1), f0.κ)
fκ = PureXC.PBEExchange{typeof(κ)}(κ, f0.μ, f0.thresholds)
derivatives(energy_density(fκ, 1.0, 0.5), (1.0,))     # (e, ∂e/∂κ)
