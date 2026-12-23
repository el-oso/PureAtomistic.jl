module PureTaylor

using StrictMode: @strict_exempt, @strict_policy

include("indices.jl")
include("loops.jl")
include("type.jl")
include("arith.jl")
include("univariate.jl")
include("fast.jl")
include("special.jl")
include("substitute.jl")
include("real.jl")

export Taylor, variable, constant, value, derivatives
export fast_sqrt, fast_cbrt, fast_invcbrt, fast_log, fast_log1p, fast_exp, fast_expm1, fast_atan, fast_asinh
export substitute
public coefficient, power_series, compose, fast_cbrt_twostep, fast_cbrt_pair, fast_div, fast_inv
public erf, erfc, erfcx, expint_e1, expint_e1x, lambertw, dilog, besseli0, besseli1, besselk0, besselk1

# Code generation: these build the bodies and tables of generated methods, so they run when a
# method is generated, never when a kernel is called.
for f in (
        :_addsub_unrolled_body, :_mul_unrolled_body, :_literal_pow_unrolled_body, :_compose_unrolled_body,
        :_recurrence_unrolled_body, :_coefficient_unrolled_body, :_derivatives_unrolled_body,
        :_scale_from_unrolled_body, :_div_unrolled_body, :_div_type_error, :_substitute_body, :_substitute_plan, :_substitute_masks, :_int32_tuple,
    )
    @eval @strict_exempt $f reason = "code generation: runs when a method is generated"
end

# Generating a table of the loop kernels compiles the code that builds it, which takes the
# multi-indices as vectors and so is the same for every series; generated once here, that code is
# in the package image.
_chain_plan(Val(1), Val(1), Val(1), Val(1))
_shift_plan(Val(1), Val(1), Val(1), Val(1))

# Last statement: the policy checks the methods defined above it.
@strict_policy (:typestable, :noalloc)

end
