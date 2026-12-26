"""
    PureXC

Exchange-correlation functionals in pure Julia. A functional is an immutable struct of its
parameters and thresholds; [`xc_derivatives`](@ref) and [`energy_density`](@ref) evaluate it
at one point, to any derivative order; [`xc_evaluate!`](@ref) and [`xc_outputs`](@ref) evaluate
it over arrays of points; [`XC`](@ref) sums weighted functionals.
"""
module PureXC

using PureTaylor: PureTaylor, Taylor, coefficient, compose, derivatives, fast_atan, fast_cbrt, fast_cbrt_pair, fast_cbrt_twostep, fast_div, fast_exp, fast_expm1, fast_inv, fast_invcbrt, fast_log, fast_log1p, fast_sqrt, power_series, substitute, value, variable
using StrictMode: @strict_function, @strict_policy
using TypeContracts: @contract, Self

"""
    AbstractFunctional{T}

An exchange-correlation functional whose parameters and thresholds are stored in the number
type `T`.
"""
abstract type AbstractFunctional{T} end

"""
    AbstractLDA{T}

A functional of the density alone.
"""
abstract type AbstractLDA{T} <: AbstractFunctional{T} end

"""
    AbstractGGA{T}

A functional of the density and the squared density gradient.
"""
abstract type AbstractGGA{T} <: AbstractFunctional{T} end

"""
    AbstractMGGA{T}

A meta-GGA: a functional of the density, the squared density gradient σ and the kinetic-energy
density τ. A concrete meta-GGA holds its τ threshold in a field `tau_threshold` of its value type
(`T`, or the coefficient type of a `Taylor` number type `T`), which
`_tau_threshold` reads.
"""
abstract type AbstractMGGA{T} <: AbstractFunctional{T} end

"""
    family(f)

`:lda`, `:gga` or `:mgga`, the family of the functional `f`.
"""
family(::AbstractLDA) = :lda
family(::AbstractGGA) = :gga
family(::AbstractMGGA) = :mgga

"""
    kind(f)

`:exchange`, `:correlation` or `:exchange_correlation` (a sum `XC` of both), the kind of the
functional `f`. Each concrete functional type defines its own method.
"""
function kind end

include("codegen.jl")
include("thresholds.jl")
include("validate.jl")
include("constants.jl")
include("driver.jl")
include("lda/lda_x.jl")
include("lda/pw92.jl")
include("lda/vwn.jl")
include("lda/pz81.jl")
include("lda/zeta_lda.jl")
include("gga/pbe_x.jl")
include("gga/pbe_c.jl")
include("gga/b88_x.jl")
include("gga/lyp_c.jl")
include("gga/p86_c.jl")
include("gga/mpw91_x.jl")
include("mgga/mgga_rules.jl")
include("mgga/tpss_x.jl")
include("mgga/tpss_c.jl")
include("mgga/scan_switch.jl")
include("mgga/scan_x.jl")
include("mgga/scan_c.jl")
include("mgga/m06_kernels.jl")
include("mgga/m06_x.jl")
include("mgga/m06_c.jl")
include("lda/erf_attenuation.jl")
include("gga/wb97x_d.jl")
include("mgga/wb97m_v.jl")
include("attenuation.jl")
include("array.jl")
include("composite.jl")
include("nlc/nlc.jl")
include("nlc/vv10.jl")
include("nlc/vdw_kernel.jl")
include("nlc/vdw_df.jl")
include("nlc/vdw_q0.jl")
include("nlc/vdw_block.jl")
include("frames.jl")
include("special.jl")
include("generated/generated.jl")
include("contracts.jl")
include("device.jl")

export AbstractFunctional, AbstractLDA, AbstractGGA, AbstractMGGA, family, kind
export xc_derivatives, energy_density, xc_evaluate!, xc_outputs, XC, pbe, b3lyp, b2plyp, dsd_pbep86, DSD_PBEP86_SET_A, mpw2plyp, tpss, scan, m06l, m062x, pbe_vdw, b88_vdw, exx_fraction, pt2_fractions, zk
export lda_x, lda_c_pw, lda_c_pw_mod, lda_c_vwn, lda_c_vwn_rpa, lda_c_pz, pbe_x, pbe_c, b88_x, lyp_c, p86_c, mpw91_x, tpss_x, tpss_c, scan_x, scan_c, m06l_x, m06l_c, m062x_x, m062x_c, wb97x_d, wb97m_v, exact_exchange, ExactExchange
export math_functional, exact_exchange_terms, xc_potential, xc_potential!, xc_device, MATH_FUNCTIONALS
export vv10, vdw_df1, nlc_parameters, nonlocal_term, nlc_workspace, nlc_prepare!, nlc_accumulate!, nlc_evaluate!
public AbstractLaplacianMGGA, MathLDA, MathGGA, MathMGGA, MathLaplacian, MathPotential, AttenuatedExchange, MathMix
public VV10Correlation, VdWDFCorrelation, NonlocalCorrelation, NLCWorkspace, Thresholds, default_thresholds, LDAExchange, PW92Correlation, VWNCorrelation, VWNRPACorrelation, PZ81Correlation, PBEExchange, PBECorrelation, B88Exchange, LYPCorrelation, P86Correlation, MPW91Exchange, TPSSExchange, TPSSCorrelation, SCANExchange, SCANCorrelation, M06Exchange, M06Correlation, WB97XD, WB97MV

# The instantiations the StrictMode policy checks of the uniform-gas kernels of `lda/pw92.jl` and of
# form 7 of `mgga/tpss_c.jl`, declared after every file is included so that each declaration sees
# the methods its kernel calls: Float64 and Float32, plain values and series of orders 1 to 4 over
# the variables a meta-GGA seeds, the channel density n/2 of the restricted case (variable 1 of 3)
# and the channels n_α, n_β of the polarized case (variables 1 and 2 of 7); the differences take the
# type of the channels' sum. Built by a top-level loop, which defines no method of the package.
const _PW92_SIGNATURES = let s = (same = [], opposite = [], major = [], G = [], tpss = [])
    for T in (Float64, Float32)
        channels = Any[(T, T)]
        for K in 1:4
            r = variable(Val(3), Val(K), Val(1), one(T))
            push!(channels, (typeof(r), typeof(r)))
            push!(channels, (typeof(variable(Val(7), Val(K), Val(1), one(T))), typeof(variable(Val(7), Val(K), Val(2), one(T)))))
        end
        for (A, B) in channels
            S = typeof(zero(A) + zero(B))
            push!(s.same, (PW92Correlation{T}, A))
            push!(s.opposite, (PW92Correlation{T}, A, B, T))
            push!(s.major, (PW92Correlation{T}, S, S, S, T))
            push!(s.G, (S, S, S, S, S, NTuple{6, T}))
            push!(s.tpss, (PBECorrelation{T}, S, S, S, S, S, T))
        end
    end
    s
end
@strict_function signatures = _PW92_SIGNATURES.same _ueg_same
@strict_function signatures = _PW92_SIGNATURES.opposite _ueg_opposite
@strict_function signatures = _PW92_SIGNATURES.major _pw92_major_difference
@strict_function signatures = _PW92_SIGNATURES.G _pw92_G_difference
@strict_function signatures = _PW92_SIGNATURES.tpss _tpss_c_major_difference
# The constant tables, at the two types that have their own.
@strict_function signatures = [(Type{Float64},), (Type{Float32},)] _pw92_c43
@strict_function signatures = [(Type{Float64},), (Type{Float32},)] _tpss_c_constants

# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
