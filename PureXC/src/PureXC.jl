"""
    PureXC

Exchange-correlation functionals in pure Julia. A functional is an immutable struct of its
parameters and thresholds; [`xc_derivatives`](@ref) and [`energy_density`](@ref) evaluate it
at one point, to any derivative order; [`xc_evaluate!`](@ref) and [`xc_outputs`](@ref) evaluate
it over arrays of points; [`XC`](@ref) sums weighted functionals.
"""
module PureXC

using PureTaylor: PureTaylor, Taylor, coefficient, compose, derivatives, fast_atan, fast_cbrt, fast_cbrt_pair, fast_cbrt_twostep, fast_exp, fast_expm1, fast_invcbrt, fast_log, fast_log1p, fast_sqrt, power_series, substitute, value, variable
using StrictMode: @strict_policy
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

include("thresholds.jl")
include("validate.jl")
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
include("array.jl")
include("composite.jl")
include("contracts.jl")

export AbstractFunctional, AbstractLDA, AbstractGGA, AbstractMGGA, family, kind
export xc_derivatives, energy_density, xc_evaluate!, xc_outputs, XC, pbe, b3lyp, b2plyp, dsd_pbep86, DSD_PBEP86_SET_A, mpw2plyp, tpss, scan, exx_fraction, pt2_fractions, zk
export lda_x, lda_c_pw, lda_c_pw_mod, lda_c_vwn, lda_c_vwn_rpa, lda_c_pz, pbe_x, pbe_c, b88_x, lyp_c, p86_c, mpw91_x, tpss_x, tpss_c, scan_x, scan_c
public Thresholds, default_thresholds, LDAExchange, PW92Correlation, VWNCorrelation, VWNRPACorrelation, PZ81Correlation, PBEExchange, PBECorrelation, B88Exchange, LYPCorrelation, P86Correlation, MPW91Exchange, TPSSExchange, TPSSCorrelation, SCANExchange, SCANCorrelation

# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
