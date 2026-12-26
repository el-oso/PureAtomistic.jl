# # Meta-GGAs, hybrids, sums and generated functionals
#
# This example uses a functional of each kind that PureXC offers. All quantities are in atomic
# units.

using PureXC

# ## A meta-GGA
#
# A meta-GGA takes the kinetic-energy density τ as a third input, with the factor ½. The result
# has a `vtau` field.

xc_derivatives(tpss(), Val(1), 0.3, 0.1, 0.4)        # ρ = 0.3, σ = 0.1, τ = 0.4

# TPSS (`tpss`), SCAN (`scan`), M06-L (`m06l`) and M06-2X (`m062x`) are written by hand. The
# generated functionals include many more.

xc_derivatives(m06l(), Val(1), 0.3, 0.1, 0.4)

# ## A hybrid functional
#
# `b3lyp()` is the semilocal part of B3LYP. The program that calls PureXC adds the exact
# exchange of the orbitals with the weight that `exx_fraction` gives:

b3 = b3lyp()
exx_fraction(b3)

# With `E_HF` the exchange energy that the program computes from its occupied orbitals, the
# exchange-correlation energy is
#
# ```
# E_xc = Σᵢ wᵢ · e(ρᵢ, σᵢ)  +  exx_fraction(b3) · E_HF
# ```
#
# where the sum runs over the grid points and `e` comes from `xc_evaluate!`. A double hybrid
# also has `pt2_fractions`, the weights of the opposite-spin and same-spin PT2 correlation:

exx_fraction(b2plyp()), pt2_fractions(b2plyp())

# No output of PureXC includes exact exchange, PT2 correlation or a dispersion correction.

# ## A weighted sum
#
# `XC` builds a sum of functionals with weights. LDA and GGA terms can be mixed; an LDA term
# ignores σ. Meta-GGA terms can be summed only with each other.

mix = XC(((0.75, lda_x()), (1.0, pbe_c())))          # terms (weight, functional)
xc_derivatives(mix, Val(1), 0.3, 0.1)

# A meta-GGA term next to a GGA term is refused:

try
    XC(((1.0, pbe_x()), (1.0, tpss_c())))
catch err
    err
end

# ## A generated functional
#
# `math_functional` builds one of the functionals that are generated from the formulas in the
# package, and `MATH_FUNCTIONALS` lists them:

length(MATH_FUNCTIONALS)

#-

g = math_functional(Val(:rpbe_x))                    # RPBE exchange
xc_derivatives(g, Val(1), 0.3, 0.1)

# The first call of a functional at an order compiles its code.
