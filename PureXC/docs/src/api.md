# API

The reference for every public name of PureXC. Terms are explained in the
[Glossary](glossary.md).

## Module

```@docs
PureXC.PureXC
```

## Evaluation

The functions that compute the energy and its derivatives, at one point or for arrays of points.

```@docs
xc_derivatives
energy_density
xc_evaluate!
xc_outputs
zk
```

## Functionals

Each of these functions creates a functional. `XC` builds a weighted sum, and `exx_fraction`
returns the fraction of exact exchange of a hybrid functional and `pt2_fractions` the
fractions of second-order correlation of a double hybrid. No output includes exact exchange,
second-order correlation or a dispersion correction; the calling program adds them.

```@docs
lda_x
lda_c_pw
lda_c_pw_mod
lda_c_pz
pbe_x
pbe_c
pbe
lda_c_vwn
lda_c_vwn_rpa
b88_x
mpw91_x
lyp_c
p86_c
tpss_x
tpss_c
tpss
scan_x
scan_c
scan
m06l_x
m06l_c
m06l
m062x
pbe_vdw
b88_vdw
m062x_x
m062x_c
wb97x_d
exact_exchange
wb97m_v
ExactExchange
exact_exchange_terms
PureXC.AttenuatedExchange
PureXC.MathMix
math_functional
MATH_FUNCTIONALS
xc_potential
xc_potential!
xc_device
b3lyp
b2plyp
dsd_pbep86
DSD_PBEP86_SET_A
mpw2plyp
XC
exx_fraction
pt2_fractions
```

## Functional types

The kinds of object behind the functionals. Most users do not need them; they matter when
changing a functional's parameters or adding a functional.

```@docs
AbstractFunctional
AbstractLDA
AbstractGGA
AbstractMGGA
family
kind
PureXC.LDAExchange
PureXC.PW92Correlation
PureXC.PZ81Correlation
PureXC.PBEExchange
PureXC.PBECorrelation
PureXC.VWNCorrelation
PureXC.VWNRPACorrelation
PureXC.B88Exchange
PureXC.LYPCorrelation
PureXC.P86Correlation
PureXC.MPW91Exchange
PureXC.TPSSExchange
PureXC.TPSSCorrelation
PureXC.SCANExchange
PureXC.SCANCorrelation
PureXC.M06Exchange
PureXC.M06Correlation
PureXC.WB97XD
PureXC.WB97MV
PureXC.MathLDA
PureXC.MathPotential
PureXC.AbstractLaplacianMGGA
```

## Thresholds

The small densities and gradients below which a functional is cut off or held constant (see
[Thresholds and domain](thresholds.md)).

```@docs
PureXC.Thresholds
PureXC.default_thresholds
```

## Nonlocal correlation

A nonlocal correlation term is a functional of the whole grid. [`xc_evaluate!`](@ref) evaluates the
semilocal part of a functional only and ignores the term; `nonlocal_term(f)` returns the term a
functional asks for. The grid calls sum over every pair of points above the term's density
threshold; `nlc_prepare!` and `nlc_accumulate!` let a caller spread the outer points over its own
threads.

```@docs
nonlocal_term
PureXC.NonlocalCorrelation
PureXC.NLCWorkspace
nlc_workspace
nlc_prepare!
nlc_accumulate!
nlc_evaluate!
vv10
PureXC.VV10Correlation
vdw_df1
PureXC.VdWDFCorrelation
nlc_parameters
```

## Code generation

```@docs
PureXC.CodeGen
```
