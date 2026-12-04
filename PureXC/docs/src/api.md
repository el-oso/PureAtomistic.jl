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
returns the fraction of exact exchange of a hybrid functional.

```@docs
lda_x
lda_c_pw
lda_c_pw_mod
pbe_x
pbe_c
pbe
lda_c_vwn
lda_c_vwn_rpa
b88_x
lyp_c
b3lyp
XC
exx_fraction
```

## Functional types

The kinds of object behind the functionals. Most users do not need them; they matter when
changing a functional's parameters or adding a functional.

```@docs
AbstractFunctional
AbstractLDA
AbstractGGA
family
kind
PureXC.LDAExchange
PureXC.PW92Correlation
PureXC.PBEExchange
PureXC.PBECorrelation
PureXC.VWNCorrelation
PureXC.VWNRPACorrelation
PureXC.B88Exchange
PureXC.LYPCorrelation
```

## Thresholds

The small densities and gradients below which a functional is cut off or held constant (see
[Thresholds and domain](thresholds.md)).

```@docs
PureXC.Thresholds
PureXC.default_thresholds
```
