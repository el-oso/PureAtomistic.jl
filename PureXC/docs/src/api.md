# API

## Module

```@docs
PureXC.PureXC
```

## Evaluation

```@docs
xc_derivatives
energy_density
xc_evaluate!
xc_outputs
zk
```

## Functionals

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

```@docs
PureXC.Thresholds
PureXC.default_thresholds
```
