# Functions of the format on Taylor numbers

What every function of `math/FORMAT.md` needs on a series, in `PureTaylor/src/special.jl` unless noted. c_k = f⁽ᵏ⁾(x)/k! are
the normalized derivatives at the value x. DLMF: NIST Digital Library of Mathematical Functions, https://dlmf.nist.gov,
the sections named here were read for this list. "On the series" means that the scalar algorithm runs on x + h, so
its derivatives need no recurrence.

| function | defining equation and recurrence | value | state |
|---|---|---|---|
| sqrt, cbrt, x^p, exp, expm1, log, log1p, atan | `PureTaylor/src/univariate.jl`, `fast.jl` | same | existed |
| sin, cos, sinh, cosh | s′ = c, c′ = ∓s: s_k = c_{k−1}/k, c_k = ∓s_{k−1}/k | Base | written |
| tan, tanh | y′ = 1 ± y²: (k+1)·y_{k+1} = ±Σ y_i·y_{k−i}, y_1 = 1 + tan² or 1/cosh² | Base | written |
| asin, acos, asinh, acosh, atanh | y′ = q^r, q quadratic: k·q_0·p_k = (r−k+1)·q_1·p_{k−1} + (2r−k+2)·q_2·p_{k−2}, y_{k+1} = p_k/(k+1) | Base; `fast_asinh` by log1p | written |
| erf, erfc | y′ = ±(2/√π)·exp(−x²): (k+1)·u_{k+1} = −2(x·u_k + u_{k−1}) for exp(−(x+h)²) | \|x\| ≤ 2: DLMF 7.6.2, terms of one sign; above: erfcx | written |
| erfcx | y′ = 2xy − 2/√π: (k+1)·c_{k+1} = 2x·c_k + 2c_{k−1}; upward for x ≤ 2, downward and normalized by c_1 = 2x·c_0 − 2/√π above, where the c_k alternate and nothing cancels | x > 2: the same downward run | written |
| expint_e1x, expint_e1 | f′ = f − 1/x: (k+1)·f_{k+1} = f_k − (−1)^k/x^{k+1} for x < 2 | x < 2: DLMF 6.6.2; above: the fraction DLMF 6.9.1 on the series | written |
| lambertw | W·e^W = x (DLMF 4.13.1): K steps w ← w − (w − u·e^{−w})/(1 + w_0) on the series u | Halley's iteration, start log1p(x), near −1/e from DLMF 4.13.9_1 | written |
| dilog | y′ = −ln(1−x)/x (DLMF 25.12.2), on the series | \|x\| ≤ 1/2: DLMF 25.12.1; else 25.12.3 and 25.12.6 | written |
| besseli0, besseli1 | DLMF 10.32.3 on the series | trapezoidal rule on [0, π] | written |
| besselk0, besselk1 | DLMF 10.32.9 on the series | trapezoidal rule in t | written |
| airyai, airyaiprime, airybi, airybiprime | y″ = xy (DLMF 9.2.1): (k+2)(k+1)·c_{k+2} = x·c_k + c_{k−1}, from c_0 = y and c_1 = y′ | DLMF 9.4.1 to 9.4.4 near 0; an asymptotic form for large \|x\| is still to be chosen | not written: no math file uses them |

Notes for the first run and for speed:

- `erfc` is formed as 1 − erf up to x = 2, where it is 0.0047: its relative error grows to about 200 eps there.
- The loops of `erfcx`, `expint_e1x`, the dilogarithm and the Bessel functions have a fixed number of steps chosen for
  the precision, 40 to 120 in Float64. A functional that spends its time there needs a rational approximation of the
  value; the derivatives can stay. Cody's approximations of erf and erfc are in
  `QuantumEngine/src/integrals/special.jl`; the two packages should share one copy when that is done.
- `PureXC/src/lda/erf_attenuation.jl` has a vectorized erfc for x ≥ 5/3, used by `attenuation_erf`, `attenuation_j2`
  and `attenuation_j3`, which serve most uses of `erf` in the math files.
