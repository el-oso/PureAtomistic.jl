# gga_x_mpw91: modified Perdew–Wang 1991 exchange (Adamo and Barone)

## 1. Identifier

- Libxc identifier `gga_x_mpw91`, number 119 (`XC_GGA_X_MPW91`, "mPW91 of Adamo & Barone", in
  the public header `xc_funcs.h`).
- Family GGA, kind exchange.
- Spin cases: spin-restricted (inputs n, σ) and spin-polarized (inputs n_α, n_β, σ_αα,
  σ_αβ, σ_ββ).
- Use: the exchange of the mPW family. Libxc's public API reports its own hybrids built on it,
  `hyb_gga_xc_mpw1pw` (418) as 0.75 · gga_x_mpw91 + 1.0 · gga_c_pw91 (134) with exact-exchange
  coefficient 0.25, and `hyb_gga_xc_mpw1k` (405) as 0.572 · gga_x_mpw91 + 1.0 · gga_c_pw91 with
  0.428 (measured through `xc_aux_func_ids` and `xc_aux_func_weights`). Libxc 7.0.0 has no
  mPW2PLYP entry in `xc_funcs.h`; the double hybrid's weights are not part of this spec.

## 2. References

- [AB98] C. Adamo, V. Barone, J. Chem. Phys. 108, 664 (1998), doi:10.1063/1.475428. The
  reference Libxc lists for this functional. **Not read for this spec**: no copy could be
  opened (the publisher's full text needs a subscription; a third-party PDF link returned an
  empty page). Its equation numbers are therefore **not checked**, and every equation below is
  taken from [LM23] and confirmed against Libxc's outputs to rounding (section 9).
- [LM23] S. Lehtola, M. A. L. Marques, "Reproducibility of density functional approximations:
  how new functionals should be reported", J. Chem. Phys. 159, 114116 (2023),
  doi:10.1063/5.0167763; read as arXiv:2307.07474v2 (23 Aug 2023) in its HTML version. Its text
  before Eq. (11) attributes the x-form of PW91 exchange to "the literature", its refs. 109
  (P. M. W. Gill, Mol. Phys. 89, 433 (1996)) and 64, which is [AB98]; so (E2) is [AB98]'s own
  way of writing PW91 exchange, as reported second-hand by [LM23]. Read for this spec: Eqs. (6)–(7)
  (x_σ and s_σ), Eq. (10) (PW91 exchange in s_σ), Eq. (11) (the PW91 exchange written in x_σ,
  with parameters b, c, d), Eq. (12) (A_x), Eq. (13) and the text around it, and footnote 65,
  which reports, second-hand from a code comment in NWChem, that Adamo confirmed misprints in
  [AB98]: b = 0.00426 instead of the 0.0046 printed in the text, and an exponent of 3.72, not
  the 3.73 printed.
- [PW91] J. P. Perdew, J. A. Chevary, S. H. Vosko, K. A. Jackson, M. R. Pederson, D. J. Singh,
  C. Fiolhais, Phys. Rev. B 46, 6671 (1992), doi:10.1103/PhysRevB.46.6671, and erratum Phys.
  Rev. B 48, 4978 (1993). The PW91 exchange that mPW91 modifies. **Not read**; its form is
  taken from [LM23] Eq. (10), and nothing in this spec depends on it beyond the shared shape.
- [PBE] J. P. Perdew, K. Burke, M. Ernzerhof, Phys. Rev. Lett. 77, 3865 (1996),
  doi:10.1103/PhysRevLett.77.3865. Used for the exact spin-scaling relation (its Eq. (11)),
  as in `gga/gga_x_pbe.md`.

## 3. Variables and units

Hartree atomic units.

| symbol | meaning | unit |
|---|---|---|
| n_α, n_β, n | spin and total densities | bohr⁻³ |
| σ_αα = ∇n_α·∇n_α, σ_αβ = ∇n_α·∇n_β, σ_ββ = ∇n_β·∇n_β | contracted spin-density gradients (Libxc's inputs) | bohr⁻⁸ |
| σ = ∇n·∇n | restricted input | bohr⁻⁸ |
| x_σ = \|∇n_σ\| / n_σ^{4/3} = √σ_σσ / n_σ^{4/3} | reduced gradient of spin channel σ ([LM23] Eq. (7)) | — (bohr⁰ in atomic units) |
| p_σ = x_σ² = σ_σσ / n_σ^{8/3} | its square, the variable the evaluation form (E2a) uses | — |
| s_σ = x_σ / (2 (6π²)^{1/3}) | PBE reduced gradient of the density 2n_σ ([LM23] Eq. (6); `gga/gga_x_pbe.md`) | — |
| e | exchange energy per volume | hartree bohr⁻³ |

x_σ is dimensionless only in atomic units (as in `gga/gga_x_b88.md`); b, β, c and the
coefficient 10⁻⁶ below are numbers in these units. 2 (6π²)^{1/3} = 7.795554179441508; its
inverse is X_s = 0.1282782438530422.

Outputs follow Libxc's layout, as in `gga/gga_x_pbe.md`: `zk` = e/n; `vrho` (α, β); `vsigma`
(αα, αβ, ββ); second derivatives `v2rho2`, `v2rhosigma`, `v2sigma2` in the orders listed
there. Restricted: one entry each, derivatives with respect to n and σ.

## 4. Equations

(E1) Spin-polarized energy, written per spin channel ([LM23] Eq. (11) is the enhancement
factor of this form; the per-channel energy is the exact spin scaling (E4)):

    E_x = Σ_σ ∫ d³r e_σ(n_σ, σ_σσ),    e_σ(n_σ, σ_σσ) = −C_x n_σ^{4/3} F(x_σ)

where −C_x n_σ^{4/3} is the local spin-density exchange of channel σ (`lda/lda_x.md`, (E3)),
C_x = |A_x| = (3/2)(3/(4π))^{1/3} = (3/4)(6/π)^{1/3} ([LM23] Eq. (12) gives
A_x = −(3/2)(3/(4π))^{1/3}).

(E2) Enhancement factor, [LM23] Eq. (11), with mPW91's parameters (section 5):

    F(x) = 1 + (1/C_x) · [ b x² − (b − β) x² exp(−c x²) − 10⁻⁶ x^d ]
                       / [ 1 + 6 b x sinh⁻¹ x + 10⁻⁶ x^d / C_x ]

with sinh⁻¹ x = ln(x + √(x² + 1)). The parameter b appears in three places (numerator twice,
the 6b of the denominator); d is not an integer (3.72), so x^d is not a polynomial term.

(E2a) Evaluation form. (E2) is algebraically equal to

    F = [ 1 + 6 b g(p) + N(p)/C_x ] / [ 1 + 6 b g(p) + 10⁻⁶ p^{d/2} / C_x ],
    N(p) = β p + (b − β) p (1 − exp(−c p)),
    g(p) = x sinh⁻¹ x = p · h(p),   h(p) = sinh⁻¹(√p)/√p,
    p = x² = σ_σσ / n_σ^{8/3}

(the term −10⁻⁶ x^d of the numerator of (E2), divided by C_x, cancels the same term added by
the 1 of "1 + …/…"). PureXC evaluates (E2a), for three reasons, each measured or exact:

- **Large x.** As x → ∞, F → 0 like (b/10⁻⁶) x^{2−d} = 4260 x^{−1.72}, so in (E2) the
  quotient tends to −1 and "1 + quotient" cancels. (E2) in Float64 loses relative accuracy in F:
  of order 1e-13 at s_σ = 1e3 (x_σ = 7.8e3), 1e-12 to 1e-11 at s_σ = 1e4, 1e-10 at 1e5 and
  2e-8 at 1e6; (E2a) in Float64 stays at 1.5e-15 to 3.3e-15 over the same range (both against
  (E2) in BigFloat, restricted, n = 1, σ = 4 x_σ² (n/2)^{8/3} with x_σ = s_σ/X_s, that is
  σ ≈ 3.828312e7, 3.828312e9, 3.828312e11, 3.828312e13). The (E2) magnitudes are
  representative only: they depend on the exact Float64 σ and on the order of the Float64
  operations, and two implementations of (E2) gave values differing by up to a factor of 5 at
  the same s_σ. The numerator of (E2) changes sign at x = (b/10⁻⁶)^{1/(d−2)}
  = 128.86.
- **The exponential term.** N(p) as written has two non-negative terms, so it has no
  cancellation; the form b p − (b − β) p e^{−cp} of (E2) cancels by a factor of at most
  b/β = 2.25 at small p (harmless, but (E2a) has none). 1 − exp(−c p) is evaluated without
  cancellation at small p (as −expm1(−c p)).
- **Small x.** g(p) = x sinh⁻¹ x is an even, smooth function of x, so it is written as a
  function of p, not composed through √σ: h(p) = 1 − p/6 + 3p²/40 − 5p³/112 + 35p⁴/1152 − …
  (the series of sinh⁻¹(y)/y in y² = p). In general h(p) = Σ_{k≥0} a_k p^k with
  a_k = (−1)^k (2k)! / (4^k (k!)² (2k+1)), equivalently a_0 = 1 and
  a_k/a_{k−1} = −(2k−1)² / (2k(2k+1)) (checked exactly in rational arithmetic for k ≤ 30);
  the series converges for |p| < 1. All derivatives of g with respect to p are then finite at
  p = 0. The series is used below a switch point p_s and a closed form above it. The switch
  point and the number of terms are chosen together, for the highest derivative order used
  (up to 10 for the BigFloat gate): at p ≤ p_s the first omitted term of each Taylor
  coefficient of h at p, up to that order, must be below eps of that coefficient. A criterion
  on the value alone is not enough, since the k-th Taylor coefficient is a series in the
  later a_j with growing binomial weights. Above p_s the derivatives of h must not be
  formed by differentiating sinh⁻¹(√p)/√p through √p: h′(p) = [1/(2√(1 + p)) − h(p)/2]/p, and
  the two terms in brackets are each ≈ 1/2 at small p while their difference is ≈ −p/6, so
  about log₁₀(3/p) digits are lost in h′ (2.5 at p = 1e-2), and more in higher derivatives.
  h satisfies the linear differential equation 4p(1 + p) h″ + (6 + 8p) h′ + h = 0 (derived by
  differentiating the closed form; residual 2e-301 at p = 0.3 in 2000-bit BigFloat), which
  gives the higher Taylor coefficients at p from the first two through a recurrence. The
  function g(p) = x_σ sinh⁻¹ x_σ = p h(p) is the same function as the x_σ sinh⁻¹ x_σ term of
  `gga/gga_x_b88.md` (E1) (there with coefficient γβ, here 6b), so one evaluation of h and its
  coefficients serves both (section 6). The term p^{d/2} = σ_σσ^{1.86} n_σ^{−4.96} is written
  in p (or directly in σ_σσ and n_σ), not through x^d = (√p)^d.

No spin-polarization variable ζ appears: each channel uses its own n_σ and σ_σσ, so there is
no 1 ± ζ factor to write accurately.

(E3) Spin-restricted energy density: n_α = n_β = n/2 and σ_αα = σ_ββ = σ/4, so

    e(n, σ) = 2 e_σ(n/2, σ/4) = −2 C_x (n/2)^{4/3} F(x_σ),   x_σ² = (σ/4) / (n/2)^{8/3}
            = 2^{2/3} σ / n^{8/3}

(E4) Spin-polarized energy density:

    e(n_α, n_β, σ_αα, σ_αβ, σ_ββ) = e_α(n_α, σ_αα) + e_β(n_β, σ_ββ)

This is the exact spin scaling [PBE] Eq. (11), E_x[n_α, n_β] = (E_x[2n_α] + E_x[2n_β])/2,
applied pointwise, as in `gga/gga_x_b88.md` (E4). With n_α = n_β = n/2 and
σ_αα = σ_αβ = σ_ββ = σ/4, (E4) equals (E3) (measured: Libxc's restricted zk at (n, σ) =
(0.4, 0.08) and polarized zk at (0.2, 0.2), (0.02, 0.02, 0.02) are both
−0.547527204383528). The energy does not depend on σ_αβ; Libxc reports vsigma_αβ = 0 and zero
for every second derivative involving σ_αβ (probe "σ_αβ independence", section 7).

(E5) Small-x expansion, from (E2a) (derived here, not in [LM23]):

    F(p) = 1 + (1/C_x) [ β p − 10⁻⁶ p^{d/2} + ((b − β) c − 6 b β) p² + O(p^{1+d/2}) ]

The leading coefficient β/C_x in p is 10/81 in s_σ², the gradient-expansion coefficient:
β/(C_x X_s²) = 0.12345679012345678 = 10/81 (computed). The second term, −10⁻⁶ p^{1.86}/C_x,
is not analytic at p = 0 (section 7, "Limits").

## 5. Constants

| constant | value | source | status |
|---|---|---|---|
| b | 0.00426 | [AB98] prints 0.0046 in the text; [LM23] footnote 65 reports Adamo's correction to 0.00426; Libxc API `_bt` = 0.00426 | checked against Libxc |
| d | 3.72 | [AB98] prints 3.73; [LM23] footnote 65 reports 3.72; Libxc API `_expo` = 3.72 | checked against Libxc |
| c | 100 X_s² = 25/(6π²)^{2/3} = 1.6455307846020557… | [LM23] gives c = 1.6455 for the same form (with PW91's b and d = 4); Libxc API `_alpha` = 100.0, the coefficient of s_σ² in the exponent | checked against Libxc |
| β | 5 (36π)^{−5/3} = 0.0018903811666999262… | [LM23] after Eq. (11) | paper (via [LM23]) |
| C_x = (3/2)(3/(4π))^{1/3} = (3/4)(6/π)^{1/3} | 0.9305257363491000… | [LM23] Eq. (12); `lda/lda_x.md` (E3) | paper |
| coefficient of x^d | 10⁻⁶ (exactly) | [LM23] Eq. (11) | paper (via [LM23]) |
| the "6" of 6 b x sinh⁻¹ x | 6 | [LM23] Eq. (11) | paper (via [LM23]) |
| X_s = 1/(2 (6π²)^{1/3}) | 0.1282782438530422 | [LM23] Eq. (6) | paper |
| 6 b / X_s (coefficient of s sinh⁻¹(s/X_s) in s form) | 0.19925436482652495 | derived | — |
| 10⁻⁶ / C_x | 1.0746613026776463e-6 | derived | — |

Measured consequences of each choice (restricted, 96 points with s > 0 of the grid of section
9, largest relative difference from Libxc 7.0.0 over orders 0–2; with Libxc's values all
outputs agree to 7.4e-14):

- c = 1.6455 (the rounded value of [LM23] for PW91) instead of 100 X_s²: 1.0e-8 (zk),
  3.8e-6 (vsigma), 3.0e-6 (v2rhosigma), 2.2e-5 (v2sigma2). This exceeds the 1e-6 floor, so c
  must be 100 X_s², not 1.6455. In the s variable the rounded c corresponds to an exponent
  coefficient of 99.998129199 ([LM23] Eq. (13)) instead of 100.
- d = 3.73: up to 2.3e-2 (zk), 0.64 (v2rho2).
- b = 0.0046: up to 3.9e-2 (zk), 1.6 (v2rho2).

So Libxc's mPW91 is (E2) with b = 0.00426, d = 3.72, c = 100 X_s², β = 5(36π)^{−5/3}, and
PureXC uses these as defaults.

Libxc's description of `_bt` reads "a = 6 bt/X2S"; that is, the coefficient of
s_σ sinh⁻¹(s_σ/X_s) in the s-form of (E2) is 6b/X_s. What Libxc's `X2S` is was not checked
beyond this description; the value X_s above reproduces Libxc's outputs.

## 6. Building blocks

- `lda/lda_x.md`: the local exchange −C_x n_σ^{4/3} per channel and the spin scaling (this
  functional with F ≡ 1 is lda_x).
- `gga/gga_x_pbe.md`: output layout, thresholds rule and spin-scaling structure.
- `gga/gga_x_b88.md`: the same per-channel x_σ variable, the same sinh⁻¹ term (here with
  coefficient 6b): g(p) = x_σ sinh⁻¹ x_σ = p h(p) of (E2a) is the same function of
  p = x_σ², the same thresholds rule and the same weak-channel behavior of Libxc.

## 7. Domain, thresholds and limits

Domain: n_α, n_β ≥ 0, σ_αα, σ_ββ ≥ 0, σ ≥ 0. Negative density or σ, NaN or Inf is a caller
error (design: throws), as is σ_αβ² > σ_αα σ_ββ beyond a rounding bound.

### PureXC rule

Parameters: density threshold n_thr (default 1e-15) and gradient threshold σ_thr (default
1.0000000000000027e-20 in Float64), both as Libxc 7.0.0 reports them for this functional.
The rule is the one of `gga/gga_x_pbe.md` and `gga/gga_x_b88.md`; its application to this
functional was checked against Libxc outputs (below):

1. If the total density n < n_thr, the energy and every derivative are zero.
2. Otherwise each spin channel is treated separately: a channel with n_σ ≤ n_thr contributes
   zero to e and every derivative. Restricted input is n_α = n_β = n/2, so its energy is zero
   for n ≤ 2 n_thr.
3. σ_σσ (restricted: σ) is raised to max(σ_σσ, σ_thr²) = max(σ_σσ, 1.0000000000000052e-40).
   The derivatives at a raised σ are those of (E1)–(E4) at the floor, not zero.

Rule 3 keeps p_σ > 0 in exact arithmetic (and in Float64), which this functional needs more
than PBE or B88: the derivatives of p^{d/2} of order 2 and higher in σ diverge at p = 0
("Limits"). In Float32 it does not; see "Float32 at the σ floor" below.

At the floor, restricted, p_σ = 2^{2/3} σ_thr² / n^{8/3} = 1.5874e-40 / n^{8/3}. This is O(1)
for n ≲ 1e-14 (p_σ = 0.0848, x_σ = 0.291, s_σ = 0.037 at n = 3e-15) and small only at larger
n (p_σ = 1.59e-40 at n = 1). So the floor is the small-x regime of "Limits" only away from the
density threshold.

### Libxc behavior (information; checked against Libxc 7.0.0 outputs, probe "thresholds")

- Rule 1 and 2, restricted, σ = 0: zk = vrho = vsigma = 0 for n ∈ {0.999, 1.0, 1.001, 1.999,
  2.0} × 1e-15; at n = 2.001e-15, zk = −9.313480192360068e-6 and vsigma =
  −1.647702454943698e17 ((E3) at σ = σ_thr² in BigFloat: −9.31348019236007e-6 and
  −1.6477024549436957e17).
- Polarized, total density below n_thr: (n_α, n_β) = (0.6, 0.3) × 1e-15 gives zk = 0;
  n_α = n_β = 0.9995e-15 gives zk = 0; n_α = n_β = 1.0005e-15 gives
  zk = −9.343936946268306e-6.
- Polarized (n_α, n_β) = (0.01, 0), (0.01, 5e-16) and (0.01, 1e-15) with σ = (1e-3, 0, 0) give
  identical outputs (zk = −0.28469587014581527, vrho_β = 7.767826458288519e-17,
  vsigma_ββ = 0, v2rho2_ββ = 2.42014495813777e-14, v2sigma2_ββ,ββ = 0): the β channel
  contributes zero, as rule 2 states. At (0.01, 1.0000001e-15), the first density above the
  threshold, Libxc gives vrho_β = −1.2336613904645627e-5 and vsigma_ββ = −4.374415642980866e17,
  against (E4) in BigFloat −1.2339809514777812e-5 and −4.37908240913645e17 (the weak-channel
  difference below).
- Rule 3, restricted n = 3e-15: σ ∈ {0, 0.5, 1.0} × σ_thr² give identical outputs
  (zk = −1.0653990399051974e-5, vsigma = −7.21115735493165e16, v2sigma2 =
  −1.5240665875973647e56); 1.5 σ_thr² and 2 σ_thr² give different values. (E3) at σ = σ_thr²
  gives zk = −1.0653990399051976e-5, vsigma = −7.211157354931654e16 and v2sigma2 =
  −1.5240665875973651e56, so Libxc's derivatives are those at the floor. These are derivatives
  at the floor with x_σ = 0.291 (p_σ = 0.0848), not instances of the x_σ → 0 limit of
  "Limits" (that limit formula gives −5.504666860448229e16 for vsigma here). Polarized
  (0.01, 3e-15), σ = (1e-3, 0, f σ_thr²): vsigma_ββ = −5.255140071604288e16 for f ∈ {0, 1},
  −5.654642654596409e16 for f = 1.5.
- σ_αβ independence: at (n_α, n_β) = (0.3, 0.1), σ_αα = 0.02, σ_ββ = 0.01 and
  σ_αβ ∈ {−1e-3, 0, 3e-4}, every output at orders 0–2 is identical, and vsigma_αβ and every
  second derivative involving σ_αβ are exactly 0. (Entries that are zero in exact arithmetic
  but not involving σ_αβ, v2rho2_αβ, v2rhosigma α-ββ and β-αα, are 1.1e-17, 6.7e-17 and
  −4.2e-18: rounding.)
- Libxc additionally clamps σ_αβ (see `gga/gga_c_pbe.md`); exchange does not depend on σ_αβ,
  so this has no effect here.
- A weak channel next to a strong one (the same behavior as `gga/gga_x_b88.md`): with
  n_α = 0.01, σ = (1e-3, 0, floor), the relative difference of Libxc's vrho_β and vsigma_ββ
  from (E4) in BigFloat is 1.0e-4 and 4.1e-4 at n_β = 1.5e-15, 9.6e-8 and 3.8e-7 at 1.5e-12,
  1.4e-10 and 5.4e-10 at 1.5e-9, each below eps(Float64) · n / (2 n_β) (7.4e-4, 7.4e-7,
  7.4e-10). The cause was not checked. zk is not affected beyond rounding. These points are
  excluded from agreement claims in the same way as the 1 ± ζ points of the oracle suite;
  PureXC evaluates (E4) per channel and need not reproduce this.
- Libxc's ζ threshold 2.220446049250313e-16 has no other measurable effect in these probes;
  it is not part of the PureXC rule.
- Large x (probe "large"): Libxc 7.0.0 loses accuracy at large reduced gradient as (E2) in
  Float64 does (section 4, (E2a)). Restricted, n = 1, relative difference from (E2) in
  BigFloat, orders of magnitude at s = 1e3, 1e4, 1e5, 1e6 (s the PBE reduced gradient of the
  total density, equal to s_σ when restricted; inputs σ as in section 4): zk about 1e-13,
  1e-11, 2e-10, 4e-9 to 1e-8; vsigma about 1e-13, 2e-12 to 6e-12, 5e-10, 5e-8; v2sigma2 about
  4e-13, 6e-11, 2e-9, 2e-8. The exact digits depend on the input σ; two independent probes
  agree to within a factor of about 5. Up to s = 300 every
  output agrees to 6.2e-14. The oracle grid stops at s = 10, where this has no effect. PureXC
  follows (E2a), which is accurate there; such points, if compared, need a tolerance that
  covers Libxc's error.
- v2sigma2 at very small reduced gradient (probe "small"). Libxc's v2sigma2 departs from
  (E1)–(E4) when x_σ is tiny, while zk, vrho and vsigma at the same points agree to rounding.
  Restricted, ratio of Libxc's v2sigma2 to (E3) in BigFloat (exact derivatives of the
  formula, see section 9). At fixed x_σ the ratio does not depend on n (equal to 9 digits for
  n = 1e-3, 1, 1e3 at x_σ = 1e-10, 1e-12, 1e-14), but it is not a smooth or monotone function
  of x_σ: neighboring points scatter by orders of magnitude. Sample points: 1 − 4.5e-10 at
  x_σ = 1e-10, 1 − 8.0e-7 at 1e-12, 1 − 5.2e-6 at 1e-14, 1 − 8.9e-4 at 1e-16. Largest
  |ratio − 1| over dense log-spaced scans (n = 1; two independent scans, 50 and about 20
  points per decade): up to 1.8e-3 for x_σ in [1e-14, 1e-13), up to 4.0e-5 in [1e-13, 1e-12)
  (attained at 1e-13), up to 8.0e-7 in [1e-12, 1e-11) (attained at 1e-12), up to 6.3e-8 in
  [1e-11, 1e-10), up to 4.4e-9 in [1e-10, 1e-9). With σ at the floor, 1 − 6.2e-5 at n = 1
  (x_σ = 1.3e-20), 1 + 7.4e-4 at n = 1e-3, 1 − 4.6e-6 at n = 1e3. The cause was not checked;
  **not settled**. PureXC follows (E1)–(E4); points with x_σ < 1e-11 are excluded from the
  v2sigma2 agreement claim at 1e-6 (above that cutoff the dense scans give at most 6.3e-8, a
  margin of 16; a cutoff at 1e-12 would leave a margin of only 1.25), or compared with a tolerance that covers this difference.

### Limits

- x_σ → 0 (from (E5)): e_σ → −C_x n_σ^{4/3} (lda_x) and F = 1 + (10/81) s_σ² + … . The first
  derivative is finite: ∂e_σ/∂σ_σσ → −β n_σ^{−4/3}, restricted ∂e/∂σ → −(β/2)(n/2)^{−4/3}
  (at n = 1 with σ at the floor, p_σ = 1.59e-40: the limit −(β/2)(1/2)^{−4/3} =
  −0.002381731024250066, (E3) in BigFloat −0.002381731024250066, Libxc
  −0.0023817310242500657). Near the density threshold the floor is not small x (rule 3
  above): at n = 3e-15 the limit formula and the derivative at the floor differ by 31 %.
- **Higher σ derivatives diverge at x_σ → 0.** Because d/2 = 1.86 < 2, the term
  −10⁻⁶ p^{d/2}/C_x of (E5) gives, per channel,

      ∂²e_σ/∂σ_σσ² = 10⁻⁶ (d/2)(d/2 − 1) p_σ^{d/2−2} n_σ^{−4} + 2 [ 6bβ − (b − β) c ] n_σ^{−4} + o(n_σ^{−4})
                   = 1.5996e-6 · p_σ^{−0.14} n_σ^{−4} − 7.7019e-3 · n_σ^{−4} + …

  which tends to +∞ as p_σ → 0, and in general ∂^k e_σ/∂σ_σσ^k ∝ p_σ^{1.86−k} n_σ^{4/3−8k/3}
  for k ≥ 2. This is a property of the functional as published, not of rounding: PureXC's
  derivatives by automatic differentiation of (E2a) reproduce it, and rule 3 keeps them finite
  (σ ≥ 1e-40) in exact arithmetic and in Float64; in Float32 see the next bullet. Measured: restricted v2sigma2 · n⁴ is −0.01539 at x_σ = 1e-2, −0.01338 at
  1e-10, −0.00807 at 1e-12, +0.0112 at 1e-14, +0.0812 at 1e-16, +1.178 at the floor with n = 1
  ((E3) in BigFloat). Restricted, n_σ = n/2 and σ_σσ = σ/4, so by the chain rule restricted
  v2sigma2 = 2 · (1/16) · ∂²e_σ/∂σ_σσ² = 2 n^{−4} [1.5996e-6 · p_σ^{−0.14} − 7.7019e-3] at
  p_σ = 2^{2/3} σ / n^{8/3}; at the floor with n = 1, p_σ = 1.59e-40, the per-channel terms
  0.597 and −0.0077 become 2 · 0.597 = 1.19 and 2 · (−0.0077) = −0.0154, sum 1.18 (Libxc
  1.17836, (E3) in BigFloat 1.17843). Mixed
  derivatives of order k ≥ 2 in σ_σσ share the singularity.
  Tests at orders ≥ 2 near σ = 0 compare with these values,
  not with an analytic limit.
- **Float32 at the σ floor.** In Float32 the floor does not keep p_σ, or p_σ^{d/2}, usable.
  Measured in pure Float32, restricted, p_σ = (σ/4)/(n/2)^{8/3} and 2^{2/3}σ/n^{8/3} giving
  the same thresholds: with σ_thr² = 1e-40 (itself subnormal in Float32), p_σ is subnormal for
  n ≥ 1 and exactly 0 for n ≳ 102 (n_σ ≳ 51); with PureXC's Float32 σ floor
  floatmin(Float32) = 1.18e-38 (`src/thresholds.jl`), p_σ is subnormal from n ≈ 1.19 and
  exactly 0 for n ≳ 609 (n_σ ≳ 304). The factor p_σ^{d/2} = p_σ^{1.86} is below
  floatmin(Float32) for p_σ < 4.05e-21 and is 0 below about 1e-25 (1e-24 gives 3e-45), which at
  the Float32 floor holds for every n ≳ 3.4e-7. The exact second σ-derivative there is finite
  and well inside Float32 range: restricted v2sigma2 at σ = floatmin(Float32) is 0.597 at n = 1,
  1.43e-4 at 10, 3.40e-8 at 100, 7.82e-9 at 150, 2.23e-10 at 400, 8.06e-12 at 1e3 and
  1.91e-15 at 1e4 (at σ = 1e-40: 1.178, 2.80e-4, 6.65e-8, 1.53e-8, 4.36e-10, 1.57e-11,
  3.72e-15); all (E3) in 2000-bit BigFloat. The term p_σ^{d/2−2} that carries these
  derivatives cannot be formed in Float32 from an underflowed p_σ or p_σ^{d/2}: at p_σ = 0
  it is infinite, and a Taylor coefficient of p^{d/2} built from its underflowed value is lost.
  The Float32 gate of AGENTS.md admits no non-finite output where the exact value is below
  floatmax. Resolution: for Float32 inputs, the σ-derivatives of order ≥ 2 are evaluated in an
  arithmetic in which p_σ and p_σ^{d/2} at the floor do not underflow (Float64 suffices: at
  n = 2^45, the largest Float32 density of the B88 domain, p_σ = 1.2e-76 and p_σ^{1.86} = 6.1e-142),
  or points where they do are declared outside the Float32 domain and excluded explicitly.
  Orders 0 and 1 are not affected (F → 1 and ∂F/∂p → β/C_x as the term vanishes).
- x_σ → ∞: F ≈ b x^{2−d} / 10⁻⁶ = 4260 x_σ^{−1.72} → 0, so the exchange energy per channel
  vanishes like n_σ^{4/3} x_σ^{−1.72} (unlike PW91's x^{−2} with d = 4, and unlike B88's
  growth). Measured F: 1.7068 at s_σ = 10 (its range includes a maximum above 1), 0.3916 at
  s_σ = 30, 4.75e-2 at 100, 8.68e-4 at 1e3, 1.64e-5 at 1e4, 5.96e-9 at 1e6.
- **Large p: overflow of p^{d/2}.** With y = s_σ² = X_s² p (the per-channel reduced gradient
  that the exchange family's domain limit bounds): p^{d/2} = p^{1.86} exceeds floatmax for
  p > 2^550.54 (y > 2^544.61) in Float64 and p > 2^68.82 (y > 2^62.89) in Float32, and p itself
  exceeds floatmax(Float64) for y > 2^1018.08 (X_s² = 0.016455307846020558). The family accepts
  y up to 2^1023 in Float64 and 2^127 in Float32 (`_pbe_x_s2_max` of PureXC's PBE exchange), so
  (E2a) as written gives Inf/Inf inside the domain. Form to use for large y: (E2a) with
  numerator and denominator divided by p^{d/2} and every power written in y:

      F = [ X_s² y^{−d/2} + y^{1−d/2} ( 6b h + N̂/C_x ) ] / [ X_s² y^{−d/2} + 6b h y^{1−d/2} + 10⁻⁶ X_s^{2−d}/C_x ]
      h = h(p) = X_s sinh⁻¹(√y/X_s)/√y,    N̂ = N(p)/p = b − (b − β) exp(−100 y)

  (c p = 100 y). It is the same function as (E2a) for every y > 0. y^{−d/2} underflows at large
  y without harm: it enters beside y^{1−d/2} terms larger by a factor y/X_s². Measured with
  second-order jets in y (value and the first two normalized coefficients at y = y₀(1 + u)),
  evaluated in Float64 and in Float32 at every power of two y = 2^32 … 2^1023 (Float64) and
  2^32 … 2^127 (Float32), against (E2) in 2000-bit BigFloat: largest relative error 4.4e-16
  (Float64) and 1.5e-7 (Float32) when the BigFloat reference uses the evaluation type's own
  rounded b and d; against the decimal b = 0.00426, d = 3.72 the Float64 error grows to 6.9e-14
  at y = 2^1022 and the Float32 error to 1.3e-6, which is the sensitivity ln p · Δd of p^{−d/2}
  to the rounding of d, not an evaluation error. At y = 2^1023: F = 1.7999613665443012e-263
  (normal). The form is required above y = 2^544 (Float64) and 2^62 (Float32); it is verified
  from y = 2^32, so a single switch point in [2^32, 2^62] serves both types.
- **The exponential term.** In both forms, exp(−c p) = exp(−100 y) and all its derivatives are
  taken as 0 where c p > 85 (y > 0.85): the scaled derivatives (cp)^k exp(−cp), k ≤ 10, are at
  most 2.4e-18 there (BigFloat), below eps of either type relative to the term b p of N(p) that
  remains, and the exponential's argument stays inside |x| ≤ 85, the Float32 domain of
  PureTaylor's `fast_exp` (|x| ≤ 700 in Float64).
- As a channel empties, its second derivatives diverge like n_σ^{−2/3} (and faster in σ):
  measured Libxc v2rho2_ββ = −3.2026148549129825e9, v2sigma2_ββ,ββ = −5.985645264017763e56 at
  (n_α, n_β) = (0.01, 1.5e-15), σ = (1e-3, 0, 0) raised to the floor.

## 8. Known misprints and ambiguities

- [AB98] prints b = 0.0046 and the exponent 3.73; [LM23] footnote 65 reports, second-hand
  from an NWChem code comment, that Adamo confirmed 0.00426 and 3.72. Libxc reports and uses
  0.00426 and 3.72, and section 5 shows that 0.0046 or 3.73 would change the results by
  percent. Resolved: b = 0.00426, d = 3.72 (checked against Libxc). [AB98] itself was not read,
  so whether it states c, β and the 10⁻⁶ coefficient as [LM23] does is **not checked**.
- c: [LM23] gives c = 1.6455 for the x-form of PW91 exchange; Libxc fixes instead the
  coefficient 100 of s_σ² in the exponent (as in [PW91] Eq. (10) of [LM23]), which is
  c = 100 X_s² = 1.645530784602…; the difference is above the 1e-6 floor (section 5).
  Resolved: c = 100 X_s² (checked against Libxc). Which value [AB98] prints was not checked.
- [LM23] writes the denominator term as 10⁻⁶ x^d / |A_x|; with A_x < 0 this is
  −10⁻⁶ x^d / A_x. PureXC writes it with C_x = |A_x| > 0, so every term of the denominator is
  non-negative and D ≥ 1.
- The sinh⁻¹ argument is x_σ (per channel), with coefficient 6b; in the s variable it is
  sinh⁻¹(s_σ/X_s) with coefficient 6b/X_s. Writing it with the total-density x is wrong (as for
  B88).
- [AB98] equation numbers: not checked (paper not read).

## 9. Libxc oracle

- Identifier `gga_x_mpw91` (number 119), Libxc 7.0.0 through Libxc.jl, `n_spin = 1` and `2`.
- Name "mPW91 of Adamo & Barone", kind exchange, family gga. Flags: exc, vxc, fxc,
  enforce_fhc, dim3. Supported derivatives [0, 1, 2]. Reference listed: doi
  10.1063/1.475428 only.
- External parameters reported by the API (`xc_func_info_get_ext_params_*`): `_bt` = 0.00426
  ("a = 6 bt/X2S"), `_alpha` = 100.0 ("parameter of the exponential term"), `_expo` = 3.72
  ("exponent of the power in the numerator"). For comparison, `gga_x_pw91_mod` (316, "PW91,
  alternate version with more digits") reports the same three parameters with 0.0042, 100.0,
  4.0, and `gga_x_pw91` (109) reports seven s-form parameters 0.19645, 7.7956, 0.2743,
  −0.1508, 0.004, 100.0, 4.0.
- Thresholds reported by the API: dens_threshold 1.0e-15, sigma_threshold
  1.0000000000000027e-20, zeta_threshold 2.220446049250313e-16, tau_threshold 1.0e-20 (unused).
- Not a hybrid: exx_coefficient, cam_alpha, cam_beta, cam_omega report nothing.

Agreement, orders 0–2 (probes "check" and "pol"): (E1)–(E4) and thresholds rules 1–3 in
1200-bit BigFloat, derivatives by BigFloat central finite differences of (E1)–(E4) at the
floored inputs (step 1e-50 relative to the input, nested for second derivatives), against
Libxc 7.0.0 in Float64. Grid: n log-spaced, 12 values from 1e-8 to 1e3. Restricted:
s ∈ {0, 0.01, 0.1, 0.5, 1, 2, 5, 10} (s the PBE reduced gradient of the total density),
96 points. Polarized: ζ ∈ {0, ±0.5, ±0.95, ±(1 − 1e-6)}, each channel at PBE reduced gradient
s_σ ∈ {0.1, 1, 10} (s_σ of 2n_σ, section 3), σ_αβ = ½ √(σ_αα σ_ββ), 252 points. Largest
relative difference per output:

| output | restricted | polarized, \|ζ\| ≤ 0.95 | polarized, \|ζ\| = 1 − 1e-6 |
|---|---|---|---|
| zk | 1.1e-15 | 1.2e-15 | 7.2e-16 |
| vrho | 6.8e-16 | 3.1e-15 | 1.7e-10 |
| vsigma | 2.6e-15 | 6.6e-15 | 3.0e-10 |
| v2rho2 | 7.4e-14 | 2.7e-13 | 9.3e-9 |
| v2rhosigma | 9.4e-15 | 2.5e-14 | 1.3e-9 |
| v2sigma2, s > 0 | 1.1e-14 | 2.3e-14 | 3.0e-10 |
| v2sigma2, s = 0 (σ at the floor) | 7.4e-4 | not measured | not measured |

The |ζ| = 1 − 1e-6 column is the weak-channel effect of section 7. The s = 0 row of v2sigma2
is the small-x behavior of section 7; it is the only output outside 1e-6. Entries that are
zero in (E4) are at most 3.2e-15 of the row's largest entry in Libxc, and vsigma_αβ and the
v2sigma2 entries involving σ_αβ are exactly 0.

Reference values (Libxc 7.0.0, Float64; last column: largest relative difference of the
equations in BigFloat from the Libxc values in the row, orders 0–1):

| input | zk; vrho; vsigma | rel. diff |
|---|---|---|
| n = 1.0e-6, σ = 1.0e-14 | −0.00995205793482731; −0.008886013500601567; −164377.39046880676 | 2.7e-16 |
| n = 0.01, σ = 0.001 | −0.24609971713540324; −0.20366699612002107; −0.4667473502269373 | 1.8e-16 |
| n = 1.0, σ = 0.5 | −0.7407966374485128; −0.9804771893991855; −0.0054387453991235814 | 1.2e-16 |
| n = 100.0, σ = 1.0e4 | −3.4286715765118445; −4.569819950687668; −6.533067480464965e-6 | 3.8e-16 |
| (n_α, n_β) = (0.3, 0.1), (σ_αα, σ_αβ, σ_ββ) = (0.02, 0.005, 0.01) | −0.5780774317722024; −0.8284443773336699, −0.5659566261793934; −0.01983727688634504, 0.0, −0.07953748849484582 | 3.9e-16 |
| (1.0, 0.001), (0.5, 1e-4, 1e-6) | −0.9313016418285627; −1.2374995485044402, −0.1117007596723569; −0.003991484861341079, 0.0, −16.510830482825725 | 1.2e-13 |

The 1.2e-13 of the last row is in the weak β channel (n_β/n = 1e-3) and matches the bound
eps · n/(2n_β) of section 7, as in `gga/gga_x_b88.md` and `gga/gga_x_pbe.md`.

Second-order reference values, restricted (Libxc 7.0.0, Float64; v2rho2; v2rhosigma;
v2sigma2; last column as above, order 2):

| input | v2rho2; v2rhosigma; v2sigma2 | rel. diff |
|---|---|---|
| n = 1.0e-6, σ = 1.0e-14 | −2348.597610903949; −2.3002758348621376e10; 9.081472961513647e18 | 1.1e-14 |
| n = 0.01, σ = 0.001 | 1.357534834988188; −30.549130146208427; 347.9329131617501 | 2.5e-15 |
| n = 1.0, σ = 0.5 | −0.33845202351742965; 0.00871972028827586; −0.0011010448170833123 | 2.5e-16 |
| n = 100.0, σ = 1.0e4 | −0.015265001873078728; 1.210076404493854e-7; −1.271252776619471e-10 | 4.5e-16 |
