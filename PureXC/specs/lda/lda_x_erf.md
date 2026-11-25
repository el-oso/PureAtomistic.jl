# lda_x_erf: short-range (erfc-attenuated) LDA exchange

This spec is the single definition of the short-range attenuation factor F used by the
range-separated hybrids `hyb/hyb_gga_xc_wb97x_d.md` and `hyb/hyb_mgga_xc_wb97m_v.md`: one
variable, one series and one evaluation rule. Those specs cite it and convert their own
variable to the one used here.

## 1. Identifier

- Libxc identifier `lda_x_erf`, number 546 (`XC_LDA_X_ERF` in `xc_funcs.h`; the API name is
  "Short-range LDA exchange with error function kernel (erfc)").
- Family LDA, kind exchange.
- Spin cases: spin-restricted (input n) and spin-polarized (inputs n_α, n_β).

## 2. References

- [CHG08b] J.-D. Chai, M. Head-Gordon, J. Chem. Phys. 128, 084106 (2008),
  doi:10.1063/1.2834918. Read. Eq. (6) (short-range LSDA exchange of one spin channel) and
  Eq. (7) (the attenuation function), with a_σ = ω/(2k_Fσ) (text after Eq. (6)).
- [MHG16] N. Mardirossian, M. Head-Gordon, J. Chem. Phys. 144, 214110 (2016),
  doi:10.1063/1.4952647. Read (author manuscript). Eqs. (9)–(11): the same function written
  in a = ω/k_Fσ (section 8).
- References Libxc's API reports for this functional: P. M. W. Gill, R. D. Adamson,
  J. A. Pople, Mol. Phys. 88, 1005 (1996), doi:10.1080/00268979609484488; J. Toulouse,
  A. Savin, H.-J. Flad, Int. J. Quantum Chem. 100, 1047 (2004), doi:10.1002/qua.20259;
  Y. Tawada, T. Tsuneda, S. Yanagisawa, T. Yanai, K. Hirao, J. Chem. Phys. 120, 8425 (2004),
  doi:10.1063/1.1688752. **Not read**; every equation below is taken from [CHG08b] and
  agrees with Libxc's outputs (section 9).

## 3. Variables and units

Hartree atomic units.

| symbol | meaning | unit |
|---|---|---|
| n_α, n_β, n = n_α + n_β | spin and total densities | bohr⁻³ |
| ω | range-separation parameter (ω > 0) | bohr⁻¹ |
| k_Fσ = (6π² n_σ)^{1/3} | spin Fermi wave vector, [CHG08b] text after Eq. (6) | bohr⁻¹ |
| a_σ = ω / (2 k_Fσ) | attenuation variable, [CHG08b] same place | — |
| y_σ = 1/(4 a_σ²) = (k_Fσ/ω)² = (6π² n_σ)^{2/3}/ω² | series variable of (E3) | — |
| x_σ = 1/(2 a_σ) = k_Fσ/ω | argument of erf in (E2) | — |
| e | exchange energy per volume | hartree bohr⁻³ |

Outputs follow `lda/lda_x.md`: `zk` = e/n; `vrho` (α, β); `v2rho2` (αα, αβ, ββ). Restricted:
one entry each, derivatives with respect to n.

A spec that writes the factor in [MHG16]'s variable a = ω/k_Fσ uses a = 2a_σ, so a_σ < 0.3 of
the evaluation rule below is a < 0.6 there, and y_σ = 1/a².

## 4. Equations

(E1) Energy per volume, [CHG08b] Eqs. (5)–(6):

    e = Σ_σ e_xσ^{SR}(n_σ),   e_xσ^{SR}(n_σ) = −(3/2) (3/(4π))^{1/3} n_σ^{4/3} F(a_σ)

The channels are independent: e_xσ^{SR} depends on n_σ only, so every v2rho2 αβ entry is
exactly zero. At ω → 0, F → 1 and (E1) is `lda/lda_x.md` (E3). Restricted input:
e(n) = 2 e_xσ^{SR}(n/2).

(E2) Attenuation function, [CHG08b] Eq. (7), as printed:

    F(a) = 1 − (8/3) a [ √π erf(1/(2a)) − 3a + 4a³ + (2a − 4a³) exp(−1/(4a²)) ]

(E3) The same function as a power series in y = 1/(4a²) (derived from (E2) by expanding erf
and exp; an exact identity, valid for every a > 0):

    F(a) = Σ_{j≥1} d_j y^j,   d_j = (−1)^{j+1} · 2 / ((j + 2)! (2j + 1))

    d₁ = 1/9, d₂ = −1/60, d₃ = 1/420, d₄ = −1/3240, d₅ = 1/27720, d₆ = −1/262080, …

Derivation: with x = 1/(2a), √π erf(x) = 2 Σ_{j≥0} (−1)^j x^{2j+1}/(j! (2j+1)); the bracket of
(E2) becomes Σ_{j≥0} b_j x^{2j+1} with b_j = (−1)^j · 3/(2 (j+2)! (2j+1)) after the negative
powers of x cancel, and F = 1 − (4/3) Σ_j b_j x^{2j}, whose j = 0 term is 1. Checked: (E2) and
(E3) truncated at j = 60 agree to 1e-88 at a = 0.5 and to 1e-297 at a = 30, and (E2) and (E3)
with 300 terms to 1e-308 at a = 0.3 (1024-bit BigFloat). Large a: F ≈ y/9 = 1/(36 a²), so
e_xσ^{SR} ∝ n_σ² as n_σ → 0.

### Form to evaluate (accuracy)

(E2) cancels catastrophically for large a (low density): the bracket's terms are of size 4a³
while F is of size 1/(36a²), so a Float64 evaluation of (E2) loses about log₁₀(384 a⁶)
digits. Measured (Float64 against BigFloat): relative error of F from (E2) 2.2e-14 at a = 1,
3.3e-12 at a = 2, 7.8e-9 at a = 10, 6.1e-6 at a = 30, 3.1e-2 at a = 100, and no correct digit
at a = 1000. At ω = 0.2, a_σ = 10 is n_σ ≈ 1.69e-8 and a_σ = 100 is n_σ ≈ 1.69e-11
(n_σ = (ω/(2a_σ))³/(6π²)), both above the density thresholds of the functionals that use F.
The series (E3), on the other hand, cancels for small a (y large). PureXC evaluates:

- (E2) for a_σ < 0.3, and
- (E3) truncated after j = 28 (a polynomial in y_σ = (6π² n_σ)^{2/3}/ω², evaluated by
  Horner's rule) for a_σ ≥ 0.3 (y_σ ≤ 25/9).

Both branches are written in the functional's number type and differentiated by automatic
differentiation as written.

Measured with this rule (Float64, F and its first and second derivatives with respect to a by
nested forward-mode dual numbers, against 1024-bit BigFloat, 1401 values of a log-spaced over
[1e-3, 1e4]; erf correctly rounded): largest relative error 1.3e-15 (F), 9.7e-16 (F′),
1.2e-15 (F″) on the (E2) side, 3.0e-16, 4.7e-16, 9.3e-16 on the (E3) side. Other rules
measured the same way: switch at 0.4 or 0.35 with 20 to 24 terms gives up to 2.1e-15 on the
(E2) side; switch at 0.5 gives 5.8e-15. Truncation error of the 28-term series at the switch
(a = 0.3, 1024-bit BigFloat, relative to the full series), for F and its a-derivatives of
orders 1–4: 1.3e-22, 5.3e-21, 1.7e-19, 5.2e-18, 2.1e-16; with 20 terms the same is 1.5e-14,
4.6e-13, 1.1e-11, 2.4e-10, 7.0e-9. Float64 errors of orders 3 and 4 on the (E2) side were not
measured.

**erf.** erf is needed only on the (E2) branch, at x_σ = 1/(2a_σ) > 5/3, where
erf(x_σ) ∈ [0.98157, 1). PureXC supplies it itself, in pure Julia (no binary artifact and no
package that carries one), for every number type it supports. F amplifies the relative error
of erf by the factor (8/3) a √π erf(1/(2a)) / F(a), which is 6.4 at a = 0.3, 2.6 at a = 0.2,
0.78 at a = 0.1 and 0.05 at a = 0.01 (1024-bit BigFloat). The measured 1.3e-15 above was
obtained with a correctly rounded erf, so erf's value must be within a few ulp of the
correctly rounded result for that bound to hold. For automatic differentiation (dual or
Taylor numbers) only erf's value needs a dedicated routine: d erf/dx = (2/√π) exp(−x²), so
every higher Taylor coefficient follows from the exp series. For a ≲ 0.018 (1/(4a²) ≳ 745), exp(−1/(4a²))
underflows to zero in Float64; the term and its derivatives are then correctly zero.

## 5. Constants

| constant | value | source | status |
|---|---|---|---|
| (3/2)(3/(4π))^{1/3} | 0.9305257363491000… | (E1), exact | paper |
| d_j of (E3) | (−1)^{j+1} 2/((j+2)!(2j+1)) | derived from (E2) | paper (derived) |
| switch a_σ = 0.3, 28 terms | — | section 4, measured | PureXC rule |
| ω (default of the standalone functional) | 0.3 bohr⁻¹ | Libxc `_omega` default ("screening parameter") | checked against Libxc |

The hybrids that use F set ω themselves (ωB97X-D: 0.2; ωB97M-V: 0.3).

## 6. Building blocks

- `lda/lda_x.md`: the ω → 0 limit of (E1) (a check, not a component).

Used by `hyb/hyb_gga_xc_wb97x_d.md` (a_σ as here) and `hyb/hyb_mgga_xc_wb97m_v.md`
(a = 2a_σ, section 3).

## 7. Domain, thresholds and limits

Domain: n_α, n_β ≥ 0, ω > 0. A negative density, NaN or Inf is a caller error (design:
throws). ω = 0 is `lda/lda_x.md`, not this functional; (E3) needs y finite, so ω = 0 is a
caller error here.

### PureXC rule (the standalone functional)

The hybrids that use F replace this rule by their own (their section 7). Parameter: density
threshold n_thr, default 1e-15 (Libxc 7.0.0's density_threshold for this functional, read
from its API). Applied as follows (checked against Libxc outputs, below):

1. If the total density n < n_thr (strict), the energy and every derivative are zero.
2. Polarized input: each channel density is raised to n_σ,r = max(n_σ, n_thr) and (E1) is
   evaluated there. A raised channel is not cut off: its derivatives are those at n_thr.
   `zk` = e_r/(n_α,r + n_β,r), and the energy output is n · zk with the caller's n.
3. Restricted input: nothing is raised; e(n) = 2 e_xσ^{SR}(n/2) for every n ≥ n_thr.

### Libxc behavior (information; checked against Libxc 7.0.0 outputs, probe "xerf")

- Thresholds reported: density_threshold 1.0e-15, zeta_threshold 2.220446049250313e-16,
  sigma_threshold 1.0000000000000027e-20 and tau_threshold 1.0e-20 (unused), both spin cases.
- Rule 1: restricted n = 0.99e-15 gives zk = 0, n = 1.0e-15 gives zk = −8.726646246051515e-15
  (half of the value at 2.0e-15, as e ∝ n² there: not raised, rule 3). Polarized
  (5e-16, 4.9e-16) gives 0.
- Rule 2: polarized (5e-16, 5e-16) gives zk = −1.745329247574963e-14, the restricted value at
  n = 2e-15 (both channels raised, zk = e_r/n_r), and vrho = −3.490658492203681e-14 for each
  channel; (1e-3, 0), (1e-3, 1e-15) and (1e-3, 1.0000001e-15) give the same zk and
  vrho_β = −3.490527160936184e-14, the derivative at the floor, not zero.
- Agreement with (E1) under rules 1–3 in 1024-bit BigFloat (derivatives by central
  differences): restricted n ∈ {1e-15, 1.5e-15, 1e-6, 1}: zk, vrho, v2rho2 ≤ 7.1e-16;
  polarized (0.3, 0.1), (5e-16, 5e-16): ≤ 5.8e-16. Libxc's zk/zk(lda_x) equals F of (E2) at
  ω = 0.3 to ≤ 5.1e-16 at n = 1e-13, 1e-10, 1e-6, 1, 100 and 3.4e-15 at n = 1e-3 (a = 0.48).
- Nearly polarized: at (1e-3, 0) the raised channel's vrho_β differs from (E1) by 3.8e-5 and
  at (1e-3, 1e-12) by 3.9e-8, while vrho_α, zk and v2rho2_ββ agree to 3.3e-13 or better. The
  size grows like eps/(1 − ζ), as for the PW92-based functionals; Libxc's v2rho2 αβ entries are
  rounding noise, not zero (−1.2e-23 at (1e-3, 0), −3.6e-15 at (5e-16, 5e-16)). PureXC's
  channel-separated (E1) has neither effect; points with n_σ/n ≲ 1e-9 are checked against
  BigFloat. How Libxc forms the channel terms was not checked.

### Limits

- n_σ → 0 (above the threshold): F ≈ y_σ/9, e_xσ^{SR} ≈ −(3/2)(3/(4π))^{1/3} (6π²)^{2/3}
  n_σ²/(9ω²). The series gives terms n_σ², n_σ^{8/3}, n_σ^{10/3}, …: derivatives through
  order 2 are finite as n_σ → 0; the order-3 derivative grows like n_σ^{−1/3} (from the
  n_σ^{8/3} term) and is finite above n_thr only.
- n_σ → ∞: a_σ → 0, F = 1 − (8√π/3) a_σ + O(a_σ²); e_xσ^{SR} tends to Slater exchange.

## 8. Known misprints and ambiguities

- **Two variables.** [CHG08b] writes F in a_σ = ω/(2k_Fσ) (Eq. (7), as (E2) here); [MHG16]
  writes it in a = ω/k_Fσ (Eq. (11): F(a) = 1 − (2/3) a [2√π erf(1/a) − 3a + a³ + (2a − a³)
  exp(−1/a²)]). Substituting a = 2a_σ turns one into the other; checked in 1024-bit BigFloat
  (the two series have identical coefficients d_j in y = 1/(4a_σ²) = 1/a²). This spec fixes
  a_σ = ω/(2k_Fσ); the rule a_σ < 0.3 is a < 0.6 in [MHG16]'s variable.

## 9. Libxc oracle

- Identifier `lda_x_erf` (number 546), Libxc 7.0.0 through Libxc.jl, `n_spin = 1` and `2`.
- Name "Short-range LDA exchange with error function kernel (erfc)", kind exchange, family
  lda. Flags: vxc, exc, fxc, enforce_fhc, dim3. Supported derivatives [0, 1, 2].
- External parameter: `_omega` = 0.3 ("screening parameter"), both spin cases.
- Hybrid parameters: none (exx_coefficient, cam_*, nlc_* report nothing).
- Thresholds: section 7.

Probes (Julia, scratch environment with Libxc.jl; not part of the repository): "attenuation"
and "switch" (F in Float64 and BigFloat, the evaluation rule; run for
`hyb/hyb_gga_xc_wb97x_d.md`), "xerf" (Libxc API, thresholds, agreement, erf amplification and
series truncation).
