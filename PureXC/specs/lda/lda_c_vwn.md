# lda_c_vwn: Vosko–Wilk–Nusair correlation (VWN5)

## 1. Identifier

- Libxc identifier `lda_c_vwn`, number 7 (`XC_LDA_C_VWN` in `xc_funcs.h`, "Vosko, Wilk & Nusair
  (VWN5)").
- Family LDA, kind correlation.
- Spin cases: spin-restricted (input n) and spin-polarized (inputs n_α, n_β).
- This is the form [VWN] recommends, Δε_c(r_s, ζ)_V: the paramagnetic and ferromagnetic
  energies are the Padé fits to Ceperley and Alder's Monte Carlo results, and the spin
  interpolation uses a fitted spin stiffness. `lda/lda_c_vwn_rpa.md` is the RPA variant.
- B3LYP: Libxc's `hyb_gga_xc_b3lyp` (402) does **not** use this functional. It uses
  `lda_c_vwn_rpa` (8). Libxc's `hyb_gga_xc_b3lyp5` (475, "B3LYP with VWN functional 5 instead
  of RPA") is the composite that uses this one (section 9, checked against Libxc outputs).

## 2. References

- [VWN] S. H. Vosko, L. Wilk, M. Nusair, Can. J. Phys. 58, 1200 (1980),
  doi:10.1139/p80-159. Read for this spec (scanned copy, eScholarship item 23j4q7zm). It is
  the only reference Libxc's API reports for this functional.

Equation, table and page numbers below are those of [VWN] itself. [VWN] works in rydbergs
(ε_x^P = −3/(2π α r_s) Ry, after Eq. [2.2]); every value below is converted to hartree
(1 Ry = ½ hartree), the unit of Libxc's outputs.

## 3. Variables and units

Hartree atomic units.

| symbol | meaning | unit |
|---|---|---|
| n_α, n_β, n = n_α + n_β | spin and total densities | bohr⁻³ |
| r_s = (3 / (4π n))^{1/3} | Seitz radius | bohr |
| x = r_s^{1/2} | variable of the Padé fit, [VWN] after Eq. [4.3] | bohr^{1/2} |
| ζ = (n_α − n_β) / n | relative spin polarization, [VWN] Sect. 2; in [−1, 1] | — |
| ε_c(r_s, ζ) | correlation energy per electron | hartree |
| ε_c^P(r_s) = ε_c(r_s, 0), ε_c^F(r_s) = ε_c(r_s, 1) | paramagnetic and ferromagnetic values | hartree |
| α_c(r_s) | correlation spin stiffness, ∂²ε_c/∂ζ² at ζ = 0 ([VWN] text before Eq. [2.12]) | hartree |
| e = n ε_c | correlation energy per volume | hartree bohr⁻³ |

Outputs follow Libxc's layout: `zk` = e/n; `vrho` = ∂e/∂n or (∂e/∂n_α, ∂e/∂n_β);
`v2rho2` ordered αα, αβ, ββ. Derivatives are with respect to the densities, not r_s or ζ.

## 4. Equations

(E1) The Padé interpolation formula, [VWN] Eq. [4.4], with X(t) = t² + b t + c and
Q = (4c − b²)^{1/2} ([VWN] text after Eq. [4.4]):

    G(x; A, x₀, b, c) = A { ln[ x² / X(x) ] + (2b/Q) tan⁻¹[ Q / (2x + b) ]
                            − (b x₀ / X(x₀)) [ ln[ (x − x₀)² / X(x) ]
                                               + (2(b + 2x₀)/Q) tan⁻¹[ Q / (2x + b) ] ] }

with x = r_s^{1/2}. tan⁻¹ is the principal branch; its argument is positive for x ≥ 0 since
b > 0 in every set. G → 0 as r_s → ∞ and G ≈ A ln r_s + C as r_s → 0 ([VWN] Eq. [4.1]).

(E2) Three instances of G with the parameter sets of section 5:

    ε_c^P(r_s) = G(x; set P)        ([VWN] Table 5 caption, Ceperley–Alder fit)
    ε_c^F(r_s) = G(x; set F)        ([VWN] Table 5 caption, Ceperley–Alder fit)
    α_c(r_s)   = G(x; set α)        ([VWN] p. 1209, "α_c-fit")

Set α gives the spin stiffness α_c itself, not −α_c as in `lda/lda_c_pw.md`. It is positive:
G(set α) > 0 at 161 log-spaced r_s in [1e-8, 1e8], while G(set P) and G(set F) are negative
there (measured, 768-bit BigFloat). Checked: G(set α) at r_s = 1, 2, 5 is 79.39,
60.10, 38.03 mRy, the "Fit" row of [VWN] Table 6 (79.4, 60.1, 38.0); G(set P) and G(set F)
at r_s = 1, 2, 5, 10, 100 reproduce the −ε_c^P and −ε_c^F columns of [VWN] Table 5 to the
printed 0.01 mRy.

(E3) Spin interpolation function, [VWN] Eq. [2.3]:

    f(ζ) = [ (1 + ζ)^{4/3} + (1 − ζ)^{4/3} − 2 ] / ( 2 (2^{1/3} − 1) )

so f(0) = 0, f(±1) = 1, and f''(0) = 4 / (9 (2^{1/3} − 1)) = 1.7099209341613656… (derived
from Eq. [2.3]; consistent with [VWN] Table 2, ½ f''(0) ζ² = 0.008550 at ζ = 0.1).
2 (2^{1/3} − 1) = 2^{4/3} − 2, the denominator of PW92's f.

(E4) Correlation energy per electron. [VWN] Eq. [2.4] writes
ε_c(r_s, ζ) = ε_c^P(r_s) + Δε_c(r_s, ζ). The recommended Δε_c(r_s, ζ)_V ([VWN] end of Sect. 4,
p. 1209) is Eq. [3.2] with α_RPA replaced by the α_c-fit and β_RPA replaced by
β₁ of Eq. [4.8] evaluated with the same α_c:

    Δε_c(r_s, ζ) = α_c(r_s) · [f(ζ)/f''(0)] · [1 + β(r_s) ζ⁴]                   [VWN] Eq. [3.2]
    β(r_s)       = f''(0) [ε_c^F(r_s) − ε_c^P(r_s)] / α_c(r_s) − 1               [VWN] Eq. [4.8]

using Δε_c(r_s, 1) = ε_c^F − ε_c^P ([VWN] p. 1209). Substituting β gives the form without a
division by α_c, algebraically identical:

    ε_c(r_s, ζ) = ε_c^P(r_s)
                + α_c(r_s) · f(ζ)/f''(0) · (1 − ζ⁴)
                + [ε_c^F(r_s) − ε_c^P(r_s)] · f(ζ) · ζ⁴

which is the same interpolation as [PW92] Eq. (8) (`lda/lda_c_pw.md` (E4)) with VWN's three
fits. f''(0) is the exact expression of (E3) (section 5).

(E5) Energy density: e = n ε_c(r_s(n), ζ). Spin-restricted input is ζ = 0, where
e(n) = n G(x; set P).

## 5. Constants

Parameters of (E1). Status: **paper**, every value as printed in [VWN] (A converted from Ry to
hartree by halving); the equations with exactly these values reproduce Libxc 7.0.0 to
rounding (section 9, checked against Libxc outputs, probes `variants` and `verify`). Libxc's
API reports no external parameters for this functional, so none of these values can be read
from it.

| parameter | set P: ε_c^P | set F: ε_c^F | set α: α_c |
|---|---|---|---|
| A (hartree) | 0.0310907 | 0.01554535 | −1/(6π²) = −0.016886863940389630… |
| x₀ | −0.10498 | −0.32500 | −0.00475840 |
| b | 3.72744 | 7.06042 | 1.13107 |
| c | 12.9352 | 18.0578 | 13.0045 |

| constant | value | source | status |
|---|---|---|---|
| A, set P | 0.0310907 hartree | [VWN] p. 1207: A^P = 2A^F = 0.0621814 Ry | paper |
| A, set F | 0.01554535 hartree | same, A^F = A^P/2 | paper |
| A, set α | −1/(6π²) hartree | [VWN] Eq. [4.9]: A_α = −1/(3π²) Ry; used in [4.4] for α_c ("A and C replaced by A_α and C_α", p. 1209) | paper; the exact expression (not a decimal) reproduces Libxc to 1e-15 (checked against Libxc outputs, probe `verify`) |
| x₀, b, c, sets P and F | table above | [VWN] Table 5 caption | paper |
| x₀, b, c, set α | table above | [VWN] p. 1209, "fitting parameters x₀ = −0.00475840, b = 1.13107, and c = 13.0045" | paper |
| f''(0) | 4/(9(2^{1/3} − 1)) = 1.7099209341613656… | [VWN] Eq. [2.3] (derived) | paper; the exact value, not the rounded 1.709921, is what Libxc uses (checked against Libxc outputs, below) |

Measured (probe `verify`): with f''(0) = 1.709921 instead of the exact value the polarized zk
differs from Libxc by up to 4.8e-9 relative (30 points of section 9); with the exact value,
1.5e-15. So Libxc's `lda_c_vwn` uses the exact f''(0) (unlike `lda_c_pw`).

Derived quantities, for reference: Q = (4c − b²)^{1/2} = 6.15199081975908 (P),
4.730926909560113 (F), 7.123108917818118 (α); X(x₀) = 12.5549141492 (P), 15.8687885 (F),
12.99914055888256 (α).

The other fit [VWN] gives for a spin stiffness, the RPA α fit (p. 1209: x₀ = −0.228344,
b = 1.06835, c = 11.4813) and the CA-based Padé sets of the RPA energies (p. 1207) are not
used by this functional.

## 6. Building blocks

None. f(ζ) is the same function as in `lda/lda_c_pw.md` (E3); (E4) has the same structure as
`lda/lda_c_pw.md` (E4) with VWN's fits and the exact f''(0).

## 7. Domain, thresholds and limits

Domain: n_α, n_β ≥ 0, n > 0. A negative density, NaN or Inf is a caller error (design:
throws).

### PureXC rule

Parameters: density threshold n_thr (default 1e-15) and spin-polarization threshold ε_ζ
(default 2.220446049250313e-16 = eps(Float64)); both are the Libxc 7.0.0 values read from its
API for this functional. The rule is the one of `lda/lda_c_pw.md`, applied as follows
(application checked against Libxc outputs, probe `thr`, see below):

1. If the total density n < n_thr (strict), the energy and every derivative are zero.
2. Otherwise, in the spin-polarized case each channel density is raised to max(n_σ, n_thr)
   before r_s and ζ are formed. The raised channels give the total density
   n_r = max(n_α, n_thr) + max(n_β, n_thr). Every derivative is that of n_r·ε_c at the raised
   densities; `zk` is ε_c at the raised densities, and the energy output is e = n·ε_c with
   the caller's n. The derivative with respect to a raised channel is the derivative at
   n_σ = n_thr, not zero. Restricted input is evaluated at the given n with nothing raised.
3. 1 + ζ and 1 − ζ are formed from the raised channels as u₊ = 2n_α/n_r and
   u₋ = 2n_β/n_r, not from a rounded ζ. In (E3), a factor (1 ± ζ)^{4/3} with u± < ε_ζ
   (strict) is replaced by the constant ε_ζ^{4/3}. The factor 1 − ζ⁴ of (E4) is formed as
   (1 − ζ)(1 + ζ)(1 + ζ²) with 1 ± ζ = u±. Reason: from the rounded ζ, 1 ∓ ζ and the
   small-channel derivatives carry a relative error of about eps/(1 − |ζ|); at (0.01, 0)
   Libxc's v2rho2_ββ = 1.7396689385198042e9 (below) is 5.3e-4 relative from the BigFloat value
   1.738741829124509e9 with 1 − ζ = 2n_β/n_r. The switch moves: at n_α = 1000 (Float64),
   n_β = 1e-13 and 1.1e-13 give u₋ = 1.9999999999999997e-16 and 2.1999999999999998e-16 < ε_ζ,
   so the factor is replaced, and n_β = 1.2e-13 gives u₋ = 2.3999999999999996e-16, so it is
   kept, while the rounded 1 − ζ is ε_ζ at all three and Libxc keeps the factor. Where the two
   forms fall on different sides of ε_ζ, PureXC differs from Libxc by design and is checked
   against a BigFloat evaluation of (E1)–(E5) under this rule.

### Libxc behavior (information; checked against Libxc 7.0.0 outputs, probe `thr`)

- Rule 1: restricted n = 0.999e-15 gives zk = vrho = v2rho2 = 0; n = 1.0e-15 gives
  zk = −6.612341540047719e-6, vrho = −8.805361364698803e-6; n = 1.001e-15, 1.999e-15,
  2.0e-15, 2.001e-15 give distinct values (no raising in the restricted case). Polarized
  n_α = n_β = 0.4995e-15 gives zeros (total below n_thr).
- Rule 2: polarized n_α = n_β ∈ {0.5, 0.5005, 0.9995, 1.0} × 1e-15 all give
  zk = −8.320759377966028e-6, vrho = −1.1078660914903146e-5 (each channel), equal to the
  restricted values at n = 2e-15 (zk −8.320759377966028e-6, vrho −1.1078660914903153e-5):
  both channels raised to n_thr. (E4) at (1e-15, 1e-15) in BigFloat gives
  ε_c = −8.320759377962062e-6. (n_α, n_β) = (0.01, 0), (0.01, 0.5e-15) and (0.01, 1e-15) give
  bit-identical outputs through order 2 (zk = −0.020257212941601675,
  vrho = (−0.023402935927117185, −0.1561121068833735), v2rho2_ββ = 1.7396689385198042e9);
  (0.01, 1.5e-15) differs.
- Rule 3: at n_α = 1000, v2rho2_ββ = 4.679842877829965e6 for n_β = 1e-13 and
  2.607058904398076e-3 for n_β = 1e-14. In Float64, ζ = (n_α − n_β)/n gives
  1 − ζ = 2.220446049250313e-16 = ε_ζ for n_β = 1e-13 (not below ε_ζ, factor kept; this is
  also what makes the comparison strict) and ζ = 1 exactly, 1 − ζ = 0 < ε_ζ, for n_β = 1e-14
  (factor replaced, contributing no derivative). The exact values of 1 − ζ are 2e-16 and
  2e-17. As in `lda/lda_c_pw.md`, ζ is at the rounding
  resolution of n at such points, so only the qualitative effect is checked.
- Libxc reports sigma_threshold 1.0000000000000027e-20 and tau_threshold 1.0e-20 for this
  functional; neither has an input to act on in an LDA.

### Limits

- r_s → ∞ (n → 0): ε_c^P, ε_c^F, α_c → 0 by construction of (E1) ([VWN] p. 1207, "condition
  that ε_c(r_s) → 0 as r_s → ∞").
- r_s → 0: G ≈ A ln r_s + C, so ε_c diverges logarithmically; ε_c per electron is finite at
  every n > 0.
- f(ζ) has infinite second derivative at ζ = ±1 ((1 ∓ ζ)^{−2/3}), so the second density
  derivatives diverge as a channel empties; Libxc gives finite values only because of rules
  2 and 3 (measured v2rho2_ββ = 1.74e9 at (0.01, 0)).

## 8. Known misprints and ambiguities

- Units: [VWN] states every energy and A in rydbergs; Libxc's outputs are in hartree. A is
  halved (section 5); x₀, b, c are dimensionless fit parameters in x = r_s^{1/2} and are not
  converted. Checked: the halved A reproduce Libxc (section 9).
- "VWN5" is Libxc's name; [VWN] calls this form Δε_c(r_s, ζ)_V and recommends it (p. 1209).
  The other forms of [VWN] (Eq. [4.5] "I", Eq. [4.6] "II", Eq. [4.7] "III", Eq. [3.2] with
  β₁ of Eq. [4.8] and α_RPA, "IV") are not this functional. Which of them Libxc's
  `lda_c_vwn_1` … `lda_c_vwn_4` implement was not checked (not needed here).
- [VWN] gives Δε_c(r_s, ζ)_V in the form [3.2] with β; (E4) is the division-free algebraic
  rewrite. Both are exact rewrites of each other; the rewrite avoids α_c in a denominator.
- f''(0): [VWN] does not print a decimal value; Libxc uses the exact expression (section 5).
- No misprint was found in the equations or values used here; the fits reproduce [VWN]
  Tables 5 and 6 (section 4, (E2)).
- B3LYP: the composite named "B3LYP" in Libxc (402) uses `lda_c_vwn_rpa`, not this functional
  (section 9); with this functional in its place, B3LYP's zk differs from Libxc by 4.6e-2.

## 9. Libxc oracle

- Identifier `lda_c_vwn` (number 7), Libxc 7.0.0 through Libxc.jl, `n_spin = 1` and `2`.
- Name "Vosko, Wilk & Nusair (VWN5)". Flags: vxc, exc, fxc, enforce_fhc, dim3. Supported
  derivatives [0, 1, 2].
- References reported by the API: [VWN] (doi 10.1139/p80-159).
- External parameters reported by the API: none (`xc_func_info_get_n_ext_params` = 0).
- Thresholds reported by the API: dens_threshold 1.0e-15, zeta_threshold
  2.220446049250313e-16 (sigma_threshold 1.0000000000000027e-20 and tau_threshold 1.0e-20 are
  also reported and unused).

B3LYP composition (checked against Libxc's public API and outputs, probes `mix` and `b3`):
`xc_num_aux_funcs`, `xc_aux_func_ids` and `xc_aux_func_weights` report for
`hyb_gga_xc_b3lyp` (402) the components lda_x (1, weight 0.08000000000000007), gga_x_b88
(106, 0.72), **lda_c_vwn_rpa (8, 0.18999999999999995)** and gga_c_lyp (131, 0.81), with
external parameters `_a0` = 0.2, `_ax` = 0.72, `_ac` = 0.81 (exx_coefficient 0.2). For
`hyb_gga_xc_b3lyp5` (475) the same, with lda_c_vwn (7) in place of 8; `hyb_gga_xc_b3lyp3` (394)
uses lda_c_vwn_3 (30). Output check at 7 points (4 restricted, 3 polarized, n from 3e-4 to
100, nonzero gradients), orders 0 and 1: B3LYP's zk, vrho and vsigma equal
0.08·lda_x + 0.72·gga_x_b88 + 0.19·lda_c_vwn_rpa + 0.81·gga_c_lyp to 2.2e-16 relative; with
lda_c_vwn in place of lda_c_vwn_rpa the difference is 4.6e-2. (The weights 0.08 and 0.19 are
1 − _a0 − _ax and 1 − _ac evaluated in Float64.)

Agreement of (E1)–(E5), evaluated in 512-bit BigFloat (derivatives by BigFloat central
differences, relative step 1e-40), with Libxc in Float64, probe `verify`: n log-spaced over
[1e-6, 1e3] (10 values); restricted at each n, polarized at each n with ζ ∈ {0.25, −0.6,
0.95}. Largest relative difference:

- Restricted, 10 points: 2.8e-16 (zk), 2.8e-16 (vrho), 1.9e-15 (v2rho2).
- Polarized, 30 points: 1.5e-15 (zk), 1.5e-15 (vrho), 1.0e-13 (v2rho2).

Orders 0 and 1 were required; order 2 is reported as additional information.

Independent verification (second implementation of (E1)–(E5) written from this spec's text
alone, 768-bit BigFloat, derivatives by BigFloat central differences with relative steps 1e-60
for order 1 and 1e-40 for order 2; probe `verify-vwn`): n log-spaced over [1e-8, 1e3]
(30 values), restricted at each n, polarized at each n with ζ ∈ {0, ±0.5, ±0.95,
±(1 − 1e-6)}, 240 points, orders 0 to 2. Largest relative difference from Libxc 7.0.0:

- Restricted, 30 points: 2.5e-15 (zk), 2.3e-15 (vrho), 7.9e-15 (v2rho2).
- Polarized, 210 points: 2.5e-15 (zk), 4.4e-13 and 4.4e-13 (vrho α, β), 1.5e-10, 4.5e-12, 1.5e-10 (v2rho2 αα, αβ, ββ).

The polarized maxima of vrho and v2rho2 occur at ζ = ±(1 − 1e-6) and come from the input:
Libxc forms ζ from the Float64 densities, and 1 ∓ ζ near 1e-6 carries a relative rounding
error near 1e-10. At inputs where ζ is exactly representable (for example
(n_α, n_β) = (1 − 2⁻²¹, 2⁻²¹)) the differences fall to ≤ 3.6e-14 in every field.

Reference values (Libxc 7.0.0, Float64; last column: largest relative difference of the
equations in BigFloat from the Libxc values in the row, orders 0 and 1):

| input | zk; vrho | rel. diff |
|---|---|---|
| n = 1.0e-6 | −0.004776617504447305; −0.006099907725695198 | 2.8e-16 |
| n = 0.01 | −0.03764519026217142; −0.043872656447393646 | 1.9e-16 |
| n = 1.0 | −0.07159261230679065; −0.07993838317598562 | 1.6e-16 |
| n = 100.0 | −0.11301442446340147; −0.12252175682861077 | 8.5e-17 |
| (n_α, n_β) = (0.3, 0.1) | −0.05860760392319547; −0.05437210195976216, −0.10075852665532384 | 6.6e-16 |
| (1.0, 0.001) | −0.03762232362129812; −0.04161137140727368, −0.2947279587896851 | 2.1e-15 |
| (0.02, 0.02) | −0.04680330250167332; −0.05377456255525131, −0.05377456255525131 | 2.3e-16 |
