# lda_c_vwn_rpa: Vosko–Wilk–Nusair fit of the RPA correlation (VWN5_RPA)

## 1. Identifier

- Libxc identifier `lda_c_vwn_rpa`, number 8 (`XC_LDA_C_VWN_RPA` in `xc_funcs.h`, "Vosko,
  Wilk & Nusair (VWN5_RPA)").
- Family LDA, kind correlation.
- Spin cases: spin-restricted (input n) and spin-polarized (inputs n_α, n_β).
- The paramagnetic and ferromagnetic energies are [VWN]'s Padé fits to its own RPA
  correlation energies, and the spin interpolation is von Barth–Hedin's f(ζ) form, [VWN]
  Eq. [3.1], with **no spin stiffness**. This was determined from Libxc's outputs (section 9,
  probes `variants` and `rpa`), not from Libxc's name: the "VWN5" form of `lda/lda_c_vwn.md`
  with the RPA fits in place of the Ceperley–Alder fits does not reproduce Libxc.
- **B3LYP**: Libxc's `hyb_gga_xc_b3lyp` (402, "B3LYP") uses this functional, with weight
  0.19 (section 9, checked against Libxc's public API and outputs).

## 2. References

- [VWN] S. H. Vosko, L. Wilk, M. Nusair, Can. J. Phys. 58, 1200 (1980),
  doi:10.1139/p80-159. Read for this spec (scanned copy, eScholarship item 23j4q7zm). It is
  the only reference Libxc's API reports for this functional.

Equation, table and page numbers below are those of [VWN] itself. [VWN] works in rydbergs;
every value below is converted to hartree (1 Ry = ½ hartree), the unit of Libxc's outputs.

## 3. Variables and units

Hartree atomic units.

| symbol | meaning | unit |
|---|---|---|
| n_α, n_β, n = n_α + n_β | spin and total densities | bohr⁻³ |
| r_s = (3 / (4π n))^{1/3} | Seitz radius | bohr |
| x = r_s^{1/2} | variable of the Padé fit, [VWN] after Eq. [4.3] | bohr^{1/2} |
| ζ = (n_α − n_β) / n | relative spin polarization, [VWN] Sect. 2; in [−1, 1] | — |
| ε_c(r_s, ζ) | correlation energy per electron | hartree |
| ε_RPA^P(r_s), ε_RPA^F(r_s) | Padé fits of the paramagnetic and ferromagnetic RPA energies | hartree |
| e = n ε_c | correlation energy per volume | hartree bohr⁻³ |

Outputs follow Libxc's layout: `zk` = e/n; `vrho` = ∂e/∂n or (∂e/∂n_α, ∂e/∂n_β);
`v2rho2` ordered αα, αβ, ββ. Derivatives are with respect to the densities, not r_s or ζ.

## 4. Equations

(E1) The Padé interpolation formula, [VWN] Eq. [4.4], identical to `lda/lda_c_vwn.md` (E1):
X(t) = t² + b t + c, Q = (4c − b²)^{1/2}, x = r_s^{1/2},

    G(x; A, x₀, b, c) = A { ln[ x² / X(x) ] + (2b/Q) tan⁻¹[ Q / (2x + b) ]
                            − (b x₀ / X(x₀)) [ ln[ (x − x₀)² / X(x) ]
                                               + (2(b + 2x₀)/Q) tan⁻¹[ Q / (2x + b) ] ] }

(E2) Two instances of G with the parameter sets of section 5 ([VWN] p. 1207, the fit of
Eq. [4.4] to the RPA energies of Table 3 at r_s = 10, 20, 50, 100):

    ε_RPA^P(r_s) = G(x; set P_RPA)
    ε_RPA^F(r_s) = G(x; set F_RPA)

These are fits, not the RPA values themselves: [VWN] states they differ from its RPA values by
less than 1.5 % for r_s ≤ 15. Measured: G(set P_RPA) at r_s = 1 is −158.62 mRy, against
−157.599 mRy in [VWN] Table 3.

The printed parameters do not reproduce Table 3 at the larger fitting points (measured, 768-bit
BigFloat, in mRy): G(set P_RPA) is −62.065, −42.732, −24.293, −15.030 at r_s = 10, 20, 50, 100
against −61.317, −42.762, −25.360, −16.602 in Table 3 (up to 9.5 % at r_s = 100), and
G(set F_RPA) − G(set P_RPA) is 14.811, 8.313, 3.150, 1.176 against the ζ = 1.0 column 14.348,
8.449, 3.887, 2.072. At r_s = 0.5, 1, 2 the differences are 0.33 %, 0.65 %, 1.06 % for ε_RPA^P,
within the paper's 1.5 %. The r_s → 0 constants of the printed sets are C = −0.1416039 Ry (P_RPA)
and −0.0994991 Ry (F_RPA), against the C_RPA^P = −0.1416455 Ry and C_RPA^F = −0.0995567 Ry the
fit was constrained to (p. 1207). Why the printed fit misses its own fitting points is not
settled (the paper gives no further detail). The functional is (E1) with the printed
parameters: they reproduce Libxc to 2.5e-15 in zk (section 9).

(E3) Spin interpolation function, [VWN] Eq. [2.3]:

    f(ζ) = [ (1 + ζ)^{4/3} + (1 − ζ)^{4/3} − 2 ] / ( 2 (2^{1/3} − 1) )

f(0) = 0, f(±1) = 1. f''(0) does not enter this functional.

(E4) Correlation energy per electron, the von Barth–Hedin form [VWN] Eq. [3.1]
(Δε_RPA(r_s, ζ) = Δε_RPA(r_s, 1) f(ζ)) inserted in Eq. [2.4], with
Δε_RPA(r_s, 1) = ε_RPA^F − ε_RPA^P:

    ε_c(r_s, ζ) = ε_RPA^P(r_s) + [ε_RPA^F(r_s) − ε_RPA^P(r_s)] · f(ζ)

Checked against Libxc outputs (probe `rpa`): at (n_α, n_β) = (0.3, 0.1), (1.0, 0.001),
(0.02, 0.01), (1e-4, 3e-5) and (50, 10), (E4) reproduces Libxc's zk to ≤ 5.2e-16 relative;
the alternative with the spin-stiffness interpolation of `lda/lda_c_vwn.md` (E4) and the RPA α
fit of [VWN] p. 1209 differs from Libxc by 8.6e-4 to 3.4e-2 in zk and up to 1.6e-1 in vrho at
the same points, and with the Ceperley–Alder α fit by up to 3.2e-2 in zk and 1.5e-1 in vrho
(probe `alt-forms`, the same five points).

(E5) Energy density: e = n ε_c(r_s(n), ζ). Spin-restricted input is ζ = 0, where
e(n) = n G(x; set P_RPA).

## 5. Constants

Parameters of (E1). Status: **paper**, every value as printed in [VWN] (A converted from Ry to
hartree by halving); the equations with exactly these values reproduce Libxc 7.0.0 to
rounding (section 9, checked against Libxc outputs, probe `verify`). Libxc's API reports no
external parameters for this functional.

| parameter | set P_RPA: ε_RPA^P | set F_RPA: ε_RPA^F |
|---|---|---|
| A (hartree) | 0.0310907 | 0.01554535 |
| x₀ | −0.409286 | −0.743294 |
| b | 13.0720 | 20.1231 |
| c | 42.7198 | 101.578 |

| constant | value | source | status |
|---|---|---|---|
| A, set P_RPA | 0.0310907 hartree | [VWN] p. 1207: A^P = 2A^F = 0.0621814 Ry | paper |
| A, set F_RPA | 0.01554535 hartree | same | paper |
| x₀, b, c | table above | [VWN] p. 1207, "best fitting parameters x₀, b, c were found to be −0.409286, 13.0720, and 42.7198 for the paramagnetic case, and −0.743294, 20.1231, and 101.578 for the ferromagnetic case" | paper |

Spin-stiffness set: **none is used** (checked against Libxc outputs, section 4 (E4)). [VWN]
p. 1209 gives an RPA spin-stiffness fit (A_α = −1/(6π²) hartree, x₀ = −0.228344,
b = 1.06835, c = 11.4813; it reproduces α_RPA of [VWN] Table 4: 77.17, 57.89, 36.08, 23.29 mRy
at r_s = 1, 2, 5, 10 against 77.10, 57.86, 36.09, 23.29), but `lda_c_vwn_rpa` does not use it.

[VWN] also prints C_RPA^P = −0.1416455 Ry and C_RPA^F = −0.0995567 Ry (p. 1207), the r_s → 0
constants the fit was constrained to; they are not parameters of (E1).

Derived quantities, for reference: Q = 0.0448998886412873 (P_RPA), 1.171685277708993
(F_RPA); X(x₀) = 37.537128437796 (P_RPA), 87.173106479036 (F_RPA).

Conditioning of set P_RPA: Q² = 4c − b² = 0.002016 is the difference of two numbers near 171,
so forming it from the Float64 values of b and c has relative error 1.3e-11 (measured). The
energy depends weakly on Q here ((2b/Q) tan⁻¹[Q/(2x + b)] = 2b/(2x + b) · (1 + O(Q²/(2x+b)²))),
and Libxc agrees with (E1) in BigFloat to 1.1e-15 (section 9), so no loss is seen in the
outputs.

## 6. Building blocks

None. (E1) and f(ζ) are the same functions as in `lda/lda_c_vwn.md`; only the parameter sets
and the spin interpolation differ. Used by Libxc's `hyb_gga_xc_b3lyp` (402) with weight 0.19.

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
   (strict) is replaced by the constant ε_ζ^{4/3}. Reason and switch points as in
   `lda/lda_c_vwn.md` rule 3: from the rounded ζ, 1 ∓ ζ and the small-channel derivatives
   carry a relative error of about eps/(1 − |ζ|); at n_α = 1000 (Float64), n_β = 1e-13 and
   1.1e-13 give u₋ < ε_ζ (factor replaced) and n_β = 1.2e-13 gives
   u₋ = 2.3999999999999996e-16 (factor kept), while Libxc keeps the factor at all three. Where
   the two forms fall on different sides of ε_ζ, PureXC differs from Libxc by design and is
   checked against a BigFloat evaluation of (E1)–(E5) under this rule.

### Libxc behavior (information; checked against Libxc 7.0.0 outputs, probe `thr`)

- Rule 1: restricted n = 0.999e-15 gives zk = vrho = v2rho2 = 0; n = 1.0e-15 gives
  zk = −2.3270135514450338e-5, vrho = −3.089386385883721e-5; n = 1.001e-15, 1.999e-15,
  2.0e-15, 2.001e-15 give distinct values. Polarized n_α = n_β = 0.4995e-15 gives zeros.
- Rule 2: polarized n_α = n_β ∈ {0.5, 0.5005, 0.9995, 1.0} × 1e-15 all give
  zk = −2.9195856813075863e-5, vrho = −3.8741063933347305e-5 (each channel), equal to the
  restricted values at n = 2e-15; (E4) at (1e-15, 1e-15) in BigFloat gives
  ε_c = −2.9195856813077903e-5. (n_α, n_β) = (0.01, 0), (0.01, 0.5e-15) and (0.01, 1e-15) give
  bit-identical outputs through order 2 (zk = −0.037812512273832484,
  vrho = (−0.04199891709799348, −0.14873414519029726), v2rho2_ββ = 1.6523606907975738e9);
  (0.01, 1.5e-15) differs.
- Rule 3: at n_α = 1000, v2rho2_ββ = 4.632505572387554e6 for n_β = 1e-13 (factor kept) and
  7.104124177958655e-5 for n_β = 1e-14 (factor replaced). Qualitative check only, as in
  `lda/lda_c_pw.md`.
- Libxc reports sigma_threshold 1.0000000000000027e-20 and tau_threshold 1.0e-20 for this
  functional; neither has an input to act on in an LDA.
- Inside `hyb_gga_xc_b3lyp`, Libxc reports dens_threshold 1.0e-15 for the composite, while
  each component keeps its own default threshold there (gga_c_lyp 1e-14): the composite equals
  the weighted sum of the components evaluated alone, down to n = 1e-16
  (`hyb/hyb_gga_xc_b3lyp.md`, section 7).

### Limits

- r_s → ∞ (n → 0): ε_RPA^P, ε_RPA^F → 0 by construction of (E1).
- r_s → 0: G ≈ A ln r_s + C_RPA, logarithmic divergence of ε_c; finite per electron at every
  n > 0.
- At ζ = ±1, ε_c = ε_RPA^F; f(ζ) has infinite second derivative there, so second density
  derivatives diverge as a channel empties; Libxc gives finite values only because of rules 2
  and 3 (measured v2rho2_ββ = 1.65e9 at (0.01, 0)).

## 8. Known misprints and ambiguities

- Name: Libxc calls this "VWN5_RPA", but its spin dependence is not the "V" form
  (Δε_c(r_s, ζ)_V, [VWN] p. 1209) used by `lda/lda_c_vwn.md`; it is the RPA fits combined by
  Eq. [3.1] (section 4, checked against Libxc outputs). [VWN] itself recommends against
  Eq. [3.1] for the spin dependence (Sect. 3, Table 3); the functional is defined by what
  Libxc computes, since it is the B3LYP component, and that is what this spec records.
- Units: [VWN] values are in rydbergs; A is halved, x₀, b, c are not converted.
- Fit versus data: (E2) are the Padé fits with the printed parameters; they are not the RPA
  values of [VWN] Table 3 (1.5 % agreement for r_s ≤ 15 per [VWN]). Although [VWN] states the
  fit used r_s = 10, 20, 50, 100 and the constants A, C, the printed parameters miss Table 3 by
  up to 9.5 % (ε_RPA^P) and 43 % (ζ = 1 column) at r_s = 100 and reproduce C_RPA only to
  3e-4 (P) and 6e-4 (F) relative (section 4 (E2)). Whether a parameter is misprinted or the
  fit was weighted otherwise is not settled. PureXC implements the printed parameters, which
  are what Libxc computes.
- No misprint was found in the equations used here.

## 9. Libxc oracle

- Identifier `lda_c_vwn_rpa` (number 8), Libxc 7.0.0 through Libxc.jl, `n_spin = 1` and `2`.
- Name "Vosko, Wilk & Nusair (VWN5_RPA)". Flags: vxc, exc, fxc, enforce_fhc, dim3. Supported
  derivatives [0, 1, 2].
- References reported by the API: [VWN] (doi 10.1139/p80-159).
- External parameters reported by the API: none (`xc_func_info_get_n_ext_params` = 0).
- Thresholds reported by the API: dens_threshold 1.0e-15, zeta_threshold
  2.220446049250313e-16 (sigma_threshold 1.0000000000000027e-20 and tau_threshold 1.0e-20 are
  also reported and unused).

B3LYP composition (checked against Libxc's public API and outputs, probes `mix` and `b3`):
`xc_num_aux_funcs`, `xc_aux_func_ids` and `xc_aux_func_weights` report for
`hyb_gga_xc_b3lyp` (402) four components: lda_x (1, weight 0.08000000000000007), gga_x_b88
(106, 0.72), **lda_c_vwn_rpa (8, 0.18999999999999995)** and gga_c_lyp (131, 0.81). Its
external parameters are `_a0` = 0.2 ("Fraction of exact exchange"), `_ax` = 0.72 ("Fraction
of GGA exchange correction"), `_ac` = 0.81 ("Fraction of GGA correlation correction"), and
exx_coefficient 0.2. The weights 0.08 and 0.19 are 1 − _a0 − _ax and 1 − _ac evaluated in
Float64. Output check at 7 points (4 restricted, 3 polarized, n from 3e-4 to 100, nonzero
gradients), orders 0 and 1: B3LYP's zk, vrho and vsigma equal
0.08·lda_x + 0.72·gga_x_b88 + 0.19·lda_c_vwn_rpa + 0.81·gga_c_lyp to 2.2e-16 relative; with
lda_c_vwn (7) in place of this functional the difference is 4.6e-2. `hyb_gga_xc_b3lyp5` (475)
uses lda_c_vwn (7) and `hyb_gga_xc_b3lyp3` (394) uses lda_c_vwn_3 (30) in the same slot.

Agreement of (E1)–(E5), evaluated in 512-bit BigFloat (derivatives by BigFloat central
differences, relative step 1e-40), with Libxc in Float64, probe `verify`: n log-spaced over
[1e-6, 1e3] (10 values); restricted at each n, polarized at each n with ζ ∈ {0.25, −0.6,
0.95}. Largest relative difference:

- Restricted, 10 points: 1.1e-15 (zk), 9.2e-16 (vrho), 9.7e-16 (v2rho2).
- Polarized, 30 points: 1.0e-15 (zk), 2.9e-15 (vrho), 8.6e-13 (v2rho2).

Orders 0 and 1 were required; order 2 is reported as additional information (where in the
grid the 8.6e-13 occurs was not analyzed).

Independent verification (second implementation of (E1)–(E5) written from this spec's text
alone, 768-bit BigFloat, derivatives by BigFloat central differences with relative steps 1e-60
for order 1 and 1e-40 for order 2; probe `verify-vwn`): n log-spaced over [1e-8, 1e3]
(30 values), restricted at each n, polarized at each n with ζ ∈ {0, ±0.5, ±0.95,
±(1 − 1e-6)}, 240 points, orders 0 to 2. Largest relative difference from Libxc 7.0.0:

- Restricted, 30 points: 2.6e-15 (zk), 2.7e-15 (vrho), 6.4e-15 (v2rho2).
- Polarized, 210 points: 2.6e-15 (zk), 4.8e-13 and 4.8e-13 (vrho α, β), 1.5e-10, 5.9e-12, 1.5e-10 (v2rho2 αα, αβ, ββ).

The polarized maxima of vrho and v2rho2 occur at ζ = ±(1 − 1e-6) and come from the input:
Libxc forms ζ from the Float64 densities, and 1 ∓ ζ near 1e-6 carries a relative rounding
error near 1e-10. At inputs where ζ is exactly representable (for example
(n_α, n_β) = (1 − 2⁻²¹, 2⁻²¹)) the differences fall to ≤ 3.6e-14 in every field.

Reference values (Libxc 7.0.0, Float64; last column: largest relative difference of the
equations in BigFloat from the Libxc values in the row, orders 0 and 1):

| input | zk; vrho | rel. diff |
|---|---|---|
| n = 1.0e-6 | −0.010510874800029109; −0.012896077586517136 | 1.1e-15 |
| n = 0.01 | −0.05432784470416504; −0.061518688829304884 | 3.3e-16 |
| n = 1.0 | −0.09180042256628694; −0.10073503003852727 | 1.2e-16 |
| n = 100.0 | −0.13531633761173414; −0.14516026568379956 | 3.7e-17 |
| (n_α, n_β) = (0.3, 0.1) | −0.07728746718255505; −0.07183228315208591, −0.12482662894704173 | 6.1e-16 |
| (1.0, 0.001) | −0.05886451739800653; −0.06349340892271982, −0.25621347215312806 | 2.0e-15 |
| (0.02, 0.02) | −0.06473377930801925; −0.07254290660067866, −0.07254290660067866 | 1.5e-16 |
