# hyb_gga_xc_b3lyp: B3LYP hybrid exchange-correlation

## 1. Identifier

- Libxc identifier `hyb_gga_xc_b3lyp`, number 402 (`XC_HYB_GGA_XC_B3LYP` in `xc_funcs.h`,
  "B3LYP").
- Family hybrid GGA (Libxc reports family `hyb_gga`, global hybrid), kind exchange-correlation.
- A composite: a fixed weighted sum of four semilocal functionals plus a fraction of exact
  (Hartree–Fock) exchange. This spec documents the composite only; the four semilocal parts
  have their own specs (section 6).
- Spin cases: spin-restricted (inputs n, σ) and spin-polarized (inputs n_α, n_β, σ_αα,
  σ_αβ, σ_ββ).

## 2. References

- [B93] A. D. Becke, J. Chem. Phys. 98, 5648 (1993), doi:10.1063/1.464913. Read (a scan of
  the AIP article, pp. 5648–5652). Eq. (2) is the three-parameter form (E1) with "semiempirical
  coefficients" a₀, a_x, a_c; Eq. (3) gives the fitted values a₀ = 0.20, a_x = 0.72,
  a_c = 0.81 (least-squares fit to 56 atomization energies, 42 ionization potentials, 8 proton
  affinities and 10 first-row total atomic energies, Sec. III). In [B93] the gradient
  correlation correction is that of PW91 (its Ref. 6), and the local correlation of the leading
  term E_xc^LSDA is "the electron-gas parametrization of Ref. 12", Perdew and Wang, Phys. Rev. B
  45, 13244 (1992), that is PW92, not VWN (Sec. III, text after Eq. (2)). [B93]'s exact
  exchange E_x^exact is "the pure exchange energy of the Slater determinant of the Kohn-Sham
  orbitals", which it calls "essentially, though not exactly, equal in value to the
  conventional Hartree-Fock exchange energy" (Sec. II, p. 5649).
- [SDCF] P. J. Stephens, F. J. Devlin, C. F. Chabalowski, M. J. Frisch, J. Phys. Chem. 98,
  11623 (1994), doi:10.1021/j100096a001. Understood to define B3LYP: the form and parameters of
  [B93] with LYP correlation in place of PW91 and VWN as the local correlation. This is the
  only reference Libxc's API reports for this functional (section 9).
- **[SDCF] was not read; not settled.** It is behind the publisher's paywall; the DTIC
  technical report of the same title and authors (ADA291297) was found but its server refused
  the download (HTTP 403 on both of its URLs, for the verifier and again for the final
  reviewer). So (E2), its equation number, and what [SDCF] says about the VWN variant are
  not checked against the paper. (E2) and its weights are checked against Libxc 7.0.0's public
  API and outputs (section 9).
- Component references (B88, LYP, VWN, Slater exchange) are in the component specs.

## 3. Variables and units

Hartree atomic units.

| symbol | meaning | unit |
|---|---|---|
| n_α, n_β, n = n_α + n_β | spin and total densities | bohr⁻³ |
| σ_αα = ∇n_α·∇n_α, σ_αβ = ∇n_α·∇n_β, σ_ββ = ∇n_β·∇n_β | contracted spin-density gradients (Libxc's inputs) | bohr⁻⁸ |
| σ = ∇n·∇n | restricted input | bohr⁻⁸ |
| e_lda_x, e_b88, e_vwn, e_lyp | energy per volume of the components `lda_x`, `gga_x_b88`, `lda_c_vwn_rpa`, `gga_c_lyp` | hartree bohr⁻³ |
| E_x^HF | exact (Hartree–Fock) exchange energy of the occupied orbitals; not a function of the density at a point | hartree |
| a₀, a_x, a_c | exact-exchange, gradient-exchange and gradient-correlation fractions | — |
| e | semilocal energy per volume of B3LYP | hartree bohr⁻³ |

Outputs follow Libxc's layout, as in `gga/gga_x_pbe.md`: `zk` = e/n; `vrho` (α, β); `vsigma`
(αα, αβ, ββ); `v2rho2` (αα, αβ, ββ); `v2rhosigma` (α-αα, α-αβ, α-ββ, β-αα, β-αβ, β-ββ);
`v2sigma2` (αα-αα, αα-αβ, αα-ββ, αβ-αβ, αβ-ββ, ββ-ββ). Restricted: one entry each.

## 4. Equations

(E1) Becke's three-parameter form, [B93] Eq. (2) (paper):

    E_xc = E_xc^LSDA + a₀ (E_x^HF − E_x^LSDA) + a_x ΔE_x^B88 + a_c ΔE_c^GGA

with ΔE_x^B88 = E_x^B88 − E_x^LSDA the gradient correction of B88 exchange to local
spin-density exchange. [B93] writes E_x^exact for E_x^HF (the exchange energy of the
determinant of the occupied orbitals, section 2) and ΔE_c^PW91 for ΔE_c^GGA: in [B93] the
gradient correlation correction is that of PW91 and the local correlation inside E_xc^LSDA is
PW92 (section 2). B3LYP replaces both (E2).

(E2) B3LYP, [SDCF] (not read; equation number not checked, see section 2):

    E_xc^B3LYP = (1 − a₀ − a_x) E_x^LSDA + a_x E_x^B88 + a₀ E_x^HF
               + (1 − a_c) E_c^VWN + a_c E_c^LYP

The exchange part is (E1) with ΔE_x^B88 written out. In the correlation part, LYP is a full
correlation functional and not a gradient correction to a local one, so the a_c-weighted
"correction" is E_c^LYP − E_c^VWN, giving the weights (1 − a_c) on VWN and a_c on LYP. E_x^LSDA
is Slater (Dirac) exchange, `lda/lda_x.md`; E_c^VWN is the VWN variant `lda_c_vwn_rpa`
(section 8). Checked against Libxc outputs: Libxc reports exactly these four components with
weights 1 − a₀ − a_x, a_x, 1 − a_c, a_c (probe "aux", section 9).

(E3) Semilocal energy per volume, pointwise, for both spin cases:

    e = w₁ e_lda_x + w₂ e_b88 + w₃ e_vwn + w₄ e_lyp,
    w₁ = 1 − a₀ − a_x,   w₂ = a_x,   w₃ = 1 − a_c,   w₄ = a_c

each component evaluated at the same inputs (restricted: n, σ; polarized: n_α, n_β, σ_αα,
σ_αβ, σ_ββ) by its own spec, including its own thresholds (section 7). The two LDA components
do not depend on σ.

(E4) Every output of section 3 is the same weighted sum of the corresponding outputs of the
components:

    zk = Σᵢ wᵢ zkᵢ,   vrho = Σᵢ wᵢ vrhoᵢ,   …,   v2sigma2 = Σᵢ wᵢ v2sigma2ᵢ

where an LDA component contributes zero to every output that differentiates with respect to
a σ variable (vsigma, v2rhosigma, v2sigma2 and their higher-order analogues). (E4) follows
from (E3) by linearity. Checked against Libxc outputs to rounding at orders 0–2, restricted
and polarized, including densities below the components' thresholds (probe "identity",
section 9).

(E5) The exact-exchange term a₀ E_x^HF is not part of e or of any output of section 3. A
caller using B3LYP adds a₀ times the exact exchange energy of the determinant of the occupied
orbitals ([B93]'s E_x^exact, the Hartree–Fock exchange expression; section 2) (and, in a self-consistent
calculation, a₀ times the nonlocal exchange operator) itself, reading a₀ from the functional.
There is no range separation: the exact exchange is the full Coulomb exchange with weight a₀.

## 5. Constants

| constant | value | source | status |
|---|---|---|---|
| a₀ | 0.2 | [B93] Eq. (3) (a₀ = 0.20); Libxc API `_a0` = 0.2 ("Fraction of exact exchange"), `exx_coefficient` = 0.2 | paper ([B93]); checked against Libxc. [SDCF] not read |
| a_x | 0.72 | [B93] Eq. (3); Libxc API `_ax` = 0.72 ("Fraction of GGA exchange correction") | paper ([B93]); checked against Libxc. [SDCF] not read |
| a_c | 0.81 | [B93] Eq. (3); Libxc API `_ac` = 0.81 ("Fraction of GGA correlation correction") | paper ([B93], where it multiplies ΔE_c^PW91); its use as the LYP weight in (E2) is checked against Libxc. [SDCF] not read |
| w₁ = 1 − a₀ − a_x | 0.08 exactly; Libxc reports 0.08000000000000007 | (E3) | checked against Libxc |
| w₂ = a_x | 0.72 | (E3) | checked against Libxc |
| w₃ = 1 − a_c | 0.19 exactly; Libxc reports 0.18999999999999995 | (E3) | checked against Libxc |
| w₄ = a_c | 0.81 | (E3) | checked against Libxc |

On w₁ and w₃: Libxc's reported weights are the Float64 results of (1 − 0.2) − 0.72 and
1 − 0.81, which are 7e-17 and 5e-17 from the decimals 0.08 and 0.19. Measured: (E3) evaluated
in 512-bit BigFloat with the exact decimals 0.08 and 0.19 reproduces Libxc to 3.8e-16 (zk,
restricted) and 5.2e-16 (zk, polarized) (probe "bigfloat", section 9), so the difference is
below rounding of the outputs. The weights are functions of (a₀, a_x, a_c), not independent
constants: with Libxc's external parameters set to (a₀, a_x, a_c) = (0.25, 0.5, 0.7) through
the public `xc_func_set_ext_params`, Libxc reports weights (0.25, 0.5, 0.30000000000000004,
0.7) and exx_coefficient 0.25, and its zk equals the weighted component sum exactly at n = 0.01,
σ = 1e-3 and n = 1, σ = 0.5 (probe "ext-params"; reproduced by the verifier's probe "api",
which adds n = 0.3, σ = 0.07, also exact).

The constants of each component are in its spec (section 6).

## 6. Building blocks

- `lda/lda_x.md`: Slater exchange e_lda_x, weight w₁.
- `gga/gga_x_b88.md`: Becke 88 exchange e_b88, weight w₂.
- `lda/lda_c_vwn_rpa.md` (Libxc `lda_c_vwn_rpa`, number 8, `xc_funcs.h` "Vosko, Wilk & Nusair
  (VWN5_RPA)"): VWN correlation e_vwn, weight w₃. This spec is written in parallel with this
  one; the file name assumes the spec is named after the Libxc identifier, as the others are.
- `gga/gga_c_lyp.md`: LYP correlation e_lyp, weight w₄.

Facts about the composite that its implementation has to carry:

1. **Mixed families.** B3LYP sums two LDA terms and two GGA terms. The composite has family
   GGA (inputs n and σ, or the five polarized inputs); its LDA terms take the densities only
   and contribute zero to every σ derivative, as (E4) states.
2. **Exact-exchange fraction.** a₀ = 0.2 is a parameter of the functional, in the functional's
   number type, and is reported to the caller (the analogue of Libxc's `exx_coefficient`).
   There is no range separation (Libxc reports nothing for `cam_alpha`, `cam_beta`,
   `cam_omega`).
3. **Weights tied to the fractions.** w₁ = 1 − a₀ − a_x depends on a₀, so where a₀, a_x or
   a_c is a parameter (for example for parameter gradients), the weights follow from it by
   (E3), and the reported exact-exchange fraction is the same a₀ that enters w₁.
4. **Semilocal outputs only.** Every output is e and its derivatives from (E3)–(E4); the
   a₀ E_x^HF term (E5) is never included in them.
5. **Kind.** B3LYP is of kind exchange-correlation (Libxc: `exchange_correlation`).

## 7. Domain, thresholds and limits

Domain: the union of the components' domains: n_α, n_β ≥ 0, σ_αα, σ_ββ ≥ 0, σ ≥ 0. Negative
density or σ, NaN or Inf is a caller error (design: throws), as is σ_αβ² > σ_αα σ_ββ beyond a
rounding bound; an input that any component rejects is rejected.

### PureXC rule

1. The composite has no threshold of its own. Each component applies the thresholds rule of
   its own spec, with its own defaults: density threshold 1e-15 for `lda_x`, `gga_x_b88` and
   `lda_c_vwn_rpa` and 1e-14 for `gga_c_lyp`; σ threshold 1.0000000000000027e-20 for
   `gga_x_b88` and 2.1544346900318888e-19 for `gga_c_lyp` (each applied as its spec states).
   The composite output is the weighted sum (E4) of the component outputs so obtained.
2. Hence at a density where some components are cut off and others are not (for example a
   restricted n with 1e-15 < n < 1e-14, where LYP is zero and VWN is not), the composite is the
   weighted sum of the nonzero components; only when every component is zero is the composite
   zero.

### Libxc behavior (information; checked against Libxc 7.0.0 outputs)

- Libxc reports for B3LYP density_threshold 1.0e-15, sigma_threshold 1.0000000000000027e-20,
  zeta_threshold 2.220446049250313e-16, tau_threshold 1.0e-20, while `gga_c_lyp` alone reports
  1.0e-14 and 2.1544346900318888e-19.
- With default settings, Libxc's B3LYP output equals the weighted sum of its four components,
  each evaluated alone with its own default thresholds, over a grid reaching down to n = 1e-16
  (probe "identity"): at every entry where that sum is zero, B3LYP is zero, and elsewhere the two
  agree to rounding. At restricted n = 5e-15, σ = 0: lda_x zk = −1.2629177257204722e-5,
  gga_x_b88 zk = −1.2630414417208015e-5, lda_c_vwn_rpa zk = −3.937529652223486e-5, gga_c_lyp
  zk = 0, and B3LYP zk = −1.758553890019077e-5, the weighted sum with LYP cut off (probe
  "thresholds"). At n = 1.5e-15 lda_x and gga_x_b88 are also zero (each spin channel 7.5e-16 is
  below their threshold), lda_c_vwn_rpa is −2.6573927553096408e-5, and B3LYP is
  −5.049046235088316e-6 = 0.19 × that.
- Setting B3LYP's density threshold to 1e-12 through the public `xc_func_set_dens_threshold`
  makes zk = 0 at restricted n = 5e-13 (default: −8.896763541343959e-5) and leaves n = 3e-12
  unchanged. The threshold reaches the components, not only the sum (verifier probe "api"):
  with it set, restricted n = 1.5e-12 and 1.9e-12 give zk = −5.980416873292054e-5 and
  −6.448424321894374e-5, equal to one unit in the last place to the weighted sum of
  lda_c_vwn_rpa and gga_c_lyp alone, that is with lda_x and gga_x_b88 cut off as each spin
  channel (7.5e-13, 9.5e-13) is below 1e-12 under their per-channel rule. With the default
  threshold the same points give −1.2743926784160938e-4 and −1.3766432852050807e-4. A single
  total-density cutoff of the sum at 1e-12 would keep all four terms there. Whether
  lda_c_vwn_rpa and gga_c_lyp receive the threshold too is not distinguished by these points (at
  n = 5e-13 all four are zero either way). PureXC's thresholds are parameters of each
  component, so this has no counterpart in the rule.

### Limits

- Every limit of a component carries over with its weight; the composite adds none. As a spin
  channel empties, the second derivatives diverge as those of B88 and Slater exchange do
  (`gga/gga_x_b88.md`, `lda/lda_x.md`).
- Cancellation between components: exchange and correlation outputs have opposite signs in
  places (for example vsigma: B88 negative, LYP positive), so a composite output can be much
  smaller than its weighted terms. Measured on the identity grid: restricted vsigma
  −3.08e-4 at n = 0.0251, σ = 0.0207, where Σ|wᵢ vsigmaᵢ| = 0.168; polarized v2rho2_αα
  = 3.15 at (n_α, n_β) = (3.17e-7, 1.27e-6), where Σ|wᵢ v2rho2ᵢ| = 6.6e3. The relative error of
  the composite there is set by the terms, not by the result (section 9).
- Entries that are zero in a component but not in the composite. B88's cross entries
  v2rhosigma α-ββ and β-αα are zero by its (E4), but Libxc returns rounding noise there of up to
  about 4e-15 of the row's largest entry (`gga/gga_x_b88.md`, section 9). In B3LYP the same
  entries carry LYP's nonzero value, so where 0.81 times LYP's entry is small against B88's
  diagonal entries, Libxc's composite entry has a relative error set by B88's noise. Measured
  (verifier probe "verify"): relative difference up to 6.9e-7 at (n_α, n_β) = (2.5e-7, 7.5e-7)
  (an entry of 214.578 in a row whose largest entry is about 1e14). Where LYP's term underflows
  (for example n = 1e-8, ζ = 0.95: Libxc gives 13388.7 for v2rhosigma α-ββ, against an exact value
  of about 4e-33), entries below 1e-10 of the row maximum differ from (E4) by at most 5e-15 of
  the row maximum.
- v2sigma2 at σ_σσ → 0 (`gga/gga_x_b88.md`, section 7, "v2sigma2 at very small reduced
  gradient"): Libxc's B88 v2sigma2 departs from its exact limit for x_σ below about 1e-12, and
  B3LYP inherits this through w₂ (LYP's v2sigma2 is zero). Measured (verifier probe "verify"):
  at σ = 0 (restricted) or σ_αα = σ_ββ = 0, Libxc's B3LYP v2sigma2 is 0.625 of (E4) evaluated
  with the exact B88 limit (relative difference 0.375) for n ≥ 1e-2; at |ζ| = 1 − 1e-6 with σ = 0
  the largest difference is 4.5e-2. PureXC follows the exact limit, as `gga/gga_x_b88.md` states.

## 8. Known misprints and ambiguities

- **Which VWN.** The papers name "VWN" for the local correlation; the VWN paper gives more than
  one parametrization, and programs differ in which one B3LYP uses. Libxc 7.0.0's B3LYP (402)
  uses `lda_c_vwn_rpa` (number 8, "VWN5_RPA"), as its public API reports (component ids
  1, 106, 8, 131, probe "aux"). Libxc also provides `hyb_gga_xc_b3lyp3` (394, "B3LYP with VWN
  functional 3 instead of RPA", components 1, 106, 30, 131) and `hyb_gga_xc_b3lyp5` (475, "B3LYP
  with VWN functional 5 instead of RPA", components 1, 106, 7, 131), with the same weights and
  exx_coefficient 0.2. Resolved: this spec follows Libxc 402, VWN RPA. The choice matters:
  replacing `lda_c_vwn_rpa` by `lda_c_vwn`, `lda_c_vwn_3` or `lda_c_vwn_1` in the weighted sum
  changes the restricted zk at the four restricted reference points of section 9 by 10% at
  n = 1e-6, σ = 1e-14; 1.65% at n = 0.01, σ = 1e-3; 0.59% at n = 1, σ = 0.5; and 0.15% at
  n = 100, σ = 1e4 (verifier probe "api"). The three alternatives give the same values at these
  ζ = 0 points (to the three digits shown); polarized inputs were not compared. [B93] uses PW92,
  not VWN, as its local correlation (section 2), so it does not settle the variant, and what
  [SDCF] says about it is not checked (section 2): **not settled** from the papers.
- **Form of the correlation weights.** (E1) ([B93] Eq. (2)) writes a_c ΔE_c^GGA as a gradient correction; for
  LYP, which is not a correction to a local functional, B3LYP uses (1 − a_c) E_c^VWN + a_c
  E_c^LYP (E2). Checked against Libxc outputs (weights 0.19 and 0.81).
- **Float64 weights.** Libxc's w₁ and w₃ differ from 0.08 and 0.19 by rounding (section 5); not
  observable in the outputs.

## 9. Libxc oracle

- Identifier `hyb_gga_xc_b3lyp` (number 402), Libxc 7.0.0 through Libxc.jl, `n_spin = 1` and
  `2`.
- Name "B3LYP", kind exchange_correlation, family hyb_gga; `is_hybrid` and `is_global_hybrid`
  true. Flags: vxc, exc, fxc, enforce_fhc, dim3. Supported derivatives [0, 1, 2].
- References reported by the API: [SDCF] (doi 10.1021/j100096a001) only.
- External parameters reported by the API (default and current value equal): `_a0` = 0.2
  ("Fraction of exact exchange"), `_ax` = 0.72 ("Fraction of GGA exchange correction"), `_ac` =
  0.81 ("Fraction of GGA correlation correction").
- Hybrid parameters reported: exx_coefficient 0.2 (also `xc_hyb_exx_coef`); cam_alpha,
  cam_beta, cam_omega, nlc_b, nlc_C report nothing.
- Components reported by the public `xc_num_aux_funcs`, `xc_aux_func_ids`,
  `xc_aux_func_weights` (probe "aux", both spin cases): 4 components, ids [1, 106, 8, 131] =
  `lda_x`, `gga_x_b88`, `lda_c_vwn_rpa`, `gga_c_lyp`, weights [0.08000000000000007, 0.72,
  0.18999999999999995, 0.81].
- Thresholds reported by the API: density_threshold 1.0e-15, sigma_threshold
  1.0000000000000027e-20, zeta_threshold 2.220446049250313e-16, tau_threshold 1.0e-20 (unused).

Identity (E4), probe "identity": Libxc's B3LYP outputs against the weighted sum of the four
components' Libxc outputs with the reported weights, orders 0–2, all output fields. Restricted:
n log-spaced over [1e-16, 1e3] (191 values) × s ∈ {0} ∪ log-spaced [1e-3, 10] (9 values), s
the PBE reduced gradient of the total density, 1910 points. Polarized: the same densities ×
s ∈ {0, 10^{−2.5}, 10^{−1.5}, 10^{−0.5}, 10^{0.5}} (s_β = 2 s_α) × ζ ∈ {0, 0.25, −0.6, 0.95, 1 − 1e-12, 1, −1},
σ_αβ = ½ √(σ_αα σ_ββ), 6685 points. No NaN; where the sum is zero, B3LYP is zero. Largest
relative difference, restricted: 6.5e-15 (zk), 3.6e-16 (vrho), 2.0e-14 (vsigma), 6.0e-15
(v2rho2), 7.7e-15 (v2rhosigma), 0 (v2sigma2); polarized: 3.9e-16, 5.4e-16, 3.5e-15, 2.0e-13,
2.8e-15, 0. The larger values are at points of cancellation between components (section 7,
"Limits"); measured against Σ|wᵢ rᵢ| instead of the sum, every field agrees to 3.9e-16 or
better (restricted) and 3.9e-16 or better (polarized). The same maxima hold on the grid starting
at n = 1e-10. v2sigma2 agrees bitwise at every point.

Agreement of (E3), with the components written from their specs (`lda/lda_x.md` (E2)/(E3),
`gga/gga_x_b88.md` (E1)–(E4), `gga/gga_c_lyp.md` (E1)/(E2), and VWN with the RPA parameters
interpolated in ζ by the exchange-like spin function, which matched Libxc's `lda_c_vwn_rpa` zk
to 1.1e-15 restricted and 9.4e-16 polarized at these points) and the exact decimal weights,
evaluated in 512-bit BigFloat (first derivatives by BigFloat central differences with relative
step 1e-60), with Libxc B3LYP in Float64, orders 0 and 1, probe "bigfloat":

- Restricted, 20 points: n log-spaced over [1e-6, 1e3] (10 values), s ∈ {0, 1} at odd and
  {0.3, 3} at even positions. Largest relative difference: 3.8e-16 (zk), 6.2e-16 (vrho),
  3.6e-15 (vsigma, points with σ > 0).
- Polarized, 20 points: n log-spaced over [1e-5, 1e2] (5 values) × ζ ∈ {0.25, −0.6, 0.95, 0},
  s_α = 0.3 or 2.0 alternating by density, s_β = 2 s_α, σ_αβ = ½ √(σ_αα σ_ββ). Largest relative
  difference: 5.2e-16 (zk), 3.8e-15 (vrho, both channels), 6.0e-15 (vsigma, all three).

Independent check of (E3)–(E4) at orders 0–2, verifier probe "verify": the four components
written again from their specs (`lda/lda_x.md` (E2)/(E3); `gga/gga_x_b88.md` (E3) restricted
and (E1)/(E4) polarized; `lda/lda_c_vwn_rpa.md` (E1)–(E5); `gga/gga_c_lyp.md` (E4) restricted
and (E1)/(E2) polarized, with section 5's constants), summed with the exact decimal weights in
1024-bit BigFloat. Every first and second derivative is a nested BigFloat finite difference
(central, relative step 1e-40; at σ_σσ = 0 or σ = 0 a one-sided second-order stencil). Libxc
B3LYP in Float64 at default thresholds; every point has each channel at least 5e-13, above
every component's density threshold.

- Restricted, 184 points: n log-spaced over [1e-8, 1e3] (23 values) × s ∈ {0, 0.01, 0.1, 0.5,
  1, 2, 5, 10} (s the reduced gradient of the total density). Largest relative difference:
  1.2e-14 zk, 1.5e-15 vrho, 1.9e-14 vsigma, 1.6e-12 v2rho2 (n = 1e-5, s = 0.01, a point of
  cancellation), 3.3e-14 v2rhosigma, 1.3e-15 v2sigma2 for σ > 0; 0.375 v2sigma2 at σ = 0
  (section 7, "Limits").
- Polarized, 320 points: n log-spaced over [1e-8, 1e3] (12 values) × ζ ∈ {0, ±0.5, ±0.95,
  ±(1 − 1e-6)} × s ∈ {0, 0.3, 2, 10} (s_α from 2n_α, s_β = s/2 from 2n_β; σ_αβ = +0.5 or
  −0.3 times √(σ_αα σ_ββ), alternating), with n ≥ 1e-6 for |ζ| = 1 − 1e-6. Largest relative
  difference over entries not below 1e-10 of their row's largest entry, |ζ| ≤ 0.95: 4.5e-15
  zk, 1.2e-13 vrho, 3.0e-14 vsigma, 3.3e-13 v2rho2, 6.9e-7 v2rhosigma (B88's cross-entry noise,
  section 7, "Limits"), 5.9e-15 v2sigma2 for σ > 0. |ζ| = 1 − 1e-6: 4.4e-15 zk, 4.1e-12 vrho,
  2.9e-9 vsigma, 1.1e-7 v2rho2, 9.1e-9 v2rhosigma, 3.0e-10 v2sigma2 for σ > 0, the near-empty
  channel effect of `gga/gga_x_b88.md`. v2sigma2 at σ_αα = σ_ββ = 0: 0.375 (|ζ| ≤ 0.95) and
  4.5e-2 (|ζ| = 1 − 1e-6), section 7. The 2040 entries below 1e-10 of their row's largest entry
  (exact zeros of (E4) such as v2sigma2 entries with σ_αβ, and LYP entries that underflow at
  low density) differ from (E4) by at most 5e-15 of the row's largest entry.
- Every output except v2sigma2 at σ = 0 meets 1e-6 relative at every entry not below 1e-10 of
  its row's largest entry.

Reference values (Libxc 7.0.0, Float64; last column: largest relative difference of (E3) in
BigFloat from the Libxc values in the row, probe "reference"):

| input | zk; vrho; vsigma | rel. diff |
|---|---|---|
| n = 1.0e-6, σ = 1.0e-14 | −0.010896648651279595; −0.010950685066609674; −125826.62242978702 | 5.8e-16 |
| n = 0.01, σ = 0.001 | −0.19167948539717838; −0.22200021963323707; −0.10690209733501797 | 2.6e-15 |
| n = 1.0, σ = 0.5 | −0.6482394766934618; −0.8469968114524564; −0.0034053652212550885 | 3.8e-16 |
| n = 100.0, σ = 1.0e4 | −2.8193330955908102; −3.7348985526386365; −8.062958120892365e-6 | 6.3e-16 |
| (n_α, n_β) = (0.3, 0.1), (σ_αα, σ_αβ, σ_ββ) = (0.02, 0.005, 0.01) | −0.5056317487852295; −0.6965291601121913, −0.5504056685305143; −0.01563502080374612, 0.005256840406141826, −0.05039117418076152 | 5.5e-16 |
| (1.0, 0.001), (0.5, 1e-4, 1e-6) | −0.7566747003909869; −1.0027012671575712, −0.3672516286850385; −0.002959728708601681, 0.004013719952978769, −12.28545559339804 | 1.2e-13 |

The 1.2e-13 of the last row is at a nearly empty β channel; `gga/gga_x_pbe.md` reports the same
1.2e-13 for PBE exchange at this input. The output is vsigma_ββ (verifier probe "reftab"; every
other output of the row agrees to 2.3e-15 or better), and the component is B88: Libxc's
`gga_x_b88` alone gives vsigma_ββ = −17.067320743124345, 1.2e-13 from its (E1)–(E4) in
BigFloat, and its weighted term −12.29 is almost all of the composite's −12.285 (LYP's
weighted vsigma_ββ is 0.0030).
