# gga_c_lyp: Lee–Yang–Parr correlation

## 1. Identifier

- Libxc identifier `gga_c_lyp`, number 131 (`XC_GGA_C_LYP` in `xc_funcs.h`, "Lee, Yang & Parr").
- Family GGA, kind correlation.
- Spin cases: spin-restricted (inputs n, σ) and spin-polarized (inputs n_α, n_β, σ_αα,
  σ_αβ, σ_ββ).

## 2. References

- [LYP] C. Lee, W. Yang, R. G. Parr, Phys. Rev. B 37, 785 (1988),
  doi:10.1103/PhysRevB.37.785. The functional as published contains the Laplacian of the
  density (through the second-order gradient expansion of the Colle–Salvetti formula), so it
  is not a function of Libxc's GGA inputs pointwise.
- [MSSP] B. Miehlich, A. Savin, H. Stoll, H. Preuss, Chem. Phys. Lett. 157, 200 (1989),
  doi:10.1016/0009-2614(89)87234-3. Rewrites [LYP] by partial integration into a form that
  contains only n_α, n_β and first derivatives; it has the same integral as [LYP] but a
  different integrand. This is the form Libxc evaluates (section 9, checked against Libxc
  outputs).
- Both references are the ones Libxc's API reports for this functional (section 9).
- **Not checked: the full text of neither paper was available for this spec** (both are
  behind publisher paywalls; no open copy was found). The equations below are the [MSSP]
  form as it is widely reproduced, and the equation numbers ([MSSP] Eq. (2) for the energy,
  [LYP] for the constants a, b, c, d) are not checked against the printed papers. Every
  equation of section 4 was instead verified numerically against Libxc 7.0.0 outputs
  (section 9), which fixes the formula and constants to rounding. An independent verifier
  also found no open copy of either paper (web search by title and DOI; no full text
  retrieved), and so did the final reviewer (the search returns the publisher pages and
  bibliographic entries only), so the equation numbers remain **not settled**. The functional
  is fixed by the agreement of section 4 with Libxc's outputs to rounding at every order
  Libxc provides; the open item is only the citation of equation numbers.

## 3. Variables and units

Hartree atomic units.

| symbol | meaning | unit |
|---|---|---|
| n_α, n_β, n = n_α + n_β | spin and total densities | bohr⁻³ |
| σ_αα = ∇n_α·∇n_α, σ_αβ = ∇n_α·∇n_β, σ_ββ = ∇n_β·∇n_β | contracted spin-density gradients (Libxc's inputs) | bohr⁻⁸ |
| σ = ∇n·∇n = σ_αα + 2σ_αβ + σ_ββ | total contracted gradient; the restricted input | bohr⁻⁸ |
| m = n^{−1/3} | auxiliary | bohr |
| ω(n), δ(n) | auxiliary functions of the total density (E2) | see below |
| C_F | Thomas–Fermi constant | — |
| e | correlation energy per volume | hartree bohr⁻³ |

ω has the units that make each term of (E1) an energy per volume (a, d, c carry units
through n^{1/3}); the papers state the constants in atomic units without separate units.

Outputs follow Libxc's layout: `zk` = e/n; `vrho` (α, β); `vsigma` (αα, αβ, ββ); `v2rho2`
(αα, αβ, ββ); `v2rhosigma` (α-αα, α-αβ, α-ββ, β-αα, β-αβ, β-ββ); `v2sigma2` (αα-αα, αα-αβ,
αα-ββ, αβ-αβ, αβ-ββ, ββ-ββ). Restricted: one entry each, derivatives with respect to n and σ.

## 4. Equations

(E1) Spin-polarized energy per volume, [MSSP] Eq. (2) (equation number not checked, see
section 2):

    e = − 4a/(1 + d m) · n_α n_β / n
        − a b ω { n_α n_β [ 2^{11/3} C_F (n_α^{8/3} + n_β^{8/3})
                            + (47/18 − 7δ/18) σ
                            − (5/2 − δ/18)(σ_αα + σ_ββ)
                            − (δ − 11)/9 · (n_α/n · σ_αα + n_β/n · σ_ββ) ]
                  − (2/3) n² σ + ((2/3) n² − n_α²) σ_ββ + ((2/3) n² − n_β²) σ_αα }

with σ = σ_αα + 2σ_αβ + σ_ββ and m = n^{−1/3}.

(E2) Auxiliary functions, [MSSP] after Eq. (2):

    ω = exp(−c m) / (1 + d m) · n^{−11/3}
    δ = c m + d m / (1 + d m)

(E3) Equivalent form of the last three terms in the braces of (E1). Substituting
σ = σ_αα + 2σ_αβ + σ_ββ (an algebraic identity, not a separate source):

    − (2/3) n² σ + ((2/3) n² − n_α²) σ_ββ + ((2/3) n² − n_β²) σ_αα
        = − (4/3) n² σ_αβ − n_α² σ_ββ − n_β² σ_αα

The left side is a difference of terms of size n² σ whose sum is of size n_β² σ_αα when
n_β ≪ n_α; evaluated as written in floating point it loses about 2 log₁₀(n/n_β) digits
(section 7, "Limits"). The right side has no such cancellation.

(E4) Spin-restricted energy per volume. Setting n_α = n_β = n/2 and
σ_αα = σ_αβ = σ_ββ = σ/4 in (E1):

    e(n, σ) = − a n / (1 + d m) − a b ω [ C_F n^{14/3} − (3 + 7δ)/72 · n² σ ]

Equivalently, since ω n^{14/3} = n e^{−cm}/(1 + dm),

    e(n, σ) = − a/(1 + d m) · { n + b e^{−cm} [ C_F n − (3 + 7δ)/72 · n^{−5/3} σ ] }.

(E4) equals (E1) at those inputs; measured in 512-bit BigFloat over the restricted test
points of section 9, the largest relative difference is 4e-153.

Properties used by the implementer:

- e is affine in (σ_αα, σ_αβ, σ_ββ), and in σ in the restricted case. Hence every second
  derivative with respect to the σ variables is zero (v2sigma2 = 0; Libxc reports 0 for every
  component, checked against Libxc outputs at n = 0.01, σ = 1e-3; n = 1, σ = 0.5; and
  (n_α, n_β) = (0.3, 0.1), σ = (0.02, 0.005, 0.01)), and vsigma does not depend on σ.
- σ_αβ enters only through σ (with weight 2) in (E1), or through −(4/3) n² σ_αβ and σ in the
  form with (E3). Unlike PBE exchange, vsigma_αβ is not zero.
- At a fully polarized point (n_β = 0, σ_αβ = σ_ββ = 0), e = 0 exactly: n_α n_β = 0 and, by
  (E3), the remaining terms are −n_β² σ_αα = 0.

## 5. Constants

| constant | value | source | status |
|---|---|---|---|
| a | 0.04918 | [LYP] (from Colle–Salvetti); Libxc API `_a` | checked against Libxc (API value); paper value not read (section 2) |
| b | 0.132 | [LYP]; Libxc API `_b` | checked against Libxc (API value); paper value not read |
| c | 0.2533 | [LYP]; Libxc API `_c` | checked against Libxc (API value); paper value not read |
| d | 0.349 | [LYP]; Libxc API `_d` | checked against Libxc (API value); paper value not read |
| C_F | (3/10)(3π²)^{2/3} = 2.871234000188191815942… | [LYP], [MSSP] definition of the Thomas–Fermi constant | checked against Libxc outputs (the exact expression reproduces Libxc to 3.6e-15 in zk) |
| 2^{11/3} C_F | 36.46239897876477… | derived | — |
| 47/18, 7/18, 5/2, 1/18, 11/9, 2/3 | exact rationals | [MSSP] Eq. (2) | checked against Libxc outputs |

The four constants a, b, c, d are used exactly as the decimals above (Libxc reports them as
those Float64 values and no other values were found). C_F is the exact expression, not a
rounded decimal: the decimal 2.871234 differs from it by 6.6e-11 relative, and the
exact expression agrees with Libxc to the 1e-15 level of section 9 (an evaluation with the
decimal was not run).

## 6. Building blocks

- None. The functional uses no other spec's formulas (it does not contain a uniform-gas
  correlation as a separate term).

## 7. Domain, thresholds and limits

Domain: n_α, n_β ≥ 0, σ_αα, σ_ββ ≥ 0, σ ≥ 0. Negative density or σ, NaN or Inf is a caller
error (design: throws), as is σ_αβ² > σ_αα σ_ββ beyond a rounding bound.

### PureXC rule

Parameters, defaults as Libxc 7.0.0 reports them for this functional: density threshold
n_thr = 1e-14; gradient threshold σ_thr = n_thr^{4/3} = 2.1544346900318888e-19 (Float64).
Applied as follows:

1. If the total density n < n_thr (strict), the energy and every derivative are zero.
   There is no per-channel cutoff and nothing is raised in the restricted case: restricted
   input with n_thr ≤ n < 2 n_thr is evaluated by (E4) at the given n. (Checked against
   Libxc outputs, see below.)
2. Otherwise, in the polarized case each channel density is raised to max(n_σ, n_thr)
   before (E1) is evaluated; n is the sum of the raised channels. As in `gga/gga_c_pbe.md`
   rule 2: every derivative is that of n_r·ε at the raised densities (n_r the sum of the
   raised channels), `zk` is ε at the raised densities, and the energy output is e = n·ε
   with the caller's n. The derivative with respect to a raised channel is the derivative at
   n_thr, not zero. (Checked against Libxc outputs, see below.)
3. σ_σσ (restricted: σ) is raised to max(σ_σσ, σ_thr²) = max(σ_σσ, 4.6415888336128007e-38),
   the same rule as the other GGAs; σ_αβ is used as given, and the total σ of (E1) is formed
   from the raised σ_αα, σ_ββ and the given σ_αβ. Since e is affine in σ, the derivatives are
   the same with and without this rule, and e changes by at most |∂e/∂σ_σσ|·σ_thr². Libxc's
   outputs do not show whether it applies the floor (see below), so this clause is PureXC's
   own rule, kept for uniformity with the other GGA specs.
4. No ζ threshold. (E1) is written in n_α and n_β and has no factor (1 ± ζ)^p, so there is
   nothing to replace. Libxc reports ζ threshold 2.220446049250313e-16 for this functional;
   its effect is described below and is **not settled**.

### Libxc behavior (information; checked against Libxc 7.0.0 outputs)

- Rule 1: unpolarized σ = 0 (and σ = 1e-30): n = 0.999e-14 gives zk = 0 and zero
  derivatives; n = 1.0e-14 gives zk = −3.0357752915807657e-6, vrho = −4.0476379248213856e-6;
  n = 1.999e-14, 2.0e-14 and 2.001e-14 give distinct nonzero values (no per-channel cutoff,
  no raising). Polarized n_α = n_β = 0.4995e-14 gives zeros; n_α = n_β = 0.5e-14, 0.5005e-14
  and 0.9995e-14 all give zk = −3.8247758265115905e-6, vrho = (−5.099601949852494e-6,
  −5.099601949852494e-6), which equal the restricted values at n = 2e-14: the channels were
  raised to n_thr.
- Rule 2: polarized (n_α, n_β) = (0.01, 0), (0.01, 5e-15) and (0.01, 1e-14) with
  σ = (1e-3, 0, 0) give bit-identical outputs through order 2 (zk = −1.9127457458365678e-13,
  vrho = (1.1598532044224638e-13, −0.1912674581557433), vsigma = (−8.828387562495911e-13,
  2.1965500728902225, 1.6474614504033984), v2rho2_ββ = 142.98584236985252); (0.01, 1.5e-14)
  differs.
- Rule 3: unpolarized n = 1e-12 with σ ∈ {0, 0.5, 1, 1.5, 2} × σ_thr² and {0.5, 1, 1.5} × σ_thr
  gives bit-identical outputs, and polarized (0.01, 0.01) with σ_ββ ∈ {0, 0.5, 1, 1.5} ×
  σ_thr² likewise. This is expected from the affine dependence on σ whether or not the floor
  is applied, so the probes do not settle Libxc's application (at n = 1e-12, in addition,
  e^{−cm} underflows, see "Limits").
- σ_αβ clamp (Libxc only): at (n_α, n_β) = (0.1, 0.05), σ_αα = 1e-2, σ_ββ = 1e-4,
  σ_αβ = 0.006 gives the same outputs as 0.00505 = (σ_αα + σ_ββ)/2, and −0.006 the same as
  −0.00505, while 9e-4 and 2e-3 are used as given: Libxc clamps σ_αβ to
  [−(σ_αα + σ_ββ)/2, +(σ_αα + σ_ββ)/2], as for `gga_c_pbe`. PureXC throws for
  σ_αβ² > σ_αα σ_ββ beyond a rounding bound instead (design).
- Near full polarization Libxc's outputs differ from (E1) evaluated exactly (BigFloat), by
  an amount that grows like a few eps/(1 − ζ), with 1 − ζ = 2 n_β/n. Measured, Libxc versus
  (E1) in 512-bit BigFloat at n_α = 1, σ_αα ∈ {0, 1}, σ_αβ = σ_ββ = 0, relative difference:
  1 − ζ = 2e-6: zk 1e-11, vrho_α 7e-10; 2e-8: zk 4e-9, vrho_α 1.2e-7; 2e-10: zk 1e-7,
  vrho_α 5e-7, vsigma_αα 1e-6; 2e-12: zk 3e-5, vrho_α 4e-5, vsigma_αα 2e-4; 2e-14:
  zk 8e-4, vrho_α 1.8e-3, vsigma_αα 4e-3. At n_α = 1e3 the same 1 − ζ gives larger
  differences (vrho_α 1.3e-4 at 2e-10, 1.3 at 2e-14), and where the rounded ζ is exactly 1
  (n_β/n_α ≤ about 1e-16, possible above the threshold only for n ≳ 100) zk differs by 18 %.
  vrho_β and vsigma_αβ agree to rounding at every such point. The size of the differences,
  proportional to eps/(1 − ζ), is consistent with Libxc forming the formula from ζ (for
  example n_α n_β as n²(1 − ζ²)/4), but which factors Libxc forms that way and how its ζ
  threshold enters were **not settled**: the public API and outputs do not determine them,
  and the hypotheses tried (replacing n_β everywhere, or only in n_β^{8/3}, by n·ε_ζ/2 when
  the rounded 1 − ζ < ε_ζ) do not reproduce Libxc at (n_α, n_β) = (1e3, 1e-14), σ_αα = 1
  (Libxc zk = −4.673252226778973e-18; exact −4.130879321184712e-18; the hypotheses
  −4.586e-17 and −4.131e-18). The difference is Libxc's rounding error, not a different
  formula: the exact (E1) is well conditioned there in n_α, n_β (see "Limits"). For the
  oracle comparison these points fall under the tolerance policy's "larger of Libxc's error
  and 4 eps against BigFloat"; with a flat 1e-6 floor, points with 1 − ζ ≲ 1e-10 at n ≈ 1
  (and larger 1 − ζ at larger n) would fail on correct code.
- At order 2 the near-polarization difference is largest, and grows fastest, in one
  component: v2rhosigma β-ββ = ∂²e/∂n_β∂σ_ββ as 1 − ζ → 0 (by symmetry α-αα as 1 + ζ → 0).
  Measured, Libxc versus (E1) in 512-bit BigFloat (derivatives by BigFloat central
  differences, two step sizes 1e-30 and 1e-50 relative agreeing to all printed digits), at
  σ_αβ = σ_ββ = 0, σ_αα ∈ {0, 1}: at n_α = 1, 1 − ζ = 1e-5: 2.4e-7; 1e-6: 1.5e-5; 1e-7:
  2.7e-3; 1e-8: 0.46. At n_α = 1e-3: 5.2e-7, 9.3e-5, 3.2e-2, 2.2 for the same 1 − ζ. The
  difference grows roughly like 1/(1 − ζ)², one power faster than at order 1. The other five
  v2rhosigma components and all of v2rho2 stay within about 3e-7 at 1 − ζ ≥ 1e-7 (v2rho2
  2.1e-6 at n_α = 100, 1 − ζ = 1e-8). The exact ∂²e/∂n_β∂σ_ββ is a smooth function of n_α,
  n_β there (its n_β dependence is polynomial apart from powers of n = n_α + n_β), so this is
  Libxc's rounding, not a different formula. Consequence for the oracle comparison: with a
  flat 1e-6 floor, v2rhosigma fails on correct code already at |ζ| = 1 − 1e-6 for any density
  probed (1e-8 to 1e3); the "larger of Libxc's error and 4 eps against BigFloat" policy is
  needed there. (Checked against Libxc outputs; probe: polarized scan at fixed n_α ∈
  {1e-3, 1, 100}, 1 − ζ from 1e-2 to 1e-8, derivatives 0:2.)

### Limits

- Low density: e^{−c m} underflows. With σ = 1e-20, Libxc's restricted vsigma is
  4.5e-99 at n = 1e-9, 1.7e-285 at n = 5e-11 and exactly 0 at n = 3e-11 (e^{−c n^{−1/3}}
  with c n^{−1/3} ≈ 786 at 3e-11; Float64 exp underflows to 0 beyond about 745, and to
  subnormals beyond about 708). Below that only the first term of (E1)/(E4) remains:
  e ≈ −a n/(1 + d m) (restricted). This is the formula's value in Float64, not a threshold.
- n → ∞: m → 0, δ → 0, ω → n^{−11/3}; e stays finite per electron.
- σ → ∞: e is affine in σ and the σ coefficient of (E4), a b ω n² (3 + 7δ)/72, is
  positive, so restricted e grows without bound as σ grows (no saturation as in PBE). Not a
  domain limit; both Libxc and (E4) return the affine value (n = 100, σ = 1e4 in section 9).
- n_β → 0 at fixed n_α (polarized): e → 0 continuously. The terms of (E1) are of size
  n² σ and n_α n_β n^{8/3}, while their sum is of size n_α n_β (first term) plus n_β² σ_αα;
  evaluated in the form with (E3), every term is proportional to n_β or n_β², so there is no
  cancellation of large terms. In the form (E1) as written, the σ_αα coefficient
  (2/3) n² − n_β² is cancelled by −(2/3) n² down to −n_β², which loses about
  2 log₁₀(n/n_β) digits in vsigma_αα. The exact function has no singularity at n_β = 0
  (all powers of n_β are nonnegative integers or 8/3, so through order 2 the derivatives
  stay finite); orders above 2 in n_β of n_β^{8/3} diverge as n_β → 0 (third derivative
  ∝ n_β^{−1/3}), and are finite above the threshold only because of rule 2.
- Implementation note (how PureXC evaluates (E1); the functional is unchanged): near full
  polarization at large n, with n_β at or near n_thr, x_β^{8/3} = (n_β/n)^{8/3} can be below
  the smallest subnormal (n_thr/n = 2e-129 in Float64 at n = 4.9e114 gives 6.6e-344), while
  the high derivatives in n_β of the brace term 2^{11/3} C_F n_α n_β x_β^{8/3} are normal.
  PureXC carries that term as a scaled value t·2^E with a separate power-of-two exponent E,
  evaluates it at the default seeds and the rest of (E1) at a raised seed of the smaller
  channel, and adds the two only as derivatives, where 2^E is applied (exactly where the
  result is normal). The value and every derivative are those of (E1) and rules 1 to 5.

## 8. Known misprints and ambiguities

- [LYP] versus [MSSP]: [LYP] contains ∇²n (and t_W); [MSSP] is the same functional after
  partial integration. The two integrands differ pointwise; only their integrals agree. Libxc
  evaluates the [MSSP] integrand (section 9: agreement to rounding at 95 points with
  nonzero gradients). PureXC implements [MSSP] (E1).
- The spin-polarized [MSSP] form is a function of σ_αα, σ_ββ and σ = |∇n|² (which brings in
  σ_αβ); the restricted (E4) follows from it by substitution, not from a separate published
  formula.
- Equation numbers and printed constants were not read in either paper (section 2); no
  misprint could be checked.

## 9. Libxc oracle

- Identifier `gga_c_lyp` (number 131), Libxc 7.0.0 through Libxc.jl, `n_spin = 1` and `2`.
- Name "Lee, Yang & Parr", kind correlation, family GGA. Flags: vxc, exc, fxc, enforce_fhc,
  dim3. Supported derivatives [0, 1, 2].
- References reported by the API: [LYP] (doi 10.1103/PhysRevB.37.785) and [MSSP]
  (doi 10.1016/0009-2614(89)87234-3).
- External parameters reported by the API (default and current value equal): `_a` = 0.04918
  ("Parameter a of LYP"), `_b` = 0.132 ("Parameter b of LYP"), `_c` = 0.2533 ("Parameter c of
  LYP"), `_d` = 0.349 ("Parameter d of LYP").
- Thresholds reported by the API: density_threshold 1.0e-14, sigma_threshold
  2.1544346900318888e-19, zeta_threshold 2.220446049250313e-16, tau_threshold 1.0e-20 (unused
  by a GGA).

Agreement of (E1), (E2) and (E4), evaluated in 512-bit BigFloat (derivatives by BigFloat
central differences with relative step 1e-60), with Libxc in Float64, orders 0 and 1:

- Restricted, 35 points: n log-spaced over [1e-5, 1e3] (10 values), s = |∇n|/(2 (3π²)^{1/3}
  n^{4/3}) ∈ {0, 0.3, 3}, plus s = 1 at every second n. Largest relative difference:
  3.6e-15 (zk), 1.5e-15 (vrho), 1.1e-15 (vsigma).
- Polarized, 60 points: the same 10 densities, ζ ∈ {0.25, −0.6, 0.95}, channel reduced
  gradients s_σ = |∇n_σ|/(2 (6π²)^{1/3} n_σ^{4/3}) ∈ {0.01, 1}, σ_αβ = ½ √(σ_αα σ_ββ).
  Largest relative difference: 6.5e-15 (zk), 9.6e-14 (vrho), 3.6e-14 (vsigma); the largest
  vrho or vsigma difference is 9.6e-14 at ζ = 0.95, 2.5e-14 at ζ = 0.25 and 3.5e-14 at
  ζ = −0.6 (where it comes from in Libxc was not analyzed; all are far below 1e-6).
- Orders 0 to 2, independent check (an implementation written from sections 4 and 7 of this
  spec only: (E1) with (E2) for polarized input, (E4) for restricted input, rule 2 for
  channels below n_thr; 512-bit BigFloat; first and second derivatives by BigFloat central
  differences with relative step 1e-40; v2sigma2 = 0 by the affine dependence on σ). Grid:
  n at 12 log-spaced values over [1e-8, 1e3]; restricted s ∈ {0, 0.1, 0.5, 1, 3, 10}
  (72 points); polarized ζ ∈ {0, ±0.5, ±0.95, ±(1 − 1e-6)}, s_α ∈ {0, 0.5, 2, 10},
  s_β = 0.7 s_α, σ_αβ = cos θ √(σ_αα σ_ββ) with cos θ cycling through {1, 0.3, −0.7}
  (336 points, of which 96 at |ζ| = 1 − 1e-6; at n = 1e-8 and n = 1e-7 those have a channel
  below n_thr and exercise rule 2). Largest relative difference from Libxc:
  - restricted: zk 3.8e-15, vrho 2.2e-15, vsigma 5.2e-15, v2rho2 1.6e-14, v2rhosigma
    1.1e-14; v2sigma2 exactly 0 in Libxc;
  - polarized, |ζ| ≤ 0.95: zk 1.2e-12, vrho 3.9e-13, vsigma 6.2e-14, v2rho2 3.7e-13,
    v2rhosigma 2.0e-13; v2sigma2 exactly 0 in Libxc;
  - polarized, |ζ| = 1 − 1e-6: zk 1.1e-8, vrho 6.8e-9, vsigma 1.2e-9, v2rho2 4.8e-8,
    v2rhosigma 1.3e-4 (the β-ββ, respectively α-αα, component; section 7, "Libxc behavior").
  Libxc's v2sigma2 was exactly 0 at every point probed (restricted and polarized, ζ as above,
  s ∈ {0, 1, 10}).

Reference values (Libxc 7.0.0, Float64; last column: largest relative difference of the
equations in BigFloat from the Libxc values in the row, orders 0 and 1):

| input | zk; vrho; vsigma | rel. diff |
|---|---|---|
| n = 1.0e-4, σ = 1.0e-10 | −0.00577239842787402; −0.007498778202067181; 9.928114639046763 | 3.6e-16 |
| n = 0.01, σ = 0.001 | 0.014631075613912317; −0.07172821668465287; 0.35598201699276016 | 1.5e-15 |
| n = 1.0, σ = 0.5 | −0.04701120977382874; −0.05243885400951806; 0.00034159045647024194 | 3.2e-16 |
| n = 100.0, σ = 1.0e4 | −0.06214167453022569; −0.06392765256305948; 1.4268990087431405e-7 | 7.4e-16 |
| (n_α, n_β) = (0.3, 0.1), (σ_αα, σ_αβ, σ_ββ) = (0.02, 0.005, 0.01) | −0.03525989227948791; −0.02434887112370944, −0.09016916861987288; −0.0011254355589898804, 0.006489926427335588, 0.0076153619863254685 | 1.9e-15 |
| (1.0, 0.001), (0.5, 1e-4, 1e-6) | −0.000282694263378925; −3.207696957525892e-5, −0.28286063399488437; −4.108349339381812e-6, 0.004955209818492306, 0.003722644014182662 | 3.2e-13 |

The positive zk at n = 0.01, σ = 0.001 is the formula's value (the affine σ term exceeds the
uniform-gas part there), not an error.
