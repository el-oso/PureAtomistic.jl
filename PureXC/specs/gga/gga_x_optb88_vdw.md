# gga_x_optb88_vdw: optB88 exchange (Klimeš, Bowler, Michaelides 2010)

## 1. Identifier

- Libxc identifier `gga_x_optb88_vdw`, number 139 (`XC_GGA_X_OPTB88_VDW`, "opt-Becke 88 for
  vdW", in the public header `xc_funcs.h`).
- Family GGA, kind exchange.
- Spin cases: spin-restricted (inputs n, σ) and spin-polarized (inputs n_α, n_β, σ_αα,
  σ_αβ, σ_ββ).
- The exchange part of optB88-vdW: E_xc = E_x^optB88 + E_c^LDA + E_c^nl ([K10] Eq. (1)). This
  spec covers E_x^optB88 only; the other two terms are described in `notes/vdw-methods.md`.

## 2. References

- [K10] J. Klimeš, D. R. Bowler, A. Michaelides, "Chemical accuracy for the van der Waals
  density functional", J. Phys.: Condens. Matter 22, 022201 (2010),
  doi:10.1088/0953-8984/22/2/022201 (the reference Libxc's API reports for this functional).
  **Read as arXiv:0910.0438v1** (its only version, from the arXiv LaTeX source); the journal
  version was not read (the publisher's PDF link returned an HTML page). The equation numbers
  below are those of the arXiv text; whether the journal numbering is the same was not checked.
  Used: Eq. (1) (the vdW-DF form of E_xc), Eq. (3) (the B88 enhancement factor in the variable
  s, with c = 2^{4/3}(3π²)^{1/3}, μ ≅ 0.2743 and β = 9μ(6/π)^{1/3}/(2c) for B88), and the
  text after Eq. (3): "an optimal μ/β of 1.2 and a μ of 0.22", named optB88.
- [B88] A. D. Becke, Phys. Rev. A 38, 3098 (1988), doi:10.1103/PhysRevA.38.3098. Not read
  (see `gga/gga_x_b88.md`); the form is taken from `gga/gga_x_b88.md` and [K10] Eq. (3).
- [PBE] J. P. Perdew, K. Burke, M. Ernzerhof, Phys. Rev. Lett. 77, 3865 (1996),
  doi:10.1103/PhysRevLett.77.3865. Its Eq. (11), the exact spin scaling of exchange, as in
  `gga/gga_x_pbe.md`. [K10] does not discuss spin polarization.

## 3. Variables and units

Hartree atomic units. The variables and the output layout are those of `gga/gga_x_b88.md`
section 3: n_α, n_β, n (bohr⁻³); σ_αα, σ_αβ, σ_ββ, σ (bohr⁻⁸); x_σ = √σ_σσ / n_σ^{4/3};
s_σ the PBE reduced gradient of the density 2n_σ, s_σ² = σ_σσ / (4 (6π²)^{2/3} n_σ^{8/3});
outputs `zk` = e/n, `vrho`, `vsigma`, `v2rho2`, `v2rhosigma`, `v2sigma2` in Libxc's order.

Two further symbols:

| symbol | meaning | unit |
|---|---|---|
| t_σ = x_σ² = σ_σσ / n_σ^{8/3} | squared reduced gradient of channel σ, formed without a square root | — (atomic units) |
| c = 2^{4/3} (3π²)^{1/3} = 2 (6π²)^{1/3} | x_σ = c s_σ ([K10] after Eq. (3)) | — |

[K10] writes s = \|∇n\| / (2 (3π²)^{1/3} n^{4/3}) for the total density of a spin-unpolarized
system. With n_α = n_β = n/2 the per-channel x_σ equals c s, so [K10]'s s is the s_σ of each
channel, and the polarized case follows by the spin scaling (E4).

## 4. Equations

(E1) Spin-polarized energy, per spin channel. The form of `gga/gga_x_b88.md` (E1), with
optB88's β and γ:

    E_x = Σ_σ ∫ d³r e_σ(n_σ, σ_σσ),
    e_σ = −C_x n_σ^{4/3} F(x_σ),
    F(x) = 1 + (β/C_x) x² / (1 + γ β x sinh⁻¹ x)

with C_x = (3/4)(6/π)^{1/3} (`lda/lda_x.md` (E3)).

(E2) The same enhancement factor in [K10]'s variable, [K10] Eq. (3):

    F(s) = 1 + μ s² / (1 + β_K s sinh⁻¹(c s))

(β_K is [K10]'s β; the subscript keeps it apart from the β of (E1).) With x = c s, (E1) and
(E2) are the same function when

    β = C_x μ / c²,    γ = β_K / (c β) = c / ((μ/β_K) C_x)

For optB88, [K10] gives μ = 0.22 and μ/β_K = 1.2, so

    β = 0.22 C_x / c²,    γ = c / (1.2 C_x)

(γ does not depend on μ). Check of this mapping on B88: [K10]'s B88 values μ = β_B88 c²/C_x and
β_K = 9μ(6/π)^{1/3}/(2c) give γ = 9(6/π)^{1/3}/(2 C_x) = 6 exactly and β = 0.0042, the values
of `gga/gga_x_b88.md` (evaluated: β_K(B88) = 0.1964479653219260 = 6 · 0.0042 · c).

(E3) Spin-restricted energy density, n_α = n_β = n/2, σ_αα = σ_ββ = σ/4:

    e(n, σ) = 2 e_σ(n/2, σ/4)

(E4) Spin-polarized energy density, by [PBE] Eq. (11) as in `gga/gga_x_b88.md` (E4):

    e(n_α, n_β, σ_αα, σ_αβ, σ_ββ) = e_α(n_α, σ_αα) + e_β(n_β, σ_ββ)

The energy does not depend on σ_αβ.

(E5) Evaluation requirement. F depends on x only through t = x² and
g(t) = x sinh⁻¹ x = √t sinh⁻¹ √t = t h(t),  h(t) = sinh⁻¹√t / √t:

    F = 1 + (β/C_x) t / (1 + γ β g(t)),    t = σ_σσ / n_σ^{8/3}

g is an even function of x and a smooth function of t ≥ 0, with Maclaurin series
g(t) = Σ_{k≥0} c_k t^{k+1}, c_k = (−1)^k (2k)! / (4^k (k!)² (2k+1)) (c_0 = 1, c_1 = −1/6,
c_2 = 3/40, c_3 = −5/112, c_4 = 35/1152), convergent for t < 1. For large x,
sinh⁻¹ x = ln(2x) + 1/(4x²) + O(x⁻⁴), so g = x ln(2x) + 1/(4x) + O(x⁻³).

Requirement: g (equivalently h) is evaluated as a function of t, so that no derivative passes
through √σ_σσ, at every derivative order PureXC gates (0 to 10 against BigFloat, `AGENTS.md`),
with the accuracy measured for B88 (`test/scans/b88_h_switch.jl`, orders 0 to 10). g does not
depend on β or γ, so the evaluation of x sinh⁻¹ x as a function of x² that PureXC's B88
building block uses applies unchanged; this functional is that block with optB88's (β, γ).

Reason, measured (order-3 truncated Taylor arithmetic in Float64, the kind PureXC's AD uses,
against the exact series in 1024-bit BigFloat; relative error of the Taylor coefficients of
g(t) of orders 0, 1, 2, 3):

| t | through √t (closed form) | series, 31 terms |
|---|---|---|
| 0.25 | 4.8e−17, 7.2e−17, 2.8e−16, 3.5e−16 | 4.8e−17, 4.7e−17, 6.1e−17, 4.3e−16 |
| 1e−2 | 1.8e−16, 8.7e−17, 3.1e−14, 9.5e−13 | (21 terms) 3.5e−18, 8.7e−17, 1.6e−16, 2.2e−16 |
| 1e−4 | 1.5e−16, 1.7e−19, 3.2e−12, 1.4e−8 | (21 terms) 1.5e−17, 1.7e−19, 1.5e−16, 9.2e−17 |
| 1e−8 | 1.3e−16, 3.5e−17, 2.1e−8, 2.3 | (21 terms) 3.6e−17, 7.6e−17, 9.5e−19, 5.9e−17 |
| 1e−16 | 1.1e−16, 3.3e−17, 0.50, 1.5e16 | (21 terms) 1.7e−17, 3.3e−17, 8.7e−17, 1.6e−17 |

The closed form loses about eps/t at order 2 and eps/t² at order 3 (cancellation in the
derivatives of √t); a series in t does not.

A truncated Maclaurin series needs more terms at higher orders. Measured in 1024-bit BigFloat
(series of N terms against 600 terms), relative truncation error of the Taylor coefficients of
g at t₀ = 1/4, orders 0 to 10:

| N | orders 0–3 | order 6 | order 8 | order 9 | order 10 |
|---|---|---|---|---|---|
| 31 | ≤ 4.9e−16 | 3.7e−11 | 1.7e−8 | 2.7e−7 | 3.7e−6 |
| 41 | ≤ 7.2e−22 | 1.4e−16 | 1.2e−13 | 2.8e−12 | 5.4e−11 |
| 61 | ≤ 1.2e−33 | 8.2e−28 | 1.8e−24 | 6.5e−23 | 2.0e−21 |

So 31 terms at a switch t₀ = 1/4 fail the 1e−6 floor at order 10; any self-contained series
must have its switch point and term count measured at orders 0 to 10.

## 5. Constants

| constant | value | source | status |
|---|---|---|---|
| μ (coefficient of s² in (E2)) | 0.22 | [K10] text after Eq. (3) | paper |
| μ/β_K | 1.2 | [K10] text after Eq. (3) | paper |
| β_K = μ/1.2 | 0.18333… | derived | paper |
| c = 2^{4/3}(3π²)^{1/3} | 7.795554179441508 | [K10] after Eq. (3) | paper |
| C_x = (3/4)(6/π)^{1/3} | 0.9305257363491000… | `lda/lda_x.md` (E3) | paper |
| β = 0.22 C_x / c² | 0.0033686592390592685 (Float64 of the exact value 3.3686592390592685117e−3) | derived from (E2) | paper |
| γ = c / (1.2 C_x) | 6.981317007977318 (Float64 of 6.9813170079773183077) | derived from (E2) | paper |

PureXC uses the exact expressions β = 0.22 C_x/c² and γ = c/(1.2 C_x), evaluated in the
number type. Libxc's API reports `_beta` = 0.00336865923905927 and `_gamma` =
6.98131700797731, 15-digit decimals of the same values (relative differences from the exact
values 5.0e−16 and −1.2e−15). In the Libxc decimals the small-s coefficient is
0.22000000000000011 and μ/β_K is 1.2000000000000014. Measured at six restricted points
(n, σ) ∈ {(1e−6, 1e−14), (0.01, 1e−3), (1, 0.5), (100, 1e4), (0.05, s = 3), (1e−3, s = 30)},
orders 0–2: (E1)–(E4) with either set agree with Libxc to 1.9e−16 or better in zk and to
1.9e−15 or better in vrho and vsigma; the exact set differs from Libxc by at most 1.8e−15
(vsigma), the decimal set by at most 6.5e−16. Both are far inside the 1e−6 floor; the
difference is the rounding of Libxc's decimals.

## 6. Building blocks

- `gga/gga_x_b88.md`: the functional form (E1)–(E4), output layout, thresholds rule, and the
  Libxc behavior at small x; this functional is B88 with (β, γ) = (0.22 C_x/c², c/(1.2 C_x))
  instead of (0.0042, 6). Checked against Libxc outputs: setting `gga_x_optb88_vdw`'s
  external parameters through `xc_func_set_ext_params` to (0.0042, 6.0) gives outputs
  bit-identical to `gga_x_b88` at (n, σ) = (0.01, 1e−3) and (1, 0.5), orders 0–2.
- The B88 building block's evaluation of x sinh⁻¹ x as a function of x² (E5), which does not
  depend on (β, γ) and is reused unchanged.
- `lda/lda_x.md`: −C_x n_σ^{4/3}, the β = 0 limit.
- `notes/zk-normalization.md`: the zk rule.

## 7. Domain, thresholds and limits

Domain: as `gga/gga_x_b88.md` (negative density or σ, NaN or Inf, and σ_αβ² > σ_αα σ_ββ beyond
a rounding bound are caller errors and throw).

### PureXC rule

The rule of `gga/gga_x_b88.md` with the same parameters (n_thr = 1e−15, σ_thr =
1.0000000000000027e−20, as Libxc 7.0.0 reports them for this functional), checked against Libxc
outputs below:

1. If the total density n < n_thr, the energy and every derivative are zero.
2. Otherwise a spin channel with n_σ ≤ n_thr contributes zero to e and every derivative.
   Restricted input is n_α = n_β = n/2, so its energy is zero for n ≤ 2 n_thr.
3. σ_σσ (restricted: σ) is raised to max(σ_σσ, σ_thr²) = max(σ_σσ, 1.0000000000000052e−40);
   restricted, the raised σ is then divided by 4 for the channel, not raised again. The
   derivatives at a raised σ are those of (E1)–(E4) at the floor.
4. zk follows `notes/zk-normalization.md`: zk = e/n with the caller's n. (Libxc normalizes
   differently when a channel is empty; see below.)

### Libxc behavior (information; checked against Libxc 7.0.0 outputs)

- Rules 1 and 2, restricted, σ = 0: zk = vrho = vsigma = 0 for n ∈ {0.999, 1.0, 1.001, 1.999,
  2.0} × 1e−15; at n = 2.001e−15 zk = −9.31517254235437e−6, vsigma = −1.6646749760272973e17,
  and (E3) at σ = σ_thr² gives −9.31517254235437e−6 and −1.664674976027296e17.
- Polarized total below n_thr: (n_α, n_β) = (0.6, 0.3) × 1e−15 and (0.9995, 0.9995) × 1e−15
  give zk = 0; (1.0005, 1.0005) × 1e−15 gives zk = −9.339772834852187e−6.
- Rule 3, restricted n = 3e−15: σ ∈ {0, 0.5, 1.0} × σ_thr² give identical outputs
  (zk = −1.0655123987738529e−5, vsigma = −9.771096039316866e16, v2sigma2 =
  3.735973064411676e54); 1.5 σ_thr² gives zk = −1.0656750958309303e−5. (E3) at the floor gives
  zk −1.065512398773853e−5 and vsigma −9.771096039316862e16.
- Empty channel: (n_α, n_β) = (0.01, n_β) with σ = (1e−3, 0, 0) and n_β ∈ {0, 5e−16, 1e−15}
  give identical outputs (zk = −0.27263122561356556, vrho_β = 1.0871541522429439e−16,
  vsigma_ββ = 0, v2rho2_ββ = 2.3767179181122532e−14, v2sigma2_ββ,ββ = 0). At the first density
  above the threshold, n_β = 1.0000001e−15, vrho_β = −1.2361390847885002e−5 ((E1) gives
  −1.236461734815759e−5; the difference is the weak-channel effect below).
- **zk normalization with an empty channel.** When n_β ≤ n_thr, Libxc's zk is
  e / (n_α + n_thr), not e / (n_α + n_β): at (3e−15, 0) and (3e−15, 5e−16) with
  σ_αα = 1e−30, Libxc's zk = −0.003343356082577684 for both, e/(n_α + n_thr) =
  −0.00334335608257768, while e/(n_α + n_β) = −0.004457808110103573 and −0.003820978380088777.
  At (1e−12, 0) and (0.01, 0) the same holds (relative effect n_thr/n_α: 1e−3 and 1e−13).
  vrho_α agrees with (E1) at all four points (largest relative difference 3.7e−15). The same
  was measured for `gga_x_b88` and `gga_x_optpbe_vdw`.
- σ_αβ independence: at (n_α, n_β) = (0.3, 0.1), σ_αα = 0.02, σ_ββ = 0.01 and
  σ_αβ ∈ {−1e−3, 0, 3e−4}, every output at orders 0–2 is identical; vsigma_αβ and the
  v2sigma2 entries involving σ_αβ are exactly 0. (v2rhosigma α-ββ and β-αα, zero in (E4), are
  6.4e−17 and 8.9e−19: rounding.)
- Weak channel next to a strong one, as in `gga/gga_x_b88.md`: at (0.01, 1.5e−15), σ = (1e−3,
  0, floor), Libxc's vrho_β = −1.4186881423524635e−5 and vsigma_ββ = −1.933912483765193e17
  against (E4) −1.418542196690065e−5 and −1.933110986822486e17 (relative 1.0e−4 and 4.1e−4).
  These points are excluded from agreement claims; PureXC evaluates (E4) per channel.
- v2sigma2 at very small x_σ: the same departure as `gga/gga_x_b88.md`. Restricted, ratio of
  Libxc's v2sigma2 to (E3): at n = 1, 0.625000 for x_σ ∈ {1e−17, 7e−17}, 1.2655 at 1.3e−16,
  0.9581 at 5e−16, 1.0093 at 1.3e−15, 1.0017 at 1.26e−14, 0.99970 at 1.26e−13, 1.000031 at
  1.26e−12, 1.000000 at 1e−10 and 1e−6; n = 1e−3 gives the same ratios at the same x_σ, except
  1.2859 for x_σ ≤ 7e−17 (where σ is at the floor and x_σ is set by it). vsigma at the same
  points agrees to 6.4e−16. The exact limit is ∂²e/∂σ² → 4γβ² n^{−4} (restricted;
  3.168921736389555e−4 at n = 1). The cause was not checked; the ratio 0.625 and the irregular
  values resemble the loss (E5)'s table shows for derivatives taken through √t. PureXC
  evaluates as (E5) requires; such points are excluded from the v2sigma2 agreement claim.

### Limits

- x_σ → 0: F = 1 + (β/C_x) x² + O(x⁴), F ≈ 1 + 0.22 s² in the PBE variable.
- x_σ → ∞: F grows like x / (γβ ln 2x), without bound (no Lieb–Oxford bound). Measured
  Libxc restricted zk at n = 1e−3: −0.232266086564274 (s = 10), −9.248583843111287
  (s = 1e3), −5351.2326472500745 (s = 1e6).
- As a channel empties its second derivatives diverge: Libxc v2rho2_ββ = −3.181396617143334e9,
  v2sigma2_ββ,ββ = 2.660731147247966e55 at (0.01, 1.5e−15), σ = (1e−3, 0, floor).

## 8. Known misprints and ambiguities

- [K10]'s β (β_K, in the variable s) is not Libxc's `_beta` (in the variable x): β_K = cγβ.
  Resolved by (E2).
- [K10] gives μ and μ/β_K to two digits (0.22, 1.2). They are taken as exact; Libxc's decimals
  are their 15-digit values (section 5), so no other reading is supported by the outputs.
- [K10] does not treat spin polarization; (E4) is the exact spin scaling, the same as for
  B88, and is checked against Libxc's polarized outputs (section 9).
- Rule 4 (zk = e/n with the caller's n) differs from Libxc's normalization at points with a
  channel at or below n_thr, by about n_thr/n relative. The oracle grid classes every such
  point as below threshold (`notes/zk-normalization.md`), so the difference never enters the
  Float64 1e−6 comparison. `gga/gga_x_b88.md` and `gga/gga_x_pbe.md` do not state the zk
  rule; they may cite `notes/zk-normalization.md`.
- (E5) reuses the B88 building block's evaluation of x sinh⁻¹ x as a function of x².
  `gga/gga_x_b88.md`'s text does not state that requirement (no derivative through √σ_σσ, orders
  0 to 10); that spec may add it.

## 9. Libxc oracle

- Identifier `gga_x_optb88_vdw` (number 139), Libxc 7.0.0 (Libxc_jll 7.0.0+2) through
  Libxc.jl, `n_spin = 1` and `2`.
- Name "opt-Becke 88 for vdW", kind exchange, family gga. Flags: exc, vxc, fxc, enforce_fhc,
  dim3. Supported derivatives [0, 1, 2]. Reference reported: Klimeš, Bowler, Michaelides,
  J. Phys.: Condens. Matter 22, 022201 (2010), doi:10.1088/0953-8984/22/2/022201.
- External parameters: `_beta` = 0.00336865923905927 ("beta/X_FACTOR_C is the coefficient of
  the gradient expansion"), `_gamma` = 6.98131700797731 ("gamma should be 6 to get the right
  asymptotics of Ex").
- Thresholds: dens_threshold 1.0e−15, sigma_threshold 1.0000000000000027e−20,
  zeta_threshold 2.220446049250313e−16, tau_threshold 1.0e−20 (unused). nlc_b = nlc_C = 0;
  not a hybrid.

Agreement, orders 0–2: (E1)–(E4) with the exact constants and thresholds rules 1–3 in 4096-bit
BigFloat, derivatives by BigFloat central differences at the floored inputs (relative steps
1e−300 for first and 1e−200 for second derivatives), against Libxc in Float64. Grid: n
log-spaced, 12 values from 1e−8 to 1e3. Restricted: s ∈ {0, 0.01, 0.1, 0.5, 1, 2, 5, 10}, 96
points. Polarized: ζ ∈ {0, ±0.5, ±0.95} (960 points) and ±(1 − 1e−6) (384 points), each
channel at s_σ ∈ {0, 0.1, 1, 10}, σ_αβ = ½ √(σ_αα σ_ββ). Largest relative difference:

| output | restricted | polarized, \|ζ\| ≤ 0.95 | polarized, \|ζ\| = 1 − 1e−6 |
|---|---|---|---|
| zk | 8.8e−16 | 1.4e−15 | 1.2e−15 |
| vrho | 1.1e−15 | 7.1e−15 | 3.0e−10 |
| vsigma | 2.1e−15 | 8.2e−15 | 3.0e−10 |
| v2rho2 | 8.3e−14 | 1.5e−13 | 8.3e−9 |
| v2rhosigma | 2.5e−13 | 2.4e−14 | 1.0e−9 |
| v2sigma2, s_σ > 0 | 1.9e−15 | 7.8e−15 | 3.0e−10 |
| v2sigma2, s_σ = 0 (σ at the floor) | 0.375 | 0.375 | 0.375 |

The |ζ| = 1 − 1e−6 column is the weak-channel effect; the s_σ = 0 row of v2sigma2 is the
small-x behavior (ratio 0.625). Entries zero in (E4) are at most 6.8e−15 of the row's largest
entry in Libxc; vsigma_αβ and the v2sigma2 entries involving σ_αβ are exactly 0.

Reference values (Libxc 7.0.0, Float64; last column: largest relative difference of (E1)–(E4)
in BigFloat from the Libxc values in the row, orders 0–1):

| input | zk; vrho; vsigma | rel. diff |
|---|---|---|
| n = 1.0e−6, σ = 1.0e−14 | −0.00955480996613454; −0.008805842161272866; −147521.4172589945 | 1.3e−15 |
| n = 0.01, σ = 0.001 | −0.23575367282008625; −0.18966952188701905; −0.4675076570241099 | 1.3e−15 |
| n = 1.0, σ = 0.5 | −0.7406458154163741; −0.9820464238642115; −0.004110997518215412 | 6.5e−16 |
| n = 100.0, σ = 1.0e4 | −3.428998954858264; −4.569568500443513; −9.112897628147034e−6 | 6.0e−16 |
| (n_α, n_β) = (0.3, 0.1), (σ_αα, σ_αβ, σ_ββ) = (0.02, 0.005, 0.01) | −0.5776864474891097; −0.8291209159257079, −0.5679164572201235; −0.01642596457498088, 0.0, −0.06358000189255553 | 6.2e−16 |
| (1.0, 0.001), (0.5, 1e−4, 1e−6) | −0.931373257572829; −1.2385246932173712, −0.11223660172752833; −0.0032983021141852254, 0.0, −14.315675946190655 | 1.2e−13 |

The 1.2e−13 of the last row is in the weak β channel (n_β/n = 1e−3), as in
`gga/gga_x_b88.md`.
