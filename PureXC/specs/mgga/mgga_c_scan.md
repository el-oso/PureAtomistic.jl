# mgga_c_scan: SCAN correlation (Sun, Ruzsinszky, Perdew)

## 1. Identifier

- Libxc identifier `mgga_c_scan`, number 267 (Libxc name "SCAN correlation of Sun,
  Ruzsinszky, and Perdew").
- Family meta-GGA (τ-dependent; the Laplacian is not used), kind correlation.
- Spin cases: spin-restricted (inputs n, σ, τ) and spin-polarized (inputs n_α, n_β, σ_αα,
  σ_αβ, σ_ββ, τ_α, τ_β).

## 2. References

- [SCAN] J. Sun, A. Ruzsinszky, J. P. Perdew, Phys. Rev. Lett. 115, 036402 (2015),
  doi:10.1103/PhysRevLett.115.036402, read as the author manuscript arXiv:1504.03028v3
  (23 June 2015, the current arXiv version). `mgga/mgga_x_scan.md` cites v1 (12 April 2015)
  of the same file; v1's supplement prints a different G_c(ζ) (section 8).
- [SCAN-SM] Its Supplementary Material (in the same arXiv file, pages 25–28 of v3): the text
  before (S1) (ζ, r_s, s, α, τ_W, τ_unif, d_s), Eqs. (S1)–(S16), the constants after (S9)
  and the constants after (S16). Equation numbers are v3's; a comparison with the journal's
  printed supplement is **not checked**.
- [r2SCAN] J. W. Furness, A. D. Kaplan, J. Ning, J. P. Perdew, J. Sun, J. Phys. Chem. Lett.
  11, 8208 (2020), read as arXiv:2008.03374v2; its Supplementary Information Eqs. (S35)–(S50)
  restate SCAN's ε_c⁰, with G_c(ζ) in (S37) as in [SCAN-SM] (S11). A secondary source here
  (it gives γ in closed form, section 5). The journal DOI (10.1021/acs.jpclett.0c02405) is
  **not checked**.
- [PBE], [PW92] as in `gga/gga_c_pbe.md` and `lda/lda_c_pw_mod.md`.

## 3. Variables and units

Hartree atomic units. τ follows Libxc's convention, with the factor 1/2, exactly as in
`mgga/mgga_x_scan.md` section 3 (checked there against Libxc outputs).

| symbol | meaning | unit |
|---|---|---|
| n_α, n_β, n = n_α + n_β | spin and total densities | bohr⁻³ |
| σ_αα, σ_αβ, σ_ββ; σ_tot = σ_αα + 2σ_αβ + σ_ββ | contracted gradients; restricted input σ = σ_tot | bohr⁻⁸ |
| τ_α, τ_β; τ = τ_α + τ_β | kinetic energy densities, τ_σ = ½ Σ_i \|∇ψ_{iσ}\|²; restricted input τ | hartree bohr⁻³ |
| r_s = (3/(4π n))^{1/3} | Seitz radius | bohr |
| ζ = (n_α − n_β)/n; u₊ = 1 + ζ = 2n_α/n, u₋ = 1 − ζ = 2n_β/n | spin polarization and its accurate complements | — |
| φ = (u₊^{2/3} + u₋^{2/3})/2 | [SCAN-SM] after (S9) | — |
| d_x = (u₊^{4/3} + u₋^{4/3})/2 | [SCAN-SM] (S12) | — |
| d_s = (u₊^{5/3} + u₋^{5/3})/2 | [SCAN-SM] text before (S1) | — |
| s² = σ_tot / (4 (3π²)^{2/3} n^{8/3}) | squared reduced gradient of the total density | — |
| t² = (3π²/16)^{2/3} s² / (φ² r_s) | [SCAN-SM] after (S6); identical to PBE's t² = π σ_tot/(16 φ² k_F n²) | — |
| α = (τ − σ_tot/(8n)) / (τ_unif d_s), τ_unif = (3/10)(3π²)^{2/3} n^{5/3} | iso-orbital indicator of the total density, [SCAN-SM] text before (S1) | — |
| ε_c | correlation energy per electron | hartree |
| e = n ε_c | correlation energy per volume | hartree bohr⁻³ |

Accurate forms of the spin variables (accuracy rule): u₊ and u₋ are formed as 2n_α/n and
2n_β/n, never as 1 ± ζ from a rounded ζ. τ_unif d_s = (3/10)(6π²)^{2/3}(n_α^{5/3} + n_β^{5/3}),
which needs no ζ at all.

Output layout as in `mgga/mgga_x_scan.md`. The energy depends on the gradients only through
σ_tot and on τ_α, τ_β only through τ, so vsigma_αα = vsigma_ββ = vsigma_αβ/2 and
vtau_α = vtau_β exactly (and correspondingly for second derivatives).

## 4. Equations

(E1) [SCAN-SM] (S2), (S3):

    E_c = ∫ d³r n ε_c,    ε_c = ε_c¹ + f_c(α) (ε_c⁰ − ε_c¹)

(E2) Switching function, [SCAN-SM] (S4), the same form as exchange with its own constants:

    f_c(α) = exp[−c₁c α/(1 − α)] θ(1 − α) − d_c exp[c₂c/(1 − α)] θ(α − 1)

written as in `mgga/mgga_x_scan.md` (E5): f_c = exp(−q), q = c₁c α/(1 − α) for α < 1;
f_c = −d_c exp(−q), q = c₂c/(α − 1) for α > 1; f_c(1) = 0. For α < 0 (reachable only through
rounding after section 7, rules 5–6) the left branch applies and f_c > 1.

(E3) α ≈ 1 part, a PBE form with modified β and g, [SCAN-SM] (S5)–(S9):

    ε_c¹ = ε_c^{LSDA1} + H₁
    H₁ = γ φ³ ln[1 + w₁ (1 − g(A t²))]
    w₁ = exp[−ε_c^{LSDA1}/(γ φ³)] − 1
    A = β(r_s)/(γ w₁)
    g(A t²) = (1 + 4 A t²)^{−1/4}
    β(r_s) = β₀ (1 + 0.1 r_s)/(1 + 0.1778 r_s)

ε_c^{LSDA1}(r_s, ζ) is PW92 **with the constants of `lda/lda_c_pw_mod.md`** (section 5, 8).

(E4) α = 0 part, [SCAN-SM] (S10)–(S16), with the coefficient G that Libxc uses in place of
the printed 2.3631 (section 8):

    ε_c⁰ = (ε_c^{LDA0} + H₀) G_c(ζ)
    ε_c^{LDA0} = −b₁c / (1 + b₂c r_s^{1/2} + b₃c r_s)
    H₀ = b₁c ln[1 + w₀ (1 − g_∞(s))]
    w₀ = exp[−ε_c^{LDA0}/b₁c] − 1
    g_∞(s) = (1 + 4 χ_∞ s²)^{−1/4}
    G_c(ζ) = [1 − G (d_x(ζ) − 1)] (1 − ζ¹²),    G = 2.363

g_∞ uses χ_∞ at ζ = 0 for every ζ ([SCAN-SM] (S14) writes g_∞(ζ = 0, s)). The paper's
(S16) definition is χ_∞(ζ) = (3π²/16)^{2/3} β(r_s → ∞) φ/[c_x(ζ) − f₀] with
c_x(ζ) = −(3/(4π))(9π/4)^{1/3} d_x(ζ), f₀ = −0.9; at ζ = 0 it is the constant of section 5.

(E5) Spin-restricted case: ζ = 0, u₊ = u₋ = 1, φ = d_x = d_s = G_c = 1, σ_tot = σ.

Accurate forms (accuracy rule), each algebraically equal to the line above:

- w₁ = expm1(−ε_c^{LSDA1}/(γφ³)) and w₀ = expm1(−ε_c^{LDA0}/b₁c);
- 1 − g = −expm1(−¼ log1p(4 A t²)) and 1 − g_∞ = −expm1(−¼ log1p(4 χ_∞ s²)), which have no
  cancellation at small t and s;
- H₁ = γφ³ log1p(w₁ (1 − g)) and H₀ = b₁c log1p(w₀ (1 − g_∞));
- 1 − ζ¹² = u₋ u₊ (1 + ζ²)(1 + ζ⁴ + ζ⁸), with u± = 2n_σ/n;
- α from the channel form of τ_unif d_s (section 3), which has no u± factor and is not
  subject to section 7, rule 7;
- in ε_c^{LSDA1}, each of the three PW92 fitting functions of `lda/lda_c_pw.md` (E1) is
  formed as G = −2A (1 + α₁ r_s) log1p(1/(2A Q)), Q = β₁ r_s^{1/2} + β₂ r_s + β₃ r_s^{3/2} +
  β₄ r_s², which equals the paper's −2A (1 + α₁ r_s) ln[1 + 1/(2A Q)]. At low density the
  argument 1/(2A Q) is small (8.4e-9 for the paramagnetic set at n = 1e-15) and ln(1 + x)
  evaluated after rounding 1 + x loses about ε/x relative (section 7, Libxc behavior).

One cancellation is intrinsic to the formula and is not removable by rewriting: at large t,
H₁ → −ε_c^{LSDA1} and ε_c¹ → 0, as in `gga/gga_c_pbe.md` section 7.

Properties ([SCAN], [SCAN-SM]): ε_c ≤ 0; G_c(±1) = 0, so ε_c = 0 for a fully polarized
one-orbital density (α = 0, ζ = ±1); ε_c¹ → PBE's second-order gradient expansion for slowly
varying densities; at the uniform gas (s = 0, α = 1) ε_c = ε_c^{LSDA1}.

## 5. Constants

| constant | value | source | status |
|---|---|---|---|
| c₁c | 0.64 | [SCAN-SM] after (S16) | paper |
| c₂c | 1.5 | [SCAN-SM] after (S16) | paper |
| d_c | 0.7 | [SCAN-SM] after (S16) | paper |
| b₁c | 0.0285764 | [SCAN-SM] after (S16) | paper |
| b₂c | 0.0889 | [SCAN-SM] after (S16) | paper |
| b₃c | 0.125541 | [SCAN-SM] after (S16) | paper |
| β₀ | 0.06672455060314922 | [SCAN-SM] after (S9) prints 0.066725; the full value is that of `gga/gga_c_pbe.md` | checked against Libxc |
| β(r_s) coefficients | 0.1, 0.1778 | [SCAN-SM] after (S9) | paper |
| γ | (1 − ln 2)/π² = 0.031090690869654895… | [SCAN-SM] after (S9) prints 0.031091; [r2SCAN] text gives (1 − ln 2)/π²; value as in `gga/gga_c_pbe.md` | checked against Libxc |
| χ_∞ | 0.12802585262625815 | [SCAN-SM] after (S16) prints 0.128026 | checked against Libxc |
| G | 2.363 | form: [SCAN-SM] (S11) (paper), coefficient printed there and in [r2SCAN] (S37) as 2.3631; value 2.363 | checked against Libxc |
| f₀ | −0.9 | [SCAN-SM] after (S16) | paper |
| PW92 constants | as in `lda/lda_c_pw_mod.md` | | checked against Libxc (A), paper (rest), per that spec |

On χ_∞: the (S16) formula at ζ = 0 with β(r_s → ∞) = 0.066725 × 0.1/0.1778 (the **rounded**
β of the paper, not β₀) gives 0.128025852626258169… in 256-bit BigFloat (Float64:
0.12802585262625818); [r2SCAN] (S50) prints the same formula, ≈ 0.128025. With β₀ instead it
gives 0.12802499036451237. Libxc's value 0.12802585262625815 is the rounded-β one (it differs
from the BigFloat value by 1.3e-16 relative). PureXC uses χ_∞ = 0.12802585262625815 as a constant.

Measured effect of the printed constants (relative difference from Libxc 7.0.0, restricted
grid of section 9 unless stated): β₀ = 0.066725 gives 3.2e-6 (zk), 1.5e-5 (first
derivatives), up to 6.4e-4 (second); γ = 0.031091 gives 4.4e-6, 1.7e-5, 7.0e-5; χ_∞ = 0.128026
gives 3.2e-7, 2.2e-6, 2.7e-5; `lda_c_pw` (paper PW92) instead of `lda_c_pw_mod` gives 1.3e-5,
1.5e-4, 5.6e-4; G = 2.3631 (polarized grid) gives 1.1e-5, 7.0e-4, 2.8e-3; the G_c of
arXiv v1 (section 8) (polarized grid) gives 9.0e-2 (zk) and order-1 differences in the
derivatives.

## 6. Building blocks

- `lda/lda_c_pw_mod.md`: ε_c^{LSDA1}(r_s, ζ), with its f(ζ) formed from u± as in that spec
  and its fitting functions G in the log1p form of section 4.
- `gga/gga_c_pbe.md`: γ, φ, t², the structure of H₁ (with β and g replaced as in (E3)),
  and the threshold rules 2, 4 and 5 that this spec reuses.
- `mgga/mgga_x_scan.md`: the τ convention, the output layout, the switching-function form
  and its PureXC rule near α = 1, and the τ and Fermi-hole-curvature rules.
- `mgga/mgga_c_tpss.md`: rule 5, the rescaling of σ_αβ after the Fermi-hole cap, used as rule 6
  here.

## 7. Domain, thresholds and limits

Domain: as `mgga/mgga_x_scan.md` (n, σ, τ ≥ 0, finite; σ_αβ within the Cauchy–Schwarz
rounding bound; otherwise a caller error that throws). τ < τ_W is handled by rule 5.

### PureXC rule

Parameters, defaults as Libxc 7.0.0 reports them for this functional: density threshold
n_thr = 1e-15 (not PBE correlation's 1e-12); σ threshold σ_thr = 1.0000000000000027e-20;
τ threshold τ_thr = 1e-20; spin-polarization threshold ε_ζ = 2.220446049250313e-16. Applied in
this order (rules 1–5 checked against Libxc, rule 6 a PureXC rule, see below):

1. If the total density n < n_thr (strict), the energy and every derivative are zero. No
   per-channel cutoff: restricted input is cut off at n < n_thr.
2. Otherwise, in the polarized case each channel density is raised to max(n_σ, n_thr), and
   every quantity of section 3 (r_s, u±, ζ, φ, d_x, d_s, s², t², τ_W = σ_tot/(8n), τ_unif
   and α) is formed from the raised channels, with n = n_r, the sum of the raised channels.
   Every derivative is that of n_r ε_c at the raised densities; only the energy output
   e = n ε_c uses the caller's n (as `gga/gga_c_pbe.md` rule 2).
3. σ_σσ (restricted: σ) is raised to max(σ_σσ, σ_thr²) = max(σ_σσ, 1.0000000000000052e-40).
4. τ_σ (restricted: τ) is raised to max(τ_σ, τ_thr), the threshold itself, not its square.
5. Fermi-hole-curvature cap per channel: σ_σσ is lowered to min(σ_σσ, 8 n_σ τ_σ) with the
   raised n_σ and τ_σ (restricted: σ to min(σ, 8 n τ)). It is σ that is lowered; τ is not
   raised. Derivatives are those at the modified inputs (`mgga/mgga_x_scan.md` rule 5).
6. σ_αβ after the cap (polarized): if rule 5 lowered σ_αα or σ_ββ, σ_αβ is multiplied by
   √(σ'_αα/σ_αα) · √(σ'_ββ/σ_ββ), with σ_σσ the values after rule 3 and σ'_σσ those after
   rule 5. Each ∇n_σ is shortened with its direction kept, so σ_αβ² ≤ σ_αα σ_ββ still holds
   (the same rule as `mgga/mgga_c_tpss.md` rule 5). **PureXC rule, not Libxc's**: Libxc keeps
   σ_αβ and only clamps it to ±(σ'_αα + σ'_ββ)/2 (below); the design document's rule "Libxc's
   clamp of σαβ is not copied" applies. Points where the cap acts with σ_αβ ≠ 0 are therefore
   known differences from Libxc, checked against BigFloat (open item, section 8). After rules
   5–6, each channel has τ_σ ≥ τ_W,σ and σ_αβ² ≤ σ_αα σ_ββ, so τ_W of the total density is
   at most τ (von Weizsäcker convexity) and α ≥ 0 up to rounding. Every derivative is the
   partial derivative of n_r ε_c at the inputs after rules 2–6, as in rule 5: neither the
   cap nor this factor is differentiated.
7. Spin factors (as `gga/gga_c_pbe.md` rule 4): u₊ = 2n_α/n_r and u₋ = 2n_β/n_r from the
   raised channels; a factor u±^p with u± < ε_ζ (strict) is replaced by ε_ζ^p in φ, in d_x
   (including d_x inside G_c), in f(ζ) of `lda_c_pw_mod`, and in the factor u₋u₊ of
   1 − ζ¹² = u₋u₊(1 + ζ²)(1 + ζ⁴ + ζ⁸) (p = 1), and nowhere else. ζ in the polynomial factors
   (1 + ζ²)(1 + ζ⁴ + ζ⁸) and in `lda_c_pw_mod`'s ζ⁴ is formed from the unreplaced u±. d_s
   keeps the channel form of section 3 (no u± to replace); the alternative, d_s with u₋
   replaced, differs by at most ε_ζ^{5/3}/2 = 4.1e-27 in d_s; measured in 512-bit BigFloat
   at the fully polarized points of the table below (s = 0.3, α_α = 0.5) with n_α ∈ {10, 100,
   1000}: ≤ 3.7e-27 relative in zk and 2.6e-12 in vrho_β, below the 1e-6 floor. The BigFloat oracle uses exactly this
   rule. With n_thr = 1e-15 a raised channel gives u = 2e-15/n_r, below ε_ζ only for
   n_r > 9.007. Libxc's outputs show a ζ threshold of this kind: at the fully polarized point
   n_α = 100 of the table below, (E1)–(E5) with this rule agree with Libxc to 6.0e-16 (zk) and
   5.7e-3 (vrho_β), without it to 1.4e-11 and 1.0e4 (checked against Libxc outputs; the exact
   form of Libxc's threshold is **not checked**).
8. In the polarized case σ_tot = σ_αα + 2σ_αβ + σ_ββ is raised to σ_thr² (as
   `gga/gga_c_pbe.md` rule 5; a PureXC rule, not checked against Libxc).
9. Switching function near α = 1: `mgga/mgga_x_scan.md` rule 6 with c₁c, c₂c: f_c and all its
   derivatives are zero for q > 200, that is 200/200.64 = 0.9968102073365231 < α <
   1 + 1.5/200 = 1.0075, and at α = 1. Measured in 512-bit BigFloat: at q = 200 every
   derivative of f_c of orders 0 to 4 is below 8.4e-40 (left) and 1.1e-43 (right).

Float32. Thresholds as `mgga/mgga_x_tpss.md` section 7, "Float32", and ε_ζ = eps(Float32) =
1.1920929f-7, so rule 7 replaces the factor of a raised empty channel for
n_r > 2 n_thr/eps(Float32) = 1.6777e-8 (Float64: 9.007); Float32 results are compared with the
BigFloat evaluation under the Float32 thresholds. Exponentials: w₁ = expm1(−ε_c^{LSDA1}/(γφ³))
has an argument of 12.4 (ζ = 0) and 12.5 (ζ = 1) at n = 2^45 and 25.0 and 25.2 at n = 1e30
(BigFloat); for any ζ it is at most 2|ε_c(r_s, 0)|/γ = 24.7 and 50.0 there, using φ³ ≥ ½ and
assuming |ε_c(r_s, ζ)| ≤ |ε_c(r_s, 0)| (**not checked** for every ζ), and w₀ = expm1(−ε_c^{LDA0}/b₁c) one in (0, 1]; both lie inside every exponential's
domain. f_c follows `mgga/mgga_x_scan.md` section 7, "Float32": in a Float32 evaluation the
cutoff of rule 9 is q > 85, so f_c = 0 exactly for 0.9925269 < α < 1.0176471. Discarded at
q = 85 (512-bit BigFloat, larger branch): |f_c^{(k)}| ≤ 1.6e-29 for k ≤ 2, ≤ 1.9e-13 for k ≤ 4;
the implementer measures `_float32_max_order` at orders 0 to 4, and a Float32 call above it is
evaluated in Float64 (where q > 200 applies). Measured (`test/scans/point_float32_order.jl`, mode
`scan_c`, 1500 restricted and 1500 polarized grid points): in pure Float32 the energy exceeds its
per-entry bound at order 0 on 2 points (at most 1.40 times), and the order 1 entries on 9 points
(vtau up to 27.3 times at n = 5e-10), so `_float32_max_order` = −1: every Float32 order is
evaluated in Float64.
A relative error δ of α changes f_c by at most 1.14 δ (left branch, q ≈ 1.7) and 0.47 δ (right
branch, d_c q(q + c₂c) e^{−q}/c₂c). Output range, measured as for `mgga/mgga_x_scan.md`
(1024-bit BigFloat, restricted): orders 0 and 1 inside Float32's range (largest |first
derivative| 9.5e16, vsigma at n = 1e-15 with σ and τ at their floors); order 2 exceeds
floatmax(Float32) in exact arithmetic only at low density: v2sigma2 up to 1.53e39 at n = 3e-11
and 1.21e37 at n = 1e-10 (above floatmax for n ≲ 4e-11 on that grid). Such points are values
whose exact result exceeds floatmax(Float32). Whether an intermediate overflows where the exact
outputs are in range is **not checked**; the implementer measures it.

### Libxc behavior (information; checked against Libxc 7.0.0 outputs)

The values quoted for rules 1–3 below are Libxc's; at those densities they differ from the
formula (next item), so checks at these points compare against a BigFloat evaluation of
(E1)–(E5), or against Libxc with a tolerance of 2e-8. The fully polarized rule-2 points
(n_β ≤ n_thr with n_α = 0.01) are compared against BigFloat only (item on α_σ ≈ 0).

- Low density: Libxc's PW92 part loses accuracy as n decreases, independent of s and α.
  `lda_c_pw_mod` alone (unpolarized) differs in zk from (E1) of `lda/lda_c_pw.md` in 600-bit
  BigFloat by 6.9e-9 relative at n = 1e-15, 2.5e-9 at 3e-15, 2.0e-10 at 1e-14, 1.1e-10 at
  1e-12, 5.3e-12 at 1e-10, 4.8e-14 at 1e-8 and 5.5e-15 at 1e-6. The Float64 evaluation of
  ln(1 + x) with x = 1/(2A Q) reproduces these differences (to two digits for n ≤ 1e-8, to
  4% at 1e-6), and the
  log1p form of section 4 gives ≤ 1.9e-16 at the same points. Inherited by this functional
  (restricted, σ = 0, τ = τ_unif, against (E1)–(E5) with derivatives by central differences
  in 600-bit BigFloat): n = 1e-15: 8.9e-9 (zk), 4.4e-9 (vrho), 1.5e-8 (vtau); n = 3e-15:
  3.2e-9, 1.6e-9, 5.3e-9; n = 1e-14: 2.6e-10, 1.3e-10, 4.3e-10; n = 1e-12: 1.1e-10 (zk),
  5.7e-11 (vrho); n = 1e-10: ≤ 5.3e-12; n = 1e-6: ≤ 5.7e-15. At the rule-1 point
  n = 1.0e-15 the formula gives zk = −9.130583682731937e-6; at the rule-2 point with both
  channels 0.5005e-15 the differences are 3.6e-9 (zk) and 6.0e-9 (vtau); at the rule-3 point
  n = 3e-15 they are 3.2e-9 (zk) and 5.3e-9 (vtau). The grid of section 9 starts at
  n = 1e-6 and does not show this.
- Rule 1: unpolarized, σ = 0, τ = τ_unif: n = 0.999e-15 gives zk = 0; n = 1.0e-15 gives
  zk = −9.130583763940806e-6; n = 1.999e-15 and 2.001e-15 give non-zero values.
- Rule 2: polarized σ = (1e-3, 0, 0), τ = (0.01, 0): (n_α, n_β) = (0.01, 0), (0.01, 5e-16),
  (0.01, 1e-15) give identical outputs (zk = −1.4148404670066839e-14,
  vrho_β = −0.1415136948169571; these Libxc values are themselves inaccurate, see the item on
  α_σ ≈ 0 below: the formula gives zk = −1.4151393375949401e-14);
  (n_α, n_β) = (0.5005e-15, 0.5005e-15) and
  (0.9995e-15, 0.9995e-15) give identical outputs (zk = −1.1508277384496757e-5), while
  (0.4e-15, 0.4e-15) gives zero.
- Rule 3: unpolarized n = 3e-15: σ ∈ {0, 1e-40} identical (zk = −1.3168429636186416e-5,
  vsigma = 7.373578988896136e16); 1.5e-40 differs.
- Rule 4: unpolarized n = 1e-6, σ = 0: τ ∈ {0, 5e-21, 1e-20} identical
  (zk = −0.0030118023476942194, vtau = −3.9226522118916347); 1.5e-20 differs.
- Rule 5: unpolarized n = 1, σ = 0.5, τ ∈ {0.03, 0.0625}: identical to σ = 8nτ
  (zk = −0.024862730359266276 and −0.024828472453431692). Polarized (0.3, 0.1),
  σ = (0.02, 0.005, 0.01), τ = (0.005, 0.02): identical to σ_αα = 0.012 with σ_αβ = 0.005
  kept (zk = −0.021283431193496363); its derivatives at orders 1–2 are the partials of
  (E1)–(E5) at σ = (0.012, 0.005, 0.01) to ≤ 1.1e-15. PureXC's rule 6 uses
  σ_αβ = 0.005 √0.6 = 0.0038729833462074173 there: zk = −0.02131100860136557,
  vrho = (−0.014909161548195663, −0.04252801890925955), vsigma = (0.004905035754758587,
  0.009810071509517173, 0.004905035754758587), vtau = −0.013550944719294038 (both), in 512-bit
  BigFloat; differences from Libxc 1.3e-3 (zk), up to 4.6e-3 (first derivatives). A known
  difference (rule 6).
- σ_αβ after the cap, Libxc's clamp (not PureXC's rule): (0.3, 0.1), σ = (0.02, 0.014, 0.01),
  τ = (0.005, 0.02) (valid input: 0.014 ≤ √(0.02·0.01) = 0.01414). Libxc lowers σ_αα to 0.012
  and then uses σ_αβ = 0.011 = (0.012 + 0.01)/2: zk = −0.021138701501815425,
  vrho = (−0.015228417170436638, −0.04258483929805957), vsigma = (0.004766602411030167,
  0.009533204822060335, 0.004766602411030167), vtau = (−0.013280994455716516,
  −0.013280994455716514). Every first derivative, and v2rho2, v2sigma2 and v2tau2, equal the
  partial derivatives of n ε_c from (E1)–(E5) at σ = (0.012, 0.011, 0.01) to ≤ 1.6e-15: Libxc
  does not differentiate the cap or the clamp. PureXC's rule 6 uses σ_αβ = 0.014 √0.6 =
  0.010844353369380768: zk = −0.021142412181497823, vrho = (−0.015221669771009876,
  −0.04258373929106623), vsigma = (0.004769562546038376, 0.009539125092076751,
  0.004769562546038376), vtau = −0.013286800876034803 (both), in 512-bit BigFloat;
  differences from Libxc 1.8e-4 (zk), up to 6.2e-4 (first derivatives).
- Libxc's clamp can make α < 0, and Libxc then uses the left branch of (E2) with f_c > 1:
  (n_α, n_β) = (1, 1e-3), σ = (1, 0.999, 1), τ = (1e-3, 1e-4) (valid input) becomes
  σ = (0.008, 0.0040004, 8e-7), α = −1.97e-4, f_c = 1.000126; Libxc zk =
  −0.0002251998222377108, which (E1)–(E5) at those inputs reproduce to 3.4e-14 (first
  derivatives ≤ 2.7e-13, second ≤ 1.0e-11). (0.5, 1e-2), σ = (0.1, 0.09, 0.1),
  τ = (2e-3, 1e-4): σ = (0.008, 0.004004, 8e-6), α = −1.27e-3, Libxc zk =
  −0.004118039594983726, agreement 2.1e-15 (first derivatives ≤ 2.4e-14). Under PureXC's
  rule 6 these points have α = 1.8e-5 (both) and zk = −0.0002303513987584479 and
  −0.004147097684989331 (BigFloat), differences from Libxc 2.3e-2 and 7.1e-3 (vrho_α up to
  0.38); known differences, checked against BigFloat only. PureXC reaches α < 0 only by
  rounding.
- Libxc's switching function has the cutoff of `mgga/mgga_x_scan.md`, with c₁c, c₂c, d_c:
  α_L = 0.9825535370424728, α_R = 1.0420321379212383. Discarded derivatives at α_L and α_R
  (512-bit BigFloat): order 2: 9.3e-10 and −1.5e-10; order 4: 3.0e-3 and −8.0e-5. Measured difference between rule 9 and Libxc
  at orders 0–2 (restricted, n ∈ {1e-6, 1e-2, 1, 1e3}, s ∈ {0.01, 0.3, 1, 3}, 57 values of α in
  [0.975, 1.045]): ≤ 7.3e-15 (zk), 2.6e-12 (first derivatives), 2.3e-8 (second derivatives,
  v2sigma2 at n = 1e-6, s = 3, α = 0.98375). In the band, f_c = 0 in Libxc makes its vtau
  exactly 0, where the exact value is of order exp(−q) times (ε_c⁰ − ε_c¹); a per-entry
  relative comparison of vtau there needs a floor.
- Libxc forms the spin factors from a rounded ζ and the per-channel τ, and loses accuracy as
  a channel empties. Its vtau_β then differs from vtau_α, which are equal in the formula.
  Measured against (E1)–(E5) in BigFloat (n_α = 1, σ_αα = 0.1, σ_ββ = 1e-3 n_β^{8/3},
  σ_αβ = ½√(σ_αα σ_ββ), α_σ = 0.7 per channel): n_β/n_α = 1e-12 gives relative differences
  1.4e-5 (vrho_β), 5.6e-5 (vtau_β), 1.1e-4 (v2tau2_ββ); 1e-10: ≤ 2.8e-7; 1e-8: ≤ 5.4e-9;
  1e-4: ≤ 5.6e-13; zk and the α-channel derivatives stay ≤ 1e-14.
- Fully polarized input (n_β = 0, raised to n_thr; σ_ββ raised to σ_thr²; τ_β raised to
  τ_thr; s = 0.3 and α_α = 0.5 in the α channel), Libxc against (E1)–(E5) with rules 2–9
  (rule 7 included) at the raised point in 512-bit BigFloat, derivatives by central
  differences:

  | n_α | zk | α-channel first derivatives | vrho_β | vtau_β | v2rho2_ββ |
  |---|---|---|---|---|---|
  | 1e-10 | 3.3e-12 | 7.2e-12 | 2.5e-11 | 1.2e-11 | 2.7e-9 |
  | 1e-6 | 1.8e-14 | 5.0e-14 | 2.0e-7 | 2.3e-7 | 1.8e-7 |
  | 1e-5 | 5.1e-15 | 2.9e-14 | 3.1e-7 | 1.1e-6 | 8.5e-7 |
  | 1e-3 | 4.0e-14 | 2.2e-13 | 3.1e-5 | 1.5e-4 | 1.2e-4 |
  | 1e-1 | 2.1e-13 | 8.8e-13 | 1.6e-3 | 7.9e-3 | 6.3e-3 |
  | 1 | 8.2e-13 | 4.8e-12 | 1.8e-2 | 8.5e-2 | 7.4e-2 |
  | 10 | 5.6e-12 | 7.1e-11 | 1.00 (rule 7) | 7.4e-1 | 1.00 (rule 7) |
  | 100 | 6.0e-16 | 1.8e-14 | 5.7e-3 | Libxc 0 | Libxc NaN |

  Rule 7 acts in the rows n_α = 10 and 100 (u₋ = 2.0e-16 and 2.0e-17 < ε_ζ); in the rows
  n_α ≤ 1 it does not, and the reference is the same with or without it. At n_α = 10 PureXC
  replaces u₋ while Libxc's outputs follow the unreplaced factor: PureXC's vrho_β =
  −0.17866137457598766 and v2rho2_ββ = 498.2721966742087 against Libxc's 664.6199707520647
  and −9.981833857219659e16. The two sides of the switch differ, as in `lda/lda_c_pw.md`
  rule 3: a known difference, checked against BigFloat only. At n_α = 100 PureXC's
  vrho_β = −0.21665088108209052 (Libxc −0.34578235078783787), vtau_β =
  −0.00045205901686415795 (Libxc 0) and v2rho2_ββ = 114.4587522913394 (Libxc NaN). These vrho_β
  and v2rho2_ββ values follow from (E1)–(E4) with rule 7; the test checks PureXC's values against
  central differences of an independent BigFloat transcription of (E1)–(E4) with rule 7 (512-bit,
  step 1e-50 at n_β = 1e-15).

  At n_α = 0.01 Libxc gives vtau = (−0.08936912891953563, −0.08925010936723374) where the
  formula gives −0.08936912891952238 for both. So for this functional the derivatives with
  respect to an empty or nearly empty channel are known differences from about n_β/n < 1e-10
  (and at every fully polarized point with n ≳ 1e-5); they are checked against BigFloat, not
  against Libxc. On the construction of the table (α_α = 0.5), zk and the derivatives with
  respect to the occupied channel agree with Libxc to ≤ 7.1e-11. That bound does not hold
  where ε_c is dominated by ε_c⁰ (next item).
- Fully polarized with α_σ ≈ 0: where f_c ≈ 1, ε_c ≈ ε_c⁰, which is proportional to
  1 − ζ¹² ≈ 12 u₋, and Libxc's zk itself loses accuracy, roughly as ε/(1 − |ζ|) relative,
  consistent in magnitude with 1 − ζ formed from a rounded ζ (the exact form Libxc uses is
  **not checked**). At the rule-2 point (n_α, n_β) = (0.01, 0), σ = (1e-3, 0, 0),
  τ = (0.01, 0), the cap of rule 5 gives α_α = 0 (and n_β is raised to n_thr, τ_β to τ_thr),
  so f_c = 1: Libxc gives zk = −1.4148404670066839e-14 where (E1)–(E5) give
  −1.4151393375949401e-14 (2.1e-4 relative); vrho_β differs by 2.3e-9 and vtau_β by 1.3e-3
  (Libxc −0.023894596100606715, formula −0.023926460757700514 = vtau_α); the α-channel
  derivatives agree to 1.1e-13. At (0.01, 1.1e-15), same σ and τ: 2.8e-4 (zk), 7.5e-10
  (vrho_β), 4.9e-4 (vtau_β). Such points are checked against BigFloat, not against Libxc.

### Limits

- Uniform gas (s = 0, α = 1): ε_c = ε_c^{LSDA1} (`lda_c_pw_mod`).
- t → 0: H₁ → β φ³ t² (as PBE with β(r_s)); s → 0: H₀ → 0. ∂e/∂σ is finite at σ = 0 and
  Libxc reports it at the σ floor.
- t → ∞: H₁ → −ε_c^{LSDA1}, ε_c¹ → 0 (cancellation, as `gga/gga_c_pbe.md`); s → ∞: H₀ →
  −ε_c^{LDA0}, ε_c⁰ → 0.
- High density (r_s → 0): ε_c^{LDA0} → −b₁c, w₀ → e − 1.
- α = 0 (after rule 5): ε_c = ε_c⁰; with ζ = ±1 it is 0.
- α → ∞: f_c → −d_c, ε_c → (1 + d_c) ε_c¹ − d_c ε_c⁰.
- φ, d_x, d_s have infinite ζ-derivatives at ζ = ±1, so derivatives with respect to an
  emptying channel grow (vrho_β = −0.1415 at the raised fully polarized point above, and
  v2rho2_ββ ≈ −4.08e15 at n_α = 0.01).
- Conditioning of α as in `mgga/mgga_x_scan.md` section 7.

## 8. Known misprints and ambiguities

- G_c(ζ) coefficient: [SCAN-SM] (S11) (v3) and [r2SCAN] (S37) print
  G_c = {1 − 2.3631[d_x(ζ) − 1]}(1 − ζ¹²). Libxc 7.0.0's polarized outputs match the same form
  with 2.363 to 6.2e-15 (zk) and 2.4e-12 (second derivatives) on the polarized grid of
  section 9, and differ from 2.3631 by 1.1e-5 (zk). Resolved: PureXC uses G = 2.363 (checked
  against Libxc). Where 2.363 comes from is **not checked**.
- arXiv v1 of [SCAN] (12 April 2015) printed a different (S11),
  g_c(ζ) = [2^{1/3} − d_x(ζ)]/(2^{1/3} − 1), with no (1 − ζ¹²) factor; v3 replaces it. It
  differs from Libxc by 9.0e-2 (zk) and is not used. Historical note only: an implementer
  reading v1 meets this form.
- β: [SCAN-SM] prints 0.066725; Libxc uses β₀ = 0.06672455060314922 in β(r_s) but the
  rounded 0.066725 inside χ_∞ (section 5). Resolved by Libxc's outputs.
- γ: printed 0.031091; Libxc uses (1 − ln 2)/π² ([r2SCAN] gives this form).
- ε_c^{LSDA1}: [SCAN-SM] says "PW92 LSDA" without constants; Libxc uses `lda_c_pw_mod`
  (section 5: `lda_c_pw` differs by 1.3e-5).
- [SCAN-SM] (S14) uses g_∞ at ζ = 0 although (S16) defines χ_∞(ζ); Libxc's outputs agree with
  the ζ = 0 constant for every ζ (polarized grid of section 9).
- σ_αβ after the Fermi-hole cap (rule 6) is not part of the paper. PureXC shortens each
  capped ∇n_σ with its direction kept, as `mgga/mgga_c_tpss.md` rule 5 does, and does not
  copy Libxc's clamp to ±(σ'_αα + σ'_ββ)/2, in line with the design document ("Libxc's clamp
  of σαβ is not copied"). Libxc's clamp is the only source of α < 0 from valid input
  (section 7). The choice is observable: wherever the cap acts with σ_αβ ≠ 0 the two differ
  (1.3e-3 in zk at the rule-5 point, 1.8e-4 at the clamp point, 2.3e-2 at the α < 0 point of
  section 7), so those points are known differences, checked against BigFloat.
- Open item (coordinator): rule 6. Copying Libxc's clamp instead would make the points above
  agree with Libxc (zk to ≤ 3.4e-14, derivatives as reported in section 7) but requires an
  amendment of the design document; the same decision is open for `mgga/mgga_c_tpss.md`
  rule 5, and the two specs should be settled together.

## 9. Libxc oracle

- Identifier `mgga_c_scan` (number 267), Libxc 7.0.0 through Libxc.jl, `n_spin = 1` and `2`.
- Flags: exc, vxc, fxc, enforce_fhc, needs_tau, dim3 (no needs_laplacian). Supported
  derivatives [0, 1, 2].
- External parameters reported by the API: none (`n_ext_params` = 0).
- Thresholds reported by the API: dens_threshold 1.0e-15, sigma_threshold
  1.0000000000000027e-20, tau_threshold 1.0e-20, zeta_threshold 2.220446049250313e-16.

Agreement of (E1)–(E5) with rules 3–5 and 9, evaluated in 1024-bit BigFloat (derivatives by
central differences), with Libxc in Float64, orders 0–2, on the grid of
`mgga/mgga_x_scan.md` section 9 (restricted: τ = τ_W + α τ_unif; polarized: the same α in
each channel, τ_σ = τ_W,σ + α τ_unif,σ, σ_αβ = ½√(σ_αα σ_ββ), ζ ∈ {0, 0.25, −0.6, 0.95}).
Largest relative difference, restricted: 9.8e-15 (zk), 6.1e-13 (vrho), 7.1e-13 (vsigma),
1.0e-11 (vtau), 2.1e-11 (v2rho2), 1.1e-11 (v2rhosigma), 9.3e-12 (v2rhotau), 1.0e-11
(v2sigma2), 9.3e-12 (v2sigmatau), 9.3e-12 (v2tau2); polarized: 1.9e-14, 8.6e-13, 1.7e-12,
2.0e-12, 2.1e-10, 4.0e-11, 4.3e-12, 7.9e-11, 1.3e-12, 1.3e-12. The three second-derivative
values above 1e-11 (v2rho2, v2rhosigma, v2sigma2) occur at points whose α lies in the bands
of rule 9 (between Libxc's cutoff and PureXC's); elsewhere on the polarized grid they are
≤ 5.7e-12.

Reference values (Libxc 7.0.0, Float64; last column as in `mgga/mgga_x_scan.md`):

| input | zk; vrho; vsigma; vtau | rel. diff |
|---|---|---|
| n = 1.0e-6, σ = 1.0e-14, τ = 1.0e-8 | −0.004337211875709813; −0.00751284980204672; 80974.47485674192; −0.004628267719544241 | 2.1e-14 |
| n = 0.01, σ = 0.001, τ = 0.02 | −0.017333717911849695; −0.033286528308290486; 0.06605161533786376; −0.0009286427067117343 | 1.2e-15 |
| n = 0.1, σ = 0.01, τ = 0.0125 | −0.02198445722846949; −0.02772098282693884; 0.036787340245377546; −0.025559831294228785 | 4.0e-16 |
| n = 1.0, σ = 0.5, τ = 2.0 | −0.057494223697683235; 0.011660772574937035; 0.005836678180415828; −0.024823765002395103 | 7.8e-16 |
| n = 100.0, σ = 1.0e4, τ = 1000.0 | −0.036888478974063985; −0.020600431501563998; 2.4318302908188637e-6; −0.0010948659045116557 | 9.0e-16 |
| (n_α, n_β) = (0.3, 0.1), (σ_αα, σ_αβ, σ_ββ) = (0.02, 0.005, 0.01), (τ_α, τ_β) = (0.15, 0.03) | −0.02725668605666077; −0.00817928158095068, −0.04610011057493976; 0.008310573451915377, 0.016621146903830753, 0.008310573451915377; −0.018320186607980786, −0.018320186607980782 | 1.2e-15 |
| (1.0, 0.001), (0.5, 1e-4, 1e-6), (5.0, 1e-3) | −0.03617875425415835; −0.04342276832967645, −0.27967735547673184; 0.002800562135542052, 0.005601124271084104, 0.002800562135542052; −1.885912004947709e-8, −1.885912004947427e-8 | 1.3e-13 |

Second-order reference values at the rows above. (E1)–(E5) with rules 2–9, evaluated in
1024-bit BigFloat at the values after rules 2–6, applied in exact arithmetic to the Float64
inputs; derivatives by central differences (step 1e-70 relative to each input); constants the
decimal values of section 5 (the Float64-rounded constants change no entry by more than
1.3e-15). Polarized fields in the order of `mgga/mgga_x_scan.md` section 3. Last column:
largest relative difference from Libxc 7.0.0's order-2 values. The second polarized row's
2.8e-10 is v2rhotau β-β: the formula gives β-α = β-β (e depends on τ_α, τ_β only through τ),
Libxc gives −1.0425835859420629e-8 and −1.0425835862240675e-8 (the weak-channel loss of
section 7).

| input | v2rho2; v2rhosigma; v2rhotau; v2sigma2; v2sigmatau; v2tau2 | rel. diff |
|---|---|---|
| n = 1.0e-6, σ = 1.0e-14, τ = 1.0e-8 | −3800.2652864912934; 7.920047763631862e10; −14961.141842873105; −7.123781650634131e18; −2.6546397987533485e10; 1.0659493491124255e6 | 5.7e-14 |
| n = 0.01, σ = 0.001, τ = 0.02 | −2.912225600533942; 10.696596341411395; −0.07045079586367879; −45.0888638989138; −2.685324005377264; 0.25234345252122314 | 4.6e-15 |
| n = 0.1, σ = 0.01, τ = 0.0125 | 0.06099886632118127; −0.23507869757040756; −0.07090452466510605; −2.13870322741566; 1.1892820875209658; −0.5619464990401274 | 2.7e-15 |
| n = 1.0, σ = 0.5, τ = 2.0 | −0.019115651233648574; −0.013963089922465756; 0.012809806918065573; −0.0010196196959842566; 0.0020839171751328212; −0.0008506997794702088 | 2.6e-14 |
| n = 100.0, σ = 10000.0, τ = 1000.0 | −0.00014727650994530105; −5.8259535950693535e-8; 1.0097138082098237e-5; −6.43911346547301e-12; 1.4509511199084363e-9; −2.608324903143367e-7 | 2.6e-15 |

- (n_α, n_β) = (0.3, 0.1), (σ_αα, σ_αβ, σ_ββ) = (0.02, 0.005, 0.01), (τ_α, τ_β) = (0.15, 0.03); rel. diff 3.3e-15:
  v2rho2 = (−0.02144905637926088, −0.0696265497005533, 0.26514558970286733)
  v2rhosigma = (−0.05506487209169238, −0.11012974418338475, −0.05506487209169238, −0.018875814838960697, −0.037751629677921394, −0.018875814838960697)
  v2rhotau = (0.06679852951145043, 0.06679852951145043, −0.019801108674348415, −0.019801108674348415)
  v2sigma2 = (−0.01728123324678462, −0.03456246649356924, −0.01728123324678462, −0.06912493298713848, −0.03456246649356924, −0.01728123324678462)
  v2sigmatau = (0.026995254409523852, 0.026995254409523852, 0.053990508819047704, 0.053990508819047704, 0.026995254409523852, 0.026995254409523852)
  v2tau2 = (−0.03919675485014054, −0.03919675485014054, −0.03919675485014054)
- (n_α, n_β) = (1.0, 0.001), (σ_αα, σ_αβ, σ_ββ) = (0.5, 0.0001, 1.0e-6), (τ_α, τ_β) = (5.0, 0.001); rel. diff 2.8e-10:
  v2rho2 = (−0.0012153520723293852, −0.05906321113589166, 4.911757689771987)
  v2rhosigma = (−0.0027724662027888173, −0.005544932405577635, −0.0027724662027888173, 0.014465163682065938, 0.028930327364131876, 0.014465163682065938)
  v2rhotau = (6.466495039846107e-6, 6.466495039846107e-6, −1.0425835859301509e-8, −1.0425835859301509e-8)
  v2sigma2 = (−0.0007746741202013949, −0.0015493482404027898, −0.0007746741202013949, −0.0030986964808055796, −0.0015493482404027898, −0.0007746741202013949)
  v2sigmatau = (1.0019133292423007e-7, 1.0019133292423007e-7, 2.0038266584846015e-7, 2.0038266584846015e-7, 1.0019133292423007e-7, 1.0019133292423007e-7)
  v2tau2 = (−7.905838583485935e-7, −7.905838583485935e-7, −7.905838583485935e-7)
