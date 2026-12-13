# mgga_x_scan: SCAN exchange (Sun, Ruzsinszky, Perdew)

## 1. Identifier

- Libxc identifier `mgga_x_scan`, number 263 (Libxc name "SCAN exchange of Sun, Ruzsinszky,
  and Perdew").
- Family meta-GGA (τ-dependent; the Laplacian is not used), kind exchange.
- Spin cases: spin-restricted (inputs n, σ, τ) and spin-polarized (inputs n_α, n_β, σ_αα,
  σ_αβ, σ_ββ, τ_α, τ_β).

## 2. References

- [SCAN] J. Sun, A. Ruzsinszky, J. P. Perdew, Phys. Rev. Lett. 115, 036402 (2015),
  doi:10.1103/PhysRevLett.115.036402. Read for this spec as the author manuscript
  arXiv:1504.03028v1, which contains the letter (Eqs. (1)–(12)) and the Supplementary
  Material (Eqs. (S1)–(S16)). Whether the equation numbers of the printed letter equal those
  of the manuscript is **not checked**; the numbers below are the manuscript's.
- [SCAN-SM] Supplementary Material of [SCAN] (same file), for the definitions of τ, α and
  the spin treatment (text before (S1)).

## 3. Variables and units

Hartree atomic units. τ follows Libxc's convention, **with** the factor 1/2.

| symbol | meaning | unit |
|---|---|---|
| n_α, n_β, n = n_α + n_β | spin and total densities | bohr⁻³ |
| σ_αα, σ_αβ, σ_ββ; σ | contracted gradients (as in `gga/gga_x_pbe.md`); restricted σ = ∇n·∇n | bohr⁻⁸ |
| τ_σ = ½ Σ_i \|∇ψ_{iσ}\|² | kinetic energy density of spin σ (occupied Kohn–Sham orbitals of spin σ) | hartree bohr⁻³ |
| τ = τ_α + τ_β | total kinetic energy density; restricted input | hartree bohr⁻³ |
| p = s² = σ / (4 (3π²)^{2/3} n^{8/3}) | squared reduced gradient ([SCAN] Eq. (4)) | — |
| τ_W = σ / (8 n) | von Weizsäcker kinetic energy density ([SCAN] after Eq. (2)) | hartree bohr⁻³ |
| τ_unif = (3/10)(3π²)^{2/3} n^{5/3} | uniform-gas kinetic energy density ([SCAN] after Eq. (2)) | hartree bohr⁻³ |
| α = (τ − τ_W)/τ_unif | iso-orbital indicator ([SCAN] Eq. (2)) | — |
| ε_x^unif(n) = −(3/(4π))(3π² n)^{1/3} | uniform-gas exchange per electron (`lda/lda_x.md`) | hartree |
| e | exchange energy per volume | hartree bohr⁻³ |

τ convention, checked against Libxc 7.0.0 outputs: with σ = 0 and τ = (3/10)(3π²)^{2/3} n^{5/3}
(the formula above, with the 1/2 included in τ), Libxc's zk equals `lda_x` exactly
(n = 0.3: both −0.4944155737881651), which is α = 1 and F_x = 1. A caller holding
t = Σ_i |∇ψ_i|² (no 1/2) passes τ = t/2, and the derivative with respect to t is vtau/2.
The quantum_engine program keeps t internally and halves it before calling Libxc
(`src/dft/tau.rs`, "Quantum Engine internal tau = Σ_i |∇ψ_i|², so we scale by 0.5 before
LibXC").

Outputs follow Libxc's layout. In addition to the GGA fields of `gga/gga_x_pbe.md`:
`vtau` (α, β); `v2rhotau` (α-α, α-β, β-α, β-β: ρ index first); `v2sigmatau` (αα-α, αα-β,
αβ-α, αβ-β, ββ-α, ββ-β); `v2tau2` (αα, αβ, ββ). Restricted: one entry each, derivatives with
respect to n, σ and τ. vtau is dimensionless.

## 4. Equations

(E1) Exchange energy for an unpolarized density, [SCAN] Eq. (3):

    E_x = ∫ d³r n ε_x^unif(n) F_x(s, α)

so the restricted energy density is e(n, σ, τ) = −(3/4)(3/π)^{1/3} n^{4/3} F_x(p, α).

(E2) Resummed fourth-order gradient expansion, [SCAN] Eqs. (6)–(7):

    h_x¹(p, α) = 1 + k₁ − k₁ / (1 + y/k₁)
    y = μ_AK p [1 + (b₄ p/μ_AK) exp(−|b₄| p/μ_AK)] + [b₁ p + b₂ (1 − α) exp(−b₃ (1 − α)²)]²

(the paper writes the second variable as x; it is renamed y here to avoid a clash with other
specs). Accurate form: h_x¹ = 1 + k₁ y/(k₁ + y), which has no cancellation at small y;
y ≥ 0, since b₄ > 0 (section 5) makes every term non-negative.

(E3) Single-orbital limit, [SCAN] Eq. (8):

    F_x(s, α = 0) = h_x⁰ g_x(s),    g_x(s) = 1 − exp(−a₁ s^{−1/2}) = 1 − exp(−a₁ p^{−1/4})

Accurate form: g_x = −expm1(−a₁ p^{−1/4}). The direct form loses digits at large s, where
a₁ p^{−1/4} is small (at s = 10⁴ about 1.3 digits). g_x → 1 as s → 0, and every derivative of
g_x with respect to p vanishes there.

(E4) Interpolation and extrapolation in α, [SCAN] Eq. (9):

    F_x(p, α) = { h_x¹(p, α) + f_x(α) [h_x⁰ − h_x¹(p, α)] } g_x(p)

(E5) Switching function, [SCAN] Eq. (10), θ the step function:

    f_x(α) = exp[−c₁ α/(1 − α)] θ(1 − α) − d exp[c₂/(1 − α)] θ(α − 1)

f_x(0) = 1, f_x → 0 as α → 1 from either side, f_x → −d as α → ∞. f_x is infinitely
differentiable at α = 1 (every derivative tends to 0 from both sides) but not analytic there,
and its derivatives grow very large near α = 1 before they vanish (section 7). Both branches
are written as exp(−q) with q ≥ 0: q = c₁ α/(1 − α) for α < 1 and q = c₂/(α − 1) for α > 1,
f_x = exp(−q) and f_x = −d exp(−q) respectively. The value at α = 1 is 0. PureXC's rule for the
neighborhood of α = 1 is section 7, rule 6.

(E6) Spin-polarized energy density by the exact spin scaling ([SCAN] text before Eq. (3);
[SCAN-SM] text before (S1)), applied pointwise as in `gga/gga_x_pbe.md` (E4). The density
2n_σ has squared gradient 4σ_σσ and kinetic energy density 2τ_σ:

    e(n_α, n_β, σ_αα, σ_αβ, σ_ββ, τ_α, τ_β) = ½ [ e(2n_α, 4σ_αα, 2τ_α) + e(2n_β, 4σ_ββ, 2τ_β) ]

so each channel uses

    p_σ = σ_σσ / (4 (6π²)^{2/3} n_σ^{8/3}),
    α_σ = (τ_σ − σ_σσ/(8 n_σ)) / ((3/10)(6π²)^{2/3} n_σ^{5/3})

and contributes −(3/4)(6/π)^{1/3} n_σ^{4/3} F_x(p_σ, α_σ). Each channel is formed from its own
density, never from ζ (accuracy rule; section 7, Libxc behavior). The energy does not depend
on σ_αβ: vsigma_αβ = 0 and every second derivative involving σ_αβ is 0, as in Libxc. With
n_α = n_β = n/2, σ_αα = σ_αβ = σ_ββ = σ/4 and τ_α = τ_β = τ/2, (E6) equals (E1).
Checked against Libxc 7.0.0 outputs: (E6) reproduces Libxc's polarized outputs to the numbers
of section 9.

Properties ([SCAN] text): F_x(p = 0, α = 1) = 1 (uniform gas); F_x(s, α = 0) ≤ h_x⁰ = 1.174;
F_x → 0 like s^{−1/2} as s → ∞; for small s and α ≈ 1, F_x reproduces the fourth-order
gradient expansion [SCAN] Eq. (5).

## 5. Constants

| constant | value | source | status |
|---|---|---|---|
| c₁ (`_c1`) | 0.667 | [SCAN] after Eq. (10) (c_1x); Libxc API | paper |
| c₂ (`_c2`) | 0.8 | [SCAN] after Eq. (10) (c_2x); Libxc API | paper |
| d (`_d`) | 1.24 | [SCAN] after Eq. (10) (d_x); Libxc API | paper |
| k₁ (`_k1`) | 0.065 | [SCAN] after Eq. (10); Libxc API | paper |
| h_x⁰ | 1.174 | [SCAN] after Eq. (8) | paper |
| a₁ | 4.9479 | [SCAN] after Eq. (8) | paper |
| μ_AK | 10/81 | [SCAN] after Eq. (7) | paper |
| b₂ | (5913/405000)^{1/2} = 0.12083045973594572… | [SCAN] after Eq. (7) | paper |
| b₁ | (511/13500)/(2 b₂) = 0.15663207743548518… | [SCAN] after Eq. (7) | paper |
| b₃ | 0.5 | [SCAN] after Eq. (7) | paper |
| b₄ | μ_AK²/k₁ − 1606/18225 − b₁² = 0.12183151020599581… (for k₁ = 0.065) | [SCAN] after Eq. (7) | paper |
| (3/4)(3/π)^{1/3} | 0.7385587663820224… | `lda/lda_x.md` | paper |

b₄ depends on k₁ and is recomputed when k₁ is changed. Measured: these constants, evaluated
in BigFloat, reproduce Libxc 7.0.0 to the agreement of section 9; no constant of this
functional needed Libxc to settle its value.

## 6. Building blocks

- `lda/lda_x.md`: ε_x^unif(n) and its spin scaling (F_x ≡ 1 is lda_x).
- `gga/gga_x_pbe.md`: the output layout, the spin-scaling form (E6) and the density and σ
  thresholds (same values, same application).

## 7. Domain, thresholds and limits

Domain: n_α, n_β ≥ 0, σ_αα, σ_ββ ≥ 0, σ ≥ 0, τ_α, τ_β ≥ 0, τ ≥ 0. A negative or non-finite
input, or σ_αβ² > σ_αα σ_ββ beyond the rounding bound, is a caller error (design: throws).
τ < τ_W is not a caller error: it is handled by rule 5. Parameters: c₁, c₂, d, k₁ > 0; a
non-positive or non-finite parameter is a caller error.

### PureXC rule

Parameters, defaults as Libxc 7.0.0 reports them for this functional: density threshold
n_thr = 1e-15; σ threshold σ_thr = 1.0000000000000027e-20 (Float64); τ threshold
τ_thr = 1e-20. Applied in this order (rules 1–5 checked against Libxc, see below):

1. If the total density n < n_thr, the energy and every derivative are zero.
2. Otherwise each spin channel is treated separately: a channel with n_σ ≤ n_thr contributes
   zero to e and to every derivative. Restricted input is n_α = n_β = n/2, so its energy is
   zero for n ≤ 2 n_thr. (As `gga/gga_x_pbe.md` rules 1–2.)
3. σ_σσ (restricted: σ) is raised to max(σ_σσ, σ_thr²) = max(σ_σσ, 1.0000000000000052e-40):
   the floor is the **square** of the reported threshold.
4. τ_σ (restricted: τ) is raised to max(τ_σ, τ_thr): the floor is the reported τ threshold
   itself, **not** its square.
5. Fermi-hole-curvature cap: after rules 3 and 4, σ_σσ is lowered to
   min(σ_σσ, 8 n_σ τ_σ) (restricted: σ to min(σ, 8 n τ)), with the raised τ_σ. This makes
   τ_W ≤ τ, so α_σ ≥ 0. It is σ that is lowered; τ is **not** raised to τ_W. (The two give
   different values: n = 1, σ = 0.5, τ = 0.03 gives zk = −0.8670679717164037 with σ lowered
   to 0.24; raising τ to 0.0625 instead gives zk = −0.8670676101360438.) Every reported
   derivative is that of the formula at the modified inputs: the derivative with respect to
   a lowered σ is ∂e/∂σ at 8nτ, not zero, and vtau is ∂e/∂τ at fixed (lowered) σ. With
   n_σ ≥ n_thr and τ_σ ≥ τ_thr, 8 n_σ τ_σ ≥ 8e-35 > σ_thr², so the cap never undoes rule 3.
6. Switching function near α = 1 (a PureXC rule, not Libxc's; accuracy rule): f_x is
   evaluated as in (E5) for every α, except that f_x and all its derivatives are zero where
   q > X_f, with X_f = 200, that is for 200/(200 + c₁) < α < 1 + c₂/200
   (0.99667608525567 < α < 1.004 for the default c₁, c₂), and at α = 1. Reason: at
   q = 200 every derivative of f_x of orders 0 to 4 is below 6e-40 in magnitude (measured in
   512-bit BigFloat: below 5.6e-40 on the left branch, 1.0e-40 on the right), while Libxc's cutoff
   (below) discards derivatives of order 4 and higher that are O(10⁻³) to O(10¹⁶). The
   threshold stops the evaluation of 1/(1 − α) at α = 1, where it is infinite, and keeps the
   Taylor coefficients of exp(−q) finite.
7. Tail of g_x (a PureXC rule, not checked against Libxc): g_x and all its derivatives with
   respect to p are taken as 1 and 0 where a₁ p^{−1/4} > X_g, with X_g = 200, that is for
   p < (a₁/200)^4 = 3.74596462783001e-7 (s < 6.12e-4). Reason: at a₁ p^{−1/4} = 200 every
   scaled derivative p^k ∂^k/∂p^k exp(−a₁ p^{−1/4}), k ≤ 4, is below 3.9e-71 (measured, 512-bit
   BigFloat), while near the σ floor (p ≈ 2.6e-50 at σ = 1e-40, n = 1e3) the unscaled
   σ-derivatives of p^{−1/4} exceed floatmax(Float64) from order 8 on, and a product with
   the underflowed exp(−a₁ p^{−1/4}) = 0 would give 0 × Inf. (Whether a given Taylor
   implementation reaches that overflow depends on how it scales its coefficients; **not
   checked** for PureTaylor.)
8. Exponential of the b₄ term (a PureXC rule, not checked against Libxc): the term
   μ_AK p (b₄p/μ_AK) exp(−|b₄|p/μ_AK) of y and all its derivatives are taken as 0 where
   u = |b₄| p/μ_AK > X_b, X_b = 200, that is for p > 202.668 (s > 14.24) with the default k₁.
   Relative to the term μ_AK p of y, the discarded scaled derivatives u^k d^k/du^k (u e^{−u})/u,
   k ≤ 10, are at most 1.3e-64 at u = 200 (512-bit BigFloat). Without the rule exp(−u)
   underflows to 0 above u = 745.1 (s ≈ 27) and leaves the domain |x| ≤ 700 of PureTaylor's
   Float64 exponential above u = 700, both inside the input domain.
9. Exponential of the b₃ term (a PureXC rule, not checked against Libxc): b₂ (1 − α)
   exp(−b₃(1 − α)²) and all its derivatives are taken as 0 where b₃(1 − α)² > X_b, X_b = 200,
   that is |1 − α| > 20 (α is unbounded above: τ is not capped). Its α-derivatives of orders
   k ≤ 10 are at most 2.5e-73 in magnitude at the cutoff (512-bit BigFloat); beyond it (α > 21)
   F_x depends on α mainly through f_x, whose α-derivative d c₂ e^{−q}/(α − 1)² is 2.4e-3 at
   α = 21 and decays like (α − 1)^{−2}.

Float32. Thresholds as `mgga/mgga_x_tpss.md` section 7, "Float32" (σ floor floatmin(Float32),
τ_thr = 1.0f-20, n_thr = 1.0f-15; the cap never undoes the σ floor). Domain fact: exp(−x) is
below floatmin(Float32) for x > 87.34 and rounds to 0 for x > 103.97, and PureTaylor's Float32
exponential accepts |x| ≤ 85; the cutoffs X_f = X_g = X_b = 200 of rules 6–9 lie beyond both.
Rule: in a Float32 evaluation the four cutoffs are X_f = X_g = X_b = 85, and the switched factor
is exact there: f_x = 0, g_x = 1, and the two terms of rules 8–9 are 0, each with all its
derivatives zero.
- f_x (rule 6) is then 0 for 85/(85 + c₁) < α < 1 + c₂/85, i.e. 0.9922140 < α < 1.0094118 for
  the defaults. Discarded at q = 85 (512-bit BigFloat, the larger of the two branches):
  |f_x^{(k)}| ≤ 1.4e-29 for k ≤ 2, ≤ 1.5e-13 for k ≤ 4. Against eps(Float32) = 1.2e-7 the
  Float32 cutoff is admissible at orders 0 to 4; a Float32 call above `_float32_max_order`
  evaluates in Float64 (where X_f = 200 applies), and the implementer measures
  `_float32_max_order` at orders 0 to 4.
- g_x (rule 7) is then 1 for a₁p^{−1/4} > 85, i.e. p < (a₁/85)⁴ = 1.1481746e-5 (s < 3.39e-3);
  the discarded scaled derivatives p^k ∂^k/∂p^k exp(−a₁p^{−1/4}), k ≤ 4, are at most 6.3e-26.
- Rule 8: p > 86.134 (s > 9.28); discarded ≤ 2.1e-18 relative (k ≤ 4). Rule 9: |1 − α| >
  13.04; discarded ≤ 1.6e-25 (k ≤ 4).
Conditioning of f_x in α (both types): a relative error δ of α changes f_x on the left branch by
δ·α q′(α) f_x = δ·q(q + c₁) e^{−q}/c₁, at most 1.10 δ (q ≈ 1.7), and on the right branch by
δ·d q(q + c₂) e^{−q}/c₂, at most 1.20 δ, for the defaults; how much the derivatives of f_x
amplify δ near α = 1 is **not measured** here, and the Float32 bound states it as a cause. Output
range, measured as for `mgga/mgga_x_tpss.md` (1024-bit BigFloat, restricted): orders 0 and 1
stay inside Float32's range (largest |first derivative| 2.45e16, vsigma at n = 1e-14 with σ and
τ at their floors); order 2 exceeds floatmax(Float32) in exact arithmetic only at low density
(SCAN has no z = τ_W/τ, so τ at its floor does not amplify the σ entries): v2sigma2 up to
1.04e39 at n = 3e-11 and 8.4e36 at n = 1e-10 (largest over s ∈ {1e-3, 0.1, 1, 3},
α ∈ {0, 0.5, 1.5, 10}; above floatmax for n ≲ 4e-11 on that grid). Such points are values whose
exact result exceeds floatmax(Float32). Whether an intermediate overflows where the exact
outputs are in range is **not checked**; the implementer measures it and sets
`_float32_max_order`.

Domain limits. The largest accepted squared reduced gradient s² of a channel above n_thr, per
derivative order, measured at orders 0 to 4 (`test/scans/mgga_domain.jl`, restricted and
polarized, the smaller kept): Float64 2^512, 2^512, 2^344, 2^112, 2^96; Float32 2^64, 2^48, 2^124,
2^100, 2^76 (from order 2 a Float32 call evaluates in Float64). No limit on α was found up to
α = 1e30. Tests prove orders 0 to 4 only; an order above 4 takes the limit of order 4.

No ζ threshold enters: each channel is formed from its own density (E6). Libxc's
ζ threshold (2.220446049250313e-16) has an effect only on channels with n_σ/n < 1.1e-16
(below).

### Libxc behavior (information; checked against Libxc 7.0.0 outputs)

- Rule 1 and 2: unpolarized, σ = 0, τ = τ_unif: zk = 0 for n ∈ {0.999, 1.0, 1.001, 1.999,
  2.0} × 1e-15; n = 2.001e-15 gives zk = −7.309459666334353e-6. Polarized σ = (1e-3, 0, 0),
  τ = (0.01, 1e-20): (n_α, n_β) = (0.01, 0), (0.01, 5e-16) and (0.01, 1e-15) give identical
  outputs (zk = −0.2301600286493425, vsigma_ββ = 0, vtau_β = 0, and vrho_β =
  8.18435086102221e-17, a non-zero value for an empty channel that PureXC does not copy:
  PureXC gives 0); (0.01, 1.0000001e-15) gives vrho_β = −9.673520127461314e-6,
  vsigma_ββ = −4.1220746393352224e17.
- Rule 3: unpolarized n = 3e-15, τ = τ_unif: σ ∈ {0, 5e-41, 1e-40} give identical outputs
  (zk = −8.358050362054444e-6, vsigma = −1.230478201368994e17); σ = 1.5e-40 differs.
- Rule 4: unpolarized n = 1e-6, σ = 0: τ ∈ {0, 5e-21, 1e-20} give identical outputs
  (zk = −0.008670679917295941, vtau = 2.9002068072908855); τ = 1.5e-20 differs.
- Rule 5: unpolarized n = 1, σ = 0.5: τ = 0.03 and τ = 0.0625 (= τ_W) give outputs identical
  to those at σ = 8nτ (0.24 and 0.5) with the same τ (zk = −0.8670679717164037 and
  −0.8670676101360438; vsigma = −0.003608210982586586 and −0.0035879721429441696).
  Polarized (0.3, 0.1), σ = (0.02, 0.005, 0.01): τ = (0.005, 0.005) gives the outputs of
  σ_αα = 0.012 = 8·0.3·0.005 (zk = −0.6752502869838732), and the ββ channel is capped the
  same way (τ_β = 0.001: outputs of σ_ββ = 0.0008). Libxc's flags include `enforce_fhc`.
- Libxc's switching function is cut off at machine epsilon: f_x = 0 for α_L < α < α_R with
  α_L = L/(L + c₁) and α_R = (L_d + c₂)/L_d, L = −ln ε, L_d = −ln(ε/|d|), ε = 2^{−52}
  (α_L = 0.9818308872650648, α_R = 1.0220636308242315 for the defaults), and the exponential
  branch is used at α = α_L and α = α_R themselves. Found in Libxc's source and confirmed by
  its outputs: at n = 1, σ = 0.3, the equations with this cutoff reproduce vtau and v2tau2 to
  ≤ 2.2e-14 at α = α_L(1 ± 1e-7) and α_R(1 ± 1e-7), while the same equations without the
  cutoff differ by 1e-10 (vtau) and 5e-9 (v2tau2) just inside it, and a cutoff at
  ε = 2^{−23} differs by the same amounts just outside it. The size of the discarded
  derivatives of f_x at α_L (left) and α_R (right), measured in 512-bit BigFloat:

  | order | f_x^{(k)}(α_L) | f_x^{(k)}(α_R) |
  |---|---|---|
  | 0 | 2.2e-16 | −2.2e-16 |
  | 1 | −4.5e-13 | −3.6e-13 |
  | 2 | 8.6e-10 | −5.7e-10 |
  | 3 | −1.5e-6 | −8.3e-7 |
  | 4 | 2.6e-3 | −1.1e-3 |
  | 6 | 5.8e3 | −1.6e3 |
  | 8 | 8.6e9 | −1.6e9 |
  | 10 | 6.9e15 | −8.1e14 |

  So Libxc's cutoff changes orders 0–2 by amounts below the 1e-6 floor but removes most of
  the true value of orders 4 and higher in the band; PureXC follows rule 6 instead. Measured
  difference between rule 6 and Libxc at orders 0–2 (unpolarized, n ∈ {1e-6, 1e-2, 1, 1e3},
  s ∈ {0.01, 0.3, 1, 3}, 57 values of α in [0.975, 1.045]): ≤ 4.2e-16 (zk), 9.2e-11 (first
  derivatives), and up to 3.2e-6 (v2rhosigma at n = 1e3, s = 0.3, α = 1.02125, an entry
  −4.18e-14 that is 6 orders below the field's natural scale e/(nσ)), 1.9e-6 (v2tau2),
  1.6e-6 (v2sigma2) at points within 1e-3 of α_L or α_R. Points with α in
  (α_L, 200/(200 + c₁)) or (1 + c₂/200, α_R) are therefore known differences for the oracle
  comparison at order 2 and are checked against BigFloat; outside these bands Libxc and rule
  6 use the same branch.
- Libxc forms the polarized channels from n and ζ, and loses accuracy as a channel empties:
  the relative error of the β-channel derivatives is about ε·n/(2 n_β) times a factor of
  order 1–10. Measured against (E6) in BigFloat, n_α = 1 (and 100), σ_αα = 0.1 n_α^{8/3},
  σ_αβ = 0, σ_ββ = 1e-3 n_β^{8/3}, α_α = α_β = 0.7: n_β/n_α = 1e-12 gives relative differences 1.7e-5 (vrho_β),
  4.5e-5 (vsigma_ββ, vtau_β, v2tau2_ββ); 1e-11 gives 4e-8 to 1.1e-7; 1e-8 gives ≤ 2.2e-9;
  1e-4 gives ≤ 1e-12. Libxc's own restricted evaluation at (2n_β, 4σ_ββ, 2τ_β) agrees with
  (E6) (n_β = 1e-12: vrho 1.5866472052844e-4 from both), so the loss is in Libxc's polarized
  formulation, not in the formula. When 1 − ζ < 2.220446049250313e-16 (for example
  (n_α, n_β) = (100, 5e-15)), Libxc's ζ threshold replaces the channel and its β derivatives
  are unrelated to (E6) (vrho_β = −5.976 against −1.664e-5). PureXC evaluates each channel
  from its own density and is checked there against BigFloat.
- Libxc clamps σ_αβ (see `gga/gga_c_pbe.md`); exchange does not depend on σ_αβ.

### Limits

- Uniform gas: p = 0, α = 1 gives F_x = 1 and e = lda_x.
- s → 0 at fixed α: g_x → 1 with all p-derivatives 0, so e → −(3/4)(3/π)^{1/3} n^{4/3}
  [h_x¹ + f_x (h_x⁰ − h_x¹)] with h_x¹ at p = 0; ∂e/∂σ is finite and is reported at the σ
  floor (Libxc: zk and vsigma identical for σ ∈ {0, 1e-40}).
- α = 0 (single orbital, after rule 5): F_x = h_x⁰ g_x ≤ 1.174.
- α → ∞: f_x → −d, F_x → [h_x¹(1 + d) − d h_x⁰] g_x.
- s → ∞: F_x ∝ s^{−1/2}; the energy per electron stays finite.
- As a channel empties (n_σ just above n_thr) the derivatives with respect to it grow like
  powers of 1/n_σ (vsigma_ββ ≈ −4.1e17 at n_β = 1.0000001e-15 above).
- Conditioning of α: α is formed from the difference τ − τ_W. Where τ_W ≫ τ_unif (large s:
  τ_W/τ_unif = (5/3) s², 167 at s = 10) or where α is small, a relative rounding of the
  inputs is amplified; the largest differences between Libxc and BigFloat in section 9
  (2e-11, at s = 10 and α = 0.97) are of this kind.

## 8. Known misprints and ambiguities

- [SCAN] Eq. (7) writes exp(−|b₄| s²/μ_AK). With the published constants b₄ > 0, so the
  absolute value has no effect; it matters only for a k₁ that makes b₄ negative, and PureXC
  keeps |b₄| as printed.
- [SCAN] Eq. (10) leaves f_x at α = 1 to the step functions; the value is 0 from both sides
  and PureXC uses 0 (rule 6).
- [SCAN] Eq. (2) states α > 0; inputs with τ < τ_W occur in practice and are handled by
  rule 5 (Libxc's flag `enforce_fhc`), not by the paper.
- The variable called x in [SCAN] Eq. (6)–(7) is unrelated to the x of other specs; it is y
  here.
- The equations of this spec were taken from the arXiv manuscript; a comparison with the
  printed letter is **not checked**. The arXiv text and Libxc's outputs agree (section 9).

## 9. Libxc oracle

- Identifier `mgga_x_scan` (number 263), Libxc 7.0.0 through Libxc.jl, `n_spin = 1` and `2`.
- Flags: exc, vxc, fxc, enforce_fhc, needs_tau, dim3 (no needs_laplacian). Supported
  derivatives [0, 1, 2].
- External parameters reported by the API: `_c1` = 0.667 ("c1 parameter"), `_c2` = 0.8
  ("c2 parameter"), `_d` = 1.24 ("d parameter"), `_k1` = 0.065 ("k1 parameter").
- Thresholds reported by the API: dens_threshold 1.0e-15, sigma_threshold
  1.0000000000000027e-20, tau_threshold 1.0e-20, zeta_threshold 2.220446049250313e-16.

Agreement of (E1)–(E6) with rules 3–6, evaluated in 1024-bit BigFloat (derivatives by central
differences), with Libxc in Float64, orders 0–2. Grid: n log-spaced (7 points) over
[1e-6, 1e3]; s ∈ {0, 0.01, 0.3, 1, 3, 10} (s = 0 as σ = 1e-40);
α ∈ {0, 0.1, 0.5, 0.9, 0.97, 0.99, 1, 1.005, 1.1, 2, 5, 10} (τ = τ_W + α τ_unif; points with
τ < τ_thr dropped); polarized: ζ ∈ {0, 0.25, −0.6, 0.95}, the same s and α in each channel,
σ_αβ = ½ √(σ_αα σ_ββ). An entry is compared where its Libxc magnitude exceeds 1e-9 times
its natural scale |e|/(x_i x_j). Largest relative difference, restricted: 6.1e-15 (zk),
4.0e-12 (vrho), 2.3e-12 (vsigma), 3.3e-12 (vtau), 9.2e-12 (v2rho2), 1.9e-11 (v2rhosigma),
2.2e-11 (v2rhotau), 1.9e-11 (v2sigma2), 2.2e-11 (v2sigmatau), 2.2e-11 (v2tau2); polarized:
1.6e-15, 4.5e-13, 1.3e-12, 1.2e-11, 9.0e-13, 4.1e-12, 8.4e-12, 3.4e-12, 7.9e-12, 7.6e-12.
The larger values are at s = 10 near α = 1 (conditioning of α, section 7).

Reference values (Libxc 7.0.0, Float64; last column: largest relative difference of the
equations in BigFloat from the nonzero Libxc values in the row):

| input | zk; vrho; vsigma; vtau | rel. diff |
|---|---|---|
| n = 1.0e-6, σ = 1.0e-14, τ = 1.0e-8 | −0.006644322872259911; −0.00896906163331024; 2096.3879136033643; 0.003243647556056122 | 1.4e-15 |
| n = 0.01, σ = 0.001, τ = 0.02 | −0.144425055838266; −0.20233516431759566; −0.02572325645741388; 0.004988387476565412 | 5.5e-15 |
| n = 0.1, σ = 0.01, τ = 0.0125 | −0.4023654489584495; −0.5297988107081305; −0.07009399246803441; 0.05761572842403406 | 2.2e-16 |
| n = 1.0, σ = 0.5, τ = 2.0 | −0.7724360622402454; −1.2520350048232527; −0.010686611074762518; 0.07091072098078265 | 2.9e-16 |
| n = 100.0, σ = 1.0e4, τ = 1000.0 | −3.9555743320649834; −5.401645053409506; −1.039244568097085e-5; 0.007819035770267258 | 7.9e-16 |
| (n_α, n_β) = (0.3, 0.1), (σ_αα, σ_αβ, σ_ββ) = (0.02, 0.005, 0.01), (τ_α, τ_β) = (0.15, 0.03) | −0.658596371377537; −0.9855578100848732, −0.6726847412940331; −0.021586208300964412, 0.0, −0.0793393858411166; 0.04770052993721471, 0.060525360020459995 | 1.3e-15 |
| (1.0, 0.001), (0.5, 1e-4, 1e-6), (5.0, 1e-3) | −0.9306722395338078; −1.239015316908391, −0.11072889475326915; −0.0018073258297296635, 0.0, −0.8274652345126372; −7.204165578556113e-5, 0.0006909503000891529 | 1.2e-13 |

Second-order reference values at the rows above. (E1)–(E6) with rules 3–7, evaluated in
1024-bit BigFloat at the values after rules 3–5, applied in exact arithmetic to the Float64
inputs (at n = 0.1, σ = 0.01, τ = 0.0125 the cap does not act: 8nτ exceeds σ by 9.0e-17
relative, so α is about 1e-16); derivatives by central differences (step 1e-70 relative to each
input); constants the decimal values of section 5 (the Float64-rounded constants change no entry
by more than 9.4e-15). Polarized fields in the order of section 3. Last column: largest relative
difference from Libxc 7.0.0's order-2 values over the entries that are nonzero in (E6). The
entries that (E6) makes exactly zero are printed 0.0; Libxc reports rounding noise there, at
most 1.8e-14 (v2rhosigma α-ββ, second polarized row).

| input | v2rho2; v2rhosigma; v2rhotau; v2sigma2; v2sigmatau; v2tau2 | rel. diff |
|---|---|---|
| n = 1.0e-6, σ = 1.0e-14, τ = 1.0e-8 | −2005.5081371815722; −4.296231913384817e10; 9688.966178846573; 1.4633202123982172e18; 6.871577510547361e10; −756156.1620206746 | 1.6e-15 |
| n = 0.01, σ = 0.001, τ = 0.02 | −6.8410423150277575; 1.3093293044227496; −0.07578529302144935; −218.5471434437828; 18.11990294247236; −1.4767405222570082 | 2.5e-14 |
| n = 0.1, σ = 0.01, τ = 0.0125 | −1.9165019694014636; 0.5065718613108614; 0.07401649931903366; 3.142344784268123; −1.9677307402011295; 1.2415644959415388 | 4.6e-15 |
| n = 1.0, σ = 0.5, τ = 2.0 | −0.3924954722275128; 0.017196806731662437; −0.014333581506736416; 0.000407919902150838; −0.0010475655504540596; −0.002371971425875718 | 4.5e-14 |
| n = 100.0, σ = 10000.0, τ = 1000.0 | −0.017113740410984256; 1.8808547339451417e-7; −5.651395359715832e-5; 4.853820097456514e-12; −3.0488329804534742e-9; 1.8758113894633023e-6 | 1.5e-15 |

- (n_α, n_β) = (0.3, 0.1), (σ_αα, σ_αβ, σ_ββ) = (0.02, 0.005, 0.01), (τ_α, τ_β) = (0.15, 0.03); rel. diff 1.3e-15:
  v2rho2 = (−1.0027697942120202, 0.0, −2.410865236430966)
  v2rhosigma = (0.14332348838741807, 0.0, 0.0, 0.0, 0.0, 1.1463581840803954)
  v2rhotau = (−0.1413290045813895, 0.0, 0.0, −0.27422550060783274)
  v2sigma2 = (0.03477721067225569, 0.0, 0.0, 0.0, 0.0, 2.3966581666352753)
  v2sigmatau = (−0.06428088006983931, 0.0, 0.0, 0.0, 0.0, −1.4552171012698263)
  v2tau2 = (0.11970735332961345, 0.0, 0.9210643884231724)
- (n_α, n_β) = (1.0, 0.001), (σ_αα, σ_αβ, σ_ββ) = (0.5, 0.0001, 1.0e-6), (τ_α, τ_β) = (5.0, 0.001); rel. diff 2.1e-13:
  v2rho2 = (−0.03899100605743951, 0.0, −19.635307915425045)
  v2rhosigma = (0.006934178709982396, 0.0, 0.0, 0.0, 0.0, −7799.810512437025)
  v2rhotau = (−0.04599116054304009, 0.0, 0.0, 2.11510261849983)
  v2sigma2 = (9.621431538353818e-5, 0.0, 0.0, 0.0, 0.0, 3.2518540630500675e6)
  v2sigmatau = (−0.0005583236029025074, 0.0, 0.0, 0.0, 0.0, 138.89199419229786)
  v2tau2 = (0.005611152707860634, 0.0, −1.6294788218254215)
