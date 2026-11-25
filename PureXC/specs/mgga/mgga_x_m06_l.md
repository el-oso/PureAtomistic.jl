# mgga_x_m06_l: Minnesota M06-L exchange

## 1. Identifier

- Libxc identifier `mgga_x_m06_l`, number 203 (Libxc name "Minnesota M06-L exchange
  functional").
- Family meta-GGA, kind exchange. No Laplacian dependence.
- Spin cases: spin-restricted (inputs n, σ, τ) and spin-polarized (inputs n_α, n_β, σ_αα,
  σ_αβ, σ_ββ, τ_α, τ_β).
- Used with `mgga/mgga_c_m06_l.md` as the M06-L functional (the program's method `m06l`
  combines Libxc 203 and 233, each with weight 1 and no exact exchange).

## 2. References

- [M06L] Y. Zhao and D. G. Truhlar, J. Chem. Phys. 125, 194101 (2006),
  doi:10.1063/1.2370993. Read for this spec (author copy with a handwritten correction,
  comp.chem.umn.edu/openmolcas/759corM06-L.pdf): Eqs. (1)–(11), (19) and Table I.
- [VS98] T. Van Voorhis and G. E. Scuseria, J. Chem. Phys. 109, 400 (1998),
  doi:10.1063/1.476577. Source of the form of h (Eq. (5) of [M06L]) and of α_x.
  **Not read** (no accessible copy); the value of α_x below comes from Libxc.
- [M06] Y. Zhao and D. G. Truhlar, Theor. Chem. Acc. 120, 215 (2008),
  doi:10.1007/s00214-007-0310-x. Second reference that Libxc lists for the M06 family.
  **Not read** (the publisher's page requires a login); see section 8 on the definition of z.
- [PBE] through `gga/gga_x_pbe.md`; LSDA exchange through `lda/lda_x.md`.

## 3. Variables and units

Hartree atomic units. All variables below are per spin channel σ ∈ {α, β}.

| symbol | meaning | unit |
|---|---|---|
| n_σ | spin density | bohr⁻³ |
| σ_σσ = ∇n_σ·∇n_σ | contracted spin-density gradient (Libxc input) | bohr⁻⁸ |
| τ_σ = ½ Σ_i \|∇ψ_iσ\|² | spin kinetic energy density, **with** the factor ½ (Libxc's convention; Libxc input) | hartree bohr⁻³ |
| x_σ² = σ_σσ / n_σ^{8/3} | squared reduced spin gradient, [M06L] Eq. (1) | — |
| t̃_σ = τ_σ / n_σ^{5/3} | reduced kinetic energy density (Libxc convention) | — |
| C_F = (3/5)(6π²)^{2/3} | [M06L] Eq. (3) | — |
| z_σ = 2 t̃_σ − C_F | [M06L] Eq. (3) with the kinetic energy density **without** ½ (section 8) | — |
| τ_σ^{LSDA} = (3/10)(6π²)^{2/3} n_σ^{5/3} | [M06L] Eq. (11) | hartree bohr⁻³ |
| t_σ = τ_σ^{LSDA}/τ_σ | [M06L] Eq. (10), with τ_σ in Libxc's convention | — |
| w_σ = (t_σ − 1)/(t_σ + 1) | [M06L] Eq. (9) | — |
| e | exchange energy per volume | hartree bohr⁻³ |

Spin-restricted inputs are totals: n = n_α + n_β, σ = ∇n·∇n, τ = τ_α + τ_β (Libxc's
restricted τ is the total, each channel with the ½). The restricted case is
n_α = n_β = n/2, σ_αα = σ_ββ = σ/4, τ_α = τ_β = τ/2.

Unit of τ: hartree bohr⁻³ (a kinetic energy per volume; numerically bohr⁻⁵ in atomic
units). A caller holding τ' = Σ_i |∇ψ_i|² (without ½) passes τ = τ'/2. Libxc's τ is the one
with ½: (E4) with τ^{LSDA} = (3/10)(6π²)^{2/3} n_σ^{5/3}, the uniform-gas value with ½, reproduces
Libxc (section 9), so w = 0 in the uniform gas only for the ½ convention. Libxc's documentation
was not consulted on this. The quantum_engine program passes τ with ½ and a null Laplacian.

Outputs follow Libxc's layout: `zk`; `vrho` (α, β); `vsigma` (αα, αβ, ββ); `vtau` (α, β);
`v2rho2` (αα, αβ, ββ); `v2rhosigma` (α-αα, α-αβ, α-ββ, β-αα, β-αβ, β-ββ); `v2rhotau`
(α-α, α-β, β-α, β-β); `v2sigma2` (αα-αα, αα-αβ, αα-ββ, αβ-αβ, αβ-ββ, ββ-ββ); `v2sigmatau`
(αα-α, αα-β, αβ-α, αβ-β, ββ-α, ββ-β); `v2tau2` (αα, αβ, ββ). Restricted: one entry each,
derivatives with respect to n, σ and τ. No Laplacian outputs (Libxc reports none for this
functional).

## 4. Equations

(E1) Exchange energy, [M06L] Eq. (6), with the sign of Eq. (7) corrected (section 8):

    E_x = Σ_σ ∫ d³r [ e_σ^{PBE}(n_σ, σ_σσ) f(w_σ) + e_σ^{LSDA}(n_σ) h_x(x_σ², z_σ) ]

(E2) Per-channel LSDA exchange, [M06L] Eq. (7) with the minus sign:

    e_σ^{LSDA} = −(3/2)(3/(4π))^{1/3} n_σ^{4/3} = −(3/4)(6/π)^{1/3} n_σ^{4/3}

This is the per-channel term of `lda/lda_x.md`.

(E3) Per-channel PBE exchange (the "exchange energy density of the PBE exchange model" in
[M06L] after Eq. (6)), by the spin scaling of `gga/gga_x_pbe.md` (E4):

    e_σ^{PBE} = e_σ^{LSDA} F_x(s_σ),   s_σ² = σ_σσ / (4 (6π²)^{2/3} n_σ^{8/3}) = x_σ² / (4 (6π²)^{2/3})
    F_x(s) = 1 + κ μ s² / (κ + μ s²)

with κ and μ of `gga/gga_x_pbe.md` (section 5).

(E4) Kinetic-energy enhancement factor, [M06L] Eqs. (8)–(11):

    f(w) = Σ_{i=0}^{11} a_i w^i
    w_σ = (τ_σ^{LSDA} − τ_σ) / (τ_σ^{LSDA} + τ_σ) = (K − t̃_σ) / (K + t̃_σ),   K = (3/10)(6π²)^{2/3} = C_F/2

(the second form is (t − 1)/(t + 1) multiplied through by τ_σ; it is the form to use, since it
is finite at τ_σ = 0).

(E5) VS98 function, [M06L] Eqs. (4)–(5) with d₅ = 0 for exchange (text after Eq. (6)):

    γ(x², z) = 1 + α_x (x² + z)
    h_x(x², z) = d₀/γ + (d₁ x² + d₂ z)/γ² + (d₃ x⁴ + d₄ x² z + d₅ z²)/γ³

(E6) Energy density:

    polarized:   e = Σ_σ e_σ^{LSDA}(n_σ) [ F_x(s_σ) f(w_σ) + h_x(x_σ², z_σ) ]
    restricted:  e(n, σ, τ) = 2 e_α(n/2, σ/4, τ/2)

The energy does not depend on σ_αβ: Libxc reports vsigma_αβ = 0 and zero for every second
derivative involving σ_αβ.

Uniform-gas limit: at x = 0 and τ_σ = τ_σ^{LSDA} (t̃ = K, so w = 0 and z = 0), F_x = 1,
f = a₀ and h_x = d₀, so e = e^{LSDA} by the constraint a₀ + d₀ = 1 ([M06L] Eq. (19);
0.3987756 + 0.6012244 = 1 exactly in decimal).

Forms for automatic differentiation (all derivatives in PureXC are taken by AD of the formula
as written, so the form matters at the extremes):

- Evaluate each channel in its own variables (n_σ, σ_σσ, τ_σ), never through n and ζ.
  Libxc forms the channel through a rounded ζ; its minority-channel outputs then carry a
  relative error of order eps·n/n_σ (section 7, Libxc behavior). With the channel's own
  variables, the Float64 AD values agree with the 256-bit BigFloat values to 3.9e-11
  relative at worst over n ∈ [1e-10, 1e3], s ∈ [0, 100], τ from τ_W to τ_W + 10⁴ τ^{LSDA}
  (measured); that worst case is the conditioning of f (section 7, Limits), not a form issue.
- Use w = (K − t̃)/(K + t̃) (E4): its derivative has no cancellation.
- z = 2 t̃ − C_F is formed as written; h_x is smooth in z, so the absolute rounding of z near
  the uniform gas does not amplify.

## 5. Constants

| constant | value | source | status |
|---|---|---|---|
| a₀ … a₁₁ | 0.3987756, 0.2548219, 0.3923994, −2.103655, −6.302147, 10.97615, 30.97273, −23.18489, −56.73480, 21.60364, 34.21814, −9.049762 | [M06L] Table I (printed as 3.987756E−01 … −9.049762E+00); Libxc API `_a0`…`_a11` (identical) | paper |
| d₀ … d₅ | 0.6012244, 0.004748822, −0.008635108, −9.308062e−6, 4.482811e−5, 0 | [M06L] Table I (d₀ "determined by a constraint", Eq. (19)); d₅ = 0 from the text after Eq. (6); Libxc API `_d0`…`_d5` (identical) | paper |
| α_x | 0.00186726 | [M06L] says it is taken from [VS98] and does not print it; Libxc's API does not report it; value read in Libxc's source and confirmed by the agreement of section 9 | checked against Libxc |
| κ | 0.804 | [PBE] via `gga/gga_x_pbe.md` | paper |
| μ | 0.2195149727645171 | `gga/gga_x_pbe.md` (Libxc's PBE value); [M06L] names PBE exchange without parameters | checked against Libxc |
| C_F | (3/5)(6π²)^{2/3} = 9.115599744691194… | [M06L] Eq. (3) | paper |
| K | (3/10)(6π²)^{2/3} = 4.557799872345597… | [M06L] Eq. (11) | paper |
| (3/4)(6/π)^{1/3} | 0.9305257363491000… | [M06L] Eq. (7) (as (3/2)(3/(4π))^{1/3}) | paper |

On μ: with the paper's PBE value μ = 0.21951 the restricted zk differs from Libxc by up to
2.3e-6 relative (measured at four points); with μ = 0.2195149727645171 by ≤ 1.3e-15. On α_x:
no other value was tried beyond confirming that the stated value reproduces Libxc to
7e-15 in zk.

## 6. Building blocks

- `lda/lda_x.md`: e_σ^{LSDA} (E2).
- `gga/gga_x_pbe.md`: F_x(s), κ, μ and the per-channel s_σ (E3). Its thresholds rule does
  not apply here; section 7 is this functional's rule.
- `hyb/hyb_mgga_x_m06_2x.md` (E2)–(E5): the PBE channel term, f(w) = Σ a_i w^i, the form of
  w_σ = (τ_σ^{LSDA} − τ_σ)/(τ_σ^{LSDA} + τ_σ) with its rationale, and the restricted halving.
  M06-L uses 12 coefficients a₀ … a₁₁ and adds the VS98 term h_x.
- The VS98 function h (E5) is shared with `mgga/mgga_c_m06_l.md` (there with d₅ = 0 as
  well, and with α_ss, α_ab).

## 7. Domain, thresholds and limits

Domain: n_α, n_β ≥ 0, σ_αα, σ_ββ ≥ 0, τ_α, τ_β ≥ 0 (restricted n, σ, τ ≥ 0). A negative or
non-finite input is a caller error (design: throws), as is σ_αβ² > σ_αα σ_ββ beyond a
rounding bound. γ has no zero in the domain: τ ≥ 0 gives z ≥ −C_F, so γ ≥ 1 − α_x C_F =
0.98298 > 0.

### PureXC rule

Parameters, defaults as Libxc 7.0.0 reports them for this functional: density threshold
n_thr = 1e-15; gradient threshold σ_thr = 1.0000000000000027e-20; kinetic-energy threshold
τ_thr = 1e-20. Applied as follows (application checked against Libxc, see below):

1. Each spin channel is treated separately: a channel with n_σ ≤ n_thr contributes zero to e
   and to every derivative. Restricted input is n_α = n_β = n/2, so its energy is zero for
   n ≤ 2 n_thr.
2. Otherwise, in that channel, τ_σ is raised to max(τ_σ, τ_thr) (the threshold itself, not
   its square), then σ_σσ is raised to max(σ_σσ, σ_thr²) (the **square**,
   1.0000000000000054e-40) and then lowered to min(σ_σσ, 8 n_σ τ_σ) with the raised τ_σ.
   Restricted: the same three steps on the totals, τ := max(τ, τ_thr),
   σ := min(max(σ, σ_thr²), 8 n τ), before the halving of (E6).
3. Every derivative is taken at the raised or lowered values, as partial derivatives of
   (E6) there: the dependence of the lowered σ on n and τ is not differentiated.
4. Energy output: with e_r the sum of the channel contributions and
   n_r = max(n_α, n_thr) + max(n_β, n_thr), the energy output is e = n·e_r/n_r with the
   caller's n, so that e/n equals Libxc's zk (Libxc divides by n_r; measured below). The
   derivatives are those of e_r. Restricted: n_r = n and e = e_r. This follows the
   convention of `gga/gga_c_pbe.md` rule 2.

The lowering in step 2 enforces τ_σ ≥ τ_σ^W = σ_σσ/(8 n_σ) by changing σ, not τ (measured
below). It never changes a physical input, for which τ_σ ≥ τ_σ^W holds.

The design's note "τ is raised to the von Weizsäcker bound" does not describe Libxc for this
functional: σ is lowered, τ is not raised (measured, Libxc behavior bullet for rule 2).

### Libxc behavior (information; checked against Libxc 7.0.0 outputs)

- Rule 1: unpolarized zk = 0 for n ∈ {0.999, 1.0, 1.001, 1.999, 2.0} × 1e-15 (σ = 0,
  τ = τ^{LSDA}(n)); n = 2.001e-15 gives zk = −4.112701667664271e-5. Polarized with
  n_α = n_β: zk = 0 at 0.9995e-15, nonzero at 1.0005e-15. Polarized (n_α, n_β) = (0.01, 0),
  (0.01, 5e-16), (0.01, 1e-15) with σ = (1e-3, 0, 0), τ = (0.05, 0) give identical outputs
  (zk = −0.4213577709985715, vrho_β = 1.0447181794534963e-16, vsigma_ββ = vtau_β = 0, and
  v2rho2_αβ, v2rho2_ββ of order 1e-14, zero up to rounding); at n_β = 1.0000001e-15 the
  channel is evaluated (vrho_β = −5.451373527660098e-5, vtau_β = −0.01569979881243485).
- Rule 2: unpolarized n = 3e-15, τ = τ^{LSDA}: σ ∈ {0, 0.5, 1.0} × σ_thr² give identical
  outputs (zk = −4.6701215050338254e-5, vsigma = −4.328460809547464e17), 1.5 σ_thr² differs.
  n = 1e-14, σ = 0: τ ∈ {0, 0.5e-20, 1e-20} give identical outputs
  (zk = −6.368470359069498e-5, vtau = −6.381472174050798), 1.5e-20 differs. n = 0.1,
  τ = 0.05 (8nτ = 0.04): σ ∈ {0.04, 0.05, 0.1} give identical outputs
  (zk = −0.40111857464349543, vsigma = −0.08820313032793092, vtau = 0.13238612442744063);
  the same per channel in the polarized case. The derivatives there are those at σ = 8nτ
  (rule 3). The equations under rules 1–3 reproduce Libxc at orders 0–2 to ≤ 1.7e-14 at the
  lowered-σ points and to ≤ 3.7e-11 at the floor points (n = 2.001e-15 to 1e-14).
- Rule 4: polarized (1e-10, 0) with σ_αα and τ_α at their floors gives
  zk = −0.0009191697160613643 = e_r/(n + 1e-15), not e_r/n (−0.0009191789077585322).
- ζ threshold: Libxc's API reports zeta_threshold 2.220446049250313e-16 = ε_ζ. Libxc's outputs behave as if it formed a
  channel from n and ζ and, for 1 − ζ below ε_ζ, treated the minority channel as having the
  density ε_ζ n/2 (inferred from the switch point measured below; the source was not read on
  this). When ε_ζ n/2 > n_thr, i.e. n > 2 n_thr/ε_ζ ≈ 9.007, a minority channel
  with n_β ≤ ε_ζ n/2 is then evaluated, and vrho_β takes a value close to vrho_α instead of
  the channel's own derivative. Measured with σ = (100, 0, 0), τ = (500, 0): n_α = 1000,
  n_β ∈ {0, 1e-16, 1e-15} gives vrho_β = −25.651220162229173 (n_α = 20: −3.570951075455604),
  while n_β = 1.12e-13 (above ε_ζ n/2 = 1.11e-13) gives vrho_β = −6.86e-5; at n_α = 5
  (below 9.007) n_β = 0 gives vrho_β = 1.3e-16. PureXC does not copy this: rule 1 makes such
  a channel zero, and above n_thr the channel is evaluated with its own n_β.
  The band where Libxc and the rule differ is therefore not a one-rounding neighborhood of
  1 − ζ = ε_ζ but the whole region: polarized input with n > 2 n_thr/ε_ζ ≈ 9.007 and
  n_β ≤ ε_ζ n/2, including the exactly fully polarized points n_β = 0, which the oracle grid
  contains (the same with α and β exchanged). There Libxc's vrho_β, v2rho2_αβ, v2rho2_ββ,
  v2rhotau β-α (∂²/∂n_β∂τ_α) and v2rhosigma β-αα (∂²/∂n_β∂σ_αα) are nonzero, while rule 1
  gives exactly zero for every β derivative; zk and the α fields agree (zk and vrho_α to
  ≤ 3.4e-16 relative against the BigFloat value at n_α = 1000, 20, 10). Row that shows it,
  (n_α, n_β) = (1000, 0), σ = (100, 0, 0), τ = (500, 0): Libxc gives
  vrho_β = −25.651220162229173, v2rho2_αβ = −0.009908043528598153,
  v2rho2_ββ = −0.008550406720743057, v2rhotau β-α = 0.0016291644862006913,
  v2rhosigma β-αα = −9.899205634251612e-10, all zero under rule 1 (n_α = 20: vrho_β =
  −3.570951075455604; n_α = 10: −2.223872241221947; identical outputs at n_β = 1e-16). At
  n_α = 9 and 5 Libxc's β fields are rounding noise (≤ 4.2e-16 in vrho_β), as rule 1 says.
  The Libxc comparison excludes these β-derivative entries over this band and counts them
  with the known differences (`KNOWN_COUNT`); they are still compared with rules 1–4 in
  BigFloat.
- Rounded channel density: for small n_β/n Libxc's minority-channel derivatives differ from
  the BigFloat value of (E6) by a relative amount bounded by about eps·n/n_β (measured,
  σ_ββ and τ_β scaled with n_β: vsigma_ββ 4.1e-4 at (0.01, 2e-15), 1.1e-3 at (1, 2e-15),
  3.6e-6 at (0.01, 2e-13), 1.1e-7 at (1, 2e-10); zk is unaffected). This is consistent with
  Libxc forming n_β from a rounded ζ; the mechanism was not checked further. PureXC uses
  the channel's own variables (section 4).
- σ_αβ: Libxc clamps it (see `gga/gga_c_pbe.md`); this functional does not depend on it.

### Limits

- Uniform gas (x = 0, τ = τ^{LSDA}): e = e^{LSDA} (section 4).
- τ_σ → ∞ at fixed n_σ, σ_σσ: w → −1, f → f(−1) = Σ (−1)^i a_i = 4.4487931, and h_x → 0
  (like 1/z), so e_σ → e_σ^{LSDA} F_x(s_σ) · 4.4487931.
- τ_σ → 0 (only with σ_σσ → 0, by rule 2): w → 1, f → f(1) = Σ a_i = 1.4414029; at the
  floors (σ = 0, τ = 0 in the restricted input) the outputs are finite (section 9, last
  restricted row).
- s → ∞: F_x → 1 + κ; h_x → 0 (like 1/x²).
- Conditioning of f: Σ|a_i||w|^i / |f(w)| reaches 524 at w ≈ 0.8995 (f has its minimum
  0.15876 at w ≈ 0.886, no zero on [−1, 1]), 136 at w = 1 and 44 at w = −1; any Float64
  evaluation of (E4) can lose that factor. Measured largest difference between Libxc and
  the BigFloat value on the grid of section 9: 4.5e-11 (v2tau2).
- As a channel empties, its derivatives grow like powers of 1/n_σ: measured Libxc
  vsigma_ββ = −5.9e17, v2tau2_ββ = 2.4e19 at (n_α, n_β) = (0.01, 2e-15), σ = (1e-3, 0, 0),
  τ = (0.05, 0) raised to the floors.

## 8. Known misprints and ambiguities

- [M06L] Eq. (7) prints ε_Xσ^{LSDA} = +(3/2)(3/(4π))^{1/3} n_σ^{4/3}; the LSDA exchange
  energy is negative. Resolved by the minus sign (E2): with it, (E6) reproduces Libxc's zk and first and second derivatives
  (settled by Libxc's outputs, section 9; checked against Libxc).
- Kinetic energy density convention. [M06L] Eq. (2) defines τ_σ with the factor ½, and
  Eqs. (10)–(11) use it consistently (τ^{LSDA} has 3/10). But Eq. (3),
  z_σ = τ_σ/n_σ^{5/3} − C_F with C_F = (3/5)(6π²)^{2/3}, vanishes in the uniform gas only
  for τ without ½, and the constraint a₀ + d₀ = 1 (Eq. (19)) requires z = 0 there. Resolved:
  z_σ = 2τ_σ/n_σ^{5/3} − C_F with Libxc's τ (with ½), and w from Eqs. (9)–(11) with the
  same τ. Settled by Libxc's outputs: z_σ = τ_σ/n_σ^{5/3} − K (the other reading of the
  printed equations) differs from Libxc by 1.4e-2 to 7.7e-2 in zk at four restricted
  points, (E6) by ≤ 1.3e-15 (checked against Libxc). [M06] may define z with the factor 2; it was not read.
- α_x is not printed in [M06L] (taken from [VS98]); the value is from Libxc (section 5).
- "Perdew-Burte-Ernzerhof" after Eq. (6) is a typo for Perdew–Burke–Ernzerhof; [M06L] gives
  no PBE parameters, and κ, μ are those of `gga/gga_x_pbe.md` (μ settled by outputs,
  section 5).

## 9. Libxc oracle

- Identifier `mgga_x_m06_l` (number 203), Libxc 7.0.0 through Libxc.jl, `n_spin = 1` and
  `2`; call with `tau` (Libxc convention, with ½) and a zero `lapl` array (not used).
- Flags: exc, vxc, fxc, enforce_fhc, needs_tau, dim3 (no needs_laplacian). Supported
  derivatives [0, 1, 2].
- External parameters reported by the API: `_a0` … `_a11` = 0.3987756, 0.2548219,
  0.3923994, −2.103655, −6.302147, 10.97615, 30.97273, −23.18489, −56.7348, 21.60364,
  34.21814, −9.049762; `_d0` … `_d5` = 0.6012244, 0.004748822, −0.008635108, −9.308062e−6,
  4.482811e−5, 0.0. α_x, κ and μ are not reported.
- Thresholds reported by the API: dens_threshold 1.0e-15, sigma_threshold
  1.0000000000000027e-20, tau_threshold 1.0e-20, zeta_threshold 2.220446049250313e-16.

Agreement of (E1)–(E6), evaluated in 256-bit BigFloat with derivatives by nested ForwardDiff,
with Libxc in Float64 (orders 0–2). Grid A (no thresholds active): n log-spaced over
[1e-6, 1e3] (10 points), per-channel s ∈ {0.01, 0.3, 1, 3}, τ_σ = τ_σ^W + a τ_σ^{LSDA} with
a ∈ {0, 0.5, 1, 3}, ζ ∈ {0, 0.25, −0.6, 0.95}: largest relative difference, restricted:
7.1e-15 (zk), 1.0e-12 (vrho), 1.7e-13 (vsigma), 1.3e-13 (vtau), 5.3e-12 (v2rho2), 5.1e-14
(v2rhosigma), 1.0e-11 (v2rhotau), 4.8e-15 (v2sigma2), 5.8e-14 (v2sigmatau), 3.4e-11
(v2tau2); polarized: 6.6e-15, 1.1e-12, 2.2e-13, 1.2e-13, 9.7e-12, 8.0e-14, 1.1e-11, 9.0e-15,
5.2e-14, 4.5e-11. Grid B (rule of section 7 applied to the reference): n log-spaced over
[1e-10, 1e3] (14 points), s ∈ {0, 0.01, 0.3, 1, 3, 10}, a ∈ {0, 0.5, 1, 3, 9}: restricted
3.6e-11; polarized with ζ ∈ {0.25, −0.6, 0.95}: 4.5e-11; ζ = 1 with n < 9: largest 1.0e-5, in zk at n = 1e-10
(= n_thr/n: rule 4 was not applied to the reference in that measurement); ζ = 1 with
n > 9: the known difference of section 7 (vrho_β).

Reference values (Libxc 7.0.0, Float64; last column: largest relative difference of the
equations in BigFloat, under the rule of section 7, from the Libxc values in the row at
orders 0–2):

| input | zk; vrho; vsigma; vtau | rel. diff |
|---|---|---|
| n = 1.0e-6, σ = 1.0e-14, τ = 2.0e-9 | −0.007930178888952375; −0.007965738720608328; −171400.80344423532; 0.5888564881554217 | 4.3e-13 |
| n = 0.01, σ = 0.001, τ = 0.02 | −0.2521309493652404; 0.09979156757168631; −0.33589091068897653; −0.1039185771624822 | 7.3e-13 |
| n = 1.0, σ = 0.5, τ = 3.0 | −0.7346032357988115; −1.2299883159767782; −0.005889474960234238; 0.05167399363840167 | 4.9e-16 |
| n = 100.0, σ = 1.0e4, τ = 7000.0 | −3.341959888374017; −5.560127844007577; −1.285059089464891e-5; 0.009493784146406805 | 3.3e-16 |
| n = 1.0, σ = 0, τ = 0 (floors) | −1.5764550682719491; −2.1019400910292654; −0.009636727390076932; 16.040046932480262 | 3.2e-15 |
| (n_α, n_β) = (0.3, 0.1), (σ_αα, σ_αβ, σ_ββ) = (0.02, 0.005, 0.01), (τ_α, τ_β) = (0.5, 0.2) | −0.5850496810592255; −1.0698418857461272, −0.6493795574467093; −0.02328672049867914, 0.0, −0.1039020803019261; 0.07384230451651154, 0.04902435512343022 | 1.3e-14 |
| (1.0, 0.001), (0.5, 1e-4, 1e-6), (2.0, 1e-3) | −1.017663619716415; −1.4313942997152718, 0.1570034682258655; −0.004512557043316385, 0.0, −53.298907715693815; 0.02380724340137658, −0.12181183643258411 | 2.2e-12 |
