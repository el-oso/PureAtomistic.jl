# mgga_c_m06_2x: M06-2X meta-GGA correlation

## 1. Identifier

- Libxc identifier `mgga_c_m06_2x`, number 236 (`XC_MGGA_C_M06_2X` in `xc_funcs.h`,
  "Minnesota M06-2X correlation functional").
- Family meta-GGA, kind correlation.
- The correlation part of M06-2X. The exchange part, with the exact-exchange fraction 0.54,
  is `hyb/hyb_mgga_x_m06_2x.md` (Libxc 450); the quantum_engine method `m062x` sums 450 and
  236 and adds 0.54 E_x^HF.
- Spin cases: spin-restricted (inputs n, σ, τ) and spin-polarized (inputs n_α, n_β, σ_αα,
  σ_αβ, σ_ββ, τ_α, τ_β). No Laplacian input.

## 2. References

- [M06] Y. Zhao and D. G. Truhlar, Theor. Chem. Acc. 120, 215 (2008),
  doi:10.1007/s00214-007-0310-x. Read (published PDF). Sec. 3.1, Eqs. (1)–(5): x_σ, τ_σ,
  z_σ, C_F, γ and h; Sec. 4.2, Eqs. (12)–(18): the correlation form; Sec. 4.4, Eqs. (21)–(22):
  the uniform-gas constraints; Table 2: the M06-2X parameters. Sec. 4.2 states that the form is
  that of M06-L. The only reference Libxc's API reports.
- [M06-E] Erratum, Theor. Chem. Acc. 119, 525 (2008), doi:10.1007/s00214-007-0401-8. Not read
  (download blocked); reported to correct two columns of Table 7 only.
- [M06-L] Y. Zhao and D. G. Truhlar, J. Chem. Phys. 125, 194101 (2006),
  doi:10.1063/1.2370993. Read (a copy with the authors' handwritten corrections). Sec. IV.B,
  Eqs. (12)–(21): the same correlation form; used to cross-check and for section 8.
- [VSXC] T. Van Voorhis and G. E. Scuseria, J. Chem. Phys. 109, 400 (1998). Cited by [M06] and
  [M06-L] as the source of α_Cαβ and α_Cσσ ("taken from other previous work [21]"). **Not
  read**; the two values come from Libxc's API (section 5).
- [Stoll] H. Stoll, C. M. E. Pavlidou, H. Preuss, Theor. Chim. Acta 49, 143 (1978), cited by
  [M06] (Ref. 90) for the split of the uniform-gas correlation into parallel- and
  antiparallel-spin parts. Not read; the split used is (E8), checked against Libxc.
- [PW92] Perdew–Wang 1992 correlation, as in `lda/lda_c_pw.md` and `lda/lda_c_pw_mod.md`.

## 3. Variables and units

Hartree atomic units.

| symbol | meaning | unit |
|---|---|---|
| n_α, n_β, n = n_α + n_β | spin and total densities ([M06] writes ρ_σ) | bohr⁻³ |
| σ_αα, σ_αβ, σ_ββ; σ | contracted gradients (Libxc's inputs); restricted σ = ∇n·∇n | bohr⁻⁸ |
| τ_σ = ½ Σ_i^occ \|∇ψ_iσ\|² | kinetic energy density of spin σ, [M06] Eq. (2) | hartree bohr⁻³ |
| τ = τ_α + τ_β | restricted input | hartree bohr⁻³ |
| x_σ² = σ_σσ / n_σ^{8/3} | squared reduced spin gradient, [M06] Eq. (1) squared | — |
| x_αβ² = x_α² + x_β² | [M06] after Eq. (13) | — |
| C_F = (3/5)(6π²)^{2/3} | [M06] Eq. (3) | — |
| z_σ = 2 τ_σ / n_σ^{5/3} − C_F | [M06] Eq. (3) | — |
| z_αβ = z_α + z_β | [M06] after Eq. (13) | — |
| τ^W_σ = σ_σσ / (8 n_σ) | von Weizsäcker kinetic energy density of spin σ | hartree bohr⁻³ |
| t_σ = τ_σ / n_σ^{5/3} | used only in the Libxc factor F_σ of (E4) | — |
| e | correlation energy per volume | hartree bohr⁻³ |

Only x_σ² occurs; it is formed from σ_σσ directly (no square root).

**τ convention.** τ_σ includes the factor ½ ([M06] Eq. (2)), and z_σ carries the
compensating factor 2 ([M06] Eq. (3)), so z_σ = 0 at the uniform gas (τ_σ = (3/10)(6π²)^{2/3}
n_σ^{5/3}). Libxc's `tau` input uses the same convention (½ included; restricted: the total
τ_α + τ_β). Checked against Libxc outputs: with τ as defined here the equations reproduce Libxc
to ≤ 6.4e-14 in zk (section 9), and the exchange partner gives w = 0 exactly at this τ
(`hyb/hyb_mgga_x_m06_2x.md`, section 3). A caller holding Σ_i |∇ψ_i|² must halve it.

**Outputs**: Libxc's meta-GGA layout, as in `hyb/hyb_mgga_x_m06_2x.md` section 3. The energy
does not depend on σ_αβ: vsigma_αβ and every second derivative involving σ_αβ are zero (Libxc
returns exact zeros there). It depends on both τ_α and τ_β jointly through z_αβ, so
v2tau2_αβ and the cross entries of v2rhotau and v2sigmatau are nonzero.

## 4. Equations

(E1) Total, [M06] Eq. (17):

    E_c = E_c^{αβ} + E_c^{αα} + E_c^{ββ}

(E2) Opposite-spin part, [M06] Eq. (12):

    E_c^{αβ} = ∫ e^UEG_αβ [ g_αβ(x_αβ²) + h(α_Cαβ, d_Cαβ; x_αβ², z_αβ) ] dr

(E3) [M06] Eq. (13), n = 4 (Table 2 lists c_Cαβ,0 … c_Cαβ,4):

    g_αβ = Σ_{i=0}^{4} c_Cαβ,i u_αβ^i,    u_αβ = γ_Cαβ x_αβ² / (1 + γ_Cαβ x_αβ²)

(E4) Same-spin part, σ = α, β, [M06] Eq. (14), with one factor added by Libxc:

    E_c^{σσ} = ∫ e^UEG_σσ [ g_σσ(x_σ²) D_σ F_σ + h(α_Cσσ, d_Cσσ; x_σ², z_σ) D_σ ] dr

[M06] has F_σ ≡ 1. Libxc multiplies the g_σσ term only (not the h term) by

    F_σ = 1 − exp(−4 t_σ² / c_D²),    c_D = 1e-10 (Libxc parameter `_Fermi_D_cnst`)

with t_σ = τ_σ / n_σ^{5/3}. Checked against Libxc: with `_Fermi_D_cnst` set to 10 and to 3
through `xc_func_set_ext_params`, the model with F_σ on the g term only reproduces Libxc to
≤ 9.8e-14 in zk and ≤ 6.8e-13 in vtau over the grid of section 9, and F_σ on both terms differs by up to
1.39 in zk and 1.97 in vtau (probe "fermi"). With the default c_D, F_σ = 1 in Float64 for
t_σ ≥ 3.2e-10 (4 t²/c_D² ≥ 40 gives exp(−40) ≈ 4e-18); it matters only below that, that is
τ_σ ≪ n_σ^{5/3}, which after the floors of section 7 occurs only at σ_σσ ≈ 0 and τ_σ ≈ 0
(measured in section 7). Form to use: F_σ = −expm1(−4 t_σ²/c_D²). Libxc's parameter
description cites doi:10.1063/1.2800011 ("Constant for the correction term similar to
10.1063/1.2800011"); that paper was not read.

(E5) [M06] Eq. (15):

    g_σσ = Σ_{i=0}^{4} c_Cσσ,i u_σ^i,    u_σ = γ_Cσσ x_σ² / (1 + γ_Cσσ x_σ²)

(E6) The VSXC-type function, [M06] Eqs. (4)–(5), written for a generic pair (X², Z):

    γ = 1 + α (X² + Z)
    h(α, d; X², Z) = d₀/γ + (d₁ X² + d₂ Z)/γ² + (d₃ X⁴ + d₄ X² Z + d₅ Z²)/γ³

with (α, d) = (α_Cαβ, d_Cαβ) and (X², Z) = (x_αβ², z_αβ) in (E2), and (α_Cσσ, d_Cσσ),
(x_σ², z_σ) in (E4). d₅ = 0 for both (section 5).

(E7) Self-interaction factor, [M06] Eq. (16):

    D_σ = 1 − x_σ² / (4 (z_σ + C_F))

With (E·) of section 3, z_σ + C_F = 2 τ_σ / n_σ^{5/3}, so D_σ = 1 − σ_σσ/(8 n_σ τ_σ) =
(τ_σ − τ^W_σ)/τ_σ. Form to use: D_σ = 1 − σ_σσ/(8 n_σ τ_σ), as `mgga/mgga_c_m06_l.md`
(F3). Not the quotient (8 n_σ τ_σ − σ_σσ)/(8 n_σ τ_σ): automatic differentiation of that
quotient forms ∂D_σ/∂τ_σ as a difference of two terms of size 1/τ_σ that cancel to
σ_σσ/(8 n_σ τ_σ²), with relative error about eps · 8 n_σ τ_σ/σ_σσ, which is large at the
floors of section 7. Measured (probe "dform", Float64 ForwardDiff against 256-bit BigFloat,
restricted, at the values after rules 3–4): at n = 1, σ = τ = 0 (channel values 0.5, 2.5e-33,
5e-21) the quotient gives vtau and v2tau2 0.7e-3 and v2rhotau 1.5e-2 relative off, the form
above ≤ 5.4e-15 in every field; at n = 1e-3, σ = τ = 0 the quotient gives 2.8e-7 in vtau, the
form above ≤ 5.4e-15. At such points ∂D_σ/∂τ_σ is large (σ_σσ/(8 n_σ τ_σ²) = 2.5e7 at
n = 1) and the term e^UEG_σσ h_σσ ∂D_σ/∂τ_σ dominates vtau (reference row of section 9).
After rule 4 of section 7, 0 ≤ D_σ ≤ 1, and D_σ = 0 exactly where σ_σσ was lowered to the
Float64 value of 8 n_σ τ_σ (then σ_σσ/(8 n_σ τ_σ) = 1 exactly, provided 8 n_σ τ_σ is formed
the same way in rule 4 and here; the restricted halvings are exact) ([M06]: "Dσ vanishes for any
one-electron system").

(E8) Uniform-gas energy densities. [M06] says only that e^UEG_αβ and e^UEG_σσ "are the UEG
correlation energy density for the anti-parallel-spin and parallel spin cases" (after
Eq. (16), citing [Stoll]); [M06-L] adds that "they can be extracted from the total UEG
correlation energy density". The parametrization and the split are checked against Libxc
(its API reports one internal component, `lda_c_pw_mod`, id 13; outputs agree, section 9):

    e^UEG_σσ = n_σ ε_c(r_s(n_σ), 1) = n_σ G(r_s(n_σ); set 1)
    e^UEG_αβ = n ε_c(r_s(n), ζ) − e^UEG_αα − e^UEG_ββ

with r_s(m) = (3/(4π m))^{1/3}, ζ = (n_α − n_β)/n, ε_c(r_s, ζ) the PW92 correlation energy
per electron of `lda/lda_c_pw.md` (E1)–(E4) with the constants of `lda/lda_c_pw_mod.md`, and
G(·; set 1) its fully polarized fit. e^UEG_σσ is the fully polarized gas at the density of
one channel, formed from n_σ directly (not from (1 ± ζ) n/2). In ε_c(r_s(n), ζ), 1 ± ζ is
formed as u₊ = 2n_α/n, u₋ = 2n_β/n and 1 − ζ⁴ as u₊u₋(1 + ζ²), as `lda/lda_c_pw.md` rule 3
states. e^UEG_αβ = 0 exactly when one channel is empty.

(E9) Accurate form of e^UEG_αβ for a nearly empty channel. The subtraction in (E8) cancels as
n_min/n_max → 0: e^UEG_αβ = O(n_min) while each term is O(n_max). Measured (probe "acc"): the
plain subtraction in Float64 (with exact u± forms) is 1.2e-6 relative from the BigFloat value
at (n_α, n_β) = (0.01, 1e-12), 8.8e-11 at (0.01, 1e-8), 9.9e-6 at (100, 1e-9), 1.5e-11 at
(1, 1e-6). Since vsigma_σσ, vtau_σ and their derivatives for the minority channel are
proportional to e^UEG_αβ, this error reaches them directly. The following identity has no
such cancellation. Let a be the majority channel and b the minority (n_b ≤ n_a), u_b = 2n_b/n,
ε₀ = G(r_s; set 0), ε₁ = G(r_s; set 1), α_c = −G(r_s; set 2), f''(0) as in
`lda/lda_c_pw_mod.md`, all at r_s = r_s(n), and c = 2^{4/3} − 2:

    1 − f(ζ) = [ −2^{4/3} expm1( (4/3) log1p(−u_b/2) ) − u_b^{4/3} ] / c
    1 − f ζ⁴ = (1 − f) + f · u₊u₋(1 + ζ²)
    A = n [ (ε₀ − ε₁)(1 − f ζ⁴) + α_c f u₊u₋(1 + ζ²) / f''(0) ]          (= n[ε_c(r_s, ζ) − ε₁(r_s)])

    Δ = r_s − r_a = −r_s expm1( (1/3) log1p(n_b/n_a) ),   r_a = r_s(n_a)
    Q(r) = 2A₁ (β₁ r^{1/2} + β₂ r + β₃ r^{3/2} + β₄ r²),   L(r) = ln(1 + 1/Q(r))   (set-1 constants)
    Q(r_s) − Q(r_a) = 2A₁ Δ [ β₁/(√r_s + √r_a) + β₂ + β₃ (r_s + √r_s √r_a + r_a)/(√r_s + √r_a) + β₄ (r_s + r_a) ]
    L(r_s) − L(r_a) = log1p( −(Q(r_s) − Q(r_a)) / (Q(r_s) Q(r_a) (1 + 1/Q(r_a))) )
    ε₁(r_s) − ε₁(r_a) = −2A₁ [ α₁ Δ L(r_s) + (1 + α₁ r_a)(L(r_s) − L(r_a)) ]
    B = n_b ε₁(r_s) + n_a [ε₁(r_s) − ε₁(r_a)]                          (= n ε₁(r_s) − e^UEG_aa)

    e^UEG_αβ = A + B − e^UEG_bb

The first line is 1 − f with u_a = 2 − u_b; the rest are exact rearrangements of (E8) with
p = 1 (r^{p+1} = r²). Measured (probe "acc"): the identity agrees with (E8) to 1e-66 in
256-bit BigFloat at six points from (0.3, 0.1) to (100, 1e-9), and in Float64 it is within
3.4e-15 (0.01, 1e-12), 1.1e-15 (0.01, 1e-8), 8.2e-16 (0.01, 1e-4), 9.1e-16 (0.3, 0.1),
1.1e-15 (1, 1e-6), 6.2e-16 (100, 1e-9) of the BigFloat value. For n_b close to n_a the plain
(E8) is accurate too (2.7e-16 at (0.3, 0.1)); the identity may be used everywhere. Every
function in it (expm1, log1p, √, rational operations) has derivatives of all orders that are
accurate where the value is, so the derivatives obtained by automatic differentiation of this
form inherit its accuracy.

(E10) Energy density, pointwise:

    e = e^UEG_αβ [g_αβ + h_αβ] + Σ_σ e^UEG_σσ [g_σσ D_σ F_σ + h_σσ D_σ]

(E11) Spin-restricted input: n_σ = n/2, σ_σσ = σ/4, τ_σ = τ/2 in (E10) (so ζ = 0,
x_αβ² = 2 x_σ², z_αβ = 2 z_σ). Checked against Libxc outputs (section 9).

## 5. Constants

| constant | value | source | status |
|---|---|---|---|
| γ_Cσσ | 0.06 | [M06] Eq. (18); Libxc `_gamma_ss` | paper |
| γ_Cαβ | 0.0031 | [M06] Eq. (18); Libxc `_gamma_ab` | paper |
| α_Cσσ | 0.00515088 | not printed in [M06] or [M06-L] (cited to [VSXC], not read); Libxc `_alpha_ss` | checked against Libxc |
| α_Cαβ | 0.00304966 | as α_Cσσ; Libxc `_alpha_ab` | checked against Libxc |
| c_Cαβ,0 … 4 | 0.8833596, 33.57972, −70.43548, 49.78271, −18.52891 | [M06] Table 2 (8.833596E-01, 3.357972E+01, −7.043548E+01, 4.978271E+01, −1.852891E+01); Libxc `_cab0..4` | paper |
| c_Cσσ,0 … 4 | 0.3097855, −5.528642, 13.4742, −32.13623, 28.46742 | [M06] Table 2 (3.097855E-01, −5.528642E+00, 1.347420E+01, −3.213623E+01, 2.846742E+01); Libxc `_css0..4` | paper |
| d_Cαβ,0 … 4 | 0.1166404, −0.09120847, −0.06726189, 6.72058e-5, 0.0008448011 | [M06] Table 2 (1.166404E-01, −9.120847E-02, −6.726189E-02, 6.720580E-05, 8.448011E-04); Libxc `_dab0..4` | paper |
| d_Cσσ,0 … 4 | 0.6902145, 0.09847204, 0.2214797, −0.001968264, −0.006775479 | [M06] Table 2 (6.902145E-01, 9.847204E-02, 2.214797E-01, −1.968264E-03, −6.775479E-03); Libxc `_dss0..4` | paper |
| d_Cαβ,5, d_Cσσ,5 | 0 | [M06] Table 2 has no entry for i = 5 (the table stops at i = 4 in these columns); Libxc `_dab5` = `_dss5` = 0 | checked against Libxc |
| c_D (Libxc's Fermi_D_cnst) | 1e-10 | Libxc `_Fermi_D_cnst`; absent from [M06] | checked against Libxc |
| C_F | (3/5)(6π²)^{2/3} = 9.115599744691194… | [M06] Eq. (3) | paper |
| PW92 constants | those of `lda/lda_c_pw_mod.md` (A = 0.0310907, 0.01554535, 0.0168869; f''(0) = 4/(9(2^{1/3} − 1))) | the variant is not named in [M06]/[M06-L]; Libxc internal component id 13 | checked against Libxc |

The decimals of Table 2 and of Libxc's API are identical. Uniform-gas constraints ([M06]
Eqs. (21)–(22), section 8): c_Cαβ,0 + d_Cαβ,0 = 0.8833596 + 0.1166404 = 1 and c_Cσσ,0 +
d_Cσσ,0 = 0.3097855 + 0.6902145 = 1, so at x = 0, z = 0: g + h = 1 in both parts and the
functional reduces to PW92 with D_σ = 1.

On the PW92 variant: the agreement of section 9 (≤ 6.4e-14 in zk) is with `lda_c_pw_mod`.
`lda/lda_c_pw_mod.md` measured that `lda_c_pw` and `lda_c_pw_mod` differ by up to 5.9e-6
relative in zk; that difference was not measured for this functional.

## 6. Building blocks

- `lda/lda_c_pw.md` (formula, ζ forms, rule 3) and `lda/lda_c_pw_mod.md` (constants):
  ε_c(r_s, ζ) and G(·; set k) in (E8)–(E9).
- `hyb/hyb_mgga_x_m06_2x.md`: the exchange partner; same variables and τ convention.

Facts the implementation has to carry:

1. Same-spin and opposite-spin parts are evaluated separately; the opposite-spin part depends
   on both channels at once (x_αβ², z_αβ).
2. The factor F_σ of (E4) multiplies only the g_σσ term.
3. e^UEG_αβ uses (E9) (or an equally accurate form) wherever one channel is much smaller.
4. No parameter is tied to another: c₀ + d₀ = 1 is a property of the published values.
5. D_σ is formed as 1 − σ_σσ/(8 n_σ τ_σ) (E7), F_σ with expm1 (E4).

## 7. Domain, thresholds and limits

Domain: n_α, n_β ≥ 0, σ_αα, σ_ββ ≥ 0, τ_α, τ_β ≥ 0 (restricted: n, σ, τ ≥ 0). Negative or
non-finite input, or σ_αβ² > σ_αα σ_ββ beyond a rounding bound, is a caller error (design:
throws). τ_σ < τ^W_σ is not a caller error; rule 4 handles it.

### PureXC rule

Parameters, defaults as Libxc 7.0.0 reports them for this functional: density threshold
n_thr = 1e-12; gradient threshold σ_thr = 1.0000000000000021e-16; kinetic threshold
τ_thr = 1e-20; ζ threshold ε_ζ = 2.220446049250313e-16. Applied as follows, in this order
(checked against Libxc outputs, below):

1. If the total density n < n_thr (strict), the energy and every derivative are zero
   (polarized: the test is on n_α + n_β).
2. Polarized: each channel density is raised to n_σ' = max(n_σ, n_thr). Restricted: n is
   used as given (n ≥ n_thr by rule 1) and n_σ = n/2.
3. σ_σσ is raised to max(σ_σσ, σ_thr²) = max(σ_σσ, 1.0000000000000042e-32) — the square of
   the reported threshold — and τ_σ to max(τ_σ, τ_thr), not squared. Restricted: the floors
   apply to the totals σ and τ, not to σ/4 and τ/2.
4. Then σ_σσ is lowered to min(σ_σσ, 8 n_σ' τ_σ) (restricted: min(σ, 8 n τ)).
5. The same-spin term of a channel with n_σ' ≤ n_thr is zero, and that channel's e^UEG_σσ
   is taken as zero also where it is subtracted in (E8) (so e^UEG_αβ = n ε_c − e^UEG_aa
   when channel b is cut). Restricted: both same-spin terms are zero for n ≤ 2 n_thr, so for
   n_thr ≤ n ≤ 2 n_thr only the opposite-spin term remains. The opposite-spin term is always
   evaluated, at the values after rules 2–4. Where (E9) is used, for each cut channel σ add
   n_σ' G(r_s(n_σ'); set 1) back to the result of (E9): (E9) subtracts both e^UEG_aa (inside
   B) and e^UEG_bb, so when both channels are cut (polarized n_α, n_β ≤ n_thr, e.g.
   (6e-13, 4e-13); restricted n_thr ≤ n ≤ 2 n_thr) both terms are added back.
6. In ε_c(r_s(n'), ζ) of (E8), rule 3 of `lda/lda_c_pw.md` applies to the factor u_b^{4/3}
   of (E9) (u_b = 2n_b'/n' from the raised channels), which is replaced by ε_ζ^{4/3} when
   u_b < ε_ζ, as `mgga/mgga_c_m06_l.md` rule 4 states. Nothing else depends on ε_ζ: the
   same-spin terms are cut only by rule 5. Since a raised channel is at least n_thr, this
   clause can act only where 2 n_thr / n < ε_ζ, that is n > 9.0e3; no point of the oracle
   grid reaches it. Not decidable against Libxc: at (n_α, n_β) = (2e4, n_β), σ_αα = 1e3,
   τ_α = 3e4, σ_ββ and τ_β scaled with n_β (x_β² = x_α², t_β = t_α), n_β ∈ {2e-12, 2.2e-12}
   (u_b < ε_ζ) and 3e-12 (u_b > ε_ζ), Libxc's vsigma_ββ (1.27e18, 9.93e17, 4.42e17) and
   vtau_β (1.75e7, 1.50e7, 8.99e6) are nonzero and vary smoothly across u_b = ε_ζ, so Libxc
   does not cut the β same-spin term there; but they differ from the BigFloat evaluation of
   these rules (vsigma_ββ 4.93e17, 4.17e17, 2.41e17) by a factor 1.8 to 2.6, the size of the
   cancellation in (E8) at n_a/n_b ≈ 1e16 (probe "zeta").
7. Libxc's zk is e/n' with n' = n_α' + n_β' (polarized (6e-13, 4e-13) and (7e-13, 4e-13)
   give the same zk). PureXC's energy output is e · n / n', so that e/n equals Libxc's zk,
   as in `lda/lda_c_pw.md` rule 2.
8. Every derivative is the partial derivative of (E10) at the values after rules 2–4; a
   raised or lowered input is not treated as a function of the others.

### Libxc behavior (information; checked against Libxc 7.0.0 outputs)

- Rule 1: restricted σ = 0, τ = τ^unif: zk = 0 at n = 0.999e-12 and −6.944808949311087e-5 at
  n = 1.0e-12 (equality is not cut). Polarized (6e-13, 3e-13) gives zero; (6e-13, 4e-13) gives
  zk = 1.7238927055140404e-5, identical to (7e-13, 4e-13) (both channels raised to n_thr,
  rule 7).
- Rule 5, restricted: zk = −8.454230495917336e-5 at n = 2.0e-12 and −8.11908333173369e-5 at
  n = 2.001e-12, vsigma changing sign (−1.0217765852583167e14 to 5.303052211322359e14) as the
  same-spin terms switch on. The model of rules 1–8 reproduces Libxc at restricted
  (n, σ, τ) = (3e-12, 0, 0), (3e-12, 1e-32, 1e-19), (1.5e-12, 0, 1e-19), (5e-12, 0, 0) to
  ≤ 1.5e-9 in every field; floors applied per channel instead differ by up to 75% (probe
  "thr").
- Rule 5, polarized, the subtraction: at (0.01, 0), σ = (1e-3, 0, 0), τ = (0.05, 0), zk
  agrees with rule 5 to 2.0e-15 and with subtracting the cut channel's e^UEG_ββ to only
  2.8e-13.
- Rule 3, σ: restricted n = 3e-12, τ = 1e-19: σ ∈ {0, 0.5, 1.0} × σ_thr² give identical outputs
  (zk = −6.578365163005915e-5, vsigma = 2.731305627079126e14); 1.5 σ_thr² differs
  (−6.533540430450673e-5).
- Rule 3, τ: restricted n = 0.01, σ = 0: τ ∈ {0, 5e-21, 1e-20} identical (zk =
  −0.019273458807735937, vtau = 335127.74053986894); 1.5e-20 differs.
- F_σ at τ → 0: at that point (n = 0.01, σ = 0, τ raised to 1e-20) F_σ ≈ 1e-19 removes the
  g_σσ term: the model with F_σ gives zk = −0.019273458807735917, without it
  −0.02490294159831488. Same at n = 1 (−0.03550132769511688 against −0.04620571903083296).
  At n = 1, σ = 0, τ = 1e-9 and 1e-8, F_σ = 1 and the two agree.
- Rule 4: restricted n = 0.3, σ = 0.02: at τ = ½ τ^W and 0.9 τ^W Libxc equals its value at
  (σ = 8nτ, τ) exactly (½ τ^W: zk = −0.07446164765688164, vsigma = −1.0589326054012353) and
  differs from (σ, τ^W) (zk = −0.07332420094903933).
- **A channel raised to n_thr.** At (n_α, n_β) = (0.01, n_β) with n_β ∈ {0, 5e-13, 1e-12},
  σ = (1e-3, 0, 0), τ = (0.05, 0), Libxc's outputs are identical. Rules 1–8 reproduce them,
  with the β same-spin term cut by rule 5 (n_β' = n_thr): Libxc gives vrho_β =
  −0.41289590827525696, vsigma_ββ = 2.037109740026528e16, vtau_β = −186423.03790558127; the
  model (BigFloat, derivatives by central differences at the values after rules 2–4) gives
  −0.41289590785, 2.0371101008e16, −186423.0709 (relative 1e-9, 1.8e-7, 1.8e-7); zk and the
  α derivatives agree to 2e-15. One ulp above the threshold (n_β = 1.0000000000000002e-12)
  the β same-spin term is on, and Libxc gives −0.41263953797927455, 2.0157481342734316e16 and
  v2tau2_ββ = 1.6824499277172852e23, which agree with rules 1–8 with that term on
  (−0.4126395376283832, 2.0157485130662244e16, v2tau2_ββ 1.6824517300550843e23) to ≤ 1.1e-6.
  The step in the β derivatives at n_thr is therefore the same-spin term switching on, as
  rule 5 states. At (0.3, 1e-13), σ = (0.02, 0, 1e-30), τ = (0.5, 1e-15) the cut model
  differs from Libxc by 8.8e-5 (vrho_β), 4.2e-5 (vsigma_ββ, vtau_β), and the model with the
  term on by 1.0e-3, 1.7e-4, 3.7e-4; the remaining 1e-4-level difference is of the size of
  Libxc's 1 − ζ rounding (1 − ζ ≈ 7e-13 there) and is covered by the next bullet.
- Accuracy at a nearly empty channel (see (E9)). Libxc against (E10) in BigFloat, σ_αβ =
  0.1 √(σ_αα σ_ββ), s_α = 0.3, s_β = 0.6, τ_σ = τ^W_σ + a τ^LSDA_σ (a = 1, 2): at (100, 1e-9)
  the fields differ by up to 9.6e-7 (vrho) to 1.7e-5 (v2rhotau) (vsigma_ββ −7.606549979792057e12
  against −7.606485285394606e12); at (0.01, 1e-11) by up to 1.5e-8 (vrho) to 2.0e-7 (v2rhosigma); at (0.01, 1e-8)
  ≤ 1.7e-10; at (1, 1e-6) ≤ 1.7e-10 (probe "edge"). The size matches the cancellation in the
  plain subtraction (E8) measured in (E9) and Libxc's ζ rounding. Where Libxc's error
  exceeds 1e-6, the Libxc test compares against (E10) in BigFloat instead (the design's
  `C_B` rule); for example (0.3, 1e-13) of the previous bullet, at 9e-5.

### Limits

- Uniform gas (σ = 0, τ_σ = τ^LSDA_σ): x = z = 0, D_σ = 1, g + h = 1 in each part (section
  5), e = PW92 (`lda_c_pw_mod`).
- One channel empty: e^UEG_αβ = 0 and the empty channel's same-spin term is cut, so e is the
  same-spin term of the other channel; the opposite-spin term still gives finite derivatives
  with respect to the empty channel (for example vrho_β = −0.41290 at (0.01, 0) by rules 1–8, as Libxc).
- τ_σ = τ^W_σ (after rule 4): D_σ = 0, the same-spin term vanishes ([M06]: one-electron
  systems).
- zk can be positive: (n_α, n_β) = (1.0, 0.001), σ = (0.5, 1e-4, 1e-6), τ = (1.5, 0.001)
  gives zk = +0.01710433844517475 (section 9); restricted n = 0.01, σ = 1e-3, τ = 0.05 gives
  zk = −1.0009e-4, two orders smaller than PW92 there (a cancellation between the parts).
- As a channel empties, its second derivatives diverge as n_σ^{−2/3} and faster in σ and τ
  (v2sigma2_ββ = 1.2e47 at (0.01, 0) above).
- Large x: u → 1, so g_αβ → Σ_i c_Cαβ,i = −4.7186004 and g_σσ → Σ_i c_Cσσ,i = 4.5865335
  (exact sums of the table values); h → 0.
- Conditioning of g: on u ∈ [0, 1], g_αβ(u) has one zero, at u ≈ 0.8257, and g_σσ(u) two,
  at u ≈ 0.0648 and 0.8208 (computed from the section-5 coefficients). Σ_i |c_Cαβ,i| =
  173.21 and Σ_i |c_Cσσ,i| = 79.92, so near those zeros g has an absolute rounding error of
  about eps·173 (resp. eps·80) and no relative accuracy of its own. Together with the sign
  change of e (previous bullets) this is what a conditioning-based test tolerance has to
  account for; e itself stays accurate except where it is small.

## 8. Known misprints and ambiguities

- **UEG constraints.** [M06] Eqs. (21)–(22) print c_Cαβ,i + d_Cαβ,i = 1 and c_Cσσ,i +
  d_Cσσ,i = 1 for general i; only i = 0 holds for the Table 2 values (section 5). The
  authors' corrected copy of [M06-L] annotates its Eq. (20) "sub i should be sub 0".
  Resolved: the constraint is on i = 0; nothing in the functional depends on it.
- **z_σ.** [M06-L] Eq. (3) prints z_σ = τ_σ/ρ_σ^{5/3} − C_F; [M06] Eq. (3) prints
  2τ_σ/ρ_σ^{5/3} − C_F. With τ_σ including ½ (both papers' Eq. (2)), only [M06]'s form gives
  z = 0 at the uniform gas and makes D_σ of Eq. (16) equal (τ_σ − τ^W_σ)/τ_σ, which vanishes
  for one-electron systems as both papers state. Resolved: [M06]'s form; it reproduces Libxc
  (section 9). The [M06-L] form was not evaluated against Libxc.
- **Which PW92, and the split.** Not stated in [M06] or [M06-L] beyond "UEG correlation
  energy density" and [Stoll]. Resolved by Libxc (component `lda_c_pw_mod`; split (E8));
  **not settled** from the papers.
- **α_Cαβ, α_Cσσ.** Not printed in [M06] or [M06-L]; [VSXC] not read. Libxc's values used.
- **F_σ.** Not in the papers; a Libxc addition (section 4, (E4)). PureXC includes it, so as to
  match the oracle at τ → 0; with the default c_D it changes nothing for t_σ ≥ 3.2e-10.
- **Table 2 i = 5.** The d columns stop at i = 4; d₅ = 0 (Libxc reports 0).
- **ε^LSDA sign misprint** of [M06-L] Eq. (7): concerns exchange only
  (`hyb/hyb_mgga_x_m06_2x.md`).

## 9. Libxc oracle

- Identifier `mgga_c_m06_2x` (number 236), Libxc 7.0.0 (Libxc_jll 7.0.0+2) through Libxc.jl
  0.3.27, `n_spin = 1` and `2`.
- Name "Minnesota M06-2X correlation functional", kind correlation, family mgga. Flags: vxc,
  exc, fxc, enforce_fhc, needs_tau, dim3 (no needs_laplacian). Supported derivatives
  [0, 1, 2].
- References reported by the API: [M06] only.
- External parameters reported by the API (default and current value equal), 27 in all:
  `_gamma_ss` 0.06, `_gamma_ab` 0.0031, `_alpha_ss` 0.00515088, `_alpha_ab` 0.00304966,
  `_css0..4`, `_cab0..4`, `_dss0..5`, `_dab0..5` with the values of section 5, and
  `_Fermi_D_cnst` 1.0e-10 ("Constant for the correction term similar to 10.1063/1.2800011").
- `xc_num_aux_funcs` = 1, `xc_aux_func_ids` = [13] (`lda_c_pw_mod`), both spin cases. (Calling
  `xc_aux_func_weights` on this functional crashed the process; the component is internal
  and has no mixing weight.)
- Not a hybrid (exx_coefficient reports nothing).
- Thresholds reported by the API: density_threshold 1.0e-12, sigma_threshold
  1.0000000000000021e-16, tau_threshold 1.0e-20, zeta_threshold 2.220446049250313e-16.

Agreement of (E1)–(E8), (E10)–(E11) with the constants of section 5, evaluated in 256-bit
BigFloat (derivatives by ForwardDiff on BigFloat), with Libxc in Float64, orders 0–2, every
field, entries below 1e-10 of their field's largest entry skipped, on the grids of
`hyb/hyb_mgga_x_m06_2x.md` section 9 (475 restricted, 324 polarized points; probe "cmp"):

- Restricted, largest relative difference: 6.4e-14 zk, 2.2e-12 vrho, 3.5e-13 vsigma,
  9.7e-14 vtau, 1.1e-12 v2rho2, 2.8e-12 v2rhosigma, 7.1e-11 v2sigma2, 5.1e-13 v2rhotau,
  1.7e-12 v2sigmatau, 4.7e-13 v2tau2.
- Polarized: 4.9e-14 zk, 4.1e-12 vrho, 3.0e-12 vsigma, 2.8e-13 vtau, 3.0e-11 v2rho2,
  3.9e-11 v2rhosigma, 2.2e-11 v2sigma2, 2.6e-13 v2rhotau, 9.8e-13 v2sigmatau, 5.7e-13 v2tau2.
- On this grid t_σ ≥ 0.05 × (3/10)(6π²)^{2/3} ≈ 0.23, so F_σ = 1 to working precision;
  with `_Fermi_D_cnst` = 10 and 3 the model with F_σ on the g term agrees as above, which
  is what fixes the placement of F_σ (section 4).

Reference values (Libxc 7.0.0, Float64; last column: largest relative difference of the
equations in BigFloat over every output field of orders 0–2, entries below 1e-10 of their
field's largest entry skipped; probe "ref"):

| input | zk; vrho; vsigma; vtau | rel. diff |
|---|---|---|
| n = 1.0e-6, σ = 1.0e-14, τ = 1.0e-8 | −0.006479377649087968; −0.020251740774468067; 1.0656048595615071e6; −0.9944079066055689 | 1.9e-12 |
| n = 0.01, σ = 0.001, τ = 0.05 | −0.00010009342621504491; −0.10217184490924293; 0.7221363117031271; −0.010866209779675225 | 9.0e-13 |
| n = 1.0, σ = 0.5, τ = 3.0 | −0.06696447476592987; −0.047560134808029196; 0.008407422664488056; −0.007675202908505135 | 5.8e-15 |
| n = 100.0, σ = 1.0e4, τ = 1.0e4 | −0.13431058810945473; −0.05305406823882543; 1.0150793588688219e-5; −0.0005729817199412103 | 4.4e-15 |
| n = 1.0, σ = 0, τ = 0 (floors: σ = σ_thr², τ = τ_thr) | −0.03550132769511688; −0.0393342702071436; −6.472573594635858e17; 647257.1344272355 | 4.3e-15 |
| (n_α, n_β) = (0.3, 0.1), (σ_αα, σ_αβ, σ_ββ) = (0.02, 0.005, 0.01), (τ_α, τ_β) = (0.5, 0.2) | −0.04303254322513689; 0.027457277819254063, −0.17488838686482272; 0.037736829307358194, 0.0, 0.07093275308986527; −0.023061038015309537, 0.015512282167998043 | 3.1e-14 |
| (1.0, 0.001), (0.5, 1e-4, 1e-6), (1.5, 0.001) | 0.01710433844517475; 0.058191877554057615, 1.1393379536068093; 0.0025726842053111322, 0.0, −538.9324497479151; −0.016830815386409743, −0.124529687133804 | 1.2e-13 |

In the first row the 1.9e-12 is v2rho2; in the second the 9.0e-13 is zk itself, at a point
where zk is 377 times smaller than PW92 (section 7, Limits) (probe "ref2"). The floor row is
compared under the rules of section 7 (derivatives at σ = 1.0000000000000042e-32, τ = 1e-20);
there v2tau2 = −1.2945149347141847e26, v2rhotau = 76432.0484062041 and v2sigmatau =
6.472573594635858e37, and Float64 AD of the quotient form of D_σ misses vtau by 0.7e-3
((E7); probe "dform"), so this row checks that form choice.
