# mgga_c_tpss: Tao–Perdew–Staroverov–Scuseria correlation

## 1. Identifier

- Libxc identifier `mgga_c_tpss`, number 231.
- Family meta-GGA, kind correlation. Uses the kinetic energy density τ; does not use the
  Laplacian.
- Spin cases: spin-restricted (inputs n, σ, τ) and spin-polarized (inputs n_α, n_β, σ_αα,
  σ_αβ, σ_ββ, τ_α, τ_β).
- Contains the revised PKZB correlation (revPKZB, section 4, (E2)–(E5)) as its building
  block; TPSS correlation with d = 0 is revPKZB.

## 2. References

- [TPSS] J. Tao, J. P. Perdew, V. N. Staroverov, G. E. Scuseria, Phys. Rev. Lett. 91, 146401
  (2003), doi:10.1103/PhysRevLett.91.146401. Read for this spec as the arXiv preprint
  cond-mat/0306203v1; equation numbers below are the preprint's; that they match the journal
  version is not checked.
- [TPSS-JCP] J. P. Perdew, J. Tao, V. N. Staroverov, G. E. Scuseria, J. Chem. Phys. 120, 6898
  (2004), doi:10.1063/1.1665298. Libxc's second reference. **Not read** (no open copy found).
- [PKZB] J. P. Perdew, S. Kurth, A. Zupan, P. Blaha, Phys. Rev. Lett. 82, 2544 (1999),
  doi:10.1103/PhysRevLett.82.2544. **Not read.** [TPSS] states the differences of revPKZB
  from PKZB (quoted in section 8); nothing here depends on [PKZB] itself.
- [PBE] and [PW92] through `gga/gga_c_pbe.md` and `lda/lda_c_pw_mod.md`.

## 3. Variables and units

Hartree atomic units. Symbols of `gga/gga_c_pbe.md` (r_s, ζ, φ, k_F, k_s, t, ε_c^PW) and of
`mgga/mgga_x_tpss.md` (τ_σ, τ, τ^W) are used unchanged.

| symbol | meaning | unit |
|---|---|---|
| n_α, n_β, n | spin and total densities | bohr⁻³ |
| σ_αα, σ_αβ, σ_ββ; σ_tot = σ_αα + 2σ_αβ + σ_ββ | contracted gradients; squared total gradient (restricted input σ) | bohr⁻⁸ |
| τ_α, τ_β; τ = τ_α + τ_β | kinetic energy densities **with the factor ½**, τ_σ = Σ_i ½\|∇ψ_iσ\|² ([TPSS] Eq. (2)); restricted input is the total τ | hartree bohr⁻³ |
| ζ = (n_α − n_β)/n; 1 ± ζ = 2n_α/n, 2n_β/n | relative spin polarization | — |
| z = τ^W/τ = σ_tot/(8 n τ) | total-density ratio ([TPSS] after Eq. (16): τ^W uses the total density, it is not spin-resolved) | — |
| ξ = \|∇ζ\| / (2 (3π² n)^{1/3}) | reduced spin-polarization gradient, [TPSS] after Eq. (18) | — |
| ε_c^PBE(n_α, n_β, σ_tot) | PBE correlation energy per electron (`gga/gga_c_pbe.md`, E1–E5) | hartree |
| ε_σ = ε_c^PBE(n_σ, 0, σ_σσ) | PBE correlation per electron of the single channel σ, fully polarized | hartree |
| ε̃_σ | [TPSS] text after Eq. (16) | hartree |
| C(ζ, ξ) | [TPSS] Eqs. (17)–(18) | — |
| d | [TPSS] text between Eqs. (16) and (17) | hartree⁻¹ |
| e | correlation energy per volume | hartree bohr⁻³ |

τ convention: as in `mgga/mgga_x_tpss.md` (with the ½; Libxc's `tau` is the same quantity —
the equations below with this τ reproduce Libxc to ≤ 1e-15 at points of moderate s,
section 9). Outputs and their order: as in `mgga/mgga_x_tpss.md` section 3.

## 4. Equations

(E1) [TPSS] Eq. (15):

    E_c = ∫ d³r n ε_c^revPKZB [1 + d ε_c^revPKZB z³],   so   e = n ε^rev (1 + d ε^rev z³)

with ε^rev ≡ ε_c^revPKZB.

(E2) revPKZB, [TPSS] Eq. (16):

    ε^rev = ε_c^PBE(n_α, n_β, σ_tot) [1 + C(ζ, ξ) z²] − [1 + C(ζ, ξ)] z² Σ_σ (n_σ/n) ε̃_σ

(E3) [TPSS] text after Eq. (16):

    ε̃_σ = max[ ε_σ , ε_c^PBE(n_α, n_β, σ_tot) ]

i.e. the greater (less negative) of the single-channel fully polarized PBE value and the full
PBE value. The paper settles that this is a max of the two values; Libxc's outputs agree
(section 9).

(E4) [TPSS] Eq. (17) and (18):

    C(ζ, 0) = c₀ + c₁ ζ² + c₂ ζ⁴ + c₃ ζ⁶
    C(ζ, ξ) = C(ζ, 0) / { 1 + ξ² [ (1 + ζ)^{−4/3} + (1 − ζ)^{−4/3} ] / 2 }⁴

(E5) ξ from the densities and the three σ (exact; follows from
∇ζ = 2(n_β ∇n_α − n_α ∇n_β)/n²):

    |∇ζ|² = 4 (n_β² σ_αα − 2 n_α n_β σ_αβ + n_α² σ_ββ) / n⁴
    ξ²    = (n_β² σ_αα − 2 n_α n_β σ_αβ + n_α² σ_ββ) / ( n⁴ (3π² n)^{2/3} )

(E6) ε_c^PBE is `gga/gga_c_pbe.md` (E1)–(E5) built on `lda/lda_c_pw_mod.md`, with
β = 0.06672455060314922 and B = 1. ε_σ is the same function at (n_σ, 0, σ_σσ), where ζ = 1
exactly: φ(1) = 2^{−1/3}, f(1) = 1 (so the PW92 part is ε_c(r_s(n_σ), 1), set 1 of
`lda/lda_c_pw.md`), and t² = σ_σσ / (4 φ(1)² k_s(n_σ)² n_σ²).

(E7) Spin-restricted case: n_α = n_β = n/2, σ_αα = σ_αβ = σ_ββ = σ/4, τ_α = τ_β = τ/2. Then
ζ = 0, ξ = 0 exactly (the numerator of (E5) vanishes identically), C = c₀ = 0.53, and
ε̃_α = ε̃_β = max[ε_c^PBE(n/2, 0, σ/4), ε_c^PBE(n/2, n/2, σ)].

This identity is between the formulas before the rules of section 7. The restricted and
polarized rules raise n, σ and τ differently (restricted: n is not raised, σ ≥ σ_thr²,
τ ≥ τ_thr; polarized: each n_σ ≥ n_thr, each σ_σσ ≥ σ_thr², each τ_σ ≥ τ_thr), so the
restricted result is not the polarized result at (n/2, n/2, σ/4, σ/4, σ/4, τ/2, τ/2) in the
bands n ∈ [n_thr, 2n_thr), σ ∈ [σ_thr², 4σ_thr²) and τ ∈ [τ_thr, 2τ_thr). Libxc behaves the
same way (measured, zk): restricted against polarized at n = 3e-12, σ = 2e-40, τ = 1e-10
differ by 3.4e-12 relative and agree to 1.4e-16 at σ = 5e-40; at n = 1e-3, σ = 1e-30,
τ = 1.5e-20 they are equal (z ≈ 8e-9 there, so the τ band has no visible effect); at
n = 1.5e-15 they are
1.59e-18 and −5.63e-18. (Libxc's two cases also differ by 4.7e-5 at n = 2.5e-15, σ = 1e-31,
τ = 1e-15, outside these bands; the cause was not checked.)

### Forms to use (accurate at the extremes)

Derivatives are taken by automatic differentiation of the formula as written. The
following forms are algebraically identical to (E2)–(E6) and are required:

1. 1 ± ζ = 2n_α/n, 2n_β/n everywhere (in C, in φ and f of the full PBE, and as weights
   n_σ/n), never 1 ∓ (n_α − n_β)/n. ζ² and higher even powers may be formed from
   ζ = (n_α − n_β)/n.
2. ξ² by (E5), from the densities, so that ξ² ≥ 0 holds exactly whenever
   σ_αβ² ≤ σ_αα σ_ββ, and the factor ξ² (1 ∓ ζ)^{−4/3} is formed as
   ξ² · (2n_σ/n)^{−4/3}.
3. revPKZB rearranged with Σ_σ n_σ/n = 1:

       ε^rev = ε_c^PBE (1 − z²) + (1 + C) z² Σ_σ (n_σ/n) min(ε_c^PBE − ε_σ, 0)

   since ε_c^PBE − ε̃_σ = min(ε_c^PBE − ε_σ, 0). Each channel's bracket is an exact zero
   where the full PBE value is the larger, which is the case for the majority channel near
   full polarization, so the large derivative of C there multiplies a small, accurately
   formed number rather than a rounded difference of two O(1) products. Tie convention: the
   bracket is ε_c^PBE − ε_σ when ε_c^PBE − ε_σ < 0 (strict) and the constant 0 otherwise, so
   at exact equality the bracket and all its derivatives are 0 (the max of (E3) taking
   ε_c^PBE). The derivatives are discontinuous across ε_σ = ε_c^PBE (section 7, Limits).
   Measured (Float64,
   automatic differentiation, first derivatives against the 256-bit BigFloat value, at
   n_α = 0.1, σ_αα = 1e-3, σ_ββ = σ_αα (n_β/n_α)^{8/3}, σ_αβ = ½√(σ_αα σ_ββ),
   τ_σ = 2 τ^W_σ): largest relative error 1.3e-13 with (E2) as printed and 7.3e-16 with this
   form at n_β = 1e-13; 6.2e-15 against 9.7e-16 at n_β = 1e-11; equal from n_β = 1e-7 on.
4. In the PW92 fitting function of `lda/lda_c_pw.md` (E1), the logarithm
   ln[1 + 1/(2A Q)] (Q the polynomial in r_s^{1/2}) is evaluated as log1p of 1/(2A Q). Its
   argument becomes small at low density, and a plain ln(1 + x) loses about eps/x relative.
   Measured: Libxc 7.0.0's `lda_c_pw_mod` differs from the BigFloat value by 6.9e-9 at
   n = 1e-15, 2.5e-9 at 3e-15, 2.0e-10 at 1e-14 and 1.1e-10 at 1e-12; a Float64 evaluation
   with ln(1 + x) reproduces those errors to two digits, and one with log1p is within 1.4e-16.
   TPSS correlation inherits this through ε_c^PBE and ε_σ at every density down to n_thr =
   1e-15 (below PBE correlation's own threshold 1e-12): restricted Libxc TPSS correlation
   differs from the BigFloat value by 7.0e-9 at n = 1e-15 and 2.5e-9 at n = 3e-15.
5. φ(1) and f(1) of (E6) are the exact constants 2^{−1/3} and 1 (ζ = 1 is not an input
   there; see section 7, rule 8).
6. The factor 1 − z² of form 3 as (1 − z)(1 + z) with

       1 − z = D/(8 n τ),   D = D_α + D_β + D_×,
       D_σ = 8 n_σ τ_σ − σ_σσ,   D_× = 8 (n_α τ_β + n_β τ_α) − 2 σ_αβ

   (restricted: D = 8 n τ − σ, formed like D_σ), all at the values after rules 2–6. This is 8nτ − σ_tot
   regrouped; each part is non-negative after the rules: D_σ ≥ 0 by rule 4, and D_× ≥ 0
   because σ_αβ ≤ √(σ_αα σ_ββ) ≤ 8 √(n_α τ_α n_β τ_β) ≤ 4 (n_α τ_β + n_β τ_α) (rule 5, then
   the arithmetic–geometric mean). The value of D_σ is formed with one rounding from the
   caller's σ_σσ after rule 3, as max(fma(8n_σ, τ_σ, −σ_σσ), 0), which is the exact D_σ after
   the cap of rule 4 whether or not the rounded product 8n_στ_σ lowered σ_σσ; its derivatives
   are those of 8 n_σ τ_σ − σ_σσ at the capped values (rule 11). Reason: at a one-channel
   point z = 1 − O(1e-14) and ε^rev ∝ 1 − z², so 1 − σ_tot/(8nτ) is a difference of two
   numbers equal to 14 digits. Measured at the one-electron point of section 7, "Limits"
   ((0.1, 0), σ = (1e-2, 0, 0), τ_α = 0.012499999999999999, the Float64 value of σ_αα/(8n_α)):
   exact 1 − z = 1.0000799999999900e-14; in Float64, 1 − σ_tot/(8nτ) has relative error
   1.2e-2, the split form 8.3e-18. With τ_α = 0.0125 (where D_α = 9.0e-19 is not zero) the two
   are 1.2e-3 and 8.2e-17, and the split form with D_α formed without fma 8.3e-3. D_× can
   still cancel where σ_αβ is near 4(n_ατ_β + n_βτ_α), which needs both channels at the cap
   with parallel gradients and n_ατ_β = n_βτ_α; that cancellation is not removed by this form
   and is not measured here.
7. The bracket ε_c^PBE − ε_m of the larger channel m (n_m ≥ n_o, the other channel o) near
   full polarization as a sum of differences. Reason: as u = 2n_o/n → 0 (n = n_m + n_o, the
   channels after rule 2), ε_c^PBE(n_α, n_β, σ_tot) → ε_m, and the plain difference subtracts two
   numbers of the size of ε_c that agree to a factor of order u^{2/3}; where the bracket is
   negative (the branch of form 3 that keeps it) its value and its derivatives in n_m and σ_mm
   carry the rounding of the operands divided by that factor. With l = log(n_m/n) =
   log1p(−u/2), ζ = 1 − u for the larger channel, r_s,m = r_s(n_m), φ_m = φ(1) = 2^{−1/3}
   (rule 8) and G_i the PW92 function (E1) of `lda/lda_c_pw.md` with set i, all exact
   identities of (E6):

       r_s − r_s,m = r_s,m · expm1(l/3)
       ε_PW(r_s, ζ) − ε_m,PW = [G₁(r_s) − G₁(r_s,m)] + (G₀ − G₁)(r_s)·[(1 − f) + f·(1 − ζ⁴)]
                               + α_c(r_s)·f·(1 − ζ⁴)/f″(0)
       1 − f = [−2^{4/3}·expm1(4l/3) − u^{4/3}]/(2^{4/3} − 2),   1 − ζ⁴ = u·(2 − u)·(1 + ζ²)
       G(x) − G(y) = −2A[α₁(x − y)·L(x) + (1 + α₁y)·(L(x) − L(y))],   L = log1p(1/(2AQ))
       L(x) − L(y) = log1p( −(Q(x) − Q(y)) / (2A·Q(x)·Q(y)) / (1 + 1/(2A·Q(y))) )
       Q(x) − Q(y) = (√x − √y)·[β₁ + β₂(√x + √y) + β₃(x + √(xy) + y) + β₄(√x + √y)(x + y)]
       φ − φ_m = [2^{2/3}·expm1(2l/3) + u^{2/3}]/2,   φ³ − φ_m³ = (φ − φ_m)(φ² + φφ_m + φ_m²)
       z − z_m = [−(ε − ε_m)φ_m³ + ε_m(φ³ − φ_m³)]/(γφ³φ_m³),   z = −ε/(γφ³)
       E − E_m = e^{z_m}·expm1(z − z_m),   A − A_m = −(β/γ)(E − E_m)/(E·E_m),   E = expm1(z)
       t² − t_m² = (σ_tot − σ_mm)·c n^{−7/3}/φ² + t_m²·expm1( (7/3)l − 2·log1p((φ − φ_m)/φ_m) )
       y − y_m = (A − A_m)t² + A_m(t² − t_m²),   y = A t²,   R(y) = (1 + y)/(1 + y + y²)
       R(y) − R(y_m) = −(y − y_m)(y + y_m + y y_m)/[(1 + y + y²)(1 + y_m + y_m²)]
       X − X_m = (β/γ)[(t² − t_m²)R(y) + t_m²(R(y) − R(y_m))],   X = (β/γ)t²R(y)
       H − H_m = γ[(φ³ − φ_m³)·log1p(X) + φ_m³·log1p((X − X_m)/(1 + X_m))]
       ε_c^PBE − ε_m = (ε_PW(r_s, ζ) − ε_m,PW) + (H − H_m)

   The form of t² − t_m² is linear in the σ components; one through log(σ_tot/σ_mm) has σ
   derivatives that grow as 1/σ_mm and at the σ floor lose every digit (v4sigma4_αααα at
   (n_α, n_β) = (3.9810697e-5, 1.9905359e-11), σ = 0, τ = (1.05777076e-7, 3.3317718e-18): 1.66e51
   against the exact 7.0e34). Where the form is not selected its value is discarded; it needs no
   guard there, since σ_mm + (σ_tot − σ_mm) is at least σ_thr² up to rounding, so t² is not
   negative beyond rounding and every intermediate is finite.
   With σ_tot − σ_mm = 2σ_αβ + σ_oo after rules 3–5, or σ_thr² − σ_mm where rule 6 raises σ_tot
   (the σ_tot of the plain form, so that the two forms stay one function at the σ floor), and
   u^{2/3}, u^{4/3} replaced by ε_ζ^{2/3},
   ε_ζ^{4/3} where u < ε_ζ (rule 7, as in ε_c^PBE itself). The form is used for the larger
   channel's bracket where 2·min(n_α, n_β) < (n_α + n_β)/64 with the caller's densities (before
   rule 2); the smaller channel's bracket, and the larger one's elsewhere, are the plain
   difference. The two forms are one function, so the switch may be decided on any inputs; with
   the caller's densities it needs no threshold of the functional. For 1/64 ≤ u the plain
   difference cancels by a factor of at most about u^{−2/3} ≈ 16; the per-entry items
   (`tpss_c_rules_tests.jl`) hold every entry within its bound at orders 0 to 10, Float64 and
   Float32, at u ∈ {0.012, 0.0175, 0.03, 0.05} (n = 0.1) and {0.0175, 0.05} (n = 10) in either
   channel. Measured (512-bit BigFloat, n_α = 0.1, σ_αα = 1e-3,
   σ_ββ = σ_αα(n_β/n_α)^{8/3}, σ_αβ = ½√(σ_αα σ_ββ), n_β ∈ {1e-13, 1e-7, 1e-4, 3e-3, 1e-2, 0.1},
   and (n_α, n_β) = (20, 1e-15) with σ_αα = 0.1 n_α^{8/3}, σ_ββ at the floor, where rule 7
   replaces u^{2/3} and u^{4/3}): the two forms agree to 1e-60 relative in BigFloat, inside and
   outside the switch; in Float64 the form above is within 8 eps of the exact value at every
   point, while the plain difference has relative error 2.4e-7 at n_β = 1e-13, 2.1e-10 at 1e-7
   and 1.2e-13 at 1e-4. At ((0.1, 1e-7), σ = (1e-3, 5e-12, 1e-19), τ = (2.5e-3, 2.5e-13)), the
   Float32 inputs of the per-entry sweep, the worst order-5 entry (v5rho3sigma2, ρ_αρ_β²σ_αασ_αβ)
   has relative error 1.17e-7 with the plain difference and 9.4e-13 with this form.

## 5. Constants

| constant | value | source | status |
|---|---|---|---|
| c₀, c₁, c₂, c₃ | 0.53, 0.87, 0.50, 2.26 | [TPSS] Eq. (17) (C(0,0) = c₀ = 0.53 also in the text between Eqs. (16) and (17)); Libxc API `_C0_c0`…`_C0_c3` | paper |
| d | 2.8 hartree⁻¹ | [TPSS] text between Eqs. (16) and (17); Libxc API `_d` | paper |
| β (PBE) | 0.06672455060314922 | Libxc API `_beta`; as in `gga/gga_c_pbe.md` | checked against Libxc |
| γ (PBE) | (1 − ln 2)/π² | `gga/gga_c_pbe.md` | paper |
| PW92 constants | those of `lda/lda_c_pw_mod.md` | see that spec | checked against Libxc |

Which PW92 variant: [TPSS] says only "ε_c^GGA of the PBE GGA". Measured: with
`lda_c_pw_mod` constants the equations reproduce Libxc to 1.9e-14 (restricted,
n ∈ {1e-4, 1e-2, 1, 100}, s ∈ {0.3, 1, 3}, τ/τ^W ∈ {1.2, 3}); with the `lda_c_pw` constants
(paper PW92 values and f''(0) = 1.709921) they differ by up to 4.7e-5. Hence
`lda_c_pw_mod`, checked against Libxc, as for PBE correlation.

## 6. Building blocks

- `gga/gga_c_pbe.md` (its (E1)–(E5), its β and γ, B = 1), on `lda/lda_c_pw_mod.md`.
  Only its formulas are used; its thresholds (n_thr = 1e-12, σ_thr = 1e-16) are **not**:
  the thresholds of this functional (section 7) apply to the whole evaluation.
- `mgga/mgga_x_tpss.md`: τ convention, output layout, the τ floor and the clamp of σ to
  8nτ (same rules).
- revPKZB is (E2)–(E5) of this spec; it is not a separate Libxc functional (Libxc's
  `mgga_c_pkzb` is the original PKZB, which differs, section 8).

## 7. Domain, thresholds and limits

Domain: n_α, n_β ≥ 0, σ_αα, σ_ββ ≥ 0, τ_α, τ_β ≥ 0, σ_αβ² ≤ σ_αα σ_ββ up to the rounding bound
of the design (restricted: n, σ, τ ≥ 0). Negative or non-finite inputs and σ_αβ beyond the
bound are caller errors (throw). τ_σ < τ^W_σ is not an error (rule 4).

### PureXC rule

Parameters, defaults as Libxc 7.0.0 reports them for this functional: n_thr = 1e-15,
σ_thr = 1.0000000000000027e-20, τ_thr = 1e-20, ε_ζ = 2.220446049250313e-16. Applied in
this order:

1. If n < n_thr (strict), the energy and every derivative are zero. No per-channel cutoff:
   restricted input is cut off at n < n_thr, not 2 n_thr.
2. Polarized: each channel density is raised to max(n_σ, n_thr). As in `gga/gga_c_pbe.md`
   rule 2, every derivative is that of n_r·ε at the raised values (n_r the sum of the raised
   channels), and zk = e/n is ε at the raised values.
3. σ_σσ (restricted: σ) is raised to max(σ_σσ, σ_thr²), σ_thr² = 1.0000000000000052e-40;
   τ_σ (restricted: τ) is raised to max(τ_σ, τ_thr), τ_thr not squared.
4. σ_σσ is lowered to min(σ_σσ, 8 n_σ τ_σ) with the values of rules 2–3 (restricted:
   min(σ, 8 n τ)).
5. If rule 4 lowered σ_αα or σ_ββ, σ_αβ is multiplied by √(σ'_αα/σ_αα) · √(σ'_ββ/σ_ββ) (primes:
   after rule 4), i.e. each ∇n_σ is shortened with its direction kept, so that
   σ_αβ² ≤ σ_αα σ_ββ still holds. **PureXC rule, not Libxc's** (Libxc keeps σ_αβ and only
   clamps it to ±(σ_αα + σ_ββ)/2, below); see section 8 and the open item there.
6. σ_tot = σ_αα + 2σ_αβ + σ_ββ is raised to σ_thr² (as `gga/gga_c_pbe.md` rule 5; below it
   only by rounding).
7. In the full ε_c^PBE(n_α, n_β, σ_tot), 1 ± ζ and the replacement of a factor (1 ± ζ)^p by
   ε_ζ^p when u± < ε_ζ follow `gga/gga_c_pbe.md` rule 4 (u± = 2n_σ/n_r). In C (E4) the same
   u± are used; after rule 2 they are at least 2 n_thr/n_r > 0, so (1 ± ζ)^{−4/3} is finite
   and needs no replacement (PureXC rule; Libxc replaces 1 ± ζ below ε_ζ there too, read in
   its source; tested at the points of the Libxc bullet "Minority channel at n_r > 9" below,
   where it changes no derivative by more than 1e-12 relative).
   For this functional the replacement acts within the oracle grid: a channel raised to
   n_thr = 1e-15 gives u = 2n_thr/n_r < ε_ζ whenever n_r > 2n_thr/ε_ζ ≈ 9.0072. Measured in
   Float64 with n_β raised: n_α = 9.007 gives u₋ = 2.220495170423004e-16 (kept), n_α = 9.008
   gives 2.2202486678507993e-16 (replaced). (The n_r ≈ 9007 of `gga/gga_c_pbe.md` rule 4 is
   for that functional's n_thr = 1e-12 and does not carry over.) The derivatives with respect
   to the raised channel jump across this switch. Measured (256-bit BigFloat, this rule set,
   at (n_α, 0), σ_αα = 0.1 n_α^{8/3}, σ_αβ = σ_ββ = 0, τ_α = 2τ^W_α, τ_β = 0): vrho_β =
   72.07836507815433 at n_α = 9.0, 72.1160867023012 at 9.007, −0.3205221244415634 at 9.008,
   −0.32087540666437786 at 9.1, −0.34864441279806657 at 20, −0.40754203864300215 at 100,
   −0.49576815580435124 at 1000. Without the replacement vrho_β would be about 72.6 at 9.1
   and 365.3 at 100. Libxc switches elsewhere (section 7, Libxc behavior). Past the switch both
   brackets of form 3 are zero, so C does not enter; the derivatives by automatic
   differentiation equal a central difference of the BigFloat energy (at n_α = 20, n_β = 2e-15,
   σ_ββ = 1e-30, τ_β = 1e-15, the rest as above: −0.41128481751647256 both).
8. ε_σ is evaluated at ζ = 1 exactly: φ = 2^{−1/3}, f = 1, no ε_ζ replacement. **Differs
   from Libxc** at every point, not only near z = 1: on the restricted grid of section 9 by
   up to 6.5e-11 (zk), 4.2e-11 (vrho), 7.3e-11 (vsigma) and 1.7e-7 (vtau) relative (below);
   a design choice for accuracy (open item, section 8).
9. Screened channel: if a channel's caller density satisfies n_σ ≤ n_thr (restricted:
   n ≤ 2 n_thr, both channels), then ε̃_σ = ε_c^PBE for that channel, so its term in form 3
   of section 4 is zero. (Checked against Libxc, below.)
10. z = σ_tot/(8nτ) is used as computed; it is not capped at 1. After rules 4–5, z ≤ 1 holds
    up to rounding (von Weizsäcker convexity: |∇n|²/n ≤ |∇n_α|²/n_α + |∇n_β|²/n_β), and
    (E1)–(E2) are smooth through z = 1. Libxc caps z (below).
11. Every derivative is the partial derivative at the values after rules 2–6, as in
    `mgga/mgga_x_tpss.md` rule 5.

Float32. Thresholds as `mgga/mgga_x_tpss.md` section 7 ("Float32": σ floor
floatmin(Float32), τ_thr = 1.0f-20, n_thr = 1.0f-15, the cap never undoes the σ floor), and
ε_ζ = eps(Float32) = 1.1920929f-7, so rule 7 replaces the factor of a raised empty channel for
n_r > 2 n_thr/eps(Float32) = 1.6777e-8 (Float64: 9.0072); Float32 results are compared with
the BigFloat evaluation under the Float32 thresholds. The only exponentials are those of
ε_c^PBE and ε_σ, A = (β/γ)/expm1(−ε/(γφ³)); their argument −ε/(γφ³) is 12.4 (ζ = 0) and 12.5 (ζ = 1) at
n = 2^45 and 25.0 and 25.2 at n = 1e30 (BigFloat); for any ζ at most 2|ε_c(r_s, 0)|/γ = 24.7 and
50.0 there, using φ³ ≥ ½ and assuming |ε_c(r_s, ζ)| ≤ |ε_c(r_s, 0)| (**not checked** for every
ζ); inside every exponential's domain either way.
Output range, measured as for `mgga/mgga_x_tpss.md` (1024-bit BigFloat, restricted): orders
0 and 1 stay inside Float32's range (largest |first derivative| 2.1e17, vsigma at n = 1e-15
with σ and τ at their floors); order 2 exceeds floatmax(Float32) in exact arithmetic (a) at low
density, v2sigma2 up to 3.04e40 at n = 1e-10 and 3.62e38 at n = 3e-10 with τ ≥ 10 τ_thr (below
floatmax at n = 1e-9, largest 2.79e36), and (b) where τ is near its floor and σ small, through
z: v2sigma2 = 4.14e41 at n = 1e-6 and 1.09e40 at n = 1e-4 with σ and τ at their floors, and
some order-2 entry above floatmax for τ < 3.49e-19 at n = 1e-6; none at n ≥ 1e-2 with
τ = τ_thr. Such points are values whose exact result exceeds floatmax(Float32) (±Inf in
Float32). Whether an intermediate overflows where the exact outputs are in range is **not
checked**; the implementer measures it and sets `_float32_max_order`.

### Libxc behavior (information; checked against Libxc 7.0.0 outputs unless stated)

- Rule 1: restricted n = 0.999e-15 gives zk = 0; n = 1.0e-15 gives zk = −6.853678951103382e-6.
  Restricted zk is nonzero for n ∈ [1, 2] × 1e-15 (no per-channel cutoff).
- Rule 2: polarized (0.1, 0), (0.1, 1e-16), (0.1, 1e-15) with σ = (1e-3, 0, small),
  τ_α = 2τ^W_α give the same zk (−0.020511532613817503); (0.1, 0) and (0.1, 1e-15) also give identical
  first derivatives.
- Rules 3–4: as `mgga/mgga_x_tpss.md`. For this functional: restricted n = 0.1, σ = 1e-3,
  τ = ½τ^W gives exactly the outputs at (8nτ, τ) (zk = −0.037149056575851075,
  vsigma = 6.2465995178445555, vtau = −4.996071629583457), not those at (σ, τ^W)
  (zk = −0.03713794997626084); polarized likewise per channel. Restricted n = 1e-3,
  σ = 1e-30, τ ∈ {0, 0.5e-20, 1e-20} give identical outputs (zk = −0.02493608153608927).
- σ_αβ after the clamp (Libxc, not PureXC): at (n_α, n_β) = (0.1, 0.05),
  σ = (1e-3, −0.99e-3, 1e-3), τ_α = ¼ τ^W_α, τ_β = 2 τ^W_β, Libxc lowers σ_αα to 2.5e-4 and
  clamps σ_αβ to −(σ_αα + σ_ββ)/2 = −6.25e-4, so σ_tot = 0 and σ_αβ² > σ_αα σ_ββ; its
  zk = −0.05409952432424059 equals the equations at exactly those values (7.6e-17). Rule 5
  gives −0.05399245825416624 there (2.0e-3 relative). The clamp to ±(σ_αα + σ_ββ)/2 after the
  floors was read in Libxc's source (checked against Libxc).
- z cap: Libxc uses min(z, 1). Seen at restricted n = 0.1, σ = 8.247848177605938e-6,
  τ = σ/(8n) = 1.0309810222007422e-5, where Libxc's z rounds above 1: vtau = 0,
  vrho = −0.041512834316256075, vsigma = 2.5802197561411554e-5, which are the derivatives
  of the equations with z held at 1 (BigFloat: −0.0415128343162561,
  2.5802197561450893e-5); at τ(1 ± 1e-15) Libxc gives vtau = −309.427…,
  vsigma = 386.78…, vrho = −0.07341…, the uncapped values. So at z = 1, and at every point
  rule 4 lowered (where z = 1 up to rounding), Libxc's derivatives depend on the last bit of
  its z. The cap also appears in Libxc's source (checked against Libxc). For the oracle grid
  this means: compare only at τ > τ^W (the design's τ range [τ^W, 10τ^W] must start above
  τ^W) and never at points rule 4 changes.
- Rule 8, Libxc's ε_σ: Libxc evaluates ε_σ with 1 − ζ replaced by ε_ζ (φ = (2^{2/3} +
  ε_ζ^{2/3})/2). Measured: restricted n = 0.1, σ = 0.05, τ = τ^W: the equations with
  1 − ζ = 0 differ from Libxc by 2.0e-11 in zk, with 1 − ζ = ε_ζ by 1.1e-15; the same
  pattern at (n, σ, τ/τ^W) = (1e-4, 1e-9, 3), (1, 0.5, 1.3), (10, 100, 1.1): 6.6e-13 to 1.5e-12
  against ≤ 8.5e-16. On the restricted grid of `mgga/mgga_x_tpss.md` section 9 (n
  log-spaced over [1e-6, 1e3], 10 points; s ∈ {0.01, 0.3, 1, 3, 10};
  α ∈ {0.01, 0.5, 1, 3}), first derivatives by automatic differentiation in 256-bit
  BigFloat, the equations with exact ζ = 1 in ε_σ differ from Libxc by at most 6.5e-11
  (zk), 4.2e-11 (vrho), 7.3e-11 (vsigma) and 1.7e-7 (vtau). The vtau maximum is at
  n = 1e-5, s = 1, α = 3 (z well below 1), where vtau = −1.495e-5 against a scale
  n|zk|/τ of 0.92; vtau differs by 1.0e-9 at n = 1e-5, s = 1, α = 0.5 and by 6.1e-11 at
  n = 0.01, σ = 1e-3, τ = 0.05 (z = 0.25). With 1 − ζ = ε_ζ in ε_σ instead, every one of
  these points agrees with Libxc to 1e-9 or better (1.4e-14 at n = 0.01, σ = 1e-3,
  τ = 0.05), so the difference comes from rule 8 alone. The effect is present at all z, not
  only near z = 1.
- Rule 9 (screening): polarized (0.1, 0) and (0.1, 1e-15), σ = (1e-3, 0, 0 or 4.6e-41),
  τ = (0.0025, 0 or 1.2e-26): Libxc vsigma_ββ = 1.4534284594198776 (= vsigma_αα); the
  equations with screening give 1.453428459419851, without screening −4.27e17 (the
  n_β ε_β term, whose σ_ββ derivative grows as n_β^{−4/3}). Restricted n = 1.5e-15: Libxc
  vtau = −1.6396312724740389e-12; screened −1.6396312613117218e-12, unscreened
  −6.29e-13; at n = 2.5e-15 (above 2 n_thr) both forms agree with Libxc. The screening
  condition (density of the channel at most n_thr) was read in Libxc's source (checked
  against Libxc).
- Near full polarization Libxc's derivatives lose accuracy (rule 2 values applied, formula
  with screening as above, 256-bit BigFloat). At n_α = 0.1 and the σ, τ of section 4 form 3,
  largest relative difference over vrho, vsigma, vtau: 5.6e-5 at n_β = 1e-13, 7.9e-7 at
  1e-11, 2.7e-9 at 1e-9, 1.5e-11 at 1e-7. At n_β ≤ n_thr (raised): vrho_β Libxc
  16.695055561856822 against 16.721742941109934 (1.6e-3); vtau_α = −0.5609187663062967 and
  vtau_β = −0.5653681235115383 although e depends on τ_α, τ_β only through τ, so the two are
  equal (formula: −0.5609187663063183 for both). At n_β = 2e-15: vtau_β
  −0.5601717488336053 against vtau_α −0.5609187663021296. PureXC follows the formula; the
  oracle comparison near full polarization must use the BigFloat evaluation, with Libxc's
  error recorded.
- Minority channel at n_r > 9. At (n_α, 0) with σ_αα = 0.1 n_α^{8/3}, σ_αβ = σ_ββ = 0,
  τ_α = 2τ^W_α, τ_β = 0 (β raised to n_thr), Libxc's minority-channel first derivatives are
  not derivatives of (E1)–(E7):

  | n_α | Libxc vrho_β | formula vrho_β | Libxc vtau_α, vtau_β | formula vtau_α = vtau_β |
  |---|---|---|---|---|
  | 9.0 | 62.94259739982172 | 72.07836507815433 | −0.2209683, −0.4337471 | −0.22096825393572078 |
  | 9.1 | 63.17832256348958 | −0.32087540666437786 | −0.2195794, −0.4390321 | −0.2195793570588096 |
  | 20 | −0.7724226650918848 | −0.34864441279806657 | −0.1397803, 0.0 | −0.13978032796904974 |
  | 100 | −0.9088672287924149 | −0.40754203864300215 | −0.0547772, 0.0 | −0.0547772249258433 |
  | 1000 | −1.1163590192728843 | −0.49576815580435124 | −0.0139017, 0.0 | −0.013901711277389579 |

  e depends on τ_α, τ_β only through τ, so vtau_α = vtau_β exactly; Libxc reports
  vtau_β = 0 exactly from n_α = 16 on (bisected: nonzero at 16.0, zero at
  16.000000000000004; 16 is where n_α + 1e-15 rounds to n_α in Float64, so the switch is
  consistent with a ζ that rounds to 1; Libxc's code there was not read). Libxc's vsigma_ββ
  differs from the formula's there too (1.86343e-3 against 1.7899667157629967e-3 at n_α = 20,
  equal to the formula's vsigma_αα: with both brackets of form 3 zero, C and ξ² do not enter). The
  α entries agree to ≤ 1e-15. Tested and ruled out as explanations (256-bit BigFloat): the
  ε_ζ replacement of 1 ± ζ in C (rule 7) and Libxc's undamped C (next bullet) each change
  the formula's derivatives at these points by less than 1e-12 relative; keeping the
  majority bracket ε_c^PBE − ε_α instead of 0 gives vrho_β = −1.418 at n_α = 20, also not
  Libxc's value.
- Majority bracket at these points: with rule 8 (exact ζ = 1 in ε_α), ε_c^PBE − ε_α is
  +1.6e-14 to +8.3e-14 at n_α ∈ [0.1, 1000] (above, BigFloat), at least 2000 ulps of
  ε_c^PBE, so the zero branch of form 3 is taken without ambiguity in Float64. With
  Libxc's ε_ζ in ε_α the same difference is +4.1e-17 at n_α = 20, +7.9e-17 at 100 and
  +1.0e-16 at 1000, a few ulps; the other branch would change vrho_β from −0.349 to −1.418
  and vsigma_ββ from 1.79e-3 to −126.5 at n_α = 20 (−1.418 and −126.5 not rechecked).
- Libxc additionally sets C = c₀ + c₁ + c₂ + c₃ (undamped) when 1 − |ζ| ≤ 1e-12 (read in its
  source). Its effect was **not** seen in outputs: at the points above (including the
  n_α ≥ 9 table), the equations with and without that replacement agree with each other to
  1e-12 relative in zk and in first derivatives; not part of the PureXC rule. This says
  nothing about Libxc's own values at those points, which the previous bullets show are not
  the formula's.

### Limits

- One-electron density (one channel empty, z = 1): ε^rev = 0 and E_c = 0 ([TPSS] text
  between Eqs. (16) and (17)); in form 3, ε_c^PBE(n, ζ = 1) = ε_α and both brackets
  vanish. At a raised empty channel the value is not 0 but a residue proportional to 1 − z,
  formed by form 6 of section 4. Test point: (n_α, n_β) = (0.1, 0), σ = (1e-2, 0, 0),
  τ = (0.012499999999999999, 0) (τ_α is the Float64 value of σ_αα/(8n_α)). After rules 2–6 in
  exact arithmetic: n_β = n_thr, σ_ββ = σ_thr², τ_β = τ_thr; 8n_ατ_α is 4.86e-19 below
  σ_αα, so rule 4 lowers σ_αα to 8n_ατ_α and D_α = 0; the α bracket of form 3 is
  ε_c^PBE − ε_α = +3.5e-12 (zero branch) and the β channel is screened (rule 9), so
  ε^rev = ε_c^PBE (1 − z²) with 1 − z = 1.0000799999999900e-14. Formula (1024-bit BigFloat):
  zk = −4.4698517416910077e-16; the first derivatives are of order 1 (vrho ≈ −0.0447,
  vsigma_αα ≈ 0.447, vtau ≈ −0.358) and carry no such cancellation. Libxc gives
  zk = −4.208898460708863e-16. The value −4.448142399537127e-16 is the formula with the cap formed in Float64: there 8·0.1·τ_α rounds to 0.01, σ_αα is not
  lowered and D_α = −4.86e-19 enters D, a difference of 0.49 % that is the rounding of the cap
  and not part of the rule (form 6 removes it). The point's zk is compared per entry against
  −4.4698517416910077e-16 at 1e-6 in Float64.
- Uniform gas (σ = 0): z = 0, e = n ε_c^PW (PBE with t = 0).
- τ → ∞ at fixed n, σ (z → 0): e → PBE correlation.
- d = 0 gives revPKZB; for a spin-unpolarized density [TPSS] states that this is PKZB
  ([TPSS] text after Eq. (18)). PKZB used the spin-resolved τ^W_σ/τ_σ; at ζ = 0 with equal
  channels it equals the total-density τ^W/τ, so the two readings coincide there (an
  inference, not a statement of the paper).
- ζ → ±1 with ξ ≠ 0: C → 0 like (1 ∓ ζ)^{16/3}·ξ⁻⁸; its derivatives with respect to the
  emptying channel grow, which is why forms 1–3 of section 4 are required.
- As a channel empties its derivatives diverge (from ε_σ of that channel, from φ and f of the
  full PBE, and from C); finite values at the floor exist only through rules 2 and 9.
- e is continuous but every derivative is discontinuous where ε_σ = ε_c^PBE for a channel
  (the switch of (E3), reached at polarized points, section 8), and where rule 7's
  replacement switches on (n_r ≈ 9.0072 with a raised channel).
- Points within rounding of a switch (rule for tests; no assertion is dropped). Both switches
  are decided in the evaluation type T. A point is within rounding of the (E3) switch of
  channel σ when the BigFloat difference d_σ = ε_c^PBE − ε_σ satisfies
  |d_σ| ≤ 64 eps(T) |ε_c^PW(r_s, ζ)| (ε_c^PW the uniform-gas part, which bounds the size of the
  terms of ε_c^PBE and ε_σ), and within rounding of rule 7 when |u± − ε_ζ| ≤ 64 eps(T) ε_ζ. At
  such a point the reference is the BigFloat evaluation of (E1)–(E7) on each side of the
  switch (each combination of sides where more than one switch is within rounding). Every
  output entry is asserted, and all entries of the point must meet the per-entry tolerance
  against one and the same reference: the branch that the evaluation took. Outside the bands
  only the branch of exact arithmetic is accepted. The factor 64 is a margin, not a measured
  evaluation error of d_σ (**not measured**); points that fall outside the band but disagree
  with the exact branch are failures to be investigated, not relabeled.

## 8. Known misprints and ambiguities

- τ^W in z: [TPSS] says "Note also that τ^W = |∇n|²/8n was spin-resolved in PKZB", so TPSS
  uses the total-density τ^W and total τ. Libxc's outputs agree (section 9).
- ε̃_σ: [TPSS] defines it in words as "the greater of" the two values; (E3). In PKZB it was
  ε_σ alone. Libxc's outputs require the max: at polarized random points where it switches
  (for example (n_α, n_β) = (25.237335761260095, 0.01709847763065485),
  σ = (26651.720749658452, 0.7152505475258664, 9.028128073654497e-5), τ_α = 1.3 τ^W_α,
  τ_β = 2 τ^W_β, Libxc zk = −0.012132810250129824) the equations with the max agree to
  ≤ 3.2e-14 and without it differ by 1e-3 to 0.33. On the restricted grid
  (n ∈ [1e-6, 100], s ∈ [0.1, 10]) the switch never acts: ε_c^PBE(n/2, 0, σ/4) > ε_c^PBE(n, σ)
  throughout.
- C(ζ, ξ): Eq. (18)'s exponent 4 applies to the whole brace, as printed.
- [TPSS-JCP] gives the construction in detail; not read, so any refinement it states beyond
  [TPSS] is not reflected here. The equations as written reproduce Libxc to the agreement of
  section 9.
- Open item (coordinator): rule 5 (rescaling σ_αβ after the τ clamp) and rule 8 (exact
  ζ = 1 in ε_σ) are PureXC's choices and differ from Libxc, by up to 2e-3 (rule 5, only where
  τ_σ < τ^W_σ and σ_αβ is near its bound) and, for rule 8, at every point by up to 6.5e-11
  (zk), 4.2e-11 (vrho), 7.3e-11 (vsigma) and 1.7e-7 (vtau, at n = 1e-5, s = 1, α = 3, where
  vtau is about −1.5e-5) relative on the restricted grid (section 7). The rule-8 vtau
  difference is within the 1e-6 per-entry tolerance on that grid but is not small against
  eps; if rule 8 is kept, oracle checks compare against the BigFloat evaluation of the
  equations as PureXC states them, not against Libxc directly. The alternative is to copy
  Libxc's σ_αβ clamp and its ε_ζ in ε_σ.

## 9. Libxc oracle

- Identifier `mgga_c_tpss` (number 231), Libxc 7.0.0 (Libxc_jll 7.0.0+2, Libxc.jl 0.3.27),
  `n_spin = 1` and `2`. Inputs `rho`, `sigma`, `tau`; `lapl` is passed and ignored.
- Flags: exc, vxc, fxc, enforce_fhc, needs_tau, dim3. Supported derivatives [0, 1, 2].
- External parameters reported by the API: `_beta` = 0.06672455060314922, `_d` = 2.8,
  `_C0_c0` = 0.53, `_C0_c1` = 0.87, `_C0_c2` = 0.5, `_C0_c3` = 2.26.
- Thresholds reported by the API: dens_threshold 1.0e-15, sigma_threshold
  1.0000000000000027e-20, tau_threshold 1.0e-20, zeta_threshold 2.220446049250313e-16.

Agreement of (E1)–(E7), evaluated in 256-bit BigFloat (with Libxc's ε_ζ in ε_σ, rule 8's
Libxc variant, so that the comparison isolates everything else) with derivatives by
automatic differentiation, with Libxc in Float64, at the values after rules 2–4 (orders
0–2; grid of `mgga/mgga_x_tpss.md` section 9 including s = 0): largest relative difference,
restricted: 3.7e-12 (zk), 1.4e-12 (vrho), 3.1e-12 (vsigma), 1.9e-11 (vtau), 2.1e-12 (v2rho2),
2.4e-12 (v2rhosigma), 5.0e-12 (v2rhotau), 2.1e-12 (v2sigma2), 5.8e-10 (v2sigmatau), 6.4e-12
(v2tau2); polarized (ζ ∈ {0.25, −0.6, 0.95}): 7.9e-11, 1.8e-11, 2.8e-10, 1.6e-11, 2.3e-11,
1.8e-11, 1.1e-11, 4.4e-11, 6.3e-10, 1.6e-11. The largest values are at the largest s and
density; the cause (PBE's large-t cancellation, `gga/gga_c_pbe.md` section 7, in either
code) is not checked separately for this functional.

Low densities, n ∈ [1e-10, 1e-6] (9 points log-spaced; the design grid starts at 1e-10),
s ∈ {1e-3, 0.01, 0.3, 1, 3, 10}, the same α and ζ sets, orders 0–1 only (order 2 not
checked in this band), with the floors of rules 2–4 applied: largest relative difference
with Libxc's ε_ζ in ε_σ, restricted 2.0e-11 (zk), 1.8e-11 (vrho), 2.7e-11 (vsigma), 6.2e-11
(vtau); polarized 9.4e-11, 9.0e-11, 2.5e-9, 3.0e-11. With rule 8 as stated: restricted
2.3e-11, 1.1e-11, 6.9e-11, 1.9e-10; polarized 3.5e-10, 2.0e-10, 2.6e-7 (vsigma, at
ζ = 0.95, n = 3.2e-9, s = 3, α = 0.5), 9.8e-11. The rule-8 difference is larger at
polarized low-density points than the restricted bound of section 7.

τ below τ_thr on the design grid: the design's τ range [τ^W, 10τ^W] at small s and low
density lies partly or wholly under τ_thr = 1e-20, since τ^W = s²(3π²)^{2/3} n^{5/3}/2.
τ^W < τ_thr for n < (2τ_thr/((3π²)^{2/3} s²))^{3/5}: restricted, n < 1.56e-9 at s = 1e-3
(10τ^W < τ_thr for n < 3.9e-10) and n < 9.8e-11 at s = 0.01; a ζ = 0 channel (τ^W_σ =
τ^W/2) at n < 2.36e-9 (s = 1e-3) and n < 1.49e-10 (s = 0.01). At s = 0 the range is the
single point τ = 0 at every n. At such points rule 3 raises τ, so z and α are not the
grid's intended values; the test labels them "τ floored". Measured at 22 restricted
τ-floored points (n ∈ [1e-10, 1.5e-9], s ∈ {1e-3, 0.01}, τ/τ^W ∈ {1, 1.5, 3, 10}), orders
0–1: largest relative difference 5.3e-12 (zk), 2.7e-12 (vrho), 1.5e-11 (vsigma), 1.5e-11
(vtau), the same with either ε_σ variant.

Near full polarization Libxc is not a reference for the minority channel's derivatives
(section 7, Libxc behavior): polarized oracle points with 2n_σ/n_r below about 1e-6, and all
points with 2n_σ/n_r at or below about ε_ζ (among them ζ = ±(1 − ε_ζ) and the design's fully
polarized points at n_r > 9.0072, where the empty channel is raised to n_thr), are compared against the BigFloat evaluation
only, with Libxc's difference recorded.

Reference values (Libxc 7.0.0, Float64; last column: largest relative difference of the
BigFloat evaluation (with Libxc's ε_ζ in ε_σ) from the Libxc values, orders 0–2 for the
restricted rows and orders 0–1 for the polarized rows):

| input | zk; vrho; vsigma; vtau | rel. diff |
|---|---|---|
| n = 1.0e-6, σ = 1.0e-14, τ = 2.0e-9 | −0.001915021036430697; −0.006451177874901656; 142010.8563407615; 0.08835015116425256 | 1.3e-13 |
| n = 0.01, σ = 0.001, τ = 0.05 | −0.0021252687747170614; −0.011232022262641127; 0.03357865388226969; 1.6921457303227603e-5 | 4.2e-14 |
| n = 1.0, σ = 0.5, τ = 0.3 | −0.06846055013089888; −0.08253267577117558; 0.006789714509409219; −0.0049914775045819424 | 3.9e-15 |
| n = 100.0, σ = 1.0e4, τ = 200.0 | −0.11151017355427764; −0.12331052357385391; 1.0937597673688268e-5; −0.00010542193006081582 | 7.9e-16 |
| (n_α, n_β) = (0.3, 0.1), (σ_αα, σ_αβ, σ_ββ) = (0.02, 0.005, 0.01), (τ_α, τ_β) = (0.1, 0.05) | −0.056831992003615266; −0.05578728734386982, −0.10182145890185124; 0.01437402985083721, 0.028911482030504514, 0.014190564648392873; −0.0003156650876537573, −0.00031566508765375775 | 3.3e-15 |
| (1.0, 0.001), (0.5, 1e-4, 1e-6), (0.3, 1e-3) | −0.03455186580753686; −0.044819740549268496, −0.328060974610098; 0.009075909909680994, 0.01940608285899806, −0.5530056523189611; −0.010209534483282162, −0.010209534483280639 | 1.4e-13 |

With rule 8 as PureXC states it (exact ζ = 1 in ε_σ), Libxc differs additionally at every
point, not only near z = 1: on the restricted grid by up to 6.5e-11 (zk), 4.2e-11 (vrho),
7.3e-11 (vsigma) and 1.7e-7 (vtau, at n = 1e-5, s = 1, α = 3, where vtau is about −1.5e-5);
section 7. Oracle checks of rule 8 as written therefore compare against the BigFloat
evaluation, with Libxc's ε_ζ variant used only to confirm everything else.

Rule-8 label (for the Libxc comparison). Two BigFloat evaluations are made at each oracle
point: R8, the equations with rule 8 as stated, and LX, the same with Libxc's ε_ζ in ε_σ. An
entry is labeled RULE8 when R8 and LX differ in it by more than 1e-6 relative; the label is a
property of the formula at the point, independent of the rounding of PureXC or Libxc. PureXC
is asserted against R8 at every entry, labeled or not (1e-6 in Float64, the Float32 bound in
Float32). For a RULE8 entry the Libxc comparison is Libxc against LX (Libxc's own error is
recorded); RULE8 entries are counted under their own count, separate from the known
differences (Libxc's error against BigFloat above 1e-6) and from the ε_ζ straddles, so that a
PureXC error cannot be absorbed by either. Measured (512-bit BigFloat, central differences,
orders 0–2; 27 values of n log-spaced over [1e-10, 1e3] × s ∈ {0.01, 0.3, 1, 3, 10} ×
α ∈ {0.01, 0.5, 1, 3}, restricted and ζ ∈ {0, 0.25, −0.6, 0.95} built as above; 83160
entries): one entry above 1e-6, v2sigma2 αβ-αβ at n = 316, s = 1, α = 0.01, ζ = 0.95
(3.8e-6). Largest R8–LX differences otherwise: restricted 1.7e-7 (vtau, n = 1e-5, s = 1, α = 3);
polarized 6.6e-7 (v2sigma2 αα-αβ, n = 1e3, s = 3, α = 0.01, ζ = 0.95), 4.8e-7 (v2rhosigma
α-αβ), 4.4e-7 (vsigma_αα), 2.6e-7 (vsigma_αβ). The full 131-point grid of the design is not
measured here, so the RULE8 count there must be computed, not taken from this sample.

Second-order reference values at the rows above, with rule 8 as PureXC states it (exact ζ = 1
in ε_σ): (E1)–(E7) with the forms of section 4 (form 6 included), evaluated in 1024-bit
BigFloat at the values after rules 2–6, applied in exact arithmetic to the Float64 inputs;
derivatives by central differences (step 1e-70 relative to each input); constants the decimal
values of section 5 (the Float64-rounded constants change no entry by more than 4.0e-15).
Polarized fields in the order of `mgga/mgga_x_tpss.md` section 3. Last column: largest relative
difference from Libxc 7.0.0's order-2 values at the point; in parentheses the same with Libxc's
ε_ζ in ε_σ, which isolates rule 8 (section 7). The first polarized row's 1.5e-9 is
v2sigma2 αα-ββ = −0.00108843536920 (rule 8).

| input | v2rho2; v2rhosigma; v2rhotau; v2sigma2; v2sigmatau; v2tau2 | rel. diff |
|---|---|---|
| n = 1.0e-6, σ = 1.0e-14, τ = 2.0e-9 | −7722.431307755075; 2.4726519633112805e11; −155275.66131371184; −1.9385368355368387e19; 2.113099099992064e13; −1.2990199274833621e8 | 1.1e-10 (Libxc ε_ζ variant: 1.3e-13) |
| n = 0.01, σ = 0.001, τ = 0.05 | −4.315988530922708; 15.970036839912346; 0.005065419647003711; −80.8945852395145; 0.00853016951750598; −0.0010125327923868597 | 7.4e-11 (Libxc ε_ζ variant: 4.2e-14) |
| n = 1.0, σ = 0.5, τ = 0.3 | −0.002707324320738779; −0.006528014713591661; 0.003918950142750573; 0.005463564841918489; −0.021020190850640028; 0.05361982436973477 | 1.9e-11 (Libxc ε_ζ variant: 4.3e-15) |
| n = 100.0, σ = 10000.0, τ = 200.0 | −6.945533225200358e-5; −1.309949015260927e-7; 9.90827003470049e-7; 1.9707664556731684e-10; −2.1999445042144508e-8; 1.644666047657577e-6 | 4.4e-12 (Libxc ε_ζ variant: 5.1e-16) |

- (n_α, n_β) = (0.3, 0.1), (σ_αα, σ_αβ, σ_ββ) = (0.02, 0.005, 0.01), (τ_α, τ_β) = (0.1, 0.05); rel. diff 1.5e-09 (Libxc ε_ζ variant: 4.6e-14):
  v2rho2 = (0.034894620801452815, −0.12670755866097802, 0.29088224382012196)
  v2rhosigma = (−0.047354961561762776, −0.09605097645825673, −0.04709218178465097, −0.023441538774162538, −0.04720583548506905, −0.023314182937473234)
  v2rhotau = (0.001374217649449816, 0.001374217649449816, −0.002548971919827465, −0.002548971919827465)
  v2sigma2 = (0.008735157635050445, 0.02433630461086042, −0.0010884353692012033, 0.0652425589343996, 0.005738186533558398, 0.011211056723024188)
  v2sigmatau = (−0.015532290897529995, −0.015532290897529995, −0.03324294440047018, −0.03324294440047018, −0.01308676378228772, −0.01308676378228772)
  v2tau2 = (0.0065904612200749545, 0.0065904612200749545, 0.0065904612200749545)
- (n_α, n_β) = (1.0, 0.001), (σ_αα, σ_αβ, σ_ββ) = (0.5, 0.0001, 1.0e-6), (τ_α, τ_β) = (0.3, 0.001); rel. diff 1.0e-10 (Libxc ε_ζ variant: 4.8e-12):
  v2rho2 = (0.001275557067257561, 0.022902995060480453, 11.94581050562297)
  v2rhosigma = (−0.00771484587625809, −0.019226797842172856, 1.0645044481152566, −0.175162978178902, −0.4120805255862854, −2208.7829280573496)
  v2rhotau = (0.007818782305070554, 0.007818782305070554, 0.32710254469626554, 0.32710254469626554)
  v2sigma2 = (0.010898134025903582, 0.026544640026561424, −2.2351245615628077, 0.0664984793463231, −6.071766987507807, 1.1859757190271092e6)
  v2sigmatau = (−0.040335896794307435, −0.040335896794307435, −0.08898471919653457, −0.08898471919653457, 3.6849928939421566, 3.6849928939421566)
  v2tau2 = (0.10241042258494695, 0.10241042258494695, 0.10241042258494695)
