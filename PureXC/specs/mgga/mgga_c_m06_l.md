# mgga_c_m06_l: Minnesota M06-L correlation

## 1. Identifier

- Libxc identifier `mgga_c_m06_l`, number 233 (Libxc name "Minnesota M06-L correlation
  functional").
- Family meta-GGA, kind correlation. No Laplacian dependence.
- Spin cases: spin-restricted (inputs n, σ, τ) and spin-polarized (inputs n_α, n_β, σ_αα,
  σ_αβ, σ_ββ, τ_α, τ_β).
- Used with `mgga/mgga_x_m06_l.md` as the M06-L functional.

## 2. References

- [M06L] Y. Zhao and D. G. Truhlar, J. Chem. Phys. 125, 194101 (2006),
  doi:10.1063/1.2370993. Read for this spec (author copy with a handwritten correction,
  comp.chem.umn.edu/openmolcas/759corM06-L.pdf): Eqs. (1)–(5), (12)–(18), (20)–(21) and
  Table I.
- [VS98] T. Van Voorhis and G. E. Scuseria, J. Chem. Phys. 109, 400 (1998),
  doi:10.1063/1.476577. Source of the form of h and of α_ss, α_ab. **Not read** (no
  accessible copy); the α values come from Libxc's API.
- [M05] Y. Zhao, N. E. Schultz and D. G. Truhlar, J. Chem. Phys. 123, 161103 (2005),
  doi:10.1063/1.2126975, and [B97] A. D. Becke, J. Chem. Phys. 107, 8554 (1997),
  doi:10.1063/1.475007: origin of the g functions and of γ_ss, γ_ab. **Not read**; [M06L]
  states the g functions and the γ values in full (Eqs. (13), (15), (18)).
- [Stoll] H. Stoll, C. M. E. Pavlidou and H. Preuß, Theor. Chim. Acta 49, 143 (1978):
  the partition of the uniform-gas correlation energy cited by [M06L] (its reference 100).
  **Not read**; the partition used is stated in section 4 and settled by Libxc's outputs.
- [M06] Y. Zhao and D. G. Truhlar, Theor. Chem. Acc. 120, 215 (2008),
  doi:10.1007/s00214-007-0310-x. Listed by Libxc for this functional. **Not read**.
- [PW92] through `lda/lda_c_pw_mod.md`.
- Libxc's API describes its parameter `_Fermi_D_cnst` as "Constant for the correction term
  similar to 10.1063/1.2800011". That paper was **not read** (the DOI did not resolve in a
  search); the correction is specified from Libxc's outputs (section 4, (E7)).

## 3. Variables and units

Hartree atomic units. Per spin channel σ ∈ {α, β}:

| symbol | meaning | unit |
|---|---|---|
| n_σ, n = n_α + n_β | spin and total densities | bohr⁻³ |
| σ_σσ = ∇n_σ·∇n_σ | contracted spin-density gradient (Libxc input) | bohr⁻⁸ |
| τ_σ = ½ Σ_i \|∇ψ_iσ\|² | spin kinetic energy density, **with** the factor ½ (Libxc's convention; Libxc input) | hartree bohr⁻³ |
| x_σ² = σ_σσ / n_σ^{8/3} | squared reduced spin gradient, [M06L] Eq. (1) | — |
| t̃_σ = τ_σ / n_σ^{5/3} | reduced kinetic energy density (Libxc convention) | — |
| C_F = (3/5)(6π²)^{2/3} | [M06L] Eq. (3) | — |
| z_σ = 2 t̃_σ − C_F | [M06L] Eq. (3) with the kinetic energy density **without** ½ (section 8) | — |
| x_αβ² = x_α² + x_β², z_αβ = z_α + z_β | [M06L] after Eq. (13) | — |
| D_σ | self-interaction correction factor, [M06L] Eq. (16) | — |
| e_{c}^{UEG}(n_α, n_β) | uniform-gas correlation energy per volume, PW92 (`lda/lda_c_pw_mod.md`) | hartree bohr⁻³ |
| e | correlation energy per volume | hartree bohr⁻³ |

Spin-restricted inputs are totals, n, σ = ∇n·∇n and τ = τ_α + τ_β; the restricted case is
n_α = n_β = n/2, σ_αα = σ_ββ = σ/4, τ_α = τ_β = τ/2.

Unit of τ and the conversion from a τ without ½: as in `mgga/mgga_x_m06_l.md` section 3. In
terms of Libxc's τ, z_σ = 0 in the uniform gas (τ_σ = (3/10)(6π²)^{2/3} n_σ^{5/3}) and
D_σ = 1 − τ_σ^W/τ_σ with τ_σ^W = σ_σσ/(8 n_σ), the von Weizsäcker kinetic energy density
in the same convention.

Output layout: as in `mgga/mgga_x_m06_l.md` section 3.

## 4. Equations

(E1) Total correlation energy, [M06L] Eq. (17):

    E_c = E_c^{αβ} + E_c^{αα} + E_c^{ββ}

(E2) Opposite-spin part, [M06L] Eq. (12):

    E_c^{αβ} = ∫ d³r e_{αβ}^{UEG} [ g_{αβ}(x_αβ²) + h_{αβ}(x_αβ², z_αβ) ]

(E3) Same-spin part, [M06L] Eq. (14), with the correction factor F_σ of (E7) on the g term
only (section 8):

    E_c^{σσ} = ∫ d³r e_{σσ}^{UEG} [ g_{σσ}(x_σ²) F_σ + h_{σσ}(x_σ², z_σ) ] D_σ

(E4) B97-type functions, [M06L] Eqs. (13) and (15) (with x_α in Eq. (15) read as x_σ,
section 8):

    g_{ab}(y) = Σ_{i=0}^{4} c_{ab,i} u^i,   u = γ y / (1 + γ y),   ab ∈ {αβ, σσ}

with y = x_αβ² and γ = γ_αβ for (E2), y = x_σ² and γ = γ_σσ for (E3).

(E5) VS98 function, [M06L] Eqs. (4)–(5), with d_{ab,5} = 0 (from Libxc's API; see section 8):

    γ_h(y, z) = 1 + α (y + z)
    h_{ab}(y, z) = d_{ab,0}/γ_h + (d_{ab,1} y + d_{ab,2} z)/γ_h² + (d_{ab,3} y² + d_{ab,4} y z + d_{ab,5} z²)/γ_h³

with α = α_αβ, y = x_αβ², z = z_αβ for (E2) and α = α_σσ, y = x_σ², z = z_σ for (E3).

(E6) Self-interaction correction factor, [M06L] Eq. (16), in Libxc's τ:

    D_σ = 1 − x_σ² / (4 (z_σ + C_F)) = 1 − x_σ²/(8 t̃_σ) = 1 − σ_σσ / (8 n_σ τ_σ)

(E7) Correction factor on the same-spin g term (Libxc; not in [M06L]):

    F_σ = 1 − exp(−4 t̃_σ² / c_D²),   c_D = 1e-10

F_σ = 1 to Float64 precision unless t̃_σ ≲ 3e-10, i.e. τ_σ ≲ 3e-10 n_σ^{5/3} (in practice τ at
or near its floor with σ_σσ small). Found from Libxc 7.0.0 outputs: polarized
(n_α, n_β) = (0.3, 1.0), σ = (0.02, 0, 0) (σ_ββ at its floor), τ_α = 0.5 and
τ_β ∈ {1e-9, 1e-10, 5e-11, 2e-11, 1e-12}: (E1)–(E9) with F_σ on the g term only reproduce
Libxc's zk to ≤ 2.1e-14; without F_σ the differences are 4.0e-2 to 3.4, with F_σ also on the
h term 0.10 to 8.6. Libxc's API reports c_D as `_Fermi_D_cnst` = 1e-10.

(E8) Uniform-gas energies, Stoll partition ([M06L] text after Eq. (16)), with PW92 of
`lda/lda_c_pw_mod.md`, e_c^{UEG}(n_α, n_β) = n ε_c(r_s, ζ):

    e_{σσ}^{UEG} = e_c^{UEG}(n_σ, 0) = n_σ ε_c(r_s(n_σ), 1) = n_σ G(r_s(n_σ); set 1)
    e_{αβ}^{UEG} = e_c^{UEG}(n_α, n_β) − e_{αα}^{UEG} − e_{ββ}^{UEG}

with G and set 1 of `lda/lda_c_pw.md` (E1)–(E2) and the constants of `lda/lda_c_pw_mod.md`.
Building ε_c from `lda_c_pw_mod` (not `lda_c_pw`) is checked against Libxc (section 5).

(E9) Energy density:

    e = e_{αβ}^{UEG} [ g_{αβ} + h_{αβ} ] + Σ_σ e_{σσ}^{UEG} [ g_{σσ}(x_σ²) F_σ + h_{σσ}(x_σ², z_σ) ] D_σ

Restricted: (E9) at n_α = n_β = n/2, σ_αα = σ_ββ = σ/4, τ_α = τ_β = τ/2.

The energy does not depend on σ_αβ: x_αβ² is x_α² + x_β², not a function of ∇n. Libxc
reports vsigma_αβ = 0 and zero for every second derivative involving σ_αβ.

Properties: in the uniform gas (x = 0, z = 0) D = 1, F = 1, g = c_0, h = d_0, and
c_{αβ,0} + d_{αβ,0} = c_{σσ,0} + d_{σσ,0} = 1 ([M06L] Eqs. (20)–(21); exact in decimal), so
e = e_c^{UEG}(n_α, n_β). For a one-electron density (τ_σ = τ_σ^W) D_σ = 0. e can be
positive (section 9, rows with zk > 0).

### Forms for automatic differentiation

All derivatives in PureXC are taken by AD of the formula as written, so the following forms
are part of the spec. Each was checked in Float64 with nested ForwardDiff against the
256-bit BigFloat value of (E1)–(E9).

(F1) Same-spin terms in their own channel's variables: e_{σσ}^{UEG} = n_σ G(r_s(n_σ); set 1)
and x_σ², t̃_σ, D_σ, F_σ from (n_σ, σ_σσ, τ_σ) only, never through (r_s, ζ). Then the
same-spin term of channel β has exactly zero derivative with respect to n_α. Libxc does not
have this property in its outputs: at (n_α, n_β) = (0.01, 1e-6), σ = (1e-3, 0, σ_floor),
τ = (0.05, τ_floor) Libxc's v2rhosigma_{α,ββ} differs from the exact value by 2.3e-3
relative (Float64 AD of (F1)–(F4): 1.9e-14). The mechanism in Libxc was not checked.

(F2) Opposite-spin uniform-gas energy without cancellation. The difference in (E8) cancels
when one channel is small: its relative error is about eps·n_maj/n_min. Measured, Libxc
against the exact value at σ, τ scaled with the channel (s = 0.3, a = 0.5 as in section 9):
(n_α, n_β) = (1, 1e-8): up to 9.8e-8 (v2rhotau_ββ); (1, 1e-11): 6.0e-5; (100, 1e-11):
7.6e-3; (1000, 1e-12) (a raised channel, section 7): 3.6 in v2rho2_ββ. Use instead, with
the larger channel called a and the smaller b (n_a ≥ n_b; the expression is the same
function for either labelling), q = n_b/n, u_b = 2n_b/n, u_a = 2n_a/n, ζ_a = (n_a − n_b)/n,
r₁ = r_s(n), r₂ = r_s(n_a), r_b = r_s(n_b), and G_j(r) = G(r; set j) of
`lda/lda_c_pw.md` (E1) with the `lda_c_pw_mod` constants:

    e_{αβ}^{UEG} = n_b G₁(r₁) + n_a ΔG − n_b G₁(r_b)
                   + n [ α_c(r₁) f(ζ_a)/f''(0) · (1 − ζ_a⁴) − (G₁(r₁) − G₀(r₁)) (1 − f(ζ_a) ζ_a⁴) ]

where α_c = −G₂ and

    δ = r₁ − r₂ = r₂ · expm1( −log1p(n_b/n_a) / 3 )
    Q(r) = β₁ r^{1/2} + β₂ r + β₃ r^{3/2} + β₄ r²            (set 1)
    ΔQ = Q(r₁) − Q(r₂) = δ [ β₁/(√r₁ + √r₂) + β₂ + β₃ (r₁ + √(r₁r₂) + r₂)/(√r₁ + √r₂) + β₄ (r₁ + r₂) ]
    ΔL = log1p( −ΔQ / ( Q(r₁) (1 + 2A Q(r₂)) ) )            (= ln(1 + 1/(2AQ(r₁))) − ln(1 + 1/(2AQ(r₂))))
    ΔG = G₁(r₁) − G₁(r₂) = −2A [ α₁ δ ln(1 + 1/(2A Q(r₁))) + (1 + α₁ r₂) ΔL ]   (set-1 A, α₁)
    1 − ζ_a⁴ = u_a u_b (1 + ζ_a²)
    1 − f(ζ_a) = [ −2^{4/3} expm1( (4/3) log1p(−q) ) − u_b^{4/3} ] / (2^{4/3} − 2)
    1 − f ζ_a⁴ = (1 − ζ_a⁴) + ζ_a⁴ (1 − f)

(the first line is the identity n ε_c(r₁, ζ) = n G₁(r₁) − n(G₁ − G₀)(1 − fζ⁴)
+ n α_c f/f''(0) (1 − ζ⁴) of `lda/lda_c_pw.md` (E4), with n G₁(r₁) − n_a G₁(r₂) written as
n_b G₁(r₁) + n_a ΔG). The identity was checked in BigFloat to ≤ 1.9e-16 relative at eight
points from (0.5, 0.5) to (1000, 1e-12). In Float64, value, gradient and Hessian by AD agree
with the exact difference to ≤ 1.5e-14 relative at those points, where the plain difference
loses up to 3.8e-2 (value), 0.37 (gradient) and 8.7e-2 (Hessian) at (1000, 1e-12). The
same check with ΔL written as the difference of two log1p terms lost 3e-13 (value) and
6e-12 (gradient) at (1e-10, 1e-12); the single log1p above does not.

(F3) D_σ = 1 − σ_σσ/(8 n_σ τ_σ). Not (8 n_σ τ_σ − σ_σσ)/(8 n_σ τ_σ): AD of that quotient
forms its τ derivative as a difference of two nearly equal products (measured: ∂D/∂τ_β with
relative error 4.3e-7 and vtau_β 2.8e-7 at (n_β, σ_ββ, τ_β) = (1e-3, 1e-32, 1e-20); with
1 − σ/(8nτ): 1.9e-14). With rule 2 of section 7, σ_σσ = 8 n_σ τ_σ after lowering gives
D_σ = 0 exactly in this form.

(F4) F_σ = −expm1(−4 t̃_σ²/c_D²).

(F5) 1 ± ζ only as u_a = 2n_a/n and u_b = 2n_b/n (as in `lda/lda_c_pw.md`), never as 1 ± a
rounded ζ.

With (F1)–(F5), Float64 AD agrees with the exact values at orders 0–2 to ≤ 6.6e-14 relative
at six polarized points, among them (0.01, 1e-6) and (0.01, 1e-3) with τ_β at its floor and
(100, 1e-11), (1, 1e-8) with small channels (Libxc at the same points: up to 2.3e-3).

## 5. Constants

| constant | value | source | status |
|---|---|---|---|
| c_{αβ,0} … c_{αβ,4} | 0.6042374, 177.6783, −251.3252, 76.35173, −12.55699 | [M06L] Table I (column c_{Cαβ,i}); Libxc API `_cab0`…`_cab4` (identical) | paper |
| c_{σσ,0} … c_{σσ,4} | 0.5349466, 0.5396620, −31.61217, 51.49592, −29.19613 | [M06L] Table I (c_{Cσσ,i}); API `_css0`…`_css4` | paper |
| d_{αβ,0} … d_{αβ,5} | 0.3957626, −0.5614546, 0.01403963, 0.0009831442, −0.003577176, 0 | [M06L] Table I (d_{Cαβ,i}; d_{αβ,0} by the constraint Eq. (20)); API `_dab0`…`_dab4` (identical); d_{αβ,5} = 0 from API `_dab5` | paper (d₀…d₄); checked against Libxc (d₅) |
| d_{σσ,0} … d_{σσ,5} | 0.4650534, 0.1617589, 0.1833657, 0.0004692100, −0.004990573, 0 | [M06L] Table I (d_{Cσσ,i}); API `_dss0`…`_dss4`; d_{σσ,5} = 0 from API `_dss5` | paper (d₀…d₄); checked against Libxc (d₅) |
| γ_αβ, γ_σσ | 0.0031, 0.06 | [M06L] Eq. (18); API `_gamma_ab`, `_gamma_ss` | paper |
| α_αβ, α_σσ | 0.00304966, 0.00515088 | [M06L] says they are taken from [VS98] and does not print them; Libxc API `_alpha_ab`, `_alpha_ss` (also the defaults of Libxc's `mgga_c_vsxc`) | checked against Libxc |
| c_D | 1e-10 | Libxc API `_Fermi_D_cnst`; not in [M06L] | checked against Libxc |
| C_F | (3/5)(6π²)^{2/3} = 9.115599744691194… | [M06L] Eq. (3) | paper |
| PW92 | the constants of `lda/lda_c_pw_mod.md` (A = 0.0310907, 0.01554535, 0.0168869; f''(0) exact) | [M06L] cites Perdew and Wang (its reference 3) without constants | checked against Libxc |

On PW92: (E9) built on `lda_c_pw_mod` reproduces Libxc's zk to ≤ 4.8e-15 at four restricted
points and one polarized point; built on `lda_c_pw` (the [PW92] Table I constants and
f''(0) = 1.709921) it differs by up to 8.3e-6 (restricted) and 3.4e-6 (polarized). The variant is also the one Libxc's
source uses for this functional.

## 6. Building blocks

- `lda/lda_c_pw_mod.md` (and the formula of `lda/lda_c_pw.md`): e_c^{UEG}, G, sets 0–2,
  f(ζ), f''(0), and rule 3 on ε_ζ.
- `mgga/mgga_c_m06_2x.md`: the same functional form as (E2)–(E9) with other constants (its
  (E2)–(E9)). Where the two differ in the form to use, this spec's (F3) supersedes the
  "Form to use" of its (E7): D_σ = 1 − σ_σσ/(8 n_σ τ_σ), not (8 n_σ τ_σ − σ_σσ)/(8 n_σ τ_σ)
  (measurement under (F3)). A shared implementation uses (F3) for both functionals;
  `mgga_c_m06_2x.md` (E7) is to be amended to match (open, for the coordinator).
- The VS98 function h (E5) is shared with `mgga/mgga_x_m06_l.md` (E5) (different α and d).
- The B97-type g (E4) is the power series in u = γy/(1 + γy) of [B97]; note that M06-L
  uses y = x_α² + x_β² for the opposite-spin part, not the average (x_α² + x_β²)/2 that B97
  itself uses.

## 7. Domain, thresholds and limits

Domain: n_α, n_β ≥ 0, σ_αα, σ_ββ ≥ 0, τ_α, τ_β ≥ 0 (restricted n, σ, τ ≥ 0). A negative or
non-finite input is a caller error (design: throws), as is σ_αβ² > σ_αα σ_ββ beyond a
rounding bound. γ_h has no zero in the domain: τ ≥ 0 gives z_σ ≥ −C_F, so
γ_h ≥ 1 − α_σσ C_F = 0.95305 (same-spin) and ≥ 1 − 2 α_αβ C_F = 0.94440 (opposite-spin).
u in (E4) lies in [0, 1).

### PureXC rule

Parameters, defaults as Libxc 7.0.0 reports them for this functional: density threshold
n_thr = 1e-12; gradient threshold σ_thr = 1.0000000000000021e-16; kinetic-energy threshold
τ_thr = 1e-20; spin-polarization threshold ε_ζ = 2.220446049250313e-16. Applied as follows
(application checked against Libxc, see below):

1. If the total density n < n_thr (strict), the energy and every derivative are zero.
2. Polarized: each channel density is raised to n_σ' = max(n_σ, n_thr); τ_σ is raised to
   max(τ_σ, τ_thr) (the threshold itself); σ_σσ is raised to max(σ_σσ, σ_thr²) (the
   **square**, 1.0000000000000042e-32) and then lowered to min(σ_σσ, 8 n_σ' τ_σ) with the
   raised values. Restricted: n is not raised (n ≥ n_thr after rule 1); τ := max(τ, τ_thr),
   σ := min(max(σ, σ_thr²), 8 n τ), then the halving of (E9).
3. Same-spin screening: if a channel's density is at or below the threshold (polarized:
   the caller's n_σ ≤ n_thr; restricted: n/2 ≤ n_thr), its uniform-gas energy e_{σσ}^{UEG}
   is replaced by **zero everywhere it appears**: the same-spin term of (E9) vanishes and
   e_{αβ}^{UEG} = e_c^{UEG}(n_α', n_β') − Σ over the unscreened channels of e_{σσ}^{UEG}. In
   the form (F2) this means adding n_σ' G₁(r_s(n_σ')) back for each screened channel.
4. In the PW92 spin interpolation, rule 3 of `lda/lda_c_pw.md` applies to the factor
   u_b^{4/3} of (F2), with u_b formed from the raised channels: replaced by ε_ζ^{4/3} when
   u_b < ε_ζ. In addition, a same-spin term (with its e_{σσ}^{UEG} factor) of a channel with
   u_σ ≤ ε_ζ is zero, even when that channel is above n_thr; e_{αβ}^{UEG} is not changed by
   this clause. This is the same rule as `mgga/mgga_c_m06_2x.md` rule 6. With n_thr = 1e-12
   both clauses need n' > 2 n_thr/ε_ζ ≈ 9007, off the oracle grid. Not decidable against
   Libxc in detail: at (n_α, n_β) = (2e4, 0), σ_αα = 1e3, τ_α = 3e4, Libxc's vrho_β differs
   from the exact value by 5.8e-2 with or without the u_b^{4/3} replacement, and that
   replacement changes it by 3e-6 (measured; section 9). For the same-spin clause, at
   n_α = 2e4, σ = (1e3, 0, 0), τ = (3e4, τ_β^{LSDA}(n_β)), Libxc gives vtau_β = 0 at
   n_β = 1.6e-12 and 1.8e-12 (u_b = 0.72 ε_ζ and 0.81 ε_ζ, channel above n_thr: no
   contribution through τ_β), and vtau_β = −3.0108782868660996e6 at n_β = 2.0e-12
   (u_b = 0.90 ε_ζ) and −2.4785802262380915e6 at 2.25e-12 (u_b = 1.013 ε_ζ). The switch is
   thus near u_b = ε_ζ but not at it; its position follows Libxc's rounding of n and ζ
   (n_α − n_β and n_α + n_β round to the same Float64 for n_β below half an ulp of n_α,
   3.6e-12 here), which was not examined further. Points between the two switch positions
   lie within rounding of 1 − ζ = ε_ζ.
5. Every derivative is taken at the raised or lowered values, as partial derivatives of
   (E9) there; the dependence of the lowered σ on n and τ, and the switch of rule 3, are not
   differentiated. The energy output is e = n·e_r/n_r with the caller's n, where e_r is
   (E9) at the raised values and n_r = n_α' + n_β', so that e/n equals Libxc's zk (as in
   `gga/gga_c_pbe.md` rule 2).

The design's note "τ is raised to the von Weizsäcker bound" does not describe Libxc for this
functional: σ is lowered, τ is not raised (measured, Libxc behavior bullet for rule 2).

Rule 3 makes the outputs jump where a channel crosses n_thr: the same-spin uniform-gas
energy is small there but its density derivative is not. Measured below (n_β = 1e-12 →
1.0000001e-12: v2tau2_ββ by 17 %; vrho_β is −0.57305 below and −0.57275 above, an absolute change of
3.0e-4).

### Libxc behavior (information; checked against Libxc 7.0.0 outputs)

- Rule 1: unpolarized n = 0.999e-12 gives zk = 0, n = 1.0e-12 gives
  zk = −6.469400669392485e-5 (σ = 0, τ = τ^{LSDA}(n)). Polarized (4e-13, 5e-13) and
  (4.99e-13, 5e-13) give zero; (5e-13, 5e-13) gives zk = −6.654280305579215e-5 at
  σ = (0, 0, 0), τ = (0, 0) (all at their floors, both channels raised to n_thr), and
  zk = −6.854190017284533e-5 at σ = (0, 0, 0), τ_σ = τ_σ^{LSDA}(n_σ) = (3/10)(6π²)^{2/3} n_σ^{5/3}
  (Libxc's τ, with ½, at the caller's n_σ = 5e-13). The rule reproduces both to 6.6e-11.
  (With twice these τ_σ, the value of τ^{LSDA} without ½, Libxc gives −7.494769852364003e-5.)
- Rules 2, 3 and 5, polarized: (n_α, n_β) = (0.01, 0), (0.01, 5e-13) and (0.01, 1e-12) with
  σ = (1e-3, 0, 0), τ = (0.05, 0) give identical outputs (zk = 0.08505772110876361,
  vrho_β = −0.5730526366808162, vtau_β = −1.0759194732960556e6,
  v2rho2_ββ = 4.287498365223456e9); n_β = 1.0000001e-12 gives vrho_β = −0.5727499252829859,
  v2tau2_ββ = −4.9171910483824744e23 (−4.216168626628512e23 below). The rule reproduces
  these, and the same points with σ_ββ = 1e-18, τ_β = 1e-9, to ≤ 2.9e-5 (the residual is Libxc's error of (F2), n_α/n_β = 1e10); at
  n_α = 1e-11, where that error is small, to ≤ 2.4e-9.
- Rule 3, restricted: zk at n = 1.0e-12, 1.5e-12, 2.0e-12 is −6.469400669392485e-5,
  −7.555436212602306e-5, −8.353144300499209e-5, and at 2.001e-12 −8.551230955711292e-5.
  With e_{σσ}^{UEG} replaced by zero only in the same-spin terms (but kept in e_{αβ}^{UEG})
  the n = 1e-12 value would be −2.6458548524019317e-5; with all terms kept,
  −6.776117678956903e-5; with rule 3 as stated the rule reproduces Libxc to ≤ 4.1e-8 (σ = 0) and
  ≤ 1.9e-10 (σ = 1e-30) over n ∈ [1e-12, 3e-12].
- Rule 2, floors and lowering: restricted n = 3e-12, τ = τ^{LSDA}: σ ∈ {0, 0.5, 1.0} × σ_thr²
  give identical outputs (zk = −9.653229142264194e-5), 1.5 σ_thr² differs; n = 1e-11, σ = 0:
  τ ∈ {0, 0.5e-20, 1e-20} identical (zk = 2.2455544137823972e-5, vtau = −525.2355071215898),
  1.5e-20 differs. n = 0.1, τ = 0.05: σ ∈ {0.04, 0.05, 0.1} identical
  (zk = −0.028044696954813708, vsigma = 0.018011269574054724); polarized (0.1, 0.05),
  τ = (0.05, 0.02): σ_αα ∈ {0.04, 0.05, 0.1} identical. The rule reproduces the lowered-σ
  points to ≤ 2.0e-13 at orders 0–2.
- ζ threshold at large n: for this functional's n_thr the effect described in
  `mgga/mgga_x_m06_l.md` section 7 would need n > 9007; at n_α = 1000, 20 and 5 the outputs
  for n_β ∈ {0, 1e-16, …, 1e-12} are identical, as rules 2–3 state. The band where the
  exchange spec's β derivatives differ from Libxc (n > 2 n_thr/ε_ζ, n_β ≤ ε_ζ n/2, including
  n_β = 0) here starts at n ≈ 9007, above the oracle grid; inside it rule 4 applies.
- σ_αβ: Libxc clamps it (see `gga/gga_c_pbe.md`); this functional does not depend on it.

### Limits

- Uniform gas: e = e_c^{UEG} (section 4).
- One-electron densities (τ_σ = τ_σ^W, or σ lowered to 8 n_σ τ_σ by rule 2): D_σ = 0 and
  the same-spin term vanishes.
- τ_σ → 0 at fixed n_σ (with σ_σσ → 0): F_σ → 0 like 4t̃_σ²/c_D², so the same-spin g term
  vanishes; D_σ stays finite only because σ_σσ ≤ 8 n_σ τ_σ. Derivatives with respect to
  σ_σσ grow like 1/(8 n_σ τ_σ): Libxc vsigma = −5.840858766468187e17 at n = 1, σ = τ = 0
  (floors).
- Large x: u → 1, so g_{αβ} → Σ c_{αβ,i} = −9.2479226 and g_{σσ} → Σ c_{σσ,i} = −8.2377714
  (exact sums of the table values); h → 0 (like 1/x²).
- Conditioning of g: g_{αβ}(u) has a zero at u ≈ 0.93373 and g_{σσ}(u) at u ≈ 0.16062
  (no other zero on [0, 1]); Σ|c_{αβ,i}| = 518.52 and Σ|c_{σσ,i}| = 113.38, so near those
  zeros g has an absolute rounding error of about eps·518 (resp. eps·113) and no relative
  accuracy of its own (the sum with h and the other terms keeps e accurate except where e
  itself is small). The largest Libxc differences from BigFloat on grid A (section 9) are
  2.4e-10.
- As a channel empties, derivatives grow like powers of 1/n_σ (vtau_β = −1.08e6,
  v2tau2_ββ = −4.2e23 at (0.01, 0) raised, above).

## 8. Known misprints and ambiguities

- Kinetic energy density convention: as in `mgga/mgga_x_m06_l.md` section 8. [M06L]
  Eq. (2) has the ½, but Eq. (3) for z and Eq. (16) for D (which must vanish for one
  electron, as the text after Eq. (16) states) hold only for τ without ½. Resolved:
  z_σ = 2τ_σ/n_σ^{5/3} − C_F and D_σ = 1 − σ_σσ/(8 n_σ τ_σ) in Libxc's τ (checked against
  Libxc: section 9).
- [M06L] Eq. (15) writes x_α inside g_{σσ}; it is x_σ (the same-spin function of each
  channel). Resolved by Libxc's outputs.
- [M06L] Eq. (20) prints c_{Cαβ,i} + d_{Cαβ,i} = 1; the author copy has the handwritten
  correction "sub i should be sub 0" (the constraint is on i = 0, as in Eq. (21)), and
  Table I satisfies c₀ + d₀ = 1 for both spin pairs.
- α_αβ, α_σσ are not printed in [M06L]; values from Libxc's API (section 5).
- d₅: [M06L] sets d₅ = 0 in the text after Eq. (6) only for exchange (h_X). For correlation
  Eq. (5) keeps the d₅ z² term and Table I has no i = 5 row; d_{αβ,5} = d_{σσ,5} = 0 is the
  value Libxc's API reports (`_dab5`, `_dss5`; checked against Libxc).
- Stoll partition: [M06L] says e_{αβ}^{UEG}, e_{σσ}^{UEG} "can be extracted from the total
  UEG correlation energy density" (its reference 100) without formulas; (E8) is the
  partition that reproduces Libxc (checked against Libxc).
- (E7) is not in [M06L]: Libxc multiplies the same-spin g term (not the h term, and not
  the opposite-spin term) by F_σ (checked against Libxc, section 4). It changes the result
  only for t̃_σ ≲ 3e-10, but on the oracle grid such points occur (s = 0 with τ = 0 raised to
  τ_thr, wherever n_σ ≳ 5e-7).
- Same-spin screening (rule 3) removes e_{σσ}^{UEG} also from e_{αβ}^{UEG}; that is
  Libxc's choice, copied for the comparison (checked against Libxc).

## 9. Libxc oracle

- Identifier `mgga_c_m06_l` (number 233), Libxc 7.0.0 through Libxc.jl, `n_spin = 1` and
  `2`; call with `tau` (with ½) and a zero `lapl` array (not used).
- Flags: exc, vxc, fxc, enforce_fhc, needs_tau, dim3 (no needs_laplacian). Supported
  derivatives [0, 1, 2].
- External parameters reported by the API: `_gamma_ss` = 0.06, `_gamma_ab` = 0.0031,
  `_alpha_ss` = 0.00515088, `_alpha_ab` = 0.00304966, `_css0` … `_css4` = 0.5349466,
  0.539662, −31.61217, 51.49592, −29.19613; `_cab0` … `_cab4` = 0.6042374, 177.6783,
  −251.3252, 76.35173, −12.55699; `_dss0` … `_dss5` = 0.4650534, 0.1617589, 0.1833657,
  0.00046921, −0.004990573, 0.0; `_dab0` … `_dab5` = 0.3957626, −0.5614546, 0.01403963,
  0.0009831442, −0.003577176, 0.0; `_Fermi_D_cnst` = 1.0e-10.
- Thresholds reported by the API: dens_threshold 1.0e-12, sigma_threshold
  1.0000000000000021e-16, tau_threshold 1.0e-20, zeta_threshold 2.220446049250313e-16.

Agreement of (E1)–(E9), evaluated in 256-bit BigFloat with derivatives by nested ForwardDiff,
with Libxc in Float64 (orders 0–2). Grid A (no thresholds active): n log-spaced over
[1e-6, 1e3] (10 points), per-channel s ∈ {0.01, 0.3, 1, 3}, τ_σ = τ_σ^W + a τ_σ^{LSDA} with
a ∈ {0, 0.5, 1, 3}, ζ ∈ {0, 0.25, −0.6, 0.95}: largest relative difference, restricted:
2.9e-14 (zk), 3.7e-11 (vrho), 2.1e-13 (vsigma), 2.3e-11 (vtau), 4.0e-13 (v2rho2), 2.0e-13
(v2rhosigma), 1.7e-13 (v2rhotau), 2.6e-12 (v2sigma2), 1.1e-13 (v2sigmatau), 9.2e-14
(v2tau2); polarized: 6.9e-14, 1.5e-11, 2.5e-12, 3.1e-11, 4.8e-11, 2.4e-10, 3.8e-11,
2.8e-11, 2.0e-11, 1.7e-12. Grid B (rules of section 7 applied to the reference): n
log-spaced over [1e-10, 1e3] (14 points), s ∈ {0, 0.01, 0.3, 1, 3, 10}, a ∈ {0, 0.5, 1, 3, 9}:
restricted 9.1e-10; polarized ζ ∈ {0.25, −0.6, 0.95} with τ > 0: 2.8e-8 (at n = 1e-10);
with s = 0 and τ = 0 (τ at its floor): 1.0e-3 (v2rhosigma, n = 1e-5, ζ = 0.25: Libxc's
error described in (F1)); ζ = 1 (n_β = 0, raised): 7.3e-3 for n < 9 and 3.6 at n = 1000
(Libxc's error described in (F2)). An empty channel with n > 9007 (e.g.
(n_α, n_β) = (2e4, 0) or (5e4, 0), σ_αα = 1e3, τ_α = 3e4; Libxc vrho_β = −0.6008731733593459
at 2e4) shows a first-derivative difference of about 6e-2 in vrho_β (its size fits the
cancellation of (F2); the mechanism in Libxc was not checked), not affected by rule 4 (it changes vrho_β by 3e-6). These large differences are Libxc's rounding, not
alternative formulas: the Float64 AD of (F1)–(F5) agrees with the BigFloat values there
(section 4).

Reference values (Libxc 7.0.0, Float64; last column: largest relative difference of the
equations in BigFloat, under the rules of section 7, from the Libxc values in the row at
orders 0–2):

| input | zk; vrho; vsigma; vtau | rel. diff |
|---|---|---|
| n = 1.0e-6, σ = 1.0e-14, τ = 2.0e-9 | 0.0007917336467485603; −0.01447150966653385; 325034.5887728359; 2.036264502132764 | 2.2e-13 |
| n = 0.01, σ = 0.001, τ = 0.02 | 0.06223818140044646; −0.10771010138876058; 0.37579349752369157; 0.02398112558042378 | 4.4e-14 |
| n = 1.0, σ = 0.5, τ = 3.0 | −0.07562255537635956; 0.023336465856688304; 0.0006412276612202811; −0.021718854667445272 | 1.4e-14 |
| n = 100.0, σ = 1.0e4, τ = 7000.0 | −0.1265369672976607; 0.05486866145433439; −4.434341627354525e-6; −0.0016368635338744636 | 9.5e-15 |
| n = 1.0, σ = 0, τ = 0 (floors) | 0.019743969796823697; 0.022186500267453762; −5.840858766468187e17; 584085.47620087 | 3.2e-15 |
| (n_α, n_β) = (0.3, 0.1), (σ_αα, σ_αβ, σ_ββ) = (0.02, 0.005, 0.01), (τ_α, τ_β) = (0.5, 0.2) | −0.059690085902510355; 0.0356684855156035, −0.0705306726175301; −0.016407708504636798, 0.0, 0.3037610256413242; −0.02818093825585707, −0.04282397450210905 | 6.1e-14 |
| (1.0, 0.001), (0.5, 1e-4, 1e-6), (2.0, 1e-3) | −0.0057892420657585765; 0.04917219639303761, 1.2517475344554005; −0.00473132599396905, 0.0, 386.4373237634281; −0.014339109822972802, −2.2912204157878726 | 1.9e-13 |
