# hyb_mgga_xc_wb97m_v: ωB97M-V range-separated hybrid meta-GGA

## 1. Identifier

- Libxc identifier `hyb_mgga_xc_wb97m_v`, number 531 (`XC_HYB_MGGA_XC_WB97M_V` in `xc_funcs.h`;
  the API name is "wB97M-V exchange-correlation functional").
- Family hybrid meta-GGA (Libxc reports family `hyb_mgga`, flag `hyb_cam`: range-separated),
  kind exchange-correlation.
- Four parts ([MHG16] Eqs. (3)–(5)): (i) semilocal short-range exchange, (ii) a short-range
  and a long-range fraction of exact exchange, (iii) semilocal same-spin and opposite-spin
  correlation, (iv) VV10 nonlocal correlation. This spec gives (i) and (iii), which are the
  outputs of the functional (the semilocal energy and its derivatives). (ii) and (iv) are
  reported as parameters (ω, the exact-exchange fractions, VV10's b and C); the caller computes
  them. (iv) is specified in `nlc/vv10.md`.
- Inputs: density, contracted gradient and kinetic-energy density. No Laplacian (Libxc's flags
  include `needs_tau` and not `needs_laplacian`).
- Spin cases: spin-restricted (n, σ, τ) and spin-polarized (n_α, n_β, σ_αα, σ_αβ, σ_ββ,
  τ_α, τ_β).

## 2. References

- [MHG16] N. Mardirossian, M. Head-Gordon, "ωB97M-V: A combinatorially optimized,
  range-separated hybrid, meta-GGA density functional with VV10 nonlocal correlation",
  J. Chem. Phys. 144, 214110 (2016), doi:10.1063/1.4952647. Read for this spec in the author
  manuscript at eScholarship (https://escholarship.org/uc/item/3q00h6bb). Equation numbers are
  those of that manuscript; they were not compared with the journal version. Used: Eqs. (3)–(5)
  (the whole functional), (6)–(11) (short-range LSDA exchange), (12)–(15) (exchange power series),
  (17) (short- and long-range exact exchange), (18)–(28) (correlation), (29) (VV10), Table 3
  (final coefficients and the nonlinear parameters), and the text of Secs. 3 and 4 (τ, s, the
  constraint c_x,00 + c_x = 1, and the provenance of ω, b, C).
- [PW92] J. P. Perdew, Y. Wang, Phys. Rev. B 45, 13244 (1992), [MHG16] Ref. 124: the LSDA
  correlation. Used through `lda/lda_c_pw_mod.md` (variant: section 8).
- [VV10] O. A. Vydrov, T. Van Voorhis, J. Chem. Phys. 133, 244103 (2010),
  doi:10.1063/1.3521275, [MHG16] Ref. 9: see `nlc/vv10.md`.
- [B97] A. D. Becke, J. Chem. Phys. 107, 8554 (1997) and [B86] A. D. Becke, J. Chem. Phys. 84,
  4524 (1986): cited by [MHG16] as the origin of γ_c,ss, γ_c,os and γ_x. **Not read**; the
  values are taken from [MHG16] Table 3.
- [Stoll] H. Stoll, E. Golka, H. Preuß, [MHG16] Ref. 126: the same-spin/opposite-spin
  decomposition, used as written in [MHG16] Eqs. (19)–(20). **Not read.**

## 3. Variables and units

Hartree atomic units throughout.

| symbol | meaning | unit |
|---|---|---|
| n_α, n_β, n = n_α + n_β | spin and total densities | bohr⁻³ |
| σ_αα = ∇n_α·∇n_α, σ_αβ = ∇n_α·∇n_β, σ_ββ = ∇n_β·∇n_β; σ = ∇n·∇n (restricted) | contracted gradients (Libxc's inputs) | bohr⁻⁸ |
| τ_σ | kinetic-energy density of spin channel σ, **with** the factor ½: τ_σ = ½ Σᵢ \|∇ψ_iσ\|² over the occupied orbitals of channel σ; restricted τ = τ_α + τ_β | hartree bohr⁻³ |
| τ_σ^P = 2 τ_σ = Σᵢ \|∇ψ_iσ\|² | the kinetic-energy density as [MHG16] defines it (Sec. 1, without ½) | bohr⁻⁵ |
| τ_σ^unif = (3/10)(6π²)^{2/3} n_σ^{5/3} | uniform-gas value in the τ_σ convention; [MHG16] writes τ_σ^UEG = (3/5)(6π²)^{2/3} n_σ^{5/3} = 2 τ_σ^unif in its convention (Sec. 4, after Eq. (15)) | as τ_σ |
| t_σ = τ_σ^unif / τ_σ = τ_σ^UEG / τ_σ^P | [MHG16] t_σ (Sec. 4) | — |
| s_σ² = σ_σσ / n_σ^{8/3} | square of [MHG16]'s s_σ = \|∇n_σ\| / n_σ^{4/3} (Sec. 4; the same variable as x_σ of `gga/gga_x_b88.md`) | — (in atomic units) |
| k_Fσ = (6π² n_σ)^{1/3} | spin Fermi wave vector, [MHG16] after Eq. (7) | bohr⁻¹ |
| ω | range-separation parameter | bohr⁻¹ |
| e | semilocal energy per volume (exchange (i) plus correlation (iii)) | hartree bohr⁻³ |

τ convention. PureXC's input τ_σ is defined here with the factor ½, which is Libxc's
convention for its τ input (checked against Libxc: the equations below with
τ_σ^P = 2 τ_σ reproduce Libxc's outputs, section 9; with τ_σ^P = τ_σ they do not). The ratio t_σ
is the same number in both conventions, so a caller holding τ_σ^P passes τ_σ^P / 2, and the τ
derivatives scale accordingly: ∂e/∂τ_σ^P = ½ ∂e/∂τ_σ. This is the convention of every other
PureXC meta-GGA spec (`mgga/mgga_x_scan.md`, `mgga/mgga_c_scan.md`, `mgga/mgga_x_tpss.md`,
`mgga/mgga_c_tpss.md`, `mgga/mgga_x_m06_l.md`, `mgga/mgga_c_m06_l.md`, `mgga/mgga_c_m06_2x.md`,
`hyb/hyb_mgga_x_m06_2x.md`: each defines τ_σ with the factor ½, as Libxc's input). The von
Weizsäcker bound in this convention is τ_σ ≥ τ_σ^W = σ_σσ / (8 n_σ) (restricted: τ ≥ σ / (8n)).

Outputs follow Libxc's layout, as in `gga/gga_x_pbe.md`, extended by τ: `zk` = e/n; `vrho`
(α, β); `vsigma` (αα, αβ, ββ); `vtau` (α, β); `v2rho2` (αα, αβ, ββ); `v2rhosigma` (α-αα,
α-αβ, α-ββ, β-αα, β-αβ, β-ββ); `v2rhotau` (α-α, α-β, β-α, β-β); `v2sigma2` (αα-αα, αα-αβ,
αα-ββ, αβ-αβ, αβ-ββ, ββ-ββ); `v2sigmatau` (αα-α, αα-β, αβ-α, αβ-β, ββ-α, ββ-β); `v2tau2` (αα,
αβ, ββ). Restricted: one entry each, derivatives with respect to n, σ, τ. These are the names
and orders Libxc.jl returns; the orders were confirmed by the comparison of section 9, in which
each entry was matched with the corresponding derivative. Libxc provides no `vlapl`.

## 4. Equations

Restricted input means n_α = n_β = n/2, σ_αα = σ_ββ = σ/4 (and σ_αβ = σ/4), τ_α = τ_β = τ/2.

(E1) Whole functional, [MHG16] Eqs. (3)–(5):

    E_xc = E_x,sr^mGGA + c_x E_x,sr^exact + E_x,lr^exact + E_c,ss^mGGA + E_c,os^mGGA + E_c,nl^VV10

PureXC's outputs are e of (E2), the integrand of E_x,sr^mGGA + E_c,ss^mGGA + E_c,os^mGGA. The
exact-exchange terms (E10) and E_c,nl^VV10 (`nlc/vv10.md`) are not part of e.

(E2) Semilocal energy per volume:

    e = Σ_σ e_x,σ^UEG F(a_σ) g_x(w_σ, u_x,σ)
      + Σ_σ e_c,σσ g_c,ss(w_σ, u_c,σσ)
      + e_c,αβ g_c,os(w_αβ, u_c,αβ)

(E3) Uniform-gas exchange per spin channel, [MHG16] Eq. (9):

    e_x,σ^UEG = −(3/2) (3/(4π))^{1/3} n_σ^{4/3}

This is −C_x n_σ^{4/3} with C_x of `lda/lda_x.md` (E3).

(E4) Short-range attenuation, [MHG16] Eq. (11) (the factor by which (E3) becomes short-range
LSDA exchange when 1/r₁₂ is replaced by erfc(ω r₁₂)/r₁₂, Eqs. (6)–(10)):

    F(a) = 1 − (2/3) a [ 2√π erf(1/a) − 3a + a³ + (2a − a³) exp(−1/a²) ],   a_σ = ω / k_Fσ

(E4a) Large-a form, derived for this spec from (E4) by inserting the Maclaurin series of
erf(y) and exp(−y²) in y = 1/a (the terms in y⁻³, y⁻¹ and y⁰ cancel exactly):

    F(a) = Σ_{m≥1} d_m a^{−2m},
    d_m = (2/3) (−1)^{m+1} [ 4 / (m! (2m+1)) − 2/(m+1)! − 1/(m+2)! ]

equivalently d_m = (−1)^{m+1} · 2 / ((m + 2)! (2m + 1)) (the two expressions are equal as
exact rationals for m = 1 … 40, checked), so d₁ = 1/9, d₂ = −1/60, d₃ = 1/420, d₄ = −1/3240,
d₅ = 1/27720 = 3.6075036075036075e-5, d₆ = −1/262080 = −3.815628815628816e-6 (checked
numerically against (E4) in 512-bit BigFloat). The series converges for every a > 0. (E4) and
(E4a) are (E2) and (E3) of `lda/lda_x_erf.md` and (E4) and (E5) of `hyb/hyb_gga_xc_wb97x_d.md`,
whose variable is a_xd = ω/(2k_Fσ) = a/2: their series variable y = 1/(4a_xd²) equals 1/a², and
their d_j equal the d_m here. Evaluation form: the rule of those two specs, the same in both
(section 7, "Accurate forms").

(E5) Exchange power series, [MHG16] Eqs. (13)–(15):

    g_x(w, u) = Σ_{i,j} c_x,ij w^i u^j,   nonzero c_x,00, c_x,10, c_x,01 (section 5)
    w_σ = (t_σ − 1)/(t_σ + 1) = (τ_σ^unif − τ_σ) / (τ_σ^unif + τ_σ)
    u_x,σ = γ_x s_σ² / (1 + γ_x s_σ²) = γ_x σ_σσ / (n_σ^{8/3} + γ_x σ_σσ)

In c_x,ij the first index i is the power of w and the second index j the power of u ([MHG16]
Eq. (13): Σ_i Σ_j c_x,ij w^i u^j). w_σ ∈ (−1, 1) for τ_σ > 0 (w_σ → 1 as τ_σ → 0, w_σ → −1 as
τ_σ → ∞; [MHG16] states w ∈ [−1, 1]); w_σ = 0 for the uniform gas
(τ_σ = τ_σ^unif); u ∈ [0, 1).

(E6) Same-spin correlation, [MHG16] Eqs. (19), (21)–(24):

    e_c,σσ = n_σ ε_c^PW92(n_σ, 0)   (channel σ alone, fully polarized: ζ = ±1)
    g_c,ss(w, u) = Σ_{i,j} c_ss,ij w^i u^j
    u_c,σσ = γ_c,ss s_σ² / (1 + γ_c,ss s_σ²) = γ_c,ss σ_σσ / (n_σ^{8/3} + γ_c,ss σ_σσ)

with the same w_σ as (E5). ε_c^PW92(n_σ, 0) is the PW92 correlation energy per electron of a
fully polarized gas of density n_σ: it is G(r_s; set 1) of `lda/lda_c_pw_mod.md` (the formula
of `lda/lda_c_pw.md` (E1)–(E2) with the constants of `lda_c_pw_mod`, section 5) with
r_s = (3/(4π n_σ))^{1/3}; no spin interpolation is needed. The u variables are evaluated in the
two-branch form of section 7 ("u variables"), the same as `hyb/hyb_gga_xc_wb97x_d.md` (E6)–(E8).

(E7) Opposite-spin correlation, [MHG16] Eqs. (20), (25)–(28):

    e_c,αβ = n ε_c^PW92(n_α, n_β) − e_c,αα − e_c,ββ
    g_c,os(w, u) = Σ_{i,j} c_os,ij w^i u^j
    t_αβ = (t_α + t_β)/2,   w_αβ = (t_αβ − 1)/(t_αβ + 1)
    s_αβ² = (s_α² + s_β²)/2,   u_c,αβ = γ_c,os s_αβ² / (1 + γ_c,os s_αβ²)

ε_c^PW92(n_α, n_β) is ε_c(r_s, ζ) of `lda/lda_c_pw_mod.md` (formula of `lda/lda_c_pw.md`
(E1)–(E5), constants of `lda_c_pw_mod`; G(r_s; set 1) in e_c,σσ is the same function), with
1 ± ζ formed as 2n_α/n and 2n_β/n (that spec's rule 3), not as 1 ± (n_α − n_β)/n.

(E7a) Form to evaluate for e_c,αβ (accuracy). (E7) as written subtracts terms of size n_α ε_c
to leave a result that vanishes with n_β; in Float64 the value and the derivatives lose about
eps · n_α/n_β relative (section 7, "Stoll subtraction"). PureXC evaluates e_c,αβ in the
cancellation-free form of `hyb/hyb_gga_xc_wb97x_d.md` (E10), which is algebraically identical to
(E7). With the stronger channel written first (n_α ≥ n_β shown; exchange the roles for
n_β > n_α),

    e_c,αβ = T₁ + T₂ + T₃ + T₄
    T₁ = n_β G₁(r_s) + n_α [G₁(r_s) − G₁(r_α)]
    T₂ = −n_β G₁(r_β)
    T₃ = n [G₀(r_s) − G₁(r_s)] [(1 − f(ζ)) + f(ζ)(1 − ζ⁴)]
    T₄ = n α_c(r_s) f(ζ) (1 − ζ⁴) / f''(0)

where G₀, G₁ and −α_c = G₂ are G of `lda/lda_c_pw.md` (E1) with sets 0, 1, 2 and the constants
of `lda/lda_c_pw_mod.md` (A = 0.0310907, 0.01554535, 0.0168869), f''(0) = 4/(9(2^{1/3} − 1))
exactly (`lda/lda_c_pw_mod.md`), r_s = r_s(n), r_α = r_s(n_α), r_β = r_s(n_β), and the
differences are formed without subtraction:

- r_s − r_α = r_α · expm1(−(1/3) log1p(n_β/n_α));
- with A, α₁, β₁ … β₄ of set 1, P(r) = β₁ r^{1/2} + β₂ r + β₃ r^{3/2} + β₄ r²,
  q(r) = 1/(2A P(r)), L(r) = log1p(q(r)), r = r_s, r′ = r_α:

      G₁(r) − G₁(r′) = −2A [ α₁ (r − r′) L(r) + (1 + α₁ r′) (L(r) − L(r′)) ]
      L(r) − L(r′) = log1p( −(P(r) − P(r′)) / (2A P(r) P(r′) (1 + q(r′))) )
      P(r) − P(r′) = (r − r′) [ β₁/(√r + √r′) + β₂ + β₃ (r + √(r r′) + r′)/(√r + √r′)
                                + β₄ (r + r′) ]

- with u₋ = 1 − ζ = 2n_β/n and u₊ = 1 + ζ = 2n_α/n (the weaker channel's u is u₋ here):
  1 − f(ζ) = [ −2^{4/3} expm1((4/3) log1p(−u₋/2)) − u₋^{4/3} ] / (2^{4/3} − 2), with u₋^{4/3}
  replaced by ε_ζ^{4/3} when u₋ < ε_ζ (rule 3 of `lda/lda_c_pw_mod.md`), and
  f(ζ) = 1 − (1 − f(ζ));
- 1 − ζ⁴ = u₊ u₋ (1 + ζ²).

A channel cut off by rule P2 or R3 (section 7) has its e_c,σσ set to 0 inside (E7): if the weaker
channel is cut, T₂ is dropped; if both are cut, e_c,αβ = n ε_c(r_s, ζ) (= n G₁(r_s) + T₃ + T₄).
Since n_α ≥ n_β, the stronger channel is cut only when both are. Measured in section 7 ("Stoll
subtraction").

(E8) Bounded form of w_σ and w_αβ. With

    p_σ = τ_σ / (τ_σ^unif + τ_σ),   q_σ = 1 − p_σ = τ_σ^unif / (τ_σ^unif + τ_σ),

both in (0, 1), w_σ of (E5) is 1 − 2p_σ = 2q_σ − 1, and w_αβ of (E7) is

    w_αβ = 1 − 4 p_α p_β / (p_α + p_β)

(t_σ = q_σ/p_σ, so t_α + t_β + 2 = (p_α + p_β)/(p_α p_β) and
w_αβ = (t_α + t_β − 2)/(t_α + t_β + 2) = 1 − 4/(t_α + t_β + 2)). 2p_α p_β/(p_α + p_β) is the
harmonic mean of p_α and p_β. This is derived for this spec from [MHG16] Eq. (27); it is an exact
algebraic rewrite (its Float64 evaluation agrees with 1024-bit BigFloat of (E7) as written to
≤ 1e-15 at the points of section 7). The weighted mean (p_α w_β + p_β w_α)/(p_α + p_β), another
exact rewrite, is not used: its derivatives cancel (section 7, "w_σ and w_αβ"). The evaluation
form is in section 7.

(E9) Dependence on σ_αβ: none. Every term uses σ_αα and σ_ββ only. Libxc's vsigma_αβ and every
second derivative with respect to σ_αβ are exactly 0 (section 9).

(E10) Exact exchange, [MHG16] Eqs. (4) and (17) (information; not computed by PureXC): with
the occupied Kohn–Sham orbitals ψ_iσ,

    E_x,sr^exact = −½ Σ_σ Σ_{i,j} ∬ ψ*_iσ(r₁) ψ*_jσ(r₂) [erfc(ω r₁₂)/r₁₂] ψ_jσ(r₁) ψ_iσ(r₂) dr₁ dr₂

and E_x,lr^exact the same with erf(ω r₁₂) in place of erfc(ω r₁₂). (The text extraction of the
manuscript shows the prefactor of E_x,lr^exact as "−2"; the structure, the same expression
with the complementary function, makes it −½; **misprint or extraction artefact, not
settled from the paper**, see section 8.) The caller adds c_x E_x,sr^exact + E_x,lr^exact,
c_x = 0.15, that is 15 % short-range and 100 % long-range exact exchange.

(E11) Spin-restricted energy: (E2) with the restricted substitution above; then
t_α = t_β, s_α = s_β, so w_αβ = w_σ and s_αβ² = s_σ².

(E12) VV10 nonlocal correlation, [MHG16] Eq. (29), with b = 6 and C = 0.01: `nlc/vv10.md`.

## 5. Constants

| constant | value | source | status |
|---|---|---|---|
| ω | 0.3 bohr⁻¹ | [MHG16] Sec. 5 and Table 3 caption ("ω=0.3", taken from ωB97X-V); Libxc `_omega` = 0.3, `cam_omega` = 0.3 | paper |
| c_x (short-range exact exchange) | 0.15 | [MHG16] Table 3 (row c_x, all cycles); Libxc `_alpha` = 1.0, `_beta` = −0.85 (section 9) | paper |
| long-range exact exchange fraction | 1 | [MHG16] Eq. (4) | paper |
| γ_x | 0.004 | [MHG16] text after Eq. (16) and Table 3 caption | paper |
| γ_c,ss | 0.2 | [MHG16] text after Eq. (28) and Table 3 caption | paper |
| γ_c,os | 0.006 | [MHG16] text after Eq. (28) and Table 3 caption | paper |
| c_x,00, c_x,10, c_x,01 | 0.85, 0.259, 1.007 | [MHG16] Table 3, final column | paper |
| c_ss,00, c_ss,10, c_ss,20, c_ss,43, c_ss,04 | 0.443, −4.535, −3.39, 4.278, −1.437 | [MHG16] Table 3, final column | paper |
| c_os,00, c_os,10, c_os,20, c_os,60, c_os,21, c_os,61 | 1, 1.358, 2.924, −1.39, −8.812, 9.142 | [MHG16] Table 3, final column | paper |
| all other c_x,ij, c_ss,ij, c_os,ij | 0 | [MHG16] Sec. 5 (12 linear parameters in all, Table 3) | paper |
| VV10 b, C | 6, 0.01 | [MHG16] Sec. 5 and Table 3 caption; Libxc `nlc_b` = 6.0, `nlc_C` = 0.01 | paper |
| PW92 constants | those of `lda/lda_c_pw_mod.md` (A = 0.0310907, 0.01554535, 0.0168869; exact f''(0)) | [MHG16] Ref. 124 names PW92 only | checked against Libxc |
| (3/10)(6π²)^{2/3} | 4.557799872345597 | τ_σ^unif of section 3 | — |

The exponents in the tables (w power first): exchange w⁰u⁰, w¹u⁰, w⁰u¹; same-spin w⁰u⁰, w¹u⁰,
w²u⁰, w⁴u³, w⁰u⁴; opposite-spin w⁰u⁰, w¹u⁰, w²u⁰, w⁶u⁰, w²u¹, w⁶u¹. c_x,00 + c_x = 1, the UEG
constraint [MHG16] Sec. 4 states. Libxc's external-parameter descriptions write "u^01
coefficient" for `_cx01` and do not say which digit is the power of w; the paper does (E5), and
the comparison of section 9 uses the paper's reading.

Role of ω, checked against Libxc outputs: with `_omega` set to 0.5 through the public
`xc_func_set_ext_params`, (E2) with ω = 0.5 matches Libxc's restricted zk to 1.1e-15 at
n = 1e-4, 0.01, 1 (σ = 0.3 n^{8/3}, τ = τ^W + τ^unif).

## 6. Building blocks

- `lda/lda_x.md`: C_x of (E3).
- `lda/lda_c_pw_mod.md`: ε_c^PW92 and G(r_s; set 1), with its constants and its rule 3 for 1 ± ζ;
  `lda/lda_c_pw.md` for the formula (E1)–(E5) of PW92. Section 7 gives an accurate form of
  PW92's logarithm that both specs should carry.
- `gga/gga_x_b88.md`: the same reduced gradient s_σ = x_σ.
- `nlc/vv10.md`: the nonlocal correlation (E12) and its parameters.
- `lda/lda_x_erf.md`: the short-range attenuation F of (E4)/(E4a), its series and its evaluation
  rule, written there in a_σ = ω/(2k_Fσ) = a/2. Libxc's `lda_x_erf` (number 546, `_omega` = 0.3
  by default) equals Σ_σ e_x,σ^UEG F: its zk over lda_x's zk equals F of (E4) in BigFloat to
  3e-16 at n = 2.1e-13 … 1e-5, ω = 0.3 (restricted). Its thresholds rule is **not** used.
- `hyb/hyb_gga_xc_wb97x_d.md`: three shared pieces. (i) The attenuation F: its (E4)–(E5) in
  a_xd = a/2, with its d_j equal to the d_m of (E4a) and the same evaluation rule ((E4) for
  a_xd < 0.3, that is a < 0.6; 28 series terms otherwise). (ii) The B97 u variables, its
  (E6)–(E8) (same γ_x, γ_c,ss, γ_c,os) and the measurements behind their two-branch form
  (section 7, "u variables"). (iii) The Stoll split, its (E9)–(E10): (E6)–(E7) here, and its
  cancellation-free form, used here as (E7a) with the constants of `lda_c_pw_mod` (that spec
  uses `lda_c_pw`'s). A shared implementation of these pieces takes the PW92 constants as a
  parameter.

## 7. Domain, thresholds and limits

Domain: n_α, n_β ≥ 0, σ_αα, σ_ββ ≥ 0, σ ≥ 0, τ_α, τ_β ≥ 0, τ ≥ 0. Negative values, NaN or Inf
are caller errors (design: throw), as is σ_αβ² > σ_αα σ_ββ beyond a rounding bound, though e does
not depend on σ_αβ. τ below the von Weizsäcker bound is not a caller error (Libxc accepts it and
applies rule R2/P3).

### PureXC rule

Parameters: density threshold n_thr (default 1e-13), gradient threshold σ_thr (default
4.641588833612789e-18, which is n_thr^{4/3} in Float64), τ threshold τ_thr (default 1e-20) and
ε_ζ (default 2.220446049250313e-16), all as Libxc 7.0.0 reports them for this functional. The rule
was found from Libxc's outputs (probes in section 9; checked against Libxc). It differs between
the two spin cases, as Libxc's does.

Restricted (n, σ, τ):

- R1. If n < n_thr (strict), the energy and every derivative are zero.
- R2. σ is raised to max(σ, σ_thr²), τ to max(τ, τ_thr), and then σ is lowered to
  min(σ, 8 n τ) (the von Weizsäcker bound, applied to σ, not to τ).
- R3. The channels are n_σ = n/2, σ_σσ = σ/4, τ_σ = τ/2, with n not raised. If n/2 ≤ n_thr,
  the exchange terms and the same-spin terms are zero and e_c,σσ is set to 0 inside (E7), so
  e = n ε_c^PW92(n/2, n/2) g_c,os.
- R4. zk = e/n. Every derivative is that of (E2) at the modified inputs, taken with the modified
  inputs as independent variables (the max and min of R2 contribute no factor). This is PureXC's
  rule; Libxc's restricted τ derivatives do not satisfy it as τ/τ^unif → 0 (section 7, Libxc
  behavior, "τ ≪ τ^unif").

Polarized (n_α, n_β, σ_αα, σ_αβ, σ_ββ, τ_α, τ_β):

- P1. If n = n_α + n_β < n_thr (strict), the energy and every derivative are zero.
- P2. A channel with n_σ ≤ n_thr (caller's value) contributes no exchange and no same-spin term,
  and its e_c,σσ is set to 0 inside (E7) (in the form (E7a): T₂ dropped, or e_c,αβ = n ε_c when
  both channels are cut).
- P3. Each channel is raised: n_σ → max(n_σ, n_thr), σ_σσ → max(σ_σσ, σ_thr²),
  τ_σ → max(τ_σ, τ_thr), and then σ_σσ → min(σ_σσ, 8 n_σ τ_σ) with the raised n_σ.
- P4. With n_r the sum of the raised channel densities and e_r = (E2) at the modified inputs, the
  energy per particle is ε = e_r / n_r (Libxc's zk) and PureXC's energy output is e = n ε with the
  caller's n. Every derivative is that of e_r at the modified inputs, as in R4.
- P5. In ε_c^PW92(n_α, n_β) of (E7), 1 ± ζ = 2n_σ/n_r from the raised channels and the ε_ζ rule of
  `lda/lda_c_pw_mod.md` (rule 3) apply. Its effect for this functional (1 − ζ < ε_ζ needs a channel
  above 1e-13 with n > 1e3) is **not checked** here.

### Libxc behavior (information; checked against Libxc 7.0.0 outputs)

- R1: restricted σ = 0, τ = 1e-10: n = 0.99e-13 gives zk = vrho = 0; n = 1.0e-13 gives
  zk = −3.717107201658603e-5. P1: (n_α, n_β) = (4.9e-14, 5e-14) gives 0; (5e-14, 5e-14) and
  (0, 1e-13) give zk = −4.6625319273391804e-5.
- R3: restricted, σ = 0, τ = 1e-10: zk = −4.656697936378285e-5 at n = 2.0e-13 and
  −5.633523013017324e-5 at n = 2.01e-13. The jump is the exchange and same-spin terms switching
  on when n/2 exceeds n_thr. Between n = 1e-13 and 2e-13, zk equals n ε_c^PW92(n/2, n/2) g_c,os / n
  of the formulas to 5e-10 (the PW92 logarithm, below); the full (E2) differs by 17 to 24 %.
- P2–P4: (n_α, n_β) = (6e-14, 6e-14) and (4e-14, 9e-14) with σ = 0, τ = (1e-10, 1e-10) give the
  same outputs, zk = −4.6625319273391804e-5: both channels are raised to n_thr and cut, and zk
  is e_r/n_r with n_r = 2e-13 (e_r/n with the caller's n differs by 40 %). The restricted input
  n = 1.2e-13 (τ = 2e-10) gives −3.9425782456478587e-5 instead: R3 and P3 differ.
  (0.01, 0), (0.01, 5e-14) and (0.01, 1e-13) with σ = (1e-3, 0, 0), τ = (0.05, 0) give identical
  outputs (zk = −0.1531176927691486, vrho_β = 0.03643716355259796, vtau_β = −550490.15862504):
  the β channel is raised and cut at equality; (0.01, 1.0000001e-13) differs. zk there is e_r/n_r
  to 1.8e-16 (e_r/n would differ by 1e-11). vrho_β, vtau_β and vsigma_ββ there are those of e_r at
  the floor to 1.5e-5, 5.9e-6 and 5.9e-6, the weak-channel effect below.
- R2/P3, σ floor: restricted n = 1e-12, τ = 1e-15: σ ∈ {0, 0.5, 1} × σ_thr² give identical
  outputs (zk = −9.515628680141424e-5, vsigma = −8.567344215924935e12), 1.5 σ_thr² differs;
  polarized (1e-12, 1e-12): σ_ββ ∈ {0, σ_thr²} identical, 1.5 σ_thr² differs.
- R2/P3, τ floor: restricted n = 1e-3, σ = 0: τ ∈ {0, 0.5e-20, 1e-20} identical, 1.5e-20 differs
  (the restricted floor is on the total τ); polarized (5e-4, 5e-4): τ_σ ∈ {0.5e-20, 0.75e-20,
  1e-20} identical, 1.5e-20 differs (the polarized floor is per channel).
- R2/P3, the bound τ ≥ τ^W: restricted n = 0.1, σ = 0.01 (τ^W = 0.0125), τ = 0.00625 gives exactly
  the outputs of σ = 8nτ = 0.005, τ = 0.00625 (zk = −0.17755206747923977, vsigma =
  −0.09546820600188582, vtau = −0.2649474978042918), not those of τ = τ^W
  (zk = −0.18968097789909832). Polarized (0.1, 0.05), σ_ββ = 0.004, τ_β = 0.005: identical to
  σ_ββ = 8 n_β τ_β = 0.002. The design's sentence "τ is raised to the von Weizsäcker bound" does not
  describe Libxc for this functional; R2/P3 follow Libxc (section 8).
- σ_αβ: at (0.3, 0.1), σ_αα = 0.02, σ_ββ = 0.01, τ = (0.1, 0.05), σ_αβ ∈ {−1e-3, 0, 3e-3, 1.0}
  (the last beyond √(σ_αα σ_ββ)) give identical outputs at orders 0–2, with vsigma_αβ and every
  σ_αβ entry of v2sigma2 exactly 0.
- Weak channel: at |ζ| = 1 − 1e-6 the polarized derivatives differ from (E2) in BigFloat by up to
  2.8e-8 (vrho), 5.5e-9 (vsigma), 5.7e-9 (vtau), 1.7e-8 (v2rho2), 1.0e-8 (v2rhosigma), 9.7e-7
  (v2rhotau), 5.5e-9 (v2sigma2), 5.6e-9 (v2sigmatau), 5.6e-9 (v2tau2), and zk by 2.0e-14 (section
  9). The size is about eps · n/(2 n_β). This is the cancellation of the Stoll subtraction (E7)
  as written: a Float64 evaluation of (E2) with (E7) as written, differentiated by dual numbers,
  shows errors of the same size at the same points (identical to two digits at the floor row of
  the table below; within a factor of 10 at the other rows), and with (E7a) the errors are
  ≤ 1.8e-13 (section 7, "Stoll subtraction"). How Libxc forms (E7) internally was not checked.
  PureXC uses (E7a), so its outputs at these points are checked against BigFloat, not against
  Libxc. Nearer the floor Libxc's difference exceeds 1e-6. Measured at n_α = 0.01, σ_αα = 1e-3,
  τ_α = 0.05, σ_ββ = 0.3 n_β^{8/3}, τ_β = n_β^{5/3}, σ_αβ = 0, derivatives of (E2) in 1024-bit
  BigFloat at the modified inputs, largest relative difference of Libxc over the entries of each
  output:

  | n_β (n_β/n) | vrho | vsigma, vtau | v2rhosigma | v2rhotau | others (orders 1–2) | zk |
  |---|---|---|---|---|---|---|
  | 0 or 5e-14 (raised to 1e-13; n_β/n_r = 1e-11) | 1.5e-5 | 5.9e-6 | 1.2e-5 | 2.1e-5 | ≤ 5.9e-6 | 1.8e-16 |
  | 2e-13 (2e-11) | 4.5e-6 | 1.5e-6 | 2.3e-6 | 1.6e-6 | ≤ 1.6e-6 | 2.0e-16 |
  | 1e-12 (1e-10) | 6.1e-8 | 1.8e-7 | 1.9e-7 | 3.6e-7 | ≤ 3.3e-7 | 9.6e-17 |
  | 1e-10 (1e-8) | 2.3e-9 | 6.9e-9 | 1.1e-8 | 1.4e-8 | ≤ 1.3e-8 | 9.4e-17 |
  | 1e-8 (1e-6) | 3.7e-11 | 1.1e-10 | 1.3e-10 | 2.2e-10 | ≤ 2.1e-10 | 1.6e-16 |

  The 1e-6 comparison with Libxc therefore does not hold for polarized points whose weak channel
  has n_σ/n below about 5e-11 (at these inputs; the band edge was not mapped over other σ and τ),
  including channels raised to the floor. The oracle test excludes and counts those points in
  the comparison with Libxc, as it does the 1 ± ζ = ε_ζ points, and compares PureXC there with
  (E2) in BigFloat to the same 1e-6 floor. zk is unaffected.
- τ ≪ τ^unif (w → 1), restricted: Libxc's vtau, v2rhotau, v2sigmatau and v2tau2 lose accuracy as
  τ/τ^unif → 0; zk, vrho and vsigma do not. Relative difference from the derivatives of (E2) in
  1024-bit BigFloat at the modified inputs (R4), at τ = τ^W:

  | τ/τ^unif | vtau | v2rhotau | v2sigmatau | v2tau2 (n = 1e-6; 0.1; 10) |
  |---|---|---|---|---|
  | 1.67e-2 | ≤ 7.8e-15 | ≤ 6.5e-14 | ≤ 1.9e-14 | 1.7e-13; 2.1e-13; 1.8e-13 |
  | 1.67e-4 | ≤ 1.3e-12 | ≤ 2.1e-11 | ≤ 1.2e-12 | 2.8e-9; 2.8e-9; 2.1e-9 |
  | 1.67e-6 | ≤ 6.9e-11 | ≤ 2.8e-9 | ≤ 1.3e-10 | 4.4e-6; 1.8e-5; 4.8e-5 |
  | 1.67e-8 | ≤ 7.6e-9 | ≤ 2.7e-7 | ≤ 9.2e-9 | 0.33; 0.27; 0.31 |

  At n = 0.1, σ = 0: v2tau2 differs by 1.2e-6 at τ/τ^unif = 1e-5, 9.6e-6 at 3e-6, 1.1e-4 at 1e-6 and
  7.8e-3 at 1e-7 (it grows about like (τ/τ^unif)⁻²). At the τ floor (n = 1e-3, σ = 0, τ = 0 or
  1e-20, so τ = 1e-20 after R2) Libxc gives vtau = −9.144224607096183 against −10.416340242662331,
  v2rhotau = −5876.56 against +5052.61, v2sigmatau = 3.575e7 against 3.170e7 and v2tau2 = 1.80e21
  against 3.356e6; at τ = 1e-18, vtau −10.4457 against −10.4163 and v2tau2 1.89e17. The polarized
  path does not show the effect when only one channel has small τ: n = (0.1, 0.05), σ_αα = 1e-3,
  τ_α = 0.1, τ_β/τ_β^unif from 1e-4 down to 1e-16 and τ_β = 0 (floor) give vtau_β, v2tau2_ββ,
  v2rhotau_ββ and v2sigmatau_ββ-β within 3e-15. With both channels small it does, later than the
  restricted path: n_α = n_β = 0.05 or 1, σ = 0, τ_α/τ_α^unif = τ_β/τ_β^unif = 1e-4, 1e-6, 1e-8
  give vtau within 8.5e-13, 7.2e-11, 1.3e-8 and v2tau2 within 1.0e-11, 5.4e-9, 8.0e-7 (v2rhotau
  2.1e-7, v2sigmatau 1.4e-8 at 1e-8), and, at n_α = n_β = 0.05, 7.6e-6 (vtau) and 3.7e-3 (v2tau2)
  at 1e-12. (In the polarized path, cross entries that are nearly zero, such as v2tau2_αβ at
  n = (1e-3, 1e-3), τ_α = 0, can differ by order 1 relative while being 1e-18 of the diagonal
  entries in size: −1.8e-11 against −5.3e-14.) PureXC's evaluation forms of w_σ
  and w_αβ (section 7, "w_σ and w_αβ") are accurate there to orders 0–2 (measured: ≤ 1e-14 in the
  restricted case down to τ/τ^unif = 1e-12); (E5) and the weighted mean evaluated as written are
  not, and lose more than Libxc in v2tau2 (same paragraph). The 1e-6 comparison with Libxc does not
  hold for restricted points with τ/τ^unif below about 2e-5 (v2tau2 first, then v2rhotau and the
  others below about 1e-8), nor for polarized points with both channels below about 1e-8 (the
  polarized band edge was mapped only at the points above); the oracle test excludes and counts
  them in the comparison with Libxc and compares PureXC there with (E2) in BigFloat. The design's grid (τ over [τ^W, 10 τ^W], s down to 1e-3)
  reaches τ/τ^unif of about 1e-6. Checked against Libxc 7.0.0 outputs; the cause in Libxc was not
  checked.

### Accurate forms (each is the formula as written; AD differentiates it)

- **PW92 logarithm.** In G of `lda/lda_c_pw.md` (E1), ln[1 + 1/(2A Q)] is evaluated as
  log1p(1/(2A Q)). Libxc evaluates it as a logarithm of 1 + x and loses accuracy as x → 0
  (large r_s): Libxc's `lda_c_pw_mod` zk at n = 1e-14, 1e-13, 1e-12, 1e-10, 1e-8 differs from
  BigFloat by 2.0e-10, 5.0e-10, 1.1e-10, 5.3e-12, 4.8e-14, and a Float64 evaluation with log(1 + x)
  reproduces these errors (2.0e-10, 5.0e-10, 1.1e-10, 5.3e-12, 4.8e-14) while log1p gives ≤ 2.1e-16.
  This is the main source of the low-density differences of section 9. It applies to every
  functional built on PW92 (section 8).
- **F(a).** The rule of `lda/lda_x_erf.md` ("Form to evaluate"), in this spec's variable:
  (E4) as written for a < 0.6, and (E4a) truncated after m = 28 (a polynomial in 1/a²) for
  a ≥ 0.6 (a ≥ 0.6 is n_σ ≤ (ω/0.6)³/(6π²) = 2.11e-3 at ω = 0.3). Measured with that rule
  there: Float64 relative error of F, F′, F″ at most 1.3e-15, 9.7e-16, 1.2e-15; series
  truncation at the switch 1.3e-22 to 2.1e-16 for orders 0–4. For comparison, Float64
  evaluation of (E4) as written has relative error 1.3e-15 at a = 1, 2.2e-14 at a = 2, 2.2e-12
  at a = 5, 2.5e-10 at a = 10, 1.5e-7 at a = 30, 1.7e-4 at a = 100 and 650 at a = 1000
  (catastrophic cancellation; a = 1000 is n_σ = 4.6e-13). erf in (E4) is needed only for
  1/a > 5/3; PureXC supplies it itself in pure Julia, correct to within a few ulp of the
  correctly rounded value (F amplifies erf's relative error by up to 6.4 at the switch), and its
  derivative is (2/√π) exp(−x²) (`lda/lda_x_erf.md`, "erf").
- **u variables.** Each u is q/(1 + q) with q = γ_x s_σ², γ_c,ss s_σ² or γ_c,os s_αβ², where
  s_σ² = σ_σσ/n_σ^{8/3} is formed as that quotient and s_αβ² as the mean of two such quotients.
  PureXC evaluates u = q/(1 + q) for q ≤ 1, and u = 1 − w with w = 1/(1 + q) for q > 1 (w formed
  as a reciprocal of 1 + q). The two branches are the same function; the switch at q = 1
  changes only rounding. The single form γσ_σσ/(n_σ^{8/3} + γσ_σσ) for every q (the form of
  (E5)–(E7) as written) is not accurate under differentiation: the quotient rule forms ∂u/∂σ as
  the difference of two terms each about q times the result, losing about eps·q. Measured with
  the same γ values (Float64 gradient and nested Hessian by ForwardDiff against 512-bit
  BigFloat, `hyb/hyb_gga_xc_wb97x_d.md` after its (E8), probe "uform"): relative error of
  ∂u/∂σ and ∂²u/∂σ² 8.9e-12 (γ = 0.004, s² = 1e8), 4.9e-10 (0.2, 1e8), 8.3e-8 (0.2, 1e10),
  4.3e-7 (0.006, 1e12), up to 2e-3 at s² = 1e14, which exponential density tails reach above
  the threshold. The form 1 − n_σ^{8/3}/(n_σ^{8/3} + γσ_σσ) for every q loses ∂u/∂n_σ at small q
  (1.9e-2 at γ = 0.004, s² = 1e-12). With the two branches: u ≤ 3.7e-15, gradient ≤ 8.9e-15,
  Hessian ≤ 3.4e-13 (single channel); for the two-channel u_c,αβ 3.9e-15, 1.1e-14, 1.3e-12.
  Orders above 2 were not measured.
- **w_σ and w_αβ** ((E8); probe "wforms"). PureXC forms p_σ and q_σ in two branches, each
  forming the smaller of the two as a quotient and the larger as 1 minus it:
  - τ_σ ≤ τ_σ^unif: p_σ = τ_σ/(τ_σ^unif + τ_σ), q_σ = 1 − p_σ, w_σ = 1 − 2p_σ;
  - τ_σ > τ_σ^unif: q_σ = τ_σ^unif/(τ_σ^unif + τ_σ), p_σ = 1 − q_σ, w_σ = 2q_σ − 1;

  and w_αβ = 1 − 4 p_s / (1 + p_s/p_l), with p_s the smaller and p_l the larger of p_α, p_β (by
  value; either order at equality). The branches are the same functions; the switches change
  only rounding. Restricted input gives p_α = p_β and w_αβ = w_σ up to rounding. Why
  (Float64 value, gradient and Hessian in all six variables (n_α, n_β, σ_αα, σ_ββ, τ_α, τ_β) by
  nested dual numbers, against (E2) as written in 1024-bit BigFloat; polarized
  n_α = n_β = 0.05, τ_β/τ_β^unif ∈ {1e-12, 1e-10, …, 1e12, and 0.01, 0.5, 2, 100},
  τ_α ∈ {τ_β, 0.7 τ_α^unif, 1e6 τ_α^unif}, σ_σσ at the floor or 0.3 n_σ^{8/3}; restricted
  n ∈ {1e-6, 0.1, 10, 1e3}, τ/τ^unif ∈ {1e-12, 1e-10, 1e-8, 1e-6, 1e-4, 1e4, 1e8, 1e12},
  σ = 0.3 n^{8/3} capped by R2):
  - (E5) and the weighted mean (p_α w_β + p_β w_α)/(p_α + p_β), evaluated as written: at
    τ ≫ τ^unif the quotient rule on (τ^unif − τ)/(τ^unif + τ) subtracts −(τ^unif + τ) and
    (τ^unif − τ), losing eps · τ/τ^unif in every τ derivative (vtau, v2rhotau, v2sigmatau 3.9e-9
    at τ/τ^unif = 1e8 and 2.2e-5 at 1e12; v2tau2 4.4e-5 at 1e12); at τ ≪ τ^unif the weighted mean
    cancels in its quotient rule when p_α, p_β ≪ 1 (vtau 5.7e-6, v2tau2 4.9e-5 at 1e-12), and with
    only τ_β small the cross entries v2rhotau and v2sigmatau are wrong by 0.21 and 1.0 relative
    (τ_β/τ_β^unif = 1e-12) and 0.06 and 0.3 (1e-8). Restricted v2tau2 is wrong by 1.6e3 to 1.5e6
    relative at τ/τ^unif = 1e-12 and 4e-3 to 1.5e-2 at 1e-8.
  - w_σ in the two branches with w_αβ = 1 − 4/(S + 2) for S = t_α + t_β ≥ 2 and
    −1 + 2S/(S + 2) otherwise: first derivatives accurate (≤ 8.1e-15), but the second derivative in
    τ cancels at large S, because S′ and S″ are of order t/τ and t/τ² and the two terms of
    (4/(S + 2))″ are each about 4/(τ^unif τ) while their difference is of order 1/(τ^unif)²: v2tau2
    loses eps · τ^unif/τ (restricted 4e-8 to 4e-6 at τ/τ^unif = 1e-12, 5e-9 to 5e-8 at 1e-10;
    polarized 3.5e-6 at 1e-12).
  - The forms above: every entry of orders 0–2 within 5.1e-13 of BigFloat (restricted ≤ 9.6e-15),
    except entries that are near an exact zero of their own: ∂²e/∂σ_αα∂σ_ββ is proportional to
    ∂g_c,os/∂u = c_os,21 w_αβ² + c_os,61 w_αβ⁶ and vanishes at w_αβ = 0; at τ_α = 1e6 τ_α^unif,
    τ_β = 0.5 τ_β^unif (w_αβ ≈ 0) it is 2.4e-13 against diagonal entries of 2.8 and has relative
    error 2e-9 (the S form gives 1.1e-9 there). At τ_σ = τ_σ^unif exactly
    (w = 0) such entries are 1e-16 of the diagonal and are not compared relatively. The weak-channel
    points of "Stoll subtraction" below, evaluated with these forms, are within 4.0e-13.
    Orders above 2 were not measured.

  Libxc (information): its τ derivatives lose accuracy as τ_σ ≫ τ_σ^unif: restricted, relative
  difference from BigFloat of vtau 1.3e-10 to 1.8e-10 at τ/τ^unif = 1e6, 2.6e-7 to 4.5e-7 at 1e9,
  1.6e-5 to 2.7e-4 at 1e12 (n = 1e-6, 0.1, 10; v2tau2 and v2rhotau up to 3.1e-3 at 1e12), while
  zk and vrho stay at 1e-15. The loss grows like eps · τ/τ^unif, the size the form of (E5)
  evaluated as written shows; how Libxc forms it was not checked. Polarized n_α = n_β = 0.05, σ
  at the floor, both τ_σ at the same τ_σ/τ_σ^unif: Libxc's vtau_β differs from BigFloat by 7.6e-6, 5.2e-9,
  1.4e-8, 2.0e-4 and v2tau2_αα by 3.7e-3, 3.0e-7, 2.1e-8, 1.4e-4 at τ/τ^unif = 1e-12, 1e-8, 1e8,
  1e12. Libxc's restricted τ derivatives also lose accuracy in the
  opposite limit, τ_σ ≪ τ_σ^unif (Libxc behavior, "τ ≪ τ^unif").
- **1 ± ζ** in (E7) and (E7a): 2n_α/n and 2n_β/n (P5).
- **Stoll subtraction** ((E7a); probe "wforms"). e_c,αβ of (E7) is a difference of terms of
  order n ε_c; as one channel empties it tends to 0 while the terms do not. Measured (Float64
  value, first and second derivatives by nested dual numbers, against (E7) as written in
  1024-bit BigFloat):
  - e_c,αβ alone, derivatives in (n_α, n_β), n_α ∈ {1e3, 1, 1e-3, 1e-8},
    n_β/n_α ∈ {1, 0.1, 1e-3, 1e-6, 1e-9, 1e-11, 1e-12, 1e-13} (n_β above the floor): (E7) as
    written loses about eps · n_α/n_β in the value and in ∂/∂n_α and ∂²/∂n_α² (n_α = 1: value
    1.4e-7, ∂/∂n_α 3.9e-7 at n_β/n_α = 1e-9; 1.3e-4, 3.6e-4 at 1e-12; n_α = 1e3: 5.1e-4, 3.3e-3 at
    1e-13); the n_β derivatives are not affected. (E7a): largest relative error 1.4e-14 over the
    whole grid.
  - Floor and cut cases (rule P2/P3: n_β raised to n_thr = 1e-13 and cut, (n_α, n_β) = (1, 0),
    (1, 5e-14), (1e-3, 0); n_β = 1e-13 at n_α = 0.01; both channels cut, (6e-14, 4e-14)): (E7) as
    written up to 8.8e-4 (value), 1.1e-3 (first), 1.5e-3 (second derivatives) at n_α = 1;
    (E7a) ≤ 1.4e-14.
  - Whole e, every polarized output of orders 0–2, at n_α = 1, s_α = s_β = 0.3,
    τ_σ = τ_σ^W + τ_σ^unif, n_β ∈ {1e-3, 1e-6, 1e-9, 1e-10, 1e-11, 1e-12, 1.5e-13, 5e-14 (raised and
    cut)}, and at the inputs of the weak-channel table above: with (E7) as written the derivative
    errors are 4e-8 to 1.6e-7 at n_β/n = 1e-9, 1.7e-6 to 2e-5 at 1e-11, 4e-5 to 3.4e-4 at 1e-12
    and up to 5.3e-3 at n_β = 1.5e-13 (zk ≤ 2e-16 throughout); with (E7a) and the forms of
    "w_σ and w_αβ" every entry is within 4.0e-13 (the largest, vrho at n_β = 2e-13, n_α = 0.01;
    ≤ 1.1e-14 at n_α = 1).
  The ε_ζ branch of rule 3 (u₋ < ε_ζ, which needs n > 900 at the floor) was not exercised.
  Agreement of (E2) with these forms with Libxc at the reference points of section 9: zk, vrho,
  vtau, v2tau2 within 5.1e-15 at (0.3, 0.1) and 1.5e-13 at (1, 0.001) (the weak channel there is
  Libxc's error, section 9).

### Limits

- Uniform gas (s_σ = 0, τ_σ = τ_σ^unif, so u = 0, w = 0): g_x = c_x,00 = 0.85, g_c,ss = c_ss,00 =
  0.443, g_c,os = c_os,00 = 1. With c_x = 0.15 short-range exact exchange, c_x,00 + c_x = 1 ([MHG16]
  Sec. 4); the opposite-spin correlation is PW92's, the same-spin 0.443 of it.
- ω → 0: a → 0, F → 1 (full LSDA exchange). a → ∞ (low density): F ≈ 1/(9a²) → 0.
- τ_σ → ∞: w_σ → −1; τ_σ → 0 (below the floor): w_σ → 1. s → ∞: u → 1.
- The polynomial terms are bounded on w ∈ [−1, 1], u ∈ [0, 1]; e is finite wherever its LSDA
  parts are.
- As a channel empties, the second derivatives with respect to its density diverge like those of
  LSDA exchange and PW92 (`lda/lda_x.md`, `lda/lda_c_pw.md`).

## 8. Known misprints and ambiguities

- **PW92 variant.** [MHG16] cites PW92 without saying which constants. Libxc uses the constants of
  `lda/lda_c_pw_mod.md`: with them (E2) agrees with Libxc to 3.1e-12 relative (restricted, orders 0
  and 1, n ≥ 1e-6, the low-density part being the PW92 logarithm); with the constants of
  `lda/lda_c_pw.md` (A = 0.031091, 0.015545, 0.016887; f''(0) = 1.709921) the difference is 1.5e-5
  (zk), 1.4e-4 (vrho), 7.1e-5 (vsigma), 2.2e-4 (vtau). Resolved: `lda_c_pw_mod`. Checked against
  Libxc. [MHG16] (text before Eq. (18)) also says PW92 is "combined with the spin-polarization
  interpolation formula of Vosko, Wilk, and Nusair". That is the (E4) form of `lda/lda_c_pw.md`
  (PW92 Eq. (8), which PW92 adopted from VWN, with α_c), not VWN's correlation or a separate f(ζ).
  Resolved by Libxc's outputs: with it the polarized zk, vrho, vsigma and vtau agree with Libxc to
  3e-15 at (0.3, 0.1) and within the polarized bounds of the section 9 table on its grid. Checked
  against Libxc.
- **τ convention.** [MHG16] defines τ_σ without ½ and τ^UEG accordingly; Libxc's input carries the
  ½. Resolved in section 3; checked against Libxc. The design document does not fix a τ convention
  for PureXC; this spec uses Libxc's, so that Libxc's outputs compare without remapping. It is
  the convention of every other PureXC meta-GGA spec (section 3).
- **τ^W bound.** The design ("Thresholds and edge cases") says τ is raised to the von Weizsäcker
  bound; Libxc 7.0.0 instead lowers σ to 8 n τ for this functional (section 7). This spec follows
  Libxc, as do the other meta-GGA specs (`mgga/mgga_x_scan.md` rule 5, `mgga/mgga_c_scan.md`
  rule 5, `mgga/mgga_x_tpss.md`, `mgga/mgga_x_m06_l.md`, `hyb/hyb_mgga_x_m06_2x.md`: each
  lowers σ_σσ to min(σ_σσ, 8 n_σ τ_σ) and does not raise τ). **Open** for the coordinator only:
  the design sentence ("τ is raised to the von Weizsäcker bound") does not describe Libxc and
  should be corrected.
- **Restricted and polarized thresholds differ** (R3 vs P2–P4, and the τ floor on the total τ vs
  per channel). PureXC follows each as Libxc does; a restricted input evaluated through the
  polarized path would differ from Libxc for 1e-13 ≤ n ≤ 2e-13 and for τ < 2e-20.
- **Coefficient index order.** Libxc's parameter descriptions ("u^01 coefficient …") leave the
  order of the two digits unstated; [MHG16] Eq. (13) fixes it (w power first). Resolved by the
  paper; Libxc's values agree with that reading (section 9).
- **Prefactor of E_x,lr^exact** in [MHG16] Eq. (17): the extracted text reads "−2" where −½ is
  expected; not used by PureXC (E10), so not settled further.
- **PW92 logarithm** (section 7): an accuracy loss in Libxc, not a misprint. The same accurate form
  belongs in `lda/lda_c_pw.md` and `lda/lda_c_pw_mod.md`, which do not state it; **open** for the
  coordinator.
- **Libxc source.** The Libxc source tree supplied for this work is not a verbatim 7.0.0 release
  (it has files and remarks that 7.0.0 does not, and lacks the utility file that defines several
  of the quantities). No fact in this spec rests on it alone: each was confirmed against
  Libxc_jll 7.0.0's API or outputs.

## 9. Libxc oracle

- Identifier `hyb_mgga_xc_wb97m_v` (number 531), Libxc 7.0.0 (Libxc_jll 7.0.0+2) through
  Libxc.jl 0.3.27, `n_spin = 1` and `2`, inputs `rho`, `sigma`, `tau`.
- Name "wB97M-V exchange-correlation functional", kind exchange_correlation, family hyb_mgga.
  Flags: vxc, exc, fxc, enforce_fhc, needs_tau, hyb_cam, vv10, dim3. Supported derivatives
  [0, 1, 2].
- Reference reported: [MHG16] (doi 10.1063/1.4952647).
- External parameters (default = current): `_cx00` 0.85, `_cx01` 1.007, `_cx10` 0.259, `_css00`
  0.443, `_css04` −1.437, `_css10` −4.535, `_css20` −3.39, `_css43` 4.278, `_cos00` 1.0, `_cos10`
  1.358, `_cos20` 2.924, `_cos21` −8.812, `_cos60` −1.39, `_cos61` 9.142, `_alpha` 1.0 ("fraction of
  HF exchange"), `_beta` −0.85 ("fraction of short-range exchange"), `_omega` 0.3
  ("range-separation constant").
- Hybrid parameters: exx_coefficient reports nothing; cam_alpha 1.0, cam_beta −0.85, cam_omega 0.3.
  In Libxc's convention the exact exchange is cam_alpha · E_x^exact(full) + cam_beta ·
  E_x,sr^exact(ω): 1.0 (E_x,sr + E_x,lr) − 0.85 E_x,sr = 0.15 E_x,sr + 1.0 E_x,lr, which is (E10)
  (checked against Libxc's API; the paper gives the right-hand side). nlc_b 6.0, nlc_C 0.01.
  No auxiliary functionals (`xc_num_aux_funcs` = 0).
- Thresholds: density_threshold 1.0e-13, sigma_threshold 4.641588833612789e-18,
  tau_threshold 1.0e-20, zeta_threshold 2.220446049250313e-16.

Agreement of (E2)–(E9) with the PureXC rule, in 512-bit BigFloat (derivatives by BigFloat central
differences, relative steps 1e-50 for first and 1e-30 for second derivatives, at the modified
inputs), with Libxc in Float64, orders 0–2 (probe "grid"):

- Restricted: n log-spaced over [1e-10, 1e3] (27 values) × s ∈ {0, 0.01, 0.3, 1, 3, 10} (s the PBE
  reduced gradient of the total density) × τ = τ^W + α τ^unif(n), α ∈ {0, 0.5, 1, 3} (at s = 0,
  α = 0: τ = 0.01 τ^unif), 648 points.
- Polarized: n log-spaced over [1e-9, 1e3] (13 values) × ζ ∈ {0, ±0.5, ±0.95, 1 − 1e-6} × s_α ∈ {0,
  0.3, 2} (s_σ of 2n_σ; s_β = 2 s_α) × α ∈ {0, 1, 3} (τ_σ = τ_σ^W + α τ_σ^unif, τ_β with 1.7 α),
  σ_αβ = ½ √(σ_αα σ_ββ); points with a channel below 2e-13 skipped.

Largest relative difference (entries that (E2) makes zero excluded; they are exactly 0 in Libxc):

| output | restricted, n ≥ 1e-6 | restricted, n ≥ 1e-10 | polarized, \|ζ\| ≤ 0.95, n ≥ 1e-6 | polarized, \|ζ\| ≤ 0.95, n ≥ 1e-9 | \|ζ\| = 1 − 1e-6 |
|---|---|---|---|---|---|
| zk | 3.8e-13 | 1.6e-10 | 3.8e-13 | 5.5e-12 | 2.0e-14 |
| vrho | 3.7e-11 | 6.2e-11 | 3.8e-13 | 3.5e-11 | 2.8e-8 |
| vsigma | 1.5e-12 | 7.9e-11 | 8.3e-12 | 5.4e-11 | 5.5e-9 |
| vtau | 6.0e-12 | 1.4e-11 | 1.0e-11 | 2.1e-11 | 5.7e-9 |
| v2rho2 | 2.7e-11 | 1.2e-10 | 2.7e-11 | 1.3e-10 | 1.7e-8 |
| v2rhosigma | 1.0e-10 | 1.2e-8 | 3.9e-11 | 2.5e-10 | 1.0e-8 |
| v2rhotau | 4.6e-11 | 4.6e-11 | 5.5e-10 | 5.5e-10 | 9.7e-7 |
| v2sigma2 | 8.6e-12 | 1.9e-11 | 3.3e-11 | 1.4e-10 | 5.5e-9 |
| v2sigmatau | 4.9e-12 | 1.5e-10 | 8.9e-12 | 1.2e-10 | 5.6e-9 |
| v2tau2 | 5.5e-9 | 5.5e-9 | 6.1e-12 | 3.7e-11 | 5.6e-9 |

The low-density growth is the PW92 logarithm (section 7). The restricted v2tau2 maximum 5.5e-9 is
at n = 100, s = 0.01, τ = τ^W (τ ≪ τ^unif); it is Libxc's restricted loss of accuracy in the τ
derivatives as τ/τ^unif → 0 (section 7, Libxc behavior, "τ ≪ τ^unif"). Every entry of this grid
(restricted n ≥ 1e-10; polarized, both channels ≥ 2e-13 and |ζ| ≤ 1 − 1e-6) meets 1e-6; the
largest, 9.7e-7 (v2rhotau, |ζ| = 1 − 1e-6, n = 1e-6), is the weak-channel effect of section 7 and
lies close to the floor. Outside this grid the 1e-6 comparison with Libxc fails on correct code, because Libxc's own
error exceeds 1e-6, in three populations, which the oracle test excludes from the Libxc comparison
and counts: polarized points with a weak channel n_σ/n below about 5e-11, including channels at or
below the floor (section 7, "Weak channel"); restricted points with τ/τ^unif below about 2e-5; and
polarized points with both τ_σ/τ_σ^unif below about 1e-8 (section 7, "τ ≪ τ^unif"). At those
points PureXC (with (E7a) and the forms of section 7, "w_σ and w_αβ") is compared with (E2) in
BigFloat to the same floor; measured there within 4.0e-13 (section 7). Large τ/τ^unif (section 7,
"w_σ and w_αβ") is outside this grid.

Reference values (Libxc 7.0.0, Float64; last column: largest relative difference of (E2) in
BigFloat from the Libxc values in the row; τ in the convention of section 3):

| input | zk; vrho; vsigma; vtau | rel. diff |
|---|---|---|
| n = 1.0e-6, σ = 1.0e-14, τ = 2.0e-9 | −0.00422893249497955; −0.0043009837324435125; 197871.83373479516; −1.8893546226660893 | 2.5e-14 |
| n = 0.01, σ = 0.001, τ = 0.05 | −0.13476376425649825; −0.126687578088471; −0.07946240227939379; −0.005012945369337072 | 7.5e-15 |
| n = 1.0, σ = 0.5, τ = 3.0 | −0.5484979694413714; −0.7918915026712914; −0.003582910271186095; 0.007430157190568238 | 9.3e-16 |
| n = 100.0, σ = 1.0e4, τ = 200.0 | −3.415745966285068; −4.677221035839951; −9.300103197340436e-6; 0.008859473601877232 | 1.8e-16 |
| (n_α, n_β) = (0.3, 0.1), (σ_αα, σ_αβ, σ_ββ) = (0.02, 0.005, 0.01), (τ_α, τ_β) = (0.1, 0.05) | −0.38685638937791333; −0.562408581934357, −0.5259352628644686; −0.012836451891241264, 0.0, 0.031420711846626016; −0.026658233256804078, −0.03410345857314289 | 2.9e-15 |
| (1.0, 0.001), (0.5, 1e-4, 1e-6), (1.0, 0.002) | −0.6418567506370138; −0.8690445125366751, −0.6839123991966939; −0.003181123163467501, 0.0, 59.545586397404556; −0.038719658012187845, −0.002590832729712516 | 1.2e-13 |

The 1.2e-13 of the last row is in the weak β channel (n_β/n = 1e-3), as in the corresponding rows
of `gga/gga_x_b88.md` and `hyb/hyb_gga_xc_b3lyp.md`.

How a program combines it: E_xc = ∫ e dr (this spec) + 0.15 E_x,sr^exact(ω = 0.3) + 1.0
E_x,lr^exact(ω = 0.3) + E_c^VV10(b = 6, C = 0.01) (`nlc/vv10.md`). The quantum_engine program's
input `wb97m-v` (`quantum-engine-julia/specs/05-dft.md`, method table) runs with no semilocal part
and exx 0.15 without range separation (its Rust source, `src/engine/config.rs`); VV10 is added only
through a separate vdW-kernel input, as a simplified kernel with b = 5.9 (`src/dft/vdw.rs`), so its
results are not an oracle for this functional.
