# hyb_gga_xc_wb97x_d: ωB97X-D range-separated hybrid exchange-correlation

## 1. Identifier

- Libxc identifier `hyb_gga_xc_wb97x_d`, number 471 (`XC_HYB_GGA_XC_WB97X_D` in the public
  header `xc_funcs.h`, "wB97X-D range-separated functional").
- Family hybrid GGA, range-separated (Libxc reports family `hyb_gga`, flag `hyb_cam`,
  `is_hybrid` true, `is_global_hybrid` false), kind exchange-correlation.
- One functional, not a sum of other Libxc functionals: Libxc reports no auxiliary
  components (`xc_num_aux_funcs` = 0). Its semilocal part is a short-range B97-type exchange
  and the B97 correlation, defined in this spec. Its nonlocal part is exact (Hartree–Fock)
  exchange with an error-function split of the Coulomb operator (section 4, (E12)); PureXC
  reports only the parameters of that split.
- The "-D" of the name is an empirical atom–atom dispersion energy. It is not part of the XC
  functional, Libxc does not include it, and PureXC does not compute it; it is specified
  separately in `disp/wb97x_d_dispersion.md`.
- Spin cases: spin-restricted (inputs n, σ) and spin-polarized (inputs n_α, n_β, σ_αα,
  σ_αβ, σ_ββ). The functional does not depend on σ_αβ (section 4).

## 2. References

- [CHG08b] J.-D. Chai, M. Head-Gordon, J. Chem. Phys. 128, 084106 (2008),
  doi:10.1063/1.2834918. Read (author's copy of the published article, pp. 084106-1 to -15).
  Defines the functional form: the erf/erfc split, Eq. (3); long-range HF exchange, Eq. (4);
  short-range LSDA exchange, Eqs. (5)–(7); the LC hybrid with short-range HF exchange,
  Eqs. (9)–(10); SR-B97 exchange, Eqs. (11)–(14); B97 correlation, Eqs. (15)–(26); ωB97X,
  Eq. (28); the uniform-gas constraints, Eqs. (29)–(32); Table I (ωB97 and ωB97X parameters,
  not used here).
- [CHG08a] J.-D. Chai, M. Head-Gordon, Phys. Chem. Chem. Phys. 10, 6615 (2008),
  doi:10.1039/B810189B. Read: the published article (from the author's site) and the
  preprint (OSTI 949212). The functional is ωB97X of [CHG08b] Eq. (28), reoptimized with a
  dispersion term (Sec. 2, Eqs. (1)–(3)); Table 1 gives its parameters ("others are defined in
  eqn (28) of ref. 28"; ref. 28 is a misprint for ref. 18, which is [CHG08b], section 8);
  truncation at m = 4 with the uniform-gas limit
  satisfied (text before Table 1). This is the only reference Libxc's API reports.
  The minus signs of Table 1 were read from a rendered image of the published page; the text
  layer of both PDFs drops them.
- [B97] A. D. Becke, J. Chem. Phys. 107, 8554 (1997), doi:10.1063/1.475007. The original B97
  form ([CHG08b] ref. 20). **Not read**; nothing below depends on it beyond what [CHG08b]
  restates.
- [SPP] H. Stoll, C. M. E. Pavlidou, H. Preuss, Theor. Chim. Acta 49, 143 (1978) ([CHG08b]
  ref. 49), the same-spin/opposite-spin split of the LSDA correlation. **Not read**; the split
  is used as written in [CHG08b] Eqs. (25)–(26).
- [PW92] J. P. Perdew, Y. Wang, Phys. Rev. B 45, 13244 (1992) ([CHG08b] ref. 48), through
  `lda/lda_c_pw.md`.
- The origin of [CHG08b] Eq. (7) (its refs. 31 and 45, Savin and co-workers; Gill et al.) was
  **not read**. Eq. (7) is used as printed in [CHG08b] and agrees with Libxc's outputs to
  rounding (section 9, probe "structure").

## 3. Variables and units

Hartree atomic units.

| symbol | meaning | unit |
|---|---|---|
| n_α, n_β, n = n_α + n_β | spin and total densities | bohr⁻³ |
| σ_αα, σ_αβ, σ_ββ | contracted spin-density gradients ∇n_σ·∇n_σ′ (Libxc's inputs) | bohr⁻⁸ |
| n, σ = ∇n·∇n | restricted inputs; n_α = n_β = n/2, σ_αα = σ_αβ = σ_ββ = σ/4 | bohr⁻³, bohr⁻⁸ |
| s_σ² = σ_σσ / n_σ^{8/3} | squared reduced spin-density gradient of [CHG08b] (s_σ = \|∇n_σ\|/n_σ^{4/3}, text after Eq. (12)); Becke's variable, not PBE's s | — |
| s_av² = (s_α² + s_β²)/2 | [CHG08b] Eq. (24) | — |
| ω | range-separation parameter | bohr⁻¹ |
| k_Fσ = (6π² n_σ)^{1/3} | spin Fermi wave vector, [CHG08b] text after Eq. (6) | bohr⁻¹ |
| a_σ = ω / (2 k_Fσ) | attenuation variable, same place | — |
| y_σ = 1/(4 a_σ²) = (k_Fσ / ω)² | series variable of (E5) | — |
| e | semilocal energy per volume of ωB97X-D | hartree bohr⁻³ |

Outputs follow Libxc's layout, as in `gga/gga_x_pbe.md`: `zk` = e/n; `vrho` (α, β); `vsigma`
(αα, αβ, ββ); `v2rho2` (αα, αβ, ββ); `v2rhosigma` (α-αα, α-αβ, α-ββ, β-αα, β-αβ, β-ββ);
`v2sigma2` (αα-αα, αα-αβ, αα-ββ, αβ-αβ, αβ-ββ, ββ-ββ). Restricted: one entry each.
Every output entry that differentiates with respect to σ_αβ is exactly zero.

## 4. Equations

(E1) Total exchange-correlation energy, [CHG08b] Eq. (28) with the parameters of [CHG08a]
Table 1:

    E_xc = E_x^{LR-HF} + c_x E_x^{SR-HF} + E_x^{SR-B97} + E_c^{B97}

PureXC computes e, the integrand of E_x^{SR-B97} + E_c^{B97}, and its derivatives; the two
exact-exchange terms are described by (E12) and are the caller's.

(E2) Semilocal energy per volume, pointwise:

    e = Σ_σ e_xσ^{SR}(n_σ) g_x(s_σ²)                                   (exchange)
      + Σ_σ e_c^{PW}(n_σ, 0) g_ss(s_σ²) + Δ_c(n_α, n_β) g_ab(s_av²)     (correlation)

with σ running over α, β and e_c^{PW}(n_σ, 0) meaning e_c^{PW}(n_α, 0) for σ = α and
e_c^{PW}(0, n_β) for σ = β. Exchange: [CHG08b] Eqs. (11)–(12), with Eq. (5) for the sum over
spins. Correlation: [CHG08b] Eqs. (15)–(17), (20)–(21), (25)–(26).

(E3) Short-range LSDA exchange of one spin channel, [CHG08b] Eq. (6):

    e_xσ^{SR}(n_σ) = −(3/2) (3/(4π))^{1/3} n_σ^{4/3} F(a_σ)

At ω = 0 (a_σ = 0, F = 1) this is the spin-resolved Slater exchange of `lda/lda_x.md`. The
spin channels are separate: exchange of channel σ depends on n_σ and σ_σσ only.

(E4) Attenuation function, [CHG08b] Eq. (7), as printed:

    F(a) = 1 − (8/3) a [ √π erf(1/(2a)) − 3a + 4a³ + (2a − 4a³) exp(−1/(4a²)) ]

(E5) The same function as a power series in y = 1/(4a²), an exact identity for every a > 0:

    F(a) = Σ_{j≥1} d_j y^j,   d_j = (−1)^{j+1} · 2 / ((j + 2)! (2j + 1))

F, its variable a_σ = ω/(2k_Fσ), the series, its derivation and checks, and the rule by
which PureXC evaluates it are those of `lda/lda_x_erf.md` ((E2), (E3) and "Form to
evaluate" there; (E1) there is Σ_σ e_xσ^{SR} of (E3) here). In short: (E4) for a_σ < 0.3,
(E5) truncated after j = 28 for a_σ ≥ 0.3; measured Float64 relative error of F, F′, F″ at
most 1.3e-15, 9.7e-16, 1.2e-15. The (E4) branch needs erf at x = 1/(2a_σ) > 5/3, which
PureXC supplies itself in pure Julia; F amplifies erf's relative error by
(8/3) a √π erf(1/(2a))/F(a) (6.4 at a = 0.3, 0.78 at a = 0.1), so erf's value must be within
a few ulp of the correctly rounded result for the 1.3e-15 to hold, and its derivative is
(2/√π) exp(−x²) (`lda/lda_x_erf.md`, "erf"). Libxc's exchange-only output is accurate at
large a: it agrees with BigFloat to 1e-16 up to a = 696 (section 9); how it evaluates F there
was not checked.

(E6) Exchange inhomogeneity factor, [CHG08b] Eqs. (12)–(14):

    g_x(s²) = Σ_{i=0}^{4} c_{xσ,i} u_x^i,   u_x = γ_x s² / (1 + γ_x s²),   γ_x = 0.004

with s² = s_σ² of the same channel. u_x lies in [0, 1). The form to evaluate is given after
(E8).

(E7) Same-spin correlation factor, [CHG08b] Eqs. (17)–(19):

    g_ss(s²) = Σ_{i=0}^{4} c_{cσσ,i} u_ss^i,   u_ss = γ_ss s² / (1 + γ_ss s²),   γ_ss = 0.2

(E8) Opposite-spin correlation factor, [CHG08b] Eqs. (21)–(24):

    g_ab(s_av²) = Σ_{i=0}^{4} c_{cαβ,i} u_ab^i,   u_ab = γ_ab s_av² / (1 + γ_ab s_av²),
    γ_ab = 0.006,   s_av² = (s_α² + s_β²)/2

**Form to evaluate for (E6)–(E8) (accuracy under automatic differentiation).** Each factor
is u = q/(1 + q) with q = γ_x s_σ², γ_ss s_σ² or γ_ab s_av², where s_σ² = σ_σσ/n_σ^{8/3} is
formed as that quotient and s_av² as the sum of two such quotients (neither cancels under
differentiation). PureXC evaluates

- u = q/(1 + q) for q ≤ 1, and
- u = 1 − w with w = 1/(1 + q) for q > 1, w formed as a reciprocal of 1 + q (not as
  n_σ^{8/3}/(n_σ^{8/3} + γσ_σσ)).

The two branches are the same function, so the switch at q = 1 changes only rounding. q may
be large (s_σ² up to σ_σσ/n_thr^{8/3}, far from overflow), and q = 0 (σ = 0) is regular in
both branches. Why both branches are needed (Float64 gradient and nested Hessian by
ForwardDiff 1.5.0 with respect to (n_σ, σ_σσ), against the same in 512-bit BigFloat;
γ ∈ {0.004, 0.2, 0.006}, n_σ ∈ {1e-10, 1e-3, 1, 1e3}, s² from 1e-12 to 1e14 in quarter
decades; probe "uform"):

- γs²/(1 + γs²) or γσ/(n^{8/3} + γσ) for all q: the quotient rule forms ∂u/∂σ as the
  difference of two terms each about q times the result, losing about eps·q. Relative error
  of ∂u/∂σ and ∂²u/∂σ² up to 2e-3 (γ = 0.2, s² = 1e14); at n = 1: 8.9e-12 (γ = 0.004,
  s² = 1e8), 4.9e-10 (0.2, 1e8), 8.3e-8 (0.2, 1e10), 4.3e-7 (0.006, 1e12). With s² formed
  first, ∂u/∂n_σ loses the same (1.5e-3). Such q occur in exponential density tails above the
  threshold: s_σ² (Becke) ≈ 60.8 × (PBE s)² in the restricted case, and PBE s ≈ κ/(2k_F) is
  about 1e4 at n ≈ 1e-14 for a decay constant κ ≈ 2 bohr⁻¹. The error reaches vsigma,
  v2rhosigma and v2sigma2, most of all through g_ss (γ_ss = 0.2).
- 1 − n^{8/3}/(n^{8/3} + γσ) for all q: σ derivatives are accurate (≤ 7.2e-15), but ∂u/∂n_σ
  cancels at small q (about eps/q): 1.9e-2 at γ = 0.004, s² = 1e-12, and u itself 1.1e-2.
- 1 − 1/(1 + q) for all q: every derivative is accurate (first ≤ 9.0e-15, second ≤ 7.6e-15 in σ,
  6.3e-14 mixed),
  but u loses eps/q relative at small q (5.3e-3 at q ≈ 2e-14; the absolute error stays eps).
- Two branches as above: largest relative error of u 3.7e-15, gradient 8.9e-15, Hessian
  3.4e-13 (single channel); for u_ab with both channels (n_β/n_α ∈ {1, 1e-3}): 3.9e-15,
  1.1e-14, 1.3e-12. The largest Hessian errors sit near exact zeros of an entry: for one
  channel ∂²u/∂n_σ² vanishes at q = 11/5 (the maximum is at q = 2.25) and ∂²u/∂n_σ∂σ_σσ at
  q = 1 (points with |q − 1| < 0.1 excluded); where the u_ab maximum lies relative to such a
  zero was not analyzed. Orders above 2 were not measured.

(E9) Same-spin LSDA correlation, [CHG08b] Eq. (25): e_c^{PW}(n_σ, 0) is the PW92 correlation
energy per volume (`lda/lda_c_pw.md`, (E5)) of the fully polarized density n_σ, that is

    e_c^{PW}(n_σ, 0) = n_σ ε_c(r_s(n_σ), 1) = n_σ G(r_s(n_σ); set 1)

with r_s(n_σ) = (3/(4π n_σ))^{1/3} and G and set 1 of `lda/lda_c_pw.md` (E1), (E2). The other
channel is exactly empty here: it is not raised to the density threshold (section 7), and
(1 − ζ)^{4/3} = 0 contributes nothing. Libxc evaluates it with ζ = 1 and differs from this
value by less than 2e-21 relative (the ε_ζ^{4/3} term of `lda/lda_c_pw.md` rule 3); not
measurable (probe "structure", same-spin rows, 2e-16).

(E10) Opposite-spin LSDA correlation, [CHG08b] Eq. (26):

    Δ_c(n_α, n_β) = e_c^{PW}(n_α, n_β) − e_c^{PW}(n_α, 0) − e_c^{PW}(0, n_β)

with e_c^{PW}(n_α, n_β) = n ε_c(r_s, ζ) of `lda/lda_c_pw.md` (E1)–(E5), including its rule 3
(1 ± ζ formed as 2n_α/n and 2n_β/n, 1 − ζ⁴ as a product).

**Form to evaluate (accuracy).** As a channel empties, (E10) as written subtracts two terms
of size n_α ε_c from each other to leave a result of size n_β. Measured in Float64 with
accurate PW92 pieces (probe "stoll"), relative error of Δ_c and of its first and second
derivatives with respect to n_α: about eps · n_α/n_β (n_α = 1: 9e-14, 1.4e-13, 2e-14 at
n_β/n_α = 1e-3; 1e-7, 2.5e-7, 2.6e-7 at 1e-9; 1e-4, 3.2e-4, 2.3e-4 at 1e-12). The derivatives
with respect to n_β are not affected. The output entries driven by ∂Δ_c/∂n_α alone, notably
v2rhosigma α-ββ (∂²e/∂n_α∂σ_ββ, which receives nothing from exchange or the same-spin terms),
carry that error in full. PureXC evaluates Δ_c in the following cancellation-free form, which
is algebraically identical to (E10) (n_α ≥ n_β shown; exchange the roles for n_β > n_α):

    Δ_c = T₁ + T₂ + T₃ + T₄

    T₁ = n_β G₁(r_s) + n_α [G₁(r_s) − G₁(r_α)]
    T₂ = −n_β G₁(r_β)
    T₃ = n [G₀(r_s) − G₁(r_s)] [(1 − f(ζ)) + f(ζ)(1 − ζ⁴)]
    T₄ = n α_c(r_s) f(ζ) (1 − ζ⁴) / f''(0)

where G₀, G₁ and −α_c = G₂ are G of `lda/lda_c_pw.md` with sets 0, 1, 2, r_s = r_s(n),
r_α = r_s(n_α), r_β = r_s(n_β), f and f''(0) = 1.709921 as in `lda/lda_c_pw.md` (E3)–(E4),
and the differences that cancel are formed without subtraction:

- r_s − r_α = r_α · expm1(−(1/3) log1p(n_β/n_α));
- G₁(r) − G₁(r′), with r = r_s, r′ = r_α, A, α₁, β₁…β₄ of set 1, P(r) = β₁ r^{1/2} + β₂ r +
  β₃ r^{3/2} + β₄ r², q(r) = 1/(2A P(r)), L(r) = log1p(q(r)):

      G₁(r) − G₁(r′) = −2A [ α₁ (r − r′) L(r) + (1 + α₁ r′) (L(r) − L(r′)) ]
      L(r) − L(r′) = log1p( −(P(r) − P(r′)) / (2A P(r) P(r′) (1 + q(r′))) )
      P(r) − P(r′) = (r − r′) [ β₁/(√r + √r′) + β₂ + β₃ (r + √(r r′) + r′)/(√r + √r′)
                                + β₄ (r + r′) ]

- 1 − f(ζ) = [ −2^{4/3} expm1((4/3) log1p(−u₋/2)) − u₋^{4/3} ] / (2^{4/3} − 2), with
  u₋ = 1 − ζ = 2n_β/n (and u₋^{4/3} replaced by ε_ζ^{4/3} when u₋ < ε_ζ, rule 3 of
  `lda/lda_c_pw.md`);
- 1 − ζ⁴ = u₊ u₋ (1 + ζ²), u₊ = 2n_α/n.

Measured (Float64, value and first and second derivatives with respect to n_α and n_β by
nested dual numbers, against 1024-bit BigFloat of (E10) as written; n_α ∈ {1e3, 1, 1e-3,
1e-8}, n_β/n_α ∈ {1, 0.1, 1e-3, 1e-6, 1e-9, 1e-12, 1e-15}; probe "stoll"): largest relative
error 1.1e-14 (second derivative in n_α at n_α = 1e3, n_β/n_α = 1e-3), all others below
1e-14. The same form holds at n_β = n_α (no cancellation there; measured 4e-17 to 1.8e-15).

**Accuracy of G (low density).** G of `lda/lda_c_pw.md` (E1) contains ln(1 + q) with
q = 1/(2A P(r_s)) → 0 as r_s → ∞. PureXC forms it as log1p(q). Formed as ln(1 + q), it
loses about eps/q relative; Libxc 7.0.0's `lda_c_pw` output and this functional's output both
show errors of that size at low density (section 7, "Libxc behavior").

(E11) Spin-restricted input: e(n, σ) = e(n/2, n/2, σ/4, σ/4) by (E2), so s_α² = s_β² =
s_av² = (σ/4)/(n/2)^{8/3} and Δ_c = e_c^{PW}(n/2, n/2) − 2 e_c^{PW}(n/2, 0). The restricted
derivatives are with respect to n and σ.

(E12) Exact-exchange data (not part of e or of any output). [CHG08b] Eq. (3) splits the
Coulomb operator as 1/r₁₂ = erf(ω r₁₂)/r₁₂ + erfc(ω r₁₂)/r₁₂; E_x^{LR-HF} is the Hartree–Fock
exchange of the occupied Kohn–Sham spin orbitals with the erf operator ([CHG08b] Eq. (4)) and
E_x^{SR-HF} the same with the erfc operator (Eq. (10)). The caller adds

    E_x^{LR-HF} + c_x E_x^{SR-HF} = exact exchange with the operator [erf(ωr) + c_x erfc(ωr)]/r
                                  = exact exchange with the operator [1 − (1 − c_x) erfc(ωr)]/r

with ω = 0.2 bohr⁻¹ and c_x = 0.222036. In Libxc's "CAM" convention, operator
[α + β erfc(ωr)]/r, this is α = 1, β = −(1 − c_x) = −c_{xσ,0} = −0.777964 (Libxc reports
cam_alpha = 1.0, cam_beta = −0.777964, cam_omega = 0.2; section 9).

## 5. Constants

| constant | value | source | status |
|---|---|---|---|
| ω | 0.2 bohr⁻¹ | [CHG08a] Table 1; Libxc `_omega` = 0.2, cam_omega = 0.2 | paper |
| c_x (short-range exact exchange) | 0.222036 | [CHG08a] Table 1 (2.22036 × 10⁻¹) | paper |
| c_{xσ,0}…c_{xσ,4} | 0.777964, 0.661160, 0.574541, −5.25671, 11.6386 | [CHG08a] Table 1; Libxc `_cx0`…`_cx4` | paper |
| c_{cσσ,0}…c_{cσσ,4} | 1.0, −6.90539, 31.3343, −51.0533, 26.4423 | [CHG08a] Table 1; Libxc `_css0`…`_css4` | paper |
| c_{cαβ,0}…c_{cαβ,4} | 1.0, 1.79413, −12.0477, 14.0847, −8.50809 | [CHG08a] Table 1; Libxc `_cos0`…`_cos4` | paper |
| γ_x | 0.004 | [CHG08b] Eq. (14) | paper |
| γ_ss | 0.2 | [CHG08b] Eq. (19) | paper |
| γ_ab | 0.006 | [CHG08b] Eq. (23) | paper |
| (3/2)(3/(4π))^{1/3} | 0.9305257363491000… | (E3), exact | paper |
| d_j of (E5) | (−1)^{j+1} 2/((j+2)!(2j+1)) | derived from (E4) | paper (derived) |
| PW92 parameters, f''(0) = 1.709921 | as in `lda/lda_c_pw.md` | [PW92] Table I | paper (values); the choice of `lda_c_pw` over `lda_c_pw_mod` is checked against Libxc (section 8) |
| a (dispersion damping) | 6.0 | [CHG08a] Table 1 | not part of PureXC; `disp/wb97x_d_dispersion.md` |

Every coefficient agrees with the default values of Libxc's public external parameters to all
printed digits (section 9). The signs of Table 1 were read from the published page image
(section 2).

**Constraint tying c_x to c_{xσ,0}.** [CHG08b] Eq. (32): c_{xσ,0} + c_x = 1, the uniform-gas
limit of exchange (at s = 0 and ω → 0 the exact and semilocal exchange together must be the
full LSDA exchange). [CHG08a] states that it is satisfied (text before Table 1), and
0.777964 + 0.222036 = 1 exactly in decimal; in Float64, 1 − 0.222036 == 0.777964 and
1 − 0.777964 == 0.222036. PureXC holds c_{xσ,0} (the linear coefficient of (E6), Libxc's
`_cx0`) as the parameter and derives the short-range exact-exchange fraction it reports as
c_x = 1 − c_{xσ,0} by Eq. (32), so that a parameter gradient sees the constraint and c_x is
not a parameter of its own. Libxc's API keeps them independent: `_cx0` and `_beta` are
separate external parameters, and its default `_beta` is −0.777964 =
−c_{xσ,0} (checked against Libxc: after setting `_cx0` alone to 0.5 through the public
`xc_func_set_ext_params_name`, Libxc still reports cam_beta = −0.777964; probe "api").

c_{cσσ,0} = c_{cαβ,0} = 1 are the uniform-gas constraints [CHG08b] Eqs. (29)–(30).

## 6. Building blocks

- `lda/lda_c_pw.md`: PW92 with the paper's constants (A = 0.031091, 0.015545, 0.016887 and
  f''(0) = 1.709921), its (E1)–(E5) and its rule 3 for 1 ± ζ. Used for e_c^{PW}(n_α, n_β),
  e_c^{PW}(n_σ, 0) and the pieces G₀, G₁, G₂ of (E10). Its thresholds rule is **not** used: the
  rule of section 7 replaces it for the whole functional.
- `lda/lda_x_erf.md`: the short-range LSDA exchange (E3) and its attenuation factor F,
  (E4)–(E5), with that spec's variable a_σ = ω/(2k_Fσ) (the same as here), its series, its
  evaluation rule and its erf requirement. Its thresholds rule is **not** used.
- `lda/lda_x.md`: the ω = 0 limit of (E3) only (a check, not a component).
- No other component. The B97 factors (E6)–(E8) and the Stoll split (E9)–(E10) are defined
  here; `hyb/hyb_mgga_xc_wb97m_v.md` uses the same u variables with the same γ values and
  the same two-branch form (after (E8)). The same pieces, with other coefficients and ω,
  make ωB97 (Libxc 463) and ωB97X (Libxc 464), whose default external parameters Libxc reports
  as [CHG08b] Table I (section 9); they are not specified here.

Facts the implementation has to carry:

1. **One spin-resolved formula.** Restricted input is (E11), not a separate formula.
2. **No σ_αβ.** e depends on σ_αα and σ_ββ only; every σ_αβ output is zero.
3. **Exact-exchange data.** ω = 0.2 bohr⁻¹, long-range fraction 1, short-range fraction
   c_x = 1 − c_{xσ,0} = 0.222036 (section 5), in the functional's number type, reported to
   the caller (the analogue of Libxc's cam_alpha, cam_beta, cam_omega; there is no global
   exact-exchange fraction: Libxc's exx_coefficient reports nothing). The semilocal outputs never include them.
4. **Kind.** Exchange-correlation (Libxc: `exchange_correlation`).
5. **Dispersion.** Not computed; see `disp/wb97x_d_dispersion.md`.

## 7. Domain, thresholds and limits

Domain: n_α, n_β ≥ 0, σ_αα, σ_ββ ≥ 0, σ ≥ 0, ω > 0. Negative density or σ, NaN or Inf is a
caller error (design: throws), as is σ_αβ² > σ_αα σ_ββ beyond a rounding bound (although e
does not depend on σ_αβ, the input check is the same as for every GGA). ω = 0 is not this
functional (it is a B97 variant); (E4) and (E5) need a > 0 and y finite.

### PureXC rule

Parameters, defaults as Libxc 7.0.0 reports them for this functional: density threshold
n_thr = 1e-14; gradient threshold σ_thr = 2.1544346900318888e-19 = n_thr^{4/3} (Float64), so
σ_thr² = 4.6415888336128007e-38. Applied as follows (each clause checked against Libxc
outputs, below):

1. If the total density n < n_thr (strict), the energy and every derivative are zero.
2. Polarized input: each channel density is raised to n_σ,r = max(n_σ, n_thr), and (E2) is
   evaluated at the raised densities. As in `gga/gga_c_lyp.md` rule 2, every derivative is
   that of e at the raised densities (the derivative with respect to a raised channel is the
   derivative at n_thr, not zero), `zk` is e/(n_α,r + n_β,r) there, and the energy output is
   e_out = n · zk with the caller's n. Restricted input: nothing is raised; n_α = n_β = n/2.
3. A channel whose density as given is at or below the threshold, n_σ ≤ n_thr (restricted:
   n/2 ≤ n_thr, that is n ≤ 2 n_thr), contributes nothing of its own: its exchange term
   e_xσ^{SR} g_x and its same-spin term e_c^{PW}(n_σ, 0) g_ss are zero, **and** its
   e_c^{PW}(n_σ, 0) is taken as zero inside Δ_c of (E10). The opposite-spin term is kept:
   Δ_c g_ab with Δ_c = e_c^{PW}(n_α,r, n_β,r) minus the same-spin energies of the channels that
   are not cut off, and s_av² formed from both channels' s_σ² (each at its raised density and
   floored σ_σσ). In the cancellation-free form of (E10), cutting off channel β means using
   Δ_c + e_c^{PW}(0, n_β) = T₁ + T₃ + T₄ (T₂ dropped); cutting off both channels means
   Δ_c = e_c^{PW}(n_α,r, n_β,r).
4. Gradient floor. Polarized: σ_σσ is raised to max(σ_σσ, σ_thr²) before s_σ² is formed.
   Restricted: σ is raised to max(σ, σ_thr²) and then σ_σσ = σ/4, so the restricted floor is
   σ_thr²/4 per channel, a quarter of the polarized one. The derivatives at a raised σ are
   those at the floor. σ_αβ is not used.
5. ζ: only inside e_c^{PW}(n_α, n_β), by `lda/lda_c_pw.md` rule 3 (u± = 2n_σ/n, the factor
   u±^{4/3} replaced by ε_ζ^{4/3} for u± < ε_ζ, ε_ζ = 2.220446049250313e-16). With rule 2,
   u₋ ≥ 2 n_thr/n, which is below ε_ζ only for n > 90. Measured against Libxc at n_β = 0
   (Libxc behavior, "fully polarized and raised channels"): Libxc follows this rule where
   u₋ is well below ε_ζ, and differs from it for u₋ just below ε_ζ.

Consequences of rule 3: e and its derivatives are discontinuous where a channel crosses n_thr
(restricted: at n = 2 n_thr; measured below, zk changes by 16 %). At low density with σ = 0
the floor of rule 4 is not negligible: σ_thr²/n_σ^{8/3} is of order 1 at n_σ ≈ n_thr, so
s_σ² there is set by the floor.

### Libxc behavior (information; checked against Libxc 7.0.0 outputs, probes "thresholds" and "model")

Libxc reports density_threshold 1.0e-14, sigma_threshold 2.1544346900318888e-19,
zeta_threshold 2.220446049250313e-16, tau_threshold 1.0e-20 (unused), the same in both spin
cases.

- Rule 1: restricted σ = 0, n = 0.999e-14 gives zk = vrho = vsigma = 0; n = 1.0e-14 gives
  zk = −1.499965795142489e-5. Polarized (6e-15, 3e-15) and (4.995e-15, 4.995e-15) give zero.
- Rules 2 and 3, polarized: (n_α, n_β) = (5e-15, 5e-15), (5.005e-15, 5.005e-15),
  (9.995e-15, 9.995e-15) and (8e-15, 3e-15) give the same zk = −1.8749837418677106e-5,
  vrho = (−2.444717983544519e-5, same), vsigma_αα = vsigma_ββ = −3.91592535439369e16: both
  channels raised to 1e-14 and both cut off. (E2) under rules 2–4 in BigFloat gives
  −1.8749837413806697e-5, −2.444717983232382e-5, −3.915925353376499e16 (relative 2.6e-10,
  1.3e-10, 2.6e-10; the residual is Libxc's low-density PW92 error, below); without the
  cut-off of rule 3 it gives −1.3144e-5, and (1.0005e-14, 1.0005e-14), where rule 3 no longer
  applies, gives zk = −1.3146997632091418e-5 (BigFloat −1.3146997663021878e-5).
- Rule 2 and 3, one weak channel: (0.01, n_β) with σ = (1e-3, 0, 0) gives bit-identical
  outputs through order 2 for n_β ∈ {0, 5e-15, 1e-14} (zk = −0.14726321572636097,
  vrho = (−0.0367438762502333, −0.07603804533613447), vsigma_ββ = 1.1553341376828916e20,
  v2rho2_ββ = 2.380513294386288e11), and different ones at n_β = 1.0000001e-14 (vrho_β =
  −0.07603900287113556): the cut-off includes equality. These Libxc values are not the
  rule's exact values in their Δ_c-dependent entries: (E2) under rules 1–5 in BigFloat
  differs from them by 2.8e-6 in vrho_β, 1.5e-4 in vsigma_ββ (exact 1.155163261e20) and
  3.3e-4 in v2rho2_ββ, while zk, vrho_α and vsigma_αα agree to 4e-14 (see "fully polarized
  and raised channels"). At (1e-4, 2e-15), σ = (1e-9, 0, 0),
  vrho_β = −0.05863073329088159 against −0.05863073386032994 for rules 2–4 (1e-8) and
  −0.0586234 without rule 3 (1.2e-4); at (1e-6, 1e-14), σ = (1e-14, 0, 1e-35), vrho_β =
  −0.029347936618520802 against −0.029347924212454964 (4e-7) and −0.0293312 without rule 3.
  The remaining differences at these nearly polarized points are Libxc's (see "near full
  polarization" below).
- Rule 3, restricted: with σ = 0, the decomposition of Libxc's output into its fifteen terms
  (one coefficient set to 1 through the public `xc_func_set_ext_params`, the others to 0) at
  n = 1.5e-14 and 2.0e-14 shows every exchange and same-spin term exactly 0 and the
  opposite-spin terms equal to e_c^{PW}(n/2, n/2) g_ab (for example at n = 2.0e-14 the
  u⁰ term is −1.8559142325996356e-5, the full PW92 ε_c(n, 0)); at n = 2.001e-14 all fifteen
  terms are those of (E2). zk: −1.8608513084479e-5 at n = 2.0e-14, −1.5673545563380693e-5 at
  2.001e-14 (the discontinuity). The model of rules 1–4 reproduces Libxc at n = 1.5e-14,
  2.0e-14 (σ = 0) and 1.2e-14 (σ = 1e-30), 1.9e-14 (σ = 1e-25) to 2.2e-9 in zk, vrho and vsigma,
  except vsigma at n = 1.9e-14, σ = 1e-25 (0.0131742 against 0.0131743, 2.7e-6, a small
  value from cancelling terms).
- Rule 4: restricted n = 1e-12, σ ∈ {0, 0.5, 1} × σ_thr² give bit-identical outputs
  (zk = −6.702667541724286e-5, vsigma = 8.637764892559473e15, v2sigma2 =
  −3.052995261709925e48), 1.5 σ_thr² gives different ones. Polarized (0.01, 1e-12),
  σ = (1e-3, 0, f σ_thr²): identical for f ∈ {0, 0.5, 1}, different for f = 1.5. With
  σ = 0 at n ≤ 3e-14, Libxc's zk matches (E2) only with σ_σσ = σ_thr²/4 (restricted), not
  with σ_thr² or with no floor (decomposition probe).
- σ_αβ: at (0.3, 0.1), σ_αα = 0.02, σ_ββ = 0.01 and σ_αβ ∈ {−1e-3, 0, 3e-4, 0.014, 0.02}, every
  output is identical and vsigma_αβ is exactly 0. (0.02 exceeds √(σ_αα σ_ββ) = 0.01414; Libxc
  accepts it; PureXC throws, design.)
- Low density (PW92 logarithm): Libxc's results lose accuracy roughly like eps/q with
  q = 1/(2A P(r_s)) of PW92 set 0. Restricted, PBE reduced gradient 0.5, Libxc against (E2) in
  BigFloat: zk 9.2e-10 and vrho 5.0e-10 at n = 3e-14; 8.0e-10, 3.5e-10 at 1e-13; 5.1e-11,
  1.0e-11 at 1e-12; 1.4e-11, 3.4e-12 at 1e-10; 1.3e-14, 5.4e-14 at 1e-8. Libxc's `lda_c_pw` alone
  shows the same: 7.7e-10 at 3e-14, 6.2e-12 at 1e-10 (eps/q: 2.8e-9 and 1.3e-11). Consistent
  with ln(1 + q) formed directly; the cause was not checked. Below the 1e-6 floor everywhere
  above the threshold.
- Near full polarization: Libxc's outputs differ from (E2) by amounts that grow like
  eps/(1 − ζ). At n = 1, σ_αα = 0.5, σ_ββ = n_β^{8/3} (s_β = 1), Libxc against (E2) in BigFloat
  (probe "nearpol"), relative difference at 1 − ζ = 1e-6, 1e-8, 1e-10, 1e-12: vrho_β 1.5e-12,
  1.2e-11, 5.6e-9, 2.0e-6; vsigma_ββ 9.5e-11, 1.3e-9, 4.2e-7, 1.4e-4; v2rho2_ββ 1.7e-10,
  1.5e-10, 9.0e-7, 3.3e-4; v2rhosigma α-ββ 3.1e-10, 5.0e-8, 4.3e-6, 3.9e-4; v2rhosigma β-ββ
  1.3e-10, 3.3e-10, 6.4e-7, 2.4e-4. vrho_α and v2rho2_αα agree to 3e-16 throughout. With a
  flat 1e-6 floor, points with 1 − ζ ≲ 1e-10 at n = 1 fail on correct code; the tolerance
  policy's "larger of Libxc's error and 4 eps against BigFloat" covers them. Which factors
  Libxc forms from a rounded ζ was not checked.
- Fully polarized and raised channels (probes "fullpol", "zedge"). At n_β = 0 (raised to
  n_thr and cut off by rules 2–3), σ = (σ_αα, 0, 0), Libxc against (E2) under rules 1–5 in
  768-bit BigFloat: zk, vrho_α and vsigma_αα agree to 4e-14 (2.2e-13 at n_α = 1e-4, 5e-16
  at n_α ≥ 1). The
  entries of the raised channel that depend on Δ_c do not. Relative difference of vrho_β,
  vsigma_ββ, v2rho2_ββ:

  | n_α (σ_αα) | vrho_β | vsigma_ββ | v2rho2_ββ |
  |---|---|---|---|
  | 1e-4 (1e-9) | 9.7e-9 | 2.7e-6 | 5.7e-6 |
  | 0.01 (1e-3) | 2.8e-6 | 1.5e-4 | 3.3e-4 |
  | 1 (0.5) | 7.8e-5 | 5.8e-3 | 1.3e-2 |
  | 100 (1e3) | 1.8e-2 | 1.3 | 3.0 |
  | 1e3 (1e5) | 1.4e-2 | 1.0 (Libxc gives exactly 0.0; exact −6.97e20) | 2.3 |

  Two sources, separated by setting `_cos1`…`_cos4` to 0 through the public
  `xc_func_set_ext_params_name` (then g_ab = 1, vsigma_ββ is exactly 0 in both, and Δ_c
  enters vrho_β only through ∂Δ_c/∂n_β, which (E10) as written forms without cancellation).
  With g_ab = 1, vrho_β differs by 9.8e-12, 8.3e-10, 4.0e-9 and v2rho2_ββ by 5.5e-8, 2.2e-5,
  5.3e-4 at n_α = 1e-4, 0.01, 1: the eps/(1 − ζ) growth of "near full polarization". The
  remainder with the default coefficients is consistent with Δ_c of (E10) formed by
  subtraction: its value is of size n_thr |ε_c| while the subtracted terms are of size
  n_α |ε_c|, a loss of about eps · n_α/n_thr, which enters through Δ_c ∂g_ab/∂s_av² times the
  large ∂s_av²/∂σ_ββ and ∂s_av²/∂n_β of the raised channel. At n_α = 1e3 that ratio is 1e-17,
  below eps, consistent with Libxc's exact 0. How Libxc forms Δ_c was not checked. At such
  points the Δ_c-dependent entries (vrho, vsigma of the raised channel and their second
  derivatives, including v2rhosigma α-ββ) are checked against (E2) in BigFloat, not against
  Libxc, under the "larger of Libxc's error and 4 eps against BigFloat" tolerance policy.

  Rule 5, measured with g_ab = 1 at n_β = 0: at n_α = 200 and 1e3 (u₋ = 1e-16 and 2e-17,
  below ε_ζ) Libxc agrees with rule 5 to 2.6e-15 in vrho_β and 1.5e-15 in v2rho2_ββ, and the
  rule without the ε_ζ replacement differs from Libxc by 2.5e-6 and 1.4e-6 in vrho_β and by
  1.0 in v2rho2_ββ. Just below ε_ζ Libxc does not follow rule 5: at n_α = 95, 100, 120
  (u₋ = 2.1e-16, 2.0e-16, 1.7e-16) Libxc's values are those without the replacement, to the
  near-polarization error (5.3e-7 to 7.7e-7 in vrho_β, 0.26 to 0.37 in v2rho2_ββ), while
  rule 5 makes v2rho2_ββ about 2e9 times smaller in magnitude. This is consistent with Libxc
  deciding on its Float64 value of 1 − ζ with a strict test (that value is 3.3e-16, 3.3e-16,
  2.2e-16 at n_α = 95, 100, 120 and 0 at n_α = 200); not checked in Libxc's source. PureXC
  keeps rule 5 on the exact u₋ = 2n_β/n; points with u₋ within a factor of about 2 of ε_ζ
  are checked against BigFloat. At n_α = 50, 80, 89 (u₋ above ε_ζ) Libxc's v2rho2_ββ differs
  from the rule by 0.13 to 0.32, the near-polarization error.
- Large reduced gradient (probe "largegrad", restricted, Libxc against (E2) in BigFloat):
  zk and vrho agree to 4e-13 or better, vsigma does not. Relative difference of vsigma:
  1.5e-9 at PBE s = 1.6e3 (n = 1e-3, σ = 1), 9.9e-8 at 3.5e3 (n = 1e-4, σ = 1e-2), 3.5e-8 at
  5.1e3 (n = 1e-9, σ = 1e-15), 4.5e-7 at 1.6e4 (n = 1e-6, σ = 1e-6), 4.1e-6 at 1.6e5 (n = 1e-9,
  σ = 1e-12), 5.8e-5 at 1.6e5 (n = 1e-6, σ = 1e-4), 7.8e-4 at 1.6e6 (n = 1e-9, σ = 1e-10).
  The growth with s is consistent with the eps·q cancellation of the form γs²/(1 + γs²)
  under differentiation (after (E8)); how Libxc forms the derivative was not checked, and the
  error is not a function of s alone (the two points at s = 1.6e5 differ by a factor 14).
  The excess over 1e-6 is Libxc's error: tests reaching s ≳ 1e4 check vsigma (and the second
  derivatives in σ) against BigFloat.

### Limits

- n_σ → 0 (above the threshold): a_σ → ∞, F ≈ 1/(36 a_σ²), e_xσ^{SR} ≈ −(3/2)(3/(4π))^{1/3}
  (6π²)^{2/3} n_σ² /(9 ω²). The series (E5) gives terms n_σ², n_σ^{8/3}, n_σ^{10/3}, …:
  derivatives through order 2 are finite as n_σ → 0; the order-3 derivative grows like
  n_σ^{−1/3} (from the n_σ^{8/3} term) and is finite above n_thr only. The same-spin PW92
  term's second derivative grows like n_σ^{−2/3} (see the ζ → ±1 bullet). s_σ² → ∞ at
  fixed σ_σσ, u → 1, g → Σᵢ cᵢ (at u = 1 the sums of the coefficients of section 5: g_x = 8.395555,
  g_ss = 0.81791, g_ab = −3.67696).
- n_σ → ∞: a_σ → 0, F = 1 − (8√π/3) a_σ + O(a_σ²); e_xσ^{SR} tends to Slater exchange.
- σ_σσ → 0: g is a polynomial in u and u is analytic in s² at 0, so every σ derivative is
  finite at σ = 0 (no behavior like B88's v2sigma2, `gga/gga_x_b88.md`). With the floor of
  rule 4 the derivatives at σ = 0 are those at σ_thr²; at n ≳ 1e-10 this differs from the
  σ = 0 value by less than rounding.
- ζ → ±1: the second density derivatives of e_c^{PW}(n_α, n_β) and of e_c^{PW}(0, n_β) each
  diverge like n_β^{−2/3}; Δ_c g_ab and e_c^{PW}(0, n_β) g_ss carry both. They are finite above
  the threshold because of rule 2. Measured at n = 1e-6, 1 − ζ = 1e-6 (n_β = 5e-13, σ = 0
  floored): v2rho2_ββ = 6.0125e7, essentially the sum of the opposite-spin u⁰ term 9.394e7 and
  the same-spin u⁰ term −3.381e7 (each with unit coefficient; the exchange u⁰ term is −78.5). There, ignoring the σ floor changes
  v2rho2_ββ by 1.9e-4 relative (s_β² = σ_thr²/n_β^{8/3} ≈ 3e-5 and its second n_β derivative
  is large), so the floor of rule 4 matters for comparisons at nearly empty channels.

## 8. Known misprints and ambiguities

- **Which PW92.** [CHG08b] says only "Perdew–Wang parametrization" (text after Eq. (24)).
  PW92 exists in programs with the paper's A values and rounded f''(0) (`lda_c_pw`) and with
  the PBE code's (`lda_c_pw_mod`). Checked against Libxc outputs (probe "structure"): with
  c_{cσσ} = c_{cαβ} = (1, 0, 0, 0, 0) and c_x = 0 set through `xc_func_set_ext_params`,
  Libxc's ωB97X-D output equals `lda_c_pw` to 3.6e-16 at five polarized points and differs
  from `lda_c_pw_mod` by 3.2e-7 to 8.4e-6; the full functional with `lda_c_pw_mod` in place of
  `lda_c_pw` differs from Libxc by 1.3e-7 to 6.9e-7 in zk (with `lda_c_pw`: ≤ 5.8e-15).
  Resolved: `lda/lda_c_pw.md`. **Not settled** from the papers; what Q-Chem (the program of
  [CHG08a]) uses was not checked.
- **Reference of Table 1.** The caption of [CHG08a] Table 1 says the parameters are
  "defined in eqn (28) of ref. 28"; ref. 28 of the published article is H. Rydberg,
  B. I. Lundqvist, D. C. Langreth, M. Dion, Phys. Rev. B 62, 6997 (2000) (with later papers
  of that group), while [CHG08b] is ref. 18. Resolved as a misprint for ref. 18: the text of
  Sec. 2 cites "the ωB97X [18] functional", and the preprint cites [18] at the same place.
- **Minus signs.** The text layers of both [CHG08a] PDFs (published and preprint) drop every
  minus sign of Table 1. The signs were read from the rendered page and agree with Libxc's
  defaults (section 9).
- **s_σ.** [CHG08b] defines s_σ = |∇n_σ|/n_σ^{4/3} (Becke's variable). γ_x, γ_ss and γ_ab
  belong to this definition; using the PBE reduced gradient would change every term.
  Checked against Libxc outputs (probe "structure": the u¹ and u³ exchange terms, the u¹ and
  u⁴ same-spin terms and the u¹ and u² opposite-spin terms each agree with (E2) to 1.5e-13 or
  better at five polarized points).
- **Kernel of Eq. (10).** [CHG08b] Eq. (10) prints erfc(ω r₁₂)/r₁₂ for E_x^{SR-HF}, and
  Eq. (3) gives the split; the exact-exchange data (E12) follow from them. Checked against
  Libxc's reported cam_alpha = 1, cam_beta = −0.777964 (section 9).
- **c_x and c_{xσ,0}.** Independent in Libxc's API, tied by [CHG08b] Eq. (32) (section 5).
- **ω-dependence of the gradient correction.** [CHG08b] (Sec. III) notes that the
  enhancement factor of short-range exchange should depend on ω and that g_x does not; this is
  the functional's definition, not an error.
- **Dispersion and the quantum_engine program.** The program this spec serves (method
  `b97x-d` in `src/engine/config.rs` of the Rust source) maps the method to a hybrid GGA
  with Libxc id 0 (no functional) and an exact-exchange fraction 0.157, with no range
  separation, and its dispersion dispatcher sends "b97x-d" to Grimme's D3(BJ)
  (`src/dft/vdw.rs`). 0.157 equals ωB97X's c_x = 0.157706 ([CHG08b] Table I) to three
  digits, not ωB97X-D's 0.222036, and D3(BJ) is not the dispersion of [CHG08a]. Recorded as
  information for whoever wires ωB97X-D into that program; it does not change this spec.

## 9. Libxc oracle

- Identifier `hyb_gga_xc_wb97x_d` (number 471), Libxc 7.0.0 through Libxc.jl, `n_spin = 1` and
  `2`.
- Name "wB97X-D range-separated functional", kind exchange_correlation, family hyb_gga;
  `is_hybrid` true, `is_global_hybrid` false. Flags: vxc, exc, fxc, enforce_fhc, hyb_cam,
  dim3. Supported derivatives [0, 1, 2].
- References reported by the API: [CHG08a] (doi 10.1039/B810189B) only.
- External parameters reported by the API (18; default and current value equal):
  `_cx0`…`_cx4` = 0.777964, 0.66116, 0.574541, −5.25671, 11.6386 ("u^i coefficient for
  exchange"); `_css0`…`_css4` = 1.0, −6.90539, 31.3343, −51.0533, 26.4423 ("u^i coefficient
  for same-spin correlation"); `_cos0`…`_cos4` = 1.0, 1.79413, −12.0477, 14.0847, −8.50809
  ("u^i coefficient for opposite-spin correlation"); `_alpha` = 1.0 ("fraction of HF
  exchange"); `_beta` = −0.777964 ("fraction of short-range exchange"); `_omega` = 0.2
  ("range-separation constant").
- Hybrid parameters reported: cam_alpha 1.0, cam_beta −0.777964, cam_omega 0.2;
  exx_coefficient, nlc_b and nlc_C report nothing (no dispersion or VV10 term).
- No auxiliary components (`xc_num_aux_funcs` = 0).
- Thresholds: section 7.
- For comparison (same API): `hyb_gga_xc_wb97x` (464) reports `_cx0`… = 0.842294, 0.726479,
  1.0476, −5.70635, 13.2794, `_css`… = 1.0, −4.33879, 18.2308, −31.743, 17.2901, `_cos`… =
  1.0, 2.37031, −11.3995, 6.58405, −3.78132, cam (1, −0.842294, 0.3); `hyb_gga_xc_wb97`
  (463) reports `_cx0`… = 1.0, 1.13116, −2.74915, 12.09, −5.71642, cam (1, −1.0, 0.4); both
  equal [CHG08b] Table I.

Probe "structure" (orders 0, polarized, five points (n_α, n_β, σ_αα, σ_αβ, σ_ββ) =
(0.3, 0.1, 0.02, 0.005, 0.01), (1, 1e-3, 0.5, 1e-4, 1e-6), (1e-4, 3e-5, 1e-9, 0, 2e-10),
(10, 4, 50, −3, 9), (2e-3, 2e-3, 1e-5, 1e-5, 1e-5)): Libxc with single coefficients set to 1
through `xc_func_set_ext_params` against (E2) in BigFloat. Exchange u⁰ at ω = 0.2 and ω = 0.5:
≤ 6.8e-15; exchange u¹, u³: ≤ 1.5e-13; same-spin u¹, u⁴: ≤ 8.7e-14; opposite-spin u¹, u²:
≤ 1.4e-13; full default functional: ≤ 5.8e-15. The 1e-13 values are at (1, 1e-3), a nearly
polarized point.

Probe "attenuation" (exchange u⁰ only, restricted, σ = 0): Libxc against (E3) in BigFloat,
relative difference of zk ≤ 2.3e-16 and of vrho ≤ 3.0e-16 for n from 1e-13 (a = 696) to 1e-6
(a = 3.2), and ≤ 1.6e-15 for n from 1e-4 to 1e3; v2rho2 at n = 0.01: −6.435136757129922
against −6.4351367571299205.

Probe "verify" (orders 0–2, every output; (E2) under rules 1–4 in 768-bit BigFloat, first
and second derivatives by BigFloat central differences with relative step 1e-45; Libxc in
Float64 at default thresholds):

- Restricted, 112 points: n log-spaced over [1e-10, 1e3] (14 values) × PBE reduced gradient
  s ∈ {0, 0.01, 0.1, 0.5, 1, 2, 5, 10}. Largest relative difference: 4.0e-11 zk, 2.8e-11 vrho,
  1.2e-10 vsigma, 2.8e-11 v2rho2, 5.1e-11 v2rhosigma, 3.9e-11 v2sigma2, all at n = 1e-10 (the
  low-density PW92 effect of section 7); on the 12 densities from 1e-8 to 1e3 (96 points) the
  largest are 2.7e-13 zk, 1.4e-11 vrho, 8.6e-13 vsigma, 1.9e-11 v2rho2, 5.0e-11 v2rhosigma,
  1.7e-12 v2sigma2.
- Polarized: n log-spaced over [1e-8, 1e3] (12 values) × ζ ∈ {0, ±0.5, ±0.95} × s ∈ {0, 0.3,
  2, 10} (s_α from 2n_α, s_β = s/2 from 2n_β; σ_αβ = ½ √(σ_αα σ_ββ)). Largest relative
  difference over entries not below 1e-10 of their row's largest entry: 2.0e-12 zk, 5.3e-12
  vrho, 3.3e-11 vsigma, 1.1e-10 v2rho2, 6.3e-11 v2rhosigma, 2.2e-10 v2sigma2.
- Polarized, |ζ| = 1 − 1e-6 at n ≥ 1e-6 (points with a channel at or below n_thr excluded):
  4.5e-14 zk, 4.6e-9 vrho, 5.3e-9 vsigma, 2.2e-8 v2rho2, 1.4e-8 v2rhosigma, 6.4e-9 v2sigma2.
- Every output meets 1e-6 relative at every point of this grid.

Reference values (Libxc 7.0.0, Float64; last column: largest relative difference of (E2) under
rules 1–4 in BigFloat from the Libxc values in the row, probe "reftab"):

| input | zk; vrho; vsigma | rel. diff |
|---|---|---|
| n = 1.0e-6, σ = 1.0e-14 | −0.0018841112520594143; −0.0069211572593275905; 169450.2393039983 | 6.1e-14 |
| n = 0.01, σ = 0.001 | −0.12025742988695612; −0.009574509819498365; −0.6863294197900752 | 6.8e-14 |
| n = 1.0, σ = 0.5 | −0.5478303458129848; −0.7503488405986508; 0.004307409687572674 | 6.0e-16 |
| n = 100.0, σ = 1.0e4 | −2.6882153885762174; −3.5969871157081923; 4.0575935676248704e-5 | 3.2e-16 |
| (n_α, n_β) = (0.3, 0.1), (σ_αα, σ_αβ, σ_ββ) = (0.02, 0.005, 0.01) | −0.4141795228871716; −0.6178765205867559, −0.4547729714167822; 0.08555045429409053, 0.0, −0.03035298500698852 | 9.6e-16 |
| (1.0, 0.001), (0.5, 1e-4, 1e-6) | −0.662908938265311; −0.9231285152866657, −0.5364168676679762; 0.012640700521817509, 0.0, 88.81193721435469 | 1.2e-13 |

The two largest values in the column are at small vsigma or vrho values (rows 1 and 2) and at
a nearly empty β channel (row 6).

Probes (Julia, run in a scratch environment with Libxc.jl; not part of the repository):
"api" (identity and external parameters), "structure" (single-coefficient decomposition),
"attenuation" and "switch" (F in Float64 and BigFloat; reported in `lda/lda_x_erf.md`), "stoll" (Δ_c forms), "thresholds"
and "model" (section 7), "verify", "nearpol", "reftab", "uform" (forms of u, after (E8)),
"fullpol", "zedge" and "largegrad" (section 7). The "verify" grid stops at PBE s = 10 and
excludes channels at or below n_thr; "fullpol" and "largegrad" cover those regions.

Libxc's source tree provided for this spec is a 7.2.0 development version ("unreleased" in its
change log), not the 7.0.0 of the oracle. Its files for this functional were opened (to see
which PW92 parameter set it names), but every fact above marked "checked against Libxc" was
established from Libxc 7.0.0's public API and outputs.
