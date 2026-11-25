# hyb_mgga_x_m06_2x: M06-2X hybrid meta-GGA exchange

## 1. Identifier

- Libxc identifier `hyb_mgga_x_m06_2x`, number 450 (`XC_HYB_MGGA_X_M06_2X` in `xc_funcs.h`,
  "Minnesota M06-2X hybrid exchange functional").
- Family hybrid meta-GGA (Libxc reports family `hyb_mgga`, global hybrid), kind exchange.
- The semilocal exchange part of M06-2X plus the fraction X = 0.54 of exact (Hartree–Fock)
  exchange, which the caller adds (E6). The correlation part is a separate functional,
  `mgga/mgga_c_m06_2x.md` (Libxc 236). M06-2X exchange-correlation is the sum of the two plus
  0.54 E_x^HF; the quantum_engine method `m062x` uses exactly the pair 450 + 236 with exact-
  exchange fraction 0.54 (the quantum_engine DFT spec, 05-dft.md, method table, row
  `m062x`: HybridMetaGGASplit(450, 236), exact-exchange fraction 0.54).
- Spin cases: spin-restricted (inputs n, σ, τ) and spin-polarized (inputs n_α, n_β, σ_αα,
  σ_αβ, σ_ββ, τ_α, τ_β). No Laplacian input.

## 2. References

- [M06] Y. Zhao and D. G. Truhlar, Theor. Chem. Acc. 120, 215 (2008),
  doi:10.1007/s00214-007-0310-x. Read (the published Springer PDF, 34 pages). Sec. 3.1,
  Eqs. (1)–(5) define x_σ, τ_σ, z_σ, γ and h; Sec. 4.1, Eqs. (6)–(11), the exchange form, with
  the statement that M06-2X has h_X ≡ 0 (text after Eq. (11)); Sec. 4.3, Eq. (19), the
  hybrid mixing; Sec. 4.4, Eq. (20), the uniform-gas constraint, and Eq. (24) with the
  sentence before it, its M06-2X form (d₀–d₅ eliminated, a₀ + X/100 = 1); Table 2, the
  parameters.
  This is the only reference Libxc's API reports for this functional.
- [M06-E] Erratum, Theor. Chem. Acc. 119, 525 (2008), doi:10.1007/s00214-007-0401-8. Not read
  (publisher page blocked the download); its published summary says it corrects two columns
  of Table 7 (benchmark errors), which this spec does not use.
- [M06-L] Y. Zhao and D. G. Truhlar, J. Chem. Phys. 125, 194101 (2006),
  doi:10.1063/1.2370993. Read (a copy with handwritten corrections, hosted by the authors'
  group). Sec. IV.A gives the same exchange form as [M06] Eqs. (6)–(11); used only to
  cross-check and for the misprints of section 8.
- [PBE] PBE exchange, as in `gga/gga_x_pbe.md`.

## 3. Variables and units

Hartree atomic units.

| symbol | meaning | unit |
|---|---|---|
| n_α, n_β, n = n_α + n_β | spin and total densities ([M06] writes ρ_σ) | bohr⁻³ |
| σ_αα = ∇n_α·∇n_α, σ_αβ, σ_ββ | contracted spin-density gradients (Libxc's inputs) | bohr⁻⁸ |
| σ = ∇n·∇n | restricted input | bohr⁻⁸ |
| τ_σ = ½ Σ_i^occ \|∇ψ_iσ\|² | kinetic energy density of the occupied Kohn–Sham orbitals of spin σ, [M06] Eq. (2) | hartree bohr⁻³ |
| τ = τ_α + τ_β | total kinetic energy density; restricted input | hartree bohr⁻³ |
| τ^LSDA_σ = (3/10)(6π²)^{2/3} n_σ^{5/3} | uniform-gas kinetic energy density of spin σ, [M06] Eq. (11) | hartree bohr⁻³ |
| s_σ² = σ_σσ / (4 (6π²)^{2/3} n_σ^{8/3}) | squared PBE reduced gradient of the density 2n_σ (`gga/gga_x_pbe.md` (E4)) | — |
| w_σ | kinetic-energy-density variable, (E4) | — |
| e | semilocal exchange energy per volume | hartree bohr⁻³ |

**τ convention.** τ_σ includes the factor ½ ([M06] Eq. (2), and the same in [M06-L] Eq. (2)).
Libxc's `tau` input uses the same convention: at σ = 0 and τ_σ = τ^LSDA_σ (so w_σ = 0 by (E4))
Libxc's zk is a₀ = 0.46 times its `lda_x` zk to 1 ulp at n = 1e-3, 0.3 and 10 (probe "ueg";
checked against Libxc outputs; with τ = (3/10)(3π²)^{2/3} n^{5/3} formed in Float64 the ratio
is 0.46 at all three, and a τ rounded differently has given 0.4599999999999999 at n = 1e-3,
so a test compares with a tolerance, not ==), and the equations below with τ as defined here reproduce
Libxc to ≤ 2.2e-14 in zk (section 9). A caller holding Σ_i |∇ψ_i|² (without ½) must halve
it. In the restricted case Libxc's `tau` is the total τ = τ_α + τ_β, and τ_σ = τ/2. (The
quantum_engine kernel passes `tau_at_point(...) * 0.5` to Libxc; what `tau_at_point` returns
was not checked.)

**Outputs** follow `gga/gga_x_pbe.md` with τ added, in Libxc's order: `zk`; `vrho` (α, β);
`vsigma` (αα, αβ, ββ); `vtau` (α, β); `v2rho2` (αα, αβ, ββ); `v2rhosigma` (α-αα, α-αβ, α-ββ,
β-αα, β-αβ, β-ββ); `v2rhotau` (α-α, α-β, β-α, β-β); `v2sigma2` (αα-αα, αα-αβ, αα-ββ, αβ-αβ,
αβ-ββ, ββ-ββ); `v2sigmatau` (αα-α, αα-β, αβ-α, αβ-β, ββ-α, ββ-β); `v2tau2` (αα, αβ, ββ).
Restricted: one entry each, derivatives with respect to n, σ and τ. The orderings were
checked against Libxc's outputs (section 9 uses exactly this mapping). Libxc.jl returns no
Laplacian fields for this functional.

## 4. Equations

(E1) Exchange energy, [M06] Eq. (6):

    E_x = Σ_σ ∫ dr [ F^PBE_Xσ(n_σ, ∇n_σ) f(w_σ) + ε^LSDA_Xσ h_X(x_σ, z_σ) ]

For M06-2X, h_X ≡ 0 ([M06] text after Eq. (11): "The functional form of the exchange
functional in M06-2X is the special case in which h_X(x_σ, z_σ) = 0"; Table 2 lists no d_i
for M06-2X). So

    e = Σ_σ e_σ,    e_σ = e^PBE_σ(n_σ, σ_σσ) · f(w_σ)

The spin channels are independent; e does not depend on σ_αβ (vsigma_αβ and every second
derivative involving σ_αβ are zero).

(E2) PBE channel term. [M06] calls F^PBE_Xσ(ρ_σ, ∇ρ_σ) "the exchange energy density of the PBE
exchange model" for spin σ. It is the channel term of the spin-scaled PBE exchange,
`gga/gga_x_pbe.md` (E2) and (E4):

    e^PBE_σ = −(3/4)(6/π)^{1/3} n_σ^{4/3} F_x(s_σ),    F_x(s) = 1 + κ μ s² / (κ + μ s²)

with κ, μ of section 5 and s_σ² of section 3 (formed from σ_σσ directly; no square root).
The interpretation (the PBE channel term, PBE's κ and μ) is checked against Libxc outputs
(section 9). −(3/4)(6/π)^{1/3} n_σ^{4/3} equals [M06] Eq. (7),
ε^LSDA_Xσ = −(3/2)(3/(4π))^{1/3} ρ_σ^{4/3}.

(E3) Kinetic-energy-density enhancement factor, [M06] Eq. (8), with m = 11 (Table 2 lists
a₀ … a₁₁):

    f(w) = Σ_{i=0}^{11} a_i w^i

(E4) The variable w_σ, [M06] Eqs. (9)–(11):

    w_σ = (t_σ − 1)/(t_σ + 1),    t_σ = τ^LSDA_σ / τ_σ

**Form to use:** w_σ = (τ^LSDA_σ − τ_σ) / (τ^LSDA_σ + τ_σ). It is the same function, has no
division by τ_σ, and is finite and smooth at τ_σ = 0 (w = 1), where t_σ is infinite. w_σ ∈
[−1, 1] for τ_σ ≥ 0; w → −1 as τ_σ/τ^LSDA_σ → ∞; w = 0 at the uniform gas. Its derivatives,
∂w/∂τ_σ = −2 τ^LSDA_σ/(τ^LSDA_σ + τ_σ)² and ∂w/∂n_σ = (5/3)(2 τ_σ τ^LSDA_σ / n_σ)/(τ^LSDA_σ
+ τ_σ)², come from this form without cancellation.

(E5) Spin-restricted input: n_σ = n/2, σ_σσ = σ/4, τ_σ = τ/2, so e(n, σ, τ) = 2 e_σ(n/2,
σ/4, τ/2). Checked against Libxc outputs (section 9: the restricted grid uses this mapping).

(E6) Hybrid mixing. [M06] Eq. (19) prints

    E_xc^hyb = (X/100) E_x^HF + (1 − X/100) E_x^DFT + E_c^DFT

but the parameters of Table 2 already include the factor (1 − X/100): the uniform-gas
constraint [M06] Eq. (20) is a₀ + d₀ + X/100 = 1, and for M06-2X, where "we eliminated the
parameters d0-5", it reduces to a₀ + X/100 = 1 ([M06] Eq. (24) and the sentence before it),
with a₀ = 0.46, X = 54. So the functional is

    E_xc^M06-2X = 0.54 E_x^HF + E_x[(E1)] + E_c[`mgga/mgga_c_m06_2x.md`]

with E_x of (E1) used as it stands, without a further factor 0.46 (section 8). Checked against
Libxc outputs: at the uniform-gas point zk = 0.46 × zk(`lda_x`) to 1 ulp (section 3), which is
(E1) at w = 0, s = 0 with no further factor; applying (1 − 0.54) once more would give 0.2116.
Libxc's API reports `_csi_HF` = 1.0 ("overall scaling for DFT part", section 9).

The exact-exchange term 0.54 E_x^HF is not part of e or of any output of section 3. A caller
adds 0.54 times the exact exchange energy of the occupied orbitals (and, self-consistently,
0.54 times the nonlocal exchange operator) itself, reading the fraction from the functional.
There is no range separation: the exact exchange is the full Coulomb exchange.

## 5. Constants

| constant | value | source | status |
|---|---|---|---|
| a₀ | 0.46 (Table 2: 4.600000E-01) | [M06] Table 2; Libxc API `_a0` | paper |
| a₁ | −0.2206052 | [M06] Table 2; Libxc `_a1` | paper |
| a₂ | −0.09431788 | [M06] Table 2; Libxc `_a2` | paper |
| a₃ | 2.164494 | [M06] Table 2; Libxc `_a3` | paper |
| a₄ | −2.556466 | [M06] Table 2; Libxc `_a4` | paper |
| a₅ | −14.22133 | [M06] Table 2; Libxc `_a5` | paper |
| a₆ | 15.55044 | [M06] Table 2; Libxc `_a6` | paper |
| a₇ | 35.98078 | [M06] Table 2; Libxc `_a7` | paper |
| a₈ | −27.22754 | [M06] Table 2; Libxc `_a8` | paper |
| a₉ | −39.24093 | [M06] Table 2; Libxc `_a9` | paper |
| a₁₀ | 15.22808 | [M06] Table 2; Libxc `_a10` | paper |
| a₁₁ | 15.22227 | [M06] Table 2; Libxc `_a11` | paper |
| X (exact-exchange fraction) | 0.54 (Table 2: X = 54, a percentage) | [M06] Table 2 and abstract ("double the amount of nonlocal exchange (2X)"); Libxc `_cx` = 0.54, `exx_coefficient` = 0.54 | paper |
| d₀ … d₅ of h_X | all 0 (h_X ≡ 0) | [M06] text after Eq. (11); Sec. 4.4, Eq. (24) and the sentence before it | paper |
| κ | 0.804 | [PBE], as in `gga/gga_x_pbe.md` | paper ([PBE]); its use here checked against Libxc |
| μ | 0.2195149727645171 | as in `gga/gga_x_pbe.md` | checked against Libxc |
| (3/10)(6π²)^{2/3} | 4.557799872345597… | [M06] Eq. (11) | paper |
| (3/4)(6/π)^{1/3} | 0.9305257363491000… | [M06] Eq. (7) (with the sign of section 8) | paper |

Table 2's a_i are printed to 7 significant digits; Libxc's API reports exactly those decimals.
[M06] does not print κ and μ; it cites PBE ([M06] Ref. 87). With μ = 0.2195149727645171 and
κ = 0.804 the equations reproduce Libxc to ≤ 2.2e-14 in zk (section 9); `gga/gga_x_pbe.md`
measured that PBE's rounded μ = 0.21951 would change zk by 2.6e-6 there. The α_x = 0.00186726
of the VSXC-type term h_X is irrelevant here because h_X ≡ 0.

UEG check: f(0) = a₀ = 0.46 and a₀ + X = 1 ([M06] Eq. (24)). Σ_i a_i = f(1) = 1.04487492,
f(−1) = 1.67551732, Σ_i |a_i| = 168.16725308.

## 6. Building blocks

- `gga/gga_x_pbe.md`: F_x(s), κ, μ and the spin-scaled channel term (E2).
- `lda/lda_x.md`: the channel prefactor −(3/4)(6/π)^{1/3} n_σ^{4/3} and the per-channel
  threshold rule.
- `mgga/mgga_c_m06_2x.md`: the correlation partner (not a building block of this functional,
  but M06-2X needs both).

Facts the implementation has to carry:

1. **Exact-exchange fraction.** X = 0.54 is a parameter of the functional, in its number
   type, and is reported to the caller (Libxc's `exx_coefficient`). It does not enter e.
2. **a_i and X are independent parameters.** The uniform-gas constraint a₀ + X = 1 is a
   property of the published values, not a rule tying them: in Libxc, setting `_cx` to 0.3
   through the public `xc_func_set_ext_params` changes `exx_coefficient` to 0.3 and leaves zk
   and vtau unchanged at n = 0.3, σ = 0.02, τ = 0.5 (zk = −0.2390131260549351); setting
   `_csi_HF` to 0.5 halves zk and vtau exactly (probe "hyb"). PureXC has no `_csi_HF`
   parameter (it is 1 for this functional); a caller wanting a scaled DFT part multiplies.
3. **Kind.** Exchange only; the correlation is a separate functional.

## 7. Domain, thresholds and limits

Domain: n_α, n_β ≥ 0, σ_αα, σ_ββ ≥ 0, τ_α, τ_β ≥ 0 (restricted: n, σ, τ ≥ 0). A negative or
non-finite input is a caller error (design: throws), as is σ_αβ² > σ_αα σ_ββ beyond a
rounding bound. τ_σ < τ^W_σ = σ_σσ/(8 n_σ) is not a caller error (it occurs on numerical
grids) and is handled by rule 4.

### PureXC rule

Parameters, defaults as Libxc 7.0.0 reports them for this functional: density threshold
n_thr = 1e-15; gradient threshold σ_thr = 1.0000000000000027e-20; kinetic threshold
τ_thr = 1e-20. The rule is that of `mgga/mgga_x_tpss.md`, section 7 (checked for this
functional against Libxc outputs, below):

1. If the total density n < n_thr (strict), the energy and every derivative are zero.
2. Each spin channel is separate: a channel with n_σ ≤ n_thr contributes zero to e and to
   every derivative. Restricted input is n_α = n_β = n/2, so its energy is zero for
   n ≤ 2 n_thr.
3. σ_σσ (restricted: σ) is raised to max(σ_σσ, σ_thr²) = max(σ_σσ, 1.0000000000000052e-40)
   — the square of the reported threshold — and τ_σ (restricted: τ) to max(τ_σ, τ_thr),
   not squared.
4. Then σ_σσ is lowered to min(σ_σσ, 8 n_σ τ_σ) with the values of rule 3 (restricted:
   min(σ, 8 n τ)). Libxc lowers σ; it does not raise τ.
5. Every derivative is the partial derivative of (E1)–(E5) at the values after rules 3 and
   4; a raised or lowered input is not treated as a function of the others.
6. The channel prefactor uses n_σ itself, never (1 ± ζ) n/2 (as `lda/lda_x.md`); Libxc's
   ζ threshold is not part of the rule (see "ζ threshold" under Libxc behavior for where
   Libxc differs).
7. Libxc's zk is e/n' with n' = max(n_α, n_thr) + max(n_β, n_thr), although a channel with
   n_σ ≤ n_thr contributes nothing to e (rule 2). PureXC's energy output is e · n / n', so
   that e/n equals Libxc's zk, as in `mgga/mgga_c_m06_2x.md` rule 7 and `lda/lda_c_pw.md`
   rule 2. The derivatives stay those of e (rule 5). Checked against Libxc outputs: at
   (n_α, n_β) = (1.2e-15, 3e-16), σ = 0, τ = (1e-25, 1e-26), Libxc's zk =
   −9.046428707021505e-6 equals e/(1.2e-15 + 1e-15) to 2.4e-15, while e/n is 0.32 relative
   off; vrho_α agrees with ∂e/∂n_α to 1.9e-13. At (0.01, 0), σ = (1e-3, 0, 0), τ = (0.05, 0),
   e/n' agrees to 4.3e-15 and e/n to 1.0e-13.

### Libxc behavior (information; checked against Libxc 7.0.0 outputs)

- Rules 1–2: restricted, σ = 0, τ = τ^LSDA: zk = 0 for n ∈ {0.999, 1.0, 1.001, 1.999, 2.0}
  × 1e-15 and zk = −1.5580534092755587e-5 at n = 2.001e-15. Polarized (n_α, n_β) = (0.01, 0),
  (0.01, 5e-16), (0.01, 1e-15) with σ = (1e-3, 0, 0), τ = (0.05, 0) give identical outputs
  (zk = −0.2451564291467865, vsigma_ββ = 0, vtau_β = 0, and vrho_β = 5.737111480895466e-17,
  rounding noise for an exact zero); at n_β = 1.0000001e-15 the β channel contributes
  (vrho_β = −2.0667904462550384e-5, vsigma_ββ = −5.570725711219093e17). Polarized
  (6e-16, 3e-16) gives zero (the total is below n_thr); (1.2e-15, 3e-16) gives
  zk = −9.046428707021505e-6 with vrho_β = −1.9e-21 (noise).
- Rule 3, σ: restricted n = 3e-15, τ = 0: σ ∈ {0, 1e-40} give identical outputs
  (zk = −1.77917386589529e-5) and σ = 3e-40 differs (−1.7802617620385075e-5). At n = 0.01
  the floor has no visible effect.
- Rule 3, τ: restricted n = 0.01, σ = 0: τ ∈ {0, 5e-21, 1e-20} give identical outputs
  (zk = −0.16625805507595134, vtau = 44.55052017205006); τ = 1.5e-20 changes vrho in the
  last digits. Restricted n = 3e-15, σ = 0: τ = 3e-20 differs from τ = 0.
- Rule 4: restricted n = 0.3, σ = 0.02 (τ^W = 0.008333…): at τ = ½ τ^W and 0.9 τ^W Libxc's
  outputs equal its outputs at (σ = 8nτ, τ) exactly (τ = ½ τ^W: zk = −0.3576131015280839,
  vsigma = −0.015176946174038562, vtau = 8.98516500590323) and differ from those at
  (σ, τ = τ^W) (zk = −0.2600464831653238).
- The thresholded model of rules 1–5 reproduces Libxc at the probe points n = 3e-15 with
  (σ, τ) ∈ {(0, 0), (1e-40, 1e-20), (3e-40, 0), (0, 3e-20)} to ≤ 4.2e-10 relative in every
  field; applying the floors per channel to σ/4 and τ/2 instead of to the restricted totals
  differs by up to 87% (probe "thr").
- **Nearly empty channel, above every threshold.** Libxc loses accuracy in the derivatives
  with respect to the minority channel. Libxc against (E1)–(E5) in BigFloat with rules 3–4
  applied, s_α = 0.3, s_β = 0.6, τ_σ = τ^W_σ + τ^LSDA_σ, σ_αβ = 0; relative differences in
  vrho_β, vsigma_ββ, vtau_β: (0.01, 1e-12) 1.9e-7, 8.5e-7, 8.5e-7; (1, 1e-12) 1.0e-5,
  4.5e-5, 4.5e-5; (1000, 1e-9) 1.0e-5, 4.5e-5, 4.5e-5; (0.01, 1e-14) 4.2e-6, 4.5e-5, 4.5e-5;
  (1, 1e-10) 2.5e-8, 1.1e-7, 1.1e-7; (100, 1e-6) 4.9e-10, 2.2e-9, 2.2e-9. zk and the α
  derivatives agree to about 1e-16. The error grows about as ε·n/(2 n_min) (ε the Float64
  machine epsilon), which fits a channel density formed from a rounded 1 − ζ; that mechanism
  was not checked against the source. Rule 6 (n_σ itself) is the accurate form. Where
  Libxc's error exceeds 1e-6, the Libxc test compares against (E1)–(E5) in BigFloat instead
  (the design's `C_B` rule), as in `mgga/mgga_c_m06_2x.md` section 7.
- **ζ threshold** (zeta_threshold ε_ζ = 2.220446049250313e-16), as in `mgga/mgga_x_m06_l.md`
  section 7. For n > 2 n_thr/ε_ζ ≈ 9.007 Libxc behaves as if it evaluated a minority channel
  with n_β ≤ ε_ζ n/2 at the density ε_ζ n/2 (inferred from the switch point; mechanism not
  checked in the source) and reports a vrho_β close to vrho_α instead of PureXC's exact 0 (rule 2).
  Measured with σ = (100, 0, 0), τ = (500, 0) (probe "zeta"): n_α = 1000, n_β ∈ {0, 1e-16,
  1e-15} gives vrho_β = −12.467372959617952 (vrho_α = −13.073719745425729); n_α = 20, the
  same n_β, gives −1.4500905360003176 (vrho_α = −1.1090592260410002). Just above
  ε_ζ n/2 = 1.11e-13, n_β = 1.12e-13 gives −3.626121919102777e-5 (n_α = 1000) and
  −3.385825843960835e-5 (n_α = 20), the channel's own derivative. At n_α = 5 (below 9.007)
  n_β = 0 gives −2.4e-16 (noise for 0). PureXC follows rules 2 and 6 and does not copy this;
  the Libxc test compares against the BigFloat evaluation under the PureXC rule at such
  points (fully polarized points with n > 9.007), not against Libxc.

### Limits

- τ_σ → 0 (after the floor): w_σ → 1, f → Σ a_i = 1.04487492; finite.
- τ_σ/τ^LSDA_σ → ∞: w_σ → −1, f → 1.67551732; finite.
- Uniform gas (s = 0, τ_σ = τ^LSDA_σ): e = 0.46 e_lda_x.
- s → ∞: F_x → 1 + κ, as in `gga/gga_x_pbe.md`.
- As a channel empties, its second derivatives diverge as in `gga/gga_x_pbe.md`
  (n_σ^{−2/3} and faster in σ and τ).
- Conditioning of f(w): (E3) evaluated by Horner's rule in Float64 over 20001 equally spaced
  w ∈ [−1, 1] is within 2.1e-14 relative of its BigFloat value (worst at w = 0.9241; probe
  "acc"), so no rearrangement of (E3) is needed for the 1e-6 floor.

## 8. Known misprints and ambiguities

- **The factor (1 − X/100) of [M06] Eq. (19).** Read literally, Eq. (19) would multiply the
  exchange of (E1) by 0.46, which contradicts the constraint Eq. (20) (a₀ + d₀ + X/100 = 1
  with a₀ = 0.46) and the uniform-gas limit. Resolved: the a_i of Table 2 already contain the
  factor; (E1) is used without it (E6). Checked against Libxc outputs (zk = 0.46 × lda_x at
  the uniform gas; `_csi_HF` = 1).
- **Eq. (20) typography.** [M06] Eq. (20) prints a stray parenthesis, "a0 + d0 + X/100) = 1";
  the intended form is a₀ + d₀ + X/100 = 1, which Eq. (24) reduces for M06-2X.
- **Sign of ε^LSDA.** [M06-L] Eq. (7) prints ε^LSDA_Xσ = (3/2)(3/(4π))^{1/3} ρ_σ^{4/3}
  without the minus sign; [M06] Eq. (7) has −3/2. The exchange energy density is negative;
  irrelevant here except as the prefactor of h_X, which is zero for M06-2X.
- **z_σ in [M06-L].** [M06-L] Eq. (3) prints z_σ = τ_σ/ρ_σ^{5/3} − C_F, without the factor 2
  of [M06] Eq. (3) (z_σ = 2τ_σ/ρ_σ^{5/3} − C_F). With the ½ of Eq. (2), only [M06]'s form is
  zero at the uniform gas. z_σ enters only h_X, which is zero here; it matters for the
  correlation (`mgga/mgga_c_m06_2x.md`, section 8).
- **What F^PBE_Xσ is.** [M06] describes it in words only ("the exchange energy density of the
  PBE exchange model"). Resolved as the channel term of spin-scaled PBE exchange (E2);
  checked against Libxc outputs (section 9).
- **[M06-E].** Not read; reported to concern Table 7 only.

## 9. Libxc oracle

- Identifier `hyb_mgga_x_m06_2x` (number 450), Libxc 7.0.0 (Libxc_jll 7.0.0+2) through
  Libxc.jl 0.3.27, `n_spin = 1` and `2`.
- Name "Minnesota M06-2X hybrid exchange functional", kind exchange, family hyb_mgga.
  Flags: vxc, exc, fxc, enforce_fhc, needs_tau, dim3 (no needs_laplacian). Supported
  derivatives [0, 1, 2].
- References reported by the API: [M06] (doi 10.1007/s00214-007-0310-x) only.
- External parameters reported by the API (default and current value equal), 14 in all:
  `_a0` … `_a11` = 0.46, −0.2206052, −0.09431788, 2.164494, −2.556466, −14.22133, 15.55044,
  35.98078, −27.22754, −39.24093, 15.22808, 15.22227 ("a0 parameter" … "a11 parameter");
  `_csi_HF` = 1.0 ("overall scaling for DFT part"); `_cx` = 0.54 ("fraction of exact
  exchange"). No d_i parameters.
- Hybrid parameters: exx_coefficient 0.54 (also `xc_hyb_exx_coef`); cam_alpha, cam_beta,
  cam_omega, nlc_b, nlc_C report nothing. `xc_num_aux_funcs` = 0.
- Thresholds reported by the API: density_threshold 1.0e-15, sigma_threshold
  1.0000000000000027e-20, tau_threshold 1.0e-20, zeta_threshold 2.220446049250313e-16.

Agreement of (E1)–(E5) with the constants of section 5, evaluated in 256-bit BigFloat (first
and second derivatives by ForwardDiff on BigFloat), with Libxc in Float64, orders 0–2, every
field, entries below 1e-10 of their field's largest entry skipped (probe "cmp"):

- Restricted, 475 points: n = 10^k, k = −6, −5.5, …, 3 (19 values) × s ∈ {0, 0.01, 0.3, 1, 3}
  (s the PBE reduced gradient of n) × τ = τ^W + a τ^unif, a ∈ {0.05, 0.5, 1, 2, 10}
  (τ^unif = (3/10)(3π²)^{2/3} n^{5/3}). Largest relative difference: 2.2e-14 zk, 4.9e-13
  vrho, 2.2e-14 vsigma, 6.6e-13 vtau, 2.5e-11 v2rho2, 1.9e-13 v2rhosigma, 2.2e-14 v2sigma2,
  1.2e-11 v2rhotau, 6.6e-13 v2sigmatau, 4.3e-11 v2tau2.
- Polarized, 324 points: n = 10^k, k = −5, …, 3 × ζ ∈ {0, 0.25, −0.6, 0.95} × s ∈ {0, 0.3, 2}
  (s_α = s, s_β = 2s, each the reduced gradient of 2n_σ) × a ∈ {0.1, 1, 5} (τ_α = τ^W_α +
  a τ^LSDA_α, τ_β = τ^W_β + 2a τ^LSDA_β), σ_αβ = ½ √(σ_αα σ_ββ). Largest relative
  difference: 9.5e-15 zk, 8.0e-13 vrho, 1.1e-14 vsigma, 9.1e-13 vtau, 1.2e-11 v2rho2,
  1.9e-13 v2rhosigma, 1.1e-14 v2sigma2, 1.7e-11 v2rhotau, 9.1e-13 v2sigmatau, 1.5e-10 v2tau2.
  This grid stops at ζ = 0.95 and does not cover ζ close to ±1; the nearly empty channel is
  covered by the measurements in section 7 ("Nearly empty channel, above every threshold").
- The largest differences are in second derivatives with respect to τ; every zk agrees to
  2.2e-14. Whether they are Libxc's rounding was not separated further (no BigFloat run of
  Libxc exists); they are four orders below the 1e-6 floor.

Reference values (Libxc 7.0.0, Float64; last column: largest relative difference of (E1)–(E5)
in BigFloat from the Libxc values of the row, over every output field of orders 0–2, entries
below 1e-10 of their field's largest entry skipped; probe "ref"):

| input | zk; vrho; vsigma; vtau | rel. diff |
|---|---|---|
| n = 1.0e-6, σ = 1.0e-14, τ = 1.0e-8 | −0.010213243699076962; −0.002848036908769921; −149496.20216687402; −0.4069833579329215 | 2.2e-12 |
| n = 0.01, σ = 0.001, τ = 0.05 | −0.2523737128684536; −0.08886272789383914; −0.32586925315436316; −0.01928845061074974 | 2.4e-12 |
| n = 1.0, σ = 0.5, τ = 3.0 | −0.3442402326654205; −0.3248192516628192; −0.00195428419435387; −0.02631240259305391 | 2.5e-15 |
| n = 100.0, σ = 1.0e4, τ = 1.0e4 | −1.652506979496377; −2.4166780563647903; −4.394037691713867e-6; 0.0012870429625244692 | 3.2e-15 |
| (n_α, n_β) = (0.3, 0.1), (σ_αα, σ_αβ, σ_ββ) = (0.02, 0.005, 0.01), (τ_α, τ_β) = (0.5, 0.2) | −0.2570742161361159; −0.2658188914129828, −0.2851985922586423; −0.007306922370679586, 0.0, −0.03281573595305375; −0.03519340665733918, 0.005255717230392686 | 3.4e-15 |
| (1.0, 0.001), (0.5, 1e-4, 1e-6), (1.5, 0.001) | −0.3307134785296624; −0.33983718973116445, −0.020535466315445363; −0.0011879441034657143, 0.0, −13.55731254047206; −0.039935933142598815, −0.04477179133005052 | 4.8e-11 |

The 2.2e-12 and 2.4e-12 of the first two rows are in v2tau2 and v2rhotau, and the 4.8e-11
of the last row is in v2rhotau (the nearly empty β channel); zk, vrho, vsigma and vtau agree
to 1.1e-12 or better in every row (probe "ref2").
