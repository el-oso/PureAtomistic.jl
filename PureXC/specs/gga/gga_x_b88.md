# gga_x_b88: Becke 1988 exchange

## 1. Identifier

- Libxc identifier `gga_x_b88`, number 106 (`XC_GGA_X_B88`, "Becke 88", in the public header
  `xc_funcs.h`).
- Family GGA, kind exchange.
- Spin cases: spin-restricted (inputs n, σ) and spin-polarized (inputs n_α, n_β, σ_αα,
  σ_αβ, σ_ββ).

## 2. References

- [B88] A. D. Becke, Phys. Rev. A 38, 3098 (1988), doi:10.1103/PhysRevA.38.3098. The reference
  Libxc lists for this functional. **Not read for this spec**: the APS full text needs a
  subscription and no free copy was found (a second search by the final reviewer found only
  the publisher's abstract page and bibliographic entries). Its equation numbers are therefore
  **not checked**, and every equation below is taken from [EB] and confirmed against Libxc's
  outputs.
- [EB] P. Elliott, K. Burke, "Non-empirical 'derivation' of B88 exchange functional",
  arXiv:0902.1491v2 (2009); read in that version. Its journal publication details were not checked. Read for this
  spec: Eq. (10) (the B88 gradient correction for a spin-unpolarized density), Eqs. (8)–(9)
  (the gradient-expansion form in the same variable x), and the statement in Sec. V.A that
  B88's parameter is 0.0053 in the total-density form and "for spin-polarized systems this
  becomes 0.0042, which is the value given in" [B88].
- [PBE] J. P. Perdew, K. Burke, M. Ernzerhof, Phys. Rev. Lett. 77, 3865 (1996),
  doi:10.1103/PhysRevLett.77.3865. Used for the exact spin-scaling relation (its Eq. (11)),
  as in `gga/gga_x_pbe.md`.

## 3. Variables and units

Hartree atomic units.

| symbol | meaning | unit |
|---|---|---|
| n_α, n_β, n | spin and total densities | bohr⁻³ |
| σ_αα = ∇n_α·∇n_α, σ_αβ = ∇n_α·∇n_β, σ_ββ = ∇n_β·∇n_β | contracted spin-density gradients (Libxc's inputs) | bohr⁻⁸ |
| σ = ∇n·∇n | restricted input | bohr⁻⁸ |
| x_σ = \|∇n_σ\| / n_σ^{4/3} = √σ_σσ / n_σ^{4/3} | reduced gradient of spin channel σ | — (bohr⁰ in atomic units) |
| x = \|∇n\| / n^{4/3} = √σ / n^{4/3} | reduced gradient of the total density ([EB] Eq. (10)) | — |
| s_σ = \|∇(2n_σ)\| / (2 k_F(2n_σ) · 2n_σ) | PBE reduced gradient of the density 2n_σ (`gga/gga_x_pbe.md`) | — |
| e | exchange energy per volume | hartree bohr⁻³ |

x_σ is not dimensionless outside atomic units (it carries bohr⁰ only because e = ħ = m = 1);
β below is a number in these units. Relation to the PBE variable: x_σ = 2 (6π²)^{1/3} s_σ
(= 7.795554179441508 s_σ), and with n_α = n_β = n/2, x_σ = 2^{1/3} x.

Outputs follow Libxc's layout, as in `gga/gga_x_pbe.md`: `zk` = e/n; `vrho` (α, β); `vsigma`
(αα, αβ, ββ); second derivatives `v2rho2`, `v2rhosigma`, `v2sigma2` in the orders listed
there. Restricted: one entry each, derivatives with respect to n and σ.

## 4. Equations

(E1) Spin-polarized energy, written per spin channel. [EB] does not write this form: it gives
only the total-density form, Eq. (10), and states in Sec. V.A that for spin-polarized systems
the parameter "becomes 0.0042, which is the value given in" [B88]. (E1) is (E3) carried to
separate channels by the spin scaling of (E4), and is checked against Libxc outputs (section 9).
It is understood to be [B88]'s own form, but [B88] was not read and its equation number is not
checked:

    E_x = Σ_σ ∫ d³r e_σ(n_σ, σ_σσ),
    e_σ(n_σ, σ_σσ) = −n_σ^{4/3} [ C_x + β x_σ² / (1 + γ β x_σ sinh⁻¹ x_σ) ],   γ = 6

where −C_x n_σ^{4/3} is the local spin-density exchange of channel σ (`lda/lda_x.md`, (E3):
(3/4)(6/π)^{1/3} = C_x) and sinh⁻¹ x = ln(x + √(x² + 1)). The second term is B88's gradient
correction, which [EB] Eq. (10) writes as −β ∫ n^{4/3} x² / (1 + 6β x sinh⁻¹(2^{1/3} x)) for
the total density (with β = 0.0053, see (E3)).

(E2) Equivalent enhancement-factor form per channel:

    e_σ = −C_x n_σ^{4/3} F(x_σ),   F(x) = 1 + (β/C_x) x² / (1 + γ β x sinh⁻¹ x)

F(0) = 1. Since x sinh⁻¹ x is even in x and ≥ 0, F is an even function of x and F ≥ 1.

(E3) Spin-restricted energy density: n_α = n_β = n/2 and σ_αα = σ_ββ = σ/4, so

    e(n, σ) = 2 e_σ(n/2, σ/4)
            = −C_x 2^{−1/3} n^{4/3} − 2^{1/3} β n^{4/3} x² / (1 + γ 2^{1/3} β x sinh⁻¹(2^{1/3} x)),
    x² = σ / n^{8/3}

The second line is [EB] Eq. (10) with its parameter β_EB = 2^{1/3} β = 0.005291668409558467
(which [EB] quotes as 0.0053) and C_x 2^{−1/3} = (3/4)(3/π)^{1/3} = 0.7385587663820224…
(`lda/lda_x.md`, (E2)).

(E4) Spin-polarized energy density:

    e(n_α, n_β, σ_αα, σ_αβ, σ_ββ) = e_α(n_α, σ_αα) + e_β(n_β, σ_ββ)

This is the exact spin scaling [PBE] Eq. (11), E_x[n_α, n_β] = (E_x[2n_α] + E_x[2n_β])/2,
applied pointwise to (E3): ½ e(2n_σ, 4σ_σσ) = e_σ(n_σ, σ_σσ). With n_α = n_β = n/2 and
σ_αα = σ_αβ = σ_ββ = σ/4, (E4) equals (E3). The energy does not depend on σ_αβ; Libxc reports
vsigma_αβ = 0 and zero for every second derivative involving σ_αβ (checked against Libxc
outputs, probe "σ_αβ independence" in section 7).

## 5. Constants

| constant | value | source | status |
|---|---|---|---|
| β | 0.0042 (hartree atomic units) | [B88] as quoted in [EB] Sec. V.A; Libxc API `_beta` = 0.0042 | paper (via [EB]); value checked against Libxc outputs |
| γ (the "6" of 6β) | 6 | [EB] Eq. (10); Libxc API `_gamma` = 6.0 ("gamma should be 6 to get the right asymptotics of Ex") | paper (via [EB]); role checked against Libxc outputs |
| C_x = (3/4)(6/π)^{1/3} = (3/2)(3/(4π))^{1/3} | 0.9305257363491000… | `lda/lda_x.md` (E3) | paper |
| β/C_x | 0.004513577471246115 | derived | — |
| small-s coefficient μ_B88 = (β/C_x) · 4 (6π²)^{2/3} | 0.27429310429690007 | derived from (E2) and x_σ = 2(6π²)^{1/3} s_σ | — |
| β_EB = 2^{1/3} β | 0.005291668409558467 | derived; [EB] quotes 0.0053 | paper |

β is used as the decimal 0.0042 exactly as Libxc reports it; no rounding question arises
(unlike μ of `gga/gga_x_pbe.md`). Libxc's description of `_beta` reads "beta/X_FACTOR_C is the
coefficient of the gradient expansion", consistent with β/C_x in (E2); what Libxc's
`X_FACTOR_C` is was not checked beyond this description.

Role of γ and β, checked against Libxc outputs (probe "ext-params"): setting the external
parameters through Libxc's public `xc_func_set_ext_params` to (β, γ) = (0.0042, 3) gives
zk = −0.29249851051751435 at n = 0.01, σ = 0.001, and (E3) with γ = 3 in BigFloat gives
−0.2924985105175144; (0.0053, 6) gives −0.25834090710368135 against −0.2583409071036814.
So γ multiplies β x_σ sinh⁻¹ x_σ in the denominator and β enters both numerator and
denominator, as in (E1).

## 6. Building blocks

- `lda/lda_x.md`: the local exchange −C_x n_σ^{4/3} per channel and the spin scaling (this
  functional with β = 0 is lda_x).
- `gga/gga_x_pbe.md`: the same thresholds rule, output layout and spin-scaling structure.

## 7. Domain, thresholds and limits

Domain: n_α, n_β ≥ 0, σ_αα, σ_ββ ≥ 0, σ ≥ 0. Negative density or σ, NaN or Inf is a caller
error (design: throws), as is σ_αβ² > σ_αα σ_ββ beyond a rounding bound.

### PureXC rule

Parameters: density threshold n_thr (default 1e-15) and gradient threshold σ_thr (default
1.0000000000000027e-20 in Float64), both as Libxc 7.0.0 reports them for this functional.
The rule is the one of `gga/gga_x_pbe.md`; its application to this functional was checked
against Libxc outputs (below):

1. If the total density n < n_thr, the energy and every derivative are zero.
2. Otherwise each spin channel is treated separately: a channel with n_σ ≤ n_thr contributes
   zero to e and every derivative. Restricted input is n_α = n_β = n/2, so its energy is zero
   for n ≤ 2 n_thr.
3. σ_σσ (restricted: σ) is raised to max(σ_σσ, σ_thr²) = max(σ_σσ, 1.0000000000000052e-40).
   The derivatives at a raised σ are those of (E1)–(E4) at the floor, not zero.

Rule 3 also keeps x_σ > 0, so the derivative of x_σ = √σ_σσ / n_σ^{4/3} with respect to σ_σσ
is finite. (The energy is a smooth function of x_σ², since x sinh⁻¹ x is a smooth even function
of x, so the limit σ → 0 of ∂e/∂σ is finite as well: ∂e_σ/∂σ_σσ → −β n_σ^{−4/3} per channel, and ∂e/∂σ → −(β/2)(n/2)^{−4/3}
restricted.)

### Libxc behavior (information; checked against Libxc 7.0.0 outputs, probe "thresholds")

- Rule 1 and 2, restricted, σ = 0: zk = vrho = vsigma = 0 for n ∈ {0.999, 1.0, 1.001, 1.999,
  2.0} × 1e-15, and zk = −9.317232615379565e-6, vsigma = −2.07385679641045e17 at
  n = 2.001e-15 ((E3) at σ = σ_thr² gives −9.317232615379567e-6 and −2.0738567964104502e17).
- Polarized, total density below n_thr: (n_α, n_β) = (0.6, 0.3) × 1e-15 gives zk = 0.
  n_α = n_β = 0.9995e-15 gives zk = 0; n_α = n_β = 1.0005e-15 gives zk = −9.347848579559011e-6.
- Polarized (n_α, n_β) = (0.01, 0), (0.01, 5e-16) and (0.01, 1e-15) with σ = (1e-3, 0, 0) give
  identical outputs (zk = −0.28710116970547345, vrho_β = 4.3e-17, vsigma_ββ = 0,
  v2rho2_ββ = 2.3e-14, v2sigma2_ββ,ββ = 0): the β channel contributes zero, as rule 2 states.
  It is not evaluated at n_thr: the derivative of (E1) at n_β = n_thr with σ_ββ at the floor is
  −1.235e-5, and Libxc gives vrho_β = −1.2351165353046838e-5 at (0.01, 1.0000001e-15), the
  first density above the threshold (probe `fable/spot`).
- Rule 3, restricted n = 3e-15: σ ∈ {0, 0.5, 1.0} × σ_thr² give identical outputs
  (zk = −1.0655928769043587e-5, vsigma = −1.2179075861981365e17); 1.5 σ_thr² and 2 σ_thr² give
  different values. (E3) at σ = σ_thr² gives zk = −1.0655928769043589e-5 and
  vsigma = −1.217907586198137e17; its limit at σ → 0 is −1.2230126506308186e17, so Libxc's
  vsigma is the derivative at the floor. Polarized (0.01, 3e-15), σ = (1e-3, 0, f σ_thr²):
  vsigma_ββ = −9.678162530047062e16 for f ∈ {0, 1}, −9.665574262133136e16 for f = 1.5.
- σ_αβ independence: at (n_α, n_β) = (0.3, 0.1), σ_αα = 0.02, σ_ββ = 0.01 and
  σ_αβ ∈ {−1e-3, 0, 3e-4}, every output at orders 0–2 is identical and vsigma_αβ and every
  second derivative involving σ_αβ are exactly 0. (Two entries of v2rhosigma that should be zero
  in exact arithmetic, α-ββ and β-αα, are 8.9e-17 and 1.5e-18: rounding.)
- Libxc additionally clamps σ_αβ (see `gga/gga_c_pbe.md`); exchange does not depend on σ_αβ,
  so this has no effect here.
- A weak channel next to a strong one: at (n_α, n_β) = (0.01, 1.5e-15), σ = (1e-3, 0, floor),
  Libxc's vrho_β = −1.418270189162409e-5 and vsigma_ββ = −2.4086419369273747e17, while (E4) in
  BigFloat gives −1.4181245491311438e-5 and −2.4076436915751546e17 (relative 9.2e-5 and
  4.1e-4). Measured over n_β ∈ {1.5e-15, …, 1.5e-9} and n_α ∈ {0.01, 1e-6}, the relative
  difference of vrho_β and vsigma_ββ stays below eps(Float64) · n / (2 n_β) and falls with it,
  as for a channel density recovered from n and ζ in Float64; the cause was not checked.
  zk is not affected beyond rounding. These points are excluded from agreement claims in the
  same way as the 1 ± ζ points of the oracle suite; PureXC evaluates (E4) per channel and need
  not reproduce this.
- Libxc's ζ threshold 2.220446049250313e-16 has no other measurable effect here; not part of
  the PureXC rule.
- v2sigma2 at very small reduced gradient (probe "v2sigma2 small x"). As σ_σσ → 0 the exact
  value is finite: ∂²e_σ/∂σ_σσ² → 2γβ² n_σ^{−4}, restricted ∂²e/∂σ² → 4γβ² n^{−4}. Libxc's
  v2sigma2 departs from (E1)–(E4) when x_σ is tiny, while zk, vrho, vsigma, v2rho2 and
  v2rhosigma at the same points agree to rounding (vsigma to 3e-16). Restricted, n = 1, ratio of
  Libxc's v2sigma2 to (E3): exactly 0.625000 for x_σ ≤ 7.1e-17; between 0.98 and 1.29,
  irregular, for x_σ from 1.3e-16 to 1.3e-15; 1.0017 at x_σ = 1.26e-14; 0.99972 at
  x_σ = 1.26e-13; 1.0000 (4 digits) at x_σ ≥ 1.26e-12. The ratio depends on x_σ only: n = 1e-3
  gives the same values at the same x_σ. With σ at the floor (restricted), the ratio is 0.6250 at
  n ∈ {1e-2, 1, 10, 100, 1e3}, 1.2859 at n = 1e-3 (x_σ = 1.3e-16), 0.9931 at n = 1e-4, and 1.0000
  (4 digits) at n = 1e-6 and 1e-8 (x_σ ≈ 1.3e-12 and 6e-10). The cause was not
  checked (the source is out of bounds for this spec); **not settled**. PureXC follows
  (E1)–(E4), whose value 4γβ² n^{−4} (restricted) at x → 0 is exact; such points are excluded
  from the v2sigma2 agreement claim, or compared with a tolerance that covers this difference.

### Limits

- x_σ → 0: e_σ → −C_x n_σ^{4/3} (lda_x) and F(x) = 1 + (β/C_x) x² + O(x⁴) — the
  x sinh⁻¹ x term is O(x²). In the PBE variable, F ≈ 1 + μ_B88 s² with μ_B88 = 0.2742931…
  (section 5).
- x_σ → ∞: x² / (1 + γβ x sinh⁻¹ x) ≈ x / (γβ ln(2x)), so F grows without bound like
  x / ln x. Measured Libxc restricted zk at n = 1e-3: −0.25938203101927 (s = 10),
  −10.749539038694508 (s = 1e3), −6226.429973203853 (s = 1e6). There is no Lieb–Oxford bound,
  unlike `gga/gga_x_pbe.md`. B88 is designed to recover the −n(r)/(2r) decay of the exchange
  energy density in atoms ([EB], text before Eq. (10)), and Libxc's description of `_gamma`
  says γ = 6 gives the right asymptotics; this was not derived here, and [B88]'s derivation
  was not read.
- As a channel empties, its second derivatives diverge like n_σ^{−2/3} (and faster in σ):
  measured Libxc v2rho2_ββ = −3.187693380961982e9, v2sigma2_ββ,ββ = 3.548941968438612e55 at
  (n_α, n_β) = (0.01, 1.5e-15), σ = (1e-3, 0, 0) raised to the floor.
- Implementation note (how PureXC evaluates (E1); the functional is unchanged): with
  G = C_x + βx_σ²/(1 + γβ x_σ sinh⁻¹x_σ), the bracket of (E1), and y = x_σ², the density
  derivative of n_σ^{4/3}·G is the sum of (4/3)n_σ^{1/3}·G and −(8/3)n_σ^{1/3}·y·dG/dy. At
  large x_σ, G grows as x_σ/(γ ln(2x_σ)) and the two terms cancel to relative order
  1/ln(2x_σ): the gradient term depends on n_σ only through ln x_σ. For the derivatives at
  x_σ² above 8 (in Float64 from order 2; at order 1 the cancellation stays far within the
  1e-6 floor), PureXC evaluates the same e_σ in the form
  e_σ = −[C_x n_σ^{4/3} + √σ_σσ·Φ(v)], v = ln x_σ = ln(σ_σσ)/2 − (4/3) ln n_σ,
  Φ(v) = β/(e^{−v} + γβ sinh⁻¹(e^v)) = βx_σ/(1 + γβ x_σ sinh⁻¹x_σ),
  so that n_σ enters the gradient term only through v. Elsewhere, and for the value alone, it
  evaluates (E1) as written.

## 8. Known misprints and ambiguities

- Two normalizations of β exist in the literature: 0.0042 for the per-spin-channel form (E1),
  which is [B88]'s value and Libxc's `_beta`, and 0.0053 ≈ 2^{1/3} · 0.0042 for the
  total-density form (E3) ([EB] Eq. (10) and Sec. V.A). PureXC uses β = 0.0042 in (E1); the
  restricted form follows from it, not from 0.0053 (which differs from 2^{1/3} · 0.0042 by
  0.16 %).
- The argument of sinh⁻¹ is x_σ in the per-channel form and 2^{1/3} x in the total-density form;
  writing sinh⁻¹ x with the total-density x is wrong. Resolved by (E3) and checked against Libxc
  outputs (section 9).
- [B88] was not read; its equation numbers and any misprints in it are not checked.

## 9. Libxc oracle

- Identifier `gga_x_b88` (number 106), Libxc 7.0.0 through Libxc.jl, `n_spin = 1` and `2`.
- Name "Becke 88", kind exchange, family gga. Flags: exc, vxc, fxc, enforce_fhc, dim3.
  Supported derivatives [0, 1, 2].
- External parameters reported by the API: `_beta` = 0.0042 ("beta/X_FACTOR_C is the
  coefficient of the gradient expansion"), `_gamma` = 6.0 ("gamma should be 6 to get the right
  asymptotics of Ex").
- Thresholds reported by the API: dens_threshold 1.0e-15, sigma_threshold
  1.0000000000000027e-20, zeta_threshold 2.220446049250313e-16, tau_threshold 1.0e-20 (unused).
- Not a hybrid: exx_coefficient, cam_alpha, cam_beta, cam_omega report nothing.

Agreement of (E1)–(E4), evaluated in 256-bit BigFloat with exact first derivatives, with Libxc
in Float64, orders 0 and 1 (probe "check"). Restricted: 24 points, n ∈ {1e-6, 1e-3, 0.05, 1,
30, 1e3} × s ∈ {0, 0.01, 0.3, 1, 3, 10}, s the PBE reduced gradient of the total density;
largest relative difference 4.8e-16 (zk), 1.6e-15 (vrho), 8.5e-16 (vsigma, points with σ > 0).
Polarized: 24 points, n ∈ {1e-5, 0.01, 1, 100} × ζ ∈ {0, 0.25, −0.6, 0.95} × s ∈ {0, 0.3, 3}
(every second combination; s_β = 2 s_α), σ_αβ = ½ √(σ_αα σ_ββ); largest relative difference
3.4e-16 (zk), 1.0e-15 (vrho, both channels), 5.6e-15 (vsigma_αα and vsigma_ββ, points with
σ > 0); vsigma_αβ = 0 exactly at every point.

Orders 0–2, independent check (probe "verify"): (E1)–(E4) and thresholds rules 1–3 in 512-bit
BigFloat, derivatives by BigFloat central finite differences of (E1)–(E4) at the floored inputs
(steps 1e-40 relative for first, 1e-25 for second derivatives), against Libxc 7.0.0 in Float64.
Grid: n log-spaced, 12 values from 1e-8 to 1e3. Restricted: s ∈ {0, 0.01, 0.1, 0.5, 1, 2, 5,
10}, 96 points. Polarized: ζ ∈ {0, ±0.5, ±0.95, ±(1 − 1e-6)}, each channel at PBE reduced
gradient s_σ ∈ {0, 0.1, 1, 10} (s_σ of 2n_σ, as in section 3), σ_αβ = ½ √(σ_αα σ_ββ), 336
points. Largest relative difference per output:

| output | restricted | polarized, \|ζ\| ≤ 0.95 | polarized, \|ζ\| = 1 − 1e-6 |
|---|---|---|---|
| zk | 3.7e-16 | 7.3e-16 | 7.6e-16 |
| vrho | 2.0e-15 | 8.1e-15 | 3.4e-10 |
| vsigma | 9.0e-16 | 5.7e-15 | 3.0e-10 |
| v2rho2 | 4.2e-13 | 9.5e-14 | 5.6e-9 |
| v2rhosigma | 3.4e-14 | 2.4e-14 | 1.1e-9 |
| v2sigma2, s > 0 | 1.3e-15 | 5.7e-15 | 3.0e-10 |
| v2sigma2, s = 0 (σ at the floor) | 0.375 | 0.375 | 0.375 |

The |ζ| = 1 − 1e-6 column is the weak-channel effect above (eps · n/(2n_β) = 2.2e-10 at first
order). The s = 0 row of v2sigma2 is the small-x behavior above; it is the only output outside
1e-6. Entries that are zero in (E4) (vsigma_αβ; v2rho2 αβ; v2rhosigma α-αβ, α-ββ, β-αα, β-αβ;
v2sigma2 entries involving σ_αβ or mixing αα and ββ) are at most 4.3e-15 of the row's largest
entry in Libxc, and vsigma_αβ and the v2sigma2 entries involving σ_αβ are exactly 0.

Reference values (Libxc 7.0.0, Float64; last column: largest relative difference of the
equations in BigFloat from the nonzero Libxc values in the row):

| input | zk; vrho; vsigma | rel. diff |
|---|---|---|
| n = 1.0e-6, σ = 1.0e-14 | −0.00999875432578693; −0.00867142715779765; −174759.19787193448 | 6.3e-16 |
| n = 0.01, σ = 0.001 | −0.25066521268790465; −0.18783230910270474; −0.5489549043043802 | 5.9e-16 |
| n = 1.0, σ = 0.5 | −0.7411577988590337; −0.981391780902793; −0.005113963181938868 | 2.7e-16 |
| n = 100.0, σ = 1.0e4 | −3.429224090603677; −4.569269699715791; −1.1359079084167443e-5 | 7.2e-16 |
| (n_α, n_β) = (0.3, 0.1), (σ_αα, σ_αβ, σ_ββ) = (0.02, 0.005, 0.01) | −0.5782957030708481; −0.8287682655970238, −0.5660847109232244; −0.020449191668006, 0.0, −0.07855502415234049 | 5.3e-16 |
| (1.0, 0.001), (0.5, 1e-4, 1e-6) | −0.9317865718697165; −1.2379936924624924, −0.11045603831346866; −0.00410611242449553, 0.0, −17.067320743124345 | 1.2e-13 |

The 1.2e-13 of the last row is in the weak β channel (n_β/n = 1e-3) and matches the bound
eps · n/(2n_β) of section 7; the same row of `gga/gga_x_pbe.md` shows the same 1.2e-13.
