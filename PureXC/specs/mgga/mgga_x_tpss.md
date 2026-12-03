# mgga_x_tpss: Tao–Perdew–Staroverov–Scuseria exchange

## 1. Identifier

- Libxc identifier `mgga_x_tpss`, number 202.
- Family meta-GGA, kind exchange. Uses the kinetic energy density τ; does not use the
  Laplacian of the density.
- Spin cases: spin-restricted (inputs n, σ, τ) and spin-polarized (inputs n_α, n_β, σ_αα,
  σ_αβ, σ_ββ, τ_α, τ_β).

## 2. References

- [TPSS] J. Tao, J. P. Perdew, V. N. Staroverov, G. E. Scuseria, Phys. Rev. Lett. 91, 146401
  (2003), doi:10.1103/PhysRevLett.91.146401. Read for this spec as the arXiv preprint
  cond-mat/0306203v1 (4 pages); equation numbers below are the preprint's; that they match the journal
  version is not checked.
- [TPSS-JCP] J. P. Perdew, J. Tao, V. N. Staroverov, G. E. Scuseria, J. Chem. Phys. 120, 6898
  (2004), doi:10.1063/1.1665298. Libxc's second reference. **Not read** (no open copy found);
  nothing in this spec depends on it.
- [PBE] J. P. Perdew, K. Burke, M. Ernzerhof, Phys. Rev. Lett. 77, 3865 (1996), through
  `gga/gga_x_pbe.md` (the large-p limit and κ).

## 3. Variables and units

Hartree atomic units (ħ = m = e² = 1, [TPSS] after Eq. (2)).

| symbol | meaning | unit |
|---|---|---|
| n_α, n_β, n = n_α + n_β | spin and total densities | bohr⁻³ |
| σ_αα = ∇n_α·∇n_α, σ_αβ = ∇n_α·∇n_β, σ_ββ = ∇n_β·∇n_β | contracted spin-density gradients | bohr⁻⁸ |
| σ = ∇n·∇n | restricted input | bohr⁻⁸ |
| τ_σ = Σ_i ½ \|∇ψ_iσ\|² | kinetic energy density of the occupied Kohn–Sham orbitals of spin σ, [TPSS] Eq. (2) | hartree bohr⁻³ |
| τ = τ_α + τ_β | total kinetic energy density; restricted input | hartree bohr⁻³ |
| τ^W = \|∇n\|²/(8n) = σ/(8n) | von Weizsäcker kinetic energy density, [TPSS] Eq. (3) and after Eq. (6) | hartree bohr⁻³ |
| τ^unif = (3/10)(3π²)^{2/3} n^{5/3} | uniform-gas kinetic energy density, [TPSS] after Eq. (11) | hartree bohr⁻³ |
| p = σ / (4 (3π²)^{2/3} n^{8/3}) = s² | squared reduced gradient, [TPSS] Eq. (5) | — |
| z = τ^W/τ | [TPSS] Eq. (6); 0 ≤ z ≤ 1 for a valid τ | — |
| α = (τ − τ^W)/τ^unif | [TPSS] Eq. (11); α ≥ 0 for a valid τ | — |
| ε_x^unif(n) = −(3/(4π))(3π² n)^{1/3} | uniform-gas exchange energy per electron (`lda/lda_x.md`) | hartree |
| e | exchange energy per volume | hartree bohr⁻³ |

**τ convention.** τ includes the factor ½ ([TPSS] Eq. (2)). Libxc's τ input uses the same
convention: with τ passed as defined here, the equations below reproduce Libxc 7.0.0 to
≤ 3.3e-16 in zk (section 9), whereas a τ without the ½ would change z and α by a factor 2.
Checked against Libxc (outputs). A caller holding Σ_i |∇ψ_i|² (no ½) must halve it. Libxc
calls the same quantity `tau`; in the restricted case it is the total τ_α + τ_β.

**Outputs** follow `gga/gga_x_pbe.md` with τ added. Libxc's meta-GGA outputs, in its order:
`zk`; `vrho` (α, β); `vsigma` (αα, αβ, ββ); `vtau` (α, β); `v2rho2` (αα, αβ, ββ);
`v2rhosigma` (α-αα, α-αβ, α-ββ, β-αα, β-αβ, β-ββ); `v2rhotau` (α-α, α-β, β-α, β-β);
`v2sigma2` (αα-αα, αα-αβ, αα-ββ, αβ-αβ, αβ-ββ, ββ-ββ); `v2sigmatau` (αα-α, αα-β, αβ-α, αβ-β,
ββ-α, ββ-β); `v2tau2` (αα, αβ, ββ). The orderings were checked against Libxc's outputs
(section 9 agreement uses exactly this mapping). Libxc also returns Laplacian fields; this
functional does not depend on the Laplacian and they are zero.

## 4. Equations

(E1) Unpolarized exchange energy, [TPSS] Eq. (4):

    E_x[n] = ∫ d³r n ε_x^unif(n) F_x(p, z),   so   e(n, σ, τ) = −(3/4)(3/π)^{1/3} n^{4/3} F_x

(E2) Enhancement factor, [TPSS] Eq. (7):

    F_x = 1 + κ − κ/(1 + x/κ)  =  1 + κ x/(κ + x)

The second form is algebraically equal and has no cancellation at small x; use it.

(E3) [TPSS] Eq. (10):

    q̃_b = (9/20)(α − 1) / [1 + b α (α − 1)]^{1/2} + 2p/3

(E4) [TPSS] Eq. (14):

    x = { [10/81 + c z²/(1 + z²)²] p + (146/2025) q̃_b²
          − (73/405) q̃_b [ ½ (3z/5)² + ½ p² ]^{1/2}
          + (1/κ)(10/81)² p² + 2√e (10/81)(3z/5)² + e μ p³ } / (1 + √e p)²

(E5) Spin-polarized case by the exact spin-scaling relation, [TPSS] text before Eq. (4),
E_x[n_α, n_β] = E_x[2n_α]/2 + E_x[2n_β]/2, applied pointwise. Scaling n → 2n_σ gives
σ → 4σ_σσ and τ → 2τ_σ:

    e = ½ [ e(2n_α, 4σ_αα, 2τ_α) + e(2n_β, 4σ_ββ, 2τ_β) ]

so each channel uses p_σ = σ_σσ / (4 (6π²)^{2/3} n_σ^{8/3}), z_σ = σ_σσ / (8 n_σ τ_σ) and
α_σ = (τ_σ − σ_σσ/(8n_σ)) / ((3/10)(6π²)^{2/3} n_σ^{5/3}). The energy does not depend on
σ_αβ, and no α–β cross derivative is nonzero (section 9 for Libxc's rounding noise there).

The restricted case is the polarized formula at (n/2, n/2, σ/4, σ/4, σ/4, τ/2, τ/2). This
identity is between the formulas before the rules of section 7: the restricted rules raise σ
to σ_thr² and τ to τ_thr, the polarized rules raise each σ_σσ to σ_thr² and each τ_σ to τ_thr,
so in the bands σ ∈ [σ_thr², 4σ_thr²) and τ ∈ [τ_thr, 2τ_thr) the two results differ. Libxc
behaves the same way (measured, zk, restricted against polarized): 6.8e-11 relative at
n = 1e-3, σ = 1e-30, τ = 1.5e-20 and equal at τ = 2.5e-20; 2.6e-13 at n = 3e-12, σ = 2e-40,
τ = 1e-10 and equal at σ = 5e-40. (The density rule 2 is the same in both cases.)

### Forms to use (accurate at the extremes)

Derivatives are taken by automatic differentiation of the formula as written, so the
following forms, each algebraically identical to (E3)–(E4), are required:

1. α = (τ − τ^W)/τ^unif, computed from τ and σ directly. The form α = (5p/3)(z⁻¹ − 1) of
   [TPSS] Eq. (11) is 0·∞ at σ = 0 (p = 0, z = 0) and loses digits as σ → 0.
2. The square root of (E4):

       [ ½ (3z/5)² + ½ p² ]^{1/2} = p · [ ½ (1 + (τ^unif/τ)²) ]^{1/2}

   which follows from (3/5) z/p = τ^unif/τ (both z and p are proportional to σ). The root of
   the right-hand side depends on n and τ only, so the term is p times a smooth function and
   its σ derivatives are exact. Written as the root of a sum of two squares that both vanish
   as σ → 0, the derivatives of the root cancel to nothing: Libxc 7.0.0's v2sigma2 shows
   exactly this loss (measured, restricted, n = 0.1, α = 0.5):

   | s | Libxc v2sigma2 | exact | rel. error |
   |---|---|---|---|
   | 0 (σ at its floor 1e-40) | −7.23e22 | −7.651333928229437 | 1.0 |
   | 1e-10 | −6726.1 | −7.651333928229437 | 1.0 |
   | 1e-8 | −7.4911 | −7.651333928229476 | 2.1e-2 |
   | 1e-6 | −7.651396357083124 | −7.651333928617563 | 8.2e-6 |
   | 1e-4 | −7.651337810321414 | −7.6513378094867175 | 1.1e-10 |
   | 1e-2 | −7.690093258348544 | −7.6900932583490516 | 6.6e-14 |

   The error falls like s⁻²·eps; v2sigmatau and the first derivatives are unaffected
   (≤ 5e-16 at the same points). The "exact" column is (E1)–(E4) with this form in 256-bit
   BigFloat.
3. F_x = 1 + κx/(κ + x) ((E2)).
4. Each channel of (E5) is built from its own inputs n_σ, σ_σσ, τ_σ directly, never from
   n(1 ± ζ)/2 or any other reconstruction through ζ. Rebuilding n_β as n(1 − ζ)/2 from a
   rounded ζ gives n_β a relative error of up to about eps·n/(2n_β), which the minority
   channel's derivatives inherit (section 7, Libxc behavior).

## 5. Constants

| constant | value | source | status |
|---|---|---|---|
| κ | 0.804 | [TPSS] after Eq. (7); Libxc API `_kappa` | paper |
| μ | 0.21951 | [TPSS] after Eq. (13); Libxc API `_mu` = 0.21951 | paper |
| c | 1.59096 | [TPSS] after Eq. (14); Libxc API `_c` | paper |
| e | 1.537 | [TPSS] after Eq. (14); Libxc API `_e` | paper |
| b | 0.40 | [TPSS] after Eq. (14); Libxc API `_b` = 0.4 | paper |
| 10/81, 146/2025, 73/405 | exact rationals | [TPSS] Eqs. (8), (14) | paper |
| (3/4)(3/π)^{1/3} | 0.7385587663820224… | [TPSS] after Eq. (4) | paper |

On μ: unlike `gga/gga_x_pbe.md` (μ = 0.2195149727645171), TPSS uses the value printed in
[TPSS], 0.21951, and so does Libxc (API default, and the equations with 0.21951 reproduce
Libxc to 3.3e-16 in zk). Measured: using PBE's μ = 0.2195149727645171 instead changes zk by
up to 2.6e-6 relative (restricted, n ∈ {1e-4, 1e-2, 1, 100}, s ∈ {0.3, 1, 3},
τ/τ^W ∈ {1.2, 3}). μ enters only the e μ p³ term; the coefficient of p in (E4) is 10/81.

The exponent 2 of z in c z²/(1 + z²)²: Libxc exposes it as parameters `_BLOC_a` = 2 and
`_BLOC_b` = 0, and replaces z² by z^{a + b z} (checked against Libxc outputs: with
(a, b) = (3, 0), (2, 1) and (3, 0.5) set through the API, the form z^{a + b z} reproduces Libxc
to ≤ 1.2e-16 at one point, n = 0.1, σ = 0.05, τ = 1.7 τ^W, while z² is off by 1–2%). The
defaults give [TPSS]'s z². They are other functionals' parameters (BLOC, revTPSS uses a = 3).
PureXC fixes the exponent at 2: `_BLOC_a` and `_BLOC_b` are not parameters of mgga_x_tpss,
and the term is c z²/(1 + z²)² as printed. (A general z^{a + bz} = exp((a + bz) ln z) would
need its own form at z = 0, the uniform-gas limit σ = 0; z² needs none.)

## 6. Building blocks

- `lda/lda_x.md`: ε_x^unif and the spin scaling (F_x ≡ 1 gives lda_x).
- `gga/gga_x_pbe.md`: same κ, same channel thresholds and the same spin-scaling layout.
  Its μ is **not** used (section 5).

## 7. Domain, thresholds and limits

Domain: n_α, n_β ≥ 0, σ_αα, σ_ββ ≥ 0, τ_α, τ_β ≥ 0 (restricted: n, σ, τ ≥ 0). A negative or
non-finite input is a caller error (design: throws). τ_σ < τ^W_σ is not a caller error: it
occurs on numerical grids and is handled by rule 4. Parameters: κ > 0, μ > 0, c ≥ 0,
0 ≤ b < 4, and

    (P1)  e ≥ (73/320)² = 0.052041015625
    (P2)  [max(0, 73/1296 − 100/(6561 κ))]² ≤ (40/81) e μ

a parameter set outside these ranges, or a non-finite parameter, is a caller error (throws).
b < 4 keeps the root argument of (E3) positive for every α: 1 + bα(α − 1) ≥ 1 − b/4 > 0
(minimum at α = ½; 0.9 with the default b = 0.4). κ > 0 makes (E2) finite for x ≥ 0, and
(P1)–(P2) with c ≥ 0 make x ≥ 0 for every input (proof below, "Limits"). The defaults satisfy
them with wide margins (e = 1.537; (P2): 0.0013965 ≤ 0.16661), and so do other published
parameter sets of this form that were checked (revTPSS: κ = 0.804, μ = 0.14, e = 2.1677:
0.0013965 ≤ 0.14986). Without (P1)–(P2) the pole of (E2) is reachable: with e = 0 and the
other defaults, x = −κ at p = 16.7197183585 along α = 1 (z = 5p/(5p + 3)), measured in 256-bit
BigFloat; with e = 1e-3, x = −8.2 at p = 63, z = 1e-8.

### PureXC rule

Parameters, defaults as Libxc 7.0.0 reports them for this functional: density threshold
n_thr = 1e-15; gradient threshold σ_thr = 1.0000000000000027e-20; kinetic threshold
τ_thr = 1e-20. Applied as follows, in this order (checked against Libxc outputs, below):

1. If the total density n < n_thr (strict), the energy and every derivative are zero.
2. Each spin channel is separate: a channel with n_σ ≤ n_thr contributes zero to e and to
   every derivative. Restricted input is n_α = n_β = n/2, so its energy is zero for
   n ≤ 2 n_thr.
3. σ_σσ (restricted: σ) is raised to max(σ_σσ, σ_thr²) — the **square** of the reported
   threshold, 1.0000000000000052e-40 — and τ_σ (restricted: τ) is raised to
   max(τ_σ, τ_thr) — **not** squared.
4. Then σ_σσ is lowered to min(σ_σσ, 8 n_σ τ_σ) with the values of rule 3 (restricted:
   min(σ, 8 n τ)). This enforces z ≤ 1 (α ≥ 0), the positivity of the Fermi-hole curvature.
   At such a point the exact α is 0; with form 1 of section 4 it is 0 up to rounding.
5. Every derivative is the partial derivative of the formula at the values after rules 3
   and 4. A raised or lowered input is not treated as a function of the others: the
   reported ∂e/∂σ at a lowered σ is the derivative at 8nτ, not zero, and ∂e/∂τ there does
   not include a contribution through the clamp.
6. The ζ threshold ε_ζ (section 9) is not used by this functional: ζ does not appear in
   (E5), and each channel is evaluated from n_σ, σ_σσ, τ_σ (section 4, form 4).

Float32. The thresholds are converted under the design's rule (PureXC's `default_thresholds`):
n_thr = 1.0f-15 (normal), σ_thr = 1.0f-20 with the σ floor max(σ_thr², floatmin(Float32)) =
floatmin(Float32) = 1.1754944f-38 (σ_thr² = 1e-40 is subnormal in Float32), and τ_thr =
1.0f-20 (9.99999968e-21, normal), not squared. The cap of rule 4 never undoes the σ floor:
8 n_σ τ_σ ≥ 8 n_thr τ_thr ≈ 8.0e-35 > floatmin(Float32). The formula has no exponential.
Output range, measured in 1024-bit BigFloat (restricted, σ-entries at the Float32 floors;
survey n ∈ {1e-15, 1e-14, 1e-12, 1e-10, 1e-6, 1, 1e4}, s ∈ {0 (σ at the floor), 1e-3, 0.1, 1,
3}, α ∈ {0, 0.5, 1.5, 10}, τ raised to τ_thr):
- Orders 0 and 1 stay inside Float32's range: largest |first derivative| 6.6e18 (vsigma at
  n = 1e4 with σ and τ at their floors).
- Order 2 exceeds floatmax(Float32) = 3.4e38 in exact arithmetic in two regions.
  (a) Low density: |v2sigma2| scales like n^{−4} at fixed s and α; over n ∈ {1, 3} × {1e-12, 1e-11, 1e-10} and 1e-9,
  s ∈ {1e-3, 0.1, 1, 3}, the α above and τ ≥ 10 τ_thr, its largest value is 2.32e39 at n = 1e-10 and 2.86e37 at n = 3e-10
  (above floatmax at n ≤ 1e-10 on that grid).
  (b) τ at or near its floor with σ small: through z = σ/(8nτ), |v2sigma2| ≈
  2.4e-3 n^{−2/3} τ^{−2} (σ at the floor): 2.42e41 at n = 1e-6 and 5.22e38 at n = 1e-2 with
  τ = τ_thr; some order-2 entry exceeds floatmax(Float32) for τ < 2.67e-19 at n = 1e-6 and
  τ < 1.24e-20 at n = 1e-2 (bisected), and none at n = 1 with τ = τ_thr. At τ = τ_thr and σ
  at the floor v2sigmatau grows with n and reaches 6.6e38 at n = 1e4.
  At such points the exact value is beyond Float32's range, so a Float32 result is ±Inf
  whether it is evaluated in Float32 or in Float64 and rounded once; tests treat them as values
  whose exact result exceeds floatmax(Float32), as the design does. Whether a Float32
  evaluation overflows in an intermediate where every exact output is in range is **not
  checked**; the implementer measures it and sets `_float32_max_order` from that.

### Libxc behavior (information; checked against Libxc 7.0.0 outputs)

- Rules 1–2: restricted zk = 0 for n ∈ {0.999, 1.0, 1.5, 1.999, 2.0} × 1e-15 and nonzero
  (−9.632083348323433e-6) at n = 2.001e-15. Polarized (n_α, n_β) = (0.01, 0), (0.01, 0.5e-15)
  and (0.01, 1e-15) with σ = (1e-3, 0, 0), τ = (0.05, 0) give identical outputs
  (zk = −0.26424329883707526, vsigma_ββ = 0, vtau_β = 0); at n_β = 1.0000001e-15 the β
  channel contributes (vsigma_ββ = −1.022829433126176e16).
- Rule 3: restricted n = 3e-12, τ = 1e-10, σ ∈ {0, 0.5, 1.0} × σ_thr² give identical outputs
  (zk = −0.00011023769619322469); 1.5 σ_thr² differs. Restricted n = 1e-3, σ = 1e-30,
  τ ∈ {0, 0.5e-20, 1e-20} give identical outputs (zk = −0.07491494070785416,
  vtau = 3.0646461202345127e6) and 1.5e-20 differs: the τ floor is 1e-20 itself.
- Rule 4: restricted n = 0.1, σ = 1e-3, τ = ½ τ^W: the outputs equal those at
  (σ = 8nτ, τ) exactly (zk = −0.38841125012977806, vsigma = −12.004725165571973,
  vtau = 9.596941188373407) and differ from those at (σ, τ = τ^W)
  (zk = −0.3884521654626747): Libxc lowers σ, it does not raise τ. Polarized (0.1, 0.05),
  σ = (1e-3, 0, 1e-3), τ_α = ½ τ^W_α: identical to σ_αα → 8 n_α τ_α, per channel.
- The order of rules 3–4 (floors first, then the clamp with the raised n_σ and τ_σ) was read
  in Libxc's source (checked against Libxc); the outputs above are consistent with it.
- Rounding noise in cross-spin entries: at points where a channel is near its floors Libxc
  reports small nonzero values for derivatives that are exactly zero, e.g. at
  (n_α, n_β) = (6.25e-7, 3.75e-7) with tiny σ: v2rho2_αβ = −3.7e-13 and
  v2rhosigma_α-ββ = −1.76 beside diagonal entries of 1e13. PureXC returns exact zeros there.
- The design's note "τ is raised to the von Weizsäcker bound" does not describe Libxc for
  this functional: σ is lowered instead (rule 4).
- Near full polarization Libxc's minority-channel derivatives lose accuracy. Measured
  against (E5) with section 4's forms in 256-bit BigFloat, first derivatives by automatic
  differentiation: polarized n_α = 0.01, σ_αα = 1e-3, τ_α = 0.05, σ_αβ = 0,
  σ_ββ = σ_αα (n_β/n_α)^{8/3}, τ_β = 2τ^W_β. Relative error of Libxc's
  (vrho_β, vsigma_ββ, vtau_β):

  | n_β | vrho_β | vsigma_ββ | vtau_β | eps·n/(2n_β) |
  |---|---|---|---|---|
  | 1.0000001e-15 | 2.5e-4 | 1.1e-3 | 1.1e-3 | 1.1e-3 |
  | 1e-14 | 1.0e-5 | 4.5e-5 | 4.5e-5 | 1.1e-4 |
  | 1e-12 | 1.6e-7 | 8.5e-7 | 8.5e-7 | 1.1e-6 |
  | 1e-10 | 1.8e-9 | 9.6e-9 | 9.6e-9 | 1.1e-8 |
  | 1e-8 | 1.4e-12 | 7.5e-12 | 7.5e-12 | 1.1e-10 |
  | 1e-6 | 2.3e-13 | 1.3e-12 | 1.3e-12 | 1.1e-12 |

  zk and the α entries agree to about 1e-16. The error is of order eps·n/(2n_β) (at most
  1.2 times it on this table) and tracks, within a factor of about 6, the relative error of
  n(1 − ζ)/2 against n_β in Float64 (−8.0e-4 at n_β = 1.0000001e-15, 8.9e-5 at 1e-14,
  6.4e-7 at 1e-12, −1.6e-9 at 1e-10, −5.6e-12 at 1e-8), which is the error of rebuilding
  the channel density from a rounded ζ; the place in Libxc's code where this happens was
  not read. At n_β = 1.0000001e-15 Libxc's vsigma_ββ is
  −1.022829433126176e16 (rules 1–2 above); the formula gives −1.0239206201945808e16. At
  larger total density the loss grows with n: n_α = 100, σ_αα = 1e4, τ_α = 200, same β
  construction, gives relative errors in (vrho_β, vsigma_ββ, vtau_β) of (4.7e5, 8.8, 8.8)
  at n_β = 2e-15 (2n_β/n = 4e-17, below ε_ζ), (2.7e5, 0.15, 0.15) at n_β = 1e-14 and
  (2.9e-3, 1.6e-2, 1.6e-2) at n_β = 1e-12. Whether Libxc's ε_ζ replacement acts at the points
  with 2n_β/n < ε_ζ was not separated from the rounding of ζ. PureXC follows the formula
  (section 4, form 4; rule 6). Oracle comparisons with n_β/n below about 1e-6 must be made
  against the BigFloat evaluation, with Libxc's error recorded.

### Limits

- Uniform gas (σ = 0, τ = τ^unif, so p = 0, z = 0, α = 1, q̃_b = 0): x = 0, F_x = 1, e equals
  lda_x.
- Slowly varying density: F_x recovers the fourth-order gradient expansion [TPSS] Eq. (8) with
  D = 0.
- One- or two-electron density (z = 1, α = 0): F_x is a function of s alone, with
  dF_x/ds = 0 at s = 0.376 ([TPSS] Eq. (12)) by the choice of c and e.
- p → ∞: F_x → 1 + κ − κ²/(μp) ([TPSS] Eq. (13)).
- σ → 0 at fixed τ: e is analytic in σ (with form 2 of section 4); ∂e/∂σ is finite at σ = 0.
- As a channel empties its second derivatives diverge, as in `gga/gga_x_pbe.md`.
- x ≥ 0 under (P1)–(P2), so κx/(κ + x) never reaches its pole at x = −κ and 1 ≤ F_x < 1 + κ.
  Proof: the denominator (1 + √e p)² is positive, so the sign of x is that of the numerator N
  of (E4). With R = [½(3z/5)² + ½p²]^{1/2}, the two terms in q̃_b satisfy, for every real q̃_b,
  (146/2025) q̃_b² − (73/405) q̃_b R ≥ −(73/648) R² = −(73/1296) p² − (657/32400) z² (the
  minimum of the quadratic in q̃_b, at q̃_b = 1.25 R). With c ≥ 0 the first term of N is at
  least (10/81) p, so
  N ≥ (10/81) p + (100/(6561 κ) − 73/1296) p² + e μ p³ + ((4/45)√e − 657/32400) z².
  The z² coefficient is non-negative by (P1) ((4/45)·(73/320) = 657/32400), and the cubic in
  p is non-negative for p ≥ 0 by (P2) (if 100/(6561κ) < 73/1296, (10/81) − δp + eμp² ≥ 0 for
  all p iff δ² ≤ (40/81) e μ, δ = 73/1296 − 100/(6561κ)). The bound uses neither b nor the
  relation of q̃_b to p and z, so (P1)–(P2) are sufficient, not necessary (e = 0.5·(73/320)²
  with the other defaults gives min x > 0 on the grid below). Checked in 256-bit BigFloat on a
  401 × 401 grid of p log-spaced over [1e-12, 1e8] and z over [1e-8, 1] (α = (5p/3)(z⁻¹ − 1),
  [TPSS] Eq. (11)), at 60 parameter sets satisfying (P1)–(P2): 20 on the boundary of both
  (equality in (P1), and in (P2) where its left side is positive; c = 0; κ ∈ {1e-3, 0.1, 0.804, 10, 1e3}, b ∈ {0, 0.4, 2, 3.99})
  and 40 random sets inside: no negative x; smallest x = 2.6e-7 (the defaults give 2.66e-7, at p = 6.3e-9,
  z = 1.05e-8; x → 0 as p, z → 0).

## 8. Known misprints and ambiguities

- [TPSS] Eq. (14) prints the square root's argument as ½(3z/5)² + ½p²; the preprint's
  typesetting is clear. No misprint found; the equation reproduces Libxc to 3.3e-16.
- The sum in (E4) is divided by (1 + √e p)² as a whole (all six terms), as printed and as
  Libxc's outputs require.
- Eq. (11) gives α in terms of z; section 4 uses the defining form (τ − τ^W)/τ^unif, which is
  the same quantity.

## 9. Libxc oracle

- Identifier `mgga_x_tpss` (number 202), Libxc 7.0.0 (Libxc_jll 7.0.0+2, Libxc.jl 0.3.27),
  `n_spin = 1` and `2`. Inputs `rho`, `sigma`, `tau`; `lapl` is required by the wrapper and
  ignored.
- Flags: exc, vxc, fxc, enforce_fhc, needs_tau, dim3 (no needs_laplacian). Supported
  derivatives [0, 1, 2].
- External parameters reported by the API: `_b` = 0.4, `_c` = 1.59096, `_e` = 1.537,
  `_kappa` = 0.804 ("Asymptotic value of the enhancement function"), `_mu` = 0.21951
  ("Coefficient of the 2nd order expansion"), `_BLOC_a` = 2.0, `_BLOC_b` = 0.0.
- Thresholds reported by the API: dens_threshold 1.0e-15, sigma_threshold
  1.0000000000000027e-20, tau_threshold 1.0e-20, zeta_threshold 2.220446049250313e-16.

Agreement of (E1)–(E5) with the forms of section 4, evaluated in 256-bit BigFloat with
derivatives by automatic differentiation, with Libxc in Float64, at the values after rules
3–4 (orders 0–2; n log-spaced over [1e-6, 1e3], 10 points; s ∈ {0.01, 0.3, 1, 3, 10};
τ = τ^W + α τ^unif with α ∈ {0.01, 0.5, 1, 3}; polarized ζ ∈ {0.25, −0.6, 0.95},
σ_αβ = ½√(σ_αα σ_ββ), each channel built the same way at density 2n_σ): largest relative
difference, restricted: 3.2e-16 (zk), 6.4e-16 (vrho), 1.4e-15 (vsigma), 2.3e-12 (vtau),
1.3e-14 (v2rho2), 9.1e-14 (v2rhosigma), 1.2e-13 (v2rhotau), 8.6e-13 (v2sigma2), 1.4e-13
(v2sigmatau), 1.5e-13 (v2tau2); polarized: 5.2e-16, 1.8e-15, 6.6e-15, 3.4e-12, 1.5e-14,
2.2e-13, 2.7e-13, 1.6e-12, 3.1e-13, 3.3e-13. The vtau maxima are at α = 1, where q̃_b = 0
and vtau is near zero. With s = 0 added, every entry stays within these bounds except
v2sigma2 (Libxc wrong, section 4 form 2) and vtau at α = 1, s = 0, where vtau is exactly
zero up to rounding (absolute values ≤ 1e-16 against a scale of 1e-2). Excluded from the
grid: τ = τ^W exactly (α = 0) is legal and agrees, but see `mgga/mgga_c_tpss.md` section 7
for why the shared oracle grid starts above τ^W. The grid stops at |ζ| = 0.95; nearer full
polarization Libxc's minority-channel derivatives lose accuracy (section 7, Libxc behavior)
and the comparison there is against BigFloat only.

Low densities, n ∈ [1e-10, 1e-6] (9 points log-spaced; the design grid starts at 1e-10),
s ∈ {1e-3, 0.01, 0.3, 1, 3, 10}, the same α and ζ sets, orders 0–1 only (order 2 not checked
in this band), with the floors of rules 3–4 applied: largest relative difference, restricted
3.5e-16 (zk), 6.4e-16 (vrho), 1.7e-15 (vsigma), 3.1e-10 (vtau); polarized 4.9e-16, 1.4e-15,
4.2e-15, 3.8e-10. The vtau maxima are at α = 1, s = 1e-3 (q̃_b = 0, vtau small) at every n
in the range, not a low-density effect; at s ≥ 0.01 vtau agrees to ≤ 4e-12.

τ below τ_thr on the design grid: the design's τ range [τ^W, 10τ^W] at small s and low
density lies partly or wholly under τ_thr = 1e-20, since τ^W = s²(3π²)^{2/3} n^{5/3}/2.
τ^W < τ_thr for n < (2τ_thr/((3π²)^{2/3} s²))^{3/5}: restricted, n < 1.56e-9 at s = 1e-3
(10τ^W < τ_thr for n < 3.9e-10) and n < 9.8e-11 at s = 0.01; a ζ = 0 channel (τ^W_σ =
τ^W/2) at n < 2.36e-9 (s = 1e-3) and n < 1.49e-10 (s = 0.01). At s = 0 the range is the
single point τ = 0 at every n. At such points rule 3 raises τ, so z and α are not the
grid's intended values; the test labels them "τ floored". Measured at 22 restricted
τ-floored points (n ∈ [1e-10, 1.5e-9], s ∈ {1e-3, 0.01}, τ/τ^W ∈ {1, 1.5, 3, 10}), orders
0–1: largest relative difference 3.3e-16 over zk, vrho, vsigma and vtau.

Reference values (Libxc 7.0.0, Float64; last column: largest relative difference of the
BigFloat evaluation from the Libxc values, orders 0–2 for the restricted rows and orders 0–1
for the polarized rows, nonzero entries):

| input | zk; vrho; vsigma; vtau | rel. diff |
|---|---|---|
| n = 1.0e-6, σ = 1.0e-14, τ = 2.0e-9 | −0.009315968074692066; −0.008238912494936374; −166520.10955851976; 0.0774473950722437 | 2.1e-14 |
| n = 0.01, σ = 0.001, τ = 0.05 | −0.22825726994550086; −0.1995672045223114; −0.3958396213022526; 9.376923306930966e-5 | 4.8e-15 |
| n = 1.0, σ = 0.5, τ = 0.3 | −0.7565568218934684; −0.9973104261775326; −0.025902339406592718; 0.04620889905673011 | 1.3e-15 |
| n = 100.0, σ = 1.0e4, τ = 200.0 | −3.483425934921989; −4.638338170051875; −0.0001008985089845997; 0.006202957765534789 | 3.5e-14 |
| (n_α, n_β) = (0.3, 0.1), (σ_αα, σ_αβ, σ_ββ) = (0.02, 0.005, 0.01), (τ_α, τ_β) = (0.1, 0.05) | −0.5848454357223708; −0.8429365291630762, −0.5770300680831014; −0.04418984708480127, 0.0, −0.1429992157343097; 0.014565419530911962, 0.028907210171050687 | 6.9e-16 |
| (1.0, 0.001), (0.5, 1e-4, 1e-6), (0.3, 1e-3) | −0.9527935536204559; −1.2571260077836202, −0.10013868491778742; −0.03134414307036131, 0.0, −16.115039690117378; 0.054797272486535806, 0.000526915694243862 | 1.2e-13 |

Second-order reference values at the rows above. (E1)–(E5) with the forms of section 4,
evaluated in 1024-bit BigFloat at the values after rules 3–4, applied in exact arithmetic to
the Float64 inputs; derivatives by central differences (step 1e-70 relative to each input);
constants the decimal values of section 5 (the Float64-rounded constants change no entry by
more than 2.9e-16). Polarized fields in the order of section 3. Last column: largest relative
difference from Libxc 7.0.0's order-2 values at the point, over the entries that are nonzero in
(E5). The entries that (E5) makes exactly zero (α–β cross entries, every entry with σ_αβ) are
printed 0.0; Libxc reports rounding noise there, at most 3.7e-13 (v2rhosigma α-ββ, second
polarized row, beside a β-ββ entry of 1.9e4).

| input | v2rho2; v2rhosigma; v2rhotau; v2sigma2; v2sigmatau; v2tau2 | rel. diff |
|---|---|---|
| n = 1.0e-6, σ = 1.0e-14, τ = 2.0e-9 | −2350.5937857017984; −6.823926993851791e10; 427201.04572504526; 1.269664659031772e19; −1.449334791757849e13; −1.9958269884110007e7 | 2.1e-14 |
| n = 0.01, σ = 0.001, τ = 0.05 | 14.165722096164657; −79.65204489728285; 0.05070996708404607; 498.33642264435974; −0.05508619610953601; −0.004697514706857614 | 4.8e-15 |
| n = 1.0, σ = 0.5, τ = 0.3 | −0.3403911409750944; 0.011454834888410353; −0.014637561870593977; −0.030905914310199154; 0.12857900680129095; −0.344408160433408 | 1.3e-15 |
| n = 100.0, σ = 10000.0, τ = 200.0 | −0.015450424131050411; −1.8928667804573796e-8; −1.696637312386017e-6; −2.8318782043990468e-9; 6.358228926316947e-7; −5.655979798235456e-5 | 3.5e-14 |

- (n_α, n_β) = (0.3, 0.1), (σ_αα, σ_αβ, σ_ββ) = (0.02, 0.005, 0.01), (τ_α, τ_β) = (0.1, 0.05); rel. diff 3.1e-15:
  v2rho2 = (−0.9396605686175941, 0.0, −2.165228452204076)
  v2rhosigma = (0.03540125244380407, 0.0, 0.0, 0.0, 0.0, 1.155749781945165)
  v2rhotau = (−0.005812435596500538, 0.0, 0.0, −0.07968605990996708)
  v2sigma2 = (−0.7876872355153048, 0.0, 0.0, 0.0, 0.0, −8.809217013744647)
  v2sigmatau = (0.5418564376444602, 0.0, 0.0, 0.0, 0.0, 3.7200371578130453)
  v2tau2 = (−0.1920625150343502, 0.0, −1.2104174592924168)
- (n_α, n_β) = (1.0, 0.001), (σ_αα, σ_αβ, σ_ββ) = (0.5, 0.0001, 1.0e-6), (τ_α, τ_β) = (0.3, 0.001); rel. diff 2.2e-13:
  v2rho2 = (−0.42628619946602003, 0.0, −84.34321569440766)
  v2rhosigma = (0.011287821354429588, 0.0, 0.0, 0.0, 0.0, 18561.168822273452)
  v2rhotau = (−0.015612463202185806, 0.0, 0.0, 0.8803223174497318)
  v2sigma2 = (−0.0361865885897639, 0.0, 0.0, 0.0, 0.0, 753831.2282700929)
  v2sigmatau = (0.15750630838480806, 0.0, 0.0, 0.0, 0.0, 549.2004934992143)
  v2tau2 = (−0.4253234109461404, 0.0, −1.512297318917367)
