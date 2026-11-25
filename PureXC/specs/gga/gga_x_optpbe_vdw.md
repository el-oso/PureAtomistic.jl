# gga_x_optpbe_vdw: optPBE exchange (Klimeš, Bowler, Michaelides 2010)

## 1. Identifier

- Libxc identifier `gga_x_optpbe_vdw`, number 141 (`XC_GGA_X_OPTPBE_VDW`, "Reparametrized PBE
  for vdW", in the public header `xc_funcs.h`).
- Family GGA, kind exchange.
- Spin cases: spin-restricted (inputs n, σ) and spin-polarized (inputs n_α, n_β, σ_αα,
  σ_αβ, σ_ββ).
- The exchange part of optPBE-vdW: E_xc = E_x^optPBE + E_c^LDA + E_c^nl ([K10] Eq. (1)). This
  spec covers E_x^optPBE only; see `notes/vdw-methods.md` for the other terms.

## 2. References

- [K10] J. Klimeš, D. R. Bowler, A. Michaelides, J. Phys.: Condens. Matter 22, 022201 (2010),
  doi:10.1088/0953-8984/22/2/022201 (the reference Libxc's API reports). **Read as
  arXiv:0910.0438v1**, its only arXiv version; the journal version was not read (the
  publisher's PDF link returned an HTML page). Equation numbers are those of the arXiv text.
  Used: Eq. (2), the PBE enhancement factor 1 + κ − κ/(1 + μs²/κ); the definition of s before
  it; and the sentence "This functional turned out to be a 95% PBE and 5% RPBE [Hammer et al.]
  combination with μ = 0.176, and κ = 1.05."
- [PBE] J. P. Perdew, K. Burke, M. Ernzerhof, Phys. Rev. Lett. 77, 3865 (1996),
  doi:10.1103/PhysRevLett.77.3865. Eqs. (10), (11), (14), as used in `gga/gga_x_pbe.md`.
- [RPBE] B. Hammer, L. B. Hansen, J. K. Nørskov, Phys. Rev. B 59, 7413 (1999),
  doi:10.1103/PhysRevB.59.7413. **Not read** (no free copy was looked for beyond the
  publisher); its equation numbers are not checked. The RPBE enhancement factor (E2b) below is
  confirmed against Libxc outputs of `gga_x_rpbe` (number 117, "Hammer, Hansen, and Norskov",
  the reference Libxc reports for it is [RPBE]): with κ = 0.804 and μ = 0.2195149727645171
  (the values its API reports), (E2b) in BigFloat agrees with Libxc at the six points of
  section 5 to 1.6e−16 (zk), 2.6e−16 (vrho), 1.7e−15 (vsigma) and 2.1e−15 (second
  derivatives).

## 3. Variables and units

Hartree atomic units; variables and output layout as `gga/gga_x_pbe.md` section 3. Per spin
channel the reduced gradient is that of the density 2n_σ:

    s_σ² = σ_σσ / (4 (6π²)^{2/3} n_σ^{8/3})

formed from σ_σσ directly, without a square root.

## 4. Equations

(E1) Per-channel energy and spin scaling, as `gga/gga_x_pbe.md` (E3)–(E4):

    e(n_α, n_β, σ_αα, σ_αβ, σ_ββ) = Σ_σ −C_x n_σ^{4/3} F(s_σ),   C_x = (3/4)(6/π)^{1/3}
    e(n, σ) = 2 · [−C_x (n/2)^{4/3} F(s)],   s² = σ / (4 (3π²)^{2/3} n^{8/3})   (restricted)

The energy does not depend on σ_αβ.

(E2) Enhancement factor, a fixed linear combination of the PBE and RPBE forms with common κ
and μ:

    F(s) = a F_PBE(s) + (1 − a) F_RPBE(s)
    (E2a) F_PBE(s)  = 1 + κ − κ / (1 + μ s²/κ)          ([K10] Eq. (2), [PBE] Eq. (14))
    (E2b) F_RPBE(s) = 1 + κ (1 − exp(−μ s²/κ))          ([RPBE], not read; checked against Libxc outputs)

with a = 0.945268, κ = 1.04804, μ = 0.175519 (section 5).

(E3) Form to evaluate, free of cancellation at small s and of overflow at large s:

    F(s) − 1 = a κ μ s² / (κ + μ s²) − (1 − a) κ expm1(−μ s²/κ)

Both terms are positive for s > 0 and are computed without subtracting nearly equal numbers;
expm1(−y) → −1 as y → ∞ without overflow. Derivatives of every order taken by AD of this form
in s² stay accurate as s → 0 (no square root of σ appears).

Properties: F(0) = 1; F = 1 + μ s² + O(s⁴) (both components have s² coefficient μ);
F → 1 + κ = 2.04804 as s → ∞.

## 5. Constants

| constant | value | source | status |
|---|---|---|---|
| a (PBE fraction) | 0.945268 = 1 − 0.054732 | [K10] gives "95% PBE and 5% RPBE" | checked against Libxc |
| κ (both components) | 1.04804 | [K10] gives 1.05 | checked against Libxc |
| μ (both components) | 0.175519 | [K10] gives 0.176 | checked against Libxc |
| C_x = (3/4)(6/π)^{1/3} | 0.9305257363491000… | `lda/lda_x.md` (E3) | paper |
| 4 (6π²)^{2/3} | from k_F of 2n_σ | `gga/gga_x_pbe.md` | paper |

[K10] prints the three parameters to two or three digits. The digits used here were read from
Libxc's source (values only), and the structure is visible in Libxc's public API: the
functional reports two auxiliary functionals, number 101 (`gga_x_pbe`) with mixing coefficient
0.945268 and number 117 (`gga_x_rpbe`) with 0.054732. The outputs confirm all three:

- (E1)–(E2) with (a, κ, μ) = (0.945268, 1.04804, 0.175519) in BigFloat agree with Libxc at
  six restricted points, (n, σ) ∈ {(1e−6, 1e−14), (0.01, 1e−3), (1, 0.5), (100, 1e4),
  (0.05, s = 3), (1e−3, s = 30)}, to 2.1e−16 (zk), 1.1e−16 (vrho), 4.8e−16 (vsigma) and
  2.6e−15 (second derivatives).
- With the paper's (0.95, 1.05, 0.176) the same points differ from Libxc by up to 9.4e−4
  (zk), 9.1e−4 (vrho) and 6.0e−3 (vsigma).
- Libxc's F at n = 1e−3: F(1e−3) − 1 = 1.755189714e−7 (μ = 0.17552 to the precision of
  this point), F(1e4) = 2.048039940845674 (1 + κ with κ = 1.04804).

PureXC uses (0.945268, 1.04804, 0.175519).

## 6. Building blocks

- `gga/gga_x_pbe.md`: F_PBE, the spin scaling, the output layout and the thresholds rule.
  This functional with a = 1, κ = 0.804, μ = 0.2195149727645171 is gga_x_pbe.
- RPBE (E2b) has no spec of its own; it is used here only as a component.
- `lda/lda_x.md`: −C_x n_σ^{4/3}.
- `notes/zk-normalization.md`: the zk rule.

## 7. Domain, thresholds and limits

Domain: as `gga/gga_x_pbe.md`.

### PureXC rule

Rules 1–3 of `gga/gga_x_pbe.md` and the zk rule of `notes/zk-normalization.md`, with n_thr = 1e−15
and σ_thr = 1.0000000000000027e−20 as Libxc 7.0.0 reports them for this functional; the σ floor
is σ_thr² = 1.0000000000000052e−40; restricted, the raised σ is divided by 4 for the channel
and not raised again; zk = e/n with the caller's n.

### Libxc behavior (information; checked against Libxc 7.0.0 outputs)

The mixture shows the same threshold behavior as a single functional:

- Restricted, σ = 0: zk = vrho = vsigma = 0 for n ∈ {0.999, 1.0, 1.001, 1.999, 2.0} × 1e−15;
  at n = 2.001e−15 zk = −9.313514566716182e−6, vsigma = −1.3410902783988829e17, and (E1) at
  σ = σ_thr² gives −9.313514566716183e−6 and −1.341090278398883e17.
- Restricted n = 3e−15: σ ∈ {0, 0.5, 1.0} × σ_thr² give identical outputs
  (zk = −1.0654468710626092e−5, vsigma = −7.82245014602182e16); 1.5 σ_thr² gives
  zk = −1.0655772304210115e−5. (E1) at the floor: −1.065446871062609e−5,
  −7.822450146021819e16.
- Polarized total below n_thr: (0.6, 0.3) × 1e−15 and (0.9995, 0.9995) × 1e−15 give zk = 0;
  (1.0005, 1.0005) × 1e−15 gives −9.333580610878164e−6.
- Empty channel: (0.01, n_β), σ = (1e−3, 0, 0), n_β ∈ {0, 5e−16, 1e−15} give identical outputs
  (zk = −0.2796133488247459, vrho_β = 9.196440111113321e−17, vsigma_ββ = 0). zk is
  e/(n_α + n_thr) (`notes/zk-normalization.md`): at (3e−15, 0) Libxc's zk =
  −2.061428911605262e−5 = e/(n_α + n_thr), while e/n_α = −2.748571882140349e−5; vrho_α agrees
  with (E1) to 16 digits.
- σ_αβ independence: outputs identical for σ_αβ ∈ {−1e−3, 0, 3e−4} at (0.3, 0.1),
  (0.02, ·, 0.01); vsigma_αβ = 0.
- Weak channel at (0.01, 1.5e−15), σ = (1e−3, 0, floor): Libxc's vrho_β =
  −1.4190067670112936e−5 and vsigma_ββ = −1.563007020242859e17 against (E1)
  −1.418860583387597e−5 and −1.562359242559707e17 (relative 1.0e−4 and 4.1e−4), the same
  effect as in `gga/gga_x_b88.md`; such points are excluded from agreement claims.
- No small-gradient departure: v2sigma2 at s = 0 (σ at the floor) agrees with (E1) to
  3.1e−16 (restricted) and 5.8e−15 (polarized, |ζ| ≤ 0.95), unlike the B88 family.

### Limits

- s → 0: F ≈ 1 + 0.175519 s²; ∂e/∂σ finite at σ = 0.
- s → ∞: F → 2.04804. Measured Libxc restricted zk at n = 1e−3: −0.14713706607050334
  (s = 10), −0.1512593527032252 (s = 1e3), −0.15125978958966682 (s = 1e6). Since 1 + κ >
  1.804, F exceeds the bound that [PBE] uses to fix κ = 0.804 (the local Lieb–Oxford
  condition, [PBE] Eq. (13)) for large s.
- As a channel empties its second derivatives diverge: Libxc v2rho2_ββ =
  −3.1769912279207196e9, v2sigma2_ββ,ββ = 2.839297248757975e54 at (0.01, 1.5e−15),
  σ = (1e−3, 0, floor).

## 8. Known misprints and ambiguities

- [K10] gives the parameters rounded (95%/5%, μ = 0.176, κ = 1.05) and does not say whether
  the two components share μ and κ or whether "combination" means the enhancement factors or
  the energies (the same thing here, since both components share the prefactor
  −C_x n_σ^{4/3}). Resolved against Libxc: common κ = 1.04804 and μ = 0.175519, PBE fraction
  0.945268 (section 5).
- The name "optPBE" is used in [K10] for the exchange functional, "optPBE-vdW" for the full
  E_xc of [K10] Eq. (1); Libxc's `gga_x_optpbe_vdw` is the exchange functional only.
- [RPBE] was not read; (E2b) rests on Libxc's `gga_x_rpbe` outputs.
- The zk normalization differs from Libxc's at points with a channel at or below n_thr
  (section 7). The oracle grid classes every such point as below threshold
  (`notes/zk-normalization.md`), so the difference never enters the Float64 1e−6 comparison.
  `gga/gga_x_pbe.md` does not state the zk rule; it may cite `notes/zk-normalization.md`.

## 9. Libxc oracle

- Identifier `gga_x_optpbe_vdw` (number 141), Libxc 7.0.0 (Libxc_jll 7.0.0+2) through
  Libxc.jl, `n_spin = 1` and `2`.
- Name "Reparametrized PBE for vdW", kind exchange, family gga. Flags: exc, vxc, fxc,
  enforce_fhc, dim3. Supported derivatives [0, 1, 2]. Reference reported: Klimeš, Bowler,
  Michaelides, J. Phys.: Condens. Matter 22, 022201 (2010).
- External parameters: none reported. Auxiliary functionals (public `xc_func_type` fields
  `n_func_aux`, `func_aux`, `mix_coef`): 101 "Perdew, Burke & Ernzerhof" with 0.945268 and 117
  "Hammer, Hansen, and Norskov" with 0.054732.
- Thresholds: dens_threshold 1.0e−15, sigma_threshold 1.0000000000000027e−20,
  zeta_threshold 2.220446049250313e−16. nlc_b = nlc_C = 0; not a hybrid.
- Note: `gga_x_pbek1_vdw` (number 140) has the same name string, "Reparametrized PBE for
  vdW"; it is PBE exchange with κ = 1.0 and μ = 0.2195149727645171 (its API values), [K10]'s
  "PBEκ=1". It is not this functional.

Agreement, orders 0–2, same method and grid as `gga/gga_x_optb88_vdw.md` section 9 (4096-bit
BigFloat, central differences, n from 1e−8 to 1e3, 96 restricted and 1344 polarized points):

| output | restricted | polarized, \|ζ\| ≤ 0.95 | polarized, \|ζ\| = 1 − 1e−6 |
|---|---|---|---|
| zk | 2.5e−16 | 4.8e−16 | 5.5e−16 |
| vrho | 3.6e−16 | 3.0e−15 | 7.4e−11 |
| vsigma | 1.1e−15 | 6.1e−15 | 3.0e−10 |
| v2rho2 | 6.8e−15 | 1.4e−14 | 6.8e−10 |
| v2rhosigma | 1.7e−15 | 1.6e−14 | 8.0e−10 |
| v2sigma2 | 1.3e−15 | 6.1e−15 | 3.0e−10 |

The |ζ| = 1 − 1e−6 column is the weak-channel effect. Entries zero in (E1) are at most 1.0e−15
of the row's largest entry; vsigma_αβ is exactly 0.

Reference values (Libxc 7.0.0, Float64; last column: largest relative difference of (E1)–(E2)
in BigFloat, orders 0–1):

| input | zk; vrho; vsigma | rel. diff |
|---|---|---|
| n = 1.0e−6, σ = 1.0e−14 | −0.00976239257124388; −0.008566629522735777; −166871.02145960229 | 1.5e−16 |
| n = 0.01, σ = 0.001 | −0.24117170015944947; −0.20762626461004974; −0.42726000850956086 | 1.4e−16 |
| n = 1.0, σ = 0.5 | −0.7402482303502771; −0.9825019671584412; −0.0033717549814462405 | 1.5e−16 |
| n = 100.0, σ = 1.0e4 | −3.428815495597869; −4.569809384599571; −7.2922857409504955e−6 | 1.4e−16 |
| (n_α, n_β) = (0.3, 0.1), (σ_αα, σ_αβ, σ_ββ) = (0.02, 0.005, 0.01) | −0.5772693723736516; −0.829381314831173, −0.5684443744136283; −0.013346779821752596, 0.0, −0.05648769192772358 | 3.2e−16 |
| (1.0, 0.001), (0.5, 1e−4, 1e−6) | −0.9310509224242622; −1.2389164611889147, −0.1077258371285417; −0.0026803730833788895, 0.0, −16.729996887536707 | 1.2e−13 |
