# lda_c_pz: Perdew–Zunger 1981 correlation of the uniform electron gas

## 1. Identifier

- Libxc identifier `lda_c_pz`, number 9.
- Family LDA, kind correlation.
- Spin cases: spin-restricted (input n) and spin-polarized (inputs n_α, n_β).
- This spec is the parametrization of Ceperley–Alder data in [PZ] Appendix C with the
  constants of [PZ] Table XII and Eqs. (C7), (C11). It is the uniform-gas part of
  `gga/gga_c_p86.md`. (Libxc also has `lda_c_pz_mod`, number 10, with other C and D values;
  it is not covered here.)

## 2. References

- [PZ] J. P. Perdew and A. Zunger, Phys. Rev. B 23, 5048 (1981),
  doi:10.1103/PhysRevB.23.5048. Read for this spec: Appendix C, pp. 5075–5076 (scanned copy
  hosted by the University of Colorado, Zunger group publication list, item 55).

Equation and table numbers below are those of [PZ].

## 3. Variables and units

Hartree atomic units ([PZ] Table XII: "Parameters in a.u."; (C7): "atomic units").

| symbol | meaning | unit |
|---|---|---|
| n_α, n_β, n = n_α + n_β | spin and total densities | bohr⁻³ |
| r_s = (3 / (4π n))^{1/3} | Seitz radius, [PZ] Eq. (C1) | bohr |
| ζ = (n_α − n_β) / n | relative spin polarization, [PZ] Eq. (C2); in [−1, 1] | — |
| ε_c^i(r_s), i ∈ {U, P} | correlation energy per electron, unpolarized (ζ = 0) and fully polarized (ζ = 1) | hartree |
| ε_c(r_s, ζ) | correlation energy per electron | hartree |
| e = n ε_c | correlation energy per volume | hartree bohr⁻³ |

Outputs follow Libxc's layout: `zk` = e/n; `vrho` = ∂e/∂n or (∂e/∂n_α, ∂e/∂n_β);
`v2rho2` ordered αα, αβ, ββ. Derivatives are with respect to the densities.

## 4. Equations

(E1) Low density, r_s ≥ 1, [PZ] Eq. (C3):

    ε_c^i(r_s) = γ_i / (1 + β₁^i r_s^{1/2} + β₂^i r_s)

(E2) High density, r_s < 1, [PZ] Eq. (C5):

    ε_c^i(r_s) = A_i ln r_s + B_i + C_i r_s ln r_s + D_i r_s

(E3) Spin interpolation, [PZ] Eqs. (C12) and (C15):

    ε_c(r_s, ζ) = ε_c^U(r_s) + f(ζ) [ ε_c^P(r_s) − ε_c^U(r_s) ]
    f(ζ) = [ (1 + ζ)^{4/3} + (1 − ζ)^{4/3} − 2 ] / (2^{4/3} − 2)

with 1 ± ζ formed as in section 7, rule 3. 2^{4/3} − 2 = 0.5198420997897463…

(E4) e = n ε_c(r_s, ζ). Restricted case: ζ = 0, f = 0, e = n ε_c^U(r_s).

[PZ] Eqs. (C4) and (C6) give the potentials μ_c^i = (1 − (r_s/3) d/dr_s) ε_c^i of (E1) and
(E2); they follow from (E1), (E2) and are not needed when derivatives are taken of e.

Branch point. [PZ] states (C3) "for r_s ≥ 1" after (C2), and "Eqs. (C3) and (C4) for
r_s > 1, and Eqs. (C5) and (C6) for r_s < 1" on p. 5076. The value at r_s = 1 exactly is
taken from (E1): r_s ≥ 1 uses (E1), r_s < 1 uses (E2) (checked against Libxc, section 8).

The two branches do not join: C_i and D_i "were chosen to match ε_c^i and μ_c^i at r_s = 1"
([PZ] p. 5076), but with the rounded printed constants the values at r_s = 1 are
ε_c^U = −0.1423/2.3863 = −0.059632066378913 from (E1) and B_U + D_U = −0.0596 from (E2)
(jump 3.2e-5 hartree), and ε_c^P = −0.031701263537906 versus −0.0317 (jump 1.3e-6). The first
and second r_s derivatives also jump. This is the functional as defined; a smooth variant is
not in scope.

## 5. Constants

All from [PZ] Table XII ("Ceperley–Alder" columns U and P) and Eqs. (C7), (C11); status paper.

| constant | U (ζ = 0) | P (ζ = 1) | source |
|---|---|---|---|
| γ | −0.1423 | −0.0843 | Table XII |
| β₁ | 1.0529 | 1.3981 | Table XII |
| β₂ | 0.3334 | 0.2611 | Table XII |
| A | 0.0311 | 0.01555 | (C7), (C11) |
| B | −0.048 | −0.0269 | (C7), (C11) |
| C | 0.0020 | 0.0007 | Table XII |
| D | −0.0116 | −0.0048 | Table XII |

Table XII also prints a "Ceperley" parameter set (γ_U = −0.1471, …); it is not used. Libxc's
`lda_c_pz` reports exactly the Ceperley–Alder values above (section 9), and (E1)–(E4) with
them reproduce Libxc to the agreement in section 9.

## 6. Building blocks

None.

## 7. Domain, thresholds and limits

Domain: n_α, n_β ≥ 0, n > 0. A negative density, NaN or Inf is a caller error (design:
throws).

### PureXC rule

Parameters: density threshold n_thr (default 1e-15) and spin-polarization threshold ε_ζ
(default 2.220446049250313e-16 = eps(Float64)); both are the Libxc 7.0.0 defaults read from its
API. The rule is that of `lda/lda_c_pw.md` (application checked against Libxc, below):

1. If the total density n < n_thr (strict), the energy and every derivative are zero.
2. Otherwise, in the spin-polarized case each channel density is raised to max(n_σ, n_thr)
   before r_s and ζ are formed; n_r is the sum of the raised channels. Every derivative is
   that of n_r·ε_c at the raised densities; the energy output is e = n·ε_c with the caller's
   n (so e/n equals Libxc's zk). In the restricted case n is not raised.
3. 1 + ζ and 1 − ζ are formed from the raised channels as u₊ = 2n_α/n_r and
   u₋ = 2n_β/n_r, not from a rounded ζ. In (E3), a factor (1 ± ζ)^{4/3} with u± < ε_ζ (strict)
   is replaced by the constant ε_ζ^{4/3} (no derivative). Where u± and the rounded 1 ± ζ fall
   on different sides of ε_ζ, PureXC differs from Libxc by design and is checked against a
   BigFloat evaluation of (E1)–(E4) under this rule.
4. The branch test r_s ≥ 1 is made on r_s of the (raised) total density; derivatives are those
   of the branch selected.

Float32. The thresholds are converted to Float32 under the design's rule (PureXC's
`default_thresholds`, as for the other LDA functionals): n_thr = 1.0f-15 (a normal Float32) and
ε_ζ = eps(Float32) = 1.1920929f-7. With this ε_ζ, rule 3 replaces the factor of a raised empty
channel (u = 2n_thr/n_r) for n_r > 2 n_thr/eps(Float32) = 1.6777e-8, against n_r > 9.007 in
Float64; between the two, Float32 and Float64 results take different branches of rule 3 by
design, and a Float32 result is compared with the BigFloat evaluation under the Float32
thresholds. The branch test of rule 4 is made on r_s as formed in the evaluation type (the
same convention as in Float64: the test accepts the branch that the evaluation's own r_s
selects). Output range: the formula has no exponential, and a factor u^{4/3} that rule 3 keeps
has u ≥ ε_ζ, so f″ is at most (4/9) ε_ζ^{−2/3}/(2^{4/3} − 2) = 3.5e4 in Float32. Largest
|v2rho2| over n_α, n_β ∈ {0} ∪ {10^{−15}, 10^{−14.5}, …, 10^{4}} with the Float32 thresholds
(BigFloat, central differences): 3.95e9, at (n_α, n_β) = (1e-15, 1e-8); every order-0–2 output
is inside Float32's range there. Float32 accuracy is the eps-counted bound of the design. The
numerator of f(ζ), u₊^{4/3} + u₋^{4/3} − 2, cancels as ζ → 0 (it is (4/9)ζ² + O(ζ⁴)); its
effect on the outputs in Float32 is **not measured** here, and the implementer states it in the
bound's cause.

### Libxc behavior (information; checked against Libxc 7.0.0 outputs)

- Rule 1: unpolarized n = 0.999e-15 gives zk = 0; n = 1.0e-15 gives zk = −6.79374764063833e-6.
  Polarized (0.5e-15, 0.4999e-15) gives zero; (0.5e-15, 0.5e-15) does not: the test is on the
  total.
- Rule 2: polarized (0.5e-15, 0.5e-15) and (1e-15, 1e-15) give identical outputs
  (zk = −8.546375912826414e-6, vrho = −1.1375010053436794e-5 per channel,
  v2rho2 = (−4.7677149547474496e7, −3.713822697059688e9, −4.7677149547474496e7)): both channels
  are raised. (0.01, 0) and (0.01, 1e-15) give identical outputs (zk = −0.020440196132731826,
  vrho_β = −0.13700230938816838, v2rho2_ββ = 1.7549248365245545e9); (0.01, 1.5e-15) differs.
- Rule 3: Libxc forms 1 − ζ from the rounded ζ (see `lda/lda_c_pw.md` section 8). Its effect,
  measured here: at (0.01, 0), Libxc's v2rho2_ββ = 1.7549248365245545e9 is 5.3e-4 relative from
  the BigFloat value 1.753989596891958e9 with u₋ = 2n_β/n_r. At ζ = 1 − 1e-6, Libxc's v2rho2
  differs from BigFloat by up to 1.5e-10 relative (about eps/(1 − ζ)).
  With n_thr = 1e-15 a raised empty channel gives u₋ = 2e-15/n_r, below ε_ζ for
  n_r > 2e-15/ε_ζ ≈ 9.007. Measured with n_β = 0 (raised to 1e-15):
  - n_α = 0.01, 0.5, 5, 9 (exact u₋ above ε_ζ, factor kept by both): Libxc's relative error
    against BigFloat with u₋ = 2n_β/n_r is 1.0e-8, 2.8e-9, 1.7e-7, 5.8e-7 in vrho_β and
    5.3e-4, 5.3e-4, 6.7 %, 24 % in v2rho2_ββ (n_α = 9: Libxc 3.3539074060261506e8, BigFloat
    4.392519863055739e8).
  - On a 0.01 grid of n_α from 8.5 to 25, Libxc keeps the factor up to n_α = 10.51, then
    switches between kept and replaced 243 times between n_α = 10.52 and 15.98, and replaces
    it from there on. PureXC replaces it for every n_r > 9.007.
  - n_α = 20 and 100 (both replace): Libxc agrees with BigFloat under rule 3 to ≤ 2.7e-15 in
    vrho_β and v2rho2_ββ (n_α = 100: vrho_β = −0.41072890472109136,
    v2rho2_ββ = 4.8252579036227967e-4).
  - Without a raised channel the same disagreement occurs where the exact u₋ = 2n_β/n is just
    below ε_ζ: at n_α = 1000 with u₋ stepped by 0.001 ε_ζ from 0.3 ε_ζ to 1.3 ε_ζ, Libxc
    switches once, at u₋ = 0.513 ε_ζ; for u₋ in [0.513 ε_ζ, ε_ζ) PureXC replaces and Libxc
    keeps (e.g. (1000, 1e-13), u₋ = 0.90 ε_ζ: Libxc v2rho2_ββ = 4.624563013158548e6, PureXC's
    rule replaces the factor; (1000, 1e-14), u₋ = 0.09 ε_ζ: both give 7.032203678604744e-5).
  The oracle comparison excludes polarized points with a raised channel and n_r in
  [2e-15/ε_ζ · (1 − 1e-3), 20], and unraised polarized points with u₋ (or u₊) in
  [0.45 ε_ζ, (1 + 1e-3) ε_ζ] (the same band as `gga/gga_c_p86.md`; n_r = 20 gives
  u₋ = 0.45 ε_ζ). Every switch measured above lies inside it; that the band holds at other
  densities is not checked beyond these points. Libxc's error against BigFloat is recorded at
  raised-channel points below the band. Excluded points are checked against BigFloat
  (E1)–(E4) under rules 2 and 3.
- Rule 4: stepping n up one double at a time from the Float64 value of 3/(4π) =
  0.238732414637843, Libxc gives zk = −0.05963206637891296 ((E1)) for n = 3/(4π) through
  0.23873241463784312 (the first five doubles) and zk = −0.05960000000000001 ((E2)) from
  n = 0.23873241463784314 on. Where the branch switches in Float64 depends on how r_s is
  rounded: Julia's cbrt(3/(4πn)) gives r_s = 1.0 for the first three doubles and
  0.9999999999999999 for the fourth and fifth, which Libxc still treats as r_s ≥ 1. Oracle
  points therefore stay away from r_s = 1.

### Limits

- r_s → ∞ (n → 0): ε_c^i → γ_i/(β₂^i r_s) → 0.
- r_s → 0: ε_c^i ≈ A_i ln r_s + B_i (the Gell-Mann–Brueckner form, [PZ] (C7)); e = n ε_c is
  finite and → 0.
- f(ζ) has infinite second derivative at ζ = ±1 ((1 ∓ ζ)^{−2/3}); the second density
  derivatives diverge as a channel empties and are finite in Libxc and PureXC only through
  rules 2 and 3.

## 8. Known misprints and ambiguities

- Value at r_s = 1: [PZ] says both "r_s ≥ 1" (for (C3), after (C2)) and "r_s > 1" (p. 5076).
  Resolved as r_s ≥ 1 → (E1), as Libxc does (checked against Libxc: its source applies (C3)
  for r_s ≥ 1, and its output at r_s = 1.0 is the (E1) value, section 7).
- The branches are discontinuous with the printed constants (section 4); not a misprint, the
  constants are rounded fits.
- 1 ± ζ: formed from channels (rule 3) for accuracy near full polarization; Libxc forms them
  from the rounded ζ and loses about eps/(1 − |ζ|) relative there (section 7).

## 9. Libxc oracle

- Identifier `lda_c_pz` (number 9), Libxc 7.0.0 through Libxc.jl, `n_spin = 1` and `2`.
- Name "Perdew & Zunger"; reference listed: Perdew and Zunger, Phys. Rev. B 23, 5048 (1981).
- Flags: exc, vxc, fxc, enforce_fhc, dim3. Supported derivatives [0, 1, 2].
- External parameters reported by the API (name: default): `_gamma0` = −0.1423,
  `_gamma1` = −0.0843, `_beta10` = 1.0529, `_beta11` = 1.3981, `_beta20` = 0.3334,
  `_beta21` = 0.2611, `_a0` = 0.0311, `_a1` = 0.01555, `_b0` = −0.048, `_b1` = −0.0269,
  `_c0` = 0.002, `_c1` = 0.0007, `_d0` = −0.0116, `_d1` = −0.0048 (suffix 0 = U, 1 = P).
- Thresholds reported by the API: dens_threshold 1.0e-15, zeta_threshold
  2.220446049250313e-16, sigma_threshold 1.0000000000000027e-20 (unused by an LDA).

Agreement of (E1)–(E4), evaluated in 600-bit BigFloat (derivatives by BigFloat central
differences), with Libxc in Float64 (orders 0–2, n log-spaced over [1e-10, 1e3], 131 points,
points within 0.1 % of r_s = 1 skipped; ζ ∈ {0, 0.25, −0.6, 0.95, 1 − 1e-6}): largest relative
difference, restricted 3.0e-16 (zk), 4.2e-16 (vrho), 1.2e-15 (v2rho2); polarized 1.3e-15,
5.0e-13, 1.5e-10 (the last two at ζ = 1 − 1e-6, Libxc's rounding of 1 − ζ).

Reference values (Libxc 7.0.0, Float64; last column: largest relative difference of the
BigFloat evaluation from the Libxc values in the row):

| input | zk; vrho; v2rho2 (restricted) or zk; vrho_α, vrho_β | rel. diff |
|---|---|---|
| n = 1.0e-6 | −0.004747230606994109; −0.006057958308223846; −1634.093900166996 | 1.5e-16 |
| n = 0.01 | −0.03798065641004775; −0.044243177290180805; −0.6743334520563179 | 3.1e-16 |
| n = 0.5 | −0.06511538878117476; −0.07285255812506462; −0.016879962395499028 | 5.3e-16 |
| n = 1.0 | −0.07063780130315682; −0.07882188029638934; −0.008773752553066257 | 5.9e-17 |
| n = 100.0 | −0.11267789734650313; −0.1224375657263287; −9.932301039493228e-5 | 5.5e-17 |
| (n_α, n_β) = (0.3, 0.1) | −0.05690052724963389; −0.05032799481736402, −0.10378608132091072 | 5.0e-16 |
| (1.0, 0.001) | −0.0377118019739312; −0.04180939806735744, −0.23446712697848815 | 2.7e-15 |
| (0.02, 0.02) | −0.04707519957294791; −0.05389520265322419, −0.05389520265322419 | 9.9e-17 |
