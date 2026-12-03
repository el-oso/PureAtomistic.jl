# gga_c_p86: Perdew 1986 gradient-corrected correlation

## 1. Identifier

- Libxc identifier `gga_c_p86`, number 132.
- Family GGA, kind correlation.
- Spin cases: spin-restricted (inputs n, σ) and spin-polarized (inputs n_α, n_β, σ_αα,
  σ_αβ, σ_ββ).
- Use: the correlation of the `dsd-pbep86` method of the quantum_engine program (exchange
  `gga_x_pbe`, correlation Libxc 132; see quantum-engine-julia `specs/05-dft.md`). Related Libxc
  functionals, not covered here: `gga_c_p86_ft` (217, f̃ with (9π)^{1/6} in place of 1.745),
  `gga_c_p86vwn` (252) and `gga_c_p86vwn_ft` (253), which add the same gradient term to VWN5
  instead of PZ81. Codes differ on which local part "P86" uses; Libxc 132 uses PZ81
  (section 6).

## 2. References

- [P86] J. P. Perdew, Phys. Rev. B 33, 8822 (1986), doi:10.1103/PhysRevB.33.8822.
  **Not read for this spec** (no accessible copy found). Libxc lists it.
- [P86-E] Erratum, Phys. Rev. B 34, 7406 (1986), doi:10.1103/PhysRevB.34.7406. **Not read**;
  its content is not checked. Libxc lists it as a second reference.
- [PZ] J. P. Perdew and A. Zunger, Phys. Rev. B 23, 5048 (1981), doi:10.1103/PhysRevB.23.5048,
  through `lda/lda_c_pz.md` (read).
- [MOLPRO] Molpro 2006.1 user manual, Appendix C.25 "P86: Gradient correction to VWN"
  (www.theochem.ru.nl/molpro/molpro2006.1/doc/manual/node646.html). Read; it states the full
  spin-polarized gradient term (with VWN as its local part, which Libxc 132 does not use).
- [KRS] J. Katriel, S. Roy, M. Springborg, arXiv:physics/0604206 (2006), Sec. 4.1 "The
  Perdew86 functional". Read; it states the unpolarized form with PZ81 as the local part (its
  Φ is written with the signed radial derivative dρ/dr; section 8).

Equation numbers of [P86]: "Eq. (6)" for C(n) and "Eq. (9)" for the constant f̃ come from the
parameter descriptions that Libxc's public API reports (section 9). The gradient term of (E1)
(per particle, x₁² e^{−Φ} C/d with x₁² = σ_tot/n^{7/3}) is [P86] Eq. (8), checked against
Libxc (equation label in Libxc's source; the paper was not read). All other equation numbers of
[P86] are **not checked**. Every equation below is taken from [MOLPRO] and
[KRS], which agree with each other, and is confirmed by Libxc's outputs to ≤ 1.4e-12 at orders
0–2 (section 9); that confirmation is the basis of the formula, so the formula as a whole is
marked "checked against Libxc".

## 3. Variables and units

Hartree atomic units (confirmed: (E1)–(E6) with the constants as given reproduce Libxc's
outputs in hartree; there is no Rydberg factor).

| symbol | meaning | unit |
|---|---|---|
| n_α, n_β, n = n_α + n_β | spin and total densities | bohr⁻³ |
| σ_αα, σ_αβ, σ_ββ | contracted spin-density gradients (Libxc's inputs) | bohr⁻⁸ |
| σ_tot = \|∇n\|² = σ_αα + 2σ_αβ + σ_ββ | squared total-density gradient; restricted input σ | bohr⁻⁸ |
| r_s = (3/(4π n))^{1/3} | Seitz radius | bohr |
| ζ = (n_α − n_β)/n; u₊ = 1 + ζ = 2n_α/n, u₋ = 1 − ζ = 2n_β/n | spin polarization | — |
| ε_c^{PZ}(r_s, ζ) | uniform-gas correlation per electron, `lda/lda_c_pz.md` | hartree |
| C(n) | gradient coefficient | atomic units (see below) |
| Φ | exponent of the damping factor | — |
| d(ζ) | spin factor | — |
| e | correlation energy per volume | hartree bohr⁻³ |

The constants of C, f̃ and 1.745 are given in atomic units by the sources and are used as
given: (E1)–(E6) evaluated in hartree atomic units reproduce Libxc. The implementer does not
convert units.

Output layout as in `gga/gga_x_pbe.md`: `zk` = e/n; `vrho` (α, β); `vsigma` (αα, αβ, ββ);
`v2rho2` (αα, αβ, ββ); `v2rhosigma` (α×(αα, αβ, ββ), β×(αα, αβ, ββ)); `v2sigma2` (αα αα, αα αβ,
αα ββ, αβ αβ, αβ ββ, ββ ββ).

## 4. Equations

(E1) Energy per volume; the gradient term is [P86] Eq. (8) (number checked against Libxc,
see section 2; form from [MOLPRO] "K" and [KRS] Sec. 4.1; checked against Libxc):

    e = n ε_c^{PZ}(r_s, ζ) + exp(−Φ) · C(n) · σ_tot / ( d(ζ) · n^{4/3} )

The gradient term is ≥ 0 (it raises the correlation energy).

(E2) Gradient coefficient, [P86] Eq. (6) (number from Libxc's API descriptions; form from
[MOLPRO] and [KRS]):

    C(n) = a + (b + α r_s + β r_s²) / (1 + γ r_s + δ r_s² + 10⁴ β r_s³)

with the same β in the numerator and (times 10⁴) in the r_s³ term of the denominator.
C(∞) ≡ C at n → ∞ (r_s → 0) = a + b = 0.004235.

(E3) Damping exponent, [P86] Eq. (9) (number from Libxc's API descriptions; form from
[MOLPRO] and [KRS]):

    Φ = f̃_P · ( C(∞) / C(n) ) · √σ_tot / n^{7/6},     f̃_P = 1.745 · f̃,  f̃ = 0.11

f̃_P = 0.19195 is the single parameter Libxc reports as `_ftilde`. f̃_P · C(∞) =
8.12908e-4 ([KRS] prints 0.0008129; [MOLPRO] prints 0.007390075 · 0.11, i.e. 1.745 · C(∞) =
0.007390075).

(E4) Spin factor ([MOLPRO]; checked against Libxc's polarized outputs):

    d(ζ) = 2^{1/3} [ ((1 + ζ)/2)^{5/3} + ((1 − ζ)/2)^{5/3} ]^{1/2}
         = [ (u₊^{5/3} + u₋^{5/3}) / 2 ]^{1/2}

The two forms are identical (2^{2/3} · 2^{−5/3} = 1/2); the second, with u± from the channel
densities, is the one to implement. d(0) = 1, d(±1) = 2^{1/3}.

(E5) ε_c^{PZ}(r_s, ζ): `lda/lda_c_pz.md` (E1)–(E3), with the same u± (checked against Libxc:
not PW92 and not VWN; section 6).

(E6) Spin-restricted case: ζ = 0, d = 1, σ_tot = σ, ε_c^{PZ} = ε_c^U(r_s).

The energy depends on the gradients only through σ_tot, so ∂e/∂σ_αα = ∂e/∂σ_ββ =
½ ∂e/∂σ_αβ, which Libxc's outputs show (section 9 rows).

Forms required for accuracy (derivatives are taken by automatic differentiation of the
formula as written):

- The prefactor is σ_tot itself, not (√σ_tot)². √σ_tot appears only in Φ. Squaring a
  quantity that was formed as √σ_tot (for example a reduced gradient x = √σ/n^{4/3}, then x²)
  makes the AD second σ-derivative a difference of two terms of size 1/σ that cancel to
  rounding at small σ. With σ_tot as the prefactor the terms of ∂²e/∂σ² are of size
  1/√σ and do not cancel (closed form below).
- 1 ± ζ are u₊ = 2n_α/n_r and u₋ = 2n_β/n_r of the raised channels (section 7, rule 4), never
  1 ± (n_α − n_β)/n. Libxc's loss of accuracy from the rounded ζ is recorded in section 7.
- n^{4/3} and n^{7/6} are powers of the (raised) total density n_r; r_s from n_r.

Closed forms used to check the AD (restricted, a ≡ f̃_P C(∞)/(C n^{7/6}), so Φ = a√σ):

    ∂e/∂σ  = exp(−a√σ) · C/n^{4/3} · (1 − a√σ/2)
    ∂²e/∂σ² = exp(−a√σ) · C/n^{4/3} · ( a²/4 − 3a/(4√σ) )

At n = 0.1 and σ at the floor σ_floor (section 7) the second gives −1.9279811990561735e19,
equal to Libxc's v2sigma2 to all printed digits; at σ → 0 the first tends to C/n^{4/3}
(0.08895894153329376 at n = 0.1; Libxc 0.08895894153329374).

## 5. Constants

| constant | value | source | status |
|---|---|---|---|
| a | 0.001667 | [MOLPRO], [KRS]; Libxc API `_aa` ("linear parameter in eq 6") | checked against Libxc (paper not read) |
| b | 0.002568 | as above; `_bb` ("constant in the numerator in eq 6") | checked against Libxc |
| α | 0.023266 | as above; `_malpha` | checked against Libxc |
| β | 7.389e-6 | as above; `_mbeta` | checked against Libxc |
| γ | 8.723 | as above; `_mgamma` | checked against Libxc |
| δ | 0.472 | as above; `_mdelta` | checked against Libxc |
| 10⁴ β | 0.07389 | [KRS] prints 0.07389; [MOLPRO] and Libxc write 10000·β | checked against Libxc |
| f̃ | 0.11 | [MOLPRO] (z = 0.11), [KRS] | checked against Libxc |
| 1.745 | 1.745 | [MOLPRO] (0.007390075 = 1.745 · 0.004235) | checked against Libxc |
| f̃_P = 1.745 f̃ | 0.19195 | Libxc API `_ftilde` = 0.19195 ("constant in eq 9") | checked against Libxc |
| PZ81 constants | see `lda/lda_c_pz.md` | [PZ] Table XII, (C7), (C11) | paper |

On 1.745: it approximates (9π)^{1/6} = 1.7454151061251239789… (information from Libxc,
which defines `gga_c_p86_ft` with the latter; checked against Libxc). `gga_c_p86` uses 1.745
exactly. In Float64 (measured in Julia) the rounded product 1.745 · 0.11 equals the double
nearest 0.19195 (the value Libxc reports as `_ftilde`), and the rounded product 10⁴ · 7.389e-6
equals the double nearest 0.07389, so the literal and the product give the same value in
either case.

## 6. Building blocks

- `lda/lda_c_pz.md`: ε_c^{PZ}(r_s, ζ), its branches at r_s = 1, f(ζ), and its rules. Checked
  against Libxc: with σ at the floor, P86 equals `lda_c_pz` plus the gradient term of (E1);
  at r_s = 1 the P86 value jumps with the PZ branch. Measured, restricted, σ = 0.1, stepping
  n up one double at a time from the Float64 value of 3/(4π) = 0.238732414637843: n = 3/(4π)
  through 0.23873241463784312 (the first five doubles) give the (E1) branch of PZ,
  zk = −0.05109807665057868; n = 0.23873241463784314 gives the (E2) branch,
  zk = −0.05106601027166573. `lda_c_pz` switches at the same double. Where the branch
  switches in Float64 depends on how r_s is rounded (Julia's cbrt(3/(4πn)) already falls
  below 1.0 at the fourth double, 0.2387324146378431), so oracle points stay away from
  r_s = 1 (the 5 % skip of section 9). How much a PW92 or VWN local part would change the result was not measured.

## 7. Domain, thresholds and limits

Domain: n_α, n_β ≥ 0, σ_αα, σ_ββ ≥ 0, σ ≥ 0. Negative density or σ, NaN or Inf is a caller
error (design: throws), as is |σ_αβ| > √σ_αα · √σ_ββ · (1 + 8·eps), with eps the machine
epsilon of the σ inputs' type (the same bound as `gga/gga_c_pbe.md`). The bound is checked on
the caller's σ_αα, σ_αβ, σ_ββ, before rule 3 raises σ_αα and σ_ββ.

### PureXC rule

Parameters, defaults as Libxc 7.0.0 reports them for this functional: density threshold
n_thr = 1e-15; gradient threshold σ_thr = 1.0000000000000027e-20 (Float64; = n_thr^{4/3});
spin-polarization threshold ε_ζ = 2.220446049250313e-16. Applied as follows (rules 1–4
checked against Libxc, see below):

1. If the total density n < n_thr (strict), the energy and every derivative are zero. The
   restricted input is cut at n < n_thr, not 2 n_thr, and is not raised.
2. Otherwise, in the polarized case each channel density is raised to max(n_σ, n_thr) before
   r_s, ζ, u± and the powers of n are formed; n_r is the sum of the raised channels. Every
   derivative is that of n_r·ε at the raised densities (ε = e/n of (E1)), and the energy
   output is e = n·ε with the caller's n. This holds for every output, the σ-derivatives
   included (measured below).
3. σ_σσ (restricted: σ) is raised to max(σ_σσ, σ_floor), with σ_floor = σ_thr · σ_thr formed
   in the number type, as in `gga/gga_c_pbe.md`. In Float64 this product is
   1.0000000000000052e-40, and that is the value PureXC uses. Libxc's floor is the double one
   ulp above it, 1.0000000000000054e-40 (checked against Libxc: restricted n = 1e-11, σ stepped
   one double at a time, zk, vsigma and v2sigma2 are constant through 1.0000000000000054e-40 and
   change at 1.0000000000000056e-40). For σ between the two values PureXC and Libxc differ by
   about 1e-16 relative (v2sigma2 ∝ σ^{−1/2}), which the oracle tolerance covers. The derivative
   at a raised value is the derivative at the floor.
4. In f(ζ) of `lda_c_pz` and in d(ζ), 1 ± ζ are u₊ = 2n_α/n_r and u₋ = 2n_β/n_r, and a
   factor u±^p with u± < ε_ζ (strict) is replaced by the constant ε_ζ^p (no derivative).
   With n_thr = 1e-15 a raised empty channel gives u₋ = 2e-15/n_r, below ε_ζ for
   n_r > 2e-15/ε_ζ ≈ 9.007, a density reached in atomic cores, so this rule acts in real
   calculations.
5. In the polarized case σ_tot = σ_αα + 2σ_αβ + σ_ββ (after rule 3) is raised to
   max(σ_tot, σ_floor). σ_tot = 0 is a valid input (∇n_α = −∇n_β with σ_αα = σ_ββ =
   −σ_αβ), where ∂²e/∂σ² is infinite (∝ σ_tot^{−1/2}) and √σ_tot in Φ has an infinite
   derivative. This is a PureXC rule, not Libxc's: Libxc returns v2sigma2 = −Inf there (below).
   The oracle comparison excludes points with σ_tot < σ_floor.

Float32. The thresholds are converted to Float32 under the design's rule ("scaled for
Float32", as for the other GGA functionals): n_thr = 1.0f-15 (a normal Float32),
σ_thr = 1.0f-20, ε_ζ = eps(Float32) = 1.1920929f-7, and
σ_floor = max(σ_thr², floatmin(Float32)) = floatmin(Float32) = 1.1754944f-38, since
σ_thr² = 1e-40 is subnormal in Float32. With this ε_ζ, rule 4 replaces the factor of a raised
channel for n_r > 2e-15/eps(Float32) ≈ 1.7e-8. Output range at order 2 (Libxc in Float64,
restricted, σ at the floor, measured): the σ-second derivative is
≈ −(3/4) f̃_P C(∞) / (n^{5/2} √σ), so v2sigma2 = −6.1e51 (n = 1e-14), −6.1e46 (1e-12),
−6.1e41 (1e-10), −6.1e36 (1e-8) at σ = 1e-40, and −5.6e50, −5.6e45, −5.6e40, −1.78e38
(n = 1e-9), −5.6e35 (1e-8) at σ = floatmin(Float32). These exceed floatmax(Float32) = 3.4e38
for n below about 7.7e-10 with the Float32 floor (about 2e-9 with σ = 1e-40). The exact value
is out of Float32's range there, so a Float32 v2sigma2 at those points is −Inf whether it is
evaluated in Float32 or in Float64 and rounded once; `_float32_max_order` does not change that,
and tests treat these points as values whose exact result exceeds floatmax(Float32), as the
design does at order 3. The other order-2 outputs at the floor stay in range (n = 1e-14:
v2rhosigma = −1.0e30, v2rho2 = −6.4e8). Whether a Float32 evaluation overflows in an
intermediate at densities above 7.7e-10 is not checked; the implementer measures it and sets
`_float32_max_order` from that.

### Libxc behavior (information; checked against Libxc 7.0.0 outputs)

- Rule 1: restricted n = 0.999e-15 gives zk = vrho = vsigma = 0; n = 1.0e-15 (σ = 1e-35)
  gives zk = 0.0010168613945294237 (positive: the gradient term dominates). Restricted
  n = 1.0e-15, σ = 0 gives zk = −6.7771033103075105e-6, which is (E1) at n itself with σ at the
  floor (no per-channel raise in the restricted case). Polarized (0.5e-15, 0.4999e-15) gives
  zero; (0.5e-15, 0.5e-15) does not.
- Rule 2: polarized (0.01, 0), (0.01, 0.5e-15) and (0.01, 1e-15) with σ = (1e-4, 0, 0) give
  identical outputs (zk = −0.011417642110552002, vrho_β = −0.13614111814172844,
  v2rho2_ββ = 1.7549140337750182e9); (0.01, 1.5e-15) differs. (0.5e-15, 0.5e-15) and
  (0.6e-15, 0.6e-15) with σ = 0 give the same zk = −8.539766833851508e-6: both channels raised.
  The gradient outputs at a raised channel are not zeroed or altered: at (0.01, n_β),
  σ = (1e-2, 0, σ_floor), n_β ∈ {0, 0.5e-15, 1e-15} give identical
  vsigma = (−0.019247733024050237, −0.038495466048100474, −0.019247733024050237),
  v2rhosigma α×(−3.9440896089017974, −7.888179217803595, −3.9440896089017974),
  β×(−5.54806735745216, −11.09613471490432, −5.54806735745216), and
  v2sigma2 = (2.650361589232722, 5.300723178465444, 2.650361589232722, 10.601446356930888,
  5.300723178465444, 2.650361589232722). BigFloat (E1)–(E6) at the raised densities gives
  vsigma_αα = −0.019247733024050247, v2rhosigma_α,αα = −3.9440896089017947,
  v2rhosigma_β,αα = −5.548067357450317, v2sigma2_αα,αα = 2.6503615892327255 (relative
  differences ≤ 1.3e-15), and the σ_αβ entries are 2× (vsigma, v2rhosigma) and 2× or 4×
  (v2sigma2) the σ_αα ones, as the dependence on σ_tot alone requires.
- Rule 3: restricted n = 1e-11 with σ ∈ {0, 0.5, 1.0} × 1e-40 gives identical outputs
  (zk = −0.00013985330759581474, vsigma = 7.737864930956975e11,
  v2sigma2 = −1.9279811136553847e44); 1.5e-40 differs; with σ_thr² here denoting Libxc's floor
  1.0000000000000054e-40 (rule 3), σ = 0.999 σ_thr² and σ_thr² agree and
  1.001 σ_thr² differs. Polarized n = (0.05, 0.05): σ = (0, 0, 0) and (σ_thr², 0, σ_thr²) give
  the same v2sigma2_αα,αα = −1.3632885798527912e19, equal to restricted n = 0.1 at
  σ = 2σ_thr², so each of σ_αα, σ_ββ is floored and σ_tot = 2σ_thr² there.
- Rule 4 and Libxc's accuracy near full polarization. Libxc forms 1 − ζ from the rounded ζ,
  so its relative error in 1 − ζ is about eps/(1 − ζ), and its decision u₋ < ε_ζ is taken on
  the rounded value. Measured with n_β = 0 (raised to 1e-15) and σ = (1e-2, 0, 0):
  - n_α = 5 and 9 (exact u₋ above ε_ζ): Libxc's v2rho2_ββ = 4.678109192125738e8 and
    3.353907406003589e8; the BigFloat values with u₋ = 2n_β/n_r are 5.015841923268869e8 and
    4.3925198630299187e8 (relative errors 6.7 % and 24 %). vrho_β: Libxc
−0.3065753747466025 and −0.3261921467810503, BigFloat −0.30657542811738675 and
−0.32619233707710726 (relative errors 1.7e-7 and 5.8e-7).
    At (0.01, 0) the error of v2rho2_ββ is 5.3e-4 (BigFloat 1.753978797021134e9).
  - n_α = 9.1 (exact u₋ = 2.198e-16 < ε_ζ, rule 4 replaces the factors): BigFloat under the
    rule gives v2rho2_ββ = 0.0031540792251060095; Libxc gives 3.320924159570538e8 (it keeps
    the factor, its rounded 1 − ζ being ≥ ε_ζ).
  - Libxc switches to the replaced factor irregularly between n_α ≈ 10.5 and ≈ 16 (measured
    on a 0.01 grid of n_α: the switch toggles dozens of times), and for n_α ≳ 16 always.
  - n_α = 20, 100, 1000 (both forms below ε_ζ): Libxc agrees with BigFloat under rule 4 to
    ≤ 2.6e-15 in vrho_β and v2rho2_ββ (e.g. n_α = 100: vrho_β = −0.4107289050872864,
    v2rho2_ββ = 4.825257958523852e-4). This confirms that the replaced factor contributes no
    derivative and that the unreplaced u₊ factor keeps its derivative.
  - Without a raised channel the same disagreement occurs where the exact u₋ = 2n_β/n is
    just below ε_ζ: with σ = (1e-2, 0, 1e-40) and u₋ stepped by 0.001 ε_ζ from 0.3 ε_ζ to
    1.3 ε_ζ, Libxc switches once to the replaced factor, at u₋ = 0.513 ε_ζ for n_α = 1000 and
    at 0.641 ε_ζ for n_α = 100; between that point and ε_ζ PureXC replaces and Libxc keeps.
  The oracle comparison excludes polarized points with a raised channel and n_r in
  [2e-15/ε_ζ · (1 − 1e-3), 20], and unraised polarized points with u₋ (or u₊) in
  [0.45 ε_ζ, (1 + 1e-3) ε_ζ] (the same band in terms of u₋: n_r = 20 gives u₋ = 0.45 ε_ζ).
  Every switch measured above lies inside it; that the band holds at other densities is not
  checked beyond these points. Libxc's error against BigFloat is recorded at raised-channel
  points below the band.
- σ_αβ clamp (Libxc only): after rule 3 Libxc clamps σ_αβ to [−(σ_αα + σ_ββ)/2,
  +(σ_αα + σ_ββ)/2]. Measured at (0.1, 0.05), σ_αα = 1e-2, σ_ββ = 1e-4: σ_αβ = 0.006 gives the
  same zk as 0.00505 (−0.04849524083052877), −0.006 the same as −0.00505
  (−0.05378099201083706); 9e-4 and 2e-3 are used as given. PureXC throws for
  |σ_αβ| > √σ_αα · √σ_ββ · (1 + 8·eps) instead (domain paragraph).
- σ_tot = 0 (rule 5): n = (0.05, 0.05), σ = (1e-4, −1e-4, 1e-4) gives zk = −0.05343959008305953,
  vsigma_αα = 0.08895894153329374 (the σ → 0 limit, finite) and v2sigma2_αα,αα = −Inf; the
  same at σ = (σ_thr², −σ_thr², σ_thr²). σ_αβ = −0.99e-4 gives −135.58791532987675.

### Limits

- σ → 0: e → n ε_c^{PZ} + C σ_tot/(d n^{4/3}) − f̃_P C(∞) σ_tot^{3/2}/(d n^{5/2}) + …;
  ∂e/∂σ is finite, ∂²e/∂σ² ∝ −σ_tot^{−1/2} → −∞. Values at σ below the floor are those at
  the floor (rules 3, 5).
- σ → ∞ at fixed n: exp(−Φ) decays like exp(−const·√σ), so the gradient term and its
  derivatives → 0 (measured n = 1e-3, σ = 1e-2: vsigma = −1.3227852365840871e-31).
- **Large Φ: underflow of exp(−Φ) and the per-entry rule.** Write the gradient term as
  T = σ_tot K exp(−Φ), K = C(n)/(d n^{4/3}), and L = ln T = ln σ_tot + ln C − ln d −
  (4/3) ln n − Φ. The entries that T carries alone are vsigma, v2rhosigma and v2sigma2 (in zk,
  vrho and v2rho2 it is negligible beside the PZ part at large Φ). Each is T times a polynomial
  in the derivatives of L, whose factors 1/σ_tot make the entry larger than T where σ_tot is
  small (restricted: vsigma = T (1 − Φ/2)/σ, v2sigma2 = T (Φ²/4 − 3Φ/4)/σ², section 4). Facts:
  exp(−Φ) is below floatmin for Φ > 708.40 (Float64) and Φ > 87.34 (Float32), and is 0 for
  Φ > 745.13 and Φ > 103.97; the product σ_tot·K·exp(−Φ) then loses the term although T, and
  more often the σ entries, are normal numbers. The per-entry rule of the design applies to every
  entry whose exact value lies in [floatmin, floatmax] of the result type, so the term is
  evaluated as follows (each form is the same function):
  1. Φ ≤ 50: T = σ_tot · K · exp(−Φ), as in (E1).
  2. Φ > 50: T = 2^{−M} exp(L + M ln 2), with L formed as the sum above (ln σ_tot of the σ_tot
     raised by rule 5, which is positive) and M ≥ 0 an integer, M = 0 whenever L lies inside
     the domain of the exponential used (|x| ≤ 700 in Float64 and |x| ≤ 85 in Float32 for
     PureTaylor's `fast_exp`), otherwise chosen so that L + M ln 2 lies inside it. The factor
     2^{−M} is exact and is applied to each derivative entry of the term after its series
     coefficients are converted to derivatives and before the entry is added to the PZ part:
     a series whose value is T has every coefficient proportional to T, so the series of T
     itself is 0 wherever T < floatmin, even where its derivative entries are normal (point A
     below).
  Reason for the split at Φ = 50: in form 2 the second series coefficient of exp(L) is
  T·(L₂ + L₁²/2) with L₁ ∝ (1 − Φ/2) and L₂ ∝ (Φ/8 − 1/2) from ln σ_tot and Φ; the two parts
  have the same sign for Φ ≥ 4, but as Φ → 0 they are −1/2 and +1/2 and cancel, which form 1
  avoids (section 4, "Forms required for accuracy"). At Φ = 50 the coefficients L_k of orders
  k ≤ 10 are dominated by the Φ part by a factor of at least 4.64 (the ln σ_tot part has the
  opposite sign), so they lose at most a factor 1.55 to cancellation; exp(−50) = 1.9e-22 is
  normal in Float32 and inside both exponential domains, so form 1 needs no scaling.
  Test points (restricted; 1024-bit BigFloat of (E1)–(E6), σ-entries by central differences of
  T alone, step 1e-70 relative):
  - A, Float64: n = 1.0e-14, σ = 5.05550659631582e-27 (Φ = 747.000000, s = 5.3e4). In Float64
    exp(−Φ) = 0 and T = e^{−770.96} is below floatmin, but vsigma = −1.1009093630769286e-306,
    v2rhosigma = −9.5668748417946e-290 and v2sigma2 = 8.122582907838677e-278 are normal;
    zk = −1.4550661477188714e-5, vrho = −1.9356081466151556e-5, v2rho2 = −6.385019617074702e8
    (the PZ part). A Float64 evaluation of the closed forms of section 4 gives vsigma = −0.0
    and v2sigma2 = 0.0 with exp(−Φ) as written, and −1.1009093630769101e-306 and
    8.12258290783854e-278 (relative errors 1.7e-14) with exp(ln K − Φ); that check covers the
    exponent form, not the 2^{−M} scaling of a Taylor evaluation, which the implementation's
    test at this point covers.
  - B, Float64: n = 0.01, σ = 240.34589001480677 (Φ = 704.000000): exp(−Φ) = 1.806e-306 is
    normal but outside |x| ≤ 700; L = −697.94. T = 7.770e-304, vsigma = −1.134694836380258e-303,
    v2rhosigma = −9.65194057838652e-299, v2sigma2 = 1.6594567878347273e-303;
    zk = −0.03798065641004775, vrho = −0.044243177290180805, v2rho2 = −0.6743334520563177.
  - C, Float32: n = 1.0f-6 (9.999999974752427e-7 exactly), σ = 4.1383055f-10
    (4.1383055315868944e-10 exactly; Φ = 95.000001): exp(−Φ) = 5.5e-42 is subnormal in Float32
    and T = 3.977e-46 is below floatmin(Float32), while vsigma = −4.468952731380406e-35,
    v2rhosigma = −4.950339048706132e-27 and v2sigma2 = 5.0743650193092994e-24 are normal in
    Float32; zk = −0.004747230603684841, vrho = −0.006057958304098157,
    v2rho2 = −1634.0939033157792. In Float32 the closed form with exp(−Φ) as written gives
    vsigma with relative error 7.5e-6 (the subnormal exp(−Φ) keeps 17 bits), and with
    exp(ln K − Φ) 9.3e-7, which is the rounding of the exponent: form 2 has a relative error of
    about |L|·eps from the rounding of L, about 1.6e-13 in Float64 and 1e-5 at most in Float32,
    a cause the Float32 bound states.
- n → 0 at fixed s-like ratio: r_s → ∞, C → a + 10⁻⁴/r_s + O(r_s⁻²) → a; the 10⁴ β r_s³ term
  dominates the denominator (r_s ≈ 6.2e4 at n = 1e-15, 10⁴ β r_s³ ≈ 1.8e13, finite in
  Float32).
- ζ → ±1: d involves u∓^{5/3}, so first ζ-derivatives are finite and second ones diverge like
  u∓^{−1/3}; f(ζ) of PZ diverges like u∓^{−2/3} at second order. Finite values exist only through
  rules 2 and 4.
- r_s = 1: e and its derivatives jump (PZ branches, `lda/lda_c_pz.md`). Finite-difference
  checks must not straddle r_s = 1.

## 8. Known misprints and ambiguities

- Primary paper not read: [P86] and [P86-E] could not be obtained, so the formula rests on two
  secondary sources ([MOLPRO], [KRS]) and on Libxc's outputs, which agree with it to ≤ 1.4e-12
  at orders 0–2. What [P86-E] corrects is not checked. The unread paper affects provenance
  only (equation numbers): the formula, constants and thresholds an implementation needs are
  fully determined by sections 4, 5 and 7 and the measured Libxc agreement of section 9, so no
  "not checked" item in this spec blocks implementation. Obtaining [P86] and [P86-E] (library
  access) stays open for the coordinator; since Libxc 132 is the oracle, the erratum's content
  does not affect parity.
- [KRS] writes Φ = −0.0008129/C · (dρ/dr) ρ^{−7/6} with the signed radial derivative dρ/dr
  of the spherical atomic densities it treats, which is negative for a decaying density. With
  |∇n| = −dρ/dr this Φ equals (E3) and is positive; it is a sign convention for radial
  densities, not a misprint. Resolved: Φ = f̃_P (C(∞)/C) √σ_tot / n^{7/6} > 0 as in (E3)
  ([MOLPRO]; Libxc outputs). [KRS] also writes the gradient term per electron with
  ρ^{−7/3}; per volume this is ρ^{−4/3}, as (E1).
- Local part: [MOLPRO] (title "Gradient correction to VWN") pairs the gradient term with VWN;
  [KRS] and Libxc 132 pair it with PZ81. Resolved for Libxc 132: PZ81 with the [PZ] constants
  (checked against Libxc: the formula with `lda_c_pz` matches to ≤ 1.4e-12).
- f̃: 1.745 · 0.11 (Libxc 132) versus (9π)^{1/6} · 0.11 (Libxc 217). Resolved: 1.745 for 132.
- Branch at r_s = 1: as `lda/lda_c_pz.md` (r_s ≥ 1 uses the low-density form; checked against
  Libxc).

## 9. Libxc oracle

- Identifier `gga_c_p86` (number 132), Libxc 7.0.0 through Libxc.jl, `n_spin = 1` and `2`.
- Name "Perdew 86". Flags: exc, vxc, fxc, enforce_fhc, dim3. Supported derivatives [0, 1, 2].
  References listed: Perdew, Phys. Rev. B 33, 8822 (1986) (Libxc.jl shows this one; the
  erratum 34, 7406 is the second, checked against Libxc).
- External parameters reported by the API (name = default, description): `_malpha` =
  0.023266 ("alpha in eq 6"), `_mbeta` = 7.389e-6 ("beta in eq 6"), `_mgamma` = 8.723 ("gamma
  in eq 6"), `_mdelta` = 0.472 ("delta in eq 6"), `_aa` = 0.001667 ("linear parameter in
  eq 6"), `_bb` = 0.002568 ("constant in the numerator in eq 6"), `_ftilde` = 0.19195
  ("constant in eq 9"). The PZ81 constants are not exposed as parameters of 132.
- Thresholds reported by the API: dens_threshold 1.0e-15, sigma_threshold
  1.0000000000000027e-20, zeta_threshold 2.220446049250313e-16.

Agreement of (E1)–(E6), evaluated in 600-bit BigFloat (derivatives by BigFloat central
differences), with Libxc in Float64 (orders 0–2, n log-spaced over [1e-6, 1e3] (19 points),
points within 5 % of r_s = 1 skipped, s ∈ {0, 0.01, 0.3, 1, 3, 10} where s is the exchange
reduced gradient |∇n|/(2 k_F n), ζ ∈ {0, 0.25, −0.6, 0.95}, σ_αβ = ½ √(σ_αα σ_ββ)): largest
relative difference, restricted: 3.2e-15 (zk), 4.4e-14 (vrho), 6.0e-15 (vsigma), 3.5e-14
(v2rho2), 1.1e-14 (v2rhosigma), 6.9e-15 (v2sigma2); polarized: 4.3e-14, 1.4e-13, 7.3e-15,
1.4e-12, 3.1e-14, 5.0e-13. The largest (polarized v2rho2) is at n = 0.1, s = 3, ζ = −0.6 on
the component v2rho2_αα = 3.02336e-4, which is small against its terms (conditioning).

Extreme densities, beyond that grid and covering the design's range [1e-10, 1e3]: (E1)–(E6) in
1024-bit BigFloat against Libxc, orders 0–2, restricted n ∈ {1e-14, 1e-12, 1e-10, 1e-8} ×
s ∈ {σ at the floor, 1e-3, 0.1, 1, 10} and n ∈ {1e2, 1e3, 1e4} × s ∈ {1e-3, 1, 10}: all outputs
agree to ≤ 5.2e-14 (worst v2rhosigma at n = 1e-10, s = 10; 2.0e-14 in v2rho2 at n = 1e3, s = 1;
typically 1e-16). Polarized n ∈ {1e-12, 1e-10}, ζ ∈ {0.25, 0.95, 0.999}, s ∈ {1e-3, 1, 10},
σ = (0.6, 0.15, 0.1) σ_tot, at the points with no raised channel: ≤ 9.8e-14 (v2rho2 at
ζ = 0.999, n = 1e-10). The BigFloat reference applies rules 2, 3 and 5 (and 4) before
comparing: points with a raised channel or a σ below the floor agree only then (below
n ≈ 1e-13 the ζ = 0.95 and 0.999 points have n_β < n_thr; measured without rule 2 in the
reference, they differ by up to order 1, and restricted n = 1e-14, s = 1e-3, whose σ =
1.8e-42 is below the floor, differs by 0.87 in v2sigma2 without rule 3). The test grid is the
design's: n log-spaced over [1e-10, 1e3] (131 points), each point labeled above or below the
thresholds, with the exclusions of section 7.

Reference values (Libxc 7.0.0, Float64; last column: largest relative difference of the
BigFloat evaluation from the Libxc values in the row, over all outputs listed):

| input | zk; vrho; vsigma | v2rho2; v2rhosigma; v2sigma2 | rel. diff |
|---|---|---|---|
| n = 1.0e-6, σ = 1.0e-14 | −0.0036560018652722487; −0.006876876227512578; 83642.94975916007 | −902.2547604096553; −3.238278333545902e10; −3.2270386544338514e18 | 3.2e-15 |
| n = 0.001, σ = 0.01 | −0.025005757988169952; −0.029955725522331594; −1.3227852365840871e-31 | −5.579795873131584; −1.2744956827240438e-26; 5.106415950134035e-28 | 7.6e-15 |
| n = 0.01, σ = 0.001 | 0.0046027631709447195; −0.024995458072530764; 0.12008533526580045 | −10.888573771545207; 42.4792113048975; −239.09567503551966 | 1.4e-15 |
| n = 0.1, σ = 0.05 | −0.03012982375229671; −0.07331164400538906; 0.03155780306755878 | −0.08790998244519041; 0.004859291848729779; −0.3545297203022999 | 5.5e-14 |
| n = 1.0, σ = 0.5 | −0.0687869639222926; −0.08098310113018435; 0.003450712278794273 | −0.004440907686687756; −0.0037349589614856663; −0.0007188584365880001 | 1.0e-15 |
| n = 100.0, σ = 1.0e4 | −0.1118340214776186; −0.12347656793089794; 8.066617616524774e-6 | −7.715761326509538e-5; −9.497937988353777e-8; −5.4180054817979074e-11 | 4.0e-16 |

Polarized (zk; vrho_α, vrho_β; vsigma_αα, vsigma_αβ, vsigma_ββ):

| input (n_α, n_β), (σ_αα, σ_αβ, σ_ββ) | values | rel. diff |
|---|---|---|
| (0.3, 0.1), (0.02, 0.005, 0.01) | −0.055705858829505094; −0.05189931581916574, −0.10476334282998667; 0.011274460621648124, 0.022548921243296247, 0.011274460621648124 | 4.6e-16 |
| (1.0, 0.001), (0.5, 1e-4, 1e-6) | −0.036244206953500266; −0.04352454992887064, −0.23497031430189935; 0.0027380218980739856, 0.005476043796147971, 0.0027380218980739856 | 2.6e-15 |
| (0.02, 0.01), (1e-3, −2e-4, 5e-4) | −0.032850289110934655; −0.05101350057879255, −0.07188705272137648; 0.22361167705790555, 0.4472233541158111, 0.22361167705790555 | 2.2e-16 |
