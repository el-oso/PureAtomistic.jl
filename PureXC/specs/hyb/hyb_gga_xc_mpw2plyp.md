# hyb_gga_xc_mpw2plyp: mPW2PLYP double-hybrid exchange-correlation

## 1. Identifier

- PureXC name `hyb_gga_xc_mpw2plyp`. **Libxc 7.0.0 has no identifier for this functional**:
  there is no mPW2PLYP entry in the public header `xc_funcs.h`,
  `Libxc.Functional(:hyb_gga_xc_mpw2plyp)` fails with "Functional hyb_gga_xc_mpw2plyp is not
  known", and none of the 679 names `Libxc.available_functionals()` returns is a double hybrid
  (checked against Libxc; probe "ids", section 9). The file name follows the pattern of the
  Libxc identifiers of the other hybrid specs; it is PureXC's choice, not a Libxc name.
- Family: double-hybrid GGA. The density-functional part, the only part PureXC evaluates, is a
  GGA. Kind exchange-correlation.
- A composite of the same form as `hyb/hyb_gga_xc_b2plyp.md`, with modified Perdew–Wang (mPW)
  exchange of Adamo and Barone in place of Becke 88 and its own two fractions. The semilocal
  parts have their own specs (section 6).
- Spin cases: spin-restricted (inputs n, σ) and spin-polarized (inputs n_α, n_β, σ_αα, σ_αβ,
  σ_ββ).
- Use: the `mpw2plyp` method of the quantum_engine program (quantum-engine-julia
  `specs/05-dft.md`, method table). That program evaluates B88 exchange for this method, which
  is not mPW2PLYP; this spec defines mPW2PLYP (section 8).

## 2. References

- [SG06] T. Schwabe, S. Grimme, Phys. Chem. Chem. Phys. 8, 4398 (2006), doi:10.1039/b608478h.
  Defines mPW2PLYP. **The article was not read**: the publisher refused access (HTTP 403) and
  no open copy was found (Semantic Scholar reports it closed). Read: its abstract (PubMed
  17001405): "The B2-PLYP functional and the new mPW2-PLYP approach with a modified exchange
  part give by far the lowest MAD over the whole G3/05 set ever reported for a DFT method". The
  abstract gives neither the form nor the parameters, so the equation numbers of [SG06] are
  **not checked**.
- [STS11] K. Sharkas, J. Toulouse, A. Savin, J. Chem. Phys. 134, 064113 (2011),
  doi:10.1063/1.3544215; read in its arXiv version, arXiv:1012.5823. Eq. (1) is the
  two-parameter double hybrid (E1); the text after it: "The mPW2-PLYP double-hybrid
  approximation [8] uses the modified Perdew-Wang (mPW) exchange functional [9], and has very
  similar optimized parameters ax = 0.55 and ac = 0.25", with [8] = [SG06] and [9] = C. Adamo,
  V. Barone, J. Chem. Phys. 108, 664 (1998). [STS11] names only the exchange as differing from
  B2PLYP; that the correlation is LYP, as in B2PLYP, is **not stated in any text read**. It is
  what the name ("PLYP", as in B2-PLYP) and the abstract of [SG06] ("a modified exchange part")
  indicate, and what the quantum_engine program uses (Libxc 131). Not checked against [SG06];
  resolved in section 8.
- Secondary sources read for this spec, none of which states the correlation functional of
  mPW2-PLYP in words (searched for "mPW2" in each full text):
  - [FV20] A. Förster, L. Visscher, J. Comput. Chem. 41, 1660 (2020), doi:10.1002/jcc.26209
    (open access, Europe PMC full text). Table 1 lists mPW2-PLYP (their ref. 50 = [SG06]) with
    HF exchange 0.55 and MP2 correlation 0.25, the same fraction for the opposite-spin and
    same-spin parts. Sec. 3.4.5: "With the exception of mPW2‐PLYP‐D4, the best eight DHs
    contain B88 exchange and LYP correlation", which separates mPW2-PLYP from the B88-based
    ones by its exchange but does not say that its correlation is LYP.
  - [F12] E. Fromager, arXiv:1109.1485v2, Table I: mPW2-PLYP with a_x = 0.55, a_c = 0.25.
  - [STMC14] K. Sharkas, J. Toulouse, L. Maschio, B. Civalleri, arXiv:1407.1011v1, Sec. III:
    "mPW2-PLYP (ax = 0.55, ac = 0.25)".
  - [MS20] and [T21] (above) do not mention mPW2-PLYP. Goerigk and Grimme, WIREs Comput. Mol.
    Sci. 4, 576 (2014), was not obtained.

  These give a_x = 0.55 and c = 0.25 from three further sources.
- [T21] J. Toulouse, arXiv:2103.02645v2 (2022), Sec. 5.1, Eqs. (5.1)–(5.2). Read; the form and
  the MP2 expression, as in `hyb/hyb_gga_xc_b2plyp.md`.
- Component references (mPW91 of Adamo and Barone, LYP) are in the component specs.

## 3. Variables and units

As `hyb/hyb_gga_xc_b2plyp.md`, section 3, with e_mpw91 (energy per volume of the component
`gga_x_mpw91`, hartree bohr⁻³) in place of e_b88. The output layout is the same.

## 4. Equations

(E1) The two-parameter double hybrid, [STS11] Eq. (1), [T21] Eq. (5.1) (paper; [SG06]'s own
equation number not checked):

    E_xc^mPW2PLYP = a_x E_x^HF + (1 − a_x) E_x^mPW + (1 − c) E_c^LYP + c E_c^PT2

E_x^mPW is the full mPW91 exchange functional of Adamo and Barone (local spin-density exchange
times its enhancement factor), `gga/gga_x_mpw91.md`; E_c^LYP is the full LYP correlation,
`gga/gga_c_lyp.md`. There is no separate LDA term.

(E2) Semilocal energy per volume, pointwise, for both spin cases:

    e = w₁ e_mpw91 + w₂ e_lyp,   w₁ = 1 − a_x,   w₂ = 1 − c

each component evaluated at the same inputs by its own spec, including its own thresholds
(section 7). With the values of section 5, w₁ = 0.45 and w₂ = 0.75.

(E3) Every output, at every order, is the same weighted sum of the components' outputs, by
linearity, as `hyb/hyb_gga_xc_b2plyp.md` (E3). Derivatives are taken by automatic
differentiation of each component's formula as its spec writes it; the composite adds no
formula of its own, so the accuracy at the extremes is that of the components' forms.

(E4) The exact-exchange term a_x E_x^HF is not part of e or of any output; the caller adds it,
reading a_x from the functional. No range separation.

(E5) The PT2 term c E_c^PT2 is not part of e or of any output and does not enter the
self-consistent step; it is the MP2 expression of `hyb/hyb_gga_xc_b2plyp.md` (E5), evaluated
once with the converged Kohn–Sham orbitals and eigenvalues ([STS11], text after Eq. (1)), with
the same weight c on its same-spin and opposite-spin parts. Whether [SG06] correlates the core
orbitals is **not checked** ([SG06] not read).

## 5. Constants

| constant | value | source | status |
|---|---|---|---|
| a_x | 0.55 | [STS11] after Eq. (1); [FV20] Table 1; [F12] Table I; [STMC14] Sec. III | paper (secondary; [SG06] not read) |
| c | 0.25 | [STS11] after Eq. (1) ("ac = 0.25"); [FV20] Table 1; [F12] Table I; [STMC14] Sec. III | paper (secondary; [SG06] not read) |
| w₁ = 1 − a_x | 0.45 | (E2) | paper (derived) |
| w₂ = 1 − c | 0.75 | (E2) | paper (derived) |
| PT2 same-spin and opposite-spin weights | both c = 0.25 | (E1) with [T21] Eq. (5.2) | paper |

The weights are functions of (a_x, c). In Float64, 1 − 0.55 evaluates to 0.44999999999999996,
one unit in the last place below the double nearest 0.45 (measured in Julia); 1 − 0.25 is 0.75
exactly. The difference is below the rounding of the outputs. PureXC computes w₁ from a_x, so
that a parameter gradient with respect to a_x sees the dependence; the reference values of
section 9 use the decimal 0.45.

The constants of each component are in its spec (section 6).

## 6. Building blocks

- `gga/gga_x_mpw91.md`: mPW91 exchange of Adamo and Barone, e_mpw91, weight w₁ = 0.45, at that
  spec's default parameters (b = 0.00426, exponent d = 3.72, the values Libxc reports as `_bt`,
  `_expo`, with `_alpha` = 100; section 8 for the variant question).
- `gga/gga_c_lyp.md`: LYP correlation e_lyp, weight w₂ = 0.75.

Facts about the composite that its implementation has to carry:

1. **Family.** Both components are GGAs; the composite has family GGA for its semilocal part.
2. **Two orbital-dependent fractions.** a_x = 0.55 and c = 0.25 are parameters of the
   functional, in its number type, and are both reported to the caller.
3. **Semilocal outputs only.** Neither a_x E_x^HF nor c E_c^PT2 is included in any output.
4. **Kind.** Exchange-correlation.

## 7. Domain, thresholds and limits

Domain: the union of the components' domains: n_α, n_β ≥ 0, σ_αα, σ_ββ ≥ 0, σ ≥ 0. Negative
density or σ, NaN or Inf is a caller error (design: throws), as is σ_αβ² > σ_αα σ_ββ beyond a
rounding bound.

### PureXC rule

1. The composite has no threshold of its own. Each component applies the thresholds rule of its
   own spec, with its own defaults: density threshold 1e-15 and σ threshold
   1.0000000000000027e-20 for `gga_x_mpw91`; 1e-14 and 2.1544346900318888e-19 for `gga_c_lyp`.
   The composite output is the weighted sum (E3) of the component outputs so obtained.
2. At a density where one component is cut off and the other is not (restricted
   2e-15 < n < 1e-14: LYP zero, mPW91 not), the composite is the weighted remaining component.
   mPW91 applies the density threshold per spin channel, n_σ = n/2, so it is zero for
   restricted n ≤ 2 × 1e-15 = 2e-15, and there the composite is zero. Libxc 7.0.0
   (σ = 1e-30): `gga_x_mpw91` zk = vrho = 0 at n = 1e-15 and 2e-15, zk = −3.28e-10 at
   n = 2.0000001e-15; `gga_c_lyp` zk = 0 at n = 9.9e-15, zk = −3.04e-6 at n = 1e-14 (probe
   "thresholds"; checked against Libxc).
   This is how Libxc 7.0.0 sums its own composites (`hyb/hyb_gga_xc_b3lyp.md`, section 7);
   Libxc has no mPW2PLYP to check it on.

### Limits

- Every limit of a component carries over with its weight. As a spin channel empties, the
  second derivatives diverge as those of mPW91 exchange do (`gga/gga_x_mpw91.md`). The
  large-gradient and small-x_σ behavior of Libxc's mPW91 that `gga/gga_x_mpw91.md` records
  (sections 7 and 9 there) carries over with weight 0.45, and the near-full-polarization
  behavior of Libxc's LYP that `gga/gga_c_lyp.md` records (section 7 there) with weight 0.75.
- Cancellation between the components, measured as the sum of the magnitudes of the two
  weighted terms over the magnitude of the result at the four restricted points of section 9
  (probe "cancellation"): vsigma 1, 8.38, 1.23, 1.08; v2rhosigma 1, 1, 1.24, 1.07; zk at most
  1.22; vrho, v2rho2 and v2sigma2 1. At n = 0.01, σ = 1e-3, vsigma = 0.45 × (−0.4667474) +
  0.75 × 0.3559820 = 0.0569502.

## 8. Known misprints and ambiguities

- **Which mPW parametrization.** [STS11] names the exchange of [SG06] as Adamo and Barone's mPW
  (their [9]); the parameter values of mPW91, and the 3.72 or 3.73 exponent question, are
  settled in `gga/gga_x_mpw91.md` (Libxc 7.0.0 reports b = 0.00426, d = 3.72). Which values
  [SG06]'s own calculations used is **not checked** ([SG06] not read). Libxc's public API shows
  that Libxc builds its own mPW hybrids from `gga_x_mpw91` at those defaults: `hyb_gga_xc_mpw1lyp`
  (483) reports components 119 (`gga_x_mpw91`) and 131 (`gga_c_lyp`) with weights 0.75 and 1.0
  and exx_coefficient 0.25, and its zk, vrho and vsigma equal 0.75 × `gga_x_mpw91` +
  1.0 × `gga_c_lyp` with zero difference at the four restricted points of section 9 (checked
  against Libxc; probe "mpw-hybrid"). Resolved: this spec uses `gga/gga_x_mpw91.md` at its
  defaults.
- **Which correlation functional.** No text read states it ([SG06] not read; [STS11], [FV20],
  [F12] and [STMC14] name only the exchange or only the fractions, section 2). Every indication
  points to LYP: the name ("PLYP" as in B2-PLYP, whose correlation is LYP by [STS11]), the
  abstract of [SG06] (B2-PLYP with "a modified exchange part", so the rest unchanged), [STS11]
  naming the exchange as the only difference from B2-PLYP, and the quantum_engine program
  (Libxc 131). Resolved: the correlation is LYP, `gga/gga_c_lyp.md`, with weight 1 − c. This is
  a decision of this spec, recorded with its basis, and it does **not** block implementation:
  sections 4–7 and 9 determine the functional fully. Reading [SG06] (library access) stays open
  for the coordinator as provenance.
- **The quantum_engine program's mPW2PLYP (information, not part of the functional).** The
  program's method table (quantum-engine-julia `specs/05-dft.md`) lists mpw2plyp as Libxc 106 +
  131 (B88 + LYP), "oracle uses B88, not mPW", with exx 0.55 and c_MP2 0.25; its Rust source
  (`quantum_engine/src/engine/config.rs`, `resolve_xc_method`, and the same in
  `src/scf/scf_cycle.rs` and `src/gui/runner.rs`) gives `id_x: 106`. That is incorrect:
  mPW2PLYP's exchange is mPW91 (119), not B88 (106). In addition, as for B2PLYP
  (`hyb/hyb_gga_xc_b2plyp.md`, section 8), `src/dft/vxc.rs` adds the correlation component with
  weight 1 instead of 1 − c = 0.75, and `src/engine/electronic.rs` adds 0.25 times the full MP2
  correlation afterwards. Measured with Libxc's components at the restricted points of
  section 9 (probe "program"):
  - B88 in place of mPW91 alone (weights 0.45, 0.75 kept): zk differs by 0.38%, 2.1%, 0.044%,
    0.016% and vsigma by 6.3%, 65%, 6.7%, 77% at n = 1e-6, 0.01, 1, 100.
  - The program's whole semilocal part (0.45 B88 + 1.0 LYP): zk by 6.6%, 1.6%, 3.2%, 0.99%;
    vrho by 6.7%, 7.4%, 2.8%, 0.75%; vsigma by 6.3%, 91%, 11%, 75%.

  This spec defines (E1)–(E2) with mPW91 and w₂ = 1 − c.

## 9. Libxc oracle

- No Libxc identifier (section 1). Probe "ids" (Libxc 7.0.0, Libxc.jl 0.3.27, Libxc_jll 7.0.0):
  `Libxc.Functional(:hyb_gga_xc_mpw2plyp)` is not known; no mPW2PLYP line in `xc_funcs.h`.
- The oracle is the weighted sum (E3) of Libxc's components `gga_x_mpw91` (119) and
  `gga_c_lyp` (131) with weights 0.45 and 0.75, each at its default parameters and thresholds,
  `n_spin = 1` and `2`.
- Parameters Libxc's public API reports for the components: `gga_x_mpw91` `_bt` = 0.00426
  ("a = 6 bt/X2S"), `_alpha` = 100.0, `_expo` = 3.72; `gga_c_lyp` `_a` = 0.04918, `_b` = 0.132,
  `_c` = 0.2533, `_d` = 0.349.
- Exclusions. The oracle comparison of the composite excludes the union of the exclusions of
  `gga/gga_x_mpw91.md` and `gga/gga_c_lyp.md`, each with the tolerance its spec states:
  mPW91's v2sigma2 at x_σ < 1e-11, its large-s points (s ≳ 1e3) and its weak-channel points
  (|ζ| = 1 − 1e-6 and the like); LYP's near-full-polarization points (orders 0–1 error growing
  like eps/(1 − ζ), and v2rhosigma β-ββ, α-αα for ζ → −1, 1.3e-4 at |ζ| = 1 − 1e-6, which
  fails a flat 1e-6 on correct code). Entries with cancellation (section 7) are compared
  against the sum of the magnitudes of the weighted terms.

Reference values: the weighted sum (E3) of Libxc 7.0.0's component outputs (Float64), with the
decimal weights 0.45 and 0.75 (probe "reference"). Semilocal part only.

| input | zk; vrho; vsigma |
|---|---|
| n = 1.0e-6, σ = 1.0e-14 | −0.0055058633962295645; −0.005359082699421588; −73969.82567577247 |
| n = 0.01, σ = 0.001 | −0.09977156600049722; −0.14544631076749914; 0.056950205142448335 |
| n = 1.0, σ = 0.5 | −0.3686168941822023; −0.48054387573677204; −0.0021912425872529307 |
| n = 100.0, σ = 1.0e4 | −1.5895084653279992; −2.104364717231745; −2.8328629405534986e-6 |
| (n_α, n_β) = (0.3, 0.1), (σ_αα, σ_αβ, σ_ββ) = (0.02, 0.005, 0.01) | −0.286579763507107; −0.3910616231429335, −0.32230735824563167; −0.009770851268097678, 0.004867444820501691, −0.03008034833293652 |
| (1.0, 0.001), (0.5, 1e-4, 1e-6) | −0.4192977595203874; −0.5568988545541795, −0.2624108173487239; −0.001799249449608022, 0.0037164073638692296, −7.427081734260939 |

Restricted second derivatives (v2rho2; v2rhosigma; v2sigma2):

| input | v2rho2; v2rhosigma; v2sigma2 |
|---|---|
| n = 1.0e-6, σ = 1.0e-14 | −1494.605263051019; −1.0351241018128878e10; 4.086662832681141e18 |
| n = 0.01, σ = 0.001 | 7.572672403764558; −47.9315637654595; 156.56981092278755 |
| n = 1.0, σ = 0.5 | −0.15493355152367513; 0.0035002007165169024; −0.0004954701676874905 |
| n = 100.0, σ = 1.0e4 | −0.006878149744178302; 5.263707935405277e-8; −5.72063749478762e-11 |

The first row's v2rhosigma has the opposite sign from B2PLYP's (5.78e9): at n = 1e-6,
σ = 1e-14 Libxc gives v2rhosigma = −2.3002758348621376e10 for `gga_x_mpw91` and
+1.2294701592580233e10 for `gga_x_b88` (LYP: 318.3), so the two exchange functionals differ in
sign there (probe "signs").

Deviation of the reference rows from the exact composite (probe "refdiff"): the same weighted
sums with the components written from `gga/gga_x_mpw91.md` (E2a) and `gga/gga_c_lyp.md`
(E1)/(E3), decimal weights, 1024-bit BigFloat, derivatives by BigFloat central differences;
largest relative difference per row against the Libxc sums above: restricted rows 2.4e-16,
7.7e-16, 1.1e-16, 4.5e-16 (orders 0–1) and 1.1e-14, 1.4e-15, 2.4e-16, 5.0e-16 (order 2, the
1.1e-14 in v2rhosigma at n = 1e-6); polarized rows 4.8e-16 and 1.2e-13. The 1.2e-13 is
vsigma_ββ, mPW91's weak β channel (`gga/gga_x_mpw91.md`, the same 1.2e-13 at this input);
every other entry of that row is within 1.7e-15.
