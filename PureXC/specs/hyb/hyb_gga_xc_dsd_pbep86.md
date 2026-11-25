# hyb_gga_xc_dsd_pbep86: DSD-PBEP86 spin-component-scaled double hybrid

## 1. Identifier

- PureXC name `hyb_gga_xc_dsd_pbep86`. **Libxc 7.0.0 has no identifier for this functional**:
  there is no DSD entry in the public header `xc_funcs.h`,
  `Libxc.Functional(:hyb_gga_xc_dsd_pbep86)` fails with "Functional hyb_gga_xc_dsd_pbep86 is
  not known", and none of the 679 names `Libxc.available_functionals()` returns is a double
  hybrid (checked against Libxc; probe "ids", section 9). The file name follows the pattern of
  the Libxc identifiers of the other hybrid specs; it is PureXC's choice, not a Libxc name.
- Family: double-hybrid GGA, spin-component scaled (DSD: "Dispersion corrected,
  Spin-component scaled, Double Hybrid", [KM11]). The density-functional part, the only part
  PureXC evaluates, is a GGA. Kind exchange-correlation.
- A composite: a weighted sum of PBE exchange and P86 correlation, plus exact exchange,
  opposite-spin and same-spin PT2 correlation with separate weights, and an empirical
  dispersion correction. The last four are not functions of the density at a point and are
  not part of PureXC's outputs (section 4). More than one published parameter set carries the
  name DSD-PBEP86 (section 5); the default is set B, the "final and recommended" set of
  [KM11] (exact-exchange fraction 0.70, c_C = 0.43, c_O = 0.53, c_S = 0.25, with D3BJ).
- Spin cases: spin-restricted (inputs n, σ) and spin-polarized (inputs n_α, n_β, σ_αα, σ_αβ,
  σ_ββ).
- Use: the `dsd-pbep86` method of the quantum_engine program (quantum-engine-julia
  `specs/05-dft.md`, method table: Libxc 101 + 132, exx 0.68, c_MP2 0.46). How that program
  combines the terms differs from (E1); see section 8.

## 2. References

- [KM11] S. Kozuch, J. M. L. Martin, Phys. Chem. Chem. Phys. 13, 20104 (2011),
  doi:10.1039/c1cp22592h. Defines DSD-PBEP86. **Read** (the authors' reprint, pp. 20104–20107).
  Eq. (1) is the DSD form (E1); Table 1 ("Parameters of selected DSD-DFT with different
  functional combinations, including D2 dispersion correction"), column PBE-P86, gives set A of
  section 5; the text on p. 20106 gives "the final and recommended DSD-PBEP86 parameters with
  the D3BJ dispersion scheme", set B. Its electronic supplementary information ("detailed
  theoretical methods, plus guidelines to run DSD-PBEP86 with various software packages") was
  **not read** by the spec writer: the publisher's URL returned HTTP 404. The final review
  reports two program input blocks of that ESI from a search engine's index of it: an ORCA
  block with ScalHFX 0.70, ScalDFX 0.30, ScalGGAC 0.43, ScalLDAC 0.43, Ps 0.53, Pt 0.25 (set B
  of section 5) and a Q-Chem block with X HF 0.68, X PBE 0.32, C P86 0.45, S6 0.29 (set A).
  These are a second source for the fractions of sets A and B; the blocks were not opened by
  the spec writer.
- [KM13] S. Kozuch, J. M. L. Martin, J. Comput. Chem. 34, 2327 (2013), doi:10.1002/jcc.23391.
  The extended study, which reparametrizes DSD-PBEP86. **Not read** (publisher subscription;
  Semantic Scholar reports it closed; not among the authors' open reprints that could be
  opened). Read: its abstract (PubMed 23983204). The values of set C in section 5 are attributed
  to [KM13] by a secondary source; they are **not checked** against [KM13] and are information
  only, not part of the functional, until its tables are read (section 5). Nothing the
  implementation needs depends on [KM13].
- [MS20] J. M. L. Martin, G. Santra, Isr. J. Chem. 60, 787 (2020), doi:10.1002/ijch.201900114;
  read in its arXiv version, arXiv:1911.00857v3. Sec. 2–3: the two-step evaluation (the
  self-consistent step with the semilocal terms and exact exchange, then the post-SCF terms
  with the converged orbitals), the omission of the single-excitations term, and the statement
  that "all codes do implement the same GGA correction but different codes apply it to
  different LDA correlation parametrizations" for P86 (Gaussian by default PZ81, "as Perdew
  himself did in the original P86 paper"; ORCA VWN3, VWN5 or PW92), so that DSD-PBEP86 total
  energies differ slightly between codes.
- [T21] J. Toulouse, arXiv:2103.02645v2 (2022), Eq. (5.2): the MP2 correlation expression, as
  in `hyb/hyb_gga_xc_b2plyp.md` (E5).
- Component references (PBE exchange, P86 correlation, PZ81) are in the component specs.

## 3. Variables and units

Hartree atomic units.

| symbol | meaning | unit |
|---|---|---|
| n_α, n_β, n = n_α + n_β | spin and total densities | bohr⁻³ |
| σ_αα, σ_αβ, σ_ββ; σ | contracted spin-density gradients; restricted ∇n·∇n | bohr⁻⁸ |
| e_pbe_x, e_p86 | energy per volume of the components `gga_x_pbe`, `gga_c_p86` | hartree bohr⁻³ |
| E_x^HF | exact exchange energy of the occupied Kohn–Sham orbitals | hartree |
| E_O, E_S | opposite-spin and same-spin second-order correlation energies (E5) | hartree |
| E_D | empirical dispersion energy (D2 or D3BJ); a function of the nuclear positions | hartree |
| a_x | exact-exchange fraction; the stored parameter | — |
| c_X | fraction of **DFT** exchange, as [KM11] defines it; derived, c_X = 1 − a_x | — |
| c_C | fraction of DFT correlation | — |
| c_O, c_S | fractions of opposite-spin and same-spin PT2 correlation | — |
| s₆ (and a₂ for D3BJ) | dispersion parameters; information only, not fields of the functional (E6) | — (a₂: a length, see (E6)) |
| e | semilocal energy per volume of DSD-PBEP86 | hartree bohr⁻³ |

Note the convention: in [KM11] c_X is the DFT exchange fraction. PureXC stores the
exact-exchange fraction a_x as the parameter of every double hybrid, as
`hyb/hyb_gga_xc_b2plyp.md` and `hyb/hyb_gga_xc_mpw2plyp.md` do (and `hyb/hyb_gga_xc_b3lyp.md`
for its a₀), and derives c_X = 1 − a_x (section 5). The output layout is that of
`hyb/hyb_gga_xc_b2plyp.md`, section 3.

## 4. Equations

(E1) The DSD form, [KM11] Eq. (1) (paper):

    E_xc = c_X E_x^DFT + (1 − c_X) E_x^HF + c_C E_c^DFT + c_O E_O + c_S E_S + s₆ E_D

with E_x^DFT = PBE exchange (`gga/gga_x_pbe.md`) and E_c^DFT = P86 correlation
(`gga/gga_c_p86.md`) for DSD-PBEP86. Unlike B2PLYP, c_C is not tied to the PT2 fractions: "In
non-SCS double hybrids the sum of MP2 and DFT correlation is set to one, while in the DSD-DFT
version this constraint is lifted" ([KM11] p. 20105).

(E2) Semilocal energy per volume, pointwise, for both spin cases:

    e = c_X e_pbe_x + c_C e_p86

each component evaluated at the same inputs by its own spec, including its own thresholds
(section 7). For the default, set B of section 5: e = (1 − 0.70) e_pbe_x + 0.43 e_p86.

(E3) Every output, at every order, is the same weighted sum of the components' outputs, by
linearity, as `hyb/hyb_gga_xc_b2plyp.md` (E3). Derivatives are taken by automatic
differentiation of each component's formula as its spec writes it; the composite adds no
formula of its own, so the accuracy at the extremes (empty spin channel, 1 ± ζ → 0 formed from
the channel densities as `gga/gga_c_p86.md` states, σ → 0) is that of the components' forms.

(E4) The exact-exchange term a_x E_x^HF = (1 − c_X) E_x^HF is not part of e or of any output; the
caller adds it, reading the exact-exchange fraction a_x from the functional. No range separation.

(E5) The PT2 terms c_O E_O + c_S E_S are not part of e or of any output and do not enter the
self-consistent step; they are evaluated once with the converged Kohn–Sham orbitals and
eigenvalues ([KM11] p. 20104: "a perturbational correlation term ('MP2-like') ... in the basis
of the Kohn–Sham orbitals"; [MS20] Sec. 2). With the MP2 expression of [T21] Eq. (5.2)
(`hyb/hyb_gga_xc_b2plyp.md` (E5)) over spin orbitals, E_O is the part with the two electrons of
opposite spin (i, a of spin α and j, b of spin β):

    E_O = −Σ_{i,a∈α} Σ_{j,b∈β} |⟨ij|ab⟩|² / (ε_a + ε_b − ε_i − ε_j)

and E_S = E_αα + E_ββ, with

    E_σσ = −(1/4) Σ_{i,j,a,b∈σ} |⟨ij|ab⟩ − ⟨ij|ba⟩|² / (ε_a + ε_b − ε_i − ε_j)

so that E_O + E_S is the full MP2 expression. (The split is derived from [T21] Eq. (5.2) by
summing over spins; [KM11] describes it as the spin-component-scaled MP2 of its ref. 8,
S. Grimme, J. Chem. Phys. 118, 9095 (2003), not read.) No single-excitations term is added
([MS20]). Whether the core orbitals are correlated is **not checked** (the [KM11] ESI, which
holds its methods, was not read).

(E6) The dispersion term s₆ E_D is not part of e or of any output. It is the D2 correction of
Grimme (J. Comput. Chem. 25, 1463 (2004), [KM11] ref. 9, with "the standard cutoff function
exponent α = 20.0", [KM11] p. 20105) for set A, and the D3 correction with Becke–Johnson damping
(a₁ = 0, s₈ = 0, [KM11] p. 20106) for sets B and C. **The dispersion parameters are
information recorded in this spec, not fields of the functional**: the functional stores and
reports a_x, c_C, c_O and c_S only (section 6), as `hyb/hyb_gga_xc_b3lyp.md` stores only its
fractions, and the quantum_engine program has no dispersion term for this method (section 8).
The dispersion formulas are outside this spec; a dispersion correction, if PureXC ever
provides one, has its own spec under `disp/`, as `disp/wb97x_d_dispersion.md` does for
ωB97X-D. Since a₂ is not used by the functional, its unit is recorded as information: the
final review states that a₂ of D3(BJ) is in bohr per S. Grimme, S. Ehrlich, L. Goerigk,
J. Comput. Chem. 32, 1456 (2011), doi:10.1002/jcc.21759; that paper was not read by the spec
writer.

## 5. Constants

Three parameter sets carry the name. [KM11] prints c_X, the DFT exchange fraction; the
exact-exchange fraction a_x = 1 − c_X is listed beside it, as a decimal.

| set | source | a_x (exact x, stored) | c_X = 1 − a_x (DFT x, as printed) | c_C | c_O | c_S | dispersion | status |
|---|---|---|---|---|---|---|---|---|
| **B (default)** | [KM11] p. 20106, "The final and recommended DSD-PBEP86 parameters with the D3BJ dispersion scheme are cS = 0.25, cO = 0.53, cX = 0.30, cC = 0.43"; second source: the ESI's ORCA block (section 2) | 0.70 | 0.30 | 0.43 | 0.53 | 0.25 | D3BJ, s₆ = 0.418, a₂ = 5.65, a₁ = 0, s₈ = 0 (fitted before the final re-optimization of the DH parameters; [KM11] does not say they were refitted after it) | fractions: paper, two sources. s₆, a₂: paper ([KM11] p. 20106; read by the spec writer, not re-verified by the final reviewer, who could not open [KM11]); information only |
| A | [KM11] Table 1, PBE-P86 column (with D2); second source: the ESI's Q-Chem block (section 2) | 0.68 | 0.32 | 0.45 | 0.51 | 0.23 | D2, s₆ = 0.29 | fractions: paper, two sources (the Q-Chem block gives a_x, c_X, c_C and s₆; c_O, c_S from Table 1 only). s₆: information only |
| C | attributed to [KM13] by a secondary source, "DSD-PBEP86-D3BJ" | 0.69 | 0.31 | 0.44 | 0.52 | 0.22 | D3BJ, s₆ = 0.48, a₂ = 5.6, a₁ = 0, s₈ = 0 | **information only, not part of the functional until [KM13] is read**; not checked |

What the implementation ships:

- The functional's parameters are the four fractions a_x, c_C, c_O, c_S, settable by the caller
  (keywords), with the **set-B defaults** a_x = 0.70, c_C = 0.43, c_O = 0.53, c_S = 0.25.
- **Set A** is a named, checked alternative (a_x = 0.68, c_C = 0.45, c_O = 0.51, c_S = 0.23),
  provided as such (for example a named constructor or a documented keyword set); it is the
  only set whose exact-exchange fraction equals the 0.68 of the quantum_engine program.
- **Set C** and the no-dispersion set below are **information only**: not named in the
  implementation, not tested, and not part of the functional until [KM13] is read. A caller
  may still pass their fractions as keywords; the spec makes no claim about them.
- No dispersion parameter is a field of the functional ((E6)). Each set's fractions go with its
  own dispersion parameters only (section 8); the spec records them so that a caller who adds
  a dispersion correction uses the matching values.

Further data, information only, not defaults: [KM11] p. 20106 gives s₆ = 0.276 for D2 used with
set B ("If D3BJ is not available"). The same secondary source as for set C attributes to
[KM13] a "DSD-PBEP86" without dispersion (c_X = 0.28, c_C = 0.44, c_O = 0.51, c_S = 0.36) and a
"DSD-PBEP86-D2" equal to set A; not checked, information only until [KM13] is read.

The fractions are parameters of the functional, in its number type. As for every double hybrid
in PureXC (`hyb/hyb_gga_xc_b2plyp.md`, `hyb/hyb_gga_xc_mpw2plyp.md`), the stored parameter is the
exact-exchange fraction a_x, reported to the caller as is; the DFT exchange weight is computed
as c_X = 1 − a_x, so a parameter gradient with respect to a_x sees both terms. c_C, c_O and c_S
are stored as they are. In Float64, 1 − 0.70 evaluates to 0.30000000000000004 and 1 − 0.68 to
0.31999999999999995, one unit in the last place from the doubles nearest 0.30 and 0.32
(measured in Julia). With the computed weight the set-B outputs of section 9 change by at most
2.3e-16 relative in zk, vrho and v2rho2, and by at most 8.4e-15 relative in the entries
with cancellation (vsigma, v2rhosigma, v2sigma2), below the cancellation-scaled tolerance of
section 7 (probe "derived-weight"; checked against Libxc's components). The reference values
of section 9 use the decimal weights.

The constants of each component are in its spec (section 6).

## 6. Building blocks

- `gga/gga_x_pbe.md`: PBE exchange e_pbe_x (κ = 0.804, μ = 0.2195149727645171, the values
  Libxc reports), weight c_X = 1 − a_x.
- `gga/gga_c_p86.md`: P86 correlation e_p86 as Libxc 132, with PZ81 as its local part
  (`lda/lda_c_pz.md`) and f̃_P = 0.19195 (Libxc `_ftilde`; `gga/gga_c_p86.md` (E3), where
  f̃_P = 1.745 · f̃ with f̃ = 0.11), weight c_C (section 8 for the variant question).

Facts about the composite that its implementation has to carry:

1. **Family.** Both components are GGAs.
2. **Three orbital-dependent fractions.** a_x, c_O and c_S are parameters of the functional,
   in its number type, and are reported to the caller; c_O and c_S are distinct, unlike
   B2PLYP's single c. The dispersion parameters are not fields of the functional and are not
   reported by it ((E6)).
3. **c_C is independent.** c_C is its own parameter, not 1 − c_O or 1 − c_S.
4. **Semilocal outputs only.** None of (E4)–(E6) is included in any output.
5. **Kind.** Exchange-correlation.

## 7. Domain, thresholds and limits

Domain: the union of the components' domains: n_α, n_β ≥ 0, σ_αα, σ_ββ ≥ 0, σ ≥ 0. Negative
density or σ, NaN or Inf is a caller error (design: throws), as is σ_αβ² > σ_αα σ_ββ beyond a
rounding bound.

### PureXC rule

1. The composite has no threshold of its own. Each component applies the thresholds rule of its
   own spec, with its own defaults: density threshold 1e-15 and σ threshold
   1.0000000000000027e-20 for `gga_x_pbe` and for `gga_c_p86`, and the spin-polarization
   threshold 2.220446049250313e-16 of `gga_c_p86`, each applied as its spec states. The
   composite output is the weighted sum (E3) of the component outputs so obtained.
2. Where one component is cut off and the other is not (for example a polarized channel at or
   below 1e-15, which PBE exchange drops per channel while P86 raises it to the threshold, as
   their specs state), the composite is the weighted sum of what each component gives. Libxc
   has no DSD-PBEP86 to check the sum on; it sums its own composites this way
   (`hyb/hyb_gga_xc_b3lyp.md`, section 7).

### Limits

- Every limit of a component carries over with its weight. As a spin channel empties, the
  second derivatives diverge as those of PBE exchange do (`gga/gga_x_pbe.md`); the limits of
  P86 are in `gga/gga_c_p86.md` (including the jump of PZ81 and its derivatives at r_s = 1,
  which DSD-PBEP86 inherits with weight c_C).
- Cancellation between PBE exchange and P86 correlation: P86's vsigma is positive at all four
  restricted points of section 9 (Libxc: 83642.9, 0.120085, 0.00345071, 8.0666e-6), against
  PBE exchange's negative vsigma, so vsigma cancels at every one of them (B2PLYP's ratios at
  the same points are 1, 279, 1.23, 1.04, `hyb/hyb_gga_xc_b2plyp.md`, section 9). Measured as
  the sum of the magnitudes of the two weighted terms over the magnitude of the result at the
  four restricted points of section 9 (probe "cancellation"; checked against Libxc's
  components):

  | output | set B (default) | set A |
  |---|---|---|
  | vsigma | 10.8, 3.58, 12.3, 8.46 | 9.82, 3.47, 14.0, 9.19 |
  | v2rhosigma | 1, 40.7, 62.8, 17.5 | 1, 66.6, 39.3, 21.0 |
  | v2sigma2 | 2.25, 26.0, 1.12, 1.02 | 2.21, 20.8, 1.13, 1.02 |
  | v2rho2 | 1.64, 2.93, 1, 1 | 1.66, 3.0, 1, 1 |
  | zk | at most 1.06 | at most 1.06 |
  | vrho | 1 | 1 |

  The relative error of these composite entries is set by the terms; tolerances on them have to
  be measured against the sum of the magnitudes.

## 8. Known misprints and ambiguities

- **Which parameter set.** Three sets carry the name (section 5): [KM11] Table 1 with D2 (A),
  [KM11]'s recommended D3BJ set (B), and a D3BJ set attributed to [KM13] (C, not checked).
  Resolved: the default is set B, the one [KM11] names "final and recommended" (p. 20106, read
  in the authors' reprint, as are the Table 1 values of set A). Set A matches the quantum_engine
  program's exact exchange 0.68. Each set is a self-consistent fit together with its dispersion
  correction, so a set's fractions must not be combined with another set's dispersion
  parameters ([KM11] p. 20106: "the dispersion must be optimized jointly with the DFT part").
  Consequence of the choice: the default B differs both from the quantum_engine program, whose
  exact exchange 0.68 is set A's, and, according to the final review (not checked here), from
  codes that ship the [KM13] set C under the name "DSD-PBEP86"; a comparison with either needs
  set A or set C passed explicitly.

- **Which local correlation inside P86.** [KM11] (the text read) names "P86" without saying which
  local-density correlation it is built on; its ESI, which describes the methods, was not read.
  [MS20] states that codes differ (PZ81 in Gaussian, as in Perdew's paper; VWN or PW92 in ORCA).
  Libxc offers `gga_c_p86` (132, PZ81), `gga_c_p86vwn` (252, VWN5), and the `_ft` variants 217 and
  253 with a different f̃. Measured with Libxc's components at the four restricted points of
  section 9, set A (probe "p86-variant"; checked against Libxc): replacing 132 by 252 changes zk
  by 0.28%, 0.21%, 0.16%, 0.013% and vrho by 0.31%, 0.19%, 0.14%, 0.0025%, and leaves vsigma
  unchanged (difference exactly 0: the gradient term is the same, only the local part differs);
  replacing 132 by 217 changes zk by 1.1e-5, 8.9e-5, 1.0e-7, 6.9e-9 and vsigma by 8.1e-4,
  1.2e-3, 3.7e-4, 1.6e-4. Resolved: this spec uses Libxc 132 (PZ81 local part, f̃ = 0.19195), the
  original P86 per [MS20] and the component the quantum_engine program uses. Which variant
  [KM11]'s own calculations used is **not checked**.
- **Name of c_X.** [KM11] defines c_X as the DFT exchange fraction; other sources (for example
  [MS20]'s compact notation, and the quantum_engine program's `exx`) give the exact-exchange
  fraction 1 − c_X. Resolved: PureXC stores the exact-exchange fraction a_x, as for its other
  double hybrids, and derives c_X = 1 − a_x (section 5). The values in section 5 are labeled
  both ways.

- **The quantum_engine program's DSD-PBEP86 (information, not part of the functional).** The
  program (`quantum_engine/src/engine/config.rs`, `resolve_xc_method`; the same in
  `src/scf/scf_cycle.rs`) uses Libxc 101 (PBE exchange) scaled by 1 − exx = 0.32, which is set
  A's c_X, and Libxc 132 (P86) added with weight 1 (`src/dft/vxc.rs`, the energy and potential
  accumulation) instead of c_C = 0.45; after the SCF it adds 0.46 times the full MP2 correlation
  energy (`src/engine/electronic.rs`), instead of c_O E_O + c_S E_S with separate opposite-spin
  and same-spin weights. The value 0.46 matches no set of section 5. A dispersion term for this
  method was not found in the files read; not checked further. Measured with Libxc's components
  at the restricted points of section 9 (probe "program"), the program's semilocal part
  (0.32 PBE x + 1.0 P86) differs from set A's (E2) by 42%, 3.4%, 14%, 5.4% (zk) and 62%, 16%,
  13%, 4.5% (vrho) at n = 1e-6, 0.01, 1, 100, and vsigma by factors of 5.4, 1.5, 9.2, 6.2. This
  spec defines (E1)–(E2) with c_C weighting P86.

## 9. Libxc oracle

- No Libxc identifier (section 1). Probe "ids" (Libxc 7.0.0, Libxc.jl 0.3.27, Libxc_jll 7.0.0):
  `Libxc.Functional(:hyb_gga_xc_dsd_pbep86)` is not known; no DSD line in `xc_funcs.h`.
- The oracle is the weighted sum (E3) of Libxc's components `gga_x_pbe` (101) and `gga_c_p86`
  (132) with weights c_X and c_C of the chosen set (set B by default), each at its default parameters and
  thresholds, `n_spin = 1` and `2`.
- Parameters Libxc's public API reports for the components: `gga_x_pbe` `_kappa` = 0.804,
  `_mu` = 0.2195149727645171; `gga_c_p86` `_malpha` = 0.023266, `_mbeta` = 7.389e-6, `_mgamma` =
  8.723, `_mdelta` = 0.472, `_aa` = 0.001667, `_bb` = 0.002568, `_ftilde` = 0.19195 (this is
  f̃_P = 1.745 · f̃ of `gga/gga_c_p86.md` (E3), not f̃ = 0.11).
- Exclusions. The oracle comparison of the composite excludes the union of the exclusions of
  `gga/gga_x_pbe.md` and `gga/gga_c_p86.md`, each with the tolerance its spec states: P86's
  rule-4 band (polarized points with a raised channel and n_r in
  [2e-15/ε_ζ · (1 − 1e-3), 20], and unraised points with u₋ or u₊ in
  [0.45 ε_ζ, (1 + 1e-3) ε_ζ]); polarized points with σ_tot below the floor, where Libxc's P86
  v2sigma2 is −Inf (its rule 5); points straddling r_s = 1 in finite-difference checks; and
  the weak-channel points of exchange (a channel with small n_σ/n, where Libxc's error grows
  like eps · n/(2 n_σ): the 1.2e-13 of the (1.0, 0.001) row of `gga/gga_x_pbe.md`, and
  |ζ| = 1 − 1e-6). Entries with cancellation (section 7) are compared against the sum of the
  magnitudes of the weighted terms.

Reference values, set B (the default): the weighted sum (E3) of Libxc 7.0.0's component outputs
(Float64) with the decimal weights 0.30 and 0.43 (probe "reference"). Semilocal part only.

| input | zk; vrho; vsigma |
|---|---|
| n = 1.0e-6, σ = 1.0e-14 | −0.004529339589420624; −0.005745752991646699; −7320.362953128155 |
| n = 0.01, σ = 0.001 | −0.06900456050023486; −0.08095159720060889; −0.04001873579408375 |
| n = 1.0, σ = 0.5 | −0.25177900039310686; −0.32940826969582704; 0.00022235253074633977 |
| n = 100.0, σ = 1.0e4 | −1.076788089217652; −1.4239647840983976; 7.333202441437245e-7 |
| (n_α, n_β) = (0.3, 0.1), (σ_αα, σ_αβ, σ_ββ) = (0.02, 0.005, 0.01) | −0.19728745055603403; −0.2710432008585101, −0.21509142545221085; −0.00015069863065415075, 0.009696036134617387, −0.01599814920824094 |
| (1.0, 0.001), (0.5, 1e-4, 1e-6) | −0.29500124199187566; −0.39025811798124427, −0.13473302157253794; 0.00017349483096540516, 0.0023546988323436277, −4.799660638877139 |

Restricted second derivatives, set B (v2rho2; v2rhosigma; v2sigma2):

| input | v2rho2; v2rhosigma; v2sigma2 |
|---|---|
| n = 1.0e-6, σ = 1.0e-14 | −293.7889714991173; −5.231507108733977e10; 2.2163577305627592e18 |
| n = 0.01, σ = 0.001 | −2.3847588716745074; 0.875637644591091; 8.23066177584613 |
| n = 1.0, σ = 0.5 | −0.1023154796972517; 5.2000638081185074e-5; −0.0002911801222376585 |
| n = 100.0, σ = 1.0e4 | −0.0046124567009037136; −4.4184049523507045e-9; −2.3116388514524124e-11 |

Reference values, set A, with the decimal weights 0.32 and 0.45 (probe "reference"):

| input | zk; vrho; vsigma |
|---|---|
| n = 1.0e-6, σ = 1.0e-14 | −0.00479961021254964; −0.006069203597118036; −8533.292714582756 |
| n = 0.01, σ = 0.001 | −0.07364475514773204; −0.0861317430440209; −0.04372739108599294 |
| n = 1.0, σ = 0.5 | −0.2679681133986541; −0.350666967465754; 0.00020726985971321202 |
| n = 100.0, σ = 1.0e4 | −1.147604733646023; −1.5178256394495564; 7.122975744100917e-7 |
| (n_α, n_β) = (0.3, 0.1), (σ_αα, σ_αβ, σ_ββ) = (0.02, 0.005, 0.01) | −0.20995716314991392; −0.288662953511978, −0.2285229048444984; −0.0002584571980853781, 0.010147014559483311, −0.01716240448084462 |
| (1.0, 0.001), (0.5, 1e-4, 1e-6) | −0.3143538749977371; −0.41589811308061037, −0.1416788136200907; 0.00016133162991312428, 0.002464219708266587, −5.1196617443253984 |

Restricted second derivatives, set A (v2rho2; v2rhosigma; v2sigma2):

| input | v2rho2; v2rhosigma; v2sigma2 |
|---|---|
| n = 1.0e-6, σ = 1.0e-14 | −305.55536167550804; −5.552209170425511e10; 2.392082580938703e18 |
| n = 0.01, σ = 0.001 | −2.4493751570994164; 0.5658603229213846; 10.851535077877045 |
| n = 1.0, σ = 0.5 | −0.10909802381045053; 8.783699161947316e-5; −0.0003043620239364064 |
| n = 100.0, σ = 1.0e4 | −0.004919285114982331; −3.8898106568500915e-9; −2.4187920607069917e-11 |

The entries with large cancellation ratios (section 7) — vsigma everywhere, v2rhosigma at
n ≥ 0.01 and v2sigma2 at n = 0.01 — are to be compared against the sum of the magnitudes of the
weighted terms.

Deviation of the reference rows from the exact composite (probe "refdiff"): the same weighted
sums with the components written from `gga/gga_x_pbe.md` and `gga/gga_c_p86.md` (with
`lda/lda_c_pz.md`), decimal weights, 1024-bit BigFloat, derivatives by BigFloat central
differences; largest relative difference per row, against the Libxc sums of the tables above.

| input | set B, orders 0–1 | set B, order 2 | set A, orders 0–1 | set A, order 2 |
|---|---|---|---|---|
| n = 1.0e-6, σ = 1.0e-14 | 2.3e-15 | 6.5e-15 | 1.8e-15 | 6.4e-15 |
| n = 0.01, σ = 0.001 | 1.7e-15 | 1.6e-14 | 1.7e-15 | 2.6e-14 |
| n = 1.0, σ = 0.5 | 4.4e-16 | 5.6e-15 | 5.9e-16 | 2.8e-15 |
| n = 100.0, σ = 1.0e4 | 1.1e-15 | 8.3e-16 | 8.6e-16 | 1.3e-15 |
| (0.3, 0.1), (0.02, 0.005, 0.01) | 1.4e-14 | — | 9.2e-15 | — |
| (1.0, 0.001), (0.5, 1e-4, 1e-6) | 1.2e-13 | — | 1.2e-13 | — |

The 1.4e-14 and 9.2e-15 of the (0.3, 0.1) row are in vsigma_αα, a point of cancellation
between the components; the order-2 maxima at n ≥ 0.01 are in v2rhosigma, likewise. The 1.2e-13
of the last row is in vsigma_ββ, the weak β channel of PBE exchange (`gga/gga_x_pbe.md`, the
same 1.2e-13 at this input); every other entry of that row is within 3.0e-15.
