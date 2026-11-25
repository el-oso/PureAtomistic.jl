# hyb_gga_xc_b2plyp: B2PLYP double-hybrid exchange-correlation

## 1. Identifier

- PureXC name `hyb_gga_xc_b2plyp`. **Libxc 7.0.0 has no identifier for this functional**: there
  is no B2PLYP entry in the public header `xc_funcs.h`, `Libxc.Functional(:hyb_gga_xc_b2plyp)`
  fails with "Functional hyb_gga_xc_b2plyp is not known", and none of the 679 names
  `Libxc.available_functionals()` returns is a double hybrid (checked against Libxc; probe
  "ids", section 9). The file name follows the pattern of the Libxc identifiers of the other
  hybrid specs; it is PureXC's choice, not a Libxc name.
- Family: double-hybrid GGA. The density-functional part, the only part PureXC evaluates, is a
  GGA (inputs n and σ). Kind exchange-correlation.
- A composite: a fixed weighted sum of two semilocal functionals, plus a fraction of exact
  (Hartree–Fock) exchange and a fraction of second-order perturbative (PT2, MP2-like)
  correlation. The two orbital-dependent terms are not functions of the density at a point and
  are not part of PureXC's outputs (section 4, (E4)–(E5)). The semilocal parts have their own
  specs (section 6).
- Spin cases: spin-restricted (inputs n, σ) and spin-polarized (inputs n_α, n_β, σ_αα, σ_αβ,
  σ_ββ).
- Use: the `b2plyp` method of the quantum_engine program (quantum-engine-julia
  `specs/05-dft.md`, method table). How that program combines the terms differs from (E1); see
  section 8.

## 2. References

- [G06] S. Grimme, J. Chem. Phys. 124, 034108 (2006), doi:10.1063/1.2148954. Defines B2PLYP.
  **The article was not read**: the publisher's full text needs a subscription, and no open
  copy was found (Semantic Scholar reports it closed). Read: its abstract (PubMed 16438568),
  which states the form in words ("a mixing of standard generalized gradient approximations
  (GGAs) for exchange by Becke (B) and for correlation by Lee, Yang, and Parr (LYP) with
  Hartree-Fock (HF) exchange and a perturbative second-order correlation part (PT2) that is
  obtained from the Kohn-Sham (GGA) orbitals and eigenvalues"), the two parameters ("the
  mixture of HF and GGA exchange (a(x)) and of the PT2 and GGA correlation (c)") and their
  values ("53% with c=27%"). The equation numbers of [G06] are therefore **not checked**.
- [STS11] K. Sharkas, J. Toulouse, A. Savin, J. Chem. Phys. 134, 064113 (2011),
  doi:10.1063/1.3544215; read in its arXiv version, arXiv:1012.5823. Eq. (1) states the
  two-parameter double hybrid in the form (E1) below, and the text after it: B2PLYP takes Becke
  88 exchange for E_x[n] and LYP correlation for E_c[n], with a_x = 0.53 and a_c = 0.27 fitted to
  the G2/97 heats of formation; "the first three terms are calculated in an usual
  self-consistent hybrid KS calculation, and the last perturbative term evaluated with the
  previously obtained orbitals is added a posteriori".
- [T21] J. Toulouse, "Review of approximations for the exchange-correlation energy in
  density-functional theory", arXiv:2103.02645v2 (2022), Sec. 5.1. Read. Eq. (5.1) is the same
  form, attributed to [G06]; Eq. (5.2) is the MP2 correlation energy (E5 below), with spin
  orbitals.
- [MS20] J. M. L. Martin, G. Santra, Isr. J. Chem. 60, 787 (2020), doi:10.1002/ijch.201900114;
  read in its arXiv version, arXiv:1911.00857v3. Sec. 2 gives B2PLYP as HF fraction 0.53 and
  PT2 fraction c₂ = 0.27 with DFT correlation weight 1 − c₂ and equal same-spin and
  opposite-spin PT2 coefficients c₂, "through minimization of the error in the G2-1
  atomization energies"; and it states that the single-excitations term is omitted "by Grimme
  and by essentially all subsequent practitioners". (The two sources differ on the name of the
  fitting set, G2/97 [G06 abstract, STS11] or G2-1 [MS20]; it does not affect the parameters.)
- Component references (B88, LYP) are in the component specs.

## 3. Variables and units

Hartree atomic units.

| symbol | meaning | unit |
|---|---|---|
| n_α, n_β, n = n_α + n_β | spin and total densities | bohr⁻³ |
| σ_αα = ∇n_α·∇n_α, σ_αβ = ∇n_α·∇n_β, σ_ββ = ∇n_β·∇n_β | contracted spin-density gradients (Libxc's inputs) | bohr⁻⁸ |
| σ = ∇n·∇n | restricted input | bohr⁻⁸ |
| e_b88, e_lyp | energy per volume of the components `gga_x_b88`, `gga_c_lyp` | hartree bohr⁻³ |
| E_x^HF | exact (Hartree–Fock-like) exchange energy of the occupied Kohn–Sham orbitals; not a function of the density at a point | hartree |
| E_c^PT2 | second-order perturbative correlation energy from the Kohn–Sham orbitals and eigenvalues (E5); not a function of the density at a point | hartree |
| a_x | exact-exchange fraction | — |
| c | PT2 correlation fraction | — |
| e | semilocal energy per volume of B2PLYP | hartree bohr⁻³ |

Outputs follow Libxc's layout, as in `gga/gga_x_pbe.md` and `hyb/hyb_gga_xc_b3lyp.md`: `zk` =
e/n; `vrho` (α, β); `vsigma` (αα, αβ, ββ); `v2rho2` (αα, αβ, ββ); `v2rhosigma` (α-αα, α-αβ,
α-ββ, β-αα, β-αβ, β-ββ); `v2sigma2` (αα-αα, αα-αβ, αα-ββ, αβ-αβ, αβ-ββ, ββ-ββ). Restricted: one
entry each. Higher orders follow the repository's field naming (AGENTS.md).

## 4. Equations

(E1) The two-parameter double hybrid, [STS11] Eq. (1), [T21] Eq. (5.1) (paper; [G06]'s own
equation number not checked):

    E_xc^B2PLYP = a_x E_x^HF + (1 − a_x) E_x^B88 + (1 − c) E_c^LYP + c E_c^PT2

E_x^B88 is the full Becke 88 exchange functional (local spin-density exchange plus Becke's
gradient correction), `gga/gga_x_b88.md`; E_c^LYP is the full LYP correlation functional,
`gga/gga_c_lyp.md`. There is no separate LDA term: unlike B3LYP (`hyb/hyb_gga_xc_b3lyp.md`), the
weights multiply the full functionals, not gradient corrections.

(E2) Semilocal energy per volume, pointwise, for both spin cases:

    e = w₁ e_b88 + w₂ e_lyp,   w₁ = 1 − a_x,   w₂ = 1 − c

each component evaluated at the same inputs (restricted: n, σ; polarized: n_α, n_β, σ_αα,
σ_αβ, σ_ββ) by its own spec, including its own thresholds (section 7). With the values of
section 5, w₁ = 0.47 and w₂ = 0.73.

(E3) Every output of section 3, at every order, is the same weighted sum of the corresponding
outputs of the components:

    zk = w₁ zk_b88 + w₂ zk_lyp,   vrho = w₁ vrho_b88 + w₂ vrho_lyp,   …

(E3) follows from (E2) by linearity. Derivatives are taken by automatic differentiation of each
component's formula as its spec writes it; the composite adds no formula of its own, so the
accuracy at the extremes (an empty spin channel, σ → 0, large reduced gradient) is that of the
components' forms, which their specs give: B88 is written per spin channel in n_σ and σ_σσ,
with x_σ = √σ_σσ / n_σ^{4/3} and the σ floor that keeps x_σ > 0 (`gga/gga_x_b88.md`,
section 7); LYP is written in n_α, n_β, with its σ terms in the (E3) form, every one of them
proportional to n_β or n_β² near full polarization, so no large terms cancel
(`gga/gga_c_lyp.md` (E3) and section 7, "Limits"). Neither component has a factor 1 ± ζ.

(E4) The exact-exchange term a_x E_x^HF is not part of e or of any output of section 3. The
caller adds a_x times the exact exchange of the occupied Kohn–Sham orbitals (and, in the
self-consistent step, a_x times the nonlocal exchange operator), reading a_x from the
functional. There is no range separation.

(E5) The PT2 term c E_c^PT2 is not part of e or of any output of section 3, and it does not
enter the self-consistent step: the self-consistent calculation uses the first three terms of
(E1), and E_c^PT2 is then evaluated once with the converged orbitals and eigenvalues ([STS11],
text after Eq. (1); [G06] abstract). E_c^PT2 has the form of the MP2 correlation energy, [T21]
Eq. (5.2) (paper):

    E_c^PT2 = −(1/4) Σ_{i,j occ} Σ_{a,b virt} |⟨ij‖ab⟩|² / (ε_a + ε_b − ε_i − ε_j)

over occupied (i, j) and virtual (a, b) spin orbitals φ with Kohn–Sham eigenvalues ε, where
⟨ij‖ab⟩ = ⟨ij|ab⟩ − ⟨ij|ba⟩ and ⟨pq|rs⟩ = ∫∫ φ_p*(x₁) φ_q*(x₂) φ_r(x₁) φ_s(x₂) / |r₁ − r₂|
dx₁ dx₂. Split by spin, E_c^PT2 = E_os + E_ss with E_os the sum over i, a of spin α and j, b of
spin β, E_os = −Σ |⟨ij|ab⟩|² / Δ, and E_ss the sum of the αα and ββ terms of the expression
above (the split follows from the expression by summing over spins; it is the split that
`hyb/hyb_gga_xc_dsd_pbep86.md` weights separately). In B2PLYP both parts carry the same weight
c ([MS20]). No single-excitations term is added ([MS20]). Whether [G06] correlates the core
orbitals in E_c^PT2 is **not checked** ([G06] not read).

## 5. Constants

| constant | value | source | status |
|---|---|---|---|
| a_x | 0.53 | [G06] abstract ("53%"); [STS11] after Eq. (1); [MS20] Sec. 2 | paper |
| c | 0.27 | [G06] abstract ("c=27%"); [STS11] after Eq. (1); [MS20] Sec. 2 | paper |
| w₁ = 1 − a_x | 0.47 | (E2) | paper (derived) |
| w₂ = 1 − c | 0.73 | (E2) | paper (derived) |
| PT2 same-spin and opposite-spin weights | both c = 0.27 | [MS20] Sec. 2 | paper |

The weights are functions of (a_x, c), not independent constants: where a_x or c is a parameter
(for example for parameter gradients), w₁ and w₂ follow from it by (E2), and the reported
exact-exchange and PT2 fractions are the same a_x and c. In Float64, 1 − 0.53 and 1 − 0.27 round
to the doubles nearest 0.47 and 0.73 (measured in Julia), so computing the weights from the
parameters or writing the decimals gives the same Float64 numbers. Storing the exact-exchange
fraction and deriving the DFT exchange weight from it is the convention of every PureXC double
hybrid (`hyb/hyb_gga_xc_mpw2plyp.md`, `hyb/hyb_gga_xc_dsd_pbep86.md`).

The constants of each component are in its spec (section 6).

## 6. Building blocks

- `gga/gga_x_b88.md`: Becke 88 exchange e_b88, weight w₁ = 0.47.
- `gga/gga_c_lyp.md`: LYP correlation e_lyp, weight w₂ = 0.73.

Facts about the composite that its implementation has to carry:

1. **Family.** Both components are GGAs; the composite has family GGA for its semilocal part.
2. **Two orbital-dependent fractions.** a_x = 0.53 and c = 0.27 are parameters of the
   functional, in the functional's number type, and are both reported to the caller (the
   analogue of Libxc's `exx_coefficient` for a_x; Libxc has no field for the PT2 fraction,
   since it has no double hybrids). The PT2 same-spin and opposite-spin fractions are both c.
3. **Semilocal outputs only.** Every output is e and its derivatives from (E2)–(E3); neither
   a_x E_x^HF (E4) nor c E_c^PT2 (E5) is ever included in them.
4. **Kind.** Exchange-correlation.

## 7. Domain, thresholds and limits

Domain: the union of the components' domains: n_α, n_β ≥ 0, σ_αα, σ_ββ ≥ 0, σ ≥ 0. Negative
density or σ, NaN or Inf is a caller error (design: throws), as is σ_αβ² > σ_αα σ_ββ beyond a
rounding bound.

### PureXC rule

1. The composite has no threshold of its own. Each component applies the thresholds rule of its
   own spec, with its own defaults: density threshold 1e-15 and σ threshold
   1.0000000000000027e-20 for `gga_x_b88`; 1e-14 and 2.1544346900318888e-19 for `gga_c_lyp`
   (each applied as its spec states). The composite output is the weighted sum (E3) of the
   component outputs so obtained.
2. Hence at a density where one component is cut off and the other is not (for example a
   restricted n with 2e-15 < n < 1e-14: B88 is zero for n ≤ 2 × 1e-15 = 2e-15 because its spec
   applies the density threshold per spin channel, n_σ = n/2; LYP is zero for n < 1e-14), the
   composite is the weighted remaining component; only when both are zero is the composite
   zero, which for a restricted input is n ≤ 2e-15. Libxc 7.0.0 (σ = 1e-30): `gga_x_b88` zk =
   vrho = 0 at n = 1e-15 and 2e-15, zk = −0.00724 at n = 2.0000001e-15; `gga_c_lyp` zk = 0 at
   n = 9.9e-15, zk = −3.04e-6 at n = 1e-14 (probe "thresholds"; checked against Libxc). This is the
   behavior Libxc 7.0.0 shows for its composites (`hyb/hyb_gga_xc_b3lyp.md`, section 7);
   Libxc has no B2PLYP to check it on.

### Limits

- Every limit of a component carries over with its weight; the composite adds none. As a spin
  channel empties, the second derivatives diverge as those of B88 do (`gga/gga_x_b88.md`).
  LYP gives no correlation energy for a fully polarized density ("the LYP correlation energy
  of a fully spin-polarized system is zero", S. Kozuch, J. M. L. Martin, Phys. Chem. Chem.
  Phys. 13, 20104 (2011), p. 20105; Libxc 7.0.0 returns zk = −2.0e-14 for `gga_c_lyp` at
  (n_α, n_β) = (0.1, 0), σ = (0.01, 0, 0), probe "cancellation"), so there e is w₁ e_b88
  alone up to rounding.
- Cancellation between the components: B88 and LYP outputs have opposite signs in places, so a
  composite output can be much smaller than its weighted terms. Measured at restricted n = 0.01,
  σ = 1e-3 with Libxc's components: vsigma = 0.47 × (−0.5489549) + 0.73 × 0.3559820 =
  0.0018581, while the sum of the magnitudes of the two terms is 0.518, a factor 279 larger.
  The relative error of the composite there is set by the terms, not by the result; a
  tolerance on this entry has to be measured against the sum of the magnitudes.

## 8. Known misprints and ambiguities

- **Name of the fitting set.** G2/97 ([G06] abstract, [STS11]) or G2-1 ([MS20]); it does not
  change a_x or c.
- **Core correlation in E_c^PT2.** Not checked ([G06] not read). It is outside PureXC's outputs.
- **The quantum_engine program's B2PLYP (information, not part of the functional).** The
  program's method table (quantum-engine-julia `specs/05-dft.md`) gives B2PLYP as Libxc ids
  106 (B88) and 131 (LYP) with exx 0.53 and c_MP2 0.27. Its Rust source
  (`quantum_engine/src/dft/vxc.rs`, the energy and potential accumulation) scales the exchange
  component by 1 − exx and adds the correlation component **unscaled** (weight 1), and
  `src/engine/electronic.rs` adds 0.27 times the full MP2 correlation energy afterwards. So the
  program uses (1 − c) = 1 instead of 0.73 on LYP, which counts 27% of the correlation twice.
  Measured with Libxc's components at the restricted reference points of section 9, the
  program's semilocal part differs from (E2) by 6.5% (zk) and 9.1% (vrho) at n = 1e-6,
  σ = 1e-14; 3.7% and 14% at n = 0.01, σ = 1e-3 (vsigma by a factor 52, a point of
  cancellation, section 7); 3.3% and 2.8% at n = 1, σ = 0.5; 1.0% and 0.79% at n = 100,
  σ = 1e4 (probe "program"). This spec defines (E1)–(E2) with w₂ = 1 − c.

## 9. Libxc oracle

- No Libxc identifier (section 1). Probe "ids" (Libxc 7.0.0 through Libxc.jl 0.3.27 and the
  public C API of Libxc_jll 7.0.0, `xc_version_string` = "7.0.0"):
  `Libxc.Functional(:hyb_gga_xc_b2plyp)` is not known; no B2PLYP line in `xc_funcs.h`.
- The oracle is the weighted sum (E3) of Libxc's own components, `gga_x_b88` (106) and
  `gga_c_lyp` (131), with the weights 0.47 and 0.73, each at its default parameters and
  thresholds, `n_spin = 1` and `2`. Each component is checked against Libxc and BigFloat by its
  own spec; the composite is checked by (E3).
- Exclusions. Libxc's components are themselves off from their exact formulas at some points,
  and the composite inherits that with the component's weight. The oracle comparison of the
  composite excludes the union of the exclusions of `gga/gga_x_b88.md` and `gga/gga_c_lyp.md`,
  each with the tolerance its spec states:
  - B88's v2sigma2 at very small x_σ, including σ at the floor, where Libxc's value is 0.625
    times the exact one (a relative difference 0.375); LYP's v2sigma2 is 0, so the composite's
    v2sigma2 there is 0.47 times B88's and carries the same 0.375;
  - the weak-channel points of B88 (a channel with small n_σ/n, Libxc's first-order error
    growing like eps · n/(2 n_σ): 1.2e-13 at the (1.0, 0.001) row of section 9, up to 3.4e-10
    in vrho and 3.0e-10 in vsigma at |ζ| = 1 − 1e-6);
  - LYP near full polarization: Libxc's error grows like eps/(1 − ζ) at orders 0–1 and roughly
    like 1/(1 − ζ)² in v2rhosigma β-ββ (α-αα for ζ → −1), 1.3e-4 at |ζ| = 1 − 1e-6, which fails a
    flat 1e-6 on correct code; these points need the "larger of Libxc's error and 4 eps against
    BigFloat" policy of `gga/gga_c_lyp.md`.

  Entries with cancellation (section 7 and the last paragraph of this section) are compared
  against the sum of the magnitudes of the weighted terms.
- Parameters Libxc's public API reports for the components: `gga_x_b88` `_beta` = 0.0042,
  `_gamma` = 6.0; `gga_c_lyp` `_a` = 0.04918, `_b` = 0.132, `_c` = 0.2533, `_d` = 0.349.

Reference values: the weighted sum (E3) of Libxc 7.0.0's component outputs (Float64), with the
decimal weights 0.47 and 0.73 (probe "reference"). These are the semilocal part only.

| input | zk; vrho; vsigma |
|---|---|
| n = 1.0e-6, σ = 1.0e-14 | −0.005699453529995605; −0.005399670678338421; −82136.82296555705 |
| n = 0.01, σ = 0.001 | −0.1071319647651592; −0.14064278345806783; 0.0018580673816562254 |
| n = 1.0, σ = 0.5 | −0.3826623485986408; −0.49953450045126085; −0.002154201662287991 |
| n = 100.0, σ = 1.0e4 | −1.6570987449907928; −2.1942239452374555; −5.2346035419204485e-6 |
| (n_α, n_β) = (0.3, 0.1), (σ_αα, σ_αβ, σ_ββ) = (0.02, 0.005, 0.01) | −0.2975387018073248; −0.40729576075090906, −0.3318833072264227; −0.010432688042025432, 0.004737646291954979, −0.031361647101582436 |
| (1.0, 0.001), (0.5, 1e-4, 1e-6) | −0.4381460555910333; −0.5818804516451612, −0.25840260082359584; −0.0019328719345306478, 0.0036173031674993834, −8.018923219138088 |

Restricted second derivatives at the same four points (v2rho2; v2rhosigma; v2sigma2):

| input | v2rho2; v2rhosigma; v2sigma2 |
|---|---|
| n = 1.0e-6, σ = 1.0e-14 | −1938.6805504756965; 5.778509980896765e9; 3.8901470344212367e18 |
| n = 0.01, σ = 0.001 | 4.556501278325416; −35.984394373906326; 139.17261993489822 |
| n = 1.0, σ = 0.5 | −0.16032849689255083; 0.0026004600710060255; 0.00014393605061546825 |
| n = 100.0, σ = 1.0e4 | −0.007186030553433405; 6.890617721379191e-8; 1.9104841303926397e-12 |

Cancellation between B88 and LYP (section 7), measured as the sum of the magnitudes of the two
weighted terms over the magnitude of the result, at these four points: vsigma 1, 279, 1.23,
1.04; v2rho2 1, 1.97, 1, 1; v2rhosigma 1, 1, 1.32, 1.05; zk at most 1.2; vrho and v2sigma2 1
(probe "cancellation"). Compare the vsigma entry of the second row against the sum of the
magnitudes, not against the result.

Deviation of the reference rows from the exact composite (probe "refdiff"): the same weighted
sums with the components written from `gga/gga_x_b88.md` (E1)/(E4) and `gga/gga_c_lyp.md`
(E1)/(E3), decimal weights, 1024-bit BigFloat, derivatives by BigFloat central differences;
largest relative difference per row, against the Libxc sums of the tables above:

| input | orders 0–1 | order 2 |
|---|---|---|
| n = 1.0e-6, σ = 1.0e-14 | 7.2e-16 | 1.0e-14 |
| n = 0.01, σ = 0.001 | 7.1e-14 | 1.9e-15 |
| n = 1.0, σ = 0.5 | 2.4e-16 | 3.8e-16 |
| n = 100.0, σ = 1.0e4 | 7.7e-16 | 4.8e-16 |
| (0.3, 0.1), (0.02, 0.005, 0.01) | 5.7e-16 | — |
| (1.0, 0.001), (0.5, 1e-4, 1e-6) | 1.2e-13 | — |

The 7.1e-14 of the second row is vsigma, the cancellation by 279 above (relative to the sum of
the magnitudes it is below 3e-16). The 1.2e-13 of the last row is vsigma_ββ, B88's weak β
channel (`gga/gga_x_b88.md`, the same 1.2e-13 at this input); every other entry of that row is
within 1.8e-15. The 1.0e-14 at n = 1e-6 is v2rhosigma.
