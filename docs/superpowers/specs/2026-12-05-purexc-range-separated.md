# PureXC range-separated exchange and the ωB97 family (roadmap B10, B11)

Design-level spec for roadmap steps B10 and B11 (`quantum-engine-julia/specs/PLAN.md`, Track B):
range-separated exact exchange carried as data, the short-range LSDA exchange `lda_x_erf`, and
the functionals ωB97X-D (`hyb_gga_xc_wb97x_d`) and ωB97M-V (`hyb_mgga_xc_wb97m_v`), which serve
the program methods `b97x-d` and `wb97m-v`.

It sits above the room-1 functional specs already in the repository and does not replace them:

- `PureXC/specs/lda/lda_x_erf.md` (attenuation function F, its series and evaluation rule);
- `PureXC/specs/hyb/hyb_gga_xc_wb97x_d.md`;
- `PureXC/specs/hyb/hyb_mgga_xc_wb97m_v.md`;
- `PureXC/specs/disp/wb97x_d_dispersion.md` and `PureXC/specs/nlc/vv10.md` (terms PureXC does not
  compute).

Where this document and one of those specs state the same fact, the functional spec binds for
the formula and its thresholds rule; this document binds for the exact-exchange data interface
(section 3), which no functional spec defines, and lists what the functional specs still lack
(section 11). Every statement below is marked by how it was established: **paper** (read in the
cited source for this document), **spec** (taken from the room-1 spec, not re-derived here),
**Libxc output** (measured through Libxc.jl calls only), **derived** (algebra done for this
document), or **not checked**.

## 1. Sources

Read for this document (2026-12-05), with what was taken from each:

- [CHG08b] J.-D. Chai, M. Head-Gordon, "Systematic optimization of long-range corrected hybrid
  density functionals", J. Chem. Phys. 128, 084106 (2008), doi:10.1063/1.2834918. Author's copy
  of the published article; pages 084106-3 and -4 read from the rendered page. Eqs. (5)–(7)
  (short-range LSDA exchange and F), (9)–(10) (LC hybrid, short-range HF exchange with the erfc
  kernel), (11)–(14) (SR-B97 exchange, γ_x = 0.004), (15)–(26) (B97 correlation, γ_ss = 0.2,
  γ_ab = 0.006, the Stoll split), (27)–(28) (ωB97, ωB97X), (29)–(32) (uniform-gas constraints),
  Table I (ωB97 and ωB97X parameters).
- [CHG08a] J.-D. Chai, M. Head-Gordon, "Long-range corrected hybrid density functionals with
  damped atom–atom dispersion corrections", Phys. Chem. Chem. Phys. 10, 6615 (2008),
  doi:10.1039/B810189B. Preprint (OSTI 949212), Sec. II Eqs. (1)–(3) and Table I, the table read
  from the rendered page. The text layer of this copy as macOS PDFKit extracts it carries every
  minus sign of Table I, and those signs agree with the rendered page.
  The room-1 spec read the journal page; its text layer is checked below.
- [MHG16] N. Mardirossian, M. Head-Gordon, "ωB97M-V: A combinatorially optimized,
  range-separated hybrid, meta-GGA density functional with VV10 nonlocal correlation",
  J. Chem. Phys. 144, 214110 (2016), doi:10.1063/1.4952647. Author manuscript (eScholarship,
  item 3q00h6bb), text layer. Eqs. (3)–(5), (9)–(15), (17), (29), Table 3 (final column and
  caption), the text on τ^UEG, on c_x,00 + c_x = 1 and on the provenance of ω, b, C.

Re-read independently on 2026-12-05 to check this document (text layers of the PDFs):

- [CHG08b], the copy on the first author's publication page: Eqs. (6), (7), (11)–(14), (16)–(19),
  (20)–(26), (27)–(32) and Table I with its signs agree with sections 4 and 5 (γ_x = 0.004,
  γ_ss = 0.2, γ_ab = 0.006, s_av² as the mean, c_cσσ,0 = c_cαβ,0 = 1, c_xσ,0 + c_x = 1, every
  ωB97 and ωB97X coefficient of 5.2).
- [CHG08a], the published article (copy on the same page) and the OSTI preprint: Table 1
  magnitudes, a = 6.0, ω = 0.2, m = 4 and Eq. (3) agree with 5.2 and section 8; the table's caption
  defines the parameters by Eq. (28) of [CHG08b]. The signs agree between the rendered page and
  the PDFKit text layer of the preprint.
- [MHG16], the OSTI copy (OSTI 1379385): Table 3's final column and caption agree with 6.2 entry
  for entry and list no other c_ij; Eq. (11) (F in a′ = ω/k_Fσ) is the F of section 4 after
  a′ = 2a (derived); τ^UEG = (3/5)(6π²)^{2/3} n_σ^{5/3}; c_x,00 + c_x = 1. Its table of compared
  functionals lists the exact exchange of ωB97X-D as "22.2-100 (0.2)" and of ωB97M-V as
  "15-100 (0.3)" (short-range and long-range percent, ω), the values of 3.2.
- J.-D. Chai, M. Head-Gordon, Chem. Phys. Lett. 467, 176 (2008) (its DOI was not looked up),
  Fig. 3: ωB97X at ω = 0.3 with c_x = 0.157706 and ωB97 at ω = 0.4, as 5.2 states.

Cited by those papers and **not read**:

- P. M. W. Gill, R. D. Adamson, J. A. Pople, Mol. Phys. 88, 1005 (1996),
  doi:10.1080/00268979609484488; J. Toulouse, A. Savin, H.-J. Flad, Int. J. Quantum Chem. 100,
  1047 (2004), doi:10.1002/qua.20259 (origin of the attenuation function).
- A. D. Becke, J. Chem. Phys. 107, 8554 (1997), doi:10.1063/1.475007 (B97 form).
- H. Stoll, C. M. E. Pavlidou, H. Preuss, Theor. Chim. Acta 49, 143 (1978) (same-spin and
  opposite-spin split).
- J. P. Perdew, Y. Wang, Phys. Rev. B 45, 13244 (1992), doi:10.1103/PhysRevB.45.13244 (PW92;
  used through `lda/lda_c_pw.md` and `lda/lda_c_pw_mod.md`).
- O. A. Vydrov, T. Van Voorhis, J. Chem. Phys. 133, 244103 (2010), doi:10.1063/1.3521275 (VV10;
  `nlc/vv10.md` read it in arXiv:1009.1421v2).
- S. Grimme, J. Comput. Chem. 27, 1787 (2006), doi:10.1002/jcc.20495 (atomic C₆ and radii of the
  "-D" term; `disp/wb97x_d_dispersion.md` took them from secondary sources).
- W. J. Cody, "Rational Chebyshev approximations for the error function", Math. Comp. 23, 631
  (1969) (its DOI was not looked up; rational approximations of erf and erfc, the source of the
  coefficients in `QuantumEngine/src/integrals/special.jl`).

No Libxc source, Libxc package file or rustxc file was opened. Libxc identifiers are those of
its public header `xc_funcs.h` as the room-1 specs record them. Note for the coordinator: the
last paragraph of `hyb_gga_xc_wb97x_d.md` §9 states that its writer was given a Libxc source
tree and opened its files for that functional, and the "Libxc source" item of
`hyb_mgga_xc_wb97m_v.md` §8 describes the contents of such a tree (open question Q12).

## 2. What the program's methods require

The oracle program (Rust `quantum_engine` at be9ed6b) was read to learn what its methods need:

- `b97x-d` maps to a hybrid GGA with no functional (`id_xc: 0`) and a global exact-exchange
  fraction 0.157; `wb97m-v` maps to a hybrid meta-GGA with no functional and a global fraction
  0.15 (`src/runners/mod.rs`, the method table). Neither has range separation: a search of its
  source finds no ω parameter of an exchange kernel, and erfc only in the plane-wave Ewald sum.
- Its dispersion dispatcher sends the kernel names `d2`, `grimme-d2`, `b97x-d`, `d3`,
  `grimme-d3` and `d3bj` to one D3(BJ) routine, and `vv10` to a simplified kernel
  (`src/dft/vdw.rs`). The dispersion is selected by a separate kernel input, not by the method.

So the program's two methods are stubs (the roadmap says so) and its numbers are not an oracle
for either functional. 0.157 is ωB97X's c_x = 0.157706 ([CHG08b] Table I) to three digits, not
ωB97X-D's 0.222036 (open question Q1). What a correct implementation needs from PureXC:

1. the semilocal energy density and its derivatives (sections 5 to 7);
2. the exact-exchange data: ω and the short- and long-range fractions (section 3);
3. for ωB97M-V, VV10's b and C (section 8), and the meta-GGA inputs of roadmap step B6;
4. a statement of what the "-D" term is and who computes it (section 8).

## 3. Range-separated exact exchange as data (B10)

### 3.1 Definition (paper)

[CHG08b] Eq. (3) splits the Coulomb operator with the error function:

    1/r₁₂ = erf(ω r₁₂)/r₁₂ + erfc(ω r₁₂)/r₁₂

The first term is the long-range (LR) part, the second the short-range (SR) part; ω (bohr⁻¹)
sets the length 1/ω of the transition. The exact (Hartree–Fock) exchange of the occupied spin
orbitals with a kernel v(r₁₂) is ([CHG08b] Eqs. (4), (10); [MHG16] Eq. (17))

    E_x[v] = −½ Σ_σ Σ_{i,j}^{occ} ∬ ψ*_iσ(r₁) ψ*_jσ(r₂) v(r₁₂) ψ_jσ(r₁) ψ_iσ(r₂) dr₁ dr₂

E_x^{LR-HF} = E_x[erf(ωr)/r] and E_x^{SR-HF} = E_x[erfc(ωr)/r]. An LC hybrid of [CHG08b] Eq. (9)
is E_xc = E_x^{LR-HF} + c_x E_x^{SR-HF} + E_x^{SR-DFA} + E_c^{DFA}: all of the long-range exact
exchange and a fraction c_x of the short-range one.

### 3.2 The data PureXC reports

Three numbers in the functional's number type T, describing the kernel of the exact exchange the
caller adds to the semilocal energy:

    v(r) = [ a_lr · erf(ω r) + a_sr · erfc(ω r) ] / r

| field | meaning | unit |
|---|---|---|
| `omega` | ω ≥ 0 | bohr⁻¹ |
| `short_range` | a_sr, fraction of exact exchange with the erfc kernel | — |
| `long_range` | a_lr, fraction of exact exchange with the erf kernel | — |

- A range-separated functional has a_sr ≠ a_lr and ω > 0.
- A global hybrid with fraction a₀ is a_sr = a_lr = a₀; then v = a₀/r for every ω, and PureXC
  reports `omega` = 0.
- A functional without exact exchange is (0, 0, 0).
- Equivalent forms (derived): v = [a_lr − (a_lr − a_sr) erfc(ωr)]/r = [a_sr + (a_lr − a_sr)
  erf(ωr)]/r. In the "CAM" convention v = [α + β erfc(ωr)]/r this is α = a_lr, β = a_sr − a_lr.
  Libxc's public API reports cam_alpha, cam_beta, cam_omega in that convention (Libxc output,
  recorded in the two hybrid specs §9): (1.0, −0.777964, 0.2) for 471 and (1.0, −0.85, 0.3) for
  531, which are a_lr = 1, a_sr = 0.222036 and a_lr = 1, a_sr = 0.15.
- For the exchange matrix the integral code needs K[v] = a_sr · K[1/r] + (a_lr − a_sr) ·
  K[erf(ωr)/r] (derived from the second form): one full-kernel and one erf-kernel exchange
  build. The two-electron integrals over erf(ωr)/r are the integral code's own subject
  (QuantumEngine); their formulas are **not checked** here and no PureXC output depends on
  them.

Values:

| functional | `omega` | `short_range` | `long_range` | source |
|---|---|---|---|---|
| `wb97x_d` | 0.2 | 0.222036 | 1 | [CHG08a] Table I (ω, c_x); [CHG08b] Eq. (28) (full LR) |
| `wb97m_v` | 0.3 | 0.15 | 1 | [MHG16] Table 3 (c_x, caption ω = 0.3); Eq. (4) (full LR) |
| `lda_x_erf` | 0 | 0 | 0 | a semilocal exchange only; its ω is a parameter of F, not of an exact-exchange kernel |
| `b3lyp` | 0 | 0.2 | 0.2 | global hybrid, existing `exx_fraction` |

No semilocal output ever includes exact exchange.

### 3.3 Combination rule for a composite (derived; a design choice, Q3)

For `XC(terms; exx)` with weights wᵢ: a_sr = exx + Σ wᵢ a_sr,ᵢ and a_lr = exx + Σ wᵢ a_lr,ᵢ
(the kernel is linear in the fractions at fixed ω). ω is the common `omega` of the terms that
are range-separated; if two range-separated terms have different ω the sum is not of the form
of 3.2 and the composite is refused with a caller error. Terms that are not range-separated do
not constrain ω.

### 3.4 Relation to the existing `exx_fraction` (design choice, Q2)

`exx_fraction(f)` is one number and cannot describe a range-separated functional. A caller that
used it for ωB97X-D would build a global hybrid, which is the program's present stub. So for a
range-separated functional `exx_fraction` is a caller error (fail-fast) whose message names the
range-separated accessor; for every other functional it keeps its present value, equal to both
`short_range` and `long_range`.

### 3.5 The uniform-gas constraint ties the SR fraction to the semilocal exchange (paper)

[CHG08b] Eq. (32): c_xσ,0 + c_x = 1; [MHG16] (text before Eq. (30)): c_x,00 + c_x = 1, "the only
constraint that is explicitly enforced". At s = 0 (and w = 0), the semilocal SR exchange with
weight c_xσ,0 and the SR exact exchange with weight c_x together give the full SR LSDA exchange.

Which of the two is the stored parameter matters in floating point (measured in Julia for this
document):

| | Float64 | Float32 |
|---|---|---|
| 1 − 0.222036 == 0.777964 | true | true |
| 1 − 0.777964 == 0.222036 | true | true |
| 1 − 0.15 == 0.85 | true | true |
| 1 − 0.85 == 0.15 | **false** (0.15000000000000002) | **false** |

`hyb_gga_xc_wb97x_d.md` §5 stores c_xσ,0 and derives c_x = 1 − c_xσ,0. The same rule applied to
ωB97M-V would report a short-range fraction 0.15000000000000002. Storing c_x and deriving the
leading exchange coefficient as 1 − c_x is exact for both functionals in both types. This is
open question Q4; the plan's default is to store c_x in both.

## 4. Short-range LSDA exchange and the attenuation function (`lda_x_erf`)

Paper ([CHG08b] Eqs. (5)–(7)), per spin channel:

    e_xσ^SR(n_σ) = −(3/2) (3/(4π))^{1/3} n_σ^{4/3} F(a_σ),   k_Fσ = (6π² n_σ)^{1/3},   a_σ = ω/(2 k_Fσ)
    F(a) = 1 − (8/3) a [ √π erf(1/(2a)) − 3a + 4a³ + (2a − 4a³) exp(−1/(4a²)) ]

[MHG16] Eq. (11) is the same function in its variable a′ = ω/k_Fσ = 2a (paper; the identity is
spec, `lda_x_erf.md` §8). Spin-polarized: e = Σ_σ e_xσ^SR(n_σ); restricted: e(n) = 2 e_xσ^SR(n/2).

Spec (`lda_x_erf.md` §4, derived and measured there):

- Series, exact for every a > 0, in y = 1/(4a²) = (k_Fσ/ω)²: F = Σ_{j≥1} d_j y^j,
  d_j = (−1)^{j+1}·2/((j + 2)!(2j + 1)); d₁ = 1/9, d₂ = −1/60, d₃ = 1/420.
- Evaluation rule: the closed form for a_σ < 0.3, the series truncated after j = 28 for
  a_σ ≥ 0.3 (y ≤ 25/9). Measured there: F, F′, F″ within 1.3e-15, 9.7e-16, 1.2e-15 of BigFloat.
  The closed form alone loses every digit by a = 1000.
- erf is needed only at x = 1/(2a) > 5/3.

Derived for this document (a form for the closed-form branch that needs no erf routine): with
x = 1/(2a) and the scaled complementary error function erfcx(x) = exp(x²) erfc(x),

    √π erf(x) = √π − √π exp(−x²) erfcx(x)
    F(a) = 1 − (8/3) a [ √π − 3a + 4a³ + exp(−x²) (2a − 4a³ − √π erfcx(x)) ]

The exponential is the one F already contains. On x > 5/3, erfc(x) ≤ 0.0184, so a relative
error δ in erfcx changes erf by at most 0.019 δ: erfcx to a few ulp is ample. For Taylor
arithmetic erfcx needs no dedicated derivative rule beyond erfcx′(x) = 2x erfcx(x) − 2/√π
(from the definition). Whether this form meets the 1.3e-15 of the rule is **not checked** (the
plan measures it; Q9).

Reference values of F in Float64, computed for this document from the closed form in
12000-bit BigFloat with erf from its Maclaurin series (re-computed at 4000 bits with the same
result for the values checked): F(0.01) = 0.9535344573091863,
F(0.1) = 0.6062789730918632, F(0.25) = 0.2768827509742236, F(0.3) = 0.21728613318286807,
F(0.5) = 0.09654935171923305, F(1) = 0.026772142179266236, F(10) = 0.00027767364830143926.
erfcx in the same way: erfcx(0.5) = 0.6156903441929259, erfcx(1) = 0.427583576155807,
erfcx(5/3) = 0.2962874773692113 (at the Float64 5/3),
erfcx(2) = 0.25539567631050575, erfcx(3) = 0.17900115118138996, erfcx(4) = 0.13699945762506138,
erfcx(6) = 0.09277656780053835, erfcx(10) = 0.05614099274382259,
erfcx(26) = 0.021683584850562907, erfcx(30) = 0.01879588886141675,
erfcx(1000) = 0.0005641893014533876 (asymptotic series).

Thresholds of the standalone functional (spec, from Libxc output): n_thr = 1e-15; total density
below it gives zero; polarized channels raised to n_thr and not cut; restricted not raised.
Default ω of the standalone functional: 0.3 (Libxc output).

## 5. ωB97X-D (`hyb_gga_xc_wb97x_d`)

### 5.1 Equations (paper, [CHG08b] Eq. (28) with the parameters of [CHG08a] Table I)

    E_xc = E_x^{LR-HF} + c_x E_x^{SR-HF} + E_x^{SR-B97} + E_c^{B97}

PureXC's output is the integrand of the last two terms. Spin-polarized, with
s_σ² = σ_σσ/n_σ^{8/3} (s_σ = |∇n_σ|/n_σ^{4/3}, Becke's variable, text after Eq. (12)):

    e = Σ_σ e_xσ^SR(n_σ) g_x(s_σ²)                                       Eqs. (11)–(12)
      + Σ_σ e_c^PW(n_σ, 0) g_ss(s_σ²)                                    Eqs. (16)–(17), (25)
      + [e_c^PW(n_α, n_β) − e_c^PW(n_α, 0) − e_c^PW(0, n_β)] g_ab(s_av²)   Eqs. (20)–(21), (26)

    g(s²) = Σ_{i=0}^{4} c_i u^i,   u = γ s²/(1 + γ s²)                    Eqs. (12)–(13), (17)–(18), (21)–(22)
    s_av² = (s_α² + s_β²)/2                                              Eq. (24)

e_xσ^SR is section 4 with ω = 0.2; e_c^PW is the PW92 LSDA correlation energy per volume. No
term depends on σ_αβ. Restricted input is the same formula at n_α = n_β = n/2,
σ_αα = σ_ββ = σ/4.

### 5.2 Parameters

| parameter | value | source |
|---|---|---|
| ω | 0.2 bohr⁻¹ | [CHG08a] Table I |
| c_x | 0.222036 | [CHG08a] Table I (2.22036E−01) |
| c_xσ,0 … c_xσ,4 | 0.777964, 0.661160, 0.574541, −5.25671, 11.6386 | [CHG08a] Table I |
| c_cσσ,0 … c_cσσ,4 | 1.00000, −6.90539, 31.3343, −51.0533, 26.4423 | [CHG08a] Table I |
| c_cαβ,0 … c_cαβ,4 | 1.00000, 1.79413, −12.0477, 14.0847, −8.50809 | [CHG08a] Table I |
| γ_x, γ_ss, γ_ab | 0.004, 0.2, 0.006 | [CHG08b] Eqs. (14), (19), (23) |
| expansion order m | 4 | [CHG08a], text after Table I |
| a (dispersion damping) | 6.0 | [CHG08a] Table I; not a PureXC parameter |
| PW92 constants | those of `lda/lda_c_pw.md` (A = 0.031091, 0.015545, 0.016887; f″(0) = 1.709921) | the papers say only "Perdew–Wang"; settled by Libxc output (spec §8) |

Signs were read from the rendered Table I of the preprint for this document and agree with the
room-1 spec's reading of the published page and with Libxc's public default parameters as that
spec records them. Constraints (paper): c_cσσ,0 = c_cαβ,0 = 1 ([CHG08b] Eqs. (29)–(30));
c_xσ,0 + c_x = 1 (Eq. (32)).

The same form with [CHG08b] Table I's parameters is ωB97 (ω = 0.4; c_xσ = 1.00000, 1.13116,
−2.74915, 12.0900, −5.71642; c_cσσ = 1.00000, −2.55352, 11.8926, −26.9452, 17.0927;
c_cαβ = 1.00000, 3.99051, −17.0066, 1.07292, 8.88211; no SR exact exchange) and ωB97X
(ω = 0.3; c_xσ = 0.842294, 0.726479, 1.04760, −5.70635, 13.2794; c_cσσ = 1.00000, −4.33879,
18.2308, −31.7430, 17.2901; c_cαβ = 1.00000, 2.37031, −11.3995, 6.58405, −3.78132;
c_x = 0.157706), read from the rendered page. They are Libxc 463 and 464 and are not shipped by
this step (Q1).

### 5.3 Accurate forms (spec; each is the formula itself, differentiated by AD as written)

- u in two branches: q/(1 + q) for q = γs² ≤ 1, 1 − 1/(1 + q) for q > 1 (the single form loses
  eps·q in the σ derivatives, up to 2e-3 at s² = 1e14).
- The opposite-spin LSDA energy in the cancellation-free four-term form of the spec's (E10)
  (the subtraction as printed loses eps·n_α/n_β as a channel empties).
- PW92's logarithm as log1p.
- F by the rule of section 4.

### 5.4 Domain and thresholds (spec §7, found from Libxc output)

Caller errors: negative or non-finite n or σ; |σ_αβ| beyond √σ_αα·√σ_ββ within the rounding
bound (although e ignores σ_αβ); ω ≤ 0. Thresholds: n_thr = 1e-14, σ_thr = n_thr^{4/3} =
2.1544346900318888e-19 (floor σ_thr² = 4.6415888336128007e-38), ε_ζ = 2.220446049250313e-16.
σ_thr is the Float64 result of `1e-14^(4/3)` and the floor its Float64 square (measured in
Julia); the correctly rounded n_thr^{4/3} is 2.1544346900318837e-19, a different double. The
literals bind.

1. n < n_thr (strict): everything zero.
2. Polarized: each channel raised to n_thr; derivatives are those at the raised density; zk
   uses the raised total, the energy output is n·zk with the caller's n. Restricted: not raised.
3. A channel with n_σ ≤ n_thr as given (restricted: n ≤ 2 n_thr) contributes no exchange and no
   same-spin term and is dropped from the Stoll subtraction; the opposite-spin term stays.
4. σ floor: polarized σ_σσ → max(σ_σσ, σ_thr²); restricted σ → max(σ, σ_thr²), then σ/4 per
   channel.
5. ζ only inside e_c^PW(n_α, n_β), by `lda_c_pw.md` rule 3 on u± = 2n_σ/n.

Consequences (spec): a 16 % discontinuity of zk where a channel crosses n_thr; second density
derivatives of a nearly empty channel grow like n_σ^{−2/3}; the order-3 density derivative of the
exchange grows like n_σ^{−1/3}.

## 6. ωB97M-V (`hyb_mgga_xc_wb97m_v`)

### 6.1 Equations (paper, [MHG16] Eqs. (3)–(5), (9)–(15), (19)–(28))

    E_xc = E_x,sr^mGGA + c_x E_x,sr^exact + E_x,lr^exact + E_c,ss^mGGA + E_c,os^mGGA + E_c,nl^VV10

PureXC's output is the integrand of the three semilocal terms:

    e = Σ_σ e_x,σ^UEG F_σ g_x(w_σ, u_x,σ) + Σ_σ e_c,σσ g_ss(w_σ, u_ss,σ) + e_c,αβ g_os(w_αβ, u_os)

    e_x,σ^UEG = −(3/2)(3/(4π))^{1/3} n_σ^{4/3};  F_σ of section 4 with ω = 0.3
    g(w, u) = Σ_{i,j} c_ij w^i u^j   (first index: power of w, [MHG16] Eq. (13))
    t_σ = τ_σ^UEG/τ_σ,  w_σ = (t_σ − 1)/(t_σ + 1),  u = γ s_σ²/(1 + γ s_σ²)
    t_αβ = (t_α + t_β)/2,  w_αβ = (t_αβ − 1)/(t_αβ + 1),  s_αβ² = (s_α² + s_β²)/2
    e_c,σσ = e_c^PW92(n_σ, 0),  e_c,αβ = e_c^PW92(n_α, n_β) − e_c,αα − e_c,ββ

τ convention: [MHG16] defines τ_σ = Σ_i |∇ψ_iσ|² and τ_σ^UEG = (3/5)(6π²)^{2/3} n_σ^{5/3} (paper).
PureXC's input carries the factor ½ like every PureXC meta-GGA, so in PureXC's variables
t_σ = (3/10)(6π²)^{2/3} n_σ^{5/3}/τ_σ; t_σ is the same number in both conventions (spec §3).
Restricted: n_α = n_β = n/2, σ_σσ = σ/4, τ_σ = τ/2. No dependence on σ_αβ or on the Laplacian.

### 6.2 Parameters

| parameter | value | source |
|---|---|---|
| ω | 0.3 bohr⁻¹ | [MHG16] Table 3 caption |
| c_x (SR exact exchange) | 0.15 | [MHG16] Table 3, row c_x |
| c_x,00, c_x,10, c_x,01 | 0.85, 0.259, 1.007 | [MHG16] Table 3, final column |
| c_ss,00, c_ss,10, c_ss,20, c_ss,43, c_ss,04 | 0.443, −4.535, −3.39, 4.278, −1.437 | [MHG16] Table 3, final column |
| c_os,00, c_os,10, c_os,20, c_os,60, c_os,21, c_os,61 | 1, 1.358, 2.924, −1.39, −8.812, 9.142 | [MHG16] Table 3, final column |
| every other c_ij | 0 | [MHG16] Table 3 lists no other c_ij (the 14 above and c_x); spec §5 |
| γ_x, γ_c,ss, γ_c,os | 0.004, 0.2, 0.006 | [MHG16] Table 3 caption |
| VV10 b, C | 6, 0.01 | [MHG16] Table 3 caption |
| PW92 constants | those of `lda/lda_c_pw_mod.md` | the paper names PW92 only; settled by Libxc output (spec §8) |

The final column of Table 3 was read from the manuscript's text layer, where the last column's
values follow the earlier cycles' on separate lines; they agree with the room-1 spec and with
Libxc's public default parameters as that spec records them.

### 6.3 Accurate forms (spec §7)

The forms of 5.3, with the PW92 constants of `lda_c_pw_mod`; and for the τ variable, with
p_σ = τ_σ/(τ_σ^unif + τ_σ), q_σ = 1 − p_σ: w_σ = 1 − 2p_σ for τ_σ ≤ τ_σ^unif and 2q_σ − 1
otherwise (the smaller of p, q formed as a quotient), and w_αβ = 1 − 4 p_s/(1 + p_s/p_l) with
p_s ≤ p_l the two p_σ.

### 6.4 Domain and thresholds (spec §7, found from Libxc output)

Caller errors as 5.4 plus negative or non-finite τ; τ below the von Weizsäcker value is not an
error. Thresholds: n_thr = 1e-13, σ_thr = n_thr^{4/3} = 4.641588833612789e-18 (floor
2.1544346900318932e-35), τ_thr = 1e-20, ε_ζ = 2.220446049250313e-16 (σ_thr is the Float64
`1e-13^(4/3)` and the floor its Float64 square; the correctly rounded n_thr^{4/3} is
4.641588833612779e-18; the literals bind). The rule differs between
the spin cases (R1–R4 restricted, P1–P5 polarized, in the spec): zero below n_thr; σ and τ
raised to their floors and σ then lowered to 8nτ (σ_σσ to 8 n_σ τ_σ); a channel at or below
n_thr cut as in 5.4 rule 3; polarized channels raised and zk formed with the raised total; the
restricted τ floor acts on the total τ, the polarized one per channel; derivatives are partials
at the modified inputs.

## 7. Spin-polarized and restricted forms (summary)

| | channels | σ_αβ | ζ | restricted |
|---|---|---|---|---|
| `lda_x_erf` | independent; every α–β cross derivative exactly 0 | — | not used | 2 e_xσ(n/2) |
| `wb97x_d` | exchange and same-spin per channel; opposite-spin couples both through Δ_c and s_av² | every σ_αβ entry exactly 0 | only inside e_c^PW(n_α, n_β) | (n/2, n/2, σ/4, σ/4), floor σ_thr²/4 per channel |
| `wb97m_v` | as `wb97x_d`, with w_σ per channel and w_αβ coupling τ_α, τ_β | every σ_αβ entry exactly 0 | as `wb97x_d` | (n/2, n/2, σ/4, σ/4, τ/2, τ/2); restricted and polarized threshold rules differ |

## 8. The "-D" and "-V" terms

- **"-D" (paper, [CHG08a] Eqs. (1)–(3)).** E = E_KS + E_disp, E_disp = −Σ_{i<j} C₆^{ij}/R_ij⁶ ·
  f_damp(R_ij), f_damp(R) = 1/(1 + a (R/R_r)^{−12}), a = 6.0, R_r the sum of the two atoms' van
  der Waals radii, no global scaling, C₆ and radii as in Grimme's 2006 work. It depends on the
  nuclear positions only. PureXC does not compute it and reports no parameter of it; the full
  definition with the atomic table is `disp/wb97x_d_dispersion.md`. The functional's parameters
  were fitted together with this term ([CHG08a]), so a calculation named ωB97X-D needs it. The
  program routes its `b97x-d` dispersion kernel to D3(BJ), which is not this term (Q5).
- **"-V" (paper, [MHG16] Eq. (29)).** E_c,nl^VV10 = ∫ n(r) [ (1/32)(3/b²)^{3/4} + ½ ∫ n(r′)
  Φ(r, r′; b, C) dr′ ] dr with b = 6, C = 0.01. PureXC's semilocal output contains neither the
  double integral nor the constant term β·n, β = (1/32)(3/b²)^{3/4} = 0.0048469003078234355 at
  b = 6 (computed for this document); the caller's VV10 adds both (Q6). PureXC reports b and C
  through the interface roadmap step B12 defines (`nlc/vv10.md`).

## 9. Libxc comparison references

From Libxc's public header names, at Libxc 7.0.0 through Libxc.jl (`Libxc.Functional`,
`Libxc.evaluate`, `Libxc.evaluate!` only):

| PureXC | Libxc name | number | inputs | orders |
|---|---|---|---|---|
| `lda_x_erf` | `lda_x_erf` | 546 | rho | 0–2 |
| `wb97x_d` | `hyb_gga_xc_wb97x_d` | 471 | rho, sigma | 0–2 |
| `wb97m_v` | `hyb_mgga_xc_wb97m_v` | 531 | rho, sigma, tau (lapl passed as zeros) | 0–2 |

Each is one Libxc functional, not a sum of components, so its reference arm in tests and in
the speed bench is the native id. Libxc's outputs are the semilocal part only (the specs' §9
agreement tables), the same quantity PureXC returns.

Populations where Libxc's own error exceeds 1e-6 and the entry is compared with BigFloat
instead, each counted (spec, measured against Libxc output):

- `wb97x_d`: Δ_c-dependent entries of a raised or nearly empty channel (1 − ζ ≲ 1e-10 at n = 1;
  up to order 1 relative at n_α ≥ 100); vsigma and the σ second derivatives at PBE s ≳ 1e4;
  points with u₋ within a factor 2 of ε_ζ.
- `wb97m_v`: polarized points with a weak channel n_σ/n below about 5e-11; restricted points
  with τ/τ^unif below about 2e-5 and polarized points with both channels below about 1e-8 (τ
  derivatives); τ ≫ τ^unif.
- `lda_x_erf`: entries of a channel with n_σ/n ≲ 1e-9; Libxc's α–β cross entries are rounding
  noise where PureXC's are exactly zero.

Reference values, Libxc 7.0.0 Float64 output computed for this document (orders 0 and 1 equal
the rows of the room-1 specs digit for digit; the order-2 values are new and were **not checked**
against BigFloat here, Q8):

`hyb_gga_xc_wb97x_d`, restricted (n, σ): zk; vrho; vsigma; v2rho2; v2rhosigma; v2sigma2

| input | values |
|---|---|
| (1e-6, 1e-14) | −0.0018841112520594143; −0.0069211572593275905; 169450.2393039983; 1709.3220620027437; −1.3909532422421957e11; −3.4855786248080113e18 |
| (0.01, 0.001) | −0.12025742988695612; −0.009574509819498365; −0.6863294197900752; −43.426162194699984; 174.2682919530759; −415.11711947449186 |
| (1, 0.5) | −0.5478303458129848; −0.7503488405986508; 0.004307409687572674; −0.35022945172454933; 0.06667384424509408; −0.055539543981140346 |
| (100, 1e4) | −2.6882153885762174; −3.5969871157081923; 4.0575935676248704e-5; −0.011832393476438866; −4.4599539736145223e-7; −7.94828908673014e-10 |

`hyb_gga_xc_wb97x_d`, polarized, order 2 (orders 0–1 in the room-1 spec §9):

| input | v2rho2 (αα, αβ, ββ); v2rhosigma (α-αα, α-αβ, α-ββ, β-αα, β-αβ, β-ββ); v2sigma2 (αα-αα, αα-αβ, αα-ββ, αβ-αβ, αβ-ββ, ββ-ββ) |
|---|---|
| (0.3, 0.1), (0.02, 0.005, 0.01) | −0.8322956759681038, −0.1280518083153986, −0.04689253008231955; 0.8058013283046901, 0, −0.03854365607355544, −0.014290254117981634, 0, −4.211268947740678; −7.04877542744935, 0, 0.026914853884552035, 0, 0, 17.483524299628147 |
| (1, 0.001), (0.5, 1e-4, 1e-6) | −0.3758257620329264, −0.08216184733593195, 738.4863412132503; 0.03801148358039538, 0, 14.61058019107067, −0.00022146190937148377, 0, −278326.7250098017; −0.04367180513600386, 0, 0.4325363897188163, 0, 0, 4.6420788058553815e7 |

`hyb_mgga_xc_wb97m_v`, restricted (n, σ, τ), order 2: v2rho2; v2rhosigma; v2rhotau; v2sigma2;
v2sigmatau; v2tau2

| input | values |
|---|---|
| (1e-6, 1e-14, 2e-9) | −9566.051470463037; 3.147153736479744e11; −9022.663931169249; −2.0160998084343804e19; −1.4894487406229404e13; 3.497753580038711e8 |
| (0.01, 0.001, 0.05) | 3.8411523171449256; −8.984196305489515; −0.8052408479506082; 90.85966946516274; −1.2120156263921549; 0.1665249711406022 |
| (1, 0.5, 3) | −0.39017411399778773; 0.0035317664448776473; 0.012775710483582569; 0.0006059245126901732; 2.2247541670595614e-5; −0.0018918816776783368 |
| (100, 1e4, 200) | −0.016671586929822197; 1.1613060596410019e-7; −3.282577913617484e-5; −2.6210684919862498e-12; 1.8054686896119641e-9; 1.4547112659636074e-5 |

`hyb_mgga_xc_wb97m_v`, polarized, (0.3, 0.1), (0.02, 0.005, 0.01), (0.1, 0.05), order 2:
v2rho2 = −0.687490751823527, −0.5292271942097484, 0.22342757199835864; v2rhosigma =
0.05730404108322871, 0, 0.1869426805063233, 0.02147061029413658, 0, −1.6874995287911818;
v2rhotau (α-α, α-β, β-α, β-β) = −0.022938901080891246, −0.33533803298024445,
0.06781626047357853, −0.4265919069340034; v2sigma2 = −0.06777332345379594, 0,
−0.005875198497129951, 0, 0, 2.742969916011818; v2sigmatau (αα-α, αα-β, αβ-α, αβ-β, ββ-α, ββ-β) =
0.0033935613740344733, −0.007451662632949599, 0, 0, −0.2176299339165579, 0.1186406088062836;
v2tau2 = −0.11647556658883813, 0.8051023335684845, 0.5623736589046633.

`lda_x_erf` (ω = 0.3), restricted n: zk; vrho; v2rho2

| n | values |
|---|---|
| 1e-6 | −8.712747242678623e-6; −1.7416242533080232e-5; −17.39158938019447 |
| 0.01 | −0.049986245740280474; −0.08585719546687064; −5.649458150694383 |
| 1 | −0.5831486070796372; −0.8247483170006541; −0.32516161720680414 |
| 100 | −3.2618213773399574; −4.403519665472756; −0.015229288180481946 |

Polarized (0.3, 0.1): zk = −0.424095203972934; vrho = −0.672288389171782, −0.42246017557488325;
v2rho2 = −0.910652191771913, (Libxc 2.8e-16; exact 0), −1.8668257131824473.

The polarized ωB97M-V row at (1, 0.001) has a weak channel (n_β/n = 1e-3); its order-2 Libxc
values are not listed as test targets until Q8 is answered.

## 10. Accuracy rules PureXC already uses, applied here

From the design's user decisions (`docs/superpowers/specs/2026-11-20-xc-functionals-design.md`),
the rulings recorded in the GGA-hybrids and meta-GGA plans, and `PureXC/docs/src/accuracy.md`:

- **Float64, per entry.** Every output entry is within 1e-6 relative of its own exact value
  (the functional rebuilt in 256-bit BigFloat), at orders 0 to 10; against Libxc within 1e-6 at
  orders 0 to 2 at every grid point above the thresholds, and within the per-functional
  multiple `C_B` of the larger of Libxc's error and 4 rounding units against BigFloat.
- **Float32.** A bound per entry counted in eps(Float32), each with its rounding count and the
  entry's measured condition; the reference is the exact value of the functional with its
  parameters rounded to Float32. Float32 stays Float32 up to the functional's measured
  `_float32_max_order`; above it the evaluation is in Float64 and each output is rounded once.
  A non-finite output is allowed only where the exact value exceeds floatmax, with its sign.
- **Extremes.** A formula that loses digits is fixed by its form, never by a lower domain limit
  or a wider bound. No bound is ever raised.
- **Libxc's errors are not copied.** Where Libxc's own error against BigFloat exceeds 1e-6 the
  entry is compared with BigFloat and counted (the populations of section 9).
- **Entries near their own zeros** and **entries of a sum near its zero** keep the 1e-6 bound
  wherever the terms are less than 1e9 times the entry; the zones are measured, never excused.
  For these functionals the known zeros are spec facts: ∂²u/∂n_σ² at q = 11/5, ∂²u/∂n_σ∂σ_σσ at
  q = 1, and ∂²e/∂σ_αα∂σ_ββ of ωB97M-V at w_αβ = 0.
- **Exact zeros by construction** are asserted with `==`: every σ_αβ entry; every α–β cross
  entry of `lda_x_erf`.
- **Every comparison** names its oracle and one bound kind ((a) the oracle's tolerance, (b) a
  rounding bound, (c) a measured margin at most 100 times the largest error observed).

Float32 facts measured for this document (Julia 1.13.4):

- σ_thr² of `wb97x_d`, formed in Float32 from the Float32 σ_thr, is 4.6415887e-38, above
  floatmin(Float32) = 1.1754944e-38; the restricted per-channel floor σ_thr²/4 = 1.16e-38 is
  **below** floatmin(Float32), a subnormal (Q7). n_thr^{8/3} = 4.64e-38 at n_thr = 1e-14 is a
  normal Float32.
- `wb97m_v`'s floors (2.15e-35, and a quarter of it; τ_thr = 1e-20 and half of it) are normal
  Float32 numbers.
- The functional specs have no Float32 section: which intermediates leave the Float32 range
  (s_σ² at small n_σ and large σ, y_σ and its 28th power, τ_σ^unif ± τ_σ, the Stoll form's
  log1p arguments) is **not checked** (Q7).

## 11. Open questions (for the coordinator; none is answered from Libxc source or rustxc)

- **Q1. Which functional is `b97x-d`?** The roadmap's B11 says "ωB97X(-D)"; the program's stub
  uses 0.157, ωB97X's c_x, with the name B97X-D; the room-1 spec is for ωB97X-D (Libxc 471).
  This document takes ωB97X-D. ωB97X (464) and ωB97 (463) are the same form with [CHG08b]
  Table I's parameters (section 5.2), but their thresholds are not recorded in any spec.
- **Q2. `exx_fraction` of a range-separated functional:** caller error (this document) or the
  short-range fraction, or the long-range one?
- **Q3. Composite rule** of 3.3: accept, or refuse every `XC` that holds a range-separated term?
- **Q4. Stored exchange parameter** (3.5): store c_x and derive the leading coefficient as
  1 − c_x (exact for both functionals in Float64 and Float32), as against
  `hyb_gga_xc_wb97x_d.md` §5, which stores c_xσ,0; or store both independently as Libxc's API
  does. Room 1 amends the spec accordingly.
- **Q5. The "-D" term.** Which package computes it (it needs atoms, not densities), and which
  term serves `b97x-d`: the damped C₆ sum of [CHG08a] (the functional's own) or the program's
  D3(BJ). [G06]'s tables were not read in the primary source.
- **Q6. The VV10 constant term** β·n of [MHG16] Eq. (29): confirm that the caller's VV10
  (roadmap B12) adds it, since the semilocal output does not.
- **Q7. Float32 rules.** The three functional specs need a Float32 section (floors, the
  restricted `wb97x_d` floor that is subnormal, intermediates that overflow or underflow, the
  form of the F rule in Float32: switch point and number of series terms).
- **Q8. Order-2 reference rows.** The order-2 Libxc values of section 9 are to be checked by
  room 1 against BigFloat of the specs' formulas before they become test targets; the specs'
  §9 rows stop at order 1 (the mgga and GGA specs were amended with order-2 rows in the same
  way).
- **Q9. The erfcx form of F** (section 4): whether it holds the rule's measured accuracy, and
  whether the rule's switch (a_σ = 0.3, 28 terms) may move if a faster split is equally
  accurate. Measured in the plan; a change of the rule is a spec amendment.
- **Q10. Derivative orders above 2.** The specs measured the accurate forms (u, w, the Stoll
  form, F) at orders 0 to 2 only (F's truncation to order 4). Orders 3 to 10 are not measured;
  the per-entry rule applies to them.
- **Q11. ε_ζ branch.** `wb97m_v` rule P5 is **not checked** (it needs n > 1e3); `wb97x_d` rule 5
  differs from Libxc for u₋ just below ε_ζ.
- **Q12. Clean-room record.** `hyb_gga_xc_wb97x_d.md` §9 states that its writer was given a Libxc
  source tree and opened its files for that functional (to see which PW92 set is named), and
  `hyb_mgga_xc_wb97m_v.md` §8 describes such a tree; both state that every fact they mark
  "checked against Libxc" rests on the API and outputs. The coordinator decides
  whether the PW92-variant facts need re-deriving from outputs alone (the specs' "structure"
  probes already give that evidence: 3.6e-16 against `lda_c_pw`, 3.2e-7 to 8.4e-6 against
  `lda_c_pw_mod`, for 471).
- **Q13. One erf table or two.** QuantumEngine holds Cody's erf and erfc
  (`QuantumEngine/src/integrals/special.jl`, 1 ulp). PureXC cannot depend on QuantumEngine. The
  plan adds erfcx to PureTaylor; whether QuantumEngine's routines later move there is its
  coordinator's decision. Cody's paper was not read: the coefficients in `special.jl` have not
  been checked against it, and their accuracy as erfcx is measured, not assumed.
- **Q14. PW92 variants.** ωB97X-D with `lda_c_pw` and ωB97M-V with `lda_c_pw_mod` is settled only
  by Libxc output; neither paper says which constants were used, and what the authors' program
  uses was not checked.
- **Q15. One Stoll split or two.** The M06 plan (`2026-12-05-purexc-m06.md`) adds
  `src/mgga/stoll.jl` with `_ueg_same` and `_ueg_opposite` (its spec's form (A3), with an add-back
  for screened channels) and `_b97_g` (u = γy/(1 + γy)); this document's plan adds `_stoll_same`,
  `_stoll_opposite` (form (E10) of `hyb_gga_xc_wb97x_d.md`, a cut channel's T₂ dropped) and
  `_b97_u` (two branches). Whether (A3) and (E10) are the same algebra, and whether one cut rule
  can serve both functionals' thresholds, is **not checked**. The coordinator decides which
  plan's helpers are the shared ones.
- **Q16. Shape of `wb97m_v` for VV10.** The VV10 plan (`2026-12-05-purexc-vv10.md`) defines
  `nlc_parameters` and `VV10Correlation(xc)` on an `XC` with an `nlc` pair and calls `wb97m_v` a
  composite; this document's plan makes `wb97m_v` one `AbstractMGGA`, not an `XC`. Either
  `WB97MV` gets methods of `nlc_parameters` and `VV10Correlation`, or `wb97m_v()` returns an `XC`
  holding `WB97MV` with `nlc = (6, 0.01)` (then `exact_exchange` of that `XC` follows 3.3).
