# The methods `pbe-vdw` and `b88-vdw`: what they are and what PureXC needs

A research note for the functional registry of the quantum_engine program (spec
`quantum-engine-julia/specs/05-dft.md`). It records what the program does for these two
method names, what the names mean in the literature, and what each reading needs from
PureXC. It closes with the size of a full `libxc_*` passthrough.

## 1. What the program does (Rust source, commit 4a78a1d2, read-only)

- The method names parse to `Method::B88_VDW` and `Method::PBE_VDW`
  (`src/input/parser.rs:1145-1146`, `src/engine/config.rs:81-82`) and resolve to the plain
  semilocal pairs, the same as `blyp` and `pbe` (`src/engine/config.rs:216-217`;
  `src/gui/runner.rs:867-868` comments them "BLYP base" and "PBE base"):
  - `pbe-vdw` → `GGA(101, 130)` = `gga_x_pbe` + `gga_c_pbe`;
  - `b88-vdw` → `GGA(106, 131)` = `gga_x_b88` + `gga_c_lyp` (that is, BLYP; the correlation
    is LYP, not LDA).
- The method name adds no van der Waals term. A van der Waals term comes only from two
  separate options:
  - `vdw_kernel` (CLI `--vdw-kernel`, input key `vdw_kernel`; the GUI offers "B88-vdW
    (Non-local)" and "PBE-vdW (Non-local)", `src/gui/sidebars.rs:704-711`). Its dispatcher
    (`src/dft/vdw.rs:15-33`) sends `d2`, `grimme-d2`, `b97x-d`, `d3`, `grimme-d3`, `d3bj` to one
    D3(BJ) routine and `vv10`, `nl-vdw` to a VV10 routine; every other name, including
    "B88-vdW" and "PBE-vdW", returns energy 0 and no potential. The D3(BJ) routine receives
    the kernel name as its functional name, so it uses the fallback parameters
    (s6, s8, a1, a2) = (1, 0, 0.4, 3.0) (`src/dispersion/parameters.rs:59-66`). The VV10
    routine is a placeholder (`vdw.rs:47-142`, "simplified", g = √(3n/π), b = 5.9). The
    returned energy is added to the SCF energy (`src/scf/scf_cycle.rs:445-470`).
  - `--dispersion` prints a D3(BJ) energy after the run (`src/engine/results.rs:59-69`) with
    parameters chosen by method: `pbe`, `pbe0`, `b3lyp`, `scan` have their own; every other
    method, `pbe-vdw` and `b88-vdw` included, uses the `b3lyp` set (s8, a1, a2) =
    (1.7030, 0.3981, 4.4859).
- So, for feature parity with the program, `pbe-vdw` is PBE and `b88-vdw` is BLYP, with no
  dispersion term. PureXC already has specs for all four pieces (`gga/gga_x_pbe.md`,
  `gga/gga_c_pbe.md`, `gga/gga_x_b88.md`, `gga/gga_c_lyp.md`). 05-dft.md's method table
  records the same mapping.

## 2. What the names mean in the literature

### A. vdW-DF with PBE or B88 exchange (the literal meaning)

[K10] (Klimeš, Bowler, Michaelides, J. Phys.: Condens. Matter 22, 022201 (2010),
doi:10.1088/0953-8984/22/2/022201; read as arXiv:0910.0438v1) defines the notation: "we denote
a combination of an exchange functional X with vdW correlation as X-vdW". Its Eq. (1) is

    E_xc = E_x^GGA + E_c^LDA + E_c^nl

with E_c^nl the nonlocal correlation of vdW-DF [D04]. Its Table I lists **PBE-vdW** and
**B88-vdW** by name (S22 mean absolute deviations 54 and 62 meV), next to revPBE-vdW (the
original vdW-DF of [D04]), B86-vdW and the three new functionals PBEκ=1-vdW, optPBE-vdW and
optB88-vdW. This paper is the source found for exactly these two names (the search was not exhaustive).

- PBE-vdW = `gga_x_pbe` + LDA correlation + E_c^nl.
- B88-vdW = `gga_x_b88` + LDA correlation + E_c^nl.

[D04] M. Dion, H. Rydberg, E. Schröder, D. C. Langreth, B. I. Lundqvist, Phys. Rev. Lett. 92,
246401 (2004), doi:10.1103/PhysRevLett.92.246401; read as arXiv:cond-mat/0402105 (equation
numbers of the arXiv text):
- E_c = E_c^0 + E_c^nl (Eq. (2)), E_c^0 "in the LDA", E_c^nl = ½ ∫∫ n(r) φ(r, r′) n(r′)
  (Eq. (1)), φ a universal kernel of d = |r − r′| q_0(r) and d′ = |r − r′| q_0(r′) (Eqs.
  (14)–(16)), with asymptote −C/(d² d′² (d² + d′²)), C = 12 (4π/9)³ (Eq. (17)).
- q_0(r) = (ε_xc^0(r) / ε_x^LDA(r)) k_F(r) (Eq. (11)), with
  ε_xc^0 ≈ ε_xc^LDA − ε_x^LDA (Z_ab/9) (∇n/(2 k_F n))², Z_ab = −0.8491 (Eq. (12)),
  ε_x^LDA = −3 k_F/(4π), k_F³ = 3π² n.
- [D04] does not name the LDA correlation parametrization. [T07] does: its Eq. (1),
  E_xc = E_x^revPBE + E_c^LDA + E_c^nl, cites Perdew and Wang, Phys. Rev. B 45, 13244 (1992)
  (PW92) for E_c^LDA, and its Eq. (7) restates [D04] Eqs. (11)–(12) as
  q_0 = −(4π/3) ε_xc^LDA − (Z_ab/9) s² k_F, s = |∇n| / (2 k_F n), with ε_xc^LDA the LDA
  energy per particle at n(r) ([T07] prints "ε_xc^LDA n(r)", the argument; the algebra from
  [D04] Eq. (11)–(12) with ε_x^LDA = −3k_F/(4π) gives this form, so no factor n). So vdW-DF's
  E_c^LDA, and the ε_c^LDA inside q_0, are PW92. [T07] does not say whether PW92's printed
  constants or the extra-digit constants of the PBE code are meant (`lda/lda_c_pw.md` against
  `lda/lda_c_pw_mod.md`; the size of their difference was not measured here); not checked in
  other vdW-DF papers.
- [D04] uses revPBE exchange (`gga_x_pbe_r`, number 102, κ = 1.245).

Spin: [D04] and [K10] treat spin-unpolarized densities. [K11] (Klimeš et al., Phys. Rev. B 83,
195131 (2011), read as arXiv:1102.1358) states "for spin polarized atoms we evaluate the
E_c^nl term on the sum of the two spin-densities". A spin-polarized vdW-DF exists in the
literature (Thonhauser et al., Phys. Rev. Lett. 115, 136402 (2015)); **not read**.

Efficient evaluation of E_c^nl and its potential: Román-Pérez and Soler, Phys. Rev. Lett. 103,
096102 (2009) (cited by [K10] and [K11]; **not read**); the self-consistent potential:
[T07] T. Thonhauser, V. R. Cooper, S. Li, A. Puzder, P. Hyldgaard, D. C. Langreth,
Phys. Rev. B 76, 125112 (2007), doi:10.1103/PhysRevB.76.125112; read as
arXiv:cond-mat/0703442 (from its LaTeX source; equation numbers counted in that text, not
compared with the journal version). Used: Eq. (1), Eq. (7) and its references.

### B. The optimized variants of the same paper

optPBE-vdW and optB88-vdW ([K10]) keep E_c^LDA + E_c^nl and change the exchange:

- optB88: B88's form with μ = 0.22, μ/β = 1.2 → `gga_x_optb88_vdw` (139),
  spec `gga/gga_x_optb88_vdw.md`.
- optPBE: 0.945268 PBE + 0.054732 RPBE with κ = 1.04804, μ = 0.175519 →
  `gga_x_optpbe_vdw` (141), spec `gga/gga_x_optpbe_vdw.md`.
- PBEκ=1: PBE exchange with κ = 1 → `gga_x_pbek1_vdw` (140), a parameter variant of
  `gga/gga_x_pbe.md`; no spec written.
- Later: optB86b-vdW ([K11], `gga_x_optb86b_vdw`, 171, F = 1 + μs²/(1 + μs²)^{4/5},
  μ = β c² = 10/81 = 0.12345679…, the second-order gradient-expansion coefficient, which
  [K11] prints as 0.1234; Libxc reports β = γ = 0.002031519487163032, ω = 0.8, with x = c s,
  c = 2(6π²)^{1/3}). Checked against Libxc: β c² = 0.12345679012345677 (10/81 to one ulp), and
  Libxc's restricted F − 1 at n = 1 agrees with μ s²/(1 + μ s²)^{4/5}, μ = 10/81, to 1.5e−10
  at s = 1e−3 (the rounding of F − 1 there), 3.6e−13 at s = 0.01 and 6e−16 at s = 1. No spec
  written.

A program author who meant "the vdW-DF functionals of the B88 and PBE families" may have meant
these. Nothing in the program's source supports one reading over the other; it implements
neither.

### C. Related vdW-DF forms (context only)

vdW-DF2 (Lee et al., Phys. Rev. B 82, 081101 (2010)): rPW86 exchange (`gga_x_rpw86`) and a
second kernel with a different Z_ab; **not read**, Z_ab value not checked.

### D. Pairwise dispersion corrections (-D)

"PBE-D3(BJ)" and "BLYP-D3(BJ)" (Grimme, Ehrlich, Goerigk, J. Comput. Chem. 32, 1456 (2011),
doi:10.1002/jcc.21759) add an atom-pair energy to the plain functional. Parameters from the
simple-dftd3 parameter table (`assets/parameters.toml` of github.com/dftd3/simple-dftd3,
read; the paper itself was not read): PBE (a1, s8, a2) = (0.4289, 0.7875, 4.4407), the program's
`pbe` values; BLYP (0.4298, 2.6996, 4.2359), which the program does not have. These need
nothing from PureXC beyond PBE and BLYP; they belong to the program's dispersion module. The
repository's precedent for such a term is `disp/wb97x_d_dispersion.md`, which records a
pairwise term that PureXC does not compute so that a caller can add it; a D3(BJ) record would
take the same form.

### E. Tkatchenko–Scheffler

Tkatchenko and Scheffler, Phys. Rev. Lett. 102, 073005 (2009): a pairwise C6 correction whose
coefficients are scaled by Hirshfeld volumes of the self-consistent density. It is commonly
written "PBE+vdW"; whether the paper uses that label was not checked. It needs from PureXC
only PBE; the Hirshfeld partition and free-atom data are outside PureXC.

### F. VV10

VV10 (Vydrov and Van Voorhis, J. Chem. Phys. 133, 244103 (2010); **not read**) is the other
nonlocal correlation in common use. Libxc carries only its two parameters (`nlc_b`,
`nlc_C`, public `xc_func_type` fields) for the 12 functionals with the `vv10` flag
(section 4); Libxc does not evaluate the nonlocal integral. No Libxc functional is named
PBE-VV10 or B88-VV10. PureXC already records VV10 as a building block in `nlc/vv10.md`: the
kernel and its pointwise ingredients, with the double integral itself a non-goal.

## 3. What each reading needs from PureXC

| reading | pbe-vdw | b88-vdw | semilocal pieces | spec status | nonlocal part |
|---|---|---|---|---|---|
| program parity | PBE | BLYP | gga_x_pbe, gga_c_pbe; gga_x_b88, gga_c_lyp | all written | none |
| [K10] literal | PBE-vdW | B88-vdW | gga_x_pbe, gga_x_b88, LDA correlation PW92 ([T07]), plus ε_x^LDA, ε_c^LDA and s for q_0 | exchange written; PW92: `lda/lda_c_pw.md` and `lda/lda_c_pw_mod.md` exist (which constant set is not settled) | vdW-DF1 E_c^nl |
| [K10] optimized | optPBE-vdW | optB88-vdW | gga_x_optpbe_vdw, gga_x_optb88_vdw, LDA correlation | exchange written here | vdW-DF1 E_c^nl |
| -D3(BJ) | PBE-D3(BJ) | BLYP-D3(BJ) | as program parity | all written | atom-pair term outside PureXC |

Notes on the table:

- The design (`docs/superpowers/specs/2026-11-20-xc-functionals-design.md`, Non-goals) lists
  "VV10 nonlocal correlation integrals" as a non-goal and says the library reports the
  semilocal part only. vdW-DF's E_c^nl is the same kind of double integral. Under that design,
  PureXC's share of every vdW-DF reading is the semilocal part plus, at most, a q_0(n, σ)
  point function (with its derivatives, for the potential), which is semilocal and fits the
  library's point layer. This is the pattern `nlc/vv10.md` already follows for VV10 (kernel
  and pointwise ingredients recorded, integral a non-goal), and `disp/wb97x_d_dispersion.md`
  for a pairwise term; a vdW-DF reading would add a `nlc/vdw_df.md` of the same form. Whether
  the user's feature-parity decision extends to the nonlocal kernel is **open, for the
  coordinator**: the program itself has no vdW-DF kernel, so parity with the program does not
  require it.
- q_0 needs ε_xc^LDA = ε_x^LDA + ε_c^LDA, with ε_c^LDA PW92 ([T07], section 2A).

## 4. Size of a full `libxc_*` passthrough

The program's passthroughs (`src/input/parser.rs:1085-1119`) take Libxc numbers:
`libxc_gga x c`, `libxc_mgga x c`, `libxc_hgga id exx`, `libxc_hmgga id exx`. It calls Libxc's
GGA routines for `libxc_gga`, the meta-GGA routines with a null Laplacian for `libxc_mgga`
(`src/dft/libxc.rs:498-600`), and so on. Measured with Libxc 7.0.0: an LDA functional (lda_x)
passed to the GGA routine `xc_gga_exc_vxc` returns zk = vrho = 0, so LDA numbers do not work
through `libxc_gga`.

### Entries in `xc_funcs.h`

The header in the Libxc source tree used for this note (`src/xc_funcs.h`; the tree's
ChangeLog heads "[7.2.0] - unreleased", so it is newer than the 7.0.0 the oracle runs) has
711 `#define XC_…` entries, all with distinct numbers. By name prefix:

| family | exchange (X) | correlation (C) | exchange-correlation (XC) | kinetic (K) | total |
|---|---|---|---|---|---|
| LDA | 10 | 50 | 12 | 5 | 77 |
| GGA | 115 | 67 | 35 | 51 | 268 |
| meta-GGA | 111 | 58 | 9 | 13 | 191 |
| hybrid LDA | 1 | — | 4 | — | 5 |
| hybrid GGA | 7 | — | 107 | — | 114 |
| hybrid meta-GGA | 27 | — | 29 | — | 56 |
| total | 271 | 175 | 196 | 69 | 711 |

### What Libxc 7.0.0 provides

Libxc_jll 7.0.0 reports `xc_number_of_functionals` = 679 (all 679 initialize through Libxc.jl).
40 names of the header above do not exist in 7.0.0 (for example `gga_x_gos`,
`mgga_x_ofr2`, `hyb_mgga_x_tpss_erf_goll`), and 8 names of 7.0.0 are not in this header
(`lda_c_1d_csc`, `mgga_x_mvsb`, `mgga_x_ms2bs`, `mgga_x_mk00`, `hyb_gga_xc_opb3lyp`,
`mgga_x_mvsbs`, `gga_xc_th_fl`, `lda_k_gds08_worker`). By family and kind, from the 7.0.0 API:

| family | total | X | C | XC | K | three-dimensional, not kinetic | of those needing the Laplacian | VV10 flag | range-separated (CAM) |
|---|---|---|---|---|---|---|---|---|---|
| LDA | 73 | 10 | 47 | 11 | 5 | 58 | 0 | 0 | 1 |
| hybrid LDA | 3 | — | — | 3 | — | 3 | 0 | 0 | 1 |
| GGA | 258 | 108 | 64 | 35 | 51 | 203 | 0 | 1 | 0 |
| hybrid GGA | 113 | 6 | — | 107 | — | 113 | 0 | 2 | 44 |
| meta-GGA | 181 | 109 | 52 | 8 | 12 | 166 | 30 | 7 | 0 |
| hybrid meta-GGA | 51 | 23 | — | 28 | — | 51 | 4 | 2 | 9 |

Other facts, from the header names that exist in 7.0.0: 7 functionals support only derivative orders [1, 2] (a
potential, no energy); one supports [0, 1, 2, 3]; the rest [0, 1, 2]. The VV10-flagged
functionals are mgga_xc_b97m_v, gga_xc_vv10, mgga_c_scan_rvv10, hyb_gga_xc_wb97x_v,
hyb_gga_xc_lc_vv10, hyb_mgga_xc_wb97m_v, mgga_c_scan_vv10, mgga_c_revscan_vv10,
mgga_xc_vcml_rvv10, hyb_mgga_xc_gas22, mgga_c_scanl_rvv10, mgga_c_scanl_vv10.

### Count for the program's passthroughs

Reachable through the four passthroughs at Libxc 7.0.0 (three-dimensional, not kinetic, and,
for the meta-GGA ones, not needing the Laplacian, since the program passes none):

- `libxc_gga`: 203 GGA functionals (X, C and XC);
- `libxc_mgga`: 166 − 30 = 136 meta-GGA functionals;
- `libxc_hgga`: 113 hybrid GGA functionals (44 of them range-separated; how the program's
  single-`exx` hybrid path treats a range-separated one was not checked);
- `libxc_hmgga`: 51 − 4 = 47 hybrid meta-GGA functionals.

Total 499 functionals (533 if the Laplacian-dependent ones are counted). When this note was
written, `PureXC/specs/` held 19 functional specs. Of the 499, the VV10-flagged ones (12 minus those needing the
Laplacian: mgga_c_scanl_rvv10 and mgga_c_scanl_vv10 need it) are only their semilocal part
in Libxc too.

## 5. Open points

1. Which reading the registry adopts for `pbe-vdw` and `b88-vdw`: program parity (PBE, BLYP;
   nothing new needed) or a vdW-DF reading (needs E_c^nl, a non-goal of the design).
2. Resolved: vdW-DF's LDA correlation is PW92 ([T07] Eq. (1) and its citation; section 2A).
   Left open only: PW92's printed constants (`lda/lda_c_pw.md`) or the PBE code's
   (`lda/lda_c_pw_mod.md`), which [T07] does not settle.
3. Whether to write a `specs/nlc/vdw_df.md` building-block spec in the form of `nlc/vv10.md`:
   the kernel φ(d, d′) of [D04] Eqs. (14)–(17), q_0 of [D04] Eqs. (11)–(12) ([T07] Eq. (7))
   and its derivatives, for a caller's nonlocal integral.
4. Specs not written for the further vdW-DF exchanges: `gga_x_pbek1_vdw`, `gga_x_optb86b_vdw`,
   `gga_x_pbe_r` (revPBE, vdW-DF1; it is in the design's first functional set),
   `gga_x_rpw86` (vdW-DF2), and a stand-alone `gga_x_rpbe`.
