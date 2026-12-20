# Libxc 7.0.0 functional families and PureXC time audit (2026-12-17)

Status: research note, uncommitted. Every claim is tagged **[measured]** (read from the header, git history or job records), **[estimated]** (derived by me from measured numbers, basis stated) or **[guess]** (inferred from names/comments, not verified against a paper).

## Part A. Families

### A.1 Source check and counts

- Header `xc_funcs.h` (Libxc 7.0.0, `xc_version.h`) defines **678** IDs [measured]. By kind: X 256, C 163, XC 192, K 67; by family: LDA 71, hybrid LDA 4, GGA 258, hybrid GGA 113, MGGA 181, hybrid MGGA 51 [measured]. The comments carry no "deprecated" marker (0 hits) [measured]. The 52 old names in `xc_funcs_removed.h` are renames/aliases of IDs already in the 678 (for example 38/39, 83, 160, 229, 506/507, 547...), so the 678 contain **no alias IDs** [measured].
- The public functionals page (Libxc documentation, version navigation shows 7.2.0) was fetched. It states no total and no count of 378 [measured]. Its sections list more entries than the 7.0.0 header (my tally of the section sizes, which came from a text summary and so is approximate, is about 700: LDA 77, hybrid LDA 5, GGA 268, hybrid GGA ~114, MGGA 191, hybrid MGGA 56). The excess is consistent with the page documenting a newer release than the installed header [estimated]. The 7.0.0 header total of 678 is the number to plan against.
- **378 not reproduced.** Subsets of the header I tried: X only 256; C only 163; XC only 192; C+XC 355; non-kinetic 611; non-hybrid 510; non-hybrid non-kinetic 443; GGA+hybrid GGA 371; same plus hybrid LDA 375. None gives 378 [measured]. The user's 378 may come from another release (an older release had fewer IDs) or a different filter; I could not identify it [unverified].
- "33 already in PureXC": by Libxc ID, PureXC implements **26** header IDs: lda_x, lda_c_pw, lda_c_pw_mod, lda_c_vwn, lda_c_vwn_rpa, lda_c_pz, lda_x_erf, gga_x_pbe, gga_c_pbe, gga_x_b88, gga_c_lyp, gga_c_p86, gga_x_mpw91, gga_x_optb88_vdw, gga_x_optpbe_vdw, hyb_gga_xc_b3lyp, hyb_gga_xc_wb97x_d, mgga_x/c_tpss, mgga_x/c_scan, mgga_x/c_m06_l, hyb_mgga_x_m06_2x, mgga_c_m06_2x, hyb_mgga_xc_wb97m_v [measured from src, specs and the bench NATIVE_IDS table]. The rest of the "33" are composites with no Libxc ID of their own (b2plyp, dsd_pbep86, mpw2plyp, pbe, pbe_vdw, b88_vdw, the XC sums tpss/scan/m06l/m062x) [measured]. Remaining to implement: **652 IDs**. (lda_c_1d_csc is probed as unavailable in the bench, so it is counted as not implemented.)

### A.2 How families were formed

Rule: a family is a set of IDs that share one formula shape and differ in parameters, or are linear mixes of pieces with the same shape. Grouping was done by name/comment patterns (a rule file ordered first-match). I did not read papers for the whole list; the "confidence" column says what the grouping rests on. Buckets whose members are only *similar in kind* (for example "GGA single x", "LDA single", "mGGA misc singles", "GGA_K_single") are **bins of singletons**, not families: each ID there is its own formula. "Shapes (est.)" is my estimate of the number of distinct formulas to write inside a bucket (a bucket of pure parameter variants = 1).

Result [estimated; grouping rules are measured, shape counts are my judgement]:

- 75 buckets = 69 named families (each with at least 2 IDs; some, like "PBE-form", contain a few extra distinct formulas) + 6 singleton bins holding 98 IDs.
- **About 253 distinct formula shapes** for the 652 IDs (98 true singletons + about 155 inside the 69 families). That leaves about **399 IDs that are parameter variants** of some other ID's shape.
- 248 of the 652 IDs sit in buckets whose base machinery already exists in PureXC (partly or fully): about 58 of the 253 shapes.

### A.3 Family table, ranked by IDs (most IDs per new shape first within the ordering of size)

Machinery column: what PureXC has today (checked in src: erf attenuation only for LDA exchange in `lda/erf_attenuation.jl`; exp/log/atan/cbrt/sqrt through PureTaylor; no Laplacian input anywhere; no Lambert W, Airy, or exponential integral). Flags: NL nonlocal, LAP Laplacian, SPF special function, IMP implicit solve.

| IDs | Family / bucket | Shapes (est.) | PureXC machinery today | Flags / notes | Confidence |
|---:|---|---:|---|---|---|
| 47 | global hybrids from existing pieces (B3/B1/PBE0-type) | 9 | partial | new component pieces needed (PW91 x/c, OPTX, XPBE, APBE, PBEint, PBEsol...), then params only | paper-checked? no: header-evident (names/fractions) |
| 32 | mGGA misc singles | 32 | no | several: Laplacian/solve possible in some | guess (each its own formula) |
| 30 | B97-type power series GGA (B97/SB98/HCTH/HJS-B97x/wB97 non-D) | 3 | partial (wb97x_d has B97 series + range sep) | wB97 members use erf attenuation (exists); wB97X-V counted under VV10 | header-evident + known papers |
| 28 | LDA single | 28 | no | some need special fns (see notes) | guess |
| 27 | PBE-form kappa/mu parameter variants (exchange) | 13 | partial (pbe_x) | ~14 IDs are pure (kappa,mu); rest each own F(s) | header-evident for names with 'PBE_'/'LAMBDA'; rest guess |
| 26 | KTBM-learned-mGGA(26) | 1 | no | none expected | guess (one learned form, 26 coefficient sets; verify in paper) |
| 24 | wPBEh/HSE/HJS/LC-wPBE (erfc-attenuated PBE exchange hole) | 3 | no (only LDA erf attenuation exists) | SPF: erfc, exp, E1/Ei in HJS and wPBEh hole; ~ | guess |
| 24 | BC95/B94/KCIS-type meta correlation + hybrids | 7 | no | Laplacian none; B94 & KCIS: none | guess |
| 21 | CAM/LC-B88-LYP range-separated hybrids | 3 | partial (b88, lyp, erf attenuation for LDA) | SPF erf/atan in omega-B88 attenuation | header-evident |
| 19 | PBE-correlation beta/param variants + spin corrections | 6 | partial (pbe_c) | none | header-evident |
| 18 | GGA_K_TFvW-gamma | 1 | no | ABSP* depend on particle number N | guess |
| 17 | r-SCAN/r2SCAN etc (SCAN variants) | 4 | partial (scan_x, scan_c) | none (switch-function changes) | header-evident |
| 17 | MS/MVS-type exchange | 3 | no | none | header-evident |
| 16 | GGA single x | 16 | no |  | guess |
| 15 | TPSS variants | 4 | partial (tpss) | none | header-evident |
| 15 | Becke-Roussel (BR89 hole; Laplacian + implicit solve) | 5 | no | LAP + IMP (solve for x; 2D PRHG07/JS17 variants) | paper-known (BR89 depends on laplacian) |
| 14 | M05/M06-type | 2 | partial (m06 kernels) | none | header-evident |
| 14 | GGA_K_single | 14 | no |  | guess |
| 12 | GGA_XC other combos | 8 | no |  | guess |
| 10 | VV10-nonlocal-combos | 2 | partial (VV10 + wb97m_v exist) | NL: VV10/rVV10 kernel exists; SCAN-L members LAP | header-evident |
| 10 | MN12/MN15/CF22D-type | 3 | no | none | guess |
| 10 | M08/M11-type | 2 | no | M11 range-separated (erf) | guess |
| 10 | LDA-C UEG interpolation variants (PZ/PW/VWN params) | 1 | yes (pw92,vwn,pz81) | none | header-evident |
| 10 | LDA-C 1D/2D low-dimensional | 8 | no | SPF possibly (1D: exp-integral-like); guess | guess |
| 9 | GGA_K_PBE-like(F(s) rational) | 4 | no |  | guess |
| 8 | tau-B97/HCTH meta-type | 3 | partial | none | guess |
| 8 | erf-GWS PBE short-range (+PW_ERF) | 3 | partial (lda_x_erf) | SPF erf/erfc | guess |
| 8 | Tozer-Handy-type XC | 1 | no |  | guess |
| 8 | N12/SOGGA11-type(GGA series) | 3 | no |  | guess |
| 6 | TM/regTM | 2 | no |  | guess |
| 6 | GGA single c | 6 | no |  | guess |
| 6 | B86-form variants | 1 | partial (b88-like codegen) |  | header-evident |
| 5 | SCAN-L deorbitalized | 1 | partial | LAP (deorbitalization uses nabla^2 n) | guess |
| 5 | OP progressive(4) | 1 | no |  | header-evident |
| 5 | ITYH/SFAT short-range GGA exchange (erf / Yukawa) | 2 | no | SPF erf/atan/exp | header-evident |
| 5 | B88-form variants | 1 | yes (b88_x) |  | header-evident |
| 4 | van Leeuwen-Baerends potential-based | 1 | no | potential-only functionals: no energy density in Libxc for LB94 (flag); check | guess |
| 4 | Wilson-Ivanov/Levy(4) | 2 | no |  | guess |
| 4 | VMT(4) | 1 | no |  | header-evident |
| 4 | Swart S12 | 1 | no |  | header-evident |
| 4 | SSB(4)+sPBE | 1 | no |  | header-evident |
| 4 | MGGA_K_CSK(4) | 1 | no | LAP guess | guess |
| 4 | LDA_K_TF-type | 4 | no |  | guess |
| 4 | LDA-C electron-proton epc(4) | 1 | no | needs second density input (not pointwise XC of one electron density) | header-evident |
| 4 | LDA-C Chachiyo/Karasiev(4) | 1 | no |  | header-evident |
| 4 | GGA_K_TW(4) | 1 | no |  | header-evident |
| 4 | GDME-type | 1 | no |  | header-evident |
| 4 | BEEF-Legendre | 2 | no | Legendre basis in s / (s, alpha); vdW-DF2 nonlocal part not in header ID | guess |
| 3 | oB97-D-style (Goerigk-Grimme o*-D) | 1 | partial | composite | header-evident |
| 3 | PW91-form | 1 | no | exp(-100 s^2) term | header-evident |
| 3 | PW86-form variants | 1 | no |  | header-evident |
| 3 | P86 variants(3) | 1 | yes (p86_c) | only changes ftilde/VWN pairing | header-evident |
| 3 | NCAP/CAP(3) | 1 | no |  | header-evident |
| 3 | LDA-XC finite-T / param fits | 3 | no |  | guess |
| 3 | FT97(4) | 1 | no |  | header-evident |
| 2 | acGGA(2) | 1 | no |  | header-evident (name pairs) |
| 2 | TCA(2) | 1 | no |  | header-evident (name pairs) |
| 2 | TASK/MTASK | 1 | no |  | header-evident (name pairs) |
| 2 | SG4(2) | 1 | no |  | header-evident (name pairs) |
| 2 | MGGA_K_single | 2 | no |  | header-evident (name pairs) |
| 2 | MGGA_K_PC07(2) | 1 | no |  | header-evident (name pairs) |
| 2 | MGGA_K_L04/L06(2) | 1 | no |  | header-evident (name pairs) |
| 2 | MGGA_K_GEA(2) | 1 | no |  | header-evident (name pairs) |
| 2 | Loos GX | 1 | no |  | header-evident (name pairs) |
| 2 | GGA_K_OL(2) | 1 | no |  | header-evident (name pairs) |
| 2 | GGA_K_LGAP(2) | 1 | no |  | header-evident (name pairs) |
| 2 | GGA_K_FR(2) | 1 | no |  | header-evident (name pairs) |
| 2 | GG99(2) | 1 | no |  | header-evident (name pairs) |
| 2 | GAP(2) | 1 | no |  | header-evident (name pairs) |
| 2 | GAM(2) | 1 | no |  | header-evident (name pairs) |
| 2 | DK87(2) | 1 | no |  | header-evident (name pairs) |
| 2 | Chachiyo(2 GGA) | 1 | no |  | header-evident (name pairs) |
| 2 | Airy-gas(2) | 1 | no |  | header-evident (name pairs) |
| 1 | TM-LYP/LYP variants | 1 | no |  | header-evident (name pairs) |
| 1 | Keal-Tozer(4) | 1 | no |  | header-evident (name pairs) |

Ranked by "IDs per new shape" (variants that ride on one implementation): KTBM-learned (26 IDs / 1), GGA_K TFvW-gamma (18 / 1), B97-type (30 / 3), wPBEh/HSE/HJS (24 / 3), CAM/LC range-separated hybrids (21 / 3), PBEx kappa/mu (27 / 13 but 14 pure), global hybrids (47 / 9 new pieces), M05/M06-type (14 / 2), SCAN variants (17 / 4), MS/MVS (17 / 3), TPSS variants (15 / 4), MN12/MN15/CF22D (10 / 3), M08/M11 (10 / 2), PBE-C variants (19 / 6), LDA-C UEG variants (10 / 1), BC95/KCIS/B94 (24 / 7) [estimated].

### A.4 Top 10 families by ID count (excluding singleton bins)

1. global hybrids from existing pieces: 47
2. B97/SB98/HCTH/wB97 power series: 30
3. PBE-form kappa/mu exchange variants: 27
4. KTBM learned meta-GGA exchange: 26
5. wPBEh/HSE/HJS/LC-wPBE erfc-attenuated PBE hole: 24
6. BC95/B94/KCIS meta correlation and their hybrids: 24
7. CAM/LC B88-LYP range-separated hybrids: 21
8. PBE-correlation parameter variants: 19
9. GGA kinetic TFvW-gamma: 18
10. SCAN variants (rSCAN, r2SCAN, r4SCAN, r++SCAN, revSCAN, hybrids): 17 (tied with MS/MVS 17)

### A.5 IDs needing machinery beyond pointwise kernels [estimated unless stated]

- **Nonlocal (VV10/rVV10)**: 10 IDs: gga_xc_vv10, hyb_gga_xc_lc_vv10, hyb_gga_xc_wb97x_v, mgga_xc_b97m_v, mgga_c_scan_vv10, mgga_c_revscan_vv10, mgga_c_scan_rvv10, mgga_c_scanl_vv10, mgga_c_scanl_rvv10, mgga_xc_vcml_rvv10 [measured from names]. PureXC already has a VV10 kernel and wb97m_v (the same nonlocal part), so these need only their local parts plus the existing nonlocal call. gga_xc_beefvdw (vdW-DF2 type nonlocal term) is the one case where the nonlocal term is a different (vdW-DF) kernel [guess].
- **Laplacian input (not in PureXC)**: Becke-Roussel family 15 (BR89, BR89_1, explicit variants, BJ06, TB09, RPP09, MBR*, MK00/MK00B, 2D PRHG07/JS17) [BR89's Laplacian dependence is from the paper; exact member list partly guess]; SCAN-L family 5 (deorbitalized, uses the Laplacian) [guess]; meta-GGA kinetic 12 (PC07, GEA2/4, L04/L06, CSK*, PGSL025, RDA; most use the Laplacian) [guess]. About 32 IDs. This needs a new input channel (lapl) through point/array/composite layers, spin handling and the derivative layout.
- **Implicit solve**: Becke-Roussel hole parameter x(y) (the "explicit" variants avoid it) [paper-known]: ~10 IDs.
- **Special functions not in PureXC**: Lambert W (gga_x_am05, gga_c_am05), Airy-gas (gga_x_airy, gga_x_lag): 4 IDs [guess from names/papers]; exponential integral/Ei-type terms in the HJS and wPBEh exchange holes: up to ~24 IDs in the wPBEh/HSE/HJS bucket [guess]. erf/erfc/atan/exp are available (erf attenuation exists for LDA; the GGA attenuation functions of ITYH, wPBEh, CAM need a GGA wrapper but not a new function).
- **Not a pointwise XC of one density**: LDA_C_EPC17/18 (4 IDs, electron-proton correlation, two densities) [header-evident]; GGA_X_LB, LBM, FD_LB94, FD_REVLB94 (van Leeuwen-Baerends: Libxc exposes a potential) [guess]. 8 IDs to scope separately.
- **Particle-number dependent**: GGA_K_ABSP1-4 (in the comment: functions of N) [header-evident]: 4 IDs need an extra scalar parameter.
- **Deprecated / alias IDs**: none flagged in the 678 [measured]; removed names live in `xc_funcs_removed.h`.
- Thus roughly **590 of 652 IDs are pure pointwise** (no NL/LAP/new special function), and about 60 need some new machinery [estimated].

### A.6 Appendix: IDs per bucket

- **global hybrids from existing pieces (B3/B1/PBE0-type)** (47): HYB_GGA_XC_PBE_MOL0 HYB_GGA_XC_PBE_SOL0 HYB_GGA_XC_PBEB0 HYB_GGA_XC_PBE_MOLB0 HYB_GGA_XC_PBE50 HYB_GGA_XC_HFLYP HYB_GGA_XC_B3P86_NWCHEM HYB_GGA_XC_RELPBE0 HYB_GGA_XC_OPB3LYP HYB_GGA_XC_CASE21 HYB_GGA_XC_PBE_2X HYB_GGA_XC_PBE38 HYB_GGA_XC_B3LYP3 HYB_GGA_XC_B3PW91 HYB_GGA_XC_B3P86 HYB_GGA_XC_O3LYP HYB_GGA_XC_MPW1K HYB_GGA_XC_PBEH HYB_GGA_XC_APF HYB_GGA_XC_X3LYP HYB_GGA_XC_B1WC HYB_GGA_XC_MPW3PW HYB_GGA_XC_B1LYP HYB_GGA_XC_B1PW91 HYB_GGA_XC_MPW1PW HYB_GGA_XC_MPW3LYP HYB_GGA_XC_BHANDH HYB_GGA_XC_BHANDHLYP HYB_GGA_XC_MB3LYP_RC04 HYB_GGA_XC_MPWLYP1M HYB_GGA_XC_REVB3LYP HYB_GGA_XC_PBE0_13 HYB_GGA_XC_B3LYPS HYB_GGA_XC_B3LYP_MCM1 HYB_GGA_XC_B3LYP_MCM2 HYB_GGA_XC_HPBEINT HYB_GGA_XC_B3LYP5 HYB_GGA_XC_CAP0 HYB_GGA_XC_MPW1LYP HYB_GGA_XC_MPW1PBE HYB_GGA_XC_KMLYP HYB_GGA_XC_BLYP35 HYB_GGA_XC_B5050LYP HYB_GGA_XC_APBE0 HYB_GGA_XC_HAPBE HYB_GGA_XC_WC04 HYB_GGA_XC_WP04
- **mGGA misc singles** (32): HYB_MGGA_X_DLDF MGGA_C_DLDF MGGA_XC_ZLP MGGA_X_LTA MGGA_X_GVT4 MGGA_X_PKZB MGGA_X_TH MGGA_XC_CC06 MGGA_C_VSXC MGGA_C_PKZB MGGA_X_BLOC MGGA_X_JK MGGA_XC_HLE17 MGGA_X_FT98 MGGA_X_EEL MGGA_X_LAK MGGA_X_VT84 MGGA_XC_LP90 MGGA_C_RMGGAC MGGA_X_MCML MGGA_X_VCML HYB_MGGA_XC_GAS22 MGGA_X_TLDA MGGA_X_EDMGGA MGGA_X_RLDA HYB_MGGA_XC_EDMGGAH MGGA_X_HLTA MGGA_C_HLTAPW HYB_MGGA_X_JS18 HYB_MGGA_X_PJS18 MGGA_X_MGGAC HYB_MGGA_XC_LC_TMLYP
- **B97-type power series GGA (B97/SB98/HCTH/HJS-B97x/wB97 non-D)** (30): GGA_X_HCTH_A GGA_XC_HCTH_407P GGA_XC_HCTH_P76 GGA_XC_HCTH_P14 GGA_XC_B97_GGA1 GGA_C_HCTH_A GGA_XC_HCTH_93 GGA_XC_HCTH_120 GGA_XC_HCTH_147 GGA_XC_HCTH_407 GGA_XC_EDF1 GGA_XC_B97_D HYB_GGA_XC_B97_1P GGA_XC_B97_3C HYB_GGA_XC_WB97X_D3 HYB_GGA_XC_B97 HYB_GGA_XC_B97_1 HYB_GGA_XC_B97_2 HYB_GGA_XC_B97_K HYB_GGA_XC_B97_3 HYB_GGA_XC_SB98_1A HYB_GGA_XC_SB98_1B HYB_GGA_XC_SB98_1C HYB_GGA_XC_SB98_2A HYB_GGA_XC_SB98_2B HYB_GGA_XC_SB98_2C HYB_GGA_XC_HJS_B97X HYB_GGA_XC_WB97 HYB_GGA_XC_WB97X GGA_X_HJS_B97X
- **LDA single** (28): LDA_C_WIGNER LDA_C_RPA LDA_C_HL LDA_C_GL LDA_C_XALPHA LDA_C_VBH LDA_XC_TETER93 LDA_C_ML1 LDA_C_ML2 LDA_C_GOMBAS LDA_C_RC04 LDA_XC_ZLP LDA_C_LP96 LDA_C_W20 LDA_X_REL LDA_XC_LP_A LDA_XC_LP_B LDA_X_RAE LDA_C_MCWEENY LDA_C_BR78 LDA_C_PK09 LDA_C_OW_LYP LDA_C_OW LDA_C_GK72 LDA_C_PMGB06 LDA_XC_TIH LDA_X_YUKAWA LDA_X_SLOC
- **PBE-form kappa/mu parameter variants (exchange)** (27): GGA_X_BCGP GGA_X_LAMBDA_OC2_N GGA_X_LAMBDA_CH_N GGA_X_LAMBDA_LO_N GGA_X_Q2D GGA_X_PBE_MOL GGA_X_PBE_TCA GGA_X_PBEINT GGA_X_PBE_R GGA_X_PBE_SOL GGA_X_RPBE GGA_X_PBEA GGA_X_MPBE GGA_X_XPBE GGA_X_PBE_JSJR GGA_X_2D_PBE GGA_X_PBEK1_VDW GGA_X_RGE2 GGA_X_LSPBE GGA_X_LSRPBE GGA_X_APBE GGA_X_PBEFE GGA_X_PBETRANS GGA_X_PBE_MOD GGA_X_PBE_GAUSSIAN GGA_X_PBEPOW GGA_X_Q1D
- **KTBM-learned-mGGA(26)** (26): MGGA_X_KTBM_0 MGGA_X_KTBM_1 MGGA_X_KTBM_2 MGGA_X_KTBM_3 MGGA_X_KTBM_4 MGGA_X_KTBM_5 MGGA_X_KTBM_6 MGGA_X_KTBM_7 MGGA_X_KTBM_8 MGGA_X_KTBM_9 MGGA_X_KTBM_10 MGGA_X_KTBM_11 MGGA_X_KTBM_12 MGGA_X_KTBM_13 MGGA_X_KTBM_14 MGGA_X_KTBM_15 MGGA_X_KTBM_16 MGGA_X_KTBM_17 MGGA_X_KTBM_18 MGGA_X_KTBM_19 MGGA_X_KTBM_20 MGGA_X_KTBM_21 MGGA_X_KTBM_22 MGGA_X_KTBM_23 MGGA_X_KTBM_24 MGGA_X_KTBM_GAP
- **wPBEh/HSE/HJS/LC-wPBE (erfc-attenuated PBE exchange hole)** (24): GGA_X_HJS_B88_V2 HYB_GGA_XC_HSE03 HYB_GGA_XC_HSE06 HYB_GGA_XC_HJS_PBE HYB_GGA_XC_HJS_PBE_SOL HYB_GGA_XC_HJS_B88 HYB_GGA_XC_LRC_WPBEH HYB_GGA_XC_LCY_PBE HYB_GGA_XC_LRC_WPBE HYB_GGA_XC_LC_WPBE HYB_GGA_XC_HSE12 HYB_GGA_XC_HSE12S HYB_GGA_XC_HSE_SOL HYB_GGA_XC_LC_WPBE_WHS HYB_GGA_XC_LC_WPBEH_WHS HYB_GGA_XC_LC_WPBE08_WHS HYB_GGA_XC_LC_WPBESOL_WHS GGA_X_WPBEH GGA_X_HJS_PBE GGA_X_HJS_PBE_SOL GGA_X_HJS_B88 HYB_GGA_XC_WHPBE0 HYB_GGA_XC_CAM_PBEH HYB_GGA_XC_CAMY_PBEH
- **BC95/B94/KCIS-type meta correlation + hybrids** (24): MGGA_C_CS MGGA_C_BC95 MGGA_C_CC MGGA_C_CCALDA HYB_MGGA_XC_BR3P86 MGGA_C_B94 HYB_MGGA_XC_B94_HYB HYB_MGGA_XC_B88B95 HYB_MGGA_XC_B86B95 HYB_MGGA_XC_PW86B95 HYB_MGGA_XC_BB1K HYB_MGGA_XC_MPW1B95 HYB_MGGA_XC_MPWB1K HYB_MGGA_XC_X1B95 HYB_MGGA_XC_XB1K HYB_MGGA_XC_PW6B95 HYB_MGGA_XC_PWB6K MGGA_C_KCIS HYB_MGGA_XC_B0KCIS HYB_MGGA_XC_MPW1KCIS HYB_MGGA_XC_MPWKCIS1K HYB_MGGA_XC_PBE1KCIS MGGA_C_B88 MGGA_C_KCISK
- **CAM/LC-B88-LYP range-separated hybrids** (21): HYB_GGA_XC_CAM_O3LYP HYB_GGA_XC_LC_BLYP HYB_GGA_XC_CAM_B3LYP HYB_GGA_XC_TUNED_CAM_B3LYP HYB_GGA_XC_CAMY_BLYP HYB_GGA_XC_QTP17 HYB_GGA_XC_LCY_BLYP HYB_GGA_XC_CAMY_B3LYP HYB_GGA_XC_CAM_QTP_01 HYB_GGA_XC_CAM_QTP_00 HYB_GGA_XC_CAM_QTP_02 HYB_GGA_XC_LC_QTP HYB_GGA_XC_LB07 HYB_GGA_XC_RCAM_B3LYP HYB_GGA_XC_CAMH_B3LYP GGA_C_LYPR HYB_GGA_XC_LC_BLYP_EA HYB_GGA_XC_LC_BOP HYB_GGA_XC_LC_PBEOP HYB_GGA_XC_LC_BLYPR HYB_GGA_XC_MCAM_B3LYP
- **PBE-correlation beta/param variants + spin corrections** (19): GGA_C_Q2D GGA_C_ZPBEINT GGA_C_PBEINT GGA_C_ZPBESOL GGA_C_SPBE GGA_C_PBE_SOL GGA_C_XPBE GGA_C_PBE_JRGX GGA_C_RGE2 GGA_C_APBE GGA_C_PBE_VWN GGA_C_PBELOC GGA_C_PBEFE GGA_C_PBE_MOL GGA_C_PBE_GAUSSIAN GGA_C_ZVPBEINT GGA_C_ZVPBESOL GGA_C_TM_PBE GGA_C_ZVPBELOC
- **GGA_K_TFvW-gamma** (18): GGA_K_TFVW GGA_K_ABSP3 GGA_K_ABSP4 GGA_K_VW GGA_K_GE2 GGA_K_GOLDEN GGA_K_YT65 GGA_K_BALTIN GGA_K_LIEB GGA_K_ABSP1 GGA_K_ABSP2 GGA_K_GR GGA_K_LUDENA GGA_K_GP85 GGA_K_GDS08 GGA_K_GHDS10 GGA_K_GHDS10R GGA_K_TFVW_OPT
- **r-SCAN/r2SCAN etc (SCAN variants)** (17): HYB_MGGA_X_SCAN0 MGGA_X_RSCAN MGGA_C_RSCAN MGGA_X_R2SCAN MGGA_C_R2SCAN GGA_C_SCAN_E0 MGGA_X_REVSCAN MGGA_C_REVSCAN HYB_MGGA_X_REVSCAN0 MGGA_C_R2SCAN01 MGGA_X_R2SCAN01 MGGA_X_RPPSCAN MGGA_C_RPPSCAN MGGA_X_R4SCAN HYB_MGGA_XC_R2SCANH HYB_MGGA_XC_R2SCAN0 HYB_MGGA_XC_R2SCAN50
- **MS/MVS-type exchange** (17): MGGA_X_MS0 MGGA_X_MS1 MGGA_X_MS2 HYB_MGGA_X_MS2H MGGA_X_MS2_REV MGGA_X_MVS MGGA_X_MS2B MGGA_X_MS2BS MGGA_X_MVSB MGGA_X_MVSBS HYB_MGGA_X_MVSH MGGA_X_MSPBEL MGGA_X_RMSPBEL MGGA_X_MSRPBEL MGGA_X_RMSRPBEL MGGA_X_MSB86BL MGGA_X_RMSB86BL
- **GGA single x** (16): GGA_X_EV93 GGA_X_AK13 GGA_X_BPCCAC GGA_X_G96 GGA_X_OPTX GGA_X_LG93 GGA_X_WC GGA_X_AM05 GGA_X_BAYESIAN GGA_X_SOGGA GGA_X_C09X GGA_X_OL2 GGA_X_HTBS GGA_X_ECMV92 GGA_X_BKL1 GGA_X_BKL2
- **TPSS variants** (15): MGGA_XC_OTPSS_D GGA_C_REGTPSS MGGA_X_REVTPSS MGGA_C_REVTPSS MGGA_XC_TPSSLYP1W MGGA_X_MODTPSS MGGA_C_TPSSLOC MGGA_X_RTPSS MGGA_C_TPSS_GAUSSIAN HYB_MGGA_XC_TPSS0 HYB_MGGA_XC_TPSSH HYB_MGGA_XC_REVTPSSH MGGA_X_SA_TPSS HYB_MGGA_XC_TPSS1KCIS MGGA_X_REGTPSS
- **Becke-Roussel (BR89 hole; Laplacian + implicit solve)** (15): MGGA_X_BR89 MGGA_X_BJ06 MGGA_X_TB09 MGGA_X_RPP09 MGGA_X_2D_PRHG07 MGGA_X_2D_PRHG07_PRP10 MGGA_X_BR89_1 MGGA_X_MK00 MGGA_X_MK00B MGGA_X_BR89_EXPLICIT MGGA_X_BR89_EXPLICIT_1 MGGA_X_2D_JS17 MGGA_X_MBRXC_BG MGGA_X_MBRXH_BG MGGA_X_MBR
- **M05/M06-type** (14): MGGA_C_M06_HF MGGA_C_M06 MGGA_C_M05 MGGA_C_M05_2X MGGA_X_REVM06_L MGGA_C_REVM06_L HYB_MGGA_X_REVM06 MGGA_C_REVM06 HYB_MGGA_X_M06_SX MGGA_C_M06_SX HYB_MGGA_X_M05 HYB_MGGA_X_M05_2X HYB_MGGA_X_M06_HF HYB_MGGA_X_M06
- **GGA_K_single** (14): GGA_K_MEYER GGA_K_RATIONAL_P GGA_K_PG1 GGA_K_PEARSON GGA_K_DK GGA_K_PERDEW GGA_K_VSK GGA_K_VJKS GGA_K_ERNZERHOF GGA_K_LC94 GGA_K_LLP GGA_K_THAKKAR GGA_K_LKT GGA_K_VT84F
- **GGA_XC other combos** (12): GGA_XC_KT2 GGA_XC_XLYP GGA_XC_KT1 GGA_XC_PBE1W GGA_XC_MPWLYP1W GGA_XC_PBELYP1W GGA_XC_NCAP GGA_XC_MOHLYP GGA_XC_MOHLYP2 HYB_GGA_XC_EDF2 GGA_XC_HLE16 GGA_XC_KT3
- **VV10-nonlocal-combos** (10): MGGA_XC_B97M_V GGA_XC_VV10 MGGA_C_SCAN_RVV10 HYB_GGA_XC_WB97X_V HYB_GGA_XC_LC_VV10 MGGA_C_SCAN_VV10 MGGA_C_REVSCAN_VV10 MGGA_XC_VCML_RVV10 MGGA_C_SCANL_RVV10 MGGA_C_SCANL_VV10
- **MN12/MN15/CF22D-type** (10): MGGA_C_MN12_SX MGGA_C_MN12_L MGGA_X_MN12_L HYB_MGGA_X_MN12_SX MGGA_X_MN15_L MGGA_C_MN15_L HYB_MGGA_X_MN15 MGGA_C_MN15 HYB_MGGA_X_CF22D MGGA_C_CF22D
- **M08/M11-type** (10): MGGA_C_M11_L MGGA_C_M11 MGGA_C_M08_SO MGGA_C_M08_HX MGGA_C_REVM11 MGGA_X_M11_L HYB_MGGA_X_M08_HX HYB_MGGA_X_M08_SO HYB_MGGA_X_M11 HYB_MGGA_X_REVM11
- **LDA-C UEG interpolation variants (PZ/PW/VWN params)** (10): LDA_C_PZ_MOD LDA_C_OB_PZ LDA_C_OB_PW LDA_C_PW_RPA LDA_C_VWN_1 LDA_C_VWN_2 LDA_C_VWN_3 LDA_C_VWN_4 LDA_C_UPW92 LDA_C_RPW92
- **LDA-C 1D/2D low-dimensional** (10): LDA_C_2D_AMGB LDA_C_2D_PRM LDA_C_1D_CSC LDA_X_2D LDA_X_1D_SOFT LDA_C_1D_LOOS LDA_XC_1D_EHWLRG_1 LDA_XC_1D_EHWLRG_2 LDA_XC_1D_EHWLRG_3 LDA_X_1D_EXPONENTIAL
- **GGA_K_PBE-like(F(s) rational)** (9): GGA_K_REVAPBEINT GGA_K_APBEINT GGA_K_REVAPBE GGA_K_APBE GGA_K_TKVLN GGA_K_PBE3 GGA_K_PBE4 GGA_K_EXP4 GGA_K_PBE2
- **tau-B97/HCTH meta-type** (8): MGGA_X_TAU_HCTH HYB_MGGA_X_BMK GGA_C_BMK GGA_C_TAU_HCTH HYB_MGGA_X_TAU_HCTH GGA_C_HYB_TAU_HCTH MGGA_X_B00 HYB_MGGA_XC_B98
- **erf-GWS PBE short-range (+PW_ERF)** (8): HYB_LDA_XC_LDA0 HYB_LDA_XC_CAM_LDA0 HYB_LDA_XC_BN05 HYB_LDA_X_ERF LDA_C_PW_ERF GGA_X_PBE_ERF_GWS HYB_GGA_X_PBE_ERF_GWS GGA_C_PBE_ERF_GWS
- **Tozer-Handy-type XC** (8): GGA_XC_TH1 GGA_XC_TH2 GGA_XC_TH3 GGA_XC_TH4 GGA_XC_TH_FL GGA_XC_TH_FC GGA_XC_TH_FCFO GGA_XC_TH_FCO
- **N12/SOGGA11-type(GGA series)** (8): GGA_C_N12_SX GGA_C_N12 HYB_GGA_X_N12_SX GGA_X_N12 GGA_X_SOGGA11 GGA_C_SOGGA11 GGA_C_SOGGA11_X HYB_GGA_X_SOGGA11_X
- **TM/regTM** (6): MGGA_C_TM MGGA_C_RREGTM MGGA_X_TM MGGA_X_REGTM MGGA_X_REVTM MGGA_C_REVTM
- **GGA single c** (6): GGA_C_AM05 GGA_C_LM GGA_C_OPTC GGA_C_CCDF GGA_C_CS1 GGA_C_MGGAC
- **B86-form variants** (6): GGA_X_B86_R GGA_X_B86 GGA_X_B86_MGC GGA_X_2D_B86_MGC GGA_X_2D_B86 GGA_X_OPTB86B_VDW
- **SCAN-L deorbitalized** (5): MGGA_X_SCANL MGGA_X_REVSCANL MGGA_C_SCANL MGGA_X_R2SCANL MGGA_C_R2SCANL
- **OP progressive(4)** (5): GGA_C_OP_XALPHA GGA_C_OP_G96 GGA_C_OP_PBE GGA_C_OP_B88 GGA_C_OP_PW91
- **ITYH/SFAT short-range GGA exchange (erf / Yukawa)** (5): GGA_X_ITYH GGA_X_SFAT GGA_X_SFAT_PBE GGA_X_ITYH_OPTX GGA_X_ITYH_PBE
- **B88-form variants** (5): GGA_X_2D_B88 GGA_X_MB88 GGA_X_B88_6311G GGA_X_EB88 GGA_X_B88M
- **van Leeuwen-Baerends potential-based** (4): GGA_X_LB GGA_X_LBM GGA_X_FD_LB94 GGA_X_FD_REVLB94
- **Wilson-Ivanov/Levy(4)** (4): GGA_C_WL GGA_C_WI GGA_C_WI0 GGA_C_W94
- **VMT(4)** (4): GGA_X_VMT84_GE GGA_X_VMT84_PBE GGA_X_VMT_GE GGA_X_VMT_PBE
- **Swart S12** (4): GGA_X_S12G HYB_GGA_X_S12H HYB_GGA_X_CAM_S12G HYB_GGA_X_CAM_S12H
- **SSB(4)+sPBE** (4): GGA_X_SSB_SW GGA_X_SSB GGA_X_SSB_D GGA_X_REVSSB_D
- **MGGA_K_CSK(4)** (4): MGGA_K_CSK1 MGGA_K_CSK4 MGGA_K_CSK_LOC1 MGGA_K_CSK_LOC4
- **LDA_K_TF-type** (4): LDA_K_TF LDA_K_LP LDA_K_ZLP LDA_K_LP96
- **LDA-C electron-proton epc(4)** (4): LDA_C_EPC17 LDA_C_EPC17_2 LDA_C_EPC18_1 LDA_C_EPC18_2
- **LDA-C Chachiyo/Karasiev(4)** (4): LDA_C_CHACHIYO LDA_C_CHACHIYO_MOD LDA_C_KARASIEV_MOD LDA_C_KARASIEV
- **GGA_K_TW(4)** (4): GGA_K_TW1 GGA_K_TW2 GGA_K_TW3 GGA_K_TW4
- **GDME-type** (4): MGGA_X_GDME_NV MGGA_X_GDME_0 MGGA_X_GDME_KOS MGGA_X_GDME_VT
- **BEEF-Legendre** (4): MGGA_X_MBEEF MGGA_X_MBEEFVDW GGA_X_BEEFVDW GGA_XC_BEEFVDW
- **oB97-D-style (Goerigk-Grimme o*-D)** (3): GGA_XC_OPBE_D GGA_XC_OPWLYP_D GGA_XC_OBLYP_D
- **PW91-form** (3): GGA_X_PW91 GGA_C_PW91 GGA_X_PW91_MOD
- **PW86-form variants** (3): GGA_X_LV_RPW86 GGA_X_PW86 GGA_X_RPW86
- **P86 variants(3)** (3): GGA_C_P86_FT GGA_C_P86VWN GGA_C_P86VWN_FT
- **NCAP/CAP(3)** (3): GGA_X_NCAP GGA_X_CAP GGA_X_NCAPR
- **LDA-XC finite-T / param fits** (3): LDA_XC_KSDT LDA_XC_CORRKSDT LDA_XC_GDSMFB
- **FT97(4)** (3): GGA_C_FT97 GGA_X_FT97_A GGA_X_FT97_B
- **acGGA(2)** (2): GGA_C_ACGGA GGA_C_ACGGAP
- **TCA(2)** (2): GGA_C_REVTCA GGA_C_TCA
- **TASK/MTASK** (2): MGGA_X_TASK MGGA_X_MTASK
- **SG4(2)** (2): GGA_X_SG4 GGA_C_SG4
- **MGGA_K_single** (2): MGGA_K_PGSL025 MGGA_K_RDA
- **MGGA_K_PC07(2)** (2): MGGA_K_PC07 MGGA_K_PC07_OPT
- **MGGA_K_L04/L06(2)** (2): MGGA_K_L04 MGGA_K_L06
- **MGGA_K_GEA(2)** (2): MGGA_K_GEA2 MGGA_K_GEA4
- **Loos GX** (2): MGGA_X_GX MGGA_X_PBE_GX
- **GGA_K_OL(2)** (2): GGA_K_OL1 GGA_K_OL2
- **GGA_K_LGAP(2)** (2): GGA_K_LGAP GGA_K_LGAP_GE
- **GGA_K_FR(2)** (2): GGA_K_FR_B88 GGA_K_FR_PW86
- **GG99(2)** (2): GGA_X_GG99 GGA_X_KGG99
- **GAP(2)** (2): GGA_C_GAPC GGA_C_GAPLOC
- **GAM(2)** (2): GGA_X_GAM GGA_C_GAM
- **DK87(2)** (2): GGA_X_DK87_R1 GGA_X_DK87_R2
- **Chachiyo(2 GGA)** (2): GGA_X_CHACHIYO GGA_C_CHACHIYO
- **Airy-gas(2)** (2): GGA_X_AIRY GGA_X_LAG
- **TM-LYP/LYP variants** (1): GGA_C_TM_LYP
- **Keal-Tozer(4)** (1): GGA_X_KT1

## Part B. Time audit of the recent functionals

### B.1 Sources and limits

- Git history of PureXC on main since 12-03 (221 commits; author dates, which differ from push order after rebases, so windows are approximate) [measured].
- Job records of the local job queue: 693 job directories, 591 with a start and end. Fields used: submit time (mtime of the cmd file), start, end, state, name, working directory [measured]. Waiting = start minus submit, i.e. time queued behind the lock/slots. Remote Linux timing runs run over ssh and are **not** in these records, so Linux timing time is only visible through commit gaps [measured absence; estimates below]. Review time, planning and idle time are not recorded anywhere; they appear only as gaps between commits [not measurable].
- Job categories (mutation, StrictMode, timing, code shape, gate) are assigned by regular expressions on job names; the sums are therefore [estimated], the raw hours are [measured].

### B.2 Per-functional windows (wall clock, local time, 12-12 to 12-16)

| Functional(s) | Plan to last follow-up (git) | Local jobs: count / run / queue wait (jobs of that functional's worktrees) | Commits by subject (impl / proof / timing+gate / docs) |
|---|---|---|---|
| TPSS x/c + meta-GGA tau layer | plan 12-12 06:34, TPSS x 12-13 01:33, x86 speed record 12-13 07:25, last proof commit 12-14 10:44: about 52 h | 28 jobs, 9.3 h run, 8.7 h wait (12-12 21:58 to 12-14 03:19) | 10 / 5 / 4 / 1 (tau layer included) |
| SCAN x/c | plan 12-12 09:06, helpers 12-13 13:42, last (coverage floor) 12-14 05:26: about 44 h, overlapping TPSS | 29 jobs, 2.4 h run, 11.7 h wait | 11 / 15 / 7 / 5 |
| M06-L x/c | plan 12-14 00:49, kernels 02:25, x 05:46, c 09:49, composite 14:21, coverage 15:24: about 14.6 h | 85 jobs, 4.0 h run, 8.1 h wait (01:04 to 19:39) | 7 / 4 / 0 / 3 |
| M06-2X x/c (reuses M06 kernels) | first commit about 15:30 (after M06-L), composite 21:01, speed records 22:36: about 7 h | 10 jobs, 0.9 h run, 0 wait | 3 / 0 / 1 / 0 |
| wb97x_d, wb97m_v, pbe_vdw, b88_vdw local parts | two commits at 12-16 15:12 and 15:13 (plan file is in the commit), speed-up 21:00, coverage floors 21:48: 6.6 h after landing; jobs in the two worktrees ran 12:26 to 20:46 (about 8 h) | 45 jobs, 3.2 h run | 2 / 1 / 3 / 0 |
| VV10 nonlocal (not on main yet, 12-17) | in progress | 58 jobs, 3.2 h run, 1.3 h wait since 12-16 14:58 | none landed |
| PZ81, P86, mPW91, DSD-PBEP86, mPW2PLYP (12-05 to 12-07) | impl 12-06 01:23 to 12-06 17:30; Libxc comparison 12-07 10:59, gate commit 12-07 12:03, re-run gate **12-12 04:13** (five days later) | not separated | [not classified] |

Aggregate [measured]: 8 IDs (TPSS, SCAN, M06-L, M06-2X, two each) plus the meta-GGA tau layer, CI sharding and code-shape infrastructure landed between 12-12 06:34 and 12-14 22:36 = about 64 h wall, i.e. about 8 h wall per ID including infrastructure [estimated, because infrastructure is shared]. The second M06 pair cost about half of the first pair (7 h vs 14.6 h), the measured saving from reusing one kernel set [estimated].

### B.3 Split of the time (all 591 finished jobs, 12-12 to 12-17)

| Bucket | Hours | Basis |
|---|---:|---|
| Local job run time | 43.8 | [measured] sum of end minus start |
| Local queue wait (submit to start) | 91.1 | [measured]; 37 jobs queued over 30 min account for 52.5 h |
| Run hours of jobs in state failed (rc not 0) | 12.6 in 78 jobs | [measured]. Cause not examined; Libxc-comparison jobs can exit non-zero by design, so not all are wasted. Two TPSS Libxc-row jobs alone: 3.2 h + 4.4 h |
| Timing / A-B / gate-speed jobs, run | about 16.7 | [estimated] by name; with about 39.9 h queue wait |
| Mutation + StrictMode + code-shape + allocation + coverage jobs, run | about 8.6 | [estimated] by name (mutation 2.5, StrictMode 2.2, code shape 3.2, allocation 0.5, coverage 0.2) |
| Plain test/file jobs, run | about 2 | [estimated] |
| Implementation, review, planning, idle | not recorded | The commit subjects since 12-12 split as about 42 implementation, 40 proof (tests, budgets, StrictMode, coverage), 23 timing/gate/record, 10 docs, 5 CI/infrastructure commits [estimated from subject keywords]; commit counts are not durations. |
| CI waits | not recorded locally | CI was restructured twice (8 shards, then run per changed package within 30 minutes) [measured from commit subjects]; wait durations unknown |

### B.4 Top 3 time sinks

1. **Timing and gate cycles** (Mac and Linux). Local timing/A-B jobs ran about 16.7 h and waited about 39.9 h in the queue; the TPSS Libxc-row jobs alone ran 7.6 h in state failed; commits after landing re-run, re-record and re-pin the speed gate repeatedly (for example the gate for PZ81/P86/mPW91/double hybrids was re-run five days after those landed; tau-layer reference caches re-timed at new seeds) [measured counts; attribution estimated]. The Linux share is invisible to the local records.
2. **Queue contention** (locks/slots for timing and heavy proofs): 91.1 h of waiting against 43.8 h of running, concentrated in SCAN (11.7 h), TPSS (8.7 h), M06-L (8.1 h) [measured]. Several functionals were developed in parallel worktrees, so waiting is not the same as idle, but the SCAN/TPSS windows (44 h and 52 h wall for 2 IDs each) are mostly this waiting plus proof loops [estimated].
3. **Proof upkeep that is per-functional but shared in structure**: code-shape budgets (two hosts), StrictMode scans, mutation matching ("match mutation finds to the source" appears for TPSS and SCAN), coverage floors, allocation checks. Run time about 8.6 h, but 40 of 120 commits in 12-12..12-16 are proof commits, versus 42 implementation commits [estimated from subjects]. The M06-2X pair, which needed no new proof machinery, took 3 implementation commits and about 0.9 h of jobs.

### B.5 Projected effort per new family vs per variant ID [estimated]

Basis: M06-L (new family, kernels written, 2 IDs): about 14.6 h wall plan-to-coverage; TPSS and SCAN (new families plus new infrastructure): 44 to 52 h wall each; M06-2X (variant pair reusing kernels): about 7 h wall for 2 IDs, 0.9 h of job time; wb97x_d + wb97m_v + vdw local parts: about 6.6 h after landing.
- New family (one new shape): about 15 h wall (range 7 to 50 h; the top end is when a new input or layer such as tau or the Laplacian is needed).
- Variant ID of an existing shape: about 3 to 4 h wall at the current process (M06-2X pair: 3.5 h per ID); about 1 h if a family's parameter sets are landed and proved as a batch [estimated, not measured].
- Remaining 652 IDs: about 253 shapes and about 399 variants. At the current process that is 253 x 15 h + 399 x 3.5 h, about 5,200 h wall; as a batch process about 253 x 15 h + 399 x 1 h, about 4,200 h. The shape count dominates, so the largest lever is a cheaper new-family path, especially the per-shape proof and timing work, and a coded family-level parameter table with batch proofs [estimated; 98 true singletons are mostly simple closed-form formulas and probably lie below the 15 h average, so these totals are an upper estimate].
