# Written by gen/convert.jl: the generated functionals, one file per math file, and their table. Not to be edited.
# Digest of the inputs: 1de4e41d30acedc8
# Digest of the other files: 8af47cbfa519241b

using PureTaylor: besseli0, besselk0, besselk1, dilog, erf, erfc, erfcx, expint_e1x, fast_asinh, lambertw

include("gga/absp1_k.jl")
include("gga/absp3_k.jl")
include("gga/absp4_k.jl")
include("gga/acgga_c.jl")
include("gga/acggap_c.jl")
include("gga/airy_x.jl")
include("gga/ak13_x.jl")
include("gga/am05_c.jl")
include("gga/am05_x.jl")
include("gga/apbe_k.jl")
include("gga/apbeint_k.jl")
include("gga/b86_2d_x.jl")
include("gga/b86_mgc_2d_x.jl")
include("gga/b86_x.jl")
include("gga/b88_2d_x.jl")
include("gga/b88_x.jl")
include("gga/bayesian_x.jl")
include("gga/bcgp_x.jl")
include("gga/beefvdw_x.jl")
include("gga/beefvdw_xc.jl")
include("gga/bkl1_x.jl")
include("gga/bpccac_x.jl")
include("gga/c09x_x.jl")
include("gga/cap_x.jl")
include("gga/ccdf_c.jl")
include("gga/chachiyo_c.jl")
include("gga/chachiyo_x.jl")
include("gga/cs1_c.jl")
include("gga/dk87_r1_x.jl")
include("gga/dk_k.jl")
include("gga/ecmv92_x.jl")
include("gga/edf1_xc.jl")
include("gga/ernzerhof_k.jl")
include("gga/ev93_x.jl")
include("gga/exp4_k.jl")
include("gga/fd_lb94_x.jl")
include("gga/fr_b88_k.jl")
include("gga/fr_pw86_k.jl")
include("gga/ft97_a_x.jl")
include("gga/ft97_b_x.jl")
include("gga/ft97_c.jl")
include("gga/g96_x.jl")
include("gga/gam_c.jl")
include("gga/gam_x.jl")
include("gga/gapc_c.jl")
include("gga/gaploc_c.jl")
include("gga/gds08_k.jl")
include("gga/gg99_x.jl")
include("gga/gp85_k.jl")
include("gga/gr_k.jl")
include("gga/hcth_a_c.jl")
include("gga/hcth_a_x.jl")
include("gga/hjs_b88_v2_x.jl")
include("gga/hjs_pbe_x.jl")
include("gga/hle16_xc.jl")
include("gga/htbs_x.jl")
include("gga/ityh_optx_x.jl")
include("gga/ityh_pbe_x.jl")
include("gga/ityh_x.jl")
include("gga/kgg99_x.jl")
include("gga/kt1_x.jl")
include("gga/kt1_xc.jl")
include("gga/kt2_xc.jl")
include("gga/kt3_xc.jl")
include("gga/lag_x.jl")
include("gga/lambda_oc2_n_x.jl")
include("gga/lb_x.jl")
include("gga/lc94_k.jl")
include("gga/lg93_x.jl")
include("gga/lgap_ge_k.jl")
include("gga/lgap_k.jl")
include("gga/lkt_k.jl")
include("gga/llp_k.jl")
include("gga/lm_c.jl")
include("gga/lspbe_x.jl")
include("gga/lsrpbe_x.jl")
include("gga/ludena_k.jl")
include("gga/lv_rpw86_x.jl")
include("gga/lyp_c.jl")
include("gga/lypr_c.jl")
include("gga/meyer_k.jl")
include("gga/mggac_c.jl")
include("gga/mohlyp2_xc.jl")
include("gga/mohlyp_xc.jl")
include("gga/mpbe_x.jl")
include("gga/mpwlyp1w_xc.jl")
include("gga/n12_c.jl")
include("gga/n12_x.jl")
include("gga/ncap_x.jl")
include("gga/ncap_xc.jl")
include("gga/ncapr_x.jl")
include("gga/oblyp_d_xc.jl")
include("gga/ol1_k.jl")
include("gga/ol2_k.jl")
include("gga/ol2_x.jl")
include("gga/op_b88_c.jl")
include("gga/op_g96_c.jl")
include("gga/op_pbe_c.jl")
include("gga/op_pw91_c.jl")
include("gga/op_xalpha_c.jl")
include("gga/opbe_d_xc.jl")
include("gga/optc_c.jl")
include("gga/optpbe_vdw_x.jl")
include("gga/optx_x.jl")
include("gga/opwlyp_d_xc.jl")
include("gga/p86_c.jl")
include("gga/p86vwn_c.jl")
include("gga/pbe1w_xc.jl")
include("gga/pbe3_k.jl")
include("gga/pbe_2d_x.jl")
include("gga/pbe_c.jl")
include("gga/pbe_erf_gws_c.jl")
include("gga/pbe_erf_gws_x.jl")
include("gga/pbe_vwn_c.jl")
include("gga/pbe_x.jl")
include("gga/pbea_x.jl")
include("gga/pbeint_x.jl")
include("gga/pbeloc_c.jl")
include("gga/pbelyp1w_xc.jl")
include("gga/pbepow_x.jl")
include("gga/pbetrans_x.jl")
include("gga/pearson_k.jl")
include("gga/perdew_k.jl")
include("gga/pg1_k.jl")
include("gga/pw86_x.jl")
include("gga/pw91_c.jl")
include("gga/pw91_x.jl")
include("gga/q1d_x.jl")
include("gga/q2d_c.jl")
include("gga/q2d_x.jl")
include("gga/rational_p_k.jl")
include("gga/regtpss_c.jl")
include("gga/revtca_c.jl")
include("gga/rge2_x.jl")
include("gga/rpbe_x.jl")
include("gga/s12g_x.jl")
include("gga/scan_e0_c.jl")
include("gga/sfat_pbe_x.jl")
include("gga/sfat_x.jl")
include("gga/sg4_c.jl")
include("gga/sg4_x.jl")
include("gga/sogga11_c.jl")
include("gga/sogga11_x.jl")
include("gga/sogga_x.jl")
include("gga/spbe_c.jl")
include("gga/ssb_x.jl")
include("gga/tau_hcth_c.jl")
include("gga/tca_c.jl")
include("gga/tfvw_k.jl")
include("gga/th1_xc.jl")
include("gga/thakkar_k.jl")
include("gga/tkvln_k.jl")
include("gga/tw1_k.jl")
include("gga/vjks_k.jl")
include("gga/vmt84_pbe_x.jl")
include("gga/vmt_pbe_x.jl")
include("gga/vsk_k.jl")
include("gga/vt84f_k.jl")
include("gga/vv10_xc.jl")
include("gga/w94_c.jl")
include("gga/wc_x.jl")
include("gga/wi_c.jl")
include("gga/wl_c.jl")
include("gga/wpbeh_x.jl")
include("gga/xlyp_xc.jl")
include("gga/zpbeint_c.jl")
include("gga/zvpbeint_c.jl")
include("gga/zvpbeloc_c.jl")
include("hyb/apbe0_xc.jl")
include("hyb/apf_xc.jl")
include("hyb/b0kcis_xc.jl")
include("hyb/b1lyp_xc.jl")
include("hyb/b1pw91_xc.jl")
include("hyb/b1wc_xc.jl")
include("hyb/b3lyp3_xc.jl")
include("hyb/b3lyp5_xc.jl")
include("hyb/b3lyp_mcm1_xc.jl")
include("hyb/b3lyp_mcm2_xc.jl")
include("hyb/b3lyps_xc.jl")
include("hyb/b3p86_nwchem_xc.jl")
include("hyb/b3p86_xc.jl")
include("hyb/b3pw91_xc.jl")
include("hyb/b5050lyp_xc.jl")
include("hyb/b86b95_xc.jl")
include("hyb/b88b95_xc.jl")
include("hyb/b94_hyb_xc.jl")
include("hyb/b97_xc.jl")
include("hyb/b98_xc.jl")
include("hyb/bhandh_xc.jl")
include("hyb/bhandhlyp_xc.jl")
include("hyb/blyp35_xc.jl")
include("hyb/bn05_xc.jl")
include("hyb/br3p86_xc.jl")
include("hyb/cam_b3lyp_xc.jl")
include("hyb/cam_lda0_xc.jl")
include("hyb/cam_o3lyp_xc.jl")
include("hyb/cam_pbeh_xc.jl")
include("hyb/cam_s12g_x.jl")
include("hyb/camy_b3lyp_xc.jl")
include("hyb/camy_blyp_xc.jl")
include("hyb/camy_pbeh_xc.jl")
include("hyb/cap0_xc.jl")
include("hyb/case21_xc.jl")
include("hyb/dldf_x.jl")
include("hyb/edf2_xc.jl")
include("hyb/edmggah_xc.jl")
include("hyb/erf_x.jl")
include("hyb/gas22_xc.jl")
include("hyb/hapbe_xc.jl")
include("hyb/hflyp_xc.jl")
include("hyb/hjs_b88_xc.jl")
include("hyb/hjs_b97x_xc.jl")
include("hyb/hjs_pbe_sol_xc.jl")
include("hyb/hjs_pbe_xc.jl")
include("hyb/hpbeint_xc.jl")
include("hyb/hse03_xc.jl")
include("hyb/hse_sol_xc.jl")
include("hyb/hyb_pbe_erf_gws_x.jl")
include("hyb/js18_x.jl")
include("hyb/kmlyp_xc.jl")
include("hyb/lb07_xc.jl")
include("hyb/lc_blyp_xc.jl")
include("hyb/lc_blypr_xc.jl")
include("hyb/lc_bop_xc.jl")
include("hyb/lc_pbeop_xc.jl")
include("hyb/lc_tmlyp_xc.jl")
include("hyb/lc_vv10_xc.jl")
include("hyb/lc_wpbe_xc.jl")
include("hyb/lc_wpbesol_whs_xc.jl")
include("hyb/lcy_pbe_xc.jl")
include("hyb/lda0_xc.jl")
include("hyb/lrc_wpbe_xc.jl")
include("hyb/mb3lyp_rc04_xc.jl")
include("hyb/mn12_sx_x.jl")
include("hyb/mpw1b95_xc.jl")
include("hyb/mpw1k_xc.jl")
include("hyb/mpw1kcis_xc.jl")
include("hyb/mpw1lyp_xc.jl")
include("hyb/mpw1pbe_xc.jl")
include("hyb/mpw1pw_xc.jl")
include("hyb/mpw3lyp_xc.jl")
include("hyb/mpw3pw_xc.jl")
include("hyb/mpwlyp1m_xc.jl")
include("hyb/o3lyp_xc.jl")
include("hyb/opb3lyp_xc.jl")
include("hyb/pbe0_13_xc.jl")
include("hyb/pbe1kcis_xc.jl")
include("hyb/pbe38_xc.jl")
include("hyb/pbe50_xc.jl")
include("hyb/pbe_2x_xc.jl")
include("hyb/pbe_mol0_xc.jl")
include("hyb/pbe_molb0_xc.jl")
include("hyb/pbe_sol0_xc.jl")
include("hyb/pbeb0_xc.jl")
include("hyb/pbeh_xc.jl")
include("hyb/pjs18_x.jl")
include("hyb/pw6b95_xc.jl")
include("hyb/pw86b95_xc.jl")
include("hyb/qtp17_xc.jl")
include("hyb/r2scanh_xc.jl")
include("hyb/rcam_b3lyp_xc.jl")
include("hyb/relpbe0_xc.jl")
include("hyb/revb3lyp_xc.jl")
include("hyb/revtpssh_xc.jl")
include("hyb/tpss1kcis_xc.jl")
include("hyb/tpssh_xc.jl")
include("hyb/wb97_xc.jl")
include("hyb/wb97x_v_xc.jl")
include("hyb/wc04_xc.jl")
include("hyb/wp04_xc.jl")
include("hyb/x1b95_xc.jl")
include("hyb/x3lyp_xc.jl")
include("lda/amgb_2d_c.jl")
include("lda/br78_c.jl")
include("lda/chachiyo_lda_c.jl")
include("lda/chachiyo_mod_c.jl")
include("lda/csc_1d_c.jl")
include("lda/ehwlrg_1_1d_xc.jl")
include("lda/epc17_c.jl")
include("lda/epc18_1_c.jl")
include("lda/exponential_1d_x.jl")
include("lda/gk72_c.jl")
include("lda/gombas_c.jl")
include("lda/hl_c.jl")
include("lda/ksdt_xc.jl")
include("lda/lda_2d_x.jl")
include("lda/lda_c_pw.jl")
include("lda/lda_c_pz.jl")
include("lda/lda_x_erf.jl")
include("lda/loos_1d_c.jl")
include("lda/lp96_c.jl")
include("lda/lp96_k.jl")
include("lda/lp_a_xc.jl")
include("lda/lp_k.jl")
include("lda/mcweeny_c.jl")
include("lda/ml1_c.jl")
include("lda/ow_c.jl")
include("lda/pk09_c.jl")
include("lda/pmgb06_c.jl")
include("lda/prm_2d_c.jl")
include("lda/pw_erf_c.jl")
include("lda/rae_x.jl")
include("lda/rc04_c.jl")
include("lda/rel_x.jl")
include("lda/rpa_c.jl")
include("lda/slater_x.jl")
include("lda/sloc_x.jl")
include("lda/soft_1d_x.jl")
include("lda/teter93_xc.jl")
include("lda/tf_k.jl")
include("lda/tih_xc.jl")
include("lda/vwn_1_c.jl")
include("lda/vwn_2_c.jl")
include("lda/vwn_3_c.jl")
include("lda/vwn_4_c.jl")
include("lda/w20_c.jl")
include("lda/wigner_c.jl")
include("lda/xalpha_c.jl")
include("lda/yukawa_x.jl")
include("lda/zlp_k.jl")
include("lda/zlp_lda_xc.jl")
include("mgga/b00_x.jl")
include("mgga/b88_c.jl")
include("mgga/b94_c.jl")
include("mgga/b97m_v_xc.jl")
include("mgga/bc95_c.jl")
include("mgga/bj06_x.jl")
include("mgga/bloc_x.jl")
include("mgga/br89_explicit_x.jl")
include("mgga/br89_x.jl")
include("mgga/cc06_xc.jl")
include("mgga/cc_c.jl")
include("mgga/ccalda_c.jl")
include("mgga/cf22d_c.jl")
include("mgga/cf22d_x.jl")
include("mgga/cs_c.jl")
include("mgga/csk1_k.jl")
include("mgga/csk_loc1_k.jl")
include("mgga/dldf_c.jl")
include("mgga/edmgga_x.jl")
include("mgga/eel_x.jl")
include("mgga/ft98_x.jl")
include("mgga/gdme_nv_x.jl")
include("mgga/gdme_vt_x.jl")
include("mgga/gea2_k.jl")
include("mgga/gea4_k.jl")
include("mgga/gvt4_x.jl")
include("mgga/gx_x.jl")
include("mgga/hle17_xc.jl")
include("mgga/hlta_x.jl")
include("mgga/hltapw_c.jl")
include("mgga/jk_x.jl")
include("mgga/js17_2d_x.jl")
include("mgga/kcis_c.jl")
include("mgga/kcisk_c.jl")
include("mgga/ktbm_0_x.jl")
include("mgga/l04_k.jl")
include("mgga/lak_x.jl")
include("mgga/lp90_xc.jl")
include("mgga/lta_x.jl")
include("mgga/m05_c.jl")
include("mgga/m05_x.jl")
include("mgga/m06_sx_x.jl")
include("mgga/m06l_c.jl")
include("mgga/m06l_x.jl")
include("mgga/m08_hx_c.jl")
include("mgga/m08_hx_x.jl")
include("mgga/m11_l_c.jl")
include("mgga/m11_l_x.jl")
include("mgga/m11_x.jl")
include("mgga/mbeef_x.jl")
include("mgga/mbr_x.jl")
include("mgga/mbrxc_bg_x.jl")
include("mgga/mbrxh_bg_x.jl")
include("mgga/mcml_x.jl")
include("mgga/mggac_x.jl")
include("mgga/mk00_x.jl")
include("mgga/mk00b_x.jl")
include("mgga/mn12_l_c.jl")
include("mgga/mn12_l_x.jl")
include("mgga/ms0_x.jl")
include("mgga/ms2b_x.jl")
include("mgga/msb86bl_x.jl")
include("mgga/mspbel_x.jl")
include("mgga/msrpbel_x.jl")
include("mgga/mvs_x.jl")
include("mgga/mvsb_x.jl")
include("mgga/otpss_d_xc.jl")
include("mgga/pbe_gx_x.jl")
include("mgga/pc07_k.jl")
include("mgga/pgsl025_k.jl")
include("mgga/pkzb_c.jl")
include("mgga/pkzb_x.jl")
include("mgga/prhg07_2d_x.jl")
include("mgga/prhg07_prp10_2d_x.jl")
include("mgga/r2scan_c.jl")
include("mgga/r2scan_x.jl")
include("mgga/r2scanl_c.jl")
include("mgga/r2scanl_x.jl")
include("mgga/r4scan_x.jl")
include("mgga/rda_k.jl")
include("mgga/regtm_x.jl")
include("mgga/regtpss_x.jl")
include("mgga/revscan_c.jl")
include("mgga/revscan_vv10_c.jl")
include("mgga/revscanl_x.jl")
include("mgga/revtm_c.jl")
include("mgga/revtpss_c.jl")
include("mgga/revtpss_x.jl")
include("mgga/rlda_x.jl")
include("mgga/rmggac_c.jl")
include("mgga/rppscan_c.jl")
include("mgga/rppscan_x.jl")
include("mgga/rregtm_c.jl")
include("mgga/rscan_c.jl")
include("mgga/rscan_x.jl")
include("mgga/rtpss_x.jl")
include("mgga/sa_tpss_x.jl")
include("mgga/scan_c.jl")
include("mgga/scan_rvv10_c.jl")
include("mgga/scan_vv10_c.jl")
include("mgga/scan_x.jl")
include("mgga/scanl_c.jl")
include("mgga/scanl_rvv10_c.jl")
include("mgga/scanl_vv10_c.jl")
include("mgga/scanl_x.jl")
include("mgga/task_x.jl")
include("mgga/tau_hcth_x.jl")
include("mgga/th_x.jl")
include("mgga/tlda_x.jl")
include("mgga/tm_c.jl")
include("mgga/tm_x.jl")
include("mgga/tpss_c.jl")
include("mgga/tpss_x.jl")
include("mgga/tpssloc_c.jl")
include("mgga/tpsslyp1w_xc.jl")
include("mgga/vcml_rvv10_xc.jl")
include("mgga/vcml_x.jl")
include("mgga/vsxc_c.jl")
include("mgga/vt84_x.jl")
include("mgga/zlp_xc.jl")

"""
    MATH_FUNCTIONALS

The functionals generated from `PureXC/math/`: the `name` that [`math_functional`](@ref) takes, the public Libxc
name and number, the math `file`, the `inputs` and the `status`. The `inputs` are
`:lda`, `:gga`, `:mgga`; `:laplacian_tau` for (ρ, σ, lapl, τ);
`:laplacian` for the same call where the formula has no τ, so that the τ given is ignored completely; or `:potential`
for one evaluated by [`xc_potential`](@ref).

The `status` says what has been checked:

- `:values_checked`: values checked against stored Libxc values and 256-bit arithmetic, speed not yet measured;
- `:formula_checked`: Libxc has no stored values for it, so values checked against 256-bit arithmetic only, speed not yet measured;
- `:values_off`: agrees with 256-bit arithmetic, but differs from stored Libxc values for a reason not known;
- `:speed_checked`: values checked, and the speed gate of the hand-written functionals passed.
"""
const MATH_FUNCTIONALS = NamedTuple{(:name, :libxc, :id, :file, :inputs, :status), Tuple{Symbol, String, Int, Symbol, Symbol, Symbol}}[
    (name = :absp1_k, libxc = "gga_k_absp1", id = 506, file = :absp1_k, inputs = :gga, status = :values_checked),
    (name = :absp2_k, libxc = "gga_k_absp2", id = 507, file = :absp1_k, inputs = :gga, status = :values_checked),
    (name = :absp3_k, libxc = "gga_k_absp3", id = 277, file = :absp3_k, inputs = :gga, status = :values_checked),
    (name = :absp4_k, libxc = "gga_k_absp4", id = 278, file = :absp4_k, inputs = :gga, status = :values_checked),
    (name = :acgga_c, libxc = "gga_c_acgga", id = 39, file = :acgga_c, inputs = :gga, status = :values_checked),
    (name = :acggap_c, libxc = "gga_c_acggap", id = 176, file = :acggap_c, inputs = :gga, status = :values_checked),
    (name = :airy_x, libxc = "gga_x_airy", id = 192, file = :airy_x, inputs = :gga, status = :values_checked),
    (name = :ak13_x, libxc = "gga_x_ak13", id = 56, file = :ak13_x, inputs = :gga, status = :values_checked),
    (name = :am05_c, libxc = "gga_c_am05", id = 135, file = :am05_c, inputs = :gga, status = :values_checked),
    (name = :am05_x, libxc = "gga_x_am05", id = 120, file = :am05_x, inputs = :gga, status = :values_checked),
    (name = :apbe_k, libxc = "gga_k_apbe", id = 185, file = :apbe_k, inputs = :gga, status = :values_checked),
    (name = :revapbe_k, libxc = "gga_k_revapbe", id = 55, file = :apbe_k, inputs = :gga, status = :values_checked),
    (name = :apbeint_k, libxc = "gga_k_apbeint", id = 54, file = :apbeint_k, inputs = :gga, status = :values_checked),
    (name = :revapbeint_k, libxc = "gga_k_revapbeint", id = 53, file = :apbeint_k, inputs = :gga, status = :values_checked),
    (name = :b86_2d_x, libxc = "gga_x_2d_b86", id = 128, file = :b86_2d_x, inputs = :gga, status = :values_checked),
    (name = :b86_mgc_2d_x, libxc = "gga_x_2d_b86_mgc", id = 124, file = :b86_mgc_2d_x, inputs = :gga, status = :values_checked),
    (name = :b86_x, libxc = "gga_x_b86", id = 103, file = :b86_x, inputs = :gga, status = :values_checked),
    (name = :b86_mgc_x, libxc = "gga_x_b86_mgc", id = 105, file = :b86_x, inputs = :gga, status = :values_checked),
    (name = :b86_r_x, libxc = "gga_x_b86_r", id = 41, file = :b86_x, inputs = :gga, status = :values_checked),
    (name = :optb86b_vdw_x, libxc = "gga_x_optb86b_vdw", id = 171, file = :b86_x, inputs = :gga, status = :values_checked),
    (name = :b88_2d_x, libxc = "gga_x_2d_b88", id = 127, file = :b88_2d_x, inputs = :gga, status = :values_checked),
    (name = :b88_x, libxc = "gga_x_b88", id = 106, file = :b88_x, inputs = :gga, status = :formula_checked),
    (name = :b88_6311g_x, libxc = "gga_x_b88_6311g", id = 179, file = :b88_x, inputs = :gga, status = :values_checked),
    (name = :b88m_x, libxc = "gga_x_b88m", id = 570, file = :b88_x, inputs = :gga, status = :values_checked),
    (name = :eb88_x, libxc = "gga_x_eb88", id = 271, file = :b88_x, inputs = :gga, status = :values_checked),
    (name = :mb88_x, libxc = "gga_x_mb88", id = 149, file = :b88_x, inputs = :gga, status = :values_checked),
    (name = :optb88_vdw_x, libxc = "gga_x_optb88_vdw", id = 139, file = :b88_x, inputs = :gga, status = :formula_checked),
    (name = :bayesian_x, libxc = "gga_x_bayesian", id = 125, file = :bayesian_x, inputs = :gga, status = :values_checked),
    (name = :bcgp_x, libxc = "gga_x_bcgp", id = 38, file = :bcgp_x, inputs = :gga, status = :values_checked),
    (name = :beefvdw_x, libxc = "gga_x_beefvdw", id = 285, file = :beefvdw_x, inputs = :gga, status = :values_checked),
    (name = :beefvdw_xc, libxc = "gga_xc_beefvdw", id = 286, file = :beefvdw_xc, inputs = :gga, status = :values_checked),
    (name = :bkl1_x, libxc = "gga_x_bkl1", id = 338, file = :bkl1_x, inputs = :gga, status = :values_checked),
    (name = :bkl2_x, libxc = "gga_x_bkl2", id = 339, file = :bkl1_x, inputs = :gga, status = :values_checked),
    (name = :bpccac_x, libxc = "gga_x_bpccac", id = 98, file = :bpccac_x, inputs = :gga, status = :values_checked),
    (name = :c09x_x, libxc = "gga_x_c09x", id = 158, file = :c09x_x, inputs = :gga, status = :values_checked),
    (name = :cap_x, libxc = "gga_x_cap", id = 270, file = :cap_x, inputs = :gga, status = :values_checked),
    (name = :ccdf_c, libxc = "gga_c_ccdf", id = 313, file = :ccdf_c, inputs = :gga, status = :values_checked),
    (name = :chachiyo_c, libxc = "gga_c_chachiyo", id = 309, file = :chachiyo_c, inputs = :gga, status = :values_checked),
    (name = :chachiyo_x, libxc = "gga_x_chachiyo", id = 298, file = :chachiyo_x, inputs = :gga, status = :values_checked),
    (name = :cs1_c, libxc = "gga_c_cs1", id = 565, file = :cs1_c, inputs = :gga, status = :values_checked),
    (name = :dk87_r1_x, libxc = "gga_x_dk87_r1", id = 111, file = :dk87_r1_x, inputs = :gga, status = :values_checked),
    (name = :dk87_r2_x, libxc = "gga_x_dk87_r2", id = 112, file = :dk87_r1_x, inputs = :gga, status = :values_checked),
    (name = :dk_k, libxc = "gga_k_dk", id = 516, file = :dk_k, inputs = :gga, status = :values_checked),
    (name = :ecmv92_x, libxc = "gga_x_ecmv92", id = 215, file = :ecmv92_x, inputs = :gga, status = :values_checked),
    (name = :edf1_xc, libxc = "gga_xc_edf1", id = 165, file = :edf1_xc, inputs = :gga, status = :values_checked),
    (name = :ernzerhof_k, libxc = "gga_k_ernzerhof", id = 520, file = :ernzerhof_k, inputs = :gga, status = :values_checked),
    (name = :ev93_x, libxc = "gga_x_ev93", id = 35, file = :ev93_x, inputs = :gga, status = :values_checked),
    (name = :exp4_k, libxc = "gga_k_exp4", id = 597, file = :exp4_k, inputs = :gga, status = :values_checked),
    (name = :fd_lb94_x, libxc = "gga_x_fd_lb94", id = 604, file = :fd_lb94_x, inputs = :gga, status = :values_checked),
    (name = :fd_revlb94_x, libxc = "gga_x_fd_revlb94", id = 605, file = :fd_lb94_x, inputs = :gga, status = :values_checked),
    (name = :fr_b88_k, libxc = "gga_k_fr_b88", id = 514, file = :fr_b88_k, inputs = :gga, status = :values_checked),
    (name = :fr_pw86_k, libxc = "gga_k_fr_pw86", id = 515, file = :fr_pw86_k, inputs = :gga, status = :values_checked),
    (name = :ft97_a_x, libxc = "gga_x_ft97_a", id = 114, file = :ft97_a_x, inputs = :gga, status = :values_checked),
    (name = :ft97_b_x, libxc = "gga_x_ft97_b", id = 115, file = :ft97_b_x, inputs = :gga, status = :values_checked),
    (name = :ft97_c, libxc = "gga_c_ft97", id = 88, file = :ft97_c, inputs = :gga, status = :values_checked),
    (name = :g96_x, libxc = "gga_x_g96", id = 107, file = :g96_x, inputs = :gga, status = :values_checked),
    (name = :gam_c, libxc = "gga_c_gam", id = 33, file = :gam_c, inputs = :gga, status = :values_checked),
    (name = :gam_x, libxc = "gga_x_gam", id = 32, file = :gam_x, inputs = :gga, status = :values_checked),
    (name = :gapc_c, libxc = "gga_c_gapc", id = 555, file = :gapc_c, inputs = :gga, status = :values_checked),
    (name = :gaploc_c, libxc = "gga_c_gaploc", id = 556, file = :gaploc_c, inputs = :gga, status = :values_checked),
    (name = :gds08_k, libxc = "gga_k_gds08", id = 591, file = :gds08_k, inputs = :gga, status = :values_checked),
    (name = :ghds10_k, libxc = "gga_k_ghds10", id = 592, file = :gds08_k, inputs = :gga, status = :values_checked),
    (name = :ghds10r_k, libxc = "gga_k_ghds10r", id = 593, file = :gds08_k, inputs = :gga, status = :values_checked),
    (name = :gg99_x, libxc = "gga_x_gg99", id = 535, file = :gg99_x, inputs = :gga, status = :values_checked),
    (name = :gp85_k, libxc = "gga_k_gp85", id = 510, file = :gp85_k, inputs = :gga, status = :values_checked),
    (name = :gr_k, libxc = "gga_k_gr", id = 508, file = :gr_k, inputs = :gga, status = :values_checked),
    (name = :hcth_a_c, libxc = "gga_c_hcth_a", id = 97, file = :hcth_a_c, inputs = :gga, status = :values_checked),
    (name = :hcth_a_x, libxc = "gga_x_hcth_a", id = 34, file = :hcth_a_x, inputs = :gga, status = :values_checked),
    (name = :hjs_b88_v2_x, libxc = "gga_x_hjs_b88_v2", id = 46, file = :hjs_b88_v2_x, inputs = :gga, status = :values_checked),
    (name = :hjs_pbe_x, libxc = "gga_x_hjs_pbe", id = 525, file = :hjs_pbe_x, inputs = :gga, status = :values_checked),
    (name = :hjs_b88_x, libxc = "gga_x_hjs_b88", id = 527, file = :hjs_pbe_x, inputs = :gga, status = :values_checked),
    (name = :hjs_b97x_x, libxc = "gga_x_hjs_b97x", id = 528, file = :hjs_pbe_x, inputs = :gga, status = :values_checked),
    (name = :hjs_pbe_sol_x, libxc = "gga_x_hjs_pbe_sol", id = 526, file = :hjs_pbe_x, inputs = :gga, status = :values_checked),
    (name = :hle16_xc, libxc = "gga_xc_hle16", id = 545, file = :hle16_xc, inputs = :gga, status = :values_checked),
    (name = :htbs_x, libxc = "gga_x_htbs", id = 191, file = :htbs_x, inputs = :gga, status = :formula_checked),
    (name = :ityh_optx_x, libxc = "gga_x_ityh_optx", id = 622, file = :ityh_optx_x, inputs = :gga, status = :values_checked),
    (name = :ityh_pbe_x, libxc = "gga_x_ityh_pbe", id = 623, file = :ityh_pbe_x, inputs = :gga, status = :values_checked),
    (name = :ityh_x, libxc = "gga_x_ityh", id = 529, file = :ityh_x, inputs = :gga, status = :values_checked),
    (name = :kgg99_x, libxc = "gga_x_kgg99", id = 544, file = :kgg99_x, inputs = :gga, status = :values_checked),
    (name = :kt1_x, libxc = "gga_x_kt1", id = 145, file = :kt1_x, inputs = :gga, status = :values_checked),
    (name = :kt1_xc, libxc = "gga_xc_kt1", id = 167, file = :kt1_xc, inputs = :gga, status = :values_checked),
    (name = :kt2_xc, libxc = "gga_xc_kt2", id = 146, file = :kt2_xc, inputs = :gga, status = :values_checked),
    (name = :kt3_xc, libxc = "gga_xc_kt3", id = 587, file = :kt3_xc, inputs = :gga, status = :values_checked),
    (name = :lag_x, libxc = "gga_x_lag", id = 193, file = :lag_x, inputs = :gga, status = :values_checked),
    (name = :lambda_oc2_n_x, libxc = "gga_x_lambda_oc2_n", id = 40, file = :lambda_oc2_n_x, inputs = :gga, status = :values_checked),
    (name = :lambda_ch_n_x, libxc = "gga_x_lambda_ch_n", id = 44, file = :lambda_oc2_n_x, inputs = :gga, status = :values_checked),
    (name = :lambda_lo_n_x, libxc = "gga_x_lambda_lo_n", id = 45, file = :lambda_oc2_n_x, inputs = :gga, status = :values_checked),
    (name = :lb_x, libxc = "gga_x_lb", id = 160, file = :lb_x, inputs = :potential, status = :values_checked),
    (name = :lbm_x, libxc = "gga_x_lbm", id = 182, file = :lb_x, inputs = :potential, status = :values_checked),
    (name = :lc94_k, libxc = "gga_k_lc94", id = 521, file = :lc94_k, inputs = :gga, status = :values_checked),
    (name = :lg93_x, libxc = "gga_x_lg93", id = 113, file = :lg93_x, inputs = :gga, status = :values_checked),
    (name = :lgap_ge_k, libxc = "gga_k_lgap_ge", id = 633, file = :lgap_ge_k, inputs = :gga, status = :values_checked),
    (name = :lgap_k, libxc = "gga_k_lgap", id = 620, file = :lgap_k, inputs = :gga, status = :formula_checked),
    (name = :lkt_k, libxc = "gga_k_lkt", id = 613, file = :lkt_k, inputs = :gga, status = :values_checked),
    (name = :llp_k, libxc = "gga_k_llp", id = 522, file = :llp_k, inputs = :gga, status = :values_checked),
    (name = :lm_c, libxc = "gga_c_lm", id = 137, file = :lm_c, inputs = :gga, status = :values_checked),
    (name = :lspbe_x, libxc = "gga_x_lspbe", id = 168, file = :lspbe_x, inputs = :gga, status = :values_checked),
    (name = :lsrpbe_x, libxc = "gga_x_lsrpbe", id = 169, file = :lsrpbe_x, inputs = :gga, status = :values_checked),
    (name = :ludena_k, libxc = "gga_k_ludena", id = 509, file = :ludena_k, inputs = :gga, status = :values_checked),
    (name = :lv_rpw86_x, libxc = "gga_x_lv_rpw86", id = 58, file = :lv_rpw86_x, inputs = :gga, status = :values_checked),
    (name = :lyp_c, libxc = "gga_c_lyp", id = 131, file = :lyp_c, inputs = :gga, status = :formula_checked),
    (name = :tm_lyp_c, libxc = "gga_c_tm_lyp", id = 559, file = :lyp_c, inputs = :gga, status = :values_checked),
    (name = :lypr_c, libxc = "gga_c_lypr", id = 624, file = :lypr_c, inputs = :gga, status = :values_checked),
    (name = :meyer_k, libxc = "gga_k_meyer", id = 57, file = :meyer_k, inputs = :gga, status = :values_checked),
    (name = :mggac_c, libxc = "gga_c_mggac", id = 712, file = :mggac_c, inputs = :gga, status = :values_checked),
    (name = :mohlyp2_xc, libxc = "gga_xc_mohlyp2", id = 195, file = :mohlyp2_xc, inputs = :gga, status = :values_checked),
    (name = :mohlyp_xc, libxc = "gga_xc_mohlyp", id = 194, file = :mohlyp_xc, inputs = :gga, status = :values_checked),
    (name = :mpbe_x, libxc = "gga_x_mpbe", id = 122, file = :mpbe_x, inputs = :gga, status = :values_checked),
    (name = :mpwlyp1w_xc, libxc = "gga_xc_mpwlyp1w", id = 174, file = :mpwlyp1w_xc, inputs = :gga, status = :values_checked),
    (name = :n12_c, libxc = "gga_c_n12", id = 80, file = :n12_c, inputs = :gga, status = :values_checked),
    (name = :n12_sx_c, libxc = "gga_c_n12_sx", id = 79, file = :n12_c, inputs = :gga, status = :values_checked),
    (name = :n12_x, libxc = "gga_x_n12", id = 82, file = :n12_x, inputs = :gga, status = :values_checked),
    (name = :n12_sx_x, libxc = "hyb_gga_x_n12_sx", id = 81, file = :n12_x, inputs = :gga, status = :values_checked),
    (name = :ncap_x, libxc = "gga_x_ncap", id = 180, file = :ncap_x, inputs = :gga, status = :values_checked),
    (name = :ncap_xc, libxc = "gga_xc_ncap", id = 181, file = :ncap_xc, inputs = :gga, status = :values_checked),
    (name = :ncapr_x, libxc = "gga_x_ncapr", id = 324, file = :ncapr_x, inputs = :gga, status = :values_checked),
    (name = :oblyp_d_xc, libxc = "gga_xc_oblyp_d", id = 67, file = :oblyp_d_xc, inputs = :gga, status = :values_checked),
    (name = :ol1_k, libxc = "gga_k_ol1", id = 512, file = :ol1_k, inputs = :gga, status = :values_checked),
    (name = :ol2_k, libxc = "gga_k_ol2", id = 513, file = :ol2_k, inputs = :gga, status = :values_checked),
    (name = :ol2_x, libxc = "gga_x_ol2", id = 183, file = :ol2_x, inputs = :gga, status = :values_checked),
    (name = :op_b88_c, libxc = "gga_c_op_b88", id = 87, file = :op_b88_c, inputs = :gga, status = :values_checked),
    (name = :op_g96_c, libxc = "gga_c_op_g96", id = 85, file = :op_g96_c, inputs = :gga, status = :values_checked),
    (name = :op_pbe_c, libxc = "gga_c_op_pbe", id = 86, file = :op_pbe_c, inputs = :gga, status = :values_checked),
    (name = :op_pw91_c, libxc = "gga_c_op_pw91", id = 262, file = :op_pw91_c, inputs = :gga, status = :values_checked),
    (name = :op_xalpha_c, libxc = "gga_c_op_xalpha", id = 84, file = :op_xalpha_c, inputs = :lda, status = :values_checked),
    (name = :opbe_d_xc, libxc = "gga_xc_opbe_d", id = 65, file = :opbe_d_xc, inputs = :gga, status = :values_checked),
    (name = :optc_c, libxc = "gga_c_optc", id = 200, file = :optc_c, inputs = :gga, status = :values_checked),
    (name = :optpbe_vdw_x, libxc = "gga_x_optpbe_vdw", id = 141, file = :optpbe_vdw_x, inputs = :gga, status = :formula_checked),
    (name = :optx_x, libxc = "gga_x_optx", id = 110, file = :optx_x, inputs = :gga, status = :values_checked),
    (name = :opwlyp_d_xc, libxc = "gga_xc_opwlyp_d", id = 66, file = :opwlyp_d_xc, inputs = :gga, status = :values_checked),
    (name = :p86_c, libxc = "gga_c_p86", id = 132, file = :p86_c, inputs = :gga, status = :formula_checked),
    (name = :p86_ft_c, libxc = "gga_c_p86_ft", id = 217, file = :p86_c, inputs = :gga, status = :values_checked),
    (name = :p86vwn_c, libxc = "gga_c_p86vwn", id = 252, file = :p86vwn_c, inputs = :gga, status = :values_checked),
    (name = :p86vwn_ft_c, libxc = "gga_c_p86vwn_ft", id = 253, file = :p86vwn_c, inputs = :gga, status = :values_checked),
    (name = :pbe1w_xc, libxc = "gga_xc_pbe1w", id = 173, file = :pbe1w_xc, inputs = :gga, status = :values_checked),
    (name = :pbe3_k, libxc = "gga_k_pbe3", id = 595, file = :pbe3_k, inputs = :gga, status = :values_checked),
    (name = :pbe2_k, libxc = "gga_k_pbe2", id = 616, file = :pbe3_k, inputs = :gga, status = :values_checked),
    (name = :pbe4_k, libxc = "gga_k_pbe4", id = 596, file = :pbe3_k, inputs = :gga, status = :values_checked),
    (name = :pbe_2d_x, libxc = "gga_x_2d_pbe", id = 129, file = :pbe_2d_x, inputs = :gga, status = :values_checked),
    (name = :pbe_c, libxc = "gga_c_pbe", id = 130, file = :pbe_c, inputs = :gga, status = :formula_checked),
    (name = :apbe_c, libxc = "gga_c_apbe", id = 186, file = :pbe_c, inputs = :gga, status = :values_checked),
    (name = :pbe_gaussian_c, libxc = "gga_c_pbe_gaussian", id = 322, file = :pbe_c, inputs = :gga, status = :values_checked),
    (name = :pbe_jrgx_c, libxc = "gga_c_pbe_jrgx", id = 138, file = :pbe_c, inputs = :gga, status = :values_checked),
    (name = :pbe_mol_c, libxc = "gga_c_pbe_mol", id = 272, file = :pbe_c, inputs = :gga, status = :values_checked),
    (name = :pbe_sol_c, libxc = "gga_c_pbe_sol", id = 133, file = :pbe_c, inputs = :gga, status = :values_checked),
    (name = :pbefe_c, libxc = "gga_c_pbefe", id = 258, file = :pbe_c, inputs = :gga, status = :values_checked),
    (name = :pbeint_c, libxc = "gga_c_pbeint", id = 62, file = :pbe_c, inputs = :gga, status = :values_checked),
    (name = :rge2_c, libxc = "gga_c_rge2", id = 143, file = :pbe_c, inputs = :gga, status = :values_checked),
    (name = :tm_pbe_c, libxc = "gga_c_tm_pbe", id = 560, file = :pbe_c, inputs = :gga, status = :values_checked),
    (name = :xpbe_c, libxc = "gga_c_xpbe", id = 136, file = :pbe_c, inputs = :gga, status = :values_checked),
    (name = :pbe_erf_gws_c, libxc = "gga_c_pbe_erf_gws", id = 657, file = :pbe_erf_gws_c, inputs = :gga, status = :values_checked),
    (name = :pbe_erf_gws_x, libxc = "gga_x_pbe_erf_gws", id = 655, file = :pbe_erf_gws_x, inputs = :gga, status = :values_checked),
    (name = :pbe_vwn_c, libxc = "gga_c_pbe_vwn", id = 216, file = :pbe_vwn_c, inputs = :gga, status = :values_checked),
    (name = :pbe_x, libxc = "gga_x_pbe", id = 101, file = :pbe_x, inputs = :gga, status = :formula_checked),
    (name = :apbe_x, libxc = "gga_x_apbe", id = 184, file = :pbe_x, inputs = :gga, status = :values_checked),
    (name = :pbe_gaussian_x, libxc = "gga_x_pbe_gaussian", id = 321, file = :pbe_x, inputs = :gga, status = :values_checked),
    (name = :pbe_jsjr_x, libxc = "gga_x_pbe_jsjr", id = 126, file = :pbe_x, inputs = :gga, status = :values_checked),
    (name = :pbe_mod_x, libxc = "gga_x_pbe_mod", id = 320, file = :pbe_x, inputs = :gga, status = :values_checked),
    (name = :pbe_mol_x, libxc = "gga_x_pbe_mol", id = 49, file = :pbe_x, inputs = :gga, status = :values_checked),
    (name = :pbe_r_x, libxc = "gga_x_pbe_r", id = 102, file = :pbe_x, inputs = :gga, status = :values_checked),
    (name = :pbe_sol_x, libxc = "gga_x_pbe_sol", id = 116, file = :pbe_x, inputs = :gga, status = :values_checked),
    (name = :pbe_tca_x, libxc = "gga_x_pbe_tca", id = 59, file = :pbe_x, inputs = :gga, status = :values_checked),
    (name = :pbefe_x, libxc = "gga_x_pbefe", id = 265, file = :pbe_x, inputs = :gga, status = :values_checked),
    (name = :pbek1_vdw_x, libxc = "gga_x_pbek1_vdw", id = 140, file = :pbe_x, inputs = :gga, status = :values_checked),
    (name = :xpbe_x, libxc = "gga_x_xpbe", id = 123, file = :pbe_x, inputs = :gga, status = :values_checked),
    (name = :pbea_x, libxc = "gga_x_pbea", id = 121, file = :pbea_x, inputs = :gga, status = :values_checked),
    (name = :pbeint_x, libxc = "gga_x_pbeint", id = 60, file = :pbeint_x, inputs = :gga, status = :values_checked),
    (name = :pbeloc_c, libxc = "gga_c_pbeloc", id = 246, file = :pbeloc_c, inputs = :gga, status = :values_checked),
    (name = :pbelyp1w_xc, libxc = "gga_xc_pbelyp1w", id = 175, file = :pbelyp1w_xc, inputs = :gga, status = :values_checked),
    (name = :pbepow_x, libxc = "gga_x_pbepow", id = 539, file = :pbepow_x, inputs = :gga, status = :formula_checked),
    (name = :pbetrans_x, libxc = "gga_x_pbetrans", id = 291, file = :pbetrans_x, inputs = :gga, status = :values_checked),
    (name = :pearson_k, libxc = "gga_k_pearson", id = 511, file = :pearson_k, inputs = :gga, status = :values_checked),
    (name = :perdew_k, libxc = "gga_k_perdew", id = 517, file = :perdew_k, inputs = :gga, status = :values_checked),
    (name = :pg1_k, libxc = "gga_k_pg1", id = 219, file = :pg1_k, inputs = :gga, status = :values_checked),
    (name = :pw86_x, libxc = "gga_x_pw86", id = 108, file = :pw86_x, inputs = :gga, status = :values_checked),
    (name = :rpw86_x, libxc = "gga_x_rpw86", id = 144, file = :pw86_x, inputs = :gga, status = :values_checked),
    (name = :pw91_c, libxc = "gga_c_pw91", id = 134, file = :pw91_c, inputs = :gga, status = :values_checked),
    (name = :pw91_x, libxc = "gga_x_pw91", id = 109, file = :pw91_x, inputs = :gga, status = :values_checked),
    (name = :pw91_mod_x, libxc = "gga_x_pw91_mod", id = 316, file = :pw91_x, inputs = :gga, status = :values_checked),
    (name = :q1d_x, libxc = "gga_x_q1d", id = 734, file = :q1d_x, inputs = :gga, status = :values_checked),
    (name = :q2d_c, libxc = "gga_c_q2d", id = 47, file = :q2d_c, inputs = :gga, status = :values_checked),
    (name = :q2d_x, libxc = "gga_x_q2d", id = 48, file = :q2d_x, inputs = :gga, status = :values_checked),
    (name = :rational_p_k, libxc = "gga_k_rational_p", id = 218, file = :rational_p_k, inputs = :gga, status = :values_checked),
    (name = :regtpss_c, libxc = "gga_c_regtpss", id = 83, file = :regtpss_c, inputs = :gga, status = :values_checked),
    (name = :revtca_c, libxc = "gga_c_revtca", id = 99, file = :revtca_c, inputs = :gga, status = :values_checked),
    (name = :rge2_x, libxc = "gga_x_rge2", id = 142, file = :rge2_x, inputs = :gga, status = :values_checked),
    (name = :rpbe_x, libxc = "gga_x_rpbe", id = 117, file = :rpbe_x, inputs = :gga, status = :values_checked),
    (name = :s12g_x, libxc = "gga_x_s12g", id = 495, file = :s12g_x, inputs = :gga, status = :values_checked),
    (name = :s12h_x, libxc = "hyb_gga_x_s12h", id = 496, file = :s12g_x, inputs = :gga, status = :values_checked),
    (name = :scan_e0_c, libxc = "gga_c_scan_e0", id = 553, file = :scan_e0_c, inputs = :gga, status = :values_checked),
    (name = :sfat_pbe_x, libxc = "gga_x_sfat_pbe", id = 601, file = :sfat_pbe_x, inputs = :gga, status = :values_checked),
    (name = :sfat_x, libxc = "gga_x_sfat", id = 530, file = :sfat_x, inputs = :gga, status = :formula_checked),
    (name = :sg4_c, libxc = "gga_c_sg4", id = 534, file = :sg4_c, inputs = :gga, status = :values_checked),
    (name = :sg4_x, libxc = "gga_x_sg4", id = 533, file = :sg4_x, inputs = :gga, status = :values_checked),
    (name = :sogga11_c, libxc = "gga_c_sogga11", id = 152, file = :sogga11_c, inputs = :gga, status = :values_checked),
    (name = :sogga11_x_c, libxc = "gga_c_sogga11_x", id = 159, file = :sogga11_c, inputs = :gga, status = :values_checked),
    (name = :sogga11_x, libxc = "gga_x_sogga11", id = 151, file = :sogga11_x, inputs = :gga, status = :values_checked),
    (name = :sogga11_x_x, libxc = "hyb_gga_x_sogga11_x", id = 426, file = :sogga11_x, inputs = :gga, status = :values_checked),
    (name = :sogga_x, libxc = "gga_x_sogga", id = 150, file = :sogga_x, inputs = :gga, status = :values_checked),
    (name = :spbe_c, libxc = "gga_c_spbe", id = 89, file = :spbe_c, inputs = :gga, status = :values_checked),
    (name = :ssb_x, libxc = "gga_x_ssb", id = 91, file = :ssb_x, inputs = :gga, status = :values_checked),
    (name = :revssb_d_x, libxc = "gga_x_revssb_d", id = 312, file = :ssb_x, inputs = :gga, status = :values_checked),
    (name = :ssb_d_x, libxc = "gga_x_ssb_d", id = 92, file = :ssb_x, inputs = :gga, status = :values_checked),
    (name = :ssb_sw_x, libxc = "gga_x_ssb_sw", id = 90, file = :ssb_x, inputs = :gga, status = :values_checked),
    (name = :tau_hcth_c, libxc = "gga_c_tau_hcth", id = 281, file = :tau_hcth_c, inputs = :gga, status = :values_checked),
    (name = :bmk_c, libxc = "gga_c_bmk", id = 280, file = :tau_hcth_c, inputs = :gga, status = :values_checked),
    (name = :hyb_tau_hcth_c, libxc = "gga_c_hyb_tau_hcth", id = 283, file = :tau_hcth_c, inputs = :gga, status = :values_checked),
    (name = :tca_c, libxc = "gga_c_tca", id = 100, file = :tca_c, inputs = :gga, status = :values_checked),
    (name = :tfvw_k, libxc = "gga_k_tfvw", id = 52, file = :tfvw_k, inputs = :gga, status = :values_checked),
    (name = :baltin_k, libxc = "gga_k_baltin", id = 504, file = :tfvw_k, inputs = :gga, status = :values_checked),
    (name = :ge2_k, libxc = "gga_k_ge2", id = 501, file = :tfvw_k, inputs = :gga, status = :values_checked),
    (name = :golden_k, libxc = "gga_k_golden", id = 502, file = :tfvw_k, inputs = :gga, status = :values_checked),
    (name = :lieb_k, libxc = "gga_k_lieb", id = 505, file = :tfvw_k, inputs = :gga, status = :values_checked),
    (name = :tfvw_opt_k, libxc = "gga_k_tfvw_opt", id = 635, file = :tfvw_k, inputs = :gga, status = :values_checked),
    (name = :vw_k, libxc = "gga_k_vw", id = 500, file = :tfvw_k, inputs = :gga, status = :values_checked),
    (name = :yt65_k, libxc = "gga_k_yt65", id = 503, file = :tfvw_k, inputs = :gga, status = :values_checked),
    (name = :th1_xc, libxc = "gga_xc_th1", id = 154, file = :th1_xc, inputs = :gga, status = :values_checked),
    (name = :th2_xc, libxc = "gga_xc_th2", id = 155, file = :th1_xc, inputs = :gga, status = :values_checked),
    (name = :th3_xc, libxc = "gga_xc_th3", id = 156, file = :th1_xc, inputs = :gga, status = :values_checked),
    (name = :th4_xc, libxc = "gga_xc_th4", id = 157, file = :th1_xc, inputs = :gga, status = :values_checked),
    (name = :th_fc_xc, libxc = "gga_xc_th_fc", id = 197, file = :th1_xc, inputs = :gga, status = :values_checked),
    (name = :th_fcfo_xc, libxc = "gga_xc_th_fcfo", id = 198, file = :th1_xc, inputs = :gga, status = :values_checked),
    (name = :th_fco_xc, libxc = "gga_xc_th_fco", id = 199, file = :th1_xc, inputs = :gga, status = :values_checked),
    (name = :th_fl_xc, libxc = "gga_xc_th_fl", id = 196, file = :th1_xc, inputs = :gga, status = :values_checked),
    (name = :thakkar_k, libxc = "gga_k_thakkar", id = 523, file = :thakkar_k, inputs = :gga, status = :values_checked),
    (name = :tkvln_k, libxc = "gga_k_tkvln", id = 594, file = :tkvln_k, inputs = :gga, status = :values_checked),
    (name = :tw1_k, libxc = "gga_k_tw1", id = 187, file = :tw1_k, inputs = :gga, status = :values_checked),
    (name = :tw2_k, libxc = "gga_k_tw2", id = 188, file = :tw1_k, inputs = :gga, status = :values_checked),
    (name = :tw3_k, libxc = "gga_k_tw3", id = 189, file = :tw1_k, inputs = :gga, status = :values_checked),
    (name = :tw4_k, libxc = "gga_k_tw4", id = 190, file = :tw1_k, inputs = :gga, status = :values_checked),
    (name = :vjks_k, libxc = "gga_k_vjks", id = 519, file = :vjks_k, inputs = :gga, status = :values_checked),
    (name = :vmt84_pbe_x, libxc = "gga_x_vmt84_pbe", id = 69, file = :vmt84_pbe_x, inputs = :gga, status = :values_checked),
    (name = :vmt84_ge_x, libxc = "gga_x_vmt84_ge", id = 68, file = :vmt84_pbe_x, inputs = :gga, status = :values_checked),
    (name = :vmt_pbe_x, libxc = "gga_x_vmt_pbe", id = 71, file = :vmt_pbe_x, inputs = :gga, status = :values_checked),
    (name = :vmt_ge_x, libxc = "gga_x_vmt_ge", id = 70, file = :vmt_pbe_x, inputs = :gga, status = :values_checked),
    (name = :vsk_k, libxc = "gga_k_vsk", id = 518, file = :vsk_k, inputs = :gga, status = :values_checked),
    (name = :vt84f_k, libxc = "gga_k_vt84f", id = 619, file = :vt84f_k, inputs = :gga, status = :values_checked),
    (name = :vv10_xc, libxc = "gga_xc_vv10", id = 255, file = :vv10_xc, inputs = :gga, status = :values_checked),
    (name = :w94_c, libxc = "gga_c_w94", id = 561, file = :w94_c, inputs = :gga, status = :values_checked),
    (name = :wc_x, libxc = "gga_x_wc", id = 118, file = :wc_x, inputs = :gga, status = :values_checked),
    (name = :wi_c, libxc = "gga_c_wi", id = 148, file = :wi_c, inputs = :gga, status = :values_checked),
    (name = :wi0_c, libxc = "gga_c_wi0", id = 153, file = :wi_c, inputs = :gga, status = :values_checked),
    (name = :wl_c, libxc = "gga_c_wl", id = 147, file = :wl_c, inputs = :gga, status = :values_checked),
    (name = :wpbeh_x, libxc = "gga_x_wpbeh", id = 524, file = :wpbeh_x, inputs = :gga, status = :values_checked),
    (name = :xlyp_xc, libxc = "gga_xc_xlyp", id = 166, file = :xlyp_xc, inputs = :gga, status = :values_checked),
    (name = :zpbeint_c, libxc = "gga_c_zpbeint", id = 61, file = :zpbeint_c, inputs = :gga, status = :values_checked),
    (name = :zpbesol_c, libxc = "gga_c_zpbesol", id = 63, file = :zpbeint_c, inputs = :gga, status = :values_checked),
    (name = :zvpbeint_c, libxc = "gga_c_zvpbeint", id = 557, file = :zvpbeint_c, inputs = :gga, status = :values_checked),
    (name = :zvpbesol_c, libxc = "gga_c_zvpbesol", id = 558, file = :zvpbeint_c, inputs = :gga, status = :values_checked),
    (name = :zvpbeloc_c, libxc = "gga_c_zvpbeloc", id = 606, file = :zvpbeloc_c, inputs = :gga, status = :values_checked),
    (name = :apbe0_xc, libxc = "hyb_gga_xc_apbe0", id = 607, file = :apbe0_xc, inputs = :gga, status = :values_checked),
    (name = :apf_xc, libxc = "hyb_gga_xc_apf", id = 409, file = :apf_xc, inputs = :gga, status = :values_checked),
    (name = :b0kcis_xc, libxc = "hyb_mgga_xc_b0kcis", id = 563, file = :b0kcis_xc, inputs = :mgga, status = :values_checked),
    (name = :b1lyp_xc, libxc = "hyb_gga_xc_b1lyp", id = 416, file = :b1lyp_xc, inputs = :gga, status = :values_checked),
    (name = :b1pw91_xc, libxc = "hyb_gga_xc_b1pw91", id = 417, file = :b1pw91_xc, inputs = :gga, status = :values_checked),
    (name = :b1wc_xc, libxc = "hyb_gga_xc_b1wc", id = 412, file = :b1wc_xc, inputs = :gga, status = :values_checked),
    (name = :b3lyp3_xc, libxc = "hyb_gga_xc_b3lyp3", id = 394, file = :b3lyp3_xc, inputs = :gga, status = :values_checked),
    (name = :b3lyp5_xc, libxc = "hyb_gga_xc_b3lyp5", id = 475, file = :b3lyp5_xc, inputs = :gga, status = :values_checked),
    (name = :b3lyp_mcm1_xc, libxc = "hyb_gga_xc_b3lyp_mcm1", id = 461, file = :b3lyp_mcm1_xc, inputs = :gga, status = :values_checked),
    (name = :b3lyp_mcm2_xc, libxc = "hyb_gga_xc_b3lyp_mcm2", id = 462, file = :b3lyp_mcm2_xc, inputs = :gga, status = :values_checked),
    (name = :b3lyps_xc, libxc = "hyb_gga_xc_b3lyps", id = 459, file = :b3lyps_xc, inputs = :gga, status = :values_checked),
    (name = :b3p86_nwchem_xc, libxc = "hyb_gga_xc_b3p86_nwchem", id = 315, file = :b3p86_nwchem_xc, inputs = :gga, status = :values_checked),
    (name = :b3p86_xc, libxc = "hyb_gga_xc_b3p86", id = 403, file = :b3p86_xc, inputs = :gga, status = :values_checked),
    (name = :b3pw91_xc, libxc = "hyb_gga_xc_b3pw91", id = 401, file = :b3pw91_xc, inputs = :gga, status = :values_checked),
    (name = :b5050lyp_xc, libxc = "hyb_gga_xc_b5050lyp", id = 572, file = :b5050lyp_xc, inputs = :gga, status = :values_checked),
    (name = :b86b95_xc, libxc = "hyb_mgga_xc_b86b95", id = 441, file = :b86b95_xc, inputs = :mgga, status = :values_checked),
    (name = :b88b95_xc, libxc = "hyb_mgga_xc_b88b95", id = 440, file = :b88b95_xc, inputs = :mgga, status = :values_checked),
    (name = :bb1k_xc, libxc = "hyb_mgga_xc_bb1k", id = 443, file = :b88b95_xc, inputs = :mgga, status = :values_checked),
    (name = :b94_hyb_xc, libxc = "hyb_mgga_xc_b94_hyb", id = 398, file = :b94_hyb_xc, inputs = :laplacian_tau, status = :values_checked),
    (name = :b97_xc, libxc = "hyb_gga_xc_b97", id = 407, file = :b97_xc, inputs = :gga, status = :values_checked),
    (name = :b97_1_xc, libxc = "hyb_gga_xc_b97_1", id = 408, file = :b97_xc, inputs = :gga, status = :values_checked),
    (name = :b97_1p_xc, libxc = "hyb_gga_xc_b97_1p", id = 266, file = :b97_xc, inputs = :gga, status = :values_checked),
    (name = :b97_2_xc, libxc = "hyb_gga_xc_b97_2", id = 410, file = :b97_xc, inputs = :gga, status = :values_checked),
    (name = :b97_3_xc, libxc = "hyb_gga_xc_b97_3", id = 414, file = :b97_xc, inputs = :gga, status = :values_checked),
    (name = :b97_3c_xc, libxc = "gga_xc_b97_3c", id = 327, file = :b97_xc, inputs = :gga, status = :values_checked),
    (name = :b97_d_xc, libxc = "gga_xc_b97_d", id = 170, file = :b97_xc, inputs = :gga, status = :values_checked),
    (name = :b97_gga1_xc, libxc = "gga_xc_b97_gga1", id = 96, file = :b97_xc, inputs = :gga, status = :values_checked),
    (name = :b97_k_xc, libxc = "hyb_gga_xc_b97_k", id = 413, file = :b97_xc, inputs = :gga, status = :values_checked),
    (name = :hcth_120_xc, libxc = "gga_xc_hcth_120", id = 162, file = :b97_xc, inputs = :gga, status = :values_checked),
    (name = :hcth_147_xc, libxc = "gga_xc_hcth_147", id = 163, file = :b97_xc, inputs = :gga, status = :values_checked),
    (name = :hcth_407_xc, libxc = "gga_xc_hcth_407", id = 164, file = :b97_xc, inputs = :gga, status = :values_checked),
    (name = :hcth_407p_xc, libxc = "gga_xc_hcth_407p", id = 93, file = :b97_xc, inputs = :gga, status = :values_checked),
    (name = :hcth_93_xc, libxc = "gga_xc_hcth_93", id = 161, file = :b97_xc, inputs = :gga, status = :values_checked),
    (name = :hcth_p14_xc, libxc = "gga_xc_hcth_p14", id = 95, file = :b97_xc, inputs = :gga, status = :values_checked),
    (name = :hcth_p76_xc, libxc = "gga_xc_hcth_p76", id = 94, file = :b97_xc, inputs = :gga, status = :values_checked),
    (name = :sb98_1a_xc, libxc = "hyb_gga_xc_sb98_1a", id = 420, file = :b97_xc, inputs = :gga, status = :values_checked),
    (name = :sb98_1b_xc, libxc = "hyb_gga_xc_sb98_1b", id = 421, file = :b97_xc, inputs = :gga, status = :values_checked),
    (name = :sb98_1c_xc, libxc = "hyb_gga_xc_sb98_1c", id = 422, file = :b97_xc, inputs = :gga, status = :values_checked),
    (name = :sb98_2a_xc, libxc = "hyb_gga_xc_sb98_2a", id = 423, file = :b97_xc, inputs = :gga, status = :values_checked),
    (name = :sb98_2b_xc, libxc = "hyb_gga_xc_sb98_2b", id = 424, file = :b97_xc, inputs = :gga, status = :values_checked),
    (name = :sb98_2c_xc, libxc = "hyb_gga_xc_sb98_2c", id = 425, file = :b97_xc, inputs = :gga, status = :values_checked),
    (name = :b98_xc, libxc = "hyb_mgga_xc_b98", id = 598, file = :b98_xc, inputs = :laplacian_tau, status = :values_checked),
    (name = :bhandh_xc, libxc = "hyb_gga_xc_bhandh", id = 435, file = :bhandh_xc, inputs = :gga, status = :values_checked),
    (name = :bhandhlyp_xc, libxc = "hyb_gga_xc_bhandhlyp", id = 436, file = :bhandhlyp_xc, inputs = :gga, status = :values_checked),
    (name = :blyp35_xc, libxc = "hyb_gga_xc_blyp35", id = 499, file = :blyp35_xc, inputs = :gga, status = :values_checked),
    (name = :bn05_xc, libxc = "hyb_lda_xc_bn05", id = 588, file = :bn05_xc, inputs = :lda, status = :values_checked),
    (name = :br3p86_xc, libxc = "hyb_mgga_xc_br3p86", id = 389, file = :br3p86_xc, inputs = :laplacian_tau, status = :values_checked),
    (name = :cam_b3lyp_xc, libxc = "hyb_gga_xc_cam_b3lyp", id = 433, file = :cam_b3lyp_xc, inputs = :gga, status = :values_checked),
    (name = :cam_qtp_00_xc, libxc = "hyb_gga_xc_cam_qtp_00", id = 490, file = :cam_b3lyp_xc, inputs = :gga, status = :values_checked),
    (name = :cam_qtp_01_xc, libxc = "hyb_gga_xc_cam_qtp_01", id = 482, file = :cam_b3lyp_xc, inputs = :gga, status = :formula_checked),
    (name = :cam_qtp_02_xc, libxc = "hyb_gga_xc_cam_qtp_02", id = 491, file = :cam_b3lyp_xc, inputs = :gga, status = :formula_checked),
    (name = :camh_b3lyp_xc, libxc = "hyb_gga_xc_camh_b3lyp", id = 614, file = :cam_b3lyp_xc, inputs = :gga, status = :values_checked),
    (name = :lc_qtp_xc, libxc = "hyb_gga_xc_lc_qtp", id = 492, file = :cam_b3lyp_xc, inputs = :gga, status = :formula_checked),
    (name = :mcam_b3lyp_xc, libxc = "hyb_gga_xc_mcam_b3lyp", id = 640, file = :cam_b3lyp_xc, inputs = :gga, status = :values_checked),
    (name = :tuned_cam_b3lyp_xc, libxc = "hyb_gga_xc_tuned_cam_b3lyp", id = 434, file = :cam_b3lyp_xc, inputs = :gga, status = :values_checked),
    (name = :cam_lda0_xc, libxc = "hyb_lda_xc_cam_lda0", id = 178, file = :cam_lda0_xc, inputs = :lda, status = :values_checked),
    (name = :cam_o3lyp_xc, libxc = "hyb_gga_xc_cam_o3lyp", id = 395, file = :cam_o3lyp_xc, inputs = :gga, status = :values_checked),
    (name = :cam_pbeh_xc, libxc = "hyb_gga_xc_cam_pbeh", id = 681, file = :cam_pbeh_xc, inputs = :gga, status = :values_checked),
    (name = :cam_s12g_x, libxc = "hyb_gga_x_cam_s12g", id = 646, file = :cam_s12g_x, inputs = :gga, status = :values_checked),
    (name = :cam_s12h_x, libxc = "hyb_gga_x_cam_s12h", id = 647, file = :cam_s12g_x, inputs = :gga, status = :values_checked),
    (name = :camy_b3lyp_xc, libxc = "hyb_gga_xc_camy_b3lyp", id = 470, file = :camy_b3lyp_xc, inputs = :gga, status = :values_checked),
    (name = :camy_blyp_xc, libxc = "hyb_gga_xc_camy_blyp", id = 455, file = :camy_blyp_xc, inputs = :gga, status = :formula_checked),
    (name = :lcy_blyp_xc, libxc = "hyb_gga_xc_lcy_blyp", id = 468, file = :camy_blyp_xc, inputs = :gga, status = :formula_checked),
    (name = :camy_pbeh_xc, libxc = "hyb_gga_xc_camy_pbeh", id = 682, file = :camy_pbeh_xc, inputs = :gga, status = :values_checked),
    (name = :cap0_xc, libxc = "hyb_gga_xc_cap0", id = 477, file = :cap0_xc, inputs = :gga, status = :values_checked),
    (name = :case21_xc, libxc = "hyb_gga_xc_case21", id = 390, file = :case21_xc, inputs = :gga, status = :values_checked),
    (name = :dldf_x, libxc = "hyb_mgga_x_dldf", id = 36, file = :dldf_x, inputs = :mgga, status = :values_checked),
    (name = :edf2_xc, libxc = "hyb_gga_xc_edf2", id = 476, file = :edf2_xc, inputs = :gga, status = :values_checked),
    (name = :edmggah_xc, libxc = "hyb_mgga_xc_edmggah", id = 695, file = :edmggah_xc, inputs = :laplacian_tau, status = :formula_checked),
    (name = :erf_x, libxc = "hyb_lda_x_erf", id = 653, file = :erf_x, inputs = :lda, status = :values_checked),
    (name = :gas22_xc, libxc = "hyb_mgga_xc_gas22", id = 658, file = :gas22_xc, inputs = :mgga, status = :values_checked),
    (name = :hapbe_xc, libxc = "hyb_gga_xc_hapbe", id = 608, file = :hapbe_xc, inputs = :gga, status = :values_checked),
    (name = :hflyp_xc, libxc = "hyb_gga_xc_hflyp", id = 314, file = :hflyp_xc, inputs = :gga, status = :values_checked),
    (name = :hjs_b88_xc, libxc = "hyb_gga_xc_hjs_b88", id = 431, file = :hjs_b88_xc, inputs = :gga, status = :values_checked),
    (name = :hjs_b97x_xc, libxc = "hyb_gga_xc_hjs_b97x", id = 432, file = :hjs_b97x_xc, inputs = :gga, status = :values_checked),
    (name = :hjs_pbe_sol_xc, libxc = "hyb_gga_xc_hjs_pbe_sol", id = 430, file = :hjs_pbe_sol_xc, inputs = :gga, status = :values_checked),
    (name = :hjs_pbe_xc, libxc = "hyb_gga_xc_hjs_pbe", id = 429, file = :hjs_pbe_xc, inputs = :gga, status = :values_checked),
    (name = :hpbeint_xc, libxc = "hyb_gga_xc_hpbeint", id = 472, file = :hpbeint_xc, inputs = :gga, status = :values_checked),
    (name = :hse03_xc, libxc = "hyb_gga_xc_hse03", id = 427, file = :hse03_xc, inputs = :gga, status = :values_checked),
    (name = :hse06_xc, libxc = "hyb_gga_xc_hse06", id = 428, file = :hse03_xc, inputs = :gga, status = :values_checked),
    (name = :hse12_xc, libxc = "hyb_gga_xc_hse12", id = 479, file = :hse03_xc, inputs = :gga, status = :values_checked),
    (name = :hse12s_xc, libxc = "hyb_gga_xc_hse12s", id = 480, file = :hse03_xc, inputs = :gga, status = :values_checked),
    (name = :hse_sol_xc, libxc = "hyb_gga_xc_hse_sol", id = 481, file = :hse_sol_xc, inputs = :gga, status = :values_checked),
    (name = :hyb_pbe_erf_gws_x, libxc = "hyb_gga_x_pbe_erf_gws", id = 656, file = :hyb_pbe_erf_gws_x, inputs = :gga, status = :values_checked),
    (name = :js18_x, libxc = "hyb_mgga_x_js18", id = 705, file = :js18_x, inputs = :mgga, status = :values_checked),
    (name = :kmlyp_xc, libxc = "hyb_gga_xc_kmlyp", id = 485, file = :kmlyp_xc, inputs = :gga, status = :values_checked),
    (name = :lb07_xc, libxc = "hyb_gga_xc_lb07", id = 589, file = :lb07_xc, inputs = :gga, status = :values_checked),
    (name = :lc_blyp_xc, libxc = "hyb_gga_xc_lc_blyp", id = 400, file = :lc_blyp_xc, inputs = :gga, status = :values_checked),
    (name = :lc_blyp_ea_xc, libxc = "hyb_gga_xc_lc_blyp_ea", id = 625, file = :lc_blyp_xc, inputs = :gga, status = :values_checked),
    (name = :lc_blypr_xc, libxc = "hyb_gga_xc_lc_blypr", id = 639, file = :lc_blypr_xc, inputs = :gga, status = :values_checked),
    (name = :lc_bop_xc, libxc = "hyb_gga_xc_lc_bop", id = 636, file = :lc_bop_xc, inputs = :gga, status = :values_checked),
    (name = :lc_pbeop_xc, libxc = "hyb_gga_xc_lc_pbeop", id = 637, file = :lc_pbeop_xc, inputs = :gga, status = :values_checked),
    (name = :lc_tmlyp_xc, libxc = "hyb_mgga_xc_lc_tmlyp", id = 720, file = :lc_tmlyp_xc, inputs = :mgga, status = :values_checked),
    (name = :lc_vv10_xc, libxc = "hyb_gga_xc_lc_vv10", id = 469, file = :lc_vv10_xc, inputs = :gga, status = :values_checked),
    (name = :lc_wpbe_xc, libxc = "hyb_gga_xc_lc_wpbe", id = 478, file = :lc_wpbe_xc, inputs = :gga, status = :values_checked),
    (name = :lc_wpbesol_whs_xc, libxc = "hyb_gga_xc_lc_wpbesol_whs", id = 489, file = :lc_wpbesol_whs_xc, inputs = :gga, status = :values_checked),
    (name = :lcy_pbe_xc, libxc = "hyb_gga_xc_lcy_pbe", id = 467, file = :lcy_pbe_xc, inputs = :gga, status = :values_checked),
    (name = :lda0_xc, libxc = "hyb_lda_xc_lda0", id = 177, file = :lda0_xc, inputs = :lda, status = :values_checked),
    (name = :lrc_wpbe_xc, libxc = "hyb_gga_xc_lrc_wpbe", id = 473, file = :lrc_wpbe_xc, inputs = :gga, status = :values_checked),
    (name = :lc_wpbe08_whs_xc, libxc = "hyb_gga_xc_lc_wpbe08_whs", id = 488, file = :lrc_wpbe_xc, inputs = :gga, status = :values_checked),
    (name = :lc_wpbe_whs_xc, libxc = "hyb_gga_xc_lc_wpbe_whs", id = 486, file = :lrc_wpbe_xc, inputs = :gga, status = :values_checked),
    (name = :lc_wpbeh_whs_xc, libxc = "hyb_gga_xc_lc_wpbeh_whs", id = 487, file = :lrc_wpbe_xc, inputs = :gga, status = :values_checked),
    (name = :lrc_wpbeh_xc, libxc = "hyb_gga_xc_lrc_wpbeh", id = 465, file = :lrc_wpbe_xc, inputs = :gga, status = :values_checked),
    (name = :whpbe0_xc, libxc = "hyb_gga_xc_whpbe0", id = 615, file = :lrc_wpbe_xc, inputs = :gga, status = :values_checked),
    (name = :mb3lyp_rc04_xc, libxc = "hyb_gga_xc_mb3lyp_rc04", id = 437, file = :mb3lyp_rc04_xc, inputs = :gga, status = :values_checked),
    (name = :mn12_sx_x, libxc = "hyb_mgga_x_mn12_sx", id = 248, file = :mn12_sx_x, inputs = :mgga, status = :values_checked),
    (name = :mpw1b95_xc, libxc = "hyb_mgga_xc_mpw1b95", id = 445, file = :mpw1b95_xc, inputs = :mgga, status = :values_checked),
    (name = :mpwb1k_xc, libxc = "hyb_mgga_xc_mpwb1k", id = 446, file = :mpw1b95_xc, inputs = :mgga, status = :values_checked),
    (name = :mpw1k_xc, libxc = "hyb_gga_xc_mpw1k", id = 405, file = :mpw1k_xc, inputs = :gga, status = :values_checked),
    (name = :mpw1kcis_xc, libxc = "hyb_mgga_xc_mpw1kcis", id = 566, file = :mpw1kcis_xc, inputs = :mgga, status = :values_checked),
    (name = :mpwkcis1k_xc, libxc = "hyb_mgga_xc_mpwkcis1k", id = 567, file = :mpw1kcis_xc, inputs = :mgga, status = :values_checked),
    (name = :mpw1lyp_xc, libxc = "hyb_gga_xc_mpw1lyp", id = 483, file = :mpw1lyp_xc, inputs = :gga, status = :values_checked),
    (name = :mpw1pbe_xc, libxc = "hyb_gga_xc_mpw1pbe", id = 484, file = :mpw1pbe_xc, inputs = :gga, status = :values_checked),
    (name = :mpw1pw_xc, libxc = "hyb_gga_xc_mpw1pw", id = 418, file = :mpw1pw_xc, inputs = :gga, status = :values_checked),
    (name = :mpw3lyp_xc, libxc = "hyb_gga_xc_mpw3lyp", id = 419, file = :mpw3lyp_xc, inputs = :gga, status = :values_checked),
    (name = :mpw3pw_xc, libxc = "hyb_gga_xc_mpw3pw", id = 415, file = :mpw3pw_xc, inputs = :gga, status = :values_checked),
    (name = :mpwlyp1m_xc, libxc = "hyb_gga_xc_mpwlyp1m", id = 453, file = :mpwlyp1m_xc, inputs = :gga, status = :values_checked),
    (name = :o3lyp_xc, libxc = "hyb_gga_xc_o3lyp", id = 404, file = :o3lyp_xc, inputs = :gga, status = :values_checked),
    (name = :opb3lyp_xc, libxc = "hyb_gga_xc_opb3lyp", id = 386, file = :opb3lyp_xc, inputs = :gga, status = :values_checked),
    (name = :pbe0_13_xc, libxc = "hyb_gga_xc_pbe0_13", id = 456, file = :pbe0_13_xc, inputs = :gga, status = :values_checked),
    (name = :pbe1kcis_xc, libxc = "hyb_mgga_xc_pbe1kcis", id = 568, file = :pbe1kcis_xc, inputs = :mgga, status = :values_checked),
    (name = :pbe38_xc, libxc = "hyb_gga_xc_pbe38", id = 393, file = :pbe38_xc, inputs = :gga, status = :values_checked),
    (name = :pbe50_xc, libxc = "hyb_gga_xc_pbe50", id = 290, file = :pbe50_xc, inputs = :gga, status = :values_checked),
    (name = :pbe_2x_xc, libxc = "hyb_gga_xc_pbe_2x", id = 392, file = :pbe_2x_xc, inputs = :gga, status = :values_checked),
    (name = :pbe_mol0_xc, libxc = "hyb_gga_xc_pbe_mol0", id = 273, file = :pbe_mol0_xc, inputs = :gga, status = :values_checked),
    (name = :pbe_molb0_xc, libxc = "hyb_gga_xc_pbe_molb0", id = 276, file = :pbe_molb0_xc, inputs = :gga, status = :values_checked),
    (name = :pbe_sol0_xc, libxc = "hyb_gga_xc_pbe_sol0", id = 274, file = :pbe_sol0_xc, inputs = :gga, status = :values_checked),
    (name = :pbeb0_xc, libxc = "hyb_gga_xc_pbeb0", id = 275, file = :pbeb0_xc, inputs = :gga, status = :values_checked),
    (name = :pbeh_xc, libxc = "hyb_gga_xc_pbeh", id = 406, file = :pbeh_xc, inputs = :gga, status = :values_checked),
    (name = :pjs18_x, libxc = "hyb_mgga_x_pjs18", id = 706, file = :pjs18_x, inputs = :mgga, status = :values_checked),
    (name = :pw6b95_xc, libxc = "hyb_mgga_xc_pw6b95", id = 451, file = :pw6b95_xc, inputs = :mgga, status = :values_checked),
    (name = :pwb6k_xc, libxc = "hyb_mgga_xc_pwb6k", id = 452, file = :pw6b95_xc, inputs = :mgga, status = :values_checked),
    (name = :pw86b95_xc, libxc = "hyb_mgga_xc_pw86b95", id = 442, file = :pw86b95_xc, inputs = :mgga, status = :values_checked),
    (name = :qtp17_xc, libxc = "hyb_gga_xc_qtp17", id = 460, file = :qtp17_xc, inputs = :gga, status = :values_checked),
    (name = :r2scanh_xc, libxc = "hyb_mgga_xc_r2scanh", id = 659, file = :r2scanh_xc, inputs = :mgga, status = :values_checked),
    (name = :r2scan0_xc, libxc = "hyb_mgga_xc_r2scan0", id = 660, file = :r2scanh_xc, inputs = :mgga, status = :values_checked),
    (name = :r2scan50_xc, libxc = "hyb_mgga_xc_r2scan50", id = 661, file = :r2scanh_xc, inputs = :mgga, status = :values_checked),
    (name = :rcam_b3lyp_xc, libxc = "hyb_gga_xc_rcam_b3lyp", id = 610, file = :rcam_b3lyp_xc, inputs = :gga, status = :values_checked),
    (name = :relpbe0_xc, libxc = "hyb_gga_xc_relpbe0", id = 325, file = :relpbe0_xc, inputs = :gga, status = :values_checked),
    (name = :revb3lyp_xc, libxc = "hyb_gga_xc_revb3lyp", id = 454, file = :revb3lyp_xc, inputs = :gga, status = :values_checked),
    (name = :revtpssh_xc, libxc = "hyb_mgga_xc_revtpssh", id = 458, file = :revtpssh_xc, inputs = :mgga, status = :values_checked),
    (name = :tpss1kcis_xc, libxc = "hyb_mgga_xc_tpss1kcis", id = 569, file = :tpss1kcis_xc, inputs = :mgga, status = :values_checked),
    (name = :tpssh_xc, libxc = "hyb_mgga_xc_tpssh", id = 457, file = :tpssh_xc, inputs = :mgga, status = :values_checked),
    (name = :tpss0_xc, libxc = "hyb_mgga_xc_tpss0", id = 396, file = :tpssh_xc, inputs = :mgga, status = :values_checked),
    (name = :wb97_xc, libxc = "hyb_gga_xc_wb97", id = 463, file = :wb97_xc, inputs = :gga, status = :values_checked),
    (name = :wb97x_d3_xc, libxc = "hyb_gga_xc_wb97x_d3", id = 399, file = :wb97_xc, inputs = :gga, status = :values_checked),
    (name = :wb97x_xc, libxc = "hyb_gga_xc_wb97x", id = 464, file = :wb97_xc, inputs = :gga, status = :values_checked),
    (name = :wb97x_v_xc, libxc = "hyb_gga_xc_wb97x_v", id = 466, file = :wb97x_v_xc, inputs = :gga, status = :values_checked),
    (name = :wc04_xc, libxc = "hyb_gga_xc_wc04", id = 611, file = :wc04_xc, inputs = :gga, status = :values_checked),
    (name = :wp04_xc, libxc = "hyb_gga_xc_wp04", id = 612, file = :wp04_xc, inputs = :gga, status = :values_checked),
    (name = :x1b95_xc, libxc = "hyb_mgga_xc_x1b95", id = 447, file = :x1b95_xc, inputs = :mgga, status = :values_checked),
    (name = :xb1k_xc, libxc = "hyb_mgga_xc_xb1k", id = 448, file = :x1b95_xc, inputs = :mgga, status = :values_checked),
    (name = :x3lyp_xc, libxc = "hyb_gga_xc_x3lyp", id = 411, file = :x3lyp_xc, inputs = :gga, status = :values_checked),
    (name = :amgb_2d_c, libxc = "lda_c_2d_amgb", id = 15, file = :amgb_2d_c, inputs = :lda, status = :values_checked),
    (name = :br78_c, libxc = "lda_c_br78", id = 552, file = :br78_c, inputs = :lda, status = :values_checked),
    (name = :chachiyo_lda_c, libxc = "lda_c_chachiyo", id = 287, file = :chachiyo_lda_c, inputs = :lda, status = :values_checked),
    (name = :karasiev_c, libxc = "lda_c_karasiev", id = 579, file = :chachiyo_lda_c, inputs = :lda, status = :values_checked),
    (name = :chachiyo_mod_c, libxc = "lda_c_chachiyo_mod", id = 307, file = :chachiyo_mod_c, inputs = :lda, status = :values_checked),
    (name = :karasiev_mod_c, libxc = "lda_c_karasiev_mod", id = 308, file = :chachiyo_mod_c, inputs = :lda, status = :values_checked),
    (name = :csc_1d_c, libxc = "lda_c_1d_csc", id = 18, file = :csc_1d_c, inputs = :lda, status = :values_checked),
    (name = :ehwlrg_1_1d_xc, libxc = "lda_xc_1d_ehwlrg_1", id = 536, file = :ehwlrg_1_1d_xc, inputs = :lda, status = :values_checked),
    (name = :ehwlrg_2_1d_xc, libxc = "lda_xc_1d_ehwlrg_2", id = 537, file = :ehwlrg_1_1d_xc, inputs = :lda, status = :values_checked),
    (name = :ehwlrg_3_1d_xc, libxc = "lda_xc_1d_ehwlrg_3", id = 538, file = :ehwlrg_1_1d_xc, inputs = :lda, status = :values_checked),
    (name = :epc17_c, libxc = "lda_c_epc17", id = 328, file = :epc17_c, inputs = :lda, status = :values_checked),
    (name = :epc17_2_c, libxc = "lda_c_epc17_2", id = 329, file = :epc17_c, inputs = :lda, status = :values_checked),
    (name = :epc18_1_c, libxc = "lda_c_epc18_1", id = 330, file = :epc18_1_c, inputs = :lda, status = :values_checked),
    (name = :epc18_2_c, libxc = "lda_c_epc18_2", id = 331, file = :epc18_1_c, inputs = :lda, status = :values_checked),
    (name = :exponential_1d_x, libxc = "lda_x_1d_exponential", id = 600, file = :exponential_1d_x, inputs = :lda, status = :formula_checked),
    (name = :gk72_c, libxc = "lda_c_gk72", id = 578, file = :gk72_c, inputs = :lda, status = :values_checked),
    (name = :gombas_c, libxc = "lda_c_gombas", id = 24, file = :gombas_c, inputs = :lda, status = :values_checked),
    (name = :hl_c, libxc = "lda_c_hl", id = 4, file = :hl_c, inputs = :lda, status = :values_checked),
    (name = :gl_c, libxc = "lda_c_gl", id = 5, file = :hl_c, inputs = :lda, status = :values_checked),
    (name = :vbh_c, libxc = "lda_c_vbh", id = 17, file = :hl_c, inputs = :lda, status = :values_checked),
    (name = :ksdt_xc, libxc = "lda_xc_ksdt", id = 259, file = :ksdt_xc, inputs = :lda, status = :values_checked),
    (name = :corrksdt_xc, libxc = "lda_xc_corrksdt", id = 318, file = :ksdt_xc, inputs = :lda, status = :values_checked),
    (name = :gdsmfb_xc, libxc = "lda_xc_gdsmfb", id = 577, file = :ksdt_xc, inputs = :lda, status = :values_checked),
    (name = :lda_2d_x, libxc = "lda_x_2d", id = 19, file = :lda_2d_x, inputs = :lda, status = :values_checked),
    (name = :lda_c_pw, libxc = "lda_c_pw", id = 12, file = :lda_c_pw, inputs = :lda, status = :formula_checked),
    (name = :ob_pw_c, libxc = "lda_c_ob_pw", id = 14, file = :lda_c_pw, inputs = :lda, status = :values_checked),
    (name = :pw_rpa_c, libxc = "lda_c_pw_rpa", id = 25, file = :lda_c_pw, inputs = :lda, status = :values_checked),
    (name = :rpw92_c, libxc = "lda_c_rpw92", id = 684, file = :lda_c_pw, inputs = :lda, status = :values_checked),
    (name = :upw92_c, libxc = "lda_c_upw92", id = 683, file = :lda_c_pw, inputs = :lda, status = :values_checked),
    (name = :lda_c_pz, libxc = "lda_c_pz", id = 9, file = :lda_c_pz, inputs = :lda, status = :formula_checked),
    (name = :ob_pz_c, libxc = "lda_c_ob_pz", id = 11, file = :lda_c_pz, inputs = :lda, status = :values_checked),
    (name = :pz_mod_c, libxc = "lda_c_pz_mod", id = 10, file = :lda_c_pz, inputs = :lda, status = :values_checked),
    (name = :lda_x_erf, libxc = "lda_x_erf", id = 546, file = :lda_x_erf, inputs = :lda, status = :values_checked),
    (name = :loos_1d_c, libxc = "lda_c_1d_loos", id = 26, file = :loos_1d_c, inputs = :lda, status = :values_checked),
    (name = :lp96_c, libxc = "lda_c_lp96", id = 289, file = :lp96_c, inputs = :lda, status = :values_checked),
    (name = :lp96_k, libxc = "lda_k_lp96", id = 580, file = :lp96_k, inputs = :lda, status = :formula_checked),
    (name = :lp_a_xc, libxc = "lda_xc_lp_a", id = 547, file = :lp_a_xc, inputs = :lda, status = :values_checked),
    (name = :lp_b_xc, libxc = "lda_xc_lp_b", id = 548, file = :lp_a_xc, inputs = :lda, status = :values_checked),
    (name = :lp_k, libxc = "lda_k_lp", id = 51, file = :lp_k, inputs = :lda, status = :values_checked),
    (name = :mcweeny_c, libxc = "lda_c_mcweeny", id = 551, file = :mcweeny_c, inputs = :lda, status = :values_checked),
    (name = :ml1_c, libxc = "lda_c_ml1", id = 22, file = :ml1_c, inputs = :lda, status = :values_checked),
    (name = :ml2_c, libxc = "lda_c_ml2", id = 23, file = :ml1_c, inputs = :lda, status = :values_checked),
    (name = :ow_c, libxc = "lda_c_ow", id = 574, file = :ow_c, inputs = :lda, status = :values_checked),
    (name = :ow_lyp_c, libxc = "lda_c_ow_lyp", id = 573, file = :ow_c, inputs = :lda, status = :values_checked),
    (name = :pk09_c, libxc = "lda_c_pk09", id = 554, file = :pk09_c, inputs = :lda, status = :values_checked),
    (name = :pmgb06_c, libxc = "lda_c_pmgb06", id = 590, file = :pmgb06_c, inputs = :lda, status = :values_checked),
    (name = :prm_2d_c, libxc = "lda_c_2d_prm", id = 16, file = :prm_2d_c, inputs = :lda, status = :values_checked),
    (name = :pw_erf_c, libxc = "lda_c_pw_erf", id = 654, file = :pw_erf_c, inputs = :lda, status = :values_checked),
    (name = :rae_x, libxc = "lda_x_rae", id = 549, file = :rae_x, inputs = :lda, status = :values_checked),
    (name = :rc04_c, libxc = "lda_c_rc04", id = 27, file = :rc04_c, inputs = :lda, status = :values_checked),
    (name = :rel_x, libxc = "lda_x_rel", id = 532, file = :rel_x, inputs = :lda, status = :values_checked),
    (name = :rpa_c, libxc = "lda_c_rpa", id = 3, file = :rpa_c, inputs = :lda, status = :values_checked),
    (name = :slater_x, libxc = "lda_x", id = 1, file = :slater_x, inputs = :lda, status = :formula_checked),
    (name = :sloc_x, libxc = "lda_x_sloc", id = 692, file = :sloc_x, inputs = :lda, status = :values_checked),
    (name = :soft_1d_x, libxc = "lda_x_1d_soft", id = 21, file = :soft_1d_x, inputs = :lda, status = :values_checked),
    (name = :teter93_xc, libxc = "lda_xc_teter93", id = 20, file = :teter93_xc, inputs = :lda, status = :values_checked),
    (name = :tf_k, libxc = "lda_k_tf", id = 50, file = :tf_k, inputs = :lda, status = :values_checked),
    (name = :tih_xc, libxc = "lda_xc_tih", id = 599, file = :tih_xc, inputs = :potential, status = :values_checked),
    (name = :vwn_1_c, libxc = "lda_c_vwn_1", id = 28, file = :vwn_1_c, inputs = :lda, status = :values_checked),
    (name = :vwn_2_c, libxc = "lda_c_vwn_2", id = 29, file = :vwn_2_c, inputs = :lda, status = :values_checked),
    (name = :vwn_3_c, libxc = "lda_c_vwn_3", id = 30, file = :vwn_3_c, inputs = :lda, status = :values_checked),
    (name = :vwn_4_c, libxc = "lda_c_vwn_4", id = 31, file = :vwn_4_c, inputs = :lda, status = :values_checked),
    (name = :w20_c, libxc = "lda_c_w20", id = 317, file = :w20_c, inputs = :lda, status = :values_checked),
    (name = :wigner_c, libxc = "lda_c_wigner", id = 2, file = :wigner_c, inputs = :lda, status = :values_checked),
    (name = :xalpha_c, libxc = "lda_c_xalpha", id = 6, file = :xalpha_c, inputs = :lda, status = :values_checked),
    (name = :yukawa_x, libxc = "lda_x_yukawa", id = 641, file = :yukawa_x, inputs = :lda, status = :values_checked),
    (name = :zlp_k, libxc = "lda_k_zlp", id = 550, file = :zlp_k, inputs = :lda, status = :values_checked),
    (name = :zlp_lda_xc, libxc = "lda_xc_zlp", id = 43, file = :zlp_lda_xc, inputs = :lda, status = :values_checked),
    (name = :b00_x, libxc = "mgga_x_b00", id = 284, file = :b00_x, inputs = :laplacian_tau, status = :values_checked),
    (name = :b88_c, libxc = "mgga_c_b88", id = 571, file = :b88_c, inputs = :mgga, status = :values_checked),
    (name = :b94_c, libxc = "mgga_c_b94", id = 397, file = :b94_c, inputs = :laplacian_tau, status = :values_checked),
    (name = :b97m_v_xc, libxc = "mgga_xc_b97m_v", id = 254, file = :b97m_v_xc, inputs = :mgga, status = :values_checked),
    (name = :bc95_c, libxc = "mgga_c_bc95", id = 240, file = :bc95_c, inputs = :mgga, status = :values_checked),
    (name = :bj06_x, libxc = "mgga_x_bj06", id = 207, file = :bj06_x, inputs = :potential, status = :values_checked),
    (name = :rpp09_x, libxc = "mgga_x_rpp09", id = 209, file = :bj06_x, inputs = :potential, status = :values_checked),
    (name = :tb09_x, libxc = "mgga_x_tb09", id = 208, file = :bj06_x, inputs = :potential, status = :values_checked),
    (name = :bloc_x, libxc = "mgga_x_bloc", id = 244, file = :bloc_x, inputs = :mgga, status = :values_checked),
    (name = :br89_explicit_x, libxc = "mgga_x_br89_explicit", id = 586, file = :br89_explicit_x, inputs = :laplacian_tau, status = :values_checked),
    (name = :br89_explicit_1_x, libxc = "mgga_x_br89_explicit_1", id = 602, file = :br89_explicit_x, inputs = :laplacian_tau, status = :formula_checked),
    (name = :br89_x, libxc = "mgga_x_br89", id = 206, file = :br89_x, inputs = :laplacian_tau, status = :values_checked),
    (name = :br89_1_x, libxc = "mgga_x_br89_1", id = 214, file = :br89_x, inputs = :laplacian_tau, status = :values_checked),
    (name = :cc06_xc, libxc = "mgga_xc_cc06", id = 229, file = :cc06_xc, inputs = :laplacian, status = :values_checked),
    (name = :cc_c, libxc = "mgga_c_cc", id = 387, file = :cc_c, inputs = :mgga, status = :values_checked),
    (name = :ccalda_c, libxc = "mgga_c_ccalda", id = 388, file = :ccalda_c, inputs = :mgga, status = :values_checked),
    (name = :cf22d_c, libxc = "mgga_c_cf22d", id = 341, file = :cf22d_c, inputs = :mgga, status = :values_checked),
    (name = :cf22d_x, libxc = "hyb_mgga_x_cf22d", id = 340, file = :cf22d_x, inputs = :mgga, status = :values_checked),
    (name = :cs_c, libxc = "mgga_c_cs", id = 72, file = :cs_c, inputs = :laplacian_tau, status = :values_checked),
    (name = :csk1_k, libxc = "mgga_k_csk1", id = 629, file = :csk1_k, inputs = :laplacian, status = :values_checked),
    (name = :csk4_k, libxc = "mgga_k_csk4", id = 630, file = :csk1_k, inputs = :laplacian, status = :values_checked),
    (name = :csk_loc1_k, libxc = "mgga_k_csk_loc1", id = 631, file = :csk_loc1_k, inputs = :laplacian, status = :values_checked),
    (name = :csk_loc4_k, libxc = "mgga_k_csk_loc4", id = 632, file = :csk_loc1_k, inputs = :laplacian, status = :values_checked),
    (name = :dldf_c, libxc = "mgga_c_dldf", id = 37, file = :dldf_c, inputs = :mgga, status = :values_checked),
    (name = :edmgga_x, libxc = "mgga_x_edmgga", id = 686, file = :edmgga_x, inputs = :laplacian_tau, status = :formula_checked),
    (name = :eel_x, libxc = "mgga_x_eel", id = 326, file = :eel_x, inputs = :mgga, status = :values_checked),
    (name = :ft98_x, libxc = "mgga_x_ft98", id = 319, file = :ft98_x, inputs = :laplacian, status = :values_checked),
    (name = :gdme_nv_x, libxc = "mgga_x_gdme_nv", id = 687, file = :gdme_nv_x, inputs = :laplacian_tau, status = :values_checked),
    (name = :gdme_0_x, libxc = "mgga_x_gdme_0", id = 689, file = :gdme_nv_x, inputs = :laplacian_tau, status = :values_checked),
    (name = :gdme_kos_x, libxc = "mgga_x_gdme_kos", id = 690, file = :gdme_nv_x, inputs = :laplacian_tau, status = :values_checked),
    (name = :gdme_vt_x, libxc = "mgga_x_gdme_vt", id = 691, file = :gdme_vt_x, inputs = :laplacian_tau, status = :values_checked),
    (name = :gea2_k, libxc = "mgga_k_gea2", id = 627, file = :gea2_k, inputs = :laplacian, status = :values_checked),
    (name = :gea4_k, libxc = "mgga_k_gea4", id = 628, file = :gea4_k, inputs = :laplacian, status = :values_checked),
    (name = :gvt4_x, libxc = "mgga_x_gvt4", id = 204, file = :gvt4_x, inputs = :mgga, status = :values_checked),
    (name = :gx_x, libxc = "mgga_x_gx", id = 575, file = :gx_x, inputs = :mgga, status = :values_checked),
    (name = :hle17_xc, libxc = "mgga_xc_hle17", id = 288, file = :hle17_xc, inputs = :mgga, status = :values_checked),
    (name = :hlta_x, libxc = "mgga_x_hlta", id = 698, file = :hlta_x, inputs = :mgga, status = :values_checked),
    (name = :hltapw_c, libxc = "mgga_c_hltapw", id = 699, file = :hltapw_c, inputs = :mgga, status = :values_checked),
    (name = :jk_x, libxc = "mgga_x_jk", id = 256, file = :jk_x, inputs = :laplacian, status = :values_checked),
    (name = :js17_2d_x, libxc = "mgga_x_2d_js17", id = 609, file = :js17_2d_x, inputs = :mgga, status = :values_checked),
    (name = :kcis_c, libxc = "mgga_c_kcis", id = 562, file = :kcis_c, inputs = :mgga, status = :values_checked),
    (name = :kcisk_c, libxc = "mgga_c_kcisk", id = 638, file = :kcisk_c, inputs = :mgga, status = :values_checked),
    (name = :ktbm_0_x, libxc = "mgga_x_ktbm_0", id = 735, file = :ktbm_0_x, inputs = :mgga, status = :values_checked),
    (name = :ktbm_10_x, libxc = "mgga_x_ktbm_10", id = 745, file = :ktbm_0_x, inputs = :mgga, status = :values_checked),
    (name = :ktbm_11_x, libxc = "mgga_x_ktbm_11", id = 746, file = :ktbm_0_x, inputs = :mgga, status = :values_checked),
    (name = :ktbm_12_x, libxc = "mgga_x_ktbm_12", id = 747, file = :ktbm_0_x, inputs = :mgga, status = :values_checked),
    (name = :ktbm_13_x, libxc = "mgga_x_ktbm_13", id = 748, file = :ktbm_0_x, inputs = :mgga, status = :values_checked),
    (name = :ktbm_14_x, libxc = "mgga_x_ktbm_14", id = 749, file = :ktbm_0_x, inputs = :mgga, status = :values_checked),
    (name = :ktbm_15_x, libxc = "mgga_x_ktbm_15", id = 750, file = :ktbm_0_x, inputs = :mgga, status = :values_checked),
    (name = :ktbm_16_x, libxc = "mgga_x_ktbm_16", id = 751, file = :ktbm_0_x, inputs = :mgga, status = :values_checked),
    (name = :ktbm_17_x, libxc = "mgga_x_ktbm_17", id = 752, file = :ktbm_0_x, inputs = :mgga, status = :values_checked),
    (name = :ktbm_18_x, libxc = "mgga_x_ktbm_18", id = 753, file = :ktbm_0_x, inputs = :mgga, status = :values_checked),
    (name = :ktbm_19_x, libxc = "mgga_x_ktbm_19", id = 754, file = :ktbm_0_x, inputs = :mgga, status = :values_checked),
    (name = :ktbm_1_x, libxc = "mgga_x_ktbm_1", id = 736, file = :ktbm_0_x, inputs = :mgga, status = :values_checked),
    (name = :ktbm_20_x, libxc = "mgga_x_ktbm_20", id = 755, file = :ktbm_0_x, inputs = :mgga, status = :values_checked),
    (name = :ktbm_21_x, libxc = "mgga_x_ktbm_21", id = 756, file = :ktbm_0_x, inputs = :mgga, status = :values_checked),
    (name = :ktbm_22_x, libxc = "mgga_x_ktbm_22", id = 757, file = :ktbm_0_x, inputs = :mgga, status = :values_checked),
    (name = :ktbm_23_x, libxc = "mgga_x_ktbm_23", id = 758, file = :ktbm_0_x, inputs = :mgga, status = :values_checked),
    (name = :ktbm_24_x, libxc = "mgga_x_ktbm_24", id = 759, file = :ktbm_0_x, inputs = :mgga, status = :values_checked),
    (name = :ktbm_2_x, libxc = "mgga_x_ktbm_2", id = 737, file = :ktbm_0_x, inputs = :mgga, status = :values_checked),
    (name = :ktbm_3_x, libxc = "mgga_x_ktbm_3", id = 738, file = :ktbm_0_x, inputs = :mgga, status = :values_checked),
    (name = :ktbm_4_x, libxc = "mgga_x_ktbm_4", id = 739, file = :ktbm_0_x, inputs = :mgga, status = :values_checked),
    (name = :ktbm_5_x, libxc = "mgga_x_ktbm_5", id = 740, file = :ktbm_0_x, inputs = :mgga, status = :values_checked),
    (name = :ktbm_6_x, libxc = "mgga_x_ktbm_6", id = 741, file = :ktbm_0_x, inputs = :mgga, status = :values_checked),
    (name = :ktbm_7_x, libxc = "mgga_x_ktbm_7", id = 742, file = :ktbm_0_x, inputs = :mgga, status = :values_checked),
    (name = :ktbm_8_x, libxc = "mgga_x_ktbm_8", id = 743, file = :ktbm_0_x, inputs = :mgga, status = :values_checked),
    (name = :ktbm_9_x, libxc = "mgga_x_ktbm_9", id = 744, file = :ktbm_0_x, inputs = :mgga, status = :values_checked),
    (name = :ktbm_gap_x, libxc = "mgga_x_ktbm_gap", id = 760, file = :ktbm_0_x, inputs = :mgga, status = :values_checked),
    (name = :l04_k, libxc = "mgga_k_l04", id = 617, file = :l04_k, inputs = :laplacian, status = :values_checked),
    (name = :l06_k, libxc = "mgga_k_l06", id = 618, file = :l04_k, inputs = :laplacian, status = :values_checked),
    (name = :lak_x, libxc = "mgga_x_lak", id = 342, file = :lak_x, inputs = :mgga, status = :values_checked),
    (name = :lp90_xc, libxc = "mgga_xc_lp90", id = 564, file = :lp90_xc, inputs = :laplacian, status = :values_checked),
    (name = :lta_x, libxc = "mgga_x_lta", id = 201, file = :lta_x, inputs = :mgga, status = :values_checked),
    (name = :m05_c, libxc = "mgga_c_m05", id = 237, file = :m05_c, inputs = :mgga, status = :values_checked),
    (name = :m05_2x_c, libxc = "mgga_c_m05_2x", id = 238, file = :m05_c, inputs = :mgga, status = :values_checked),
    (name = :m05_x, libxc = "hyb_mgga_x_m05", id = 438, file = :m05_x, inputs = :mgga, status = :values_checked),
    (name = :m05_2x_x, libxc = "hyb_mgga_x_m05_2x", id = 439, file = :m05_x, inputs = :mgga, status = :values_checked),
    (name = :m06_sx_x, libxc = "hyb_mgga_x_m06_sx", id = 310, file = :m06_sx_x, inputs = :mgga, status = :values_checked),
    (name = :m06l_c, libxc = "mgga_c_m06_l", id = 233, file = :m06l_c, inputs = :mgga, status = :formula_checked),
    (name = :m06_c, libxc = "mgga_c_m06", id = 235, file = :m06l_c, inputs = :mgga, status = :values_checked),
    (name = :m06_hf_c, libxc = "mgga_c_m06_hf", id = 234, file = :m06l_c, inputs = :mgga, status = :values_checked),
    (name = :m06_sx_c, libxc = "mgga_c_m06_sx", id = 311, file = :m06l_c, inputs = :mgga, status = :values_checked),
    (name = :revm06_c, libxc = "mgga_c_revm06", id = 306, file = :m06l_c, inputs = :mgga, status = :values_checked),
    (name = :revm06_l_c, libxc = "mgga_c_revm06_l", id = 294, file = :m06l_c, inputs = :mgga, status = :values_checked),
    (name = :m06l_x, libxc = "mgga_x_m06_l", id = 203, file = :m06l_x, inputs = :mgga, status = :formula_checked),
    (name = :m06_hf_x, libxc = "hyb_mgga_x_m06_hf", id = 444, file = :m06l_x, inputs = :mgga, status = :values_checked),
    (name = :m06_x, libxc = "hyb_mgga_x_m06", id = 449, file = :m06l_x, inputs = :mgga, status = :values_checked),
    (name = :revm06_l_x, libxc = "mgga_x_revm06_l", id = 293, file = :m06l_x, inputs = :mgga, status = :values_checked),
    (name = :revm06_x, libxc = "hyb_mgga_x_revm06", id = 305, file = :m06l_x, inputs = :mgga, status = :values_checked),
    (name = :m08_hx_c, libxc = "mgga_c_m08_hx", id = 78, file = :m08_hx_c, inputs = :mgga, status = :values_checked),
    (name = :m08_so_c, libxc = "mgga_c_m08_so", id = 77, file = :m08_hx_c, inputs = :mgga, status = :values_checked),
    (name = :m11_c, libxc = "mgga_c_m11", id = 76, file = :m08_hx_c, inputs = :mgga, status = :values_checked),
    (name = :revm11_c, libxc = "mgga_c_revm11", id = 172, file = :m08_hx_c, inputs = :mgga, status = :values_checked),
    (name = :m08_hx_x, libxc = "hyb_mgga_x_m08_hx", id = 295, file = :m08_hx_x, inputs = :mgga, status = :values_checked),
    (name = :m08_so_x, libxc = "hyb_mgga_x_m08_so", id = 296, file = :m08_hx_x, inputs = :mgga, status = :values_checked),
    (name = :m11_l_c, libxc = "mgga_c_m11_l", id = 75, file = :m11_l_c, inputs = :mgga, status = :values_checked),
    (name = :m11_l_x, libxc = "mgga_x_m11_l", id = 226, file = :m11_l_x, inputs = :mgga, status = :values_checked),
    (name = :m11_x, libxc = "hyb_mgga_x_m11", id = 297, file = :m11_x, inputs = :mgga, status = :values_checked),
    (name = :revm11_x, libxc = "hyb_mgga_x_revm11", id = 304, file = :m11_x, inputs = :mgga, status = :values_checked),
    (name = :mbeef_x, libxc = "mgga_x_mbeef", id = 249, file = :mbeef_x, inputs = :mgga, status = :values_checked),
    (name = :mbeefvdw_x, libxc = "mgga_x_mbeefvdw", id = 250, file = :mbeef_x, inputs = :mgga, status = :values_checked),
    (name = :mbr_x, libxc = "mgga_x_mbr", id = 716, file = :mbr_x, inputs = :mgga, status = :values_checked),
    (name = :mbrxc_bg_x, libxc = "mgga_x_mbrxc_bg", id = 696, file = :mbrxc_bg_x, inputs = :mgga, status = :values_checked),
    (name = :mbrxh_bg_x, libxc = "mgga_x_mbrxh_bg", id = 697, file = :mbrxh_bg_x, inputs = :mgga, status = :values_checked),
    (name = :mcml_x, libxc = "mgga_x_mcml", id = 644, file = :mcml_x, inputs = :mgga, status = :values_checked),
    (name = :mggac_x, libxc = "mgga_x_mggac", id = 711, file = :mggac_x, inputs = :mgga, status = :values_checked),
    (name = :mk00_x, libxc = "mgga_x_mk00", id = 230, file = :mk00_x, inputs = :laplacian_tau, status = :values_checked),
    (name = :mk00b_x, libxc = "mgga_x_mk00b", id = 243, file = :mk00b_x, inputs = :laplacian_tau, status = :values_checked),
    (name = :mn12_l_c, libxc = "mgga_c_mn12_l", id = 74, file = :mn12_l_c, inputs = :mgga, status = :values_checked),
    (name = :mn12_sx_c, libxc = "mgga_c_mn12_sx", id = 73, file = :mn12_l_c, inputs = :mgga, status = :values_checked),
    (name = :mn15_c, libxc = "mgga_c_mn15", id = 269, file = :mn12_l_c, inputs = :mgga, status = :values_checked),
    (name = :mn15_l_c, libxc = "mgga_c_mn15_l", id = 261, file = :mn12_l_c, inputs = :mgga, status = :values_checked),
    (name = :mn12_l_x, libxc = "mgga_x_mn12_l", id = 227, file = :mn12_l_x, inputs = :mgga, status = :values_checked),
    (name = :mn15_l_x, libxc = "mgga_x_mn15_l", id = 260, file = :mn12_l_x, inputs = :mgga, status = :values_checked),
    (name = :mn15_x, libxc = "hyb_mgga_x_mn15", id = 268, file = :mn12_l_x, inputs = :mgga, status = :values_checked),
    (name = :ms0_x, libxc = "mgga_x_ms0", id = 221, file = :ms0_x, inputs = :mgga, status = :values_checked),
    (name = :ms1_x, libxc = "mgga_x_ms1", id = 222, file = :ms0_x, inputs = :mgga, status = :values_checked),
    (name = :ms2_rev_x, libxc = "mgga_x_ms2_rev", id = 228, file = :ms0_x, inputs = :mgga, status = :formula_checked),
    (name = :ms2_x, libxc = "mgga_x_ms2", id = 223, file = :ms0_x, inputs = :mgga, status = :values_checked),
    (name = :ms2h_x, libxc = "hyb_mgga_x_ms2h", id = 224, file = :ms0_x, inputs = :mgga, status = :values_checked),
    (name = :ms2b_x, libxc = "mgga_x_ms2b", id = 300, file = :ms2b_x, inputs = :mgga, status = :values_checked),
    (name = :ms2bs_x, libxc = "mgga_x_ms2bs", id = 301, file = :ms2b_x, inputs = :mgga, status = :values_checked),
    (name = :msb86bl_x, libxc = "mgga_x_msb86bl", id = 765, file = :msb86bl_x, inputs = :mgga, status = :values_checked),
    (name = :rmsb86bl_x, libxc = "mgga_x_rmsb86bl", id = 766, file = :msb86bl_x, inputs = :mgga, status = :formula_checked),
    (name = :mspbel_x, libxc = "mgga_x_mspbel", id = 761, file = :mspbel_x, inputs = :mgga, status = :values_checked),
    (name = :rmspbel_x, libxc = "mgga_x_rmspbel", id = 762, file = :mspbel_x, inputs = :mgga, status = :formula_checked),
    (name = :msrpbel_x, libxc = "mgga_x_msrpbel", id = 763, file = :msrpbel_x, inputs = :mgga, status = :values_checked),
    (name = :rmsrpbel_x, libxc = "mgga_x_rmsrpbel", id = 764, file = :msrpbel_x, inputs = :mgga, status = :formula_checked),
    (name = :mvs_x, libxc = "mgga_x_mvs", id = 257, file = :mvs_x, inputs = :mgga, status = :values_checked),
    (name = :mvsh_x, libxc = "hyb_mgga_x_mvsh", id = 474, file = :mvs_x, inputs = :mgga, status = :values_checked),
    (name = :mvsb_x, libxc = "mgga_x_mvsb", id = 302, file = :mvsb_x, inputs = :mgga, status = :values_checked),
    (name = :mvsbs_x, libxc = "mgga_x_mvsbs", id = 303, file = :mvsb_x, inputs = :mgga, status = :values_checked),
    (name = :otpss_d_xc, libxc = "mgga_xc_otpss_d", id = 64, file = :otpss_d_xc, inputs = :mgga, status = :values_checked),
    (name = :pbe_gx_x, libxc = "mgga_x_pbe_gx", id = 576, file = :pbe_gx_x, inputs = :mgga, status = :values_checked),
    (name = :pc07_k, libxc = "mgga_k_pc07", id = 543, file = :pc07_k, inputs = :laplacian, status = :values_checked),
    (name = :pc07_opt_k, libxc = "mgga_k_pc07_opt", id = 634, file = :pc07_k, inputs = :laplacian, status = :values_checked),
    (name = :pgsl025_k, libxc = "mgga_k_pgsl025", id = 220, file = :pgsl025_k, inputs = :laplacian, status = :values_checked),
    (name = :pkzb_c, libxc = "mgga_c_pkzb", id = 239, file = :pkzb_c, inputs = :mgga, status = :values_checked),
    (name = :pkzb_x, libxc = "mgga_x_pkzb", id = 213, file = :pkzb_x, inputs = :mgga, status = :values_checked),
    (name = :prhg07_2d_x, libxc = "mgga_x_2d_prhg07", id = 210, file = :prhg07_2d_x, inputs = :laplacian_tau, status = :formula_checked),
    (name = :prhg07_prp10_2d_x, libxc = "mgga_x_2d_prhg07_prp10", id = 211, file = :prhg07_prp10_2d_x, inputs = :potential, status = :formula_checked),
    (name = :r2scan_c, libxc = "mgga_c_r2scan", id = 498, file = :r2scan_c, inputs = :mgga, status = :values_checked),
    (name = :r2scan01_c, libxc = "mgga_c_r2scan01", id = 642, file = :r2scan_c, inputs = :mgga, status = :values_checked),
    (name = :r2scan_x, libxc = "mgga_x_r2scan", id = 497, file = :r2scan_x, inputs = :mgga, status = :values_checked),
    (name = :r2scan01_x, libxc = "mgga_x_r2scan01", id = 645, file = :r2scan_x, inputs = :mgga, status = :values_checked),
    (name = :r2scanl_c, libxc = "mgga_c_r2scanl", id = 719, file = :r2scanl_c, inputs = :laplacian, status = :values_checked),
    (name = :r2scanl_x, libxc = "mgga_x_r2scanl", id = 718, file = :r2scanl_x, inputs = :laplacian, status = :values_checked),
    (name = :r4scan_x, libxc = "mgga_x_r4scan", id = 650, file = :r4scan_x, inputs = :mgga, status = :values_checked),
    (name = :rda_k, libxc = "mgga_k_rda", id = 621, file = :rda_k, inputs = :laplacian, status = :values_checked),
    (name = :regtm_x, libxc = "mgga_x_regtm", id = 626, file = :regtm_x, inputs = :mgga, status = :values_checked),
    (name = :regtpss_x, libxc = "mgga_x_regtpss", id = 603, file = :regtpss_x, inputs = :mgga, status = :values_checked),
    (name = :revscan_c, libxc = "mgga_c_revscan", id = 582, file = :revscan_c, inputs = :mgga, status = :values_checked),
    (name = :revscan_vv10_c, libxc = "mgga_c_revscan_vv10", id = 585, file = :revscan_vv10_c, inputs = :mgga, status = :formula_checked),
    (name = :revscanl_x, libxc = "mgga_x_revscanl", id = 701, file = :revscanl_x, inputs = :laplacian, status = :values_checked),
    (name = :revtm_c, libxc = "mgga_c_revtm", id = 694, file = :revtm_c, inputs = :mgga, status = :values_checked),
    (name = :revtpss_c, libxc = "mgga_c_revtpss", id = 241, file = :revtpss_c, inputs = :mgga, status = :values_checked),
    (name = :revtpss_x, libxc = "mgga_x_revtpss", id = 212, file = :revtpss_x, inputs = :mgga, status = :values_checked),
    (name = :rlda_x, libxc = "mgga_x_rlda", id = 688, file = :rlda_x, inputs = :laplacian_tau, status = :values_checked),
    (name = :rmggac_c, libxc = "mgga_c_rmggac", id = 643, file = :rmggac_c, inputs = :mgga, status = :values_checked),
    (name = :rppscan_c, libxc = "mgga_c_rppscan", id = 649, file = :rppscan_c, inputs = :mgga, status = :values_checked),
    (name = :rppscan_x, libxc = "mgga_x_rppscan", id = 648, file = :rppscan_x, inputs = :mgga, status = :values_checked),
    (name = :rregtm_c, libxc = "mgga_c_rregtm", id = 391, file = :rregtm_c, inputs = :mgga, status = :values_checked),
    (name = :rscan_c, libxc = "mgga_c_rscan", id = 494, file = :rscan_c, inputs = :mgga, status = :values_checked),
    (name = :rscan_x, libxc = "mgga_x_rscan", id = 493, file = :rscan_x, inputs = :mgga, status = :values_checked),
    (name = :rtpss_x, libxc = "mgga_x_rtpss", id = 299, file = :rtpss_x, inputs = :mgga, status = :values_checked),
    (name = :sa_tpss_x, libxc = "mgga_x_sa_tpss", id = 542, file = :sa_tpss_x, inputs = :mgga, status = :values_checked),
    (name = :scan_c, libxc = "mgga_c_scan", id = 267, file = :scan_c, inputs = :mgga, status = :formula_checked),
    (name = :scan_rvv10_c, libxc = "mgga_c_scan_rvv10", id = 292, file = :scan_rvv10_c, inputs = :mgga, status = :values_checked),
    (name = :scan_vv10_c, libxc = "mgga_c_scan_vv10", id = 584, file = :scan_vv10_c, inputs = :mgga, status = :formula_checked),
    (name = :scan_x, libxc = "mgga_x_scan", id = 263, file = :scan_x, inputs = :mgga, status = :formula_checked),
    (name = :revscan0_x, libxc = "hyb_mgga_x_revscan0", id = 583, file = :scan_x, inputs = :mgga, status = :formula_checked),
    (name = :revscan_x, libxc = "mgga_x_revscan", id = 581, file = :scan_x, inputs = :mgga, status = :values_checked),
    (name = :scan0_x, libxc = "hyb_mgga_x_scan0", id = 264, file = :scan_x, inputs = :mgga, status = :values_checked),
    (name = :scanl_c, libxc = "mgga_c_scanl", id = 702, file = :scanl_c, inputs = :laplacian, status = :values_checked),
    (name = :scanl_rvv10_c, libxc = "mgga_c_scanl_rvv10", id = 703, file = :scanl_rvv10_c, inputs = :laplacian, status = :formula_checked),
    (name = :scanl_vv10_c, libxc = "mgga_c_scanl_vv10", id = 704, file = :scanl_vv10_c, inputs = :laplacian, status = :formula_checked),
    (name = :scanl_x, libxc = "mgga_x_scanl", id = 700, file = :scanl_x, inputs = :laplacian, status = :values_checked),
    (name = :task_x, libxc = "mgga_x_task", id = 707, file = :task_x, inputs = :mgga, status = :values_checked),
    (name = :mtask_x, libxc = "mgga_x_mtask", id = 724, file = :task_x, inputs = :mgga, status = :values_checked),
    (name = :tau_hcth_x, libxc = "mgga_x_tau_hcth", id = 205, file = :tau_hcth_x, inputs = :mgga, status = :values_checked),
    (name = :bmk_x, libxc = "hyb_mgga_x_bmk", id = 279, file = :tau_hcth_x, inputs = :mgga, status = :values_checked),
    (name = :hyb_tau_hcth_x, libxc = "hyb_mgga_x_tau_hcth", id = 282, file = :tau_hcth_x, inputs = :mgga, status = :values_checked),
    (name = :th_x, libxc = "mgga_x_th", id = 225, file = :th_x, inputs = :mgga, status = :values_checked),
    (name = :tlda_x, libxc = "mgga_x_tlda", id = 685, file = :tlda_x, inputs = :mgga, status = :values_checked),
    (name = :tm_c, libxc = "mgga_c_tm", id = 251, file = :tm_c, inputs = :mgga, status = :values_checked),
    (name = :tm_x, libxc = "mgga_x_tm", id = 540, file = :tm_x, inputs = :mgga, status = :values_checked),
    (name = :revtm_x, libxc = "mgga_x_revtm", id = 693, file = :tm_x, inputs = :mgga, status = :values_checked),
    (name = :tpss_c, libxc = "mgga_c_tpss", id = 231, file = :tpss_c, inputs = :mgga, status = :formula_checked),
    (name = :tpss_gaussian_c, libxc = "mgga_c_tpss_gaussian", id = 323, file = :tpss_c, inputs = :mgga, status = :values_checked),
    (name = :tpss_x, libxc = "mgga_x_tpss", id = 202, file = :tpss_x, inputs = :mgga, status = :formula_checked),
    (name = :modtpss_x, libxc = "mgga_x_modtpss", id = 245, file = :tpss_x, inputs = :mgga, status = :values_checked),
    (name = :tpssloc_c, libxc = "mgga_c_tpssloc", id = 247, file = :tpssloc_c, inputs = :mgga, status = :values_checked),
    (name = :tpsslyp1w_xc, libxc = "mgga_xc_tpsslyp1w", id = 242, file = :tpsslyp1w_xc, inputs = :mgga, status = :values_checked),
    (name = :vcml_rvv10_xc, libxc = "mgga_xc_vcml_rvv10", id = 652, file = :vcml_rvv10_xc, inputs = :mgga, status = :values_checked),
    (name = :vcml_x, libxc = "mgga_x_vcml", id = 651, file = :vcml_x, inputs = :mgga, status = :values_checked),
    (name = :vsxc_c, libxc = "mgga_c_vsxc", id = 232, file = :vsxc_c, inputs = :mgga, status = :values_checked),
    (name = :vt84_x, libxc = "mgga_x_vt84", id = 541, file = :vt84_x, inputs = :mgga, status = :values_checked),
    (name = :zlp_xc, libxc = "mgga_xc_zlp", id = 42, file = :zlp_xc, inputs = :laplacian, status = :values_checked),
]
