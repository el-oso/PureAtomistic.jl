# Numerically delicate forms (from the second readings), for the converter's hints
List 03
- js18_x: jloc, j1, j2, j3 cancel at large a (low density); a series is needed from about a = 1.35 (jloc, j1), 0.27 (j2), 0.32 (j3)
- rel_x: sqrt(1+b^2)/b - asinh(b)/b^2 at small bF
- b88_c, b94_c, b94_hyb: 1 - 2 log1p(z/2)/z and z - log1p(z) at small z
- vmt84 (both): h/s^2 is 0/0 at s = 0; am05_x: s^(3/2) then ^(2/3) at s = 0 (derivatives); gaploc_c: s^8.5 and t^3/t^3 at large arguments
- gapc, gaploc, kcis, kcisk: gap*d1 - e0^2 partly cancels; kcisk has a kink at max(0, ...)
- poles: jk_x at 3x^2 = 2u, 0/0 at x = u = 0; cc06_xc at 1 + gamma L = 0; l04/l06 at 1 + v/kappa = 0, v < 0
- alpha = tau - tau_W near one orbital: bc95 family, b88_c, b94_c, ccalda_c (steep); cs_c cancels between kinetic terms
List 02
- ityh_x, ityh_pbe_x, ityh_optx_x, sfat_x, sfat_pbe_x: cancel at large a = omega/(2k); a series is needed from about a = 1.35 (erf) and 1.92 (Yukawa)
- meyer_k: 0/0 at s = 0, 0*inf at s = 6, f ~ 1/(3y^2) by cancellation at large y = s/6; mggac_x: expm1(-w)/w at w -> 0; fd_lb94_x, fd_revlb94_x: log endpoint singularity at v = 0
- pk09_c: 0*inf at zeta = +-1; at small k the atanh argument -> 1 and the 1/k, 1/k^2 terms cancel; num_r/den_r nearly common zeros near rs 1.5; den_z about -0.002 for zeta 0.7 to 1
- lb_x, lbm_x: real jump at x = 300; case21_xc: third-derivative jumps at the spline knots; acggap_c, sg4_c: expm1(-ec/(gamma phi^3)) as ec -> 0; gr_k, ludena_k, gp85_k depend on `electrons` (default 1)
List 06 (no corrections)
- lda_x_erf, yukawa_x: cancel at large a; series from a = 1.35 and 1.92; yukawa_x 0*inf at omega = 0
- tm_c, revtm_c: xi^2 (1 -+ zeta)^(-4/3) 0*inf at |zeta| = 1, limit C0 = sum c = 0.42; kinks from min/max; pw91_c, pbe_c, regtpss_c: A t^2 when eps_c -> 0
- vt84_x: sqrt of 0 at zero gradient (derivatives); airy_x, lag_x, q2d_x: fractional powers of s at 0; airy_x: a5 and a7 terms nearly cancel
- pbepow_x: 1 - y^100 at large s, use -expm1(100 log1p(-kappa/(kappa + 100 mu s^2))); chachiyo_x, chachiyo_c: f(zeta) and 1 - g^3 at small zeta
- MN12 type, CF22D: large alternating sums; eel_x: essential singularity at s^2 = x0 and y = x0; csk*: at z -> 0-
- csk1_k, csk_loc1_k and their a = 4 variants: F jumps by 1 at z = -dmax (dmax = 2^(52/a), Libxc's cutoff, in the files); a rewritten form for z < -2 must keep this branch: for z < -dmax, F = 1 + 5p/3
List 08 (no corrections)
- ml1_c, ml2_c: 0/0 at |zeta| = 1, limit 0; w94_c, wl_c: singular derivatives at |zeta| = 1; w94_c: |zeta|^(5/3) at 0; task_x: exp(-c/sqrt(s)) at s = 0; g96_x: x^(3/2)
- wb97*, pjs18_x and every use of ityh/erf_x: cancel at large a = omega/(2k); series from a = 1.35 (erf), 1.92 (Yukawa), 0.27 and 0.32 (J2, J3 of pjs18_x)
- prm_2d_c: f - 1 = -(sqrt(pi)/2)/(b + sqrt(pi)/2); loos_1d_c: v = 2/(1 + sqrt(1 + 4 k rs)); amgb_2d_c: expm1, a series in zeta for ex6; amgb_2d_c, csc_1d_c, ml1_c: log1p
- exponential_1d_x, soft_1d_x: log singularity at v = 0; soft_1d_x: int v K0 = 1 - u K1(u); gk72_c: small jumps at rs = 0.7 and 10
- the guard factor 1 - exp(-4 (y_s/1e-10)^2) is kept in dldf_c, m05_c and m06l_c: it is 1 in Float64 only for y_s above 3.1e-10, and tau_s at its threshold 1e-20 gives a smaller y_s at every density above 5e-7
List 04 (no corrections; tih_xc written, read once)
- q2d_c at s = 0 (rs2 = 0, multiplied by w = 0); mbrxc_bg_x at b = 0; b97m_v `wop` when both y -> 0; op_*_c for an empty channel; pkzb_c z and zt at tau = 0; PBE-type A as e_c -> 0
- br89_explicit_x near curv = 0: |y| up to 3e12, y^5 overflows Float32: use the ratio in 1/y; br89-type hole at large negative curv: b -> 0 (limit 1/2)
- prhg07, prp10: the uniform gas is exactly the Lambert W branch point; expand I0(h/2) in 1 + C/pi; rlda, mk00, mk00b: pole at 2y = u/4
- ol2, thakkar linear in x, opwlyp x^0.79, op_g96 x^1.5 at zero gradient; zvpbeint |zeta|^4.5 (4 derivatives only); pc07: cuts at a/40, 39a/40, exp(40) inside
- bj06, tb09, rpp09, prp10: sqrt of tau - tau_w at 0 (one-electron regions), Libxc floors it at 1e-10
List 01 (no corrections)
- chachiyo_x at s = 0 (log1p and a series); gas22 wo/tr and hltapw m_s with an empty channel; bloc: z^(4 - 3.3 z) derivatives at z = 0; rda: pole at 1 + beta3 (s^2 + c q) = 0 (q about 5.04 at s = 0), sqrt(s^4 + a q^2) at 0
- SCAN type and lak: exp(-a1/sqrt(s)), exp(-1/s^2): derivatives 0*inf at s = 0; lak: 1 - fx at small alpha, hge (1 - k) at large s; Libxc floors lak's alpha (one-orbital derivatives differ)
- gas22, cam_s12: att_s at low density (series from 1.35); r2scan_c: de0 - de1, log1p(1/Q) at large rs, 1 - g at small s or t; SCAN-L: tau - tau_W where PC07 returns tau_W; 1 - zeta^12 near |zeta| = 1; chachiyo_c: exponent h/eps at low density
List 05 (no corrections)
- tpss_x, revtpss_x, rtpss_x, sa_tpss_x: z = 5p/(5p + 3 alpha) is 0/0 at s = 0, alpha = 0; regtpss_x calls revtpss_x(s, 0), so it meets this at every s = 0
- tpss_c, revtpss_c, tpssloc_c: xi^2 (1 -+ zeta)^(-4/3) 0*inf at zeta = +-1 (product -> 0); kinks from min/max
- gg99_x, kgg99_x: 0/0 at x = 0; ol1_k, ol2_k, p86*, th*: linear in |grad n|, sigma derivatives diverge at zero gradient
- erf_x, pbe_erf_gws_x: cancel at large m = omega/(2k), series from 1.35; pbe_erf_gws_x: b 0/0 at m -> 0, limit 7/81; bn05_xc (1.92), lc_tmlyp_xc (1.35, 0.27, 0.32)
- pw_erf_c: C4 at small rs, Q log of a ratio near 1; lyp_c, tm_lyp_c near full polarization; ft98_x: q2 ~ 2|q3| for large negative q3
List 07 (no corrections)
- wpbeh_x: log + E1x cancel at small s and omega -> 0; L3..L8 at small nu; (3 pi/4 + ga)/gb just above s = 0.08
- HJS: denominator of H of hjs_b88_x about 0.034 near s = 1.4, omega = 0 relies on the 1e-10 floor; hjs_b88_v2_x: S = log1p(xi) - log(exp(-s) + xi) at small s
- m11_x, revm11_x, m11_l_x: attenuation at large k_s (series from 1.35), 1/k_s at omega = 0
- ft97_c: 2q - E1x(1 + 2 mu q) at large mu; hl/gl/vbh_c at large rs; pmgb06_c: powers of 1/rs at small rs; edmgga_x: exp(asinh) for very negative Q; revtca_c: 1 - sinc^2 at small v; ksdt family: 1/theta at small T
