# PureXC phase 2: nonlocal correlation (VV10 and vdW-DF), design

Status: design for user review, 2026-12-16. No code is written by this document.

Scope (user rulings 15-16 Dec):

- VV10 nonlocal correlation (Vydrov and Van Voorhis, J. Chem. Phys. 133, 244103 (2010), [VV10]) for
  method 13 `wb97m_v` (b = 6.0, C = 0.01, already fields of `WB97MV`), and the same kernel at the
  parameters of `gga_xc_vv10` (Libxc 255: b = 5.9, C = 0.0093).
- vdW-DF nonlocal correlation (Dion et al., Phys. Rev. Lett. 92, 246401 (2004), [D04]) for method 14
  `pbe_vdw` and method 15 `b88_vdw`. Their local parts are on main (`pbe_x` + `lda_c_pw`,
  `b88_x` + `lda_c_pw`, Klimes, Bowler, Michaelides, J. Phys.: Condens. Matter 22, 022201 (2010),
  [K10] Eq. (1)); ruling 2026-11-26: correct vdW-DF = GGA exchange + LDA correlation + [D04]
  nonlocal.
- Stays in PureXC (QuantumEngine PLAN.md step B12). A method counts only when its nonlocal part
  passes (section 8).

This document builds on, and where it differs amends, three existing records:
`docs/superpowers/specs/2026-12-05-purexc-vv10.md` (VV10 equations (V1)-(V10), rules N1-N6, reference
rows, open questions Q-V1..Q-V12), `docs/superpowers/plans/2026-12-05-purexc-vv10.md` (its tasks), and
`PureXC/specs/nlc/vv10.md`, `PureXC/specs/notes/vdw-methods.md` (kernels, constants, sources). It does
not restate their equations; "(V7)" etc. refer to the VV10 spec. What changes since 5 Dec:

| Item | 5 Dec | Now |
|---|---|---|
| Execution | each task times and pushes | fast local checks per task; one batched heavy run (section 9) |
| Speed targets | 2.0 vs a C loop, 1.05 vs a Rust loop | hardware-limit share (both kernels) plus faster than ERKALE (VV10), section 6 |
| `wb97m_v` shape (old D9) | open | settled on main: `WB97MV` has fields `nlc_b`, `nlc_C` |
| vdW-DF | out of scope (B13) | in scope, same grid API |
| Q-V1 (design Non-goal) | open | settled by the user's scope above: PureXC evaluates the double sum |

Facts marked **not read** or **not verified** were not checked for this document.

## 1. API

### What QE's SCF needs

QuantumEngine's grid XC (spec 05-dft.md) loops over grid batches, calls
`PureXC.xc_evaluate!(out, f, Val(1), rho, sigma)` per batch and contracts `vrho`, `vsigma` with
the AOs. A nonlocal term cannot run per batch: E_nl needs every point's (n, gradient) before any
point's output is known. QE therefore needs, once per SCF iteration:

1. the total density n_i and gamma_i = |grad n|^2 at every point of one grid (a full pass of AO
   evaluation, then arrays of length N);
2. E_nl, and per point `vrho_i`, `vsigma_i` (the first derivatives of E_nl with respect to n_i and
   gamma_i, divided by the weight), which QE contracts with the AOs exactly as for a semilocal GGA;
3. nothing else: no second derivatives, no kernel matrix.

QE calls `nlc_evaluate!` only when the functional asks for it. Nothing in 05-dft.md or PLAN.md asks
for an order above 1 of a nonlocal term. QE's TDDFT/response and analytic-Hessian steps would
(section 1 "Higher orders").

### The API (the smallest that does this)

Kept from the 5 Dec spec section 7 (names there are the proposal; this document confirms them):

- Term types, not `AbstractFunctional`s (no point evaluation): `abstract type NonlocalCorrelation{T}`;
  `VV10Correlation{T}` (b, C, density threshold, derived beta and K_kappa*b) built by
  `vv10(T = Float64; b = 5.9, C = 0.0093, density_threshold = 1e-15)`; and new `VdWDF{T}` built by
  `vdw_df1(T = Float64; density_threshold = ...)` with Z_ab = -0.8491 a field (data, not a type
  parameter).
- `nonlocal_term(f)` returns the term a functional asks for, or `nothing`. `nlc_parameters(f)` of the
  5 Dec spec is kept for the VV10 pair `(b, C)` and is `(0, 0)` where there is none, Libxc's
  convention.
  - `nonlocal_term(wb97m_v())` is `VV10Correlation` with b = 6, C = 0.01 and the host density
    threshold 1e-13 (rule N1).
  - `XC` gains a keyword `nlc = nothing`; `pbe_vdw()` and `b88_vdw()` carry `vdw_df1()`.
  - `xc_evaluate!` evaluates the semilocal part only and ignores `nlc`; this is documented, tested
    (outputs of `pbe_vdw()` unchanged bit for bit), and keeps every recorded semilocal cell's code
    shape (checked in the batched run, section 9).
- Grid evaluation in the three calls of the 5 Dec spec, same for both kernels:
  `nlc_workspace(term, npoints)`, `nlc_prepare!(ws, term, k, r, w, rho, sigma)`,
  `nlc_accumulate!(out, ws, term, k, points)`, and `nlc_evaluate!(out, ws, term, k, r, w, rho, sigma)`
  returning E. Inputs `r` (3 x N, bohr), `w`, `rho`, `sigma` in `xc_evaluate!`'s layout; outputs `e`
  (energy per volume), `vrho`, `vsigma` in `xc_evaluate!`'s layout so QE adds them to the semilocal
  arrays. `k` is `Val(0)` or `Val(1)`. The split into prepare and accumulate over index ranges lets
  QE spread the O(N^2) sum over its own threads while PureXC stays single-threaded and
  allocation-free (a `!` name, `:noalloc`).
- Spin: both terms are functionals of the total density. Polarized input forms n = rho_a + rho_b and
  gamma = sigma_aa + 2 sigma_ab + sigma_bb; outputs `vrho` equal in both rows, `vsigma` = (F, 2F, F)
  (VV10 spec section 6). For vdW-DF this is the convention [K11] states ("for spin polarized atoms we
  evaluate the E_c^nl term on the sum of the two spin-densities", Klimes et al., PRB 83, 195131,
  read as arXiv:1102.1358) with q0 from the unpolarized LDA at n (zeta = 0). A spin-resolved vdW-DF
  (Thonhauser et al., PRL 115, 136402 (2015)) is **not read** and not built.

### The shared kernel contract (what makes two tracks possible)

Both kernels have the form

    E = (1/2) sum_i sum_j w_i n_i w_j n_j Phi(R_ij; p_i, p_j)         (+ beta * sum_i w_i n_i for VV10)

with per-point parameters p (VV10: kappa_i, omega0_i; vdW-DF: q0_i), the diagonal included. The
potential is the exact gradient of this discrete energy (the identity of the 5 Dec spec after (V10)):

    A_i = sum_j q_j Phi_ij,                    q_j = w_j n_j
    B_i^(m) = sum_j q_j dPhi_ij / dp_i^(m)       (VV10: m = kappa, omega0 -> U_i, W_i; vdW-DF: m = q0)
    e_i = n_i (beta + A_i/2),  vrho_i = beta + A_i + n_i sum_m (dp^(m)/dn)_i B_i^(m),
    vsigma_i = n_i sum_m (dp^(m)/dgamma)_i B_i^(m)

(for vdW-DF beta = 0 and sigma = gamma). The shared code owns validation, thresholds (rules N1-N6),
the structure-of-arrays workspace, the range loop and the output layout. A kernel supplies only:
(a) `_nlc_point(term, Val(k), n, gamma)` returning p and its first derivatives (by PureTaylor),
(b) `_nlc_pair(term, ...)` returning Phi and the partials with respect to the outer point's p.
This separation is the proposal for Task 0 of the plan and the line along which the work splits.

### Derivative orders

- Order 0 (energy) and order 1 (`vrho`, `vsigma`) are built. Reason: QE's SCF needs them
  (05-dft.md) and nothing else asks.
- Higher orders. The second functional derivative is a two-point kernel with N x N entries
  (response of the nonlocal potential to a density change is non-diagonal). Anything needing it
  (TDDFT kernel, analytic Hessian, CPKS) would need either matrix-free products
  (Hessian-vector products by one more pair sum) or a different API. PureXC would add a
  Hessian-vector product `nlc_hvp!`, not a kernel matrix. Not specified; asked by nothing now.
  Orders 2-4 as PureXC's gates define them for semilocal cells do not apply to the nonlocal term;
  this is a deliberate difference, recorded in the docs.
- Nuclear gradients ([VV10] Eqs. (22)-(26), spec (V9); the vdW-DF analogue is [T07]-style, **not
  read**) need the atom of each point and the caller's weight derivatives. Not built now; the pair pass is shaped for them (section 6a).

### Composition with `xc_evaluate!`

QE builds one grid per term, so the API is grid-agnostic: the caller passes whichever grid it chose.
Following Q-Chem's documented practice ("by default the non-local energy is evaluated on SG-1",
"rather insensitive to the fineness of the grid", Q-Chem 6.2 manual, section 5.7.1 Non-Local
Correlation functionals; and the VV10 paper's own coarser grid, [VV10] Sec. V as recorded in the 5 Dec
spec section 7), QE should pass a coarser nonlocal grid with its own density pass. PureXC specifies
no two-grid form (Q-V8 stays out). The cost lever is the grid size N, section 3.

## 2. Algorithms

### VV10 (method 13)

Direct double sum over the grid, equations (V2)-(V10) of the 5 Dec spec. Per pair: one division
(p = 1/(g g' (g+g')), then 1/g = g'(g+g')p and 1/(g+g') = g g' p), about fifteen fused
multiply-adds, no branch, vectorized across j; outer loop over the requested points. U and W by the
first-order PureTaylor in (kappa_i, omega0_i) through the kernel (5 Dec plan D4: AD form unless
measured slower than the hand bracket and below a target; the hand form is then admitted with the
profile in the commit). No pair is skipped (rule N5/no screening, D2).

Standard practice, from documentation only: Q-Chem evaluates it as a double sum on a numerical
grid ("requires a double spatial integral... evaluated numerically on a quadrature grid"), by default
on SG-1, analytic gradients available; Psi4 has separate radial/spherical point counts for the
VV10 grid (`DFT_VV10_RADIAL_POINTS`, default 50 radial; the spherical default was not confirmed
from the page read, the 1.2.1 manual lists `DFT_VV10_SPHERICAL_POINTS`) and a density cutoff
keyword (`DFT_VV10_RHO_CUTOFF`; its value not read). **Not read**: whether any of them screens pairs
by distance. The VV10 paper states the double integral is done as a double sum over the grid.

### vdW-DF (methods 14, 15)

Kernel (from [D04] as recorded in `vdw-methods.md` section 2A and 5 Dec spec section 12):

    E_c^nl = (1/2) double integral n(r) phi(d, d') n(r'),  d = |r-r'| q0(r), d' = |r-r'| q0(r')
    phi(d,d') = (2/pi^2) integral_0^inf a^2 da integral_0^inf b^2 db W(a,b) T(nu(a),nu(b),nu'(a),nu'(b))
    q0 = -(4 pi/3) eps_xc^LDA(n) - (Z_ab/9) s^2 k_F,  s = |grad n|/(2 k_F n),  k_F^3 = 3 pi^2 n

with eps_c^LDA = PW92 ([T07] Eq. (1) cites PW92). The local part on main uses `lda_c_pw`
(printed constants); q0 uses the same object, so the semilocal and nonlocal parts of one functional
agree on one LDA correlation. This is a ruling of this design, recorded in `nlc/vdw_df.md` (D4
below lists the alternative as a non-decision).

**Kernel evaluation: three options.**

1. Direct, per pair: the 2-D integral per pair. Not viable (N^2 pairs, each a 2-D quadrature).
2. Two-variable table, interpolated per pair (recommended first). phi depends on (d, d') only,
   symmetric, smooth, finite at the origin, decaying as d^-6 ([D04] Eq. (17)). Tabulate phi and
   its two first partials on a 2-D grid in suitable variables (e.g. the sum and ratio of d, d' on
   transformed axes; the choice is measured in plan Task B2 by the interpolation error), evaluate
   by a C1 tensor-product (bicubic Hermite) interpolant, past the table's range by the asymptotic
   form of [D04] Eq. (17) with measured corrections. One lookup of 16 coefficients per pair. The
   potential uses the analytic derivative of the interpolant, so the identity "vrho and vsigma are
   the exact gradient of the discrete energy" holds exactly for the interpolated kernel. The table's
   error against the exact kernel is a separate, measured, one-time bound (target 1e-9 relative to the
   local scale of phi, so the 1e-6 per-entry rule of accuracy.md is not consumed by it).
3. Roman-Perez and Soler (PRL 103, 096102 (2009); **not read**; summary from Roman-Perez and Soler as
   described by the libvdwxc paper, arXiv:1703.06999, read via its HTML version: the continuous q0
   is replaced by a mesh of M values with helper splines p_alpha(q0) and the kernel by M x M radial
   functions phi_alpha_beta(R), with "M = 20 mesh points ... sufficient to achieve good precision";
   in reciprocal space the energy is O(N log N) by FFT). It is built for a periodic uniform grid.
   A molecular quadrature grid is neither uniform nor periodic, so the FFT form does not apply. The
   real-space form of the same factorization does: E = (1/2) sum_ab sum_ij theta_a(i) phi_ab(R_ij)
   theta_b(j), where a cubic helper spline has only four nonzero p_alpha at a point, so a pair costs
   16 radial lookups from tables of M(M+1)/2 functions of R. Its accuracy is bounded by M and the
   spline, not by a table spacing alone, and the plan must measure the M needed for 1e-6.
   Kept as the speed alternative if option 2 misses its gate (plan Task B7, conditional).

How molecular Gaussian-basis codes do it, from what could be read: Q-Chem lists vdW-DF-04, vdW-DF-10
(vdW-DF2), VV09, VV10 and rVV10 as self-consistent functionals with analytic gradients evaluated on
a quadrature grid as a double integral (Q-Chem 6.2 manual, same section). Vydrov and Van Voorhis's
self-consistent implementation of the vdW-DF family in an atom-centered code (J. Chem. Phys. 132,
164113 (2010)) and Sabatini et al. (arXiv:1705.07749, applying nonlocal functionals within
all-electron methods) are the papers to read for the kernel treatment; **neither was read** (the PDFs
could not be converted in this environment). Whether Q-Chem tabulates and interpolates phi, or uses
Roman-Perez and Soler's factorization on a molecular grid, is therefore **not verified**; this design
does not depend on it. No code of any program is consulted.

### How the kernel table is generated in pure Julia, and verified

- Generator: a Julia module under `PureXC/test/scans/` (same `@strict_policy`; passes
  StrictModeTest `test_signatures` before use) that evaluates [D04] Eqs. (14)-(16) by tensor
  Gauss-Legendre in a, b with the integrand split at the oscillation scale, W(a,b) by its
  small-argument series where the closed form cancels (series coefficients by PureTaylor or BigFloat
  expansion), and writes the table. Quadrature order and the a, b cut-off are chosen by
  convergence (N vs 2N) to 1e-13 relative. The integration cut-off and the cancellation threshold are
  to be measured; none is assumed here.
- Shipped as a committed data file read at precompile time into a typed constant (no runtime
  generation, so juliac/trim stay valid; no artifact, no `_jll`), with the generator and a test that
  regenerates a sample of nodes and compares bit-near (D5).
- Verified by: (1) quadrature self-convergence; (2) 256-bit BigFloat evaluation of phi at a few
  hundred (d, d') points, committed as reference rows; (3) exact symmetry phi(d,d') = phi(d',d) of
  the interpolant; (4) the large-d asymptote of [D04] Eq. (17), C = 12 (4 pi/9)^3, with the measured
  size of the corrections; (5) phi(0,0) finite; (6) the property that E_nl vanishes for a uniform
  gas (the kernel sum rule that [D04] constructs the kernel to satisfy) is **recalled, not
  verified**: Task B1 checks it numerically and uses it as a test only if it holds; (7) the
  interpolation error against (2) on a dense random sample, including near the table edges and the
  switch to the asymptote.

## 3. Cost at QE-sized grids (arithmetic, not measurement)

QE's default grid level 1 is (75 radial, 302 angular) per atom, no pruning (05-dft.md), 22 650
points per atom. N^2 pairs, one division and about twenty flops per VV10 pair. Pair time is
unmeasured; the estimates below use 1 ns per pair as a placeholder to show scale, not as a
prediction (a 128-bit-SIMD CPU may be 2-3x slower, an AVX-512 one several times faster; the plan's
bench measures it).

| molecule | grid | N | pairs | at 1 ns/pair |
|---|---|---|---|---|
| water | level 1, nonlocal on the same grid | 67 950 | 4.6e9 | 4.6 s per SCF iteration |
| water | (50, 194) per atom (SG-1-like size) | 29 100 | 8.5e8 | 0.85 s |
| 10 atoms | (50, 194) per atom | 97 000 | 9.4e9 | 9.4 s |
| 50 atoms | (50, 194) per atom | 485 000 | 2.4e11 | 235 s |

Memory is O(N) (about seven vectors of N). Order 1 costs roughly 1.5-2.5x order 0 (U and W, or the
derivative of phi). vdW-DF's pair cost is dominated by the table lookup (gathers, no vectorization of
the lookup unless the table layout allows it); expected several times the VV10 pair; **measured in
plan Task B4 Step 0b, not assumed**. The cost lever for large systems is a coarser nonlocal grid
chosen by QE and threads over `nlc_accumulate!` ranges. A distance or density screen is the other
lever and is not built by default (D2).

## 4. Pointwise ingredients and thresholds

VV10: (V3), (V4), rules N1-N6 of the 5 Dec spec, unchanged (n_thr from the host functional: 1e-13 for
`wb97m_v`, 1e-15 for `vv10()`). vdW-DF: n_thr is the density threshold of the semilocal part of the
functional (`pbe_vdw`: the thresholds of its `pbe_x` and `lda_c_pw`, the larger one); a point below it
contributes as neither r nor r'. q0 has no floor and no cap in the formula (`s` is not bounded); the
table range and the asymptotic tail handle large d; very large q0 (n small with gradient) is an
input-domain scan item of plan Task B5, with the measured limit stated as an error or handled by the
asymptote; no q0 saturation function is applied (the plane-wave codes' saturation at q0 ~ 5 a.u. is a
pseudopotential-density device, libvdwxc paper; **not applicable to all-electron densities, not
verified**).

## 5. References for accuracy (there is no Libxc evaluation of the nonlocal part)

Facts about Libxc: it does not evaluate VV10; it reports `nlc_b`, `nlc_C` and the `vv10` flag
(`nlc/vv10.md` section 9, through Libxc.jl's `Functional` properties). Its `gga_xc_vv10` (255) is the
semilocal rPW86 + PBE-correlation part of [VV10] Eq. (27) with b = 5.9, C = 0.0093. Libxc has no
combined vdW-DF functional (roadmap check of 16 Dec); it has the exchanges (`gga_x_optb88_vdw` 139,
`gga_x_optpbe_vdw` 141, ...). So the only Libxc comparisons are semilocal parts (already done for
method 13's `wb97m_v` and 14/15's local parts) and parameter parity (VV10 pairs and thresholds, in
`PureXC/test/libxc/`, local only, never on GitHub).

Independent references, in the order the plan uses them:

1. **BigFloat direct evaluation.** Equation (V10) (VV10) and the discrete vdW-DF energy with the
   exact kernel at 256 bits on small grids. VV10: closed form, direct. vdW-DF: the kernel values are
   BigFloat quadratures of [D04] (committed rows, section 2); the pair sum is then exact over those
   rows. Derivative oracle: PureTaylor first-order over BigFloat applied to the discrete energy
   (checked in plan Task A1/B3 that PureTaylor supports BigFloat; its own tests use BigFloat), on grids
   small enough that N forward passes fit the budget; a closed-form BigFloat gradient of the discrete
   energy is the second, independent derivative. (The 5 Dec plan used ForwardDiff as oracle; this
   design uses PureTaylor, per the standing AD rule; ForwardDiff stays only in tests that already use it.)
2. **Identities** with exact (`==`) or eps-counted checks: discrete gradient identity, polarized
   equalities, sub-threshold-point invariance, disjoint-range bit-identity, uniform-density limits
   (V5), R^-6 asymptote (V8), [D04] Eq. (17) asymptote.
3. **Published numbers, as consistency checks only.** [VV10] Sec. IV/V and [K10] Table I give binding
   energies for dimers (Ar2, S22) from full self-consistent calculations in specific codes and
   bases; PureXC cannot reproduce a binding energy (it has no SCF), and a plane-wave PAW value
   (the VASP-based [K10] numbers) differs from an all-electron Gaussian one by more than the 1e-6
   rule. These are used only at the QuantumEngine level (a dimer energy against the publications, at
   the 0.1 kcal/mol scale), not as PureXC gates. Published values were **not retrieved** for this
   document.
4. **Independent programs.**
   - NWChem 7.3.1: its DFT manual page (read for this document through its web version) lists a
     Libxc interface "new in NWChem 7.2.0" and an empirical DFT-D (`vdw 0..4`) section; it has no
     mention of VV10, vdW-DF or "nlc" in the text read. Libxc itself does not evaluate the nonlocal
     term. Conclusion, subject to checking NWChem's source and input-deck keywords: NWChem is not a
     reference for the nonlocal part. (The web page text read was all 137 000 characters; keywords
     in the source tree were not searched.)
   - Q-Chem (commercial) and ORCA (closed binary) implement VV10 and, for Q-Chem, vdW-DF; not
     buildable here; PySCF and Psi4 are Python-driven and excluded. ERKALE (open-source C++) is cited
     by Mardirossian and Head-Gordon as an NLC implementation, per a search snippet; its buildability
     without Python and Libxc and its VV10 details are **not verified** (Task E settles it; ERKALE is the VV10 timing reference of D1).
   - Quantum ESPRESSO's published kernel table generator and libvdwxc are plane-wave/real-space
     codes under GPL licenses; their sources are not opened by this design. QE-generated tables are a
     possible black-box cross-check of phi only if a binary exists locally (not checked).

Result: the gate for each nonlocal cell is (1) and (2). (3) and (4) are cross-checks that add
evidence and are optional; ERKALE is part of the speed gate (D1).

## 6. Speed

No Libxc or rustxc evaluation of the nonlocal part exists to time against.

- Libxc: provides only the two VV10 parameters per flagged functional (12 functionals); no routine
  for the double integral (`nlc/vv10.md` section 1, verified through Libxc.jl properties by that
  spec's author). No vdW-DF functional.
- rustxc (the oracle's Libxc port): by the user's rule only black-box use through Libxc's public
  C signatures is permitted. Whether it exports a nonlocal routine is **not checked**; the old plan
  probes the public C interface in its bench task (kept as a batched step; "not available" gates
  nothing).
- The program's own `vdw_kernel = vv10` is a placeholder (05-dft.md; `vdw.rs` "simplified": g =
  sqrt(3n/pi), no gradient term, kappa = b) and is not a reference.

Speed gate (D1, ruled by the user 16 Dec; replaces the earlier options of C/Rust reference loops and
a naive Julia loop):

- **Hardware-limit gate (both kernels).** For each nonlocal pair loop, count the arithmetic per
  pair by operation type (FMAs, other multiplies and adds, divisions, square roots, table gathers
  for vdW-DF) from the final code; compute the per-core limit on each machine (Apple M6; Zen 5 at the
  capped 2000 MHz) from documented instruction throughputs and latencies of that core (vendor
  optimization guides and published measurements; sources recorded with the numbers; a
  throughput not documented is measured with a microbenchmark and labeled measured); report the
  achieved share = (pairs per second measured) / (pairs per second at the limit). The required share is
  not set now: it is measured first, then the user sets it. Order 0 and 1, Float64 and Float32.
- **ERKALE comparison (VV10 only).** ERKALE (open-source C++ molecular code with VV10, GPL-2.0 per
  its repository page; build dependencies as listed there: libxc, libcint, HDF5, Armadillo,
  libwignernj, nlohmann/json, CMake) is built locally from source with `-O3 -march=native` and no
  fast-math, with no Python in its build, and timed black-box on the same molecule and the same
  grid as PureXC's VV10. PureXC VV10 must be faster. Local only, never on GitHub. Its license,
  dependency closure and the exact interface used to time only the nonlocal term are recorded in the
  plan's Task E. Whether ERKALE accepts a caller-supplied grid, or the grids must be matched by
  point count and radial/angular rule, is **not verified** and is the first thing Task E settles; if
  the nonlocal term cannot be timed in isolation, the comparison is the whole-run difference of two
  inputs (with and without the nonlocal term) and says so. vdW-DF has no such comparison.
- Reported as speed-up = ERKALE time / PureXC time (above 1 is faster), reference named.

## 6a. Nuclear-gradient terms: not built now, the pair pass is shaped for them (D3)

Deferred to the start of QuantumEngine step 06. Requirement now: no second O(N^2) pass and no API
break when added. How:

- VV10: the pair-kernel force term of (V9), g_grid with Q = -2 Phi [omega0/g + omega0'/g' +
  (omega0 + omega0')/(g + g')], uses quantities the pair loop already forms (Phi, 1/g, 1/g',
  1/(g+g') from the one division) and the displacement r_i - r_j, plus q_j. It is a three-vector
  accumulated per outer point in the same inner loop. The weight term of (V9) needs only A_i (already
  accumulated). So the future change adds one accumulator triple per outer point to the loop body.
- vdW-DF: the force on point i needs dphi/dd1 and dphi/dd2 at (d1, d2) = (R q_i, R q_j) with R^-1 (r_i -
  r_j); dphi/dd2 at (d1, d2) is dphi/dd1 at (d2, d1) by the kernel's symmetry, so the interpolant
  already provides it; again the same pair pass.
- Shape: (a) the pair hook (`_nlc_pair`) returns a NamedTuple whose fields are fixed by the kind of
  request (`Val(0)`, `Val(1)`, later `Val(:force)`), so the pass computes only what is requested;
  (b) the workspace already holds x, y, z and q; (c) outputs are a NamedTuple, so an optional field
  `force` (3 x N, force per grid point, summed per atom by the caller) is added without changing
  `e`, `vrho`, `vsigma`; (d) `k` stays a `Val`; `Val(:force)` is a new method, not a change of an
  existing one. Task 0 includes a placeholder test: the hook for `Val(:force)` throws "not implemented"
  for both kernels and the existing outputs are unchanged. The atom of each point and the caller's
  weight derivatives are the caller's inputs at that time, not a PureXC concern now.

## 7. Tests within budgets

- Each test file at most 5 minutes and 2 GB (measured by the batched run, `item_times.jl`); orders
  0 and 1 only (the repository ceiling is order 4; nothing asks for 2-4 of the nonlocal term).
- Heavy BigFloat work lives in committed scans (`test/scans/`), which write reference arrays
  (committed with their inputs); test files compare the Float64/Float32 results with those arrays
  (fast). Live BigFloat grids in test files: at most 300 points for the energy, at most 60 for the
  PureTaylor derivative oracle (N forward passes of an N^2 sum at 256 bits), sized so a file stays under
  the budget; peak resident size of each heavy file is measured and reported.
- Float64: every output entry within 1e-6 relative of its own exact value, with the bound kinds
  (a), (b), (c) of AGENTS.md and the cancellation rule of the 5 Dec spec section 9. Float32:
  eps-counted per entry with a stated cause; no bound is raised.
- Tests that compare a VV10 or vdW-DF energy against Libxc do not exist (no Libxc output); parameter
  parity rows live in `PureXC/test/libxc/` only (never GitHub).
- Indexing: `OffsetArray` and `view` inputs, outputs carry the point axis.
- StrictMode (:typestable, :noboxing) on every function; :noalloc on the `!` functions; zero
  `@strict_exempt`; new `@inbounds` only under the existing rule (measured end-to-end, locally
  provable, covered by a test run under `--check-bounds=yes`).
- Mutations only for new math: constants (K_kappa, 1/6, 4 pi/3, beta's exponent, Z_ab, the
  asymptote constant), the polarized factor 2, the diagonal term, the threshold comparison.
- Prototype/generator code outside `src/` is a module with the same `@strict_policy` and passes
  StrictModeTest `test_signatures` before any timing.

## 8. What "a method counts" means for 13-15

A method counts when (a) its semilocal part passes (done for `wb97m_v`, `pbe_vdw`, `b88_vdw`), (b) its
nonlocal part meets the accuracy gate of section 5 (BigFloat references, identities) in Float64 and
Float32, and (c) its nonlocal cells meet the speed gate of section 6 (hardware-limit share set by the user after measurement; VV10 also faster than ERKALE). Method 14 and 15
count together only if each passes with its own `nonlocal_term` (both use `vdw_df1()`; the
kernel is shared, the exchange differs and is already on main).

## 9. Batched execution

Per task: fast local checks only (filtered tests, StrictMode `test_signatures`, `quality_tests`
filtered, runic), in a warm session with `--check-bounds=yes` for tests; no timing, no Libxc runs, no
pushes. At the end, one batched pass:

1. Libxc parameter parity (VV10 pairs and thresholds for 531, 255, 469) on the Libxc host.
2. Code-shape and hash run: hashes of the 348 recorded semilocal cells must not change.
3. One timing run per machine for the nonlocal cells (VV10 and vdW-DF, orders 0 and 1, Float64 and
   Float32, two sizes) and hardware-limit shares, plus the local ERKALE comparison for VV10, interleaved, medians, clock capped; merge.
4. One full local test run of the new files with `--check-bounds=yes` and peak-RSS report; CI as
   the full-suite gate after the single push.
5. Docs: a `nlc` page, tables regenerated in the same push.

## 10. Risks, stated

- The vdW-DF 2-D table may need more nodes than assumed for 1e-9 near the d -> 0 corner or the
  d ~ 1 crossover; Task B2 measures it before the pair loop is written.
- vdW-DF's pair cost (gathers) may give a low hardware-limit share; the conditional Task B7 prototype is the
  response, plus a SIMD-friendly table layout. An unmet gate is a stop (standing rule: a slower cell is
  an implementation problem).
- A Float32 vdW-DF is only useful if the table in Float32 meets the eps-counted bound; otherwise the
  pair sum runs Float64 inside a Float32 call (the 5 Dec rule for derivative accumulation applies:
  measured, each output rounded once).
- PW92 constants for q0 (printed vs extra-digit): this design fixes `lda_c_pw` (same as the local
  part); a future paper reading that needs the other changes one constant, not the structure.
- This design's VV10 results hold only as far as the 5 Dec spec's equations, which were checked
  against arXiv:1009.1421v2; journal numbering was not compared.

## User decisions

D1, D3 were ruled and D2, D4-D7 accepted as recommended on 16 Dec; the one open item is the required hardware-limit share, set after measurement.

1. **D1 Speed gate** (RULED 16 Dec): hardware-limit share for both kernels (required share set by the user after it is measured), plus VV10 faster than a locally built ERKALE (section 6, Task E). Replaces the earlier S1-S4 options.
2. **D2 Screening.** Exact O(N^2) only (recommended: no tolerance parameter, the discrete-gradient
   identity stays exact, QE reduces cost with a coarser nonlocal grid and threads), or additionally an
   opt-in distance/density-screened variant (a cutoff radius with a stated error bound; more code,
   a second set of tests, and the identity then holds only for the screened energy). Recommend exact
   only now; revisit if a 50-atom case at the chosen grid exceeds a minute per iteration on the
   target hardware.
3. **D3 Nuclear gradients** (RULED 16 Dec): deferred to the start of QuantumEngine step 06; the pair pass and API are shaped so they add into the same pass (section 6a).
4. **D4 Variants.** (a) Built: VV10 at any (b, C) (so `gga_xc_vv10`'s b = 5.9, C = 0.0093 and
   LC-VV10's 6.3, 0.0089 are parameter choices), and vdW-DF1 (Z_ab = -0.8491). (b) Not built:
   vdW-DF2 (Z_ab = -1.887, recalled, to be verified if ever built), rVV10, spin-resolved vdW-DF,
   semilocal `gga_xc_vv10` (rPW86 + PBE correlation; belongs with B14). Recommend (a) only; the
   `Z_ab` field makes DF2's kernel one parameter later.
5. **D5 Kernel table as shipped data** (committed generated file, loaded at precompile, with the
   generator and a regenerate-and-compare test) versus generated at precompile time (nothing
   committed, a precompile cost of seconds and a build-time quadrature in the load path). Recommend
   committed data: load time, trim/juliac safety, reproducible bytes.
6. **D6 Third-party cross-checks** (accepted: no QE table binary; ERKALE enters through D1).
7. **D7 Spin treatment for vdW-DF** (total-density, zeta = 0 in q0, as [K11]) versus waiting for a
   spin-resolved implementation. Recommend total-density; it is the documented prior practice
   for atoms and is exact for closed shells.
