# vdw_df: vdW-DF1 nonlocal correlation (building block)

## 1. Identifier

- No Libxc identifier. Libxc has no vdW-DF kernel (its exchanges `gga_x_optb88_vdw` 139 and
  `gga_x_optpbe_vdw` 141 are semilocal). Parameter table against Libxc: none.
- Family: nonlocal correlation, a double integral over space. Spin: a functional of the total
  density, with q0 from the unpolarized LDA at n (zeta = 0), as [K11] evaluates it for atoms.

## 2. References

- [D04] Dion, Rydberg, Schroder, Langreth, Lundqvist, Phys. Rev. Lett. 92, 246401 (2004), read as the
  LaTeX source of arXiv:cond-mat/0402105: Eqs. (1), (11), (12), (14)-(17).
- [T07] Thonhauser et al., Phys. Rev. B 76, 125112 (2007), read as the LaTeX source of
  arXiv:cond-mat/0703442: Eq. (7) and the kernel appendix. Its W, T, nu and h agree with [D04].
- The erratum of [D04], Phys. Rev. Lett. 95, 109902 (2005): not read. Its abstract page reports a
  correction of Fig. 1 (the variables D and delta) and small corrections from an improved integration;
  no formula used here depends on Fig. 1.
- [K10] (arXiv:0910.0438), Roman-Perez and Soler 2009, Vydrov and Van Voorhis 2010: not read for
  this section.

## 3. Equations

E_c^nl = (1/2) int int n(r) phi(d, d') n(r') dr dr',  d = |r - r'| q0(r),  d' = |r - r'| q0(r')   [D04 (1), (14)]

phi(d, d') = (2/pi^2) int_0^inf a^2 da int_0^inf b^2 db W(a, b) T(nu(a), nu(b), nu'(a), nu'(b))   [D04 (14)]

W(a, b) = 2 [(3 - a^2) b cos b sin a + (3 - b^2) a cos a sin b + (a^2 + b^2 - 3) sin a sin b
          - 3 a b cos a cos b] / (a^3 b^3)

T(w, x, y, z) = (1/2) [1/(w + x) + 1/(y + z)] [1/((w + y)(x + z)) + 1/((w + z)(y + x))]

nu(y) = y^2 / (2 h(y/d)), nu'(y) = y^2 / (2 h(y/d')), h(t) = 1 - exp(-4 pi t^2 / 9)

q0 = -(4 pi/3) eps_xc^LDA(n) - (Z_ab/9) s^2 k_F = k_F - (4 pi/3) eps_c^LDA(n) - (Z_ab/9) s^2 k_F,
s = |grad n| / (2 k_F n), k_F^3 = 3 pi^2 n, Z_ab = -0.8491   [D04 (11), (12); T07 (7)]

Asymptote [D04 (17)]: phi -> -C / (d^2 d'^2 (d^2 + d'^2)), C = 12 (4 pi/9)^3.

## 4. Evaluation form used for references (derived here, verified numerically)

T has the frequency form T = (1/4 pi) int_{-inf}^{inf} du [K1 + K2], K1 = 1/((w+iu)(y-iu)(x-iu)(z+iu)),
K2 = 1/((w+iu)(y+iu)(x-iu)(z-iu)); checked against T to 1e-15 at two points. W separates:
a^2 b^2 W = 2 sum_k alpha_k(a) beta_k(b) (four terms), so phi reduces to four one-dimensional integrals
per u and one outer integral over u; see the header of `test/scans/vdw_kernel_reference.jl`.

## 5. Measured so far (192-bit BigFloat, `kernel_phi`)

- phi(1, 1) = 0.117473288971811..., phi(10, 10) = -1.63284e-5 (asymptote of (17): -1.633e-5).
- Two Gauss-Legendre configurations agree to 6e-43 at (1,1), 1.6e-43 at (0.01,0.02), 4e-40 at (30,25).
- Tanh-sinh (h = 0.1) agrees with Gauss-Legendre to 4.8e-29 at (0.01,0.02): short of the plan's 1e-30;
  not yet resolved.
- Float64 loses about 8 digits at d ~ 0.01 to cancellation between the four terms.

- Uniform-gas sum rule [D04] (the integral of 4 pi D^2 phi(D, D) over D vanishes), Float64 kernel, Gauss-Legendre
  on log-spaced panels over [0, 40] plus the integral of the asymptote -C/(2 D^6) beyond 40: the part below 40
  is 1.06896e-3 and the tail -1.06896e-3; the total is 2.0e-10 (40 panels, 16 nodes), 2.0e-10 (80 panels),
  -6.5e-11 (24 nodes), -7.1e-9 (coarser 33 panels, 12 nodes). The total is 2e-7 of either part, at the
  quadrature noise of the Float64 kernel.

## 6. Small arguments, table, q0

- phi diverges logarithmically as both arguments go to zero: phi(d, d) = -(2/pi) ln d + c + k d (k about 0.32)
  from d = 1e-3 to 1e-8 (128-bit; the slope reaches 2/pi), phi(d, 0) - phi(d, d) = 0.159 and phi(d, 0) is finite
  for d > 0. phi(0, 0) is infinite; the grid self-term is the cell average of section 8.
- Table (`src/nlc/vdw_kernel.jl`, `src/nlc/data/vdw_kernel_table.txt`, generator
  `test/scans/vdw_kernel_generator.jl`): Chebyshev series in three regions. Small, S = d + d' < 1:
  G(S, w) = phi + (2/pi) ln S, w = ((d - d')/S)^2, 10 x 16 coefficients, from 128-bit quadrature. Large, S >= 1
  and the smaller argument below 24: psi = phi R, R = d^2 (d^2 + d'^2)(1 + d'^2), 12 x 8 patches of 14 x 14 in
  x = ln d (0.5 to 200) and y = ln(1 + d'), Float64 quadrature. Asymptote [D04 (17)] where both arguments are
  at least 24 (relative error 7e-13 at (25, 25), 1e-9 at (20, 20)). Above d = 200, psi is continued by a cubic
  in 1/d^2 through the table at d = 200/1.5^k, k = 0..3.
- q0 (`src/nlc/vdw_q0.jl`): k_F - (4 pi/3) eps_c - (Z_ab/9) gamma/(4 k_F n^2), eps_c unpolarized `lda_c_pw`.
- Domain (`test/scans/vdw_q0_domain.jl`). q0 against the 256-bit value, over n = 1e-14 to 1e2 and reduced gradients s = 0 to 100: at most 3.2e-16 relative in Float64 and 1.4e-7 (1.2 eps) in Float32, finite throughout. On 600 points of the density 10 exp(-2 r) above the threshold (216690 ordered pairs) the largest argument is d = 1.1e5; the pairs fall 12 / 71492 / 52220 / 92966 into the small region, the patches, the continuation above d = 200 and the asymptote. The asymptote differs from the reference quadrature by 2e-12 relative at lo, hi in 24 to 100. In Float32 the kernel is finite and correct to d about 1e6 and underflows to zero above 1e7, where |phi| is below 1e-41.
- Cost (Float64, one core, median; `bench/nlc_speed.jl small 3 vdw_df1`, the `vdw_kernel` calls timed per region in a loop): small region 71 ns per call, patches 132 ns, the continuation above d = 200 544 ns (four patch evaluations), the asymptote 2.9 ns. The order-1 potential on the 5200-point benchmark grid takes 4.36 s, 161 ns per ordered pair, against 1.7 ns per unordered pair for VV10 on the same grid (22 ms); the other rows job was running on the machine during both, so the figures are indicative.

## 8. Self-term

The sum over grid points includes i = j, where R = 0 and phi diverges. The continuous integral is finite, so the
self-term is the average of phi over the sphere of volume w_i (radius a, (4/3) pi a^3 = w_i) around the point:
Phi_ii = (3/a^3) int_0^a r^2 phi(q r, q r) dr = 3 M(D)/D^3 with D = q a and M(D) = int_0^D d^2 phi(d, d) dd. With
g(d) = phi(d, d) + (2/pi) ln(2d), analytic in d, M(D)/D^3 = K(D) - (2/pi)(ln(2D)/3 - 1/9) where
K(D) = D^-3 int_0^D d^2 g(d) dd is smooth. For D above 24, the sum rule of section 5 gives M(D) = C/(6 D^3) from
the asymptote. The derivative of Phi_ii(q, q) with respect to q is (3/q)(phi(D, D) - Phi_ii), from dM/dD = D^2 phi(D, D); the partial with respect to the first slot of the symmetric kernel is half of it.

## 7. Reference rows job

The 300 reference points (`reference_points()` of `test/scans/vdw_kernel_reference.jl`: 24 log-spaced d
from 1e-3 to 40, all pairs d <= d') are computed by one `xcjob` run (id 20261216-231843-87875, 4 threads,
12 GB) writing `test/scans/data/vdw_kernel_rows_raw.txt`: two Gauss-Legendre configurations and tanh-sinh
(h = 0.05), 192 bits. Each line is `index d d' GL1 GL2 TS`. The plan's requirement is that every row's
tanh-sinh value agrees with Gauss-Legendre to 1e-30; if a row misses it, reduce h and rerun that row.
The raw file is untracked until the run finishes and the agreement is checked; then it is merged into
`data/vdw_kernel_rows.txt`.
