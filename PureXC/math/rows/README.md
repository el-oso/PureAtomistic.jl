# Reference rows from the Libxc 7.0.0 regression data

Numbers only: reference values stored with the Libxc 7.0.0 test suite, cut down to 8 closed-shell
and 8 open-shell points. Files:

- `points.toml`: the input points (tables `[closed]` and `[open]`).
- `<name>.toml`: reference values of the functional `<name>` (our name from `worklists/batch-*.toml`;
  `lda_x_erf`, `gga_x_optb88_vdw`, `gga_x_optpbe_vdw` under their public names) at those points.
- `missing.toml`: functionals without usable data, each with its reason, and a list of what the
  regression directories keep under `disabled` (those files are not used).

All numbers are quoted decimal strings with every digit the source gives (`-nan` appears as written in
the two `csk` kinetic files). Atomic units; energies per particle, not per volume.

## Source columns

Inputs: four systems, one point per row. Columns, in order: rho_a, rho_b, sigma_aa, sigma_ab,
sigma_bb, lapl_a, lapl_b, tau_a, tau_b. sigma are dot products of density gradients, lapl the
Laplacians of the spin densities, tau the spin kinetic-energy densities. The factor of tau includes
the one half: tau = 1/2 sum over occupied orbitals of |grad phi|^2. The hydrogen atom shows this:
for its single orbital tau_a = sigma_aa/(8 rho_a) in every row (ratio 1.00 for all five rows).

Reference files: first line is the functional number, the number of points and the order of
derivative (0 energy, 1 first derivatives, 2 second derivatives); second line the column names;
then one line per point. Order 0 column `zk` is the energy per particle (key `e` here). Order 1:
`vrho`, `vsigma`, `vlapl`, `vtau`, derivatives of the energy per volume (n e) with respect to rho, sigma,
lapl, tau; polarized files carry vrho(a), vrho(b), vsigma(aa), vsigma(ab), vsigma(bb), vlapl(a),
vlapl(b), vtau(a), vtau(b). Meta-GGA files hold the vlapl column even for functionals that do not use it
(zeros). Order 2 (key `v2rho2`, LDA only, polarized aa, ab, bb) exists only where listed in the files.

Closed-shell rows are the unpolarized files; the test suite builds their input from the spin input as
rho = rho_a + rho_b, sigma = sigma_aa + sigma_bb + 2 sigma_ab, lapl and tau as sums. Those sums are what
`[closed]` holds. Open-shell rows are the polarized files with the spin input unchanged.

## Layout

Lists are flat, the components of one point together, points in the order below.
Closed: 1 value per point for every key. Open: rho (a, b), sigma (aa, ab, bb), lapl (a, b), tau (a, b);
reference keys follow the same component order (vrho 2, vsigma 3, vlapl 2, vtau 2, v2rho2 3 per point).
`e` has 1 value per point in both tables.

## Points

Closed: data rows of the BrOH input (a closed-shell molecule, so rho_a = rho_b), points 1 to 8 are
rows 61, 44, 21, 52, 31, 83, 85, 73:

| point | row | what | rho | s (reduced gradient) | tau / (sigma/(8 rho)) |
|---|---|---|---|---|---|
| 1 | 61 | valence | 0.43 | 0.155 | 2.05 |
| 2 | 44 | valence | 0.50 | 0.29 | 3.6 |
| 3 | 21 | bond region | 1.0 | 0.71 | 5.75 |
| 4 | 52 | inner valence | 14 | 0.29 | 5.4 |
| 5 | 31 | high density | 280 | 0.45 | 1.01 |
| 6 | 83 | low density | 9.7e-4 | 3.7 | 1.2 |
| 7 | 85 | very large gradient, tail | 3.4e-6 | 23 | 1.4 |
| 8 | 73 | valence | 0.57 | 0.30 | 4.05 |

Open: data rows of the BrOH+ input (UHF cation), points 1 to 8 are rows 61, 21, 17, 31, 83, 85, 23,
73: valence, bond region, valence with rho_a/rho_b = 1.2, high density (rho about 140 per spin),
low density, large gradient (rho about 6e-7), strong polarization (rho_a/rho_b = 6.5, row 23, spin
polarization 0.73), valence. The hydrogen and lithium inputs are not used: with rho_b = 0 or nearly 0
the reference files for H and Li are disabled or absent for many functionals, so a common point set
cannot use them.

s above is |grad rho|/(2 (3 pi^2)^(1/3) rho^(4/3)).

## Hand check

Unpolarized exchange of the LDA, e = -(3/4)(3/pi)^(1/3) rho^(1/3), and of PBE, e_LDA (1 + kappa -
kappa/(1 + mu s^2/kappa)) with kappa = 0.804, mu = 0.2195149727645171, computed with awk from
`points.toml`, compared with the stored order-0 reference of the BrOH unpolarized files:

| closed point | rho | sigma | LDA exchange | PBE exchange |
|---|---|---|---|---|
| 1 | 0.42600538565 | 0.094330273871 | -0.55572093011689583 | -0.55862733963947553 |
| 4 | 13.984777200 | 3642.1282081 | -1.7793862952153687 | -1.8113881921106865 |

Both columns agree with the stored values in all printed digits.
