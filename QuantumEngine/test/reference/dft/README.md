# NWChem DFT reference

An independent reference for QuantumEngine's Kohn–Sham energies, computed by NWChem 7.3.1
(ECL-2.0) with its built-in functionals: water/6-31G, restricted, with LDA, PBE, BLYP, B3LYP,
PBE0, TPSS and the double hybrids B2PLYP and DSD-PBEP86, and the O2 triplet in 6-31G,
unrestricted, with PBE, B3LYP and TPSS (limits also for the other methods, see "References for the
pruned-grid comparison"), and benzene. NWChem is a comparison target outside QuantumEngine's dependencies; nothing of it
enters the repository but these scripts, inputs and outputs.

## Build

Source: the GitHub release asset
`nwchem-7.3.1-release.revision-23c3b41b-src.2025-11-06.tar.xz` (md5
`d4ee817c807153a911b7eecd6f1ae799`, matching the published `.md5` asset; sha256
`7bc6f9bae6e4bf45750968e97a3206b0b026eabd8aa7b5e54317a9a26afcbe60`, matching GitHub's digest).
The binary reports `nwchem branch = 7.3.0`, `nwchem revision = 23c3b41b`, `ga revision = 5.9.2`.

`build.sh` (with `NWCHEM_TOP` set to the unpacked tree) builds on Linux x86-64 with gfortran 15.2,
MPICH 4.2.1 and OpenBLAS 0.3.30 from the system package manager:

- no fast-math: `build.sh` removes `-ffast-math`, `-Ofast` and `-funsafe-math-optimizations` from
  every makefile (the release `src/config/makefile.h` adds `-ffast-math` to the default Fortran
  and C flags) and stops if a makefile still holds one or an object of the built libraries
  records one among its compiler flags; the other flags of the release makefiles are kept;
- `NWCHEM_MODULES="nwdft mp2_grad rimp2"`; no `python` module, no Libxc (`USE_LIBXC` and
  `BUILD_LIBXC` unset), no ScaLAPACK (`USE_SERIALEIGENSOLVERS=y`);
- `USE_MPI=y`, `ARMCI_NETWORK=MPI-PR`, `BLASOPT` and `LAPACK_LIB` `-lopenblas`, `BLAS_SIZE=4`,
  `USE_64TO32=y`.

No Python ran: every `python*` on `PATH` during the build is a stub that records its call and
fails, and no call was recorded. `outputs/ldd.txt` is `ldd` of the stock (`nofm`) and
of the patched (`nofm-wcut`) binary: the same libraries, and no `libxc` and no `libpython`
(`libopenblas`, `libmpichfort`, `libmpich`, `libgfortran`, `libm`, `libmvec`, `libc`, `libgcc_s`,
`libhwloc`, `libucp`, `libucs`, `libudev`, `libuct`, `libucm`, `libcap` and the dynamic loader).

`weight-cutoff.sh` copies the built tree, changes one parameter of
`src/nwdft/grid/grid_beckew.F`, `toll_scr=1d-14` to `toll_scr=0d0`, and rebuilds the copy with
`build.sh`. This is the **patched** build; the release build is **stock**.

## Why the converged limits use the patched build

`grid_beckew.F` drops every grid point whose Becke-partitioned weight is at most 1e-14
(`grid_compress`). A finer grid has smaller weights, so it drops more points, many near the
nuclei where the density is large, and the stock energy rises as the grid grows instead of
converging. LDA, stock against patched (`[weight_cutoff_test]`):

| grid (radial, Lebedev) | stock | patched |
|---|---|---|
| 150, 590 | −75.817930166949 | −75.817930170380 |
| 600, 590 | −75.817930143232 | −75.817930170388 |
| 150, 1454 | −75.817930135183 | −75.817930145777 |
| 150, 5810 | −75.817930095016 | −75.817930145791 |

Stock rises by 2.4e-8 Ha from 150 to 600 radial points and by 4.0e-8 Ha from Lebedev 1454 to
5810; patched changes by less than 1.5e-11 over the same steps. Along the stock sequence of
`run.sh` (`[stock_sequence]`) the energy rises by about 5e-7 Ha from (150, 590) to (800, 5810)
for every functional. The patched build removes only this cutoff; points of exactly zero weight
are still dropped.

## Inputs

`gen.sh` writes each input; every trimmed output starts with the echoed input deck.

- Geometry (`MOL`): water `examples/h2o_631g_sp.inp`, O2 `examples/o2_triplet.inp` (`odft`,
  `mult 3`), benzene `examples/benzene.xyz`, converted to bohr with
  QuantumEngine's `BOHR_TO_ANGSTROM = 0.529177210903`, `noautoz noautosym nocenter`.
- Basis: QuantumEngine's `data/basis_sets/6-31g.gbs`, written into the input, Cartesian.
- `direct`; `convergence energy 1e-11 density 1e-9`; `tolerances tight tol_rho 1e-20 accCoul 30
  accAOfunc 25 accXCfunc 40 accQrad 60` (NWChem aborts for `accAOfunc` above 25).
- `grid lebedev <radial> <angular index> becke mura`, `set dft:no_prune logical true`: Mura–Knowles
  radial grid, Becke partition, no angular pruning.
- `convergence energy 1e-11` is tighter than 1e-10; the energies are those of the tighter run.
- NWChem reads `tol_rho` as any floating-point value (`tol_inp.F` applies no lower bound), and
  1e-300 is accepted. `tolrho.sh` reruns the largest grid of each limit sequence (600 radial
  points, Lebedev 5810, patched build) at `tol_rho` 1e-300 for water `lda`, `pbe`, `blyp`, `b3lyp`,
  `pbe0`, `tpss`, `b2plyp` and the O2 triplet `pbe` and `b3lyp`
  (`outputs/*_r600_l29_tol1e-300.out`, `[tol_rho_check]` in `energies.toml`). The energies differ
  from the limits by at most 7.1e-11 Ha, so the limits are those recorded at `tol_rho` 1e-20.
- Double hybrids: `dftmp2 semidirect` in the `dft` block and an `mp2` block with `tight` and
  `freeze atomic` (one frozen orbital for water, as QuantumEngine's `frozen_core`). The MP2 is
  conventional, on the Kohn–Sham orbitals; DSD-PBEP86 adds `scs`, `fss 0.25`, `fos 0.53`
  (`mp2_energy.F`: the energy is the DFT energy plus the `mp2` factor of the `xc` line times
  `fss E_ss + fos E_os`).

## Functionals

Each line equals PureXC's definition term by term (read from NWChem's `xc_inp.F`, `xc_vwn_a.fh`,
`xc_pbe96.F`, `xc_xpbe96.F`, `xc_pw91lda.F`, `xc_vwn_1_rpa.F`, `xc_xtpss03.F`, `xc_ctpss03.F`,
`xc_cMpbe96.F`, `xc_perdew86.F`; the lines are in `methods.sh`):

| method | NWChem `xc` line | PureXC |
|---|---|---|
| `lda` | `slater vwn_5` | `lda_x` + `lda_c_vwn` |
| `pbe` | `xpbe96 cpbe96` | `pbe_x` + `pbe_c` |
| `blyp` | `becke88 lyp` | `b88_x` + `lyp_c` |
| `b3lyp` | `HFexch 0.20 slater 0.80 becke88 nonlocal 0.72 lyp 0.81 vwn_1_rpa 0.19` | `b3lyp()` |
| `pbe0` | `HFexch 0.25 xpbe96 0.75 cpbe96 1.0` | 0.75 `pbe_x` + `pbe_c`, `exx = 0.25` |
| `tpss` | `xtpss03 ctpss03` | `tpss()` |
| `b2plyp` | `HFexch 0.53 becke88 0.47 lyp 0.73 mp2 0.27` | `b2plyp()`: 0.47 `b88_x` + 0.73 `lyp_c`, `exx = 0.53`, PT2 (0.27, 0.27) |
| `dsd_pbep86` | `HFexch 0.70 xpbe96 0.30 perdew81 0.43 perdew86 0.43 mp2 1.0`, `scs fss 0.25 fos 0.53` | `dsd_pbep86()`: 0.30 `pbe_x` + 0.43 `p86_c`, `exx = 0.70`, PT2 (0.53, 0.25) |

- VWN: `vwn_5` uses the paramagnetic Ceperley–Alder fit (A = 0.0621814 Ry, b = 3.72744,
  c = 12.9352, x₀ = −0.10498); `vwn_1_rpa` the RPA fit (13.0720, 42.7198, −0.409286) with the
  f(ζ) interpolation and no spin stiffness, as `lda_c_vwn_rpa`. A restricted molecule uses only
  the paramagnetic fits.
- B3LYP: 0.08 `lda_x` + 0.72 full `b88_x` is 0.80 Slater plus 0.72 of the B88 gradient term
  (`becke88 nonlocal`).
- PBE: μ = 0.2195149727645171, κ = 0.804, β = 0.06672455060314922, γ = (1 − ln 2)/π²; the local
  correlation is PW92 with the PW_MOD values of A (0.0310907, 0.01554535, 0.0168869).
  `cpbe96` includes this local part: adding `pw91lda` changes nothing.
- TPSS: exchange κ = 0.804, μ = 0.21951, b = 0.40, c = 1.59096, e = 1.537; correlation
  d = 2.8, C(ζ, 0) = 0.53 + 0.87ζ² + 0.50ζ⁴ + 2.26ζ⁶, on PBE correlation with
  β = 0.06672455060314922 and γ = 0.031090690869654895, as `tpss_x` and `tpss_c`.
- B2PLYP: `becke88` without a qualifier is the full B88 exchange (Slater plus the gradient term),
  as `b88_x`; NWChem's own `b2plyp` keyword is this line (`xc_inp.F`).
- DSD-PBEP86: P86 correlation is `perdew86` (the gradient term: a = 0.001667, b = 0.002568,
  α = 0.023266, β = 7.389e-6, γ = 8.723, δ = 0.472, f̃ = 1.745 · 0.11) on `perdew81` (PZ81), as
  `p86_c` on `lda_c_pz`; both weights are 0.43.
- Not expressible: `mpw2plyp`. NWChem's `xmpw91` has b = 0.00426 and d = 3.72 as PureXC's
  `mpw91_x`, but its constant C is the decimal 1.6455 (`xc_xmpw91.F`) where `mpw91_x` uses
  25/(6π²)^(2/3) = 1.645530784602…, so no line equals `mpw2plyp()`; it has no NWChem reference.
- Checks at (150, 590), stock (`[keyword_check]`, `keyword.sh`): the explicit B3LYP and PBE0
  lines equal NWChem's `b3lyp` and `pbe0` keywords to every printed digit; `xpbe96 cpbe96`,
  `xpbe96 cpbe96 pw91lda` and `pbe96` agree within 1e-12 Ha.

## Results

Converged limits (patched, `[limit]`), the energy at (600, 5810); the spread is the largest minus
the smallest energy over (300, 2702), (600, 2702), (300, 5810) and (600, 5810):

| method | E (Ha) | spread |
|---|---|---|
| `lda` | −75.817930145789 | 5.0e-12 |
| `pbe` | −76.298105722971 | 1.2e-11 |
| `blyp` | −76.364700530545 | 8.0e-12 |
| `b3lyp` | −76.384950978063 | 5.0e-12 |
| `pbe0` | −76.301032421203 | 1.4e-11 |
| `tpss` | −76.388112791069 | 1.2e-10 |
| `b2plyp` | −76.250206028337 | 2.8e-11 |
| `dsd_pbep86` | −76.134188001779 | 3.9e-9 |
| `o2_pbe` | −150.128313754781 | 6.2e-10 |
| `o2_b3lyp` | −150.267545918285 | 8.3e-11 |
| `o2_tpss` | −150.293369422714 | 1.2e-9 |

For `lda` to `pbe0`, (150, 2702) and (300, 1454) are within 8e-11 of each limit. For the double
hybrids the energy is the Kohn–Sham part; at (600, 5810) B2PLYP's MP2 is −0.156091567119 and its
total −76.292350751459 (the MP2 changes by at most 1e-12 over the four grids), and DSD-PBEP86's
pair sums are −0.033618705744 (same spin) and −0.110497577134 (opposite spin), its SCS-MP2
−0.066968392317 and its total −76.201156394095. DSD-PBEP86 does not converge to 1e-9 Ha on these
grids: its energy moves by 3.3e-9 from (300, 2702) to (600, 2702) and by 9.6e-10 from (300, 5810)
to (600, 5810), and its total by 3.9e-9 over the four grids.

`[matched]`: stock, the grid closest to QuantumEngine's level 1 (75 radial points, Lebedev 302,
Becke). It cannot equal QuantumEngine's grid:

- Radial scale: NWChem's Mura–Knowles nodes are r = −α ln(1 − x³), x = i/(n + 1), as
  QuantumEngine's, but α is 3.3 R_BS with `dft:tol_reset false` (set here), or derived from a
  basis-set cutoff by default; no setting gives 5 R_BS. NWChem's Bragg–Slater radii are its own.
- Radial extent: NWChem drops radial points beyond its quadrature radius; for O the outermost
  of 75 points is dropped, so 74 remain.
- Becke partition: the cell function is set to exactly 0 or 1 when |μ| > 0.95 (`grid_beckew.F`,
  fixed in the source), and the size adjustment uses χ = R_A/R_B of NWChem's radii, clamped to
  |a| ≤ 0.5.
- Point screening: the stock build drops points of weight at most 1e-14.

So the comparison with QuantumEngine is made between converged grids on both sides; the matched
run shows only the size of the grid effect at level 1.

## NWChem's default grid

`default-grid.sh` runs PBE for water, O2 and benzene with no `grid` line (`medium`, pruned, the
`outputs/default_*` files). NWChem prints, per element:

| element | Bragg–Slater radius (Å) | radial points | radial cutoff (as printed) | angular points |
|---|---|---|---|---|
| H (water, benzene) | 0.35 | 45 | 6.0 (water), 12.0 (benzene) | 434 |
| O (water, O2) | 0.60 | 49 | 5.0 | 434 |
| C (benzene) | 0.70 | 49 | 10.0 | 434 |

Mura–Knowles radial, Lebedev angular, Erf1 partition (not Becke), pruning on; 139 (water), 98
(O2) and 564 (benzene) quadrature shells. The angular points are the largest rule; NWChem does not
print the pruned angular count of each shell nor the total points per atom, also not with
`print "quadrature"`, which adds only the radial nodes and the Lebedev rules. The total per atom
is the sum of the Lebedev rules of the per-shell record below (`outputs/default_atom_<element>_pbe.shells`):
10302 points for H (45 shells), 9662 for C (49) and 9362 for O (49). Energies: water
−76.298106401693, O2 −150.128314061379, benzene −231.891636889222.

## NWChem's pruned angular rules per shell

`atoms.sh` runs PBE for the single atoms H, C and O (`MOL=atom_h`, `atom_c`, `atom_o` of `gen.sh`; doublet
and triplets, unrestricted) on the default grid with `print debug griddebug quadrature`, which prints for each
radial shell `ictr, irsh, iang` (the atom, the shell and the index `iang` of its Lebedev rule in NWChem's list of
sizes, `xc_leb_nrd2acc`) and the radial nodes. The grid is built before the SCF starts and does not depend on
it: the open-shell atoms do not converge their SCF in 200 iterations, which the record does not use. The run needs
the MPICH launcher (`mpiexec.hydra`) that the binary was built with. `outputs/default_atom_<element>_pbe.out` holds the
echoed input and the grid summary, `.shells` the lines `irsh iang` and `.radial` the lines `irsh r` (bohr). NWChem's
`nq_ctr_tot` tally in the debug output adds the full rule for every shell and is not the pruned count. The scheme is
in `docs/src/dft.md`.

## References for the pruned-grid comparison

`energies.toml` also holds, for the comparison of the pruned atomic grids with NWChem (`docs/src/dft.md`):

- `[limit.o2_lda]`, `o2_blyp`, `o2_pbe0`, `o2_b2plyp`, `o2_dsd_pbep86`: the O2 limits (patched build, the six
  grids of `limit.sh`; the double hybrids use the unrestricted MP2 of `dftmp2 semidirect` with one frozen
  orbital per atom pair as for water).
- `[limit.benzene_<method>]` for the eight methods. LDA and PBE ran on the six grids of `limit.sh` (150 to 600
  radial points; Lebedev 1454 to 5810). BLYP, B3LYP, PBE0, TPSS, B2PLYP and DSD-PBEP86 ran on (150, 2702) and
  (300, 2702) only (`GRIDS="150:22 300:22"`), so their limit is the (300, 2702) energy and the spread is the
  difference of the two. For LDA and PBE the (300, 2702) energy differs from (600, 5810) by 2.5e-10 and 7.5e-10 Ha.
  As for water, DSD-PBEP86 does not converge to 1e-9 Ha on these grids (benzene: 2.7e-8 Ha between the two grids).
- `[matched_pruned.<key>]` (`pruned.sh`, stock build): 75 radial points, Lebedev 434, radial scale 3.3 R_BS
  (`dft:tol_reset false`), Becke partition, and NWChem's angular pruning left on (`dft:no_prune` unset). This is
  the closest NWChem run to QuantumEngine's `nwchem_default`; it differs from it by the radial scale and the
  Bragg–Slater radii as for `[matched]`. The eight methods for water, O2 and benzene.
- `MPIRUN=mpiexec.hydra` selects the MPICH launcher on a host whose `mpirun` is another MPI.

NWChem cannot run the SG-2-like and SG-3-like grids. The `GRID` directive of the NWChem manual (`doc/user/dft.tex`,
section "GRID --- Numerical Integration of the XC Potential") takes one radial and one angular size per atom
type; the angular pruning is a fixed schedule of five radius ranges in `grid_list.F` that the rtdb entry
`dft:no_prune` switches on or off as a whole, and no input sets an angular rule per radial shell or a
double-exponential radial rule. There is therefore no NWChem reference for those two grids.

`toml.sh` prints the `energies.toml` entries of finished runs in `work/`.

## Reproducing

From this directory on a Linux host with the build above:

    NWCHEM_TOP=<source tree> ./build.sh
    NWCHEM_TOP=<source tree> DIAG_TOP=<copy> ./weight-cutoff.sh
    NWCHEM=<source tree>/bin/LINUX64/nwchem ./run.sh
    NWCHEM=<source tree>/bin/LINUX64/nwchem ./keyword.sh
    NWCHEM=<copy>/bin/LINUX64/nwchem ./limit.sh
    NWCHEM=<source tree>/bin/LINUX64/nwchem ./run.sh tpss b2plyp dsd_pbep86
    MOL=o2 NWCHEM=<source tree>/bin/LINUX64/nwchem ./run.sh pbe b3lyp tpss
    NWCHEM=<copy>/bin/LINUX64/nwchem ./limit.sh tpss b2plyp dsd_pbep86
    MOL=o2 NWCHEM=<copy>/bin/LINUX64/nwchem ./limit.sh pbe b3lyp tpss
    NWCHEM=<copy>/bin/LINUX64/nwchem ./tolrho.sh lda pbe blyp b3lyp pbe0 tpss b2plyp
    MOL=o2 NWCHEM=<copy>/bin/LINUX64/nwchem ./tolrho.sh pbe b3lyp
    NWCHEM=<source tree>/bin/LINUX64/nwchem ./default-grid.sh
    NWCHEM=<source tree>/bin/LINUX64/nwchem ./atoms.sh
    for mol in water o2 benzene; do MOL=$mol NWCHEM=<source tree>/bin/LINUX64/nwchem ./pruned.sh lda pbe blyp b3lyp pbe0 tpss b2plyp dsd_pbep86; done
    MOL=o2 NWCHEM=<copy>/bin/LINUX64/nwchem ./limit.sh lda blyp pbe0 b2plyp dsd_pbep86
    MOL=benzene NWCHEM=<copy>/bin/LINUX64/nwchem ./limit.sh lda pbe
    MOL=benzene GRIDS="150:22 300:22" NWCHEM=<copy>/bin/LINUX64/nwchem ./limit.sh blyp b3lyp pbe0 tpss b2plyp dsd_pbep86
    ./trim.sh

`MOL=o2` before `run.sh` or `limit.sh` runs the O2 triplet, and the methods to run follow the
script (`./run.sh tpss b2plyp dsd_pbep86`, `MOL=o2 ./limit.sh pbe b3lyp tpss`); `NP` sets the MPI
process count (default 4; the runs of `tpss`, `b2plyp`, `dsd_pbep86`, `o2_pbe`, `o2_b3lyp`, `o2_tpss` and
`default-grid.sh` used 2). Outputs go to `work/` (ignored); `trim.sh` writes `outputs/`, leaving
out the job header.
