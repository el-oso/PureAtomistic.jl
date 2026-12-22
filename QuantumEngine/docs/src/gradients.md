# Nuclear gradients

`QuantumEngine.Gradients` holds the analytic gradients of an energy with respect to the nuclear
positions. Its `ArgumentError` and `DimensionMismatch` messages start with `gradients:`.

## Conventions

Gradients are in Ha/bohr, `∂E/∂R`, so a force is its negative. A
[`GradientResult`](@ref QuantumEngine.Gradients.GradientResult) holds the total and each of its
terms as `3 × natom` matrices: column `A` is atom `A` of the molecule. The kernels that add one
term into a gradient take an `natom × 3` matrix instead, the layout of the derivative kernels of
`Integrals`.

The nuclear-repulsion term covers the nuclei (atoms with `Z > 0`; a ghost has none) and their
interaction with the point charges of the molecule; the point charges stay fixed, so that term adds
to the atoms only. Each pair derivative is taken by forward-mode automatic differentiation
(PureTaylor) and added to one atom and subtracted from the other.

The energy-weighted density of the Pulay term is `W = Σ_i n_i ε_i C_i C_iᵀ` from the orbitals,
energies and occupations of a converged run, checked against the electron count of the run, so a
charged molecule and smeared occupations are weighted as the run occupied them.

The one-electron term contracts a density matrix `P` with the derivatives of `T + V` and the Pulay term
contracts `W` with the derivative of `S`, atom by atom, from the lower triangles of the symmetric
matrices (the off-diagonal terms doubled). The nuclear-attraction derivative includes the operator
term of every nucleus and point charge; the point charges themselves stay fixed.

```@docs
QuantumEngine.Gradients.GradientResult
QuantumEngine.Gradients.GRADIENT_COMPONENTS
QuantumEngine.Gradients.nuclear_repulsion_gradient!
QuantumEngine.Gradients.energy_weighted_density!
QuantumEngine.Gradients.OneElectronGradientWorkspace
QuantumEngine.Gradients.one_electron_gradient!
QuantumEngine.Gradients.pulay_gradient!
```

## The oracle's gradients

The oracle's analytic gradient at commit 8871d5f1, read from its source, with file and line for
each part (paths under `src/` of the oracle), and what QuantumEngine does with each: ports it,
deviates from it (the deviation is listed in [Parity with the oracle](parity.md) with the code
that makes it), or does not need it. The gradient is `+dE/dR` in Ha/bohr throughout.

### Assembly

| oracle | file and line | QuantumEngine |
|---|---|---|
| `compute_gradient_result` sums nuclear repulsion, one-electron (T + V), Pulay, XC, two-electron, PCM and SMD-CDS terms | `gradients/total.rs:13-96`, sum `:89-93` | ports the sum but for the SMD surface term; the components are kept apart (`GradientResult`) |
| a result with a β density is sent to `uhf::uhf_gradient` | `gradients/total.rs:39`, `:73-76` | ports: restricted and unrestricted share one assembly with `W^α + W^β` and both spin densities |
| the XC gradient is computed before the restricted/unrestricted branch, with the total density passed as the α density; for an unrestricted result it is discarded and `uhf_gradient` computes it again with `P_α = P − P_β` | `gradients/total.rs:30-34`, `gradients/uhf.rs:20`, `:40-44` | not needed: one XC gradient per call. The oracle's unrestricted DFT gradient time holds two XC gradients |
| `n_occ = Σ Z / 2` (integer division) for the restricted W, ignoring the charge | `gradients/total.rs:25-27` | deviates: W from the SCF result's occupations and orbital energies. The oracle's W is wrong for a closed-shell anion (Σ Z odd, one orbital short) and a dication (Σ Z even, one orbital too many); for a closed-shell monocation such as H3O⁺, Σ Z is odd and `(Σ Z) ÷ 2` equals the occupied count, so its gradient is not affected |
| exact-exchange fraction of the restricted path: `xc.exx()`, or 1 without a functional; the unrestricted path reads `options.exchange_fraction()` | `gradients/total.rs:28`, `gradients/uhf.rs:25` | ports: one fraction, read from the Fock builder. The two oracle reads agree for every CLI input, which sets `exact_exchange` from the functional (`scf/scf_cycle.rs:237-246`) |
| RI-J and RI-K each fall back silently to the 4-center gradient when the auxiliary basis does not build (RI-K: `(exx = x) − (exx = 0)`, two 4-center passes) | `gradients/total.rs:44-55`, `:58-67` | deviates: a missing auxiliary basis throws; exact K alone is one pass of `eri_gradient_contract!` with the J factor 0 |
| default auxiliary basis `def2-SVP-JKFIT` | `gradients/total.rs:44`, `:58` | deviates: `def2-universal-jkfit` |
| `uhf_gradient` runs the 4-center UHF two-electron gradient whatever the RI options | `gradients/uhf.rs:31` | deviates: every J/K path, restricted and unrestricted |
| no PT2 term for double hybrids or MP2 in `compute_gradient_result`; the optimizer alone adds `c_MP2 · compute_mp2_correlation_gradient` when its auxiliary basis builds | `gradients/total.rs:13-96`; `optimization/optimizer.rs:112-135` | deviates: a double hybrid throws `NotImplemented` until the double-hybrid gradient (step 10b); the MP2 gradient is in the total of `gradient_from_input` and of the optimizer, and the other jobs of an input file refuse MP2 (`docs/src/correlation.md`). The oracle's NEB, IRC, BOMD and numerical Hessian, which call `compute_gradient_result`, omit the term |
| D3 dispersion only inside the optimizer, with the functional fixed to `"pbe"` | `optimization/optimizer.rs:138-149` | deviates: the dispersion gradient is step 06b's, with the functional in use |
| no electric-field or Hubbard term | `gradients/total.rs:13-96` | deviates: a gradient of a run under `WithField` or `WithHubbard` throws `NotImplemented` naming step 21 |
| the optimizer removes the mean force (`Σ_A G_A / natom` from each atom) before it prints `|grad|` | `optimization/optimizer.rs:152-166`, `:172-175` | not needed in the gradient; the optimization comparison (step 07a) states it |

### Terms

| oracle | file and line | QuantumEngine |
|---|---|---|
| nuclear repulsion `−Σ_B Z_A Z_B (R_A − R_B)/R³`, point charges included, pairs with `R < 1e-12` skipped | `gradients/nuclear.rs:12-73` | ports (no point charges in step 06). `gradients/nuclear_repulsion.rs` is not compiled (not in `gradients/mod.rs`) |
| one-electron T + V over unique shell pairs with weight 2 off the diagonal, all atoms per pair, `rayon` fold and reduce | `gradients/one_electron.rs:11-71` | ports through step 03's kernels |
| restricted W `= 2 Σ_{i<n_occ} ε_i c_i c_iᵀ`, else `½ P F P`; the Pulay term is subtracted | `gradients/pulay.rs:17-32`, `:82` | ports, with W from the occupations |
| unrestricted W `= P_α F_α P_α + P_β F_β P_β`, atoms matched to shells by position equality | `gradients/pulay.rs:104-106`, `:123-125` | deviates: `W^σ = Σ_i n_i^σ ε_i^σ c_i c_iᵀ` (equal at convergence); atoms matched by index |
| 4-center derivative loop: unique quartets, Schwarz bounds rebuilt per call with threshold 1e-11, 8-fold weights, every atom differentiated per quartet | `gradients/two_electron.rs:28-29`, `:46-57`, `:80-99` | deviates: step 03's `eri_gradient_contract!` (four centers, the fourth by translational invariance) |
| restricted 2-e weight `½ w (P_ij P_kl D − ¼ a_x (P_ik P_jl + P_il P_jk) D)` | `gradients/two_electron.rs:99` | ports |
| unrestricted 2-e weight with `P = P_α + P_β` in J and `½ a_x` on each spin's K | `gradients/two_electron.rs:191-198` | ports |
| `grad_ri_j`: fit `d = V⁺ r` (eigenvalues of the metric above 1e-10 kept), 3-center term `Σ d_P P_μν ∇(μν|P)`, 2-center term `−½ Σ d_P d_Q ∇(P|Q)` | `gradients/ri.rs:11-112`, `:166-175` | ports, with the pseudo-inverse metric of `RIContext` |
| `grad_ri_k`: the exact derivative of the closed-shell `E_K = −Σ_ij r_ijᵀ V⁻¹ r_ij` over the doubly occupied orbitals: 2-center weight `+1.0` on `G = d dᵀ`, 3-center weight `−2.0` on `P' = C d_Q Cᵀ`; metric eigenvalues above 1e-12 kept; `n_occ` = the count of positive occupations | `gradients/ri.rs:179-334`, `:199`, `:257`, `:307`; `gradients/total.rs:60-62` | ports; added as `a_x · g_K`, as the oracle adds `ex_frac · gk` (`gradients/total.rs:62`). Compared with the oracle directly, with no factor |

### Exchange-correlation term

`grad_xc_rks` (`gradients/dft_xc.rs`) and `grad_xc_udft` (`gradients/dft_xc_spin.rs`):

| oracle | file and line | QuantumEngine |
|---|---|---|
| the grid is rebuilt from `grid_level` inside the call (`get_grid_params`, `DftGrid::new`) | `dft_xc.rs:52-53`, `dft_xc_spin.rs:50-51` | deviates: the SCF's own `MolecularGrid` is reused |
| restricted: shells within 20 bohr of the point are evaluated | `dft_xc.rs:76-79` | not needed: the batch screening of the SCF grid |
| unrestricted: no distance cut; each AO with `|φ| > 1e-15` at the point is kept | `dft_xc_spin.rs:78-89` | not needed: the batch screening of the SCF grid |
| density pairs with `|P_μν| < 1e-22` (restricted) or `|P^α_μν| + |P^β_μν| < 1e-18` (unrestricted) skipped | `dft_xc.rs:108`, `dft_xc_spin.rs:101` | not needed |
| points with `ρ < 1e-15` skipped | `dft_xc.rs:125`, `dft_xc_spin.rs:122` | ports PureXC's low-density rule of the SCF path |
| scalar Libxc call per point; `½ τ` passed to the meta-GGA | `dft_xc.rs:145-149`, `dft_xc_spin.rs:158-162` | deviates: batched PureXC on the SCF batches, in PureXC's τ convention |
| exchange scaled by `exchange_scale()`, correlation by `1 − c_MP2` for double hybrids | `dft_xc.rs:151-169`, `dft_xc_spin.rs:150-171` | ports through the `XCSpec` weights |
| Becke weight term for `w_host > 1e-12`: `Σ_{a ≠ host} (w/w_host) ∂w_host/∂R_a ρ ε`, added to atom `a` and subtracted from the host | `dft_xc.rs:171-185`, `dft_xc_spin.rs:173-187` | ports, one point at a time, without the 4-D weight-gradient array |
| basis term with AO Hessians, each contribution added to the AO's atom and subtracted from the host when they differ | `dft_xc.rs:187-230`, `dft_xc_spin.rs:189-241` | ports: every point moves with its host atom, so `Σ_A G_A = 0` term by term |
| `rayon` fold and reduce, summation order not fixed | `dft_xc.rs:68`, `:233-244` | deviates: per-worker accumulators reduced in worker order, so the result is the same on every run at a fixed worker count |

From 4a78a1d to 8871d5f1, `dft_xc.rs` and `dft_xc_spin.rs` change in 11 lines each: the
exchange scale moves to `XcMethod::exchange_scale()` (which leaves Libxc hybrid exchange
functionals with `id_x ≥ 400` unscaled) and the correlation gains the `1 − c_MP2` factor of
double hybrids. `ri.rs` takes the metric's eigenvectors from faer, and `mp2.rs` solves its
Z-vector system with faer (2 lines). `total.rs`, `pulay.rs`, `two_electron.rs`, `uhf.rs` and
`nuclear.rs` are unchanged.

### Not ported

| oracle | file and line | why |
|---|---|---|
| MP2 relaxed-density gradient, with a finite-difference fallback (steps of 1e-4 bohr) when the analytic one fails | `gradients/mp2.rs:41`, `:323`, `:523-536`, `:540-549` | deviates: the relaxed density of the fitted, frozen-core energy, from its own equations; the oracle's analytic gradient is a defect ([Parity with the oracle](parity.md)). No finite-difference fallback. The double-hybrid gradient is not built |
| TDDFT excited-state "gradient": a difference-density scheme without the Z-vector, called only from the oracle's tests | `gradients/tddft.rs:19`, `tests/tddft_gradient_tests.rs:8` | step 21 |
| `rhf_gradient`, a second assembly with grid level 1 and the `½ P F P` W, not called by `compute_gradient_result` | `gradients/rhf.rs:16-60` | not needed |

The CLI prints no gradient vector; `optimize` prints the norm of the mean-force-free gradient per
step (`io/writer.rs:56`).

## Precision

Float32 RI-K gradients are good to about 2e-3 Ha/bohr (measured 1.75e-3 on water) on the
well-conditioned fitting set; the Float32 metric of `def2-universal-jkfit` (condition number 4.6e11) is
rejected with an `ArgumentError`, so no Float32 gradient exists for that set. The Float32 exact
(four-center) gradient agrees with Float64 to about 1e-6.

## The Hartree–Fock gradient

[`gradient!`](@ref QuantumEngine.Gradients.gradient!) fills a `GradientResult` for a converged
`SCFResult` on a [`GradientWorkspace`](@ref QuantumEngine.Gradients.GradientWorkspace) built from the
molecule, the basis set and the Fock builder of the run (`HFBuilder` for the exact paths, `RIBuilder`
for `RIJ`, `RIJK` and `RIK`); `gradient` builds and closes the workspace for one call. The terms are

- the nuclear repulsion;
- the one-electron term with the total density `P = Σ_σ P_σ`;
- the Pulay term with `W = Σ_σ Σ_i n_i ε_i C_i C_iᵀ` from the stored orbital energies and occupations
  of each spin channel, so a run with a level shift or smearing is differentiated with the energies it
  stored (the occupied orbitals are the ones with a nonzero occupation, not the first `n/2`);
- the two-electron term of the J/K path of the builder, with the exchange fraction of the builder;
- in a solvent, the solvation term at the density of the run (see [Solvation](solvation.md)).

The `xc` and `xc_weight` components are zero for a Hartree–Fock builder. The occupations of each channel
must sum to its electron count (the total for a restricted result), or an `ArgumentError` is thrown. A
builder of any other type (a field, a Hubbard U, an ECP) throws an `ArgumentError` rather than return the
gradient of a different energy. The workspace holds one `natom × 3` buffer, three `nao × nao` matrices
and an `nao × 2nao` scratch next to those of its one- and two-electron parts; `gradient!` does not
allocate. The terms that take workers are named below.

The central differences of the tests (water on every J/K path, the OH radical, H3O⁺, a smeared run)
move the geometry and re-converge the SCF to `energy_tol = 1e-12`.

## The Kohn–Sham gradient

For the `KSBuilder` of a `KohnSham` run the workspace adds an
[`XCGradientWorkspace`](@ref QuantumEngine.DFT.XCGradientWorkspace) on the builder's own grid and
functional, so the gradient differentiates the energy the SCF minimized, grid included. The terms of the
Hartree–Fock gradient stay, with the two-electron term scaled by the functional's exact-exchange fraction
(`exact_exchange(builder)`, no K for a pure functional), and two terms join:

- `xc`: the basis-function and density term of `E_xc = Σ_p w_p e(ρ_p, σ_p)` at fixed grid weights, with the
  spin densities of the result (`xc_gradient!` with one density for a restricted result, two for an
  unrestricted one);
- `xc_weight`: the derivative of the Becke weights, the grid following the nuclei.

A meta-GGA functional (TPSS) adds its τ term to `xc`. Water TPSS/6-31G* agrees with central differences
of the SCF energy; against the oracle's capture it differs by 4.4e-4 Ha/bohr (PBE: 4.0e-5), see
`test/gradients_mgga_tests.jl`.

`total` is the sum of the eight components (`correlation` is filled by `Correlation.mp2_gradient!` and zero otherwise). A Kohn–Sham builder with no functional (`KohnSham` of the `:rhf`
spec) has no XC term and its gradient equals the Hartree–Fock gradient of the same result (`==`). With
a functional, the `nworkers` threads are shared between the worker pool of the exchange-correlation term (`cld(nworkers + 1, 2)`
workers) and that of one other term (the rest), so that the two pools together hold `nworkers - 1` threads; without one the other
term has them all. That term is the solvation term in a solvent, else the exact four-center contraction when the J/K path has one,
else the three-center derivative of the density fit (at most 24 workers). The terms run one after the other.
Results are equal across runs at a fixed `nworkers`; two worker counts differ by rounding (9.1e-14
Ha/bohr between one and two workers on water PBE).

The finite-difference tests (water/6-31G* with PBE, PBE0, B3LYP and RI-J PBE; the O2 triplet/6-31G with PBE,
B3LYP and RI-J PBE; all at grid level 1) project the gradient on one fixed direction with every component
nonzero and compare it with the 5-point difference of the SCF energy along it, re-converging the SCF and
rebuilding the grid at every displaced geometry; the analytic gradient agrees with the difference to 2.6e-10
Ha/bohr or better, inside the noise of the stencil in each case. A Lebedev grid is not rotationally
invariant, so a Kohn–Sham energy changes under a rigid rotation and its torque `Σ_A R_A × G_A` is not
exactly zero; the test compares the torque with the central difference of the energy under a rotation of
1e-4 rad. On water at grid level 1 both are below the noise of the energy (torque 2e-15, central
differences 4e-10 within their noise).

The gradient agrees with the oracle's captured gradients (grid level 1, 6-31G) to 6.1e-5 Ha/bohr at most
(`parity.md`); the first-step gradient norm of the oracle's PBE/6-31G water optimization, 4.746e-2, agrees
with ours at the same geometry (4.751e-2) to the 1e-4 of the spec. Float32 agrees with Float64 to 1.6e-4
(water PBE0, grid level 1).

## The evaluator and force output

An [`Evaluator`](@ref QuantumEngine.Gradients.Evaluator) of a `HartreeFock` or `KohnSham` method returns
`(E, G)` for a molecule: one SCF and one gradient per call, the SCF started from the converged density of the
previous call while the element symbols, charge and multiplicity are unchanged. The integral engines and
Fock builders hold the shell centers of their basis set, so the workspaces of the SCF and of the gradient are
rebuilt on every call; only the starting density (per spin channel the density and the orbitals, `2 nao²`
numbers, and `nao` occupations: 167 kB at benzene/6-31G* with `nao = 102`, 16 MB at `nao = 1000`) carries over. A density-fitted path states whether its three-center tensor was held
in core or computed in blocks (`ev.path`), within the `memory_limit_bytes` of the evaluator.

A gradient carries the convergence error of its density. For D6h benzene (RHF/STO-3G, C–C 1.5 Å, C–H 1.2 Å)
the in-plane components that the symmetry forbids are 6.1e-9 Ha/bohr at a commutator threshold of 1e-6 and
3.2e-12 with all three thresholds 100 times smaller; those out of the plane are at rounding in both.

[`gradient_from_input`](@ref QuantumEngine.Gradients.gradient_from_input) runs the SCF of an input file
through `scf_from_input` and writes one extended XYZ frame with the energy (eV, comment line) and
the forces `−G` (eV/Å, a `forces` column), positions in Å: the units of `PureAtomistic`'s `read_extxyz` and
of the `PureMLIP` models. The method is Hartree–Fock, MP2, or a restricted or unrestricted Kohn–Sham functional
(LDA, GGA, hybrid, meta-GGA), built as the SCF builds it; MP2 in a solvent, another correlated method, a double hybrid, an electric field,
a Hubbard U, a restricted open-shell reference and a dispersion correction throw `NotImplemented` before the
SCF runs.

```@docs
QuantumEngine.Gradients.Evaluator
QuantumEngine.Gradients.gradient_from_input
```

## Finite-difference checks

The tests compare each analytic two-electron gradient with 7-point central differences (step
`u = 4e-3` bohr) of the energy the SCF's own builder evaluates at fixed orbitals, and of the full SCF
energy. The truncation error of the 7-point difference is estimated by its difference from the 5-point
difference at the same step. The rounding noise of the energy enters the slope as the largest of the
residual of a degree-5 polynomial fitted to the seven energies of each coordinate, the scatter `σ` of the
energy about a line over points 1e-7 bohr apart (4e-12 to 8e-12 Ha for water RIJK and RIK), and the
energy difference of two converged SCF runs from different starting guesses. The orbitals of the
fixed-orbital items are fixed, so no SCF convergence enters their energy differences.

The RI paths differentiate `V⁺` and `V^{-1}` as inverses of the metric, so the gradient has no term
for the projector onto the eigenvectors the cutoffs keep. With `def2-universal-jkfit` (condition
number 4.6e11) and only the absolute cutoffs, nothing is discarded and the RIJK and RIK gradients
differ from the finite differences by up to 1.1e-7 Ha/bohr on water (7-point stencil). The default
`relative_cutoff` (`RI_RELATIVE_CUTOFF = 1e-10`, on `V^{-1/2}` and `V^{-1}` only) discards the two
smallest eigenvalues and brings the difference to at most 4.3e-9 Ha/bohr (water, RIJK and RIK, 7-point
central differences at fixed orbitals; 1.1e-7 at `1e-12`, 5.5e-8 at `1e-11`); the item
"two-electron gradient: default cut" asserts the bound, so a cut for which the omitted term matters
fails it. RIJ does not depend on the
relative cutoff (it never reads `V^{-1/2}`) and agrees to 3e-11 Ha/bohr on water. The energy effect of the cut is in the
[Integrals](integrals.md) page.

## Oracle timing measurements

The `gradients` groups of the speed gate (`bench/oracle_gate.jl`) are timed on the oracle alone, on
the Linux timing host at a locked 2000 MHz clock (checked before and after each job).

- Julia runtime baseline: `using QuantumEngine` at `-t 4,0 --gcthreads=1,0` takes 0.92 s wall and
  332 MiB peak resident memory (`Sys.maxrss()`); the whole-run rows' memory is read against it.
- Benzene/6-31G `g_total` (RHF, direct 4-center, `scf_convergence` 1e-10), one call, release build:
  659.2 s at 1 thread and 206.0 s at 4 threads. It has no gate row: a gate row's oracle call is at most
  60 s.
- The release build's 4-thread cells that scale badly: benzene `g_xc_rks` takes 85.7 s at 4 threads
  against 88.2 s at 1 thread, and 21.6 s in the native build. The slow cells reproduce in a separate
  job (85.7 s, with 5 min 33 s of user time against 1 min 24 s for the native build), so it is not
  contention from another job; the pool holds 4 threads (`rayon_threads` 4) and all four are busy,
  and pinning the threads to other cores (water `g_total`), or changing glibc's tcache and arena settings, leaves the
  time unchanged. The 4-thread release build does about four times the CPU work of the native build
  on the same call; where that work goes is not identified. The gate takes the build with the lower
  median per cell, so the native build's value stands for these cells.

## Speed gate

QuantumEngine against the oracle's cached times on the Linux timing host (`bench/oracle_gate.jl measure`,
raw samples in `bench/results/oracle_gate_gradients_2026-12-21.json`, those of the `g_total` rows in
`bench/results/oracle_gate_g_total_threaded_2026-12-22.json`). Each run held the clock at 2000 MHz,
verified under load on core 3 before and after it (1970 to 1980 MHz achieved), and ran pinned to CPUs 1–7 and
9–15: CPUs 0 and 8 do not hold the 2 GHz cap. The QuantumEngine arm runs in a warm process per thread count,
3 rounds of 10 calls (one call for a kernel whose first and second calls both take over 2 s); a time is the median of the
per-call times, and the oracle's is the faster of its release and native builds. Speed-up is the oracle's
time divided by QuantumEngine's: above 1 means QuantumEngine is faster. "Timed at" is the QuantumEngine
commit of the measurement; the code each kernel runs is unchanged from that commit to the commit that adds
this table (`g_xc_rks` and `g_xc_uks` run `xc_gradient!` of the DFT module; `g_nuc` runs the `Gradients`
module), except that the density-fitted `g_total` rows were timed with a loop of the three-center derivative that read the fit weight once per chunk;
one pass replaces it, which is faster on benzene. The `g_xc_rks` cells run at the
orbitals file both arms share; grid level 1 is 67516 points on water and 260398 on benzene, level 3 134130
and 517090.

| Case | Kernel | Method | RI | Grid level | Threads | QuantumEngine | Oracle | Speed-up | Timed at |
|:-----|:-------|:-------|:---|:-----------|--------:|--------------:|-------:|---------:|:---------|
| water | `g_xc_rks` | PBE | — | 1 | 1 | 79.3 ms | 1.55 s | 19.53 | e3e485f1 |
| water | `g_xc_rks` | PBE | — | 1 | 4 | 19.8 ms | 397 ms | 20.1 | e3e485f1 |
| water | `g_xc_rks` | PBE | — | 3 | 1 | 157.1 ms | 3.11 s | 19.77 | e3e485f1 |
| water | `g_xc_rks` | PBE | — | 3 | 4 | 40.1 ms | 793.6 ms | 19.77 | e3e485f1 |
| benzene | `g_xc_rks` | PBE | — | 1 | 1 | 1.88 s | 84.2 s | 44.72 | e3e485f1 |
| benzene | `g_xc_rks` | PBE | — | 1 | 4 | 619.6 ms | 21.58 s | 34.83 | e3e485f1 |
| benzene | `g_xc_rks` | PBE | — | 3 | 1 | 3.67 s | 167.41 s | 45.58 | e3e485f1 |
| benzene | `g_xc_rks` | PBE | — | 3 | 4 | 1.09 s | 42.12 s | 38.78 | e3e485f1 |
| water | `g_xc_rks` | B3LYP | — | 1 | 1 | 80.9 ms | 1.56 s | 19.27 | e3e485f1 |
| water | `g_xc_rks` | B3LYP | — | 1 | 4 | 20.9 ms | 400.5 ms | 19.18 | e3e485f1 |
| water | `g_xc_rks` | B3LYP | — | 3 | 1 | 160.2 ms | 3.12 s | 19.48 | e3e485f1 |
| water | `g_xc_rks` | B3LYP | — | 3 | 4 | 41.8 ms | 780.8 ms | 18.66 | e3e485f1 |
| benzene | `g_xc_rks` | B3LYP | — | 1 | 1 | 1.87 s | 84.48 s | 45.28 | 34647422 |
| benzene | `g_xc_rks` | B3LYP | — | 1 | 4 | 606.1 ms | 21.58 s | 35.61 | 34647422 |
| benzene | `g_xc_rks` | B3LYP | — | 3 | 1 | 3.57 s | 167.58 s | 46.97 | 34647422 |
| benzene | `g_xc_rks` | B3LYP | — | 3 | 4 | 1.02 s | 42.88 s | 42.23 | 34647422 |
| water | `g_xc_rks` | TPSS | — | 1 | 1 | 97.5 ms | 1.58 s | 16.16 | ef713e5d |
| water | `g_xc_rks` | TPSS | — | 1 | 4 | 25.2 ms | 398.9 ms | 15.8 | ef713e5d |
| o2 | `g_xc_uks` | UKS PBE | — | 1 | 1 | 102.5 ms | 1.39 s | 13.53 | ef713e5d |
| o2 | `g_xc_uks` | UKS PBE | — | 1 | 4 | 26.5 ms | 348 ms | 13.12 | ef713e5d |
| o2 | `g_xc_uks` | UKS PBE | — | 3 | 1 | 199.8 ms | 2.75 s | 13.76 | ef713e5d |
| o2 | `g_xc_uks` | UKS PBE | — | 3 | 4 | 51.3 ms | 691.5 ms | 13.47 | ef713e5d |
| o2 | `g_xc_uks` | UKS B3LYP | — | 1 | 1 | 105.3 ms | 1.42 s | 13.44 | ef713e5d |
| o2 | `g_xc_uks` | UKS B3LYP | — | 1 | 4 | 27.4 ms | 356.1 ms | 13.01 | ef713e5d |
| o2 | `g_xc_uks` | UKS B3LYP | — | 3 | 1 | 206.8 ms | 2.81 s | 13.59 | ef713e5d |
| o2 | `g_xc_uks` | UKS B3LYP | — | 3 | 4 | 53.1 ms | 707.7 ms | 13.34 | ef713e5d |
| water | `g_nuc` | — | — | — | 1 | 80 ns | 110 ns | 1.38 | 92afbe06 |
| benzene | `g_nuc` | — | — | — | 1 | 586 ns | 801 ns | 1.37 | 92afbe06 |
| water | `g_total` | RHF | — | — | 1 | 17.3 ms | 1.55 s | 89.4 | 8cf8fba2 |
| water | `g_total` | RHF | — | — | 4 | 5.34 ms | 411.3 ms | 77.1 | 8cf8fba2 |
| water | `g_total` | RHF | RI-J + RI-K | — | 1 | 10.7 ms | 4.64 s | 434 | 8cf8fba2 |
| water | `g_total` | RHF | RI-J + RI-K | — | 4 | 4.73 ms | 1.46 s | 309 | 8cf8fba2 |
| o2 | `g_total` | UHF | — | — | 1 | 53.5 ms | 6.74 s | 126 | 8cf8fba2 |
| o2 | `g_total` | UHF | — | — | 4 | 15.1 ms | 2.06 s | 137 | 8cf8fba2 |
| water | `g_total` | PBE | — | 1 | 1 | 95.5 ms | 3.08 s | 32.2 | 8cf8fba2 |
| water | `g_total` | PBE | — | 1 | 4 | 35.5 ms | 799.6 ms | 22.5 | 8cf8fba2 |
| water | `g_total` | PBE | RI-J | 1 | 1 | 88 ms | 3.89 s | 44.3 | 8cf8fba2 |
| water | `g_total` | PBE | RI-J | 1 | 4 | 32.8 ms | 1.12 s | 34.1 | 8cf8fba2 |
| o2 | `g_total` | UKS PBE | — | 1 | 1 | 155 ms | 9.58 s | 61.9 | 8cf8fba2 |
| o2 | `g_total` | UKS PBE | — | 1 | 4 | 61.9 ms | 2.62 s | 42.3 | 8cf8fba2 |
| water | `g_total` | PBE0 | — | 1 | 1 | 95.8 ms | 3.09 s | 32.2 | 8cf8fba2 |
| water | `g_total` | PBE0 | — | 1 | 4 | 35.4 ms | 794.8 ms | 22.5 | 8cf8fba2 |
| water | `g_total` | B3LYP | — | 1 | 1 | 98 ms | 3.08 s | 31.5 | 8cf8fba2 |
| water | `g_total` | B3LYP | — | 1 | 4 | 36.3 ms | 786.1 ms | 21.6 | 8cf8fba2 |
| water | `g_total` | TPSS | — | 1 | 1 | 115 ms | 3.15 s | 27.4 | 8cf8fba2 |
| water | `g_total` | TPSS | — | 1 | 4 | 42.7 ms | 809.4 ms | 19.0 | 8cf8fba2 |

The smallest speed-up is 1.37 (`g_nuc`, benzene). The `g_nuc` time is taken behind a function barrier in the
harness: the same code timed inside `_arm`'s closure measured 160 ns on water, below the oracle's 110 ns.
The TPSS `g_xc_rks` rows were timed on 2026-12-21 with the oracle's TPSS entries cached in the same job, under
the timing queue's clock cap (2000 MHz, every CPU checked at or below 2100 MHz before and after) and pinned to
CPUs 1–7 and 9–15 as the other rows.

Guards. Every cell's `check` (Σg²) agrees with the oracle's within `TOL_CHECK` or with the reference of its
row in `bench/oracle_overrides.toml`:

- The Kohn–Sham `g_total` rows (water PBE, PBE0, B3LYP, TPSS, RI-J PBE; O2 UKS PBE) are guarded by
  QuantumEngine's own converged Σg² on this CPU. The oracle's AO screening (`|φ| > 1e-15`,
  [Parity](parity.md), "Known oracle defects") moves its value by 0.08 % to 0.5 %, and by 1.9 % for TPSS,
  whose SCF also builds τ from the unscreened orbitals: QuantumEngine's SCF converged with that screening
  gives the oracle's TPSS energy within 2.6e-12 Ha and its Σg² within 1.2e-8 relative (PBE: 1.1e-11 Ha and
  1.1e-6). QuantumEngine's gradient agrees with the 4th-order central difference (step 0.005 bohr) of its
  own energy within 1.7e-10 to 9.1e-10 Ha/bohr over every component.
- The `g_xc_uks` O2 rows: the oracle's `check` is a known oracle defect (`ORACLE_DEFECT_CHECKS`; [Parity](parity.md),
  "Known oracle defects"), its spin gradient dropping the AOs with `|φ| ≤ 1e-15` with their derivatives; the
  point count is still compared. QuantumEngine's gradient on these densities agrees with the 4th-order central
  difference of its E_xc within 1.4e-9 Ha/bohr.
- The B3LYP `g_xc_rks` rows on water and benzene are guarded by QuantumEngine run with Libxc 7.2.0's B3LYP,
  which reproduces QuantumEngine's Σg² within 3e-15 relative; the oracle's is lower by 3.4e-7 to 9.8e-7
  relative.

Peak resident memory on the `g_total` rows. QuantumEngine: the arm process's peak since the row's group
began, Julia's runtime and compiled code included (the runtime alone is 332 MiB, above). Oracle: the peak of
the harness process that timed the row's build, read by `getrusage` after its last call and stored on the
cached `g_total` line (`peak_rss_bytes`). All rows are water and O2, so none is a scaling row and the
comparison is reported only.

| Case | Method | RI | QuantumEngine, 1 thread | QuantumEngine, 4 threads | Oracle, 1 thread | Oracle, 4 threads |
|:-----|:-------|:---|------------------------:|-------------------------:|-----------------:|------------------:|
| water | RHF | — | 1614 MiB | 1664 MiB | 834 MiB | 834 MiB |
| water | RHF | RI-J + RI-K | 1191 MiB | 1220 MiB | 835 MiB | 835 MiB |
| o2 | UHF | — | 1191 MiB | 1218 MiB | 835 MiB | 870 MiB |
| water | PBE | — | 1598 MiB | 1814 MiB | 842 MiB | 842 MiB |
| water | PBE | RI-J | 1344 MiB | 1416 MiB | 842 MiB | 842 MiB |
| o2 | UKS PBE | — | 1344 MiB | 1417 MiB | 843 MiB | 843 MiB |
| water | PBE0 | — | 1631 MiB | 1617 MiB | 842 MiB | 842 MiB |
| water | B3LYP | — | 1622 MiB | 1872 MiB | 842 MiB | 842 MiB |
| water | TPSS | — | 1657 MiB | 1645 MiB | 847 MiB | 847 MiB |

The `g_xc_uks` cells are derived from the samples of their timing at ef713e5d, after the O2 check joined
`ORACLE_DEFECT_CHECKS`. The `g_total` rows were timed under the timing queue's clock cap; the TPSS rows use the converged SCF of their
override row.

No Apple M6 cell was re-timed; the Apple M6 is a second microarchitecture and not a gate machine.
