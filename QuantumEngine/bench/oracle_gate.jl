# The QuantumEngine arm of the oracle speed gate, and the driver that compares it with the
# oracle's timing harness (`bench/oracle_harness`, two builds).
#
# `arm` times QuantumEngine's kernels on one case, as the harness times the oracle's: setup
# (geometry, basis sets, Schwarz bounds, the core-Hamiltonian guess density, the RI contexts,
# workspaces) untimed, then per kernel one timed warm-up call and `--reps` calls each timed alone; a
# kernel whose first and second calls both take more than 2 s (`SLOW_NS`; a first call over 2 s alone is
# compilation) gets the second call as its only sample (the harness keeps a first call over 2 s as the only sample). It prints a JSON header
# line and one JSON line per kernel, the fields the harness prints, with the sample count in `samples`
# and the process's peak resident set size in `maxrss_bytes` (the peak since the process started; in
# `arm-batch`, below, since the group began on Linux, Julia's runtime and compiled code included):
#
#     julia --project=QuantumEngine/bench -t <threads>,0 --gcthreads=1,0 QuantumEngine/bench/oracle_gate.jl
#         arm --case water --kernels overlap,kinetic --threads 1 --nocc 5 --reps 7 [--aux <name>]
#
# The whole-SCF kernels also take `--multiplicity <m> --scf-convergence <x>`. The cases `cucl4` and
# `zncl4` read their geometry, charge, multiplicity and basis set from `bench/survey/inputs`, and
# `scf_rohf` and `scf_roks` run the restricted open-shell reference; these rows have no oracle arm (`QE_ONLY_ROWS`).
#
# `drive` runs the gate over one set of groups, `integrals` (the default), `scf`, `dft` or
# `gradients`: 3 rounds of the QuantumEngine arm for every group, all in one `arm-batch` process per
# thread count (`arm_batch`: one process loads and compiles QuantumEngine once and runs every group
# of its thread count in each round). A kernel with a single sample is not run again in later
# rounds. The oracle's `release` and `native`
# builds time each kernel once, cached per kernel in `bench/results/oracle_cache/` (see
# `ORACLE_CACHE_DIR`); a group with kernels not cached runs the oracle on those kernels before the
# QuantumEngine arm starts. With `--oracle-only` it runs only the oracle on the
# kernels that are not cached, once per group and build, writes their entries and stops. Each
# kernel is timed by a harness built on the commit whose timing of it stands
# (`kernel_oracle_commit`), one process per commit: QUANTUM_ENGINE_ORACLE_HARNESS_RELEASE and
# QUANTUM_ENGINE_ORACLE_HARNESS_NATIVE are built on QUANTUM_ENGINE_ORACLE_COMMIT, and
# QUANTUM_ENGINE_ORACLE_HARNESS_RELEASE_<commit> and QUANTUM_ENGINE_ORACLE_HARNESS_NATIVE_<commit>
# (seven hex digits) on another pinned commit. The peak resident set size each oracle process
# reports on its last line is kept in the cache entry. Linux entries measured on 2026-12-21 without `timeout`, and the
# result files of 2026-12-21 and 2026-12-22 built from them, hold 864 to 913 MB there: the peak of the driver that started the
# harness, not of the oracle (`run_oracle_arm`). It needs QUANTUM_ENGINE_BASIS_DIR, and
# records `--lock` (the clock-lock verification) verbatim, in the results and in each oracle cache
# entry it writes:
#
#     julia --project=QuantumEngine/bench QuantumEngine/bench/oracle_gate.jl drive --lock "<result>"
#         [--groups integrals|scf|dft|gradients|geometry|vibrations|dynamics|solvation|analysis|correlation|response|embedding|dispersion] [--oracle-only] [--mac]
#         [--kernels k1,k2] [--process-timeout <s>] [--list]
#
# `--kernels` keeps only the groups that hold one of the named kernels. With `--oracle-only`, `--groups` takes several
# names separated by commas; the runs on benzene come last, but for the MP2 gradient of water, a run that fails or exceeds `--process-timeout` (no limit
# by default) is reported and the others go on, and the exit code is 1 when one failed. `--list` prints the runs that
# are not cached, with the harness arguments of each, and runs nothing. The output of each harness process is also
# appended, line by line, to the file QE_ORACLE_RAW_LOG names, when that is set.
#
# The `dft` groups (the molecular grid, the XC matrices, RI-MP2 and the whole Kohn-Sham SCF, see
# `DFT_ROWS`), the `gradients` groups (the nuclear-repulsion, XC and whole gradients, see
# `GRADIENT_ROWS`), the `geometry` groups (`GEOMETRY_ROWS`), the `vibrations` groups (`VIBRATIONS_ROWS`) and the
# `dynamics`, `solvation`, `analysis`, `correlation`, `response` and `embedding` groups (`DYNAMICS_ROWS`, `SOLVATION_ROWS`, `ANALYSIS_ROWS`,
# `CORRELATION_ROWS`, `RESPONSE_ROWS`, `embedding_rows`) are kept out of `drive`'s
# QuantumEngine arm (`NO_QE_ARM`): `drive` runs them with `--oracle-only`. `measure` times the
# kernels of `QE_DFT_ROW_KERNELS` on the `dft` and `gradients` rows and the kernels of
# `QE_GEOMETRY_KERNELS` and `opt_total` (`OPT_VARIANTS`) on the `geometry` rows of `qe_geometry_runs`
# (`geometry_arm.jl`), `neb_total` (`QE_NEB_KERNELS`), `ts_total` and `irc_total` (`QE_TS_KERNELS`) on their H3 rows, the kernels of `QE_SOLVATION_KERNELS` on the
# `solvation` rows (`solvation_arm.jl`), and those of `QE_ANALYSIS_KERNELS` on the `analysis` rows.
#
# `measure` times the kernels it names against the cached oracle arms: every group of either set
# that holds one of the kernels (narrowed by `--case`, `--threads`, `--aux` and `--functional`, `--aux none` and `--functional none` for
# the groups without one) gets 3 rounds of the QuantumEngine arm on those kernels, in one `arm-batch`
# process per thread count; the oracle arms
# are read from the cache and never run, and a kernel without both cached builds is an error naming
# its key. It prints one JSON line per cell with its speed-up, and exits with 1 when a cell is at or
# below 1 or a guard fails. It needs QUANTUM_ENGINE_BASIS_DIR, and QUANTUM_ENGINE_ORACLE_COMMIT with
# `--lock`, and no harness binary:
#
#     julia --project=QuantumEngine/bench QuantumEngine/bench/oracle_gate.jl measure --kernels eigen,roothaan
#         [--case water] [--threads 1] [--aux none] [--functional pbe] [--lock "<result>"]
#
# A row of `oracle_overrides.toml` is guarded against its Libxc-backed QuantumEngine value instead of
# the oracle's `check` (`override_guard`). `rederive <results.json>` recomputes a results file's rows
# and guard failures from its stored samples and the cached oracle entries (`rederive`).
#
# With `--lock` it also writes `bench/results/oracle_gate_scf_measure_<date>.json`: the cells, the
# clock-lock verification verbatim and every QuantumEngine call's raw `samples_ns`.

include(joinpath(@__DIR__, "common.jl"))
include(joinpath(@__DIR__, "geometry_arm.jl"))
include(joinpath(@__DIR__, "solvation_arm.jl"))
include(joinpath(@__DIR__, "embedding_arm.jl"))
using TOML
using QuantumEngine.Input: parse_inp, molecule
using QuantumEngine: DFT, Analysis, Dispersion, Dynamics, Units, Vibrations
using QuantumEngine.Integrals: MDEngine, JKWorkspace, ERIWorkspace, RIContext, eri_shell_quartet!,
    schwarz_bounds, jk!, coulomb!, exchange!, two_center, three_center!, ri_coulomb!, ri_exchange!,
    mo_eri_ovov, mo_eri_oovv, ri_mo_tensor,
    ERIGradientWorkspace, eri_gradient_contract!, ri_three_center_gradient!, ri_two_center_gradient!, pair_index,
    HessianWorkspace, overlap_hessian!, kinetic_hessian!, nuclear_attraction_hessian!, core_hamiltonian
using QuantumEngine.SCF: EigenWorkspace, SCFOptions, symmetric_eigen!, lowdin_orthogonalizer!, roothaan!, occupations!,
    density!, gwh_guess!, DIIS, extrapolate!, reset!, run_scf, RestrictedReference, UnrestrictedReference, HartreeFock, PackedJK,
    DirectJK, RIJ, RIJK, RIK, level_shift!, population, Mulliken, Lowdin, OracleDDAPC, SCFResult, EnergyComponents,
    IterationRecord, KohnSham, RestrictedOpenReference, SADGuess, SCFState, resume_scf
using QuantumEngine.Correlation: frozen_core, ri_mo_integrals, mp2, double_hybrid_energy
using QuantumEngine.Gradients: OneElectronGradientWorkspace, one_electron_gradient!, pulay_gradient!, GradientWorkspace, GradientResult,
    gradient!, Evaluator, nuclear_repulsion_gradient!
using QuantumEngine.Geometry: optimize, OptimizationOptions, RICOptimizer, CartesianBFGS, CartesianLBFGS
using QuantumEngine.Vibrations: analyze, thermochemistry, FREQ_CM1
using PureAtomistic.Analysis: vacf, velocity_spectrum

const KERNELS = (
    "overlap", "kinetic", "nuclear_sweep", "core_hamiltonian", "eri_sweep", "ri_2c", "ri_3c_sweep",
    "jk", "j", "k", "ri_j", "ri_j_direct", "ri_k", "ri_k_direct", "mo_ovov", "mo_oovv", "ri_mo", "mp2",
    "g_one", "g_pulay", "g_eri", "g_eri_uhf", "g_ri_j", "g_ri_k", "h_overlap", "h_kinetic", "h_nuclear",
)
const RI_KERNELS = (
    "ri_2c", "ri_3c_sweep", "ri_j", "ri_j_direct", "ri_k", "ri_k_direct", "ri_mo", "mp2", "g_ri_j", "g_ri_k",
    "scf_rij", "scf_rijk", "scf_rik",
)

# The SCF kernels of the harness. The step kernels work on each arm's own iterates (QuantumEngine's
# built by `step_inputs` with the Boys algorithm of the oracle commit the kernel's timing stands at):
# plain Roothaan
# iterations from the GWH density, `F_k = H + J − ½K` of `P_{k−1}` and the error
# `F_k P_{k−1} S − S P_{k−1} F_k`, for k = 1…7; `eigen` diagonalizes `Xᵀ F_7 X`, `roothaan_x`,
# `roothaan` and `level_shift` (shift 0.2 Ha, with `P_6`) solve with `F_7`, `density` builds `P_7`
# from `C_7`, `populations` analyzes `P_7`. `diis` runs the iterations on until the oracle's push
# rule (prune the oldest pair while more than 6 are stored, or more than 3 with the oldest error's
# norm above 20 times the smallest) leaves 6 pairs stored, then pushes the next iteration's pair
# onto those 6 and extrapolates; its `count` is the 6. A whole-SCF call is one SCF from the in-memory H and
# S, populations included; its check is the total energy.
const SCF_STEP_KERNELS = (
    "orthogonalizer", "eigen", "roothaan_x", "roothaan", "density", "diis", "level_shift", "gwh", "populations",
)
const SCF_KERNELS = ("scf_rhf", "scf_uhf", "scf_rij", "scf_rijk", "scf_rik")

# The whole-SCF kernels the oracle has no counterpart of, each timed against the oracle's run of another
# kernel on the same case without an auxiliary set: `scf_rik` (RI-K on exact J) against the oracle's
# exact `scf_rhf`, which the oracle runs when only `ri_k` is set. Its `check` is not compared with the
# stand-in's: its whole-SCF guard checks its energy.
const ORACLE_STAND_IN = Dict("scf_rik" => "scf_rhf")

# The SCF step kernels the QuantumEngine arm runs.
const QE_SCF_STEP_KERNELS = (
    "orthogonalizer", "eigen", "roothaan_x", "roothaan", "density", "gwh", "diis", "level_shift", "populations",
)

# The whole-SCF kernels the QuantumEngine arm runs. The J/K path of the Fock builder of `scf_rhf` and
# `scf_uhf` is `--jk`: `packed` (`PackedJK` with `nworkers` = the arm's thread count), `direct`
# (`DirectJK` with `nworkers` = the arm's thread count), or `auto`, the default, which the gate runs:
# the faster of the two on that cell, measured in the untimed setup (`faster_jk_path`). `scf_rij`,
# `scf_rijk` and `scf_rik` run `RIJ`, `RIJK` and `RIK` on `--aux` with `nworkers` = the thread count;
# `scf_rik` has no oracle counterpart (the oracle runs exact J and K when only `ri_k` is set). Each
# whole-SCF line records its path as `jk`: `packed`, `direct`, `rij`, `rijk` or `rik`.
const QE_SCF_KERNELS = ("scf_rhf", "scf_uhf", "scf_rohf", "scf_rij", "scf_rijk", "scf_rik")

# The whole restricted SCFs of the embedding group that the QuantumEngine arm runs, each as `scf_rhf` with the J/K path of `--jk`:
# `scf_field` in the field of `--field` (`WithField`), `scf_charges` with the point charges of `--point-charges` (bohr), and
# `scf_hubbard` with the U of `--hubbard` (`WithHubbard`). `bsse_total` is one
# `counterpoise` call and `oniom_total` one energy and gradient of an `ONIOMEvaluator`, on the input files' methods and basis sets.
const QE_EMBEDDING_KERNELS = ("scf_field", "scf_charges", "scf_hubbard", "bsse_total", "oniom_total")
# The gap E_oracle − E_QE (Ha) of the two driver energies and the absolute agreement required of it. The corrected interaction energy
# of two fragments is the difference of three Hartree-Fock energies (`hf.energy` of `test/oracle/tolerances.toml`, 1e-9 each). The B3LYP layer of
# the ONIOM energy holds the oracle's screening of the AO gradients: the item "oniom oracle: methanol" reproduces its gap, on the case of this
# gate, by the same screening of our energy within 1e-7.
const DRIVER_ENERGY_GAP = Dict("bsse_total" => (0.0, 3.0e-9), "oniom_total" => (3.9978e-5, 1.0e-7))

# The whole-SCF rows the oracle cannot run, timed on the QuantumEngine arm alone (`qe_only_runs`): the
# oracle stops at argon (`src/system/periodic_table.rs`), and it has no restricted open-shell SCF.
# [CuCl4]2- (doublet, UHF) and [ZnCl4]2- (singlet, RHF) are the Zn and Cu target cases of the survey inputs
# `bench/survey/inputs/<case>.inp` (def2-SVP, charge from the input); `scf_rohf` runs on O2
# triplet/6-31G and on [CuCl4]2-, and `scf_roks` (restricted open-shell PBE, `QE_KS_KERNELS`) on O2
# triplet/6-31G. Each runs on the in-core integral store (`--jk packed`). Cu
# starts from `SADGuess` (Cu²⁺, spin 1, neutral chlorine) with `newton_below = 1e-2` for UHF, the
# configuration of the survey run (`docs/src/scf.md`), and from the default guess with
# `newton_below = 1e-2` for ROHF; every input case has `max_iterations = 200`.
# `measure` prints their time, iterations, time per iteration and, for `scf_rohf`, its ratio to the
# per-iteration time of the unrestricted row of the same case and threads; the cells carry no
# speed-up and no verdict. Their guards are `qe_only_guard`.
# The Cu2(HCOO)4 and Zn4O(HCOO)6 acceptance clusters (`bench/acceptance/open_shell.jl`) have no row here:
# they are single long runs recorded in `bench/results/open_shell_acceptance_2026-12-19.toml`, with no oracle arm.
const QE_ONLY_ROWS = (
    ("cucl4", "scf_uhf"), ("cucl4", "scf_rohf"), ("zncl4", "scf_rhf"), ("o2", "scf_rohf"), ("o2", "scf_roks"),
)

# The whole geometry optimizations the QuantumEngine arm runs against the oracle's cached `opt_total`
# row of `h2` (the CLI's Cartesian BFGS): `optimize` of H2 RHF/STO-3G from ±0.8 bohr on z, `Evaluator`
# built in each call, at the default criteria except for `opt_total_bfgs_any`. `check` is the final
# energy, `iterations` the optimizer's steps, `evaluations` the evaluator's calls. Each variant is a
# QuantumEngine kernel that `measure` compares with the oracle's `opt_total`; the gated ones decide the
# verdict, the others are reported. `opt_total_bfgs_any` stops by the oracle's rule
# (`require_all = false`) and must take `OPT_ANY_EVALUATIONS` evaluations, as the oracle's run does.
const OPT_VARIANTS = (
    (kernel = "opt_total_ric", gated = true), (kernel = "opt_total_bfgs", gated = true),
    (kernel = "opt_total_lbfgs", gated = false), (kernel = "opt_total_bfgs_any", gated = false),
)
const QE_OPT_KERNELS = Tuple(v.kernel for v in OPT_VARIANTS)
const OPT_ANY_EVALUATIONS = Dict("h2" => 5, "water_opt" => 4)
# The final energies of the two minimizers are not within `TOL_CHECK`: they stop at different points of the
# same minimum (2.4e-9 Ha apart on H2), and the PBE grids of the two arms differ by 5.3e-6 Ha on water. The
# bound is the `dft_closed.energy` row of `test/oracle/tolerances.toml`.
const OPT_ENERGY_TOL = 1.0e-5

# The whole NEB runs the QuantumEngine arm times against the oracle's cached `neb_total` row (H3 UHF/STO-3G, 5
# images, climbing image, 30 steps): the images evaluated in order by one evaluator (`neb_total_serial`) and as
# tasks by one evaluator each (`neb_total_images`, the oracle's rayon loop over images). Both decide the verdict.
# `check` is the sum of the final image energies, `count` the images. The arms stop their SCFs at different
# points of the same convergence criterion, so the final energy sums differ by the SCF noise of 30 steps, not
# within `TOL_CHECK`: they agree within `NEB_ENERGY_TOL` (the capture `h3_neb_sto3g` and this arm differ by
# 1.3e-4 Ha in the sum).
const NEB_VARIANTS = ((kernel = "neb_total_serial", gated = true), (kernel = "neb_total_images", gated = true))
const QE_NEB_KERNELS = Tuple(v.kernel for v in NEB_VARIANTS)
const NEB_ENERGY_TOL = 2.0e-4

# The transition-state search and the reaction path of H3 UHF/STO-3G against the oracle's cached `ts_total` and
# `irc_total` rows. The variants that start from the exact Hessian decide the verdict. The variants that start from the Lindh model are not comparable
# and only reported: the search takes other steps than the oracle's, and the oracle's path follows a bend mode of
# the model, not a reaction (`docs/src/parity.md`, rows "the start Hessian of the TS search" and "the IRC transition
# vector"). `check` is the energy of the end point (`ts_total`) or of the transition state (`irc_total`), `count` the
# steps or the path points, `hessian_ns` the time of the Hessian within the call (median over the samples).
# The search may not end more than `TS_ENERGY_TOL` above the oracle's end point; the two transition-state energies of
# `irc_total` agree within it. The gated path also needs a speed-up above 1 per evaluation (`per_evaluation`): the paths have different lengths.
const TS_VARIANTS = ((kernel = "ts_total_exact", gated = true), (kernel = "ts_total_model", gated = false))
# The oracle's path stops after three points per branch, above the transition state, so its total is not the time of a path to
# the minima, as that of `irc_total_exact` is; `irc_total_points` takes the oracle's number of points on the same
# reaction path, for a total over equal path lengths, and is reported. `irc_total_exact` is `irc` at its defaults, `irc_total_euler` and the other
# variants take the oracle's step rule.
const IRC_VARIANTS = ((kernel = "irc_total_exact", gated = true), (kernel = "irc_total_euler", gated = false), (kernel = "irc_total_points", gated = false), (kernel = "irc_total_model", gated = false))
const QE_TS_KERNELS = Tuple(v.kernel for v in (TS_VARIANTS..., IRC_VARIANTS...))
const TS_ENERGY_TOL = 1.0e-6

# The variants of `qtaim_total` and `aimqb_total`: the whole analysis with the oracle's partition, like for like, and with the default one,
# which is what users run. Both are gated.
const QTAIM_VARIANTS = ((kernel = "qtaim_total_grid_bader", gated = true), (kernel = "qtaim_total_near_grid", gated = true))
const AIMQB_VARIANTS = ((kernel = "aimqb_total_grid_bader", gated = true), (kernel = "aimqb_total_near_grid", gated = true))
const QE_QTAIM_KERNELS = Tuple(v.kernel for v in (QTAIM_VARIANTS..., AIMQB_VARIANTS...))
# The arms' bond, ring and cage points agree within this distance (bohr).
const CP_POSITION_TOL = 1.0e-3

# The variants of each whole-run oracle kernel and the tolerance of its final energies.
const WHOLE_VARIANTS = Dict("opt_total" => OPT_VARIANTS, "neb_total" => NEB_VARIANTS, "ts_total" => TS_VARIANTS, "irc_total" => IRC_VARIANTS, "qtaim_total" => QTAIM_VARIANTS, "aimqb_total" => AIMQB_VARIANTS)

# The QuantumEngine kernels of the geometry rows `measure` times against the oracle's cache.
const QE_GEOMETRY_KERNELS = ("lindh", "ric_build", "ric_backtransform", "constraint_step")

# The QuantumEngine kernels of the vibrations rows `measure` times against the oracle's cache.
const QE_VIB_KERNELS = ("frequencies", "thermo")

# The whole Hessian calls of the vibrations rows (`hessian_kernel`): the SCF, the gradient and the response in each call.
const QE_HESSIAN_KERNELS = ("hessian_total", "freq_ir_total")

# The dynamics kernels of the QuantumEngine arm (`dynamics_kernel`). The last energies of the arms' `md_total` runs
# agree within `MD_ENERGY_TOL` (Ha), the row `md.energy` of `test/oracle/tolerances.toml`, not within `TOL_CHECK`:
# their gradients differ by the convergence of the two SCFs.
const QE_DYNAMICS_KERNELS = ("md_total", "vacf", "vdos")
const MD_ENERGY_TOL = 1.0e-7

# The QuantumEngine and oracle `check` of `hessian_total` (the sum of squares of H) differ by the oracle's central-difference error, 1.4e-3
# relative at most on the gate's cases; the sums of the `freq_ir_total` intensities agree within the 5% of the oracle IR parity.
const HESSIAN_CHECK_TOL = 5.0e-3
const IR_CHECK_TOL = 5.0e-2

# The QuantumEngine kernels of the solvation rows `measure` times against the oracle's cache (`solvation_arm.jl`).
const QE_SOLVATION_KERNELS = ("scf_pcm", "pcm_setup", "pcm_first", "pcm_iter", "g_pcm", "sasa", "cds_gradient")

# The analysis kernels with a QuantumEngine arm (`analysis_kernel`).
const QE_ANALYSIS_KERNELS = ("cube_total", "density_grid", "homa", "elf_total", "nci_total", "dual_total", "igmh_total")

# The cases read from a survey input (charge, multiplicity and basis set of the input) rather than
# from an xyz file of `oracle_cases` in 6-31G.
const INPUT_CASES = ("cucl4", "zncl4")

# The energies of the QE-only rows of an unrestricted or restricted reference: the survey values
# of `docs/src/scf.md`, "Survey of the Zn and Cu target class", within the run's `energy_tol` (`SCF_CONVERGENCE`).
const QE_ONLY_ENERGY = Dict(
    ("cucl4", "scf_uhf") => -3476.337303774, ("zncl4", "scf_rhf") => -3615.2057937466, ("o2", "scf_roks") => -150.12680693942784,
)

# The unrestricted Kohn-Sham energy of each `scf_roks` case, the `scf_dft` PBE energy of the same case and
# grid: the restricted open-shell energy lies above it by the same argument as for `ROHF_ABOVE`, within
# `ROHF_ABOVE_TOL`.
const ROKS_ABOVE = Dict("o2" => -150.12831291844753)

# The unrestricted energy of each `scf_rohf` case: a restricted open-shell energy lies above it, since
# the restricted open-shell determinants are among the unrestricted ones. O2: the oracle's UHF
# capture `o2_uhf_631g_1e10`. [CuCl4]2-: the recorded energy of its `scf_uhf` row. The bound is the
# parity tolerance of an unrestricted energy (`GUARD_TOL["scf_uhf"]`).
const ROHF_ABOVE = Dict("o2" => -149.545553684343, "cucl4" => -3476.337303774)
const ROHF_ABOVE_TOL = 1.0e-7

# The DFT kernels of the harness: `grid` builds the molecular grid of `--grid-level` (default 1) from the
# case geometry with the 6-31G basis; `check` is Σ w exp(-r²) over its points and `count` its size.
# `vxc_rks` times the restricted exchange-correlation energy and potential (`--method`, default
# `pbe`) on that grid for the density of the converged restricted Kohn-Sham SCF of the same method and
# grid (`--scf-convergence`, multiplicity 1), the oracle's input; `vxc_uks` times the unrestricted
# energy and potentials for the α and β densities of the converged unrestricted Kohn-Sham SCF
# (`--multiplicity` above 1). The grid and the SCF are untimed setup; `check` is the energy and `count`
# 0, as the oracle's.
const QE_DFT_KERNELS = ("grid", "vxc_rks", "vxc_uks")

# The whole Kohn-Sham SCF the QuantumEngine arm runs: `scf_dft` runs `KohnSham` of `--method` (default `pbe`) at
# `--grid-level` (default 1) with the SCF settings of the `scf_rhf` and `scf_uhf` kernels (an unrestricted
# reference above multiplicity 1) and the J/K path of `--jk`, as for those kernels; `check` is the total energy.
# `scf_roks` is the same run with the restricted open-shell reference (`RestrictedOpenReference`); the
# oracle has no counterpart of it (`QE_ONLY_ROWS`).
const QE_KS_KERNELS = ("scf_dft", "scf_roks")

# The exchange-correlation gradient at a fixed density: the kernel builds the grid of `--grid-level`
# once and times `xc_gradient!` of `--method` for the density of the `--orbitals` file. `g_xc_rks` takes
# `P = 2 C_occ C_occᵀ`; `g_xc_uks` takes `P_α` and `P_β` from the same orbitals filled `nocc + (m − 1)/2`
# and `nocc − (m − 1)/2` deep (`--multiplicity m`). `check` is the sum of the squares of the gradient.
const QE_XCGRAD_KERNELS = ("g_xc_rks", "g_xc_uks")

# The whole gradient at a converged SCF: `g_total` converges the SCF of the row's reference
# (`--multiplicity`, `--scf-convergence` with the oracle's stopping rule, the J/K path of `--ri` with `--aux`, direct 4-center without it;
# `KohnSham` of `--method` at `--grid-level` for a Kohn-Sham row) untimed, builds the `GradientWorkspace`,
# and times `gradient!`. `check` is the sum of the squares of the gradient.
const QE_GTOTAL_KERNELS = ("g_total",)

# Samples of each J/K path's whole SCF that `faster_jk_path` compares.
const JK_CHOICE_SAMPLES = 3

"""
    faster_jk_path(packed, direct, packed_fits::Bool) -> String

`"packed"` or `"direct"`: the J/K path whose whole SCF, `packed()` or `direct()`, has the smaller
median of `JK_CHOICE_SAMPLES` calls, after one warm-up call of each, the samples of the two paths
alternating (`"packed"` on a tie). With `packed_fits = false` (the packed store above the run's
memory limit) it is `"direct"` without a call. Every error of either path propagates.
"""
function faster_jk_path(packed, direct, packed_fits::Bool)
    packed_fits || return "direct"
    packed()
    direct()
    tp, td = Int[], Int[]
    for _ in 1:JK_CHOICE_SAMPLES
        push!(tp, time_calls(packed, 1)[2])
        push!(td, time_calls(direct, 1)[2])
    end
    return sorted_median(sort!(tp)) <= sorted_median(sort!(td)) ? "packed" : "direct"
end

# The J/K path `choose()` returns for a whole-SCF kernel of one group, made on the first request in
# this process and returned unchanged on the later ones (the later rounds of `arm_batch`): the
# comparison of the two paths is a property of the group and the machine, not of a round.
const JK_CHOICES = Dict{NTuple{6, String}, String}()
function chosen_jk_path(args, kernel, choose)
    key = (
        getopt(args, "case", nothing), kernel, getopt(args, "threads", nothing), getopt(args, "multiplicity", ""),
        getopt(args, "scf-convergence", ""), getopt(args, "method", ""),
    )
    return get!(choose, JK_CHOICES, key)
end

# The plain Roothaan iterations behind the step kernels' inputs, as in the harness.
const SCF_SETUP_ITERATIONS = 7

# The pairs the `diis` kernel's subspace holds before the timed push, and the Roothaan iterations
# the setup runs at most while it fills them, as in the harness.
const DIIS_STORED = 6
const DIIS_SETUP_MAX_ITERATIONS = 100

# The shift (Ha) of the `level_shift` kernel, as in the harness.
const LEVEL_SHIFT = 0.2

# Quartets with `Q_ab Q_cd` below this are skipped in `eri_sweep`, as in the harness.
const SCHWARZ_CUT = 1.0e-12

# The occupied counts of the guess densities: `Σ Z / 2` where the guess gap there is above
# `GAP_MIN` (water 3.84 Ha, benzene 1.79e-6 Ha, O2 0.353 Ha, all measured with this arm's
# `core_guess`).
# The geometry cases (`GEOMETRY_ROWS`) use it only for the harness's untimed guess: H3 takes 1.
const NOCC = Dict(
    "h2" => 1, "h2_min" => 1, "h2_stretched" => 1, "water_dimer" => 10, "h2_140" => 1, "methane" => 5, "methanol" => 9, "h3" => 1, "h3_ts" => 1, "h3_saddle" => 1, "water_opt" => 5, "water_min" => 5, "tetraglycine" => 65, "water" => 5, "benzene" => 21, "o2" => 8, "cucl4" => 49, "zncl4" => 50,
)

# The open-shell case of the whole-SCF rows: its spin multiplicity and its (α, β) occupied counts.
const MULTIPLICITY = Dict("h2" => 1, "water" => 1, "benzene" => 1, "o2" => 3, "cucl4" => 2, "zncl4" => 1)
const OCCUPIED = Dict("o2" => (9, 7))

# The whole-SCF rows run at the oracle's `scf_convergence` 1e-8, QuantumEngine at `energy_tol`
# 1e-8 with its other criteria at their defaults.
const SCF_CONVERGENCE = 1.0e-8

# The cases and auxiliary sets of the gate. The label is the oracle's basis name; QuantumEngine
# reads def2-SVP-JKFIT from the vendored copy of the oracle's file.
const CASES = ("water", "benzene")
const AUX = ("def2-universal-jkfit", "def2-svp-jkfit")

# The relative eigenvalue cutoff of the RI metrics of every context the gate builds: the oracle drops
# metric eigenvalues at the absolute cutoff 1e-10 alone, so a comparison with it needs QuantumEngine's
# relative cut (default `RI_RELATIVE_CUTOFF`) off.
const ORACLE_RELATIVE_CUTOFF = 0.0

# The relative agreement required of the arms' `check` values: 1e-8 plus twice the largest
# relative change of ½ tr(P J) and ½ tr(P K) between `boys!` and the oracle's Boys algorithm
# (1.28e-9, benzene K at each arm's own guess density; `bench/oracle_boys_defects.jl`).
const TOL_CHECK = 1.0e-8 + 2 * 1.28e-9
# `cube_total` sums the values read back from the cube files, which hold six significant digits: two densities that
# agree closer than that can round to neighboring values, up to 1e-5 apart relative to the value. The densities
# themselves also differ: by up to 1.9e-6 at 50 grid points of water/6-31G, where QuantumEngine's changes by 1.3e-9
# under tighter SCF tolerances. In the sum both average out: the arms differ by 2.2e-8 (water) and 1.2e-8 (benzene).
const TOL_CUBE = 1.0e-7
# The arms' sums of the damped ELF differ by 1.2e-7 (water) and 9e-10 (benzene) relative, as their densities do at single
# points (see above); 1e-6 is the parity tolerance of the ELF.
const TOL_ELF = 1.0e-6
# The electrons of the NCI classes differ by 3.4e-8 (dimer) and 1.2e-9 (benzene) relative: the same densities, summed over
# 16 and 114 points. The number of selected points must be equal.
const TOL_NCI = 1.0e-6
const TOL_NELEC = 1.0e-10

# The rows whose oracle `check` disagrees with an independent reference, one entry per row of
# `oracle_overrides.toml` (an explicit list; no row enters it by its own measurement). The entry
# stores the oracle's gap, a short evidence text, and the reference the row's `check` is guarded
# against, either `libxc_value` with `libxc_version`: the `check` computed by QuantumEngine with that
# Libxc version in place of its functional (the energy of `scf_dft`, Σg² of `g_xc_rks`), or `qe_value`
# (or `qe_value_by_cpu`, one value per CPU model as in the oracle cache keys, for a row whose converged
# value depends on the machine; a CPU without a value is an error) with `fd_max_error`: the Σg² of the `g_total` arm run to a converged SCF (`qe_scf = "converged"`),
# whose gradient agrees with the central difference of QuantumEngine's energy to `fd_max_error`
# (Ha/bohr). The SCF of `g_total` is untimed, so converging it fully leaves the timed gradient
# unchanged and makes the check independent of where an early stop would end. The guard of an override row compares QuantumEngine's `check` with the
# reference at `TOL_CHECK` and never with the oracle's `check`; for `justification = "variational"`
# it also requires E_QE ≤ E_oracle and an oracle gap equal to the recorded `oracle_gap` within
# `TOL_CHECK` (the energy is the `check` of `scf_dft` and the `energy` of `g_total`). `functional`,
# `grid_level` and `ri` select the row beside `kernel` and `case` (`""`, `0`, `""` when absent);
# `qe_cutoff = "default"` runs the row's QuantumEngine arm at the default RI metric cutoff. `flags` are
# carried into the row of the results.
const OVERRIDES_FILE = joinpath(@__DIR__, "oracle_overrides.toml")
const OVERRIDE_JUSTIFICATIONS = ("variational", "independent_reference")
const OVERRIDE_REQUIRED = ("kernel", "case", "justification", "oracle_gap", "gap_unit", "evidence", "flags")
const OVERRIDE_OPTIONAL = (
    "functional", "grid_level", "ri", "qe_cutoff", "libxc_value", "libxc_version", "qe_value", "qe_value_by_cpu", "fd_max_error", "qe_scf",
)

function read_overrides(path = OVERRIDES_FILE)
    overrides = Dict{NTuple{5, Any}, Dict{String, Any}}()
    for r in TOML.parsefile(path)["row"]
        missing = [k for k in OVERRIDE_REQUIRED if !haskey(r, k)]
        isempty(missing) || error("bench: override row $(get(r, "kernel", "?")) $(get(r, "case", "?")) lacks $(join(missing, ", "))")
        extra = [k for k in keys(r) if !(k in OVERRIDE_REQUIRED) && !(k in OVERRIDE_OPTIONAL)]
        isempty(extra) || error("bench: override row $(r["kernel"]) $(r["case"]) has unknown keys $(join(extra, ", "))")
        libxc = ("libxc_value", "libxc_version")
        qe = ("qe_value", "qe_value_by_cpu")
        have_libxc = all(k -> haskey(r, k), libxc)
        have_qe = count(k -> haskey(r, k), qe) == 1 && haskey(r, "fd_max_error")
        (have_libxc != have_qe && !any(k -> haskey(r, k), have_libxc ? (qe..., "fd_max_error") : libxc)) ||
            error("bench: override row $(r["kernel"]) $(r["case"]) needs exactly one of $(join(libxc, ", ")) or one of $(join(qe, ", ")) with fd_max_error")
        haskey(r, "qe_value_by_cpu") && !(r["qe_value_by_cpu"] isa AbstractDict) &&
            error("bench: override row $(r["kernel"]) $(r["case"]): qe_value_by_cpu must be a table of CPU model => value")
        refs = have_libxc ? [r["libxc_value"]] : haskey(r, "qe_value") ? [r["qe_value"]] : collect(values(r["qe_value_by_cpu"]))
        (r["flags"] isa Vector && !isempty(refs) && all(v -> v isa Real && isfinite(v), refs)) ||
            error("bench: override row $(r["kernel"]) $(r["case"]): flags must be a list and the reference values finite numbers")
        r["justification"] in OVERRIDE_JUSTIFICATIONS ||
            error("bench: override justification $(r["justification"]) is none of $(join(OVERRIDE_JUSTIFICATIONS, ", "))")
        key = (r["kernel"], r["case"], get(r, "functional", ""), get(r, "grid_level", 0), get(r, "ri", ""))
        haskey(overrides, key) && error("bench: override row $key listed twice")
        overrides[key] = r
    end
    return overrides
end

const ORACLE_OVERRIDES = read_overrides()

"""
    override_for(run, kernel, overrides = ORACLE_OVERRIDES) -> Dict or nothing

The override entry of `kernel` on `run`, matched on the kernel, case, functional, grid level and RI
path.
"""
function override_for(run, kernel, overrides = ORACLE_OVERRIDES)
    d = something(run.dft, (;))
    return get(overrides, (kernel, run.case, string(get(d, :functional, "")), get(d, :grid_level, 0), string(get(d, :ri, ""))), nothing)
end

"""
    qe_reference(entry) -> Float64

The `qe_value` of `entry`, or for an entry with `qe_value_by_cpu` the value stored for the running
host's CPU model (`cpu_model`), the key of the oracle cache; a host without one is an error.
"""
function qe_reference(entry)
    haskey(entry, "qe_value") && return entry["qe_value"]
    by_cpu, cpu = entry["qe_value_by_cpu"], cpu_model()
    haskey(by_cpu, cpu) ||
        error("bench: no stored value for $cpu: the $(entry["kernel"]) override row of $(entry["case"]) has values for $(join(sort!(collect(keys(by_cpu))), "; "))")
    return by_cpu[cpu]
end

# The reference value of an override entry and the words the guard's message names it by.
override_reference(entry) =
    haskey(entry, "libxc_value") ? (entry["libxc_value"], "Libxc $(entry["libxc_version"]) value") :
    (qe_reference(entry), "FD-validated value")

# The energy the variational check of `kernel` reads from a line.
override_energy(kernel, l) = kernel == "g_total" ? l["energy"] : l["check"]

"""
    override_guard(kernel, entry, lines) -> Vector{String}

The problems of an override row's `lines` (both arms): QuantumEngine's `check` away from the entry's
reference value by more than `TOL_CHECK`, and for a `variational` entry E_QE above E_oracle or an
oracle gap (E_oracle − E_QE) that differs from the entry's `oracle_gap` by more than `TOL_CHECK`.
"""
function override_guard(kernel, entry, lines)
    problems = String[]
    rows = [l for l in lines if get(l, "kernel", "") == kernel]
    qe = [l for l in rows if l["arm"] == "qe"]
    oracle = [l for l in rows if l["arm"] == "oracle"]
    isempty(qe) && push!(problems, "$kernel override: no QuantumEngine line")
    entry["justification"] == "variational" && isempty(oracle) && push!(problems, "$kernel override: no oracle line for the variational check")
    ref, refname = override_reference(entry)
    for l in qe
        relclose(l["check"], ref, TOL_CHECK) ||
            push!(problems, "$kernel override: QuantumEngine $(l["check"]) against its $refname $ref")
    end
    entry["justification"] == "variational" || return problems
    for l in qe, o in oracle
        e, e_oracle = override_energy(kernel, l), override_energy(kernel, o)
        e <= e_oracle ||
            push!(problems, "$kernel override: E_QE $e above the oracle's $(o["build"]) $e_oracle, the variational bound fails")
        gap = e_oracle - e
        abs(gap - entry["oracle_gap"]) <= TOL_CHECK * max(abs(e), abs(e_oracle)) || push!(
            problems,
            "$kernel override: oracle $(o["build"]) gap $gap, recorded $(entry["oracle_gap"])",
        )
    end
    return problems
end

# The CPU model of the cache keys: the host's, or the one the results being re-derived were measured on.
const CPU_MODEL = Ref{Union{Nothing, String}}(nothing)
cpu_model() = something(CPU_MODEL[], Sys.cpu_info()[1].model)

# The orbitals-file hash of a case's cache keys, where the file of the measuring host cannot be
# reproduced bit for bit (core-guess orbitals depend on the host's LAPACK); `rederive` fills it from the cache.
const ORBITALS_KEYS = Dict{String, String}()

# (kernel, aux, case) triples whose oracle `check` is a known oracle defect (docs/src/parity.md,
# "Known oracle defects"): timed, `count` compared, `check` not compared. Each row there says what
# QE's value is checked against instead.
const ORACLE_DEFECT_CHECKS = (
    ("d3_energy", nothing, "benzene"), ("d3_energy", nothing, "tetraglycine"), ("d3_gradient", nothing, "benzene"), ("d3_gradient", nothing, "tetraglycine"),
    ("ri_mo", "def2-universal-jkfit", "water"), ("ri_mo", "def2-universal-jkfit", "benzene"),
    ("ri_k", "def2-universal-jkfit", "benzene"), ("ri_k_direct", "def2-universal-jkfit", "benzene"),
    ("g_ri_j", "def2-universal-jkfit", "water"), ("g_ri_j", "def2-universal-jkfit", "benzene"),
    ("g_ri_k", "def2-universal-jkfit", "water"), ("g_ri_k", "def2-universal-jkfit", "benzene"),
    ("g_ri_k", "def2-svp-jkfit", "benzene"),
    ("scf_rijk", "def2-universal-jkfit", "water"), ("scf_rijk", "def2-svp-jkfit", "water"),
    ("vxc_rks", nothing, "water"), ("vxc_rks", nothing, "benzene"), ("vxc_uks", nothing, "o2"),
    ("g_xc_uks", nothing, "o2"),
    # No defect: the oracle takes one orbital of each degenerate pair of benzene, QE their mean (docs/src/parity.md, the row on the frontier orbitals).
    ("dual_total", nothing, "benzene"),
    # No defect of a value: the oracle takes the gradient of the atom's density, the method its other sign, and other free atoms (docs/src/parity.md).
    ("igmh_total", nothing, "water"), ("igmh_total", nothing, "benzene"), ("igmh_total", nothing, "water_dimer"),
    ("thermo", nothing, "water"),
    ("mp2", "def2-svp-jkfit", "o2"),
    # Different surface, values not compared: the oracle's finite differences of hard-cut areas against the analytic
    # gradient of the smooth ones, which the item "surface areas: gradient" checks.
    ("cds_gradient", nothing, "water"), ("cds_gradient", nothing, "benzene"),
)

function aux_basis(mol, name::AbstractString)
    name == "def2-svp-jkfit" &&
        return build_basis(mol, "oracle-def2-svp-jkfit"; paths = [joinpath(PROJECT_DIR, "test", "oracle", "basis")])
    name == "def2-universal-jkfit" && return build_basis(mol, name)
    throw(ArgumentError("bench: unknown auxiliary set $name"))
end

sum_squares(X) = sum(abs2, X)

"""
    mp2_call(r, bs, aux, fc, threads, spec = nothing) -> (E_corr, E_ss, E_os)

One RI-MP2 of the result `r`: the in-core RI context of `bs` and `aux` on `threads` chunks, the `ov`
blocks of each spin with BLAS on `threads` threads, then the pair sums on `threads` workers with
BLAS on one thread each (restored afterwards), so that the workers do not share BLAS's threads.
With a double-hybrid `spec` the result is its `(E_total, E_pt2)` instead.
"""
function mp2_call(r, bs, aux, fc, threads, spec = nothing)
    ctx = RIContext(bs, aux; nworkers = threads, relative_cutoff = ORACLE_RELATIVE_CUTOFF)
    ns = length(r.mo_coefficients) == 1 ? (r.n_alpha,) : (r.n_alpha, r.n_beta)
    mos = map(s -> ri_mo_integrals(ctx, r.mo_coefficients[s], ns[s], bs.nao - ns[s]; frozen = fc), Tuple(eachindex(ns)))
    close(ctx)
    BLAS.set_num_threads(1)
    try
        mo = length(mos) == 1 ? mos[1] : mos
        return isnothing(spec) ? mp2(r, mo; frozen = fc, nworkers = threads) : double_hybrid_energy(r, spec, mo; frozen = fc, nworkers = threads)
    finally
        BLAS.set_num_threads(threads)
    end
end

"""
    population_set!(Xp, Sh, ews, r, S, bs, mol) -> Float64

The default population set of the result `r`, as the oracle's `run_population_analysis` computes it in
each call: `S½` into `Sh` from `lowdin_orthogonalizer!` at the oracle's tolerance 1e-12 (`Xp` and
`ews` its scratch), the Mulliken, Löwdin and `OracleDDAPC` charges, and the oracle's "Bloechl" mean
½(Mulliken + Löwdin). Returns the harness's check, Σq² of the Mulliken, Löwdin and DDAPC charges.
"""
function population_set!(Xp, Sh, ews, r, S, bs, mol)
    lowdin_orthogonalizer!(Xp, Sh, S, ews; tol = 1.0e-12)
    qm = population(Mulliken(), r, S, bs, mol)
    ql = population(Lowdin(), r, Sh, bs, mol)
    qd = population(OracleDDAPC(), r, bs, mol)
    qb = (qm .+ ql) ./ 2
    all(isfinite, qb) || error("bench: populations: a charge is not finite")
    return sum_squares(qm) + sum_squares(ql) + sum_squares(qd)
end
half_trace(P, X) = sum(P .* X) / 2

"""
    lowdin(S) -> X

The symmetric orthogonalizer `X = S^{-1/2} = U diag(λ^{-1/2}) Uᵀ` from `symmetric_eigen!`, each
eigenvalue of `S` floored at 1e-10 as the oracle's `faer_symmetric_orthogonalizer(s, 1e-10)` floors
it; an eigenvalue below −1e-10 throws.
"""
function lowdin(S)
    n = size(S, 1)
    λ, U = zeros(n), zeros(n, n)
    symmetric_eigen!(λ, U, S, EigenWorkspace{Float64}(n))
    minimum(λ) < -1.0e-10 && error("bench: the overlap matrix has the eigenvalue $(minimum(λ))")
    return U * (inv.(sqrt.(max.(λ, 1.0e-10))) .* U')
end

"""
    roothaan_density(F, X, nocc) -> P

The density `P = 2 C_occ C_occᵀ` of the lowest `nocc` orbitals of `F C = S C ε`, with `C = X C′`
and `C′` the eigenvectors of `Xᵀ F X` from `symmetric_eigen!`.
"""
function roothaan_density(F, X, nocc)
    n = size(F, 1)
    ε, Cp = zeros(n), zeros(n, n)
    symmetric_eigen!(ε, Cp, X' * F * X, EigenWorkspace{Float64}(n))
    Cocc = X * Cp[:, 1:nocc]
    return 2 .* (Cocc * Cocc')
end

"""
    scf_iterates(eng, S, H, nocc, threads; diis = false) -> (; X, F, E, pairs)

The inputs of the SCF step kernels: the orthogonalizer `X = lowdin(S)`, the Fock matrices
`F[k] = H + J(P_{k−1}) − ½ K(P_{k−1})` (`jk!`) and the errors `E[k] = F[k] P_{k−1} S − S P_{k−1} F[k]`
of the plain Roothaan iterations k = 1, …, `SCF_SETUP_ITERATIONS`, from the GWH density `P_0`, with
`P_k = roothaan_density(F[k], X, nocc)`. The GWH matrix is `H` on the diagonal and
`1.75 S_ij (H_ii + H_jj) / 2` off it, as in the oracle's `gwh_guess`. With `diis`, the iterations
continue until the oracle's push rule (`oracle_diis_push!`) holds `DIIS_STORED` pairs, as the
harness's `scf_setup` runs them: `pairs` are their indices, and the iteration after the last of
them is the pair the `diis` kernel pushes. Without `diis`, `pairs` is empty.
"""
function scf_iterates(eng, S, H, nocc, threads; diis::Bool = false)
    n = size(S, 1)
    X = lowdin(S)
    Hg = [i == j ? H[i, i] : 1.75 * S[i, j] * (H[i, i] + H[j, j]) / 2 for i in 1:n, j in 1:n]
    P = roothaan_density(Hg, X, nocc)
    ws = JKWorkspace(eng; nworkers = threads)
    J, K = zeros(n, n), zeros(n, n)
    F, E = Matrix{Float64}[], Matrix{Float64}[]
    norms, stored = Float64[], Int[]
    pairs = Int[]
    while length(F) < SCF_SETUP_ITERATIONS || (diis && isempty(pairs))
        length(F) < DIIS_SETUP_MAX_ITERATIONS || error(
            "bench: diis: $DIIS_SETUP_MAX_ITERATIONS Roothaan iterations never left $DIIS_STORED pairs stored under the oracle's push rule"
        )
        jk!((J,), (K,), ws, eng, (P,))
        Fk = H .+ J .- K ./ 2
        push!(F, Fk)
        push!(E, Fk * P * S - S * P * Fk)
        push!(norms, sqrt(sum(abs2, E[end])))
        P = roothaan_density(Fk, X, nocc)
        if diis && isempty(pairs)
            length(stored) == DIIS_STORED ? append!(pairs, stored) : oracle_diis_push!(stored, length(F), norms)
        end
    end
    close(ws)
    if diis
        fresh = Int[]
        foreach(k -> oracle_diis_push!(fresh, k, norms), pairs)
        fresh == pairs || error("bench: diis: a fresh subspace does not keep the stored pairs")
        all(==(1), diff(pairs)) || error("bench: diis: the stored pairs are not consecutive iterations")
    end
    return (; X, F, E, pairs)
end

"""
    time_diis(it, reps) -> (min_ns, median_ns, F)

Times `push!` of the pair after `it.pairs` onto a `DIIS` holding the pairs `it.pairs`, refilled
untimed before each call, followed by `extrapolate!` into `F`.
"""
function time_diis(it, reps)
    n = size(first(it.F), 1)
    next = last(it.pairs) + 1
    d = DIIS{Float64}(n, DIIS_STORED)
    Fx = zeros(n, n)
    fill_diis = () -> (reset!(d, 0); foreach(k -> push!(d, it.F[k], it.E[k]), it.pairs); d)
    length(fill_diis()) == DIIS_STORED || error("bench: diis: the subspace keeps $(length(d)) of the $DIIS_STORED pairs")
    Fn, En = it.F[next], it.E[next]
    step = d -> (push!(d, Fn, En); extrapolate!(Fx, d) || error("bench: diis: extrapolate! returned false"))
    mn, md = time_calls(fill_diis, step, reps)
    return mn, md, Fx
end

"""
    oracle_diis_push!(stored, k, norms)

The oracle's push rule (`Diis::push`) on the indices `stored` into `norms`, the Frobenius norms of
the errors, as the harness's `diis_push`: append `k`, then drop the oldest while more than
`DIIS_STORED` are stored, or more than 3 with the oldest norm above 20 times the smallest norm
taken after the append.
"""
function oracle_diis_push!(stored, k, norms)
    push!(stored, k)
    min_err = minimum(norms[i] for i in stored)
    while length(stored) > DIIS_STORED || (length(stored) > 3 && norms[stored[1]] > 20 * min_err)
        popfirst!(stored)
    end
    return stored
end

"""
    step_inputs(bs, mol, kernel) -> (; H, eng)

The core Hamiltonian and the ERI engine behind the inputs of the SCF step `kernel`, as the harness
builds them with the oracle commit whose timing of `kernel` stands (`kernel_oracle_commit`), so both
arms time the same inputs: at be9ed6b with that commit's Boys algorithm at its call sites
(`oracle_boys_per_order!` in the nuclear attraction, `oracle_boys_eri!` in the four-center integrals,
`test/reference/oracle_boys.jl`), whose results differ from the accurate Boys function for
15 ≤ t ≤ 60; at 8871d5f1 with this package's Boys function. `arm` loads the module first.
"""
function step_inputs(bs, mol, kernel)
    n = bs.nao
    if kernel_oracle_commit(kernel) == ORACLE_BE9ED6B
        ob = oracle_boys_module()
        ws = OneElectronWorkspace(bs; boys = getfield(ob, :oracle_boys_per_order!))
        eng = MDEngine(bs; boys = getfield(ob, :oracle_boys_eri!))
    else
        ws = OneElectronWorkspace(bs)
        eng = MDEngine(bs)
    end
    H = kinetic!(Matrix{Float64}(undef, n, n), bs, ws)
    H .+= nuclear_attraction!(Matrix{Float64}(undef, n, n), bs, mol, ws)
    return (; H, eng)
end

"""
    arm_case(case) -> (molecule, basis name)

The molecule and basis set of a gate case: for `h2` the `opt_total` start, H2 at ±0.8 bohr on z
in STO-3G, for `h3`, `h3_ts` and `h3_saddle` the starts of `neb_total`, `ts_total` and `irc_total` in STO-3G; for an `INPUT_CASES` case those of its survey input
(charge and multiplicity included), otherwise the xyz file of `oracle_cases` in 6-31G.
"""
function arm_case(case)
    case == "h2" && return Molecule([Atom("H", [0.0, 0.0, -0.8]), Atom("H", [0.0, 0.0, 0.8])]), "sto-3g"
    case in ("h3", "h3_ts", "h3_saddle") && return case_molecule(case), "sto-3g"
    case in INPUT_CASES || return case_molecule(case), "6-31g"
    name = case * ".inp"
    inp = parse_inp(read(joinpath(BENCH_DIR, "survey", "inputs", name), String); source = name).input
    return molecule(inp), inp.basis
end

"""
    scf_start(case, kernel, mol) -> (; options, guess)

The `SCFOptions` keywords and the `guess` keyword of `run_scf` that a whole-SCF row adds to the
defaults. Only the input cases have any: `max_iterations = 200`, for the unrestricted [CuCl4]2- a
`SADGuess` of Cu²⁺ (spin 1) beside neutral chlorine with `newton_below = 1e-2`, and for its restricted
open-shell run `newton_below = 1e-2` from the default guess.
"""
function scf_start(case, kernel, mol)
    case in INPUT_CASES || return (; options = (;), guess = (;))
    options = (; max_iterations = 200)
    (case == "cucl4" && kernel == "scf_rohf") && return (; options = merge(options, (; newton_below = 1.0e-2)), guess = (;))
    (case == "cucl4" && kernel == "scf_uhf") || return (; options, guess = (;))
    options = merge(options, (; newton_below = 1.0e-2))
    guess = SADGuess(;
        charges = [at.symbol == "Cu" ? 2 : 0 for at in mol.atoms], spins = [at.symbol == "Cu" ? 1 : 0 for at in mol.atoms],
    )
    return (; options, guess = (; guess))
end

# The oracle-Boys module is defined at run time; `invokelatest` lets `_arm` call its functions.
arm(args) = (oracle_boys_module(); Base.invokelatest(_arm, args))

# Resets the process's peak resident set size to its current size, where the kernel allows it
# (Linux); `Sys.maxrss()` then reports the peak since the reset. Elsewhere the peak stays the
# process's peak since it started.
reset_peak_rss!() = (Sys.islinux() && write("/proc/self/clear_refs", "5"); nothing)

"""
    arm_batch(args)

The `arm` of several groups over several rounds in this one process, which loads and compiles
QuantumEngine once. `--jobs <file>` holds one group per line, the arguments of `arm` after the
mode, separated by tabs, all with the process's `--threads`; `--rounds <r>` is the number of rounds.
Round by round, each group runs `_arm` on its kernels, rebuilding the basis, the engine and the
workspaces of the group (the process keeps only compiled code and the J/K path chosen in the first
round, `chosen_jk_path`). A full garbage collection and a reset of the peak resident set size
(`reset_peak_rss!`) precede each group, so `maxrss_bytes` is the peak since the group began. A kernel
whose first round gave one sample (`SLOW_NS`) is not run in later rounds. Each group's lines follow a
line `{"batch_job": <1-based line of the jobs file>, "round": <r>}`; the lines are those `arm` prints.
"""
function arm_batch(args)
    rounds = parse(Int, getopt(args, "rounds", nothing))
    jobs = [String.(split(l, '\t')) for l in eachline(getopt(args, "jobs", nothing))]
    oracle_boys_module()
    seen = [Dict{String, Any}[] for _ in jobs]
    for r in 1:rounds, (j, job) in enumerate(jobs)
        ks = timed_again(split(getopt(job, "kernels", nothing), ','), seen[j])
        isempty(ks) && continue
        i = findfirst(==("--kernels"), job)
        job_args = ["arm"; job[1:i]; join(ks, ','); job[(i + 2):end]]
        GC.gc()
        reset_peak_rss!()
        io = IOBuffer()
        Base.invokelatest(_arm, job_args, io)
        out = String(take!(io))
        println(json_line((; batch_job = j, round = r)))
        print(out)
        flush(stdout)
        for l in split(out, '\n')
            startswith(l, '{') || continue
            push!(seen[j], to_julia(parse_json_value(l)))
        end
        println(stderr, "round $r: $(getopt(job, "case", nothing)) $(getopt(job, "kernels", nothing)) done")
    end
    return nothing
end

# A function barrier for a call of tens of nanoseconds: the timed closure holds `G` and `mol` with their
# concrete types, so no dynamic dispatch from `_arm`'s locals enters the time.
time_nuclear_gradient(G, mol, reps) = time_calls(() -> (fill!(G, zero(eltype(G))); nuclear_repulsion_gradient!(G, mol)), reps)

"""
    geometry_kernel(kernel, mol, constraints, reps) -> (min_ns, median_ns, count, checks)

Time the QuantumEngine kernel `kernel` of `QE_GEOMETRY_KERNELS` on `mol` (`GeometryArm`): the state is
built untimed, then `time_calls` times the call. `count` and `checks` are the harness's `count` and
`check` (`constraints`, the `;`-separated 0-based atom groups, is the `constraint_step` row's).
A restore that does not converge is an error, as in the harness; the back-transformation runs its 10 iterations as the harness does and its convergence is not required.
"""
function geometry_kernel(kernel::AbstractString, mol, constraints::AbstractString, reps::Int)
    if kernel == "lindh"
        s = LindhState(mol)
        mn, md = time_calls(() -> lindh_inverse!(s, mol), reps)
        return mn, md, size(s.Hinv, 1), (; check = sum(abs2, s.Hinv))
    elseif kernel == "ric_build"
        local ri
        mn, md = time_calls(() -> (ri = ric_build(mol)), reps)
        return mn, md, length(ri.primitives), (; check = sum(abs2, ri.Binv))
    elseif kernel == "ric_backtransform"
        s = BackTransformState(mol)
        mn, md = time_calls(() -> backtransform!(s), reps)
        return mn, md, length(s.ri.primitives), (; check = sum(abs2, s.X .- s.X0))
    elseif kernel == "constraint_step"
        isempty(constraints) && throw(ArgumentError("bench: constraint_step needs --constraints"))
        s = ConstraintState(mol, constraints)
        ok = Ref(false)
        mn, md = time_calls(() -> GeometryArm.reset!(s), _ -> (ok[] = constraint_step!(s)), reps)
        ok[] || error("bench: constraint_step: the restore did not converge")
        return mn, md, length(s.cs), (; check = GeometryArm.constraint_check(s))
    end
    throw(ArgumentError("bench: unknown geometry kernel $kernel"))
end

"""
    vibrations_kernel(kernel, mol, reps) -> (min_ns, median_ns, count, checks)

Time the QuantumEngine kernel `kernel` of `QE_VIB_KERNELS` on `mol` with the harness's inputs, the
standard atomic weights as the oracle's masses. `frequencies`: `analyze` of the fixed Hessian
`H[i, j] = 1/(1 + |i − j|) + 3N δ_ij` (Ha/bohr²); `count` is 3N and the check Σ ν² (cm⁻²) over all 3N
eigenpairs of the projected mass-weighted Hessian, the vibrations and the rigid motions, as the
oracle keeps all 3N. `thermo`: `thermochemistry` of the frequencies `500 + 100 k` cm⁻¹,
`k = 1, …, 3N − 6`, at E = 0, 298.15 K, 1 atm and σ = 1; `count` is the number of frequencies and the
check G (Ha).
"""
function vibrations_kernel(kernel::AbstractString, mol, reps::Int)
    n = 3 * length(mol.atoms)
    if kernel == "frequencies"
        H = [1 / (1 + abs(i - j)) + (i == j ? n : 0) for i in 1:n, j in 1:n]
        local va
        mn, md = time_calls(() -> (va = analyze(H, mol; average_masses = true)), reps)
        ν² = sum(abs2, va.frequencies_cm) + sum(abs(λ) * FREQ_CM1^2 for λ in va.tr_eigenvalues; init = 0.0)
        return mn, md, length(va.frequencies_cm) + length(va.tr_eigenvalues), (; check = ν²)
    elseif kernel == "thermo"
        ν = [500.0 + 100k for k in 1:(n - 6)]
        local th
        mn, md = time_calls(() -> (th = thermochemistry(ν, mol, 0.0; average_masses = true)), reps)
        return mn, md, length(ν), (; check = th.G)
    end
    throw(ArgumentError("bench: unknown vibrations kernel $kernel"))
end

"""
    hessian_kernel(kernel, mol, basisname, args, threads, reps) -> (min_ns, median_ns, count, checks)

Time the QuantumEngine kernel `kernel` of `QE_HESSIAN_KERNELS` on `mol`, the evaluator of `--method`,
`--grid-level` and `--scf-convergence` built in each call (Hartree-Fock without a method), in the default C-PCM water
with `--solvation pcm`. The oracle's
`hessian_total` starts from the converged SCF of its setup; this call includes the SCF and the gradient.
`hessian_total`: `Vibrations.hessian` without the polar tensor, `count` is 3N and the check Σ H²
(Ha²/bohr⁴). `freq_ir_total`: `hessian` with the polar tensor, `analyze` with the average masses and
`ir_intensities`; `count` is the number of modes, vibrations and rigid motions, and the check the sum of
the intensities (km/mol).
"""
function hessian_kernel(kernel::AbstractString, mol, basisname, args, threads::Int, reps::Int)
    conv = parse(Float64, getopt(args, "scf-convergence", nothing))
    smol = Molecule(mol.atoms; multiplicity = parse(Int, getopt(args, "multiplicity", "1")))
    fname = getopt(args, "method", "")
    solvation = getopt(args, "solvation", "")
    solvation in ("", "pcm") || throw(ArgumentError("bench: --solvation of a Hessian kernel is pcm, got $solvation"))
    gas() = isempty(fname) ? HartreeFock(PackedJK()) :
        KohnSham(DFT.resolve_functional(Val(Symbol(fname)), Float64), PackedJK(); grid = DFT.grid_level_spec(parse(Int, getopt(args, "grid-level", "1"))))
    method() = isempty(solvation) ? gas() : WithSolvation(gas(), SolvationOptions(; model = :cpcm))
    evaluator() = Evaluator(method(), basisname; scf_options = SCFOptions(energy_tol = conv, nworkers = threads), nworkers = threads)
    if kernel == "hessian_total"
        local hr
        mn, md = time_calls(() -> (hr = Vibrations.hessian(evaluator(), smol; dipole = false)), reps)
        return mn, md, size(hr.hessian, 1), (; check = sum(abs2, hr.hessian), energy = hr.energy, jk = "packed")
    elseif kernel == "freq_ir_total"
        local va, ir
        function run_freq_ir()
            hr = Vibrations.hessian(evaluator(), smol)
            va = analyze(hr, smol; average_masses = true)
            ir = Vibrations.ir_intensities(hr, va)
            return nothing
        end
        mn, md = time_calls(run_freq_ir, reps)
        return mn, md, length(va.frequencies_cm) + length(va.tr_eigenvalues), (; check = sum(ir), jk = "packed")
    end
    throw(ArgumentError("bench: unknown hessian kernel $kernel"))
end

"""
    dynamics_kernel(kernel, mol, basisname, args, threads, reps) -> (min_ns, median_ns, count, checks)

Time the QuantumEngine kernel `kernel` of `QE_DYNAMICS_KERNELS` with the harness's inputs. `md_total`: one
silent `run_md` without files, its evaluator built in the call, from the masses and, with a thermostat, the start velocities of
the oracle's captured trajectory (`[md]` of `references.toml`). The oracle evaluates one geometry more than it
stores, as does a run of `--md-steps` steps, which keeps that frame too; the check is the energy (Ha) of the oracle's
last frame. `vacf`: `PureAtomistic.vacf` on the harness's synthetic trajectory of 2000 frames and 1000 lags; `vdos`:
`velocity_spectrum` of that function at 0:5:4000 cm⁻¹.
"""
function dynamics_kernel(kernel::AbstractString, mol, basisname, args, threads::Int, reps::Int)
    water = length(mol.atoms) == 3
    thermostat = getopt(args, "md-thermostat", "nve")
    capture = TOML.parsefile(joinpath(@__DIR__, "..", "test", "oracle", "references.toml"))["md"][(water ? "water_" : "h2_") * thermostat]
    masses = Float64.(capture["masses"])
    if kernel == "md_total"
        steps = parse(Int, getopt(args, "md-steps", nothing))
        temperature = parse(Float64, getopt(args, "md-temperature", nothing))
        options = Dynamics.MDOptions(;
            dt_fs = parse(Float64, getopt(args, "md-dt", nothing)), nsteps = steps, temperature_K = temperature,
            thermostat = Symbol(thermostat), tau_fs = parse(Float64, getopt(args, "md-tau", nothing)),
        )
        conv = parse(Float64, getopt(args, "scf-convergence", nothing))
        m = Molecule([Atom(a.symbol, a.position; mass) for (a, mass) in zip(mol.atoms, masses)])
        # bohr per atomic unit of time to Å/fs.
        v = reshape(Float64.(capture["velocities"][1:(3 * length(masses))]), 3, :) .* (Units.BOHR_TO_ANGSTROM * 41.341374575751)
        scf_options = SCFOptions(energy_tol = conv, nworkers = threads, max_iterations = 100)
        local r
        mn, md = time_calls(() -> (r = Dynamics.run_md(Evaluator(HartreeFock(PackedJK()), basisname; scf_options), m; options, velocities = v)), reps)
        return mn, md, length(r.frames) - 1, (; check = r.frames[steps].energy / Units.HARTREE_TO_EV, evaluations = length(r.frames), jk = "packed")
    end
    frames = [(; velocities = [cos(0.05 * (3a + k) * t) for k in 0:2, a in eachindex(masses) .- 1], time = 0.5t) for t in 0:1999]
    run_vacf() = vacf(frames; masses, max_lag = 999)
    if kernel == "vacf"
        local c
        mn, md = time_calls(() -> (c = run_vacf()), reps)
        return mn, md, length(c.c), (; check = sum(abs2, c.c))
    end
    f = run_vacf()
    local spectrum
    mn, md = time_calls(() -> (spectrum = velocity_spectrum(0.0:5.0:4000.0, f.lag_fs, f.c)), reps)
    # The oracle sets negative intensities to 0.
    return mn, md, length(spectrum), (; check = sum(x -> max(x, 0.0)^2, spectrum))
end

"""
    analysis_kernel(kernel, mol, bs, resolution, scf_convergence, threads, reps) -> (min_ns, median_ns, count, checks)

Time the QuantumEngine kernel `kernel` of `QE_ANALYSIS_KERNELS` with the harness's inputs. `homa`: the index of
the one ring of `mol` for its bonds, which are found untimed; `count` is the number of bonds. The others work on the RHF density converged
untimed at `energy_tol = scf_convergence`. `cube_total`: the density on 40³ points at the margin 5 bohr and
its cube file; the check is the sum of the values read back from the file. `density_grid`: the density on the
topology grid at the spacing `resolution`, built untimed; the check is `Σ ρ h³`. `elf_total`: density, damped ELF, its
basins and the cube file of the field, as the oracle; the basins are those of the maxima with core radii from atomic runs, where
the oracle has fixed spheres; the check is `Σ ELF h³`. `nci_total`: density with second derivatives, the index and its three files; the check is the
electrons of the classes and `count` the selected points. `dual_total`: the condensed Fukui indices for a given overlap matrix, the dual descriptor
at the spacing 0.2 bohr and its three files, as the oracle; the check is `Σ_A (f⁺_A)² + (f⁻_A)²`. `igmh_total`: the IGMH descriptors with
every pair index and the four files; the check is `Σ δg h³`. `count` is the number of points in
the others. `QE_QTAIM_KERNELS`: `analyze_density` with one partition, and for `aimqb_total` its four report files, as the oracle; `count` is the
number of critical points, `points` the positions of those that are no attractors, and the check the electrons at the points of all basins.
"""
function analysis_kernel(kernel::AbstractString, mol, bs, resolution, scf_convergence, threads::Int, reps::Int)
    if kernel == "homa"
        bonds = Analysis._default_bonds(mol.atoms)
        local rings
        mn, md = time_calls(() -> (rings = Analysis.homa(mol; bonds)), reps)
        return mn, md, length(bonds), (; check = only(rings).homa)
    end
    scf = run_scf(RestrictedReference(), mol, bs, HartreeFock(PackedJK()); options = SCFOptions(energy_tol = scf_convergence, nworkers = threads))
    if kernel == "cube_total"
        path = joinpath(mktempdir(), "case.cube")
        mn, md = time_calls(reps) do
            g = Analysis.cube_grid(mol, (40, 40, 40))
            Analysis.write_cube(path, mol, g, only(Analysis.evaluate_density(scf, bs, g; nworkers = threads).rho))
        end
        data = Analysis.read_cube(path).data
        return mn, md, length(data), (; check = sum(data))
    elseif kernel == "density_grid"
        g = Analysis.cube_grid(mol; resolution)
        local ρ
        mn, md = time_calls(() -> (ρ = only(Analysis.evaluate_density(scf, bs, g; nworkers = threads).rho)), reps)
        return mn, md, length(ρ), (; check = sum(ρ) * prod(g.step))
    elseif kernel == "elf_total"
        local field
        path = joinpath(mktempdir(), "elf.cube")
        mn, md = time_calls(reps) do
            g = Analysis.cube_grid(mol; resolution, margin = 4.0)
            f = Analysis.evaluate_density(scf, bs, g; derivatives = 1, tau = true, nworkers = threads)
            field = Analysis.elf(f; damping = 0.002)
            Analysis.elf_basins(field, f, g, mol, bs, Analysis.core_radii(mol, bs); nworkers = threads)
            Analysis.write_cube(
                path, mol, g, field; title = "Electron Localization Function (ELF)", subtitle = "Becke-Edgecombe-Silvi-Savin Localized Electron Pair Density",
            )
        end
        return mn, md, length(field), (; check = sum(field) * resolution^3)
    elseif kernel == "nci_total"
        local result
        dir = mktempdir()
        mn, md = time_calls(reps) do
            g = Analysis.cube_grid(mol; resolution, margin = 4.0)
            result = Analysis.nci(Analysis.evaluate_density(scf, bs, g; derivatives = 2, nworkers = threads), g)
            Analysis.write_nci_files(dir, result, mol)
        end
        return mn, md, length(result.selected), (; check = sum(c -> c.population, result.classes; init = 0.0))
    elseif kernel == "igmh_total"
        local result
        dir = mktempdir()
        mn, md = time_calls(reps) do
            result = Analysis.igmh(scf, bs, mol, Analysis.cube_grid(mol; resolution, margin = 4.0); nworkers = threads)
            Analysis.write_igmh_files(dir, result, mol)
        end
        return mn, md, length(result.delta_g), (; check = sum(result.delta_g) * resolution^3)
    elseif kernel == "dual_total"
        local condensed, dual
        S, dir = zeros(bs.nao, bs.nao), mktempdir()
        overlap!(S, bs, OneElectronWorkspace(bs))
        mn, md = time_calls(reps) do
            condensed = Analysis.condensed_fukui(scf, S, bs, mol)
            dual = Analysis.dual_descriptor(scf, bs, Analysis.cube_grid(mol; resolution = 0.2, margin = 4.0); nworkers = threads)
            Analysis.write_dual_files(dir, dual, mol)
        end
        return mn, md, length(dual.delta), (; check = sum(abs2, condensed.f_plus) + sum(abs2, condensed.f_minus), condensed.f_plus, condensed.f_minus)
    elseif kernel in QE_QTAIM_KERNELS
        partition = endswith(kernel, "near_grid") ? :near_grid : :grid_bader
        base = startswith(kernel, "aimqb") ? joinpath(mktempdir(), "case") : ""
        local q
        mn, md = time_calls(reps) do
            q = Analysis.analyze_density(scf, bs, mol; resolution, partition, nworkers = threads)
            isempty(base) || Analysis.write_reports(base, q)
        end
        others = [p for p in q.points if p.kind !== :nacp]
        points, signatures = [x for p in others for x in p.position], [count(>(0), p.eigenvalues) - count(<(0), p.eigenvalues) for p in others]
        # The oracle counts the electrons of the points that belong to an atom.
        ρ = only(Analysis.evaluate_density(scf, bs, q.partition.grid; nworkers = threads).rho)
        assigned = sum(ρ[q.partition.labels .> 0]) * prod(q.partition.grid.step)
        return mn, md, length(q.points), (; check = assigned, points, signatures, electrons = q.total)
    end
    throw(ArgumentError("bench: unknown analysis kernel $kernel"))
end

# The call of a kernel function from `_arm`. `invokelatest` keeps the function out of the inference of `_arm`, which would otherwise compile the code
# of every kernel to run one. The timer runs inside `f`, whose calls stay typed.
run_kernel(f, args...) = Base.invokelatest(f, args...)

# The input of a driver kernel on `mol` with the settings of `args`.
gate_driver_input(args, mol) = driver_input(
    Molecule(mol.atoms; mol.charge), String(getopt(args, "basis", "6-31g")), parse(Float64, getopt(args, "scf-convergence", nothing)),
    parse(Int, getopt(args, "grid-level", "1")),
)

"""
    bsse_kernel(args, mol, threads, reps) -> (min_ns, median_ns, corrected)
    oniom_kernel(args, mol, threads, reps) -> (min_ns, median_ns, energy)

One call of the driver per sample, its basis sets, integrals and SCFs included, and the oracle's check: the corrected interaction
energy, and the ONIOM energy of a call that also computes the gradient.
"""
function bsse_kernel(args, mol, threads::Int, reps::Int)
    inp, fragments = gate_driver_input(args, mol), index_groups(String(getopt(args, "fragments", nothing)))
    e = Ref(NaN)
    mn, md = time_calls(() -> (e[] = bsse_corrected(inp, fragments, threads)), reps)
    return mn, md, e[]
end

function oniom_kernel(args, mol, threads::Int, reps::Int)
    inp, model = gate_driver_input(args, mol), only(index_groups(String(getopt(args, "oniom-model", nothing))))
    high, low = String(getopt(args, "oniom-high", nothing)), String(getopt(args, "oniom-low", nothing))
    e = Ref(NaN)
    mn, md = time_calls(() -> (e[] = oniom_energy(inp, high, low, model, threads)), reps)
    return mn, md, e[]
end

function _arm(args, io::IO = stdout)
    case = getopt(args, "case", nothing)
    kernels = split(getopt(args, "kernels", nothing), ',')
    threads = parse(Int, getopt(args, "threads", nothing))
    nocc = parse(Int, getopt(args, "nocc", nothing))
    reps = parse(Int, getopt(args, "reps", nothing))
    auxname = getopt(args, "aux", "")
    # The geometry kernels are serial: a BLAS thread pool only adds its synchronization to their
    # matrices of a few to a few hundred rows.
    blas_threads = all(k -> k in QE_GEOMETRY_KERNELS || k in QE_NEB_KERNELS || k in QE_TS_KERNELS, kernels) ? 1 : threads
    BLAS.set_num_threads(blas_threads)
    for k in kernels
        k in KERNELS || k in QE_SOLVATION_KERNELS || k in QE_ANALYSIS_KERNELS || k in QE_QTAIM_KERNELS || k == "g_nuc" || k in DISPERSION_KERNELS || k in QE_SCF_STEP_KERNELS || k in QE_SCF_KERNELS || k in QE_EMBEDDING_KERNELS || k in QE_DFT_KERNELS || k in QE_KS_KERNELS || k in QE_XCGRAD_KERNELS || k in QE_GTOTAL_KERNELS || k in QE_OPT_KERNELS || k in QE_NEB_KERNELS || k in QE_TS_KERNELS || k in QE_GEOMETRY_KERNELS || k in QE_VIB_KERNELS || k in QE_HESSIAN_KERNELS || k in QE_DYNAMICS_KERNELS || throw(ArgumentError("bench: unknown kernel $k"))
        k in QE_HESSIAN_KERNELS || k in QE_GTOTAL_KERNELS || k in QE_KS_KERNELS || k in QE_OPT_KERNELS || k in QE_NEB_KERNELS || k in QE_TS_KERNELS || (k in RI_KERNELS) == !isempty(auxname) ||
            throw(ArgumentError("bench: kernel $k: the RI kernels need --aux and the others run without it (scf_dft takes it for a double hybrid)"))
    end

    mol, case_basis = arm_case(case)
    basisname = getopt(args, "basis", case_basis)
    bs = build_basis(mol, basisname)
    aux = isempty(auxname) ? nothing : aux_basis(mol, auxname)
    g = core_guess(bs, mol, nocc)
    orbfile = getopt(args, "orbitals", "")
    C = isempty(orbfile) ? g.C : read_orbitals(orbfile, bs.nao)
    Cocc = C[:, 1:nocc]
    P = 2 .* (Cocc * Cocc')
    eng = MDEngine(bs)
    n = bs.nao
    println(
        io, json_line(
            (
                arm = "qe", build = "julia", commit = qe_commit(), case, basis = basisname,
                aux = isempty(auxname) ? nothing : auxname, threads, julia_threads = Threads.nthreads(),
                blas_threads = BLAS.get_num_threads(), nao = n, naux = aux === nothing ? 0 : aux.nao, nocc,
                nelec_check = sum(P .* g.S), gap = g.gap, julia = string(VERSION), cpu = Sys.cpu_info()[1].model,
                blas = blas_backend(), check_bounds = check_bounds_label(),
            )
        )
    )

    for kernel in kernels
        count = 0
        X = zeros(n, n)
        if kernel in ("overlap", "kinetic", "nuclear_sweep", "core_hamiltonian")
            ws = OneElectronWorkspace(bs; nworkers = threads)
            V = zeros(n, n)
            f = kernel == "overlap" ? () -> overlap!(X, bs, ws) :
                kernel == "kinetic" ? () -> kinetic!(X, bs, ws) :
                kernel == "nuclear_sweep" ? () -> nuclear_attraction!(X, bs, mol, ws) :
                () -> (kinetic!(X, bs, ws); nuclear_attraction!(V, bs, mol, ws); X .+= V)
            mn, md = time_calls(f, reps)
            close(ws)
            ns = length(bs.shells)
            kernel == "nuclear_sweep" && (count = ns * (ns + 1) ÷ 2)
            checks = (; check = kernel == "nuclear_sweep" ? 0.0 : sum_squares(X))
        elseif kernel == "eri_sweep"
            quartets, qbufs = eri_quartets(eng, SCHWARZ_CUT)
            ws = eng.workspaces[1]
            mn, md = time_calls(() -> eri_sweep!(qbufs, quartets, ws, eng), reps)
            count = length(quartets)
            checks = (; check = 0.0)
        elseif kernel in ("jk", "j", "k")
            ws = JKWorkspace(eng; nworkers = threads)
            K = zeros(n, n)
            f = kernel == "jk" ? () -> jk!((X,), (K,), ws, eng, (P,)) :
                kernel == "j" ? () -> coulomb!(X, ws, eng, P) : () -> exchange!(X, ws, eng, P)
            mn, md = time_calls(f, reps)
            close(ws)
            checks = kernel == "jk" ? (; check_j = half_trace(P, X), check_k = half_trace(P, K)) :
                (; check = half_trace(P, X))
        elseif kernel in ("mo_ovov", "mo_oovv")
            Cvir = C[:, (nocc + 1):end]
            local M
            mo = kernel == "mo_ovov" ? mo_eri_ovov : mo_eri_oovv
            mn, md = time_calls(() -> (M = mo(eng, Cocc, Cvir)), reps)
            checks = (; check = sum_squares(M))
        elseif kernel == "ri_mo"
            # All MOs, from a direct context: each call computes the 3-center integrals, as the
            # oracle's `build_ri_mo_tensors` does. The check is Σ x² of the occupied-virtual block.
            ctx = RIContext(bs, aux; memory_limit_bytes = 0, nworkers = threads, relative_cutoff = ORACLE_RELATIVE_CUTOFF)
            ctx.in_core && error("bench: ri_mo needs a direct RIContext")
            local Rmo
            mn, md = time_calls(() -> (Rmo = ri_mo_tensor(ctx, C, C)), reps)
            close(ctx)
            checks = (; check = sum_squares(view(Rmo, 1:nocc, (nocc + 1):n, :)))
        elseif kernel == "mp2"
            # The oracle's `calculate_mp2_ri` on a converged Hartree–Fock result of the case's
            # multiplicity (exact J and K, energy_tol 1e-10; setup, untimed), at the default frozen
            # core: per call the RI context (metric, V^{-1/2}, in-core three-center integrals), the
            # `ov` blocks and the pair sums. The check is the correlation energy.
            mult = MULTIPLICITY[case]
            smol = Molecule(mol.atoms; multiplicity = mult)
            ref = mult == 1 ? RestrictedReference() : UnrestrictedReference()
            r = run_scf(ref, smol, bs, HartreeFock(PackedJK()); options = SCFOptions(energy_tol = 1.0e-10, max_iterations = 200), S = g.S, H = g.H)
            fc = frozen_core(smol)
            local e
            mn, md = time_calls(() -> (e = mp2_call(r, bs, aux, fc, threads)), reps)
            checks = (; check = e.E_corr)
        elseif kernel == "g_nuc"
            # The nuclear-repulsion gradient, as the oracle's `grad_nuclear_repulsion` (no point charges).
            G = zeros(length(mol.atoms), 3)
            mn, md = time_nuclear_gradient(G, mol, reps)
            checks = (; check = sum_squares(G))
        elseif kernel in DISPERSION_KERNELS
            # The whole call on a workspace of its own, which holds the reference data of the atoms, as the oracle's call looks them up.
            d3, count = Dispersion.d3_parameters(:pbe), length(mol.atoms) * (length(mol.atoms) - 1) ÷ 2
            f = kernel == "d3_energy" ? () -> Dispersion.dispersion_energy(d3, mol) :
                () -> (G = zeros(3, length(mol.atoms)); Dispersion.dispersion_gradient!(G, Dispersion.D3Workspace{Float64}(mol), d3, mol); G)
            mn, md = time_calls(f, reps)
            checks = (; check = kernel == "d3_energy" ? f() : sum_squares(f()))
        elseif kernel in ("g_one", "g_pulay")
            # The one-electron gradients, contracted with `P` per atom as the oracle's
            # `grad_one_electron` (T + V) and `grad_pulay_with_w` (S, with `P` as W) contract them.
            gw = OneElectronGradientWorkspace(bs; nworkers = threads)
            G = zeros(length(mol.atoms), 3)
            f = kernel == "g_one" ? () -> (fill!(G, 0.0); one_electron_gradient!(G, gw, P, mol)) :
                () -> (fill!(G, 0.0); pulay_gradient!(G, gw, P))
            mn, md = time_calls(f, reps)
            close(gw)
            checks = (; check = sum_squares(G))
        elseif kernel in QE_XCGRAD_KERNELS
            grid = DFT.build_grid(mol, bs, DFT.grid_level_spec(parse(Int, getopt(args, "grid-level", "1"))); nworkers = threads)
            gws = DFT.XCGradientWorkspace{Float64}(
                DFT.resolve_functional(Val(Symbol(getopt(args, "method", "pbe"))), Float64), grid, bs, mol; nworkers = threads
            )
            G = zeros(length(mol.atoms), 3)
            local run_g
            if kernel == "g_xc_rks"
                run_g = () -> (fill!(G, 0.0); DFT.xc_gradient!(G, gws, P))
            else
                mult = parse(Int, getopt(args, "multiplicity", "3"))
                nα = nocc + (mult - 1) ÷ 2
                nβ = nocc - (mult - 1) ÷ 2
                Pα = C[:, 1:nα] * C[:, 1:nα]'
                Pβ = C[:, 1:nβ] * C[:, 1:nβ]'
                run_g = () -> (fill!(G, 0.0); DFT.xc_gradient!(G, gws, Pα, Pβ))
            end
            try
                mn, md = time_calls(run_g, reps)
            finally
                close(gws)
            end
            count = size(grid.points, 2)
            checks = (; check = sum_squares(G))
        elseif kernel in QE_GTOTAL_KERNELS
            conv = parse(Float64, getopt(args, "scf-convergence", nothing))
            mult = parse(Int, getopt(args, "multiplicity", "1"))
            smol = Molecule(mol.atoms; multiplicity = mult)
            ri = getopt(args, "ri", "")
            ri in ("", "rij", "rijk") || throw(ArgumentError("bench: g_total takes --ri rij or rijk, got $ri"))
            cutoff = getopt(args, "relative-cutoff", "oracle")
            cutoff in ("oracle", "default") ||
                throw(ArgumentError("bench: --relative-cutoff takes oracle or default, got $cutoff"))
            rc = cutoff == "default" ? QuantumEngine.Integrals.RI_RELATIVE_CUTOFF : ORACLE_RELATIVE_CUTOFF
            jkpath = isempty(ri) ? DirectJK() : ri == "rijk" ? RIJK(aux; relative_cutoff = rc) : RIJ(aux; relative_cutoff = rc)
            fname = getopt(args, "method", "")
            method = isempty(fname) ? HartreeFock(jkpath) :
                KohnSham(
                    DFT.resolve_functional(Val(Symbol(fname)), Float64), jkpath;
                    grid = DFT.grid_level_spec(parse(Int, getopt(args, "grid-level", "1")))
                )
            stop = getopt(args, "scf-stop", "oracle")
            stop in ("oracle", "converged") || throw(ArgumentError("bench: --scf-stop takes oracle or converged, got $stop"))
            # `converged`: every default criterion with a density and commutator tolerance far below the
            # oracle's, so the gradient does not depend on where the stopping rule ends the iterations.
            options = stop == "converged" ?
                SCFOptions(energy_tol = 3.0e-12, commutator_tol = 1.0e-9, density_tol = 1.0e-10, max_iterations = 200, nworkers = threads) :
                SCFOptions(energy_tol = conv, nworkers = threads, converge_all = false)
            st = SCFState(
                mult == 1 ? RestrictedReference() : UnrestrictedReference(), smol, bs, method; options, S = g.S, H = g.H
            )
            gws = nothing
            try
                scf = resume_scf(st)
                # The gradient reads the builder's fields, not its workers; the parked workers keep
                # their threads until `close`, which the gradient workspace's workers need.
                close(st)
                gws = GradientWorkspace(smol, bs, st.builder; nworkers = threads)
                res = GradientResult{Float64}(length(mol.atoms))
                mn, md = time_calls(() -> gradient!(res, gws, scf), reps)
                checks = (; check = sum_squares(res.total), energy = scf.energy)
            finally
                isnothing(gws) || close(gws)
                close(st)
            end
        elseif kernel in ("h_overlap", "h_kinetic", "h_nuclear")
            # Every block ∂²X/∂R_a∂R_b over all ordered atom pairs, as the oracle's per-shell-pair
            # functions return every block; check = Σ of the squares of every block entry.
            hw = HessianWorkspace(bs)
            na = length(mol.atoms)
            blocks = [ntuple(_ -> zeros(n, n), 9) for _ in 1:na, _ in 1:na]
            f = if kernel == "h_overlap"
                () -> foreach(I -> overlap_hessian!(blocks[I], bs, I[1], I[2], hw), CartesianIndices(blocks))
            elseif kernel == "h_kinetic"
                () -> foreach(I -> kinetic_hessian!(blocks[I], bs, I[1], I[2], hw), CartesianIndices(blocks))
            else
                () -> foreach(I -> nuclear_attraction_hessian!(blocks[I], bs, mol, I[1], I[2], hw), CartesianIndices(blocks))
            end
            mn, md = time_calls(f, reps)
            checks = (; check = sum(b -> sum(sum_squares, b), blocks))
        elseif kernel in ("g_eri", "g_eri_uhf")
            # The engine and its Schwarz bounds are built in each call, as the oracle's
            # `grad_two_electron_*` computes its Schwarz bounds in each call.
            G = zeros(length(mol.atoms), 3)
            Ph = P / 2
            dens = kernel == "g_eri" ? (P,) : (Ph, Ph)
            f = () -> begin
                e1 = MDEngine(bs; deriv_order = 1)
                fill!(G, 0.0)
                eri_gradient_contract!(G, ERIGradientWorkspace(e1), e1, dens; exx = 1.0)
            end
            mn, md = time_calls(f, reps)
            checks = (; check = sum_squares(G))
        elseif kernel in ("g_ri_j", "g_ri_k")
            # The context (metric, fit and in-core three-center integrals) is built in each call,
            # as the oracle's `grad_ri_j` and `grad_ri_k` build theirs.
            G = zeros(length(mol.atoms), 3)
            f = kernel == "g_ri_j" ? () -> ri_j_gradient!(G, bs, aux, P, threads) :
                () -> ri_k_gradient!(G, bs, aux, Cocc, threads)
            mn, md = time_calls(f, reps)
            checks = (; check = sum_squares(G))
        elseif kernel == "eigen"
            # `Xᵀ F_7 X` from the plain Roothaan iterations from the GWH density (`step_inputs`); the
            # check is the sum of the squares of the eigenvalues, as the harness's.
            ob = step_inputs(bs, mol, kernel)
            it = scf_iterates(ob.eng, g.S, ob.H, nocc, threads)
            Fo = it.X' * it.F[SCF_SETUP_ITERATIONS] * it.X
            ews = EigenWorkspace{Float64}(n)
            λ, Vec = zeros(n), zeros(n, n)
            mn, md = time_calls(() -> symmetric_eigen!(λ, Vec, Fo, ews), reps)
            checks = (; check = sum_squares(λ))
        elseif kernel == "diis"
            # A `DIIS` holding the `DIIS_STORED` pairs of the iterations `pairs` (refilled untimed
            # before each call, as the harness builds a fresh `Diis` for each), then the timed push of
            # the next iteration's pair and the extrapolation. Inputs from `step_inputs`; the check is
            # Σ F², the harness's.
            ob = step_inputs(bs, mol, kernel)
            mn, md, Fx = time_diis(scf_iterates(ob.eng, g.S, ob.H, nocc, threads; diis = true), reps)
            count = DIIS_STORED
            checks = (; check = sum_squares(Fx))
        elseif kernel == "level_shift"
            # `level_shift!` of `F_7` with `P_6` and the shift `LEVEL_SHIFT`, then `roothaan!` of the
            # shifted matrix, as the harness's `apply_level_shift`; `F_7` is copied in untimed before
            # each call. The check is the harness's Σ ε² with the virtual energies moved back by the
            # shift and the occupied ones left shifted, as `apply_level_shift` returns them. Inputs
            # from `step_inputs`.
            ob = step_inputs(bs, mol, kernel)
            ows = EigenWorkspace{Float64}(n)
            Xo, Sh = zeros(n, n), zeros(n, n)
            lowdin_orthogonalizer!(Xo, Sh, g.S, ows)
            it = scf_iterates(ob.eng, g.S, ob.H, nocc, threads)
            F7, P6 = it.F[SCF_SETUP_ITERATIONS], roothaan_density(it.F[SCF_SETUP_ITERATIONS - 1], it.X, nocc)
            Fc, Co, εo = zeros(n, n), zeros(n, n), zeros(n)
            s = LEVEL_SHIFT
            mn, md = time_calls(() -> copyto!(Fc, F7), F -> (level_shift!(F, Sh, P6, s, ows); roothaan!(Co, εo, F, Xo, ows)), reps)
            checks = (; check = sum_squares([k <= nocc ? εo[k] : εo[k] - s for k in eachindex(εo)]))
        elseif kernel == "populations"
            # The default population set (`population_set!`) of `P_7`, the density of the orbitals of
            # `F_7` with 2 on the lowest `nocc`, from the iterates of `step_inputs`; `S½` is formed in
            # each call, as the oracle forms it. The density is
            # held in a restricted `SCFResult` whose other fields are not read. The check is the
            # harness's, Σq² of the Mulliken, Löwdin and DDAPC charges.
            ob = step_inputs(bs, mol, kernel)
            it = scf_iterates(ob.eng, g.S, ob.H, nocc, threads)
            P7 = roothaan_density(it.F[SCF_SETUP_ITERATIONS], it.X, nocc)
            z = zeros(n, n)
            r7 = SCFResult(
                RestrictedReference(), 0.0, 0, (P7,), (z,), (z,), (zeros(n),), (zeros(n),), nocc, nocc,
                EnergyComponents{Float64}(ntuple(_ -> 0.0, 10)...), IterationRecord{Float64}[],
            )
            ows = EigenWorkspace{Float64}(n)
            Xp, Sh = zeros(n, n), zeros(n, n)
            local qc
            mn, md = time_calls(() -> (qc = population_set!(Xp, Sh, ows, r7, g.S, bs, mol)), reps)
            checks = (; check = qc)
        elseif kernel in ("orthogonalizer", "roothaan_x", "roothaan", "density", "gwh")
            # The orthogonalizer X of S is built once outside the timed call, except in
            # `orthogonalizer`: `roothaan` times `roothaan!` with X given, as the SCF calls it, while the
            # oracle's `solve_roothaan` rebuilds X in each call. `roothaan_x` and `roothaan` solve with
            # `F_7`; `density` builds P from the orbitals of `F_7` with 2 on the lowest `nocc`; `gwh`
            # times `gwh_guess!` and `density!`. H and the iterates come from `step_inputs`. The checks
            # are the harness's: Σ X², Σ ε², Σ P².
            ob = step_inputs(bs, mol, kernel)
            ows = EigenWorkspace{Float64}(n)
            Xo, Sh = zeros(n, n), zeros(n, n)
            Co, εo, occ, Pd = zeros(n, n), zeros(n), zeros(n), zeros(n, n)
            if kernel == "orthogonalizer"
                mn, md = time_calls(() -> lowdin_orthogonalizer!(Xo, Sh, g.S, ows), reps)
                checks = (; check = sum_squares(Xo))
            else
                lowdin_orthogonalizer!(Xo, Sh, g.S, ows)
                if kernel == "gwh"
                    occupations!(occ, collect(1.0:n), 2nocc, 2, SCFOptions(), ows)
                    mn, md = time_calls(() -> (gwh_guess!(Co, εo, ob.H, g.S, Xo, ows); density!(Pd, Co, occ, ows)), reps)
                    checks = (; check = sum_squares(Pd))
                else
                    F7 = scf_iterates(ob.eng, g.S, ob.H, nocc, threads).F[SCF_SETUP_ITERATIONS]
                    if kernel == "density"
                        roothaan!(Co, εo, F7, Xo, ows)
                        occupations!(occ, εo, 2nocc, 2, SCFOptions(), ows)
                        mn, md = time_calls(() -> density!(Pd, Co, occ, ows), reps)
                        checks = (; check = sum_squares(Pd))
                    else
                        mn, md = time_calls(() -> roothaan!(Co, εo, F7, Xo, ows), reps)
                        checks = (; check = sum_squares(εo))
                    end
                end
            end
        elseif kernel in QE_DFT_KERNELS
            spec = DFT.grid_level_spec(parse(Int, getopt(args, "grid-level", "1")))
            local grid
            if kernel == "grid"
                mn, md = time_calls(() -> (grid = DFT.build_grid(mol, bs, spec; nworkers = threads)), reps)
                count = size(grid.points, 2)
                checks = (; check = sum(grid.weights[i] * exp(-sum(abs2, view(grid.points, :, i))) for i in axes(grid.points, 2)))
            else
                grid = DFT.build_grid(mol, bs, spec; nworkers = threads)
                # `count` stays 0, the oracle's count of these kernels: the `grid` rows compare the point count.
                # The density of the converged Kohn-Sham SCF of the row's method, grid, multiplicity and
                # `--scf-convergence` (α and β for `vxc_uks`): the input of the oracle's `vxc_rks` and
                # `vxc_uks`, whose harness converges the same SCF in its setup.
                mult = parse(Int, getopt(args, "multiplicity", "1"))
                (kernel == "vxc_uks") == (mult > 1) ||
                    throw(ArgumentError("bench: vxc_uks needs a multiplicity above 1 and vxc_rks multiplicity 1, got $mult"))
                xcspec = DFT.resolve_functional(Val(Symbol(getopt(args, "method", "pbe"))), Float64)
                ks = run_scf(
                    kernel == "vxc_uks" ? UnrestrictedReference() : RestrictedReference(), Molecule(mol.atoms; multiplicity = mult), bs,
                    KohnSham(xcspec, PackedJK(); grid = spec);
                    options = SCFOptions(energy_tol = parse(Float64, getopt(args, "scf-convergence", nothing))), S = g.S, H = g.H,
                )
                xws = DFT.XCWorkspace{Float64}(xcspec, grid, bs; nworkers = threads)
                V = zeros(n, n)
                Vβ = zeros(n, n)
                local E
                try
                    run_xc = kernel == "vxc_uks" ? () -> (E = DFT.xc_energy_potential!(V, Vβ, xws, ks.density[1], ks.density[2])) :
                        () -> (E = DFT.xc_energy_potential!(V, xws, only(ks.density)))
                    mn, md = time_calls(run_xc, reps)
                finally
                    close(xws)
                end
                checks = (; check = E)
            end
        elseif kernel in QE_GEOMETRY_KERNELS
            mn, md, count, checks = run_kernel(geometry_kernel, kernel, mol, getopt(args, "constraints", ""), reps)
        elseif kernel in QE_VIB_KERNELS
            mn, md, count, checks = run_kernel(vibrations_kernel, kernel, mol, reps)
        elseif kernel in QE_HESSIAN_KERNELS
            mn, md, count, checks = run_kernel(hessian_kernel, kernel, mol, basisname, args, threads, reps)
        elseif kernel in QE_DYNAMICS_KERNELS
            mn, md, count, checks = run_kernel(dynamics_kernel, kernel, mol, basisname, args, threads, reps)
        elseif kernel in QE_SOLVATION_KERNELS
            conv = parse(Float64, getopt(args, "scf-convergence", "1e-10"))
            mn, md, count, checks = run_kernel(solvation_kernel, kernel, mol, bs, P, g.S, g.H, conv, threads, reps)
        elseif kernel in QE_ANALYSIS_KERNELS || kernel in QE_QTAIM_KERNELS
            resolution = parse(Float64, getopt(args, "resolution", "0"))
            conv = parse(Float64, getopt(args, "scf-convergence", "1e-10"))
            mn, md, count, checks = run_kernel(analysis_kernel, kernel, mol, bs, resolution, conv, threads, reps)
        elseif kernel in QE_OPT_KERNELS
            # The whole `optimize` call per sample; the evaluator is built in each call, so no density
            # guess carries over between samples. The variants differ in optimizer and stopping rule.
            mult = parse(Int, getopt(args, "multiplicity", "1"))
            conv = parse(Float64, getopt(args, "scf-convergence", nothing))
            omol = Molecule(mol.atoms; multiplicity = mult)
            optimizer = kernel == "opt_total_ric" ? RICOptimizer() :
                kernel == "opt_total_lbfgs" ? CartesianLBFGS() : CartesianBFGS()
            options = OptimizationOptions{Float64}(; require_all = kernel != "opt_total_bfgs_any")
            # A `--method` makes the evaluator Kohn-Sham on the grid of `--grid-level`.
            fname = getopt(args, "method", "")
            opt_method() = isempty(fname) ? HartreeFock(PackedJK()) :
                KohnSham(DFT.resolve_functional(Val(Symbol(fname)), Float64), PackedJK(); grid = DFT.grid_level_spec(parse(Int, getopt(args, "grid-level", "1"))))
            run_opt() = optimize(
                Evaluator(opt_method(), basisname; scf_options = SCFOptions(energy_tol = conv, nworkers = threads, max_iterations = 100)), omol;
                optimizer, options,
            )
            local res
            mn, md = time_calls(() -> (res = run_opt()), reps)
            checks = (; check = res.energy, iterations = res.steps, evaluations = res.evaluations, jk = "packed")
        elseif kernel in QE_NEB_KERNELS
            # The whole `neb` call per sample, the evaluators built in each call.
            mult = parse(Int, getopt(args, "multiplicity", "1"))
            conv = parse(Float64, getopt(args, "scf-convergence", nothing))
            ppath = getopt(args, "product", nothing)
            reactant = Molecule(mol.atoms; multiplicity = mult)
            product = Molecule(only(open(io -> read_xyz(io; source = ppath), ppath)).atoms; multiplicity = mult)
            local nres
            mn, md = time_calls(
                () -> (nres = kernel == "neb_total_serial" ? neb_serial(reactant, product, basisname, conv, threads) : neb_images(reactant, product, basisname, conv)),
                reps,
            )
            count = length(nres.images)
            checks = (; check = sum(nres.energies), iterations = nres.steps, converged = nres.converged, energies = nres.energies)
        elseif kernel in QE_TS_KERNELS
            # The whole search or path per sample, the evaluators built in each call.
            conv = parse(Float64, getopt(args, "scf-convergence", nothing))
            tmol = Molecule(mol.atoms; multiplicity = parse(Int, getopt(args, "multiplicity", "1")))
            kind = endswith(kernel, "_model") ? :model : :exact
            max_points = kernel == "irc_total_points" ? (IRC_ORACLE_EVALUATIONS - 1) ÷ 2 : 30
            rule = kernel == "irc_total_exact" ? :quadratic : :euler
            hess = Int[]
            if startswith(kernel, "ts")
                local sres, sc
                mn, md = time_calls(() -> ((sres, sc) = ts_search(tmol, basisname, conv, threads, kind); push!(hess, sc.hessian_ns)), reps)
                count = sres.steps
                checks = (; check = sres.energy, iterations = sres.steps, evaluations = sc.evaluations, reason = String(sres.reason))
            else
                local pres, pc
                mn, md = time_calls(() -> ((pres, pc) = irc_path(tmol, basisname, conv, threads, kind, max_points, rule); push!(hess, pc.hessian_ns)), reps)
                count = length(pres.s)
                checks = (; check = pres.energies[pres.ts_index], evaluations = pc.evaluations, reason = join(pres.reasons, ','), energies = pres.energies)
            end
            checks = merge(checks, (; start = String(kind), hessian_ns = sorted_median(sort!(hess[(end - length(LAST_SAMPLES) + 1):end]))))
        elseif kernel in QE_KS_KERNELS
            conv = parse(Float64, getopt(args, "scf-convergence", nothing))
            mult = parse(Int, getopt(args, "multiplicity", "1"))
            kernel == "scf_roks" && mult == 1 && throw(ArgumentError("bench: scf_roks needs a multiplicity above 1"))
            ref = kernel == "scf_roks" ? RestrictedOpenReference() : mult == 1 ? RestrictedReference() : UnrestrictedReference()
            smol = Molecule(mol.atoms; multiplicity = mult)
            xcspec = DFT.resolve_functional(Val(Symbol(getopt(args, "method", "pbe"))), Float64)
            gspec = DFT.grid_level_spec(parse(Int, getopt(args, "grid-level", "1")))
            ks_run(jk, w) = run_scf(
                ref, smol, bs, KohnSham(xcspec, jk; grid = gspec); options = SCFOptions(energy_tol = conv, nworkers = w), S = g.S, H = g.H
            )
            jkname = getopt(args, "jk", "auto")
            jkname in ("auto", "packed", "direct") ||
                throw(ArgumentError("bench: --jk takes auto, packed or direct, got $jkname"))
            ks_packed() = ks_run(PackedJK(), threads)
            ks_direct() = ks_run(DirectJK(), threads)
            fits = QuantumEngine.Integrals._packed_jk_bytes(Float64, bs.nao, threads) <= SCFOptions().memory_limit_bytes
            jkname == "auto" && (jkname = chosen_jk_path(args, kernel, () -> faster_jk_path(ks_packed, ks_direct, fits)))
            local r, dh
            double = DFT.pt2(xcspec) != (0, 0)
            double && isempty(auxname) && throw(ArgumentError("bench: the double hybrid $(getopt(args, "method", "pbe")) needs --aux"))
            fc_ks = frozen_core(smol)
            mn, md = time_calls(
                () -> begin
                    r = jkname == "packed" ? ks_packed() : ks_direct()
                    double && (dh = mp2_call(r, bs, aux, fc_ks, threads, xcspec))
                end, reps
            )
            checks = (; check = double ? dh.E_total : r.energy, iterations = r.iterations, jk = jkname)
        elseif kernel in ("bsse_total", "oniom_total")
            mn, md, e = run_kernel(kernel == "bsse_total" ? bsse_kernel : oniom_kernel, args, mol, threads, reps)
            checks = (; check = e)
        elseif kernel in QE_EMBEDDING_KERNELS
            # One whole restricted SCF per call, as `scf_rhf` below, on the molecule of `embedding_molecule` with its Hamiltonian
            # built untimed; the check is `embedding_check`, or for `scf_hubbard` the energy of `oracle_hubbard_method`.
            conv = parse(Float64, getopt(args, "scf-convergence", nothing))
            getopt(args, "multiplicity", "1") == "1" || throw(ArgumentError("bench: $kernel runs a restricted reference, multiplicity 1"))
            kv = Val(Symbol(kernel))
            field = kernel == "scf_field" ? parse_field(getopt(args, "field", nothing)) : zero(SVector{3, Float64})
            sopt = kernel == "scf_charges" ? getopt(args, "point-charges", nothing) : kernel == "scf_hubbard" ? getopt(args, "hubbard", nothing) : ""
            emol = embedding_molecule(kv, mol, sopt)
            Hm = core_hamiltonian(bs, emol)
            embedding_scf(m, w) = run_scf(RestrictedReference(), emol, bs, m; options = SCFOptions(; energy_tol = conv, nworkers = w), S = g.S, H = Hm)
            jkname = getopt(args, "jk", "auto")
            jkname in ("auto", "packed", "direct") ||
                throw(ArgumentError("bench: --jk takes auto, packed or direct, got $jkname"))
            embedding_packed() = embedding_scf(embedding_method(kv, PackedJK(), field, sopt), threads)
            embedding_direct() = embedding_scf(embedding_method(kv, DirectJK(), field, sopt), threads)
            fits = QuantumEngine.Integrals._packed_jk_bytes(Float64, bs.nao, threads) <= SCFOptions().memory_limit_bytes
            jkname == "auto" && (jkname = chosen_jk_path(args, kernel, () -> faster_jk_path(embedding_packed, embedding_direct, fits)))
            f = jkname == "packed" ? embedding_packed : embedding_direct
            pws = EigenWorkspace{Float64}(n)
            Xp, Sh = zeros(n, n), zeros(n, n)
            local r
            mn, md = time_calls(() -> (r = f(); population_set!(Xp, Sh, pws, r, g.S, bs, emol)), reps)
            echeck = kernel == "scf_hubbard" ?
                embedding_scf(oracle_hubbard_method(jkname == "packed" ? PackedJK() : DirectJK(), sopt), threads).energy : embedding_check(kv, r.energy, emol, field)
            checks = (; check = echeck, iterations = r.iterations, jk = jkname)
        elseif kernel in QE_SCF_KERNELS
            # One whole SCF per call from the in-memory S and H of the setup, as the harness's
            # `scf_dispatch`: the state, its Fock builder (the packed integrals or the RI context
            # included), the run and its default population set (`population_set!`), at QuantumEngine's
            # default criteria with `energy_tol` = the oracle's `scf_convergence`; `scf_uhf` an
            # unrestricted and `scf_rohf` a restricted open-shell reference at the given multiplicity,
            # the others a restricted one at multiplicity 1. The check is the total energy, as the harness's.
            conv = parse(Float64, getopt(args, "scf-convergence", nothing))
            mult = parse(Int, getopt(args, "multiplicity", "1"))
            kernel in ("scf_uhf", "scf_rohf") || mult == 1 ||
                throw(ArgumentError("bench: $kernel runs a restricted reference, multiplicity 1"))
            ref = kernel == "scf_uhf" ? UnrestrictedReference() : kernel == "scf_rohf" ? RestrictedOpenReference() : RestrictedReference()
            smol = Molecule(mol.atoms; mol.charge, multiplicity = mult)
            start = scf_start(case, kernel, smol)
            scf_run(m, w) = run_scf(
                ref, smol, bs, m; options = SCFOptions(; energy_tol = conv, nworkers = w, start.options...), S = g.S, H = g.H, start.guess...
            )
            if kernel in ("scf_rhf", "scf_uhf", "scf_rohf")
                jkname = getopt(args, "jk", "auto")
                jkname in ("auto", "packed", "direct") ||
                    throw(ArgumentError("bench: --jk takes auto, packed or direct, got $jkname"))
                packed_run() = scf_run(HartreeFock(PackedJK()), threads)
                direct_run() = scf_run(HartreeFock(DirectJK()), threads)
                fits = QuantumEngine.Integrals._packed_jk_bytes(Float64, bs.nao, threads) <= SCFOptions().memory_limit_bytes
                jkname == "auto" && (jkname = chosen_jk_path(args, kernel, () -> faster_jk_path(packed_run, direct_run, fits)))
                f = jkname == "packed" ? packed_run : direct_run
            else
                jkname = kernel[5:end]
                rc = ORACLE_RELATIVE_CUTOFF
                method = kernel == "scf_rij" ? HartreeFock(RIJ(aux; relative_cutoff = rc)) :
                    kernel == "scf_rijk" ? HartreeFock(RIJK(aux; relative_cutoff = rc)) : HartreeFock(RIK(aux; relative_cutoff = rc))
                f = () -> scf_run(method, threads)
            end
            # The populations of each run, as the oracle runs them inside its cycle.
            pws = EigenWorkspace{Float64}(n)
            Xp, Sh = zeros(n, n), zeros(n, n)
            local r
            mn, md = time_calls(() -> (r = f(); population_set!(Xp, Sh, pws, r, g.S, bs, smol)), reps)
            checks = (; check = r.energy, iterations = r.iterations, jk = jkname)
        elseif kernel == "ri_2c"
            local V2
            mn, md = time_calls(() -> (V2 = two_center(aux)), reps)
            checks = (; check = sum_squares(V2))
        elseif kernel == "ri_3c_sweep"
            B = zeros(n * (n + 1) ÷ 2, aux.nao)
            ws = ERIWorkspace(eng, aux)
            mn, md = time_calls(() -> three_center!(B, ws, eng, aux), reps)
            count = length(aux.shells) * length(bs.shells) * (length(bs.shells) + 1) ÷ 2
            checks = (; check = 0.0)
        else
            direct = endswith(kernel, "_direct")
            rc = ORACLE_RELATIVE_CUTOFF
            ctx = direct ? RIContext(bs, aux; memory_limit_bytes = 0, nworkers = threads, relative_cutoff = rc) :
                RIContext(bs, aux; nworkers = threads, relative_cutoff = rc)
            ctx.in_core == !direct || error("bench: $kernel needs an $(direct ? "direct" : "in-core") RIContext")
            if startswith(kernel, "ri_j")
                mn, md = time_calls(() -> ri_coulomb!(X, ctx, P), reps)
            else
                # `ri_exchange!` returns K of `Cocc Coccᵀ`, without the factor 2 of `P`; the
                # oracle's `build_k_ri_mode` returns K in the same convention, so ½ tr(P K) agrees
                # between the arms (and is half of ½ tr(P K) with the exact K of `P`).
                mn, md = time_calls(() -> ri_exchange!(X, ctx, Cocc), reps)
            end
            close(ctx)
            checks = (; check = half_trace(P, X))
        end
        println(
            io, json_line(
                (;
                    arm = "qe", build = "julia", case, aux = isempty(auxname) ? nothing : auxname, kernel,
                    threads, reps, min_ns = mn, median_ns = md, samples_ns = copy(LAST_SAMPLES), samples = length(LAST_SAMPLES), count,
                    maxrss_bytes = Int(Sys.maxrss()), checks...,
                )
            )
        )
    end
    return nothing
end

# `M` packed as `three_center!` packs `B`: row `pair_index(μ, ν)` for `μ ≥ ν`, the off-diagonal
# entries summed over both orders.
function pack_pairs(M::AbstractMatrix)
    n = size(M, 1)
    p = zeros(n * (n + 1) ÷ 2)
    for μ in 1:n, ν in 1:μ
        p[pair_index(μ, ν)] = μ == ν ? M[μ, μ] : M[μ, ν] + M[ν, μ]
    end
    return p
end

# The symmetric matrix of the packed column `p` (rows `pair_index(μ, ν)`, `μ ≥ ν`) into `M`.
function unpack_pairs!(M::AbstractMatrix, p::AbstractVector)
    for μ in axes(M, 1), ν in 1:μ
        M[μ, ν] = M[ν, μ] = p[pair_index(μ, ν)]
    end
    return M
end

# `x ↦ V⁺ x` through the context's metric eigenvectors and pseudo-inverse eigenvalues.
metric_solve(ctx, X) = ctx.metric_vectors * (ctx.inv_metric .* (ctx.metric_vectors' * X))

# The gradient of E_J = ½ γᵀ V⁺ γ, γ_A = Σ P_μν (μν|A): Γ = P_packed dᵀ and Γ2 = -½ d dᵀ, d = V⁺ γ.
function ri_j_gradient!(G, bs, aux, P, threads)
    ctx = RIContext(bs, aux; deriv_order = 1, nworkers = threads, relative_cutoff = ORACLE_RELATIVE_CUTOFF)
    ctx.in_core || error("bench: g_ri_j needs an in-core RIContext")
    try
        pp = pack_pairs(P)
        d = metric_solve(ctx, ctx.B' * pp)
        fill!(G, 0.0)
        ri_three_center_gradient!(G, ctx, pp * d')
        ri_two_center_gradient!(G, ctx, -0.5 * (d * d'))
    finally
        close(ctx)
    end
    return G
end

# The gradient of the closed-shell E_K = -Σ_ij r_ijᵀ V⁺ r_ij, r_ij[A] = (ij|A) from the in-core `B` over the
# occupied orbitals `C`: Γ[:, A] = -2 C D_A Cᵀ (packed) and Γ2 = Σ_ij D_ij D_ijᵀ, D = V⁺ r. This is the
# energy the oracle's `grad_ri_k` differentiates at the pinned oracle commit.
function ri_k_gradient!(G, bs, aux, C, threads)
    ctx = RIContext(bs, aux; deriv_order = 1, nworkers = threads, relative_cutoff = ORACLE_RELATIVE_CUTOFF)
    ctx.in_core || error("bench: g_ri_k needs an in-core RIContext")
    try
        no, naux = size(C, 2), aux.nao
        R = zeros(no * no, naux)
        M = zeros(size(C, 1), size(C, 1))
        for A in 1:naux
            unpack_pairs!(M, view(ctx.B, :, A))
            R[:, A] = vec(C' * M * C)
        end
        D = metric_solve(ctx, R')'
        Γ = zeros(length(ctx.B[:, 1]), naux)
        for A in 1:naux
            Γ[:, A] = pack_pairs(-2 .* (C * reshape(view(D, :, A), no, no) * C'))
        end
        fill!(G, 0.0)
        ri_three_center_gradient!(G, ctx, Γ)
        ri_two_center_gradient!(G, ctx, D' * D)
    finally
        close(ctx)
    end
    return G
end

# The orbitals file of `--orbitals`: `n` lines of `n` numbers, row `μ` of the MO coefficients, in
# the AO order both arms share; each number prints so that it parses back to the same Float64.
function write_orbitals(path, C::AbstractMatrix{Float64})
    open(path, "w") do io
        for μ in axes(C, 1)
            println(io, join((repr(x) for x in view(C, μ, :)), ' '))
        end
    end
    return path
end

function read_orbitals(path, n::Int)
    v = parse.(Float64, split(read(path, String)))
    length(v) == n * n || error("bench: $path has $(length(v)) numbers, expected $(n * n)")
    return permutedims(reshape(v, n, n))
end

# The groups of the gate: (aux, threads, kernels). Every kernel runs at 1 thread; the threaded
# kernels of the oracle (the one-electron builders, J/K, RI-J/RI-K, the MO transforms and the
# gradients) also at 4 threads. The second-derivative blocks run at 1 thread only: the oracle's
# per-shell-pair functions and QE's hessian workspace forms are both serial.
const GRADIENTS = ("g_one", "g_pulay")
const ERI_GRADIENTS = ("g_eri", "g_eri_uhf")
const RI_GRADIENTS = ("g_ri_j", "g_ri_k")
const GROUPS = (
    (nothing, 1, ("overlap", "kinetic", "nuclear_sweep", "core_hamiltonian", "eri_sweep", "jk", "j", "k")),
    (:aux, 1, ("ri_2c", "ri_3c_sweep", "ri_j", "ri_j_direct", "ri_k", "ri_k_direct", "ri_mo")),
    (nothing, 4, ("overlap", "kinetic", "core_hamiltonian", "jk", "j", "k")),
    (:aux, 4, ("ri_j", "ri_j_direct", "ri_k", "ri_k_direct", "ri_mo")),
    (nothing, 1, ("h_overlap", "h_kinetic")),
)

# The gradient groups: (cases, aux, threads, kernels). Both arms read the MO coefficients of QE's
# core guess from one file: at benzene's guess gap (1.8e-6 Ha) Σ g² changes by up to 2.5e-9 relative
# for a 1e-13 relative change of the core Hamiltonian, so two arms forming their own guesses do not
# agree to TOL_CHECK. The two-electron and RI gradients run on water only: on benzene/6-31G the
# oracle takes about 635 s per call of `grad_two_electron_with_fraction` and 37–159 s per call of
# `grad_ri_j`/`grad_ri_k` (1 thread), so seven rounds of them do not fit one timing window.
const GRAD_GROUPS = (
    (CASES, nothing, 1, GRADIENTS), (("water",), nothing, 1, ERI_GRADIENTS), (("water",), :aux, 1, RI_GRADIENTS),
    (CASES, nothing, 4, GRADIENTS), (("water",), nothing, 4, ERI_GRADIENTS), (("water",), :aux, 4, RI_GRADIENTS),
)

# The four-index MO transforms run on water only: the oracle's `transform_eri_mo` loops over every
# AO quartet times every (i, a, j, b), a cost of order nao⁴ nocc² nvir² per call.
const MO_GROUPS = (("water", 1, ("mo_ovov", "mo_oovv")), ("water", 4, ("mo_ovov", "mo_oovv")))

# The nuclear-attraction second derivatives run on water only: the oracle differentiates the analytic
# gradient by finite differences, about 362 s per call on benzene/6-31G (1 thread).
const NUCLEAR_HESSIAN_GROUPS = (("water", 1, ("h_nuclear",)),)

# The SCF groups: the step kernels on water and benzene, and one group per whole-SCF row, each at
# 1 and 4 threads. A whole-SCF row is (case, aux, kernel); its group holds that kernel alone, so
# its cache key carries its SCF settings. The oracle's RI whole SCF reads and parses its auxiliary
# basis file inside each call (`scf_cycle` calls `build_shells` for `aux_basis`), so its `scf_rij` and
# `scf_rijk` times include that file's parsing.
const SCF_THREADS = (1, 4)
const WHOLE_SCF_ROWS = (
    ("water", nothing, "scf_rhf"), ("benzene", nothing, "scf_rhf"), ("o2", nothing, "scf_uhf"),
    ("water", "def2-universal-jkfit", "scf_rij"), ("water", "def2-svp-jkfit", "scf_rij"),
    ("water", "def2-universal-jkfit", "scf_rijk"), ("water", "def2-svp-jkfit", "scf_rijk"),
    ("water", "def2-universal-jkfit", "scf_rik"),
)

# The DFT and MP2 groups, one kernel each; every row is timed at 1 and 4 threads. Rows are
# (kernel, case, functional, grid level, auxiliary set): `grid` takes a grid level only, `mp2` an
# auxiliary set (and the Hartree-Fock reference of its case) only. The XC and MP2 rows start from
# a density converged to `DFT_CONVERGENCE`, built untimed; `scf_dft` converges its own at
# `SCF_CONVERGENCE`, and adds the PT2 step for a double hybrid. `mp2` freezes the core of each atom
# (`FROZEN_CORE` orbitals); its count is part of the cache key.
const DFT_THREADS = (1, 4)
const DFT_CONVERGENCE = 1.0e-10
const FROZEN_CORE = Dict("water" => 1, "benzene" => 6, "o2" => 2)
const DFT_KERNELS = ("grid", "vxc_rks", "vxc_uks", "mp2", "scf_dft")
# The `DFT_KERNELS` and `GRADIENT_KERNELS`, whose QuantumEngine arms read the arguments `run_args` gives their rows.
const QE_DFT_ROW_KERNELS = ("grid", "vxc_rks", "vxc_uks", "mp2", "scf_dft", "g_nuc", "g_xc_rks", "g_xc_uks", "g_total")
const DOUBLE_HYBRIDS = ("b2plyp", "mpw2plyp", "dsd-pbep86")
const DFT_ROWS = (
    ("grid", "water", nothing, 1, nothing), ("grid", "water", nothing, 3, nothing),
    ("grid", "benzene", nothing, 1, nothing), ("grid", "benzene", nothing, 3, nothing),
    ("grid", "o2", nothing, 1, nothing), ("grid", "o2", nothing, 3, nothing),
    ("vxc_rks", "water", "lda", 1, nothing), ("vxc_rks", "water", "pbe", 1, nothing),
    ("vxc_rks", "water", "tpss", 1, nothing), ("vxc_rks", "benzene", "pbe", 1, nothing),
    ("vxc_uks", "o2", "pbe", 1, nothing),
    ("mp2", "water", nothing, nothing, "def2-svp-jkfit"), ("mp2", "benzene", nothing, nothing, "def2-svp-jkfit"),
    ("mp2", "o2", nothing, nothing, "def2-svp-jkfit"),
    ("scf_dft", "water", "pbe", 1, nothing), ("scf_dft", "water", "pbe0", 1, nothing),
    ("scf_dft", "water", "b3lyp", 1, nothing), ("scf_dft", "water", "b2plyp", 1, "def2-svp-jkfit"),
    ("scf_dft", "water", "tpss", 1, nothing),
    ("scf_dft", "benzene", "pbe", 1, nothing), ("scf_dft", "o2", "pbe", 1, nothing),
)

# The gradient groups (`--groups gradients`), one kernel each. `g_nuc` is the nuclear-repulsion
# gradient (1 thread). `g_xc_rks` and `g_xc_uks` are the exchange-correlation gradient at a fixed
# density from the core-guess orbitals both arms read from one file, as in `GRAD_GROUPS`: `P = 2
# C_occ C_occᵀ`, and for O2 (`GRADIENT_UKS_MULTIPLICITY`) `P_α` and `P_β` from the same orbitals
# filled `nocc + 1` and `nocc − 1` deep. O2's core-guess orbitals 7 and 8 are degenerate, so `P_β`
# fills one of a degenerate pair; the shared file makes it the same density in both arms. The
# oracle builds the grid inside each call. `g_total` is the whole gradient on a converged SCF
# (`GRADIENT_CONVERGENCE`, built untimed; RI rows on `GRADIENT_AUX`); its oracle line also holds
# the gradient's components and the peak resident memory of the process. Rows are (kernel, case,
# functional, grid level, ri); every row but `g_nuc` is timed at 1 and 4 threads. There is no
# benzene `g_total` row: every oracle path but RI-J runs the 4-center gradient, and one measured call
# on benzene/6-31G (RHF, release build) takes 659 s at 1 thread and 206 s at 4 threads. The RI-J
# path's per-call time on benzene is not measured.
const GRADIENT_KERNELS = ("g_nuc", "g_xc_rks", "g_xc_uks", "g_total")
const GRADIENT_THREADS = (1, 4)
const GRADIENT_CONVERGENCE = 1.0e-10
const GRADIENT_AUX = "def2-universal-jkfit"
const GRADIENT_UKS_MULTIPLICITY = 3
const GRADIENT_ROWS = (
    ("g_nuc", "water", nothing, nothing, nothing), ("g_nuc", "benzene", nothing, nothing, nothing),
    [("g_xc_rks", c, f, l, nothing) for c in ("water", "benzene") for f in ("pbe", "b3lyp") for l in (1, 3)]...,
    [("g_xc_uks", "o2", f, l, nothing) for f in ("pbe", "b3lyp") for l in (1, 3)]...,
    ("g_xc_rks", "water", "tpss", 1, nothing), ("g_total", "water", "tpss", 1, nothing),
    ("g_total", "water", nothing, nothing, nothing), ("g_total", "water", nothing, nothing, "rijk"),
    ("g_total", "o2", nothing, nothing, nothing), ("g_total", "water", "pbe", 1, nothing),
    ("g_total", "water", "pbe0", 1, nothing), ("g_total", "water", "b3lyp", 1, nothing),
    ("g_total", "water", "pbe", 1, "rij"), ("g_total", "o2", "pbe", 1, nothing),
)

# The geometry groups (`--groups geometry`), one kernel each, at 1 and 4 threads; `drive` times only the oracle arm
# (`drive --oracle-only`), `measure` the QuantumEngine arm. `opt_total` is the CLI's `optimize` (Cartesian BFGS, `runners/geom_opt.rs`)
# from the start geometry of the captures `h2_opt` (`h2`, RHF/STO-3G, the input's default
# `scf_convergence` 1e-6) and `water_pbe_631g_opt_1e10` (`water_opt`, PBE/6-31G, grid level 1,
# 1e-10); `neb_total` the CLI's `run neb` on H3 from `h3` to `h3_product` (the collinear endpoints of
# step 07a's Q10, RHF input at multiplicity 2, which the oracle runs unrestricted; 5 images, climbing
# image); `ts_total` the CLI's `run ts` on H3 from `h3_ts` (the climbing image of the
# `h3_neb_sto3g` capture) and `irc_total` its `run irc` from `h3_saddle` (the saddle of the `h3_ts_sto3g`
# capture), both UHF/STO-3G doublets; `lindh`, `ric_build` and `ric_backtransform` the Lindh inverse Hessian, the redundant
# internals with B⁺ and one back-transformation of a fixed step on water, benzene and tetraglycine
# (`geometry_qp/peptide.jl`); `constraint_step` the gradient projection and the constraint restore
# for the first n constraints of `CONSTRAINTS` (bonds as two 0-based atom indices, angles as three
# with the vertex in the middle). The harness (`bench/oracle_harness`) defines each kernel's call and
# its check. Rows are (kernel, case, settings); the settings enter the cache key and the arguments.
const GEOMETRY_KERNELS = ("opt_total", "neb_total", "ts_total", "irc_total", "lindh", "ric_build", "ric_backtransform", "constraint_step")
const GEOMETRY_THREADS = (1, 4)
const CONSTRAINTS = Dict(
    "water" => ["0,1", "0,2", "1,0,2"],
    "benzene" => ["0,1", "1,2", "2,3", "3,4", "4,5", "5,0", "0,6", "1,7", "2,8", "3,9", "4,10", "5,11"],
    "tetraglycine" => [
        "0,1", "1,2", "2,8", "8,9", "9,10", "10,15", "15,16", "16,17", "17,22", "0,1,2", "8,9,10", "15,16,17",
    ],
)
constraint_spec(case, n) = join(CONSTRAINTS[case][1:n], ';')
const GEOMETRY_ROWS = (
    ("opt_total", "h2", (; basis = "sto-3g", multiplicity = 1, scf_convergence = 1.0e-6)),
    ("opt_total", "water_opt", (; basis = "6-31g", functional = "pbe", grid_level = 1, multiplicity = 1, scf_convergence = 1.0e-10)),
    ("neb_total", "h3", (; basis = "sto-3g", multiplicity = 2, scf_convergence = 1.0e-6, product = "h3_product")),
    ("ts_total", "h3_ts", (; basis = "sto-3g", multiplicity = 2, scf_convergence = 1.0e-6)),
    ("irc_total", "h3_saddle", (; basis = "sto-3g", multiplicity = 2, scf_convergence = 1.0e-6)),
    [(k, c, (;)) for k in ("lindh", "ric_build", "ric_backtransform") for c in ("water", "benzene", "tetraglycine")]...,
    [("constraint_step", c, (; constraints = constraint_spec(c, n))) for (c, ns) in (("water", (1, 3)), ("benzene", (1, 3, 6, 12)), ("tetraglycine", (1, 3, 6, 12))) for n in ns]...,
)

# The runs of the geometry groups.
geometry_runs() = [gate_run(case, nothing, threads, (kernel,); dft = s) for (kernel, case, s) in GEOMETRY_ROWS for threads in GEOMETRY_THREADS]

# The vibrations groups (`--groups vibrations`), one kernel each; `drive` times only the oracle arm
# (`drive --oracle-only`). `hessian_total` is the oracle's central-difference Hessian
# (`compute_numerical_hessian`: 6N displaced SCFs at 1e-10 from the reference density, each with its
# gradient) on the converged SCF of the setup, as `run_frequency` hands it over; `freq_ir_total` adds
# the frequencies and the IR intensities (two SCFs per mode) as `run_spectroscopy` runs them. Their
# cases: H2 at the `h2_opt` final geometry (`h2_min`) and water at its RHF/STO-3G minimum
# (`water_min`, `Fixtures.water_rhf_sto3g_min()`) in RHF/STO-3G, and water in PBE/6-31G at grid level
# 1; each at 1 and 4 threads. There is no benzene row: the oracle's benzene/6-31G gradient takes
# 659 s per call at 1 thread and 206 s at 4 (`GRADIENT_ROWS`), so its Hessian of 72 gradients does
# not fit a timing window. `frequencies` is `calculate_frequencies` on a fixed Hessian of the case's
# size and `thermo` `calculate_thermodynamics` on fixed frequencies (the harness defines both), at
# 1 thread; on water the oracle takes the linear-rotor branch (`[case.water_rhf_sto3g_freq.defects]`
# in `test/oracle/references.toml`), so its thermo cell times that branch. Rows are (kernel, case,
# settings, thread counts); the settings enter the cache key and the arguments.
const VIBRATIONS_KERNELS = ("hessian_total", "freq_ir_total", "frequencies", "thermo")
const VIBRATIONS_CONVERGENCE = 1.0e-10
const VIBRATIONS_ROWS = (
    [
        (k, c, (; basis = "sto-3g", multiplicity = 1, scf_convergence = VIBRATIONS_CONVERGENCE), (1, 4))
            for (k, c) in (("hessian_total", "h2_min"), ("hessian_total", "water_min"), ("freq_ir_total", "water_min"))
    ]...,
    [
        (k, "water", (; basis = "6-31g", functional = "pbe", grid_level = 1, multiplicity = 1, scf_convergence = VIBRATIONS_CONVERGENCE), (1, 4))
            for k in ("hessian_total", "freq_ir_total")
    ]...,
    [("frequencies", c, (;), (1,)) for c in ("water", "benzene", "tetraglycine")]...,
    [("thermo", c, (;), (1,)) for c in ("water", "benzene")]...,
)

# The runs of the vibrations groups.
vibrations_runs() = [gate_run(case, nothing, threads, (kernel,); dft = s) for (kernel, case, s, ts) in VIBRATIONS_ROWS for threads in ts]

# The benzene RHF/6-31G `hessian_total` rows, timed on the QuantumEngine arm alone: the oracle has no cell for them.
# Its central-difference Hessian is 72 gradients, each after its own SCF, so 72 times the oracle's `g_total` call
# without the SCF (659.2 s at 1 thread, 206.0 s at 4, one release-build call recorded in `docs/src/reference-notes.md`) bounds its
# time from below. `derived_hessian_cells` reports that bound; it is not a gated cell.
const DERIVED_HESSIAN_SETTINGS = (; basis = "6-31g", multiplicity = 1, scf_convergence = VIBRATIONS_CONVERGENCE)
const DERIVED_HESSIAN_GRADIENT_S = Dict(1 => 659.2, 4 => 206.0)
const DERIVED_HESSIAN_GRADIENTS = 72
derived_hessian_runs() = [gate_run("benzene", nothing, t, ("hessian_total",); dft = DERIVED_HESSIAN_SETTINGS) for t in (1, 4)]
derived_hessian_run(run) = run.case == "benzene" && run.kernels == ("hessian_total",)

"""
    derived_hessian_cells(runs, qe_lines) -> Vector

The cells of the `derived_hessian_runs` among `runs` from QuantumEngine's lines `qe_lines[run]`: the pooled
median `t_qe_ns`, the oracle's derived lower bound `t_oracle_bound_ns` and `speedup_bound = t_oracle_bound_ns / t_qe_ns`,
the QuantumEngine peak resident memory; the oracle's memory is not recorded.
"""
function derived_hessian_cells(runs, qe_lines)
    table = []
    for run in runs
        qe = [l for l in qe_lines[run] if get(l, "kernel", "") == "hessian_total"]
        t_qe = pooled_median(qe)
        bound = DERIVED_HESSIAN_GRADIENTS * DERIVED_HESSIAN_GRADIENT_S[run.threads] * 1.0e9
        push!(
            table, (
                case = run.case, aux = nothing, kernel = "hessian_total", threads = run.threads, derived = true, gated = false, t_qe_ns = t_qe,
                t_oracle_bound_ns = bound, speedup = nothing, speedup_bound = bound / t_qe, samples_qe = sum(l -> length(l["samples_ns"]), qe),
                maxrss_qe_bytes = maximum(l -> l["maxrss_bytes"], qe), maxrss_oracle_bytes = nothing, check = first(qe)["check"], energy = first(qe)["energy"],
            ),
        )
    end
    return table
end

# The dynamics groups (`--groups dynamics`), one kernel each; `drive` times only the oracle arm. `md_total` is one
# `run_bomd` in RHF/STO-3G with drift removal, 0.5 fs: H2 at rest from ±0.75 bohr on z (`h2_stretched`) for 100 steps and water
# for 20 steps, at rest or thermostatted at 300 K with the relaxation time 20 fs, at 1 and 4 threads; its line
# holds every frame, and the 1-thread release lines are the `[md]` captures of `test/oracle/references.toml`. `vacf` and `vdos`
# are the velocity autocorrelation and its spectrum on the synthetic trajectory the harness defines, at 1 thread.
const DYNAMICS_KERNELS = ("md_total", "vacf", "vdos")
const DYNAMICS_CONVERGENCE = 1.0e-10
md_settings(thermostat, steps, temperature) = (;
    basis = "sto-3g", multiplicity = 1, scf_convergence = DYNAMICS_CONVERGENCE, md_thermostat = thermostat, md_steps = steps,
    md_temperature = temperature, md_tau = 20.0, md_dt = 0.5,
)
const DYNAMICS_ROWS = (
    ("md_total", "h2_stretched", md_settings("nve", 100, 0.0), (1, 4)), ("md_total", "water", md_settings("nve", 20, 0.0), (1, 4)),
    ("md_total", "water", md_settings("nhc", 20, 300.0), (1, 4)), ("md_total", "water", md_settings("berendsen", 20, 300.0), (1, 4)),
    ("vacf", "water", (; basis = "sto-3g"), (1,)), ("vdos", "water", (; basis = "sto-3g"), (1,)),
)
dynamics_runs() = [gate_run(case, nothing, threads, (kernel,); dft = s) for (kernel, case, s, ts) in DYNAMICS_ROWS for threads in ts]

# The solvation groups (`--groups solvation`); `drive` times only the oracle arm. The C-PCM is the oracle's default
# (ε 78.39, Bondi radii times 1.2, 110 points per sphere). `scf_pcm` is a whole RHF/6-31G SCF; `hessian_total` the
# central-difference Hessian of `VIBRATIONS_ROWS` with the C-PCM; the group of `pcm_setup`, `pcm_first`, `pcm_iter` and
# `g_pcm` works on the harness's guess density in 6-31G, in one process, so that the point integrals of the last two
# are computed once; `sasa` and `cds_gradient` are the oracle's SMD surface areas and the gradient of its surface term,
# at 1 thread. There is no benzene `scf_pcm` row: the gas-phase SCF takes 438 s at 1 thread (cached `scf_rhf`). Rows
# are (kernels, case, settings, thread counts).
const SOLVATION_KERNELS = ("scf_pcm", "pcm_setup", "pcm_first", "pcm_iter", "g_pcm", "sasa", "cds_gradient")
const SOLVATION_CONVERGENCE = 1.0e-10
const SOLVATION_ROWS = (
    (("sasa", "cds_gradient"), "water", (;), (1,)), (("sasa", "cds_gradient"), "benzene", (;), (1,)),
    (("scf_pcm",), "water", (; multiplicity = 1, scf_convergence = SOLVATION_CONVERGENCE), (1, 4)),
    (("pcm_setup", "pcm_first", "pcm_iter", "g_pcm"), "water", (;), (1, 4)),
    (("hessian_total",), "water_min", (; basis = "sto-3g", multiplicity = 1, scf_convergence = SOLVATION_CONVERGENCE, solvation = "pcm"), (1, 4)),
    (("pcm_setup", "pcm_first", "pcm_iter", "g_pcm"), "benzene", (;), (1, 4)),
)
solvation_runs() = [gate_run(case, nothing, threads, kernels; dft = s) for (kernels, case, s, ts) in SOLVATION_ROWS for threads in ts]

# The analysis groups (`--groups analysis`), one kernel each; `drive` times only the oracle arm. Every kernel but
# `homa` works on the RHF density of its case converged to `ANALYSIS_CONVERGENCE`, which the first run of a case writes to
# a file of the drive and the others read (`--density-file`): every build, thread count and kernel analyzes one
# density, and the peak memory of the later processes holds no SCF. Water is in 6-31G at the spacing 0.15 bohr, benzene
# and the S22 water dimer in STO-3G at 0.30. `cube_total` has 40³ points and `dual_total` the oracle's fixed spacing
# 0.20, so their settings hold no `resolution`. The rows run 4 threads first, for the shared SCF.
const ANALYSIS_KERNELS = ("cube_total", "density_grid", "qtaim_total", "aimqb_total", "elf_total", "nci_total", "igmh_total", "dual_total", "homa")
const ANALYSIS_CONVERGENCE = 1.0e-10
function analysis_settings(kernel, basis, resolution)
    s = (; basis, multiplicity = 1, scf_convergence = ANALYSIS_CONVERGENCE)
    return kernel in ("cube_total", "dual_total") ? s : merge(s, (; resolution))
end
const ANALYSIS_ROWS = (
    ("homa", "benzene", (; basis = "sto-3g"), (1,)),
    [
        (k, c, analysis_settings(k, b, h), (4, 1)) for (c, b, h, ks) in (
                ("water_dimer", "sto-3g", 0.3, ("igmh_total", "nci_total")),
                ("water", "6-31g", 0.15, ("density_grid", "cube_total", "elf_total", "dual_total", "igmh_total", "nci_total", "qtaim_total", "aimqb_total")),
                ("benzene", "sto-3g", 0.3, ("density_grid", "cube_total", "elf_total", "dual_total", "igmh_total", "nci_total", "qtaim_total", "aimqb_total")),
            ) for k in ks
    ]...,
)
analysis_runs() = [gate_run(case, nothing, threads, (kernel,); dft = s) for (kernel, case, s, ts) in ANALYSIS_ROWS for threads in ts]

# The correlation groups (`--groups correlation`); `drive` times only the oracle arm. Every kernel but `opt_total` starts from the
# case's Hartree-Fock result converged to `CORRELATION_CONVERGENCE`, untimed; the processes of a restricted case share one, as those
# of `ANALYSIS_ROWS` do. `drpa`, `bws2`, `ccsd_t_total` (CCSD and (T)), `ccsd_triples` (on synthetic amplitudes) and `ri_mo3` (the metric
# and the `oo`, `ov` and `vv` tensors) run in 6-31G with def2-SVP-JKFIT and the oracle's frozen core. The oracle's input runs dRPA on
# PBE0 orbitals; its cell takes the Hartree-Fock ones, whose energies carry no grid. `mp2_density` and `g_mp2`, which contains it, are
# the oracle's conventional all-electron MP2 gradient, and `opt_total` with `correlation = "mp2"` its MP2 optimization of H2 from
# 1.40 bohr, the one with `functional = "b2plyp"` its double-hybrid optimization from the same start. There is no benzene CCSD row: its serial loops would take about half an hour per run in STO-3G. Rows are
# (kernels, case, auxiliary set, settings).
const CORRELATION_KERNELS = ("drpa", "bws2", "ccsd_t_total", "ccsd_triples", "ri_mo3", "mp2_density", "g_mp2")
const CORRELATION_CONVERGENCE = 1.0e-10
const CORRELATION_AUX = "def2-svp-jkfit"
const CORRELATION_THREADS = (4, 1)
correlation_settings(basis; multiplicity = 1) = (; basis, multiplicity, scf_convergence = CORRELATION_CONVERGENCE)
const CORRELATION_ROWS = (
    (("opt_total",), "h2_140", nothing, merge(correlation_settings("6-31g"), (; correlation = "mp2"))),
    (("opt_total",), "h2_140", nothing, merge(correlation_settings("6-31g"), (; functional = "b2plyp", grid_level = 1))),
    (("mp2_density", "g_mp2"), "h2_140", nothing, correlation_settings("6-31g")),
    (("drpa",), "water", CORRELATION_AUX, correlation_settings("6-31g")), (("bws2",), "water", CORRELATION_AUX, correlation_settings("6-31g")),
    (("bws2",), "o2", CORRELATION_AUX, correlation_settings("6-31g"; multiplicity = 3)),
    [((k,), c, CORRELATION_AUX, correlation_settings("6-31g")) for c in ("water", "methane") for k in ("ri_mo3", "ccsd_triples", "ccsd_t_total")]...,
    (("drpa",), "benzene", CORRELATION_AUX, correlation_settings("6-31g")), (("bws2",), "benzene", CORRELATION_AUX, correlation_settings("6-31g")),
    (("mp2_density", "g_mp2"), "water", nothing, correlation_settings("sto-3g")),
)
correlation_runs() = [gate_run(case, aux, threads, kernels; dft = s) for (kernels, case, aux, s) in CORRELATION_ROWS for threads in CORRELATION_THREADS]

# The dispersion group (`--groups dispersion`): the oracle's D3 energy and gradient of a geometry with PBE's parameters, no SCF. The basis
# set serves the harness's setup only.
const DISPERSION_KERNELS = ("d3_energy", "d3_gradient")
const DISPERSION_THREADS = (4, 1)
dispersion_runs() = [gate_run(case, nothing, threads, DISPERSION_KERNELS; dft = (; basis = "sto-3g")) for case in ("benzene", "tetraglycine") for threads in DISPERSION_THREADS]

# The response groups (`--groups response`), one kernel each; `drive` times only the oracle arm. `tddft` is the excited-state solve on
# a converged SCF, 10 states, by the method `td`: `tda`, `rpa`, `spin_flip` or `triplet` (`solve_tddft_triplets`); the processes of a
# restricted case and functional share the SCF. `polarizability` is six SCFs in a field and `raman` twelve per mode, on the
# modes of the cached oracle Hessian of the same case and settings (`VIBRATIONS_ROWS`, release build, 1 thread), whose file hash is
# in the cache key. Rows are (kernel, case, settings).
const RESPONSE_KERNELS = ("tddft", "polarizability", "raman")
const RESPONSE_CONVERGENCE = 1.0e-10
function response_settings(basis; functional = nothing, multiplicity = 1, td = nothing)
    s = (; basis)
    isnothing(functional) || (s = merge(s, (; functional, grid_level = 1)))
    s = merge(s, (; multiplicity, scf_convergence = RESPONSE_CONVERGENCE))
    return isnothing(td) ? s : merge(s, (; td))
end
const RESPONSE_ROWS = (
    [("tddft", "water", response_settings("sto-3g"; functional = "lda", td)) for td in ("tda", "rpa")]...,
    [("tddft", "water", response_settings("6-31g"; functional = "pbe0", td)) for td in ("tda", "triplet")]...,
    [("tddft", "o2", response_settings("6-31g"; multiplicity = 3, td)) for td in ("spin_flip", "tda")]...,
    ("polarizability", "water", response_settings("6-31g")), ("polarizability", "water", response_settings("6-31g"; functional = "pbe")),
    ("raman", "water_min", response_settings("sto-3g")), ("raman", "water", response_settings("6-31g"; functional = "pbe")),
    ("tddft", "benzene", response_settings("sto-3g"; functional = "pbe0", td = "tda")),
)
const RESPONSE_THREADS = (4, 1)

# The Hessian of the cached release 1-thread `hessian_total` entry on `case` with the settings `s`, written to `dir`.
function cached_hessian_file(dir, case, s)
    run = only(r for r in vibrations_runs() if r.case == case && r.threads == 1 && only(r.kernels) == "hessian_total" && r.dft == s)
    key = oracle_cache_key("release", run, "hessian_total")
    entry = read_oracle_cache(oracle_cache_path(key), key)
    isnothing(entry) && error("bench: no cached oracle Hessian for the raman row of $case")
    path = joinpath(dir, "hessian_$(case)_$(run_basis(run)).txt")
    rows = only(l["hessian"] for l in entry["lines"] if haskey(l, "hessian"))
    write(path, join((join(r, ' ') for r in rows), '\n') * "\n")
    return path
end

function response_runs(dir)
    runs = []
    for (kernel, case, s) in RESPONSE_ROWS, threads in RESPONSE_THREADS
        dft = kernel == "raman" ? merge(s, (; hessian = cached_hessian_file(dir, case, s))) : s
        push!(runs, gate_run(case, nothing, threads, (kernel,); dft))
    end
    return runs
end

# The embedding groups (`--groups embedding`), every row at `EMBEDDING_CONVERGENCE`. `oniom_total` is one `run_oniom` per call on methanol
# (B3LYP on the model atoms 1 and 2, 0-based, HF on the whole molecule, grid level 1: three SCFs and gradients), `bsse_total` one
# `run_bsse_correction` on the water dimer (five SCFs). `scf_field`, `scf_charges` and `scf_hubbard` are `scf_rhf` on water with
# a field along z (au), the two point charges of the capture `water_rhf_631g_charges_1e10` (given in Å there, passed in bohr) and
# U = 4 eV on O in 6-31G*. Every row has a QuantumEngine arm, which `measure` times. Rows are (kernel, case, settings).
const EMBEDDING_KERNELS = ("oniom_total", "bsse_total", "scf_field", "scf_charges", "scf_hubbard")
const EMBEDDING_CONVERGENCE = 1.0e-10
const EMBEDDING_THREADS = (1, 4)
const EMBEDDING_CHARGES_ANGSTROM = ((-0.8, 1.6, 0.2, 0.1), (0.4, -0.3, 1.3, 0.8))
embedding_charges() = join((join(string.((q, (Units.ANGSTROM_TO_BOHR .* (x, y, z))...)), ',') for (q, x, y, z) in EMBEDDING_CHARGES_ANGSTROM), ';')
embedding_settings(basis; extra...) = (; basis, multiplicity = 1, scf_convergence = EMBEDDING_CONVERGENCE, extra...)
embedding_rows() = (
    ("oniom_total", "methanol", embedding_settings("6-31g"; grid_level = 1, oniom_high = "b3lyp", oniom_low = "rhf", oniom_model = "1,2")),
    ("bsse_total", "water_dimer", embedding_settings("6-31g"; fragments = "0,1,2;3,4,5")),
    ("scf_field", "water", embedding_settings("6-31g"; field = "0 0 0.01")),
    ("scf_charges", "water", embedding_settings("6-31g"; point_charges = embedding_charges())),
    ("scf_hubbard", "water", embedding_settings("6-31g_star"; hubbard = "O:4.0")),
)
embedding_runs() = [gate_run(case, nothing, threads, (kernel,); dft = s) for (kernel, case, s) in embedding_rows() for threads in EMBEDDING_THREADS]

# The orbital basis set of `run`: `basis` of its settings, 6-31G otherwise.
run_basis(run) = isnothing(run.dft) ? "6-31g" : get(run.dft, :basis, "6-31g")

# The kernels of the groups `drive` runs with `--oracle-only`; `measure` times them on their rows.
const NO_QE_ARM = (
    DFT_KERNELS..., GRADIENT_KERNELS..., GEOMETRY_KERNELS..., VIBRATIONS_KERNELS..., DYNAMICS_KERNELS..., SOLVATION_KERNELS..., ANALYSIS_KERNELS...,
    CORRELATION_KERNELS..., RESPONSE_KERNELS..., EMBEDDING_KERNELS..., DISPERSION_KERNELS...,
)

# The geometry runs `measure` times.
qe_geometry_runs() = geometry_runs()

# The solvation runs `measure` times: the rows of `QE_SOLVATION_KERNELS` and the solvated Hessian.
qe_solvation_runs() = [r for r in solvation_runs() if all(k -> k in QE_SOLVATION_KERNELS || k in QE_HESSIAN_KERNELS, r.kernels)]

# The embedding runs `measure` times: the rows of `QE_EMBEDDING_KERNELS`.
qe_embedding_runs() = [r for r in embedding_runs() if all(in(QE_EMBEDDING_KERNELS), r.kernels)]

# The QuantumEngine kernels that time the oracle kernels `ks` of a run: `opt_total` is timed by each
# of `OPT_VARIANTS`, the others by their own arm.
qe_kernels(ks) = String[k2 for k in ks for k2 in (haskey(WHOLE_VARIANTS, k) ? [v.kernel for v in WHOLE_VARIANTS[k]] : [k])]

"`true` for a group of a whole-run kernel (a key of `WHOLE_VARIANTS`)."
opt_run(run) = any(k -> haskey(WHOLE_VARIANTS, k), run.kernels)

"""
    opt_any_problem(run, kernel, qe) -> Union{Nothing, String}

The guard failure of the variant `kernel` on `run` from its QuantumEngine lines `qe`: `opt_total_bfgs_any`
takes `OPT_ANY_EVALUATIONS` evaluations in every call; `nothing` for a passing line set or another variant.
"""
function opt_any_problem(run, kernel, qe)
    (kernel == "opt_total_bfgs_any" && any(l -> l["evaluations"] != OPT_ANY_EVALUATIONS[run.case], qe)) || return nothing
    return "guard failure, no verdict for $(run.case) threads=$(run.threads) $kernel: evaluations $(unique(l["evaluations"] for l in qe)), expected $(OPT_ANY_EVALUATIONS[run.case])"
end

"""
    per_evaluation(run, row, qe) -> NamedTuple

For a `ts_total` or `irc_total` cell `row` with the QuantumEngine lines `qe`: the median Hessian time of a call, and for
`irc_total` the speed-up per evaluation, the oracle's time per path point over QuantumEngine's time without the Hessian per
evaluator call; empty for the other kernels.
"""
function per_evaluation(run, row, qe)
    k = only(run.kernels)
    k in ("ts_total", "irc_total") || return (;)
    h = sorted_median(sort!([l["hessian_ns"] for l in qe]))
    k == "ts_total" && return (; hessian_ns_qe = h)
    t_qe = (row.t_qe_ns - h) / first(qe)["evaluations"]
    return (; hessian_ns_qe = h, speedup_per_evaluation = row.t_oracle_ns / IRC_ORACLE_EVALUATIONS / t_qe)
end
# The evaluations of the oracle's `irc_total` run: the transition state and three points per direction.
const IRC_ORACLE_EVALUATIONS = 7

"""
    opt_cells(runs, qe_lines, oracle) -> (table, failed_guards)

The cells of the `opt_total` `runs`, one per run and `OPT_VARIANTS` kernel: the variant's lines are
compared with the oracle's `opt_total` lines as `cells` compares a kernel, and the row carries the
variant (`qe_variant`), whether it is `gated` and its `evaluations_qe`. The
variant `opt_total_bfgs_any` also needs `OPT_ANY_EVALUATIONS` evaluations in every QuantumEngine call.
"""
function opt_cells(runs, qe_lines, oracle)
    table = []
    failed_guards = String[]
    for run in runs, (; kernel, gated) in WHOLE_VARIANTS[only(run.kernels)]
        mine = [l for l in qe_lines[run] if !haskey(l, "kernel") || l["kernel"] == kernel]
        qe = [l for l in mine if haskey(l, "kernel")]
        problem = opt_any_problem(run, kernel, qe)
        if !isnothing(problem)
            println(stderr, problem)
            push!(failed_guards, problem)
            continue
        end
        relabeled = [haskey(l, "kernel") ? merge(l, Dict{String, Any}("kernel" => only(run.kernels))) : l for l in mine]
        t, f = cells([run], r -> r.kernels, Dict{Any, Any}(run => relabeled), oracle)
        union!(failed_guards, f)
        for row in t
            push!(table, merge(row, (; qe_variant = kernel, gated, evaluations_qe = get(first(qe), "evaluations", get(first(qe), "iterations", nothing)), per_evaluation(run, row, qe)...)))
        end
    end
    return table, failed_guards
end

const ROUNDS = 3
# Criterion, which times the oracle, takes at least 10 samples; both arms use 10. A kernel whose
# first and second (QuantumEngine) or first (oracle) call takes more than 2 s (`SLOW_NS`) has one sample
# instead, and its QuantumEngine arm runs in the first round only (`timed_again`).
const REPS = 10

const STATISTIC = "median of per-call times: t_QE pooled over $ROUNDS rounds of $REPS calls, the rounds run in one warm process per thread count (each group's call is preceded by a warm-up call); t_oracle over the $REPS calls of the cached process of the build with the lower median (each after a warm-up call); a kernel whose QuantumEngine first and second calls, or oracle first call, take more than $(SLOW_NS ÷ 10^9) s has one sample in that arm instead (QuantumEngine: the second call, first round only); samples_qe and samples_oracle give each cell's counts; speed-up = t_oracle / t_QE"

"""
    timed_again(kernels, lines) -> Vector

The kernels of `kernels` that a later round times: those without a line in `lines` holding a
single sample.
"""
timed_again(kernels, lines) =
    [k for k in kernels if !any(l -> get(l, "kernel", "") == k && length(l["samples_ns"]) == 1, lines)]

function needenv(name)
    v = get(ENV, name, "")
    isempty(v) && error("bench: $name is not set")
    return v
end

# The oracle reads basis files from `basis_sets/`, `../basis_sets/` or `../../basis_sets/` before
# QUANTUM_ENGINE_BASIS_DIR; its arms run in an empty directory where none of them exists.
function oracle_workdir()
    dir = mktempdir()
    for rel in ("basis_sets", joinpath("..", "basis_sets"), joinpath("..", "..", "basis_sets"))
        ispath(joinpath(dir, rel)) && error("bench: $(normpath(joinpath(dir, rel))) exists; the oracle would read it")
    end
    return dir
end

relclose(a, b, tol) = abs(a - b) <= tol * max(abs(a), abs(b))

"""
    ts_problems(kernel, ks) -> Vector{String}

The guard failures of the lines `ks` of `ts_total` or `irc_total`, every QuantumEngine line against every oracle line: the
energy of the end point or of the transition state (`TS_ENERGY_TOL`), and for a run from the exact Hessian (`start`) a
converged search, or a path of at least `IRC_ORACLE_EVALUATIONS` points that ends below the transition state on both sides.
That the oracle's end point is a first-order saddle of the exact Hessian and has QuantumEngine's energy there is tested
by the items "saddle: index threshold h3" and "saddle: h3 exact hessian".
"""
function ts_problems(kernel, ks)
    problems = String[]
    qe, oracle = [l for l in ks if l["arm"] == "qe"], [l for l in ks if l["arm"] != "qe"]
    for q in qe, o in oracle
        # The oracle's `check` of `irc_total` is the sum of its path energies; the transition state is the middle one.
        e_o = kernel == "ts_total" ? o["check"] : o["energies"][(end + 1) ÷ 2]
        d = q["check"] - e_o
        (kernel == "ts_total" ? d : abs(d)) <= TS_ENERGY_TOL ||
            push!(problems, "$kernel energy: qe $(q["check"]), oracle/$(o["build"]) $e_o, difference $d above $TS_ENERGY_TOL")
    end
    for q in qe
        q["start"] == "exact" || continue
        if kernel == "ts_total"
            q["reason"] == "converged" || push!(problems, "ts_total: the search from the exact Hessian ended with $(q["reason"])")
        else
            q["count"] >= IRC_ORACLE_EVALUATIONS && max(first(q["energies"]), last(q["energies"])) < q["check"] ||
                push!(problems, "irc_total: a path of $(q["count"]) points with the end energies $(first(q["energies"])) and $(last(q["energies"])), the transition state at $(q["check"])")
        end
    end
    return problems
end

# The signature and position of the bond, ring and cage points of a `qtaim_total` or `aimqb_total` line of either arm.
saddle_points(l) = haskey(l, "points") ? [(s, l["points"][(3k - 2):(3k)]) for (k, s) in enumerate(l["signatures"])] :
    [(c["signature"], c["position"]) for c in l["critical_points"] if c["signature"] > -3]
# Whether the lists hold the same points. Points of one arm are at least 0.01 bohr apart, so equal lengths and a partner
# within `CP_POSITION_TOL` for each point make the match one to one.
same_points(x, y) = length(x) == length(y) &&
    all(p -> any(q -> p[1] == q[1] && sqrt(sum(abs2, p[2] .- q[2])) <= CP_POSITION_TOL, y), x)

function guard_group(lines, case, nocc, threads; overridden = ())
    # The QuantumEngine arm runs the geometry and NEB kernels with one BLAS thread (`_arm`), the others with `threads`.
    qe_kernels_seen = [l["kernel"] for l in lines if haskey(l, "kernel") && l["arm"] == "qe"]
    expected_blas = !isempty(qe_kernels_seen) && all(k -> k in QE_GEOMETRY_KERNELS || k in QE_NEB_KERNELS || k in QE_TS_KERNELS || k in ("neb_total", "ts_total", "irc_total"), qe_kernels_seen) ? 1 : threads
    problems = String[]
    for l in lines
        if haskey(l, "nelec_check")
            relclose(l["nelec_check"], 2nocc, TOL_NELEC) ||
                push!(problems, "$(l["arm"])/$(l["build"]): nelec_check $(l["nelec_check"]), expected $(2nocc)")
            l["gap"] > GAP_MIN || push!(problems, "$(l["arm"])/$(l["build"]): gap $(l["gap"]) Ha at nocc $nocc")
            if l["arm"] == "qe"
                l["julia_threads"] == threads && l["blas_threads"] == expected_blas ||
                    push!(problems, "qe: julia_threads $(l["julia_threads"]), blas_threads $(l["blas_threads"]), threads $threads, expected blas_threads $expected_blas")
            else
                l["rayon_threads"] == threads ||
                    push!(problems, "oracle/$(l["build"]): rayon_threads $(l["rayon_threads"]), threads $threads")
            end
        end
    end
    rows = [l for l in lines if haskey(l, "kernel")]
    for kernel in unique(l["kernel"] for l in rows)
        ks = [l for l in rows if l["kernel"] == kernel]
        if kernel in ("ts_total", "irc_total")
            append!(problems, ts_problems(kernel, ks))
            continue
        end
        ref = first(ks)
        for l in ks[2:end]
            # `opt_total`: the arms' optimizers take different steps; their final energies agree within
            # `OPT_ENERGY_TOL`.
            if kernel == "opt_total"
                abs(l["check"] - ref["check"]) <= OPT_ENERGY_TOL || push!(
                    problems,
                    "opt_total energy: $(ref["arm"])/$(ref["build"]) $(ref["check"]), $(l["arm"])/$(l["build"]) $(l["check"]), difference above $OPT_ENERGY_TOL",
                )
                continue
            end
            if kernel == "md_total"
                l["count"] == ref["count"] || push!(problems, "md_total count: $(ref["count"]) against $(l["count"]) frames")
                # Both arms evaluate one geometry more than the oracle stores.
                get(l, "evaluations", l["count"] + 1) == l["count"] + 1 || push!(problems, "md_total: $(l["evaluations"]) evaluations for $(l["count"]) frames")
                abs(l["check"] - ref["check"]) <= MD_ENERGY_TOL || push!(
                    problems,
                    "md_total last energy: $(ref["arm"])/$(ref["build"]) $(ref["check"]), $(l["arm"])/$(l["build"]) $(l["check"]), difference above $MD_ENERGY_TOL",
                )
                continue
            end
            if haskey(DRIVER_ENERGY_GAP, kernel)
                gap, tol = DRIVER_ENERGY_GAP[kernel]
                with_gap(line) = line["check"] + (line["arm"] == "qe" ? gap : 0.0)
                abs(with_gap(l) - with_gap(ref)) <= tol || push!(
                    problems,
                    "$kernel energy: $(ref["arm"])/$(ref["build"]) $(ref["check"]), $(l["arm"])/$(l["build"]) $(l["check"]), not the recorded gap $gap within $tol",
                )
                continue
            end
            if kernel in ("qtaim_total", "aimqb_total")
                # The oracle's list lacks attractors at nuclei, so only the other points are compared.
                x, y = saddle_points(ref), saddle_points(l)
                same_points(x, y) || push!(
                    problems, "$kernel: $(ref["arm"])/$(ref["build"]) has $(length(x)) bond, ring and cage points, $(l["arm"])/$(l["build"]) $(length(y)), or their kinds or positions differ",
                )
                relclose(l["check"], ref["check"], TOL_CHECK) ||
                    push!(problems, "$kernel electrons: $(ref["arm"])/$(ref["build"]) $(ref["check"]), $(l["arm"])/$(l["build"]) $(l["check"])")
                continue
            end
            if kernel == "neb_total"
                l["count"] == ref["count"] || push!(problems, "neb_total count: $(ref["count"]) against $(l["count"]) images")
                abs(l["check"] - ref["check"]) <= NEB_ENERGY_TOL || push!(
                    problems,
                    "neb_total energy sum: $(ref["arm"])/$(ref["build"]) $(ref["check"]), $(l["arm"])/$(l["build"]) $(l["check"]), difference above $NEB_ENERGY_TOL",
                )
                continue
            end
            l["count"] == ref["count"] || push!(
                problems,
                "$kernel count: $(ref["arm"])/$(ref["build"]) $(ref["count"]), $(l["arm"])/$(l["build"]) $(l["count"]), difference $(l["count"] - ref["count"])",
            )
            if kernel in QE_HESSIAN_KERNELS
                tol = kernel == "hessian_total" ? HESSIAN_CHECK_TOL : IR_CHECK_TOL
                relclose(l["check"], ref["check"], tol) || push!(
                    problems,
                    "$kernel check: $(ref["arm"])/$(ref["build"]) $(ref["check"]), $(l["arm"])/$(l["build"]) $(l["check"]), difference above the relative $tol",
                )
                continue
            end
            # A kernel timed against an oracle stand-in has no oracle `check` of its own: its energy is
            # checked by its whole-SCF guard (`whole_scf_guard`) alone.
            # An override row's `check` is guarded by `override_guard` against its reference value.
            ((kernel, l["aux"], case) in ORACLE_DEFECT_CHECKS || haskey(ORACLE_STAND_IN, kernel) || kernel in overridden) && continue
            for key in ("check", "check_j", "check_k")
                haskey(ref, key) || continue
                relclose(l[key], ref[key], kernel == "cube_total" ? TOL_CUBE : kernel == "elf_total" ? TOL_ELF : kernel == "nci_total" ? TOL_NCI : TOL_CHECK) || push!(
                    problems,
                    "$kernel $key: $(ref["arm"])/$(ref["build"]) $(ref[key]), $(l["arm"])/$(l["build"]) $(l[key])",
                )
            end
        end
    end
    return problems
end

# The oracle's timings depend only on the oracle code its timed call reaches, its build, the machine
# and the inputs, so each oracle kernel is timed once per key and its JSON lines are kept in
# `ORACLE_CACHE_DIR`, one file per kernel; later drives reuse them and rerun only the QuantumEngine
# arm. The key holds `oracle_commit`, the commit whose timing of the kernel stands
# (`kernel_oracle_commit`), the build, the CPU model, the arguments, the kernel, and the git object
# hashes of every input file the harness reads. A whole-SCF kernel's key also holds its SCF settings
# (`scf`: reference, multiplicity, scf_convergence), and an open-shell case's key its (α, β) occupied
# counts (`occupied`); the other keys have neither field. Each entry records the git object hash of
# the harness binary that timed it and the toolchain.
const ORACLE_CACHE_DIR = joinpath(RESULTS_DIR, "oracle_cache")

# The oracle commits whose timings the cache holds.
const ORACLE_BE9ED6B = "be9ed6baac193ca15f1fc5faeafd7db4eb44d984"
const ORACLE_8871D5F = "8871d5f15a937a6a950df38dfbbd979ca714d9a9"

# The kernels whose timed oracle call reaches no function that changed from be9ed6b to 8871d5f1
# (`git diff be9ed6b 8871d5f1 -- src` of the oracle): their be9ed6b timings stand. Every other
# kernel's call reaches the changed Boys function (`integrals/boys.rs`), the changed ERI quartet
# (`integrals/eri/eri_contracted.rs`) or the changed DDAPC fit (`scf/population.rs`).
const UNCHANGED_SINCE_BE9ED6B = (
    "overlap", "kinetic", "h_overlap", "h_kinetic", "g_pulay", "ri_j", "ri_j_direct",
    "orthogonalizer", "eigen", "roothaan_x", "roothaan", "density", "diis", "level_shift", "gwh",
)

"""
    kernel_oracle_commit(kernel) -> String

The oracle commit whose timing of `kernel` stands: the last pinned commit that changed a function
the kernel's timed oracle call reaches.
"""
kernel_oracle_commit(kernel) = kernel in UNCHANGED_SINCE_BE9ED6B ? ORACLE_BE9ED6B : ORACLE_8871D5F

git_hash(path) = readchomp(`git hash-object --no-filters $path`)

"""
    gate_run(case, aux, threads, kernels; orb = "", scf = nothing)

One group of the gate: the harness and the QuantumEngine arm each run `kernels` on `case` in one
process. `orb` is the orbitals file both arms read (`""` for none); `scf` is `nothing` or the SCF
settings `(; reference, multiplicity, scf_convergence)` of a whole-SCF group.
"""
gate_run(case, aux, threads, kernels; orb = "", scf = nothing, dft = nothing) =
    (; case, aux, threads, kernels = Tuple(kernels), orb, scf, dft)

# A whole-SCF row, guarded by `whole_scf_guard`. The DFT rows also carry SCF settings, of the
# density their kernel starts from.
whole_scf_run(run) = !isnothing(run.scf) && only(run.kernels) in SCF_KERNELS

# The rows whose peak resident memory both arms report: the whole-SCF rows, the whole gradient and the whole runs.
rss_row(run) = whole_scf_run(run) || any(k -> k in ("g_total", "opt_total", "neb_total", "ts_total", "irc_total", "hessian_total", "freq_ir_total", "scf_pcm") || (endswith(k, "_total") && k in (DYNAMICS_KERNELS..., ANALYSIS_KERNELS..., CORRELATION_KERNELS..., EMBEDDING_KERNELS...)), run.kernels)

scf_settings(case, kernel) =
    (
    reference = kernel == "scf_uhf" ? "uhf" : kernel == "scf_rohf" ? "rohf" : kernel == "scf_roks" ? "roks" : "rhf",
    multiplicity = MULTIPLICITY[case],
    scf_convergence = SCF_CONVERGENCE,
)

function oracle_cache_key(build, run, kernel)
    basis = needenv("QUANTUM_ENGINE_BASIS_DIR")
    (; case, aux, threads, orb, scf) = run
    basis_file = "$(run_basis(run)).gbs"
    files = aux === nothing ? [basis_file] : [basis_file, "$aux.gbs"]
    key = (
        oracle_commit = kernel_oracle_commit(kernel), build, cpu = cpu_model(), case, aux, threads,
        kernel, nocc = NOCC[case], reps = REPS, xyz = git_hash(case_path(case)),
        basis = [git_hash(joinpath(basis, f)) for f in files], orbitals = isempty(orb) ? "" : get(() -> git_hash(orb), ORBITALS_KEYS, case),
    )
    scf === nothing || (key = merge(key, (; scf)))
    run.dft === nothing || (key = merge(key, (; run.dft...)))
    !isnothing(run.dft) && haskey(run.dft, :hessian) && (key = merge(key, (; hessian = git_hash(run.dft.hessian))))
    haskey(OCCUPIED, case) && (key = merge(key, (; occupied = OCCUPIED[case])))
    !isnothing(run.dft) && haskey(run.dft, :product) && (key = merge(key, (; product_xyz = git_hash(case_path(run.dft.product)))))
    return key
end

function oracle_cache_path(key)
    id = readchomp(pipeline(`git hash-object --stdin`; stdin = IOBuffer(json_line(key))))
    return joinpath(ORACLE_CACHE_DIR, "$id.json")
end

# The cached entry at `path`, or `nothing`; throws if the file's key differs from `key`.
function read_oracle_cache(path, key)
    isfile(path) || return nothing
    entry = to_julia(parse_json_value(read(path, String)))
    entry["key"] == to_julia(parse_json_value(json_line(key))) ||
        error("bench: $path holds another key")
    return entry
end

# The runs of the integral groups. The gradient groups' orbitals files are written to `orbdir`
# (QE's core-guess orbitals; the same inputs give the same file, so the same cache key).
function integral_runs(orbdir)
    runs = []
    for case in CASES, (auxkind, threads, kernels) in GROUPS
        for aux in (auxkind === nothing ? (nothing,) : AUX)
            push!(runs, gate_run(case, aux, threads, kernels))
        end
    end
    for (case, threads, kernels) in (MO_GROUPS..., NUCLEAR_HESSIAN_GROUPS...)
        push!(runs, gate_run(case, nothing, threads, kernels))
    end
    for case in CASES
        mol = case_molecule(case)
        orb = write_orbitals(joinpath(orbdir, "$case.txt"), core_guess(build_basis(mol, "6-31g"), mol, NOCC[case]).C)
        for (cases, auxkind, threads, kernels) in GRAD_GROUPS
            case in cases || continue
            for aux in (auxkind === nothing ? (nothing,) : AUX)
                push!(runs, gate_run(case, aux, threads, kernels; orb))
            end
        end
    end
    return runs
end

function scf_runs()
    runs = []
    for case in CASES, threads in SCF_THREADS
        push!(runs, gate_run(case, nothing, threads, SCF_STEP_KERNELS))
    end
    for (case, aux, kernel) in WHOLE_SCF_ROWS, threads in SCF_THREADS
        push!(runs, gate_run(case, aux, threads, (kernel,); scf = scf_settings(case, kernel)))
    end
    return runs
end

"""
    qe_only_runs() -> Vector

The groups of `QE_ONLY_ROWS`, one per row at each of `SCF_THREADS`. `drive` never runs them (the
oracle has no arm for them); `measure` times them.
"""
function qe_only_runs()
    return [
        gate_run(case, nothing, threads, (kernel,); scf = scf_settings(case, kernel)) for
            (case, kernel) in QE_ONLY_ROWS for threads in SCF_THREADS
    ]
end

"`true` for a group of `QE_ONLY_ROWS`."
qe_only(run) = !isnothing(run.scf) && (run.case, only(run.kernels)) in QE_ONLY_ROWS

"""
    qe_only_guard(run, qe_rows) -> Vector{String}

The problems of the guard of the QE-only row `run`: an unrestricted or restricted row's `check`
(its energy) must be within `SCF_CONVERGENCE` of its recorded energy `QE_ONLY_ENERGY`, a
restricted open-shell row's not below its case's unrestricted energy `ROHF_ABOVE` (`ROKS_ABOVE` for
`scf_roks`, which also has a recorded energy) by more than `ROHF_ABOVE_TOL`.
"""
function qe_only_guard(run, qe_rows)
    kernel = only(run.kernels)
    problems = String[]
    for l in qe_rows
        if kernel == "scf_rohf"
            e_uhf = ROHF_ABOVE[run.case]
            l["check"] >= e_uhf - ROHF_ABOVE_TOL ||
                push!(problems, "$(run.case) $kernel: energy $(l["check"]) below the unrestricted energy $e_uhf by more than $ROHF_ABOVE_TOL")
        else
            e = QE_ONLY_ENERGY[(run.case, kernel)]
            abs(l["check"] - e) <= SCF_CONVERGENCE ||
                push!(problems, "$(run.case) $kernel: energy $(l["check"]) differs from the recorded energy $e by more than $SCF_CONVERGENCE")
        end
        if kernel == "scf_roks"
            e_uks = ROKS_ABOVE[run.case]
            l["check"] >= e_uks - ROHF_ABOVE_TOL ||
                push!(problems, "$(run.case) $kernel: energy $(l["check"]) below the unrestricted energy $e_uks by more than $ROHF_ABOVE_TOL")
        end
    end
    return problems
end

"""
    qe_only_cells(runs, qe_lines) -> (table, failed_guards)

The cells of the QE-only `runs` from QuantumEngine's lines `qe_lines[run]` (every round): the
pooled median of the per-call times `t_qe_ns`, the iteration count, `ns_per_iteration`, and for an
`scf_rohf` run `vs_uhf`, its `ns_per_iteration` over that of the `scf_uhf` run of the same case and
threads among the keys of `qe_lines` (`nothing` without one; the oracle's `o2` UHF group is such a
run, on its own J/K path). The oracle fields are `nothing`. A run whose guard fails has no cell and
is listed in `failed_guards`.
"""
function qe_only_cells(runs, qe_lines)
    table = []
    failed_guards = String[]
    for run in runs
        kernel = only(run.kernels)
        qe = [l for l in qe_lines[run] if get(l, "kernel", "") == kernel]
        problems = qe_only_guard(run, qe)
        if !isempty(problems)
            msg = "guard failure, no verdict for $(run.case) threads=$(run.threads) $kernel:\n  " * join(problems, "\n  ")
            println(stderr, msg)
            push!(failed_guards, msg)
            continue
        end
        iterations = only(unique(l["iterations"] for l in qe))
        t_qe = pooled_median(qe)
        row = (
            case = run.case, aux = nothing, kernel, threads = run.threads, t_qe_ns = t_qe, t_oracle_ns = nothing, speedup = nothing,
            iterations, ns_per_iteration = t_qe / iterations, vs_uhf = nothing, jk = first(qe)["jk"],
            samples_qe = sum(l -> length(l["samples_ns"]), qe), maxrss_qe_bytes = maximum(l -> l["maxrss_bytes"], qe),
        )
        push!(table, row)
    end
    for (i, row) in enumerate(table)
        row.kernel == "scf_rohf" || continue
        uhf = [r for r in keys(qe_lines) if r.case == row.case && r.threads == row.threads && only(r.kernels) == "scf_uhf"]
        isempty(uhf) && continue
        ls = [l for l in qe_lines[only(uhf)] if get(l, "kernel", "") == "scf_uhf"]
        ns_uhf = pooled_median(ls) / only(unique(l["iterations"] for l in ls))
        table[i] = merge(row, (; vs_uhf = row.ns_per_iteration / ns_uhf))
    end
    return table, failed_guards
end

# The SCF settings of a DFT or MP2 group: `reference` is `rhf`/`uhf` for `mp2` and `rks`/`uks` for
# the Kohn-Sham kernels.
function dft_scf_settings(case, kernel)
    open = MULTIPLICITY[case] > 1
    reference = kernel == "mp2" ? (open ? "uhf" : "rhf") : (open ? "uks" : "rks")
    convergence = kernel == "scf_dft" ? SCF_CONVERGENCE : DFT_CONVERGENCE
    return (; reference, multiplicity = MULTIPLICITY[case], scf_convergence = convergence)
end

# The runs of the DFT groups. `dft` holds the settings of the key and of the harness arguments:
# `functional` and `grid_level` where the kernel takes them, `frozen` for `mp2` and the double hybrids.
function dft_runs()
    runs = []
    for (kernel, case, functional, level, aux) in DFT_ROWS, threads in DFT_THREADS
        dft = (;)
        functional === nothing || (dft = merge(dft, (; functional)))
        level === nothing || (dft = merge(dft, (; grid_level = level)))
        (kernel == "mp2" || functional in DOUBLE_HYBRIDS) && (dft = merge(dft, (; frozen = FROZEN_CORE[case])))
        scf = kernel == "grid" ? nothing : dft_scf_settings(case, kernel)
        push!(runs, gate_run(case, aux, threads, (kernel,); scf, dft))
    end
    return runs
end

# The runs of the gradient groups. The orbitals files of the fixed-density XC rows are written to
# `orbdir` (QE's core-guess orbitals, as in `integral_runs`). `dft` holds `functional` and
# `grid_level` where the row has them, `ri` for an RI row and `multiplicity` for `g_xc_uks`.
function gradient_runs(orbdir)
    runs = []
    for (kernel, case, functional, level, ri) in GRADIENT_ROWS
        orb = ""
        if kernel in ("g_xc_rks", "g_xc_uks")
            mol = case_molecule(case)
            orb = write_orbitals(joinpath(orbdir, "$case.txt"), core_guess(build_basis(mol, "6-31g"), mol, NOCC[case]).C)
        end
        dft = (;)
        isnothing(functional) || (dft = merge(dft, (; functional)))
        isnothing(level) || (dft = merge(dft, (; grid_level = level)))
        isnothing(ri) || (dft = merge(dft, (; ri)))
        kernel == "g_xc_uks" && (dft = merge(dft, (; multiplicity = GRADIENT_UKS_MULTIPLICITY)))
        scf = nothing
        if kernel == "g_total"
            open = MULTIPLICITY[case] > 1
            reference = isnothing(functional) ? (open ? "uhf" : "rhf") : (open ? "uks" : "rks")
            scf = (; reference, multiplicity = MULTIPLICITY[case], scf_convergence = GRADIENT_CONVERGENCE)
        end
        aux = isnothing(ri) ? nothing : GRADIENT_AUX
        for threads in (kernel == "g_nuc" ? (1,) : GRADIENT_THREADS)
            push!(runs, gate_run(case, aux, threads, (kernel,); orb, scf, dft))
        end
    end
    return runs
end

# The arguments both arms take for `run`, other than the kernels and the build.
function run_args(run)
    a = ["--threads", string(run.threads), "--nocc", string(NOCC[run.case]), "--reps", string(REPS)]
    run.aux === nothing || append!(a, ["--aux", run.aux])
    isempty(run.orb) || append!(a, ["--orbitals", run.orb])
    qe_only(run) && append!(a, ["--jk", "packed"])
    isnothing(run.scf) ||
        append!(a, ["--multiplicity", string(run.scf.multiplicity), "--scf-convergence", string(run.scf.scf_convergence)])
    if run.dft !== nothing
        haskey(run.dft, :functional) && append!(a, ["--method", run.dft.functional])
        haskey(run.dft, :grid_level) && append!(a, ["--grid-level", string(run.dft.grid_level)])
        haskey(run.dft, :ri) && append!(a, ["--ri", run.dft.ri])
        haskey(run.dft, :multiplicity) && append!(a, ["--multiplicity", string(run.dft.multiplicity)])
        haskey(run.dft, :scf_convergence) && append!(a, ["--scf-convergence", string(run.dft.scf_convergence)])
        haskey(run.dft, :product) && append!(a, ["--product", case_path(run.dft.product)])
        haskey(run.dft, :constraints) && append!(a, ["--constraints", run.dft.constraints])
        haskey(run.dft, :solvation) && append!(a, ["--solvation", run.dft.solvation])
        haskey(run.dft, :td) && append!(a, ["--td", run.dft.td])
        haskey(run.dft, :hessian) && append!(a, ["--hessian", run.dft.hessian])
        haskey(run.dft, :correlation) && append!(a, ["--correlation", run.dft.correlation])
        for k in (:field, :point_charges, :hubbard, :oniom_high, :oniom_low, :oniom_model, :fragments)
            haskey(run.dft, k) && append!(a, ["--" * replace(string(k), '_' => '-'), run.dft[k]])
        end
        haskey(run.dft, :resolution) && append!(a, ["--resolution", string(run.dft.resolution)])
        for k in (:md_thermostat, :md_steps, :md_temperature, :md_tau, :md_dt)
            haskey(run.dft, k) && append!(a, ["--" * replace(string(k), '_' => '-'), string(run.dft[k])])
        end
    end
    return a
end

# The arguments of the QuantumEngine arm alone: `run_args`, the basis set of the row's settings, and for a row whose override entry has
# `qe_cutoff = "default"` or `qe_scf = "converged"` the matching `--relative-cutoff` and `--scf-stop`.
function qe_args(run)
    a = run_args(run)
    isnothing(run.dft) || !haskey(run.dft, :basis) || append!(a, ["--basis", run.dft.basis])
    entry = override_for(run, first(run.kernels))
    isnothing(entry) && return a
    get(entry, "qe_cutoff", "") == "default" && append!(a, ["--relative-cutoff", "default"])
    get(entry, "qe_scf", "") == "converged" && append!(a, ["--scf-stop", "converged"])
    return a
end

"""
    qe_batch_lines(jobs, env) -> Dict

The QuantumEngine arm's lines for `jobs`, a vector of `(run, kernels)`: one `arm-batch` process per
thread count runs `ROUNDS` rounds of every job of that thread count (`arm_batch`), the jobs in the
order given within each round. The result maps each run to its lines, every round in order.
"""
function qe_batch_lines(jobs, env)
    lines = Dict{Any, Vector{Dict{String, Any}}}(run => Dict{String, Any}[] for (run, _) in jobs)
    for threads in sort!(unique([run.threads for (run, _) in jobs]))
        mine = [(run, ks) for (run, ks) in jobs if run.threads == threads && !isempty(ks)]
        isempty(mine) && continue
        path = joinpath(mktempdir(), "jobs.tsv")
        open(path, "w") do io
            for (run, ks) in mine
                println(io, join(["--case", run.case, "--kernels", join(ks, ','), qe_args(run)...], '\t'))
            end
        end
        cmd = setenv(`$(julia_cmd(BENCH_DIR, threads)) $(@__FILE__) arm-batch --rounds $ROUNDS --jobs $path`, env)
        j = 0
        for l in json_lines(cmd)
            haskey(l, "batch_job") ? (j = l["batch_job"]) : push!(lines[mine[j][1]], l)
        end
    end
    return lines
end

# The converged results the runs of this process share, one file per case, basis set and functional (`ANALYSIS_ROWS`,
# `CORRELATION_ROWS`, `RESPONSE_ROWS`); an unrestricted result is not shared.
const DENSITY_DIR = Ref("")
function density_args(run)
    any(k -> k in (ANALYSIS_KERNELS..., CORRELATION_KERNELS..., "tddft") && k != "homa", run.kernels) || return String[]
    run.dft.multiplicity == 1 || return String[]
    isempty(DENSITY_DIR[]) && (DENSITY_DIR[] = mktempdir())
    return ["--density-file", joinpath(DENSITY_DIR[], "$(run.case)_$(run_basis(run))_$(get(run.dft, :functional, "hf")).chk")]
end

# The harness command line of `kernels` on `run`, under `timeout` with the limit `timeout_s` in seconds (0 for none) unless
# that is `nothing`.
function harness_cmd(binary, run, kernels, build; timeout_s = nothing, dir = "", env = nothing)
    limit = isnothing(timeout_s) ? `` : `timeout $timeout_s`
    return Cmd(
        `$limit $binary --xyz $(case_path(run.case)) --basis $(run_basis(run)) --kernels $(join(kernels, ',')) $(run_args(run)) $(density_args(run)) --build $build`;
        dir, env,
    )
end

# Runs one oracle build of the kernels of `oracle_run(run)` that `c` holds no entry for, writes one
# cache entry per kernel (the process's lines without a kernel, then the kernel's line, and the
# process's peak resident set size) and returns `c` with every entry read back; an entry another row
# of the same oracle run has written meanwhile is kept as it is. The kernels are timed in one process
# per oracle commit, each by the binary of `harness` built on the commit whose timing of the kernel
# stands (`kernel_oracle_commit`); a kernel whose commit has no binary of `build` throws.
function run_oracle_arm(run, build, harness, c, env, meta; timeout_s = 0)
    parts = [(; p.kernel, p.key, p.path, entry = read_oracle_cache(p.path, p.key)) for p in c.parts]
    todo = [p.kernel for p in parts if p.entry === nothing]
    isempty(todo) && return oracle_group(parts)
    batches = oracle_batches(todo, build, harness)
    run = oracle_run(run)
    mkpath(ORACLE_CACHE_DIR)
    # On Linux a process takes over the `ru_maxrss` of the one that starts it. `timeout`, which forks the harness, stands
    # between it and this process, whose peak the harness would otherwise report as its own.
    limit = Sys.islinux() || timeout_s > 0 ? timeout_s : nothing
    for (commit, binary, kernels) in batches
        hash = git_hash(binary)
        cmd = harness_cmd(binary, run, kernels, build; timeout_s = limit, dir = oracle_workdir(), env)
        started = Libc.strftime("%Y-%m-%dT%H:%M:%S%z", time())
        lines, maxrss = json_lines_maxrss(cmd)
        git_hash(binary) == hash || error("bench: $binary changed during the drive")
        header = [l for l in lines if !haskey(l, "kernel")]
        for p in parts
            p.kernel in kernels || continue
            p.key.oracle_commit == commit || error("bench: the cache key of $(p.kernel) names $(p.key.oracle_commit), the binary $commit")
            entry = Dict{String, Any}(
                "key" => p.key, "measured" => started, "harness" => hash, "toolchain" => meta.rustc,
                "lock" => meta.lock, "maxrss_bytes" => maxrss,
                "lines" => [header; [l for l in lines if get(l, "kernel", "") == p.kernel]],
            )
            open(io -> (write_json(io, entry); println(io)), p.path, "w")
        end
    end
    return oracle_group([(; p.kernel, p.key, p.path, entry = read_oracle_cache(p.path, p.key)) for p in parts])
end

"""
    oracle_batches(kernels, build, harness) -> Vector{Tuple{String,String,Vector{String}}}

`kernels` split by the oracle commit whose timing of each stands (`kernel_oracle_commit`), as
`(commit, binary, kernels)` with the `build` binary of `harness` built on that commit. Throws,
naming the kernels, when `harness` has no such binary.
"""
function oracle_batches(kernels, build, harness)
    batches = Tuple{String, String, Vector{String}}[]
    for commit in unique(kernel_oracle_commit.(kernels))
        ks = [k for k in kernels if kernel_oracle_commit(k) == commit]
        binary = get(harness, (commit, build), nothing)
        binary === nothing &&
            error("bench: the oracle timing of $(join(ks, ',')) stands at $commit; no $build harness binary is built on it (set $(harness_env(build, commit)))")
        push!(batches, (commit, binary, ks))
    end
    return batches
end

"""
    json_lines_maxrss(cmd) -> (lines, maxrss_bytes)

The JSON lines of the harness run `cmd`, and the process's peak resident set size in bytes from
its last line, `{"peak_rss_bytes": n}` (`getrusage` of the harness process after its last kernel),
which is not among `lines`. `cmd`'s stderr is passed on to `stderr`. With QE_ORACLE_RAW_LOG set, each JSON
line is appended to that file as soon as the process prints it.
"""
function json_lines_maxrss(cmd::Cmd)
    raw = get(ENV, "QE_ORACLE_RAW_LOG", "")
    text = String[]
    open(cmd) do io
        for l in eachline(io)
            startswith(l, '{') || continue
            push!(text, l)
            isempty(raw) || open(f -> println(f, l), raw, "a")
        end
    end
    lines = [to_julia(parse_json_value(l)) for l in text]
    (isempty(lines) || keys(last(lines)) != Set(["peak_rss_bytes"])) &&
        error("bench: the last line of $cmd is not its peak resident set size")
    return lines[1:(end - 1)], last(lines)["peak_rss_bytes"]
end

# The oracle arm of one group and build from its kernels' cache entries `parts`: `entry` merges
# their lines, or is `nothing` while one is missing.
function oracle_group(parts)
    entry = any(p -> p.entry === nothing, parts) ? nothing :
        Dict{String, Any}("lines" => reduce(vcat, [p.entry["lines"] for p in parts]))
    return (; parts, entry)
end

const BUILDS = ("release", "native")

# The environment variable naming the `build` harness binary built on `commit`.
harness_env(build, commit) = "QUANTUM_ENGINE_ORACLE_HARNESS_$(uppercase(build))_$(commit[1:7])"

"""
    harness_binaries() -> Dict{Tuple{String,String},String}

The oracle harness binaries by `(oracle commit, build)`: QUANTUM_ENGINE_ORACLE_HARNESS_RELEASE and
QUANTUM_ENGINE_ORACLE_HARNESS_NATIVE, built on QUANTUM_ENGINE_ORACLE_COMMIT, and for each other
pinned commit those of `harness_env(build, commit)` that are set.
"""
function harness_binaries()
    main = needenv("QUANTUM_ENGINE_ORACLE_COMMIT")
    h = Dict((main, b) => needenv("QUANTUM_ENGINE_ORACLE_HARNESS_$(uppercase(b))") for b in BUILDS)
    for commit in (ORACLE_BE9ED6B, ORACLE_8871D5F), b in BUILDS
        commit == main && continue
        v = get(ENV, harness_env(b, commit), "")
        isempty(v) || (h[(commit, b)] = v)
    end
    return h
end

"""
    oracle_run(run) -> run

The run whose oracle arm times `run`: `run` itself, or for a whole-SCF kernel of `ORACLE_STAND_IN`
the oracle's run of its stand-in kernel on the same case and threads without an auxiliary set.
"""
function oracle_run(run)
    run.scf === nothing && return run
    k = get(ORACLE_STAND_IN, only(run.kernels), nothing)
    k === nothing && return run
    return gate_run(run.case, nothing, run.threads, (k,); scf = scf_settings(run.case, k))
end

# The oracle's lines of `run`, with a stand-in kernel's lines labeled as the kernel of `run`.
function oracle_lines(run, entry)
    o = oracle_run(run)
    o === run && return entry["lines"]
    k, stand_in = only(run.kernels), only(o.kernels)
    return [get(l, "kernel", "") == stand_in ? merge(l, Dict{String, Any}("kernel" => k)) : l for l in entry["lines"]]
end

# The oracle's XC gradient kernels build their grid inside each call and report a point count of 0.
# Both gradient functions build it with `get_grid_params(level)` and `DftGrid::new(atoms, ..)`
# (`src/gradients/dft_xc.rs` and `dft_xc_spin.rs`), the calls the harness's `grid` kernel makes, so the
# count of a `g_xc_*` cell is the `grid` entry's of the same case, grid level, build and threads. The
# guard still requires QuantumEngine's count to equal it.
const XC_GRADIENT_KERNELS = ("g_xc_rks", "g_xc_uks")

"""
    xc_grid_count(run, build) -> Int

The point count of the cached oracle `grid` entry that belongs to the XC gradient `run`. Throws,
naming the key, when the entry is not cached.
"""
function xc_grid_count(run, build)
    grid = gate_run(run.case, nothing, run.threads, ("grid",); dft = (; grid_level = run.dft.grid_level))
    key = oracle_cache_key(build, grid, "grid")
    path = oracle_cache_path(key)
    entry = read_oracle_cache(path, key)
    isnothing(entry) &&
        error("bench: no oracle grid entry for the point count of $(run.case) level $(run.dft.grid_level) $build threads=$(run.threads): key $(json_line(key)) ($path)")
    return only(l["count"] for l in entry["lines"] if get(l, "kernel", "") == "grid")
end

# `lines` with the point count of an XC gradient kernel's lines taken from the `grid` entry.
function with_xc_counts(run, build, lines)
    any(k -> k in XC_GRADIENT_KERNELS, run.kernels) || return lines
    return set_xc_counts(lines, xc_grid_count(run, build))
end

set_xc_counts(lines, n) =
    [get(l, "kernel", "") in XC_GRADIENT_KERNELS ? merge(l, Dict{String, Any}("count" => n)) : l for l in lines]

function oracle_entries(runs)
    oracle = Dict{Any, Any}()
    for run in runs, b in BUILDS
        parts = map(oracle_run(run).kernels) do kernel
            key = oracle_cache_key(b, oracle_run(run), kernel)
            path = oracle_cache_path(key)
            (; kernel, key, path, entry = read_oracle_cache(path, key))
        end
        oracle[(run, b)] = oracle_group(parts)
    end
    return oracle
end

# The cache entry of `kernel` (or its stand-in) in the oracle arm `c` of `run`.
oracle_part(run, c, kernel) = only(p for p in c.parts if p.kernel == (oracle_run(run) === run ? kernel : only(oracle_run(run).kernels)))

# What a results row records of its override entry, `nothing` for a plain row.
override_summary(::Nothing) = nothing
override_summary(e) = (;
    justification = e["justification"], oracle_gap = e["oracle_gap"], gap_unit = e["gap_unit"], libxc_value = get(e, "libxc_value", nothing),
    libxc_version = get(e, "libxc_version", nothing), qe_value = haskey(e, "libxc_value") ? nothing : qe_reference(e),
    qe_scf = get(e, "qe_scf", nothing), qe_cutoff = get(e, "qe_cutoff", nothing), fd_max_error = get(e, "fd_max_error", nothing), flags = e["flags"],
)

"""
    cells(runs, kernels_of, qe_lines, oracle) -> (table, failed_guards)

The cells of `runs`: per run, the kernels `kernels_of(run)`, QuantumEngine's lines `qe_lines[run]`
(every round) and the oracle's cached lines. A run whose lines fail `guard_group`, or a whole-SCF
row whose `whole_scf_guard` fails, has no verdict and is listed in `failed_guards`.
"""
function cells(runs, kernels_of, qe_lines, oracle)
    table = []
    failed_guards = String[]
    for run in runs
        (; case, aux, threads, orb) = run
        kernels = kernels_of(run)
        keep(l) = !haskey(l, "kernel") || l["kernel"] in kernels
        allrounds = filter(keep, qe_lines[run])
        for b in BUILDS
            append!(allrounds, filter(keep, with_xc_counts(run, b, oracle_lines(run, oracle[(run, b)].entry))))
        end
        overrides = Dict(k => e for k in kernels for e in (override_for(run, k),) if !isnothing(e))
        problems = guard_group(allrounds, case, NOCC[case], threads; overridden = keys(overrides))
        for (k, e) in overrides
            append!(problems, override_guard(k, e, allrounds))
        end
        whole_scf_run(run) && append!(problems, whole_scf_guard(run, [l for l in allrounds if l["arm"] == "qe" && haskey(l, "kernel")]))
        if !isempty(problems)
            msg = "guard failure, no verdict for $case aux=$aux threads=$threads $(join(kernels, ',')):\n  " * join(problems, "\n  ")
            println(stderr, msg)
            push!(failed_guards, msg)
            continue
        end
        for kernel in kernels
            rows = [l for l in allrounds if get(l, "kernel", "") == kernel]
            qe = [l for l in rows if l["arm"] == "qe"]
            or = [l for l in rows if l["arm"] == "oracle"]
            # Medians of the per-call times: QuantumEngine's pooled over every round, the oracle's
            # per build from its cached process; the oracle's build is the one with the lower median.
            t_qe = pooled_median(qe)
            t_build = Dict(b => pooled_median([l for l in or if l["build"] == b]) for b in BUILDS)
            build = argmin(b -> t_build[b], collect(BUILDS))
            t_or = t_build[build]
            part = oracle_part(run, oracle[(run, build)], kernel)
            push!(
                table, (
                    case, aux, kernel, threads, shared_orbitals = !isempty(orb), t_qe_ns = t_qe, t_oracle_ns = t_or, oracle_build = build,
                    oracle_commit = part.key.oracle_commit, oracle_measured = part.entry["measured"], oracle_lock = part.entry["lock"],
                    oracle_cache = basename(part.path),
                    speedup = t_or / t_qe,
                    t_oracle_release_ns = t_build["release"], t_oracle_native_ns = t_build["native"],
                    min_qe_ns = minimum(l["min_ns"] for l in qe), min_oracle_ns = minimum(l["min_ns"] for l in or),
                    count = first(qe)["count"],
                    # The SCF iteration counts beside the verdict; the oracle's record has none.
                    iterations_qe = get(first(qe), "iterations", nothing), iterations_oracle = get(first(or), "iterations", nothing),
                    override = override_summary(get(overrides, kernel, nothing)),
                    samples_qe = sum(l -> length(l["samples_ns"]), qe),
                    samples_oracle = sum(l -> length(l["samples_ns"]), [l for l in or if l["build"] == build]),
                    maxrss_qe_bytes = rss_row(run) ? maximum(l -> l["maxrss_bytes"], qe) : nothing,
                    maxrss_oracle_bytes = rss_row(run) ? oracle_peak_rss(part.entry, kernel) : nothing,
                ),
            )
        end
    end
    return table, failed_guards
end

# The oracle process's peak resident set size of a cache entry: `maxrss_bytes`, written with the
# entry, or for an entry written without it the `peak_rss_bytes` the harness prints on the kernel's line
# (`getrusage` of the same process, after the kernel's last call); `nothing` when the entry has neither.
function oracle_peak_rss(entry, kernel)
    haskey(entry, "maxrss_bytes") && return entry["maxrss_bytes"]
    l = only(l for l in entry["lines"] if get(l, "kernel", "") == kernel)
    return get(l, "peak_rss_bytes", nothing)
end

# Exits with 1 after naming every cell at or below 1, when there is one or a guard failed.
function verdict(table, failed_guards)
    # A cell without an oracle arm (`qe_only_cells`) has no speed-up and no verdict.
    slow = [
        row for row in table if get(row, :gated, true) && !isnothing(row.speedup) && !(row.speedup > 1 && get(row, :speedup_per_evaluation, Inf) > 1)
    ]
    for row in slow
        each = haskey(row, :speedup_per_evaluation) ? ", per evaluation $(row.speedup_per_evaluation)" : ""
        println(stderr, "STOP: $(row.case) aux=$(row.aux) $(row.kernel)$(haskey(row, :qe_variant) ? " ($(row.qe_variant))" : "") threads=$(row.threads) speed-up $(row.speedup)$each")
    end
    (isempty(slow) && isempty(failed_guards)) || exit(1)
    return nothing
end

# A timing taken on a loaded machine measures the other work: `drive` starts its rounds only once
# the 1-minute load average is below `MAX_LOAD`, and records it before and after.
const MAX_LOAD = 3.0

"""
    wait_for_low_load(; max_load = MAX_LOAD, poll_s = 60) -> Float64

Wait until the 1-minute load average is below `max_load`, checking every `poll_s` seconds, and
return it.
"""
function wait_for_low_load(; max_load = MAX_LOAD, poll_s = 60)
    while true
        l = Sys.loadavg()[1]
        l < max_load && return l
        println(stderr, "bench: 1-minute load average $l, waiting for it to fall below $max_load")
        sleep(poll_s)
    end
    return
end

# The runs of one name of `--groups`.
function group_runs(name)
    name == "integrals" && return integral_runs(mktempdir())
    name == "scf" && return scf_runs()
    name == "dft" && return dft_runs()
    name == "gradients" && return gradient_runs(mktempdir())
    name == "geometry" && return geometry_runs()
    name == "vibrations" && return vibrations_runs()
    name == "dynamics" && return dynamics_runs()
    name == "solvation" && return solvation_runs()
    name == "analysis" && return analysis_runs()
    name == "correlation" && return correlation_runs()
    name == "response" && return response_runs(mktempdir())
    name == "embedding" && return embedding_runs()
    name == "dispersion" && return dispersion_runs()
    throw(ArgumentError("bench: --groups is integrals, scf, dft, gradients, geometry, vibrations, dynamics, solvation, analysis, correlation, response, embedding or dispersion, got $name"))
end

# Prints the harness arguments of every oracle run of `runs` with a kernel that is not cached.
function list_runs(runs)
    for ((run, b), c) in sort!(collect(oracle_entries(runs)); by = p -> (findfirst(==(p[1][1]), runs), p[1][2] == "native"))
        todo = [p.kernel for p in c.parts if isnothing(p.entry)]
        isempty(todo) || println(join(harness_cmd("harness", oracle_run(run), todo, b).exec[2:end], ' '))
    end
    return nothing
end

function drive(args)
    lock = getopt(args, "lock", nothing)
    mac = "--mac" in args
    groups = getopt(args, "groups", "integrals")
    oracle_only = "--oracle-only" in args
    runs = oracle_only ? reduce(vcat, group_runs.(split(groups, ','))) : group_runs(groups)
    (groups in ("integrals", "scf") || oracle_only) ||
        throw(ArgumentError("bench: the $groups groups have no QuantumEngine arm; run them with --oracle-only"))
    only_kernels = getopt(args, "kernels", "")
    isempty(only_kernels) || filter!(r -> any(in(split(only_kernels, ',')), r.kernels), runs)
    oracle_only && sort!(runs; by = r -> r.case == "benzene" ? 1 : r.case == "water" && "g_mp2" in r.kernels ? 2 : 0)
    timeout_s = parse(Int, getopt(args, "process-timeout", "0"))
    "--list" in args && return list_runs(runs)
    harness = harness_binaries()
    meta = (; oracle_commit = needenv("QUANTUM_ENGINE_ORACLE_COMMIT"), rustc = readchomp(`rustc --version`), lock)
    needenv("QUANTUM_ENGINE_BASIS_DIR")
    env = copy(ENV)
    env["QUANTUMENGINE_COMMIT"] = qe_commit()

    oracle = oracle_entries(runs)
    misses = count(v -> v.entry === nothing, values(oracle))
    println(stderr, "oracle arms cached: $(length(oracle) - misses) of $(length(oracle))")
    oracle_only || check_guard_inputs(runs)
    load_before = wait_for_low_load()
    if oracle_only
        failed = String[]
        for run in runs, b in BUILDS
            c = oracle[(run, b)]
            c.entry === nothing || continue
            todo = [p.kernel for p in c.parts if p.entry === nothing]
            what = "$b $(run.case) aux=$(run.aux) threads=$(run.threads) $(join(todo, ','))"
            t0 = time()
            try
                oracle[(run, b)] = run_oracle_arm(run, b, harness, c, env, meta; timeout_s)
                println(stderr, "wrote $what in $(round(time() - t0; digits = 1)) s")
            catch e
                e isa InterruptException && rethrow()
                push!(failed, what)
                println(stderr, "failed $what after $(round(time() - t0; digits = 1)) s: ", sprint(showerror, e))
            end
        end
        isempty(failed) && return nothing
        println(stderr, "bench: $(length(failed)) oracle runs failed:\n  ", join(failed, "\n  "))
        exit(1)
    end
    for run in runs, b in BUILDS
        isnothing(oracle[(run, b)].entry) && (oracle[(run, b)] = run_oracle_arm(run, b, harness, oracle[(run, b)], env, meta))
    end
    qe_lines = qe_batch_lines([(run, collect(run.kernels)) for run in runs], env)

    load_after = Sys.loadavg()[1]
    table, failed_guards = cells(runs, run -> run.kernels, qe_lines, oracle)
    qe_header = first(l for l in qe_lines[first(runs)] if haskey(l, "nelec_check"))
    name = groups == "integrals" ? "oracle_gate" : "oracle_gate_scf"
    path = write_results(
        mac ? "$(name)_mac" : name, (
            meta.oracle_commit, oracle_builds = BUILDS, meta.rustc, julia = string(VERSION),
            cpu = Sys.cpu_info()[1].model, blas = qe_header["blas"], qe_commit = env["QUANTUMENGINE_COMMIT"],
            lock, rounds = ROUNDS, reps = REPS, nocc = NOCC, tol_check = TOL_CHECK,
            load_before, load_after,
            statistic = STATISTIC,
            rows = table,
            guard_failures = failed_guards,
        )
    )
    for row in table
        println(json_line(row))
    end
    println(stderr, "wrote ", path)
    verdict(table, failed_guards)
    return nothing
end

"""
    measure_runs(kernels, case, threads, aux, runs, functional = nothing) -> Vector

The runs among `runs` that hold one of `kernels`, narrowed to `case`, `threads`, `aux` and
`functional` where those are not `nothing` (`aux == "none"` selects the runs without an auxiliary
set, `functional == "none"` those without a functional).
"""
function measure_runs(kernels, case, threads, aux, runs, functional = nothing)
    return [
        run for run in runs if any(in(run.kernels), kernels) && (isnothing(case) || run.case == case) &&
            (isnothing(threads) || run.threads == threads) &&
            (isnothing(aux) || (aux == "none" ? isnothing(run.aux) : run.aux == aux)) &&
            (
                isnothing(functional) || (
                    functional == "none" ? (isnothing(run.dft) || !haskey(run.dft, :functional)) :
                    (!isnothing(run.dft) && get(run.dft, :functional, nothing) == functional)
                )
            )
    ]
end

# The error for the cache entries `missing` lacks: each run, build and kernel, with its key and file.
function missing_entries_error(missing)
    msg = join(
        (
            "$(b) $(run.case) aux=$(run.aux) threads=$(run.threads) $(p.kernel): key $(json_line(p.key)) ($(p.path))"
                for (run, b, c) in missing for p in c.parts if p.entry === nothing
        ), "\n  "
    )
    return ErrorException("bench: no oracle cache entry for\n  $msg\nrun `oracle_gate.jl drive --groups <group> --oracle-only --lock <result>` to write the missing entries")
end

function measure(args)
    kernels = split(getopt(args, "kernels", nothing), ',')
    case = getopt(args, "case", "")
    case = isempty(case) ? nothing : case
    t = getopt(args, "threads", "")
    threads = isempty(t) ? nothing : parse(Int, t)
    a = getopt(args, "aux", "")
    aux = isempty(a) ? nothing : a
    f = getopt(args, "functional", "")
    functional = isempty(f) ? nothing : f
    all_kernels = (KERNELS..., SCF_STEP_KERNELS..., SCF_KERNELS..., "scf_rohf", "scf_roks", "opt_total", "neb_total", "ts_total", "irc_total", QE_GEOMETRY_KERNELS..., QE_VIB_KERNELS..., QE_HESSIAN_KERNELS..., QE_DYNAMICS_KERNELS..., QE_ANALYSIS_KERNELS..., "qtaim_total", "aimqb_total", QE_SOLVATION_KERNELS..., DFT_KERNELS..., GRADIENT_KERNELS..., QE_EMBEDDING_KERNELS..., DISPERSION_KERNELS...)
    for k in kernels
        k in all_kernels || throw(ArgumentError("bench: unknown kernel $k"))
    end
    needenv("QUANTUM_ENGINE_BASIS_DIR")
    env = copy(ENV)
    env["QUANTUMENGINE_COMMIT"] = qe_commit()

    selected = measure_runs(
        kernels, case, threads, aux, [integral_runs(mktempdir()); scf_runs(); qe_only_runs(); dft_runs(); gradient_runs(mktempdir()); qe_geometry_runs(); vibrations_runs(); derived_hessian_runs(); dynamics_runs(); analysis_runs(); qe_solvation_runs(); qe_embedding_runs(); dispersion_runs()],
        functional
    )
    isempty(selected) &&
        throw(ArgumentError("bench: no group of the gate holds $(join(kernels, ',')) for case=$case threads=$threads aux=$aux functional=$functional"))
    # A row without a stored reference for this CPU fails before any arm runs.
    for run in selected, k in run.kernels
        entry = override_for(run, k)
        isnothing(entry) || override_reference(entry)
    end
    # A `scf_rohf` row is compared with the unrestricted row of its case (the oracle's group, or a QE-only
    # row): that group is timed too.
    for r in filter(qe_only, selected), u in [scf_runs(); qe_only_runs()]
        (only(r.kernels) == "scf_rohf" && u.case == r.case && u.threads == r.threads && only(u.kernels) == "scf_uhf" && !(u in selected)) ||
            continue
        push!(selected, u)
        "scf_uhf" in kernels || (kernels = [String.(kernels); "scf_uhf"])
    end
    only_runs = filter(qe_only, selected)
    derived_runs = filter(derived_hessian_run, selected)
    runs = filter(r -> !qe_only(r) && !derived_hessian_run(r), selected)
    oracle = oracle_entries(runs)
    missing = [(run, b, oracle[(run, b)]) for run in runs for b in BUILDS if isnothing(oracle[(run, b)].entry)]
    isempty(missing) || throw(missing_entries_error(missing))
    check_guard_inputs(runs)
    foreach(run -> foreach(b -> with_xc_counts(run, b, []), BUILDS), runs)

    kernels_of(run) = Tuple(k for k in run.kernels if k in kernels)
    qe_lines = qe_batch_lines([(run, qe_kernels(kernels_of(run))) for run in selected], env)
    table, failed_guards = cells(filter(!opt_run, runs), kernels_of, qe_lines, oracle)
    opt_table, opt_failed = opt_cells(filter(opt_run, runs), qe_lines, oracle)
    append!(table, opt_table)
    append!(failed_guards, opt_failed)
    only_table, only_failed = qe_only_cells(only_runs, qe_lines)
    append!(table, only_table)
    append!(failed_guards, only_failed)
    append!(table, derived_hessian_cells(derived_runs, qe_lines))
    for row in table
        println(json_line(row))
    end
    lock = getopt(args, "lock", "")
    if !isempty(lock)
        qe_samples = [
            (; case = run.case, aux = run.aux, threads = run.threads, line = l) for run in selected for l in qe_lines[run] if haskey(l, "kernel")
        ]
        path = write_results(
            "oracle_gate_scf_measure", (
                oracle_commit = needenv("QUANTUM_ENGINE_ORACLE_COMMIT"), oracle_builds = BUILDS, julia = string(VERSION),
                cpu = Sys.cpu_info()[1].model, qe_commit = env["QUANTUMENGINE_COMMIT"], lock, rounds = ROUNDS, reps = REPS,
                kernels = String.(kernels), statistic = STATISTIC,
                rows = table, guard_failures = failed_guards, qe_samples,
            )
        )
        println(stderr, "wrote ", path)
    end
    verdict(table, failed_guards)
    return nothing
end

# The whole-SCF guard. The timed rows run at `SCF_CONVERGENCE`, where the stopping rule does not
# fix the energy to the parity tolerance, so the timed energies are not the parity check. Instead
# each row's guard capture (references.toml, at scf_convergence 1e-10, on the capture's own input)
# is compared with an untimed QuantumEngine run on the same input at `energy_tol = 1e-10`, within
# the parity tolerance of the case: 1e-9 Ha (RHF), 1e-7 Ha (UHF).
const GUARD_CAPTURES = Dict(
    ("water", nothing, "scf_rhf") => "water_rhf_631g",
    ("benzene", nothing, "scf_rhf") => "benzene_rhf_631g_1e10",
    ("o2", nothing, "scf_uhf") => "o2_uhf_631g_1e10",
    ("water", "def2-universal-jkfit", "scf_rij") => "water_rij_631g_universal_1e10",
    ("water", "def2-svp-jkfit", "scf_rij") => "water_rij_631g_svpjkfit_1e10",
)
const GUARD_CONVERGENCE = 1.0e-10
const GUARD_TOL = Dict("scf_rhf" => 1.0e-9, "scf_rij" => 1.0e-9, "scf_uhf" => 1.0e-7)

# The oracle has an RI-J+RI-K capture for def2-universal-jkfit only, so the `scf_rijk` rows are
# guarded without one. QuantumEngine's RI-J+RI-K energy
# of the timed run is guarded by the RI fitting error instead: its distance from an untimed
# QuantumEngine exact-exchange run (`DirectJK`) on the same case at `energy_tol = 1e-10` must be
# within the RI fitting bound of the auxiliary set. Each entry is the bound that the test item
# "ri: rijk against exact exchange" asserts for that set, 20 times the measured |E_RIJK − E_exact|
# at energy_tol 1e-10; `drive` and `measure` throw before their first round for a row without an
# entry.
const RIJK_EXCHANGE_BOUND = Dict{String, Float64}(
    "def2-universal-jkfit" => 20 * 1.548545951e-5, "def2-svp-jkfit" => 20 * 5.345354529e-3,
)

# The `scf_rik` rows have no oracle energy either (the oracle has no RI-K on exact J), and are guarded
# the same way: |E_RIK − E_exact| within the bound of the auxiliary set, 20 times the 3.8621889e-5 Ha
# of the test item "ri: rik" (energy_tol 1e-10, class (c)). The timed run stops at
# `SCF_CONVERGENCE`: on the gate's water the QuantumEngine arm measured E_RIK − E_RHF = 3.8626e-5 Ha
# at energy_tol 1e-8 (def2-universal-jkfit), within the bound.
const RIK_EXCHANGE_BOUND = Dict{String, Float64}("def2-universal-jkfit" => 20 * 3.862188885e-5)

# The RI-exchange bounds of the whole-SCF kernels guarded against QuantumEngine's exact run.
const EXCHANGE_BOUNDS = Dict(
    "scf_rijk" => ("RIJK_EXCHANGE_BOUND", RIJK_EXCHANGE_BOUND), "scf_rik" => ("RIK_EXCHANGE_BOUND", RIK_EXCHANGE_BOUND),
)

const REFERENCES = joinpath(PROJECT_DIR, "test", "oracle", "references.toml")

# The `@testmodule OracleBoys` of `test/reference/oracle_boys.jl` as a plain module, loaded once.
const ORACLE_BOYS = Ref{Module}()
function oracle_boys_module()
    isassigned(ORACLE_BOYS) && return ORACLE_BOYS[]
    path = joinpath(PROJECT_DIR, "test", "reference", "oracle_boys.jl")
    ex = Meta.parseall(read(path, String))
    i = findfirst(a -> Meta.isexpr(a, :macrocall) && a.args[1] == Symbol("@testmodule"), ex.args)
    i === nothing && error("bench: $path holds no @testmodule")
    m = ex.args[i]
    ORACLE_BOYS[] = Core.eval(Main, Expr(:module, true, m.args[3], m.args[4]))
    return ORACLE_BOYS[]
end

"""
    guard_capture(case, aux, kernel) -> (; name, energy, input)

The guard capture of the whole-SCF row `(case, aux, kernel)`: its name in `references.toml`, its
`total_energy` and its parsed input. Throws when the row has no guard capture, when the capture is
not in `references.toml`, or when it was not run at `scf_convergence = GUARD_CONVERGENCE`.
"""
function guard_capture(case, aux, kernel; refs = TOML.parsefile(REFERENCES))
    name = get(GUARD_CAPTURES, (case, aux, kernel), nothing)
    name === nothing && error("bench: the whole-SCF row $case aux=$aux $kernel has no guard capture")
    t = get(get(refs, "case", Dict{String, Any}()), name, nothing)
    t === nothing && error("bench: the guard capture $name of $case aux=$aux $kernel is not in references.toml")
    inp = parse_inp(t["input"]::String; source = name * ".inp").input
    inp.scf_convergence == GUARD_CONVERGENCE ||
        error("bench: the guard capture $name has scf_convergence $(inp.scf_convergence), not $GUARD_CONVERGENCE")
    return (; name, energy = t["total_energy"]::Float64, input = inp)
end

"""
    qe_scf_energy(mol, bs, kernel, aux; energy_tol, max_iterations) -> Float64

The total energy of one untimed QuantumEngine SCF of the whole-SCF `kernel` on `mol` in `bs`
(`aux` its auxiliary set or `nothing`).
"""
function qe_scf_energy(mol, bs, kernel, aux; energy_tol, max_iterations)
    SCF = QuantumEngine.SCF
    rc = ORACLE_RELATIVE_CUTOFF
    jk = kernel == "scf_rij" ? SCF.RIJ(aux; relative_cutoff = rc) : kernel == "scf_rijk" ? SCF.RIJK(aux; relative_cutoff = rc) :
        kernel == "scf_rik" ? SCF.RIK(aux; relative_cutoff = rc) : SCF.DirectJK()
    ref = kernel == "scf_uhf" ? SCF.UnrestrictedReference() : SCF.RestrictedReference()
    options = SCF.SCFOptions{Float64}(; energy_tol, max_iterations)
    result = SCF.run_scf(ref, mol, bs, SCF.HartreeFock(jk); options)
    return Float64(result.energy)
end

"""
    check_guard_inputs(runs; refs = TOML.parsefile(REFERENCES)) -> nothing

Throw, naming every one, when a whole-SCF run among `runs` lacks what its guard needs: a guard
capture in `refs` at `scf_convergence = GUARD_CONVERGENCE` (`guard_capture`), or, for `scf_rijk`,
an entry of `RIJK_EXCHANGE_BOUND` and for `scf_rik` one of `RIK_EXCHANGE_BOUND`. `drive` and
`measure` call it before their first round.
"""
function check_guard_inputs(runs; refs = TOML.parsefile(REFERENCES))
    problems = String[]
    for row in unique((run.case, run.aux, only(run.kernels)) for run in runs if whole_scf_run(run))
        case, aux, kernel = row
        if haskey(EXCHANGE_BOUNDS, kernel)
            name, bounds = EXCHANGE_BOUNDS[kernel]
            haskey(bounds, aux) || push!(problems, "$kernel aux=$aux: $name has no entry for $aux")
        else
            try
                guard_capture(case, aux, kernel; refs)
            catch e
                e isa ErrorException || rethrow()
                push!(problems, e.msg)
            end
        end
    end
    isempty(problems) || error("bench: the whole-SCF guards cannot run:\n  " * join(problems, "\n  "))
    return nothing
end

# The QuantumEngine guard energies, one per row (`(case, aux, kernel)`) and process.
const GUARD_ENERGIES = Dict{Any, Float64}()

"""
    whole_scf_guard(run, qe_rows) -> Vector{String}

The problems of the whole-SCF guard of `run` (its single kernel); `qe_rows` are QuantumEngine's
kernel lines of the run, every round. Empty when the guard passes.
"""
function whole_scf_guard(run, qe_rows)
    kernel = only(run.kernels)
    (; case, aux) = run
    if haskey(EXCHANGE_BOUNDS, kernel)
        name, bounds = EXCHANGE_BOUNDS[kernel]
        bound = get(bounds, aux, nothing)
        bound === nothing && return ["$kernel aux=$aux: $name has no entry for $aux"]
        e_exact = get!(GUARD_ENERGIES, (case, nothing, "exact")) do
            mol = scf_molecule(case)
            qe_scf_energy(mol, build_basis(mol, "6-31g"), "scf_rhf", nothing; energy_tol = GUARD_CONVERGENCE, max_iterations = 100)
        end
        problems = String[]
        for l in qe_rows
            d = abs(l["check"] - e_exact)
            d <= bound || push!(problems, "$kernel aux=$aux: |E_RI − E_exact| = $d above the RI fitting bound $bound (E_RI $(l["check"]), E_exact $e_exact)")
        end
        return problems
    end
    cap = guard_capture(case, aux, kernel)
    e_qe = get!(GUARD_ENERGIES, (case, aux, kernel)) do
        mol = molecule(cap.input)
        bs = build_basis(mol, cap.input.basis)
        auxbs = aux === nothing ? nothing : aux_basis(mol, aux)
        qe_scf_energy(mol, bs, kernel, auxbs; energy_tol = GUARD_CONVERGENCE, cap.input.max_iterations)
    end
    tol = GUARD_TOL[kernel]
    d = abs(e_qe - cap.energy)
    return d <= tol ? String[] :
        ["$kernel guard: QuantumEngine $e_qe against the capture $(cap.name) $(cap.energy), difference $d above $tol"]
end

"""
    scf_molecule(case) -> Molecule

The molecule of `case_path(case)` with the case's spin multiplicity (`MULTIPLICITY`).
"""
scf_molecule(case) = Molecule(case_molecule(case).atoms; multiplicity = MULTIPLICITY[case])

"""
    rederive(args)

`rederive <results.json>`: the cells and guards of a `measure --lock` results file recomputed from its
stored `qe_samples` and the cached oracle entries, with no arm run. The runs are those of
`measure_runs` for the file's kernels, narrowed to the cases, auxiliary sets and thread counts that
have samples; the samples are consumed run by run in order (`ROUNDS` lines per kernel, one for a kernel
whose first call took over `SLOW_NS`) and must match the runs. The `rows` and `guard_failures` of the file are replaced. It needs QUANTUM_ENGINE_BASIS_DIR;
the cache keys use the file's `cpu`.
"""
function rederive(args)
    path = args[2]
    doc = to_julia(parse_json_value(read(path, String)))
    CPU_MODEL[] = doc["cpu"]
    kernels = String.(doc["kernels"])
    samples = doc["qe_samples"]
    sampled = Set((s["case"], s["aux"], s["threads"]) for s in samples)
    runs = [
        r for r in measure_runs(kernels, nothing, nothing, nothing, [integral_runs(mktempdir()); scf_runs(); dft_runs(); gradient_runs(mktempdir())])
            if (r.case, r.aux, r.threads) in sampled
    ]
    for (kernel, case) in unique((only(r.kernels), r.case) for r in runs if !isempty(r.orb))
        found = Set{String}()
        for f in readdir(ORACLE_CACHE_DIR; join = true)
            s = read(f, String)
            (occursin("\"kernel\": \"$kernel\"", s) && occursin("\"case\": \"$case\"", s) && occursin(doc["cpu"], s)) || continue
            m = match(r"\"orbitals\": \"([0-9a-f]{40})\"", s)
            isnothing(m) || push!(found, m[1])
        end
        length(found) == 1 || error("bench: the cache holds $(length(found)) orbitals files for $kernel on $case")
        ORBITALS_KEYS[case] = only(found)
    end
    # `measure` runs each kernel of a run `ROUNDS` times, or once when its first call took over `SLOW_NS`.
    qe_lines = Dict{Any, Vector{Dict{String, Any}}}()
    next = 1
    for run in runs
        # The lines of a multi-kernel run interleave by round; only one-kernel runs are consumed here.
        k = only(k for k in run.kernels if k in kernels)
        next <= length(samples) || error("bench: $path ends before the samples of $(run.case) $(run.aux) threads $(run.threads) $k")
        n = samples[next]["line"]["samples"] == 1 ? 1 : ROUNDS
        seg = samples[next:(next + n - 1)]
        all(s -> (s["case"], s["aux"], s["threads"]) == (run.case, run.aux, run.threads), seg) ||
            error("bench: the samples at $next of $path do not belong to the run $(run.case) $(run.aux) threads $(run.threads)")
        qe_lines[run] = Dict{String, Any}[s["line"] for s in seg]
        next += n
    end
    next == length(samples) + 1 || error("bench: $path holds $(length(samples) - next + 1) samples beyond its runs")
    oracle = oracle_entries(runs)
    missing = [(run, b, oracle[(run, b)]) for run in runs for b in BUILDS if isnothing(oracle[(run, b)].entry)]
    isempty(missing) || throw(missing_entries_error(missing))
    kernels_of(run) = Tuple(k for k in run.kernels if k in kernels)
    table, failed_guards = cells(runs, kernels_of, qe_lines, oracle)
    doc["rows"] = table
    doc["guard_failures"] = failed_guards
    open(io -> (write_json(io, doc); println(io)), path, "w")
    for row in table
        println(json_line(row))
    end
    println(stderr, "rewrote ", path)
    verdict(table, failed_guards)
    return nothing
end

function main(args)
    isempty(args) && throw(ArgumentError("bench: oracle_gate.jl takes arm, drive, measure or rederive"))
    args[1] == "rederive" && return rederive(args)
    args[1] == "arm" && return arm(args)
    args[1] == "arm-batch" && return (oracle_boys_module(); Base.invokelatest(arm_batch, args))
    args[1] == "drive" && return drive(args)
    args[1] == "measure" && return measure(args)
    throw(ArgumentError("bench: unknown mode $(args[1])"))
end

abspath(PROGRAM_FILE) == (@__FILE__) && main(ARGS)
