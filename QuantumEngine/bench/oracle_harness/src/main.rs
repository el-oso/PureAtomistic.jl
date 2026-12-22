//! The oracle arm of QuantumEngine's integral and SCF speed gate (`bench/oracle_gate.jl`).
//!
//! Each kernel is one call into the `quantum_engine` library crate. Setup (geometry, shell lists,
//! Schwarz bounds, the core-Hamiltonian guess density and its MO coefficients, the RI context, the
//! SCF iterates of `ScfSetup`) is built once and not timed. Every kernel's first call is timed with
//! `Instant`; a first call longer than 2 s, or any first call with `--reps 1`, is the kernel's only
//! sample. Otherwise the kernel is timed by Criterion: one warm-up call, then `--reps` samples of
//! one call each (flat sampling; Criterion requires at least 10). Each kernel's line gives its
//! sample count in `samples`. The gradient kernels' lines also hold the gradient, atom by atom.
//! Results stay live through `black_box`. Criterion's own report goes to stdout and its files
//! to a fresh directory per process; the per-call times are read back from its `sample.json`.
//! Output is one JSON object per line: a header, one line per kernel and the process's peak
//! resident memory, in the format `oracle_gate.jl` reads.

use std::cell::RefCell;
use std::hint::black_box;
use std::path::PathBuf;
use std::sync::Mutex;
use std::time::{Duration, Instant};

use criterion::measurement::WallTime;
use criterion::{BatchSize, BenchmarkGroup, Criterion, SamplingMode};

use nalgebra::DMatrix;
use quantum_engine::analysis::aim::{AimqbOptions, run_aimqb};
use quantum_engine::analysis::dual_descriptor::compute_dual_descriptor;
use quantum_engine::analysis::elf::run_elf_analysis;
use quantum_engine::analysis::homa::run_homa_analysis;
use quantum_engine::analysis::igmh::run_igmh_analysis;
use quantum_engine::analysis::nci::{NciDomainType, NciOptions, run_nci_analysis_with_options};
use quantum_engine::analysis::qtaim::{CriticalPoint, QtaimBasinResult, run_qtaim_analysis};
use quantum_engine::correlation::bws2::calculate_bws2_ri;
use quantum_engine::correlation::ccsd::calculate_ccsd_ri;
use quantum_engine::correlation::ccsd_t::compute_rhf_triples_t;
use quantum_engine::correlation::mp2::calculate_mp2_ri;
use quantum_engine::correlation::rpa::calculate_rpa_ri_corr;
use quantum_engine::dft::density_eval::eval_density;
use quantum_engine::dft::grid::{DftGrid, GridPoint, get_grid_params};
use quantum_engine::dft::vxc::{XcMethod, build_vxc, build_vxc_uhf};
use quantum_engine::basis::shell::Shell;
use quantum_engine::dispersion::d3::{calculate_dispersion_energy, calculate_dispersion_grad};
use quantum_engine::dynamics::analysis::{compute_vacf, compute_vdos};
use quantum_engine::dynamics::bomd::{MdOptions, run_bomd};
use quantum_engine::gradients::dft_xc::grad_xc_rks;
use quantum_engine::gradients::dft_xc_spin::grad_xc_udft;
use quantum_engine::gradients::kinetic::second_deriv_kinetic_shell_shell;
use quantum_engine::gradients::mp2::{compute_mp2_correlation_gradient, compute_mp2_relaxed_density};
use quantum_engine::gradients::nuclear::grad_nuclear_repulsion;
use quantum_engine::gradients::nuclear_attraction::second_deriv_nuclear_attraction_shell_shell;
use quantum_engine::gradients::one_electron::grad_one_electron;
use quantum_engine::gradients::pulay::{grad_pulay, grad_pulay_uhf, grad_pulay_with_w};
use quantum_engine::gradients::ri::{grad_ri_j, grad_ri_k};
use quantum_engine::gradients::total::compute_gradient_result;
use quantum_engine::gradients::two_electron::{
    grad_two_electron_uhf, grad_two_electron_with_fraction,
};
use quantum_engine::hessian::overlap::second_deriv_overlap_shell_shell;
use quantum_engine::input::types::{ComputeMode, ExternalCharge, InputFile, Method, OniomOptions};
use quantum_engine::integrals::eri::eri_contracted::eri_shell_shell_shell_shell_unscreened;
use quantum_engine::integrals::mo_transform::{transform_eri_mo, transform_eri_mo_ijab};
use quantum_engine::integrals::nuclear_attraction::nuclear_attraction_shell_shell;
use quantum_engine::integrals::schwarz::compute_schwarz_bounds;
use quantum_engine::io::checkpoint::{ScfSnapshot, load_checkpoint, save_checkpoint};
use quantum_engine::io::cube::{read_cube, write_cube};
use quantum_engine::io::writer::OutputWriter;
use quantum_engine::math::linalg::{
    faer_build_density, faer_solve_roothaan, faer_symmetric_eigen_dmatrix,
    faer_symmetric_orthogonalizer,
};
use quantum_engine::scf::bsse::run_bsse_correction;
use quantum_engine::scf::diis::Diis;
use quantum_engine::scf::guess::gwh_guess;
use quantum_engine::scf::jk_symmetric::{
    build_j_symmetric_with_schwarz, build_jk_symmetric_with_schwarz, build_k_symmetric_with_schwarz,
};
use quantum_engine::scf::population::run_population_analysis;
use quantum_engine::scf::ri_j::{
    RiContext, build_2c2e_inv_sqrt, build_2c2e_matrix, calculate_3c2e_tensor,
};
use quantum_engine::scf::ri_k::build_k_ri_mode;
use quantum_engine::scf::ri_mo::build_ri_mo_tensors;
use quantum_engine::scf::scf_cycle::{ScfOptions, ScfResult, scf_dispatch};
use quantum_engine::scf::tddft::{TdMethod, solve_tddft, solve_tddft_triplets};
use quantum_engine::scf::utils::{
    apply_level_shift, build_kinetic_matrix, build_one_electron_matrix, build_overlap_matrix,
    solve_roothaan,
};
use quantum_engine::solvation::pcm::PcmState;
use quantum_engine::solvation::smd::{compute_cds_energy, compute_sasa, compute_smd_cds_gradient};
use quantum_engine::solvation::{PcmOptions, SmdOptions, SolvationModel};
use quantum_engine::system::atom::Atom;
use quantum_engine::system::basis_loader::build_shells;
use quantum_engine::system::parser_xyz::read_xyz;
use quantum_engine::system::periodic_table::atomic_mass;
use quantum_engine::oniom::run_oniom;
use quantum_engine::optimization::constraints::{Constraint, ConstraintSet};
use quantum_engine::optimization::lindh::compute_lindh_inverse_hessian;
use quantum_engine::optimization::neb::{NebBand, optimize_neb};
use quantum_engine::optimization::irc::{IrcOptions, compute_irc};
use quantum_engine::optimization::optimizer::{OptimizationMethod, OptimizationOptions, optimize_geometry, optimize_saddle_point};
use quantum_engine::optimization::redundant_internals::{Primitive, RedundantInternalCoordinates};
use quantum_engine::optimization::synchronous_transit::linear_synchronous_transit;
use quantum_engine::spectroscopy::ir::calculate_ir_intensities;
use quantum_engine::spectroscopy::polarizability::calculate_polarizability;
use quantum_engine::spectroscopy::raman::calculate_raman_activities;
use quantum_engine::vibrations::calculate_frequencies;
use quantum_engine::vibrations::hessian::compute_numerical_hessian;
use quantum_engine::vibrations::thermo::calculate_thermodynamics;

const ALL_KERNELS: &[&str] = &[
    "overlap",
    "kinetic",
    "nuclear_sweep",
    "core_hamiltonian",
    "eri_sweep",
    "ri_2c",
    "ri_3c_sweep",
    "jk",
    "j",
    "k",
    "ri_j",
    "ri_j_direct",
    "ri_k",
    "ri_k_direct",
    "mo_ovov",
    "mo_oovv",
    "ri_mo",
    "g_one",
    "g_pulay",
    "g_eri",
    "g_eri_uhf",
    "g_ri_j",
    "g_ri_k",
    "h_overlap",
    "h_kinetic",
    "h_nuclear",
    "orthogonalizer",
    "eigen",
    "roothaan_x",
    "roothaan",
    "density",
    "diis",
    "level_shift",
    "gwh",
    "populations",
    "scf_rhf",
    "scf_uhf",
    "scf_rij",
    "scf_rijk",
    "grid",
    "vxc_rks",
    "vxc_uks",
    "mp2",
    "scf_dft",
    "g_nuc",
    "g_xc_rks",
    "g_xc_uks",
    "g_total",
    "opt_total",
    "neb_total",
    "ts_total",
    "irc_total",
    "lindh",
    "ric_build",
    "ric_backtransform",
    "constraint_step",
    "hessian_total",
    "freq_ir_total",
    "frequencies",
    "thermo",
    "scf_pcm",
    "pcm_setup",
    "pcm_first",
    "pcm_iter",
    "g_pcm",
    "sasa",
    "cds_gradient",
    "md_total",
    "vacf",
    "vdos",
    "cube_total",
    "density_grid",
    "qtaim_total",
    "aimqb_total",
    "elf_total",
    "nci_total",
    "igmh_total",
    "dual_total",
    "homa",
    "drpa",
    "bws2",
    "ccsd_t_total",
    "ccsd_triples",
    "ri_mo3",
    "mp2_density",
    "g_mp2",
    "tddft",
    "polarizability",
    "raman",
    "oniom_total",
    "bsse_total",
    "scf_field",
    "scf_charges",
    "scf_hubbard",
    "d3_energy",
    "d3_gradient",
];

const RI_KERNELS: &[&str] = &[
    "ri_2c",
    "ri_3c_sweep",
    "ri_j",
    "ri_j_direct",
    "ri_k",
    "ri_k_direct",
    "ri_mo",
    "g_ri_j",
    "g_ri_k",
    "scf_rij",
    "scf_rijk",
    "mp2",
    "drpa",
    "bws2",
    "ccsd_t_total",
    "ccsd_triples",
    "ri_mo3",
];

/// The kernels on the SCF iterates of `ScfSetup`.
const SCF_STEP_KERNELS: &[&str] = &[
    "orthogonalizer",
    "eigen",
    "roothaan_x",
    "roothaan",
    "density",
    "diis",
    "level_shift",
    "gwh",
    "populations",
];

/// The whole-SCF kernels: one `scf_dispatch` per call.
const SCF_KERNELS: &[&str] = &["scf_rhf", "scf_uhf", "scf_rij", "scf_rijk"];

/// The DFT kernels, which take `--grid-level`; all of them but `grid` also take `--method`.
/// `g_total` takes both with a functional and neither for Hartree-Fock.
const DFT_KERNELS: &[&str] = &["grid", "vxc_rks", "vxc_uks", "scf_dft", "g_xc_rks", "g_xc_uks"];

/// The kernels that converge an SCF in the untimed setup (`mp2` on a Hartree-Fock reference;
/// `g_total` on the SCF of `--method`, `--ri` and `--charge`; `scf_dft` converges its own, timed).
const SETUP_SCF_KERNELS: &[&str] = &["vxc_rks", "vxc_uks", "mp2", "g_total", "hessian_total", "freq_ir_total"];

/// The vibrational runs on the converged SCF of the setup, as `run_frequency` (`runners/vibrations.rs:11-82`)
/// and `run_spectroscopy` (`runners/spectroscopy.rs:144-200`) call them: `hessian_total` the central-difference
/// Hessian of `compute_hessian`, `freq_ir_total` that Hessian, the frequencies and the IR intensities. They take
/// `--method` and `--grid-level` as `g_total` does.
const HESSIAN_KERNELS: &[&str] = &["hessian_total", "freq_ir_total"];

/// The temperature (K), pressure (atm) and symmetry number of `thermo`: the input defaults
/// (`input/types.rs:253-255`).
const THERMO_CONDITIONS: (f64, f64, f64) = (298.15, 1.0, 1.0);

/// The whole runs of the CLI's geometry modes, each timed as one call from the input geometry: `opt_total`
/// (`optimize`, `runners/geom_opt.rs:12-66`), `neb_total` (`run neb`, `runners/geom_opt.rs:129-166`),
/// `ts_total` (`run ts`, `runners/geom_opt.rs:88-113`) and `irc_total` (`run irc`, `runners/geom_opt.rs:208-242`). They
/// take the SCF options of `--method`, `--grid-level`, `--multiplicity` and `--scf-convergence`.
const WHOLE_RUN_KERNELS: &[&str] = &["opt_total", "neb_total", "ts_total", "irc_total"];

/// The analyses of the converged restricted Hartree-Fock density of the case, as the oracle's analysis
/// functions run them, with a silent writer. They write their files into a fresh directory
/// (`in_files_dir`). `--resolution` sets the grid spacing (bohr) of those in `RESOLUTION_KERNELS`;
/// `cube_total` has 40³ points and `dual_total` the fixed spacing 0.20 (`analysis/dual_descriptor.rs:221`).
/// With `--density-file` the density is read from that file, or converged and written there when the file
/// does not exist, so that several processes analyze one density.
const ANALYSIS_KERNELS: &[&str] = &[
    "cube_total", "density_grid", "qtaim_total", "aimqb_total", "elf_total", "nci_total", "igmh_total", "dual_total",
];
const RESOLUTION_KERNELS: &[&str] = &["density_grid", "qtaim_total", "aimqb_total", "elf_total", "nci_total", "igmh_total"];

/// The kernels `--solvation pcm` applies to: the SCF of the setup and of every call then holds the C-PCM of
/// `PcmOptions::default()` (ε 78.39, Bondi radii times 1.2, 110 points per sphere), the options the
/// `pcm_*` kernels and `scf_pcm` always use.
const SOLVATION_KERNELS: &[&str] = &["g_total", "hessian_total"];

/// The correlation kernels (`correlation_kernel`), on a converged Hartree-Fock result, and the response kernels
/// (`response_kernel`), which take `--method` and `--grid-level` as `g_total` does. `CORRELATION_KERNELS` and `tddft` may
/// read a restricted result from `--density-file`, as `ANALYSIS_KERNELS` do.
const CORRELATION_KERNELS: &[&str] = &["drpa", "bws2", "ccsd_t_total", "ccsd_triples", "ri_mo3", "mp2_density", "g_mp2"];
const RESPONSE_KERNELS: &[&str] = &["tddft", "polarizability", "raman"];

/// The embedding kernels. `oniom_total` is one `run_oniom` per call (`oniom/mod.rs:16-113`) with the layers of
/// `--oniom-high`, `--oniom-low` and the 0-based model atoms of `--oniom-model`, and `bsse_total` one
/// `run_bsse_correction` (`scf/bsse.rs:10-101`) with the atom groups of `--fragments`; both read the SCF
/// options from an `InputFile` with Hartree-Fock as its own method, as the input parser leaves it when a file
/// names no `method`. `scf_field`, `scf_charges` and `scf_hubbard` are `scf_rhf` with `--field`, `--point-charges`
/// or `--hubbard` set. All of them run with a silent writer.
const EMBEDDING_KERNELS: &[&str] = &["oniom_total", "bsse_total", "scf_field", "scf_charges", "scf_hubbard"];

/// The functional of `d3_energy` and `d3_gradient`, which work on the geometry alone: the one the oracle's optimizer
/// always passes (`optimization/optimizer.rs:140-142`).
const D3_FUNCTIONAL: &str = "pbe";

/// The states of `tddft`: the CLI's default (`runners/mod.rs:202`).
const TD_STATES: usize = 10;

/// The margin (bohr) of the topology grid (`analysis/qtaim.rs:205`) and of `write_cube` in the CLI's
/// `export_cube` (`runners/context.rs:115`), and the points per axis of the latter.
const TOPOLOGY_MARGIN: f64 = 4.5;
const CUBE_MARGIN: f64 = 5.0;
const CUBE_POINTS: usize = 40;

/// The grid points at which the ELF, NCI, IGMH and dual-descriptor kernels report their fields: `N_SAMPLES`
/// points spread evenly, in storage order, over those closer than `SAMPLE_RADIUS` bohr to a nucleus.
const N_SAMPLES: usize = 50;
const SAMPLE_RADIUS: f64 = 3.0;

/// The synthetic trajectory of `vacf` and `vdos`: `v[k, a, t] = cos(0.05 (3a + k) t)` for Cartesian `k`, atom
/// `a` and frame `t`, all from 0; the time step (fs), and the spectrum's largest wavenumber and step (cm⁻¹).
const VACF_FRAMES: usize = 2000;
const VACF_LAGS: usize = 1000;
const VDOS_DT: f64 = 0.5;
const VDOS_MAX: f64 = 4000.0;
const VDOS_STEP: f64 = 5.0;

/// The NEB of `neb_total`: images, spring constant (the input default `neb_k`), climbing image,
/// and the steps and step size the CLI passes to `optimize_neb` (`runners/geom_opt.rs:150-152`).
const NEB_IMAGES: usize = 5;
const NEB_K: f64 = 0.1;
const NEB_STEPS: usize = 30;
const NEB_STEP_SIZE: f64 = 0.1;

/// The steps of `ts_total`: the CLI passes the input's `max_iterations` (default 50,
/// `input/types.rs:238`) as `max_steps` (`runners/geom_opt.rs:96`).
const TS_MAX_STEPS: usize = 50;

/// The internal-coordinate step of `ric_backtransform` is `B dx` with `dx_k = RIC_DX sin(k + 1)` bohr
/// (Cartesian k, from 0): a step along the coordinates the molecule has.
const RIC_DX: f64 = 0.01;

/// Quartets with `Q_ab Q_cd` below this are skipped in `eri_sweep`, as in the QE arm.
const SCHWARZ_CUT: f64 = 1e-12;

/// The Roothaan iterations `ScfSetup` runs from the GWH density.
const SCF_SETUP_ITERATIONS: usize = 7;

/// The DIIS subspace of the `diis` kernel, filled before each call.
const DIIS_STORED: usize = 6;

/// The shift of the `level_shift` kernel (Ha), the oracle's oscillation shift.
const LEVEL_SHIFT: f64 = 0.2;

struct Args {
    xyz: String,
    basis: String,
    aux: Option<String>,
    kernels: Vec<String>,
    threads: usize,
    nocc: usize,
    reps: usize,
    build: String,
    orbitals: Option<String>,
    multiplicity: usize,
    scf_convergence: Option<f64>,
    method: Option<String>,
    grid_level: Option<usize>,
    /// The molecular charge: the SCF of the setup has `Σ Z − charge` electrons.
    charge: isize,
    /// The density fitting of `g_total`'s SCF and gradient: `rij` (RI-J) or `rijk` (RI-J and RI-K).
    ri: Option<String>,
    /// The product geometry (xyz) of `neb_total`.
    product: Option<String>,
    /// The constraints of `constraint_step`: `;`-separated groups of 0-based atom indices, two for
    /// a bond and three (vertex in the middle) for an angle.
    constraints: Option<String>,
    /// `pcm`: the solvation model of `SOLVATION_KERNELS`.
    solvation: Option<String>,
    /// The grid spacing (bohr) of `RESOLUTION_KERNELS`.
    resolution: Option<f64>,
    /// The file the converged density of `ANALYSIS_KERNELS` is read from or written to.
    density_file: Option<String>,
    /// The options of `md_total`: thermostat word, steps, temperature (K), relaxation time and time step (fs).
    md_thermostat: Option<String>,
    md_steps: Option<usize>,
    md_temperature: Option<f64>,
    md_tau: Option<f64>,
    md_dt: Option<f64>,
    /// The method of `tddft`: `tda`, `rpa`, `spin_flip` or `triplet`.
    td: Option<String>,
    /// The Hessian (Ha/bohr², one row per line) whose modes `raman` takes.
    hessian: Option<String>,
    /// `mp2`: `opt_total` optimizes the MP2 energy.
    correlation: Option<String>,
    /// The layers and model atoms (0-based) of `oniom_total`.
    oniom_high: Option<String>,
    oniom_low: Option<String>,
    oniom_model: Option<Vec<usize>>,
    /// The atom groups (0-based) of `bsse_total`.
    fragments: Option<Vec<Vec<usize>>>,
    /// The field (au) of `scf_field`.
    field: Option<[f64; 3]>,
    /// The point charges of `scf_charges`: charge (e) and position (bohr).
    point_charges: Option<Vec<ExternalCharge>>,
    /// The Hubbard U (eV) by element symbol of `scf_hubbard`.
    hubbard: Option<Vec<(String, f64)>>,
}

fn fail(msg: &str) -> ! {
    eprintln!("qe_oracle_harness: {msg}");
    std::process::exit(2)
}

/// A finite number of the option `key`.
fn number(key: &str, v: &str) -> f64 {
    v.trim()
        .parse()
        .ok()
        .filter(|x: &f64| x.is_finite())
        .unwrap_or_else(|| fail(&format!("{key} takes finite numbers, got {v}")))
}

/// The 0-based atom indices of a comma-separated list for the option `key`.
fn index_list(key: &str, v: &str) -> Vec<usize> {
    v.split(',')
        .map(|x| x.trim().parse().unwrap_or_else(|_| fail(&format!("{key} takes comma-separated atom indices, got {v}"))))
        .collect()
}

fn parse_args() -> Args {
    let argv: Vec<String> = std::env::args().skip(1).collect();
    let mut xyz = None;
    let mut basis = None;
    let mut aux = None;
    let mut kernels = None;
    let mut threads = None;
    let mut nocc = None;
    let mut reps = None;
    let mut build = None;
    let mut orbitals = None;
    let mut multiplicity = 1;
    let mut scf_convergence = None;
    let mut method = None;
    let mut grid_level = None;
    let mut charge: isize = 0;
    let mut ri = None;
    let mut product = None;
    let mut constraints = None;
    let mut solvation = None;
    let mut resolution = None;
    let mut density_file = None;
    let mut md_thermostat = None;
    let mut md_steps = None;
    let mut md_temperature = None;
    let mut md_tau = None;
    let mut md_dt = None;
    let mut td = None;
    let mut hessian = None;
    let mut correlation = None;
    let mut oniom_high = None;
    let mut oniom_low = None;
    let mut oniom_model = None;
    let mut fragments = None;
    let mut field = None;
    let mut point_charges = None;
    let mut hubbard = None;
    let mut i = 0;
    while i < argv.len() {
        let key = argv[i].as_str();
        let value = argv
            .get(i + 1)
            .unwrap_or_else(|| fail(&format!("{key} needs a value")))
            .clone();
        let count = |v: &str| -> usize {
            v.parse()
                .unwrap_or_else(|_| fail(&format!("{key} takes a positive integer, got {v}")))
        };
        let real = |v: &str| -> f64 {
            v.parse()
                .ok()
                .filter(|x: &f64| x.is_finite() && *x >= 0.0)
                .unwrap_or_else(|| fail(&format!("{key} takes a non-negative number, got {v}")))
        };
        match key {
            "--xyz" => xyz = Some(value),
            "--basis" => basis = Some(value),
            "--aux" => aux = Some(value),
            "--kernels" => kernels = Some(value.split(',').map(str::to_string).collect::<Vec<_>>()),
            "--threads" => threads = Some(count(&value)),
            "--nocc" => nocc = Some(count(&value)),
            "--reps" => reps = Some(count(&value)),
            "--build" => build = Some(value),
            "--orbitals" => orbitals = Some(value),
            "--multiplicity" => multiplicity = count(&value),
            "--method" => method = Some(value),
            "--grid-level" => grid_level = Some(value.parse().unwrap_or_else(|_| fail(&format!("{key} takes a non-negative integer, got {value}")))),
            "--charge" => charge = value.parse().unwrap_or_else(|_| fail(&format!("{key} takes an integer, got {value}"))),
            "--product" => product = Some(value),
            "--constraints" => constraints = Some(value),
            "--solvation" => {
                if value != "pcm" {
                    fail(&format!("{key} is pcm, got {value}"));
                }
                solvation = Some(value);
            }
            "--resolution" => resolution = Some(real(&value)),
            "--density-file" => density_file = Some(value),
            "--md-thermostat" => {
                if !["nve", "berendsen", "nhc", "csvr"].contains(&value.as_str()) {
                    fail(&format!("{key} is nve, berendsen, nhc or csvr, got {value}"));
                }
                md_thermostat = Some(value);
            }
            "--md-steps" => md_steps = Some(count(&value)),
            "--md-temperature" => md_temperature = Some(real(&value)),
            "--md-tau" => md_tau = Some(real(&value)),
            "--md-dt" => md_dt = Some(real(&value)),
            "--td" => {
                if !["tda", "rpa", "spin_flip", "triplet"].contains(&value.as_str()) {
                    fail(&format!("{key} is tda, rpa, spin_flip or triplet, got {value}"));
                }
                td = Some(value);
            }
            "--hessian" => hessian = Some(value),
            "--oniom-high" => oniom_high = Some(value),
            "--oniom-low" => oniom_low = Some(value),
            "--oniom-model" => oniom_model = Some(index_list(key, &value)),
            "--fragments" => fragments = Some(value.split(';').map(|g| index_list(key, g)).collect()),
            "--field" => {
                let v: Vec<f64> = value.split_whitespace().map(|x| number(key, x)).collect();
                field = Some(<[f64; 3]>::try_from(v).unwrap_or_else(|_| fail(&format!("{key} takes three numbers, got {value}"))));
            }
            "--point-charges" => {
                point_charges = Some(
                    value
                        .split(';')
                        .map(|c| {
                            let v: Vec<f64> = c.split(',').map(|x| number(key, x)).collect();
                            match v[..] {
                                [charge, x, y, z] => ExternalCharge { charge, position: [x, y, z] },
                                _ => fail(&format!("{key} takes q,x,y,z groups separated by semicolons, got {value}")),
                            }
                        })
                        .collect(),
                );
            }
            "--hubbard" => {
                hubbard = Some(
                    value
                        .split(',')
                        .map(|p| match p.split_once(':') {
                            Some((el, u)) if !el.is_empty() => (el.to_string(), number(key, u)),
                            _ => fail(&format!("{key} takes Symbol:U groups separated by commas, got {value}")),
                        })
                        .collect(),
                );
            }
            "--correlation" => {
                if value != "mp2" {
                    fail(&format!("{key} is mp2, got {value}"));
                }
                correlation = Some(value);
            }
            "--ri" => {
                if value != "rij" && value != "rijk" {
                    fail(&format!("{key} is rij or rijk, got {value}"));
                }
                ri = Some(value);
            }
            "--scf-convergence" => {
                let x: f64 = value.parse().unwrap_or_else(|_| {
                    fail(&format!("{key} takes a positive number, got {value}"))
                });
                if !(x > 0.0 && x.is_finite()) {
                    fail(&format!("{key} takes a positive number, got {value}"));
                }
                scf_convergence = Some(x);
            }
            _ => fail(&format!("unknown option {key}")),
        }
        i += 2;
    }
    let args = Args {
        xyz: xyz.unwrap_or_else(|| fail("--xyz is required")),
        basis: basis.unwrap_or_else(|| fail("--basis is required")),
        aux,
        kernels: kernels.unwrap_or_else(|| fail("--kernels is required")),
        threads: threads.unwrap_or_else(|| fail("--threads is required")),
        nocc: nocc.unwrap_or_else(|| fail("--nocc is required")),
        reps: reps.unwrap_or_else(|| fail("--reps is required")),
        build: build.unwrap_or_else(|| fail("--build is required")),
        orbitals,
        multiplicity,
        scf_convergence,
        method,
        grid_level,
        charge,
        ri,
        product,
        constraints,
        solvation,
        resolution,
        density_file,
        md_thermostat,
        md_steps,
        md_temperature,
        md_tau,
        md_dt,
        td,
        hessian,
        correlation,
        oniom_high,
        oniom_low,
        oniom_model,
        fragments,
        field,
        point_charges,
        hubbard,
    };
    if args.threads == 0 || args.nocc == 0 || args.reps == 0 || args.multiplicity == 0 {
        fail("--threads, --nocc, --reps and --multiplicity must be at least 1");
    }
    if args.build != "release" && args.build != "native" {
        fail(&format!("--build is release or native, got {}", args.build));
    }
    for k in &args.kernels {
        if !ALL_KERNELS.contains(&k.as_str()) {
            fail(&format!("unknown kernel {k}"));
        }
        // `scf_dft` runs the PT2 step, and so needs an auxiliary set, for double hybrids only;
        // `g_total` needs one with `--ri`.
        let needs_aux = if k == "scf_dft" {
            args.method.as_deref().is_some_and(|m| is_double_hybrid(&dft_method(m)))
        } else if WHOLE_RUN_KERNELS.contains(&k.as_str()) || HESSIAN_KERNELS.contains(&k.as_str()) || RESPONSE_KERNELS.contains(&k.as_str()) || k == "g_total" {
            args.ri.is_some()
        } else {
            RI_KERNELS.contains(&k.as_str())
        };
        if needs_aux != args.aux.is_some() {
            fail(&format!(
                "kernel {k}: the RI kernels (and `scf_dft` with a double hybrid, `g_total` with --ri) need --aux and the others run without it"
            ));
        }
        if EMBEDDING_KERNELS.contains(&k.as_str()) {
            if args.method.is_some() {
                fail(&format!("kernel {k}: the methods come from --oniom-high and --oniom-low, or are Hartree-Fock"));
            }
            if k != "oniom_total" && args.grid_level.is_some() {
                fail(&format!("kernel {k}: --grid-level is an option of oniom_total only"));
            }
            continue;
        }
        if k == "g_total" || WHOLE_RUN_KERNELS.contains(&k.as_str()) || HESSIAN_KERNELS.contains(&k.as_str()) || RESPONSE_KERNELS.contains(&k.as_str()) {
            if args.grid_level.is_some() != args.method.is_some() {
                fail("kernels g_total, opt_total, neb_total, ts_total, irc_total, hessian_total, freq_ir_total, tddft, polarizability, raman: --grid-level comes with a --method and Hartree-Fock takes neither");
            }
            continue;
        }
        let dft = DFT_KERNELS.contains(&k.as_str());
        if dft != args.grid_level.is_some() || (dft && k != "grid") != args.method.is_some() {
            fail(&format!(
                "kernel {k}: --grid-level belongs to the DFT kernels ({}) and --method to those but grid",
                DFT_KERNELS.join(", ")
            ));
        }
    }
    if args.ri.is_some() && args.kernels.iter().any(|k| k != "g_total") {
        fail("--ri is an option of g_total only");
    }
    if args.product.is_some() != args.kernels.iter().any(|k| k == "neb_total") || (args.product.is_some() && args.kernels.len() != 1) {
        fail("neb_total runs alone and needs --product, an option of neb_total only");
    }
    if args.constraints.is_some() != args.kernels.iter().any(|k| k == "constraint_step") || (args.constraints.is_some() && args.kernels.len() != 1) {
        fail("constraint_step runs alone and needs --constraints, an option of constraint_step only");
    }
    let has = |list: &[&str]| args.kernels.iter().any(|k| list.contains(&k.as_str()));
    let only = |list: &[&str]| args.kernels.iter().all(|k| list.contains(&k.as_str()));
    let embedding = [
        ("oniom_total", args.oniom_high.is_some() && args.oniom_low.is_some() && args.oniom_model.is_some() && args.grid_level.is_some(), "--oniom-high, --oniom-low, --oniom-model and --grid-level"),
        ("bsse_total", args.fragments.is_some(), "--fragments"),
        ("scf_field", args.field.is_some(), "--field"),
        ("scf_charges", args.point_charges.is_some(), "--point-charges"),
        ("scf_hubbard", args.hubbard.is_some(), "--hubbard"),
    ];
    for (k, given, options) in embedding {
        if has(&[k]) != given {
            fail(&format!("{k} needs {options}, options of {k} only"));
        }
    }
    if args.oniom_high.is_some() != args.oniom_low.is_some() || args.oniom_high.is_some() != args.oniom_model.is_some() {
        fail("--oniom-high, --oniom-low and --oniom-model come together");
    }
    if args.solvation.is_some() && !only(SOLVATION_KERNELS) {
        fail(&format!("--solvation is an option of {} only", SOLVATION_KERNELS.join(", ")));
    }
    if args.resolution.is_some() != has(RESOLUTION_KERNELS) || args.resolution == Some(0.0) {
        fail(&format!("--resolution, above 0, is needed by {} and is an option of these only", RESOLUTION_KERNELS.join(", ")));
    }
    if args.density_file.is_some() && (args.multiplicity != 1 || !args.kernels.iter().all(|k| shares_density(k))) {
        fail("--density-file is an option of the analysis and correlation kernels and tddft, at multiplicity 1");
    }
    if args.td.is_some() != has(&["tddft"]) || args.hessian.is_some() != has(&["raman"]) {
        fail("tddft needs --td and raman needs --hessian, options of these only");
    }
    if args.correlation.is_some() && !only(&["opt_total"]) {
        fail("--correlation is an option of opt_total only");
    }
    let md = [args.md_thermostat.is_some(), args.md_steps.is_some(), args.md_temperature.is_some(), args.md_dt.is_some()];
    if has(&["md_total"]) {
        if !md.iter().all(|x| *x) || args.md_steps == Some(0) || args.md_dt == Some(0.0) {
            fail("md_total needs --md-thermostat, --md-steps, --md-temperature and --md-dt");
        }
    } else if md.iter().any(|x| *x) || args.md_tau.is_some() {
        fail("the --md options belong to md_total only");
    }
    // `g_xc_uks` fills the shared orbitals `nocc ± (m − 1)/2` deep for the α and β densities.
    let uks = args.kernels.iter().any(|k| k == "g_xc_uks");
    if uks && (args.multiplicity < 2 || args.kernels.iter().any(|k| k != "g_xc_uks")) {
        fail("g_xc_uks runs alone, with a --multiplicity above 1");
    }
    if uks && (args.multiplicity - 1) / 2 >= args.nocc {
        fail("g_xc_uks needs --nocc above (multiplicity - 1)/2");
    }
    let scf: Vec<&str> = args
        .kernels
        .iter()
        .map(String::as_str)
        .filter(|k| SCF_KERNELS.contains(k) || SETUP_SCF_KERNELS.contains(k) || WHOLE_RUN_KERNELS.contains(k) || ANALYSIS_KERNELS.contains(k) || CORRELATION_KERNELS.contains(k) || RESPONSE_KERNELS.contains(k) || EMBEDDING_KERNELS.contains(k) || ["scf_dft", "scf_pcm", "md_total"].contains(k))
        .collect();
    if scf.is_empty() {
        if args.scf_convergence.is_some() || (args.multiplicity != 1 && !uks) || args.charge != 0 {
            fail("--scf-convergence, --charge and --multiplicity are options of the SCF-based kernels only (and --multiplicity of g_xc_uks)");
        }
    } else {
        if args.scf_convergence.is_none() {
            fail("the SCF-based kernels need --scf-convergence");
        }
        // `scf_dispatch` runs the restricted cycle at multiplicity 1 and the unrestricted one
        // otherwise, so the kernel name and the multiplicity must agree.
        for k in &scf {
            let open = args.multiplicity > 1;
            let bad = match *k {
                "scf_uhf" | "vxc_uks" => !open,
                "scf_dft" | "mp2" | "g_total" | "opt_total" | "neb_total" | "ts_total" | "irc_total" | "hessian_total" | "freq_ir_total" | "bws2" | "tddft" | "polarizability" => false,
                _ => open,
            };
            if bad {
                fail(&format!(
                    "kernel {k} with --multiplicity {}: scf_uhf and vxc_uks need a multiplicity above 1, scf_dft, mp2 and g_total either, the others 1",
                    args.multiplicity
                ));
            }
        }
    }
    args
}

/// Whether the kernel `k` works on the converged result of the setup that `--density-file` may hold.
fn shares_density(k: &str) -> bool {
    ANALYSIS_KERNELS.contains(&k) || CORRELATION_KERNELS.contains(&k) || k == "tddft"
}

/// The oracle's method for a `--method` name.
fn dft_method(name: &str) -> Method {
    match name {
        "lda" => Method::LDA,
        "pbe" => Method::PBE,
        "blyp" => Method::BLYP,
        "b3lyp" => Method::B3LYP,
        "pbe0" => Method::PBE0,
        "tpss" => Method::TPSS,
        "b2plyp" => Method::B2PLYP,
        "mpw2plyp" => Method::MPW2PLYP,
        "dsd-pbep86" => Method::DSDPBEP86,
        _ => fail(&format!("unknown --method {name}")),
    }
}

fn is_double_hybrid(m: &Method) -> bool {
    matches!(m, Method::B2PLYP | Method::MPW2PLYP | Method::DSDPBEP86)
}

/// A JSON string literal; the values written here are ASCII names without quotes or escapes.
fn js(s: &str) -> String {
    assert!(
        s.chars()
            .all(|c| c.is_ascii() && c != '"' && c != '\\' && !c.is_control()),
        "unexpected character in {s:?}"
    );
    format!("\"{s}\"")
}

/// A JSON number; `{:e}` keeps every significant digit of an f64 and is valid JSON.
fn jf(x: f64) -> String {
    assert!(x.is_finite(), "non-finite value {x}");
    format!("{x:e}")
}

fn sum_squares(m: &DMatrix<f64>) -> f64 {
    m.iter().map(|x| x * x).sum()
}

/// `½ tr(P X)` for symmetric `P`.
fn half_trace(p: &DMatrix<f64>, x: &DMatrix<f64>) -> f64 {
    0.5 * p.component_mul(x).sum()
}

// The times of the last `time_calls`, in call order, printed as `samples_ns`.
static SAMPLES: Mutex<Vec<u128>> = Mutex::new(Vec::new());

// Criterion's output directory for this process; each `time_calls` uses a new benchmark id in it.
static CRITERION_DIR: Mutex<Option<(PathBuf, usize)>> = Mutex::new(None);

// A first call longer than this (ns) is the kernel's only sample: Criterion is not started.
const SLOW_NS: u128 = 2_000_000_000;

// `--reps 1` (`ONE_CALL`): each kernel runs once, its first call the only sample, and Criterion is
// not started; the capture scripts take the kernels' results this way.
static ONE_CALL: Mutex<bool> = Mutex::new(false);

/// Records the first call's time `ns` as the only sample when it exceeds `SLOW_NS`, or with
/// `--reps 1`.
fn slow_single(ns: u128) -> bool {
    if ns <= SLOW_NS && !*ONE_CALL.lock().unwrap() {
        return false;
    }
    *SAMPLES.lock().unwrap() = vec![ns];
    true
}

/// Times `f`: a first call timed with `Instant`; if it took more than `SLOW_NS` it is the only
/// sample, else Criterion times one untimed warm-up call and `reps` calls. Returns (min, median)
/// in ns and the last result.
fn time_calls<R>(reps: usize, mut f: impl FnMut() -> R) -> (u128, u128, R) {
    let t = Instant::now();
    let first = black_box(f());
    let ns = t.elapsed().as_nanos();
    if slow_single(ns) {
        return (ns, ns, first);
    }
    drop(first);
    let mut last: Option<R> = None;
    let (min, median) = criterion_times(reps, |g, id| {
        g.bench_function(id, |b| b.iter(|| last = Some(black_box(f()))));
    });
    (min, median, last.unwrap())
}

/// As `time_calls`, with an untimed `setup` before every call: each timed call is `routine` on a
/// fresh setup value, so every call starts from the same state. `routine` returns a value to drop
/// after the timing (what it consumed) and its result.
fn time_calls_batched<S, D, R>(
    reps: usize,
    mut setup: impl FnMut() -> S,
    mut routine: impl FnMut(S) -> (D, R),
) -> (u128, u128, R) {
    let s = setup();
    let t = Instant::now();
    let (d, first) = black_box(routine(s));
    let ns = t.elapsed().as_nanos();
    drop(d);
    if slow_single(ns) {
        return (ns, ns, first);
    }
    drop(first);
    let mut last: Option<R> = None;
    let (min, median) = criterion_times(reps, |g, id| {
        g.bench_function(id, |b| {
            b.iter_batched(
                &mut setup,
                |s| {
                    let (d, r) = routine(s);
                    last = Some(black_box(r));
                    d
                },
                BatchSize::PerIteration,
            )
        });
    });
    (min, median, last.unwrap())
}

/// Runs the one benchmark `bench` adds to the group under the given id, and returns the (min,
/// median) of its per-call times in ns, leaving them in call order in `SAMPLES`.
fn criterion_times(
    reps: usize,
    bench: impl FnOnce(&mut BenchmarkGroup<'_, WallTime>, &str),
) -> (u128, u128) {
    assert!(
        reps >= 10,
        "--reps must be at least 10: Criterion takes at least 10 samples"
    );
    let (dir, id) = {
        let mut g = CRITERION_DIR.lock().unwrap();
        let (d, n) = g.get_or_insert_with(|| {
            (
                std::env::temp_dir().join(format!("qe_oracle_criterion_{}", std::process::id())),
                0,
            )
        });
        *n += 1;
        (d.clone(), format!("k{}", n))
    };
    {
        let mut c = Criterion::default()
            .sample_size(reps)
            .warm_up_time(Duration::from_nanos(1))
            .measurement_time(Duration::from_nanos(1))
            .without_plots()
            .output_directory(&dir);
        let mut g = c.benchmark_group("oracle");
        g.sampling_mode(SamplingMode::Flat);
        bench(&mut g, &id);
        g.finish();
    }
    let path = dir.join("oracle").join(&id).join("new").join("sample.json");
    let sample: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
    let iters = sample["iters"].as_array().unwrap();
    let times = sample["times"].as_array().unwrap();
    assert!(
        iters.iter().all(|i| i.as_f64() == Some(1.0)),
        "Criterion ran more than one call per sample"
    );
    let mut ns: Vec<u128> = times
        .iter()
        .map(|t| t.as_f64().unwrap().round() as u128)
        .collect();
    assert_eq!(ns.len(), reps);
    *SAMPLES.lock().unwrap() = ns.clone();
    ns.sort_unstable();
    let median = if reps % 2 == 1 {
        ns[reps / 2]
    } else {
        (ns[reps / 2 - 1] + ns[reps / 2]) / 2
    };
    (ns[0], median)
}

struct Setup {
    atoms: Vec<Atom>,
    shells: Vec<Shell>,
    aux: Vec<Shell>,
    s: DMatrix<f64>,
    h: DMatrix<f64>,
    nelec: usize,
    p: DMatrix<f64>,
    c: DMatrix<f64>,
    schwarz: Vec<Vec<f64>>,
    scf: Option<ScfSetup>,
    /// The converged Hartree-Fock (`mp2`) or Kohn-Sham (`vxc_rks`, `vxc_uks`) result the DFT and MP2
    /// kernels start from, built untimed.
    reference: Option<ScfResult>,
    /// The C-PCM state with its point integrals and charges at the guess density, kept by `pcm_first` or built
    /// by `warm_pcm` for `pcm_iter` and `g_pcm`.
    pcm: RefCell<Option<PcmState>>,
}

/// The inputs of the SCF step kernels, from plain Roothaan iterations (no DIIS, damping or level
/// shift) started at the oracle's GWH density `P_0`: for `k = 1, 2, …`,
/// `F_k = H + J(P_{k-1}) − ½ K(P_{k-1})` (`build_jk_symmetric_with_schwarz`, the oracle's exact
/// J/K), the DIIS error `e_k = F_k P_{k-1} S − S P_{k-1} F_k` (the oracle's), `C_k` from
/// `solve_roothaan(F_k, S)` and `P_k = 2 C_k,occ C_k,occᵀ` (`faer_build_density`). Index `k − 1`
/// of `f` and `e` holds iteration `k`; index `k` of `p` holds `P_k`; `c_n` is `C_n` for
/// `n = SCF_SETUP_ITERATIONS`. With `diis`, the iterations continue past `n` until the oracle's
/// push rule (`diis_push`) holds `DIIS_STORED` pairs: `diis_pairs` are their indices, and the pair
/// after the last of them is the one the `diis` kernel pushes.
struct ScfSetup {
    x: DMatrix<f64>,
    s_half: DMatrix<f64>,
    f: Vec<DMatrix<f64>>,
    e: Vec<DMatrix<f64>>,
    p: Vec<DMatrix<f64>>,
    c_n: DMatrix<f64>,
    diis_pairs: Vec<usize>,
}

/// The Roothaan iterations `scf_setup` runs at most while it fills the DIIS subspace.
const DIIS_SETUP_MAX_ITERATIONS: usize = 100;

/// The oracle's `Diis::push` rule (`scf/diis.rs`) on the indices `stored` into `norms` (the
/// Frobenius norms of the error matrices): append `k`, then drop the oldest while more than
/// `min(max_vecs, 6)` are stored, or more than 3 with the oldest norm above 20 times the smallest
/// norm taken after the append.
fn diis_push(stored: &mut Vec<usize>, k: usize, norms: &[f64], max_vecs: usize) {
    stored.push(k);
    let min_err = stored
        .iter()
        .map(|&i| norms[i])
        .fold(f64::INFINITY, f64::min);
    while stored.len() > max_vecs.min(6) || (stored.len() > 3 && norms[stored[0]] > 20.0 * min_err)
    {
        stored.remove(0);
    }
}

fn scf_setup(
    shells: &[Shell],
    s: &DMatrix<f64>,
    h: &DMatrix<f64>,
    schwarz: &[Vec<f64>],
    nocc: usize,
    with_diis: bool,
) -> ScfSetup {
    let (x, s_half) = faer_symmetric_orthogonalizer(s, 1e-10);
    let (p0, _) = gwh_guess(h, s, 2 * nocc);
    let mut f = Vec::new();
    let mut e = Vec::new();
    let mut norms = Vec::new();
    let mut p = vec![p0];
    let mut c_n = DMatrix::zeros(0, 0);
    let mut stored: Vec<usize> = Vec::new();
    let mut diis_pairs: Option<Vec<usize>> = None;
    loop {
        let k = f.len() + 1;
        let done_steps = k > SCF_SETUP_ITERATIONS;
        // The subspace is ready, and the next pair (index `f.len() - 1`) exists.
        let done_diis = !with_diis || diis_pairs.is_some();
        if done_steps && done_diis {
            break;
        }
        if k > DIIS_SETUP_MAX_ITERATIONS {
            fail(&format!(
                "diis: {DIIS_SETUP_MAX_ITERATIONS} Roothaan iterations never left {DIIS_STORED} pairs stored under the oracle's push rule"
            ));
        }
        let prev = p.last().unwrap();
        let (j, kk) = build_jk_symmetric_with_schwarz(shells, prev, schwarz);
        let fk = h + &j - 0.5 * &kk;
        let ek = &fk * prev * s - s * prev * &fk;
        let (ck, _) = solve_roothaan(&fk, s);
        let pk = faer_build_density(&ck, nocc, 2.0);
        norms.push(ek.norm());
        f.push(fk);
        e.push(ek);
        p.push(pk);
        if k == SCF_SETUP_ITERATIONS {
            c_n = ck;
        }
        if with_diis && diis_pairs.is_none() {
            // Once DIIS_STORED pairs are stored, this iteration's pair is the timed push, and the
            // stored pairs are those before it.
            if stored.len() == DIIS_STORED {
                diis_pairs = Some(stored.clone());
            } else {
                diis_push(&mut stored, k - 1, &norms, DIIS_STORED);
            }
        }
    }
    let diis_pairs = diis_pairs.unwrap_or_default();
    if with_diis {
        // A fresh `Diis` holding these pairs keeps all of them: re-run the rule as `push` will.
        let mut fresh = Vec::new();
        for &i in &diis_pairs {
            diis_push(&mut fresh, i, &norms, DIIS_STORED);
        }
        assert_eq!(
            fresh, diis_pairs,
            "diis: a fresh subspace does not keep the stored pairs"
        );
        assert_eq!(fresh.len(), DIIS_STORED);
        assert!(diis_pairs.windows(2).all(|w| w[1] == w[0] + 1));
    }
    ScfSetup {
        x,
        s_half,
        f,
        e,
        p,
        c_n,
        diis_pairs,
    }
}

/// The oracle's options for a whole-SCF kernel, as its CLI builds them: `ScfOptions::from_input`
/// on the default `InputFile` with the method (RHF; `scf_dispatch` picks the unrestricted cycle
/// from the multiplicity), `scf_convergence`, the multiplicity, and for the RI kernels `ri_j`,
/// `ri_k` and `aux_basis` set.
fn scf_options(kernel: &str, args: &Args) -> ScfOptions {
    let mut input = InputFile::default();
    input.method = Method::RHF;
    input.scf_convergence = args.scf_convergence.unwrap();
    input.multiplicity = args.multiplicity;
    input.use_ri_j = kernel == "scf_rij" || kernel == "scf_rijk";
    input.use_ri_k = kernel == "scf_rijk";
    input.aux_basis = if input.use_ri_j {
        args.aux.clone()
    } else {
        None
    };
    ScfOptions::from_input(&input)
}

/// The oracle's options for a Kohn-Sham run, as its CLI builds them: `method` (or Hartree-Fock for
/// `None`), `grid_level`, the multiplicity, the charge, `scf_convergence` (the input default when
/// not given), with `--solvation` the C-PCM and, with `--ri`, RI-J (`rij`) or RI-J and RI-K (`rijk`) on `--aux`.
fn dft_options(args: &Args, method: Option<&str>, grid_level: usize) -> ScfOptions {
    let mut input = InputFile::default();
    input.method = method.map_or(Method::RHF, dft_method);
    if let Some(x) = args.scf_convergence {
        input.scf_convergence = x;
    }
    input.multiplicity = args.multiplicity;
    input.charge = i32::try_from(args.charge).unwrap_or_else(|_| fail("--charge out of range"));
    input.grid_level = grid_level;
    input.use_ri_j = args.ri.is_some();
    input.use_ri_k = args.ri.as_deref() == Some("rijk");
    if input.use_ri_j {
        input.aux_basis = args.aux.clone();
    }
    if args.solvation.is_some() {
        input.solvation = SolvationModel::PCM(PcmOptions::default());
    }
    let mut opts = ScfOptions::from_input(&input);
    opts.is_mp2 = args.correlation.is_some();
    opts
}

/// The oracle's XC definition of `--method`.
fn dft_xc(args: &Args) -> XcMethod {
    dft_options(args, args.method.as_deref(), args.grid_level.unwrap())
        .xc_method
        .unwrap_or_else(|| fail("the method has no XC functional"))
}

/// A converged SCF from the in-memory H and S, silent.
fn converge(shells: &[Shell], atoms: &[Atom], nelec: usize, h: &DMatrix<f64>, s: &DMatrix<f64>, opts: &ScfOptions) -> ScfResult {
    let mut writer = OutputWriter::silent();
    scf_dispatch(shells, atoms, nelec, h, s, opts, &mut writer).unwrap_or_else(|e| fail(&format!("setup SCF: {e}")))
}

/// The converged result that several processes share (`shares_density`): read from `--density-file` when that file exists, else
/// converged by `converge` and, with the option, written there (to a temporary name first, so that the file is
/// complete once it exists). A read result holds the energy, the density and the orbitals with `nocc` of them filled.
fn shared_reference(args: &Args, nocc: usize, converge: impl FnOnce() -> ScfResult) -> ScfResult {
    let Some(path) = &args.density_file else { return converge() };
    if std::path::Path::new(path).exists() {
        let s = load_checkpoint(path).unwrap_or_else(|e| fail(&format!("--density-file: {e}")));
        return ScfResult {
            energy: s.energy,
            density: s.density,
            mo_coeffs: s.mo_coeffs,
            occupations: s.mo_energies.as_ref().map(|e| (0..e.len()).map(|i| if i < nocc { 2.0 } else { 0.0 }).collect()),
            mo_energies: s.mo_energies,
            n_iter: s.n_iter,
            ..Default::default()
        };
    }
    let r = converge();
    let snapshot = ScfSnapshot {
        energy: r.energy,
        density: r.density.clone(),
        density_beta: None,
        mo_coeffs: r.mo_coeffs.clone(),
        mo_energies: r.mo_energies.clone(),
        n_iter: r.n_iter,
        is_unrestricted: false,
    };
    let partial = format!("{path}.partial");
    save_checkpoint(&partial, &snapshot).unwrap_or_else(|e| fail(&format!("--density-file: {e}")));
    std::fs::rename(&partial, path).unwrap_or_else(|e| fail(&format!("--density-file: {e}")));
    r
}

fn sum_squares_vec(v: &[f64]) -> f64 {
    v.iter().map(|x| x * x).sum()
}

fn main() {
    let args = parse_args();
    *ONE_CALL.lock().unwrap() = args.reps == 1;
    rayon::ThreadPoolBuilder::new()
        .num_threads(args.threads)
        .build_global()
        .unwrap_or_else(|e| fail(&format!("rayon pool: {e}")));
    let commit = std::env::var("QUANTUM_ENGINE_ORACLE_COMMIT")
        .unwrap_or_else(|_| fail("QUANTUM_ENGINE_ORACLE_COMMIT is not set"));
    if std::env::var("QUANTUM_ENGINE_BASIS_DIR").is_err() {
        fail("QUANTUM_ENGINE_BASIS_DIR is not set");
    }
    let case = std::path::Path::new(&args.xyz)
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or_else(|| fail("--xyz has no file name"))
        .to_string();

    let atoms = read_xyz(&args.xyz).unwrap_or_else(|e| fail(&format!("read_xyz: {e}")));
    let shells = build_shells(&atoms, &args.basis).unwrap_or_else(|e| fail(&format!("basis: {e}")));
    let aux = match &args.aux {
        Some(name) => build_shells(&atoms, name).unwrap_or_else(|e| fail(&format!("aux: {e}"))),
        None => Vec::new(),
    };
    let s = build_overlap_matrix(&shells, None);
    let h = build_one_electron_matrix(&shells, &atoms, &[], None);
    let (c, eps) = solve_roothaan(&h, &s);
    let nao = s.nrows();
    let naux: usize = aux.iter().map(|sh| sh.n_orbitals()).sum();
    if args.nocc >= eps.len() {
        fail(&format!(
            "--nocc {} needs at least {} orbitals",
            args.nocc,
            args.nocc + 1
        ));
    }
    // `--orbitals`: the MO coefficients of a file shared with the QE arm replace this guess's
    // (the gap stays this guess's); `nelec_check` = tr(P S) then also checks the AO order.
    let c = match &args.orbitals {
        Some(path) => read_matrix(path, nao),
        None => c,
    };
    let cocc = c.columns(0, args.nocc).into_owned();
    let p = 2.0 * &cocc * cocc.transpose();
    let gap = eps[args.nocc] - eps[args.nocc - 1];
    let nelec_check = p.component_mul(&s).sum();
    let schwarz = compute_schwarz_bounds(&shells);
    // The electron count `Σ Z − charge`, as the CLI computes it (`runners/mod.rs:248`).
    let z_sum: usize = atoms.iter().map(|a| a.atomic_number).sum();
    let nelec = usize::try_from(z_sum as isize - args.charge)
        .unwrap_or_else(|_| fail(&format!("--charge {} leaves no electrons", args.charge)));
    let wants_step = args
        .kernels
        .iter()
        .any(|k| SCF_STEP_KERNELS.contains(&k.as_str()));
    if wants_step && nelec != 2 * args.nocc {
        fail(&format!(
            "the SCF step kernels are closed-shell: {nelec} electrons, --nocc {}",
            args.nocc
        ));
    }
    let scf = if wants_step {
        let with_diis = args.kernels.iter().any(|k| k == "diis");
        Some(scf_setup(&shells, &s, &h, &schwarz, args.nocc, with_diis))
    } else {
        None
    };
    let reference = args
        .kernels
        .iter()
        .any(|k| SETUP_SCF_KERNELS.contains(&k.as_str()) || shares_density(k))
        .then(|| {
            let opts = dft_options(&args, args.method.as_deref(), args.grid_level.unwrap_or(1));
            shared_reference(&args, nelec / 2, || converge(&shells, &atoms, nelec, &h, &s, &opts))
        });
    let setup = Setup {
        atoms,
        shells,
        aux,
        s,
        h,
        nelec,
        p,
        c,
        schwarz,
        scf,
        reference,
        pcm: RefCell::new(None),
    };

    println!(
        "{{\"arm\": \"oracle\", \"build\": {}, \"commit\": {}, \"case\": {}, \"basis\": {}, \"aux\": {}, \"threads\": {}, \"rayon_threads\": {}, \"nao\": {}, \"naux\": {}, \"nocc\": {}, \"nelec_check\": {}, \"gap\": {}, \"multiplicity\": {}, \"scf_convergence\": {}, \"method\": {}, \"grid_level\": {}, \"charge\": {}, \"ri\": {}, \"solvation\": {}, \"resolution\": {}, \"reference_energy\": {}}}",
        js(&args.build),
        js(&commit),
        js(&case),
        js(&args.basis),
        args.aux.as_deref().map_or("null".to_string(), js),
        args.threads,
        rayon::current_num_threads(),
        nao,
        naux,
        args.nocc,
        jf(nelec_check),
        jf(gap),
        args.multiplicity,
        args.scf_convergence.map_or("null".to_string(), jf),
        args.method.as_deref().map_or("null".to_string(), js),
        args.grid_level.map_or("null".to_string(), |g| g.to_string()),
        args.charge,
        args.ri.as_deref().map_or("null".to_string(), js),
        args.solvation.as_deref().map_or("null".to_string(), js),
        args.resolution.map_or("null".to_string(), jf),
        setup.reference.as_ref().map_or("null".to_string(), |r| jf(r.energy)),
    );

    for kernel in &args.kernels {
        EXTRA.lock().unwrap().clear();
        let (min, median, count, checks) = run_kernel(kernel, &setup, &args);
        let samples = SAMPLES.lock().unwrap().clone();
        let check_fields = match checks.as_slice() {
            [x] => format!("\"check\": {}", jf(*x)),
            [j, k] => format!("\"check_j\": {}, \"check_k\": {}", jf(*j), jf(*k)),
            _ => unreachable!(),
        };
        println!(
            "{{\"arm\": \"oracle\", \"build\": {}, \"case\": {}, \"aux\": {}, \"kernel\": {}, \"threads\": {}, \"reps\": {}, \"min_ns\": {}, \"median_ns\": {}, \"samples_ns\": [{}], \"samples\": {}, \"count\": {}, {}{}}}",
            js(&args.build),
            js(&case),
            args.aux.as_deref().map_or("null".to_string(), js),
            js(kernel),
            args.threads,
            args.reps,
            min,
            median,
            samples
                .iter()
                .map(|t| t.to_string())
                .collect::<Vec<_>>()
                .join(", "),
            samples.len(),
            count,
            check_fields,
            EXTRA.lock().unwrap(),
        );
    }
    // The last line: the process's peak resident memory, read by `oracle_gate.jl` (`json_lines_maxrss`).
    println!("{{\"peak_rss_bytes\": {}}}", peak_rss_bytes());
}

// The fields a kernel adds to its line after `check`, each written as `, "name": value`.
static EXTRA: Mutex<String> = Mutex::new(String::new());

/// Appends the field `name` with the JSON `value` to the current kernel's line.
fn add_field(name: &str, value: String) {
    EXTRA.lock().unwrap().push_str(&format!(", {}: {value}", js(name)));
}

/// A gradient as JSON: one `[x, y, z]` per atom.
fn json_gradient(g: &[[f64; 3]]) -> String {
    let rows: Vec<String> = g.iter().map(|r| format!("[{}, {}, {}]", jf(r[0]), jf(r[1]), jf(r[2]))).collect();
    format!("[{}]", rows.join(", "))
}

/// The process's peak resident memory in bytes, from `getrusage(RUSAGE_SELF)`: `ru_maxrss` is in
/// kilobytes on Linux and in bytes on macOS. `struct rusage` is two `timeval`s and fourteen `long`s
/// on both, so `ru_maxrss` is the fifth 8-byte word.
fn peak_rss_bytes() -> u64 {
    unsafe extern "C" {
        fn getrusage(who: i32, usage: *mut [i64; 18]) -> i32;
    }
    let mut u = [0i64; 18];
    // RUSAGE_SELF is 0 on Linux and macOS.
    if unsafe { getrusage(0, &mut u) } != 0 {
        fail("getrusage failed");
    }
    let maxrss = u64::try_from(u[4]).unwrap_or_else(|_| fail("getrusage: negative ru_maxrss"));
    if cfg!(target_os = "macos") { maxrss } else { maxrss * 1024 }
}

/// The components of the oracle's gradient on the converged `r`, each from the function
/// `compute_gradient_result` (`gradients/total.rs`) or `uhf_gradient` (`gradients/uhf.rs`) calls
/// for it, with the same arguments, in the order of their sum. The XC term of an unrestricted
/// result is `uhf_gradient`'s (α density `P − P_β`); `compute_gradient_result` also computes
/// one with the total density as α and discards it. A solvated result adds `solvation`.
fn gradient_components(sh: &[Shell], atoms: &[Atom], r: &ScfResult, opts: &ScfOptions) -> Vec<(&'static str, Vec<[f64; 3]>)> {
    let n = atoms.len();
    let pc = &opts.point_charges;
    let nuclear = grad_nuclear_repulsion(atoms, pc);
    let one_electron = grad_one_electron(sh, &r.density, atoms, pc);
    let (pulay, two_electron, xc) = match &r.density_beta {
        None => {
            let z_sum: usize = atoms.iter().map(|a| a.atomic_number).sum();
            let pulay = grad_pulay(sh, &r.fock, &r.density, atoms, r.mo_coeffs.as_ref(), r.mo_energies.as_deref(), z_sum / 2);
            let ex = opts.xc_method.as_ref().map_or(1.0, XcMethod::exx);
            let xc = match &opts.xc_method {
                Some(m) => grad_xc_rks(sh, &r.density, atoms, m, opts.grid_level),
                None => vec![[0.0; 3]; n],
            };
            let two = if opts.use_ri_j || opts.use_ri_k {
                let aux_name = opts.aux_basis.as_deref().unwrap_or("def2-SVP-JKFIT");
                let aux = build_shells(atoms, aux_name).unwrap_or_else(|e| fail(&format!("g_total aux: {e}")));
                let mut g = if opts.use_ri_j {
                    grad_ri_j(sh, &aux, &r.density, atoms)
                } else {
                    grad_two_electron_with_fraction(sh, atoms, &r.density, 0.0)
                };
                if opts.use_ri_k {
                    let occ = r.occupations.as_ref().unwrap_or_else(|| fail("g_total: no occupations"));
                    let n_occ = occ.iter().filter(|&&o| o > 0.0).count();
                    let c = r.mo_coeffs.as_ref().unwrap_or_else(|| fail("g_total: no MO coefficients"));
                    let gk = grad_ri_k(sh, &aux, c, n_occ, atoms);
                    for (a, b) in g.iter_mut().zip(&gk) {
                        for k in 0..3 {
                            a[k] += ex * b[k];
                        }
                    }
                }
                g
            } else {
                grad_two_electron_with_fraction(sh, atoms, &r.density, ex)
            };
            (pulay, two, xc)
        }
        Some(pb) => {
            let pa = &r.density - pb;
            let fb = r.fock_beta.as_ref().unwrap_or_else(|| fail("g_total: no β Fock matrix"));
            let ex = opts.exchange_fraction();
            let pulay = grad_pulay_uhf(sh, &pa, &r.fock, pb, fb, atoms);
            let two = grad_two_electron_uhf(sh, atoms, &pa, pb, ex);
            let xc = match &opts.xc_method {
                Some(m) => grad_xc_udft(sh, &pa, pb, atoms, m, opts.grid_level),
                None => vec![[0.0; 3]; n],
            };
            (pulay, two, xc)
        }
    };
    let mut parts = vec![
        ("nuclear", nuclear),
        ("one_electron", one_electron),
        ("two_electron", two_electron),
        ("pulay", pulay),
        ("xc", xc),
    ];
    if let Some(pcm) = &r.pcm_state {
        parts.push(("solvation", pcm.compute_pcm_gradient(atoms, sh, &r.density)));
    }
    parts
}

/// The unique shell quartets of the ERI sweep: `a ≥ b`, `c ≤ a`, `d ≤ (c == a ? b : c)`, kept when
/// `Q_ab Q_cd ≥ SCHWARZ_CUT`.
fn eri_quartets(schwarz: &[Vec<f64>]) -> Vec<(usize, usize, usize, usize)> {
    let ns = schwarz.len();
    let mut q = Vec::new();
    for a in 0..ns {
        for b in 0..=a {
            for c in 0..=a {
                let dmax = if c == a { b } else { c };
                for d in 0..=dmax {
                    if schwarz[a][b] * schwarz[c][d] >= SCHWARZ_CUT {
                        q.push((a, b, c, d));
                    }
                }
            }
        }
    }
    q
}

fn run_kernel(kernel: &str, st: &Setup, args: &Args) -> (u128, u128, usize, Vec<f64>) {
    let reps = args.reps;
    let sh = &st.shells;
    match kernel {
        "overlap" => {
            let (a, b, m) = time_calls(reps, || build_overlap_matrix(sh, None));
            (a, b, 0, vec![sum_squares(&m)])
        }
        "kinetic" => {
            let (a, b, m) = time_calls(reps, || build_kinetic_matrix(sh, None));
            (a, b, 0, vec![sum_squares(&m)])
        }
        "core_hamiltonian" => {
            let (a, b, m) =
                time_calls(reps, || build_one_electron_matrix(sh, &st.atoms, &[], None));
            (a, b, 0, vec![sum_squares(&m)])
        }
        "nuclear_sweep" => {
            let n = sh.len();
            let (a, b, _) = time_calls(reps, || {
                for i in 0..n {
                    for j in 0..=i {
                        black_box(nuclear_attraction_shell_shell(&sh[i], &sh[j], &st.atoms));
                    }
                }
            });
            (a, b, n * (n + 1) / 2, vec![0.0])
        }
        "eri_sweep" => {
            let quartets = eri_quartets(&st.schwarz);
            let (a, b, _) = time_calls(reps, || {
                for &(i, j, k, l) in &quartets {
                    black_box(eri_shell_shell_shell_shell_unscreened(
                        &sh[i], &sh[j], &sh[k], &sh[l],
                    ));
                }
            });
            (a, b, quartets.len(), vec![0.0])
        }
        "ri_2c" => {
            let (a, b, m) = time_calls(reps, || build_2c2e_matrix(&st.aux));
            (a, b, 0, vec![sum_squares(&m)])
        }
        "ri_3c_sweep" => {
            let n = sh.len();
            let (a, b, _) = time_calls(reps, || {
                for sa in &st.aux {
                    for imu in 0..n {
                        for inu in 0..=imu {
                            black_box(calculate_3c2e_tensor(&sh[imu], &sh[inu], sa));
                        }
                    }
                }
            });
            (a, b, st.aux.len() * n * (n + 1) / 2, vec![0.0])
        }
        "jk" => {
            let (a, b, (j, k)) = time_calls(reps, || {
                build_jk_symmetric_with_schwarz(sh, &st.p, &st.schwarz)
            });
            (a, b, 0, vec![half_trace(&st.p, &j), half_trace(&st.p, &k)])
        }
        "j" => {
            let (a, b, j) = time_calls(reps, || {
                build_j_symmetric_with_schwarz(sh, &st.p, &st.schwarz)
            });
            (a, b, 0, vec![half_trace(&st.p, &j)])
        }
        "k" => {
            let (a, b, k) = time_calls(reps, || {
                build_k_symmetric_with_schwarz(sh, &st.p, &st.schwarz)
            });
            (a, b, 0, vec![half_trace(&st.p, &k)])
        }
        // The oracle has one RI-J path; `ri_j_direct` times the same call against QE's direct
        // context.
        "ri_j" | "ri_j_direct" => {
            let ctx = RiContext::new(sh, &st.aux, ComputeMode::CPU);
            let (a, b, j) = time_calls(reps, || ctx.build_j(&st.p));
            (a, b, 0, vec![half_trace(&st.p, &j)])
        }
        // `build_k_ri_mode` rebuilds the metric and every 3-center block on each call, as the
        // oracle's SCF does.
        "ri_k" | "ri_k_direct" => {
            let (a, b, k) = time_calls(reps, || {
                build_k_ri_mode(sh, &st.aux, &st.c, args.nocc, ComputeMode::CPU)
            });
            (a, b, 0, vec![half_trace(&st.p, &k)])
        }
        "mo_ovov" => {
            let (a, b, m) = time_calls(reps, || transform_eri_mo(sh, &st.c, args.nocc));
            (a, b, 0, vec![sum_squares(&m)])
        }
        "mo_oovv" => {
            let (a, b, m) = time_calls(reps, || transform_eri_mo_ijab(sh, &st.c, args.nocc));
            (a, b, 0, vec![sum_squares(&m)])
        }
        // All MOs active (`n_frozen` 0); the metric's inverse square root is setup, as in the
        // oracle's callers, and every call recomputes the 3-center integrals. The check is Σ x² of
        // the occupied-virtual block.
        "ri_mo" => {
            let nvirt = st.c.ncols() - args.nocc;
            let vis = build_2c2e_inv_sqrt(&st.aux);
            let (a, b, t) = time_calls(reps, || {
                build_ri_mo_tensors(sh, &st.aux, &st.c, 0, args.nocc, nvirt, &vis)
            });
            (a, b, 0, vec![sum_squares(&t.b_ia)])
        }
        // Gradients: each check is Σ g² over the atoms and axes. `g_one` is T + V against the
        // density, `g_pulay` the overlap term against the density as W, `g_eri_uhf` the
        // two-electron term with both spin densities P/2.
        "h_overlap" => hessian_blocks(reps, sh, &st.atoms, second_deriv_overlap_shell_shell),
        "h_kinetic" => hessian_blocks(reps, sh, &st.atoms, second_deriv_kinetic_shell_shell),
        "h_nuclear" => hessian_blocks(
            reps,
            sh,
            &st.atoms,
            second_deriv_nuclear_attraction_shell_shell,
        ),
        "g_one" => {
            let (a, b, g) = time_calls(reps, || grad_one_electron(sh, &st.p, &st.atoms, &[]));
            (a, b, 0, vec![sum_squares_grad(&g)])
        }
        "g_pulay" => {
            let (a, b, g) = time_calls(reps, || grad_pulay_with_w(sh, &st.p, &st.atoms));
            (a, b, 0, vec![sum_squares_grad(&g)])
        }
        "g_eri" => {
            let (a, b, g) = time_calls(reps, || {
                grad_two_electron_with_fraction(sh, &st.atoms, &st.p, 1.0)
            });
            (a, b, 0, vec![sum_squares_grad(&g)])
        }
        "g_eri_uhf" => {
            let ph = &st.p * 0.5;
            let (a, b, g) =
                time_calls(reps, || grad_two_electron_uhf(sh, &st.atoms, &ph, &ph, 1.0));
            (a, b, 0, vec![sum_squares_grad(&g)])
        }
        "g_ri_j" => {
            let (a, b, g) = time_calls(reps, || grad_ri_j(sh, &st.aux, &st.p, &st.atoms));
            (a, b, 0, vec![sum_squares_grad(&g)])
        }
        "g_ri_k" => {
            let (a, b, g) =
                time_calls(reps, || grad_ri_k(sh, &st.aux, &st.c, args.nocc, &st.atoms));
            (a, b, 0, vec![sum_squares_grad(&g)])
        }
        // The gradient kernels below print the gradient (`json_gradient`) beside the check Σ g².
        "g_nuc" => {
            let (a, b, g) = time_calls(reps, || grad_nuclear_repulsion(&st.atoms, &[]));
            add_field("gradient", json_gradient(&g));
            (a, b, 0, vec![sum_squares_grad(&g)])
        }
        // The XC gradient at the fixed density `P` of the setup (the shared orbitals with
        // `--orbitals`); the oracle builds the grid of `--grid-level` inside each call.
        "g_xc_rks" => {
            let xc = dft_xc(args);
            let level = args.grid_level.unwrap();
            let (a, b, g) = time_calls(reps, || grad_xc_rks(sh, &st.p, &st.atoms, &xc, level));
            add_field("gradient", json_gradient(&g));
            (a, b, 0, vec![sum_squares_grad(&g)])
        }
        // As `g_xc_rks` with the α and β densities of the same orbitals filled
        // `nocc + (m − 1)/2` and `nocc − (m − 1)/2` deep.
        "g_xc_uks" => {
            let xc = dft_xc(args);
            let level = args.grid_level.unwrap();
            let half = (args.multiplicity - 1) / 2;
            let fill = |n: usize| {
                let co = st.c.columns(0, n).into_owned();
                &co * co.transpose()
            };
            let (pa, pb) = (fill(args.nocc + half), fill(args.nocc - half));
            let (a, b, g) = time_calls(reps, || grad_xc_udft(sh, &pa, &pb, &st.atoms, &xc, level));
            add_field("gradient", json_gradient(&g));
            (a, b, 0, vec![sum_squares_grad(&g)])
        }
        // One `compute_gradient_result` per call on the converged SCF of the setup (`--method`,
        // `--ri`, `--charge`, `--multiplicity`). The line adds the SCF energy, the components
        // (`gradient_components`, untimed, after the timing), the largest |Σ components − gradient|
        // and the peak resident memory of the process.
        "g_total" => {
            let r = st.reference.as_ref().unwrap();
            let opts = dft_options(args, args.method.as_deref(), args.grid_level.unwrap_or(1));
            let (a, b, g) = time_calls(reps, || compute_gradient_result(sh, &st.atoms, r, &opts));
            let parts = gradient_components(sh, &st.atoms, r, &opts);
            let mut residual = 0.0_f64;
            for (i, ga) in g.iter().enumerate() {
                for k in 0..3 {
                    let s: f64 = parts.iter().map(|(_, p)| p[i][k]).sum();
                    residual = residual.max((s - ga[k]).abs());
                }
            }
            let fields: Vec<String> = parts.iter().map(|(name, p)| format!("{}: {}", js(name), json_gradient(p))).collect();
            add_field("energy", jf(r.energy));
            add_field("gradient", json_gradient(&g));
            add_field("components", format!("{{{}}}", fields.join(", ")));
            add_field("component_residual", jf(residual));
            add_field("peak_rss_bytes", peak_rss_bytes().to_string());
            (a, b, 0, vec![sum_squares_grad(&g)])
        }
        // One `compute_numerical_hessian` per call (central differences, `h = 0.001` bohr, each displaced
        // SCF at 1e-10 from the reference density: `vibrations/hessian.rs:37-114`) on the converged SCF of
        // the setup, as `run_frequency` passes it. `count` is 3N, the check the Hessian's sum of squares;
        // the line adds the SCF energy, the Hessian row by row and the peak resident memory.
        "hessian_total" => {
            let r = st.reference.as_ref().unwrap();
            let opts = dft_options(args, args.method.as_deref(), args.grid_level.unwrap_or(1));
            let (a, b, h) = time_calls(reps, || {
                let mut writer = OutputWriter::silent();
                compute_numerical_hessian(&st.atoms, &args.basis, st.nelec, &opts, Some(r), false, &mut writer)
                    .unwrap_or_else(|e| fail(&format!("hessian_total: {e}")))
            });
            add_field("energy", jf(r.energy));
            add_field("hessian", json_rows(&h));
            add_field("peak_rss_bytes", peak_rss_bytes().to_string());
            (a, b, h.nrows(), vec![sum_squares(&h)])
        }
        // The same Hessian, then `calculate_frequencies` and `calculate_ir_intensities` (two SCFs per mode
        // above 50 cm⁻¹ at the options of the arguments from the default guess, `spectroscopy/ir.rs:31-76`),
        // as `run_spectroscopy` calls them (`runners/spectroscopy.rs:180-200`). `count` is 3N, the check
        // the sum of the intensities (km/mol); the line adds the frequencies and intensities.
        "freq_ir_total" => {
            let r = st.reference.as_ref().unwrap();
            let opts = dft_options(args, args.method.as_deref(), args.grid_level.unwrap_or(1));
            let (a, b, (va, ir)) = time_calls(reps, || {
                let mut writer = OutputWriter::silent();
                let h = compute_numerical_hessian(&st.atoms, &args.basis, st.nelec, &opts, Some(r), false, &mut writer)
                    .unwrap_or_else(|e| fail(&format!("freq_ir_total: {e}")));
                let va = calculate_frequencies(&st.atoms, &h);
                let ir = calculate_ir_intensities(&st.atoms, &args.basis, st.nelec, &opts, &va, &mut writer)
                    .unwrap_or_else(|e| fail(&format!("freq_ir_total: {e}")));
                (va, ir)
            });
            add_field("energy", jf(r.energy));
            add_field("frequencies", json_list(&va.frequencies));
            add_field("intensities", json_list(&ir.intensities));
            add_field("peak_rss_bytes", peak_rss_bytes().to_string());
            (a, b, va.frequencies.len(), vec![ir.intensities.iter().sum()])
        }
        // `calculate_frequencies` on the fixed Hessian of `fixed_hessian` for the case's atoms. `count`
        // is 3N, the check Σ ν² (cm⁻²); the line adds the frequencies.
        "frequencies" => {
            let h = fixed_hessian(3 * st.atoms.len());
            let (a, b, va) = time_calls(reps, || calculate_frequencies(&st.atoms, &h));
            add_field("frequencies", json_list(&va.frequencies));
            (a, b, va.frequencies.len(), vec![sum_squares_vec(&va.frequencies)])
        }
        // `calculate_thermodynamics` on the case's atoms with the frequencies `ν_k = 500 + 100 k` cm⁻¹,
        // `k = 1, …, 3N − 6`, electronic energy 0, multiplicity 1 and `THERMO_CONDITIONS`. `count` is the
        // number of frequencies, the check G (Ha); the line adds ZPE, U, H and the entropy terms.
        "thermo" => {
            let n = (3 * st.atoms.len()).checked_sub(6).unwrap_or_else(|| fail("thermo takes the 3N - 6 frequencies of a nonlinear molecule, N ≥ 3"));
            let nu: Vec<f64> = (1..=n).map(|k| 500.0 + 100.0 * k as f64).collect();
            let (t, p, sigma) = THERMO_CONDITIONS;
            let (a, b, th) = time_calls(reps, || calculate_thermodynamics(0.0, &nu, 1, &st.atoms, t, p, sigma));
            add_field("zpe", jf(th.zpe));
            add_field("internal_energy", jf(th.internal_energy));
            add_field("enthalpy", jf(th.enthalpy));
            add_field("s_trans", jf(th.s_trans));
            add_field("s_rot", jf(th.s_rot));
            add_field("s_vib", jf(th.s_vib));
            add_field("s_elec", jf(th.s_elec));
            add_field("s_total", jf(th.entropy));
            (a, b, n, vec![th.gibbs_free_energy])
        }
        // One `optimize_geometry` from the input geometry with the options of the CLI's `optimize`
        // (`runners/geom_opt.rs:19-28`: Cartesian BFGS from the Lindh inverse Hessian, at most 100
        // steps, gradient 4.5e-4, energy 1e-6) and the SCF options of the arguments. The check is
        // the final energy and `count` the optimizer's steps.
        "opt_total" => {
            let opts = dft_options(args, args.method.as_deref(), args.grid_level.unwrap_or(1));
            let opt_opts = OptimizationOptions {
                method: OptimizationMethod::BFGS,
                max_steps: 100,
                grad_tol: 4.5e-4,
                energy_tol: 1e-6,
                step_tol: 1.8e-3,
                use_dispersion: false,
                constraints: ConstraintSet::new(Vec::new()),
            };
            let (a, b, r) = time_calls(reps, || {
                let mut writer = OutputWriter::silent();
                optimize_geometry(&st.atoms, &args.basis, st.nelec, &opts, &opt_opts, &mut writer)
                    .unwrap_or_else(|e| fail(&format!("opt_total: {e}")))
            });
            add_field("converged", r.converged.to_string());
            add_field("peak_rss_bytes", peak_rss_bytes().to_string());
            (a, b, r.num_steps, vec![r.final_energy])
        }
        // One NEB as the CLI's `run neb` runs it (`runners/geom_opt.rs:140-152`): the linear
        // interpolation from the input geometry to `--product`, `NEB_IMAGES` images, spring constant
        // `NEB_K`, climbing image, `NEB_STEPS` steps of size `NEB_STEP_SIZE`. The check is the sum
        // of the final image energies, `count` the number of images; the line adds the energies.
        "neb_total" => {
            let product = read_xyz(args.product.as_deref().unwrap()).unwrap_or_else(|e| fail(&format!("read_xyz --product: {e}")));
            let opts = dft_options(args, args.method.as_deref(), args.grid_level.unwrap_or(1));
            let (a, b, images) = time_calls(reps, || {
                let path = linear_synchronous_transit(&st.atoms, &product, NEB_IMAGES);
                let mut band = NebBand::new(path, NEB_K);
                band.use_climbing_image = true;
                let mut writer = OutputWriter::silent();
                optimize_neb(band, &args.basis, &opts, NEB_STEPS, NEB_STEP_SIZE, &mut writer)
                    .unwrap_or_else(|e| fail(&format!("neb_total: {e}")))
            });
            let e: Vec<String> = images.iter().map(|i| jf(i.energy)).collect();
            add_field("energies", format!("[{}]", e.join(", ")));
            add_field("peak_rss_bytes", peak_rss_bytes().to_string());
            (a, b, images.len(), vec![images.iter().map(|i| i.energy).sum()])
        }
        // One `optimize_saddle_point` from the input geometry as the CLI's `run ts` calls it
        // (`runners/geom_opt.rs:95-107`: at most the input default `max_iterations` (50) steps,
        // gradient 5e-4, the other options at their defaults). The check is the final energy and
        // `count` the steps.
        "ts_total" => {
            let opts = dft_options(args, args.method.as_deref(), args.grid_level.unwrap_or(1));
            let opt_opts = OptimizationOptions { max_steps: TS_MAX_STEPS, grad_tol: 5e-4, ..Default::default() };
            let (a, b, r) = time_calls(reps, || {
                let mut writer = OutputWriter::silent();
                optimize_saddle_point(&st.atoms, &args.basis, st.nelec, &opts, &opt_opts, &mut writer)
                    .unwrap_or_else(|e| fail(&format!("ts_total: {e}")))
            });
            add_field("converged", r.converged.to_string());
            add_field("peak_rss_bytes", peak_rss_bytes().to_string());
            (a, b, r.num_steps, vec![r.final_energy])
        }
        // One `compute_irc` from the input geometry as the CLI's `run irc` calls it
        // (`runners/geom_opt.rs:217-236`: the input defaults step 0.10, 30 points, both directions,
        // the transition vector from the Lindh model). The check is the sum of the path's
        // energies and `count` its number of points; the line adds the energies, backward end first.
        "irc_total" => {
            let opts = dft_options(args, args.method.as_deref(), args.grid_level.unwrap_or(1));
            let irc_opts = IrcOptions::default();
            let (a, b, r) = time_calls(reps, || {
                let mut writer = OutputWriter::silent();
                compute_irc(&st.atoms, &args.basis, st.nelec, &opts, &irc_opts, None, &mut writer)
                    .unwrap_or_else(|e| fail(&format!("irc_total: {e}")))
            });
            let e: Vec<String> = r.all_points.iter().map(|p| jf(p.energy)).collect();
            add_field("energies", format!("[{}]", e.join(", ")));
            add_field("peak_rss_bytes", peak_rss_bytes().to_string());
            (a, b, r.all_points.len(), vec![r.all_points.iter().map(|p| p.energy).sum()])
        }
        // The Lindh model inverse Hessian of the case geometry; the check is its sum of squares.
        "lindh" => {
            let (a, b, h) = time_calls(reps, || compute_lindh_inverse_hessian(&st.atoms));
            (a, b, h.nrows(), vec![sum_squares(&h)])
        }
        // The redundant internal coordinates of the case geometry with B and B⁺; `count` is the
        // number of primitives, the check the sum of squares of B⁺.
        "ric_build" => {
            let (a, b, r) = time_calls(reps, || RedundantInternalCoordinates::build(&st.atoms));
            (a, b, r.primitives.len(), vec![sum_squares(&r.b_pinv)])
        }
        // One back-transformation of the internal step `dq = B dx` (`RIC_DX`) from the case geometry: the
        // Newton loop of `RicBfgs::step` (`optimization/ric_bfgs.rs:88-107`, at most 10 iterations,
        // |Δq| < 1e-6), which rebuilds the coordinates at each iterate. `count` is the number of
        // primitives, the check Σ (x − x₀)²; the line adds the iterations run.
        "ric_backtransform" => {
            let ric = RedundantInternalCoordinates::build(&st.atoms);
            let nprim = ric.primitives.len();
            let x0: Vec<f64> = st.atoms.iter().flat_map(|a| a.position).collect();
            let dx = DMatrix::from_fn(x0.len(), 1, |k, _| RIC_DX * ((k + 1) as f64).sin());
            let q_target = DMatrix::from_vec(nprim, 1, ric.q_values.clone()) + &ric.b_matrix * dx;
            let (a, b, (x, iters)) = time_calls(reps, || {
                let mut x_new = x0.clone();
                let mut iters = 0;
                for _ in 0..10 {
                    let current: Vec<Atom> = st.atoms.iter().enumerate()
                        .map(|(i, at)| Atom::new(at.symbol.clone(), at.atomic_number, [x_new[i * 3], x_new[i * 3 + 1], x_new[i * 3 + 2]]))
                        .collect();
                    let ric_k = RedundantInternalCoordinates::build(&current);
                    let delta_q = &q_target - DMatrix::from_vec(nprim, 1, ric_k.q_values);
                    if delta_q.norm() < 1e-6 {
                        break;
                    }
                    let delta_x = &ric_k.b_pinv * delta_q;
                    for (xi, d) in x_new.iter_mut().zip(delta_x.iter()) {
                        *xi += d;
                    }
                    iters += 1;
                }
                (x_new, iters)
            });
            add_field("iterations", iters.to_string());
            let check = x.iter().zip(&x0).map(|(p, q)| (p - q) * (p - q)).sum();
            (a, b, nprim, vec![check])
        }
        // `project_gradient` and `restore_constraints` (10 iterations, 1e-6, as after an optimizer
        // step, `optimization/optimizer.rs:221`) for the constraints of `--constraints`, each held
        // at its value on the case geometry. Both act on the case geometry displaced by
        // 0.02 sin(k + 1) bohr in Cartesian k, with the gradient 0.01 cos(k + 1). `count` is the
        // number of constraints, the check Σ g² + Σ x² after the call.
        "constraint_step" => {
            let set: Vec<Constraint> = args.constraints.as_deref().unwrap().split(';').map(|g| {
                let ix: Vec<usize> = g.split(',').map(|s| s.trim().parse().unwrap_or_else(|_| fail(&format!("--constraints: bad index in {g}")))).collect();
                if ix.iter().any(|&i| i >= st.atoms.len()) {
                    fail(&format!("--constraints: {g} names an atom beyond {}", st.atoms.len()));
                }
                match ix.as_slice() {
                    [i, j] => Constraint::FreezeBond { atom_i: *i, atom_j: *j, target: Some(Primitive::Stretch { i: *i, j: *j }.eval(&st.atoms)) },
                    [i, j, k] => Constraint::FreezeAngle { atom_i: *i, atom_j: *j, atom_k: *k, target: Some(Primitive::Bend { i: *i, j: *j, k: *k }.eval(&st.atoms)) },
                    _ => fail(&format!("--constraints: {g} is neither a bond nor an angle")),
                }
            }).collect();
            let n = set.len();
            let mut cs = ConstraintSet::new(set);
            cs.initialize(&st.atoms);
            let mut displaced = st.atoms.clone();
            for (i, at) in displaced.iter_mut().enumerate() {
                for c in 0..3 {
                    at.position[c] += 0.02 * ((3 * i + c + 1) as f64).sin();
                }
            }
            let g0: Vec<f64> = (0..3 * st.atoms.len()).map(|k| 0.01 * ((k + 1) as f64).cos()).collect();
            let (a, b, (at, g)) = time_calls_batched(
                reps,
                || (displaced.clone(), g0.clone()),
                |(mut at, mut g)| {
                    cs.project_gradient(&at, &mut g);
                    if !cs.restore_constraints(&mut at, 10, 1e-6) {
                        fail("constraint_step: restore_constraints did not converge");
                    }
                    ((), (at, g))
                },
            );
            let check = g.iter().map(|v| v * v).sum::<f64>() + at.iter().flat_map(|x| x.position).map(|v| v * v).sum::<f64>();
            (a, b, n, vec![check])
        }
        // The molecular grid at `--grid-level`: `count` is its point count, the check is
        // Σ w exp(-|r|²) over its points.
        "grid" => {
            let (nr, order) = get_grid_params(args.grid_level.unwrap());
            let (a, b, g) = time_calls(reps, || DftGrid::new(&st.atoms, nr, order));
            let check = g
                .points
                .iter()
                .map(|p| p.weight * (-(p.r[0] * p.r[0] + p.r[1] * p.r[1] + p.r[2] * p.r[2])).exp())
                .sum();
            (a, b, g.len(), vec![check])
        }
        // One restricted XC matrix at the converged density of the method's own SCF; the grid is
        // setup. The check is E_xc.
        "vxc_rks" => {
            let r = st.reference.as_ref().unwrap();
            let xc = dft_xc(args);
            let (nr, order) = get_grid_params(args.grid_level.unwrap());
            let grid = DftGrid::new(&st.atoms, nr, order);
            let (a, b, (_, e)) = time_calls(reps, || {
                build_vxc(sh, &r.density, r.mo_coeffs.as_ref(), Some(args.nocc), &st.atoms, xc.clone(), Some(&grid))
            });
            (a, b, 0, vec![e.exc])
        }
        // As `vxc_rks` with the α and β densities of an unrestricted result.
        "vxc_uks" => {
            let r = st.reference.as_ref().unwrap();
            let xc = dft_xc(args);
            let (nr, order) = get_grid_params(args.grid_level.unwrap());
            let grid = DftGrid::new(&st.atoms, nr, order);
            let d_b = r.density_beta.as_ref().unwrap_or_else(|| fail("vxc_uks: the SCF result has no β density"));
            let d_a = &r.density - d_b;
            let (a, b, (_, _, e)) = time_calls(reps, || {
                build_vxc_uhf(sh, &d_a, d_b, &st.atoms, xc.clone(), Some(&grid))
            });
            (a, b, 0, vec![e.exc])
        }
        // RI-MP2 (frozen core by atom) on the converged Hartree-Fock result; the check is the
        // correlation energy.
        "mp2" => {
            let r = st.reference.as_ref().unwrap();
            let (a, b, e) = time_calls(reps, || {
                calculate_mp2_ri(sh, &st.aux, &st.atoms, r).unwrap_or_else(|e| fail(&format!("mp2: {e}")))
            });
            (a, b, 0, vec![e])
        }
        // One whole Kohn-Sham SCF per call, plus the PT2 step of a double hybrid (`c_MP2` times
        // the RI-MP2 correlation of the converged result); the check is the total energy.
        "scf_dft" => {
            let opts = dft_options(args, args.method.as_deref(), args.grid_level.unwrap());
            let c_mp2 = opts.xc_method.as_ref().map_or(0.0, XcMethod::c_mp2);
            let (a, b, e) = time_calls(reps, || {
                let mut writer = OutputWriter::silent();
                let r = scf_dispatch(sh, &st.atoms, st.nelec, &st.h, &st.s, &opts, &mut writer)
                    .unwrap_or_else(|e| fail(&format!("scf_dft: {e}")));
                if c_mp2 > 0.0 {
                    let e2 = calculate_mp2_ri(sh, &st.aux, &st.atoms, &r)
                        .unwrap_or_else(|e| fail(&format!("scf_dft: {e}")));
                    r.energy + c_mp2 * e2
                } else {
                    r.energy
                }
            });
            (a, b, 0, vec![e])
        }
        k if SCF_STEP_KERNELS.contains(&k) => scf_step_kernel(k, st, args),
        "scf_pcm" | "pcm_setup" | "pcm_first" | "pcm_iter" | "g_pcm" | "sasa" | "cds_gradient" => solvation_kernel(kernel, st, args),
        "md_total" | "vacf" | "vdos" => dynamics_kernel(kernel, st, args),
        "homa" => analysis_kernel(kernel, st, args),
        // The D3 energy and its gradient of the geometry; `count` is the number of atom pairs.
        "d3_energy" => {
            let (a, b, e) = time_calls(reps, || calculate_dispersion_energy(&st.atoms, D3_FUNCTIONAL));
            (a, b, st.atoms.len() * (st.atoms.len() - 1) / 2, vec![e])
        }
        "d3_gradient" => {
            let (a, b, g) = time_calls(reps, || calculate_dispersion_grad(&st.atoms, D3_FUNCTIONAL));
            add_field("gradient", json_gradient(&g));
            (a, b, st.atoms.len() * (st.atoms.len() - 1) / 2, vec![g.iter().flatten().map(|x| x * x).sum::<f64>()])
        }
        k if ANALYSIS_KERNELS.contains(&k) => analysis_kernel(k, st, args),
        k if CORRELATION_KERNELS.contains(&k) => correlation_kernel(k, st, args),
        k if RESPONSE_KERNELS.contains(&k) => response_kernel(k, st, args),
        k if EMBEDDING_KERNELS.contains(&k) => embedding_kernel(k, st, args),
        // One whole SCF from the in-memory H and S per call, populations included (the oracle
        // runs them inside its cycle); check = the total energy, nuclear repulsion included.
        k if SCF_KERNELS.contains(&k) => {
            let opts = scf_options(k, args);
            let (a, b, r) = time_calls(reps, || {
                let mut writer = OutputWriter::silent();
                scf_dispatch(sh, &st.atoms, st.nelec, &st.h, &st.s, &opts, &mut writer)
                    .unwrap_or_else(|e| fail(&format!("{k}: {e}")))
            });
            // QE_HARNESS_PRINT_CHARGES=1 prints the oracle's per-atom charges of the last run to
            // standard error: the reference values for QuantumEngine's population tests.
            if std::env::var("QE_HARNESS_PRINT_CHARGES").as_deref() == Ok("1") {
                for (name, q) in [
                    ("mulliken", &r.mulliken_charges),
                    ("lowdin", &r.lowdin_charges),
                    ("ddapc", &r.ddapc_charges),
                    ("bloechl", &r.bloechl_charges),
                ] {
                    let q = q.as_ref().unwrap_or_else(|| fail(&format!("{k}: no {name} charges")));
                    let s: Vec<String> = q.iter().map(|v| format!("{v:.15e}")).collect();
                    eprintln!("charges {name} {}", s.join(" "));
                }
            }
            (a, b, 0, vec![r.energy])
        }
        _ => unreachable!(),
    }
}

/// The SCF step kernels on the iterates of `ScfSetup`, with `n = SCF_SETUP_ITERATIONS`: `F_n`,
/// `P_{n-1}` (the density `F_n` is built from) and `C_n`, `P_n` (its orbitals and density). Each
/// check is a sum of squares: of `X` (`orthogonalizer`), of the eigenvalues (`eigen`, `roothaan_x`,
/// `roothaan`, `level_shift`), of the density (`density`, `gwh`), of the extrapolated Fock matrix
/// (`diis`), and of the Mulliken, Löwdin and DDAPC charges together (`populations`).
fn scf_step_kernel(kernel: &str, st: &Setup, args: &Args) -> (u128, u128, usize, Vec<f64>) {
    let reps = args.reps;
    let sc = st.scf.as_ref().unwrap();
    let n = SCF_SETUP_ITERATIONS;
    let f_n = &sc.f[n - 1];
    match kernel {
        "orthogonalizer" => {
            let (a, b, (x, _)) = time_calls(reps, || faer_symmetric_orthogonalizer(&st.s, 1e-10));
            (a, b, 0, vec![sum_squares(&x)])
        }
        "eigen" => {
            let f_ortho = sc.x.transpose() * f_n * &sc.x;
            let (a, b, (vals, _)) = time_calls(reps, || faer_symmetric_eigen_dmatrix(&f_ortho));
            (a, b, 0, vec![vals.iter().map(|x| x * x).sum::<f64>()])
        }
        "roothaan_x" => {
            let (a, b, (_, eps)) = time_calls(reps, || faer_solve_roothaan(f_n, &sc.x));
            (a, b, 0, vec![sum_squares_vec(&eps)])
        }
        "roothaan" => {
            let (a, b, (_, eps)) = time_calls(reps, || solve_roothaan(f_n, &st.s));
            (a, b, 0, vec![sum_squares_vec(&eps)])
        }
        "density" => {
            let (a, b, p) = time_calls(reps, || faer_build_density(&sc.c_n, args.nocc, 2.0));
            (a, b, 0, vec![sum_squares(&p)])
        }
        // `push` takes its matrices by value, and `push` and `extrapolate` change the stored
        // pairs, so every call gets a fresh `Diis` holding the DIIS_STORED pairs of
        // `sc.diis_pairs` and copies of the pair of the next iteration, built untimed. `count` is
        // the number of pairs stored before the timed push.
        "diis" => {
            let next = sc.diis_pairs.last().unwrap() + 1;
            let (a, b, fx) = time_calls_batched(
                reps,
                || {
                    let mut d = Diis::new(DIIS_STORED);
                    for &k in &sc.diis_pairs {
                        d.push(sc.f[k].clone(), sc.e[k].clone());
                    }
                    (d, sc.f[next].clone(), sc.e[next].clone())
                },
                |(mut d, fk, ek)| {
                    d.push(fk, ek);
                    let r = d.extrapolate();
                    (d, r)
                },
            );
            let fx = fx.unwrap_or_else(|| fail("diis: the oracle's extrapolate returned None"));
            (a, b, sc.diis_pairs.len(), vec![sum_squares(&fx)])
        }
        "level_shift" => {
            let (a, b, (_, eps)) = time_calls(reps, || {
                apply_level_shift(
                    f_n,
                    &sc.p[n - 1],
                    &st.s,
                    &sc.x,
                    &sc.s_half,
                    LEVEL_SHIFT,
                    args.nocc,
                )
            });
            (a, b, 0, vec![sum_squares_vec(&eps)])
        }
        "gwh" => {
            let (a, b, (p, _)) = time_calls(reps, || gwh_guess(&st.h, &st.s, st.nelec));
            (a, b, 0, vec![sum_squares(&p)])
        }
        "populations" => {
            let (a, b, pop) = time_calls(reps, || {
                run_population_analysis(&st.atoms, &st.shells, &st.s, &sc.p[n], None)
            });
            let ddapc = pop
                .ddapc_charges
                .as_ref()
                .unwrap_or_else(|| fail("populations: the oracle returned no DDAPC charges"));
            let check = sum_squares_vec(&pop.mulliken_charges)
                + sum_squares_vec(&pop.lowdin_charges)
                + sum_squares_vec(ddapc);
            (a, b, 0, vec![check])
        }
        _ => unreachable!(),
    }
}

/// A JSON number, or `null` for a value that is not finite: the fields a kernel adds beside its check.
fn jx(x: f64) -> String {
    if x.is_finite() { jf(x) } else { "null".to_string() }
}

fn json_nums(v: impl IntoIterator<Item = f64>) -> String {
    format!("[{}]", v.into_iter().map(jx).collect::<Vec<_>>().join(", "))
}

fn json_ints(v: impl IntoIterator<Item = usize>) -> String {
    format!("[{}]", v.into_iter().map(|i| i.to_string()).collect::<Vec<_>>().join(", "))
}

/// Runs `f` in a fresh working directory, which is removed afterwards with the files `f` wrote.
fn in_files_dir<R>(f: impl FnOnce() -> R) -> R {
    let old = std::env::current_dir().unwrap_or_else(|e| fail(&format!("current_dir: {e}")));
    let dir = std::env::temp_dir().join(format!("qe_oracle_files_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap_or_else(|e| fail(&format!("files directory: {e}")));
    std::env::set_current_dir(&dir).unwrap_or_else(|e| fail(&format!("files directory: {e}")));
    let r = f();
    std::env::set_current_dir(old).unwrap_or_else(|e| fail(&format!("current_dir: {e}")));
    let _ = std::fs::remove_dir_all(&dir);
    r
}

/// The C-PCM state at the guess density `st.p`, integrals and charges computed: the one `pcm_first` kept, or a
/// new one (untimed).
fn warm_pcm(st: &Setup) -> PcmState {
    st.pcm.borrow_mut().take().unwrap_or_else(|| {
        let mut s = PcmState::new(&st.atoms, PcmOptions::default());
        s.update_charges(&st.atoms, &st.shells, &st.p);
        s
    })
}

/// The solvation kernels, with `PcmOptions::default()` (ε 78.39, 110 points per sphere). `scf_pcm` is one whole
/// restricted SCF with the C-PCM, its check the total energy. The others work on the guess density `st.p`:
/// `pcm_setup` builds the cavity and its response matrix `B = −f A⁻¹` (`PcmState::new`; `count` the surface
/// points, the check `Σ_ij B_ij`, the total charge at unit potential); `pcm_first` is `update_charges` on a new
/// state, which computes the integrals of every point (the check the energy ½ q·V); `pcm_iter` is
/// `update_charges` and `fock_contribution` with the integrals cached (the check the sum of squares of the
/// Fock contribution); `g_pcm` is `compute_pcm_gradient` on that state (the check its sum of squares).
/// `sasa` and `cds_gradient` are `compute_sasa` and `compute_smd_cds_gradient` with `SmdOptions::default()`
/// (water, probe 0.4 Å, 110 points): the checks are the total area (Å²) and the gradient's sum of squares.
fn solvation_kernel(kernel: &str, st: &Setup, args: &Args) -> (u128, u128, usize, Vec<f64>) {
    let reps = args.reps;
    let sh = &st.shells;
    let atoms = &st.atoms;
    let r = match kernel {
        "scf_pcm" => {
            let mut opts = dft_options(args, None, 1);
            opts.solvation = SolvationModel::PCM(PcmOptions::default());
            let (a, b, r) = time_calls(reps, || {
                let mut writer = OutputWriter::silent();
                scf_dispatch(sh, atoms, st.nelec, &st.h, &st.s, &opts, &mut writer).unwrap_or_else(|e| fail(&format!("scf_pcm: {e}")))
            });
            add_field("solvation_energy", r.solvation_energy.map_or("null".to_string(), jx));
            add_field("iterations", r.n_iter.to_string());
            (a, b, r.pcm_state.as_ref().map_or(0, |p| p.grid.len()), vec![r.energy])
        }
        "pcm_setup" => {
            let (a, b, s) = time_calls(reps, || PcmState::new(atoms, PcmOptions::default()));
            add_field("area", jx(s.grid.iter().map(|t| t.area).sum()));
            (a, b, s.grid.len(), vec![s.b_matrix.sum()])
        }
        "pcm_first" => {
            let fresh = PcmState::new(atoms, PcmOptions::default());
            let (a, b, g) = time_calls_batched(
                reps,
                || fresh.clone(),
                |mut s| {
                    let g = s.update_charges(atoms, sh, &st.p);
                    // The state replaced here is dropped after the timing.
                    (st.pcm.borrow_mut().replace(s), g)
                },
            );
            (a, b, fresh.grid.len(), vec![g])
        }
        "pcm_iter" => {
            let mut s = warm_pcm(st);
            let (a, b, (g, f)) = time_calls(reps, || {
                let g = s.update_charges(atoms, sh, &st.p);
                (g, s.fock_contribution(sh))
            });
            add_field("energy", jx(g));
            add_field("total_charge", jx(s.charges.sum()));
            let n = s.grid.len();
            st.pcm.borrow_mut().replace(s);
            (a, b, n, vec![sum_squares(&f)])
        }
        "g_pcm" => {
            let s = warm_pcm(st);
            let (a, b, g) = time_calls(reps, || s.compute_pcm_gradient(atoms, sh, &st.p));
            add_field("gradient", json_gradient(&g));
            let n = s.grid.len();
            st.pcm.borrow_mut().replace(s);
            (a, b, n, vec![sum_squares_grad(&g)])
        }
        "sasa" => {
            let o = SmdOptions::default();
            let (a, b, (areas, total)) = time_calls(reps, || compute_sasa(atoms, o.probe_radius, o.grid_order));
            let (_, g_cds, tensions) = compute_cds_energy(atoms, &o.solvent, &areas);
            add_field("areas", json_nums(areas));
            add_field("surface_tensions", json_nums(tensions));
            add_field("g_cds", jx(g_cds));
            (a, b, atoms.len(), vec![total])
        }
        "cds_gradient" => {
            let o = SmdOptions::default();
            let (a, b, g) = time_calls(reps, || compute_smd_cds_gradient(atoms, &o));
            add_field("gradient", json_gradient(&g));
            (a, b, atoms.len(), vec![sum_squares_grad(&g)])
        }
        _ => unreachable!(),
    };
    add_field("peak_rss_bytes", peak_rss_bytes().to_string());
    r
}

/// The molecular-dynamics kernels. `md_total` is one `run_bomd` with drift removal, without the velocity
/// spectrum and with a silent writer; `count` is the number of stored frames (`--md-steps`; the run evaluates one
/// geometry more), the check the last frame's potential energy. The line adds every frame's energy (Ha),
/// temperature (K), positions (bohr) and velocities (bohr per atomic time unit), frame by frame and atom by atom,
/// and the masses (amu) of the run. `vacf` is `compute_vacf` on the synthetic trajectory of `VACF_FRAMES`
/// frames and the case's masses, `vdos` `compute_vdos` of that function; the checks are sums of squares and
/// the lines add the arrays.
fn dynamics_kernel(kernel: &str, st: &Setup, args: &Args) -> (u128, u128, usize, Vec<f64>) {
    let reps = args.reps;
    // `run_bomd` gives an element its table lacks the mass 1 (`dynamics/bomd.rs:70-78`).
    let masses: Vec<f64> = st.atoms.iter().map(|a| atomic_mass(a.atomic_number)).map(|m| if m > 0.0 { m } else { 1.0 }).collect();
    let synthetic = || {
        let v: Vec<Vec<[f64; 3]>> = (0..VACF_FRAMES)
            .map(|t| {
                (0..masses.len())
                    .map(|a| std::array::from_fn(|k| (0.05 * (3 * a + k) as f64 * t as f64).cos()))
                    .collect()
            })
            .collect();
        v
    };
    let r = match kernel {
        "md_total" => {
            let opts = dft_options(args, None, 1);
            let md = MdOptions {
                time_step: args.md_dt.unwrap(),
                max_steps: args.md_steps.unwrap(),
                temperature: args.md_temperature.unwrap(),
                thermostat: args.md_thermostat.clone().unwrap(),
                relaxation_time: args.md_tau.unwrap_or(MdOptions::default().relaxation_time),
                nhc_length: 3,
                remove_drift: true,
                compute_vacf: false,
            };
            let (a, b, t) = time_calls(reps, || {
                let mut writer = OutputWriter::silent();
                run_bomd(&st.atoms, &args.basis, st.nelec, &opts, &md, &mut writer).unwrap_or_else(|e| fail(&format!("md_total: {e}")))
            });
            add_field("energies", json_nums(t.energies.iter().copied()));
            add_field("temperatures", json_nums(t.temperatures.iter().copied()));
            add_field("positions", json_nums(t.geometries.iter().flatten().flat_map(|a| a.position)));
            add_field("velocities", json_nums(t.velocities.iter().flatten().flat_map(|v| *v)));
            add_field("masses", json_nums(masses));
            (a, b, t.energies.len(), vec![*t.energies.last().unwrap()])
        }
        "vacf" => {
            let v = synthetic();
            let (a, b, c) = time_calls(reps, || compute_vacf(&v, &masses, VACF_LAGS));
            add_field("masses", json_nums(masses));
            add_field("vacf", json_nums(c.iter().copied()));
            (a, b, c.len(), vec![sum_squares_vec(&c)])
        }
        "vdos" => {
            let c = compute_vacf(&synthetic(), &masses, VACF_LAGS);
            let (a, b, s) = time_calls(reps, || compute_vdos(&c, VDOS_DT, VDOS_MAX, VDOS_STEP));
            add_field("intensities", json_nums(s.intensities.iter().copied()));
            (a, b, s.intensities.len(), vec![sum_squares_vec(&s.intensities)])
        }
        _ => unreachable!(),
    };
    add_field("peak_rss_bytes", peak_rss_bytes().to_string());
    r
}

/// The indices of `N_SAMPLES` points of the grid `origin + (i, j, k) step`, `k` fastest, as described at
/// `N_SAMPLES`.
fn sample_points(atoms: &[Atom], origin: [f64; 3], step: [f64; 3], n: [usize; 3]) -> Vec<usize> {
    let near: Vec<usize> = (0..n[0] * n[1] * n[2])
        .filter(|&i| {
            let ijk = [i / (n[1] * n[2]), (i / n[2]) % n[1], i % n[2]];
            atoms.iter().any(|a| {
                let d2: f64 = (0..3).map(|c| (origin[c] + ijk[c] as f64 * step[c] - a.position[c]).powi(2)).sum();
                d2 < SAMPLE_RADIUS * SAMPLE_RADIUS
            })
        })
        .collect();
    (0..N_SAMPLES.min(near.len())).map(|s| near[s * near.len() / N_SAMPLES.min(near.len())]).collect()
}

/// Adds the grid (`grid_origin`, `grid_step`, `grid_n`), the sampled linear indices (from 0) and each field of
/// `fields` at them to the kernel's line.
fn add_samples(atoms: &[Atom], origin: [f64; 3], step: [f64; 3], n: [usize; 3], fields: &[(&str, &[f64])]) {
    let ix = sample_points(atoms, origin, step, n);
    add_field("grid_origin", json_nums(origin));
    add_field("grid_step", json_nums(step));
    add_field("grid_n", json_ints(n));
    for (name, f) in fields {
        assert_eq!(f.len(), n[0] * n[1] * n[2], "{name}: not a value per grid point");
        add_field(&format!("{name}_samples"), json_nums(ix.iter().map(|&i| f[i])));
    }
    add_field("sample_index", json_ints(ix));
}

/// Adds the critical points and the basin properties of a QTAIM run to the kernel's line: per critical point its
/// position, density, Hessian eigenvalues, signature, Abramov kinetic energy density, bonded atoms (from 0), path
/// length and distance; per atom the integrated properties; and the delocalization matrix row by row.
fn add_qtaim(cps: &[CriticalPoint], basins: &[QtaimBasinResult], delta: Option<&DMatrix<f64>>, poincare_hopf: i32) {
    let null = || "null".to_string();
    let points: Vec<String> = cps
        .iter()
        .map(|c| {
            format!(
                "{{\"position\": {}, \"rho\": {}, \"eigenvalues\": {}, \"signature\": {}, \"g_abramov\": {}, \"bonded_atoms\": {}, \"path_length\": {}, \"distance\": {}}}",
                json_nums(c.position),
                jx(c.rho),
                json_nums(c.hessian_eigenvalues),
                c.signature,
                jx(c.g_kinetic_density()),
                c.bonded_atoms.map_or_else(null, |(i, j)| json_ints([i, j])),
                c.bond_path_length.map_or_else(null, jx),
                c.geometric_distance.map_or_else(null, jx),
            )
        })
        .collect();
    add_field("critical_points", format!("[{}]", points.join(", ")));
    add_field("poincare_hopf_sum", poincare_hopf.to_string());
    let per_atom = |f: fn(&QtaimBasinResult) -> f64| json_nums(basins.iter().map(f));
    add_field("populations", per_atom(|b| b.integrated_electrons));
    add_field("volumes", per_atom(|b| b.basin_volume_bohr3));
    add_field("volumes_001", per_atom(|b| b.volume_001_bohr3));
    add_field("volumes_002", per_atom(|b| b.volume_002_bohr3));
    add_field("energies", per_atom(|b| b.atomic_energy_hartree));
    add_field("entropies", per_atom(|b| b.shannon_entropy));
    add_field("lagrangians", per_atom(|b| b.lagrangian_error));
    add_field("lambda", per_atom(|b| b.localization_index));
    add_field("dipoles", json_nums(basins.iter().flat_map(|b| b.atomic_dipole_au)));
    add_field("quadrupoles", json_nums(basins.iter().flat_map(|b| b.atomic_quadrupole_au.into_iter().flatten())));
    if let Some(d) = delta {
        add_field("delta", json_nums(d.row_iter().flat_map(|r| r.iter().copied().collect::<Vec<_>>())));
    }
}

/// The analysis kernels on the converged density of the setup (`homa` on the geometry alone), each one call of
/// the oracle's function, its exports included:
/// - `cube_total`: `write_cube` as `export_cube` calls it; the check is the sum of the written values, `count` their number;
/// - `density_grid`: `eval_density` on the points of the topology grid at `--resolution` (built untimed); the check `Σ ρ h³`;
/// - `qtaim_total`: `run_qtaim_analysis`; `aimqb_total`: `run_aimqb`; the check is the integrated electrons, `count` the critical points;
/// - `elf_total`: `run_elf_analysis`; the check `Σ ELF h³`, `count` the points;
/// - `nci_total`: `run_nci_analysis_with_options`, defaults but for the spacing; the check is the electrons in the classes, `count` the selected points;
/// - `igmh_total`: `run_igmh_analysis`; the check `Σ δg h³`, `count` the points;
/// - `dual_total`: `compute_dual_descriptor`; the check `Σ_A (f⁺_A)² + (f⁻_A)²`, `count` the points;
/// - `homa`: `run_homa_analysis` with the pairs closer than 1.3 times the sum of the radii of `homa_bonds` as
///   bonds (`count`); the check is the index.
fn analysis_kernel(kernel: &str, st: &Setup, args: &Args) -> (u128, u128, usize, Vec<f64>) {
    let reps = args.reps;
    let sh = &st.shells;
    let atoms = &st.atoms;
    if kernel == "homa" {
        let bonds = homa_bonds(atoms);
        let (a, b, h) = time_calls(reps, || {
            run_homa_analysis(atoms, &bonds, &mut OutputWriter::silent()).unwrap_or_else(|e| fail(&format!("homa: {e}")))
        });
        add_field("geo", jx(h.geo));
        add_field("en", jx(h.en));
        add_field("peak_rss_bytes", peak_rss_bytes().to_string());
        return (a, b, bonds.len(), vec![h.homa]);
    }
    let r = st.reference.as_ref().unwrap();
    let p = &r.density;
    let h = args.resolution.unwrap_or(0.0);
    let stem = "case";
    let result = in_files_dir(|| match kernel {
        "cube_total" => {
            let (a, b, ()) = time_calls(reps, || {
                write_cube("case.cube", atoms, sh, p, [CUBE_POINTS; 3], CUBE_MARGIN).unwrap_or_else(|e| fail(&format!("cube_total: {e}")))
            });
            let c = read_cube("case.cube").unwrap_or_else(|e| fail(&format!("cube_total: {e}")));
            add_samples(atoms, c.origin, c.step, c.grid_size, &[("rho", &c.data)]);
            (a, b, c.data.len(), vec![c.data.iter().sum()])
        }
        "density_grid" => {
            let (origin, n) = topology_grid(atoms, h);
            let mut points = Vec::with_capacity(n[0] * n[1] * n[2]);
            for i in 0..n[0] {
                for j in 0..n[1] {
                    for k in 0..n[2] {
                        let r = [origin[0] + i as f64 * h, origin[1] + j as f64 * h, origin[2] + k as f64 * h];
                        points.push(GridPoint { r, weight: 1.0, host_idx: 0 });
                    }
                }
            }
            let (a, b, rho) = time_calls(reps, || eval_density(sh, p, &points, ComputeMode::CPU));
            add_samples(atoms, origin, [h; 3], n, &[("rho", &rho)]);
            (a, b, rho.len(), vec![rho.iter().sum::<f64>() * h * h * h])
        }
        "qtaim_total" => {
            let (a, b, q) = time_calls(reps, || {
                run_qtaim_analysis(atoms, sh, p, h, ComputeMode::CPU, false, &mut OutputWriter::silent())
                    .unwrap_or_else(|e| fail(&format!("qtaim_total: {e}")))
            });
            add_qtaim(&q.critical_points, &q.basins, q.delocalization_matrix.as_ref(), q.poincare_hopf_sum);
            (a, b, q.critical_points.len(), vec![q.total_integrated_electrons])
        }
        "aimqb_total" => {
            let mut o = AimqbOptions::default();
            o.resolution = h;
            o.ext_opts.resolution = h;
            o.int_opts.resolution = h;
            let (a, b, q) = time_calls(reps, || {
                run_aimqb(atoms, sh, p, Some(r.energy), stem, &o, &mut OutputWriter::silent())
                    .unwrap_or_else(|e| fail(&format!("aimqb_total: {e}")))
            });
            let (ext, int) = (&q.ext_result, &q.int_result);
            add_qtaim(&ext.critical_points, &int.basins, int.delocalization_matrix.as_ref(), ext.poincare_hopf_sum);
            (a, b, ext.critical_points.len(), vec![int.total_electrons])
        }
        "elf_total" => {
            let (a, b, e) = time_calls(reps, || {
                run_elf_analysis(atoms, sh, p, h, &mut OutputWriter::silent()).unwrap_or_else(|e| fail(&format!("elf_total: {e}")))
            });
            add_field("total_electrons", jx(e.total_electrons));
            add_samples(atoms, e.grid_origin, e.grid_step, e.grid_dimensions, &[("elf", &e.elf_grid)]);
            (a, b, e.elf_grid.len(), vec![e.elf_grid.iter().sum::<f64>() * h * h * h])
        }
        "nci_total" => {
            let o = NciOptions { resolution: h, ..Default::default() };
            let (a, b, q) = time_calls(reps, || {
                run_nci_analysis_with_options(atoms, sh, p, ComputeMode::CPU, &o, &mut OutputWriter::silent())
                    .unwrap_or_else(|e| fail(&format!("nci_total: {e}")))
            });
            let classes: Vec<String> = q
                .domains
                .iter()
                .map(|d| {
                    let name = match d.domain_type {
                        NciDomainType::HydrogenBond => "attractive",
                        NciDomainType::VanDerWaals => "weak",
                        NciDomainType::StericRepulsion => "repulsive",
                    };
                    format!(
                        "{{\"class\": {}, \"volume\": {}, \"population\": {}, \"mean\": {}, \"min\": {}, \"max\": {}, \"center\": {}}}",
                        js(name),
                        jx(d.volume_bohr3),
                        jx(d.integrated_electrons),
                        jx(d.average_sign_lambda2_rho),
                        jx(d.min_sign_lambda2_rho),
                        jx(d.max_sign_lambda2_rho),
                        json_nums(d.center_of_mass),
                    )
                })
                .collect();
            add_field("classes", format!("[{}]", classes.join(", ")));
            let (s, l) = (q.full_rdg_grid.as_ref().unwrap(), q.full_sign_rho_grid.as_ref().unwrap());
            add_samples(atoms, q.grid_origin, q.grid_step, q.grid_dimensions, &[("rdg", s), ("sign_rho", l)]);
            (a, b, q.rho.len(), vec![q.domains.iter().map(|d| d.integrated_electrons).sum()])
        }
        "igmh_total" => {
            let (a, b, q) = time_calls(reps, || {
                run_igmh_analysis(atoms, sh, p, h, &mut OutputWriter::silent()).unwrap_or_else(|e| fail(&format!("igmh_total: {e}")))
            });
            add_field("delta_g_inter", jx(q.total_delta_g_inter));
            let pairs: Vec<String> = q
                .pair_interactions
                .iter()
                .map(|t| {
                    // The oracle numbers the atoms from 1.
                    format!(
                        "{{\"atoms\": {}, \"integral\": {}, \"peak\": {}}}",
                        json_ints([t.atom_a - 1, t.atom_b - 1]),
                        jx(t.delta_g_integral),
                        jx(t.peak_dg)
                    )
                })
                .collect();
            add_field("pairs", format!("[{}]", pairs.join(", ")));
            add_samples(
                atoms,
                q.grid_origin,
                q.grid_step,
                q.grid_dimensions,
                &[("delta_g", &q.dg_grid), ("delta_g_inter", &q.dg_inter_grid), ("sign_rho", &q.sign_lambda2_rho_grid)],
            );
            (a, b, q.dg_grid.len(), vec![q.dg_grid.iter().sum::<f64>() * h * h * h])
        }
        "dual_total" => {
            let c = r.mo_coeffs.as_ref().unwrap_or_else(|| fail("dual_total: no orbitals"));
            let (a, b, q) = time_calls(reps, || {
                compute_dual_descriptor(atoms, sh, c, st.nelec / 2, &st.s, &mut OutputWriter::silent())
                    .unwrap_or_else(|e| fail(&format!("dual_total: {e}")))
            });
            add_field("f_plus", json_nums(q.condensed.iter().map(|x| x.f_plus)));
            add_field("f_minus", json_nums(q.condensed.iter().map(|x| x.f_minus)));
            if let Some(e) = &r.mo_energies {
                add_field("mo_energies", json_nums(e.iter().copied()));
            }
            let (fp, fm) = (q.full_f_plus_grid.as_ref().unwrap(), q.full_f_minus_grid.as_ref().unwrap());
            add_samples(atoms, q.grid_origin, q.grid_step, q.grid_dimensions, &[("f_plus", fp), ("f_minus", fm)]);
            (a, b, fp.len(), vec![q.condensed.iter().map(|x| x.f_plus * x.f_plus + x.f_minus * x.f_minus).sum()])
        }
        _ => unreachable!(),
    });
    add_field("peak_rss_bytes", peak_rss_bytes().to_string());
    result
}

/// The origin and point counts of the oracle's topology grid at spacing `h` (`analysis/qtaim.rs:205-229`).
fn topology_grid(atoms: &[Atom], h: f64) -> ([f64; 3], [usize; 3]) {
    let extreme = |c: usize, f: fn(f64, f64) -> f64, start: f64| atoms.iter().map(|a| a.position[c]).fold(start, f);
    let lo: [f64; 3] = std::array::from_fn(|c| extreme(c, f64::min, f64::MAX) - TOPOLOGY_MARGIN);
    let hi: [f64; 3] = std::array::from_fn(|c| extreme(c, f64::max, f64::MIN) + TOPOLOGY_MARGIN);
    (lo, std::array::from_fn(|c| ((hi[c] - lo[c]) / h).ceil() as usize))
}

/// The bonds of `homa`: the pairs closer than 1.3 times the sum of the covalent radii of H (0.31 Å) and C (0.76 Å),
/// in the order of their atoms; for benzene its 12 bonds. Another element is an error.
fn homa_bonds(atoms: &[Atom]) -> Vec<(usize, usize, f32)> {
    let radius = |a: &Atom| match a.atomic_number {
        1 => 0.31,
        6 => 0.76,
        z => fail(&format!("homa: no radius for Z = {z}")),
    };
    let mut bonds = Vec::new();
    for i in 0..atoms.len() {
        for j in i + 1..atoms.len() {
            let d2: f64 = (0..3).map(|c| (atoms[i].position[c] - atoms[j].position[c]).powi(2)).sum();
            if d2.sqrt() < 1.3 * (radius(&atoms[i]) + radius(&atoms[j])) / 0.529177210903 {
                bonds.push((i, j, 1.0));
            }
        }
    }
    bonds
}

/// Runs `f` with the process's standard output sent to a file, and returns its result with what was printed there:
/// the oracle's correlation modules print with `println!`.
fn with_stdout_captured<R>(f: impl FnOnce() -> R) -> (R, String) {
    use std::io::Write;
    use std::os::fd::AsRawFd;
    unsafe extern "C" {
        fn dup(fd: i32) -> i32;
        fn dup2(from: i32, to: i32) -> i32;
        fn close(fd: i32) -> i32;
    }
    let path = std::env::temp_dir().join(format!("qe_oracle_stdout_{}", std::process::id()));
    let file = std::fs::File::create(&path).unwrap_or_else(|e| fail(&format!("stdout file: {e}")));
    std::io::stdout().flush().unwrap();
    let saved = unsafe { dup(1) };
    if saved < 0 || unsafe { dup2(file.as_raw_fd(), 1) } < 0 {
        fail("cannot redirect the standard output");
    }
    let r = f();
    std::io::stdout().flush().unwrap();
    if unsafe { dup2(saved, 1) } < 0 {
        fail("cannot restore the standard output");
    }
    unsafe { close(saved) };
    let text = String::from_utf8_lossy(&std::fs::read(&path).unwrap_or_default()).into_owned();
    let _ = std::fs::remove_file(&path);
    (r, text)
}

/// The energies of the `Iter` lines (`correlation/ccsd.rs:138`) of the first CCSD run printed in `text`.
fn ccsd_iterations(text: &str) -> Vec<f64> {
    text.lines()
        .take_while(|l| !l.contains("FINAL CCSD CORRELATION"))
        .filter_map(|l| l.trim_start().strip_prefix("Iter ")?.split("E corr =").nth(1)?.split('|').next()?.trim().parse().ok())
        .collect()
}

/// The frozen core orbitals the oracle's correlation modules count: 1 per atom from Li to Ne, 5 from Na to Ar.
fn frozen_core(atoms: &[Atom]) -> usize {
    atoms.iter().map(|a| match a.atomic_number { 1..=2 => 0, 3..=10 => 1, 11..=18 => 5, z => fail(&format!("frozen core of Z = {z}")) }).sum()
}

/// The correlation kernels on the converged SCF result of the setup, with the oracle's frozen core and its
/// printed output captured. `drpa` is `calculate_rpa_ri_corr` (the check is E_c), `bws2` `calculate_bws2_ri` (the check is
/// the pair-shifted energy, `count` the pairs), `ccsd_t_total` `calculate_ccsd_ri`, which runs CCSD and (T) (the
/// check is the CCSD energy, `count` the iterations; the line adds their energies and the triples), `ccsd_triples`
/// `compute_rhf_triples_t` with `t1[i, a] = 0.01/(1 + i + a)` and the MP2 `t2`, `ri_mo3` the inverse square root of
/// the metric and the three tensor blocks (the check is their sum of squares). `mp2_density` is `compute_mp2_relaxed_density` (the
/// check is its MP2 energy) and `g_mp2` `compute_mp2_correlation_gradient`, which contains it; both correlate every orbital.
fn correlation_kernel(kernel: &str, st: &Setup, args: &Args) -> (u128, u128, usize, Vec<f64>) {
    let reps = args.reps;
    let sh = &st.shells;
    let atoms = &st.atoms;
    let r = st.reference.as_ref().unwrap();
    let or_fail = |e: String| -> ! { fail(&format!("{kernel}: {e}")) };
    let c = r.mo_coeffs.as_ref().unwrap_or_else(|| fail("no orbitals"));
    let nocc = r.occupations.as_ref().map_or(0, |o| o.iter().filter(|&&x| x > 0.5).count());
    let nvirt = c.ncols() - nocc;
    let core = frozen_core(atoms);
    let nfrozen = if core >= nocc { 0 } else { core };
    let (result, text) = with_stdout_captured(|| match kernel {
        "drpa" => {
            let (a, b, e) = time_calls(reps, || calculate_rpa_ri_corr(sh, &st.aux, atoms, r).unwrap_or_else(|e| or_fail(e)));
            (a, b, 0, vec![e])
        }
        "bws2" => {
            let (a, b, q) = time_calls(reps, || calculate_bws2_ri(sh, &st.aux, atoms, r).unwrap_or_else(|e| or_fail(e)));
            add_field("e_mp2", jx(q.e_mp2));
            add_field("e_bw2", jx(q.e_bw2_standard));
            add_field("max_shift", jx(q.max_pair_shift));
            add_field("pair_energies", json_nums(q.pair_energies.iter().map(|p| p.1)));
            (a, b, q.n_pairs, vec![q.e_bws2])
        }
        "ccsd_t_total" => {
            let (a, b, q) = time_calls(reps, || calculate_ccsd_ri(sh, &st.aux, atoms, r).unwrap_or_else(|e| or_fail(e)));
            add_field("e_triples", jx(q.e_triples));
            (a, b, 0, vec![q.e_ccsd])
        }
        "ccsd_triples" => {
            let vis = build_2c2e_inv_sqrt(&st.aux);
            let t = build_ri_mo_tensors(sh, &st.aux, c, nfrozen, nocc, nvirt, &vis);
            let e = r.mo_energies.as_ref().unwrap_or_else(|| fail("no orbital energies"));
            let no = nocc - nfrozen;
            let t1 = DMatrix::from_fn(no, nvirt, |i, a| 0.01 / (1 + i + a) as f64);
            let t2 = DMatrix::from_fn(no * nvirt, no * nvirt, |ia, jb| {
                let (i, a, j, b) = (ia / nvirt, ia % nvirt, jb / nvirt, jb % nvirt);
                t.get_ia_jb(i, a, j, b) / (e[nfrozen + i] + e[nfrozen + j] - e[nocc + a] - e[nocc + b])
            });
            let (a, b, x) = time_calls(reps, || compute_rhf_triples_t(&t1, &t2, &t, e, nfrozen, no, nvirt));
            (a, b, no, vec![x])
        }
        "ri_mo3" => {
            let (a, b, t) = time_calls(reps, || {
                let vis = build_2c2e_inv_sqrt(&st.aux);
                build_ri_mo_tensors(sh, &st.aux, c, nfrozen, nocc, nvirt, &vis)
            });
            (a, b, t.naux, vec![sum_squares(&t.b_ij) + sum_squares(&t.b_ab) + sum_squares(&t.b_ia)])
        }
        "mp2_density" => {
            let (a, b, d) = time_calls(reps, || compute_mp2_relaxed_density(sh, r).unwrap_or_else(|e| or_fail(e)));
            add_field("density_mo", json_nums(d.d_relaxed_mo.transpose().iter().copied()));
            (a, b, 0, vec![d.e_mp2_corr])
        }
        "g_mp2" => {
            let opts = dft_options(args, None, 1);
            let (a, b, g) = time_calls(reps, || compute_mp2_correlation_gradient(sh, &args.basis, atoms, r, &opts));
            add_field("gradient", json_gradient(&g));
            (a, b, 0, vec![sum_squares_grad(&g)])
        }
        _ => unreachable!(),
    });
    add_field("reference_nocc", nocc.to_string());
    add_field("frozen", nfrozen.to_string());
    let (a, b, mut count, checks) = result;
    if kernel == "ccsd_t_total" {
        let e = ccsd_iterations(&text);
        count = e.len();
        add_field("iteration_energies", json_nums(e));
    }
    add_field("peak_rss_bytes", peak_rss_bytes().to_string());
    (a, b, count, checks)
}

/// The response kernels. `tddft` is `solve_tddft` on the converged SCF of the setup for `--td` `tda`, `rpa` or
/// `spin_flip`, or `solve_tddft_triplets` for `triplet`, `TD_STATES` states; Hartree-Fock is handed over as a functional with
/// exact exchange 1, as `run tddft` does (`runners/spectroscopy.rs:60`). `count` is the number of states and the check the
/// sum of their energies (eV); the line adds energies, strengths and ⟨S²⟩. `polarizability` is `calculate_polarizability`
/// (six SCFs in a field; the check is the trace), `raman` `calculate_raman_activities` on the normal modes of the
/// Hessian in `--hessian` (the check is the sum of the activities, `count` the modes above 50 cm⁻¹).
fn response_kernel(kernel: &str, st: &Setup, args: &Args) -> (u128, u128, usize, Vec<f64>) {
    let reps = args.reps;
    let sh = &st.shells;
    let atoms = &st.atoms;
    let opts = dft_options(args, args.method.as_deref(), args.grid_level.unwrap_or(1));
    let result = match kernel {
        "tddft" => {
            let r = st.reference.as_ref().unwrap();
            let xc = opts.xc_method.clone();
            let td = args.td.as_deref().unwrap();
            let hf = XcMethod::HybridGGA { id_xc: 0, exx: 1.0 };
            let method = xc.clone().unwrap_or(hf);
            let (a, b, q) = time_calls(reps, || {
                let mut writer = OutputWriter::silent();
                match td {
                    "triplet" => solve_tddft_triplets(sh, atoms, r, xc.as_ref(), TD_STATES, &mut writer),
                    "rpa" => solve_tddft(sh, atoms, r, &method, TdMethod::RPA, TD_STATES, &mut writer),
                    "spin_flip" => solve_tddft(sh, atoms, r, &method, TdMethod::SpinFlip, TD_STATES, &mut writer),
                    _ => solve_tddft(sh, atoms, r, &method, TdMethod::TDA, TD_STATES, &mut writer),
                }
            });
            add_field("energies_ev", json_nums(q.energies_ev.iter().copied()));
            add_field("oscillator_strengths", json_nums(q.oscillator_strengths.iter().copied()));
            add_field("rotatory_strengths", json_nums(q.rotatory_strengths.iter().copied()));
            if let Some(s) = &q.s2_values {
                add_field("s2", json_nums(s.iter().copied()));
            }
            (a, b, q.energies_ev.len(), vec![q.energies_ev.iter().sum()])
        }
        "polarizability" => {
            let (a, b, m) = time_calls(reps, || {
                calculate_polarizability(atoms, &args.basis, st.nelec, &opts, &mut OutputWriter::silent())
                    .unwrap_or_else(|e| fail(&format!("polarizability: {e}")))
            });
            add_field("polarizability", json_rows(&m));
            (a, b, 0, vec![m.trace()])
        }
        "raman" => {
            let h = read_matrix(args.hessian.as_deref().unwrap(), 3 * atoms.len());
            let va = calculate_frequencies(atoms, &h);
            let (a, b, q) = time_calls(reps, || {
                calculate_raman_activities(atoms, &args.basis, st.nelec, &opts, &va, &mut OutputWriter::silent())
                    .unwrap_or_else(|e| fail(&format!("raman: {e}")))
            });
            add_field("frequencies", json_nums(q.frequencies.iter().copied()));
            add_field("activities", json_nums(q.activities.iter().copied()));
            (a, b, q.frequencies.iter().filter(|f| **f >= 50.0).count(), vec![q.activities.iter().sum()])
        }
        _ => unreachable!(),
    };
    add_field("peak_rss_bytes", peak_rss_bytes().to_string());
    result
}

/// An `n × n` matrix from a text file of `n` lines of `n` numbers each.
fn read_matrix(path: &str, n: usize) -> DMatrix<f64> {
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| fail(&format!("{path}: {e}")));
    let vals: Vec<f64> = text
        .split_whitespace()
        .map(|t| {
            t.parse()
                .unwrap_or_else(|_| fail(&format!("{path}: not a number: {t}")))
        })
        .collect();
    if vals.len() != n * n {
        fail(&format!(
            "{path}: {} numbers, expected {}",
            vals.len(),
            n * n
        ));
    }
    DMatrix::from_row_slice(n, n, &vals)
}

// Every ordered shell pair through the oracle's per-pair second-derivative function, which returns
// all natoms × natoms 3 × 3 blocks of that pair; check = Σ of the squares of every block entry.
type PairHessian = Vec<Vec<[[DMatrix<f64>; 3]; 3]>>;
fn hessian_blocks(
    reps: usize,
    sh: &[Shell],
    atoms: &[Atom],
    f: fn(&Shell, &Shell, &[Atom]) -> PairHessian,
) -> (u128, u128, usize, Vec<f64>) {
    let (a, b, blocks) = time_calls(reps, || {
        let mut out = Vec::with_capacity(sh.len() * sh.len());
        for si in sh {
            for sj in sh {
                out.push(f(si, sj, atoms));
            }
        }
        out
    });
    let check = blocks
        .iter()
        .flat_map(|p| p.iter().flat_map(|r| r.iter()))
        .flat_map(|blk| blk.iter().flat_map(|row| row.iter()))
        .map(|m| m.iter().map(|x| x * x).sum::<f64>())
        .sum();
    (a, b, 0, vec![check])
}

fn sum_squares_grad(g: &[[f64; 3]]) -> f64 {
    g.iter().flat_map(|r| r.iter()).map(|x| x * x).sum()
}

/// A list of numbers as JSON.
fn json_list(v: &[f64]) -> String {
    format!("[{}]", v.iter().map(|x| jf(*x)).collect::<Vec<_>>().join(", "))
}

/// A matrix as JSON, row by row.
fn json_rows(m: &DMatrix<f64>) -> String {
    let rows: Vec<String> = m.row_iter().map(|r| json_list(&r.iter().copied().collect::<Vec<_>>())).collect();
    format!("[{}]", rows.join(", "))
}

/// The Hessian of the `frequencies` kernel: `H[i, j] = 1/(1 + |i − j|)`, plus `n` on the diagonal
/// (Ha/bohr², positive definite).
fn fixed_hessian(n: usize) -> DMatrix<f64> {
    DMatrix::from_fn(n, n, |i, j| 1.0 / (1.0 + i.abs_diff(j) as f64) + if i == j { n as f64 } else { 0.0 })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_call_over_2_s_is_the_only_sample() {
        let (min, median, r) = time_calls(10, || {
            std::thread::sleep(Duration::from_millis(2100));
            7
        });
        assert_eq!(r, 7);
        let s = SAMPLES.lock().unwrap().clone();
        assert_eq!(s.len(), 1);
        assert!(s[0] > SLOW_NS && min == s[0] && median == s[0]);
    }

    fn atom(symbol: &str, z: usize, position: [f64; 3]) -> Atom {
        Atom::new(symbol.to_string(), z, position)
    }

    /// The fields `f` adds to a kernel's line, parsed.
    fn fields(f: impl FnOnce()) -> serde_json::Value {
        static ONE: Mutex<()> = Mutex::new(());
        let _guard = ONE.lock().unwrap();
        EXTRA.lock().unwrap().clear();
        f();
        let line = format!("{{\"check\": 0e0{}}}", EXTRA.lock().unwrap());
        serde_json::from_str(&line).unwrap()
    }

    #[test]
    fn the_topology_grid_of_water_is_the_oracles() {
        let b = 1.0 / 0.529177210903;
        let water = [
            atom("O", 8, [0.0; 3]),
            atom("H", 1, [0.75701483610432152 * b, 0.0, 0.58593220669305246 * b]),
            atom("H", 1, [-0.75701483610432152 * b, 0.0, 0.58593220669305246 * b]),
        ];
        assert_eq!(topology_grid(&water, 0.15).1, [80, 60, 68]);
    }

    #[test]
    fn samples_lie_near_a_nucleus_and_read_the_field_at_their_index() {
        let atoms = [atom("H", 1, [2.0, 3.0, 4.0])];
        let n = [20, 21, 22];
        let f: Vec<f64> = (0..20 * 21 * 22).map(|i| i as f64).collect();
        let v = fields(|| add_samples(&atoms, [0.0; 3], [0.5; 3], n, &[("rho", &f)]));
        let ix: Vec<usize> = v["sample_index"].as_array().unwrap().iter().map(|x| x.as_u64().unwrap() as usize).collect();
        assert_eq!(ix.len(), N_SAMPLES);
        assert!(ix.windows(2).all(|w| w[0] < w[1]));
        for (s, i) in ix.iter().enumerate() {
            let r = [(i / (21 * 22)) as f64 * 0.5, ((i / 22) % 21) as f64 * 0.5, (i % 22) as f64 * 0.5];
            assert!((r[0] - 2.0).powi(2) + (r[1] - 3.0).powi(2) + (r[2] - 4.0).powi(2) < SAMPLE_RADIUS * SAMPLE_RADIUS);
            assert_eq!(v["rho_samples"][s].as_f64().unwrap(), *i as f64);
        }
        assert_eq!(v["grid_n"][2], 22);
    }

    #[test]
    fn critical_points_and_basins_are_valid_json() {
        let cp = |signature, bonded_atoms| CriticalPoint {
            position: [0.0, 0.5, -1.0],
            rho: 0.25,
            hessian_eigenvalues: [-0.5, -0.5, 0.25],
            signature,
            bond_path: None,
            bonded_atoms,
            bond_path_length: bonded_atoms.map(|_| 1.5),
            geometric_distance: None,
        };
        let basin = |i: usize| QtaimBasinResult {
            atom_index: i,
            integrated_electrons: 1.0 + i as f64,
            bader_charge: 0.0,
            basin_volume_bohr3: 10.0,
            atomic_dipole_au: [0.0, 0.0, i as f64],
            atomic_dipole_debye: [0.0; 3],
            atomic_dipole_magnitude_debye: 0.0,
            atomic_quadrupole_au: [[0.0, 1.0, 2.0], [3.0, 4.0, 5.0], [6.0, 7.0, 8.0]],
            atomic_energy_hartree: f64::NAN,
            shannon_entropy: 0.0,
            volume_001_bohr3: 1.0,
            volume_002_bohr3: 1.0,
            localization_index: 0.5,
            lagrangian_error: 0.0,
        };
        let delta = DMatrix::from_row_slice(2, 2, &[1.0, 2.0, 3.0, 4.0]);
        let v = fields(|| add_qtaim(&[cp(-3, None), cp(-1, Some((0, 1)))], &[basin(0), basin(1)], Some(&delta), 1));
        assert_eq!(v["critical_points"][1]["bonded_atoms"][1], 1);
        assert_eq!(v["critical_points"][1]["path_length"].as_f64(), Some(1.5));
        assert!(v["critical_points"][0]["path_length"].is_null() && v["energies"][0].is_null());
        assert_eq!(v["populations"][1].as_f64(), Some(2.0));
        assert_eq!(v["delta"][1].as_f64(), Some(2.0));
        assert_eq!(v["quadrupoles"][10].as_f64(), Some(1.0));
        assert_eq!(v["dipoles"][5].as_f64(), Some(1.0));
    }

    #[test]
    fn benzene_has_twelve_bonds() {
        let b = 1.0 / 0.529177210903;
        let ring = |r: f64| {
            (0..6).map(move |i| {
                let t = std::f64::consts::PI / 3.0 * i as f64;
                [r * b * t.cos(), r * b * t.sin(), 0.0]
            })
        };
        let atoms: Vec<Atom> = ring(1.40).map(|x| atom("C", 6, x)).chain(ring(2.49).map(|x| atom("H", 1, x))).collect();
        assert_eq!(homa_bonds(&atoms).len(), 12);
    }

    #[test]
    fn a_density_file_holds_the_reference_exactly() {
        let argv = |path: &str| Args {
            xyz: String::new(),
            basis: String::new(),
            aux: None,
            kernels: Vec::new(),
            threads: 1,
            nocc: 1,
            reps: 1,
            build: String::new(),
            orbitals: None,
            multiplicity: 1,
            scf_convergence: None,
            method: None,
            grid_level: None,
            charge: 0,
            ri: None,
            product: None,
            constraints: None,
            solvation: None,
            resolution: None,
            density_file: Some(path.to_string()),
            md_thermostat: None,
            md_steps: None,
            md_temperature: None,
            md_tau: None,
            md_dt: None,
            td: None,
            hessian: None,
            correlation: None,
            oniom_high: None,
            oniom_low: None,
            oniom_model: None,
            fragments: None,
            field: None,
            point_charges: None,
            hubbard: None,
        };
        let path = std::env::temp_dir().join(format!("qe_oracle_density_{}.chk", std::process::id()));
        let args = argv(path.to_str().unwrap());
        let made = || ScfResult {
            energy: -1.0 / 3.0,
            density: DMatrix::from_fn(3, 3, |i, j| ((i * j + 1) as f64).sqrt()),
            mo_coeffs: Some(DMatrix::from_fn(3, 3, |i, j| ((i + 7 * j) as f64).sin())),
            mo_energies: Some(vec![-0.5, 0.1, 0.2]),
            n_iter: 9,
            ..Default::default()
        };
        let first = shared_reference(&args, 1, made);
        let read = shared_reference(&args, 1, || panic!("the file exists"));
        std::fs::remove_file(&path).unwrap();
        assert!(read.energy == first.energy && read.density == first.density && read.mo_coeffs == first.mo_coeffs);
        assert_eq!(read.mo_energies, first.mo_energies);
        assert_eq!(read.occupations, Some(vec![2.0, 0.0, 0.0]));
    }

    #[test]
    fn the_files_directory_is_removed() {
        let dir = in_files_dir(|| {
            std::fs::write("a.cube", "x").unwrap();
            std::env::current_dir().unwrap()
        });
        assert!(!dir.exists());
    }

    #[test]
    fn printed_iterations_are_read_from_the_first_run() {
        let (x, text) = with_stdout_captured(|| {
            use std::io::Write;
            let mut out = std::io::stdout();
            for _ in 0..2 {
                writeln!(out, "    Iter {:2} | E corr = {:18.10} | dE = {:.2e}", 1, -0.125, 1e-3).unwrap();
                writeln!(out, "    Iter {:2} | E corr = {:18.10} | dE = {:.2e}", 12, -0.25, 1e-8).unwrap();
                writeln!(out, "  FINAL CCSD CORRELATION:  {:18.10} Hartree", -0.25).unwrap();
            }
            7
        });
        assert_eq!(x, 7);
        assert_eq!(ccsd_iterations(&text), [-0.125, -0.25]);
    }
}

/// The oracle's method for a layer name of `--oniom-high` and `--oniom-low`: `rhf` or a `--method` name.
fn layer_method(name: &str) -> Method {
    if name == "rhf" { Method::RHF } else { dft_method(name) }
}

/// The input the CLI would build for the case with no `method` line: Hartree-Fock, the arguments'
/// `--scf-convergence`, `--multiplicity`, `--charge` and, with `--grid-level`, the grid level.
fn embedding_input(st: &Setup, args: &Args) -> InputFile {
    let mut input = InputFile::default();
    input.atoms = st.atoms.clone();
    input.basis = args.basis.clone();
    input.method = Method::RHF;
    input.scf_convergence = args.scf_convergence.unwrap();
    input.multiplicity = args.multiplicity;
    input.charge = i32::try_from(args.charge).unwrap_or_else(|_| fail("--charge out of range"));
    if let Some(level) = args.grid_level {
        input.grid_level = level;
    }
    input
}

/// The embedding kernels (`EMBEDDING_KERNELS`). `oniom_total` checks the ONIOM energy and adds the gradient
/// (one `[x, y, z]` per atom) and the peak resident memory; `bsse_total` checks the corrected binding energy
/// and adds the peak resident memory; the three SCF kernels check the total energy, as `scf_rhf` does, from
/// the Hamiltonian built untimed in the setup (with the point charges for `scf_charges`).
fn embedding_kernel(kernel: &str, st: &Setup, args: &Args) -> (u128, u128, usize, Vec<f64>) {
    let reps = args.reps;
    let sh = &st.shells;
    let mut input = embedding_input(st, args);
    match kernel {
        "oniom_total" => {
            input.use_oniom = true;
            input.oniom_options = OniomOptions {
                high_method: layer_method(args.oniom_high.as_deref().unwrap()),
                low_method: layer_method(args.oniom_low.as_deref().unwrap()),
                model_indices: args.oniom_model.clone().unwrap(),
                model_multiplicity: None,
                model_charge: None,
            };
            let (a, b, r) = time_calls(reps, || {
                let mut writer = OutputWriter::silent();
                run_oniom(&input, sh, &mut writer).unwrap_or_else(|e| fail(&format!("oniom_total: {e}")))
            });
            add_field("gradient", json_gradient(&r.gradient));
            add_field("peak_rss_bytes", peak_rss_bytes().to_string());
            (a, b, 0, vec![r.energy])
        }
        "bsse_total" => {
            input.fragments = args.fragments.clone().unwrap();
            let (a, b, e) = time_calls(reps, || {
                let mut writer = OutputWriter::silent();
                run_bsse_correction(&input, &mut writer).unwrap_or_else(|e| fail(&format!("bsse_total: {e}")))
            });
            add_field("peak_rss_bytes", peak_rss_bytes().to_string());
            (a, b, 0, vec![e])
        }
        _ => {
            input.electric_field = args.field;
            input.point_charges = args.point_charges.clone().unwrap_or_default();
            if let Some(u) = &args.hubbard {
                input.hubbard_u = u.iter().cloned().collect();
            }
            let opts = ScfOptions::from_input(&input);
            let h = build_one_electron_matrix(sh, &st.atoms, &input.point_charges, None);
            let (a, b, r) = time_calls(reps, || {
                let mut writer = OutputWriter::silent();
                scf_dispatch(sh, &st.atoms, st.nelec, &h, &st.s, &opts, &mut writer)
                    .unwrap_or_else(|e| fail(&format!("{kernel}: {e}")))
            });
            (a, b, 0, vec![r.energy])
        }
    }
}
