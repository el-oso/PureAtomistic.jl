# Command line

`QuantumEngine.CLI` is the command line of the package, and `quantum_engine`, a Julia app, the program that runs it:

```
quantum_engine run h2.inp
```

## Installation

QuantumEngine and the packages it depends on are not registered, so the app is installed from a checkout of the repository, with Julia 1.13:

```julia
using Pkg
Pkg.Apps.develop(path = "<checkout>/QuantumEngine")
```

This writes the program into the folder `bin` of the first Julia depot, `~/.julia/bin` by default, which has to be in `PATH`. The program runs the code of
the checkout, which has to stay where it is; after a change of that code the next command compiles it again. `Pkg.Apps.rm("quantum_engine")` removes the
program. Apps are an experimental feature of Pkg. Installed this way with Julia 1.13.5 and tried from another folder on `h2.inp`: Linux on x86-64 and macOS on
Apple silicon.

The entry is compiled with every run mode when the package is installed, so a command compiles none of it again. An installation needs 8.6 GiB of free memory on
Linux and 10.0 GiB on macOS. Measured on one Linux host (each command in a fresh process):

| | installation | image | peak memory | `version` | energy of H₂ |
|:--|--:|--:|--:|--:|--:|
| as installed | 223 s | 476 MB | 8.6 GiB | 1.6 s | 1.5 s |
| without the compiled entry | 239 s | 179 MB | 5.8 GiB | 236 s | 235 s |

On an Apple M6 the installation takes 88 s and the image 431 MB.

## Start and first calculation

Whole commands of the installed app on H₂ in STO-3G with Julia 1.13.5: the median of 7 new processes after an untimed one, on a Linux x86-64 host (AMD Ryzen 9
5900X) with a fixed clock of 3.7 GHz and no other job. The first two rows are no commands: Julia with an empty program, and Julia with `using QuantumEngine`.

| | one thread | `--threads=auto` (24) | peak memory, one thread | limit |
|:--|--:|--:|--:|--:|
| Julia alone | 0.12 s | 0.13 s | 164 MB | |
| Julia and the package | 1.61 s | 1.58 s | 525 MB | |
| `version` | 1.62 s | 1.56 s | 525 MB | 2.0 s |
| energy, Hartree–Fock | 1.62 s | 1.58 s | 535 MB | 2.0 s |
| energy, PBE | 1.63 s | 1.63 s | 543 MB | 2.0 s |
| `run opt` | 1.61 s | 1.60 s | 538 MB | |
| `run freq` | 1.62 s | 1.58 s | 550 MB | |
| `aimext` | 1.94 s | 1.67 s | 554 MB | |

Loading the package is 1.5 s of every command. One compilation of the package on this host takes 227 s, with a limit of 5 minutes, a peak memory of 8.3 GiB and an
image of 479 MB. `bench/cli_latency.jl` measures all of these; its records with every sample are `bench/results/cli_latency_*.json`.

## A program without Julia

`julia <checkout>/QuantumEngine/juliac/build.jl` compiles the same command line to a program that runs without Julia, tried on Linux on x86-64. The folder
`QuantumEngine/juliac/build` (179 MB) can be moved as a whole, its program is `bin/quantum_engine`, and `JULIA_NUM_THREADS` sets the number of threads. With one
thread `version` takes 0.03 s, an energy of H₂ 0.03 s with Hartree–Fock and 0.05 s with PBE, and `aimext` 0.37 s (another Linux host than above, AMD Ryzen 5 7640U,
the clock not fixed; `bench/results/cli_latency_executable_2026-12-23.json`).

## Threads and memory

The app starts Julia with `--threads=auto`, one thread for each processor that the system gives the process (two for a core with two hardware threads). Options before a `--` go to Julia, so this run leaves two of eight processors free:

```
quantum_engine --threads=6 -- run h2.inp
```

Without the app, Julia's option `-m` starts the same entry:

```
julia --project=<checkout>/QuantumEngine --threads=6 -m QuantumEngine.CLI run h2.inp
```

OpenBLAS, Julia's library for matrix products, has threads of its own beside these. The command evaluates the exchange-correlation potential with one of them when it
has several workers, because more slow the workers down, and leaves the number as Julia sets it everywhere else, where the fitted exchange gains from them. A number set in
`OPENBLAS_NUM_THREADS`, `GOTO_NUM_THREADS` or `OMP_NUM_THREADS` holds for the whole run, and with another library than OpenBLAS the command changes nothing.

Whole SCF runs in 6-31G with fitted integrals, the grid of level 1 and `energy_tol = 1e-8`, with 6 OpenBLAS threads elsewhere, on an AMD Ryzen 5 7640U, in seconds:

| Molecule and functional | 4 workers | with one thread in the potential | 12 workers | with one thread in the potential |
|:--|--:|--:|--:|--:|
| benzene, PBE | 2.49 | 2.09 (1.19x) | 1.37 | 1.28 (1.07x) |
| benzene, B3LYP | 2.63 | 2.22 (1.18x) | 1.54 | 1.49 (1.03x) |
| tetraglycine, PBE | 26.8 | 19.9 (1.35x) | 14.5 | 12.5 (1.16x) |
| tetraglycine, B3LYP | 37.1 | 31.0 (1.20x) | 25.9 | 24.1 (1.07x) |

These are medians of three rounds with 4 workers and of two with 12. For benzene with B3LYP and 12 workers the rounds with and without the change overlap, so there is no
clear gain. The script is `bench/survey/blas_threads.jl`.

A Julia program that uses the package keeps the number of BLAS threads it has: the number belongs to the process, so the package does not change it. For tetraglycine
with 4 workers, `LinearAlgebra.BLAS.set_num_threads(1)` for the whole run is faster with PBE and slower with B3LYP, whose fitted exchange gains from more threads.

`--memory-limit MB` is the memory of the stored arrays, 512 MB without it.

## The library of the matrix products

Julia computes matrix products and eigenvalues with OpenBLAS. On macOS 13.4 or later, the package AppleAccelerate has Accelerate, the library of the system, compute them, for the
whole process. QuantumEngine does not load it: the first SCF of a process on a Mac without it writes an advice to standard error. In a Julia program, add the package once and load it before the
calculation, before or after QuantumEngine:

```julia
import Pkg; Pkg.add("AppleAccelerate")
using AppleAccelerate
```

The command `quantum_engine` runs in the environment of QuantumEngine, which does not hold AppleAccelerate. Add the package to the default environment of Julia with the first line above, write this line to a
file, here `accelerate.jl` in the home directory,

```julia
push!(LOAD_PATH, "@v#.#"); using AppleAccelerate
```

and have Julia load that file before each command; the words before `--` go to Julia. An alias in the startup file of the shell saves the typing:

```sh
alias quantum_engine='quantum_engine -L "$HOME/accelerate.jl" --'
quantum_engine run water.inp
```

Whole SCF runs in 6-31G with fitted J and K on the grid of level 1, energy threshold 1e-8 Ha, 4 worker threads, on an Apple M6 with macOS 27, Julia 1.13.5, OpenBLAS 0.3.30 and
AppleAccelerate 0.9.0, from the default guess, the atomic densities: the median of 5 runs, of 3 for tetraglycine, the libraries in turn in one warm process, each with the threads it starts with (6 for OpenBLAS). The runs were started from a Julia
program, not by the command, which gives the exchange-correlation potential one thread of OpenBLAS.

| | iterations | OpenBLAS | Accelerate | speed-up |
|:--|--:|--:|--:|--:|
| benzene, PBE | 11 | 1.37 s | 0.99 s | 1.38 |
| benzene, B3LYP | 11 | 1.49 s | 1.12 s | 1.34 |
| tetraglycine, PBE | 22 | 12.8 s | 9.0 s | 1.41 |

The energies of water and benzene agree within 5e-12 Ha and the gradients within 2e-9 Ha/bohr. A basis set with one shell twice, which
only `--lenient` accepts, amplifies the rounding of the products, so that an SCF can fail to converge with Accelerate that converges with OpenBLAS: 36 of 40 runs of water in 6-31G converged within
50 iterations, against 40 of 40.

## Commands and options

The command line is `[COMMAND] [OPTIONS] FILE`. Without a command the file is run. `--help` lists the commands, and `COMMAND --help` the
options of one.

| Command | Runs |
|:--|:--|
| `run FILE` | the input file by its run mode |
| `md FILE` | [`md_from_input`](@ref QuantumEngine.Dynamics.md_from_input), whatever the run mode of the file |
| `aimext FILE` | the report `.ext` of [`analysis_from_input`](@ref QuantumEngine.Analysis.analysis_from_input) |
| `aimint FILE` | the report `.int` |
| `aimqb FILE` | the reports `.ext`, `.int`, `.sum` and `.sumviz` |
| `version` | prints the version |

An option is `--name value`, `--name=value` or `-x value`:

| Option | Value | Effect |
|:--|:--|:--|
| `--method`, `-m` | name | the method |
| `--basis`, `-b` | name | the basis set |
| `--aux-basis` | name | the auxiliary basis set; switches density fitting of J on |
| `--mode`, `-M` | run mode | the run mode, a word of the table below or `singlepoint`, `transition_state` or `uv`; `run` only |
| `--max-iter` | integer | the largest number of SCF iterations |
| `--convergence`, `-c` | number | the convergence threshold of the SCF |
| `--dispersion` | | adds the D3(BJ) dispersion correction |
| `--vdw-kernel` | name | the van der Waals correction |
| `--hubbard` | `Fe:5.0,O:2.0` | Hubbard U in eV by element |
| `--field` | `"X Y Z"` | a uniform electric field in atomic units |
| `--tddft-states` | integer | the number of excited states |
| `--compute-mode` | `cpu`, `gpu`, `hybrid` | where the integrals are computed; a run accepts `cpu` only |
| `--gpu` | | the same as `--compute-mode gpu` |
| `--verbosity`, `-v` | integer | 0 for few lines, 1 for the usual ones, 2 or more for all |
| `--analytical-hessian` | | none: the Hessian is always analytic |
| `--resolution`, `-r` | number | the spacing of the density grid in bohr, 0.15 without it; `aimext`, `aimint` and `aimqb` only |
| `--output`, `-o` | file | the report, a file `*.ext` or `*.int`; `aimext` and `aimint` only |
| `--sumviz` | | none: the `.sumviz` file is always written; `aimqb` only |
| `--lenient` | | reads the input as the reference program does, with warnings |
| `--memory-limit` | MB | the memory of the stored arrays, 512 without it |
| `--help`, `-h` | | prints the options of the command |
| `--kgrid` | | refused: plane waves are not built |
| `--kpath` | | refused: plane waves are not built |
| `--forward-hessian` | | refused: the Hessian is not a finite difference |
| `--no-rcp`, `--no-ccp` | | of `aimext`, refused: without the ring or cage points the Poincaré–Hopf sum of the report can be wrong |
| `--no-deloc` | | of `aimint`, refused: the report always holds the delocalization indices |

The options of the reference program that are refused give the exit code 3, as its commands `gui` and `plot` do. The options without a command in the table belong to
`run` and `md`; the reports take `--lenient`, `--memory-limit` and `--help` of these.

The standard output of a run begins with a line that is not in the log: the version, the file and the number of threads;
`--verbosity 0` leaves it out. The log begins with a summary of the input and the table of the start geometry. It ends with the energy, the number of worker threads and the names of the files written; between them stand the final coordinates, the orbital energies, the
charges and the dipole moment after `sp`, `opt`, `ts` and `neb`, but not with an `oniom` block. Of a band whose highest image is an end point the coordinates alone are printed.

An option that changes a setting of the input file replaces the value in the file; a setting without an option keeps it. `--hubbard` replaces the U of the elements it
names and leaves the others. The changed input passes the checks of an input file, so `--method rhf` on a triplet is an error.
`--lenient` reads the file as the reference program does: what the strict reader refuses and the reference program accepts is a warning on standard error, and a checkpoint that does not
fit the input is one in the log of a single point, which then starts from the guess of the input.

## Run modes

| Run mode | Function |
|:--|:--|
| `sp`, `single_point` | `analysis_from_input` without a report, or `oniom_from_input` for an input with an `oniom` block |
| `opt`, `optimization` | `optimize_from_input`, or `oniom_optimize_from_input` with an `oniom` block |
| `ts`, `saddle` | `ts_from_input` |
| `irc`, `intrinsic_reaction_coordinate` | `irc_from_input` |
| `neb`, `path` | `neb_from_input` |
| `freq`, `frequency`, `optfreq`, `optimize_frequency` | `freq_from_input` |
| `md`, `bomd` | `md_from_input` |
| `qtaim`, `topology`, `aim` | `analysis_from_input`, as `aimqb` |
| `tddft`, `excited` | `tddft_from_input` |
| `bsse`, `counterpoise` | `bsse_from_input` |
| `spectroscopy`, `spec` | `spectroscopy_from_input` |
| `nmr`, `shielding`, `nbo`, `bands`, `band_structure`, `dos` | refused, exit code 3 |

Each function writes its files beside the input file and a log, which is also written to standard output; with `--output` the log
is beside the report. A single point and the reports also write the [Molden and cube files and the checkpoint](analysis.md) that the input asks for. When the input of `opt`, `ts`,
`freq`, `optfreq`, `tddft` or `spectroscopy` has `export_molden` or `export_cube`, a single point at the final geometry follows a converged run, writes these files and continues the log; after `opt` and `ts` it does not repeat the tables of the final results. `neb`, `irc`,
`md`, `bsse` and an input with an `oniom` block refuse both with exit code 3, and every run mode refuses the [settings that no run acts on](input.md#Settings-without-effect).

## Settings of the input file

Every setting, a field of `Input.InputFile`, with its keyword in an [`.inp` file](input.md) and the runs that act on it. A setting that is *refused* ends the run with an
error before it computes, when it has another value than its default. In a run that the table does not name a setting does nothing, as the list of
[settings without effect](input.md#Settings-without-effect) says.

| Setting | Keyword | Acts in |
|:--|:--|:--|
| `atoms` | `geometry` | every run |
| `point_charges` | `charges` | every run; `md` takes them with `remove_drift false` only |
| `product_atoms` | `product_geometry` | `neb` |
| `title` | `title` | none |
| `run_mode` | `run`, `optimize` | every run |
| `charge`, `multiplicity`, `basis`, `method` | the same | every run |
| `scf_convergence`, `conv_tol_density` | the same | the SCF of every run |
| `max_iterations` | `max_iterations` | the SCF of every run, with at least 100 iterations in `md`; also the number of steps of `ts` and `optfreq` |
| `diis_method` | `diis_method` | refused unless `cdiis` |
| `diis_reset_threshold`, `damping`, `smearing`, `level_shift` | `diis_reset`, `damping`, `smearing`, `level_shift` | the SCF of every run |
| `auto_stabilize`, `robust_convergence` | the same | the SCF of every run |
| `guess`, `guess_charges`, `guess_spins` | the same | the SCF of every run |
| `grid_level` | `grid` | Kohn–Sham methods |
| `electric_field` | `field` | `sp`, `bsse` and the reports; refused by `tddft` and the runs that need a gradient |
| `hubbard` | `hubbard` | `sp`, `bsse` and the reports; a U that selects a shell of the basis set is refused by `tddft` and the runs that need a gradient |
| `hubbard_projection` | `hubbard_projection` | the runs with a `hubbard` U |
| `use_ri_j`, `use_ri_k`, `aux_basis` | `ri_j`, `ri_k`, `aux_basis` | the SCF of every run |
| `dispersion`, `vdw_kernel` | the same | every run but `tddft`, which refuses them; a kernel other than `d3bj` is refused |
| `solvation` | `solvation`, `solvent`, `epsilon`, `pcm_radii`, `pcm_grid`, `pcm_switching` | every run but `tddft`, `spectroscopy` and an input with an `oniom` block, which refuse it; the gradient of MP2 and of a double hybrid refuses it too |
| `compute_mode` | `compute_mode`, `gpu` | refused unless `cpu` |
| `checkpoint` | `checkpoint` | written by a single point and the reports, read with `load_checkpoint` |
| `load_checkpoint` | `load_checkpoint` | `sp` and the reports; refused by the others |
| `ts_target_mode`, `ts_trust_radius` | the same | refused |
| `neb_k`, `neb_images`, `climbing_image` | the same | `neb` |
| `temperature` | `temperature` | `freq`, `optfreq`, `md` |
| `pressure`, `symmetry_number` | the same | `freq`, `optfreq` |
| `constraints` | `freeze_atom`, `freeze_bond`, `freeze_angle`, `freeze_dihedral` | `opt`, `ts`, `optfreq`; refused by `irc` |
| `irc_step_size`, `irc_max_points`, `irc_direction` | the same | `irc` |
| `tddft_states` | `tddft_states` | `tddft`, `spectroscopy` |
| `tddft_method`, `tddft_triplets` | the same | `tddft`; refused by `spectroscopy` |
| `compute_soc` | `compute_soc` | refused by `tddft` and `spectroscopy` |
| `md` | `time_step`, `max_steps`, `thermostat`, `thermostat_chain_length`, `thermostat_tau`, `remove_drift`, `md_seed`, `trajectory_file` | `md` |
| `fragments`, `fragment_charges`, `fragment_multiplicities` | the same | `bsse` |
| `oniom` | `oniom`, `oniom_high`, `oniom_low`, `oniom_model`, `oniom_model_charge`, `oniom_model_multiplicity` | `sp`, `opt`; refused by the others |
| `bader_method` | `bader_method` | `qtaim` and the reports |
| `output` | `output` | every run: the name of the log |
| `verbosity` | `verbosity` | every run |
| `population` | `population` | `sp` and the reports |
| `export_molden`, `export_cube` | the same | see [Run modes](#Run-modes) |
| `export_wfx` | `export_wfx` | refused |
| `nbo` | `nbo` | refused |
| `zora`, `use_f12`, `f12_gamma`, `f12_model` | `zora`, `f12`, `f12_gamma`, `f12_model` | refused |
| `admm`, `admm_basis` | the same | refused; `admm_basis` alone does nothing |
| `use_ecp`, `ecp_name` | `ecp`, `ecp_name` | refused |
| `use_dmft`, `dmft_temperature`, `dmft_n_freq`, `dmft_n_bath`, `dmft_u`, `dmft_j` | `dmft`, `dmft_temp`, `dmft_n_freq`, `dmft_n_bath` | refused; without `dmft` the others do nothing |
| `lattice`, `pbc` | `cell`, `pbc` | refused |
| `kpoints`, `kpath`, `dos_k_grid`, `dos_sigma`, `pw_cutoff` | the same | refused |

## Exit codes

| Code | Meaning |
|--:|:--|
| 0 | the run ended |
| 1 | the command line, the input or a file is wrong |
| 2 | the calculation failed, or an optimization or a transition-state search did not converge |
| 3 | the request is not implemented |

An error is one line on standard error; at verbosity 3 and above, given by `--verbosity` or by the input file, its backtrace follows. A command line without a word
prints the usage there, with the code 1. A band that is not converged and a reaction path that ends at its largest number of points give a
warning there and the code 0. An error of any other type is a defect of the program: Julia prints it with its backtrace, and the code is 1.

```@docs
QuantumEngine.CLI
QuantumEngine.CLI.run_command
QuantumEngine.CLI.parse_arguments
QuantumEngine.CLI.Arguments
QuantumEngine.CLI.apply_overrides
QuantumEngine.CLI.usage
QuantumEngine.CLI.exit_code
```
