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

The entry is compiled with every run mode when the package is installed, so a command starts at once. An installation needs 8.6 GiB of free memory on
Linux and 10.0 GiB on macOS. Measured on one Linux host (each command in a fresh process):

| | installation | image | peak memory | `version` | energy of H₂ |
|:--|--:|--:|--:|--:|--:|
| as installed | 223 s | 476 MB | 8.6 GiB | 1.6 s | 1.5 s |
| without the compiled entry | 239 s | 179 MB | 5.8 GiB | 236 s | 235 s |

On an Apple M6 the installation takes 88 s and the image 431 MB.

## Threads and memory

The app starts Julia with `--threads=auto`, one thread for each processor that the system gives the process (two for a core with two hardware threads). Options before a `--` go to Julia, so this run leaves two of eight processors free:

```
quantum_engine --threads=6 -- run h2.inp
```

Without the app, Julia's option `-m` starts the same entry:

```
julia --project=<checkout>/QuantumEngine --threads=6 -m QuantumEngine.CLI run h2.inp
```

`--memory-limit MB` is the memory of the stored arrays, 512 MB without it.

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

An option is `--name value`, `--name=value` or `-x value`. The reports take `--resolution` (`-r`), the grid spacing in bohr, and `aimext`
and `aimint` take `--output` (`-o`), the name of the report.
The standard output of a run begins with a line that is not in the log: the version, the file and the number of threads;
`--verbosity 0` leaves it out. The log ends with the energy, the number of worker threads and the names of the files written.

The options that change a setting of the input file (`--method`, `--basis`, `--mode` and the others that `run --help` lists) replace the value in the
file; a setting without an option keeps it. `--hubbard` replaces the U of the elements it names and leaves the others, and `--aux-basis` also
switches density fitting of J on. The changed input passes the checks of an input file, so `--method rhf` on a triplet is an error.
`--lenient` reads the file as the oracle does: what the strict reader refuses and the oracle accepts is a warning on standard error, and a checkpoint that does not
fit the input is one in the log of a single point, which then starts from the guess of the input.

## Run modes

| Run mode | Function |
|:--|:--|
| `sp` | `analysis_from_input` without a report, or `oniom_from_input` for an input with an `oniom` block |
| `opt` | `optimize_from_input`, or `oniom_optimize_from_input` with an `oniom` block |
| `ts`, `irc`, `neb` | `ts_from_input`, `irc_from_input`, `neb_from_input` |
| `freq`, `optfreq` | `freq_from_input` |
| `md` | `md_from_input` |
| `qtaim` | `analysis_from_input`, as `aimqb` |
| `tddft` | `tddft_from_input` |
| `bsse` | `bsse_from_input` |
| `spectroscopy` | `spectroscopy_from_input` |
| `nmr`, `nbo`, `bands`, `dos` | refused, exit code 3 |

Each function writes its files beside the input file and a log, which is also written to standard output; with `--output` the log
is beside the report. A single point and the reports also write the [Molden and cube files and the checkpoint](analysis.md) that the input asks for. When the input of `opt`, `ts`,
`freq`, `optfreq`, `tddft` or `spectroscopy` has `export_molden` or `export_cube`, a single point at the final geometry follows a converged run, writes these files and continues the log. `neb`, `irc`,
`md`, `bsse` and an input with an `oniom` block refuse both with exit code 3, and every run mode refuses the [settings that no run acts on](input.md#Settings-without-effect).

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

The commands `gui` and `plot` and the options `--kgrid`, `--kpath`, `--forward-hessian`, `--no-rcp`, `--no-ccp` and `--no-deloc` of the
oracle are refused.

```@docs
QuantumEngine.CLI
QuantumEngine.CLI.run_command
QuantumEngine.CLI.parse_arguments
QuantumEngine.CLI.Arguments
QuantumEngine.CLI.apply_overrides
QuantumEngine.CLI.usage
QuantumEngine.CLI.exit_code
```
