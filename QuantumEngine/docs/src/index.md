# QuantumEngine

QuantumEngine is a quantum-chemistry program in pure Julia, under the MIT license: a rewrite of the
Rust program `quantum_engine`, whose results the tests compare with (called the reference program below). It requires Julia 1.13 or
later. Its dependencies are LinearAlgebra, Parsers, PrecompileTools, Printf, PureAtomistic, PureTaylor, PureXC, Random,
StaticArrays, StrictMode and TypeContracts, and their closure holds no `_jll` package and no artifact outside the standard libraries (see
[Dependencies](dependencies.md)). YAML input is read by the caller into a dictionary for
`parse_dict`; YAML.jl is a test-only dependency.

[Getting started](getting-started.md) installs the package and runs a first calculation, and
[Examples](examples.md) has complete programs for the common tasks.

## What works

QuantumEngine runs from an input file (`quantum_engine run water.inp`, see [Command line](cli.md))
or from Julia.

- Input: `.inp`, JSON, dictionaries (for YAML), and xyz, PDB and CIF molecule files, read into one typed
  `InputFile`, in strict mode (an input that the reference program accepts silently but that is not valid is an error) or in lenient mode
  (read as the reference program reads it, with warnings). See [Input files](input.md).
- Basis sets: a reader for the `.gbs` format (with ECP sections) and for the reference program's ECP JSON format, 72 shipped
  basis files, and the molecular basis of a molecule built from a basis name, in Cartesian functions.
  See [Basis sets](basis.md).
- Integrals: overlap, kinetic, nuclear attraction, electron repulsion, dipole and other property integrals,
  their first and second derivatives, density fitting, and J and K builds. See [Integrals](integrals.md).
- Self-consistent field: restricted, unrestricted and restricted open-shell Hartree–Fock and Kohn–Sham with exact
  (packed or direct), RI-J, RI-J with RI-K, and exact-J with RI-K Coulomb and exchange; starting guesses,
  DIIS, damping, level shift, a stabilizer, smearing, Hubbard U, a uniform electric field, populations, the
  dipole moment, checkpoints. See [Self-consistent field](scf.md).
- Density functional theory: LDA, GGA and meta-GGA functionals of PureXC, hybrids and double hybrids,
  molecular grids. See [Density functional theory](dft.md) for the methods that have an input word.
- Correlated methods: RI-MP2 with its gradient, the double hybrids, the direct RPA, BW-s2, closed-shell CCSD and
  (T). See [Correlation](correlation.md).
- D3(BJ) dispersion ([Dispersion](dispersion.md)) and the implicit solvents C-PCM and SMD
  ([Solvation](solvation.md)).
- Nuclear gradients for Hartree–Fock, Kohn–Sham and the correlated methods that
  [Nuclear gradients](gradients.md) lists.
- Geometry: optimization in redundant internal or Cartesian coordinates with constraints, nudged elastic
  band, transition-state search and intrinsic reaction coordinate ([Geometry](geometry.md)).
- Vibrations: the Hessian by automatic differentiation, harmonic frequencies, thermochemistry and infrared
  intensities ([Vibrations](vibrations.md)).
- Excited states and spectroscopy: TDDFT and TDA, spin flip, natural transition orbitals, polarizabilities,
  Raman activities and spectra ([Excited states and spectroscopy](response.md)).
- Molecular dynamics with thermostats ([Dynamics](dynamics.md)), counterpoise corrections and two-layer ONIOM
  ([Embedding](embedding.md)).
- Real-space analysis of the density and Molden and cube files ([Real-space analysis](analysis.md)).
- Graphics processors through KernelAbstractions ([Graphics processors](gpu.md)).

## What is not implemented

A calculation that asks for a part that is not built throws `NotImplemented` or `FunctionalUnavailable`
before it computes anything. The parts that are missing:

- Density functionals: SCAN, M06-L and M06-2X have no input word, although PureXC has them, and the
  range-separated and nonlocal functionals (`b97x-d`, `wb97m-v`, `pbe_vdw`, `b88_vdw`) are not built.
- Periodic systems and plane waves: a lattice, `pwdft`, and the run modes `bands` and `dos`.
- Methods: coupled cluster of an open shell, explicitly correlated (F12) methods, multireference and
  local correlation methods (CASSCF, DLPNO), DMFT, ADMM, the EDIIS and ADIIS accelerators, ZORA and
  spin-orbit couplings, effective core potentials in the core Hamiltonian.
- Properties: NMR shieldings, natural bond orbitals and the `export_wfx` file. There is no vibrational circular dichroism or Raman optical activity.
- Gradients and Hessians: the gradient of a restricted open-shell result, of a run in an electric field and
  of a run with a Hubbard U; the Hessian of a double hybrid; the MP2 gradient in a solvent.

The tests compare every part that is built with the reference program ([Parity with the reference program](parity.md)).
[Speed](speed.md) shows the timings against the reference program and on graphics cards in three plots.

## Installation time and the first calculation

Julia compiles a function when it is first called. While the package is installed, a precompile workload (`src/precompile.jl`) runs the
energy, the gradient and the optimization of H₂ in STO-3G with Hartree–Fock, so that the first run of an input file does not wait for the compiler.
An input file chooses its method, reference and J/K path at run time, so the other functionals, unrestricted runs and RI-J with RI-K are compiled as well.
Seconds on a Linux host with its clock held at 2 GHz (H₂, STO-3G, `grid 0`; a fresh process for each first call):

| | precompile QuantumEngine | cache | `using QuantumEngine` | first energy | first gradient | first optimization |
|:--|--:|--:|--:|--:|--:|--:|
| with the workload | 211 | 179 MB | 1.8 | 1.5 | 0.01 | 0.01 |
| without | 47 | 38 MB | 1.3 | 162 | 239 | 240 |

The same on an Apple M6, without a fixed clock:

| | precompile QuantumEngine | cache | `using QuantumEngine` | first energy | first gradient | first optimization |
|:--|--:|--:|--:|--:|--:|--:|
| with the workload | 53 | 148 MB | 0.6 | 0.35 | 0.004 | 0.002 |
| without | 13 | 37 MB | 0.5 | 36 | 51 | 50 |

With the workload the first energy or optimization with PBE, B3LYP, `uhf` or RI-J with RI-K takes at most 1.5 s. Frequencies, transition states, reaction
paths and the correlated methods are not in the workload; their first run compiles what it needs.

These tables were measured without the entry of the [command line](cli.md), which is compiled at installation as well. With it an installation needs 8.6 GiB of
memory on Linux and 10.0 GiB on macOS, the cache is 476 MB and 431 MB, and the first run of every run mode finds its code compiled.

PrecompileTools' own preference `precompile_workload` switches the workload off.

## Example

```julia
using QuantumEngine

text = """
charge 0
multiplicity 1
basis 6-31g
method rhf
geometry
  O  0.000  0.000  0.117
  H  0.000  0.757 -0.469
  H  0.000 -0.757 -0.469
end
"""

p = parse_inp(text; source = "water.inp")   # ParsedInput: .input and the lenient-mode warnings
mol = molecule(p.input)                     # Molecule
nelectrons(mol), nalpha(mol), nbeta(mol)    # (10, 5, 5)
nuclear_repulsion(mol)                      # 9.193913160328027 (hartree)
bs = build_basis(mol, p.input.basis)        # BasisSet{Float64}
bs.nao                                      # 13 Cartesian basis functions in 9 shells
```

`parse_input(path)` chooses the reader by the file's extension; `parse_json(text)` and
`parse_dict(dict)` read the structured forms.

## Errors

Every error QuantumEngine throws, besides `ArgumentError`, is a subtype of
[`QuantumEngineError`](@ref). Each prints its message after a prefix that names its kind:

| type | printed as |
|---|---|
| [`InputError`](@ref) | `input: <source>:<line>: <msg>` (`input: <source>: <msg>` without a line) |
| [`BasisError`](@ref) | `basis: <msg>` |
| [`SCFNotConverged`](@ref) | `scf: <msg>` |
| [`OptimizationFailed`](@ref) | `optimization: <msg>` |
| [`NotImplemented`](@ref) | `not implemented (<section>): <msg>` |
| [`FunctionalUnavailable`](@ref) | `dft: method <name> needs <missing parts> (<note on what adds it>)` |
| [`NumericalError`](@ref) | `numerical: <msg>` |
| [`JSONSyntaxError`](@ref QuantumEngine.Errors.JSONSyntaxError) | `json: invalid JSON at byte position <n>: <what>` |

An [`InputWarning`](@ref) records an input that lenient mode accepted where strict mode throws; it
is shown as the `InputError` of the same source, line and message.
