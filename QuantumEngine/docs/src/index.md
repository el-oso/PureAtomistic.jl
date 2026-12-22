# QuantumEngine

QuantumEngine is a quantum-chemistry program in pure Julia, under the MIT license: a rewrite of the
Rust program `quantum_engine`, whose outputs serve as its test oracle. It requires Julia 1.13 or
later. Its dependencies are LinearAlgebra, Parsers, PrecompileTools, Printf, PureTaylor, PureXC, StaticArrays,
StrictMode and TypeContracts, and their closure holds no `_jll` package and no artifact outside the standard libraries (see
[Dependencies](dependencies.md)). YAML input is read by the caller into a dictionary for
`parse_dict`; YAML.jl is a test-only dependency.

## What works

The package reads inputs, builds the objects a calculation starts from, computes integrals, and
runs Hartree–Fock and Kohn–Sham calculations with their nuclear gradients. The correlated methods are RI-MP2 with its gradient, the direct RPA,
BW-s2, closed-shell CCSD and (T) ([Correlation](correlation.md)).

- Input files: `.inp`, JSON, dictionaries (for YAML), and xyz, PDB and CIF molecule files, read
  into one typed `InputFile`, in strict mode (an input the oracle accepts silently is an error) or
  in lenient mode (read as the oracle reads it, with warnings). See [Input files](input.md).
- Molecules: atoms, point charges, electron counts and the nuclear repulsion energy.
- Molden files, the logger and the number formats of the oracle's output.
- Gaussian basis sets: a reader for the `.gbs` format (with ECP sections) and for the oracle's ECP
  JSON format, 72 shipped basis files, and the molecular basis of a molecule built from a basis
  name, in Cartesian functions. See [Basis sets](basis.md).
- Integrals: Boys function, overlap, kinetic, nuclear attraction, electron repulsion, dipole and
  other property integrals, their first and second derivatives, density fitting, and J and K
  builds. See [Integrals](integrals.md).
- Self-consistent field: restricted and unrestricted Hartree–Fock with exact (packed or direct),
  RI-J, RI-J with RI-K, and exact-J with RI-K Coulomb and exchange, starting guesses, DIIS, damping,
  level shift, a stabilizer, smearing, Hubbard U, a uniform electric field, populations, the dipole
  moment, checkpoints, and the conversion of an input to a run. See
  [Self-consistent field](scf.md).
- Density functional theory: the functional registry, molecular grids, atomic orbitals, densities
  and the exchange-correlation energy and potential on a grid, for restricted and spin-resolved
  densities. See [Density functional theory](dft.md).
- Not implemented: range-separated and nonlocal functionals, coupled cluster of an open shell, multireference methods and what the roadmap
  below lists as planned. A method that needs a missing
  part throws `FunctionalUnavailable` or `NotImplemented`. The comparison with the oracle covers
  every step that is done ([Parity with the oracle](parity.md)).

## Roadmap

The work proceeds in steps, in this order.

| step | adds | status |
|---|---|---|
| 01 foundations | inputs, molecules, units, errors, logger, Molden | done |
| 02 basis | basis-set reader and the molecular basis | done |
| 03 integrals | one- and two-electron integrals, derivatives, density fitting | done |
| 04 SCF | restricted and unrestricted Hartree–Fock | nearly done |
| 04b ROHF and ROKS, robust open-shell SCF | restricted open-shell references and a robust open-shell start | planned |
| 05 DFT | grids, Kohn–Sham, functionals | in progress |
| 06 gradients and the evaluator | analytic nuclear gradients and an energy-and-force evaluator | in progress |
| 06b D3 dispersion and ESP/DDAPC charges | dispersion correction and fitted atomic charges | planned |
| 07a geometry optimization and NEB | minima and reaction paths | done |
| 08 Hessian and vibrations | second derivatives and frequencies | planned |
| 07b transition states and IRC | saddle points and reaction coordinates | done |
| 09 post-HF and MP2 gradient | correlated methods and the MP2 gradient | done |
| 10 TDDFT and spectroscopy | excited states, spectra, Raman | planned |
| 10b double-hybrid gradient | the gradient of double-hybrid functionals | planned |
| 11 solvation | implicit solvent models | planned |
| 12 dynamics | molecular dynamics | in progress |
| 13 analysis | wavefunction and density analysis | in progress |
| 14 ONIOM, fields, BSSE, DFT+U | embedding, counterpoise and related options | planned |
| 15 plane waves | periodic calculations | deferred |
| 16 GPU | GPU backends | planned |
| 17 command line | a command-line program | planned |
| 18–25 further methods | range-separated and nonlocal DFT; EDIIS, ADIIS and ADMM; ECP, ZORA and SOC; TDDFT gradients; coupled cluster; CASSCF and DLPNO; NMR, VCD and ROA; DMFT and IQA | planned |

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

With the workload the first energy or optimization with PBE, B3LYP, `uhf` or RI-J with RI-K takes at most 1.5 s. The 1.5 s of an energy go to the function that the caller passes to
`scf_from_input`: its type is new to the compiler. Frequencies, transition states, reaction
paths and the correlated methods are not in the workload; their first run compiles what it needs.
Precompiling with the workload takes 4.5 GiB of memory on the Linux host and 5.9 GiB on the Mac, without it 1.7 GiB and 1.1 GiB.

To switch the workload off, put this in `LocalPreferences.toml` next to the `Project.toml` of the environment that has QuantumEngine as a dependency:

```toml
[QuantumEngine]
precompile_workload = false
```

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
| [`FunctionalUnavailable`](@ref) | `dft: method <name> needs <missing parts> (<step-05 task>)` |
| [`NumericalError`](@ref) | `numerical: <msg>` |
| [`JSONSyntaxError`](@ref QuantumEngine.Errors.JSONSyntaxError) | `json: invalid JSON at byte position <n>: <what>` |

An [`InputWarning`](@ref) records an input that lenient mode accepted where strict mode throws; it
is shown as the `InputError` of the same source, line and message.
