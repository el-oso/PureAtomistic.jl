# Getting started

## Install

QuantumEngine and the packages of the repository that it depends on (PureTaylor, PureXC, PureMLIP and PureAtomistic) are not registered. Clone
the repository and use Julia 1.13 or later:

```
git clone https://github.com/el-oso/PureAtomistic.jl
```

**As a program.** This installs `quantum_engine` into the folder `bin` of the first Julia depot,
which has to be in `PATH`:

```julia
using Pkg
Pkg.Apps.develop(path = "PureAtomistic.jl/QuantumEngine")
```

```
quantum_engine run water.inp
```

The program runs the code of the checkout, which has to stay where it is. The
[command line](cli.md) page has the commands, the options and the memory the installation needs.

**As a library.** In the environment of your project, with the packages of the repository that QuantumEngine depends on:

```julia
using Pkg
for name in ("PureTaylor", "PureXC", "PureMLIP", "PureAtomistic", "QuantumEngine")
    Pkg.develop(path = joinpath("PureAtomistic.jl", name))
end
```

Installing precompiles the package, which takes several minutes and, on Linux, about 9 GiB of
memory. A first calculation then starts within seconds ([Installation time](index.md#Installation-time-and-the-first-calculation)).

## The first calculation

An input file names the method, the basis set and the geometry. This one is for water:

```
method rhf
basis 6-31g
charge 0
multiplicity 1
geometry angstrom
O  0.000  0.000  0.117
H  0.000  0.757 -0.469
H  0.000 -0.757 -0.469
end
```

Saved as `water.inp`, it runs from the command line with `quantum_engine run water.inp`, which
prints the log and writes it to `water.log`. From Julia the same file runs with
[`Analysis.analysis_from_input`](@ref QuantumEngine.Analysis.analysis_from_input):

```julia
using QuantumEngine
using QuantumEngine.Analysis: analysis_from_input
r = analysis_from_input("water.inp"; what = ())
r.summary.energy
```

The [first example](examples/water_energy.md) runs this and shows its output.

## What the numbers mean

The log lists the options of the run, one line per iteration of the self-consistent field, and
at the end the tables of the final results. The total energy is the energy of the electrons and the
nuclei in the field of one another, with the nuclear repulsion included. For a correlated method
the correlation energy is part of it, and `summary.correlation_energy` gives it alone. A
calculation has converged when the energy, the density and the commutator of the Fock and density
matrices are below their thresholds ([Self-consistent field](scf.md)); otherwise it throws
`SCFNotConverged`.

## Units

| quantity | unit |
|---|---|
| energy | hartree |
| positions in an input file | angstrom (`angstrom` or `ang`, the default) or bohr (`bohr` or `au`), set for each block |
| positions and gradients inside the package | bohr; a gradient is in hartree per bohr |
| Hessian | hartree per bohr² |
| frequencies | cm⁻¹ |
| infrared intensities | km/mol |
| excitation energies | hartree |
| masses | amu |

## Where to go next

- [Examples](examples.md): energies, optimization, frequencies, a transition state, excited
  states, solvation, MP2, files for a viewer and a graphics card, each with its output.
- [Input files](input.md): every keyword.
- [Command line](cli.md): the program.
- [What is not implemented](index.md#What-is-not-implemented): the methods that throw `NotImplemented`.
