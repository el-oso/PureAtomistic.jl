# PureAtomistic.jl

A monorepo for pure-Julia atomistic simulation packages.

- `PureMLIP/` holds machine-learned interatomic potentials, starting with a
  reader for mace-torch `.model` checkpoints.
- `PureAtomistic/` is the simulation layer built on PureMLIP: molecular dynamics with thermostats and
  barostats, structure relaxation, trajectory and structure I/O, and analysis.
- `PureTaylor/` is a truncated multivariate Taylor number type, with StrictMode as its
  only dependency, and vectorizable elementary-function kernels.
- `PureXC/` holds exchange-correlation functionals: LDA, GGA and meta-GGA, the semilocal parts of
  hybrids and double hybrids, and nonlocal correlation (VV10 and vdW-DF1). Beside the functionals
  written by hand it has over 600 generated from formula files. It evaluates them spin-restricted and
  spin-polarized, with their derivatives to any order through PureTaylor (tested to order 4), on the
  CPU and on graphics processors. Libxc is its test oracle only. It requires Julia 1.13.
- `QuantumEngine/` is a quantum-chemistry program, a pure-Julia rewrite of the Rust
  `quantum_engine`, whose outputs are its test oracle: Hartree–Fock, density functional theory and
  correlated methods, with gradients, geometry optimization, vibrations and excited states. Parts of a
  run can use a graphics processor. Its program for the command line is the
  Julia app `quantum_engine`, installed from a checkout with `Pkg.Apps.develop`; see
  `QuantumEngine/docs/src/cli.md`. It requires Julia 1.13.

Manuals: [PureMLIP](https://el-oso.github.io/PureAtomistic.jl/dev/),
[PureAtomistic](https://el-oso.github.io/PureAtomistic.jl/PureAtomistic/dev/),
[PureTaylor](https://el-oso.github.io/PureAtomistic.jl/PureTaylor/dev/),
[PureXC](https://el-oso.github.io/PureAtomistic.jl/PureXC/dev/) and
[QuantumEngine](https://el-oso.github.io/PureAtomistic.jl/QuantumEngine/dev/).

Goals for every package here:

- No binary artifacts: no `_jll` dependencies, only Julia code.
- Compatible with `juliac --trim`, so programs can be compiled to small
  standalone executables or shared libraries.

Licensed under the MIT license.

## MACE checkpoint reader

`PureMLIP.load_mace_checkpoint` reads mace-torch `.model` files (`ScaleShiftMACE`
checkpoints such as MACE-MP-0b3) into hyperparameters and plain Julia arrays, using only
Julia code. `PureMLIP/juliac/build.jl` compiles the example program `mace_inspect` with
`juliac --trim=safe`; running `PureMLIP/juliac/build/bin/mace_inspect model.model` prints
the model class, `r_max`, number of interactions, number of state tensors and number of
trainable parameters.
