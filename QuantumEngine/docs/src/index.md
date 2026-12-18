# QuantumEngine

QuantumEngine is a quantum-chemistry program in pure Julia, under the MIT license: a rewrite of the
Rust program `quantum_engine`, whose outputs serve as its test oracle. It requires Julia 1.13 or
later. Its dependencies are LinearAlgebra, Parsers, Printf, StaticArrays and StrictMode, and
their closure holds no `_jll` package and no artifact outside the standard libraries (see
[Dependencies](dependencies.md)). YAML input is read by the caller into a dictionary for
`parse_dict`; YAML.jl is a test-only dependency.

## What works

The package reads the inputs and builds the objects a calculation starts from. It computes no
energies yet.

- Input files: `.inp`, JSON, dictionaries (for YAML), and xyz, PDB and CIF molecule files, read
  into one typed `InputFile`, in strict mode (an input the oracle accepts silently is an error) or
  in lenient mode (read as the oracle reads it, with warnings). See [Input files](input.md).
- Molecules: atoms, point charges, electron counts and the nuclear repulsion energy.
- Molden files, the logger and the number formats of the oracle's output.
- Gaussian basis sets: a reader for the `.gbs` format (with ECP sections) and for the oracle's ECP
  JSON format, 72 shipped basis files, and the molecular basis of a molecule built from a basis
  name, in Cartesian functions. See [Basis sets](basis.md).
- Not implemented: integrals, SCF, post-SCF methods, gradients and every other calculation. The
  comparison with the oracle covers input reading ([Parity with the oracle](parity.md)).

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
