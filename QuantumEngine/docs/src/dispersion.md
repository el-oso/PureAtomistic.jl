# Dispersion

The D3 dispersion correction with Becke–Johnson damping, D3(BJ), adds to a density functional the attraction it lacks between distant atoms: a
sum over atom pairs of `C6/r⁶` and `C8/r⁸` terms, damped at short distance, whose `C6` depends on the coordination numbers of the two atoms.
`QuantumEngine.Dispersion` has its energy, gradient and Hessian as functions of the molecule.

- `Evaluator(method, basis; dispersion = true)` adds the energy and the gradient with the published parameters of the method, or with a given `D3BJ`; an `MP2Evaluator` around it does so for a double
  hybrid. The optimizers, the nudged elastic band and the dynamics take it from there, and `Vibrations.hessian` adds the second derivatives. `Gradients.gradient(…; dispersion = true)` has it as the
  component `dispersion`.
- In an input file `dispersion true` and `vdw_kernel d3bj` are the same, for every job that takes the method. Ghost atoms and external point charges contribute nothing. The log has the line `Disp Energy:`, and `SCFSummary` holds `dispersion_energy`, which its `energy` includes; the energy line of
  the SCF, `SCFResult.energy` and the "Molecular Total Energy" of a `.sum` report do not. A method without published parameters throws before the SCF, and the words `d2`, `d3`, `b97x-d` and `vv10` throw `NotImplemented`.

```julia
using QuantumEngine
using QuantumEngine.Dispersion: d3_parameters, D3Workspace, dispersion_energy, dispersion_gradient!
d3 = d3_parameters(:pbe)
E = dispersion_energy(d3, mol)                       # Ha
G = zeros(3, length(mol.atoms))
dispersion_gradient!(G, D3Workspace{Float64}(mol), d3, mol)   # adds to G, returns the energy
```

## Equations

With `r` the distance of the atoms A and B, `R` 4/3 of the sum of their covalent radii, and `k` and `l` counting the reference atoms of their elements, each with a coordination number
`CN_k`:

- `CN_A = Σ_B 1/(1 + exp(−16 (R/r − 1)))`
- `w_k = exp(−4 (CN_A − CN_k)²)`, normalized to `Σ_k w_k = 1` for each atom
- `C6 = Σ_kl w_k w_l C6_kl`, `C8 = 3 √Q_A √Q_B C6`
- `E = −Σ_{A<B} [s6 C6/(r⁶ + f⁶) + s8 C8/(r⁸ + f⁸)]`, `f = a1 √(C8/C6) + a2`

The energy is the two-body one over all pairs, without a cutoff and without the three-body term. An atom whose coordination number is far above every reference, such as lanthanum inside a C₈₀
cage, has weights whose plain formula is 0/0; the smallest squared distance to a reference is taken out of the exponents, which leaves the ratio unchanged.

The derivatives in the distance and in the coordination number come from Taylor series of one variable (`PureTaylor`), and one more sweep over the pairs carries `∂E/∂CN` to the positions. `D3Workspace{T}(mol; hessian = true)` holds the buffers of the Hessian, which the energy and
the gradient do not need. The Hessian is
the gradient on positions that carry a first-order Taylor series, one coordinate at a time.

## Data and parameters

The 237 reference atoms of H to Rn with the `C6` of all their pairs, `√Q` and the radii are those the Grimme group publishes under the Apache License 2.0 in `tad-dftd3` and `tad-mctc`; the generator
`gen/d3_table.jl` compares them with the copy in SCINE Utilities. `src/dispersion/NOTICE` states the origin and holds both licenses. An element above radon is an error that names it.

`d3_parameters(word)` has the published parameters of `hf`, `pbe`, `pbe0`, `blyp`, `b3lyp`, `tpss`, `b2plyp`, `dsd_pbep86` and `mpw2plyp`, and throws for every other method. Except for `hf`,
which is not in it, they equal Table S3 of the supporting information of Goerigk et al. (2017), doi:10.1039/c7cp04913g, which lists `s6 = 0.66` for `mpw2plyp`. Other parameters are passed as `D3BJ(s6, s8, a1, a2)`.

