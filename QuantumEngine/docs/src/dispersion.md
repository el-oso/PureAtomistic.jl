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

## Speed

Whole calls, a workspace of their own included, with the parameters of PBE, against the faster of the two builds of the oracle. The kernel runs on the calling thread; the oracle uses its threads.
Linux gate host, clock locked at 2000 MHz, medians of 30 calls in 3 rounds (`bench/results/oracle_gate_scf_measure_2026-12-22_d3.json`).

| Kernel | Case | Threads | QuantumEngine (µs) | Oracle (µs) | Speed-up |
|---|---|---|---|---|---|
| `d3_energy` | benzene | 1 | 5.1 | 23.0 | 4.48 |
| `d3_energy` | benzene | 4 | 5.3 | 16.9 | 3.16 |
| `d3_energy` | tetraglycine | 1 | 23.7 | 105.8 | 4.46 |
| `d3_energy` | tetraglycine | 4 | 23.9 | 41.7 | 1.74 |
| `d3_gradient` | benzene | 1 | 8.2 | 27.8 | 3.35 |
| `d3_gradient` | benzene | 4 | 8.3 | 19.7 | 2.37 |
| `d3_gradient` | tetraglycine | 1 | 42.6 | 125.7 | 2.95 |
| `d3_gradient` | tetraglycine | 4 | 43.3 | 57.0 | 1.31 |

The `C6` table is contracted with the weights of each atom once per element of the molecule, which leaves one product of two short vectors per pair.

## The oracle's dispersion code

What the oracle at commit 8871d5f1 does. Line numbers are of that commit. No value it computes is a reference.

| Oracle code | What it does | The published method |
|---|---|---|
| `dispersion/d3.rs:25` | Counts neighbors with `1/(1 + exp(16 (r/R − 1)))` | `1/(1 + exp(−16 (R/r − 1)))` |
| `dispersion/parameters.rs:34-55` | Covalent radii without the factor 4/3 (C 1.32 bohr), and 1.50 for every element not listed | The factor 4/3 is part of the radius (C 1.89 bohr); without it a bonded neighbor counts as a fraction of one |
| `dispersion/parameters.rs:6-31` | 18 reference `C6` values, for pairs of H, C, N, O and F | Other values, for all pairs of elements and up to five coordination numbers per atom |
| `dispersion/d3.rs:99-100` | `C6 = 10` for every other pair | |
| `dispersion/parameters.rs:70-81` | Numbers from 1.0 to 2.5 in the place of `√Q` (C 1.6), and 2.0 for every element not listed | `√Q` from the element's `⟨r⁴⟩/⟨r²⟩` (C 3.10) |
| `dispersion/parameters.rs:59-67` | B3LYP with `s8 = 1.7030` and `a2 = 4.4859`; SCAN with rounded values; an unknown functional gets `s8 = 0`, `a1 = 0.4`, `a2 = 3` without a message | B3LYP: `s8 = 1.9889`, `a2 = 4.4211` |
| `runners/context.rs:51-61` | `dispersion true` prints the energy (`Disp Energy:`) and does not add it to the total; B3LYP's parameters for every method but PBE, PBE0 and SCAN | |
| `optimization/optimizer.rs:139-149` | The optimizer adds the energy and its gradient with PBE's parameters, whatever the functional | |
| `dft/vdw.rs:22-45` | `vdw_kernel d3bj`, `d3`, `d2` and `b97x-d` add the same energy to the SCF energy, with the word itself as the name of the functional, so with the parameters of an unknown one | |

The oracle has no charges fitted to the electrostatic potential by the CHELPG or RESP method; its `population.rs` has the fit that `OracleDDAPC` ports
([Self-consistent field](scf.md)).
