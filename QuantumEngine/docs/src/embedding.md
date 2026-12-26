# Embedding

`QuantumEngine.Embedding` holds the energies composed of several runs.

## Counterpoise-corrected interaction energies

The interaction energy of a complex `AB` of fragments `i` is the energy of the complex minus the energies of the fragments. In a finite
basis set each fragment of the complex also uses the basis functions of the others, which lowers the energy of the complex and
not that of the free fragments: the basis-set superposition error. The counterpoise correction computes each fragment in the
basis set of the complex. With `E_X(Y)` the energy of `X` in the basis set of `Y`
(C. D. Sherrill, "Counterpoise Correction and Basis Set Superposition Error" (2018), eqs. (1) to (3),
[vergil.chemistry.gatech.edu](http://vergil.chemistry.gatech.edu/static/content/cp.pdf)):

- `raw = E_AB(AB) − Σ_i E_i(i)`
- `corrected = E_AB(AB) − Σ_i E_i(AB)`
- `correction = corrected − raw = Σ_i [E_i(i) − E_i(AB)]`, the negative of that text's `E_BSSE`.

```julia
using QuantumEngine, QuantumEngine.Embedding

inp = parse_input("dimer.inp").input
result = counterpoise(inp, [[1, 2, 3], [4, 5, 6]])                     # two neutral singlets
result.raw, result.correction, result.corrected                      # Ha
counterpoise(inp, [Fragment([1], 1, 1), Fragment([2], -1, 1)])        # an ion pair: atoms, charge, multiplicity
```

[`counterpoise`](@ref QuantumEngine.Embedding.counterpoise) runs the method of the input `2n + 1` times for `n` fragments, one run after the
other. In the basis set of the complex the atoms of the other fragments are ghosts: they keep their basis functions, fitting functions
and grid points and have no nucleus, no electrons, no core orbitals and no Hubbard U.

- In a solvent every run has the cavity of its own atoms, and ghosts get no sphere, so the energies hold the change of the solvation energy
  too: they are not the interaction energy of the gas phase.
- With a Hubbard U the correlated orbitals, with a Kohn–Sham method the grid, and with density fitting the fitting set change with the ghosts, so `raw` and `correction` hold those
  changes beside the superposition error, and `correction` can be negative. In `corrected` the complex and its fragments have the same basis functions and grid points.
- The fragments keep the geometry they have in the complex. The energy to deform the free fragments to it is not part of the result.
- For more than two fragments each one takes the basis set of the whole system.
- The energy of a correlated method includes its correlation energy.
- External point charges act on every run. Their repulsion among themselves, a constant every run holds, is taken out of the interaction energies.
- A charged or open-shell system needs the charge and the multiplicity of each fragment. The charges sum to that of the system, and the
  spins couple to that of the system: two doublets give a singlet or a triplet.
- A correlated method needs an occupied orbital outside the frozen core of each fragment, which Li⁺ and Na⁺ do not have.

Two fragments with a charge transfer, or that dissociate into other states than the given ones, have an interaction energy relative to the
given states of the fragments.

Interaction energies in Ha, each run converged to 1e-10 Ha (the items "counterpoise: water dimer", "counterpoise: mp2" and "counterpoise: ions"):

| complex | method | `raw` | `correction` | `corrected` |
|---|---|---|---|---|
| water dimer (S22 geometry) | RHF/STO-3G | −0.008814 | 0.006581 | −0.002233 |
| the same | PBE/6-31G | −0.015458 | 0.003032 | −0.012426 |
| the same | MP2/6-31G | −0.012810 | 0.002926 | −0.009884 |
| LiF at 2.955 bohr from Li⁺ and F⁻ | RHF/6-31G | −0.335228 | 0.034430 | −0.300798 |

## Two-layer ONIOM

ONIOM treats a part of a molecule, the model system, at a high level and the whole molecule at a low one
(L. W. Chung et al., "The ONIOM Method and Its Applications", Chem. Rev. 115, 5678 (2015), eq. (20)):

`E = E_high,model + E_low,real − E_low,model`.

```julia
using QuantumEngine, QuantumEngine.Embedding, QuantumEngine.Geometry, QuantumEngine.Gradients
using QuantumEngine.SCF: HartreeFock, KohnSham, PackedJK
using QuantumEngine.DFT: resolve_functional

mol = molecule(parse_input("molecule.inp").input)
using QuantumEngine.IO: Logger
partition = ONIOMPartition(mol, [2, 3]; logger = Logger(stdout, devnull))   # the model atoms; warnings go to the logger
high = Evaluator(KohnSham(resolve_functional(Val(:pbe0), Float64), PackedJK()), "6-31g")
low() = Evaluator(HartreeFock(PackedJK()), "6-31g")
oniom = ONIOMEvaluator(high, low(), low(), partition)
E, G = oniom(mol)                                               # Ha, Ha/bohr
oniom.energies                                                  # the three parts
optimize(oniom, mol)
```

[`ONIOMEvaluator`](@ref QuantumEngine.Embedding.ONIOMEvaluator) takes three evaluators `(mol) -> (E, G)` and is one itself, so geometry
optimizations, bands and molecular dynamics take it as they take a single method. The two low-level evaluators are separate
objects: each starts its self-consistent field from its own last density.

**Link atoms.** A bond between a model atom `M` and an atom `R` outside is closed by a hydrogen at

`R_L = R_M + g (R_R − R_M)`, `g = (r_M + r_H)/(r_M + r_R)`

(eq. (19)). The article gives no values of `g`; the ratio of the covalent radii of Cordero et al.
([`covalent_radius`](@ref QuantumEngine.Units.covalent_radius)) is the reference program's choice. A bond is one between atoms closer than 1.2 times the sum
of their radii. The links are found once, in [`ONIOMPartition`](@ref QuantumEngine.Embedding.ONIOMPartition), and hold for the run: a link
that came and went with the distance would make the energy discontinuous. The position of a link is linear in
those of its two atoms, so its share of the gradient goes to `M` with the weight `1 − g` and to `R` with `g` (eqs. (22) and (23)).

**Where to cut.** The rule sees distances and no bond orders, so the choice of the model atoms is the user's. After section 2.1.5 of the
article: ideally an sp³ C–C single bond is cut; polar bonds such as C–O and Si–O and conjugated bonds should be avoided; not more than one
bond of an atom should be cut (a warning names the atoms); and the cut should be three bonds away from a reaction. The methanol of the
tests cuts a C–O bond: it checks the arithmetic and is no example of a good partition.

**What acts on the layers.** The external point charges, the electric field and the Hubbard U of the input act on all three runs, on the link atoms
too. In the difference `E_high,model − E_low,model` their
action on the links cancels only as far as the two methods agree on the density there. The model system does not feel the
charges of the atoms outside it (mechanical embedding). Layers in a solvent throw `NotImplemented`: a separate cavity for the model
system, link atoms included, is not built, and none of the sources opened for this page supports one.

## Input files

[`bsse_from_input`](@ref QuantumEngine.Embedding.bsse_from_input) runs a file of the run mode `bsse`. Atom indices are 0-based in files;
`fragment_charges` and `fragment_multiplicities` can be left out for neutral singlets.

```
run_mode bsse
method rhf
basis 6-31g
fragments 0;1
fragment_charges 1 -1
fragment_multiplicities 1 1
geometry bohr
Li 0 0 0
F 0 0 2.955
end
```

[`oniom_from_input`](@ref QuantumEngine.Embedding.oniom_from_input) (run mode `sp`) and
[`oniom_optimize_from_input`](@ref QuantumEngine.Embedding.oniom_optimize_from_input) (run mode `opt`) run a file with an `oniom` block:

```
run_mode opt
basis 6-31g
oniom
high pbe0
low hf
model_atoms 1 2
end
geometry angstrom
...
end
```

A single point takes every method [`scf_from_input`](@ref QuantumEngine.SCF.scf_from_input) runs as a layer; an optimization the methods with
a gradient. Its `energy` is that of the three runs, whose components the log lists with 12 decimals. The `method` line of the
input is not read by either.

