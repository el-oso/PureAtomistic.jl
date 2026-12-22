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
([`covalent_radius`](@ref QuantumEngine.Units.covalent_radius)) is the oracle's choice. A bond is one between atoms closer than 1.2 times the sum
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

## Speed

Linux timing host locked at 2000 MHz, `bench/oracle_gate.jl measure --kernels scf_field,scf_charges,scf_hubbard,bsse_total,oniom_total`
(`bench/results/oracle_gate_scf_measure_2026-12-22_embedding.json`, raw samples included): QuantumEngine's median over 3 rounds of 10 calls
in one warm process per thread count against the cached oracle cell, the faster of its two builds. Speed-up is oracle / QuantumEngine. The
oracle's `oniom_total` and `bsse_total`, and its `scf_hubbard` at one thread, are one sample each.

| Kernel | Oracle, 1 thread | QuantumEngine | Speed-up | Oracle, 4 threads | QuantumEngine | Speed-up |
|---|---|---|---|---|---|---|
| `oniom_total`, methanol B3LYP:RHF/6-31G, energy and gradient | 45.1 s | 914 ms | 49 | 12.0 s | 320 ms | 37 |
| `bsse_total`, water dimer RHF/6-31G | 35.1 s | 142 ms | 247 | 11.0 s | 56.7 ms | 194 |
| `scf_field`, water RHF/6-31G | 1.123 s | 8.12 ms | 138 | 367 ms | 6.63 ms | 55 |
| `scf_charges`, water RHF/6-31G | 1.125 s | 8.16 ms | 138 | 367 ms | 6.37 ms | 58 |
| `scf_hubbard`, water RHF/6-31G*, U = 4 eV on O | 2.730 s | 17.3 ms | 158 | 925 ms | 10.8 ms | 85 |

`scf_hubbard` runs the default projection on pure d and f functions, the oracle the Cartesian one; the energies are compared with
`projection = :cartesian`. The peak memory of the process is 3.1 GB for `oniom_total` and 3.2 GB for `bsse_total` at one thread, and 3.2 GB for both at four,
Julia's compiler and compiled code included; that of the oracle is 18 and 8 MB at one thread, 28 and 8 MB at four.

## The oracle's code

This section records what the oracle's embedding code does at 8871d5f1, the commit of every stored
oracle value. File names are relative to the oracle's `src/`; each item has the file and line it
rests on and a verdict:

- **same**: it agrees with the cited equation of the source;
- **differs**: a different choice that is not an error, and a reason to compare with care;
- **defect**: the code gives a wrong or silently different result.

The sources, with the equations compared:

- ONIOM: L. W. Chung et al., "The ONIOM Method and Its Applications", Chem. Rev. 115, 5678 (2015):
  eq. (19) link position with constant `g`, eq. (20) energy, eqs. (21) to (23) gradient with the
  Jacobian of the link positions.
- Counterpoise: C. D. Sherrill, "Counterpoise Correction and Basis Set Superposition Error"
  (2018): eqs. (1) to (3).
- Field: D. A. Lai and D. A. Matthews, arXiv:2604.01189: eqs. (4), (5) and (7), `H = H₀ − μ̂·F`
  with `μ̂ = Σ_A Z_A R_A − r̂`.
- DFT+U: M. Cococcioni and S. de Gironcoli, Phys. Rev. B 71, 035105 (2005): eq. (9),
  `E_U = (U/2) Σ_{I,σ} Tr[n(1 − n)]`.

The oracle's `E_BSSE` of Sherrill's text is negative; the oracle prints the correction with the
opposite sign (`scf/bsse.rs:83`, `:89`).

### Counterpoise (`scf/bsse.rs`)

| Item | Where | Verdict |
|---|---|---|
| The complex, the ghosted and the isolated fragments are three kinds of `run_scf_standard` run | `:43-76` | same |
| `raw = E_AB − Σ E_i^i`, `correction = Σ (E_i^i − E_i^AB)`, `corrected = raw + correction` | `:78-89` | same (eqs. (1) to (3)) |
| Every run takes the whole input's charge and multiplicity: `input.clone()` | `:57`, `:70` | defect: a charged or open-shell fragment is computed with the charge and multiplicity of the complex |
| A correlated method other than a double hybrid runs as Hartree–Fock without a message: `run_scf_standard` adds a second-order term only for a functional with `c_mp2 > 0`, and `ScfOptions::from_input` maps the functionals it lists and sends the correlated methods it does not list to no functional | `scf/scf_cycle.rs:790-806`, `:214-234` | defect |
| With external charges, the repulsion among them (`nuclear_repulsion`, the point-charge pairs) is in every run, so `raw` and `corrected` both contain `−(n − 1) V_qq` for `n` fragments | `scf/utils.rs:304-313`, `scf/scf_cycle.rs:425`, `:600` | defect |
| A ghost keeps its element's symbol and gets `is_ghost = true` and `atomic_number = 0` | `:57-63` | differs from a symbol-marked ghost |
| The Hubbard map is selected by symbol only, so a ghost carrying the symbol of an element with a U has that U applied to its d and f functions | `scf/hubbard.rs:56`, `:19-33`, `scf/bsse.rs:57-63` | defect |
| Atoms missing from every fragment, or in two, are accepted | `:32-41` | defect |
| Indices are 1-based when no index is 0 and the largest equals the atom count | `:22-30` | differs (0-based in files elsewhere) |
| `fragments` as a block with one fragment per line, the form of `MANUAL.md` section E: each line overwrites the list, so one fragment is left and the run stops with "BSSE requires at least two fragments" | `input/parser.rs:568-575`, `scf/bsse.rs:18-20` | defect |

### ONIOM (`oniom/mod.rs`)

| Item | Where | Verdict |
|---|---|---|
| `E = E_high,model + E_low,real − E_low,model` | `:77` | same (eq. (20)) |
| Gradient: the real low gradient, plus high minus low of the model atoms, plus the link columns distributed as `(1 − g)` to the model atom and `g` to the real atom | `:84-103` | same (eqs. (22), (23)) |
| Link position `R_M + g (R_R − R_M)`, `g = (r_M + r_H)/(r_M + r_R)`, constant | `:183-191` | same (eq. (19)); the ratio of covalent radii is the oracle's choice, the source gives no numbers |
| Covalent radii for eight elements (H 0.31, C 0.76, N 0.71, O 0.66, F 0.57, P 1.07, S 1.05, Cl 1.02 Å), 1.00 Å for every other element and for ghosts | `:140-153` | differs (Si is 1.11 and Fe 1.32 in the tables of Cordero et al.) |
| A bond is cut when a model atom and an atom outside the model are closer than `1.2 (r_M + r_R)`; every outside atom is tested, ghosts included | `:174-183` | differs |
| The bonds are searched again at every call, so the energy jumps when a distance crosses the threshold | `:155-201`, `:116-128` | differs |
| `method_to_xc` returns no functional, that is Hartree–Fock, without a message, for TPSS, MP2, coupled cluster and every method not listed | `:225-248` | defect |
| Double hybrids get their exchange fraction but no second-order term: only `run_scf_standard` adds it, and ONIOM calls `scf_dispatch` | `:239-241`, `scf/scf_cycle.rs:750-806` | defect |
| A model index out of range is skipped when the model atoms are built but used by the gradient loop, which shifts or overruns the arrays | `:162-166`, `:86-90` | defect |
| The model's charge defaults to the input's charge; both model runs use it | `:55-56` | same |
| The same basis, grid, field, point charges and Hubbard map act on all three runs | `:29`, `:47`, `:65`, `:32`, `:53` | same |
| The optimization ignores the input's constraints, returns `converged: true` with 0 steps whatever happened, and panics (`expect`) when an ONIOM evaluation fails | `runners/geom_opt.rs:30-56` | defect |
| After the ONIOM optimization the final SCF runs with the input's own method on the whole system, not ONIOM | `runners/geom_opt.rs:72-81` | defect |

### The energy in a field (`scf/scf_cycle.rs`)

| Item | Where | Verdict |
|---|---|---|
| `+F·r` is added to the core Hamiltonian through the dipole integrals, before the cycle | `scf/scf_cycle.rs:346-358` | same as the electronic part of eq. (4) |
| No term `−F·Σ_A Z_A R_A` anywhere: `nuclear_repulsion` has no field term, and `electric_field` is read nowhere else in the energy | `scf/utils.rs:271-316`, `scf/scf_cycle.rs:347` | defect: the density is that of the molecule in the field, the energy and `−dE/dF` are not |
| The open-shell cycles never read `electric_field`: `scf_dispatch` sends every multiplicity other than 1 to `uhf_cycle`, and neither `scf/uhf.rs` nor `scf/udft.rs` mentions the field | `scf/scf_cycle.rs:327-331` | defect |

### DFT+U (`scf/hubbard.rs`)

| Item | Where | Verdict |
|---|---|---|
| `E_U = (U/2) Tr[n − n²]` per spin, potential `U (½ − n)`, density projected by `S^{1/2} P S^{1/2}` | `:51-95` | same (eq. (9)); the potential is the derivative of the energy |
| The occupation matrix is taken over every Cartesian function of every shell with `l = 2` or `3` of the atom, in one block | `:19-33` | differs: eq. (9) projects on the `2l + 1` orbitals of one localized shell; a Cartesian d shell holds an s-type function and an f shell p-type functions |
| The U of an element is selected by the atom's symbol | `:56` | defect for ghosts (counterpoise item above) |

### Point charges (`scf/utils.rs`)

| Item | Where | Verdict |
|---|---|---|
| Nucleus–charge and charge–charge repulsion are in the nuclear repulsion, and the charges' attraction is in the core Hamiltonian | `:271-316` | same (captured) |
