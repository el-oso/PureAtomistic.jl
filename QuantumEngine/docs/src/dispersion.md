# Dispersion

The D3 dispersion correction with Becke–Johnson damping, D3(BJ), adds to a density functional the attraction it lacks between distant atoms: a
sum over atom pairs of `C6/r⁶` and `C8/r⁸` terms, damped at short distance, whose `C6` depends on the coordination numbers of the two atoms.
QuantumEngine does not have it yet; an input that asks for it (`dispersion true`, or a `vdw_kernel`) throws `NotImplemented`.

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
