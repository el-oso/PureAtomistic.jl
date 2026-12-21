# Correlation

`QuantumEngine.Correlation` computes correlation energies on a converged self-consistent field
result. It holds the RI-MP2 energy, restricted and unrestricted, and the data its later methods
read: the frozen core and the density-fitted MO integrals.

```julia
using QuantumEngine
using QuantumEngine.SCF: run_scf, RestrictedReference, HartreeFock, PackedJK
using QuantumEngine.Integrals: RIContext
using QuantumEngine.Correlation: frozen_core, ri_mo_integrals, mp2

r = run_scf(RestrictedReference(), mol, bs, HartreeFock(PackedJK()))
ctx = RIContext(bs, build_basis(mol, "def2-universal-jkfit"))
fc = frozen_core(mol)
mo = ri_mo_integrals(ctx, r.mo_coefficients[1], r.n_alpha, bs.nao - r.n_alpha; frozen = fc)
e = mp2(r, mo; frozen = fc)          # (E_corr, E_ss, E_os)
```

An unrestricted result takes a tuple of the α and β integrals, each built from its own orbitals
and occupied count.

## MO integrals

`MOIntegrals` holds `B^P_pq` with `(pq|rs) ≈ Σ_P B^P_pq B^P_rs` (`V^{-1/2}` of the context, the
eigenvalues at or below `RI_INVSQRT_CUTOFF` and `RI_RELATIVE_CUTOFF · λ_max` dropped) for the blocks `ov[a, i, P]`, `oo[j, i, P]` and
`vv[b, a, P]`. The first orbital index runs fastest:

- `view(ov, :, i, :)` is the `nvir × naux` matrix of occupied orbital `i`, a strided matrix that
  BLAS reads in place;
- `reshape(ov, :, naux)` is the `(ia|P)` matrix with the pair `ia` on the rows, the form a
  ring contraction `Σ_ia f(Δ_ia) B_ia^P B_ia^Q` reads;
- `reshape(oo, :, naux) * transpose(reshape(vv, :, naux))` is `(ij|ab)` in one product.

Each block is `ri_mo_tensor`'s: `ov = ri_mo_tensor(ctx, Cvir, Cocc)`, so its layout is the one
`ri_mo_tensor` already returns and no copy or permutation is made.

## Frozen core

`frozen_core(mol)` sums per atom `0` for `Z ≤ 2` (and ghost atoms), `1` for `Z ≤ 10`, `5` for
`Z ≤ 18`, `9` for `Z ≤ 36` and `18` for `Z ≤ 54`, the table of the oracle's
`correlation/mp2.rs:199-207`. `FrozenCore(n)` overrides it.

## Evaluation form

For each pair of active occupied orbitals (restricted: `i ≤ j`, the `i ≠ j` pairs counted twice;
unrestricted: `i < j` within each spin and every `(iα, jβ)`), one BLAS product
`W = B_i B_jᵀ` (`nvir × nvir`, inner dimension `naux`, `2 nvir² naux` flops), then one pass over
`(a, b)` with one division per element:

- `E_os += Σ_ab W_ab² / D_ab`, `E_ss += Σ_ab W_ab (W_ab − W_ba) / D_ab`,
  `D_ab = ε_i + ε_j − ε_a − ε_b`.

Memory: the `ov` block, `nvir · nocc_active · naux` numbers, and one `nvir × nvir` matrix per
worker. The pairs are dealt to the workers round-robin in a fixed order, each worker adds into its
own sums and the sums are added in worker order, so a result is `==` from call to call at a fixed
worker count. The contraction allocates nothing.

Against the oracle's `calculate_mp2_ri` (`correlation/mp2.rs:113-197`), which runs every ordered
pair `(i, j)`, the restricted sum runs half the products.

## Double hybrids

`double_hybrid_energy(scf, spec, mo; frozen)` adds the PT2 term of a double hybrid to a converged
Kohn–Sham result: `E_pt2 = c_os E_os + c_ss E_ss` with `(c_os, c_ss) = pt2(spec)` and the MP2 parts of
`mp2` on the run's own orbitals; `E_total = scf.energy + E_pt2`. The Kohn–Sham part `scf.energy` already
holds the weights `1 - a_x` and `1 - c` of the functional (B2PLYP, mPW2PLYP) or its own correlation
weight (DSD-PBEP86, 0.43). The registry holds B2PLYP (Grimme 2006: `a_x = 0.53`, `c = 0.27`),
DSD-PBEP86 (Kozuch and Martin 2011, set B: `a_x = 0.70`, `(c_os, c_ss) = (0.53, 0.25)`) and mPW2PLYP
(Schwabe and Grimme 2006: `a_x = 0.55`, `c = 0.25`).

The oracle scales the full MP2 of DSD-PBEP86 by 0.46 instead of 0.53 and 0.25 on the spin components,
and its full MP2 lies 1.1e-3 Ha (DSD-PBEP86) and 9.5e-5 Ha (mPW2PLYP) from QuantumEngine's with the
same fitting set, as against 6.5e-7 Ha for B2PLYP; the test suite compares B2PLYP only, at those
measured bounds. Against NWChem on the matched grid the B2PLYP total agrees to 1.6e-8 Ha and
DSD-PBEP86 to 2.2e-7 Ha (its Kohn–Sham part); mPW2PLYP has no NWChem reference and is pinned.

## Differences from the oracle

| | oracle (`correlation/mp2.rs`, 8871d5f1) | QuantumEngine |
|---|---|---|
| frozen count at or above the occupied count | prints a warning and freezes nothing (`:37-40`) | `ArgumentError` |
| `Z > 54` | freezes nothing for the atom (`:206`) | `ArgumentError` naming `Z`; pass `FrozenCore(n)` |
| `\|D\| ≤ 1e-14` | the term is skipped (`:129`, `:158`, `:188`) | no skip: the denominator of a gapped reference is bounded away from zero |
| output | the total correlation | the total and its same-spin and opposite-spin parts |

## Oracle speed gate

The `mp2` rows of `bench/oracle_gate.jl measure` (RI-MP2 with def2-SVP-JKFIT and the oracle's frozen core,
on the converged Hartree–Fock result built untimed), measured as described in
[the DFT gate](dft.md) ("Oracle speed gate"): Linux gate host, clock locked at 2000 MHz before and after,
`bench/results/oracle_gate_dft_2026-12-20_xc_mp2.json`. Speed-up = t_oracle / t_QE, medians of per-call
times.

| Case | Threads | QuantumEngine | Oracle | Speed-up |
|---|---|---|---|---|
| water/6-31G | 1 | 2.37 ms | 36.86 ms | 15.54 |
| water/6-31G | 4 | 1.33 ms | 14.09 ms | 10.63 |
| benzene/6-31G | 1 | 188.92 ms | 6863.09 ms | 36.33 |
| benzene/6-31G | 4 | 72.68 ms | 2236.30 ms | 30.77 |
| O2/6-31G (UMP2) | 1 | 5.90 ms | 278.44 ms | 47.20 |
| O2/6-31G (UMP2) | 4 | 3.53 ms | 96.16 ms | 27.23 |

The O2 `check` is a known oracle defect, listed in `ORACLE_DEFECT_CHECKS` and not compared
([Parity with the oracle](parity.md), "Known oracle defects"): QuantumEngine's correlation energy
−0.2387426295 Ha lies 3.81e-6 Ha above the oracle's −0.2387464364 Ha, whose UHF stops on the energy change
alone; QuantumEngine's value agrees with NWChem's −0.238742629821 Ha (References, below). The O2 cells
come from the stored samples (`oracle_gate.jl rederive`).

Apple M6 check (clocks not pinnable, run alone through the job queue;
`bench/results/oracle_gate_dft_mac_2026-12-20_xc_mp2.json`): water 18.99 and 9.40, benzene 42.66 and
24.22, O2 56.81 and 19.82 (1 and 4 threads).

## References

- The oracle at 4a78a1d printed −0.1280755678 Ha for water/6-31G RI-MP2 with its
  def2-SVP-JKFIT placeholder and one frozen orbital; QuantumEngine gives −0.12807556791562
  (1.2e-10 apart). The test suite compares the capture `water_mp2_631g` (water RHF) at the
  `mp2.energy` tolerance, 1e-9 Ha.
- NWChem 7.3.1 RI-UMP2 (`test/reference/nwchem_rimp2`): O2 triplet/6-31G with the same fitting
  set, metric and frozen core, −0.238742629821 Ha; QuantumEngine is 2.8e-10 Ha above, within
  the `mp2.energy` tolerance. The oracle's capture `o2_ump2_631g` is a known oracle defect
  ([Parity with the oracle](parity.md), "Known oracle defects"): its UHF stops on the energy change
  alone, and the UMP2 energy, first order in the orbital error, lies 6.33e-7 Ha below.
- Fermi.jl (`test/reference/fermi/mp2.jl`, conventional integrals): water/6-31G RHF MP2
  −0.12885091206169 (all electrons) and −0.12781376624665 (one frozen orbital). QuantumEngine's
  contraction on an exact factorization of the four-index integrals agrees to 1.1e-13 Ha; its
  RI-MP2 with def2-universal-jkfit lies 6.9e-6 Ha above (the fitting error of a JK set).
