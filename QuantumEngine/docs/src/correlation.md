# Correlation

`QuantumEngine.Correlation` computes correlation energies on a converged self-consistent field
result: RI-MP2 with its nuclear gradient, the PT2 term of double hybrids, the direct RPA, size-consistent
second-order Brillouin–Wigner theory, closed-shell CCSD and the (T) correction. All of them read the same three-index MO integrals, density-fitted or
exact, with a frozen core.

| Method | Function | Input word | References |
|---|---|---|---|
| RI-MP2 | `mp2` | `mp2` | restricted, unrestricted |
| MP2 gradient | `MP2Evaluator` | `mp2` in `gradient_from_input` and `optimize_from_input` | restricted, unrestricted |
| double-hybrid gradient | `MP2Evaluator` on a `KohnSham` or `KohnShamWord` method | `b2plyp`, `dsd-pbep86`, `mpw2plyp` in `gradient_from_input` and `optimize_from_input` | restricted, unrestricted |
| direct RPA | `drpa` | `rpa` (on PBE0 orbitals) | restricted, unrestricted |
| BW-s2 | `bws2` | `bws2` | restricted, unrestricted |
| CCSD, CCSD(T) | `ccsd`, `ccsd_t` | `ccsd`, `ccsd(t)` | restricted |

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

## Direct RPA

`drpa(scf, mo; frozen, nquad = 20)` is the direct random-phase approximation on the orbitals of a converged run, Hartree–Fock or
Kohn–Sham (X. Ren, P. Rinke, C. Joas, M. Scheffler, J. Mater. Sci. 47, 7447 (2012), doi:10.1007/s10853-012-6570-4, arXiv:1203.5536, read in the arXiv version, the equation for `E_c^RPA` as a
trace over `ln(1 − χ⁰v) + χ⁰v`):

```
E_c = 1/(2π) ∫₀^∞ dω [ln det(1 + Π(iω)) − tr Π(iω)],
Π_PQ(iω) = Σ_ia s Δ_ia/(Δ_ia² + ω²) B^P_ia B^Q_ia,   Δ_ia = ε_a − ε_i,
```

with `s = 4` for a restricted reference and `s = 2`, summed over both spins, for an unrestricted one. The correlation energy goes with the
exact-exchange energy of the same orbitals.

- Quadrature: `nquad` Gauss–Legendre points `t` with `ω = (1 + t)/(1 − t)`, the oracle's grid. In STO-3G the energies of H2 and water
  differ by 5.9e-14 and 2.1e-13 Ha from the closed form `½ Σ_n (Ω_n − A_nn)`, `Ω_n²` the eigenvalues of `Δ^½ (Δ + 4K) Δ^½` and
  `A = Δ + 2K`, which has no frequency grid. For water/6-31G 60 points change the energy by 1.7e-12 Ha. With the 1s orbital of the heavy atom
  correlated, whose gaps near 20 Ha widen the range of frequencies, the error at 20 points is 6.6e-9 Ha (H3O+ and NH3+ in STO-3G) and 4e-12 at 40. The default stays at 20.
- Per frequency: the rows of the `(ia|P)` matrix are scaled by `√(s Δ/(Δ² + ω²))` in blocks of 512 and added to `Π` by symmetric rank-k
  updates, `nocc nvir naux²` flops; then `ln det(1 + Π) = 2 Σ ln L_PP` from a Cholesky factorization. The frequencies are shared
  among the workers, and their integrands are added in order, so the result does not depend on the number of workers.
- Memory: the `ov` block, and per worker `naux²` and `512 naux` numbers.

Water/6-31G on Hartree–Fock orbitals agrees with the oracle's cell to 1e-8 Ha. The input `method rpa` runs on PBE0 orbitals, where the
oracle's own orbitals carry its gradient defect ([Parity with the oracle](parity.md)); there the two differ by 1.04e-5 Ha.

## Second-order Brillouin–Wigner theory

`bws2(scf, mo; frozen, variant = :bws2)` is the size-consistent BW-s2 of K. Carter-Fenk and M. Head-Gordon, J. Chem. Phys. 158, 234108
(2023), doi:10.1063/5.0150033, arXiv:2303.06271v2, read in that version: MP2 whose occupied Fock block is `F + ½W[t]`, with `W` built from the amplitudes themselves.

1. Diagonalize `F + ½W = U ε̃ Uᵀ` and rotate the occupied index of `B` with `U`.
2. `t_ij^ab = (ia|jb)/(ε̃_i + ε̃_j − ε_a − ε_b)` in that basis.
3. `W = ½(X + Xᵀ)`, rotated back, with `X_ij = Σ_kab (2t_ik^ab − t_ik^ba)(ja|kb)` for a restricted reference, and
   `X_ij = Σ_{k∈σ} Σ_ab (t_ik^ab − t_ik^ba)(ja|kb) + Σ_{k∈σ'} Σ_ab t_ik^ab (ja|kb)` for spin `σ` of an unrestricted one.
4. Repeat until no element of `W` changes by more than `tol`. `E = tr W` restricted, `2E = tr W^α + tr W^β` unrestricted.

**Normalization.** The paper requires `tr W = E` and that a two-electron system is given its second-order Brillouin–Wigner energy, so that the shift of a single doubly occupied orbital is its pair energy. Its definition
of `W` with unrestricted sums over spin orbitals has the trace `4E`; the closed-shell sums above have both properties, and per spin
they are a quarter of the spin-orbital sum `Σ_kab [t_ik^ab (jk‖ab) + t_jk^ab (ik‖ab)]`. The test suite checks that H2 in a minimal basis gives the root of
`E = K²/(D + E)`, and that two H2 molecules without interaction give twice one of them at any rotation of their degenerate orbitals.

**`variant = :pair`** is the oracle's equation: each pair of canonical orbitals has its own shift, `e_ij = Σ_ab M_ab/(D_ab + e_ij)`. It is not
invariant to a rotation of degenerate occupied orbitals: for the two H2 molecules it gives −0.0261718 Ha in localized orbitals, twice one molecule, and
−0.0262059 Ha in orbitals rotated by 45°.

Both return the MP2 energy and the energy with one global shift, `E = Σ M/(D + E)`, which is not size-consistent.

Per iteration and occupied orbital `i` there are two matrix products, `(kb|ia)` for all `k`, `b` at once and the contraction of its amplitudes with `B`,
`4 nocc nvir² naux` flops together. Memory: the `ov` block twice, and per worker `nvir² nocc`, `nvir²` and `nvir naux` numbers.

| 6-31G, def2-SVP-JKFIT, frozen core | MP2 (Ha) | global BW2 | `:pair` | `:bws2` | iterations of `:bws2` |
|---|---|---|---|---|---|
| water | −0.1280274250 | −0.1235317178 | −0.1274857892 | −0.1267605187 | 7 |
| O2 triplet | −0.2387426297 | −0.2213591813 | −0.2379647978 | −0.2337796281 | 8 |

An unrestricted result is taken on its own orbitals, without a singles term. The paper's open-shell results use pseudocanonical restricted open-shell orbitals and a
singles term, so they are not comparable with the O2 row.

## Exact integrals

`exact_mo_integrals(eri, C, nocc, nvir; frozen, memory_limit_bytes)` returns an `MOIntegrals` whose products are the four-center integrals, so
every method runs without a fitting set through the same code. The integrals over the `np = nao(nao + 1)/2` function pairs form a
positive semidefinite matrix `V diag(λ) Vᵀ`; `V √λ` are three-index factors with at most `np` auxiliary functions. Eigenvalues at or below
`eps(T) · np · λ_max` are dropped. The diagonalization costs `O(np³)` operations and `4 np²` numbers, so this serves references for small
molecules: water/6-31G has `np = 91`. The MP2 energies of water/6-31G on these factors agree with Fermi.jl's conventional ones to 1.1e-13 Ha.
`mo_integrals(scf, bs, aux; integrals = :exact)` gives them for the orbitals of a result, `integrals = :fitted`, the default, the density-fitted ones; every method takes either.

The error of a fitting set is the energy on the fitted integrals less the one on the exact factors, both on the same orbitals (water/6-31G, one frozen orbital):

| Method | exact (Ha) | oracle's def2-SVP-JKFIT, 44 functions | def2-universal-jkfit, 133 functions |
|---|---|---|---|
| MP2 | −0.1278137662 | −2.6e-4 | +6.9e-6 |
| dRPA | −0.1370912473 | +1.4e-3 | +1.6e-5 |
| BW-s2 | −0.1265511577 | −2.6e-4 | +6.8e-6 |
| CCSD | −0.1344712635 | +3.7e-4 | +4.9e-6 |
| (T) | −0.0009849201 | −7.5e-6 | +6.7e-8 |

An input without `aux_basis` uses def2-universal-jkfit. Both sets are made for Coulomb and exchange matrices, not for correlation energies.

## CCSD

`ccsd(scf, mo; frozen)` solves the closed-shell coupled-cluster equations with singles and doubles on a restricted Hartree–Fock result, on fitted
or exact integrals. `mo` holds all three blocks (`blocks = (:ov, :oo, :vv)`).

**Equations.** The singles are absorbed into the integrals: with the first index of every pair in the orbitals `φ_a − Σ_k t_k^a φ_k` and the
second in `φ_i + Σ_c t_i^c φ_c`, `e^{−T₁} H e^{T₁}` is a Hamiltonian of the same form, and the equations are those of coupled-cluster doubles.
On three-index factors the transformation costs `nvir² nocc naux`. The dressed quantities, the residuals and the intermediates are written out in the
docstrings of `ccsd_residual!` and `_dress!`: the one-body blocks `F_kc`, `E_ac` and `E_ki`, the hole ladder `W_klij`, two ring intermediates
and the particle ladder. The arrangement is this program's. The test suite checks it against `⟨Φ|e^{−T} H e^T|0⟩` evaluated by operators on Slater determinants, for random
amplitudes and a random Fock matrix in STO-3G: water with one frozen orbital (eight electrons in six orbitals, 225 determinants, agreement 4e-15) and H3O+ distorted to have
no symmetry, with one frozen orbital (1225 determinants) and with none (3136); and against full CI for two electrons.

**Iteration.** Updates `r/D` from the MP2 amplitudes with DIIS over 8 pairs (`SCF.DIIS`, the doubles and the singles as one square matrix). It stops when
the energy changes by less than `energy_tol = 1e-8` and no residual element exceeds `residual_tol = 1e-6`, and throws a `NumericalError` with the last residual after `maxiter = 50`
evaluations.

**Evaluation form.** With `N = nocc nvir`, multiplications per residual:

| Term | Matrix product | Shapes | Multiplications |
|---|---|---|---|
| `V^P_ai = Σ_kc u_ik^ac B^P_kc` | `U · B` | `(N × N)(N × naux)` | `N² naux` |
| Coulomb rings with the bare term, `(B + V)(B + V)ᵀ` | `Y · Yᵀ` | `(N × naux)(naux × N)` | `N² naux` |
| exchange rings | four products of `u`, `t` and exchange integrals | `(N × N)(N × N)` | `4 N³` |
| particle ladder, for each `a`: `(ac\|bd)`, `b ≤ a` | `B_a · Bᵀ` | `(nvir × naux)(naux × a nvir)` | `½ nvir⁴ naux` in all |
| particle ladder, for each `a`: contraction | `(ac\|bd)ᵀ · t` | `(a × nvir²)(nvir² × nocc²)` | `½ nvir⁴ nocc²` in all |
| hole ladder | `t · W` | `(nvir² × nocc²)(nocc² × nocc²)` | `nvir² nocc⁴` (twice, with `W`) |
| `(ac\|ki)` | `B_vv · B_ooᵀ` | `(nvir² × naux)(naux × nocc²)` | `N² naux` |
| one-index terms, for each `(b, j)` | `E · t`, `t · E` | `(nvir × nvir)(nvir × nocc)`, `(nvir × nocc)(nocc × nocc)` | `N² (nvir + nocc)` |

`(ab|cd)` is formed for one `a` at a time and never stored. The products run by blocks of columns and the particle ladder by `a` on the worker pool; the product that builds `W` of the hole ladder runs on the calling thread.

**Memory.** Ten arrays of `N²` numbers, two for each stored DIIS pair, and `nvir³` per worker. `ccsd` counts them against `memory_limit_bytes` (8 GiB by default) before it
allocates.

## The triples correction

`ccsd_t(cc, scf, mo; frozen)` adds (T), from the spin-orbital expressions of Project 6 of the Crawford group's
[programming projects](https://github.com/CrawfordGroup/ProgrammingProjects):

```
E_T = 1/36 Σ_ijkabc t(c) D [t(c) + t(d)],
D t(c) = P(i/jk) P(a/bc) [Σ_e t_jk^ae ⟨ei‖bc⟩ − Σ_m t_im^bc ⟨ma‖jk⟩],   D t(d) = P(i/jk) P(a/bc) t_i^a ⟨jk‖bc⟩.
```

The closed-shell form runs over occupied triples `i ≥ j ≥ k`. For each of the six permutations of a triple, two products build the connected
part, `(nvir × nvir)(nvir × nvir²)` for the particle term and `(nvir² × nocc)(nocc × nvir)` for the hole term, `6 (nvir⁴ + nocc nvir³)` multiplications per triple.
The test suite compares it with the spin-orbital sums in loops for random amplitudes. The integrals `(db|kc)`, `nocc nvir³` numbers, are formed once; per worker there are two `nvir³` arrays.

### Requirements for a tensor contraction package

Every contraction above is a small kernel, one `mul!` on reshaped arrays with a permutation where the order of the indices needs one. These
are the shapes and permutations a general contraction package has to serve to replace them. Arrays are named by their index order in memory, first index fastest; `P` is the
auxiliary index.

| Kernel | Contraction | Permutation before or after the product |
|---|---|---|
| `V` | `V[a,i,P] = u[a,i,c,k] B[c,k,P]` | none |
| exchange amplitudes | `Tx[a,i,b,j] = t[a,j,b,i]` | `(1,4,3,2)` |
| exchange integrals | `Gx[d,l,c,k] = B[d,k,P] B[c,l,P]` | `(1,4,3,2)` after |
| `(ac\|ki)` | `X[a,i,c,k] = B[c,a,P] B[k,i,P]` | `(2,4,1,3)` after |
| exchange rings | `Y[a,i,b,j] = C[a,i,c,k] Tx[c,k,b,j]` | `(1,4,3,2)` after, for one of the two uses |
| particle ladder | `r[a,i,b,j] += B[c,a,P] B[d,b,P] t[c,i,d,j]` | `(1,3,2,4)` before (amplitudes) and after |
| hole ladder | `r[a,i,b,j] += t[a,k,b,l] W[k,l,i,j]` | `(1,3,2,4)` before and after |
| one-index terms | `H[a,i,b,j] += E[c,a] t[c,i,b,j]`, `−t[a,k,b,j] E[k,i]` | none, with `(b,j)` as a batch index |
| triples, particle term | `M[A,B,C] = t[A,d,p,q] I[d,B,C,r]` | six orders of `(A,B,C)` after |
| triples, hole term | `M[A,B,C] −= t[A,B,p,l] J[l,C,q,r]` | six orders of `(A,B,C)` after |

Needed besides: views of leading blocks (`b ≤ a` in the particle ladder), strided middle indices (`t[A,B,p,l]` at a fixed `p`), accumulation (`α`, `β`),
caller-owned buffers with no allocation, one-threaded products inside a caller's worker pool, and Float32.

## The MP2 gradient

`MP2Evaluator(Evaluator(HartreeFock(jk), basis); frozen, aux_basis)` returns the energy and nuclear gradient of Hartree–Fock plus RI-MP2, restricted or
unrestricted, on every J/K path, and takes the place of an `Evaluator` in the optimizers, the nudged elastic band and the dynamics. The steps are
`mp2_relaxed_density!` on an `MP2GradientWorkspace` and `mp2_gradient!`; their docstrings hold the working equations.

1. Amplitudes, one occupied orbital `k` at a time with all its partners: `Γ^P_ia = Σ_jb T_ij^ab B^P_jb` and the unrelaxed blocks `P_ij`, `P_ab`.
   `Γ` and the three blocks of `B` stay in memory.
2. The frozen–active block `P_fi = h Σ_aP Γ^P_ia B^P_fa/(ε_i − ε_f)`. The energy depends on the mixing of frozen and active orbitals, so this block is not zero.
3. The occupied–virtual block from one coupled-perturbed Hartree–Fock equation (`SCF.solve_response!`, relative residual 1e-8) instead of one per coordinate.
4. `W²` and the derivative integrals: the one-electron and Pulay kernels of the Hartree–Fock gradient, `Σ_σ tr(P²_σ G_σ^x[P⁰])` on the J/K path of the run
   (`Gradients.two_electron_cross_gradient!`), and the three- and two-center derivatives with the weights `V^{-1/2} Γ` in blocks of auxiliary shells.

The equations were derived here from the stationarity of the Lagrangian `E_c + Σ z_ai F_ai` and afterwards compared with eq. (62) of J. A. Pople, R. Krishnan,
H. B. Schlegel and J. S. Binkley, Int. J. Quantum Chem. Symp. 13, 225 (1979), doi:10.1002/qua.560160825, which has the gradient of exact-integral MP2 with every
orbital correlated: its factors of the first-order Fock matrix are `P_ij` and `P_ab`, those of the overlap derivative `W²`, and its orbital rotations bring the right-hand side of the
response equation, which the paper solves for each coordinate. Fitted integrals and the frozen core are not in it. The equations are also checked in three independent
ways: the diagonal of the unrelaxed blocks against derivatives of the energy in the orbital energies, `tr(P² D)` against the MP2 energy in an electric field, and the gradient against
three-step central differences of the energy.

The metric `V^{-1/2}` drops eigenvalues at or below its cutoffs, and the derivative of the projector onto the kept ones is left out, as in the density-fitted Hartree–Fock gradient;
`MP2Evaluator` counts the dropped ones in `dropped`.

**Memory.** With `N = nocc + nvir`: `naux (N² + nocc nvir)` numbers for the integrals and `Γ`, two `nvir · nocc × nvir` arrays per amplitude worker, and `2 nocc nvir naux` for
the fitted weights; a density-fitted exchange adds `2 nao nocc naux` per spin for the cross term. In 6-31G with def2-SVP-JKFIT that is 13 MB for benzene (18 MB on `RIJK`) and 3.1 GB for
C32H66 (4.3 GB on `RIJK`). The sum is checked against `memory_limit_bytes` before anything is allocated.

## The double-hybrid gradient

The energy of a double hybrid is `E = E_KS + c_os E_os + c_ss E_ss`, the PT2 parts on the Kohn–Sham orbitals and orbital energies. The orbitals make the Kohn–Sham energy
stationary, not `E`, so the gradient needs their response, as in MP2, and it is the MP2 gradient above with the Kohn–Sham matrix `h + J − c_x K + V_xc` in the place of the
Hartree–Fock one:

- The amplitudes are scaled by `(c_os, c_ss)`, the fractions of the functional.
- The response operator is `J[D] − c_x K[D] + ∫ f_xc D`, with the exact-exchange fraction and the kernel of the functional (`DFT.xc_kernel_contract!`). It enters the right-hand
  side, the response equation and `W_ij`.
- The cross term has `c_x K`, and one term is new: `Σ_σ tr(P²_σ V_xc,σ^x[P⁰])`, the derivative of the exchange-correlation potential at a fixed density, with the motion
  of the grid points and of the Becke weights (`DFT.xc_potential_gradient!`).

`MP2Evaluator(Evaluator(KohnSham(spec, jk; grid), basis); frozen, aux_basis)` returns the energy and the gradient, with the fractions of `spec`, on every J/K path. In an input file the
method word does the same, as a `KohnShamWord`, for a force output and for a geometry optimization; the band, transition-state, frequency and dynamics jobs refuse it, as they refuse `mp2`.

`Gradients.mp2_energy_gradient(mol, bs, scf, builder, aux; c)` runs the steps on a converged Kohn–Sham result: the kernel workspace on the run's own grid and functional
(`XCSecondWorkspace` with `nmax = 1`), the relaxed density, which leaves the new term in the workspace, and the gradient. The kernel and the exact J and K of the response share the
workers; all of them stop before those of the gradient start. The arrays of the response and of the relaxed density stand in structs that do not name the Fock builder, so the solver steps of the response and
the algebra of the density are compiled once per element type and number of spins; the J and K products, the kernel and the functions that call them are compiled once per path and functional.

The equations are those of the MP2 gradient and of the exchange-correlation kernel; the published derivation (F. Neese, T. Schwabe, S. Grimme, J. Chem. Phys. 126, 124115
(2007), doi:10.1063/1.2712433) was not opened. They are checked by `tr(P² D)` against the PT2 energy in an electric field, by the gradient against three-step central differences of
the energy, with each of the three uses of the kernel and the new term shown to be needed (restricted, water), and by a functional without a semilocal part and with full exchange, whose
gradient is that of MP2. The finite differences of DSD-PBEP86 take a variant whose Perdew–Zunger part is continuous, because the energy of the published functional
jumps ([Density functional theory](dft.md), "A functional that jumps").

**Memory.** The kernel workspace adds, for `N` atoms, `n` basis functions and batches of 256 points, about `4n² + 41 · 256 n + 66 · 256 N + 130 N²` numbers per worker of its own (3 of 4 workers run the kernel). In 6-31G that is 7.8 MB for
benzene and 0.07 GB for C32H66 with one worker, 23 MB and 0.2 GB with three. The last two terms, of which the Hessian alone uses most, are 1.8 MB of it per worker for benzene, below the
13 MB of the MP2 gradient itself, and are allocated all the same. `DFT.xc_second_bytes` counts them and the limit is checked before they are allocated.
The kernel is also kept at the grid points, 8 numbers per point for a closed shell and 26 for two spins (a GGA), when the limit leaves four times the need of the MP2 workspace beside it.
Otherwise every contraction evaluates the functional again, with the same result.

## Differences from the oracle

| | oracle (`correlation/mp2.rs`, 8871d5f1) | QuantumEngine |
|---|---|---|
| frozen count at or above the occupied count | prints a warning and freezes nothing (`:37-40`) | `ArgumentError` |
| `Z > 54` | freezes nothing for the atom (`:206`) | `ArgumentError` naming `Z`; pass `FrozenCore(n)` |
| `\|D\| ≤ 1e-14` | the term is skipped (`:129`, `:158`, `:188`) | no skip: the denominator of a gapped reference is bounded away from zero |
| output | the total correlation | the total and its same-spin and opposite-spin parts |

## The oracle's post-HF code

What the oracle at commit 8871d5f1 does beyond RI-MP2, and how QuantumEngine treats each part: "same", "differs", or "defect" (a
row under "Known oracle defects" in [Parity with the oracle](parity.md)). Line
numbers are of that commit.

| Oracle code | What it does | QuantumEngine |
|---|---|---|
| `correlation/rpa.rs:13-51` | dRPA from the α orbitals and energies, with the frozen core of MP2 | Same for a closed shell; defect for an open one, which it treats as closed |
| `correlation/rpa.rs:63-125` | 20 Gauss–Legendre points mapped by `ω = (1 + t)/(1 − t)`; `Π(ω)` diagonalized at each | Same grid; Cholesky factor instead of eigenvalues |
| `runners/mod.rs:267`, `runners/single_point.rs` | `method rpa` runs on PBE0 orbitals and prints the Kohn–Sham energy plus E_c as the total | Same orbitals and E_c; the total with the exact-exchange energy of the orbitals is printed too |
| `correlation/bws2.rs:153-290` | Brillouin–Wigner by pairs: Newton's method for `e_ij = Σ_ab M_ab/(Δ + e_ij)`, an `i ≠ j` pair with its spin-summed energy, then a global BW2 energy | Same as `variant = :pair`; the default is the published BW-s2 |
| `correlation/bws2.rs:12-28` | The header claims size consistency | Defect: the pair equation changes under a rotation of degenerate occupied orbitals |
| `correlation/bws2.rs:295-483` | Unrestricted: one shift per spin pair; no global BW2 energy | Same as `variant = :pair` |
| `correlation/ccsd.rs:17-145` | Closed-shell CCSD on RI integrals, each an `naux` dot product; MP2 start; stops at an energy change of 1e-7 after iteration 3 or after 50 iterations, without a message in the latter case | Differs: matrix products, energy and residual tests, an error when not converged |
| `correlation/ccsd.rs:146-479` | Residuals with `F_me`, `F_ae`, `F_mi`, `W_mnij`, two ring terms and the ladder; two damped updates (0.4 old, 0.6 new), then DIIS of 8 | Defect: seven wrong or missing terms, 5.55e-3 Ha below the CCSD energy of water/6-31G on the same integrals |
| `correlation/ccsd.rs:488-512` | (T) always runs, for `ccsd` as well | Differs: `ccsd(t)` only |
| `correlation/ccsd_t.rs:18-190` | Closed-shell (T) over unique occupied triples | Same formula |
| `input/parser.rs:1132` | `ccsd`, `ccsd(t)` and `uccsd` are one method | Differs |
| `gradients/mp2.rs:41-320` | Relaxed MP2 density: every orbital correlated, conventional integrals, one-particle blocks with a prefactor ½ where the spin-summed density has 2, Lagrangian integrals one at a time, α orbitals only | Defect: not the derivative of the RI, frozen-core energy the optimizer adds |
| `gradients/mp2.rs:213` | A failed Z-vector solve is replaced by zeros | Differs: an error |
| `gradients/mp2.rs:523-601` | The finite-difference fallback | Never reached for a closed shell |
| `optimization/optimizer.rs:112-135` | The only caller of the MP2 gradient | Differs: `gradient_from_input` takes it too |
| `optimization/optimizer.rs:112-136` | The gradient of a double hybrid: the Kohn–Sham gradient plus `c_mp2` times the function that computes the MP2 gradient, on the Kohn–Sham orbitals; an auxiliary set that does not load drops the correlation without a message | Defect: see below |
| `runners/single_point.rs:232-251` | The PT2 energy of a double hybrid with one factor for both spin parts (0.27, 0.25 and 0.46 for B2PLYP, mPW2PLYP and DSD-PBEP86) | Differs: `(c_os, c_ss)` of the functional |

### The oracle's double-hybrid gradient

The orbital response of a double hybrid is that of its own Kohn–Sham matrix. The oracle's is the Hartree–Fock one on Kohn–Sham orbitals
(`gradients/mp2.rs:193-214`): its matrix is `Δε + 4(ia|jb) − (ib|ja) − (ij|ab)`, with the full exchange and without an exchange-correlation
kernel, and a solve that fails gives zeros. Its derivative terms (`gradients/mp2.rs:323-518`) are the one-electron, overlap and two-electron ones, the exchange
part of the cross term again with the factor of Hartree–Fock, and the derivative of the exchange-correlation potential at fixed density is missing. So three kernel terms are absent and the
exact-exchange fraction is wrong, besides the defects of its MP2 gradient. It is no reference for QuantumEngine; finite differences of QuantumEngine's own energy are.
Because it calls one function for MP2 and for a double hybrid and that function reads nothing of the functional, its stored `g_mp2` cells are also its
times for the PT2 part of a double-hybrid gradient. It does less work than the gradient needs.

### Captured post-HF runs

`[case.<name>]` in `test/oracle/references.toml`, 6-31G with def2-SVP-JKFIT, SCF converged to 1e-10.

| Case | Captured (Ha) |
|---|---|
| `water_rpa_631g` | dRPA on PBE0 orbitals −0.1711361745 |
| `water_bws2_631g` | MP2 −0.1280274249, BW2 −0.1235317175, pairs −0.1274857891, largest shift 0.0206929416 |
| `o2_bws2_631g` | MP2 −0.2387464364, pairs −0.2379670858 |
| `water_ccsd_1e10` | CCSD −0.1396486108 after 13 iterations, (T) −0.0010357751 |
| `h2_mp2_631g_opt` | −1.1441269246 at 0.74039 Å; defect |

The cells in `bench/results/oracle_cache/` hold each kernel's result in full precision. `drpa` runs on Hartree–Fock orbitals (water
−0.135621099, benzene −0.555291352), so it does not compare with `water_rpa_631g`. The `g_mp2` cell of water in STO-3G shows the wrong
gradient without a reference: on the oxygen it has the components (−0.017073, 0.009128, 0.006866) Ha/bohr, though the molecule lies in
the xz plane and is symmetric in x, so the first two must be 0.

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

### The methods beyond MP2

`bench/correlation_gate.jl measure` times the cells below on the Linux gate host, clock locked at 2000 MHz before and after, against the stored runs of both builds of the oracle; the
faster build counts (`bench/results/correlation_gate_2026-12-22.json`, with every sample; the package is that of aab0a0b0a). The `opt_mp2` rows are of e7590c6a4
(`bench/results/correlation_gate_2026-12-22_opt_mp2.json`). One warm process per thread count, seven rounds, medians of per-call times. 6-31G with def2-SVP-JKFIT and the
default frozen core where nothing else is said, on the converged Hartree–Fock result built untimed. Every cell but `ccsd_triples` and the optimization contains the fitted integrals.

| Cell | Case | Work | Threads | QuantumEngine (ms) | Oracle (ms) | Speed-up |
|---|---|---|---|---|---|---|
| `ri_mo3` | water | fitted integrals `ov`, `oo`, `vv` | 1 | 2.445 | 37.2 | 15.20 |
| `ri_mo3` | water | fitted integrals `ov`, `oo`, `vv` | 4 | 1.353 | 14.4 | 10.62 |
| `ri_mo3` | methane | the same | 1 | 5.858 | 90.7 | 15.48 |
| `ri_mo3` | methane | the same | 4 | 3.518 | 33.0 | 9.39 |
| `drpa` | water | direct RPA | 1 | 2.737 | 39.8 | 14.55 |
| `drpa` | water | direct RPA | 4 | 1.374 | 18.9 | 13.75 |
| `drpa` | benzene | the same | 1 | 225.6 | 7044 | 31.23 |
| `drpa` | benzene | the same | 4 | 83.3 | 2445 | 29.35 |
| `bws2` | water | `:bws2` against the pair-shift equation | 1 | 2.587 | 37.3 | 14.44 |
| `bws2` | water | `:bws2` against the pair-shift equation | 4 | 1.550 | 15.2 | 9.78 |
| `bws2` | benzene | the same | 1 | 371.8 | 6977 | 18.77 |
| `bws2` | benzene | the same | 4 | 124.7 | 2177 | 17.46 |
| `bws2` | O2 | the same | 1 | 8.248 | 280.5 | 34.01 |
| `bws2` | O2 | the same | 4 | 4.467 | 89.7 | 20.08 |
| `bws2_pair` | water | `:pair`, the oracle's equation | 1 | 2.400 | 37.3 | 15.56 |
| `bws2_pair` | water | `:pair`, the oracle's equation | 4 | 1.343 | 15.2 | 11.29 |
| `bws2_pair` | benzene | the same | 1 | 216.8 | 6977 | 32.18 |
| `bws2_pair` | benzene | the same | 4 | 80.0 | 2177 | 27.20 |
| `bws2_pair` | O2 | the same | 1 | 6.382 | 280.5 | 43.96 |
| `bws2_pair` | O2 | the same | 4 | 3.599 | 89.7 | 24.92 |
| `ccsd_t_total` | water | integrals, CCSD and (T) | 1 | 4.671 | 373.1 | 79.88 |
| `ccsd_t_total` | water | integrals, CCSD and (T) | 4 | 4.491 | 353.0 | 78.62 |
| `ccsd_t_total` | methane | the same | 1 | 10.5 | 2109 | 201 |
| `ccsd_t_total` | methane | the same | 4 | 7.855 | 2048 | 261 |
| `ccsd_iteration` | water | one CCSD iteration | 1 | 0.154 | 25.8 | 167 |
| `ccsd_iteration` | water | one CCSD iteration | 4 | 0.233 | 26.0 | 112 |
| `ccsd_iteration` | methane | the same | 1 | 0.354 | 167.8 | 475 |
| `ccsd_iteration` | methane | the same | 4 | 0.370 | 167.8 | 454 |
| `ccsd_triples` | water | (T) at given amplitudes | 1 | 0.224 | 1.074 | 4.81 |
| `ccsd_triples` | water | (T) at given amplitudes | 4 | 0.109 | 0.394 | 3.60 |
| `ccsd_triples` | methane | the same | 1 | 0.729 | 4.410 | 6.05 |
| `ccsd_triples` | methane | the same | 4 | 0.270 | 1.534 | 5.68 |
| `mp2_density_all` | H2 | MP2 density, all electrons | 1 | 0.230 | 36.7 | 159 |
| `mp2_density_all` | H2 | MP2 density, all electrons | 4 | 0.305 | 35.3 | 116 |
| `mp2_density_all` | water | the same, STO-3G | 1 | 1.666 | 65190 | 39139 |
| `mp2_density_all` | water | the same, STO-3G | 4 | 1.137 | 63176 | 55564 |
| `g_mp2_all` | H2 | MP2 gradient, all electrons | 1 | 0.922 | 45.3 | 49.12 |
| `g_mp2_all` | H2 | MP2 gradient, all electrons | 4 | 1.034 | 38.4 | 37.17 |
| `g_mp2_all` | water | the same, STO-3G | 1 | 13.3 | 64314 | 4822 |
| `g_mp2_all` | water | the same, STO-3G | 4 | 12.9 | 65301 | 5065 |
| `g_mp2` | H2 | MP2 gradient, frozen core | 1 | 0.925 | 45.3 | 48.95 |
| `g_mp2` | H2 | MP2 gradient, frozen core | 4 | 1.032 | 38.4 | 37.22 |
| `g_mp2` | water | the same, STO-3G | 1 | 13.3 | 64314 | 4843 |
| `g_mp2` | water | the same, STO-3G | 4 | 12.9 | 65301 | 5060 |
| `g_dh` | H2 | PT2 part of the B2PLYP gradient; shown only | 1 | 73.8 | 45.3 | 0.61 |
| `g_dh` | H2 | PT2 part of the B2PLYP gradient; shown only | 4 | 27.8 | 38.4 | 1.38 |
| `g_dh` | water | the same, STO-3G | 1 | 211 | 64314 | 305 |
| `g_dh` | water | the same, STO-3G | 4 | 79.4 | 65301 | 823 |
| `opt_mp2` | H2 | optimization of H2 from 1.40 bohr | 1 | 19.8 | 116.3 | 5.87 |
| `opt_mp2` | H2 | optimization of H2 from 1.40 bohr | 4 | 19.8 | 90.4 | 4.57 |
| `opt_mp2_evaluation` | H2 | one energy and gradient of it | 1 | 6.606 | 58.2 | 8.80 |
| `opt_mp2_evaluation` | H2 | one energy and gradient of it | 4 | 6.596 | 45.2 | 6.85 |
| `opt_dh` | H2 | the same optimization with B2PLYP | 1 | 509 | 1387 | 2.72 |
| `opt_dh` | H2 | the same optimization with B2PLYP | 4 | 201 | 434 | 2.15 |
| `opt_dh_evaluation` | H2 | one energy and gradient of it | 1 | 170 | 694 | 4.08 |
| `opt_dh_evaluation` | H2 | one energy and gradient of it | 4 | 67.0 | 217 | 3.23 |

- CCSD is gated twice, on the total time and per iteration, because the oracle solves other equations and takes another number of steps. The iteration's time is the total less the
  integrals and the triples, divided by the number of iterations.
- The oracle's gradient cells correlate every electron with conventional integrals, and their density is wrong, so the ratios compare the time to a gradient and
  not the same work ([Parity with the oracle](parity.md)). QuantumEngine is timed with its default frozen core and with every electron correlated.
- `g_dh` of H2 does not decide the gate. The oracle's gradient has no functional and no grid ("The oracle's double-hybrid gradient"); the part that both programs compute is `g_mp2`,
  0.9 ms, and the rest are the grid terms: one evaluation of the second derivatives of B2PLYP at 45,200 points, four contractions with the kernel and one traced gradient. The double-hybrid gradient is judged by
  `opt_dh`, which ends 3.7e-7 Ha below the oracle's energy, and by `g_dh` of water (`bench/results/correlation_gate_2026-12-22_double_hybrid.json`).
  Both time a `KohnSham` method; an input file runs the same steps on a `KohnShamWord`, which is not timed.
- Benzene in 6-31G, integrals, CCSD (15 iterations) and (T) with 15 active occupied and 45 virtual orbitals: 6.96 s at 1 thread and 2.21 s at 4, medians of seven calls, 157 and
  161 MB above the package (`bench/results/correlation_benzene_ccsd_2026-12-22.jsonl`). The oracle was not run on this case.
- `opt_mp2` runs in QuantumEngine's default set, def2-universal-jkfit, and ends 6.2e-6 Ha below the oracle's energy. The two fitting sets
  differ by 5.2e-7 Ha for H2 at 1.4 bohr. The oracle follows a gradient that is not the derivative of its energy; how much of the rest that explains is not measured.

Peak memory of one call above that of the loaded and compiled package, against the oracle's peak of the whole process. The whole QuantumEngine process, with
the Julia runtime and all compiled code, peaked at 1.05 to 1.19 GB:

| Cell | Case | Threads | QuantumEngine (MB) | Oracle (MB) |
|---|---|---|---|---|
| `drpa` | benzene | 1 | 21.4 | 51.1 |
| `drpa` | benzene | 4 | 26.0 | 202.9 |
| `bws2` | benzene | 1 | 22.0 | 51.0 |
| `bws2` | benzene | 4 | 21.6 | 190.1 |
| `bws2_pair` | benzene | 1 | 21.9 | 51.0 |
| `bws2_pair` | benzene | 4 | 23.0 | 190.1 |
| `ccsd_t_total` | water | 1 | 1.0 | 14.5 |
| `ccsd_t_total` | water | 4 | 1.4 | 13.7 |
| `ccsd_t_total` | methane | 1 | 1.8 | 10.9 |
| `ccsd_t_total` | methane | 4 | 2.3 | 11.6 |
| `opt_mp2` | H2 | 1 | 3.7 | 12.0 |
| `opt_mp2` | H2 | 4 | 3.7 | 11.6 |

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
