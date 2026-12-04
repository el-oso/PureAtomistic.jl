# Integrals

`QuantumEngine.Integrals` computes the molecular integrals over Cartesian Gaussian shells. Its
error messages start with `integrals:`.

## The Boys function

[`boys!`](@ref QuantumEngine.Integrals.boys!)`(F, nmax, t)` writes

```math
F_m(t) = \int_0^1 u^{2m} e^{-t u^2}\, du, \qquad m = 0, \dots, n_\text{max},
```

into `F[begin + m]`, and [`boys`](@ref QuantumEngine.Integrals.boys)`(m, t)` returns one value.
The orders run up to [`BOYS_M_MAX`](@ref QuantumEngine.Integrals.BOYS_M_MAX)` = 22`. The method
switches at [`BOYS_T_LARGE`](@ref QuantumEngine.Integrals.BOYS_T_LARGE)` = 36`:

- **t < 36.** `F_nmax` is the 8-term Taylor sum `Σ_{k=0}^{7} (−δ)^k/k! · F_{nmax+k}(t₀)` about the
  nearest node `t₀ = i/16`, and the lower orders follow by the downward recurrence
  `F_m = (2t F_{m+1} + e^{−t})/(2m + 1)`. The node spacing is a power of two, so `t₀` and
  `δ = t − t₀` are exact in binary, and `|δ| ≤ 1/32` keeps the first omitted Taylor term below
  `eps/4` at every node and order. The node `t₀ = 0` holds `F_m(0) = 1/(2m + 1)`, so small `t`
  needs no branch of its own.
- **t ≥ 36.** `F_0 = ½√(π/t)`, whose relative error is `erfc(√t) ≤ erfc(6) ≈ 2e-17`, and the
  higher orders follow by the upward recurrence `F_m = ((2m − 1) F_{m−1} − e^{−t})/(2t)`, which is
  neutrally stable for `t > m`.

`boys(m, t)` equals `boys!(F, m, t)[begin + m]`. With a larger `nmax`, `boys!` reaches order `m`
by recurrence instead, so its value of `F_m` may differ in the last bits.

### The table

`src/integrals/boys_table.jl` holds `F_m(i/16)` for `i = 0:576` and `m = 0:29` (`BOYS_M_MAX + 7`,
the highest order the Taylor sum at `BOYS_M_MAX` reads), each the series
`Σ_k (−t)^k / (k! (2m + 2k + 1))` summed in 1024-bit `BigFloat` and rounded to the nearest
Float64, written as hexadecimal literals so the stored values are exact. The file is generated:

```
julia --project=QuantumEngine/gen QuantumEngine/gen/boys_table.jl
```

The generator's project holds Printf only, so nothing of it enters the package closure. A test
item (tagged `:slow`) reruns the generator and compares its output with the committed file byte
for byte, and another checks every entry against a `BigFloat` reference.

### Accuracy

Against the `BigFloat` series, each value is within `2 + s` ulp, where `s` is the number of
recurrence steps from the starting order (`nmax − m` below 36, `m` at and above): 2 ulp for the
table value and the Taylor sum, and at most 1 ulp per step. On the test grid the worst errors are
8.0 ulp below 36 (`s = 15`) and 6.7 ulp at `t = 36` (`s = 13`).

### Number types

`boys!` and `boys` take Float64 and Float32. A Float32 `t` is evaluated in Float64 and each value
is rounded to Float32 once. Any other number type throws an `ArgumentError`: the table has Float64
accuracy, and a `BigFloat` caller would otherwise get Float64 accuracy without notice.

### The oracle's algorithm (parity runs)

`MDEngine` and `OneElectronWorkspace` take the Boys function as the keyword `boys`. The test
module `OracleBoys` (`test/reference/oracle_boys.jl`) supplies `oracle_boys!`, the oracle's
algorithm with this package's `erf`: `1/(2m + 1)` for `t < 1e-10`; the leading asymptotic term for
`t > 60`; for `t < 15`, `F_0 = 0.5 * sqrt(π / t) * erf(sqrt(t))` and the upward recurrence
`F_m = ((2m − 1) F_{m−1} − e^{−t}) * (0.5 / t)`; otherwise the downward recurrence from `F = 0` at
order `max(nmax + ⌊t⌋ + 45, 50)`. The item "oracle boys: implements the algorithm" checks it
against a `BigFloat` run of the same recurrences. It reproduces the oracle's algorithm, not the
oracle's numbers: where this `erf` and the oracle's `libm::erf` round `F_0` differently, the
upward recurrence amplifies the difference by `(2m − 1)!!/(2t)^m`.

All figures below are estimates of the oracle's defect, measured with `oracle_boys!` (items
"oracle boys: its own defects" and "oracle boys: effect on integrals", which print them).

Relative error of `F_m` against the `BigFloat` series, beside the figures of spec 03 (which
assume a correctly rounded `F_0`), the relative change of `F_m` per ulp of `F_0`, and the error
of the computed `F_0` in ulp:

| t | m | `oracle_boys!` | spec 03 | per ulp of `F_0` | `F_0` error (ulp) |
|---|---|---|---|---|---|
| 1e-4 | 2 | 1.01e-8 | 1.0e-8 | 4.16e-8 | 0.23 |
| 1e-4 | 4 | 16.0 | 16 | 65.6 | 0.23 |
| 1e-3 | 4 | 1.30e-2 | 1.0e-4 | 6.56e-3 | −1.71 |
| 0.01 | 6 | 0.228 | 8.3e-3 | 0.236 | 1.45 |
| 0.1 | 8 | 3.38e-3 | 1.1e-4 | 1.63e-3 | 1.55 |
| 1 | 8 | 2.05e-11 | 2.0e-11 | 3.64e-11 | −0.33 |

At three points the computed `F_0` (this `erf` and the roundings of the `F_0` expression) is
1.4 to 1.7 ulp from the exact value, and the error of `F_m` follows the gain, not the spec's
figure. The oracle's own `F_0` may differ again, by the same gain per ulp.

Largest absolute differences from `boys!` on water/6-31G and water/6-31G* (`Fixtures.water_eri()`,
every screen off; `J`, `K` at a random symmetric density with entries in [−1, 1)):

| basis | V | ERI | J | K |
|---|---|---|---|---|
| 6-31G | 1.40e-8 | 1.14e-10 | 1.88e-10 | 6.13e-11 |
| 6-31G* | 1.40e-8 | 2.20e-5 | 9.56e-6 | 1.12e-5 |

Relative changes of `½ tr(P J)` and `½ tr(P K)` on 6-31G with `n_occ = Σ Z / 2`, each variant at
its own core-Hamiltonian guess density (default thresholds), and both at the `boys!` density:

| molecule | own density: J | own density: K | `boys!` density: J | `boys!` density: K | guess gap (Ha) |
|---|---|---|---|---|---|
| water | 1.01e-10 | 1.09e-10 | 8.6e-15 | 1.2e-15 | 3.84 |
| benzene | 1.30e-10 | 1.28e-9 | 3.4e-13 | 6.7e-13 | 1.79e-6 |

With its own density, almost all of the change comes from `V` moving the guess density; the
`J`/`K` integrals at a fixed density change by less than 1e-12 relative. On benzene,
`n_occ = 21` falls on a nearly degenerate pair (gap 1.79e-6 Ha), so that figure belongs to this
`n_occ` only.

## erf and erfc

The submodule `Integrals.Special` holds [`erf`](@ref QuantumEngine.Integrals.Special.erf) and
[`erfc`](@ref QuantumEngine.Integrals.Special.erfc) for Float64 and Float32. They are `public`
but not exported from `Integrals` or `QuantumEngine`, since the names clash with SpecialFunctions
in user code; call them as `Integrals.Special.erf`.

They use Cody's rational Chebyshev approximations (W. J. Cody, Math. Comp. 23, 631 (1969)), with
the coefficients of the netlib SPECFUN routine CALERF, over `|x| < 0.5`, `0.5 ≤ |x| < 4` and
`|x| ≥ 4`. Evaluated in Float64 as CALERF does, they measure up to 2.8 ulp for erf and 5.1 ulp
for erfc (on the test grid and 36,000 random points). To stay within 1 ulp, every step is
evaluated in double-double arithmetic:

- the coefficients of the first two intervals are stored as double-double pairs (the decimal
  coefficient rounded to Float64, plus the remainder); with the leading parts alone, erf measures
  up to 1.4 ulp;
- `exp(−x²)` takes the exact double-double `x² = hi + lo` (an `fma` gives `lo`), reduced by
  `k ln 2` with a two-part `ln 2` and summed as `1 + r + r²/2` in double-double plus a Float64
  Taylor tail; its measured relative error is at most 5e-18;
- `erf = 1 − erfc` and `erfc(−x) = 2 − erfc(x)` are formed from the double-double `erfc`.

Against a 4,096-bit `BigFloat` Maclaurin series on 2,001 points over [−6, 6] (and 500 more over
[6, 26.5] for erfc), the worst errors are 0.501 ulp for erf and 0.518 ulp for erfc in Float64, and
0.5 ulp in Float32, which is evaluated in Float64 and rounded once. `erf(x)` is `±1` for
`|x| ≥ 6`; `erfc(x)` is 0 for `x ≥ 27.3`, where it is below half the smallest subnormal, and 2 for
`x ≤ −27.3`.

## Density fitting

[`RIContext`](@ref QuantumEngine.Integrals.RIContext) fits the products of orbital functions with
an auxiliary basis set. The metric `V = (A|B)` comes from
[`two_center`](@ref QuantumEngine.Integrals.two_center) and the integrals `(μν|A)` from
[`three_center!`](@ref QuantumEngine.Integrals.three_center!), both by McMurchie–Davidson with
the auxiliary function as a lone shell times the unit s function.

Two eigenvalue cutoffs of the metric apply. They are the oracle's values:

| constant | value | used for |
|---|---|---|
| `RI_J_METRIC_CUTOFF` | `1e-10` | the pseudo-inverse metric `V⁺` of [`ri_coulomb!`](@ref QuantumEngine.Integrals.ri_coulomb!): `1/λ` on the eigenvalues above it |
| `RI_INVSQRT_CUTOFF` | `1e-12` | every `V^{-1/2}` and `V^{-1}`, as in [`ri_exchange!`](@ref QuantumEngine.Integrals.ri_exchange!): `λ^{-1/2}` on the eigenvalues above it |

A context keeps the packed tensor `(μν|A)` in core when its `npairs · naux · sizeof(T)` bytes
are at most `memory_limit_bytes` (default 512,000,000). Otherwise it is direct and recomputes the
three-center integrals on every call. The oracle always recomputes them. The two modes give the
same J and K up to summation order. On benzene/6-31G with def2-universal-jkfit (66 functions,
654 auxiliary functions), the in-core tensor is 11,567,952 bytes. The largest buffer of the exchange
scratch, `nao · naux · max_occupied` values, is 22,790,592 bytes at the default
`max_occupied = nao`.

### Metric spectra

Water/6-31G (the geometry of `examples/h2o_631g_sp.inp`), measured on Linux x86_64 with Julia 1.13.
"Float32, own" is the metric built and diagonalized in Float32. A Float32 context does not use
it: it builds and diagonalizes the metric in Float64, so its spectrum is the Float64 one.

| auxiliary set | metric | naux | smallest λ | largest λ | cond_kept (1e-10 and 1e-12) | λ in (1e-12, 1e-10] |
|---|---|---|---|---|---|---|
| def2-universal-jkfit | Float64 | 133 | 1.4637e-9 | 677.38 | 4.628e11 | 0 |
| def2-universal-jkfit | Float32, own | 133 | −1.6761e-6 | 677.38 | 2.501e9 | 0 |
| def2-SVP-JKFIT (placeholder) | Float64 | 44 | 1.4819e-4 | 159.56 | 1.077e6 | 0 |
| def2-SVP-JKFIT (placeholder) | Float32, own | 44 | 1.4750e-4 | 159.56 | 1.082e6 | 0 |

`cond_kept` is the ratio of the largest eigenvalue to the smallest kept one. A Float32 context
throws an `ArgumentError` when `eps(Float32) · cond_kept ≥ 1` under either cutoff, since the fit
then has no error bound in Float32. Water with def2-universal-jkfit gives `5.5e4` and throws. The
placeholder set gives `0.128` and is accepted. The smallest case tested in Float32 is the H atom
with 6-31G and the placeholder set: 7 auxiliary functions and `cond_kept = 1.35e3`, so the bound
factor `8 eps(Float32) · naux · cond_kept` is `8.98e-3`. H2, He, LiH and water give `2.4e-2`
or more.

### Fitting error

On water/6-31G with def2-universal-jkfit at the core-Hamiltonian guess density, the Coulomb
energy `E_J = ½ tr(P J)` is 67.993919332961 exact and 67.993911275017 fitted. The difference is
`E_J − E_J^RI = 8.0579e-6`. It is positive, as the fit's error must be. The placeholder set gives
`1.8922e-3`.

## Disposition of the oracle's integral code

One row per file under the oracle's `src/integrals/` and `src/integrals/eri/` at commit
`be9ed6b`, with paths relative to `src/integrals/`. "Call sites" lists the oracle's `src/` files
outside the row's own file that call it; "reachable from the CLI" says whether an input file can
run it. Task numbers refer to the step-03 plan,
`docs/superpowers/plans/2026-11-25-qe-03-integrals.md` in this repository. Any lattice in the
input goes to `runners/periodic.rs` (`src/runners/mod.rs:368-369`), which calls only the
plane-wave code (`pw::`), so the Gaussian-basis lattice code is unreachable.

| file | call sites | reachable from the CLI | action |
|---|---|---|---|
| `angular_momentum.rs` | `spectroscopy/nmr.rs`, `vcd.rs`, `roa.rs`; `scf/tddft.rs` | yes (spectroscopy and TDDFT run modes) | ported in Task 6 (`angular_momentum`) |
| `boys.rs` | every Coulomb-type integral file of `src/integrals/` | yes | ported in Task 1 (`boys!`, `boys`, with this package's table algorithm); the oracle's algorithm is the test variant `oracle_boys!` of Task 16; its `libm::erf` is replaced by `Integrals.Special.erf` (Task 2) |
| `dipole.rs` | `scf/scf_cycle.rs` (field term), `scf/tddft.rs`, `scf/dlpno.rs`, `spectroscopy/` (`dipole.rs`, `nto.rs`, `roa.rs`) | yes | ported in Task 6 (`dipole`); `dipole_shell_shell` has no call sites outside its file |
| `ecp.rs` | `scf/utils.rs:103` (`ecp_shell_shell`) | yes, with `use_ecp` | not ported in step 03: `core_hamiltonian` is `T + V` without ECP terms (A10); spec 04 has step 04's input conversion throw `NotImplemented("14-embedding §ECP", …)` for `use_ecp`; ECP integrals belong to step 14 |
| `eri/eri.rs` | `gradients/two_electron.rs`, `gradients/mp2.rs` | yes (gradient run modes) | ported in Task 14 (`eri_gradient_contract!`, by shift relations) |
| `eri/eri_2c2e.rs` | `scf/ri_j.rs` | yes, with `use_ri_j` | ported in Task 12a (`two_center`) |
| `eri/eri_2c_grad.rs` | `gradients/ri.rs` | yes (RI gradients) | ported in Task 14 (`ri_two_center_gradient!`) |
| `eri/eri_3c2e.rs` | `scf/ri_j.rs` | yes, with `use_ri_j` | ported in Task 12a (`three_center!`) |
| `eri/eri_3c_grad.rs` | `gradients/ri.rs` | yes (RI gradients) | ported in Task 14 (`ri_three_center_gradient!`) |
| `eri/eri_contracted.rs` | `scf/jk.rs`, `jk_symmetric.rs`, `jk_uhf.rs`; `integrals/mo_transform.rs`, `schwarz.rs` | yes | ported in Task 7 (`eri_shell_quartet!`), consumed by the J/K builders of Tasks 8, 9 and 11; the contraction-weight skip is not ported (D4); `eri_ao_ao` has no call sites and is not ported |
| `eri/eri_general_md.rs` | `eri/eri_contracted.rs`, `eri/eri_3c2e.rs` | yes | ported in Task 7 (McMurchie–Davidson for every class, with the exponent and prefactor cuts; no per-E-term skip, D4) |
| `eri/eri_hrr.rs` | none | no | not ported: no call sites |
| `eri/eri_shell.rs` | none (its `eri_shell_shell_shell_shell` is shadowed by the one in `eri_contracted.rs`, which every caller imports) | no | not ported: no call sites |
| `eri/eri_ssss.rs` | `eri/eri_contracted.rs` | yes | covered by Task 7: (ss\|ss) goes through the McMurchie–Davidson kernel, not a separate form (D4) |
| `eri/eri_vrr.rs` | `eri/eri_contracted.rs` (`eri_psss`) | yes | covered by Task 7: (ps\|ss) goes through the McMurchie–Davidson kernel, not a separate form (D4) |
| `eri/mod.rs` | module declarations only | — | nothing to port: `src/integrals/Integrals.jl` holds the module |
| `esp.rs` | `scf/population.rs` (`compute_esp_at_point`, DDAPC charges); `build_esp_matrix` only from the unit test `src/tests/density_fitting_tests.rs` | yes (population analysis) | ported in Task 6 (`esp_matrix`) |
| `ewald.rs` | `scf/utils.rs:280`, only when a lattice is set | no: any lattice goes to the plane-wave code | not ported (unreachable); `erfc` is kept for the plane-wave Ewald sum of step 15 |
| `kinetic.rs` | `scf/utils.rs` (`kinetic_shell_shell`); `gradients/kinetic.rs` (first- and second-derivative blocks) | yes; the lattice-image sum (`kinetic.rs:32-34`) no | `kinetic_shell_shell` ported in Task 5 (`kinetic`) without the lattice-image sum (unreachable); first derivatives in Task 14 (`kinetic_gradient!`); second derivatives in Task 15 (`kinetic_hessian!`); `d_kinetic_geom_da` and `d2_kinetic_geom_da2` have no call sites and are not ported |
| `magnetic.rs` | none | no | not ported: the file holds only comments |
| `mo_transform.rs` | `scf/tddft.rs`, `hessian/cphf.rs`, `gradients/mp2.rs` | yes (TDDFT, Hessian, MP2 gradient) | `transform_eri_mo` and `transform_eri_mo_ijab` ported in Task 13 (`mo_eri_ovov`, `mo_eri_oovv`); `transform_eri_mo_spin_flip` and `transform_dipole_mo` (callers in `scf/tddft.rs`, step 10) and `eval_mo_eri_single` (caller in `gradients/mp2.rs`, step 09) have no step-03 entry point |
| `mod.rs` | module declarations only | — | nothing to port: `src/integrals/Integrals.jl` holds the module |
| `nuclear.rs` | none (its `nuclear_attraction_shell_shell` is shadowed by the one in `nuclear_attraction.rs`, which every caller imports) | no | not ported: no call sites |
| `nuclear_attraction.rs` | `scf/utils.rs` (nuclei and point charges); `gradients/nuclear_attraction.rs`; `solvation/pcm.rs` | yes | the attraction and point-charge matrices ported in Task 5 (`nuclear_attraction`); the derivatives in Task 14 (`nuclear_attraction_gradient!`) |
| `overlap_contracted.rs` | `scf/utils.rs`, `scf/admm.rs`, `optimization/optimizer.rs`, `spectroscopy/nto.rs`; the gradient in `gradients/pulay.rs`, `hessian/overlap.rs` | yes; the lattice-image sum (`overlap_contracted.rs:21-22`) no | `overlap_shell_shell` ported in Task 5 (`overlap`) without the lattice-image sum (unreachable); `overlap_shell_shell_gradient` in Task 14 (`overlap_gradient!`) |
| `overlap_general.rs` | `integrals/overlap_contracted.rs`, `dipole.rs`, `angular_momentum.rs`; `spectroscopy/nmr.rs`, `vcd.rs`, `roa.rs`; `hessian/overlap.rs` | yes | the primitive overlap is the Hermite expansion of Task 3, used by Tasks 5 and 6; first derivatives in Task 14; `d2overlap_primitive_da2` in Task 15 (`overlap_hessian!`); `d2overlap_primitive_dadb` and `d2overlap_primitive_db2` have no call sites and are not ported |
| `schwarz.rs` | `scf/jk_symmetric.rs`, `jk_uhf.rs`, `uhf.rs`, `scf_cycle.rs`; `gradients/two_electron.rs`, `mp2.rs` | yes | ported in Task 7 (`schwarz_bounds`) |
| `zora.rs` | `scf/scf_cycle.rs`; `runners/single_point.rs`, `properties.rs`, `spectroscopy.rs`, `vibrations.rs`, each under `zora` | yes, with `zora` | no step-03 entry point; the run-mode driver of step 04 is to throw `NotImplemented` for `zora` (D21 of the step-01 plan) |
| `zora_so.rs` | `spectroscopy/soc.rs` (under `compute_soc`) | yes, with `compute_soc` | no step-03 entry point; the run-mode driver of step 04 is to throw `NotImplemented` for `compute_soc` (D21 of the step-01 plan); spec 10 lists SOC as not ported |

The oracle's RI entry points outside `src/integrals/` that no run reaches:

| function | call sites | reachable from the CLI | action |
|---|---|---|---|
| `build_k_ri` (`src/scf/ri_k.rs:11-75`) | none | no | not ported as a separate entry point: `RIContext` with `ri_exchange!` covers it |
| `build_j_ri` (`src/scf/ri_j.rs:214-222`) | `scf_cycle.rs:679-685`, a branch that cannot run because `ri_context` is `Some` whenever `aux_shells` is (`scf_cycle.rs:360-371`); one integration test, `tests/posthf_pw/test_gpu_acceleration.rs:67` | no | not ported as a separate entry point: `RIContext` with `ri_coulomb!` covers it |
