# Solvation

The conductor-like polarizable-continuum model (C-PCM) and SMD are not written yet. This page records
the oracle's solvation code and the data captured from it.

## The oracle's solvation code

What the oracle at commit 8871d5f1 does, and how QuantumEngine treats each part: "same", "differs", or
"defect" (a row under "Known oracle defects" in [Parity with the oracle](parity.md)). Line numbers are of
that commit.

| Oracle code | What it does | QuantumEngine |
|---|---|---|
| `solvation/mod.rs:33-42` | Defaults: ε 78.39, van der Waals spheres times 1.2, 110 points per sphere | Same |
| `solvation/grid.rs:22-30` | Lebedev orders 6, 14, 26, 50, 110, 302; any other number means 110 | Same orders; another number is an error |
| `solvation/grid.rs:33-39` | Radii: Bondi times the scale, `(Bondi + 1.4 Å)` times the scale (`sas`), or the SMD radii (`smd`) | Same |
| `solvation/grid.rs:88-114` | Radii of H to Ca; 1.50 Å for every heavier element, Zn and Cu included | Differs: Bondi's 1.39 and 1.40 Å for Zn and Cu, and an error for an element without a radius |
| `solvation/grid.rs:55-70` | A point is dropped when it lies inside another sphere by more than 1e-8 bohr² in the squared distance | Same for the hard cavity; a smooth cavity is an option |
| `solvation/grid.rs:75` | Area `w r²` | Same |
| `solvation/pcm.rs:347-376` | `A_ii = 1.07 √(4π/a_i)`, `A_ij = 1/r_ij`; `B = −(1 − 1/ε) A⁻¹` by inversion, with a panic for a singular `A` | Same matrix, factorized instead of inverted; a singular `A` is an error |
| `solvation/pcm.rs:62-95` | The integrals of every point as a full matrix per point, one thread, no use of the symmetry | Differs: packed matrices, or blocks when they do not fit the memory limit |
| `solvation/pcm.rs:43-60`, `:97-122` | Charges `q = B V` of the potential of nuclei and electrons at the points; energy ½ q·V | Same |
| `solvation/pcm.rs:183-193` | Fock contribution `Σ_i q_i ⟨μ|−1/|r − s_i||ν⟩` | Same |
| `solvation/pcm.rs:202-341` | Gradient at fixed charges, points moving with their atoms; no term for points that appear or vanish | Same for the hard cavity |
| `scf/scf_cycle.rs:459-482`, `scf/uhf.rs:183-210` | One update of the charges per iteration from the total density; the same matrix is added to both spins | Same |
| `vibrations/hessian.rs:63-94` | Frequencies in solvent: central differences of solvated gradients | Differs: analytic second derivatives |
| `solvation/smd.rs:84-278` | 19 solvents. The surface tension is stored as `x · 14.3932` with x in mN/m, as cal mol⁻¹ Å⁻² | Defect: 1 mN/m is 1.43932 cal mol⁻¹ Å⁻² (10⁻²³ J Å⁻² · 6.02214·10²³ mol⁻¹ / 4.184 J cal⁻¹), so every stored value is ten times too large (water 1036.17 against 103.62) |
| `solvation/smd.rs:358-388` | SMD radii per element, without the dependence of O on the solvent's acidity | Differs: the published radii |
| `solvation/smd.rs:403-463` | Surface areas on the SMD radii plus 0.4 Å, with the hard cut | Same as the parity option |
| `solvation/smd.rs:473-548` | Surface tension per element from a linear table without a source and without the pair terms of the published model; the stored solvent tension divided by 100 | Defect |
| `solvation/smd.rs:600-628` | Gradient of the surface term by central differences (1e-4 bohr) of hard-cut areas | Defect: the areas are constant between jumps, so the differences see only points that cross a surface |
| `scf/scf_cycle.rs:622-627`, `scf/uhf.rs:328-333` | The SMD surface term is added to the total energy after the SCF; the `SCF converged` line does not hold it | The captured converged energy is compared, the total is a defect |
| `runners/context.rs:29-50` | Report: `Solv Energy:` for C-PCM, the SMD table for SMD | Same layout |

## Captured solvation runs

Water at `bench/oracle_cases/water.xyz` in 6-31G, ε = 78.39, 110 points per sphere unless stated (`[case.<name>]` in
`test/oracle/references.toml`). `Solvation` is ½ q·V.

| Case | Total energy (Ha) | Solvation (Ha) |
|---|---|---|
| `water_rhf_631g_pcm_1e10` | −75.997445075059 | −0.014617390969 |
| `water_rhf_631g_pcm302_1e10` (302 points, radii times 1.1) | −76.001236134978 | −0.019059908309 |
| `oh_uhf_631g_pcm_1e10` | −75.371619965816 | −0.009317036919 |
| `water_pbe_631g_pcm_1e10` | −76.309816563178 | −0.012869111769 |
| `water_rhf_631g_smd_1e10` (without its surface term, 9.577e-5) | −76.006347346936 | −0.02523889 |

`water_rhf_sto3g_pcm_freq` gives 2167.1555, 4136.7131 and 4374.5265 cm⁻¹, against 2175.9902, 4141.0987 and 4391.0278 in the gas
phase. `[gradient.water_rhf_631g_pcm]` and `[gradient.oh_uhf_631g_pcm]` hold the solvent's part as `solvation_gradient`
(`solvation` names the model).
