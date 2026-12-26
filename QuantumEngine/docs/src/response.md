# Excited states and spectroscopy

`QuantumEngine.Response` computes excited states of a converged Hartree–Fock or Kohn–Sham result, what follows from them (natural
transition orbitals, spectra), the static polarizability and the Raman activities. The page also records the
reference program's code for excited states and the data captured from it.

## Excitation energies

[`tddft`](@ref QuantumEngine.Response.tddft)`(scf, builder, mol, bs; options)` returns the lowest states as a vector of
[`Excitation`](@ref QuantumEngine.Response.Excitation), with the options [`TDOptions`](@ref QuantumEngine.Response.TDOptions). Per spin `σ` and
trial vector `X_σ` (`n_virtual × n_occupied`), with `S_σ = C_v X_σ C_oᵀ + h.c.` and `N_σ = C_v X_σ C_oᵀ − h.c.`,

    (A + B) X = (ε_a − ε_i) X + C_vᵀ G_σ[S] C_o
    (A − B) X = (ε_a − ε_i) X − c_x C_vᵀ K[N_σ] C_o

where `G` is the response of the Fock matrix: Coulomb, exchange with the functional's fraction `c_x`, and the full second derivative
of the functional (density, gradient and kinetic-energy density). For a singlet of a closed shell `S_α = S_β`. For a triplet
`S_β = −S_α`, so the Coulomb term vanishes and the kernel is that of a spin density. All new trial vectors of an iteration go through
the integrals together, one pass for each of the two products (the second only with exact exchange), and once over the grid.

| `method` | Equation | Solver |
|---|---|---|
| `:tda` | `A X = ω X`, `A` half the sum of the two products; configuration interaction singles on Hartree–Fock | [`davidson`](@ref QuantumEngine.SCF.davidson) |
| `:rpa` | `(A − B)(A + B)(X + Y) = ω² (X + Y)` | one subspace for `X + Y` and `X − Y` |
| `:spin_flip` | `δ_ij δ_ab (ε_a^β − ε_i^α) − c_x (ij\|ab)` from a high-spin reference | `davidson` |

`solver = :dense` builds the matrices and diagonalizes them. The full linear response needs a stable reference: when `A + B` or `A − B`
has an eigenvalue that is not positive, in the subspace of the iteration or in the whole space with `:dense`, it throws and names the instability. The collinear kernel of a functional does not couple spin-flip
pairs, so a functional without exact exchange needs `spin_flip_exchange`. [`spin_square`](@ref QuantumEngine.Response.spin_square) gives `⟨S²⟩` of a
spin-flip state from the determinants that `S₊` reaches, with the overlap of the α and β orbitals.

The oscillator strength is `f = ⅔ ω |μ|²` with `μ = √2 Σ X_ia ⟨i|r|a⟩`; the rotatory strength is in the length form,
`R = (1/2c) μ · (√2 Σ X_ia ⟨i|r × ∇|a⟩)`, in atomic units ([`ROTATORY_CGS`](@ref QuantumEngine.Response.ROTATORY_CGS) converts), with the origin at zero, on
which it depends for approximate wave functions.

What the tests compare:

| Item | Against | Result |
|---|---|---|
| `tda: crawford`, `rpa: crawford` | all 40 published roots of each method for water/STO-3G, in the basis-set digits they were computed with | 5e-11 Ha |
| `tda: operator`, `tda: operator, paths and open shell` | the matrices from two-electron integrals, on every J/K path, and for the water cation | below 1e-12 and 1e-10 Ha |
| `tda: reference program` | the reference program's own matrix rebuilt on our orbitals, and for LDA our states | LDA: 4.3e-7 Ha for the matrix, 2.9e-6 Ha for our states, bound 3.1e-6; PBE0: 6.5e-4 Ha against a bound of 7e-6, a broken test, cause not established |
| `tda: degenerate`, `rpa: degenerate` | a dense diagonalization of the same matrices, methane | 4e-15 and 9e-15 Ha |
| `tda: triplet kernel` | central differences of the Fock matrix along a spin density, LDA, PBE and PBE0 | 2e-12 |
| `rpa: sums over states` | the Thomas–Reiche–Kuhn sum in the basis, and the trace of the static polarizability | 1e-10 and 1e-8, relative |
| `tda: rotatory definition` | `Im(⟨0\|μ̂\|n⟩ · ⟨n\|m̂\|0⟩)` with Hermitian matrices | 1e-9, relative |
| `spin flip: dense` | the matrix from molecular-orbital integrals, OH on every J/K path | 1e-10 Ha |
| `spin flip: h2 triplet` | the four states of H2/STO-3G in closed form, with `⟨S²⟩` | 1e-10 Ha |
| `spin flip: reference program` | ten states of O2/6-31G | 3.3e-4 eV, cause not established ([Parity with the reference program](parity.md)); marked broken |

Methane is not compared with the published roots, which differ from ours by up to 1.4e-7 Ha. The kinetic-energy integrals of carbon published with
them, which depend on the basis-set data of carbon alone, differ from ours by 2e-6 Ha, so those data are not the same; which digits differ is not known.

## Input files

[`tddft_from_input`](@ref QuantumEngine.Response.tddft_from_input) runs an input file with `run tddft`: `num_tddft_states` states by `tddft_method`, the triplets with
`tddft_triplets`, the reference program's tables, and its files of the absorption and circular-dichroism spectra or of the spin-flip states. The tables written from the captured states equal
the captured ones byte for byte (`tddft tables: reference program bytes`). It runs Hartree–Fock and the Kohn–Sham methods an input names; a double hybrid, MP2, a solvent and `compute_soc` throw `NotImplemented` before anything is computed.

## Static polarizability

[`polarizability`](@ref QuantumEngine.Response.polarizability) solves the coupled-perturbed equations of a uniform field for its three components together
([`cphf_electric`](@ref QuantumEngine.Response.cphf_electric)): `(A + B) U^i = −C_vᵀ D_i C_o`, `α_ij = −tr(P^j D_i)`. The basis does not move with the field, so no
overlap derivative enters. It agrees with central differences of the self-consistent dipole moment within their error, at most 2e-7 a₀³ for water (Hartree–Fock,
LDA, PBE0), its cation, distorted H3O+ and NH3+, and OH (`polarizability: finite field`). A double hybrid is refused: its PT2 term has a response of its own. The π hole of OH turns freely about the axis, so only the response along the axis is compared.

## Raman activities

[`polarizability_gradient`](@ref QuantumEngine.Response.polarizability_gradient) gives `∂α_ij/∂x` for every nuclear coordinate `x` of a Hartree–Fock or Kohn–Sham molecule, and
[`raman_activities`](@ref QuantumEngine.Response.raman_activities) the activity `45 α'² + 7 γ'²` (Å⁴/amu) of each normal mode. No finite difference enters. The energy in a
field is stationary in the density, so the derivative of the energy gradient by two field components needs the first- and second-order densities in the field alone:

`−∂α_ij/∂x = tr(P^ij h^x) − tr(W^ij S^x) + tr(P^i D_j^x) + tr(P^j D_i^x) + b^x(P^ij, P) + b^x(P^i, P^j) + E_xc^{x,ij}`,

with `b^x` the derivative integrals of the bilinear form of the two-electron energy and `W^ij` the second derivative of the energy-weighted density `P F P`. `E_xc^{x,ij}` is the second field derivative of the
gradient of the exchange-correlation energy, with the moving grid points and their weights; it takes the derivatives of the functional to third order. The occupied–occupied and
virtual–virtual blocks of `P^ij` follow from `P = P²`; the rest solves the equations of the polarizability with another right-hand side, which for a functional
holds the second derivative of its potential along `P^i` and `P^j`. The six pairs of field components share one pass over
the derivative quartets ([`field_gradient_contract!`](@ref QuantumEngine.Integrals.field_gradient_contract!)), whose cost is that of 2.1 (water/6-31G) to 2.4 (benzene/6-31G) passes of
one energy gradient; the same sums from separate gradients would take 22. The density-fitted paths `RIJ`, `RIK` and `RIJK` differentiate their fitted terms.

| Test item | What is compared | Largest difference (a₀²) |
|---|---|---|
| `raman: gradient of alpha` | central differences of `α` over displaced geometries, H2/6-31G | 5.9e-10 of 6.8 |
| `raman: gradient of alpha, water and an open shell` | the same for water, its cation, distorted H3O+ and NH3+, STO-3G | 1.2e-9, 2.9e-8, 2.1e-9, 2.1e-9 |
| `raman: gradient of alpha, fitted paths` | the same for water and its cation, `RIJ`, `RIK` and `RIJK` | 2.4e-9, 2.1e-8 |
| `raman: ks gradient of alpha` | the same with functionals: H2 and H2+ (PBE, TPSS), water (LDA, TPSS), its cation (PBE0), the fitted paths on H2 (PBE, PBE0) | 6.9e-10, 1.0e-10, 5.0e-9, 1.5e-8, 6.9e-10 |
| `raman: rigid motions` | translations leave `α` unchanged, rotations turn it | 1e-8 of the largest value |
| `raman: reference program` | the activities of water/STO-3G | see below |

The reference program takes nested finite differences. The same differences taken with our runs give the analytic activities to 1e-5, and the third activity of water/STO-3G agrees with the reference program to 6e-6. The first two
differ by 1.3e-3 and −2.6e-4 while their sum agrees to 1e-6: the reference program's numerical Hessian leaves the two a₁ modes turned into each other by 1.45e-3 rad. That angle, taken from the activities, also takes our
infrared intensities of these modes, 7.2363 and 44.2793 km/mol, to 7.2884 and 44.2273; the reference program prints 7.2885 and 44.2265.

With PBE/6-31G the reference program and ours agree to 4e-4 and 5e-3 in the symmetric modes of water and differ by 10 % in the antisymmetric stretch ([Parity with the reference program](parity.md)).

[`spectroscopy_from_input`](@ref QuantumEngine.Response.spectroscopy_from_input) runs an input file with `run_mode spectroscopy`: one self-consistent field, then its Hessian, polarizability, Raman
activities, ionization energies and excited states, with the reference program's tables and two CSV files (lines and curve) for each of the infrared, Raman, photoelectron, absorption
and circular-dichroism spectra. Vibrational circular dichroism and Raman optical activity are not computed, and the log says so.

## Natural transition orbitals

An [`Excitation`](@ref QuantumEngine.Response.Excitation) holds the amplitudes `X` of a state, one `n_virtual × n_occupied` matrix
per spin block. [`nto`](@ref QuantumEngine.Response.nto) decomposes each block as `X = V s Uᵀ`. Pair `k` is the hole `C_o U_k` and the
particle `C_v V_k`, of weight `λ_k = s_k²`. In the Tamm–Dancoff approximation `Σλ = 1`. The participation ratio `(Σλ)² / Σλ²`
counts the pairs that matter: 1 for a state of a single pair. For the full linear response the weights of `Y` are given apart from
those of `X`. The centroids, their distance and `∫ |ψ_h| |ψ_p| dr` are those of the pair of the largest weight; only the last one
needs a grid. The sign of a pair is fixed by its hole: the first AO coefficient of the largest magnitude is positive. Pairs of
equal weight are determined up to a rotation among them. A spin-flip state has two spin blocks, so that every state of an unrestricted
result has the same type: the first from the α occupied to the β virtual orbitals, the second empty.

## Spectra

[`uv_spectrum`](@ref QuantumEngine.Response.uv_spectrum) and [`ecd_spectrum`](@ref QuantumEngine.Response.ecd_spectrum) place a line of
area `f` or `R` at the wavelength `1239.84 / E` (nm, `E` in eV) of each state and broaden it with a Gaussian of standard deviation
15 nm (the default) or, with `broadening = :lorentzian`, a Lorentzian of that half width ([`broaden`](@ref QuantumEngine.Response.broaden)). The constant is the reference program's rounded value of `hc`, so that
the files agree. [`koopmans_pes`](@ref QuantumEngine.Response.koopmans_pes) gives the photoelectron lines `−ε_i`,
of intensity 1 for an orbital of two electrons and ½ for one of a single electron. Rotatory strengths are in atomic units.
[`write_spectrum_csv`](@ref QuantumEngine.Response.write_spectrum_csv) writes the reference program's CSV format, checked byte for byte on
the captured files of `water_tda_lda_sto3g` and `water_pbe_631g_spectroscopy`; the Raman and photoelectron curves of the latter check both
line shapes.

