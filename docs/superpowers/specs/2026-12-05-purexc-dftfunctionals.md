# PureXC as a DftFunctionals.jl functional (roadmap step B15)

Room-1 specification. It states what PureXC must provide so that DFTK.jl and other codes written
against DftFunctionals.jl can evaluate PureXC's functionals, and how that is checked. It adds no
functional: every equation of a functional stays in its own file under `PureXC/specs/`.

Sources used: the papers of section 2 (bibliographic data checked through Crossref and arXiv),
the public source of DftFunctionals.jl 0.3.3 and DFTK.jl 0.8.2 (both MIT; neither is Libxc),
PureXC's own documentation and code, and measurements made for this spec (section 3). Not used:
Libxc's C or Maple source, any file of the Libxc or Libxc_jll package directories, rustxc, and
the Rust oracle program (step B15 serves no method of the oracle program, so its source was not
read). Libxc identifiers and numbers are those of its public header `xc_funcs.h`, as the
existing specs record them.

## 1. Scope

- A wrapper that presents any PureXC functional (`AbstractLDA`, `AbstractGGA`, an `XC` sum, and
  the meta-GGA family once PureXC has it) as a `DftFunctionals.Functional{Family,Kind}`.
- The three evaluation functions of the interface, `energy_density`, `potential_terms` and
  `kernel_terms`, spin-restricted and spin-polarized, for `Float64` and `Float32` arrays, and
  for arrays of `ForwardDiff.Dual` numbers of any nesting depth (DFTK's response and stress
  code calls the interface with duals).
- A package extension: DftFunctionals.jl is a weak dependency of PureXC. Its closure holds a
  binary (section 3.1), so it cannot be a dependency.
- A check with DFTK.jl: one LDA and one GGA self-consistent run, and a spin-polarized
  fixed-density comparison of energy, potential and kernel (section 10).

Out of scope: exact exchange and PT2 inside DFTK (DFTK's hybrid support reads Libxc's own
record, section 9.3); device arrays (section 9.4); functional parameters as differentiable
`ComponentArray`s (section 9.5); any change to DftFunctionals.jl or DFTK.jl.

## 2. References

Bibliographic data of every entry was fetched (Crossref, arXiv) on 2026-12-05. "Read" says
whether the text was read for this spec.

- [KS] W. Kohn, L. J. Sham, Phys. Rev. 140, A1133 (1965), doi:10.1103/PhysRev.140.A1133.
  Not read here; cited for the definition of the exchange-correlation potential as the
  functional derivative of E_xc.
- [vBH] U. von Barth, L. Hedin, J. Phys. C: Solid State Phys. 5, 1629 (1972),
  doi:10.1088/0022-3719/5/13/012. Not read here; cited for the spin-polarized form
  (one potential per spin channel).
- [PGJ] J. A. Pople, P. M. W. Gill, B. G. Johnson, Chem. Phys. Lett. 199, 557 (1992),
  doi:10.1016/0009-2614(92)85009-Y. Not read here (no open copy found); cited as the origin
  of the gradient invariants σ_αα, σ_αβ, σ_ββ as independent variables. Equations (E3)–(E5)
  below are derived in this spec from (E1) by the calculus of variations and do not rest on
  the paper's text.
- [WB] J. A. White, D. M. Bird, Phys. Rev. B 50, 4954 (1994), doi:10.1103/PhysRevB.50.4954.
  Not read here; cited for the evaluation of the gradient term of the potential on a
  plane-wave grid, which is DFTK's task, not PureXC's.
- [OP] G. L. Oliver, J. P. Perdew, Phys. Rev. A 20, 397 (1979), doi:10.1103/PhysRevA.20.397.
  Not read here; the exact spin scaling of exchange, used by the exchange specs.
- [DFTK] M. F. Herbst, A. Levitt, E. Cancès, JuliaCon Proc. 3, 69 (2021),
  doi:10.21105/jcon.00069. Not read here; DFTK's source at version 0.8.2 was read instead.
- [FD] J. Revels, M. Lubin, T. Papamarkou, "Forward-Mode Automatic Differentiation in Julia",
  arXiv:1607.07892 (2016). Not read here; the dual-number rule (E8) is the first-order Taylor
  expansion and is derived below.
- [Libxc] S. Lehtola, C. Steigemann, M. J. T. Oliveira, M. A. L. Marques, SoftwareX 7, 1
  (2018), doi:10.1016/j.softx.2017.11.002. Not read here; the paper of the library whose
  output layout PureXC follows.
- The functionals of the DFTK check and their papers are specified in `PureXC/specs/`:
  `lda/lda_x.md` ([D] Dirac 1930, doi:10.1017/S0305004100016108; [B] Bloch 1929,
  doi:10.1007/BF01340281), `lda/lda_c_pw.md` and `lda/lda_c_pw_mod.md` (Perdew, Wang, Phys.
  Rev. B 45, 13244 (1992), doi:10.1103/PhysRevB.45.13244; erratum doi:10.1103/PhysRevB.98.079904),
  `gga/gga_x_pbe.md` and `gga/gga_c_pbe.md` (Perdew, Burke, Ernzerhof, Phys. Rev. Lett. 77,
  3865 (1996), doi:10.1103/PhysRevLett.77.3865; erratum doi:10.1103/PhysRevLett.78.1396).
  Those files bind for every equation and parameter of a functional; this spec repeats none.

## 3. Measured for this spec (Julia 1.13.4, Apple silicon, 2026-12-05)

### 3.1 Dependency closures

Fresh environments, resolved without precompiling; "non-standard `_jll`" excludes the binaries
of Julia's standard libraries.

| environment | packages | `_jll` packages |
|---|---|---|
| PureXC alone (`Pkg.develop`) | 16 | none |
| DftFunctionals 0.3.3 | 43 | `OpenSpecFun_jll` (through ForwardDiff → SpecialFunctions), and the standard-library binaries `OpenBLAS_jll`, `libblastrampoline_jll`, `CompilerSupportLibraries_jll`, `OpenLibm_jll` |
| ForwardDiff 1.5.0 | 27 | the same five |
| PureXC + DFTK 0.8.2 + DftFunctionals + PseudoPotentialData | 165 | 37, among them `Libxc_jll`, `Libxc_GPU_jll`, `FFTW_jll`, `MKL_jll`, `spglib_jll`, MPI and CUDA binaries |

Consequences. DftFunctionals cannot enter PureXC's `[deps]`: PureXC's closure would gain
`OpenSpecFun_jll` and, with LinearAlgebra, the standard-library binaries it does not hold
today. As a weak dependency it leaves the closure of `[deps]` unchanged. DFTK depends on
Libxc.jl directly, so a DFTK environment always contains Libxc; it must be a separate test
environment, as `PureXC/test/libxc/` is.

DftFunctionals 0.3.3 depends on ComponentArrays 0.15, DiffResults 1, ForwardDiff 1 and
GPUArraysCore 0.1–0.2, and supports Julia 1.10 and later. DFTK 0.8.2 requires
DftFunctionals 0.3.3, ForwardDiff 1, Libxc 0.3.27. PureXC and DFTK resolve together on Julia
1.13.

### 3.2 Dual numbers do not pass through PureXC's point layer

At the commit this spec was written against, `xc_derivatives(lda_x(), Val(1), d)` and
`xc_derivatives(pbe_x(), Val(1), d, d)` with `ForwardDiff.Dual` inputs throw a `MethodError`
(`_density_seed`), polarized `pbe_c` throws an ambiguity error between
`+(::Taylor, ::Real)` and ForwardDiff's method, and `xc_outputs(pbe(), Val(1), ρ, σ)` on dual
matrices throws `ArgumentError("xc: the result type Union{} … is not concrete")`. The design
document's sentence "ForwardDiff duals still pass through the generic point functions" does
not hold. A `BigFloat` point evaluation works. The dual path of this spec therefore does not
push duals through PureXC; it uses (E8).

### 3.3 What DFTK 0.8.2 calls

Read from DFTK's source:

- A `Functional` object in the `functionals` list of `model_DFT` or `Xc` is used as it is; a
  `Symbol` becomes DFTK's own wrapper of Libxc.
- DFTK calls `potential_terms(f, ρ, σ, τ, Δρ)` and `energy_density(f, ρ, σ, τ, Δρ)` with
  matrices whose first dimension is the spin axis and whose second runs over the grid points,
  and `nothing` for an input the family does not use. DftFunctionals' own methods drop the
  unused trailing arguments before the functional's method is called.
- It requires the keys `e` and `Vρ` in the result of `potential_terms`, and reads `Vσ`, `Vτ`
  and `Vl` when present. Results of several functionals are added key by key with broadcast.
- It never calls `kernel_terms`. The kernel (response, stresses, phonons) is obtained by
  calling `potential_terms` and `energy_density` with arrays of `ForwardDiff.Dual`.
- It calls `parameters(f)` once per functional and, only if the result is not empty,
  `change_parameters(f, p; keep_identifier = true)`.
- It calls `family`, `needs_τ`, `needs_Δρ`, `has_energy` and `identifier` (for display).
- Hybrid parameters are read through a DFTK-internal function that returns `nothing` for
  every functional that is not DFTK's Libxc wrapper.
- DFTK's source states that small negative densities can always occur. In the three runs of
  section 10 no density value was negative (minimum 1.15e-3).

### 3.4 Reference rows recomputed from the papers' formulas

The restricted rows at n = 0.5, σ = 0.9 that the plan uses as test targets were recomputed in
256-bit `BigFloat` from the published forms alone, without PureXC (central differences, step
1e-25): Dirac exchange e = −(3/4)(3/π)^{1/3} n^{4/3}; the G(r_s) of Perdew and Wang (1992), Eq. (10), with
its Table I parameters (A = 0.031091 for `lda_c_pw`); PBE exchange F_x = 1 + κ − κ/(1 + μs²/κ)
and PBE correlation H of Perdew, Burke and Ernzerhof (1996), Eqs. (7)–(8), with κ = 0.804, γ = (1 − ln 2)/π², and β, μ and
the PW92 A of `gga/gga_x_pbe.md`, `gga/gga_c_pbe.md` and `lda/lda_c_pw_mod.md`
(β = 0.06672455060314922, μ = βπ²/3, A = 0.0310907). Every e, ∂e/∂n and ∂e/∂σ of `lda_x`,
`lda_c_pw`, `pbe_x` and `pbe_c` agrees with the plan's row once rounded to `Float64`. With the
rounded β = 0.066725 printed in the PBE paper (and, for `pbe_c`, PW92's A = 0.031091), `pbe_x` e
differs by 2.0e-7 and `pbe_c` e by 2.7e-6 relative; the functional specs record why the full
values bind.

The polarized rows at ρ = (0.3, 0.2), σ = (0.2, 0.1, 0.3) were recomputed the same way: `lda_x`
by the exact spin scaling [OP]; `lda_c_pw` by PW92's spin interpolation, Eq. (8), with the
printed f''(0) = 1.709921 that `lda/lda_c_pw.md` binds; `pbe_x` by spin scaling; `pbe_c` with
φ, t and k_s of the PBE paper over the PW92 parameters of `lda/lda_c_pw_mod.md`. The e, Vρ and
the αβ entry of Vρρ of both LDAs, e of `pbe_x` and `pbe_c`, Vρ_α and Vσ_αβ of `pbe_c`, and the
directional derivative of e along δx = (1, −0.5, 0.25, 0.125, −0.75) for `pbe_x` and `pbe_c`
(the plan's dual partials) all agree with the plan's values once rounded to `Float64`. With the
exact f''(0) instead, `lda_c_pw`'s polarized e differs by 5.2e-10 relative. The texts of these two papers are behind publisher
logins and were not reopened for this check; the formulas and printed constants are those the
functional specs cite.

## 4. The interface (DftFunctionals 0.3.3)

`Functional{Family,Kind}` is an abstract type. `Family` is `:lda`, `:gga`, `:mgga` or
`:mggal` (a meta-GGA that needs the Laplacian); `Kind` is `:x`, `:c`, `:k` or `:xc`.

| function | meaning | PureXC's answer |
|---|---|---|
| `family(f)`, `kind(f)` | the type parameters | from PureXC's `family` and `kind`: `:exchange → :x`, `:correlation → :c`, `:exchange_correlation → :xc`; a meta-GGA with `uses_laplacian` is `:mggal` |
| `identifier(f)` | a `Symbol`, Libxc's name where one exists | section 8 |
| `needs_σ`, `needs_τ`, `needs_Δρ` | derived from the family by DftFunctionals | not redefined |
| `has_energy(f)` | whether order 0 exists | `true` (DftFunctionals' default) |
| `parameters(f)` | adjustable parameters | empty (DftFunctionals' default), section 9.5 |
| `change_parameters(f, p; keep_identifier)` | a functional with new parameters | returns `f` for an empty `p`, throws otherwise, section 9.5 |
| `energy_density(f, ρ[, σ, τ, Δρ])` | e at every point | section 5 |
| `potential_terms(f, ρ[, σ, τ, Δρ])` | e and first derivatives | section 5 |
| `kernel_terms(f, ρ[, σ, τ, Δρ])` | e, first and second derivatives | section 5 |
| `spinindex_σ(s, t)` | (1,1) → 1, (2,2) → 3, otherwise 2 | DftFunctionals' own |

`DftFunctionals` exports `family`, `kind` and `energy_density`; so does PureXC, with different
functions. A program that loads both with `using` must qualify these three names. This is a
fact of the two packages and is documented, not worked around.

### Array shapes

n_p is the number of points, s_ρ the number of spin components (1 or 2) and s_σ = 1
(restricted) or 3 (polarized).

| array | shape | content |
|---|---|---|
| input `ρ` | (s_ρ, n_p) | restricted: n; polarized: ρ_α, ρ_β |
| input `σ` | (s_σ, n_p) | restricted: σ = ∇n·∇n; polarized: σ_αα, σ_αβ, σ_ββ |
| input `τ`, `Δρ` | (s_ρ, n_p) | per spin channel |
| `e` | (n_p,) | energy per volume |
| `Vρ` | (s_ρ, n_p) | ∂e/∂ρ_s |
| `Vσ` | (s_σ, n_p) | ∂e/∂σ_t |
| `Vτ`, `Vl` | (s_ρ, n_p) | ∂e/∂τ_s, ∂e/∂(Δρ_s) |
| `Vρρ` | (s_ρ, s_ρ, n_p) | ∂²e/∂ρ_s∂ρ_s′, the full symmetric square |
| `Vρσ` | (s_ρ, s_σ, n_p) | ∂²e/∂ρ_s∂σ_t |
| `Vσσ` | (s_σ, s_σ, n_p) | ∂²e/∂σ_t∂σ_t′, the full symmetric square |

`e` is a vector in DftFunctionals' own methods. DFTK's Libxc wrapper returns a 1 × n_p matrix
instead (open question Q5).

The positional order of the meta-GGA inputs is (ρ, σ, τ, Δρ). PureXC's and Libxc's order is
(ρ, σ, Laplacian, τ). The wrapper reorders; nothing else differs.

## 5. Mathematics

Hartree atomic units. e is the energy per volume, E_xc = ∫ e d³r.

(E1) Variables. A functional is a function of the spin densities and of the three gradient
invariants, each an independent variable:

    e = e(ρ_α, ρ_β, σ_αα, σ_αβ, σ_ββ),   σ_st = ∇ρ_s·∇ρ_t,   σ_αβ = σ_βα

σ_αβ is one variable, not two: `Vσ[2, :]` is ∂e/∂σ_αβ with σ_βα not varied separately. This
is the convention of [PGJ], of Libxc's `vsigma`, of PureXC's `vsigma` and of DftFunctionals
(its documentation of `spinindex_σ`).

(E2) Restricted form. For ρ_α = ρ_β = n/2 with equal gradients, σ_αα = σ_αβ = σ_ββ = σ/4, and

    e_r(n, σ) = e(n/2, n/2, σ/4, σ/4, σ/4)

The restricted outputs are derivatives of e_r with respect to n and σ. PureXC's restricted
outputs are these already; the wrapper applies no factor.

(E3) Potential, restricted (derived from (E1)–(E2); information for the reader, evaluated by
the calling program):

    v_xc = δE_xc/δn = ∂e_r/∂n − 2 ∇·( ∂e_r/∂σ ∇n )

(E4) Potential, polarized:

    v_s = δE_xc/δρ_s = ∂e/∂ρ_s − ∇·( 2 ∂e/∂σ_ss ∇ρ_s + ∂e/∂σ_αβ ∇ρ_s′ ),   s′ ≠ s

Derivation: under ρ_α → ρ_α + η, δσ_αα = 2∇ρ_α·∇η and δσ_αβ = ∇ρ_β·∇η; one integration by
parts gives (E4). DFTK 0.8.2 forms exactly this, `−2 ∇·(Σ_t c_st Vσ[st] ∇ρ_t)` with c = 1 for
s = t and ½ otherwise, so PureXC's `vsigma` is passed on unchanged, including the αβ
component. A meta-GGA adds `Vτ` (the calling program applies −½∇·(Vτ∇) to the orbitals) and
`Vl` (it adds ΔVl); τ_s = ½Σ_i |∇ψ_is|², the convention of PureXC and of the array DFTK passes.

(E5) Kernel layout. PureXC stores each symmetric second derivative once, in Libxc's order;
the interface stores the full square. With the spin index s ∈ {1, 2} and the σ index
t ∈ {1, 2, 3} = (αα, αβ, ββ):

    Vρρ[s, s′] = v2rho2[r(s, s′)],      r(1,1) = 1, r(1,2) = r(2,1) = 2, r(2,2) = 3
    Vρσ[s, t]  = v2rhosigma[3(s − 1) + t]
    Vσσ[t, t′] = v2sigma2[q(t, t′)],    q(1,1) = 1, q(1,2) = 2, q(1,3) = 3,
                                        q(2,2) = 4, q(2,3) = 5, q(3,3) = 6, q(t′, t) = q(t, t′)

Restricted, each array has spin dimensions of length 1 and holds the one PureXC entry.
`Vσσ[2, 2]` is ∂²e/∂σ_αβ², by (E1). The meta-GGA second derivatives follow the same rule, one
array per pair of input kinds (names: open question Q7).

(E6) Orders. `energy_density` is PureXC's order 0, `potential_terms` orders 0–1,
`kernel_terms` orders 0–2, each one call of `xc_evaluate!`.

(E7) Sums. An `XC` is wrapped as one functional; its outputs are PureXC's weighted sums. A
list of wrapped functionals is added by the calling program.

(E8) Dual inputs. Let x = (x_1, …, x_m) be the inputs of one point (all components of ρ, σ,
and τ, Δρ where used), given as dual numbers x_i + Σ_n ε_n δx_{i,n} with N partials, and let
F be one output entry of order j (e, an entry of Vρ, …). To first order in each ε_n,

    F(x + Σ_n ε_n δx_n) = F(x) + Σ_n ε_n Σ_i (∂F/∂x_i)(x) δx_{i,n}

∂F/∂x_i is an output entry of order j + 1. An interface call of order k on duals is therefore
one PureXC evaluation of order k + 1 at the values, followed by the contraction with the
partials. When the values are themselves duals (nesting depth d), the rule is applied
recursively: one PureXC evaluation of order k + d at the innermost values, and d contractions
carried out in dual arithmetic. All derivatives come from PureTaylor; ForwardDiff's types only
carry the partials. An input array of plain numbers next to dual arrays has zero partials.

(E9) Symmetric storage in (E8). ∂/∂ρ_s of the entry with density labels S (a multiset) and σ
labels U is the entry with labels S ∪ {s} and U of the field with one more density
derivative; ∂/∂σ_t likewise for U ∪ {t}. PureXC lists the multisets of a field in
lexicographic order over (α, β) and (αα, αβ, ββ) (`docs/src/outputs.md`), which fixes the
position of S ∪ {s}.

## 6. Parameters and constants

The wrapper has no numerical parameter of its own. Every constant of a functional has its
value and source in that functional's spec. The integers of (E5) are the only literals.

For information, DftFunctionals 0.3.3 holds default thresholds of its own (source: its
`interface.jl`): density 1e-15 in the input type, σ threshold (1e-15)^(4/3), τ threshold
1e-20, ζ threshold `eps(T)`. They are internal to its generic functionals, are not part of
the exported interface, and PureXC does not use them.

## 7. Domain and thresholds

1. **Thresholds.** Each wrapped functional applies its own "PureXC rule" (section 7 of its
   spec, table in `PureXC/docs/src/thresholds.md`), with the thresholds stored in the
   functional. A cut-off point gives exactly zero in every output. A raised input gives the
   derivatives at the raised value.
2. **Dual inputs at a threshold.** By (E8) the partials are contractions of PureXC's outputs
   of the next order at the values. At a cut-off point every partial is exactly zero. At a
   raised input the partials are those of the functional at the raised value; the raising
   itself is not differentiated. This is the rule PureXC's outputs already follow.
3. **Caller errors.** PureXC throws `ArgumentError("xc: …")` for a negative or non-finite
   density or σ, for |σ_αβ| > √σ_αα·√σ_ββ·(1 + 8·eps), and for an input beyond a domain limit;
   mismatched axes throw `DimensionMismatch`. The wrapper adds: a spin axis that is not
   `Base.OneTo(1)` or `Base.OneTo(2)` for ρ, or not `Base.OneTo(1)`/`Base.OneTo(3)` matching
   it for σ, throws `DimensionMismatch` naming the axes found.
4. **Negative densities.** A plane-wave density can be slightly negative (section 3.3), and
   measured today `xc_derivatives(lda_x(), Val(1), -1e-12)` throws
   `ArgumentError: xc: ρ = -1.0e-12 is negative`. What the wrapper does there is open
   question Q1. The rule proposed, to be confirmed: the wrapper takes a keyword
   `negative_density`; `:throw` (default) leaves PureXC's error; `:zero` replaces each
   negative density component by +0 before PureXC's rule is applied, value only, so that the
   derivatives are the partials at the modified input, as for a raised input. Negative σ_ss
   and non-finite inputs throw under both settings. How Libxc treats a negative density is
   not stated in any paper and was not looked up.
5. **Point axis.** The point axis of every output is the point axis of ρ (`axes(ρ, 2)`),
   whatever array type ρ is; outputs are created with `similar`. `OffsetArray` and `view`
   inputs give the same values as `Array` inputs.

## 8. Identifiers and comparison references

Names and numbers of Libxc's public header, as the existing specs record them. The
identifier of a wrapped functional is the name in the table when the functional is `===` the
result of its named constructor in its own number type; otherwise the name with `_custom`
appended (DftFunctionals' convention for changed parameters).

| PureXC constructor | identifier | Libxc number | DFTK check |
|---|---|---|---|
| `lda_x` | `lda_x` | 1 | LDA |
| `lda_c_vwn` | `lda_c_vwn` | 7 | |
| `lda_c_vwn_rpa` | `lda_c_vwn_rpa` | 8 | |
| `lda_c_pw` | `lda_c_pw` | 12 | LDA |
| `lda_c_pw_mod` | `lda_c_pw_mod` | 13 | |
| `pbe_x` | `gga_x_pbe` | 101 | GGA |
| `b88_x` | `gga_x_b88` | 106 | |
| `pbe_c` | `gga_c_pbe` | 130 | GGA |
| `lyp_c` | `gga_c_lyp` | 131 | |
| `b3lyp` | `hyb_gga_xc_b3lyp` | 402 | (refused or semilocal part, Q2) |
| `lda_c_pz` (GGA-hybrids plan) | `lda_c_pz` | 9 | |
| `mpw91_x` (GGA-hybrids plan) | `gga_x_mpw91` | 119 | |
| `p86_c` (GGA-hybrids plan) | `gga_c_p86` | 132 | |
| `tpss_x`, `tpss_c` (meta-GGA plan) | `mgga_x_tpss`, `mgga_c_tpss` | 202, 231 | |
| `scan_x`, `scan_c` (meta-GGA plan) | `mgga_x_scan`, `mgga_c_scan` | 263, 267 | |
| `m06l_x`, `m06l_c` (M06 plan) | `mgga_x_m06_l`, `mgga_c_m06_l` | 203, 233 | |
| `m062x_x` (M06 plan) | `hyb_mgga_x_m06_2x` | 450 | (refused or semilocal part, Q2) |
| `m062x_c` (M06 plan) | `mgga_c_m06_2x` | 236 | |
| `lda_x_erf` (range-separated plan) | `lda_x_erf` | 546 | |
| `wb97x_d` (range-separated plan) | `hyb_gga_xc_wb97x_d` | 471 | (refused or semilocal part, Q2, Q13) |
| `wb97m_v` (range-separated plan) | `hyb_mgga_xc_wb97m_v` | 531 | (refused or semilocal part, Q2, Q13) |

The names and numbers of the M06 and range-separated rows are those the M06 and
range-separated plans record from the public header. Any other `XC` (among them `pbe()`,
`m06l()` and `m062x()`, for which Libxc's header has no single name) has the identifier
`<family>_xc_custom` (open question Q6). The double hybrids of the GGA-hybrids plan follow
`b3lyp`'s row; their Libxc names are in `PureXC/specs/hyb/`.

DFTK's `LDA()` is `[:lda_x, :lda_c_pw]` and its `PBE()` is `[:gga_x_pbe, :gga_c_pbe]`, both
evaluated by Libxc for `Float64`. These four Libxc functionals are the references of the
DFTK check. PureXC's agreement with each is already tested in `PureXC/test/libxc/`.

## 9. Number types, accuracy and the remaining rules

### 9.1 Accuracy rules that apply unchanged

From `PureXC/docs/src/accuracy.md`, `AGENTS.md` and the design document:

- `Float64`: every output entry within 1e-6 relative of its own exact value (the functional
  in 256-bit `BigFloat`), and within 1e-6 of Libxc 7.0.0 at orders 0–2 above the thresholds,
  with the known differences counted, never excused.
- `Float32`: per-entry bounds counted in `eps(Float32)` with a stated cause; `Float32` stays
  `Float32` up to each type's `_float32_max_order`, above it `Float64` with each output
  rounded once.
- Never raise a bound. Every comparison states its oracle and the kind of its tolerance.

The wrapper moves numbers and adds no arithmetic at plain inputs: every entry it returns is
`==` the entry `xc_derivatives` returns at that point (for an entry that is NaN-free; signed
zeros compare equal). The accuracy of the functionals is therefore inherited, not re-proved.
The contraction (E8) adds arithmetic: a sum of m products per partial. Its error bound is
kind (b): m·eps·Σ_i |∂F/∂x_i · δx_i| relative to that sum of absolute values; where the terms
cancel the relative error of the partial grows with the cancellation ratio, as for any sum
(`accuracy.md`, "Entries of a sum near its own zero").

### 9.2 Result type

DftFunctionals' generic functionals evaluate in the promoted type of the inputs when their
parameters are plain floats, so `Float32` densities give `Float32` results. PureXC returns
the wider of the functional's number type and the input types, and a `Float32` functional is
built from the spec's constants rounded once to `Float32` with `Float32` thresholds. The
wrapper keeps PureXC's rule: `dft_functional(pbe_x(Float32))` evaluates `Float32` arrays in
`Float32`; a `Float64` functional on `Float32` arrays returns `Float64`. Narrowing a
`Float64` functional silently would change its thresholds (open question Q4).

`BigFloat` and other number types follow the array layer as it stands. A `BigFloat` point
evaluation was checked (section 3.2); `xc_evaluate!` on `BigFloat` arrays was **not checked**.

### 9.3 Hybrids

DFTK reads the exact-exchange fraction only from its own Libxc wrapper (section 3.3), so a
wrapped `b3lyp()` in DFTK would run without exact exchange and without any error. Proposed,
to be confirmed (Q2): wrapping any functional, an `XC` or a single term such as `m062x_x`,
with `exx_fraction ≠ 0` (or a nonzero PT2 fraction, once `XC` has them) throws
`ArgumentError("xc: …")` naming the fraction, unless the keyword `semilocal_only = true` is
given; with it the wrapper evaluates the semilocal part and the caller supplies the rest.

Three further parts no output of PureXC holds, each with the same rule (Q13), once the plan
that adds it has landed:

- Range-separated exact exchange. The range-separated plan reports it as
  `exact_exchange(f)` (ω, short-range and long-range fractions) and makes `exx_fraction`
  throw for a range-separated functional. The refusal therefore reads `exact_exchange(f)`
  when it exists (refused when either fraction is nonzero) and `exx_fraction` only otherwise;
  the message names ω and both fractions.
- VV10 nonlocal correlation (`nlc_parameters(f)` of the VV10 plan, nonzero for `wb97m_v`).
  DftFunctionals has no nonlocal family; the message names b and C.
- Atom-pair dispersion (the "-D" of `wb97x_d`). It is not data of any PureXC functional
  (range-separated plan, its Q5), so the wrapper cannot detect it; the documentation of the
  wrapper states that `semilocal_only = true` on `wb97x_d` also omits it.

### 9.4 Device arrays

DftFunctionals defines methods for `AbstractGPUArray` inputs that copy to the CPU. A method
for the wrapper on `AbstractMatrix` would be ambiguous with them. Proposed (Q3): the wrapper
defines the `AbstractGPUArray` methods itself and throws
`ArgumentError("xc: device arrays are not supported through DftFunctionals; …")` until
PureXC's KernelAbstractions extension exists. This makes GPUArraysCore a third weak
dependency (closure: GPUArraysCore and Adapt, no binary; it is always loaded with
DftFunctionals).

### 9.5 Parameters

`parameters(f)` is DftFunctionals' default (empty). DFTK then never calls
`change_parameters`. DftFunctionals' own PBE functionals expose `κ, μ` and `β, γ` as a
`ComponentArray` so that DFTK can differentiate with respect to them with duals; PureXC
cannot hold dual parameters today (section 3.2), so exposing them would promise a derivative
PureXC cannot deliver. `change_parameters(f, p; keep_identifier)` returns `f` when `p` is
empty and throws `ArgumentError("xc: …")` otherwise (Q8).

## 10. The DFTK check

DFTK 0.8.2, DftFunctionals 0.3.3, PseudoPotentialData 0.3.2, Libxc 7.0.0 through Libxc.jl
0.3.27 inside DFTK. System: silicon, two atoms, diamond structure, lattice
(a/2)·[[0 1 1]; [1 0 1]; [1 1 0]] with a = 10.26 bohr, positions ±(1/8, 1/8, 1/8),
pseudopotentials `dojo.nc.sr.lda.v0_4_1.standard.upf` (LDA) and
`dojo.nc.sr.pbe.v0_4_1.standard.upf` (PBE), Ecut = 12 hartree, k-grid 3 × 3 × 3, FFT grid
30³ (27000 points per spin component), one FFT and one BLAS thread.

Reference values, measured once for this spec with DFTK's own functionals (Julia 1.13.4,
Apple silicon); each is a pin that tells a change of DFTK, of the pseudopotential or of the
platform from a change of PureXC:

| case | quantity | value |
|---|---|---|
| A. LDA, SCF, `tol = 1e-10` | total energy | −8.501385062086 |
| | `Xc` energy | −3.110955292999 |
| B. PBE, SCF, `tol = 1e-10` | total energy | −8.439299435512 |
| | `Xc` energy | −3.105633020273 |
| C. LDA, collinear, fixed density | `Xc` energy | −3.067543129948 |
| | local potential at grid point (1,1,1), α and β | −0.5593634571537438, −0.5247329725646432 |
| | Σ\|V\| over the grid and both spins | 20984.6532446151 |
| | XC kernel applied to δρ: δV at (1,1,1) | −8.962877903390144e-5, 1.77923303437749e-4 |
| | Σ\|δV\| | 5.045156797412 |
| D. PBE, collinear, fixed density | `Xc` energy | −3.055911408073 |
| | local potential at (1,1,1) | −0.5808386420460243, −0.5449708634029166 |
| | Σ\|V\| | 20537.5349348474 |
| | δV at (1,1,1) | −9.29425198244623e-5, 1.8592331067646755e-4 |
| | Σ\|δV\| | 5.624034611050 |

Cases C and D: `magnetic_moments = [1.0, 0.5]`, `temperature = 0.01`,
ρ = `guess_density(basis, magnetic_moments)` (magnetization 1.5, minimum density 2.49e-3),
energies and Hamiltonian from `energy_hamiltonian(basis, nothing, nothing; ρ)`, potential from
`DFTK.total_local_potential`, kernel from `DFTK.apply_kernel` of the `TermXc` term with
δρ_α = 1e-3·ρ_α and δρ_β = −2e-3·ρ_β. A collinear SCF from this start converged to zero
magnetization, so it would not test ρ_α ≠ ρ_β; the fixed density does.

What is compared. Each case runs twice in one process: with DFTK's functionals (`LDA()`,
`PBE()`) and with the wrapped PureXC functionals
(`[dft_functional(lda_x()), dft_functional(lda_c_pw())]`,
`[dft_functional(pbe_x()), dft_functional(pbe_c())]`).

- The reference run reproduces the pins.
- PureXC against the reference, energies. PureXC is within 1e-6 relative of Libxc in every
  entry above the thresholds, so at a fixed density |ΔE_xc| ≤ 1e-6·Σ_i |e_i|·dV ≈ 3.1e-6
  hartree; for the
  self-consistent energy the difference is the same to first order (the energy is stationary
  in the density) plus the SCF convergence error. This is a ceiling, not the tolerance: the
  tolerance is set from the measured difference by rule (c) of `AGENTS.md` (at most 100 times
  the measured value, normally 10 to 20), and never above the ceiling. The difference itself
  was **not measured** for this spec (the wrapper does not exist yet).
- Potential and kernel arrays (cases C, D): maximum absolute difference over the grid, by
  rule (c). A ceiling derived from the 1e-6 rule is not stated here: the gradient term of
  (E4) differentiates Vσ∇ρ on the grid, and its error bound was not worked out. Not measured.
- Interface level, without DFTK's Hamiltonian: on the ρ and σ matrices of cases C and D, the
  wrapper's `potential_terms` against DFTK's Libxc functional, every entry within 1e-6
  relative (the Libxc rule), and against `xc_derivatives` point by point with `==`.
- DftFunctionals' own pure-Julia functionals (`DftFunctional(:lda_x)`, `:lda_c_pw`,
  `:gga_x_pbe`, `:gga_c_pbe`; restricted only, they refuse spin-polarized input) as a second
  black-box reference at restricted points, with tolerance by rule (c).

Memory: the script that produced cases A and B plus one collinear SCF peaked at 3.27 GB
resident (compilation included); it ran 279 s, most of it compilation.

## 11. Speed cells

The interface adds, per call, the allocation of the result arrays and, at order 2, the
expansion (E5); with duals, the extraction of values and partials and the contraction (E8).
A cell is (interface function, functional, spin case, number type):

- `energy_density`, `potential_terms`, `kernel_terms` on plain arrays, `Float64` and
  `Float32`;
- `potential_terms` on `Dual{Tag,Float64,1}` arrays (DFTK's kernel application), `Float64`.

References, the strictest available: the raw library call of the existing bench for the same
functional, spin case and highest order (Libxc's `evaluate!` into preallocated arrays;
rustxc's C functions), which allocates nothing and expands nothing. The dual cell's reference
is the order 0–2 call, the work DFTK's Libxc path does for a dual input. Targets: speed-up
≥ 2.0 against Libxc and ≥ 1.05 against rustxc, per cell. DFTK's own path
(`potential_terms` of its Libxc wrapper, which allocates) cannot be faster than the raw call
by construction; that it is slower was not measured.

## 12. Open questions for the coordinator

- **Q1. Negative densities (section 7, rule 4).** Throw as PureXC does everywhere else, or
  offer `negative_density = :zero`, and which is the default? A DFTK run on a system with
  vacuum or strong mixing can produce negative values and would stop with the default
  proposed. How Libxc treats ρ < 0 would settle what DFTK users expect; it is not in the
  papers and was not looked up. It can be measured as a black box through Libxc.jl in the
  DFTK environment.
- **Q2. Hybrids (9.3).** Refuse by default with `semilocal_only = true` as the explicit
  override (proposed), or wrap silently as Libxc's hybrid entries behave in a code that
  ignores the fraction?
- **Q3. Device arrays (9.4).** Throw (proposed), or copy to the CPU as DftFunctionals'
  fallback does? The second needs DftFunctionals' internal `cpu_fallback` or a copy of its
  logic.
- **Q4. Result type (9.2).** Keep PureXC's rule (proposed), or follow DftFunctionals'
  convention that the input type decides, which needs a defined narrowing of thresholds?
- **Q5. Shape of `e`.** DftFunctionals returns a vector of length n_p (proposed, since it
  owns the interface); DFTK's Libxc wrapper returns 1 × n_p. By Julia's broadcast rules a
  list that mixes the two would add them to an n_p × n_p array in DFTK's `potential_terms`
  sum; this was read from the code, **not run**. The DFTK check should include a mixed list
  (one PureXC, one Libxc functional) and report what happens; reporting it upstream needs the
  owner's approval of the text.
- **Q6. Identifier of an `XC`** without a Libxc name (`pbe()`): `<family>_xc_custom`
  (proposed) or a name per named constructor?
- **Q7. Names of the meta-GGA kernel arrays.** DftFunctionals 0.3.3 documents only "cross
  terms such as `Vρσ`" and defines no meta-GGA kernel. DFTK's internal code uses `Vρτ`,
  `Vστ`, `Vττ`, `Vρl`, `Vσl`, `Vlτ`, `Vll`. Proposed: those names.
- **Q8. Parameters (9.5).** Empty (proposed), or expose each functional's parameters as a
  `ComponentArray` (adds ComponentArrays as a weak dependency and needs dual or Taylor
  parameters to be useful)?
- **Q9. The DFTK environment and the Libxc rule.** `AGENTS.md` allows Libxc only in
  `PureXC/test/libxc/` and `PureXC/bench/`. DFTK depends on Libxc.jl, so a third environment,
  `PureXC/test/dftk/`, must be allowed, with Libxc reached only through DFTK's public
  functions.
- **Q10. Design-document sentence** "ForwardDiff duals still pass through the generic point
  functions" is contradicted by section 3.2. Amend the sentence, or make the point layer
  accept duals (a change to shared hot code, not needed by this spec)?
- **Q11. Scope of "one GGA".** The roadmap asks for one LDA and one GGA DFTK run. Cases C and
  D (spin-polarized, fixed density, with the kernel) are added by this spec because the
  restricted runs do not exercise the polarized layout or the dual path. Confirm.
- **Q12. Pins across machines.** The values of section 10 were measured once on one machine.
  Their spread across machines and thread counts is not known; the plan measures it before it
  fixes the pin tolerance.
- **Q13. Range-separated, nonlocal and dispersion parts (9.3).** Refuse a functional with
  nonzero `exact_exchange` fractions or nonzero `nlc_parameters` under the rule of Q2
  (proposed), reading `exact_exchange` rather than `exx_fraction` because the
  range-separated plan makes the latter throw for a range-separated functional? Which
  functionals are affected depends on which of the M06, range-separated and VV10 plans have
  landed when the wrapper is built.
- **Q14. Obligations of later plans.** The M06, range-separated and VV10 plans list
  DftFunctionals as out of their scope and carry no task that adds identifier rows (section 8)
  or refusal items (9.3). A plan that lands after the wrapper breaks its identifier test
  through new exported constructors but adds no refusal item. Add that obligation to each
  plan's last task (proposed), or leave it to the wrapper plan's gates task?
