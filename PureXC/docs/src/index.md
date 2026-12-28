# PureXC

PureXC computes exchange-correlation (XC) functionals. Given the electron density at a point
(and, for a GGA, its gradient, and for a meta-GGA also the kinetic-energy density τ), it returns the XC energy per volume and its partial derivatives
to any order: the potential, the kernel and beyond. It handles spin-restricted and
spin-polarized densities and works in any floating-point number type.

In Kohn–Sham DFT the total energy is the non-interacting kinetic energy, the electron–nuclear
attraction, the classical Coulomb (Hartree) energy and the exchange-correlation energy E_xc, the
only term without an exact expression. E_xc carries the non-classical part of the
electron–electron interaction: exchange, from the antisymmetry of the wavefunction, and
correlation, from the electrons' correlated motion beyond the mean field. An XC functional
approximates it as E_xc = ∫ e(ρ, ∇ρ, …) dr. The energy per volume e depends on the local density
in the LDA and also on the density gradient in a GGA. A hybrid such as B3LYP adds a fraction of
exact (Hartree–Fock) exchange, which the SCF program computes from the orbitals; PureXC supplies
the density-dependent part. A double hybrid such as B2PLYP also adds fractions of second-order
perturbative (PT2) correlation, which the program computes from the orbitals and their energies.
The first derivatives of e, such as ∂e/∂ρ, give the XC potential in the
Kohn–Sham equations; its second derivatives give the kernel for response properties.

PureXC is written entirely in Julia, under the MIT license. The derivatives come from the
truncated Taylor numbers of [PureTaylor](https://el-oso.github.io/PureAtomistic.jl/PureTaylor/).
Libxc is used only to test PureXC and to compare speed; PureXC does not need it.

PureXC requires Julia 1.13 or later. It depends on PureTaylor, StrictMode and TypeContracts, and
installs no precompiled binaries (no `_jll` package and no artifact).

[Getting started](getting-started.md) installs the package and makes a first calculation, and [Examples](examples.md) has complete programs. Terms in this documentation are explained in the [Glossary](glossary.md).

## What works

LDA, GGA and meta-GGA functionals, spin-restricted and spin-polarized, in `Float64`, `Float32`, `BigFloat`
or any other floating-point type. The energy per volume and every partial derivative to any
order are available. The tests prove derivative orders 0 to 4 only; higher orders come from the same automatic
differentiation code but are not tested. The comparison with Libxc covers orders 0 to 2 only (see
[Accuracy and speed](accuracy.md)). The meta-GGAs written by hand are TPSS, SCAN, M06-L and M06-2X; the generated functionals add many more. A nonlocal correlation term (VV10 for `wb97m_v`, vdW-DF1 for `pbe_vdw` and `b88_vdw`) is evaluated on a caller-supplied grid; see [Nonlocal correlation](nlc.md). Arrays in the memory of a graphics processor are evaluated there; see [Graphics processors](gpu.md).

The example evaluates PBE at one point and returns the energy and its first derivatives:

```julia
using PureXC
f = pbe()                                            # PBE exchange + correlation
xc_derivatives(f, Val(1), 0.3, 0.1)                  # (e, vrho, vsigma) at ρ = 0.3, σ = 0.1
# (e = -0.1669598772419085, vrho = -0.7266486334126129, vsigma = -0.0032223536994282)
```

`Val(k)` sets the highest derivative order: 0 for the energy, 1 for the potential, 2 for the
kernel. The results are named as in Libxc ([Outputs and layout](outputs.md)).

A meta-GGA takes the kinetic-energy density τ as a third input ([Outputs and layout](outputs.md)
states its convention):

```julia
xc_derivatives(tpss(), Val(1), 0.3, 0.1, 0.4)        # ρ = 0.3, σ = 0.1, τ = 0.4
# (e = -0.16616097403155955, vrho = -0.7338912090880254, vsigma = 0.0020677364567786485, vtau = 0.002729643111726112)
```

## Functionals

| constructor | functional | Libxc identifier | family | kind |
|---|---|---|---|---|
| [`lda_x`](@ref) | Slater exchange | `lda_x` | LDA | exchange |
| [`lda_c_pw`](@ref) | Perdew–Wang 1992 correlation, constants of the paper | `lda_c_pw` | LDA | correlation |
| [`lda_c_pw_mod`](@ref) | Perdew–Wang 1992 correlation, constants used by PBE | `lda_c_pw_mod` | LDA | correlation |
| [`pbe_x`](@ref) | Perdew–Burke–Ernzerhof exchange | `gga_x_pbe` | GGA | exchange |
| [`pbe_c`](@ref) | Perdew–Burke–Ernzerhof correlation | `gga_c_pbe` | GGA | correlation |
| [`pbe`](@ref) | `pbe_x` + `pbe_c` | `gga_x_pbe` + `gga_c_pbe` | GGA | exchange-correlation |
| [`tpss_x`](@ref) | Tao–Perdew–Staroverov–Scuseria exchange | `mgga_x_tpss` | meta-GGA | exchange |
| [`tpss_c`](@ref) | Tao–Perdew–Staroverov–Scuseria correlation | `mgga_c_tpss` | meta-GGA | correlation |
| [`tpss`](@ref) | `tpss_x` + `tpss_c` | `mgga_x_tpss` + `mgga_c_tpss` | meta-GGA | exchange-correlation |
| [`scan_x`](@ref) | Sun–Ruzsinszky–Perdew SCAN exchange | `mgga_x_scan` | meta-GGA | exchange |
| [`scan_c`](@ref) | Sun–Ruzsinszky–Perdew SCAN correlation | `mgga_c_scan` | meta-GGA | correlation |
| [`scan`](@ref) | `scan_x` + `scan_c` | `mgga_x_scan` + `mgga_c_scan` | meta-GGA | exchange-correlation |

The [API](api.md) page documents these and the other hand-written functionals: `lda_c_vwn`, `lda_c_vwn_rpa`,
`lda_c_pz` (Perdew–Zunger 1981), `b88_x`, `mpw91_x` (modified Perdew–Wang 1991 exchange),
`lyp_c`, `p86_c` (Perdew 1986 correlation), `m06l` and `m062x` (with `_x` and `_c` parts), the hybrid `b3lyp`, the double hybrids `b2plyp`,
`dsd_pbep86` and `mpw2plyp`, the range-separated `wb97x_d` and `wb97m_v`, and `pbe_vdw` and `b88_vdw` with vdW-DF1 nonlocal correlation.

Beside these, [`math_functional`](@ref) builds the functionals generated from the math files of the package, over 600 of
Libxc's. Most are checked against stored Libxc values, 41 only against 256-bit arithmetic with the same formula. The speed of 409
of them has been measured on x86 and on Apple silicon ([Speed against Libxc and rustxc](accuracy.md#Speed-against-Libxc-and-rustxc)).
[Generated functionals](generated.md) lists them with their status.

For a hybrid or double hybrid PureXC computes the semilocal part only. [`exx_fraction`](@ref)
gives the fraction of exact exchange and [`pt2_fractions`](@ref) the opposite-spin and same-spin
fractions of PT2 correlation that the calling program adds; no output includes exact exchange,
PT2 correlation or a dispersion correction. `mpw2plyp` uses `mpw91_x` as its exchange, not
`b88_x`.

`dsd_pbep86` has two parameter sets, each fitted together with its own dispersion correction.
For a program that adds the correction, the parameters are (information only; they are not
fields of the functional; s₆ and a₂ of set B were read from the paper once and not checked again):

| set | exact exchange | `pbe_x` weight | `p86_c` weight | PT2 opposite-spin, same-spin | dispersion |
|---|---|---|---|---|---|
| B (default) | 0.70 | 0.30 | 0.43 | 0.53, 0.25 | D3 with Becke–Johnson damping, s₆ = 0.418, a₂ = 5.65, a₁ = 0, s₈ = 0 |
| A ([`DSD_PBEP86_SET_A`](@ref)) | 0.68 | 0.32 | 0.45 | 0.51, 0.23 | D2, s₆ = 0.29 |

Each constructor takes the number type, `Float64` by default: `pbe_c(Float32)`, `lda_x(BigFloat)`.
[`XC`](@ref) builds any weighted sum of functionals. LDA and GGA terms can be mixed; meta-GGA terms sum only
with each other (a mixed sum throws an `ArgumentError`):

```julia
f = XC(((0.75, lda_x()), (1.0, lda_c_pw())))   # terms (weight, functional)
xc_derivatives(f, Val(1), 0.3)                       # (e = -0.1297…, vrho = -0.5637…)
```

## Three ways to use it

**1. One point.** [`xc_derivatives`](@ref) and [`energy_density`](@ref) take the density at one
point, as numbers (spin-restricted) or tuples (spin-polarized), and return a `NamedTuple` of
numbers and tuples. They allocate no memory, so they can be called inside your own loop over
grid points.

```julia
using PureXC
f = pbe()
xc_derivatives(f, Val(2), 0.3, 0.1)                            # restricted ρ, σ
xc_derivatives(f, Val(2), (0.2, 0.1), (0.05, 0.02, 0.03))      # polarized (ρα, ρβ), (σαα, σαβ, σββ)
energy_density(lda_x(), 0.3)                                   # e alone
zk(energy_density(lda_x(), 0.3), 0.3)                          # e/ρ, Libxc's zk
```

**2. Many points.** [`xc_evaluate!`](@ref) evaluates all points of the input arrays and writes
the results into arrays that [`xc_outputs`](@ref) creates:

```julia
ρ = rand(2, 1000) .+ 0.1          # polarized: spin on dimension 1, points on dimension 2
out = xc_outputs(lda_c_pw(), Val(1), ρ)
xc_evaluate!(out, lda_c_pw(), Val(1), ρ)
size(out.vrho)                    # (2, 1000)
```

It checks every input point as it evaluates it, throws for the first invalid one (the outputs are
then unspecified), and it allocates no memory. See [Outputs and layout](outputs.md) for the array
shapes and [Evaluation](evaluation.md) for the rules on views and shared memory.

**3. Derivatives with respect to a functional's parameters.** A functional is an immutable
object that holds its parameters and thresholds: [`PureXC.PBEExchange`](@ref)`{T}` holds κ, μ
and its [`PureXC.Thresholds`](@ref), all of number type `T`. If a parameter is a `Taylor`
number, [`energy_density`](@ref) also returns the derivatives with respect to that parameter:

```julia
using PureXC, PureTaylor
f0 = pbe_x()
κ = variable(Val(1), Val(1), Val(1), f0.κ)
f = PureXC.PBEExchange{typeof(κ)}(κ, f0.μ, f0.thresholds)
derivatives(energy_density(f, 1.0, 0.5), (1.0,))   # (e, ∂e/∂κ)
```

[`xc_derivatives`](@ref) refuses such a functional with an `ArgumentError`, since it would need
the parameter's variables and the inputs' variables in one series.

## Errors

PureXC stops with an error on invalid input instead of returning a number. These inputs throw an
`ArgumentError` whose message starts with `"xc: "`:

- a negative or non-finite density, σ or τ;
- a spin-polarized σαβ beyond √σαα·√σββ·(1 + 8·eps);
- an input beyond the domain limits of a functional (see [Thresholds and domain](thresholds.md));
- a `Taylor` parameter passed to `xc_derivatives`.

A generated functional returns NaN, without an error, where its formula takes the logarithm of a negative number.

Arrays whose axes do not match throw a `DimensionMismatch`. Libxc returns values for some of
these inputs (0 for ρ = −1, a finite value for σ = −1); PureXC does not adjust them.
