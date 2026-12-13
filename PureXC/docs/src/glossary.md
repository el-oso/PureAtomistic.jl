# Glossary

Software and benchmarking terms used in this documentation, in alphabetical order.

**Allocation.** A request for new memory while a program runs. Functions that "allocate no
memory" are faster and can be called safely inside a loop over many grid points.

**`ArgumentError`.** The error Julia reports when a function receives a value it cannot accept,
such as a negative density.

**`Array`.** Julia's ordinary array: a vector, a matrix or a higher-dimensional block of
numbers.

**Automatic differentiation.** Computing derivatives by applying the rules of calculus to each
step of a formula as the program evaluates it. The result is exact up to rounding, with no
finite differences and no separately derived formulas.

**`BigFloat`.** A number type with as many digits as requested. The tests use 256 bits, about 77
significant digits, as the exact value.

**Cutoff.** See *threshold*.

**Derivative order.** The total number of times the energy per volume is differentiated with
respect to the density variables. Order 0 is the energy, order 1 the potential, order 2 the
kernel; higher orders follow the same pattern.

**`DimensionMismatch`.** The error Julia reports when arrays that must have the same shape do
not.

**Domain limit.** The largest input for which a functional's results are accurate. PureXC stops
with an error above it.

**Double hybrid.** A hybrid that also adds fractions of second-order perturbative (PT2)
correlation, computed from the orbitals and their energies, such as B2PLYP. PureXC returns its
semilocal part and the fractions (`exx_fraction`, `pt2_fractions`).

**Energy per volume (`e`).** The XC energy density: its integral over space is the XC energy.
Libxc returns the energy per particle ε (`zk`) instead; e = ρ·ε.

**Entry.** One number a functional returns at one point: the energy, or one component of one
derivative.

**`eps`.** The spacing between neighboring numbers of a number type near 1: about 2.2e-16 for
`Float64` and 1.2e-7 for `Float32`. Also called a rounding unit.

**Exact value.** The same formula evaluated with 256-bit `BigFloat` numbers, which is
effectively exact compared with `Float64` or `Float32`. Also called the reference value.

**`Float32`.** A 32-bit number, about 7 significant digits. Also called single precision.

**`Float64`.** A 64-bit number, about 16 significant digits. Also called double precision; the
default in Julia and the only type Libxc uses.

**`floatmax`, `floatmin`.** The largest finite number of a number type and its smallest positive
number of full accuracy.

**`fma`.** Fused multiply-add: x·y + z computed with one rounding instead of two.

**GGA.** Generalized gradient approximation: a functional that depends on the density and its
gradient.

**Hybrid.** A functional that mixes in a fraction of exact (Hartree–Fock) exchange, such as
B3LYP.

**Julia.** The programming language PureXC is written in.

**`juliac`.** A tool that builds a Julia program into a standalone executable. "Trimming"
removes the parts of Julia the program does not use.

**Kernel.** The second derivatives of the energy per volume (derivative order 2).

**LDA.** Local density approximation: a functional that depends on the density only.

**Libxc.** The widely used library of XC functionals, written in C. PureXC's tests and speed
measurements compare against Libxc 7.0.0.

**Median.** The middle value of a set of measurements. Half of the measurements are below it and
half above, so a few unusually slow runs do not shift it.

**Meta-GGA.** A functional that also depends on the kinetic-energy density or the Laplacian of
the density.

**`NamedTuple`.** A small group of values, each with a name, such as
`(e = -0.17, vrho = -0.73)`.

**`OffsetArray`.** An array whose first index is not 1.

**Overflow.** A result too large for its number type; it becomes infinity.

**Potential.** The first derivatives of the energy per volume (derivative order 1).

**PT2.** Second-order perturbation theory; PT2 correlation is the correlation energy of
second-order Møller–Plesset form evaluated with Kohn–Sham orbitals. See *double hybrid*.

**PureTaylor.** The Julia package that provides the Taylor numbers PureXC uses.

**Reduced gradient (s, t).** A dimensionless measure of how fast the density varies; s is used
by exchange functionals and t by PBE correlation.

**Relative error.** The difference from the reference divided by the reference. A relative
error of 1e-6 means agreement to six significant digits.

**Rounding unit.** See *`eps`*.

**rustxc.** A second reference program for XC functionals, called through the same C functions
as Libxc. It is used here in the speed comparison.

**σ.** The squared density gradient, σ = ∇ρ·∇ρ. Spin-polarized: σαα, σαβ and σββ, with
σαβ = ∇ρα·∇ρβ.

**Speed-up.** The reference program's time divided by PureXC's time on the same computer. Above
1 means PureXC is faster.

**Spin polarization (ζ).** ζ = (ρα − ρβ)/ρ, from 0 (equal spin densities) to ±1 (one spin only).

**Spin-polarized.** A calculation with separate α and β spin densities.

**Spin-restricted.** A calculation with ρα = ρβ = ρ/2; only the total density is given.

**StrictMode.** A Julia package that checks that functions are type-stable and allocate no
memory.

**Taylor number.** A truncated Taylor series treated as a number. Arithmetic on it produces the
series of the result, from which the derivatives are read.

**τ.** The kinetic-energy density of the occupied Kohn–Sham orbitals, τ_σ = ½ Σᵢ |∇ψᵢσ|²,
the input of a meta-GGA besides ρ and σ. Restricted: τ = τα + τβ. The von Weizsäcker value
τ^W = σ/(8ρ) is the smallest τ a density with gradient σ can have.

**Threshold.** A small density or gradient below which a functional is set to zero or held
constant.

**Tuple.** A fixed, ordered group of values in parentheses, such as `(0.2, 0.1)`.

**TypeContracts.** A Julia package that checks that a new functional type defines every required
function.

**Type-stable.** Said of a function whose result type Julia can determine before running it,
which lets it produce fast machine code.

**`Val(k)`.** Julia's way to pass the number k so that it is known before the calculation
starts. In PureXC it sets the highest derivative order.

**Vectorize.** To process several grid points with one processor instruction.

**View.** A window onto part of an existing array that shares its memory instead of copying it.

**XC functional.** An exchange-correlation functional. Density functional theory (DFT) writes the
total energy as parts with an exact formula (the kinetic energy of non-interacting electrons, the
attraction to the nuclei and the classical Coulomb repulsion of the electron cloud with itself)
plus one part without one: the exchange-correlation energy E_xc. It holds the quantum effects of
electrons avoiding each other: exchange (same-spin electrons, from the Pauli principle) and
correlation (all electrons, from their repulsion). An XC functional is an approximation for it,
E_xc = ∫ e dr, where the energy per volume e depends on the density at each point (LDA), also on
its gradient (GGA), or also on a fraction of Hartree–Fock exchange (hybrid, such as B3LYP).
PureXC computes e and its derivatives point by point.

**`zk`.** Libxc's name for the energy per particle ε = e/ρ.
