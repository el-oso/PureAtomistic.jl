# Fermi.jl vs oracle: the water RHF gap

Case: RHF water (Å: O 0 0 0.1173; H 0 ±0.7572 −0.4692), oracle `quantum_engine` at be9ed6b,
Fermi.jl 0.5.0 / GaussianBasis 0.5.1 / libcint_jll 6.1.2+1, Julia 1.13.4, arm64 macOS.

| basis | Fermi − oracle |
|---|---|
| STO-3G | −6.9e-10 Ha |
| 6-31G | +6.6e-9 Ha |

## Cause

The oracle's Boys function is inaccurate for 15 ≤ t ≤ 60, and the error reaches the total energy
through the nuclear-attraction integrals. In that range `src/integrals/boys.rs` runs the downward
recurrence `F_{m−1} = (2t F_m + e^{−t})/(2m − 1)` from `F = 0` at
`n_start = max(n + ⌊t⌋ + 45, 50)`. That start is too low once t is large: the truncation error
is amplified by about `(2t)^N/(2N − 1)!!` on the way down. Relative error of the oracle's
`boys(m, t)`, compared with a 256-bit BigFloat downward recurrence started at order m + 600:

| t | m = 0 | m = 1 | m = 2 |
|---|---|---|---|
| 15 | +3e-16 | +3e-16 | +3e-16 |
| 30 | −2.4e-12 | −9.2e-13 | −3.5e-13 |
| 40 | −2.8e-10 | −1.3e-10 | −5.9e-11 |
| 50 | −7.0e-9 | −3.6e-9 | −1.8e-9 |
| 59.9 | −1.2e-7 | −6.5e-8 | −3.6e-8 |

QuantumEngine's `boys!` is within 1.1e-16 of the same reference at every one of these points.

## Measurements

All of these were run with QuantumEngine step-03 code (`PureAtomistic.jl-qe-03`, commit b28ca35),
using a dense RHF with DIIS (|ΔE| < 1e-13), with screening off. The scripts were run from the
scratch directory and are not kept in the repository. They were `step1.jl`, `step1b.jl`,
`step2.jl`, `step2b.jl`, `step2c.jl`, `step2d.jl` and `step2e.jl`.

1. **Units: ruled out.** Molecules.jl (used by Fermi and GaussianBasis) takes `a_0` from
   PhysicalConstants.CODATA2018, which gives `bohr_to_angstrom == 0.529177210903`. That is
   bit-identical to the oracle (`system/units.rs:7`) and to QuantumEngine (`Units.jl`).
   GaussianBasis's `ang2bohr = 1.8897261246257702` is `1/0.529177210903` to the last bit. The
   nuclear repulsion is 9.189533762639686 in Molecules, 9.189533762639685 in BigFloat, and
   9.18953376264 for the oracle (`Total Energy` − `SCF converged … E`, 1e-12 capture).
   Rerunning Fermi with the geometry given in bohr (converted with the oracle's constant)
   gives −75.983974465725. That is +2.8e-14 from the Å run, so the gap stays at +6.6e-9.
2. **Integrals: the cause.**
   - QuantumEngine with the accurate `boys!` gives −74.963023162867 (STO-3G) and
     −75.983974465725 (6-31G). Fermi minus this is +1.8e-13 and −1.7e-13.
   - QuantumEngine with the oracle's Boys algorithm applied at the oracle's call sites gives
     −74.963023162178 and −75.983974472323. Capture minus this emulation is −4.1e-13 and
     +9.7e-13. The emulated call sites are:
     - nuclear attraction calls `boys(m, t)` once per order, so `n_start` uses `n = m`
       (`nuclear_attraction.rs:58`);
     - an ssss ERI uses `boys0`, the erf closed form, with no recurrence (`eri_ssss.rs`);
     - a psss ERI calls `boys(0,t)` and `boys(1,t)` (`eri_vrr.rs`);
     - a general McMurchie–Davidson ERI calls `boys_table(l_total, t)` (`eri_general_md.rs:92`).
   - The emulated oracle Boys function changes the energy by +6.89e-10 (STO-3G) and −6.60e-9
     (6-31G). Using it in V alone (S, T and the ERIs accurate) gives +6.89e-10 and −6.58e-9, so
     the error is almost entirely in the nuclear attraction.
   - Branch attribution (6-31G): the oracle formula was put into one t range at a time, at a
     fixed density, with `boys!` everywhere else. The 15 ≤ t ≤ 60 branch gives the whole change.
     The t < 1e-10, upward (t < 15) and asymptotic (t > 60) branches give 0.0 at energy
     precision.
   - erf is irrelevant: QuantumEngine's Cody erf, openlibm's msun erf (via `ccall`), and F_0
     shifted by ±1 and ±2 ulp all give the same energy to 1e-12.
   - **Trap for R1b.** Feeding the oracle algorithm with `nmax = L` to every integral, as
     `test/reference/oracle_boys.jl` does when passed directly to `OneElectronWorkspace` and
     `MDEngine`, gives −7.573e-9 instead of −6.598e-9 for 6-31G. That leaves 9.8e-10 against
     the capture, just under the 1e-9 tolerance. The per-order `n_start` of the nuclear
     attraction and the `boys0` path of the ssss ERIs must be reproduced to match the capture
     to 1e-12.
3. **Other.**
   - GaussianBasis does not renormalize contracted AOs: its diag(S) − 1 is up to 6.6e-10
     (6-31G). This rescales AOs and leaves the energy unchanged.
   - After rescaling GaussianBasis's AOs to unit norm, its S, T, V and (μν|λσ) match
     QuantumEngine's to rounding: relative Σx² differences ≤ 1.1e-15, and eigenvalues within
     8e-14.
   - SCF convergence is not a factor. Fermi's last step had ΔE 7e-14. The oracle's 1e-10 and
     1e-12 captures agree to 1e-12. The dense SCF here agrees with Fermi to 2e-13.

## Which energy is more accurate

Fermi.jl's. Two independent integral codes agree to within 2e-13 Ha on both bases:
- libcint, through GaussianBasis;
- QuantumEngine's McMurchie–Davidson code with a Boys function checked against BigFloat.

The oracle's departure from them is reproduced to 1e-12 by putting its Boys algorithm at its
call sites. That algorithm's error was measured directly against BigFloat (up to 1.2e-7
relative at t → 60). The oracle's water RHF energies are wrong by +6.9e-10 Ha (STO-3G) and
−6.6e-9 Ha (6-31G). This is an oracle defect in the sense of `docs/src/parity.md`.
