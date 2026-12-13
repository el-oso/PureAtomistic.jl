# Thresholds and domain

At very small densities and gradients a functional is cut off or held constant, and at very
large ones PureXC stops with an error. PureXC applies the thresholds the way Libxc 7.0.0 does,
checked against Libxc's outputs, so the two agree down to the thresholds.

## Thresholds

Each functional follows its own threshold rule, the "PureXC rule" of its specification in
`PureXC/specs/`. Its thresholds are stored with the functional as a [`PureXC.Thresholds`](@ref):

- n_thr, the density threshold;
- σ_thr, the reported gradient threshold; its square σ_thr² is the smallest σ used;
- ε_ζ, the spin-polarization threshold.

A meta-GGA also has the τ threshold τ_thr, stored in the functional as `tau_threshold`. It is a
lower bound on τ, not squared.

| functional | n_thr | σ_thr | ε_ζ |
|---|---|---|---|
| `lda_x` | 1e-15 | (not used) | (not used) |
| `lda_c_pw`, `lda_c_pw_mod` | 1e-15 | (none) | 2.220446049250313e-16 |
| `pbe_x` | 1e-15 | 1.0000000000000027e-20 | (not used) |
| `pbe_c` | 1e-12 | 1.0000000000000021e-16 | 2.220446049250313e-16 |
| `lda_c_vwn`, `lda_c_vwn_rpa` | 1e-15 | (none) | 2.220446049250313e-16 |
| `lda_c_pz` | 1e-15 | (none) | 2.220446049250313e-16 |
| `b88_x` | 1e-15 | 1.0000000000000027e-20 | (not used) |
| `lyp_c` | 1e-14 | 2.1544346900318888e-19 | (not used) |
| `p86_c` | 1e-15 | 1.0000000000000027e-20 | 2.220446049250313e-16 |
| `mpw91_x` | 1e-15 | 1.0000000000000027e-20 | (not used) |
| `tpss_x` | 1e-15 | 1.0000000000000027e-20 | (not used) |
| `tpss_c` | 1e-15 | 1.0000000000000027e-20 | 2.220446049250313e-16 |
| `scan_c` | 1e-15 | 1.0000000000000027e-20 | 2.220446049250313e-16 |

For `tpss_x`, `tpss_c` and `scan_c`, τ_thr = 1e-20.

These are Libxc 7.0.0's default values, as its public interface reports them. For `Float32`
([`PureXC.default_thresholds`](@ref)), ε_ζ is `eps(Float32)`, and a density threshold or
smallest σ below `floatmin(Float32)` is raised to `floatmin(Float32)`. In `Float32` the smallest σ
of the TPSS functionals is `floatmin(Float32)` (σ_thr² = 1e-40 is subnormal), τ_thr is
`1.0f-20` and n_thr is `1.0f-15`.

ε_ζ must be at least `eps(T)` for the number type `T` of the thresholds. For a smaller ε_ζ, or
one that is not a number, `PureXC.Thresholds{T}` throws an `ArgumentError` that names the value
and the minimum. The LDA functionals that depend on ζ keep the smaller spin density at least
ε_ζ times the total density in their Taylor series, which keeps the series coefficients of
u± = 2n_σ/n in the normal number range near full polarization only for ε_ζ well above
`floatmin`. Every default ε_ζ meets the minimum.

Two rules hold for every functional:

- Where an input is raised to a minimum value, the derivatives are those at that minimum, not
  zero.
- Where a point is cut off, every output is exactly zero.

### `lda_x`

1. A total density n < n_thr gives zero energy and zero derivatives.
2. Otherwise each spin channel is separate: a channel with n_σ ≤ n_thr contributes zero to e and to
   every derivative; the other contributes −(3/4)(6/π)^(1/3)·n_σ^(4/3).
3. Restricted input is n_α = n_β = n/2, so rule 2 makes every output zero for n ≤ 2·n_thr.

### `lda_c_pw` and `lda_c_pw_mod`

1. A total density n < n_thr (strictly below) gives zero energy and zero derivatives.
2. Otherwise, polarized, each channel is raised to max(n_σ, n_thr) before r_s and ζ are formed.
   Every derivative is that of n_r·ε_c at the raised densities, with n_r the sum of the raised
   channels; the energy is e = n·ε_c with the caller's n, so that e/n is Libxc's zk.
3. 1 + ζ and 1 − ζ are formed from the raised channels as u₊ = 2n_α/n_r and u₋ = 2n_β/n_r, not
   from a rounded ζ. In f(ζ), a factor (1 ± ζ)^(4/3) with u± < ε_ζ (strictly below) is replaced
   by the constant ε_ζ^(4/3), and 1 − ζ⁴ is formed as (1 − ζ)(1 + ζ)(1 + ζ²). Libxc decides on
   the rounded ζ, so near the switch PureXC differs from it by design.

### `pbe_x`

1. A total density n < n_thr gives zero energy and zero derivatives.
2. Otherwise each spin channel is separate: a channel with n_σ ≤ n_thr contributes zero.
   Restricted, every output is zero for n ≤ 2·n_thr.
3. σ_σσ (restricted: σ) is raised to max(σ_σσ, σ_thr²); the minimum is the square of the
   reported threshold.

### `pbe_c`

1. A total density n < n_thr (strictly below) gives zero energy and zero derivatives. There is
   no per-channel cutoff: restricted input is cut off at n < n_thr.
2. Otherwise, polarized, each channel is raised to max(n_σ, n_thr) before r_s, ζ and φ are formed,
   with derivatives and energy as in rule 2 of `lda_c_pw`.
3. σ_σσ (restricted: σ) is raised to max(σ_σσ, σ_thr²).
4. In f(ζ) and φ(ζ), 1 ± ζ are u± of the raised channels, as in rule 3 of `lda_c_pw`, and a factor
   (1 ± ζ)^p with u± < ε_ζ (strictly below) is replaced by the constant ε_ζ^p.
5. Polarized, the total σαα + 2σαβ + σββ is raised to σ_thr². It falls below it only by rounding.
   This rule is PureXC's own and not checked against Libxc.

Libxc limits σαβ to ±(σαα + σββ)/2; PureXC does not, and throws instead for |σαβ| beyond
√σαα·√σββ·(1 + 8·eps).

### `lda_c_vwn` and `lda_c_vwn_rpa`

Rules 1 to 3 of `lda_c_pw`. In `lda_c_vwn` the factor 1 − ζ⁴ is formed as
(1 − ζ)(1 + ζ)(1 + ζ²) from u±; `lda_c_vwn_rpa` has no such factor.

### `b88_x`

Rules 1 to 3 of `pbe_x`. The σ derivatives at a raised σ are finite: the energy is a smooth
function of σ_σσ down to zero.

### `lyp_c`

1. A total density n < n_thr (strictly below) gives zero energy and zero derivatives. There is
   no per-channel cutoff, and restricted input is not raised.
2. Otherwise, polarized, each channel is raised to max(n_σ, n_thr), with derivatives and energy
   as in rule 2 of `lda_c_pw`.
3. σαα and σββ (restricted: σ) are raised to σ_thr² = 4.6415888336128007e-38; σαβ is used as
   given. The energy is affine in σ, so this changes the energy by at most |∂e/∂σ_σσ|·σ_thr²
   and no derivative. This rule is PureXC's own: Libxc's outputs do not show whether it applies
   a σ floor.

LYP has no factor (1 ± ζ)^p, so ε_ζ is stored and not used.

### `lda_c_pz`

Rules 1 to 3 of `lda_c_pw`, without the clause on 1 − ζ⁴, which PZ81 does not have, and:

4. The branch of the correlation energy, r_s ≥ 1 or r_s < 1, is chosen on r_s of the raised
   total density as formed in the evaluation's number type; the derivatives are those of the
   branch chosen.

### `p86_c`

1. A total density n < n_thr (strictly below) gives zero energy and zero derivatives. Restricted
   input is cut off at n < n_thr and is not raised.
2. Otherwise, polarized, each channel is raised to max(n_σ, n_thr) before r_s, ζ, 1 ± ζ and the
   powers of n are formed, with derivatives and energy as in rule 2 of `lda_c_pw`; this holds for
   the σ derivatives as well.
3. σ_σσ (restricted: σ) is raised to max(σ_σσ, σ_floor), with σ_floor = σ_thr·σ_thr formed in
   the number type: 1.0000000000000052e-40 in `Float64`. Libxc's floor is one `Float64` step
   above it, 1.0000000000000054e-40, so for σ between the two the results differ by about 1e-16
   relative.
4. In f(ζ) of `lda_c_pz` and in d(ζ), 1 ± ζ are u± of the raised channels, and a factor
   (1 ± ζ)^p with u± < ε_ζ (strictly below) is replaced by the constant ε_ζ^p.
5. Polarized, the total σαα + 2σαβ + σββ is raised to σ_floor. The total is zero when
   ∇ρα = −∇ρβ, where the second σ derivative is infinite; Libxc returns −Inf there for
   `v2sigma2`, PureXC the finite value at σ_floor. This rule is PureXC's own and not checked
   against Libxc.

The local part of P86 is PZ81 correlation (`lda_c_pz`).

### `mpw91_x`

Rules 1 to 3 of `pbe_x`. The energy does not depend on σαβ, but σαβ is still checked against
√σαα·√σββ·(1 + 8·eps). ε_ζ is stored and not used.

### `tpss_x`

Rules 1 and 2 of `pbe_x`, then:

3. σ_σσ (restricted: σ) is raised to max(σ_σσ, σ_thr²) and τ_σ (restricted: τ) to
   max(τ_σ, τ_thr). The minimum of τ is τ_thr itself, not its square.
4. σ_σσ is then lowered to min(σ_σσ, 8·n_σ·τ_σ) with the values of rule 3 (restricted:
   min(σ, 8nτ)), which keeps z = σ/(8nτ) at most 1. The `Float32` σ floor is never undone by this
   cap, since 8·n_thr·τ_thr is above `floatmin(Float32)`.
5. Every derivative is the partial derivative at the values after rules 3 and 4. At a lowered σ,
   ∂e/∂σ is the partial at 8nτ, not zero, and ∂e/∂τ has no contribution through the cap.

ε_ζ is stored and not used. τ below the von Weizsäcker value σ/(8n) is not an error: rule 4
handles it.

### `tpss_c`

1. A total density n < n_thr (strictly below) gives zero energy and zero derivatives. There is no
   per-channel cutoff: restricted input is cut off at n < n_thr.
2. Polarized, each channel is raised to max(n_σ, n_thr), with derivatives and energy as in rule 2
   of `pbe_c`.
3. σ_σσ (restricted: σ) is raised to max(σ_σσ, σ_thr²) and τ_σ (restricted: τ) to
   max(τ_σ, τ_thr), τ_thr not squared.
4. σ_σσ is lowered to min(σ_σσ, 8·n_σ·τ_σ) with the values of rules 2 and 3 (restricted:
   min(σ, 8nτ)).
5. If rule 4 lowered σαα or σββ, σαβ is multiplied by √(σ'αα/σαα)·√(σ'ββ/σββ), where the primes
   mark the values after rule 4. Each gradient is shortened with its direction kept, so that
   σαβ² ≤ σαα·σββ still holds. This rule is PureXC's own; Libxc clamps σαβ instead.
6. The total σαα + 2σαβ + σββ is raised to σ_thr².
7. A factor (1 ± ζ)^p of the PBE correlation with u± < ε_ζ is replaced by ε_ζ^p, as in rule 4 of
   `pbe_c`. With n_thr = 1e-15 a raised channel has u below ε_ζ for a total density above
   2·n_thr/ε_ζ ≈ 9.0072 in `Float64` (1.6777e-8 in `Float32`), and the derivatives with respect
   to that channel jump there. Libxc switches elsewhere, at n_α = 16.
8. ε_σ, the PBE correlation per electron of a single fully polarized channel, is evaluated at
   ζ = 1 exactly, φ = 2^(−1/3), with no ε_ζ replacement. Libxc replaces 1 − ζ by ε_ζ there, so the two
   differ at every point, by at most 6.5e-11 in `zk`, 4.2e-11 in `vrho`, 7.3e-11 in `vsigma` and
   1.7e-7 in `vtau` relative on the restricted grid.
9. A channel whose density the caller gave at or below n_thr (restricted: n at or below 2·n_thr)
   has ε̃_σ = ε_c^PBE, so its term is zero.
10. z = σ_tot/(8nτ) is used as computed and is not capped at 1; after rules 4 and 5 it is at most
    1 up to rounding. Libxc caps z.
11. Every derivative is the partial derivative at the values after rules 2 to 6.

In `Float32` ε_ζ is `eps(Float32)`, and the thresholds are those above.

### Sums

An [`XC`](@ref) has no thresholds of its own: it applies the rule of each term to that term, and
checks its inputs against every term.

## Domain limits

Above these limits the outputs lose their accuracy, so the functionals throw an `ArgumentError`
there. Each limit is a power of two: the largest at which every output of that derivative order
is within its test bound against the 256-bit `BigFloat` value. The table names the internal
function that holds each limit; its documentation in the source gives the measurement. Orders
above 10 are not measured.

| limit | Float64 (and other types) | Float32 |
|---|---|---|
| total density of an LDA, `_lda_density_max` | 2^767 at orders 0 to 6; 2^731, 2^679, 2^627, 2^575 at orders 7 to 10 | 2^95 |
| total density of a GGA, `_gga_density_max` | 2^381 | 2^45 |
| s² of `pbe_x`, per channel, `_pbe_x_s2_max` | 2^1023 | 2^127 |
| s² of `mpw91_x`, per channel, `_mpw91_x_s2_max` | 2^1023 | 2^127 |
| s² of `b88_x`, per channel, `_b88_x_s2_max` | 2^1018, 2^684, 2^408, 2^289, 2^223, 2^181, 2^153, 2^131, 2^115, 2^102, 2^92 at orders 0 to 10 | 2^122, 2^85, 2^48 at orders 0 to 2; 2^127 at 3 to 7; 2^116, 2^103, 2^92 at 8 to 10 |
| s² of `lyp_c`, each σ component at the total density, `_lyp_c_s2_max` | 2^452, 2^444, 2^440, 2^756, 2^1015, 2^996, 2^972, 2^952, 2^932, 2^908, 2^888 at orders 0 to 10 | 2^123, 2^122, 2^121 at orders 0 to 2; 2^127 at 3 to 10 |
| t² of `pbe_c`, `_pbe_c_t2_max` | 2^131 | 2^19 at orders 0 to 3; 2^127 at 4 and 5; 2^17, 2^17, 2^16, 2^14, 2^13 at 6 to 10 |

For the LDA, 2^767 is ⌊3e/4⌋ with e = exponent(floatmax), where n^(4/3) of `lda_x` overflows;
the decrease from order 7 comes from PW92 near full polarization. `BigFloat` and the other types
use the `Float64` values. `lda_c_vwn`, `lda_c_vwn_rpa` and `lda_c_pz` take the LDA density
limit, `b88_x`, `lyp_c` and `mpw91_x` the GGA density limit as well as their s² limit, and
`p86_c` the GGA density limit with no limit on σ.

`tpss_c` takes the GGA density limit only. `tpss_x` takes it too, and limits s² of each channel
at the density above n_thr (`_tpss_x_s2_max`), by derivative order k:

| k | 0, 1 | 2 to 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|
| Float64 (and other types) | 2^1020 | 2^60 | 2^28 | 2^24 | 2^20 | 2^16 | 2^12 |
| Float32 | 2^124 | 2^124 | 2^20 | 2^20 | 2^16 | 2^12 | 2^8 |

