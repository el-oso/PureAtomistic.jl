# Two-room process

PureXC contains no code from Libxc. PureXC is under the MIT license and Libxc, the reference its
tests compare with, is under the MPL-2.0 license. To keep the two apart, every functional passes
through two separate rooms, and the record of both is kept in the repository under
`PureXC/specs/`.

**Room 1, the specification writer**, reads the published papers first, then Libxc's public
documentation, its public interface and its outputs. Libxc's source is opened only for what
those leave open: which variant of a formula is used, a misprint, a constant the papers round,
how a threshold is applied. Every fact taken from Libxc is marked "checked against Libxc". A
specification holds facts only, equations and numbers, never code. There is one per functional,
`PureXC/specs/<family>/<libxc_id>.md`, with these parts:

1. identifier, family, kind, spin cases;
2. references (DOI, equation numbers);
3. variables and units;
4. equations, each with its paper and equation number;
5. constants, each with its value, its source, and "paper" or "checked against Libxc";
6. building blocks (other specifications);
7. domain, thresholds and limits, with the functional's PureXC threshold rule;
8. known misprints or ambiguities, and how each is resolved;
9. the Libxc identifier used in the tests and the parameter values Libxc's public interface
   reports.

**Room 2, the implementer and the reviewer**, read the specifications, the papers and the
repository. They never read Libxc's C or Maple source, any file of the Julia packages `Libxc`
and `Libxc_jll`, or any page that shows Libxc source. The reviewer works under the same
restriction as the implementer and checks the code against the specification.

The instructions for the three roles are `PureXC/specs/prompts/spec_writer.md`,
`implementer.md` and `reviewer.md`. Specifications of the functionals:

| functional | specification |
|---|---|
| `lda_x` | `PureXC/specs/lda/lda_x.md` |
| `lda_c_pw` | `PureXC/specs/lda/lda_c_pw.md` |
| `lda_c_pw_mod` | `PureXC/specs/lda/lda_c_pw_mod.md` |
| `pbe_x` | `PureXC/specs/gga/gga_x_pbe.md` |
| `pbe_c` | `PureXC/specs/gga/gga_c_pbe.md` |
| `lda_c_vwn` | `PureXC/specs/lda/lda_c_vwn.md` |
| `lda_c_vwn_rpa` | `PureXC/specs/lda/lda_c_vwn_rpa.md` |
| `lda_c_pz` | `PureXC/specs/lda/lda_c_pz.md` |
| `b88_x` | `PureXC/specs/gga/gga_x_b88.md` |
| `mpw91_x` | `PureXC/specs/gga/gga_x_mpw91.md` |
| `lyp_c` | `PureXC/specs/gga/gga_c_lyp.md` |
| `p86_c` | `PureXC/specs/gga/gga_c_p86.md` |
| `b3lyp` | `PureXC/specs/hyb/hyb_gga_xc_b3lyp.md` |
| `b2plyp` | `PureXC/specs/hyb/hyb_gga_xc_b2plyp.md` |
| `dsd_pbep86` | `PureXC/specs/hyb/hyb_gga_xc_dsd_pbep86.md` |
| `mpw2plyp` | `PureXC/specs/hyb/hyb_gga_xc_mpw2plyp.md` |
| `tpss_x` | `PureXC/specs/mgga/mgga_x_tpss.md` |
| `tpss_c` | `PureXC/specs/mgga/mgga_c_tpss.md` |
| `scan_x` | `PureXC/specs/mgga/mgga_x_scan.md` |
| `scan_c` | `PureXC/specs/mgga/mgga_c_scan.md` |

`PureXC/specs/notes/zk-normalization.md` states how the energy per particle zk = e/n is formed
with the caller's n.

## What the specifications of PZ81, P86, mPW91 and the double hybrids leave open

1. The primary papers of P86 and its erratum, of mPW91 (Adamo and Barone 1998), of B2PLYP
   (Grimme 2006), of mPW2PLYP (Schwabe and Grimme 2006) and the 2013 paper of Kozuch and Martin
   were not read. The formulas of P86 and mPW91 rest on secondary sources and on Libxc's outputs,
   which they reproduce at orders 0 to 2 to 1.4e-12 (P86) and, for mPW91, to 7.4e-14 restricted,
   2.7e-13 polarized with |ζ| ≤ 0.95 and 9.3e-9 at |ζ| = 1 − 1e-6, where Libxc's own error in
   the weak channel dominates (`v2sigma2` at the σ floor apart, item 7). Code comments cite
   the specifications' equation labels, not equation numbers of the unread papers.
2. The correlation of mPW2PLYP is LYP, a decision of its specification from the name, the
   abstract and a later paper; no text read states it.
3. The default of `dsd_pbep86` is set B (exact exchange 0.70). The `dsd-pbep86` of the Rust
   `quantum_engine` program uses 0.68, the exact exchange of set A, which
   `dsd_pbep86(; DSD_PBEP86_SET_A...)` gives.
4. P86's σ floor σ_thr·σ_thr is 1.0000000000000052e-40 in PureXC and 1.0000000000000054e-40 in
   Libxc; the two differ only for σ between them, by about 1e-16 relative. Tests at Libxc's
   floor values compare within a relative bound, not for equality.
5. P86 rule 5 (the polarized σ total raised to the floor) is PureXC's own; Libxc gives
   `v2sigma2` = −Inf at a zero total.
6. The ε_ζ band of PZ81 and P86 (where u± lies near ε_ζ) is checked by the specification writer
   only at the measured points.
7. For mPW91 `v2sigma2` at x_σ < 1e-11, Libxc departs from the formula (by up to 1.8e-3 at
   x_σ ≈ 1e-14, and at the σ floor by 6.2e-5 at n = 1, 7.4e-4 at n = 1e-3 and 4.6e-6 at
   n = 1e3), for a reason not settled. PureXC follows the formula,
   and these entries are compared with the `BigFloat` value, not with Libxc.
8. mPW91 in `Float32` at the σ floor: `mpw91_x(Float32)` evaluates orders 0 and 1 in `Float32`
   and orders from 2 in `Float64`, rounded once, so no `Float32` point is excluded.
9. P86 in `Float32` evaluates orders 0 and 1 in `Float32`; at order 2 an entry is far outside
   its bound in pure `Float32` (`_float32_max_order` in `PureXC/src/gga/p86_c.jl` states the
   measurement), so orders from 2 are evaluated in `Float64`.
10. The Rust `quantum_engine` program weights the semilocal correlation of `b2plyp`,
    `dsd-pbep86` and `mpw2plyp` by 1, and its `mpw2plyp` uses B88 exchange. PureXC follows the
    specifications; the program's values are information and never test targets.
11. The zk normalization of `PureXC/specs/notes/zk-normalization.md` is measured for three
    exchange functionals only. The comparison with Libxc leaves out the points where a channel is
    at or below its threshold, where the normalization matters, so no comparison of the other
    functionals depends on it.

## What the specifications of `tpss_x` and `tpss_c` state

1. Both specifications give the inputs (ρ, σ, τ) with the τ convention of
   [Outputs and layout](outputs.md), checked against Libxc's outputs.
2. `tpss_x` has no misprint to resolve; its formulas reproduce Libxc's reference rows to 3.3e-16
   in `zk`.
3. The specification of `tpss_c` did not read the detailed construction paper (Perdew, Tao,
   Staroverov and Scuseria, J. Chem. Phys. 120, 6898, 2004); a refinement stated only there is
   not reflected. Its formulas reproduce Libxc's outputs to the agreement its section 9 records.
4. Rule 5 (the rescaling of σαβ after the cap) and rule 8 (ε_σ at ζ = 1 exactly) of `tpss_c` are
   PureXC's choices and differ from Libxc, rule 5 by up to 2e-3 where τ_σ is below τ^W_σ and σαβ
   is near its bound, rule 8 at every point (see [Thresholds and domain](thresholds.md)). The
   comparison with Libxc therefore uses the exact evaluation of PureXC's equations where Libxc's
   own error or its ε_σ makes the difference (see [Accuracy and speed](accuracy.md)).
5. Libxc caps z at 1, so at z = 1 and at every point the cap lowers, its derivatives depend on the
   last bit of its z. PureXC does not cap z in `tpss_c`, and the comparison with Libxc uses only
   points with τ above τ^W.
6. In `Float32`, an entry whose exact value exceeds `floatmax(Float32)` is an infinity of its
   sign, as in the other functionals. Whether an intermediate overflows where every exact output
   is in range is not covered by the specifications; `_float32_max_order` of both functionals is 0.

## What the specifications of `scan_x` and `scan_c` state

1. Both give the inputs (ρ, σ, τ) with the τ convention of [Outputs and layout](outputs.md),
   checked against Libxc's outputs. Their equations are taken from the arXiv manuscript of Sun,
   Ruzsinszky and Perdew; a comparison with the printed letter is not made.
2. `scan_x` keeps |b₄| as printed in the paper's equation (7), which differs from b₄ only for a k₁
   that makes b₄ negative, and takes f = 0 at α = 1, where the paper leaves f to the step
   functions.
3. `scan_c` uses G = 2.363, as Libxc's polarized outputs do (to 6.2e-15 in `zk`), not the 2.3631
   that two papers print (1.1e-5 in `zk`); where 2.363 comes from is not checked. Its β(r_s) uses
   0.06672455060314922 and its χ_∞ the rounded 0.066725, γ is (1 − ln 2)/π², and ε_c^LSDA1 is
   `lda_c_pw_mod`, all as Libxc's outputs require.
4. The cutoff of the switching function at q = 200 (85 in `Float32`), the tails of g_x and the two
   exponential terms of `scan_x` are PureXC's rules, not Libxc's. Libxc cuts the switching
   function off at machine epsilon, so between the two cutoffs Libxc discards derivatives of
   order 4 and higher that are as large as 1e-3 (its vtau of `scan_c` there is exactly zero).
   Points in that band where Libxc's error exceeds 1e-6 are compared with the exact value and
   counted separately from the known differences (`SWITCH`).
5. Rule 6 of `scan_c` (the rescaling of σαβ after the cap) is PureXC's choice, the same as rule 5
   of `tpss_c`, and differs from Libxc's clamp wherever the cap acts with σαβ ≠ 0, by up to
   2.3e-2 in `zk` where Libxc's clamp makes α negative. Where a spin channel is empty or nearly
   empty (n_β/n below about 1e-10, and every fully polarized point above n of about 1e-5),
   Libxc's derivatives with respect to that channel are not those of one energy, and those points
   are compared with the exact value, not with Libxc.
6. The specifications do not check whether PureTaylor reaches the product 0 × Inf that the tail of
   g_x guards against, whether an intermediate overflows in `Float32` where every exact output is
   in range (measured instead: `_float32_max_order` is 1 for `scan_x`, and `scan_c` is evaluated
   in `Float64` at every order), the exact form of Libxc's ζ threshold in `scan_c`, the raise of
   σ_tot to σ_thr² (rule 8 of its specification, a PureXC rule), or how much the derivatives of
   f amplify a relative error of α near α = 1 (the `Float32` bounds state it as a cause).

Libxc itself is called only through Libxc.jl's `Libxc.Functional`, `evaluate` and `evaluate!`,
and only in the comparison tests (`PureXC/test/libxc/`) and the speed benchmark
(`PureXC/bench/`). Those are the only places where Libxc is installed. The test "Libxc is not a
dependency" checks that neither the package nor its main test setup names Libxc or Libxc_jll.
