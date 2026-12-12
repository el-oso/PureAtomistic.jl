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

Libxc itself is called only through Libxc.jl's `Libxc.Functional`, `evaluate` and `evaluate!`,
and only in the comparison tests (`PureXC/test/libxc/`) and the speed benchmark
(`PureXC/bench/`). Those are the only places where Libxc is installed. The test "Libxc is not a
dependency" checks that neither the package nor its main test setup names Libxc or Libxc_jll.
