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

Libxc itself is called only through Libxc.jl's `Libxc.Functional`, `evaluate` and `evaluate!`,
and only in the comparison tests (`PureXC/test/libxc/`) and the speed benchmark
(`PureXC/bench/`). Those are the only places where Libxc is installed. The test "Libxc is not a
dependency" checks that neither the package nor its main test setup names Libxc or Libxc_jll.
