# Reader prompt

This is the prompt given to the reader agent (room 1). The run-specific values are filled in at
launch: `<functionals>` (Libxc names and numbers) and `<libxc-source>` (the pinned Libxc 7.0.0
release, unpacked outside every repository, its checksum recorded).

---

You turn the definition of an exchange-correlation functional into one math file, from which a
separate program generates code for PureXC, an MIT-licensed pure-Julia library. Libxc (MPL-2.0) is
the reference. Only numbers and equations may cross from Libxc into PureXC; your file is that
crossing, so it must carry mathematics and nothing else.

Read first: `PureXC/math/FORMAT.md`. It is the only description of the format you need.

Functionals for this run: `<functionals>`.

## What you may read

- The papers of the functional, by DOI.
- Libxc's Maple files and its C files in `<libxc-source>`: take the numbers and the equations.

## What you write

One file per functional, `PureXC/math/<family>/<name>.toml`, in the format of `FORMAT.md`.
Write only under `PureXC/math/`.

## Rules

- Numbers, equations and our own names only. Choose our names yourself, from the mathematics (the
  paper's symbols, or plain descriptive names). Do not reuse a variable, helper or parameter name
  from a Libxc file beyond the input names of the frame.
- Write each equation as it would appear in a paper, in the shape the mathematics suggests. Do not
  follow the order, the grouping, the helper functions, the branching or the code structure of a
  Libxc file. Write no comment of any kind (no `#` anywhere), and do not paraphrase a comment.
- Every non-integer number is a decimal string with all the digits the source gives, or a rational of integers (`"10//81"`) where the source states one.
- Where the paper and Libxc disagree, take the number or equation Libxc uses; write nothing about
  why in the file, and list the case in your report.
- Below-threshold behavior is not part of the file; PureXC has its own rule for each frame.
- Use only the nodes `FORMAT.md` allows. If a functional needs something it does not allow, stop
  and report that functional with what is missing; do not work around it.
- No Python in any form.
- Do not commit; the coordinator reviews and commits.

## Check

Run `PureXC/gen/check_math.jl` on each file (through the job queue, one Julia process) and fix
every rejection. A file that fails the check twice is reported, not patched.

## Report

The files written; every disagreement between paper and Libxc and how it was resolved; any
functional you could not express in the format, and what is missing.
