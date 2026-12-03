# Zero `@strict_exempt` in QuantumEngine and PureXC Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Remove every `@strict_exempt` from `QuantumEngine/src`, `QuantumEngine/ext` and `PureXC/src` by fixing the code each one hides, under the two-line policy `@strict_policy (:typestable, :noboxing)` then `@strict_policy :noalloc only = r"!$"`.

**Architecture:**
- The policy flip alone removes every exemption that names only `:noalloc` on a name without `!` (PureXC 2, QuantumEngine 203). The rest each get a fix: basis paths without `pkgdir`/`abspath` (Basis), `msg::String` error messages (Errors), a `Solvent` data record with a shipped table (Input), an own type-stable JSON scanner in `IO` shared by Input and Basis (JSON.jl leaves `[deps]`), the dictionary reader as it stands (if the probe clears it), and a typed YAML mapping constructor (extension).
- Every task leaves the full suite green: an exemption whose fix has not landed yet stays, narrowed to the guarantees still checked on its name.
- Two worktrees: PureXC work happens on branch `purexc-blyp` (worktree `PureAtomistic.jl-purexc`), QuantumEngine work on `qe-basis` (worktree `PureAtomistic.jl-qe`). Paths below are relative to the worktree the task names.

**Tech Stack:** Julia 1.13; StrictMode 0.5.22 / StrictModeTest 0.5.21 (`@strict_policy ... only = r"!$"`, `test_compiled`, `audit`, `test_signatures`, `test_exemptions`); Parsers 3 (already a dependency); YAML.jl 0.4.18 (weak dependency); TestItems, TrimCheck, OffsetArrays, Aqua, ExplicitImports.

**Spec:** `.superpowers/sdd/2026-11-28-qe-zero-exempt/design.md` (StrictMode facts §1, one row per exemption §2, task breakdown §3) and `.superpowers/sdd/2026-11-28-qe-zero-exempt/decisions.md` (the user's binding decisions, which override design.md where they differ: 4.1 solvent, 4.4 and 4.5 probe-first stops), with `solvent-advice.md` (the adopted solvent design, as amended by decisions.md) and `probe-strictmode.jl` beside them. These files are git-ignored (`.superpowers/`); the coordinator hands them to each implementer and reviewer with this plan. The oracle source (`quantum_engine/src/solvation/smd.rs`) is read for the solvent values only; Libxc is never read.

**Preconditions.** QuantumEngine at `qe-basis` `64152d8` or later; PureXC at `purexc-blyp` at the commit where the PureXC accuracy workflow finished (its final review done), with `git status` in the `purexc` worktree showing no modified tracked files. If it shows any, STOP and report: the workflow is still running. Nothing in this plan pushes.

---

## Global Constraints

Every task's requirements include these.

- **Zero exemptions.** At the end, `grep -rn "@strict_exempt" QuantumEngine/src QuantumEngine/ext PureXC/src` prints nothing. No exemption is added by any task; one is only narrowed (Task 2) or deleted. A policy-level `exempt = ...` on `@strict_policy` is an exemption too and is not used.
- **Policy.** Every module (and the extension `QuantumEngineYAMLExt`) ends with exactly these three lines:
  ```julia
  # Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
  @strict_policy (:typestable, :noboxing)
  @strict_policy :noalloc only = r"!$"
  ```
- **`!` functions.** Never remove or add a `!` to change which guarantees apply. A `!` function that cannot stop allocating is a STOP: report it to the user, name untouched. A `!` method may disappear only because the type or method it serves is deleted.
- **Probe-gated work.** A task whose prerequisite is a probe verdict starts only when Task 0's recorded verdict is the one the task names; otherwise it does nothing but STOP and report the verdict.
- **No Python** in any form. **No `_jll` packages and no artifacts** (the item "core closure is binary-free" checks it). **No `@inbounds`. No fast-math** (`@fastmath`, `-ffast-math`, `-Ofast`).
- **Tolerances.** Never raise a tolerance to make a test pass. Use `==`/`===` where the value is exact by construction.
- **Generic indexing.** Code annotated `AbstractArray`/`AbstractVector` iterates `eachindex`/`axes`, or declares `Base.require_one_based_indexing`. Tests run entry points that take arrays on `OffsetArray` and `view` inputs.
- **Comments, docstrings and commit messages** state what is true of the code now: no history, no plan, task or probe references, no "formerly".
- **Error messages (QuantumEngine).** `ArgumentError`s carry their module prefix (`units:`, `system:`, `io:`, `molden:`, and from Task 5 `input:`); file readers throw `InputError`/`BasisError` as AGENTS.md line 16 says. Every message pinned by an existing `@test_throws` keeps its exact text unless a step below gives the new text.
- **Name trap.** Inside `QuantumEngine` the name `IO` is the submodule: stream arguments are `Base.IO`; tests write `using QuantumEngine.IO: a, b` or `QuantumEngine.IO.x`, never a bare `using QuantumEngine.IO`.
- **Run commands.** Tests always run with every bounds check on.
  - QuantumEngine full suite: `julia --check-bounds=yes --project=QuantumEngine -e 'using Pkg; Pkg.test()'`.
  - QuantumEngine one file: prefix with `QUANTUMENGINE_ONLY=<stem>` (`<stem>` = test file name without `.jl`, exact match).
  - PureXC full suite: `julia --check-bounds=yes --project=PureXC -e 'using Pkg; Pkg.test()'` (in the `purexc` worktree).
  - Coverage (Tasks 5 and 6): `julia --check-bounds=yes --project=QuantumEngine -e 'using Pkg; Pkg.test(coverage = true)'`, then `julia --project=QuantumEngine/test/coverage QuantumEngine/test/coverage/check.jl` and the same with `--root ext --thresholds thresholds_ext.toml`.
  - Julia runs in the foreground with at most 4 threads.
- **Formatting.** Run `runic -i <each file the task changed>` before every commit. Never run runic over a whole package.
- **Commits.** Commit by path (`git add <paths>`; never `git add -A`/`.`). Use the repository's git identity. Subject ≤ 72 characters (aim for 50); body for a reader with only the repository. The final paragraph holds only the trailers:
  ```
  Assisted-by: Claude <model> <noreply@anthropic.com>
  Claude-Session: https://claude.ai/code/session_01RQSsNoFXiFYHwrpkUu89m4
  ```
  with `<model>` the executing model's name and version.
- **No machine names or local absolute paths** in tracked files or commit messages.
- **StrictMode log.** Each StrictMode/StrictModeTest finding that changes code or rules out a design, and each false finding that costs time, gets one row in `docs/strictmode-log.md` (columns: Date, Package, Check, Finding, Outcome, Commit, Measured effect or "not measured") in the commit that acts on it. A commit cannot cite its own hash, so the `Commit` cell holds the commit's subject in backticks. The row is written in the worktree of the task.
- **ExplicitImports.** A module left with no `@strict_exempt` imports `using StrictMode: @strict_policy` only, in the same commit.
- **Shared AGENTS.md.** Each task edits only the AGENTS.md sentences it names. Never push.

## Review Focus

1. **JSON strings from real files**: `\uXXXX` escapes, surrogate pairs and non-ASCII UTF-8 must decode exactly; a lone surrogate must fail, not produce invalid UTF-8. Pinned in Task 6 ("json scanner: strings").
2. **Deeply nested JSON**: 100 000 `[` must give a `JSONSyntaxError`, not a stack overflow. Pinned in Task 6 ("json scanner: errors").
3. **Int64 boundary in JSON**: `9223372036854775807` and `-9223372036854775808` are `JSONInt`; one past either is `JSONBigInt`. Pinned in Task 6 ("json scanner: numbers").
4. **A solvent file written on Windows** (CRLF line ends) must read the same as LF. Pinned in Task 5 ("solvents: parse_solvents").
5. **A solvent table passed as a `view` or an `OffsetVector`**: the view works; the OffsetVector fails fast, because 0 is the "unknown" index. Pinned in Task 5 ("solvents: lookup").

---

### Task 0: Run the StrictMode probe and record its verdicts

**Files:**
- Create (git-ignored): `.superpowers/sdd/2026-11-28-qe-zero-exempt/probe-results.txt`

**Interfaces:**
- Produces: a verdict per probe function, `PASS` or `FAIL` for `:typestable`, `:noboxing` and `:noalloc` (from the `PROOF` lines), plus every `SCAN FAIL` line. A function "passes G" only if its `PROOF ... G => PASS` line says so and no `SCAN FAIL G` line names it.

- [ ] **Step 1: Confirm the machine is free.** Ask the coordinator; the probe takes 2 to 4 minutes on one thread.
- [ ] **Step 2: Run** (in the `qe` worktree):
  ```bash
  cd QuantumEngine && julia -t 1 --startup-file=no --project=test \
      ../.superpowers/sdd/2026-11-28-qe-zero-exempt/probe-strictmode.jl \
      > ../.superpowers/sdd/2026-11-28-qe-zero-exempt/probe-results.txt 2>&1
  ```
  Expected: exit 0; the file ends with `SCAN noalloc pass=... fail=...`. A load or analysis error is a STOP.
- [ ] **Step 3: Report** to the coordinator this table, filled from the file:

  | Gate | Functions | Verdict needed to proceed |
  |---|---|---|
  | Task 3 | `f_const`, `f_pwd`, `f_isabs`, `f_join2`, `f_isfile` | all pass `:typestable` and `:noboxing` |
  | Task 3 variant | `f_abspath` | if it passes `:typestable` and `:noboxing`, Task 3 keeps `abspath` |
  | Task 4 | `f_eager`, `f_eager_sub`, `f_repr` | all pass `:typestable` and `:noboxing` |
  | Task 7 (decision 4.4) | `node_generic` | passes `:typestable` and `:noboxing` |
  | Task 8 (decision 4.5) | `f_yaml_load`, `f_construct`, `yaml_map_build` | all pass `:typestable` and `:noboxing` |
  | information | `f_pkgdir`, `f_normpath`, `f_joinpwd`, `f_parts`, `f_strlazy`, `f_sym`, `f_sym_sentinel`, `node_dict`, `yaml_map_keys`, JSON rows | recorded only |

  No commit.

---

### Task 1: PureXC — two-line policy, zero exemptions

Worktree: `purexc` (branch `purexc-blyp`).

**Files:**
- Modify: `PureXC/src/PureXC.jl:12` (import), `:73-74` (policy lines)
- Modify: `PureXC/src/array.jl:673-674` (delete both exemptions)
- Modify: `PureXC/test/strict/check.jl`, `PureXC/test/strict_tests.jl`
- Modify: `AGENTS.md:78` (the "StrictMode policy (PureXC)" entry), `PureXC/docs/src/evaluation.md:79-82`
- Modify: `docs/strictmode-log.md` (one row)

**Interfaces:**
- Produces: `StrictMode.module_policy(PureXC) == (:typestable, :noboxing)`; `check.jl` prints `POLICY typestable,noboxing`.

- [ ] **Step 1: Write the failing tests** in `PureXC/test/strict_tests.jl`:
  - `GATES` loses `("other", "noalloc")`.
  - "StrictMode policy holds in PureXC": `@test occursin(r"^POLICY typestable,noboxing$"m, out)`.
  - "StrictMode gates reject the failing control" adds
    ```julia
    @test occursin(r"^FAIL scan noalloc _control_value!"m, out)
    # :noalloc is judged only on names ending in `!`.
    @test !occursin(r"^FAIL (proof|scan) noalloc .*interface_trait"m, out)
    ```
- [ ] **Step 2: Run the PureXC suite.** Expected: the POLICY item and the `_control_value!` assertion FAIL.
- [ ] **Step 3: Implement.**
  - `PureXC.jl`: `using StrictMode: @strict_policy`; the policy lines of Global Constraints replace `@strict_policy (:typestable, :noalloc)` and its comment.
  - `array.jl`: delete lines 673-674.
  - `check.jl`: `const NOALLOC_ONLY = r"!$"`; for `g === :noalloc` pass `only = NOALLOC_ONLY` to `test_compiled` and to `audit`. `const OTHER_GUARANTEES = (:typestable, :noboxing)`; `OTHER_METHODS` maps each function to `OTHER_GUARANTEES`, and `nother` and the `CHECKED other` loop run over `OTHER_GUARANTEES`. Control: `@eval P _control_value!(t::Thresholds) = [t.density][1] * t.density`, called once with `Base.invokelatest(P._control_value!, P.Thresholds{Real}(1.0e-15, 1.0e-20, 1.0e-16))`. Update the header comment (the `:noalloc` scope, the `!` control).
  - AGENTS.md line 78: the policy sentence becomes the two-line policy; "The only `@strict_exempt` entries are …" becomes "PureXC has no `@strict_exempt`; `xc_outputs` and `_outputs_like` allocate their outputs, and their names have no `!`"; the guarantees sentence says `:noalloc` is judged on `!` names only.
  - `evaluation.md`: the module ends with the two-line policy; no exemptions.
  - Log row: PureXC, `:noalloc` policy, "`xc_outputs` and `_outputs_like` needed `:noalloc` exemptions under a module-wide `:noalloc`", "policy `:noalloc only = r\"!$\"`; exemptions deleted", not measured.
- [ ] **Step 4: Run the PureXC suite.** Expected: all pass; `CHECKED proof noalloc` and `CHECKED scan noalloc` above 0. If a failure lies in a file this plan did not change, STOP and report.
- [ ] **Step 5: Commit** `PureXC/src/PureXC.jl PureXC/src/array.jl PureXC/test/strict/check.jl PureXC/test/strict_tests.jl AGENTS.md PureXC/docs/src/evaluation.md docs/strictmode-log.md`, subject `Check PureXC :noalloc on ! names only`.

---

### Task 2: QuantumEngine — two-line policy, `:noalloc`-only exemptions deleted

Worktree: `qe` (branch `qe-basis`), as for every later task.

**Files:**
- Modify: the policy lines of `src/QuantumEngine.jl:42`, `src/errors/Errors.jl:230`, `src/units/Units.jl:167`, `src/system/System.jl:233`, `src/io/IO.jl:82`, `src/input/Input.jl:212`, `src/basis/Basis.jl:85`, `ext/QuantumEngineYAMLExt.jl:93`
- Modify: every `@strict_exempt` line in `src` and `ext`; the `using StrictMode` lines of `System.jl:11`, `IO.jl:16`
- Modify: `test/strict/check.jl`, `test/strict_tests.jl`
- Modify comments: `test/basis_geometry_tests.jl:272-282`, `test/input_types_tests.jl:253-254`, `test/strict/workload.jl:42-46`
- Modify: `AGENTS.md:87`, `QuantumEngine/docs/src/dependencies.md:17-20`
- Create: `docs/strictmode-log.md`

**Interfaces:**
- Produces: `module_policy(M) == (:typestable, :noboxing)` for each of `Errors, Units, System, IO, Input, Basis, QuantumEngineYAMLExt`; `check.jl` judges `:noalloc` with `only = r"!$"`. Exemptions left after this task: exactly the wider ones, each without `:noalloc` unless its name ends in `!`.

- [ ] **Step 1: Write the failing tests** in `test/strict_tests.jl`:
  - "StrictMode policy holds in QuantumEngine": `@test occursin(Regex("^POLICY $M typestable,noboxing\$", "m"), out)` for each `M` of `MODULES`.
  - "StrictMode gates reject the failing control" adds
    ```julia
    @test occursin(r"^FAIL scan noalloc _control_value!"m, out)
    # :noalloc is judged only on names ending in `!`.
    @test !occursin(r"^FAIL scan noalloc _control_value[^!]"m, out)
    ```
- [ ] **Step 2: Run** `QUANTUMENGINE_ONLY=strict_tests` with the suite command. Expected: FAIL (POLICY lines, missing `_control_value!`).
- [ ] **Step 3: Implement.**
  - Replace each of the eight policy lines and its comment with the three lines of Global Constraints.
  - Exemption edits, in this order: (a) delete every `@strict_exempt` whose only guarantee is `:noalloc` (verify first that none of them names a `!` function: `grep -rn "@strict_exempt :noalloc [^:]" src ext | grep -E "[A-Za-z_]+! "` prints nothing); (b) in every remaining exemption on a name without `!`, delete `:noalloc` from the guarantee list; (c) leave the three `setindex!` exemptions (`_JSONObject`, `_ECPObject`, `_YAMLMap`) exactly as they are.
  - `System.jl` and `IO.jl`: `using StrictMode: @strict_policy`.
  - `check.jl`: `const NOALLOC_ONLY = r"!$"`, passed as `only` to `test_compiled` and `audit` when `g === :noalloc`; control `@eval P.Errors _control_value!(c::_Control) = [c.x][1] * c.x`, called with `Base.invokelatest(P.Errors._control_value!, c)` next to `_control_value`; the comment at `:91-101` and the header state the new scope and which methods are still exempt.
  - Comments: `basis_geometry_tests.jl:272-282` and `workload.jl:42-46` stop naming `:noalloc` exemptions; `input_types_tests.jl:253-254` reads "`method_word` is not held to `:noalloc` (its name has no `!`), and Parsers' exact float path allocates. Every fraction below …".
  - AGENTS.md line 87: the first sentence states the two-line policy and the new comment text; "`@strict_exempt` is allowed only for entry points and allocating constructors, narrowed to `:noalloc` …" becomes "No exemption may name `:noalloc` on a function whose name has no `!`, and no new exemption is added; the exemptions below remain until their code passes."; delete the third exemption (`_fraction`, `method_word`) and every "with the usual `:noalloc` exemptions of an entry point" clause; drop `:noalloc` from the remaining exemption descriptions except the `setindex!` ones; the gates sentence says `:noalloc` is judged on `!` names only.
  - `dependencies.md:17-20`: "`method_word` and `_fraction` allocate on that path; their names have no `!`, so `:noalloc` is not checked on them." (drop the Parsers#244 sentence).
  - `docs/strictmode-log.md`: create it as `git show purexc-blyp:docs/strictmode-log.md` (Task 1's commit included), then add the row: QuantumEngine, `:noalloc` policy, "203 `:noalloc` exemptions on entry points and constructors whose names have no `!`", "policy `:noalloc only = r\"!$\"`; exemptions deleted; wider ones narrowed", not measured.
- [ ] **Step 4: Run the full suite.** Expected: all pass. If "every exemption is used and reasoned" reports a narrowed exemption as no longer needed, delete that exemption, add it to the log row, and rerun. A `:noboxing` or `:typestable` finding on a function whose exemption was deleted in (a) is a STOP.
- [ ] **Step 5: Commit** the files above, subject `Check QuantumEngine :noalloc on ! names only`.

---

### Task 3: Basis search paths without `pkgdir` and `abspath`

Prerequisite: Task 0 says `f_const`, `f_pwd`, `f_isabs`, `f_join2` and `f_isfile` pass `:typestable` and `:noboxing`; otherwise STOP. If `f_abspath` passes both, skip `_absolute`/`_collapse_dots` and keep `abspath`.

**Files:**
- Modify: `src/basis/search.jl` (constant, `basis_search_paths`, `locate_basis_file`, helpers), `src/basis/Basis.jl` (delete the `basis_search_paths`, `locate_basis_file` and `build_basis` exemptions and the comment above them)
- Test: `test/basis_names_tests.jl`
- Modify: `QuantumEngine/docs/src/basis.md:76`, `AGENTS.md:87` (the "fifth" exemption paragraph), `docs/strictmode-log.md`

**Interfaces:**
- Produces: `Basis.PACKAGE_DATA_DIR::String`; `_absolute(file::String) -> String`; `_collapse_dots(path::String) -> String`. `basis_search_paths` and `locate_basis_file` keep their signatures.

- [ ] **Step 1: Write the failing tests** in `test/basis_names_tests.jl`:
  ```julia
  @testitem "basis: package data directory" begin
      using QuantumEngine.Basis: PACKAGE_DATA_DIR
      @test PACKAGE_DATA_DIR == joinpath(pkgdir(QuantumEngine), "data", "basis_sets")
  end

  @testitem "basis: absolute paths" begin
      using QuantumEngine.Basis: _absolute
      root = realpath(mktempdir())
      cd(root) do
          for s in ("a/../b", "./a//b", "a/b/", "../x", "a/./", ".", "a/b/../../..", "/x/./y//z/../w", "/..", "/")
              Sys.iswindows() && continue
              @test _absolute(s) == abspath(s)
          end
      end
  end
  ```
  and in "search path order" the line with `pkgdata` stays as is (it now checks the constant against `pkgdir`).
- [ ] **Step 2: Run** `QUANTUMENGINE_ONLY=basis_names_tests`. Expected: FAIL (`PACKAGE_DATA_DIR`, `_absolute` not defined).
- [ ] **Step 3: Implement** in `search.jl`:
  - `const PACKAGE_DATA_DIR = joinpath(dirname(dirname(@__DIR__)), "data", "basis_sets")`; `basis_search_paths` pushes it unconditionally and never calls `pkgdir`. Docstring item 4: "the package's `data/basis_sets` directory".
  - `_absolute(file) = isabspath(file) ? _collapse_dots(file) : _collapse_dots(joinpath(pwd(), file))`.
  - `_collapse_dots(path)`: split at `IO.is_path_separator` bytes by index scanning (no regex, no `split`), drop empty and `.` segments, pop one segment for `..` but never past the first segment of an absolute path (the root, or a Windows drive or UNC prefix, kept verbatim), keep a trailing separator when the input has one and the result is not the root; a comment states the Windows rule.
  - `locate_basis_file` returns `_absolute(file)`.
  - Delete the Basis exemptions named above.
  - AGENTS.md line 87: delete the fifth-exemption paragraph (`basis_search_paths`, `locate_basis_file`, `build_basis`) and the sentence on `_build_basis`.
  - Log rows: Basis, `:noboxing` proof, "Base's `pkgdir` indexes a tuple at run time and boxes", "the data directory is a constant computed at load"; and "Base's `abspath` boxes through `normpath`", "own `_absolute`" (omit the second if `abspath` was kept).
- [ ] **Step 4: Run the full suite.** Expected: all pass, including `trim_tests` rows of `basis_search_paths` and `locate_basis_file`, and no Basis finding in the StrictMode items.
- [ ] **Step 5: Commit**, subject `Find basis files without pkgdir and abspath`.

---

### Task 4: Error messages are `String`s

Prerequisite: Task 0 says `f_eager`, `f_eager_sub` and `f_repr` pass `:typestable` and `:noboxing`; otherwise STOP.

**Files:**
- Modify: `src/errors/Errors.jl` (fields, constructors, `showerror`/`show`, delete `_print_message` and the three remaining Errors exemptions, `using` line, module docstring)
- Modify: every `lazy"` under `src` and `ext` (223 lines; `grep -rc 'lazy"' src ext`)
- Modify: `juliac/entry.jl:37-47`
- Test: `test/errors_tests.jl:1-40`, `test/quality_tests.jl`
- Modify: `test/strict/check.jl:91-101` (comment), `AGENTS.md:57` and `:87` (the "first" exemption), `docs/strictmode-log.md`

**Interfaces:**
- Produces: `msg::String` in `InputError`, `BasisError`, `SCFNotConverged`, `OptimizationFailed`, `NotImplemented`, `FunctionalUnavailable`, `NumericalError`, `InputWarning`; each constructor still accepts any `AbstractString` and stores `String(msg)`. Later tasks write messages as `"…$(x)…"`.

- [ ] **Step 1: Write the failing tests.** In `errors_tests.jl`:
  - "error messages carry their prefix": `throw(InputError("a.inp", 4, "x = $(1 + 1)"))` pinned as before; `@test InputError("a.inp", 3, "m").msg isa String`.
  - "InputWarning shows as …": the `lazy"…"` argument becomes `"x = $(1 + 1)"`; `@test InputWarning("a.inp", 3, :c, "m").msg isa String`.
  - Replace "messages print every part type they interpolate" by "messages are stored as given":
    ```julia
    sub = SubString("abc", 2, 3)
    t, c = "t", 'c'
    m = "s $(t) $(:sym) $(c) $(true) $(3) $(2.5) $(sub)"
    @test sprint(showerror, BasisError(m)) == "basis: s t sym c true 3 2.5 bc"
    @test NumericalError(lazy"x $(1)").msg == "x 1"
    @test BasisError(sub).msg == "bc"
    @test sprint(showerror, BasisError("x $(1 // 2)")) == "basis: x 1//2"
    ```
  - `quality_tests.jl`, new item "no lazy strings in src and ext" (tag `:checks`): walks `src` and `ext` like "no bare printing to stdout" and fails on any line matching `r"lazy\"|LazyString"`.
- [ ] **Step 2: Run** `QUANTUMENGINE_ONLY=errors_tests` and `QUANTUMENGINE_ONLY=quality_tests`. Expected: FAIL.
- [ ] **Step 3: Implement.**
  - Errors: constructors `new(..., String(msg))`; each `showerror`/`show` writes the prefix, the location where it has one, then `write(io, e.msg)`; delete `_print_message` and the exemptions of `showerror`, `show` and `_print_message`; `using StrictMode: @strict_policy`; module docstring: messages are `String`s built at the throw site.
  - Every `lazy"` under `src` and `ext` becomes `"` (one-token deletion). Then reread each changed docstring and comment that mentions `LazyString` or `lazy"` and state the `String` fact.
  - `juliac/entry.jl`: for an `ArgumentError` whose `msg` is a `LazyString` (only Base throws those now), build the text with a local `_lazy_text(m::LazyString)::String` that writes each part of `m.parts` by its concrete type (`String`, `SubString{String}`, `Symbol`, `Char`, `Bool`, `Int`, `Float64`) into an `IOBuffer` and rethrows the original error for any other part type; then `InputError(path, 0, _lazy_text(m))`. The comment states why the entry walks the parts (printing a `LazyString` does not trim).
  - `check.jl:91-101`: `showerror` and `show` are held to every guarantee by the module sweeps.
  - AGENTS.md line 57: "Use `lazy\"...\"` for interpolated messages with four or more pieces, except in QuantumEngine, whose error types store `msg::String` built at the throw site: reading a `LazyString`'s parts boxes, which `:noboxing` rejects. Reason: …" (keep the existing reason for the other packages). Line 87: delete the first exemption (message rendering).
  - Log row: Errors, `:noboxing` proof, "reading a `LazyString`'s parts boxes (`tuple.jl:33`) in `showerror`, `show` and `_print_message`", "`msg::String`; `lazy\"` removed from QuantumEngine", not measured.
- [ ] **Step 4: Run the full suite.** Expected: all pass, including every `@test_throws` message pin, the TrimCheck items for `showerror`/`show`, and no Errors finding in the StrictMode items. With `QUANTUMENGINE_JULIAC_BUILD=1`, the juliac item passes; if it cannot run on this host, say so in the commit body.
- [ ] **Step 5: Commit**, subject `Store QuantumEngine error messages as String`.

---

### Task 5: A solvent is a data record

Decision 4.1 of decisions.md and solvent-advice.md §3, with the rulings below. No probe gate.

**Files:**
- Create: `QuantumEngine/data/solvents/solvents.txt`, `src/input/solvents.jl`
- Modify: `src/input/Input.jl` (include `solvents.jl` before `types.jl`, exports, module docstring, delete the `solvent_word` exemption, update the keyword-body `types` of the `parse_json`, `parse_dict` and `parse_input` exemptions), `src/input/vocabulary.jl` (delete `SOLVENT_WORDS`, `solvent_word`, `ACCEPTED_SOLVENTS`, `accepted_solvents`, `_solvent_*`), `src/input/types.jl:252-270`, `src/input/inp.jl` (`_InpState`, `:607-657`, `:798-800`, `parse_inp`), `src/input/structured.jl` (`_Walk`, `:498-502`, `parse_structured`), `src/input/json.jl`, `src/input/dict.jl`, `src/input/dispatch.jl`, `ext/QuantumEngineYAMLExt.jl` (`parse_yaml` keyword and the `types` of its keyword-body exemption)
- Test: `test/solvents_tests.jl` (new), `test/input_types_tests.jl:33,122-136,215,244-247`, `test/inp_tests.jl:383,385,392`, `test/json_tests.jl:257,535,600`, `test/yaml_tests.jl:134`, `test/lenient_tests.jl:202,206,456,459,464,475`, `test/strict/workload.jl:150,164`, `test/trim_tests.jl:139-140`
- Modify: `test/coverage/thresholds.toml`, `QuantumEngine/docs/src/api.md:144`, `AGENTS.md:14`, `:16`, `:87` (the second exemption), `docs/strictmode-log.md`

**Interfaces:**
- Produces (module `QuantumEngine.Input`, all exported):
  - `struct Solvent; name::Symbol; epsilon::Float64; end`, inner constructor `Solvent(name, epsilon)` (unconstrained arguments, `new` coerces) throwing ``ArgumentError("input: dielectric constant of `$(name)` must exceed 1, got $(epsilon)")`` unless `epsilon > 1`.
  - `Solvent(w::AbstractString; solvents::AbstractVector{SolventRow} = shipped_solvents()) -> Solvent`, throwing ``ArgumentError("input: unknown solvent `$(w)`; accepted: $(join(accepted_solvents(solvents), ", "))")``.
  - `struct SolventRow; words::Vector{String}; solvent::Solvent; end`, inner constructor `SolventRow(words, solvent)` that rejects, in this order: an empty list (`"input: a solvent row has no words"`), a word with a byte outside `a-z`/`0-9` or empty (``"input: solvent word `$(w)` must be one or more of a-z and 0-9"``), a word repeated in the row (``"input: solvent word `$(w)` is repeated in its row"``), and `words[1] != String(solvent.name)` (``"input: the first word `$(words[1])` of a solvent row must be its name `$(solvent.name)`"``).
  - `shipped_solvents() -> Vector{SolventRow}` (the same `const` vector every call).
  - `solvent_index(w::AbstractString, solvents::AbstractVector{SolventRow} = shipped_solvents()) -> Int`: the index of the row one of whose words `w` spells (ASCII case and `-`, `_`, space in `w` ignored, as `_solvent_eq` does now), else 0. Calls `Base.require_one_based_indexing(solvents)`.
  - `accepted_solvents() -> Vector{String}` (the `const` vector) and `accepted_solvents(solvents::AbstractVector{SolventRow}) -> Vector{String}` (every word in row order).
  - `check_solvents(solvents::AbstractVector{SolventRow}) -> Nothing`: rejects a word that `_solvent_eq`-matches a word of another row (``"input: solvent word `$(w)` is in rows $(i) and $(j)"``, `i < j` indices of `solvents`, `w` the word of row `j`). A repeated name needs no clause of its own: a row's first word is its name, so a repeated name is a repeated word.
  - `parse_solvents(text::AbstractString; source::AbstractString = "solvents") -> Vector{SolventRow}`: one row per line, `word[,word...]` then whitespace then the dielectric constant; text from `#` to the line end, blank lines and a trailing `\r` are ignored. Errors: `InputError(source, line, "solvents: expected words and a dielectric constant")` for a line without exactly two fields; ``InputError(source, line, "solvents: dielectric constant `$(t)` is not a number")``; an `ArgumentError` from `Solvent`/`SolventRow` rethrown as `InputError(source, line, "solvents: " * <its message without "input: ">)`; then `check_solvents` on the result (its `ArgumentError` propagates).
  - Internal: `const SHIPPED_SOLVENTS`, read at load from `joinpath(@__DIR__, "..", "..", "data", "solvents", "solvents.txt")` with `include_dependency`; `const WATER = SHIPPED_SOLVENTS[solvent_index("water")].solvent`; `const ACCEPTED_SOLVENTS = accepted_solvents(SHIPPED_SOLVENTS)`.
  - `SolvationSpec.solvent::Solvent = WATER`; `epsilon = 78.39` and `custom_epsilon` unchanged. Docstring adds: PCM uses `epsilon`; SMD uses `custom_epsilon ? epsilon : solvent.epsilon`.
  - Keyword `solvents::AbstractVector{SolventRow} = shipped_solvents()`, declared last, on `parse_inp`, `parse_structured`, `parse_json`, `parse_dict`, `parse_input` and the extension's `parse_yaml`; each passes it on. `_InpState` and `_Walk` hold `solvents::Vector{SolventRow}` (`convert(Vector{SolventRow}, solvents)` after `Base.require_one_based_indexing(solvents)`); `_InpState.solvent::Solvent`; `_set_solvent!(st::_InpState, x::Solvent)`.
- Consumes: `InputError` (Errors), `Parsers.tryparse(Float64, …)`.

- [ ] **Step 1: Write the data file** `data/solvents/solvents.txt`: two comment lines (the format; "static dielectric constants at 298.15 K, as the oracle's SMD solvent table lists them"), then exactly these 19 rows in this order (words from the current `SOLVENT_WORDS`, ε from `smd.rs` `Solvent::properties`):
  ```
  water,h2o 78.36
  acetonitrile,mecn,ch3cn 35.69
  methanol,meoh,ch3oh 32.61
  ethanol,etoh 24.85
  dmso,dimethylsulfoxide 46.83
  chloroform,chcl3 4.71
  dcm,dichloromethane,ch2cl2 8.93
  toluene,phme 2.37
  benzene,phh 2.27
  thf,tetrahydrofuran 7.43
  hexane,nhexane 1.88
  cyclohexane 2.02
  acetone 20.49
  dmf,dimethylformamide 37.22
  carbontetrachloride,ccl4 2.23
  diethylether,ether,et2o 4.24
  dioxane,14dioxane 2.21
  nitrobenzene 34.82
  pyridine 12.98
  ```
- [ ] **Step 2: Write the failing tests** in `test/solvents_tests.jl`:
  - "solvents: shipped table matches the oracle": `[(r.solvent.name, r.solvent.epsilon) for r in shipped_solvents()]` equals the 19 pairs above (`(:water, 78.36)`, …, `(:pyridine, 12.98)`); `isnothing(check_solvents(shipped_solvents()))`; `accepted_solvents()` equals the list pinned at `input_types_tests.jl:184-199`; `accepted_solvents() === accepted_solvents()`; `SolvationSpec().solvent === Solvent("water")`; `Solvent("water").epsilon == 78.36`.
  - "solvents: lookup": `solvent_index("Di-chloro_methane") == solvent_index("dcm") == 7`; `solvent_index("cosmo") == 0`; the twelve cases of `input_types_tests.jl:122-136` rewritten as `solvent_index(x) == solvent_index("<name>")` or `== 0`; `solvent_index(SubString("xDMSO", 2)) == 5`; `solvent_index("phh", view(shipped_solvents(), 9:9)) == 1`; `@test_throws ArgumentError solvent_index("water", OffsetVector(shipped_solvents(), -1))`; `@test_throws "input: unknown solvent `lava`; accepted: water, h2o, " Solvent("lava")`.
  - "solvents: constructors": one `@test_throws "<message>"` per clause of `Solvent` (`Solvent(:x, 1.0)`) and of `SolventRow` (`String[]`, `["Water"]`, `["water", "water"]`, and `["h2o", "water"]`, each with `Solvent(:water, 78.36)`); `check_solvents([shipped_solvents(); SolventRow(["brine", "h2o"], Solvent(:brine, 80.0))])` throws ``"input: solvent word `h2o` is in rows 1 and 20"``.
  - "solvents: parse_solvents": `parse_solvents("water,h2o 78.36\r\n# c\n\nmethanol 32.61 # x\n")` gives two rows equal (word lists and solvents) to the LF version; one `@test_throws "input: s.txt:<line>: solvents: <msg>"` per error (`"water"`, `"water 1 2"`, `"water x"`, `"Water 78.36"`, `"water 1.0"`), with `source = "s.txt"`.
  - "solvents: user table in the parsers": `t = [shipped_solvents(); SolventRow(["brine"], Solvent(:brine, 80.0))]`; `parse_inp(<h2 input with "solvation smd\nsolvent brine">; solvents = t).input.solvation.solvent == Solvent(:brine, 80.0)`; with `solvent lava` the strict error message ends in `", pyridine, brine"`; the same through `parse_json` (`"solvation": {"model": "smd", "solvent": "brine"}`).
  - "solvents: StrictMode": `test_signatures([(solvent_index, (String, Vector{SolventRow})), (solvent_index, (SubString{String}, Vector{SolventRow}))]; guarantees = (:typestable,))` and the same with `(:noboxing,)` run without throwing; `@test (@test_noalloc solvent_index("Di-chloro_methane")) == 7`; `@test (@test_noalloc solvent_index("cosmo")) == 0`.
  - `trim_tests.jl:139-140`: rows `QuantumEngine.Input.solvent_index(String, Vector{SolventRow})`, `QuantumEngine.Input.solvent_index(SS, Vector{SolventRow})`, `QuantumEngine.Input.shipped_solvents()`, `QuantumEngine.Input.accepted_solvents(Vector{SolventRow})` (with `SolventRow` reachable in the `init` block).
  - Every `.solvent == :x` in the listed test lines becomes `.solvent == Solvent("x")`; `SolvationSpec(; solvent = :dcm)` becomes `solvent = Solvent("dcm")`; `input_types_tests.jl:244-247` loses its `solvent_word` lines (covered by "solvents: StrictMode").
- [ ] **Step 3: Run** `QUANTUMENGINE_ONLY=solvents_tests`. Expected: FAIL (names not defined).
- [ ] **Step 4: Implement** per the Interfaces block. In `Input.jl`, the keyword-body exemptions of `parse_json`, `parse_dict` and `parse_input` (and the extension's `parse_yaml`) get `AbstractVector{SolventRow}` inserted at the position of the new keyword in their `types` tuples (keywords in declaration order, then the function's type, then the positional arguments). Exports: remove `solvent_word`; add `Solvent, SolventRow, solvent_index, shipped_solvents, parse_solvents, check_solvents`. `api.md:144`: replace `solvent_word` with the new names. Coverage row `"src/input/solvents.jl" = 1.00`. AGENTS.md line 14: `solvent_word` becomes `solvent_index` (returning the row index, 0 for an unknown word); line 16: add `input:` (the Input lookups and constructors of the Julia API) to the prefix list; line 87: delete the second exemption (`solvent_word`). Log row: Input, `:typestable` proof, "`solvent_word` returned `Union{Nothing,Symbol}`, which is not an isbits union", "`Solvent` record, shipped table, `solvent_index -> Int`", not measured.
- [ ] **Step 5: Run the full suite and the coverage commands.** Expected: all pass (oracle-parity messages unchanged); `solvents.jl` at 1.00.
- [ ] **Step 6: Commit**, subject `Represent a solvent as a data record`.

---

### Task 6: Own JSON scanner for Input and Basis; JSON.jl leaves `[deps]`

Decision 4.3. No probe gate.

**Files:**
- Create: `src/io/json.jl`; `test/json_scanner_tests.jl`
- Modify: `src/errors/Errors.jl` (`JSONSyntaxError`), `src/io/IO.jl` (include, `public`), `src/input/json.jl` (rewrite), `src/input/Input.jl` (drop `using JSON`, delete the `parse_json`, `json_node`, `_JSONObject` exemptions), `src/basis/ecp_json.jl` (walker over `JSONValue`), `src/basis/Basis.jl` (drop `using JSON`, delete the ECP exemptions, `using StrictMode: @strict_policy`)
- Modify: `QuantumEngine/Project.toml` (JSON out of `[deps]` and `[compat]`), then `Pkg.resolve()` in `QuantumEngine` and `QuantumEngine/test`
- Test: `test/json_tests.jl:74-91,120-124,659-681`, `test/dict_tests.jl:127-133`, `test/basis_ecp_tests.jl:128-129`, `test/trim_tests.jl:175-215`, `test/strict/check.jl:91-102`
- Modify: `test/coverage/thresholds.toml`, `QuantumEngine/docs/src/input.md:299-305,440`, `QuantumEngine/docs/src/dependencies.md` (JSON row and paragraph), `AGENTS.md:32` and `:87` (the JSON and ECP part of the fourth exemption), `docs/strictmode-log.md`

**Interfaces:**
- Produces:
  - `Errors.JSONSyntaxError(position::Int, what::String) <: QuantumEngineError`, exported by `Errors` (not re-exported by `QuantumEngine`); `showerror` prints `json: invalid JSON at byte position <position>: <what>`.
  - `IO.JSONKind` (`@enum JSONKind JSONNull JSONBool JSONInt JSONBigInt JSONFloat JSONString JSONArray JSONObject`) and `IO.JSONValue` with fields `kind::JSONKind`, `int::Int` (`JSONInt` value; `JSONBool` 0 or 1), `num::Float64` (the value of every number kind; `±Inf` beyond the Float64 range, 0.0 below it), `str::String` (`JSONString` text; `JSONBigInt` digits as written, sign included), `keys::Vector{String}` (`JSONObject` keys in text order, repeats kept), `items::Vector{JSONValue}` (array elements; object values in the order of `keys`). Unused fields hold `0`, `0.0`, `""`, empty vectors.
  - `IO.parse_json_value(text::AbstractString) -> JSONValue`: RFC 8259, one value with surrounding whitespace (space, tab, LF, CR). Throws `JSONSyntaxError(p, what)` with `p` the 1-based byte index into `codeunits(text)` of the first byte it cannot accept (`ncodeunits(text) + 1` at the end of input; the first byte of the number for an invalid number) and `what` one of: `"unexpected end of input"`, `"unexpected character"`, `"trailing text after the value"`, `"invalid number"`, `"invalid escape"`, `"unpaired surrogate"`, `"control character in string"`, `"invalid UTF-8 in string"`, `"expected a string key"`, `"expected ':'"`, `"expected ',' or '}'"`, `"expected ',' or ']'"`, `"nesting deeper than 1000"`. Numbers: integer syntax within Int64 is `JSONInt`, beyond it `JSONBigInt`; a fraction or exponent is `JSONFloat` converted by `Parsers.parse(Float64, …)` on the validated text.
  - All three names `public` in `IO`.
- Consumes: `Node` (Input), `_child`, `_list_path`, `_path_prefix` (`dict.jl`), `_ecp_error` and the `_ecp_*` field readers (Basis).

- [ ] **Step 1: Write the failing tests** in `test/json_scanner_tests.jl` (`using QuantumEngine.IO: parse_json_value, JSONValue, JSONKind`; the enum values qualified as `QuantumEngine.IO.JSONInt` etc.):
  - "json scanner: values": `{"a":1,"a":[true,null,"s"],"b":{}}` gives kind `JSONObject`, `keys == ["a", "a", "b"]`, `items[2].items` kinds `[JSONBool, JSONNull, JSONString]`, `items[2].items[1].int == 1`, `items[3].keys == String[]`; `parse_json_value(" \t\r\n[] ").kind == JSONArray`; `parse_json_value(SubString("x[1]", 2)).items[1].int == 1`.
  - "json scanner: numbers": `"9223372036854775807"` → `JSONInt` `typemax(Int)`; `"-9223372036854775808"` → `JSONInt` `typemin(Int)`; `"9223372036854775808"` and `"-9223372036854775809"` → `JSONBigInt` with `str` as written and `num == parse(Float64, str)`; `"-0"` → `JSONInt` 0; `"1E2"` → `JSONFloat` 100.0; `"2.5e-1"` → 0.25; `"1e400"`/`"-1e400"` → `num == Inf`/`-Inf`; `"1e-400"` → `num === 0.0`; `JSONInt` `"3"` has `num === 3.0`; errors pinned with the full message for `"01"` (2, trailing text after the value), `"1."` (1, invalid number), `"1e"` (1, invalid number), `"-"` (1, invalid number), `"+1"` (1, unexpected character), `".5"` (1, unexpected character), `"[NaN]"` (2, unexpected character), `"Infinity"` (1, unexpected character).
  - "json scanner: strings": `"\"\\\"\\\\\\/\\b\\f\\n\\r\\t\""` → `"\"\\/\b\f\n\r\t"`; `"\"\\u00e9\""` → `"é"`; `"\"\\ud83d\\ude00\""` → `"😀"`; `"\"é😀\""` (raw UTF-8) round-trips; errors with full messages: `"\"\\ud83d\""` (unpaired surrogate, at the backslash), `"\"\\ude00\""` (unpaired surrogate), `"\"\\x\""` (invalid escape), `"\"a\nb\""` (control character in string, at the newline), `"\"abc"` (unexpected end of input, 5), `"\"\xff\""` (invalid UTF-8 in string, 2).
  - "json scanner: errors": `{"charge": 1,}` → `"json: invalid JSON at byte position 14: expected a string key"`; `"[1, "` → position 5, unexpected end of input; `""` → position 1, unexpected end of input; `"1 2"` → position 3, trailing text after the value; `"{\"a\" 1}"` → position 6, expected ':'; `"[1 2]"` → position 4, expected ',' or ']'; `"[" ^ 1000 * "]" ^ 1000` parses; `"[" ^ 1001` → position 1001, nesting deeper than 1000; `"[" ^ 100_000` throws `JSONSyntaxError` (not `StackOverflowError`).
  - "json scanner: StrictMode": `test_signatures([(parse_json_value, (String,)), (parse_json_value, (SubString{String},))]; guarantees = (g,))` runs without throwing for `g` in `(:typestable, :noboxing)`.
  - `json_tests.jl`: "json: text that is not JSON" pins stay (`not valid JSON (invalid JSON at byte position 14`); the two comments at `:120-123` name Rust's `f64` parser only. The item at `:659-681` is renamed "json: parse_json passes the StrictMode checks": both keyword-call signatures of `parse_json` on `String` pass `:typestable` and `:noboxing` (replacing the `@test_throws StrictViolation`); its comment drops the exemption.
  - `dict_tests.jl:127-133`: a local `to_dict(v)` builds `Dict{String,Any}`/`Vector{Any}`/scalars from `parse_json_value(text)` (objects through `Dict(zip(v.keys, map(to_dict, v.items)))`), replacing `JSON.parse`.
  - `trim_tests.jl`: "TrimCheck: structured input" adds `QuantumEngine.Input.json_node(String)` and a keyword wrapper `parse_json_kw(String, String, Bool)`; a new item "TrimCheck: JSON scanner" validates `QuantumEngine.IO.parse_json_value(String)`, `QuantumEngine.IO.parse_json_value(SubString{String})`, `QuantumEngine.Basis.parse_ecp_json(IOBuffer)`, `QuantumEngine.Basis.read_ecp_json(String)`; the comments at `:179,202-205` state only what is still not trim-safe (`node`, `parse_dict`, `parse_input`).
- [ ] **Step 2: Run** `QUANTUMENGINE_ONLY=json_scanner_tests`. Expected: FAIL (names not defined).
- [ ] **Step 3: Implement.**
  - `src/io/json.jl`: the scanner over `codeunits(text)` with a depth counter; the file's top comment states the grammar, the position convention and the depth limit.
  - `src/input/json.jl`: delete `_JSONObject` and its methods; `json_node(text; source)` catches only `JSONSyntaxError` (`e isa JSONSyntaxError || rethrow()`) and throws `InputError(src, 0, "not valid JSON (invalid JSON at byte position $(e.position): $(e.what))")`; then `_json_node(v::JSONValue, path::String, source::String) -> Node`, which rejects, in text order and before converting the value of a key, a repeated key (`"$(_path_prefix(path))duplicate key $(repr(key))"`) and a `JSONBigInt` (`"$(_path_prefix(path))the integer $(v.str) is outside the Int64 range"`). The docstring drops "read by JSON.jl" and states `not valid JSON (invalid JSON at byte position <n>: <reason>)`.
  - `src/basis/ecp_json.jl`: delete `_ECPValue`, `_ECPObject`, its `setindex!`, `_ecp_value`, `_ecp_scalar`, the `_ECP_*` kinds; the walker reads `JSONValue` (`JSONNull`/`JSONBool` take the place of `_ECP_OTHER`, `JSONBigInt` that of `_ECP_BIGINT`); `parse_ecp_json` reads `read(io, String)` and maps a `JSONSyntaxError` to `_ecp_error(src, "\$", "not valid JSON (invalid JSON at byte position $(e.position): $(e.what))")`. Top comment rewritten for the shared scanner.
  - Delete the Input exemptions of `parse_json` (2), `json_node` (2), `_JSONObject` `setindex!` and `iterate` (3), and all Basis exemptions; `parse_input`'s two exemptions stay (Task 8).
  - `check.jl:91-102`: `setindex!` stays listed (the YAML mapping's); the comment names only the methods that remain.
  - `Project.toml`: remove `JSON` from `[deps]` and `[compat]`; run `julia --project=QuantumEngine -e 'using Pkg; Pkg.resolve()'` and the same for `QuantumEngine/test`. `grep -rn "JSON\." QuantumEngine/src QuantumEngine/ext QuantumEngine/test --include=*.jl` shows no use of JSON.jl.
  - Docs: `input.md` says the package reads JSON with its own reader and states the error form; `dependencies.md` drops the JSON row and paragraph. AGENTS.md line 32 drops JSON from the `[deps]` list; line 87 drops the JSON and ECP front ends from the fourth exemption and their "fail TrimCheck" clauses. Coverage row `"src/io/json.jl" = 1.00`.
  - Log row: Input and Basis, `:typestable` proof, "`JSON.parse` returns `Any` and hands `Any` values to the object builders' `setindex!`", "own JSON scanner; JSON.jl removed", not measured.
- [ ] **Step 4: Run the full suite and the coverage commands.** Expected: all pass, the oracle JSON input included; `json.jl` at 1.00; no Basis exemption left (`grep -n strict_exempt src/basis` empty).
- [ ] **Step 5: Commit** (including `Project.toml`; Manifests are git-ignored), subject `Read JSON with an own type-stable scanner`.

---

### Task 7: Dictionary reader without exemptions

Prerequisite (decision 4.4): Task 0 says `node_generic` passes `:typestable` and `:noboxing`. Otherwise STOP and ask the user (enumerating concrete types narrows the documented contract). No API change.

**Files:**
- Modify: `src/input/Input.jl` (delete the `node` (2), `_dict_node`, `_dict_map` and `parse_dict` (2) exemptions)
- Modify: `src/input/dict.jl:1-3` (comment), `AGENTS.md:87` (the dictionary part of the fourth exemption; add the `@nospecialize` boundary fact), `docs/strictmode-log.md`

**Interfaces:** none new; `node`, `parse_dict` unchanged.

- [ ] **Step 1: Delete the six exemptions.**
- [ ] **Step 2: Run** `QUANTUMENGINE_ONLY=strict_tests`. Expected: pass. Any finding on `node`, `parse_dict`, `_dict_node` or `_dict_map` is a STOP: report the finding and that the probe passed, change nothing else.
- [ ] **Step 3: Comment and docs.** `dict.jl` top comment adds: `_dict_node` and `_dict_map` are `@nospecialize` boundaries with no dispatch-tuple signature, judged through their concrete callers. AGENTS.md line 87 states the same in place of the dictionary exemptions. Log row: Input, `:typestable` probe, "JET does not report inside the `@nospecialize` dictionary kernels judged through concrete callers", "enumerating concrete value types not needed; exemptions deleted", not measured.
- [ ] **Step 4: Run the full suite.** Expected: all pass.
- [ ] **Step 5: Commit**, subject `Judge the dictionary reader through its callers`.

---

### Task 8: YAML extension and `parse_input` without exemptions

Prerequisite (decision 4.5): Task 0 says `f_yaml_load`, `f_construct` and `yaml_map_build` pass `:typestable` and `:noboxing`. If `f_yaml_load` fails, STOP and ask the user; if only the others fail, STOP and report. Runs after Task 7.

**Files:**
- Modify: `ext/QuantumEngineYAMLExt.jl` (`_yaml_map`, delete `haskey`/`setindex!`, `parse_yaml` dispatch, delete all exemptions, `using` line, comments)
- Modify: `src/input/Input.jl` (delete the two `parse_input` exemptions; `using StrictMode: @strict_policy`)
- Test: `test/yaml_tests.jl`, `test/strict/check.jl:102`, `test/strict_tests.jl:18`
- Modify: `AGENTS.md:87` (the extension and `parse_input` parts of the fourth exemption), `docs/strictmode-log.md`

**Interfaces:**
- Produces: `_yaml_map(constructor::YAML.Constructor, node::YAML.MappingNode)::_YAMLMap`; `_YAMLMap` keeps `iterate` and `<: AbstractDict{Any,Any}`.

- [ ] **Step 1: Write the failing tests** in `yaml_tests.jl`:
  - "yaml: parse_yaml passes the StrictMode checks": `test_signatures` of `parse_yaml` on `(String,)` and of its keyword call `(Core.kwcall, (NamedTuple{(:source, :lenient), Tuple{String, Bool}}, typeof(parse_yaml), String))` pass `:typestable` and `:noboxing`; the same for `parse_input` on `(String,)`.
  - "yaml: mapping entries of every node kind": for each key kind (`a`, `? [a]`, `? {a: 1}`) and value kind (`1`, `[1]`, `{b: 1}`), a one-entry document under a top-level `x:` key; with the scalar key, `parse_yaml("x:\n  a: <value>\n"; lenient = true)` returns a `ParsedInput`; with a sequence or mapping key, `@test_throws "is not a string"` (the existing `_dict_map` message).
  - `strict_tests.jl:18` `OTHER` loses `"setindex!"` and `"haskey"`.
- [ ] **Step 2: Run** `QUANTUMENGINE_ONLY=yaml_tests`. Expected: FAIL (exempt functions still fail; the item judges them directly).
- [ ] **Step 3: Implement** (design.md rows E1–E5):
  - `_yaml_entry(constructor::YAML.Constructor, p::Pair{K, V}) where {K <: YAML.Node, V <: YAML.Node} -> Pair{Any, Any}`: when `K === YAML.ScalarNode` and `p.first.tag == "tag:yaml.org,2002:merge"`, throws `_MergeKey()`; otherwise returns `YAML.construct_object(constructor, p.first) => YAML.construct_object(constructor, p.second)`.
  - `_yaml_map`: `entries = node.value`; `keys = Vector{Any}(undef, length(entries))`, `values` likewise; for each `i in eachindex(entries)`, `p = entries[i]` is narrowed by an explicit `if`/`elseif` chain to each of the nine `Pair{K, V}` with `K` and `V` among `YAML.ScalarNode`, `YAML.SequenceNode`, `YAML.MappingNode`, the last branch a type assertion `p::Pair{YAML.MappingNode, YAML.MappingNode}` (an entry of any other type is a `TypeError`, with no branch of its own); each branch calls `_yaml_entry` and stores `first`/`second` at `i`. Return `_YAMLMap(keys, values)`. Repeated keys are kept for `parse_dict` to reject.
  - Delete `Base.haskey(::_YAMLMap, k)` and `Base.setindex!(::_YAMLMap, v, k)`; the struct comment says `_yaml_map` builds the mapping directly.
  - `parse_yaml`: `doc isa _YAMLMap && return parse_dict(doc; source, lenient, solvents)`.
  - Delete every exemption in the extension and the two of `parse_input`; both `using` lines become `using StrictMode: @strict_policy`.
  - `check.jl:102`: `OTHER_FUNCTIONS = (Base.showerror, Base.show, Base.iterate, Base.length, Base.eltype)`; its comment names `iterate` of `_YAMLMap` and of `ShellPairs`.
  - AGENTS.md line 87: delete the rest of the fourth exemption (extension, `parse_input`); state that `_yaml_map` builds `_YAMLMap` directly. Log row: extension, `:typestable`/`:noalloc`, "`_yaml_map` took untyped arguments and `YAML.construct_mapping` called `_YAMLMap`'s `haskey`/`setindex!` with `Any` values (an allocating `!`)", "typed `_yaml_map` builds the mapping directly; `haskey` and `setindex!` deleted", not measured.
- [ ] **Step 4: Run the full suite** (YAML loaded, so the extension is judged) and the coverage commands with `--root ext --thresholds thresholds_ext.toml`. Expected: all pass, including the duplicate-key, merge-key and `.inp`-hint items and the 5 YAML oracle-parity inputs; extension at 1.00 (the nine branches are covered by "yaml: mapping entries of every node kind").
- [ ] **Step 5: Commit**, subject `Build YAML mappings with a typed constructor`.

---

### Task 9: Zero-exemption gate, AGENTS.md and docs

Runs after Tasks 1–8 have all landed.

**Files:**
- Modify: `test/layers_tests.jl:57-72`, `test/quality_tests.jl`
- Modify: `AGENTS.md:86`, `:87`; `QuantumEngine/docs/src/*.md` where they still describe an exemption
- Create (git-ignored): `.superpowers/sdd/2026-11-28-qe-zero-exempt/notice-claude-02.txt`

- [ ] **Step 1: Write the tests.**
  - `layers_tests.jl`: replace "every exemption is used and reasoned" with "no exemption is declared" (tag `:checks`): load the YAML extension's trigger as the old item did, then `@test all(e -> !(e.mod in MODULES), StrictMode.exemptions())` with `MODULES` the seven modules of `check.jl`.
  - `quality_tests.jl`, item "no @strict_exempt in src and ext" (tag `:checks`): walks `src` and `ext` and fails on any line containing `@strict_exempt`.
- [ ] **Step 2: Verify** `grep -rn "@strict_exempt" QuantumEngine/src QuantumEngine/ext` (qe worktree) and `grep -rn "@strict_exempt" PureXC/src` (purexc worktree) print nothing. Any output is a STOP.
- [ ] **Step 3: AGENTS.md.** Line 87 reads, in substance and with nothing left from the exemption paragraphs: the two-line policy and its comment; "QuantumEngine has no `@strict_exempt`, and none is added"; "a `!` function that cannot stop allocating is reported to the user and keeps its name"; `_dict_node`/`_dict_map` as `@nospecialize` boundaries judged through their callers; the gate description (proof and scan engines, `:noalloc` on `!` names, `OTHER_FUNCTIONS`, the `!` control). Line 86: "every exemption is used and reasoned" becomes "no exemption is declared" and the textual gate. Lines 14, 16, 32 and 57 already match (Tasks 4–6): reread them. `grep -n "exempt" AGENTS.md` shows no QuantumEngine or PureXC exemption described as present.
- [ ] **Step 4: Docs.** `grep -rn "exempt" QuantumEngine/docs/src` and fix any remaining statement.
- [ ] **Step 5: Run the full QuantumEngine suite.** Expected: all pass.
- [ ] **Step 6: Commit** `QuantumEngine/test/layers_tests.jl QuantumEngine/test/quality_tests.jl AGENTS.md` and any docs file, subject `Gate QuantumEngine on zero StrictMode exemptions`.
- [ ] **Step 7: Draft the notice** for the claude-02 session in `notice-claude-02.txt` (one line, not sent, not pushed), of the form: `AGENTS.md on qe-basis now states the two-line StrictMode policy (:typestable, :noboxing; :noalloc on ! names), zero @strict_exempt in QuantumEngine and PureXC, the input: ArgumentError prefix and the QuantumEngine exception to the lazy-string rule (lines 14, 16, 32, 57, 86, 87); please rebase before editing those lines.` Report it to the coordinator.

---

## Self-review

**Spec coverage.** design.md §2 rows: I1 → Task 5 (superseded by decision 4.1); I2, B1 → Task 6; I3 → Task 7; I4 → Task 8; R1 → Task 4; B2–B4 → Task 3; E1–E5 → Task 8; X1 → Task 1; §2.6 gate changes → Tasks 1, 2, 6, 8, 9; §4.6 (no `!` that cannot stop allocating) → Global Constraints `!` rule. decisions.md: zero-exempt rule and policy → Global Constraints, Tasks 1, 2, 9; 4.1 → Task 5; solvent data file and `parse_solvents` → Task 5; 4.2 → Task 4; 4.3 → Task 6; 4.4 → Task 7 gate; 4.5 → Task 8 gate. Probe → Task 0.

**Rulings where the inputs conflict or leave a gap** (each applied above):
1. solvent-advice.md counts 22 solvents and 40 words; the code and `smd.rs` have 19 solvents and 38 words, so the table has 19 rows.
2. decisions.md: SMD fields come with the SMD kernel, so `solvents.txt` carries words and ε only.
3. Water: `smd.rs` gives ε = 78.36 while the PCM default is 78.39; `Solvent("water").epsilon == 78.36`, `SolvationSpec.epsilon` keeps 78.39.
4. Solvent words are `[a-z0-9]+`; the skip rule for `-`, `_`, space applies to the looked-up word only.
5. `solvent_index` declares one-based indexing (0 is the sentinel), which keeps a view working and fails an OffsetVector.
6. The JSON scanner throws its own `Errors.JSONSyntaxError`, not an `ArgumentError`: reading `ArgumentError.msg` (an abstract field) in the callers' catch would fail `:typestable`.
7. `JSONValue` uses an `@enum JSONKind` and `num` holds every number kind's value (the Basis walker reads `num` for integers).
8. TrimCheck of `json_node`, `parse_json_value`, `parse_ecp_json` and `read_ecp_json` is required in Task 6, not optional.
9. `parse_input`'s exemptions go in Task 8, not with JSON: it reaches `parse_yaml`.
10. Dict and YAML are two tasks (7, 8), each with its own probe stop.
11. Both failing controls gain a `!`-named function, or the scoped `:noalloc` gates would see no control.
12. Task 2 keeps `:noalloc` on the three `setindex!` exemptions (the name has `!`) and narrows only non-`!` names.
13. The policy comment becomes "Last statements: …" in both packages; AGENTS.md follows.
14. AGENTS.md line 57's `lazy"` rule gets a QuantumEngine exception in Task 4.
15. `docs/strictmode-log.md` exists only on `purexc-blyp`; Task 2 seeds the qe copy from it so the merge conflict is limited to appended rows.
16. Task 1 runs in the `purexc` worktree (AGENTS.md line 78 there); the qe worktree's PureXC lines are left to the merge.
17. runic runs on changed files only. Task 1 starts only after the PureXC accuracy workflow has committed all its work (see Preconditions).
18. Keyword-body exemption `types` tuples are updated in Task 5, since adding `solvents` changes those signatures.
19. `check_solvents` has no repeated-name clause (solvent-advice.md lists one): a row's first word is its name, so the word clause covers it.
20. `_yaml_map` narrows all nine key/value node-kind pairs (design.md narrowed only scalar keys), so a sequence or mapping key still reaches `parse_dict`'s "is not a string" error, and builds each entry through a non-mutating `_yaml_entry` (a mutating helper would be a `!` that allocates).
21. No GitHub issue is known for this work, so commit bodies carry no `Refs`/`Fixes` line.

**Type consistency.** `Solvent`, `SolventRow`, `solvent_index`, `shipped_solvents`, `accepted_solvents`, `check_solvents`, `parse_solvents` (Task 5); `JSONSyntaxError`, `JSONKind`, `JSONValue`, `parse_json_value` (Task 6); `PACKAGE_DATA_DIR`, `_absolute`, `_collapse_dots` (Task 3); `_control_value!` (Tasks 1, 2); `NOALLOC_ONLY` (Tasks 1, 2) — each name is used with the same signature wherever it recurs.
