# StrictMode log

Each line records a case where StrictMode or StrictModeTest changed what was written: a
finding that led to a fix, a design it ruled out, or a false finding that cost time. The
measured effect is stated when it was measured, and "not measured" otherwise.

StrictMode checks how code compiles and runs (type stability, allocation, boxing, trim
compatibility). It does not check numerical results, which the tests do.

| Date | Package | Check | Finding | Outcome | Commit | Measured effect |
|---|---|---|---|---|---|---|
| 2026-11-21 | PureXC | `:noalloc` load warning | `lda_c_pw_mod()` converted a 256-bit BigFloat constant (f''(0)) in its constructor, so every construction allocated. | The constant is rounded once into Float64 and Float32 consts at load. | 6976004 | Constructor allocation-free; time not measured. |
| 2026-11-21 | PureXC | `@test_noalloc` at `_float32_max_order` + 1 | A Float32 functional evaluated in Float64 above its maximum order boxed the functional: the evaluation call `_evaluate(f, k, x...)` did not specialize on its arguments. 752 bytes per call at `pbe_c(Float32)`, K = 3. | `_evaluate` takes `x::Vararg{Any, N}`, which makes it specialize. | 67a813f | 752 B to 0 B per call; time not measured. |
| 2026-11-21 | PureXC | `:noalloc` policy | Evaluating polarized `pbe_c` at high orders on a `Task` with a large stack worked at K = 9 but allocated a task per call. | Design not adopted; a different route was taken. | none | — |
| 2026-11-21 | PureXC | StrictModeTest#41 (false finding) | The policy item reported `proof noalloc` and `proof noboxing` failures and `CHECKED` 0 on code that passes `@test_noalloc`. | Recorded as an expected failure until the StrictModeTest fix. | none | Cost: three failures to explain in every full run. |
| 2026-11-25 | PureXC | `:noalloc` and `:noboxing` policy | `_zeta_parts` chose the smaller channel with `ifelse` between two `Taylor` numbers of different variable masks, so the result was a `Union` and boxed. | Each channel is added to the zero series of n_r first, so both branches have one type. | 8c7f6bc | Boxing removed; time not measured separately. |
| 2026-11-26 | PureXC | `:noalloc` and `:noboxing` policy (`@test_compiled`) | The XC term sum took its evaluation function (`_evaluate_unrounded` or the default-seed form) as an untyped argument that it only passed on, so `_term_sum` and `_term_outputs` did not specialize on it: 160 findings, each allocating and boxing. | The argument is typed `ev::E` with `E` a parameter, so both specialize. | 5f374f4 | Findings 160 to 0; time not measured separately. |
| 2026-12-02 | QuantumEngine | `:noalloc` policy | 203 `:noalloc` exemptions on entry points and constructors whose names have no `!`. | Policy `:noalloc only = r"!$"`; exemptions deleted; wider ones narrowed. Four exemptions stay, narrowed to `:noboxing`: `_ecp_value`, the explicit-`paths` method of `locate_basis_file`, and two of `build_basis`; the proofs find boxing on their other specializations. | 56ab905 | Not measured. |
| 2026-12-02 | QuantumEngine | `:noboxing` proof | `basis_search_paths`, `locate_basis_file` and `build_basis` boxed: Base's `pkgdir` indexes a tuple at run time, and all three needed `:noboxing` exemptions. | The package data directory is a constant computed at load (`PACKAGE_DATA_DIR`); the seven exemptions are deleted. | 07cf2c2 | Not measured. |
| 2026-12-02 | QuantumEngine | `:noboxing` proof | Base's `abspath` boxes through `normpath`, which kept `locate_basis_file` exempt. | An own `_absolute` and `_collapse_dots` scan the path by bytes; `abspath` is not called. | 07cf2c2 | Not measured. |
| 2026-12-02 | QuantumEngine | `:noboxing` proof | `build_basis` with a logger and a `SubString` name boxed in `"basis " * name * ": " * file`, which indexes a tuple at run time. | `_basis_note` writes the pieces with `write` calls on an `IOBuffer`. | 07cf2c2 | Not measured. |
| 2026-12-02 | QuantumEngine | `:typestable` proof | `solvent_word` returned `Union{Nothing,Symbol}`, which is not an isbits union, and kept a `:typestable` exemption. | `Solvent` record, shipped table, `solvent_index -> Int`; the exemption is deleted. | b0be491 | Not measured. |
| 2026-12-02 | QuantumEngine | `:typestable` proof | `JSON.parse` returns `Any` and hands `Any` values to the object builders' `setindex!`; Input and Basis kept twelve exemptions for it. | Own JSON scanner in `IO` (`parse_json_value`); JSON.jl removed. | the commit "Read JSON with an own type-stable scanner" | Not measured. |
