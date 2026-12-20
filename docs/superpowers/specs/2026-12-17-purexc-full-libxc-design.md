# PureXC full Libxc drop-in: design

Status: design spec, 2026-12-17. Entry condition (user decision): work from this design starts only after PureXC methods 13 to 15 (phase 2 nonlocal parts, including its Task G merge and timing) are done and on main. Companion plan: `docs/superpowers/plans/2026-12-17-purexc-full-libxc.md`. Input: `docs/superpowers/notes/2026-12-17-libxc-families-and-time-audit.md` (counts and times there are its estimates; this document inherits their tags: "about" and "projected" mean estimated, not measured).

## 1. Intent

PureXC reproduces every functional of Libxc 7.0.0 (678 IDs in the public header `xc_funcs.h`) in pure Julia, as a drop-in in two forms:

1. **C library.** A shared library `libxc.so` / `libxc.dylib` that exports Libxc's C ABI (the functions and structure layouts of the public `xc.h`), built with JuliaLibWrapping.jl (JLW, which builds on juliac). A C or C++ program that links Libxc links this library unchanged.
2. **Julia API.** The Libxc.jl interface (`Functional`, `evaluate`, `evaluate!` and the identifier and name lookups), backed by PureXC.

Each ID is held to the gates every PureXC functional already meets: accuracy per entry at orders 0 to 4 against its own exact value, agreement with Libxc at orders 0 to 2, StrictMode, and the speed rule. The speed rule is unchanged: at least 1.75 times Libxc and at least 1.05 times rustxc, on the Mac and on Linux, in every cell (Float64 and Float32, restricted and polarized, orders 0 to 2).

## 2. Goals and non-goals

Goals:

- All 678 IDs, counted by a separate progress number "N of 678". An ID counts only when it is done: accuracy proved, Libxc agreement swept, speed rule passed on both machines (section 8).
- Cost per ID that falls with each batch: kernels are written per family, proofs and CI run per batch, one Libxc sweep script covers all IDs, timing is per code shape.
- The C ABI and the Julia API expose every `written` ID. An ID that is not yet `done` (not yet speed-proved) prints a one-time notice at setup that it has not been optimized yet (section 6.1).

Non-goals:

- The Fortran modules (`xc_f03`, `xc_f90`); not planned.
- Exact-exchange evaluation, the nonlocal VV10 and vdW-DF kernels, and dispersion terms. Libxc itself supplies only coefficients for these (section 5.6); the nonlocal kernels stay with Track B.
- Tests above derivative order 4; comparisons with Libxc above order 2 (Libxc_jll 7.0.0 is built without third derivatives).
- GPU backends, threading inside a functional call, any change to the speed rule or a tolerance.
- Libxc's own errors are not copied: where Libxc is farther than 1e-6 from the exact value, PureXC keeps the exact value and the difference is a pinned KNOWN count (existing practice).

Track B ("methods X of 15") stays a separate count. The existing 33 functionals on main (16 December) are the starting set; Task 0 of the plan recounts them to an ID list from the speed records.

## 3. Constraints that bind everything

No Python in any form. Derivatives by AD through PureTaylor only; no hand derivative and no finite difference in src or tests. No fast-math. `@inbounds` only with a measured end-to-end gain. No tolerance or bound is loosened, relabeled or removed. PureXC accuracy floor: 1e-6 per entry in Float64 against the ID's own exact value (BigFloat rebuild), Float32 counted in eps, formulas fixed at extremes. Tests prove orders 0 to 4. StrictMode `(:typestable, :noboxing)` everywhere, `:noalloc` only on names ending in `!`, zero `@strict_exempt`, and every new src function declared with `@strict_function` and proved with StrictModeTest in the tests. Test files at most 5 minutes and 2 GB. Mutation tests for new math only. Generic indexing. Comments state what the code is now. Median timing through Chairmarks, interleaved arms, minimum over kept rounds.

Two rooms, as `AGENTS.md` has them and unchanged (user ruling, 2026-12-17): room 2 (implementer, reviewer) never opens Libxc implementation sources (C, Maple, the `Libxc` and `Libxc_jll` package directories), Libxc.jl's source files or rustxc. Room 1 (the spec writer) reads the papers first, then the public documentation, API and outputs, and opens Libxc source only as a last resort for what those leave open; every such use is recorded in the family spec with the reason the papers and outputs did not settle it and is marked "checked against Libxc". Allowed to all roles: the public headers (`xc.h`, `xc_version.h`, `xc_funcs.h`, the Fortran interface header), the papers, https://libxc.gitlab.io/functionals/, black-box calls (outputs, `xc_func_info` fields, parameter values the public API reports), and `ldd`/`nm`/`objdump` on built libraries.
Libxc and rustxc never run on GitHub. All comparisons run on the user's hosts.

## 4. The family model

A family is a set of IDs that share one formula shape and differ in parameters, or that are weighted sums of pieces with the same shapes. The model has three parts.

**Kernel.** One generic `_energy_density` per shape on `PureTaylor.Taylor`, written in the structure of the nearest proven-fast kernel already in PureXC (for B97: `WB97XD`'s series and `pbe_c`/`PW92Correlation`'s same-spin and opposite-spin pieces; for meta families: the tau layer of TPSS and SCAN; for Minnesota families: `m06_kernels.jl`). Parameters are runtime values in struct fields of the value type, with tuple lengths as type parameters, so IDs of one shape with the same lengths compile to identical code. A shape is the kernel together with its type parameters.

**Parameter table.** One file per family, `src/params/<family>.jl`, holds a `const` table keyed by the ID's lowercase Libxc name: each row has the coefficients, the mixing weights of a hybrid, the exact-exchange fractions (and ω for range separation), and a comment citing the paper table and equation. A row is data; it contains no formulas. Constructors for a name come from one generated method per ID, `libxc_functional(::Val{:name}, ::Type{T})`, which returns a concrete type; a runtime-symbol entry point `libxc_functional(name::Symbol, T)` exists for callers (the C ABI, Libxc.jl compatibility) and is the only type-unstable step, taken once at construction and never in an evaluation loop.

**Registry.** `PureXC/registry/libxc_ids.toml`, generated once from `xc_funcs.h` by a Julia script (no Python): per ID the number, name, kind (X, C, XC, K), family, and PureXC fields: `batch`, `shape`, `status`. `status` is `"not_written"`, `"written"` or `"done"`. A test requires 678 unique rows that equal the header. Section 8 says how `done` is derived and why it is never typed by hand.

Specs, in the two-room form: one spec per family (`PureXC/specs/<family-dir>/<family>.md`) holds the shape's equations with paper citations, the parameter table with the source of each entry, the threshold rules, misprints and their resolution. Reference rows for the tests come from black-box Libxc outputs and are committed as `PureXC/specs/rows/<batch>.toml` (a few rule points per ID, restricted and polarized, orders 0 to 2), generated by a local script on a host with Libxc.

## 5. Machinery gaps and how each is handled

The audit counts about 590 of 652 remaining IDs as pure pointwise and about 60 needing new machinery. Those families are scheduled last (plan batches G1 to G5) and each starts with a design review inside its own batch, because their cost is not estimated well.

### 5.1 Hybrids and range separation

Libxc IDs for hybrids are the local part plus coefficients: `xc_hyb_exx_coef`, `xc_hyb_cam_coef` (global fraction, ω, short-range and long-range fractions). PureXC already carries this as `exx_fraction` and `exact_exchange` (`ExactExchange{T}`); the table stores the coefficients and the ABI reports them. The exact exchange itself is never evaluated here. GGA attenuation of exchange (ITYH-style, used by CAM-B3LYP and wB97 families) is a wrapper around an existing exchange kernel using erf, exp and atan; the LDA form exists in `lda/erf_attenuation.jl`, and Task A6.0 checks whether the GGA form can reuse it.

### 5.2 Special functions

Needed beyond what PureTaylor has (`fast_sqrt`, `fast_cbrt`, `fast_log`, `fast_exp`, `fast_expm1`, `fast_atan` and relatives): erf and erfc where not already present for Taylor numbers, the exponential integral (HJS and wPBEh exchange holes, the 1D LDA functionals), Lambert W (AM05 exchange and correlation), Airy functions (the Airy-gas exchange pair). About 45 IDs depend on one of these [estimated].

Handling: each function enters PureTaylor as a primitive with a Taylor recurrence, the same way `fast_exp` is one. The recurrences follow from each function's defining ODE (erf: `y' = (2/sqrt(pi)) exp(-x^2)`; E1: `y' = -exp(-x)/x`; Lambert W: `W' = W/(x(1+W))`; Airy: `Ai'' = x Ai`), so derivatives come from AD, never from a hand-written derivative of a functional. PureTaylor's own gates apply: closed-form BigFloat derivative checks, accuracy bounds for any fast variant, StrictMode. A primitive is added only in the batch that first needs it. This touches PureTaylor, a shared package; its hash and A/B proof rules for shared changes apply (plan G1.0).

### 5.3 Laplacian input

About 32 IDs (Becke-Roussel family, SCAN-L, kinetic meta-GGAs) take the Laplacian of the density as an input. PureXC has no Laplacian channel. The design:

- A new input array `lapl` and outputs `vlapl` and the mixed second-derivative entries, laid out as Libxc's `xc_mgga` does; Task G2.1 reads the layout from the public `xc.h` and from black-box calls.
- A functional states whether it needs the Laplacian (Libxc's flag `XC_FLAGS_NEEDS_LAPLACIAN`). A functional that does not need it keeps today's signature and cell, unchanged in code and in hash; the Laplacian path is a separate method, so no recorded cell moves.
- Series variables per spin channel become (n, sigma, lapl, tau), 4 variables, 15 coefficients at order 2, within the inline limit (21) used by the TPSS and M06 routes; the polarized case merges two channel series as `tpss_x` does and never forms a larger joint series.
- A missing Laplacian where one is needed throws `ArgumentError("xc: ...")` naming the functional (fail fast).

### 5.4 Implicit solves

Becke-Roussel hole parameter: a root of a monotone function of x. The explicit variants avoid it. About 10 IDs need the root. Handling by Taylor-lifted Newton: solve the value in plain arithmetic to convergence, then apply Newton steps on `Taylor` numbers; each step doubles the number of correct coefficients, so ceil(log2(order+1)) steps give a derivative-correct root through order 4. No hand derivative is written; the implicit-function derivative falls out of the AD arithmetic. The step count is fixed (no data-dependent loop) so dense loops keep vectorizing. Whether this meets the speed rule is measured in G3 before its kernels are written; the plan's G3 gate is the standard speed rule.

### 5.5 Not a pointwise energy of one density

- LB94-type potentials (`GGA_X_LB`, `GGA_X_LBM`, `GGA_X_FD_LB94`, `GGA_X_FD_REVLB94`): Libxc exposes a potential, not an energy density, for some of them. Scope decided in G4.0 from the papers and the public functionals page: the potential is the definition, so a formula for `vrho` is implemented directly (the one place a potential is written by hand because it is not the derivative of any energy), and orders above 1 are reported as unavailable the way Libxc flags them. Recommended and to be confirmed by the user at G4.0.
- Electron-proton correlation (`LDA_C_EPC17`, `EPC17_2`, `EPC18_1`, `EPC18_2`): needs a second density input in the paper form. Scope decided in G4.0 from the paper and the public documentation of the Libxc call.
- Particle-number dependent kinetic functionals (`GGA_K_ABSP1` to `ABSP4`): one extra scalar parameter. Libxc passes such values through external parameters (`xc_func_set_ext_params`); the ABI stores them as functional fields (G5).

IDs that cannot be provided stay `not_written`, are listed with the reason in the progress table, and count against N. Nothing is silently dropped.

### 5.6 Nonlocal combinations

Libxc's VV10 IDs (10 IDs) are the local part plus the nonlocal coefficients (`xc_nlc_coef`); the nonlocal sum is done by the host program. An ID counts under Libxc's own semantics: local part matching Libxc plus the coefficients reported. PureXC's VV10 kernel exists for Track B; it is not part of an ID's count. Task 0 confirms the semantics from the public `xc.h`. The local parts ride on the families they come from (SCAN variants, B97 series).

## 6. The C ABI and the Julia API

### 6.1 C ABI

Surface: the functions of the public `xc.h` that Libxc 7.0.0 builds: lifecycle (`xc_func_alloc`, `xc_func_init`, `xc_func_end`, `xc_func_free`), information (`xc_func_get_info`, `xc_functional_get_name`, `xc_functional_get_number`, `xc_available_functional_numbers`, the `xc_func_info_get_*` family), configuration (`xc_func_set_dens_threshold`, `xc_func_set_ext_params`, `xc_func_set_ext_params_name`, the hybrid and range-separation and nonlocal coefficient getters), and evaluation (`xc_lda`, `xc_gga`, `xc_mgga` and the `_exc`, `_vxc`, `_exc_vxc`, `_fxc`, `_exc_vxc_fxc` forms with Libxc's output layouts for the restricted and polarized cases). Orders 3 and 4 (`kxc`, `lxc`) are a later, optional task: AD provides them but Libxc_jll 7.0.0 is built without them, so nothing compares against them.

Structures: `xc_func_type` and `xc_func_info_type` must have Libxc's layouts, since callers read fields directly. The layout comes from the public header. The hard requirement is ABI compatibility: a program compiled against Libxc's own `xc.h` links against and runs with PureXC's library unchanged. The repository ships its own `xc.h`-compatible header (written from the public API facts: names, signatures, structure layouts, constants; no text copied from Libxc's header, which is MPL-2.0 while PureXC is MIT). Compatibility is shown by a test that compiles a small C program against the real local Libxc `xc.h` (never committed) and links PureXC's library, plus symbol, layout and output comparison (plan A0.2, A1, A4).

Evaluation entries are thin: they wrap caller pointers in an isbits array type (no Julia heap allocation) and call `xc_evaluate!`, which is already `:noalloc`. Rule from experience on this project: a `@ccallable` entry that allocates deadlocks the GC when called from foreign threads (rayon); every entry is allocation-free, the library does a warm-up call on first `xc_func_init`, and a C test calls it from several `pthread`s.

Dispatch: the ID selects one precompiled specialization per (family, spin, order, number type). Under `--trim=safe` the table is a vector of function pointers built at compile time, not a runtime `Dict` of closures. The size and build time of the library across all done IDs is a measured risk (plan A0.3); a shape compiles once however many IDs use it.

Exposure rule (user ruling): the library exposes every `written` ID. For an ID whose registry status is not `done`, `xc_func_init` emits a notice that the functional has not been optimized yet, naming the ID: once per ID per process, at setup, never in an evaluation entry. The evaluation entries stay allocation-free and trim-safe; the notice is printed by the init path only. The C library prints it through libc (`fputs` to stderr via `ccall`, with a preallocated message built at compile time per ID, so no Julia heap allocation or `LazyString` in a trimmed binary); the once-per-ID flag is a per-ID byte in a static table, set with an atomic test-and-set so concurrent first inits print once. The Julia API emits the same text with `@info` (maxlog = 1 per ID) in the constructor, not in `xc_evaluate!`. An ID with status `not_written` returns Libxc's "unknown functional" code from `xc_func_init` and prints one line naming the ID; nothing falls back silently.

Built with JLW from the `@ccallable` definitions; JLW produces the build and wrapper; the ABI names and layouts are Libxc's. Users compile against Libxc's own `xc.h` or against the repository's `xc.h`-compatible header; JLW's generated header is neither.

### 6.2 Julia API

Two parts:

- **Compatibility proof for Libxc.jl itself.** Libxc.jl runs unchanged against PureXC's shared library, in a child process, by pointing its library at the PureXC build (local test, not CI). This proves the ABI for a client that is not ours.
- **Native module `PureXC.LibxcAPI`** with Libxc.jl's names and semantics (`Functional`, `evaluate`, `evaluate!`, identifier and name lookups, kinds and families), implemented on the registry and `xc_evaluate!` with no shared library. A package named `Libxc` is not created (name belongs to the registered package). The API list comes from Libxc.jl's documentation and runtime introspection (`names`, docstrings); its source files are not opened.

The existing native API (`functional`, `xc_derivatives`, `xc_evaluate!`) remains the primary Julia interface.

## 7. The batch pipeline

A batch is the unit of work: one family (or a few related small families) with its kernels, table and proofs. Steps and who runs what:

| Phase | Content | Hosts | Not done until |
|---|---|---|---|
| W Write | spec and table (room 1); kernels and tests (room 2); one review per task | any | |
| L Local proofs | filtered tests of the batch's files; StrictModeTest signatures and code-shape check of every timed kernel; mutation (new math only); smoke speed check | Mac, the Linux test host for tests | |
| P Push | one push to main per batch; CI is the full-suite gate; status set to `written` | | CI green |
| S Sweep | one run of the sweep script over the batch's IDs against Libxc (orders 0 to 2, restricted and polarized, Float64 and Float32 where Float32 is supported) | the Linux timing host (KNOWN pins), the Mac | every ID passes or has an explained, pinned KNOWN |
| H Hash | code-shape hash per shape and host (`bench/hashes.jl`), groups IDs into shapes | both | shapes recorded |
| T Time | one `--timing` run per machine over one representative cell set per shape; per-ID ratio from the cached reference times; merge records | the Linux timing host (clock-capped), the Mac | every cell meets the rule |
| F Fix | speed-fix a failing shape, re-time that shape only; a changed hash re-runs its proofs | | |
| R Record | progress table, speed records, docs, dashboard, phase log | | |

Rules:

- Batches land on main marked `written` ("not done"), per user decision 2. The marker is data in the registry plus a docs table; a `written` ID is exposed by the library and the Julia API with a one-time not-optimized notice at setup, so no unproved ID is presented as finished.
- One sweep script, one hash run, one timing run per machine per batch: the queue contention measured in the audit (91 h of waiting against 44 h of running) came from many small jobs. Phases S, H, T are each one job per host per batch.
- Reference times (Libxc and rustxc) are cached static data (existing cache files keyed by cell name); a batch measures them once for its IDs at its first timing run, on each machine.
- A failing speed cell is a stop for that shape; it is fixed or redesigned, never accepted, and it never blocks other families' batches.
- Never time a shape before its kernel passes StrictModeTest `test_signatures (:typestable, :noboxing)` and the code-shape check; kernels live in a module with `@strict_policy` from the start.
- Write-time guard (user decision 3): a new kernel copies the structure of the nearest proven-fast kernel. A warm smoke check (a few seconds, Chairmarks medians in one session, against cached reference times) runs before push and flags any shape below 1.5 times Libxc for review. It is not a gate and is not recorded as a speed result.

Hosts: the Mac runs tests, builds and the Mac timing; the Linux test host runs tests and PureXC-only sweeps (no Libxc, rustxc or timing); the Linux timing host runs Linux timing and Libxc sweeps under the clock cap. Three to four families run in parallel in their own worktrees. Mac jobs: at most 20 GB total by measured peak RSS and at most two heavy jobs, all through `xcjob`. the Linux timing host's timing is one lock holder at a time, FIFO by batch.

## 8. Progress and the "done" rule

`bench/progress.jl` computes, from committed records only:

ID is done if and only if all of the following hold:

1. its registry row is `written` and its table row constructs on the current commit;
2. the sweep record for the commit's hash of the ID's code has no failed ID entry (agreement with Libxc at orders 0 to 2, or a pinned KNOWN with its recorded cause);
3. its shape's code-shape hash equals the hash of the timed representative on both hosts;
4. every cell of the ID (Float64 and Float32, restricted and polarized, orders 0 to 2) has per-ID speed-up at least 1.75 against Libxc and at least 1.05 against rustxc (or Libxc only where rustxc lacks the ID), on both hosts, from the merged speed records.

`status = "done"` in the registry is written by the script, not by hand; a test fails if the committed `done` set differs from the script's output. N is the number of `done` IDs; the denominator is 678. N appears in `docs/src/progress.md` and in the dashboard artifact ("PureXC Speed Record", edited in place at each batch record, never a new artifact). Track B stays "methods X of 15" and is never combined with N.

The per-ID speed-up is reference time of that ID divided by the PureXC time of its shape's representative cell. IDs of one shape differ only in table values, so the identical hash (item 3) is what lets one representative stand for the shape; a hash that differs makes the ID its own shape and it is timed itself.

## 9. Measurement of the process

Every batch keeps a phase log (`PureXC/bench/results/batches/<batch>.toml`) with start, end and queue wait of each phase W, L, P, S, H, T, F, R, per host. The pilot's log is the basis for re-planning (plan Task 1.9, decision point DP1). Projected costs from the audit (estimated): a new shape about 15 h wall, a variant ID about 1 h wall when its family is landed and proved as a batch (3 to 4 h at the old per-ID process). Over 252 shapes and 399 variants these give about 4,200 h wall against about 5,200 h; the pilot tests whether the variant figure holds.

## 10. Risks

| Risk | Where it shows | Mitigation |
|---|---|---|
| Parameter-table transcription errors | sweep disagreement on one ID | the sweep is the proof for table values; spec rows hold independent Libxc values |
| Shapes whose per-point cost differs between IDs of one hash | per-ID ratio below target while the representative passes | a per-ID smoke time in each T run; a failing ID becomes its own shape |
| Library size and build time of 678 IDs under trim | A0.3 spike | measure on the pilot IDs; if superlinear in IDs, shard the dispatch table per family and link statically |
| Speed misses at first timing | pilot success measure S3 | guard (section 7); DP1 re-plan |
| Special-function and Laplacian work is not estimable | G batches | each opens with a design and measurement step; ranked last |
| Reference cost differs by ID | per-ID ratio varies | the reference is measured per ID, not inherited from a family |
| Queue contention | audit: 91 h waiting | consolidated per-batch jobs, the Linux test host for tests, FIFO timing lock |

## 11. Decisions

Ruled by the user on 2026-12-17 after review of the first draft; each is binding.

| # | Decision |
|---|---|
| Q1 | The pilot excludes the HJS-B97x pair (HJS hole machinery, batch G1) and `GGA_XC_EDF1` if its paper form is not the B97 series; the member list is fixed in the pilot's Step 0 before work starts |
| Q2 | Pilot success measures S1 to S5 and their thresholds as in the plan (about 72 h wall, 80 % of shapes passing at first timing, at most 1 h per variant ID, test and CI cost limits) |
| Q3 | The library and the Julia API expose every `written` ID; an ID not yet `done` prints a one-time "not optimized yet" notice at setup, never in an evaluation entry (section 6.1) |
| Q4 | IDs of one hash-identical shape count on the representative's measured cells plus hash equality plus their own per-ID ratio from cached reference times (section 8) |
| Q5 | The repository ships its own `xc.h`-compatible header; the hard requirement is that a program compiled against Libxc's own `xc.h` links and runs with the library unchanged, shown by a test (section 6.1) |
| Q6 | "The Libxc.jl API" means Libxc.jl run unchanged against the library plus a native `PureXC.LibxcAPI` module; the API list comes from documentation and runtime introspection, not Libxc.jl's source (section 6.2) |
| Q7 | The 10 VV10 IDs count under Libxc's semantics (local part plus nonlocal coefficients); the nonlocal kernels stay in Track B (section 5.6) |
| Q8 | New special functions (erfc, E1, Lambert W, Airy) are added to PureTaylor as Taylor recurrences from their defining ODEs, with PureTaylor's gates (section 5.2) |
| Q9 | Scope of the LB94 family and the two-density EPC IDs stays open: asked of the user at G4.0 with a recommendation (section 5.5) |
| Q10 | Orders 3 and 4 in the ABI are an optional last task after orders 0 to 2 (section 6.1) |
| Q11 | The ABI call overhead over the Julia call is measured and reported, not gated |
| Q12 | Reference times of a batch's IDs are measured per batch at its first timing run, not for all 678 up front (section 7) |
| Q13 | `wb97x_d` is not refactored onto the family kernels in the pilot; its cells stay hash-identical |
| Q14 | `AGENTS.md`'s two-room rule stays as it is; papers come first and Libxc source is a last resort, with the reason recorded in the family spec (section 3) |
| Q15 | The write-time smoke check is advisory: a shape below 1.5 times Libxc is reviewed before push; the number is never recorded as a speed result (section 7) |
