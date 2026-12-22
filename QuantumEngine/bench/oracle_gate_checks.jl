# Checks of the speed gate's guards on fixed JSON lines, without running either arm:
#
#     QUANTUM_ENGINE_BASIS_DIR=<dir> julia --project=QuantumEngine/bench --depwarn=error QuantumEngine/bench/oracle_gate_checks.jl
#
# The `scf_rik` row is compared with the oracle's `scf_rhf` lines (`ORACLE_STAND_IN`), so its
# energy is checked by its RI-exchange bound alone; every other row keeps the `TOL_CHECK`
# comparison of `guard_group`. The energies are the ones the gate measured on water
# (QuantumEngine's RI-K at energy_tol 1e-8, the oracle's exact RHF).

include(joinpath(@__DIR__, "oracle_gate.jl"))
include(joinpath(@__DIR__, "libxc_reference.jl"))
using Test
using StrictModeTest: test_signatures

const E_RIK = -75.98395783490373
const E_ORACLE_RHF = -75.98399646745439
const RIK_AUX = "def2-universal-jkfit"

line(arm, build, aux, kernel, e) = Dict{String, Any}(
    "arm" => arm, "build" => build, "aux" => aux, "kernel" => kernel, "count" => 0, "check" => e,
)

@testset "json_lines: an error shows no value of the environment" begin
    env = merge(ENV, Dict("QE_CHECK_VARIABLE" => "hidden value"))
    message(cmd) = try
        json_lines(cmd)
        ""
    catch
        sprint(showerror, current_exceptions())
    end
    failed, absent = message(setenv(`sh -c "exit 3"`, env)), message(setenv(`qe-check-no-such-program`, env))
    @test occursin("exit code 3", failed) && occursin("variables set: QE_CHECK_VARIABLE", failed)
    @test occursin("qe-check-no-such-program", absent)
    @test !any(m -> occursin("hidden value", m) || occursin(ENV["PATH"], m), (failed, absent))
    @test json_lines(setenv(`sh -c "printf '{\"a\": \"%s\"}\\nx\\n' \"\$QE_CHECK_VARIABLE\""`, env)) == [Dict("a" => "hidden value")]
end

@testset "oracle gate guards" begin
    rik = gate_run("water", RIK_AUX, 1, ("scf_rik",); scf = scf_settings("water", "scf_rik"))
    stand_in = oracle_run(rik)
    @test only(stand_in.kernels) == "scf_rhf" && stand_in.aux === nothing

    # The oracle's lines as `oracle_lines` labels them: the stand-in's kernel renamed to `scf_rik`.
    entry = Dict{String, Any}("lines" => [line("oracle", "release", nothing, "scf_rhf", E_ORACLE_RHF)])
    lines = [line("qe", "julia", RIK_AUX, "scf_rik", E_RIK); oracle_lines(rik, entry)]
    @test only(l["kernel"] for l in lines[2:end]) == "scf_rik"

    @testset "scf_rik: no TOL_CHECK comparison" begin
        @test !relclose(E_RIK, E_ORACLE_RHF, TOL_CHECK)
        @test isempty(guard_group(lines, "water", NOCC["water"], 1))
    end

    @testset "scf_rik: the RI-exchange bound" begin
        qe = [l for l in lines if l["arm"] == "qe"]
        @test isempty(whole_scf_guard(rik, qe))
        e_exact = GUARD_ENERGIES[("water", nothing, "exact")]
        bound = RIK_EXCHANGE_BOUND[RIK_AUX]
        @test abs(E_RIK - e_exact) <= bound
        for e in (e_exact + 1.01 * bound, e_exact - 1.01 * bound)
            problems = whole_scf_guard(rik, [line("qe", "julia", RIK_AUX, "scf_rik", e)])
            @test length(problems) == 1 && occursin("RI fitting bound", only(problems))
        end
    end

    @testset "other rows keep TOL_CHECK" begin
        for (kernel, aux) in (("scf_rhf", nothing), ("scf_rij", RIK_AUX), ("roothaan", nothing))
            ls = [line("qe", "julia", aux, kernel, E_RIK), line("oracle", "release", aux, kernel, E_ORACLE_RHF)]
            problems = guard_group(ls, "water", NOCC["water"], 1)
            @test length(problems) == 1 && startswith(only(problems), "$kernel check:")
            ls[1]["check"] = E_ORACLE_RHF * (1 + TOL_CHECK / 2)
            @test isempty(guard_group(ls, "water", NOCC["water"], 1))
        end
        # A known oracle defect row skips the check, as before.
        ls = [line("qe", "julia", RIK_AUX, "scf_rijk", E_RIK), line("oracle", "release", RIK_AUX, "scf_rijk", E_ORACLE_RHF)]
        @test isempty(guard_group(ls, "water", NOCC["water"], 1))
        # The count is still compared on the stand-in row.
        ls = deepcopy(lines)
        ls[1]["count"] = 1
        @test length(guard_group(ls, "water", NOCC["water"], 1)) == 1
    end

    @testset "scf_rhf: the oracle-Boys guard" begin
        # Its untimed run reads the oracle-Boys module's functions, which are defined after
        # `whole_scf_guard` is compiled; under `--depwarn=error` a stale-world access throws here.
        rhf = gate_run("water", nothing, 1, ("scf_rhf",); scf = scf_settings("water", "scf_rhf"))
        @test isempty(whole_scf_guard(rhf, Dict{String, Any}[]))
    end

    @testset "dft groups in measure" begin
        # The kernels of `QE_DFT_ROW_KERNELS` are measured on their rows: their QuantumEngine arms
        # take the rows' arguments, and the `mp2` rows are not whole-SCF rows although they carry the SCF
        # settings of their reference.
        @test QE_DFT_ROW_KERNELS == ("grid", "vxc_rks", "vxc_uks", "mp2", "scf_dft", "g_nuc", "g_xc_rks", "g_xc_uks", "g_total")
        @test all(in((QE_DFT_ROW_KERNELS..., GEOMETRY_KERNELS..., VIBRATIONS_KERNELS..., DYNAMICS_KERNELS..., SOLVATION_KERNELS..., ANALYSIS_KERNELS..., CORRELATION_KERNELS..., RESPONSE_KERNELS..., DISPERSION_KERNELS..., EMBEDDING_KERNELS...)), NO_QE_ARM)
        # 15 vibrations runs: the 30 cache entries of the release and native builds.
        @test length(vibrations_runs()) == 15
        @test length.((dynamics_runs(), solvation_runs(), analysis_runs(), correlation_runs(), embedding_runs(), dispersion_runs())) == (10, 10, 37, 30, 10, 4)
        # `response_runs` reads a Hessian cached for the CPU it runs on, so its rows are counted instead.
        @test length(RESPONSE_ROWS) * length(RESPONSE_THREADS) == 22
        # The grid and XC matrix rows: the grid takes its level only, the XC rows the SCF settings of
        # the density they start from.
        runs = measure_runs(["grid", "vxc_rks", "vxc_uks"], nothing, nothing, nothing, dft_runs())
        @test length(runs) == 22
        @test all(r -> isnothing(r.scf) && r.dft == (; grid_level = r.dft.grid_level), (r for r in runs if only(r.kernels) == "grid"))
        uks = [r for r in runs if only(r.kernels) == "vxc_uks"]
        @test length(uks) == 2 && all(r -> r.case == "o2" && r.scf.reference == "uks" && r.scf.multiplicity == 3, uks)
        @test all(r -> r.scf.reference == "rks" && r.scf.multiplicity == 1, (r for r in runs if only(r.kernels) == "vxc_rks"))
        @test all(r -> "--grid-level" in run_args(r), runs)
        # The XC matrix rows need no `grid` entry: their count is 0 in both arms.
        @test all(r -> isempty(with_xc_counts(r, "release", [])), (r for r in runs if only(r.kernels) != "grid"))
        runs = measure_runs(["mp2"], nothing, nothing, nothing, [scf_runs(); dft_runs()])
        @test length(runs) == 6 && all(r -> only(r.kernels) == "mp2" && r.aux == "def2-svp-jkfit", runs)
        @test sort!(unique(r.case for r in runs)) == ["benzene", "o2", "water"]
        @test sort!(unique(r.threads for r in runs)) == [1, 4]
        @test !any(whole_scf_run, runs)
        @test isnothing(check_guard_inputs(runs))
        @test all(whole_scf_run, r for r in scf_runs() if !isnothing(r.scf))
    end
end

@testset "a call over SLOW_NS is the only sample" begin
    # A stub whose calls take longer than `SLOW_NS`: one timed call after the warm-up.
    calls = Ref(0)
    slow() = (calls[] += 1; sleep(1.05 * SLOW_NS / 1.0e9))
    mn, md = time_calls(slow, REPS)
    @test calls[] == 2 && length(LAST_SAMPLES) == 1 && mn == md == only(LAST_SAMPLES) > SLOW_NS
    time_calls(() -> nothing, REPS)
    @test length(LAST_SAMPLES) == REPS

    # A first call over `SLOW_NS` that is compilation (the second call is fast) does not make the kernel slow:
    # it keeps its `REPS` samples.
    first_call = Ref(true)
    compiling() = (first_call[] && (first_call[] = false; sleep(1.05 * SLOW_NS / 1.0e9)); nothing)
    time_calls(compiling, REPS)
    @test length(LAST_SAMPLES) == REPS && maximum(LAST_SAMPLES) < SLOW_NS
    first_call[] = true
    time_calls(() -> 0, _ -> compiling(), REPS)
    @test length(LAST_SAMPLES) == REPS

    # The single-sample kernel is not timed in later rounds; the others are.
    ls = [
        Dict{String, Any}("kernel" => "ri_j", "samples_ns" => [3_000_000_000]),
        Dict{String, Any}("kernel" => "overlap", "samples_ns" => collect(1:REPS)),
    ]
    @test timed_again(("ri_j", "overlap"), ls) == ["overlap"]
end

@testset "each oracle commit's kernels run on that commit's binary" begin
    # The SCF step group mixes kernels timed at be9ed6b with `populations`, timed at 8871d5f1.
    ks = collect(SCF_STEP_KERNELS)
    both = Dict((c, b) => "$(c[1:7])-$b" for c in (ORACLE_BE9ED6B, ORACLE_8871D5F) for b in BUILDS)
    batches = oracle_batches(ks, "native", both)
    @test sort([c for (c, _, _) in batches]) == sort([ORACLE_BE9ED6B, ORACLE_8871D5F])
    for (c, binary, kernels) in batches
        @test binary == "$(c[1:7])-native" && all(k -> kernel_oracle_commit(k) == c, kernels)
    end
    @test sort(reduce(vcat, [k for (_, _, k) in batches])) == sort(ks)
    only8871 = filter(p -> first(p)[1] == ORACLE_8871D5F, both)
    @test_throws "stands at $ORACLE_BE9ED6B; no native harness binary is built on it" oracle_batches(ks, "native", only8871)
end

@testset "peak resident set size of a process" begin
    lines, rss = json_lines_maxrss(`printf '{"a": 1}\n{"peak_rss_bytes": 5}\n'`)
    @test only(lines)["a"] == 1 && rss == 5
    @test_throws "is not its peak resident set size" json_lines_maxrss(`echo '{"a": 1}'`)
end

@testset "whole-SCF rows without an oracle arm" begin
    runs = qe_only_runs()
    @test sort(unique((r.case, only(r.kernels)) for r in runs)) ==
        [("cucl4", "scf_rohf"), ("cucl4", "scf_uhf"), ("o2", "scf_rohf"), ("o2", "scf_roks"), ("zncl4", "scf_rhf")]
    @test sort(unique(r.threads for r in runs)) == [1, 4]
    @test all(qe_only, runs) && !any(qe_only, scf_runs())
    # They never enter the oracle's groups: no cache key, no drive.
    @test isempty(measure_runs(["scf_rohf"], nothing, nothing, nothing, scf_runs()))
    @test length(measure_runs(["scf_rohf"], nothing, nothing, nothing, [scf_runs(); qe_only_runs()])) == 4
    @test scf_settings("o2", "scf_rohf") == (reference = "rohf", multiplicity = 3, scf_convergence = SCF_CONVERGENCE)
    @test scf_settings("cucl4", "scf_rohf") == (reference = "rohf", multiplicity = 2, scf_convergence = SCF_CONVERGENCE)
    # The restricted open-shell Cu run starts from the default guess with Newton steps.
    let mol = first(arm_case("cucl4")), s = scf_start("cucl4", "scf_rohf", mol)
        @test s.options == (; max_iterations = 200, newton_below = 1.0e-2) && isempty(s.guess)
    end
    @test scf_settings("cucl4", "scf_uhf").multiplicity == 2
    @test "--jk" in run_args(first(runs)) && "packed" in run_args(first(runs))
    @test !("--jk" in run_args(first(scf_runs())))

    run(case, kernel) = first(r for r in runs if r.case == case && only(r.kernels) == kernel && r.threads == 1)
    qline(kernel, e, samples, iterations) = merge(
        line("qe", "julia", nothing, kernel, e),
        Dict{String, Any}("samples_ns" => samples, "iterations" => iterations, "maxrss_bytes" => 1, "jk" => "packed"),
    )
    E_CU, E_ZN = QE_ONLY_ENERGY[("cucl4", "scf_uhf")], QE_ONLY_ENERGY[("zncl4", "scf_rhf")]

    @testset "the recorded energy of an unrestricted or restricted row" begin
        @test isempty(qe_only_guard(run("cucl4", "scf_uhf"), [line("qe", "julia", nothing, "scf_uhf", E_CU)]))
        @test isempty(qe_only_guard(run("zncl4", "scf_rhf"), [line("qe", "julia", nothing, "scf_rhf", E_ZN)]))
        for e in (E_CU + 1.01e-8, E_CU - 1.01e-8)
            problems = qe_only_guard(run("cucl4", "scf_uhf"), [line("qe", "julia", nothing, "scf_uhf", e)])
            @test length(problems) == 1 && occursin("recorded energy", only(problems))
        end
    end

    @testset "a restricted open-shell energy lies above the unrestricted one" begin
        e_uhf = ROHF_ABOVE["o2"]
        @test isempty(qe_only_guard(run("o2", "scf_rohf"), [line("qe", "julia", nothing, "scf_rohf", e_uhf + 0.01)]))
        problems = qe_only_guard(run("o2", "scf_rohf"), [line("qe", "julia", nothing, "scf_rohf", e_uhf - 1.01 * ROHF_ABOVE_TOL)])
        @test length(problems) == 1 && occursin("below the unrestricted energy", only(problems))
        @test ROHF_ABOVE["cucl4"] == E_CU
        @test isempty(qe_only_guard(run("cucl4", "scf_rohf"), [line("qe", "julia", nothing, "scf_rohf", E_CU + 0.003)]))
        problems = qe_only_guard(run("cucl4", "scf_rohf"), [line("qe", "julia", nothing, "scf_rohf", E_CU - 1.01 * ROHF_ABOVE_TOL)])
        @test length(problems) == 1 && occursin("below the unrestricted energy", only(problems))
    end

    @testset "cells: per-iteration times and the ratio to the unrestricted row" begin
        # The unrestricted row of O2 is the oracle's group (`scf_runs`), timed alongside.
        uhf_o2 = first(r for r in scf_runs() if r.case == "o2" && only(r.kernels) == "scf_uhf" && r.threads == 1)
        lines = Dict(
            run("cucl4", "scf_uhf") => [qline("scf_uhf", E_CU, [100, 300, 200], 10)],
            run("o2", "scf_rohf") => [qline("scf_rohf", ROHF_ABOVE["o2"] + 0.01, [500, 700, 600], 20)],
            run("cucl4", "scf_rohf") => [qline("scf_rohf", E_CU + 0.003, [150, 150, 150], 15)],
            uhf_o2 => [qline("scf_uhf", ROHF_ABOVE["o2"], [100, 300, 200], 10)],
            run("zncl4", "scf_rhf") => [qline("scf_rhf", E_ZN, [50, 50, 50], 5)],
        )
        table, failed = qe_only_cells(filter(qe_only, collect(keys(lines))), lines)
        @test isempty(failed) && length(table) == 4
        cell(case, kernel) = only(r for r in table if r.case == case && r.kernel == kernel)
        @test cell("cucl4", "scf_uhf").t_qe_ns == 200 && cell("cucl4", "scf_uhf").ns_per_iteration == 20
        @test cell("o2", "scf_rohf").ns_per_iteration == 30 && cell("o2", "scf_rohf").vs_uhf == 1.5
        @test cell("cucl4", "scf_rohf").ns_per_iteration == 10 && cell("cucl4", "scf_rohf").vs_uhf == 0.5
        @test isnothing(cell("cucl4", "scf_uhf").vs_uhf) && isnothing(cell("zncl4", "scf_rhf").vs_uhf)
        @test all(r -> isnothing(r.t_oracle_ns) && isnothing(r.speedup), table)
        # A guard failure removes the cell and is listed.
        lines[run("zncl4", "scf_rhf")] = [qline("scf_rhf", E_ZN + 1.0, [50], 5)]
        table, failed = qe_only_cells(filter(qe_only, collect(keys(lines))), lines)
        @test length(failed) == 1 && !any(r -> r.case == "zncl4", table)
        # The verdict has no speed-up to gate: a cell without an oracle arm is not a stop.
        @test isempty([r for r in table if !isnothing(r.speedup) && !(r.speedup > 1)])
    end
end

@testset "the J/K path is chosen once per group in a process" begin
    empty!(JK_CHOICES)
    args = ["arm", "--case", "water", "--threads", "1", "--multiplicity", "1", "--scf-convergence", "1e-8"]
    calls = Ref(0)
    choose() = (calls[] += 1; "direct")
    @test chosen_jk_path(args, "scf_rhf", choose) == "direct"
    @test chosen_jk_path(args, "scf_rhf", () -> error("chosen twice")) == "direct"
    @test calls[] == 1
    @test chosen_jk_path(args, "scf_uhf", choose) == "direct" && calls[] == 2
    empty!(JK_CHOICES)
end

@testset "qe_batch_lines runs every round of every group in one process per thread count" begin
    env = copy(ENV)
    env["QUANTUMENGINE_COMMIT"] = qe_commit()
    water = gate_run("water", nothing, 1, ("scf_rhf",); scf = scf_settings("water", "scf_rhf"))
    o2 = gate_run("o2", nothing, 1, ("scf_uhf",); scf = scf_settings("o2", "scf_uhf"))
    lines = qe_batch_lines([(water, ["scf_rhf"]), (o2, ["scf_uhf"])], env)
    for (run, kernel) in ((water, "scf_rhf"), (o2, "scf_uhf"))
        ls = lines[run]
        timed = [l for l in ls if get(l, "kernel", "") == kernel]
        @test count(l -> haskey(l, "nelec_check"), ls) == ROUNDS && length(timed) == ROUNDS
        @test all(l -> l["case"] == run.case && l["threads"] == 1 && length(l["samples_ns"]) == REPS, timed)
        @test length(unique(l["jk"] for l in timed)) == 1
        @test length(unique(l["iterations"] for l in timed)) == 1
    end
end

@testset "measure selects every g_total and g_nuc row" begin
    runs = gradient_runs(mktempdir())
    @test length(measure_runs(["g_total"], nothing, nothing, nothing, runs)) == count(r -> "g_total" in r.kernels, runs) == 18
    @test length(measure_runs(["g_nuc"], nothing, nothing, nothing, runs)) == 2
    hf = measure_runs(["g_total"], nothing, nothing, nothing, runs, "none")
    @test length(hf) == 6 && all(r -> !haskey(r.dft, :functional), hf)
end

@testset "measure narrows the runs to one functional" begin
    runs = gradient_runs(mktempdir())
    pbe = measure_runs(["g_xc_rks"], "water", nothing, nothing, runs, "pbe")
    @test length(pbe) == 4 && all(r -> r.dft.functional == "pbe" && r.case == "water", pbe)
    @test !any(r -> get(r.dft, :functional, nothing) == "tpss", pbe)
    @test any(r -> get(r.dft, :functional, nothing) == "tpss", measure_runs(["g_xc_rks"], "water", nothing, nothing, runs))
    @test isempty(measure_runs(["g_xc_rks"], "water", nothing, nothing, runs, "nosuchfunctional"))
    @test isempty(measure_runs(["g_nuc"], "water", nothing, nothing, runs, "pbe"))
end

@testset "XC gradient point counts come from the cached grid entry" begin
    lines = [line("oracle", "release", nothing, "g_xc_rks", 0.0), line("oracle", "release", nothing, "other", 0.0)]
    out = set_xc_counts(lines, 4321)
    @test out[1]["count"] == 4321 && iszero(out[2]["count"])
    @test with_xc_counts(gate_run("water", nothing, 1, ("g_one",)), "release", lines) === lines
    missing_level = gate_run("water", nothing, 1, ("g_xc_rks",); dft = (; functional = "pbe", grid_level = 99))
    @test_throws "no oracle grid entry" xc_grid_count(missing_level, "release")
end

@testset "override rows: the Libxc-backed guard" begin
    runs = dft_runs()
    run(kernel, case, functional) = first(r for r in runs if only(r.kernels) == kernel && r.case == case && get(r.dft, :functional, nothing) == functional && r.threads == 1)
    gruns = gradient_runs(mktempdir())
    grun(level) = first(
        r for r in gruns if only(r.kernels) == "g_xc_rks" && r.case == "water" && get(r.dft, :functional, nothing) == "b3lyp" &&
            get(r.dft, :grid_level, nothing) == level
    )

    @testset "the list" begin
        @test length(ORACLE_OVERRIDES) == 16
        @test all(e -> haskey(e, "libxc_value") ? e["libxc_version"] == "7.2.0" && isfinite(e["libxc_value"]) : haskey(e, "qe_value") ? isfinite(e["qe_value"]) : all(isfinite, values(e["qe_value_by_cpu"])), values(ORACLE_OVERRIDES))
        @test sort([(k[1], k[2], k[3], k[5]) for k in keys(ORACLE_OVERRIDES)]) == [
            ("g_total", "o2", "", ""), ("g_total", "o2", "pbe", ""), ("g_total", "water", "", "rijk"), ("g_total", "water", "b3lyp", ""),
            ("g_total", "water", "pbe", ""), ("g_total", "water", "pbe", "rij"), ("g_total", "water", "pbe0", ""), ("g_total", "water", "tpss", ""), ("g_xc_rks", "benzene", "b3lyp", ""),
            ("g_xc_rks", "benzene", "b3lyp", ""), ("g_xc_rks", "water", "b3lyp", ""), ("g_xc_rks", "water", "b3lyp", ""), ("scf_dft", "benzene", "pbe", ""), ("scf_dft", "o2", "pbe", ""),
            ("scf_dft", "water", "pbe", ""), ("scf_dft", "water", "pbe0", ""),
        ]
        # No other row matches: water b3lyp and b2plyp keep the plain comparison.
        @test isnothing(override_for(run("scf_dft", "water", "b3lyp"), "scf_dft"))
        @test isnothing(override_for(run("scf_dft", "water", "b2plyp"), "scf_dft"))
        @test isnothing(override_for(run("scf_dft", "water", "pbe"), "g_xc_rks"))
        @test isempty(override_for(run("scf_dft", "benzene", "pbe"), "scf_dft")["flags"])
        @test isempty(override_for(run("scf_dft", "water", "pbe"), "scf_dft")["flags"])
        @test_throws "none of variational, independent_reference" read_overrides(
            let p = tempname()
                write(p, replace(read(OVERRIDES_FILE, String), "\"independent_reference\"" => "\"other\""))
                p
            end
        )
    end

    @testset "scf_dft: variational guard" begin
        r = run("scf_dft", "water", "pbe")
        e = override_for(r, "scf_dft")
        e_qe = e["libxc_value"]
        mk(qe, oracle) = [line("qe", "julia", nothing, "scf_dft", qe), line("oracle", "release", nothing, "scf_dft", oracle)]
        tol = TOL_CHECK * abs(e_qe)
        # The plain comparison would reject the row; the override row passes.
        ls = mk(e_qe, e_qe + e["oracle_gap"])
        @test length(guard_group(ls, "water", NOCC["water"], 1)) == 1
        @test isempty(guard_group(ls, "water", NOCC["water"], 1; overridden = ("scf_dft",)))
        @test isempty(override_guard("scf_dft", e, ls))
        # E_QE above E_oracle fails.
        problems = override_guard("scf_dft", e, mk(e_qe, e_qe - 1.0e-9))
        @test any(p -> occursin("variational bound fails", p), problems)
        # A gap other than the recorded one fails, on either side.
        for d in (1.01tol, -1.01tol)
            problems = override_guard("scf_dft", e, mk(e_qe, e_qe + e["oracle_gap"] + d))
            @test length(problems) == 1 && occursin("recorded", only(problems))
        end
        # A QuantumEngine energy away from its Libxc value fails.
        problems = override_guard("scf_dft", e, mk(e_qe + 1.01tol, e_qe + 1.01tol + e["oracle_gap"]))
        @test length(problems) == 1 && occursin("Libxc 7.2.0 value", only(problems))
        # The summary a results row carries.
        s = override_summary(e)
        @test s.justification == "variational" && s.libxc_version == "7.2.0" && isnothing(override_summary(nothing))
    end

    @testset "g_total: guard against the FD-validated QuantumEngine value" begin
        gt(case, ri) = first(r for r in gruns if only(r.kernels) == "g_total" && r.case == case && get(r.dft, :ri, nothing) == ri && r.threads == 1 && !haskey(r.dft, :functional))
        gl(arm, build, kernel, check, energy) = merge(line(arm, build, nothing, kernel, check), Dict{String, Any}("energy" => energy))
        # The plain RHF row keeps the plain comparison; every Kohn–Sham row has an entry with a CPU-keyed value.
        @test isnothing(override_for(gt("water", nothing), "g_total"))
        @test isnothing(override_for(gt("water", "rijk"), "scf_dft"))
        ks = [r for r in gruns if only(r.kernels) == "g_total" && haskey(r.dft, :functional)]
        @test length(ks) == 12 && all(r -> haskey(override_for(r, "g_total"), "qe_value_by_cpu"), ks)
        for e in (override_for(gt("o2", nothing), "g_total"), override_for(gt("water", "rijk"), "g_total"), (override_for(r, "g_total") for r in ks)...)
            # The gradient agrees with the central difference to better than 1e-6 Ha/bohr, at a converged SCF.
            @test e["qe_scf"] == "converged" && 0 < e["fd_max_error"] < 1.0e-6
        end

        @testset "o2: variational" begin
            r = gt("o2", nothing)
            e = override_for(r, "g_total")
            @test e["justification"] == "variational" && isempty(e["flags"]) && !haskey(e, "qe_cutoff")
            v, e_qe = e["qe_value"], -149.5455536891084
            e_or = e_qe + e["oracle_gap"]
            mk(q, qe, o, oe) = [gl("qe", "julia", "g_total", q, qe), gl("oracle", "native", "g_total", o, oe)]
            ls = mk(v, e_qe, 0.0010111723479087143, e_or)
            @test length(guard_group(ls, "o2", NOCC["o2"], 1)) == 1
            @test isempty(guard_group(ls, "o2", NOCC["o2"], 1; overridden = ("g_total",)))
            @test isempty(override_guard("g_total", e, ls))
            problems = override_guard("g_total", e, mk(v, e_qe, 0.0010111723479087143, e_qe - 1.0e-9))
            @test any(p -> occursin("variational bound fails", p), problems)
            tol = TOL_CHECK * abs(e_qe)
            problems = override_guard("g_total", e, mk(v, e_qe, 0.0010111723479087143, e_or + 1.01tol))
            @test length(problems) == 1 && occursin("recorded", only(problems))
            # The recorded gap is below the tolerance, so a gap off by the tolerance on the other side
            # also crosses the variational bound.
            problems = override_guard("g_total", e, mk(v, e_qe, 0.0010111723479087143, e_or - 1.01tol))
            @test any(p -> occursin("recorded", p), problems)
            problems = override_guard("g_total", e, mk(v * (1 + 1.01TOL_CHECK), e_qe, 0.0010111723479087143, e_or))
            @test length(problems) == 1 && occursin("FD-validated value", only(problems))
            @test !occursin("--relative-cutoff", join(qe_args(r), ' ')) && qe_args(r)[(end - 1):end] == ["--scf-stop", "converged"]
        end

        @testset "water RIJK: independent reference at the default cutoff" begin
            r = gt("water", "rijk")
            e = override_for(r, "g_total")
            @test e["justification"] == "independent_reference" && e["flags"] == ["oracle noise-limited at cutoff 0"]
            v = qe_reference(e)
            mk(q, o) = [gl("qe", "julia", "g_total", q, -75.98), gl("oracle", "native", "g_total", o, -75.98)]
            ls = mk(v, v * (1 + e["oracle_gap"]))
            @test isempty(override_guard("g_total", e, ls))
            @test length(guard_group(ls, "water", NOCC["water"], 1)) == 1
            problems = override_guard("g_total", e, mk(v * (1 + 1.01TOL_CHECK), v))
            @test length(problems) == 1 && occursin("FD-validated value", only(problems))
            @test qe_args(r)[(end - 3):end] == ["--relative-cutoff", "default", "--scf-stop", "converged"]
            @test !("--relative-cutoff" in run_args(r))
            @test override_summary(e).qe_value == v && isnothing(override_summary(e).libxc_value)
        end

        # The arm itself, from the arguments the gate gives it, reproduces the stored values.
        @testset "the arm reproduces the stored values" begin
            oracle_boys_module()
            for (case, ri) in (("o2", nothing), ("water", "rijk"))
                r = gt(case, ri)
                a = qe_args(r)
                a[findfirst(==("--reps"), a) + 1] = "1"
                io = IOBuffer()
                Base.invokelatest(_arm, ["--case", case, "--kernels", "g_total", a...], io)
                row = last([to_julia(parse_json_value(l)) for l in split(String(take!(io)), '\n') if startswith(l, '{')])
                @test relclose(row["check"], qe_reference(override_for(r, "g_total")), TOL_CHECK)
                @test isfinite(row["energy"])
            end
        end

        @testset "the RIJK value is stored per CPU model" begin
            e = override_for(gt("water", "rijk"), "g_total")
            by_cpu = e["qe_value_by_cpu"]
            @test sort(collect(keys(by_cpu))) ==
                ["AMD Ryzen 5 7640U w/ Radeon 760M Graphics", "AMD Ryzen AI 7 350 w/ Radeon 860M", "Apple M6"]
            # The values of the three hosts differ by about 4e-7, far above `TOL_CHECK`, so each host's own is picked.
            @test maximum(values(by_cpu)) / minimum(values(by_cpu)) - 1 > 10TOL_CHECK
            try
                for (cpu, v) in by_cpu
                    CPU_MODEL[] = cpu
                    @test qe_reference(e) == v && override_summary(e).qe_value == v
                end
                CPU_MODEL[] = "Unlisted CPU 9000"
                @test_throws "no stored value for Unlisted CPU 9000" qe_reference(e)
                @test_throws "no stored value for Unlisted CPU 9000" override_guard("g_total", e, [line("qe", "julia", nothing, "g_total", 1.0)])
            finally
                CPU_MODEL[] = nothing
            end
        end
    end

    @testset "g_xc_rks: independent reference" begin
        for level in (1, 3)
            e = override_for(grun(level), "g_xc_rks")
            @test e["justification"] == "independent_reference"
            v = e["libxc_value"]
            mk(qe, oracle) = [line("qe", "julia", nothing, "g_xc_rks", qe), line("oracle", "release", nothing, "g_xc_rks", oracle)]
            ls = mk(v, v * (1 + e["oracle_gap"]))
            @test isempty(override_guard("g_xc_rks", e, ls))
            @test length(guard_group(ls, "water", NOCC["water"], 1)) == 1
            problems = override_guard("g_xc_rks", e, mk(v * (1 + 1.01TOL_CHECK), v))
            @test length(problems) == 1 && occursin("Libxc 7.2.0 value", only(problems))
        end
    end
end

@testset "scf_roks is a QE-only row" begin
    runs = [r for r in qe_only_runs() if only(r.kernels) == "scf_roks"]
    @test [r.threads for r in runs] == collect(SCF_THREADS) && all(r -> r.case == "o2" && qe_only(r), runs)
    @test first(runs).scf.reference == "roks"
    @test "--jk" in run_args(first(runs)) && measure_runs(["scf_roks"], nothing, nothing, nothing, qe_only_runs()) == runs
    @test isempty(measure_runs(["scf_roks"], nothing, nothing, nothing, scf_runs()))

    run = first(runs)
    e = QE_ONLY_ENERGY[("o2", "scf_roks")]
    mk(check) = [
        Dict{String, Any}(
            "kernel" => "scf_roks", "arm" => "qe", "check" => check, "iterations" => 13, "jk" => "packed", "samples_ns" => [3, 1, 2],
            "maxrss_bytes" => 1000,
        ),
    ]
    @test isempty(qe_only_guard(run, mk(e)))
    # The recorded energy and the unrestricted bound are separate checks.
    @test length(qe_only_guard(run, mk(e + 2 * SCF_CONVERGENCE))) == 1
    @test length(qe_only_guard(run, mk(ROKS_ABOVE["o2"] - 1.0e-6))) == 2
    @test ROKS_ABOVE["o2"] == override_for(first(r for r in dft_runs() if only(r.kernels) == "scf_dft" && r.case == "o2" && r.threads == 1), "scf_dft")["libxc_value"]
    table, failed = qe_only_cells(runs, Dict(r => mk(e) for r in runs))
    @test isempty(failed) && all(c -> c.kernel == "scf_roks" && isnothing(c.speedup) && c.t_qe_ns == 2 && c.maxrss_qe_bytes == 1000, table)

    # The arm runs the restricted open-shell reference and gives the recorded energy.
    oracle_boys_module()
    a = run_args(run)
    a[findfirst(==("--reps"), a) + 1] = "1"
    io = IOBuffer()
    Base.invokelatest(_arm, ["--case", "o2", "--kernels", "scf_roks", a...], io)
    row = last([to_julia(parse_json_value(l)) for l in split(String(take!(io)), '\n') if startswith(l, '{')])
    @test row["kernel"] == "scf_roks" && abs(row["check"] - e) <= SCF_CONVERGENCE && row["jk"] == "packed" && row["iterations"] > 0
    @test_throws "scf_roks needs a multiplicity above 1" Base.invokelatest(
        _arm, ["--case", "water", "--kernels", "scf_roks", "--threads", "1", "--nocc", "5", "--reps", "1", "--scf-convergence", "1e-8"], IOBuffer()
    )
end

# The oracle's `check` of the geometry kernels on water (the cached `release` arm, 1 thread).
const WATER_GEOMETRY_CHECKS = (
    ("lindh", "", 9, 2418.5993339231386), ("ric_build", "", 3, 2.1486240401456365),
    ("ric_backtransform", "", 3, 0.000174740717801743), ("constraint_step", "0,1", 1, 6.526044708400367),
    ("constraint_step", "0,1;0,2;1,0,2", 3, 6.553504596301936),
)
const H2_OPT_ENERGY = -1.1175058827641564

function arm_line(case, kernel, row_kernel = kernel)
    run = first(r for r in qe_geometry_runs() if r.case == case && only(r.kernels) == row_kernel && r.threads == 1)
    a = run_args(run)
    a[findfirst(==("--reps"), a) + 1] = "1"
    io = IOBuffer()
    oracle_boys_module()
    Base.invokelatest(_arm, ["--case", case, "--kernels", kernel, a...], io)
    return last([to_julia(parse_json_value(l)) for l in split(String(take!(io)), '\n') if startswith(l, '{')])
end

@testset "geometry kernels: the arm does the oracle's work" begin
    for (kernel, spec, count, check) in WATER_GEOMETRY_CHECKS
        run = first(
            r for r in qe_geometry_runs() if r.case == "water" && only(r.kernels) == kernel && r.threads == 1 &&
                (isempty(spec) || r.dft.constraints == spec)
        )
        a = run_args(run)
        a[findfirst(==("--reps"), a) + 1] = "1"
        io = IOBuffer()
        Base.invokelatest(_arm, ["--case", "water", "--kernels", kernel, a...], io)
        row = last([to_julia(parse_json_value(l)) for l in split(String(take!(io)), '\n') if startswith(l, '{')])
        @test row["kernel"] == kernel && row["count"] == count
        @test relclose(row["check"], check, TOL_CHECK)
    end
    @test_throws "constraint_step needs --constraints" geometry_kernel("constraint_step", case_molecule("water"), "", 1)
    # The geometry kernels run with one BLAS thread at any thread count; the other kernels with `threads`.
    head(arm, blas) = Dict{String, Any}(
        "arm" => arm, "build" => "x", "nelec_check" => 2.0, "gap" => 1.0, "julia_threads" => 4, "blas_threads" => blas, "rayon_threads" => 4,
    )
    row(kernel) = Dict{String, Any}("arm" => "qe", "build" => "julia", "kernel" => kernel, "count" => 1, "check" => 1.0)
    @test isempty(guard_group([head("qe", 1), row("lindh")], "h2", 1, 4))
    @test length(guard_group([head("qe", 4), row("lindh")], "h2", 1, 4)) == 1
    @test isempty(guard_group([head("qe", 4), row("overlap")], "h2", 1, 4))
    @test sort!(unique(r.case for r in qe_geometry_runs())) == ["benzene", "h2", "h3", "h3_saddle", "h3_ts", "tetraglycine", "water", "water_opt"]
end

@testset "embedding group" begin
    runs = embedding_runs()
    @test group_runs("embedding") == runs
    @test sort!(unique(only(r.kernels) for r in runs)) == sort!(collect(EMBEDDING_KERNELS))
    @test all(r -> r.threads in (1, 4) && r.scf === nothing && r.dft.scf_convergence == 1.0e-10 && r.dft.multiplicity == 1, runs)
    # The harness takes each row's settings as its options, and each option only on its own row.
    args(k) = run_args(only(r for r in runs if only(r.kernels) == k && r.threads == 1))
    @test args("oniom_total")[1:6] == ["--threads", "1", "--nocc", "9", "--reps", string(REPS)]
    @test all(in(args("oniom_total")), ["--oniom-high", "b3lyp", "--oniom-low", "rhf", "--oniom-model", "1,2", "--grid-level", "1"])
    @test "--fragments" in args("bsse_total") && "0,1,2;3,4,5" in args("bsse_total") && !("--grid-level" in args("bsse_total"))
    @test "--field" in args("scf_field") && "0 0 0.01" in args("scf_field")
    @test "--hubbard" in args("scf_hubbard") && "O:4.0" in args("scf_hubbard")
    @test !any(k -> k in ("--field", "--hubbard", "--fragments", "--oniom-high"), args("scf_charges"))
    # The charges are the capture's, in bohr.
    q = args("scf_charges")[findfirst(==("--point-charges"), args("scf_charges")) + 1]
    groups = [parse.(Float64, split(g, ',')) for g in split(q, ';')]
    @test [g[1] for g in groups] == [-0.8, 0.4]
    @test groups[1][2:4] ≈ Units.ANGSTROM_TO_BOHR .* [1.6, 0.2, 0.1] rtol = 1.0e-15
    @test point_charges(q) == [PointCharge(g[1], SVector{3, Float64}(g[2:4])) for g in groups]
    # Every row has a QuantumEngine arm.
    @test sort!(unique(only(r.kernels) for r in qe_embedding_runs())) == sort!(collect(QE_EMBEDDING_KERNELS))
    @test length(qe_embedding_runs()) == 10
    # No embedding option reaches the rows of the other groups.
    @test !any(in(("--field", "--point-charges", "--hubbard", "--fragments", "--oniom-high")), run_args(gate_run("water", nothing, 1, ("scf_rhf",); scf = scf_settings("water", "scf_rhf"))))
    @test hubbard_pairs("O:4.0,Fe:2.0") == ["O" => 4.0 / Units.HARTREE_TO_EV, "Fe" => 2.0 / Units.HARTREE_TO_EV]
    @test parse_field("0 0 0.01") == SVector(0.0, 0.0, 0.01)
    @test index_groups("0,1,2;3,4,5") == [[1, 2, 3], [4, 5, 6]]
    # The guard takes the recorded gap of a driver energy in either order of the arms, and no other.
    driver_line(arm, check) = line(arm, "release", nothing, "oniom_total", check)
    gap = DRIVER_ENERGY_GAP["oniom_total"][1]
    energy_problems(lines) = filter(contains("oniom_total energy"), guard_group(lines, "methanol", 9, 1))
    for (a, b) in ((("oracle", -115.0), ("qe", -115.0 - gap)), (("qe", -115.0 - gap), ("oracle", -115.0)))
        @test isempty(energy_problems([driver_line(a...), driver_line(b...)]))
    end
    @test length(energy_problems([driver_line("oracle", -115.0), driver_line("qe", -115.0)])) == 1
    @test_throws "a field takes three numbers" parse_field("0 0")
    @test_throws "a point charge takes q,x,y,z" point_charges("1,2,3")
    @test_throws "a Hubbard U takes Symbol:U" hubbard_pairs("O")
    # The field energy compared with the oracle's has `F·Σ Z R` added, which the oracle leaves out.
    mol = case_molecule("water")
    F = SVector(0.0, 0.0, 0.01)
    ZR = sum(a.Z * a.position for a in mol.atoms)
    @test field_energy_without_nuclear_term(-76.0, mol, F) ≈ -76.0 + sum(F .* ZR) rtol = 8 * eps()
    # The molecule with charges is the singlet with them; the others are singlets without.
    @test charged_molecule(mol, q).point_charges == point_charges(q) && isempty(embedding_molecule(Val(:scf_field), mol, q).point_charges)
end

@testset "embedding arm: strictness" begin
    @test all(f -> f.status === :pass, test_signatures(embedding_arm_signatures(); guarantees = (:typestable, :noboxing)))
end

@testset "geometry arm: strictness" begin
    checked, outputs = geometry_arm_signatures()
    @test all(f -> f.status === :pass, test_signatures(checked; guarantees = (:typestable, :noboxing, :noalloc)))
    @test all(f -> f.status === :pass, test_signatures(outputs; guarantees = (:typestable, :noboxing)))
end

@testset "opt_total: the QuantumEngine variants are timed against the oracle's row" begin
    runs = [r for r in qe_geometry_runs() if "opt_total" in r.kernels && r.case == "h2"]
    @test sort([r.threads for r in runs]) == [1, 4]
    @test sort!(unique(r.case for r in qe_geometry_runs() if "opt_total" in r.kernels)) == ["h2", "water_opt"]
    @test qe_kernels(["lindh", "opt_total"]) == ["lindh", "opt_total_ric", "opt_total_bfgs", "opt_total_lbfgs", "opt_total_bfgs_any"]
    rows = Dict(v.kernel => arm_line("h2", v.kernel, "opt_total") for v in OPT_VARIANTS)
    for (k, row) in rows
        @test row["kernel"] == k && abs(row["check"] - H2_OPT_ENERGY) <= OPT_ENERGY_TOL
        @test 1 <= row["iterations"] <= row["evaluations"] && row["maxrss_bytes"] > 0
    end
    @test rows["opt_total_bfgs_any"]["evaluations"] == OPT_ANY_EVALUATIONS["h2"]
    # The guard of `guard_group`: energies within `OPT_ENERGY_TOL` of each other, step counts free.
    mk(arm, e, n) = Dict{String, Any}("arm" => arm, "build" => "x", "aux" => nothing, "kernel" => "opt_total", "count" => n, "check" => e)
    @test isempty(guard_group([mk("qe", H2_OPT_ENERGY + 1.0e-7, 7), mk("oracle", H2_OPT_ENERGY, 5)], "h2", NOCC["h2"], 1))
    @test length(guard_group([mk("qe", H2_OPT_ENERGY + 1.0e-4, 7), mk("oracle", H2_OPT_ENERGY, 5)], "h2", NOCC["h2"], 1)) == 1
    # A variant that does not take the oracle's evaluation count has no cell.
    run = first(runs)
    @test isnothing(opt_any_problem(run, "opt_total_bfgs_any", [Dict("evaluations" => 5)]))
    @test isnothing(opt_any_problem(run, "opt_total_ric", [Dict("evaluations" => 6)]))
    @test occursin("expected 5", opt_any_problem(run, "opt_total_bfgs_any", [Dict("evaluations" => 6)]))
end

# The last energy of the oracle capture `h3_ts_sto3g`.
const H3_TS_ENERGY = -1.5471221048

@testset "ts_total and irc_total: the QuantumEngine variants are timed against the oracle's rows" begin
    @test qe_kernels(["ts_total", "irc_total"]) == collect(QE_TS_KERNELS)
    for (oracle_kernel, case, variants) in (("ts_total", "h3_ts", TS_VARIANTS), ("irc_total", "h3_saddle", IRC_VARIANTS)), v in variants
        row = arm_line(case, v.kernel, oracle_kernel)
        println(v.kernel, ": ", Dict(k => row[k] for k in ("check", "count", "evaluations", "reason", "hessian_ns", "median_ns")))
        @test row["kernel"] == v.kernel && abs(row["check"] - H3_TS_ENERGY) <= TS_ENERGY_TOL
        @test row["evaluations"] >= row["count"] && row["maxrss_bytes"] > 0
        @test (row["hessian_ns"] > 0) != endswith(v.kernel, "_model")
        v.kernel == "irc_total_points" && @test row["count"] == IRC_ORACLE_EVALUATIONS
        v.kernel == "ts_total_exact" && @test row["reason"] == "converged"
    end
    mk(arm, kernel, e; kw...) = Dict{String, Any}("arm" => arm, "build" => "x", "aux" => nothing, "kernel" => kernel, "count" => 1, "check" => e, (String(k) => v for (k, v) in kw)...)
    guard(ls...) = length(guard_group(collect(ls), "h3_ts", NOCC["h3_ts"], 1))
    ts(e; reason = "converged") = mk("qe", "ts_total", e; start = "exact", reason)
    irc(e; count = 7, energies = [-1.6, e, -1.6]) = merge(mk("qe", "irc_total", e; start = "exact", energies), Dict{String, Any}("count" => count))
    # The search may end below the oracle's end point, not above it.
    @test guard(ts(H3_TS_ENERGY - 1.0e-4), mk("oracle", "ts_total", H3_TS_ENERGY)) == 0
    @test guard(ts(H3_TS_ENERGY + 2.0e-6), mk("oracle", "ts_total", H3_TS_ENERGY)) == 1
    @test guard(ts(H3_TS_ENERGY; reason = "wrong_index"), mk("oracle", "ts_total", H3_TS_ENERGY)) == 1
    @test guard(ts(H3_TS_ENERGY), ts(H3_TS_ENERGY + 2.0e-6), mk("oracle", "ts_total", H3_TS_ENERGY)) == 1
    path = [-1.0, H3_TS_ENERGY, -1.0]
    @test guard(irc(H3_TS_ENERGY), mk("oracle", "irc_total", sum(path); energies = path)) == 0
    @test guard(irc(H3_TS_ENERGY - 2.0e-6), mk("oracle", "irc_total", sum(path); energies = path)) == 1
    @test guard(irc(H3_TS_ENERGY; count = 5), mk("oracle", "irc_total", sum(path); energies = path)) == 1
    @test guard(irc(H3_TS_ENERGY; energies = [-1.6, H3_TS_ENERGY, -1.5]), mk("oracle", "irc_total", sum(path); energies = path)) == 1
    # Per evaluation: (700 / 7) / ((500 − 100) / 8).
    run = first(r for r in qe_geometry_runs() if only(r.kernels) == "irc_total")
    @test per_evaluation(run, (; t_qe_ns = 500.0, t_oracle_ns = 700.0), [Dict("hessian_ns" => 100, "evaluations" => 8)]).speedup_per_evaluation == 2
end

@testset "qtaim_total: both partitions are timed against the oracle's row, and its points compared" begin
    @test qe_kernels(["qtaim_total", "aimqb_total"]) == collect(QE_QTAIM_KERNELS)
    line(arm; kw...) = Dict{String, Any}("arm" => arm, "build" => "x", "aux" => nothing, "kernel" => "qtaim_total", (String(k) => v for (k, v) in kw)...)
    qe = line("qe"; count = 5, check = 10.0, points = [0.0, 0, 0, 1, 0, 0], signatures = [-1, 1])
    # The oracle's list holds one of the attractors.
    point(signature, position) = Dict{String, Any}("signature" => signature, "position" => position)
    oracle(points; check = 10.0) = line("oracle"; count = 1 + length(points), check, critical_points = [point(-3, [9.0, 9, 9]); points])
    guard(l) = length(guard_group([qe, l], "water", NOCC["water"], 1))
    @test guard(oracle([point(1, [1.0, 0, 0]), point(-1, [1.0e-4, 0, 0])])) == 0
    @test guard(oracle([point(1, [1.0, 0, 0]), point(-1, [2.0e-3, 0, 0])])) == 1
    @test guard(oracle([point(-1, [0.0, 0, 0])])) == 1
    @test guard(oracle([point(-1, [1.0, 0, 0]), point(1, [0.0, 0, 0])])) == 1
    @test guard(oracle([point(1, [1.0, 0, 0]), point(-1, [0.0, 0, 0])]; check = 10.001)) == 1
end

@testset "the Libxc reference functional is strict" begin
    checked, outputs = libxc_reference_signatures()
    @test all(f -> f.status === :pass, test_signatures(checked; guarantees = (:typestable, :noboxing, :noalloc)))
    @test all(f -> f.status === :pass, test_signatures(outputs; guarantees = (:typestable, :noboxing)))
end

@testset "vxc_rks evaluates at the converged density" begin
    io = IOBuffer()
    args = [
        "--case", "water", "--kernels", "vxc_rks", "--threads", "1", "--nocc", "5", "--reps", "1", "--method", "lda",
        "--grid-level", "1", "--scf-convergence", "1e-10",
    ]
    oracle_boys_module()
    Base.invokelatest(_arm, args, io)
    row = last([to_julia(parse_json_value(l)) for l in split(String(take!(io)), '\n') if startswith(l, '{')])
    mol, basisname = arm_case("water")
    bs = build_basis(mol, basisname)
    g = core_guess(bs, mol, 5)
    spec = DFT.resolve_functional(Val(:lda), Float64)
    ks = run_scf(
        RestrictedReference(), Molecule(mol.atoms; multiplicity = 1), bs, KohnSham(spec, PackedJK(); grid = DFT.grid_level_spec(1));
        options = SCFOptions(energy_tol = 1.0e-10), S = g.S, H = g.H,
    )
    @test row["kernel"] == "vxc_rks" && isapprox(row["check"], ks.energy_components.xc; atol = 1.0e-7)
    # The density of the core-Hamiltonian guess gives another energy.
    grid = DFT.build_grid(mol, bs, DFT.grid_level_spec(1))
    xws = DFT.XCWorkspace{Float64}(spec, grid, bs)
    e_guess = DFT.xc_energy_potential!(zeros(bs.nao, bs.nao), xws, g.P)
    close(xws)
    @test abs(row["check"] - e_guess) > 1.0e-3
end

# One arm call of `kernel` on `case` with `extra` arguments; its kernel line.
function arm_row(case, kernel, extra)
    io = IOBuffer()
    oracle_boys_module()
    Base.invokelatest(_arm, ["--case", case, "--kernels", kernel, "--threads", "1", "--nocc", string(NOCC[case]), "--reps", "1", extra...], io)
    return last([to_julia(parse_json_value(l)) for l in split(String(take!(io)), '\n') if startswith(l, '{')])
end

@testset "vxc_uks evaluates at the converged unrestricted density" begin
    row = arm_row("o2", "vxc_uks", ["--method", "lda", "--grid-level", "1", "--multiplicity", "3", "--scf-convergence", "1e-10"])
    mol, basisname = arm_case("o2")
    bs = build_basis(mol, basisname)
    g = core_guess(bs, mol, NOCC["o2"])
    spec = DFT.resolve_functional(Val(:lda), Float64)
    ks = run_scf(
        UnrestrictedReference(), Molecule(mol.atoms; multiplicity = 3), bs, KohnSham(spec, PackedJK(); grid = DFT.grid_level_spec(1));
        options = SCFOptions(energy_tol = 1.0e-10), S = g.S, H = g.H,
    )
    @test row["kernel"] == "vxc_uks" && isapprox(row["check"], ks.energy_components.xc; atol = 1.0e-7)
    @test iszero(row["count"])
    @test_throws "bench: vxc_uks needs a multiplicity above 1 and vxc_rks multiplicity 1, got 1" arm_row(
        "o2", "vxc_uks", ["--method", "lda", "--grid-level", "1", "--multiplicity", "1", "--scf-convergence", "1e-10"]
    )
end

@testset "grid builds the oracle's grid" begin
    # The oracle's `grid` entry of water at level 1 (both builds, every cached CPU): 67516 points and
    # Σ w exp(-r²) = 5.568328053086653.
    row = arm_row("water", "grid", ["--grid-level", "1"])
    @test row["count"] == 67516 && relclose(row["check"], 5.568328053086653, TOL_CHECK)
end

# The sum of the final image energies of the oracle capture `h3_neb_sto3g` (the oracle's own run, converging its SCFs at
# |ΔE| < 1e-6).
const H3_NEB_CAPTURE_SUM = -1.58198351 - 1.54907754 - 1.4709877 - 1.54907754 - 1.58198351

@testset "neb_total: the QuantumEngine variants are timed against the oracle's row" begin
    runs = [r for r in qe_geometry_runs() if "neb_total" in r.kernels]
    @test sort([r.threads for r in runs]) == [1, 4] && all(r -> r.case == "h3", runs)
    @test qe_kernels(["neb_total"]) == ["neb_total_serial", "neb_total_images"]
    for v in NEB_VARIANTS
        row = arm_line("h3", v.kernel, "neb_total")
        @test row["kernel"] == v.kernel && row["count"] == 5
        @test row["iterations"] == 30 && !row["converged"] && row["maxrss_bytes"] > 0
        @test abs(row["check"] - H3_NEB_CAPTURE_SUM) <= NEB_ENERGY_TOL
    end
    mk(arm, e, n) = Dict{String, Any}("arm" => arm, "build" => "x", "aux" => nothing, "kernel" => "neb_total", "count" => n, "check" => e)
    @test isempty(guard_group([mk("qe", H3_NEB_CAPTURE_SUM + 1.0e-4, 5), mk("oracle", H3_NEB_CAPTURE_SUM, 5)], "h3", NOCC["h3"], 1))
    @test length(guard_group([mk("qe", H3_NEB_CAPTURE_SUM + 1.0e-3, 5), mk("oracle", H3_NEB_CAPTURE_SUM, 5)], "h3", NOCC["h3"], 1)) == 1
    @test length(guard_group([mk("qe", H3_NEB_CAPTURE_SUM, 4), mk("oracle", H3_NEB_CAPTURE_SUM, 5)], "h3", NOCC["h3"], 1)) == 1
end
