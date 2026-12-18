# Checks of the speed gate's guards on fixed JSON lines, without running either arm:
#
#     QUANTUM_ENGINE_BASIS_DIR=<dir> julia --project=QuantumEngine/bench --depwarn=error QuantumEngine/bench/oracle_gate_checks.jl
#
# The `scf_rik` row is compared with the oracle's `scf_rhf` lines (`ORACLE_STAND_IN`), so its
# energy is checked by its RI-exchange bound alone; every other row keeps the `TOL_CHECK`
# comparison of `guard_group`. The energies are the ones the gate measured on water
# (QuantumEngine's RI-K at energy_tol 1e-8, the oracle's exact RHF).

include(joinpath(@__DIR__, "oracle_gate.jl"))
using Test

const E_RIK = -75.98395783490373
const E_ORACLE_RHF = -75.98399646745439
const RIK_AUX = "def2-universal-jkfit"

line(arm, build, aux, kernel, e) = Dict{String, Any}(
    "arm" => arm, "build" => build, "aux" => aux, "kernel" => kernel, "count" => 0, "check" => e,
)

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
        # `mp2` and `scf_dft` are measured on their DFT rows: their QuantumEngine arms take the rows'
        # arguments, and the `mp2` rows are not whole-SCF rows although they carry the SCF settings of
        # their reference.
        @test QE_DFT_ROW_KERNELS == ("mp2", "scf_dft")
        runs = measure_runs(["mp2"], nothing, nothing, nothing, [scf_runs(); dft_runs()])
        @test length(runs) == 6 && all(r -> only(r.kernels) == "mp2" && r.aux == "def2-svp-jkfit", runs)
        @test sort!(unique(r.case for r in runs)) == ["benzene", "o2", "water"]
        @test sort!(unique(r.threads for r in runs)) == [1, 4]
        @test !any(whole_scf_run, runs)
        @test isnothing(check_guard_inputs(runs))
        @test all(whole_scf_run, r for r in scf_runs() if !isnothing(r.scf))
        # A kernel of NO_QE_ARM is an error naming it, before any arm runs; `scf_dft` is not one.
        @test_throws "bench: the kernels without a QuantumEngine arm cannot be measured: grid,g_nuc" measure(
            ["measure", "--kernels", "grid,scf_dft,g_nuc"]
        )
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

    # The single-sample kernel is not timed in later rounds; the others are.
    ls = [Dict{String, Any}("kernel" => "ri_j", "samples_ns" => [3_000_000_000]),
        Dict{String, Any}("kernel" => "overlap", "samples_ns" => collect(1:REPS))]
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
    lines, rss = json_lines_maxrss(maxrss_cmd(`echo '{"a": 1}'`))
    @test only(lines)["a"] == 1 && rss > 0
end
