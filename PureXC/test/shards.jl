# The files of the nightly jobs that run the items off the per-push list, by test file name: CI runs one job per shard
# (PUREXC_NIGHT_SHARD, see runtests.jl). Every file with a test item is in exactly one shard; `night_shard_of` throws for a file that
# is in none, so a new test file cannot drop out of CI. The shards are balanced by the measured time of the items of each file.
const NIGHT_SHARDS = [
    [
        "ci_jobs_tests.jl", "codeshape_alloc_8_tests.jl", "driver_tests.jl", "hybrid_tests.jl", "m06l_c_rules_tests.jl",
        "meta_scan_tpss_3_float32_tests.jl", "meta_scan_tpss_4_array_float64_tests.jl", "meta_scan_tpss_c_4_float64_tests.jl",
        "nlc_tests.jl", "p86_tests.jl", "spin_symmetry_tests.jl", "strict_tests.jl", "tpss_x_rules_tests.jl", "vdw_kernel_rows_tests.jl",
        "vwn_tests.jl",
    ],
    [
        "array_predicate_tests.jl", "array_wrapped_tests.jl", "blyp_sweep_tests.jl", "blyp_tests.jl", "codeshape_alloc_3_tests.jl",
        "codeshape_alloc_4_tests.jl", "codeshape_tests.jl", "coverage_filter_tests.jl", "juliac_tests.jl", "lda_tests.jl",
        "m06_c_checks_tests.jl", "m06l_x_rules_tests.jl", "meta_scan_tpss_4_point_float64_tests.jl", "meta_scan_tpss_x_c_low_float32_tests.jl",
        "mgga_array_alloc_tests.jl", "scan_switch_tests.jl", "tpss_c_rules_tests.jl", "vdw_kernel_tests.jl", "vv10_polarized_tests.jl",
    ],
    [
        "array_blocks_tests.jl", "array_overlap_tests.jl", "check_math_tests.jl", "codeshape_alloc_2_tests.jl", "codeshape_alloc_6_tests.jl",
        "generated_tests.jl", "m06_checks_tests.jl", "math_erf_tests.jl", "math_newton_tests.jl", "meta_scan_tpss_3_float64_tests.jl",
        "meta_scan_tpss_4_array_float32_tests.jl", "meta_scan_tpss_c_3_float32_tests.jl", "meta_scan_tpss_c_4_float32_tests.jl",
        "meta_scan_tpss_low_float32_tests.jl", "mgga_array_tests.jl", "mutation_finds_tests.jl", "pbe_tests.jl", "per_entry_tests.jl",
        "public_api_tests.jl", "pz_tests.jl", "scan_x_checks_tests.jl", "special_tests.jl", "tpss_xc_tests.jl", "vdw_kernel_cont_1_tests.jl",
        "vdw_kernel_cont_2_tests.jl", "vdw_kernel_cont_3_tests.jl", "vdw_kernel_cont_4_tests.jl", "vv10_rules_tests.jl",
        "vv10_wiring_tests.jl", "wb97x_d_tests.jl",
    ],
    [
        "array_input_tests.jl", "array_sums_tests.jl", "codeshape_alloc_1_tests.jl", "codeshape_alloc_5_tests.jl", "codeshape_alloc_7_tests.jl",
        "convert_tests.jl", "double_hybrid_tests.jl", "m062x_c_rules_tests.jl", "m062x_x_rules_tests.jl", "m06_kernels_tests.jl",
        "m06_tests.jl", "meta_scan_scan_float64_tests.jl", "meta_scan_tpss_float64_tests.jl", "meta_scan_tpss_low_float64_tests.jl",
        "nlc_bench_tests.jl", "quality_tests.jl", "scan_c_rules_tests.jl", "scan_tests.jl", "vdw_df_energy_tests.jl", "vdw_q0_tests.jl",
        "vv10_energy_tests.jl",
    ],
    [
        "array_alloc_tests.jl", "array_tests.jl", "codeshape_alloc_10_tests.jl", "codeshape_alloc_9_tests.jl", "codeshape_part_1_tests.jl",
        "codeshape_part_2_tests.jl", "contract_tests.jl", "m06_c_evaluate_checks_tests.jl", "meta_scan_scan_float32_tests.jl",
        "meta_scan_tpss_4_point_float32_tests.jl", "meta_scan_tpss_c_3_float64_tests.jl", "mgga_tests.jl", "mpw91_tests.jl",
        "rounding_bound_tests.jl", "scan_x_rules_tests.jl", "tpss_tests.jl", "trim_tests.jl", "vdw_tests.jl", "vv10_potential_tests.jl",
        "wb97m_v_tests.jl",
    ],
]

const NIGHT_FILE_SHARD = Dict{String, Int}(f => k for (k, files) in enumerate(NIGHT_SHARDS) for f in files)
sum(length, NIGHT_SHARDS) == length(NIGHT_FILE_SHARD) || error("a test file is in two nightly shards")

night_shard_of(file) = get(NIGHT_FILE_SHARD, file) do
    error("test file $file is in no nightly shard of shards.jl; add it to `NIGHT_SHARDS`")
end
