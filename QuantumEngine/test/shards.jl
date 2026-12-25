# The shards of the suite, by test file name: CI runs one job per shard (QE_SHARD, see runtests.jl).
# Every test file with an item is in exactly one shard; `shard_of` fails on a file that is in none,
# so a new test file cannot drop out of CI. The per-push suite is the short allowlist in
# enabled.toml, so one shard holds every file.
const SHARDS = [
    (
        files = [
            "analysis_basins_tests.jl", "analysis_cube_tests.jl", "analysis_elf_tests.jl", "analysis_export_tests.jl", "analysis_grid_tests.jl", "analysis_hirshfeld_tests.jl", "analysis_igmh_tests.jl", "analysis_input_tests.jl", "analysis_nci_tests.jl", "analysis_oracle_tests.jl", "analysis_reactivity_tests.jl", "analysis_report_tests.jl", "analysis_topology_tests.jl", "basis_build_tests.jl", "basis_data_tests.jl", "basis_ecp_tests.jl", "basis_gbs_tests.jl", "basis_geometry_tests.jl",
            "basis_names_tests.jl", "basis_norm_tests.jl", "boys_tests.jl", "cif_tests.jl", "cli_tests.jl", "codeshape_tests.jl", "correlation_dh_gradient_tests.jl", "scf_esp_tests.jl", "dispersion_data_tests.jl", "coverage_filter_tests.jl", "correlation_dh_evaluator_tests.jl", "dispersion_energy_tests.jl", "dispersion_evaluator_tests.jl", "dispersion_gradient_tests.jl", "correlation_double_hybrid_tests.jl",
            "correlation_bws2_tests.jl", "correlation_ccsd_tests.jl", "correlation_factors_tests.jl", "correlation_input_tests.jl", "correlation_mp2_gradient_tests.jl", "correlation_mp2_tests.jl", "correlation_rpa_tests.jl", "derivatives_tests.jl", "device_task_tests.jl", "dft_angular_tests.jl", "dft_aos_hessian_tests.jl", "dft_aos_tests.jl",
            "dft_becke_contract_tests.jl", "dft_becke_tests.jl", "dft_de2_tests.jl", "dft_density_tests.jl", "dft_grid_tests.jl", "dft_input_tests.jl",
            "dft_ks_oracle_tests.jl", "dft_ks_reference_tests.jl", "dft_ks_tests.jl", "dft_mgga_tests.jl", "dft_pruning_tests.jl",
            "dft_radial_tests.jl", "dft_registry_tests.jl", "dft_uks_tests.jl", "dft_uxc_gradient_tests.jl", "dft_xc_field_tests.jl", "dft_xc_gradient_tests.jl", "dft_xc_potential_gradient_tests.jl", "dft_xc_second_tests.jl",
            "dft_xc_tests.jl", "dict_tests.jl", "dynamics_input_tests.jl", "dynamics_link_tests.jl", "dynamics_oracle_tests.jl", "dynamics_run_tests.jl", "embedding_counterpoise_tests.jl", "embedding_input_tests.jl", "embedding_oniom_tests.jl", "embedding_oracle_tests.jl", "eri_tests.jl", "errors_tests.jl", "extension_tests.jl", "format_tests.jl", "geometry_internals_tests.jl",
            "geometry_cartesian_tests.jl", "geometry_constraints_tests.jl", "geometry_model_hessian_tests.jl", "geometry_neb_tests.jl", "geometry_oracle_tests.jl", "geometry_prfo_tests.jl", "geometry_qp_kkt_tests.jl", "geometry_ric_tests.jl", "geometry_saddle_tests.jl", "geometry_irc_tests.jl", "geometry_types_tests.jl",
            "gradients_evaluator_strict_tests.jl", "gradients_evaluator_strict_xc_tests.jl", "gradients_evaluator_tests.jl", "gradients_fd_tests.jl",
            "gradients_hf_tests.jl", "gradients_ks_tests.jl", "gradients_mgga_tests.jl", "gradients_nuclear_tests.jl",
            "gradients_one_electron_tests.jl", "gradients_result_tests.jl", "gradients_two_electron_tests.jl", "harness_tests.jl", "hermite_tests.jl", "integrals_field_contract_tests.jl", "integrals_jk_response_tests.jl", "integrals_potential_tests.jl", "integrals_perturbed_tests.jl", "integrals_second_contract_tests.jl",
            "inp_fixture_tests.jl", "inp_tests.jl", "input_types_tests.jl", "inputs_tests.jl", "io_container_tests.jl", "io_runlog_tests.jl", "jk_tests.jl",
            "jk_threads_tests.jl", "launch_tests.jl", "array_tests.jl", "aos_tests.jl", "xc_tests.jl", "density_tests.jl", "fitted_tests.jl", "json_scanner_tests.jl", "json_tests.jl", "juliac_tests.jl", "layers_tests.jl", "lenient_tests.jl", "live_tests.jl",
            "logger_tests.jl", "mo_tests.jl", "molden_tests.jl", "mutation_finds_tests.jl", "one_electron_tests.jl", "oracle_boys_tests.jl", "oracle_lebedev_tests.jl",
            "packed_tests.jl", "pdb_tests.jl", "properties_tests.jl", "quality_tests.jl", "references_tests.jl", "response_input_tests.jl", "response_nto_tests.jl", "response_polarizability_tests.jl", "response_raman_tests.jl", "response_references.jl", "response_rpa_tests.jl", "response_spectra_tests.jl", "response_spinflip_tests.jl", "response_tda_tests.jl", "ri_tests.jl",
            "scf_checkpoint_tests.jl", "scf_davidson_tests.jl", "scf_device_tests.jl", "scf_tests.jl", "scf_diis_tests.jl", "scf_eigen_tests.jl", "scf_fallback_tests.jl", "scf_float32_tests.jl", "scf_fock_tests.jl",
            "scf_input_tests.jl", "scf_newton_tests.jl", "scf_options_tests.jl", "scf_orthogonal_tests.jl", "scf_population_tests.jl", "scf_response_tests.jl", "scf_restart_tests.jl",
            "scf_rhf_tests.jl", "scf_ri_tests.jl", "scf_rohf_tests.jl", "scf_roks_tests.jl", "scf_sad_tests.jl", "scf_smearing_tests.jl",
            "scf_stability_tests.jl", "scf_stabilize_tests.jl", "scf_threads_tests.jl", "scf_uhf_tests.jl", "second_derivatives_tests.jl",
            "shards_tests.jl", "solvation_cavity_tests.jl", "solvation_cpcm_tests.jl", "solvation_fock_tests.jl", "solvation_gradient_tests.jl", "solvation_hessian_tests.jl", "solvation_input_tests.jl", "solvation_oracle_tests.jl", "solvation_smd_tests.jl", "solvents_tests.jl", "special_tests.jl", "strict_tests.jl", "system_tests.jl", "trim_tests.jl", "units_tests.jl", "vibrations_analysis_tests.jl", "vibrations_hessian_tests.jl", "vibrations_input_tests.jl", "vibrations_ir_tests.jl", "vibrations_thermo_tests.jl", "vibrations_types_tests.jl",
            "vendored_tests.jl", "vibrations_probe_tests.jl", "vibrations_scf_tests.jl", "vibrations_ts_input_tests.jl", "xyz_tests.jl", "yaml_tests.jl",
        ],
    ),
]

const FILE_SHARD = Dict{String, Int}(f => k for (k, s) in enumerate(SHARDS) for f in s.files)
sum(s -> length(s.files), SHARDS) == length(FILE_SHARD) || error("a test file is in two shards")

shard_of(file) = get(FILE_SHARD, file) do
    error("test file $file is in no shard of shards.jl; add it to `SHARDS`")
end

# The nightly full-suite job runs the items that are not on the per-push list in two jobs side by side (QE_NIGHT_SHARD=k, 1 or 2; unset runs
# both). Every file with an item is in exactly one of them, and the files whose items read one `ThreadSections` run (a child process that
# runs all ten thread-determinism sections) are all in shard 1, so that run is paid once.
const NIGHT_SHARDS = [
    (
        files = [
            "analysis_cube_tests.jl", "analysis_elf_tests.jl", "analysis_export_tests.jl", "analysis_reactivity_tests.jl",
            "analysis_report_tests.jl", "aos_tests.jl", "array_tests.jl", "basis_data_tests.jl", "basis_ecp_tests.jl", "basis_gbs_tests.jl",
            "basis_geometry_tests.jl", "boys_tests.jl", "cli_tests.jl", "codeshape_tests.jl", "correlation_ccsd_tests.jl",
            "correlation_dh_evaluator_tests.jl", "correlation_input_tests.jl", "correlation_mp2_tests.jl", "coverage_filter_tests.jl",
            "density_tests.jl", "derivatives_tests.jl", "dft_aos_hessian_tests.jl", "dft_becke_contract_tests.jl", "dft_density_tests.jl",
            "dft_grid_tests.jl", "dft_ks_oracle_tests.jl", "dft_ks_tests.jl", "dft_uks_tests.jl", "dft_uxc_gradient_tests.jl",
            "dft_xc_field_tests.jl", "dft_xc_gradient_tests.jl", "dft_xc_potential_gradient_tests.jl", "dft_xc_tests.jl", "dict_tests.jl",
            "dispersion_data_tests.jl", "dispersion_energy_tests.jl", "dispersion_gradient_tests.jl", "dynamics_link_tests.jl",
            "dynamics_oracle_tests.jl", "embedding_counterpoise_tests.jl", "embedding_input_tests.jl", "errors_tests.jl", "extension_tests.jl",
            "fitted_tests.jl", "geometry_cartesian_tests.jl", "geometry_model_hessian_tests.jl", "geometry_oracle_tests.jl",
            "geometry_qp_kkt_tests.jl", "geometry_saddle_tests.jl", "gradients_evaluator_strict_tests.jl", "gradients_fd_tests.jl",
            "gradients_hf_tests.jl", "gradients_ks_tests.jl", "gradients_mgga_tests.jl", "gradients_nuclear_tests.jl",
            "gradients_one_electron_tests.jl", "gradients_result_tests.jl", "gradients_two_electron_tests.jl", "harness_tests.jl",
            "hermite_tests.jl", "inp_fixture_tests.jl", "inp_tests.jl", "inputs_tests.jl", "integrals_field_contract_tests.jl",
            "integrals_perturbed_tests.jl", "integrals_potential_tests.jl", "integrals_second_contract_tests.jl", "io_container_tests.jl",
            "io_runlog_tests.jl", "jk_threads_tests.jl", "json_scanner_tests.jl", "json_tests.jl", "juliac_tests.jl", "launch_tests.jl",
            "lenient_tests.jl", "live_tests.jl", "mutation_finds_tests.jl", "oracle_lebedev_tests.jl", "pdb_tests.jl", "properties_tests.jl",
            "references_tests.jl", "response_input_tests.jl", "response_nto_tests.jl", "response_polarizability_tests.jl", "response_references.jl",
            "response_tda_tests.jl", "ri_tests.jl", "scf_checkpoint_tests.jl", "scf_esp_tests.jl", "scf_fallback_tests.jl", "scf_float32_tests.jl",
            "scf_input_tests.jl", "scf_options_tests.jl", "scf_restart_tests.jl", "scf_rhf_tests.jl", "scf_ri_tests.jl", "scf_rohf_tests.jl",
            "scf_smearing_tests.jl", "scf_tests.jl", "scf_uhf_tests.jl", "second_derivatives_tests.jl", "shards_tests.jl",
            "solvation_cavity_tests.jl", "solvation_cpcm_tests.jl", "solvation_fock_tests.jl", "solvation_hessian_tests.jl",
            "solvation_input_tests.jl", "solvation_smd_tests.jl", "solvents_tests.jl", "strict_tests.jl", "system_tests.jl", "units_tests.jl",
            "vendored_tests.jl", "vibrations_analysis_tests.jl", "vibrations_hessian_tests.jl", "vibrations_ir_tests.jl",
            "vibrations_probe_tests.jl", "vibrations_thermo_tests.jl", "xc_tests.jl", "yaml_tests.jl",
        ],
    ),
    (
        files = [
            "analysis_basins_tests.jl", "analysis_grid_tests.jl", "analysis_hirshfeld_tests.jl", "analysis_igmh_tests.jl", "analysis_input_tests.jl",
            "analysis_nci_tests.jl", "analysis_oracle_tests.jl", "analysis_topology_tests.jl", "basis_build_tests.jl", "basis_names_tests.jl",
            "basis_norm_tests.jl", "cif_tests.jl", "correlation_bws2_tests.jl", "correlation_dh_gradient_tests.jl",
            "correlation_double_hybrid_tests.jl", "correlation_factors_tests.jl", "correlation_mp2_gradient_tests.jl", "correlation_rpa_tests.jl",
            "device_task_tests.jl", "dft_angular_tests.jl", "dft_aos_tests.jl", "dft_becke_tests.jl", "dft_de2_tests.jl", "dft_input_tests.jl",
            "dft_ks_reference_tests.jl", "dft_mgga_tests.jl", "dft_pruning_tests.jl", "dft_radial_tests.jl", "dft_registry_tests.jl",
            "dft_xc_second_tests.jl", "dispersion_evaluator_tests.jl", "dynamics_input_tests.jl", "dynamics_run_tests.jl",
            "embedding_oniom_tests.jl", "embedding_oracle_tests.jl", "eri_tests.jl", "format_tests.jl", "geometry_constraints_tests.jl",
            "geometry_internals_tests.jl", "geometry_irc_tests.jl", "geometry_neb_tests.jl", "geometry_prfo_tests.jl", "geometry_ric_tests.jl",
            "geometry_types_tests.jl", "gradients_evaluator_strict_xc_tests.jl", "gradients_evaluator_tests.jl", "input_types_tests.jl",
            "integrals_jk_response_tests.jl", "jk_tests.jl", "layers_tests.jl", "logger_tests.jl", "mo_tests.jl", "molden_tests.jl",
            "one_electron_tests.jl", "oracle_boys_tests.jl", "packed_tests.jl", "quality_tests.jl", "response_raman_tests.jl",
            "response_rpa_tests.jl", "response_spectra_tests.jl", "response_spinflip_tests.jl", "scf_davidson_tests.jl", "scf_device_tests.jl",
            "scf_diis_tests.jl", "scf_eigen_tests.jl", "scf_fock_tests.jl", "scf_newton_tests.jl", "scf_orthogonal_tests.jl",
            "scf_population_tests.jl", "scf_response_tests.jl", "scf_roks_tests.jl", "scf_sad_tests.jl", "scf_stability_tests.jl",
            "scf_stabilize_tests.jl", "scf_threads_tests.jl", "solvation_gradient_tests.jl", "solvation_oracle_tests.jl", "special_tests.jl",
            "trim_tests.jl", "vibrations_input_tests.jl", "vibrations_scf_tests.jl", "vibrations_ts_input_tests.jl", "vibrations_types_tests.jl",
            "xyz_tests.jl",
        ],
    ),
]

const NIGHT_FILE_SHARD = Dict{String, Int}(f => k for (k, s) in enumerate(NIGHT_SHARDS) for f in s.files)
sum(s -> length(s.files), NIGHT_SHARDS) == length(NIGHT_FILE_SHARD) || error("a test file is in two nightly shards")

night_shard_of(file) = get(NIGHT_FILE_SHARD, file) do
    error("test file $file is in no nightly shard of shards.jl; add it to `NIGHT_SHARDS`")
end
