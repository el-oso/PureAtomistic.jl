# API

## Errors

```@docs
QuantumEngineError
InputError
BasisError
SCFNotConverged
SCFCancelled
OptimizationFailed
NotImplemented
FunctionalUnavailable
NumericalError
InputWarning
QuantumEngine.Errors.JSONSyntaxError
QuantumEngine.Errors.@msg
```

## Molden files

```@docs
QuantumEngine.IO.MoldenShell
QuantumEngine.IO.MoldenOrbitals
QuantumEngine.IO.MoldenData
QuantumEngine.IO.write_molden
QuantumEngine.IO.read_molden
```

## Input types

```@docs
QuantumEngine.Input.InputFile
QuantumEngine.Input.ParsedInput
QuantumEngine.Input.MethodSpec
QuantumEngine.Input.Constraint
QuantumEngine.Input.HubbardU
QuantumEngine.Input.ONIOMSpec
QuantumEngine.Input.SolvationSpec
QuantumEngine.Input.MDSpec
QuantumEngine.Input.use_fock_damping
QuantumEngine.Input.RunMode
QuantumEngine.Input.SinglePoint
QuantumEngine.Input.Optimization
QuantumEngine.Input.TransitionState
QuantumEngine.Input.NEB
QuantumEngine.Input.Frequency
QuantumEngine.Input.TDDFT
QuantumEngine.Input.Spectroscopy
QuantumEngine.Input.OptFreq
QuantumEngine.Input.BSSE
QuantumEngine.Input.NBO
QuantumEngine.Input.Bands
QuantumEngine.Input.DOS
QuantumEngine.Input.NMR
QuantumEngine.Input.QTAIM
QuantumEngine.Input.IRC
QuantumEngine.Input.MolecularDynamics
QuantumEngine.Input.Reference
QuantumEngine.Input.AutoReference
QuantumEngine.Input.Restricted
QuantumEngine.Input.Unrestricted
QuantumEngine.Input.RestrictedOpen
QuantumEngine.Input.MethodKind
QuantumEngine.Input.HF
QuantumEngine.Input.MP2
QuantumEngine.Input.MP2_F12
QuantumEngine.Input.BWS2
QuantumEngine.Input.DLPNO_MP2
QuantumEngine.Input.CCSD
QuantumEngine.Input.CCSD_T
QuantumEngine.Input.CCSD_F12
QuantumEngine.Input.CCSD_T_F12
QuantumEngine.Input.LDA
QuantumEngine.Input.PBE
QuantumEngine.Input.BLYP
QuantumEngine.Input.SCAN
QuantumEngine.Input.TPSS
QuantumEngine.Input.M06L
QuantumEngine.Input.M062X
QuantumEngine.Input.PBE0
QuantumEngine.Input.B3LYP
QuantumEngine.Input.RPA
QuantumEngine.Input.B88_VDW
QuantumEngine.Input.PBE_VDW
QuantumEngine.Input.B97X_D
QuantumEngine.Input.WB97M_V
QuantumEngine.Input.B2PLYP
QuantumEngine.Input.MPW2PLYP
QuantumEngine.Input.DSD_PBEP86
QuantumEngine.Input.EOM_CCSD
QuantumEngine.Input.PWDFT
QuantumEngine.Input.CASSCF
QuantumEngine.Input.LIBXC_GGA
QuantumEngine.Input.LIBXC_MGGA
QuantumEngine.Input.LIBXC_HGGA
QuantumEngine.Input.LIBXC_HMGGA
QuantumEngine.Input.ComputeMode
QuantumEngine.Input.CPU
QuantumEngine.Input.GPU
QuantumEngine.Input.Hybrid
QuantumEngine.Input.DIISMethod
QuantumEngine.Input.CDIIS
QuantumEngine.Input.EDIIS
QuantumEngine.Input.SolvationModel
QuantumEngine.Input.NoSolvation
QuantumEngine.Input.PCM
QuantumEngine.Input.SMD
QuantumEngine.Input.PCMSurface
QuantumEngine.Input.PCMSwitching
QuantumEngine.Input.VdwSurface
QuantumEngine.Input.SASSurface
QuantumEngine.Input.SMDSurface
QuantumEngine.Input.VdwKernel
QuantumEngine.Input.D2
QuantumEngine.Input.D3
QuantumEngine.Input.D3BJ
QuantumEngine.Input.B97X_D_DISP
QuantumEngine.Input.VV10
QuantumEngine.Input.TDDFTMethod
QuantumEngine.Input.TDA
QuantumEngine.Input.RPA_TD
QuantumEngine.Input.SpinFlip
QuantumEngine.Input.IRCDirection
QuantumEngine.Input.Forward
QuantumEngine.Input.Backward
QuantumEngine.Input.Both
QuantumEngine.Input.PopulationKind
QuantumEngine.Input.Mulliken
QuantumEngine.Input.Lowdin
QuantumEngine.Input.ConstraintKind
QuantumEngine.Input.FreezeAtom
QuantumEngine.Input.FreezeBond
QuantumEngine.Input.FreezeAngle
QuantumEngine.Input.FreezeDihedral
QuantumEngine.Input.InputFormat
QuantumEngine.Input.INP
QuantumEngine.Input.JSON_INPUT
QuantumEngine.Input.YAML_INPUT
QuantumEngine.Input.XYZ
QuantumEngine.Input.PDB
QuantumEngine.Input.CIF
```

## Input words

```@docs
QuantumEngine.Input.method_word
QuantumEngine.Input.run_mode_word
QuantumEngine.Input.solvation_word
QuantumEngine.Input.Solvent
QuantumEngine.Input.SolventRow
QuantumEngine.Input.solvent_index
QuantumEngine.Input.shipped_solvents
QuantumEngine.Input.solvent_table
QuantumEngine.Input.parse_solvents
QuantumEngine.Input.check_solvents
QuantumEngine.Input.vdw_kernel_word
QuantumEngine.Input.tddft_method_word
QuantumEngine.Input.grid_word
QuantumEngine.Input.irc_direction_word
QuantumEngine.Input.thermostat_word
QuantumEngine.Input.compute_mode_word
QuantumEngine.Input.diis_word
QuantumEngine.Input.population_word
QuantumEngine.Input.surface_word
QuantumEngine.Input.hubbard_projection_word
QuantumEngine.Input.switching_word
QuantumEngine.Input.accepted_run_modes
QuantumEngine.Input.accepted_methods
QuantumEngine.Input.accepted_solvation_models
QuantumEngine.Input.accepted_solvents
QuantumEngine.Input.accepted_vdw_kernels
QuantumEngine.Input.accepted_tddft_methods
QuantumEngine.Input.accepted_grids
QuantumEngine.Input.accepted_irc_directions
QuantumEngine.Input.accepted_thermostats
QuantumEngine.Input.accepted_compute_modes
QuantumEngine.Input.accepted_diis_methods
QuantumEngine.Input.accepted_populations
QuantumEngine.Input.accepted_surfaces
QuantumEngine.Input.accepted_switchings
QuantumEngine.Input.accepted_hubbard_projections
QuantumEngine.Input.modified
QuantumEngine.Input.overridden
QuantumEngine.Input.log_summary
QuantumEngine.Input.run_logger
```

## Modules

```@docs
QuantumEngine.QuantumEngine
QuantumEngine.Errors
QuantumEngine.Units
QuantumEngine.System
QuantumEngine.IO
QuantumEngine.Input
QuantumEngine.Basis
QuantumEngine.Integrals
QuantumEngine.Integrals.Special
QuantumEngine.DFT
QuantumEngine.Solvation
QuantumEngine.Dispersion
QuantumEngine.Gradients
QuantumEngine.Geometry
QuantumEngine.Vibrations
QuantumEngine.Analysis
```

## Units and elements

```@docs
QuantumEngine.Units.Element
QuantumEngine.Units.element
QuantumEngine.Units.nelements
QuantumEngine.Units.covalent_radius
QuantumEngine.Units.bondi_radius
QuantumEngine.Units.bragg_slater_radius
QuantumEngine.Units.symbol_number
QuantumEngine.Units.ascii_lowercase
```

## Physical constants

```@docs
QuantumEngine.Units.BOHR_TO_ANGSTROM
QuantumEngine.Units.ANGSTROM_TO_BOHR
QuantumEngine.Units.HARTREE_TO_EV
QuantumEngine.Units.HARTREE_TO_KCAL
QuantumEngine.Units.HARTREE_TO_JOULE
QuantumEngine.Units.HARTREE_TO_CM1
QuantumEngine.Units.BOHR_TO_METER
QuantumEngine.Units.AMU_TO_KG
QuantumEngine.Units.ELEMENTARY_CHARGE
QuantumEngine.Units.BOLTZMANN_K
QuantumEngine.Units.PLANCK_H
QuantumEngine.Units.AVOGADRO_NA
QuantumEngine.Units.SPEED_OF_LIGHT
QuantumEngine.Units.VACUUM_PERMITTIVITY
QuantumEngine.Units.GAS_CONSTANT_R
QuantumEngine.Units.AU_TO_DEBYE
```

## Atoms and molecules

```@docs
QuantumEngine.System.Atom
QuantumEngine.System.PointCharge
QuantumEngine.System.Molecule
QuantumEngine.System.element_number
QuantumEngine.System.basis_element
QuantumEngine.System.nelectrons
QuantumEngine.System.nalpha
QuantumEngine.System.nbeta
QuantumEngine.System.nuclear_repulsion
```

## Molecule files

```@docs
QuantumEngine.IO.XYZFrame
QuantumEngine.IO.read_xyz
QuantumEngine.IO.write_xyz
QuantumEngine.IO.read_pdb
QuantumEngine.IO.read_cif
```

## JSON values

```@docs
QuantumEngine.IO.JSONValue
QuantumEngine.IO.JSONKind
QuantumEngine.IO.parse_json_value
QuantumEngine.IO.write_json
```

## Reading lines

```@docs
QuantumEngine.IO.input_line
QuantumEngine.IO.is_decimal_int
QuantumEngine.IO.reject_or_warn
QuantumEngine.IO.parse_coordinate
QuantumEngine.IO.is_path_separator
```

## Number formats

```@docs
QuantumEngine.IO.fmt_fixed
QuantumEngine.IO.fmt_exp
QuantumEngine.IO.fmt_int
QuantumEngine.IO.fmt_str
QuantumEngine.IO.FORMAT_PRECISIONS
```

## Logging

```@docs
QuantumEngine.IO.Logger
QuantumEngine.IO.Verbosity
QuantumEngine.IO.Silent
QuantumEngine.IO.Low
QuantumEngine.IO.Normal
QuantumEngine.IO.High
QuantumEngine.IO.verbosity_from_input
QuantumEngine.IO.log_print
QuantumEngine.IO.log_heading
QuantumEngine.IO.log_box
QuantumEngine.IO.log_section
QuantumEngine.IO.log_success
QuantumEngine.IO.log_warning
QuantumEngine.IO.log_error
QuantumEngine.IO.print_atom_table
QuantumEngine.IO.print_total_energy
QuantumEngine.IO.log_final_results
QuantumEngine.IO.log_run_end
QuantumEngine.IO.report_optimization_step
QuantumEngine.IO.log_path
QuantumEngine.IO.output_base
QuantumEngine.IO.check_outputs
QuantumEngine.IO.RunLog
QuantumEngine.IO.with_run_log
```

## Structured-input node kinds

The tree type `Node` and its kind `NodeKind` are listed with the structured-input readers in
[Input files](input.md); the kinds are:

```@docs
QuantumEngine.Input.NullNode
QuantumEngine.Input.BoolNode
QuantumEngine.Input.IntNode
QuantumEngine.Input.FloatNode
QuantumEngine.Input.StringNode
QuantumEngine.Input.ArrayNode
QuantumEngine.Input.MapNode
```

## Basis sets

See [Basis sets](basis.md) for the component order, the l limit, the aliases and the search order.

```@docs
QuantumEngine.Basis.ncart
QuantumEngine.Basis.cartesian_component
QuantumEngine.Basis.primitive_norm
QuantumEngine.Basis.contraction_renorm
QuantumEngine.Basis.Primitive
QuantumEngine.Basis.ShellSpec
QuantumEngine.Basis.ECPChannel
QuantumEngine.Basis.ECPPotential
QuantumEngine.Basis.ElementBasis
QuantumEngine.Basis.Shell
QuantumEngine.Basis.BasisSet
QuantumEngine.Basis.ao_range
QuantumEngine.Basis.shell_pairs
QuantumEngine.Basis.ShellPairs
QuantumEngine.Basis.parse_gbs
QuantumEngine.Basis.read_element_basis
QuantumEngine.Basis.parse_ecp_json
QuantumEngine.Basis.read_ecp_json
QuantumEngine.Basis.normalize_basis_name
QuantumEngine.Basis.candidate_stems
QuantumEngine.Basis.basis_search_paths
QuantumEngine.Basis.locate_basis_file
QuantumEngine.Basis.BasisFile
QuantumEngine.Basis.build_basis
```

## Integrals

See [Integrals](integrals.md) for the Boys function's method, table and accuracy.

```@docs
QuantumEngine.Integrals.boys!
QuantumEngine.Integrals.boys
QuantumEngine.Integrals.BOYS_T_LARGE
QuantumEngine.Integrals.BOYS_M_MAX
```

The Hermite expansion coefficients of a Gaussian product and the shell-pair data of a basis set.

```@docs
QuantumEngine.Integrals.hermite_E!
QuantumEngine.Integrals.ShellPairData
QuantumEngine.Integrals.pair_index
```

The Hermite Coulomb table of McMurchie–Davidson integrals.

```@docs
QuantumEngine.Integrals.hermite_R!
QuantumEngine.Integrals.hermite_index
QuantumEngine.Integrals.hermite_R_length
```

The overlap, kinetic-energy and nuclear-attraction matrices and the core Hamiltonian.

```@docs
QuantumEngine.Integrals.OneElectronWorkspace
QuantumEngine.Integrals.overlap!
QuantumEngine.Integrals.overlap
QuantumEngine.Integrals.kinetic!
QuantumEngine.Integrals.kinetic
QuantumEngine.Integrals.nuclear_attraction!
QuantumEngine.Integrals.nuclear_attraction
QuantumEngine.Integrals.core_hamiltonian
```

The dipole, angular-momentum and electrostatic-potential matrices.

```@docs
QuantumEngine.Integrals.dipole
QuantumEngine.Integrals.angular_momentum
QuantumEngine.Integrals.esp_matrix
```

The McMurchie–Davidson electron-repulsion integrals, their screening thresholds and Schwarz bounds.

```@docs
QuantumEngine.Integrals.AbstractIntegralEngine
QuantumEngine.Integrals.IntegralThresholds
QuantumEngine.Integrals.ERIWorkspace
QuantumEngine.Integrals.MDEngine
QuantumEngine.Integrals.eri_shell_quartet!
QuantumEngine.Integrals.schwarz_bounds
```

The integral-direct Coulomb and exchange matrices on a J/K workspace.

```@docs
QuantumEngine.Integrals.JKWorkspace
QuantumEngine.Integrals.jk!
QuantumEngine.Integrals.coulomb!
QuantumEngine.Integrals.exchange!
```

The in-core packed ERI store and its Coulomb and exchange matrices.

```@docs
QuantumEngine.Integrals.PackedERI
QuantumEngine.Integrals.PackedJKWorkspace
QuantumEngine.Integrals.park!
QuantumEngine.Integrals.unpark!
```

Density fitting: the metric cutoffs, the two- and three-center integrals of an auxiliary basis set,
and the Coulomb and exchange matrices of a density-fitting context. See [Integrals](integrals.md)
for the cutoffs and the measured fitting error.

```@docs
QuantumEngine.Integrals.RI_J_METRIC_CUTOFF
QuantumEngine.Integrals.RI_INVSQRT_CUTOFF
QuantumEngine.Integrals.RI_RELATIVE_CUTOFF
QuantumEngine.Integrals.two_center
QuantumEngine.Integrals.three_center!
QuantumEngine.Integrals.three_center_block!
QuantumEngine.Integrals.AbstractRIContext
QuantumEngine.Integrals.RIContext
QuantumEngine.Integrals.ri_coulomb!
QuantumEngine.Integrals.ri_exchange!
```

The molecular-orbital transforms: the four-index integrals `(ia|jb)` and `(ij|ab)` of an ERI engine
and the density-fitted three-index tensor of a density-fitting context.

```@docs
QuantumEngine.Integrals.mo_eri_ovov
QuantumEngine.Integrals.mo_eri_oovv
QuantumEngine.Integrals.ri_mo_tensor
```

First derivatives with respect to the nuclear coordinates: the one-electron integrals, the ERI
contraction with a density, and the two- and three-center density-fitting integrals.

```@docs
QuantumEngine.Integrals.overlap_gradient!
QuantumEngine.Integrals.kinetic_gradient!
QuantumEngine.Integrals.nuclear_attraction_gradient!
QuantumEngine.Integrals.ERIGradientWorkspace
QuantumEngine.Integrals.eri_gradient_contract!
QuantumEngine.Integrals.FieldGradientWorkspace
QuantumEngine.Integrals.field_gradient_contract!
QuantumEngine.Integrals.ri_three_center_gradient!
QuantumEngine.Integrals.ThreeCenterGradientWorkspace
Base.close(::QuantumEngine.Integrals.ThreeCenterGradientWorkspace)
QuantumEngine.Integrals.ri_two_center_gradient!
```

Second derivatives of the one-electron integrals with respect to the coordinates of two atoms.

```@docs
QuantumEngine.Integrals.HessianWorkspace
QuantumEngine.Integrals.overlap_hessian!
QuantumEngine.Integrals.overlap_hessian
QuantumEngine.Integrals.kinetic_hessian!
QuantumEngine.Integrals.kinetic_hessian
QuantumEngine.Integrals.nuclear_attraction_hessian!
QuantumEngine.Integrals.nuclear_attraction_hessian
QuantumEngine.Integrals.one_electron_hessian_contract!
QuantumEngine.Integrals.nuclear_repulsion_hessian!
```

Second derivatives of the electron-repulsion integrals, contracted with one or two densities, for the four-center
and the density-fitted forms.

```@docs
QuantumEngine.Integrals.ERIHessianWorkspace
QuantumEngine.Integrals.eri_hessian_contract!
QuantumEngine.Integrals.RIHessianWorkspace
QuantumEngine.Integrals.ri_hessian_contract!
```

The Coulomb and exchange matrices of a stack of densities, and the first-order perturbed matrices.

```@docs
QuantumEngine.Integrals.JKResponseWorkspace
QuantumEngine.Integrals.jk_response!
QuantumEngine.Integrals.ri_exchange_density!
QuantumEngine.Integrals.PerturbedWorkspace
QuantumEngine.Integrals.perturbed_one_electron!
QuantumEngine.Integrals.dipole_derivative!
QuantumEngine.Integrals.fock_derivative!
```

The electrostatic potential of a density at many points, with its adjoint and its derivatives:

```@docs
QuantumEngine.Integrals.PotentialWorkspace
QuantumEngine.Integrals.compute_integrals!
QuantumEngine.Integrals.potential!
QuantumEngine.Integrals.potential_fock!
QuantumEngine.Integrals.field!
QuantumEngine.Integrals.potential_gradient!
QuantumEngine.Integrals.PotentialDerivativeWorkspace
QuantumEngine.Integrals.potential_derivative!
QuantumEngine.Integrals.potential_fock_derivative!
QuantumEngine.Integrals.potential_hessian!
Base.close(::QuantumEngine.Integrals.PotentialWorkspace)
Base.close(::QuantumEngine.Integrals.PotentialDerivativeWorkspace)
```

Threaded workspaces and direct density-fitting contexts keep their worker threads until `close`.

```@docs
Base.close(::QuantumEngine.Integrals.OneElectronWorkspace)
Base.close(::QuantumEngine.Integrals.JKWorkspace)
Base.close(::QuantumEngine.Integrals.ERIGradientWorkspace)
Base.close(::QuantumEngine.Integrals.RIContext)
Base.close(::QuantumEngine.Integrals.PackedJKWorkspace)
Base.close(::QuantumEngine.Integrals.PerturbedWorkspace)
```

See [Integrals](integrals.md) for the method and accuracy of erf and erfc.

```@docs
QuantumEngine.Integrals.Special.erf
QuantumEngine.Integrals.Special.erfc
```

## Dispersion

```@docs
QuantumEngine.Dispersion.D3BJ
QuantumEngine.Dispersion.d3_parameters
QuantumEngine.Dispersion.D3Workspace
QuantumEngine.Dispersion.check_elements
QuantumEngine.Dispersion.dispersion_energy
QuantumEngine.Dispersion.dispersion_energy!
QuantumEngine.Dispersion.dispersion_gradient!
QuantumEngine.Dispersion.dispersion_hessian!
```

## Solvation

```@docs
QuantumEngine.Solvation.CavityOptions
QuantumEngine.Solvation.Cavity
QuantumEngine.Solvation.build_cavity
QuantumEngine.Solvation.CPCM
QuantumEngine.Solvation.solve_charges!
QuantumEngine.Solvation.solvation_workspace
QuantumEngine.Solvation.solvation_fock!
QuantumEngine.Solvation.solvation_response!
QuantumEngine.Solvation.solvation_gradient!
QuantumEngine.Solvation.SolvationDerivatives
QuantumEngine.Solvation.solvation_hessian!
QuantumEngine.Solvation.solvation_fock_derivative!
Base.close(::QuantumEngine.Solvation.SolvationDerivatives)
QuantumEngine.Solvation.surface_areas
QuantumEngine.Solvation.AreaWorkspace
QuantumEngine.Solvation.surface_area_gradient!
QuantumEngine.Solvation.surface_area_hessian!
QuantumEngine.Solvation.SMDSurface
QuantumEngine.Solvation.smd_radii
QuantumEngine.Solvation.smd_has_radius
QuantumEngine.Solvation.smd_surface_tensions
QuantumEngine.Solvation.smd_surface_term
QuantumEngine.Solvation.smd_surface_gradient!
QuantumEngine.Solvation.smd_surface_hessian!
```

## Correlation

See [Correlation](correlation.md) for the evaluation form and the references.

```@docs
QuantumEngine.Correlation
QuantumEngine.Correlation.FrozenCore
QuantumEngine.Correlation.frozen_core
QuantumEngine.Correlation.MOIntegrals
QuantumEngine.Correlation.ri_mo_integrals
QuantumEngine.Correlation.MP2Workspace
QuantumEngine.Correlation.mp2_energy!
QuantumEngine.Correlation.mp2
QuantumEngine.Correlation.double_hybrid_energy
Base.close(::QuantumEngine.Correlation.MP2Workspace)
QuantumEngine.Correlation.DRPAWorkspace
QuantumEngine.Correlation.drpa_energy!
QuantumEngine.Correlation.drpa
Base.close(::QuantumEngine.Correlation.DRPAWorkspace)
QuantumEngine.Correlation.BWS2Workspace
QuantumEngine.Correlation.BWS2Result
QuantumEngine.Correlation.bws2
Base.close(::QuantumEngine.Correlation.BWS2Workspace)
QuantumEngine.Correlation.exact_mo_integrals
QuantumEngine.Correlation.mo_integrals
QuantumEngine.Correlation.CCSDWorkspace
QuantumEngine.Correlation.CCSDResult
QuantumEngine.Correlation.ccsd_residual!
QuantumEngine.Correlation._dress!
QuantumEngine.Correlation.ccsd
Base.close(::QuantumEngine.Correlation.CCSDWorkspace)
QuantumEngine.Correlation.ccsd_t
QuantumEngine.Correlation._triple_energy!
QuantumEngine.Correlation._add_connected!
QuantumEngine.Correlation.MP2Density
QuantumEngine.Correlation.MP2GradientWorkspace
QuantumEngine.Correlation._mp2_blocks!
QuantumEngine.Correlation.mp2_relaxed_density!
QuantumEngine.Correlation.mp2_gradient!
QuantumEngine.Correlation.dropped_metric_eigenvalues
QuantumEngine.Correlation.MP2Evaluator
Base.close(::QuantumEngine.Correlation.MP2GradientWorkspace)
```

## Geometry

See [Geometry](geometry.md) for the conventions.

```@docs
QuantumEngine.Geometry.OptimizationOptions
QuantumEngine.Geometry.OptimizationState
QuantumEngine.Geometry.OptimizationResult
QuantumEngine.Geometry.OptimizationStepError
QuantumEngine.Geometry.converged
QuantumEngine.Geometry.AbstractOptimizer
QuantumEngine.Geometry.step!
QuantumEngine.Geometry.write_opt_line
QuantumEngine.Geometry.write_trajectory_frame
QuantumEngine.Geometry.PrimitiveKind
QuantumEngine.Geometry.Primitive
QuantumEngine.Geometry.RedundantInternals
QuantumEngine.Geometry.internals
QuantumEngine.Geometry.bmatrix
QuantumEngine.Geometry.bmatrix!
QuantumEngine.Geometry.primitive_values!
QuantumEngine.Geometry.ginverse!
QuantumEngine.Geometry.back_transform!
QuantumEngine.Geometry.ModelHessianWorkspace
QuantumEngine.Geometry.LindhWorkspace
QuantumEngine.Geometry.model_hessian
QuantumEngine.Geometry.model_hessian!
QuantumEngine.Geometry.RICOptimizer
QuantumEngine.Geometry.CartesianBFGS
QuantumEngine.Geometry.CartesianLBFGS
QuantumEngine.Geometry.optimize
QuantumEngine.Geometry.Constraint
QuantumEngine.Geometry.constraint_rows!
QuantumEngine.Geometry.ConstrainedStepWorkspace
QuantumEngine.Geometry.constrained_step!
QuantumEngine.Geometry.constrained_step
QuantumEngine.Geometry.ConstraintWorkspace
QuantumEngine.Geometry.restore_constraints!
QuantumEngine.Geometry.RangeSpaceWorkspace
QuantumEngine.Geometry.range_space_step!
QuantumEngine.Geometry.PRFOWorkspace
QuantumEngine.Geometry.prfo_step!
QuantumEngine.Geometry.bofill_update!
QuantumEngine.Geometry.SaddleResult
QuantumEngine.Geometry.saddle_point
QuantumEngine.Geometry.lst_maximum
QuantumEngine.Geometry.IRCWorkspace
QuantumEngine.Geometry.irc_step!
QuantumEngine.Geometry.IRCQuadraticWorkspace
QuantumEngine.Geometry.irc_quadratic_step!
QuantumEngine.Geometry.IRCResult
QuantumEngine.Geometry.irc
QuantumEngine.Geometry.write_irc_xyz
QuantumEngine.Geometry.write_irc_csv
QuantumEngine.Geometry.write_irc_table
QuantumEngine.Geometry.NEBOptions
QuantumEngine.Geometry.NEBResult
QuantumEngine.Geometry.interpolate_images
QuantumEngine.Geometry.neb_force!
QuantumEngine.Geometry.neb
QuantumEngine.Geometry.optimize_from_input
QuantumEngine.Geometry.neb_from_input
QuantumEngine.Geometry._with_input_evaluator
```

## Vibrations

See [Vibrations](vibrations.md) for the conventions.

```@docs
QuantumEngine.Vibrations.HessianResult
QuantumEngine.Vibrations.VibrationalAnalysis
QuantumEngine.Vibrations.Thermochemistry
QuantumEngine.Vibrations.masses
QuantumEngine.Vibrations.principal_moments
QuantumEngine.Vibrations.hessian
QuantumEngine.Vibrations.AD_CHUNK
QuantumEngine.Vibrations.analyze
QuantumEngine.Vibrations.FREQ_CM1
QuantumEngine.Vibrations.thermochemistry
QuantumEngine.Vibrations.ir_intensities
QuantumEngine.Vibrations.IR_KM_PER_MOL
QuantumEngine.Vibrations.ts_from_input
QuantumEngine.Vibrations.irc_from_input
QuantumEngine.Vibrations.freq_from_input
QuantumEngine.Vibrations.write_frequency_table
QuantumEngine.Vibrations.write_thermo_report
QuantumEngine.Vibrations.write_ir_table
```

## Real-space analysis

```@docs
QuantumEngine.Analysis.CubeGrid
QuantumEngine.Analysis.cube_grid
QuantumEngine.Analysis.gridpoint
QuantumEngine.Analysis.DensityFields
QuantumEngine.Analysis.evaluate_density
QuantumEngine.Analysis.DensityAt
QuantumEngine.Analysis.write_cube
QuantumEngine.Analysis.read_cube
QuantumEngine.Analysis.RingHOMA
QuantumEngine.Analysis.homa
QuantumEngine.Analysis.condensed_fukui
QuantumEngine.Analysis.dual_descriptor
QuantumEngine.Analysis.DualDescriptor
QuantumEngine.Analysis.write_dual_files
QuantumEngine.Analysis.CriticalPoint
QuantumEngine.Analysis.critical_points
QuantumEngine.Analysis.poincare_hopf
QuantumEngine.Analysis.hydrogen_bond_energy
QuantumEngine.Analysis.BondPath
QuantumEngine.Analysis.bond_paths
QuantumEngine.Analysis.grid_partition
QuantumEngine.Analysis.BasinPartition
QuantumEngine.Analysis.basins
QuantumEngine.Analysis.BasinProperties
QuantumEngine.Analysis.basin_properties
QuantumEngine.Analysis.delocalization_indices
QuantumEngine.Analysis.basin_lagrangian
QuantumEngine.Analysis.elf
QuantumEngine.Analysis.core_radii
QuantumEngine.Analysis.ELFBasin
QuantumEngine.Analysis.elf_basins
QuantumEngine.Analysis.nci
QuantumEngine.Analysis.NCIResult
QuantumEngine.Analysis.NCIClass
QuantumEngine.Analysis.promolecular_density
QuantumEngine.Analysis.write_nci_files
QuantumEngine.Analysis.FreeAtoms
QuantumEngine.Analysis.hirshfeld_weights!
QuantumEngine.Analysis.hirshfeld_charges
QuantumEngine.Analysis.igmh
QuantumEngine.Analysis.IGMHResult
QuantumEngine.Analysis.write_igmh_files
QuantumEngine.Analysis.DensityAnalysis
QuantumEngine.Analysis.analyze_density
QuantumEngine.Analysis.write_reports
QuantumEngine.Analysis.write_ext
QuantumEngine.Analysis.write_int
QuantumEngine.Analysis.write_sum
QuantumEngine.Analysis.write_sumviz
QuantumEngine.Analysis.report
QuantumEngine.Analysis.analysis_from_input
QuantumEngine.Analysis.molden_data
QuantumEngine.SCF.write_results
QuantumEngine.SCF.check_unused
QuantumEngine.SCF.atomic_densities
QuantumEngine.DFT.density_fields!
QuantumEngine.DFT.density_hessian!
```

## Excited states and spectroscopy

See [Excited states and spectroscopy](response.md) for the definitions.

```@docs
QuantumEngine.Response
QuantumEngine.Response.TDOptions
QuantumEngine.Response.Excitation
QuantumEngine.Response.ResponseOperator
Base.close(::QuantumEngine.Response.ResponseOperator)
QuantumEngine.SCF.products!(::AbstractMatrix, ::QuantumEngine.Response.ResponseOperator, ::AbstractMatrix)
QuantumEngine.Response.tddft
QuantumEngine.Response.tddft_from_input
QuantumEngine.Response.write_uv_table
QuantumEngine.Response.write_nto_table
QuantumEngine.Response.write_spin_flip_table
QuantumEngine.Response.spectroscopy_from_input
QuantumEngine.Response.write_raman_table
QuantumEngine.Response.write_polarizability_table
QuantumEngine.Response.write_pes_table
QuantumEngine.Response.field_second_order
QuantumEngine.Response.FieldSecondOrder
QuantumEngine.Response.FIELD_PAIRS
QuantumEngine.Response.polarizability_gradient
QuantumEngine.Response.raman_activities
QuantumEngine.Response.spin_square
QuantumEngine.Response.ROTATORY_CGS
QuantumEngine.Response.cphf_electric
QuantumEngine.Response.FieldResponse
QuantumEngine.Response.polarizability
QuantumEngine.Response.nto
QuantumEngine.Response.NTOResult
QuantumEngine.Response.broaden
QuantumEngine.Response.uv_spectrum
QuantumEngine.Response.ecd_spectrum
QuantumEngine.Response.UV_EV_NM
QuantumEngine.Response.koopmans_pes
QuantumEngine.Response.write_spectrum_csv
```

## Gradients

See [Nuclear gradients](gradients.md) for the terms and the checks.

```@docs
QuantumEngine.Gradients.GradientWorkspace
QuantumEngine.Gradients.gradient!
QuantumEngine.Gradients.gradient
QuantumEngine.Gradients.TwoElectronGradientWorkspace
QuantumEngine.Gradients.RIGradientWorkspace
QuantumEngine.Gradients.two_electron_gradient!
QuantumEngine.Gradients.TwoElectronCrossWorkspace
QuantumEngine.Gradients.two_electron_cross_gradient!
QuantumEngine.Gradients.mp2_evaluator
QuantumEngine.Gradients.log_final_point
QuantumEngine.Gradients.mp2_energy_gradient
QuantumEngine.Gradients.cross_workspace_bytes
```

## Dynamics

```@docs
QuantumEngine.Dynamics
QuantumEngine.Dynamics.EvaluatorPotential
QuantumEngine.Dynamics.molecule_system
QuantumEngine.Dynamics.MDOptions
QuantumEngine.Dynamics.run_md
QuantumEngine.Dynamics.md_from_input
QuantumEngine.Dynamics.MDStepError
```

## Embedding

```@docs
QuantumEngine.Embedding
QuantumEngine.Embedding.counterpoise
QuantumEngine.Embedding.CounterpoiseResult
QuantumEngine.Embedding.Fragment
QuantumEngine.Embedding.ONIOMEvaluator
QuantumEngine.Embedding.ONIOMPartition
QuantumEngine.Embedding.LinkAtom
QuantumEngine.Embedding.model_molecule
QuantumEngine.Embedding.oniom_gradient!
QuantumEngine.Embedding.bsse_from_input
QuantumEngine.Embedding.oniom_from_input
QuantumEngine.Embedding.oniom_optimize_from_input
QuantumEngine.Embedding.ONIOMResult
```
