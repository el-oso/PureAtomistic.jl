# The entry points the juliac entry calls, validated in one `@validate` block: TrimCheck starts one
# worker process per block, and that start-up, not the number of calls, dominates its run time.
# Each call is still validated and reported on its own.
#
# Constructors are validated through functions (`new_atom`, `new_molecule`, `new_shell`, ...): the
# verifier builds no entry point for a call whose callee is a `UnionAll` type
# (`unresolved ccallable for Tuple{UnionAll, ...}`). Keyword calls are validated through functions
# that pass the keywords (`*_kw`).
@testitem "TrimCheck: entry points of the juliac entry" tags = [:checks] begin
    using TrimCheck
    @validate(
        init = begin
            using QuantumEngine
            include(joinpath(pkgdir(QuantumEngine), "test", "trim_patches.jl"))
            using QuantumEngine.Input
            using QuantumEngine.Input: SolventRow, Node, parse_structured
            using QuantumEngine.IO: MoldenShell, MoldenOrbitals, MoldenData
            using QuantumEngine: Atom, Molecule
            new_atom(symbol, position) = Atom(symbol, position)
            new_atom_mass(symbol, position, mass) = Atom(symbol, position; mass)
            new_molecule(atoms) = Molecule(atoms)
            read_xyz_kw(io, source, lenient, warnings) = read_xyz(io; source, lenient, warnings)
            read_pdb_kw(io, source, lenient, warnings) = read_pdb(io; source, lenient, warnings)
            read_cif_kw(io, source, lenient, warnings) = read_cif(io; source, lenient, warnings)
            write_xyz_kw(io, atoms, comment) = write_xyz(io, atoms; comment)
            fmt_exp_kw(x, prec, width) = QuantumEngine.IO.fmt_exp(x, prec; width)
            new_shell(atom, l, e, c) = MoldenShell(atom, l, e, c)
            new_orbitals(e, o, c) = MoldenOrbitals(e, o, c)
            new_data(title, atoms, shells, alpha, beta) = MoldenData(title, atoms, shells, alpha, beta)
            read_molden_kw(io, source) = QuantumEngine.IO.read_molden(io; source)
            read_qchk_kw(io, source) = QuantumEngine.IO.read_qchk(io; source)
            new_dataset(x) = QuantumEngine.IO.QChkDataset(x)
            new_qgroup(name, attributes, datasets) = QuantumEngine.IO.QChkGroup(name, attributes, datasets)
            new_qcontainer(groups) = QuantumEngine.IO.QChkContainer(groups)
            const QEntries = Vector{Pair{String, QuantumEngine.IO.QChkDataset}}
            new_input() = InputFile()
            new_solvation() = SolvationSpec()
            new_parsed(inp, warnings) = ParsedInput(inp, warnings)
            const SS = SubString{String}
            const VS = SubArray{String, 1, Vector{String}, Tuple{UnitRange{Int}}, true}
            const VSS = SubArray{SS, 1, Vector{SS}, Tuple{UnitRange{Int}}, true}
            parse_inp_kw(text, source, lenient) = parse_inp(text; source, lenient)
            parse_structured_src(root, source) = parse_structured(root; source)
            parse_structured_kw(root, source, lenient) = parse_structured(root; source, lenient)
            parse_json_kw(text, source, lenient) = parse_json(text; source, lenient)
            new_node(x) = Node(x)
            new_map(keys, items) = Node(keys, items)
            parse_gbs_kw(io, source) = QuantumEngine.Basis.parse_gbs(io; source)
            search_paths_kw(env, exe_dir) = QuantumEngine.Basis.basis_search_paths(; env, exe_dir)
            locate_kw(name, paths) = QuantumEngine.Basis.locate_basis_file(name; paths)
            build_kw(mol, name, paths) = QuantumEngine.build_basis(mol, name; paths)
            build_f32(mol, name, paths) = QuantumEngine.build_basis(mol, name, Float32; paths)
            using QuantumEngine.Integrals: ShellPairData, OneElectronWorkspace, MDEngine, ERIWorkspace,
                IntegralThresholds, JKWorkspace, PackedERI, RIContext, jk!, boys!, dipole, angular_momentum,
                esp_matrix
            using StaticArrays: SVector
            new_pairs(bs) = ShellPairData(bs)
            new_pairs_kw(bs, deriv_order) = ShellPairData(bs; deriv_order)
            new_ws(bs) = OneElectronWorkspace(bs)
            new_ws_kw(bs, boys::F) where {F} = OneElectronWorkspace(bs; boys)
            new_ws_threaded(bs) = OneElectronWorkspace(bs; nworkers = 4)
            const Mol = Molecule{Float64, Vector{Atom{Float64}}}
            const WS64 = OneElectronWorkspace{Float64, typeof(boys!)}
            const WS32 = OneElectronWorkspace{Float32, typeof(boys!)}
            dip_o(bs, o) = dipole(bs; origin = o)
            ang(bs, o) = angular_momentum(bs; origin = o)
            esp_kw(bs, r, boys::F) where {F} = esp_matrix(bs, r; boys)
            new_engine(bs) = MDEngine(bs)
            new_thresholds() = IntegralThresholds{Float64}()
            new_jk_ws(eng) = JKWorkspace(eng)
            new_jk_ws_threaded(eng) = JKWorkspace(eng; nworkers = 4)
            jk_no_K(J, K, ws, eng, P) = jk!(J, K, ws, eng, P; want_K = false)
            const Eng = MDEngine{Float64, typeof(boys!)}
            const JKW = JKWorkspace{Float64, Eng}
            const M1 = Tuple{Matrix{Float64}}
            const M2 = NTuple{2, Matrix{Float64}}
            new_store(eng) = PackedERI(eng; memory_limit_bytes = 10^7)
            packed_no_K(J, K, store, P) = jk!(J, K, store, P; want_K = false)
            const Store = PackedERI{Float64}
            new_ctx(bs, aux) = RIContext(bs, aux)
            new_ctx_kw(bs, aux) = RIContext(bs, aux; memory_limit_bytes = 0, max_occupied = 4, nworkers = 2, boys = boys!)
            metric_kw(aux) = QuantumEngine.Integrals.two_center(aux; boys = boys!)
            const Ctx64 = RIContext{Float64, MDEngine{Float64, typeof(boys!)}}
            const Ctx32 = RIContext{Float32, MDEngine{Float32, typeof(boys!)}}
            nuc_grad_kw(d, bs, mol, a, ws, op) = QuantumEngine.Integrals.nuclear_attraction_gradient!(d, bs, mol, a, ws; include_operator_derivative = op)
            new_gws(eng) = QuantumEngine.Integrals.ERIGradientWorkspace(eng)
            eri_grad(G, gws, eng, P, exx) = QuantumEngine.Integrals.eri_gradient_contract!(G, gws, eng, P; exx)
            const Eng32 = MDEngine{Float32, typeof(boys!)}
            const GWS64 = QuantumEngine.Integrals.ERIGradientWorkspace{Float64, Eng}
            const GWS32 = QuantumEngine.Integrals.ERIGradientWorkspace{Float32, Eng32}
            const D64 = NTuple{3, Matrix{Float64}}
            const D32 = NTuple{3, Matrix{Float32}}
            using PureTaylor: Taylor
            const HW64 = QuantumEngine.Integrals.HessianWorkspace{Float64}
            const H64 = NTuple{9, Matrix{Float64}}
            new_hw(bs) = QuantumEngine.Integrals.HessianWorkspace(bs)
            nuc_hess_kw(d, bs, mol, a1, a2, hw, op) = QuantumEngine.Integrals.nuclear_attraction_hessian!(d, bs, mol, a1, a2, hw; include_operator_derivative = op)
            resp_stage(X, r, bs, mol, equal, fixed) = QuantumEngine.SCF.esp_charges(X, r, bs, mol; restraint = (0.0005, 0.1, false), equal, fixed)
            dipole_origin(r, D, mol, o) = QuantumEngine.SCF.dipole_moment(r, D, mol; origin = o)
            const S6 = Taylor{6, 2, 63, Float64, 28}
            const EngT = MDEngine{S6, typeof(boys!)}
            using QuantumEngine.SCF: SCFOptions, SCFResult, RestrictedReference, UnrestrictedReference,
                EnergyComponents, IterationRecord, SCFSummary
            new_opts() = SCFOptions()
            new_opts_kw(e) = SCFOptions(energy_tol = e)
            new_opts32() = SCFOptions{Float32}()
            new_opts32_kw(e, c, d) = SCFOptions{Float32}(energy_tol = e, commutator_tol = c, density_tol = d)
            overlap_tol_kw(::Type{T}, n, l, tol) where {T} = QuantumEngine.SCF.overlap_tol(T, n, l; tol)
            new_result(ref, E, it, P, F, C, e, o, na, nb, ec, h) = SCFResult(ref, E, it, P, F, C, e, o, na, nb, ec, h)
            new_ec(::Type{T}, x) where {T} = EnergyComponents{T}(x, x, x, x, x, x, x, x, x, x)
            new_summary(::Type{T}, e, i, a, b, s, c) where {T} = SCFSummary{T}(e, i, a, b, s, c)
            const R64 = SCFResult{RestrictedReference, 1, Float64}
            const U64 = SCFResult{UnrestrictedReference, 2, Float64}
            const R32 = SCFResult{RestrictedReference, 1, Float32}
            const U32 = SCFResult{UnrestrictedReference, 2, Float32}
            using QuantumEngine.SCF: EigenWorkspace
            new_ews(::Type{T}, n) where {T} = EigenWorkspace{T}(n)
            lowdin_kw(X, Sh, S, ws, t, l) = QuantumEngine.SCF.lowdin_orthogonalizer!(X, Sh, S, ws; tol = t, lenient = l)
            core_kw(C, e, H, X, ws, b) = QuantumEngine.SCF.core_guess!(C, e, H, X, ws; beta_break = b)
            new_dguess(P, C, o) = QuantumEngine.SCF.DensityGuess(P, C, o)
            new_brecord(bs) = QuantumEngine.SCF.BasisRecord(bs)
            drop_result(r) = nothing
            const DropT = typeof(drop_result)
            new_brecord_fields(name, nao, a, l, n) = QuantumEngine.SCF.BasisRecord(name, nao, a, l, n)
            const SubV{T} = SubArray{T, 1, Vector{T}, Tuple{UnitRange{Int}}, true}
            const SubM{T} = SubArray{T, 2, Matrix{T}, Tuple{UnitRange{Int}, UnitRange{Int}}, false}
            using QuantumEngine.SCF: DIIS
            new_diis(::Type{T}, n, m) where {T} = DIIS{T}(n, m)
            using QuantumEngine.SCF: HFBuilder, HartreeFock, PackedJK, DirectJK, fock_builder
            hf_builder(m, ref, bs, mol, S, H, w, mem) = fock_builder(m, ref, bs, mol, S, H; nworkers = w, memory_limit_bytes = mem)
            const HFD64 = HFBuilder{Float64, JKW}
            const HFP64 = HFBuilder{Float64, QuantumEngine.Integrals.PackedJKWorkspace{Float64}}
            const HFD32 = HFBuilder{Float32, JKWorkspace{Float32, Eng32}}
            using QuantumEngine.SCF: SCFState, CoreGuess, DensityGuess
            using QuantumEngine.IO: Logger
            new_state(ref, mol, bs, m, o) = SCFState(ref, mol, bs, m; options = o)
            new_state_given(ref, mol, bs, m, o, g, S, H, lg) = SCFState(ref, mol, bs, m; options = o, guess = g, S, H, logger = lg)
            resume(st, lg, c) = QuantumEngine.SCF.resume_scf(st; logger = lg, cancel = c)
            whole(ref, mol, bs, m, o, lg, c) = QuantumEngine.SCF.run_scf(ref, mol, bs, m; options = o, logger = lg, cancel = c)
            const LogN = Logger{Base.DevNull, Base.DevNull}
            const LogB = Logger{IOBuffer, Base.DevNull}
            const StD64 = SCFState{Float64, RestrictedReference, 1, HFD64}
            const StP64 = SCFState{Float64, RestrictedReference, 1, HFP64}
            const StD32 = SCFState{Float32, RestrictedReference, 1, HFD32}
            const UtD64 = SCFState{Float64, UnrestrictedReference, 2, HFD64}
            const UtP64 = SCFState{Float64, UnrestrictedReference, 2, HFP64}
            const UtD32 = SCFState{Float32, UnrestrictedReference, 2, HFD32}
            using QuantumEngine.SCF: WithField, FieldBuilder
            const WFD = WithField{HartreeFock{DirectJK}}
            const FLD64 = FieldBuilder{Float64, HFD64}
            const StFld64 = SCFState{Float64, RestrictedReference, 1, FLD64}
            const UtFld64 = SCFState{Float64, UnrestrictedReference, 2, FLD64}
            using QuantumEngine.SCF: WithHubbard, HubbardBuilder
            const WHD = WithHubbard{HartreeFock{DirectJK}}
            const HUB64 = HubbardBuilder{Float64, HFD64}
            const StHub64 = SCFState{Float64, RestrictedReference, 1, HUB64}
            const UtHub64 = SCFState{Float64, UnrestrictedReference, 2, HUB64}
            using QuantumEngine.Solvation: Cavity, CavityOptions, CPCM, build_cavity, solvation_fock!, solvation_response!, solvation_gradient!,
                surface_areas, surface_area_gradient!, AreaWorkspace
            new_cpcm(cavity, epsilon, nworkers) = CPCM(cavity, epsilon; nworkers)
            areas_kw(mol, radii, order, switching) = surface_areas(mol, radii, order; switching)
            const PWS{T} = QuantumEngine.Integrals.PotentialWorkspace{T}
            using QuantumEngine.SCF: RIBuilder, RIJ, RIJK, RIK
            ri_k_builder(m, ref, bs, mol, S, H, w, mem, mo) = fock_builder(m, ref, bs, mol, S, H; nworkers = w, memory_limit_bytes = mem, max_occupied = mo)
            const RIJ64 = RIBuilder{Float64, RIJ{BasisSet{Float64}}, Ctx64, JKW}
            const RIJK64 = RIBuilder{Float64, RIJK{BasisSet{Float64}}, Ctx64, Nothing}
            const RIK64 = RIBuilder{Float64, RIK{BasisSet{Float64}}, Ctx64, JKW}
            const StRIJK64 = SCFState{Float64, RestrictedReference, 1, RIJK64}
            const UtRIK64 = SCFState{Float64, UnrestrictedReference, 2, RIK64}
            using QuantumEngine.DFT: resolve_functional, available_functionals, exx, pt2, mura_knowles_radial!, mura_knowles_radial,
                grid_level_spec, lebedev_rule, lebedev_orders, orbit_points!, orbit_points, BeckeWorkspace, becke_weights!,
                becke_weight_gradient!, becke_weight_gradient_contract!, shell_extents, build_grid, AtomicGridSpec, AOBatch, evaluate_aos!, density!, kinetic_energy_density!, XCWorkspace, xc_energy_potential!
            spec_name(spec) = spec.name
            const XCJOB_PBE = QuantumEngine.DFT._XCJob{
                Float64, typeof(resolve_functional(Val(:pbe), Float64).functional), BasisSet{Float64},
                QuantumEngine.DFT._XCWorker{
                    Float64, @NamedTuple{e::Matrix{Float64}, vrho::Matrix{Float64}, vsigma::Matrix{Float64}},
                    @NamedTuple{e::Matrix{Float64}, vrho::Matrix{Float64}, vsigma::Matrix{Float64}}
                }
            }
            const XCWS_PBE = XCWorkspace{Float64, XCJOB_PBE}
            using QuantumEngine.DFT: XCGradientWorkspace, xc_gradient!
            const XGJOB_PBE = QuantumEngine.DFT._XCGradJob{
                Float64, typeof(resolve_functional(Val(:pbe), Float64).functional), BasisSet{Float64}, Mol,
                QuantumEngine.DFT._XCGradWorker{
                    Float64, @NamedTuple{e::Matrix{Float64}, vrho::Matrix{Float64}, vsigma::Matrix{Float64}},
                    @NamedTuple{e::Matrix{Float64}, vrho::Matrix{Float64}, vsigma::Matrix{Float64}}
                }
            }
            const XGW_PBE = XCGradientWorkspace{Float64, XGJOB_PBE}
            const MG64 = @NamedTuple{e::Matrix{Float64}, vrho::Matrix{Float64}, vsigma::Matrix{Float64}, vtau::Matrix{Float64}}
            const XCJOB_TPSS = QuantumEngine.DFT._XCJob{
                Float64, typeof(resolve_functional(Val(:tpss), Float64).functional), BasisSet{Float64},
                QuantumEngine.DFT._XCWorker{Float64, MG64, MG64},
            }
            const XCWS_TPSS = XCWorkspace{Float64, XCJOB_TPSS}
            const PBE0_64 = typeof(resolve_functional(Val(:pbe0), Float64))
            const B2PLYP_64 = typeof(resolve_functional(Val(:b2plyp), Float64))
            const B2PLYP_32 = typeof(resolve_functional(Val(:b2plyp), Float32))
            const RHF_64 = typeof(resolve_functional(Val(:rhf), Float64))
            using QuantumEngine.Correlation: FrozenCore, MOIntegrals, MP2Workspace, frozen_core, ri_mo_integrals, mp2
            const MOI64 = MOIntegrals{Float64, Array{Float64, 3}}
            const MOI32 = MOIntegrals{Float32, Array{Float32, 3}}
            const MPW64 = MP2Workspace{Float64, QuantumEngine.Correlation._MP2Job{Float64, Array{Float64, 3}}}
            const MPW32 = MP2Workspace{Float32, QuantumEngine.Correlation._MP2Job{Float32, Array{Float32, 3}}}
            mo_kw(ctx, C, no, nv, f) = ri_mo_integrals(ctx, C, no, nv; blocks = (:ov, :oo, :vv), frozen = f)
            new_mp2ws(::Type{T}, mo, w) where {T} = MP2Workspace{T}(mo; nworkers = w)
            mp2_kw(r, mo, f, w) = mp2(r, mo; frozen = f, nworkers = w)
            exact_kw(eri, C, no, nv, f, limit) = QuantumEngine.Correlation.exact_mo_integrals(eri, C, no, nv; frozen = f, memory_limit_bytes = limit)
            mp2_eval(ev, mol) = ev(mol)
            moi_kw(r, bs, aux, i, f, limit) = QuantumEngine.Correlation.mo_integrals(r, bs, aux; integrals = i, frozen = f, memory_limit_bytes = limit)
            const MEV64 = QuantumEngine.Correlation.MP2Evaluator{Float64, QuantumEngine.Gradients.Evaluator{Float64, HartreeFock{PackedJK}}}
            const MEVRI64 = QuantumEngine.Correlation.MP2Evaluator{Float64, QuantumEngine.Gradients.Evaluator{Float64, HartreeFock{RIJK{BasisSet{Float64}}}}}
            const DHM64 = typeof(QuantumEngine.SCF.KohnSham(resolve_functional(Val(:b2plyp), Float64), PackedJK()))
            const MEVDH64 = QuantumEngine.Correlation.MP2Evaluator{Float64, QuantumEngine.Gradients.Evaluator{Float64, DHM64}}
            using QuantumEngine.Gradients: GradientResult, nuclear_repulsion_gradient!, energy_weighted_density!,
                OneElectronGradientWorkspace, one_electron_gradient!, pulay_gradient!
            new_oegw(bs) = OneElectronGradientWorkspace(bs)
            const OEG64 = OneElectronGradientWorkspace{Float64, typeof(boys!), BasisSet{Float64}}
            const OEG32 = OneElectronGradientWorkspace{Float32, typeof(boys!), BasisSet{Float32}}
            using QuantumEngine.Gradients: TwoElectronGradientWorkspace, RIGradientWorkspace, two_electron_gradient!
            const RIGW64 = RIGradientWorkspace{Float64, Ctx64, QuantumEngine.Integrals.ThreeCenterGradientWorkspace{Float64, Eng}}
            const TEW_D64 = TwoElectronGradientWorkspace{Float64, DirectJK, GWS64, Nothing}
            const TEW_P64 = TwoElectronGradientWorkspace{Float64, PackedJK, GWS64, Nothing}
            const TEW_D32 = TwoElectronGradientWorkspace{Float32, DirectJK, GWS32, Nothing}
            const TEW_RIJ64 = TwoElectronGradientWorkspace{Float64, RIJ{BasisSet{Float64}}, GWS64, RIGW64}
            const TEW_RIJK64 = TwoElectronGradientWorkspace{Float64, RIJK{BasisSet{Float64}}, Nothing, RIGW64}
            const TEW_RIK64 = TwoElectronGradientWorkspace{Float64, RIK{BasisSet{Float64}}, GWS64, RIGW64}
            dh_kw(r, spec, mo, f, w) = QuantumEngine.Correlation.double_hybrid_energy(r, spec, mo; frozen = f, nworkers = w)
            new_gresult(::Type{T}, n) where {T} = GradientResult{T}(n)
            const Mol32 = Molecule{Float32, Vector{Atom{Float32}}}
            using QuantumEngine.Gradients: GradientWorkspace, gradient!
            new_gws(m, bs, b) = GradientWorkspace(m, bs, b)
            const GR64 = typeof(GradientResult{Float64}(1))
            const GR32 = typeof(GradientResult{Float32}(1))
            const HFGW_D64 = GradientWorkspace{Float64, OEG64, TEW_D64, Mol, Nothing}
            const HFGW_P64 = GradientWorkspace{Float64, OEG64, TEW_P64, Mol, Nothing}
            const HFGW_D32 = GradientWorkspace{Float32, OEG32, TEW_D32, Mol32, Nothing}
            const KSGW_PBE64 = GradientWorkspace{Float64, OEG64, TEW_P64, Mol, XGW_PBE}
            using QuantumEngine.SCF: KSBuilder
            const KSB_PBE = KSBuilder{Float64, HFP64, QuantumEngine.SCF.XCTerm{Float64, XCWS_PBE}}
            const KSB_HF = KSBuilder{Float64, HFP64, Nothing}
            using QuantumEngine.Geometry: OptimizationOptions, OptimizationState, converged, write_opt_line, write_trajectory_frame
            new_opts(::Type{T}) where {T} = OptimizationOptions{T}()
            new_state(X, E, G) = OptimizationState(X, E, G)
            using QuantumEngine.Geometry: RedundantInternals, internals, bmatrix, bmatrix!, ginverse!, back_transform!, primitive_values!
            using QuantumEngine.Geometry: LindhWorkspace, ModelHessianWorkspace, model_hessian, model_hessian!
            using QuantumEngine.Geometry: NEBOptions, interpolate_images, neb, neb_force!
            struct NEBWell
                k::Float64
            end
            function (w::NEBWell)(mol::Mol)
                G = zeros(3, length(mol.atoms))
                for (c, a) in enumerate(mol.atoms), j in 1:3
                    G[j, c] = w.k * a.position[j]
                end
                return sum(abs2, G) / (2 * w.k), G
            end
            neb_kw(ev, r, p, nimages, k, climbing, options) = neb(ev, r, p; nimages, k, climbing, options)
            neb_options_kw(max_steps, step, max_displacement, force_tol) =
                NEBOptions{Float64}(; max_steps, step, max_displacement, force_tol)
            const MHW64 = ModelHessianWorkspace{Float64}
            const LHW64 = LindhWorkspace{Float64}
            const RI64 = RedundantInternals{Float64}
            internals_kw(m, torsions) = internals(m; torsions)
            back_transform_kw(X, ri, dq, maxiter, tol) = back_transform!(X, ri, dq; maxiter, tol)
            using QuantumEngine.Geometry: RICOptimizer, optimize, step!
            struct TrimQuad end
            function (::TrimQuad)(mol::Molecule{Float64})
                G = zeros(3, length(mol.atoms))
                E = 0.0
                for (c, a) in enumerate(mol.atoms), k in 1:3
                    d = a.position[k] - 0.1 * k * c
                    G[k, c] = d
                    E += d * d / 2
                end
                return E, G
            end
            new_ric() = RICOptimizer{Float64}()
            optimize_run(ev, mol) = optimize(ev, mol)
            optimize_log(ev, mol, log, trajectory) = optimize(ev, mol; log, trajectory)
            using QuantumEngine.Geometry: Constraint, constraint_rows!, ConstrainedStepWorkspace, constrained_step!, constrained_step
            using QuantumEngine.Geometry: ConstraintWorkspace, restore_constraints!, RangeSpaceWorkspace, range_space_step!
            new_constraint(c, mol) = Constraint(c, mol)
            restore_kw(X, cs, ws, maxiter, tol) = restore_constraints!(X, cs, ws; maxiter, tol)
            optimize_constrained(ev, mol, constraints) = optimize(ev, mol; constraints)
            const CS64 = Vector{Constraint{Float64}}
            using QuantumEngine.Geometry: CartesianBFGS, CartesianLBFGS
            optimize_bfgs(ev, mol) = optimize(ev, mol; optimizer = CartesianBFGS())
            optimize_lbfgs(ev, mol) = optimize(ev, mol; optimizer = CartesianLBFGS())
            optimize_bfgs_constrained(ev, mol, constraints) = optimize(ev, mol; constraints, optimizer = CartesianBFGS())
        end,
        # The rendering of every error type and of `InputWarning` into an `IOBuffer`, which the
        # juliac entry prints; the element lookups by symbol and by atomic number; and the atom and
        # molecule constructors, the element-number lookup, the electron counts and the nuclear
        # repulsion in Float64 and Float32; and the xyz writer and the xyz, PDB and CIF readers,
        # through their default and their full keyword calls, with the line helpers they share.
        Base.showerror(IOBuffer, InputError),
        Base.showerror(IOBuffer, BasisError),
        Base.showerror(IOBuffer, SCFNotConverged),
        Base.showerror(IOBuffer, OptimizationFailed),
        Base.showerror(IOBuffer, NotImplemented),
        Base.showerror(IOBuffer, FunctionalUnavailable),
        Base.showerror(IOBuffer, NumericalError),
        Base.showerror(IOBuffer, QuantumEngine.Errors.JSONSyntaxError),
        Base.show(IOBuffer, InputWarning),
        QuantumEngine.element(String),
        QuantumEngine.element(Int),
        new_atom(String, Vector{Float64}),
        new_atom(String, Vector{Float32}),
        new_atom(SubString{String}, Vector{Float64}),
        new_atom(SubString{String}, Vector{Float32}),
        new_atom_mass(String, Vector{Float64}, Float64),
        new_atom_mass(String, Vector{Float32}, Float32),
        new_molecule(Vector{Atom{Float64}}),
        new_molecule(Vector{Atom{Float32}}),
        QuantumEngine.System.element_number(String),
        QuantumEngine.System.element_number(SubString{String}),
        QuantumEngine.basis_element(Atom{Float64}),
        QuantumEngine.basis_element(Atom{Float32}),
        QuantumEngine.nuclear_repulsion(Molecule{Float64, Vector{Atom{Float64}}}),
        QuantumEngine.nuclear_repulsion(Molecule{Float32, Vector{Atom{Float32}}}),
        QuantumEngine.nelectrons(Molecule{Float64, Vector{Atom{Float64}}}),
        QuantumEngine.nelectrons(Molecule{Float32, Vector{Atom{Float32}}}),
        QuantumEngine.nalpha(Molecule{Float64, Vector{Atom{Float64}}}),
        QuantumEngine.nalpha(Molecule{Float32, Vector{Atom{Float32}}}),
        QuantumEngine.nbeta(Molecule{Float64, Vector{Atom{Float64}}}),
        QuantumEngine.nbeta(Molecule{Float32, Vector{Atom{Float32}}}),
        QuantumEngine.read_xyz(IOBuffer),
        QuantumEngine.read_pdb(IOBuffer),
        QuantumEngine.read_cif(IOBuffer),
        read_xyz_kw(IOBuffer, String, Bool, Vector{InputWarning}),
        read_pdb_kw(IOBuffer, String, Bool, Vector{InputWarning}),
        read_cif_kw(IOBuffer, String, Bool, Vector{InputWarning}),
        QuantumEngine.write_xyz(IOBuffer, Vector{Atom{Float64}}),
        QuantumEngine.write_xyz(IOBuffer, Vector{Atom{Float32}}),
        write_xyz_kw(IOBuffer, Vector{Atom{Float64}}, String),
        write_xyz_kw(IOBuffer, Vector{Atom{Float32}}, String),
        QuantumEngine.IO.input_line(String, Int),
        QuantumEngine.IO.reject_or_warn(String, Int, Bool, Vector{InputWarning}, Symbol, String),
        # The formatters, in Float64 and Float32, and the logger's line writer and two of its fixed
        # output lines, on a logger that writes to an `IOBuffer` with no log file.
        QuantumEngine.IO.fmt_fixed(Float64, Int, Int),
        QuantumEngine.IO.fmt_fixed(Float32, Int, Int),
        QuantumEngine.IO.fmt_exp(Float64, Int),
        QuantumEngine.IO.fmt_exp(Float32, Int),
        fmt_exp_kw(Float64, Int, Int),
        QuantumEngine.IO.print_total_energy(QuantumEngine.IO.Logger{IOBuffer, Base.DevNull}, Float64),
        QuantumEngine.IO.report_optimization_step(QuantumEngine.IO.Logger{IOBuffer, Base.DevNull}, Int, Float64, Float64),
        QuantumEngine.IO.log_print(QuantumEngine.IO.Logger{IOBuffer, Base.DevNull}, QuantumEngine.IO.Verbosity, String),
        # The Molden writer on Float64 and Float32 data and the reader through its default and its
        # keyword call, with the data-type constructors they use.
        new_shell(Int, Int, Vector{Float64}, Vector{Float64}),
        new_shell(Int, Int, Vector{Float32}, Vector{Float32}),
        new_orbitals(Vector{Float64}, Vector{Float64}, Matrix{Float64}),
        new_orbitals(Vector{Float32}, Vector{Float32}, Matrix{Float32}),
        new_data(String, Vector{Atom{Float64}}, Vector{MoldenShell{Float64}}, MoldenOrbitals{Float64}, Nothing),
        new_data(String, Vector{Atom{Float64}}, Vector{MoldenShell{Float64}}, MoldenOrbitals{Float64}, MoldenOrbitals{Float64}),
        new_data(String, Vector{Atom{Float32}}, Vector{MoldenShell{Float32}}, MoldenOrbitals{Float32}, Nothing),
        QuantumEngine.IO.write_molden(IOBuffer, MoldenData{Float64}),
        QuantumEngine.IO.write_molden(IOBuffer, MoldenData{Float32}),
        QuantumEngine.IO.read_molden(IOBuffer),
        read_molden_kw(IOBuffer, String),
        # The Q-CHK container: its dataset, group and container constructors, the writer on a stream and a
        # path, the readers on a stream, bytes and a path, the listings and every typed read.
        new_dataset(Float64),
        new_dataset(Float32),
        new_dataset(Int),
        new_dataset(String),
        new_dataset(Vector{Float64}),
        new_dataset(Matrix{Float64}),
        new_dataset(Vector{Float32}),
        new_dataset(Vector{Int}),
        new_dataset(Array{Float64, 3}),
        new_qgroup(String, QEntries, QEntries),
        new_qcontainer(Vector{QuantumEngine.IO.QChkGroup}),
        QuantumEngine.IO.write_qchk(IOBuffer, QuantumEngine.IO.QChkContainer),
        QuantumEngine.IO.write_qchk(String, QuantumEngine.IO.QChkContainer),
        QuantumEngine.IO.read_qchk(IOBuffer),
        QuantumEngine.IO.read_qchk(Vector{UInt8}),
        QuantumEngine.IO.read_qchk(String),
        read_qchk_kw(IOBuffer, String),
        QuantumEngine.IO.qchk_groups(QuantumEngine.IO.QChkContainer),
        QuantumEngine.IO.qchk_datasets(QuantumEngine.IO.QChkContainer, String),
        QuantumEngine.IO.qchk_attributes(QuantumEngine.IO.QChkContainer, String),
        QuantumEngine.IO.read_dataset(QuantumEngine.IO.QChkContainer, String, String, Type{Vector{Float64}}),
        QuantumEngine.IO.read_dataset(QuantumEngine.IO.QChkContainer, String, String, Type{Matrix{Float64}}),
        QuantumEngine.IO.read_dataset(QuantumEngine.IO.QChkContainer, String, String, Type{Vector{Float32}}),
        QuantumEngine.IO.read_dataset(QuantumEngine.IO.QChkContainer, String, String, Type{Vector{Int}}),
        QuantumEngine.IO.read_dataset(QuantumEngine.IO.QChkContainer, String, String, Type{Float64}),
        QuantumEngine.IO.read_dataset(QuantumEngine.IO.QChkContainer, String, String, Type{String}),
        QuantumEngine.IO.read_attribute(QuantumEngine.IO.QChkContainer, String, String, Type{Float64}),
        QuantumEngine.IO.read_attribute(QuantumEngine.IO.QChkContainer, String, String, Type{Int}),
        QuantumEngine.IO.read_attribute(QuantumEngine.IO.QChkContainer, String, String, Type{String}),
        # The word lookups of `Input` on `String` and `SubString{String}` words, `method_word` on
        # vectors and views of both, the word lists, the input types' default constructors and
        # `use_fock_damping`.
        new_input(),
        new_solvation(),
        new_parsed(InputFile, Vector{InputWarning}),
        QuantumEngine.Input.use_fock_damping(InputFile),
        QuantumEngine.Input.run_mode_word(String),
        QuantumEngine.Input.run_mode_word(SS),
        QuantumEngine.Input.solvation_word(String),
        QuantumEngine.Input.solvation_word(SS),
        QuantumEngine.Input.vdw_kernel_word(String),
        QuantumEngine.Input.vdw_kernel_word(SS),
        QuantumEngine.Input.tddft_method_word(String),
        QuantumEngine.Input.tddft_method_word(SS),
        QuantumEngine.Input.grid_word(String),
        QuantumEngine.Input.grid_word(SS),
        QuantumEngine.Input.irc_direction_word(String),
        QuantumEngine.Input.irc_direction_word(SS),
        QuantumEngine.Input.compute_mode_word(String),
        QuantumEngine.Input.compute_mode_word(SS),
        QuantumEngine.Input.diis_word(String),
        QuantumEngine.Input.diis_word(SS),
        QuantumEngine.Input.population_word(String),
        QuantumEngine.Input.population_word(SS),
        QuantumEngine.Input.surface_word(String),
        QuantumEngine.Input.surface_word(SS),
        QuantumEngine.Input.thermostat_word(String),
        QuantumEngine.Input.thermostat_word(SS),
        QuantumEngine.Input.method_word(Vector{String}),
        QuantumEngine.Input.method_word(Vector{SS}),
        QuantumEngine.Input.method_word(VS),
        QuantumEngine.Input.method_word(VSS),
        QuantumEngine.Input.accepted_run_modes(),
        QuantumEngine.Input.accepted_methods(),
        QuantumEngine.Input.accepted_solvation_models(),
        QuantumEngine.Input.solvent_index(String, Vector{SolventRow}),
        QuantumEngine.Input.solvent_index(SS, Vector{SolventRow}),
        QuantumEngine.Input.shipped_solvents(),
        QuantumEngine.Input.accepted_solvents(),
        QuantumEngine.Input.accepted_solvents(Vector{SolventRow}),
        QuantumEngine.Input.accepted_vdw_kernels(),
        QuantumEngine.Input.accepted_tddft_methods(),
        QuantumEngine.Input.accepted_grids(),
        QuantumEngine.Input.accepted_irc_directions(),
        QuantumEngine.Input.accepted_thermostats(),
        QuantumEngine.Input.accepted_compute_modes(),
        QuantumEngine.Input.accepted_diis_methods(),
        QuantumEngine.Input.accepted_populations(),
        QuantumEngine.Input.accepted_surfaces(),
        # The `.inp` parser through its default and its keyword call on `String` and
        # `SubString{String}` text, the molecule of its result and the keyword list: the calls the
        # juliac entry makes. Of `parse_input`, the format lookup and the paths of an `.inp` file
        # and of a molecule file are validated.
        QuantumEngine.Input.input_format(String),
        QuantumEngine.Input.input_format(SubString{String}),
        QuantumEngine.Input._inp_file(String, Bool, Vector{SolventRow}),
        QuantumEngine.Input._molecule_input(QuantumEngine.Input.InputFormat, String, String, Bool),
        QuantumEngine.parse_inp(String),
        QuantumEngine.parse_inp(SubString{String}),
        parse_inp_kw(String, String, Bool),
        parse_inp_kw(SubString{String}, String, Bool),
        QuantumEngine.molecule(InputFile),
        QuantumEngine.Input.accepted_keywords(),
        # The structured-input walker on a `Node` tree through its keyword calls, and the `Node`
        # constructors. Not trim-safe: `node` and `parse_dict` on a `Dict{String, Any}`, whose
        # values are `Any`; TrimCheck rejects them. StrictMode judges them (`test/strict`).
        parse_structured_src(Node, String),
        parse_structured_kw(Node, String, Bool),
        QuantumEngine.Input.json_node(String),
        parse_json_kw(String, String, Bool),
        new_node(Nothing),
        new_node(Bool),
        new_node(Int),
        new_node(Float64),
        new_node(String),
        new_node(Vector{Node}),
        new_map(Vector{String}, Vector{Node}),
        # The JSON scanner on `String` and `SubString{String}` text, and the ECP JSON readers built
        # on it.
        QuantumEngine.IO.parse_json_value(String),
        QuantumEngine.IO.parse_json_value(SubString{String}),
        QuantumEngine.Basis.parse_ecp_json(IOBuffer),
        QuantumEngine.Basis.read_ecp_json(String),
        # The shell geometry helpers of `Basis` in Float64 and Float32, the AO range of a shell and
        # the shell pairs of a basis set.
        QuantumEngine.Basis.ncart(Int),
        QuantumEngine.Basis.cartesian_component(Int, Int),
        QuantumEngine.Basis.primitive_norm(Float64, Int, Int, Int),
        QuantumEngine.Basis.primitive_norm(Float32, Int, Int, Int),
        QuantumEngine.Basis.contraction_renorm(Vector{Float64}, Vector{Float64}, Int),
        QuantumEngine.Basis.contraction_renorm(Vector{Float32}, Vector{Float32}, Int),
        QuantumEngine.Basis.ao_range(QuantumEngine.Basis.Shell{Float64}),
        QuantumEngine.Basis.ao_range(QuantumEngine.Basis.Shell{Float32}),
        QuantumEngine.Basis.shell_pairs(QuantumEngine.Basis.BasisSet{Float64}),
        QuantumEngine.Basis.shell_pairs(QuantumEngine.Basis.BasisSet{Float32}),
        # The `.gbs` reader on an `IOBuffer` and on an `IOStream`, through its keyword call, and the
        # element lookup of a basis file by path.
        parse_gbs_kw(IOBuffer, String),
        parse_gbs_kw(IOStream, String),
        QuantumEngine.Basis.read_element_basis(String, String),
        # The basis names on `String` names, the search path through its default and its keyword
        # call, and the file lookup through its default and its keyword call.
        QuantumEngine.Basis.normalize_basis_name(String),
        QuantumEngine.Basis.candidate_stems(String),
        QuantumEngine.Basis.basis_search_paths(),
        search_paths_kw(Dict{String, String}, String),
        search_paths_kw(Dict{String, String}, Nothing),
        QuantumEngine.Basis.locate_basis_file(String),
        locate_kw(String, Vector{String}),
        # The molecular basis through its default method and keyword call in Float64, and the typed
        # method in Float32 through its keyword call.
        QuantumEngine.build_basis(Molecule{Float64, Vector{Atom{Float64}}}, String),
        build_kw(Molecule{Float64, Vector{Atom{Float64}}}, String, Vector{String}),
        build_f32(Molecule{Float64, Vector{Atom{Float64}}}, String, Vector{String}),
        # The Boys function of `Integrals` in Float64 and Float32.
        QuantumEngine.boys!(Vector{Float64}, Int, Float64),
        QuantumEngine.boys!(Vector{Float32}, Int, Float32),
        QuantumEngine.boys(Int, Float64),
        QuantumEngine.boys(Int, Float32),
        # erf and erfc of `Integrals.Special` in Float64 and Float32.
        QuantumEngine.Integrals.Special.erf(Float64),
        QuantumEngine.Integrals.Special.erf(Float32),
        QuantumEngine.Integrals.Special.erfc(Float64),
        QuantumEngine.Integrals.Special.erfc(Float32),
        # The Hermite coefficients and the shell-pair data of `Integrals` in Float64 and Float32,
        # through the default and the keyword call.
        QuantumEngine.Integrals.hermite_E!(Array{Float64, 3}, Int, Int, Float64, Float64, Float64),
        QuantumEngine.Integrals.hermite_E!(Array{Float64, 3}, Int, Int, Float64, Float64, Float64, Float64),
        QuantumEngine.Integrals.hermite_E!(Array{Float32, 3}, Int, Int, Float32, Float32, Float32),
        QuantumEngine.Integrals.hermite_E!(Array{Float32, 3}, Int, Int, Float32, Float32, Float32, Float32),
        QuantumEngine.Integrals.pair_index(Int, Int),
        new_pairs(BasisSet{Float64}),
        new_pairs(BasisSet{Float32}),
        new_pairs_kw(BasisSet{Float64}, Int),
        new_pairs_kw(BasisSet{Float32}, Int),
        # The Hermite Coulomb table of `Integrals` in Float64 and Float32, with the default and an explicit
        # Boys function, and its index and length.
        QuantumEngine.Integrals.hermite_R!(Vector{Float64}, Vector{Float64}, Int, Float64, SVector{3, Float64}),
        QuantumEngine.Integrals.hermite_R!(
            Vector{Float64}, Vector{Float64}, Int, Float64, SVector{3, Float64}, typeof(QuantumEngine.Integrals.boys!)
        ),
        QuantumEngine.Integrals.hermite_R!(Vector{Float32}, Vector{Float32}, Int, Float32, SVector{3, Float32}),
        QuantumEngine.Integrals.hermite_R!(
            Vector{Float32}, Vector{Float32}, Int, Float32, SVector{3, Float32}, typeof(QuantumEngine.Integrals.boys!)
        ),
        QuantumEngine.Integrals.hermite_index(Int, Int, Int),
        QuantumEngine.Integrals.hermite_R_length(Int),
        # The one-electron workspace, serial and threaded, and `close`; the workspace and allocating
        # forms of the overlap, kinetic and nuclear-attraction matrices; and the core Hamiltonian of
        # `Integrals` in Float64 and Float32. `new_ws_kw` types its Boys function `F` so that it compiles
        # for `typeof(boys!)`, not `Function`.
        new_ws(BasisSet{Float64}),
        new_ws(BasisSet{Float32}),
        new_ws_kw(BasisSet{Float64}, typeof(boys!)),
        new_ws_kw(BasisSet{Float32}, typeof(boys!)),
        new_ws_threaded(BasisSet{Float64}),
        new_ws_threaded(BasisSet{Float32}),
        Base.close(WS64),
        Base.close(WS32),
        QuantumEngine.Integrals.overlap!(Matrix{Float64}, BasisSet{Float64}, WS64),
        QuantumEngine.Integrals.overlap!(Matrix{Float32}, BasisSet{Float32}, WS32),
        QuantumEngine.Integrals.kinetic!(Matrix{Float64}, BasisSet{Float64}, WS64),
        QuantumEngine.Integrals.kinetic!(Matrix{Float32}, BasisSet{Float32}, WS32),
        QuantumEngine.Integrals.nuclear_attraction!(Matrix{Float64}, BasisSet{Float64}, Mol, WS64),
        QuantumEngine.Integrals.nuclear_attraction!(Matrix{Float32}, BasisSet{Float32}, Mol, WS32),
        QuantumEngine.Integrals.overlap(BasisSet{Float64}),
        QuantumEngine.Integrals.overlap(BasisSet{Float32}),
        QuantumEngine.Integrals.kinetic(BasisSet{Float64}),
        QuantumEngine.Integrals.kinetic(BasisSet{Float32}),
        QuantumEngine.Integrals.nuclear_attraction(BasisSet{Float64}, Mol),
        QuantumEngine.Integrals.nuclear_attraction(BasisSet{Float32}, Mol),
        QuantumEngine.Integrals.core_hamiltonian(BasisSet{Float64}, Mol),
        QuantumEngine.Integrals.core_hamiltonian(BasisSet{Float32}, Mol),
        # The dipole, angular-momentum and ESP matrices of `Integrals` in Float64 and Float32. `esp_kw`
        # types its Boys function `F` so that it compiles for `typeof(boys!)`, not `Function`.
        QuantumEngine.Integrals.dipole(BasisSet{Float64}),
        QuantumEngine.Integrals.dipole(BasisSet{Float32}),
        dip_o(BasisSet{Float64}, SVector{3, Float64}),
        dip_o(BasisSet{Float32}, SVector{3, Float32}),
        ang(BasisSet{Float64}, SVector{3, Float64}),
        ang(BasisSet{Float32}, SVector{3, Float32}),
        QuantumEngine.Integrals.esp_matrix(BasisSet{Float64}, SVector{3, Float64}),
        QuantumEngine.Integrals.esp_matrix(BasisSet{Float32}, SVector{3, Float32}),
        esp_kw(BasisSet{Float64}, SVector{3, Float64}, typeof(boys!)),
        esp_kw(BasisSet{Float32}, SVector{3, Float32}, typeof(boys!)),
        # The integral thresholds, the ERI engine and the shell-quartet ERIs of `Integrals` in Float64
        # and Float32.
        new_engine(BasisSet{Float64}),
        new_engine(BasisSet{Float32}),
        new_thresholds(),
        QuantumEngine.Integrals.eri_shell_quartet!(
            Array{Float64, 4}, ERIWorkspace{Float64}, MDEngine{Float64, typeof(boys!)}, Int, Int, Int, Int
        ),
        QuantumEngine.Integrals.eri_shell_quartet!(
            Array{Float32, 4}, ERIWorkspace{Float32}, MDEngine{Float32, typeof(boys!)}, Int, Int, Int, Int
        ),
        # The J/K workspace, serial and threaded, and `close`; and `jk!` (one and two densities, with
        # and without K), `coulomb!` and `exchange!` of `Integrals` in Float64, whose one method each
        # holds the serial and the threaded path.
        new_jk_ws(Eng),
        new_jk_ws_threaded(Eng),
        Base.close(JKW),
        QuantumEngine.Integrals.jk!(M1, M1, JKW, Eng, M1),
        QuantumEngine.Integrals.jk!(M2, M2, JKW, Eng, M2),
        jk_no_K(M1, M1, JKW, Eng, M1),
        QuantumEngine.Integrals.coulomb!(Matrix{Float64}, JKW, Eng, Matrix{Float64}),
        QuantumEngine.Integrals.exchange!(Matrix{Float64}, JKW, Eng, Matrix{Float64}),
        # The packed ERI store and its `jk!` (one and two densities, with and without K) of
        # `Integrals` in Float64.
        new_store(Eng),
        QuantumEngine.Integrals.jk!(M1, M1, Store, M1),
        QuantumEngine.Integrals.jk!(M2, M2, Store, M2),
        packed_no_K(M1, M1, Store, M1),
        # Density fitting of `Integrals` in Float64 and Float32: the metric, the three-center
        # integrals, the context through its default and its keyword call (in core or direct, serial or
        # threaded: one method each), `close`, and its J and K.
        new_ctx(BasisSet{Float64}, BasisSet{Float64}),
        new_ctx(BasisSet{Float32}, BasisSet{Float32}),
        new_ctx_kw(BasisSet{Float64}, BasisSet{Float64}),
        new_ctx_kw(BasisSet{Float32}, BasisSet{Float32}),
        QuantumEngine.Integrals.two_center(BasisSet{Float64}),
        QuantumEngine.Integrals.two_center(BasisSet{Float32}),
        metric_kw(BasisSet{Float64}),
        Base.close(Ctx64),
        QuantumEngine.Integrals.three_center!(Matrix{Float64}, ERIWorkspace{Float64}, MDEngine{Float64, typeof(boys!)}, BasisSet{Float64}),
        QuantumEngine.Integrals.three_center!(Matrix{Float32}, ERIWorkspace{Float32}, MDEngine{Float32, typeof(boys!)}, BasisSet{Float32}),
        QuantumEngine.Integrals.ri_coulomb!(Matrix{Float64}, Ctx64, Matrix{Float64}),
        QuantumEngine.Integrals.ri_coulomb!(Matrix{Float32}, Ctx32, Matrix{Float32}),
        QuantumEngine.Integrals.ri_exchange!(Matrix{Float64}, Ctx64, Matrix{Float64}),
        QuantumEngine.Integrals.ri_exchange!(Matrix{Float32}, Ctx32, Matrix{Float32}),
        # The MO transforms of `Integrals` in Float64 and Float32: (ia|jb) and (ij|ab) on the engine and the
        # density-fitted MO tensor on a context.
        QuantumEngine.Integrals.mo_eri_ovov(MDEngine{Float64, typeof(boys!)}, Matrix{Float64}, Matrix{Float64}),
        QuantumEngine.Integrals.mo_eri_ovov(MDEngine{Float32, typeof(boys!)}, Matrix{Float32}, Matrix{Float32}),
        QuantumEngine.Integrals.mo_eri_oovv(MDEngine{Float64, typeof(boys!)}, Matrix{Float64}, Matrix{Float64}),
        QuantumEngine.Integrals.mo_eri_oovv(MDEngine{Float32, typeof(boys!)}, Matrix{Float32}, Matrix{Float32}),
        QuantumEngine.Integrals.ri_mo_tensor(Ctx64, Matrix{Float64}, Matrix{Float64}),
        QuantumEngine.Integrals.ri_mo_tensor(Ctx32, Matrix{Float32}, Matrix{Float32}),
        # The first derivatives of `Integrals` in Float64 and Float32: the one-electron gradients (the
        # nuclear one through its default and its keyword call), the ERI gradient workspace and its
        # contraction with one and two densities, and the RI gradients.
        QuantumEngine.Integrals.overlap_gradient!(D64, BasisSet{Float64}, Int, WS64),
        QuantumEngine.Integrals.overlap_gradient!(D32, BasisSet{Float32}, Int, WS32),
        QuantumEngine.Integrals.kinetic_gradient!(D64, BasisSet{Float64}, Int, WS64),
        QuantumEngine.Integrals.kinetic_gradient!(D32, BasisSet{Float32}, Int, WS32),
        QuantumEngine.Integrals.nuclear_attraction_gradient!(D64, BasisSet{Float64}, Mol, Int, WS64),
        QuantumEngine.Integrals.nuclear_attraction_gradient!(D32, BasisSet{Float32}, Mol, Int, WS32),
        nuc_grad_kw(D64, BasisSet{Float64}, Mol, Int, WS64, Bool),
        nuc_grad_kw(D32, BasisSet{Float32}, Mol, Int, WS32, Bool),
        new_gws(Eng),
        new_gws(Eng32),
        eri_grad(Matrix{Float64}, GWS64, Eng, M1, Float64),
        eri_grad(Matrix{Float64}, GWS64, Eng, M2, Float64),
        eri_grad(Matrix{Float32}, GWS32, Eng32, Tuple{Matrix{Float32}}, Float64),
        eri_grad(Matrix{Float32}, GWS32, Eng32, NTuple{2, Matrix{Float32}}, Float64),
        QuantumEngine.Integrals.ri_three_center_gradient!(Matrix{Float64}, Ctx64, Matrix{Float64}),
        QuantumEngine.Integrals.ri_three_center_gradient!(Matrix{Float32}, Ctx32, Matrix{Float32}),
        QuantumEngine.Integrals.ri_two_center_gradient!(Matrix{Float64}, Ctx64, Matrix{Float64}),
        QuantumEngine.Integrals.ri_two_center_gradient!(Matrix{Float32}, Ctx32, Matrix{Float32}),
        # The second derivatives of `Integrals` in Float64: the hessian workspace and its three forms (the
        # nuclear one through its default and its keyword call), and the shell-quartet ERIs of an engine
        # whose basis set has second-order Taylor centers in six coordinates.
        new_hw(BasisSet{Float64}),
        QuantumEngine.Integrals.overlap_hessian!(H64, BasisSet{Float64}, Int, Int, HW64),
        QuantumEngine.Integrals.kinetic_hessian!(H64, BasisSet{Float64}, Int, Int, HW64),
        QuantumEngine.Integrals.nuclear_attraction_hessian!(H64, BasisSet{Float64}, Mol, Int, Int, HW64),
        nuc_hess_kw(H64, BasisSet{Float64}, Mol, Int, Int, HW64, Bool),
        QuantumEngine.Integrals.eri_shell_quartet!(Array{S6, 4}, ERIWorkspace{S6}, EngT, Int, Int, Int, Int),
        # The options of `SCF` through the default and keyword constructors in Float64 and Float32, the
        # tolerance floors, the result types and their densities, and the rendering of `SCFCancelled`.
        new_opts(),
        new_opts_kw(Float64),
        new_opts32(),
        new_opts32_kw(Float32, Float32, Float32),
        QuantumEngine.SCF.energy_floor(Type{Float64}, Float64),
        QuantumEngine.SCF.energy_floor(Type{Float32}, Float32),
        QuantumEngine.SCF.commutator_floor(Type{Float64}, Int, Float64, Float64, Float64),
        QuantumEngine.SCF.commutator_floor(Type{Float32}, Int, Float32, Float32, Float32),
        QuantumEngine.SCF.density_floor(Type{Float64}, Int, Float64),
        QuantumEngine.SCF.density_floor(Type{Float32}, Int, Float32),
        QuantumEngine.SCF.overlap_tol(Type{Float64}, Int, Float64),
        QuantumEngine.SCF.overlap_tol(Type{Float32}, Int, Float32),
        overlap_tol_kw(Type{Float64}, Int, Float64, Float64),
        new_ec(Type{Float64}, Float64),
        new_ec(Type{Float32}, Float32),
        QuantumEngine.SCF.total(EnergyComponents{Float64}),
        QuantumEngine.SCF.total(EnergyComponents{Float32}),
        new_result(
            RestrictedReference, Float64, Int, Tuple{Matrix{Float64}}, Tuple{Matrix{Float64}}, Tuple{Matrix{Float64}},
            Tuple{Vector{Float64}}, Tuple{Vector{Float64}}, Int, Int, EnergyComponents{Float64}, Vector{IterationRecord{Float64}},
        ),
        new_result(
            UnrestrictedReference, Float32, Int, NTuple{2, Matrix{Float32}}, NTuple{2, Matrix{Float32}}, NTuple{2, Matrix{Float32}},
            NTuple{2, Vector{Float32}}, NTuple{2, Vector{Float32}}, Int, Int, EnergyComponents{Float32}, Vector{IterationRecord{Float32}},
        ),
        QuantumEngine.SCF.total_density(R64),
        QuantumEngine.SCF.total_density(U64),
        QuantumEngine.SCF.alpha_density(R32),
        QuantumEngine.SCF.alpha_density(U32),
        QuantumEngine.SCF.beta_density(R64),
        QuantumEngine.SCF.beta_density(U32),
        new_summary(Type{Float64}, Float64, Int, Int, Int, Int, Float64),
        Base.showerror(IOBuffer, SCFCancelled),
        # The symmetric eigensolver of `SCF` and its workspace, on matrices and on views.
        new_ews(Type{Float64}, Int),
        new_ews(Type{Float32}, Int),
        QuantumEngine.SCF.symmetric_eigen!(Vector{Float64}, Matrix{Float64}, Matrix{Float64}, EigenWorkspace{Float64}),
        QuantumEngine.SCF.symmetric_eigen!(Vector{Float32}, Matrix{Float32}, Matrix{Float32}, EigenWorkspace{Float32}),
        QuantumEngine.SCF.symmetric_eigen!(SubV{Float64}, SubM{Float64}, SubM{Float64}, EigenWorkspace{Float64}),
        # The orthogonalizer, the Roothaan solve, the occupations, the density and the guesses of `SCF`,
        # on matrices and on views, and the density guess.
        QuantumEngine.SCF.lowdin_orthogonalizer!(Matrix{Float64}, Matrix{Float64}, Matrix{Float64}, EigenWorkspace{Float64}),
        QuantumEngine.SCF.lowdin_orthogonalizer!(Matrix{Float32}, Matrix{Float32}, Matrix{Float32}, EigenWorkspace{Float32}),
        lowdin_kw(SubM{Float64}, SubM{Float64}, SubM{Float64}, EigenWorkspace{Float64}, Float64, Bool),
        QuantumEngine.SCF.roothaan!(Matrix{Float64}, Vector{Float64}, Matrix{Float64}, Matrix{Float64}, EigenWorkspace{Float64}),
        QuantumEngine.SCF.roothaan!(Matrix{Float32}, Vector{Float32}, Matrix{Float32}, Matrix{Float32}, EigenWorkspace{Float32}),
        QuantumEngine.SCF.roothaan!(SubM{Float64}, SubV{Float64}, SubM{Float64}, SubM{Float64}, EigenWorkspace{Float64}),
        QuantumEngine.SCF.occupations!(Vector{Float64}, Vector{Float64}, Int, Int, SCFOptions{Float64}, EigenWorkspace{Float64}),
        QuantumEngine.SCF.occupations!(Vector{Float32}, Vector{Float32}, Int, Int, SCFOptions{Float32}, EigenWorkspace{Float32}),
        QuantumEngine.SCF.density!(Matrix{Float64}, Matrix{Float64}, Vector{Float64}, EigenWorkspace{Float64}),
        QuantumEngine.SCF.density!(Matrix{Float32}, Matrix{Float32}, Vector{Float32}, EigenWorkspace{Float32}),
        QuantumEngine.SCF.density!(SubM{Float64}, SubM{Float64}, SubV{Float64}, EigenWorkspace{Float64}),
        QuantumEngine.SCF.rohf_fock!(Matrix{Float64}, Matrix{Float64}, Matrix{Float64}, Matrix{Float64}, Matrix{Float64}, Matrix{Float64}, Int, Int, NTuple{3, Float64}, EigenWorkspace{Float64}),
        QuantumEngine.SCF.rohf_fock!(Matrix{Float32}, Matrix{Float32}, Matrix{Float32}, Matrix{Float32}, Matrix{Float32}, Matrix{Float32}, Int, Int, NTuple{3, Float32}, EigenWorkspace{Float32}),
        QuantumEngine.SCF.rohf_gradient!(Matrix{Float64}, Matrix{Float64}, Int, Int),
        QuantumEngine.SCF.energy_weighted_density!(Matrix{Float64}, Tuple{Matrix{Float64}}, Tuple{Matrix{Float64}}, Tuple{Vector{Float64}}, EigenWorkspace{Float64}),
        QuantumEngine.SCF.energy_weighted_density!(Matrix{Float32}, NTuple{2, Matrix{Float32}}, NTuple{2, Matrix{Float32}}, NTuple{2, Vector{Float32}}, EigenWorkspace{Float32}),
        QuantumEngine.SCF.gwh_guess!(Matrix{Float64}, Vector{Float64}, Matrix{Float64}, Matrix{Float64}, Matrix{Float64}, EigenWorkspace{Float64}),
        QuantumEngine.SCF.gwh_guess!(Matrix{Float32}, Vector{Float32}, Matrix{Float32}, Matrix{Float32}, Matrix{Float32}, EigenWorkspace{Float32}),
        QuantumEngine.SCF.core_guess!(Matrix{Float64}, Vector{Float64}, Matrix{Float64}, Matrix{Float64}, EigenWorkspace{Float64}),
        core_kw(Matrix{Float64}, Vector{Float64}, Matrix{Float64}, Matrix{Float64}, EigenWorkspace{Float64}, Float64),
        new_dguess(Tuple{Matrix{Float64}}, Tuple{Matrix{Float64}}, Tuple{Vector{Float64}}),
        new_dguess(NTuple{2, Matrix{Float32}}, NTuple{2, Matrix{Float32}}, NTuple{2, Vector{Float32}}),
        # DIIS of `SCF`, on matrices and on views.
        new_diis(Type{Float64}, Int, Int),
        new_diis(Type{Float32}, Int, Int),
        Base.push!(DIIS{Float64}, Matrix{Float64}, Matrix{Float64}),
        Base.push!(DIIS{Float32}, Matrix{Float32}, Matrix{Float32}),
        Base.push!(DIIS{Float64}, SubM{Float64}, SubM{Float64}),
        QuantumEngine.SCF.extrapolate!(Matrix{Float64}, DIIS{Float64}),
        QuantumEngine.SCF.extrapolate!(Matrix{Float32}, DIIS{Float32}),
        QuantumEngine.SCF.extrapolate!(SubM{Float64}, DIIS{Float64}),
        QuantumEngine.SCF.reset!(DIIS{Float64}, Int),
        QuantumEngine.SCF.reset!(DIIS{Float32}, Int),
        Base.length(DIIS{Float64}),
        # The Hartree–Fock Fock builders of `SCF`, packed and integral-direct: the builder, `fock!` with
        # one and two densities on matrices and on views, `exact_exchange`, `on_iteration!` and `close`.
        hf_builder(HartreeFock{PackedJK}, RestrictedReference, BasisSet{Float64}, Mol, Matrix{Float64}, Matrix{Float64}, Int, Int),
        hf_builder(HartreeFock{DirectJK}, UnrestrictedReference, BasisSet{Float64}, Mol, Matrix{Float64}, Matrix{Float64}, Int, Int),
        hf_builder(HartreeFock{DirectJK}, RestrictedReference, BasisSet{Float32}, Mol, Matrix{Float32}, Matrix{Float32}, Int, Int),
        QuantumEngine.SCF.fock!(M1, HFD64, M1, M1, Tuple{Vector{Float64}}),
        QuantumEngine.SCF.fock!(M2, HFD64, M2, M2, NTuple{2, Vector{Float64}}),
        QuantumEngine.SCF.fock!(M1, HFP64, M1, M1, Tuple{Vector{Float64}}),
        QuantumEngine.SCF.fock!(M2, HFP64, M2, M2, NTuple{2, Vector{Float64}}),
        QuantumEngine.SCF.fock!(NTuple{2, SubM{Float64}}, HFD64, NTuple{2, SubM{Float64}}, M2, NTuple{2, Vector{Float64}}),
        QuantumEngine.SCF.fock!(Tuple{Matrix{Float32}}, HFD32, Tuple{Matrix{Float32}}, Tuple{Matrix{Float32}}, Tuple{Vector{Float32}}),
        # The Kohn–Sham builders of `SCF` on their concrete types, serial: `fock!` with one and two densities,
        # `exact_exchange`, `on_iteration!` and `close`.
        QuantumEngine.SCF.fock!(M1, KSB_PBE, M1, M1, Tuple{Vector{Float64}}),
        QuantumEngine.SCF.fock!(M2, KSB_PBE, M2, M2, NTuple{2, Vector{Float64}}),
        QuantumEngine.SCF.fock!(M1, KSB_HF, M1, M1, Tuple{Vector{Float64}}),
        QuantumEngine.SCF.exact_exchange(KSB_PBE),
        QuantumEngine.SCF.on_iteration!(KSB_PBE, Matrix{Float64}, Matrix{Float64}, Int),
        Base.close(KSB_PBE),
        Base.close(KSB_HF),
        QuantumEngine.SCF.exact_exchange(HFD64),
        QuantumEngine.SCF.exact_exchange(HFP64),
        QuantumEngine.SCF.on_iteration!(HFD64, Matrix{Float64}, Matrix{Float64}, Int),
        Base.close(HFD64),
        Base.close(HFP64),
        # The density-fitted Fock builders of `SCF`: the builders, `fock!` with one and two densities
        # on matrices and on views, `exact_exchange`, `close`, and a state's iteration and loop.
        hf_builder(HartreeFock{RIJ{BasisSet{Float64}}}, RestrictedReference, BasisSet{Float64}, Mol, Matrix{Float64}, Matrix{Float64}, Int, Int),
        hf_builder(HartreeFock{RIJK{BasisSet{Float64}}}, RestrictedReference, BasisSet{Float64}, Mol, Matrix{Float64}, Matrix{Float64}, Int, Int),
        ri_k_builder(HartreeFock{RIK{BasisSet{Float64}}}, UnrestrictedReference, BasisSet{Float64}, Mol, Matrix{Float64}, Matrix{Float64}, Int, Int, Int),
        QuantumEngine.SCF.fock!(M1, RIJ64, M1, M1, Tuple{Vector{Float64}}),
        QuantumEngine.SCF.fock!(M2, RIJ64, M2, M2, NTuple{2, Vector{Float64}}),
        QuantumEngine.SCF.fock!(M1, RIJK64, M1, M1, Tuple{Vector{Float64}}),
        QuantumEngine.SCF.fock!(M2, RIJK64, M2, M2, NTuple{2, Vector{Float64}}),
        QuantumEngine.SCF.fock!(M1, RIK64, M1, M1, Tuple{Vector{Float64}}),
        QuantumEngine.SCF.fock!(NTuple{2, SubM{Float64}}, RIK64, NTuple{2, SubM{Float64}}, NTuple{2, SubM{Float64}}, NTuple{2, Vector{Float64}}),
        QuantumEngine.SCF.exact_exchange(RIJK64),
        Base.close(RIJ64),
        Base.close(RIJK64),
        Base.close(RIK64),
        new_state(RestrictedReference, Mol, BasisSet{Float64}, HartreeFock{RIJK{BasisSet{Float64}}}, SCFOptions{Float64}),
        new_state(UnrestrictedReference, Mol, BasisSet{Float64}, HartreeFock{RIK{BasisSet{Float64}}}, SCFOptions{Float64}),
        QuantumEngine.SCF.scf_step!(StRIJK64),
        QuantumEngine.SCF.scf_step!(UtRIK64),
        resume(StRIJK64, LogN, Threads.Atomic{Bool}),
        # The restricted run of `SCF`: the state with the default and the given guesses, S, H and
        # logger, one iteration, the mixing, the loop, the whole run and `close`, in Float64 and
        # Float32.
        new_state(RestrictedReference, Mol, BasisSet{Float64}, HartreeFock{DirectJK}, SCFOptions{Float64}),
        new_state(RestrictedReference, Mol, BasisSet{Float64}, HartreeFock{PackedJK}, SCFOptions{Float64}),
        new_state(RestrictedReference, Mol, BasisSet{Float32}, HartreeFock{DirectJK}, SCFOptions{Float32}),
        new_state_given(RestrictedReference, Mol, BasisSet{Float64}, HartreeFock{DirectJK}, SCFOptions{Float64}, CoreGuess, Matrix{Float64}, Matrix{Float64}, LogB),
        new_state_given(RestrictedReference, Mol, BasisSet{Float64}, HartreeFock{DirectJK}, SCFOptions{Float64}, DensityGuess{1, Float64}, SubM{Float64}, Nothing, LogN),
        # The uniform electric field of `SCF`: the builder, `fock!` with one and two densities,
        # `exact_exchange`, `on_iteration!`, `close`, and a state's iteration.
        hf_builder(WFD, RestrictedReference, BasisSet{Float64}, Mol, Matrix{Float64}, Matrix{Float64}, Int, Int),
        QuantumEngine.SCF.fock!(M1, FLD64, M1, M1, Tuple{Vector{Float64}}),
        QuantumEngine.SCF.fock!(M2, FLD64, M2, M2, NTuple{2, Vector{Float64}}),
        QuantumEngine.SCF.exact_exchange(FLD64),
        QuantumEngine.SCF.on_iteration!(FLD64, Matrix{Float64}, Matrix{Float64}, Int),
        Base.close(FLD64),
        new_state(RestrictedReference, Mol, BasisSet{Float64}, WFD, SCFOptions{Float64}),
        new_state(UnrestrictedReference, Mol, BasisSet{Float64}, WFD, SCFOptions{Float64}),
        QuantumEngine.SCF.scf_step!(StFld64),
        QuantumEngine.SCF.scf_step!(UtFld64),
        # The Hubbard +U decorator of `SCF`: the builder, `fock!` with one and two densities,
        # `exact_exchange`, `on_iteration!`, `close`, and a state's iteration. The input stage that
        # wraps it is reached from the `scf_from_input` roots below.
        hf_builder(WHD, RestrictedReference, BasisSet{Float64}, Mol, Matrix{Float64}, Matrix{Float64}, Int, Int),
        QuantumEngine.SCF.fock!(M1, HUB64, M1, M1, Tuple{Vector{Float64}}),
        QuantumEngine.SCF.fock!(M2, HUB64, M2, M2, NTuple{2, Vector{Float64}}),
        QuantumEngine.SCF.exact_exchange(HUB64),
        QuantumEngine.SCF.on_iteration!(HUB64, Matrix{Float64}, Matrix{Float64}, Int),
        Base.close(HUB64),
        # The solvent: the cavity, its charges, and their coupling to a density in Float64 and Float32.
        build_cavity(Mol, CavityOptions),
        build_cavity(Mol, CavityOptions, Type{Float32}),
        new_cpcm(Cavity{Float64}, Float64, Int),
        new_cpcm(Cavity{Float32}, Float64, Int),
        solvation_fock!(Matrix{Float64}, CPCM{Float64}, BasisSet{Float64}, Matrix{Float64}, Mol, PWS{Float64}),
        solvation_fock!(Matrix{Float32}, CPCM{Float32}, BasisSet{Float32}, Matrix{Float32}, Mol, PWS{Float32}),
        solvation_response!(Matrix{Float64}, CPCM{Float64}, BasisSet{Float64}, Matrix{Float64}, PWS{Float64}),
        solvation_gradient!(Matrix{Float64}, CPCM{Float64}, BasisSet{Float64}, Matrix{Float64}, Mol, PWS{Float64}),
        areas_kw(Mol, Vector{Float64}, Int, Symbol),
        surface_area_gradient!(Matrix{Float64}, Vector{Float64}, Mol, Vector{Float64}, AreaWorkspace{Float64}),
        new_state(RestrictedReference, Mol, BasisSet{Float64}, WHD, SCFOptions{Float64}),
        new_state(UnrestrictedReference, Mol, BasisSet{Float64}, WHD, SCFOptions{Float64}),
        QuantumEngine.SCF.scf_step!(StHub64),
        QuantumEngine.SCF.scf_step!(UtHub64),
        QuantumEngine.SCF.scf_step!(StD64),
        QuantumEngine.SCF.scf_step!(StP64),
        QuantumEngine.SCF.scf_step!(StD32),
        QuantumEngine.SCF.mix!(Matrix{Float64}, Matrix{Float64}, Matrix{Float64}, Int, Bool, Bool),
        QuantumEngine.SCF.mix!(Matrix{Float32}, Matrix{Float32}, Matrix{Float32}, Int, Bool, Bool),
        QuantumEngine.SCF.mix!(Matrix{Float64}, Matrix{Float64}, Matrix{Float64}, Int, Bool, Bool, Float64),
        QuantumEngine.SCF.level_shift!(Matrix{Float64}, Matrix{Float64}, Matrix{Float64}, Float64, EigenWorkspace{Float64}),
        QuantumEngine.SCF.level_shift!(Matrix{Float32}, Matrix{Float32}, Matrix{Float32}, Float32, EigenWorkspace{Float32}),
        QuantumEngine.SCF.level_shift!(SubM{Float64}, SubM{Float64}, SubM{Float64}, Float64, EigenWorkspace{Float64}),
        QuantumEngine.SCF.stabilize!(QuantumEngine.SCF.Stabilizer{Float64}, Tuple{DIIS{Float64}}, Float64, Float64, Int, SCFOptions{Float64}),
        QuantumEngine.SCF.stabilize!(QuantumEngine.SCF.Stabilizer{Float64}, NTuple{2, DIIS{Float64}}, Float64, Float64, Int, SCFOptions{Float64}),
        QuantumEngine.SCF.stabilize!(QuantumEngine.SCF.Stabilizer{Float32}, Tuple{DIIS{Float32}}, Float32, Float32, Int, SCFOptions{Float32}),
        resume(StD64, LogB, Threads.Atomic{Bool}),
        resume(StD32, LogN, Threads.Atomic{Bool}),
        whole(RestrictedReference, Mol, BasisSet{Float64}, HartreeFock{PackedJK}, SCFOptions{Float64}, LogN, Threads.Atomic{Bool}),
        Base.close(StD64),
        # The unrestricted run of `SCF`: the state, one iteration, the loop and the whole run, in Float64
        # and Float32, and the spin contamination of a result.
        new_state(UnrestrictedReference, Mol, BasisSet{Float64}, HartreeFock{DirectJK}, SCFOptions{Float64}),
        new_state(UnrestrictedReference, Mol, BasisSet{Float64}, HartreeFock{PackedJK}, SCFOptions{Float64}),
        new_state(UnrestrictedReference, Mol, BasisSet{Float32}, HartreeFock{DirectJK}, SCFOptions{Float32}),
        QuantumEngine.SCF.scf_step!(UtD64),
        QuantumEngine.SCF.scf_step!(UtP64),
        QuantumEngine.SCF.scf_step!(UtD32),
        resume(UtD64, LogB, Threads.Atomic{Bool}),
        resume(UtD32, LogN, Threads.Atomic{Bool}),
        whole(UnrestrictedReference, Mol, BasisSet{Float64}, HartreeFock{PackedJK}, SCFOptions{Float64}, LogN, Threads.Atomic{Bool}),
        Base.close(UtD64),
        QuantumEngine.SCF.spin_contamination(U64, Matrix{Float64}),
        QuantumEngine.SCF.spin_contamination(U64, SubM{Float64}),
        QuantumEngine.SCF.spin_contamination(U32, Matrix{Float32}),
        # The populations and the dipole moment of a restricted and an unrestricted result.
        QuantumEngine.SCF.population(QuantumEngine.SCF.Mulliken, R64, Matrix{Float64}, BasisSet{Float64}, Mol),
        QuantumEngine.SCF.population(QuantumEngine.SCF.Mulliken, U64, SubM{Float64}, BasisSet{Float64}, Mol),
        QuantumEngine.SCF.population(QuantumEngine.SCF.Lowdin, R64, Matrix{Float64}, BasisSet{Float64}, Mol),
        QuantumEngine.SCF.population(QuantumEngine.SCF.Lowdin, R32, Matrix{Float32}, BasisSet{Float32}, Mol),
        QuantumEngine.SCF.population(QuantumEngine.SCF.OracleDDAPC, R64, BasisSet{Float64}, Mol),
        QuantumEngine.SCF.population(QuantumEngine.SCF.OracleDDAPC, U32, BasisSet{Float32}, Mol),
        QuantumEngine.SCF.population(QuantumEngine.SCF.Bloechl{Float64}, R64, BasisSet{Float64}, Mol),
        QuantumEngine.SCF.population(QuantumEngine.SCF.Bloechl{Float32}, U32, BasisSet{Float32}, Mol),
        # The charges fitted to the potential, without options and with every one.
        QuantumEngine.SCF.esp_points(QuantumEngine.SCF.CHELPG, Mol),
        QuantumEngine.SCF.esp_points(QuantumEngine.SCF.MerzKollman, Mol),
        QuantumEngine.SCF.esp_charges(QuantumEngine.SCF.CHELPG, R64, BasisSet{Float64}, Mol),
        QuantumEngine.SCF.esp_charges(QuantumEngine.SCF.MerzKollman, U32, BasisSet{Float32}, Mol),
        resp_stage(Matrix{Float64}, U64, BasisSet{Float64}, Mol, Vector{Vector{Int}}, Vector{Pair{Int, Float64}}),
        QuantumEngine.SCF.dipole_moment(R64, NTuple{3, Matrix{Float64}}, Mol),
        QuantumEngine.SCF.dipole_moment(U32, NTuple{3, Matrix{Float32}}, Mol),
        dipole_origin(R64, NTuple{3, Matrix{Float64}}, Mol, SVector{3, Float64}),
        # The checkpoint: the basis record, the writer and the reader for each reference and element
        # type, and the compatibility check.
        new_brecord(BasisSet{Float64}),
        new_brecord_fields(String, Int, Vector{Int}, Vector{Int}, Vector{Int}),
        QuantumEngine.SCF.write_checkpoint(String, R64, Mol, BasisSet{Float64}),
        QuantumEngine.SCF.write_checkpoint(String, U32, Mol, BasisSet{Float32}),
        QuantumEngine.SCF.read_checkpoint(String, RestrictedReference, Type{Float64}),
        QuantumEngine.SCF.read_checkpoint(String, UnrestrictedReference, Type{Float32}),
        QuantumEngine.SCF.compatible(Tuple{DensityGuess{1, Float64}, Mol, QuantumEngine.SCF.BasisRecord}, Mol, BasisSet{Float64}, RestrictedReference),
        QuantumEngine.SCF.compatible(Tuple{DensityGuess{2, Float32}, Mol, QuantumEngine.SCF.BasisRecord}, Mol, BasisSet{Float32}, UnrestrictedReference),
        # The conversion of an input file into a run, in Float64 and Float32. Its keyword call is not
        # validated: TrimCheck rejects the keyword call of any function that calls a function argument.
        QuantumEngine.SCF.scf_from_input(DropT, InputFile, Mol, BasisSet{Float64}, LogN),
        QuantumEngine.SCF.scf_from_input(DropT, InputFile, Mol, BasisSet{Float32}, LogN),
        # The functional registry: each available method by `Val`, one by `Symbol` in each element
        # type, the list of methods and the fractions.
        resolve_functional(Val{:lda}, Type{Float64}),
        resolve_functional(Val{:pbe}, Type{Float64}),
        resolve_functional(Val{:blyp}, Type{Float64}),
        resolve_functional(Val{:b3lyp}, Type{Float64}),
        resolve_functional(Val{:pbe0}, Type{Float64}),
        resolve_functional(Val{:rpa}, Type{Float64}),
        resolve_functional(Val{:rhf}, Type{Float64}),
        resolve_functional(Val{:b2plyp}, Type{Float64}),
        resolve_functional(Val{:dsd_pbep86}, Type{Float64}),
        resolve_functional(Val{:mpw2plyp}, Type{Float64}),
        resolve_functional(Val{:tpss}, Type{Float64}),
        resolve_functional(Val{:pbe0}, Type{Float32}),
        resolve_functional(typeof(spec_name), Symbol, Type{Float64}),
        resolve_functional(typeof(spec_name), Symbol, Type{Float32}),
        available_functionals(),
        exx(PBE0_64),
        exx(RHF_64),
        pt2(B2PLYP_32),
        pt2(RHF_64),
        # The radial and angular quadrature in Float64 and Float32.
        mura_knowles_radial!(Vector{Float64}, Vector{Float64}, Int, Float64),
        mura_knowles_radial!(Vector{Float32}, Vector{Float32}, Int, Float32),
        mura_knowles_radial(Int, Float64),
        mura_knowles_radial(Int, Float32),
        grid_level_spec(Int),
        lebedev_rule(Int, Type{Float64}),
        lebedev_rule(Int, Type{Float32}),
        lebedev_orders(),
        orbit_points!(Matrix{Float64}, Int, Float64, Float64),
        orbit_points!(Matrix{Float32}, Int, Float32, Float32),
        orbit_points(Int, Float64, Float64),
        orbit_points(Int, Float32, Float32),
        # The Becke partition and the molecular grid.
        becke_weights!(Matrix{Float64}, Mol, Matrix{Float64}, BeckeWorkspace{Float64}),
        becke_weights!(Matrix{Float32}, Mol, Matrix{Float32}, BeckeWorkspace{Float32}),
        becke_weight_gradient!(Array{Float64, 4}, Mol, Matrix{Float64}, BeckeWorkspace{Float64}),
        becke_weight_gradient!(Array{Float32, 4}, Mol, Matrix{Float32}, BeckeWorkspace{Float32}),
        becke_weight_gradient_contract!(Matrix{Float64}, Mol, Matrix{Float64}, Vector{Int}, Vector{Float64}, BeckeWorkspace{Float64}),
        becke_weight_gradient_contract!(Matrix{Float32}, Mol, Matrix{Float32}, Vector{Int}, Vector{Float32}, BeckeWorkspace{Float32}),
        shell_extents(BasisSet{Float64}),
        shell_extents(BasisSet{Float32}),
        build_grid(Mol, BasisSet{Float64}, AtomicGridSpec, Type{Float64}),
        build_grid(Mol, BasisSet{Float64}, AtomicGridSpec, Type{Float32}),
        # The AO values and gradients on a batch.
        evaluate_aos!(AOBatch{Float64}, BasisSet{Float64}, Matrix{Float64}, UnitRange{Int}, Vector{Int}),
        evaluate_aos!(AOBatch{Float32}, BasisSet{Float32}, Matrix{Float32}, UnitRange{Int}, Vector{Int}),
        # The densities and the XC energy and potential.
        density!(AOBatch{Float64}, Matrix{Float64}),
        density!(AOBatch{Float32}, Matrix{Float32}),
        density!(AOBatch{Float64}, Matrix{Float64}, Matrix{Float64}),
        density!(AOBatch{Float32}, Matrix{Float32}, Matrix{Float32}),
        kinetic_energy_density!(AOBatch{Float64}, Matrix{Float64}),
        kinetic_energy_density!(AOBatch{Float64}, Matrix{Float64}, Matrix{Float64}),
        kinetic_energy_density!(AOBatch{Float32}, Matrix{Float32}, Matrix{Float32}),
        xc_energy_potential!(Matrix{Float64}, XCWS_PBE, Matrix{Float64}),
        xc_energy_potential!(Matrix{Float64}, Matrix{Float64}, XCWS_PBE, Matrix{Float64}, Matrix{Float64}),
        xc_gradient!(Matrix{Float64}, XGW_PBE, Matrix{Float64}),
        xc_gradient!(Matrix{Float64}, XGW_PBE, Matrix{Float64}, Matrix{Float64}),
        xc_energy_potential!(Matrix{Float64}, XCWS_TPSS, Matrix{Float64}),
        xc_energy_potential!(Matrix{Float64}, Matrix{Float64}, XCWS_TPSS, Matrix{Float64}, Matrix{Float64}),
        # The RI-MP2 of `Correlation`: the frozen core, the MO integrals in Float64 and Float32, the
        # workspace and the contraction of each reference, and `mp2` of each reference.
        frozen_core(Mol),
        mo_kw(Ctx64, Matrix{Float64}, Int, Int, FrozenCore),
        mo_kw(Ctx32, Matrix{Float32}, Int, Int, FrozenCore),
        new_mp2ws(Type{Float64}, MOI64, Int),
        new_mp2ws(Type{Float32}, NTuple{2, MOI32}, Int),
        QuantumEngine.Correlation.mp2_energy!(MPW64, MOI64, Vector{Float64}, FrozenCore),
        QuantumEngine.Correlation.mp2_energy!(MPW32, NTuple{2, MOI32}, NTuple{2, Vector{Float32}}, FrozenCore),
        mp2_kw(R64, MOI64, FrozenCore, Int),
        mp2_kw(U64, NTuple{2, MOI64}, FrozenCore, Int),
        mp2_kw(R32, MOI32, FrozenCore, Int),
        dh_kw(R64, B2PLYP_64, MOI64, FrozenCore, Int),
        dh_kw(U64, B2PLYP_64, NTuple{2, MOI64}, FrozenCore, Int),
        dh_kw(R32, B2PLYP_32, MOI32, FrozenCore, Int),
        QuantumEngine.SCF.correlation_energy(R64, NTuple{2, Float64}, Mol, BasisSet{Float64}, BasisSet{Float64}, Int),
        QuantumEngine.SCF.correlation_energy(U64, NTuple{2, Float64}, Mol, BasisSet{Float64}, BasisSet{Float64}, Int),
        QuantumEngine.SCF.correlation_energy(R32, NTuple{2, Float64}, Mol, BasisSet{Float32}, BasisSet{Float32}, Int),
        # The post-Hartree–Fock energies are reached from the `scf_from_input` roots above; the MP2 gradient and the exact MO factors.
        mp2_eval(MEV64, Mol),
        moi_kw(R64, BasisSet{Float64}, BasisSet{Float64}, Symbol, FrozenCore, Int),
        moi_kw(U64, BasisSet{Float64}, BasisSet{Float64}, Symbol, FrozenCore, Int),
        mp2_eval(MEVRI64, Mol),
        mp2_eval(MEVDH64, Mol),
        exact_kw(QuantumEngine.Integrals.PackedERI{Float64}, Matrix{Float64}, Int, Int, FrozenCore, Int),
        # The gradient result, the nuclear-repulsion gradient and the energy-weighted density.
        new_gresult(Type{Float64}, Int),
        new_gresult(Type{Float32}, Int),
        nuclear_repulsion_gradient!(Matrix{Float64}, Mol),
        nuclear_repulsion_gradient!(Matrix{Float32}, Mol32),
        energy_weighted_density!(Matrix{Float64}, Matrix{Float64}, Matrix{Float64}, Vector{Float64}, Vector{Float64}, Int),
        energy_weighted_density!(Matrix{Float32}, Matrix{Float32}, Matrix{Float32}, Vector{Float32}, Vector{Float32}, Int),
        new_oegw(BasisSet{Float64}),
        new_oegw(BasisSet{Float32}),
        one_electron_gradient!(Matrix{Float64}, OEG64, Matrix{Float64}, Mol),
        one_electron_gradient!(Matrix{Float32}, OEG32, Matrix{Float32}, Mol32),
        pulay_gradient!(Matrix{Float64}, OEG64, Matrix{Float64}),
        pulay_gradient!(Matrix{Float32}, OEG32, Matrix{Float32}),
        # The two-electron gradient on every J/K path.
        two_electron_gradient!(Matrix{Float64}, TEW_D64, R64, Float64),
        two_electron_gradient!(Matrix{Float64}, TEW_P64, U64, Float64),
        two_electron_gradient!(Matrix{Float32}, TEW_D32, R32, Float64),
        two_electron_gradient!(Matrix{Float64}, TEW_RIJ64, R64, Float64),
        two_electron_gradient!(Matrix{Float64}, TEW_RIJK64, U64, Float64),
        two_electron_gradient!(Matrix{Float64}, TEW_RIK64, R64, Float64),
        # The Hartree-Fock gradient.
        new_gws(Mol, BasisSet{Float64}, HFD64),
        new_gws(Mol32, BasisSet{Float32}, HFD32),
        gradient!(GR64, HFGW_D64, R64),
        gradient!(GR64, HFGW_P64, U64),
        gradient!(GR32, HFGW_D32, R32),
        # The Kohn-Sham gradient.
        new_gws(Mol, BasisSet{Float64}, KSB_PBE),
        gradient!(GR64, KSGW_PBE64, R64),
        gradient!(GR64, KSGW_PBE64, U64),
        # The options, state, convergence test, log line and trajectory frame of `Geometry`.
        new_opts(Type{Float64}),
        new_opts(Type{Float32}),
        new_state(Matrix{Float64}, Float64, Matrix{Float64}),
        converged(OptimizationOptions{Float64}, OptimizationState{Float64}),
        converged(OptimizationOptions{Float32}, OptimizationState{Float32}),
        write_opt_line(IOBuffer, Int, Float64, Float64),
        write_trajectory_frame(IOBuffer, Mol, Matrix{Float64}, Float64),
        # The redundant internal coordinates.
        internals_kw(Mol, Bool),
        bmatrix(RI64, Mol),
        bmatrix!(RI64, Matrix{Float64}),
        ginverse!(RI64),
        primitive_values!(Vector{Float64}, RI64, Matrix{Float64}),
        back_transform_kw(Matrix{Float64}, RI64, Vector{Float64}, Int, Float64),
        # The nudged elastic band.
        interpolate_images(Mol, Mol, Int),
        neb_options_kw(Int, Float64, Float64, Float64),
        neb_kw(NEBWell, Mol, Mol, Int, Float64, Bool, NEBOptions{Float64}),
        neb_kw(Vector{NEBWell}, Mol, Mol, Int, Float64, Bool, NEBOptions{Float64}),
        neb_force!(Matrix{Float64}, Int, Vector{Matrix{Float64}}, Vector{Float64}, Vector{Matrix{Float64}}, Float64, Bool),
        # The simplified Lindh model Hessian.
        model_hessian(Mol, Val{:lindh_simplified}),
        model_hessian!(Matrix{Float64}, MHW64, Mol, Val{:lindh_simplified}),
        model_hessian(Mol, Val{:lindh}),
        model_hessian!(Matrix{Float64}, LHW64, Mol, Val{:lindh}),
        # The redundant-internal optimizer and its driver.
        new_ric(),
        optimize_run(TrimQuad, Mol),
        optimize_log(TrimQuad, Mol, IOBuffer, IOBuffer),
        # The constraints and the constrained step.
        new_constraint(QuantumEngine.Input.Constraint, Mol),
        constraint_rows!(Matrix{Float64}, Vector{Float64}, CS64, Matrix{Float64}),
        constrained_step!(Vector{Float64}, ConstrainedStepWorkspace{Float64}, Matrix{Float64}, Vector{Float64}, Matrix{Float64}, Vector{Float64}),
        constrained_step(Matrix{Float64}, Vector{Float64}, Matrix{Float64}, Vector{Float64}),
        range_space_step!(Vector{Float64}, RangeSpaceWorkspace{Float64}, Matrix{Float64}, Vector{Float64}, CS64, Matrix{Float64}, Vector{Float64}),
        restore_kw(Matrix{Float64}, CS64, ConstraintWorkspace{Float64}, Int, Float64),
        optimize_constrained(TrimQuad, Mol, CS64),
        # The Cartesian optimizers.
        optimize_bfgs(TrimQuad, Mol),
        optimize_lbfgs(TrimQuad, Mol),
        optimize_bfgs_constrained(TrimQuad, Mol, CS64),
    )
end

# The frequency run of an input file, validated on its own: its SCF, Hessian and optimization roots are
# not among the entry points of the block above.
@testitem "TrimCheck: freq_from_input" tags = [:checks] begin
    using TrimCheck
    @validate(
        init = begin
            using QuantumEngine
            include(joinpath(pkgdir(QuantumEngine), "test", "trim_patches.jl"))
            freq_kw(path, output, nworkers) = QuantumEngine.Vibrations.freq_from_input(path; output, nworkers)
        end,
        freq_kw(String, String, Int),
    )
end

# The gradient and the optimization of an input file, whose evaluators are those of every method, MP2 and the double hybrids among them.
@testitem "TrimCheck: gradient and optimization inputs" tags = [:checks] begin
    using TrimCheck
    @validate(
        init = begin
            using QuantumEngine
            include(joinpath(pkgdir(QuantumEngine), "test", "trim_patches.jl"))
            gradient_kw(path, output, nworkers) = QuantumEngine.Gradients.gradient_from_input(path; output, nworkers)
            optimize_kw(path, output, nworkers) = QuantumEngine.Geometry.optimize_from_input(path; output, nworkers)
        end,
        gradient_kw(String, String, Int),
        optimize_kw(String, String, Int),
    )
end

# The analysis of an input file: its SCF, grid evaluations, reports and cube file.
@testitem "TrimCheck: analysis_from_input" tags = [:checks] begin
    using TrimCheck
    @validate(
        init = begin
            using QuantumEngine
            include(joinpath(pkgdir(QuantumEngine), "test", "trim_patches.jl"))
            analysis_kw(path, output, nworkers) = QuantumEngine.Analysis.analysis_from_input(path; output, nworkers)
            report_kw(a, format) = QuantumEngine.Analysis.report(a; format)
            const Whole = QuantumEngine.Analysis.DensityAnalysis{Float64, Float64, Molecule{Float64, Vector{Atom{Float64}}}}
        end,
        analysis_kw(String, String, Int),
        report_kw(Whole, Symbol),
    )
end

# The excited states and all spectra of an input file, validated on their own.
@testitem "TrimCheck: tddft_from_input and spectroscopy_from_input" tags = [:checks] begin
    using TrimCheck
    @validate(
        init = begin
            using QuantumEngine
            include(joinpath(pkgdir(QuantumEngine), "test", "trim_patches.jl"))
            tddft_kw(path, output, nworkers) = QuantumEngine.Response.tddft_from_input(path; output, nworkers)
            spectroscopy_kw(path, output, nworkers) = QuantumEngine.Response.spectroscopy_from_input(path; output, nworkers)
        end,
        tddft_kw(String, String, Int), spectroscopy_kw(String, String, Int),
    )
end
