# The QuantumEngine side of the geometry kernels of the oracle speed gate (`oracle_gate.jl`): for
# each kernel the state its timed call works on, built untimed, and the timed call. Each call does
# the work of the oracle harness's kernel of the same name (`oracle_harness/src/main.rs`), except
# `constraint_step`, which takes the constrained quasi-Newton step where the oracle projects the gradient:
#
#   lindh              the simplified Lindh model Hessian and its inverse
#   ric_build          the redundant internal coordinates with B and B⁺ (the oracle's primitives: no torsions)
#   ric_backtransform one back-transformation of the internal step B dx, dx_k = 0.01 sin(k + 1) bohr
#   neb_total          the nudged elastic band of H3 (5 images, climbing image, 30 steps of 0.1), the images evaluated in
#                      order by one evaluator (`neb_total_serial`) or as tasks by one evaluator each (`neb_total_images`)
#   ts_total           the transition-state search on H3 from the exact Hessian (`ts_total_exact`) or the Lindh model
#                      (`ts_total_model`)
#   irc_total          the reaction path from the H3 saddle in both directions, step 0.1, from the exact Hessian by the
#                      quadratic (`irc_total_exact`) or the Euler rule (`irc_total_euler`, and `irc_total_points` with the
#                      oracle's three points per branch), or from the Lindh model by the Euler rule (`irc_total_model`), a new
#                      evaluator per branch
#   constraint_step    the constraint rows, the constrained quasi-Newton step from the inverse Lindh
#                      Hessian (range-space solve) and the restore onto the constraints (10 iterations, 1e-6) of the geometry displaced by
#                      0.02 sin(k + 1) bohr, with the gradient 0.01 cos(k + 1)
#
# `k` is the 0-based position in the column-major `vec` of the 3 × natom geometry. The module carries
# the strictness policy of `QuantumEngine.Geometry`; `geometry_arm_signatures` lists the concrete
# signatures that `StrictModeTest.test_signatures` proves.

module GeometryArm

    using LinearAlgebra: mul!
    using StrictMode: @strict_policy
    using QuantumEngine.Input: Input, FreezeBond, FreezeAngle
    using QuantumEngine.System: Molecule
    using QuantumEngine.SCF: HartreeFock, PackedJK, SCFOptions
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.Geometry: Geometry, Constraint, ConstraintWorkspace, ModelHessianWorkspace, RangeSpaceWorkspace,
        RedundantInternals, OptimizationOptions, back_transform!, constraint_rows!, internals, irc, model_hessian!, neb, range_space_step!,
        restore_constraints!, saddle_point
    using QuantumEngine.Vibrations: hessian

    export LindhState, BackTransformState, ConstraintState, lindh_inverse!, ric_build, backtransform!, constraint_step!, neb_serial, neb_images, ts_search, irc_path

    const RIC_DX = 0.01
    const DISPLACEMENT = 0.02
    const GRADIENT = 0.01
    const RESTORE_ITERATIONS = 10
    const RESTORE_TOLERANCE = 1.0e-6

    # --- lindh ----------------------------------------------------------------------------------------

    struct LindhState
        H::Matrix{Float64}
        Hinv::Matrix{Float64}
        ws::ModelHessianWorkspace{Float64}
    end

    function LindhState(mol::Molecule)
        n = length(mol.atoms)
        return LindhState(zeros(3n, 3n), zeros(3n, 3n), ModelHessianWorkspace{Float64}(n))
    end

    """
            lindh_inverse!(s::LindhState, mol) -> Hinv

    The Lindh model Hessian of `mol` into `s.H` and its inverse into `s.Hinv`.
        """
    function lindh_inverse!(s::LindhState, mol::Molecule)
        model_hessian!(s.H, s.ws, mol, Val(:lindh_simplified))
        return Geometry._spd_inverse!(s.Hinv, s.H, "the Lindh model Hessian")
    end

    # --- ric_build ------------------------------------------------------------------------------------

    "The redundant internals of `mol` with the oracle's primitives (no torsions): values, B and B⁺."
    ric_build(mol::Molecule) = internals(mol; torsions = false)

    # --- ric_backtransform ----------------------------------------------------------------------------

    struct BackTransformState
        ri::RedundantInternals{Float64}
        X0::Matrix{Float64}
        X::Matrix{Float64}
        dq::Vector{Float64}
    end

    function BackTransformState(mol::Molecule)
        ri = ric_build(mol)
        X0 = Geometry._coordinates(mol)
        dx = [RIC_DX * sin(k + 1) for k in 0:(length(X0) - 1)]
        return BackTransformState(ri, X0, copy(X0), ri.B * dx)
    end

    """
            backtransform!(s::BackTransformState) -> Bool

    Restore `s.X` to the starting geometry and back-transform the step `s.dq` onto it.
        """
    function backtransform!(s::BackTransformState)
        copyto!(s.X, s.X0)
        return back_transform!(s.X, s.ri, s.dq)
    end

    # --- constraint_step --------------------------------------------------------------------------------

    # The constraints of a `;`-separated list of 0-based atom groups (two atoms: a bond, three with the
    # vertex in the middle: an angle), each held at its value on `mol`.
    function constraints(mol::Molecule, spec::AbstractString)
        cs = Constraint{Float64}[]
        for group in split(spec, ';')
            ix = [parse(Int, strip(s)) + 1 for s in split(group, ',')]
            length(ix) in (2, 3) || throw(ArgumentError("bench: constraint group $group is neither a bond nor an angle"))
            kind = length(ix) == 2 ? FreezeBond : FreezeAngle
            push!(cs, Constraint(Input.Constraint(kind, (ix[1], ix[2], length(ix) == 3 ? ix[3] : 0, 0), nothing), mol))
        end
        return cs
    end

    struct ConstraintState
        cs::Vector{Constraint{Float64}}
        Hinv::Matrix{Float64}
        g::Vector{Float64}
        Xd::Matrix{Float64}
        X::Matrix{Float64}
        Bc::Matrix{Float64}
        r::Vector{Float64}
        dx::Vector{Float64}
        qws::RangeSpaceWorkspace{Float64}
        cws::ConstraintWorkspace{Float64}
    end

    function ConstraintState(mol::Molecule, spec::AbstractString)
        cs = constraints(mol, spec)
        X = Geometry._coordinates(mol)
        n = length(mol.atoms)
        m = Geometry._row_count(cs)
        # The inverse Lindh Hessian, as `CartesianBFGS` holds it at its first step.
        Hinv = model_hessian!(zeros(3n, 3n), ModelHessianWorkspace{Float64}(n), mol, Val(:lindh_simplified))
        Geometry._spd_inverse!(Hinv, Hinv, "the Lindh model Hessian")
        for k in 0:(3n - 1)
            X[k % 3 + 1, k ÷ 3 + 1] += DISPLACEMENT * sin(k + 1)
        end
        g = [GRADIENT * cos(k + 1) for k in 0:(3n - 1)]
        return ConstraintState(
            cs, Hinv, g, X, copy(X), zeros(m, 3n), zeros(m), zeros(3n), RangeSpaceWorkspace{Float64}(3n, m), ConstraintWorkspace{Float64}(n, m)
        )
    end

    "Restore `s.X` to the displaced geometry (untimed setup of each call)."
    function reset!(s::ConstraintState)
        copyto!(s.X, s.Xd)
        return s
    end

    """
            constraint_step!(s::ConstraintState) -> Bool

    The constraint rows at `s.X`, the constrained step of the inverse Hessian `s.Hinv` and `s.g` onto
    them, and the restore of `s.X` onto the constraints; whether the restore converged.
        """
    function constraint_step!(s::ConstraintState)
        constraint_rows!(s.Bc, s.r, s.cs, s.X)
        range_space_step!(s.dx, s.qws, s.Hinv, s.g, s.cs, s.Bc, s.r)
        return restore_constraints!(s.X, s.cs, s.cws; maxiter = RESTORE_ITERATIONS, tol = RESTORE_TOLERANCE)
    end

    """
            constraint_check(s::ConstraintState) -> Float64

    The oracle's check of the kernel: Σ g² + Σ x², `g` the gradient `s.g` projected off the constraint
    rows at the displaced geometry and `x` the geometry after the restore (`s.X`, once `constraint_step!`
    has run).
        """
    function constraint_check(s::ConstraintState)
        X = copy(s.Xd)
        G = copy(reshape(s.g, 3, :))
        Geometry._project_gradient!(G, s.cs, ConstraintWorkspace{Float64}(size(X, 2), size(s.Bc, 1)), X)
        return sum(abs2, G) + sum(abs2, s.X)
    end

    # --- neb_total ---------------------------------------------------------------------------------------

    # The oracle's `neb_total`: the band of `NEB_IMAGES` images from `R` to `P`, spring constant `NEB_K`,
    # climbing image, the oracle's 30 steps of 0.1. The SCF of H3 at the input's 1e-6 needs the Newton-CG
    # switch: the Roothaan-DIIS iteration of two images of the initial band does not reach the commutator
    # threshold in 50 iterations.
    const NEB_IMAGES = 5
    const NEB_K = 0.1
    const NEB_NEWTON_BELOW = 1.0e-2

    neb_options(conv::Float64, workers::Int) = SCFOptions(; energy_tol = conv, nworkers = workers, newton_below = NEB_NEWTON_BELOW)

    "One evaluator over the whole band, called on the images in order, with `workers` integral workers."
    function neb_serial(R::Molecule, P::Molecule, basis::String, conv::Float64, workers::Int)
        ev = Evaluator(HartreeFock(PackedJK()), basis; scf_options = neb_options(conv, workers))
        return neb(ev, R, P; nimages = NEB_IMAGES, k = NEB_K, climbing = true)
    end

    "One evaluator per interior image, the images evaluated as tasks, each evaluator on one integral worker."
    function neb_images(R::Molecule, P::Molecule, basis::String, conv::Float64)
        evs = [Evaluator(HartreeFock(PackedJK()), basis; scf_options = neb_options(conv, 1)) for _ in 1:(NEB_IMAGES - 2)]
        return neb(evs, R, P; nimages = NEB_IMAGES, k = NEB_K, climbing = true)
    end

    # --- ts_total, irc_total -----------------------------------------------------------------------------

    # A call's evaluator calls and the time (ns) of its Hessian, beside the run's result.
    mutable struct RunCount
        evaluations::Int
        hessian_ns::Int
    end

    # `ev` with its calls counted in `c`.
    counted(ev, c::RunCount) = m -> (c.evaluations += 1; ev(m))

    # The exact Hessian on `ev`, its time added to `c`.
    function timed_hessian(ev, c::RunCount)
        return function (m)
            t = time_ns()
            H = hessian(ev, m; dipole = false).hessian
            c.hessian_ns += Int(time_ns() - t)
            return H
        end
    end

    # The SCF settings of `ts_from_input` and `irc_from_input` for an open-shell input.
    ts_evaluator(basis::String, conv::Float64, workers::Int) =
        Evaluator(HartreeFock(PackedJK()), basis; scf_options = neb_options(conv, workers), nworkers = workers)

    "The transition-state search from `mol`: `(result, count)`. `kind = :model` stops by the oracle's rule (`require_all = false`)."
    function ts_search(mol::Molecule, basis::String, conv::Float64, workers::Int, kind::Symbol)
        c = RunCount(0, 0)
        ev = ts_evaluator(basis, conv, workers)
        options = OptimizationOptions{Float64}(; max_steps = 50, require_all = kind === :exact)
        return saddle_point(counted(ev, c), timed_hessian(ev, c), mol; hessian = kind, options), c
    end

    "The reaction path from `mol` in both directions by `rule`, at `irc`'s defaults, the oracle's, but `max_points`: `(result, count)`."
    function irc_path(mol::Molecule, basis::String, conv::Float64, workers::Int, kind::Symbol, max_points::Int, rule::Symbol)
        c = RunCount(0, 0)
        make() = counted(ts_evaluator(basis, conv, workers), c)
        return irc(make(), timed_hessian(ts_evaluator(basis, conv, workers), c), mol; rule, hessian = kind, max_points, branch_evaluator = make), c
    end

    @strict_policy (:typestable, :noboxing)
    @strict_policy :noalloc only = r"!$"

end

using .GeometryArm

"""
    geometry_arm_signatures() -> (checked, outputs)

The concrete signatures of `GeometryArm` for `StrictModeTest.test_signatures`: `checked` (the `!`
methods: typestable, no boxing, no allocation) and `outputs` (typestable, no boxing), on a `Molecule{Float64}`
and a constraint list given as a `String`.
"""
function geometry_arm_signatures()
    M = Molecule{Float64, Vector{QuantumEngine.System.Atom{Float64}}}
    checked = Any[
        (lindh_inverse!, (LindhState, M)), (backtransform!, (BackTransformState,)), (constraint_step!, (ConstraintState,)),
        (GeometryArm.reset!, (ConstraintState,)),
    ]
    outputs = Any[
        (LindhState, (M,)), (ric_build, (M,)), (BackTransformState, (M,)), (ConstraintState, (M, String)),
        (GeometryArm.constraints, (M, String)), (GeometryArm.constraint_check, (ConstraintState,)),
        (neb_serial, (M, M, String, Float64, Int)), (neb_images, (M, M, String, Float64)),
        (ts_search, (M, String, Float64, Int, Symbol)), (irc_path, (M, String, Float64, Int, Symbol, Int, Symbol)),
    ]
    return checked, outputs
end
