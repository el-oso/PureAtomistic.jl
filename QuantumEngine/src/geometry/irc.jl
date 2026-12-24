"""
    IRCWorkspace{T}(natom)

The buffer of [`irc_step!`](@ref) for `natom` atoms: the mass-weighted gradient (`3natom` entries).
Throws an `ArgumentError` for `natom < 0`.
"""
struct IRCWorkspace{T <: AbstractFloat}
    q::Vector{T}
    function IRCWorkspace{T}(natom) where {T}
        natom >= 0 ||
            throw(ArgumentError(@msg("geometry: the IRC workspace needs at least 0 atoms, got $(natom)")))
        return new{T}(zeros(T, 3natom))
    end
end

# The mass-weighted gradient `q = M^(-1/2) vec(G)` into `ws.q` and its norm, `sqrtm` holding `√m` of each
# atom.
function _mw_gradient!(ws::IRCWorkspace{T}, G::AbstractMatrix{T}, sqrtm::AbstractVector{T}) where {T}
    n = length(sqrtm)
    Base.require_one_based_indexing(G, sqrtm)
    (size(G) == (3, n) && length(ws.q) == 3n) ||
        throw(DimensionMismatch(@msg("geometry: the IRC step is for $(n) atoms, got a gradient of $(size(G, 1)) × $(size(G, 2)) and a workspace of $(length(ws.q)) entries")))
    nq = zero(T)
    for a in 1:n, k in 1:3
        x = G[k, a] / sqrtm[a]
        ws.q[3 * (a - 1) + k] = x
        nq = hypot(nq, x)
    end
    return nq
end

"""
    irc_step!(X, ws::IRCWorkspace, G, sqrtm, s) -> X

One steepest-descent step of length `s` (amu^½ bohr) in mass-weighted coordinates: `q = M^(-1/2) vec(G)`,
`X ← X − s M^(-1/2) q / ‖q‖`, with `X` and the gradient `G` of `3 × natom` (bohr, Ha/bohr) and `sqrtm`
the square roots of the atomic masses (amu). Allocates nothing. Throws an `ArgumentError` for an `s` that
is not positive and finite and for a gradient whose mass-weighted norm is zero or not finite, whose
direction is undefined, and a `DimensionMismatch` for arguments that do not match `ws`.
"""
function irc_step!(X::AbstractMatrix{T}, ws::IRCWorkspace{T}, G::AbstractMatrix{T}, sqrtm::AbstractVector{T}, s::Real) where {T}
    Base.require_one_based_indexing(X)
    size(X) == size(G) ||
        throw(DimensionMismatch(@msg("geometry: X and the gradient must have one size, got $(size(X, 1)) × $(size(X, 2)) and $(size(G, 1)) × $(size(G, 2))")))
    (isfinite(s) && s > 0) ||
        throw(ArgumentError(@msg("geometry: the IRC step length must be positive and finite, got $(Float64(s))")))
    nq = _mw_gradient!(ws, G, sqrtm)
    (isfinite(nq) && nq > 0) ||
        throw(ArgumentError(@msg("geometry: the mass-weighted gradient has the norm $(Float64(nq)), so it has no descent direction")))
    for a in axes(X, 2), k in 1:3
        X[k, a] -= s * (ws.q[3 * (a - 1) + k] / nq) / sqrtm[a]
    end
    return X
end

"""
    IRCResult{T}(s, energies, gnorms, geometries, ts_index, reasons, eigenvalues)

The path of [`irc`](@ref), from the end of the backward branch through the transition state to the end of the
forward branch: the reaction coordinate `s` (amu^½ bohr; zero at the transition state, negative on the
backward branch), the `energies` (Ha), the mass-weighted gradient norms `gnorms` (Ha/(amu^½ bohr)) and the
`geometries` (`3 × natom`, bohr) of each point, the index `ts_index` of the transition state and the `reasons`
the backward and the forward branch stopped: `:gradient`, `:energy_rise`, `:max_points`, or `:none` for a branch that
was not followed, and the `eigenvalues` (Ha/(amu bohr²), ascending) of the reduced mass-weighted Hessian at the
transition state.
"""
struct IRCResult{T <: AbstractFloat}
    s::Vector{T}
    energies::Vector{T}
    gnorms::Vector{T}
    geometries::Vector{Matrix{T}}
    ts_index::Int
    reasons::NTuple{2, Symbol}
    eigenvalues::Vector{T}
    IRCResult{T}(s, energies, gnorms, geometries, ts_index, reasons, eigenvalues) where {T} =
        new{T}(s, energies, gnorms, geometries, ts_index, reasons, eigenvalues)
end

# Eigenvector components whose magnitudes differ from the largest by at most this fraction of it tie. At a
# symmetric transition state equal components differ only by the noise of the Hessian (about 1e-6 for an SCF
# Hessian); which of them decides the sign has to be the same on every machine and has no other meaning, so the
# tolerance lies far above that noise.
_tie_width(::Type{T}) where {T} = T(1.0e-4)

# The unit transition vector `v = Z V[:, 1]` of the mass-weighted coordinates into `v`, signed so that the
# first of its largest-magnitude components (the tied ones included) is positive.
function _transition_vector!(v::AbstractVector{T}, Z::AbstractMatrix{T}, V::AbstractMatrix{T}) where {T}
    fill!(v, zero(T))
    for j in axes(Z, 2), i in eachindex(v)
        v[i] += Z[i, j] * V[j, 1]
    end
    vmax = zero(T)
    for x in v
        vmax = max(vmax, abs(x))
    end
    cutoff = vmax * (1 - _tie_width(T))
    for i in eachindex(v)
        if abs(v[i]) >= cutoff
            if v[i] < 0
                for j in eachindex(v)
                    v[j] = -v[j]
                end
            end
            break
        end
    end
    return v
end

"""
    irc(evaluator, hessian_evaluator, ts::Molecule; rule = :quadratic, step = 0.10, max_points = 30,
        direction = :both, hessian = :exact, hessian_every = 10, grad_tol = 5.0e-4,
        branch_evaluator = nothing, energy_tol = 1.0e-6, logger = Logger(devnull, devnull)) -> IRCResult

The intrinsic reaction coordinate from the transition state `ts`: the steepest-descent path in
mass-weighted Cartesian coordinates (masses `atom.mass`, amu), driven by `evaluator(mol) -> (E, G)` with `G`
the `3 × natom` gradient (Ha/bohr) and, for `hessian = :exact`, `hessian_evaluator(mol) -> H`, a `3N × 3N`
matrix (Ha/bohr², coordinate `3(a − 1) + k`) called at `ts` and, by the quadratic rule, at every `hessian_every`-th point of a branch (`0`: at none) and where the energy rises. With `hessian = :model` the Hessian is the
simplified Lindh model ([`model_hessian!`](@ref)) and `hessian_evaluator` is not called (it may be `nothing`).

The transition vector `v` is the eigenvector of the lowest eigenvalue of the mass-weighted Hessian reduced to the
space orthogonal to the rigid motions (`_reduced_eigen!` with the atomic masses), a unit
vector of the mass-weighted coordinates. Its sign is fixed so that the first of its components of largest
magnitude is positive (components within a relative `1e-4` of the largest tie), which makes the forward branch the
side of that component. The first point of a branch is `ts ± step M^(-1/2) v`; each later point is one step of
length `step` from the one before, by `rule`:

- `:quadratic`: the steepest-descent path of the local quadratic model ([`irc_quadratic_step!`](@ref)), whose Hessian is
  recomputed at every `hessian_every`-th point for `hessian = :exact` and takes a Bofill update ([`bofill_update!`](@ref)) from
  the gradients at the points between. From the second point, a point above the one before whose gradient does not end the
  branch is rejected, and the step repeated once with the exact Hessian of the point before, or, for `hessian = :model`, with a half, a quarter
  and an eighth of the length; a further rise ends the branch at the point before (`:energy_rise`), as
  does a rise after a point whose Hessian is exact already. A step that ends at the minimum of the model is shorter than `step`.
- `:euler`: the straight step along the negative gradient ([`irc_step!`](@ref)), the oracle's rule.

The coordinate `s` of a point is the sum of the step lengths, `±k step` for point `k` unless a step was shorter. A branch
stops after the first point at which the mass-weighted gradient norm is below `grad_tol` (`:gradient`),
or, by the Euler rule from the third point, the energy is more than `0.1 / HARTREE_TO_KCAL` Ha above that of the previous point
(`:energy_rise`), or `max_points` points are taken (`:max_points`); the stopping point is kept. The transition
state's own gradient is not tested. `direction` is `:both`, `:forward` or `:backward`.

No step is corrected back to the path. With `rule = :euler` a `step` too long for the valley the path runs in makes
the points alternate from side to side and the energy rise at some of them: on H₃ (UHF/STO-3G) the
energy first rises at `s` = 1.5 for the default `0.1`, at 1.35 for `0.05` and at 1.8 for `0.02` (`docs/src/geometry.md`,
"Intrinsic reaction coordinate"). A path whose `energies` do not fall from the transition state to the end of each branch needs a smaller `step`.
A branch that stops by `max_points` or `:energy_rise` ends where the rule fired, not necessarily at a minimum.

An evaluator that carries state between calls (an SCF started from the density of the previous geometry) can converge
to another state after a long walk, so a second branch must not start from the state the first one left. Before
every branch but the first, `irc` evaluates `ts` again with the evaluator of that branch and throws an `ErrorException`
beginning `geometry:` when its energy differs from the first evaluation's by more than `energy_tol` (Ha, default
`1e-6`, the SCF energy threshold). With `branch_evaluator`, a function of no arguments that returns a new evaluator, each
branch (the first included) takes a new evaluator from it and re-evaluates `ts` first, so no state is shared between
branches; the check applies to each of them.

With `hessian = :exact` the reduced Hessian must have an eigenvalue below `−τ`, `τ = 4 eps(T) max|b|` (the
threshold of the index of [`saddle_point`](@ref)); an index above one follows the lowest mode. A start
that fails the test, a minimum for example, is refused before any evaluation of `evaluator`. With `hessian = :model` the model
is positive definite, so the lowest mode is taken without that test.
Eigenvalues below the accuracy of the Hessian (about 1e-6 Ha/bohr² for an SCF Hessian at the default tolerances) do not
decide the index reliably; `eigenvalues` of the result lets the caller see them.

The path stores `3 × natom` positions, an energy, a gradient norm and a coordinate per point: `8 (3 natom + 3)`
bytes in `Float64`, at most `2 max_points + 1` points; the quadratic rule holds two more `3 natom × 3 natom`
Hessians and a second reduction workspace. An error raised by an evaluator stops the run
as an [`OptimizationStepError`](@ref) naming the point. `logger` gets one line per point of the path but the transition state: its branch, its
number on the branch, the coordinate `s` and the energy (Ha).

Throws an `ArgumentError` for a `rule`, `direction` or `hessian` that is not one of the above, for `step`, `grad_tol`, `energy_tol` that are
not positive and finite, for `max_points < 1`, for a `hessian_every < 0`, for a mass that is not positive, and for a start that fails the index test.
"""
function irc(
        evaluator::E, hessian_evaluator::HE, ts::Molecule{T}; rule::Symbol = :quadratic, step::Real = 0.1,
        max_points::Integer = 30, direction::Symbol = :both, hessian::Symbol = :exact, hessian_every::Integer = 10, grad_tol::Real = 5.0e-4,
        branch_evaluator::BE = nothing, energy_tol::Real = 1.0e-6, logger::Logger = Logger(devnull, devnull),
    ) where {T <: AbstractFloat, E, HE, BE}
    rule in (:quadratic, :euler) ||
        throw(ArgumentError(@msg("geometry: rule must be :quadratic or :euler, got :$(rule)")))
    direction in (:both, :forward, :backward) ||
        throw(ArgumentError(@msg("geometry: direction must be :both, :forward or :backward, got :$(direction)")))
    hessian in (:exact, :model) ||
        throw(ArgumentError(@msg("geometry: hessian must be :exact or :model, got :$(hessian)")))
    (isfinite(step) && step > 0) ||
        throw(ArgumentError(@msg("geometry: the IRC step must be positive and finite, got $(Float64(step))")))
    (isfinite(grad_tol) && grad_tol > 0) ||
        throw(ArgumentError(@msg("geometry: grad_tol must be positive and finite, got $(Float64(grad_tol))")))
    hessian_every >= 0 || throw(ArgumentError(@msg("geometry: hessian_every must be at least 0, got $(hessian_every)")))
    max_points >= 1 || throw(ArgumentError(@msg("geometry: max_points must be at least 1, got $(max_points)")))
    (isfinite(energy_tol) && energy_tol > 0) ||
        throw(ArgumentError(@msg("geometry: energy_tol must be positive and finite, got $(Float64(energy_tol))")))
    tmol = _template(ts)
    n = length(tmol.atoms)
    n >= 1 || throw(ArgumentError(@msg("geometry: the molecule has no atoms")))
    N = 3n
    ds, tol = T(step), T(grad_tol)
    masses = T[a.mass for a in tmol.atoms]
    X0 = _coordinates(tmol)
    H = zeros(T, N, N)
    try
        if hessian === :exact
            _load_hessian!(H, _exact_hessian(hessian_evaluator, tmol))
        else
            model_hessian!(H, ModelHessianWorkspace{T}(n), tmol, Val(:lindh_simplified))
        end
    catch err
        err isa InterruptException && rethrow()
        throw(OptimizationStepError(OptimizationFailed(@msg("failed at the Hessian of the transition state")), err))
    end
    b, V, Z = _reduced_eigen!(ReducedWorkspace{T}(n, 0), H, X0, masses, Constraint{T}[])
    isempty(b) && throw(ArgumentError(@msg("geometry: the reduced Hessian has no mode")))
    τ = _index_threshold(b)
    hessian === :exact && !(b[1] < -τ) &&
        throw(ArgumentError(@msg("geometry: irc needs a start whose reduced mass-weighted Hessian has an eigenvalue below $(Float64(-τ)), the lowest is $(Float64(b[1]))")))
    v = _transition_vector!(zeros(T, N), Z, V)
    quadratic = _QuadraticRun{T}(rule === :quadratic ? n : 0)
    sqrtm = sqrt.(masses)
    ws = IRCWorkspace{T}(n)
    E0, G0 = try
        _saddle_evaluate(evaluator, tmol, n)
    catch err
        err isa InterruptException && rethrow()
        throw(OptimizationStepError(OptimizationFailed(@msg("failed at the transition state")), err))
    end
    g0 = _mw_gradient!(ws, G0, sqrtm)
    # Rounding allowance for the energy of a repeated evaluation: 8 spacings of `E0`, at least 8 eps(T).
    etol = max(T(energy_tol), 8 * eps(T) * max(one(T), abs(E0)))
    rise = T(0.1) / T(HARTREE_TO_KCAL)
    ss = [T[], T[]]
    energies = [T[], T[]]
    gnorms = [T[], T[]]
    geometries = [Matrix{T}[], Matrix{T}[]]
    reasons = [:none, :none]
    started = false
    for branch in 1:2
        followed = direction === :both || (branch == 1 ? direction === :backward : direction === :forward)
        followed || continue
        name = branch == 1 ? "backward" : "forward"
        dir = branch == 1 ? -one(T) : one(T)
        ev = _branch_evaluator(evaluator, branch_evaluator)
        if started || !isnothing(branch_evaluator)
            _place_atoms!(tmol, X0)
            Er, _ = try
                _saddle_evaluate(ev, tmol, n)
            catch err
                err isa InterruptException && rethrow()
                throw(OptimizationStepError(OptimizationFailed(@msg("failed at the transition state of the $(name) branch")), err))
            end
            abs(Er - E0) <= etol ||
                throw(ErrorException(@msg("geometry: the energy at the transition state of the $(name) branch is $(Float64(Er)), not the $(Float64(E0)) of the first evaluation (tolerance $(Float64(etol)))")))
        end
        started = true
        Xb = copy(X0)
        for a in 1:n, k in 1:3
            Xb[k, a] += dir * ds * v[3 * (a - 1) + k] / sqrtm[a]
        end
        rule === :quadratic && _quadratic_start!(quadratic, H, X0, G0)
        # The length by which the steps so far fell short of `ds` each.
        short = zero(T)
        # The quadratic rule: the length asked of the last step and the length it had, and whether the Hessian of the last
        # point is exact.
        len, l, fresh = ds, ds, false
        Es = energies[branch]
        k = 1
        while true
            _place_atoms!(tmol, Xb)
            Ek, Gk = try
                _saddle_evaluate(ev, tmol, n)
            catch err
                err isa InterruptException && rethrow()
                throw(OptimizationStepError(OptimizationFailed(@msg("failed at point $(k) of the $(name) branch")), err))
            end
            nq = _mw_gradient!(ws, Gk, sqrtm)
            if rule === :quadratic && k > 1 && Ek > Es[k - 1] && nq >= tol
                short -= ds - l
                if hessian === :exact && !fresh
                    _place_atoms!(tmol, quadratic.X)
                    copyto!(quadratic.H, _point_hessian(hessian_evaluator, tmol, k - 1, name))
                    fresh = true
                elseif hessian === :model && len > ds / 8
                    len /= 2
                else
                    reasons[branch] = :energy_rise
                    break
                end
                copyto!(Xb, quadratic.X)
                l = irc_quadratic_step!(Xb, quadratic.ws, quadratic.H, quadratic.G, masses, len)
                short += ds - l
                continue
            end
            push!(ss[branch], dir * (T(k) * ds - short))
            push!(Es, Ek)
            push!(gnorms[branch], nq)
            push!(geometries[branch], copy(Xb))
            log_print(logger, Normal, "IRC " * fmt_str(name, 8) * " " * fmt_int(k, 3) * ": s = " * fmt_fixed(ss[branch][k], 8, 4) * " E = " * fmt_fixed(Ek, 17, 10))
            if nq < tol
                reasons[branch] = :gradient
                break
            end
            if k >= 3 && Ek - Es[k - 1] > rise
                reasons[branch] = :energy_rise
                break
            end
            if k == max_points
                reasons[branch] = :max_points
                break
            end
            if rule === :quadratic
                fresh = hessian === :exact && hessian_every > 0 && iszero(k % hessian_every)
                fresh && copyto!(quadratic.H, _point_hessian(hessian_evaluator, tmol, k, name))
                len = ds
                l = _quadratic_advance!(quadratic, Xb, Gk, masses, ds, fresh)
                short += ds - l
            else
                irc_step!(Xb, ws, Gk, sqrtm, ds)
            end
            k += 1
        end
    end
    return IRCResult{T}(
        _join_path(ss[1], zero(T), ss[2]), _join_path(energies[1], E0, energies[2]), _join_path(gnorms[1], g0, gnorms[2]),
        _join_path(geometries[1], copy(X0), geometries[2]), length(ss[1]) + 1, (reasons[1], reasons[2]), copy(b),
    )
end

# The exact Hessian at `mol`, the point `k` of the branch `name`, checked and symmetrized.
function _point_hessian(hessian_evaluator::HE, mol::Molecule{T}, k::Int, name::String) where {HE, T}
    N = 3 * length(mol.atoms)
    H = zeros(T, N, N)
    try
        _load_hessian!(H, _exact_hessian(hessian_evaluator, mol))
    catch err
        err isa InterruptException && rethrow()
        throw(OptimizationStepError(OptimizationFailed(@msg("failed at the Hessian of point $(k) of the $(name) branch")), err))
    end
    return H
end

# The backward branch reversed, `mid`, then the forward branch.
function _join_path(back::Vector{S}, mid::S, fwd::Vector{S}) where {S}
    out = Vector{S}(undef, length(back) + 1 + length(fwd))
    for (j, x) in enumerate(back)
        out[length(back) + 1 - j] = x
    end
    out[length(back) + 1] = mid
    for (j, x) in enumerate(fwd)
        out[length(back) + 1 + j] = x
    end
    return out
end

# The evaluator of a branch: the caller's, or a new one from `make`.
_branch_evaluator(evaluator, ::Nothing) = evaluator
_branch_evaluator(evaluator, make) = make()

# The arrays of a path have one length.
function _check_path(r::IRCResult)
    np = length(r.s)
    (length(r.energies) == np && length(r.gnorms) == np && length(r.geometries) == np) ||
        throw(DimensionMismatch(@msg("geometry: the path arrays must have one length, got $(np) coordinates, $(length(r.energies)) energies, $(length(r.gnorms)) gradient norms and $(length(r.geometries)) geometries")))
    (1 <= r.ts_index <= np) ||
        throw(DimensionMismatch(@msg("geometry: ts_index must lie in 1:$(np), got $(r.ts_index)")))
    return nothing
end

function _check_path_point(X::AbstractMatrix, n::Int, i::Int)
    size(X) == (3, n) ||
        throw(DimensionMismatch(@msg("geometry: the path point $(i) must be 3 × $(n) for $(n) atoms, got $(size(X, 1)) × $(size(X, 2))")))
    return nothing
end

# `x` in fixed notation with `prec` digits and an explicit sign for a non-negative value, right-aligned in `width` characters, as Rust's `{:+width.prec}`.
function _signed(x::Real, prec::Int, width::Int = 0)
    s = (x >= 0 ? "+" : "") * fmt_fixed(Float64(x), 0, prec)
    return " "^max(0, width - length(s)) * s
end

# The energy of point `i` above the transition state, in kcal/mol.
_irc_relative(r::IRCResult, i::Int) = (Float64(r.energies[i]) - Float64(r.energies[r.ts_index])) * HARTREE_TO_KCAL

"""
    write_irc_xyz(io, r::IRCResult, mol::Molecule)

Write the path of `r` as an xyz file, one frame per point in path order, with the atoms and symbols of `mol` and the
coordinates in Å: the comment `IRC Step k | s = … amu^(1/2)*Bohr | E = … Hartree | ΔE = … kcal/mol`, `k` the number of
points from the transition state, and the lines `"{:2} {:14.8} {:14.8} {:14.8}"` as the oracle writes them.
Throws a `DimensionMismatch` for geometries that do not belong to `mol`.
"""
function write_irc_xyz(io::Base.IO, r::IRCResult, mol::Molecule)
    _check_path(r)
    atoms = mol.atoms
    n = length(atoms)
    for i in eachindex(r.s)
        X = r.geometries[i]
        _check_path_point(X, n, i)
        write(io, fmt_int(n, 0) * "\n")
        write(
            io,
            "IRC Step " * fmt_int(abs(i - r.ts_index), 0) * " | s = " * _signed(r.s[i], 4) * " amu^(1/2)*Bohr | E = " *
                fmt_fixed(Float64(r.energies[i]), 0, 10) * " Hartree | ΔE = " * _signed(_irc_relative(r, i), 3) * " kcal/mol\n",
        )
        for (a, j) in enumerate(eachindex(atoms))
            write(
                io,
                fmt_str(atoms[j].symbol, 2) * " " * fmt_fixed(Float64(X[1, a]) * BOHR_TO_ANGSTROM, 14, 8) * " " *
                    fmt_fixed(Float64(X[2, a]) * BOHR_TO_ANGSTROM, 14, 8) * " " * fmt_fixed(Float64(X[3, a]) * BOHR_TO_ANGSTROM, 14, 8) * "\n",
            )
        end
    end
    return nothing
end

"""
    write_irc_table(lg::Logger, r::IRCResult)

Write the profile of `r` at level `Normal` as the oracle's table: for each point its number, counted from 0 at the first point of the path, `s`, the energy, the energy
above the transition state in kcal/mol and the norm of the mass-weighted gradient, with `[TS]` behind that of the transition state.
"""
function write_irc_table(lg::Logger, r::IRCResult)
    _check_path(r)
    log_print(lg, Normal, "\n╔" * "═"^83 * "╗")
    log_print(lg, Normal, "║                        INTRINSIC REACTION COORDINATE PROFILE                      ║")
    log_print(lg, Normal, "╠══════╦════════════════╦══════════════════╦═════════════════╦══════════════════════╣")
    log_print(lg, Normal, "║ Step ║ s (amu½·Bohr)  ║ Energy (Hartree) ║ ΔE (kcal/mol)   ║ |g_q| (Eh/amu½·Bohr) ║")
    log_print(lg, Normal, "╠══════╬════════════════╬══════════════════╬═════════════════╬══════════════════════╣")
    for (k, i) in enumerate(eachindex(r.s))
        log_print(
            lg, Normal,
            "║ " * fmt_int(k - 1, 4) * " ║ " * _signed(r.s[i], 3, 13) * "  ║ " * fmt_fixed(Float64(r.energies[i]), 0, 10) * "  ║ " *
                _signed(_irc_relative(r, i), 3, 11) * "     ║ " * fmt_exp(Float64(r.gnorms[i]), 6) * (i == r.ts_index ? " [TS] ║" : " ║"),
        )
    end
    log_print(lg, Normal, "╚══════╩════════════════╩══════════════════╩═════════════════╩══════════════════════╝\n")
    return nothing
end

"""
    write_irc_csv(io, r::IRCResult)

Write the profile of `r` as CSV, as the oracle writes it: the header
`step,s_amu_half_bohr,energy_hartree,delta_energy_kcal_mol,grad_norm_mw` and one row per point, `step`
counting from the first point of the path, `s` and `ΔE` (kcal/mol, above the transition state) to six digits,
the energy to twelve and the mass-weighted gradient norm in the form `1.84212070e-2`.
"""
function write_irc_csv(io::Base.IO, r::IRCResult)
    _check_path(r)
    write(io, "step,s_amu_half_bohr,energy_hartree,delta_energy_kcal_mol,grad_norm_mw\n")
    for (k, i) in enumerate(eachindex(r.s))
        write(
            io,
            fmt_int(k - 1, 0) * "," * fmt_fixed(Float64(r.s[i]), 0, 6) * "," * fmt_fixed(Float64(r.energies[i]), 0, 12) * "," *
                fmt_fixed(_irc_relative(r, i), 0, 6) * "," * fmt_exp(Float64(r.gnorms[i]), 8) * "\n",
        )
    end
    return nothing
end
