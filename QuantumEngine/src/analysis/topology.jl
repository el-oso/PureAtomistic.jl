# The critical points of a density, found by Newton's method, and the bond paths between them.

"""
    CriticalPoint{T}

A point where the gradient of the density vanishes. All values in atomic units.

- `position`, `rho` (ρ there) and `gradient_norm` (|∇ρ| there).
- `eigenvalues`: those of the matrix of second derivatives, ascending; their sum is ∇²ρ.
- `kind`: by the number of positive eigenvalues, 0 to 3: `:nacp` (attractor, a maximum), `:bcp` (bond),
  `:rcp` (ring), `:ccp` (cage, a minimum).
- `ellipticity`: λ₁/λ₂ − 1 at a bond critical point, `NaN` at another kind.
- `G`, `V`, `H`: the kinetic-energy density `G = τ`, the potential-energy density
  `V = ¼∇²ρ − 2G` and their sum; `NaN` for a field without a kinetic-energy density.
- `G_abramov`: the approximation of `G` by `(3/10)(3π²)^{2/3} ρ^{5/3} + ∇²ρ/6` for a point where ∇ρ vanishes, due to
  Abramov (A. Krawczuk and P. Macchi, Chem. Cent. J. 8, 68 (2014), eq. (2); `V` is their eq. (3)).
"""
struct CriticalPoint{T <: AbstractFloat}
    position::SVector{3, T}
    rho::T
    gradient_norm::T
    eigenvalues::SVector{3, T}
    kind::Symbol
    ellipticity::T
    G::T
    V::T
    H::T
    G_abramov::T
end

"""
    BondPath{T}

The path of steepest ascent from a bond critical point to an atom on either side.

- `points`: the positions (bohr) in order, from the first bonded atom through the critical point to the second.
- `bonded_atoms`: the indices of the two atoms in the molecule, smaller first.
- `path_length`: the length of the line through `points`; `distance`: that between the two atoms (bohr).
- `complete`: whether both sides reached a nucleus, and not the same one. A side that reached none ends where
  it stopped, and its bonded atom is the nearest one.
"""
struct BondPath{T <: AbstractFloat}
    points::Vector{SVector{3, T}}
    bonded_atoms::NTuple{2, Int}
    path_length::T
    distance::T
    complete::Bool
end

# Atom pairs up to this distance (bohr) give their midpoint as a starting point.
const PAIR_CUTOFF = 12
# The Newton iteration: the longest step (bohr), the number of steps, the lowest density of a critical
# point, and the distance (bohr) below which two results are one point.
const NEWTON_STEP = 0.3
const NEWTON_ITERATIONS = 50
const RHO_FLOOR = 1.0e-5
const MERGE_DISTANCE = 0.01
# Grid points below this density are no starting points; those with |∇ρ|² below the second bound are the
# starting points of the repeated search.
const SEED_RHO = 1.0e-4
const SEED_GRADIENT2 = 0.05
# The planes of the grid evaluated at a time: whole blocks.
const SLAB_PLANES = 4 * BRICK[1]
# A bond path starts this far from its critical point and ends within the second distance of a nucleus (bohr).
const PATH_OFFSET = 0.03
const CAPTURE_RADIUS = 0.35

# The fields at one point.
struct _PointFields{T <: AbstractFloat}
    rho::T
    grad::SVector{3, T}
    hess::SMatrix{3, 3, T, 9}
    tau::T
end

# Those of point `p` of `v`, which a field returned for a batch.
function _point_fields(::Type{T}, v, p::Int) where {T}
    g, h = v.grad, v.hess
    xx, xy, xz, yy, yz, zz = h[1, p], h[2, p], h[3, p], h[4, p], h[5, p], h[6, p]
    return _PointFields{T}(
        v.rho[p], SVector{3, T}(g[1, p], g[2, p], g[3, p]), SMatrix{3, 3, T, 9}(xx, xy, xz, xy, yy, yz, xz, yz, zz), v.tau[p],
    )
end

# The fields of `f` at the finite positions `xs`, a batch at a time.
function _fields_at(f, xs::Vector{SVector{3, T}}) where {T}
    out = Vector{_PointFields{T}}(undef, length(xs))
    X = Matrix{T}(undef, 3, min(BLOCK_POINTS, length(xs)))
    for lo in 0:BLOCK_POINTS:(length(xs) - 1)
        m = min(BLOCK_POINTS, length(xs) - lo)
        for p in 1:m, c in 1:3
            X[c, p] = xs[lo + p][c]
        end
        v = f(view(X, :, 1:m))
        for p in 1:m
            out[lo + p] = _point_fields(T, v, p)
        end
    end
    return out
end

# Newton's method from every position of `x`, which it moves. `residual` becomes |∇ρ| at the end of a
# search that converged and NaN for one that did not. Worker `c` owns `fs[c]`, `points[c]` and `active[c]`.
struct _NewtonJob{T <: AbstractFloat, F}
    fs::Vector{F}
    points::Vector{Matrix{T}}
    active::Vector{Vector{Int}}
    x::Vector{SVector{3, T}}
    residual::Vector{T}
    tol::T
end

# Chunk `c` of `n`: the batches `c, c + n, c + 2n, …` of 256 starting points. A batch does not take points
# of another one, so the results do not depend on `n`.
function chunk!(job::_NewtonJob, ::Int, c::Int)
    n = length(job.x)
    for k in c:length(job.fs):cld(n, BLOCK_POINTS)
        _newton!(job, c, ((k - 1) * BLOCK_POINTS + 1):min(k * BLOCK_POINTS, n))
    end
    return nothing
end

function _newton!(job::_NewtonJob{T}, c::Int, batch::UnitRange{Int}) where {T}
    f, X, active, x, residual = job.fs[c], job.points[c], job.active[c], job.x, job.residual
    m = 0
    for i in batch
        residual[i] = T(NaN)
        all(isfinite, x[i]) || continue
        m += 1
        active[m] = i
    end
    for iteration in 0:NEWTON_ITERATIONS
        iszero(m) && return nothing
        for p in 1:m, k in 1:3
            X[k, p] = x[active[p]][k]
        end
        v = f(view(X, :, 1:m))
        kept = 0
        for p in 1:m
            i = active[p]
            q = _point_fields(T, v, p)
            g = norm(q.grad)
            # A point is accepted at the second evaluation in a row below `tol`, one step after the first.
            settled = residual[i] < job.tol
            residual[i] = g < job.tol ? g : T(NaN)
            if g < job.tol && q.rho < T(RHO_FLOOR)
                residual[i] = T(NaN)
                continue
            end
            settled && g < job.tol && continue
            # A singular matrix gives a step that is not finite.
            s = q.hess \ q.grad
            len = norm(s)
            if !isfinite(len) || iteration == NEWTON_ITERATIONS
                residual[i] = T(NaN)
                continue
            end
            x[i] -= len > T(NEWTON_STEP) ? s * (T(NEWTON_STEP) / len) : s
            kept += 1
            active[kept] = i
        end
        m = kept
    end
    return nothing
end

# The distinct points that Newton's method reaches from the starting points `x`, on one worker per field of
# `fs`, together with `nuclei`, which stand for every point close to them. Of the points that coincide, the
# one of smallest |∇ρ| stays, so the order of `x` does not matter.
function _search(fs::Vector{F}, x::Vector{SVector{3, T}}, nuclei::Vector{SVector{3, T}}, tol::T) where {F, T}
    nw = length(fs)
    residual = fill(T(NaN), length(x))
    _run_job(_NewtonJob{T, F}(fs, [zeros(T, 3, BLOCK_POINTS) for _ in 1:nw], [zeros(Int, BLOCK_POINTS) for _ in 1:nw], x, residual, tol), nw)
    found = copy(nuclei)
    for i in sort!(findall(!isnan, residual); by = i -> (residual[i], Tuple(x[i])))
        any(y -> norm(y - x[i]) < T(MERGE_DISTANCE), found) || push!(found, x[i])
    end
    return found
end

# The nuclei with Z ≥ 3 at a maximum of `f`: the second derivatives there are those of a maximum, and the
# Newton step from the nucleus is shorter than MERGE_DISTANCE. Both are checked for every such nucleus;
# |∇ρ| there need not be small, because the second derivatives are large.
function _nuclear_maxima(f, mol::Molecule, ::Type{T}) where {T}
    xs = SVector{3, T}[a.position for a in mol.atoms if a.Z >= 3]
    fields = _fields_at(f, xs)
    out = SVector{3, T}[]
    for (x, q) in zip(xs, fields)
        # `<` is false for a step that is not finite.
        maximum(eigvals(Symmetric(q.hess))) < 0 && norm(q.hess \ q.grad) < T(MERGE_DISTANCE) && push!(out, x)
    end
    return out
end

# The nuclei of `mol` and the midpoints of its pairs of nuclei within `PAIR_CUTOFF`.
function _molecule_seeds(mol::Molecule, ::Type{T}) where {T}
    nuclei = SVector{3, T}[a.position for a in mol.atoms if !a.ghost]
    x = copy(nuclei)
    for i in eachindex(nuclei), j in (i + 1):lastindex(nuclei)
        norm(nuclei[i] - nuclei[j]) <= PAIR_CUTOFF && push!(x, (nuclei[i] + nuclei[j]) / 2)
    end
    return x
end

# A position in cells narrower than MERGE_DISTANCE/√3, so distinct critical points have distinct cells. The
# width is no round number: a coordinate that is zero by symmetry is far from the edge of a cell, and
# rounding does not change the order of the points.
_cell(x::SVector{3, T}) where {T} = Tuple(round.(x .* T(211)) .+ zero(T))

# The critical points at the positions `found`, by kind and then along x, y and z. One whose matrix of
# second derivatives is singular has no kind and is left out.
function _describe(f, found::Vector{SVector{3, T}}) where {T}
    xs = sort(found; by = _cell)
    cps = CriticalPoint{T}[]
    for (x, q) in zip(xs, _fields_at(f, xs))
        λ = sort(eigvals(Symmetric(q.hess)))
        minimum(abs, λ) > 16 * eps(T) * maximum(abs, λ) || continue
        kind = (:nacp, :bcp, :rcp, :ccp)[count(>(0), λ) + 1]
        lap = sum(λ)
        V = lap / 4 - 2 * q.tau
        abramov = T(3 / 10 * (3 * π^2)^(2 / 3)) * cbrt(q.rho)^5 + lap / 6
        push!(cps, CriticalPoint{T}(x, q.rho, norm(q.grad), λ, kind, kind === :bcp ? λ[1] / λ[2] - 1 : T(NaN), q.tau, V, q.tau + V, abramov))
    end
    return sort!(cps; by = p -> count(>(0), p.eigenvalues))
end

function _check_tol(tol::Real)
    tol > 0 || throw(ArgumentError(@msg("analysis: the gradient tolerance must be positive, got $(Float64(tol))")))
    return nothing
end

"""
    critical_points(f, mol::Molecule; seeds, tol = 1e-6) -> Vector{CriticalPoint}
    critical_points(scf::SCFResult, bs, mol; resolution = 0.15, margin = 4.5, tol = 1e-6, nworkers = 1,
                    memory_limit_bytes = 2^31) -> (; points, complete)

The points where the gradient of a density vanishes, found by Newton's method.

The first method takes any field `f` with the contract of [`DensityAt`](@ref): `f(X)` for a `3 × m` matrix
of positions, `m ≤ $(BLOCK_POINTS)`, returns `(; rho, grad, hess, tau)`, with `NaN` in `tau` for a field
without a kinetic-energy density. `seeds` are the starting points (3-vectors, bohr); by default the
nuclei of `mol` and the midpoints of the pairs within $(PAIR_CUTOFF) bohr.

The second method starts at those points and at every inner point of the grid `cube_grid(mol; resolution, margin)`
where ρ ≥ $(SEED_RHO) and |∇ρ|² is not larger than at the 26 neighbors. When the points do not satisfy the
Poincaré–Hopf relation ([`poincare_hopf`](@ref) is not 1), it searches once more from every inner grid point with
ρ ≥ $(SEED_RHO) and |∇ρ|² < $(SEED_GRADIENT2). `complete` tells whether the relation holds at the end. If it
does not, a point is missing; it also holds when a pair of points that cancel is missing. The result is identical (`==`) for every number of workers.

A step is at most $(NEWTON_STEP) bohr long, and a search ends after $(NEWTON_ITERATIONS) steps. A point is
accepted when |∇ρ| < `tol` there and one step before and ρ ≥ $(RHO_FLOOR); points closer than $(MERGE_DISTANCE) bohr
are one. A starting point that is not finite or leads to a singular matrix of second derivatives is
dropped. A nucleus with Z ≥ 3 is accepted at its own position when `f` has the second derivatives of a maximum there
and the Newton step from it is shorter than $(MERGE_DISTANCE) bohr; the
large second derivatives can leave a larger `gradient_norm`. In `Float32` the rounding error of ∇ρ can exceed the default `tol`.

The points are ordered by kind (attractors, bond, ring and cage points), then by x, y and z; the order does not
depend on that of the seeds. Ghost atoms are no nuclei.

Memory: ρ and |∇ρ|² on the grid, `2 sizeof(T)` bytes per grid point (16 in `Float64`), which are checked
against `memory_limit_bytes` as in [`evaluate_density`](@ref). Outside that check are `4 sizeof(T)` bytes per
point of $(SLAB_PLANES) grid planes, the buffers of the workers, and about 64 bytes (`Float64`) per starting
point. Only the second search has many starting points: if every grid point were one, the peak would be about
5 times the checked amount.

Throws an `ArgumentError` for a `tol` that is not positive, a wrong `resolution`, `margin` or `nworkers`, or a grid above
the memory limit.
"""
function critical_points(f, mol::Molecule{T}; seeds = _molecule_seeds(mol, T), tol::Real = 1.0e-6) where {T}
    _check_tol(tol)
    x = SVector{3, T}[]
    for s in seeds
        length(s) == 3 || throw(DimensionMismatch(@msg("analysis: a starting point has 3 coordinates, got $(length(s))")))
        a, b, c = s
        push!(x, SVector{3, T}(a, b, c))
    end
    return _describe(f, _search([f], x, _nuclear_maxima(f, mol, T), T(tol)))
end

function critical_points(
        scf::SCFResult, bs::BasisSet{T}, mol::Molecule; resolution::Real = 0.15, margin::Real = 4.5, tol::Real = 1.0e-6,
        nworkers::Integer = 1, memory_limit_bytes::Integer = 2^31,
    ) where {T <: AbstractFloat}
    _check_tol(tol)
    _check_workers(nworkers)
    grid = cube_grid(mol; resolution, margin)
    _check_memory(grid, 2, sizeof(T), memory_limit_bytes)
    f = DensityAt(scf, bs)
    fs = [k == 1 ? f : DensityAt{T}(bs, f.extents, f.P, _DensityWorker{T}(bs, 2)) for k in 1:Int(nworkers)]
    rho, g2 = _grid_gradient2(f, grid, Int(nworkers))
    nuclei = _nuclear_maxima(f, mol, T)
    found = _search(fs, append!(_molecule_seeds(mol, T), _grid_seeds(grid, rho, g2, false)), nuclei, T(tol))
    points = _describe(f, found)
    if poincare_hopf(points) != 1
        points = _describe(f, _search(fs, append!(found, _grid_seeds(grid, rho, g2, true)), nuclei, T(tol)))
    end
    return (; points, complete = poincare_hopf(points) == 1)
end

# ρ and |∇ρ|² of the density of `f` on `grid`.
function _grid_gradient2(f::DensityAt{T}, grid::CubeGrid, nworkers::Int) where {T}
    rho, g2 = zeros(T, length(grid)), zeros(T, length(grid))
    nx, ny, nz = grid.n
    for ix in 0:SLAB_PLANES:(nx - 1)
        slab = CubeGrid(_point(grid, ix, 0, 0), grid.step, (min(SLAB_PLANES, nx - ix), ny, nz))
        d = evaluate_density((f.P,), f.bs, slab; derivatives = 1, nworkers, memory_limit_bytes = typemax(Int))
        o = ix * ny * nz
        copyto!(rho, o + 1, d.rho[1])
        g = d.grad[1]
        for i in axes(g, 2)
            g2[o + i] = g[1, i]^2 + g[2, i]^2 + g[3, i]^2
        end
    end
    return rho, g2
end

# The inner grid points to start from: those of a small gradient (`flat`), or the local minima of |∇ρ|².
function _grid_seeds(grid::CubeGrid, rho::Vector{T}, g2::Vector{T}, flat::Bool) where {T}
    nx, ny, nz = grid.n
    x = SVector{3, T}[]
    for ix in 1:(nx - 2), iy in 1:(ny - 2), iz in 1:(nz - 2)
        i = _grid_number(grid.n, SVector(ix, iy, iz))
        rho[i] >= T(SEED_RHO) || continue
        (flat ? g2[i] < T(SEED_GRADIENT2) : _is_local_minimum(g2, i, ny * nz, nz)) && push!(x, _point(grid, ix, iy, iz))
    end
    return x
end

# Whether no neighbor of entry `i` is smaller; `sx` and `sy` are the strides along x and y.
function _is_local_minimum(v::Vector, i::Int, sx::Int, sy::Int)
    for dx in -1:1, dy in -1:1, dz in -1:1
        v[i + dx * sx + dy * sy + dz] < v[i] && return false
    end
    return true
end

"""
    poincare_hopf(cps) -> Int

The number of attractors minus bond points plus ring points minus cage points of the
[`CriticalPoint`](@ref)s `cps`. It is 1 for all critical points of the density of a molecule (the
Poincaré–Hopf relation).
"""
poincare_hopf(cps) = sum(p -> isodd(count(>(0), p.eigenvalues)) ? -1 : 1, cps; init = 0)

"""
    hydrogen_bond_energy(cp::CriticalPoint)

The energy of a hydrogen bond (hartree, negative for an attraction) estimated from its bond critical
point: `E_HB ≈ ½V` (J. M. Guevara-Vela et al., Molecules 26, 4196 (2021), eq. (4)), with
`V = ¼∇²ρ − 2G` from `G_abramov`, not from the orbital kinetic-energy density.
"""
hydrogen_bond_energy(cp::CriticalPoint) = sum(cp.eigenvalues) / 8 - cp.G_abramov

# The non-ghost atom nearest to `x` and its distance; atom 0 for a molecule without one.
function _nearest_atom(mol::Molecule, x::SVector{3, T}) where {T}
    best, d = 0, T(Inf)
    for (i, a) in pairs(mol.atoms)
        a.ghost && continue
        r = norm(SVector{3, T}(a.position) - x)
        r < d && ((best, d) = (i, r))
    end
    return best, d
end

# The atom that a path at `x` with the direction `u` has reached, or 0. A bond critical point can lie within
# the capture radius of a hydrogen atom, so the path must also point toward the nucleus.
function _reached(mol::Molecule, x::SVector{3, T}, u::SVector{3, T}) where {T}
    i, d = _nearest_atom(mol, x)
    return d < T(CAPTURE_RADIUS) && dot(u, SVector{3, T}(mol.atoms[i].position) - x) >= 0 ? i : 0
end

_direction(g::SVector{3}) = (n = norm(g); n > 0 && isfinite(n) ? g / n : zero(g))

# The paths of the molecule `mol` in the field `f`: the points of each, its last direction, and the atom it
# has reached or 0.
struct _Ascent{T <: AbstractFloat, F, M <: Molecule}
    f::F
    mol::M
    step::T
    points::Vector{Vector{SVector{3, T}}}
    direction::Vector{SVector{3, T}}
    atom::Vector{Int}
end

# One step of the midpoint rule for dx/ds = ∇ρ/|∇ρ| on the paths `live`; returns those still on their way.
# A path that would turn back has passed a maximum that is no nucleus, and stops.
function _advance(a::_Ascent{T}, live::Vector{Int}) where {T}
    x = [last(a.points[k]) for k in live]
    middle = [y + a.step / 2 * _direction(q.grad) for (y, q) in zip(x, _fields_at(a.f, x))]
    going = Int[]
    for (k, y, q) in zip(live, x, _fields_at(a.f, middle))
        u = _direction(q.grad)
        dot(u, a.direction[k]) > 0 || continue
        push!(a.points[k], y + a.step * u)
        a.direction[k] = u
        a.atom[k] = _reached(a.mol, last(a.points[k]), u)
        iszero(a.atom[k]) && push!(going, k)
    end
    return going
end

"""
    bond_paths(cps, f, mol::Molecule; step = 0.07, max_steps = 120) -> Vector{BondPath}

The bond path of every bond critical point of `cps`, in their order, in the field `f` that
[`critical_points`](@ref) searched (for a self-consistent field result `DensityAt(scf, bs)`). From
$(PATH_OFFSET) bohr on either side of the point, along the eigenvector of the positive eigenvalue, it
follows `∇ρ/|∇ρ|` by the midpoint rule with steps of `step` bohr. A side ends at a nucleus once it is within
$(CAPTURE_RADIUS) bohr of it and points toward it; it stops short after `max_steps` steps or at another
maximum, and then the path has `complete = false`. Ghost atoms are no nuclei. Throws an
`ArgumentError` for a `step` that is not finite and positive, a negative `max_steps`, and bond
critical points in a molecule without nuclei.
"""
function bond_paths(cps::AbstractVector{CriticalPoint{T}}, f, mol::Molecule; step::Real = 0.07, max_steps::Integer = 120) where {T}
    (isfinite(step) && step > 0) || throw(ArgumentError(@msg("analysis: the step of a bond path must be finite and positive, got $(Float64(step))")))
    max_steps >= 0 || throw(ArgumentError(@msg("analysis: max_steps must not be negative, got $max_steps")))
    start = SVector{3, T}[p.position for p in cps if p.kind === :bcp]
    isempty(start) && return BondPath{T}[]
    any(a -> !a.ghost, mol.atoms) || throw(ArgumentError("analysis: a bond path needs a molecule with at least one nucleus"))
    # Paths 2k - 1 and 2k are the two sides of critical point k.
    a = _Ascent(f, mol, T(step), Vector{SVector{3, T}}[], SVector{3, T}[], Int[])
    for (x, q) in zip(start, _fields_at(f, start))
        E = eigen(Symmetric(q.hess))
        v = E.vectors[:, argmax(E.values)]
        for u in (v, -v)
            y = x + T(PATH_OFFSET) * u
            push!(a.points, [y])
            push!(a.direction, u)
            push!(a.atom, _reached(mol, y, u))
        end
    end
    live = findall(iszero, a.atom)
    for _ in 1:max_steps
        isempty(live) && break
        live = _advance(a, live)
    end
    return [_join_sides(a, x, 2k - 1, 2k) for (k, x) in enumerate(start)]
end

# The bond path through the critical point `x` from its sides `i` and `j`.
function _join_sides(a::_Ascent{T}, x::SVector{3, T}, i::Int, j::Int) where {T}
    p, q = _end_atom(a, i), _end_atom(a, j)
    p > q && return _join_sides(a, x, j, i)
    points = reverse(a.points[i])
    a.atom[i] > 0 && pushfirst!(points, a.mol.atoms[p].position)
    push!(points, x)
    append!(points, a.points[j])
    a.atom[j] > 0 && push!(points, a.mol.atoms[q].position)
    len = zero(T)
    for k in 2:length(points)
        len += norm(points[k] - points[k - 1])
    end
    distance = norm(SVector{3, T}(a.mol.atoms[p].position) - SVector{3, T}(a.mol.atoms[q].position))
    return BondPath{T}(points, (p, q), len, distance, p != q && a.atom[i] > 0 && a.atom[j] > 0)
end

_end_atom(a::_Ascent, k::Int) = a.atom[k] > 0 ? a.atom[k] : _nearest_atom(a.mol, last(a.points[k]))[1]
