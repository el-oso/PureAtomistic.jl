# Atomic point charges fitted to the electrostatic potential of the molecule outside its van der Waals surface: the point
# sets of CHELPG and of Merz and Kollman, and the least-squares fit with constraints and the RESP restraint.

# The exclusion radii (Å) of CHELPG, `(Z, radius)`: the "short" set of the manual of Breneman's program, given for H, C, N and O.
const _CHELPG_RADII = ((1, 1.45), (6, 1.5), (7, 1.7), (8, 1.7))
# The radii (Å) of the Merz–Kollman spheres for Z = 1 to 17, those of GAMESS.
const _MERZ_KOLLMAN_RADII = (1.2, 1.2, 1.37, 1.45, 1.45, 1.5, 1.5, 1.4, 1.35, 1.3, 1.57, 1.36, 1.24, 1.17, 1.8, 1.75, 1.7)

# The word and the values of the keyword `radii`.
_esp_radii(radii::Symbol) = (radii === :given ? :unknown : radii, Float64[])
_esp_radii(radii::AbstractVector{<:Real}) = (:given, Float64[r for r in radii])

function _check_esp_length(x::Float64, name::String)
    isfinite(x) && x > 0 || throw(ArgumentError(@msg("scf: the $(name) of the ESP points must be finite and positive, got $(x)")))
    return nothing
end

function _check_esp_radii(radii::Symbol, given::Vector{Float64})
    radii === :method || radii === :bondi || radii === :given ||
        throw(ArgumentError(@msg("scf: the radii of the ESP points must be :method, :bondi or a vector of radii in Å")))
    foreach(r -> _check_esp_length(r, "radius"), given)
    return nothing
end

"""
    CHELPG(; spacing = 0.3, margin = 2.8, radii = :method)

The points of the CHELPG charges of Breneman and Wiberg, by the rule in the manual of Breneman's
program: a cubic grid of `spacing` along the coordinate axes, from `margin` below the lowest nuclear coordinate to `margin`
above the highest, of which a point is kept when it lies outside the exclusion sphere of every atom and within `margin` of at
least one. All lengths are in Å.

`radii` are the radii of the exclusion spheres: `:method`, the published ones, which exist for H, C, N and O only (1.45, 1.5,
1.7, 1.7 Å); `:bondi`, the van der Waals radii of Bondi and, for main-group elements he does not list, of Mantina et al.; or a
vector with one radius per atom. The grid keeps its axes when the molecule turns, so the charges depend a little on the
orientation of the molecule.

Throws an `ArgumentError` for another word and for a length that is not finite and positive.
"""
struct CHELPG
    spacing::Float64
    margin::Float64
    radii::Symbol               # `:given` for a vector of radii
    given::Vector{Float64}
    function CHELPG(spacing, margin, radii, given)
        kind = new(spacing, margin, radii, given)
        _check_esp_length(kind.spacing, "spacing")
        _check_esp_length(kind.margin, "margin")
        _check_esp_radii(kind.radii, kind.given)
        return kind
    end
end
CHELPG(; spacing::Real = 0.3, margin::Real = 2.8, radii = :method) = CHELPG(spacing, margin, _esp_radii(radii)...)

"""
    MerzKollman(; density = 1.0, scales = (1.4, 1.6, 1.8, 2.0), radii = :method)

The points of the Merz–Kollman charges, which RESP takes too:
for each factor of `scales`, spheres of that factor times the atoms' radii, each with about `density` points per Å² on circles of latitude around the z axis, placed as GAMESS
places them, without the points that lie inside the sphere of another atom at the same factor. The points belong to the method: the restraint of RESP is weighed against a sum
over them, and another set of points of the same spheres moved the charges of acetic acid by 0.05 to 0.15. The circles keep their axis when the molecule turns, so the charges depend a little on
the orientation of the molecule.

`radii` are in Å: `:method`, those GAMESS uses, for H to Cl; `:bondi` or a vector as in [`CHELPG`](@ref). Throws an
`ArgumentError` for another word, for a length, density or factor that is not finite and positive, and for no factor at all.
"""
struct MerzKollman
    density::Float64
    scales::Vector{Float64}
    radii::Symbol
    given::Vector{Float64}
    function MerzKollman(density, scales, radii, given)
        kind = new(density, scales, radii, given)
        _check_esp_length(kind.density, "density")
        isempty(kind.scales) && throw(ArgumentError("scf: MerzKollman needs at least one factor in scales"))
        foreach(s -> _check_esp_length(s, "scale"), kind.scales)
        _check_esp_radii(kind.radii, kind.given)
        return kind
    end
end
MerzKollman(; density::Real = 1.0, scales = (1.4, 1.6, 1.8, 2.0), radii = :method) =
    MerzKollman(density, Float64[s for s in scales], _esp_radii(radii)...)

# The published radius (Å) of a method for atomic number `Z`, 0 where it has none.
function _method_radius(::CHELPG, Z::Int)
    for (z, r) in _CHELPG_RADII
        z == Z && return r
    end
    return 0.0
end
_method_radius(::MerzKollman, Z::Int) = Z <= length(_MERZ_KOLLMAN_RADII) ? _MERZ_KOLLMAN_RADII[Z] : 0.0

# The van der Waals radius (Å) of Bondi, or of Mantina et al. where he lists none; 0 where both lack the element.
function _vdw_radius(Z::Int)
    e = element(Z)
    r = isnothing(e.bondi_radius) ? e.mantina_radius : e.bondi_radius
    return isnothing(r) ? 0.0 : r
end

# The centers (bohr) and radii (Å) of the atoms of `mol` that are no ghosts.
function _esp_spheres(kind::Union{CHELPG, MerzKollman}, mol::Molecule)
    n = length(mol.atoms)
    kind.radii === :given && length(kind.given) != n &&
        throw(DimensionMismatch(@msg("scf: $(length(kind.given)) radii of the ESP points for $(n) atoms")))
    centers, radii = SVector{3, Float64}[], Float64[]
    for (k, a) in enumerate(mol.atoms)
        a.ghost && continue
        r = kind.radii === :given ? kind.given[k] : kind.radii === :bondi ? _vdw_radius(a.Z) : _method_radius(kind, a.Z)
        iszero(r) && throw(
            ArgumentError(
                kind.radii === :bondi ? @msg("scf: no van der Waals radius is tabulated for $(a.symbol) (atom $(k)); give one radius per atom") :
                    @msg("scf: the method of the ESP points publishes no radius for $(a.symbol) (atom $(k)); take radii = :bondi or give one radius per atom")
            )
        )
        push!(centers, SVector{3, Float64}(a.position))
        push!(radii, r)
    end
    isempty(centers) && throw(ArgumentError("scf: ESP points need an atom that is no ghost"))
    return centers, radii
end

# The lowest corner (bohr) of the grid of CHELPG, its step (bohr) and the number of steps along each axis.
function _chelpg_grid(kind::CHELPG, centers::Vector{SVector{3, Float64}})
    lo = reduce((a, b) -> min.(a, b), centers)
    hi = reduce((a, b) -> max.(a, b), centers)
    margin, step = kind.margin / BOHR_TO_ANGSTROM, kind.spacing / BOHR_TO_ANGSTROM
    n = ntuple(k -> floor(Int, (hi[k] - lo[k] + 2 * margin) / step), Val(3))
    return lo .- margin, step, n
end

"""
    esp_points(kind::Union{CHELPG, MerzKollman}, mol::Molecule{T}) -> Matrix{T}

The points (`3 × npoints`, bohr) of the method `kind` around `mol`. Ghost atoms have no sphere. Throws an `ArgumentError` for an
element without a radius, naming it, for a sphere that `density` gives fewer than two points and for a molecule of ghosts,
and a `DimensionMismatch` when `radii` does not have one entry per atom.
"""
function esp_points(kind::CHELPG, mol::Molecule{T}) where {T}
    centers, radii = _esp_spheres(kind, mol)
    lo, step, n = _chelpg_grid(kind, centers)
    inner = map(r -> (r / BOHR_TO_ANGSTROM)^2, radii)
    outer = (kind.margin / BOHR_TO_ANGSTROM)^2
    points = SVector{3, Float64}[]
    for i in 0:n[1], j in 0:n[2], k in 0:n[3]
        p = lo + step * SVector{3, Float64}(i, j, k)
        near, outside = false, true
        for a in eachindex(centers, inner)
            d2 = sum(abs2, p - centers[a])
            outside &= d2 > inner[a]
            near |= d2 <= outer
        end
        near && outside && push!(points, p)
    end
    return _point_matrix(T, points)
end

# At most `n` points on the unit sphere, on `√(πn)/2` steps of latitude from the pole z = 1 with equal distances along each circle: the routine of GAMESS.
function _latitude_circles(n::Int)
    around = floor(Int, sqrt(π * n))
    steps = around ÷ 2
    u = SVector{3, Float64}[]
    for i in 0:steps
        s, z = sincospi(i / steps)
        m = max(floor(Int, around * s + 1.0e-10), 1)
        for j in 0:(m - 1)
            length(u) < n || return u
            y, x = sincospi(2 * j / m)
            push!(u, SVector{3, Float64}(x * s, y * s, z))
        end
    end
    return u
end

function esp_points(kind::MerzKollman, mol::Molecule{T}) where {T}
    centers, radii = _esp_spheres(kind, mol)
    points = SVector{3, Float64}[]
    for s in kind.scales, a in eachindex(centers, radii)
        n = floor(Int, kind.density * 4 * π * (s * radii[a])^2)
        n >= 2 || throw(ArgumentError(@msg("scf: a density of $(kind.density) gives a sphere of $(s * radii[a]) Å fewer than two ESP points")))
        R = s * radii[a] / BOHR_TO_ANGSTROM
        for u in _latitude_circles(n)
            p = centers[a] + R * u
            covered = false
            for b in eachindex(centers, radii)
                covered |= b != a && sum(abs2, p - centers[b]) < (s * radii[b] / BOHR_TO_ANGSTROM)^2
            end
            covered || push!(points, p)
        end
    end
    return _point_matrix(T, points)
end

function _point_matrix(::Type{T}, points::Vector{SVector{3, Float64}}) where {T}
    X = Matrix{T}(undef, 3, length(points))
    for (i, p) in pairs(points), k in 1:3
        X[k, i] = p[k]
    end
    return X
end

"""
    ESPFit{T}

The result of [`esp_charges`](@ref): `charges`, one per atom of the molecule in the order of `mol.atoms`; `npoints`, the number of
points; `rms`, the root-mean-square difference (Ha per unit charge) between the potential of the charges and that of the molecule,
and `rrms`, the same relative to the root mean square of the potential; and `condition`, the condition number of the normal
matrix on the charges the constraints leave free, without the restraint. A large one says that the potential at the points
determines some charges poorly, as it does for an atom far from every point: a metal inside a cluster, a carbon atom deep in a molecule.
"""
struct ESPFit{T <: AbstractFloat}
    charges::Vector{T}
    npoints::Int
    rms::T
    rrms::T
    condition::T
end

# Adds the point `point` with the potential `v` to the normal equations of the fit of charges at `centers`:
# `K[a, b] += w_a w_b`, `b[a] += w_a v`, `w_a = 1/|point − R_a|`, left in `w`.
function _esp_accumulate!(
        K::Matrix{T}, b::Vector{T}, w::Vector{T}, point::SVector{3, T}, v::T, centers::Vector{SVector{3, T}},
    ) where {T}
    for a in eachindex(w, centers)
        w[a] = 1 / sqrt(sum(abs2, centers[a] - point))
    end
    for i in eachindex(w)
        b[i] += w[i] * v
        for j in eachindex(w)
            K[i, j] += w[i] * w[j]
        end
    end
    return nothing
end

"""
    esp_charges(kind::Union{CHELPG, MerzKollman}, r::SCFResult, bs, mol; restraint = nothing, equal = Vector{Int}[],
                fixed = Pair{Int, Float64}[], nworkers = 1) -> ESPFit
    esp_charges(points::AbstractMatrix, r::SCFResult, bs, mol; …) -> ESPFit

Point charges `q_a` on the atoms of `mol` whose potential `Σ_a q_a/|r − R_a|` is closest, in the least-squares sense over
[`esp_points`](@ref)`(kind, mol)` or over the given `points` (`3 × npoints`, bohr), to the electrostatic potential of the nuclei and of the total density of `r` in the
basis `bs`. The charges sum to the charge of `mol`. The molecule's external point charges are not part of its potential and
are left out. A ghost atom gets no charge and no constraint may name one.

- `equal`: groups of atom numbers (from 1, in the order of `mol.atoms`) that share one charge; groups with a common atom are one group.
- `fixed`: `atom => charge` pairs that are not fitted. When every atom is fixed, the charges must sum to the molecule's to 1e-6.
- `restraint = (a, b, hydrogens::Bool)`: the hyperbolic restraint of RESP, which adds `a Σ_a (√(q_a² + b²) − b)` to half the sum of squares,
  for hydrogens only with `hydrogens = true`. The equations are solved again until no charge changes by more than 1e-8.

The two stages of RESP are two calls on [`MerzKollman`](@ref) points: `restraint = (0.0005, 0.1, false)`, then `(0.001, 0.1, false)` with the hydrogens of each methyl
and methylene group in `equal` and every charge outside these groups in `fixed`, at its value from the first. Which atoms
these are is the caller's to say; no equivalence is guessed.

The fit runs in `Float64`; the potential takes `nworkers` threads. Throws an `ArgumentError` for an atom number outside the molecule, for a ghost, for constraints that contradict each other,
naming the atoms, for a restraint with `a < 0` or `b ≤ 0`, for no points and for a point on a nucleus, a `NumericalError` when the
points do not determine the free charges to one digit or the restraint does not converge, and the errors of [`population`](@ref).
"""
function esp_charges(kind::Union{CHELPG, MerzKollman}, r::SCFResult{R, N, T}, bs::BasisSet{T}, mol::Molecule; kw...) where {R, N, T}
    return esp_charges(esp_points(kind, mol), r, bs, mol; kw...)
end

function esp_charges(
        points::AbstractMatrix, r::SCFResult{R, N, T}, bs::BasisSet{T}, mol::Molecule;
        restraint::Union{Nothing, Tuple{Real, Real, Bool}} = nothing, equal::AbstractVector{<:AbstractVector{Int}} = Vector{Int}[],
        fixed::AbstractVector{<:Pair{Int, <:Real}} = Pair{Int, Float64}[], nworkers::Int = 1,
    ) where {R, N, T}
    P = _population_density(r, bs, mol)
    size(points, 1) == 3 || throw(DimensionMismatch(@msg("scf: the ESP points must be 3 × npoints, got $(size(points, 1)) × $(size(points, 2))")))
    n = size(points, 2)
    n >= 1 || throw(ArgumentError("scf: the ESP fit has no points"))
    v = zeros(T, n)
    # One density and one set of points: storing the integrals would only cost memory.
    ws = PotentialWorkspace(bs, n; nworkers, memory_limit_bytes = 0)
    try
        potential!(v, bs, P, points, ws)
    finally
        close(ws)
    end
    x = Vector{SVector{3, Float64}}(undef, n)
    V = Vector{Float64}(undef, n)
    o1, o2 = firstindex(points, 1) - 1, firstindex(points, 2) - 1
    for i in eachindex(x, V, v)
        x[i] = SVector{3, Float64}(points[o1 + 1, o2 + i], points[o1 + 2, o2 + i], points[o1 + 3, o2 + i])
        V[i] = -v[i]
        for (k, a) in enumerate(mol.atoms)
            a.ghost && continue
            d2 = sum(abs2, x[i] - SVector{3, Float64}(a.position))
            iszero(d2) && throw(ArgumentError(@msg("scf: the ESP point $(i) lies on atom $(k)")))
            V[i] += a.Z / sqrt(d2)
        end
    end
    all(isfinite, V) || throw(NumericalError("the electrostatic potential is not finite at every ESP point"))
    f = _esp_fit(x, V, mol, isnothing(restraint) ? (0.0, 1.0, false) : (Float64(restraint[1]), Float64(restraint[2]), restraint[3]), equal, fixed)
    return ESPFit{T}(f.charges, f.npoints, f.rms, f.rrms, f.condition)
end

# The unknowns of the fit: the free charges `1:m`, each shared by `count[g]` atoms; `group[a]` is the unknown of atom `a`,
# 0 for a known charge, which is `value[a]`.
struct _ESPGroups
    group::Vector{Int}
    value::Vector{Float64}
    count::Vector{Int}
end

function _esp_groups(
        ghost::Vector{Bool}, charge::Float64, equal::AbstractVector{<:AbstractVector{Int}}, fixed::AbstractVector{<:Pair{Int, <:Real}},
    )
    n = length(ghost)
    function check(a)
        1 <= a <= n || throw(ArgumentError(@msg("scf: the ESP constraints name atom $(a), the molecule has atoms 1 to $(n)")))
        ghost[a] && throw(ArgumentError(@msg("scf: the ESP constraints name atom $(a), a ghost, which has no charge")))
        return nothing
    end
    # `class[a]` is the lowest atom number of the group of `a`; `by[c]` the atom that fixed the class `c`, 0 for none.
    class = collect(1:n)
    for g in equal, a in g
        check(a)
        c, d = minmax(class[a], class[first(g)])
        replace!(class, d => c)
    end
    by, value = zeros(Int, n), zeros(n)
    function pin(a, q)
        c = class[a]
        if iszero(by[c])
            by[c], value[c] = a, q
        elseif !isapprox(value[c], q; rtol = 8 * eps())
            by[c] == a && throw(ArgumentError(@msg("scf: the ESP constraints fix atom $(a) at $(value[c]) and at $(q)")))
            throw(ArgumentError(@msg("scf: the ESP constraints give the atoms $(by[c]) and $(a) one charge but fix it at $(value[c]) and $(q)")))
        end
        return nothing
    end
    for a in 1:n
        ghost[a] && pin(a, 0.0)
    end
    for (a, q) in fixed
        check(a)
        isfinite(q) || throw(ArgumentError(@msg("scf: the ESP constraints fix atom $(a) at $(Float64(q))")))
        pin(a, Float64(q))
    end
    group, count = zeros(Int, n), Int[]
    for a in 1:n
        c = class[a]
        value[a] = value[c]
        iszero(by[c]) || continue
        c == a && push!(count, 0)
        group[a] = c == a ? length(count) : group[c]
        count[group[a]] += 1
    end
    if isempty(count) && abs(sum(value) - charge) > 1.0e-6
        throw(ArgumentError(@msg("scf: the ESP constraints fix all atoms $(join(1:n, ", ")) at charges that sum to $(sum(value)), but the molecule has the charge $(charge)")))
    end
    return _ESPGroups(group, value, count)
end

# The fit of charges to the potential `V` at `points`; `restraint = (a, b, hydrogens)`, none for `a = 0`. The known charges are substituted, so with
# `g` the free ones, each on `count` atoms, the equations are `[A + D(g) count; countᵀ 0] [g; λ] = [c; Q − Σ known]`.
function _esp_fit(
        points::Vector{SVector{3, Float64}}, V::Vector{Float64}, mol::Molecule, restraint::Tuple{Float64, Float64, Bool},
        equal::AbstractVector{<:AbstractVector{Int}}, fixed::AbstractVector{<:Pair{Int, <:Real}},
    )
    a, b, hydrogens = restraint
    isfinite(a) && a >= 0 && isfinite(b) && b > 0 ||
        throw(ArgumentError(@msg("scf: the RESP restraint needs a ≥ 0 and b > 0, got $(a) and $(b)")))
    n = length(mol.atoms)
    # The atoms that carry a charge.
    atoms = findall(x -> !x.ghost, mol.atoms)
    centers = SVector{3, Float64}[SVector{3, Float64}(mol.atoms[i].position) for i in atoms]
    s = _esp_groups(Bool[x.ghost for x in mol.atoms], Float64(mol.charge), equal, fixed)
    m = length(s.count)
    K, Kb, w = zeros(length(atoms), length(atoms)), zeros(length(atoms)), zeros(length(atoms))
    for i in eachindex(points, V)
        _esp_accumulate!(K, Kb, w, points[i], V[i], centers)
    end
    A, c = zeros(m, m), zeros(m)
    for (k, i) in pairs(atoms)
        g = s.group[i]
        iszero(g) && continue
        c[g] += Kb[k]
        for (l, j) in pairs(atoms)
            h = s.group[j]
            iszero(h) ? (c[g] -= K[k, l] * s.value[j]) : (A[g, h] += K[k, l])
        end
    end
    # The condition number is computed to a relative error of about `m eps` times itself, so above this bound the smallest eigenvalue may be rounding.
    condition = _esp_condition(A, s.count)
    condition < 1 / (64 * max(m, 1) * eps()) || throw(NumericalError(@msg("the ESP fit is singular: the points do not determine $(m) free charges")))
    # The atoms of each unknown that the restraint holds.
    held = zeros(m)
    for (i, x) in enumerate(mol.atoms)
        iszero(s.group[i]) || (x.Z == 1 && !hydrogens) || (held[s.group[i]] += a)
    end
    total = mol.charge - sum(s.value)
    q = _esp_solve(A, zeros(m), c, s.count, total)
    if any(!iszero, held)
        change, sweeps = Inf, 0
        while change > 1.0e-8
            sweeps += 1
            sweeps <= 200 || throw(NumericalError(@msg("the RESP restraint has not converged after 200 solutions; the charges still change by $(change)")))
            new = _esp_solve(A, held ./ sqrt.(q .^ 2 .+ b^2), c, s.count, total)
            change = maximum(abs, new - q)
            q = new
        end
    end
    charges = Float64[iszero(s.group[i]) ? s.value[i] : q[s.group[i]] for i in 1:n]
    e2, v2 = 0.0, 0.0
    for i in eachindex(points, V)
        d = V[i]
        for (k, a) in pairs(atoms)
            d -= charges[a] / sqrt(sum(abs2, points[i] - centers[k]))
        end
        e2 += d^2
        v2 += V[i]^2
    end
    return ESPFit{Float64}(charges, length(points), sqrt(e2 / length(points)), sqrt(e2 / v2), condition)
end

# The free charges of the equations with the restraint's diagonal `d`; `A` is well enough conditioned for them.
function _esp_solve(A::Matrix{Float64}, d::Vector{Float64}, c::Vector{Float64}, count::Vector{Int}, total::Float64)
    m = length(c)
    iszero(m) && return Float64[]
    B, y = zeros(m + 1, m + 1), zeros(m + 1)
    for h in 1:m
        for g in 1:m
            B[g, h] = A[g, h]
        end
        B[h, h] += d[h]
        B[h, m + 1] = B[m + 1, h] = count[h]
        y[h] = c[h]
    end
    y[m + 1] = total
    q = (B \ y)[1:m]
    all(isfinite, q) || throw(NumericalError("the ESP charges are not finite"))
    return q
end

# The condition number of the normal matrix on the changes of the charges that keep every constraint: in the orthonormal
# coordinates `√count g`, the matrix without the direction of the total charge, which a Householder reflection turns onto the first axis.
function _esp_condition(A::Matrix{Float64}, count::Vector{Int})
    m = length(count)
    m <= 1 && return 1.0
    s = sqrt.(count)
    M = [A[g, h] / (s[g] * s[h]) for g in 1:m, h in 1:m]
    u = s ./ norm(s)
    u[1] += 1
    u ./= norm(u)
    M -= 2 * u * (u' * M)
    M -= 2 * (M * u) * u'
    λ = zeros(m - 1)
    symmetric_eigen!(λ, zeros(m - 1, m - 1), M[2:m, 2:m], EigenWorkspace{Float64}(m - 1))
    return λ[1] > 0 ? λ[m - 1] / λ[1] : Inf
end
