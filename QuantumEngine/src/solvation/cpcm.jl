# The conductor-like polarizable continuum: the charges on the cavity's surface.

# The self-interaction factor of a point charge in the hard cavity: A_ii = 1.07 √(4π/a_i).
const HARD_SELF_FACTOR = 1.07

"""
    CPCM{T}
    CPCM(cavity::Cavity{T}, epsilon; nworkers = 1, memory_limit_bytes = 2^31) -> CPCM{T}

The conductor-like polarizable continuum of relative permittivity `epsilon` outside `cavity`. The
charges `q` on the surface points solve `A q = −f V`, where `V` is the potential of the solute at the
points and `f = (ε − 1)/ε` (1 for a conductor, `epsilon = Inf`), and the solvation energy is `½ q·V`.
`A` is symmetric:

- hard cavity: point charges, `A_ij = 1/r_ij` and `A_ii = 1.07 √(4π/a_i)`. `A` can be indefinite when
  points of two spheres are close, and is factorized as `L D Lᵀ` with Bunch–Kaufman pivoting;
- smooth cavity: Gaussian charges, `A_ij = erf(ζ_ij r_ij)/r_ij` with
  `ζ_ij = ζ_i ζ_j/√(ζ_i² + ζ_j²)`, and `A_ii = ζ_i √(2/π)/F_i`: positive definite, factorized by
  Cholesky.

The constructor builds `A` on `nworkers` threads and factorizes it once; [`solve_charges!`](@ref)
uses the factor. The `cavity`, `f`, and the charges `q` and potential `V` of the last solve are
fields.

Throws an `ArgumentError` for an `epsilon` that is not above 1, for an `A` above
`memory_limit_bytes`, for two points of the hard cavity at one position (it names their atoms), and
for an `A` that is singular or, in the smooth cavity, not positive definite.
"""
struct CPCM{T <: Union{Float32, Float64}}
    cavity::Cavity{T}
    f::T
    factor::Matrix{T}           # the lower triangle holds the factor of A
    pivots::Vector{BlasInt}     # of the Bunch–Kaufman factorization; empty for Cholesky
    q::Vector{T}
    V::Vector{T}
    work::Vector{T}             # scratch of the potential and the gradient, with `field`, 3 × n
    field::Matrix{T}
end

_is_smooth(cavity::Cavity) = !isempty(cavity.zeta)

function CPCM(cavity::Cavity{T}, epsilon::Real; nworkers::Int = 1, memory_limit_bytes::Int = 2^31) where {T <: Union{Float32, Float64}}
    epsilon > 1 ||
        throw(ArgumentError(@msg("solvation: epsilon must be above 1 (Inf for a conductor), got $(Float64(epsilon))")))
    nworkers >= 1 || throw(ArgumentError(@msg("solvation: nworkers must be at least 1, got $(nworkers)")))
    f = isinf(epsilon) ? one(T) : T(1 - inv(Float64(epsilon)))
    n = length(cavity.areas)
    bytes = n * n * sizeof(T)
    bytes <= memory_limit_bytes ||
        throw(ArgumentError(@msg("solvation: the surface matrix of $(n) points needs $(bytes) bytes, above memory_limit_bytes = $(memory_limit_bytes)")))
    A, (i, j) = _surface_matrix(cavity, nworkers)
    pivots = BlasInt[]
    if n > 0
        iszero(i) ||
            throw(ArgumentError(@msg("solvation: a point of the sphere of atom $(cavity.atom[j]) coincides with one of atom $(cavity.atom[i]); change a radius or the scale, or use switching = :iswig")))
        if _is_smooth(cavity)
            info = potrf!('L', A)[2]
            iszero(info) || throw(ArgumentError("solvation: the surface matrix of the smooth cavity is not positive definite"))
        else
            _, pivots, info = sytrf!('L', A)
            iszero(info) || throw(ArgumentError("solvation: the surface matrix is singular"))
        end
    end
    return CPCM{T}(cavity, f, A, pivots, zeros(T, n), zeros(T, n), zeros(T, n), zeros(T, 3, n))
end

# The interaction of two unit Gaussian charges of joint exponent `ζ` at squared distance `r2`:
# erf(ζr)/r, written as 2ζ/√π F₀(ζ²r²) with the Boys function F₀, which is smooth at r = 0.
_gaussian_coulomb(ζ::T, r2) where {T} = 2ζ / sqrt(T(π)) * _boys0(ζ^2 * r2)

_joint_exponent(a::T, b::T) where {T} = a * b / sqrt(a^2 + b^2)

# Whether Gaussian charges of the exponents `a` and `b` at squared distance `r2` differ from point charges:
# whether the argument of erf is below `ERF_ONE`, without a root or a division, since most pairs are far apart.
_overlap(a::T, b::T, r2::T) where {T} = a^2 * b^2 * r2 < ERF_ONE^2 * (a^2 + b^2)

# The diagonal entry `A_jj`.
_self_interaction(cavity::Cavity{T}, j::Int) where {T} =
    _is_smooth(cavity) ? cavity.zeta[j] * sqrt(2 / T(π)) / cavity.F[j] : T(HARD_SELF_FACTOR) * sqrt(4 * T(π) / cavity.areas[j])

# The chunk job of the surface matrix: chunk `c` of `w` fills the columns `c:w:n` of the lower triangle
# of `A`, and puts the first pair of coincident points it meets into `coincident[c]`.
struct _SurfaceJob{T}
    A::Matrix{T}
    cavity::Cavity{T}
    coincident::Vector{NTuple{2, Int}}
end

function chunk!(job::_SurfaceJob, ::Int, c::Int)
    w = length(job.coincident)
    for j in c:w:size(job.A, 2)
        if _is_smooth(job.cavity)
            _smooth_column!(job.A, job.cavity, j)
        else
            i = _hard_column!(job.A, job.cavity, j)
            if !iszero(i) && iszero(job.coincident[c][1])
                job.coincident[c] = (i, j)
            end
        end
    end
    return nothing
end

_point(P::Matrix{T}, i::Int) where {T} = SVector{3, T}(P[1, i], P[2, i], P[3, i])

# Column `j` of the lower triangle of the hard cavity's matrix. Returns a point that lies on point `j`
# to the rounding of the coordinates, or 0.
function _hard_column!(A::Matrix{T}, cavity::Cavity{T}, j::Int) where {T}
    s = _point(cavity.points, j)
    tol2 = (16 * eps(T) * (maximum(abs, s) + cavity.radii[cavity.atom[j]]))^2
    coincident = 0
    for i in (j + 1):size(A, 1)
        r2 = sum(abs2, _point(cavity.points, i) - s)
        r2 <= tol2 && (coincident = i)
        A[i, j] = inv(sqrt(r2))
    end
    A[j, j] = _self_interaction(cavity, j)
    return coincident
end

function _smooth_column!(A::Matrix{T}, cavity::Cavity{T}, j::Int) where {T}
    s = _point(cavity.points, j)
    ζ = cavity.zeta[j]
    for i in (j + 1):size(A, 1)
        r2 = sum(abs2, _point(cavity.points, i) - s)
        A[i, j] = _overlap(cavity.zeta[i], ζ, r2) ? _gaussian_coulomb(_joint_exponent(cavity.zeta[i], ζ), r2) : inv(sqrt(r2))
    end
    A[j, j] = _self_interaction(cavity, j)
    return nothing
end

# The surface matrix of `cavity` in the lower triangle of a new matrix, filled on `nworkers` threads, and a
# pair of coincident points of the hard cavity, or `(0, 0)`.
function _surface_matrix(cavity::Cavity{T}, nworkers::Int) where {T}
    n = length(cavity.areas)
    A = Matrix{T}(undef, n, n)
    job = _SurfaceJob{T}(A, cavity, fill((0, 0), nworkers))
    if nworkers == 1
        chunk!(job, 1, 1)
    else
        workers = ChunkWorkers{_SurfaceJob{T}}(nworkers)
        try
            run_chunks!(workers, job, 1, nworkers)
        finally
            close(workers)
        end
    end
    for pair in job.coincident
        iszero(pair[1]) || return A, pair
    end
    return A, (0, 0)
end

"""
    solve_charges!(pcm::CPCM, V::AbstractVector) -> G

Solve `A q = −f V` for the surface charges of the solute potential `V` at the points of the cavity,
write `V` and `q` into `pcm.V` and `pcm.q`, and return the solvation energy `G = ½ q·V`. An empty
cavity gives 0. Throws a `DimensionMismatch` for a `V` of another length.
"""
function solve_charges!(pcm::CPCM{T}, V::AbstractVector{T}) where {T}
    n = length(pcm.q)
    length(V) == n || throw(DimensionMismatch(@msg("solvation: V has $(length(V)) entries, the cavity has $(n) points")))
    iszero(n) && return zero(T)
    for (x, i) in zip(V, eachindex(pcm.V, pcm.q))
        pcm.V[i] = x
        pcm.q[i] = -pcm.f * x
    end
    if _is_smooth(pcm.cavity)
        potrs!('L', pcm.factor, pcm.q)
    else
        sytrs!('L', pcm.factor, pcm.pivots, pcm.q)
    end
    return dot(pcm.q, pcm.V) / 2
end
