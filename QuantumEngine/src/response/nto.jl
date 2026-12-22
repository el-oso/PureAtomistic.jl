# Natural transition orbitals: the singular value decomposition of the amplitudes of an excited state.

"""
    NTOResult{T, N}

The natural transition orbitals of an excited state ([`nto`](@ref)). Per spin block, the `weights` `λ_k = s_k²`
of the pairs, `s_k` the singular values of the excitation amplitudes, descending, and the `holes` and
`particles`, whose column `k` holds the AO coefficients of the two orbitals of pair `k`; the weights
`deexcitation_weights` of the de-excitation amplitudes of the full linear response (empty in the
Tamm–Dancoff approximation); the `participation_ratio` `(Σλ)² / Σλ²` over the pairs of all blocks; and of
the dominant pair, the one of the largest weight, its spin block `spin`, the centroids `hole_centroid` and
`particle_centroid` `⟨ψ|r|ψ⟩` (bohr), their `distance` and the `overlap` `∫ |ψ_h| |ψ_p| dr`.
"""
struct NTOResult{T <: AbstractFloat, N}
    weights::NTuple{N, Vector{T}}
    deexcitation_weights::NTuple{N, Vector{T}}
    holes::NTuple{N, Matrix{T}}
    particles::NTuple{N, Matrix{T}}
    participation_ratio::T
    spin::Int
    hole_centroid::SVector{3, T}
    particle_centroid::SVector{3, T}
    distance::T
    overlap::T
end

"""
    nto(exc::Excitation{T, N}, scf::SCFResult, bs::BasisSet{T}, mol; grid) -> NTOResult{T, N}

The natural transition orbitals of the excited state `exc` of the result `scf` of `mol` in the basis
`bs`. Per spin block, the singular value decomposition `X = V s Uᵀ` of the amplitudes gives the pairs of a
hole `C_o U_k` and a particle `C_v V_k` of weight `s_k²`; the weights of a Tamm–Dancoff state sum to one. The sign
of a pair is fixed by its hole: the first of its AO coefficients within a millionth of the largest
magnitude is positive. Pairs of equal weight are determined up to a rotation among them. `grid` ([`MolecularGrid`](@ref QuantumEngine.DFT.MolecularGrid); default: the grid of
level 1) serves the overlap of the moduli alone, which has no closed form.

Throws a `DimensionMismatch` when the amplitudes do not fit the occupied and virtual orbitals of `scf`,
and an `ArgumentError` for a state without amplitudes.
"""
function nto(
        exc::Excitation{T, N}, scf::SCFResult{R, M, T}, bs::BasisSet{T}, mol::Molecule;
        grid::MolecularGrid{T} = build_grid(mol, bs, grid_level_spec(1), T),
    ) where {T, N, R, M}
    flip = exc.spin === :spin_flip
    M == N ||
        throw(DimensionMismatch(@msg("response: a :$(exc.spin) state of $(N) spin blocks does not belong to a result of $(M) spin channels")))
    # A spin-flip state has its one block from the α occupied to the β virtual orbitals and an empty second one.
    Co = ntuple(σ -> flip && σ == 2 ? zeros(T, bs.nao, 0) : _occupied(scf, σ), Val(N))
    Cv = ntuple(σ -> flip ? (σ == 1 ? _virtual(scf, N) : zeros(T, bs.nao, 0)) : _virtual(scf, σ), Val(N))
    for σ in 1:N
        size(exc.amplitudes_X[σ]) == (size(Cv[σ], 2), size(Co[σ], 2)) || throw(
            DimensionMismatch(@msg("response: the amplitudes of block $(σ) are $(size(exc.amplitudes_X[σ], 1))×$(size(exc.amplitudes_X[σ], 2)), the result has $(size(Cv[σ], 2)) virtual and $(size(Co[σ], 2)) occupied orbitals"))
        )
    end
    blocks = map(_natural_pairs, exc.amplitudes_X, Co, Cv)
    λ, holes, particles = map(b -> b[1], blocks), map(b -> b[2], blocks), map(b -> b[3], blocks)
    Y = exc.amplitudes_Y
    λY = isnothing(Y) ? ntuple(_ -> T[], Val(N)) : map(_singular_weights, Y)
    s1, s2, top, spin = zero(T), zero(T), zero(T), 0
    for σ in 1:N, w in λ[σ]
        s1 += w
        s2 += w * w
        w > top && ((top, spin) = (w, σ))
    end
    iszero(spin) && throw(ArgumentError("response: the state has no amplitudes"))
    h, p = holes[spin][:, 1], particles[spin][:, 1]
    D = dipole(bs)
    rh, rp = _centroid(D, h), _centroid(D, p)
    Δ = rp - rh
    return NTOResult{T, N}(
        λ, λY, holes, particles, s1 * s1 / s2, spin, rh, rp, sqrt(dot(Δ, Δ)), _modulus_overlap(h, p, bs, grid),
    )
end

_singular_weights(Y::Matrix{T}) where {T} = isempty(Y) ? T[] : abs2.(LAPACK.gesdd!('N', copy(Y))[2])

function _negate_column!(A::Matrix, k::Int)
    for i in axes(A, 1)
        A[i, k] = -A[i, k]
    end
    return nothing
end

# The weights, hole and particle orbitals of one block, the sign of each pair fixed by its hole.
function _natural_pairs(X::Matrix{T}, Co::Matrix{T}, Cv::Matrix{T}) where {T}
    isempty(X) && return T[], zeros(T, size(Co, 1), 0), zeros(T, size(Cv, 1), 0)
    # The LAPACK driver itself: the wrapper `svd` boxes.
    U, s, Vt = LAPACK.gesdd!('S', copy(X))
    H, Q = Co * transpose(Vt), Cv * U
    for k in axes(H, 2)
        # A threshold below the maximum: coefficients equal by symmetry differ by rounding.
        bound = (1 - T(1.0e-6)) * maximum(abs, view(H, :, k))
        for μ in axes(H, 1)
            abs(H[μ, k]) >= bound || continue
            if H[μ, k] < 0
                _negate_column!(H, k)
                _negate_column!(Q, k)
            end
            break
        end
    end
    return abs2.(s), H, Q
end

_centroid(D::NTuple{3, Matrix{T}}, c::Vector{T}) where {T} = SVector{3, T}(dot(c, D[1], c), dot(c, D[2], c), dot(c, D[3], c))

# `∫ |ψ_h| |ψ_p| dr` on the grid.
function _modulus_overlap(h::Vector{T}, p::Vector{T}, bs::BasisSet{T}, grid::MolecularGrid{T}) where {T}
    batch = AOBatch{T}(bs.nao, grid.max_batch; derivatives = 0)
    s = zero(T)
    for (range, shells) in zip(grid.batches, grid.shell_lists)
        evaluate_aos!(batch, bs, grid.points, range, shells)
        φ = ao_values(batch)
        for (j, point) in zip(axes(φ, 2), range)
            a, b = zero(T), zero(T)
            for i in axes(φ, 1)
                a += φ[i, j] * h[batch.idx[i]]
                b += φ[i, j] * p[batch.idx[i]]
            end
            s += grid.weights[point] * abs(a) * abs(b)
        end
    end
    return s
end
