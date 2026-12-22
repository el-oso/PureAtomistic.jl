# Model evaluators for the optimizer tests of `Geometry`: callables `evaluator(mol) -> (E, G)` with
# an analytic energy and gradient (`G` is `3 × natom`, Ha/bohr), so the optimizers are tested without
# a self-consistent field.

@testmodule GeometryModels begin
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine: Geometry
    using Random: Xoshiro, rand
    using StrictMode: @strict_policy

    export MorsePairs, Harmonic, QuarticSaddle, IndexTwo, quartic_basis, quartic_model, quartic_problem, molecule, displaced, hessian, positions

    """Whether every entry of `a` and `b` agrees within 8 eps: two runs of one computation differ by the order of a few sums at most."""
    same(a, b) = axes(a) == axes(b) && all(isapprox.(a, b; rtol = 8 * eps(eltype(a))))
    same(a::AbstractVector{<:AbstractArray}, b::AbstractVector{<:AbstractArray}) = axes(a) == axes(b) && all(k -> same(a[k], b[k]), eachindex(a))

    """The positions of `mol` as a `3 × natom` matrix of `T`, bohr."""
    function positions(::Type{T}, mol) where {T}
        atoms = mol.atoms
        X = zeros(T, 3, length(atoms))
        for (c, i) in enumerate(eachindex(atoms)), k in 1:3
            X[k, c] = atoms[i].position[k]
        end
        return X
    end

    """
        MorsePairs{T}(De, a, re)

    The sum over all atom pairs of the Morse potential `De (1 − exp(−a (r − re)))²`.
    """
    struct MorsePairs{T}
        De::T
        a::T
        re::T
    end

    function (m::MorsePairs{T})(mol::Molecule) where {T}
        X = positions(T, mol)
        n = size(X, 2)
        E = zero(T)
        G = zeros(T, 3, n)
        for j in 1:n, i in 1:(j - 1)
            d = X[:, i] - X[:, j]
            r = sqrt(sum(abs2, d))
            ex = exp(-m.a * (r - m.re))
            E += m.De * (1 - ex)^2
            # dE/dr = 2 De a (1 − ex) ex
            g = 2 * m.De * m.a * (1 - ex) * ex / r
            G[:, i] .+= g .* d
            G[:, j] .-= g .* d
        end
        return E, G
    end

    """
        Harmonic{T}(K, X0)

    The energy `½ δᵀ K δ` with `δ = vec(X − X0)` for the symmetric `3N × 3N` matrix `K` and the
    reference geometry `X0` (`3 × natom`).
    """
    struct Harmonic{T}
        K::Matrix{T}
        X0::Matrix{T}
    end

    function (h::Harmonic{T})(mol::Molecule) where {T}
        δ = vec(positions(T, mol) - h.X0)
        g = h.K * δ
        return T(0.5) * sum(δ .* g), reshape(g, size(h.X0))
    end

    using LinearAlgebra: Diagonal, Symmetric, dot, eigen, svd

    """
        QuarticSaddle{T}(K, u, c, X0)

    The energy `½ ζᵀKζ + c (uᵀζ)⁴` with `ζ = vec(X − X0)`, for a symmetric `K` that has one
    negative eigenvalue on the unit vector `u` and no curvature along the rigid motions. `X0` is a
    saddle point; the minima lie at `ζ = ±√(−k_u/(4c)) u`.
    """
    struct QuarticSaddle{T}
        K::Matrix{T}
        u::Vector{T}
        c::T
        X0::Matrix{T}
    end

    function (q::QuarticSaddle{T})(mol::Molecule) where {T}
        ζ = vec(positions(T, mol) - q.X0)
        Kζ = q.K * ζ
        t = dot(q.u, ζ)
        return T(0.5) * dot(ζ, Kζ) + q.c * t^4, reshape(Kζ + 4 * q.c * t^3 * q.u, size(q.X0))
    end

    """
        IndexTwo{T}(K, U, c, X0)

    The energy `½ ζᵀKζ + c Σⱼ (uⱼᵀζ)⁴` over the two unit columns `uⱼ` of `U`, on which `K` has
    negative eigenvalues: `X0` is a saddle point of index two, and each negative direction has its
    own pair of minima.
    """
    struct IndexTwo{T}
        K::Matrix{T}
        U::Matrix{T}
        c::T
        X0::Matrix{T}
    end

    function (q::IndexTwo{T})(mol::Molecule) where {T}
        ζ = vec(positions(T, mol) - q.X0)
        Kζ = q.K * ζ
        t = q.U' * ζ
        return T(0.5) * dot(ζ, Kζ) + q.c * sum(x -> x^4, t), reshape(Kζ + 4 * q.c * (q.U * (t .^ 3)), size(q.X0))
    end

    """The Hessian of a model at the geometry of `mol`: `K` plus `12 c (uᵀζ)² uuᵀ` over the quartic directions."""
    function hessian(q::QuarticSaddle{T}, mol::Molecule) where {T}
        t = dot(q.u, vec(positions(T, mol) - q.X0))
        return q.K + 12 * q.c * t^2 * (q.u * q.u')
    end

    function hessian(q::IndexTwo{T}, mol::Molecule) where {T}
        t = q.U' * vec(positions(T, mol) - q.X0)
        return q.K + 12 * q.c * (q.U * Diagonal(t .^ 2) * q.U')
    end

    """
        quartic_basis(X0) -> Q

    The orthonormal columns (`3N × (3N − r)`) that span the complement of the `r` rigid motions of the
    geometry `X0` (`3 × natom`): five rigid motions for a collinear geometry, six otherwise.
    """
    function quartic_basis(X0::AbstractMatrix{T}) where {T}
        N = length(X0)
        n = size(X0, 2)
        R = zeros(Float64, N, 6)
        c = vec(sum(X0; dims = 2)) ./ n
        for a in 1:n
            o = 3 * (a - 1)
            d = X0[:, a] - c
            R[o + 1, 1] = 1
            R[o + 2, 2] = 1
            R[o + 3, 3] = 1
            R[o + 2, 4], R[o + 3, 4] = -d[3], d[2]
            R[o + 1, 5], R[o + 3, 5] = d[3], -d[1]
            R[o + 1, 6], R[o + 2, 6] = -d[2], d[1]
        end
        F = svd(R; full = true)
        r = count(>(1.0e-9 * F.S[1]), F.S)
        return T.(F.U[:, (r + 1):end])
    end

    """
        quartic_model(T, X0, curvatures; lead = nothing, negative = 1) -> K, U

    The matrix `K` with the eigenvalues `curvatures` on the leading orthonormal vectors of the internal
    basis `quartic_basis(X0)` and zero on the rigid motions, and the first `negative` of those vectors
    as `U`. With `lead` (internal orthonormal columns) those are the leading vectors and the others
    complete them.
    """
    function quartic_model(::Type{T}, X0, curvatures; lead = nothing, negative = 1) where {T}
        Q = Float64.(quartic_basis(X0))
        if lead !== nothing
            L = Float64.(lead)
            F = svd(Q - L * (L' * Q))
            Q = hcat(L, F.U[:, 1:(size(Q, 2) - size(L, 2))])
        end
        Qk = Q[:, eachindex(curvatures)]
        K = Qk * Diagonal(Float64.(curvatures)) * Qk'
        return T.((K + K') / 2), T.(Qk[:, 1:negative])
    end

    """The molecule of `n` hydrogen atoms at the columns of `X` (a doublet for an odd `n`)."""
    molecule(::Type{T}, X::AbstractMatrix) where {T} =
        Molecule([Atom("H", T.(X[:, a])) for a in axes(X, 2)]; multiplicity = isodd(size(X, 2)) ? 2 : 1)

    """The molecule of `X0 + ζ`, with `ζ` a vector of `3N`."""
    displaced(::Type{T}, X0::AbstractMatrix, ζ::AbstractVector) where {T} = molecule(T, X0 + reshape(T.(ζ), size(X0)))

    """
        quartic_problem(T; X0, curvatures, negative = 1, lead = nothing, lindh = false, c = 0.5, seed = 1)

    A `QuarticSaddle{T}` (`IndexTwo{T}` for `negative = 2`) at the saddle `X0` (four atoms by default) as a
    named tuple with the molecule `mol0` at the saddle, the model, `X0`, the unit vector `u` of the first
    negative curvature, `U`, the internal basis `Q` and `K`. The curvatures default to `−1` (and `−1.5` for
    the second negative one) and values in `[2.5, 3.5]`; with `lindh` the vector `u` is the lowest
    internal eigenvector of the simplified Lindh model at `X0`.
    """
    function quartic_problem(
            ::Type{T}; X0 = [0.0 1.8 0.4 -0.3; 0.0 0.2 2.0 0.5; 0.0 0.1 -0.3 1.9], curvatures = nothing,
            negative = 1, lead = nothing, lindh = false, c = 0.5, seed = 1,
        ) where {T}
        X0 = T.(X0)
        rng = Xoshiro(seed)
        Q = Float64.(quartic_basis(X0))
        nint = size(Q, 2)
        curv = curvatures === nothing ? vcat(negative == 1 ? [-1.0] : [-1.0, -1.5], 2.5 .+ rand(rng, nint - negative)) : curvatures
        mol0 = molecule(T, X0)
        if lindh
            H = Float64.(Geometry.model_hessian(mol0, Val(:lindh_simplified)))
            v = eigen(Symmetric(Q' * H * Q)).vectors[:, 1]
            lead = reshape(Q * v, :, 1)
        end
        K, U = quartic_model(T, X0, curv; lead, negative)
        model = negative == 1 ? QuarticSaddle{T}(K, U[:, 1], T(c), X0) : IndexTwo{T}(K, U, T(c), X0)
        return (; mol0, model, X0, u = U[:, 1], U, Q = T.(Q), K, c = T(c), curvatures = curv)
    end

    @strict_policy (:typestable, :noboxing)
end
