# Model evaluators for the tests of `Vibrations`: callables `evaluator(mol) -> (E, G)` or
# `(E, G, μ)` with an analytic energy, gradient (`G` is `3 × natom`, Ha/bohr) and dipole (`μ`, e bohr).
# Each is generic in the number type of the positions, so series of PureTaylor can stand for them.

@testmodule VibrationsModels begin
    using QuantumEngine.System: Molecule
    using StrictMode: @strict_policy

    export PointCharges, MorsePairsAD, Harmonic3N, positions

    """The positions of `mol` as a `3 × natom` matrix of the position type `S`, bohr."""
    function positions(::Type{S}, mol) where {S}
        atoms = mol.atoms
        X = zeros(S, 3, length(atoms))
        for (c, i) in enumerate(eachindex(atoms)), k in 1:3
            X[k, c] = atoms[i].position[k]
        end
        return X
    end

    """
        PointCharges{T}(q; dipole = false)

    The Coulomb energy `Σ_{i<j} q_i q_j / r_ij` of the charges `q`, with its gradient; with
    `dipole = true` the evaluator also returns the dipole `μ = Σ q_i R_i`.
    """
    struct PointCharges{T, D}
        q::Vector{T}
        PointCharges{T, D}(q) where {T, D} = new{T, D}(q)
    end
    PointCharges{T}(q; dipole::Bool = false) where {T} = dipole ? PointCharges{T, true}(q) : PointCharges{T, false}(q)

    function _coulomb(q, mol::Molecule{S}) where {S}
        X = positions(S, mol)
        n = size(X, 2)
        length(q) == n || throw(DimensionMismatch("PointCharges: $(length(q)) charges for $n atoms"))
        E = zero(S)
        G = zeros(S, 3, n)
        for j in 1:n, i in 1:(j - 1)
            d1 = X[1, i] - X[1, j]
            d2 = X[2, i] - X[2, j]
            d3 = X[3, i] - X[3, j]
            r = sqrt(d1 * d1 + d2 * d2 + d3 * d3)
            E += q[i] * q[j] / r
            # d(1/r)/dR_i = −d / r³
            f = q[i] * q[j] / (r * r * r)
            G[1, i] -= f * d1
            G[2, i] -= f * d2
            G[3, i] -= f * d3
            G[1, j] += f * d1
            G[2, j] += f * d2
            G[3, j] += f * d3
        end
        return E, G, X
    end

    function (m::PointCharges{T, false})(mol::Molecule) where {T}
        E, G, _ = _coulomb(m.q, mol)
        return E, G
    end

    function (m::PointCharges{T, true})(mol::Molecule{S}) where {T, S}
        E, G, X = _coulomb(m.q, mol)
        μ = zeros(S, 3)
        for c in axes(X, 2), k in 1:3
            μ[k] += m.q[c] * X[k, c]
        end
        return E, G, μ
    end

    """
        MorsePairsAD{T}(De, a, re)

    The sum over all atom pairs of the Morse potential `De (1 − exp(−a (r − re)))²`, with its gradient.
    """
    struct MorsePairsAD{T}
        De::T
        a::T
        re::T
    end

    function (m::MorsePairsAD)(mol::Molecule{S}) where {S}
        X = positions(S, mol)
        n = size(X, 2)
        E = zero(S)
        G = zeros(S, 3, n)
        for j in 1:n, i in 1:(j - 1)
            d1 = X[1, i] - X[1, j]
            d2 = X[2, i] - X[2, j]
            d3 = X[3, i] - X[3, j]
            r = sqrt(d1 * d1 + d2 * d2 + d3 * d3)
            ex = exp(-m.a * (r - m.re))
            E += m.De * (1 - ex)^2
            # dE/dr = 2 De a (1 − ex) ex
            g = 2 * m.De * m.a * (1 - ex) * ex / r
            G[1, i] += g * d1
            G[2, i] += g * d2
            G[3, i] += g * d3
            G[1, j] -= g * d1
            G[2, j] -= g * d2
            G[3, j] -= g * d3
        end
        return E, G
    end

    """
        Harmonic3N{T}(K, X0)

    The energy `½ δᵀ K δ` with `δ = vec(X − X0)` for the symmetric `3N × 3N` matrix `K` and the
    reference geometry `X0` (`3 × natom`), with its gradient `K δ`.
    """
    struct Harmonic3N{T}
        K::Matrix{T}
        X0::Matrix{T}
    end

    function (h::Harmonic3N)(mol::Molecule{S}) where {S}
        X = positions(S, mol)
        size(X) == size(h.X0) || throw(DimensionMismatch("Harmonic3N: $(size(X)) positions for the reference $(size(h.X0))"))
        n = length(X)
        δ = [X[i] - h.X0[i] for i in 1:n]
        g = zeros(S, n)
        E = zero(S)
        for i in 1:n
            for j in 1:n
                g[i] += h.K[i, j] * δ[j]
            end
            E += δ[i] * g[i]
        end
        return E / 2, reshape(g, size(X))
    end

    @strict_policy (:typestable, :noboxing)
    @strict_policy :noalloc only = r"!$"
end
