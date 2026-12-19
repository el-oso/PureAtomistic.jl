# Model evaluators for the optimizer tests of `Geometry`: callables `evaluator(mol) -> (E, G)` with
# an analytic energy and gradient (`G` is `3 × natom`, Ha/bohr), so the optimizers are tested without
# a self-consistent field.

@testmodule GeometryModels begin
    using QuantumEngine.System: Molecule
    using StrictMode: @strict_policy

    export MorsePairs, Harmonic, positions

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

    @strict_policy (:typestable, :noboxing)
end
