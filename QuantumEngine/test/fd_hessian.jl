# The independent oracle of the Hessian tests: central differences of an evaluator's analytic
# gradient (and dipole). Finite differences appear nowhere in `src`.

@testmodule FDHessian begin
    using QuantumEngine.System: Atom, Molecule
    using StaticArrays: SVector
    using StrictMode: @strict_policy

    export fd_hessian, fd_bound, with_positions

    """The molecule `mol` with the atom positions replaced by the columns of the `3 × natom` matrix `X`."""
    function with_positions(mol::Molecule{T}, X::AbstractMatrix) where {T}
        atoms = [Atom{T}(a.Z, a.symbol, SVector{3, T}(X[1, c], X[2, c], X[3, c]), a.ghost, a.mass) for (c, a) in enumerate(mol.atoms)]
        return Molecule(atoms; charge = mol.charge, multiplicity = mol.multiplicity, point_charges = mol.point_charges)
    end

    """
        fd_hessian(evaluator, mol; h = 1.0e-3) -> (H, apt)

    The central difference `H[:, j] = (G(X + h e_j) − G(X − h e_j)) / 2h` of the gradient of
    `evaluator(mol) -> (E, G)` or `(E, G, μ)`, with `j` the coordinate `3(a − 1) + k`, and the same
    difference of the dipole as `apt` (`3 × 3N`; `0 × 0` when the evaluator returns none). `H` is
    not symmetrized.
    """
    function fd_hessian(evaluator, mol::Molecule{T}; h = 1.0e-3) where {T}
        X0 = T[mol.atoms[c].position[k] for k in 1:3, c in eachindex(mol.atoms)]
        n = length(X0)
        H = zeros(T, n, n)
        apt = zeros(T, 0, 0)
        for j in 1:n
            r = ntuple(2) do s
                X = copy(X0)
                X[j] += (s == 1 ? h : -h)
                evaluator(with_positions(mol, X))
            end
            H[:, j] = (vec(r[1][2]) - vec(r[2][2])) / (2h)
            if length(r[1]) >= 3
                size(apt, 1) == 0 && (apt = zeros(T, length(r[1][3]), n))
                apt[:, j] = (r[1][3] - r[2][3]) / (2h)
            end
        end
        return H, apt
    end

    """
        fd_bound(H_h, H_2h, δG, h)

    The elementwise bound on `|H_h − H|` for the central differences `H_h` and `H_2h` at steps `h`
    and `2h`: twice the sum of the truncation estimate `|H_2h − H_h| / 3` and the noise term `δG / h`,
    with `δG` the run-to-run spread of the gradient. The estimate is the leading `O(h²)` term of the
    error from the Richardson pair; the factor 2 covers the `O(h⁴)` remainder it omits.
    """
    fd_bound(H_h, H_2h, δG, h) = 2 .* (abs.(H_2h .- H_h) ./ 3 .+ δG / h)

    @strict_policy (:typestable, :noboxing)
    @strict_policy :noalloc only = r"!$"
end
