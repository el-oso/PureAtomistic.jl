# The independent oracle of the Hessian tests: central differences of an evaluator's analytic
# gradient (and dipole). Finite differences appear nowhere in `src`.

@testmodule FDHessian begin
    using QuantumEngine.System: Atom, Molecule
    using StaticArrays: SVector
    using StrictMode: @strict_policy

    export fd_hessian, fd_reference, rounding_scale, with_positions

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
        fd_reference(D_h, D_2h, D_4h, δ, h) -> (R, bound)

    The Richardson extrapolate `R = (4D_h − D_2h)/3` of central differences at steps `h`, `2h` and
    `4h`, and the elementwise bound on `|R − H|`: truncation plus rounding.

    Truncation. A central difference is `D_s = H + c₂s² + c₄s⁴ + O(s⁶)`, so `R_h = H − 4c₄h⁴` and
    `R_2h = (4D_2h − D_4h)/3 = H − 64c₄h⁴`; then `R_h − R_2h = 60c₄h⁴` and the remainder of `R_h`,
    `4c₄h⁴`, is `|R_h − R_2h| / 15`.

    Rounding. Each gradient (or dipole) component carries an error of at most `δ`. `D_s` divides a
    difference of two of them by `2s`, an error of at most `δ/s`; `R_h` weights `D_h` by 4/3 and
    `D_2h` by 1/3, so its rounding is at most `(4/3)(δ/h) + (1/3)(δ/2h) = 3δ/(2h)`.

    `δ` is the larger of the run-to-run spread of the evaluation at the SCF tolerance and its
    rounding, [`rounding_scale`](@ref) times `eps`. The truncation term is the leading `h⁴` estimate
    only; `δ > 0` is required (an `ArgumentError` otherwise), so the rounding term also covers the
    `h⁶` remainder.
    """
    function fd_reference(D_h, D_2h, D_4h, δ, h)
        δ > 0 || throw(ArgumentError("fd_reference: the rounding δ must be positive, got $(δ)"))
        R = (4 .* D_h .- D_2h) ./ 3
        R2 = (4 .* D_2h .- D_4h) ./ 3
        return R, abs.(R .- R2) ./ 15 .+ 3δ / (2h)
    end

    """
        rounding_scale(mol, nbf) -> (sG, sμ)

    The rounding bound of one gradient component and of one dipole component, in units of `eps`.
    The gradient is the nuclear-repulsion gradient plus an electronic gradient that cancels it near
    a minimum; each is a sum of `N` atomic contributions no larger than the largest nuclear force
    `max_a Σ_b Z_a Z_b / r_ab²`, each rounded to `eps` relative, so a component is rounded by at most
    `2N` times that force. The dipole is `Σ_a Z_a R_a` minus the electronic `tr(P D_k)`, a sum of
    `nbf²` products over the `nbf` basis functions. A sum of `m` terms rounds by at most `m eps` times
    the sum of their magnitudes; with `m = N + nbf²` for both sums, and the electronic magnitudes
    taken to add up to no more than the nuclear `Σ_a Z_a |R_a|`, a component is rounded by at most
    `2(N + nbf²) Σ_a Z_a |R_a|`.
    """
    function rounding_scale(mol::Molecule{T}, nbf::Integer) where {T}
        atoms = mol.atoms
        n = length(atoms)
        f = zero(T)
        r = zero(T)
        for a in eachindex(atoms)
            s = zero(T)
            for b in eachindex(atoms)
                b == a && continue
                d = atoms[a].position - atoms[b].position
                s += atoms[a].Z * atoms[b].Z / sum(abs2, d)
            end
            f = max(f, s)
            r += atoms[a].Z * sqrt(sum(abs2, atoms[a].position))
        end
        return 2n * f, 2(n + nbf^2) * r
    end

    @strict_policy (:typestable, :noboxing)
    @strict_policy :noalloc only = r"!$"
end
