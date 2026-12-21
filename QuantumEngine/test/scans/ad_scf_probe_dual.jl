# The restricted Hartree–Fock nuclear Hessian by forward-mode differentiation through the SCF
# iterations (route A of the AD-through-SCF probe). The nuclear coordinates are first-order Taylor
# numbers in `chunk` variables at a time; the SCF runs on them, from the converged Float64 density,
# until the values meet the SCF tolerances and the first-order parts of the density change by less
# than `response_tol` between iterations. The first-order parts of the converged density and Fock
# matrix are the density derivative P^x and the total Fock derivative F^(x) = F^x + G[P^x], which
# take the place of the coupled-perturbed solve of route B (`ad_scf_probe_b.jl`) in
#
#     H_xy = V_nn^{xy} + tr(P h^{xy}) − tr(W S^{xy}) + E_2e^{xy}[P] + tr(F^x P^y) − tr(S^x W^y),
#     W^y = ½ (P^y F P + P F^(y) P + P F P^y),
#
# with the fixed-density terms of route B, and in the polar tensor
# ∂μ_k/∂x = Z_a δ_{k,axis(x)} − tr(P^x D_k) − tr(P D_k^x).
module ADSCFProbeDual

using LinearAlgebra: dot
using StaticArrays: SVector
using PureTaylor: Taylor, coefficient, value
using QuantumEngine.System: Atom, Molecule
using QuantumEngine.Basis: build_basis
using QuantumEngine.Integrals: dipole
using QuantumEngine.SCF: SCFOptions, SCFState, scf_step!, run_scf, HartreeFock, PackedJK, RestrictedReference, DensityGuess
using StrictMode: @strict_policy

include("ad_scf_probe_b.jl")
using .ADSCFProbeB: nuclear_hessian, one_electron_hessian, eri_hessian, one_electron_first, fock_derivative_2e, dipole_derivative_term

const MOL = Molecule{Float64, Vector{Atom{Float64}}}
const BASIS = "sto-3g"
"The default chunk: the nine coordinates of a triatomic in one Taylor number."
const CHUNK = Val(9)

# The first-order Taylor type in `C` variables.
taylor_type(::Val{C}) where {C} = Taylor{C, 1, (1 << C) - 1, Float64, C + 1}

# `x` as a Taylor number of type `S` whose first-order part is variable `j` (none for `j == 0`).
seeded(::Type{S}, x::Float64, j::Int) where {N, K, M, L, S <: Taylor{N, K, M, Float64, L}} =
    S(ntuple(i -> i == 1 ? x : (i == j + 1 ? 1.0 : 0.0), Val(L)))

# The variable of coordinate `g` in a run on the coordinates `coords`, 0 outside them.
variable_of(g::Int, coords::UnitRange{Int}) = g in coords ? g - first(coords) + 1 : 0

# `mol` with Taylor positions of type `S`: coordinate `3(a − 1) + k` in `coords` is a variable, the
# others are constants.
function taylor_molecule(mol::MOL, ::Type{S}, coords::UnitRange{Int}) where {S}
    atoms = Atom{S}[]
    for (a, at) in pairs(mol.atoms)
        p = SVector{3, S}(ntuple(k -> seeded(S, at.position[k], variable_of(3(a - 1) + k, coords)), Val(3)))
        push!(atoms, Atom{S}(at.Z, at.symbol, p, at.ghost, S(at.mass)))
    end
    return Molecule(atoms; charge = mol.charge, multiplicity = mol.multiplicity)
end

"""
    first_order!(D, A)

`D[:, :, j] = ∂A/∂(variable j)` for every variable `j` of the first-order Taylor matrix `A`.
"""
function first_order!(D::Array{Float64, 3}, A::Matrix{S}) where {N, K, M, L, S <: Taylor{N, K, M, Float64, L}}
    for j in 1:N, I in CartesianIndices(A)
        D[I[1], I[2], j] = coefficient(A[I], ntuple(m -> Int(m == j), Val(N)))
    end
    return D
end

"""
    dual_scf(mol, S, coords, guess, response_tol, options) -> (P, F, Px, Fx, iterations)

The SCF of `mol` (RHF/STO-3G, packed J/K) on Taylor positions of type `S` in the coordinates
`coords`, from `guess`, until `|ΔE|`, the commutator norm and `max|ΔP|` of the values are below the
tolerances of `options` and the first-order parts of the density change by less than
`response_tol` (largest entry) between iterations. Returns the values of the density and Fock
matrix and their first-order parts (`nao × nao × N`, `N` the variables of `S`).
"""
function dual_scf(
        mol::MOL, ::Type{S}, coords::UnitRange{Int}, guess::DensityGuess{1, Float64}, response_tol::Float64, options::SCFOptions{S},
    ) where {N, K, M, L, S <: Taylor{N, K, M, Float64, L}}
    ms = taylor_molecule(mol, S, coords)
    bs = build_basis(ms, BASIS, S)
    st = SCFState(RestrictedReference(), ms, bs, HartreeFock(PackedJK()); options, guess)
    n = bs.nao
    Px, Pold, Fx = zeros(n, n, N), zeros(n, n, N), zeros(n, n, N)
    iterations = 0
    try
        for it in 1:options.max_iterations
            rec = scf_step!(st)
            first_order!(Px, st.P[1])
            δ = it == 1 ? Inf : maximum(abs, Px .- Pold)
            copyto!(Pold, Px)
            if abs(value(rec.dE)) < value(options.energy_tol) && value(rec.commutator) < value(options.commutator_tol) &&
                    value(rec.dP) < value(options.density_tol) && δ < response_tol
                iterations = it
                break
            end
        end
        iterations > 0 || error("probe dual: the SCF on Taylor positions did not converge in $(options.max_iterations) iterations")
        first_order!(Fx, st.F[1])
        return (value.(st.P[1]), value.(st.F[1]), Px, Fx, iterations)
    finally
        close(st)
    end
end

"""
    probe_hessian_dual(mol, Val(chunk), response_tol) -> (; H, apt, iterations, asym, parts)
    probe_hessian_dual(mol; chunk = Val(9), response_tol = 1e-8)

The RHF/STO-3G Hessian (`3N × 3N`, before symmetrization) and polar tensor (`3 × 3N`) of `mol`
from the SCF on Taylor positions in `chunk` coordinates at a time (`cld(3N, chunk)` runs, the last
with its unused variables unseeded), each started from the converged Float64 density at the 1e-10
mapping; `iterations` the largest iteration count of the runs, `asym` the largest `|H − Hᵀ|`,
`parts` the seconds of: the Float64 reference SCF, the runs on Taylor positions, the fixed-density
terms (nuclear, one-electron, two-electron, first-order `S^x`, `h^x`, `G^x[P]`), and the assembly
with the polar tensor.
"""
function probe_hessian_dual(mol::MOL, ::Val{C}, response_tol::Float64) where {C}
    na = length(mol.atoms)
    N = 3na
    t = zeros(4)
    bs = build_basis(mol, BASIS)
    n = bs.nao
    t[1] = @elapsed r = run_scf(RestrictedReference(), mol, bs, HartreeFock(PackedJK()); options = SCFOptions(; energy_tol = 1.0e-10))
    guess = DensityGuess((r.density[1],), (r.mo_coefficients[1],), (r.occupations[1],))
    S = taylor_type(Val(C))
    options = SCFOptions{S}(; energy_tol = 1.0e-10, commutator_tol = 1.0e-8, density_tol = 1.0e-9, max_iterations = 200)
    P, F = zeros(n, n), zeros(n, n)
    Px, Fx = zeros(n, n, N), zeros(n, n, N)
    its = 0
    t[2] = @elapsed for lo in 1:C:N
        coords = lo:min(lo + C - 1, N)
        Pv, Fv, Pc, Fc, k = dual_scf(mol, S, coords, guess, response_tol, options)
        P .= Pv
        F .= Fv
        for (j, g) in enumerate(coords)
            Px[:, :, g] .= view(Pc, :, :, j)
            Fx[:, :, g] .= view(Fc, :, :, j)
        end
        its = max(its, k)
    end
    W = 0.5 .* (P * F * P)
    H = zeros(N, N)
    Sx, Fx0 = zeros(n, n, N), zeros(n, n, N)
    t[3] = @elapsed begin
        H .= nuclear_hessian(mol) .+ one_electron_hessian(bs, mol, P, W) .+ eri_hessian(bs, P, na)
        S1, h1 = one_electron_first(bs, mol)
        Sx .= S1
        Fx0 .= h1 .+ fock_derivative_2e(bs, P, na)
    end
    apt = zeros(3, N)
    Wx = zeros(n, n, N)
    t[4] = @elapsed begin
        for y in 1:N
            Py = Px[:, :, y]
            Wx[:, :, y] .= 0.5 .* (Py * F * P .+ P * Fx[:, :, y] * P .+ P * F * Py)
        end
        for y in 1:N, x in 1:N
            H[x, y] += dot(view(Fx0, :, :, x), view(Px, :, :, y)) - dot(view(Sx, :, :, x), view(Wx, :, :, y))
        end
        Dk = dipole(bs)
        for x in 1:N, k in 1:3
            a = (x - 1) ÷ 3 + 1
            apt[k, x] = (k == (x - 1) % 3 + 1 ? mol.atoms[a].Z : 0) - dot(view(Px, :, :, x), Dk[k])
        end
        apt .-= dipole_derivative_term(bs, P, na)
    end
    asym = maximum(abs, H .- H')
    return (; H, apt, iterations = its, asym, parts = t)
end

probe_hessian_dual(mol::MOL; chunk::Val{C} = CHUNK, response_tol::Float64 = 1.0e-8) where {C} = probe_hessian_dual(mol, chunk, response_tol)

@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
