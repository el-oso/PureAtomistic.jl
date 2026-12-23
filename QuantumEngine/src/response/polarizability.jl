# The static dipole polarizability from the coupled-perturbed equations of a uniform electric field.
#
# In a field E the core Hamiltonian is h + Σ_i E_i D_i, D_i = ⟨μ|r_i|ν⟩, so per spin the orbital response of
# component i solves (A + B) U^i = −C_vᵀ D_i C_o, the basis does not move (no overlap derivative), and
#
#     P^i_σ = C_v U^i C_oᵀ + h.c.,   F^i_σ = D_i + G_σ[P^i],   α_ij = ∂μ_i/∂E_j = −Σ_σ tr(P^j_σ D_i).

"""
    FieldResponse{T, N}

The first-order response of a converged result to a uniform electric field along x, y and z
([`cphf_electric`](@ref)), one array per spin whose third index is the field component: the orbital response
`U` (`n_v × n_o × 3`, the virtual and occupied orbitals in the order of `scf.mo_coefficients`), the density `P` and the Fock matrix `F` (`nao × nao × 3`);
with the number of `iterations` and the largest relative `residual` of the solve. The field `E` enters the Hamiltonian as `+E · r` for the electrons, `D_i = ⟨μ|r_i|ν⟩`:

- `P^i = g (C_v U^i C_oᵀ + h.c.)`, `g = 2` for a restricted result, whose density is the total one, and 1 per spin otherwise;
- `F^i = D_i + G[P^i]`, the first-order Fock matrix of one spin (the same for both of a restricted result).
"""
struct FieldResponse{T <: AbstractFloat, N}
    U::NTuple{N, Array{T, 3}}
    P::NTuple{N, Array{T, 3}}
    F::NTuple{N, Array{T, 3}}
    iterations::Int
    residual::T
end

"""
    cphf_electric(scf::SCFResult{R, N, T}, builder, mol, bs::BasisSet{T}; tol = max(1e-8, √eps(T)/2), maxiter = 50,
                  nworkers = 1, memory_limit_bytes = 2^31) -> FieldResponse{T, N}

The response of the converged Hartree–Fock or Kohn–Sham result `scf` of `mol` to a uniform electric field, from the
coupled-perturbed equations solved to the relative residual `tol` for the three components together
([`solve_response!`](@ref QuantumEngine.SCF.solve_response!)). `builder` is the Fock builder of the run (closed before when it is
threaded). For a result in a solvent the reaction field follows the density, and the response is that of the molecule in the solvent.
`memory_limit_bytes` counts the kernel that a Kohn–Sham result keeps at the grid points; the rest of its kernel workspace and nine to fifteen matrices of the density's size are held beside it.
Throws `NotImplemented` for a double hybrid, whose PT2 term the response does not hold, the errors of [`ResponseOperator`](@ref) and of `solve_response!`: `SCFNotConverged` when the solve stops at
`maxiter`, a `NumericalError` when the result is not a minimum.
"""
function cphf_electric(
        scf::SCFResult{R, N, T}, builder::AbstractFockBuilder{T}, mol::Molecule, bs::BasisSet{T}; tol::Real = max(T(1.0e-8), sqrt(eps(T)) / 2),
        maxiter::Int = 50, nworkers::Int = 1, memory_limit_bytes::Int = 2^31,
    ) where {R, N, T}
    op = ResponseOperator(scf, builder, mol, bs; nmax = 3, nworkers, memory_limit_bytes)
    try
        return _field_response(op.rws, dipole(bs), tol, maxiter)
    finally
        close(op)
    end
end

# The response to the field on the workspace `rws` with room for three right-hand sides.
function _field_response(rws::ResponseWorkspace{T, N}, D::NTuple{3, Matrix{T}}, tol::Real, maxiter::Int) where {T, N}
    n = size(D[1], 1)
    Q = ntuple(σ -> zeros(T, size(rws.v.Cv[σ], 2), size(rws.v.Co[σ], 2), 3), Val(N))
    for σ in 1:N, i in 1:3
        Q[σ][:, :, i] = .-(transpose(rws.v.Cv[σ]) * D[i] * rws.v.Co[σ])
    end
    U, P, F = map(zero, Q), ntuple(_ -> zeros(T, n, n, 3), Val(N)), ntuple(_ -> zeros(T, n, n, 3), Val(N))
    iterations, residual = solve_response!(U, rws, Q; tol, maxiter)
    perturbed_density!(P, rws, U, zeros(T, n, n, 3))
    response_apply!(F, rws, P)
    for σ in 1:N, i in 1:3
        view(F[σ], :, :, i) .+= D[i]
    end
    return FieldResponse{T, N}(U, P, F, iterations, residual)
end

# `α_ij = −Σ_σ tr(P^j_σ D_i)`, symmetric up to the residual of the solve.
_polarizability(fr::FieldResponse{T, N}, D::NTuple{3, Matrix{T}}) where {T, N} =
    SMatrix{3, 3, T, 9}(ntuple(k -> -sum(σ -> dot(D[mod1(k, 3)], view(fr.P[σ], :, :, cld(k, 3))), 1:N), Val(9)))

"""
    polarizability(scf::SCFResult{R, N, T}, builder, mol, bs::BasisSet{T}; kw...) -> SMatrix{3, 3, T}
    polarizability(ev::Evaluator{T}, mol; tol = max(1e-8, √eps(T)/2), maxiter = 50) -> SMatrix{3, 3, T}

The static dipole polarizability `α_ij = ∂μ_i/∂E_j` (a₀³) of the converged result `scf` of `mol`, from the response of
[`cphf_electric`](@ref), whose keywords it takes; the matrix returned is `(α + αᵀ)/2`. Its error is of first order in the relative residual
`tol` of the solve. The second form runs the self-consistent field
of the evaluator `ev` at `mol`, with the reference, the first guess, the options, workers and
memory limit of `ev` ([`run_workers`](@ref QuantumEngine.SCF.run_workers)). Throws the errors of `cphf_electric` and of the run; a method, a smearing or a fitted
exchange that the response does not take is refused before the self-consistent field.
"""
function polarizability(scf::SCFResult{R, N, T}, builder::AbstractFockBuilder{T}, mol::Molecule, bs::BasisSet{T}; kw...) where {R, N, T}
    α = _polarizability(cphf_electric(scf, builder, mol, bs; kw...), dipole(bs))
    return (α + transpose(α)) / 2
end

function polarizability(ev::Evaluator{T}, mol::Molecule; tol::Real = max(T(1.0e-8), sqrt(eps(T)) / 2), maxiter::Int = 50) where {T}
    bs = build_basis(mol, ev.basis, T)
    method = _method_for(ev.method, mol, ev.aux, T)
    limited = _with_workers(ev, run_workers(method, bs, ev.nworkers))
    # One branch per reference, so that each call below is concretely typed.
    _runs_unrestricted(ev, mol) && return _run_polarizability(UnrestrictedReference(), limited, method, mol, bs, tol, maxiter)
    return _run_polarizability(RestrictedReference(), limited, method, mol, bs, tol, maxiter)
end

function _run_polarizability(ref, ev::Evaluator, method, mol::Molecule, bs::BasisSet, tol::Real, maxiter::Int)
    scf, builder = _converged_run(ref, ev, method, mol, bs)
    return polarizability(scf, builder, mol, bs; tol, maxiter, nworkers = ev.nworkers, memory_limit_bytes = ev.memory_limit_bytes)
end
