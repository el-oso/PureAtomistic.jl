# The Hessian of the self-consistent field evaluators.

"""
    hessian(ev::Evaluator{T}, mol::Molecule; response_tol = 1e-8, dipole::Bool = true) -> HessianResult{T}

The nuclear Hessian of the Hartree–Fock energy of `ev` at `mol` (restricted for a singlet,
unrestricted otherwise), with its energy, gradient and atomic polar tensor, by implicit
differentiation of the converged SCF. The basis set and the method are built on `mol` as `ev(mol)`
builds them, and the SCF runs from the default guess with `ev.options`. With `P` the total density,
`W` the energy-weighted density and `x`, `y` nuclear coordinates,

    H_xy = V_nn^{xy} + tr(P h^{xy}) − tr(W S^{xy}) + E₂^{xy}[P] + Σ_σ [tr(F_σ^x P_σ^y) − tr(S^x W_σ^y)],

where the second derivatives at fixed densities come from `nuclear_repulsion_hessian!`,
`one_electron_hessian_contract!` and `eri_hessian_contract!`, `F_σ^x = h^x + G_σ^x` from
`perturbed_one_electron!` and `fock_derivative!`, and the density and energy-weighted density
derivatives `P_σ^y`, `W_σ^y` from the coupled-perturbed equations of `SCF` solved to the relative
residual `response_tol`. Every derivative of an integral is by automatic differentiation (PureTaylor
centers). A restricted reference has one channel, holding the totals. The returned Hessian is
`(H + Hᵀ)/2`.

With `dipole`, `apt[k, x] = Z_a δ_{k, axis(x)} − tr(P^x D_k) − tr(P D_k^x)` for `x` on atom `a`, the
derivative of the dipole about the origin; otherwise `apt` is `0 × 0`. `hr.residual` and
`hr.iterations` are the largest final relative residual and iteration count of the response solves.

The `3N` perturbations are processed in blocks of the coordinates that fit `ev.memory_limit_bytes`;
the block size changes the time, not the result.

Throws `NotImplemented` for a method other than Hartree–Fock on `PackedJK` or `DirectJK`, and
`SCFNotConverged` when the SCF or the response does not converge.
"""
function hessian(ev::Evaluator{T}, mol::Molecule; response_tol::Real = 1.0e-8, dipole::Bool = true) where {T}
    _check_scf_hessian(ev.method)
    bs = build_basis(mol, ev.basis_name, T)
    method = _method_for(ev.method, mol, ev.aux_basis, T)
    tol = T(response_tol)
    # One branch per reference, so that each call below is concretely typed.
    if mol.multiplicity == 1
        return _converged_hessian(RestrictedReference(), ev, mol, bs, method, tol, dipole)
    else
        return _converged_hessian(UnrestrictedReference(), ev, mol, bs, method, tol, dipole)
    end
end

function _converged_hessian(ref, ev::Evaluator{T}, mol::Molecule, bs::BasisSet{T}, method, tol::T, dipole::Bool) where {T}
    st = SCFState(ref, mol, bs, method; options = ev.options, guess = DefaultGuess())
    # The SCF's workers stop before the Hessian's workspaces start theirs; the response reads only
    # the builder's integrals and matrices.
    scf = try
        resume_scf(st)
    finally
        close(st)
    end
    return _scf_hessian(ev, mol, bs, st.builder, scf, tol, dipole)
end

_check_scf_hessian(::HartreeFock{<:Union{PackedJK, DirectJK}}) = nothing
_check_scf_hessian(m::AbstractMethod) =
    throw(NotImplemented("08-hessian §scf", @msg("vibrations: the SCF Hessian of $(_method_label(m)) is not built; Hartree–Fock on PackedJK or DirectJK is")))
_method_label(m::HartreeFock) = "HartreeFock(" * _jk_label(m.jk) * ")"
_method_label(::AbstractMethod) = "this method"
_jk_label(::RIJ) = "RIJ"
_jk_label(::RIK) = "RIK"
_jk_label(::RIJK) = "RIJK"

function _scf_hessian(ev::Evaluator{T}, mol::Molecule, bs::BasisSet{T}, builder, scf::SCFResult{R, N, T}, tol::T, dipole::Bool) where {T, R, N}
    n3 = 3length(mol.atoms)
    nao = bs.nao
    E, G = _energy_gradient(ev, mol, bs, builder, scf)
    P = _total(scf.density)
    H = zeros(T, n3, n3)
    nuclear_repulsion_hessian!(H, mol)
    one_electron_hessian_contract!(H, HessianWorkspace(bs), bs, mol, P, _weighted_total(scf))
    eng = MDEngine(bs)
    hws = ERIHessianWorkspace(eng; nworkers = ev.nworkers)
    try
        eri_hessian_contract!(H, hws, eng, scf.density; exx = 1)
    finally
        close(hws)
    end
    pws = PerturbedWorkspace(bs, mol; nworkers = ev.nworkers, memory_limit_bytes = ev.memory_limit_bytes)
    b = pws.block
    rws = ResponseWorkspace(scf, builder; nrhs = b, memory_limit_bytes = ev.memory_limit_bytes, nworkers = ev.nworkers)
    apt = dipole ? zeros(T, 3, n3) : zeros(T, 0, 0)
    Dk = dipole ? Integrals.dipole(bs) : ntuple(_ -> zeros(T, 0, 0), 3)
    By, Bx = _PerturbedBlock{T, N}(nao, b), _PerturbedBlock{T, N}(nao, b)
    Py = ntuple(_ -> zeros(T, nao, nao, b), Val(N))
    Wy = ntuple(_ -> zeros(T, nao, nao, b), Val(N))
    worst, its = zero(T), 0
    try
        # Block `ys`: S^y, F^y, then P^y and W^y from the response; the cross terms with F^x and S^x
        # of every block `xs`, recomputed for the blocks other than `ys`.
        for ys in _blocks(n3, b)
            ny = length(ys)
            _perturbed!(By, pws, eng, bs, mol, scf.density, ys)
            Fy, Sy = _leading(By.F, ny), view(By.S, :, :, 1:ny)
            Pv, Wv = _leading(Py, ny), _leading(Wy, ny)
            Q = _ov_buffers(scf, ny)
            response_rhs!(Q, rws, Fy, Sy)
            for q in Q
                q .= .-q
            end
            U = _ov_buffers(scf, ny)
            iters, res = solve_response!(U, rws, Q; tol)
            its, worst = max(its, iters), max(worst, T(res))
            perturbed_density!(Pv, rws, U, Sy)
            energy_weighted_derivative!(Wv, rws, Pv, Fy)
            for xs in _blocks(n3, b)
                Bxs = xs == ys ? By : _perturbed!(Bx, pws, eng, bs, mol, scf.density, xs)
                _add_response!(H, Bxs, xs, Pv, Wv, ys)
            end
            dipole && _add_apt_density!(apt, Pv, Dk, ys)
        end
        dipole && _add_apt_fixed!(apt, zeros(T, 3, nao, nao, b), pws, bs, mol, P)
    finally
        close(rws)
        close(pws)
    end
    return HessianResult{T}(Symmetric((H .+ H') ./ 2), E, G, apt, worst, its, :scf)
end

# One block of perturbed matrices: the overlap derivatives `S`, the core-Hamiltonian derivatives `h`
# and, per spin channel, the Fock derivatives `F` at fixed densities (`h` plus the two-electron part).
struct _PerturbedBlock{T, N}
    S::Array{T, 3}
    h::Array{T, 3}
    F::NTuple{N, Array{T, 3}}
end
_PerturbedBlock{T, N}(nao::Int, b::Int) where {T, N} =
    _PerturbedBlock{T, N}(zeros(T, nao, nao, b), zeros(T, nao, nao, b), ntuple(_ -> zeros(T, nao, nao, b), Val(N)))

_blocks(n::Int, b::Int) = (k:min(k + b - 1, n) for k in 1:b:n)

# The leading `n` slices of each array of a spin tuple.
_leading(A::NTuple{1, Array{T, 3}}, n::Int) where {T} = (view(A[1], :, :, 1:n),)
_leading(A::NTuple{2, Array{T, 3}}, n::Int) where {T} = (view(A[1], :, :, 1:n), view(A[2], :, :, 1:n))

# The occupied–virtual arrays of the response of `nx` perturbations, one per spin channel.
_ov_buffers(scf::SCFResult{R, 1, T}, nx::Int) where {R, T} = (_ov(scf, 1, scf.n_alpha, nx),)
_ov_buffers(scf::SCFResult{R, 2, T}, nx::Int) where {R, T} = (_ov(scf, 1, scf.n_alpha, nx), _ov(scf, 2, scf.n_beta, nx))
_ov(scf::SCFResult{R, N, T}, σ::Int, nocc::Int, nx::Int) where {R, N, T} =
    zeros(T, size(scf.mo_coefficients[σ], 2) - nocc, nocc, nx)

function _perturbed!(B::_PerturbedBlock{T, N}, pws, eng, bs, mol, densities::NTuple{N}, xs::UnitRange{Int}) where {T, N}
    nx = length(xs)
    S, h = view(B.S, :, :, 1:nx), view(B.h, :, :, 1:nx)
    F = _leading(B.F, nx)
    perturbed_one_electron!(S, h, pws, bs, mol; coords = xs)
    fock_derivative!(F, pws, eng, densities; exx = 1, coords = xs)
    # An explicit loop: a broadcast between two views has an unaliasing copy path, an allocation.
    for Fs in F, k in axes(h, 3), j in axes(h, 2), i in axes(h, 1)
        Fs[i, j, k] += h[i, j, k]
    end
    return B
end

# H[x, y] += Σ_σ tr(F_σ^x P_σ^y) − tr(S^x W_σ^y) for x in `xs`, y in `ys`.
function _add_response!(H::Matrix{T}, B::_PerturbedBlock{T, N}, xs, Py::NTuple{N}, Wy::NTuple{N}, ys) where {T, N}
    for (j, y) in enumerate(ys), (i, x) in enumerate(xs)
        s = zero(T)
        for σ in 1:N
            s += _trdot(B.F[σ], i, Py[σ], j) - _trdot(B.S, i, Wy[σ], j)
        end
        H[x, y] += s
    end
    return H
end

# Σ_μν A[μ, ν, i] B[μ, ν, j], which is tr(A_i B_j) for symmetric slices.
function _trdot(A::AbstractArray{T, 3}, i::Int, B::AbstractArray{T, 3}, j::Int) where {T}
    s = zero(T)
    for ν in axes(A, 2), μ in axes(A, 1)
        s += A[μ, ν, i] * B[μ, ν, j]
    end
    return s
end

# apt[k, y] −= tr(P^y D_k), P^y the total over the channels.
function _add_apt_density!(apt::Matrix{T}, Py::NTuple{N}, Dk::NTuple{3}, ys) where {T, N}
    for (j, y) in enumerate(ys), k in 1:3
        D = Dk[k]
        s = zero(T)
        for σ in 1:N, ν in axes(D, 2), μ in axes(D, 1)
            s += Py[σ][μ, ν, j] * D[μ, ν]
        end
        apt[k, y] -= s
    end
    return apt
end

# apt[k, x] += Z_a δ_{k, axis(x)} − tr(P D_k^x), with `Dx` the dipole-derivative buffer of one block.
function _add_apt_fixed!(apt::Matrix{T}, Dx::Array{T, 4}, pws, bs, mol::Molecule, P::Matrix{T}) where {T}
    nao = bs.nao
    b = size(Dx, 4)
    for xs in _blocks(size(apt, 2), b)
        Dv = view(Dx, :, :, :, 1:length(xs)) # noidiom
        dipole_derivative!(Dv, pws, bs; coords = xs)
        for (j, x) in enumerate(xs), k in 1:3
            s = zero(T)
            for ν in 1:nao, μ in 1:nao
                s += P[μ, ν] * Dv[k, μ, ν, j]
            end
            a, ax = divrem(x - 1, 3)
            Z = mol.atoms[firstindex(mol.atoms) + a].Z
            apt[k, x] += (k == ax + 1 ? T(Z) : zero(T)) - s
        end
    end
    return apt
end

_total(D::NTuple{1}) = D[1]
_total(D::NTuple{2}) = D[1] .+ D[2]

# W = Σ_σ Σ_i n_iσ ε_iσ C_iσ C_iσᵀ, the energy-weighted density of the gradient.
function _weighted_total(scf::SCFResult{R, N, T}) where {R, N, T}
    nao = size(scf.density[1], 1)
    W = zeros(T, nao, nao)
    for σ in 1:N
        C, ε, occ = scf.mo_coefficients[σ], scf.mo_energies[σ], scf.occupations[σ]
        for i in eachindex(occ)
            w = occ[i] * ε[i]
            iszero(w) && continue
            for ν in 1:nao, μ in 1:nao
                W[μ, ν] += w * C[μ, i] * C[ν, i]
            end
        end
    end
    return W
end

# The SCF energy and the step-06 gradient (`3 × natom`, Ha/bohr) of the converged run.
function _energy_gradient(ev::Evaluator{T}, mol, bs, builder, scf::SCFResult) where {T}
    gws = GradientWorkspace(mol, bs, builder; nworkers = ev.nworkers, memory_limit_bytes = ev.memory_limit_bytes)
    try
        res = GradientResult{T}(length(mol.atoms))
        gradient!(res, gws, scf)
        return scf.energy, copy(res.total)
    finally
        close(gws)
    end
end

# The Hessian of a solvated energy is not built; an evaluator with the inert solvation model is that of its method.
function hessian(ev::Evaluator{T, <:WithSolvation}, mol::Molecule; response_tol::Real = 1.0e-8, dipole::Bool = true) where {T}
    ev.method.options.model === :none ||
        throw(NotImplemented("11-solvation §Hessian", "the Hessian of a method in a solvent is not built"))
    return hessian(unsolvated(ev), mol; response_tol, dipole)
end
