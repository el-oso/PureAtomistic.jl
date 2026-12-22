# The Hessian of the self-consistent field evaluators.

"""
    hessian(ev::Evaluator{T}, mol::Molecule; response_tol = 1e-8, response_maxiter = 50, dipole::Bool = true) -> HessianResult{T}

The nuclear Hessian of the Hartree–Fock or Kohn–Sham energy of `ev` at `mol` (unrestricted for
an open shell and where `ev` asks for it, restricted otherwise), in a solvent for a [`WithSolvation`](@ref QuantumEngine.SCF.WithSolvation)
method, with its energy, gradient and atomic polar tensor, by implicit
differentiation of the converged SCF. The basis set and the method are built on `mol` as `ev(mol)`
builds them, and the SCF runs from the default guess with `ev.options`. With `P` the total density,
`W` the energy-weighted density and `x`, `y` nuclear coordinates,

    H_xy = V_nn^{xy} + tr(P h^{xy}) − tr(W S^{xy}) + E₂^{xy}[P] + Σ_σ [tr(F_σ^x P_σ^y) − tr(S^x W_σ^y)],

where the second derivatives at fixed densities come from `nuclear_repulsion_hessian!`,
`one_electron_hessian_contract!`, `eri_hessian_contract!` (with the exact-exchange fraction of the
method; `ri_hessian_contract!` for the density-fitted J or K of `RIJ`, `RIK` and `RIJK`) and, for Kohn–Sham,
`xc_hessian_fixed!` on the SCF's grid, `F_σ^x = h^x + G_σ^x + V_xc,σ^x`
from `perturbed_one_electron!`, `fock_derivative!` and `xc_potential_derivative!`, and the density and energy-weighted density
derivatives `P_σ^y`, `W_σ^y` from the coupled-perturbed equations of `SCF` solved to the relative
residual `response_tol`, in at most `response_maxiter` iterations. Every derivative of an integral is by automatic differentiation (PureTaylor
centers). A restricted reference has one channel, holding the totals. The returned Hessian is
`(H + Hᵀ)/2`.

A solvent adds [`solvation_hessian!`](@ref QuantumEngine.Solvation.solvation_hessian!) to the terms at fixed
densities, [`solvation_fock_derivative!`](@ref QuantumEngine.Solvation.solvation_fock_derivative!) to every `F_σ^x`,
and the response of its surface charges to the coupled-perturbed equations. In a hard cavity the set of surface
points is held fixed.

With `dipole`, `apt[k, x] = Z_a δ_{k, axis(x)} − tr(P^x D_k) − tr(P D_k^x)` for `x` on atom `a`, the
derivative of the dipole of the solute about the origin, without that of the surface charges; otherwise `apt` is `0 × 0`. `hr.residual` and
`hr.iterations` are the largest final relative residual and iteration count of the response solves.

The `3N` perturbations are processed in blocks of `b` coordinates, `b` the block of
`PerturbedWorkspace`: the largest with `b (7 + 3 w) nao²` values within
`ev.memory_limit_bytes`. The response takes the `b` perturbations in sub-blocks that fit the same
limit on its own (`ResponseWorkspace`), and the Hessian holds `P^y`, `W^y` and two sets of perturbed
matrices of `b` coordinates, at most `(4 + 6N) b nao²` values with `N` spin channels; so the peak is
up to about three times `ev.memory_limit_bytes`. The block size changes the time, not the result.
A solvent with `n` surface points adds its integrals, kept when they fit the same limit and else computed in
passes of as many densities as fit it, and `n² + 9N n` values.

The exchange-correlation kernel, the perturbed matrices and the response are used in turn but held
open together, with the point integrals of a solvent when those are not kept, and each worker pool
keeps its threads while open; so the workers of the call ([`run_workers`](@ref QuantumEngine.SCF.run_workers), at most
`ev.nworkers`) are split between them (`w` above being the perturbed
matrices' share), and together they hold one thread fewer than there are workers, besides the calling one.

The dispersion of `ev` adds its own second derivatives ([`dispersion_hessian!`](@ref QuantumEngine.Dispersion.dispersion_hessian!)).

The atoms are counted from 1 in their order, whatever the axes of `mol.atoms`, in every returned array.

Throws, before the SCF, `NotImplemented` for a method other than Hartree–Fock or Kohn–Sham, for a density-fitted
one in a solvent and for a functional with a PT2 term (a double hybrid), and an `ArgumentError` for a ghost atom, for smeared occupations and for a density-fitted
method whose three-center integrals exceed `ev.memory_limit_bytes`; and `SCFNotConverged` when the SCF or the response does not converge.
"""
function hessian(ev::Evaluator{T}, mol::Molecule; response_tol::Real = 1.0e-8, response_maxiter::Int = 50, dipole::Bool = true) where {T}
    H, E, G, apt, worst, its = _hessian_parts(ev, _vector_atoms(mol), response_tol, response_maxiter, dipole)
    return HessianResult{T}(Symmetric((H .+ H') ./ 2), E, G, apt, worst, its, :scf)
end

# `mol` with its atoms in a `Vector`, in their order: the gradient and the integral derivatives count atoms from 1.
_vector_atoms(mol::Molecule{T, Vector{Atom{T}}}) where {T} = mol
_vector_atoms(mol::Molecule) = Molecule(collect(mol.atoms); mol.charge, mol.multiplicity, mol.point_charges)

# The Hessian before symmetrization, with the energy, gradient, polar tensor, response residual
# and iteration count.
function _hessian_parts(limited::Evaluator{T}, mol::Molecule, response_tol::Real, response_maxiter::Int, dipole::Bool) where {T}
    _check_scf_hessian(limited, mol)
    bs = build_basis(mol, limited.basis, T)
    method = _method_for(limited.method, mol, limited.aux, T)
    ev = _with_workers(limited, run_workers(method, bs, limited.nworkers))
    tol = T(response_tol)
    # One branch per reference, so that each call below is concretely typed.
    if _runs_unrestricted(ev, mol)
        return _converged_hessian(UnrestrictedReference(), ev, mol, bs, method, tol, response_maxiter, dipole)
    else
        return _converged_hessian(RestrictedReference(), ev, mol, bs, method, tol, response_maxiter, dipole)
    end
end

function _converged_hessian(ref, ev::Evaluator{T}, mol::Molecule, bs::BasisSet{T}, method, tol::T, maxiter::Int, dipole::Bool) where {T}
    st = SCFState(ref, mol, bs, method; options = ev.options, guess = _first_guess(ev, ref))
    # The SCF's workers stop before the Hessian's workspaces start theirs; the response reads only
    # the builder's integrals and matrices.
    scf = try
        _check_fitted(_jk_builder(st.builder))
        resume_scf(st)
    finally
        close(st)
    end
    return _scf_hessian(ev, mol, bs, st.builder, scf, tol, maxiter, dipole)
end

const _FittedJK = Union{RIJ, RIJK, RIK}
_check_scf_hessian(::HartreeFock) = nothing
function _check_scf_hessian(m::WithSolvation)
    m.method isa Union{HartreeFock{<:_FittedJK}, KohnSham{<:XCSpec, <:_FittedJK}, KohnShamWord{<:_FittedJK}} && throw(
        NotImplemented("11-solvation §Hessian", "vibrations: the SCF Hessian of a density-fitted method in a solvent is not built")
    )
    return _check_scf_hessian(m.method)
end
function _check_scf_hessian(m::KohnSham)
    c = pt2(m.spec)
    (iszero(c[1]) && iszero(c[2])) || throw(
        NotImplemented("10 §10b double-hybrid Hessian", @msg("vibrations: the functional $(m.spec.name) has a PT2 term; the double-hybrid Hessian is not built"))
    )
    return nothing
end
function _check_scf_hessian(m::KohnShamWord)
    c = SCF._word_pt2(KOHN_SHAM_WORDS, m.word, 1)
    (iszero(c[1]) && iszero(c[2])) || throw(
        NotImplemented("10 §10b double-hybrid Hessian", @msg("vibrations: the functional $(SCF._word_name(KOHN_SHAM_WORDS, m.word, 1)) has a PT2 term; the double-hybrid Hessian is not built"))
    )
    return nothing
end
_check_scf_hessian(::AbstractMethod) = throw(
    NotImplemented("08-hessian §scf", "vibrations: the SCF Hessian of this method is not built; those of Hartree–Fock and Kohn–Sham are")
)

# Whether the method and its SCF give a Hessian at `mol`, checked before any of it runs.
function _check_scf_hessian(ev::Evaluator, mol::Molecule)
    _check_scf_hessian(ev.method)
    ev.options.smearing === :none ||
        throw(ArgumentError(@msg("vibrations: the Hessian needs whole occupations, the SCF options ask for the smearing $(string(ev.options.smearing))")))
    isempty(ev.dispersion) || check_elements(mol)
    return _check_no_ghosts(mol)
end

function _scf_hessian(ev::Evaluator{T}, mol::Molecule, bs::BasisSet{T}, builder, scf::SCFResult{R, N, T}, tol::T, maxiter::Int, dipole::Bool) where {T, R, N}
    n3 = 3length(mol.atoms)
    E, G = _energy_gradient(ev, mol, bs, builder, scf)
    P = _total(scf.density)
    H = zeros(T, n3, n3)
    nuclear_repulsion_hessian!(H, mol)
    foreach(d3 -> dispersion_hessian!(H, D3Workspace{T}(mol; hessian = true), d3, mol), ev.dispersion)
    one_electron_hessian_contract!(H, HessianWorkspace(bs), bs, mol, P, _weighted_total(scf))
    ax = exact_exchange(builder)
    eng = MDEngine(bs)
    jk = _jk_builder(builder)
    cj, cx = _exact_share(jk, ax)
    if !(iszero(cj) && iszero(cx))
        hws = ERIHessianWorkspace(eng; nworkers = min(ev.nworkers, Integrals._HESS_CHUNKS))
        try
            eri_hessian_contract!(H, hws, eng, scf.density; coulomb = cj, exx = cx)
        finally
            close(hws)
        end
    end
    _add_fitted_hessian!(H, jk, _fitted_buffers(jk, scf, ev.memory_limit_bytes), ax)
    continuum, wc = _response_continuum(builder, n3, ev.nworkers, ev.memory_limit_bytes)
    try
        return _response_hessian(H, ev, mol, bs, continuum, scf, eng, tol, maxiter, dipole, E, G, ev.nworkers + 1 - wc)
    finally
        _close_continuum(continuum)
    end
end

# The builder of the J and K matrices inside a Fock builder.
_jk_builder(b::Union{HFBuilder, RIBuilder}) = b
_jk_builder(b::KSBuilder) = b.hf
_jk_builder(b::SolvationBuilder) = _jk_builder(b.inner)

# The factors `(c_J, c_K)` of the four-center Coulomb and exchange terms of a J/K path with the exact-exchange
# fraction `ax`; the density-fitted terms take the rest, `(1 − c_J, ax − c_K)`.
_exact_share(::HFBuilder, ax::T) where {T} = (one(T), ax)
_exact_share(::RIBuilder{<:Any, <:RIJ}, ax::T) where {T} = (zero(T), ax)
_exact_share(::RIBuilder{<:Any, <:RIK}, ax::T) where {T} = (one(T), zero(T))
_exact_share(::RIBuilder{<:Any, <:RIJK}, ax::T) where {T} = (zero(T), zero(T))

# The derivatives of the fitted integrals read the packed three-center integrals.
_check_fitted(::HFBuilder) = nothing
_check_fitted(b::RIBuilder) = b.ctx.in_core ? nothing : throw(
        ArgumentError("vibrations: the Hessian with density fitting needs the three-center integrals in memory; raise memory_limit_bytes")
    )

# The occupied orbitals and the workspace of the density-fitted part of the two-electron term at fixed densities, `nothing`
# for a path without fitting.
_fitted_buffers(::HFBuilder, scf, memory_limit_bytes::Int) = nothing
function _fitted_buffers(jk::RIBuilder, scf::SCFResult, memory_limit_bytes::Int)
    Co = map((C, occ) -> C[:, findall(>(0), occ)], scf.mo_coefficients, scf.occupations)
    return Co, RIHessianWorkspace(jk.ctx, maximum(C -> size(C, 2), Co); memory_limit_bytes)
end

# That part, `(1 − c_J, ax − c_K)` of the fitted Coulomb and exchange terms.
_add_fitted_hessian!(H, ::HFBuilder, ::Nothing, ax) = H
function _add_fitted_hessian!(H::Matrix{T}, jk::RIBuilder{T}, (Co, ws)::Tuple, ax::T) where {T}
    cj, cx = _exact_share(jk, ax)
    fj, fx = one(T) - cj, ax - cx
    (iszero(fj) && iszero(fx)) && return H
    return ri_hessian_contract!(H, jk.ctx, ws, Co; coulomb = fj, exx = fx)
end

# `F_σ^x = G_σ^x` at fixed densities, the four-center and the density-fitted parts; `V` is scratch for a path with both.
function _two_electron_derivative!(F, V, pws, eng, ::HFBuilder, densities, xs, ax)
    fock_derivative!(F, pws, eng, densities; exx = ax, coords = xs)
    return F
end
function _two_electron_derivative!(F, V, pws, eng, jk::RIBuilder{T}, densities, xs, ax::T) where {T}
    cj, cx = _exact_share(jk, ax)
    fock_derivative!(F, pws, jk.ctx, densities; coulomb = one(T) - cj, exx = ax - cx, coords = xs)
    (iszero(cj) && iszero(cx)) && return F
    Vx = _leading(V, length(xs))
    fock_derivative!(Vx, pws, eng, densities; coulomb = cj, exx = cx, coords = xs)
    _add_slices!(F, Vx)
    return F
end
_ri_context(::HFBuilder) = nothing
_ri_context(b::RIBuilder) = b.ctx

# The Hessian: `fixed`, its other terms at fixed densities, and those of the solvent, of the exchange-correlation
# functional and of the response. The pools it holds open together keep `nworkers − 1` threads.
function _response_hessian(
        fixed::Matrix{T}, ev::Evaluator{T}, mol::Molecule, bs::BasisSet{T}, builder, scf::SCFResult{R, N, T}, eng, tol::T, maxiter::Int, dipole::Bool,
        E, G, nworkers::Int
    ) where {T, R, N}
    H = copy(fixed)
    n3 = size(H, 1)
    nao = bs.nao
    P = _total(scf.density)
    ax = exact_exchange(builder)
    jk = _jk_builder(builder)
    solvent = _solvation_derivatives(builder, P, min(nworkers, Integrals._HESS_CHUNKS))
    for sd in solvent
        try
            solvation_hessian!(H, sd, bs, P)
        finally
            close(sd)
        end
    end
    src = _xc_second_source(builder)
    wx, wp, wr = _hessian_workers(nworkers, src)
    xc = _xc_second(src, bs, mol, wx)
    return try
        _add_xc_fixed!(H, xc, scf.density)
        pws = PerturbedWorkspace(bs, mol; nworkers = wp, memory_limit_bytes = ev.memory_limit_bytes, ri = _ri_context(jk))
        b = pws.block
        rws = try
            ResponseWorkspace(scf, builder; nrhs = b, memory_limit_bytes = ev.memory_limit_bytes, nworkers = wr, xc)
        catch
            close(pws)
            rethrow()
        end
        try
            apt = dipole ? zeros(T, 3, n3) : zeros(T, 0, 0)
            Dk = dipole ? Integrals.dipole(bs) : ntuple(_ -> zeros(T, 0, 0), 3)
            nv = isnothing(xc) && jk isa HFBuilder ? 0 : nao
            By, Bx = _PerturbedBlock{T, N}(nao, b, nv), _PerturbedBlock{T, N}(nao, b, nv)
            Py = ntuple(_ -> zeros(T, nao, nao, b), Val(N))
            Wy = ntuple(_ -> zeros(T, nao, nao, b), Val(N))
            worst, its = zero(T), 0
            # Block `ys`: S^y, F^y, then P^y and W^y from the response; the cross terms with F^x and S^x
            # of every block `xs`, recomputed for the blocks other than `ys`.
            for ys in _blocks(n3, b)
                ny = length(ys)
                _perturbed!(By, pws, eng, jk, bs, mol, scf.density, ys, ax, xc, solvent)
                Fy, Sy = _leading(By.F, ny), view(By.S, :, :, 1:ny)
                Pv, Wv = _leading(Py, ny), _leading(Wy, ny)
                Q = _ov_buffers(scf, ny)
                response_rhs!(Q, rws, Fy, Sy)
                for q in Q
                    q .= .-q
                end
                U = _ov_buffers(scf, ny)
                iters, res = _solve_response(U, rws, Q, tol, maxiter)
                its, worst = max(its, iters), max(worst, T(res))
                perturbed_density!(Pv, rws, U, Sy)
                energy_weighted_derivative!(Wv, rws, Pv, Fy)
                for xs in _blocks(n3, b)
                    Bxs = xs == ys ? By : _perturbed!(Bx, pws, eng, jk, bs, mol, scf.density, xs, ax, xc, solvent)
                    _add_response!(H, Bxs, xs, Pv, Wv, ys)
                end
                dipole && _add_apt_density!(apt, Pv, Dk, ys)
            end
            dipole && _add_apt_fixed!(apt, zeros(T, 3, nao, nao, b), pws, bs, mol, P)
            return H, E, G, apt, worst, its
        finally
            close(rws)
            close(pws)
        end
    finally
        isnothing(xc) || close(xc)
    end
end

# One block of perturbed matrices: the overlap derivatives `S`, the core-Hamiltonian derivatives `h`
# and, per spin channel, the Fock derivatives `F` at fixed densities (`h` plus the two-electron and
# exchange-correlation parts); `V` holds the exchange-correlation potential derivatives of Kohn–Sham and the
# four-center part of a density-fitted path, `0 × 0 × 0` for Hartree–Fock without fitting.
struct _PerturbedBlock{T, N}
    S::Array{T, 3}
    h::Array{T, 3}
    F::NTuple{N, Array{T, 3}}
    V::NTuple{N, Array{T, 3}}
end
_PerturbedBlock{T, N}(nao::Int, b::Int, nv::Int) where {T, N} = _PerturbedBlock{T, N}(
    zeros(T, nao, nao, b), zeros(T, nao, nao, b), ntuple(_ -> zeros(T, nao, nao, b), Val(N)),
    ntuple(_ -> zeros(T, nv, nv, iszero(nv) ? 0 : b), Val(N)),
)

_blocks(n::Int, b::Int) = (k:min(k + b - 1, n) for k in 1:b:n)

# The leading `n` slices of each array of a spin tuple.
_leading(A::NTuple{1, Array{T, 3}}, n::Int) where {T} = (view(A[1], :, :, 1:n),)
_leading(A::NTuple{2, Array{T, 3}}, n::Int) where {T} = (view(A[1], :, :, 1:n), view(A[2], :, :, 1:n))

# The occupied–virtual arrays of the response of `nx` perturbations, one per spin channel.
_ov_buffers(scf::SCFResult{R, 1, T}, nx::Int) where {R, T} = (_ov(scf, 1, scf.n_alpha, nx),)
_ov_buffers(scf::SCFResult{R, 2, T}, nx::Int) where {R, T} = (_ov(scf, 1, scf.n_alpha, nx), _ov(scf, 2, scf.n_beta, nx))
_ov(scf::SCFResult{R, N, T}, σ::Int, nocc::Int, nx::Int) where {R, N, T} =
    zeros(T, size(scf.mo_coefficients[σ], 2) - nocc, nocc, nx)

function _perturbed!(B::_PerturbedBlock{T, N}, pws, eng, jk, bs, mol, densities::NTuple{N}, xs::UnitRange{Int}, ax::T, xc, solvent) where {T, N}
    nx = length(xs)
    S, h = view(B.S, :, :, 1:nx), view(B.h, :, :, 1:nx)
    F = _leading(B.F, nx)
    perturbed_one_electron!(S, h, pws, bs, mol; coords = xs)
    # The solvent's matrix is the same for each spin, as the core Hamiltonian is.
    for sd in solvent
        solvation_fock_derivative!(h, sd, bs; coords = xs)
    end
    _two_electron_derivative!(F, B.V, pws, eng, jk, densities, xs, ax)
    # An explicit loop: a broadcast between two views has an unaliasing copy path, an allocation.
    for Fs in F, k in axes(h, 3), j in axes(h, 2), i in axes(h, 1)
        Fs[i, j, k] += h[i, j, k]
    end
    _add_xc_derivative!(F, B.V, xc, densities, xs)
    return B
end

# The exchange-correlation term of the builder, none for Hartree–Fock.
_xc_second_source(::Union{HFBuilder, RIBuilder}) = nothing
_xc_second_source(b::KSBuilder) = b.xc
_xc_second_source(b::SolvationBuilder) = _xc_second_source(b.inner)
# The exchange-correlation workspace of the second derivatives on the grid and functional of that term.
_xc_second(::Nothing, bs, mol, nworkers::Int) = nothing
_xc_second(t::XCTerm, bs, mol, nworkers::Int) =
    XCSecondWorkspace(XCSpec(t.ws.name, t.ws.job.f, t.ws.family), t.ws.job.grid, bs, mol; nworkers)
# A Kohn–Sham word: the workspace of its selected functional among one slot per word, so that the
# Hessian is compiled once for every word and only the kernels once per functional.
_xc_second(t::XCSumTerm, bs, mol, nworkers::Int) = XCSecondSum(t, bs, mol; nworkers)

# The workers of the kernel, the perturbed matrices and the response: a pool of `w` workers holds
# `w − 1` threads, so the shares add up to `n + 1` without a kernel and `n + 2` with one, and each is at
# least 1. The remainder goes to the perturbed matrices first, then to the response.
_hessian_workers(n::Int, ::Nothing) = (1, cld(n + 1, 2), n + 1 - cld(n + 1, 2))
function _hessian_workers(n::Int, ::Any)
    s = n + 2
    q, r = divrem(s, 3)
    return (q, q + (r >= 1 ? 1 : 0), q + (r >= 2 ? 1 : 0))
end


# H += ∂²E_xc/∂x∂y at the fixed densities.
_add_xc_fixed!(H, ::Nothing, densities) = H
_add_xc_fixed!(H::Matrix{T}, xc::XCSecondWorkspace{T}, densities::NTuple{1, Matrix{T}}) where {T} = xc_hessian_fixed!(H, xc, densities[1])
_add_xc_fixed!(H::Matrix{T}, xc::XCSecondWorkspace{T}, densities::NTuple{2, Matrix{T}}) where {T} =
    xc_hessian_fixed!(H, xc, densities[1], densities[2])
_add_xc_fixed!(H, xc::XCSecondSum, densities) = SCF._on_slot(w -> (_add_xc_fixed!(H, w, densities); nothing), xc)

# F_σ^x += ∂V_xc,σ/∂x at the fixed densities, for x in `xs`.
_add_xc_derivative!(F, V, ::Nothing, densities, xs) = nothing
function _add_xc_derivative!(
        F::NTuple{1}, V::NTuple{1, Array{T, 3}}, xc::XCSecondWorkspace{T}, densities::NTuple{1, Matrix{T}}, xs::UnitRange{Int}
    ) where {T}
    Vv = _leading(V, length(xs))
    xc_potential_derivative!(Vv[1], xc, densities[1]; coords = xs)
    return _add_slices!(F, Vv)
end
function _add_xc_derivative!(
        F::NTuple{2}, V::NTuple{2, Array{T, 3}}, xc::XCSecondWorkspace{T}, densities::NTuple{2, Matrix{T}}, xs::UnitRange{Int}
    ) where {T}
    Vv = _leading(V, length(xs))
    xc_potential_derivative!(Vv[1], Vv[2], xc, densities[1], densities[2]; coords = xs)
    return _add_slices!(F, Vv)
end
_add_xc_derivative!(F, V, xc::XCSecondSum, densities, xs) = SCF._on_slot(w -> (_add_xc_derivative!(F, V, w, densities, xs); nothing), xc)

# F[σ] += V[σ] slice by slice; an explicit loop, as a broadcast between two views has an unaliasing
# copy path, an allocation.
function _add_slices!(F::NTuple{N}, V::NTuple{N}) where {N}
    for σ in 1:N
        Fs, Vs = F[σ], V[σ]
        for k in axes(Vs, 3), j in axes(Vs, 2), i in axes(Vs, 1)
            Fs[i, j, k] += Vs[i, j, k]
        end
    end
    return nothing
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

# The energy and the gradient (`3 × natom`, Ha/bohr) of the converged run, with the dispersion of the evaluator.
function _energy_gradient(ev::Evaluator{T}, mol, bs, builder, scf::SCFResult) where {T}
    gws = GradientWorkspace(mol, bs, builder; nworkers = ev.nworkers, memory_limit_bytes = ev.memory_limit_bytes)
    try
        res = GradientResult{T}(length(mol.atoms))
        gradient!(res, gws, scf)
        E = scf.energy + _with_dispersion(res, ev.dispersion, mol)
        return E, copy(res.total)
    finally
        close(gws)
    end
end

# The response solve with the keyword that bounds it named in the error of a solve that stops short.
function _solve_response(U, rws, Q, tol, maxiter::Int)
    return try
        solve_response!(U, rws, Q; tol, maxiter)
    catch err
        err isa SCFNotConverged || rethrow()
        throw(SCFNotConverged(@msg("vibrations: $(err.msg); raise response_maxiter (now $(maxiter)) or response_tol")))
    end
end
