# The one-particle density blocks and the two-particle three-index density of RI-MP2.

# The chunk job over the active occupied orbitals `k` of each spin (`rows` holds `(σ, k)`), which adds to the arrays of
# the workspace: `Γ[σ][:, k, :]`, written by that item alone, and the chunk's own `oo` and `vv`.
struct _MP2BlocksJob{T, A}
    ov::NTuple{2, A}
    ovm::NTuple{2, Matrix{T}}
    eo::NTuple{2, Vector{T}}
    ev::NTuple{2, Vector{T}}
    n_frozen::Int
    nspin::Int
    c::NTuple{2, T}
    rows::Vector{NTuple{2, Int}}
    Γ::NTuple{2, Array{T, 3}}
    oo::Vector{NTuple{2, Matrix{T}}}
    vv::Vector{NTuple{2, Matrix{T}}}
    t::Vector{Matrix{T}}
    τ::Vector{Matrix{T}}
    nchunks::Int
end

"""
    MP2BlocksWorkspace{T}(mo::MOIntegrals, frozen::FrozenCore; nworkers = 1)
    MP2BlocksWorkspace{T}(mo::NTuple{2, MOIntegrals}, frozen::FrozenCore; nworkers = 1)

The results and buffers of [`_mp2_blocks!`](@ref QuantumEngine.Correlation._mp2_blocks!) for integrals over all occupied orbitals, the
`frozen` ones included. Per spin (the second entry is empty for a restricted reference) `Γ[a, i, P]` and the density blocks
`oo[i, j]` and `vv[a, b]`, whose frozen rows and columns are zero; per chunk two `(nvir · nocc) × nvir` arrays.
"""
struct MP2BlocksWorkspace{T, J}
    eo::NTuple{2, Vector{T}}
    ev::NTuple{2, Vector{T}}
    rows::Vector{NTuple{2, Int}}
    Γ::NTuple{2, Array{T, 3}}
    oo::NTuple{2, Matrix{T}}
    vv::NTuple{2, Matrix{T}}
    chunk_oo::Vector{NTuple{2, Matrix{T}}}
    chunk_vv::Vector{NTuple{2, Matrix{T}}}
    t::Vector{Matrix{T}}
    τ::Vector{Matrix{T}}
    n_frozen::Int
    nspin::Int
    nworkers::Int
    workers::Union{Nothing, ChunkWorkers{J}}
    MP2BlocksWorkspace{T, J}(eo, ev, rows, Γ, oo, vv, chunk_oo, chunk_vv, t, τ, n_frozen, nspin, nworkers, workers) where {T, J} =
        new{T, J}(eo, ev, rows, Γ, oo, vv, chunk_oo, chunk_vv, t, τ, n_frozen, nspin, nworkers, workers)
end

MP2BlocksWorkspace{T}(mo::MOIntegrals{T, A}, frozen::FrozenCore; nworkers::Int = 1) where {T, A} =
    _mp2_blocks_workspace(T, A, size(mo.ov), (0, 0, 0), 1, frozen, nworkers)

function MP2BlocksWorkspace{T}(mo::NTuple{2, MOIntegrals{T, A}}, frozen::FrozenCore; nworkers::Int = 1) where {T, A}
    a, b = size(mo[1].ov), size(mo[2].ov)
    a[3] == b[3] || throw(ArgumentError(@msg("correlation: the α and β integrals have $(a[3]) and $(b[3]) auxiliary functions")))
    return _mp2_blocks_workspace(T, A, a, b, 2, frozen, nworkers)
end

function _mp2_blocks_workspace(
        ::Type{T}, ::Type{A}, a::NTuple{3, Int}, b::NTuple{3, Int}, nspin::Int, frozen::FrozenCore, nworkers::Int,
    ) where {T, A}
    _check_workers(nworkers)
    f = frozen.n_frozen
    dims = (a, b)
    for s in 1:nspin
        _check_frozen(f, dims[s][2])
    end
    J = _MP2BlocksJob{T, A}
    square(k) = (zeros(T, a[k], a[k]), zeros(T, b[k], b[k]))
    m, nv = max(a[1] * a[2], b[1] * b[2]), max(a[1], b[1])
    return MP2BlocksWorkspace{T, J}(
        (zeros(T, a[2]), zeros(T, b[2])), (zeros(T, a[1]), zeros(T, b[1])),
        [(s, k) for s in 1:nspin for k in (f + 1):dims[s][2]], (zeros(T, a), zeros(T, b)), square(2), square(1),
        [square(2) for _ in 1:nworkers], [square(1) for _ in 1:nworkers], [zeros(T, m, nv) for _ in 1:nworkers], [zeros(T, m, nv) for _ in 1:nworkers],
        f, nspin, nworkers, nworkers > 1 ? ChunkWorkers{J}(nworkers) : nothing,
    )
end

"""
    close(ws::MP2BlocksWorkspace) -> nothing

Stops the worker tasks of a workspace with `nworkers > 1`; a no-op otherwise.
"""
function Base.close(ws::MP2BlocksWorkspace)
    w = ws.workers
    isnothing(w) || close(w)
    return nothing
end

"""
    _mp2_blocks!(ws::MP2BlocksWorkspace, ovm, mo, ε, c = (1, 1)) -> E

The unrelaxed density blocks of RI-MP2 with the opposite-spin and same-spin parts scaled by `c = (c_os, c_ss)`, and the scaled
correlation energy `E`. `mo` (one [`MOIntegrals`](@ref), or the tuple of both spins) covers all occupied orbitals, `ovm` holds its `ov` blocks as
`(nvir · nocc) × naux` matrices of the same memory, and `ε` the orbital energies of each spin. Below, `i`, `j`, `k` run over the
active occupied orbitals and `t_ij^ab = (ia|jb)/(ε_i + ε_j − ε_a − ε_b)`.

Restricted, the density of both spins together, with `T_ij^ab = (c_os + c_ss) t_ij^ab − c_ss t_ij^ba`:

    Γ^P_ia = Σ_jb T_ij^ab B^P_jb,   E = Σ_iaP Γ^P_ia B^P_ia,
    oo[i, j] = −2 Σ_kab T_ik^ab t_jk^ab,   vv[a, b] = 2 Σ_ijc T_ij^ac t_ij^bc.

Unrestricted, for each spin, with `T^σσ = c_ss (t_ij^ab − t_ij^ba)` and `T^σσ' = c_os t_ij^ab`:

    Γ^P_ia = Σ_τ Σ_{jb ∈ τ} T_ij^ab B^P_jb,   E = ½ Σ_σ Σ_iaP Γ^P_ia B^P_ia,
    oo[i, j] = −Σ_τ Σ_{k ∈ τ} Σ_ab T_ik^ab t_jk^ab,   vv[a, b] = Σ_τ Σ_ijc T_ij^ac t_ij^bc.

`oo` and `vv` are the derivatives of `E` with respect to the Fock matrix: `∂E/∂ε_p` is the diagonal element of `p`. `Γ` and the density
blocks of a frozen orbital are zero. Each item, one occupied orbital `k`, forms `t` for all partners in one matrix product and contracts it.
Allocates nothing.
"""
_mp2_blocks!(ws::MP2BlocksWorkspace{T}, ovm::NTuple{2, Matrix{T}}, mo::MOIntegrals{T}, ε::AbstractVector, c::NTuple{2, T} = (one(T), one(T))) where {T} =
    _mp2_blocks!(ws, ovm, (mo, mo), (ε, ε), c)

function _mp2_blocks!(
        ws::MP2BlocksWorkspace{T, J}, ovm::NTuple{2, Matrix{T}}, mo::NTuple{2, MOIntegrals{T, A}}, ε::NTuple{2, AbstractVector},
        c::NTuple{2, T} = (one(T), one(T)),
    ) where {T, A, J <: _MP2BlocksJob{T, A}}
    for s in 1:ws.nspin
        _load_energies!(ws.eo[s], ws.ev[s], mo[s], ε[s], FrozenCore(0))
        _check_gap(ws.eo[s], ws.ev[s])
        fill!(ws.Γ[s], zero(T))
        fill!(ws.oo[s], zero(T))
        fill!(ws.vv[s], zero(T))
        for w in eachindex(ws.chunk_oo)
            fill!(ws.chunk_oo[w][s], zero(T))
            fill!(ws.chunk_vv[w][s], zero(T))
        end
    end
    w = ws.nworkers
    job = J((mo[1].ov, mo[2].ov), ovm, ws.eo, ws.ev, ws.n_frozen, ws.nspin, c, ws.rows, ws.Γ, ws.chunk_oo, ws.chunk_vv, ws.t, ws.τ, w)
    if w == 1
        chunk!(job, 1, 1)
    else
        run_chunks!(ws.workers::ChunkWorkers{J}, job, 1, w)
    end
    E = zero(T)
    for s in 1:ws.nspin
        for k in eachindex(ws.chunk_oo)
            _add_scaled!(ws.oo[s], one(T), ws.chunk_oo[k][s])
            _add_scaled!(ws.vv[s], one(T), ws.chunk_vv[k][s])
        end
        Γ, ov = ws.Γ[s], mo[s].ov
        for q in eachindex(Γ, ov)
            E += Γ[q] * ov[q]
        end
    end
    return ws.nspin == 1 ? E : E / 2
end

function chunk!(job::_MP2BlocksJob, phase::Int, c::Int)
    for n in c:job.nchunks:length(job.rows)
        σ, k = job.rows[n]
        for s in 1:job.nspin
            _mp2_blocks_item!(job, σ, k, s, c)
        end
    end
    return nothing
end

# Item `k` of spin `σ` with the partners `(i, a)` of spin `s`: `t[(a, i), b] = t_ki^ba` and `τ` the scaled `T_ki^ba`, then
#   Γ_σ[b, k, P] += Σ_ai τ[(a, i), b] B_s[(a, i), P]        (nvir × nvir nocc)(nvir nocc × naux)
#   vv_s[a, c]   += g Σ_ib τ[a, (i, b)] t[c, (i, b)]        (nvir × nocc nvir)(nocc nvir × nvir)
#   oo_s[i, j]   −= g Σ_ab τ[(a, i), b] t[(a, j), b]      for j ≤ i, the matrix being symmetric
# with `g = 2` for the spin-summed density of a restricted reference and 1 otherwise.
function _mp2_blocks_item!(job::_MP2BlocksJob{T}, σ::Int, k::Int, s::Int, c::Int) where {T}
    f = job.n_frozen
    nv, no = length(job.ev[s]), length(job.eo[s])
    active = (nv * f + 1):(nv * no)
    B = view(job.ovm[s], active, :)
    bs = eachindex(job.ev[σ])
    t, τ = view(job.t[c], axes(active, 1), bs), view(job.τ[c], axes(active, 1), bs)
    mul!(t, B, transpose(view(job.ov[σ], :, k, :)))
    kind = job.nspin == 1 ? _RESTRICTED_PAIR : σ == s ? _SAME_SPIN_1 : _OPPOSITE_SPIN
    _mp2_amplitudes!(t, τ, kind, job.c, job.eo[σ][k], job.eo[s], f, job.ev[σ], job.ev[s])
    mul!(view(job.Γ[σ], :, k, :), transpose(τ), B, one(T), one(T))
    g = job.nspin == 1 ? T(2) : one(T)
    na = no - f
    oo, vv = view(job.oo[c][s], (f + 1):no, (f + 1):no), job.vv[c][s]
    row(i) = (nv * (i - 1) + 1):(nv * i)
    for i in 1:na
        for j in 1:i
            x = g * _dot(view(τ, row(i), :), view(t, row(j), :))
            oo[i, j] -= x
            i == j || (oo[j, i] -= x)
        end
        mul!(vv, view(τ, row(i), :), transpose(view(t, row(i), :)), g, one(T))
    end
    return nothing
end

# Turns `t[(a, i), b] = (kb|ia)` into amplitudes and writes the scaled `T` into `τ`; `i` counts from the first active orbital.
function _mp2_amplitudes!(
        t::AbstractMatrix{T}, τ::AbstractMatrix{T}, kind::Int, c::NTuple{2, T}, ek::T, eo::Vector{T}, f::Int, eb::Vector{T}, ea::Vector{T},
    ) where {T}
    nv = length(ea)
    c_os, c_ss = c
    for b in eachindex(eb), i in 1:(length(eo) - f)
        e = ek + eo[f + i] - eb[b]
        for a in eachindex(ea)
            t[(i - 1) * nv + a, b] /= e - ea[a]
        end
    end
    for b in eachindex(eb), i in 1:(length(eo) - f), a in eachindex(ea)
        x = t[(i - 1) * nv + a, b]
        τ[(i - 1) * nv + a, b] =
            kind == _OPPOSITE_SPIN ? c_os * x :
            kind == _RESTRICTED_PAIR ? (c_os + c_ss) * x - c_ss * t[(i - 1) * nv + b, a] : c_ss * (x - t[(i - 1) * nv + b, a])
    end
    return τ
end

"""
    MP2Density{T, N}

The relaxed density of RI-MP2, one entry per spin channel (`N = 1` for a restricted result, whose densities are the sums over
both spins): `P[σ]` and the energy-weighted density `W[σ]` in the basis functions, symmetric; `E`, the scaled correlation energy;
`iterations` and `residual` of the orbital response.
"""
mutable struct MP2Density{T, N}
    const P::NTuple{N, Matrix{T}}
    const W::NTuple{N, Matrix{T}}
    E::T
    iterations::Int
    residual::T
end

# The arrays of an `MP2GradientWorkspace`. The algebra of the densities and of the gradient takes this struct alone, so that it is not compiled again
# for every Fock builder; the response `rws` beside it holds the builder.
struct MP2Vectors{T, N, C <: RIContext{T}, B, M <: Molecule}
    mol::M
    ctx::C
    frozen::FrozenCore
    mo::NTuple{2, MOIntegrals{T, Array{T, 3}}}
    ovm::NTuple{2, Matrix{T}}
    blocks::B
    density::MP2Density{T, N}
    Pmo::NTuple{N, Matrix{T}}
    Wmo::NTuple{N, Matrix{T}}
    Loo::NTuple{N, Matrix{T}}
    Lvv::NTuple{N, Matrix{T}}
    Lv::NTuple{N, Matrix{T}}
    Lo::NTuple{N, Matrix{T}}
    D::NTuple{N, Array{T, 3}}
    V::NTuple{N, Array{T, 3}}
    rhs::NTuple{N, Array{T, 3}}
    U::NTuple{N, Array{T, 3}}
    X::NTuple{N, Matrix{T}}
    nuclear::_MP2NuclearBuffers{T}
    Gxc::Matrix{T}
end

"""
    MP2GradientWorkspace(scf::SCFResult, builder, ctx::RIContext, mol::Molecule; frozen = frozen_core(mol), nworkers = 1,
                         response_workers = 1, memory_limit_bytes = 512_000_000, xc = nothing)

The workspace of [`mp2_relaxed_density!`](@ref) and [`mp2_gradient!`](@ref) for the converged Hartree–Fock or Kohn–Sham result `scf` of `mol`, restricted
or unrestricted: the density-fitted integrals `oo`, `ov` and `vv` over all orbitals of each spin on `ctx`, the three-index density `Γ`
with the unrelaxed blocks, a [`ResponseWorkspace`](@ref QuantumEngine.SCF.ResponseWorkspace) for one perturbation on the J/K path of
`builder`, the Fock builder of the run (or one of the same method and basis), and the [`MP2Density`](@ref) in `ws.v.density`. The gradient needs a
`ctx` built with `deriv_order = 1`. `nworkers` is the number of chunks of the amplitudes, whose workers call BLAS on one thread each when the
caller sets it so, and `response_workers` that of the exact J and K of the response; both hold their threads until `close`. `close` stops the workers; `ctx`, `builder` and `xc` stay open.
`xc` is the exchange-correlation kernel of the response of a Kohn–Sham result: an [`XCSecondWorkspace`](@ref QuantumEngine.DFT.XCSecondWorkspace) of the functional, the grid and the
basis of the run, or for a `KohnShamWord` the `XCSecondSum` that holds it. With it and `deriv_order = 1` the workspace also holds `ws.v.Gxc`, `Σ_σ tr(P²_σ ∂V_xc,σ/∂X)` (`natom × 3`), which `mp2_relaxed_density!` leaves for the gradient,
so that the workers of `xc` can stop before those of the gradient start.

Throws an `ArgumentError` when the arrays need more than `memory_limit_bytes`, naming both numbers, for a frozen count at or above an occupied one, for a
restricted open-shell result and for occupied orbitals that are not the first ones; and the errors of `ResponseWorkspace`.
"""
struct MP2GradientWorkspace{T, N, V <: MP2Vectors{T, N}, R}
    v::V
    rws::R
end

MP2GradientWorkspace(::SCFResult{RestrictedOpenReference}, builder, ctx::RIContext, mol::Molecule; kwargs...) =
    _no_restricted_open("the MP2 density")

function MP2GradientWorkspace(
        scf::SCFResult{R, N, T}, builder, ctx::RIContext{T}, mol::Molecule; frozen::FrozenCore = frozen_core(mol), nworkers::Int = 1,
        response_workers::Int = 1, memory_limit_bytes::Int = 512_000_000, xc::Union{Nothing, XCSecondWorkspace{T}, XCSecondSum{T}} = nothing,
    ) where {R <: Union{RestrictedReference, UnrestrictedReference}, N, T}
    no, nv = _mp2_orbitals(scf, frozen)
    n = ctx.eng.basis.nao
    need = _mp2_workspace_bytes(ctx, builder, n, no, nv, nworkers)
    _check_bytes("the MP2 density", need, memory_limit_bytes)
    mo, blocks = _mp2_integrals(scf, ctx, frozen, no, nv, nworkers)
    rest = Int((memory_limit_bytes - need) ÷ 2)
    # The response comes last: an error of the buffers then leaves no worker pool of it open.
    nuclear, rws = try
        buffers = _mp2_nuclear_buffers(ctx, builder, blocks.Γ, length(mol.atoms), N, rest)
        buffers, ResponseWorkspace(scf, builder; nrhs = 1, memory_limit_bytes = rest, nworkers = response_workers, xc)
    catch
        close(blocks)
        rethrow()
    end
    v = _mp2_vectors(mol, ctx, frozen, mo, blocks, nuclear, no, nv, !isnothing(xc) && ctx.eng.pairs.deriv_order == 1)
    return MP2GradientWorkspace{T, N, typeof(v), typeof(rws)}(v, rws)
end

# The occupied and virtual orbitals of each spin, with the checks of the frozen count and of the order.
function _mp2_orbitals(scf::SCFResult{R, N}, frozen::FrozenCore) where {R, N}
    nmo = size(scf.mo_coefficients[1], 2)
    no = ntuple(σ -> σ == 1 ? scf.n_alpha : scf.n_beta, Val(N))
    for σ in 1:N
        _check_frozen(frozen.n_frozen, no[σ])
        occ = scf.occupations[σ]
        all(i -> (occ[i] > 0) == (i <= no[σ]), eachindex(occ)) ||
            throw(ArgumentError("correlation: the MP2 density needs the occupied orbitals first"))
    end
    return no, map(k -> nmo - k, no)
end

# The fitted integrals of each spin and the workspace of the blocks on them.
function _mp2_integrals(scf::SCFResult{R, N, T}, ctx::RIContext{T}, frozen::FrozenCore, no::NTuple{N, Int}, nv::NTuple{N, Int}, nworkers::Int) where {R, N, T}
    ints(σ) = ri_mo_integrals(ctx, scf.mo_coefficients[σ], no[σ], nv[σ]; blocks = (:ov, :oo, :vv))
    a = ints(1)
    mo = (a, N == 1 ? a : ints(N))
    return mo, N == 1 ? MP2BlocksWorkspace{T}(a, frozen; nworkers) : MP2BlocksWorkspace{T}(mo, frozen; nworkers)
end

function _mp2_vectors(
        mol::Molecule, ctx::RIContext{T}, frozen::FrozenCore, mo::NTuple{2, MOIntegrals{T, Array{T, 3}}}, blocks, nuclear::_MP2NuclearBuffers{T},
        no::NTuple{N, Int}, nv::NTuple{N, Int}, kernel::Bool,
    ) where {T, N}
    n, nmo = ctx.eng.basis.nao, no[1] + nv[1]
    flat(m) = reshape(m.ov, size(m.ov, 1) * size(m.ov, 2), ctx.aux.nao)
    square(k) = ntuple(_ -> zeros(T, k, k), Val(N))
    ao3() = ntuple(_ -> zeros(T, n, n, 1), Val(N))
    vo3() = map((v, o) -> zeros(T, v, o, 1), nv, no)
    vo() = map((v, o) -> zeros(T, v, o), nv, no)
    return MP2Vectors{T, N, typeof(ctx), typeof(blocks), typeof(mol)}(
        mol, ctx, frozen, mo, map(flat, mo), blocks, MP2Density{T, N}(square(n), square(n), zero(T), 0, zero(T)), square(nmo), square(nmo),
        map(k -> zeros(T, k, k), no), map(k -> zeros(T, k, k), nv), vo(), vo(), ao3(), ao3(), vo3(), vo3(), ntuple(_ -> zeros(T, n, nmo), Val(N)),
        nuclear, kernel ? zeros(T, length(mol.atoms), 3) : zeros(T, 0, 0),
    )
end

# What the workspace needs besides the buffers and the response that share the rest of its limit.
function _mp2_workspace_bytes(ctx::RIContext{T}, builder, n::Int, no::NTuple{N, Int}, nv::NTuple{N, Int}, nworkers::Int) where {T, N}
    naux = ctx.aux.nao
    need = _mp2_gradient_bytes(T, n, naux, no, nv, nworkers)
    ctx.eng.pairs.deriv_order == 1 && (need += _mp2_nuclear_bytes(T, n, naux, sum(map(*, no, nv))) + cross_workspace_bytes(builder, ctx.eng.basis, N))
    return need
end

# The three blocks of `B`, `Γ`, two amplitude arrays per worker and the square matrices.
function _mp2_gradient_bytes(::Type{T}, n::Int, naux::Int, no::NTuple{N, Int}, nv::NTuple{N, Int}, nworkers::Int) where {T, N}
    x = Int128(0)
    for σ in 1:N
        o, v = Int128(no[σ]), Int128(nv[σ])
        x += naux * (o^2 + 2 * o * v + v^2) + 12 * Int128(n)^2
    end
    o, v = Int128(maximum(no)), Int128(maximum(nv))
    return sizeof(T) * (x + 2 * nworkers * o * v^2)
end

"""
    close(ws::MP2GradientWorkspace) -> nothing

Stops the workers of the workspace; the context, the builder and the kernel workspace it was built on stay open.
"""
function Base.close(ws::MP2GradientWorkspace)
    close(ws.v.blocks)
    close(ws.rws)
    return nothing
end

"""
    mp2_relaxed_density!(ws::MP2GradientWorkspace, scf::SCFResult; c = (1, 1), response_tol = 1e-8) -> ws.v.density

The relaxed density `P²` and the energy-weighted density `W²` of RI-MP2, whose opposite-spin and same-spin parts are scaled by
`c = (c_os, c_ss)`, on the orbitals of `scf`: for a perturbation `x` at fixed basis functions the correlation energy changes by
`tr(P² h^x)`. Written for one spin, with `h = 1` and `G_σ[D]` the change of the run's Fock or Kohn–Sham matrix along a density
([`response_apply!`](@ref QuantumEngine.SCF.response_apply!)), `J[D_α + D_β] − K[D_σ]` for Hartree–Fock and `J[D_α + D_β] − c_x K[D_σ] + ∫ f_xc D` with the
exact-exchange fraction and the kernel of a functional; a restricted result has the total density, `h = 2` and `G[D] = J[D] − ½c_x K[D] + ∫ f_xc D`. `Γ`, `P_ij` (active) and `P_ab` are those of
[`_mp2_blocks!`](@ref QuantumEngine.Correlation._mp2_blocks!); `i`, `j` run over all occupied orbitals, `Γ` being zero for a frozen one.

- Frozen `f`, active `i`: `P_fi = h Σ_aP Γ^P_ia B^P_fa/(ε_i − ε_f)`, because the energy is not invariant to that rotation.
- Occupied–virtual: `P_ai = U_ai` with `(ε_a − ε_i) U_ai + G[C_v U C_oᵀ + C_o Uᵀ C_vᵀ]_ai = −½X_ai` (`solve_response!`; for a restricted result
  the operator takes twice that density) and

      ½X_ai = h (L^v_ai − L^o_ai) + h G[P_oo + P_fo + P_vv]_ai,   L^v_ai = Σ_bP B^P_ab Γ^P_ib,   L^o_ai = Σ_jP Γ^P_ja B^P_ij.

- `W_ij = ½P_ij(ε_i + ε_j) + ½h Σ_aP (Γ^P_ia B^P_ja + Γ^P_ja B^P_ia) + h G[P²]_ij`,
  `W_ab = ½P_ab(ε_a + ε_b) + ½h Σ_iP (Γ^P_ia B^P_ib + Γ^P_ib B^P_ia)`, `W_ai = ε_i P_ai + h L^o_ai`.

Both densities are symmetric. The gradient takes `−tr(W² S^x)`; its exchange-correlation term `Σ_σ tr(P²_σ ∂V_xc,σ/∂X)` ([`xc_potential_gradient!`](@ref QuantumEngine.DFT.xc_potential_gradient!)) is left in `ws.v.Gxc`. The only denominators are the frozen–active gaps, the occupied–virtual gaps
and those of the amplitudes, so degenerate orbitals need no care. Allocates nothing.

Throws a `DimensionMismatch` for a result of another size, an `ArgumentError` when the virtual orbitals do not lie above the occupied ones, and the
errors of `solve_response!` (`response_tol` is its relative residual).
"""
function mp2_relaxed_density!(
        ws::MP2GradientWorkspace{T, N}, scf::SCFResult{R, N, T}; c::NTuple{2, Real} = (1, 1), response_tol::Real = 1.0e-8,
    ) where {T, N, R}
    v, rws = ws.v, ws.rws
    _unrelaxed_step!(v, scf, (T(c[1]), T(c[2])))
    response_apply!(v.V, rws, v.D)
    _response_side!(v, scf)
    it, res = solve_response!(v.U, rws, v.rhs; tol = response_tol)
    _relaxed_step!(v, scf, it, T(res))
    response_apply!(v.V, rws, v.D)
    _weighted_step!(v, scf)
    d = v.density
    isempty(v.Gxc) || _xc_potential_term!(fill!(v.Gxc, zero(T)), rws.xc, scf.density, d.P)
    return d
end

# The energy, `Γ` and the products of `Γ` with the integrals; the unrelaxed density in the orbitals and, in `v.D`, in the basis functions.
function _unrelaxed_step!(v::MP2Vectors{T, N}, scf::SCFResult{R, N, T}, c::NTuple{2, T}) where {T, N, R}
    for σ in 1:N
        size(scf.mo_coefficients[σ]) == size(v.X[σ]) || throw(DimensionMismatch("correlation: the workspace was built for a result of another size"))
    end
    v.density.E = N == 1 ? _mp2_blocks!(v.blocks, v.ovm, v.mo[1], scf.mo_energies[1], c) :
        _mp2_blocks!(v.blocks, v.ovm, v.mo, (scf.mo_energies[1], scf.mo_energies[N]), c)
    h = N == 1 ? T(2) : one(T)
    for σ in 1:N
        _lagrangian_products!(v, σ)
        _unrelaxed_density!(v.Pmo[σ], v.blocks.oo[σ], v.blocks.vv[σ], v.Loo[σ], scf.mo_energies[σ], v.frozen.n_frozen, h)
        _to_basis!(view(v.D[σ], :, :, 1), v.X[σ], scf.mo_coefficients[σ], v.Pmo[σ])
    end
    return nothing
end

# The right-hand side `−½X` of the orbital response, with `G` of the unrelaxed density in `v.V`.
function _response_side!(v::MP2Vectors{T, N}, scf::SCFResult{R, N, T}) where {T, N, R}
    h = N == 1 ? T(2) : one(T)
    for σ in 1:N
        C, no = scf.mo_coefficients[σ], size(v.Lo[σ], 2)
        nmo = size(C, 2)
        rhs = view(v.rhs[σ], :, :, 1)
        _operator_block!(rhs, view(v.X[σ], :, 1:no), view(v.V[σ], :, :, 1), view(C, :, (no + 1):nmo), view(C, :, 1:no))
        for q in eachindex(rhs, v.Lv[σ], v.Lo[σ])
            rhs[q] = -h * (v.Lv[σ][q] - v.Lo[σ][q] + rhs[q])
        end
    end
    return nothing
end

# The occupied–virtual block `v.U` into the density, in the orbitals and in the basis functions.
function _relaxed_step!(v::MP2Vectors{T, N}, scf::SCFResult{R, N, T}, iterations::Int, residual::T) where {T, N, R}
    d = v.density
    d.iterations, d.residual = iterations, residual
    for σ in 1:N
        P, U = v.Pmo[σ], v.U[σ]
        no = size(U, 2)
        for i in axes(U, 2), a in axes(U, 1)
            P[no + a, i] = P[i, no + a] = U[a, i, 1]
        end
        _to_basis!(view(v.D[σ], :, :, 1), v.X[σ], scf.mo_coefficients[σ], P)
        _copy!(d.P[σ], view(v.D[σ], :, :, 1))
    end
    return nothing
end

# The energy-weighted density, with `G` of the relaxed density in `v.V`.
function _weighted_step!(v::MP2Vectors{T, N}, scf::SCFResult{R, N, T}) where {T, N, R}
    h = N == 1 ? T(2) : one(T)
    for σ in 1:N
        C, no = scf.mo_coefficients[σ], size(v.Lo[σ], 2)
        # `Loo` keeps the products `Σ_aP Γ_ia B_ja`; `blocks.oo` is free from here on and takes `G_ij`.
        Goo = v.blocks.oo[σ]
        _operator_block!(Goo, view(v.X[σ], :, 1:no), view(v.V[σ], :, :, 1), view(C, :, 1:no), view(C, :, 1:no))
        _weighted_density!(v.Wmo[σ], v.Pmo[σ], v.Loo[σ], v.Lvv[σ], v.Lo[σ], Goo, scf.mo_energies[σ], h)
        _to_basis!(v.density.W[σ], v.X[σ], C, v.Wmo[σ])
    end
    return nothing
end

# `Σ_σ tr(P²_σ ∂V_xc,σ[P]/∂X)` at the densities `P` of the run, added to `G`; nothing for Hartree–Fock.
_xc_potential_term!(G::Matrix, ::Nothing, P, P2) = G
_xc_potential_term!(G::Matrix, xc::XCSecondSum, P, P2) = SCF._on_slot(w -> _xc_potential_term!(G, w, P, P2), xc)
_xc_potential_term!(G::Matrix{T}, xc::XCSecondWorkspace{T}, P::NTuple{1, Matrix{T}}, P2::NTuple{1, Matrix{T}}) where {T} =
    xc_potential_gradient!(G, xc, P[1], P2[1])
_xc_potential_term!(G::Matrix{T}, xc::XCSecondWorkspace{T}, P::NTuple{2, Matrix{T}}, P2::NTuple{2, Matrix{T}}) where {T} =
    xc_potential_gradient!(G, xc, P[1], P[2], P2[1], P2[2])

# The products of `Γ` with the integrals of spin `σ`: `Loo[i, j] = Σ_aP Γ_ia B_ja`, `Lvv[a, b] = Σ_iP Γ_ia B_ib`,
# `Lv[a, i] = Σ_bP B_ab Γ_ib` and `Lo[a, i] = Σ_jP Γ_ja B_ij`.
function _lagrangian_products!(v::MP2Vectors{T}, σ::Int) where {T}
    Γ, mo = v.blocks.Γ[σ], v.mo[σ]
    Loo, Lvv, Lv, Lo = v.Loo[σ], v.Lvv[σ], v.Lv[σ], v.Lo[σ]
    for L in (Loo, Lvv, Lv, Lo)
        fill!(L, zero(T))
    end
    for P in axes(Γ, 3)
        g, ov = view(Γ, :, :, P), view(mo.ov, :, :, P)
        mul!(Loo, transpose(g), ov, one(T), one(T))
        mul!(Lvv, g, transpose(ov), one(T), one(T))
        mul!(Lv, view(mo.vv, :, :, P), g, one(T), one(T))
        mul!(Lo, g, view(mo.oo, :, :, P), one(T), one(T))
    end
    return nothing
end

# The blocks `oo`, `vv` and frozen–active of the density in the orbitals; the occupied–virtual block is zero.
function _unrelaxed_density!(P::Matrix{T}, oo::Matrix{T}, vv::Matrix{T}, Loo::Matrix{T}, ε::Vector{T}, f::Int, h::T) where {T}
    fill!(P, zero(T))
    no = size(oo, 1)
    for j in axes(oo, 2), i in axes(oo, 1)
        P[i, j] = oo[i, j]
    end
    for b in axes(vv, 2), a in axes(vv, 1)
        P[no + a, no + b] = vv[a, b]
    end
    for i in (f + 1):no, k in 1:f
        P[k, i] = P[i, k] = h * Loo[i, k] / (ε[i] - ε[k])
    end
    return P
end

# The energy-weighted density in the orbitals; see `mp2_relaxed_density!`.
function _weighted_density!(
        W::Matrix{T}, P::Matrix{T}, Loo::Matrix{T}, Lvv::Matrix{T}, Lo::Matrix{T}, Goo::Matrix{T}, ε::Vector{T}, h::T,
    ) where {T}
    no, nv = size(Loo, 1), size(Lvv, 1)
    for j in 1:no, i in 1:no
        W[i, j] = P[i, j] * (ε[i] + ε[j]) / 2 + h * ((Loo[i, j] + Loo[j, i]) / 2 + Goo[i, j])
    end
    for b in 1:nv, a in 1:nv
        W[no + a, no + b] = P[no + a, no + b] * (ε[no + a] + ε[no + b]) / 2 + h * (Lvv[a, b] + Lvv[b, a]) / 2
    end
    for i in 1:no, a in 1:nv
        W[no + a, i] = W[i, no + a] = ε[i] * P[no + a, i] + h * Lo[a, i]
    end
    return W
end

# `D = C P Cᵀ` with `X` as scratch, exactly symmetric.
function _to_basis!(D::AbstractMatrix{T}, X::Matrix{T}, C::Matrix{T}, P::Matrix{T}) where {T}
    mul!(X, C, P)
    mul!(D, X, transpose(C))
    for ν in axes(D, 2), μ in 1:(ν - 1)
        D[μ, ν] = D[ν, μ] = (D[μ, ν] + D[ν, μ]) / 2
    end
    return D
end

# `A = Clᵀ V Cr` with `X` as scratch.
function _operator_block!(A::AbstractMatrix{T}, X::AbstractMatrix{T}, V::AbstractMatrix{T}, Cl::AbstractMatrix{T}, Cr::AbstractMatrix{T}) where {T}
    mul!(X, V, Cr)
    mul!(A, transpose(Cl), X)
    return A
end
