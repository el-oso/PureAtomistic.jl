# The nuclear gradient of the exchange-correlation energy at a fixed density matrix.

# The buffers of one worker: its AO batch with second derivatives, the PureXC outputs for a closed shell
# (`out`) and for separate spin densities (`outu`), the products `X = Pφ` and `X^j = P ∂_jφ` of the spin
# in turn, the per-point coefficients of the basis term (`5 × max_batch`), the weights `c_p = w_p e_p` of the Becke term, the
# accumulators of the basis term and of the weight term (`natom × 3`), and the Becke workspace.
struct _XCGradWorker{T <: AbstractFloat, O, U}
    batch::AOBatch{T}
    out::O
    outu::U
    X::Matrix{T}
    Xj::Array{T, 3}
    coef::Matrix{T}
    c::Vector{T}
    G::Matrix{T}
    Gw::Matrix{T}
    bw::BeckeWorkspace{T}
end

# What a chunk reads: the functional, the grid, the basis, the molecule, a private copy of the density
# matrix, the atom of each AO, whether the weight term is taken, and the workers; chunk `c` of `n` takes
# the batches `c, c + n, c + 2n, …`, a fixed split.
struct _XCGradJob{T <: AbstractFloat, F, B <: BasisSet, M <: Molecule, W <: _XCGradWorker{T}}
    f::F
    grid::MolecularGrid{T}
    bs::B
    mol::M
    P::Matrix{T}
    Pβ::Matrix{T}
    spin::Vector{Int}
    ao_atom::Vector{Int}
    weight::Vector{Bool}
    workers::Vector{W}
end

"""
    XCGradientWorkspace{T}(spec::XCSpec, grid::MolecularGrid{T}, bs, mol; nworkers = 1)

The workspace of [`xc_gradient!`](@ref) for the functional of `spec` on `grid`, the grid the SCF
integrated on, with one set of buffers per worker: an [`AOBatch`](@ref) with second derivatives, the
PureXC outputs for the batch, `X^j = P ∂_jφ`, and two `natom × 3` accumulators. Per worker it holds
`max_batch · nao · 10 · sizeof(T)` bytes of AO arrays (value, 3 first and 6 second derivatives) and
`max_batch · nao · 4 · sizeof(T)` of `X` and `X^j`, plus the Becke scratch of `O(natom²)`. With
`nworkers > 1` it starts a pool of `nworkers - 1` worker tasks that `close` stops, and each worker
needs a thread of its own. A method without a functional is refused (`dft:`), as is a grid of another
element type. A meta-GGA adds the τ term of [`xc_gradient!`](@ref); the buffers are the same.

After a call the two terms of the gradient are in `ws.xc` (the basis functions and the density
at fixed weights) and `ws.xc_weight` (the Becke weights), `natom × 3` each.
"""
struct XCGradientWorkspace{T <: AbstractFloat, J <: _XCGradJob{T}}
    spec::XCSpec
    job::J
    pool::Union{Nothing, ChunkWorkers{J}}
    nworkers::Int
    xc::Matrix{T}
    xc_weight::Matrix{T}
end

function XCGradientWorkspace{T}(
        spec::XCSpec, grid::MolecularGrid, bs::BasisSet, mol::Molecule; nworkers::Integer = 1
    ) where {T <: AbstractFloat}
    if !(spec.family in (:lda, :gga, :mgga))
        throw(ArgumentError(@msg("dft: the exchange-correlation gradient supports the families lda, gga and mgga, not $(spec.family) (method $(spec.name))")))
    end
    nworkers >= 1 || throw(ArgumentError(@msg("dft: nworkers must be at least 1, got $nworkers")))
    grid isa MolecularGrid{T} ||
        throw(ArgumentError(@msg("dft: the grid is a MolecularGrid{$(string(eltype(grid.weights)))} but the workspace is for $(string(T))")))
    nat = length(mol.atoms)
    nw = Int(nworkers)
    f = spec.functional
    workers = [_xc_grad_worker(T, f, bs.nao, grid.max_batch, nat) for _ in 1:nw]
    ao_atom = zeros(Int, bs.nao)
    for sh in bs.shells, i in 1:ncart(sh.l)
        ao_atom[sh.ao_offset + i] = sh.atom
    end
    job = _XCGradJob{T, typeof(f), typeof(bs), typeof(mol), eltype(workers)}(
        f, grid, bs, mol, zeros(T, bs.nao, bs.nao), zeros(T, bs.nao, bs.nao), [1], ao_atom, [true], workers,
    )
    xc, xcw = zeros(T, nat, 3), zeros(T, nat, 3)
    pool = nw > 1 ? ChunkWorkers{typeof(job)}(nw) : nothing
    return XCGradientWorkspace{T, typeof(job)}(spec, job, pool, nw, xc, xcw)
end

XCGradientWorkspace(spec::XCSpec, grid::MolecularGrid{T}, bs::BasisSet, mol::Molecule; nworkers::Integer = 1) where {T} =
    XCGradientWorkspace{T}(spec, grid, bs, mol; nworkers)

function _xc_grad_worker(::Type{T}, f, nao::Int, max_batch::Int, natom::Int) where {T}
    batch = AOBatch{T}(nao, max_batch; derivatives = 2)
    out = _xc_outputs(f, batch, Val(_xc_family(f)))
    outu = _xc_outputs_spin(f, batch, Val(_xc_family(f)))
    return _XCGradWorker{T, typeof(out), typeof(outu)}(
        batch, out, outu, zeros(T, nao, max_batch), zeros(T, nao, max_batch, 3), zeros(T, 5, max_batch), zeros(T, max_batch),
        zeros(T, natom, 3), zeros(T, natom, 3), BeckeWorkspace{T}(natom),
    )
end

function Base.close(ws::XCGradientWorkspace)
    pool = ws.pool
    isnothing(pool) || close(pool)
    return nothing
end

# Chunk `c` of `n`: the batches of the worker `c` into its accumulators.
function chunk!(job::_XCGradJob{T}, ::Int, c::Int) where {T}
    w = job.workers[c]
    n = length(job.workers)
    fill!(w.G, zero(T))
    fill!(w.Gw, zero(T))
    for ib in c:n:length(job.grid.batches)
        _xc_gradient_batch!(w, job, ib)
    end
    return nothing
end

# `X = Pφ` and `X^j = P ∂_jφ` of the batch in `w.X` and `w.Xj`, for the density matrix `P` over the
# AOs in use.
function _xc_products!(w::_XCGradWorker{T}, P::AbstractMatrix) where {T}
    b = w.batch
    m, n = b.nφ, b.npts
    _gather_density_matrix!(b, P)
    mul!(view(w.X, 1:m, 1:n), view(b.P, 1:m, 1:m), ao_values(b))
    for j in 1:3
        mul!(view(w.Xj, 1:m, 1:n, j), view(b.P, 1:m, 1:m), ao_gradient(b, j))
    end
    return nothing
end

# The basis term and the Becke term of the batch `ib` into the accumulators of the worker `w`.
function _xc_gradient_batch!(w::_XCGradWorker{T}, job::_XCGradJob{T}, ib::Int) where {T}
    b = w.batch
    grid = job.grid
    r = grid.batches[ib]
    evaluate_aos!(b, job.bs, grid.points, r, grid.shell_lists[ib])
    n = b.npts
    fam = Val(family(job.f))
    if job.spin[1] == 1
        density!(b, job.P)
        _tau!(b, job.P, fam)
        outv = _output_views(w.out, n)
        _xc_eval!(outv, job.f, b, fam, Val(1))
        for p in 1:n
            wp = grid.weights[first(r) + p - 1]
            vs = 2 * wp * _vsigma(outv, p, fam)
            w.coef[1, p] = wp * outv.vrho[1, p]
            w.coef[2, p] = vs * b.gρ[1, p]
            w.coef[3, p] = vs * b.gρ[2, p]
            w.coef[4, p] = vs * b.gρ[3, p]
            w.coef[5, p] = wp * _vtau(outv, 1, p, fam)
        end
        _xc_products!(w, job.P)
        _xc_basis_term!(w.G, b, w.X, w.Xj, w.coef, job.ao_atom, grid.atom_of_point, r)
        _xc_tau_term!(w.G, b, w.Xj, w.coef, job.ao_atom, grid.atom_of_point, r, fam)
    else
        density!(b, job.P, job.Pβ)
        _tau!(b, job.P, job.Pβ, fam)
        outv = _output_views(w.outu, n)
        _xc_eval!(outv, job.f, b, fam, Val(2))
        for s in 1:2
            for p in 1:n
                wp = grid.weights[first(r) + p - 1]
                vaa, vab, vbb = _vsigma3(outv, p, fam)
                # The coefficients of ∇φ of spin s: 2 vσσσ ∇ρσ + vσαβ ∇ρσ'.
                vss, vso = s == 1 ? (vaa, vab) : (vbb, vab)
                w.coef[1, p] = wp * outv.vrho[s, p]
                for c in 1:3
                    w.coef[1 + c, p] = wp * (2 * vss * b.gρs[c, s, p] + vso * b.gρs[c, 3 - s, p])
                end
                w.coef[5, p] = wp * _vtau(outv, s, p, fam)
            end
            _xc_products!(w, s == 1 ? job.P : job.Pβ)
            _xc_basis_term!(w.G, b, w.X, w.Xj, w.coef, job.ao_atom, grid.atom_of_point, r)
            _xc_tau_term!(w.G, b, w.Xj, w.coef, job.ao_atom, grid.atom_of_point, r, fam)
        end
    end
    for p in 1:n
        w.c[p] = grid.weights[first(r) + p - 1] * (job.spin[1] == 1 ? _energy_density(w.out, p) : _energy_density(w.outu, p))
    end
    if job.weight[1]
        becke_weight_gradient_contract!(
            w.Gw, job.mol, view(grid.points, :, r), view(grid.atom_of_point, r), view(w.c, 1:n), w.bw,
        )
    end
    return nothing
end

_energy_density(out, p::Int) = out.e[1, p]

# Into `G` (`natom × 3`), for the points `r` of the batch `b` and the products `X = Pφ`, `Xj = P ∂_jφ`: each AO of
# atom A adds `−2 Σ_p [c_p ∂_kφ X + Σ_j g_jp (∂_k∂_jφ X + ∂_kφ X^j)]` to A and the same,
# negated, to the atom hosting the point; `c_p = coef[1, p]` and `g_jp = coef[1 + j, p]`.
function _xc_basis_term!(
        G::Matrix{T}, b::AOBatch{T}, X::Matrix{T}, Xj::Array{T, 3}, coef::Matrix{T}, ao_atom::Vector{Int}, hosts::Vector{Int}, r::UnitRange{Int},
    ) where {T}
    m = b.nφ
    for p in 1:b.npts
        host = hosts[first(r) + p - 1]
        cr, gx, gy, gz = coef[1, p], coef[2, p], coef[3, p], coef[4, p]
        s1 = zero(T)
        s2 = zero(T)
        s3 = zero(T)
        for μ in 1:m
            A = ao_atom[b.idx[μ]]
            x = X[μ, p]
            x1, x2, x3 = Xj[μ, p, 1], Xj[μ, p, 2], Xj[μ, p, 3]
            t1 = -2 * (
                cr * b.∇φ[μ, p, 1] * x + gx * (b.∇∇φ[μ, p, 1] * x + b.∇φ[μ, p, 1] * x1) +
                    gy * (b.∇∇φ[μ, p, 2] * x + b.∇φ[μ, p, 1] * x2) + gz * (b.∇∇φ[μ, p, 3] * x + b.∇φ[μ, p, 1] * x3)
            )
            t2 = -2 * (
                cr * b.∇φ[μ, p, 2] * x + gx * (b.∇∇φ[μ, p, 2] * x + b.∇φ[μ, p, 2] * x1) +
                    gy * (b.∇∇φ[μ, p, 4] * x + b.∇φ[μ, p, 2] * x2) + gz * (b.∇∇φ[μ, p, 5] * x + b.∇φ[μ, p, 2] * x3)
            )
            t3 = -2 * (
                cr * b.∇φ[μ, p, 3] * x + gx * (b.∇∇φ[μ, p, 3] * x + b.∇φ[μ, p, 3] * x1) +
                    gy * (b.∇∇φ[μ, p, 5] * x + b.∇φ[μ, p, 3] * x2) + gz * (b.∇∇φ[μ, p, 6] * x + b.∇φ[μ, p, 3] * x3)
            )
            G[A, 1] += t1
            G[A, 2] += t2
            G[A, 3] += t3
            s1 += t1
            s2 += t2
            s3 += t3
        end
        G[host, 1] -= s1
        G[host, 2] -= s2
        G[host, 3] -= s3
    end
    return nothing
end

# `v_τ` of spin `s` at the point `p`; zero for a functional without τ.
_vtau(outv, s::Int, p::Int, ::Union{Val{:lda}, Val{:gga}}) = zero(eltype(outv.e))
_vtau(outv, s::Int, p::Int, ::Val{:mgga}) = outv.vtau[s, p]

# A meta-GGA's τ = ½ Σ P_μν ∇φ_μ·∇φ_ν (PureXC's convention) depends on the basis centers through ∇φ_μ,
# whose derivative to the center of μ is −∂_k∇φ_μ: each AO of atom A adds `−Σ_j c_τ ∂_k∂_jφ_μ X^j_μ`
# to A and the same, negated, to the host of the point, with `c_τ = coef[5, p] = w_p v_τ`.
_xc_tau_term!(::Matrix, ::AOBatch, ::Array, ::Matrix, ::Vector{Int}, ::Vector{Int}, ::UnitRange{Int}, ::Union{Val{:lda}, Val{:gga}}) = nothing
function _xc_tau_term!(
        G::Matrix{T}, b::AOBatch{T}, Xj::Array{T, 3}, coef::Matrix{T}, ao_atom::Vector{Int}, hosts::Vector{Int}, r::UnitRange{Int}, ::Val{:mgga},
    ) where {T}
    for p in 1:b.npts
        host = hosts[first(r) + p - 1]
        ct = coef[5, p]
        s1 = zero(T)
        s2 = zero(T)
        s3 = zero(T)
        for μ in 1:b.nφ
            A = ao_atom[b.idx[μ]]
            x1, x2, x3 = Xj[μ, p, 1], Xj[μ, p, 2], Xj[μ, p, 3]
            t1 = -ct * (b.∇∇φ[μ, p, 1] * x1 + b.∇∇φ[μ, p, 2] * x2 + b.∇∇φ[μ, p, 3] * x3)
            t2 = -ct * (b.∇∇φ[μ, p, 2] * x1 + b.∇∇φ[μ, p, 4] * x2 + b.∇∇φ[μ, p, 5] * x3)
            t3 = -ct * (b.∇∇φ[μ, p, 3] * x1 + b.∇∇φ[μ, p, 5] * x2 + b.∇∇φ[μ, p, 6] * x3)
            G[A, 1] += t1
            G[A, 2] += t2
            G[A, 3] += t3
            s1 += t1
            s2 += t2
            s3 += t3
        end
        G[host, 1] -= s1
        G[host, 2] -= s2
        G[host, 3] -= s3
    end
    return nothing
end

# The shared checks and the run of the chunks; the terms are left in `ws.xc` and `ws.xc_weight` and
# added to `G`.
function _xc_gradient_run!(G::AbstractMatrix, ws::XCGradientWorkspace{T}, include_weight_derivative::Bool) where {T}
    ws.job.weight[1] = include_weight_derivative
    pool = ws.pool
    if isnothing(pool)
        chunk!(ws.job, 1, 1)
    else
        run_chunks!(pool, ws.job, 1, ws.nworkers)
    end
    nat = size(ws.xc, 1)
    o1, o2 = firstindex(G, 1) - 1, firstindex(G, 2) - 1
    for k in 1:3, a in 1:nat
        s = zero(T)
        sw = zero(T)
        for w in ws.job.workers
            s += w.G[a, k]
            sw += w.Gw[a, k]
        end
        ws.xc[a, k] = s
        ws.xc_weight[a, k] = sw
        G[o1 + a, o2 + k] += s + sw
    end
    return G
end

function _check_gradient_sizes(G::AbstractMatrix, nat::Int)
    (size(G, 1) == nat && size(G, 2) == 3) ||
        throw(DimensionMismatch(@msg("dft: G must be $nat × 3, got $(size(G, 1)) × $(size(G, 2))")))
    return nothing
end

"""
    xc_gradient!(G, ws::XCGradientWorkspace, P; include_weight_derivative = true) -> G

Add to `G` (`natom × 3`, indexed through its axes) the derivative of the exchange-correlation energy
`E_xc = Σ_p w_p e(ρ_p, σ_p)` of the closed-shell density matrix `P` (the total, `ρ = Σ P_μν φ_μ φ_ν`)
with respect to the nuclear coordinates, `P` held fixed. Each grid point moves with the atom whose
atomic grid made it, and the Becke weights follow the nuclei:

    dE/dX_A = −2 Σ_{μ∈A} Σ_p w_p [v_ρ ∂_kφ_μ X_μ + 2 v_σ Σ_j ρ_j (∂_k∂_jφ_μ X_μ + ∂_kφ_μ X^j_μ)]
              (moved by the host of p: the same term negated) + Σ_p e_p ∂w_p/∂X_A,

with `X = Pφ` and `X^j = P ∂_jφ`. A meta-GGA adds `−Σ_{μ∈A} Σ_p w_p v_τ Σ_j ∂_k∂_jφ_μ X^j_μ` (and
its negative on the host), the derivative of `τ = ½ Σ P_μν ∇φ_μ·∇φ_ν`. Every term is added to one atom and subtracted from another, so
the rows of `G` sum to zero up to rounding. With `include_weight_derivative = false` the Becke
term is dropped; it is not negligible, and the result then differs from the derivative of `E_xc`.
The two terms are left in `ws.xc` and `ws.xc_weight`.

The batches are split over the workers in a fixed way and each worker has its own accumulators,
reduced in worker order, so the result is the same in every run at a fixed number of workers.
`P` is copied through its axes; a view or an offset array gives the same result as an `Array`.
Throws a `DimensionMismatch` for a `P` that is not `nao × nao` or a `G` that is not `natom × 3`.
"""
function xc_gradient!(G::AbstractMatrix, ws::XCGradientWorkspace, P::AbstractMatrix; include_weight_derivative::Bool = true)
    _check_square(P, size(ws.job.P, 1), "the density matrix")
    _check_gradient_sizes(G, size(ws.xc, 1))
    _copy_through_axes!(ws.job.P, P)
    ws.job.spin[1] = 1
    return _xc_gradient_run!(G, ws, include_weight_derivative)
end

"""
    xc_gradient!(G, ws::XCGradientWorkspace, Pα, Pβ; include_weight_derivative = true) -> G

The gradient for separate spin density matrices: each spin contributes the closed-shell term with
its own `X^σ = P^σ φ` and the coefficients `v_ρσ` and `2 v_σσσ ∇ρσ + v_σαβ ∇ρσ'`, the Becke term is
the same, and with `Pα = Pβ = P/2` the result is that of `P`. The terms are left in `ws.xc` and
`ws.xc_weight`.
"""
function xc_gradient!(
        G::AbstractMatrix, ws::XCGradientWorkspace, Pα::AbstractMatrix, Pβ::AbstractMatrix; include_weight_derivative::Bool = true
    )
    nao = size(ws.job.P, 1)
    _check_square(Pα, nao, "the α density matrix")
    _check_square(Pβ, nao, "the β density matrix")
    _check_gradient_sizes(G, size(ws.xc, 1))
    _copy_through_axes!(ws.job.P, Pα)
    _copy_through_axes!(ws.job.Pβ, Pβ)
    ws.job.spin[1] = 2
    return _xc_gradient_run!(G, ws, include_weight_derivative)
end
