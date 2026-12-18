# The nuclear gradient of the exchange-correlation energy at a fixed density matrix.

# The buffers of one worker: its AO batch with second derivatives, the PureXC outputs, the products
# `X^j = P ∂_jφ` (`nao × max_batch × 3`), the weights `c_p = w_p e_p` of the Becke term, the
# accumulators of the basis term and of the weight term (`natom × 3`), and the Becke workspace.
struct _XCGradWorker{T <: AbstractFloat, O}
    batch::AOBatch{T}
    out::O
    Xj::Array{T, 3}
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
needs a thread of its own. A functional of the meta-GGA family is refused (`dft:`), as is a method
without a functional, and a grid of another element type.

After a call the two terms of the gradient are in `ws.xc` (the basis functions and the density
at fixed weights) and `ws.xc_weight` (the Becke weights), `natom × 3` each.
"""
struct XCGradientWorkspace{T <: AbstractFloat, J <: _XCGradJob{T}, K}
    spec::XCSpec
    job::J
    pool::K
    nworkers::Int
    xc::Matrix{T}
    xc_weight::Matrix{T}
end

function XCGradientWorkspace{T}(
        spec::XCSpec, grid::MolecularGrid, bs::BasisSet, mol::Molecule; nworkers::Integer = 1
    ) where {T <: AbstractFloat}
    if !(spec.family in (:lda, :gga))
        throw(ArgumentError(@msg("dft: the exchange-correlation gradient supports the families lda and gga, not $(spec.family) (method $(spec.name))")))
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
        f, grid, bs, mol, zeros(T, bs.nao, bs.nao), ao_atom, [true], workers,
    )
    xc, xcw = zeros(T, nat, 3), zeros(T, nat, 3)
    if nw > 1
        return XCGradientWorkspace{T, typeof(job), ChunkWorkers{typeof(job)}}(spec, job, ChunkWorkers{typeof(job)}(nw), nw, xc, xcw)
    end
    return XCGradientWorkspace{T, typeof(job), Nothing}(spec, job, nothing, nw, xc, xcw)
end

XCGradientWorkspace(spec::XCSpec, grid::MolecularGrid{T}, bs::BasisSet, mol::Molecule; nworkers::Integer = 1) where {T} =
    XCGradientWorkspace{T}(spec, grid, bs, mol; nworkers)

function _xc_grad_worker(::Type{T}, f, nao::Int, max_batch::Int, natom::Int) where {T}
    batch = AOBatch{T}(nao, max_batch; derivatives = 2)
    out = _xc_outputs(f, batch, Val(family(f)))
    return _XCGradWorker{T, typeof(out)}(
        batch, out, zeros(T, nao, max_batch, 3), zeros(T, max_batch), zeros(T, natom, 3), zeros(T, natom, 3), BeckeWorkspace{T}(natom),
    )
end

Base.close(ws::XCGradientWorkspace) = (isnothing(ws.pool) || close(ws.pool); nothing)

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

# The index of the second derivative `∂_k ∂_j φ` in the component order xx, xy, xz, yy, yz, zz.
@inline _hess_index(k::Int, j::Int) = k == j ? (k == 1 ? 1 : k == 2 ? 4 : 6) : (k + j == 3 ? 2 : k + j == 4 ? 3 : 5)

# The basis term of the batch `ib`, and with the weight term enabled the Becke term, into the
# accumulators of the worker `w`. Each AO of atom A adds `−2 Σ_p w_p [v_ρ ∂_kφ X + 2 v_σ Σ_j ρ_j
# (∂_k∂_jφ X + ∂_kφ X^j)]` to A and the same, negated, to the atom hosting the point.
function _xc_gradient_batch!(w::_XCGradWorker{T}, job::_XCGradJob{T}, ib::Int) where {T}
    b = w.batch
    grid = job.grid
    r = grid.batches[ib]
    evaluate_aos!(b, job.bs, grid.points, r, grid.shell_lists[ib])
    density!(b, job.P)
    n, m = b.npts, b.nφ
    outv = _output_views(w.out, n)
    fam = Val(family(job.f))
    _xc_eval!(outv, job.f, b, fam, Val(1))
    for j in 1:3
        mul!(view(w.Xj, 1:m, 1:n, j), view(b.P, 1:m, 1:m), ao_gradient(b, j))
    end
    _xc_basis_term!(w, job, r, outv, fam)
    for p in 1:n
        w.c[p] = grid.weights[first(r) + p - 1] * outv.e[1, p]
    end
    if job.weight[1]
        becke_weight_gradient_contract!(
            w.Gw, job.mol, view(grid.points, :, r), view(grid.atom_of_point, r), view(w.c, 1:n), w.bw,
        )
    end
    return nothing
end

function _xc_basis_term!(w::_XCGradWorker{T}, job::_XCGradJob{T}, r, outv, fam) where {T}
    b = w.batch
    grid = job.grid
    m = b.nφ
    X = b.X
    for p in 1:b.npts
        wp = grid.weights[first(r) + p - 1]
        host = grid.atom_of_point[first(r) + p - 1]
        cr = wp * outv.vrho[1, p]
        vs = _vsigma(outv, p, fam)
        gx = 2 * wp * vs * b.gρ[1, p]
        gy = 2 * wp * vs * b.gρ[2, p]
        gz = 2 * wp * vs * b.gρ[3, p]
        s1 = zero(T)
        s2 = zero(T)
        s3 = zero(T)
        for μ in 1:m
            A = job.ao_atom[b.idx[μ]]
            x = X[μ, p]
            x1, x2, x3 = w.Xj[μ, p, 1], w.Xj[μ, p, 2], w.Xj[μ, p, 3]
            t1 = -2 * (cr * b.∇φ[μ, p, 1] * x + gx * (b.∇∇φ[μ, p, 1] * x + b.∇φ[μ, p, 1] * x1) +
                gy * (b.∇∇φ[μ, p, 2] * x + b.∇φ[μ, p, 1] * x2) + gz * (b.∇∇φ[μ, p, 3] * x + b.∇φ[μ, p, 1] * x3))
            t2 = -2 * (cr * b.∇φ[μ, p, 2] * x + gx * (b.∇∇φ[μ, p, 2] * x + b.∇φ[μ, p, 2] * x1) +
                gy * (b.∇∇φ[μ, p, 4] * x + b.∇φ[μ, p, 2] * x2) + gz * (b.∇∇φ[μ, p, 5] * x + b.∇φ[μ, p, 2] * x3))
            t3 = -2 * (cr * b.∇φ[μ, p, 3] * x + gx * (b.∇∇φ[μ, p, 3] * x + b.∇φ[μ, p, 3] * x1) +
                gy * (b.∇∇φ[μ, p, 5] * x + b.∇φ[μ, p, 3] * x2) + gz * (b.∇∇φ[μ, p, 6] * x + b.∇φ[μ, p, 3] * x3))
            w.G[A, 1] += t1
            w.G[A, 2] += t2
            w.G[A, 3] += t3
            s1 += t1
            s2 += t2
            s3 += t3
        end
        w.G[host, 1] -= s1
        w.G[host, 2] -= s2
        w.G[host, 3] -= s3
    end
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

with `X = Pφ` and `X^j = P ∂_jφ`. Every term is added to one atom and subtracted from another, so
the rows of `G` sum to zero up to rounding. With `include_weight_derivative = false` the Becke
term is dropped; it is not negligible, and the result then differs from the derivative of `E_xc`.
The two terms are left in `ws.xc` and `ws.xc_weight`.

The batches are split over the workers in a fixed way and each worker has its own accumulators,
reduced in worker order, so the result is the same in every run at a fixed number of workers.
`P` is copied through its axes; a view or an offset array gives the same result as an `Array`.
Throws a `DimensionMismatch` for a `P` that is not `nao × nao` or a `G` that is not `natom × 3`.
"""
function xc_gradient!(G::AbstractMatrix, ws::XCGradientWorkspace{T}, P::AbstractMatrix; include_weight_derivative::Bool = true) where {T}
    nao = size(ws.job.P, 1)
    nat = size(ws.xc, 1)
    _check_square(P, nao, "the density matrix")
    (size(G, 1) == nat && size(G, 2) == 3) ||
        throw(DimensionMismatch(@msg("dft: G must be $nat × 3, got $(size(G, 1)) × $(size(G, 2))")))
    _copy_through_axes!(ws.job.P, P)
    ws.job.weight[1] = include_weight_derivative
    if isnothing(ws.pool)
        chunk!(ws.job, 1, 1)
    else
        run_chunks!(ws.pool, ws.job, 1, ws.nworkers)
    end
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
