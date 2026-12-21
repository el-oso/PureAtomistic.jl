# Second-order exchange-correlation terms: the kernel contracted with perturbed density matrices.

# The buffers of one worker: an `_XCWorker` whose PureXC outputs are of order 2 (its batch, derivative
# blocks `B`, `Bβ`, block `M`, τ weights and gradient block are used as `xc_energy_potential!` uses
# them; its `V`, `Vβ` and `energy` are empty), the perturbed densities of the batch (`r1`: `ρ¹` per
# spin, `g1`: `∇ρ¹` as `3 × spin × point`, `t1`: `τ¹` per spin) and one `nao × nao` accumulator per
# density of a block.
struct _XCSecondWorker{T <: AbstractFloat, W <: _XCWorker{T}}
    base::W
    r1::Matrix{T}
    g1::Array{T, 3}
    t1::Matrix{T}
    acc::Vector{Matrix{T}}
end

# What a chunk reads: the functional, the grid, the basis, the molecule, private copies of the
# density matrices (`P` the total for `spin[1] == 1`, α for 2; `Pβ` the β matrix), the number `nd[1]` of perturbed
# densities of the current block and their copies `D` (restricted: `D[1:nd]`; unrestricted: α in
# `D[1:nd]`, β in `D[nd+1:2nd]`), and the workers; chunk `c` of `n` takes the batches
# `c, c + n, c + 2n, …`, a fixed split.
struct _XCSecondJob{T <: AbstractFloat, F, B <: BasisSet, M <: Molecule, W <: _XCSecondWorker{T}}
    f::F
    grid::MolecularGrid{T}
    bs::B
    mol::M
    P::Matrix{T}
    Pβ::Matrix{T}
    spin::Vector{Int}
    nd::Vector{Int}
    D::Vector{Matrix{T}}
    workers::Vector{W}
end

"""
    XCSecondWorkspace{T}(spec::XCSpec, grid::MolecularGrid{T}, bs, mol; nworkers = 1, nmax = 8)

The workspace of [`xc_kernel_contract!`](@ref) for the functional of `spec` (family `:lda`, `:gga` or
`:mgga`) on `grid`, the grid the SCF integrated on, for the basis `bs` of the molecule `mol`.
Each worker holds an [`AOBatch`](@ref) with first derivatives, the order-2 PureXC outputs of a
batch, and `m = max(nmax, 2)` accumulators of `nao × nao`; the job holds `m` copies of perturbed
density matrices. In all, `(nworkers + 1) · m · nao² · sizeof(T)` bytes besides the batch buffers of
[`XCWorkspace`](@ref), so `nmax` sets the memory. A call contracts `nmax` restricted densities (or
`max(nmax ÷ 2, 1)` spin pairs) per pass over the grid, so more densities take more passes; each
density is contracted on its own, and `nmax` changes the time, not the result. `mol` must be the
molecule of `bs` and `grid`: the same atom count, and each shell centered on its atom. With `nworkers > 1` it starts a pool of `nworkers - 1`
worker tasks that `close` stops, and each worker needs a thread of its own.
"""
struct XCSecondWorkspace{T <: AbstractFloat, J <: _XCSecondJob{T}}
    spec::XCSpec
    job::J
    pool::Union{Nothing, ChunkWorkers{J}}
    nworkers::Int
    nmax::Int
end

function XCSecondWorkspace{T}(
        spec::XCSpec, grid::MolecularGrid, bs::BasisSet, mol::Molecule; nworkers::Integer = 1, nmax::Integer = 8
    ) where {T <: AbstractFloat}
    if !(spec.family in (:lda, :gga, :mgga))
        throw(ArgumentError(@msg("dft: the exchange-correlation kernel supports the families lda, gga and mgga, not $(spec.family) (method $(spec.name))")))
    end
    nworkers >= 1 || throw(ArgumentError(@msg("dft: nworkers must be at least 1, got $nworkers")))
    nmax >= 1 || throw(ArgumentError(@msg("dft: nmax must be at least 1, got $nmax")))
    grid isa MolecularGrid{T} ||
        throw(ArgumentError(@msg("dft: the grid is a MolecularGrid{$(string(eltype(grid.weights)))} but the workspace is for $(string(T))")))
    _check_molecule(grid, bs, mol)
    nw, nm, nao = Int(nworkers), Int(nmax), bs.nao
    f = spec.functional
    workers = [_xc_second_worker(T, f, nao, grid.max_batch, max(nm, 2)) for _ in 1:nw]
    D = [zeros(T, nao, nao) for _ in 1:max(nm, 2)]
    job = _XCSecondJob{T, typeof(f), typeof(bs), typeof(mol), eltype(workers)}(
        f, grid, bs, mol, zeros(T, nao, nao), zeros(T, nao, nao), [1], [0], D, workers,
    )
    pool = nw > 1 ? ChunkWorkers{typeof(job)}(nw) : nothing
    return XCSecondWorkspace{T, typeof(job)}(spec, job, pool, nw, nm)
end

XCSecondWorkspace(spec::XCSpec, grid::MolecularGrid{T}, bs::BasisSet, mol::Molecule; nworkers::Integer = 1, nmax::Integer = 8) where {T} =
    XCSecondWorkspace{T}(spec, grid, bs, mol; nworkers, nmax)

# `mol` against the basis and the grid: every shell on an atom of `mol` at that atom's position (to
# `sqrt(eps)` relative, so a Float32 basis of a Float64 molecule passes), every grid point hosted by an
# atom of `mol`.
function _check_molecule(grid::MolecularGrid{T}, bs::BasisSet, mol::Molecule) where {T}
    nat = length(mol.atoms)
    for sh in bs.shells
        1 <= sh.atom <= nat ||
            throw(ArgumentError(@msg("dft: a shell of the basis is on atom $(sh.atom), but the molecule has $nat atoms")))
        pos = mol.atoms[firstindex(mol.atoms) + sh.atom - 1].position
        for c in 1:3
            isapprox(T(sh.center[c]), T(pos[c]); rtol = sqrt(eps(T)), atol = sqrt(eps(T))) ||
                throw(ArgumentError(@msg("dft: a shell of atom $(sh.atom) is centered at $(Float64(sh.center[c])) in coordinate $c, but the atom is at $(Float64(pos[c]))")))
        end
    end
    for a in grid.atom_of_point
        1 <= a <= nat ||
            throw(ArgumentError(@msg("dft: a grid point is hosted by atom $a, but the molecule has $nat atoms")))
    end
    return nothing
end

_kernel_outputs(f, b::AOBatch, ::Val{:lda}) = xc_outputs(f, Val(2), b.ρ)
_kernel_outputs(f, b::AOBatch, ::Val{:gga}) = xc_outputs(f, Val(2), b.ρ, b.σ)
_kernel_outputs(f, b::AOBatch, ::Val{:mgga}) = xc_outputs(f, Val(2), b.ρ, b.σ, b.τ)
_kernel_outputs_spin(f, b::AOBatch, ::Val{:lda}) = xc_outputs(f, Val(2), b.ρs)
_kernel_outputs_spin(f, b::AOBatch, ::Val{:gga}) = xc_outputs(f, Val(2), b.ρs, b.σs)
_kernel_outputs_spin(f, b::AOBatch, ::Val{:mgga}) = xc_outputs(f, Val(2), b.ρs, b.σs, b.τs)
_kernel_outputs(f, ::AOBatch, ::Val{F}) where {F} = throw(_xc_family_error(F))
_kernel_outputs_spin(f, ::AOBatch, ::Val{F}) where {F} = throw(_xc_family_error(F))

function _xc_second_worker(::Type{T}, f, nao::Int, max_batch::Int, nmax::Int) where {T}
    batch = AOBatch{T}(nao, max_batch)
    fam = Val(_xc_family(f))
    out = _kernel_outputs(f, batch, fam)
    outu = _kernel_outputs_spin(f, batch, fam)
    mg = _xc_family(f) === :mgga
    base = _XCWorker{T, typeof(out), typeof(outu)}(
        batch, out, outu, zeros(T, nao, max_batch), zeros(T, nao, max_batch), zeros(T, nao, nao),
        zeros(T, mg ? 2 : 0, mg ? max_batch : 0), zeros(T, mg ? nao : 0, mg ? max_batch : 0),
        zeros(T, 0, 0), zeros(T, 0, 0), zeros(T, 1),
    )
    return _XCSecondWorker{T, typeof(base)}(
        base, zeros(T, 2, max_batch), zeros(T, 3, 2, max_batch), zeros(T, 2, max_batch), [zeros(T, nao, nao) for _ in 1:nmax],
    )
end

function Base.close(ws::XCSecondWorkspace)
    pool = ws.pool
    isnothing(pool) || close(pool)
    return nothing
end

# Chunk `c` of `n`: the batches of the worker `c` into its accumulators.
function chunk!(job::_XCSecondJob{T}, ::Int, c::Int) where {T}
    w = job.workers[c]
    n = length(job.workers)
    for k in 1:(job.spin[1] * job.nd[1])
        fill!(w.acc[k], zero(T))
    end
    for ib in c:n:length(job.grid.batches)
        job.spin[1] == 1 ? _kernel_batch!(w, job, ib) : _kernel_batch_spin!(w, job, ib)
    end
    return nothing
end

# The columns `1:n` of each PureXC output.
_kernel_views(out::NamedTuple, n::Int) = map(a -> view(a, :, 1:n), out)

_xc_eval2!(outv, f, b::AOBatch, ::Val{:lda}, s::Val) = xc_evaluate!(outv, f, Val(2), batch_rho(b, s))
_xc_eval2!(outv, f, b::AOBatch, ::Val{:gga}, s::Val) = xc_evaluate!(outv, f, Val(2), batch_rho(b, s), batch_sigma(b, s))
_xc_eval2!(outv, f, b::AOBatch, ::Val{:mgga}, s::Val) =
    xc_evaluate!(outv, f, Val(2), batch_rho(b, s), batch_sigma(b, s), batch_tau(b, s))

# `ρ¹`, `∇ρ¹` and, for a meta-GGA, `τ¹` of the perturbed density matrix `D` into the row `s` of the
# worker's buffers. `D` is any symmetric matrix, so its density is not clipped.
function _perturbed_density!(w::_XCSecondWorker, b::AOBatch, D::Matrix, s::Int, fam::Val)
    _gather_density_matrix!(b, D)
    _apply_density_matrix!(b, ao_values(b))
    _density_pass!(view(w.r1, s, :), view(w.g1, :, s, :), b)
    _perturbed_tau!(w, b, s, fam)
    return nothing
end
_perturbed_tau!(::_XCSecondWorker, ::AOBatch, ::Int, ::Union{Val{:lda}, Val{:gga}}) = nothing
_perturbed_tau!(w::_XCSecondWorker, b::AOBatch, s::Int, ::Val{:mgga}) = _tau_pass!(view(w.t1, s, :), b)

# The second derivatives of `e` at the point `p`: PureXC's row `i` of the block of the inputs named,
# zero for a family without them.
_f2rs(o, i::Int, p::Int, ::Val{:lda}) = zero(eltype(o.e))
_f2rs(o, i::Int, p::Int, ::Union{Val{:gga}, Val{:mgga}}) = o.v2rhosigma[i, p]
_f2ss(o, i::Int, p::Int, ::Val{:lda}) = zero(eltype(o.e))
_f2ss(o, i::Int, p::Int, ::Union{Val{:gga}, Val{:mgga}}) = o.v2sigma2[i, p]
_f2rt(o, i::Int, p::Int, ::Union{Val{:lda}, Val{:gga}}) = zero(eltype(o.e))
_f2rt(o, i::Int, p::Int, ::Val{:mgga}) = o.v2rhotau[i, p]
_f2st(o, i::Int, p::Int, ::Union{Val{:lda}, Val{:gga}}) = zero(eltype(o.e))
_f2st(o, i::Int, p::Int, ::Val{:mgga}) = o.v2sigmatau[i, p]
_f2tt(o, i::Int, p::Int, ::Union{Val{:lda}, Val{:gga}}) = zero(eltype(o.e))
_f2tt(o, i::Int, p::Int, ::Val{:mgga}) = o.v2tau2[i, p]

# The row of the pair `(a, b)` among the multisets of size 2 over `n` inputs in lexicographic order.
function _pair_row(a::Int, b::Int, n::Int)
    i, j = minmax(a, b)
    return (i - 1) * n - ((i - 1) * (i - 2)) ÷ 2 + (j - i + 1)
end

# The first-order change of `v_ρ`, `v_σ` and `v_τ` at the point `p` along the perturbed inputs
# `ρ1` (one entry per spin), `σ1` (1 or 3) and `τ1` (one per spin), in PureXC's layout: `v2rhosigma`
# row `(a − 1) nσ + c`, `v2rhotau` row `(a − 1) nτ + t`, `v2sigmatau` row `(c − 1) nτ + t`.
function _dv_rho(o, a::Int, p::Int, ρ1::NTuple{N}, σ1::NTuple{M}, τ1::NTuple{N}, fam::Val) where {N, M}
    s = zero(eltype(o.e))
    for b in 1:N
        s += o.v2rho2[_pair_row(a, b, N), p] * ρ1[b]
    end
    for c in 1:M
        s += _f2rs(o, (a - 1) * M + c, p, fam) * σ1[c]
    end
    for t in 1:N
        s += _f2rt(o, (a - 1) * N + t, p, fam) * τ1[t]
    end
    return s
end

function _dv_sigma(o, c::Int, p::Int, ρ1::NTuple{N}, σ1::NTuple{M}, τ1::NTuple{N}, fam::Val) where {N, M}
    s = zero(eltype(o.e))
    for a in 1:N
        s += _f2rs(o, (a - 1) * M + c, p, fam) * ρ1[a]
    end
    for d in 1:M
        s += _f2ss(o, _pair_row(c, d, M), p, fam) * σ1[d]
    end
    for t in 1:N
        s += _f2st(o, (c - 1) * N + t, p, fam) * τ1[t]
    end
    return s
end

function _dv_tau(o, t::Int, p::Int, ρ1::NTuple{N}, σ1::NTuple{M}, τ1::NTuple{N}, fam::Val) where {N, M}
    s = zero(eltype(o.e))
    for a in 1:N
        s += _f2rt(o, (a - 1) * N + t, p, fam) * ρ1[a]
    end
    for c in 1:M
        s += _f2st(o, (c - 1) * N + t, p, fam) * σ1[c]
    end
    for u in 1:N
        s += _f2tt(o, _pair_row(t, u, N), p, fam) * τ1[u]
    end
    return s
end

# The τ weight `¼ w δv_τ` of spin `s` at the point `p`, for a meta-GGA only.
_kernel_tau_weight!(::_XCWorker, ::Int, ::Int, x, ::Union{Val{:lda}, Val{:gga}}) = nothing
function _kernel_tau_weight!(w::_XCWorker, s::Int, p::Int, x, ::Val{:mgga})
    w.wτ[s, p] = x / 4
    return nothing
end

_tau1(w::_XCSecondWorker{T}, s::Int, p::Int, ::Union{Val{:lda}, Val{:gga}}) where {T} = zero(T)
_tau1(w::_XCSecondWorker, s::Int, p::Int, ::Val{:mgga}) = w.t1[s, p]

# The kernel blocks of the batch `ib` for each density of the block, closed shell: with
# `σ¹ = 2∇ρ·∇ρ¹`, the derivative block holds `δv_ρ φ/2 + (2 δv_σ ∇ρ + 2 v_σ ∇ρ¹)·∇φ` and the τ weight
# `¼ w δv_τ`, the change of the potential blocks of `xc_energy_potential!`.
function _kernel_batch!(w::_XCSecondWorker{T}, job::_XCSecondJob{T}, ib::Int) where {T}
    base = w.base
    b = base.batch
    r = job.grid.batches[ib]
    evaluate_aos!(b, job.bs, job.grid.points, r, job.grid.shell_lists[ib])
    density!(b, job.P)
    fam = Val(family(job.f))
    _tau!(b, job.P, fam)
    n = b.npts
    o = _kernel_views(base.out, n)
    _xc_eval2!(o, job.f, b, fam, Val(1))
    m = b.nφ
    for k in 1:job.nd[1]
        _perturbed_density!(w, b, job.D[k], 1, fam)
        for p in 1:n
            wp = job.grid.weights[first(r) + p - 1]
            gx, gy, gz = b.gρ[1, p], b.gρ[2, p], b.gρ[3, p]
            hx, hy, hz = w.g1[1, 1, p], w.g1[2, 1, p], w.g1[3, 1, p]
            ρ1 = (w.r1[1, p],)
            σ1 = (2 * (gx * hx + gy * hy + gz * hz),)
            τ1 = (_tau1(w, 1, p, fam),)
            dr = _dv_rho(o, 1, p, ρ1, σ1, τ1, fam)
            ds = 2 * _dv_sigma(o, 1, p, ρ1, σ1, τ1, fam)
            vs = 2 * _vsigma(o, p, fam)
            cx, cy, cz = ds * gx + vs * hx, ds * gy + vs * hy, ds * gz + vs * hz
            _kernel_tau_weight!(base, 1, p, wp * _dv_tau(o, 1, p, ρ1, σ1, τ1, fam), fam)
            for μ in 1:m
                base.B[μ, p] = wp * (dr * b.φ[μ, p] / 2 + cx * b.∇φ[μ, p, 1] + cy * b.∇φ[μ, p, 2] + cz * b.∇φ[μ, p, 3])
            end
        end
        _scatter_block!(w.acc[k], base, base.B, b, n, 1, fam)
    end
    return nothing
end

# The same for separate spin densities. With `σ¹ = (2∇ρα·∇ρα¹, ∇ρα¹·∇ρβ + ∇ρα·∇ρβ¹, 2∇ρβ·∇ρβ¹)` the
# block of spin α holds `δv_ρα φ/2 + (2 δv_σαα ∇ρα + 2 v_σαα ∇ρα¹ + δv_σαβ ∇ρβ + v_σαβ ∇ρβ¹)·∇φ`, and
# that of β the same with the spins exchanged.
function _kernel_batch_spin!(w::_XCSecondWorker{T}, job::_XCSecondJob{T}, ib::Int) where {T}
    base = w.base
    b = base.batch
    r = job.grid.batches[ib]
    evaluate_aos!(b, job.bs, job.grid.points, r, job.grid.shell_lists[ib])
    density!(b, job.P, job.Pβ)
    fam = Val(family(job.f))
    _tau!(b, job.P, job.Pβ, fam)
    n = b.npts
    o = _kernel_views(base.outu, n)
    _xc_eval2!(o, job.f, b, fam, Val(2))
    m = b.nφ
    nd = job.nd[1]
    for k in 1:nd
        _perturbed_density!(w, b, job.D[k], 1, fam)
        _perturbed_density!(w, b, job.D[nd + k], 2, fam)
        for p in 1:n
            wp = job.grid.weights[first(r) + p - 1]
            ax, ay, az = b.gρs[1, 1, p], b.gρs[2, 1, p], b.gρs[3, 1, p]
            bx, by, bz = b.gρs[1, 2, p], b.gρs[2, 2, p], b.gρs[3, 2, p]
            hax, hay, haz = w.g1[1, 1, p], w.g1[2, 1, p], w.g1[3, 1, p]
            hbx, hby, hbz = w.g1[1, 2, p], w.g1[2, 2, p], w.g1[3, 2, p]
            ρ1 = (w.r1[1, p], w.r1[2, p])
            σ1 = (
                2 * (ax * hax + ay * hay + az * haz),
                hax * bx + hay * by + haz * bz + ax * hbx + ay * hby + az * hbz,
                2 * (bx * hbx + by * hby + bz * hbz),
            )
            τ1 = (_tau1(w, 1, p, fam), _tau1(w, 2, p, fam))
            dra = _dv_rho(o, 1, p, ρ1, σ1, τ1, fam)
            drb = _dv_rho(o, 2, p, ρ1, σ1, τ1, fam)
            dsaa = _dv_sigma(o, 1, p, ρ1, σ1, τ1, fam)
            dsab = _dv_sigma(o, 2, p, ρ1, σ1, τ1, fam)
            dsbb = _dv_sigma(o, 3, p, ρ1, σ1, τ1, fam)
            vaa, vab, vbb = _vsigma3(o, p, fam)
            cax = 2 * (dsaa * ax + vaa * hax) + dsab * bx + vab * hbx
            cay = 2 * (dsaa * ay + vaa * hay) + dsab * by + vab * hby
            caz = 2 * (dsaa * az + vaa * haz) + dsab * bz + vab * hbz
            cbx = 2 * (dsbb * bx + vbb * hbx) + dsab * ax + vab * hax
            cby = 2 * (dsbb * by + vbb * hby) + dsab * ay + vab * hay
            cbz = 2 * (dsbb * bz + vbb * hbz) + dsab * az + vab * haz
            _kernel_tau_weight!(base, 1, p, wp * _dv_tau(o, 1, p, ρ1, σ1, τ1, fam), fam)
            _kernel_tau_weight!(base, 2, p, wp * _dv_tau(o, 2, p, ρ1, σ1, τ1, fam), fam)
            for μ in 1:m
                φμ = b.φ[μ, p] / 2
                d1, d2, d3 = b.∇φ[μ, p, 1], b.∇φ[μ, p, 2], b.∇φ[μ, p, 3]
                base.B[μ, p] = wp * (dra * φμ + cax * d1 + cay * d2 + caz * d3)
                base.Bβ[μ, p] = wp * (drb * φμ + cbx * d1 + cby * d2 + cbz * d3)
            end
        end
        _scatter_block!(w.acc[k], base, base.B, b, n, 1, fam)
        _scatter_block!(w.acc[nd + k], base, base.Bβ, b, n, 2, fam)
    end
    return nothing
end

function _run_job!(ws::XCSecondWorkspace)
    pool = ws.pool
    if isnothing(pool)
        chunk!(ws.job, 1, 1)
    else
        run_chunks!(pool, ws.job, 1, ws.nworkers)
    end
    return nothing
end

# `V` overwritten by the sum over the workers of their accumulator `j`, in worker order, through the
# axes of `V`.
function _reduce_slot!(V::AbstractMatrix, ws::XCSecondWorkspace{T}, j::Int) where {T}
    nao = size(ws.job.P, 1)
    o1 = first(axes(V, 1)) - 1
    o2 = first(axes(V, 2)) - 1
    for c in 1:nao, i in 1:nao
        s = zero(T)
        for w in ws.job.workers
            s += w.acc[j][i, c]
        end
        V[o1 + i, o2 + c] = s
    end
    return nothing
end

function _check_stack(A::AbstractArray, nao::Int, what::String)
    (size(A, 1) == nao && size(A, 2) == nao) ||
        throw(DimensionMismatch(@msg("dft: $what must be $nao × $nao × K, got $(size(A, 1)) × $(size(A, 2)) × $(size(A, 3))")))
    return nothing
end

function _check_third_axes(V::AbstractArray, D::AbstractArray, what::String)
    axes(V, 3) == axes(D, 3) ||
        throw(DimensionMismatch(@msg("dft: $what must have the third axis of the densities, $(string(axes(D, 3))), got $(string(axes(V, 3)))")))
    return nothing
end

"""
    xc_kernel_contract!(V, ws::XCSecondWorkspace, P, D) -> V

The exchange-correlation kernel at the closed-shell density matrix `P` (the total) contracted with
each perturbed density matrix `D[:, :, k]`: `V[:, :, k]` is overwritten by the derivative of the
potential matrix of [`xc_energy_potential!`](@ref) along `D[:, :, k]`,

    V_k = d/dε V_xc[P + ε D_k] at ε = 0 = Σ_p w_p [δv_ρ φ_μφ_ν + (2 δv_σ ∇ρ + 2 v_σ ∇ρ¹)·∇(φ_μφ_ν)
          + ½ δv_τ ∇φ_μ·∇φ_ν],

with `ρ¹`, `∇ρ¹` and `τ¹` the density, gradient and kinetic-energy density of `D_k`, `σ¹ = 2∇ρ·∇ρ¹`
and `δv_x = Σ_y ∂²e/∂x∂y · y¹` from PureXC's order-2 derivatives (the τ terms only for a meta-GGA).
`D_k` is any symmetric matrix, its density is not clipped. The batches are split over the workers
as in `xc_energy_potential!` and reduced in worker order, so the result is the same in every run
at a fixed number of workers. `P`, `D` and `V` are read and written through their axes; `V` and `D`
share their third axis. Throws a `DimensionMismatch` for sizes that do not match the basis.
"""
function xc_kernel_contract!(V::AbstractArray{<:Any, 3}, ws::XCSecondWorkspace, P::AbstractMatrix, D::AbstractArray{<:Any, 3})
    job = ws.job
    nao = size(job.P, 1)
    _check_square(P, nao, "the density matrix")
    _check_stack(V, nao, "V")
    _check_stack(D, nao, "the perturbed densities")
    _check_third_axes(V, D, "V")
    _copy_through_axes!(job.P, P)
    job.spin[1] = 1
    ks = axes(D, 3)
    K = length(ks)
    for k0 in 0:ws.nmax:(K - 1)
        nd = min(ws.nmax, K - k0)
        job.nd[1] = nd
        for j in 1:nd
            _copy_through_axes!(job.D[j], view(D, :, :, ks[first(ks) + k0 + j - 1]))
        end
        _run_job!(ws)
        for j in 1:nd
            _reduce_slot!(view(V, :, :, ks[first(ks) + k0 + j - 1]), ws, j)
        end
    end
    return V
end

"""
    xc_kernel_contract!(Vα, Vβ, ws::XCSecondWorkspace, Pα, Pβ, Dα, Dβ) -> (Vα, Vβ)

The kernel at the spin density matrices `Pα`, `Pβ` contracted with the perturbed pairs
`(Dα[:, :, k], Dβ[:, :, k])`: `Vσ[:, :, k]` is the derivative of the potential `V^σ` of
[`xc_energy_potential!`](@ref) along the pair, with `σ¹ = (2∇ρα·∇ρα¹, ∇ρα¹·∇ρβ + ∇ρα·∇ρβ¹, 2∇ρβ·∇ρβ¹)`
and the spin-resolved second derivatives of PureXC. A pass over the grid contracts `max(nmax ÷ 2, 1)` pairs.
With `Pα = Pβ = P/2` and `Dα = Dβ = D/2`, `Vα = Vβ` is the closed-shell `V` of `(P, D)`.
"""
function xc_kernel_contract!(
        Vα::AbstractArray{<:Any, 3}, Vβ::AbstractArray{<:Any, 3}, ws::XCSecondWorkspace, Pα::AbstractMatrix, Pβ::AbstractMatrix,
        Dα::AbstractArray{<:Any, 3}, Dβ::AbstractArray{<:Any, 3},
    )
    job = ws.job
    nao = size(job.P, 1)
    _check_square(Pα, nao, "the α density matrix")
    _check_square(Pβ, nao, "the β density matrix")
    _check_stack(Vα, nao, "Vα")
    _check_stack(Vβ, nao, "Vβ")
    _check_stack(Dα, nao, "the α perturbed densities")
    _check_stack(Dβ, nao, "the β perturbed densities")
    _check_third_axes(Vα, Dα, "Vα")
    _check_third_axes(Vβ, Dα, "Vβ")
    _check_third_axes(Dβ, Dα, "Dβ")
    _copy_through_axes!(job.P, Pα)
    _copy_through_axes!(job.Pβ, Pβ)
    job.spin[1] = 2
    ks = axes(Dα, 3)
    K = length(ks)
    half = max(ws.nmax ÷ 2, 1)
    for k0 in 0:half:(K - 1)
        nd = min(half, K - k0)
        job.nd[1] = nd
        for j in 1:nd
            _copy_through_axes!(job.D[j], view(Dα, :, :, ks[first(ks) + k0 + j - 1]))
            _copy_through_axes!(job.D[nd + j], view(Dβ, :, :, ks[first(ks) + k0 + j - 1]))
        end
        _run_job!(ws)
        for j in 1:nd
            _reduce_slot!(view(Vα, :, :, ks[first(ks) + k0 + j - 1]), ws, j)
            _reduce_slot!(view(Vβ, :, :, ks[first(ks) + k0 + j - 1]), ws, nd + j)
        end
    end
    return Vα, Vβ
end
