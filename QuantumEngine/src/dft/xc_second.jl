# Second-order exchange-correlation terms at a fixed density matrix: the kernel contracted with
# perturbed density matrices, the nuclear derivative of the potential matrix and the nuclear Hessian
# of the energy.

# The buffers of one worker: an `_XCWorker` whose PureXC outputs are of order 2 and whose batch has
# AO second derivatives (its batch, derivative blocks `B`, `Bβ`, block `M`, τ weights and gradient
# block are used as `xc_energy_potential!` uses them; its `V`, `Vβ` and `energy` are empty), the
# perturbed densities of the batch (`r1`: `ρ¹` per spin, `g1`: `∇ρ¹` as `3 × spin × point`, `t1`:
# `τ¹` per spin) and one `nao × nao` accumulator per slot. For the nuclear derivatives: `X = Pφ` and
# `X^j = P ∂_jφ` (of α for spin densities, `Xβ` and `Xjβ` of β), the AO derivatives along one coordinate `φx` and `∇φx` (also the blocks `G_k` of the
# Hessian), the blocks `F_l` of the Hessian, the blocks `Bx` and `Bxβ`, the τ weights `wτx` (two rows per spin), the per-point
# coefficients `coef`, the AO third derivatives `D3` (xxx, xxy, xxz, xyy, xyz, xzz, yyy, yyz, yzz, zzz),
# the batch's atoms other than the host (`atoms`, `mark`) and the slot of each AO's atom in that list
# (`slot`, 0 on the host), the weight derivatives `Wd` (`point × 3natom`), the first-order densities
# `Z` and their kernel images `KZ` (`5 point × 3natom`), the first-order energy densities `E`, the
# products `Q`, the Hessian terms of the batch `Hb` and their sums `H` (`3natom × 3natom × 3`), the
# Becke workspace and its per-point buffers: the unit vectors `nu` from the atoms to the point and the inverses
# `nd` of their distances, the pair factors `pt`, the gradients `pg` of μ in the coordinates of each
# pair, the logarithmic derivatives `lam` and `kap` of the factors with respect to μ, the cell products
# `cellP`, the active cells `ci` with their weights `uc` and logarithmic gradients `G` (and the scaled
# copy `GM`, which also holds two further columns), and the first (`dw`, `dS`) and second (`S2`)
# derivatives of the host's weight. For the gradient of the potential: the per-point numbers `c` of the
# Becke term and the accumulators `Gb` and `Gw` of the basis and weight terms (`natom × 3`). `table` is the kernel table (`_kernel_table`)
# of one batch, for a workspace that does not keep the table of the grid.
struct _XCSecondWorker{T <: AbstractFloat, W <: _XCWorker{T}}
    base::W
    r1::Matrix{T}
    g1::Array{T, 3}
    t1::Matrix{T}
    acc::Vector{Matrix{T}}
    X::Matrix{T}
    Xj::Array{T, 3}
    Xβ::Matrix{T}
    Xjβ::Array{T, 3}
    φx::Matrix{T}
    ∇φx::Array{T, 3}
    F::Array{T, 3}
    Bx::Matrix{T}
    Bxβ::Matrix{T}
    wτx::Matrix{T}
    coef::Matrix{T}
    D3::Array{T, 3}
    atoms::Vector{Int}
    mark::Vector{Int}
    slot::Vector{Int}
    Wd::Matrix{T}
    Z::Matrix{T}
    KZ::Matrix{T}
    E::Matrix{T}
    Q::Matrix{T}
    Hb::Array{T, 3}
    H::Array{T, 3}
    bw::BeckeWorkspace{T}
    nu::Matrix{T}
    nd::Vector{T}
    pt::Matrix{T}
    pg::Array{T, 3}
    lam::Matrix{T}
    kap::Matrix{T}
    cellP::Vector{T}
    uc::Vector{T}
    ci::Vector{Int}
    G::Matrix{T}
    GM::Matrix{T}
    dS::Vector{T}
    dw::Vector{T}
    S2::Matrix{T}
    c::Vector{T}
    Gb::Matrix{T}
    Gw::Matrix{T}
    table::Matrix{T}
end

# What a chunk reads: the functional, the grid, the basis, the molecule, private copies of the
# density matrices (`P` the total for `spin[1] == 1`, α for 2; `Pβ` the β matrix), the number `nd[1]` of perturbed
# densities or coordinates of the current block, the copies `D` of the densities (restricted:
# `D[1:nd]`; unrestricted: α in `D[1:nd]`, β in `D[nd+1:2nd]`), the coordinate `cs[j]` of slot `j`
# (`3(atom − 1) + k`), the atom of each AO, what a chunk computes (`mode[1]`: 1 the kernel, 2 the
# potential derivative, 3 the Hessian, 4 the potential derivative traced with a density) and the workers; chunk `c` of `n` takes the batches
# `c, c + n, c + 2n, …`, a fixed split. `table` holds the kernel table of every point of the grid, or no point. `kind[1]` is the kernel that a
# contraction uses (0 none, 1 closed shell, 2 two spins, 3 the triplet of a closed shell) and `kind[2]` the one that `table` holds at the
# densities `P` and `Pβ`; `_set_density!` resets it when they change. `K` is `:all`, `:kernel` for a job that contracts the kernel and has none of the other
# terms, or `:gradient` for one that also has the traced gradient, so that the code of the rest is not compiled for its functional.
struct _XCSecondJob{T <: AbstractFloat, F, B <: BasisSet, M <: Molecule, W <: _XCSecondWorker{T}, K}
    f::F
    grid::MolecularGrid{T}
    bs::B
    mol::M
    P::Matrix{T}
    Pβ::Matrix{T}
    spin::Vector{Int}
    nd::Vector{Int}
    D::Vector{Matrix{T}}
    cs::Vector{Int}
    ao_atom::Vector{Int}
    mode::Vector{Int}
    kind::Vector{Int}
    table::Matrix{T}
    workers::Vector{W}
end

"""
    XCSecondWorkspace{T}(spec::XCSpec, grid::MolecularGrid{T}, bs, mol, terms = Val(:all); nworkers = 1, nmax = 8, keep = 0)

The workspace of [`xc_kernel_contract!`](@ref), [`xc_potential_derivative!`](@ref),
[`xc_potential_gradient!`](@ref) and [`xc_hessian_fixed!`](@ref) for the functional of `spec` (family `:lda`, `:gga` or `:mgga`) on
`grid`, the grid the SCF integrated on, for the basis `bs` of the molecule `mol`. Each worker holds
an [`AOBatch`](@ref) with second derivatives, the order-2 PureXC outputs of a batch, and
`m = max(nmax, 2)` accumulators of `nao × nao`; the job holds `m` copies of perturbed density
matrices. In all, `(nworkers + 1) · m · nao² · sizeof(T)` bytes besides the batch buffers, so `nmax`
sets the memory. A call contracts `nmax` restricted densities (or `max(nmax ÷ 2, 1)` spin pairs), or
differentiates the potential along `nmax` coordinates, per pass over the grid, so more take more
passes; each is formed on its own, and `nmax` changes the time, not the result.

With `keep = 1` the workspace keeps the kernel of a closed shell at every grid point, and with `keep = 2` that of two spin densities too, so that
[`xc_kernel_contract!`](@ref) evaluates the density of the ground state and the functional only when the density matrix has changed. [`xc_potential_gradient!`](@ref) reads the same kernel. This takes 2, 8 or 12 numbers per point for a closed shell and 5, 26 or 41 for two spins (LDA, GGA, meta-GGA), and
changes the time, not the result.

With `terms = Val(:kernel)` the workspace takes [`xc_kernel_contract!`](@ref) alone, with `Val(:gradient)` that and [`xc_potential_gradient!`](@ref); the other functions throw an
`ArgumentError`, and less code is compiled for each functional.

The batch buffers per worker, with `b` the largest batch and `N` the atom count: the AO arrays
(value, 3 first, 6 second and 10 third derivatives), the products `P^σφ`, `P^σ∂φ` of each spin and the
derivative blocks, `40 · nao · b`; the first-order densities and their kernel images, the
first-order energy densities and the weight derivatives, `22 · b · 3N`; the Hessian terms and the
Becke second-derivative scratch, about `130 N²` (the pair factors' second derivatives `36 N²` of
it); all times `sizeof(T)`. `mol` must be the molecule of `bs` and `grid`: the same atom count, and each
shell centered on its atom; each batch of `grid` holds the points of one atom (as
[`build_grid`](@ref) makes them). With `nworkers > 1` it starts a pool of `nworkers - 1` worker
tasks that `close` stops, and each worker needs a thread of its own.

After [`xc_hessian_fixed!`](@ref) its three terms are in `ws.hessian[:, :, t]` (`3N × 3N`), and after
[`xc_potential_gradient!`](@ref) its two in `ws.gradient[:, :, t]` (`N × 3`).
"""
struct XCSecondWorkspace{T <: AbstractFloat, J <: _XCSecondJob{T}}
    spec::XCSpec
    job::J
    pool::Union{Nothing, ChunkWorkers{J}}
    nworkers::Int
    nmax::Int
    hessian::Array{T, 3}
    gradient::Array{T, 3}
end

function XCSecondWorkspace{T}(
        spec::XCSpec, grid::MolecularGrid, bs::BasisSet, mol::Molecule, ::Val{K} = Val(:all); nworkers::Integer = 1, nmax::Integer = 8, keep::Integer = 0
    ) where {T <: AbstractFloat, K}
    if !(spec.family in (:lda, :gga, :mgga))
        throw(ArgumentError(@msg("dft: the exchange-correlation kernel supports the families lda, gga and mgga, not $(spec.family) (method $(spec.name))")))
    end
    nworkers >= 1 || throw(ArgumentError(@msg("dft: nworkers must be at least 1, got $nworkers")))
    nmax >= 1 || throw(ArgumentError(@msg("dft: nmax must be at least 1, got $nmax")))
    K in (:all, :kernel, :gradient) || throw(ArgumentError(@msg("dft: terms must be Val(:all), Val(:kernel) or Val(:gradient), got Val(:$K)")))
    0 <= keep <= 2 || throw(ArgumentError(@msg("dft: keep must be 0, 1 or 2, got $keep")))
    grid isa MolecularGrid{T} ||
        throw(ArgumentError(@msg("dft: the grid is a MolecularGrid{$(string(eltype(grid.weights)))} but the workspace is for $(string(T))")))
    _check_molecule(grid, bs, mol)
    nw, nm, nao = Int(nworkers), Int(nmax), bs.nao
    nat = length(mol.atoms)
    f = spec.functional
    workers = [_xc_second_worker(T, f, nao, grid.max_batch, max(nm, 2), nat) for _ in 1:nw]
    D = [zeros(T, nao, nao) for _ in 1:max(nm, 2)]
    ao_atom = zeros(Int, nao)
    for sh in bs.shells, i in 1:ncart(sh.l)
        ao_atom[sh.ao_offset + i] = sh.atom
    end
    table = zeros(T, keep == 0 ? 0 : _kernel_rows(spec.family, Int(keep)), keep == 0 ? 0 : length(grid.weights))
    job = _XCSecondJob{T, typeof(f), typeof(bs), typeof(mol), eltype(workers), K}(
        f, grid, bs, mol, zeros(T, nao, nao), zeros(T, nao, nao), [1], [0], D, zeros(Int, max(nm, 2)), ao_atom, [1], [0, 0], table, workers,
    )
    pool = nw > 1 ? ChunkWorkers{typeof(job)}(nw) : nothing
    return XCSecondWorkspace{T, typeof(job)}(spec, job, pool, nw, nm, zeros(T, 3nat, 3nat, 3), zeros(T, nat, 3, 2))
end

XCSecondWorkspace(spec::XCSpec, grid::MolecularGrid{T}, bs::BasisSet, mol::Molecule, terms::Val = Val(:all); nworkers::Integer = 1, nmax::Integer = 8, keep::Integer = 0) where {T} =
    XCSecondWorkspace{T}(spec, grid, bs, mol, terms; nworkers, nmax, keep)

"""
    xc_second_bytes(T, nao, natom, max_batch; nworkers = 1, nmax = 8) -> Int128

The bytes of an [`XCSecondWorkspace`](@ref) of element type `T` for `nao` basis functions, `natom` atoms and batches of at most
`max_batch` points, without the kernel that `keep` stores, to compare with a memory limit before one is made.
"""
function xc_second_bytes(::Type{T}, nao::Integer, natom::Integer, max_batch::Integer; nworkers::Integer = 1, nmax::Integer = 8) where {T}
    n, N, b, m = Int128(nao), Int128(natom), Int128(max_batch), max(nmax, 2)
    worker = (m + 2) * n^2 + 41 * n * b + 66 * N * b + 131 * b + 130 * N^2
    return sizeof(T) * (nworkers * worker + (m + 2) * n^2 + 27 * N^2)
end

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
    for (ib, r) in pairs(grid.batches)
        isempty(r) && continue
        h = grid.atom_of_point[first(r)]
        for p in r
            grid.atom_of_point[p] == h ||
                throw(ArgumentError(@msg("dft: batch $ib holds points of atoms $h and $(grid.atom_of_point[p]); each batch must hold the points of one atom")))
        end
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

function _xc_second_worker(::Type{T}, f, nao::Int, max_batch::Int, nmax::Int, nat::Int) where {T}
    batch = AOBatch{T}(nao, max_batch; derivatives = 2)
    fam = Val(_xc_family(f))
    out = _kernel_outputs(f, batch, fam)
    outu = _kernel_outputs_spin(f, batch, fam)
    mg = _xc_family(f) === :mgga
    base = _XCWorker{T, typeof(out), typeof(outu)}(
        batch, out, outu, zeros(T, nao, max_batch), zeros(T, nao, max_batch), zeros(T, nao, nao),
        zeros(T, mg ? 2 : 0, mg ? max_batch : 0), zeros(T, mg ? nao : 0, mg ? max_batch : 0),
        zeros(T, 0, 0), zeros(T, 0, 0), zeros(T, 1),
    )
    mb, n3 = max_batch, 3nat
    return _XCSecondWorker{T, typeof(base)}(
        base, zeros(T, 2, max_batch), zeros(T, 3, 2, max_batch), zeros(T, 2, max_batch), [zeros(T, nao, nao) for _ in 1:nmax],
        zeros(T, nao, mb), zeros(T, nao, mb, 3), zeros(T, nao, mb), zeros(T, nao, mb, 3), zeros(T, nao, mb), zeros(T, nao, mb, 3),
        zeros(T, nao, mb, 3), zeros(T, nao, mb), zeros(T, nao, mb), zeros(T, 4, mb), zeros(T, 5, mb), zeros(T, nao, mb, 10),
        zeros(Int, nat), zeros(Int, nat), zeros(Int, nao),
        zeros(T, mb, n3), zeros(T, 10mb, n3), zeros(T, 10mb, n3), zeros(T, mb, n3), zeros(T, n3, n3),
        zeros(T, n3, n3, 3), zeros(T, n3, n3, 3), BeckeWorkspace{T}(nat),
        zeros(T, 3, nat), zeros(T, nat), zeros(T, nat, nat), zeros(T, 6, nat, nat), zeros(T, nat, nat), zeros(T, nat, nat), zeros(T, nat),
        zeros(T, nat), zeros(Int, nat), zeros(T, n3, nat + 2), zeros(T, n3, nat + 2),
        zeros(T, n3), zeros(T, n3), zeros(T, n3, n3),
        zeros(T, mb), zeros(T, nat, 3), zeros(T, nat, 3), zeros(T, _kernel_rows(_xc_family(f), 2), mb),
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
    mode = job.mode[1]
    if mode == 3
        fill!(w.H, zero(T))
    elseif mode == 4
        fill!(w.Gb, zero(T))
        fill!(w.Gw, zero(T))
    else
        for k in 1:(job.spin[1] * job.nd[1])
            fill!(w.acc[k], zero(T))
        end
    end
    if mode == 2 || mode == 3
        _becke_refresh!(w.bw, job.mol)
        _becke_inverse_distances!(w.bw)
    end
    for ib in c:n:length(job.grid.batches)
        if mode == 1
            job.spin[1] == 1 ? _kernel_batch!(w, job, ib) : _kernel_batch_spin!(w, job, ib)
        else
            _nuclear_batch!(w, job, ib, mode)
        end
    end
    return nothing
end

# The batch `ib` of the terms that move with the nuclei.
_nuclear_batch!(::_XCSecondWorker, ::_XCSecondJob{<:Any, <:Any, <:Any, <:Any, <:Any, :kernel}, ::Int, ::Int) =
    throw(ArgumentError("dft: a workspace of Val(:kernel) contracts the kernel only"))
function _nuclear_batch!(w::_XCSecondWorker, job::_XCSecondJob{<:Any, <:Any, <:Any, <:Any, <:Any, :gradient}, ib::Int, mode::Int)
    mode == 4 || throw(ArgumentError("dft: a workspace of Val(:gradient) contracts the kernel and the traced gradient only"))
    job.spin[1] == 1 ? _vgradient_batch!(w, job, ib) : _vgradient_batch_spin!(w, job, ib)
    return nothing
end
function _nuclear_batch!(w::_XCSecondWorker, job::_XCSecondJob, ib::Int, mode::Int)
    if mode == 2
        job.spin[1] == 1 ? _vx_batch!(w, job, ib) : _vx_batch_spin!(w, job, ib)
    elseif mode == 4
        job.spin[1] == 1 ? _vgradient_batch!(w, job, ib) : _vgradient_batch_spin!(w, job, ib)
    else
        job.spin[1] == 1 ? _hessian_batch!(w, job, ib) : _hessian_batch_spin!(w, job, ib)
    end
    return nothing
end

# The columns `1:n` of each PureXC output.
_kernel_views(out::NamedTuple, n::Int) = map(a -> view(a, :, 1:n), out)

# PureXC's derivatives up to order 2 at the points of the batch, for the family `fam` and one density or two (`s`).
function _xc_eval2!(outv, f, b::AOBatch, fam::Val, s::Val)
    _xc_order2!(outv, f, b, fam, s)
    _drop_overflow!(outv, fam)
    return nothing
end
_xc_order2!(outv, f, b::AOBatch, ::Val{:lda}, s::Val) = xc_evaluate!(outv, f, Val(2), batch_rho(b, s))
_xc_order2!(outv, f, b::AOBatch, ::Val{:gga}, s::Val) = xc_evaluate!(outv, f, Val(2), batch_rho(b, s), batch_sigma(b, s))
_xc_order2!(outv, f, b::AOBatch, ::Val{:mgga}, s::Val) =
    xc_evaluate!(outv, f, Val(2), batch_rho(b, s), batch_sigma(b, s), batch_tau(b, s))

_second_outputs(o, ::Val{:lda}) = (o.v2rho2,)
_second_outputs(o, ::Val{:gga}) = (o.v2rho2, o.v2rhosigma, o.v2sigma2)
_second_outputs(o, ::Val{:mgga}) = (o.v2rho2, o.v2rhosigma, o.v2rhotau, o.v2sigma2, o.v2sigmatau, o.v2tau2)

# In the tail of a density `v2sigma2` of B88 is about `0.003/|∇ρ|³`, which passes the largest Float32, 3.4e38, below `|∇ρ| ≈ 2e-14`, at densities of a few 1e-15.
# PureXC then returns an infinity, and its product with a first-order density of 0 is NaN. The second derivatives of such a point are set to 0: these
# points hold 1e-13 of the electrons of water. Every second-order term reads the outputs of `_xc_eval2!`. In Float64 the same gradient gives 1e39, far below the largest number.
_drop_overflow!(o, fam::Val) = _drop_overflow!(_second_outputs(o, fam), eltype(o.e))
_drop_overflow!(::Tuple, ::Type{Float64}) = nothing
function _drop_overflow!(second::Tuple, ::Type{T}) where {T}
    for p in axes(first(second), 2)
        finite = true
        for v in second, i in axes(v, 1)
            finite &= isfinite(v[i, p])
        end
        finite && continue
        for v in second, i in axes(v, 1)
            v[i, p] = zero(T)
        end
    end
    return nothing
end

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

# The kernel table of one density (`N = 1`) or two spin densities (`N = 2`): per point a column with what the contraction and the traced gradient read there, the
# first and second derivatives of the functional and `∇ρ`, each block in PureXC's layout.
_kernel_rows(family::Symbol, N::Int) = family === :lda ? (2, 5)[N] : family === :gga ? (8, 26)[N] : (12, 41)[N]

# The blocks of the columns `c` of the table `k`, named as PureXC's outputs, with `g` the gradient (`3 × spin`). Only the element type of `e` is read.
function _kernel_table(k::Matrix, c::UnitRange{Int}, ::Val{:lda}, ::Val{N}) where {N}
    a1 = (N * (N + 1)) ÷ 2
    return (; e = view(k, 1:1, c), v2rho2 = view(k, 1:a1, c), vrho = view(k, (a1 + 1):(a1 + N), c))
end
function _kernel_table(k::Matrix, c::UnitRange{Int}, ::Val{:gga}, ::Val{N}) where {N}
    M = 2N - 1
    a1 = (N * (N + 1)) ÷ 2
    a2 = a1 + N * M
    a3 = a2 + (M * (M + 1)) ÷ 2
    a4 = a3 + M
    a5 = a4 + 3N
    return (;
        e = view(k, 1:1, c), v2rho2 = view(k, 1:a1, c), v2rhosigma = view(k, (a1 + 1):a2, c), v2sigma2 = view(k, (a2 + 1):a3, c),
        vsigma = view(k, (a3 + 1):a4, c), g = view(k, (a4 + 1):a5, c), vrho = view(k, (a5 + 1):(a5 + N), c),
    )
end
function _kernel_table(k::Matrix, c::UnitRange{Int}, ::Val{:mgga}, s::Val{N}) where {N}
    M = 2N - 1
    a1 = _kernel_rows(:gga, N)
    a2 = a1 + N * N
    a3 = a2 + M * N
    a4 = a3 + (N * (N + 1)) ÷ 2
    return (;
        _kernel_table(k, c, Val(:gga), s)..., v2rhotau = view(k, (a1 + 1):a2, c), v2sigmatau = view(k, (a2 + 1):a3, c),
        v2tau2 = view(k, (a3 + 1):a4, c), vtau = view(k, (a4 + 1):(a4 + N), c),
    )
end

# The gradient of the spin `s` at the point `p`; an LDA kernel needs none.
_table_gradient(t, s::Int, p::Int, ::Val{:lda}) = (z = zero(eltype(t.e)); (z, z, z))
_table_gradient(t, s::Int, p::Int, ::Union{Val{:gga}, Val{:mgga}}) = (t.g[3s - 2, p], t.g[3s - 1, p], t.g[3s, p])

# The outputs `o` of PureXC and the gradients of the batch `b` into the table `t`.
function _fill_table!(t, o, b::AOBatch, ::Val{:lda}, ::Val)
    _copy_block!(t.v2rho2, o.v2rho2)
    _copy_block!(t.vrho, o.vrho)
    return nothing
end
function _fill_table!(t, o, b::AOBatch, ::Val{:gga}, s::Val)
    _fill_table!(t, o, b, Val(:lda), s)
    _copy_block!(t.v2rhosigma, o.v2rhosigma)
    _copy_block!(t.v2sigma2, o.v2sigma2)
    _copy_block!(t.vsigma, o.vsigma)
    _fill_gradient!(t.g, b, s)
    return nothing
end
function _fill_table!(t, o, b::AOBatch, ::Val{:mgga}, s::Val)
    _fill_table!(t, o, b, Val(:gga), s)
    _copy_block!(t.v2rhotau, o.v2rhotau)
    _copy_block!(t.v2sigmatau, o.v2sigmatau)
    _copy_block!(t.v2tau2, o.v2tau2)
    _copy_block!(t.vtau, o.vtau)
    return nothing
end
function _copy_block!(A, B)
    for p in axes(A, 2), i in axes(A, 1)
        A[i, p] = B[i, p]
    end
    return nothing
end
function _fill_gradient!(g, b::AOBatch, ::Val{1})
    for p in axes(g, 2), c in 1:3
        g[c, p] = b.gρ[c, p]
    end
    return nothing
end
function _fill_gradient!(g, b::AOBatch, ::Val{2})
    for p in axes(g, 2), s in 1:2, c in 1:3
        g[3s - 3 + c, p] = b.gρs[c, s, p]
    end
    return nothing
end

# The table of a closed shell that gives, along `ρ¹`, the change of `V^α` when the α density moves by `ρ¹/2` and the β density by `−ρ¹/2`: with the
# outputs `o` at `ρα = ρβ = ρ/2`, `σ¹αα = −σ¹ββ = σ¹/4` and `σ¹αβ = 0`, each second derivative is the difference of those along α and β. The first
# derivatives in `ρ` and `τ`, which a contraction does not read, stay as they are.
function _fill_triplet!(t, o, b::AOBatch, ::Val{:lda})
    for p in axes(t.v2rho2, 2)
        t.v2rho2[1, p] = (o.v2rho2[1, p] - o.v2rho2[2, p]) / 2
    end
    return nothing
end
function _fill_triplet!(t, o, b::AOBatch, ::Val{:gga})
    _fill_triplet!(t, o, b, Val(:lda))
    for p in axes(t.g, 2)
        t.v2rhosigma[1, p] = (o.v2rhosigma[1, p] - o.v2rhosigma[3, p]) / 4
        t.v2sigma2[1, p] = (o.v2sigma2[1, p] - o.v2sigma2[3, p]) / 8
        t.vsigma[1, p] = (2 * o.vsigma[1, p] - o.vsigma[2, p]) / 4
        for c in 1:3
            t.g[c, p] = 2 * b.gρs[c, 1, p]
        end
    end
    return nothing
end
function _fill_triplet!(t, o, b::AOBatch, ::Val{:mgga})
    _fill_triplet!(t, o, b, Val(:gga))
    for p in axes(t.g, 2)
        t.v2rhotau[1, p] = (o.v2rhotau[1, p] - o.v2rhotau[2, p]) / 2
        t.v2sigmatau[1, p] = (o.v2sigmatau[1, p] - o.v2sigmatau[2, p]) / 4
        t.v2tau2[1, p] = (o.v2tau2[1, p] - o.v2tau2[2, p]) / 2
    end
    return nothing
end

# The kernel table at the points of the batch `ib`, whose orbitals are in the worker's batch, for `N` spins: the kept one, filled when `kind[2]` says
# that it holds another kernel, or the worker's own.
function _batch_table!(w::_XCSecondWorker{T}, job::_XCSecondJob{T}, r::UnitRange{Int}, fam::Val, s::Val{N}) where {T, N}
    kept = size(job.table, 1) >= _kernel_rows(family(job.f), N)
    t = _kernel_table(kept ? job.table : w.table, kept ? r : (1:length(r)), fam, s)
    kept && job.kind[1] == job.kind[2] && return t
    base = w.base
    b = base.batch
    if job.kind[1] == 1
        density!(b, job.P)
        _tau!(b, job.P, fam)
        o = _kernel_views(base.out, b.npts)
        _xc_eval2!(o, job.f, b, fam, Val(1))
        _fill_table!(t, o, b, fam, s)
    else
        density!(b, job.kind[1] == 2 ? job.P : job.Pβ, job.Pβ)
        _tau!(b, job.kind[1] == 2 ? job.P : job.Pβ, job.Pβ, fam)
        u = _kernel_views(base.outu, b.npts)
        _xc_eval2!(u, job.f, b, fam, Val(2))
        job.kind[1] == 2 ? _fill_table!(t, u, b, fam, s) : _fill_triplet!(t, u, b, fam)
    end
    return t
end

# `P` (and `Pβ`) into the job; a change of either makes the kept kernel table void.
function _set_density!(job::_XCSecondJob, P::AbstractMatrix)
    _same_entries(job.P, P) && return nothing
    _copy_through_axes!(job.P, P)
    job.kind[2] = 0
    return nothing
end
function _set_density!(job::_XCSecondJob, Pα::AbstractMatrix, Pβ::AbstractMatrix)
    _set_density!(job, Pα)
    _same_entries(job.Pβ, Pβ) && return nothing
    _copy_through_axes!(job.Pβ, Pβ)
    job.kind[2] = 0
    return nothing
end
# The kernel `kind` for the next contraction. A kept table of another kernel is void from here on, also when the run that fills it throws.
function _use_kernel!(job::_XCSecondJob, kind::Int)
    job.kind[1] = kind
    job.kind[2] == kind || (job.kind[2] = 0)
    return nothing
end
function _same_entries(A::Matrix, B::AbstractMatrix)
    for (j, jb) in zip(axes(A, 2), axes(B, 2)), (i, ib) in zip(axes(A, 1), axes(B, 1))
        A[i, j] == B[ib, jb] || return false
    end
    return true
end

# The kernel blocks of the batch `ib` for each density of the block, closed shell or triplet: with
# `σ¹ = 2∇ρ·∇ρ¹`, the derivative block holds `δv_ρ φ/2 + (2 δv_σ ∇ρ + 2 v_σ ∇ρ¹)·∇φ` and the τ weight
# `¼ w δv_τ`, the change of the potential blocks of `xc_energy_potential!`.
function _kernel_batch!(w::_XCSecondWorker, job::_XCSecondJob, ib::Int)
    b = w.base.batch
    r = job.grid.batches[ib]
    evaluate_aos!(b, job.bs, job.grid.points, r, job.grid.shell_lists[ib]; derivatives = 1)
    fam = Val(family(job.f))
    _contract_kernel!(w, _batch_table!(w, job, r, fam, Val(1)), job.grid, job.D, job.nd[1], r, fam)
    return nothing
end
# The same from the kernel table `o` of the points `r`. The functional enters by its family alone, so this is compiled once per family.
function _contract_kernel!(w::_XCSecondWorker{T}, o, grid::MolecularGrid{T}, D::Vector{Matrix{T}}, nd::Int, r::UnitRange{Int}, fam::Val) where {T}
    base = w.base
    b = base.batch
    n = b.npts
    m = b.nφ
    for k in 1:nd
        _perturbed_density!(w, b, D[k], 1, fam)
        for p in 1:n
            wp = grid.weights[first(r) + p - 1]
            gx, gy, gz = _table_gradient(o, 1, p, fam)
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
function _kernel_batch_spin!(w::_XCSecondWorker, job::_XCSecondJob, ib::Int)
    b = w.base.batch
    r = job.grid.batches[ib]
    evaluate_aos!(b, job.bs, job.grid.points, r, job.grid.shell_lists[ib]; derivatives = 1)
    fam = Val(family(job.f))
    _contract_kernel_spin!(w, _batch_table!(w, job, r, fam, Val(2)), job.grid, job.D, job.nd[1], r, fam)
    return nothing
end
# The same from the kernel table `o` of the points `r`. The functional enters by its family alone, so this is compiled once per family.
function _contract_kernel_spin!(w::_XCSecondWorker{T}, o, grid::MolecularGrid{T}, D::Vector{Matrix{T}}, nd::Int, r::UnitRange{Int}, fam::Val) where {T}
    base = w.base
    b = base.batch
    n = b.npts
    m = b.nφ
    for k in 1:nd
        _perturbed_density!(w, b, D[k], 1, fam)
        _perturbed_density!(w, b, D[nd + k], 2, fam)
        for p in 1:n
            wp = grid.weights[first(r) + p - 1]
            ax, ay, az = _table_gradient(o, 1, p, fam)
            bx, by, bz = _table_gradient(o, 2, p, fam)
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
    xc_kernel_contract!(V, ws::XCSecondWorkspace, P, D; triplet = false) -> V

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

With `triplet = true`, `D_k` moves the two spins in opposite directions and `V_k` is the change of the α potential, that of β being `−V_k`:
the derivative of `V^α` at `Pα = Pβ = P/2` along `(D_k/2, −D_k/2)`. There `σ¹αβ = 0` and the second derivatives of `e` are the differences of
those with respect to the α and the β density, so a triplet costs what a closed-shell density does.
"""
function xc_kernel_contract!(V::AbstractArray{<:Any, 3}, ws::XCSecondWorkspace, P::AbstractMatrix, D::AbstractArray{<:Any, 3}; triplet::Bool = false)
    job = ws.job
    nao = size(job.P, 1)
    _check_square(P, nao, "the density matrix")
    _check_stack(V, nao, "V")
    _check_stack(D, nao, "the perturbed densities")
    _check_third_axes(V, D, "V")
    _set_density!(job, P)
    _use_kernel!(job, triplet ? 3 : 1)
    # The triplet kernel is filled at the spin densities `P/2`.
    if triplet && job.kind[2] != 3
        for i in eachindex(job.Pβ, job.P)
            job.Pβ[i] = job.P[i] / 2
        end
    end
    job.spin[1] = 1
    job.mode[1] = 1
    ks = axes(D, 3)
    K = length(ks)
    for k0 in 0:ws.nmax:(K - 1)
        nd = min(ws.nmax, K - k0)
        job.nd[1] = nd
        for j in 1:nd
            _copy_through_axes!(job.D[j], view(D, :, :, ks[first(ks) + k0 + j - 1]))
        end
        _run_job!(ws)
        job.kind[2] = job.kind[1]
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
    _set_density!(job, Pα, Pβ)
    _use_kernel!(job, 2)
    job.spin[1] = 2
    job.mode[1] = 1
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
        job.kind[2] = job.kind[1]
        for j in 1:nd
            _reduce_slot!(view(Vα, :, :, ks[first(ks) + k0 + j - 1]), ws, j)
            _reduce_slot!(view(Vβ, :, :, ks[first(ks) + k0 + j - 1]), ws, nd + j)
        end
    end
    return Vα, Vβ
end

# The index of the second derivative `∂_k∂_l` among xx, xy, xz, yy, yz, zz.
function _d2(k::Int, l::Int)
    i, j = minmax(k, l)
    return i == 1 ? j : (i == 2 ? j + 2 : 6)
end

# The index of the third derivative `∂_k∂_l∂_j` among xxx, xxy, xxz, xyy, xyz, xzz, yyy, yyz, yzz, zzz.
function _d3(k::Int, l::Int, j::Int)
    nx = Int(k == 1) + Int(l == 1) + Int(j == 1)
    ny = Int(k == 2) + Int(l == 2) + Int(j == 2)
    nx == 3 && return 1
    nx == 2 && return ny == 1 ? 2 : 3
    nx == 1 && return ny == 2 ? 4 : (ny == 1 ? 5 : 6)
    return ny == 3 ? 7 : (ny == 2 ? 8 : (ny == 1 ? 9 : 10))
end

# `X = Pφ` and `X^j = P ∂_jφ` of the batch; `b.P` keeps the gathered block of `P`.
function _second_products!(X::Matrix{T}, Xj::Array{T, 3}, b::AOBatch{T}, P::Matrix{T}) where {T}
    m, n = b.nφ, b.npts
    _gather_density_matrix!(b, P)
    mul!(view(X, 1:m, 1:n), view(b.P, 1:m, 1:m), ao_values(b))
    for j in 1:3
        mul!(view(Xj, 1:m, 1:n, j), view(b.P, 1:m, 1:m), ao_gradient(b, j))
    end
    return nothing
end

# The AO third derivatives of the batch `ib` in `w.D3`, from each AO evaluated on third-order Taylor
# numbers (PureTaylor) in the three offsets of the point, in the row order of `evaluate_aos!`. An
# LDA needs none.
_ao_third!(::_XCSecondWorker, ::AOBatch, ::_XCSecondJob, ::Int, ::Val{:lda}) = nothing
function _ao_third!(w::_XCSecondWorker{T}, b::AOBatch{T}, job::_XCSecondJob{T}, ib::Int, ::Union{Val{:gga}, Val{:mgga}}) where {T}
    grid = job.grid
    r = grid.batches[ib]
    pts = grid.points
    lo = _third_exp_floor(T)
    off = 0
    for s in grid.shell_lists[ib]
        sh = job.bs.shells[s]
        _shell_setup!(b, sh, pts, r)
        np = length(sh.exponents)
        cx, cy, cz = T(sh.center[1]), T(sh.center[2]), T(sh.center[3])
        for (jp, p) in enumerate(r)
            x = variable(Val(3), Val(3), Val(1), T(pts[1, p]) - cx)
            y = variable(Val(3), Val(3), Val(2), T(pts[2, p]) - cy)
            z = variable(Val(3), Val(3), Val(3), T(pts[3, p]) - cz)
            r2 = x * x + y * y + z * z
            R = zero(r2)
            for k in 1:np
                t = -b.alpha[k] * r2
                value(t) < lo && continue
                R += b.coef[k] * fast_exp(t)
            end
            for i in 1:ncart(sh.l)
                mx, my, mz = one(x), one(y), one(z)
                for _ in 1:b.lxyz[1, i]
                    mx *= x
                end
                for _ in 1:b.lxyz[2, i]
                    my *= y
                end
                for _ in 1:b.lxyz[3, i]
                    mz *= z
                end
                v = b.comp[i] * (mx * my * mz) * R
                μ = off + i
                b_d3 = w.D3
                b_d3[μ, jp, 1] = 6 * coefficient(v, (3, 0, 0))
                b_d3[μ, jp, 2] = 2 * coefficient(v, (2, 1, 0))
                b_d3[μ, jp, 3] = 2 * coefficient(v, (2, 0, 1))
                b_d3[μ, jp, 4] = 2 * coefficient(v, (1, 2, 0))
                b_d3[μ, jp, 5] = coefficient(v, (1, 1, 1))
                b_d3[μ, jp, 6] = 2 * coefficient(v, (1, 0, 2))
                b_d3[μ, jp, 7] = 6 * coefficient(v, (0, 3, 0))
                b_d3[μ, jp, 8] = 2 * coefficient(v, (0, 2, 1))
                b_d3[μ, jp, 9] = 2 * coefficient(v, (0, 1, 2))
                b_d3[μ, jp, 10] = 6 * coefficient(v, (0, 0, 3))
            end
        end
        off += ncart(sh.l)
    end
    return nothing
end

# The argument below which a primitive's exponential is taken as zero, as in `evaluate_aos!`.
_third_exp_floor(::Type{Float64}) = -700.0
_third_exp_floor(::Type{Float32}) = -87.0f0

# The weight derivatives of the batch: `Wd[p, 3(D − 1) + q] = w_p ∂w_h/∂X_{D,q} / w_h` for each
# nucleus `D` other than the host `h` at the fixed point (the derivative of the grid weight), and for
# the host the negative of their sum (the point moves with it), from the Becke contraction of
# `becke_weight_gradient_contract!`.
function _weight_derivatives!(Wd::Matrix{T}, bw::BeckeWorkspace{T}, grid::MolecularGrid{T}, r::UnitRange{Int}, h::Int) where {T}
    nat = bw.natoms
    for (p, ip) in enumerate(r)
        for x in 1:(3nat)
            Wd[p, x] = zero(T)
        end
        wp = grid.weights[ip]
        iszero(wp) && continue
        _becke_load_point!(bw, grid.points, ip)
        total = _becke_point!(bw, 3, true)
        wH = bw.w[h]
        iszero(wH) && throw(ArgumentError(@msg("dft: grid point $ip has a nonzero weight but the Becke weight of its host $h is 0")))
        _becke_contract_point!(bw, h, true)
        rr = wp / wH / total
        for D in 1:nat
            D == h && continue
            for q in 1:3
                d = rr * (bw.dc[q, D, 2] - wH * bw.dc[q, D, 1])
                Wd[p, 3(D - 1) + q] = d
                Wd[p, 3(h - 1) + q] -= d
            end
        end
    end
    return nothing
end

# `φx = s_μ ∂_kφ` and `∇φx = s_μ ∂_k∇φ` for the coordinate `k` of atom `A`, `s_μ = [A = h] − [μ on A]`:
# moving the host moves the point, moving another atom moves its AOs.
function _coordinate_aos!(w::_XCSecondWorker{T}, b::AOBatch{T}, ao_atom::Vector{Int}, A::Int, k::Int, h::Int) where {T}
    for p in 1:b.npts, μ in 1:b.nφ
        s = T(Int(A == h) - Int(ao_atom[b.idx[μ]] == A))
        w.φx[μ, p] = s * b.∇φ[μ, p, k]
        for c in 1:3
            w.∇φx[μ, p, c] = s * b.∇∇φ[μ, p, _d2(k, c)]
        end
    end
    return nothing
end

# The derivatives of `ρ`, `∇ρ` and `τ` at the point `p` along the coordinate of `φx`:
# `ρx = 2 Σ φx X`, `∇_cρx = 2 Σ (∂_cφx X + φx X^c)`, `τx = Σ_c Σ ∂_cφx X^c`.
function _density_derivative(w::_XCSecondWorker{T}, X::Matrix{T}, Xj::Array{T, 3}, m::Int, p::Int) where {T}
    ρx = zero(T)
    h1, h2, h3 = zero(T), zero(T), zero(T)
    τx = zero(T)
    for μ in 1:m
        f = w.φx[μ, p]
        x = X[μ, p]
        x1, x2, x3 = Xj[μ, p, 1], Xj[μ, p, 2], Xj[μ, p, 3]
        d1, d2, d3 = w.∇φx[μ, p, 1], w.∇φx[μ, p, 2], w.∇φx[μ, p, 3]
        ρx += f * x
        h1 += d1 * x + f * x1
        h2 += d2 * x + f * x2
        h3 += d3 * x + f * x3
        τx += d1 * x1 + d2 * x2 + d3 * x3
    end
    return 2ρx, 2h1, 2h2, 2h3, τx
end

# The τ part of the potential derivative block: `M += Σ_c ∂_cφ (wτx[r] ∂_cφ)ᵀ + ∂_cφx (wτx[r + 1] ∂_cφ)ᵀ`,
# with `w.Bx` as scratch; nothing for the other families.
_tau_block_x!(::_XCSecondWorker, ::AOBatch, ::Int, ::Int, ::Union{Val{:lda}, Val{:gga}}) = nothing
function _tau_block_x!(w::_XCSecondWorker{T}, b::AOBatch{T}, n::Int, r::Int, ::Val{:mgga}) where {T}
    m = b.nφ
    M = view(w.base.M, 1:m, 1:m)
    G = view(w.Bx, 1:m, 1:n)
    for c in 1:3
        for p in 1:n, μ in 1:m
            G[μ, p] = w.wτx[r, p] * b.∇φ[μ, p, c]
        end
        mul!(M, ao_gradient(b, c), transpose(G), true, true)
        for p in 1:n, μ in 1:m
            G[μ, p] = w.wτx[r + 1, p] * b.∇φ[μ, p, c]
        end
        mul!(M, view(w.∇φx, 1:m, 1:n, c), transpose(G), true, true)
    end
    return nothing
end

# `V += M + Mᵀ` on the rows and columns of the batch's AOs.
function _scatter_m!(V::Matrix{T}, M::Matrix{T}, b::AOBatch{T}) where {T}
    m = b.nφ
    for j in 1:m
        cj = b.idx[j]
        for i in 1:m
            V[b.idx[i], cj] += M[i, j] + M[j, i]
        end
    end
    return nothing
end

# The potential derivative of the batch `ib` along each coordinate of the block, closed shell, into
# the accumulators. With `B = w (v_ρ φ/2 + 2 v_σ ∇ρ·∇φ)` the block of `xc_energy_potential!`, the
# derivative along `x` is `M + Mᵀ` with `M = φ Bxᵀ + φx Bᵀ` plus the τ part, and
#     Bx = wx (v_ρ φ/2 + 2 v_σ ∇ρ·∇φ) + w (δv_ρ φ/2 + (2 δv_σ ∇ρ + 2 v_σ ∇ρx)·∇φ)
#          + w (v_ρ φx/2 + 2 v_σ ∇ρ·∇φx),
# the weight, kernel and AO-derivative terms; `δv` the kernel along `(ρx, σx = 2∇ρ·∇ρx, τx)`. The τ
# part is `Σ_c ∂_cφ ((wx v_τ + w δv_τ)/4 ∂_cφ)ᵀ + ∂_cφx (w v_τ/2 ∂_cφ)ᵀ`.
function _vx_batch!(w::_XCSecondWorker{T}, job::_XCSecondJob{T}, ib::Int) where {T}
    base = w.base
    b = base.batch
    grid = job.grid
    r = grid.batches[ib]
    isempty(r) && return nothing
    h = grid.atom_of_point[first(r)]
    evaluate_aos!(b, job.bs, grid.points, r, grid.shell_lists[ib]; derivatives = 2)
    density!(b, job.P)
    fam = Val(family(job.f))
    _tau!(b, job.P, fam)
    n, m = b.npts, b.nφ
    o = _kernel_views(base.out, n)
    _xc_eval2!(o, job.f, b, fam, Val(1))
    _second_products!(w.X, w.Xj, b, job.P)
    _weight_derivatives!(w.Wd, w.bw, grid, r, h)
    for p in 1:n
        wp = grid.weights[first(r) + p - 1]
        vr = o.vrho[1, p] / 2
        vs2 = 2 * _vsigma(o, p, fam)
        cx, cy, cz = vs2 * b.gρ[1, p], vs2 * b.gρ[2, p], vs2 * b.gρ[3, p]
        for μ in 1:m
            base.B[μ, p] = wp * (vr * b.φ[μ, p] + cx * b.∇φ[μ, p, 1] + cy * b.∇φ[μ, p, 2] + cz * b.∇φ[μ, p, 3])
        end
    end
    M = view(base.M, 1:m, 1:m)
    for j in 1:job.nd[1]
        x = job.cs[j]
        A = (x - 1) ÷ 3 + 1
        k = x - 3(A - 1)
        _coordinate_aos!(w, b, job.ao_atom, A, k, h)
        for p in 1:n
            wp = grid.weights[first(r) + p - 1]
            wx = w.Wd[p, x]
            gx, gy, gz = b.gρ[1, p], b.gρ[2, p], b.gρ[3, p]
            ρx, hx, hy, hz, τx = _density_derivative(w, w.X, w.Xj, m, p)
            ρ1 = (ρx,)
            σ1 = (2 * (hx * gx + hy * gy + hz * gz),)
            τ1 = (τx,)
            vr = o.vrho[1, p] / 2
            vs2 = 2 * _vsigma(o, p, fam)
            vt = _vtau(o, 1, p, fam)
            dr = _dv_rho(o, 1, p, ρ1, σ1, τ1, fam) / 2
            ds2 = 2 * _dv_sigma(o, 1, p, ρ1, σ1, τ1, fam)
            dt = _dv_tau(o, 1, p, ρ1, σ1, τ1, fam)
            c0 = wx * vr + wp * dr
            c1 = (wx * vs2 + wp * ds2) * gx + wp * vs2 * hx
            c2 = (wx * vs2 + wp * ds2) * gy + wp * vs2 * hy
            c3 = (wx * vs2 + wp * ds2) * gz + wp * vs2 * hz
            a0 = wp * vr
            a1, a2, a3 = wp * vs2 * gx, wp * vs2 * gy, wp * vs2 * gz
            for μ in 1:m
                w.Bx[μ, p] = c0 * b.φ[μ, p] + c1 * b.∇φ[μ, p, 1] + c2 * b.∇φ[μ, p, 2] + c3 * b.∇φ[μ, p, 3] +
                    a0 * w.φx[μ, p] + a1 * w.∇φx[μ, p, 1] + a2 * w.∇φx[μ, p, 2] + a3 * w.∇φx[μ, p, 3]
            end
            w.wτx[1, p] = (wx * vt + wp * dt) / 4
            w.wτx[2, p] = wp * vt / 2
        end
        mul!(M, ao_values(b), transpose(view(w.Bx, 1:m, 1:n)))
        mul!(M, view(w.φx, 1:m, 1:n), transpose(view(base.B, 1:m, 1:n)), true, true)
        _tau_block_x!(w, b, n, 1, fam)
        _scatter_m!(w.acc[j], base.M, b)
    end
    return nothing
end

"""
    xc_potential_derivative!(Vx, ws::XCSecondWorkspace, P; coords = 1:3natom) -> Vx

The derivative of the exchange-correlation potential matrix of [`xc_energy_potential!`](@ref) at the
closed-shell density matrix `P` (the total), held fixed, with respect to the nuclear coordinates
`coords` (coordinate `3(a − 1) + k` is component `k` of atom `a`): `Vx[:, :, j]` is overwritten by
`∂V_xc/∂X` for the `j`-th coordinate of `coords`. Each grid point moves with the atom whose atomic
grid made it, and the Becke weights follow the nuclei, as in [`xc_gradient!`](@ref). With
`V_μν = Σ_p w_p [v_ρ φ_μφ_ν + 2 v_σ ∇ρ·∇(φ_μφ_ν) + ½ v_τ ∇φ_μ·∇φ_ν]` the derivative has three terms:

- the weight term: the bracket times `∂w_p/∂X`;
- the kernel term: the bracket's change through `v` along the density derivative at fixed `P`,
  `ρx = 2 Σ_μ ∂φ_μ/∂X X_μ`, `∇ρx` and `τx` (`X = Pφ`), with `σx = 2∇ρ·∇ρx` and
  `δv = Σ ∂²e/∂x∂y · y_x` from PureXC's order-2 derivatives; and the term `2 v_σ ∇ρx·∇(φ_μφ_ν)`;
- the AO-derivative terms: the bracket with `φ_μ` (and `∇φ_μ`) replaced by its derivative, plus the
  same for `ν`.

An AO of atom `A` moves with `A` (`∂φ_μ/∂X_{A,k} = −∂_kφ_μ`), and a point with its host, so the AOs
of other atoms move relative to it (`+∂_kφ_μ`) and the derivatives along the three components of all
atoms sum to zero up to rounding. The coordinates are taken `nmax` per pass over the grid; the
batches are split over the workers and reduced in worker order, so the result is the same in every
run at a fixed number of workers. `P` and `Vx` are read and written through their axes. Throws a
`DimensionMismatch` for a `P` that is not `nao × nao` or a `Vx` that is not `nao × nao ×
length(coords)`, and an `ArgumentError` for coordinates outside `1:3natom`.
"""
function xc_potential_derivative!(
        Vx::AbstractArray{<:Any, 3}, ws::XCSecondWorkspace, P::AbstractMatrix; coords::AbstractUnitRange{<:Integer} = 1:(3 * length(ws.job.mol.atoms))
    )
    job = ws.job
    nao = size(job.P, 1)
    n3 = 3 * length(job.mol.atoms)
    _check_square(P, nao, "the density matrix")
    _check_stack(Vx, nao, "Vx")
    size(Vx, 3) == length(coords) ||
        throw(DimensionMismatch(@msg("dft: Vx must have one slice per coordinate, $(length(coords)), got $(size(Vx, 3))")))
    (isempty(coords) || (first(coords) >= 1 && last(coords) <= n3)) ||
        throw(ArgumentError(@msg("dft: coords must lie in 1:$n3, got $(first(coords)):$(last(coords))")))
    _set_density!(job, P)
    job.spin[1] = 1
    job.mode[1] = 2
    ks = axes(Vx, 3)
    K = length(coords)
    for k0 in 0:ws.nmax:(K - 1)
        nd = min(ws.nmax, K - k0)
        job.nd[1] = nd
        for j in 1:nd
            job.cs[j] = Int(first(coords)) + k0 + j - 1
        end
        _run_job!(ws)
        for j in 1:nd
            _reduce_slot!(view(Vx, :, :, ks[first(ks) + k0 + j - 1]), ws, j)
        end
    end
    return Vx
end

# The batch's atoms other than the host `h` that carry AOs of the batch, in `w.atoms[1:na]`, and the
# position of each AO's atom in that list in `w.slot` (0 for the host's AOs). Returns `na`.
function _batch_atoms!(w::_XCSecondWorker, b::AOBatch, ao_atom::Vector{Int}, h::Int)
    fill!(w.mark, 0)
    na = 0
    for μ in 1:b.nφ
        a = ao_atom[b.idx[μ]]
        if a == h
            w.slot[μ] = 0
            continue
        end
        if iszero(w.mark[a])
            na += 1
            w.atoms[na] = a
            w.mark[a] = na
        end
        w.slot[μ] = w.mark[a]
    end
    return na
end

# The coordinate `3(A − 1) + k` of column `ix = 3(ia − 1) + k` of the batch's atoms.
_global_coordinate(w::_XCSecondWorker, ix::Int) = (ia = (ix - 1) ÷ 3 + 1; 3(w.atoms[ia] - 1) + ix - 3(ia - 1))

# The Becke factor `t_AB = (1 − s)/2` of the pair `A < B` at the fixed point of `w.bw`: `s` is the
# smoothing (three steps) of `ν = μ + a_AB (1 − μ²)` with `μ = (d_A − d_B)/R_AB`, evaluated as a
# second-order Taylor number in the one variable μ. Stores `t_AB` in `w.pt[A, B]` and `t_BA = (1 + s)/2`
# in `w.pt[B, A]`; for each of the two cells the logarithmic derivatives with respect to μ,
# `λ = ∂ln t/∂μ` in `w.lam` and `κ = ∂²ln t/∂μ²` in `w.kap` (at `[A, B]` for the cell of A, at `[B, A]`
# for the cell of B; 0 where the factor is 0, which the cell then never reads); and the gradient of μ in
# the six coordinates of A and B in `w.pg[:, A, B]`. With `n_A = (x − X_A)/d_A` and
# `m = (X_A − X_B)/R`, `∇μ = (∇(d_A − d_B) − μ ∇R)/R` where `∇(d_A − d_B) = (−n_A, n_B)` and
# `∇R = (m, −m)`.
function _becke_pair!(w::_XCSecondWorker{T}, A::Int, B::Int) where {T}
    bw = w.bw
    iR = bw.iR[A, B]
    μ = (bw.d[A] - bw.d[B]) / bw.R[A, B]  # as the grid weights, so a factor rounds to 0 at the same points
    x = variable(Val(1), Val(2), Val(1), μ)
    s = x + bw.a[A, B] * (1 - x * x)
    for _ in 1:3
        s = s * (3 - s * s) * T(0.5)
    end
    t = (1 - s) * T(0.5)
    tab, tba = value(t), (1 + value(s)) * T(0.5)
    dt, d2t = t.c[2], 2 * t.c[3]
    w.pt[A, B] = tab
    w.pt[B, A] = tba
    if iszero(tab)
        w.lam[A, B] = zero(T)
        w.kap[A, B] = zero(T)
    else
        it = inv(tab)
        w.lam[A, B] = dt * it
        w.kap[A, B] = d2t * it - (dt * it)^2
    end
    if iszero(tba)
        w.lam[B, A] = zero(T)
        w.kap[B, A] = zero(T)
    else
        it = inv(tba)
        w.lam[B, A] = -dt * it
        w.kap[B, A] = -d2t * it - (dt * it)^2
    end
    for q in 1:3
        m = (bw.pos[q, A] - bw.pos[q, B]) * iR
        w.pg[q, A, B] = (-w.nu[q, A] - μ * m) * iR
        w.pg[3 + q, A, B] = (w.nu[q, B] + μ * m) * iR
    end
    return nothing
end

# `M += κ ∇μ ∇μᵀ + λ ∇∇μ` in the six coordinates of the pair `A < B`, `∇∇μ` in closed form:
# `∇∇μ = (∇∇(d_A − d_B) − μ ∇∇R − ∇R ∇μᵀ − ∇μ ∇Rᵀ)/R` with `∇∇d_A = (I − n_A n_Aᵀ)/d_A` in the
# coordinates of A, `∇∇d_B` likewise in those of B and `∇∇R = ±(I − m mᵀ)/R` (plus in the blocks AA and
# BB, minus in AB). The 3 × 3 blocks are written with the vectors `p`, `q` that carry `κ` and `λ`, so
# each entry is a few products.
function _becke_pair_add!(M::Matrix{T}, w::_XCSecondWorker{T}, A::Int, B::Int, κ::T, λ::T) where {T}
    bw = w.bw
    iR = bw.iR[A, B]
    μ = (bw.d[A] - bw.d[B]) * iR
    e3 = λ * iR
    e2 = e3 * μ * iR
    ea = e3 * w.nd[A]
    eb = e3 * w.nd[B]
    m = ((bw.pos[1, A] - bw.pos[1, B]) * iR, (bw.pos[2, A] - bw.pos[2, B]) * iR, (bw.pos[3, A] - bw.pos[3, B]) * iR)
    ga = (w.pg[1, A, B], w.pg[2, A, B], w.pg[3, A, B])
    gb = (w.pg[4, A, B], w.pg[5, A, B], w.pg[6, A, B])
    na = (w.nu[1, A], w.nu[2, A], w.nu[3, A])
    nb = (w.nu[1, B], w.nu[2, B], w.nu[3, B])
    pa = (κ * ga[1] - e3 * m[1], κ * ga[2] - e3 * m[2], κ * ga[3] - e3 * m[3])
    qa = (e2 * m[1] - e3 * ga[1], e2 * m[2] - e3 * ga[2], e2 * m[3] - e3 * ga[3])
    pb = (κ * gb[1] + e3 * m[1], κ * gb[2] + e3 * m[2], κ * gb[3] + e3 * m[3])
    qb = (e2 * m[1] + e3 * gb[1], e2 * m[2] + e3 * gb[2], e2 * m[3] + e3 * gb[3])
    oa, ob = 3(A - 1), 3(B - 1)
    for q in 1:3, r in 1:3
        vab = ga[q] * pb[r] - m[q] * qb[r] + (q == r ? e2 : zero(T))
        M[oa + q, ob + r] += vab
        M[ob + r, oa + q] += vab
        r < q && continue
        δ = q == r ? one(T) : zero(T)
        vaa = ga[q] * pa[r] + m[q] * qa[r] - ea * na[q] * na[r] + δ * (ea - e2)
        vbb = gb[q] * pb[r] + m[q] * qb[r] + eb * nb[q] * nb[r] - δ * (eb + e2)
        M[oa + q, oa + r] += vaa
        M[ob + q, ob + r] += vbb
        if q != r
            M[oa + r, oa + q] += vaa
            M[ob + r, ob + q] += vbb
        end
    end
    return nothing
end

# Column `j` of `w.G` ← the gradient `L_C = Σ_B ∂ln t_CB` of the logarithm of the cell product of `C`, in
# the coordinates of every atom.
function _becke_cell_gradient!(w::_XCSecondWorker{T}, j::Int, C::Int) where {T}
    bw = w.bw
    for x in axes(w.G, 1)
        w.G[x, j] = zero(T)
    end
    for B in 1:bw.natoms
        (B == C || bw.R[C, B] < T(BECKE_SAME_SITE)) && continue
        l = w.lam[C, B]
        ic, ib, a, b = C < B ? (0, 3, C, B) : (3, 0, B, C)
        for q in 1:3
            w.G[3(C - 1) + q, j] += l * w.pg[ic + q, a, b]
            w.G[3(B - 1) + q, j] += l * w.pg[ib + q, a, b]
        end
    end
    return nothing
end

# The distances `bw.d`, their inverses `w.nd` and the unit vectors `w.nu` from the atoms to the fixed
# point of `w.bw`.
function _becke_atom_vectors!(w::_XCSecondWorker{T}) where {T}
    bw = w.bw
    for A in 1:bw.natoms
        dx, dy, dz = bw.pt[1] - bw.pos[1, A], bw.pt[2] - bw.pos[2, A], bw.pt[3] - bw.pos[3, A]
        d = sqrt(dx * dx + dy * dy + dz * dz)
        iszero(d) && throw(ArgumentError(@msg("dft: a grid point lies on nucleus $A, where the Becke weight has no second derivative")))
        bw.d[A] = d
        w.nd[A] = inv(d)
        w.nu[1, A] = dx * w.nd[A]
        w.nu[2, A] = dy * w.nd[A]
        w.nu[3, A] = dz * w.nd[A]
    end
    return nothing
end

# The Becke weight of the host `H` at the fixed point of `w.bw` (loaded by `_becke_load_point!`) and its
# first (`w.dw`) and second (`w.S2`) derivatives with respect to every nuclear coordinate, the point
# held. With the cell products `P_C = Π_B t_CB` and `S = Σ_C P_C`, the logarithmic gradients
# `L_C = ∇ln P_C` (the columns of `w.G`) and `u_C = P_C (δ_CH − w)`, `w = P_H/S`:
#
#     ∇w   = Σ_C u_C L_C / S,
#     ∇∇w  = [Σ_C u_C (L_C L_Cᵀ + ∇∇ln P_C) − (Lᵀu)(LᵀP)ᵀ/S − (LᵀP)(Lᵀu)ᵀ/S] / S,
#
# and `∇∇ln P_C = Σ_B (κ ∇μ∇μᵀ + λ ∇∇μ)` over the pairs of C. The terms with `L` are one matrix
# product `G M ᵀ` over the active cells and the two vectors `Lᵀu`, `LᵀP`; the pair terms are added
# pair by pair with the coefficients `Σ u_C κ_C`, `Σ u_C λ_C` of the two cells of the pair. A cell is
# active when `P_C > ε² S`: below that its derivatives, which fall off as a power of `P_C` below 1,
# change no entry beyond rounding. A pair with no active cell is skipped. Returns the weight; 0
# (with zero derivatives) where `S` is below the normalization floor.
function _becke_second!(w::_XCSecondWorker{T}, H::Int) where {T}
    bw = w.bw
    n = bw.natoms
    n3 = 3n
    _becke_atom_vectors!(w)
    for A in 1:(n - 1), B in (A + 1):n
        bw.R[A, B] < T(BECKE_SAME_SITE) && continue
        _becke_pair!(w, A, B)
    end
    total = zero(T)
    for C in 1:n
        PC = one(T)
        for B in 1:n
            (B == C || bw.R[C, B] < T(BECKE_SAME_SITE)) && continue
            PC *= w.pt[C, B]
        end
        w.cellP[C] = PC
        total += PC
    end
    if total < T(BECKE_MIN_SUM)
        fill!(w.dw, zero(T))
        fill!(w.S2, zero(T))
        return zero(T)
    end
    is = inv(total)
    wH = w.cellP[H] * is
    cut = eps(T)^2 * total
    k = 0
    for C in 1:n
        if w.cellP[C] > cut
            k += 1
            w.ci[k] = C
            w.uc[C] = w.cellP[C] * ((C == H ? one(T) : zero(T)) - wH)
            _becke_cell_gradient!(w, k, C)
        else
            w.uc[C] = zero(T)
        end
    end
    fill!(w.dw, zero(T))
    fill!(w.dS, zero(T))
    for j in 1:k
        C = w.ci[j]
        u, pc = w.uc[C], w.cellP[C]
        for x in 1:n3
            g = w.G[x, j]
            w.dw[x] += u * g
            w.dS[x] += pc * g
            w.GM[x, j] = is * u * g
        end
    end
    for x in 1:n3
        w.G[x, k + 1] = w.dw[x]
        w.G[x, k + 2] = w.dS[x]
        w.GM[x, k + 1] = -is * is * w.dS[x]
        w.GM[x, k + 2] = -is * is * w.dw[x]
        w.dw[x] *= is
    end
    mul!(w.S2, view(w.G, :, 1:(k + 2)), transpose(view(w.GM, :, 1:(k + 2))))
    for A in 1:(n - 1), B in (A + 1):n
        bw.R[A, B] < T(BECKE_SAME_SITE) && continue
        uA, uB = w.uc[A], w.uc[B]
        (iszero(uA) && iszero(uB)) && continue
        _becke_pair_add!(w.S2, w, A, B, is * (uA * w.kap[A, B] + uB * w.kap[B, A]), is * (uA * w.lam[A, B] + uB * w.lam[B, A]))
    end
    return wH
end

# The weight terms of the batch: `w.Wd[p, x] = w_p ∂w_h/∂X_x / w_h` for every coordinate `x` of an atom
# other than the host (0 on the host's), and the term `Σ_p w_p e_p ∂²w_h/∂X_x∂X_y / w_h` into
# `w.Hb[:, :, 3]` for `x`, `y` off the host, the point held.
function _hessian_weights!(w::_XCSecondWorker{T}, job::_XCSecondJob{T}, r::UnitRange{Int}, h::Int, o) where {T}
    bw = w.bw
    grid = job.grid
    n3 = 3 * bw.natoms
    lo, hi = 3h - 2, 3h
    for (p, ip) in enumerate(r)
        for x in 1:n3
            w.Wd[p, x] = zero(T)
        end
        wp = grid.weights[ip]
        iszero(wp) && continue
        _becke_load_point!(bw, grid.points, ip)
        wH = _becke_second!(w, h)
        iszero(wH) && throw(ArgumentError(@msg("dft: grid point $ip has a nonzero weight but the Becke weight of its host $h is 0")))
        c = wp / wH
        ce = c * o.e[1, p]
        for y in 1:n3
            lo <= y <= hi && continue
            w.Wd[p, y] = c * w.dw[y]
            for x in 1:(lo - 1)
                w.Hb[x, y, 3] += ce * w.S2[x, y]
            end
            for x in (hi + 1):n3
                w.Hb[x, y, 3] += ce * w.S2[x, y]
            end
        end
    end
    return nothing
end

# Per point the first-order densities `z^x = (ρx, ∇ρx, τx)` along each coordinate `x` of the batch's
# atoms other than the host, the point held (only the atom's own AOs move: `∂φ_μ/∂X = −∂_kφ_μ`), in
# rows `5(p − 1) + 1:5` of `w.Z`; the kernel images `K z^x` with `z^xᵀ K z^y = w (f''(x, y) + 2 v_σ ∇ρx·∇ρy)`
# in `w.KZ`; the first-order energy densities `e^x = v_ρ ρx + v_σ σx + v_τ τx` in `w.E`; and the
# coefficients `(w v_ρ, 2 w v_σ ∇ρ, w v_τ)` in `w.coef`.
function _first_order!(w::_XCSecondWorker{T}, b::AOBatch{T}, o, job::_XCSecondJob{T}, r::UnitRange{Int}, na::Int, fam::Val) where {T}
    nx = 3na
    for p in 1:b.npts
        q = 5(p - 1)
        for ix in 1:nx, i in 1:5
            w.Z[q + i, ix] = zero(T)
        end
        for μ in 1:b.nφ
            ia = w.slot[μ]
            iszero(ia) && continue
            x = w.X[μ, p]
            x1, x2, x3 = w.Xj[μ, p, 1], w.Xj[μ, p, 2], w.Xj[μ, p, 3]
            for k in 1:3
                ix = 3(ia - 1) + k
                dk = b.∇φ[μ, p, k]
                d1, d2, d3 = b.∇∇φ[μ, p, _d2(k, 1)], b.∇∇φ[μ, p, _d2(k, 2)], b.∇∇φ[μ, p, _d2(k, 3)]
                w.Z[q + 1, ix] -= 2 * dk * x
                w.Z[q + 2, ix] -= 2 * (d1 * x + dk * x1)
                w.Z[q + 3, ix] -= 2 * (d2 * x + dk * x2)
                w.Z[q + 4, ix] -= 2 * (d3 * x + dk * x3)
                w.Z[q + 5, ix] -= d1 * x1 + d2 * x2 + d3 * x3
            end
        end
        wp = job.grid.weights[first(r) + p - 1]
        gx, gy, gz = b.gρ[1, p], b.gρ[2, p], b.gρ[3, p]
        vr = o.vrho[1, p]
        vs = _vsigma(o, p, fam)
        vt = _vtau(o, 1, p, fam)
        w.coef[1, p] = wp * vr
        w.coef[2, p] = 2 * wp * vs * gx
        w.coef[3, p] = 2 * wp * vs * gy
        w.coef[4, p] = 2 * wp * vs * gz
        w.coef[5, p] = wp * vt
        for ix in 1:nx
            ρx = w.Z[q + 1, ix]
            hx, hy, hz = w.Z[q + 2, ix], w.Z[q + 3, ix], w.Z[q + 4, ix]
            τx = w.Z[q + 5, ix]
            σx = 2 * (gx * hx + gy * hy + gz * hz)
            ρ1, σ1, τ1 = (ρx,), (σx,), (τx,)
            dr = _dv_rho(o, 1, p, ρ1, σ1, τ1, fam)
            ds2 = 2 * _dv_sigma(o, 1, p, ρ1, σ1, τ1, fam)
            dt = _dv_tau(o, 1, p, ρ1, σ1, τ1, fam)
            w.KZ[q + 1, ix] = wp * dr
            w.KZ[q + 2, ix] = wp * (ds2 * gx + 2 * vs * hx)
            w.KZ[q + 3, ix] = wp * (ds2 * gy + 2 * vs * hy)
            w.KZ[q + 4, ix] = wp * (ds2 * gz + 2 * vs * hz)
            w.KZ[q + 5, ix] = wp * dt
            w.E[p, ix] = vr * ρx + vs * σx + vt * τx
        end
    end
    return nothing
end

# The τ part of `Y^{kl}`: `M += ½ Σ_j ∂_k∂_jφ (w v_τ ∂_l∂_jφ)ᵀ`, with `w.Bx` as scratch; nothing
# for the other families.
_tau_y!(::_XCSecondWorker, ::AOBatch, ::Int, ::Int, ::Union{Val{:lda}, Val{:gga}}) = nothing
function _tau_y!(w::_XCSecondWorker{T}, b::AOBatch{T}, k::Int, l::Int, ::Val{:mgga}) where {T}
    m, n = b.nφ, b.npts
    G = view(w.Bx, 1:m, 1:n)
    for j in 1:3
        for p in 1:n
            c = w.coef[5, p] / 2
            for μ in 1:m
                G[μ, p] = c * b.∇∇φ[μ, p, _d2(l, j)]
            end
        end
        mul!(view(w.base.M, 1:m, 1:m), ao_hessian(b, _d2(k, j)), transpose(G), true, true)
    end
    return nothing
end

# The AO-derivative terms of the Hessian of the batch, off the host, into `w.Hb[:, :, 1]`: the terms
# `v_ρ ρ^{xy} + 2 v_σ ∇ρ·∇ρ^{xy} + v_τ τ^{xy}` (`σ^{xy} = 2∇ρ^x·∇ρ^y + 2∇ρ·∇ρ^{xy}`; the first part is in
# the kernel term). The pairs of AOs give, for atoms A and B and components k and l,
# `2 Σ_{μ∈A,ν∈B} P_μν Y^{kl}_μν`, `Y^{kl} = ∂_kφ F_lᵀ + G_k ∂_lφᵀ + ½ Σ_j ∂_k∂_jφ (w v_τ ∂_l∂_jφ)ᵀ`
# with `G_k = Σ_j c_j ∂_k∂_jφ`, `c = 2 w v_σ ∇ρ`, and `F_l = w v_ρ ∂_lφ + G_l`; each AO of A adds to the
# block (A, A) `Σ_p [2 w v_ρ ∂_k∂_lφ X + 2 Σ_j c_j (∂_k∂_l∂_jφ X + ∂_k∂_lφ X^j) + w v_τ Σ_j ∂_k∂_l∂_jφ X^j]`.
function _ao_second_terms!(w::_XCSecondWorker{T}, b::AOBatch{T}, fam::Val, X::Matrix{T}, Xj::Array{T, 3}) where {T}
    m, n = b.nφ, b.npts
    G = w.∇φx
    for k in 1:3, p in 1:n, μ in 1:m
        s = zero(T)
        for j in 1:3
            s += w.coef[1 + j, p] * b.∇∇φ[μ, p, _d2(k, j)]
        end
        G[μ, p, k] = s
        w.F[μ, p, k] = w.coef[1, p] * b.∇φ[μ, p, k] + s
    end
    M = view(w.base.M, 1:m, 1:m)
    for k in 1:3, l in k:3
        mul!(M, ao_gradient(b, k), transpose(view(w.F, 1:m, 1:n, l)))
        mul!(M, view(G, 1:m, 1:n, k), transpose(ao_gradient(b, l)), true, true)
        _tau_y!(w, b, k, l, fam)
        for ν in 1:m
            sν = w.slot[ν]
            iszero(sν) && continue
            gν = 3(w.atoms[sν] - 1) + l
            for μ in 1:m
                sμ = w.slot[μ]
                iszero(sμ) && continue
                gμ = 3(w.atoms[sμ] - 1) + k
                v = 2 * b.P[μ, ν] * w.base.M[μ, ν]
                w.Hb[gμ, gν, 1] += v
                k == l || (w.Hb[gν, gμ, 1] += v)
            end
        end
    end
    for p in 1:n, μ in 1:m
        sμ = w.slot[μ]
        iszero(sμ) && continue
        A = w.atoms[sμ]
        x = X[μ, p]
        cr, ct = w.coef[1, p], w.coef[5, p]
        for k in 1:3, l in k:3
            d2 = b.∇∇φ[μ, p, _d2(k, l)]
            v = 2 * cr * d2 * x
            for j in 1:3
                d3 = w.D3[μ, p, _d3(k, l, j)]
                xj = Xj[μ, p, j]
                v += 2 * w.coef[1 + j, p] * (d3 * x + d2 * xj) + ct * d3 * xj
            end
            w.Hb[3(A - 1) + k, 3(A - 1) + l, 1] += v
            k == l || (w.Hb[3(A - 1) + l, 3(A - 1) + k, 1] += v)
        end
    end
    return nothing
end

# The host's rows and columns of each term from the translational sum rule: every term of the batch
# is unchanged when all nuclei and the points move together, so the rows (and columns) of each
# component sum to zero; the entries off the host are filled and the host's are zero on entry.
function _sum_rule!(Hb::Array{T, 3}, h::Int, nat::Int) where {T}
    n3 = 3nat
    for t in 1:3, k in 1:3
        hk = 3(h - 1) + k
        for y in 1:n3
            s = zero(T)
            for A in 1:nat
                s += Hb[3(A - 1) + k, y, t]
            end
            Hb[hk, y, t] = -s
        end
    end
    for t in 1:3, l in 1:3
        hl = 3(h - 1) + l
        for x in 1:n3
            s = zero(T)
            for B in 1:nat
                s += Hb[x, 3(B - 1) + l, t]
            end
            Hb[x, hl, t] = -s
        end
    end
    return nothing
end

# The kernel term `Σ_p z^xᵀ K z^y` from the first-order densities (`stride` rows per point) into
# `w.Hb[:, :, 1]`, and the cross terms `Σ_p (e^x w^y + w^x e^y)` into `w.Hb[:, :, 2]`.
function _kernel_and_cross!(w::_XCSecondWorker{T}, n::Int, stride::Int, nx::Int, n3::Int) where {T}
    Q = view(w.Q, 1:nx, 1:nx)
    mul!(Q, transpose(view(w.Z, 1:(stride * n), 1:nx)), view(w.KZ, 1:(stride * n), 1:nx))
    for iy in 1:nx, ix in 1:nx
        w.Hb[_global_coordinate(w, ix), _global_coordinate(w, iy), 1] += Q[ix, iy]
    end
    Qw = view(w.Q, 1:nx, 1:n3)
    mul!(Qw, transpose(view(w.E, 1:n, 1:nx)), view(w.Wd, 1:n, 1:n3))
    for y in 1:n3, ix in 1:nx
        gx = _global_coordinate(w, ix)
        w.Hb[gx, y, 2] += Qw[ix, y]
        w.Hb[y, gx, 2] += Qw[ix, y]
    end
    return nothing
end

# The Hessian terms of the batch `ib`, closed shell, into `w.H`: with the point held, the derivatives
# along the atoms other than the host `h`, then the host's from the sum rule.
function _hessian_batch!(w::_XCSecondWorker{T}, job::_XCSecondJob{T}, ib::Int) where {T}
    base = w.base
    b = base.batch
    grid = job.grid
    r = grid.batches[ib]
    isempty(r) && return nothing
    h = grid.atom_of_point[first(r)]
    nat = w.bw.natoms
    n3 = 3nat
    evaluate_aos!(b, job.bs, grid.points, r, grid.shell_lists[ib]; derivatives = 2)
    density!(b, job.P)
    fam = Val(family(job.f))
    _tau!(b, job.P, fam)
    n = b.npts
    o = _kernel_views(base.out, n)
    _xc_eval2!(o, job.f, b, fam, Val(1))
    _second_products!(w.X, w.Xj, b, job.P)
    _ao_third!(w, b, job, ib, fam)
    na = _batch_atoms!(w, b, job.ao_atom, h)
    fill!(w.Hb, zero(T))
    _hessian_weights!(w, job, r, h, o)
    nx = 3na
    if nx > 0
        _first_order!(w, b, o, job, r, na, fam)
        _kernel_and_cross!(w, n, 5, nx, n3)
        _ao_second_terms!(w, b, fam, w.X, w.Xj)
    end
    _sum_rule!(w.Hb, h, nat)
    for i in eachindex(w.H)
        w.H[i] += w.Hb[i]
    end
    return nothing
end

"""
    xc_hessian_fixed!(H, ws::XCSecondWorkspace, P) -> H

Add to `H` (`3natom × 3natom`, coordinate `3(a − 1) + k`, indexed through its axes) the second
derivatives `∂²E_xc/∂X∂Y` of the exchange-correlation energy `E_xc = Σ_p w_p e(ρ_p, σ_p, τ_p)` of the
closed-shell density matrix `P` (the total), `P` held fixed, on the grid of the workspace with each
point moving with its host atom and the Becke weights following the nuclei, as in
[`xc_gradient!`](@ref). With `ρ^x`, `σ^x`, `τ^x` the first derivatives of the inputs at a point and
`e^x = v_ρ ρ^x + v_σ σ^x + v_τ τ^x`, the terms are

- the AO-derivative and kernel terms, `Σ_p w_p e^{xy}` at fixed weights:
  `e^{xy} = f''(x, y) + v_ρ ρ^{xy} + v_σ σ^{xy} + v_τ τ^{xy}`, `f''` from PureXC's order-2 derivatives
  along the first-order inputs, and `ρ^{xy}`, `σ^{xy} = 2∇ρ^x·∇ρ^y + 2∇ρ·∇ρ^{xy}`, `τ^{xy}` from the AO
  values, first, second and third derivatives (the third, which `∇ρ^{xy}` and `τ^{xy}` need, from the
  AOs evaluated on third-order Taylor numbers);
- the cross terms `Σ_p (w_p^x e^y + w_p^y e^x)`, with the first derivatives of the Becke weights;
- the weight second derivatives `Σ_p w_p^{xy} e_p`, from the logarithmic derivatives of the Becke cell
  products: each pair factor as a second-order PureTaylor number in the one variable `μ_AB`, and the
  closed-form first and second derivatives of `μ_AB` in the coordinates of its two nuclei.

For a meta-GGA, `τ` enters each kind of term. Per point the derivatives are taken along the atoms
other than the host with the point held; the host's rows and columns follow from the translational
sum rule (each term is unchanged when all nuclei move together), so the rows of each term sum to
zero up to rounding. The three terms are left in `ws.hessian[:, :, 1]`, `[:, :, 2]` and `[:, :, 3]`.
The batches are split over the workers and reduced in worker order, so the result is the same in
every run at a fixed number of workers. Per point the weight terms cost `O(natom²)` for the pairs and
`O(natom²)` for each cell whose product is not negligible, and the others `O(natom²)` plus the AO products.
Throws a `DimensionMismatch` for a `P` that is not `nao × nao` or an `H` that is not `3natom × 3natom`.
"""
function xc_hessian_fixed!(H::AbstractMatrix, ws::XCSecondWorkspace, P::AbstractMatrix)
    job = ws.job
    nao = size(job.P, 1)
    _check_square(P, nao, "the density matrix")
    _check_hessian_size(H, ws)
    _set_density!(job, P)
    job.spin[1] = 1
    return _hessian_run!(H, ws)
end

function _check_hessian_size(H::AbstractMatrix, ws::XCSecondWorkspace)
    n3 = 3 * length(ws.job.mol.atoms)
    size(H) == (n3, n3) ||
        throw(DimensionMismatch(@msg("dft: H must be $n3 × $n3, got $(size(H, 1)) × $(size(H, 2))")))
    return nothing
end

# Runs the Hessian job, leaves the terms summed over the workers in worker order in `ws.hessian`, and
# adds their sum to `H` through its axes.
function _hessian_run!(H::AbstractMatrix, ws::XCSecondWorkspace{T}) where {T}
    job = ws.job
    n3 = 3 * length(job.mol.atoms)
    job.mode[1] = 3
    _run_job!(ws)
    o1, o2 = firstindex(H, 1) - 1, firstindex(H, 2) - 1
    for t in 1:3, y in 1:n3, x in 1:n3
        s = zero(T)
        for w in job.workers
            s += w.H[x, y, t]
        end
        ws.hessian[x, y, t] = s
    end
    for y in 1:n3, x in 1:n3
        H[o1 + x, o2 + y] += ws.hessian[x, y, 1] + ws.hessian[x, y, 2] + ws.hessian[x, y, 3]
    end
    return H
end

# The potential derivative of the batch `ib` along each coordinate of the block, for separate spin
# densities, into the accumulators (α in slot `j`, β in `nd + j`). The block of spin `s` is
# `B^s = w (v_ρs φ/2 + c^s·∇φ)`, `c^s = 2 v_σss ∇ρs + v_σαβ ∇ρs'`, and along `x`
#     Bx^s = wx (v_ρs φ/2 + c^s·∇φ) + w (δv_ρs φ/2 + δc^s·∇φ) + w (v_ρs φx/2 + c^s·∇φx),
# `δc^s = 2 δv_σss ∇ρs + 2 v_σss ∇ρs^x + δv_σαβ ∇ρs' + v_σαβ ∇ρs'^x`, with `δv` along
# `σx = (2∇ρα·∇ρα^x, ∇ρα^x·∇ρβ + ∇ρα·∇ρβ^x, 2∇ρβ·∇ρβ^x)`; the τ part as the closed shell's per spin.
function _vx_batch_spin!(w::_XCSecondWorker{T}, job::_XCSecondJob{T}, ib::Int) where {T}
    base = w.base
    b = base.batch
    grid = job.grid
    r = grid.batches[ib]
    isempty(r) && return nothing
    h = grid.atom_of_point[first(r)]
    evaluate_aos!(b, job.bs, grid.points, r, grid.shell_lists[ib]; derivatives = 2)
    density!(b, job.P, job.Pβ)
    fam = Val(family(job.f))
    _tau!(b, job.P, job.Pβ, fam)
    n, m = b.npts, b.nφ
    o = _kernel_views(base.outu, n)
    _xc_eval2!(o, job.f, b, fam, Val(2))
    _second_products!(w.X, w.Xj, b, job.P)
    _second_products!(w.Xβ, w.Xjβ, b, job.Pβ)
    _weight_derivatives!(w.Wd, w.bw, grid, r, h)
    for p in 1:n
        wp = grid.weights[first(r) + p - 1]
        vaa, vab, vbb = _vsigma3(o, p, fam)
        for s in 1:2
            B = s == 1 ? base.B : base.Bβ
            vss = s == 1 ? vaa : vbb
            vr = o.vrho[s, p] / 2
            c1 = 2 * vss * b.gρs[1, s, p] + vab * b.gρs[1, 3 - s, p]
            c2 = 2 * vss * b.gρs[2, s, p] + vab * b.gρs[2, 3 - s, p]
            c3 = 2 * vss * b.gρs[3, s, p] + vab * b.gρs[3, 3 - s, p]
            for μ in 1:m
                B[μ, p] = wp * (vr * b.φ[μ, p] + c1 * b.∇φ[μ, p, 1] + c2 * b.∇φ[μ, p, 2] + c3 * b.∇φ[μ, p, 3])
            end
        end
    end
    M = view(base.M, 1:m, 1:m)
    nd = job.nd[1]
    for j in 1:nd
        x = job.cs[j]
        A = (x - 1) ÷ 3 + 1
        k = x - 3(A - 1)
        _coordinate_aos!(w, b, job.ao_atom, A, k, h)
        for p in 1:n
            wp = grid.weights[first(r) + p - 1]
            wx = w.Wd[p, x]
            ρa, ha1, ha2, ha3, τa = _density_derivative(w, w.X, w.Xj, m, p)
            ρb, hb1, hb2, hb3, τb = _density_derivative(w, w.Xβ, w.Xjβ, m, p)
            ax, ay, az = b.gρs[1, 1, p], b.gρs[2, 1, p], b.gρs[3, 1, p]
            bx, by, bz = b.gρs[1, 2, p], b.gρs[2, 2, p], b.gρs[3, 2, p]
            ρ1 = (ρa, ρb)
            σ1 = (
                2 * (ax * ha1 + ay * ha2 + az * ha3),
                ha1 * bx + ha2 * by + ha3 * bz + ax * hb1 + ay * hb2 + az * hb3,
                2 * (bx * hb1 + by * hb2 + bz * hb3),
            )
            τ1 = (τa, τb)
            vaa, vab, vbb = _vsigma3(o, p, fam)
            dsaa = _dv_sigma(o, 1, p, ρ1, σ1, τ1, fam)
            dsab = _dv_sigma(o, 2, p, ρ1, σ1, τ1, fam)
            dsbb = _dv_sigma(o, 3, p, ρ1, σ1, τ1, fam)
            for s in 1:2
                Bx = s == 1 ? w.Bx : w.Bxβ
                vss, dss = s == 1 ? (vaa, dsaa) : (vbb, dsbb)
                g1, g2, g3 = b.gρs[1, s, p], b.gρs[2, s, p], b.gρs[3, s, p]
                o1, o2, o3 = b.gρs[1, 3 - s, p], b.gρs[2, 3 - s, p], b.gρs[3, 3 - s, p]
                h1, h2, h3 = s == 1 ? (ha1, ha2, ha3) : (hb1, hb2, hb3)
                k1, k2, k3 = s == 1 ? (hb1, hb2, hb3) : (ha1, ha2, ha3)
                vr = o.vrho[s, p] / 2
                dr = _dv_rho(o, s, p, ρ1, σ1, τ1, fam) / 2
                vt = _vtau(o, s, p, fam)
                dt = _dv_tau(o, s, p, ρ1, σ1, τ1, fam)
                c1 = 2 * vss * g1 + vab * o1
                c2 = 2 * vss * g2 + vab * o2
                c3 = 2 * vss * g3 + vab * o3
                d1 = 2 * dss * g1 + 2 * vss * h1 + dsab * o1 + vab * k1
                d2 = 2 * dss * g2 + 2 * vss * h2 + dsab * o2 + vab * k2
                d3 = 2 * dss * g3 + 2 * vss * h3 + dsab * o3 + vab * k3
                e0 = wx * vr + wp * dr
                e1, e2, e3 = wx * c1 + wp * d1, wx * c2 + wp * d2, wx * c3 + wp * d3
                a0 = wp * vr
                a1, a2, a3 = wp * c1, wp * c2, wp * c3
                for μ in 1:m
                    Bx[μ, p] = e0 * b.φ[μ, p] + e1 * b.∇φ[μ, p, 1] + e2 * b.∇φ[μ, p, 2] + e3 * b.∇φ[μ, p, 3] +
                        a0 * w.φx[μ, p] + a1 * w.∇φx[μ, p, 1] + a2 * w.∇φx[μ, p, 2] + a3 * w.∇φx[μ, p, 3]
                end
                w.wτx[2s - 1, p] = (wx * vt + wp * dt) / 4
                w.wτx[2s, p] = wp * vt / 2
            end
        end
        for s in 1:2
            mul!(M, ao_values(b), transpose(view(s == 1 ? w.Bx : w.Bxβ, 1:m, 1:n)))
            mul!(M, view(w.φx, 1:m, 1:n), transpose(view(s == 1 ? base.B : base.Bβ, 1:m, 1:n)), true, true)
            _tau_block_x!(w, b, n, 2s - 1, fam)
            _scatter_m!(w.acc[s == 1 ? j : nd + j], base.M, b)
        end
    end
    return nothing
end

"""
    xc_potential_derivative!(Vxα, Vxβ, ws::XCSecondWorkspace, Pα, Pβ; coords = 1:3natom) -> (Vxα, Vxβ)

The derivative for separate spin density matrices: `Vxσ[:, :, j]` is the derivative of the potential
`V^σ` of [`xc_energy_potential!`](@ref) at `(Pα, Pβ)` along the `j`-th coordinate of `coords`, with the
same three terms per spin, the kernel along `(ρα^x, ρβ^x)`, `σ^x = (2∇ρα·∇ρα^x, ∇ρα^x·∇ρβ + ∇ρα·∇ρβ^x,
2∇ρβ·∇ρβ^x)` and `(τα^x, τβ^x)` with the spin-resolved second derivatives of PureXC. A pass over the
grid takes `max(nmax ÷ 2, 1)` coordinates. With `Pα = Pβ = P/2`, `Vxα = Vxβ` is the closed-shell `Vx`
of `P`.
"""
function xc_potential_derivative!(
        Vxα::AbstractArray{<:Any, 3}, Vxβ::AbstractArray{<:Any, 3}, ws::XCSecondWorkspace, Pα::AbstractMatrix, Pβ::AbstractMatrix;
        coords::AbstractUnitRange{<:Integer} = 1:(3 * length(ws.job.mol.atoms))
    )
    job = ws.job
    nao = size(job.P, 1)
    n3 = 3 * length(job.mol.atoms)
    _check_square(Pα, nao, "the α density matrix")
    _check_square(Pβ, nao, "the β density matrix")
    _check_stack(Vxα, nao, "Vxα")
    _check_stack(Vxβ, nao, "Vxβ")
    (size(Vxα, 3) == length(coords) && size(Vxβ, 3) == length(coords)) ||
        throw(DimensionMismatch(@msg("dft: Vxα and Vxβ must have one slice per coordinate, $(length(coords)), got $(size(Vxα, 3)) and $(size(Vxβ, 3))")))
    (isempty(coords) || (first(coords) >= 1 && last(coords) <= n3)) ||
        throw(ArgumentError(@msg("dft: coords must lie in 1:$n3, got $(first(coords)):$(last(coords))")))
    _set_density!(job, Pα, Pβ)
    job.spin[1] = 2
    job.mode[1] = 2
    ka, kb = axes(Vxα, 3), axes(Vxβ, 3)
    K = length(coords)
    half = max(ws.nmax ÷ 2, 1)
    for k0 in 0:half:(K - 1)
        nd = min(half, K - k0)
        job.nd[1] = nd
        for j in 1:nd
            job.cs[j] = Int(first(coords)) + k0 + j - 1
        end
        _run_job!(ws)
        for j in 1:nd
            _reduce_slot!(view(Vxα, :, :, ka[first(ka) + k0 + j - 1]), ws, j)
            _reduce_slot!(view(Vxβ, :, :, kb[first(kb) + k0 + j - 1]), ws, nd + j)
        end
    end
    return Vxα, Vxβ
end

# The first-order densities for separate spins: rows `10(p − 1) + 1:5` of `w.Z` hold `z^x` of α,
# `6:10` of β; `w.KZ` the kernel images with `z^xᵀ K z^y = w (f''(x, y) + 2 v_σαα ∇ρα^x·∇ρα^y +
# v_σαβ (∇ρα^x·∇ρβ^y + ∇ρβ^x·∇ρα^y) + 2 v_σββ ∇ρβ^x·∇ρβ^y)`; `w.E` the first-order energy densities.
function _first_order_spin!(w::_XCSecondWorker{T}, b::AOBatch{T}, o, job::_XCSecondJob{T}, r::UnitRange{Int}, na::Int, fam::Val) where {T}
    nx = 3na
    for p in 1:b.npts
        q = 10(p - 1)
        for ix in 1:nx, i in 1:10
            w.Z[q + i, ix] = zero(T)
        end
        for μ in 1:b.nφ
            ia = w.slot[μ]
            iszero(ia) && continue
            for s in 1:2
                X, Xj = s == 1 ? (w.X, w.Xj) : (w.Xβ, w.Xjβ)
                qs = q + 5(s - 1)
                x = X[μ, p]
                x1, x2, x3 = Xj[μ, p, 1], Xj[μ, p, 2], Xj[μ, p, 3]
                for k in 1:3
                    ix = 3(ia - 1) + k
                    dk = b.∇φ[μ, p, k]
                    d1, d2, d3 = b.∇∇φ[μ, p, _d2(k, 1)], b.∇∇φ[μ, p, _d2(k, 2)], b.∇∇φ[μ, p, _d2(k, 3)]
                    w.Z[qs + 1, ix] -= 2 * dk * x
                    w.Z[qs + 2, ix] -= 2 * (d1 * x + dk * x1)
                    w.Z[qs + 3, ix] -= 2 * (d2 * x + dk * x2)
                    w.Z[qs + 4, ix] -= 2 * (d3 * x + dk * x3)
                    w.Z[qs + 5, ix] -= d1 * x1 + d2 * x2 + d3 * x3
                end
            end
        end
        wp = job.grid.weights[first(r) + p - 1]
        ax, ay, az = b.gρs[1, 1, p], b.gρs[2, 1, p], b.gρs[3, 1, p]
        bx, by, bz = b.gρs[1, 2, p], b.gρs[2, 2, p], b.gρs[3, 2, p]
        vaa, vab, vbb = _vsigma3(o, p, fam)
        for ix in 1:nx
            ρa, ha1, ha2, ha3, τa = w.Z[q + 1, ix], w.Z[q + 2, ix], w.Z[q + 3, ix], w.Z[q + 4, ix], w.Z[q + 5, ix]
            ρb, hb1, hb2, hb3, τb = w.Z[q + 6, ix], w.Z[q + 7, ix], w.Z[q + 8, ix], w.Z[q + 9, ix], w.Z[q + 10, ix]
            ρ1 = (ρa, ρb)
            σ1 = (
                2 * (ax * ha1 + ay * ha2 + az * ha3),
                ha1 * bx + ha2 * by + ha3 * bz + ax * hb1 + ay * hb2 + az * hb3,
                2 * (bx * hb1 + by * hb2 + bz * hb3),
            )
            τ1 = (τa, τb)
            dsaa = _dv_sigma(o, 1, p, ρ1, σ1, τ1, fam)
            dsab = _dv_sigma(o, 2, p, ρ1, σ1, τ1, fam)
            dsbb = _dv_sigma(o, 3, p, ρ1, σ1, τ1, fam)
            w.KZ[q + 1, ix] = wp * _dv_rho(o, 1, p, ρ1, σ1, τ1, fam)
            w.KZ[q + 2, ix] = wp * (2 * dsaa * ax + dsab * bx + 2 * vaa * ha1 + vab * hb1)
            w.KZ[q + 3, ix] = wp * (2 * dsaa * ay + dsab * by + 2 * vaa * ha2 + vab * hb2)
            w.KZ[q + 4, ix] = wp * (2 * dsaa * az + dsab * bz + 2 * vaa * ha3 + vab * hb3)
            w.KZ[q + 5, ix] = wp * _dv_tau(o, 1, p, ρ1, σ1, τ1, fam)
            w.KZ[q + 6, ix] = wp * _dv_rho(o, 2, p, ρ1, σ1, τ1, fam)
            w.KZ[q + 7, ix] = wp * (2 * dsbb * bx + dsab * ax + 2 * vbb * hb1 + vab * ha1)
            w.KZ[q + 8, ix] = wp * (2 * dsbb * by + dsab * ay + 2 * vbb * hb2 + vab * ha2)
            w.KZ[q + 9, ix] = wp * (2 * dsbb * bz + dsab * az + 2 * vbb * hb3 + vab * ha3)
            w.KZ[q + 10, ix] = wp * _dv_tau(o, 2, p, ρ1, σ1, τ1, fam)
            w.E[p, ix] = o.vrho[1, p] * ρa + o.vrho[2, p] * ρb + vaa * σ1[1] + vab * σ1[2] + vbb * σ1[3] +
                _vtau(o, 1, p, fam) * τa + _vtau(o, 2, p, fam) * τb
        end
    end
    return nothing
end

# The coefficients of the AO-derivative terms of spin `s`: `(w v_ρs, w c^s, w v_τs)`,
# `c^s = 2 v_σss ∇ρs + v_σαβ ∇ρs'`.
function _spin_coefficients!(w::_XCSecondWorker{T}, b::AOBatch{T}, o, job::_XCSecondJob{T}, r::UnitRange{Int}, s::Int, fam::Val) where {T}
    for p in 1:b.npts
        wp = job.grid.weights[first(r) + p - 1]
        vaa, vab, vbb = _vsigma3(o, p, fam)
        vss = s == 1 ? vaa : vbb
        w.coef[1, p] = wp * o.vrho[s, p]
        for c in 1:3
            w.coef[1 + c, p] = wp * (2 * vss * b.gρs[c, s, p] + vab * b.gρs[c, 3 - s, p])
        end
        w.coef[5, p] = wp * _vtau(o, s, p, fam)
    end
    return nothing
end

# The Hessian terms of the batch `ib` for separate spin densities, into `w.H`.
function _hessian_batch_spin!(w::_XCSecondWorker{T}, job::_XCSecondJob{T}, ib::Int) where {T}
    base = w.base
    b = base.batch
    grid = job.grid
    r = grid.batches[ib]
    isempty(r) && return nothing
    h = grid.atom_of_point[first(r)]
    nat = w.bw.natoms
    n3 = 3nat
    evaluate_aos!(b, job.bs, grid.points, r, grid.shell_lists[ib]; derivatives = 2)
    density!(b, job.P, job.Pβ)
    fam = Val(family(job.f))
    _tau!(b, job.P, job.Pβ, fam)
    n = b.npts
    o = _kernel_views(base.outu, n)
    _xc_eval2!(o, job.f, b, fam, Val(2))
    _second_products!(w.Xβ, w.Xjβ, b, job.Pβ)
    _second_products!(w.X, w.Xj, b, job.P)
    _ao_third!(w, b, job, ib, fam)
    na = _batch_atoms!(w, b, job.ao_atom, h)
    fill!(w.Hb, zero(T))
    _hessian_weights!(w, job, r, h, o)
    nx = 3na
    if nx > 0
        _first_order_spin!(w, b, o, job, r, na, fam)
        _kernel_and_cross!(w, n, 10, nx, n3)
        _spin_coefficients!(w, b, o, job, r, 1, fam)
        _ao_second_terms!(w, b, fam, w.X, w.Xj)
        _gather_density_matrix!(b, job.Pβ)
        _spin_coefficients!(w, b, o, job, r, 2, fam)
        _ao_second_terms!(w, b, fam, w.Xβ, w.Xjβ)
    end
    _sum_rule!(w.Hb, h, nat)
    for i in eachindex(w.H)
        w.H[i] += w.Hb[i]
    end
    return nothing
end

"""
    xc_hessian_fixed!(H, ws::XCSecondWorkspace, Pα, Pβ) -> H

The Hessian for separate spin density matrices, `Pα` and `Pβ` held fixed: the terms of the closed
shell, with the first-order inputs of both spins and the spin-resolved second derivatives of PureXC
in the kernel term, and the AO-derivative terms of each spin with its own `X^σ = P^σ φ` and the
coefficients `v_ρσ`, `2 v_σσσ ∇ρσ + v_σαβ ∇ρσ'` and `v_τσ`. With `Pα = Pβ = P/2` the result is that of
`P`. The three terms are left in `ws.hessian`.
"""
function xc_hessian_fixed!(H::AbstractMatrix, ws::XCSecondWorkspace{T}, Pα::AbstractMatrix, Pβ::AbstractMatrix) where {T}
    job = ws.job
    nao = size(job.P, 1)
    _check_square(Pα, nao, "the α density matrix")
    _check_square(Pβ, nao, "the β density matrix")
    _check_hessian_size(H, ws)
    _set_density!(job, Pα, Pβ)
    job.spin[1] = 2
    return _hessian_run!(H, ws)
end

# `ρ¹`, `∇ρ¹` and, for a meta-GGA, `τ¹` of the density matrix `D` whose products `X = Dφ` and
# `Xj = D ∂_jφ` are given, into the row `s` of the worker's buffers.
function _product_density!(w::_XCSecondWorker{T}, b::AOBatch{T}, X::Matrix{T}, Xj::Array{T, 3}, s::Int, fam::Val) where {T}
    _density_pass!(view(w.r1, s, :), view(w.g1, :, s, :), b, X)
    _product_tau!(view(w.t1, s, :), b, Xj, fam)
    return nothing
end
_product_tau!(::AbstractVector, ::AOBatch, ::Array, ::Union{Val{:lda}, Val{:gga}}) = nothing
# `τ[p] = ½ Σ_c Σ_μ ∂_cφ X^c` for the products `Xj` of a density matrix.
function _product_tau!(τ::AbstractVector{T}, b::AOBatch{T}, Xj::Array{T, 3}, ::Val{:mgga}) where {T}
    for p in 1:b.npts
        t = zero(T)
        for c in 1:3, μ in 1:b.nφ
            t += b.∇φ[μ, p, c] * Xj[μ, p, c]
        end
        τ[p] = t / 2
    end
    return nothing
end

# The basis and τ terms of `xc_gradient!` with the coefficients in `w.coef` and the products `X`, `Xj`.
function _gradient_terms!(w::_XCSecondWorker{T}, grid::MolecularGrid{T}, ao_atom::Vector{Int}, X::Matrix{T}, Xj::Array{T, 3}, r::UnitRange{Int}, fam::Val) where {T}
    b = w.base.batch
    hosts = grid.atom_of_point
    _xc_basis_term!(w.Gb, b, X, Xj, w.coef, ao_atom, hosts, r)
    _xc_tau_term!(w.Gb, b, Xj, w.coef, ao_atom, hosts, r, fam)
    return nothing
end

# The Becke term with the per-point numbers `w.c`.
function _gradient_weights!(w::_XCSecondWorker, grid::MolecularGrid, mol::Molecule, r::UnitRange{Int})
    becke_weight_gradient_contract!(
        w.Gw, mol, view(grid.points, :, r), view(grid.atom_of_point, r), view(w.c, 1:length(r)), w.bw,
    )
    return nothing
end

# `tr(D V_xc^x)` of the batch `ib` for every nuclear coordinate, closed shell, `D = job.D[1]`: the
# derivative of the terms of `xc_gradient!` along `D`. The basis and τ terms are linear in the
# coefficients and in the products, so there are two of each: the coefficients
# `w (v_ρ, 2 v_σ ∇ρ, v_τ)` with the products of `D`, and their changes
# `w (δv_ρ, 2 (δv_σ ∇ρ + v_σ ∇ρ¹), δv_τ)` with those of `P`. The energy density of the Becke term
# changes by `v_ρ ρ¹ + v_σ σ¹ + v_τ τ¹`, `σ¹ = 2∇ρ·∇ρ¹`.
function _vgradient_batch!(w::_XCSecondWorker, job::_XCSecondJob, ib::Int)
    grid = job.grid
    r = grid.batches[ib]
    evaluate_aos!(w.base.batch, job.bs, grid.points, r, grid.shell_lists[ib]; derivatives = 2)
    fam = Val(family(job.f))
    _vgradient_terms!(w, _batch_table!(w, job, r, fam, Val(1)), grid, job.mol, job.ao_atom, job.P, job.D[1], r, fam)
    return nothing
end
# The same from the kernel table `o` of the points `r`. The functional enters by its family alone, so this is compiled once per family.
function _vgradient_terms!(
        w::_XCSecondWorker{T}, o, grid::MolecularGrid{T}, mol::Molecule, ao_atom::Vector{Int}, P::Matrix{T}, D::Matrix{T}, r::UnitRange{Int}, fam::Val,
    ) where {T}
    b = w.base.batch
    n = b.npts
    _second_products!(w.Xβ, w.Xjβ, b, D)
    _product_density!(w, b, w.Xβ, w.Xjβ, 1, fam)
    for p in 1:n
        wp = grid.weights[first(r) + p - 1]
        vs = 2 * wp * _vsigma(o, p, fam)
        g = _table_gradient(o, 1, p, fam)
        w.coef[1, p] = wp * o.vrho[1, p]
        for c in 1:3
            w.coef[1 + c, p] = vs * g[c]
        end
        w.coef[5, p] = wp * _vtau(o, 1, p, fam)
    end
    _gradient_terms!(w, grid, ao_atom, w.Xβ, w.Xjβ, r, fam)
    for p in 1:n
        wp = grid.weights[first(r) + p - 1]
        ρ1 = (w.r1[1, p],)
        g = _table_gradient(o, 1, p, fam)
        σ1 = (2 * (g[1] * w.g1[1, 1, p] + g[2] * w.g1[2, 1, p] + g[3] * w.g1[3, 1, p]),)
        τ1 = (_tau1(w, 1, p, fam),)
        vs = _vsigma(o, p, fam)
        ds = _dv_sigma(o, 1, p, ρ1, σ1, τ1, fam)
        w.c[p] = wp * (o.vrho[1, p] * ρ1[1] + vs * σ1[1] + _vtau(o, 1, p, fam) * τ1[1])
        w.coef[1, p] = wp * _dv_rho(o, 1, p, ρ1, σ1, τ1, fam)
        for c in 1:3
            w.coef[1 + c, p] = 2 * wp * (ds * g[c] + vs * w.g1[c, 1, p])
        end
        w.coef[5, p] = wp * _dv_tau(o, 1, p, ρ1, σ1, τ1, fam)
    end
    _second_products!(w.X, w.Xj, b, P)
    _gradient_terms!(w, grid, ao_atom, w.X, w.Xj, r, fam)
    _gradient_weights!(w, grid, mol, r)
    return nothing
end

# The same for separate spin densities, `D = (job.D[1], job.D[2])`, summed over the spins. The
# coefficients of `∇φ` of spin `s` are `w (2 v_σss ∇ρs + v_σαβ ∇ρs')`, and `σ¹` is that of
# `_kernel_batch_spin!`.
function _vgradient_batch_spin!(w::_XCSecondWorker, job::_XCSecondJob, ib::Int)
    grid = job.grid
    r = grid.batches[ib]
    evaluate_aos!(w.base.batch, job.bs, grid.points, r, grid.shell_lists[ib]; derivatives = 2)
    fam = Val(family(job.f))
    _vgradient_terms_spin!(w, _batch_table!(w, job, r, fam, Val(2)), grid, job.mol, job.ao_atom, (job.P, job.Pβ), (job.D[1], job.D[2]), r, fam)
    return nothing
end
# The same from the kernel table `o` of the points `r`, compiled once per family.
function _vgradient_terms_spin!(
        w::_XCSecondWorker{T}, o, grid::MolecularGrid{T}, mol::Molecule, ao_atom::Vector{Int}, P::NTuple{2, Matrix{T}}, D::NTuple{2, Matrix{T}}, r::UnitRange{Int},
        fam::Val,
    ) where {T}
    b = w.base.batch
    n = b.npts
    for s in 1:2
        _second_products!(w.Xβ, w.Xjβ, b, D[s])
        _product_density!(w, b, w.Xβ, w.Xjβ, s, fam)
        for p in 1:n
            wp = grid.weights[first(r) + p - 1]
            vaa, vab, vbb = _vsigma3(o, p, fam)
            vss = s == 1 ? vaa : vbb
            gs, go = _table_gradient(o, s, p, fam), _table_gradient(o, 3 - s, p, fam)
            w.coef[1, p] = wp * o.vrho[s, p]
            for c in 1:3
                w.coef[1 + c, p] = wp * (2 * vss * gs[c] + vab * go[c])
            end
            w.coef[5, p] = wp * _vtau(o, s, p, fam)
        end
        _gradient_terms!(w, grid, ao_atom, w.Xβ, w.Xjβ, r, fam)
    end
    for s in 1:2
        for p in 1:n
            wp = grid.weights[first(r) + p - 1]
            ρ1 = (w.r1[1, p], w.r1[2, p])
            ga, gb = _table_gradient(o, 1, p, fam), _table_gradient(o, 2, p, fam)
            gs, go = s == 1 ? (ga, gb) : (gb, ga)
            σaa, σab, σbb = zero(T), zero(T), zero(T)
            for c in 1:3
                σaa += 2 * ga[c] * w.g1[c, 1, p]
                σab += w.g1[c, 1, p] * gb[c] + ga[c] * w.g1[c, 2, p]
                σbb += 2 * gb[c] * w.g1[c, 2, p]
            end
            σ1 = (σaa, σab, σbb)
            τ1 = (_tau1(w, 1, p, fam), _tau1(w, 2, p, fam))
            vaa, vab, vbb = _vsigma3(o, p, fam)
            vss = s == 1 ? vaa : vbb
            dss = _dv_sigma(o, s == 1 ? 1 : 3, p, ρ1, σ1, τ1, fam)
            dab = _dv_sigma(o, 2, p, ρ1, σ1, τ1, fam)
            w.c[p] = wp * (
                o.vrho[1, p] * ρ1[1] + o.vrho[2, p] * ρ1[2] + vaa * σaa + vab * σab + vbb * σbb +
                    _vtau(o, 1, p, fam) * τ1[1] + _vtau(o, 2, p, fam) * τ1[2]
            )
            w.coef[1, p] = wp * _dv_rho(o, s, p, ρ1, σ1, τ1, fam)
            for c in 1:3
                w.coef[1 + c, p] = wp * (
                    2 * (dss * gs[c] + vss * w.g1[c, s, p]) + dab * go[c] + vab * w.g1[c, 3 - s, p]
                )
            end
            w.coef[5, p] = wp * _dv_tau(o, s, p, ρ1, σ1, τ1, fam)
        end
        _second_products!(w.X, w.Xj, b, P[s])
        _gradient_terms!(w, grid, ao_atom, w.X, w.Xj, r, fam)
    end
    _gradient_weights!(w, grid, mol, r)
    return nothing
end

# The run of the chunks for `spins` densities; the two terms, reduced in worker order, are left in `ws.gradient` and added to `G`.
function _vgradient_run!(G::AbstractMatrix, ws::XCSecondWorkspace{T}, spins::Int) where {T}
    job = ws.job
    _use_kernel!(job, spins)
    job.spin[1] = spins
    job.mode[1] = 4
    _run_job!(ws)
    job.kind[2] = job.kind[1]
    o1, o2 = firstindex(G, 1) - 1, firstindex(G, 2) - 1
    for k in 1:3, a in axes(ws.gradient, 1)
        s, sw = zero(T), zero(T)
        for w in ws.job.workers
            s += w.Gb[a, k]
            sw += w.Gw[a, k]
        end
        ws.gradient[a, k, 1] = s
        ws.gradient[a, k, 2] = sw
        G[o1 + a, o2 + k] += s + sw
    end
    return G
end

"""
    xc_potential_gradient!(G, ws::XCSecondWorkspace, P, D) -> G

Add to `G` (`natom × 3`, as in [`xc_gradient!`](@ref)) the derivative of the exchange-correlation
potential matrix at the closed-shell density matrix `P` (the total), traced with a second density
matrix: `G[a, k] += tr(D ∂V_xc[P]/∂X_{a,k})`, `P` and `D` held fixed. It equals the trace of `D` with
each matrix of [`xc_potential_derivative!`](@ref), in one pass over the grid and without forming the
matrices. Because `V_xc = ∂E_xc/∂P`, it is also the derivative of `xc_gradient!` along `D`, and it is
computed as such: with `X^P = Pφ`, `X^D = Dφ` and `ρ¹`, `∇ρ¹`, `τ¹` the density of `D`,

- the basis and τ terms of `xc_gradient!` with its own coefficients and the products `X^D`;
- the same terms with `X^P` and the changed coefficients `δv_ρ`, `2 (δv_σ ∇ρ + v_σ ∇ρ¹)` and `δv_τ`,
  `δv` the kernel along `(ρ¹, σ¹ = 2∇ρ·∇ρ¹, τ¹)` as in [`xc_kernel_contract!`](@ref);
- the Becke weight term with `v_ρ ρ¹ + v_σ σ¹ + v_τ τ¹` in the place of the energy density.

After a call the first two are in `ws.gradient[:, :, 1]` and the third in `ws.gradient[:, :, 2]`. `D`
is any symmetric matrix; its density is not clipped. The rows of `G` sum to zero up to rounding, the
batches are split over the workers and reduced in worker order, so the result is the same in every
run at a fixed number of workers, and nothing is allocated. `P`, `D` and `G` are read and written
through their axes. Throws a `DimensionMismatch` for a `P` or `D` that is not `nao × nao` or a `G`
that is not `natom × 3`.
"""
function xc_potential_gradient!(G::AbstractMatrix, ws::XCSecondWorkspace, P::AbstractMatrix, D::AbstractMatrix)
    job = ws.job
    nao = size(job.P, 1)
    _check_square(P, nao, "the density matrix")
    _check_square(D, nao, "the second density matrix")
    _check_gradient_sizes(G, size(ws.gradient, 1))
    _set_density!(job, P)
    _copy_through_axes!(job.D[1], D)
    return _vgradient_run!(G, ws, 1)
end

"""
    xc_potential_gradient!(G, ws::XCSecondWorkspace, Pα, Pβ, Dα, Dβ) -> G

The same for separate spin density matrices: adds `Σ_σ tr(D_σ ∂V^σ_xc[Pα, Pβ]/∂X)`. With
`Pα = Pβ = P/2` and `Dα = Dβ = D/2` it is the closed-shell result of `(P, D)`.
"""
function xc_potential_gradient!(
        G::AbstractMatrix, ws::XCSecondWorkspace, Pα::AbstractMatrix, Pβ::AbstractMatrix, Dα::AbstractMatrix, Dβ::AbstractMatrix
    )
    job = ws.job
    nao = size(job.P, 1)
    _check_square(Pα, nao, "the α density matrix")
    _check_square(Pβ, nao, "the β density matrix")
    _check_square(Dα, nao, "the second α density matrix")
    _check_square(Dβ, nao, "the second β density matrix")
    _check_gradient_sizes(G, size(ws.gradient, 1))
    _set_density!(job, Pα, Pβ)
    _copy_through_axes!(job.D[1], Dα)
    _copy_through_axes!(job.D[2], Dβ)
    return _vgradient_run!(G, ws, 2)
end
