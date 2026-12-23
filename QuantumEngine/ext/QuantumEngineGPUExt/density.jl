# The density at any points on a device: the checks, the host side of a pass over the points and the work of one item.
# `Launch` holds what touches the device.

# A pass forms the fields of this many blocks of the CPU evaluation (256 points each, fewer at the edges of a grid) before
# they are copied to the host, so the memory of a pass does not grow with the number of points.
const PASS_BLOCKS = 1024

# The evaluation of one density matrix on a grid.
const _GridJob{T} = _DensityJob{T, 1, CubeGrid{T}}

# What `job` asks for: the order of the derivatives of the density, the numbers per density and point (ρ, ∇ρ, the second
# derivatives, τ), the order of the derivatives of the orbitals, and how many layers of `Φ` are multiplied by the density matrix.
function _density_layout(job::_DensityJob)
    f = job.fields
    derivatives = isempty(f.grad[1]) ? 0 : isempty(f.hess[1]) ? 1 : 2
    return (;
        derivatives, width = (1, 4, 10)[derivatives + 1] + job.tau, orbitals = max(derivatives, Int(job.tau)),
        products = derivatives == 2 || job.tau ? 4 : 1,
    )
end

# The lengths of the arrays that the passes of an evaluation share, for at most `npass` points: `Φ`, `X = P Φ`, `P[idx, idx]`, the fields
# `D`, the points, and the lists of shells and of functions. A pass has one block of `max_points` points or more blocks, all but the last
# without room for another batch, and a block has at most every shell.
function _density_lengths(job::_DensityJob{T, N}, npass::Int, max_points::Int) where {T, N}
    (; width, orbitals, products) = _density_layout(job)
    nao, n = job.bs.nao, min(npass, max_points)
    nblocks = cld(npass, max(max_points - BLOCK_POINTS + 1, 1))
    return (;
        Φ = (1, 4, 10)[orbitals + 1] * nao * n, X = products * nao * n, Pb = nao^2, D = N * width * npass, points = 3 * npass,
        shell = nblocks * length(job.bs.shells), idx = nblocks * nao,
    )
end

# The device memory of an evaluation whose basis is `h` on the host.
function _density_bytes(h::DeviceBasis, job::_DensityJob{T, N}, npass::Int, max_points::Int) where {T, N}
    n = _density_lengths(job, npass, max_points)
    reals = n.Φ + n.X + n.Pb + n.D + n.points + N * job.bs.nao^2 + length(h.center) + 4 * length(h.alpha) + length(h.norm)
    ints = 2 * n.shell + n.idx + length(h.l) + length(h.prim_start) + length(h.lxyz) + length(h.comp_start)
    return reals * sizeof(T) + ints * sizeof(Int32)
end

function Analysis.density_on_device(
        backend::Backend, job::_DensityJob{T}, device_memory_limit_bytes::Int; max_points::Int = DEVICE_BLOCK, pass_blocks::Int = PASS_BLOCKS,
    ) where {T <: AbstractFloat}
    _check_precision(backend, _has_float64(backend), T)
    h = _host_basis(job.bs)
    npass = min(_npoints(job.source), pass_blocks * BLOCK_POINTS)
    bytes = _density_bytes(h, job, npass, max_points)
    bytes <= device_memory_limit_bytes ||
        throw(ArgumentError(@msg("gpu: the density needs $bytes bytes of device memory, above device_memory_limit_bytes = $device_memory_limit_bytes")))
    replaced = Ref(0)
    _in_task(() -> replaced[] = Launch.density_passes(backend, h, job, npass, max_points, pass_blocks))
    return replaced[]
end

# The points of the blocks `ks` of `job`, with the shells that reach each block, as a grid without weights, and their numbers.
function _pass_grid(job::_DensityJob{T}, ks::UnitRange{Int}) where {T}
    w = first(job.workers)
    points = Matrix{T}(undef, 3, length(ks) * BLOCK_POINTS)
    index = Vector{Int}(undef, length(ks) * BLOCK_POINTS)
    batches, lists = UnitRange{Int}[], Vector{Int}[]
    n = 0
    for k in ks
        m = _fill_block!(w.points, w.index, job.source, k)
        copyto!(points, 3n + 1, w.points, 1, 3m)
        copyto!(index, n + 1, w.index, 1, m)
        push!(batches, (n + 1):(n + m))
        push!(lists, w.shells[1:_shell_list!(w.shells, job.bs, job.extents, w.points, 1, m)])
        n += m
    end
    return MolecularGrid{T}(points[:, 1:n], T[], Int[], batches, lists, BLOCK_POINTS), index
end

# The columns of `D`, one per point of `grid`, into the fields of `job`. A block with a negative ρ or τ, or a value that is not
# finite, is evaluated by the CPU, which sets rounding to 0 and throws for the rest; returns the number of those blocks.
function _store_pass(job::_DensityJob, ks::UnitRange{Int}, grid::MolecularGrid, index::Vector{Int}, D::Matrix)
    (; derivatives, width) = _density_layout(job)
    replaced = 0
    for (k, r) in zip(ks, grid.batches)
        if _usable(D, r, width, job.tau)
            for s in eachindex(job.P)
                _store_points!(job.fields, s, D, r, index, (s - 1) * width, derivatives, job.tau)
            end
        else
            _evaluate_block!(job, first(job.workers), k)
            replaced += 1
        end
    end
    return replaced
end

function _usable(D::Matrix{T}, r::UnitRange{Int}, width::Int, tau::Bool) where {T}
    for q in r, o in 0:width:(size(D, 1) - width)
        D[o + 1, q] >= zero(T) || return false
        tau && !(D[o + width, q] >= zero(T)) && return false
        for i in 1:width
            isfinite(D[o + i, q]) || return false
        end
    end
    return true
end

function _store_points!(f::DensityFields, s::Int, D::Matrix, r::UnitRange{Int}, index::Vector{Int}, o::Int, derivatives::Int, tau::Bool)
    rho, grad, hess, τ = f.rho[s], f.grad[s], f.hess[s], f.tau[s]
    for q in r
        i = index[q]
        rho[i] = D[o + 1, q]
        if derivatives >= 1
            for c in 1:3
                grad[c, i] = D[o + 1 + c, q]
            end
        end
        if derivatives == 2
            for c in 1:6
                hess[c, i] = D[o + 4 + c, q]
            end
        end
        tau && (τ[i] = D[o + (1, 4, 10)[derivatives + 1] + 1, q])
    end
    return nothing
end

# The work of one item.

# The fields at the point `p` of a block, point `q` of the pass, into the rows after `o` of `D`: ρ = Σ_μ φ_μ X_μ with `X = P φ`,
# for `derivatives` 1 and 2 ∇ρ = 2 Σ_μ ∇φ_μ X_μ, for 2 the rows xx, xy, xz, yy, yz, zz of 2 Σ_μ (∂_c∂_dφ_μ X_μ + ∂_dφ_μ (P ∂_cφ)_μ),
# and with `tau` τ = ½ Σ_c Σ_μ ∂_cφ_μ (P ∂_cφ)_μ in the row after them.
@inline function _fields_item!(D, o, q, Φ, X, p, m, derivatives, tau)
    ρ = gx = gy = gz = xx = xy = xz = yy = yz = zz = t = zero(eltype(D))
    for μ in 1:m
        x = X[μ, p, 1]
        ρ += Φ[μ, p, 1] * x
        if derivatives >= 1
            gx += Φ[μ, p, 2] * x
            gy += Φ[μ, p, 3] * x
            gz += Φ[μ, p, 4] * x
        end
        if derivatives == 2
            xx += Φ[μ, p, 5] * x + Φ[μ, p, 2] * X[μ, p, 2]
            xy += Φ[μ, p, 6] * x + Φ[μ, p, 3] * X[μ, p, 2]
            xz += Φ[μ, p, 7] * x + Φ[μ, p, 4] * X[μ, p, 2]
            yy += Φ[μ, p, 8] * x + Φ[μ, p, 3] * X[μ, p, 3]
            yz += Φ[μ, p, 9] * x + Φ[μ, p, 4] * X[μ, p, 3]
            zz += Φ[μ, p, 10] * x + Φ[μ, p, 4] * X[μ, p, 4]
        end
        if tau
            t += Φ[μ, p, 2] * X[μ, p, 2] + Φ[μ, p, 3] * X[μ, p, 3] + Φ[μ, p, 4] * X[μ, p, 4]
        end
    end
    D[o + 1, q] = ρ
    if derivatives >= 1
        D[o + 2, q] = 2 * gx
        D[o + 3, q] = 2 * gy
        D[o + 4, q] = 2 * gz
    end
    if derivatives == 2
        D[o + 5, q] = 2 * xx
        D[o + 6, q] = 2 * xy
        D[o + 7, q] = 2 * xz
        D[o + 8, q] = 2 * yy
        D[o + 9, q] = 2 * yz
        D[o + 10, q] = 2 * zz
    end
    if tau
        D[o + (derivatives == 2 ? 11 : derivatives == 1 ? 5 : 2), q] = t / 2
    end
    return nothing
end
