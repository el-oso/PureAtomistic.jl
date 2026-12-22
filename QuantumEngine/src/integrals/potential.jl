# The electrostatic potential of a density at many points and the integrals adjoint to it.
#
# With the Hermite expansion of each primitive pair (Helgaker, Jørgensen & Olsen (2000), §9.9),
# ⟨a|1/|r − s||b⟩ = Σ_tuv c^ab_tuv R_tuv(p, P − s) with c^ab_tuv = K_ab (2π/p) E^x_t E^y_u E^z_v. The
# potential contracts c with the density once per primitive pair, its adjoint contracts R with the
# charges once per primitive pair, and the field and the gradient read R one order up.

# The scratch of one chunk: the Hermite Coulomb table `R` of one point and its Boys values, the table
# `W` summed over points for each set of charges, the coefficients `c` (`ntuv × ncomponents`), each density in Hermite form `D`
# and its three ket derivatives `dD`, and the block of one shell pair at every point.
struct _PotentialScratch{T}
    R::Vector{T}
    Fm::Vector{T}
    W::Matrix{T}
    c::Matrix{T}
    D::Matrix{T}
    dD::Matrix{T}
    block::Matrix{T}
end

# Everything the chunks of a `PotentialWorkspace` read and write; it holds no worker pool, so the
# pool, which keeps the last job, does not keep its workspace reachable. Matrices are packed: entry
# `(μ, ν)`, `μ ≥ ν`, at `μ(μ − 1)/2 + ν`. The columns of `p`, `v`, `q` and `f` are the densities, potentials, charges and
# Fock matrices of one pass, `count[]` of them. `p` holds `P_μν + P_νμ`, and `P_μμ` on the diagonal.
struct _PotentialJob{T}
    bs::BasisSet{T}
    pairs::ShellPairData{T}
    tuv::Vector{NTuple{3, Int}}     # the exponents of each slot of `hermite_index`
    raised::Vector{NTuple{3, Int}}  # the slots of (t + 1, u, v), (t, u + 1, v) and (t, u, v + 1)
    points::Matrix{T}               # 3 × npoints
    M::Matrix{T}                    # the packed matrix of each point in core, else 0 × 0
    p::Matrix{T}
    q::Matrix{T}
    v::Matrix{T}
    f::Matrix{T}
    count::Base.RefValue{Int}
    E::Matrix{T}                    # 3 × npoints
    pairgrad::Matrix{T}             # 6 × npairs: the derivatives along the two centers of each shell pair
    scratch::Vector{_PotentialScratch{T}}
end

const _POTENTIAL_FILL = 1
const _POTENTIAL_V = 2
const _POTENTIAL_F = 3
const _POTENTIAL_FIELD = 4
const _POTENTIAL_GRADIENT = 5

"""
    PotentialWorkspace{T}
    PotentialWorkspace(bs::BasisSet{T}, npoints; nworkers = 1, memory_limit_bytes = 512_000_000, nblock = 1)

The workspace of [`potential!`](@ref), [`potential_fock!`](@ref), [`field!`](@ref) and
[`potential_gradient!`](@ref) on the basis set `bs` and `npoints` points.

When the integrals `⟨μ|1/|r − s_i||ν⟩` of every point, `nao(nao + 1)/2 × npoints` numbers, fit
`memory_limit_bytes`, they are computed once for a set of points (`in_core` is `true`), and
`potential!` and `potential_fock!` are matrix products. They are computed again when a call
gives other points. Above the limit each call computes the integrals it needs and stores none.

`nblock` is the number of densities, or of sets of charges, that one pass over the integrals takes: `potential!` and
`potential_fock!` of a stack run in passes of `nblock`. The vectors of a pass take `2 nblock (nao(nao + 1)/2 + npoints)` numbers, and each
worker two more of the Hermite functions of a shell pair per density.

With `nworkers > 1` the integrals run on `nworkers` chunks: `nworkers − 1` worker tasks, each of which
keeps a thread until `close(ws)`, and the calling task. Every result is `==` to the serial one. After
`close`, `potential!` and `potential_fock!` still work on integrals that are in core for the points
given; every call that computes integrals throws.

Throws an `ArgumentError` for a shell with `l > 5`, a negative `npoints`, an `nblock` below 1, and an `nworkers` below 1 or
above the threads that are free.
"""
struct PotentialWorkspace{T <: AbstractFloat}
    job::_PotentialJob{T}
    in_core::Bool
    filled::Base.RefValue{Bool}     # whether `job.M` holds the integrals of `job.points`
    nworkers::Int
    workers::Union{Nothing, ChunkWorkers{_PotentialJob{T}}}
end

function PotentialWorkspace(bs::BasisSet{T}, npoints::Integer; nworkers::Int = 1, memory_limit_bytes::Int = 512_000_000, nblock::Int = 1) where {T <: AbstractFloat}
    lmax = _check_lmax(bs)
    npoints >= 0 || throw(ArgumentError(@msg("integrals: PotentialWorkspace needs npoints ≥ 0, got $(npoints)")))
    nworkers >= 1 || throw(ArgumentError(@msg("integrals: nworkers must be ≥ 1, got $(nworkers)")))
    nblock >= 1 || throw(ArgumentError(@msg("integrals: nblock must be ≥ 1, got $(nblock)")))
    n = Int(npoints)
    npacked = bs.nao * (bs.nao + 1) ÷ 2
    in_core = npacked * n * sizeof(T) <= memory_limit_bytes
    # The gradient reads R one order above the largest L = 2 lmax.
    L = 2lmax + 1
    tuv = [(t, u, m - t - u) for m in 0:L for t in m:-1:0 for u in (m - t):-1:0]
    raised = [(hermite_index(t + 1, u, v), hermite_index(t, u + 1, v), hermite_index(t, u, v + 1)) for (t, u, v) in tuv]
    nc = ncart(lmax)^2
    scratch = [
        _PotentialScratch{T}(
            zeros(T, hermite_R_length(L)), zeros(T, L + 1), zeros(T, length(tuv), nblock), zeros(T, length(tuv), nc),
            zeros(T, length(tuv), nblock), zeros(T, length(tuv), 3), zeros(T, in_core ? nc : 0, in_core ? n : 0),
        ) for _ in 1:nworkers
    ]
    job = _PotentialJob{T}(
        bs, ShellPairData(bs; deriv_order = 1), tuv, raised, zeros(T, 3, n),
        Matrix{T}(undef, in_core ? npacked : 0, in_core ? n : 0), zeros(T, npacked, nblock), zeros(T, n, nblock), zeros(T, n, nblock),
        zeros(T, npacked, nblock), Ref(1),
        zeros(T, 3, n), zeros(T, 6, length(shell_pairs(bs))), scratch,
    )
    workers = nworkers == 1 ? nothing : ChunkWorkers{_PotentialJob{T}}(nworkers)
    return PotentialWorkspace{T}(job, in_core, Ref(false), nworkers, workers)
end

"""
    close(ws::PotentialWorkspace) -> nothing

Stop the worker tasks of a threaded [`PotentialWorkspace`](@ref) and free their threads. Closing a
closed or a serial workspace does nothing.
"""
function Base.close(ws::PotentialWorkspace)
    w = ws.workers
    isnothing(w) || close(w)
    return nothing
end

"""
    park!(ws::PotentialWorkspace) -> nothing

Idle the workers of a threaded [`PotentialWorkspace`](@ref); a call that computes integrals throws until
`unpark!(ws)` releases them.
"""
function park!(ws::PotentialWorkspace)
    w = ws.workers
    isnothing(w) || park!(w)
    return nothing
end

"""
    unpark!(ws::PotentialWorkspace) -> nothing

Release the workers that `park!(ws)` idled.
"""
function unpark!(ws::PotentialWorkspace)
    w = ws.workers
    isnothing(w) || unpark!(w)
    return nothing
end

function _run_potential!(ws::PotentialWorkspace, phase::Int)
    w = ws.workers
    if isnothing(w)
        chunk!(ws.job, phase, 1)
    else
        run_chunks!(w, ws.job, phase, ws.nworkers)
    end
    return nothing
end

# Checks the basis set and the points, and takes the points into the workspace.
function _set_points!(ws::PotentialWorkspace{T}, bs::BasisSet{T}, points::AbstractMatrix) where {T}
    job = ws.job
    bs === job.bs || throw(ArgumentError("integrals: the PotentialWorkspace was built for another basis set"))
    n = size(job.points, 2)
    size(points) == (3, n) ||
        throw(DimensionMismatch(@msg("integrals: the points are $(size(points, 1))×$(size(points, 2)), the workspace takes 3×$(n)")))
    for (x, i) in zip(points, eachindex(job.points))
        y = T(x)
        y == job.points[i] && continue
        job.points[i] = y
        ws.filled[] = false
    end
    return nothing
end

"""
    compute_integrals!(ws::PotentialWorkspace, bs::BasisSet, points::AbstractMatrix) -> nothing

Compute the integrals at `points` that a workspace in core keeps, unless it holds them already. A later
[`potential!`](@ref) or [`potential_fock!`](@ref) at the same points then needs no worker, so `ws` can be
closed before. Does nothing for a workspace that is not in core. Errors as for [`potential!`](@ref).
"""
function compute_integrals!(ws::PotentialWorkspace{T}, bs::BasisSet{T}, points::AbstractMatrix) where {T <: AbstractFloat}
    _set_points!(ws, bs, points)
    _fill_core!(ws)
    return nothing
end

# Computes the integrals of a workspace in core that does not hold those of its points.
function _fill_core!(ws::PotentialWorkspace)
    ws.in_core && !ws.filled[] || return nothing
    _run_potential!(ws, _POTENTIAL_FILL)
    ws.filled[] = true
    return nothing
end

function _check_potential_matrix(A::AbstractMatrix, name::String, nao::Int)
    size(A) == (nao, nao) ||
        throw(DimensionMismatch(@msg("integrals: $(name) is $(size(A, 1))×$(size(A, 2)), the basis has $(nao) functions")))
    return nothing
end

function _check_point_vector(x::AbstractVector, name::String, n::Int)
    length(x) == n || throw(DimensionMismatch(@msg("integrals: $(name) has $(length(x)) entries for $(n) points")))
    return nothing
end

# The values of `x` in their order into `y`, whatever the axes of either. `copyto!` on a view tests for aliasing
# and may copy.
function _copy_values!(y::AbstractArray, x::AbstractArray)
    for (a, i) in zip(x, eachindex(y))
        y[i] = a
    end
    return y
end

# The packed sums `P_μν + P_νμ` (and `P_μμ`) of `P`, whose contraction with a packed symmetric matrix
# is the trace of the product.
function _pack_density!(p::AbstractVector{T}, P::AbstractMatrix, nao::Int) where {T}
    _check_potential_matrix(P, "P", nao)
    o1, o2 = firstindex(P, 1) - 1, firstindex(P, 2) - 1
    k = 0
    for μ in 1:nao
        for ν in 1:(μ - 1)
            p[k + ν] = T(P[o1 + μ, o2 + ν]) + T(P[o1 + ν, o2 + μ])
        end
        p[k + μ] = T(P[o1 + μ, o2 + μ])
        k += μ
    end
    return nothing
end

"""
    potential!(v::AbstractVector, bs::BasisSet, P::AbstractMatrix, points::AbstractMatrix, ws::PotentialWorkspace) -> v

Write `v_i = Σ_μν P_μν ⟨μ|1/|r − s_i||ν⟩` for the points `s_i`, the columns of the `3 × npoints` matrix
`points` (bohr). It is positive for a density of electrons, whose electrostatic potential is `−v`.
Only the symmetric part of `P` contributes. The arrays may have any axes.

Throws a `DimensionMismatch` for an array of another size than `ws` was built for, and an
`ArgumentError` for another basis set.
"""
function potential!(v::AbstractVector, bs::BasisSet{T}, P::AbstractMatrix, points::AbstractMatrix, ws::PotentialWorkspace{T}) where {T <: AbstractFloat}
    job = ws.job
    _check_point_vector(v, "v", size(job.v, 1))
    _set_points!(ws, bs, points)
    _pack_density!(view(job.p, :, 1), P, bs.nao)
    _potential_pass!(ws, 1)
    _copy_values!(v, view(job.v, :, 1))
    return v
end

# The potentials of the first `nd` packed densities.
function _potential_pass!(ws::PotentialWorkspace, nd::Int)
    job = ws.job
    job.count[] = nd
    if ws.in_core
        _fill_core!(ws)
        # One column goes to the matrix–vector product.
        nd == 1 ? mul!(view(job.v, :, 1), transpose(job.M), view(job.p, :, 1)) :
            mul!(view(job.v, :, 1:nd), transpose(job.M), view(job.p, :, 1:nd))
    else
        _run_potential!(ws, _POTENTIAL_V)
    end
    return nothing
end

"""
    potential!(V::AbstractMatrix, bs::BasisSet, P::AbstractArray{<:Any,3}, points::AbstractMatrix, ws::PotentialWorkspace) -> V

The potentials of the density matrices `P[:, :, k]` in the columns of `V`, in passes over the integrals of `ws`'s `nblock`
densities. Errors as for the method of one density, and a `DimensionMismatch` for another number of columns.
"""
function potential!(V::AbstractMatrix, bs::BasisSet{T}, P::AbstractArray{<:Any, 3}, points::AbstractMatrix, ws::PotentialWorkspace{T}) where {T <: AbstractFloat}
    job = ws.job
    n, m = size(job.v)
    size(V) == (n, size(P, 3)) ||
        throw(DimensionMismatch(@msg("integrals: V is $(size(V, 1))×$(size(V, 2)), $(size(P, 3)) densities at $(n) points need $(n)×$(size(P, 3))")))
    _set_points!(ws, bs, points)
    oV, oP = firstindex(V, 2) - 1, firstindex(P, 3) - 1
    for start in 0:m:(size(P, 3) - 1)
        nd = min(m, size(P, 3) - start)
        for k in 1:nd
            _pack_density!(view(job.p, :, k), view(P, :, :, oP + start + k), bs.nao)
        end
        _potential_pass!(ws, nd)
        for k in 1:nd
            _copy_values!(view(V, :, oV + start + k), view(job.v, :, k))
        end
    end
    return V
end

"""
    potential_fock!(F::AbstractMatrix, bs::BasisSet, q::AbstractVector, points::AbstractMatrix, ws::PotentialWorkspace) -> F

Add `Σ_i q_i ⟨μ|1/|r − s_i||ν⟩` to `F`: the derivative of `q·v` of [`potential!`](@ref) along a
symmetric `P`. What is added is symmetric. Arguments and errors as for [`potential!`](@ref).
"""
function potential_fock!(F::AbstractMatrix, bs::BasisSet{T}, q::AbstractVector, points::AbstractMatrix, ws::PotentialWorkspace{T}) where {T <: AbstractFloat}
    job = ws.job
    nao = bs.nao
    _check_potential_matrix(F, "F", nao)
    _check_point_vector(q, "q", size(job.q, 1))
    _set_points!(ws, bs, points)
    _copy_values!(view(job.q, :, 1), q)
    _fock_pass!(ws, 1)
    _add_packed!(F, view(job.f, :, 1), nao)
    return F
end

# The packed matrices of the first `nd` sets of charges.
function _fock_pass!(ws::PotentialWorkspace, nd::Int)
    job = ws.job
    job.count[] = nd
    if ws.in_core
        _fill_core!(ws)
        nd == 1 ? mul!(view(job.f, :, 1), job.M, view(job.q, :, 1)) :
            mul!(view(job.f, :, 1:nd), job.M, view(job.q, :, 1:nd))
    else
        _run_potential!(ws, _POTENTIAL_F)
    end
    return nothing
end

function _add_packed!(F::AbstractMatrix, f::AbstractVector, nao::Int)
    o1, o2 = firstindex(F, 1) - 1, firstindex(F, 2) - 1
    k = 0
    for μ in 1:nao
        for ν in 1:(μ - 1)
            F[o1 + μ, o2 + ν] += f[k + ν]
            F[o1 + ν, o2 + μ] += f[k + ν]
        end
        F[o1 + μ, o2 + μ] += f[k + μ]
        k += μ
    end
    return nothing
end

"""
    potential_fock!(F::AbstractArray{<:Any,3}, bs::BasisSet, Q::AbstractMatrix, points::AbstractMatrix, ws::PotentialWorkspace) -> F

Add the matrix of the charges `Q[:, k]` to `F[:, :, k]`, in passes over the integrals of `ws`'s `nblock` sets of charges.
Errors as for the method of one set, and a `DimensionMismatch` for another number of matrices.
"""
function potential_fock!(F::AbstractArray{<:Any, 3}, bs::BasisSet{T}, Q::AbstractMatrix, points::AbstractMatrix, ws::PotentialWorkspace{T}) where {T <: AbstractFloat}
    job = ws.job
    n, m = size(job.q)
    size(Q, 1) == n && size(F) == (bs.nao, bs.nao, size(Q, 2)) ||
        throw(DimensionMismatch(@msg("integrals: $(size(F, 3)) matrices of $(size(F, 1))×$(size(F, 2)) for $(size(Q, 2)) sets of $(size(Q, 1)) charges; the workspace takes $(bs.nao) functions and $(n) points")))
    _set_points!(ws, bs, points)
    oF, oQ = firstindex(F, 3) - 1, firstindex(Q, 2) - 1
    for start in 0:m:(size(Q, 2) - 1)
        nd = min(m, size(Q, 2) - start)
        for k in 1:nd
            _copy_values!(view(job.q, :, k), view(Q, :, oQ + start + k))
        end
        _fock_pass!(ws, nd)
        for k in 1:nd
            _add_packed!(view(F, :, :, oF + start + k), view(job.f, :, k), bs.nao)
        end
    end
    return F
end

"""
    field!(E::AbstractMatrix, bs::BasisSet, P::AbstractMatrix, points::AbstractMatrix, ws::PotentialWorkspace) -> E

Write `E[k, i] = ∂v_i/∂s_{i,k}`, the derivative of the potential of [`potential!`](@ref) along the
point at fixed basis functions, into the `3 × npoints` matrix `E`. The integrals are computed in
every call. Arguments and errors as for [`potential!`](@ref).
"""
function field!(E::AbstractMatrix, bs::BasisSet{T}, P::AbstractMatrix, points::AbstractMatrix, ws::PotentialWorkspace{T}) where {T <: AbstractFloat}
    job = ws.job
    size(E) == size(job.E) ||
        throw(DimensionMismatch(@msg("integrals: E is $(size(E, 1))×$(size(E, 2)), the workspace takes 3×$(size(job.E, 2))")))
    _set_points!(ws, bs, points)
    _pack_density!(view(job.p, :, 1), P, bs.nao)
    job.count[] = 1
    _run_potential!(ws, _POTENTIAL_FIELD)
    _copy_values!(E, job.E)
    return E
end

"""
    potential_gradient!(G::AbstractMatrix, bs::BasisSet, P::AbstractMatrix, q::AbstractVector, points::AbstractMatrix, ws::PotentialWorkspace) -> G

Add `Σ_i q_i ∂v_i/∂R_{a,k}` to row `a`, column `k` of the `natom × 3` matrix `G`: the derivative of
the potential of [`potential!`](@ref) along the centers of the basis functions, the points staying
fixed. The integrals are computed in every call. `G` needs a row for every atom that carries basis
functions. Other arguments and errors as for [`potential!`](@ref).
"""
function potential_gradient!(
        G::AbstractMatrix, bs::BasisSet{T}, P::AbstractMatrix, q::AbstractVector, points::AbstractMatrix, ws::PotentialWorkspace{T}
    ) where {T <: AbstractFloat}
    job = ws.job
    natom = 0
    for s in bs.shells
        natom = max(natom, s.atom)
    end
    size(G, 2) == 3 && size(G, 1) >= natom ||
        throw(DimensionMismatch(@msg("integrals: G is $(size(G, 1))×$(size(G, 2)), the basis needs $(natom)×3")))
    _check_point_vector(q, "q", size(job.q, 1))
    _set_points!(ws, bs, points)
    _pack_density!(view(job.p, :, 1), P, bs.nao)
    job.count[] = 1
    _copy_values!(view(job.q, :, 1), q)
    _run_potential!(ws, _POTENTIAL_GRADIENT)
    o1, o2 = firstindex(G, 1) - 1, firstindex(G, 2) - 1
    for (n, (i, j)) in enumerate(shell_pairs(bs))
        a, b = bs.shells[i].atom, bs.shells[j].atom
        for k in 1:3
            G[o1 + a, o2 + k] += job.pairgrad[k, n]
            G[o1 + b, o2 + k] += job.pairgrad[3 + k, n]
        end
    end
    return G
end

# The points are split between the chunks for the potential and the field, the shell pairs for the
# other phases, so that every number comes from one chunk and does not depend on their count.
function chunk!(job::_PotentialJob, phase::Int, c::Int)
    w = length(job.scratch)
    s = job.scratch[c]
    if phase == _POTENTIAL_V || phase == _POTENTIAL_FIELD
        mine = c:w:size(job.points, 2)
        if phase == _POTENTIAL_V
            fill!(view(job.v, mine, 1:job.count[]), zero(eltype(job.v)))
        else
            fill!(view(job.E, :, mine), zero(eltype(job.E)))
        end
        for (i, j) in shell_pairs(job.bs)
            phase == _POTENTIAL_V ? _potential_pair!(job, s, i, j, mine) : _field_pair!(job, s, i, j, mine)
        end
    else
        for (i, j) in shell_pairs(job.bs)
            mod(pair_index(i, j) - 1, w) + 1 == c || continue
            if phase == _POTENTIAL_FILL
                _fill_pair!(job, s, i, j)
            elseif phase == _POTENTIAL_F
                _fock_pair!(job, s, i, j)
            else
                _gradient_pair!(job, s, i, j)
            end
        end
    end
    return nothing
end

# Writes `R^0_{tuv}(p, PC)` for `t + u + v ≤ L` into `s.R`: the unrolled recursion for the low orders,
# which most shell pairs have, else `hermite_R!`.
function _point_R!(s::_PotentialScratch{T}, L::Int, p::T, PC::SVector{3, T}) where {T}
    iszero(L) && return _unrolled_R!(s, Val(0), p, PC)
    L == 1 && return _unrolled_R!(s, Val(1), p, PC)
    L == 2 && return _unrolled_R!(s, Val(2), p, PC)
    L == 3 && return _unrolled_R!(s, Val(3), p, PC)
    hermite_R!(s.R, s.Fm, L, p, PC)
    return nothing
end

function _unrolled_R!(s::_PotentialScratch{T}, ::Val{L}, p::T, PC::SVector{3, T}) where {T, L}
    boys!(s.Fm, L, p * sum(abs2, PC))
    R0 = _hermite_R0(s.Fm, Val(L), p, PC[1], PC[2], PC[3])
    for k in eachindex(R0)
        s.R[k] = R0[k]
    end
    return nothing
end

_job_point(job, i::Int) = SVector(job.points[1, i], job.points[2, i], job.points[3, i])

# The position of the AO pair `(μ, ν)`, `μ ≥ ν`, in a packed matrix.
_packed(μ::Int, ν::Int) = μ * (μ - 1) ÷ 2 + ν

# The Hermite table entry `E_t^{ij}` of axis `ax` of primitive pair `k` in `pairs.E`, whose tables run
# one angular momentum above the shells.
@inline function _pair_E(pairs::ShellPairData, k::Int, la::Int, lb::Int, ax::Int, i::Int, j::Int, t::Int)
    n1, n2 = la + 2, lb + 2
    return pairs.E[pairs.E_offset[k] + (ax - 1) * n1 * n2 * (la + lb + 3) + 1 + i + n1 * (j + n2 * t)]
end

# The expansion coefficients `c^ab_tuv` of the primitive pair `k` of the shells `sa` and `sb` in the
# columns of `s.c`, one per component pair `(ia, ib)` in column-major order, normalization included.
function _coefficients!(job::_PotentialJob{T}, s::_PotentialScratch{T}, sa, sb, k::Int) where {T}
    la, lb = sa.l, sb.l
    pairs = job.pairs
    pref = pairs.Kab[k] * 2 * T(π) / pairs.zeta[k]
    nL = _hermite_level(la + lb + 1)
    ab = 0
    for ib in 1:ncart(lb), ia in 1:ncart(la)
        ab += 1
        ax, ay, az = cartesian_component(la, ia)
        bx, by, bz = cartesian_component(lb, ib)
        x = pref * pairs.comp_scale[sa.ao_offset + ia] * pairs.comp_scale[sb.ao_offset + ib]
        for h in 1:nL
            t, u, v = job.tuv[h]
            s.c[h, ab] = (t > ax + bx || u > ay + by || v > az + bz) ? zero(T) :
                x * _pair_E(pairs, k, la, lb, 1, ax, bx, t) * _pair_E(pairs, k, la, lb, 2, ay, by, u) * _pair_E(pairs, k, la, lb, 3, az, bz, v)
        end
    end
    return nothing
end

# `D_tuv = Σ_ab p_ab c^ab_tuv`: each density of one primitive pair in Hermite functions. Returns the
# number of its coefficients.
function _hermite_density!(job::_PotentialJob{T}, s::_PotentialScratch{T}, sa, sb, k::Int, same::Bool) where {T}
    _coefficients!(job, s, sa, sb, k)
    nL = _hermite_level(sa.l + sb.l + 1)
    na = ncart(sa.l)
    for b in 1:job.count[], h in 1:nL
        s.D[h, b] = zero(T)
    end
    for b in 1:job.count[], ib in 1:ncart(sb.l), ia in (same ? ib : 1):na
        x = job.p[_packed(sa.ao_offset + ia, sb.ao_offset + ib), b]
        ab = (ib - 1) * na + ia
        for h in 1:nL
            s.D[h, b] += x * s.c[h, ab]
        end
    end
    return nL
end

function _potential_pair!(job::_PotentialJob{T}, s::_PotentialScratch{T}, i::Int, j::Int, mine) where {T}
    sa, sb = job.bs.shells[i], job.bs.shells[j]
    nd = job.count[]
    for k in job.pairs.prim_range[pair_index(i, j)]
        nL = _hermite_density!(job, s, sa, sb, k, i == j)
        p, P = job.pairs.zeta[k], job.pairs.P[k]
        for n in mine
            _point_R!(s, sa.l + sb.l, p, P - _job_point(job, n))
            x = zero(T)
            for h in 1:nL
                x += s.D[h] * s.R[h]
            end
            job.v[n] += x
            for b in 2:nd
                x = zero(T)
                for h in 1:nL
                    x += s.D[h, b] * s.R[h]
                end
                job.v[n, b] += x
            end
        end
    end
    return nothing
end

# `Σ_tuv D_tuv R_{tuv + 1_k}` for the three axes `k`, from the table `R` of order `L + 1`: the
# derivative of `Σ_tuv D_tuv R_tuv(p, P − s)` along `P`, for the first density.
@inline function _shifted_sums(job::_PotentialJob{T}, s::_PotentialScratch{T}, R::AbstractArray{T}, nL::Int) where {T}
    D = view(s.D, 1:nL, 1)
    x = y = z = zero(T)
    for h in eachindex(D)
        hx, hy, hz = job.raised[h]
        x += D[h] * R[hx]
        y += D[h] * R[hy]
        z += D[h] * R[hz]
    end
    return SVector{3, T}(x, y, z)
end

function _field_pair!(job::_PotentialJob{T}, s::_PotentialScratch{T}, i::Int, j::Int, mine) where {T}
    sa, sb = job.bs.shells[i], job.bs.shells[j]
    for k in job.pairs.prim_range[pair_index(i, j)]
        nL = _hermite_density!(job, s, sa, sb, k, i == j)
        p, P = job.pairs.zeta[k], job.pairs.P[k]
        for n in mine
            _point_R!(s, sa.l + sb.l + 1, p, P - _job_point(job, n))
            d = _shifted_sums(job, s, s.R, nL)
            for ax in 1:3
                job.E[ax, n] -= d[ax]
            end
        end
    end
    return nothing
end

# The integrals of one shell pair at every point, stored in the rows of `job.M`.
function _fill_pair!(job::_PotentialJob{T}, s::_PotentialScratch{T}, i::Int, j::Int) where {T}
    sa, sb = job.bs.shells[i], job.bs.shells[j]
    L = sa.l + sb.l
    na, nb = ncart(sa.l), ncart(sb.l)
    nL = _hermite_level(L + 1)
    np = size(job.points, 2)
    fill!(view(s.block, 1:(na * nb), :), zero(T))
    for k in job.pairs.prim_range[pair_index(i, j)]
        _coefficients!(job, s, sa, sb, k)
        p, P = job.pairs.zeta[k], job.pairs.P[k]
        for n in 1:np
            _point_R!(s, L, p, P - _job_point(job, n))
            for ab in 1:(na * nb)
                x = zero(T)
                for h in 1:nL
                    x += s.c[h, ab] * s.R[h]
                end
                s.block[ab, n] += x
            end
        end
    end
    for n in 1:np, ib in 1:nb, ia in (i == j ? ib : 1):na
        job.M[_packed(sa.ao_offset + ia, sb.ao_offset + ib), n] = s.block[(ib - 1) * na + ia, n]
    end
    return nothing
end

# `W_tuv = Σ_n q_n R_tuv(p, P − s_n)` for `t + u + v ≤ L` and each set of charges. Returns the number of its entries.
function _summed_R!(job::_PotentialJob{T}, s::_PotentialScratch{T}, L::Int, k::Int) where {T}
    nd = job.count[]
    nL = _hermite_level(L + 1)
    p, P = job.pairs.zeta[k], job.pairs.P[k]
    for b in 1:nd, h in 1:nL
        s.W[h, b] = zero(T)
    end
    for n in axes(job.points, 2)
        _point_R!(s, L, p, P - _job_point(job, n))
        for b in 1:nd
            q = job.q[n, b]
            for h in 1:nL
                s.W[h, b] += q * s.R[h]
            end
        end
    end
    return nL
end

function _fock_pair!(job::_PotentialJob{T}, s::_PotentialScratch{T}, i::Int, j::Int) where {T}
    sa, sb = job.bs.shells[i], job.bs.shells[j]
    na = ncart(sa.l)
    for ib in 1:ncart(sb.l), ia in (i == j ? ib : 1):na
        for b in 1:job.count[]
            job.f[_packed(sa.ao_offset + ia, sb.ao_offset + ib), b] = zero(T)
        end
    end
    for k in job.pairs.prim_range[pair_index(i, j)]
        _coefficients!(job, s, sa, sb, k)
        nL = _summed_R!(job, s, sa.l + sb.l, k)
        for ib in 1:ncart(sb.l), ia in (i == j ? ib : 1):na
            ab = (ib - 1) * na + ia
            for b in 1:job.count[]
                x = zero(T)
                for h in 1:nL
                    x += s.c[h, ab] * s.W[h, b]
                end
                job.f[_packed(sa.ao_offset + ia, sb.ao_offset + ib), b] += x
            end
        end
    end
    return nothing
end

# The expansion of the ket derivative `∂/∂B` of the primitive pair `k`, contracted with the density, in
# Hermite functions up to order `la + lb + 1`: column `ax` of `s.dD` for axis `ax`. The derivative is
# the shift relation `∂/∂B φ(l) = 2β φ(l + 1) − l φ(l − 1)` on the Hermite tables; `b2 = 2β`.
function _ket_density!(job::_PotentialJob{T}, s::_PotentialScratch{T}, sa, sb, k::Int, b2::T, same::Bool) where {T}
    la, lb = sa.l, sb.l
    pairs = job.pairs
    pref = pairs.Kab[k] * 2 * T(π) / pairs.zeta[k]
    nL1 = _hermite_level(la + lb + 2)
    for ax in 1:3, h in 1:nL1
        s.dD[h, ax] = zero(T)
    end
    for ib in 1:ncart(lb), ia in (same ? ib : 1):ncart(la)
        a, b = cartesian_component(la, ia), cartesian_component(lb, ib)
        μ, ν = sa.ao_offset + ia, sb.ao_offset + ib
        x = pref * pairs.comp_scale[μ] * pairs.comp_scale[ν] * job.p[_packed(μ, ν), 1]
        for h in 1:nL1
            ex, dx = _ket_axis(pairs, k, la, lb, 1, a[1], b[1], job.tuv[h][1], b2)
            ey, dy = _ket_axis(pairs, k, la, lb, 2, a[2], b[2], job.tuv[h][2], b2)
            ez, dz = _ket_axis(pairs, k, la, lb, 3, a[3], b[3], job.tuv[h][3], b2)
            s.dD[h, 1] += x * dx * ey * ez
            s.dD[h, 2] += x * ex * dy * ez
            s.dD[h, 3] += x * ex * ey * dz
        end
    end
    return nL1
end

# The Hermite coefficient `E_t^{ij}` of one axis and that of the ket derivative.
@inline function _ket_axis(pairs::ShellPairData{T}, k::Int, la::Int, lb::Int, ax::Int, i::Int, j::Int, t::Int, b2::T) where {T}
    t > i + j + 1 && return zero(T), zero(T)
    e = t > i + j ? zero(T) : _pair_E(pairs, k, la, lb, ax, i, j, t)
    below = j > 0 ? _pair_E(pairs, k, la, lb, ax, i, j - 1, t) : zero(T)
    return e, _shift(_pair_E(pairs, k, la, lb, ax, i, j + 1, t), below, j, b2)
end

# The derivatives of `q·v` along the two centers of a shell pair. Moving both centers together moves
# `P`; the bra's share is that derivative less the ket's.
function _gradient_pair!(job::_PotentialJob{T}, s::_PotentialScratch{T}, i::Int, j::Int) where {T}
    sa, sb = job.bs.shells[i], job.bs.shells[j]
    pij = pair_index(i, j)
    both = zero(SVector{3, T})
    ket = zero(SVector{3, T})
    nb = length(sb.exponents)
    # Within a shell pair the primitives of shell `j` run in the inner loop.
    for (m, k) in enumerate(job.pairs.prim_range[pij])
        β = sb.exponents[mod(m - 1, nb) + 1]
        _summed_R!(job, s, sa.l + sb.l + 1, k)
        both += _shifted_sums(job, s, s.W, _hermite_density!(job, s, sa, sb, k, i == j))
        nL1 = _ket_density!(job, s, sa, sb, k, 2β, i == j)
        x = y = z = zero(T)
        for h in 1:nL1
            x += s.dD[h, 1] * s.W[h]
            y += s.dD[h, 2] * s.W[h]
            z += s.dD[h, 3] * s.W[h]
        end
        ket += SVector{3, T}(x, y, z)
    end
    for ax in 1:3
        job.pairgrad[ax, pij] = both[ax] - ket[ax]
        job.pairgrad[3 + ax, pij] = ket[ax]
    end
    return nothing
end
