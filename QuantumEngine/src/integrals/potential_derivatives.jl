# The derivatives of the electrostatic potential of a density at points that move with the atoms.
#
# A primitive pair at `A` and `B` contributes `Σ_t D_t(R) R_t(p, P − s)` to the potential at `s`, with
# `R = A − B`, `P = (αA + βB)/p` and `D` its density in Hermite functions (see potential.jl). `P` enters
# through the Hermite Coulomb tables alone, whose derivative along `P` is the next table entry, and `R`
# through `D` alone, whose derivatives are PureTaylor series, one variable per axis. So
# `∂_A = (α/p) ∂_P + ∂_R`, `∂_B = (β/p) ∂_P − ∂_R` and `∂_s = −∂_P`. The points of one atom enter a
# derivative through the sum of their tables, so no loop over points runs per pair of atoms.

const _Axis2{T} = Taylor{1, 2, 1, T, 3}

# Rows of the second index of `D` in `_DerivativeScratch`: the density, its three derivatives along `R`
# and the six second ones, `(k, l)`, `k ≤ l`.
const _SECOND = ((1, 1), (2, 2), (3, 3), (1, 2), (1, 3), (2, 3))

# The scratch of one worker: the tables of `_point_R!`; the Taylor Hermite table of one axis; `axis[i, j, t, ax, o]`,
# the coefficients `E_t^{ij}` of each axis with their derivatives of order `o − 1`; the density of a
# primitive pair in Hermite form with its derivatives; `W[t, a]`, the tables summed over the points of atom `a`
# with their charges, and in the last column over all; and, of one shell pair and each atom, the
# second derivatives along the two centers.
struct _DerivativeScratch{T}
    r::_PotentialScratch{T}
    E::Array{_Axis2{T}, 3}
    axis::Array{T, 5}
    D::Matrix{T}
    W::Matrix{T}
    h::Vector{Matrix{T}}
end

struct _DerivativeJob{T}
    bs::BasisSet{T}
    pairs::ShellPairData{T}
    tuv::Vector{NTuple{3, Int}}
    raised::Vector{NTuple{3, Int}}
    points::Matrix{T}               # 3 × npoints
    atom::Vector{Int}               # the atom each point moves with
    p::Vector{T}                    # the packed density of `_pack_density!`
    q::Vector{T}
    dv::Matrix{T}                   # 3natom × npoints
    H::Vector{Matrix{T}}            # one accumulator per fixed chunk
    scratch::Vector{_DerivativeScratch{T}}
end

const _POTENTIAL_FIRST = 1
const _POTENTIAL_SECOND = 2

"""
    PotentialDerivativeWorkspace{T}
    PotentialDerivativeWorkspace(bs::BasisSet{T}, points::AbstractMatrix, atom::AbstractVector{<:Integer}, natom; nworkers = 1)

The workspace of [`potential_derivative!`](@ref), [`potential_fock_derivative!`](@ref) and
[`potential_hessian!`](@ref) on the basis set `bs` and the points `points` (`3 × npoints`, bohr), point `i`
moving with the atom `atom[i]` of the `natom` atoms.

With `nworkers > 1` the first and the last of them run on `nworkers − 1` worker tasks and the calling one;
the tasks keep their threads until `close(ws)`. The results are `==` for every `nworkers` from 1 to 12.

Throws a `DimensionMismatch` for another number of points than atoms of points, and an `ArgumentError` for an
atom outside `1:natom`, a shell with `l > 5`, and an `nworkers` outside `1:12` or above the threads that are free.
"""
struct PotentialDerivativeWorkspace{T <: AbstractFloat}
    job::_DerivativeJob{T}
    nworkers::Int
    workers::Union{Nothing, ChunkWorkers{_DerivativeJob{T}}}
end

function PotentialDerivativeWorkspace(
        bs::BasisSet{T}, points::AbstractMatrix, atom::AbstractVector{<:Integer}, natom::Integer; nworkers::Int = 1
    ) where {T <: AbstractFloat}
    lmax = _check_lmax(bs)
    n = length(atom)
    size(points) == (3, n) ||
        throw(DimensionMismatch(@msg("integrals: the points are $(size(points, 1))×$(size(points, 2)), with an atom for $(n) points")))
    top = _top_atom(bs)
    top <= natom || throw(ArgumentError(@msg("integrals: a shell is on atom $(top), there are $(natom) atoms")))
    for a in atom
        1 <= a <= natom || throw(ArgumentError(@msg("integrals: a point is on atom $(a), there are $(natom) atoms")))
    end
    1 <= nworkers <= _HESS_CHUNKS ||
        throw(ArgumentError(@msg("integrals: nworkers must be in 1:$(_HESS_CHUNKS), got $(nworkers)")))
    na = Int(natom)
    # The second derivatives read R two orders above the largest L = 2 lmax.
    L = 2lmax + 2
    tuv = [(t, u, m - t - u) for m in 0:L for t in m:-1:0 for u in (m - t):-1:0]
    raised = [(hermite_index(t + 1, u, v), hermite_index(t, u + 1, v), hermite_index(t, u, v + 1)) for (t, u, v) in tuv]
    nD = _hermite_level(2lmax + 1)
    scratch = [
        _DerivativeScratch{T}(
            _PotentialScratch{T}(zeros(T, hermite_R_length(L)), zeros(T, L + 1), zeros(T, 0, 0), zeros(T, 0, 0), zeros(T, 0, 0), zeros(T, 0, 0), zeros(T, 0, 0)),
            zeros(_Axis2{T}, lmax + 1, lmax + 1, 2lmax + 1), zeros(T, lmax + 1, lmax + 1, 2lmax + 1, 3, 3), zeros(T, nD, 10),
            zeros(T, length(tuv), na + 1), [zeros(T, 6, 6) for _ in 1:na],
        ) for _ in 1:nworkers
    ]
    s, on = zeros(T, 3, n), zeros(Int, n)
    _copy_values!(s, points)
    _copy_values!(on, atom)
    job = _DerivativeJob{T}(
        bs, ShellPairData(bs), tuv, raised, s, on, zeros(T, bs.nao * (bs.nao + 1) ÷ 2), zeros(T, n), zeros(T, 3na, n),
        [zeros(T, 3na, 3na) for _ in 1:_HESS_CHUNKS], scratch,
    )
    workers = nworkers == 1 ? nothing : ChunkWorkers{_DerivativeJob{T}}(nworkers)
    return PotentialDerivativeWorkspace{T}(job, nworkers, workers)
end

"""
    close(ws::PotentialDerivativeWorkspace) -> nothing

Stop the worker tasks of a threaded [`PotentialDerivativeWorkspace`](@ref) and free their threads.
[`potential_fock_derivative!`](@ref), which runs on the calling thread, still works.
"""
function Base.close(ws::PotentialDerivativeWorkspace)
    w = ws.workers
    isnothing(w) || close(w)
    return nothing
end

function _run_derivative!(ws::PotentialDerivativeWorkspace, phase::Int)
    w = ws.workers
    if isnothing(w)
        chunk!(ws.job, phase, 1)
    else
        run_chunks!(w, ws.job, phase, ws.nworkers)
    end
    return nothing
end

function _check_derivative_basis(ws::PotentialDerivativeWorkspace, bs::BasisSet)
    bs === ws.job.bs || throw(ArgumentError("integrals: the PotentialDerivativeWorkspace was built for another basis set"))
    return nothing
end

"""
    potential_derivative!(dv::AbstractMatrix, bs::BasisSet, P::AbstractMatrix, ws::PotentialDerivativeWorkspace) -> dv

Write `dv[3(a − 1) + k, i] = ∂v_i/∂R_{a,k}` for the potential `v` of [`potential!`](@ref) at the points of `ws`:
the basis functions and the points move with their atoms, at a fixed density matrix. `dv` is
`3natom × npoints`. Throws a `DimensionMismatch` for an array of another size and an `ArgumentError` for another
basis set than that of `ws`.
"""
function potential_derivative!(dv::AbstractMatrix, bs::BasisSet{T}, P::AbstractMatrix, ws::PotentialDerivativeWorkspace{T}) where {T <: AbstractFloat}
    job = ws.job
    _check_derivative_basis(ws, bs)
    size(dv) == size(job.dv) ||
        throw(DimensionMismatch(@msg("integrals: dv is $(size(dv, 1))×$(size(dv, 2)), the workspace takes $(size(job.dv, 1))×$(size(job.dv, 2))")))
    _pack_density!(job.p, P, bs.nao)
    _run_derivative!(ws, _POTENTIAL_FIRST)
    _copy_values!(dv, job.dv)
    return dv
end

"""
    potential_hessian!(H::AbstractMatrix, bs::BasisSet, P::AbstractMatrix, q::AbstractVector, ws::PotentialDerivativeWorkspace) -> H

Add `Σ_i q_i ∂²v_i/∂x∂y` to the `3natom × 3natom` matrix `H`, at fixed charges `q` and a fixed density matrix; `v`, the
motion of the points and the numbering of the coordinates `x`, `y` are those of [`potential_derivative!`](@ref), and so
are the errors.
"""
function potential_hessian!(H::AbstractMatrix, bs::BasisSet{T}, P::AbstractMatrix, q::AbstractVector, ws::PotentialDerivativeWorkspace{T}) where {T <: AbstractFloat}
    job = ws.job
    _check_derivative_basis(ws, bs)
    size(H) == size(job.H[1]) ||
        throw(DimensionMismatch(@msg("integrals: H is $(size(H, 1))×$(size(H, 2)), the workspace takes $(size(job.H[1], 1))×$(size(job.H[1], 2))")))
    _check_point_vector(q, "q", length(job.q))
    _pack_density!(job.p, P, bs.nao)
    _copy_values!(job.q, q)
    _run_derivative!(ws, _POTENTIAL_SECOND)
    for A in job.H
        for (i, h) in zip(eachindex(H), A)
            H[i] += h
        end
    end
    return H
end

function chunk!(job::_DerivativeJob{T}, phase::Int, c::Int) where {T}
    w = length(job.scratch)
    s = job.scratch[c]
    if phase == _POTENTIAL_FIRST
        mine = c:w:size(job.points, 2)
        fill!(view(job.dv, :, mine), zero(T))
        for (i, j) in shell_pairs(job.bs)
            _first_pair!(job, s, i, j, mine)
        end
    else
        # The shell pairs go to a fixed number of chunks, each with an accumulator of its own.
        for v in c:w:_HESS_CHUNKS
            fill!(job.H[v], zero(T))
            for (i, j) in shell_pairs(job.bs)
                mod(pair_index(i, j) - 1, _HESS_CHUNKS) + 1 == v && _second_pair!(job, job.H[v], s, i, j)
            end
        end
    end
    return nothing
end

# The exponents of the primitive pair at position `m` of the shell pair `(sa, sb)`.
function _pair_exponents(sa, sb, m::Int)
    x, y = divrem(m - 1, length(sb.exponents))
    return sa.exponents[x + 1], sb.exponents[y + 1]
end

# `E_t^{ij}` of the three axes with its first two derivatives along `R`. The exponential of the Gaussian
# product at the current `R` is in the pair's `Kab`, so the series start from its ratio to that value.
function _axis_tables!(s::_DerivativeScratch{T}, sa, sb, α::T, β::T) where {T}
    S = _Axis2{T}
    la, lb = sa.l, sb.l
    μ = α * β / (α + β)
    for ax in 1:3
        x = sa.center[ax] - sb.center[ax]
        X = variable(Val(1), Val(2), Val(1), x)
        hermite_E!(s.E, la, lb, S(α), S(β), X, exp(μ * (x * x - X * X)))
        for t in 1:(la + lb + 1), j in 1:(lb + 1), i in 1:(la + 1)
            e = s.E[i, j, t]
            s.axis[i, j, t, ax, 1] = value(e)
            s.axis[i, j, t, ax, 2] = coefficient(e, (1,))
            s.axis[i, j, t, ax, 3] = 2 * coefficient(e, (2,))
        end
    end
    return nothing
end

# The factors of the component pair `(a, b)` in the Hermite function `tuv`, for each axis with its derivatives.
@inline function _axis_factors(s::_DerivativeScratch{T}, a::NTuple{3, Int}, b::NTuple{3, Int}, tuv::NTuple{3, Int}) where {T}
    return ntuple(Val(3)) do ax
        i, j, t = a[ax] + 1, b[ax] + 1, tuv[ax] + 1
        SVector{3, T}(s.axis[i, j, t, ax, 1], s.axis[i, j, t, ax, 2], s.axis[i, j, t, ax, 3])
    end
end

# The density of the primitive pair `k` in Hermite functions (column 1 of `s.D`) with its first (2 to 4) and, for
# `second`, second derivatives (5 to 10) along `R`. Returns the number of functions.
function _density_derivatives!(job::_DerivativeJob{T}, s::_DerivativeScratch{T}, sa, sb, k::Int, same::Bool, second::Bool) where {T}
    pairs = job.pairs
    pref = pairs.Kab[k] * 2 * T(π) / pairs.zeta[k]
    nL = _hermite_level(sa.l + sb.l + 1)
    for o in 1:(second ? 10 : 4), h in 1:nL
        s.D[h, o] = zero(T)
    end
    for ib in 1:ncart(sb.l), ia in (same ? ib : 1):ncart(sa.l)
        μ, ν = sa.ao_offset + ia, sb.ao_offset + ib
        a, b = cartesian_component(sa.l, ia), cartesian_component(sb.l, ib)
        x = pref * pairs.comp_scale[μ] * pairs.comp_scale[ν] * job.p[_packed(μ, ν)]
        for h in 1:nL
            t = job.tuv[h]
            t[1] <= a[1] + b[1] && t[2] <= a[2] + b[2] && t[3] <= a[3] + b[3] || continue
            e, f, g = _axis_factors(s, a, b, t)
            s.D[h, 1] += x * e[1] * f[1] * g[1]
            s.D[h, 2] += x * e[2] * f[1] * g[1]
            s.D[h, 3] += x * e[1] * f[2] * g[1]
            s.D[h, 4] += x * e[1] * f[1] * g[2]
            second || continue
            s.D[h, 5] += x * e[3] * f[1] * g[1]
            s.D[h, 6] += x * e[1] * f[3] * g[1]
            s.D[h, 7] += x * e[1] * f[1] * g[3]
            s.D[h, 8] += x * e[2] * f[2] * g[1]
            s.D[h, 9] += x * e[2] * f[1] * g[2]
            s.D[h, 10] += x * e[1] * f[2] * g[2]
        end
    end
    return nL
end

function _first_pair!(job::_DerivativeJob{T}, s::_DerivativeScratch{T}, i::Int, j::Int, mine) where {T}
    sa, sb = job.bs.shells[i], job.bs.shells[j]
    R = s.r.R
    for (m, k) in enumerate(job.pairs.prim_range[pair_index(i, j)])
        α, β = _pair_exponents(sa, sb, m)
        p, P = job.pairs.zeta[k], job.pairs.P[k]
        _axis_tables!(s, sa, sb, α, β)
        nL = _density_derivatives!(job, s, sa, sb, k, i == j, false)
        for n in mine
            _point_R!(s.r, sa.l + sb.l + 1, p, P - _job_point(job, n))
            c = job.atom[n]
            for ax in 1:3
                dP = dR = zero(T)
                for h in 1:nL
                    dP += s.D[h, 1] * R[job.raised[h][ax]]
                    dR += s.D[h, 1 + ax] * R[h]
                end
                job.dv[3(sa.atom - 1) + ax, n] += (α / p) * dP + dR
                job.dv[3(sb.atom - 1) + ax, n] += (β / p) * dP - dR
                job.dv[3(c - 1) + ax, n] -= dP
            end
        end
    end
    return nothing
end

# `W[t, a] = Σ_i q_i R_t(p, P − s_i)` over the points of atom `a`, `t` of order at most `L`, and the sum over the
# atoms in the last column.
function _summed_tables!(job::_DerivativeJob{T}, s::_DerivativeScratch{T}, L::Int, k::Int) where {T}
    nL = _hermite_level(L + 1)
    W, R = s.W, s.r.R
    all = size(W, 2)
    for a in 1:all, h in 1:nL
        W[h, a] = zero(T)
    end
    p, P = job.pairs.zeta[k], job.pairs.P[k]
    for n in eachindex(job.q, job.atom)
        _point_R!(s.r, L, p, P - _job_point(job, n))
        a, q = job.atom[n], job.q[n]
        for h in 1:nL
            W[h, a] += q * R[h]
        end
    end
    for a in 1:(all - 1), h in 1:nL
        W[h, all] += W[h, a]
    end
    return nothing
end

# Adds the second derivatives of `Σ_i q_i v_i` of one shell pair to `H`. The energy of the pair and the points of one
# atom does not change when all three move together, which gives the blocks of the points.
function _second_pair!(job::_DerivativeJob{T}, H::Matrix{T}, s::_DerivativeScratch{T}, i::Int, j::Int) where {T}
    sa, sb = job.bs.shells[i], job.bs.shells[j]
    for h in s.h
        fill!(h, zero(T))
    end
    D, W = s.D, s.W
    for (m, k) in enumerate(job.pairs.prim_range[pair_index(i, j)])
        α, β = _pair_exponents(sa, sb, m)
        a, b = α / job.pairs.zeta[k], β / job.pairs.zeta[k]
        _axis_tables!(s, sa, sb, α, β)
        nL = _density_derivatives!(job, s, sa, sb, k, i == j, true)
        _summed_tables!(job, s, sa.l + sb.l + 2, k)
        for (c, e) in enumerate(s.h)
            for l in 1:3, x in 1:3
                PP = PR = RP = zero(T)
                for h in 1:nL
                    r = job.raised[h]
                    PP += D[h, 1] * W[job.raised[r[x]][l], c]
                    PR += D[h, 1 + l] * W[r[x], c]
                    RP += D[h, 1 + x] * W[r[l], c]
                end
                e[x, l] += a * a * PP + a * (PR + RP)
                e[x, 3 + l] += a * b * PP - a * PR + b * RP
                e[3 + x, l] += a * b * PP + b * PR - a * RP
                e[3 + x, 3 + l] += b * b * PP - b * (PR + RP)
            end
            for (o, (x, l)) in enumerate(_SECOND)
                RR = zero(T)
                for h in 1:nL
                    RR += D[h, 4 + o] * W[h, c]
                end
                for (u, v) in ((x, l), (l, x))
                    e[u, v] += RR
                    e[u, 3 + v] -= RR
                    e[3 + u, v] -= RR
                    e[3 + u, 3 + v] += RR
                    x == l && break
                end
            end
        end
    end
    for (c, e) in enumerate(s.h)
        _add_translated!(H, e, (sa.atom, sb.atom, c, 0), 3)
    end
    return nothing
end

"""
    potential_fock_derivative!(F::AbstractArray{<:Any,3}, bs::BasisSet, q::AbstractVector, ws::PotentialDerivativeWorkspace;
                               coords::UnitRange{Int} = 1:3natom) -> F

Add `Σ_i q_i ∂⟨μ|1/|r − s_i||ν⟩/∂X_x` at fixed charges `q` to `F[μ, ν, j]` for the coordinate `x = coords[j]`: the
derivative of what [`potential_fock!`](@ref) adds, the basis functions and the points moving with their atoms.
What is added is symmetric. It runs on the calling thread. Throws a `DimensionMismatch` for an `F` that is not
`nao × nao × length(coords)` or another number of charges than points, and an `ArgumentError` for another basis set and
for `coords` outside `1:3natom`.
"""
function potential_fock_derivative!(
        F::AbstractArray{<:Any, 3}, bs::BasisSet{T}, q::AbstractVector, ws::PotentialDerivativeWorkspace{T};
        coords::UnitRange{Int} = 1:size(ws.job.dv, 1),
    ) where {T <: AbstractFloat}
    job = ws.job
    _check_derivative_basis(ws, bs)
    _check_point_vector(q, "q", length(job.q))
    isempty(coords) || (first(coords) >= 1 && last(coords) <= size(job.dv, 1)) ||
        throw(ArgumentError(@msg("integrals: coords $(first(coords)):$(last(coords)) is outside 1:$(size(job.dv, 1))")))
    _check_stack(F, "F", (), bs.nao, length(coords))
    _copy_values!(job.q, q)
    for (i, j) in shell_pairs(bs)
        _fock_first_pair!(F, job, job.scratch[1], i, j, coords)
    end
    return F
end

# Adds `x` to the entry `(μ, ν)` of the slice of the coordinate `3(a − 1) + ax` and to its mirror.
@inline function _add_coordinate!(F::AbstractArray{<:Any, 3}, coords::UnitRange{Int}, a::Int, ax::Int, μ::Int, ν::Int, x)
    c = 3(a - 1) + ax
    c in coords || return nothing
    o1, o2, o3 = firstindex(F, 1) - 1, firstindex(F, 2) - 1, firstindex(F, 3) - first(coords)
    F[o1 + μ, o2 + ν, o3 + c] += x
    μ == ν || (F[o1 + ν, o2 + μ, o3 + c] += x)
    return nothing
end

function _fock_first_pair!(F::AbstractArray{<:Any, 3}, job::_DerivativeJob{T}, s::_DerivativeScratch{T}, i::Int, j::Int, coords::UnitRange{Int}) where {T}
    sa, sb = job.bs.shells[i], job.bs.shells[j]
    pairs, W = job.pairs, s.W
    all = size(W, 2)
    nL = _hermite_level(sa.l + sb.l + 1)
    for (m, k) in enumerate(pairs.prim_range[pair_index(i, j)])
        α, β = _pair_exponents(sa, sb, m)
        p = pairs.zeta[k]
        _axis_tables!(s, sa, sb, α, β)
        _summed_tables!(job, s, sa.l + sb.l + 1, k)
        pref = pairs.Kab[k] * 2 * T(π) / p
        for ib in 1:ncart(sb.l), ia in (i == j ? ib : 1):ncart(sa.l)
            μ, ν = sa.ao_offset + ia, sb.ao_offset + ib
            a, b = cartesian_component(sa.l, ia), cartesian_component(sb.l, ib)
            x = pref * pairs.comp_scale[μ] * pairs.comp_scale[ν]
            for h in 1:nL
                t = job.tuv[h]
                t[1] <= a[1] + b[1] && t[2] <= a[2] + b[2] && t[3] <= a[3] + b[3] || continue
                e, f, g = _axis_factors(s, a, b, t)
                c = x * e[1] * f[1] * g[1]
                dc = SVector{3, T}(x * e[2] * f[1] * g[1], x * e[1] * f[2] * g[1], x * e[1] * f[1] * g[2])
                for ax in 1:3
                    up = job.raised[h][ax]
                    dP, dR = c * W[up, all], dc[ax] * W[h, all]
                    _add_coordinate!(F, coords, sa.atom, ax, μ, ν, (α / p) * dP + dR)
                    _add_coordinate!(F, coords, sb.atom, ax, μ, ν, (β / p) * dP - dR)
                    for atom in 1:(all - 1)
                        _add_coordinate!(F, coords, atom, ax, μ, ν, -c * W[up, atom])
                    end
                end
            end
        end
    end
    return nothing
end
