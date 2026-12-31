# Second-order exchange-correlation terms of a density matrix that depends on a homogeneous electric
# field: the second derivative of the potential matrix along two first-order densities, and the
# second derivative in the field of the nuclear gradient of the energy.

# The fixed chunks of the batches: chunk `v` takes the batches `v, v + 24, v + 48, …` into an
# accumulator of its own, and the chunks are added in the order 1:24, so a result does not depend on the number
# of workers.
const _FIELD_CHUNKS = 24

# A function of the three field components to second order, and the coefficient of the pair `q` of `_FIELD_PAIRS`, among
# xx, xy, xz, yy, yz, zz, in it: `4 + q`, after the value and x, y, z.
const _FieldSeries{T} = Taylor{3, 2, 7, T, 10}

# The derivative of a coefficient of a `_FieldSeries` over the coefficient: 2 for xx, yy and zz.
_field_factor(α::Int) = α == 5 || α == 8 || α == 10 ? 2 : 1

# The buffers of one worker: an `_XCWorker` whose PureXC outputs are of order 3 and whose batch has AO
# second derivatives (its `V`, `Vβ` and `energy` are empty); the derivatives of the energy density at one point with
# respect to its inputs `(ρ, σ, τ)`, or `(ρα, ρβ, σαα, σαβ, σββ, τα, τβ)`, as symmetric arrays `v1`, `v2`, `v3`; for each spin the
# densities `y[c, α, p, s]`, `c` = 1 to 5 for `(ρ, ∇ρ, τ)`, and the coefficients
# `coef[c, α, p, s]` of `xc_gradient!` times the grid weight, with `α` = 1 for the value, 2 to 4 for the first and 5 to 10 for
# the second derivatives in the field; the second derivatives `ε[p, q]` of the energy density; the
# products `X = Pφ` and `X^j = P ∂_jφ` of the density matrix `α` of spin `s` at `α + 10(s − 1)`; the weight derivatives `Wd`
# (`point × 3natom`) with the Becke workspace; and the accumulators of the chunk: `V` (`q + 6(s − 1)`)
# and the basis and weight terms `Gb`, `Gw` of the gradient (`natom × 3 × 6`).
struct _XCFieldWorker{T <: AbstractFloat, W <: _XCWorker{T}}
    base::W
    v1::Vector{T}
    v2::Matrix{T}
    v3::Array{T, 3}
    y::Array{T, 4}
    coef::Array{T, 4}
    ε::Matrix{T}
    X::Vector{Matrix{T}}
    Xj::Vector{Array{T, 3}}
    Wd::Matrix{T}
    bw::BeckeWorkspace{T}
    V::Vector{Matrix{T}}
    Gb::Array{T, 3}
    Gw::Array{T, 3}
end

# What a chunk reads: the functional, the grid, the basis, the molecule, private copies of the density
# matrices (`D[α + 10(s − 1)]`, the order of `y`), the number of spin densities `spin[1]` (1: the total), the atom of each AO, what a chunk computes
# (`mode[1]`: 1 the potential, 2 the gradient) and the workers. The phase of a loop is the first chunk
# of the round: worker `c` runs the chunk `phase + c - 1`.
struct _XCFieldJob{T <: AbstractFloat, F, B <: BasisSet, M <: Molecule, W <: _XCFieldWorker{T}}
    f::F
    grid::MolecularGrid{T}
    bs::B
    mol::M
    D::Vector{Matrix{T}}
    spin::Vector{Int}
    ao_atom::Vector{Int}
    mode::Vector{Int}
    workers::Vector{W}
end

"""
    XCFieldWorkspace{T}(spec::XCSpec, grid::MolecularGrid{T}, bs, mol; nworkers = 1, nspin = 1)

The workspace of [`xc_second_potential!`](@ref) and [`xc_gradient_field!`](@ref) for the functional of
`spec` (family `:lda`, `:gga` or `:mgga`) on `grid`, the grid the SCF integrated on, for the basis `bs`
of the molecule `mol`. With `nspin = 1` it takes closed-shell densities only, with `nspin = 2` both forms, and
the buffers that exist per spin are twice as large. Each worker holds an [`AOBatch`](@ref) with second derivatives, the
order-3 PureXC outputs of a batch, the products `Pφ` and `P ∂φ` of ten density matrices per spin
(`40 · nao · max_batch · nspin` numbers, the largest buffer) and six accumulators of `nao × nao` per spin;
[`xc_field_bytes`](@ref) counts them.

The batches are divided into $(_FIELD_CHUNKS) fixed chunks that are added in chunk order, so the results are `==` for
every number of workers; a number of workers that divides $(_FIELD_CHUNKS) leaves none idle, and more than $(_FIELD_CHUNKS) gain
nothing. `mol` must be the molecule of `bs` and `grid`, as for [`XCSecondWorkspace`](@ref). With
`nworkers > 1` it starts a pool of `nworkers - 1` worker tasks that `close` stops, and each worker
needs a thread of its own.

After [`xc_gradient_field!`](@ref) its two terms are in `ws.gradient[:, :, :, t]` (`natom × 3 × 6`): `t = 1` the basis
functions at fixed weights, `t = 2` the Becke weights.
"""
struct XCFieldWorkspace{T <: AbstractFloat, J <: _XCFieldJob{T}}
    spec::XCSpec
    job::J
    pool::Union{Nothing, ChunkWorkers{J}}
    nworkers::Int
    nspin::Int
    gradient::Array{T, 4}
end

function XCFieldWorkspace{T}(
        spec::XCSpec, grid::MolecularGrid, bs::BasisSet, mol::Molecule; nworkers::Integer = 1, nspin::Integer = 1
    ) where {T <: AbstractFloat}
    if !(spec.family in (:lda, :gga, :mgga))
        throw(ArgumentError(@msg("dft: the field derivatives of the exchange-correlation terms support the families lda, gga and mgga, not $(spec.family) (method $(spec.name))")))
    end
    nworkers >= 1 || throw(ArgumentError(@msg("dft: nworkers must be at least 1, got $nworkers")))
    1 <= nspin <= 2 || throw(ArgumentError(@msg("dft: nspin must be 1 or 2, got $nspin")))
    grid isa MolecularGrid{T} ||
        throw(ArgumentError(@msg("dft: the grid is a MolecularGrid{$(string(eltype(grid.weights)))} but the workspace is for $(string(T))")))
    _check_molecule(grid, bs, mol)
    nw, ns, nao, nat = Int(nworkers), Int(nspin), bs.nao, length(mol.atoms)
    f = spec.functional
    workers = [_xc_field_worker(T, f, nao, grid.max_batch, ns, nat) for _ in 1:nw]
    ao_atom = zeros(Int, nao)
    for sh in bs.shells, i in 1:ncart(sh.l)
        ao_atom[sh.ao_offset + i] = sh.atom
    end
    job = _XCFieldJob{T, typeof(f), typeof(bs), typeof(mol), eltype(workers)}(
        f, grid, bs, mol, [zeros(T, nao, nao) for _ in 1:(10ns)], [1], ao_atom, [1], workers,
    )
    pool = nw > 1 ? ChunkWorkers{typeof(job)}(nw) : nothing
    return XCFieldWorkspace{T, typeof(job)}(spec, job, pool, nw, ns, zeros(T, nat, 3, 6, 2))
end

XCFieldWorkspace(spec::XCSpec, grid::MolecularGrid{T}, bs::BasisSet, mol::Molecule; nworkers::Integer = 1, nspin::Integer = 1) where {T} =
    XCFieldWorkspace{T}(spec, grid, bs, mol; nworkers, nspin)

"""
    xc_field_bytes(T, nao, natom, max_batch; nworkers = 1, nspin = 1) -> Int128

The bytes of an [`XCFieldWorkspace`](@ref) of element type `T` for `nao` basis functions, `natom` atoms
and batches of at most `max_batch` points, to compare with a memory limit before one is made. The
outputs are counted as those of a meta-GGA, the largest.
"""
function xc_field_bytes(::Type{T}, nao::Integer, natom::Integer, max_batch::Integer; nworkers::Integer = 1, nspin::Integer = 1) where {T}
    n, N, b, s = Int128(nao), Int128(natom), Int128(max_batch), Int(nspin)
    worker = (6s + 2) * n^2 + (40s + 15) * n * b + 3 * N * b + (100s + 170) * b + 15 * N^2
    return sizeof(T) * (nworkers * worker + 10s * n^2)
end

_field_outputs(f, b::AOBatch, ::Val{:lda}) = xc_outputs(f, Val(3), b.ρ)
_field_outputs(f, b::AOBatch, ::Val{:gga}) = xc_outputs(f, Val(3), b.ρ, b.σ)
_field_outputs(f, b::AOBatch, ::Val{:mgga}) = xc_outputs(f, Val(3), b.ρ, b.σ, b.τ)
_field_outputs_spin(f, b::AOBatch, ::Val{:lda}) = xc_outputs(f, Val(3), b.ρs)
_field_outputs_spin(f, b::AOBatch, ::Val{:gga}) = xc_outputs(f, Val(3), b.ρs, b.σs)
_field_outputs_spin(f, b::AOBatch, ::Val{:mgga}) = xc_outputs(f, Val(3), b.ρs, b.σs, b.τs)
_field_outputs(f, ::AOBatch, ::Val{F}) where {F} = throw(_xc_family_error(F))
_field_outputs_spin(f, ::AOBatch, ::Val{F}) where {F} = throw(_xc_family_error(F))

function _xc_field_worker(::Type{T}, f, nao::Int, mb::Int, ns::Int, nat::Int) where {T}
    batch = AOBatch{T}(nao, mb; derivatives = 2)
    fam = Val(_xc_family(f))
    out = _field_outputs(f, batch, fam)
    outu = _field_outputs_spin(f, batch, fam)
    mg = _xc_family(f) === :mgga
    base = _XCWorker{T, typeof(out), typeof(outu)}(
        batch, out, outu, zeros(T, nao, mb), zeros(T, 0, 0), zeros(T, nao, nao),
        zeros(T, mg ? 2 : 0, mg ? mb : 0), zeros(T, mg ? nao : 0, mg ? mb : 0),
        zeros(T, 0, 0), zeros(T, 0, 0), zeros(T, 1),
    )
    return _XCFieldWorker{T, typeof(base)}(
        base, zeros(T, 7), zeros(T, 7, 7), zeros(T, 7, 7, 7), zeros(T, 5, 10, mb, ns), zeros(T, 5, 10, mb, ns), zeros(T, mb, 6),
        [zeros(T, nao, mb) for _ in 1:(10ns)], [zeros(T, nao, mb, 3) for _ in 1:(10ns)],
        zeros(T, mb, 3nat), BeckeWorkspace{T}(nat), [zeros(T, nao, nao) for _ in 1:(6ns)], zeros(T, nat, 3, 6), zeros(T, nat, 3, 6),
    )
end

function Base.close(ws::XCFieldWorkspace)
    pool = ws.pool
    isnothing(pool) || close(pool)
    return nothing
end

# The chunk `start + c - 1` into the accumulators of the worker `c`.
function chunk!(job::_XCFieldJob{T}, start::Int, c::Int) where {T}
    v = start + c - 1
    v <= _FIELD_CHUNKS || return nothing
    w = job.workers[c]
    if job.mode[1] == 1
        for V in w.V
            fill!(V, zero(T))
        end
        # The potential takes no second-order densities.
        fill!(w.y, zero(T))
    else
        fill!(w.Gb, zero(T))
        fill!(w.Gw, zero(T))
        _becke_refresh!(w.bw, job.mol)
        _becke_inverse_distances!(w.bw)
    end
    for ib in v:_FIELD_CHUNKS:length(job.grid.batches)
        isempty(job.grid.batches[ib]) && continue
        job.spin[1] == 1 ? _field_batch!(w, job, ib, Val(1)) : _field_batch!(w, job, ib, Val(2))
    end
    return nothing
end

# PureXC's outputs, the density of the zeroth-order matrices and its derivatives up to order 3 at the points of a batch.
_field_out(base::_XCWorker, ::Val{1}) = base.out
_field_out(base::_XCWorker, ::Val{2}) = base.outu
function _field_density!(b::AOBatch, D::Vector, fam::Val, ::Val{1})
    density!(b, D[1])
    _tau!(b, D[1], fam)
    return nothing
end
function _field_density!(b::AOBatch, D::Vector, fam::Val, ::Val{2})
    density!(b, D[1], D[11])
    _tau!(b, D[1], D[11], fam)
    return nothing
end

_xc_order3!(outv, f, b::AOBatch, ::Val{:lda}, s::Val) = xc_evaluate!(outv, f, Val(3), batch_rho(b, s))
_xc_order3!(outv, f, b::AOBatch, ::Val{:gga}, s::Val) = xc_evaluate!(outv, f, Val(3), batch_rho(b, s), batch_sigma(b, s))
_xc_order3!(outv, f, b::AOBatch, ::Val{:mgga}, s::Val) =
    xc_evaluate!(outv, f, Val(3), batch_rho(b, s), batch_sigma(b, s), batch_tau(b, s))

_first_outputs(o, ::Val{:lda}) = (o.vrho,)
_first_outputs(o, ::Val{:gga}) = (o.vrho, o.vsigma)
_first_outputs(o, ::Val{:mgga}) = (o.vrho, o.vsigma, o.vtau)
_third_outputs(o, ::Val{:lda}) = (o.v3rho3,)
_third_outputs(o, ::Val{:gga}) = (o.v3rho3, o.v3rho2sigma, o.v3rhosigma2, o.v3sigma3)
_third_outputs(o, ::Val{:mgga}) = (
    o.v3rho3, o.v3rho2sigma, o.v3rho2tau, o.v3rhosigma2, o.v3rhosigmatau, o.v3rhotau2,
    o.v3sigma3, o.v3sigma2tau, o.v3sigmatau2, o.v3tau3,
)

# The positions among the inputs of the energy density of those of kind `t`: 1 ρ, 2 σ, 3 τ.
_input_range(t::Int, ::Val{1}) = t:t
_input_range(t::Int, ::Val{2}) = t == 1 ? (1:2) : (t == 2 ? (3:5) : (6:7))

# The derivatives of the energy density at the point `p` from PureXC's outputs of order 1, 2 and 3 into
# the symmetric arrays `w.v1`, `w.v2`, `w.v3`. PureXC orders the fields of one order as the
# nondecreasing lists of kinds, and the rows of a field as the nondecreasing lists of inputs of those kinds, both lexicographically.
function _load_derivatives!(w::_XCFieldWorker, o1::NTuple{K}, o2::Tuple, o3::Tuple, p::Int, s::Val) where {K}
    for t in 1:K, (r, i) in enumerate(_input_range(t, s))
        w.v1[i] = o1[t][r, p]
    end
    f = 0
    for t in 1:K, u in t:K
        f += 1
        r = 0
        for i in _input_range(t, s), j in _input_range(u, s)
            j < i && continue
            r += 1
            x = o2[f][r, p]
            w.v2[i, j] = x
            w.v2[j, i] = x
        end
    end
    f = 0
    for t in 1:K, u in t:K, v in u:K
        f += 1
        r = 0
        for i in _input_range(t, s), j in _input_range(u, s), k in _input_range(v, s)
            (j < i || k < j) && continue
            r += 1
            x = o3[f][r, p]
            w.v3[i, j, k] = x
            w.v3[i, k, j] = x
            w.v3[j, i, k] = x
            w.v3[j, k, i] = x
            w.v3[k, i, j] = x
            w.v3[k, j, i] = x
        end
    end
    return nothing
end

# The quantity `c` of spin `s` at the point `p` as a function of the field.
@inline function _field_series(y::Array{T, 4}, c::Int, p::Int, s::Int) where {T}
    return _FieldSeries{T}(ntuple(α -> y[c, α, p, s] / _field_factor(α), Val(10)))
end

_dot3(a::NTuple{5}, b::NTuple{5}) = a[2] * b[2] + a[3] * b[3] + a[4] * b[4]

# The inputs of the energy density as functions of the field, from `(ρ, ∇ρ, τ)` of each spin.
_field_inputs(y::NTuple{1}, ::Val{:lda}) = (y[1][1],)
_field_inputs(y::NTuple{2}, ::Val{:lda}) = (y[1][1], y[2][1])
_field_inputs(y::NTuple{1}, ::Val{:gga}) = (y[1][1], _dot3(y[1], y[1]))
_field_inputs(y::NTuple{2}, ::Val{:gga}) = (y[1][1], y[2][1], _dot3(y[1], y[1]), _dot3(y[1], y[2]), _dot3(y[2], y[2]))
_field_inputs(y::NTuple{1}, ::Val{:mgga}) = (_field_inputs(y, Val(:gga))..., y[1][5])
_field_inputs(y::NTuple{2}, ::Val{:mgga}) = (_field_inputs(y, Val(:gga))..., y[1][5], y[2][5])

# The coefficients of `φ`, `∇φ` and `∇φ·∇φ` of each spin, `(v_ρ, 2 v_σss ∇ρs + v_σαβ ∇ρs', v_τ)`, from
# the derivatives `v` of the energy density with respect to its inputs.
_field_coefficients(v::Tuple, y::NTuple{1}, ::Val{:lda}) = (z = zero(v[1]); ((v[1], z, z, z, z),))
_field_coefficients(v::Tuple, y::NTuple{2}, ::Val{:lda}) = (z = zero(v[1]); ((v[1], z, z, z, z), (v[2], z, z, z, z)))
function _field_coefficients(v::Tuple, y::NTuple{1}, fam::Union{Val{:gga}, Val{:mgga}})
    s, a = 2 * v[2], y[1]
    return ((v[1], s * a[2], s * a[3], s * a[4], _field_tau(v, 3, fam)),)
end
function _field_coefficients(v::Tuple, y::NTuple{2}, fam::Union{Val{:gga}, Val{:mgga}})
    a, b = y
    aa, ab, bb = 2 * v[3], v[4], 2 * v[5]
    return (
        (v[1], aa * a[2] + ab * b[2], aa * a[3] + ab * b[3], aa * a[4] + ab * b[4], _field_tau(v, 6, fam)),
        (v[2], bb * b[2] + ab * a[2], bb * b[3] + ab * a[3], bb * b[4] + ab * a[4], _field_tau(v, 7, fam)),
    )
end
_field_tau(v::Tuple, ::Int, ::Val{:gga}) = zero(v[1])
_field_tau(v::Tuple, i::Int, ::Val{:mgga}) = v[i]

# The derivatives of the energy density as functions of the field, with `δ` the changes of its
# inputs: `v_i(F) = v_i + Σ_j δ_j (v_ij + ½ Σ_k v_ijk δ_k)`.
@inline function _compose_first(w::_XCFieldWorker{T}, δ::NTuple{N, _FieldSeries{T}}, i::Int) where {T, N}
    s = zero(_FieldSeries{T})
    for j in 1:N
        t = zero(_FieldSeries{T})
        for k in 1:N
            t += δ[k] * w.v3[i, j, k]
        end
        s += δ[j] * (t * T(0.5) + w.v2[i, j])
    end
    return s + w.v1[i]
end

# The change of the energy density, `Σ_i δ_i (v_i + ½ Σ_j v_ij δ_j)`.
@inline function _compose_energy(w::_XCFieldWorker{T}, δ::NTuple{N, _FieldSeries{T}}) where {T, N}
    s = zero(_FieldSeries{T})
    for i in 1:N
        t = zero(_FieldSeries{T})
        for j in 1:N
            t += δ[j] * w.v2[i, j]
        end
        s += δ[i] * (t * T(0.5) + w.v1[i])
    end
    return s
end

# The coefficients `w.coef`, times the grid weights, and the energy densities `w.ε` of the batch from the densities `w.y`.
function _field_points!(w::_XCFieldWorker{T}, grid::MolecularGrid{T}, o, r::UnitRange{Int}, fam::Val, sv::Val{S}) where {T, S}
    o1, o2, o3 = _first_outputs(o, fam), _second_outputs(o, fam), _third_outputs(o, fam)
    for p in eachindex(r)
        wp = grid.weights[r[p]]
        _load_derivatives!(w, o1, o2, o3, p, sv)
        y = ntuple(s -> ntuple(c -> _field_series(w.y, c, p, s), Val(5)), Val(S))
        δ = map(x -> x - value(x), _field_inputs(y, fam))
        v = ntuple(i -> _compose_first(w, δ, i), Val(length(δ)))
        a = _field_coefficients(v, y, fam)
        e = _compose_energy(w, δ)
        for s in 1:S, α in 1:10, c in 1:5
            w.coef[c, α, p, s] = wp * _field_factor(α) * a[s][c].c[α]
        end
        for q in 1:6
            w.ε[p, q] = _field_factor(4 + q) * e.c[4 + q]
        end
    end
    return nothing
end

# The zeroth-order density of the batch, as `density!` leaves it, into the rows `α = 1` of `w.y`.
function _field_zeroth!(w::_XCFieldWorker, b::AOBatch, fam::Val, ::Val{1})
    for p in 1:b.npts
        w.y[1, 1, p, 1] = b.ρ[p]
        for c in 1:3
            w.y[1 + c, 1, p, 1] = b.gρ[c, p]
        end
        w.y[5, 1, p, 1] = _batch_tau(b, p, fam)
    end
    return nothing
end
function _field_zeroth!(w::_XCFieldWorker, b::AOBatch, fam::Val, ::Val{2})
    for s in 1:2, p in 1:b.npts
        w.y[1, 1, p, s] = b.ρs[s, p]
        for c in 1:3
            w.y[1 + c, 1, p, s] = b.gρs[c, s, p]
        end
        w.y[5, 1, p, s] = _batch_tau(b, s, p, fam)
    end
    return nothing
end
_batch_tau(b::AOBatch{T}, ::Int, ::Union{Val{:lda}, Val{:gga}}) where {T} = zero(T)
_batch_tau(b::AOBatch, p::Int, ::Val{:mgga}) = b.τ[p]
_batch_tau(b::AOBatch{T}, ::Int, ::Int, ::Union{Val{:lda}, Val{:gga}}) where {T} = zero(T)
_batch_tau(b::AOBatch, s::Int, p::Int, ::Val{:mgga}) = b.τs[s, p]

# `ρ`, `∇ρ` and, for a meta-GGA, `τ` of the symmetric matrix `D` into the rows `α` of `w.y`. The
# density of a perturbation is not clipped.
function _field_perturbed!(w::_XCFieldWorker, b::AOBatch, D::Matrix, α::Int, s::Int, fam::Val)
    _gather_density_matrix!(b, D)
    _apply_density_matrix!(b, ao_values(b))
    _density_pass!(view(w.y, 1, α, :, s), view(w.y, 2:4, α, :, s), b)
    _field_perturbed_tau!(view(w.y, 5, α, :, s), b, fam)
    return nothing
end
_field_perturbed_tau!(::AbstractVector, ::AOBatch, ::Union{Val{:lda}, Val{:gga}}) = nothing
_field_perturbed_tau!(τ::AbstractVector, b::AOBatch, ::Val{:mgga}) = _tau_pass!(τ, b)

# The batch `ib` for `S` spin densities, into the accumulators of the worker.
function _field_batch!(w::_XCFieldWorker{T}, job::_XCFieldJob{T}, ib::Int, sv::Val{S}) where {T, S}
    base = w.base
    b = base.batch
    grid = job.grid
    r = grid.batches[ib]
    potential = job.mode[1] == 1
    evaluate_aos!(b, job.bs, grid.points, r, grid.shell_lists[ib]; derivatives = potential ? 1 : 2)
    fam = Val(family(job.f))
    _field_density!(b, job.D, fam, sv)
    o = _kernel_views(_field_out(base, sv), b.npts)
    _xc_order3!(o, job.f, b, fam, sv)
    _drop_overflow!(o, fam)
    _drop_overflow!(_third_outputs(o, fam), T)
    _field_zeroth!(w, b, fam, sv)
    if potential
        for s in 1:S, α in 2:4
            _field_perturbed!(w, b, job.D[α + 10(s - 1)], α, s, fam)
        end
        _field_points!(w, grid, o, r, fam, sv)
        for s in 1:S, q in 1:6
            _field_potential!(w, b, q, s, fam)
        end
    else
        for s in 1:S, α in 1:10
            k = α + 10(s - 1)
            _second_products!(w.X[k], w.Xj[k], b, job.D[k])
            α == 1 && continue
            _density_pass!(view(w.y, 1, α, :, s), view(w.y, 2:4, α, :, s), b, w.X[k])
            _product_tau!(view(w.y, 5, α, :, s), b, w.Xj[k], fam)
        end
        _field_points!(w, grid, o, r, fam, sv)
        for s in 1:S, q in 1:6
            _field_basis_term!(w, b, job.ao_atom, grid.atom_of_point, r, q, s)
        end
        _field_weight_term!(w, grid, r)
    end
    return nothing
end

# The potential block of the pair `q` for spin `s`: that of `xc_energy_potential!` with the second derivatives of its coefficients.
function _field_potential!(w::_XCFieldWorker, b::AOBatch, q::Int, s::Int, fam::Val)
    base = w.base
    α = 4 + q
    for p in 1:b.npts
        c0, c1, c2, c3 = w.coef[1, α, p, s] / 2, w.coef[2, α, p, s], w.coef[3, α, p, s], w.coef[4, α, p, s]
        _kernel_tau_weight!(base, s, p, w.coef[5, α, p, s], fam)
        for μ in 1:b.nφ
            base.B[μ, p] = c0 * b.φ[μ, p] + c1 * b.∇φ[μ, p, 1] + c2 * b.∇φ[μ, p, 2] + c3 * b.∇φ[μ, p, 3]
        end
    end
    _scatter_block!(w.V[q + 6(s - 1)], base, base.B, b, b.npts, s, fam)
    return nothing
end

# The factors `(u, h_1, h_2, h_3)` of `∂_kφ` and `∂_k∂_jφ` in the force of an AO at one point,
# `−(u ∂_kφ + Σ_j h_j ∂_k∂_jφ)`, from the coefficients `coef[:, α, p, s]` and the products `X`, `Xj` of one density matrix: with
# `c = (v_ρ, g, v_τ)`, `u = 2 (v_ρ X + g·X⃗)` and `h_j = 2 g_j X + v_τ X^j`.
@inline function _field_force(coef::Array{T, 4}, α::Int, s::Int, X::Matrix{T}, Xj::Array{T, 3}, μ::Int, p::Int) where {T}
    c0, g1, g2, g3, ct = coef[1, α, p, s], coef[2, α, p, s], coef[3, α, p, s], coef[4, α, p, s], coef[5, α, p, s]
    x, x1, x2, x3 = X[μ, p], Xj[μ, p, 1], Xj[μ, p, 2], Xj[μ, p, 3]
    return (2 * (c0 * x + g1 * x1 + g2 * x2 + g3 * x3), 2 * g1 * x + ct * x1, 2 * g2 * x + ct * x2, 2 * g3 * x + ct * x3)
end

# The basis and τ terms of `xc_gradient!`, which are linear in the coefficients `c` and in the products
# `X` of the density matrix, differentiated along the pair `q = (i, j)` by the product rule: the
# four products `c^ij X`, `c^i X^j`, `c^j X^i` and `c X^ij`. Each AO of atom A adds its force to A and the
# same, negated, to the host of the point.
function _field_basis_term!(w::_XCFieldWorker{T}, b::AOBatch{T}, ao_atom::Vector{Int}, hosts::Vector{Int}, r::UnitRange{Int}, q::Int, s::Int) where {T}
    i, j = _FIELD_PAIRS[q]
    αi, αj, αq = 1 + i, 1 + j, 4 + q
    o = 10(s - 1)
    X0, X1, X2, Xq = w.X[o + 1], w.X[o + αi], w.X[o + αj], w.X[o + αq]
    D0, D1, D2, Dq = w.Xj[o + 1], w.Xj[o + αi], w.Xj[o + αj], w.Xj[o + αq]
    for p in 1:b.npts
        host = hosts[r[p]]
        s1, s2, s3 = zero(T), zero(T), zero(T)
        for μ in 1:b.nφ
            A = ao_atom[b.idx[μ]]
            u, h1, h2, h3 = _field_force(w.coef, αq, s, X0, D0, μ, p) .+ _field_force(w.coef, αi, s, X2, D2, μ, p) .+
                _field_force(w.coef, αj, s, X1, D1, μ, p) .+ _field_force(w.coef, 1, s, Xq, Dq, μ, p)
            t1 = u * b.∇φ[μ, p, 1] + h1 * b.∇∇φ[μ, p, 1] + h2 * b.∇∇φ[μ, p, 2] + h3 * b.∇∇φ[μ, p, 3]
            t2 = u * b.∇φ[μ, p, 2] + h1 * b.∇∇φ[μ, p, 2] + h2 * b.∇∇φ[μ, p, 4] + h3 * b.∇∇φ[μ, p, 5]
            t3 = u * b.∇φ[μ, p, 3] + h1 * b.∇∇φ[μ, p, 3] + h2 * b.∇∇φ[μ, p, 5] + h3 * b.∇∇φ[μ, p, 6]
            w.Gb[A, 1, q] -= t1
            w.Gb[A, 2, q] -= t2
            w.Gb[A, 3, q] -= t3
            s1 += t1
            s2 += t2
            s3 += t3
        end
        w.Gb[host, 1, q] += s1
        w.Gb[host, 2, q] += s2
        w.Gb[host, 3, q] += s3
    end
    return nothing
end

# The Becke term: the derivatives of the grid weights with the second derivatives of the energy density.
function _field_weight_term!(w::_XCFieldWorker{T}, grid::MolecularGrid{T}, r::UnitRange{Int}) where {T}
    _weight_derivatives!(w.Wd, w.bw, grid, r, grid.atom_of_point[first(r)])
    for q in 1:6, A in axes(w.Gw, 1), k in 1:3
        t = zero(T)
        x = 3(A - 1) + k
        for p in eachindex(r)
            t += w.Wd[p, x] * w.ε[p, q]
        end
        w.Gw[A, k, q] += t
    end
    return nothing
end

# The chunks from `start` on, one per worker, of the current job.
function _field_round!(ws::XCFieldWorkspace, start::Int)
    pool = ws.pool
    if isnothing(pool)
        chunk!(ws.job, start, 1)
    else
        run_chunks!(pool, ws.job, start, ws.nworkers)
    end
    return nothing
end

# A stack of three first-order or six second-order matrices, copied through its axes into the slots of `D` after `o`.
function _copy_stack!(D::Vector{<:Matrix}, o::Int, A::AbstractArray{<:Any, 3})
    for (k, i) in enumerate(axes(A, 3))
        _copy_through_axes!(D[o + k], view(A, :, :, i))
    end
    return nothing
end

function _check_field_stack(A::AbstractArray, nao::Int, K::Int, what::String)
    size(A) == (nao, nao, K) ||
        throw(DimensionMismatch(@msg("dft: $what must be $nao × $nao × $K, got $(size(A, 1)) × $(size(A, 2)) × $(size(A, 3))")))
    return nothing
end

function _check_field_spin(ws::XCFieldWorkspace)
    ws.nspin == 2 || throw(ArgumentError("dft: spin densities need an XCFieldWorkspace with nspin = 2"))
    return nothing
end

# `V[:, :, q] += ` the six accumulators of spin `s` of the first `n` workers, in worker order, through the axes of `V`.
function _add_field_potential!(V::AbstractArray{<:Any, 3}, workers::Vector{<:_XCFieldWorker}, n::Int, s::Int)
    o1, o2, o3 = firstindex(V, 1) - 1, firstindex(V, 2) - 1, firstindex(V, 3) - 1
    for c in 1:n, q in 1:6
        A = workers[c].V[q + 6(s - 1)]
        for j in axes(A, 2), i in axes(A, 1)
            V[o1 + i, o2 + j, o3 + q] += A[i, j]
        end
    end
    return nothing
end

"""
    xc_second_potential!(V2, ws::XCFieldWorkspace, P, P1) -> V2

The second derivative of the exchange-correlation potential matrix of [`xc_energy_potential!`](@ref)
at the closed-shell density matrix `P` (the total) along the first-order density matrices
`P1[:, :, i]`, `i` = 1, 2, 3 for x, y, z: `V2` (`nao × nao × 6`) is overwritten by

    V2_ij = ∂²/∂s∂t V_xc[P + s P^i + t P^j] at s = t = 0

in the order xx, xy, xz, yy, yz, zz, the second-order term of `V_xc` in the field that is not linear
in the second-order density (that one is [`xc_kernel_contract!`](@ref) of it). At each grid point
`ρ`, `∇ρ` and `τ` are linear functions of the three field components; as PureTaylor numbers of
second order they give `σ = ∇ρ·∇ρ`, the derivatives of the energy density by composition with PureXC's
derivatives up to order 3,

    v_i(F) = v_i + Σ_j v_ij δ_j(F) + ½ Σ_jk v_ijk δ_j(F) δ_k(F),   δ the changes of (ρ, σ, τ),

and the coefficients `(v_ρ, 2 v_σ ∇ρ, v_τ)` of the potential, whose second derivatives take the place of the coefficients in
`V_μν = Σ_p w_p [v_ρ φ_μφ_ν + 2 v_σ ∇ρ·∇(φ_μφ_ν) + ½ v_τ ∇φ_μ·∇φ_ν]`.

The six matrices come from one pass over the grid. `P^i` is any symmetric matrix; its density is not
clipped. The result is `==` for every number of workers, and nothing is allocated. The arrays are read and
written through their axes. Throws a `DimensionMismatch` for sizes that do not match the basis.
"""
function xc_second_potential!(V2::AbstractArray{<:Any, 3}, ws::XCFieldWorkspace, P::AbstractMatrix, P1::AbstractArray{<:Any, 3})
    job = ws.job
    nao = size(job.D[1], 1)
    _check_square(P, nao, "the density matrix")
    _check_field_stack(P1, nao, 3, "the first-order densities")
    _check_field_stack(V2, nao, 6, "V2")
    _copy_through_axes!(job.D[1], P)
    _copy_stack!(job.D, 1, P1)
    job.spin[1] = 1
    job.mode[1] = 1
    fill!(V2, zero(eltype(V2)))
    for start in 1:ws.nworkers:_FIELD_CHUNKS
        _field_round!(ws, start)
        _add_field_potential!(V2, job.workers, min(ws.nworkers, _FIELD_CHUNKS - start + 1), 1)
    end
    return V2
end

"""
    xc_second_potential!(V2α, V2β, ws::XCFieldWorkspace, Pα, Pβ, P1α, P1β) -> (V2α, V2β)

The same for spin density matrices, along the pairs `(P1α[:, :, i], P1β[:, :, i])`: `V2σ` is the second
derivative of the potential `V^σ`, from the derivatives of the energy density with respect to
`(ρα, ρβ, σαα, σαβ, σββ, τα, τβ)` and the coefficients `2 v_σss ∇ρs + v_σαβ ∇ρs'` of `∇φ`. `ws` is a workspace with
`nspin = 2`. With `Pα = Pβ = P/2` and `P1α = P1β = P1/2`, `V2α = V2β` is the closed-shell `V2` of `(P, P1)`.
"""
function xc_second_potential!(
        V2α::AbstractArray{<:Any, 3}, V2β::AbstractArray{<:Any, 3}, ws::XCFieldWorkspace, Pα::AbstractMatrix, Pβ::AbstractMatrix,
        P1α::AbstractArray{<:Any, 3}, P1β::AbstractArray{<:Any, 3},
    )
    job = ws.job
    nao = size(job.D[1], 1)
    _check_field_spin(ws)
    _check_square(Pα, nao, "the α density matrix")
    _check_square(Pβ, nao, "the β density matrix")
    _check_field_stack(P1α, nao, 3, "the α first-order densities")
    _check_field_stack(P1β, nao, 3, "the β first-order densities")
    _check_field_stack(V2α, nao, 6, "V2α")
    _check_field_stack(V2β, nao, 6, "V2β")
    _copy_through_axes!(job.D[1], Pα)
    _copy_through_axes!(job.D[11], Pβ)
    _copy_stack!(job.D, 1, P1α)
    _copy_stack!(job.D, 11, P1β)
    job.spin[1] = 2
    job.mode[1] = 1
    fill!(V2α, zero(eltype(V2α)))
    fill!(V2β, zero(eltype(V2β)))
    for start in 1:ws.nworkers:_FIELD_CHUNKS
        _field_round!(ws, start)
        n = min(ws.nworkers, _FIELD_CHUNKS - start + 1)
        _add_field_potential!(V2α, job.workers, n, 1)
        _add_field_potential!(V2β, job.workers, n, 2)
    end
    return V2α, V2β
end

function _check_field_gradient(G::AbstractArray, nat::Int)
    size(G) == (nat, 3, 6) ||
        throw(DimensionMismatch(@msg("dft: G must be $nat × 3 × 6, got $(size(G, 1)) × $(size(G, 2)) × $(size(G, 3))")))
    return nothing
end

# The chunks of the gradient; its two terms are left in `ws.gradient` and added to `G`.
function _gradient_field_run!(G::AbstractArray{<:Any, 3}, ws::XCFieldWorkspace{T}) where {T}
    job = ws.job
    job.mode[1] = 2
    fill!(ws.gradient, zero(T))
    for start in 1:ws.nworkers:_FIELD_CHUNKS
        _field_round!(ws, start)
        for c in 1:min(ws.nworkers, _FIELD_CHUNKS - start + 1)
            w = job.workers[c]
            for q in 1:6, k in 1:3, a in axes(w.Gb, 1)
                ws.gradient[a, k, q, 1] += w.Gb[a, k, q]
                ws.gradient[a, k, q, 2] += w.Gw[a, k, q]
            end
        end
    end
    o1, o2, o3 = firstindex(G, 1) - 1, firstindex(G, 2) - 1, firstindex(G, 3) - 1
    for q in 1:6, k in 1:3, a in axes(ws.gradient, 1)
        G[o1 + a, o2 + k, o3 + q] += ws.gradient[a, k, q, 1] + ws.gradient[a, k, q, 2]
    end
    return G
end

"""
    xc_gradient_field!(G, ws::XCFieldWorkspace, P, P1, P2) -> G

Add to `G` (`natom × 3 × 6`) the second derivatives in a homogeneous field `F` of what
[`xc_gradient!`](@ref) gives for the closed-shell density matrix

    P(F) = P + Σ_i F_i P^i + ½ Σ_ij F_i F_j P^ij,

`P^i = P1[:, :, i]` for x, y, z and `P^ij = P2[:, :, q]` for `q` = xx, xy, xz, yy, yz, zz, the order of
the last axis of `G` too. The basis functions do not depend on the field. At each grid point `ρ`,
`∇ρ` and `τ` are functions of the field to second order, and the coefficients
`c = w (v_ρ, 2 v_σ ∇ρ, v_τ)` and the energy density `e` follow by the composition of
[`xc_second_potential!`](@ref). The basis and τ terms of `xc_gradient!` are bilinear in `c` and in the products
`X = (Pφ, P∇φ)`, so

- the basis term is that of the four products `c^ij X + c^i X^j + c^j X^i + c X^ij`;
- the Becke weight term is `Σ_p (∂w_p/∂X_A) e^ij_p`.

The part linear in `P^ij` is [`xc_potential_gradient!`](@ref) of it. The two terms are left in
`ws.gradient[:, :, :, 1]` and `[:, :, :, 2]`. Each is added to one atom and subtracted from another, so the sum of either
over the atoms vanishes up to rounding.

One pass over the grid gives all six. The result is `==` for every number of workers, and nothing is allocated. The
arrays are read and written through their axes. Throws a `DimensionMismatch` for sizes that do not
match the basis and the molecule.
"""
function xc_gradient_field!(
        G::AbstractArray{<:Any, 3}, ws::XCFieldWorkspace, P::AbstractMatrix, P1::AbstractArray{<:Any, 3}, P2::AbstractArray{<:Any, 3}
    )
    job = ws.job
    nao = size(job.D[1], 1)
    _check_square(P, nao, "the density matrix")
    _check_field_stack(P1, nao, 3, "the first-order densities")
    _check_field_stack(P2, nao, 6, "the second-order densities")
    _check_field_gradient(G, size(ws.gradient, 1))
    _copy_through_axes!(job.D[1], P)
    _copy_stack!(job.D, 1, P1)
    _copy_stack!(job.D, 4, P2)
    job.spin[1] = 1
    return _gradient_field_run!(G, ws)
end

"""
    xc_gradient_field!(G, ws::XCFieldWorkspace, Pα, Pβ, P1α, P1β, P2α, P2β) -> G

The same for spin density matrices, each a function of the field: the basis terms of both spins, with
their own coefficients and products, and the Becke term. `ws` is a workspace with `nspin = 2`. With
`Pα = Pβ = P/2`, and the first- and second-order densities halved likewise, it is the closed-shell result of `(P, P1, P2)`.
"""
function xc_gradient_field!(
        G::AbstractArray{<:Any, 3}, ws::XCFieldWorkspace, Pα::AbstractMatrix, Pβ::AbstractMatrix, P1α::AbstractArray{<:Any, 3},
        P1β::AbstractArray{<:Any, 3}, P2α::AbstractArray{<:Any, 3}, P2β::AbstractArray{<:Any, 3},
    )
    job = ws.job
    nao = size(job.D[1], 1)
    _check_field_spin(ws)
    _check_square(Pα, nao, "the α density matrix")
    _check_square(Pβ, nao, "the β density matrix")
    _check_field_stack(P1α, nao, 3, "the α first-order densities")
    _check_field_stack(P1β, nao, 3, "the β first-order densities")
    _check_field_stack(P2α, nao, 6, "the α second-order densities")
    _check_field_stack(P2β, nao, 6, "the β second-order densities")
    _check_field_gradient(G, size(ws.gradient, 1))
    _copy_through_axes!(job.D[1], Pα)
    _copy_through_axes!(job.D[11], Pβ)
    _copy_stack!(job.D, 1, P1α)
    _copy_stack!(job.D, 11, P1β)
    _copy_stack!(job.D, 4, P2α)
    _copy_stack!(job.D, 14, P2β)
    job.spin[1] = 2
    return _gradient_field_run!(G, ws)
end
