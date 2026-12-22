# Frozen core, the density-fitted MO integrals and the RI-MP2 energy.

"""
    FrozenCore(n_frozen::Integer)

The number of lowest occupied orbitals (per spin) left out of a correlation treatment. Throws an
`ArgumentError` for `n_frozen < 0`.
"""
struct FrozenCore
    n_frozen::Int
    function FrozenCore(n::Integer)
        n >= 0 || throw(ArgumentError(@msg("correlation: n_frozen must be ≥ 0, got $(Int(n))")))
        return new(Int(n))
    end
end

"""
    frozen_core(mol::Molecule) -> FrozenCore

The default frozen core of `mol`: the sum over its atoms of `0` for `Z ≤ 2` (and for ghost atoms,
`Z = 0`), `1` for `Z ≤ 10`, `5` for `Z ≤ 18`, `9` for `Z ≤ 36` and `18` for `Z ≤ 54`, the table of
the oracle's `correlation/mp2.rs`. The count is by nuclear charge, so a molecule with effective
core potentials needs an explicit [`FrozenCore`](@ref). Throws an `ArgumentError` for an atom with
`Z > 54`, where the table has no entry.
"""
function frozen_core(mol::Molecule)
    n = 0
    for a in mol.atoms
        n += _core_orbitals(a.Z)
    end
    return FrozenCore(n)
end

function _core_orbitals(Z::Int)
    Z <= 2 && return 0
    Z <= 10 && return 1
    Z <= 18 && return 5
    Z <= 36 && return 9
    Z <= 54 && return 18
    throw(ArgumentError(@msg("correlation: no default frozen core for Z = $(Z) (the table ends at Z = 54); pass FrozenCore(n)")))
end

"""
    MOIntegrals{T, A<:AbstractArray{T,3}}(ov, oo, vv)
    MOIntegrals(ov, oo, vv)

Density-fitted three-index MO integrals `B^P_pq` with `(pq|rs) ≈ Σ_P B^P_pq B^P_rs`, for the active
occupied orbitals `i, j` (the frozen ones left out) and the virtual orbitals `a, b`:

- `ov[a, i, P] = B^P_ia`, `nvir × nocc_active × naux`;
- `oo[j, i, P] = B^P_ij`, `nocc_active × nocc_active × naux`;
- `vv[b, a, P] = B^P_ab`, `nvir × nvir × naux`.

The first orbital index runs fastest, so `view(ov, :, i, :)` is the strided `nvir × naux` matrix
of occupied orbital `i` that a matrix product reads directly, and `reshape(ov, :, naux)` is the
`(ia|P)` matrix with the pair `ia` on the rows. A block that was not requested is an empty array of
the same type.
"""
struct MOIntegrals{T, A <: AbstractArray{T, 3}}
    ov::A
    oo::A
    vv::A
    MOIntegrals{T, A}(ov, oo, vv) where {T, A <: AbstractArray{T, 3}} = new{T, A}(ov, oo, vv)
end

MOIntegrals(ov::A, oo::A, vv::A) where {T, A <: AbstractArray{T, 3}} = MOIntegrals{T, A}(ov, oo, vv)

"""
    ri_mo_integrals(ctx::RIContext{T}, C::AbstractMatrix, nocc::Integer, nvir::Integer;
                    blocks = (:ov,), frozen = FrozenCore(0)) -> MOIntegrals{T, Array{T,3}}

The [`MOIntegrals`](@ref) of the orbitals `C` (`nao × nmo`, columns in orbital order) with `nocc`
occupied orbitals, of which the first `frozen.n_frozen` are left out, and the `nvir` virtual
orbitals after them, for the `blocks` among `:ov`, `:oo` and `:vv`. Each block is
[`ri_mo_tensor`](@ref)'s, with the context's `V^{-1/2}`: `ov = ri_mo_tensor(ctx, Cvir, Cocc)`,
`oo = ri_mo_tensor(ctx, Cocc, Cocc)`, `vv = ri_mo_tensor(ctx, Cvir, Cvir)`.

`C` is copied into a `Matrix{T}` in linear order, so an `OffsetArray` or a view gives the result of
the same values in a `Matrix`. Throws an `ArgumentError` for an unknown block name, a negative
`nocc` or `nvir`, or a frozen count at or above `nocc` when it is positive, and a
`DimensionMismatch` when `C` has fewer than `nocc + nvir` columns or not `nao` rows.
"""
function ri_mo_integrals(
        ctx::RIContext{T}, C::AbstractMatrix, nocc::Integer, nvir::Integer; blocks::Tuple = (:ov,),
        frozen::FrozenCore = FrozenCore(0),
    ) where {T}
    for b in blocks
        b in (:ov, :oo, :vv) || throw(ArgumentError(@msg("correlation: unknown block $(string(b)); the blocks are :ov, :oo and :vv")))
    end
    Co, Cv = _split_orbitals(T, C, Int(nocc), Int(nvir), frozen)
    ov = :ov in blocks ? ri_mo_tensor(ctx, Cv, Co) : Array{T, 3}(undef, 0, 0, 0)
    oo = :oo in blocks ? ri_mo_tensor(ctx, Co, Co) : Array{T, 3}(undef, 0, 0, 0)
    vv = :vv in blocks ? ri_mo_tensor(ctx, Cv, Cv) : Array{T, 3}(undef, 0, 0, 0)
    return MOIntegrals{T, Array{T, 3}}(ov, oo, vv)
end

# The active occupied and the virtual columns of `C`, copied in linear order into `Matrix{T}`s.
function _split_orbitals(::Type{T}, C::AbstractMatrix, no::Int, nv::Int, frozen::FrozenCore) where {T}
    f = frozen.n_frozen
    (no >= 0 && nv >= 0) || throw(ArgumentError(@msg("correlation: nocc and nvir must be ≥ 0, got $(no) and $(nv)")))
    _check_frozen(f, no)
    m, n = size(C)
    no + nv <= n ||
        throw(DimensionMismatch(@msg("correlation: C has $(n) orbitals, fewer than nocc + nvir = $(no + nv)")))
    Cm = copyto!(Matrix{T}(undef, m, n), C)
    Co = Cm[:, (f + 1):no]
    return Co, Cm[:, (no + 1):(no + nv)]
end

function _check_frozen(f::Int, nocc::Int)
    (f > 0 && f >= nocc) &&
        throw(ArgumentError(@msg("correlation: $(f) frozen orbitals leave none of the $(nocc) occupied ones active")))
    return nothing
end

# The chunk job of one loop of `mp2_energy!` over occupied pairs of the `ov` blocks `X` (orbital `i`)
# and `Y` (orbital `j`): phase 1 restricted (`X === Y`, pairs `i ≤ j`), phase 2 same spin
# (`X === Y`, pairs `i < j`), phase 3 opposite spin (every `i`, `j`). Pair number `k` of the loop's
# order runs in chunk `mod(k − 1, w) + 1`, which adds its same-spin and opposite-spin sums to
# `acc[1, c]` and `acc[2, c]`.
struct _MP2Job{T, A}
    X::A
    Y::A
    eoX::Vector{T}
    evX::Vector{T}
    eoY::Vector{T}
    evY::Vector{T}
    W::Vector{Matrix{T}}
    acc::Matrix{T}
    nchunks::Int
    _MP2Job{T, A}(X, Y, eoX, evX, eoY, evY, W, acc, nchunks) where {T, A} = new{T, A}(X, Y, eoX, evX, eoY, evY, W, acc, nchunks)
end

"""
    MP2Workspace{T}(mo::MOIntegrals; nworkers = 1)
    MP2Workspace{T}(mo::NTuple{2, MOIntegrals}; nworkers = 1)

The buffers of [`mp2_energy!`](@ref) for the integrals `mo` of a restricted reference, or the α
and β integrals of an unrestricted one: per chunk one `nvir × nvir` matrix (the larger `nvir` of
the two spins), the orbital energies of the active orbitals, and the chunk sums. With
`nworkers = w > 1` the pairs run on `w` chunks, `w − 1` of them on worker tasks that the
constructor starts and `close` stops (each needs a default thread of its own); each worker calls
BLAS, so the caller sets BLAS's own threads for that. Throws an `ArgumentError` for `nworkers < 1`
or above the default threads.
"""
struct MP2Workspace{T, J}
    W::Vector{Matrix{T}}
    acc::Matrix{T}
    eo::NTuple{2, Vector{T}}
    ev::NTuple{2, Vector{T}}
    nworkers::Int
    workers::Union{Nothing, ChunkWorkers{J}}
    MP2Workspace{T, J}(W, acc, eo, ev, nworkers, workers) where {T, J} = new{T, J}(W, acc, eo, ev, nworkers, workers)
end

function MP2Workspace{T}(mo::MOIntegrals{T, A}; nworkers::Int = 1) where {T, A}
    return _mp2_workspace(T, A, (size(mo.ov, 2), 0), (size(mo.ov, 1), 0), nworkers)
end

function MP2Workspace{T}(mo::NTuple{2, MOIntegrals{T, A}}; nworkers::Int = 1) where {T, A}
    a, b = mo
    return _mp2_workspace(T, A, (size(a.ov, 2), size(b.ov, 2)), (size(a.ov, 1), size(b.ov, 1)), nworkers)
end

# The default memory limit of the methods beyond MP2, 8 GiB.
const CORRELATION_MEMORY_LIMIT = 8 * 2^30

# Throws unless `bytes` fit `memory_limit_bytes`.
function _check_bytes(what::String, bytes::Integer, memory_limit_bytes::Int)
    bytes <= memory_limit_bytes ||
        throw(ArgumentError(@msg("correlation: $(what) needs $(bytes) bytes, above memory_limit_bytes = $(memory_limit_bytes)")))
    return nothing
end

function _check_workers(nworkers::Int)
    nworkers >= 1 || throw(ArgumentError(@msg("correlation: nworkers must be ≥ 1, got $(nworkers)")))
    nworkers > 1 && _check_nworkers(nworkers)
    return nothing
end

function _mp2_workspace(::Type{T}, ::Type{A}, o::NTuple{2, Int}, v::NTuple{2, Int}, nworkers::Int) where {T, A}
    _check_workers(nworkers)
    J = _MP2Job{T, A}
    vm = max(v[1], v[2])
    W = [zeros(T, vm, vm) for _ in 1:nworkers]
    workers = nworkers > 1 ? ChunkWorkers{J}(nworkers) : nothing
    return MP2Workspace{T, J}(W, zeros(T, 2, nworkers), (zeros(T, o[1]), zeros(T, o[2])), (zeros(T, v[1]), zeros(T, v[2])), nworkers, workers)
end

"""
    close(ws::MP2Workspace) -> nothing

Stops the worker tasks of a workspace with `nworkers > 1`; a no-op otherwise.
"""
function Base.close(ws::MP2Workspace)
    w = ws.workers
    isnothing(w) || close(w)
    return nothing
end

"""
    mp2_energy!(ws::MP2Workspace, mo::MOIntegrals, ε::AbstractVector, frozen::FrozenCore)
        -> (E_corr, E_ss, E_os)
    mp2_energy!(ws::MP2Workspace, mo::NTuple{2, MOIntegrals}, ε::NTuple{2, AbstractVector},
                frozen::FrozenCore) -> (E_corr, E_ss, E_os)

The MP2 correlation energy `E_corr = E_ss + E_os` and its same-spin and opposite-spin parts, as a
`NamedTuple`, from the `ov` blocks of `mo` and the orbital energies `ε` (all orbitals in order, so
that active occupied orbital `i` is `ε[frozen.n_frozen + i]` and virtual `a` follows the
occupied ones), with `D = ε_i + ε_j − ε_a − ε_b`:

- restricted: `E_os = Σ_ijab (ia|jb)² / D`, `E_ss = Σ_ijab (ia|jb)[(ia|jb) − (ib|ja)] / D`;
- unrestricted (`mo` and `ε` per spin, α then β): `E_ss = Σ_σ Σ_{i<j} Σ_ab (ia|jb)[(ia|jb) − (ib|ja)] / D`
  over the α and β orbitals, `E_os = Σ_{iα jβ ab} (ia|jb)² / D`.

For each occupied pair (restricted `i ≤ j`, the `i ≠ j` pairs counted twice) one matrix product
`W = B_i B_jᵀ` (`nvir × nvir`, inner dimension `naux`) through BLAS, then one pass over `(a, b)`
with one division per element. Allocates nothing. The sums are added per chunk in pair order and
the chunk sums in chunk order, so a result is `==` across calls at a fixed `nworkers`.

Throws a `DimensionMismatch` when `mo` does not have the shape `ws` was built for or `ε` holds
fewer than `frozen.n_frozen + nocc_active + nvir` energies.
"""
function mp2_energy!(ws::MP2Workspace{T, J}, mo::MOIntegrals{T}, ε::AbstractVector, frozen::FrozenCore) where {T, J}
    _load_energies!(ws.eo[1], ws.ev[1], mo, ε, frozen)
    fill!(ws.acc, zero(T))
    _mp2_loop!(ws, mo.ov, mo.ov, 1, 1, 1)
    return _mp2_sums(ws)
end

function mp2_energy!(
        ws::MP2Workspace{T, J}, mo::NTuple{2, MOIntegrals{T}}, ε::NTuple{2, AbstractVector}, frozen::FrozenCore,
    ) where {T, J}
    a, b = mo
    _load_energies!(ws.eo[1], ws.ev[1], a, ε[1], frozen)
    _load_energies!(ws.eo[2], ws.ev[2], b, ε[2], frozen)
    fill!(ws.acc, zero(T))
    _mp2_loop!(ws, a.ov, a.ov, 1, 1, 2)
    _mp2_loop!(ws, b.ov, b.ov, 2, 2, 2)
    _mp2_loop!(ws, a.ov, b.ov, 1, 2, 3)
    return _mp2_sums(ws)
end

# Copies the active occupied and the virtual energies of one spin into the vectors `eo` and `ev` of a workspace.
function _load_energies!(eo::Vector, ev::Vector, mo::MOIntegrals, ε::AbstractVector, frozen::FrozenCore)
    nv, no = size(mo.ov, 1), size(mo.ov, 2)
    (no == length(eo) && nv == length(ev)) || throw(
        DimensionMismatch(@msg("correlation: ov has $(no) occupied and $(nv) virtual orbitals, the workspace was built for $(length(eo)) and $(length(ev))"))
    )
    f = frozen.n_frozen
    n = f + no + nv
    length(ε) >= n || throw(DimensionMismatch(@msg("correlation: ε holds $(length(ε)) energies, fewer than the $(n) the orbitals need")))
    k = firstindex(ε) + f
    for i in eachindex(eo)
        eo[i] = ε[k]
        k += 1
    end
    for a in eachindex(ev)
        ev[a] = ε[k]
        k += 1
    end
    return nothing
end

function _mp2_loop!(ws::MP2Workspace{T, J}, X::A, Y::A, sx::Int, sy::Int, phase::Int) where {T, A, J <: _MP2Job{T, A}}
    w = ws.nworkers
    job = J(X, Y, ws.eo[sx], ws.ev[sx], ws.eo[sy], ws.ev[sy], ws.W, ws.acc, w)
    if w == 1
        chunk!(job, phase, 1)
    else
        run_chunks!(ws.workers::ChunkWorkers{J}, job, phase, w)
    end
    return nothing
end

function _mp2_sums(ws::MP2Workspace{T}) where {T}
    ss, os = zero(T), zero(T)
    for c in axes(ws.acc, 2)
        ss += ws.acc[1, c]
        os += ws.acc[2, c]
    end
    return (E_corr = ss + os, E_ss = ss, E_os = os)
end

function chunk!(job::_MP2Job{T}, phase::Int, c::Int) where {T}
    w = job.nchunks
    vx, vy = length(job.evX), length(job.evY)
    Wc = view(job.W[c], 1:vx, 1:vy)
    ss, os = zero(T), zero(T)
    k = 0
    for j in eachindex(job.eoY), i in 1:(phase == 3 ? length(job.eoX) : j)
        k += 1
        mod(k - 1, w) + 1 == c || continue
        (phase == 2 && i == j) && continue
        mul!(Wc, view(job.X, :, i, :), transpose(view(job.Y, :, j, :)))
        e = job.eoX[i] + job.eoY[j]
        if phase == 3
            os += _pair_os(Wc, e, job.evX, job.evY)
        elseif phase == 2
            ss += _pair_ss(Wc, e, job.evX)
        else
            s, o = _pair_restricted(Wc, e, job.evX)
            g = i == j ? one(T) : T(2)
            ss += g * s
            os += g * o
        end
    end
    job.acc[1, c] += ss
    job.acc[2, c] += os
    return nothing
end

# Σ_ab W_ab [W_ab − W_ba] / D and Σ_ab W_ab² / D of one restricted pair, `D = e − ε_a − ε_b`.
function _pair_restricted(W::AbstractMatrix{T}, e::T, ev::Vector{T}) where {T}
    ss, os = zero(T), zero(T)
    for b in axes(W, 2)
        eb = e - ev[b]
        for a in axes(W, 1)
            x = W[a, b]
            q = x / (eb - ev[a])
            os += q * x
            ss += q * (x - W[b, a])
        end
    end
    return ss, os
end

# Σ_ab W_ab [W_ab − W_ba] / D of one same-spin pair.
function _pair_ss(W::AbstractMatrix{T}, e::T, ev::Vector{T}) where {T}
    ss = zero(T)
    for b in axes(W, 2)
        eb = e - ev[b]
        for a in axes(W, 1)
            x = W[a, b]
            ss += x * (x - W[b, a]) / (eb - ev[a])
        end
    end
    return ss
end

# Σ_ab W_ab² / D of one opposite-spin pair, `a` of the first spin and `b` of the second.
function _pair_os(W::AbstractMatrix{T}, e::T, eva::Vector{T}, evb::Vector{T}) where {T}
    os = zero(T)
    for b in axes(W, 2)
        eb = e - evb[b]
        for a in axes(W, 1)
            x = W[a, b]
            os += x * x / (eb - eva[a])
        end
    end
    return os
end

"""
    mp2(scf::SCFResult, mo; frozen::FrozenCore, nworkers = 1) -> (E_corr, E_ss, E_os)

The MP2 correlation energy of a converged run: [`mp2_energy!`](@ref) on a new
[`MP2Workspace`](@ref) with `nworkers`, closed afterwards. For a restricted result `mo` is one
[`MOIntegrals`](@ref) built with `nocc = scf.n_alpha`; for an unrestricted one a tuple of the α
(`nocc = scf.n_alpha`) and β (`nocc = scf.n_beta`) integrals, each from its own orbitals. `frozen`
must be the count the integrals were built with ([`frozen_core`](@ref) gives the default).

Throws an `ArgumentError` for a frozen count at or above an occupied count (when positive), and a
`DimensionMismatch` when an `ov` block does not hold the result's active occupied orbitals or holds
more virtual orbitals than the result has.
"""
function mp2(scf::SCFResult{RestrictedReference, 1, T}, mo::MOIntegrals{T}; frozen::FrozenCore, nworkers::Int = 1) where {T}
    _check_block(mo, scf.n_alpha, length(scf.mo_energies[1]), frozen)
    ws = MP2Workspace{T}(mo; nworkers)
    try
        return mp2_energy!(ws, mo, scf.mo_energies[1], frozen)
    finally
        close(ws)
    end
end

function mp2(
        scf::SCFResult{UnrestrictedReference, 2, T}, mo::NTuple{2, MOIntegrals{T, A}}; frozen::FrozenCore, nworkers::Int = 1,
    ) where {T, A}
    _check_block(mo[1], scf.n_alpha, length(scf.mo_energies[1]), frozen)
    _check_block(mo[2], scf.n_beta, length(scf.mo_energies[2]), frozen)
    ws = MP2Workspace{T}(mo; nworkers)
    try
        return mp2_energy!(ws, mo, scf.mo_energies, frozen)
    finally
        close(ws)
    end
end

function _check_block(mo::MOIntegrals, nocc::Int, nmo::Int, frozen::FrozenCore)
    f = frozen.n_frozen
    _check_frozen(f, nocc)
    nv, no = size(mo.ov, 1), size(mo.ov, 2)
    no == nocc - f || throw(
        DimensionMismatch(@msg("correlation: ov holds $(no) occupied orbitals; the result has $(nocc) with $(f) frozen"))
    )
    nv <= nmo - nocc ||
        throw(DimensionMismatch(@msg("correlation: ov holds $(nv) virtual orbitals; the result has $(nmo - nocc)")))
    return nothing
end
