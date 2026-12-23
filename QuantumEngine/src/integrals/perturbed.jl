# First-order perturbed matrices: the derivatives of the overlap, core Hamiltonian, dipole and
# two-electron Fock matrices along the nuclear coordinates, by the generic integral kernels evaluated
# on first-order Taylor numbers (PureTaylor) in the coordinates that move.

# First-order Taylor numbers in the three coordinates of one atom.
const _Taylor31{T} = Taylor{3, 1, 7, T, 4}

# The point `x` with first-order Taylor coordinates: variables `o + 1`, `o + 2`, `o + 3` when
# `o ≥ 0`, constants when `o < 0`.
@inline function _seed(::Type{S}, x::SVector{3}, o::Int) where {N, M, T, L, S <: Taylor{N, 1, M, T, L}}
    o < 0 && return SVector{3, S}(S(x[1]), S(x[2]), S(x[3]))
    c(k) = S(ntuple(j -> j == 1 ? T(x[k]) : (j == 1 + o + k ? one(T) : zero(T)), Val(L)))
    return SVector{3, S}(c(1), c(2), c(3))
end

# `∂v/∂u_k` of a first-order Taylor number in three variables.
@inline _first(v::Taylor{3, 1}, k::Int) = coefficient(v, (Int(k == 1), Int(k == 2), Int(k == 3)))

# First-order Taylor numbers in the coordinates of the two and three atoms of a shell quartet that
# move.
const _Taylor61{T} = Taylor{6, 1, 63, T, 7}
const _Taylor91{T} = Taylor{9, 1, 511, T, 10}

# The scratch of one worker of `fock_derivative!`: Taylor scratch in the coordinates of one, two and
# three moving atoms, and the Coulomb and two exchange accumulators of a coordinate block,
# `block × nao × nao` with the coordinate running fastest.
struct _FockScratch{T}
    t3::_TaylorPairs{_Taylor31{T}}
    t6::_TaylorPairs{_Taylor61{T}}
    t9::_TaylorPairs{_Taylor91{T}}
    AJ::Array{T, 3}
    AK1::Array{T, 3}
    AK2::Array{T, 3}
    _FockScratch{T}(t3, t6, t9, AJ, AK1, AK2) where {T} = new{T}(t3, t6, t9, AJ, AK1, AK2)
end

function _FockScratch{T}(bs::BasisSet{T}, block::Int) where {T}
    lmax = _lmax(bs)
    np = _max_prim_pairs(bs)
    L, Lh = _engine_L(lmax, 0), 2lmax
    th = IntegralThresholds{T}()
    nao = bs.nao
    return _FockScratch{T}(
        _TaylorPairs{_Taylor31{T}}(lmax, np, L, lmax, Lh, th), _TaylorPairs{_Taylor61{T}}(lmax, np, L, lmax, Lh, th),
        _TaylorPairs{_Taylor91{T}}(lmax, np, L, lmax, Lh, th),
        zeros(T, block, nao, nao), zeros(T, block, nao, nao), zeros(T, block, nao, nao),
    )
end

# The scratch of the density-fitted `fock_derivative!` on the context `ctx`: Taylor scratch of one
# shell pair and one auxiliary shell in one atom's coordinates, the auxiliary shells on Taylor
# centers (row 1 fixed, row 2 moving), the derivatives of the three-center integrals
# `dB[pair, A, k]` and of the metric `dV[A, B, k]` along the three coordinates of one atom, the
# packed `Z = B V⁻`, the stacks `Mx[:, :, A]` (one derivative of `(μν|A)` unpacked) and
# `W_s[λ, A, ν] = (P^s Z_A)_λν`, the metric `V⁻ = Vinvhalf Vinvhalfᵀ`, and vectors and matrices.
struct _RIFockScratch{T, C}
    ctx::C
    t3::_TaylorPairs{_Taylor31{T}}
    ax::Matrix{Shell{_Taylor31{T}}}
    dB::Array{T, 3}
    dV::Array{T, 3}
    Zp::Matrix{T}
    Mx::Array{T, 3}
    Mx2::Matrix{T}
    W::NTuple{2, Array{T, 3}}
    W2::NTuple{2, Matrix{T}}
    Vm::Matrix{T}
    pp::Vector{T}
    gam::Vector{T}
    d::Vector{T}
    e::Vector{T}
    t::Vector{T}
    jp::Vector{T}
    M::Matrix{T}
    Tm::Matrix{T}
    U::Matrix{T}
    _RIFockScratch{T, C}(ctx, t3, ax, dB, dV, Zp, Mx, Mx2, W, W2, Vm, pp, gam, d, e, t, jp, M, Tm, U) where {T, C} =
        new{T, C}(ctx, t3, ax, dB, dV, Zp, Mx, Mx2, W, W2, Vm, pp, gam, d, e, t, jp, M, Tm, U)
end

# The elements of the arrays of the density-fitted scratch for `nao` functions and `naux`
# auxiliary ones.
_ri_fock_elements(nao::Int, naux::Int) =
    widemul(nao * (nao + 1) ÷ 2, 4naux + 2) + widemul(3nao * nao, naux) + 4naux * naux + 4naux + 3nao * nao

function _RIFockScratch(ctx::RIContext{T}) where {T}
    eng, aux = ctx.eng, ctx.aux
    bs = eng.basis
    nao, naux = bs.nao, aux.nao
    np = nao * (nao + 1) ÷ 2
    l, lx = _lmax(bs), _lmax(aux)
    S = _Taylor31{T}
    ax = [Shell{S}(_seed(S, s.center, o), s.atom, s.l, S.(s.exponents), S.(s.coefficients), s.ao_offset) for o in (-1, 0), s in aux.shells]
    t3 = _TaylorPairs{S}(l, _max_prim_pairs(bs), max(2l + lx, 2lx), max(l, lx), max(2l, lx), eng.thresholds)
    Mx = zeros(T, nao, nao, naux)
    W = (zeros(T, nao, naux, nao), zeros(T, nao, naux, nao))
    return _RIFockScratch{T, typeof(ctx)}(
        ctx, t3, ax, zeros(T, np, naux, 3), zeros(T, naux, naux, 3), zeros(T, np, naux), Mx, reshape(Mx, nao, nao * naux),
        W, map(w -> reshape(w, nao * naux, nao), W), zeros(T, naux, naux), zeros(T, np), zeros(T, naux), zeros(T, naux),
        zeros(T, naux), zeros(T, naux), zeros(T, np), zeros(T, nao, nao), zeros(T, nao, nao), zeros(T, nao, nao),
    )
end

# The chunk job of a threaded `fock_derivative!`: the engine, the workers' scratch, the densities
# (`dens[:, :, s]` spin `s`, `dens[:, :, 3]` their sum), the shell-pair density maxima, the number of
# densities, the coordinates and the number of workers.
struct _FockJob{T}
    eng::MDEngine{T, typeof(boys!)}
    scratch::Vector{_FockScratch{T}}
    dens::Array{T, 3}
    pmax::Matrix{T}
    ndens::Int
    coords::UnitRange{Int}
    nworkers::Int
    _FockJob{T}(eng, scratch, dens, pmax, ndens, coords, nworkers) where {T} =
        new{T}(eng, scratch, dens, pmax, ndens, coords, nworkers)
end


"""
    PerturbedWorkspace{T<:AbstractFloat}
    PerturbedWorkspace(bs::BasisSet{T}, mol::Molecule; nworkers::Int = 1, memory_limit_bytes::Int = 2^31,
                       ri::Union{Nothing,RIContext{T},Vector{<:RIContext{T}}} = nothing) -> PerturbedWorkspace{T}

Scratch for [`perturbed_one_electron!`](@ref), [`dipole_derivative!`](@ref) and
[`fock_derivative!`](@ref) on the basis set `bs` (shells with `l ≤ lmax`, the largest `l` of `bs`)
of the molecule `mol`, whose `N` atoms give the `3N` coordinates `3(a − 1) + k` (axis `k` of atom
`a`). Its fields `natom` (`N`) and `block` are read by callers: `block` is the number of coordinates
of one coordinate block, the largest `b ≤ 3N` with `b · (7 + 3 nworkers) · nao² · sizeof(T) ≤
memory_limit_bytes`, the bytes of the matrices of `b` coordinates that these functions fill (`S^x`,
`h^x`, two spins of `G^x` and the three dipole components) and of the accumulators of
`fock_derivative!`'s workers (Coulomb and two exchange matrices per worker). A caller that keeps the
`3N` perturbed matrices within `memory_limit_bytes` passes the coordinates in blocks of `block`,
each a `coords` range of these functions.

With `ri = ctx` (or a vector of that one context; an empty one is `nothing`) it also holds the scratch of the density-fitted `fock_derivative!` on `ctx`, which
is checked against `memory_limit_bytes` on its own. With `nworkers = w > 1` the engine form of
`fock_derivative!` runs on `w` chunks, chunks `1` to `w − 1` on worker tasks the constructor starts,
which keep their threads until `close(pws)`; a workspace serves one call at a time.

Throws an `ArgumentError` for a shell with `l > 5`, a shell whose atom is not an atom of `mol`,
`nworkers < 1`, `nworkers` above `Threads.nthreads(:default)`, a `memory_limit_bytes` below the
bytes of one coordinate or of the density-fitted scratch, and a context that is not in core, and a
`DimensionMismatch` for a context of another basis size.
"""
mutable struct PerturbedWorkspace{T <: AbstractFloat, R <: _RIFockScratch{T}}
    const natom::Int
    const nao::Int
    const nworkers::Int
    const block::Int
    const ws1::OneElectronWorkspace{_Taylor31{T}, typeof(boys!)}
    const dblocks::NTuple{3, Matrix{_Taylor31{T}}}
    const scale::Vector{T}
    const pmax::Matrix{T}
    const dens::Array{T, 3}
    const fscratch::Vector{_FockScratch{T}}
    const workers::Union{Nothing, ChunkWorkers{_FockJob{T}}}
    const ri::Vector{R}         # one element with a fitting context, else none
    @atomic busy::Bool
    PerturbedWorkspace{T, R}(natom, nao, nworkers, block, ws1, dblocks, scale, pmax, dens, fscratch, workers, ri, busy) where {T, R} =
        new{T, R}(natom, nao, nworkers, block, ws1, dblocks, scale, pmax, dens, fscratch, workers, ri, busy)
end

function PerturbedWorkspace(
        bs::BasisSet{T}, mol::Molecule; nworkers::Int = 1, memory_limit_bytes::Int = 2^31,
        ri::Union{Nothing, RIContext{T}, Vector{<:RIContext{T}}} = nothing,
    ) where {T <: AbstractFloat}
    lmax = _check_lmax(bs)
    natom = length(mol.atoms)
    top = _shell_top_atom(bs)
    top <= natom || throw(ArgumentError(@msg("integrals: a shell is on atom $(top), the molecule has $(natom) atoms")))
    nworkers >= 1 || throw(ArgumentError(@msg("integrals: nworkers must be ≥ 1, got $(nworkers)")))
    nao = bs.nao
    per = (7 + 3nworkers) * nao * nao * sizeof(T)
    per <= memory_limit_bytes || throw(
        ArgumentError(@msg("integrals: one coordinate needs $(per) bytes, above memory_limit_bytes = $(memory_limit_bytes)"))
    )
    nworkers > 1 && _check_nworkers(nworkers)
    block = min(3natom, memory_limit_bytes ÷ per)
    S = _Taylor31{T}
    W = OneElectronWorkspace{S, typeof(boys!)}
    ws1 = _one_scratch(W, lmax, boys!, 1, 0, W[], Matrix{S}[], nothing)
    n = ncart(lmax)
    dblocks = (zeros(S, n, n), zeros(S, n, n), zeros(S, n, n))
    scale = T[]
    for l in 0:lmax, c in 1:ncart(l)
        lx, ly, lz = cartesian_component(l, c)
        push!(scale, primitive_norm(one(T), lx, ly, lz) / primitive_norm(one(T), l, 0, 0))
    end
    nsh = length(bs.shells)
    fscratch = [_FockScratch{T}(bs, block) for _ in 1:nworkers]
    workers = nworkers > 1 ? ChunkWorkers{_FockJob{T}}(nworkers) : nothing
    rs = [_ri_fock_scratch(ctx, bs, memory_limit_bytes) for ctx in _fitting_contexts(T, ri)]
    return PerturbedWorkspace{T, eltype(rs)}(
        natom, nao, nworkers, block, ws1, dblocks, scale, zeros(T, nsh, nsh), zeros(T, nao, nao, 3), fscratch, workers, rs, false
    )
end

function _acquire_perturbed!(ws::PerturbedWorkspace)
    (@atomicswap ws.busy = true) &&
        throw(ArgumentError("integrals: the PerturbedWorkspace is in use by another call; a workspace serves one call at a time"))
    return nothing
end

_release_perturbed!(ws::PerturbedWorkspace) = (@atomic ws.busy = false; nothing)

"""
    close(ws::PerturbedWorkspace) -> nothing

Stop the worker tasks of a threaded `PerturbedWorkspace` and free their threads; every later
`fock_derivative!` on `ws` throws an `ArgumentError` from the worker pool. Closing a closed or a
serial workspace does nothing. Throws an `ArgumentError` while a call runs on `ws`.
"""
function Base.close(ws::PerturbedWorkspace)
    _acquire_perturbed!(ws)
    try
        workers = ws.workers
        isnothing(workers) || close(workers)
    finally
        _release_perturbed!(ws)
    end
    return nothing
end


# The largest atom index of the shells of `bs`.
function _shell_top_atom(bs::BasisSet)
    top = 0
    for s in bs.shells
        top = max(top, s.atom)
    end
    return top
end

# Throws unless `bs` and `mol` are those of the workspace and `coords` is within `1:3N`.
function _check_perturbed(pws::PerturbedWorkspace, bs::BasisSet, mol::Union{Nothing, Molecule}, coords::UnitRange{Int})
    bs.nao == pws.nao ||
        throw(DimensionMismatch(@msg("integrals: the PerturbedWorkspace holds $(pws.nao) functions, the basis has $(bs.nao)")))
    for s in bs.shells
        s.l <= pws.ws1.lmax ||
            throw(ArgumentError(@msg("integrals: the workspace holds l ≤ $(pws.ws1.lmax), the basis has a shell with l = $(s.l)")))
        s.atom <= pws.natom ||
            throw(ArgumentError(@msg("integrals: a shell is on atom $(s.atom), the workspace has $(pws.natom) atoms")))
    end
    isnothing(mol) || length(mol.atoms) == pws.natom ||
        throw(ArgumentError(@msg("integrals: the molecule has $(length(mol.atoms)) atoms, the workspace $(pws.natom)")))
    n = 3pws.natom
    (isempty(coords) || (first(coords) >= 1 && last(coords) <= n)) ||
        throw(ArgumentError(@msg("integrals: coords $(first(coords)):$(last(coords)) are not within 1:$(n)")))
    return nothing
end

# Throws unless `X` has the trailing sizes `(nao, nao, ncoord)` after `lead` leading dimensions.
function _check_stack(X::AbstractArray, name::String, lead::Tuple, nao::Int, ncoord::Int)
    want = (lead..., nao, nao, ncoord)
    size(X) == want ||
        throw(DimensionMismatch(@msg("integrals: $(name) is $(string(size(X))), the coordinates need $(string(want))")))
    return nothing
end

# The atoms whose coordinates meet `coords`.
_coord_atoms(coords::UnitRange{Int}) = isempty(coords) ? (1:0) : (cld(first(coords), 3):cld(last(coords), 3))

# Adds the first derivatives of the block of shells `(sa, sb)` in `ws.block` along the coordinates
# `3(atom − 1) + k` within `coords`, times the component scales, to the slices of `X` (indexed
# through its axes, slice `x − first(coords) + 1` for coordinate `x`) and their mirrors; within a
# diagonal block only the entries with row ≥ column are read.
function _add_first!(X::AbstractArray{<:Any, 3}, pws::PerturbedWorkspace{T}, sa, sb, same::Bool, atom::Int, coords::UnitRange{Int}) where {T}
    ws = pws.ws1
    ca, cb = _comp_offset(sa.l), _comp_offset(sb.l)
    o1, o2 = firstindex(X, 1) - 1, firstindex(X, 2) - 1
    o3 = firstindex(X, 3) - first(coords)
    for k in 1:3
        x = 3(atom - 1) + k
        x in coords || continue
        for ib in 1:ncart(sb.l), ia in 1:ncart(sa.l)
            same && ia < ib && continue
            μ = sa.ao_offset + ia
            ν = sb.ao_offset + ib
            d = pws.scale[ca + ia] * pws.scale[cb + ib] * _first(ws.block[ia, ib], k)
            X[o1 + μ, o2 + ν, o3 + x] += d
            μ == ν || (X[o1 + ν, o2 + μ, o3 + x] += d)
        end
    end
    return X
end

# One primitive pair of `∂V/∂R_atom` on first-order Taylor centers `A` and `B`: every nucleus and
# point charge when `all`, the nucleus of `atom` seeded when `op`; without `all`, the nucleus of
# `atom` alone (the shells do not move and no other center does, so only its term has a derivative).
function _nuclear_first_kernel!(
        ws::OneElectronWorkspace{S}, sa, sb, α::S, β::S, p::S, Kab::S, AB, A, B, mol::Molecule, atom::Int, op::Bool, all::Bool
    ) where {S}
    la, lb = sa.l, sb.l
    L = la + lb
    nL = _hermite_level(L + 1)
    P = (α * A + β * B) / p
    W = ws.W
    for k in 1:nL
        W[k] = zero(S)
    end
    if all
        for (n, a) in enumerate(mol.atoms)
            (a.ghost || a.Z <= 0) && continue
            _add_center!(ws, L, nL, p, P, _seed(S, SVector{3, Float64}(a.position), (op && n == atom) ? 0 : -1), S(a.Z))
        end
        for c in mol.point_charges
            _add_center!(ws, L, nL, p, P, _seed(S, SVector{3, Float64}(c.position), -1), S(c.charge))
        end
    else
        a = mol.atoms[atom]
        _add_center!(ws, L, nL, p, P, _seed(S, SVector{3, Float64}(a.position), 0), S(a.Z))
    end
    return _contract_W!(ws, la, lb, α, β, p, Kab, AB)
end

"""
    perturbed_one_electron!(Sx::AbstractArray{T,3}, hx::AbstractArray{T,3}, pws::PerturbedWorkspace{T},
                            bs::BasisSet{T}, mol::Molecule; coords::UnitRange{Int} = 1:3N) -> (Sx, hx)

Overwrite `Sx[:, :, j]` and `hx[:, :, j]` with `∂S/∂X_x` and `∂h/∂X_x` for the coordinate
`x = coords[j]` (`3(a − 1) + k`, axis `k` of atom `a` of `mol`), with `S` the overlap and
`h = T + V` the core Hamiltonian of `bs`, and return them. The basis functions move with their
atoms, and so do the nuclei of the nuclear attraction (the Hellmann–Feynman operator term; a ghost
or an atom with `Z ≤ 0` has none); point charges stay. Both arrays are `nao × nao × length(coords)`,
indexed through their axes, and each slice is exactly symmetric.

For each atom of `coords` the kernels of [`overlap!`](@ref), [`kinetic!`](@ref) and
[`nuclear_attraction!`](@ref) run on first-order Taylor numbers (PureTaylor) in the atom's three
coordinates: the overlap and kinetic energy over the shell pairs with exactly one shell on the atom
(a pair on one atom does not change when it moves), the nuclear attraction over the pairs with a
shell on the atom, with every center, and over the other pairs with the atom's nucleus alone.

Throws a `DimensionMismatch` for an array of another size or a basis set of another `nao` than the
workspace's, and an `ArgumentError` for a shell above the workspace's `lmax` or on an atom outside
it, a molecule with another number of atoms, and `coords` outside `1:3N`.
"""
function perturbed_one_electron!(
        Sx::AbstractArray{<:Any, 3}, hx::AbstractArray{<:Any, 3}, pws::PerturbedWorkspace{T}, bs::BasisSet{T}, mol::Molecule;
        coords::UnitRange{Int} = 1:(3pws.natom),
    ) where {T <: AbstractFloat}
    _check_perturbed(pws, bs, mol, coords)
    _check_stack(Sx, "Sx", (), bs.nao, length(coords))
    _check_stack(hx, "hx", (), bs.nao, length(coords))
    _acquire_perturbed!(pws)
    try
        _perturbed_one!(Sx, hx, pws, bs, mol, coords)
    finally
        _release_perturbed!(pws)
    end
    return Sx, hx
end

function _perturbed_one!(Sx::AbstractArray, hx::AbstractArray, pws::PerturbedWorkspace{T}, bs::BasisSet{T}, mol::Molecule, coords::UnitRange{Int}) where {T}
    fill!(Sx, zero(eltype(Sx)))
    fill!(hx, zero(eltype(hx)))
    ws = pws.ws1
    S = _Taylor31{T}
    shells = bs.shells
    for atom in _coord_atoms(coords)
        op = _has_operator(mol, atom, true)
        for (i, j) in shell_pairs(bs)
            sa, sb = shells[i], shells[j]
            ona, onb = sa.atom == atom, sb.atom == atom
            (ona || onb || op) || continue
            A = _seed(S, sa.center, ona ? 0 : -1)
            B = _seed(S, sb.center, onb ? 0 : -1)
            na, nb = ncart(sa.l), ncart(sb.l)
            if ona != onb
                fill!(view(ws.block, 1:na, 1:nb), zero(S))
                _taylor_pairs!(_overlap_kernel!, ws, sa, sb, A, B)
                _add_first!(Sx, pws, sa, sb, i == j, atom, coords)
                fill!(view(ws.block, 1:na, 1:nb), zero(S))
                _taylor_pairs!(_kinetic_kernel!, ws, sa, sb, A, B)
                _add_first!(hx, pws, sa, sb, i == j, atom, coords)
            end
            fill!(view(ws.block, 1:na, 1:nb), zero(S))
            _taylor_pairs!(_nuclear_first_kernel!, ws, sa, sb, A, B, A, B, mol, atom, op, ona || onb)
            _add_first!(hx, pws, sa, sb, i == j, atom, coords)
        end
    end
    return nothing
end

"""
    dipole_derivative!(Dx::AbstractArray{T,4}, pws::PerturbedWorkspace{T}, bs::BasisSet{T};
                       origin::SVector{3} = zero(SVector{3,T}), coords::UnitRange{Int} = 1:3N) -> Dx

Overwrite `Dx[k, :, :, j]` with `∂D_k/∂X_x`, the derivative of the dipole matrix
`D_k[μ,ν] = ⟨μ|r_k − origin_k|ν⟩` of [`dipole`](@ref) along the coordinate `x = coords[j]`, and
return `Dx` (`3 × nao × nao × length(coords)`, indexed through its axes; each slice exactly
symmetric). The basis functions move with their atoms and `origin` (bohr, converted to
`SVector{3,T}`) stays. For each atom of `coords`, the dipole kernel runs on first-order Taylor
numbers (PureTaylor) in the atom's three coordinates over the shell pairs with a shell on the atom;
each pair is computed once and mirrored.

Throws as [`perturbed_one_electron!`](@ref) does.
"""
function dipole_derivative!(
        Dx::AbstractArray{<:Any, 4}, pws::PerturbedWorkspace{T}, bs::BasisSet{T};
        origin::SVector{3} = zero(SVector{3, T}), coords::UnitRange{Int} = 1:(3pws.natom),
    ) where {T <: AbstractFloat}
    _check_perturbed(pws, bs, nothing, coords)
    _check_stack(Dx, "Dx", (3,), bs.nao, length(coords))
    _acquire_perturbed!(pws)
    try
        _dipole_first!(Dx, pws, bs, SVector{3, T}(origin), coords)
    finally
        _release_perturbed!(pws)
    end
    return Dx
end

function _dipole_first!(Dx::AbstractArray, pws::PerturbedWorkspace{T}, bs::BasisSet{T}, origin::SVector{3, T}, coords::UnitRange{Int}) where {T}
    fill!(Dx, zero(eltype(Dx)))
    ws = pws.ws1
    S = _Taylor31{T}
    O = SVector{3, S}(S(origin[1]), S(origin[2]), S(origin[3]))
    blocks = pws.dblocks
    shells = bs.shells
    for atom in _coord_atoms(coords)
        for (i, j) in shell_pairs(bs)
            sa, sb = shells[i], shells[j]
            ona, onb = sa.atom == atom, sb.atom == atom
            (ona || onb) || continue
            A = _seed(S, sa.center, ona ? 0 : -1)
            B = _seed(S, sb.center, onb ? 0 : -1)
            na, nb = ncart(sa.l), ncart(sb.l)
            foreach(M -> fill!(view(M, 1:na, 1:nb), zero(S)), blocks)
            # The kernel reads the ket center as `sb.center`, a constant; the origin it is given,
            # `O − (B − sb.center)`, makes its `B − O` the Taylor `B − O`.
            _taylor_pairs!(_dipole_kernel!, ws, sa, sb, A, B, blocks, O - (B - sb.center))
            _add_dipole_first!(Dx, pws, sa, sb, i == j, atom, coords)
        end
    end
    return nothing
end

# `_add_first!` for the three dipole blocks into `Dx[k, :, :, :]`.
function _add_dipole_first!(Dx::AbstractArray{<:Any, 4}, pws::PerturbedWorkspace{T}, sa, sb, same::Bool, atom::Int, coords::UnitRange{Int}) where {T}
    ca, cb = _comp_offset(sa.l), _comp_offset(sb.l)
    o0, o1, o2 = firstindex(Dx, 1) - 1, firstindex(Dx, 2) - 1, firstindex(Dx, 3) - 1
    o3 = firstindex(Dx, 4) - first(coords)
    for k in 1:3
        x = 3(atom - 1) + k
        x in coords || continue
        for c in 1:3
            M = pws.dblocks[c]
            for ib in 1:ncart(sb.l), ia in 1:ncart(sa.l)
                same && ia < ib && continue
                μ = sa.ao_offset + ia
                ν = sb.ao_offset + ib
                d = pws.scale[ca + ia] * pws.scale[cb + ib] * _first(M[ia, ib], k)
                Dx[o0 + c, o1 + μ, o2 + ν, o3 + x] += d
                μ == ν || (Dx[o0 + c, o1 + ν, o2 + μ, o3 + x] += d)
            end
        end
    end
    return Dx
end

"""
    fock_derivative!(Gx::NTuple{N,AbstractArray{T,3}}, pws::PerturbedWorkspace{T}, eng::MDEngine{T},
                     densities::NTuple{N,AbstractMatrix}; exx::Real, coulomb::Real = 1,
                     coords::UnitRange{Int} = 1:3N) -> Gx

Overwrite `Gx[s][:, :, j]` with `∂G_s/∂X_x` at fixed densities, for the coordinate `x = coords[j]`,
and return `Gx`: the derivative of the two-electron part of the Fock matrix whose energy is that of
[`eri_gradient_contract!`](@ref),

    G = coulomb · J[P] − exx/2 · K[P]                 (N = 1, P the total density)
    G_s = coulomb · J[P¹ + P²] − exx · K[P^s]           (N = 2, spins s = 1, 2)

with `J` and `K` as [`jk!`](@ref) defines them, so that `½ Σ_s Σ_μν P^s_μν ∂G_s/∂X_x` is the
derivative of that energy. Each density is read from its lower triangle; each `Gx[s]` is
`nao × nao × length(coords)`, indexed through its axes, and each slice is exactly symmetric.

The shell quartets are visited, weighted and screened as `eri_gradient_contract!` visits, weights
and screens them, and a quartet is skipped when none of its atoms has a coordinate in `coords`.
Each kept quartet is evaluated by [`eri_shell_quartet!`](@ref)'s kernel on first-order PureTaylor
shell centers: of the `k` distinct atoms of its shells, in the order of the shells, the last is
fixed and the others move, in `3(k − 1)` variables; the quartet is invariant under a translation of
all of them, so the derivative along the fixed atom is minus the sum of the others. Each integral
`(μν|λσ)` of weight `w` and derivative `g` adds, along each coordinate, `2 w g P_λσ` and
`2 w g P_μν` to `J_μν` and `J_λσ` and `w g P_νσ`, `w g P_μσ`, `w g P_νλ`, `w g P_μλ` to `K_μλ`,
`K_νλ`, `K_μσ`, `K_νσ` of an accumulator `A`, and the matrices are `A + Aᵀ`, as
[`jk_response!`](@ref) contracts. With a threaded workspace the bra shell pairs are split into
chunks as [`jk!`](@ref) splits them and the accumulators summed in chunk order, so results are `==`
across calls; a threaded call takes an engine with the default Boys function.

Throws an `ArgumentError` for other than one or two densities, a `coords` longer than the
workspace's `block` or outside `1:3N`, a shell on an atom outside the workspace or above its
`lmax`, a threaded workspace given an engine with another Boys function, and while another call
runs on `pws`, and a `DimensionMismatch` for a density that is not `nao × nao` or a `Gx[s]` of
another size.
"""
function fock_derivative!(
        Gx::NTuple{N, AbstractArray{<:Any, 3}}, pws::PerturbedWorkspace{T}, eng::MDEngine{T}, densities::NTuple{N, AbstractMatrix};
        exx::Real, coulomb::Real = 1, coords::UnitRange{Int} = 1:(3pws.natom),
    ) where {T <: AbstractFloat, N}
    1 <= N <= 2 || throw(ArgumentError(@msg("integrals: fock_derivative! takes one or two densities, got $(N)")))
    bs = eng.basis
    _check_perturbed(pws, bs, nothing, coords)
    length(coords) <= pws.block ||
        throw(ArgumentError(@msg("integrals: $(length(coords)) coordinates, above the block of $(pws.block) of the PerturbedWorkspace")))
    _check_sizes(densities, "density", bs.nao, 1)
    for G in Gx
        _check_stack(G, "Gx", (), bs.nao, length(coords))
    end
    _acquire_perturbed!(pws)
    try
        dens = pws.dens
        _copy_spin_lower!(dens, densities)
        pm = _density_max!(pws.pmax, bs.shells, densities)
        w = pws.nworkers
        if w == 1
            _fock_chunk!(pws.fscratch[1], eng, dens, pm, N, coords, 1, 1)
        else
            job = _FockJob{T}(_default_boys(eng), pws.fscratch, dens, pm, N, coords, w)
            run_chunks!(pws.workers::ChunkWorkers{_FockJob{T}}, job, 1, w)
        end
        nb = length(coords)
        cj = T(coulomb)
        cx = N == 1 ? T(exx) / 2 : T(exx)
        for s in 1:N
            _fock_out!(Gx[s], pws.fscratch, s, nb, w, cj, cx)
        end
    finally
        _release_perturbed!(pws)
    end
    return Gx
end

_default_boys(eng::MDEngine{T, typeof(boys!)}) where {T <: Real} = eng
_default_boys(::MDEngine) =
    throw(ArgumentError("integrals: a threaded PerturbedWorkspace takes an engine with the default Boys function"))

# `dens[:, :, s]` the full symmetric matrix of the lower triangle of density `s`, `dens[:, :, 3]`
# their sum.
function _copy_spin_lower!(dens::Array{T, 3}, Ps::Tuple) where {T}
    n = size(dens, 1)
    for ν in 1:n, μ in 1:n
        t = zero(T)
        for s in eachindex(Ps)
            v = T(_lower(Ps[s], μ, ν))
            dens[μ, ν, s] = v
            t += v
        end
        dens[μ, ν, 3] = t
    end
    return dens
end

# `G[μ, ν, j] = cj (A_J + A_Jᵀ) − cx (A_K + A_Kᵀ)` of spin `s`, the accumulators summed over the
# workers in order.
function _fock_out!(G::AbstractArray, scratch::Vector{_FockScratch{T}}, s::Int, nb::Int, w::Int, cj::T, cx::T) where {T}
    o1, o2, o3 = firstindex(G, 1) - 1, firstindex(G, 2) - 1, firstindex(G, 3) - 1
    n = size(G, 1)
    for ν in 1:n, μ in 1:n, x in 1:nb
        j = zero(T)
        k = zero(T)
        for c in 1:w
            f = scratch[c]
            AK = s == 1 ? f.AK1 : f.AK2
            j += f.AJ[x, μ, ν] + f.AJ[x, ν, μ]
            k += AK[x, μ, ν] + AK[x, ν, μ]
        end
        G[o1 + μ, o2 + ν, o3 + x] = cj * j - cx * k
    end
    return G
end

chunk!(job::_FockJob, phase::Int, c::Int) =
    _fock_chunk!(job.scratch[c], job.eng, job.dens, job.pmax, job.ndens, job.coords, c, job.nworkers)

# The quartet loop of `fock_derivative!` over the bra pairs of chunk `chunk` of `w` into the
# accumulators of `f`.
function _fock_chunk!(
        f::_FockScratch{T}, eng::MDEngine{T}, dens::Array{T, 3}, pm::Matrix{T}, nd::Int, coords::UnitRange{Int}, chunk::Int, w::Int
    ) where {T}
    nb = length(coords)
    _zero_rows!(f.AJ, nb)
    _zero_rows!(f.AK1, nb)
    nd == 2 && _zero_rows!(f.AK2, nb)
    shells = eng.basis.shells
    Q = eng.pairs.Q
    th = eng.thresholds
    th3, th6, th9 = _thresholds(_Taylor31{T}, th), _thresholds(_Taylor61{T}, th), _thresholds(_Taylor91{T}, th)
    atoms = _coord_atoms(coords)
    half = inv(T(2))
    for a in eachindex(shells), b in 1:a
        mod(pair_index(a, b) - 1, w) + 1 == chunk || continue
        Qab = Q[a, b]
        for c in 1:a, d in 1:(c == a ? b : c)
            q = Qab * Q[c, d]
            q < th.schwarz && continue
            q * _pmax(_JKScreen(), pm, a, b, c, d) < th.density && continue
            mv, k = _distinct((shells[a].atom, shells[b].atom, shells[c].atom, shells[d].atom))
            k == 1 && continue
            (mv[1] in atoms || mv[2] in atoms || mv[3] in atoms || mv[4] in atoms) || continue
            wt = one(T)
            a == b && (wt *= half)
            c == d && (wt *= half)
            (a == c && b == d) && (wt *= half)
            if k == 2
                _fock_quartet!(f, f.t3, th3, eng, dens, nd, coords, a, b, c, d, wt, mv, k)
            elseif k == 3
                _fock_quartet!(f, f.t6, th6, eng, dens, nd, coords, a, b, c, d, wt, mv, k)
            else
                _fock_quartet!(f, f.t9, th9, eng, dens, nd, coords, a, b, c, d, wt, mv, k)
            end
        end
    end
    return nothing
end

# The cuts of `th` in the element type `S`.
_thresholds(::Type{S}, th::IntegralThresholds) where {S} =
    IntegralThresholds{S}(S(th.schwarz), S(th.density), S(th.primitive), S(th.prefactor), S(th.exponent_cut))

# One kept quartet `(ab|cd)` of weight `wt` on Taylor centers in the coordinates of the moving atoms
# `mv[1:k − 1]`, its first derivatives contracted into the accumulators.
function _fock_quartet!(
        f::_FockScratch{T}, t::_TaylorPairs{S}, thS::IntegralThresholds{S}, eng::MDEngine{T}, dens::Array{T, 3}, nd::Int,
        coords::UnitRange{Int}, a::Int, b::Int, c::Int, d::Int, wt::T, mv::NTuple{4, Int}, k::Int
    ) where {T, S}
    shells = eng.basis.shells
    sa, sb, sc, sd = shells[a], shells[b], shells[c], shells[d]
    _fill_pair!(t, 1, sa, sb, _seed(S, sa.center, _offset(sa.atom, mv, k)), _seed(S, sb.center, _offset(sb.atom, mv, k)))
    _fill_pair!(t, 2, sc, sd, _seed(S, sc.center, _offset(sc.atom, mv, k)), _seed(S, sd.center, _offset(sd.atom, mv, k)))
    t.bra[1] = 0
    pd = t.pd
    la, lb, lc, ld = sa.l, sb.l, sc.l, sd.l
    bra, ket = _PairSide(pd, pd.prim_range[1], la, lb, false), _PairSide(pd, pd.prim_range[2], lc, ld, false)
    block = iszero(la + lb + lc + ld) ? _md_block_s!(t.eri, bra, ket, thS, eng.boys) : _md_block_general!(t.eri, bra, ket, thS, eng.boys)
    na, nb, nc, ndd = ncart(la), ncart(lb), ncart(lc), ncart(ld)
    cs = eng.pairs.comp_scale
    oa, ob, oc, od = sa.ao_offset, sb.ao_offset, sc.ao_offset, sd.ao_offset
    x0 = first(coords) - 1
    for l in 1:ndd, kk in 1:nc, j in 1:nb, i in 1:na
        μ, ν, λ, σ = oa + i, ob + j, oc + kk, od + l
        v = block[i + (j - 1) * na, kk + (l - 1) * nc] * (wt * ((cs[μ] * cs[ν]) * (cs[λ] * cs[σ])))
        g = _atom_derivs(v, k)
        for p in 1:k
            xa = 3(mv[p] - 1)
            gp = g[p]
            for e in 1:3
                x = xa + e
                x in coords || continue
                y = gp[e]
                iszero(y) && continue
                _fock_scatter!(f, dens, nd, x - x0, y, μ, ν, λ, σ)
            end
        end
    end
    return nothing
end

# The derivatives of `v` along the three coordinates of each of the `k` atoms of a quartet, the first
# `k − 1` from its first-order coefficients and the last minus their sum; zero past `k`.
@inline function _atom_derivs(v::Taylor{N}, k::Int) where {N}
    T = typeof(value(v))
    z = zero(SVector{3, T})
    g1 = N >= 3 && k > 1 ? SVector{3, T}(_d1(v, 1), _d1(v, 2), _d1(v, 3)) : z
    g2 = N >= 6 && k > 2 ? SVector{3, T}(_d1(v, 4), _d1(v, 5), _d1(v, 6)) : z
    g3 = N >= 9 && k > 3 ? SVector{3, T}(_d1(v, 7), _d1(v, 8), _d1(v, 9)) : z
    gk = -(g1 + g2 + g3)
    return (k == 1 ? gk : g1, k == 2 ? gk : g2, k == 3 ? gk : g3, k == 4 ? gk : z)
end

# The six terms of one integral derivative `y` along coordinate slot `x`.
@inline function _fock_scatter!(f::_FockScratch{T}, dens::Array{T, 3}, nd::Int, x::Int, y::T, μ::Int, ν::Int, λ::Int, σ::Int) where {T}
    y2 = y + y
    f.AJ[x, μ, ν] += y2 * dens[λ, σ, 3]
    f.AJ[x, λ, σ] += y2 * dens[μ, ν, 3]
    f.AK1[x, μ, λ] += y * dens[ν, σ, 1]
    f.AK1[x, ν, λ] += y * dens[μ, σ, 1]
    f.AK1[x, μ, σ] += y * dens[ν, λ, 1]
    f.AK1[x, ν, σ] += y * dens[μ, λ, 1]
    if nd == 2
        f.AK2[x, μ, λ] += y * dens[ν, σ, 2]
        f.AK2[x, ν, λ] += y * dens[μ, σ, 2]
        f.AK2[x, μ, σ] += y * dens[ν, λ, 2]
        f.AK2[x, ν, σ] += y * dens[μ, λ, 2]
    end
    return nothing
end

_fitting_contexts(::Type{T}, ::Nothing) where {T} = RIContext{T, MDEngine{T, typeof(boys!)}}[]
_fitting_contexts(::Type, ctx::RIContext) = [ctx]
_fitting_contexts(::Type, ctxs::Vector) = ctxs
function _ri_fock_scratch(ctx::RIContext{T}, bs::BasisSet{T}, memory_limit_bytes::Int) where {T}
    ctx.eng.basis.nao == bs.nao ||
        throw(DimensionMismatch(@msg("integrals: the RIContext has $(ctx.eng.basis.nao) functions, the basis has $(bs.nao)")))
    ctx.in_core || throw(ArgumentError("integrals: the density-fitted fock_derivative! needs an in-core RIContext"))
    bytes = widemul(_ri_fock_elements(bs.nao, ctx.aux.nao), sizeof(T))
    bytes <= memory_limit_bytes || throw(
        ArgumentError(@msg("integrals: the density-fitted scratch needs $(Int(bytes)) bytes, above memory_limit_bytes = $(memory_limit_bytes)"))
    )
    return _RIFockScratch(ctx)
end

"""
    fock_derivative!(Gx::NTuple{N,AbstractArray{T,3}}, pws::PerturbedWorkspace{T}, ctx::RIContext{T},
                     densities::NTuple{N,AbstractMatrix}; exx::Real, coulomb::Real = 1,
                     coords::UnitRange{Int} = 1:3N) -> Gx

The density-fitted form of `fock_derivative!`: `∂G_s/∂X_x` at fixed densities with the
density-fitted Coulomb matrix of [`ri_coulomb!`](@ref), `J_μν = Σ_A (μν|A) d_A` with `d = V⁺γ`,
`γ_A = Σ_λσ P_λσ (λσ|A)`, and exchange of [`ri_exchange_density!`](@ref),
`K_μν = Σ_AB Σ_λσ (μλ|A) V⁻_AB (B|νσ) P_λσ` with `V⁻ = Vinvhalf Vinvhalfᵀ`; `G` and the arrays as
for the engine form. The metric inverses are differentiated as inverses (`∂V⁺ = −V⁺ Vˣ V⁺`), as in
[`ri_three_center_gradient!`](@ref). With `Mˣ_A` the derivative of `(·|A)` and `Z_A = Σ_B V⁻_AB M_B`,

    Jˣ = Σ_A Mˣ_A d_A + Σ_A M_A eˣ_A,   eˣ = V⁺ (γˣ − Vˣ d),
    Kˣ = T + Tᵀ − Σ_{C,D} Vˣ_CD Z_C P Z_D,   T = Σ_A Mˣ_A P Z_A.

The first derivatives of `(μν|A)` and `(A|B)` along one atom's coordinates come from the kernels of
[`three_center!`](@ref) and [`two_center`](@ref) on first-order PureTaylor centers (the triples and
pairs with a shell on the atom); `T` is one matrix product over all `A`, so a coordinate costs
`O(naux nao³)`. The workspace must have been built with `ri = ctx`; its scratch is
`(4 np naux + 3 nao² naux + 4 naux²) sizeof(T)` bytes and more, `np = nao(nao + 1)/2`. Runs on the
calling task.

Throws as the engine form does, and an `ArgumentError` for a workspace built without this context.
"""
function fock_derivative!(
        Gx::NTuple{N, AbstractArray{<:Any, 3}}, pws::PerturbedWorkspace{T}, ctx::RIContext{T}, densities::NTuple{N, AbstractMatrix};
        exx::Real, coulomb::Real = 1, coords::UnitRange{Int} = 1:(3pws.natom),
    ) where {T <: AbstractFloat, N}
    1 <= N <= 2 || throw(ArgumentError(@msg("integrals: fock_derivative! takes one or two densities, got $(N)")))
    !isempty(pws.ri) && pws.ri[1].ctx === ctx || throw(ArgumentError("integrals: the PerturbedWorkspace was not built for this RIContext"))
    r = pws.ri[1]
    bs = ctx.eng.basis
    _check_perturbed(pws, bs, nothing, coords)
    _check_sizes(densities, "density", bs.nao, 1)
    for G in Gx
        _check_stack(G, "Gx", (), bs.nao, length(coords))
    end
    _acquire_perturbed!(pws)
    try
        for G in Gx
            fill!(G, zero(eltype(G)))
        end
        _copy_spin_lower!(pws.dens, densities)
        _ri_fock_setup!(r, pws.dens, N)
        cj = T(coulomb)
        cx = N == 1 ? T(exx) / 2 : T(exx)
        for atom in _coord_atoms(coords)
            _ri_atom_derivs!(r, atom)
            for k in 1:3
                x = 3(atom - 1) + k
                x in coords || continue
                _ri_fock_coordinate!(Gx, r, pws.dens, N, atom, k, x - first(coords) + 1, cj, cx)
            end
        end
    finally
        _release_perturbed!(pws)
    end
    return Gx
end

# The packed total density `pp` (off-diagonal entries doubled), `d = V⁺γ`, `V⁻`, `Z = B V⁻` and
# `W_s[:, A, :] = P^s Z_A`.
function _ri_fock_setup!(r::_RIFockScratch{T}, dens::Array{T, 3}, N::Int) where {T}
    ctx = r.ctx
    p = 0
    for μ in axes(dens, 1), ν in 1:μ
        p += 1
        v = dens[μ, ν, 3]
        r.pp[p] = μ == ν ? v : 2v
    end
    mul!(r.gam, transpose(ctx.B), r.pp)
    _apply_vplus!(r.d, r, r.gam)
    mul!(r.Vm, ctx.Vinvhalf, transpose(ctx.Vinvhalf))
    mul!(r.Zp, ctx.B, r.Vm)
    for s in 1:N, A in axes(r.Zp, 2)
        _unpack_column!(r.M, r.Zp, A)
        mul!(r.Tm, view(dens, :, :, s), r.M)
        W = r.W[s]
        for ν in axes(W, 3), λ in axes(W, 1)
            W[λ, A, ν] = r.Tm[λ, ν]
        end
    end
    return r
end

# `y = V⁺ g` through the eigenvectors of the metric and its inverted eigenvalues.
function _apply_vplus!(y::Vector{T}, r::_RIFockScratch{T}, g::Vector{T}) where {T}
    ctx = r.ctx
    mul!(r.t, transpose(ctx.metric_vectors), g)
    for k in eachindex(r.t, ctx.inv_metric)
        r.t[k] *= ctx.inv_metric[k]
    end
    mul!(y, ctx.metric_vectors, r.t)
    return y
end

# The derivatives of the three-center integrals into `r.dB` and of the metric into `r.dV` along the
# three coordinates of `atom`.
function _ri_atom_derivs!(r::_RIFockScratch{T}, atom::Int) where {T}
    ctx = r.ctx
    eng, aux = ctx.eng, ctx.aux
    shells = eng.basis.shells
    S = _Taylor31{T}
    t = r.t3
    th = t.th
    cs, xs = eng.pairs.comp_scale, ctx.eris[1].cscale
    fill!(r.dB, zero(T))
    for c in eachindex(aux.shells)
        sc = aux.shells[c]
        scS = r.ax[sc.atom == atom ? 2 : 1, c]
        co = _comp_offset(sc.l)
        for a in eachindex(shells), b in 1:a
            sa, sb = shells[a], shells[b]
            ona, onb = sa.atom == atom, sb.atom == atom
            (ona || onb || sc.atom == atom) || continue
            (ona && onb && sc.atom == atom) && continue
            _fill_pair!(t, 1, sa, sb, _seed(S, sa.center, ona ? 0 : -1), _seed(S, sb.center, onb ? 0 : -1))
            t.bra[1] = 0
            la, lb = sa.l, sb.l
            block = _md_block!(t.eri, _PairSide(t.pd, t.pd.prim_range[1], la, lb, false), _ShellSide(scS), th, eng.boys)
            na, nb = ncart(la), ncart(lb)
            for kk in 1:ncart(sc.l), j in 1:nb, i in 1:na
                μ, ν = sa.ao_offset + i, sb.ao_offset + j
                μ >= ν || continue
                v = block[i + (j - 1) * na, kk] * ((cs[μ] * cs[ν]) * xs[co + kk])
                p = pair_index(μ, ν)
                A = sc.ao_offset + kk
                for e in 1:3
                    r.dB[p, A, e] = _first(v, e)
                end
            end
        end
    end
    fill!(r.dV, zero(T))
    d2 = IntegralThresholds{T}()
    th2 = _thresholds(S, d2)
    for c in eachindex(aux.shells), d in eachindex(aux.shells)
        sc, sd = aux.shells[c], aux.shells[d]
        (sc.atom == atom && sd.atom != atom) || continue
        block = _md_block!(t.eri, _ShellSide(r.ax[2, c]), _ShellSide(r.ax[1, d]), th2, eng.boys)
        cc, cd = _comp_offset(sc.l), _comp_offset(sd.l)
        for j in 1:ncart(sd.l), i in 1:ncart(sc.l)
            v = block[i, j] * (xs[cc + i] * xs[cd + j])
            A, B = sc.ao_offset + i, sd.ao_offset + j
            for e in 1:3
                g = _first(v, e)
                r.dV[A, B, e] = g
                r.dV[B, A, e] = g
            end
        end
    end
    return r
end

# Adds `cj Jˣ − cx Kˣ[P^s]` of coordinate `k` of the current atom into slice `j` of each `Gx[s]`.
function _ri_fock_coordinate!(Gx::Tuple, r::_RIFockScratch{T}, dens::Array{T, 3}, N::Int, atom::Int, k::Int, j::Int, cj::T, cx::T) where {T}
    ctx = r.ctx
    dB = view(r.dB, :, :, k)
    dV = view(r.dV, :, :, k)
    nao = size(r.M, 1)
    naux = size(r.Zp, 2)
    if !iszero(cj)
        mul!(r.gam, transpose(dB), r.pp)
        mul!(r.gam, dV, r.d, -one(T), one(T))
        _apply_vplus!(r.e, r, r.gam)
        mul!(r.jp, dB, r.d)
        mul!(r.jp, ctx.B, r.e, one(T), one(T))
        _unpack!(r.M, r.jp)
        for s in 1:N
            _add_slice!(Gx[s], j, r.M, cj)
        end
    end
    iszero(cx) && return nothing
    Mx = r.Mx
    for A in 1:naux
        p = 0
        for μ in 1:nao, ν in 1:μ
            p += 1
            Mx[μ, ν, A] = dB[p, A]
            Mx[ν, μ, A] = dB[p, A]
        end
    end
    aux = ctx.aux
    for s in 1:N
        W = r.W[s]
        mul!(r.U, r.Mx2, r.W2[s])
        for ν in 1:nao, μ in 1:nao
            r.Tm[μ, ν] = r.U[μ, ν] + r.U[ν, μ]
        end
        for sh in aux.shells, kk in 1:ncart(sh.l)
            sh.atom == atom || continue
            C = sh.ao_offset + kk
            mul!(r.jp, r.Zp, view(dV, :, C))
            _unpack!(r.M, r.jp)
            WC = view(W, :, C, :)
            mul!(r.Tm, transpose(WC), r.M, -one(T), one(T))
            mul!(r.Tm, r.M, WC, -one(T), one(T))
        end
        # The two products of the metric term round differently; the mean makes the slice exactly
        # symmetric.
        for ν in 1:nao, μ in (ν + 1):nao
            t = (r.Tm[μ, ν] + r.Tm[ν, μ]) / 2
            r.Tm[μ, ν] = t
            r.Tm[ν, μ] = t
        end
        _add_slice!(Gx[s], j, r.Tm, -cx)
    end
    return nothing
end

# `G[:, :, j] += c M` through the axes of `G`.
function _add_slice!(G::AbstractArray, j::Int, M::Matrix{T}, c::T) where {T}
    o1, o2, o3 = firstindex(G, 1) - 1, firstindex(G, 2) - 1, firstindex(G, 3) - 1
    for ν in axes(M, 2), μ in axes(M, 1)
        G[o1 + μ, o2 + ν, o3 + j] += c * M[μ, ν]
    end
    return G
end
