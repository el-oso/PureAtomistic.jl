# The Kohn–Sham builder: the Hartree–Fock builder's Coulomb and exchange matrices with the exchange
# scaled by the functional's exact-exchange fraction, plus the exchange-correlation energy and
# potential on a molecular grid.

"""
    KohnSham(spec::XCSpec, jk::AbstractJKPath; grid = grid_level_spec(1))

Kohn–Sham density functional theory with the functional of `spec` (from [`resolve_functional`](@ref
QuantumEngine.DFT.resolve_functional); `spec` with no functional is Hartree–Fock), its J and K formed
by the path `jk`, and the atomic grid `grid`: one `AtomicGridSpec`, or a dictionary from atomic
number to `AtomicGridSpec` with an entry for every element of the molecule. The functional must be
of the LDA or GGA family. The method of [`fock_builder`](@ref) that returns a [`KSBuilder`](@ref).
"""
struct KohnSham{S <: XCSpec, J <: AbstractJKPath, G <: Union{AtomicGridSpec, AbstractDict{Int, AtomicGridSpec}}} <: AbstractMethod
    spec::S
    jk::J
    grid::G
    KohnSham{S, J, G}(spec, jk, grid) where {S, J, G} = new{S, J, G}(spec, jk, grid)
end

KohnSham(spec::XCSpec, jk::AbstractJKPath; grid = grid_level_spec(1)) = KohnSham{typeof(spec), typeof(jk), typeof(grid)}(spec, jk, grid)

# The exchange-correlation term of a builder: the workspace of the grid and the potential of each
# of up to two densities.
struct XCTerm{T <: AbstractFloat, W <: XCWorkspace{T}}
    ws::W
    V::NTuple{2, Matrix{T}}
end

_xc!(t::XCTerm{T}, P::NTuple{2, Matrix{T}}, ::Val{1}) where {T} = xc_energy_potential!(t.V[1], t.ws, P[1])
_xc!(t::XCTerm{T}, P::NTuple{2, Matrix{T}}, ::Val{2}) where {T} = xc_energy_potential!(t.V[1], t.V[2], t.ws, P[1], P[2])

# `F += V` of spin `σ` on the lower triangle.
function _add_xc!(F::Matrix{T}, t::XCTerm{T}, σ::Int) where {T}
    V = t.V[σ]
    for j in axes(F, 2), i in j:size(F, 1)
        F[i, j] += V[i, j]
    end
    return nothing
end

function _xc_shares_memory(A::AbstractMatrix, ::Nothing)
    return false
end
_xc_shares_memory(A::AbstractMatrix, t::XCTerm) = Base.mightalias(A, t.V[1]) || Base.mightalias(A, t.V[2])

_close_xc(t::XCTerm) = close(t.ws)
_close_xc(::Nothing) = nothing

_park_xc(t::XCTerm) = park!(t.ws)
_park_xc(::Nothing) = nothing

_unpark_xc(t::XCTerm) = unpark!(t.ws)
_unpark_xc(::Nothing) = nothing

"""
    KSBuilder{T<:AbstractFloat,B,X} <: AbstractFockBuilder{T}

The Kohn–Sham builder: the Hartree–Fock builder `hf` (an [`HFBuilder`](@ref) or [`RIBuilder`](@ref)),
the exchange-correlation term `xc` (an `XCTerm`, or `nothing` for Hartree–Fock) and the exact-exchange
fraction `ax`. [`fock_builder`](@ref) makes one and `close` stops its pools.
"""
struct KSBuilder{T <: AbstractFloat, B <: Union{HFBuilder{T}, RIBuilder{T}}, X} <: AbstractFockBuilder{T}
    hf::B
    xc::X
    ax::T
    KSBuilder{T, B, X}(hf, xc, ax) where {T, B, X} = new{T, B, X}(hf, xc, ax)
end

# The worker counts of the exchange-correlation pool and the pool of J and K: the two pools keep
# `nworkers - 1` threads together, as the pools of an RI builder do.
function _ks_workers(nworkers::Int)
    w_xc = cld(nworkers + 1, 2)
    return w_xc, nworkers + 1 - w_xc
end

# The checks of a Kohn–Sham configuration that need neither the grid nor `S` and `H`.
function _check_builder(m::KohnSham, bs::BasisSet, nworkers::Int, memory_limit_bytes::Int, max_occupied::Int)
    _check_nworkers(nworkers)
    if !(m.spec.family in (:none, :lda, :gga))
        throw(
            ArgumentError(
                @msg("scf: the exchange-correlation potential supports the families lda and gga, not $(m.spec.family) (method $(m.spec.name))")
            )
        )
    end
    w_xc, w_jk = _ks_workers(nworkers)
    _check_builder(HartreeFock(m.jk), bs, w_jk, memory_limit_bytes, max_occupied)
    w_xc > 1 && _check_threads(w_xc - 1; extra = w_jk - 1)
    return nothing
end

"""
    fock_builder(m::KohnSham, ref, bs::BasisSet{T}, mol, S, H; nworkers::Int, memory_limit_bytes::Int,
                 max_occupied::Int = nalpha(mol), boys = boys!, boys_eri = boys) -> KSBuilder{T}

The Kohn–Sham builder of `bs`: the molecular grid of `m.grid`, the Hartree–Fock builder of
`HartreeFock(m.jk)` and, unless `m.spec` has no functional, an `XCWorkspace` on the grid. The
`nworkers` are split between the pool of the exchange-correlation term and the pool of J and K so
that together they keep `nworkers - 1` threads. `max_occupied` is read by the `RIJK` and `RIK` paths.

Every check that needs no pool (`_check_builder`, which `SCFState` also runs before it computes `S` or
`H`) runs first, then the grid is built, then the Hartree–Fock builder, and the `XCWorkspace` last;
the builder of J and K is closed when the workspace throws. Throws the errors of `_check_builder` and
of the Hartree–Fock builder, and an `ArgumentError` when `m.grid` is a dictionary with no entry for an
element of `mol`.
"""
function fock_builder(
        m::KohnSham, ref::AbstractReference, bs::BasisSet{T}, mol::Molecule, S::AbstractMatrix, H::AbstractMatrix;
        nworkers::Int, memory_limit_bytes::Int, max_occupied::Int = nalpha(mol), boys::F = boys!, boys_eri::G = boys,
    ) where {T <: AbstractFloat, F, G}
    _check_builder(m, bs, nworkers, memory_limit_bytes, max_occupied)
    w_xc, w_jk = _ks_workers(nworkers)
    grid = _ks_grid(m.spec, m.grid, mol, bs, T, nworkers)
    hf = _hf_inner(m.jk, ref, bs, mol, S, H, w_jk, memory_limit_bytes, max_occupied, boys, boys_eri)
    xc = _ks_xc(m.spec, hf, grid, bs, w_xc)
    return _ks_builder(hf, xc, _ks_exchange(T, m.spec))
end

# The builder from its parts. The parts are arguments so that a part of a union type (a workspace with and
# without a pool) selects a concrete method, and the type parameters are never computed at run time.
_ks_builder(hf::B, xc::X, ax::T) where {T, B <: Union{HFBuilder{T}, RIBuilder{T}}, X} = KSBuilder{T, B, X}(hf, xc, ax)

# The grid of a functional, none for Hartree–Fock.
_ks_grid(::XCSpec{Nothing}, spec, mol::Molecule, bs::BasisSet, ::Type{T}, nworkers::Int) where {T} = nothing
_ks_grid(::XCSpec, spec, mol::Molecule, bs::BasisSet, ::Type{T}, nworkers::Int) where {T} = build_grid(mol, bs, spec, T; nworkers)

_ks_exchange(::Type{T}, ::XCSpec{Nothing}) where {T} = one(T)
_ks_exchange(::Type{T}, spec::XCSpec) where {T} = T(exx(spec))

# The exchange-correlation term, built last: it may open a pool, so the builder of J and K is
# closed when it throws.
_ks_xc(::XCSpec{Nothing}, hf, ::Nothing, bs::BasisSet, w::Int) = nothing
function _ks_xc(spec::XCSpec, hf::Union{HFBuilder{T}, RIBuilder{T}}, grid::MolecularGrid{T}, bs::BasisSet{T}, w::Int) where {T}
    try
        n = bs.nao
        return XCTerm(XCWorkspace{T}(spec, grid, bs; nworkers = w), (zeros(T, n, n), zeros(T, n, n)))
    catch err
        _close_after(hf, err)
        rethrow()
    end
end

_hf_inner(jk::Union{PackedJK, DirectJK, RIJ}, ref, bs, mol, S, H, nworkers, memory_limit_bytes, max_occupied, boys, boys_eri) =
    fock_builder(HartreeFock(jk), ref, bs, mol, S, H; nworkers, memory_limit_bytes, boys, boys_eri)
_hf_inner(jk::Union{RIJK, RIK}, ref, bs, mol, S, H, nworkers, memory_limit_bytes, max_occupied, boys, boys_eri) =
    fock_builder(HartreeFock(jk), ref, bs, mol, S, H; nworkers, memory_limit_bytes, max_occupied, boys, boys_eri)

function _state_builder(
        m::KohnSham, ref, bs::BasisSet, mol::Molecule, S, H, o::SCFOptions, boys::F, boys_eri::G, logger::Logger,
    ) where {F, G}
    return fock_builder(
        m, ref, bs, mol, S, H; nworkers = o.nworkers, memory_limit_bytes = o.memory_limit_bytes,
        max_occupied = _max_occupied(bs, mol, o), boys, boys_eri,
    )
end

"""
    close(b::KSBuilder) -> nothing

Stops the pool of the exchange-correlation term and those of the Hartree–Fock builder. Throws as
`close(::XCWorkspace)` and `close(b.hf)` do; both are closed even when the first throws; when both throw, the error of the exchange-correlation close propagates.
"""
function Base.close(b::KSBuilder)
    try
        close(b.hf)
    finally
        _close_xc(b.xc)
    end
    return nothing
end

"""
    park!(b::KSBuilder) -> nothing

Frees the threads of the pool of the exchange-correlation term and those of the Hartree–Fock
builder; a Fock build throws until `unpark!(b)` starts them again.
"""
function park!(b::KSBuilder)
    park!(b.hf)
    _park_xc(b.xc)
    return nothing
end

"""
    unpark!(b::KSBuilder) -> nothing

Starts the pools that `park!(b)` stopped; throws when their threads are no longer free.
"""
function unpark!(b::KSBuilder)
    unpark!(b.hf)
    _unpark_xc(b.xc)
    return nothing
end

"""
    exact_exchange(b::KSBuilder{T}) -> T

The fraction `a_x` of exact exchange of the functional (`one(T)` for Hartree–Fock); `a_x = 0` forms no K.
"""
exact_exchange(b::KSBuilder) = b.ax

on_iteration!(b::KSBuilder, F, S, iter::Int) = on_iteration!(b.hf, F, S, iter)

_densities(b::KSBuilder) = b.hf.P

"""
    fock!(F::NTuple{N,AbstractMatrix}, b::KSBuilder{T}, P::NTuple{N,AbstractMatrix},
          C::NTuple{N,AbstractMatrix}, occ::NTuple{N,AbstractVector}) -> EnergyComponents{T}

The Fock matrices of the densities `P` and the two-electron energy terms of a Kohn–Sham build, for
`N = 1` (restricted, `P` the total density) or `N = 2` (unrestricted, `P = (P_α, P_β)`). With
`a_x = exact_exchange(b)` and `V_xc` the exchange-correlation potential,
`F = H + J + V_xc − (a_x/2) K` for `N = 1` and `F_σ = H + J + V_xc^σ − a_x K_σ` for `N = 2`
([`fock!`](@ref) of the Hartree–Fock builders with the exchange scaled), on the lower triangle
and mirrored. The `exchange` field is the exact-exchange energy `−(a_x/4) tr(P, K)` (`N = 1`) or
`−(a_x/2) Σ_σ tr(P_σ, K_σ)` (`N = 2`) and `xc` is `E_xc`; K is not formed for `a_x = 0`. A builder with no
functional equals the Hartree–Fock builder. Throws as the Hartree–Fock `fock!` does, and an
`ArgumentError` when an `F` shares memory with a potential buffer. Allocates nothing.
"""
function fock!(
        F::NTuple{N, AbstractMatrix}, b::KSBuilder{T}, P::NTuple{N, AbstractMatrix}, C::NTuple{N, AbstractMatrix},
        occ::NTuple{N, AbstractVector},
    ) where {N, T}
    for σ in 1:N
        _xc_shares_memory(F[σ], b.xc) &&
            throw(ArgumentError("scf: fock! needs F that shares no memory with the builder or with the other F"))
    end
    return _fock!(F, b.hf, P, C, occ, b.ax, b.xc)
end
