# The Kohn–Sham builder: the Hartree–Fock builder's Coulomb and exchange matrices with the exchange
# scaled by the functional's exact-exchange fraction, plus the exchange-correlation energy and
# potential on a molecular grid.

"""
    KohnSham(spec::XCSpec, jk::AbstractJKPath; grid = grid_level_spec(1))

Kohn–Sham density functional theory with the functional of `spec` (from [`resolve_functional`](@ref
QuantumEngine.DFT.resolve_functional); `spec` with no functional is Hartree–Fock), its J and K formed
by the path `jk`, and the atomic grid `grid`: one `AtomicGridSpec`, or a dictionary from atomic
number to `AtomicGridSpec` with an entry for every element of the molecule. The method of [`fock_builder`](@ref) that returns a [`KSBuilder`](@ref).
"""
struct KohnSham{S <: XCSpec, J <: AbstractJKPath, G <: Union{AtomicGridSpec, AbstractDict{Int, AtomicGridSpec}}} <: AbstractMethod
    spec::S
    jk::J
    grid::G
    KohnSham{S, J, G}(spec, jk, grid) where {S, J, G} = new{S, J, G}(spec, jk, grid)
end

KohnSham(spec::XCSpec, jk::AbstractJKPath; grid = grid_level_spec(1)) = KohnSham{typeof(spec), typeof(jk), typeof(grid)}(spec, jk, grid)
_with_path(f::F, m::KohnSham) where {F} = KohnSham(m.spec, f(m.jk); m.grid)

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

# The registry words of the LDA, GGA and meta-GGA families, in the order of the slots of an
# `XCSumTerm`: every word the registry resolves that a Kohn–Sham run evaluates (a method without a
# functional has no slot).
_kohn_sham_words(available) = filter(v -> resolve_functional(v).family in (:lda, :gga, :mgga), available)
const KOHN_SHAM_WORDS = _kohn_sham_words(DFT.AVAILABLE)

_val_symbol(::Val{s}) where {s} = s

"""
    KohnShamWord(word::Int, jk::AbstractJKPath; grid = grid_level_spec(1))

Kohn–Sham with the functional of the registry word `KOHN_SHAM_WORDS[word]`, chosen by a value: every
word is one method type, so a run compiles once for all of them. Its builder is a [`KSBuilder`](@ref)
with an `XCSumTerm`, whose evaluation selects the word's functional at run time; the functional's
kernels are those of [`KohnSham`](@ref), which holds the functional in its type and is the reference
of the same energies. The grid and J/K path are those of `KohnSham`.
"""
struct KohnShamWord{J <: AbstractJKPath} <: AbstractMethod
    word::Int
    jk::J
    grid::AtomicGridSpec
    grids::Dict{Int, AtomicGridSpec}
    function KohnShamWord{J}(word, jk, grid, grids) where {J}
        1 <= word <= length(KOHN_SHAM_WORDS) ||
            throw(ArgumentError(@msg("scf: KohnShamWord needs a word index in 1:$(length(KOHN_SHAM_WORDS)), got $(word)")))
        return new{J}(word, jk, grid, grids)
    end
end

# `grid` is one `AtomicGridSpec` for every element, or a dictionary from atomic number to
# `AtomicGridSpec`; the method holds the first in `grid` and the second in `grids`, which is empty
# when `grid` applies to every element.
KohnShamWord(word::Integer, jk::AbstractJKPath; grid = grid_level_spec(1)) = _word_method(word, jk, grid)
_word_method(word, jk, grid::AtomicGridSpec) = KohnShamWord{typeof(jk)}(word, jk, grid, Dict{Int, AtomicGridSpec}())
function _word_method(word, jk, grids::AbstractDict)
    isempty(grids) && throw(ArgumentError("scf: KohnShamWord needs a grid dictionary with an entry for every element, got an empty one"))
    return KohnShamWord{typeof(jk)}(word, jk, grid_level_spec(1), Dict{Int, AtomicGridSpec}(grids))
end
function _with_path(f::F, m::KohnShamWord) where {F}
    jk = f(m.jk)
    return KohnShamWord{typeof(jk)}(m.word, jk, m.grid, m.grids)
end

# The exchange-correlation term of a `KohnShamWord`: one slot per word, each a vector of zero
# elements or, for the selected word, one workspace. The slots are one concrete tuple type per
# `T`, and the evaluation goes through the selected one.
struct XCSumTerm{T <: AbstractFloat, L <: Tuple}
    which::Int
    slots::L
    V::NTuple{2, Matrix{T}}
end

# The selected slot's workspace evaluated; the other slots are empty.
_xc_slot!(::Tuple{}, which::Int, k::Int, V, P, ::Val) = throw(ArgumentError("scf: no exchange-correlation slot $(which)"))
function _xc_slot!(slots::Tuple, which::Int, k::Int, V, P, nspin::Val)
    which == k && return _xc_ws!(first(slots)[1], V, P, nspin)
    return _xc_slot!(Base.tail(slots), which, k + 1, V, P, nspin)
end
_xc_ws!(ws, V::NTuple{2, Matrix{T}}, P::NTuple{2, Matrix{T}}, ::Val{1}) where {T} = xc_energy_potential!(V[1], ws, P[1])
_xc_ws!(ws, V::NTuple{2, Matrix{T}}, P::NTuple{2, Matrix{T}}, ::Val{2}) where {T} = xc_energy_potential!(V[1], V[2], ws, P[1], P[2])

_xc!(t::XCSumTerm{T}, P::NTuple{2, Matrix{T}}, nspin::Val) where {T} = _xc_slot!(t.slots, t.which, 1, t.V, P, nspin)

function _add_xc!(F::Matrix{T}, t::XCSumTerm{T}, σ::Int) where {T}
    V = t.V[σ]
    for j in axes(F, 2), i in j:size(F, 1)
        F[i, j] += V[i, j]
    end
    return nothing
end

_xc_shares_memory(A::AbstractMatrix, t::XCSumTerm) = Base.mightalias(A, t.V[1]) || Base.mightalias(A, t.V[2])

# The pool of the one workspace the term holds, none for the empty slots.
_slots_close(slots::Tuple{}) = nothing
function _slots_close(slots::Tuple)
    foreach(close, first(slots))
    return _slots_close(Base.tail(slots))
end
_slots_park(slots::Tuple{}) = nothing
function _slots_park(slots::Tuple)
    foreach(park!, first(slots))
    return _slots_park(Base.tail(slots))
end
_slots_unpark(slots::Tuple{}) = nothing
function _slots_unpark(slots::Tuple)
    foreach(unpark!, first(slots))
    return _slots_unpark(Base.tail(slots))
end

_close_xc(t::XCSumTerm) = _slots_close(t.slots)
_park_xc(t::XCSumTerm) = _slots_park(t.slots)
_unpark_xc(t::XCSumTerm) = _slots_unpark(t.slots)

# The workspaces of the slots: one for the selected word on `grid`, none elsewhere.
_word_slots(::Tuple{}, which::Int, k::Int, grid, bs, w::Int, ::Type{T}, backend, limit::Int) where {T} = ()
function _word_slots(words::Tuple, which::Int, k::Int, grid, bs, w::Int, ::Type{T}, backend::D, limit::Int) where {T, D}
    spec = resolve_functional(first(words), T)
    here = [XCWorkspace{T}(spec, grid, bs; nworkers = w, backend, device_memory_limit_bytes = limit) for _ in 1:(which == k ? 1 : 0)]
    return (here, _word_slots(Base.tail(words), which, k + 1, grid, bs, w, T, backend, limit)...)
end

# The exact-exchange fraction of the selected word.
_word_exchange(::Type{T}, ::Tuple{}, which::Int, k::Int) where {T} = throw(ArgumentError("scf: no Kohn–Sham word $(which)"))
function _word_exchange(::Type{T}, words::Tuple, which::Int, k::Int) where {T}
    which == k && return T(exx(resolve_functional(first(words), T)))
    return _word_exchange(T, Base.tail(words), which, k + 1)
end

# The PT2 fractions `(c_os, c_ss)` and the name of the selected word.
_word_pt2(::Tuple{}, which::Int, k::Int) = throw(ArgumentError("scf: no Kohn–Sham word $(which)"))
function _word_pt2(words::Tuple, which::Int, k::Int)
    which == k && return map(Float64, pt2(resolve_functional(first(words), Float64)))
    return _word_pt2(Base.tail(words), which, k + 1)
end
_word_name(::Tuple{}, which::Int, k::Int) = throw(ArgumentError("scf: no Kohn–Sham word $(which)"))
_word_name(words::Tuple, which::Int, k::Int) = which == k ? _val_symbol(first(words)) : _word_name(Base.tail(words), which, k + 1)

"""
    KSBuilder{T<:AbstractFloat,B,X} <: AbstractFockBuilder{T}

The Kohn–Sham builder: the Hartree–Fock builder `hf` (an [`HFBuilder`](@ref)),
the exchange-correlation term `xc` (an `XCTerm`, or `nothing` for Hartree–Fock) and the exact-exchange
fraction `ax`. [`fock_builder`](@ref) makes one and `close` stops its pools.
"""
struct KSBuilder{T <: AbstractFloat, B <: HFBuilder{T}, X} <: AbstractFockBuilder{T}
    hf::B
    xc::X
    ax::T
    KSBuilder{T, B, X}(hf, xc, ax) where {T, B, X} = new{T, B, X}(hf, xc, ax)
end

# The worker counts of the exchange-correlation pool and the pool of J and K: the two pools keep
# `nworkers - 1` threads together, as the pools of a density-fitted builder with a direct context do.
function _ks_workers(nworkers::Int)
    w_xc = cld(nworkers + 1, 2)
    return w_xc, nworkers + 1 - w_xc
end

# The checks of a Kohn–Sham configuration that need neither the grid nor `S` and `H`.
function _check_builder(m::Union{KohnSham, KohnShamWord}, bs::BasisSet, nworkers::Int, memory_limit_bytes::Int, max_occupied::Int)
    _check_nworkers(nworkers)
    w_xc, w_jk = _ks_workers(nworkers)
    _check_builder(HartreeFock(m.jk), bs, w_jk, memory_limit_bytes, max_occupied)
    w_xc > 1 && _check_threads(w_xc - 1; extra = w_jk - 1)
    return nothing
end

"""
    fock_builder(m::KohnSham, ref, bs::BasisSet{T}, mol, S, H; nworkers::Int, memory_limit_bytes::Int,
                 max_occupied::Int = nalpha(mol), boys = boys!, boys_eri = boys, backend = nothing,
                 offload_jk::Bool = true, device_memory_limit_bytes::Int = 2^31) -> KSBuilder{T}

The Kohn–Sham builder of `bs`: the molecular grid of `m.grid`, the Hartree–Fock builder of
`HartreeFock(m.jk)` and, unless `m.spec` has no functional, an `XCWorkspace` on the grid. The
`nworkers` are split between the pool of the exchange-correlation term and the pool of J and K so
that together they keep `nworkers - 1` threads. The density fit is set up before the pools start, on all `nworkers`. `max_occupied` is read by the `RIJK` and `RIK` paths.

With a KernelAbstractions `backend` that device forms the exchange-correlation potential ([`XCWorkspace`](@ref QuantumEngine.DFT.XCWorkspace)) and, with
`offload_jk`, the density-fitted matrices ([`fock_builder`](@ref) of `HartreeFock`). Each of the two keeps one more thread and at most
`device_memory_limit_bytes` on the device until `close`.

Every check that needs no pool (`_check_builder`, which `SCFState` also runs before it computes `S` or
`H`) runs first, then the grid is built, then the Hartree–Fock builder, and the `XCWorkspace` last;
the builder of J and K is closed when the workspace throws. Throws the errors of `_check_builder` and
of the Hartree–Fock builder, and an `ArgumentError` when `m.grid` is a dictionary with no entry for an
element of `mol`.
"""
function fock_builder(
        m::KohnSham, ref::AbstractReference, bs::BasisSet{T}, mol::Molecule, S::AbstractMatrix, H::AbstractMatrix;
        nworkers::Int, memory_limit_bytes::Int, max_occupied::Int = nalpha(mol), boys::F = boys!, boys_eri::G = boys,
        backend::D = nothing, offload_jk::Bool = true, device_memory_limit_bytes::Int = 2^31,
    ) where {T <: AbstractFloat, F, G, D}
    _check_builder(m, bs, nworkers, memory_limit_bytes, max_occupied)
    w_xc, w_jk = _ks_workers(nworkers)
    grid = _ks_grid(m.spec, m.grid, mol, bs, T, nworkers)
    hf = _hf_builder(JKPath{T}(m.jk), bs, S, H, w_jk, memory_limit_bytes, max_occupied, boys, boys_eri; setup_workers = nworkers, backend, offload_jk, device_memory_limit_bytes)
    xc = _ks_xc(m.spec, hf, grid, bs, w_xc, backend, device_memory_limit_bytes)
    return _ks_builder(hf, xc, _ks_exchange(T, m.spec))
end

"""
    fock_builder(m::KohnShamWord, ref, bs::BasisSet{T}, mol, S, H; nworkers::Int, memory_limit_bytes::Int,
                 max_occupied::Int = nalpha(mol), boys = boys!, boys_eri = boys, backend = nothing,
                 offload_jk::Bool = true, device_memory_limit_bytes::Int = 2^31) -> KSBuilder{T}

As [`fock_builder`](@ref) of [`KohnSham`](@ref), with an `XCSumTerm` whose selected slot is the
workspace of the word's functional. The builder of J and K is closed when the workspace throws.
"""
function fock_builder(
        m::KohnShamWord, ref::AbstractReference, bs::BasisSet{T}, mol::Molecule, S::AbstractMatrix, H::AbstractMatrix;
        nworkers::Int, memory_limit_bytes::Int, max_occupied::Int = nalpha(mol), boys::F = boys!, boys_eri::G = boys,
        backend::D = nothing, offload_jk::Bool = true, device_memory_limit_bytes::Int = 2^31,
    ) where {T <: AbstractFloat, F, G, D}
    _check_builder(m, bs, nworkers, memory_limit_bytes, max_occupied)
    w_xc, w_jk = _ks_workers(nworkers)
    grid = isempty(m.grids) ? build_grid(mol, bs, m.grid, T; nworkers) : build_grid(mol, bs, m.grids, T; nworkers)
    hf = _hf_builder(JKPath{T}(m.jk), bs, S, H, w_jk, memory_limit_bytes, max_occupied, boys, boys_eri; setup_workers = nworkers, backend, offload_jk, device_memory_limit_bytes)
    ax = _word_exchange(T, KOHN_SHAM_WORDS, m.word, 1)
    xc = _ks_sum_term(hf, grid, bs, m.word, w_xc, backend, device_memory_limit_bytes)
    return _ks_builder(hf, xc, ax)
end

function _ks_sum_term(hf::HFBuilder{T}, grid::MolecularGrid{T}, bs::BasisSet{T}, which::Int, w::Int, backend::D, limit::Int) where {T, D}
    try
        n = bs.nao
        slots = _word_slots(KOHN_SHAM_WORDS, which, 1, grid, bs, w, T, backend, limit)
        return XCSumTerm{T, typeof(slots)}(which, slots, (zeros(T, n, n), zeros(T, n, n)))
    catch err
        _close_after(hf, err)
        rethrow()
    end
end

# The builder from its parts. The parts are arguments so that a part of a union type (a workspace with and
# without a pool) selects a concrete method, and the type parameters are never computed at run time.
_ks_builder(hf::B, xc::X, ax::T) where {T, B <: HFBuilder{T}, X} = KSBuilder{T, B, X}(hf, xc, ax)

# The grid of a functional, none for Hartree–Fock.
_ks_grid(::XCSpec{Nothing}, spec, mol::Molecule, bs::BasisSet, ::Type{T}, nworkers::Int) where {T} = nothing
_ks_grid(::XCSpec, spec, mol::Molecule, bs::BasisSet, ::Type{T}, nworkers::Int) where {T} = build_grid(mol, bs, spec, T; nworkers)

_ks_exchange(::Type{T}, ::XCSpec{Nothing}) where {T} = one(T)
_ks_exchange(::Type{T}, spec::XCSpec) where {T} = T(exx(spec))

# The exchange-correlation term, built last: it may open a pool, so the builder of J and K is
# closed when it throws.
_ks_xc(::XCSpec{Nothing}, hf, ::Nothing, bs::BasisSet, w::Int, backend, limit::Int) = nothing
function _ks_xc(spec::XCSpec, hf::HFBuilder{T}, grid::MolecularGrid{T}, bs::BasisSet{T}, w::Int, backend::D, limit::Int) where {T, D}
    try
        n = bs.nao
        return XCTerm(XCWorkspace{T}(spec, grid, bs; nworkers = w, backend, device_memory_limit_bytes = limit), (zeros(T, n, n), zeros(T, n, n)))
    catch err
        _close_after(hf, err)
        rethrow()
    end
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

Idles the pool of the exchange-correlation term and that of the Hartree–Fock builder; a Fock
build throws until `unpark!(b)` releases them.
"""
function park!(b::KSBuilder)
    park!(b.hf)
    _park_xc(b.xc)
    return nothing
end

"""
    unpark!(b::KSBuilder) -> nothing

Releases the pools that `park!(b)` idled.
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
