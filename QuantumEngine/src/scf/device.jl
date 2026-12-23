# The method decorator that moves the work on the molecular grid and the density-fitted J and K of a run to a device, and
# what the run reports about it.

"""
    OnDevice(method::Union{HartreeFock, KohnSham, KohnShamWord}, backend; offload_jk::Bool = true, device_memory_limit_bytes::Int = 2^31)

`method` with the parts of its Fock build that a device can form on the KernelAbstractions `backend`, such as `ROCBackend()`: the
exchange-correlation potential of a Kohn–Sham method and, with `offload_jk`, the density-fitted J and K. Exact J and K, the
functional itself and everything outside the Fock build stay on the CPU. Its builder has the type of the builder of `method`.

It is the innermost decorator: a field, a Hubbard U or a solvent goes around it, as in `WithField(OnDevice(method, backend), field)`. Any
other `method` is an `ArgumentError`. `device_memory_limit_bytes` holds for each of the two devices, the potential's and
that of J and K, and not for their sum. Each device keeps one thread besides the workers, so Julia needs `nworkers` threads and one more for each.

Before anything is computed, a run throws an `ArgumentError` when `backend` is no KernelAbstractions backend or does not compute in the element
type of the basis set, when there is nothing to offload (Hartree–Fock without density fitting or without `offload_jk`), and when a
thread is missing. The stability analysis, the Newton iteration and an `Evaluator` refuse the decorator.
"""
struct OnDevice{M <: Union{HartreeFock, KohnSham, KohnShamWord}, D} <: AbstractMethod
    method::M
    backend::D
    offload_jk::Bool
    device_memory_limit_bytes::Int
    OnDevice{M, D}(method, backend, offload_jk, device_memory_limit_bytes) where {M, D} = new{M, D}(method, backend, offload_jk, device_memory_limit_bytes)
end
OnDevice(method::Union{HartreeFock, KohnSham, KohnShamWord}, backend; offload_jk::Bool = true, device_memory_limit_bytes::Integer = 2^31) =
    OnDevice{typeof(method), typeof(backend)}(method, backend, offload_jk, device_memory_limit_bytes)
OnDevice(method::AbstractMethod, backend; kw...) =
    throw(ArgumentError(@msg("scf: OnDevice takes HartreeFock, KohnSham or KohnShamWord and goes inside every other decorator, as in WithField(OnDevice(method, backend), field); got $(nameof(typeof(method)))")))

_with_path(f::F, m::OnDevice) where {F} = OnDevice(_with_path(f, m.method), m.backend; m.offload_jk, m.device_memory_limit_bytes)

# Whether the method has an exchange-correlation term.
_has_functional(::HartreeFock) = false
_has_functional(::KohnSham) = true
_has_functional(::KohnSham{<:XCSpec{Nothing}}) = false
_has_functional(::KohnShamWord) = true

# The fraction of exact exchange of the method.
_exchange_fraction(::Type{T}, ::HartreeFock) where {T} = one(T)
_exchange_fraction(::Type{T}, m::KohnSham) where {T} = _ks_exchange(T, m.spec)
_exchange_fraction(::Type{T}, m::KohnShamWord) where {T} = _word_exchange(T, KOHN_SHAM_WORDS, m.word, 1)

# Whether a device forms a fitted J or K. A fitted K alone is no work without exact exchange.
function _offloads_jk(m::OnDevice, ::Type{T}) where {T}
    path = JKPath{T}(m.method.jk)
    return m.offload_jk && (_fits_j(path) || (_fits_k(path) && !iszero(_exchange_fraction(T, m.method))))
end

# The checks of the inner method, and of the devices: something to do, a usable backend, and a thread for each beside the `nworkers − 1`
# that the pools of the builder keep.
function _check_builder(m::OnDevice, bs::BasisSet{T}, nworkers::Int, memory_limit_bytes::Int, max_occupied::Int) where {T}
    ndevices = _has_functional(m.method) + _offloads_jk(m, T)
    iszero(ndevices) &&
        throw(ArgumentError("scf: a device has nothing to do: Hartree–Fock needs a density-fitted J or K and offload_jk = true (in an input file compute_mode gpu with ri_j or ri_k)"))
    check_device(m.backend, T)
    _check_builder(m.method, bs, nworkers, memory_limit_bytes, max_occupied)
    _check_threads(ndevices; extra = nworkers - 1)
    return nothing
end

"""
    fock_builder(m::OnDevice, ref, bs::BasisSet{T}, mol, S, H; nworkers::Int, memory_limit_bytes::Int, max_occupied::Int = nalpha(mol), kw...)

The builder of `m.method` with the devices of `m`, after the checks of [`OnDevice`](@ref). The backend, `offload_jk` and the memory limit are those of `m`, whatever `kw` holds.
"""
function fock_builder(
        m::OnDevice, ref::AbstractReference, bs::BasisSet{T}, mol::Molecule, S::AbstractMatrix, H::AbstractMatrix;
        nworkers::Int, memory_limit_bytes::Int, max_occupied::Int = nalpha(mol), kw...
    ) where {T <: AbstractFloat}
    _check_builder(m, bs, nworkers, memory_limit_bytes, max_occupied)
    return fock_builder(
        m.method, ref, bs, mol, S, H; kw..., nworkers, memory_limit_bytes, max_occupied, m.backend, offload_jk = _offloads_jk(m, T), m.device_memory_limit_bytes,
    )
end

function _state_builder(
        m::OnDevice, ref, bs::BasisSet, mol::Molecule, S, H, o::SCFOptions, maxocc::Int, boys::F, boys_eri::G, logger::Logger,
    ) where {F, G}
    b = fock_builder(
        m, ref, bs, mol, S, H; nworkers = o.nworkers, memory_limit_bytes = o.memory_limit_bytes, max_occupied = maxocc, boys, boys_eri,
    )
    _log_worker_split(logger, b, o)
    _log_device(logger, b, _has_functional(m.method))
    return b
end

_log_worker_split(::Logger, ::KSBuilder, ::SCFOptions) = nothing

# Where the parts of the Fock build of `b` run, logged at `Normal`; `xc` says that there is a functional. A K that is not formed is not
# named. When the log throws, the builder is closed before the error propagates.
function _log_device(logger::Logger, b::Union{HFBuilder, KSBuilder}, xc::Bool)
    hf = _jk_builder(b)
    device, cpu = xc ? "exchange-correlation" : "", ""
    listed(list, part) = isempty(list) ? part : list * ", " * part
    if _j_on_device(hf)
        device = listed(device, "J")
    else
        cpu = listed(cpu, "J")
    end
    if !iszero(exact_exchange(b))
        if _fits_k(hf.path) && !isempty(hf.device)
            device = listed(device, "K")
        else
            cpu = listed(cpu, "K")
        end
    end
    try
        log_print(logger, Normal, "scf: on the device: " * (isempty(device) ? "nothing" : device) * (isempty(cpu) ? "" : "; on the CPU: " * cpu))
    catch err
        _close_after(b, err)
        rethrow()
    end
    return nothing
end

_jk_builder(b::HFBuilder) = b
_jk_builder(b::KSBuilder) = b.hf

# The grid batches of the last Fock build of a builder that the host evaluated again, and all that a device evaluated; zero and
# zero without a device for the exchange-correlation term.
_host_batches(::AbstractFockBuilder) = (0, 0)
_host_batches(b::Union{FieldBuilder, HubbardBuilder, SolvationBuilder}) = _host_batches(b.inner)
_host_batches(b::KSBuilder) = _xc_batches(b.xc)
_xc_batches(::Nothing) = (0, 0)
_xc_batches(t::XCTerm) = device_batches(t.ws)
_xc_batches(t::XCSumTerm) = _slots_batches(t.slots)
_slots_batches(::Tuple{}) = (0, 0)
function _slots_batches(slots::Tuple)
    n = _slots_batches(Base.tail(slots))
    for ws in first(slots)
        n = n .+ device_batches(ws)
    end
    return n
end

# The sum of `_host_batches` over a run, logged at `Normal` when a device evaluated any.
function _log_host_batches(logger::Logger, batches::NTuple{2, Int})
    again, all = batches
    all > 0 && log_print(logger, Normal, @msg("scf: the CPU evaluated $(again) of $(all) grid batches again, because a density from the device was negative or not a number"))
    return nothing
end
