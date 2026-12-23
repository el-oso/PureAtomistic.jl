# The products of the fitted J and K, run by the device task of `Integrals.ri_device`.

# `B3` is the tensor (μν|A) with every pair of functions, shaped nao × (nao · naux), and `G` the same memory shaped nao² × naux.
# `C`, `X` and `Z` are buffers for `max_occupied` orbitals, shaped at each call for the orbitals it has.
struct DeviceRI{T, B <: Backend, C <: RIContext{T}, M <: AbstractMatrix{T}, V <: AbstractVector{T}, W <: AbstractVector{T}}
    backend::B
    ctx::C
    B3::M
    G::M
    Vinvhalf::M
    K::M
    P::V
    J::V
    γ::V
    d::V
    C::W
    X::W
    Z::W
    γ_host::Vector{T}
    d_host::Vector{T}
    t_host::Vector{T}
end

function DeviceRI(backend::Backend, ctx::RIContext{T}) where {T}
    nao, naux, nocc = ctx.eng.basis.nao, ctx.aux.nao, ctx.max_occupied
    B3 = allocate(backend, T, (nao, nao * naux))
    upload_tensor(backend, B3, ctx)
    vec(n) = allocate(backend, T, (n,))
    half = nao * nocc * naux
    return DeviceRI(
        backend, ctx, B3, reshape(B3, (nao^2, naux)), upload(backend, nocc == 0 ? zeros(T, 0, 0) : ctx.Vinvhalf), allocate(backend, T, (nao, nao)),
        vec(nao^2), vec(nao^2), vec(naux), vec(naux), buffer(backend, T, nao * nocc), buffer(backend, T, half), buffer(backend, T, half),
        zeros(T, naux), zeros(T, naux), zeros(T, naux),
    )
end

# One auxiliary function at a time, so that the host never holds the unpacked tensor. `M` is written again only after its copy.
function upload_tensor(backend::Backend, B3, ctx::RIContext{T}) where {T}
    nao = ctx.eng.basis.nao
    M = zeros(T, nao, nao)
    for A in axes(ctx.B, 2)
        _unpack_column!(M, ctx.B, A)
        GC.@preserve M begin
            copyto!(B3, (A - 1) * nao^2 + 1, M, 1, nao^2)
            synchronize(backend)
        end
    end
    return nothing
end

ri_task(backend::Backend, ctx::RIContext{T}) where {T} =
    DeviceTask{T}(DeviceRI(backend, ctx), _ri_device_host(T, ctx.eng.basis.nao, ctx.max_occupied))

function Integrals.device_work(dev::DeviceRI{T}, host::Vector{Matrix{T}}, phase::Int) where {T}
    if phase == _RI_COULOMB
        device_coulomb(dev, host[2], host[1], dev.ctx)
    else
        device_exchange(dev, host[2], host[3], _ri_orbitals(phase))
    end
    synchronize(dev.backend)
    return nothing
end

# J = B3 V⁺ B3ᵀ P. The metric is applied on the host.
function device_coulomb(dev::DeviceRI, J::Matrix, P::Matrix, ctx::RIContext)
    copyto!(dev.P, P)
    mul!(dev.γ, transpose(dev.G), dev.P)
    copyto!(dev.γ_host, dev.γ)
    _coulomb_fit!(dev.d_host, dev.t_host, ctx, dev.γ_host)
    copyto!(dev.d, dev.d_host)
    mul!(dev.J, dev.G, dev.d)
    copyto!(J, dev.J)
    return nothing
end

@kernel function reorder_kernel!(W, @Const(Z))
    i, A, μ = @index(Global, NTuple)
    _reorder_item!(W, Z, i, A, μ)
end

# K = Wᵀ W with W[(i, A), μ] = Σ_C (Σ_λ C[λ, i] (λμ|C)) V^{-1/2}[C, A], for the first `nocc` columns of `C`.
function device_exchange(dev::DeviceRI, K::Matrix, C::Matrix, nocc::Int)
    nao, naux = size(K, 1), size(dev.G, 2)
    copyto!(dev.C, 1, C, 1, nao * nocc)
    mul!(front(dev.X, (nocc, nao * naux)), transpose(front(dev.C, (nao, nocc))), dev.B3)
    mul!(front(dev.Z, (nocc * nao, naux)), front(dev.X, (nocc * nao, naux)), dev.Vinvhalf)
    launch(reorder_kernel!, dev.backend, (nocc, naux, nao), front(dev.X, (nocc, naux, nao)), front(dev.Z, (nocc, nao, naux)))
    W = front(dev.X, (nocc * naux, nao))
    mul!(dev.K, transpose(W), W)
    copyto!(K, dev.K)
    return nothing
end

const HostContext{T} = RIContext{T, MDEngine{T, typeof(boys!)}}
const HostRI{T} = DeviceRI{T, CPU, HostContext{T}, Matrix{T}, Vector{T}, Memory{T}}
@strict_function guarantees = (:typestable,) signatures = [(CPU, HostContext{Float64}), (CPU, HostContext{Float32})] ri_task
@strict_function guarantees = (:typestable,) signatures = [(CPU, Matrix{Float64}, HostContext{Float64})] upload_tensor
@strict_function guarantees = (:typestable,) signatures = [
    (HostRI{Float64}, Vector{Matrix{Float64}}, Int), (HostRI{Float32}, Vector{Matrix{Float32}}, Int),
] Integrals.device_work
@strict_function guarantees = (:typestable,) signatures = [(HostRI{Float64}, Matrix{Float64}, Matrix{Float64}, HostContext{Float64})] device_coulomb
@strict_function guarantees = (:typestable,) signatures = [(HostRI{Float64}, Matrix{Float64}, Matrix{Float64}, Int)] device_exchange
