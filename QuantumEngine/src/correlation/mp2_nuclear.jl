# The buffers of the nuclear part of the MP2 gradient.

# The buffers of `mp2_gradient!` in an `MP2GradientWorkspace`: the cross term of the two-electron gradient, `Γbar = V^{-1/2} Γ` and its
# metric product, and the packed weight of the three-center derivatives for the blocks `blocks` of auxiliary shells, with the columns `cols`.
# Every array is empty when the context has no derivative scratch.
struct _MP2NuclearBuffers{T}
    cross::TwoElectronCrossWorkspace{T}
    Γbar::NTuple{2, Array{T, 3}}
    Γbarm::NTuple{2, Matrix{T}}
    Γm::NTuple{2, Matrix{T}}
    Bbarm::NTuple{2, Matrix{T}}
    γ2::Matrix{T}
    blocks::Vector{UnitRange{Int}}
    cols::Vector{UnitRange{Int}}
    weight::Matrix{T}
    P::Matrix{T}
    W::Matrix{T}
    M::Matrix{T}
    X::NTuple{2, Matrix{T}}
end

# The bytes of every buffer but the packed weight and the cross term, which `cross_workspace_bytes` counts.
_mp2_nuclear_bytes(::Type{T}, n::Int, naux::Int, nov::Int) where {T} = Int128(sizeof(T)) * (2 * Int128(nov) * naux + Int128(naux)^2 + 4 * Int128(n)^2)

function _mp2_nuclear_buffers(ctx::RIContext{T}, builder, Γ::NTuple{2, Array{T, 3}}, natom::Int, nspin::Int, bytes::Int) where {T}
    bs, aux = ctx.eng.basis, ctx.aux
    np = bs.nao * (bs.nao + 1) ÷ 2
    if ctx.eng.pairs.deriv_order == 0
        z, z3 = zeros(T, 0, 0), zeros(T, 0, 0, 0)
        cross = TwoElectronCrossWorkspace{T}(z, (z, z), T[], T[], T[], (z3, z3), (z, z), (z3, z3), (z, z), z)
        return _MP2NuclearBuffers{T}(cross, (z3, z3), (z, z), (z, z), (z, z), z, UnitRange{Int}[], UnitRange{Int}[], z, z, z, z, (z, z))
    end
    n, naux = bs.nao, aux.nao
    _check_bytes("the weight of one auxiliary shell", Int128(sizeof(T)) * np * widest_shell(aux), bytes)
    blocks, cols = _ri_blocks(aux, Int(min(bytes ÷ (sizeof(T) * np), naux)))
    flat(A) = reshape(A, size(A, 1) * size(A, 2), size(A, 3))
    Γbar = map(zero, Γ)
    return _MP2NuclearBuffers{T}(
        TwoElectronCrossWorkspace(builder, bs, natom, nspin), Γbar, map(flat, Γbar), map(flat, Γ), map(g -> zeros(T, size(g, 1) * size(g, 2), size(g, 3)), Γ), zeros(T, naux, naux), blocks, cols,
        zeros(T, np, maximum(length, cols; init = 0)), zeros(T, n, n), zeros(T, n, n), zeros(T, n, n), map(g -> zeros(T, n, size(g, 2)), Γ),
    )
end
