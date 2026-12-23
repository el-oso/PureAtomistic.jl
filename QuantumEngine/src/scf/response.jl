# The coupled-perturbed Hartree–Fock and Kohn–Sham response of a converged result: the linear-response operator
# G[·], the orbital response U of real symmetric perturbations, the right-hand side of the nuclear
# perturbations, the first-order density and the first-order energy-weighted density.
#
# Per spin σ, with orthonormal orbitals C_σ = [C_o C_v], P_σ = C_o C_oᵀ and the converged F_σ, ε:
#
#     G_σ[D] = J[D_α + D_β] − c_x K[D_σ] + V_xc,σ^(1)[D]
#     (ε_a − ε_i) U_ai + (C_vᵀ G_σ[C_v U C_oᵀ + C_o Uᵀ C_vᵀ] C_o)_ai = rhs_ai
#     Q^x = C_vᵀ F^x C_o − (C_vᵀ S^x C_o) ε_o + C_vᵀ G_σ[−C_o S^x_oo C_oᵀ] C_o
#     P^x_σ = −C_o S^x_oo C_oᵀ + C_v U^x C_oᵀ + C_o U^xᵀ C_vᵀ
#     W^x_σ = P^x_σ F_σ P_σ + P_σ F^(x)_σ P_σ + P_σ F_σ P^x_σ,     F^(x)_σ = F^x_σ + G_σ[P^x]
#
# (the standard coupled-perturbed equations; `docs/src/vibrations.md` names the literature and how the
# formulas are checked). A restricted result carries the total density, so its densities `D`, `P^x` and `W^x` are
# the sums over both spins and its operator is `G[D] = J[D] − (c_x/2) K[D] + V_xc^(1)[D]`; its `U`, `Q` and
# `F^x` are those of one spin. `V_xc,σ^(1)[D]` is the derivative of the exchange-correlation potential
# of spin σ along the pair `(D_α, D_β)` (zero for Hartree–Fock).

# The exchange-correlation second derivatives of a `KohnShamWord`: one slot per word as in the
# `XCSumTerm` it follows, each a vector of zero elements or, for the selected word, one
# `XCSecondWorkspace`, so that the type is one concrete tuple and the selected slot is reached by
# recursion over it.
struct XCSecondSum{T <: AbstractFloat, L <: Tuple}
    which::Int
    slots::L
    XCSecondSum{T}(which, slots) where {T} = new{T, typeof(slots)}(which, slots)
end

function XCSecondSum(t::XCSumTerm{T}, bs::BasisSet{T}, mol::Molecule, terms::Val = Val(:all); nworkers::Int = 1, nmax::Int = 8, keep::Int = 0) where {T}
    return XCSecondSum{T}(t.which, _second_slots(t.slots, bs, mol, terms, nworkers, nmax, keep))
end
_second_slots(::Tuple{}, bs, mol, terms::Val, nworkers::Int, nmax::Int, keep::Int) = ()
function _second_slots(slots::Tuple, bs, mol, terms::Val, nworkers::Int, nmax::Int, keep::Int)
    here = [XCSecondWorkspace(XCSpec(ws.name, ws.job.f, ws.family), ws.job.grid, bs, mol, terms; nworkers, nmax, keep) for ws in first(slots)]
    return (here, _second_slots(Base.tail(slots), bs, mol, terms, nworkers, nmax, keep)...)
end

Base.close(xc::XCSecondSum) = _close_second_slots(xc.slots)
_close_second_slots(::Tuple{}) = nothing
function _close_second_slots(slots::Tuple)
    foreach(close, first(slots))
    return _close_second_slots(Base.tail(slots))
end

# `f` of the selected slot's workspace.
_on_slot(f::F, xc::XCSecondSum) where {F} = _on_slot(f, xc.slots, xc.which, 1)
_on_slot(f::F, ::Tuple{}, which::Int, k::Int) where {F} = throw(ArgumentError(@msg("scf: no exchange-correlation slot $(which)")))
function _on_slot(f::F, slots::Tuple, which::Int, k::Int) where {F}
    which == k && return f(first(slots)[1])
    return _on_slot(f, Base.tail(slots), which, k + 1)
end

# The arrays of a `ResponseWorkspace` and the numbers its algebra needs. The solver steps and the copies between blocks and matrices take this
# struct alone, so that they are compiled once per element type and number of spins, not once per J/K path and method.
struct ResponseVectors{T <: AbstractFloat, N}
    triplet::Bool
    P::NTuple{N, Matrix{T}}
    cx::T
    nrhs::Int
    nblock::Int
    Co::NTuple{N, Matrix{T}}
    Cv::NTuple{N, Matrix{T}}
    εo::NTuple{N, Vector{T}}
    Δε::NTuple{N, Matrix{T}}
    FCo::NTuple{N, Matrix{T}}
    D::Array{T, 3}
    J::Array{T, 3}
    K::Array{T, 3}
    M::Matrix{T}
    Y::NTuple{N, Matrix{T}}
    Z::NTuple{N, Matrix{T}}
    Soo::NTuple{N, Matrix{T}}
    Avo::NTuple{N, Matrix{T}}
    Svo::NTuple{N, Matrix{T}}
    x::NTuple{N, Array{T, 3}}
    r::NTuple{N, Array{T, 3}}
    z::NTuple{N, Array{T, 3}}
    p::NTuple{N, Array{T, 3}}
    Ap::NTuple{N, Array{T, 3}}
    bnorm::Vector{T}
    rz::Vector{T}
    active::Vector{Int}
end

"""
    ResponseWorkspace{T,N,B,S,W,X}
    ResponseWorkspace(scf::SCFResult{R, N, T}, builder; nrhs::Int, memory_limit_bytes::Int,
                      nworkers::Int = 1, xc = nothing, triplet::Bool = false) -> ResponseWorkspace{T, N}

The buffers of the coupled-perturbed response of the converged restricted or unrestricted
Hartree–Fock or Kohn–Sham result `scf` with the Fock builder `builder` of its run (an
[`HFBuilder`](@ref), an [`RIBuilder`](@ref), a [`KSBuilder`](@ref) or a [`SolvationBuilder`](@ref) of one of them, or one of the same method and
basis), and for a functional the kernel workspace `xc`, an
[`XCSecondWorkspace`](@ref QuantumEngine.DFT.XCSecondWorkspace) of the functional, the grid and the
basis of the run (for a `KohnShamWord`, its `XCSecondSum`, which holds that workspace for the
selected word): the occupied orbitals `C_o` and the
virtual orbitals `C_v` of each spin (the columns of `scf.mo_coefficients` with occupation 2
(restricted) or 1 (unrestricted), and those with occupation 0, in their order), the occupied
energies, the denominators `ε_a − ε_i`, the products `F_σ C_o`, the iteration vectors of
[`solve_response!`](@ref) for `nrhs` right-hand sides and the densities of one block of
perturbations with their J and K.

The linear-response operator `G` (see [`response_apply!`](@ref)) is that of the builder's path: on
exact J and K a `JKResponseWorkspace` of
`nworkers` workers on the builder's engine or packed store; on `RIJ` the fitted J of `ri_coulomb!`
and the exact K; on `RIK` the exact J and the fitted K of `ri_exchange_density!`; on `RIJK` both
fitted. The exact-exchange fraction `c_x` is `exact_exchange(builder)`. A Kohn–Sham builder adds
[`xc_kernel_contract!`](@ref QuantumEngine.DFT.xc_kernel_contract!) at the density of `scf`; its J and K
are those of the builder's inner Hartree–Fock or RI builder. A [`SolvationBuilder`](@ref) adds the reaction field of the
surface charges that the first-order density induces,
[`solvation_response!`](@ref QuantumEngine.Solvation.solvation_response!), to J.

With `triplet = true` (a restricted result only) the operator is that of the perturbations that move the α and β
densities by opposite amounts, `D_α = D/2` and `D_β = −D/2`: `G[D] = −(c_x/2) K[D] + V_xc,α^(1)[D/2, −D/2]`, without
J and without the solvent, which respond to the total density, the kernel in its unrestricted form at `P/2` per spin.

Memory. The densities of a block of `m` perturbations, their J and K, take `3 N m nao² sizeof(T)`
bytes, and the `JKResponseWorkspace` `(2 nworkers + 1) N m nao² sizeof(T)` more (`2 m nao² sizeof(T)` for the
triplet kernel); the iteration
vectors take `5 nrhs Σ_σ n_o,σ n_v,σ sizeof(T)`. The block `m` is the largest in `1:nrhs` for which
the sum stays within `memory_limit_bytes`, so the budget changes how many passes over the integrals
an iteration takes, not the result. `close` stops the workers.

Throws an `ArgumentError` for a restricted open-shell result, a Kohn–Sham result with a builder that
has no exchange-correlation term, a builder with one and no `xc`, an `xc` with a Hartree–Fock
builder, an occupation other than 0 or a full orbital (smearing),
`nrhs < 1`, `nworkers < 1`, a fitted exchange on a context that is not in core, and when one
perturbation does not fit in `memory_limit_bytes`; a `DimensionMismatch` when the builder is not of
the result's basis size or `xc` not of the builder's; and the errors of `JKResponseWorkspace`.
"""
struct ResponseWorkspace{T <: AbstractFloat, N, B <: AbstractFockBuilder{T}, S, W, X}
    builder::B
    src::S
    jkr::W
    xc::X
    v::ResponseVectors{T, N}
    ResponseWorkspace{T, N, B, S, W, X}(builder, src, jkr, xc, v) where {T, N, B, S, W, X} = new{T, N, B, S, W, X}(builder, src, jkr, xc, v)
end

ResponseWorkspace(::SCFResult{RestrictedOpenReference}, ::AbstractFockBuilder; kw...) =
    throw(ArgumentError("scf: the response takes a restricted or unrestricted result, not a restricted open-shell one"))

function ResponseWorkspace(
        scf::SCFResult{R, N, T}, builder::Union{HFBuilder{T}, RIBuilder{T}, KSBuilder{T}, SolvationBuilder{T}}; nrhs::Int, memory_limit_bytes::Int,
        nworkers::Int = 1, xc::Union{Nothing, XCSecondWorkspace{T}, XCSecondSum{T}} = nothing, triplet::Bool = false,
    ) where {R <: Union{RestrictedReference, UnrestrictedReference}, N, T}
    _check_response_xc(builder, xc, scf)
    return _response_workspace(builder, xc, triplet, scf.density, scf.fock, scf.mo_coefficients, scf.mo_energies, scf.occupations, nrhs, memory_limit_bytes, nworkers)
end

# The workspace at the orbitals `C` of energies `ε` and occupations `occ`, whose densities `P` have the Fock matrices `F`.
function _response_workspace(
        builder::AbstractFockBuilder{T}, xc, triplet::Bool, P::NTuple{N, Matrix{T}}, F::NTuple{N, Matrix{T}}, C::NTuple{N, Matrix{T}},
        ε::NTuple{N, Vector{T}}, occ::NTuple{N, Vector{T}}, nrhs::Int, memory_limit_bytes::Int, nworkers::Int,
    ) where {T, N}
    w = _response_has_jk(builder) ? 2nworkers + 1 : 0
    v = _response_vectors(
        triplet, P, F, C, ε, occ, exact_exchange(builder), nrhs, memory_limit_bytes, nworkers, _response_nao(builder), w, _response_packed(builder)
    )
    _check_response_context(builder)
    src = _response_source(builder)
    jkr = _response_jk_workspace(builder, src, size(v.D, 1), size(v.D, 3), nworkers)
    return ResponseWorkspace{T, N, typeof(builder), typeof(src), typeof(jkr), typeof(xc)}(builder, src, jkr, xc, v)
end

# The arrays of that workspace, for a builder of `nao` basis functions and exact-exchange fraction `cx` whose J and K path holds `w` matrices per
# density beside the three of the block, with a second set for one or two densities on a `packed` store.
function _response_vectors(
        triplet::Bool, P::NTuple{N, Matrix{T}}, F::NTuple{N, Matrix{T}}, C::NTuple{N, Matrix{T}}, ε::NTuple{N, Vector{T}}, occ::NTuple{N, Vector{T}},
        cx::T, nrhs::Int, memory_limit_bytes::Int, nworkers::Int, nao::Int, w::Int, packed::Bool,
    ) where {T, N}
    triplet && N == 2 && throw(ArgumentError("scf: the triplet response takes a restricted result; an unrestricted one holds both spins"))
    nrhs >= 1 || throw(ArgumentError(@msg("scf: the response needs nrhs ≥ 1, got $(nrhs)")))
    nworkers >= 1 || throw(ArgumentError(@msg("scf: the response needs nworkers ≥ 1, got $(nworkers)")))
    n = size(C[1], 1)
    nao == n || throw(DimensionMismatch(@msg("scf: ResponseWorkspace needs a builder of $(n) basis functions, got $(nao)")))
    g = N == 1 ? 2 : 1
    for o in occ
        all(x -> iszero(x) || x == g, o) ||
            throw(ArgumentError(@msg("scf: the response needs occupations of 0 or $(g) (no smearing)")))
    end
    io = ntuple(σ -> findall(x -> x == g, occ[σ]), Val(N))
    iv = ntuple(σ -> findall(iszero, occ[σ]), Val(N))
    no = map(length, io)
    nv = map(length, iv)
    nov = sum(map(*, no, nv))
    s = sizeof(T)
    per = (3 + w) * N * n * n * s
    fixed = (5 * nrhs * nov + (packed ? min(N * nrhs, 2) * w * n * n : 0)) * s
    nblock = min(nrhs, (memory_limit_bytes - fixed) ÷ per)
    nblock >= 1 || throw(
        ArgumentError(@msg("scf: the response needs $(fixed + per) bytes for one perturbation, above memory_limit_bytes = $(memory_limit_bytes)"))
    )
    Co = ntuple(σ -> C[σ][:, io[σ]], Val(N))
    Cv = ntuple(σ -> C[σ][:, iv[σ]], Val(N))
    εo = ntuple(σ -> ε[σ][io[σ]], Val(N))
    Δε = ntuple(σ -> T[ε[σ][a] - ε[σ][i] for a in iv[σ], i in io[σ]], Val(N))
    FCo = ntuple(σ -> F[σ] * Co[σ], Val(N))
    vo3() = ntuple(σ -> zeros(T, nv[σ], no[σ], nrhs), Val(N))
    m = N * nblock
    return ResponseVectors{T, N}(
        triplet, map(copy, P), cx, nrhs, nblock, Co, Cv, εo, Δε, FCo, zeros(T, n, n, m), zeros(T, n, n, m), zeros(T, n, n, m), zeros(T, n, n),
        map(k -> zeros(T, n, k), no), map(k -> zeros(T, n, k), no), map(k -> zeros(T, k, k), no),
        map((a, b) -> zeros(T, a, b), nv, no), map((a, b) -> zeros(T, a, b), nv, no),
        vo3(), vo3(), vo3(), vo3(), vo3(), zeros(T, nrhs), zeros(T, nrhs), zeros(Int, nrhs),
    )
end

# Whether the path forms an exact J or K, through a `JKResponseWorkspace`.
_response_has_jk(::HFBuilder) = true
_response_has_jk(::RIBuilder{T, <:Union{RIJ, RIK}}) where {T} = true
_response_has_jk(::RIBuilder{T, <:RIJK}) where {T} = false
_response_has_jk(b::KSBuilder) = _response_has_jk(b.hf)
_response_has_jk(b::SolvationBuilder) = _response_has_jk(b.inner)

# Whether the exact J and K come from a packed store.
_response_packed(b::HFBuilder) = b.jk isa PackedJKWorkspace
_response_packed(::RIBuilder) = false
_response_packed(b::KSBuilder) = _response_packed(b.hf)
_response_packed(b::SolvationBuilder) = _response_packed(b.inner)

# The integral source of the exact J and K.
_response_source(b::HFBuilder{T, <:JKWorkspace}) where {T} = b.jk.eng
_response_source(b::HFBuilder{T, <:PackedJKWorkspace}) where {T} = b.jk.store
_response_source(b::RIBuilder{T, <:Union{RIJ, RIK}}) where {T} = b.ctx.eng
_response_source(::RIBuilder{T, <:RIJK}) where {T} = nothing
_response_source(b::KSBuilder) = _response_source(b.hf)
_response_source(b::SolvationBuilder) = _response_source(b.inner)

# The number of basis functions of the builder.
_response_nao(b::Union{HFBuilder, RIBuilder}) = size(b.H, 1)
_response_nao(b::KSBuilder) = _response_nao(b.hf)
_response_nao(b::SolvationBuilder) = _response_nao(b.inner)

_response_jk_workspace(::AbstractFockBuilder, ::Nothing, n::Int, m::Int, nworkers::Int) = nothing
_response_jk_workspace(::AbstractFockBuilder, src, n::Int, m::Int, nworkers::Int) =
    JKResponseWorkspace(src, n; nmax = m, nworkers)

_check_response_context(::HFBuilder) = nothing
_check_response_context(::RIBuilder{<:AbstractFloat, <:RIJ}) = nothing
function _check_response_context(b::RIBuilder{<:AbstractFloat, <:Union{RIJK, RIK}})
    b.ctx.in_core || throw(ArgumentError("scf: the fitted exchange of the response needs an in-core RIContext"))
    return nothing
end
# A functional without exact exchange reads no fitted exchange.
_check_response_context(b::KSBuilder) = iszero(b.ax) ? nothing : _check_response_context(b.hf)
_check_response_context(b::SolvationBuilder) = _check_response_context(b.inner)

# The exchange-correlation term of a builder, `nothing` for Hartree–Fock.
_xc_term(::Union{HFBuilder, RIBuilder}) = nothing
_xc_term(b::KSBuilder) = b.xc
_xc_term(b::SolvationBuilder) = _xc_term(b.inner)

# The kernel workspace of that term on the grid of the run, for `nmax` density matrices per pass, and the bytes of `limit` that are left for the
# response. The kernel of `keep` spins is kept at the grid points when it takes at most half of the limit; otherwise each product evaluates it.
_kernel_workspace(::Nothing, bs, mol, nworkers::Int, nmax::Int, keep::Int, limit::Int) = nothing, limit
function _kernel_workspace(t::XCTerm, bs, mol, nworkers::Int, nmax::Int, keep::Int, limit::Int)
    k, left = _kept_kernel(t.ws, keep, limit)
    return XCSecondWorkspace(XCSpec(t.ws.name, t.ws.job.f, t.ws.family), t.ws.job.grid, bs, mol, Val(:kernel); nworkers, nmax, keep = k), left
end
# The workspace of the selected word.
function _kernel_workspace(t::XCSumTerm, bs, mol, nworkers::Int, nmax::Int, keep::Int, limit::Int)
    k, left = _on_slot(ws -> _kept_kernel(ws, keep, limit), t.slots, t.which, 1)
    return XCSecondSum(t, bs, mol, Val(:kernel); nworkers, nmax, keep = k), left
end
function _kept_kernel(ws::XCWorkspace, keep::Int, limit::Int)
    weights = ws.job.grid.weights
    bytes = _kernel_rows(ws.family, keep) * sizeof(weights)
    return bytes <= limit ÷ 2 ? (keep, limit - bytes) : (0, limit)
end

# The workers of the kernel and of the integrals: two pools keep `nworkers − 1` threads together.
_kernel_workers(::Nothing, nworkers::Int) = (0, nworkers)
_kernel_workers(::Union{XCTerm, XCSumTerm}, nworkers::Int) = (cld(nworkers + 1, 2), nworkers + 1 - cld(nworkers + 1, 2))

# The kernel workspace `xc` is given exactly when the builder has an exchange-correlation term; a
# Kohn–Sham result is answered only by such a builder.
function _check_response_xc(b::Union{HFBuilder, RIBuilder}, xc, scf::SCFResult)
    iszero(scf.energy_components.xc) ||
        throw(ArgumentError("scf: a Kohn–Sham result needs the response of its exchange-correlation kernel, which a Hartree–Fock builder does not hold"))
    isnothing(xc) || throw(ArgumentError("scf: a Hartree–Fock builder takes no exchange-correlation kernel workspace"))
    return nothing
end
_check_response_xc(b::SolvationBuilder, xc, scf::SCFResult) = _check_response_xc(b.inner, xc, scf)
_second_nao(xc::XCSecondWorkspace) = size(xc.job.P, 1)
_second_nao(xc::XCSecondSum) = _on_slot(_second_nao, xc)

function _check_response_xc(b::KSBuilder, xc, scf::SCFResult)
    if isnothing(b.xc)
        return _check_response_xc(b.hf, xc, scf)
    end
    isnothing(xc) && throw(ArgumentError("scf: a Kohn–Sham builder needs the exchange-correlation kernel workspace `xc` (an XCSecondWorkspace)"))
    n = _second_nao(xc)
    n == _response_nao(b) ||
        throw(DimensionMismatch(@msg("scf: the XCSecondWorkspace has $(n) basis functions, the builder $(_response_nao(b))")))
    return nothing
end

"""
    close(rws::ResponseWorkspace) -> nothing

Stop the workers of the workspace's `JKResponseWorkspace`; the builder and the kernel workspace
stay open.
"""
function Base.close(rws::ResponseWorkspace)
    isnothing(rws.jkr) || close(rws.jkr)
    return nothing
end

# The slot of spin `σ` and perturbation `k` among the `nd` perturbations of a block: the slots of
# one spin are contiguous, so the block's densities are the leading `N nd` slices.
@inline _slot(σ::Int, k::Int, nd::Int) = (σ - 1) * nd + k

# J and K of the leading `m` densities of `v.D` into `v.J` and `v.K`, by the path of the builder `b` with its exact source `src` and
# workspace `jkr`. With `want_K = false` `v.K` stays as it is.
_response_jk!(v::ResponseVectors, jkr, src, b::KSBuilder, m::Int, want_K::Bool) = _response_jk!(v, jkr, src, b.hf, m, want_K)
# The solvent responds to the density summed over the spins, so its response is added to the J of one spin: the
# operator takes the sum of both.
function _response_jk!(v::ResponseVectors{T, N}, jkr, src, b::SolvationBuilder{T}, m::Int, want_K::Bool) where {T, N}
    _response_jk!(v, jkr, src, b.inner, m, want_K)
    isempty(b.pcm) && return nothing
    nd = m ÷ N
    P, D = b.stack, v.D
    for start in 0:size(P, 3):(nd - 1)
        block = 1:min(size(P, 3), nd - start)
        for k in block, j in axes(P, 2), i in axes(P, 1)
            P[i, j, k] = D[i, j, start + k]
            for σ in 2:N
                P[i, j, k] += D[i, j, _slot(σ, start + k, nd)]
            end
        end
        J = view(v.J, :, :, start .+ block)
        solvation_response!(J, b.pcm[1], b.bs, view(P, :, :, block), b.ws[1], view(b.charges, :, block))
    end
    return nothing
end
# Without exact exchange (`cx = 0`) the paths leave `v.K` as it was, and `_combine_block!` does not read it.
function _response_jk!(v::ResponseVectors, jkr, src, ::HFBuilder, m::Int, want_K::Bool)
    D, J, K = view(v.D, :, :, 1:m), view(v.J, :, :, 1:m), view(v.K, :, :, 1:m)
    jk_response!(J, K, jkr, src, D; want_K)
    return nothing
end
function _response_jk!(v::ResponseVectors, jkr, src, b::RIBuilder{T, <:RIJ}, m::Int, want_K::Bool) where {T}
    D, J, K = view(v.D, :, :, 1:m), view(v.J, :, :, 1:m), view(v.K, :, :, 1:m)
    want_K && jk_response!(J, K, jkr, src, D)
    for k in 1:m
        ri_coulomb!(view(v.J, :, :, k), b.ctx, view(v.D, :, :, k))
    end
    return nothing
end
function _response_jk!(v::ResponseVectors, jkr, src, b::RIBuilder{T, <:RIK}, m::Int, want_K::Bool) where {T}
    D, J, K = view(v.D, :, :, 1:m), view(v.J, :, :, 1:m), view(v.K, :, :, 1:m)
    jk_response!(J, K, jkr, src, D; want_K = false)
    want_K && ri_exchange_density!(K, b.ctx, D)
    return nothing
end
function _response_jk!(v::ResponseVectors, jkr, src, b::RIBuilder{T, <:RIJK}, m::Int, want_K::Bool) where {T}
    D, K = view(v.D, :, :, 1:m), view(v.K, :, :, 1:m)
    for k in 1:m
        ri_coulomb!(view(v.J, :, :, k), b.ctx, view(v.D, :, :, k))
    end
    want_K && ri_exchange_density!(K, b.ctx, D)
    return nothing
end

# K alone of the leading `m` densities of `v.D` into `v.K`; with `antisymmetric`, of antisymmetric densities.
_response_k!(v::ResponseVectors, jkr, src, b::KSBuilder, m::Int, antisymmetric::Bool) = _response_k!(v, jkr, src, b.hf, m, antisymmetric)
_response_k!(v::ResponseVectors, jkr, src, b::SolvationBuilder, m::Int, antisymmetric::Bool) = _response_k!(v, jkr, src, b.inner, m, antisymmetric)
function _response_k!(v::ResponseVectors, jkr, src, ::Union{HFBuilder{T}, RIBuilder{T, <:RIJ}}, m::Int, antisymmetric::Bool) where {T}
    D, J, K = view(v.D, :, :, 1:m), view(v.J, :, :, 1:m), view(v.K, :, :, 1:m)
    jk_response!(J, K, jkr, src, D; antisymmetric)
    return nothing
end
function _response_k!(v::ResponseVectors, jkr, src, b::RIBuilder{T, <:Union{RIJK, RIK}}, m::Int, ::Bool) where {T}
    ri_exchange_density!(view(v.K, :, :, 1:m), b.ctx, view(v.D, :, :, 1:m))
    return nothing
end

# The exchange-correlation kernel of the block's `nd` perturbations added to `v.J`, through
# `v.K`: of the total densities (restricted) or of the spin pairs (unrestricted).
_response_xc!(::ResponseVectors, ::Nothing, nd::Int) = nothing
_response_xc!(v::ResponseVectors, xc::XCSecondSum, nd::Int) = _on_slot(w -> _response_xc!(v, w, nd), xc)
function _response_xc!(v::ResponseVectors{T, N}, xc::XCSecondWorkspace, nd::Int) where {T, N}
    if N == 1
        xc_kernel_contract!(view(v.K, :, :, 1:nd), xc, v.P[1], view(v.D, :, :, 1:nd); triplet = v.triplet)
    else
        a, b = 1:nd, (nd + 1):(2nd)
        xc_kernel_contract!(
            view(v.K, :, :, a), view(v.K, :, :, b), xc, v.P[1], v.P[N],
            view(v.D, :, :, a), view(v.D, :, :, b),
        )
    end
    J, K = v.J, v.K
    for k in 1:(N * nd), j in axes(J, 2), i in axes(J, 1)
        J[i, j, k] += K[i, j, k]
    end
    return nothing
end

# G of the block's `nd` perturbations (densities in `rws.v.D`) into `rws.v.J`.
function _apply_block!(rws::ResponseWorkspace{T, N}, nd::Int, has_K::Bool = false) where {T, N}
    v = rws.v
    want_K = !iszero(v.cx) && !has_K
    if v.triplet
        want_K && _response_k!(v, rws.jkr, rws.src, rws.builder, nd, false)
    else
        _response_jk!(v, rws.jkr, rws.src, rws.builder, N * nd, want_K)
    end
    _combine_block!(v, nd)
    _response_xc!(v, rws.xc, nd)
    return nothing
end

# `J[D_α + D_β] − c_x K[D_σ]` (half of `c_x` for the total density of a restricted result) of the block into `v.J`; without J for the triplet.
function _combine_block!(v::ResponseVectors{T, N}, nd::Int) where {T, N}
    J, K, c = v.J, v.K, v.cx
    n = size(J, 1)
    if v.triplet
        for k in 1:nd, j in 1:n, i in 1:n
            J[i, j, k] = zero(T)
        end
    end
    if N == 2
        for k in 1:nd
            a, b = _slot(1, k, nd), _slot(2, k, nd)
            for j in 1:n, i in 1:n
                J[i, j, a] = J[i, j, b] = J[i, j, a] + J[i, j, b]
            end
        end
    end
    if !iszero(c)
        h = c / (3 - N)
        for k in 1:(N * nd), j in 1:n, i in 1:n
            J[i, j, k] -= h * K[i, j, k]
        end
    end
    return nothing
end

# Checks that `A` is `p × q × nx` for each spin, with `nx` the third size of the first spin.
function _check_stack(A::Tuple, name::String, p::Tuple, q::Tuple, nx::Int)
    for σ in eachindex(A)
        a = A[σ]
        (size(a, 1) == p[σ] && size(a, 2) == q[σ] && size(a, 3) == nx) || throw(
            DimensionMismatch(@msg("scf: $(name)[$(σ)] is $(size(a, 1))×$(size(a, 2))×$(size(a, 3)), expected $(p[σ])×$(q[σ])×$(nx)"))
        )
    end
    return nothing
end

# Slice `x` of `A` (any axes) into the matrix `B`, through the axes of `A`.
function _copy_slice!(B::AbstractMatrix, A::AbstractArray{<:Any, 3}, x)
    for (j, jj) in zip(axes(B, 2), axes(A, 2)), (i, ii) in zip(axes(B, 1), axes(A, 1))
        B[i, j] = A[ii, jj, x]
    end
    return B
end

# The `k`-th index of the third axis of `A`.
@inline _third(A::AbstractArray{<:Any, 3}, k::Int) = first(axes(A, 3)) + (k - 1)

"""
    response_apply!(V::NTuple{N,AbstractArray{<:Any,3}}, rws::ResponseWorkspace{T,N},
                    D::NTuple{N,AbstractArray{<:Any,3}}) -> V

The linear-response operator of the workspace's result applied to the symmetric densities
`D[σ][:, :, k]`: `V[σ][:, :, k] = G_σ[D_k]`, with `G_σ[D] = J[D_α + D_β] − c_x K[D_σ] + V_xc,σ^(1)[D]`
per spin of an unrestricted result (`N = 2`) and `G[D] = J[D] − (c_x/2) K[D] + V_xc^(1)[D]` of the
total density `D` of a restricted one (`N = 1`), J and K those of the builder's path, `c_x` its
exact-exchange fraction and `V_xc^(1)` the exchange-correlation kernel of `xc_kernel_contract!` at
the density of the result (zero for Hartree–Fock). This is the derivative of the Fock matrices of
the builder along `D`. Each slice must be `nao × nao`; the number of
densities is any, taken in blocks of the workspace's block size, one pass over the integrals each.
`V` and `D` are indexed through their own axes, which must agree. Allocates nothing.

Throws a `DimensionMismatch` for slices of another size, axes of `V` and `D` that differ, or spins
with different numbers of densities, and the errors of `jk_response!`, `ri_coulomb!`,
`ri_exchange_density!` and `xc_kernel_contract!`.
"""
function response_apply!(
        V::NTuple{N, AbstractArray{<:Any, 3}}, rws::ResponseWorkspace{T, N}, D::NTuple{N, AbstractArray{<:Any, 3}},
    ) where {T, N}
    v = rws.v
    nx = _check_apply(V, v, D)
    for k0 in 1:v.nblock:nx
        nd = min(v.nblock, nx - k0 + 1)
        _load_block!(v, D, k0, nd)
        _apply_block!(rws, nd)
        _store_block!(V, v, k0, nd)
    end
    return V
end

function _check_apply(V::NTuple{N, AbstractArray{<:Any, 3}}, v::ResponseVectors{T, N}, D::NTuple{N, AbstractArray{<:Any, 3}}) where {T, N}
    n = size(v.M, 1)
    nx = size(D[1], 3)
    _check_stack(D, "D", ntuple(_ -> n, Val(N)), ntuple(_ -> n, Val(N)), nx)
    for σ in 1:N
        axes(V[σ]) == axes(D[σ]) ||
            throw(DimensionMismatch(@msg("scf: V[$(σ)] has axes $(string(axes(V[σ]))), D[$(σ)] has $(string(axes(D[σ])))")))
    end
    return nx
end

# The densities `k0:k0+nd-1` of `D` into the block's slots, and the block's matrices `v.J` into the same slices of `V`.
function _load_block!(v::ResponseVectors{T, N}, D::NTuple{N, AbstractArray{<:Any, 3}}, k0::Int, nd::Int) where {T, N}
    for σ in 1:N, k in 1:nd
        _copy_slice!(view(v.D, :, :, _slot(σ, k, nd)), D[σ], _third(D[σ], k0 + k - 1))
    end
    return nothing
end
function _store_block!(V::NTuple{N, AbstractArray{<:Any, 3}}, v::ResponseVectors{T, N}, k0::Int, nd::Int) where {T, N}
    n = size(v.M, 1)
    for σ in 1:N, k in 1:nd
        Vs, x, s = V[σ], _third(V[σ], k0 + k - 1), _slot(σ, k, nd)
        for (j, jj) in zip(1:n, axes(Vs, 2)), (i, ii) in zip(1:n, axes(Vs, 1))
            Vs[ii, jj, x] = v.J[i, j, s]
        end
    end
    return nothing
end

# The densities `g (C_v U C_oᵀ ± C_o Uᵀ C_vᵀ)` of the slices `cols[j0:j0+nd-1]` of `p` into the block's slots.
function _rotation_densities!(v::ResponseVectors{T, N}, p::NTuple{N}, cols::AbstractVector{Int}, j0::Int, nd::Int, g::T, sym::Bool) where {T, N}
    M = v.M
    n = size(M, 1)
    for σ in 1:N, k in 1:nd
        c = cols[j0 + k - 1]
        mul!(v.Y[σ], v.Cv[σ], view(p[σ], :, :, c))
        mul!(M, v.Y[σ], transpose(v.Co[σ]))
        s = _slot(σ, k, nd)
        for j in 1:n, i in 1:n
            v.D[i, j, s] = g * (sym ? M[i, j] + M[j, i] : M[i, j] - M[j, i])
        end
    end
    return nothing
end

# `Ap = Δε p + f C_vᵀ V C_o` of the slices `cols[j0:j0+nd-1]`, `V` the block's matrices in `A`.
function _project_block!(Ap::NTuple{N}, v::ResponseVectors{T, N}, A::Array{T, 3}, p::NTuple{N}, cols::AbstractVector{Int}, j0::Int, nd::Int, f::T) where {T, N}
    for σ in 1:N, k in 1:nd
        c = cols[j0 + k - 1]
        mul!(v.Z[σ], view(A, :, :, _slot(σ, k, nd)), v.Co[σ])
        y, x, Δ = view(Ap[σ], :, :, c), view(p[σ], :, :, c), v.Δε[σ]
        mul!(y, transpose(v.Cv[σ]), v.Z[σ], f, zero(T))
        for i in eachindex(y, x, Δ)
            y[i] += Δ[i] * x[i]
        end
    end
    return nothing
end

# The most densities of a block of (A + B) products whose fitted exchange is formed from orbitals. On benzene/6-31G with
# def2-universal-jkfit a density costs 38 ms so, against 63 ms for one density and 98, 230 for two and seven by `ri_exchange_density!`.
const _ORBITAL_EXCHANGE = 2

# The fitted K of the block's densities `g (C_v p C_oᵀ + h.c.)` into `rws.v.K` when the path forms K from orbitals and the block is small;
# returns whether it did. With `A = C_o`, `B = C_v p`: `2 s (A Bᵀ + B Aᵀ) = U Uᵀ − W Wᵀ` for `U = A + s B` and `W = A − s B`. The factor
# `s = ‖A‖ / ‖B‖` keeps the difference as accurate for a small `p` as for a large one.
_orbital_exchange!(v::ResponseVectors, ::HFBuilder, p, cols, j0::Int, nd::Int, g) = false
_orbital_exchange!(v::ResponseVectors, ::RIBuilder{T, <:RIJ}, p, cols, j0::Int, nd::Int, g) where {T} = false
_orbital_exchange!(v::ResponseVectors, b::KSBuilder, p, cols, j0::Int, nd::Int, g) = !iszero(v.cx) && _orbital_exchange!(v, b.hf, p, cols, j0, nd, g)
_orbital_exchange!(v::ResponseVectors, b::SolvationBuilder, p, cols, j0::Int, nd::Int, g) = _orbital_exchange!(v, b.inner, p, cols, j0, nd, g)
function _orbital_exchange!(
        v::ResponseVectors{T, N}, b::RIBuilder{T, <:Union{RIJK, RIK}}, p::NTuple{N}, cols::AbstractVector{Int}, j0::Int, nd::Int, g::T,
    ) where {T, N}
    (N * nd <= _ORBITAL_EXCHANGE && maximum(C -> size(C, 2), v.Co) <= b.ctx.max_occupied) || return false
    n = size(v.M, 1)
    for σ in 1:N, k in 1:nd
        A, B, U = v.Co[σ], v.Y[σ], v.Z[σ]
        mul!(B, v.Cv[σ], view(p[σ], :, :, cols[j0 + k - 1]))
        K, K2 = view(v.K, :, :, _slot(σ, k, nd)), v.M
        a, w = norm(A), norm(B)
        s = iszero(w) || iszero(a) ? one(T) : a / w
        for i in eachindex(U, A, B)
            U[i] = A[i] + s * B[i]
        end
        ri_exchange!(K, b.ctx, U)
        for i in eachindex(U, A, B)
            U[i] = A[i] - s * B[i]
        end
        ri_exchange!(K2, b.ctx, U)
        f = g / (2 * s)
        for j in 1:n, i in 1:n
            K[i, j] = f * (K[i, j] - K2[i, j])
        end
    end
    return true
end

# `Ap = (A + B) p` for the slices `cols[1:na]` of `p`, in blocks.
function _orbital_product!(Ap::NTuple{N}, rws::ResponseWorkspace{T, N}, p::NTuple{N}, cols::AbstractVector{Int}, na::Int) where {T, N}
    for j0 in 1:rws.v.nblock:na
        nd = min(rws.v.nblock, na - j0 + 1)
        g = N == 1 ? T(2) : one(T)
        _rotation_densities!(rws.v, p, cols, j0, nd, g, true)
        _apply_block!(rws, nd, _orbital_exchange!(rws.v, rws.builder, p, cols, j0, nd, g))
        _project_block!(Ap, rws.v, rws.v.J, p, cols, j0, nd, one(T))
    end
    return nothing
end
_orbital_product!(rws::ResponseWorkspace, na::Int) = _orbital_product!(rws.v.Ap, rws, rws.v.p, rws.v.active, na)

function _check_product(Y::NTuple{N, AbstractArray{T, 3}}, rws::ResponseWorkspace{T, N}, X::NTuple{N, AbstractArray{T, 3}}) where {T, N}
    nv, no, nx = map(A -> size(A, 2), rws.v.Cv), map(A -> size(A, 2), rws.v.Co), size(X[1], 3)
    _check_stack(X, "X", nv, no, nx)
    _check_stack(Y, "Y", nv, no, nx)
    foreach(Base.require_one_based_indexing, X)
    foreach(Base.require_one_based_indexing, Y)
    for σ in 1:N, τ in 1:N
        Base.mightalias(Y[σ], X[τ]) && throw(ArgumentError("scf: the block products need Y and X that share no memory"))
    end
    return nx
end

"""
    orbital_sum_product!(Y::NTuple{N,AbstractArray{T,3}}, rws::ResponseWorkspace{T,N},
                         X::NTuple{N,AbstractArray{T,3}}) -> Y

The block product `Y = (A + B) X` of the linear response of the workspace's result, for every slice `k` of the
`n_v,σ × n_o,σ × nx` arrays `X[σ]`: `Y_σ = (ε_a − ε_i) X_σ + C_vᵀ G_σ[P^(1)] C_o`, with the density `P^(1)` and the operator `G` of
[`solve_response!`](@ref); on a workspace of `triplet = true` the operator of the triplet perturbations. The slices go
through the integrals and the grid in blocks of the workspace's block size, one pass each. The matrix is symmetric.
`X` and `Y` are one-based and must not share memory. Allocates nothing. Throws a `DimensionMismatch` for arrays of another shape
and the errors of [`response_apply!`](@ref).
"""
function orbital_sum_product!(Y::NTuple{N, AbstractArray{T, 3}}, rws::ResponseWorkspace{T, N}, X::NTuple{N, AbstractArray{T, 3}}) where {T, N}
    nx = _check_product(Y, rws, X)
    _orbital_product!(Y, rws, X, 1:nx, nx)
    return Y
end

"""
    orbital_difference_product!(Y::NTuple{N,AbstractArray{T,3}}, rws::ResponseWorkspace{T,N},
                                X::NTuple{N,AbstractArray{T,3}}) -> Y

The block product `Y = (A − B) X` for arrays as [`orbital_sum_product!`](@ref) takes them:
`Y_σ = (ε_a − ε_i) X_σ − c_x C_vᵀ K[N_σ] C_o` with the antisymmetric density `N_σ = C_v X_σ C_oᵀ − C_o X_σᵀ C_vᵀ`. A real antisymmetric density has
neither a Coulomb matrix nor a first-order density on the grid, so the product is the same for singlet and triplet
perturbations, and without exact exchange it is `(ε_a − ε_i) X_σ`. Allocates nothing. Throws what `orbital_sum_product!` throws.
"""
function orbital_difference_product!(Y::NTuple{N, AbstractArray{T, 3}}, rws::ResponseWorkspace{T, N}, X::NTuple{N, AbstractArray{T, 3}}) where {T, N}
    nx = _check_product(Y, rws, X)
    if iszero(rws.v.cx)
        for σ in 1:N
            y, x, Δ = Y[σ], X[σ], rws.v.Δε[σ]
            for k in 1:nx, i in axes(Δ, 2), a in axes(Δ, 1)
                y[a, i, k] = Δ[a, i] * x[a, i, k]
            end
        end
        return Y
    end
    for j0 in 1:rws.v.nblock:nx
        nd = min(rws.v.nblock, nx - j0 + 1)
        _rotation_densities!(rws.v, X, 1:nx, j0, nd, one(T), false)
        _response_k!(rws.v, rws.jkr, rws.src, rws.builder, N * nd, true)
        _project_block!(Y, rws.v, rws.v.K, X, 1:nx, j0, nd, -rws.v.cx)
    end
    return Y
end

# Σ_σ of the dot product of column `c` of `A[σ]` and `B[σ]`.
function _coldot(
        A::Tuple{Array{T, 3}, Vararg{Array{T, 3}, M}}, B::Tuple{Array{T, 3}, Vararg{Array{T, 3}, M}}, c::Int,
    ) where {M, T}
    s = zero(T)
    for σ in eachindex(A)
        a, b = A[σ], B[σ]
        for j in axes(a, 2), i in axes(a, 1)
            s += a[i, j, c] * b[i, j, c]
        end
    end
    return s
end

"""
    solve_response!(U::NTuple{N,AbstractArray{<:Any,3}}, rws::ResponseWorkspace{T,N},
                    rhs::NTuple{N,AbstractArray{<:Any,3}}; tol = 1e-8, maxiter = 50)
        -> (iterations, residual)

Solve `(A + B) U = rhs` for real symmetric perturbations: per spin and right-hand side `x`,
`(ε_a − ε_i) U_ai + (C_vᵀ G_σ[P^(1)] C_o)_ai = rhs_ai` with the response density
`P^(1)_σ = C_v U_σ C_oᵀ + C_o U_σᵀ C_vᵀ` (twice that, the total density, for a restricted result)
and `G` of [`response_apply!`](@ref). `U[σ]` and `rhs[σ]` are `n_v,σ × n_o,σ × nx`, `nx ≤ rws.v.nrhs`,
indexed through their own axes; for the nuclear perturbations `rhs = −Q` of [`response_rhs!`](@ref).

Preconditioned conjugate gradients with the preconditioner `ε_a − ε_i`, each right-hand side its own
recurrence (the operator is symmetric, and positive definite at a stable minimum), from
`U = rhs / (ε_a − ε_i)`; every iteration forms `(A + B) p` for the right-hand sides not yet
converged, in blocks of the workspace's block size, one pass over the integrals each. A right-hand
side is converged when `‖r‖ ≤ tol ‖rhs‖` over both spins. One that is zero, or smaller than `min(16 nao eps(T), tol)` times the largest one of the call, the rounding of those that
vanish by symmetry, has the solution 0. Returns the number of iterations and the largest relative residual. Allocates nothing.

On `DirectJK`, `RIJ` and `RIK` a residual below about 1e-10 cannot be relied on: the density screen of the exact integrals drops terms of 1e-12 whatever
the size of the vector. Vectors scaled to norm one would lift that limit, at 6 to 7 % of the time of a solve for benzene/6-31G on `DirectJK`.

Throws `SCFNotConverged` naming the response when a right-hand side is not converged after
`maxiter` iterations; a `NumericalError` when `pᵀ (A + B) p ≤ 0` (the result is not a minimum); an
`ArgumentError` for `tol ≤ 0` or `maxiter < 0`; and a `DimensionMismatch` for `U` or `rhs` of
another shape, more than `rws.v.nrhs` right-hand sides, or `U` and `rhs` with different axes.
"""
function solve_response!(
        U::NTuple{N, AbstractArray{<:Any, 3}}, rws::ResponseWorkspace{T, N}, rhs::NTuple{N, AbstractArray{<:Any, 3}};
        tol::Real = 1.0e-8, maxiter::Int = 50,
    ) where {T, N}
    v = rws.v
    nx, na = _start_response!(v, U, rhs, tol, maxiter)
    _orbital_product!(rws, na)
    _first_residual!(v, na)
    it = 0
    while true
        na = _active!(v, nx, tol)
        (iszero(na) || it >= maxiter) && break
        it += 1
        _orbital_product!(rws, na)
        _conjugate_step!(v, na)
    end
    return (it, _finish_response!(U, v, nx, tol, maxiter))
end

# The checks of `solve_response!`, the right-hand sides into `v.r`, those at the level of rounding set to zero, and `x = p = rhs / Δε`; returns the number of right-hand sides and
# that of the nonzero ones, whose columns are in `v.active`.
function _start_response!(
        v::ResponseVectors{T, N}, U::NTuple{N, AbstractArray{<:Any, 3}}, rhs::NTuple{N, AbstractArray{<:Any, 3}}, tol::Real, maxiter::Int,
    ) where {T, N}
    tol > 0 || throw(ArgumentError(@msg("scf: the response needs tol > 0, got $(Float64(tol))")))
    maxiter >= 0 || throw(ArgumentError(@msg("scf: the response needs maxiter ≥ 0, got $(maxiter)")))
    nv, no = map(A -> size(A, 2), v.Cv), map(A -> size(A, 2), v.Co)
    nx = size(rhs[1], 3)
    nx <= v.nrhs || throw(DimensionMismatch(@msg("scf: $(nx) right-hand sides, above nrhs = $(v.nrhs) of the ResponseWorkspace")))
    _check_stack(rhs, "rhs", nv, no, nx)
    for σ in 1:N
        axes(U[σ]) == axes(rhs[σ]) ||
            throw(DimensionMismatch(@msg("scf: U[$(σ)] has axes $(string(axes(U[σ]))), rhs[$(σ)] has $(string(axes(rhs[σ])))")))
    end
    x, r, p = v.x, v.r, v.p
    for σ in 1:N, c in 1:nx
        _copy_slice!(view(r[σ], :, :, c), rhs[σ], _third(rhs[σ], c))
    end
    largest = zero(T)
    for c in 1:nx
        v.bnorm[c] = sqrt(_coldot(r, r, c))
        largest = max(largest, v.bnorm[c])
    end
    cut = min(16 * size(v.M, 1) * eps(T), T(tol))
    for c in 1:nx
        v.bnorm[c] > cut * largest && continue
        v.bnorm[c] = zero(T)
        for σ in 1:N
            fill!(view(r[σ], :, :, c), zero(T))
        end
    end
    na = 0
    for c in 1:nx
        for σ in 1:N
            pc, xc, rc, Δ = view(p[σ], :, :, c), view(x[σ], :, :, c), view(r[σ], :, :, c), v.Δε[σ]
            for i in eachindex(pc, xc, rc, Δ)
                pc[i] = rc[i] / Δ[i]
                xc[i] = pc[i]
            end
        end
        iszero(v.bnorm[c]) && continue
        na += 1
        v.active[na] = c
    end
    return (nx, na)
end

# `r = rhs − (A + B) x`, `z = r / Δε` and `p = z` for the first `na` active columns.
function _first_residual!(v::ResponseVectors{T, N}, na::Int) where {T, N}
    r, z, p = v.r, v.z, v.p
    for j in 1:na
        c = v.active[j]
        for σ in 1:N
            rc, Ap = view(r[σ], :, :, c), view(v.Ap[σ], :, :, c)
            for i in eachindex(rc, Ap)
                rc[i] -= Ap[i]
            end
        end
        _precondition!(v, c)
        v.rz[c] = _coldot(r, z, c)
        for σ in 1:N
            pc, zc = view(p[σ], :, :, c), view(z[σ], :, :, c)
            for i in eachindex(pc, zc)
                pc[i] = zc[i]
            end
        end
    end
    return nothing
end

# One step of the conjugate gradients for the first `na` active columns, with `(A + B) p` in `v.Ap`.
function _conjugate_step!(v::ResponseVectors{T, N}, na::Int) where {T, N}
    x, r, z, p = v.x, v.r, v.z, v.p
    for j in 1:na
        c = v.active[j]
        pAp = _coldot(p, v.Ap, c)
        pAp > 0 || throw(
            NumericalError(@msg("scf: the response operator is not positive definite (pᵀ(A + B)p = $(Float64(pAp))): the SCF result is not a minimum"))
        )
        α = v.rz[c] / pAp
        for σ in 1:N
            xc, rc, pc, Ap = view(x[σ], :, :, c), view(r[σ], :, :, c), view(p[σ], :, :, c), view(v.Ap[σ], :, :, c)
            for i in eachindex(xc, rc, pc, Ap)
                xc[i] += α * pc[i]
                rc[i] -= α * Ap[i]
            end
        end
        _precondition!(v, c)
        rz = _coldot(r, z, c)
        β = rz / v.rz[c]
        v.rz[c] = rz
        for σ in 1:N
            pc, zc = view(p[σ], :, :, c), view(z[σ], :, :, c)
            for i in eachindex(pc, zc)
                pc[i] = zc[i] + β * pc[i]
            end
        end
    end
    return nothing
end

# The solutions into `U`; returns the largest relative residual and throws when a column is above `tol`.
function _finish_response!(U::NTuple{N, AbstractArray{<:Any, 3}}, v::ResponseVectors{T, N}, nx::Int, tol::Real, maxiter::Int) where {T, N}
    res = _max_residual(v, nx)
    iszero(_active!(v, nx, tol)) || throw(
        SCFNotConverged(@msg("response: not converged after $(maxiter) iterations, relative residual $(Float64(res)) above tol = $(Float64(tol))"))
    )
    for σ in 1:N
        Us = U[σ]
        for c in 1:nx
            _copy_out!(Us, v.x[σ], c)
        end
    end
    return res
end

# z = r / Δε for column `c`.
function _precondition!(v::ResponseVectors{T, N}, c::Int) where {T, N}
    for σ in 1:N
        zc, rc, Δ = view(v.z[σ], :, :, c), view(v.r[σ], :, :, c), v.Δε[σ]
        for i in eachindex(zc, rc, Δ)
            zc[i] = rc[i] / Δ[i]
        end
    end
    return nothing
end

# The columns of `1:nx` not converged at `tol` into `rws.v.active`; returns their count.
function _active!(v::ResponseVectors, nx::Int, tol::Real)
    na = 0
    for c in 1:nx
        sqrt(_coldot(v.r, v.r, c)) <= tol * v.bnorm[c] && continue
        na += 1
        v.active[na] = c
    end
    return na
end

# The largest relative residual `‖r‖ / ‖rhs‖` over the nonzero right-hand sides.
function _max_residual(v::ResponseVectors{T}, nx::Int) where {T}
    res = zero(T)
    for c in 1:nx
        b = v.bnorm[c]
        iszero(b) && continue
        res = max(res, sqrt(_coldot(v.r, v.r, c)) / b)
    end
    return res
end

# Column `c` of `x` into slice `c` of `U`, through the axes of `U`.
function _copy_out!(U::AbstractArray{<:Any, 3}, x::Array{T, 3}, c::Int) where {T}
    k = _third(U, c)
    for (j, jj) in zip(axes(x, 2), axes(U, 2)), (i, ii) in zip(axes(x, 1), axes(U, 1))
        U[ii, jj, k] = x[i, j, c]
    end
    return nothing
end

"""
    response_rhs!(Q::NTuple{N,AbstractArray{<:Any,3}}, rws::ResponseWorkspace{T,N},
                  Fx::NTuple{N,AbstractArray{<:Any,3}}, Sx::AbstractArray{<:Any,3}) -> Q

The right-hand side of the nuclear perturbations, per spin and perturbation `x`:
`Q^x = C_vᵀ F^x C_o − (C_vᵀ S^x C_o) diag(ε_o) + C_vᵀ G_σ[−C_o S^x_oo C_oᵀ] C_o` with
`S^x_oo = C_oᵀ S^x C_o`, `F^x = Fx[σ][:, :, x]` the fixed-density derivative of the Fock matrix of
spin `σ` and `S^x = Sx[:, :, x]` that of the overlap; the occupied–occupied density goes through
[`response_apply!`](@ref)'s operator, in blocks. `Q[σ]` is `n_v,σ × n_o,σ × nx`, the slices of
`Fx[σ]` and `Sx` `nao × nao`, every array indexed through its own axes. The orbital response then
solves `(A + B) U = −Q` ([`solve_response!`](@ref)). Allocates nothing.

Throws a `DimensionMismatch` for arrays of another shape or with different numbers of
perturbations, and the errors of the operator.
"""
function response_rhs!(
        Q::NTuple{N, AbstractArray{<:Any, 3}}, rws::ResponseWorkspace{T, N}, Fx::NTuple{N, AbstractArray{<:Any, 3}},
        Sx::AbstractArray{<:Any, 3},
    ) where {T, N}
    n = size(rws.v.M, 1)
    nx = size(Sx, 3)
    nn = ntuple(_ -> n, Val(N))
    _check_stack((Sx,), "Sx", (n,), (n,), nx)
    _check_stack(Fx, "Fx", nn, nn, nx)
    _check_stack(Q, "Q", map(A -> size(A, 2), rws.v.Cv), map(A -> size(A, 2), rws.v.Co), nx)
    g = N == 1 ? T(2) : one(T)
    M = rws.v.M
    for k0 in 1:rws.v.nblock:nx
        nd = min(rws.v.nblock, nx - k0 + 1)
        for σ in 1:N, k in 1:nd
            Co, Cv, Z, Svo = rws.v.Co[σ], rws.v.Cv[σ], rws.v.Z[σ], rws.v.Svo[σ]
            _copy_slice!(M, Sx, _third(Sx, k0 + k - 1))
            mul!(Z, M, Co)
            mul!(rws.v.Soo[σ], transpose(Co), Z)
            mul!(Svo, transpose(Cv), Z)
            mul!(rws.v.Y[σ], Co, rws.v.Soo[σ])
            mul!(view(rws.v.D, :, :, _slot(σ, k, nd)), rws.v.Y[σ], transpose(Co), -g, zero(T))
            _copy_slice!(M, Fx[σ], _third(Fx[σ], k0 + k - 1))
            mul!(Z, M, Co)
            A = rws.v.Avo[σ]
            mul!(A, transpose(Cv), Z)
            εo = rws.v.εo[σ]
            Qs, x = Q[σ], _third(Q[σ], k0 + k - 1)
            for (i, ii) in zip(axes(εo, 1), axes(Qs, 2)), (a, aa) in zip(axes(A, 1), axes(Qs, 1))
                Qs[aa, ii, x] = A[a, i] - Svo[a, i] * εo[i]
            end
        end
        _apply_block!(rws, nd)
        for σ in 1:N, k in 1:nd
            Z, A = rws.v.Z[σ], rws.v.Avo[σ]
            mul!(Z, view(rws.v.J, :, :, _slot(σ, k, nd)), rws.v.Co[σ])
            mul!(A, transpose(rws.v.Cv[σ]), Z)
            Qs, x = Q[σ], _third(Q[σ], k0 + k - 1)
            for (i, ii) in zip(axes(A, 2), axes(Qs, 2)), (a, aa) in zip(axes(A, 1), axes(Qs, 1))
                Qs[aa, ii, x] += A[a, i]
            end
        end
    end
    return Q
end

"""
    perturbed_density!(Px::NTuple{N,AbstractArray{<:Any,3}}, rws::ResponseWorkspace{T,N},
                       U::NTuple{N,AbstractArray{<:Any,3}}, Sx::AbstractArray{<:Any,3}) -> Px

The first-order densities `P^x_σ = −C_o S^x_oo C_oᵀ + C_v U^x C_oᵀ + C_o U^xᵀ C_vᵀ` of the orbital
responses `U[σ][:, :, x]` and the overlap derivatives `S^x = Sx[:, :, x]`, per spin of an
unrestricted result and as the total (twice that) of a restricted one. `Px[σ]` and the slices of
`Sx` are `nao × nao`, `U[σ]` `n_v,σ × n_o,σ`, every array indexed through its own axes. Allocates
nothing. Throws a `DimensionMismatch` for arrays of another shape or with different numbers of
perturbations.
"""
function perturbed_density!(
        Px::NTuple{N, AbstractArray{<:Any, 3}}, rws::ResponseWorkspace{T, N}, U::NTuple{N, AbstractArray{<:Any, 3}},
        Sx::AbstractArray{<:Any, 3},
    ) where {T, N}
    n = size(rws.v.M, 1)
    nx = size(Sx, 3)
    nn = ntuple(_ -> n, Val(N))
    _check_stack((Sx,), "Sx", (n,), (n,), nx)
    _check_stack(Px, "Px", nn, nn, nx)
    _check_stack(U, "U", map(A -> size(A, 2), rws.v.Cv), map(A -> size(A, 2), rws.v.Co), nx)
    g = N == 1 ? T(2) : one(T)
    M = rws.v.M
    for σ in 1:N, k in 1:nx
        Co, Cv, Z, Y, A = rws.v.Co[σ], rws.v.Cv[σ], rws.v.Z[σ], rws.v.Y[σ], rws.v.Avo[σ]
        _copy_slice!(M, Sx, _third(Sx, k))
        mul!(Z, M, Co)
        mul!(rws.v.Soo[σ], transpose(Co), Z)
        _copy_slice!(A, U[σ], _third(U[σ], k))
        # Y = C_v U − ½ C_o S^x_oo, so that P^x = Y C_oᵀ + C_o Yᵀ.
        mul!(Y, Cv, A)
        mul!(Y, Co, rws.v.Soo[σ], -T(0.5), one(T))
        mul!(M, Y, transpose(Co))
        Ps, x = Px[σ], _third(Px[σ], k)
        for (j, jj) in zip(1:n, axes(Ps, 2)), (i, ii) in zip(1:n, axes(Ps, 1))
            Ps[ii, jj, x] = g * (M[i, j] + M[j, i])
        end
    end
    return Px
end

"""
    energy_weighted_derivative!(Wx::NTuple{N,AbstractArray{<:Any,3}}, rws::ResponseWorkspace{T,N},
                                Px::NTuple{N,AbstractArray{<:Any,3}}, Fx::NTuple{N,AbstractArray{<:Any,3}}) -> Wx

The first-order energy-weighted densities
`W^x_σ = P^x_σ F_σ P_σ + P_σ F^(x)_σ P_σ + P_σ F_σ P^x_σ` with `F^(x)_σ = F^x_σ + G_σ[P^x]`, from the
first-order densities `Px` of [`perturbed_density!`](@ref) and the fixed-density Fock derivatives
`Fx`; per spin of an unrestricted result and as the total of a restricted one (whose `Px` is the
total and whose `Fx` is that of one spin). `G[P^x]` is [`response_apply!`](@ref)'s operator, in
blocks. Every array is `nao × nao × nx`, indexed through its own axes. Allocates nothing. Throws a
`DimensionMismatch` for arrays of another shape or with different numbers of perturbations, and the
errors of the operator.
"""
function energy_weighted_derivative!(
        Wx::NTuple{N, AbstractArray{<:Any, 3}}, rws::ResponseWorkspace{T, N}, Px::NTuple{N, AbstractArray{<:Any, 3}},
        Fx::NTuple{N, AbstractArray{<:Any, 3}},
    ) where {T, N}
    n = size(rws.v.M, 1)
    nx = size(Px[1], 3)
    nn = ntuple(_ -> n, Val(N))
    _check_stack(Px, "Px", nn, nn, nx)
    _check_stack(Fx, "Fx", nn, nn, nx)
    _check_stack(Wx, "Wx", nn, nn, nx)
    g = N == 1 ? T(2) : one(T)
    M = rws.v.M
    for k0 in 1:rws.v.nblock:nx
        nd = min(rws.v.nblock, nx - k0 + 1)
        for σ in 1:N, k in 1:nd
            _copy_slice!(view(rws.v.D, :, :, _slot(σ, k, nd)), Px[σ], _third(Px[σ], k0 + k - 1))
        end
        _apply_block!(rws, nd)
        for σ in 1:N, k in 1:nd
            s = _slot(σ, k, nd)
            Co, Z, Y = rws.v.Co[σ], rws.v.Z[σ], rws.v.Y[σ]
            Fs, Ps, Ws = Fx[σ], Px[σ], Wx[σ]
            x = k0 + k - 1
            # M = F^x + G[P^x], then g C_o (C_oᵀ M C_o) C_oᵀ into the K slot.
            _copy_slice!(M, Fs, _third(Fs, x))
            G = view(rws.v.J, :, :, s)
            for i in eachindex(M, G)
                M[i] += G[i]
            end
            mul!(Z, M, Co)
            mul!(rws.v.Soo[σ], transpose(Co), Z)
            mul!(Y, Co, rws.v.Soo[σ])
            W = view(rws.v.K, :, :, s)
            mul!(W, Y, transpose(Co), g, zero(T))
            # X = P^x F C_o C_oᵀ, added with its transpose.
            _copy_slice!(M, Ps, _third(Ps, x))
            mul!(Z, M, rws.v.FCo[σ])
            mul!(M, Z, transpose(Co))
            xx = _third(Ws, x)
            for (j, jj) in zip(1:n, axes(Ws, 2)), (i, ii) in zip(1:n, axes(Ws, 1))
                Ws[ii, jj, xx] = W[i, j] + M[i, j] + M[j, i]
            end
        end
    end
    return Wx
end
