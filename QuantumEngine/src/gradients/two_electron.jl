# The two-electron gradient on every J/K path of the SCF: exact J and K in one integral-direct pass,
# and the density-fitted terms (RI-J, RI-K) by the three- and two-center derivative kernels.

"""
    RIGradientWorkspace{T,C}
    RIGradientWorkspace(ctx::RIContext{T}, nocc_max::Integer; nworkers::Integer = 1, memory_limit_bytes::Integer = 512_000_000)

The buffers of the density-fitted two-electron gradient on the context `ctx`, which must be built
with `deriv_order = 1`: the packed density and the fit vectors `γ` and `d`, the two-center weight
`Γ2`, the exchange metric `V^{-1}` (`Vinvhalf²`, the pseudo-inverse of the exchange fit) and, for each
of two spin channels, the orbital pair integrals `R` and the fitted pairs `D = R V^{-1}`
(`nocc_max² × naux`; a result of fewer orbitals `n` takes the first `n² naux` numbers), the scaled occupied orbitals (`nao × nocc_max`) and the weight block
of the three-center derivative, which runs on `nworkers` workers (at most 24). `close` stops them and closes the context.

The weight block holds the columns of a block of consecutive auxiliary shells, the widest blocks that
fit `memory_limit_bytes` together with the other buffers (and with the packed three-center tensor of
an in-core `ctx`). A direct `ctx` computes the three-center integrals of each block twice, in the
fitting pass and in the derivative pass; an in-core one reads its tensor. The gradient does not
depend on the block widths except through summation order, nor on `nocc_max` while the blocks stay the same.

Throws an `ArgumentError` for a `ctx` with `deriv_order = 0`, `nocc_max < 0`, and a
`memory_limit_bytes` that cannot hold the buffers and one auxiliary shell, naming the bytes needed.
"""
struct RIGradientWorkspace{T <: AbstractFloat, C <: RIContext{T}, W <: ThreeCenterGradientWorkspace{T}}
    ctx::C
    three::W
    eri::ERIWorkspace{T}
    nocc_max::Int
    blocks::Vector{UnitRange{Int}}
    cols::Vector{UnitRange{Int}}
    Sblk::Matrix{T}
    Gblk::Matrix{T}
    pp::Vector{T}
    gamma::Vector{T}
    d::Vector{T}
    t::Vector{T}
    Gamma2::Matrix{T}
    Vm::Matrix{T}
    R::NTuple{2, Vector{T}}
    D::NTuple{2, Vector{T}}
    Cs::NTuple{2, Matrix{T}}
    Tmp::Matrix{T}
    M::Matrix{T}
end

# The bytes of every buffer except the weight block and its integral block.
function _ri_fixed_bytes(::Type{T}, nao::Int, naux::Int, nocc::Int, in_core::Bool) where {T}
    np = nao * (nao + 1) ÷ 2
    n2 = nocc * nocc
    vm = nocc > 0 ? naux^2 : 0
    nel = 2 * naux^2 + vm + 4 * n2 * naux + 3 * nao * nocc + nao^2 + np + 3 * naux
    in_core && (nel += np * naux)
    return widemul(nel, sizeof(T))
end

# The largest number of functions of one auxiliary shell.
widest_shell(aux::BasisSet) = maximum(sh -> ncart(sh.l), aux.shells; init = 1)

# The auxiliary shells split into blocks of consecutive shells of at most `maxcols` functions: the shell
# ranges and the function ranges.
function _ri_blocks(aux::BasisSet, maxcols::Int)
    blocks, cols = UnitRange{Int}[], UnitRange{Int}[]
    sh = aux.shells
    last_function(s) = sh[s].ao_offset + ncart(sh[s].l)
    s0, w0 = 1, 0
    for s in eachindex(sh)
        nc = ncart(sh[s].l)
        if w0 > 0 && w0 + nc > maxcols
            push!(blocks, s0:(s - 1))
            push!(cols, (sh[s0].ao_offset + 1):last_function(s - 1))
            s0, w0 = s, 0
        end
        w0 += nc
    end
    if w0 > 0
        push!(blocks, s0:length(sh))
        push!(cols, (sh[s0].ao_offset + 1):last_function(length(sh)))
    end
    return blocks, cols
end

function RIGradientWorkspace(ctx::RIContext{T}, nocc_max::Integer; nworkers::Integer = 1, memory_limit_bytes::Integer = 512_000_000) where {T <: AbstractFloat}
    ctx.eng.pairs.deriv_order == 1 ||
        throw(ArgumentError("gradients: the RI gradient needs an RIContext built with deriv_order = 1"))
    nocc_max >= 0 || throw(ArgumentError(@msg("gradients: nocc_max must be ≥ 0, got $(nocc_max)")))
    bs, aux = ctx.eng.basis, ctx.aux
    nao, naux, nocc = bs.nao, aux.nao, Int(nocc_max)
    np = nao * (nao + 1) ÷ 2
    fixed = _ri_fixed_bytes(T, nao, naux, nocc, ctx.in_core)
    percol = widemul(np, sizeof(T)) * (ctx.in_core ? 1 : 2)
    widest = widest_shell(aux)
    need = fixed + percol * widest
    need <= memory_limit_bytes ||
        throw(ArgumentError(@msg("gradients: the RI gradient needs at least $(Int(need)) bytes, above memory_limit_bytes = $(Int(memory_limit_bytes))")))
    maxcols = Int(min((memory_limit_bytes - fixed) ÷ percol, naux))
    blocks, cols = _ri_blocks(aux, maxcols)
    wmax = maximum(length, cols; init = 0)
    pairs() = zeros(T, nocc * nocc * naux)
    three = ThreeCenterGradientWorkspace(ctx; nworkers = min(Int(nworkers), _GRAD_CHUNKS))
    return RIGradientWorkspace{T, typeof(ctx), typeof(three)}(
        ctx, three, ERIWorkspace(ctx.eng, aux), nocc, blocks, cols,
        ctx.in_core ? zeros(T, 0, 0) : zeros(T, np, wmax), zeros(T, np, wmax), zeros(T, np), zeros(T, naux), zeros(T, naux),
        zeros(T, naux), zeros(T, naux, naux), nocc > 0 ? zeros(T, naux, naux) : zeros(T, 0, 0),
        (pairs(), pairs()), (pairs(), pairs()),
        (zeros(T, nao, nocc), zeros(T, nao, nocc)), zeros(T, nao, nocc), zeros(T, nao, nao),
    )
end

function Base.close(ws::RIGradientWorkspace)
    close(ws.three)
    close(ws.ctx)
    return nothing
end

"""
    TwoElectronGradientWorkspace(b::HFBuilder{T}, bs::BasisSet{T}; a_x = 1, nworkers = 1, memory_limit_bytes = 512_000_000)

The workspace of [`two_electron_gradient!`](@ref) for the J/K path of the Fock builder `b` of the
SCF run on `bs`: an engine with first derivatives and its `ERIGradientWorkspace` for the exact part
(all of `PackedJK` and `DirectJK`, the exact K of `RIJ`, the exact J of `RIK`), and for the three RI
paths an [`RIGradientWorkspace`](@ref) on a context with first derivatives over the builder's
auxiliary basis set and its `max_occupied`. One part runs on `nworkers` workers (at most 24): the exact part where the path has one at the exchange fraction `a_x`,
else the three-center derivative. An in-core context builds its integrals on `nworkers` workers as well, before that part's workers start.
`close` stops the workers and closes the context.
"""
struct TwoElectronGradientWorkspace{T <: AbstractFloat, X <: ERIGradientWorkspace{T}, R <: RIGradientWorkspace{T}}
    path::JKPath{T}
    exact::Vector{X}        # one element for a path with an exact part, else none
    ri::Vector{R}           # one element for a density-fitted path, else none
end

function TwoElectronGradientWorkspace(
        b::HFBuilder{T}, bs::BasisSet{T}; a_x::Real = 1, nworkers::Integer = 1, memory_limit_bytes::Integer = 512_000_000
    ) where {T <: AbstractFloat}
    path = b.path
    w = min(Int(nworkers), _GRAD_CHUNKS)
    exact_part = !all(iszero, _exact_share(path, T(a_x)))
    ri = [_fitted_workspace(path, aux, bs, size(b.Cs[1], 2), w, exact_part ? 1 : w, memory_limit_bytes) for aux in path.aux]
    exact = [
        ERIGradientWorkspace(isempty(ri) ? MDEngine(bs; deriv_order = 1) : ri[1].ctx.eng; nworkers = exact_part ? w : 1) for _ in 1:!(_fits_j(path) && _fits_k(path))
    ]
    return _two_electron_parts(path, exact, ri)
end
_two_electron_parts(path::JKPath{T}, exact::Vector{X}, ri::Vector{R}) where {T, X, R} = TwoElectronGradientWorkspace{T, X, R}(path, exact, ri)

# The workspace of the density-fitted part for `nocc` occupied orbitals: `nworkers` build the integrals of an in-core context, `share` form the derivative.
function _fitted_workspace(path::JKPath{T}, aux::BasisSet{T}, bs::BasisSet{T}, nocc::Int, nworkers::Int, share::Int, memory_limit_bytes::Integer) where {T}
    # The tensor is held in core only when it fits together with the gradient buffers; otherwise the
    # context recomputes its integrals per block.
    np = bs.nao * (bs.nao + 1) ÷ 2
    need = _ri_fixed_bytes(T, bs.nao, aux.nao, nocc, true) + widemul(np, sizeof(T)) * widest_shell(aux)
    limit = need <= memory_limit_bytes ? Int(memory_limit_bytes) : 0
    # An in-core context builds its tensor on workers that it stops; a direct one would keep them.
    ctx = RIContext(bs, aux; nworkers = limit > 0 ? nworkers : 1, path.relative_cutoff, deriv_order = 1, max_occupied = 0, memory_limit_bytes = limit)
    return RIGradientWorkspace(ctx, nocc; nworkers = share, memory_limit_bytes)
end

function Base.close(ws::TwoElectronGradientWorkspace)
    foreach(close, ws.exact)
    foreach(close, ws.ri)
    return nothing
end

"""
    two_electron_gradient!(G::AbstractMatrix{T}, ws::TwoElectronGradientWorkspace{T}, scf::SCFResult, a_x::Real) -> G

Add to `G` (`natom × 3`) the gradient of the two-electron energy of the converged `scf` at fixed
density and orbitals, with the exchange fraction `a_x` (`exact_exchange(builder)`), on the J/K path
of `ws`; the nuclei move with their basis functions. The energy differentiated is the one the
builder of that path evaluates:

- `PackedJK`, `DirectJK`: exact J and `a_x` K, one pass of `eri_gradient_contract!`.
- `RIJ`: density-fitted J, `E_J = ½ γᵀ V⁺ γ` with `γ_A = Σ P_μν (μν|A)` and the pseudo-inverse metric
  `V⁺` of `RI_J_METRIC_CUTOFF`, and exact K (`coulomb = 0` in one pass).
- `RIJK`: density-fitted J and K.
- `RIK`: exact J and density-fitted K.

The density-fitted K is `E_K = −a_x f Σ_σ Σ_ij r_ijᵀ V⁻ r_ij` over the orbitals `√(n_k/g) C_k` of each
spin channel (`g = 2`, `f = 1` restricted; `g = 1`, `f = ½` unrestricted; `r_ij[A] = (ij|A)`, `V⁻` the
pseudo-inverse of `RI_INVSQRT_CUTOFF`), which is the exchange energy of `SCF.fock!` on these paths. The
derivative treats `V⁻` as the inverse of the metric: the eigenvalues it discards (below the cutoff) add
a projector term that the gradient omits, and the J term treats `V⁺` (cutoff `RI_J_METRIC_CUTOFF`) the same way. With `a_x = 0` the K term is skipped.

The exchange metric also discards the eigenvalues at or below `relative_cutoff · λ_max`
([`RI_RELATIVE_CUTOFF`](@ref QuantumEngine.Integrals.RI_RELATIVE_CUTOFF) by default). The omitted projector term is measured, not derived:
at the default cut (2 eigenvalues of `def2-universal-jkfit` discarded on water, 1e-10 of the largest)
the gradient agrees with 7-point finite differences of the fitted energy to 4.7e-9 Ha/bohr (water and OH,
6-31G*; 1.1e-7 without the cut); a larger cut makes the term matter
(`gradients_two_electron_tests.jl`, "two-electron gradient: default cut" asserts 1e-8).

Throws an `ArgumentError` when `scf` has more occupied orbitals in a channel than the workspace's
`nocc_max`, and a `DimensionMismatch` for a `G` or an `scf` of another size.
"""
function two_electron_gradient!(
        G::AbstractMatrix{T}, ws::TwoElectronGradientWorkspace{T}, scf::SCFResult, a_x::Real
    ) where {T <: AbstractFloat}
    ax = T(a_x)
    coulomb, exx = _exact_share(ws.path, ax)
    if !(iszero(coulomb) && iszero(exx))
        exact = ws.exact[1]
        eri_gradient_contract!(G, exact, exact.eng, scf.density; exx, coulomb)
    end
    do_j, do_k = _fits_j(ws.path), _fits_k(ws.path) && !iszero(ax)
    do_j || do_k || return G
    return _ri_gradient!(G, ws.ri[1], scf, ax, do_j, do_k)
end

# The electron count of a full orbital and the weight `f` of one channel's exchange.
_channel_weight(::RestrictedReference, ::Type{T}) where {T} = (2, one(T))
_channel_weight(::UnrestrictedReference, ::Type{T}) where {T} = (1, inv(T(2)))

# The density-fitted terms of one SCF result: J (`do_j`) and K (`do_k`) in one sweep of the
# three-center derivative over the auxiliary blocks. `V⁺` and `V⁻` are differentiated as inverses
# of the metric: the derivative of the projector onto the kept eigenvectors is not included. Its
# size is measured (≤ 4.7e-9 Ha/bohr against finite differences at the default relative cutoff of
# the exchange metric on water and OH, 6-31G*), and the "default cut" test fails if a larger cut
# makes it matter.
function _ri_gradient!(G::AbstractMatrix{T}, ws::RIGradientWorkspace{T}, scf::SCFResult, a_x::T, do_j::Bool, do_k::Bool) where {T}
    nao = ws.ctx.eng.basis.nao
    Base.require_one_based_indexing(scf.density...)
    nsp = length(scf.density)
    for σ in 1:nsp
        size(scf.density[σ]) == (nao, nao) ||
            throw(DimensionMismatch(@msg("gradients: the density must be $(nao) × $(nao), got $(size(scf.density[σ], 1)) × $(size(scf.density[σ], 2))")))
    end
    g, f = _channel_weight(scf.reference, T)
    wK = a_x * f
    nk = (0, 0)
    if do_k
        n1 = _scaled_orbitals!(ws.Cs[1], scf.mo_coefficients[1], scf.occupations[1], g)
        n2 = nsp == 2 ? _scaled_orbitals!(ws.Cs[2], scf.mo_coefficients[2], scf.occupations[2], g) : 0
        nk = (n1, n2)
    end
    do_j && _pack_densities!(ws.pp, scf.density)
    _fit_pass!(ws, do_j, nk)
    _fit_solve!(ws, do_j, nk, wK)
    _weight_pass!(G, ws, do_j, nk, wK)
    ri_two_center_gradient!(G, ws.ctx, ws.Gamma2)
    return G
end

# `Cs` = the orbitals of positive occupation scaled by `√(n/g)`, then zero columns, through the axes of
# `C`; returns the count of occupied orbitals.
function _scaled_orbitals!(Cs::Matrix{T}, C::AbstractMatrix, occ::AbstractVector, g::Int) where {T}
    fill!(Cs, zero(T))
    col = 0
    for (j, k) in zip(axes(C, 2), eachindex(occ))
        o = T(occ[k])
        o > 0 || continue
        col += 1
        col <= size(Cs, 2) ||
            throw(ArgumentError(@msg("gradients: the SCF result has more than the $(size(Cs, 2)) occupied orbitals the workspace holds")))
        s = sqrt(o / T(g))
        for (μ, i) in zip(axes(Cs, 1), axes(C, 1))
            Cs[μ, col] = T(C[i, j]) * s
        end
    end
    return col
end

# The packed lower triangle of the summed densities, `2P` off the diagonal (the layout of `ri_coulomb!`).
function _pack_densities!(pp::Vector{T}, Ps::Tuple) where {T}
    fill!(pp, zero(T))
    n = size(Ps[1], 1)
    for P in Ps
        p = 0
        for μ in 1:n, ν in 1:μ
            p += 1
            v = P[μ, ν]
            pp[p] += μ == ν ? v : 2v
        end
    end
    return pp
end

# The packed three-center columns of block `b`: a view of the in-core tensor, or the block computed.
function _block_columns(ws::RIGradientWorkspace, b::Int)
    cols = ws.cols[b]
    ctx = ws.ctx
    ctx.in_core && return view(ctx.B, :, cols)
    Sv = view(ws.Sblk, :, 1:length(cols))
    three_center_block!(Sv, ws.eri, ctx.eng, ctx.aux, ws.blocks[b])
    return Sv
end

# M[μ, ν] = M[ν, μ] = B[pair_index(μ, ν), k].
function _unpack_pair_column!(M::Matrix{T}, B::AbstractMatrix{T}, k::Int) where {T}
    p = 0
    for μ in axes(M, 1), ν in 1:μ
        p += 1
        M[μ, ν] = B[p, k]
        M[ν, μ] = B[p, k]
    end
    return M
end

# The `k`-th `m × n` matrix of the storage `v`. The buffers of the orbitals take the number of the result at hand and not the largest one
# they have room for: the inverse fitting metric amplifies the rounding of the products, which depends on their sizes.
_slice(v::Vector, m::Int, n::Int, k::Int = 1) = reshape(view(v, ((k - 1) * m * n + 1):(k * m * n)), m, n)

# `C = α op(A) op(B) + β C` where one of them is a `_slice`. For such a type `mul!` finds out at run time that BLAS can take it, and its
# other branch does not compile into a trimmed program.
_product!(C::AbstractMatrix{T}, tA::Char, A::AbstractMatrix{T}, tB::Char, B::AbstractMatrix{T}, α::T = one(T), β::T = zero(T)) where {T} =
    BLAS.gemm!(tA, tB, α, A, B, β, C)

# γ = Bᵀ P_packed (J) and the orbital pair integrals `R_A = Csᵀ B_A Cs` (K) over every block.
function _fit_pass!(ws::RIGradientWorkspace{T}, do_j::Bool, nk::NTuple{2, Int}) where {T}
    (do_j || nk[1] > 0 || nk[2] > 0) || return nothing
    for b in eachindex(ws.blocks)
        Bb = _block_columns(ws, b)
        cols = ws.cols[b]
        do_j && mul!(view(ws.gamma, cols), transpose(Bb), ws.pp)
        for σ in 1:2
            n = nk[σ]
            n > 0 || continue
            Cs, Tmp = view(ws.Cs[σ], :, 1:n), view(ws.Tmp, :, 1:n)
            for (k, A) in enumerate(cols)
                _unpack_pair_column!(ws.M, Bb, k)
                mul!(Tmp, ws.M, Cs)
                _product!(_slice(ws.R[σ], n, n, A), 'T', Cs, 'N', Tmp)
            end
        end
    end
    return nothing
end

# d = V⁺γ and `Γ2 = −½ d dᵀ` (J); `D = R V⁻` and `Γ2 += a_x f Dᵀ D` (K).
function _fit_solve!(ws::RIGradientWorkspace{T}, do_j::Bool, nk::NTuple{2, Int}, wK::T) where {T}
    ctx = ws.ctx
    Γ2 = ws.Gamma2
    if do_j
        mul!(ws.t, transpose(ctx.metric_vectors), ws.gamma)
        for k in eachindex(ws.t, ctx.inv_metric)
            ws.t[k] *= ctx.inv_metric[k]
        end
        mul!(ws.d, ctx.metric_vectors, ws.t)
        mul!(Γ2, ws.d, transpose(ws.d), -inv(T(2)), zero(T))
    else
        fill!(Γ2, zero(T))
    end
    if nk[1] > 0 || nk[2] > 0
        mul!(ws.Vm, ctx.Vinvhalf, ctx.Vinvhalf)
        for σ in 1:2
            n2, naux = nk[σ]^2, length(ws.d)
            n2 > 0 || continue
            D = _slice(ws.D[σ], n2, naux)
            _product!(D, 'N', _slice(ws.R[σ], n2, naux), 'N', ws.Vm)
            BLAS.syrk!('U', 'T', wK, D, one(T), Γ2)
        end
        for B in axes(Γ2, 2), A in 1:(B - 1)
            Γ2[B, A] = Γ2[A, B]
        end
    end
    return nothing
end

# The weight of the three-center derivative per block, `Γ[pq, A] = P_packed[pq] d_A` (J) and
# `−2 a_x f (packed Cs D_A Csᵀ)` (K), and the derivative itself.
function _weight_pass!(G::AbstractMatrix{T}, ws::RIGradientWorkspace{T}, do_j::Bool, nk::NTuple{2, Int}, wK::T) where {T}
    n = size(ws.M, 1)
    for b in eachindex(ws.blocks)
        cols = ws.cols[b]
        Γ = view(ws.Gblk, :, 1:length(cols))
        fill!(Γ, zero(T))
        if do_j
            for (k, A) in enumerate(cols)
                dA = ws.d[A]
                for p in eachindex(ws.pp)
                    Γ[p, k] = ws.pp[p] * dA
                end
            end
        end
        for σ in 1:2
            m = nk[σ]
            m > 0 || continue
            Cs, Tmp = view(ws.Cs[σ], :, 1:m), view(ws.Tmp, :, 1:m)
            for (k, A) in enumerate(cols)
                _product!(Tmp, 'N', Cs, 'N', _slice(ws.D[σ], m, m, A))
                mul!(ws.M, Tmp, transpose(Cs))
                p = 0
                for μ in 1:n, ν in 1:μ
                    p += 1
                    Γ[p, k] -= (μ == ν ? 2 : 4) * wK * ws.M[μ, ν]
                end
            end
        end
        ri_three_center_gradient!(G, ws.three, ws.Gblk; shells = ws.blocks[b])
    end
    return nothing
end
