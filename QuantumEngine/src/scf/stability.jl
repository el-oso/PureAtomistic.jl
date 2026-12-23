# The stability analysis of a converged Hartree–Fock or Kohn–Sham solution (R. Seeger, J. A. Pople, J. Chem. Phys.
# 66, 3045 (1977)): the real orbital Hessian times a rotation, its lowest eigenvalues by Davidson's
# method, and the rerun of a run along an unstable rotation.

"""
    StabilityReport{T}

The result of [`stability`](@ref): the lowest `eigenvalues` of the real orbital Hessian of the
analysis `kind` (`:rhf_singlet`, `:rhf_triplet`, `:uhf` or `:rohf`), ascending, with the matching unit
`vectors` (one column per eigenvalue) in the rotation space of [`orbital_hessian_product!`](@ref);
`stable` when the lowest eigenvalue is at least `−tol`; and `products`, the number of Hessian–vector
products taken. A rotation space without a pair (no virtual or no occupied orbital) gives no
eigenvalue and `stable = true`.
"""
struct StabilityReport{T <: AbstractFloat}
    eigenvalues::Vector{T}
    vectors::Matrix{T}
    kind::Symbol
    stable::Bool
    products::Int
end

"""
    StabilityWorkspace(r::SCFResult{R, N, T}, b; kind, nmax = 1, nworkers = 1, memory_limit_bytes = 2^31, xc = nothing)
        -> StabilityWorkspace{T, N}

The buffers of [`orbital_hessian_product!`](@ref) on the converged restricted or unrestricted Hartree–Fock or Kohn–Sham
result `r` with the Fock builder `b` of its run (or one of the same method and basis): the occupied orbitals `C_o` and virtual
orbitals `C_v` of each spin channel (the columns of `r.mo_coefficients` with occupation 2
(restricted) or 1 (unrestricted), and those with occupation 0, in their order), the blocks `F̃_oo = C_oᵀ F C_o` and
`F̃_vv = C_vᵀ F C_v` of the Fock matrix `F` of `r.density`, built once by `fock!`, the
diagonal `s (F̃_vv[a, a] − F̃_oo[i, i])` of the Hessian's Fock term (the preconditioner of
[`stability`](@ref); `s = 4` restricted, 2 unrestricted), and the response of the Fock matrix as a [`ResponseWorkspace`](@ref) for
up to `nmax` rotations per pass, with `nworkers` workers and `memory_limit_bytes`. A Kohn–Sham builder needs its kernel workspace
`xc`, as `ResponseWorkspace` does. `close` stops the workers of the response; `b` and `xc` stay open.

`kind` is `:rhf_singlet` (the default) or `:rhf_triplet` for a restricted result and `:uhf` (the
default) for an unrestricted one. Throws an `ArgumentError` for
a `kind` that does not match the reference, and for an occupation other than 0 or a full orbital
(smearing); a `DimensionMismatch` when `b` is not of the result's basis size; and the errors of
`fock!` and of `ResponseWorkspace`.
"""
struct StabilityWorkspace{T <: AbstractFloat, N, R}
    response::R
    kind::Symbol
    scale::T
    Co::NTuple{N, Matrix{T}}
    Cv::NTuple{N, Matrix{T}}
    Foo::NTuple{N, Matrix{T}}
    Fvv::NTuple{N, Matrix{T}}
    diagonal::Vector{T}
    κ::NTuple{N, Matrix{T}}
    Hκ::NTuple{N, Matrix{T}}
end

# The response on the J and K of a running builder, one rotation at a time: the Newton iteration takes its products between
# two Fock builds of the run, whose workers hold the threads that a `ResponseWorkspace` would need.
struct _RunResponse{T <: AbstractFloat, N, B <: AbstractFockBuilder{T}}
    builder::B
    Bκ::NTuple{N, Matrix{T}}
    D::NTuple{N, Matrix{T}}
    J::NTuple{N, Matrix{T}}
    K::NTuple{N, Matrix{T}}
    GCv::NTuple{N, Matrix{T}}
    U::NTuple{N, Matrix{T}}
    W::NTuple{N, Matrix{T}}
    K2::Matrix{T}
end

"""
    ROHFStabilityWorkspace(r::SCFResult{RestrictedOpenReference, 2, T}, b::Union{HFBuilder{T}, RIBuilder{T}}; nmax = 1, nworkers = 1, memory_limit_bytes = 2^31)
        -> ROHFStabilityWorkspace{T}

The buffers of [`orbital_hessian_product!`](@ref) on the restricted open-shell result `r` with the Fock
builder `b` of its run: the response buffers of an unrestricted workspace on the α and β occupied and
virtual orbitals of `r`, the Fock matrices `F̃_σ = Cᵀ F_σ C` in the orbital basis, the dimensions
`n_c = n_β`, `n_o = n_α − n_β` and `n_v` of the closed, open and virtual spaces, and the diagonal
`2 Σ_σ (d_σp − d_σq)(F̃_σ,qq − F̃_σ,pp)` of the Fock term for each rotation pair `(p, q)` (the
preconditioner of [`stability`](@ref); `d_σ` is 1 for an orbital occupied in channel σ and 0 otherwise).
The keywords are those of `StabilityWorkspace`, and `close` stops the workers. Throws what `StabilityWorkspace` throws for the occupations,
`NotImplemented("10 §ROKS stability", …)` for a Kohn–Sham result, and a `DimensionMismatch` when `b` is not of the result's basis size.
"""
struct ROHFStabilityWorkspace{T <: AbstractFloat, R}
    u::StabilityWorkspace{T, 2, R}
    kind::Symbol
    nc::Int
    no::Int
    nv::Int
    diagonal::Vector{T}
    Ft::NTuple{2, Matrix{T}}
    X::Matrix{T}
    Y::Matrix{T}
    V::Matrix{T}
    Z::Matrix{T}
end

const AnyStabilityWorkspace{T} = Union{StabilityWorkspace{T}, ROHFStabilityWorkspace{T}}

Base.close(ws::StabilityWorkspace) = close(ws.response)
Base.close(ws::ROHFStabilityWorkspace) = close(ws.u)
Base.close(::_RunResponse) = nothing

# The methods whose results the analysis takes.
const StabilityMethod = Union{HartreeFock, KohnSham}

_default_kind(::SCFResult{RestrictedReference}) = :rhf_singlet
_default_kind(::SCFResult{UnrestrictedReference}) = :uhf
_default_kind(::SCFResult{RestrictedOpenReference}) = :rohf

function _check_kind(::SCFResult{RestrictedReference}, kind::Symbol)
    kind in (:rhf_singlet, :rhf_triplet) && return nothing
    return _kind_error(kind, "a RestrictedReference result takes :rhf_singlet or :rhf_triplet")
end
function _check_kind(::SCFResult{UnrestrictedReference}, kind::Symbol)
    kind === :uhf && return nothing
    return _kind_error(kind, "an UnrestrictedReference result takes :uhf")
end
_check_kind(::SCFResult{RestrictedOpenReference}, ::Symbol) = _rohf_workspace_error()
@noinline _kind_error(kind::Symbol, what::String) =
    throw(ArgumentError(@msg("scf: stability kind = :$(kind) does not apply: $(what)")))
@noinline _rohf_error() =
    throw(ArgumentError(@msg("scf: run_scf takes no stability request for a restricted open-shell run: call `stability` on its result")))
@noinline _rohf_workspace_error() =
    throw(ArgumentError(@msg("scf: a restricted open-shell result takes a ROHFStabilityWorkspace, not a StabilityWorkspace")))

function _check_rohf_kind(kind::Symbol)
    kind === :rohf && return nothing
    return _kind_error(kind, "a RestrictedOpenReference result takes :rohf")
end

# The Hessian of the restricted open-shell Kohn–Sham energy is not built.
function _check_not_roks(r::SCFResult)
    iszero(r.energy_components.xc) ||
        throw(NotImplemented("10 §ROKS stability", "the stability analysis of a restricted open-shell Kohn–Sham result is not built; that of an unrestricted one is"))
    return nothing
end

StabilityWorkspace(::SCFResult{RestrictedOpenReference}, ::AbstractFockBuilder; kw...) = _rohf_workspace_error()
function StabilityWorkspace(
        r::SCFResult{R, N, T}, b::Union{HFBuilder{T}, RIBuilder{T}, KSBuilder{T}}; kind::Symbol = _default_kind(r), nmax::Int = 1, nworkers::Int = 1,
        memory_limit_bytes::Int = 2^31, xc::Union{Nothing, XCSecondWorkspace{T}} = nothing,
    ) where {R <: Union{RestrictedReference, UnrestrictedReference}, N, T}
    _check_kind(r, kind)
    _check_response_xc(b, xc, r)
    return _stability_buffers(r, b, kind, _result_fock(r, b), nmax, nworkers, memory_limit_bytes, xc)
end

# The Fock matrices of the density of `r`, by the builder `b`.
function _result_fock(r::SCFResult{R, N, T}, b::AbstractFockBuilder{T}) where {R, N, T}
    n = size(r.mo_coefficients[1], 1)
    _response_nao(b) == n ||
        throw(DimensionMismatch(@msg("scf: StabilityWorkspace needs a builder of $(n) basis functions, got $(_response_nao(b))")))
    _check_full_occupations(r)
    F = ntuple(_ -> zeros(T, n, n), Val(N))
    fock!(F, b, r.density, r.mo_coefficients, r.occupations)
    return F
end

function _check_full_occupations(r::SCFResult{R, N}) where {R, N}
    g = N == 1 ? 2 : 1
    for occ in r.occupations
        all(x -> iszero(x) || x == g, occ) ||
            throw(ArgumentError(@msg("scf: the stability analysis needs occupations of 0 or $(g) (no smearing)")))
    end
    return nothing
end

# The workspace on the Fock matrices `F` of the density of `r`; only the integrals and matrices of `b` are read. The
# orbital energies of its response are zero, so that `orbital_sum_product!` gives the response term alone: the Fock term here
# takes the full blocks of `F`.
function _stability_buffers(
        r::SCFResult{R, N, T}, b::AbstractFockBuilder{T}, kind::Symbol, F::NTuple{N, Matrix{T}}, nmax::Int, nworkers::Int, memory_limit_bytes::Int, xc,
    ) where {R, N, T}
    rws = _response_workspace(
        b, xc, kind === :rhf_triplet, r.density, F, r.mo_coefficients, map(zero, r.mo_energies), r.occupations, nmax, memory_limit_bytes, nworkers,
    )
    return _stability_workspace(rws, kind, F, r.mo_coefficients, r.occupations)
end

# The workspace with the response `response` at orbitals `C` of occupations `occ` (0 or `g`) whose density has the Fock
# matrices `F`.
function _stability_workspace(
        response::Union{ResponseWorkspace{T, N}, _RunResponse{T, N}}, kind::Symbol, F::NTuple{N, Matrix{T}}, C::NTuple{N, Matrix{T}}, occ::NTuple{N, Vector{T}},
    ) where {T, N}
    g = N == 1 ? 2 : 1
    Co = ntuple(σ -> C[σ][:, findall(x -> x == g, occ[σ])], Val(N))
    Cv = ntuple(σ -> C[σ][:, findall(iszero, occ[σ])], Val(N))
    Foo = ntuple(σ -> transpose(Co[σ]) * F[σ] * Co[σ], Val(N))
    Fvv = ntuple(σ -> transpose(Cv[σ]) * F[σ] * Cv[σ], Val(N))
    scale = T(2g)
    diagonal = T[]
    for σ in 1:N, a in axes(Fvv[σ], 1), i in axes(Foo[σ], 1)
        push!(diagonal, scale * (Fvv[σ][a, a] - Foo[σ][i, i]))
    end
    no = map(C -> size(C, 2), Co)
    nv = map(C -> size(C, 2), Cv)
    return StabilityWorkspace{T, N, typeof(response)}(
        response, kind, scale, Co, Cv, Foo, Fvv, diagonal, map((p, q) -> zeros(T, p, q), no, nv), map((p, q) -> zeros(T, p, q), no, nv),
    )
end

# The response of the running builder `b` at `no` occupied and `nv` virtual orbitals per spin.
function _RunResponse(b::B, n::Int, no::NTuple{N, Int}, nv::NTuple{N, Int}) where {T, N, B <: AbstractFockBuilder{T}}
    square() = ntuple(_ -> zeros(T, n, n), Val(N))
    return _RunResponse{T, N, B}(
        b, map(p -> zeros(T, n, p), no), square(), square(), square(), map(q -> zeros(T, n, q), nv), map(p -> zeros(T, n, p), no),
        map(p -> zeros(T, n, p), no), zeros(T, n, n),
    )
end

"""
    orbital_hessian_product!(Hκ::AbstractVector, ws::StabilityWorkspace, κ::AbstractVector) -> Hκ

The real orbital Hessian of the workspace's result times the rotation `κ`, into `Hκ`. The rotation
space holds, per spin channel, the pairs of an occupied orbital `i` and a virtual orbital `a`:
`κ_σ` is the `n_o × n_v` matrix stored column by column (`κ_ia` at `i + (a − 1) n_o`), the α block
before the β block for `:uhf`, one block for `:rhf_singlet` and `:rhf_triplet`. `κ` and `Hκ` are
read and written through their axes.

The orbitals rotate as `C(t) = C exp(tX)`, `X[a, i] = κ_ia`, `X[i, a] = −κ_ia` (for `:rhf_triplet`
the α orbitals by `X` and the β orbitals by `−X`), and `κᵀ Hκ` is `d²E/dt²` at `t = 0`. With
`D_σ = C_o κ_σ C_vᵀ + C_v κ_σᵀ C_oᵀ`, J and K of a first-order density on the builder's path, the exact-exchange fraction `c_x` (1 for
Hartree–Fock) and the exchange-correlation kernel `V^(1)` (zero for Hartree–Fock):

- `:rhf_singlet`: `Hκ = 4 (κ F̃_vv − F̃_oo κ + C_oᵀ (2J(D) − c_x K(D) + V^(1)[2D]) C_v)`;
- `:rhf_triplet`: `Hκ = 4 (κ F̃_vv − F̃_oo κ + C_oᵀ (−c_x K(D) + V_α^(1)[D, −D]) C_v)`;
- `:uhf`: `Hκ_σ = 2 (κ_σ F̃_σ,vv − F̃_σ,oo κ_σ + C_σ,oᵀ (J(D_α + D_β) − c_x K(D_σ) + V_σ^(1)[D_α, D_β]) C_σ,v)`.

The response term is that of [`orbital_sum_product!`](@ref). Allocates nothing.

Throws a `DimensionMismatch` when `κ` or `Hκ` is not of the rotation space's length, and an
`ArgumentError` when they share memory.
"""
function orbital_hessian_product!(Hκ::AbstractVector, ws::StabilityWorkspace, κ::AbstractVector)
    return _hessian_product!(Hκ, ws, κ)
end

# One product through slot 1 of the response.
function _hessian_product!(Hκ::AbstractVector, ws::AnyStabilityWorkspace, κ::AbstractVector)
    m = length(ws.diagonal)
    (length(κ) == m && length(Hκ) == m) || throw(
        DimensionMismatch(@msg("scf: orbital_hessian_product! needs κ and Hκ of length $(m), got $(length(κ)) and $(length(Hκ))"))
    )
    Base.mightalias(Hκ, κ) && throw(ArgumentError("scf: orbital_hessian_product! needs Hκ and κ that share no memory"))
    _load_rotation!(ws, κ, 1)
    _form_response!(ws, 1)
    _store_product!(Hκ, ws, κ, 1)
    return Hκ
end

# The rotation blocks `ws.κ` from the vector `κ`.
function _read_rotation!(ws::StabilityWorkspace{T, N}, κ::AbstractVector) where {T, N}
    j = first(axes(κ, 1))
    for σ in 1:N
        K = ws.κ[σ]
        for k in eachindex(K)
            K[k] = T(κ[j])
            j += 1
        end
    end
    return nothing
end

function _load_rotation!(ws::StabilityWorkspace, κ::AbstractVector, k::Int)
    _read_rotation!(ws, κ)
    _load_response!(ws.response, ws.κ, k)
    return nothing
end

_form_response!(ws::StabilityWorkspace, nd::Int) = _response_products!(ws.response, ws, nd)

# `Hκ` of the rotation `κ`, whose response is in slot `k`, with the Fock term.
function _store_product!(Hκ::AbstractVector, ws::StabilityWorkspace{T, N}, κ::AbstractVector, k::Int) where {T, N}
    _read_rotation!(ws, κ)
    _read_response!(ws.Hκ, ws.response, ws.scale, k)
    s = ws.scale
    j = first(axes(Hκ, 1))
    for σ in 1:N
        H, K = ws.Hκ[σ], ws.κ[σ]
        mul!(H, K, ws.Fvv[σ], s, one(T))
        mul!(H, ws.Foo[σ], K, -s, one(T))
        for i in eachindex(H)
            Hκ[j] = H[i]
            j += 1
        end
    end
    return nothing
end

# A `ResponseWorkspace` takes the rotations as `n_v × n_o` slices of `p` and gives the responses in `Ap`.
_response_slots(rws::ResponseWorkspace) = rws.v.nrhs
function _load_response!(rws::ResponseWorkspace{T, N}, κ::NTuple{N, Matrix{T}}, k::Int) where {T, N}
    for σ in 1:N
        p, K = rws.v.p[σ], κ[σ]
        for i in axes(K, 1), a in axes(K, 2)
            p[a, i, k] = K[i, a]
        end
    end
    return nothing
end
_response_products!(rws::ResponseWorkspace, ::StabilityWorkspace, nd::Int) = _orbital_product!(rws.v.Ap, rws, rws.v.p, 1:nd, nd)
function _read_response!(H::NTuple{N, Matrix{T}}, rws::ResponseWorkspace{T, N}, s::T, k::Int) where {T, N}
    for σ in 1:N
        A, h = rws.v.Ap[σ], H[σ]
        for a in axes(h, 2), i in axes(h, 1)
            h[i, a] = s * A[a, i, k]
        end
    end
    return nothing
end

# The response of a running builder leaves its result in the workspace's `Hκ`.
_response_slots(::_RunResponse) = 1
_load_response!(::_RunResponse, κ, k::Int) = nothing
_response_products!(r::_RunResponse, ws::StabilityWorkspace, nd::Int) = _response_product!(ws, r)
_read_response!(H, ::_RunResponse, s, k::Int) = nothing

# The response part of the product for the rotation in `ws.κ`: `ws.Hκ[σ] = s C_σ,oᵀ G_σ C_σ,v`, `G` the
# response potential of the first-order densities `D_σ = C_o κ_σ C_vᵀ + C_v κ_σᵀ C_oᵀ`.
function _response_product!(ws::StabilityWorkspace{T, N}, r::_RunResponse{T, N}) where {T, N}
    for σ in 1:N
        mul!(r.Bκ[σ], ws.Cv[σ], transpose(ws.κ[σ]))
        mul!(r.D[σ], r.Bκ[σ], transpose(ws.Co[σ]))
        _add_transpose!(r.D[σ])
    end
    _response_jk!(r, ws, r.builder)
    _response_potential!(r, ws.kind === :rhf_triplet)
    for σ in 1:N
        mul!(r.GCv[σ], r.D[σ], ws.Cv[σ])
        mul!(ws.Hκ[σ], transpose(ws.Co[σ]), r.GCv[σ], ws.scale, zero(T))
    end
    return nothing
end

# `A + Aᵀ` into `A`.
function _add_transpose!(A::Matrix)
    n = size(A, 1)
    for j in 1:n
        A[j, j] = 2 * A[j, j]
        for i in (j + 1):n
            x = A[i, j] + A[j, i]
            A[i, j] = x
            A[j, i] = x
        end
    end
    return A
end

# J and K of the first-order densities `r.D` into `r.J` and `r.K`. A builder that is not plain
# Hartree–Fock has terms whose response the product does not include.
_response_jk!(::_RunResponse, ::StabilityWorkspace, b::AbstractFockBuilder) =
    throw(ArgumentError(@msg("scf: the Newton iteration is built for Hartree–Fock builders, got $(nameof(typeof(b)))")))
function _response_jk!(r::_RunResponse, ::StabilityWorkspace, b::HFBuilder)
    _jk!(r.J, r.K, b.jk, r.D)
    return nothing
end
function _response_jk!(r::_RunResponse, ws::StabilityWorkspace, b::RIBuilder)
    for σ in eachindex(r.D)
        _coulomb!(r.J[σ], b, r.D[σ])
        _response_exchange!(r, ws, b, σ)
    end
    return nothing
end

function _response_exchange!(r::_RunResponse{T}, ::StabilityWorkspace, b::RIBuilder{T, <:RIJ}, σ::Int) where {T}
    exchange!(r.K[σ], b.jk, b.jk.eng, r.D[σ])
    return nothing
end
# K(D) of D = A Bᵀ + B Aᵀ (A = C_o, B = C_v κᵀ) from orbitals: U Uᵀ − W Wᵀ = 2D for U = A + B and
# W = A − B, and the fitted exchange is linear in the density.
function _response_exchange!(r::_RunResponse{T}, ws::StabilityWorkspace, b::RIBuilder{T, <:Union{RIJK, RIK}}, σ::Int) where {T}
    K, K2, U, W, A, B = r.K[σ], r.K2, r.U[σ], r.W[σ], ws.Co[σ], r.Bκ[σ]
    if iszero(size(A, 2))
        fill!(K, zero(T))
        return nothing
    end
    for k in eachindex(U, W, A, B)
        U[k] = A[k] + B[k]
        W[k] = A[k] - B[k]
    end
    ri_exchange!(K, b.ctx, U)
    ri_exchange!(K2, b.ctx, W)
    half = T(0.5)
    for k in eachindex(K, K2)
        K[k] = half * (K[k] - K2[k])
    end
    return nothing
end

# The response potential into `r.D`, from the lower triangles of J and K, mirrored: `2J − K` of a restricted result, `−K` for a
# triplet rotation, and `G_σ = J_α + J_β − K_σ` of two spins.
function _response_potential!(r::_RunResponse{T, 1}, triplet::Bool) where {T}
    G, J, K = r.D[1], r.J[1], r.K[1]
    c = triplet ? zero(T) : T(2)
    for j in axes(G, 2), i in j:size(G, 1)
        G[i, j] = c * J[i, j] - K[i, j]
    end
    _mirror_lower!(G)
    return nothing
end
function _response_potential!(r::_RunResponse{T, 2}, ::Bool) where {T}
    n = size(r.D[1], 1)
    for σ in 1:2
        G, Kσ = r.D[σ], r.K[σ]
        for j in 1:n, i in j:n
            G[i, j] = r.J[1][i, j] + r.J[2][i, j] - Kσ[i, j]
        end
        _mirror_lower!(G)
    end
    return nothing
end

function ROHFStabilityWorkspace(
        r::SCFResult{RestrictedOpenReference, 2, T}, b::Union{HFBuilder{T}, RIBuilder{T}}; nmax::Int = 1, nworkers::Int = 1, memory_limit_bytes::Int = 2^31,
    ) where {T}
    _check_not_roks(r)
    return _rohf_buffers(r, b, _result_fock(r, b), nmax, nworkers, memory_limit_bytes)
end

function _rohf_buffers(r::SCFResult{RestrictedOpenReference, 2, T}, b::AbstractFockBuilder{T}, F::NTuple{2, Matrix{T}}, nmax::Int, nworkers::Int, memory_limit_bytes::Int) where {T}
    _check_rohf_orbitals(r)
    u = _stability_buffers(r, b, :rohf, F, nmax, nworkers, memory_limit_bytes, nothing)
    return _rohf_workspace(u, F, r.mo_coefficients[1], r.n_alpha, r.n_beta)
end

# The workspace `u` of the shared orbitals `C` with `na` α and `nb` β electrons, whose density has the
# Fock matrices `F`.
function _rohf_workspace(u::StabilityWorkspace{T, 2, R}, F::NTuple{2, Matrix{T}}, C::Matrix{T}, na::Int, nb::Int) where {T, R}
    n = size(C, 1)
    nc, no = nb, na - nb
    nv = n - nc - no
    Ft = ntuple(σ -> transpose(C) * F[σ] * C, Val(2))
    diagonal = T[]
    sizehint!(diagonal, nc * no + nc * nv + no * nv)
    # Pairs in the order of the rotation vector: closed–open, closed–virtual, open–virtual.
    for q in (nc + 1):na, p in 1:nc
        push!(diagonal, _rohf_diagonal(Ft, p, q, nc, na))
    end
    for q in (na + 1):n, p in 1:nc
        push!(diagonal, _rohf_diagonal(Ft, p, q, nc, na))
    end
    for q in (na + 1):n, p in (nc + 1):na
        push!(diagonal, _rohf_diagonal(Ft, p, q, nc, na))
    end
    return ROHFStabilityWorkspace{T, R}(
        u, :rohf, nc, no, nv, diagonal, Ft, zeros(T, n, n), zeros(T, n, n), zeros(T, n, n), zeros(T, n, n),
    )
end

# The pair spaces are read as the first `n_β` orbitals closed and the next `n_α − n_β` open: the two
# channels share one orbital set and hold leading occupations.
function _check_rohf_orbitals(r::SCFResult{RestrictedOpenReference, 2, T}) where {T}
    r.mo_coefficients[1] == r.mo_coefficients[2] ||
        throw(ArgumentError(@msg("scf: a restricted open-shell result needs one orbital set in both channels")))
    for (σ, k) in ((1, r.n_alpha), (2, r.n_beta))
        occ = r.occupations[σ]
        all(i -> occ[i] == (i <= k), eachindex(occ)) ||
            throw(ArgumentError(@msg("scf: a restricted open-shell result needs the first $(k) orbitals of channel $(σ) occupied and no other")))
    end
    return nothing
end

# `2 Σ_σ (d_σp − d_σq)(F̃_σ,qq − F̃_σ,pp)`, the Fock term of the Hessian at the rotation of the pair
# `(p, q)`, `p` in an earlier space than `q`; `d_α` is 1 up to `na` and `d_β` up to `nc`.
function _rohf_diagonal(Ft::NTuple{2, Matrix{T}}, p::Int, q::Int, nc::Int, na::Int) where {T}
    dα = (p <= na) - (q <= na)
    dβ = (p <= nc) - (q <= nc)
    return 2 * (dα * (Ft[1][q, q] - Ft[1][p, p]) + dβ * (Ft[2][q, q] - Ft[2][p, p]))
end

# The generator `X` of the rotation vector `κ` of a restricted open-shell workspace (`nc` closed and
# `na − nc` open orbitals, `X` square of the orbital count): `X[q, p] = κ_pq`, `X[p, q] = −κ_pq` over
# the pairs in the order of `orbital_hessian_product!`, zero elsewhere.
function _rohf_rotation!(X::Matrix{T}, κ::AbstractVector, nc::Int, na::Int) where {T}
    n = size(X, 1)
    fill!(X, zero(T))
    j = first(axes(κ, 1))
    for q in (nc + 1):na, p in 1:nc
        X[q, p] = T(κ[j])
        X[p, q] = -X[q, p]
        j += 1
    end
    for q in (na + 1):n, p in 1:nc
        X[q, p] = T(κ[j])
        X[p, q] = -X[q, p]
        j += 1
    end
    for q in (na + 1):n, p in (nc + 1):na
        X[q, p] = T(κ[j])
        X[p, q] = -X[q, p]
        j += 1
    end
    return X
end

"""
    orbital_hessian_product!(Hκ::AbstractVector, ws::ROHFStabilityWorkspace, κ::AbstractVector) -> Hκ

The orbital Hessian of the restricted open-shell energy times the rotation `κ`. The rotation space
holds the pairs `(p, q)` of an orbital `p` of an earlier space and `q` of a later one (closed
`c`, open `o`, virtual `v`): the closed–open pairs, then the closed–virtual and the open–virtual
pairs, each block column by column (`p` runs fastest). Rotations within a space leave both
densities unchanged and are not in it. The orbitals rotate as `C(t) = C exp(tX)`,
`X[q, p] = κ_pq`, `X[p, q] = −κ_pq`, and `κᵀ Hκ` is `d²E/dt²` at `t = 0`, for any orbitals (not
only a stationary point).

With `D_σ = diag(d_σ)`, `d_σp = 1` for an orbital occupied in channel σ, the densities move as
`dP_σ = C [X, D_σ] Cᵀ` and `d²P_σ = C [X, [X, D_σ]] Cᵀ` along the path, and `dE = Σ_σ tr(F_σ dP_σ)`
gives `d²E = Σ_σ tr(F_σ d²P_σ) + Σ_σ tr(G_σ(dP) dP_σ)`, `G_σ(dP) = J(dP_α + dP_β) − K(dP_σ)` the
response of the Fock matrices. In the orbital basis, with `F̃_σ = Cᵀ F_σ C`,

    (Hκ)_pq = Σ_σ ( (d_σp − d_σq) [F̃_σ, X]_pq + [[X, D_σ], F̃_σ]_pq ) + 2 Σ_σ (d_σp − d_σq) (Cᵀ G_σ C)_pq.

The first sum is the Fock term (from the second derivative of the densities), the second the response
term, which the unrestricted product forms; the Fock term uses the full matrices `F̃_σ`, so the
product is exact away from a stationary point. J and K are those of the run's path. Allocates
nothing. Throws a `DimensionMismatch` when `κ` or `Hκ` is not of the rotation space's length, and an
`ArgumentError` when they share memory.
"""
function orbital_hessian_product!(Hκ::AbstractVector, ws::ROHFStabilityWorkspace, κ::AbstractVector)
    return _hessian_product!(Hκ, ws, κ)
end

# The rotation blocks of the unrestricted workspace, occupied α × virtual α and occupied β × virtual β.
function _load_rotation!(ws::ROHFStabilityWorkspace, κ::AbstractVector, k::Int)
    u, nc, X = ws.u, ws.nc, ws.X
    na = nc + ws.no
    _rohf_rotation!(X, κ, nc, na)
    for (σ, nocc) in ((1, na), (2, nc))
        K = u.κ[σ]
        for a in axes(K, 2), i in axes(K, 1)
            K[i, a] = X[nocc + a, i]
        end
    end
    _load_response!(u.response, u.κ, k)
    return nothing
end

_form_response!(ws::ROHFStabilityWorkspace, nd::Int) = _form_response!(ws.u, nd)

function _store_product!(Hκ::AbstractVector, ws::ROHFStabilityWorkspace{T}, κ::AbstractVector, k::Int) where {T}
    u, nc, X = ws.u, ws.nc, ws.X
    na = nc + ws.no
    n = na + ws.nv
    _rohf_rotation!(X, κ, nc, na)
    _read_response!(u.Hκ, u.response, u.scale, k)
    # The Fock term, Σ_σ (d_σp − d_σq) [F̃_σ, X]_pq + [[X, D_σ], F̃_σ]_pq, accumulated in ws.Z.
    fill!(ws.Z, zero(T))
    for (σ, nocc) in ((1, na), (2, nc))
        F = ws.Ft[σ]
        mul!(ws.Y, F, X)
        mul!(ws.Y, X, F, -one(T), one(T))
        for q in 1:n, p in 1:n
            ws.V[p, q] = X[p, q] * ((q <= nocc) - (p <= nocc))
            ws.Z[p, q] += ((p <= nocc) - (q <= nocc)) * ws.Y[p, q]
        end
        mul!(ws.Z, ws.V, F, one(T), one(T))
        mul!(ws.Z, F, ws.V, -one(T), one(T))
    end
    j = first(axes(Hκ, 1))
    for q in (nc + 1):na, p in 1:nc
        Hκ[j] = ws.Z[p, q] + u.Hκ[2][p, q - nc]
        j += 1
    end
    for q in (na + 1):n, p in 1:nc
        Hκ[j] = ws.Z[p, q] + u.Hκ[1][p, q - na] + u.Hκ[2][p, q - nc]
        j += 1
    end
    for q in (na + 1):n, p in (nc + 1):na
        Hκ[j] = ws.Z[p, q] + u.Hκ[1][p, q - na]
        j += 1
    end
    return nothing
end

"""
    stability(r::SCFResult, mol, bs::BasisSet{T}, method::Union{HartreeFock, KohnSham}; kind, nroots = 1,
              tol = sqrt(eps(T)), max_products = 200, options = SCFOptions{T}()) -> StabilityReport{T}

The stability analysis of the converged Hartree–Fock or Kohn–Sham result `r` of `mol` in `bs`, `method` that of its run: the `nroots`
lowest eigenvalues of its real orbital Hessian (Seeger and Pople, 1977) of kind `kind`, RHF → RHF
(`:rhf_singlet`, the default of a restricted result), RHF → UHF (`:rhf_triplet`), UHF → UHF
(`:uhf`, the default of an unrestricted one) or ROHF → ROHF (`:rohf`, the default and only kind of a
restricted open-shell result, analyzed with a [`ROHFStabilityWorkspace`](@ref)). The Fock builder of `method` is built as
[`SCFState`](@ref) builds it (the one-electron integrals with the options' workers and memory limit)
and forms the Fock matrices of `r.density`. The products are those of
[`orbital_hessian_product!`](@ref), all new vectors of an iteration in one pass over the integrals and the grid; density fitting
beyond the memory limit takes the vectors of a Hartree–Fock result one at a time.

The eigenvalues come from [`davidson`](@ref) with the diagonal of the Fock term as the preconditioner; its
iteration stops when the residual `‖Hx − θx‖` of every root is within `tol`. `stable` holds when the lowest eigenvalue is at least `−tol`.

Throws `NotImplemented("10 §ROKS stability", …)` for a restricted open-shell Kohn–Sham result; an `ArgumentError` for
another method than `HartreeFock` or `KohnSham`, for a Kohn–Sham result with `HartreeFock` or a Hartree–Fock one with `KohnSham`, and for a hybrid functional whose fitted
exchange (`RIJK`, `RIK`) does not fit `options.memory_limit_bytes`; an `ArgumentError` when `nroots` is not in
`1:m` (`m` the dimension of the rotation space, when positive), `tol` is not finite and positive
or `max_products` is below 1, and for a `kind` other than `:rohf` on a restricted open-shell result; a
`NumericalError` when more than `max_products` products would be needed or no new direction remains; and the errors of [`StabilityWorkspace`](@ref) and
`fock_builder`.
"""
function stability(
        r::SCFResult{R, N, T}, mol::Molecule, bs::BasisSet{T}, method::StabilityMethod; kind::Symbol = _default_kind(r),
        nroots::Int = 1, tol::Real = sqrt(eps(T)), max_products::Int = 200, options::SCFOptions{T} = SCFOptions{T}(),
    ) where {R, N, T}
    _check_analyzed(r, kind)
    t = T(tol)
    _check_davidson(nroots, t, max_products)
    S, H = _one_electron(bs, mol, nothing, nothing, boys!, options)
    b = _state_builder(method, r.reference, bs, mol, S, H, options, nalpha(mol), boys!, boys!, Logger(devnull, devnull; verbosity = Silent))
    return try
        _check_same_method(r, b)
        _check_analysis_context(b)
        F = _result_fock(r, b)
        _release_workers(b)
        _analysis(r, b, F, kind, mol, bs, nroots, t, max_products, options)
    finally
        close(b)
    end
end

# A Hartree–Fock result is analyzed with a Hartree–Fock builder and a Kohn–Sham one with a Kohn–Sham builder.
function _check_same_method(r::SCFResult, b::AbstractFockBuilder)
    isnothing(_xc_term(b)) && return _check_response_xc(b, nothing, r)
    iszero(r.energy_components.xc) &&
        throw(ArgumentError("scf: a Hartree–Fock result needs the stability analysis with HartreeFock, got KohnSham"))
    return nothing
end

# Whether the products of an analysis form fitted integrals anew, on the workers of `b`: an out-of-core `RIContext` does.
_reads_integrals_only(::HFBuilder) = true
_reads_integrals_only(b::RIBuilder) = b.ctx.in_core
_reads_integrals_only(b::KSBuilder) = _reads_integrals_only(b.hf)
_reads_integrals_only(b::SolvationBuilder) = _reads_integrals_only(b.inner)

# The Fock builder of the closed run `st` of `method` for a response that starts workers of its own. A builder that forms fitted integrals anew in each product
# needs its workers, so a serial one replaces it.
function _idle_builder(st::SCFState{T, R}, method, bs::BasisSet{T}, mol::Molecule, options::SCFOptions{T}, memory_limit_bytes::Int) where {T, R}
    _reads_integrals_only(st.builder) && return st.builder
    o = _with_resources(options, 1, memory_limit_bytes)
    return _state_builder(method, R(), bs, mol, st.S, st.H, o, nalpha(mol), boys!, boys!, Logger(devnull, devnull; verbosity = Silent))
end

# Stops the workers of `b` before the response starts its own, unless the products need them.
_release_workers(b::AbstractFockBuilder) = _reads_integrals_only(b) ? close(b) : nothing

# The kernel is formed by a block response, which takes the fitted exchange from an in-core `RIContext`.
_check_analysis_context(b::Union{HFBuilder, RIBuilder}) = nothing
_check_analysis_context(b::KSBuilder) = _check_response_context(b)

function stability(::SCFResult{R, N, T}, ::Molecule, ::BasisSet{T}, method::AbstractMethod; kw...) where {R, N, T}
    throw(ArgumentError(@msg("scf: the stability analysis is built for HartreeFock and KohnSham, got $(nameof(typeof(method)))")))
end

function _check_analyzed(r::SCFResult{R}, kind::Symbol) where {R}
    R === RestrictedOpenReference || return _check_kind(r, kind)
    _check_not_roks(r)
    return _check_rohf_kind(kind)
end

# The report of kind `kind` on the result `r`, whose density has the Fock matrices `F` on the builder `b`. A builder that keeps its
# workers holds all threads of the run: a Hartree–Fock one forms the products itself, one vector at a time, and the exact
# exchange and the kernel of a Kohn–Sham one take one worker each.
function _analysis(
        r::SCFResult{R, N, T}, b::AbstractFockBuilder{T}, F::NTuple{N, Matrix{T}}, kind::Symbol, mol::Molecule, bs::BasisSet{T}, nroots::Int, tol::T,
        max_products::Int, options::SCFOptions{T},
    ) where {R, N, T}
    m = sum(occ -> count(iszero, occ) * (length(occ) - count(iszero, occ)), r.occupations)
    # The seeds of the iteration are its largest block.
    nmax = clamp(nroots + 6, 1, max(m, 1))
    term = _xc_term(b)
    free = _reads_integrals_only(b)
    if !free && isnothing(term)
        return _davidson(_running_workspace(r, b, kind, F), nroots, tol, max_products)
    end
    wx, wr = _kernel_workers(term, free ? options.nworkers : 1)
    xc, left = _kernel_workspace(term, bs, mol, wx, N == 2 ? 2nmax : nmax, N, options.memory_limit_bytes)
    try
        ws = _analyzed_workspace(r, b, kind, F, nmax, wr, left, xc)
        return try
            _davidson(ws, nroots, tol, max_products)
        finally
            close(ws)
        end
    finally
        isnothing(xc) || close(xc)
    end
end

_analyzed_workspace(r::SCFResult, b, kind::Symbol, F, nmax::Int, nworkers::Int, limit::Int, xc) = _stability_buffers(r, b, kind, F, nmax, nworkers, limit, xc)
_analyzed_workspace(r::SCFResult{RestrictedOpenReference}, b, ::Symbol, F, nmax::Int, nworkers::Int, limit::Int, xc) =
    _rohf_buffers(r, b, F, nmax, nworkers, limit)

# The workspace whose products the running builder `b` forms.
function _running_workspace(r::SCFResult{R, N, T}, b::AbstractFockBuilder{T}, kind::Symbol, F::NTuple{N, Matrix{T}}) where {R, N, T}
    no = map(occ -> count(!iszero, occ), r.occupations)
    nv = map(occ -> count(iszero, occ), r.occupations)
    return _stability_workspace(_RunResponse(b, size(F[1], 1), no, nv), kind, F, r.mo_coefficients, r.occupations)
end
function _running_workspace(r::SCFResult{RestrictedOpenReference, 2, T}, b::AbstractFockBuilder{T}, kind::Symbol, F::NTuple{2, Matrix{T}}) where {T}
    _check_rohf_orbitals(r)
    na, nb, n = r.n_alpha, r.n_beta, size(F[1], 1)
    u = _stability_workspace(_RunResponse(b, n, (na, nb), (n - na, n - nb)), kind, F, r.mo_coefficients, r.occupations)
    return _rohf_workspace(u, F, r.mo_coefficients[1], na, nb)
end

function _check_davidson(nroots::Int, tol::T, max_products::Int) where {T}
    nroots >= 1 || throw(ArgumentError(@msg("scf: stability needs nroots ≥ 1, got $(nroots)")))
    (isfinite(tol) && tol > 0) || throw(ArgumentError(@msg("scf: stability needs a finite positive tol, got $(Float64(tol))")))
    max_products >= 1 || throw(ArgumentError(@msg("scf: stability needs max_products ≥ 1, got $(max_products)")))
    return nothing
end

# The stability report of the `nroots` lowest eigenpairs of the orbital Hessian of `ws`, by `davidson`.
function _davidson(
        ws::AnyStabilityWorkspace{T}, nroots::Int, tol::T, max_products::Int,
        limit::Int = _max_subspace(length(ws.diagonal), nroots),
    ) where {T}
    m = length(ws.diagonal)
    iszero(m) && return StabilityReport{T}(T[], zeros(T, 0, 0), ws.kind, true, 0)
    nroots <= m ||
        throw(ArgumentError(@msg("scf: stability needs nroots ≤ $(m), the dimension of the rotation space, got $(nroots)")))
    λ, X, _, products = davidson(ws, ws.diagonal, nroots; tol, max_products, limit)
    return StabilityReport{T}(λ, X, ws.kind, λ[1] >= -tol, products)
end

# The orbital Hessian times each column of `V`, as many columns per pass over the integrals as the response has slots for.
function products!(AV::AbstractMatrix, ws::AnyStabilityWorkspace, V::AbstractMatrix)
    Base.require_one_based_indexing(AV, V)
    m = length(ws.diagonal)
    (size(AV) == size(V) && size(V, 1) == m) ||
        throw(DimensionMismatch(@msg("scf: products! got $(size(V, 1))×$(size(V, 2)) vectors and $(size(AV, 1))×$(size(AV, 2)) products of a space of dimension $(m)")))
    slots = _slots(ws)
    for c0 in 0:slots:(size(V, 2) - 1)
        nd = min(slots, size(V, 2) - c0)
        for k in 1:nd
            _load_rotation!(ws, view(V, :, c0 + k), k)
        end
        _form_response!(ws, nd)
        for k in 1:nd
            _store_product!(view(AV, :, c0 + k), ws, view(V, :, c0 + k), k)
        end
    end
    return AV
end
_slots(ws::StabilityWorkspace) = _response_slots(ws.response)
_slots(ws::ROHFStabilityWorkspace) = _slots(ws.u)

@noinline _davidson_error(::AnyStabilityWorkspace, max_products::Int) =
    throw(NumericalError(@msg("stability: Davidson not converged within max_products = $(max_products); raise `max_products` of `stability` or `stability_max_products` of `run_scf`")))

function _log_stability(logger::Logger, rep::StabilityReport)
    λ = isempty(rep.eigenvalues) ? "none" : fmt_exp(rep.eigenvalues[1], 6)
    log_print(
        logger, Normal,
        "scf: stability " * String(rep.kind) * ": lowest eigenvalue " * λ * (rep.stable ? ", stable" : ", unstable") *
            " (" * fmt_int(rep.products, 1) * " products)",
    )
    return nothing
end

# The stability request of `run_scf`, checked before anything is computed.
function _check_stability_request(ref::AbstractReference, stability::Symbol, max_follow::Int, max_products::Int, method::AbstractMethod)
    (stability === :none || !(ref isa RestrictedOpenReference)) || _rohf_error()
    stability in (:none, :check, :follow) ||
        throw(ArgumentError(@msg("scf: stability must be :none, :check or :follow, got :$(stability)")))
    max_follow >= 0 || throw(ArgumentError(@msg("scf: max_follow must be ≥ 0, got $(max_follow)")))
    max_products >= 1 ||
        throw(ArgumentError(@msg("scf: stability_max_products must be ≥ 1, got $(max_products)")))
    (stability === :none || method isa StabilityMethod) ||
        throw(ArgumentError(@msg("scf: the stability analysis is built for HartreeFock and KohnSham, got $(nameof(typeof(method)))")))
    return nothing
end

# Only Hartree–Fock and Kohn–Sham have a stability analysis; `_check_stability_request` throws the same error first.
_run_with_stability(ref, mol, bs, method::AbstractMethod, args...) =
    throw(ArgumentError(@msg("scf: the stability analysis is built for HartreeFock and KohnSham, got $(nameof(typeof(method)))")))

# A run with `stability = :check` or `:follow`: each run's result is analyzed on that run's integrals
# and logged; under `:follow` an unstable result is rerun from its orbitals rotated along the lowest
# mode, at most `max_follow` times.
function _run_with_stability(
        ref::AbstractReference, mol::Molecule, bs::BasisSet{T}, method::StabilityMethod, guess::StartGuess, stability::Symbol,
        max_follow::Int, max_products::Int, options::SCFOptions{T}, logger::Logger, cancel::Threads.Atomic{Bool}, S, H, boys::F, boys_eri::G,
    ) where {T, F, G}
    r, next, unstable, λ = _run_checked(ref, mol, bs, method, guess, stability, max_products, options, logger, cancel, S, H, boys, boys_eri)
    follows = 0
    while unstable
        follows == max_follow && throw(
            SCFNotConverged(@msg("stability: still unstable after $(max_follow) follows, lowest eigenvalue $(Float64(λ))"))
        )
        follows += 1
        log_print(logger, Normal, @msg("scf: following the instability (eigenvalue $(Float64(λ))), rerun $(follows) of at most $(max_follow)"))
        r, next, unstable, λ = _run_checked(ref, mol, bs, method, next, stability, max_products, options, logger, cancel, S, H, boys, boys_eri)
    end
    return r
end

# One run from `guess` and its stability analysis on the integrals of the run's builder (`_release_workers`). Returns the result, the guess of the next run (the result's own orbitals when no follow
# is due), whether a follow is due and the lowest eigenvalue.
function _run_checked(
        ref::AbstractReference, mol::Molecule, bs::BasisSet{T}, method::AbstractMethod, guess::StartGuess, stability::Symbol,
        max_products::Int, options::SCFOptions{T}, logger::Logger, cancel::Threads.Atomic{Bool}, S, H, boys::F, boys_eri::G,
    ) where {T, F, G}
    st = SCFState(ref, mol, bs, method; options, guess, S, H, logger, boys, boys_eri)
    r, rep = try
        _check_analysis_context(st.builder)
        r = resume_scf(st; logger, cancel)
        unpark!(st.builder)
        fock = _result_fock(r, st.builder)
        _release_workers(st.builder)
        r, _analyze(r, st.builder, fock, stability, max_products, mol, bs, options, logger)
    finally
        close(st)
    end
    if stability === :follow && !rep.stable
        next = _follow_guess(r, rep, method, ref, mol, bs, st.S, st.H, options, boys, boys_eri, logger)
        return r, _start_guess(next, ref, T), true, rep.eigenvalues[1]
    end
    return r, _start_guess(DensityGuess(r.density, r.mo_coefficients, r.occupations), ref, T), false, _lowest(rep)
end

# The guess of the rerun, its energies from a Fock builder of the run's method.
function _follow_guess(r::SCFResult, rep::StabilityReport, method, ref, mol::Molecule, bs::BasisSet, S, H, options::SCFOptions, boys::F, boys_eri::G, logger::Logger) where {F, G}
    b = _state_builder(method, ref, bs, mol, S, H, options, nalpha(mol), boys, boys_eri, logger)
    return try
        _rotated_guess(b, rep, r, H)
    finally
        close(b)
    end
end

# The analysis of a run's result, each report logged: RHF → RHF and RHF → UHF for a restricted run,
# UHF → UHF for an unrestricted one, at `tol = √eps(T)`; returns the report whose instability the run itself can follow.
function _analyze(
        r::SCFResult{RestrictedReference, 1, T}, b, F::NTuple{1, Matrix{T}}, stability::Symbol, max_products::Int, mol::Molecule, bs::BasisSet{T},
        options::SCFOptions{T}, logger::Logger,
    ) where {T}
    tol = sqrt(eps(T))
    rep = _analysis(r, b, F, :rhf_singlet, mol, bs, 1, tol, max_products, options)
    _log_stability(logger, rep)
    trep = _analysis(r, b, F, :rhf_triplet, mol, bs, 1, tol, max_products, options)
    _log_stability(logger, trep)
    if stability === :follow && rep.stable && !trep.stable
        throw(
            SCFNotConverged(
                @msg("stability: the restricted solution has an RHF → UHF (triplet) instability, eigenvalue $(Float64(trep.eigenvalues[1])); a restricted run cannot follow it: use run_scf_follow, which follows it as UHF, or rerun with UnrestrictedReference() and stability = :follow")
            )
        )
    end
    return rep
end
_analyze(::SCFResult{RestrictedOpenReference}, b, F, stability::Symbol, max_products::Int, mol, bs, options, logger::Logger) = _rohf_error()
function _analyze(
        r::SCFResult{UnrestrictedReference, 2, T}, b, F::NTuple{2, Matrix{T}}, stability::Symbol, max_products::Int, mol::Molecule, bs::BasisSet{T},
        options::SCFOptions{T}, logger::Logger,
    ) where {T}
    rep = _analysis(r, b, F, :uhf, mol, bs, 1, sqrt(eps(T)), max_products, options)
    _log_stability(logger, rep)
    return rep
end

_lowest(rep::StabilityReport{T}) where {T} = isempty(rep.eigenvalues) ? zero(T) : rep.eigenvalues[1]

# The guess of the rerun: the orbitals rotated along the lowest mode, `C ← C exp(−λX)` with `X` the
# generator of the mode, and their densities; `λ` is the angle `jπ/32`, `j = 1, …, 16`, of the lowest
# energy. Throws `SCFNotConverged` when no angle lowers the energy.
function _rotated_guess(b::AbstractFockBuilder{T}, rep::StabilityReport{T}, r::SCFResult{R, N, T}, H::Matrix{T}) where {T, N, R}
    X = _generators(r, view(rep.vectors, :, 1))
    best = _rotated_energy(b, r, X, zero(T), H)[1]
    λbest = zero(T)
    for j in 1:16
        λ = T(j * π / 32)
        E = _rotated_energy(b, r, X, λ, H)[1]
        if E < best
            best, λbest = E, λ
        end
    end
    λbest > 0 || throw(
        SCFNotConverged(@msg("stability: no rotation along the unstable mode (eigenvalue $(Float64(rep.eigenvalues[1]))) lowers the energy"))
    )
    _, C, P = _rotated_energy(b, r, X, λbest, H)
    return DensityGuess(P, C, map(copy, r.occupations))
end

# The generator `X_σ` of each channel of a mode `v` in the result's orbital order: `X[a, i] = κ_ia`,
# `X[i, a] = −κ_ia`, `κ_σ` read from `v` as `orbital_hessian_product!` lays it out.
_generators(r::SCFResult, v::AbstractVector) = _generators(r.mo_coefficients, r.occupations, v)
function _generators(C::NTuple{N, Matrix{T}}, occs::NTuple{N, Vector{T}}, v::AbstractVector{T}) where {N, T}
    g = N == 1 ? 2 : 1
    n = size(C[1], 2)
    X = ntuple(_ -> zeros(T, n, n), Val(N))
    j = first(axes(v, 1))
    for σ in 1:N
        occ = occs[σ]
        o, u = findall(x -> x == g, occ), findall(iszero, occ)
        for a in u, i in o
            X[σ][a, i] = v[j]
            X[σ][i, a] = -v[j]
            j += 1
        end
    end
    return X
end

# The energy (without the nuclear repulsion), orbitals and densities of `C exp(−λX)`.
function _rotated_energy(b::AbstractFockBuilder{T}, r::SCFResult{R, N, T}, X::NTuple{N, Matrix{T}}, λ::T, H::Matrix{T}) where {T, N, R}
    C = ntuple(σ -> r.mo_coefficients[σ] * exp(-λ * X[σ]), Val(N))
    P = ntuple(σ -> C[σ] * (r.occupations[σ] .* transpose(C[σ])), Val(N))
    F = ntuple(_ -> similar(H), Val(N))
    c = fock!(F, b, P, C, r.occupations)
    return _core_energy(P, H) + total(c), C, P
end

"""
    run_scf_follow(mol, bs::BasisSet{T}, method::Union{HartreeFock, KohnSham}; options = SCFOptions{T}(),
                   guess = DefaultGuess(), logger = Logger(devnull, devnull; verbosity = Silent),
                   cancel = Threads.Atomic{Bool}(false), boys = boys!, boys_eri = boys, max_follow = 3,
                   stability_max_products = 200)
        -> SCFResult{UnrestrictedReference, 2, T}

A restricted run whose result is checked for an instability toward UHF and followed when one is
found. The restricted result is written in UHF form (each spin channel holds half the density and the
occupations, and the restricted Fock matrix, orbitals and orbital energies) and analyzed in the
UHF → UHF kind, whose Hessian at a restricted point holds both the RHF → RHF and the RHF → UHF
(triplet) rotations. Stable: the UHF form of the restricted result is returned. Unstable: the switch
is logged at `Normal` and an unrestricted run starts from the orbitals rotated along the lowest mode,
as [`run_scf`](@ref) with `stability = :follow` rotates them, and follows any further instability at
most `max_follow` times. The result is always unrestricted.

Throws the errors of [`run_scf`](@ref) and of its `stability = :follow`; `max_follow < 0` or
`stability_max_products < 1` throws an `ArgumentError`.
"""
function run_scf_follow(
        mol::Molecule, bs::BasisSet{T}, method::StabilityMethod; options::SCFOptions{T} = SCFOptions{T}(),
        guess = DefaultGuess(), logger::Logger = Logger(devnull, devnull; verbosity = Silent),
        cancel::Threads.Atomic{Bool} = Threads.Atomic{Bool}(false), boys::F = boys!, boys_eri::G = boys,
        max_follow::Int = 3, stability_max_products::Int = 200,
    ) where {T <: AbstractFloat, F, G}
    _check_stability_request(RestrictedReference(), :follow, max_follow, stability_max_products, method)
    S, H = _one_electron(bs, mol, nothing, nothing, boys, options)
    r = run_scf(RestrictedReference(), mol, bs, method; options, guess, logger, cancel, S, H, boys, boys_eri)
    u = _as_unrestricted(r)
    U = UnrestrictedReference()
    b = _state_builder(method, U, bs, mol, S, H, options, nalpha(mol), boys, boys_eri, logger)
    rep = try
        _check_analysis_context(b)
        fock = _result_fock(u, b)
        _release_workers(b)
        _analysis(u, b, fock, :uhf, mol, bs, 1, sqrt(eps(T)), stability_max_products, options)
    finally
        close(b)
    end
    _log_stability(logger, rep)
    rep.stable && return u
    log_print(
        logger, Normal,
        @msg("scf: the restricted solution is unstable toward UHF (eigenvalue $(Float64(rep.eigenvalues[1]))): switching to UHF")
    )
    next = _follow_guess(u, rep, method, U, mol, bs, S, H, options, boys, boys_eri, logger)
    return _run_with_stability(U, mol, bs, method, _start_guess(next, U, T), :follow, max_follow, stability_max_products, options, logger, cancel, S, H, boys, boys_eri)
end

# A restricted result in UHF form: half the density and the occupations in each channel, the
# restricted Fock matrix, orbitals and orbital energies in both (at Pα = Pβ = P/2 the UHF Fock matrix
# of each channel is the restricted one).
function _as_unrestricted(r::SCFResult{RestrictedReference, 1, T}) where {T}
    P, n = r.density[1] ./ 2, r.occupations[1] ./ 2
    F, C, ε = r.fock[1], r.mo_coefficients[1], r.mo_energies[1]
    return SCFResult{UnrestrictedReference, 2, T}(
        UnrestrictedReference(), r.energy, r.iterations, (P, copy(P)), (copy(F), copy(F)), (copy(C), copy(C)),
        (copy(ε), copy(ε)), (n, copy(n)), r.n_alpha, r.n_beta, r.energy_components, copy(r.history),
    )
end
