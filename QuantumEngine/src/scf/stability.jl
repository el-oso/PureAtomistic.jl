# The stability analysis of a converged Hartree–Fock solution (R. Seeger, J. A. Pople, J. Chem. Phys.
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
    StabilityWorkspace(r::SCFResult{R, N, T}, b::Union{HFBuilder{T}, RIBuilder{T}}; kind)
        -> StabilityWorkspace{T, N, B}

The buffers of [`orbital_hessian_product!`](@ref) on the converged result `r` with the Fock builder
`b` of its run (or one of the same method and basis): the occupied orbitals `C_o` and virtual
orbitals `C_v` of each spin channel (the columns of `r.mo_coefficients` with occupation 2
(restricted) or 1 (unrestricted), and those with occupation 0, in their order), the Fock matrix `F`
of `r.density` built once by `fock!`, its blocks `F̃_oo = C_oᵀ F C_o` and `F̃_vv = C_vᵀ F C_v`, the
diagonal `s (F̃_vv[a, a] − F̃_oo[i, i])` of the Hessian's Fock term (the preconditioner of
[`stability`](@ref); `s = 4` restricted, 2 unrestricted), and the scratch of one product.

`kind` is `:rhf_singlet` (the default) or `:rhf_triplet` for a restricted result and `:uhf` (the
default) for an unrestricted one. Throws `NotImplemented("10 §KS stability", …)` for a result with an
exchange-correlation energy term (Kohn–Sham: the Hessian needs the XC kernel); an `ArgumentError` for
a `kind` that does not match the reference, and for an occupation other than 0 or a full orbital
(smearing); a `DimensionMismatch` when `b` is not of the result's basis size; and the errors of
`fock!`.
"""
struct StabilityWorkspace{T <: AbstractFloat, N, B <: AbstractFockBuilder{T}}
    builder::B
    kind::Symbol
    scale::T
    Co::NTuple{N, Matrix{T}}
    Cv::NTuple{N, Matrix{T}}
    Foo::NTuple{N, Matrix{T}}
    Fvv::NTuple{N, Matrix{T}}
    diagonal::Vector{T}
    κ::NTuple{N, Matrix{T}}
    Hκ::NTuple{N, Matrix{T}}
    B::NTuple{N, Matrix{T}}
    D::NTuple{N, Matrix{T}}
    J::NTuple{N, Matrix{T}}
    K::NTuple{N, Matrix{T}}
    GCv::NTuple{N, Matrix{T}}
    U::NTuple{N, Matrix{T}}
    W::NTuple{N, Matrix{T}}
    K2::Matrix{T}
end

"""
    ROHFStabilityWorkspace(r::SCFResult{RestrictedOpenReference, 2, T}, b::Union{HFBuilder{T}, RIBuilder{T}})
        -> ROHFStabilityWorkspace{T, B}

The buffers of [`orbital_hessian_product!`](@ref) on the restricted open-shell result `r` with the Fock
builder `b` of its run: the response buffers of an unrestricted workspace on the α and β occupied and
virtual orbitals of `r`, the Fock matrices `F̃_σ = Cᵀ F_σ C` in the orbital basis, the dimensions
`n_c = n_β`, `n_o = n_α − n_β` and `n_v` of the closed, open and virtual spaces, and the diagonal
`2 Σ_σ (d_σp − d_σq)(F̃_σ,qq − F̃_σ,pp)` of the Fock term for each rotation pair `(p, q)` (the
preconditioner of [`stability`](@ref); `d_σ` is 1 for an orbital occupied in channel σ and 0 otherwise).
Throws what `StabilityWorkspace` throws for the occupations, `NotImplemented("10 §KS stability", …)`
for a Kohn–Sham result, and a `DimensionMismatch` when `b` is not of the result's basis size.
"""
struct ROHFStabilityWorkspace{T <: AbstractFloat, B <: AbstractFockBuilder{T}}
    u::StabilityWorkspace{T, 2, B}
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

# A Kohn–Sham result carries an exchange-correlation energy; its Hessian needs the XC kernel.
function _check_not_kohn_sham(r::SCFResult)
    iszero(r.energy_components.xc) ||
        throw(NotImplemented("10 §KS stability", "the stability analysis of a Kohn–Sham result needs the XC kernel"))
    return nothing
end

function StabilityWorkspace(
        r::SCFResult{R, N, T}, b::Union{HFBuilder{T}, RIBuilder{T}}; kind::Symbol = _default_kind(r),
    ) where {R, N, T}
    _check_not_kohn_sham(r)
    _check_kind(r, kind)
    return _stability_buffers(r, b, kind)
end

function _stability_buffers(r::SCFResult{R, N, T}, b::Union{HFBuilder{T}, RIBuilder{T}}, kind::Symbol) where {R, N, T}
    n = size(r.mo_coefficients[1], 1)
    size(b.H, 1) == n ||
        throw(DimensionMismatch(@msg("scf: StabilityWorkspace needs a builder of $(n) basis functions, got $(size(b.H, 1))")))
    g = N == 1 ? 2 : 1
    for occ in r.occupations
        all(x -> iszero(x) || x == g, occ) ||
            throw(ArgumentError(@msg("scf: the stability analysis needs occupations of 0 or $(g) (no smearing)")))
    end
    F = ntuple(_ -> zeros(T, n, n), Val(N))
    fock!(F, b, r.density, r.mo_coefficients, r.occupations)
    return _stability_workspace(b, kind, F, r.mo_coefficients, r.occupations)
end

# The workspace at orbitals `C` of occupations `occ` (0 or `g`) whose density has the Fock matrices `F`.
function _stability_workspace(
        b::B, kind::Symbol, F::NTuple{N, Matrix{T}}, C::NTuple{N, Matrix{T}}, occ::NTuple{N, Vector{T}},
    ) where {T, N, B <: AbstractFockBuilder{T}}
    n = size(C[1], 1)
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
    return StabilityWorkspace{T, N, typeof(b)}(
        b, kind, scale, Co, Cv, Foo, Fvv, diagonal,
        map((p, q) -> zeros(T, p, q), no, nv), map((p, q) -> zeros(T, p, q), no, nv), map(p -> zeros(T, n, p), no),
        ntuple(_ -> zeros(T, n, n), Val(N)), ntuple(_ -> zeros(T, n, n), Val(N)), ntuple(_ -> zeros(T, n, n), Val(N)),
        map(q -> zeros(T, n, q), nv), map(p -> zeros(T, n, p), no), map(p -> zeros(T, n, p), no), zeros(T, n, n),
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
`D_σ = C_o κ_σ C_vᵀ + C_v κ_σᵀ C_oᵀ` and J and K of a first-order density formed by the builder
(exact: the Fock matrix is affine in the density):

- `:rhf_singlet`: `Hκ = 4 (κ F̃_vv − F̃_oo κ + C_oᵀ (2J(D) − K(D)) C_v)`;
- `:rhf_triplet`: `Hκ = 4 (κ F̃_vv − F̃_oo κ − C_oᵀ K(D) C_v)`;
- `:uhf`: `Hκ_σ = 2 (κ_σ F̃_σ,vv − F̃_σ,oo κ_σ + C_σ,oᵀ (J(D_α + D_β) − K(D_σ)) C_σ,v)`.

J and K are those of the run's path: one `jk!` call on the exact paths, `ri_coulomb!` or `coulomb!`
for J and `exchange!` for K on `RIJ`; `RIJK` and `RIK` form K(D) from orbitals, as
`(K(U Uᵀ) − K(W Wᵀ)) / 2` with `U = C_o + C_v κᵀ` and `W = C_o − C_v κᵀ` (two `ri_exchange!` calls).
J and K are read from their lower triangles. Allocates nothing.

Throws a `DimensionMismatch` when `κ` or `Hκ` is not of the rotation space's length, and an
`ArgumentError` when they share memory.
"""
function orbital_hessian_product!(Hκ::AbstractVector, ws::StabilityWorkspace{T, N}, κ::AbstractVector) where {T, N}
    m = length(ws.diagonal)
    (length(κ) == m && length(Hκ) == m) || throw(
        DimensionMismatch(@msg("scf: orbital_hessian_product! needs κ and Hκ of length $(m), got $(length(κ)) and $(length(Hκ))"))
    )
    Base.mightalias(Hκ, κ) && throw(ArgumentError("scf: orbital_hessian_product! needs Hκ and κ that share no memory"))
    j = first(axes(κ, 1))
    for σ in 1:N
        K = ws.κ[σ]
        for k in eachindex(K)
            K[k] = T(κ[j])
            j += 1
        end
    end
    _response_product!(ws)
    s = ws.scale
    for σ in 1:N
        H, K = ws.Hκ[σ], ws.κ[σ]
        mul!(H, K, ws.Fvv[σ], s, one(T))
        mul!(H, ws.Foo[σ], K, -s, one(T))
    end
    j = first(axes(Hκ, 1))
    for σ in 1:N
        H = ws.Hκ[σ]
        for k in eachindex(H)
            Hκ[j] = H[k]
            j += 1
        end
    end
    return Hκ
end

# The response part of the product for the rotation in `ws.κ`: `ws.Hκ[σ] = s C_σ,oᵀ G_σ C_σ,v`, `G` the
# response potential of the first-order densities `D_σ = C_o κ_σ C_vᵀ + C_v κ_σᵀ C_oᵀ`.
function _response_product!(ws::StabilityWorkspace{T, N}) where {T, N}
    for σ in 1:N
        mul!(ws.B[σ], ws.Cv[σ], transpose(ws.κ[σ]))
        mul!(ws.D[σ], ws.B[σ], transpose(ws.Co[σ]))
        _add_transpose!(ws.D[σ])
    end
    _response_jk!(ws, ws.builder)
    _response_potential!(ws)
    for σ in 1:N
        mul!(ws.GCv[σ], ws.D[σ], ws.Cv[σ])
        mul!(ws.Hκ[σ], transpose(ws.Co[σ]), ws.GCv[σ], ws.scale, zero(T))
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

# J and K of the first-order densities `ws.D` into `ws.J` and `ws.K`. A builder that is not plain
# Hartree–Fock has terms whose response the product does not include.
_response_jk!(::StabilityWorkspace{T, N}, b::AbstractFockBuilder) where {T, N} =
    throw(ArgumentError(@msg("scf: the stability analysis is built for Hartree–Fock builders, got $(nameof(typeof(b)))")))
function _response_jk!(ws::StabilityWorkspace, b::HFBuilder)
    _jk!(ws.J, ws.K, b.jk, ws.D)
    return nothing
end
function _response_jk!(ws::StabilityWorkspace{T, N}, b::RIBuilder) where {T, N}
    for σ in 1:N
        _coulomb!(ws.J[σ], b, ws.D[σ])
        _response_exchange!(ws, b, σ)
    end
    return nothing
end

function _response_exchange!(ws::StabilityWorkspace{T}, b::RIBuilder{T, <:RIJ}, σ::Int) where {T}
    exchange!(ws.K[σ], b.jk, b.jk.eng, ws.D[σ])
    return nothing
end
# K(D) of D = A Bᵀ + B Aᵀ (A = C_o, B = C_v κᵀ) from orbitals: U Uᵀ − W Wᵀ = 2D for U = A + B and
# W = A − B, and the fitted exchange is linear in the density.
function _response_exchange!(ws::StabilityWorkspace{T}, b::RIBuilder{T, <:Union{RIJK, RIK}}, σ::Int) where {T}
    K, K2, U, W, A, B = ws.K[σ], ws.K2, ws.U[σ], ws.W[σ], ws.Co[σ], ws.B[σ]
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

# The response potential G of each channel into `ws.D`, from the lower triangles of J and K, mirrored:
# `2J − K` (singlet), `−K` (triplet), `J_α + J_β − K_σ` (unrestricted).
function _response_potential!(ws::StabilityWorkspace{T, N}) where {T, N}
    n = size(ws.D[1], 1)
    triplet = ws.kind === :rhf_triplet
    for σ in 1:N
        G, Kσ = ws.D[σ], ws.K[σ]
        for j in 1:n, i in j:n
            Jij = N == 1 ? (triplet ? zero(T) : 2 * ws.J[1][i, j]) : ws.J[1][i, j] + ws.J[N][i, j]
            G[i, j] = Jij - Kσ[i, j]
        end
        _mirror_lower!(G)
    end
    return nothing
end

function ROHFStabilityWorkspace(r::SCFResult{RestrictedOpenReference, 2, T}, b::Union{HFBuilder{T}, RIBuilder{T}}) where {T}
    _check_not_kohn_sham(r)
    u = _stability_buffers(r, b, :rohf)
    _check_rohf_orbitals(r)
    n = size(r.mo_coefficients[1], 1)
    F = ntuple(_ -> zeros(T, n, n), Val(2))
    fock!(F, b, r.density, r.mo_coefficients, r.occupations)
    return _rohf_workspace(b, u, F, r.mo_coefficients[1], r.n_alpha, r.n_beta)
end

# The workspace `u` of the shared orbitals `C` with `na` α and `nb` β electrons, whose density has the
# Fock matrices `F`.
function _rohf_workspace(
        b::B, u::StabilityWorkspace{T, 2, B}, F::NTuple{2, Matrix{T}}, C::Matrix{T}, na::Int, nb::Int,
    ) where {T, B <: AbstractFockBuilder{T}}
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
    return ROHFStabilityWorkspace{T, typeof(b)}(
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
function orbital_hessian_product!(Hκ::AbstractVector, ws::ROHFStabilityWorkspace{T}, κ::AbstractVector) where {T}
    m = length(ws.diagonal)
    (length(κ) == m && length(Hκ) == m) || throw(
        DimensionMismatch(@msg("scf: orbital_hessian_product! needs κ and Hκ of length $(m), got $(length(κ)) and $(length(Hκ))"))
    )
    Base.mightalias(Hκ, κ) && throw(ArgumentError("scf: orbital_hessian_product! needs Hκ and κ that share no memory"))
    u, nc, X = ws.u, ws.nc, ws.X
    na = nc + ws.no
    n = na + ws.nv
    _rohf_rotation!(X, κ, nc, na)
    # The unrestricted workspace's rotation blocks: occupied α × virtual α and occupied β × virtual β.
    for (σ, nocc) in ((1, na), (2, nc))
        K = u.κ[σ]
        for a in axes(K, 2), i in axes(K, 1)
            K[i, a] = X[nocc + a, i]
        end
    end
    _response_product!(u)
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
    return Hκ
end

"""
    stability(r::SCFResult, mol, bs::BasisSet{T}, method::HartreeFock; kind, nroots = 1,
              tol = sqrt(eps(T)), max_products = 200, options = SCFOptions{T}()) -> StabilityReport{T}

The stability analysis of the converged Hartree–Fock result `r` of `mol` in `bs`: the `nroots`
lowest eigenvalues of its real orbital Hessian (Seeger and Pople, 1977) of kind `kind`, RHF → RHF
(`:rhf_singlet`, the default of a restricted result), RHF → UHF (`:rhf_triplet`), UHF → UHF
(`:uhf`, the default of an unrestricted one) or ROHF → ROHF (`:rohf`, the default and only kind of a
restricted open-shell result, analyzed with a [`ROHFStabilityWorkspace`](@ref)). The Fock builder of `method` is built as
[`SCFState`](@ref) builds it (the one-electron integrals with the options' workers and memory limit)
and closed before the function returns; the products are those of [`orbital_hessian_product!`](@ref).

Davidson's method on the products: the start is the unit vector at each of the `nroots` smallest
diagonal entries of the Fock term; each iteration diagonalizes the projected matrix and adds, per
root whose residual `‖Hx − θx‖` is above `tol`, the residual divided entry by entry by `θ − d_k`
(`d` the diagonal; a divisor below `√eps(T)` in size takes that size with its sign), orthogonalized
twice against the subspace and kept when at least `1e-3` of its norm remains (else the residual
itself, under the same rule). The subspace holds at most `max(8 nroots, 2 nroots + 64)` vectors
(and at most the space's dimension); when it is full it restarts from the `max(nroots, min(2 nroots + 8, half the subspace))`
lowest Ritz vectors. The
iteration stops when every residual is within `tol`, or when the subspace spans the whole space.
`stable` holds when the lowest eigenvalue is at least `−tol`.

Throws `NotImplemented("10 §KS stability", …)` for a Kohn–Sham result (an XC energy term) and, for
another method than `HartreeFock`, an `ArgumentError`; an `ArgumentError` when `nroots` is not in
`1:m` (`m` the dimension of the rotation space, when positive), `tol` is not finite and positive
or `max_products` is below 1, and for a `kind` other than `:rohf` on a restricted open-shell result; a
`NumericalError` when more than `max_products` products would be needed or no new direction remains; and the errors of [`StabilityWorkspace`](@ref) and
`fock_builder`.
"""
function stability(
        r::SCFResult{R, N, T}, mol::Molecule, bs::BasisSet{T}, method::HartreeFock; kind::Symbol = _default_kind(r),
        nroots::Int = 1, tol::Real = sqrt(eps(T)), max_products::Int = 200, options::SCFOptions{T} = SCFOptions{T}(),
    ) where {R, N, T}
    _check_not_kohn_sham(r)
    R === RestrictedOpenReference ? _check_rohf_kind(kind) : _check_kind(r, kind)
    t = T(tol)
    _check_davidson(nroots, t, max_products)
    S, H = _one_electron(bs, mol, nothing, nothing, boys!, options)
    b = _state_builder(method, r.reference, bs, mol, S, H, options, nalpha(mol), boys!, boys!, Logger(devnull, devnull; verbosity = Silent))
    try
        return _davidson(_workspace(r, b, kind), nroots, t, max_products)
    finally
        close(b)
    end
end

_workspace(r::SCFResult, b, kind::Symbol) = StabilityWorkspace(r, b; kind)
_workspace(r::SCFResult{RestrictedOpenReference}, b, ::Symbol) = ROHFStabilityWorkspace(r, b)

function stability(r::SCFResult{R, N, T}, mol::Molecule, bs::BasisSet{T}, method::AbstractMethod; kw...) where {R, N, T}
    _check_not_kohn_sham(r)
    throw(ArgumentError(@msg("scf: the stability analysis is built for HartreeFock, got $(nameof(typeof(method)))")))
end

function _check_davidson(nroots::Int, tol::T, max_products::Int) where {T}
    nroots >= 1 || throw(ArgumentError(@msg("scf: stability needs nroots ≥ 1, got $(nroots)")))
    (isfinite(tol) && tol > 0) || throw(ArgumentError(@msg("scf: stability needs a finite positive tol, got $(Float64(tol))")))
    max_products >= 1 || throw(ArgumentError(@msg("scf: stability needs max_products ≥ 1, got $(max_products)")))
    return nothing
end

# Davidson's method for the `nroots` lowest eigenpairs of the orbital Hessian of `ws`.
function _davidson(
        ws::AnyStabilityWorkspace{T}, nroots::Int, tol::T, max_products::Int,
        limit::Int = _max_subspace(length(ws.diagonal), nroots),
    ) where {T}
    d = ws.diagonal
    m = length(d)
    iszero(m) && return StabilityReport{T}(T[], zeros(T, 0, 0), ws.kind, true, 0)
    nroots <= m ||
        throw(ArgumentError(@msg("scf: stability needs nroots ≤ $(m), the dimension of the rotation space, got $(nroots)")))
    maxsub = min(m, max(limit, nroots + 6))
    nkeep = _kept_vectors(maxsub, nroots)
    V, AV = zeros(T, m, maxsub), zeros(T, m, maxsub)
    x0 = zeros(T, m)
    # The seeds: unit vectors at the smallest diagonal entries and two pseudo-random vectors of fixed
    # seeds. A unit vector lies in one symmetry block of the rotations; a random vector touches every
    # block with generic weights, so a low root in a block holding no unit seed is still reached.
    order = sortperm(d)
    k = max(0, min(m, nroots + 4, maxsub - 2))
    for c in 1:k
        V[order[c], c] = one(T)
    end
    for seed in (0x5eed0001, 0x5eed0002)
        k < maxsub && _append!(V, k, _random_fill!(x0, UInt64(seed))) && (k += 1)
    end
    products = 0
    for c in 1:k
        products = _product!(ws, AV, V, c, products, max_products)
    end
    x, res, Vtmp, AVtmp = zeros(T, m), zeros(T, m), zeros(T, m, nkeep), zeros(T, m, nkeep)
    guard = sqrt(eps(T))
    local θ, Y
    while true
        θ, Y = _ritz(V, AV, k)
        converged = true
        added = 0
        for root in 1:nroots
            _residual!(x, res, V, AV, Y, θ[root], k, root)
            norm(res) <= tol && continue
            converged = false
            k + added < maxsub || continue
            for i in eachindex(res, d, x)
                δ = θ[root] - d[i]
                x[i] = res[i] / (abs(δ) < guard ? copysign(guard, δ) : δ)
            end
            if _append!(V, k + added, x) || _append!(V, k + added, res)
                added += 1
            end
        end
        (converged || k == m) && break
        if iszero(added)
            k < maxsub && throw(NumericalError(@msg("stability: Davidson found no new direction after $(products) products")))
            # The subspace is full: restart from the `nkeep` lowest Ritz vectors.
            mul!(Vtmp, view(V, :, 1:k), view(Y, :, 1:nkeep))
            mul!(AVtmp, view(AV, :, 1:k), view(Y, :, 1:nkeep))
            copyto!(view(V, :, 1:nkeep), Vtmp)
            copyto!(view(AV, :, 1:nkeep), AVtmp)
            k = nkeep
            continue
        end
        for c in (k + 1):(k + added)
            products = _product!(ws, AV, V, c, products, max_products)
        end
        k += added
    end
    return _report(ws, V, θ, Y, k, nroots, tol, products)
end

# The subspace limit of Davidson's method for `nroots` roots in a space of dimension `m`: a product
# costs far more than the orthogonalization of a vector, and the lowest roots of a large system sit in
# a dense cluster that a long subspace resolves in fewer products. `limit` below `nroots + 6` is raised
# to it, so that a restart leaves room for new vectors.
_max_subspace(m::Int, nroots::Int) = min(m, max(8nroots, 2nroots + 64))

# The Ritz vectors a restart keeps: the roots and a few more, half the subspace at most.
_kept_vectors(maxsub::Int, nroots::Int) = max(nroots, min(2nroots + 8, maxsub ÷ 2))

# Fills `x` with numbers in [-1, 1) from the SplitMix64 sequence of `seed`; a fixed seed keeps the
# analysis deterministic.
function _random_fill!(x::Vector{T}, seed::UInt64) where {T}
    s = seed
    for i in eachindex(x)
        s += 0x9e3779b97f4a7c15
        z = s
        z = (z ⊻ (z >> 30)) * 0xbf58476d1ce4e5b9
        z = (z ⊻ (z >> 27)) * 0x94d049bb133111eb
        z ⊻= z >> 31
        x[i] = T(2 * ((z >> 11) * 0x1p-53) - 1)
    end
    return x
end

# The product of column `c` of `V` into column `c` of `AV`; throws past `max_products`.
function _product!(ws::AnyStabilityWorkspace, AV::Matrix, V::Matrix, c::Int, products::Int, max_products::Int)
    products < max_products ||
        throw(NumericalError(@msg("stability: Davidson not converged within max_products = $(max_products); raise `max_products` of `stability` or `stability_max_products` of `run_scf`")))
    orbital_hessian_product!(view(AV, :, c), ws, view(V, :, c))
    return products + 1
end

# The eigenvalues and eigenvectors of the projected matrix `Vᵀ AV` of the first `k` columns,
# symmetrized.
function _ritz(V::Matrix{T}, AV::Matrix{T}, k::Int) where {T}
    A = transpose(view(V, :, 1:k)) * view(AV, :, 1:k)
    for j in 1:k, i in (j + 1):k
        a = (A[i, j] + A[j, i]) / 2
        A[i, j] = a
        A[j, i] = a
    end
    E = eigen(Symmetric(A))
    return E.values, E.vectors
end

# The Ritz vector `x` of `root` and its residual `AV y − θ V y`.
function _residual!(x::Vector{T}, res::Vector{T}, V::Matrix{T}, AV::Matrix{T}, Y::Matrix{T}, θ::T, k::Int, root::Int) where {T}
    y = view(Y, :, root)
    mul!(x, view(V, :, 1:k), y)
    mul!(res, view(AV, :, 1:k), y)
    for i in eachindex(res, x)
        res[i] -= θ * x[i]
    end
    return nothing
end

# `x` normalized, orthogonalized twice against the first `k` columns of `V`, into column `k + 1`
# when at least 1e-3 of its norm remains; returns whether it was added. `x` is left unchanged.
function _append!(V::Matrix{T}, k::Int, x::Vector{T}) where {T}
    v = view(V, :, k + 1)
    nx = norm(x)
    (isfinite(nx) && nx > 0) || return false
    for i in eachindex(v, x)
        v[i] = x[i] / nx
    end
    for _ in 1:2, c in 1:k
        u = view(V, :, c)
        p = dot(u, v)
        for i in eachindex(v, u)
            v[i] -= p * u[i]
        end
    end
    nv = norm(v)
    if nv < T(1.0e-3)
        fill!(v, zero(T))
        return false
    end
    for i in eachindex(v)
        v[i] /= nv
    end
    return true
end

function _report(ws::AnyStabilityWorkspace{T}, V::Matrix{T}, θ::Vector{T}, Y::Matrix{T}, k::Int, nroots::Int, tol::T, products::Int) where {T}
    X = view(V, :, 1:k) * view(Y, :, 1:nroots)
    λ = θ[1:nroots]
    return StabilityReport{T}(λ, X, ws.kind, λ[1] >= -tol, products)
end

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
    (stability === :none || method isa HartreeFock) ||
        throw(ArgumentError(@msg("scf: the stability analysis is built for HartreeFock, got $(nameof(typeof(method)))")))
    return nothing
end

# Only `HartreeFock` has a stability analysis; `_check_stability_request` throws the same error first.
_run_with_stability(ref, mol, bs, method::AbstractMethod, args...) =
    throw(ArgumentError(@msg("scf: the stability analysis is built for HartreeFock, got $(nameof(typeof(method)))")))

# A run with `stability = :check` or `:follow`: each run's result is analyzed with that run's builder
# and logged; under `:follow` an unstable result is rerun from its orbitals rotated along the lowest
# mode, at most `max_follow` times.
function _run_with_stability(
        ref::AbstractReference, mol::Molecule, bs::BasisSet{T}, method::HartreeFock, guess::StartGuess, stability::Symbol,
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

# One run from `guess` and its stability analysis on the run's own builder, which is closed before it
# returns. Returns the result, the guess of the next run (the result's own orbitals when no follow
# is due), whether a follow is due and the lowest eigenvalue.
function _run_checked(
        ref::AbstractReference, mol::Molecule, bs::BasisSet{T}, method::AbstractMethod, guess::StartGuess, stability::Symbol,
        max_products::Int, options::SCFOptions{T}, logger::Logger, cancel::Threads.Atomic{Bool}, S, H, boys::F, boys_eri::G,
    ) where {T, F, G}
    st = SCFState(ref, mol, bs, method; options, guess, S, H, logger, boys, boys_eri)
    try
        r = resume_scf(st; logger, cancel)
        unpark!(st.builder)
        res, next, unstable, λ = _analyze(r, st, stability, max_products, logger)
        return res, _start_guess(next, ref, T), unstable, λ
    finally
        close(st)
    end
end

# The analysis of a run's result, each report logged: RHF → RHF and RHF → UHF for a restricted run,
# UHF → UHF for an unrestricted one, at `tol = √eps(T)`.
function _analyze(r::SCFResult{RestrictedReference, 1, T}, st::SCFState, stability::Symbol, max_products::Int, logger::Logger) where {T}
    tol = sqrt(eps(T))
    ws = StabilityWorkspace(r, st.builder; kind = :rhf_singlet)
    rep = _davidson(ws, 1, tol, max_products)
    _log_stability(logger, rep)
    trep = _davidson(StabilityWorkspace(r, st.builder; kind = :rhf_triplet), 1, tol, max_products)
    _log_stability(logger, trep)
    stability === :follow && !rep.stable && return r, _rotated_guess(ws, rep, r, st.H), true, rep.eigenvalues[1]
    if stability === :follow && !trep.stable
        throw(
            SCFNotConverged(
                @msg("stability: the restricted solution has an RHF → UHF (triplet) instability, eigenvalue $(Float64(trep.eigenvalues[1])); a restricted run cannot follow it: use run_scf_follow, which follows it as UHF, or rerun with UnrestrictedReference() and stability = :follow")
            )
        )
    end
    return r, DensityGuess(r.density, r.mo_coefficients, r.occupations), false, _lowest(rep)
end
_analyze(::SCFResult{RestrictedOpenReference}, st, stability::Symbol, max_products::Int, logger::Logger) = _rohf_error()
function _analyze(r::SCFResult{UnrestrictedReference, 2, T}, st::SCFState, stability::Symbol, max_products::Int, logger::Logger) where {T}
    ws = StabilityWorkspace(r, st.builder; kind = :uhf)
    rep = _davidson(ws, 1, sqrt(eps(T)), max_products)
    _log_stability(logger, rep)
    stability === :follow && !rep.stable && return r, _rotated_guess(ws, rep, r, st.H), true, rep.eigenvalues[1]
    return r, DensityGuess(r.density, r.mo_coefficients, r.occupations), false, _lowest(rep)
end

_lowest(rep::StabilityReport{T}) where {T} = isempty(rep.eigenvalues) ? zero(T) : rep.eigenvalues[1]

# The guess of the rerun: the orbitals rotated along the lowest mode, `C ← C exp(−λX)` with `X` the
# generator of the mode, and their densities; `λ` is the angle `jπ/32`, `j = 1, …, 16`, of the lowest
# energy. Throws `SCFNotConverged` when no angle lowers the energy.
function _rotated_guess(ws::StabilityWorkspace{T, N}, rep::StabilityReport{T}, r::SCFResult{R, N, T}, H::Matrix{T}) where {T, N, R}
    X = _generators(r, view(rep.vectors, :, 1))
    best = _rotated_energy(ws, r, X, zero(T), H)[1]
    λbest = zero(T)
    for j in 1:16
        λ = T(j * π / 32)
        E = _rotated_energy(ws, r, X, λ, H)[1]
        if E < best
            best, λbest = E, λ
        end
    end
    λbest > 0 || throw(
        SCFNotConverged(@msg("stability: no rotation along the unstable mode (eigenvalue $(Float64(rep.eigenvalues[1]))) lowers the energy"))
    )
    _, C, P = _rotated_energy(ws, r, X, λbest, H)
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
function _rotated_energy(ws::StabilityWorkspace{T, N}, r::SCFResult{R, N, T}, X::NTuple{N, Matrix{T}}, λ::T, H::Matrix{T}) where {T, N, R}
    C = ntuple(σ -> r.mo_coefficients[σ] * exp(-λ * X[σ]), Val(N))
    P = ntuple(σ -> C[σ] * (r.occupations[σ] .* transpose(C[σ])), Val(N))
    F = ntuple(_ -> similar(H), Val(N))
    c = fock!(F, ws.builder, P, C, r.occupations)
    return _core_energy(P, H) + c.coulomb + c.exchange, C, P
end

"""
    run_scf_follow(mol, bs::BasisSet{T}, method::HartreeFock; options = SCFOptions{T}(),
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
        mol::Molecule, bs::BasisSet{T}, method::HartreeFock; options::SCFOptions{T} = SCFOptions{T}(),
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
    next = try
        ws = StabilityWorkspace(u, b; kind = :uhf)
        rep = _davidson(ws, 1, sqrt(eps(T)), stability_max_products)
        _log_stability(logger, rep)
        rep.stable && return u
        log_print(
            logger, Normal,
            @msg("scf: the restricted solution is unstable toward UHF (eigenvalue $(Float64(rep.eigenvalues[1]))): switching to UHF")
        )
        _rotated_guess(ws, rep, u, H)
    finally
        close(b)
    end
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
