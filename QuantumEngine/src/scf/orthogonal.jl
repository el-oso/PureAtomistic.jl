"""
    lowdin_orthogonalizer!(X, Shalf, S, ws::EigenWorkspace{T}; tol::Real = 1.0e-10, lenient::Bool = false) -> X

The symmetric (Löwdin) orthogonalizer `X = S^{-1/2}` into `X` and `S^{1/2}` into `Shalf`, from the
eigenpairs of the overlap matrix `S` (only its lower triangle is read). With `λ_max` the largest
eigenvalue of `S`, the threshold is `t = overlap_tol(T, n, λ_max; tol)`. An eigenvalue below `−t`
throws a `NumericalError` (`S` is not positive definite); eigenvalues in `[−t, t)` throw a
`NumericalError` naming their count and the smallest eigenvalue (the basis is nearly linearly
dependent), unless `lenient`, which raises each of them to `t` and stores their count in
`ws.nfloored` (0 when there are none). Both outputs are built as `W Wᵀ`, `W` the eigenvectors with
column j scaled by `λ_j^{∓1/4}`, so each is exactly symmetric. Every array is indexed through its
axes; `ws.A`, `ws.B`, `ws.V` and `ws.λ` are overwritten, so `X` must not share memory with them or
with `Shalf`. Allocates nothing.

Throws a `DimensionMismatch` when `X`, `Shalf` or `S` is not `ws.n × ws.n`, an `ArgumentError` when
`Base.mightalias` finds `X` sharing memory with `Shalf`, `ws.A`, `ws.B` or `ws.V`, and the
`NumericalError` of [`symmetric_eigen!`](@ref) when `S` has a non-finite entry in its lower triangle.
"""
function lowdin_orthogonalizer!(
        X::AbstractMatrix{T}, Shalf::AbstractMatrix{T}, S::AbstractMatrix{T}, ws::EigenWorkspace{T};
        tol::Real = 1.0e-10, lenient::Bool = false,
    ) where {T}
    n = ws.n
    _check_square(X, n, "lowdin_orthogonalizer!", "X")
    _check_square(Shalf, n, "lowdin_orthogonalizer!", "Shalf")
    _check_square(S, n, "lowdin_orthogonalizer!", "S")
    (Base.mightalias(X, Shalf) || Base.mightalias(X, ws.A) || Base.mightalias(X, ws.B) || Base.mightalias(X, ws.V)) &&
        throw(ArgumentError("scf: lowdin_orthogonalizer! needs an X that shares memory with neither Shalf nor ws.A, ws.B, ws.V"))
    ws.nfloored = 0
    iszero(n) && return X
    λ, U, W = ws.λ, ws.V, ws.B
    symmetric_eigen!(λ, U, S, ws)
    λmin = λ[1]
    t = overlap_tol(T, n, λ[n]; tol)
    λmin < -t && throw(NumericalError(@msg("overlap matrix is not positive definite (λ_min = $(string(_value(λmin))))")))
    k = count(<(t), λ)
    if k > 0
        lenient || throw(
            NumericalError(
                @msg("overlap matrix has $(k) eigenvalues below $(string(_value(t))) (λ_min = $(string(_value(λmin)))); the basis is nearly linearly dependent")
            )
        )
        ws.nfloored = k
    end
    _scaled_columns!(W, U, λ, t, -1)
    mul!(ws.A, W, transpose(W))
    _copy_out!(X, ws.A)
    _scaled_columns!(W, U, λ, t, 1)
    mul!(ws.A, W, transpose(W))
    _copy_out!(Shalf, ws.A)
    return X
end

# Column j of `W` = column j of `U` times `max(λ_j, t)^(p/4)`, p = ±1.
function _scaled_columns!(W::Matrix{T}, U::Matrix{T}, λ::Vector{T}, t::T, p::Int) where {T}
    for j in axes(W, 2)
        r = sqrt(sqrt(max(λ[j], t)))
        f = p > 0 ? r : inv(r)
        w, u = view(W, :, j), view(U, :, j)
        for i in eachindex(w)
            w[i] = u[i] * f
        end
    end
    return nothing
end

"""
    roothaan!(C, ε, F, X, ws::EigenWorkspace{T}) -> C

The Roothaan equations `F C = S C diag(ε)` solved with the orthogonalizer `X` (`Xᵀ S X = I`): the
eigenvalues of `F′ = Xᵀ F X`, ascending, into `ε` and `C = X C′`, `C′` the eigenvectors of `F′`, into
`C`. `F` and `X` are copied through their axes into `ws.B` and `ws.V`, `F′` is formed by two
matrix products in `ws.A` and `ws.B`, and `C` is copied out of `ws.A` through its axes, so the
arithmetic is the same for every array type. Only the lower triangle of `F′` is read. `ws.A`,
`ws.B`, `ws.V` and `ws.λ` are overwritten; `F` may be `ws.B`, and `X` must not share memory with
`ws.B`. Allocates nothing.

Throws a `DimensionMismatch` when `C`, `ε`, `F` or `X` does not have `ws.n` rows and columns, an
`ArgumentError` when `Base.mightalias` finds `X` sharing memory with `ws.B`, and a `NumericalError`
when `F` or `X` has a non-finite entry.
"""
function roothaan!(
        C::AbstractMatrix{T}, ε::AbstractVector{T}, F::AbstractMatrix{T}, X::AbstractMatrix{T},
        ws::EigenWorkspace{T},
    ) where {T}
    n = ws.n
    _check_square(C, n, "roothaan!", "C")
    length(ε) == n || throw(DimensionMismatch(@msg("scf: roothaan! needs ε of length $(n), got $(length(ε))")))
    _check_square(F, n, "roothaan!", "F")
    _check_square(X, n, "roothaan!", "X")
    Base.mightalias(X, ws.B) && throw(ArgumentError("scf: roothaan! needs an X that does not share memory with ws.B"))
    iszero(n) && return C
    A, B, V = ws.A, ws.B, ws.V
    finite = _copy_in!(B, F)
    finite &= _copy_in!(V, X)
    finite || throw(NumericalError(@msg("roothaan! needs a finite F and X")))
    mul!(A, transpose(V), B)
    mul!(B, A, V)
    # `B` is both input and output: the solver copies its lower triangle into `ws.A` before any
    # other work and writes the eigenvectors last.
    symmetric_eigen!(ε, B, B, ws)
    mul!(A, V, B)
    _copy_out!(C, A)
    return C
end

function _check_square(A::AbstractMatrix, n::Int, f::String, name::String)
    size(A) == (n, n) ||
        throw(DimensionMismatch(@msg("scf: $(f) needs $(name) of size ($(n), $(n)), got ($(size(A, 1)), $(size(A, 2)))")))
    return nothing
end

# `A` into the workspace matrix `W` through the axes of `A`; whether every entry is finite.
function _copy_in!(W::Matrix{T}, A::AbstractMatrix{T}) where {T}
    r0, c0 = first(axes(A, 1)) - 1, first(axes(A, 2)) - 1
    finite = true
    for j in axes(W, 2), i in axes(W, 1)
        a = A[r0 + i, c0 + j]
        W[i, j] = a
        finite &= isfinite(a)
    end
    return finite
end

# The workspace matrix `W` into `A` through the axes of `A`.
function _copy_out!(A::AbstractMatrix{T}, W::Matrix{T}) where {T}
    r0, c0 = first(axes(A, 1)) - 1, first(axes(A, 2)) - 1
    for j in axes(W, 2), i in axes(W, 1)
        A[r0 + i, c0 + j] = W[i, j]
    end
    return nothing
end
