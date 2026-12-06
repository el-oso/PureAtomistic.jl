# The decorators of a method: a wrapper around an [`AbstractMethod`](@ref) whose builder wraps the
# builder of the method and adds a term to the Fock matrices and the energy.

"""
    WithField(method::AbstractMethod, field::SVector{3})

`method` in a uniform electric field `field` (atomic units, Cartesian components). Its builder adds
`Σ_k f_k D_k` to every Fock matrix, with `D_k` the dipole matrices about the origin
([`dipole`](@ref QuantumEngine.Integrals.dipole)`(bs)`), and reports the energy
`field = Σ_k f_k tr(P D_k)` over the densities of the reference. Only the electrons feel the field:
there is no nuclear term. The field applies to both spins of an unrestricted reference. Throws an
`ArgumentError` for a field with an entry that is not finite.
"""
struct WithField{M <: AbstractMethod, F <: Real} <: AbstractMethod
    method::M
    field::SVector{3, F}
    function WithField{M, F}(method, field) where {M, F}
        all(isfinite, field) || throw(ArgumentError(@msg("scf: WithField needs a finite field, got ($(field[1]), $(field[2]), $(field[3]))")))
        return new{M, F}(method, field)
    end
end
WithField(method::AbstractMethod, field::SVector{3, F}) where {F <: Real} = WithField{typeof(method), F}(method, field)

"""
    FieldBuilder{T,B} <: AbstractFockBuilder{T}

The builder of a [`WithField`](@ref) method: the builder `inner` of the wrapped method, the dipole
matrices `D = (D_x, D_y, D_z)` (`Matrix{T}`, origin 0) and the field `f` in `T`.
[`fock_builder`](@ref) makes one and `close` closes `inner`.
"""
struct FieldBuilder{T <: AbstractFloat, B <: AbstractFockBuilder{T}} <: AbstractFockBuilder{T}
    inner::B
    D::NTuple{3, Matrix{T}}
    f::SVector{3, T}
    FieldBuilder{T, B}(inner, D, f) where {T, B} = new{T, B}(inner, D, f)
end

"""
    fock_builder(m::WithField, ref, bs::BasisSet{T}, mol, S, H; kw...) -> FieldBuilder{T}

The dipole matrices of `bs` and the builder of `m.method` (`fock_builder(m.method, ref, bs, mol, S, H; kw...)`),
wrapped. The dipole matrices are computed first, so no pool of the inner builder is open when they
throw.
"""
function fock_builder(
        m::WithField, ref::AbstractReference, bs::BasisSet{T}, mol::Molecule, S::AbstractMatrix, H::AbstractMatrix; kw...
    ) where {T <: AbstractFloat}
    D = dipole(bs)
    return _field_builder(m, D, fock_builder(m.method, ref, bs, mol, S, H; kw...))
end

_field_builder(m::WithField, D::NTuple{3, Matrix{T}}, inner::B) where {T, B} =
    FieldBuilder{T, B}(inner, D, SVector{3, T}(m.field))

_check_builder(m::WithField, bs::BasisSet, nworkers::Int, memory_limit_bytes::Int, max_occupied::Int) =
    _check_builder(m.method, bs, nworkers, memory_limit_bytes, max_occupied)

function _state_builder(
        m::WithField, ref, bs::BasisSet, mol::Molecule, S, H, o::SCFOptions, boys::F, boys_eri::G, logger::Logger,
    ) where {F, G}
    D = dipole(bs)
    return _field_builder(m, D, _state_builder(m.method, ref, bs, mol, S, H, o, boys, boys_eri, logger))
end

# The axes of `A` as text, in a message.
function _axes_text(A::AbstractMatrix)
    r, c = axes(A)
    return @msg("$(Int(first(r))):$(Int(last(r))) × $(Int(first(c))):$(Int(last(c)))")
end

# The builder's converted densities, which the field term is traced against.
_densities(b::Union{HFBuilder, RIBuilder}) = b.P
_densities(b::FieldBuilder) = _densities(b.inner)

Base.close(b::FieldBuilder) = close(b.inner)

exact_exchange(b::FieldBuilder) = exact_exchange(b.inner)

on_iteration!(b::FieldBuilder, F, S, iter::Int) = on_iteration!(b.inner, F, S, iter)

"""
    fock!(F, b::FieldBuilder{T}, P, C, occ) -> EnergyComponents{T}

`fock!` of the inner builder, then `F_σ += Σ_k f_k D_k` for every channel, and the `field` term: the inner builder's plus `Σ_σ Σ_k f_k tr(P_σ, D_k)` (the lower-triangle trace of [`fock!`](@ref), on the densities as the
inner builder converted them to `T`). The other terms are the inner builder's. Throws the errors of
the inner `fock!`, and an `ArgumentError` when an `F` shares memory with a dipole matrix; a `DimensionMismatch` when an `F` does not have the axes of the dipole matrices; nothing is
written to `F` when it throws. Allocates nothing.
"""
function fock!(
        F::NTuple{N, AbstractMatrix}, b::FieldBuilder{T}, P::NTuple{N, AbstractMatrix}, C::NTuple{N, AbstractMatrix},
        occ::NTuple{N, AbstractVector},
    ) where {N, T}
    for σ in 1:N, k in 1:3
        Base.mightalias(F[σ], b.D[k]) &&
            throw(ArgumentError("scf: fock! needs F that shares no memory with the builder or with the other F"))
    end
    for σ in 1:N, k in 1:3
        axes(F[σ]) == axes(b.D[k]) || throw(
            DimensionMismatch(@msg("scf: fock! needs F of axes $(_axes_text(b.D[k])), got $(_axes_text(F[σ]))")),
        )
    end
    c = fock!(F, b.inner, P, C, occ)
    field = c.field
    Pin = _densities(b)
    for σ in 1:N, k in 1:3
        fk, Dk, Fσ = b.f[k], b.D[k], F[σ]
        field += fk * _tr_lower(Pin[σ], Dk)
        for (x, i) in zip(Dk, eachindex(Fσ))
            Fσ[i] += fk * x
        end
    end
    return EnergyComponents{T}(
        c.one_electron, c.coulomb, c.exchange, c.xc, c.hubbard, c.vdw, c.solvation, field, c.entropy, c.nuclear,
    )
end
