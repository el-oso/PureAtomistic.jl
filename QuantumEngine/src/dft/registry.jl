# The functional registry: the method words of the input and the PureXC functionals they stand for.

"""
    XCSpec{F}

The exchange-correlation part of a method: its word `name` (a `Symbol`), the PureXC functional
`functional` with its weights, exact-exchange fraction and PT2 fractions (`nothing` for
Hartree–Fock, which has no exchange-correlation functional), and the `family` of the functional,
`:lda`, `:gga` or `:mgga` (`:none` for Hartree–Fock). The fractions are read from the functional
by [`exx`](@ref) and [`pt2`](@ref) and are not stored a second time.
"""
struct XCSpec{F}
    name::Symbol
    functional::F
    family::Symbol
end

XCSpec(name::Symbol, f::AbstractFunctional) = XCSpec(name, f, family(f))
XCSpec(name::Symbol, ::Nothing) = XCSpec(name, nothing, :none)

"""
    exx(spec::XCSpec)

The fraction of exact exchange of the method, `PureXC.exx_fraction` of its functional; `0` for
Hartree–Fock's `nothing`, whose exact exchange is whole and belongs to the Hartree–Fock builder.
"""
exx(spec::XCSpec) = exx_fraction(spec.functional)
exx(::XCSpec{Nothing}) = 0

"""
    pt2(spec::XCSpec)

The fractions `(c_os, c_ss)` of opposite-spin and same-spin PT2 correlation of the method,
`PureXC.pt2_fractions` of its functional; `(0, 0)` for Hartree–Fock's `nothing`.
"""
pt2(spec::XCSpec) = pt2_fractions(spec.functional)
pt2(::XCSpec{Nothing}) = (0, 0)

"""
    AVAILABLE

The methods with a functional, as a tuple of `Val`s, each with its method of `resolve_functional`.
"""
const AVAILABLE = (
    Val(:lda), Val(:pbe), Val(:blyp), Val(:b3lyp), Val(:pbe0), Val(:rpa), Val(:rhf),
    Val(:b2plyp), Val(:dsd_pbep86), Val(:mpw2plyp), Val(:tpss),
)

# The methods of the oracle that QuantumEngine cannot evaluate yet: what is missing and the step
# that adds it. `pbe_vdw` and `b88_vdw` are vdW-DF (Klimeš et al. 2010): the exchange named,
# PW92 correlation and the nonlocal correlation of Dion et al. (2004).
const UNAVAILABLE = (
    (Val(:scan), ["a registry entry"], "not scheduled in step 05"),
    (Val(:m06l), ["a registry entry"], "not scheduled in step 05"),
    (Val(:m062x), ["a registry entry"], "not scheduled in step 05"),
    (Val(:b97x_d), ["range-separated exact exchange"], "not scheduled in step 05; Track B steps B10–B12"),
    (Val(:wb97m_v), ["range-separated exact exchange", "the VV10 nonlocal term"], "not scheduled in step 05; Track B steps B10–B12"),
    (Val(:pbe_vdw), ["the vdW-DF nonlocal term"], "not scheduled in step 05; Track B step B13"),
    (Val(:b88_vdw), ["the vdW-DF nonlocal term"], "not scheduled in step 05; Track B step B13"),
)

_word(::Val{M}) where {M} = M
const AVAILABLE_WORDS = map(_word, AVAILABLE)

"""
    available_functionals() -> Vector{Symbol}

The method words for which [`resolve_functional`](@ref) returns an [`XCSpec`](@ref).
"""
available_functionals() = collect(AVAILABLE_WORDS)

"""
    resolve_functional(Val(method), T = Float64) -> XCSpec
    resolve_functional(f, method::Symbol, T = Float64)

The [`XCSpec`](@ref) of the method word `method` with a functional in the number type `T`: a
concrete type per method, so the first form, on a `Val`, infers. The second form looks up the
`Symbol` and calls `f(spec)`, which is type-stable when `f` returns one type for every method.

| method | functional |
|---|---|
| `:lda` | `lda_x` + `lda_c_vwn` (Libxc 1 + 7) |
| `:pbe` | `pbe()`: `pbe_x` + `pbe_c` |
| `:blyp` | `b88_x` + `lyp_c` |
| `:b3lyp` | `b3lyp()` (Libxc 402, with VWN-RPA), exact exchange 0.20 |
| `:pbe0`, `:rpa` | 0.75 `pbe_x` + `pbe_c`, exact exchange 0.25 (`:rpa` is the reference of the oracle's RPA method) |
| `:rhf` | none (`nothing`): Hartree–Fock |
| `:b2plyp` | `b2plyp()` |
| `:dsd_pbep86` | `dsd_pbep86()`, parameter set B |
| `:mpw2plyp` | `mpw2plyp()`, with mPW91 exchange |
| `:tpss` | `tpss()`: `tpss_x` + `tpss_c` |

The methods `:scan`, `:m06l`, `:m062x`, `:b97x_d`, `:wb97m_v`, `:pbe_vdw` and `:b88_vdw` throw
`FunctionalUnavailable`, naming what QuantumEngine lacks for them and the step that adds it; any other word throws an
`ArgumentError`.
"""
function resolve_functional end

resolve_functional(::Val{:lda}, ::Type{T} = Float64) where {T} = XCSpec(:lda, XC(((1, lda_x(T)), (1, lda_c_vwn(T)))))
resolve_functional(::Val{:pbe}, ::Type{T} = Float64) where {T} = XCSpec(:pbe, pbe(T))
resolve_functional(::Val{:blyp}, ::Type{T} = Float64) where {T} = XCSpec(:blyp, XC(((1, b88_x(T)), (1, lyp_c(T)))))
resolve_functional(::Val{:b3lyp}, ::Type{T} = Float64) where {T} = XCSpec(:b3lyp, b3lyp(T))
resolve_functional(::Val{:pbe0}, ::Type{T} = Float64) where {T} = XCSpec(:pbe0, _pbe0(T))
resolve_functional(::Val{:rpa}, ::Type{T} = Float64) where {T} = XCSpec(:rpa, _pbe0(T))
resolve_functional(::Val{:rhf}, ::Type{T} = Float64) where {T} = XCSpec(:rhf, nothing)
resolve_functional(::Val{:b2plyp}, ::Type{T} = Float64) where {T} = XCSpec(:b2plyp, b2plyp(T))
resolve_functional(::Val{:dsd_pbep86}, ::Type{T} = Float64) where {T} = XCSpec(:dsd_pbep86, dsd_pbep86(T))
resolve_functional(::Val{:mpw2plyp}, ::Type{T} = Float64) where {T} = XCSpec(:mpw2plyp, mpw2plyp(T))
resolve_functional(::Val{:tpss}, ::Type{T} = Float64) where {T} = XCSpec(:tpss, tpss(T))
resolve_functional(v::Val, ::Type{T} = Float64) where {T} = _unavailable(_word(v), UNAVAILABLE)

_pbe0(::Type{T}) where {T} = XC(((0.75, pbe_x(T)), (1, pbe_c(T))); exx = 0.25)

@noinline _unavailable(m::Symbol, ::Tuple{}) = throw(ArgumentError(@msg("dft: unknown method $(m)")))
@noinline function _unavailable(m::Symbol, entries::Tuple)
    v, missing, steps = first(entries)
    m === _word(v) && throw(FunctionalUnavailable(m, copy(missing), steps))
    return _unavailable(m, Base.tail(entries))
end

resolve_functional(f::F, method::Symbol, ::Type{T} = Float64) where {F, T} = _resolve(f, method, T, AVAILABLE)

_resolve(f::F, m::Symbol, ::Type{T}, ::Tuple{}) where {F, T} = _unavailable(m, UNAVAILABLE)
function _resolve(f::F, m::Symbol, ::Type{T}, words::Tuple) where {F, T}
    v = first(words)
    m === _word(v) && return f(resolve_functional(v, T))
    return _resolve(f, m, T, Base.tail(words))
end
