# A GGA functional evaluated by a Libxc shared library (through Libxc's public C functions, as
# `PureXC/bench/xclib.jl` calls them), usable as the functional of QuantumEngine's `XCSpec`. It
# computes the Libxc-backed reference values of `oracle_overrides.toml`; the speed gate never times it.
#
# The energy per volume is `ρ · zk` summed over the Libxc components (`ids`); the evaluation fills
# the caller's output arrays in place with `capacity` points at most, from one scratch buffer that
# the instance owns, so one instance serves one worker (`nworkers = 1`).

import PureXC

module XCLibRef
    include(joinpath(@__DIR__, "..", "..", "PureXC", "bench", "xclib.jl"))

    # The initialized functionals `ids` of `lib` for one and two spin channels, and the sum of their
    # `xc_hyb_exx_coef`; an `ArgumentError` with `xclib_init`'s reason when the library lacks one, or
    # for a functional that is not a GGA.
    function build_parts(lib::XCLib, ids)
        function init(id, nspin)
            p = xclib_init(lib, id, nspin)
            p isa String && throw(ArgumentError("libxc: " * p))
            return p
        end
        unpolarized = XCFunctional[init(id, 1) for id in ids]
        polarized = XCFunctional[init(id, 2) for id in ids]
        for p in unpolarized
            p.family === :gga || throw(ArgumentError("libxc: $(p.id) is not a GGA"))
        end
        exx = sum(p -> ccall(dlsym(lib.handle, :xc_hyb_exx_coef), Cdouble, (Ptr{Cvoid},), p.ptr), unpolarized)
        return unpolarized, polarized, exx
    end
end

module LibxcReference

    using StrictMode: @strict_policy
    using PureXC: PureXC, AbstractGGA
    using ..XCLibRef: XCLib, XCFunctional, build_parts, xclib_evaluate!

    export LibxcGGA

    """
        LibxcGGA(lib::XCLib, ids::Symbol...; capacity = 256)

    The sum of the Libxc functionals `ids` (names such as `:gga_x_pbe`) from the library `lib`, restricted
    (`ρ` a vector) and polarized (`ρ` a `2 × n` matrix) inputs at most `capacity` points wide. Its
    exact-exchange fraction is the sum of `xc_hyb_exx_coef` over the hybrid components.
    """
    struct LibxcGGA <: AbstractGGA{Float64}
        unpolarized::Vector{XCFunctional}
        polarized::Vector{XCFunctional}
        exx::Float64
        zk::Vector{Float64}
        vrho::Vector{Float64}
        vsigma::Vector{Float64}
    end

    function LibxcGGA(lib::XCLib, ids::Symbol...; capacity::Int = 256)
        isempty(ids) && throw(ArgumentError("libxc: LibxcGGA needs at least one functional"))
        unpolarized, polarized, exx = build_parts(lib, ids)
        return LibxcGGA(unpolarized, polarized, exx, zeros(capacity), zeros(2 * capacity), zeros(3 * capacity))
    end

    PureXC.exx_fraction(f::LibxcGGA) = f.exx

    function PureXC.xc_outputs(::LibxcGGA, ::Val{1}, ρ::AbstractVector, σ::AbstractVector)
        n = length(ρ)
        return (; e = zeros(1, n), vrho = zeros(1, n), vsigma = zeros(1, n))
    end

    function PureXC.xc_outputs(::LibxcGGA, ::Val{1}, ρ::AbstractMatrix, σ::AbstractMatrix)
        n = size(ρ, 2)
        return (; e = zeros(1, n), vrho = zeros(2, n), vsigma = zeros(3, n))
    end

    # The density summed over spin at point `i`.
    _total(ρ::AbstractVector, i::Int) = ρ[i]
    _total(ρ::AbstractMatrix, i::Int) = ρ[1, i] + ρ[2, i]

    # `out.e` from zk to energy per volume.
    function _scale!(e::AbstractMatrix, ρ)
        for i in axes(e, 2)
            e[1, i] *= _total(ρ, i)
        end
        return nothing
    end

    # `a += s` over the flat buffer `s` laid out as the columns of `a` (Libxc's interleaved spin order).
    function _add!(a::AbstractMatrix, s::AbstractVector)
        m = size(a, 1)
        for i in axes(a, 2), r in 1:m
            a[r, i] += s[(i - 1) * m + r]
        end
        return nothing
    end

    function _evaluate!(out, parts::Vector{XCFunctional}, f::LibxcGGA, ρ, σ)
        Base.require_one_based_indexing(out.e, out.vrho, out.vsigma, ρ, σ)
        n = size(ρ, ndims(ρ))
        n <= length(f.zk) || throw(ArgumentError("libxc: $n points exceed the capacity $(length(f.zk))"))
        xclib_evaluate!(parts[1], 1, ρ, σ, (; zk = out.e, vrho = out.vrho, vsigma = out.vsigma))
        for k in 2:length(parts)
            zk = view(f.zk, 1:n)
            vrho = view(f.vrho, 1:(size(out.vrho, 1) * n))
            vsigma = view(f.vsigma, 1:(size(out.vsigma, 1) * n))
            xclib_evaluate!(parts[k], 1, ρ, σ, (; zk, vrho, vsigma))
            for i in 1:n
                out.e[1, i] += zk[i]
            end
            _add!(out.vrho, vrho)
            _add!(out.vsigma, vsigma)
        end
        _scale!(out.e, ρ)
        return out
    end

    function PureXC.xc_evaluate!(out::NamedTuple{(:e, :vrho, :vsigma)}, f::LibxcGGA, ::Val{1}, ρ::AbstractVector, σ::AbstractVector)
        return _evaluate!(out, f.unpolarized, f, ρ, σ)
    end

    function PureXC.xc_evaluate!(out::NamedTuple{(:e, :vrho, :vsigma)}, f::LibxcGGA, ::Val{1}, ρ::AbstractMatrix, σ::AbstractMatrix)
        return _evaluate!(out, f.polarized, f, ρ, σ)
    end

    @strict_policy (:typestable, :noboxing)
    @strict_policy :noalloc only = r"!$"

end

"""
    libxc_reference_signatures() -> (checked, outputs)

The concrete signatures of `LibxcReference` as QuantumEngine's XC workspaces call them, for
`StrictModeTest.test_signatures`: `checked` (the `!` methods: typestable, no boxing, no allocation) and
`outputs` (typestable, no boxing).
"""
function libxc_reference_signatures()
    cols(A) = typeof(view(A, :, 1:1))
    S = cols(zeros(1, 2))
    out = NamedTuple{(:e, :vrho, :vsigma), Tuple{S, S, S}}
    ρ1, ρ2 = typeof(view(zeros(2), 1:1)), cols(zeros(2, 2))
    L = LibxcReference.LibxcGGA
    ev = LibxcReference._evaluate!
    checked = Any[
        (PureXC.xc_evaluate!, (out, L, Val{1}, ρ1, ρ1)), (PureXC.xc_evaluate!, (out, L, Val{1}, ρ2, ρ2)),
        (ev, (out, Vector{LibxcReference.XCFunctional}, L, ρ1, ρ1)), (ev, (out, Vector{LibxcReference.XCFunctional}, L, ρ2, ρ2)),
        (LibxcReference._scale!, (S, ρ1)), (LibxcReference._scale!, (S, ρ2)),
        (LibxcReference._add!, (S, typeof(view(zeros(2), 1:1)))),
    ]
    outputs = Any[
        (PureXC.xc_outputs, (L, Val{1}, Vector{Float64}, Vector{Float64})),
        (PureXC.xc_outputs, (L, Val{1}, Matrix{Float64}, Matrix{Float64})),
    ]
    return checked, outputs
end
