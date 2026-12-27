# One functional per family (an LDA, a GGA and a meta-GGA) and one sum (pbe), in Float64 (suffix 64) and Float32 (suffix 32): `energy_density`,
# `xc_derivatives` at order 2 and `xc_evaluate!` at order 2 into the outputs of `xc_outputs`, restricted (R) and polarized (P).
@testitem "TrimCheck: energy_density, xc_derivatives and xc_evaluate!" tags = [:checks] begin
    using TrimCheck
    @validate(
        init = begin
            using PureXC
            for T in (Float64, Float32), (name, build) in (
                        (:LX, lda_x), (:BC, pbe_c), (:PB, pbe), (:TC, tpss_c),
                    )
                s = T === Float64 ? "64" : "32"
                f = build(T)
                ρ, σ = ones(T, 2), ones(T, 2)
                ρp, σp = ones(T, 2, 2), ones(T, 3, 2)
                gga = PureXC.family(f) === :gga
                mgga = PureXC.family(f) === :mgga
                outr = mgga ? xc_outputs(f, Val(2), ρ, σ, ρ) : gga ? xc_outputs(f, Val(2), ρ, σ) : xc_outputs(f, Val(2), ρ)
                outp = mgga ? xc_outputs(f, Val(2), ρp, σp, ρp) : gga ? xc_outputs(f, Val(2), ρp, σp) : xc_outputs(f, Val(2), ρp)
                @eval const $(Symbol(name, s)) = $(typeof(f))
                @eval const $(Symbol(name, "OR", s)) = $(typeof(outr))
                @eval const $(Symbol(name, "OP", s)) = $(typeof(outp))
            end
            const V64, M64 = Vector{Float64}, Matrix{Float64}
            const V32, M32 = Vector{Float32}, Matrix{Float32}
        end,
        energy_density(LX64, Float64), energy_density(LX64, NTuple{2, Float64}),
        energy_density(BC64, Float64, Float64), energy_density(BC64, NTuple{2, Float64}, NTuple{3, Float64}),
        energy_density(PB64, Float64, Float64), energy_density(PB64, NTuple{2, Float64}, NTuple{3, Float64}),
        energy_density(TC64, Float64, Float64, Float64), energy_density(TC64, NTuple{2, Float64}, NTuple{3, Float64}, NTuple{2, Float64}),
        energy_density(LX32, Float32), energy_density(LX32, NTuple{2, Float32}),
        energy_density(BC32, Float32, Float32), energy_density(BC32, NTuple{2, Float32}, NTuple{3, Float32}),
        energy_density(PB32, Float32, Float32), energy_density(PB32, NTuple{2, Float32}, NTuple{3, Float32}),
        energy_density(TC32, Float32, Float32, Float32), energy_density(TC32, NTuple{2, Float32}, NTuple{3, Float32}, NTuple{2, Float32}),
        xc_derivatives(LX64, Val{2}, Float64), xc_derivatives(LX64, Val{2}, NTuple{2, Float64}),
        xc_derivatives(BC64, Val{2}, Float64, Float64), xc_derivatives(BC64, Val{2}, NTuple{2, Float64}, NTuple{3, Float64}),
        xc_derivatives(PB64, Val{2}, Float64, Float64), xc_derivatives(PB64, Val{2}, NTuple{2, Float64}, NTuple{3, Float64}),
        xc_derivatives(TC64, Val{2}, Float64, Float64, Float64), xc_derivatives(TC64, Val{2}, NTuple{2, Float64}, NTuple{3, Float64}, NTuple{2, Float64}),
        xc_derivatives(LX32, Val{2}, Float32), xc_derivatives(LX32, Val{2}, NTuple{2, Float32}),
        xc_derivatives(BC32, Val{2}, Float32, Float32), xc_derivatives(BC32, Val{2}, NTuple{2, Float32}, NTuple{3, Float32}),
        xc_derivatives(PB32, Val{2}, Float32, Float32), xc_derivatives(PB32, Val{2}, NTuple{2, Float32}, NTuple{3, Float32}),
        xc_derivatives(TC32, Val{2}, Float32, Float32, Float32), xc_derivatives(TC32, Val{2}, NTuple{2, Float32}, NTuple{3, Float32}, NTuple{2, Float32}),
        xc_evaluate!(LXOR64, LX64, Val{2}, V64), xc_evaluate!(LXOP64, LX64, Val{2}, M64),
        xc_evaluate!(BCOR64, BC64, Val{2}, V64, V64), xc_evaluate!(BCOP64, BC64, Val{2}, M64, M64),
        xc_evaluate!(PBOR64, PB64, Val{2}, V64, V64), xc_evaluate!(PBOP64, PB64, Val{2}, M64, M64),
        xc_evaluate!(TCOR64, TC64, Val{2}, V64, V64, V64), xc_evaluate!(TCOP64, TC64, Val{2}, M64, M64, M64),
        xc_evaluate!(LXOR32, LX32, Val{2}, V32), xc_evaluate!(LXOP32, LX32, Val{2}, M32),
        xc_evaluate!(BCOR32, BC32, Val{2}, V32, V32), xc_evaluate!(BCOP32, BC32, Val{2}, M32, M32),
        xc_evaluate!(PBOR32, PB32, Val{2}, V32, V32), xc_evaluate!(PBOP32, PB32, Val{2}, M32, M32),
        xc_evaluate!(TCOR32, TC32, Val{2}, V32, V32, V32), xc_evaluate!(TCOP32, TC32, Val{2}, M32, M32, M32),
    )
end

# The grid-layer calls of a VV10 term in Float64 and Float32: workspace, prepare, accumulate and
# evaluate at orders 0 and 1, restricted and polarized.
@testitem "TrimCheck: nlc_workspace, nlc_prepare!, nlc_accumulate! and nlc_evaluate!" tags = [:checks] begin
    using TrimCheck
    @validate(
        init = begin
            using PureXC
            for T in (Float64, Float32)
                s = T === Float64 ? "64" : "32"
                term = vv10(T)
                @eval const $(Symbol("TM", s)) = $(typeof(term))
                @eval const $(Symbol("WS", s)) = $(typeof(nlc_workspace(term, 4)))
                @eval const $(Symbol("V", s)) = Vector{$T}
                @eval const $(Symbol("M", s)) = Matrix{$T}
                @eval const $(Symbol("O0R", s)) = NamedTuple{(:e,), Tuple{Vector{$T}}}
                @eval const $(Symbol("O1R", s)) = NamedTuple{(:e, :vrho, :vsigma), Tuple{Vector{$T}, Vector{$T}, Vector{$T}}}
                @eval const $(Symbol("O1P", s)) = NamedTuple{(:e, :vrho, :vsigma), Tuple{Vector{$T}, Matrix{$T}, Matrix{$T}}}
            end
        end,
        nlc_workspace(TM64, Int), nlc_workspace(TM32, Int),
        nlc_prepare!(WS64, TM64, Val{0}, M64, V64, V64, V64), nlc_prepare!(WS64, TM64, Val{1}, M64, V64, V64, V64),
        nlc_prepare!(WS64, TM64, Val{0}, M64, V64, M64, M64), nlc_prepare!(WS64, TM64, Val{1}, M64, V64, M64, M64),
        nlc_accumulate!(O0R64, WS64, TM64, Val{0}, UnitRange{Int}), nlc_accumulate!(O1R64, WS64, TM64, Val{1}, UnitRange{Int}),
        nlc_evaluate!(O0R64, WS64, TM64, Val{0}, M64, V64, V64, V64), nlc_evaluate!(O1R64, WS64, TM64, Val{1}, M64, V64, V64, V64),
        nlc_evaluate!(O0R64, WS64, TM64, Val{0}, M64, V64, M64, M64), nlc_evaluate!(O1P64, WS64, TM64, Val{1}, M64, V64, M64, M64),
        nlc_prepare!(WS32, TM32, Val{0}, M32, V32, V32, V32), nlc_prepare!(WS32, TM32, Val{1}, M32, V32, V32, V32),
        nlc_prepare!(WS32, TM32, Val{0}, M32, V32, M32, M32), nlc_prepare!(WS32, TM32, Val{1}, M32, V32, M32, M32),
        nlc_accumulate!(O0R32, WS32, TM32, Val{0}, UnitRange{Int}), nlc_accumulate!(O1R32, WS32, TM32, Val{1}, UnitRange{Int}),
        nlc_evaluate!(O0R32, WS32, TM32, Val{0}, M32, V32, V32, V32), nlc_evaluate!(O1R32, WS32, TM32, Val{1}, M32, V32, V32, V32),
        nlc_evaluate!(O0R32, WS32, TM32, Val{0}, M32, V32, M32, M32), nlc_evaluate!(O1P32, WS32, TM32, Val{1}, M32, V32, M32, M32),
    )
end

# The grid-layer calls of a vdW-DF1 term in Float64 and Float32: workspace, prepare, accumulate and
# evaluate at orders 0 and 1, restricted and polarized.
@testitem "TrimCheck: vdW-DF1 nlc_workspace, nlc_prepare!, nlc_accumulate! and nlc_evaluate!" tags = [:checks] begin
    using TrimCheck
    @validate(
        init = begin
            using PureXC
            for T in (Float64, Float32)
                s = T === Float64 ? "64" : "32"
                term = vdw_df1(T)
                @eval const $(Symbol("TM", s)) = $(typeof(term))
                @eval const $(Symbol("WS", s)) = $(typeof(nlc_workspace(term, 4)))
                @eval const $(Symbol("V", s)) = Vector{$T}
                @eval const $(Symbol("M", s)) = Matrix{$T}
                @eval const $(Symbol("O0R", s)) = NamedTuple{(:e,), Tuple{Vector{$T}}}
                @eval const $(Symbol("O1R", s)) = NamedTuple{(:e, :vrho, :vsigma), Tuple{Vector{$T}, Vector{$T}, Vector{$T}}}
                @eval const $(Symbol("O1P", s)) = NamedTuple{(:e, :vrho, :vsigma), Tuple{Vector{$T}, Matrix{$T}, Matrix{$T}}}
            end
        end,
        nlc_workspace(TM64, Int), nlc_workspace(TM32, Int),
        nlc_prepare!(WS64, TM64, Val{0}, M64, V64, V64, V64), nlc_prepare!(WS64, TM64, Val{1}, M64, V64, V64, V64),
        nlc_prepare!(WS64, TM64, Val{0}, M64, V64, M64, M64), nlc_prepare!(WS64, TM64, Val{1}, M64, V64, M64, M64),
        nlc_accumulate!(O0R64, WS64, TM64, Val{0}, UnitRange{Int}), nlc_accumulate!(O1R64, WS64, TM64, Val{1}, UnitRange{Int}),
        nlc_evaluate!(O0R64, WS64, TM64, Val{0}, M64, V64, V64, V64), nlc_evaluate!(O1R64, WS64, TM64, Val{1}, M64, V64, V64, V64),
        nlc_evaluate!(O0R64, WS64, TM64, Val{0}, M64, V64, M64, M64), nlc_evaluate!(O1P64, WS64, TM64, Val{1}, M64, V64, M64, M64),
        nlc_prepare!(WS32, TM32, Val{0}, M32, V32, V32, V32), nlc_prepare!(WS32, TM32, Val{1}, M32, V32, V32, V32),
        nlc_prepare!(WS32, TM32, Val{0}, M32, V32, M32, M32), nlc_prepare!(WS32, TM32, Val{1}, M32, V32, M32, M32),
        nlc_accumulate!(O0R32, WS32, TM32, Val{0}, UnitRange{Int}), nlc_accumulate!(O1R32, WS32, TM32, Val{1}, UnitRange{Int}),
        nlc_evaluate!(O0R32, WS32, TM32, Val{0}, M32, V32, V32, V32), nlc_evaluate!(O1R32, WS32, TM32, Val{1}, M32, V32, V32, V32),
        nlc_evaluate!(O0R32, WS32, TM32, Val{0}, M32, V32, M32, M32), nlc_evaluate!(O1P32, WS32, TM32, Val{1}, M32, V32, M32, M32),
    )
end
