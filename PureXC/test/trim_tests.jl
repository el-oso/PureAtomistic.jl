# Every shipped functional in Float64 (suffix 64) and Float32 (suffix 32): `energy_density`,
# `xc_derivatives` at order 2 and `xc_evaluate!` at order 2 into the outputs of `xc_outputs`,
# restricted (R) and polarized (P).
@testitem "TrimCheck: energy_density, xc_derivatives and xc_evaluate!" tags = [:checks] begin
    using TrimCheck
    @validate(
        init = begin
            using PureXC
            for T in (Float64, Float32), (name, build) in (
                        (:LX, lda_x), (:PW, lda_c_pw), (:PM, lda_c_pw_mod), (:VW, lda_c_vwn), (:VR, lda_c_vwn_rpa), (:PZ, lda_c_pz), (:BX, pbe_x), (:BC, pbe_c),
                        (:B8, b88_x), (:LY, lyp_c), (:P8, p86_c), (:MW, mpw91_x), (:PB, pbe), (:BL, b3lyp), (:B2, b2plyp),
                    )
                s = T === Float64 ? "64" : "32"
                f = build(T)
                ρ, σ = ones(T, 2), ones(T, 2)
                ρp, σp = ones(T, 2, 2), ones(T, 3, 2)
                gga = PureXC.family(f) === :gga
                outr = gga ? xc_outputs(f, Val(2), ρ, σ) : xc_outputs(f, Val(2), ρ)
                outp = gga ? xc_outputs(f, Val(2), ρp, σp) : xc_outputs(f, Val(2), ρp)
                @eval const $(Symbol(name, s)) = $(typeof(f))
                @eval const $(Symbol(name, "OR", s)) = $(typeof(outr))
                @eval const $(Symbol(name, "OP", s)) = $(typeof(outp))
            end
            const V64, M64 = Vector{Float64}, Matrix{Float64}
            const V32, M32 = Vector{Float32}, Matrix{Float32}
        end,
        energy_density(LX64, Float64), energy_density(LX64, NTuple{2, Float64}),
        energy_density(PW64, Float64), energy_density(PW64, NTuple{2, Float64}),
        energy_density(PM64, Float64), energy_density(PM64, NTuple{2, Float64}),
        energy_density(VW64, Float64), energy_density(VW64, NTuple{2, Float64}),
        energy_density(VR64, Float64), energy_density(VR64, NTuple{2, Float64}),
        energy_density(PZ64, Float64), energy_density(PZ64, NTuple{2, Float64}),
        energy_density(BX64, Float64, Float64), energy_density(BX64, NTuple{2, Float64}, NTuple{3, Float64}),
        energy_density(BC64, Float64, Float64), energy_density(BC64, NTuple{2, Float64}, NTuple{3, Float64}),
        energy_density(B864, Float64, Float64), energy_density(B864, NTuple{2, Float64}, NTuple{3, Float64}),
        energy_density(LY64, Float64, Float64), energy_density(LY64, NTuple{2, Float64}, NTuple{3, Float64}),
        energy_density(P864, Float64, Float64), energy_density(P864, NTuple{2, Float64}, NTuple{3, Float64}),
        energy_density(MW64, Float64, Float64), energy_density(MW64, NTuple{2, Float64}, NTuple{3, Float64}),
        energy_density(PB64, Float64, Float64), energy_density(PB64, NTuple{2, Float64}, NTuple{3, Float64}),
        energy_density(BL64, Float64, Float64), energy_density(BL64, NTuple{2, Float64}, NTuple{3, Float64}),
        energy_density(B264, Float64, Float64), energy_density(B264, NTuple{2, Float64}, NTuple{3, Float64}),
        energy_density(LX32, Float32), energy_density(LX32, NTuple{2, Float32}),
        energy_density(PW32, Float32), energy_density(PW32, NTuple{2, Float32}),
        energy_density(PM32, Float32), energy_density(PM32, NTuple{2, Float32}),
        energy_density(VW32, Float32), energy_density(VW32, NTuple{2, Float32}),
        energy_density(VR32, Float32), energy_density(VR32, NTuple{2, Float32}),
        energy_density(PZ32, Float32), energy_density(PZ32, NTuple{2, Float32}),
        energy_density(BX32, Float32, Float32), energy_density(BX32, NTuple{2, Float32}, NTuple{3, Float32}),
        energy_density(BC32, Float32, Float32), energy_density(BC32, NTuple{2, Float32}, NTuple{3, Float32}),
        energy_density(B832, Float32, Float32), energy_density(B832, NTuple{2, Float32}, NTuple{3, Float32}),
        energy_density(LY32, Float32, Float32), energy_density(LY32, NTuple{2, Float32}, NTuple{3, Float32}),
        energy_density(P832, Float32, Float32), energy_density(P832, NTuple{2, Float32}, NTuple{3, Float32}),
        energy_density(MW32, Float32, Float32), energy_density(MW32, NTuple{2, Float32}, NTuple{3, Float32}),
        energy_density(PB32, Float32, Float32), energy_density(PB32, NTuple{2, Float32}, NTuple{3, Float32}),
        energy_density(BL32, Float32, Float32), energy_density(BL32, NTuple{2, Float32}, NTuple{3, Float32}),
        energy_density(B232, Float32, Float32), energy_density(B232, NTuple{2, Float32}, NTuple{3, Float32}),
        xc_derivatives(LX64, Val{2}, Float64), xc_derivatives(LX64, Val{2}, NTuple{2, Float64}),
        xc_derivatives(PW64, Val{2}, Float64), xc_derivatives(PW64, Val{2}, NTuple{2, Float64}),
        xc_derivatives(PM64, Val{2}, Float64), xc_derivatives(PM64, Val{2}, NTuple{2, Float64}),
        xc_derivatives(VW64, Val{2}, Float64), xc_derivatives(VW64, Val{2}, NTuple{2, Float64}),
        xc_derivatives(VR64, Val{2}, Float64), xc_derivatives(VR64, Val{2}, NTuple{2, Float64}),
        xc_derivatives(PZ64, Val{2}, Float64), xc_derivatives(PZ64, Val{2}, NTuple{2, Float64}),
        xc_derivatives(BX64, Val{2}, Float64, Float64), xc_derivatives(BX64, Val{2}, NTuple{2, Float64}, NTuple{3, Float64}),
        xc_derivatives(BC64, Val{2}, Float64, Float64), xc_derivatives(BC64, Val{2}, NTuple{2, Float64}, NTuple{3, Float64}),
        xc_derivatives(B864, Val{2}, Float64, Float64), xc_derivatives(B864, Val{2}, NTuple{2, Float64}, NTuple{3, Float64}),
        xc_derivatives(LY64, Val{2}, Float64, Float64), xc_derivatives(LY64, Val{2}, NTuple{2, Float64}, NTuple{3, Float64}),
        xc_derivatives(P864, Val{2}, Float64, Float64), xc_derivatives(P864, Val{2}, NTuple{2, Float64}, NTuple{3, Float64}),
        xc_derivatives(MW64, Val{2}, Float64, Float64), xc_derivatives(MW64, Val{2}, NTuple{2, Float64}, NTuple{3, Float64}),
        xc_derivatives(PB64, Val{2}, Float64, Float64), xc_derivatives(PB64, Val{2}, NTuple{2, Float64}, NTuple{3, Float64}),
        xc_derivatives(BL64, Val{2}, Float64, Float64), xc_derivatives(BL64, Val{2}, NTuple{2, Float64}, NTuple{3, Float64}),
        xc_derivatives(B264, Val{2}, Float64, Float64), xc_derivatives(B264, Val{2}, NTuple{2, Float64}, NTuple{3, Float64}),
        xc_derivatives(LX32, Val{2}, Float32), xc_derivatives(LX32, Val{2}, NTuple{2, Float32}),
        xc_derivatives(PW32, Val{2}, Float32), xc_derivatives(PW32, Val{2}, NTuple{2, Float32}),
        xc_derivatives(PM32, Val{2}, Float32), xc_derivatives(PM32, Val{2}, NTuple{2, Float32}),
        xc_derivatives(VW32, Val{2}, Float32), xc_derivatives(VW32, Val{2}, NTuple{2, Float32}),
        xc_derivatives(VR32, Val{2}, Float32), xc_derivatives(VR32, Val{2}, NTuple{2, Float32}),
        xc_derivatives(PZ32, Val{2}, Float32), xc_derivatives(PZ32, Val{2}, NTuple{2, Float32}),
        xc_derivatives(BX32, Val{2}, Float32, Float32), xc_derivatives(BX32, Val{2}, NTuple{2, Float32}, NTuple{3, Float32}),
        xc_derivatives(BC32, Val{2}, Float32, Float32), xc_derivatives(BC32, Val{2}, NTuple{2, Float32}, NTuple{3, Float32}),
        xc_derivatives(B832, Val{2}, Float32, Float32), xc_derivatives(B832, Val{2}, NTuple{2, Float32}, NTuple{3, Float32}),
        xc_derivatives(LY32, Val{2}, Float32, Float32), xc_derivatives(LY32, Val{2}, NTuple{2, Float32}, NTuple{3, Float32}),
        xc_derivatives(P832, Val{2}, Float32, Float32), xc_derivatives(P832, Val{2}, NTuple{2, Float32}, NTuple{3, Float32}),
        xc_derivatives(MW32, Val{2}, Float32, Float32), xc_derivatives(MW32, Val{2}, NTuple{2, Float32}, NTuple{3, Float32}),
        xc_derivatives(PB32, Val{2}, Float32, Float32), xc_derivatives(PB32, Val{2}, NTuple{2, Float32}, NTuple{3, Float32}),
        xc_derivatives(BL32, Val{2}, Float32, Float32), xc_derivatives(BL32, Val{2}, NTuple{2, Float32}, NTuple{3, Float32}),
        xc_derivatives(B232, Val{2}, Float32, Float32), xc_derivatives(B232, Val{2}, NTuple{2, Float32}, NTuple{3, Float32}),
        xc_evaluate!(LXOR64, LX64, Val{2}, V64), xc_evaluate!(LXOP64, LX64, Val{2}, M64),
        xc_evaluate!(PWOR64, PW64, Val{2}, V64), xc_evaluate!(PWOP64, PW64, Val{2}, M64),
        xc_evaluate!(PMOR64, PM64, Val{2}, V64), xc_evaluate!(PMOP64, PM64, Val{2}, M64),
        xc_evaluate!(VWOR64, VW64, Val{2}, V64), xc_evaluate!(VWOP64, VW64, Val{2}, M64),
        xc_evaluate!(VROR64, VR64, Val{2}, V64), xc_evaluate!(VROP64, VR64, Val{2}, M64),
        xc_evaluate!(PZOR64, PZ64, Val{2}, V64), xc_evaluate!(PZOP64, PZ64, Val{2}, M64),
        xc_evaluate!(BXOR64, BX64, Val{2}, V64, V64), xc_evaluate!(BXOP64, BX64, Val{2}, M64, M64),
        xc_evaluate!(BCOR64, BC64, Val{2}, V64, V64), xc_evaluate!(BCOP64, BC64, Val{2}, M64, M64),
        xc_evaluate!(B8OR64, B864, Val{2}, V64, V64), xc_evaluate!(B8OP64, B864, Val{2}, M64, M64),
        xc_evaluate!(LYOR64, LY64, Val{2}, V64, V64), xc_evaluate!(LYOP64, LY64, Val{2}, M64, M64),
        xc_evaluate!(P8OR64, P864, Val{2}, V64, V64), xc_evaluate!(P8OP64, P864, Val{2}, M64, M64),
        xc_evaluate!(MWOR64, MW64, Val{2}, V64, V64), xc_evaluate!(MWOP64, MW64, Val{2}, M64, M64),
        xc_evaluate!(PBOR64, PB64, Val{2}, V64, V64), xc_evaluate!(PBOP64, PB64, Val{2}, M64, M64),
        xc_evaluate!(BLOR64, BL64, Val{2}, V64, V64), xc_evaluate!(BLOP64, BL64, Val{2}, M64, M64),
        xc_evaluate!(B2OR64, B264, Val{2}, V64, V64), xc_evaluate!(B2OP64, B264, Val{2}, M64, M64),
        xc_evaluate!(LXOR32, LX32, Val{2}, V32), xc_evaluate!(LXOP32, LX32, Val{2}, M32),
        xc_evaluate!(PWOR32, PW32, Val{2}, V32), xc_evaluate!(PWOP32, PW32, Val{2}, M32),
        xc_evaluate!(PMOR32, PM32, Val{2}, V32), xc_evaluate!(PMOP32, PM32, Val{2}, M32),
        xc_evaluate!(VWOR32, VW32, Val{2}, V32), xc_evaluate!(VWOP32, VW32, Val{2}, M32),
        xc_evaluate!(VROR32, VR32, Val{2}, V32), xc_evaluate!(VROP32, VR32, Val{2}, M32),
        xc_evaluate!(PZOR32, PZ32, Val{2}, V32), xc_evaluate!(PZOP32, PZ32, Val{2}, M32),
        xc_evaluate!(BXOR32, BX32, Val{2}, V32, V32), xc_evaluate!(BXOP32, BX32, Val{2}, M32, M32),
        xc_evaluate!(BCOR32, BC32, Val{2}, V32, V32), xc_evaluate!(BCOP32, BC32, Val{2}, M32, M32),
        xc_evaluate!(B8OR32, B832, Val{2}, V32, V32), xc_evaluate!(B8OP32, B832, Val{2}, M32, M32),
        xc_evaluate!(LYOR32, LY32, Val{2}, V32, V32), xc_evaluate!(LYOP32, LY32, Val{2}, M32, M32),
        xc_evaluate!(P8OR32, P832, Val{2}, V32, V32), xc_evaluate!(P8OP32, P832, Val{2}, M32, M32),
        xc_evaluate!(MWOR32, MW32, Val{2}, V32, V32), xc_evaluate!(MWOP32, MW32, Val{2}, M32, M32),
        xc_evaluate!(PBOR32, PB32, Val{2}, V32, V32), xc_evaluate!(PBOP32, PB32, Val{2}, M32, M32),
        xc_evaluate!(BLOR32, BL32, Val{2}, V32, V32), xc_evaluate!(BLOP32, BL32, Val{2}, M32, M32),
        xc_evaluate!(B2OR32, B232, Val{2}, V32, V32), xc_evaluate!(B2OP32, B232, Val{2}, M32, M32),
    )
end
