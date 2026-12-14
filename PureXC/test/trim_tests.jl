# Every shipped functional in Float64: `energy_density`, `xc_derivatives` at order 2 and `xc_evaluate!` at order 2
# into the outputs of `xc_outputs`, restricted (R) and polarized (P). Each number type is an item of its
# own, so that its worker stays within 2 GB.
@testitem "TrimCheck: energy_density, xc_derivatives and xc_evaluate! in Float64" tags = [:checks] begin
    using TrimCheck
    @validate(
        init = begin
            using PureXC
            for T in (Float64,), (name, build) in (
                        (:LX, lda_x), (:PW, lda_c_pw), (:PM, lda_c_pw_mod), (:VW, lda_c_vwn), (:VR, lda_c_vwn_rpa), (:PZ, lda_c_pz), (:BX, pbe_x), (:BC, pbe_c),
                        (:B8, b88_x), (:LY, lyp_c), (:P8, p86_c), (:MW, mpw91_x), (:PB, pbe), (:BL, b3lyp), (:B2, b2plyp),
                        (:DS, dsd_pbep86), (:MP, mpw2plyp), (:TX, tpss_x), (:TC, tpss_c), (:TP, tpss), (:SP, scan), (:SX, scan_x), (:SC, scan_c), (:MX, m06l_x), (:MC, m06l_c), (:ML, m06l),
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
        energy_density(MP64, Float64, Float64), energy_density(MP64, NTuple{2, Float64}, NTuple{3, Float64}),
        energy_density(TX64, Float64, Float64, Float64), energy_density(TX64, NTuple{2, Float64}, NTuple{3, Float64}, NTuple{2, Float64}),
        energy_density(TC64, Float64, Float64, Float64), energy_density(TC64, NTuple{2, Float64}, NTuple{3, Float64}, NTuple{2, Float64}),
        energy_density(TP64, Float64, Float64, Float64), energy_density(TP64, NTuple{2, Float64}, NTuple{3, Float64}, NTuple{2, Float64}),
        energy_density(SP64, Float64, Float64, Float64), energy_density(SP64, NTuple{2, Float64}, NTuple{3, Float64}, NTuple{2, Float64}),
        energy_density(SX64, Float64, Float64, Float64), energy_density(SX64, NTuple{2, Float64}, NTuple{3, Float64}, NTuple{2, Float64}),
        energy_density(MX64, Float64, Float64, Float64), energy_density(MX64, NTuple{2, Float64}, NTuple{3, Float64}, NTuple{2, Float64}),
        energy_density(MC64, Float64, Float64, Float64), energy_density(MC64, NTuple{2, Float64}, NTuple{3, Float64}, NTuple{2, Float64}),
        energy_density(ML64, Float64, Float64, Float64), energy_density(ML64, NTuple{2, Float64}, NTuple{3, Float64}, NTuple{2, Float64}),
        energy_density(DS64, Float64, Float64), energy_density(DS64, NTuple{2, Float64}, NTuple{3, Float64}),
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
        xc_derivatives(MP64, Val{2}, Float64, Float64), xc_derivatives(MP64, Val{2}, NTuple{2, Float64}, NTuple{3, Float64}),
        xc_derivatives(TX64, Val{2}, Float64, Float64, Float64), xc_derivatives(TX64, Val{2}, NTuple{2, Float64}, NTuple{3, Float64}, NTuple{2, Float64}),
        xc_derivatives(TC64, Val{2}, Float64, Float64, Float64), xc_derivatives(TC64, Val{2}, NTuple{2, Float64}, NTuple{3, Float64}, NTuple{2, Float64}),
        xc_derivatives(TP64, Val{2}, Float64, Float64, Float64), xc_derivatives(TP64, Val{2}, NTuple{2, Float64}, NTuple{3, Float64}, NTuple{2, Float64}),
        xc_derivatives(SP64, Val{2}, Float64, Float64, Float64), xc_derivatives(SP64, Val{2}, NTuple{2, Float64}, NTuple{3, Float64}, NTuple{2, Float64}),
        xc_derivatives(SX64, Val{2}, Float64, Float64, Float64), xc_derivatives(SX64, Val{2}, NTuple{2, Float64}, NTuple{3, Float64}, NTuple{2, Float64}),
        xc_derivatives(MX64, Val{2}, Float64, Float64, Float64), xc_derivatives(MX64, Val{2}, NTuple{2, Float64}, NTuple{3, Float64}, NTuple{2, Float64}),
        xc_derivatives(MC64, Val{2}, Float64, Float64, Float64), xc_derivatives(MC64, Val{2}, NTuple{2, Float64}, NTuple{3, Float64}, NTuple{2, Float64}),
        xc_derivatives(ML64, Val{2}, Float64, Float64, Float64), xc_derivatives(ML64, Val{2}, NTuple{2, Float64}, NTuple{3, Float64}, NTuple{2, Float64}),
        xc_derivatives(DS64, Val{2}, Float64, Float64), xc_derivatives(DS64, Val{2}, NTuple{2, Float64}, NTuple{3, Float64}),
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
        xc_evaluate!(MPOR64, MP64, Val{2}, V64, V64), xc_evaluate!(MPOP64, MP64, Val{2}, M64, M64),
        xc_evaluate!(TXOR64, TX64, Val{2}, V64, V64, V64), xc_evaluate!(TXOP64, TX64, Val{2}, M64, M64, M64),
        xc_evaluate!(TCOR64, TC64, Val{2}, V64, V64, V64), xc_evaluate!(TCOP64, TC64, Val{2}, M64, M64, M64),
        xc_evaluate!(TPOR64, TP64, Val{2}, V64, V64, V64), xc_evaluate!(TPOP64, TP64, Val{2}, M64, M64, M64),
        xc_evaluate!(SPOR64, SP64, Val{2}, V64, V64, V64), xc_evaluate!(SPOP64, SP64, Val{2}, M64, M64, M64),
        xc_evaluate!(SXOR64, SX64, Val{2}, V64, V64, V64), xc_evaluate!(SXOP64, SX64, Val{2}, M64, M64, M64),
        xc_evaluate!(MXOR64, MX64, Val{2}, V64, V64, V64), xc_evaluate!(MXOP64, MX64, Val{2}, M64, M64, M64),
        xc_evaluate!(MCOR64, MC64, Val{2}, V64, V64, V64), xc_evaluate!(MCOP64, MC64, Val{2}, M64, M64, M64),
        xc_evaluate!(MLOR64, ML64, Val{2}, V64, V64, V64), xc_evaluate!(MLOP64, ML64, Val{2}, M64, M64, M64),
        xc_evaluate!(DSOR64, DS64, Val{2}, V64, V64), xc_evaluate!(DSOP64, DS64, Val{2}, M64, M64),
    )
end

# Every shipped functional in Float32: `energy_density`, `xc_derivatives` at order 2 and `xc_evaluate!` at order 2
# into the outputs of `xc_outputs`, restricted (R) and polarized (P). Each number type is an item of its
# own, so that its worker stays within 2 GB.
@testitem "TrimCheck: energy_density, xc_derivatives and xc_evaluate! in Float32" tags = [:checks] begin
    using TrimCheck
    @validate(
        init = begin
            using PureXC
            for T in (Float32,), (name, build) in (
                        (:LX, lda_x), (:PW, lda_c_pw), (:PM, lda_c_pw_mod), (:VW, lda_c_vwn), (:VR, lda_c_vwn_rpa), (:PZ, lda_c_pz), (:BX, pbe_x), (:BC, pbe_c),
                        (:B8, b88_x), (:LY, lyp_c), (:P8, p86_c), (:MW, mpw91_x), (:PB, pbe), (:BL, b3lyp), (:B2, b2plyp),
                        (:DS, dsd_pbep86), (:MP, mpw2plyp), (:TX, tpss_x), (:TC, tpss_c), (:TP, tpss), (:SP, scan), (:SX, scan_x), (:SC, scan_c), (:MX, m06l_x), (:MC, m06l_c), (:ML, m06l),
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
            const V32, M32 = Vector{Float32}, Matrix{Float32}
        end,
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
        energy_density(MP32, Float32, Float32), energy_density(MP32, NTuple{2, Float32}, NTuple{3, Float32}),
        energy_density(TX32, Float32, Float32, Float32), energy_density(TX32, NTuple{2, Float32}, NTuple{3, Float32}, NTuple{2, Float32}),
        energy_density(TC32, Float32, Float32, Float32), energy_density(TC32, NTuple{2, Float32}, NTuple{3, Float32}, NTuple{2, Float32}),
        energy_density(TP32, Float32, Float32, Float32), energy_density(TP32, NTuple{2, Float32}, NTuple{3, Float32}, NTuple{2, Float32}),
        energy_density(SP32, Float32, Float32, Float32), energy_density(SP32, NTuple{2, Float32}, NTuple{3, Float32}, NTuple{2, Float32}),
        energy_density(SX32, Float32, Float32, Float32), energy_density(SX32, NTuple{2, Float32}, NTuple{3, Float32}, NTuple{2, Float32}),
        energy_density(MX32, Float32, Float32, Float32), energy_density(MX32, NTuple{2, Float32}, NTuple{3, Float32}, NTuple{2, Float32}),
        energy_density(MC32, Float32, Float32, Float32), energy_density(MC32, NTuple{2, Float32}, NTuple{3, Float32}, NTuple{2, Float32}),
        energy_density(ML32, Float32, Float32, Float32), energy_density(ML32, NTuple{2, Float32}, NTuple{3, Float32}, NTuple{2, Float32}),
        energy_density(DS32, Float32, Float32), energy_density(DS32, NTuple{2, Float32}, NTuple{3, Float32}),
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
        xc_derivatives(MP32, Val{2}, Float32, Float32), xc_derivatives(MP32, Val{2}, NTuple{2, Float32}, NTuple{3, Float32}),
        xc_derivatives(TX32, Val{2}, Float32, Float32, Float32), xc_derivatives(TX32, Val{2}, NTuple{2, Float32}, NTuple{3, Float32}, NTuple{2, Float32}),
        xc_derivatives(TC32, Val{2}, Float32, Float32, Float32), xc_derivatives(TC32, Val{2}, NTuple{2, Float32}, NTuple{3, Float32}, NTuple{2, Float32}),
        xc_derivatives(TP32, Val{2}, Float32, Float32, Float32), xc_derivatives(TP32, Val{2}, NTuple{2, Float32}, NTuple{3, Float32}, NTuple{2, Float32}),
        xc_derivatives(SP32, Val{2}, Float32, Float32, Float32), xc_derivatives(SP32, Val{2}, NTuple{2, Float32}, NTuple{3, Float32}, NTuple{2, Float32}),
        xc_derivatives(SX32, Val{2}, Float32, Float32, Float32), xc_derivatives(SX32, Val{2}, NTuple{2, Float32}, NTuple{3, Float32}, NTuple{2, Float32}),
        xc_derivatives(MX32, Val{2}, Float32, Float32, Float32), xc_derivatives(MX32, Val{2}, NTuple{2, Float32}, NTuple{3, Float32}, NTuple{2, Float32}),
        xc_derivatives(MC32, Val{2}, Float32, Float32, Float32), xc_derivatives(MC32, Val{2}, NTuple{2, Float32}, NTuple{3, Float32}, NTuple{2, Float32}),
        xc_derivatives(ML32, Val{2}, Float32, Float32, Float32), xc_derivatives(ML32, Val{2}, NTuple{2, Float32}, NTuple{3, Float32}, NTuple{2, Float32}),
        xc_derivatives(DS32, Val{2}, Float32, Float32), xc_derivatives(DS32, Val{2}, NTuple{2, Float32}, NTuple{3, Float32}),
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
        xc_evaluate!(MPOR32, MP32, Val{2}, V32, V32), xc_evaluate!(MPOP32, MP32, Val{2}, M32, M32),
        xc_evaluate!(TXOR32, TX32, Val{2}, V32, V32, V32), xc_evaluate!(TXOP32, TX32, Val{2}, M32, M32, M32),
        xc_evaluate!(TCOR32, TC32, Val{2}, V32, V32, V32), xc_evaluate!(TCOP32, TC32, Val{2}, M32, M32, M32),
        xc_evaluate!(TPOR32, TP32, Val{2}, V32, V32, V32), xc_evaluate!(TPOP32, TP32, Val{2}, M32, M32, M32),
        xc_evaluate!(SPOR32, SP32, Val{2}, V32, V32, V32), xc_evaluate!(SPOP32, SP32, Val{2}, M32, M32, M32),
        xc_evaluate!(SXOR32, SX32, Val{2}, V32, V32, V32), xc_evaluate!(SXOP32, SX32, Val{2}, M32, M32, M32),
        xc_evaluate!(MXOR32, MX32, Val{2}, V32, V32, V32), xc_evaluate!(MXOP32, MX32, Val{2}, M32, M32, M32),
        xc_evaluate!(MCOR32, MC32, Val{2}, V32, V32, V32), xc_evaluate!(MCOP32, MC32, Val{2}, M32, M32, M32),
        xc_evaluate!(MLOR32, ML32, Val{2}, V32, V32, V32), xc_evaluate!(MLOP32, ML32, Val{2}, M32, M32, M32),
        xc_evaluate!(DSOR32, DS32, Val{2}, V32, V32), xc_evaluate!(DSOP32, DS32, Val{2}, M32, M32),
    )
end
