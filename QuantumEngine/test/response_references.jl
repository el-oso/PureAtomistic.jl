# Crawford's published values for STO-3G water and methane (`reference/crawford/values.toml`, which names their source):
# per molecule the geometry (bohr), the SCF, CCSD and (T) energies, and every CIS and RPA root (Ha).
@testmodule Crawford begin
    using TOML
    const VALUES = TOML.parsefile(joinpath(@__DIR__, "reference", "crawford", "values.toml"))
end

# Each of the `nocc · nvir` spatial pairs gives one singlet and three triplet roots, and an RPA root lies below the CIS
# root of the same place in the ascending list, up to half a unit of the last printed digit (1e-10).
@testitem "crawford: roots are complete" setup = [Crawford] begin
    for (molecule, pairs) in (("water", 5 * 2), ("methane", 5 * 4))
        t = Crawford.VALUES[molecule]
        @test length(t["cis"]) == length(t["rpa"]) == 4pairs
        @test issorted(t["cis"]) && issorted(t["rpa"])
        @test all(t["rpa"] .<= t["cis"] .+ 1.0e-10)
    end
end
