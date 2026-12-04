# The speed gate's geometries `bench/oracle_cases/{water,benzene,o2}.xyz` are the only geometry
# source of both arms (QuantumEngine and the oracle harness read them); they hold the fixtures in Å.
@testitem "bench cases: xyz files match the fixtures" setup = [Fixtures] begin
    using QuantumEngine.IO: read_xyz

    dir = joinpath(pkgdir(QuantumEngine), "bench", "oracle_cases")
    for (name, mol) in (("water", Fixtures.water_eri()), ("benzene", Fixtures.benzene()), ("o2", Fixtures.o2_triplet()))
        path = joinpath(dir, name * ".xyz")
        atoms = only(open(io -> read_xyz(io; source = path), path)).atoms
        ref = collect(mol.atoms)
        @test [a.Z for a in atoms] == [a.Z for a in ref]
        # Class (b): one rounding bohr → Å when the file was written and one Å → bohr when it is
        # read, each at most 2 eps relative.
        for i in eachindex(atoms, ref), k in 1:3
            x = ref[i].position[k]
            @test abs(atoms[i].position[k] - x) <= 4 * eps(Float64) * abs(x)
        end
    end
end
