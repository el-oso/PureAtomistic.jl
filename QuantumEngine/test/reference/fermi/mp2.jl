# RHF MP2 correlation energies from Fermi.jl with conventional (four-index) integrals.
#
# Run from QuantumEngine/ with
#   julia -t 3,0 --project=test/reference/fermi test/reference/fermi/mp2.jl
# The case's geometry, unit and basis are read from test/oracle/references.toml, as in rhf.jl. Each
# case runs once with every orbital correlated and once with `drop_occ = 1` (the O 1s frozen).
# Adds the table `mp2` to energies.toml next to this script and keeps the rest of the file.
using Fermi, GaussianBasis, Printf, TOML

include(joinpath(@__DIR__, "common.jl"))

const CASES = ["water_rhf_631g"]
const FROZEN = (0, 1)

out = TOML.parsefile(joinpath(HERE, "energies.toml"))
mp2 = Dict{String, Any}()
for name in CASES
    c = refs[name]
    unit, bname, mol = parse_input(c["input"])
    bname = BASIS[bname]
    same_basis_data(c["basis_file"], bname) || error("$name: basis data differ from $(c["basis_file"])")
    row = Dict{String, Any}()
    for nf in FROZEN
        Fermi.Options.reset()
        Fermi.Options.set("molstring", String(mol))
        Fermi.Options.set("unit", String(unit))
        Fermi.Options.set("basis", String(bname))
        Fermi.Options.set("charge", 0)
        Fermi.Options.set("multiplicity", 1)
        Fermi.Options.set("scf_max_iter", 200)
        Fermi.Options.set("oda", false)
        Fermi.Options.set("scf_e_conv", E_CONV)
        Fermi.Options.set("scf_max_rms", RMS_CONV)
        Fermi.Options.set("df", false)
        Fermi.Options.set("drop_occ", nf)
        wfn = Fermi.MollerPlesset.RMP2()
        row["fermi_mp2_correlation_frozen$(nf)"] = wfn.correlation
        row["fermi_total_energy_frozen$(nf)"] = wfn.energy
        @printf("%-24s frozen %d  correlation %.12f  total %.12f\n", name, nf, wfn.correlation, wfn.energy)
    end
    mp2[name] = row
end
out["mp2"] = mp2
open(joinpath(HERE, "energies.toml"), "w") do io
    TOML.print(io, out; sorted = true)
end
