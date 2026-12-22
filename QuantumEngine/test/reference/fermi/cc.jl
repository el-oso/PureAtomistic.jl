# CCSD and (T) correlation energies from Fermi.jl with conventional (four-index) integrals.
#
# Run from QuantumEngine/ with
#   julia -t 3,0 --project=test/reference/fermi test/reference/fermi/cc.jl
# The geometry, unit and basis of the oracle cases are read from test/oracle/references.toml, as in rhf.jl, and those of
# Crawford's STO-3G water from ../crawford/values.toml. Each case runs with every orbital correlated, water/6-31G also
# with `drop_occ = 1` (the O 1s frozen). Adds the table `cc` to energies.toml next to this script and keeps the rest.
using Fermi, GaussianBasis, Printf, TOML

include(joinpath(@__DIR__, "common.jl"))

const CC_E_CONV = 1.0e-10
const CC_MAX_RMS = 1.0e-9

const CRAWFORD = TOML.parsefile(joinpath(HERE, "..", "crawford", "values.toml"))
# (name, unit, basis, molecule string, frozen orbitals). The DIIS system of H2 is singular, as in rhf.jl.
cases = Any[("crawford_water_sto3g", "bohr", "sto-3g", String(strip(CRAWFORD["water"]["geometry"])), (0,))]
for (name, frozen) in (("water_rhf_631g", (0, 1)), ("h2_rhf_sto3g_1e10", (0,)))
    unit, bname, mol = parse_input(refs[name]["input"])
    same_basis_data(refs[name]["basis_file"], BASIS[bname]) || error("$name: basis data differ from $(refs[name]["basis_file"])")
    push!(cases, (name, unit, BASIS[bname], mol, frozen))
end

out = TOML.parsefile(joinpath(HERE, "energies.toml"))
cc = Dict{String, Any}("cc_e_conv" => CC_E_CONV, "cc_max_rms" => CC_MAX_RMS)
for (name, unit, basis, mol, frozen) in cases
    row = Dict{String, Any}()
    for nf in frozen
        Fermi.Options.reset()
        Fermi.Options.set("molstring", String(mol))
        Fermi.Options.set("unit", String(unit))
        Fermi.Options.set("basis", String(basis))
        Fermi.Options.set("charge", 0)
        Fermi.Options.set("multiplicity", 1)
        Fermi.Options.set("scf_max_iter", 200)
        Fermi.Options.set("oda", false)
        Fermi.Options.set("diis", !startswith(name, "h2_"))
        Fermi.Options.set("scf_e_conv", E_CONV)
        Fermi.Options.set("scf_max_rms", RMS_CONV)
        Fermi.Options.set("cc_e_conv", CC_E_CONV)
        Fermi.Options.set("cc_max_rms", CC_MAX_RMS)
        Fermi.Options.set("cc_max_iter", 200)
        Fermi.Options.set("df", false)
        Fermi.Options.set("drop_occ", nf)
        wfn = Fermi.CoupledCluster.RCCSDpT()
        row["fermi_ccsd_correlation_frozen$(nf)"] = wfn.CCSD.correlation
        row["fermi_triples_frozen$(nf)"] = wfn.correction
        row["fermi_total_energy_frozen$(nf)"] = wfn.energy
        @printf("%-24s frozen %d  CCSD %.12f  (T) %.12f  total %.12f\n", name, nf, wfn.CCSD.correlation, wfn.correction, wfn.energy)
    end
    cc[name] = row
end
out["cc"] = cc
open(joinpath(HERE, "energies.toml"), "w") do io
    TOML.print(io, out; sorted = true)
end
