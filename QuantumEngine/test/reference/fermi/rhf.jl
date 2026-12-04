# RHF total energies from Fermi.jl for oracle cases in test/oracle/references.toml.
#
# Run from QuantumEngine/ with
#   julia --project=test/reference/fermi test/reference/fermi/rhf.jl
# Geometry, unit and basis name are read from each case's `input`; the oracle's total_energy
# is read from the same table and compared. Writes energies.toml next to this script.
# Only basis sets without d shells are used: Fermi.jl builds spherical shells and has no
# option for Cartesian ones, while the oracle uses Cartesian d functions.
using Fermi, GaussianBasis, Pkg, Printf, TOML

const HERE = @__DIR__
const QE = normpath(HERE, "..", "..", "..")
const CASES = ["h2_rhf_sto3g_1e10", "water_rhf_sto3g_1e10", "water_rhf_631g"]
const BASIS = Dict("sto-3g" => "sto-3g", "631-g" => "6-31g")
const E_CONV = 1.0e-12
const RMS_CONV = 1.0e-10
const AGREE = 1.0e-9

refs = TOML.parsefile(joinpath(QE, "test", "oracle", "references.toml"))["case"]

function parse_input(text)
    unit = ""
    basis = ""
    atoms = String[]
    ingeom = false
    for raw in split(text, '\n')
        line = strip(raw)
        (isempty(line) || startswith(line, '#')) && continue
        f = split(line)
        if ingeom
            if f[1] == "end"
                ingeom = false
            else
                length(f) == 4 || error("bad geometry line: $line")
                push!(atoms, join(f, ' '))
            end
        elseif f[1] == "geometry"
            unit = f[2]
            ingeom = true
        elseif f[1] == "basis"
            basis = f[2]
        end
    end
    return unit, basis, join(atoms, '\n')
end

function pkgversion_of(name)
    return string(only(filter(p -> p.name == name, collect(values(Pkg.dependencies())))).version)
end

# The oracle's .gbs files and GaussianBasis's own copies must hold the same shell data.
gbs_data(path) = [strip(l) for l in eachline(path) if !isempty(strip(l)) && !startswith(l, '!')]
function same_basis_data(oracle_file, name)
    mine = joinpath(pkgdir(GaussianBasis), "lib", name * ".gbs")
    a = gbs_data(joinpath(QE, "data", "basis_sets", oracle_file))
    b = gbs_data(mine)
    # GaussianBasis's files carry a leading `spherical`/`cartesian` flag line and `****`.
    b[1] in ("spherical", "cartesian") && (b = b[3:end])
    return a == b
end

results = Dict{String, Any}()
for name in CASES
    c = refs[name]
    unit, bname, mol = parse_input(c["input"])
    bname = BASIS[bname]
    same_basis_data(c["basis_file"], bname) || error("$name: basis data differ from $(c["basis_file"])")
    Fermi.Options.reset()
    Fermi.Options.set("molstring", String(mol))
    Fermi.Options.set("unit", String(unit))
    Fermi.Options.set("basis", String(bname))
    Fermi.Options.set("charge", 0)
    Fermi.Options.set("multiplicity", 1)
    Fermi.Options.set("scf_max_iter", 200)
    # ODA damping divides by zero on H2, where the first density already is the converged one.
    Fermi.Options.set("oda", false)
    # DIIS solves a singular system once the H2 error vector is exactly zero.
    Fermi.Options.set("diis", name != "h2_rhf_sto3g_1e10")
    Fermi.Options.set("scf_e_conv", E_CONV)
    Fermi.Options.set("scf_max_rms", RMS_CONV)
    wfn = Fermi.HartreeFock.RHF()
    e = wfn.energy
    eo = c["total_energy"]
    results[name] = Dict("fermi" => e, "oracle" => eo, "diff" => e - eo)
    @printf("%-24s fermi %.12f  oracle %.12f  diff %+.3e\n", name, e, eo, e - eo)
end

meta = Dict(
    "fermi_version" => pkgversion_of("Fermi"),
    "gaussianbasis_version" => pkgversion_of("GaussianBasis"),
    "libcint_jll_version" => pkgversion_of("libcint_jll"),
    "julia_version" => string(VERSION),
    "scf_e_conv" => E_CONV,
    "scf_max_rms" => RMS_CONV,
)
out = Dict("meta" => meta, "case" => Dict(n => Dict("fermi_total_energy" => r["fermi"], "oracle_total_energy" => r["oracle"], "difference" => r["diff"]) for (n, r) in results))
open(joinpath(HERE, "energies.toml"), "w") do io
    TOML.print(io, out; sorted = true)
end
bad = [n for (n, r) in results if abs(r["diff"]) > AGREE]
isempty(bad) || error("energies differ by more than $AGREE Ha: $bad")
