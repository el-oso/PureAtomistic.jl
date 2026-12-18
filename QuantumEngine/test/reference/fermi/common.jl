# Shared by rhf.jl and mp2.jl: the paths, the SCF convergence settings, the oracle cases and the
# readers of their input text and basis files.
const HERE = @__DIR__
const QE = normpath(HERE, "..", "..", "..")
const BASIS = Dict("sto-3g" => "sto-3g", "631-g" => "6-31g")
const E_CONV = 1.0e-12
const RMS_CONV = 1.0e-10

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
