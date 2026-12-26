# # Orbital and density files for a viewer
#
# `export_molden` writes the orbitals in the Molden format and `export_cube` the electron
# density on a grid in the Gaussian cube format. Molecular viewers read both. The files are
# written beside the input file.

using QuantumEngine
using QuantumEngine.Analysis: analysis_from_input

dir = mktempdir()
path = joinpath(dir, "water_view.inp")
write(
    path, """
    method rhf
    basis 6-31g
    export_molden true
    export_cube true
    geometry angstrom
    O  0.000  0.000  0.117
    H  0.000  0.757 -0.469
    H  0.000 -0.757 -0.469
    end
    """
);

r = analysis_from_input(path; what = ())
println(basename.(r.files))

# The first lines of the cube file are its header: a title, the number of atoms with the origin,
# and the grid vectors.

foreach(println, readlines(joinpath(dir, "water_view.cube"))[1:6])
