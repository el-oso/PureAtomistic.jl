# # The energy of water
#
# This example computes the Hartree–Fock energy of water, first from an input file and then
# from Julia objects. Energies are in hartree and lengths in the input are in angstrom.

using QuantumEngine, Printf
using QuantumEngine.Analysis: analysis_from_input

dir = mktempdir()
path = joinpath(dir, "water.inp")
write(
    path, """
    method rhf
    basis 6-31g
    charge 0
    multiplicity 1
    geometry angstrom
    O  0.000  0.000  0.117
    H  0.000  0.757 -0.469
    H  0.000 -0.757 -0.469
    end
    """
);

# ## From an input file
#
# `analysis_from_input` runs the calculation of the input and writes its log beside the input
# file. `what = ()` asks for no density reports. The result holds the summary of the
# calculation.

r = analysis_from_input(path; what = ())
@printf("E(RHF/6-31G) = %.8f hartree after %d iterations\n", r.summary.energy, r.summary.iterations)

# The log, `water.log`, holds the total energy and, after the orbital energies, the atomic charges and the dipole moment:

lines = readlines(joinpath(dir, "water.log"))
println(only(filter(contains("Total Energy"), lines)))
foreach(println, lines[findfirst(contains("POPULATION ANALYSIS"), lines):end])

# ## From Julia objects
#
# The input file is read into an `InputFile`, which builds the molecule and its basis set.

p = parse_input(path)
mol = molecule(p.input)
bs = build_basis(mol, p.input.basis)
println((electrons = nelectrons(mol), nbasis = bs.nao, Enuc = nuclear_repulsion(mol)))
