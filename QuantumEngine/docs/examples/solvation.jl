# # Solvation
#
# `solvation pcm` puts the molecule into a polarizable continuum, here with the dielectric
# constant of water. This example gives the solvation energy of water as the difference of two
# energies.

using QuantumEngine, Printf
using QuantumEngine.Analysis: analysis_from_input

dir = mktempdir()
geometry = """
geometry angstrom
O  0.000  0.000  0.117
H  0.000  0.757 -0.469
H  0.000 -0.757 -0.469
end
"""

function energy(name, extra)
    path = joinpath(dir, name * ".inp")
    write(path, "method rhf\nbasis 6-31g\n" * extra * geometry)
    return analysis_from_input(path; what = ()).summary.energy
end

gas = energy("gas", "")
solvated = energy("solvated", "solvation pcm\nepsilon 78.39\n")
@printf("gas phase: %.8f hartree\nin water:  %.8f hartree\nsolvation energy: %.2f kcal/mol\n", gas, solvated, (solvated - gas) * 627.5094740631)
