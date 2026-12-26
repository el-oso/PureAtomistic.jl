# # B3LYP with density fitting
#
# Density fitting replaces the four-center electron-repulsion integrals of the Coulomb matrix
# by three- and two-center integrals. The input keyword `density_fitting` switches it on for
# the Coulomb matrix and `aux_basis` names the fitting basis set. This example compares the
# energy of water with B3LYP with and without it.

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

function energy(extra)
    path = joinpath(dir, "water_$(hash(extra)).inp")
    write(path, "method b3lyp\nbasis 6-31g\ngrid 3\n" * extra * geometry)
    return analysis_from_input(path; what = ()).summary.energy
end

exact = energy("")
fitted = energy("density_fitting true\naux_basis def2-universal-jkfit\n")
@printf("exact J:  %.8f hartree\nfitted J: %.8f hartree\ndifference: %.2e hartree\n", exact, fitted, fitted - exact)
