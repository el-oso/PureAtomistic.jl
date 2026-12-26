# # Second-order perturbation theory
#
# `method mp2` adds the second-order correlation energy to Hartree–Fock, with density-fitted
# integrals. The summary of the calculation holds the correlation energy.

using QuantumEngine, Printf
using QuantumEngine.Analysis: analysis_from_input

dir = mktempdir()
path = joinpath(dir, "water_mp2.inp")
write(
    path, """
    method mp2
    basis 6-31g
    geometry angstrom
    O  0.000  0.000  0.117
    H  0.000  0.757 -0.469
    H  0.000 -0.757 -0.469
    end
    """
);

s = analysis_from_input(path; what = ()).summary
@printf("E(total) = %.8f hartree, of which the correlation energy %.8f hartree\n", s.energy, s.correlation_energy)
