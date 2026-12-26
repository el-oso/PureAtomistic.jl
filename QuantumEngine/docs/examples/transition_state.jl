# # A transition state
#
# The run mode `ts` climbs to a first-order saddle point from a starting geometry near it. This
# example finds the transition state of the exchange reaction H + H₂ in the minimal basis STO-3G,
# which is the symmetric linear H–H–H.

using QuantumEngine, Printf
using QuantumEngine.Vibrations: ts_from_input

dir = mktempdir()
path = joinpath(dir, "h3.inp")
write(
    path, """
    run ts
    method uhf
    basis sto-3g
    charge 0
    multiplicity 2
    geometry angstrom
    H 0.0 0.0 -1.00
    H 0.0 0.0  0.00
    H 0.0 0.0  0.85
    end
    """
);

res = ts_from_input(path)
R = res.geometry
@printf("converged: %s, E = %.8f hartree\n", res.converged, res.energy)
@printf("H–H distances: %.4f and %.4f Å\n", 0.529177210903 * sqrt(sum(abs2, R[:, 1] - R[:, 2])), 0.529177210903 * sqrt(sum(abs2, R[:, 2] - R[:, 3])))
