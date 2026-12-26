# # Geometry optimization
#
# The run mode `opt` minimizes the energy. `optimize_from_input` runs it and returns the
# result, with the final geometry in bohr as a `3 × natom` matrix.

using QuantumEngine, LinearAlgebra, Printf
using QuantumEngine.Geometry: optimize_from_input

dir = mktempdir()
path = joinpath(dir, "water_opt.inp")
write(
    path, """
    run opt
    method rhf
    basis 6-31g
    geometry angstrom
    O  0.000  0.000  0.200
    H  0.000  0.900 -0.500
    H  0.000 -0.900 -0.500
    end
    """
);

res = optimize_from_input(path)
@printf("converged: %s after %d steps, E = %.8f hartree\n", res.converged, res.steps, res.energy)

# The bond length and the angle at the final geometry:

R = res.geometry                       # bohr
bohr = 0.529177210903                  # angstrom per bohr
u, v = R[:, 2] - R[:, 1], R[:, 3] - R[:, 1]
θ = acosd(sum(u .* v) / (norm(u) * norm(v)))
@printf("r(OH) = %.4f Å, angle HOH = %.2f°\n", norm(u) * bohr, θ)

# The input directory holds the log and the trajectory of every step:

println(sort(readdir(dir)))
