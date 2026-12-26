# # Frequencies and infrared intensities
#
# The run mode `freq` computes the Hessian at the geometry of the input, the harmonic
# frequencies, the thermochemistry and the infrared intensities. `optfreq` optimizes first.
# The Hessian is exact, from automatic differentiation of the energy.

using QuantumEngine, Printf
using QuantumEngine.Vibrations: freq_from_input

dir = mktempdir()
path = joinpath(dir, "water_freq.inp")
write(
    path, """
    run optfreq
    method rhf
    basis 6-31g
    geometry angstrom
    O  0.000  0.000  0.117
    H  0.000  0.757 -0.469
    H  0.000 -0.757 -0.469
    end
    """
);

r = freq_from_input(path)
for (ν, I) in zip(r.analysis.frequencies_cm, r.ir)
    @printf("%8.1f cm⁻¹   %7.1f km/mol\n", ν, I)
end
