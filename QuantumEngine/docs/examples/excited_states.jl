# # Excited states
#
# The run mode `tddft` computes excitation energies by time-dependent Hartree–Fock or density
# functional theory. `num_tddft_states` sets the number of states. The result holds the
# excitation energies in hartree and the oscillator strengths.

using QuantumEngine, Printf
using QuantumEngine.Response: tddft_from_input

dir = mktempdir()
path = joinpath(dir, "water_tddft.inp")
write(
    path, """
    run tddft
    method b3lyp
    basis 6-31g
    grid 3
    num_tddft_states 3
    geometry angstrom
    O  0.000  0.000  0.117
    H  0.000  0.757 -0.469
    H  0.000 -0.757 -0.469
    end
    """
);

r = tddft_from_input(path)
hartree_to_ev = 27.211386245988
for (ω, f) in zip(r.excitation_energies, r.oscillator_strengths)
    @printf("%7.3f eV   f = %.4f\n", ω * hartree_to_ev, f)
end
