# # Running on a graphics card
#
# `compute_mode gpu` or `hybrid` in the input file puts the exchange-correlation potential and
# the density-fitted Coulomb matrix on a device, and the caller gives the device as a
# KernelAbstractions backend. This example uses the CPU backend of KernelAbstractions, so that
# it runs without a card. For a card, load its package and take its backend instead:
# `CUDABackend()` (CUDA), `ROCBackend()` (AMDGPU) or `MetalBackend()` (Metal).

using QuantumEngine, KernelAbstractions, Printf
using QuantumEngine.Analysis: analysis_from_input

dir = mktempdir()
path = joinpath(dir, "water_device.inp")
write(
    path, """
    method b3lyp
    basis 6-31g
    grid 3
    density_fitting true
    aux_basis def2-universal-jkfit
    compute_mode hybrid
    geometry angstrom
    O  0.000  0.000  0.117
    H  0.000  0.757 -0.469
    H  0.000 -0.757 -0.469
    end
    """
);

r = analysis_from_input(path; what = (), backend = KernelAbstractions.CPU())
@printf("E = %.8f hartree\n", r.summary.energy)
