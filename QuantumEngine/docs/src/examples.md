# Examples

Each page below is generated from a script in `QuantumEngine/docs/examples/`, which the
documentation build runs, so the output shown is the output of the code. Every script also runs
on its own, in an environment that has QuantumEngine and, for the graphics card script,
KernelAbstractions, such as the documentation environment `QuantumEngine/docs`.
Each script writes its files into a temporary folder. Energies are in hartree
([Getting started](getting-started.md#Units)).

| Page | Shows |
|:-----|:------|
| [The energy of water](examples/water_energy.md) | a Hartree–Fock energy from an input file and from Julia objects, and what the log holds |
| [B3LYP with density fitting](examples/b3lyp_density_fitting.md) | B3LYP with exact and with fitted Coulomb matrices, and the difference in energy |
| [Geometry optimization](examples/optimization.md) | the run mode `opt`, the final energy, bond length and angle |
| [Frequencies and infrared intensities](examples/frequencies.md) | the run mode `optfreq`, harmonic frequencies and intensities |
| [A transition state](examples/transition_state.md) | the run mode `ts` for the exchange reaction H + H₂ |
| [Excited states](examples/excited_states.md) | the run mode `tddft`, excitation energies and oscillator strengths |
| [Solvation](examples/solvation.md) | the polarizable continuum and the solvation energy of water |
| [Second-order perturbation theory](examples/mp2.md) | `method mp2` and its correlation energy |
| [Orbital and density files for a viewer](examples/viewer_files.md) | Molden and cube files |
| [Running on a graphics card](examples/device.md) | `compute_mode hybrid` with a KernelAbstractions backend, here the CPU backend |
| [The command line](examples/command_line.md) | the function behind `quantum_engine run` and the log it writes |
