module Systems

import LinearAlgebra, Random
using StrictMode: @strict_policy

export System, natoms, copy_state!, kinetic_energy, temperature, pressure, volume, cell_volume, total_momentum
export maxwell_boltzmann!, remove_rotation!, fcc_cell, remove_atom, atomic_mass, atomic_number
export KB_EV_PER_K, AMU_IN_EV_FS2_PER_A2, EV_PER_A3_IN_GPA
public kick!, drift!, no_hook

include("units.jl")
include("system.jl")
include("init.jl")
include("motion.jl")


# Last, so that it checks every method defined above.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
