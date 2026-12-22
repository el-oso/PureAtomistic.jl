module Analysis

using ..Systems: KB_EV_PER_K, cell_volume
using StrictMode: @strict_policy

include("vacancy.jl")
include("diffusion.jl")
include("arrhenius.jl")
include("rdf.jl")
include("coordination.jl")
include("msd.jl")
include("rmsd.jl")
include("vacf.jl")

export reference_sites, reference_sites!, wigner_seitz_occupancy!, VacancyTracker, update!, hop_rate, msd_diffusion, arrhenius_fit
export rdf, rdf!, rdf_histogram!, coordination_numbers, coordination_numbers!, unwrap!, msd, msd!, diffusion_coefficient
export rmsd, rmsd!
export vacf, vacf!, velocity_spectrum, velocity_spectrum!


# Last, so that it checks every method defined above.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
