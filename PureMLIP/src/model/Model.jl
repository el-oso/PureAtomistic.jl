module Model

using ..Checkpoint, ..Equivariant, ..Tensors, LinearAlgebra
using ..Tensors: checked_eachindex, n_outputs
using StrictMode: @strict_policy

include("neighbors.jl")
include("blocks.jl")
include("radial.jl")
include("radial_mlp.jl")
include("mace_model.jl")
include("workers.jl")
include("evaluate.jl")
include("device.jl")

export NeighborList, neighbor_list, neighbor_list!, try_neighbor_list!
export MACEModel, MACEResult, MACEWorkspace, MACEEnergyWorkspace, ThreadedChunks, mace_energy!, mace_energy_forces!, mace_energy_forces

public device_model, device_neighbor_list, device_workspace, device_result
public device_rebuild!, device_energy_forces!, read_device_status!, check_device_status, device_sum!

# Last, so that it checks every method defined above.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
