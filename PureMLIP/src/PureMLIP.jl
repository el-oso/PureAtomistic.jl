module PureMLIP

include("checkpoint/Checkpoint.jl")
include("equivariant/Equivariant.jl")
include("tensors/Tensors.jl")
include("model/Model.jl")

using .Checkpoint, .Equivariant, .Model
using .Model: device_model, device_neighbor_list, device_workspace, device_result
using .Model: device_rebuild!, device_energy_forces!, read_device_status!, check_device_status, device_sum!
using .Checkpoint: open_torch_archive, entry_data, embedded_archives, unpickle, read_state_dict, numel, crc32
using .Checkpoint: StateDict, IrrepMul, InteractionSpec, ReadoutSpec, PickleTree, PickleNode, PickleKind
using .Checkpoint: TorchArchive, ZipEntry
using .Checkpoint: Normalize2Mom, LinearInstruction, LinearSpec, TPInstruction, TPSpec
using .Checkpoint: PK_NONE, PK_BOOL, PK_INT, PK_FLOAT, PK_STR, PK_BYTES, PK_TUPLE, PK_LIST, PK_DICT
using .Checkpoint: PK_GLOBAL, PK_CALL, PK_PERSID
using StrictMode: @strict_policy

public Checkpoint, Equivariant, Tensors, Model
export load_mace_checkpoint, MACECheckpoint, MACEHyperparameters, MACEConstants, CheckpointTensor, torch_array
export sh_length, sh_index, spherical_harmonics!, spherical_harmonics_and_gradient!
export clebsch_gordan_complex, real_clebsch_gordan, wigner_D
export e3nn_spherical_harmonics!, e3nn_spherical_harmonics_and_gradient!, e3nn_basis_change, e3nn_wigner_3j
export NeighborList, neighbor_list, neighbor_list!, try_neighbor_list!
export MACEModel, MACEResult, MACEWorkspace, MACEEnergyWorkspace, ThreadedChunks, mace_energy!, mace_energy_forces!, mace_energy_forces

public device_model, device_neighbor_list, device_workspace, device_result
public device_rebuild!, device_energy_forces!, read_device_status!, check_device_status, device_sum!
public open_torch_archive, entry_data, embedded_archives, unpickle, read_state_dict, numel, crc32
public StateDict, IrrepMul, InteractionSpec, ReadoutSpec, PickleTree, PickleNode, PickleKind
public TorchArchive, ZipEntry
public Normalize2Mom, LinearInstruction, LinearSpec, TPInstruction, TPSpec
public PK_NONE, PK_BOOL, PK_INT, PK_FLOAT, PK_STR, PK_BYTES, PK_TUPLE, PK_LIST, PK_DICT
public PK_GLOBAL, PK_CALL, PK_PERSID

include("tiny_checkpoint.jl")
include("precompile.jl")

# Last, so that it checks every method defined above.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
