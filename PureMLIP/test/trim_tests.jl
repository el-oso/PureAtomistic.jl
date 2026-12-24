@testitem "TrimCheck: checkpoint loading" tags = [:checks] begin
    using TrimCheck
    @validate(
        init = begin
            using PureMLIP
            # TrimCheck takes the signature of a call from `typeof(f)`, which is `DataType` for a
            # constructor; these wrappers carry the constructor calls.
            new_model64(ck) = PureMLIP.MACEModel{Float64}(ck)
            new_model32(ck) = PureMLIP.MACEModel{Float32}(ck)
            new_result64(n) = PureMLIP.MACEResult{Float64}(n)
            new_chunked_workspace64(m, n, e, c, z) = PureMLIP.MACEWorkspace{Float64}(m, n, e; nchunks = c, elements = z)
            new_elements_workspace64(m, n, e, z) = PureMLIP.MACEWorkspace{Float64}(m, n, e; elements = z)
            new_result32(n) = PureMLIP.MACEResult{Float32}(n)
            new_chunked_workspace32(m, n, e, c, z) = PureMLIP.MACEWorkspace{Float32}(m, n, e; nchunks = c, elements = z)
            new_elements_workspace32(m, n, e, z) = PureMLIP.MACEWorkspace{Float32}(m, n, e; elements = z)
            new_energy_workspace64(m, n, e) = PureMLIP.MACEEnergyWorkspace{Float64}(m, n, e)
            new_energy_workspace32(m, n, e) = PureMLIP.MACEEnergyWorkspace{Float32}(m, n, e)
        end,
        PureMLIP.load_mace_checkpoint(Vector{UInt8}),
        PureMLIP.load_mace_checkpoint(String),
        PureMLIP.torch_array(PureMLIP.CheckpointTensor{Float64}, Val{3}),
        PureMLIP.torch_array(PureMLIP.CheckpointTensor{Int64}, Val{1}),
        PureMLIP.wigner_D(Int, Matrix{Float64}),
        PureMLIP.real_clebsch_gordan(Int, Int, Int),
        PureMLIP.clebsch_gordan_complex(Int, Int, Int, Int, Int, Int),
        PureMLIP.spherical_harmonics!(Vector{Float64}, Vector{Float64}, Int),
        PureMLIP.spherical_harmonics_and_gradient!(Vector{Float64}, Matrix{Float64}, Vector{Float64}, Int),
        PureMLIP.e3nn_spherical_harmonics_and_gradient!(Vector{Float64}, Matrix{Float64}, Vector{Float64}, Int),
        PureMLIP.e3nn_wigner_3j(Int, Int, Int),
        PureMLIP.e3nn_spherical_harmonics!(Vector{Float64}, Vector{Float64}, Int),
        PureMLIP.e3nn_basis_change(Int),
        PureMLIP.sh_length(Int),
        PureMLIP.sh_index(Int, Int),
        PureMLIP.Checkpoint.embedded_archives(PureMLIP.PickleTree),
        PureMLIP.entry_data(PureMLIP.TorchArchive, String),
        PureMLIP.neighbor_list(Matrix{Float64}, Matrix{Float64}, Float64),
        PureMLIP.neighbor_list!(PureMLIP.NeighborList{Float64}, Matrix{Float64}, Matrix{Float64}),
        new_model64(PureMLIP.MACECheckpoint),
        new_model32(PureMLIP.MACECheckpoint),
        new_result64(Int),
        new_chunked_workspace64(PureMLIP.MACEModel{Float64}, Int, Int, Int, Vector{Int}),
        new_elements_workspace64(PureMLIP.MACEModel{Float64}, Int, Int, Vector{Int}),
        PureMLIP.mace_energy!(
            PureMLIP.MACEResult{Float64}, PureMLIP.MACEWorkspace{Float64}, PureMLIP.MACEModel{Float64},
            Matrix{Float64}, Matrix{Float64}, Vector{Int}, PureMLIP.NeighborList{Float64}
        ),
        PureMLIP.mace_energy_forces!(
            PureMLIP.MACEResult{Float64}, PureMLIP.MACEWorkspace{Float64}, PureMLIP.MACEModel{Float64},
            Matrix{Float64}, Matrix{Float64}, Vector{Int}, PureMLIP.NeighborList{Float64}
        ),
        PureMLIP.mace_energy!(
            PureMLIP.MACEResult{Float64}, PureMLIP.MACEWorkspace{Float64}, PureMLIP.MACEModel{Float64},
            Matrix{Float64}, Matrix{Float64}, Vector{Int}, PureMLIP.NeighborList{Float64}, PureMLIP.ThreadedChunks{Float64}
        ),
        PureMLIP.mace_energy_forces!(
            PureMLIP.MACEResult{Float64}, PureMLIP.MACEWorkspace{Float64}, PureMLIP.MACEModel{Float64},
            Matrix{Float64}, Matrix{Float64}, Vector{Int}, PureMLIP.NeighborList{Float64}, PureMLIP.ThreadedChunks{Float64}
        ),
        PureMLIP.mace_energy_forces(PureMLIP.MACEModel{Float64}, Matrix{Float64}, Matrix{Float64}, Vector{Int}),
        close(PureMLIP.ThreadedChunks{Float64}),
        new_energy_workspace64(PureMLIP.MACEModel{Float64}, Int, Int),
        PureMLIP.mace_energy!(
            PureMLIP.MACEResult{Float64}, PureMLIP.MACEEnergyWorkspace{Float64}, PureMLIP.MACEModel{Float64},
            Matrix{Float64}, Matrix{Float64}, Vector{Int}, PureMLIP.NeighborList{Float64}
        ),
        PureMLIP.neighbor_list(Matrix{Float32}, Matrix{Float32}, Float32),
        PureMLIP.neighbor_list!(PureMLIP.NeighborList{Float32}, Matrix{Float32}, Matrix{Float32}),
        new_result32(Int),
        new_chunked_workspace32(PureMLIP.MACEModel{Float32}, Int, Int, Int, Vector{Int}),
        new_elements_workspace32(PureMLIP.MACEModel{Float32}, Int, Int, Vector{Int}),
        PureMLIP.mace_energy!(
            PureMLIP.MACEResult{Float32}, PureMLIP.MACEWorkspace{Float32}, PureMLIP.MACEModel{Float32},
            Matrix{Float32}, Matrix{Float32}, Vector{Int}, PureMLIP.NeighborList{Float32}
        ),
        PureMLIP.mace_energy_forces!(
            PureMLIP.MACEResult{Float32}, PureMLIP.MACEWorkspace{Float32}, PureMLIP.MACEModel{Float32},
            Matrix{Float32}, Matrix{Float32}, Vector{Int}, PureMLIP.NeighborList{Float32}
        ),
        PureMLIP.mace_energy!(
            PureMLIP.MACEResult{Float32}, PureMLIP.MACEWorkspace{Float32}, PureMLIP.MACEModel{Float32},
            Matrix{Float32}, Matrix{Float32}, Vector{Int}, PureMLIP.NeighborList{Float32}, PureMLIP.ThreadedChunks{Float32}
        ),
        PureMLIP.mace_energy_forces!(
            PureMLIP.MACEResult{Float32}, PureMLIP.MACEWorkspace{Float32}, PureMLIP.MACEModel{Float32},
            Matrix{Float32}, Matrix{Float32}, Vector{Int}, PureMLIP.NeighborList{Float32}, PureMLIP.ThreadedChunks{Float32}
        ),
        PureMLIP.mace_energy_forces(PureMLIP.MACEModel{Float32}, Matrix{Float32}, Matrix{Float32}, Vector{Int}),
        close(PureMLIP.ThreadedChunks{Float32}),
        new_energy_workspace32(PureMLIP.MACEModel{Float32}, Int, Int),
        PureMLIP.mace_energy!(
            PureMLIP.MACEResult{Float32}, PureMLIP.MACEEnergyWorkspace{Float32}, PureMLIP.MACEModel{Float32},
            Matrix{Float32}, Matrix{Float32}, Vector{Int}, PureMLIP.NeighborList{Float32}
        ),
        PureMLIP.Tensors.tp_edge_add!(Matrix{Float64}, PureMLIP.Tensors.ChannelwiseTP{Float64}, Matrix{Float64}, Vector{Float64}, Matrix{Float64}),
        PureMLIP.Tensors.tp_edge_pullback_add!(
            Matrix{Float64}, Vector{Float64}, Matrix{Float64}, PureMLIP.Tensors.ChannelwiseTP{Float64}, Matrix{Float64}, Matrix{Float64}, Vector{Float64}, Matrix{Float64}
        ),
        PureMLIP.Tensors.linear!(Array{Float64, 3}, PureMLIP.Tensors.E3nnLinear{Float64}, Array{Float64, 3}),
        PureMLIP.Tensors.linear_pullback!(Array{Float64, 3}, PureMLIP.Tensors.E3nnLinear{Float64}, Array{Float64, 3}),
        PureMLIP.Tensors.species_linear!(Array{Float64, 3}, PureMLIP.Tensors.SpeciesLinear{Float64}, Array{Float64, 3}, Vector{Int}),
        PureMLIP.Tensors.species_linear_pullback!(Array{Float64, 3}, PureMLIP.Tensors.SpeciesLinear{Float64}, Array{Float64, 3}, Vector{Int}),
        PureMLIP.Tensors.symmetric_contraction!(Array{Float64, 3}, PureMLIP.Tensors.SymmetricContraction{Float64}, Array{Float64, 3}, Vector{Int}, Vector{Float64}),
        PureMLIP.Tensors.symmetric_contraction_pullback!(
            Array{Float64, 3}, PureMLIP.Tensors.SymmetricContraction{Float64}, Array{Float64, 3}, Array{Float64, 3}, Vector{Int}, Vector{Float64}
        ),
        PureMLIP.Tensors.symmetric_contraction_scratch_size(PureMLIP.Tensors.SymmetricContraction{Float64}),
        PureMLIP.Tensors.contraction_matrices!(PureMLIP.Tensors.ContractionMatrices{Float64}, PureMLIP.Tensors.SymmetricContraction{Float64}, Int),
        PureMLIP.Tensors.symmetric_contraction!(
            Array{Float64, 3}, PureMLIP.Tensors.ContractionMatrices{Float64}, Array{Float64, 3}, Vector{Int}, PureMLIP.Tensors.ContractionBuffers{Float64}
        ),
        PureMLIP.Tensors.symmetric_contraction_pullback!(
            Array{Float64, 3}, PureMLIP.Tensors.ContractionMatrices{Float64}, Array{Float64, 3}, Array{Float64, 3}, Vector{Int},
            PureMLIP.Tensors.ContractionBuffers{Float64}
        ),
        PureMLIP.Tensors.tp_edge_add!(Matrix{Float32}, PureMLIP.Tensors.ChannelwiseTP{Float32}, Matrix{Float32}, Vector{Float32}, Matrix{Float32}),
        PureMLIP.Tensors.tp_edge_pullback_add!(
            Matrix{Float32}, Vector{Float32}, Matrix{Float32}, PureMLIP.Tensors.ChannelwiseTP{Float32}, Matrix{Float32}, Matrix{Float32}, Vector{Float32}, Matrix{Float32}
        ),
        PureMLIP.Tensors.linear!(Array{Float32, 3}, PureMLIP.Tensors.E3nnLinear{Float32}, Array{Float32, 3}),
        PureMLIP.Tensors.linear_pullback!(Array{Float32, 3}, PureMLIP.Tensors.E3nnLinear{Float32}, Array{Float32, 3}),
        PureMLIP.Tensors.species_linear!(Array{Float32, 3}, PureMLIP.Tensors.SpeciesLinear{Float32}, Array{Float32, 3}, Vector{Int}),
        PureMLIP.Tensors.species_linear_pullback!(Array{Float32, 3}, PureMLIP.Tensors.SpeciesLinear{Float32}, Array{Float32, 3}, Vector{Int}),
        PureMLIP.Tensors.symmetric_contraction!(Array{Float32, 3}, PureMLIP.Tensors.SymmetricContraction{Float32}, Array{Float32, 3}, Vector{Int}, Vector{Float32}),
        PureMLIP.Tensors.symmetric_contraction_pullback!(
            Array{Float32, 3}, PureMLIP.Tensors.SymmetricContraction{Float32}, Array{Float32, 3}, Array{Float32, 3}, Vector{Int}, Vector{Float32}
        ),
        PureMLIP.Tensors.symmetric_contraction_scratch_size(PureMLIP.Tensors.SymmetricContraction{Float32}),
        PureMLIP.Tensors.contraction_matrices!(PureMLIP.Tensors.ContractionMatrices{Float32}, PureMLIP.Tensors.SymmetricContraction{Float32}, Int),
        PureMLIP.Tensors.symmetric_contraction!(
            Array{Float32, 3}, PureMLIP.Tensors.ContractionMatrices{Float32}, Array{Float32, 3}, Vector{Int}, PureMLIP.Tensors.ContractionBuffers{Float32}
        ),
        PureMLIP.Tensors.symmetric_contraction_pullback!(
            Array{Float32, 3}, PureMLIP.Tensors.ContractionMatrices{Float32}, Array{Float32, 3}, Array{Float32, 3}, Vector{Int},
            PureMLIP.Tensors.ContractionBuffers{Float32}
        )
    )
end
