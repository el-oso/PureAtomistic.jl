@testitem "StrictMode: public API is type-stable" tags = [:checks] begin
    using StrictModeTest, StrictMode
    if !StrictMode.checks_enabled()
        @info "StrictMode checks disabled; enable them in test/Project.toml to run"
        @test_skip StrictMode.checks_enabled()
    else
        P = PureMLIP
        # The workspace constructor has a required keyword, so its positional signature goes through a wrapper.
        elements_workspace64(m, n, e, z) = PureMLIP.MACEWorkspace{Float64}(m, n, e; elements = z)
        test_signatures(
            [
                (P.load_mace_checkpoint, (Vector{UInt8},)),
                (P.load_mace_checkpoint, (String,)),
                (P.open_torch_archive, (Vector{UInt8},)),
                (P.unpickle, (Vector{UInt8},)),
                (P.torch_array, (P.CheckpointTensor{Float64}, Val{3})),
                (P.wigner_D, (Int, Matrix{Float64})),
                (P.real_clebsch_gordan, (Int, Int, Int)),
                (P.clebsch_gordan_complex, (Int, Int, Int, Int, Int, Int)),
                (P.spherical_harmonics!, (Vector{Float64}, Vector{Float64}, Int)),
                (P.spherical_harmonics_and_gradient!, (Vector{Float64}, Matrix{Float64}, Vector{Float64}, Int)),
                (P.e3nn_spherical_harmonics_and_gradient!, (Vector{Float64}, Matrix{Float64}, Vector{Float64}, Int)),
                (P.e3nn_wigner_3j, (Int, Int, Int)),
                (P.e3nn_spherical_harmonics!, (Vector{Float64}, Vector{Float64}, Int)),
                (P.e3nn_basis_change, (Int,)),
                (P.sh_length, (Int,)),
                (P.sh_index, (Int, Int)),
                (P.embedded_archives, (P.PickleTree,)),
                (P.entry_data, (P.TorchArchive, String)),
                (P.neighbor_list, (Matrix{Float64}, Matrix{Float64}, Float64)),
                (P.neighbor_list!, (P.NeighborList{Float64}, Matrix{Float64}, Matrix{Float64})),
                (P.try_neighbor_list!, (P.NeighborList{Float64}, Matrix{Float64}, Matrix{Float64})),
                (P.MACEModel{Float64}, (P.MACECheckpoint,)),
                (P.MACEModel{Float32}, (P.MACECheckpoint,)),
                (P.MACEResult{Float64}, (Int,)),
                (elements_workspace64, (P.MACEModel{Float64}, Int, Int, Vector{Int})),
                (P.MACEEnergyWorkspace{Float64}, (P.MACEModel{Float64}, Int, Int)),
                (P.MACEEnergyWorkspace{Float32}, (P.MACEModel{Float32}, Int, Int)),
                (
                    P.mace_energy!, (
                        P.MACEResult{Float64}, P.MACEEnergyWorkspace{Float64}, P.MACEModel{Float64},
                        Matrix{Float64}, Matrix{Float64}, Vector{Int}, P.NeighborList{Float64},
                    ),
                ),
                (
                    P.mace_energy!, (
                        P.MACEResult{Float32}, P.MACEEnergyWorkspace{Float32}, P.MACEModel{Float32},
                        Matrix{Float32}, Matrix{Float32}, Vector{Int}, P.NeighborList{Float32},
                    ),
                ),
                (
                    P.mace_energy!, (
                        P.MACEResult{Float64}, P.MACEWorkspace{Float64}, P.MACEModel{Float64},
                        Matrix{Float64}, Matrix{Float64}, Vector{Int}, P.NeighborList{Float64},
                    ),
                ),
                (
                    P.mace_energy!, (
                        P.MACEResult{Float32}, P.MACEWorkspace{Float32}, P.MACEModel{Float32},
                        Matrix{Float32}, Matrix{Float32}, Vector{Int}, P.NeighborList{Float32},
                    ),
                ),
                (
                    P.mace_energy_forces!, (
                        P.MACEResult{Float64}, P.MACEWorkspace{Float64}, P.MACEModel{Float64},
                        Matrix{Float64}, Matrix{Float64}, Vector{Int}, P.NeighborList{Float64},
                    ),
                ),
                (
                    P.mace_energy_forces!, (
                        P.MACEResult{Float32}, P.MACEWorkspace{Float32}, P.MACEModel{Float32},
                        Matrix{Float32}, Matrix{Float32}, Vector{Int}, P.NeighborList{Float32},
                    ),
                ),
                [
                    sig for S in (Float64, Float32) for f in (P.mace_energy!, P.mace_energy_forces!) for sig in (
                            (
                                f, (
                                    P.MACEResult{S}, P.MACEWorkspace{S}, P.MACEModel{S}, Matrix{S}, Matrix{S}, Vector{Int},
                                    P.NeighborList{S}, P.ThreadedChunks{S},
                                ),
                            ),
                        )
                ]...,
                (P.mace_energy_forces, (P.MACEModel{Float64}, Matrix{Float64}, Matrix{Float64}, Vector{Int})),
                (P.mace_energy_forces, (P.MACEModel{Float32}, Matrix{Float32}, Matrix{Float32}, Vector{Int})),
                (P.Model.zbl_edge_energy, (Float64, Int, Int, P.Model.ZBLParams{Float64})),
                (P.Model.zbl_edge_energy, (Float32, Int, Int, P.Model.ZBLParams{Float32})),
                [
                    sig for S in (Float64, Float32) for sig in (
                            (P.Tensors.tp_edge_add!, (Matrix{S}, P.Tensors.ChannelwiseTP{S}, Matrix{S}, Vector{S}, Matrix{S})),
                            (
                                P.Tensors.tp_edge_pullback_add!, (
                                    Matrix{S}, Vector{S}, Matrix{S}, P.Tensors.ChannelwiseTP{S},
                                    Matrix{S}, Matrix{S}, Vector{S}, Matrix{S},
                                ),
                            ),
                            (P.Tensors.linear!, (Array{S, 3}, P.Tensors.E3nnLinear{S}, Array{S, 3})),
                            (P.Tensors.linear_pullback!, (Array{S, 3}, P.Tensors.E3nnLinear{S}, Array{S, 3})),
                            (P.Tensors.species_linear!, (Array{S, 3}, P.Tensors.SpeciesLinear{S}, Array{S, 3}, Vector{Int})),
                            (P.Tensors.species_linear_pullback!, (Array{S, 3}, P.Tensors.SpeciesLinear{S}, Array{S, 3}, Vector{Int})),
                            (
                                P.Tensors.symmetric_contraction!,
                                (Array{S, 3}, P.Tensors.SymmetricContraction{S}, Array{S, 3}, Vector{Int}, Vector{S}),
                            ),
                            (
                                P.Tensors.symmetric_contraction_pullback!,
                                (Array{S, 3}, P.Tensors.SymmetricContraction{S}, Array{S, 3}, Array{S, 3}, Vector{Int}, Vector{S}),
                            ),
                            (P.Tensors.symmetric_contraction_scratch_size, (P.Tensors.SymmetricContraction{S},)),
                            (P.Tensors.contraction_matrices!, (P.Tensors.ContractionMatrices{S}, P.Tensors.SymmetricContraction{S}, Int)),
                            (
                                P.Tensors.symmetric_contraction!,
                                (Array{S, 3}, P.Tensors.ContractionMatrices{S}, Array{S, 3}, Vector{Int}, P.Tensors.ContractionBuffers{S}),
                            ),
                            (
                                P.Tensors.symmetric_contraction_pullback!,
                                (Array{S, 3}, P.Tensors.ContractionMatrices{S}, Array{S, 3}, Array{S, 3}, Vector{Int}, P.Tensors.ContractionBuffers{S}),
                            ),
                        )
                ]...,
            ]; guarantees = (:typestable,)
        )
    end
    # `:typestable` accepts a small union of isbits returns; the radial and ZBL kernels must
    # return exactly their working type, so that a Float32 model computes in Float32.
    M = PureMLIP.Model
    for S in (Float32, Float64)
        @test Base.return_types(M.zbl_edge_energy, (S, Int, Int, M.ZBLParams{S})) == [Tuple{S, S}]
        @test Base.return_types(M.radial_embedding!, (Vector{S}, Vector{S}, M.RadialEmbedding{S}, S, Int, Int)) == [Vector{S}]
        @test Base.return_types(M.density_edge, (SubArray{S, 1, Matrix{S}, Tuple{Base.Slice{Base.OneTo{Int}}, Int}, true}, Vector{S})) == [Tuple{S, S}]
        @test Base.return_types(M.normalized_silu, (S, S)) == [Tuple{S, S}]
        @test Base.return_types(
            mace_energy_forces!, (
                MACEResult{S}, MACEWorkspace{S}, MACEModel{S}, Matrix{S}, Matrix{S}, Vector{Int}, NeighborList{S},
            )
        ) == [MACEResult{S}]
        @test Base.return_types(mace_energy_forces, (MACEModel{S}, Matrix{S}, Matrix{S}, Vector{Int})) == [MACEResult{S}]
        for f in (mace_energy!, mace_energy_forces!)
            @test Base.return_types(
                f, (MACEResult{S}, MACEWorkspace{S}, MACEModel{S}, Matrix{S}, Matrix{S}, Vector{Int}, NeighborList{S}, ThreadedChunks{S})
            ) == [MACEResult{S}]
        end
        for W in (MACEWorkspace{S}, MACEEnergyWorkspace{S})
            @test Base.return_types(
                mace_energy!, (MACEResult{S}, W, MACEModel{S}, Matrix{S}, Matrix{S}, Vector{Int}, NeighborList{S})
            ) == [MACEResult{S}]
        end
        @test Base.return_types(MACEEnergyWorkspace{S}, (MACEModel{S}, Int, Int)) == [MACEEnergyWorkspace{S}]
        elements_workspace(m, n, e, z) = MACEWorkspace{S}(m, n, e; elements = z)
        @test Base.return_types(elements_workspace, (MACEModel{S}, Int, Int, Vector{Int})) == [MACEWorkspace{S}]
        chunked_workspace(m, n, e, c, z) = MACEWorkspace{S}(m, n, e; nchunks = c, elements = z)
        @test Base.return_types(chunked_workspace, (MACEModel{S}, Int, Int, Int, Vector{Int})) == [MACEWorkspace{S}]
        # The Tensors kernels return their output array, or nothing for the accumulating pullback.
        TS = PureMLIP.Tensors
        @test Base.return_types(TS.tp_edge_add!, (Matrix{S}, TS.ChannelwiseTP{S}, Matrix{S}, Vector{S}, Matrix{S})) == [Matrix{S}]
        @test Base.return_types(
            TS.tp_edge_pullback_add!,
            (Matrix{S}, Vector{S}, Matrix{S}, TS.ChannelwiseTP{S}, Matrix{S}, Matrix{S}, Vector{S}, Matrix{S}),
        ) == [Nothing]
        for f in (TS.linear!, TS.linear_pullback!)
            @test Base.return_types(f, (Array{S, 3}, TS.E3nnLinear{S}, Array{S, 3})) == [Array{S, 3}]
        end
        for f in (TS.species_linear!, TS.species_linear_pullback!)
            @test Base.return_types(f, (Array{S, 3}, TS.SpeciesLinear{S}, Array{S, 3}, Vector{Int})) == [Array{S, 3}]
        end
        @test Base.return_types(
            TS.symmetric_contraction!, (Array{S, 3}, TS.SymmetricContraction{S}, Array{S, 3}, Vector{Int}, Vector{S})
        ) == [Array{S, 3}]
        @test Base.return_types(
            TS.symmetric_contraction_pullback!,
            (Array{S, 3}, TS.SymmetricContraction{S}, Array{S, 3}, Array{S, 3}, Vector{Int}, Vector{S}),
        ) == [Array{S, 3}]
        @test Base.return_types(TS.symmetric_contraction_scratch_size, (TS.SymmetricContraction{S},)) == [Int]
        @test Base.return_types(TS.contraction_matrices!, (TS.ContractionMatrices{S}, TS.SymmetricContraction{S}, Int)) == [TS.ContractionMatrices{S}]
        @test Base.return_types(
            TS.symmetric_contraction!, (Array{S, 3}, TS.ContractionMatrices{S}, Array{S, 3}, Vector{Int}, TS.ContractionBuffers{S})
        ) == [Array{S, 3}]
        @test Base.return_types(
            TS.symmetric_contraction_pullback!,
            (Array{S, 3}, TS.ContractionMatrices{S}, Array{S, 3}, Array{S, 3}, Vector{Int}, TS.ContractionBuffers{S}),
        ) == [Array{S, 3}]
    end
end

@testitem "StrictMode: spherical harmonics are allocation-free" tags = [:checks] begin
    using StrictModeTest, StrictMode
    Y = zeros(25); dY = zeros(25, 3); v = [0.1, 0.2, 0.9]
    @noinline f!(Y, v) = PureMLIP.spherical_harmonics!(Y, v, 4)
    @noinline g!(Y, dY, v) = PureMLIP.e3nn_spherical_harmonics_and_gradient!(Y, dY, v, 4)
    f!(Y, v); g!(Y, dY, v)
    @test_noalloc f!(Y, v)
    @test_noalloc g!(Y, dY, v)
    @noinline h!(Y, dY, v) = PureMLIP.spherical_harmonics_and_gradient!(Y, dY, v, 4)
    h!(Y, dY, v)
    @test_noalloc h!(Y, dY, v)
end

@testitem "StrictMode: neighbor_list! is allocation-free" tags = [:checks] begin
    using StrictModeTest, StrictMode
    P = [0.0 1.5 0.2; 0.0 0.0 2.0; 0.0 0.0 1.0]; C = [6.0 0.0 0.0; 0.0 6.0 0.0; 0.0 0.0 6.0]
    nl = PureMLIP.neighbor_list(P, C, 4.0)
    @noinline f!(nl, P, C) = PureMLIP.neighbor_list!(nl, P, C)
    f!(nl, P, C)
    @test_noalloc f!(nl, P, C)
end

@testitem "StrictMode: try_neighbor_list! is allocation-free" tags = [:checks] begin
    using StrictModeTest, StrictMode
    P = [0.0 1.5 0.2; 0.0 0.0 2.0; 0.0 0.0 1.0]; C = [6.0 0.0 0.0; 0.0 6.0 0.0; 0.0 0.0 6.0]
    nl = PureMLIP.neighbor_list(P, C, 4.0)
    @noinline f!(nl, P, C) = PureMLIP.try_neighbor_list!(nl, P, C)
    @test f!(nl, P, C)
    @test_noalloc f!(nl, P, C)
    # The overflow path returns false without allocating either.
    Q = [0.0 1.5 5.0; 0.0 0.0 0.0; 0.0 0.0 0.0]; C2 = 2 .* C
    small = PureMLIP.neighbor_list(Q, C2, 4.0)
    @test small.n_edges < PureMLIP.neighbor_list(P, C2, 4.0).n_edges
    @test !f!(small, P, C2)
    @test_noalloc f!(small, P, C2)
end

@testitem "StrictMode: mace_energy! is allocation-free" tags = [:checks] setup = [Checkpoints] begin
    using StrictModeTest, StrictMode
    m = MACEModel(load_mace_checkpoint(Checkpoints.fetch(:mp0b3)))
    P = [0.0 2.5 1.2; 0.0 0.0 1.9; 0.0 0.0 0.3]; C = [7.0 0.0 0.0; 0.0 7.0 0.0; 0.0 0.0 7.0]; Z = [29, 29, 8]
    nl = neighbor_list(P, C, 6.0)
    @noinline f!(res, ws, m, P, C, Z, nl) = mace_energy!(res, ws, m, P, C, Z, nl)
    m32 = MACEModel{Float32}(load_mace_checkpoint(Checkpoints.fetch(:mp0b3)))
    P32, C32 = Float32.(P), Float32.(C)
    nl32 = neighbor_list(P32, C32, 6.0)
    # A chunk smaller than the edge count exercises the chunked radial MLP; four receiver chunks
    # over three atoms, one chunk empty.
    for nchunks in (1, 4)
        ws = MACEWorkspace{Float64}(m, 3, nl.n_edges; edge_chunk = 7, nchunks, elements = Z)
        res = MACEResult{Float64}(3)
        f!(res, ws, m, P, C, Z, nl)
        @test nl.n_edges > 7
        @test_noalloc f!(res, ws, m, P, C, Z, nl)
        ws32 = MACEWorkspace{Float32}(m32, 3, nl32.n_edges; edge_chunk = 7, nchunks, elements = Z)
        res32 = MACEResult{Float32}(3)
        f!(res32, ws32, m32, P32, C32, Z, nl32)
        @test_noalloc f!(res32, ws32, m32, P32, C32, Z, nl32)
    end
end

@testitem "StrictMode: mace_energy! with an energy workspace is allocation-free" tags = [:checks] setup = [Checkpoints] begin
    using StrictModeTest, StrictMode
    ck = load_mace_checkpoint(Checkpoints.fetch(:mp0b3))
    P = [0.0 2.5 1.2; 0.0 0.0 1.9; 0.0 0.0 0.3]; C = [7.0 0.0 0.0; 0.0 7.0 0.0; 0.0 0.0 7.0]; Z = [29, 29, 8]
    @noinline f!(res, ws, m, P, C, Z, nl) = mace_energy!(res, ws, m, P, C, Z, nl)
    for T in (Float64, Float32)
        m = MACEModel{T}(ck)
        PT, CT = T.(P), T.(C)
        nl = neighbor_list(PT, CT, 6.0)
        # Chunks of 7 edges and blocks of 2 receivers exercise the chunked radial MLP and the blocks.
        ws = MACEEnergyWorkspace{T}(m, 3, nl.n_edges; edge_chunk = 7, block = 2)
        res = MACEResult{T}(3)
        f!(res, ws, m, PT, CT, Z, nl)
        @test nl.n_edges > 7
        @test_noalloc f!(res, ws, m, PT, CT, Z, nl)
    end
end

@testitem "StrictMode: mace_energy_forces! is allocation-free" tags = [:checks] setup = [Checkpoints] begin
    using StrictModeTest, StrictMode
    ck = load_mace_checkpoint(Checkpoints.fetch(:mp0b3))
    P = [0.0 2.5 1.2; 0.0 0.0 1.9; 0.0 0.0 0.3]; C = [7.0 0.0 0.0; 0.0 7.0 0.0; 0.0 0.0 7.0]; Z = [29, 29, 8]
    @noinline f!(res, ws, m, P, C, Z, nl) = mace_energy_forces!(res, ws, m, P, C, Z, nl)
    for T in (Float64, Float32)
        m = MACEModel{T}(ck)
        PT, CT = T.(P), T.(C)
        nl = neighbor_list(PT, CT, 6.0)
        # A chunk smaller than the edge count exercises the chunked radial MLP and its pullback;
        # four receiver chunks over three atoms, one chunk empty.
        for nchunks in (1, 4)
            ws = MACEWorkspace{T}(m, 3, nl.n_edges; edge_chunk = 7, nchunks, elements = Z)
            res = MACEResult{T}(3)
            f!(res, ws, m, PT, CT, Z, nl)
            @test nl.n_edges > 7
            @test_noalloc f!(res, ws, m, PT, CT, Z, nl)
            # The constructor builds the contraction matrices, so the first evaluation on a new
            # workspace does not allocate either.
            fresh = MACEWorkspace{T}(m, 3, nl.n_edges; edge_chunk = 7, nchunks, elements = Z)
            @test_noalloc f!(res, fresh, m, PT, CT, Z, nl)
        end
    end
end

# Borrow report for the StrictMode maintainers: reports whether a workspace escapes
# `mace_energy_forces!`. StrictMode reports this check and does not fail on it.
@testitem "StrictMode: MACEWorkspace borrow report" tags = [:checks] setup = [LammpsReference, Checkpoints] begin
    using StrictMode
    StrictMode.register_scoped!(PureMLIP.MACEWorkspace{Float64})
    model = MACEModel{Float64}(load_mace_checkpoint(Checkpoints.fetch(:mp0b3)))
    s = first(filter(s -> s.name == "cu_vacancy", LammpsReference.structures(LammpsReference.load(:mp0b3_f64))))
    n = size(s.positions, 2)
    nl = neighbor_list(s.positions, s.cell, model.r_max)
    ws = MACEWorkspace{Float64}(model, n, nl.n_edges; elements = s.atomic_numbers)
    res = MACEResult{Float64}(n)
    StrictMode.@assert_noescape mace_energy_forces!(res, ws, model, s.positions, s.cell, s.atomic_numbers, nl)
    @test isfinite(res.energy)
end

# `:typestable` accepts a small union of isbits returns and a concrete wrong type, and a kernel that
# computes in Float64 returns a flawless Float32: only the conversion instruction shows it.
# `conversion_report` reads those instructions on the signatures that have compiled.
@testitem "StrictMode: Float32 kernels do not widen to Float64" tags = [:checks] setup = [Checkpoints] begin
    using StrictMode
    ck = load_mace_checkpoint(Checkpoints.fetch(:mp0b3))
    P = [0.0 2.5 1.2; 0.0 0.0 1.9; 0.0 0.0 0.3]; C = [7.0 0.0 0.0; 0.0 7.0 0.0; 0.0 0.0 7.0]; Z = [29, 29, 8]
    M = PureMLIP.Model
    for T in (Float32, Float64)
        m = MACEModel{T}(ck)
        PT, CT = T.(P), T.(C)
        nl = neighbor_list(PT, CT, 6.0)
        ws = MACEWorkspace{T}(m, 3, nl.n_edges; elements = Z)
        res = MACEResult{T}(3)
        mace_energy!(res, ws, m, PT, CT, Z, nl)
        mace_energy!(res, MACEEnergyWorkspace{T}(m, 3, nl.n_edges; edge_chunk = 7, block = 2), m, PT, CT, Z, nl)
        mace_energy_forces!(res, ws, m, PT, CT, Z, nl)
        mace_energy_forces(m, PT, CT, Z)
        wt = MACEWorkspace{T}(m, 3, nl.n_edges; elements = Z)
        tc = ThreadedChunks(wt)
        mace_energy!(res, wt, m, PT, CT, Z, nl, tc)
        mace_energy_forces!(res, wt, m, PT, CT, Z, nl, tc)
        close(tc)
        M.zbl_edge_energy(T(0.5), 1, 1, m.zbl)
        M.radial_embedding!(zeros(T, length(m.radial.bessel_weights)), zeros(T, length(m.radial.bessel_weights)), m.radial, T(2.0), 29, 8)
    end
    # Float32 -> Float64 conversions that are the intent of the code:
    #   neighbor_list, _check_inputs: the Float64 `r_cut` meets Float32 coordinates and radius;
    #   polynomial_cutoff, _poly_envelope: Base's integer power on a Float32 base widens inside Base.
    # Tensors and Equivariant have no intended widening.
    allowed = ("#neighbor_list#1", "_check_inputs", "polynomial_cutoff", "_poly_envelope")
    widened(mod) = StrictMode.conversion_report(mod; from = Float32, to = Float64)
    w_model = widened(M)
    @test !isempty(w_model)
    @test isempty(filter(f -> f.func ∉ allowed, w_model))
    @test isempty(widened(PureMLIP.Tensors))
    @test isempty(widened(PureMLIP.Equivariant))
end

# The workspace and the neighbor list are owned by the caller; no evaluation function may hand a
# borrow of one back, store it, or capture it in a task. The constructors return their own value,
# and `neighbor_list!` returns its argument.
@testitem "StrictMode: evaluation does not let the workspace or neighbor list escape" tags = [:checks] setup = [Checkpoints] begin
    using StrictMode
    ck = load_mace_checkpoint(Checkpoints.fetch(:mp0b3))
    P = [0.0 2.5 1.2; 0.0 0.0 1.9; 0.0 0.0 0.3]; C = [7.0 0.0 0.0; 0.0 7.0 0.0; 0.0 0.0 7.0]; Z = [29, 29, 8]
    for T in (Float32, Float64)
        StrictMode.register_scoped!(MACEWorkspace{T})
        StrictMode.register_scoped!(MACEEnergyWorkspace{T})
        StrictMode.register_scoped!(NeighborList{T})
        m = MACEModel{T}(ck)
        PT, CT = T.(P), T.(C)
        nl = neighbor_list(PT, CT, 6.0)
        ws = MACEWorkspace{T}(m, 3, nl.n_edges; elements = Z)
        res = MACEResult{T}(3)
        neighbor_list!(nl, PT, CT)
        mace_energy!(res, ws, m, PT, CT, Z, nl)
        mace_energy!(res, MACEEnergyWorkspace{T}(m, 3, nl.n_edges; edge_chunk = 7, block = 2), m, PT, CT, Z, nl)
        mace_energy_forces!(res, ws, m, PT, CT, Z, nl)
        mace_energy_forces(m, PT, CT, Z)
        wt = MACEWorkspace{T}(m, 3, nl.n_edges; elements = Z)
        tc = ThreadedChunks(wt)
        mace_energy!(res, wt, m, PT, CT, Z, nl, tc)
        mace_energy_forces!(res, wt, m, PT, CT, Z, nl, tc)
        close(tc)
    end
    found = StrictMode.resource_leak_report(PureMLIP.Model)
    @test !isempty(found)     # the constructors return their own value
    # `neighbor_list!` returns the list it filled, handing back the argument the caller already owns.
    constructors = ("neighbor_list", "#neighbor_list#1", "_", "neighbor_list!")
    @test isempty(filter(f -> f.func ∉ constructors, found))
end

# A store into `buf[Threads.threadid()]` is a data race once tasks migrate between threads. The
# scan reads each signature's own IR and does not follow a call the optimizer left out of line,
# so the sweep covers every signature the evaluation paths compiled, callees included.
@testitem "StrictMode: evaluation holds no threadid-indexed state" tags = [:checks] setup = [Checkpoints] begin
    using StrictModeTest, StrictMode
    ck = load_mace_checkpoint(Checkpoints.fetch(:mp0b3))
    P = [0.0 2.5 1.2; 0.0 0.0 1.9; 0.0 0.0 0.3]; C = [7.0 0.0 0.0; 0.0 7.0 0.0; 0.0 0.0 7.0]; Z = [29, 29, 8]
    for T in (Float32, Float64)
        m = MACEModel{T}(ck)
        PT, CT = T.(P), T.(C)
        nl = neighbor_list(PT, CT, 6.0)
        ws = MACEWorkspace{T}(m, 3, nl.n_edges; edge_chunk = 7, elements = Z)
        res = MACEResult{T}(3)
        neighbor_list!(nl, PT, CT)
        mace_energy!(res, ws, m, PT, CT, Z, nl)
        mace_energy!(res, MACEEnergyWorkspace{T}(m, 3, nl.n_edges; edge_chunk = 7, block = 2), m, PT, CT, Z, nl)
        mace_energy_forces!(res, ws, m, PT, CT, Z, nl)
        mace_energy_forces(m, PT, CT, Z)
        wt = MACEWorkspace{T}(m, 3, nl.n_edges; elements = Z)
        tc = ThreadedChunks(wt)
        mace_energy!(res, wt, m, PT, CT, Z, nl, tc)
        mace_energy_forces!(res, wt, m, PT, CT, Z, nl, tc)
        close(tc)
    end
    for M in (PureMLIP.Model, PureMLIP.Tensors, PureMLIP.Equivariant)
        swept = test_compiled(M; guarantees = (:no_threadid_state,))
        @test !isempty(swept)
    end
end

# `:concurrency_safe` reads each signature's IR for a store into argument 1, the slot that holds the
# plan or workspace shared between tasks. A `:fail` is a write the scan read; an `:info` is a call it
# could not resolve, which it declines to claim either way. The guarantee is not in the `:all` policy
# set, so the sweep names it.
@testitem "StrictMode: evaluation is concurrency-safe" tags = [:checks] setup = [Checkpoints] begin
    using StrictMode
    ck = load_mace_checkpoint(Checkpoints.fetch(:mp0b3))
    P = [0.0 2.5 1.2; 0.0 0.0 1.9; 0.0 0.0 0.3]; C = [7.0 0.0 0.0; 0.0 7.0 0.0; 0.0 0.0 7.0]; Z = [29, 29, 8]
    for T in (Float32, Float64)
        m = MACEModel{T}(ck)
        PT, CT = T.(P), T.(C)
        nl = neighbor_list(PT, CT, 6.0)
        ws = MACEWorkspace{T}(m, 3, nl.n_edges; edge_chunk = 7, elements = Z)
        res = MACEResult{T}(3)
        neighbor_list!(nl, PT, CT)
        mace_energy!(res, ws, m, PT, CT, Z, nl)
        mace_energy!(res, MACEEnergyWorkspace{T}(m, 3, nl.n_edges; edge_chunk = 7, block = 2), m, PT, CT, Z, nl)
        mace_energy_forces!(res, ws, m, PT, CT, Z, nl)
        mace_energy_forces(m, PT, CT, Z)
        wt = MACEWorkspace{T}(m, 3, nl.n_edges; elements = Z)
        tc = ThreadedChunks(wt)
        mace_energy!(res, wt, m, PT, CT, Z, nl, tc)
        mace_energy_forces!(res, wt, m, PT, CT, Z, nl, tc)
        close(tc)
    end
    for M in (PureMLIP.Model, PureMLIP.Tensors, PureMLIP.Equivariant)
        found = audit(M; sweep = true, guarantees = (:concurrency_safe,))
        scanned = filter(f -> f.guarantee === :concurrency_safe, found)
        @test !isempty(scanned)
        @test isempty(filter(f -> f.status === :fail, found))
    end
end

# A union return is not concrete, so a caller cannot resolve the callee statically.
@testitem "StrictMode: worker-pool and CRC table helpers return concrete types" tags = [:checks] begin
    C, M = PureMLIP.Checkpoint, PureMLIP.Model
    @test Base.return_types(C.crc32_table, ()) == [NTuple{256, UInt32}]
    @test C.CRC32_TABLE == C.crc32_table()
    for S in (Float32, Float64)
        pool = M._WorkerPool{M._ChunkJob{S, M.MACEWorkspace{S}}}
        @test Base.return_types(M._replace_failed_workers!, (pool,)) == [Nothing]
        @test Base.return_types(M._first_failed_worker, (pool,)) == [Int]
    end
end
