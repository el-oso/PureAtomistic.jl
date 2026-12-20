# Evaluation of a MACEModel on a periodic structure. Node features are `(C, K, n)` arrays
# (channel, e3nn component, atom), as the layers expect.

"""
    MACEResult{T}(n_atoms)

Outputs of one evaluation: `energy` (eV), `node_energies` (eV per atom, `E0` included),
`forces` (`3 × n_atoms`, eV/Å), `virial` and `stress` (`3 × 3`).
"""
mutable struct MACEResult{T}
    energy::T
    node_energies::Vector{T}
    forces::Matrix{T}
    virial::Matrix{T}
    stress::Matrix{T}
    function MACEResult{T}(n_atoms::Integer) where {T}
        n_atoms >= 0 || throw(ArgumentError(lazy"model: the number of atoms must not be negative, got $n_atoms"))
        n = Int(n_atoms)
        return new{T}(zero(T), zeros(T, n), zeros(T, 3, n), zeros(T, 3, 3), zeros(T, 3, 3))
    end
end

# The buffers of one receiver chunk of a MACEWorkspace. A chunk writes only these buffers and the
# per-node and per-edge entries of its own receivers and their edges; it reads the sender features
# of any atom.
struct ChunkBuffers{T}
    # per edge of an edge chunk, recomputed from the edge vectors and lengths in each pass over it
    Y::Matrix{T}             # 16 × edge_chunk, e3nn spherical harmonics
    feats::Matrix{T}         # n_basis × edge_chunk, radial features
    dfeats::Matrix{T}        # n_basis × edge_chunk, their derivatives with respect to the length
    tpw::Matrix{T}           # W × edge_chunk, radial-MLP outputs
    tpw3::Array{T, 3}        # C × W/C × edge_chunk, the same memory as tpw
    pre::Array{T, 3}         # hidden × edge_chunk × 3
    act::Array{T, 3}
    dtpw::Matrix{T}          # W × edge_chunk, ∂E/∂tpw
    dtpw3::Array{T, 3}       # the same memory as dtpw
    mlp_scratch::Array{T, 3} # hidden × edge_chunk × 2
    dfeats_chunk::Matrix{T}  # n_basis × edge_chunk, ∂E/∂feats through the radial MLP
    # per edge, reused: ∂E/∂Y of one edge and the gradient of its harmonics
    dYe::Vector{T}
    dYdr::Matrix{T}          # 16 × 3, ∂Y/∂r
    # Per node of one block. M and dM share memory (pool `messages`: M[1], M[2] in the forward
    # pass, then dM[2], dM[1]), and so do L0 and dL0 (pool `block`: L0 is read only by skip[1] of
    # its block, then dL0).
    M::NTuple{2, Array{T, 3}}        # summed messages
    dM::NTuple{2, Array{T, 3}}
    L0::Array{T, 3}                  # interaction 0 linear output, density-normalized
    dL0::Array{T, 3}
    # ∂E/∂x[2] from the edges of this chunk, per sender atom
    dx::Array{T, 3}
    scratch::Vector{T}               # symmetric contraction of one atom
    gemm::ContractionBuffers{T}      # symmetric contraction as matrix products, one group of atoms
    function ChunkBuffers{T}(model::MACEModel, chunk::Int, nblock::Int, dx::Array{T, 3}, cms::NTuple{2, ContractionMatrices{T}}) where {T}
        C = model.C
        nb = length(model.radial.bessel_weights)
        W = max(size(model.mlp[1].W[4], 2), size(model.mlp[2].W[4], 2))
        H = max(size(model.mlp[1].W[1], 2), size(model.mlp[2].W[1], 2))
        tpw = zeros(T, W, chunk)
        dtpw = zeros(T, W, chunk)
        messages(k) = (C, model.conv[k].K_out, nblock)
        lin0 = (model.linear[1].C_out, model.linear[1].K_out, nblock)
        ((M0,), (M1,), (dM1,), (dM0,)) = _pool(T, ((messages(1),), (messages(2),), (messages(2),), (messages(1),)))
        ((L0,), (dL0,)) = _pool(T, ((lin0,), (lin0,)))
        scratch = zeros(T, max(symmetric_contraction_scratch_size(model.product[1]), symmetric_contraction_scratch_size(model.product[2])))
        return new{T}(
            zeros(T, 16, chunk), zeros(T, nb, chunk), zeros(T, nb, chunk),
            tpw, reshape(tpw, C, W ÷ C, chunk), zeros(T, H, chunk, 3), zeros(T, H, chunk, 3),
            dtpw, reshape(dtpw, C, W ÷ C, chunk), zeros(T, H, chunk, 2), zeros(T, nb, chunk),
            zeros(T, 16), zeros(T, 16, 3),
            (M0, M1), (dM0, dM1), L0, dL0, dx, scratch, ContractionBuffers{T}(cms...),
        )
    end
end

# One evaluation as the receiver-chunk workers of its workspace `ws` see it (`_chunk!`).
struct _ChunkJob{T, W}
    res::MACEResult{T}
    ws::W
    model::MACEModel{T}
    nl::NeighborList{T}
end

"""
    MACEWorkspace{T}(model, n_atoms, n_edges; elements, nchunks = 1, edge_chunk, block = 256)

The buffers of an evaluation of `model` on up to `n_atoms` atoms and `n_edges` directed edges.
Per edge it holds the edge vector, its length and the energy gradient with respect to the edge
vector; the spherical harmonics, the radial features and the radial-MLP outputs (the
tensor-product weights) are recomputed from them `edge_chunk` edges at a time. Each receiver chunk
(below) holds its own buffers of `edge_chunk` edges, so `edge_chunk` defaults to 4096 with one
chunk and to 1024 with several. For MACE-MPA-0 on 500 atoms, one chunk and one thread,
`mace_energy_forces!` takes 1.4 to 2.6 % less time with 1024 edges at a time than with 4096
(OpenBLAS and PureBLAS, Float64 and Float32; `bench/results/ab_edge_chunk_1024_*`).

The atoms of an evaluation are split into `nchunks` receiver chunks: contiguous ranges of
nearly equal size, chunk `c` of `n` atoms being `div((c - 1)n, nchunks) + 1 : div(cn, nchunks)`.
Each chunk has its own buffers, so no buffer is written by two chunks: the edge-chunk buffers
above, the block buffers below, the symmetric-contraction scratch, and the derivative with
respect to the sender features of the second interaction, which the edges of a chunk add to at
arbitrary senders. Within a chunk, the summed messages of each interaction run on `block`
receivers at a time, in buffers of `min(block, cld(n_atoms, nchunks))` atoms; so does the
per-atom linear layer of the first interaction, while that of the second interaction writes a
per-atom buffer that the backward pass reads. Each further chunk adds its edge-chunk and block
buffers and one per-atom array of the sender-derivative size; with `nchunks = 1` there is one
set. The results for different `nchunks` agree up to rounding, and are the same for a given
`nchunks`. With a [`ThreadedChunks`](@ref) of the workspace the chunks run in parallel.

The first product block (forward and pullback) and the pullback of the second run as matrix
products over groups of up to 64 atoms of one species, with dense matrices per element
([`PureMLIP.Tensors.ContractionMatrices`](@ref)): for MACE-MPA-0 22.6 MB per element in Float64
and 11.3 MB in Float32. `elements` is required: the atomic numbers (repeats allowed) of the
elements the workspace can evaluate. The workspace holds matrices only for these elements, built
by the constructor, and an evaluation on an atom of any other element throws. Each receiver chunk
holds the buffers of one group (14.2 MB in Float64 for MACE-MPA-0).

The workspace also holds the energy derivatives of the backward pass of
[`mace_energy_forces!`](@ref). The evaluation functions require `T` to be the element type of
the model. Apart from the contraction matrices of `elements`, which need `T` to be the element
type of the model, the constructor reads only sizes from `model`: with `elements = ()`, `T` may
also be a number type the layers accept, such as a dual number.
"""
struct MACEWorkspace{T}
    n_atoms::Int
    n_edges::Int
    edge_chunk::Int
    block::Int
    species::Vector{Int}
    # per edge
    r::Matrix{T}             # 3 × E, edge vectors
    d::Vector{T}             # edge lengths
    dEdr::Matrix{T}          # 3 × E, ∂E/∂r per edge, accumulated by the backward pass
    # the buffers of each receiver chunk
    chunks::Vector{ChunkBuffers{T}}
    # the matrices of the two product blocks per species; the second holds no forward matrices
    contraction::NTuple{2, ContractionMatrices{T}}
    # Per node. The fields marked with a pool share memory with the other members of that pool; the
    # constructor lists the order in which each pool's members are used.
    h0::Array{T, 3}                  # pool `small`
    x::NTuple{2, Array{T, 3}}        # linear_up outputs
    density::Matrix{T}               # n × 2
    X1::Array{T, 3}                  # interaction 0 output (after skip_tp)
    X2::Array{T, 3}                  # interaction 1 linear output, density-normalized
    B::NTuple{2, Array{T, 3}}        # symmetric-contraction outputs; pool `small`
    h1::Array{T, 3}                  # pool `small`
    sc::Array{T, 3}                  # pool `small`
    h2::Array{T, 3}                  # pool `small`
    gpre::Array{T, 3}                # nonlinear readout, before the activation
    g::Array{T, 3}                   # and after it
    e1::Array{T, 3}
    e2::Array{T, 3}
    pair::Vector{T}
    # per node, derivatives
    de1::Array{T, 3}
    de2::Array{T, 3}
    dg::Array{T, 3}
    dh2::Array{T, 3}                 # pool `small`
    dh1::Array{T, 3}                 # pool `small`
    dh1_part::Array{T, 3}            # one contribution to dh1 before it is added; pool `small`
    dB::NTuple{2, Array{T, 3}}       # pool `small`
    dX1::Array{T, 3}                 # pool `mid`
    dX2::Array{T, 3}                 # pool `mid`
    dx0::Array{T, 3}                 # ∂E/∂x[1], never written; pool `dx`
    ddensity::Matrix{T}              # n × 2
    # The copy of the atomic numbers that the workers of a `ThreadedChunks` evaluation read, one per
    # atom.
    numbers::Vector{Int}
    function MACEWorkspace{T}(
            model::MACEModel, n_atoms::Integer, n_edges::Integer;
            elements, nchunks::Integer = 1, edge_chunk::Integer = nchunks == 1 ? 4096 : 1024, block::Integer = 256
        ) where {T}
        n, E, chunk, nblock = _workspace_sizes(n_atoms, n_edges, edge_chunk, block, nchunks)
        C = model.C
        node(lin::E3nnLinear) = zeros(T, lin.C_out, lin.K_out, n)
        dims(lin::E3nnLinear) = (lin.C_out, lin.K_out, n)
        products(k) = (C, n_outputs(model.product[k]), n)
        # Pools of buffers whose lifetimes do not overlap, in the order of use in
        # `mace_energy_forces!`. Each pool is given as groups: the members of a group lie side by
        # side, and every group is dead before the next one is written.
        # - mid: dX2, dX1.
        # - small: h0, h1, B[1], B[2], sc and h2 (forward only; the backward reads none of them),
        #   then dh2, dh1, dh1_part, dB[1] and dB[2].
        # - dx: ∂E/∂x[2] of the first chunk, then dx0, which interaction 0 passes with
        #   `need_dx = false`, so it is neither read nor written; it holds no memory of its own.
        ((dX2,), (dX1,)) = _pool(T, ((dims(model.linear[2]),), ((C, model.skip[1].K, n),)))
        ((h0, h1, B0, B1, sc, h2), (dh2, dh1, dh1_part, dB0, dB1)) = _pool(
            T, (
                ((C, 1, n), dims(model.product_linear[1]), products(1), products(2), (C, model.skip[2].K, n), dims(model.product_linear[2])),
                (dims(model.product_linear[2]), dims(model.product_linear[1]), dims(model.product_linear[1]), products(1), products(2)),
            )
        )
        ((dx1,), (dx0,)) = _pool(T, ((dims(model.up[2]),), (dims(model.up[1]),)))
        species = [_species_index(model, z) for z in elements]
        contraction = (
            ContractionMatrices{T}(model.product[1], species), ContractionMatrices{T}(model.product[2], species; forward = false),
        )
        chunks = ChunkBuffers{T}[
            ChunkBuffers{T}(model, chunk, nblock, c == 1 ? dx1 : zeros(T, dims(model.up[2])), contraction) for c in 1:nchunks
        ]
        ws = new{T}(
            n, E, chunk, Int(block), zeros(Int, n),
            zeros(T, 3, E), zeros(T, E), zeros(T, 3, E),
            chunks, contraction,
            h0, (node(model.up[1]), node(model.up[2])), zeros(T, n, 2),
            zeros(T, C, model.skip[1].K, n), node(model.linear[2]),
            (B0, B1), h1, sc, h2,
            node(model.readout1[1]), node(model.readout1[1]), node(model.readout0), node(model.readout1[2]), zeros(T, n),
            node(model.readout0), node(model.readout1[2]), node(model.readout1[1]), dh2,
            dh1, dh1_part, (dB0, dB1),
            dX1, dX2, dx0, zeros(T, n, 2),
            zeros(Int, n),
        )
        for s in species
            _contraction_matrices!(ws, model, s)
        end
        return ws
    end
end

# The atoms of receiver chunk `c` of `nchunks` over `n` atoms.
_chunk_atoms(n::Int, nchunks::Int, c::Int) = (div((c - 1) * n, nchunks) + 1):div(c * n, nchunks)

# The atoms, edges, edge chunk and block size of a workspace, checked: atoms and edges must not be
# negative; the edge chunk, the block and the number of receiver chunks must be positive. The edge
# chunk holds at most every edge (and at least one), the block at most every atom of one receiver
# chunk.
function _workspace_sizes(n_atoms::Integer, n_edges::Integer, edge_chunk::Integer, block::Integer, nchunks::Integer = 1)
    (n_atoms >= 0 && n_edges >= 0) ||
        throw(ArgumentError(lazy"model: workspace sizes must not be negative, got $n_atoms atoms and $n_edges edges"))
    edge_chunk > 0 || throw(ArgumentError(lazy"model: the edge chunk must be positive, got $edge_chunk"))
    block > 0 || throw(ArgumentError(lazy"model: the receiver block must be positive, got $block"))
    nchunks > 0 || throw(ArgumentError(lazy"model: the number of receiver chunks must be positive, got $nchunks"))
    n, E = Int(n_atoms), Int(n_edges)
    return n, E, min(Int(edge_chunk), max(E, 1)), min(Int(block), cld(n, Int(nchunks)))
end

# Zero-filled arrays over one block of memory, given as groups of sizes: the arrays of a group lie
# side by side from the block's first element, and the groups overlap each other. `Base.wrap`
# makes each an `Array` over the block, so every member keeps the type `Array{T, 3}` of a
# separately allocated buffer. `Base.wrap` is documented in Base but not declared public.
function _pool(::Type{T}, groups::Tuple{Vararg{Tuple{Vararg{NTuple{3, Int}}}}}) where {T}
    mem = Memory{T}(undef, maximum(map(g -> sum(map(prod, g); init = 0), groups); init = 0))
    fill!(mem, zero(T))
    at(offset, dims) = Base.wrap(Array, iszero(offset) || iszero(prod(dims)) ? memoryref(mem) : memoryref(mem, offset + 1), dims)
    function place(g)
        len = map(prod, g)
        return map(at, map(-, accumulate(+, len; init = 0), len), g)
    end
    return map(place, groups)
end

"""
    MACEEnergyWorkspace{T}(model, n_atoms, n_edges; edge_chunk = 4096, block = 256)

The buffers of [`mace_energy!`](@ref) on up to `n_atoms` atoms and `n_edges` directed edges,
without forces: it holds no derivative and nothing kept for a backward pass, so it is smaller
than a [`MACEWorkspace`](@ref) of the same sizes. For MACE-MPA-0 in Float64 at the default
`edge_chunk` and `block` it is about six times smaller at 10,976 atoms and about two times at 256
atoms, where buffers whose size does not depend on the atom count dominate. Per edge it holds
the edge vector and its length; the spherical harmonics, the radial features and the radial-MLP outputs are
recomputed from them `edge_chunk` edges at a time. Per atom it holds the sender features of both
interactions, the skip connection of the second interaction and the linear readout; every other
per-atom layer runs on `block` receivers at a time, in buffers of `min(block, n_atoms)` atoms.
`mace_energy!` with this workspace fills `res.energy` and `res.node_energies` and leaves the
forces, virial and stress of `res` as they were.
"""
struct MACEEnergyWorkspace{T}
    n_atoms::Int
    n_edges::Int
    edge_chunk::Int
    block::Int
    species::Vector{Int}
    # per edge
    r::Matrix{T}             # 3 × E, edge vectors
    d::Vector{T}             # edge lengths
    # per edge chunk, recomputed from r and d
    Y::Matrix{T}             # 16 × edge_chunk, e3nn spherical harmonics
    feats::Matrix{T}         # n_basis × edge_chunk, radial features
    tpw::Matrix{T}           # W × edge_chunk, radial-MLP outputs
    tpw3::Array{T, 3}        # C × W/C × edge_chunk, the same memory as tpw
    act::Array{T, 3}         # hidden × edge_chunk × 2, radial-MLP activations
    # per node
    x::NTuple{2, Array{T, 3}}        # linear_up outputs, the sender features of each interaction
    sc::Array{T, 3}                  # skip connection of interaction 1
    e1::Array{T, 3}                  # linear readout
    # Per block of `min(block, n_atoms)` nodes. The arrays from h0 to e2 share memory (pool `block`).
    density::Vector{T}
    pair::Vector{T}
    h0::Array{T, 3}
    M::NTuple{2, Array{T, 3}}        # summed messages
    L0::Array{T, 3}                  # interaction 0 linear output, density-normalized
    X1::Array{T, 3}                  # interaction 0 output (after skip_tp)
    X2::Array{T, 3}                  # interaction 1 linear output, density-normalized
    B::NTuple{2, Array{T, 3}}        # symmetric-contraction outputs
    h1::Array{T, 3}
    h2::Array{T, 3}
    g::Array{T, 3}                   # nonlinear readout, before and after the activation
    e2::Array{T, 3}
    scratch::Vector{T}
    function MACEEnergyWorkspace{T}(
            model::MACEModel, n_atoms::Integer, n_edges::Integer; edge_chunk::Integer = 4096, block::Integer = 256
        ) where {T}
        n, E, chunk, nblock = _workspace_sizes(n_atoms, n_edges, edge_chunk, block)
        C = model.C
        nb = length(model.radial.bessel_weights)
        W = max(size(model.mlp[1].W[4], 2), size(model.mlp[2].W[4], 2))
        H = max(size(model.mlp[1].W[1], 2), size(model.mlp[2].W[1], 2))
        tpw = zeros(T, W, chunk)
        node(lin::E3nnLinear) = zeros(T, lin.C_out, lin.K_out, n)
        dims(lin::E3nnLinear) = (lin.C_out, lin.K_out, nblock)
        products(k) = (C, n_outputs(model.product[k]), nblock)
        scratch = zeros(T, max(symmetric_contraction_scratch_size(model.product[1]), symmetric_contraction_scratch_size(model.product[2])))
        # Pool `block`, in the order of use: h0 (embedding, before interaction 0), then the chain
        # of interaction 0, then that of interaction 1.
        ((h0,), (M0, L0, X1, B0, h1), (M1, X2, B1, h2, g, e2)) = _pool(
            T, (
                ((C, 1, nblock),),
                ((C, model.conv[1].K_out, nblock), dims(model.linear[1]), (C, model.skip[1].K, nblock), products(1), dims(model.product_linear[1])),
                (
                    (C, model.conv[2].K_out, nblock), dims(model.linear[2]), products(2), dims(model.product_linear[2]),
                    dims(model.readout1[1]), dims(model.readout1[2]),
                ),
            )
        )
        return new{T}(
            n, E, chunk, Int(block), zeros(Int, n),
            zeros(T, 3, E), zeros(T, E),
            zeros(T, 16, chunk), zeros(T, nb, chunk), tpw, reshape(tpw, C, W ÷ C, chunk), zeros(T, H, chunk, 2),
            (node(model.up[1]), node(model.up[2])), zeros(T, C, model.skip[2].K, n), node(model.readout0),
            zeros(T, nblock), zeros(T, nblock), h0, (M0, M1), L0, X1, X2, (B0, B1), h1, h2, g, e2, scratch,
        )
    end
end

const _Workspace{T} = Union{MACEWorkspace{T}, MACEEnergyWorkspace{T}}

# Out of line: the cutoff comparison widens a Float32 model radius to the Float64 `r_cut`, and a
# conversion inlined into `mace_energy!` would hide behind it from the precision check.
@noinline function _check_inputs(res::MACEResult, ws::_Workspace, model::MACEModel, positions, cell, atomic_numbers, nl::NeighborList)
    Base.require_one_based_indexing(positions, cell, atomic_numbers)
    n, m = nl.n_atoms, nl.n_edges
    size(positions) == (3, n) ||
        throw(DimensionMismatch(lazy"model: positions have size $(size(positions)), the neighbor list has $n atoms"))
    size(cell) == (3, 3) || throw(DimensionMismatch(lazy"model: the cell has size $(size(cell)), expected (3, 3)"))
    length(atomic_numbers) == n ||
        throw(DimensionMismatch(lazy"model: $(length(atomic_numbers)) atomic numbers for $n atoms"))
    length(res.node_energies) == n ||
        throw(DimensionMismatch(lazy"model: the result holds $(length(res.node_energies)) atoms, the neighbor list has $n"))
    rc, rm = nl.r_cut, model.r_max
    rc >= rm || throw(ArgumentError(lazy"model: the neighbor list cutoff $rc is below r_max $rm"))
    ws.n_atoms >= n || throw(ArgumentError(lazy"model: the workspace holds $(ws.n_atoms) atoms, the neighbor list has $n"))
    ws.n_edges >= m || throw(ArgumentError(lazy"model: the workspace holds $(ws.n_edges) edges, the neighbor list has $m"))
    _check_receivers(nl)
    return nothing
end

# Edge vectors and lengths of every edge.
function _edges!(ws::_Workspace{T}, positions, cell, nl::NeighborList) where {T}
    for e in 1:nl.n_edges
        s, r = nl.senders[e], nl.receivers[e]
        n1, n2, n3 = nl.shifts[1, e], nl.shifts[2, e], nl.shifts[3, e]
        for a in 1:3
            ws.r[a, e] = positions[a, r] - positions[a, s] + (cell[a, 1] * n1 + cell[a, 2] * n2 + cell[a, 3] * n3)
        end
        ws.d[e] = sqrt(ws.r[1, e]^2 + ws.r[2, e]^2 + ws.r[3, e]^2)
    end
    return nothing
end

# The holders of the edge-chunk buffers: a receiver chunk of a MACEWorkspace, or a
# MACEEnergyWorkspace, which has one set.
const _EdgeBuffers{T} = Union{ChunkBuffers{T}, MACEEnergyWorkspace{T}}

# Radial features of edges `start:stop` of lengths `d`, in columns `1:stop-start+1` of
# `buf.feats`, and with a receiver chunk their length derivatives in the same columns of
# `buf.dfeats`. The helpers below return `nothing`, not a view of the workspace, so no borrow of
# it leaves them.
function _chunk_radial!(
        buf::_EdgeBuffers{T}, d::AbstractVector{T}, model::MACEModel, atomic_numbers, nl::NeighborList, start::Int, stop::Int
    ) where {T}
    for e in start:stop
        s, r = nl.senders[e], nl.receivers[e]
        j = e - start + 1
        _radial_column!(buf, model.radial, j, d[e], Int(atomic_numbers[s]), Int(atomic_numbers[r]))
    end
    return nothing
end

function _radial_column!(buf::ChunkBuffers{T}, emb::RadialEmbedding, j::Int, d::T, Zu::Int, Zv::Int) where {T}
    radial_embedding!(view(buf.feats, :, j), view(buf.dfeats, :, j), emb, d, Zu, Zv)
    return nothing
end
function _radial_column!(buf::MACEEnergyWorkspace{T}, emb::RadialEmbedding, j::Int, d::T, Zu::Int, Zv::Int) where {T}
    radial_embedding!(view(buf.feats, :, j), nothing, emb, d, Zu, Zv)
    return nothing
end

# The radial-MLP outputs of the first `nb` columns of `buf.feats` into `buf.tpw`; a receiver
# chunk also keeps the logistic and activations its pullback reads.
function _chunk_mlp!(buf::ChunkBuffers, mlp::RadialMLP, W::Int, nb::Int)
    radial_mlp!(view(buf.tpw, 1:W, 1:nb), view(buf.pre, :, 1:nb, :), view(buf.act, :, 1:nb, :), mlp, view(buf.feats, :, 1:nb))
    return nothing
end
function _chunk_mlp!(buf::MACEEnergyWorkspace, mlp::RadialMLP, W::Int, nb::Int)
    radial_mlp!(view(buf.tpw, 1:W, 1:nb), view(buf.act, :, 1:nb, :), mlp, view(buf.feats, :, 1:nb))
    return nothing
end

# Messages of interaction `k` summed at the receivers `atoms`, and the density of each of them,
# from the edges `edges`, which must be the edges whose receiver is in `atoms`. Node `i` of `M` and
# `density` is the receiver `first(atoms) + i - 1`. The harmonics and radial features are
# recomputed in the edge-chunk buffers of `buf`, per chunk of at most `ws.edge_chunk` of these
# edges, from `ws.r` and `ws.d`.
function _messages!(
        M::AbstractArray{T, 3}, density::AbstractVector{T}, buf::_EdgeBuffers{T}, ws::_Workspace{T}, model::MACEModel, k::Int,
        x::AbstractArray{T, 3}, atomic_numbers, nl::NeighborList,
        atoms::UnitRange{Int} = 1:nl.n_atoms, edges::UnitRange{Int} = 1:nl.n_edges
    ) where {T}
    fill!(M, zero(T))
    fill!(density, zero(T))
    mlp, tp = model.mlp[k], model.conv[k]
    W = size(mlp.W[4], 2)
    P = length(tp.paths)
    offset = first(atoms) - 1
    for start in first(edges):ws.edge_chunk:last(edges)
        stop = min(start + ws.edge_chunk - 1, last(edges))
        nb = stop - start + 1
        _chunk_radial!(buf, ws.d, model, atomic_numbers, nl, start, stop)
        _chunk_mlp!(buf, mlp, W, nb)
        for e in start:stop
            s, r = nl.senders[e], nl.receivers[e] - offset
            j = e - start + 1
            Y = view(buf.Y, :, j)
            e3nn_spherical_harmonics!(Y, view(ws.r, :, e), 3)
            tp_edge_add!(view(M, :, :, r), tp, view(x, :, :, s), Y, view(buf.tpw3, :, 1:P, j))
            density[r] += density_edge(view(buf.feats, :, j), model.density[k])[1]
        end
    end
    return nothing
end

# The divisor of the summed messages of a node with density ρ; the forward pass and its pullback
# both use it.
_density_norm(ρ) = ρ + one(ρ)

# L = linear(M) / (density + 1), per node.
function _normalized_linear!(L::AbstractArray{T, 3}, lin::E3nnLinear, M::AbstractArray{T, 3}, density::AbstractVector{T}) where {T}
    linear!(L, lin, M)
    for i in axes(L, 3)
        q = _density_norm(density[i])
        for c in axes(L, 2), u in axes(L, 1)
            L[u, c, i] /= q
        end
    end
    return L
end

# The model's species index of the element with atomic number `z`.
function _species_index(model::MACEModel, z::Integer)
    s = 0 <= z < length(model.species) ? model.species[z + 1] : 0
    s > 0 || throw(ArgumentError(lazy"model: element $z is not in the model's element table"))
    return s
end

# The model's species index of each atom, into `species`.
function _species!(species::AbstractVector{Int}, model::MACEModel, atomic_numbers)
    for (i, z) in zip(eachindex(species), atomic_numbers)
        species[i] = _species_index(model, z)
    end
    return species
end

# Fills the contraction matrices of species `s` in `ws`, unless they are filled already.
function _contraction_matrices!(ws::MACEWorkspace{T}, model::MACEModel{T}, s::Int) where {T}
    contraction_matrices!(ws.contraction[1], model.product[1], s)
    contraction_matrices!(ws.contraction[2], model.product[2], s)
    return nothing
end

# Every atom's species has its contraction matrices in `ws`.
function _check_contraction_matrices(ws::MACEWorkspace, species::AbstractVector{Int}, atomic_numbers)
    for (s, z) in zip(species, atomic_numbers)
        ws.contraction[2].built[s] ||
            throw(ArgumentError(lazy"model: the workspace holds no contraction matrices for element $z; pass it in `elements` to the constructor"))
    end
    return nothing
end

# The energy of an atom of species `s` from its pair term and its two readouts.
_node_energy(model::MACEModel, s::Int, pair, e1, e2) = model.e0[s] + (model.scale * ((pair + e1) + e2) + model.shift)

"""
    ThreadedChunks(ws::MACEWorkspace)

Workers that run the receiver chunks of `ws` in parallel. Passed as the last argument of
[`mace_energy!`](@ref) or [`mace_energy_forces!`](@ref) with `ws`, it runs chunks 1 to
`nchunks - 1` on its workers and the last chunk on the calling task. The chunks write disjoint
parts of the workspace and of the result, and every sum over chunks is taken in chunk order on
one task, so the results are the same bits as without `ThreadedChunks` for the same workspace.
An evaluation runs in phases, each started after every chunk has finished the one before:
interaction 0 and product 0; interaction 1 and the readouts, after which the energy is summed;
and for `mace_energy_forces!` the pullback of interaction 1, in which each chunk adds to its own
derivative with respect to the sender features, and the pullback of interaction 0, in which each
chunk first sums those derivatives at its own atoms in chunk order. The forces and the virial are
then summed over the edges on the calling task. The neighbor list must have the element type of
the model. One evaluation runs at a time: a threaded phase that starts while another runs, or
`close` during one, throws an `ArgumentError` instead of mixing up the answers of the workers.

The constructor starts the `nchunks - 1` workers and allocates them; evaluations hand the workers
their phases through mutexes and condition variables of the operating system and allocate
nothing. An idle worker sleeps in the operating system and uses no CPU, but it keeps its thread:
no other Julia task runs on that thread until the workers stop. So every worker needs a thread
of Julia's default thread pool of its own, apart from the calling thread when that is in the
default pool and apart from the threads that the workers of other `ThreadedChunks` keep; the
constructor throws an `ArgumentError` stating these counts when there are too few. Under
`julia -t 4,0`, for example, a workspace of up to four chunks gets workers when no other
`ThreadedChunks` holds a thread. A workspace with `nchunks = 1` needs no workers.
`ThreadedChunks` needs POSIX threads (Linux, macOS).

`close(tc)` stops the workers and destroys their operating-system objects; so does the finalizer
once `tc` is no longer reachable. A worker whose chunk throws ends: the evaluation rethrows its
error (as a `TaskFailedException`) once every chunk has finished, and stops the other workers.
A closed `ThreadedChunks`, or one that lost a worker, throws an `ArgumentError` on every later
evaluation; construct a new `ThreadedChunks(ws)` to go on. An error in the chunk of the calling
task is rethrown as it is and leaves the workers running. The workers keep a reference to the
result, model and neighbor list of the last evaluation until the next one or `close`.

Each task runs its matrix products through the BLAS library on its own thread, so a multithreaded
BLAS should be limited to one thread (`BLAS.set_num_threads(1)` with OpenBLAS). A BLAS that keeps
scratch per task (PureBLAS) allocates it in each worker once; the workers keep it from one
evaluation to the next.
"""
struct ThreadedChunks{T}
    ws::MACEWorkspace{T}
    workers::ChunkWorkers{_ChunkJob{T, MACEWorkspace{T}}}
end

ThreadedChunks(ws::MACEWorkspace{T}) where {T} =
    ThreadedChunks{T}(ws, ChunkWorkers{_ChunkJob{T, MACEWorkspace{T}}}(length(ws.chunks)))

"""
    close(tc::ThreadedChunks)

Stop the workers of `tc`, wait until they have ended and destroy their operating-system objects.
Later evaluations with `tc` throw; its workspace stays usable, serially or with a new
[`ThreadedChunks`](@ref). Closing a closed `ThreadedChunks` does nothing. `close` while a
threaded evaluation runs with `tc` throws an `ArgumentError`.
"""
Base.close(tc::ThreadedChunks) = close(tc.workers)

# The default: the receiver chunks run in order on the calling task.
struct SerialChunks end

const _ChunkSchedule = Union{SerialChunks, ThreadedChunks}

# The phases of an evaluation that run per receiver chunk. Each phase starts after every chunk
# has finished the one before.
const _FIRST_INTERACTION = 1
const _SECOND_INTERACTION = 2
const _SECOND_INTERACTION_PULLBACK = 3
const _FIRST_INTERACTION_PULLBACK = 4

# Phase `phase` of receiver chunk `c`.
function _chunk_phase!(phase::Int, res::MACEResult, ws::MACEWorkspace, model::MACEModel, atomic_numbers, nl::NeighborList, c::Int)
    if phase == _FIRST_INTERACTION
        _first_interaction!(ws, model, atomic_numbers, nl, c)
    elseif phase == _SECOND_INTERACTION
        _second_interaction!(res, ws, model, atomic_numbers, nl, c)
    elseif phase == _SECOND_INTERACTION_PULLBACK
        _second_interaction_pullback!(ws, model, atomic_numbers, nl, c)
    elseif phase == _FIRST_INTERACTION_PULLBACK
        _first_interaction_pullback!(ws, model, atomic_numbers, nl, c)
    else
        throw(ArgumentError(lazy"model: no receiver-chunk phase $phase"))
    end
    return nothing
end

# A worker's chunk: it reads the atomic numbers from the copy in the workspace.
function _chunk!(job::_ChunkJob, phase::Int, c::Int)
    _chunk_phase!(phase, job.res, job.ws, job.model, view(job.ws.numbers, 1:job.nl.n_atoms), job.nl, c)
    return nothing
end

# Phase `phase` of every receiver chunk of `ws`.
function _run_phase!(
        phase::Int, res::MACEResult, ws::MACEWorkspace, model::MACEModel, atomic_numbers, nl::NeighborList, ::SerialChunks
    )
    for c in eachindex(ws.chunks)
        _chunk_phase!(phase, res, ws, model, atomic_numbers, nl, c)
    end
    return nothing
end
function _run_phase!(
        phase::Int, res::MACEResult{T}, ws::MACEWorkspace{T}, model::MACEModel{T}, atomic_numbers, nl::NeighborList, tc::ThreadedChunks{T}
    ) where {T}
    _run_chunks!(tc.workers, _ChunkJob{T, MACEWorkspace{T}}(res, ws, model, nl::NeighborList{T}), phase, length(ws.chunks))
    return nothing
end

# The job of the workers fixes the neighbor-list type to the model's element type, so a threaded
# evaluation checks it before it writes anything.
_check_schedule(::Type, ::NeighborList, ::SerialChunks) = nothing
function _check_schedule(::Type{T}, ::NeighborList{S}, ::ThreadedChunks) where {T, S}
    T === S || throw(ArgumentError(lazy"model: ThreadedChunks needs a NeighborList{$T}, got NeighborList{$S}"))
    return nothing
end

# A `ThreadedChunks` serves the workspace it was made for.
_check_workspace(::MACEWorkspace, ::SerialChunks) = nothing
function _check_workspace(ws::MACEWorkspace, tc::ThreadedChunks)
    tc.ws === ws || throw(ArgumentError("model: these ThreadedChunks were made for another workspace"))
    return nothing
end

# The workers read the atomic numbers of a threaded evaluation from a copy in the workspace, made
# once per evaluation, whose type the job fixes. The copy holds `ws.n_atoms` numbers, at least `n`
# (`_check_inputs`).
_copy_numbers!(::MACEWorkspace, atomic_numbers, n::Int, ::SerialChunks) = nothing
function _copy_numbers!(ws::MACEWorkspace, atomic_numbers, n::Int, ::ThreadedChunks)
    copyto!(ws.numbers, 1, atomic_numbers, firstindex(atomic_numbers), n)
    return nothing
end

"""
    mace_energy!(res, ws, model, positions, cell, atomic_numbers, nl[, tc::ThreadedChunks]) -> res

Evaluate `model` on the periodic structure with `positions` (`3 × n`, Å), lattice vectors as the
columns of `cell`, and `atomic_numbers`, over the edges of the neighbor list `nl` (built for
these positions with a cutoff of at least `model.r_max`, and with its edges sorted by receiver as
[`neighbor_list`](@ref) sorts them). Fills `res.energy` and `res.node_energies`: `E0` of the
element plus `scale · (pair + readouts) + shift` per atom. `ws` is a [`MACEWorkspace`](@ref) or,
when no forces will follow, the smaller [`MACEEnergyWorkspace`](@ref), which leaves the forces,
virial and stress of `res` as they were. A `MACEWorkspace` must have been built with every element
of `atomic_numbers` in its `elements`; with it, a [`ThreadedChunks`](@ref) `tc` of `ws` runs
its receiver chunks in parallel.
"""
function mace_energy!(
        res::MACEResult{T}, ws::MACEWorkspace{T}, model::MACEModel{T}, positions::AbstractMatrix{T},
        cell::AbstractMatrix{T}, atomic_numbers::AbstractVector{<:Integer}, nl::NeighborList,
        sched::_ChunkSchedule = SerialChunks()
    ) where {T}
    _check_schedule(T, nl, sched)
    _check_workspace(ws, sched)
    _check_inputs(res, ws, model, positions, cell, atomic_numbers, nl)
    n = nl.n_atoms
    atoms = 1:n
    species = _species!(view(ws.species, atoms), model, atomic_numbers)
    _check_contraction_matrices(ws, species, atomic_numbers)
    _copy_numbers!(ws, atomic_numbers, n, sched)
    _edges!(ws, positions, cell, nl)

    # Embedding: the sender features of interaction 0.
    h0 = view(ws.h0, :, :, atoms)
    for i in atoms, w in axes(h0, 1)
        h0[w, 1, i] = model.embedding[w, species[i]]
    end
    linear!(view(ws.x[1], :, :, atoms), model.up[1], h0)
    # Interaction 1 reads the sender features x[2] of every atom, so it starts after every receiver
    # chunk has finished interaction 0.
    _run_phase!(_FIRST_INTERACTION, res, ws, model, atomic_numbers, nl, sched)
    _run_phase!(_SECOND_INTERACTION, res, ws, model, atomic_numbers, nl, sched)

    # The energy is the sum of the partial sums of the receiver chunks, in chunk order.
    E = zero(T)
    for c in eachindex(ws.chunks)
        Ec = zero(T)
        for i in _chunk_atoms(n, length(ws.chunks), c)
            Ec += res.node_energies[i]
        end
        E += Ec
    end
    res.energy = E
    return res
end

# Interaction 0 and product 0 of the atoms of receiver chunk `c`, and from them the per-atom
# inputs of interaction 1: its sender features x[2] and skip connection sc, and the linear
# readout e1. The messages, the linear layer and the skip connection run on one block of
# receivers at a time.
function _first_interaction!(ws::MACEWorkspace{T}, model::MACEModel{T}, atomic_numbers, nl::NeighborList, c::Int) where {T}
    n = nl.n_atoms
    ch = ws.chunks[c]
    a = _chunk_atoms(n, length(ws.chunks), c)
    species = view(ws.species, 1:n)
    x0 = view(ws.x[1], :, :, 1:n)
    for (blk, edges) in ReceiverBlocks(view(nl.receivers, 1:nl.n_edges), a, ws.block)
        b = 1:length(blk)
        M0, dens0 = view(ch.M[1], :, :, b), view(ws.density, blk, 1)
        _messages!(M0, dens0, ch, ws, model, 1, x0, atomic_numbers, nl, blk, edges)
        L0 = _normalized_linear!(view(ch.L0, :, :, b), model.linear[1], M0, dens0)
        species_linear!(view(ws.X1, :, :, blk), model.skip[1], L0, view(species, blk))
    end
    sp = view(species, a)
    B0 = view(ws.B[1], :, :, a)
    symmetric_contraction!(B0, ws.contraction[1], view(ws.X1, :, :, a), sp, ch.gemm)
    h1 = view(ws.h1, :, :, a)
    linear!(h1, model.product_linear[1], B0)
    # The skip connection of interaction 1 acts on the block input.
    species_linear!(view(ws.sc, :, :, a), model.skip[2], view(h1, :, 1:model.skip[2].K, :), sp)
    linear!(view(ws.x[2], :, :, a), model.up[2], h1)
    linear!(view(ws.e1, :, :, a), model.readout0, h1)
    return nothing
end

# Interaction 1, product 1 with the skip connection, the nonlinear readout, the ZBL pair
# repulsion (half of each directed edge credited to its receiver) and the energy of each atom of
# receiver chunk `c`, into `res.node_energies`.
function _second_interaction!(
        res::MACEResult{T}, ws::MACEWorkspace{T}, model::MACEModel{T}, atomic_numbers, nl::NeighborList, c::Int
    ) where {T}
    n = nl.n_atoms
    ch = ws.chunks[c]
    a = _chunk_atoms(n, length(ws.chunks), c)
    receivers = view(nl.receivers, 1:nl.n_edges)
    x1 = view(ws.x[2], :, :, 1:n)
    for (blk, edges) in ReceiverBlocks(receivers, a, ws.block)
        b = 1:length(blk)
        M1, dens1 = view(ch.M[2], :, :, b), view(ws.density, blk, 2)
        _messages!(M1, dens1, ch, ws, model, 2, x1, atomic_numbers, nl, blk, edges)
        _normalized_linear!(view(ws.X2, :, :, blk), model.linear[2], M1, dens1)
    end
    sp = view(ws.species, a)
    B1 = view(ws.B[2], :, :, a)
    symmetric_contraction!(B1, model.product[2], view(ws.X2, :, :, a), sp, ch.scratch)
    h2, sc = view(ws.h2, :, :, a), view(ws.sc, :, :, a)
    linear!(h2, model.product_linear[2], B1)
    for q in eachindex(h2, sc)
        h2[q] += sc[q]
    end
    gpre, g = view(ws.gpre, :, :, a), view(ws.g, :, :, a)
    linear!(gpre, model.readout1[1], h2)
    for q in eachindex(g, gpre)
        g[q] = normalized_silu(gpre[q], model.readout_cst)[1]
    end
    e2 = view(ws.e2, :, :, a)
    linear!(e2, model.readout1[2], g)
    pair = ws.pair
    for i in a
        pair[i] = zero(T)
    end
    for e in _chunk_edges(receivers, a)
        s, r = nl.senders[e], nl.receivers[e]
        pair[r] += zbl_edge_energy(ws.d[e], Int(atomic_numbers[s]), Int(atomic_numbers[r]), model.zbl)[1]
    end
    readout0, readout1 = view(ws.e1, 1, 1, :), view(ws.e2, 1, 1, :)
    for i in a
        res.node_energies[i] = _node_energy(model, ws.species[i], pair[i], readout0[i], readout1[i])
    end
    return nothing
end

function mace_energy!(
        res::MACEResult{T}, ws::MACEEnergyWorkspace{T}, model::MACEModel{T}, positions::AbstractMatrix{T},
        cell::AbstractMatrix{T}, atomic_numbers::AbstractVector{<:Integer}, nl::NeighborList
    ) where {T}
    _check_inputs(res, ws, model, positions, cell, atomic_numbers, nl)
    atoms = 1:nl.n_atoms
    species = _species!(view(ws.species, atoms), model, atomic_numbers)
    _edges!(ws, positions, cell, nl)
    blocks = ReceiverBlocks(nl, ws.block)

    # Embedding: the sender features of interaction 0.
    for (blk, _) in blocks
        h0 = view(ws.h0, :, :, 1:length(blk))
        for (j, i) in enumerate(blk), w in axes(h0, 1)
            h0[w, 1, j] = model.embedding[w, species[i]]
        end
        linear!(view(ws.x[1], :, :, blk), model.up[1], h0)
    end

    # Interaction 0 and product 0, then the per-atom inputs of interaction 1 and the readout.
    x0 = view(ws.x[1], :, :, atoms)
    for (blk, edges) in blocks
        b = 1:length(blk)
        sp = view(species, blk)
        M0, dens = view(ws.M[1], :, :, b), view(ws.density, b)
        _messages!(M0, dens, ws, ws, model, 1, x0, atomic_numbers, nl, blk, edges)
        L0 = _normalized_linear!(view(ws.L0, :, :, b), model.linear[1], M0, dens)
        X1 = view(ws.X1, :, :, b)
        species_linear!(X1, model.skip[1], L0, sp)
        B0 = view(ws.B[1], :, :, b)
        symmetric_contraction!(B0, model.product[1], X1, sp, ws.scratch)
        h1 = view(ws.h1, :, :, b)
        linear!(h1, model.product_linear[1], B0)
        species_linear!(view(ws.sc, :, :, blk), model.skip[2], view(h1, :, 1:model.skip[2].K, :), sp)
        linear!(view(ws.x[2], :, :, blk), model.up[2], h1)
        linear!(view(ws.e1, :, :, blk), model.readout0, h1)
    end

    # Interaction 1, product 1 with the skip connection, the readout, the ZBL pair repulsion (half
    # of each directed edge credited to its receiver) and the energy of each atom.
    x1 = view(ws.x[2], :, :, atoms)
    E = zero(T)
    for (blk, edges) in blocks
        b = 1:length(blk)
        sp = view(species, blk)
        M1, dens = view(ws.M[2], :, :, b), view(ws.density, b)
        _messages!(M1, dens, ws, ws, model, 2, x1, atomic_numbers, nl, blk, edges)
        X2 = _normalized_linear!(view(ws.X2, :, :, b), model.linear[2], M1, dens)
        B1 = view(ws.B[2], :, :, b)
        symmetric_contraction!(B1, model.product[2], X2, sp, ws.scratch)
        h2 = view(ws.h2, :, :, b)
        linear!(h2, model.product_linear[2], B1)
        sc = view(ws.sc, :, :, blk)
        for q in eachindex(h2, sc)
            h2[q] += sc[q]
        end
        g = view(ws.g, :, :, b)
        linear!(g, model.readout1[1], h2)
        for q in eachindex(g)
            g[q] = normalized_silu(g[q], model.readout_cst)[1]
        end
        e2 = view(ws.e2, :, :, b)
        linear!(e2, model.readout1[2], g)
        pair = view(ws.pair, b)
        fill!(pair, zero(T))
        offset = first(blk) - 1
        for e in edges
            s, r = nl.senders[e], nl.receivers[e]
            pair[r - offset] += zbl_edge_energy(ws.d[e], Int(atomic_numbers[s]), Int(atomic_numbers[r]), model.zbl)[1]
        end
        for (j, i) in enumerate(blk)
            ei = _node_energy(model, sp[j], pair[j], ws.e1[1, 1, i], e2[1, 1, j])
            res.node_energies[i] = ei
            E += ei
        end
    end
    res.energy = E
    return res
end

# The density part of the pullback of L = linear(M) / q, q = density + 1: overwrites `ddensity`
# with -⟨dL, L⟩ / q per node and scales `dL` by 1 / q in place. The inner product is taken as
# ⟨dY, Y⟩, which equals ⟨dL, L⟩ when Y = A L and dY is its cotangent with dL = Aᵀ dY for a
# per-node linear map A (with A = identity, `dY` and `Y` are `dL` and `L`).
function _normalization_pullback!(
        ddensity::AbstractVector{T}, dL::AbstractArray{T, 3}, dY::AbstractArray{T, 3}, Y::AbstractArray{T, 3},
        density::AbstractVector{T}
    ) where {T}
    for i in axes(dL, 3)
        q = _density_norm(density[i])
        s = zero(T)
        for c in axes(dY, 2), u in axes(dY, 1)
            s += dY[u, c, i] * Y[u, c, i]
        end
        ddensity[i] = -s / q
        for c in axes(dL, 2), u in axes(dL, 1)
            dL[u, c, i] /= q
        end
    end
    return nothing
end

# Pullback of L = linear(M) / (density + 1): overwrites `dM` and `ddensity` from `dL`, the
# derivative with respect to L. `dL` is scaled by 1 / (density + 1) in place.
function _normalized_linear_pullback!(
        dM::AbstractArray{T, 3}, ddensity::AbstractVector{T}, lin::E3nnLinear, dL::AbstractArray{T, 3},
        L::AbstractArray{T, 3}, density::AbstractVector{T}
    ) where {T}
    _normalization_pullback!(ddensity, dL, dL, L, density)
    linear_pullback!(dM, lin, dL)
    return nothing
end

# Pullback of `_messages!` for interaction `k` over the receivers `atoms` and their edges `edges`:
# adds to `dx` (the derivative with respect to the sender features, indexed by atom) and to
# `ws.dEdr` per edge, from `dM` and `ddensity` (indexed like `M` and `density` of `_messages!`).
# The harmonics, radial features and radial MLP are recomputed in the buffers of the receiver
# chunk `buf` over the same edge chunks as in `_messages!`. Each edge's ∂E/∂Y and ∂E/∂d enter
# `ws.dEdr` through ∂Y/∂r and ∂d/∂r = r / d. With `need_dx = false`, `dx` is neither read nor
# written; only its size is checked.
function _messages_pullback!(
        dx::AbstractArray{T, 3}, buf::ChunkBuffers{T}, ws::MACEWorkspace{T}, model::MACEModel{T}, k::Int, x::AbstractArray{T, 3},
        dM::AbstractArray{T, 3}, ddensity::AbstractVector{T}, atomic_numbers, nl::NeighborList,
        atoms::UnitRange{Int} = 1:nl.n_atoms, edges::UnitRange{Int} = 1:nl.n_edges;
        need_dx::Bool = true
    ) where {T}
    mlp, tp, wd = model.mlp[k], model.conv[k], model.density[k]
    W = size(mlp.W[4], 2)
    P = length(tp.paths)
    dYe, dYdr = buf.dYe, buf.dYdr
    offset = first(atoms) - 1
    for start in first(edges):ws.edge_chunk:last(edges)
        stop = min(start + ws.edge_chunk - 1, last(edges))
        nb = stop - start + 1
        _chunk_radial!(buf, ws.d, model, atomic_numbers, nl, start, stop)
        pre, act = view(buf.pre, :, 1:nb, :), view(buf.act, :, 1:nb, :)
        radial_mlp!(view(buf.tpw, 1:W, 1:nb), pre, act, mlp, view(buf.feats, :, 1:nb))
        dw = view(buf.dtpw, 1:W, 1:nb)
        fill!(dw, zero(T))
        for e in start:stop
            s, r = nl.senders[e], nl.receivers[e] - offset
            j = e - start + 1
            Y = view(buf.Y, :, j)
            e3nn_spherical_harmonics_and_gradient!(Y, dYdr, view(ws.r, :, e), 3)
            fill!(dYe, zero(T))
            tp_edge_pullback_add!(
                view(dx, :, :, s), dYe, view(buf.dtpw3, :, 1:P, j), tp,
                view(dM, :, :, r), view(x, :, :, s), Y, view(buf.tpw3, :, 1:P, j);
                need_dx
            )
            for a in 1:3
                acc = zero(T)
                for i in axes(dYdr, 1)
                    acc += dYe[i] * dYdr[i, a]
                end
                ws.dEdr[a, e] += acc
            end
        end
        dfc = view(buf.dfeats_chunk, :, 1:nb)
        radial_mlp_pullback!(dfc, view(buf.mlp_scratch, :, 1:nb, :), mlp, dw, pre, act)
        for e in start:stop
            j = e - start + 1
            # ∂ρ/∂feats = c .* wd for the edge density ρ added to its receiver.
            a = ddensity[nl.receivers[e] - offset] * density_edge(view(buf.feats, :, j), wd)[2]
            dd = zero(T)
            for b in axes(dfc, 1)
                dd += (dfc[b, j] + a * wd[b]) * buf.dfeats[b, j]
            end
            dd /= ws.d[e]
            for c in 1:3
                ws.dEdr[c, e] += dd * ws.r[c, e]
            end
        end
    end
    return nothing
end

# The edges whose receiver is in `a`: a contiguous range, as the edges are sorted by receiver.
_chunk_edges(receivers::AbstractVector{<:Integer}, a::UnitRange{Int}) = searchsortedfirst(receivers, first(a)):searchsortedlast(receivers, last(a))

# The backward pass from the energy to the sender features of interaction 1, for the atoms of
# receiver chunk `c`: the readouts, product 1 with the skip connection of interaction 1, and the
# messages of interaction 1, one block of receivers at a time. It writes the per-atom derivatives
# of the chunk's atoms, ∂E/∂r of the edges whose receiver is in the chunk (starting from the ZBL
# pair term), and the chunk's own sender derivative `dx`, to which those edges add at arbitrary
# senders.
function _second_interaction_pullback!(ws::MACEWorkspace{T}, model::MACEModel{T}, atomic_numbers, nl::NeighborList, c::Int) where {T}
    n = nl.n_atoms
    ch = ws.chunks[c]
    a = _chunk_atoms(n, length(ws.chunks), c)
    receivers = view(nl.receivers, 1:nl.n_edges)
    for e in _chunk_edges(receivers, a)
        s, r = nl.senders[e], nl.receivers[e]
        d = ws.d[e]
        dd = model.scale * zbl_edge_energy(d, Int(atomic_numbers[s]), Int(atomic_numbers[r]), model.zbl)[2] / d
        for k in 1:3
            ws.dEdr[k, e] = dd * ws.r[k, e]
        end
    end

    # Readouts: ∂E/∂e1 = ∂E/∂e2 = scale per atom.
    de1, de2 = view(ws.de1, :, :, a), view(ws.de2, :, :, a)
    fill!(de1, model.scale)
    fill!(de2, model.scale)
    dg, gpre = view(ws.dg, :, :, a), view(ws.gpre, :, :, a)
    linear_pullback!(dg, model.readout1[2], de2)
    for q in eachindex(dg, gpre)
        dg[q] *= normalized_silu(gpre[q], model.readout_cst)[2]
    end
    dh2 = view(ws.dh2, :, :, a)
    linear_pullback!(dh2, model.readout1[1], dg)
    dh1 = view(ws.dh1, :, :, a)
    linear_pullback!(dh1, model.readout0, de1)

    # Product 1 and the skip connection of interaction 1 (h2 = product_linear(B1) + sc).
    sp = view(ws.species, a)
    dB1 = view(ws.dB[2], :, :, a)
    linear_pullback!(dB1, model.product_linear[2], dh2)
    dX2 = view(ws.dX2, :, :, 1:n)
    X2 = view(ws.X2, :, :, 1:n)
    symmetric_contraction_pullback!(view(dX2, :, :, a), ws.contraction[2], dB1, view(X2, :, :, a), sp, ch.gemm)
    part = view(ws.dh1_part, :, :, a)
    K = model.skip[2].K
    species_linear_pullback!(view(part, :, 1:K, :), model.skip[2], dh2, sp)
    for i in axes(dh1, 3), k in 1:K, u in axes(dh1, 1)
        dh1[u, k, i] += part[u, k, i]
    end

    # Interaction 1.
    x1 = view(ws.x[2], :, :, 1:n)
    dxc = view(ch.dx, :, :, 1:n)
    fill!(dxc, zero(T))
    for (blk, edges) in ReceiverBlocks(receivers, a, ws.block)
        b = 1:length(blk)
        dM1, ddens1 = view(ch.dM[2], :, :, b), view(ws.ddensity, blk, 2)
        _normalized_linear_pullback!(dM1, ddens1, model.linear[2], view(dX2, :, :, blk), view(X2, :, :, blk), view(ws.density, blk, 2))
        _messages_pullback!(dxc, ch, ws, model, 2, x1, dM1, ddens1, atomic_numbers, nl, blk, edges)
    end
    return nothing
end

# The backward pass from the sender features of interaction 1 to the edge vectors, for the atoms
# of receiver chunk `c`: the sender derivatives of every receiver chunk are added, at the chunk's
# atoms, to the first chunk's in chunk order; then come the sender linear of interaction 1,
# product 0 and the messages of interaction 0, one block of receivers at a time. It writes the
# per-atom derivatives of the chunk's atoms and adds to ∂E/∂r of the edges whose receiver is in the
# chunk.
function _first_interaction_pullback!(ws::MACEWorkspace{T}, model::MACEModel{T}, atomic_numbers, nl::NeighborList, c::Int) where {T}
    n = nl.n_atoms
    ch = ws.chunks[c]
    a = _chunk_atoms(n, length(ws.chunks), c)
    receivers = view(nl.receivers, 1:nl.n_edges)
    dx1 = view(ws.chunks[1].dx, :, :, a)
    for c2 in 2:length(ws.chunks)
        dxc = view(ws.chunks[c2].dx, :, :, a)
        for q in eachindex(dx1, dxc)
            dx1[q] += dxc[q]
        end
    end
    dh1, part = view(ws.dh1, :, :, a), view(ws.dh1_part, :, :, a)
    linear_pullback!(part, model.up[2], dx1)
    for q in eachindex(dh1, part)
        dh1[q] += part[q]
    end

    # Product 0 and interaction 0. The embedding h0 does not depend on positions, so the derivative
    # with respect to the interaction-0 sender features is not needed.
    species = view(ws.species, 1:n)
    dB0 = view(ws.dB[1], :, :, a)
    linear_pullback!(dB0, model.product_linear[1], dh1)
    dX1, X1 = view(ws.dX1, :, :, 1:n), view(ws.X1, :, :, 1:n)
    symmetric_contraction_pullback!(view(dX1, :, :, a), ws.contraction[1], dB0, view(X1, :, :, a), view(species, a), ch.gemm)
    # L0 holds one block and shares memory with dL0, so it is not kept. X1 = skip[1](L0) is a
    # linear map per atom and dL0 is its pullback of dX1, so ⟨dL0, L0⟩ = ⟨dX1, X1⟩.
    x0, dx0 = view(ws.x[1], :, :, 1:n), view(ws.dx0, :, :, 1:n)
    for (blk, edges) in ReceiverBlocks(receivers, a, ws.block)
        b = 1:length(blk)
        dX1b, X1b = view(dX1, :, :, blk), view(X1, :, :, blk)
        dL0 = view(ch.dL0, :, :, b)
        species_linear_pullback!(dL0, model.skip[1], dX1b, view(species, blk))
        dM0, ddens0 = view(ch.dM[1], :, :, b), view(ws.ddensity, blk, 1)
        _normalization_pullback!(ddens0, dL0, dX1b, X1b, view(ws.density, blk, 1))
        linear_pullback!(dM0, model.linear[1], dL0)
        # With `need_dx = false` the sender derivative dx0 is neither read nor written.
        _messages_pullback!(dx0, ch, ws, model, 1, x0, dM0, ddens0, atomic_numbers, nl, blk, edges; need_dx = false)
    end
    return nothing
end

"""
    mace_energy_forces!(res, ws, model, positions, cell, atomic_numbers, nl[, tc::ThreadedChunks]) -> res

As [`mace_energy!`](@ref), and also fill `res.forces` (`3 × n`, eV/Å, `-∂E/∂positions`),
`res.virial` (`-∂E/∂ε` for the symmetric strain `ε`, eV) and `res.stress`
(`∂E/∂ε / |det cell|`, eV/Å³, positive when tensile). The derivatives come from a backward
pass through the layers: with `g_e = ∂E/∂r_e` for edge vector `r_e`, the sender of `e` gets
`+g_e` and the receiver `-g_e` in the forces, and `∂E/∂ε = sym(Σ_e r_e g_eᵀ)`. With
a [`ThreadedChunks`](@ref) of `ws`, the forward and the backward pass run the receiver
chunks in parallel, and these sums over the edges run on the calling task.
"""
function mace_energy_forces!(
        res::MACEResult{T}, ws::MACEWorkspace{T}, model::MACEModel{T}, positions::AbstractMatrix{T},
        cell::AbstractMatrix{T}, atomic_numbers::AbstractVector{<:Integer}, nl::NeighborList,
        sched::_ChunkSchedule = SerialChunks()
    ) where {T}
    n = nl.n_atoms
    size(res.forces) == (3, n) ||
        throw(DimensionMismatch(lazy"model: the result forces have size $(size(res.forces)), expected (3, $n)"))
    (size(res.virial) == (3, 3) && size(res.stress) == (3, 3)) ||
        throw(DimensionMismatch(lazy"model: the result virial and stress must be 3 × 3, got $(size(res.virial)) and $(size(res.stress))"))
    mace_energy!(res, ws, model, positions, cell, atomic_numbers, nl, sched)
    # The pullback of interaction 0 reads the sender derivative of interaction 1 summed over every
    # receiver chunk, so it starts after every chunk has finished the pullback of interaction 1.
    _run_phase!(_SECOND_INTERACTION_PULLBACK, res, ws, model, atomic_numbers, nl, sched)
    _run_phase!(_FIRST_INTERACTION_PULLBACK, res, ws, model, atomic_numbers, nl, sched)

    # Edge vectors: g_e = ∂E/∂r_e, in edge order.
    E = nl.n_edges
    F = res.forces
    fill!(F, zero(T))
    A = res.virial
    fill!(A, zero(T))
    for e in 1:E
        s, r = nl.senders[e], nl.receivers[e]
        for a in 1:3
            ga = ws.dEdr[a, e]
            F[a, s] += ga
            F[a, r] -= ga
            for b in 1:3
                A[b, a] += ws.r[b, e] * ga
            end
        end
    end
    # A = Σ_e r_e g_eᵀ; virial = -sym(A), stress = sym(A) / volume.
    V = abs(_det3(cell))
    for a in 1:3, b in 1:a
        w = -(A[a, b] + A[b, a]) / 2
        A[a, b] = w
        A[b, a] = w
    end
    for q in eachindex(res.stress, A)
        res.stress[q] = -A[q] / V
    end
    return res
end

_det3(C) = C[1, 1] * (C[2, 2] * C[3, 3] - C[2, 3] * C[3, 2]) -
    C[1, 2] * (C[2, 1] * C[3, 3] - C[2, 3] * C[3, 1]) +
    C[1, 3] * (C[2, 1] * C[3, 2] - C[2, 2] * C[3, 1])

"""
    mace_energy_forces(model, positions, cell, atomic_numbers) -> MACEResult

[`mace_energy_forces!`](@ref) with a neighbor list of cutoff `model.r_max`, a workspace and a
result allocated for this structure.
"""
function mace_energy_forces(
        model::MACEModel{T}, positions::AbstractMatrix{T}, cell::AbstractMatrix{T}, atomic_numbers::AbstractVector{<:Integer}
    ) where {T}
    nl = neighbor_list(positions, cell, model.r_max)
    n = nl.n_atoms
    ws = MACEWorkspace{T}(model, n, nl.n_edges; elements = atomic_numbers)
    return mace_energy_forces!(MACEResult{T}(n), ws, model, positions, cell, atomic_numbers, nl)
end
