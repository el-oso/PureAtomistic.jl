# The calls whose compiled specializations the StrictMode policy item judges. It runs in a child
# process that loads only the package, so no test fixture adds a specialization of its own. The
# process runs two threads, so the two-chunk workspace gets its worker.
using PureMLIP

function strict_workload(::Type{T}) where {T}
    model = MACEModel{T}(load_mace_checkpoint(PureMLIP.tiny_mace_checkpoint()))
    P = T[0.0 1.4 0.2; 0.0 0.1 1.3; 0.0 0.3 0.1]
    C = T[6.5 0.0 0.0; 0.4 6.2 0.0; 0.3 0.2 6.8]
    Z = [29, 1, 29]
    n = length(Z)

    nl = neighbor_list(P, C, model.r_max)
    neighbor_list!(nl, P, C)
    try_neighbor_list!(nl, P, C)

    mace_energy_forces(model, P, C, Z)
    ews = MACEEnergyWorkspace{T}(model, n, nl.n_edges)
    mace_energy!(MACEResult{T}(n), ews, model, P, C, Z, nl)
    for nchunks in (1, 2)
        ws = MACEWorkspace{T}(model, n, nl.n_edges; nchunks, elements = Z)
        mace_energy!(MACEResult{T}(n), ws, model, P, C, Z, nl)
        mace_energy_forces!(MACEResult{T}(n), ws, model, P, C, Z, nl)
        tc = ThreadedChunks(ws)
        mace_energy!(MACEResult{T}(n), ws, model, P, C, Z, nl, tc)
        mace_energy_forces!(MACEResult{T}(n), ws, model, P, C, Z, nl, tc)
        close(tc)
    end
    return nothing
end

strict_workload(Float64)
strict_workload(Float32)
