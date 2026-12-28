@testitem "forces and virial match LAMMPS-MACE" setup = [LammpsReference, Checkpoints] begin
    using LinearAlgebra
    for (ref, src) in ((:mpa0_f64, :mpa0), (:mp0b3_f64, :mp0b3))
        model = MACEModel(load_mace_checkpoint(Checkpoints.fetch(src)))
        for s in LammpsReference.structures(LammpsReference.load(ref))
            r = mace_energy_forces(model, s.positions, s.cell, s.atomic_numbers)
            # Targets from the design (section 9): 1e-6 eV and 1e-6 eV/Å against LAMMPS-MACE.
            @test abs(r.energy - s.energy) <= 1.0e-6
            @test maximum(abs, r.forces - s.forces; init = 0.0) <= 1.0e-6
            @test maximum(abs, r.virial - s.virial) <= 1.0e-6
            @test r.stress ≈ -r.virial ./ abs(det(s.cell)) rtol = 4 * eps()
        end
    end
end

@testitem "forces are minus the energy gradient; stress is the strain derivative" setup = [LammpsReference, Checkpoints] begin
    using LinearAlgebra
    m = MACEModel(load_mace_checkpoint(Checkpoints.fetch(:mpa0))); ref = LammpsReference.load(:mpa0_f64)
    E(P, C, Z) = mace_energy_forces(m, P, C, Z).energy
    # Measured margin: the largest |F + ΔE/2h| over these nine components is 5.2e-7 eV/Å
    # (multi_element atom 2, x; the others are below 1e-8). tol_fd is 19 times that.
    tol_fd = 1.0e-5
    for (name, atoms) in (("cu_vacancy", (1, 7)), ("multi_element", (2,)))      # atom 2 of multi_element: H, ZBL active
        s = LammpsReference.structure(ref, name); Z = s.atomic_numbers
        F = mace_energy_forces(m, s.positions, s.cell, Z).forces
        h = 1.0e-4
        for a in atoms, d in 1:3
            Pp = copy(s.positions); Pp[d, a] += h; Pm = copy(s.positions); Pm[d, a] -= h
            @test F[d, a] ≈ -(E(Pp, s.cell, Z) - E(Pm, s.cell, Z)) / 2h atol = tol_fd
        end
    end
    # Measured margin: the largest |−virial_ab − ΔE/2h| over these twelve components is 5.9e-8 eV
    # (crconi_alloy, diagonal). tol_strain is 17 times that.
    tol_strain = 1.0e-6
    for name in ("triclinic_ni3al", "crconi_alloy")
        s = LammpsReference.structure(ref, name); Z = s.atomic_numbers
        W = mace_energy_forces(m, s.positions, s.cell, Z).virial
        h = 1.0e-5
        for (a, b) in ((1, 1), (2, 2), (3, 3), (2, 3), (1, 3), (1, 2))
            S = zeros(3, 3); S[a, b] += 0.5; S[b, a] += 0.5
            Ep = E((I + h * S) * s.positions, (I + h * S) * s.cell, Z); Em = E((I - h * S) * s.positions, (I - h * S) * s.cell, Z)
            # ∂E/∂ε_ab = −virial_ab.
            @test -W[a, b] ≈ (Ep - Em) / 2h atol = tol_strain
        end
    end
end

@testitem "rotation, translation and unwrapping" setup = [LammpsReference, Checkpoints] begin
    using LinearAlgebra
    m = MACEModel(load_mace_checkpoint(Checkpoints.fetch(:mpa0)))
    s = LammpsReference.structure(LammpsReference.load(:mpa0_f64), "triclinic_ni3al"); Z = s.atomic_numbers
    r0 = mace_energy_forces(m, s.positions, s.cell, Z)
    b = 64 * eps() * sum(abs, r0.node_energies)          # rounding bound on the summed energy
    # Measured margin: the largest difference is 7.8e-15 eV/Å in the forces and 1.8e-14 eV in the
    # virial (rotation and translation alike); tol_rot is 11 times the larger.
    tol_rot = 2.0e-13
    R = [1 0 0; 0 cos(1.1) -sin(1.1); 0 sin(1.1) cos(1.1)] * [cos(0.7) -sin(0.7) 0; sin(0.7) cos(0.7) 0; 0 0 1]
    r1 = mace_energy_forces(m, R * s.positions, R * s.cell, Z)
    @test abs(r1.energy - r0.energy) <= b
    @test r1.forces ≈ R * r0.forces atol = tol_rot
    @test r1.virial ≈ R * r0.virial * R' atol = tol_rot
    P2 = s.positions .+ [0.37, -1.1, 2.3]; P2[:, 3] .+= s.cell[:, 1] .- s.cell[:, 2]
    r2 = mace_energy_forces(m, P2, s.cell, Z)
    @test abs(r2.energy - r0.energy) <= b
    @test r2.forces ≈ r0.forces atol = tol_rot
    @test r2.virial ≈ r0.virial atol = tol_rot
end

@testitem "forces: in-place form, Float32, zero edges, views and errors" setup = [LammpsReference, Checkpoints] begin
    using LinearAlgebra, OffsetArrays
    ck = load_mace_checkpoint(Checkpoints.fetch(:mpa0)); m = MACEModel(ck)
    ref = LammpsReference.load(:mpa0_f64)

    # The allocating form builds the list, workspace and result and calls the in-place form.
    s = LammpsReference.structure(ref, "crconi_alloy"); n = size(s.positions, 2)
    nl = neighbor_list(s.positions, s.cell, m.r_max)
    ws = MACEWorkspace{Float64}(m, n, nl.n_edges; elements = s.atomic_numbers)
    r = mace_energy_forces!(MACEResult{Float64}(n), ws, m, s.positions, s.cell, s.atomic_numbers, nl)
    ra = mace_energy_forces(m, s.positions, s.cell, s.atomic_numbers)
    @test r.energy == ra.energy && r.node_energies == ra.node_energies
    @test r.forces == ra.forces && r.virial == ra.virial && r.stress == ra.stress
    # The forward pass of the in-place form is mace_energy!: same arithmetic, same energies.
    re = mace_energy!(MACEResult{Float64}(n), ws, m, s.positions, s.cell, s.atomic_numbers, nl)
    @test re.energy == r.energy && re.node_energies == r.node_energies
    # Views give the same arithmetic as the arrays they view.
    Pb = zeros(5, n + 2); Pb[2:4, 2:(n + 1)] = s.positions
    Cb = zeros(4, 4); Cb[2:4, 1:3] = s.cell
    Zb = [0; s.atomic_numbers; 0]
    rv = mace_energy_forces!(
        MACEResult{Float64}(n), ws, m, view(Pb, 2:4, 2:(n + 1)), view(Cb, 2:4, 1:3), view(Zb, 2:(n + 1)), nl
    )
    @test rv.energy == r.energy && rv.forces == r.forces && rv.virial == r.virial
    # The message comes from Base.require_one_based_indexing, so only the type is checked.
    @test_throws ArgumentError mace_energy_forces!(
        MACEResult{Float64}(n), ws, m, OffsetArray(s.positions, 0:2, 0:(n - 1)), s.cell, s.atomic_numbers, nl
    )
    # A chunk smaller than the edge count changes only the summation order of the radial-MLP
    # products. Rounding bound: 64·eps·Σ|F| and 64·eps·Σ|virial| (measured: identical results).
    small = MACEWorkspace{Float64}(m, n, nl.n_edges; edge_chunk = 37, elements = s.atomic_numbers)
    rs = mace_energy_forces!(MACEResult{Float64}(n), small, m, s.positions, s.cell, s.atomic_numbers, nl)
    @test rs.forces ≈ r.forces atol = 64 * eps() * sum(abs, r.forces)
    @test rs.virial ≈ r.virial atol = 64 * eps() * sum(abs, r.virial)

    # No edges: E0 only, and no position or strain dependence.
    s0 = LammpsReference.structure(ref, "isolated_cu")
    r0 = mace_energy_forces(m, s0.positions, s0.cell, s0.atomic_numbers)
    @test r0.forces == zeros(3, 1) && r0.virial == zeros(3, 3) && r0.stress == zeros(3, 3)

    # Float32 against the Float32 LAMMPS run.
    m32 = MACEModel{Float32}(ck)
    # Measured margins over the five structures: the largest force difference is 1.0e-5 eV/Å
    # (multi_element) and the largest virial difference 4.7e-5 eV (crconi_alloy); each tolerance is
    # 15 and 26 times its measurement.
    tolf32, tolv32 = 1.5e-4, 1.2e-3
    for s in LammpsReference.structures(LammpsReference.load(:mpa0_f32))
        local r = mace_energy_forces(m32, Float32.(s.positions), Float32.(s.cell), s.atomic_numbers)
        @test r.forces isa Matrix{Float32} && r.virial isa Matrix{Float32}
        @test maximum(abs, r.forces - s.forces; init = 0.0) <= tolf32
        @test maximum(abs, r.virial - s.virial) <= tolv32
    end

    # Capacity and result-shape errors.
    sv = LammpsReference.structure(ref, "cu_vacancy")
    nlv = neighbor_list(sv.positions, sv.cell, m.r_max)
    wsv = MACEWorkspace{Float64}(m, size(sv.positions, 2), nlv.n_edges; elements = sv.atomic_numbers)
    @test_throws "model: the workspace holds $(size(sv.positions, 2)) atoms" mace_energy_forces!(
        MACEResult{Float64}(n), wsv, m, s.positions, s.cell, s.atomic_numbers, nl
    )
    bad = MACEResult{Float64}(n); bad.forces = zeros(3, n + 1)
    @test_throws "model: the result forces have size (3, $(n + 1)), expected (3, $n)" mace_energy_forces!(
        bad, ws, m, s.positions, s.cell, s.atomic_numbers, nl
    )
    bad = MACEResult{Float64}(n); bad.stress = zeros(2, 2)
    @test_throws "model: the result virial and stress must be 3 × 3, got (3, 3) and (2, 2)" mace_energy_forces!(
        bad, ws, m, s.positions, s.cell, s.atomic_numbers, nl
    )
end

# The two composed pullbacks of the backward pass, each against a ForwardDiff directional
# derivative of its forward function and a central difference along the same direction:
# ⟨pullback(dout), v⟩ = d/dt ⟨dout, f(in + t v)⟩.
@testitem "forces: density-normalization and message pullbacks" setup = [Checkpoints] begin
    using ForwardDiff, Random
    Mo = PureMLIP.Model
    struct LayerTag end
    D = ForwardDiff.Dual{LayerTag, Float64, 1}
    dual(a, v) = D.(a, ForwardDiff.Partials.(tuple.(v)))
    slope(y) = ForwardDiff.partials(y, 1)
    rng = Xoshiro(7)
    ck = load_mace_checkpoint(Checkpoints.fetch(:mpa0))
    m = MACEModel(ck)
    P = [0.0 2.5 1.2 0.4; 0.0 0.0 1.9 2.6; 0.0 0.0 0.3 1.8]; C = [7.0 0.0 0.0; 0.0 7.0 0.0; 0.0 0.0 7.0]; Z = [29, 1, 8, 13]
    n = size(P, 2)
    nl = neighbor_list(P, C, 6.0)
    # A chunk smaller than the edge count: the message pullback recomputes the MLP per chunk.
    chunk = 7
    ws = MACEWorkspace{Float64}(m, n, nl.n_edges; edge_chunk = chunk, elements = Z)
    mace_energy!(MACEResult{Float64}(n), ws, m, P, C, Z, nl)
    @test nl.n_edges > 2 * chunk
    # Measured margins over k = 1, 2 (largest |pullback − reference|): density normalization
    # 4.3e-14 against ForwardDiff and 1.2e-9 against the central difference (h = 1e-5); messages
    # 1.1e-12 and 6.8e-7. Each tolerance is about 15-19 times its measurement.
    tol_norm_ad, tol_norm_fd = 8.0e-13, 2.0e-8
    tol_msg_ad, tol_msg_fd = 2.0e-11, 1.0e-5
    for k in 1:2
        # Normalized linear: L = linear(M) / (density + 1).
        lin = m.linear[k]
        M = randn(rng, size(ws.chunks[1].M[k])); dens = rand(rng, n)
        vM = randn(rng, size(M)); vd = randn(rng, n)
        L = zeros(lin.C_out, lin.K_out, n)
        Mo._normalized_linear!(L, lin, M, dens)
        dL = randn(rng, size(L))
        dM = zeros(size(M)); dd = zeros(n)
        Mo._normalized_linear_pullback!(dM, dd, lin, copy(dL), L, dens)
        back = sum(dM .* vM) + sum(dd .* vd)
        LD = zeros(D, size(L))
        Mo._normalized_linear!(LD, lin, dual(M, vM), dual(dens, vd))
        fwd = slope(sum(dL .* LD))
        f(t) = sum(dL .* Mo._normalized_linear!(zeros(size(L)), lin, M .+ t .* vM, dens .+ t .* vd))
        h = 1.0e-5
        fd = (f(h) - f(-h)) / 2h
        @test back ≈ fwd atol = tol_norm_ad
        @test back ≈ fd atol = tol_norm_fd

        # Messages of interaction k, as functions of the sender features x and the edge vectors
        # r (through the harmonics and, with d = |r|, the radial features).
        E = nl.n_edges
        x = copy(view(ws.x[k], :, :, 1:n))
        r = copy(view(ws.r, :, 1:E))
        vx = randn(rng, size(x)); vr = randn(rng, 3, E)
        Mk = zeros(size(ws.chunks[1].M[k])); densk = zeros(n)
        dMk = randn(rng, size(Mk)); ddk = randn(rng, n)
        dx = zeros(size(x))
        fill!(ws.dEdr, 0.0)
        Mo._messages_pullback!(dx, ws.chunks[1], ws, m, k, x, dMk, ddk, Z, nl)
        back = sum(dx .* vx) + sum(view(ws.dEdr, :, 1:E) .* vr)
        lengths(r) = vec(sqrt.(sum(abs2, r; dims = 1)))
        wsD = MACEWorkspace{D}(m, n, E; edge_chunk = chunk, elements = ())
        wsD.r .= dual(r, vr); wsD.d .= lengths(wsD.r)
        MD = zeros(D, size(Mk)); densD = zeros(D, n)
        Mo._messages!(MD, densD, wsD.chunks[1], wsD, m, k, dual(x, vx), Z, nl)
        fwd = slope(sum(dMk .* MD) + sum(ddk .* densD))
        function g(t)
            ws.r[:, 1:E] .= r .+ t .* vr; ws.d[1:E] .= lengths(view(ws.r, :, 1:E))
            Mo._messages!(Mk, densk, ws.chunks[1], ws, m, k, x .+ t .* vx, Z, nl)
            return sum(dMk .* Mk) + sum(ddk .* densk)
        end
        fd = (g(h) - g(-h)) / 2h
        ws.r[:, 1:E] .= r; ws.d[1:E] .= lengths(r)
        @test back ≈ fwd atol = tol_msg_ad
        @test back ≈ fd atol = tol_msg_fd
    end
end

@testitem "workspace memory per atom" setup = [Checkpoints, WorkspaceMemory] begin
    ck = load_mace_checkpoint(Checkpoints.fetch(:mpa0))
    # cu_bench(14) (test/reference/structures.jl) under mpa-0: 10,976 atoms, 856,128 directed
    # edges within r_max, one element (Cu). The workspaces hold the contraction matrices of Cu:
    # 153 · (64 + 64 + 16) · 128 elements of T, 22,560,768 bytes in Float64 and 11,280,384 in
    # Float32 ("forces: contraction matrices of the workspace elements"), 2,055.5 and 1,027.7 bytes
    # per atom here. Measured with one receiver chunk: 91,620.8 bytes per atom in Float64 and
    # 45,820.2 in Float32 with the matrices; 89,565.4 and 44,792.5 without them. Each bound is the
    # next whole byte; a per-atom buffer adds at least 4 bytes per atom.
    n = 10_976
    matrices(T) = 153 * (64 + 64 + 16) * 128 * sizeof(T)
    b64 = WorkspaceMemory.workspace_bytes_per_atom(MACEModel{Float64}(ck), Float64, n, 856_128; edge_chunk = 4096, elements = (29,))
    @test b64 <= 91_621
    @test b64 - matrices(Float64) / n <= 89_566
    GC.gc()
    b32 = WorkspaceMemory.workspace_bytes_per_atom(MACEModel{Float32}(ck), Float32, n, 856_128; edge_chunk = 4096, elements = (29,))
    @test b32 <= 45_821
    @test b32 - matrices(Float32) / n <= 44_793
    GC.gc()
    # Every further receiver chunk adds its edge-chunk buffers (102 MB in Float64 at
    # `edge_chunk = 4096`, independent of the atom count), its block buffers (15 MB at
    # `block = 256`), its symmetric-contraction scratch (0.8 MB for the per-atom kernel and 14.2 MB
    # for the matrix products over 64 atoms) and a sender derivative of 4,096 bytes per atom; the
    # chunks share the matrices. Measured in Float64 with the matrices: 139,963.0 bytes per atom
    # with 4 chunks and 204,419.1 with 8; each bound is
    # the next whole byte.
    for (nchunks, bound) in ((4, 139_963), (8, 204_420))
        b = WorkspaceMemory.workspace_bytes_per_atom(MACEModel{Float64}(ck), Float64, n, 856_128; edge_chunk = 4096, nchunks, elements = (29,))
        @test b > b64
        @test b <= bound
        GC.gc()
    end
    # With several chunks `edge_chunk` defaults to 1024, a quarter of the edge-chunk buffers in
    # every chunk. Measured in Float64 with the matrices: 112,037.3 bytes per atom with 4 chunks
    # and 148,567.8 with 8.
    for (nchunks, bound) in ((4, 112_038), (8, 148_568))
        b = WorkspaceMemory.workspace_bytes_per_atom(MACEModel{Float64}(ck), Float64, n, 856_128; nchunks, elements = (29,))
        @test b <= bound
        GC.gc()
    end
end

# The per-atom layers of each interaction run per block of receivers. Blocks of every size give
# the unblocked result up to the rounding of the matrix products, whose columns are split into
# blocks; that covers a block of one atom, blocks that do not divide the atom count, and a
# block larger than it.
@testitem "forces: receiver blocks give the unblocked result" setup = [Checkpoints] begin
    include(pkgdir(PureMLIP, "test", "reference", "structures.jl"))
    ck = load_mace_checkpoint(Checkpoints.fetch(:mpa0))
    cu = cu_bench(5)
    for T in (Float64, Float32)
        m = MACEModel{T}(ck)
        P, C, Z = Matrix{T}(cu.positions'), Matrix{T}(cu.cell'), cu.atomic_numbers
        n = length(Z)
        nl = neighbor_list(P, C, m.r_max)
        ref = mace_energy_forces!(MACEResult{T}(n), MACEWorkspace{T}(m, n, nl.n_edges; block = n, elements = Z), m, P, C, Z, nl)
        # Rounding bound 10·eps(T)·N relative to the largest magnitude of each quantity, with N = 1280
        # the largest inner dimension of any matrix product in the model. Measured: blocks of 7 or
        # more atoms give the same results; blocks of one atom differ by at most 7.6·eps(T).
        tol = 10 * eps(T) * 1280
        for block in (1, 7, 64, 256, 10_000)
            ws = MACEWorkspace{T}(m, n, nl.n_edges; block, elements = Z)
            r = mace_energy_forces!(MACEResult{T}(n), ws, m, P, C, Z, nl)
            @test abs(r.energy - ref.energy) <= tol * abs(ref.energy)
            @test maximum(abs, r.node_energies - ref.node_energies) <= tol * maximum(abs, ref.node_energies)
            @test maximum(abs, r.forces - ref.forces) <= tol * maximum(abs, ref.forces)
            @test maximum(abs, r.virial - ref.virial) <= tol * maximum(abs, ref.virial)
            @test maximum(abs, r.stress - ref.stress) <= tol * maximum(abs, ref.stress)
        end
    end
end

# Receiver chunks split the atoms into ranges, each evaluated with its own buffers; the sender
# derivatives that the chunks collect separately, and the per-chunk energy sums, are added in
# chunk order. Any chunk count gives the one-chunk result up to rounding: the chunks cut the
# receiver blocks, whose matrix products are split into columns, and regroup those two sums.
# The same chunk count gives the same bits on every evaluation. More chunks than atoms leave
# chunks empty.
@testitem "forces: receiver chunks give the one-chunk result" setup = [LammpsReference, Checkpoints] begin
    include(pkgdir(PureMLIP, "test", "reference", "structures.jl"))
    ck = load_mace_checkpoint(Checkpoints.fetch(:mpa0))
    cu = cu_bench(5)
    # An edge chunk of 1024 keeps eight chunks' edge buffers near 200 MB; the edge chunk does
    # not change the arithmetic of an edge.
    edge_chunk = 1024
    for T in (Float64, Float32)
        m = MACEModel{T}(ck)
        P, C, Z = Matrix{T}(cu.positions'), Matrix{T}(cu.cell'), cu.atomic_numbers
        n = length(Z)
        nl = neighbor_list(P, C, m.r_max)
        ref = mace_energy_forces!(MACEResult{T}(n), MACEWorkspace{T}(m, n, nl.n_edges; edge_chunk, elements = Z), m, P, C, Z, nl)
        # Rounding bound 10·eps(T)·N relative to the largest magnitude of each quantity, with N = 1280
        # the largest inner dimension of any matrix product in the model. Measured with 2, 3 and 8
        # chunks: at most 5.92·eps(T) in Float64 and 4.40·eps(T) in Float32.
        tol = 10 * eps(T) * 1280
        for nchunks in (T === Float64 ? (3, 8) : (3,))
            ws = MACEWorkspace{T}(m, n, nl.n_edges; edge_chunk, nchunks, elements = Z)
            r = mace_energy_forces!(MACEResult{T}(n), ws, m, P, C, Z, nl)
            @test abs(r.energy - ref.energy) <= tol * abs(ref.energy)
            @test maximum(abs, r.node_energies - ref.node_energies) <= tol * maximum(abs, ref.node_energies)
            @test maximum(abs, r.forces - ref.forces) <= tol * maximum(abs, ref.forces)
            @test maximum(abs, r.virial - ref.virial) <= tol * maximum(abs, ref.virial)
            @test maximum(abs, r.stress - ref.stress) <= tol * maximum(abs, ref.stress)
            r2 = mace_energy_forces!(MACEResult{T}(n), ws, m, P, C, Z, nl)
            @test r2.energy == r.energy && r2.node_energies == r.node_energies
            @test r2.forces == r.forces && r2.virial == r.virial && r2.stress == r.stress
            re = mace_energy!(MACEResult{T}(n), ws, m, P, C, Z, nl)
            @test re.energy == r.energy && re.node_energies == r.node_energies
        end
        GC.gc()
    end
    # More chunks than atoms, against the LAMMPS targets of "forces and virial match LAMMPS-MACE".
    m = MACEModel(ck)
    s = LammpsReference.structure(LammpsReference.load(:mpa0_f64), "triclinic_ni3al")
    nl = neighbor_list(s.positions, s.cell, m.r_max)
    n = nl.n_atoms
    ws = MACEWorkspace{Float64}(m, n, nl.n_edges; nchunks = n + 3, elements = s.atomic_numbers)
    r = mace_energy_forces!(MACEResult{Float64}(n), ws, m, s.positions, s.cell, s.atomic_numbers, nl)
    @test abs(r.energy - s.energy) <= 1.0e-6
    @test maximum(abs, r.forces - s.forces) <= 1.0e-6
    @test maximum(abs, r.virial - s.virial) <= 1.0e-6
end

# Oracle: the bits that a one-chunk evaluation gave for cu_bench(2) at the commit named in the
# record (`pureMLIP_commit`), stored by `test/reference/one_chunk_bits.jl` with the platform they
# depend on. One chunk must reproduce every bit, so a change to the serial arithmetic shows here
# and needs a regenerated record. Rounding differs between BLAS libraries, CPUs, Julia versions and
# bounds-checking modes, so on another platform the item prints the differences and compares the
# values, with the bound that the items on receiver chunks above use.
@testitem "forces: one chunk reproduces the stored reference bits" setup = [Checkpoints] begin
    using JSON, LinearAlgebra
    include(pkgdir(PureMLIP, "test", "reference", "structures.jl"))
    include(pkgdir(PureMLIP, "test", "reference", "one_chunk_bits.jl"))
    ref = JSON.parsefile(pkgdir(PureMLIP, "test", "reference", "one_chunk_bits.json"))
    threads = BLAS.get_num_threads()
    BLAS.set_num_threads(1)
    try
        here = platform()
        differ = sort([k for (k, v) in ref["platform"] if !(k == "julia_version" ? here[k] in v : here[k] == v)])
        shown(v) = v isa AbstractVector ? join(v, "; ") : v
        bits = reference_bits(PureMLIP, cu_bench(2), load_mace_checkpoint(Checkpoints.fetch(:mpa0)))
        isempty(differ) || println(
            "\"forces: one chunk reproduces the stored reference bits\" compares values with a tolerance, not bits: this platform differs from the record in ",
            join((string(k, " (record ", shown(ref["platform"][k]), ", here ", shown(here[k]), ")") for k in differ), ", ")
        )
        for (T, U) in ((Float64, UInt64), (Float32, UInt32)), (q, v) in ref["bits"][string(T)]
            if isempty(differ)
                @test bits[string(T)][q] == v
            else
                x, y = (reinterpret.(T, parse.(U, h; base = 16)) for h in (bits[string(T)][q], v))
                @test length(x) == length(y)
                @test maximum(abs, x - y) <= 10 * eps(T) * 1280 * maximum(abs, y)
            end
        end
    finally
        BLAS.set_num_threads(threads)
    end
end

# Oracle: the edges of a block are those whose receiver lies in it, found by a full search.
@testitem "receiver blocks partition the atoms and their edges" begin
    RB = PureMLIP.Model.ReceiverBlocks
    receivers = [1, 1, 2, 4, 4, 4, 5, 7, 7, 8]   # atoms 3 and 6 receive no edge
    n = 8
    for block in 1:(n + 1)
        blocks = collect(RB(receivers, n, block))
        @test eltype(blocks) == Tuple{UnitRange{Int}, UnitRange{Int}}
        @test length(blocks) == cld(n, block)
        @test reduce(vcat, [collect(atoms) for (atoms, _) in blocks]) == 1:n
        @test all(length(atoms) <= block for (atoms, _) in blocks)
        for (atoms, edges) in blocks
            @test collect(edges) == findall(in(atoms), receivers)
        end
    end
    # Blocks of a range of atoms, as a receiver chunk iterates them.
    for range in (3:3, 2:6, 4:8, 5:4), block in 1:3
        blocks = collect(RB(receivers, range, block))
        @test length(blocks) == cld(length(range), block)
        @test reduce(vcat, [collect(atoms) for (atoms, _) in blocks]; init = Int[]) == collect(range)
        for (atoms, edges) in blocks
            @test collect(edges) == findall(in(atoms), receivers)
        end
    end
    @test isempty(collect(RB(Int[], 0, 4)))
end

# Receiver blocks need the edges sorted by receiver and every receiver an atom of the list.
@testitem "forces: receiver order and range of a hand-built neighbor list" setup = [LammpsReference, Checkpoints] begin
    m = MACEModel(load_mace_checkpoint(Checkpoints.fetch(:mpa0)))
    s = LammpsReference.structure(LammpsReference.load(:mpa0_f64), "triclinic_ni3al")
    P, C, Z = s.positions, s.cell, s.atomic_numbers
    n = length(Z)
    nl = neighbor_list(P, C, m.r_max)
    E = nl.n_edges
    @test nl.receivers[1] < nl.receivers[E]
    ws = MACEWorkspace{Float64}(m, n, E; block = 2, elements = Z)
    for f in (mace_energy!, mace_energy_forces!)
        # The first and last edges swapped: the same edges, out of order.
        bad = deepcopy(nl)
        for v in (bad.senders, bad.receivers)
            v[1], v[E] = v[E], v[1]
        end
        bad.shifts[:, [1, E]] = bad.shifts[:, [E, 1]]
        @test_throws "model: neighbor list edges must be sorted by receiver" f(MACEResult{Float64}(n), ws, m, P, C, Z, bad)
        # Sorted, but the last receiver is not an atom of the list.
        bad = deepcopy(nl)
        bad.receivers[E] = n + 1
        @test_throws "model: neighbor list receivers must lie in 1:$n" f(MACEResult{Float64}(n), ws, m, P, C, Z, bad)
        bad.receivers[E] = nl.receivers[E]
        bad.receivers[1:E] .= 0
        @test_throws "model: neighbor list receivers must lie in 1:$n" f(MACEResult{Float64}(n), ws, m, P, C, Z, bad)
    end
    @test_throws "model: the receiver block must be positive, got 0" MACEWorkspace{Float64}(m, n, E; block = 0, elements = Z)
    @test_throws "model: the number of receiver chunks must be positive, got 0" MACEWorkspace{Float64}(m, n, E; nchunks = 0, elements = Z)
end

# One atom and no edges, through blocks of one atom and the default block, and in one of four
# receiver chunks, three of them empty.
@testitem "forces: one atom and no edges in receiver blocks" setup = [LammpsReference, Checkpoints] begin
    ck = load_mace_checkpoint(Checkpoints.fetch(:mpa0))
    for T in (Float64, Float32)
        m = MACEModel{T}(ck)
        s = LammpsReference.structure(LammpsReference.load(:mpa0_f64), "isolated_cu")
        P, C = T.(s.positions), T.(s.cell)
        nl = neighbor_list(P, C, m.r_max)
        @test nl.n_atoms == 1 && nl.n_edges == 0
        for block in (1, 256), nchunks in (1, 4)
            ws = MACEWorkspace{T}(m, 1, 0; block, nchunks, elements = s.atomic_numbers)
            r = mace_energy_forces!(MACEResult{T}(1), ws, m, P, C, s.atomic_numbers, nl)
            @test r.energy == m.e0[findfirst(==(29), m.z_table)]   # no edges: E0 exactly
            @test r.forces == zeros(T, 3, 1) && r.virial == zeros(T, 3, 3) && r.stress == zeros(T, 3, 3)
        end
    end
end

# Buffers whose lifetimes do not overlap share memory in MACEWorkspace. Every buffer of one
# workspace, sized for the largest structure, is filled with NaN before each evaluation, so a
# read that comes before any write within the call shows as a non-finite result. A read of a
# buffer after another member of its pool was written gives finite, deterministic values, which
# a fresh workspace with the same layout reproduces; the LAMMPS references catch those.
@testitem "forces: one workspace across structures, buffers filled with NaN" setup = [LammpsReference, Checkpoints] begin
    ck = load_mace_checkpoint(Checkpoints.fetch(:mpa0))
    # Float64: the LAMMPS targets of "forces and virial match LAMMPS-MACE". Float32: the measured
    # margins of "forces: in-place form, Float32, zero edges, views and errors".
    for (T, ref, tolf, tolv) in ((Float64, :mpa0_f64, 1.0e-6, 1.0e-6), (Float32, :mpa0_f32, 1.5e-4, 1.2e-3))
        m = MACEModel{T}(ck)
        structures = LammpsReference.structures(LammpsReference.load(ref))
        lists = [neighbor_list(T.(s.positions), T.(s.cell), m.r_max) for s in structures]
        # Every array of the workspace and of each of its receiver chunks.
        poison!(a::AbstractArray{<:AbstractFloat}) = fill!(a, NaN)
        poison!(t::Tuple) = foreach(poison!, t)
        poison!(chunks::Vector{<:PureMLIP.Model.ChunkBuffers}) = foreach(c -> foreach(f -> poison!(getfield(c, f)), fieldnames(typeof(c))), chunks)
        poison!(b::PureMLIP.Tensors.ContractionBuffers) = (poison!(b.Z); poison!(b.Y))
        poison!(_) = nothing
        for nchunks in (1, 4)
            elements = unique(reduce(vcat, [s.atomic_numbers for s in structures]))
            ws = MACEWorkspace{T}(m, maximum(nl -> nl.n_atoms, lists), maximum(nl -> nl.n_edges, lists); nchunks, elements)
            for (s, nl) in zip(structures, lists)
                P, C, Z = T.(s.positions), T.(s.cell), s.atomic_numbers
                n = nl.n_atoms
                foreach(f -> poison!(getfield(ws, f)), fieldnames(typeof(ws)))
                @test all(isnan, ws.chunks[end].dx) && all(isnan, ws.chunks[end].L0) && all(isnan, ws.chunks[end].gemm.Z)
                re = mace_energy!(MACEResult{T}(n), ws, m, P, C, Z, nl)
                r = mace_energy_forces!(MACEResult{T}(n), ws, m, P, C, Z, nl)
                # A fresh workspace sized for this structure runs the same arithmetic.
                rf = mace_energy_forces!(MACEResult{T}(n), MACEWorkspace{T}(m, n, nl.n_edges; nchunks, elements = Z), m, P, C, Z, nl)
                @test re.energy == rf.energy && re.node_energies == rf.node_energies
                @test r.energy == rf.energy && r.node_energies == rf.node_energies
                @test r.forces == rf.forces && r.virial == rf.virial && r.stress == rf.stress
                T === Float64 && @test abs(r.energy - s.energy) <= 1.0e-6
                @test maximum(abs, r.forces - s.forces; init = 0.0) <= tolf
                @test maximum(abs, r.virial - s.virial) <= tolv
            end
        end
    end
end

# The constructor builds the contraction matrices of the elements it is given, each once however
# often it is listed; an atom of any other element is an error.
@testitem "forces: contraction matrices of the workspace elements" setup = [LammpsReference, Checkpoints] begin
    ck = load_mace_checkpoint(Checkpoints.fetch(:mpa0))
    s = LammpsReference.structure(LammpsReference.load(:mpa0_f64), "crconi_alloy")
    for T in (Float64, Float32)
        m = MACEModel{T}(ck)
        P, C, Z = T.(s.positions), T.(s.cell), s.atomic_numbers
        n = size(P, 2)
        nl = neighbor_list(P, C, m.r_max)
        @test length(unique(Z)) == 3
        built(ws) = [q for q in eachindex(ws.contraction[2].G) if !isempty(ws.contraction[2].G[q])]
        ws = MACEWorkspace{T}(m, n, nl.n_edges; elements = Z)
        @test built(ws) == sort(unique(m.species[Z .+ 1]))
        @test built(MACEWorkspace{T}(m, n, nl.n_edges; elements = ())) == Int[]
        # The allocating form builds its workspace for the elements of the structure.
        r = mace_energy_forces!(MACEResult{T}(n), ws, m, P, C, Z, nl)
        ra = mace_energy_forces(m, P, C, Z)
        @test ra.energy == r.energy && ra.forces == r.forces && ra.virial == r.virial
        # Memory per element: the forward and pullback matrices of the first product block and
        # the pullback matrices of the second, 153 features by 64, 64 and 16 columns for each of
        # 128 channels: 22,560,768 bytes in Float64 and 11,280,384 in Float32.
        bytes = sum(cm -> sum(sizeof, cm.F) + sum(sizeof, cm.G), ws.contraction)
        @test bytes == 3 * 153 * (64 + 64 + 16) * 128 * sizeof(T)
        no_cr = MACEWorkspace{T}(m, n, nl.n_edges; elements = [27, 28])
        @test_throws "model: the workspace holds no contraction matrices for element 24; pass it in `elements` to the constructor" mace_energy_forces!(
            MACEResult{T}(n), no_cr, m, P, C, Z, nl
        )
    end
    @test_throws "model: element 200 is not in the model's element table" MACEWorkspace{Float64}(MACEModel(ck), 1, 0; elements = [29, 200])
    # A workspace that names no elements cannot be built.
    @test_throws "keyword argument `elements` not assigned" MACEWorkspace{Float64}(MACEModel(ck), 1, 0)
end
