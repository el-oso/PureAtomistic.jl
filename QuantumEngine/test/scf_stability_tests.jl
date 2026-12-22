# The stability analysis of `SCF`: the orbital Hessian–vector product against second central
# differences of the energy on every J/K path, Davidson against the full Hessian, stretched H2 (an
# RHF → UHF instability found and followed), stable cases, Float32 against Float64, generic indexing,
# the errors, and the StrictMode proofs and allocation of the kernels.

@testmodule StabRef begin
    using QuantumEngine
    using QuantumEngine.SCF: SCF, SCFState, resume_scf, HartreeFock, SCFOptions, PackedJK, DirectJK, fock!
    using LinearAlgebra: Diagonal, tr

    export TIGHT, aux_basis, converged_state, shared_state, generators, path_energy, noise, fd_check

    """
    The options of the FD items: `max_iterations = 200` (the O2 triplet in STO-3G is a saddle point
    and converges slowly), `commutator_tol = 1e-9`, `density_tol = 1e-10` and `energy_tol = 2e-12`, the
    1e-12 of the FD bound formula raised above the Float64 floor `32 eps |E|` of the O2 triplet
    (1.0e-12 at the first iteration's |E| = 141.8 Ha).
    """
    const TIGHT = SCFOptions(max_iterations = 200, energy_tol = 2.0e-12, commutator_tol = 1.0e-9, density_tol = 1.0e-10)

    "The vendored oracle-def2-svp-jkfit of `mol` in `T`: fitted Float32 runs need its well-conditioned metric."
    aux_basis(mol, T = Float64) = build_basis(mol, "oracle-def2-svp-jkfit", T; paths = [joinpath(pkgdir(QuantumEngine), "test", "oracle", "basis")])

    """
        converged_state(ref, mol, bs, method; options = TIGHT) -> (r, st)

    The converged result of `method` and its state, left open so that its builder stays usable; the
    caller closes `st`.
    """
    function converged_state(ref, mol, bs, method; options = TIGHT)
        st = SCFState(ref, mol, bs, method; options)
        return resume_scf(st), st
    end

    const STATES = Dict{Tuple, Any}()

    """
        shared_state(name, ref, mol, basis, path, T = Float64) -> (r, st, bs, method)

    The converged state of `mol` (`name` in the cache key) in `basis` on the J/K path named `path`
    (`:PackedJK`, `:DirectJK`, `:RIJ`, `:RIJK` or `:RIK`, the fitted ones on `aux_basis`), at `TIGHT`
    in Float64 and the default options in Float32. It is built once per test process and shared by
    the items, which read it and never close or change it; a product writes only its builder's
    scratch, which holds no result.
    """
    function shared_state(name, ref, mol, basis, path::Symbol, ::Type{T} = Float64) where {T}
        return get!(STATES, (name, ref, basis, path, T)) do
            bs = build_basis(mol, basis, T)
            p = path === :PackedJK ? PackedJK() : path === :DirectJK ? DirectJK() : getfield(SCF, path)(aux_basis(mol, T))
            m = HartreeFock(p)
            r, st = converged_state(ref, mol, bs, m; options = T === Float64 ? TIGHT : SCFOptions{T}())
            (r, st, bs, m)
        end
    end

    """
        generators(r, κ) -> Vector{Matrix}

    The antisymmetric generator `X_σ` of each spin block of `κ` in the layout of
    `orbital_hessian_product!`: `X[a, i] = κ_ia`, `X[i, a] = −κ_ia`.
    """
    function generators(r, κ)
        N = length(r.occupations)
        g = N == 1 ? 2 : 1
        n = size(r.mo_coefficients[1], 2)
        X = [zeros(n, n) for _ in 1:N]
        j = 0
        for σ in 1:N
            o, u = findall(==(g), r.occupations[σ]), findall(iszero, r.occupations[σ])
            for a in u, i in o
                j += 1
                X[σ][a, i] = κ[j]
                X[σ][i, a] = -κ[j]
            end
        end
        return X
    end

    # The energy without the nuclear repulsion of the orbitals `Cs` with occupations `occs`.
    function energy(b, H, Cs, occs)
        P = map((C, o) -> C * Diagonal(o) * C', Cs, occs)
        F = map(_ -> similar(H), P)
        c = fock!(F, b, P, Cs, occs)
        return sum(p -> tr(p * H), P) + c.coulomb + c.exchange + c.xc
    end

    """
        path_energy(kind, r, b, H, X, t; Y = nothing) -> Float64

    The energy along the rotation of `kind` at `t`: `C exp(tX)` for `:rhf_singlet`; the UHF energy
    of `C exp(tX)` (α) and `C exp(−tX)` (β) for `:rhf_triplet`; `C_σ exp(tX_σ)` for `:uhf`. With
    `Y` (one matrix per channel) the orbitals are first rotated by `exp(Y_σ)`.
    """
    function path_energy(kind, r, b, H, X, t; Y = nothing)
        C = isnothing(Y) ? r.mo_coefficients : map((C, y) -> C * exp(y), r.mo_coefficients, Tuple(Y))
        if kind === :rhf_singlet
            return energy(b, H, (C[1] * exp(t * X[1]),), (r.occupations[1],))
        elseif kind === :rhf_triplet
            o = r.occupations[1] ./ 2
            return energy(b, H, (C[1] * exp(t * X[1]), C[1] * exp(-t * X[1])), (o, o))
        end
        return energy(b, H, (C[1] * exp(t * X[1]), C[2] * exp(t * X[2])), r.occupations)
    end

    """
        noise(kind, r, b, H, rng) -> Float64

    The energy noise `δE` of `path_energy` at `t = 0`: the largest change of the energy under three
    random rotations among the occupied orbitals of each channel, which leave the energy unchanged
    in exact arithmetic.
    """
    function noise(kind, r, b, H, rng)
        X0 = [zeros(size(C)) for C in r.mo_coefficients]
        E0 = path_energy(kind, r, b, H, X0, 0.0; Y = X0)
        g = length(r.occupations) == 1 ? 2 : 1
        δ = 0.0
        for _ in 1:3
            Y = map(r.occupations) do occ
                o = findall(==(g), occ)
                A = zeros(length(occ), length(occ))
                A[o, o] = rand(rng, length(o), length(o)) .- 0.5
                A - A'
            end
            δ = max(δ, abs(path_energy(kind, r, b, H, X0, 0.0; Y) - E0))
        end
        return δ
    end

    """
        fd_check(kind, r, b, H, X, q, δE; h = 1e-3) -> (ok, err, bound)

    The FD bound formula on the second derivative: `D(h) = (E(h) − 2E(0) + E(−h))/h²`, the
    Richardson estimate `t = |D(2h) − D(h)|/3` of its truncation error, the rounding `4δE/h²` of the
    quotient, and `ok = |q − D(h)| ≤ 2(t + 4δE/h²)`.
    """
    function fd_check(kind, r, b, H, X, q, δE; h = 1.0e-3)
        E0 = path_energy(kind, r, b, H, X, 0.0)
        D(s) = (path_energy(kind, r, b, H, X, s) - 2 * E0 + path_energy(kind, r, b, H, X, -s)) / s^2
        Dh = D(h)
        t = abs(D(2h) - Dh) / 3
        bound = 2 * (t + 4δE / h^2)
        return abs(q - Dh) <= bound, abs(q - Dh), bound
    end
end

# The product against the second central difference of the energy along `C exp(tκ)` for three random
# unit κ per case, by the FD bound formula of `StabRef.fd_check` (h = 1e-3; δE measured per case by
# `StabRef.noise`), on every J/K path: each path's energy is the one its own builder computes, so the
# density-fitted products are checked against the fitted energies. Water/STO-3G RHF (singlet and
# triplet) and the O2 triplet/STO-3G UHF, oracle-def2-svp-jkfit for the fitted paths.
@testitem "stability: product is the second derivative" setup = [Fixtures, StabRef] begin
    using QuantumEngine.SCF: RestrictedReference, UnrestrictedReference, StabilityWorkspace, orbital_hessian_product!
    using LinearAlgebra: dot, normalize
    using Random: MersenneTwister
    rng = MersenneTwister(4)
    # OH (1.83 bohr) is the open-shell case on RIK.
    oh = Molecule([Atom("O", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, 1.83])]; multiplicity = 2)
    cases = (
        (:water, Fixtures.water(), RestrictedReference(), (:rhf_singlet, :rhf_triplet), (:PackedJK, :DirectJK, :RIJ, :RIJK, :RIK)),
        (:o2, Fixtures.o2_triplet(), UnrestrictedReference(), (:uhf,), (:PackedJK, :DirectJK, :RIJ, :RIJK)),
        (:oh, oh, UnrestrictedReference(), (:uhf,), (:RIK,)),
    )
    bad = Tuple{Symbol, Symbol, Int}[]
    for (name, mol, ref, kinds, paths) in cases, path in paths
        r, st = shared_state(name, ref, mol, "sto-3g", path)
        for kind in kinds
            ws = StabilityWorkspace(r, st.builder; kind)
            m = length(ws.diagonal)
            δE = noise(kind, r, st.builder, st.H, rng)
            for trial in 1:3
                κ = normalize(randn(rng, m))
                q = dot(κ, orbital_hessian_product!(zeros(m), ws, κ))
                ok, err, bound = fd_check(kind, r, st.builder, st.H, generators(r, κ), q, δE)
                ok || println("stability: $(kind) $(path) κᵀHκ = $(q), |error| = $(err), bound $(bound), δE = $(δE)")
                ok || push!(bad, (kind, path, trial))
            end
        end
    end
    @test isempty(bad)
end

# Davidson against the dense Hessian, assembled from the products on the unit vectors, of water/6-31G
# (m = 40 per kind) and the O2 triplet UHF in 6-31G (m = 158): both exceed the 22-vector subspace of
# `nroots = 3`, so Davidson restarts and a root it misses fails the comparison with the three lowest.
# The Ritz values of the three lowest roots lie within the residual tolerance of an eigenvalue (Weyl:
# |θ − λ| ≤ ‖r‖ ≤ tol for a symmetric matrix), plus the rounding of the dense eigensolver, class (b):
# 2m eps ‖H‖_F.
@testitem "stability: davidson against the full hessian" setup = [Fixtures, StabRef] begin
    using QuantumEngine.SCF: RestrictedReference, UnrestrictedReference, StabilityWorkspace, orbital_hessian_product!, stability
    using LinearAlgebra: Symmetric, eigvals, norm
    for (name, mol, ref, kinds) in ((:water, Fixtures.water(), RestrictedReference(), (:rhf_singlet, :rhf_triplet)), (:o2, Fixtures.o2_triplet(), UnrestrictedReference(), (:uhf,)))
        r, st, bs, method = shared_state(name, ref, mol, "6-31g", :PackedJK)
        for kind in kinds
            ws = StabilityWorkspace(r, st.builder; kind)
            m = length(ws.diagonal)
            @test m > 22
            Hm = zeros(m, m)
            for c in 1:m
                e = zeros(m)
                e[c] = 1
                orbital_hessian_product!(view(Hm, :, c), ws, e)
            end
            λ = eigvals(Symmetric((Hm + Hm') / 2))
            rep = stability(r, mol, bs, method; kind, nroots = 3)
            bound = sqrt(eps()) + 2m * eps() * norm(Hm)
            println("stability: $(kind) davidson − dense = $(rep.eigenvalues .- λ[1:3]), $(rep.products) products, asymmetry $(maximum(abs, Hm - Hm'))")
            @test rep.kind === kind
            @test all(abs.(rep.eigenvalues .- λ[1:3]) .<= bound)
            @test rep.stable == (λ[1] >= -sqrt(eps()))
        end
    end
end

# Zn(HCOO)2 RHF in def2-SVP (136 AOs, rotation space of 3724 pairs): the lowest singlet eigenvalues lie
# in a cluster (0.898, 0.920, 1.002 Ha) well below the smallest diagonal entry of the Fock term
# (1.72 Ha). The lowest root converges to `√eps` within 40 products. Runs with a subspace limit small
# enough to restart (more products than the limit) give the same lowest eigenvalue within the sum of
# their residual bounds, 2 `√eps`.
@testitem "stability: davidson with a restarted subspace" setup = [Fixtures, StabRef] begin
    using QuantumEngine.SCF: SCF, RestrictedReference, StabilityWorkspace
    ang = 1 / 0.529177210903
    zn = Molecule(
        [
            Atom("Zn", [0.0, 0.0, 0.0]),
            Atom("O", ang .* [1.95, 0.0, 0.0]), Atom("C", ang .* [2.6, 1.1, 0.0]), Atom("O", ang .* [3.8, 1.1, 0.0]), Atom("H", ang .* [2.1, 2.05, 0.0]),
            Atom("O", ang .* [-1.95, 0.0, 0.0]), Atom("C", ang .* [-2.6, -1.1, 0.0]), Atom("O", ang .* [-3.8, -1.1, 0.0]), Atom("H", ang .* [-2.1, -2.05, 0.0]),
        ]
    )
    bs = build_basis(zn, "def2-svp")
    method = SCF.HartreeFock(SCF.PackedJK())
    # |E| = 2048 Ha puts the energy floor of Float64 at 1.5e-11 Ha, above the TIGHT options of the shared states.
    r, st = converged_state(RestrictedReference(), zn, bs, method; options = SCF.SCFOptions(energy_tol = 1.0e-8))
    try
        # The integrals of the run and blocks of the size `stability` takes for one root.
        ws = StabilityWorkspace(r, st.builder; nmax = 7)
        tol = sqrt(eps())
        rep = SCF._davidson(ws, 1, tol, 40)
        @test rep.products <= 40
        @test rep.eigenvalues[1] ≈ 0.8981739172 atol = 1.0e-8
        for limit in (8, 12)
            small = SCF._davidson(ws, 1, tol, 400, limit)
            @test small.products > limit
            @test abs(small.eigenvalues[1] - rep.eigenvalues[1]) <= 2tol
        end
    finally
        close(st)
    end
end

# H2/6-31G at 4 bohr. The RHF solution has a negative RHF → UHF (triplet) eigenvalue and a positive
# singlet one. An unrestricted run from the default guess stays restricted (equal α and β
# counts give equal densities), finds the same instability as a UHF → UHF one and, with
# `stability = :follow`, reaches the broken-symmetry UHF energy of a run started from localized α
# and β orbitals, with no instability left. Class (a): 1e-8 Ha, the tolerance of the oracle's test of
# two converged runs (`tests/posthf_pw/integration_tests.rs`, as "uhf: h2 equals rhf"), all runs at
# `StabRef.TIGHT`. A restricted run cannot follow the triplet instability and names `run_scf_follow`,
# which does.
@testitem "stability: h2 stretched" setup = [Fixtures, StabRef] begin
    using QuantumEngine.SCF: run_scf, run_scf_follow, stability, RestrictedReference, UnrestrictedReference, HartreeFock,
        DirectJK, DensityGuess, SCFResult
    using QuantumEngine.IO: Logger, Normal
    mol = Molecule([Atom("H", [0.0, 0.0, -2.0]), Atom("H", [0.0, 0.0, 2.0])])
    bs = build_basis(mol, "6-31g")
    m = HartreeFock(DirectJK())
    # `:check` logs the instability and returns the run's result: the reference run of this item.
    io = IOBuffer()
    rr = run_scf(RestrictedReference(), mol, bs, m; options = TIGHT, stability = :check, logger = Logger(io, devnull; verbosity = Normal))
    @test occursin("scf: stability rhf_triplet: lowest eigenvalue -", String(take!(io)))
    trip = stability(rr, mol, bs, m; kind = :rhf_triplet)
    sing = stability(rr, mol, bs, m; kind = :rhf_singlet)
    println("stability: h2 4 bohr, triplet $(trip.eigenvalues[1]), singlet $(sing.eigenvalues[1])")
    @test !trip.stable && trip.eigenvalues[1] < 0
    @test sing.stable
    C = rr.mo_coefficients[1]
    Cα, Cβ = copy(C), copy(C)
    Cα[:, 1], Cα[:, 2] = (C[:, 1] + C[:, 2]) / sqrt(2), (C[:, 1] - C[:, 2]) / sqrt(2)
    Cβ[:, 1], Cβ[:, 2] = Cα[:, 2], Cα[:, 1]
    o = [1.0, 0.0, 0.0, 0.0]
    g = DensityGuess((Cα * (o .* Cα'), Cβ * (o .* Cβ')), (Cα, Cβ), (o, copy(o)))
    rbs = run_scf(UnrestrictedReference(), mol, bs, m; options = TIGHT, guess = g)
    io = IOBuffer()
    rf = run_scf(UnrestrictedReference(), mol, bs, m; options = TIGHT, stability = :follow, logger = Logger(io, devnull; verbosity = Normal))
    log = String(take!(io))
    println("stability: h2 4 bohr, E(RHF) = $(rr.energy), E(UHF, followed) − E(UHF, broken symmetry) = $(rf.energy - rbs.energy)")
    @test occursin("scf: stability uhf: lowest eigenvalue -", log)
    @test occursin("scf: following the instability", log)
    @test abs(rf.energy - rbs.energy) <= 1.0e-8
    @test rf.energy < rr.energy - 1.0e-3
    @test stability(rf, mol, bs, m).stable
    @test_throws "use run_scf_follow" run_scf(RestrictedReference(), mol, bs, m; options = TIGHT, stability = :follow)
    # `run_scf_follow` starts restricted, finds the instability in the UHF form of the result, logs the
    # switch and returns the followed UHF solution.
    io = IOBuffer()
    ru = run_scf_follow(mol, bs, m; options = TIGHT, logger = Logger(io, devnull; verbosity = Normal))
    log = String(take!(io))
    @test ru isa SCFResult{UnrestrictedReference, 2, Float64}
    @test occursin("switching to UHF", log)
    @test abs(ru.energy - rbs.energy) <= 1.0e-8
    @test stability(ru, mol, bs, m).stable
    @test_throws "stability: still unstable after 0 follows" run_scf(UnrestrictedReference(), mol, bs, m; options = TIGHT, stability = :follow, max_follow = 0)
end

# Water/6-31G RHF (singlet and triplet) and the O2 triplet/6-31G UHF are stable, the degenerate
# open π* pair of O2 included (no spurious negative eigenvalue). On water/STO-3G (stable), `:check`
# and `:follow` return the result of the run without the analysis (`==`, the same computation) and
# log both restricted reports without following, and `run_scf_follow` returns it in UHF form. On the
# O2 triplet/STO-3G UHF (unstable), `:check` returns the result unchanged and logs the UHF report.
@testitem "stability: stable cases" setup = [Fixtures, StabRef] begin
    using QuantumEngine.SCF: run_scf, run_scf_follow, stability, RestrictedReference, UnrestrictedReference, SCFResult
    using QuantumEngine.IO: Logger, Normal
    water, o2 = Fixtures.water(), Fixtures.o2_triplet()
    rw, _, bw, m = shared_state(:water, RestrictedReference(), water, "6-31g", :PackedJK)
    ro, _, bo, _ = shared_state(:o2, UnrestrictedReference(), o2, "6-31g", :PackedJK)
    for (r, mol, bs, kind) in ((rw, water, bw, :rhf_singlet), (rw, water, bw, :rhf_triplet), (ro, o2, bo, :uhf))
        rep = stability(r, mol, bs, m; kind, nroots = 2)
        println("stability: $(kind) lowest eigenvalues $(rep.eigenvalues), $(rep.products) products")
        @test rep.stable && rep.eigenvalues[1] > 0
        @test size(rep.vectors, 2) == 2
    end
    rs, _, bs, _ = shared_state(:water, RestrictedReference(), water, "sto-3g", :PackedJK)
    for stab in (:check, :follow)
        io = IOBuffer()
        rc = run_scf(RestrictedReference(), water, bs, m; options = TIGHT, stability = stab, logger = Logger(io, devnull; verbosity = Normal))
        log = String(take!(io))
        @test rc.energy == rs.energy
        @test occursin("scf: stability rhf_singlet", log) && occursin("scf: stability rhf_triplet", log)
        @test !occursin("following", log)
    end
    # A stable restricted solution comes back from `run_scf_follow` in UHF form, unchanged.
    io = IOBuffer()
    ru = run_scf_follow(water, bs, m; options = TIGHT, logger = Logger(io, devnull; verbosity = Normal))
    @test ru isa SCFResult{UnrestrictedReference, 2, Float64}
    @test ru.energy == rs.energy
    @test ru.density[1] == ru.density[2] == rs.density[1] / 2
    @test ru.mo_coefficients[1] == rs.mo_coefficients[1]
    @test ru.occupations[1] == rs.occupations[1] / 2
    @test !occursin("switching", String(take!(io)))
    ro3, _, bo3, _ = shared_state(:o2, UnrestrictedReference(), o2, "sto-3g", :PackedJK)
    io = IOBuffer()
    rc = run_scf(UnrestrictedReference(), o2, bo3, m; options = TIGHT, stability = :check, logger = Logger(io, devnull; verbosity = Normal))
    @test rc.energy == ro3.energy
    @test occursin("scf: stability uhf: lowest eigenvalue -", String(take!(io)))
end

# Float32 against Float64 on water/STO-3G RHF and the O2 triplet/STO-3G UHF, each analysis at its
# own converged result. Class (c): the measured largest difference of the lowest eigenvalue is
# written below, the tolerance about 17 times it.
@testitem "stability: float32" setup = [Fixtures, StabRef] begin
    using QuantumEngine.SCF: stability, RestrictedReference, UnrestrictedReference, StabilityReport
    for (name, mol, ref, kinds) in ((:water, Fixtures.water(), RestrictedReference(), (:rhf_singlet, :rhf_triplet)), (:o2, Fixtures.o2_triplet(), UnrestrictedReference(), (:uhf,)))
        r64, _, b64, m = shared_state(name, ref, mol, "sto-3g", :PackedJK)
        r32, _, b32, _ = shared_state(name, ref, mol, "sto-3g", :PackedJK, Float32)
        for kind in kinds
            a, b = stability(r64, mol, b64, m; kind), stability(r32, mol, b32, m; kind)
            @test b isa StabilityReport{Float32}
            d = abs(Float64(b.eigenvalues[1]) - a.eigenvalues[1])
            println("stability: float32 $(kind), lowest eigenvalue $(a.eigenvalues[1]), |Float32 − Float64| = $(d)")
            # Class (c): about 17 times the largest measured difference, 1.17e-5 (O2 UHF, STO-3G).
            @test d <= 2.0e-4
            @test b.stable == a.stable
        end
    end
end

# `κ` and `Hκ` as views and OffsetArrays give `==` results: they are read and written through their
# axes in the same order.
@testitem "stability: generic indexing" setup = [Fixtures, StabRef] begin
    using QuantumEngine.SCF: UnrestrictedReference, StabilityWorkspace, orbital_hessian_product!
    using OffsetArrays: OffsetArray
    mol = Fixtures.o2_triplet()
    r, st = shared_state(:o2, UnrestrictedReference(), mol, "sto-3g", :PackedJK)
    ws = StabilityWorkspace(r, st.builder)
    m = length(ws.diagonal)
    κ = collect(range(-1.0, 1.0; length = m))
    ref = orbital_hessian_product!(zeros(m), ws, κ)
    big = zeros(m + 3)
    @test orbital_hessian_product!(view(big, 2:(m + 1)), ws, view([0.0; κ], 2:(m + 1))) == ref
    @test parent(orbital_hessian_product!(OffsetArray(zeros(m), -4), ws, OffsetArray(copy(κ), 7))) == ref
end

@testitem "stability: errors" setup = [Fixtures, StabRef] begin
    using QuantumEngine.SCF: SCF, run_scf, stability, RestrictedReference, UnrestrictedReference, WithField, SCFOptions,
        SCFResult, EnergyComponents, StabilityWorkspace, orbital_hessian_product!
    using StaticArrays: SVector
    mol = Fixtures.water()
    r, st, bs, m = shared_state(:water, RestrictedReference(), mol, "sto-3g", :PackedJK)
    c = r.energy_components
    ks = SCFResult(
        r.reference, r.energy, r.iterations, r.density, r.fock, r.mo_coefficients, r.mo_energies, r.occupations, r.n_alpha,
        r.n_beta, EnergyComponents{Float64}(c.one_electron, c.coulomb, c.exchange, -1.0, 0.0, 0.0, 0.0, 0.0, 0.0, c.nuclear),
        r.history,
    )
    @test_throws "scf: a Kohn–Sham result needs the response of its exchange-correlation kernel" stability(ks, mol, bs, m)
    @test_throws "scf: a Kohn–Sham result needs the response of its exchange-correlation kernel" StabilityWorkspace(ks, st.builder)
    @test_throws "scf: stability kind = :uhf does not apply" stability(r, mol, bs, m; kind = :uhf)
    @test_throws "scf: stability kind = :rohf does not apply" stability(r, mol, bs, m; kind = :rohf)
    @test_throws "scf: stability needs nroots ≥ 1" stability(r, mol, bs, m; nroots = 0)
    @test_throws "scf: stability needs nroots ≤ 10" stability(r, mol, bs, m; nroots = 11)
    @test_throws "scf: stability needs a finite positive tol" stability(r, mol, bs, m; tol = NaN)
    @test_throws "scf: stability needs max_products ≥ 1" stability(r, mol, bs, m; max_products = 0)
    @test_throws "stability: Davidson not converged within max_products = 1" stability(r, mol, bs, m; nroots = 2, max_products = 1)
    @test_throws "scf: the stability analysis is built for HartreeFock and KohnSham, got WithField" stability(r, mol, bs, WithField(m, SVector(0.0, 0.0, 0.01)))
    smeared = run_scf(RestrictedReference(), mol, bs, m; options = SCFOptions(smearing = :fermi_dirac, smearing_width = 0.1))
    @test_throws "scf: the stability analysis needs occupations of 0 or 2 (no smearing)" stability(smeared, mol, bs, m)
    ws = StabilityWorkspace(r, st.builder)
    fst = SCF.SCFState(RestrictedReference(), mol, bs, WithField(m, SVector(0.0, 0.0, 0.01)))
    @test_throws "scf: the Newton iteration is built for Hartree–Fock builders, got FieldBuilder" SCF._response_jk!(SCF._RunResponse(st.builder, 7, (5,), (2,)), ws, fst.builder)
    close(fst)
    κ = zeros(10)
    @test_throws "scf: orbital_hessian_product! needs κ and Hκ of length 10, got 9 and 10" orbital_hessian_product!(zeros(10), ws, zeros(9))
    @test_throws "scf: orbital_hessian_product! needs Hκ and κ that share no memory" orbital_hessian_product!(κ, ws, κ)
    @test_throws "scf: stability must be :none, :check or :follow, got :yes" run_scf(RestrictedReference(), mol, bs, m; stability = :yes)
    @test_throws "scf: max_follow must be ≥ 0, got -1" run_scf(RestrictedReference(), mol, bs, m; stability = :follow, max_follow = -1)
    @test_throws "scf: the stability analysis is built for HartreeFock and KohnSham, got WithField" run_scf(RestrictedReference(), mol, bs, WithField(m, SVector(0.0, 0.0, 0.01)); stability = :check)
    @test_throws "scf: stability_max_products must be ≥ 1, got 0" run_scf(RestrictedReference(), mol, bs, m; stability = :check, stability_max_products = 0)
    @test_throws "raise `max_products` of `stability` or `stability_max_products` of `run_scf`" run_scf(
        RestrictedReference(), mol, bs, m; stability = :check, stability_max_products = 1
    )
    @test_throws "scf: max_follow must be ≥ 0, got -1" SCF.run_scf_follow(mol, bs, m; max_follow = -1)
    o2 = Fixtures.o2_triplet()
    u, ust, ubs, _ = shared_state(:o2, UnrestrictedReference(), o2, "sto-3g", :PackedJK)
    rohf, rst, _, _ = shared_state(:o2, SCF.RestrictedOpenReference(), o2, "sto-3g", :PackedJK)
    msg = "scf: run_scf takes no stability request for a restricted open-shell run: call `stability` on its result"
    @test_throws "scf: stability kind = :uhf does not apply: a RestrictedOpenReference result takes :rohf" stability(rohf, o2, ubs, m; kind = :uhf)
    @test_throws "scf: a restricted open-shell result takes a ROHFStabilityWorkspace, not a StabilityWorkspace" StabilityWorkspace(rohf, ust.builder)
    @test_throws msg SCF._analyze(rohf, nothing, rohf.fock, :check, 200, o2, ubs, SCFOptions(), QuantumEngine.IO.Logger(devnull, devnull))
    @test_throws msg run_scf(SCF.RestrictedOpenReference(), o2, ubs, m; stability = :check)
    @test_throws "scf: stability kind = :rohf does not apply" stability(u, o2, ubs, m; kind = :rohf)
    rws = SCF.ROHFStabilityWorkspace(rohf, rst.builder)
    mk = length(rws.diagonal)
    @test_throws "scf: orbital_hessian_product! needs κ and Hκ of length $(mk), got $(mk - 1) and $(mk)" orbital_hessian_product!(zeros(mk), rws, zeros(mk - 1))
    κr = zeros(mk)
    @test_throws "scf: orbital_hessian_product! needs Hκ and κ that share no memory" orbital_hessian_product!(κr, rws, κr)
    ks_r = SCFResult{SCF.RestrictedOpenReference, 2, Float64}(
        rohf.reference, rohf.energy, rohf.iterations, rohf.density, rohf.fock, rohf.mo_coefficients, rohf.mo_energies,
        rohf.occupations, rohf.n_alpha, rohf.n_beta,
        EnergyComponents{Float64}(0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0), rohf.history,
    )
    @test_throws "not implemented (10 §ROKS stability)" stability(ks_r, o2, ubs, m)
    @test_throws "not implemented (10 §ROKS stability)" SCF.ROHFStabilityWorkspace(ks_r, ust.builder)
    # The pair spaces need one orbital set and leading occupations.
    with(; mo_coefficients = rohf.mo_coefficients, occupations = rohf.occupations) = SCFResult{SCF.RestrictedOpenReference, 2, Float64}(
        rohf.reference, rohf.energy, rohf.iterations, rohf.density, rohf.fock, mo_coefficients, rohf.mo_energies,
        occupations, rohf.n_alpha, rohf.n_beta, rohf.energy_components, rohf.history,
    )
    C = rohf.mo_coefficients[1]
    @test_throws "a restricted open-shell result needs one orbital set in both channels" SCF.ROHFStabilityWorkspace(
        with(; mo_coefficients = (C, C[:, [2, 1, 3:end...]])), rst.builder
    )
    @test_throws "needs the first 9 orbitals of channel 1 occupied and no other" SCF.ROHFStabilityWorkspace(
        with(; occupations = (reverse(rohf.occupations[1]), rohf.occupations[2])), rst.builder
    )
    @test_throws "needs the first 7 orbitals of channel 2 occupied and no other" SCF.ROHFStabilityWorkspace(
        with(; occupations = (rohf.occupations[1], reverse(rohf.occupations[2]))), rst.builder
    )
end

# The restricted open-shell product against the second central difference of the ROHF energy along
# `C exp(tX)` (`X[q, p] = κ_pq` over the closed–open, closed–virtual and open–virtual pairs; the
# vector layout of `orbital_hessian_product!`), three random unit κ per case by the FD bound formula
# of `StabRef.fd_check` (h = 1e-3). δE is the largest energy change under three random rotations
# within the closed, within the open and within the virtual space, which leave both densities unchanged.
# The first path of each case is also checked at a rotated, non-stationary point, where the product is
# exact because its Fock term uses the full Fock matrices.
@testitem "stability: rohf product is the second derivative" setup = [Fixtures, StabRef] begin
    using QuantumEngine.SCF: RestrictedOpenReference, ROHFStabilityWorkspace, orbital_hessian_product!
    using LinearAlgebra: dot, normalize
    using Random: MersenneTwister
    rng = MersenneTwister(4)
    cases = (
        (:o2, Fixtures.o2_triplet(), (:PackedJK, :DirectJK, :RIJK)),
        (:oh, Fixtures.oh_radical(), (:DirectJK, :RIJ, :RIK)),
    )
    for (name, mol, paths) in cases, path in paths, variant in (path === first(paths) ? (:stationary, :rotated) : (:stationary,))
        r, st = shared_state(name, RestrictedOpenReference(), mol, "sto-3g", path)
        if variant === :rotated
            # The converged orbitals rotated by exp(K), K a fixed antisymmetric matrix coupling every pair
            # of orbitals: a point where the energy gradient does not vanish.
            nao = size(r.mo_coefficients[1], 1)
            K = [i < j ? 0.05 * sin(3i + 7j) : (i > j ? -0.05 * sin(3j + 7i) : 0.0) for i in 1:nao, j in 1:nao]
            C2 = r.mo_coefficients[1] * exp(K)
            P = (C2[:, 1:r.n_alpha] * C2[:, 1:r.n_alpha]', C2[:, 1:r.n_beta] * C2[:, 1:r.n_beta]')
            r = typeof(r)(
                r.reference, r.energy, r.iterations, P, r.fock, (C2, C2), r.mo_energies, r.occupations, r.n_alpha, r.n_beta,
                r.energy_components, r.history,
            )
        end
        ws = ROHFStabilityWorkspace(r, st.builder)
        nc, no, nv = ws.nc, ws.no, ws.nv
        n = nc + no + nv
        m = length(ws.diagonal)
        @test m == nc * no + nc * nv + no * nv
        C = r.mo_coefficients[1]
        E(Y) = StabRef.energy(st.builder, st.H, (C * exp(Y), C * exp(Y)), r.occupations)
        space(p) = p <= nc ? 1 : (p <= nc + no ? 2 : 3)
        function generator(κ)
            X = zeros(n, n)
            j = 0
            for (s1, s2) in ((1, 2), (1, 3), (2, 3)), q in 1:n, p in 1:n
                (space(p) == s1 && space(q) == s2) || continue
                j += 1
                X[q, p] = κ[j]
                X[p, q] = -κ[j]
            end
            return X
        end
        E0 = E(zeros(n, n))
        δE = 0.0
        for _ in 1:3
            Y = zeros(n, n)
            for sp in 1:3
                idx = findall(p -> space(p) == sp, 1:n)
                A = randn(rng, length(idx), length(idx))
                Y[idx, idx] = A - A'
            end
            δE = max(δE, abs(E(Y) - E0))
        end
        slope = 0.0
        bad = Int[]
        for trial in 1:3
            κ = normalize(randn(rng, m))
            X = generator(κ)
            q = dot(κ, orbital_hessian_product!(zeros(m), ws, κ))
            D(h) = (E(h * X) - 2 * E0 + E(-h * X)) / h^2
            Dh = D(1.0e-3)
            bound = 2 * (abs(D(2.0e-3) - Dh) / 3 + 4δE / 1.0e-3^2)
            ok = abs(q - Dh) <= bound
            ok || println("stability: rohf $(name) $(path) $(variant) κᵀHκ = $(q), D(h) = $(Dh), bound $(bound), δE = $(δE)")
            ok || push!(bad, trial)
            slope = max(slope, abs(E(1.0e-3 * X) - E(-1.0e-3 * X)) / 2.0e-3)
        end
        @test isempty(bad)
        # The rotated point is not stationary: the product is exact there, not only at a minimum.
        variant === :rotated && @test slope > 1.0e-2
    end
end

# The restricted open-shell product reads and writes `κ` and `Hκ` through their axes: views and
# OffsetArrays give `==` results.
@testitem "stability: rohf generic indexing" setup = [Fixtures, StabRef] begin
    using QuantumEngine.SCF: RestrictedOpenReference, ROHFStabilityWorkspace, orbital_hessian_product!
    using OffsetArrays: OffsetArray
    r, st = shared_state(:o2, RestrictedOpenReference(), Fixtures.o2_triplet(), "sto-3g", :PackedJK)
    ws = ROHFStabilityWorkspace(r, st.builder)
    m = length(ws.diagonal)
    κ = collect(range(-1.0, 1.0; length = m))
    ref = orbital_hessian_product!(zeros(m), ws, κ)
    big = zeros(m + 3)
    @test orbital_hessian_product!(view(big, 2:(m + 1)), ws, view([0.0; κ], 2:(m + 1))) == ref
    @test parent(orbital_hessian_product!(OffsetArray(zeros(m), -4), ws, OffsetArray(copy(κ), 7))) == ref
end

# O2/6-31G. The aufbau ROHF run from the GWH guess stops at a stationary point 8.9e-4 Ha above the
# lowest one (the item "rohf: independent reference" of the ROHF run tests); it is a saddle point, with a
# degenerate pair of negative eigenvalues (the two components of the open π* pair rotating into the
# closed π shell), so the rotations within the open pair, which are excluded, produce no spurious mode.
# The lowest point, reached from rotated orbitals, is stable; its lowest eigenvalue is zero up to the
# residual of the run (the rotation of the molecule about its axis rotates the πx and πy components of
# the closed and open shells together). Davidson against the dense Hessian of m = 95 at the saddle point.
#
# Derived tolerances: Davidson's Ritz values lie within its residual tolerance √eps of an eigenvalue
# (Weyl), plus the rounding 2k eps ‖H‖ of the dense eigensolver; the dense product's asymmetry is
# bounded by that rounding alone. Measured pins, with the values measured on the Float64 run
# (check-bounds yes): saddle eigenvalues −0.04896, −0.04896 (equal to 1.0e-16) and 0.3312, so the pins
# `< −1e-2` and the degenerate pair within `bound`; asymmetry 2.3e-13; the energy gap to the lowest
# point 8.9e-4 Ha, pinned `> 8e-4`; the lowest point's eigenvalues −1.4e-9 (zero mode; pinned
# `|λ₁| ≤ 1e-7`, about 70 times the measurement, a margin over the 1e-9 commutator tolerance of the
# run) and 0.094 (pinned `> 0.05`).
@testitem "stability: rohf o2" setup = [Fixtures, StabRef] begin
    using QuantumEngine.SCF: RestrictedOpenReference, ROHFStabilityWorkspace, orbital_hessian_product!, stability,
        run_scf, SCFOptions, DensityGuess, HartreeFock, DirectJK
    using QuantumEngine.Integrals: overlap
    using LinearAlgebra: Symmetric, eigvals, norm
    mol = Fixtures.o2_triplet()
    r, st, bs, m = shared_state(:o2, RestrictedOpenReference(), mol, "6-31g", :DirectJK)
    ws = ROHFStabilityWorkspace(r, st.builder)
    k = length(ws.diagonal)
    @test k == 95
    Hm = zeros(k, k)
    for c in 1:k
        e = zeros(k)
        e[c] = 1
        orbital_hessian_product!(view(Hm, :, c), ws, e)
    end
    # Davidson's Ritz values lie within its residual tolerance √eps of an eigenvalue (Weyl), plus the
    # rounding 2k eps ‖H‖ of the dense eigensolver.
    rounding = 2k * eps() * norm(Hm)
    bound = sqrt(eps()) + rounding
    @test maximum(abs, Hm - Hm') <= rounding
    λ = eigvals(Symmetric((Hm + Hm') / 2))
    rep = stability(r, mol, bs, m; nroots = 3)
    # The preconditioner is the Fock term of the pair, independent of the product.
    nc, na = r.n_beta, r.n_alpha
    dσ(σ, p) = p <= (σ == 1 ? na : nc) ? 1 : 0
    pairs = [(p, q) for q in (nc + 1):na for p in 1:nc]
    append!(pairs, [(p, q) for q in (na + 1):bs.nao for p in 1:nc])
    append!(pairs, [(p, q) for q in (na + 1):bs.nao for p in (nc + 1):na])
    expected = [2 * sum((dσ(σ, p) - dσ(σ, q)) * (ws.Ft[σ][q, q] - ws.Ft[σ][p, p]) for σ in 1:2) for (p, q) in pairs]
    @test ws.diagonal ≈ expected rtol = 1.0e-13
    println("stability: rohf o2 saddle eigenvalues $(rep.eigenvalues) (dense $(λ[1:3])), $(rep.products) products, asymmetry $(maximum(abs, Hm - Hm'))")
    @test rep.kind === :rohf
    @test all(abs.(rep.eigenvalues .- λ[1:3]) .<= bound)
    @test !rep.stable
    @test rep.eigenvalues[1] < -1.0e-2
    @test abs(rep.eigenvalues[1] - rep.eigenvalues[2]) <= bound
    @test rep.eigenvalues[3] > 0
    # The lowest stationary point.
    n = bs.nao
    K = [i < j ? 0.1 * sin(3i + 7j) : (i > j ? -0.1 * sin(3j + 7i) : 0.0) for i in 1:n, j in 1:n]
    C = r.mo_coefficients[1] * exp(K)
    oa, ob = [Float64(k <= 9) for k in 1:n], [Float64(k <= 7) for k in 1:n]
    guess = DensityGuess((C[:, 1:9] * C[:, 1:9]', C[:, 1:7] * C[:, 1:7]'), (C, C), (oa, ob))
    o = SCFOptions(energy_tol = 2.0e-12, commutator_tol = 1.0e-9, density_tol = 1.0e-10, max_iterations = 600, diis = :none, damping = 0.3)
    low = run_scf(RestrictedOpenReference(), mol, bs, m; options = o, guess)
    @test r.energy - low.energy > 8.0e-4
    rl = stability(low, mol, bs, m; nroots = 3)
    println("stability: rohf o2 lowest point eigenvalues $(rl.eigenvalues), $(rl.products) products")
    @test rl.stable
    @test all(rl.eigenvalues .> -sqrt(eps()))
    @test abs(rl.eigenvalues[1]) <= 1.0e-7
    @test rl.eigenvalues[2] > 0.05
end

# A closed shell has the closed–virtual rotation space alone, and the ROHF energy is the RHF energy
# there: the dense Hessians of the singlet RHF kind and of ROHF have the same eigenvalues (the
# orbitals agree up to the sign of a column, which changes the vectors but not the spectrum), to the
# square root of eps times the norm.
@testitem "stability: rohf closed shell" setup = [Fixtures, StabRef] begin
    using QuantumEngine.SCF: RestrictedOpenReference, RestrictedReference, ROHFStabilityWorkspace, StabilityWorkspace,
        orbital_hessian_product!
    using LinearAlgebra: Symmetric, eigvals, norm
    mol = Fixtures.water()
    rr, str = shared_state(:water, RestrictedReference(), mol, "sto-3g", :PackedJK)
    ro, sto = shared_state(:water, RestrictedOpenReference(), mol, "sto-3g", :PackedJK)
    wr = StabilityWorkspace(rr, str.builder; kind = :rhf_singlet)
    wo = ROHFStabilityWorkspace(ro, sto.builder)
    @test wo.no == 0 && length(wo.diagonal) == length(wr.diagonal)
    function dense(ws)
        m = length(ws.diagonal)
        H = zeros(m, m)
        for c in 1:m
            e = zeros(m)
            e[c] = 1
            orbital_hessian_product!(view(H, :, c), ws, e)
        end
        return Symmetric((H + H') / 2)
    end
    Hr, Ho = dense(wr), dense(wo)
    @test maximum(abs, eigvals(Ho) .- eigvals(Hr)) <= sqrt(eps()) * norm(Hr)
end

# The products of the running builder, which the Newton iteration takes, are those of the block response on every J/K path:
# the same matrices up to the order of their sums, and for the fitted exchange the factors `U Uᵀ − W Wᵀ`, whose rounding is
# that of `C_o C_oᵀ`.
@testitem "stability: running builder equals block response" setup = [Fixtures, StabRef] begin
    using QuantumEngine.SCF: SCF, UnrestrictedReference, StabilityWorkspace, orbital_hessian_product!, products!
    using Random: MersenneTwister
    mol = Fixtures.o2_triplet()
    for path in (:PackedJK, :DirectJK, :RIJ, :RIJK, :RIK)
        r, st = shared_state(:o2, UnrestrictedReference(), mol, "sto-3g", path)
        ws = StabilityWorkspace(r, st.builder; nmax = 2)
        F = SCF._result_fock(r, st.builder)
        n, no = size(F[1], 1), (9, 7)
        run = SCF._stability_workspace(SCF._RunResponse(st.builder, n, no, n .- no), :uhf, F, r.mo_coefficients, r.occupations)
        m = length(ws.diagonal)
        @test ws.diagonal == run.diagonal
        V = rand(MersenneTwister(5), m, 3) .- 0.5
        A = products!(zeros(m, 3), ws, V)
        for k in 1:3
            # A column of a block and the product of one vector go through other blocks of the same sums.
            x = orbital_hessian_product!(zeros(m), ws, V[:, k])
            y = orbital_hessian_product!(zeros(m), run, V[:, k])
            scale = maximum(abs, x)
            @test maximum(abs, A[:, k] - x) <= 1.0e-13 * scale
            @test maximum(abs, y - x) <= 1.0e-10 * scale
        end
    end
end

# A restricted result has the same two forms of its singlet and triplet products.
@testitem "stability: running builder of a restricted result" setup = [Fixtures, StabRef] begin
    using QuantumEngine.SCF: SCF, RestrictedReference, StabilityWorkspace, orbital_hessian_product!
    using Random: MersenneTwister
    for path in (:PackedJK, :RIK), kind in (:rhf_singlet, :rhf_triplet)
        r, st = shared_state(:water, RestrictedReference(), Fixtures.water(), "sto-3g", path)
        ws = StabilityWorkspace(r, st.builder; kind)
        run = SCF._running_workspace(r, st.builder, kind, SCF._result_fock(r, st.builder))
        m = length(ws.diagonal)
        v = rand(MersenneTwister(6), m) .- 0.5
        x, y = orbital_hessian_product!(zeros(m), ws, v), orbital_hessian_product!(zeros(m), run, v)
        @test maximum(abs, y - x) <= 1.0e-10 * maximum(abs, x)
    end
end

# A memory limit below the fitted three-center integrals makes the `RIContext` form them in each product; the analysis then keeps the
# workers of the builder. Its eigenvalues are those of the integrals in memory, for each path, reference and worker count. Four hydrogen
# atoms with many functions each make those integrals the largest array of the run. The residual `tol` bounds each eigenvalue to `tol` of the exact one.
@testitem "stability: fitted integrals beyond the memory limit" setup = [Fixtures, StabRef] tags = [:checks] begin
    using QuantumEngine.SCF: SCF, RestrictedReference, UnrestrictedReference, HartreeFock, KohnSham, RIJ, RIK, RIJK, SCFOptions, run_scf, stability
    using QuantumEngine.DFT: resolve_functional, grid_level_spec
    using Base.Threads: nthreads
    h4 = Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("H", [1.4, 0.1, 0.0]), Atom("H", [0.2, 2.6, 0.3]), Atom("H", [1.5, 2.9, -0.4])])
    cation = Molecule(h4.atoms; charge = 1, multiplicity = 2)
    bs, aux, tol = build_basis(h4, "6-31g**"), build_basis(h4, "def2-universal-jkfit"), 1.0e-7
    limit = bs.nao * (bs.nao + 1) ÷ 2 * aux.nao * sizeof(Float64) - 1
    options(limit, nworkers) = SCFOptions{Float64}(; memory_limit_bytes = limit, nworkers, energy_tol = 1.0e-11, commutator_tol = 1.0e-9)
    grid = grid_level_spec(1)
    ks(xc) = path -> KohnSham(resolve_functional(Val(xc), Float64), path; grid)
    for (method, paths) in ((HartreeFock, (RIJ, RIK, RIJK)), (ks(:pbe), (RIJ, RIJK)), (ks(:pbe0), (RIJ,))), path in paths
        m = method(path(aux))
        for (ref, mol) in ((RestrictedReference(), h4), (UnrestrictedReference(), cation))
            r = run_scf(ref, mol, bs, m; options = options(2^31, 1))
            λ = stability(r, mol, bs, m; tol, options = options(2^31, 1)).eigenvalues[1]
            for nworkers in 1:min(2, nthreads())
                @test stability(r, mol, bs, m; tol, options = options(limit, nworkers)).eigenvalues[1] ≈ λ atol = 2tol
            end
        end
    end
    # A run checks its own result on the same path, and a hybrid functional with a fitted exchange is refused before its SCF.
    r = run_scf(RestrictedReference(), h4, bs, HartreeFock(RIJK(aux)); options = options(limit, min(2, nthreads())), stability = :check)
    @test r.energy < 0
    @test_throws "scf: the fitted exchange of the response needs an in-core RIContext" run_scf(
        RestrictedReference(), h4, bs, ks(:pbe0)(RIJK(aux)); options = options(limit, 1), stability = :check,
    )
    @test_throws "scf: a Hartree–Fock result needs the stability analysis with HartreeFock, got KohnSham" stability(r, h4, bs, ks(:pbe)(RIJ(aux)))
end

# The Kohn–Sham Hessian against second differences of the Kohn–Sham energy along `C exp(tκ)`, by the checks of
# "stability: product is the second derivative", with the exchange-correlation energy on the run's grid.
@testmodule StabKS begin
    using Test
    using QuantumEngine
    using QuantumEngine.SCF: SCFState, KohnSham, PackedJK, StabilityWorkspace, orbital_hessian_product!, resume_scf
    using QuantumEngine.DFT: resolve_functional, grid_level_spec, XCSecondWorkspace, XCSpec
    using ..StabRef: TIGHT, generators, noise, fd_check
    using LinearAlgebra: dot, norm

    export ks_state, second_derivative

    function ks_state(ref, mol, xc; basis = "sto-3g", options = TIGHT)
        bs = build_basis(mol, basis)
        m = KohnSham(resolve_functional(Val(xc), Float64), PackedJK(); grid = grid_level_spec(1))
        st = SCFState(ref, mol, bs, m; options)
        return resume_scf(st), st, bs, m
    end

    function second_derivative(ref, mol, xc, kinds, rng)
        r, st, bs, _ = ks_state(ref, mol, xc)
        t = st.builder.xc.ws
        kernel = XCSecondWorkspace(XCSpec(t.name, t.job.f, t.family), t.job.grid, bs, mol)
        for kind in kinds
            ws = StabilityWorkspace(r, st.builder; kind, xc = kernel)
            δE = noise(kind, r, st.builder, st.H, rng)
            for _ in 1:2
                κ = rand(rng, length(ws.diagonal)) .- 0.5
                κ ./= norm(κ)
                q = dot(κ, orbital_hessian_product!(zeros(length(κ)), ws, κ))
                ok, err, bound = fd_check(kind, r, st.builder, st.H, generators(r, κ), q, δE; h = 1.0e-2)
                println("ks stability: ", xc, " ", kind, ", κᵀHκ ", q, ", difference ", err, ", bound ", bound)
                @test ok
                # A Hessian without the kernel or with another exchange fraction is far outside the bound.
                @test bound <= 1.0e-3 * abs(q)
            end
        end
        close(kernel)
        close(st)
        return nothing
    end
end

@testitem "ks stability: second derivative" tags = [:checks] setup = [Fixtures, StabRef, StabKS] begin
    using QuantumEngine.SCF: RestrictedReference, UnrestrictedReference
    using Random: MersenneTwister
    rng = MersenneTwister(8)
    water = Fixtures.water()
    for xc in (:lda, :pbe, :pbe0, :tpss)
        second_derivative(RestrictedReference(), water, xc, (:rhf_singlet, :rhf_triplet), rng)
    end
    second_derivative(UnrestrictedReference(), Molecule(water.atoms; charge = 1, multiplicity = 2), :pbe0, (:uhf,), rng)
end

# PBE hydrogen: stable at 1.4 bohr; at 6 bohr the restricted solution has a negative triplet eigenvalue, which
# `run_scf_follow` follows to an unrestricted solution of lower energy, stable in turn.
@testitem "ks stability: h2" setup = [Fixtures, StabRef, StabKS] begin
    using QuantumEngine.SCF: RestrictedReference, run_scf_follow, stability, SCFOptions
    o = SCFOptions(; energy_tol = 1.0e-10, max_iterations = 300)
    h2(d) = Molecule([Atom("H", [0.0, 0.0, -d / 2]), Atom("H", [0.0, 0.0, d / 2])])
    r, st, bs, m = ks_state(RestrictedReference(), h2(1.4), :pbe; options = o)
    close(st)
    for kind in (:rhf_singlet, :rhf_triplet)
        @test stability(r, h2(1.4), bs, m; kind).stable
    end
    far = h2(6.0)
    r, st, bs, m = ks_state(RestrictedReference(), far, :pbe; options = o)
    close(st)
    t = stability(r, far, bs, m; kind = :rhf_triplet)
    println("ks stability: h2 at 6 bohr, triplet eigenvalue ", t.eigenvalues[1])
    @test !t.stable && t.eigenvalues[1] < -1.0e-3
    u = run_scf_follow(far, bs, m; options = o)
    println("ks stability: h2 at 6 bohr, followed energy − restricted energy ", u.energy - r.energy)
    @test u.energy < r.energy - 1.0e-3
    @test stability(u, far, bs, m).stable
end
