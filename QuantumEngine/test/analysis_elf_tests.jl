# The electron localization function and its basins.

@testmodule ELFRuns begin
    using QuantumEngine
    using QuantumEngine.Analysis: DensityFields, core_radii, cube_grid, elf, elf_basins, evaluate_density
    using ..AnalysisRuns: rhf

    # Fields of a density without gradient, one per entry of `ρs` and `τs`.
    flat(ρs::NTuple{N, Vector{T}}, τs) where {N, T} =
        DensityFields{T, N}(ρs, map(ρ -> zeros(T, 3, length(ρ)), ρs), map(_ -> zeros(T, 6, 0), ρs), τs)
    # The basins of a closed-shell molecule in 6-31G at a spacing of 0.10 bohr, with `raw` sums or corrected ones.
    function basins_631g(name, mol; raw = true)
        bs, scf = rhf(name, mol, "6-31g")
        g = cube_grid(mol; resolution = 0.1, margin = 4.0)
        nw = min(4, Threads.nthreads(:default))
        f = evaluate_density(scf, bs, g; derivatives = 1, tau = true, nworkers = nw)
        r = elf_basins(elf(f), f, g, mol, bs, core_radii(mol, bs); raw, nworkers = nw)
        found = r.basins
        foreach(b -> println(name, ": ", b), found)
        total = sum(b -> b.population, found)
        println(name, ": sum ", total)
        @assert total ≈ prod(g.step) * sum(x for x in f.rho[1] if x >= 1.0e-3) + r.total - r.grid_total
        return found
    end
    # The populations of the basins of a kind and of the atoms `synaptic`, largest first.
    populations(found, kind, synaptic) = sort([b.population for b in found if b.kind === kind && b.synaptic == synaptic]; rev = true)
end

@testitem "elf: uniform gas" setup = [AnalysisRuns, ELFRuns] begin
    using QuantumEngine: NumericalError
    using QuantumEngine.Analysis: DensityFields, elf
    for T in (Float64, Float32)
        ρ = T[1.0e-9, 1.0e-4, 0.002, 0.3, 1, 700]
        # τ of the uniform gas of the total density, and of one spin with density ρ.
        τ = T[3 * (3 * big(pi)^2)^(2 // 3) * big(x)^(5 // 3) / 10 for x in ρ]
        τσ = T[3 * (6 * big(pi)^2)^(2 // 3) * big(x)^(5 // 3) / 10 for x in ρ]
        closed, open = ELFRuns.flat((ρ,), (τ,)), ELFRuns.flat((ρ, ρ), (τσ, τσ))
        @test elf(closed) isa Vector{T} && elf(open) isa NTuple{2, Vector{T}}
        for v in (elf(closed), elf(open)...)
            @test maximum(abs, v .- 0.5) <= 8 * eps(T)
        end
        # ∇ρ_σ with |∇ρ_σ|²/(8ρ_σ) = 2, and D_σ of once and twice that of the uniform gas.
        ρ1, slopes = ones(T, 1), T[0; 4; 0;;]
        two = DensityFields{T, 2}((ρ1, ρ1), (slopes, slopes), (zeros(T, 6, 0), zeros(T, 6, 0)), (2 .+ τσ[5:5], 2 .+ 2 .* τσ[5:5]))
        @test all(isapprox.(only.(elf(two)), (0.5, 0.2); rtol = 8 * eps(T)))
        # The damping takes the total density, 2ρ here for two spins.
        for (v, n) in ((elf(closed; damping = 0.002), ρ), (elf(open; damping = 0.002)[2], 2 .* ρ))
            @test v ≈ [T((1 - exp(-(big(x) / big(T(0.002)))^2)) / 2) for x in n] rtol = 16 * eps(T)
        end
    end
    # No value where the density is below 1e-10, for one spin where twice its density is.
    @test elf(ELFRuns.flat(([0.9e-10, 1.1e-10],), ([0.0, 0.0],))) == [0, 1]
    @test elf(ELFRuns.flat(([0.45e-10, 0.55e-10], [0.0, 1.0]), ([0.0, 0.0], [0.0, 0.0]))) == ([0, 1], [0, 1])
    # ∇ρ with |∇ρ|²/(8ρ) = 2 against a τ that is smaller by rounding, and by more.
    slope(τ) = DensityFields{Float64, 1}(([1.0],), ([4.0; 0; 0;;],), (zeros(6, 0),), ([τ],))
    @test elf(slope(2 - 1.0e-14)) == [1]
    @test_throws NumericalError elf(slope(2 - 1.0e-6))
    @test_throws "analysis: the excess kinetic-energy density -1.0 at point 1 is negative beyond" elf(slope(1.0))
    f = slope(3.0)
    for bad in (DensityFields{Float64, 1}(f.rho, (zeros(3, 0),), f.hess, f.tau), DensityFields{Float64, 1}(f.rho, f.grad, f.hess, (Float64[],)))
        @test_throws "needs the gradient and the kinetic-energy density" elf(bad)
    end
    @test_throws "the damping density must be finite and positive, got 0.0" elf(f; damping = 0)
end

# A line of points along z whose field has equal maxima at z = 2, 5, 8, 11 and 14 and minima between them.
@testitem "elf: basin kinds" setup = [AnalysisRuns, ELFRuns] begin
    using QuantumEngine.Analysis: CubeGrid, elf_basins, gridpoint
    # Sums over these points; the basis is not used for them.
    any_basis = build_basis(Molecule([Atom("He", [0.0, 0, 0])]), "sto-3g")
    split_basins(f, fields, grid, mol, radii; kw...) = elf_basins(f, fields, grid, mol, any_basis, radii; raw = true, kw...).basins
    g = CubeGrid([0.0, 0.0, 1.0], [0.5, 0.25, 0.2], (1, 1, 71))
    field = [0.6 + 0.3 * cos(2pi * (gridpoint(g, i)[3] - 2) / 3) for i in 1:71]
    # A Li, a F and an H off the grid points, and a ghost.
    mol = Molecule([Atom("Li", [0.1, 0.05, 2.05]), Atom("H@", [0.0, 0, 5]), Atom("F", [0.0, 0, 8.05]), Atom("H", [0.0, 0, 11.05])])
    # Outside: the first point by its density, the last one by the value 0 of the field.
    field[end] = 0
    ρα, ρβ = fill(1.5, 71), fill(0.5, 71)
    ρα[1] = ρβ[1] = 4.0e-4
    closed, open = ELFRuns.flat((ρα + ρβ,), (zeros(71),)), ELFRuns.flat((ρα, ρβ), (zeros(71), zeros(71)))
    for fields in (closed, open)
        found = split_basins(field, fields, g, mol, [0.5, 0, 0.5, 0])
        @test [b.kind for b in found] == [:core, :valence, :core, :valence, :valence]
        # The last basin touches a valence basin only.
        @test [b.synaptic for b in found] == [[1], [1, 3], [3], [3, 4], Int[]]
        points = [12, 15, 15, 15, 12]
        @test [b.volume for b in found] ≈ 0.025 .* points
        @test [b.population for b in found] ≈ 0.05 .* points
        @test [b.attractor[3] for b in found] ≈ [2, 5, 8, 11, 14]
        @test [b.maximum for b in found] ≈ fill(0.9, 5)
    end
    # A radius of 3.5 around the Li holds the maxima at 2 and 5, which make one core.
    found = split_basins(field, closed, g, mol, [3.5, 0, 0.5, 0])
    @test [b.kind for b in found] == [:core, :core, :valence, :valence]
    @test [b.synaptic for b in found] == [[1], [3], [3, 4], Int[]]
    @test [b.volume for b in found] ≈ 0.025 .* [27, 15, 15, 12]
    # A merged core has the highest maximum. The one at 8 is within the radius of the Li, but nearer to the F.
    peaks = copy(field)
    peaks[21] += 0.05
    found = split_basins(peaks, closed, g, mol, [6.5, 0, 0.5, 0])
    @test [b.synaptic for b in found] == [[1], [3], [3, 4], Int[]] && found[1].attractor[3] ≈ 5
    found = split_basins(field, closed, g, mol, [6.5, 0, 0, 0])
    @test [b.kind for b in found] == [:core, :valence, :valence, :valence]
    @test [b.synaptic for b in found] == [[1], [1, 3], [4], Int[]]
    # On a plateau the basin of the nucleus is the core, also when its representative point is far away.
    plateau = only(split_basins(ones(71), closed, g, Molecule([Atom("Li", [0.0, 0, 8])]), [0.5]))
    @test plateau.kind === :core && plateau.synaptic == [1] && plateau.attractor[3] < 2
    # Two maxima next to each other, equal or nearly so, make one basin, whose attractor is the higher or the first one.
    line = CubeGrid(zeros(3), ones(3), (1, 1, 10))
    joined = split_basins([1, 2, 3, 3, 2, 1, 2, 3, 3 * (1 + 1.0e-11), 2.0], ELFRuns.flat((ones(10),), (zeros(10),)), line, Molecule([Atom("H", [0.0, 0, 2.6])]), [0])
    @test [b.attractor[3] for b in joined] == [2, 8]
    @test [b.synaptic for b in joined] == [[1], Int[]]
    @test sum(b -> b.volume, joined) == 10 && all(b -> b.volume >= 4, joined)
    @test sum(b -> b.volume, split_basins(field, closed, g, mol, zeros(4); rho_floor = 0)) ≈ 0.025 * 70
    @test_throws "the field has 3 entries" split_basins(field[1:3], closed, g, mol, zeros(4))
    @test_throws "the density has 1 points, but the grid has 71" split_basins(field, ELFRuns.flat(([1.0],), ([0.0],)), g, mol, zeros(4))
    @test_throws "the density floor must be finite and not negative, got -1.0" split_basins(field, closed, g, mol, zeros(4); rho_floor = -1)
    @test_throws "need one core radius per atom, got 3 for 4 atoms" split_basins(field, closed, g, mol, zeros(3))
    @test_throws "the nucleus of atom 1 is outside the grid" split_basins(field, closed, g, Molecule([Atom("H", [0.0, 0, 0.5])]), [0])
end

@testitem "elf: one orbital" tags = [:checks] setup = [Fixtures, AnalysisRuns, ELFRuns] begin
    using QuantumEngine.Analysis: cube_grid, elf, evaluate_density
    mol = Fixtures.h2()
    for basis in ("sto-3g", "6-31g")
        bs, scf = AnalysisRuns.rhf(:h2, mol, basis)
        g = cube_grid(mol; resolution = 0.25, margin = 8.0)
        f = evaluate_density(scf, bs, g; derivatives = 1, tau = true)
        inside = f.rho[1] .>= 1.0e-10
        v = elf(f)
        println("elf: one orbital: ", basis, " ", maximum(abs, v[inside] .- 1), " at ", count(inside), " of ", length(g), " points")
        @test any(!, inside)
        @test maximum(abs, v[inside] .- 1) <= 1.0e-10
        @test all(iszero, v[.!inside])
    end
end

@testitem "elf: bounds" tags = [:checks] setup = [Fixtures, AnalysisRuns, ELFRuns] begin
    using QuantumEngine.Analysis: cube_grid, elf, evaluate_density
    bs, scf = AnalysisRuns.rhf(:water, Fixtures.water(), "6-31g")
    f = evaluate_density(scf, bs, cube_grid(Fixtures.water(); resolution = 0.2, margin = 4.0); derivatives = 1, tau = true)
    v = elf(f)
    println("elf: bounds: water ", extrema(v))
    @test all(x -> 0 <= x <= 1, v)
    @test maximum(v) > 0.9 && any(x -> 0 < x < 0.1, v)
    # An open shell, one field per spin.
    mol = Fixtures.oh_radical()
    bs, scf = AnalysisRuns.uhf(:oh, mol, "6-31g")
    f = evaluate_density(scf, bs, cube_grid(mol; resolution = 0.2, margin = 4.0); derivatives = 1, tau = true)
    vα, vβ = elf(f)
    @test all(x -> 0 <= x <= 1, vα) && all(x -> 0 <= x <= 1, vβ)
    @test maximum(abs, vα - vβ) > 0.1
end

@testitem "elf: spin" tags = [:checks] setup = [Fixtures, AnalysisRuns, ELFRuns] begin
    using QuantumEngine.Analysis: cube_grid, elf, evaluate_density
    bs, scf = AnalysisRuns.rhf(:water, Fixtures.water(), "6-31g")
    g = cube_grid(Fixtures.water(); resolution = 0.25, margin = 8.0)
    P = scf.density[1]
    closed = evaluate_density((P,), bs, g; derivatives = 1, tau = true)
    halves = evaluate_density((P / 2, P / 2), bs, g; derivatives = 1, tau = true)
    # Halves and doubles are exact, so the values are identical.
    for damping in (nothing, 0.002)
        v = elf(closed; damping)
        @test elf(halves; damping) == (v, v)
    end
    # One electron of spin α: one orbital, and no β density.
    h = Fixtures.h2()
    bs, scf = AnalysisRuns.rhf(:h2, h, "sto-3g")
    P = scf.density[1]
    f = evaluate_density((P / 2, zero(P)), bs, cube_grid(h; resolution = 0.3, margin = 4.0); derivatives = 1, tau = true)
    vα, vβ = elf(f)
    @test maximum(abs, vα .- 1) <= 1.0e-10 && all(iszero, vβ)
end

# The expected populations here and in the next item are reference values, RHF/6-31G at 0.10 bohr.
@testitem "elf: water basins" tags = [:checks] setup = [Fixtures, AnalysisRuns, ELFRuns] begin
    found = ELFRuns.basins_631g(:water, Fixtures.water())
    @test length(found) == 5
    core = ELFRuns.populations(found, :core, [1])
    @test length(core) == 1 && abs(core[1] - 2.17) <= 0.05
    OH = [only(ELFRuns.populations(found, :valence, [1, k])) for k in (2, 3)]
    @test all(abs.(sort(OH; rev = true) .- [1.46, 1.45]) .<= 0.05)
    # The molecular plane is a plane of grid points, which all go to one of the two lone pairs.
    lone = ELFRuns.populations(found, :valence, [1])
    @test length(lone) == 2 && abs(sum(lone) - 4.89) <= 0.05
    @test all(abs.(lone .- [2.52, 2.37]) .<= 0.05)
    @test abs(sum(b -> b.population, found) - 9.96) <= 0.02
end

@testitem "elf: n2 basins" tags = [:checks] setup = [Fixtures, AnalysisRuns, ELFRuns] begin
    found = ELFRuns.basins_631g(:n2, Fixtures.n2())
    @test length(found) == 5
    @test all(k -> length(ELFRuns.populations(found, :core, [k])) == 1, (1, 2))
    lone = [only(ELFRuns.populations(found, :valence, [k])) for k in (1, 2)]
    @test all(abs.(sort(lone; rev = true) .- [3.49, 3.47]) .<= 0.05)
    @test abs(only(ELFRuns.populations(found, :valence, [1, 2])) - 2.76) <= 0.05
end

# The function is 1 everywhere, so all points are maxima, and all touch.
@testitem "elf: h2 basin" tags = [:checks] setup = [Fixtures, AnalysisRuns] begin
    using QuantumEngine.Analysis: core_radii, cube_grid, elf, elf_basins, evaluate_density
    for T in (Float64, Float32)
        mol = Molecule([Atom("H", T[0, 0, -0.7]), Atom("H", T[0, 0, 0.7])])
        bs = build_basis(mol, "sto-3g", T)
        P = T.(AnalysisRuns.rhf(:h2, Fixtures.h2(), "sto-3g")[2].density[1])
        g = cube_grid(mol; resolution = 0.2, margin = 4.0)
        f = evaluate_density((P,), bs, g; derivatives = 1, tau = true)
        found = elf_basins(elf(f), f, g, mol, bs, core_radii(mol, bs); raw = true).basins
        println("elf: h2 basin: ", T, " ", found)
        @test length(found) == 1
        @test found[1].kind === :valence && found[1].synaptic == [1, 2]
        # The points with ρ < 1e-3 hold the rest of the two electrons.
        @test found[1].population ≈ prod(Float64.(g.step)) * sum(Float64(x) for x in f.rho[1] if x >= 1.0e-3) rtol = 1.0e-6
        @test 1.9 <= found[1].population <= 2
    end
end

# One p-type orbital that is no single AO: near its nodal plane ρ is a sum of cancelling terms.
@testitem "elf: nodal plane" tags = [:checks] setup = [Fixtures, AnalysisRuns] begin
    using QuantumEngine: NumericalError
    using QuantumEngine.Analysis: DensityFields, elf, evaluate_density
    using LinearAlgebra: cross, normalize
    using Random: Xoshiro
    for T in (Float64, Float32)
        bs = build_basis(Molecule([Atom("O", zeros(T, 3))]), "sto-3g", T)
        c = normalize([1.0, 2, 3])
        ψ = zeros(T, bs.nao)
        ψ[(end - 2):end] = c
        P = 2 * ψ * ψ'
        rng = Xoshiro(3)
        # Points at distances of 1e-8 to 1e-2 bohr from the nodal plane.
        X = zeros(T, 3, 20_000)
        for p in axes(X, 2)
            X[:, p] = (0.3 + rand(rng)) * normalize(cross(c, randn(rng, 3))) + 10.0^(-8 + 6 * rand(rng)) * c
        end
        f = evaluate_density((P,), bs, X; derivatives = 1, tau = true)
        thrown = T[]
        for p in axes(X, 2)
            one = DensityFields{T, 1}((f.rho[1][p:p],), (f.grad[1][:, p:p],), (zeros(T, 6, 0),), (f.tau[1][p:p],))
            try
                elf(one)
            catch err
                err isa NumericalError || rethrow()
                push!(thrown, f.rho[1][p])
            end
        end
        println("elf: nodal plane: ", T, " ", length(thrown), " errors, highest density ", maximum(thrown; init = zero(T)), ", densities ", extrema(f.rho[1]))
        @test !isempty(thrown)
        @test maximum(thrown) < sqrt(eps(T))
    end
end

# The electrons of the free atom inside its core radius are those of its inner shells.
@testitem "elf: core radii" setup = [Fixtures] begin
    using QuantumEngine.Analysis: core_radii, evaluate_density
    using QuantumEngine.Basis: BasisSet, Shell, ncart
    using QuantumEngine.SCF: atomic_densities
    mol = Molecule([Atom("Li", [0.0, 0, 0]), Atom("H", [0.0, 0, 9]), Atom("Cl", [9.0, 0, 0]), Atom("Li", [0.0, 9, 0]), Atom("Cl@", [0.0, 0, -9])])
    bs = build_basis(mol, "sto-3g")
    R = core_radii(mol, bs)
    @test R[1] == R[4] && R[2] == R[5] == 0
    for (a, core) in ((1, 2), (3, 10))
        atom = Molecule([Atom(a == 1 ? "Li" : "Cl", [0.0, 0, 0])]; multiplicity = 2)
        b = build_basis(atom, "sto-3g")
        r = range(0, R[a], 2001)
        X = zeros(3, length(r))
        X[1, :] = r
        n = 4pi * step(r) * sum(r .^ 2 .* evaluate_density((atomic_densities(atom, b)[1],), b, X).rho[1])
        println("elf: core radii: ", atom.atoms[1].Z, " ", R[a], " ", n)
        @test abs(n - core) <= 0.5
    end
    @test core_radii(Fixtures.h2(), build_basis(Fixtures.h2(), "sto-3g")) == [0, 0]
    @test_throws "atom 1 (Z = 19) is not defined: the rule for ELF cores was checked up to Ar (Z = 18) only" core_radii(Molecule([Atom("K", [0.0, 0, 0])]; multiplicity = 2), bs)
    # LANL2DZ holds the valence shells of Na only; a ghost gets them without the effective core potential.
    na = Molecule([Atom("Na", [0.0, 0, 0])]; multiplicity = 2)
    @test_throws "atom 1 (Z = 11) do not describe its core: the rule for ELF cores was checked for all-electron" core_radii(na, build_basis(Molecule([Atom("Na@", [0.0, 0, 0])]), "lanl2dz"))
    # Carbon without its two tightest s shells, but with three others.
    c = Molecule([Atom("C", [0.0, 0, 0])])
    kept = build_basis(c, "def2-tzvp").shells[3:end]
    offsets = cumsum([0; [ncart(s.l) for s in kept]])
    shells = [Shell(s.center, s.atom, s.l, s.exponents, s.coefficients, offsets[k]) for (k, s) in enumerate(kept)]
    @test build_basis(c, "def2-tzvp").shells[2].l == 0 && count(s -> s.l == 0, shells) == 3
    message = try
        core_radii(c, BasisSet(shells, last(offsets), "cut"))
    catch err
        sprint(showerror, err)
    end
    println("elf: core radii: ", message)
    @test occursin(r"the free atom 1 \(Z = 6\) has \S+ electrons inside its outermost shell boundary at \S+ bohr, not about 2", message)
end

@testitem "elf: core radii of all atoms" tags = [:checks] begin
    using QuantumEngine.Analysis: core_radii
    names = ("Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar")
    mol = Molecule([Atom(s, [9.0k, 0, 0]) for (k, s) in enumerate(names)])
    # Within a period the core shrinks with the nuclear charge. The electrons inside are checked by `core_radii` itself.
    # The diffuse functions of 6-311++G** make a minimum in the tail of S and Cl.
    for basis in ("6-31g", "def2-svp", "6-311++g**")
        R = core_radii(mol, build_basis(mol, basis))
        println("elf: core radii: ", basis, " ", R)
        @test issorted(R[1:8]; rev = true) && issorted(R[9:16]; rev = true)
        @test R[9] > R[1]
    end
    @test core_radii(Molecule([Atom(s, Float32[9k, 0, 0]) for (k, s) in enumerate(names)]), build_basis(mol, "6-31g", Float32)) ≈ core_radii(mol, build_basis(mol, "6-31g")) atol = 0.02
end

# The core of Cl is one basin, and the lone pairs, a ring of maxima, belong to Cl alone.
@testitem "elf: hcl basins" tags = [:checks] setup = [AnalysisRuns, ELFRuns] begin
    using QuantumEngine.Units: ANGSTROM_TO_BOHR
    found = ELFRuns.basins_631g(:hcl, Molecule([Atom("Cl", [0.0, 0, 0]), Atom("H", [0.0, 0, 1.27 * ANGSTROM_TO_BOHR])]); raw = false)
    @test abs(only(ELFRuns.populations(found, :core, [1])) - 10) <= 0.15
    @test count(b -> b.kind === :core, found) == 1
    @test length(ELFRuns.populations(found, :valence, [1, 2])) == 1
    lone = ELFRuns.populations(found, :valence, [1])
    @test length(lone) == length(found) - 2 && !isempty(lone)
    println("hcl: core ", ELFRuns.populations(found, :core, [1]), ", bond ", ELFRuns.populations(found, :valence, [1, 2]), ", lone pairs ", length(lone), " ", sum(lone))
end

# The β density of a Li atom is one 1s orbital, whose function is 1 everywhere.
@testitem "elf: li atom" tags = [:checks] setup = [AnalysisRuns] begin
    using QuantumEngine.Analysis: core_radii, cube_grid, elf, elf_basins, evaluate_density
    mol = Molecule([Atom("Li", [0.0, 0, 0])]; multiplicity = 2)
    bs, scf = AnalysisRuns.uhf(:li, mol, "6-31g")
    g = cube_grid(mol; resolution = 0.2, margin = 4.0)
    f = evaluate_density(scf, bs, g; derivatives = 1, tau = true)
    core = only(elf_basins(elf(f)[2], f, g, mol, bs, core_radii(mol, bs)).basins)
    println("elf: li atom: ", core)
    @test core.kind === :core && core.synaptic == [1]
end

# The lone pairs of F in the salt stay valence basins, though the core radius of Na is large.
@testitem "elf: naf basins" tags = [:checks] setup = [AnalysisRuns, ELFRuns] begin
    found = ELFRuns.basins_631g(:naf, Molecule([Atom("Na", [0.0, 0, 0]), Atom("F", [0.0, 0, 3.64])]); raw = false)
    @test abs(only(ELFRuns.populations(found, :core, [1])) - 10) <= 0.5
    @test abs(only(ELFRuns.populations(found, :core, [2])) - 2) <= 0.5
    @test abs(sum(b.population for b in found if b.kind === :valence) - 8) <= 0.5
end
