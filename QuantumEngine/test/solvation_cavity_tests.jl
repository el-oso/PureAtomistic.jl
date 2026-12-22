# The cavity of `Solvation`: radii, points, areas, the switching function and the errors.

@testmodule CavityCheck begin
    using QuantumEngine
    using QuantumEngine.Solvation: Solvation, Cavity
    # Hydrogen atoms at the given heights on the z axis (bohr).
    atoms(zs, T = Float64) = [Atom("H", T[0, 0, z]) for z in zs]
    # The full surface matrix of a cavity.
    function matrix(cavity::Cavity{T}) where {T}
        n = length(cavity.areas)
        A, _ = Solvation._surface_matrix(cavity, 1)
        return [A[max(i, j), min(i, j)] for i in 1:n, j in 1:n]
    end
end

@testitem "cavity: sphere" setup = [CavityCheck] begin
    using QuantumEngine.Solvation: CavityOptions, build_cavity
    using QuantumEngine.DFT: lebedev_orders
    mol = Molecule(CavityCheck.atoms([0.3]))
    bad = Tuple{Int, Symbol}[]
    for order in lebedev_orders(), switching in (:none, :iswig)
        c = build_cavity(mol, CavityOptions(; radii = [1.7], order, switching))
        ok = isapprox(sum(c.areas), 4π * 1.7^2; rtol = 1.0e-12) && length(c.areas) == order && all(==(1), c.atom) &&
            all(isapprox(c.points[:, k], [0, 0, 0.3] .+ 1.7 .* c.normals[:, k]; rtol = 1.0e-14) for k in 1:order)
        ok || push!(bad, (order, switching))
    end
    @test isempty(bad)
end

# The exposed area of two unit spheres at distance d is 4π (1 + d/2).
@testitem "cavity: two spheres" setup = [CavityCheck] begin
    using QuantumEngine.Solvation: CavityOptions, build_cavity
    for (switching, bound) in ((:none, 0.02), (:iswig, 0.003)), d in (0.5, 1.0, 1.5)
        # The axis is generic, so that no point of one sphere falls on the other.
        u = [0.48, 0.6, 0.64]
        mol = Molecule([Atom("H", zeros(3)), Atom("H", d .* u)])
        c = build_cavity(mol, CavityOptions(; radii = [1.0, 1.0], order = 302, switching))
        @test isapprox(sum(c.areas), 4π * (1 + d / 2); rtol = bound)
        @test isempty(c.F) == (switching === :none)
        @test all(f -> 1.0e-8 <= f <= 1, c.F)
    end
end

@testitem "cavity: widths" setup = [CavityCheck] begin
    using QuantumEngine.Solvation: GAUSSIAN_WIDTHS, CavityOptions, build_cavity
    using QuantumEngine.DFT: lebedev_orders
    using LinearAlgebra: Symmetric, cholesky
    @test sort!(collect(keys(GAUSSIAN_WIDTHS))) == lebedev_orders()
    # Values of an independent calculation, made with the same condition.
    @test GAUSSIAN_WIDTHS[26] ≈ 4.8547822622 atol = 1.0e-9
    @test GAUSSIAN_WIDTHS[110] ≈ 4.9010106099 atol = 1.0e-9
    @test GAUSSIAN_WIDTHS[302] ≈ 4.9049808817 atol = 1.0e-9
    # The charges that hold the unit sphere at unit potential sum to 1.
    mol = Molecule(CavityCheck.atoms([0.0]))
    born(order) = sum(cholesky(Symmetric(CavityCheck.matrix(build_cavity(mol, CavityOptions(; radii = [1.0], order, switching = :iswig))))) \ ones(order)) - 1
    @test isempty([order for order in lebedev_orders() if abs(born(order)) > 1.0e-12])
end

@testitem "cavity: radii" setup = [CavityCheck, Fixtures] begin
    using QuantumEngine.Solvation: CavityOptions, build_cavity
    using QuantumEngine.Units: ANGSTROM_TO_BOHR as Å
    radii(mol; kw...) = build_cavity(mol, CavityOptions(; order = 6, kw...)).radii
    water = Fixtures.water()
    @test radii(water) ≈ 1.2 * Å .* [1.52, 1.2, 1.2] rtol = 4eps()
    @test radii(water; radii = :sas, scale = 1.1) ≈ 1.1 * Å .* [2.92, 2.6, 2.6] rtol = 4eps()
    @test radii(water; radii = [3, 2, 2]) == [3, 2, 2]
    # Boron has the radius of Mantina et al., zinc Bondi's; Bondi lists none for iron.
    @test radii(Molecule([Atom("B", zeros(3)), Atom("Zn", [9.0, 0, 0])]); scale = 1) ≈ Å .* [1.92, 1.39] rtol = 4eps()
    @test_throws "solvation: no van der Waals radius is tabulated for Fe; give one radius per atom with `radii`" radii(Molecule([Atom("Fe", zeros(3))]))
    # A ghost has no sphere: it neither carries nor covers points.
    ghost = Molecule([Atom("O", zeros(3)), Atom("H@", [1.0, 0, 0])])
    c = build_cavity(ghost, CavityOptions(; order = 50))
    @test c.radii[2] == 0 && length(c.areas) == 50
    @test isempty(build_cavity(Molecule([Atom("H@", zeros(3))]), CavityOptions()).areas)
end

@testitem "cavity: errors" setup = [CavityCheck] begin
    using QuantumEngine.Solvation: CavityOptions, build_cavity
    @test_throws "solvation: no cavity grid with 111 points per sphere; the valid orders are 6, 14, 26" CavityOptions(; order = 111)
    @test_throws "solvation: the scale of the radii must be finite and positive, got 0.0" CavityOptions(; scale = 0)
    @test_throws "solvation: the scale of the radii must be finite and positive, got Inf" CavityOptions(; scale = Inf)
    @test_throws "solvation: switching must be :none or :iswig, got :fixpva" CavityOptions(; switching = :fixpva)
    @test_throws "solvation: radii must be :bondi, :sas, :smd or a vector of radii in bohr, got :uff" CavityOptions(; radii = :uff)
    @test_throws "solvation: a radius must be finite and positive, got -1.0" CavityOptions(; radii = [1.0, -1.0])
    mol = Molecule(CavityCheck.atoms([0.0]))
    @test_throws "solvation: 2 radii for 1 atoms" build_cavity(mol, CavityOptions(; radii = [1.0, 1.0]))
    @test_throws NotImplemented build_cavity(mol, CavityOptions(; radii = :smd))
end

@testitem "cavity: Float32 and axes" setup = [CavityCheck, Fixtures] begin
    using QuantumEngine.Solvation: Cavity, CavityOptions, build_cavity
    using OffsetArrays: OffsetArray
    water = Fixtures.water()
    for switching in (:none, :iswig)
        o = CavityOptions(; order = 50, switching)
        c = build_cavity(water, o)
        c32 = build_cavity(water, o, Float32)
        @test c32 isa Cavity{Float32}
        @test c32.atom == c.atom
        @test c32.areas ≈ c.areas rtol = 1.0e-5
        shifted = build_cavity(Molecule(OffsetArray(water.atoms, -5)), CavityOptions(; order = 50, switching))
        @test all(getfield(shifted, f) == getfield(c, f) for f in fieldnames(Cavity))
        given = CavityOptions(; order = 50, switching, radii = OffsetArray([3.0, 2.0, 2.0], 4))
        @test build_cavity(water, given).radii == [3.0, 2.0, 2.0]
    end
end

# The script that computes `GAUSSIAN_WIDTHS` gives the stored value again, and its functions hold the policy.
@testitem "cavity: width script" tags = [:checks] begin
    using StrictModeTest: test_signatures
    using QuantumEngine.Solvation: GAUSSIAN_WIDTHS
    Base.include(@__MODULE__, joinpath(pkgdir(QuantumEngine), "test", "scans", "gaussian_widths.jl"))
    @test GaussianWidths.gaussian_width(50) ≈ GAUSSIAN_WIDTHS[50] rtol = 1.0e-13
    sigs = Any[(GaussianWidths.total_charge, (Int, Float64)), (GaussianWidths.gaussian_width, (Int,))]
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
end
