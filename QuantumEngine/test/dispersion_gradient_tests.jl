# The gradient and the Hessian of the D3(BJ) energy: the published gradients, finite differences and the sum rules.

@testitem "d3 gradient: published" setup = [D3Cases] begin
    using QuantumEngine.Dispersion: d3_parameters, dispersion_energy, dispersion_gradient!, dispersion_hessian!, D3Workspace
    for name in ("ethene-ethyne", "ethene", "ethyne"), word in (:pbe, :b3lyp)
        c = D3Cases.entry(name)
        mol, d3 = D3Cases.molecule(c), d3_parameters(word)
        G = zeros(3, length(mol.atoms))
        E = dispersion_gradient!(G, D3Workspace{Float64}(mol), d3, mol)
        @test isapprox(E, dispersion_energy(d3, mol); rtol = 8 * eps())
        published = reduce(hcat, c["gradient_$word"])
        println("d3 gradient $(name) $(word): max |G − published| = $(maximum(abs, G - published))")
        @test maximum(abs, G - published) < 1.0e-9
    end
    # The Hessian of one of them: symmetric, and a translation of the whole molecule has no force. Class (b): sums over the pairs.
    mol = D3Cases.molecule(D3Cases.entry("ethyne"))
    H = dispersion_hessian!(zeros(12, 12), D3Workspace{Float64}(mol; hessian = true), d3_parameters(:pbe), mol)
    tol = 256 * eps() * maximum(abs, H)
    @test maximum(abs, H - H') < tol && maximum(abs, sum(H[:, k:3:end]; dims = 2)[y] for k in 1:3, y in 1:12) < tol < 1.0e-12
end

@testmodule D3FD begin
    using QuantumEngine
    using QuantumEngine.Dispersion: D3Workspace, dispersion_energy, dispersion_gradient!

    # Formamide with every atom moved off the plane: no element of symmetry (Å).
    const FORMAMIDE = Molecule(
        [
            Atom(s, x .* QuantumEngine.Units.ANGSTROM_TO_BOHR) for (s, x) in (
                    ("C", [0.16, 0.39, 0.03]), ("O", [1.2, -0.24, -0.05]), ("N", [-1.08, -0.16, 0.08]), ("H", [0.13, 1.49, 0.11]), ("H", [-1.88, 0.45, -0.09]),
                    ("H", [-1.18, -1.15, 0.21]),
                )
        ]
    )

    moved(mol, x, h) = Molecule([(p = collect(a.position); 3(k - 1) < x <= 3k && (p[x - 3(k - 1)] += h); Atom(a.symbol, p)) for (k, a) in enumerate(mol.atoms)])
    function gradient(d3, mol)
        G = zeros(3, length(mol.atoms))
        dispersion_gradient!(G, D3Workspace{Float64}(mol), d3, mol)
        return vec(G)
    end
    # The three-step reference of the derivative of `f(mol)` along the coordinate `x`; `δ` is the rounding of `f`.
    function derivative(fd_reference, f, mol, x, δ; h = 2.0e-3)
        D(s) = (f(moved(mol, x, s)) .- f(moved(mol, x, -s))) ./ 2s
        return fd_reference(D(h), D(2h), D(4h), δ, h)
    end
end

@testitem "d3 gradient: fd" setup = [FDHessian, D3FD] tags = [:checks] begin
    using QuantumEngine.Dispersion: d3_parameters, dispersion_energy, D3Workspace, _dispersion!, _load_positions!, _value_slope, _damped, _pair_c6, _pair_parameters, _separation
    mol = D3FD.FORMAMIDE
    for word in (:pbe, :b2plyp, :hf)
        d3 = d3_parameters(word)
        G = D3FD.gradient(d3, mol)
        # Class (b): the energy is a sum of 15 pairs of one sign, each a few dozen operations.
        δ = 64 * eps() * abs(dispersion_energy(d3, mol))
        checked = [D3FD.derivative(FDHessian.fd_reference, m -> dispersion_energy(d3, m), mol, x, δ) for x in 1:18]
        w = maximum(abs(G[x] - R) / b for (x, (R, b)) in enumerate(checked))
        println("d3 gradient $(word): max |G − R| / bound = $(w), max |G| = $(maximum(abs, G))")
        @test all(abs(G[x] - R) < b for (x, (R, b)) in enumerate(checked))
        # Without the sweep over the coordination numbers, the pair terms alone.
        ws, F = D3Workspace{Float64}(mol), zeros(3, 6)
        _load_positions!(ws, mol)
        _dispersion!(zeros(3, 6), ws, d3)
        for i in 1:6, j in 1:(i - 1)
            d, r = _separation(ws, i, j)
            f = -_pair_c6(ws, i, j)[1] * _value_slope(_damped, r, _pair_parameters(ws, d3, i, j)...)[2] / r
            F[:, i] .+= f .* d
            F[:, j] .-= f .* d
        end
        w = maximum(abs(F[x] - R) / b for (x, (R, b)) in enumerate(checked))
        println("d3 gradient $(word) without the coordination term: $(w) bounds")
        @test w > 10
    end
end

@testitem "d3 gradient: sum rules" setup = [D3Cases, D3FD] tags = [:checks] begin
    using QuantumEngine.Dispersion: d3_parameters
    using LinearAlgebra: cross
    for mol in (D3FD.FORMAMIDE, D3Cases.molecule(D3Cases.entry("MB16_43_01")))
        G = reshape(D3FD.gradient(d3_parameters(:pbe), mol), 3, :)
        # Class (b): sums over the atoms.
        @test maximum(abs, sum(G; dims = 2)) < 64 * eps() * sum(abs, G)
        torques = [cross(collect(a.position), G[:, k]) for (k, a) in enumerate(mol.atoms)]
        @test maximum(abs, sum(torques)) < 64 * eps() * sum(t -> sum(abs, t), torques)
    end
end

@testitem "d3 hessian: fd" setup = [FDHessian, D3FD] tags = [:checks] begin
    using QuantumEngine.Dispersion: d3_parameters, dispersion_hessian!, D3Workspace
    mol, d3 = D3FD.FORMAMIDE, d3_parameters(:b2plyp)
    H = dispersion_hessian!(zeros(18, 18), D3Workspace{Float64}(mol; hessian = true), d3, mol)
    δ = 64 * eps() * maximum(abs, D3FD.gradient(d3, mol))
    # The error of the reference is its truncation, which the bound estimates by the same difference, so their ratio is close to 1: 0.79 at this step.
    w = map(1:18) do x
        R, b = D3FD.derivative(FDHessian.fd_reference, m -> D3FD.gradient(d3, m), mol, x, δ; h = 1.0e-3)
        @test all(abs.(H[:, x] - R) .< b)
        maximum(abs.(H[:, x] - R) ./ b)
    end
    println("d3 hessian: max |H − R| / bound = $(maximum(w)), max |H| = $(maximum(abs, H))")
    # Class (b): each entry is a sum over the pairs.
    tol = 256 * eps() * maximum(abs, H)
    @test maximum(abs, H - H') < tol
    @test maximum(abs, sum(H[:, x:3:end]; dims = 2)[y] for x in 1:3, y in 1:18) < tol
end

@testitem "d3: float32 and axes" setup = [D3FD] tags = [:checks] begin
    using QuantumEngine.Dispersion: d3_parameters, D3Workspace, dispersion_energy!, dispersion_gradient!, dispersion_hessian!
    using OffsetArrays: OffsetArray
    mol = D3FD.FORMAMIDE
    d3, ws = d3_parameters(:pbe), D3Workspace{Float64}(mol; hessian = true)
    E, G, H = dispersion_energy!(ws, d3, mol), zeros(3, 6), zeros(18, 18)
    dispersion_gradient!(G, ws, d3, mol)
    dispersion_hessian!(H, ws, d3, mol)
    same(a, b) = all(isapprox.(a, b; rtol = 8 * eps()))
    GO, HO = OffsetArray(zeros(3, 6), -1, 2), OffsetArray(zeros(18, 18), 5, -7)
    dispersion_gradient!(GO, ws, d3, mol)
    dispersion_hessian!(HO, ws, d3, mol)
    @test same(parent(GO), G) && same(parent(HO), H)
    # A workspace holds nothing of its last positions.
    moved = Molecule([Atom(a.symbol, a.position .* 1.1) for a in mol.atoms])
    Gm, Gn = zeros(3, 6), zeros(3, 6)
    @test same(dispersion_gradient!(Gm, ws, d3, moved), dispersion_gradient!(Gn, D3Workspace{Float64}(moved), d3, moved)) && same(Gm, Gn) && !same(Gm, G)
    # Both add to what they are given.
    dispersion_gradient!(G, ws, d3, mol)
    @test same(G, 2 .* parent(GO))
    # A ghost atom has no gradient and no Hessian and changes neither of the others.
    ghost = Molecule([mol.atoms[1]; Atom("Bq-C", [1.0, 1.0, 1.0]); mol.atoms[2:6]])
    wg, Gg, Hg = D3Workspace{Float64}(ghost; hessian = true), zeros(3, 7), zeros(21, 21)
    dispersion_gradient!(Gg, wg, d3, ghost)
    dispersion_hessian!(Hg, wg, d3, ghost)
    real, x = [1; 3:7], [1:3; 7:21]
    @test same(Gg[:, real], parent(GO)) && all(iszero, Gg[:, 2])
    @test same(Hg[x, x], H) && all(iszero, Hg[4:6, :]) && all(iszero, Hg[:, 4:6])
    @test_throws "dispersion: G must be 3 × 6, got 6 × 3" dispersion_gradient!(zeros(6, 3), ws, d3, mol)
    @test_throws "dispersion: H must be 18 × 18, got 3 × 3" dispersion_hessian!(zeros(3, 3), ws, d3, mol)
    @test_throws "dispersion: the Hessian needs a D3Workspace made with hessian = true" dispersion_hessian!(H, D3Workspace{Float64}(mol), d3, mol)
    d32, w32 = d3_parameters(:pbe, Float32), D3Workspace{Float32}(mol; hessian = true)
    G32, H32 = zeros(Float32, 3, 6), zeros(Float32, 18, 18)
    E32 = dispersion_gradient!(G32, w32, d32, mol)
    dispersion_hessian!(H32, w32, d32, mol)
    @test E32 isa Float32
    # Class (b): a few dozen operations per pair and 15 pairs of one sign; the derivatives are sums with cancellation, measured against the largest entry.
    println("d3 float32: E $(E32 - E), G $(maximum(abs, G32 - parent(GO))), H $(maximum(abs, H32 - H))")
    @test isapprox(E32, E; rtol = 64 * eps(Float32))
    @test maximum(abs, G32 - parent(GO)) < 256 * eps(Float32) * maximum(abs, parent(GO))
    @test maximum(abs, H32 - H) < 1024 * eps(Float32) * maximum(abs, H)
end

# The energy, the gradient and the coordination numbers of the `s-dftd3` program for a dimer and for atoms of zinc and copper.
@testitem "d3 gradient: s-dftd3" setup = [D3Cases] tags = [:checks] begin
    using QuantumEngine.Dispersion: dispersion_gradient!, D3Workspace
    for name in ("benzene dimer", "Zn3CuO(OH)6")
        c = D3Cases.entry(name)
        mol = D3Cases.molecule(c)
        ws, G = D3Workspace{Float64}(mol), zeros(3, length(mol.atoms))
        E = dispersion_gradient!(G, ws, D3Cases.parameters(c), mol)
        published = reduce(hcat, c["gradient"])
        println("d3 $(name): E − s-dftd3 $(E - c["energy"]), max |G − s-dftd3| $(maximum(abs, G - published))")
        @test abs(E - c["energy"]) < 1.0e-9
        @test maximum(abs, G - published) < 1.0e-9
        # Class (a): the printed digits.
        @test maximum(abs, ws.coordination - c["coordination"]) < 5.1e-5
    end
end
