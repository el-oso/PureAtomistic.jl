# The nudged elastic band of `Geometry`: the initial band, the force on one image, and the driver on
# the model evaluators of `GeometryModels`.

@testmodule NEBBands begin
    using QuantumEngine.System: Atom, Molecule

    export h, h3_reactant, h3_product, two_atoms

    h(::Type{T}, z) where {T} = Atom("H", T[0, 0, z])

    # The endpoints of H + H2 → H2 + H, collinear on z, bohr.
    h3_reactant(::Type{T}) where {T} = Molecule([h(T, 0), h(T, 1.4), h(T, 5.4)])
    h3_product(::Type{T}) where {T} = Molecule([h(T, 0), h(T, 4.0), h(T, 5.4)])
    two_atoms(::Type{T}, z) where {T} = Molecule([h(T, 0), h(T, z)])
end

@testitem "neb: interpolate" setup = [NEBBands] begin
    using QuantumEngine.Geometry: Geometry, interpolate_images
    for T in (Float64, Float32)
        R, P = NEBBands.h3_reactant(T), NEBBands.h3_product(T)
        X0, X1 = Geometry._coordinates(R), Geometry._coordinates(P)
        images = interpolate_images(R, P, 5)
        @test length(images) == 5
        @test eltype(images) == Matrix{T}
        @test images[1] == X0
        @test images[5] == X1
        for i in 0:4
            f = T(i) / T(4)
            @test images[i + 1] == (1 - f) .* X0 .+ f .* X1
        end
        # Atom 2 moves from 1.4 to 4.0 bohr in equal steps.
        @test [images[i][3, 2] for i in 1:5] ≈ T.(range(1.4, 4.0; length = 5))
    end
end

@testitem "neb: forces by hand" setup = [NEBBands] begin
    using QuantumEngine.Geometry: neb_force!
    using LinearAlgebra: dot, norm
    # The force on image 2 of a three-image band, written out with whole-vector arithmetic.
    function expected(Xp, X, Xn, Ep, E, En, G, k, climbing)
        vp = vec(X - Xp)
        dp = norm(vp)
        vp = vp / dp
        vn = vec(Xn - X)
        dn = norm(vn)
        vn = vn / dn
        δmax, δmin = max(abs(En - E), abs(Ep - E)), min(abs(En - E), abs(Ep - E))
        τ = if En > E > Ep
            vn
        elseif En < E < Ep
            vp
        elseif En > Ep
            δmax * vn + δmin * vp
        else
            δmin * vn + δmax * vp
        end
        τ = τ / norm(τ)
        g = vec(G)
        climbing && return reshape(-g + 2dot(g, τ) * τ, size(G))
        return reshape(-g - dot(-g, τ) * τ + k * (dn - dp) * τ, size(G))
    end
    Xp = [0.0 0.1; 0.2 0.0; 0.0 1.0]
    X = [0.1 0.2; 0.1 0.1; 0.3 1.2]
    Xn = [0.3 0.1; 0.0 0.2; 0.6 1.5]
    G = [0.05 -0.02; 0.01 0.03; -0.04 0.02]
    # Each tangent case: rising, falling, a maximum and a minimum with each neighbor order.
    cases = [(0.0, 1.0, 2.0), (2.0, 1.0, 0.0), (0.0, 2.0, 1.0), (1.0, 2.0, 0.0), (2.0, 0.0, 1.0), (1.0, 0.0, 2.0)]
    bad_return = Tuple[]
    bad_force = Tuple[]
    for T in (Float64, Float32), (Ep, E, En) in cases, climbing in (false, true)
        images = [T.(Xp), T.(X), T.(Xn)]
        energies = T[Ep, E, En]
        grads = [zeros(T, 3, 2), T.(G), zeros(T, 3, 2)]
        F = zeros(T, 3, 2)
        neb_force!(F, 2, images, energies, grads, T(0.3), climbing) === F || push!(bad_return, (T, Ep, E, En, climbing))
        want = expected(Xp, X, Xn, Ep, E, En, G, 0.3, climbing)
        isapprox(F, want; atol = 50 * eps(T)) || push!(bad_force, (T, Ep, E, En, climbing))
    end
    @test isempty(bad_return)
    @test isempty(bad_force)
    # A climbing image has no spring force; the spring force of the others is along the tangent, so the
    # forces for spring constants 0 and 1 differ by a vector parallel to τ.
    images = [Xp, X, Xn]
    grads = [zeros(3, 2), G, zeros(3, 2)]
    E = [0.0, 2.0, 1.0]
    F0, F1, Fc0, Fc1 = (zeros(3, 2) for _ in 1:4)
    neb_force!(F0, 2, images, E, grads, 0.0, false)
    neb_force!(F1, 2, images, E, grads, 1.0, false)
    neb_force!(Fc0, 2, images, E, grads, 0.0, true)
    neb_force!(Fc1, 2, images, E, grads, 1.0, true)
    @test Fc0 == Fc1
    d = vec(F1 - F0)
    τ = vec(expected(Xp, X, Xn, 0.0, 2.0, 1.0, zeros(3, 2), 1.0, false) - expected(Xp, X, Xn, 0.0, 2.0, 1.0, zeros(3, 2), 0.0, false))
    @test abs(dot(d, τ)) ≈ norm(d) * norm(τ) atol = 1.0e-12
end

@testitem "neb: zero tangent" begin
    using QuantumEngine.Geometry: neb_force!
    # A vector shorter than 1e-12 is not normalized (the oracle's rule). Neighbors at the geometry of
    # the image give zero unit vectors, and equal energies of the three images give a zero tangent:
    # either way the force is the reversed gradient, finite, without a NaN.
    X = [0.0 1.0; 0.0 0.0; 0.0 0.0]
    G = [0.1 -0.1; 0.0 0.0; 0.0 0.0]
    F = zeros(3, 2)
    neb_force!(F, 2, [X, copy(X), copy(X)], [0.0, 0.0, 0.0], [zeros(3, 2), G, zeros(3, 2)], 0.1, false)
    @test F == -G
    Y = [0.0 2.0; 0.0 0.0; 0.0 0.0]
    neb_force!(F, 2, [-Y, X, Y], [0.5, 0.5, 0.5], [zeros(3, 2), G, zeros(3, 2)], 0.1, true)
    @test F == -G
end

@testitem "neb: morse h3" setup = [NEBBands, GeometryModels] begin
    using QuantumEngine.Geometry: Geometry, interpolate_images, neb, NEBOptions
    using QuantumEngine.IO: Logger
    for T in (Float64, Float32)
        R, P = NEBBands.h3_reactant(T), NEBBands.h3_product(T)
        model = GeometryModels.MorsePairs{T}(0.17, 1.0, 1.4)
        res = neb(model, R, P; options = NEBOptions{T}(; max_steps = 10))
        n = length(res.images)
        @test n == 7
        @test res.steps == 10
        @test !res.converged
        # The endpoints do not move; the band stays symmetric under reversal, with the highest
        # energy at the middle image.
        @test res.images[1] == GeometryModels.positions(T, R)
        @test res.images[n] == GeometryModels.positions(T, P)
        @test res.energies ≈ reverse(res.energies) atol = 100 * eps(T)
        @test res.climbing == 4
        @test all(i -> res.energies[4] > res.energies[i], (1, 2, 3))
        # Energies are those of the returned geometries.
        @test res.energies == [model(Geometry._with_positions(R, X))[1] for X in res.images]
        # One step with and without the climbing image agree on this band: the middle image is
        # a maximum along its tangent.
        a = neb(model, R, P; climbing = true, options = NEBOptions{T}(; max_steps = 1))
        b = neb(model, R, P; climbing = false, options = NEBOptions{T}(; max_steps = 1))
        @test a.images == b.images
        @test a.steps == 1
        # The line of a step holds the highest energy and the largest force component of the band before the step: an image moves by `step` times its force.
        log, start = IOBuffer(), interpolate_images(R, P, 7)
        c = neb(model, R, P; options = NEBOptions{T}(; max_steps = 1, step = 0.1, max_displacement = 100), logger = Logger(devnull, log))
        m = match(r"^NEB step   1: E_max = +(\S+) \|F\|_max = (\S+)\n$", String(take!(log)))
        @test parse(Float64, m[1]) ≈ maximum(X -> model(Geometry._with_positions(R, X))[1], start) atol = 1.0e-10
        @test parse(Float64, m[2]) ≈ maximum(k -> maximum(abs, c.images[k] .- start[k]), 1:7) / 0.1 rtol = 1.0e-3
    end
end

@testitem "neb: converges" setup = [NEBBands, GeometryModels] begin
    using QuantumEngine.Geometry: Geometry, neb, NEBOptions
    # A stretch of H2 from 1.0 to 2.0 bohr: the perpendicular force vanishes by symmetry, so the
    # band converges when the springs equalize the spacing.
    model = GeometryModels.MorsePairs{Float64}(0.17, 1.0, 1.4)
    res = neb(
        model, NEBBands.two_atoms(Float64, 1.0), NEBBands.two_atoms(Float64, 2.0);
        nimages = 5, k = 0.5, climbing = false, options = NEBOptions{Float64}(; max_steps = 300, step = 0.5),
    )
    @test res.converged
    @test res.steps < 300
    gaps = [Geometry._distance(res.images[i], res.images[i + 1]) for i in 1:4]
    @test maximum(gaps) - minimum(gaps) < 0.01
    # The result names the highest-energy image, here an endpoint (the 1.0 bohr end of the stretch is
    # above the 2.0 bohr end).
    clim = neb(
        model, NEBBands.two_atoms(Float64, 1.0), NEBBands.two_atoms(Float64, 2.0);
        nimages = 5, k = 0.5, climbing = true, options = NEBOptions{Float64}(; max_steps = 5, step = 0.5),
    )
    @test clim.climbing == 1
    @test clim.climbing == argmax(clim.energies)
end

@testitem "neb: max displacement" setup = [NEBBands, GeometryModels] begin
    using QuantumEngine.Geometry: Geometry, neb, interpolate_images, NEBOptions
    using LinearAlgebra: norm
    # A step of 100 times the force is cut to the largest displacement of 0.01 bohr per atom.
    model = GeometryModels.MorsePairs{Float64}(0.17, 1.0, 1.4)
    R, P = NEBBands.h3_reactant(Float64), NEBBands.h3_product(Float64)
    res = neb(model, R, P; options = NEBOptions{Float64}(; max_steps = 1, step = 100.0, max_displacement = 0.01))
    start = interpolate_images(R, P, 7)
    moved = [maximum(norm(res.images[i][:, c] - start[i][:, c]) for c in 1:3) for i in 2:6]
    @test maximum(moved) ≈ 0.01 rtol = 1.0e-10
    @test all(m -> m <= 0.01 * (1 + 1.0e-10), moved)
end

@testitem "neb: parallel equals serial" setup = [NEBBands, GeometryModels] begin
    using QuantumEngine.Geometry: neb
    R, P = NEBBands.h3_reactant(Float64), NEBBands.h3_product(Float64)
    model = GeometryModels.MorsePairs{Float64}(0.17, 1.0, 1.4)
    serial = neb(model, R, P)
    par = neb(fill(model, 5), R, P)
    @test par.images == serial.images
    @test par.energies == serial.energies
    @test (par.climbing, par.converged, par.steps) == (serial.climbing, serial.converged, serial.steps)
    # A child process with four threads makes the same comparison with the tasks on several threads.
    script = """
    using QuantumEngine
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.Geometry: neb
    function morse(mol)
        n = length(mol.atoms)
        X = [mol.atoms[i].position[k] for k in 1:3, i in 1:n]
        E = 0.0
        G = zeros(3, n)
        for j in 1:n, i in 1:(j - 1)
            d = X[:, i] - X[:, j]
            r = sqrt(sum(abs2, d))
            ex = exp(-(r - 1.4))
            E += 0.17 * (1 - ex)^2
            g = 2 * 0.17 * (1 - ex) * ex / r
            G[:, i] .+= g .* d
            G[:, j] .-= g .* d
        end
        return E, G
    end
    h(z) = Atom("H", [0.0, 0.0, z])
    R = Molecule([h(0.0), h(1.4), h(5.4)])
    P = Molecule([h(0.0), h(4.0), h(5.4)])
    s = neb(morse, R, P)
    p = neb(fill(morse, 5), R, P)
    println(Threads.nthreads(), " ", s.images == p.images && s.energies == p.energies && s.steps == p.steps)
    """
    out = read(`$(Base.julia_cmd()) --project=$(dirname(Base.active_project())) -t 4 -e $script`, String)
    @test strip(out) == "4 true"
end

@testitem "neb: endpoints" setup = [NEBBands, GeometryModels] begin
    using QuantumEngine.Geometry: neb, neb_force!, interpolate_images, NEBOptions
    using QuantumEngine.System: Atom, Molecule
    R, P = NEBBands.h3_reactant(Float64), NEBBands.h3_product(Float64)
    model = GeometryModels.MorsePairs{Float64}(0.17, 1.0, 1.4)
    calls = Ref(0)
    counted = mol -> (calls[] += 1; model(mol))
    two = NEBBands.two_atoms(Float64, 1.0)
    he = Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("He", [0.0, 0.0, 1.4]), Atom("H", [0.0, 0.0, 5.4])])
    @test_throws "geometry: the endpoints have 3 and 2 atoms" neb(counted, R, two)
    @test_throws "geometry: the endpoints differ in element order, H against He" neb(counted, R, he)
    @test_throws "geometry: the endpoints are the same geometry" neb(counted, R, R)
    @test_throws "geometry: the endpoints differ in charge or multiplicity" neb(counted, R, Molecule(P.atoms; charge = 1))
    @test_throws "geometry: a band needs at least 3 images, got 2" neb(counted, R, P; nimages = 2)
    @test_throws "geometry: the spring constant must not be negative" neb(counted, R, P; k = -1.0)
    @test_throws "geometry: neb needs one evaluator per interior image, 5, got 2" neb([model, model], R, P)
    @test_throws "geometry: neb needs one evaluator per interior image, 1, got 5" neb(fill(model, 5), R, P; nimages = 3)
    @test_throws "geometry: neb needs" neb(counted, R, P; memory_limit_bytes = 1)
    @test iszero(calls[])
    # A gradient of the wrong shape and an option out of range.
    @test_throws "geometry: the gradient of image 1 is 3 × 1, the image is 3 × 3" neb(mol -> (0.0, zeros(3, 1)), R, P)
    @test_throws "geometry: step must be positive" NEBOptions{Float64}(; step = 0.0)
    @test_throws "geometry: max_displacement must be positive" NEBOptions{Float64}(; max_displacement = -1.0)
    @test_throws "geometry: force_tol must be positive" NEBOptions{Float64}(; force_tol = NaN)
    @test_throws "geometry: max_steps must be at least 1, got 0" NEBOptions{Float64}(; max_steps = 0)
    @test_throws DimensionMismatch interpolate_images(R, two, 5)
    # neb_force! on a non-interior image and with a force array of the wrong size.
    images = interpolate_images(R, P, 3)
    E, G = zeros(3), [zeros(3, 3) for _ in 1:3]
    @test_throws "geometry: image 1 of 3 is not interior" neb_force!(zeros(3, 3), 1, images, E, G, 0.1, false)
    @test_throws "geometry: image 3 of 3 is not interior" neb_force!(zeros(3, 3), 3, images, E, G, 0.1, false)
    @test_throws "geometry: F is 3 × 2, the images are 3 × 3" neb_force!(zeros(3, 2), 2, images, E, G, 0.1, false)
end

@testitem "neb: evaluator contract" setup = [NEBBands, GeometryModels] begin
    using QuantumEngine.Geometry: Geometry, neb, neb_force!, NEBOptions
    R, P = NEBBands.h3_reactant(Float64), NEBBands.h3_product(Float64)
    model = GeometryModels.MorsePairs{Float64}(0.17, 1.0, 1.4)
    opts = NEBOptions{Float64}(; max_steps = 3)
    # Evaluations: all 7 images at the first step, the 5 interior images at each later step, then all 7.
    calls = Ref(0)
    counted = mol -> (calls[] += 1; model(mol))
    res = neb(counted, R, P; options = opts)
    @test res.steps == 3
    @test calls[] == 7 + 2 * 5 + 7
    # The direction alternates: every call is at the image of the call before or a neighbor of it.
    for steps in 1:3
        visited = Float64[]
        neb(mol -> (push!(visited, mol.atoms[2].position[3]); model(mol)), R, P; options = NEBOptions{Float64}(; max_steps = steps))
        path = abs(P.atoms[2].position[3] - R.atoms[2].position[3])
        @test maximum(abs, diff(visited)) < 2 * path / 6
    end
    # An evaluator that returns the same gradient array on every call gives the same band.
    function reusing()
        buf = zeros(3, 3)
        return mol -> (r = model(mol); copyto!(buf, r[2]); (r[1], buf))
    end
    base = neb(model, R, P; options = opts)
    @test neb(reusing(), R, P; options = opts).images == base.images
    @test neb([reusing() for _ in 1:5], R, P; options = opts).images == base.images
    # Results of the wrong type, and non-finite results.
    @test_throws "geometry: the evaluator must return (E::Float64, G::Matrix{Float64}) for image 1" neb(mol -> (1.0f0, zeros(3, 3)), R, P)
    @test_throws "geometry: image 1 has a non-finite energy or gradient" neb(mol -> (NaN, zeros(3, 3)), R, P)
    @test_throws "geometry: image 1 has a non-finite energy or gradient" neb(mol -> (0.0, fill(Inf, 3, 3)), R, P)
    # An evaluator that throws: its own exception reaches the caller, from a task as from the serial form.
    boom = mol -> error("boom")
    @test_throws ErrorException("boom") neb(boom, R, P)
    @test_throws ErrorException("boom") neb([model, model, boom, model, model], R, P)
    # neb_force! checks the lengths of its inputs.
    X = [zeros(3, 3), ones(3, 3), fill(2.0, 3, 3)]
    @test_throws "geometry: energies and gradients must hold one entry per image, 3" neb_force!(zeros(3, 3), 2, X, zeros(2), [zeros(3, 3) for _ in 1:3], 0.1, false)
    @test_throws "geometry: the gradient of image 2 is not the shape of the image" neb_force!(zeros(3, 3), 2, X, zeros(3), [zeros(3, 3), zeros(3, 2), zeros(3, 3)], 0.1, false)
    # Images of different shapes.
    odd = [zeros(3, 3), ones(3, 3), fill(2.0, 3, 2)]
    @test_throws "geometry: the geometries have different shapes" neb_force!(zeros(3, 3), 2, odd, zeros(3), [zeros(3, 3) for _ in 1:3], 0.1, false)
    @test_throws "geometry: an image and its force have different shapes" Geometry._advance_images!(X, [zeros(3, 3), zeros(3, 2), zeros(3, 3)], NEBOptions{Float64}())
end

@testitem "neb: generic" setup = [NEBBands, GeometryModels] begin
    using QuantumEngine.Geometry: neb, NEBOptions
    using QuantumEngine.System: Molecule
    using OffsetArrays: OffsetVector
    model = GeometryModels.MorsePairs{Float64}(0.17, 1.0, 1.4)
    R, P = NEBBands.h3_reactant(Float64), NEBBands.h3_product(Float64)
    opts = NEBOptions{Float64}(; max_steps = 4)
    base = neb(model, R, P; options = opts)
    offset(m) = Molecule(OffsetVector(copy(m.atoms), -1:1))
    viewed(m) = Molecule(view(m.atoms, 1:3))
    for wrap in (offset, viewed)
        res = neb(model, wrap(R), wrap(P); options = opts)
        @test res.images == base.images
        @test res.energies == base.energies
        @test (res.climbing, res.converged, res.steps) == (base.climbing, base.converged, base.steps)
    end
end

# The band of the oracle capture `h3_neb_sto3g` (UHF/STO-3G doublet, 5 images, climbing image): its
# endpoints and settings read from the stored input, the evaluator options of the input with the
# Newton-CG switch the unrestricted H3 images need, and the final band of the capture read from its
# `neb.xyz`.
@testmodule H3Band begin
    using QuantumEngine
    using QuantumEngine.Input: parse_inp, molecule
    using QuantumEngine.System: Molecule
    using QuantumEngine.SCF: SCF, SCFOptions, HartreeFock, PackedJK
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.Units: BOHR_TO_ANGSTROM
    using TOML

    const ORACLE = joinpath(pkgdir(QuantumEngine), "test", "oracle")

    export input, endpoints, evaluator, captured_band

    input() = parse_inp(TOML.parsefile(joinpath(ORACLE, "references.toml"))["case"]["h3_neb_sto3g"]["input"]; source = "h3_neb_sto3g.inp").input

    function endpoints(inp = input())
        return molecule(inp), Molecule(inp.product_atoms; charge = inp.charge, multiplicity = inp.multiplicity)
    end

    # The SCF at the input's tolerances; the Newton-CG switch (`newton_below`) is on because the
    # Roothaan-DIIS iteration of the second and fourth images of the initial band does not reach the
    # commutator threshold within 50 iterations.
    function evaluator(inp = input())
        o = SCF._input_options(Float64, inp, 3, 1, 512_000_000, false)
        opts = SCFOptions{Float64}(map(f -> f === :newton_below ? 1.0e-2 : getfield(o, f), fieldnames(typeof(o)))...)
        return Evaluator(HartreeFock(PackedJK()), inp.basis; scf_options = opts)
    end

    "The energies (Ha) and the `3 × natom` geometries (bohr) of the frames of the capture's `neb.xyz`."
    function captured_band()
        lines = readlines(joinpath(ORACLE, "captured", "h3_neb_sto3g.neb.xyz"))
        n = parse(Int, lines[1])
        nf = length(lines) ÷ (n + 2)
        E = [parse(Float64, match(r"E=(\S+)", lines[(k - 1) * (n + 2) + 2]).captures[1]) for k in 1:nf]
        X = [
            [parse(Float64, split(lines[(k - 1) * (n + 2) + 2 + i])[1 + c]) / BOHR_TO_ANGSTROM for c in 1:3, i in 1:n]
                for k in 1:nf
        ]
        return E, X
    end
end

@testitem "neb: h3 uhf" setup = [H3Band] begin
    using QuantumEngine.Geometry: neb
    using LinearAlgebra: norm
    inp = H3Band.input()
    R, P = H3Band.endpoints(inp)
    res = neb(H3Band.evaluator(inp), R, P; nimages = inp.neb_images, k = inp.neb_k, climbing = inp.climbing_image)
    # The oracle's fixed 30 steps; the band does not reach the force threshold in them.
    @test res.steps == 30 && !res.converged
    @test res.energies[res.climbing] == maximum(res.energies)
    @test res.climbing == 3
    # The climbing image is the symmetric configuration, equal bond lengths d12 = d23 (spec: within 0.01 bohr).
    X = res.images[res.climbing]
    @test abs(norm(X[:, 2] - X[:, 1]) - norm(X[:, 3] - X[:, 2])) < 0.01
    # The band is symmetric under reversal of the reaction.
    @test res.energies ≈ reverse(res.energies) atol = 1.0e-4
end

@testitem "neb: oracle" setup = [H3Band] begin
    using QuantumEngine.Geometry: neb
    inp = H3Band.input()
    R, P = H3Band.endpoints(inp)
    # One evaluator per interior image, each keeping its own density, as the oracle's rayon loop does.
    res = neb([H3Band.evaluator(inp) for _ in 1:(inp.neb_images - 2)], R, P; nimages = inp.neb_images, k = inp.neb_k, climbing = inp.climbing_image)
    E, X = H3Band.captured_band()
    # The capture is the oracle's unconverged band after its 30 fixed steps (max|F| = 0.0895 at step 25), and so is
    # this one: the same steps from the same band, compared as they stand. The oracle's SCF stops at
    # |ΔE| < 1e-6 where QuantumEngine's also needs the commutator and density thresholds, so the bands
    # differ by the SCF noise of 30 steps. Measured: max |ΔE| 4.45e-5 Ha, max |Δx| 2.14e-4 Å; frozen.
    @test res.steps == 30 && !res.converged
    @test maximum(abs, res.energies .- E) < 5.0e-5
    @test maximum(maximum(abs, res.images[k] .- X[k]) for k in eachindex(X)) * QuantumEngine.Units.BOHR_TO_ANGSTROM < 2.5e-4
end

@testitem "neb_force!: allocation-free" tags = [:checks] begin
    using StrictModeTest: @test_noalloc
    using QuantumEngine.Geometry: neb_force!
    for T in (Float64, Float32), climbing in (false, true)
        band = [T[0 0 0; 0 0 0; z z + 1 z + 3] for z in (0, 1, 2)]
        E = T[0, 1, 0.5]
        G = [T[0.1 0.2 0.3; 0 0 0; 0.4 0.5 0.6] for _ in 1:3]
        F = zeros(T, 3, 3)
        @test (@test_noalloc neb_force!(F, 2, band, E, G, T(0.1), climbing)) === F
    end
end
