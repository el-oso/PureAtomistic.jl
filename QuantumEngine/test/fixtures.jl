@testmodule Fixtures begin
    using QuantumEngine
    using QuantumEngine.Units: ANGSTROM_TO_BOHR

    """
        oracle_input_path(relpath) -> String

    Path of the vendored oracle input file `relpath`, relative to
    `test/oracle/inputs`.
    """
    oracle_input_path(relpath::AbstractString) =
        joinpath(pkgdir(QuantumEngine), "test", "oracle", "inputs", relpath)::String

    """
        oracle_input(relpath) -> String

    Text of the vendored oracle input file `relpath`.
    """
    oracle_input(relpath::AbstractString) = read(oracle_input_path(relpath), String)

    """
        fields_equal(a, b) -> Bool

    Whether every field of `a` and `b` is `==`. Structs with `Vector` fields have
    no `==` method; apply this recursively where a field is itself such a struct.
    """
    fields_equal(a, b) = typeof(a) === typeof(b) && all(f -> getfield(a, f) == getfield(b, f), fieldnames(typeof(a)))

    """
        h2() -> Molecule{Float64}

    The molecule of `examples/h2.inp` (coordinates in bohr).
    """
    h2() = Molecule(
        [
            Atom("H", [0.0, 0.0, -0.7]),
            Atom("H", [0.0, 0.0, 0.7]),
        ]
    )

    """
        water() -> Molecule{Float64}

    The molecule of `examples/h2o_631g_sp.inp`, its Å coordinates converted to bohr.
    """
    water() = Molecule(
        [
            Atom("O", [0.0, 0.0, 0.1173] .* ANGSTROM_TO_BOHR),
            Atom("H", [0.0, 0.7572, -0.4692] .* ANGSTROM_TO_BOHR),
            Atom("H", [0.0, -0.7572, -0.4692] .* ANGSTROM_TO_BOHR),
        ]
    )

    """
        water_rhf_sto3g_min() -> Molecule{Float64}

    Water at its RHF/STO-3G minimum, Å coordinates converted to bohr: `Geometry.optimize` with
    `RICOptimizer` from `water()` on `Evaluator(HartreeFock(PackedJK()), "sto-3g")` with
    `SCFOptions(; energy_tol = 1e-10, max_iterations = 300)` and `OptimizationOptions(; grad_tol = 1e-6,
    rms_grad_tol = 1e-6, energy_tol = 1e-12)`: 8 steps, E = -74.965901217299 Ha, final max|g| = 4.4e-7
    Ha/bohr. The geometry of the oracle's vibrational captures `water_rhf_sto3g_freq` and
    `water_rhf_sto3g_spectroscopy`.
    """
    water_rhf_sto3g_min() = Molecule(
        [
            Atom("O", [0.0, 0.0, 0.1501679646] .* ANGSTROM_TO_BOHR),
            Atom("H", [0.0, 0.7580805817, -0.4856339823] .* ANGSTROM_TO_BOHR),
            Atom("H", [0.0, -0.7580805817, -0.4856339823] .* ANGSTROM_TO_BOHR),
        ]
    )

    """
        o2_triplet() -> Molecule{Float64}

    The triplet molecule of `examples/o2_triplet.inp` (multiplicity 3), its Å coordinates
    converted to bohr.
    """
    o2_triplet() = Molecule(
        [
            Atom("O", [0.0, 0.0, 0.0] .* ANGSTROM_TO_BOHR),
            Atom("O", [1.208, 0.0, 0.0] .* ANGSTROM_TO_BOHR),
        ];
        multiplicity = 3,
    )

    """
        oh_radical() -> Molecule{Float64}

    The OH radical, a doublet, at the experimental equilibrium distance of its X ²Π ground
    state, r_e = 0.96966 Å (NIST Chemistry WebBook, constants of diatomic molecules, from
    K. P. Huber and G. Herzberg, *Constants of Diatomic Molecules*, 1979), converted to bohr.
    """
    oh_radical() = Molecule(
        [
            Atom("O", [0.0, 0.0, 0.0] .* ANGSTROM_TO_BOHR),
            Atom("H", [0.0, 0.0, 0.96966] .* ANGSTROM_TO_BOHR),
        ];
        multiplicity = 2,
    )

    """
        h3o_plus() -> Molecule{Float64}

    H3O+ in C3v, r(OH) = 0.976 Å, angle HOH = 111.3 degrees, each atom then moved by up to 0.03 Å
    off the symmetry planes, converted to bohr; charge +1.
    """
    function h3o_plus()
        geo = [("O", [0.0, 0.0, 0.0]), ("H", [0.930448, 0.0, -0.29469]), ("H", [-0.465224, 0.805792, -0.29469]), ("H", [-0.465224, -0.805792, -0.29469])]
        return Molecule([Atom(s, (x .+ 0.03 .* sin.(3n .+ (1:3))) .* ANGSTROM_TO_BOHR) for (n, (s, x)) in enumerate(geo)]; charge = 1)
    end

    """
        nh3_cation() -> Molecule{Float64}

    The ammonia radical cation, a doublet, distorted so that no symmetry element is left: test values in bohr, not an optimized structure.
    """
    nh3_cation() = Molecule(
        [
            Atom("N", [0.05, -0.03, 0.12]), Atom("H", [1.85, 0.1, -0.2]), Atom("H", [-0.8, 1.7, -0.35]), Atom("H", [-1.05, -1.5, 0.3]),
        ];
        charge = 1, multiplicity = 2,
    )

    """
        h_atom()) -> Molecule{Float64}

    The hydrogen atom at the origin, a doublet (one α electron).
    """
    h_atom() = Molecule([Atom("H", [0.0, 0.0, 0.0])]; multiplicity = 2)

    """
        h3_reactant() -> Molecule{Float64}

    The reactant of H + H₂ → H₂ + H, collinear on z (bohr): H at 0, 1.40 and 5.40.
    """
    h3_reactant() = Molecule([Atom("H", [0.0, 0.0, z]) for z in (0.0, 1.4, 5.4)]; multiplicity = 2)

    """
        h3_product() -> Molecule{Float64}

    The product of H + H₂ → H₂ + H, collinear on z (bohr): H at 0, 4.00 and 5.40.
    """
    h3_product() = Molecule([Atom("H", [0.0, 0.0, z]) for z in (0.0, 4.0, 5.4)]; multiplicity = 2)

    """
        nh2_radical() -> Molecule{Float64}

    The NH₂ radical, a doublet (X ²B₁, not degenerate). The coordinates are test values near its equilibrium, not an
    optimized structure.
    """
    nh2_radical() = Molecule(
        [Atom("N", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.806, 0.6] .* ANGSTROM_TO_BOHR), Atom("H", [0.0, -0.806, 0.6] .* ANGSTROM_TO_BOHR)];
        multiplicity = 2,
    )

    """
        h3_ts_guess() -> Molecule{Float64}

    The climbing image of the oracle's `h3_neb_sto3g` band (`test/oracle/captured/h3_neb_sto3g.neb.xyz`,
    image 3, Å converted to bohr): H₃ collinear on z with the two bonds equal, a doublet.
    """
    h3_ts_guess() = Molecule([Atom("H", [0.0, 0.0, z * ANGSTROM_TO_BOHR]) for z in (0.07841593, 1.42877847, 2.77914101)]; multiplicity = 2)

    """
        h2o2(dihedral = 110.0) -> Molecule{Float64}

    A hydrogen peroxide chain H–O–O–H with one torsion of `dihedral` degrees. The bond lengths
    (O–O 1.47 Å, O–H 0.97 Å) and the O–O–H angle (100°) are test values, not an optimized structure.
    """
    function h2o2(dihedral = 110.0)
        roo, roh = 1.47 * ANGSTROM_TO_BOHR, 0.97 * ANGSTROM_TO_BOHR
        θ, φ = deg2rad(100.0), deg2rad(dihedral)
        return Molecule(
            [
                Atom("O", [0.0, 0.0, 0.0]),
                Atom("O", [0.0, 0.0, roo]),
                Atom("H", [roh * sin(θ), 0.0, roh * cos(θ)]),
                Atom("H", [roh * sin(θ) * cos(φ), roh * sin(θ) * sin(φ), roo - roh * cos(θ)]),
            ]
        )
    end

    """
        co2(angle = 180.0) -> Molecule{Float64}

    Carbon dioxide with the O–C–O angle `angle` in degrees (180 is linear); both C–O bonds are
    1.16 Å, a test value.
    """
    function co2(angle = 180.0)
        r = 1.16 * ANGSTROM_TO_BOHR
        half = deg2rad(angle / 2)
        return Molecule(
            [
                Atom("C", [0.0, 0.0, 0.0]),
                Atom("O", [r * sin(half), 0.0, r * cos(half)]),
                Atom("O", [-r * sin(half), 0.0, r * cos(half)]),
            ]
        )
    end

    """
        h2_rhf_sto3g_min() -> Molecule{Float64}

    Dihydrogen at its RHF/STO-3G minimum: H at z = ±0.67300538 bohr, the final geometry of the
    `h2_opt` run.
    """
    h2_rhf_sto3g_min() = Molecule([Atom("H", [0.0, 0.0, -0.67300538]), Atom("H", [0.0, 0.0, 0.67300538])])

    """
        n2() -> Molecule{Float64}

    Dinitrogen at the experimental bond length 1.0977 Å (K. P. Huber and G. Herzberg, Constants of
    Diatomic Molecules, 1979), along z and centered at the origin.
    """
    function n2()
        half = 1.0977 * ANGSTROM_TO_BOHR / 2
        return Molecule([Atom("N", [0.0, 0.0, -half]), Atom("N", [0.0, 0.0, half])])
    end

    """
        water_eri() -> Molecule{Float64}

    The water molecule of the oracle's `tests/integrals/test_eri_compare.rs` (coordinates in
    bohr): O at the origin and H at `(±r sin θ, 0, r cos θ)` with `r = 1.809` and
    `θ = 104.52°/2`, the H at `+x` first.
    """
    function water_eri()
        r = 1.809
        half = deg2rad(104.52 / 2)
        hx = r * sin(half)
        hz = r * cos(half)
        return Molecule(
            [
                Atom("O", [0.0, 0.0, 0.0]),
                Atom("H", [hx, 0.0, hz]),
                Atom("H", [-hx, 0.0, hz]),
            ]
        )
    end

    """
        benzene() -> Molecule{Float64}

    The benzene molecule of the oracle's `examples/benzene.xyz` (C–C 1.40 Å, C–H 1.09 Å), read
    from the vendored copy with `read_xyz`, which converts Å to bohr.
    """
    benzene() = Molecule(only(read_xyz(IOBuffer(oracle_input("examples/benzene.xyz")))).atoms)

    """
        water_dimer() -> Molecule{Float64}

    The water dimer of the S22 set as tabulated in `S22.py` of Psi4, its Å coordinates converted to
    bohr. Atom 3 is the hydrogen of the hydrogen bond, atom 4 the oxygen that accepts it.
    """
    water_dimer() = Molecule(
        [
            Atom("O", [-1.551007, -0.11452, 0.0] .* ANGSTROM_TO_BOHR),
            Atom("H", [-1.934259, 0.762503, 0.0] .* ANGSTROM_TO_BOHR),
            Atom("H", [-0.599677, 0.040712, 0.0] .* ANGSTROM_TO_BOHR),
            Atom("O", [1.350625, 0.111469, 0.0] .* ANGSTROM_TO_BOHR),
            Atom("H", [1.680398, -0.373741, -0.758561] .* ANGSTROM_TO_BOHR),
            Atom("H", [1.680398, -0.373741, 0.758561] .* ANGSTROM_TO_BOHR),
        ]
    )

    """
        h2o_sto3g_jk_density() -> Matrix{Float64}

    The density `diag(2, 2, 2, 2, 2, 0, 0)` of the oracle's `tests/scf/test_jk_verify.rs`, on the
    7 STO-3G functions of `water_eri()`.
    """
    function h2o_sto3g_jk_density()
        P = zeros(7, 7)
        for i in 1:5
            P[i, i] = 2.0
        end
        return P
    end

    """
        esp_matrix(bs, r) -> Matrix{Float64}

    The electrostatic-potential matrix `+⟨μ|1/|r_e − r||ν⟩` at the point `r`: the negative of the
    nuclear-attraction matrix of a lone unit point charge at `r`.
    """
    esp_matrix(bs, r) =
        -QuantumEngine.Integrals.nuclear_attraction(bs, Molecule(Atom{Float64}[]; point_charges = [PointCharge(1.0, r)]))

    """
        erf_reference(x) -> Float64

    The error function from its Maclaurin series `2/√π Σ (−1)ⁿ x^(2n+1) / (n! (2n + 1))` summed in
    512-bit BigFloat, for `|x|` up to about 10.
    """
    function erf_reference(x::Real)
        return setprecision(BigFloat, 512) do
            b = BigFloat(x)
            term = s = b
            n = 0
            while true
                n += 1
                term *= -b^2 / n
                c = term / (2n + 1)
                s += c
                abs(c) <= BigFloat(2)^-500 * abs(s) && break
            end
            Float64(2s / sqrt(big(π)))
        end
    end
end

# Converged Hartree–Fock results and random points for the tests of the real-space analysis.
@testmodule AnalysisRuns begin
    using QuantumEngine
    using QuantumEngine.SCF: run_scf, RestrictedReference, UnrestrictedReference, RestrictedOpenReference, HartreeFock, PackedJK, SCFOptions
    using Random: Xoshiro

    # Each run converges once per test process.
    const RUNS = Dict{Tuple{Symbol, String, Any}, Any}()

    # The basis and the converged Hartree–Fock result of the molecule `mol`, stored under `name`.
    hf(name, mol, basis, ref) = get!(RUNS, (name, basis, ref)) do
        bs = build_basis(mol, basis)
        (bs, run_scf(ref, mol, bs, HartreeFock(PackedJK()); options = SCFOptions(energy_tol = 1.0e-10)))
    end
    rhf(name, mol, basis) = hf(name, mol, basis, RestrictedReference())
    uhf(name, mol, basis) = hf(name, mol, basis, UnrestrictedReference())
    rohf(name, mol, basis) = hf(name, mol, basis, RestrictedOpenReference())

    # `n` random points of the box [-3, 3]³ at least 0.5 bohr from every atom.
    function points(mol, n, seed)
        rng = Xoshiro(seed)
        X = zeros(3, n)
        for p in 1:n
            while true
                X[:, p] .= 6 .* rand(rng, 3) .- 3
                all(a -> sum(abs2, X[:, p] .- a.position) >= 0.25, mol.atoms) && break
            end
        end
        return X
    end

    # The rows of a density Hessian for the component (c, d), and the four fields of density `s`.
    const ROW = [1 2 3; 2 4 5; 3 5 6]
    fields(f, s = 1) = (f.rho[s], f.grad[s], f.hess[s], f.tau[s])
end
