# The superposition-of-atomic-densities guess: the configuration table, the spherically averaged
# atomic densities, the Cartesian d and f components, the spins, the molecular runs it starts and
# its input keys.

@testmodule SADRef begin
    using QuantumEngine
    using QuantumEngine.SCF: SCFOptions, ground_state_configuration, _sad_atom, _new_state, _SphericalAtom, nalpha,
        StartGuess, SPHERICAL_GUESS, RestrictedReference, HartreeFock, DirectJK
    using QuantumEngine.IO: Logger, Silent
    using QuantumEngine.Basis: ao_range, cartesian_component, ncart, primitive_norm
    using QuantumEngine.Integrals: overlap, boys!
    using QuantumEngine.Units: ANGSTROM_TO_BOHR
    using LinearAlgebra: Symmetric, eigen, tr

    export atom_at_origin, atomic_state, atomic_density, moment, l_electrons, has_open_subshell, hydronium, TIGHT

    # The SCF thresholds of the comparisons between runs, above the Float64 floors of the atoms tested
    # (Zn in def2-SVP: energy 1.2e-11 Ha, commutator 2.0e-8).
    const TIGHT = SCFOptions(energy_tol = 1.0e-10, commutator_tol = 1.0e-7, density_tol = 1.0e-9)

    "The one-atom molecule of `sym` at the origin with charge `q` and the lowest multiplicity."
    function atom_at_origin(sym, q = 0)
        a = Atom(sym, [0.0, 0.0, 0.0])
        return Molecule([a]; charge = q, multiplicity = isodd(a.Z - q) ? 2 : 1)
    end

    # The atomic runs of the items, kept so that each atom converges once per test process.
    const ATOMS = Dict{Tuple{String, String, Int}, Any}()

    "The spherically averaged atomic density and open-subshell density of `sym` at `TIGHT`, its basis and S."
    atomic_density(sym, basis; q = 0) = get!(ATOMS, (sym, basis, q)) do
        mol = atom_at_origin(sym, q)
        bs = build_basis(mol, basis)
        P, D = _sad_atom(mol.atoms[1], q, bs, TIGHT, boys!, boys!)
        (P, D, bs, overlap(bs))
    end

    """
        atomic_state(sym, basis; options = TIGHT) -> (st, rule)

    The state, not yet run, of the spherically averaged restricted run of neutral `sym` in `basis`,
    built as `_sad_atom` builds it, and its occupation rule. Close it after use.
    """
    function atomic_state(sym, basis; options = TIGHT)
        mol = atom_at_origin(sym)
        bs = build_basis(mol, basis)
        rule = _SphericalAtom{Float64}(bs, ground_state_configuration(mol.atoms[1].Z, 0))
        st = _new_state(
            RestrictedReference(), mol, bs, HartreeFock(DirectJK()), options, StartGuess{1, Float64}(SPHERICAL_GUESS), rule, nalpha(mol), nothing, nothing,
            Logger(devnull, devnull; verbosity = Silent), boys!, boys!,
        )
        return st, rule
    end

    "Whether the configuration of `Z` with charge `q` has a partly filled subshell."
    has_open_subshell(Z, q) = any(l -> !iszero(ground_state_configuration(Z, q)[l + 1] % (2(2l + 1))), 0:3)

    "H3O⁺ (charge +1): a C3v model geometry with O–H 0.993 Å, the H atoms 0.32 Å above O."
    hydronium() = Molecule(
        [
            Atom("O", [0.0, 0.0, 0.0]),
            Atom("H", [0.94, 0.0, 0.32] .* ANGSTROM_TO_BOHR),
            Atom("H", [-0.47, 0.814, 0.32] .* ANGSTROM_TO_BOHR),
            Atom("H", [-0.47, -0.814, 0.32] .* ANGSTROM_TO_BOHR),
        ]; charge = 1,
    )

    # ∫ x^n e^{-p x²} dx over the line: Γ((n + 1)/2) / p^((n + 1)/2) for even n.
    gauss1d(n, p) = isodd(n) ? 0.0 : gamma_half(n + 1) / p^((n + 1) / 2)
    # Γ(k/2) for odd k: √π (1/2)(3/2)…((k − 2)/2).
    gamma_half(k) = sqrt(π) * prod(j -> j / 2, 1:2:(k - 2); init = 1.0)

    """
        moment(bs, P, e) -> Float64

    `Σ_μν P_μν ∫ φ_μ φ_ν x^e1 y^e2 z^e3` for a basis whose shells all sit at the origin, summed
    primitive by primitive from one-dimensional Gaussian moments (independent of the integral code).
    """
    function moment(bs, P, e)
        m = 0.0
        for s in bs.shells, t in bs.shells
            (all(iszero, s.center) && all(iszero, t.center)) || error("moment needs shells at the origin")
            for (i, μ) in enumerate(ao_range(s)), (j, ν) in enumerate(ao_range(t))
                a, b = cartesian_component(s.l, i), cartesian_component(t.l, j)
                v = 0.0
                for (α, cα) in zip(s.exponents, s.coefficients), (β, cβ) in zip(t.exponents, t.coefficients)
                    p = α + β
                    v += cα * cβ * primitive_norm(α, a...) * primitive_norm(β, b...) *
                        gauss1d(a[1] + b[1] + e[1], p) * gauss1d(a[2] + b[2] + e[2], p) * gauss1d(a[3] + b[3] + e[3], p)
                end
                m += P[μ, ν] * v
            end
        end
        return m
    end

    # (2n − 1)!!
    dfact(n) = prod(1:2:(2n - 1); init = 1)

    # The AO coefficients, on a Cartesian shell of angular momentum L, of the polynomial whose
    # coefficient of x^a y^b z^c is `poly((a, b, c))`: each divided by the component's relative
    # normalization 1/√((2a−1)!!(2b−1)!!(2c−1)!!).
    function ao_vector(L, poly)
        return map(1:ncart(L)) do i
            c = cartesian_component(L, i)
            poly(c) * sqrt(dfact(c[1]) * dfact(c[2]) * dfact(c[3]))
        end
    end

    # The r²-multiples of lower angular momentum in a Cartesian d shell (x² + y² + z²) and f shell
    # (x r², y r², z r²), written out.
    function r2_combinations(L)
        L == 2 && return [ao_vector(2, c -> c in ((2, 0, 0), (0, 2, 0), (0, 0, 2)) ? 1.0 : 0.0)]
        L == 3 && return [ao_vector(3, c -> (c[k] == 3 || (c[k] == 1 && any(==(2), c))) ? 1.0 : 0.0) for k in 1:3]
        return Vector{Float64}[]
    end

    # An S-orthonormal basis of the span of the columns of V, without its null directions.
    function orthonormal(V, S)
        E = eigen(Symmetric(V' * S * V))
        keep = E.values .> 1.0e-10 * maximum(E.values)
        return V * E.vectors[:, keep] ./ sqrt.(E.values[keep])'
    end

    """
        l_electrons(bs, P, S) -> Vector{Float64}

    The electrons of `P` in the components of l = 0 to 3 of a one-atom basis with shells up to f:
    the s shells and the x² + y² + z² combinations of the d shells (l = 0), the p shells and the
    x r², y r², z r² combinations of the f shells (l = 1), and the S-orthogonal complements of those
    combinations in the d (l = 2) and f (l = 3) shells; `tr(Bᵀ S P S B)` with B an S-orthonormal
    basis of each.
    """
    function l_electrons(bs, P, S)
        n = bs.nao
        cols = [Vector{Float64}[] for _ in 0:3]
        unit(μ) = (v = zeros(n); v[μ] = 1.0; v)
        for s in bs.shells
            s.l <= 3 || error("l_electrons takes shells up to f")
            r = ao_range(s)
            if s.l <= 1
                append!(cols[s.l + 1], unit.(r))
            else
                low = map(c -> (v = zeros(n); v[r] = c; v), r2_combinations(s.l))
                append!(cols[s.l - 1], low)
                B = orthonormal(hcat(low...), S)
                Q = hcat(unit.(r)...)
                append!(cols[s.l + 1], collect(eachcol(orthonormal(Q - B * (B' * S * Q), S))))
            end
        end
        return map(cols) do c
            isempty(c) && return 0.0
            B = orthonormal(hcat(c...), S)
            return tr(B' * S * P * S * B)
        end
    end
end

# The configuration table against the electron count of each entry, the anomalous neutral
# configurations and the ions, and the refusal of a pair outside the table.
@testitem "sad: configuration table" setup = [Throws] begin
    using QuantumEngine.SCF: ground_state_configuration
    bad_count = [Z for Z in 1:36 if sum(ground_state_configuration(Z, 0)) != Z]
    @test isempty(bad_count)
    @test ground_state_configuration(24, 0) == (7, 12, 5, 0)
    @test ground_state_configuration(29, 0) == (7, 12, 10, 0)
    @test ground_state_configuration(30, 0) == (8, 12, 10, 0)
    @test ground_state_configuration(29, 1) == (6, 12, 10, 0)
    @test ground_state_configuration(29, 2) == (6, 12, 9, 0)
    @test ground_state_configuration(30, 2) == (6, 12, 10, 0)
    @test ground_state_configuration(Int32(8), Int8(0)) == (4, 4, 0, 0)
    bad_refusal = [(Z, q) for (Z, q) in ((37, 0), (0, 0), (8, -2), (26, 2)) if !Throws.raises(ArgumentError, () -> ground_state_configuration(Z, q))]
    @test isempty(bad_refusal)
    @test_throws "scf: no ground-state configuration for Z = 26 with charge 2; the table holds the neutral atoms Z = 1–36 and Cu⁺, Cu²⁺ and Zn²⁺" ground_state_configuration(26, 2)
end

# The spherically averaged atomic densities in def2-SVP, each atom at the origin.
# - The electron count `tr(P S) = Z − q` and the open-subshell count `tr(D S)` (1 with a partly
#   filled subshell, else 0). Class (b): a trace of n² products, each entry of P (or D) and S at
#   most its maximum, with the orbitals S-orthonormal to the eigensolver's backward error:
#   `c eps n² max|P| max|S|`, c = 8.
# - The dipole, the traceless quadrupole and the l = 4 part of the fourth moments are zero: in exact arithmetic every orbital is of one
#   `l` and the orbitals of a subshell are equally occupied, so the density is spherical. Class (b):
#   each moment is a sum of n² products whose moments of its order are at most the sum of the
#   diagonal ones in size, `c eps n² (|xx| + |yy| + |zz|)` (fourth: `|x⁴| + |y⁴| + |z⁴|`), c = 8.
@testitem "sad: atomic densities" setup = [SADRef] begin
    using LinearAlgebra: tr
    bad_count, bad_open, bad_dipole, bad_quadrupole, bad_off, bad_fourth = ntuple(_ -> Tuple{String,Int}[], 6)
    for (sym, q) in (("H", 0), ("C", 0), ("O", 0), ("Cl", 0), ("Cu", 0), ("Cu", 2), ("Zn", 0), ("Zn", 2), ("Ne", 0))
        P, D, bs, S = atomic_density(sym, "def2-svp"; q)
        n = bs.nao
        Z = Atom(sym, [0.0, 0.0, 0.0]).Z
        ne, no = tr(P * S), tr(D * S)
        bP = 8 * eps() * n^2 * maximum(abs, P) * maximum(abs, S)
        bD = 8 * eps() * n^2 * maximum(abs, D) * maximum(abs, S)
        dip = [moment(bs, P, e) for e in ((1, 0, 0), (0, 1, 0), (0, 0, 1))]
        xx, yy, zz = moment(bs, P, (2, 0, 0)), moment(bs, P, (0, 2, 0)), moment(bs, P, (0, 0, 2))
        off = [moment(bs, P, e) for e in ((1, 1, 0), (1, 0, 1), (0, 1, 1))]
        bm = 8 * eps() * n^2 * (abs(xx) + abs(yy) + abs(zz))
        println(
            "sad: $(sym) charge $(q) def2-svp, nao $(n), tr(PS) − (Z − q) = $(ne - (Z - q)) (bound $(bP)), tr(DS) = $(no), ",
            "dipole $(maximum(abs, dip)), xx − yy $(xx - yy), xx − zz $(xx - zz), off-diagonal $(maximum(abs, off)) (bound $(bm))",
        )
        abs(ne - (Z - q)) <= bP || push!(bad_count, (sym, q))
        abs(no - has_open_subshell(Z, q)) <= bD || push!(bad_open, (sym, q))
        maximum(abs, dip) <= bm || push!(bad_dipole, (sym, q))
        (abs(xx - yy) <= bm && abs(xx - zz) <= bm) || push!(bad_quadrupole, (sym, q))
        maximum(abs, off) <= bm || push!(bad_off, (sym, q))
        # Fourth moments: spherical when x⁴, y⁴, z⁴ agree and ⟨x⁴⟩ = 3⟨x²y²⟩ (the l = 4 part is zero).
        x4, y4, z4, x2y2 = (moment(bs, P, e) for e in ((4, 0, 0), (0, 4, 0), (0, 0, 4), (2, 2, 0)))
        b4 = 8 * eps() * n^2 * (abs(x4) + abs(y4) + abs(z4))
        (abs(x4 - y4) <= b4 && abs(x4 - z4) <= b4 && abs(x4 - 3x2y2) <= b4) || push!(bad_fourth, (sym, q))
    end
    @test isempty(bad_count)
    @test isempty(bad_open)
    @test isempty(bad_dipole)
    @test isempty(bad_quadrupole)
    @test isempty(bad_off)
    @test isempty(bad_fourth)
end

# The closed-shell atoms Ne and Zn: P is an RHF fixed point to the run's thresholds; the two SCF
# maps coincide at P. At the converged density P the Fock matrix F(P) is formed and diagonalized
# once, and both occupation rules are applied to those same orbitals: the aufbau rule of RHF
# (`occupations!`) and the spherical rule of the atomic run. The checks:
# - The occupation vectors are equal entry for entry (every entry is 2 or 0, written exactly), so
#   the two maps send P to the same density, bit for bit. Exact.
# - The aufbau choice is unambiguous: the gap ε_LUMO − ε_HOMO exceeds the rounding of the two
#   eigenvalues, each within `c eps n max|ε|` of the exact one (a backward-stable symmetric
#   eigensolver, ‖X'FX‖₂ = max|ε|), c = 8, so the margin is twice that. Class (b).
# - The RHF residual at P, the norm ‖FPS − SPF‖ the SCF stops on, is below the run's commutator
#   threshold, plus the rounding of its products: each entry of FPS is a sum of n² products, so
#   `c eps n² max|F| max|P| max|S|` per entry and n times that in the norm, c = 8. Class (b).
@testitem "sad: closed shells equal rhf" setup = [SADRef] begin
    using QuantumEngine.SCF: resume_scf, fock!, roothaan!, occupations!, _spherical_occupations!, _commutator!
    for sym in ("Ne", "Zn")
        st, rule = atomic_state(sym, "def2-svp")
        try
            r = resume_scf(st)
            P = st.P[1]
            copyto!(P, r.density[1])
            fock!(st.F, st.builder, st.P, st.C, st.occ)
            F = st.F[1]
            C, ε, n = st.C[1], st.ε[1], length(st.ε[1])
            residual = sqrt(_commutator!(st.err[1], F, P, st.S, st.FP, st.FPS))
            rounding = 8 * eps() * n^3 * maximum(abs, F) * maximum(abs, P) * maximum(abs, st.S)
            roothaan!(C, ε, F, st.X, st.ws)
            aufbau, spherical = zeros(n), zeros(n)
            occupations!(aufbau, ε, st.nelec[1], 2, st.options, st.ws)
            _spherical_occupations!(spherical, C, st.S, rule)
            nocc = count(>(0), aufbau)
            gap = ε[nocc + 1] - ε[nocc]
            margin = 2 * 8 * eps() * n * maximum(abs, ε)
            println(
                "sad: $(sym), occupied by aufbau $(nocc), by the spherical rule $(count(>(0), spherical)), ",
                "gap $(gap) (margin $(margin)), residual $(residual) (threshold $(st.commutator_tol), rounding $(rounding))",
            )
            @test aufbau == spherical
            @test gap > margin
            @test residual <= st.commutator_tol + rounding
        finally
            close(st)
        end
    end
end

# Cu and Cu²⁺ in def2-SVP, whose Cartesian d and f shells hold s- and p-type combinations: the
# electrons of the atomic density in each l, counted on the combinations written out in `l_electrons`,
# equal the configuration's. Class (b): each count is a trace of products over at most n² entries,
# `c eps n² Z`, c = 8.
@testitem "sad: cartesian d and f" setup = [SADRef] begin
    using QuantumEngine.SCF: ground_state_configuration
    for q in (0, 2)
        P, _, bs, S = atomic_density("Cu", "def2-svp"; q)
        @test any(s -> s.l == 3, bs.shells)
        n_l = l_electrons(bs, P, S)
        expected = ground_state_configuration(29, q)
        println("sad: Cu charge $(q), electrons per l $(n_l), table $(expected)")
        @test all(abs.(n_l .- expected) .<= 8 * eps() * bs.nao^2 * 29)
    end
end

# The unrestricted guess of the O2 triplet in 6-31G with the atomic spins m = (1, 1) and the
# broken-symmetry pattern (1, −1): the spin `tr((P_α − P_β) S)` is `Σ m_A` and the Mulliken spin of
# each atom `Σ_{μ ∈ A} ((P_α − P_β) S)_μμ` is `m_A`. Class (b): traces of n² products,
# `c eps n² max|P| max|S|`, c = 8.
@testitem "sad: spins" setup = [Fixtures] begin
    using QuantumEngine.SCF: SCFState, UnrestrictedReference, HartreeFock, DirectJK, SADGuess
    using QuantumEngine.Basis: ao_range
    using LinearAlgebra: tr
    mol = Fixtures.o2_triplet()
    bs = build_basis(mol, "6-31g")
    for m in ([1, 1], [1, -1], [0, 0], [2, -2])
        st = SCFState(UnrestrictedReference(), mol, bs, HartreeFock(DirectJK()); guess = SADGuess(; spins = m))
        close(st)
        n = bs.nao
        M = (st.P[1] - st.P[2]) * st.S
        b = 8 * eps() * n^2 * maximum(abs, st.P[1] + st.P[2]) * maximum(abs, st.S)
        atom = [sum(M[μ, μ] for s in bs.shells if s.atom == A for μ in ao_range(s)) for A in 1:2]
        println("sad: o2 spins $(m), total $(tr(M)), per atom $(atom), bound $(b)")
        @test abs(tr(M) - sum(m)) <= b
        @test all(abs.(atom .- m) .<= b)
        @test abs(tr((st.P[1] + st.P[2]) * st.S) - 16) <= b
    end
end

# The checks `SCFState` runs on a `SADGuess` before any integral: the vector lengths, the table, the
# spin bound of the partly filled subshells (O: 4 electrons and 2 holes in 2p), spins with a
# restricted reference, a ghost atom with a charge, and a basis without the orbitals of some `l`.
@testitem "sad: refused guesses" setup = [Fixtures, SADRef] begin
    using QuantumEngine.SCF: SCFState, run_scf, RestrictedReference, UnrestrictedReference, HartreeFock, DirectJK, SADGuess
    using QuantumEngine.Basis: BasisSet, Shell
    o2, water = Fixtures.o2_triplet(), Fixtures.water()
    U, R, m = UnrestrictedReference(), RestrictedReference(), HartreeFock(DirectJK())
    bo, bw = build_basis(o2, "6-31g"), build_basis(water, "sto-3g")
    @test_throws "scf: SADGuess spins has 3 entries for 2 atoms" SCFState(U, o2, bo, m; guess = SADGuess(; spins = [1, 1, 0]))
    @test_throws "scf: SADGuess charges has 1 entries for 3 atoms" SCFState(R, water, bw, m; guess = SADGuess(; charges = [0]))
    @test_throws "scf: SADGuess spin 3 of atom 1 (Z = 8, charge 0) exceeds the 4 electrons or 2 holes of its partly filled subshells" SCFState(
        U, o2, bo, m; guess = SADGuess(; spins = [3, 0])
    )
    @test_throws "scf: SADGuess gives atom 2 the spin 1; a restricted reference takes no spins" SCFState(R, water, bw, m; guess = SADGuess(; spins = [0, 1, 0]))
    @test_throws "scf: no ground-state configuration for Z = 8 with charge -2" SCFState(R, water, bw, m; guess = SADGuess(; charges = [-2, 1, 1]))
    ghost = Molecule([Atom("O", [0.0, 0.0, 0.0]), Atom("H@", [0.0, 0.0, 1.8]), Atom("H", [0.0, 1.8, 0.0])]; multiplicity = 2)
    @test_throws "scf: SADGuess gives ghost atom 2 a charge or a spin" SCFState(U, ghost, build_basis(ghost, "sto-3g"), m; guess = SADGuess(; spins = [0, 1, 0]))
    # A carbon atom whose basis holds its s shells only has no orbitals of l = 1 for 2p².
    c = atom_at_origin("C")
    full = build_basis(c, "sto-3g")
    s_only = filter(s -> iszero(s.l), full.shells)
    bs = BasisSet([Shell(s.center, s.atom, s.l, s.exponents, s.coefficients, k - 1) for (k, s) in enumerate(s_only)], length(s_only), "s only")
    @test_throws "scf: the atom's basis has 0 orbitals of l = 1; its configuration needs 3" run_scf(R, c, bs, m; guess = SADGuess())
    # A ghost atom contributes no density: its rows and columns of the guess are zero.
    bg = build_basis(ghost, "sto-3g")
    st = SCFState(U, ghost, bg, m; guess = SADGuess())
    close(st)
    g = [μ for s in bg.shells if s.atom == 2 for μ in QuantumEngine.Basis.ao_range(s)]
    @test !isempty(g) && all(iszero, st.P[1][g, :]) && all(iszero, st.P[2][:, g])
end

# The guess changes the path, not the converged state: water/6-31G (RHF and UHF) and the H3O⁺
# cation in 6-31G with the default zero atomic charges, which sum to 0 and not to the molecular
# charge +1 (the guess holds 11 electrons, the run 10), against the GWH start. All runs at
# energy_tol 1e-10: within the convergence bound 2 energy_tol (each run stops with its last energy
# change below energy_tol), and, class (c), within 20 times the measured |ΔE| (written beside each
# case).
@testitem "sad: same state as gwh" setup = [Fixtures, SADRef] begin
    using QuantumEngine.SCF: SCFState, run_scf, RestrictedReference, UnrestrictedReference, HartreeFock, DirectJK,
        SADGuess, GWHGuess, SCFOptions
    using LinearAlgebra: tr
    o = SCFOptions(energy_tol = 1.0e-10)
    m = HartreeFock(DirectJK())
    h3o = hydronium()
    cases = (
        ("water rhf", RestrictedReference(), Fixtures.water(), 1.5e-14),
        ("water uhf", UnrestrictedReference(), Fixtures.water(), 2.9e-14),
        ("h3o+ rhf", RestrictedReference(), h3o, 1.6e-13),
    )
    for (name, ref, mol, measured) in cases
        bs = build_basis(mol, "6-31g")
        rs = run_scf(ref, mol, bs, m; options = o, guess = SADGuess())
        rg = run_scf(ref, mol, bs, m; options = o, guess = GWHGuess())
        d = rs.energy - rg.energy
        println("sad: $(name), SAD $(rs.energy) in $(rs.iterations) iterations, GWH $(rg.energy) in $(rg.iterations), ΔE = $(d)")
        @test abs(d) <= 2 * o.energy_tol
        @test abs(d) <= 20 * measured
    end
    bs = build_basis(h3o, "6-31g")
    st = SCFState(RestrictedReference(), h3o, bs, m; options = o, guess = SADGuess())
    close(st)
    @test abs(tr(st.P[1] * st.S) - 11) <= 8 * eps() * bs.nao^2 * maximum(abs, st.P[1]) * maximum(abs, st.S)
end

# An RI-J+RI-K run from SAD: the natural orbitals of the guess occupy 7 orbitals of water (O: 1s,
# 2s and the three 2p; one 1s per H), above nalpha = 5, so the builder holds 7 occupied columns; the
# run converges to the energy of the RIJK run from the default guess. Both at energy_tol 1e-10:
# within the convergence bound 2 energy_tol and, class (c), 20 times the measured |ΔE| (written
# beside it). The guess occupations lie in [0, 2] and
# `C diag(occ) Cᵀ` is the guess density: class (b), each entry a sum of n products of entries of
# size at most max|C|² max(occ), `c eps n max|C|² 2`, c = 8, with the eigensolver's backward error
# carried through `S^{-1/2}` and `S^{1/2}` by the factor κ(S).
@testitem "sad: ri-k" setup = [Fixtures] begin
    using LinearAlgebra: Diagonal, cond
    using QuantumEngine.SCF: SCFState, resume_scf, run_scf, RestrictedReference, HartreeFock, RIJK, SADGuess, SCFOptions
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    m = HartreeFock(RIJK(build_basis(mol, "def2-universal-jkfit")))
    o = SCFOptions(energy_tol = 1.0e-10)
    st = SCFState(RestrictedReference(), mol, bs, m; options = o, guess = SADGuess())
    occ, C, P, κ = copy(st.occ[1]), copy(st.C[1]), copy(st.P[1]), cond(st.S)
    r = try
        @test size(st.builder.Cs[1], 2) == 7
        resume_scf(st)
    finally
        close(st)
    end
    @test all(x -> 0 <= x <= 2, occ) && count(>(0), occ) <= 7
    e = maximum(abs, C * Diagonal(occ) * C' - P)
    b = 8 * eps() * bs.nao * maximum(abs, C)^2 * 2 * κ
    println("sad: ri-k guess, max|C diag(occ) Cᵀ − P| = $(e), bound $(b)")
    @test e <= b
    rd = run_scf(RestrictedReference(), mol, bs, m; options = o)
    measured = 1.13e-11
    println("sad: ri-k, occupations $(occ[1:8]), SAD $(r.energy) in $(r.iterations) iterations, default $(rd.energy), ΔE = $(r.energy - rd.energy)")
    @test abs(r.energy - rd.energy) <= 2 * o.energy_tol
    @test abs(r.energy - rd.energy) <= 20 * measured
end

# The input keys: `guess sad|gwh|core` and the per-atom `guess_charges` and `guess_spins` lines, read
# into `InputFile` and run by `scf_from_input`; their refusals in both modes.
@testitem "sad: input keys" setup = [Fixtures] begin
    using QuantumEngine.Input: parse_inp, InputFile, MethodSpec, HF, Unrestricted
    using QuantumEngine.SCF: scf_from_input, run_scf, RestrictedReference, UnrestrictedReference, HartreeFock, PackedJK,
        SADGuess, GWHGuess, CoreGuess, SCFOptions, _input_options
    using QuantumEngine: InputError
    using QuantumEngine.IO: Logger
    geometry = """
    geometry angstrom
    O 0.0 0.0 0.1173
    H 0.0 0.7572 -0.4692
    H 0.0 -0.7572 -0.4692
    end
    """
    text(lines) = "basis sto-3g\nscf_convergence 1e-10\n" * lines * geometry
    @test parse_inp(text("")).input.guess === :default
    @test isempty(parse_inp(text("")).input.guess_charges)
    bad_guess = [w for (w, g) in (("sad", :sad), ("SAD", :sad), ("gwh", :gwh), ("Core", :core)) if parse_inp(text("guess $(w)\n")).input.guess !== g]
    @test isempty(bad_guess)
    inp = parse_inp(text("guess sad\nguess_charges 0 0 0\nguess_spins 0 1 -1\n")).input
    @test inp.guess_charges == [0, 0, 0] && inp.guess_spins == [0, 1, -1]
    for lenient in (false, true)
        @test_throws "input: <string>:3: unknown value `huckel` for `guess`; accepted: sad, gwh, core" parse_inp(text("guess huckel\n"); lenient)
        @test_throws "input: <string>:4: `guess_charges`: expected an integer, got \"0.5\"" parse_inp(text("guess sad\nguess_charges 0 0.5 0\n"); lenient)
        @test_throws "input: <string>:4: `guess_spins` has 2 values for 3 atoms" parse_inp(text("guess sad\nguess_spins 0 1\n"); lenient)
        @test_throws "input: <string>:3: `guess_charges` needs `guess sad`, got guess gwh" parse_inp(text("guess_charges 0 0 0\nguess gwh\n"); lenient)
        @test_throws "input: <string>:3: `guess_spins` needs `guess sad`, got guess default" parse_inp(text("guess_spins 0 0 0\n"); lenient)
    end
    @test_throws InputError parse_inp(text("guess\n"))
    @test_throws InputError parse_inp(text("guess sad gwh\n"))
    mol = Fixtures.water()
    bs = build_basis(mol, "sto-3g")
    lg = Logger(devnull, devnull)
    keep = Ref{Any}(nothing)
    store(r) = (keep[] = r; nothing)
    run_from(i, m) = (scf_from_input(store, i, m, bs, lg); keep[])
    for (g, guess) in ((:sad, SADGuess()), (:gwh, GWHGuess()), (:core, CoreGuess()))
        i = InputFile(; atoms = mol.atoms, scf_convergence = 1.0e-10, guess = g)
        s = run_from(i, mol)
        o = _input_options(Float64, i, bs.nao, 1, 512_000_000, false)
        r = run_scf(RestrictedReference(), mol, bs, HartreeFock(PackedJK()); options = o, guess)
        @test s.energy == r.energy && s.history == r.history
    end
    # An unrestricted run of the singlet from a broken-symmetry start on the two H atoms.
    uhf = MethodSpec(HF, Unrestricted, (0, 0), 0.0)
    i = InputFile(; atoms = mol.atoms, method = uhf, scf_convergence = 1.0e-10, guess = :sad, guess_spins = [0, 1, -1], guess_charges = [0, 0, 0])
    s = run_from(i, mol)
    o = _input_options(Float64, i, bs.nao, 1, 512_000_000, false)
    r = run_scf(UnrestrictedReference(), mol, bs, HartreeFock(PackedJK()); options = o, guess = SADGuess(; spins = [0, 1, -1]))
    @test s.energy == r.energy && s.history == r.history
    @test_throws "scf: unknown guess :huckel (expected :default, :sad, :gwh or :core)" scf_from_input(store, InputFile(; atoms = mol.atoms, guess = :huckel), mol, bs, lg)
end

# Float32: the SAD run of water/STO-3G at the automatic tolerances against the Float64 SAD run at
# energy_tol 1e-10: within the Float32 accuracy bound of "float32: rhf and uhf" (class (b), 0.187 Ha
# here), and within the Float32 run's own energy_tol, `FLOOR_MULTIPLE` times its energy floor
# `8 eps(Float32) |E|` (7.1e-4 Ha here). The second is a class (c) pin: it is not derived, it stands
# for the resolution of the Float32 run, and it holds the measured |E32 − E64| of 1.81e-5 with
# --check-bounds=yes and 1.05e-5 with --check-bounds=auto (the flags change the compiled code and
# so its rounding) with a factor of 39 to spare.
@testitem "sad: float32" setup = [Fixtures, F32SCF, ERIBound, RIRef] begin
    using QuantumEngine.SCF: SCFState, resume_scf, SCFOptions, RestrictedReference, HartreeFock, DirectJK, SADGuess, SCFResult
    function run(T, o)
        mol = Fixtures.water()
        bs = build_basis(mol, "sto-3g", T)
        st = SCFState(RestrictedReference(), mol, bs, HartreeFock(DirectJK()); options = o, guess = SADGuess())
        r = try
            resume_scf(st)
        finally
            close(st)
        end
        return r, st, bs
    end
    r64, st64, bs64 = run(Float64, SCFOptions(energy_tol = 1.0e-10))
    r32, st32, _ = run(Float32, SCFOptions{Float32}())
    @test r32 isa SCFResult{RestrictedReference, 1, Float32}
    mol = Fixtures.water()
    Ps = r64.density
    e1 = one_electron_bound(bs64, mol, Ps)
    e2, Jabs, Kabs = two_electron_bound(bs64, Ps, bound_terms, eri_tensor)
    a = arithmetic_bound(Ps, st64.H, st64.Vnn, Jabs, Kabs)
    b = e1 + e2 + overlap_bound(bs64, r64) + orthonormality_bound(st64.S, r64) + a + Float64(st32.energy_tol)
    d = abs(Float64(r32.energy) - r64.energy)
    println("sad: float32 water sto-3g, $(r32.iterations) iterations, |E32 − E64| = $(d), bound $(b), energy_tol $(st32.energy_tol)")
    @test d <= b
    @test d <= Float64(st32.energy_tol)
end

# The kernels on index-shifted and view arguments give the results of the matrix calls (`==`): the
# assembly reads and writes through the axes; `SADGuess` copies per-atom vectors in their iteration
# order.
@testitem "sad: generic indexing" setup = [Fixtures] begin
    using QuantumEngine.SCF: SADGuess, _sad_assemble!
    using OffsetArrays: OffsetArray
    g = SADGuess(; charges = OffsetArray([0, 1, -1], -2), spins = view([2, 0, 0, 1], 2:4))
    @test g.charges == [0, 1, -1] && g.spins == [0, 0, 1]
    A, B = [1.0 0.5; 0.5 2.0], fill(3.0, 1, 1)
    DA, DB = [0.2 0.0; 0.0 0.3], fill(0.5, 1, 1)
    args = ([A, B], [DA, DB], [1:2, 3:3], [1.0, -1.0])
    P, Pα, Pβ = zeros(3, 3), zeros(3, 3), zeros(3, 3)
    _sad_assemble!(P, Pα, Pβ, args...)
    @test P == [1.0 0.5 0.0; 0.5 2.0 0.0; 0.0 0.0 3.0]
    @test Pα == [0.6 0.25 0.0; 0.25 1.15 0.0; 0.0 0.0 1.25]
    @test Pβ == [0.4 0.25 0.0; 0.25 0.85 0.0; 0.0 0.0 1.75]
    Po, Pαo, Pβo = OffsetArray(zeros(3, 3), 5, -1), OffsetArray(zeros(3, 3), -3, 2), view(zeros(4, 4), 2:4, 1:3)
    @test _sad_assemble!(Po, Pαo, Pβo, args...) === Po
    @test parent(Po) == P && parent(Pαo) == Pα && collect(Pβo) == Pβ
end

# The SAD kernels allocate nothing on preallocated arguments; the entry points and the kernels hold
# (:typestable, :noboxing) on their concrete signatures.
@testitem "_sad_assemble!: allocation-free" tags = [:checks] setup = [Fixtures, SADRef] begin
    using QuantumEngine.SCF: SADGuess, SCFState, SCFOptions, RestrictedReference, UnrestrictedReference, HartreeFock, DirectJK,
        EigenWorkspace, _sad_assemble!, _spherical_occupations!, _SphericalAtom, _SADStart, _natural_orbitals!, _guess!,
        _prepare_guess, _sad_atom, _check_guess_atoms, ground_state_configuration, run_scf, _occupy_channel!,
        _configuration_counts, _guess_occupied, _max_occupied, _atom_basis, _same_shells,
        _atomic_options, _cartesian_l_projector
    using QuantumEngine.Integrals: overlap
    using StrictModeTest
    using LinearAlgebra: I
    mol = Fixtures.water()
    bs = build_basis(mol, "sto-3g")
    n = bs.nao
    st = SCFState(UnrestrictedReference(), mol, bs, HartreeFock(DirectJK()); guess = SADGuess())
    close(st)
    start = _prepare_guess(SADGuess(), mol, bs, st.Shalf, st.options, QuantumEngine.Integrals.boys!, QuantumEngine.Integrals.boys!)
    P, Pα, Pβ = zeros(n, n), zeros(n, n), zeros(n, n)
    @test (@test_noalloc _sad_assemble!(P, Pα, Pβ, start.atoms_P, start.open_D, start.ranges, start.spins)) === P
    C, occ = zeros(n, n), zeros(n)
    ws = EigenWorkspace{Float64}(n)
    @test (@test_noalloc _natural_orbitals!(C, occ, P, st.X, start, ws, 2.0)) === C
    @test (@test_noalloc _guess!(st.P, st.C, st.ε, st.occ, start, st.S, st.H, st.X, ws, (5, 5), st.options)) === 0.0
    O = Molecule([Atom("O", [0.0, 0.0, 0.0])])
    bO = build_basis(O, "sto-3g")
    rule = _SphericalAtom{Float64}(bO, ground_state_configuration(8, 0))
    CO = Matrix{Float64}(I(bO.nao))
    @test (@test_noalloc _spherical_occupations!(zeros(bO.nao), CO, overlap(bO), rule)) === 0.0
    sigs = Any[
        (_sad_assemble!, (Matrix{T}, Matrix{T}, Matrix{T}, Vector{Matrix{T}}, Vector{Matrix{T}}, Vector{UnitRange{Int}}, Vector{T})) for T in (Float64, Float32)
    ]
    for T in (Float64, Float32)
        push!(sigs, (_spherical_occupations!, (Vector{T}, Matrix{T}, Matrix{T}, _SphericalAtom{T})))
        push!(sigs, (_natural_orbitals!, (Matrix{T}, Vector{T}, Matrix{T}, Matrix{T}, _SADStart{T}, EigenWorkspace{T}, T)))
    end
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing, :noalloc)))
    # The `!` functions of a state and of the atomic rule, on the argument types of their calls.
    sA = first(atomic_state("O", "sto-3g"; options = SCFOptions()))
    close(sA)
    noalloc = Any[
        (_occupy_channel!, typeof.((st.occ[1], st.ε[1], st.C[1], st, 1, 1))),
        (_occupy_channel!, typeof.((sA.occ[1], sA.ε[1], sA.C[1], sA, 1, 2))),
        (_guess!, typeof.((st.P, st.C, st.ε, st.occ, start, st.S, st.H, st.X, ws, st.nelec, st.options))),
        (_guess!, typeof.((sA.P, sA.C, sA.ε, sA.occ, rule, sA.S, sA.H, sA.X, ws, sA.nelec, sA.options))),
    ]
    @test all(f -> f.status === :pass, test_signatures(noalloc; guarantees = (:typestable, :noboxing, :noalloc)))
    b = QuantumEngine.Integrals.boys!
    entry = Any[
        (ground_state_configuration, (Int, Int)), (_check_guess_atoms, (SADGuess, RestrictedReference, typeof(mol))),
        (_configuration_counts, (NTuple{4, Int},)), (_guess_occupied, (SADGuess, typeof(mol))),
        (_max_occupied, typeof.((bs, mol, st.options, SADGuess()))),
        (_prepare_guess, typeof.((SADGuess(), mol, bs, st.Shalf, st.options, b, b))),
        (_sad_atom, typeof.((O.atoms[1], 0, bO, st.options, b, b))), (_atom_basis, (typeof(bs), Int)),
        (_same_shells, (typeof(bs), typeof(bs))), (_atomic_options, (typeof(st.options),)),
        (_SphericalAtom{Float64}, (typeof(bO), NTuple{4, Int})),
    ]
    for T in (Float64, Float32)
        push!(entry, (_cartesian_l_projector, (Type{T}, Int, Int)))
    end
    @test all(f -> f.status === :pass, test_signatures(entry; guarantees = (:typestable, :noboxing)))
end
