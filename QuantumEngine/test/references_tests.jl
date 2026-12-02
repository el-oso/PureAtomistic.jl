# The integrals of `Integrals` against independent references: the oracle fixture's J and K
# against three agreeing codes and against the Obara–Saika reference, and the one-electron and
# electron-repulsion integrals against the Obara–Saika reference of `OSReference`.

@testitem "references: J and K of the oracle fixture" setup = [Fixtures, JKRef, BoysReference, OSReference] begin
    using QuantumEngine.Basis: ao_range
    using QuantumEngine.Integrals: IntegralThresholds, MDEngine, JKWorkspace, jk!
    bs = build_basis(Fixtures.water_eri(), "sto-3g")
    P = Fixtures.h2o_sto3g_jk_density()
    eng = MDEngine(bs; thresholds = IntegralThresholds{Float64}(schwarz = 0.0, density = 0.0, primitive = 0.0))
    J = zeros(7, 7)
    K = zeros(7, 7)
    jk!((J,), (K,), JKWorkspace(eng), eng, (P,))
    G, Nq = eri_tensor(eng)
    bJ, bK = rounding_bounds(G, Nq, P)
    # Class (b): half a unit in the sixth printed decimal of the reference, plus the rounding
    # bound 8 eps · N_q · S_abs of our sum (`rounding_bounds`). The references are the values on
    # which three codes agree: a pure-Julia McMurchie–Davidson prototype, libcint 6.1.2 and the
    # Julia integrals of GaussianBasis.jl. The oracle's `tests/scf/test_jk_verify.rs` prints,
    # without asserting, the PySCF literals J[0,0] = 18.502906 and K[0,0] = 9.697012. The K
    # literal is the value with the three O 1s–2p exchange terms subtracted: with (0l|0l),
    # l = 1..5, equal to 4.785065752, 0.136873367, 0.024477411, 0.024477411, 0.024477411,
    # 2[(00|00) + (01|01) − (02|02) − (03|03) − (04|04)] = 9.697014, and with every sign
    # positive, 9.990743. Every (ab|ab) is ≥ 0, so the literal needs negative exchange integrals.
    # Run time 6.3 s.
    @test abs(J[1, 1] - 18.502908) <= 5.0e-7 + bJ[1, 1]
    @test abs(K[1, 1] - 9.990743) <= 5.0e-7 + bK[1, 1]
    # The same entries contracted from the Obara–Saika reference: the rounding bound alone.
    sh = bs.shells
    Jref, Kref = setprecision(BigFloat, 256) do
        Jr = Kr = zero(BigFloat)
        for c in eachindex(sh), d in eachindex(sh)
            Pcd = P[ao_range(sh[c]), ao_range(sh[d])]
            all(iszero, Pcd) && continue
            Jr += sum(eri_ref(sh, 1, 1, c, d)[1][1, 1, :, :] .* Pcd)
            Kr += sum(eri_ref(sh, 1, c, 1, d)[1][1, :, 1, :] .* Pcd)
        end
        (Jr, Kr)
    end
    @test abs(J[1, 1] - Jref) <= bJ[1, 1]
    @test abs(K[1, 1] - Kref) <= bK[1, 1]
end

# The error of an entry is `|ours − ref| / S_abs`, with `S_abs` the absolute term sum of the
# 256-bit reference (`normalized_error`). An entry with `S_abs = 0` has only exactly-zero terms and
# must be exactly zero in ours. Class (c): 20 times the worst measured error, 2.1e-14 (V on
# water/6-31G*; S 5.2e-16, T 4.5e-15; on O/cc-pVQZ S 8.0e-16, T 2.1e-15, V 4.6e-16). Run time 114 s, mostly `boys_big` at large t in the nuclear attraction.
@testitem "references: one-electron against Obara–Saika" tags = [:slow] setup = [Fixtures, BoysReference, OSReference] begin
    using QuantumEngine.Basis: ao_range
    using QuantumEngine.Integrals: overlap, kinetic, nuclear_attraction
    tol = 20 * 2.1e-14
    o = Molecule([Atom("O", [0.0, 0.0, 0.0])])
    for (mol, name) in ((Fixtures.water(), "6-31g*"), (o, "cc-pvqz"))
        bs = build_basis(mol, name)
        sh = bs.shells
        ours = (overlap(bs), kinetic(bs), nuclear_attraction(bs, mol))
        worst = zeros(3)
        for a in eachindex(sh), b in 1:a
            refs = (overlap_ref(sh, a, b), kinetic_ref(sh, a, b), nuclear_ref(sh, mol, a, b))
            for (q, (V, S)) in enumerate(refs)
                M = ours[q]
                for j in axes(V, 2), i in axes(V, 1)
                    μ, ν = ao_range(sh[a])[i], ao_range(sh[b])[j]
                    worst[q] = max(worst[q], normalized_error(M[μ, ν], V[i, j], S[i, j]), normalized_error(M[ν, μ], V[i, j], S[i, j]))
                end
            end
        end
        @test all(worst .<= tol)
    end
end

# As the one-electron item; class (c): 20 times the worst measured error, 6.9e-16 (every class
# up to (dd|dd) on water/6-31G*; 5.8e-16 on water_eri()/6-31G*, 3.9e-16 for (ff|ff) and (gg|ss),
# 5.4e-16 for (hs|hs)). Run time 3.3 s. `Fixtures.water()` has O off the origin, so
# its one-center quartets of odd total angular momentum are exactly zero only because the
# one-center pairs keep P = A exactly; `Fixtures.water_eri()` has O at the origin.
@testitem "references: ERIs against Obara–Saika" setup = [Fixtures, BoysReference, OSReference] begin
    using QuantumEngine.Basis: ncart
    using QuantumEngine.Integrals: IntegralThresholds, MDEngine, eri_shell_quartet!
    tol = 20 * 6.9e-16
    off = IntegralThresholds{Float64}(schwarz = 0.0, density = 0.0, primitive = 0.0)
    # The largest normalized error over the quartets (Inf on a nonzero entry where S_abs = 0).
    function worst_error(bs, quartets)
        eng = MDEngine(bs; thresholds = off)
        ws = eng.workspaces[1]
        sh = bs.shells
        worst = 0.0
        for (a, b, c, d) in quartets
            buf = eri_shell_quartet!(zeros(ncart.((sh[a].l, sh[b].l, sh[c].l, sh[d].l))...), ws, eng, a, b, c, d)
            V, S = eri_ref(sh, a, b, c, d)
            worst = max(worst, maximum(normalized_error.(buf, V, S)))
        end
        return worst
    end
    # Water/6-31G*: one quartet of each ordered class up to (dd|dd), the shells of each angular
    # momentum taken in turn from the lists below, so that the classes mix centers and
    # contraction lengths.
    for mol in (Fixtures.water(), Fixtures.water_eri())
        bs = build_basis(mol, "6-31g*")
        sh = bs.shells
        byl = [[s for s in eachindex(sh) if sh[s].l == l] for l in 0:2]
        @test byl == [[1, 2, 4, 7, 8, 9, 10], [3, 5], [6]]
        order = [[7, 4, 10, 2, 8, 9, 1], [3, 5], [6]]
        turn = [0, 0, 0]
        pick(l) = (turn[l + 1] += 1; order[l + 1][mod1(turn[l + 1], length(order[l + 1]))])
        quartets = [(pick(la), pick(lb), pick(lc), pick(ld)) for la in 0:2, lb in 0:2, lc in 0:2, ld in 0:2]
        @test worst_error(bs, vec(quartets)) <= tol
    end
    # (ff|ff) and (gg|ss) on water/cc-pVQZ, (hs|hs) on water/cc-pV5Z.
    mol = Fixtures.water()
    qz = build_basis(mol, "cc-pvqz")
    first_shell(bs, atom, l) = findfirst(s -> s.atom == atom && s.l == l, bs.shells)
    fO, fH1, fH2 = first_shell(qz, 1, 3), first_shell(qz, 2, 3), first_shell(qz, 3, 3)
    gO, sH1, sH2 = first_shell(qz, 1, 4), first_shell(qz, 2, 0), first_shell(qz, 3, 0)
    @test worst_error(qz, [(fO, fH1, fH2, fO), (gO, gO, sH1, sH2)]) <= tol
    fz = build_basis(mol, "cc-pv5z")
    hO, sH1, sH2 = first_shell(fz, 1, 5), first_shell(fz, 2, 0), first_shell(fz, 3, 0)
    @test worst_error(fz, [(hO, sH1, hO, sH2)]) <= tol
end
