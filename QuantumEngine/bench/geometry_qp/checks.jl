# The checks of the PureQP gate, run in its own environment (the candidates are not dependencies of
# the package, so they are not in the test environment):
#
#     julia --check-bounds=yes --project=QuantumEngine/bench/geometry_qp QuantumEngine/bench/geometry_qp/checks.jl
#
# They cover the tetraglycine builder, the problems, the agreement of the candidates, the StrictMode
# proofs of the candidate kernels and the verdict rule. Nothing is timed except one smoke run of
# `time_cell` that exercises the harness on a single small cell.

using Test
include(joinpath(@__DIR__, "gate.jl"))
using .GeometryQPGate: AGREEMENT_C, ALL_ARMS, KKT_ARMS, Problem, agreement, arm_proof, cell_row, dimension, problems, time_cell, verdict
using .GeometryQPGate.Tetraglycine
using LinearAlgebra: Symmetric, cholesky, issuccess, rank

const PS = problems()

@testset "tetraglycine" begin
    el, X = Tetraglycine.build()
    @test length(el) == 31
    @test sort(collect(keys(Dict(e => count(==(e), el) for e in unique(el))))) == ["C", "H", "N", "O"]
    @test (count(==("C"), el), count(==("H"), el), count(==("N"), el), count(==("O"), el)) == (8, 14, 4, 5)
    d(i, j) = Tetraglycine.distance(X[i], X[j])
    # The first residue's atoms are 1–4, each later residue's are 8 + 7 (i − 2) + 1…4.
    idx(i) = i == 1 ? (n = 1, ca = 2, c = 3, o = 4) : (b = 8 + 7 * (i - 2); (n = b + 1, ca = b + 2, c = b + 3, o = b + 4))
    for i in 1:4
        r = idx(i)
        @test d(r.n, r.ca) ≈ Tetraglycine.ENGH_HUBER_BONDS.N_CA atol = 1.0e-12
        @test d(r.ca, r.c) ≈ Tetraglycine.ENGH_HUBER_BONDS.CA_C atol = 1.0e-12
        @test d(r.c, r.o) ≈ Tetraglycine.ENGH_HUBER_BONDS.C_O atol = 1.0e-12
        @test Tetraglycine.angle(X[r.n], X[r.ca], X[r.c]) ≈ Tetraglycine.ENGH_HUBER_ANGLES.N_CA_C atol = 1.0e-9
        @test Tetraglycine.angle(X[r.ca], X[r.c], X[r.o]) ≈ Tetraglycine.ENGH_HUBER_ANGLES.CA_C_O atol = 1.0e-9
        i == 4 && continue
        s = idx(i + 1)
        @test d(r.c, s.n) ≈ Tetraglycine.ENGH_HUBER_BONDS.C_N atol = 1.0e-12
        @test Tetraglycine.angle(X[r.ca], X[r.c], X[s.n]) ≈ Tetraglycine.ENGH_HUBER_ANGLES.CA_C_N atol = 1.0e-9
        @test Tetraglycine.angle(X[r.c], X[s.n], X[s.ca]) ≈ Tetraglycine.ENGH_HUBER_ANGLES.C_N_CA atol = 1.0e-9
        # The planar peptide group: O=C–N sums with CA–C=O and CA–C–N to 360°; the table's 123.0° is
        # within 0.25° of the planar value.
        @test Tetraglycine.angle(X[r.o], X[r.c], X[s.n]) ≈ 123.0 atol = 0.25
        @test Tetraglycine.dihedral(X[r.n], X[r.ca], X[r.c], X[s.n]) ≈ 120.0 atol = 1.0e-9
        @test abs(Tetraglycine.dihedral(X[r.ca], X[r.c], X[s.n], X[s.ca])) ≈ 180.0 atol = 1.0e-9
        @test Tetraglycine.dihedral(X[r.c], X[s.n], X[s.ca], X[s.c]) ≈ -120.0 atol = 1.0e-9
    end
    @test minimum(d(i, j) for i in 1:31 for j in (i + 1):31) > 0.9
    # A tree: 30 bonds under the covalent-radius criterion of the redundant internals.
    mol = GeometryQPGate.molecule("tetraglycine")
    ri = GeometryQPGate.internals(mol)
    @test count(p -> p.kind === GeometryQPGate.Stretch, ri.primitives) == 30
    @test ri.rank == 3 * 31 - 6
end

@testset "problems" begin
    @test length(PS) == 22
    @test sort(unique(p.molecule for p in PS)) == ["benzene", "tetraglycine", "water"]
    # 12 rows are a frozen atom and nine internal rows, which water (three internal coordinates) lacks.
    @test !any(p -> p.molecule == "water" && length(p.r) == 12, PS)
    @test count(p -> p.molecule != "water", PS) == 16
    @test [dimension(p) for p in PS if p.hessian == "lindh"][[1, 4, 8]] == [9, 36, 93]
    for p in PS
        n, m = dimension(p), length(p.r)
        @test size(p.H) == (n, n) && size(p.C) == (m, n) && all(!iszero, p.r)
        @test p.H == p.H'
        @test issuccess(cholesky(Symmetric(p.H); check = false))
        @test rank(p.C) == m
        @test all(isfinite, p.g) && !iszero(p.g)
    end
    # The two Hessians of a molecule differ (the BFGS updates changed the model Hessian).
    @test all(m -> first(p for p in PS if p.molecule == m && p.hessian == "lindh").H != first(p for p in PS if p.molecule == m && p.hessian == "bfgs").H, ("water", "benzene", "tetraglycine"))
end

@testset "qp candidates agree" begin
    worst = Dict(a => 0.0 for a in ALL_ARMS)
    for p in PS
        a = agreement(p, ALL_ARMS)
        for name in ALL_ARMS
            worst[name] = max(worst[name], a.arms[name].deviation, a.arms[name].residual)
        end
        for name in setdiff(ALL_ARMS, ("ipnewton",))
            @test a.arms[name].deviation <= AGREEMENT_C
            @test a.arms[name].residual <= AGREEMENT_C
        end
    end
    for (name, w) in sort(collect(worst))
        println("agreement: $name worst $(w) κ eps (bound $(AGREEMENT_C))")
    end
    # Optimization.jl's IPNewton stops where its step is zero, short of the KKT solution on some cells.
    @test_broken worst["ipnewton"] <= AGREEMENT_C
end

@testset "StrictMode proofs of the arms" begin
    p = first(PS)
    for name in ("kkt_getrf", "kkt_lu", "kkt_bk", "daqp")
        @test isnothing(arm_proof(name, p))
    end
    # PureIPM's solve! has a noboxing finding (a runtime tuple index), and Optimization.jl's solve
    # runs through dynamic dispatch: neither arm is timed until its finding is resolved.
    @test_broken isnothing(arm_proof("ipm", p))
    @test_broken isnothing(arm_proof("ipnewton", p))
    @test_throws "arm ipm fails its StrictModeTest proof, so it is not timed" GeometryQPGate.require_proofs(("daqp", "ipm"), p)
    @test isnothing(GeometryQPGate.require_proofs(("daqp", "kkt_getrf", "kkt_lu", "kkt_bk"), p))
end

@testset "StrictMode proofs of the scan helpers" begin
    using StrictModeTest: test_signatures
    S = GeometryQPGate.ConstrainedStepScan
    V, M = Vector{Float64}, Matrix{Float64}
    D = S._QPData{Float64}
    sigs = [
        (S._bounds!, (V, V)),
        (S._gradient!, (V, V, D)),
        (S._hessian!, (M, V, D)),
        (S._constraints!, (V, V, D)),
        (S._constraint_jacobian!, (M, V, D)),
        (S.daqp_workspace, (M, V, M, V)),
    ]
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
    # PureIPM's setup returns a union of workspace types, so its constructor is unproven (SM0108).
    @test_broken all(f -> f.status === :pass, test_signatures([(S.ipm_workspace, (M, V, M, V))]; guarantees = (:typestable, :noboxing)))
    noalloc = filter(s -> endswith(string(nameof(s[1])), "!"), sigs)
    @test all(f -> f.status === :pass, test_signatures(noalloc; guarantees = (:noalloc,)))
end

@testset "verdict rule" begin
    cell(name; daqp, aa_daqp = daqp, ipm = 2daqp, aa_ipm = ipm, kkt = nothing, ipnewton = nothing, ipn_dev = 0.0) = Dict{String, Any}(
        "problem" => name,
        "arms" => merge(
            Dict{String, Any}(
                nm => Dict{String, Any}("median_ns" => Float64(t), "deviation" => 0.0, "residual" => 0.0) for (nm, t) in
                    (("daqp", daqp), ("aa_daqp", aa_daqp), ("ipm", ipm), ("aa_ipm", aa_ipm))
            ),
            isnothing(kkt) ? Dict{String, Any}() : Dict{String, Any}("kkt_getrf" => Dict{String, Any}("median_ns" => Float64(kkt), "deviation" => 0.0, "residual" => 0.0)),
            isnothing(ipnewton) ? Dict{String, Any}() : Dict{String, Any}("ipnewton" => Dict{String, Any}("median_ns" => Float64(ipnewton), "deviation" => ipn_dev, "residual" => 0.0)),
        ),
    )
    rows(cells) = [cell_row(c) for c in cells]
    # A candidate 2× faster than PureDAQP with a 5 % A/A band on every cell wins.
    win = rows([cell("a"; daqp = 100, aa_daqp = 105, kkt = 50), cell("b"; daqp = 200, aa_daqp = 190, kkt = 90)])
    @test verdict(win).ships == "kkt"
    @test win[1].band ≈ 0.05
    @test win[1].kkt.ratio ≈ 0.5 && win[1].kkt.speedup ≈ 2.0
    # One cell inside the band (97 against 100 with a 5 % band) and the PureQP algorithm ships.
    close = rows([cell("a"; daqp = 100, aa_daqp = 105, kkt = 50), cell("b"; daqp = 100, aa_daqp = 105, kkt = 97)])
    @test verdict(close).ships == "PureDAQP"
    @test !close[2].kkt.wins
    # The reference is the faster PureQP arm of the cell: IPM at 80 against DAQP at 100.
    ipm = rows([cell("a"; daqp = 100, ipm = 80, aa_ipm = 82, kkt = 90)])
    @test ipm[1].ref == "ipm" && ipm[1].band ≈ 0.025
    @test verdict(ipm).ships == "PureIPM"
    # A candidate whose step is off by more than the bound never wins, however fast.
    off = rows([cell("a"; daqp = 100, ipnewton = 1, ipn_dev = 2 * AGREEMENT_C)])
    @test !off[1].ipnewton.accurate && !off[1].ipnewton.wins
    # An arm not timed on every cell is undecided.
    @test verdict(rows([cell("a"; daqp = 100, kkt = 10)])).undecided == [:ipnewton]
    @test_throws "gate: no cells" verdict(NamedTuple[])
end

@testset "time_cell harness" begin
    p = first(p for p in PS if p.molecule == "water" && p.hessian == "lindh" && length(p.r) == 3)
    c = time_cell(p, ("daqp", "kkt_getrf"))
    @test sort(collect(keys(c.arms))) == ["aa_daqp", "daqp", "kkt_getrf"]
    @test all(a -> length(a.samples_ns) >= 7 * 5 && a.median_ns > 0, values(c.arms))
    row = cell_row(Dict("problem" => c.problem, "arms" => Dict(k => Dict("median_ns" => a.median_ns, "deviation" => a.deviation, "residual" => a.residual) for (k, a) in c.arms)))
    @test row.ref == "daqp"
end
