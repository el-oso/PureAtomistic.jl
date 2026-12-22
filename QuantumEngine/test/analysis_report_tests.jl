# The analysis of a density in one call, and its reports.

@testmodule ReportRuns begin
    using QuantumEngine
    using QuantumEngine.Analysis: DensityAnalysis, analyze_density, write_reports
    using ..Fixtures
    using ..AnalysisRuns: rhf
    using ..OracleHarness: captured

    # The analyses of H2 at 0.15 bohr and of water at 0.3 bohr in STO-3G, each made once per process.
    const ANALYSES = Dict{Tuple{Symbol, Symbol}, Any}()
    function analysis(name::Symbol, method::Symbol = :near_grid)
        mol = name === :h2 ? Fixtures.h2() : Fixtures.water()
        bs, scf = rhf(name, mol, "sto-3g")
        return get!(ANALYSES, (name, method)) do
            analyze_density(scf, bs, mol; name = String(name), resolution = name === :h2 ? 0.15 : 0.3, partition = method)
        end
    end

    # `a` with some fields replaced.
    with(a::DensityAnalysis; kw...) = DensityAnalysis((get(kw, f, getfield(a, f)) for f in fieldnames(DensityAnalysis))...)

    text(f, a) = sprint(f, a)
    # The numbers and words of the lines of `s` after the line `header` and its rule, up to a line that is a rule or empty.
    function table(s, header)
        lines = split(s, '\n')
        i = findfirst(l -> startswith(l, header), lines)
        rows = lines[(i + 2):end]
        return [split(l) for l in rows[1:(findfirst(l -> isempty(strip(l)) || startswith(l, "---") || startswith(l, " The "), rows) - 1)]]
    end
    numbers(row) = parse.(Float64, row)
    # The titles of the sections of a report.
    sections(s) = [l for l in split(s, '\n') if occursin(r"^(\d|[IV]+)\. [A-Z]", l)]
    # Whether every value of `row` is that of `x` rounded to `digits` decimals.
    printed(row, x, digits) = length(row) == length(x) && all(abs(p - v) <= 0.5000001 * 10.0^-digits for (p, v) in zip(numbers(row), x))
end

# Every number of the reports on the basins belongs to the one partition of the analysis: it is computed here again from it.
@testitem "report: one partition" setup = [Fixtures, AnalysisRuns, OracleHarness, ReportRuns] begin
    using QuantumEngine.Analysis: basin_properties, delocalization_indices, basin_lagrangian, evaluate_density, write_int, write_sum, write_sumviz
    using QuantumEngine.IO: parse_json_value
    using QuantumEngine.Units: AU_TO_DEBYE
    R = ReportRuns
    mol = Fixtures.water()
    bs, scf = AnalysisRuns.rhf(:water, mol, "sto-3g")
    charges = map((:near_grid, :grid_bader)) do method
        a = R.analysis(:water, method)
        p = a.partition
        @test p.method === method
        r = basin_properties(evaluate_density(scf, bs, p.grid; tau = true), p, mol, bs)
        λ, δ = delocalization_indices(scf, bs, p, method === :near_grid ? [x.population for x in r.atoms] : nothing)
        L = basin_lagrangian(scf, bs, p)
        int, sum_file = R.text(write_int, a), R.text(write_sum, a)
        @test occursin(method === :near_grid ? "grid-based Bader partition (near-grid)" : "grid-based Bader partition (oracle's grid ascent)", int)
        rows, short = R.table(int, " Atom  Sym  Z    N(Omega)"), R.table(sum_file, " Atom  Sym  Z    N(Omega)")
        dipoles, quadrupoles = R.table(int, " Atom  Sym   mu_x"), R.table(int, " Atom  Sym   Q_xx")
        for (i, x) in pairs(r.atoms)
            Q = x.quadrupole
            @test rows[i][1:3] == short[i][1:3] == string.([i, mol.atoms[i].symbol, mol.atoms[i].Z])
            @test R.printed(rows[i][4:5], [x.population, x.charge], 5) && R.printed(short[i][4:5], [x.population, x.charge], 5)
            @test R.printed(rows[i][6:7], [x.volume, x.volume_001], 4) && R.printed(short[i][8:9], [x.volume_001, x.volume], 4)
            @test R.printed(rows[i][8:8], [x.energy], 8) && R.printed(short[i][7:7], [x.energy], 8)
            @test R.printed(rows[i][9:9], [λ[i]], 5) && R.printed(short[i][10:10], [λ[i]], 5)
            @test R.numbers(rows[i][10:10]) ≈ [L[i]] rtol = 1.0e-6
            @test R.printed(dipoles[i][3:8], [x.dipole; x.dipole .* AU_TO_DEBYE], 6)
            @test R.printed(quadrupoles[i][3:8], [Q[1, 1], Q[2, 2], Q[3, 3], Q[1, 2], Q[1, 3], Q[2, 3]], 6)
        end
        # Both reports have δ between different atoms, and nothing on the diagonal.
        for s in (int, sum_file)
            for (i, row) in enumerate(R.table(s, " Atom           O1"))
                others = [j for j in 1:3 if j != i]
                @test row[i + 1] == "-" && R.printed(row[others .+ 1], δ[i, others], 5)
            end
        end
        viz = parse_json_value(R.text(write_sumviz, a))
        atoms = viz.items[findfirst(==("atoms"), viz.keys)].items
        @test [x.items[findfirst(==("bader_charge"), x.keys)].num for x in atoms] == [x.charge for x in r.atoms]
        [x.charge for x in r.atoms]
    end
    @test abs(charges[1][1] - charges[2][1]) > 0.01
end

@testitem "report: ext" setup = [Fixtures, AnalysisRuns, OracleHarness, ReportRuns] begin
    using QuantumEngine.Analysis: write_ext, write_reports
    R = ReportRuns
    a = R.analysis(:h2)
    mktempdir() do dir
        files = write_reports(joinpath(dir, "h2"), a)
        @test files == [joinpath(dir, "h2." * x) for x in ("ext", "int", "sum", "sumviz")] && all(isfile, files)
        ours, oracle = OracleHarness.ext_report(files[1]), OracleHarness.ext_report(OracleHarness.captured("h2_qtaim.ext"))
        @test keys(ours) == keys(oracle)
        for (k, v) in oracle
            @test ours[k] ≈ v atol = (startswith(k, "n_") ? 0 : 1.0e-5)
        end
        @test write_reports(joinpath(dir, "b"), a; what = (:sum,)) == [joinpath(dir, "b.sum")]
        @test_throws "analysis: unknown report :qtaim; the reports are ext, int, sum, sumviz" write_reports(joinpath(dir, "c"), a; what = (:ext, :qtaim))
        @test !isfile(joinpath(dir, "c.ext"))
        # The sections are those of the oracle's files, which the claims of a zero-flux surface and of AIMAll are not among.
        for (file, ext) in zip(files, ("ext", "int", "sum"))
            s = read(file, String)
            for name in ("water_rhf_631g_aimqb", "benzene_rhf_sto3g_aimqb", "water_dimer_rhf_sto3g_aimqb")
                titles = R.sections(read(OracleHarness.captured("$name.$ext"), String))
                @test length(titles) == 4 && issubset(titles, R.sections(s))
            end
            @test !occursin(r"zero-flux|aimall|keith|0\.429|E_NCI"i, s)
        end
    end
    s = R.text(write_ext, a)
    # The kinetic-energy density of one even orbital vanishes at its center, so |V|/G is infinite. The estimate of E_HB uses the approximate one.
    @test occursin("|V|/G:                    inf", s)
    @test occursin("E_HB (Espinosa):               -163.888", s)
    @test occursin("Poincaré-Hopf Characteristic: N_NACP - N_BCP + N_RCP - N_CCP = 1 [SATISFIED (= 1)]", s)
end

# The rows of the tables have the columns of the oracle's: the decimal points are at the same places.
@testitem "report: layout" tags = [:checks] setup = [Fixtures, AnalysisRuns, OracleHarness, ReportRuns] begin
    using QuantumEngine.Analysis: write_ext, write_int, write_sum
    R = ReportRuns
    a = R.analysis(:water)
    function row(s, header, k)
        lines = split(s, '\n')
        l = lines[findfirst(l -> startswith(l, header), lines) + 1 + k]
        return findall(==('.'), collect(l))
    end
    for (f, ext, headers) in (
                (write_ext, "ext", (" Atom   Z ", " BCP   Bond           R_e", " BCP   Bond           G(r)")),
                (write_int, "int", (" Atom  Sym  Z ", " Atom  Sym   mu_x", " Atom  Sym   Q_xx")),
                (write_sum, "sum", (" Atom  Sym  Z ", " BCP  Bond ")),
            ), h in headers
        ours, oracle = R.text(f, a), read(OracleHarness.captured("water_rhf_631g_aimqb.$ext"), String)
        @test row(ours, h, 1) == row(oracle, h, 1)
        h == " Atom  Sym  Z " && @test row(ours, h, 5) == row(oracle, h, 5)
    end
end

@testitem "report: formats" setup = [Fixtures, AnalysisRuns, OracleHarness, ReportRuns] begin
    using QuantumEngine.Analysis: report
    using QuantumEngine.IO: parse_json_value, JSONNull
    R = ReportRuns
    a = R.with(R.analysis(:water); name = "water \"é\"\\\n")
    get_key(v, k) = v.items[findfirst(==(k), v.keys)]
    v = parse_json_value(report(a; format = :json))
    @test get_key(v, "system").str == a.name
    @test length(get_key(v, "notes").items) == 3
    points, basins, delta = (get_key(v, k).items for k in ("critical_points", "bader_basins", "delocalization_indices"))
    @test [get_key(p, "Rho").num for p in points] == [p.rho for p in a.points]
    @test [get_key(b, "Bader_Charge").num for b in basins] == [x.charge for x in a.atoms]
    @test [get_key(b, "LI_A").num for b in basins] == a.lambda
    @test all(p -> (get_key(p, "Ellipticity").kind == JSONNull) == (get_key(p, "Type").str != "BCP"), points)
    @test Set(get_key(p, "Bond").str for p in points if get_key(p, "Type").str == "BCP") == Set(["O1 - H2", "O1 - H3"])
    @test get_key(delta[1], "O1").kind == JSONNull && get_key(delta[1], "H2").num == a.delta[1, 2] == get_key(delta[2], "O1").num
    # The other two formats have the same tables, with the same number of cells in every row.
    csv, markdown = report(a; format = :csv), report(a)
    blocks = split(csv, "\n=== ")[2:end]
    @test length(blocks) == 4 && count(l -> startswith(l, "## "), split(markdown, '\n')) == 4
    for (b, k) in zip(blocks, ("atoms", "critical_points", "bader_basins", "delocalization_indices"))
        lines = split(strip(b, '\n'), '\n')[2:end]
        first_row = get_key(v, k).items[1]
        @test split(lines[1], ',') == first_row.keys && length(lines) == 1 + length(get_key(v, k).items)
        @test allequal(count(==(','), l) for l in lines)
        for l in lines
            @test occursin("| " * replace(l, "," => " | ") * " |", markdown)
        end
    end
    @test_throws "analysis: the format of a report is :markdown, :csv or :json, got :html" report(a; format = :html)
end

@testitem "report: warnings" setup = [Fixtures, AnalysisRuns, OracleHarness, ReportRuns] begin
    using QuantumEngine.Analysis: BondPath, analyze_density, report, write_ext, write_int, write_sum
    R = ReportRuns
    near, raw = R.analysis(:water), R.analysis(:water, :grid_bader)
    for f in (write_int, write_sum, report)
        s(a) = f === report ? report(a) : R.text(f, a)
        @test !occursin("WARNING", s(R.with(near; total = 9.96))) && !occursin("WARNING", s(R.with(raw; total = 10.09)))
        @test occursin("Electrons on the grid: 9.94000 of 10", s(R.with(near; total = 9.94)))
        @test occursin("WARNING: 0.060 electrons are missing: they are outside the grid. Widen the margin of the grid", s(R.with(near; total = 9.94)))
        @test occursin("or lost next to the nuclei by its spacing", s(R.with(raw; total = 9.94)))
        @test occursin("WARNING: 0.110 electrons too many", s(R.with(raw; total = 10.11)))
    end
    for f in (write_ext, write_sum)
        @test !occursin("incomplete", R.text(f, near)) && occursin("The search for critical points is incomplete", R.text(f, R.with(near; complete = false)))
    end
    b = near.paths[1]
    stopped = [BondPath{Float64}(b.points, b.bonded_atoms, b.path_length, b.distance, false); near.paths[2:end]]
    @test occursin("The path of BCP 1 does not reach two nuclei", R.text(write_ext, R.with(near; paths = stopped)))
    # The density of neutral H2 is not that of a molecule with one electron more or less.
    bs, scf = AnalysisRuns.rhf(:h2, Fixtures.h2(), "sto-3g")
    ion = Molecule(Fixtures.h2().atoms; charge = 1, multiplicity = 2)
    @test_throws "analysis: the density has 2 electrons, but the molecule has 1" analyze_density(scf, bs, ion)
end

# An ion, an open shell and a ghost atom: the charges add up to that of the molecule.
@testitem "report: cation" tags = [:checks] setup = [AnalysisRuns, OracleHarness, ReportRuns] begin
    using QuantumEngine.Analysis: analyze_density, write_int, write_sum
    R = ReportRuns
    mol = Molecule([Atom("He", [0.0, 0, -0.7]), Atom("H", [0.0, 0, 0.8]), Atom("H@", [0.0, 0, 3])]; charge = 0, multiplicity = 2)
    bs, scf = AnalysisRuns.uhf(:heh, mol, "sto-3g")
    a = analyze_density(scf, bs, mol; resolution = 0.2)
    println("report: cation: HeH total ", a.total, " charges ", [x.charge for x in a.atoms])
    @test a.atoms[3].charge == 0 && abs(sum(x -> x.charge, a.atoms)) < 0.05
    ion = Molecule([Atom("H", [0.0, 0, -1]), Atom("H", [0.0, 0, 1])]; charge = 1, multiplicity = 2)
    bs, scf = AnalysisRuns.uhf(:h2_cation, ion, "sto-3g")
    a = analyze_density(scf, bs, ion; resolution = 0.2)
    println("report: cation: H2+ total ", a.total, " charges ", [x.charge for x in a.atoms])
    @test sum(x -> x.charge, a.atoms) ≈ 1 atol = 0.05
    @test occursin(" Expected Total:    1.00000     1.00000", R.text(write_int, a))
    @test occursin("(Target: 1.00000)", R.text(write_sum, a))
end
