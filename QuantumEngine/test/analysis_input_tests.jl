# The analysis of an input file.

@testmodule AnalysisInputs begin
    using QuantumEngine
    h2(lines = "", method = "rhf") = "multiplicity 1\nbasis sto-3g\nmethod $method\nrun qtaim\n" * lines * "geometry bohr\nH 0 0 -0.7\nH 0 0 0.7\nend\n"
    # The path of an input of H2 in the new directory `dir`, with the keyword lines `lines`.
    function input(dir, lines = ""; name = "h2.inp", method = "rhf")
        file = joinpath(dir, name)
        write(file, h2(lines, method))
        return file
    end
end

@testitem "analysis input: h2" setup = [AnalysisInputs] begin
    using QuantumEngine.Analysis: analysis_from_input, read_cube, write_ext
    A = AnalysisInputs
    mktempdir() do dir
        r = analysis_from_input(A.input(dir, "bader_method grid\nexport_cube true\n"); resolution = 0.3)
        a = only(r.analysis)
        @test r.files == [joinpath(dir, "h2." * x) for x in ("ext", "int", "sum", "sumviz", "cube")] && all(isfile, r.files)
        # The energy of the captured report test/oracle/captured/h2_qtaim.stdout.
        @test r.summary.energy ≈ -1.116714325176 atol = 1.0e-9
        @test a.energy == r.summary.energy && a.name == "h2" && a.partition.method === :grid_bader
        @test read(joinpath(dir, "h2.ext"), String) == sprint(write_ext, a)
        cube = read_cube(joinpath(dir, "h2.cube"))
        @test cube.grid.n == (40, 40, 40)
        @test sum(cube.data) * prod(cube.grid.step) ≈ 2 atol = 0.05
        log = read(joinpath(dir, "h2.log"), String)
        @test occursin("Total Energy:       -1.1167143", log) && all(f -> occursin("Wrote " * f, log), r.files)
    end
end

@testitem "analysis input: options" tags = [:checks] setup = [AnalysisInputs] begin
    using QuantumEngine.Analysis: analysis_from_input
    A = AnalysisInputs
    mktempdir() do dir
        # One report under another name; the keyword argument goes before the input's.
        out = joinpath(dir, "other.log")
        r = analysis_from_input(A.input(dir, "bader_method grid\n"); output = out, resolution = 0.3, what = (:int,), partition = :near_grid)
        @test r.files == [joinpath(dir, "other.int")] && isfile(out) && only(r.analysis).partition.method === :near_grid
        # A small box: the warning of the lost electrons is in the log.
        r = analysis_from_input(A.input(dir); resolution = 0.3, margin = 1.5, what = (:int,), partition = :grid_bader)
        @test occursin("Warning: analysis: the raw sum over the grid holds", read(joinpath(dir, "h2.log"), String))
        @test occursin("electrons are missing", read(joinpath(dir, "h2.int"), String))
        # Only the cube file.
        r = analysis_from_input(A.input(dir, "export_cube true\n"); what = (), output = joinpath(dir, "c.log"))
        @test isempty(r.analysis) && r.files == [joinpath(dir, "c.cube")]
    end
end

@testitem "analysis input: errors" setup = [AnalysisInputs] begin
    using QuantumEngine.Analysis: analysis_from_input
    A = AnalysisInputs
    mktempdir() do dir
        @test_throws "analysis: unknown report :elf; the reports are qtaim, ext, int, sum, sumviz" analysis_from_input(A.input(dir); what = (:elf,))
        @test_throws "analysis: the partition method must be :near_grid or :grid_bader, got :grid" analysis_from_input(A.input(dir); partition = :grid)
        @test_throws "analysis: the resolution of a grid must be finite and positive, got 0.0" analysis_from_input(A.input(dir); resolution = 0)
        @test_throws "analysis: the nucleus of atom 1 is closer than 3.75 bohr to the edge of the grid" analysis_from_input(A.input(dir); margin = 1.5)
        @test_throws "an effective core potential is requested" analysis_from_input(A.input(dir, "ecp def2\n"))
        @test_throws "not implemented (13-analysis): the density of a method with a correlation energy" analysis_from_input(A.input(dir; method = "mp2"))
        @test_throws "use bader_method grid" analysis_from_input(A.input(dir, "smearing 300\n"))
        @test_throws "would overwrite the input file" analysis_from_input(A.input(dir; name = "h2.sum"))
        # Every check is before the calculation, which opens the log.
        @test !isfile(joinpath(dir, "h2.log"))
        for lenient in (false, true)
            @test_throws "input: <string>:1: unknown value `henkelman` for `bader_method`; accepted: near_grid, grid" parse_inp("bader_method henkelman\n" * A.h2(); lenient)
        end
        @test parse_inp(A.h2()).input.bader_method === :near_grid
        @test parse_inp("bader_method Near_Grid\n" * A.h2()).input.bader_method === :near_grid
    end
end
