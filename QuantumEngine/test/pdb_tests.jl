@testmodule PDBFiles begin
    using QuantumEngine
    using QuantumEngine.IO: read_pdb

    # A fixed-width `record` line (`ATOM  ` or `HETATM`) with atom name `name`, the coordinate
    # fields `x`, `y`, `z` (columns 31–38, 39–46, 47–54) and the element `el` in columns 77–78.
    function record(rec, name, x, y, z, el)
        line = rpad(rec, 6) * "    1 " * rpad(name, 4) * " WAT A   1    " * lpad(x, 8) * lpad(y, 8) *
            lpad(z, 8) * "  1.00  0.00" * " "^10 * lpad(el, 2)
        length(line) == 78 || error("record of $(length(line)) columns")
        return line
    end

    atoms(s; kw...) = read_pdb(IOBuffer(s); source = "t.pdb", kw...)
end

@testitem "pdb: values" setup = [PDBFiles] begin
    using QuantumEngine.Units: ANGSTROM_TO_BOHR
    r = PDBFiles.record
    text = join(
        [
            "HEADER    WATER",
            r("ATOM  ", " O", "0.000", "0.000", "0.117", "O"),
            r("ATOM  ", " H1", "0.757", "0.586", "0.000", "H"),
            r("HETATM", "CL", "-0.757", "0.586", "0.000", "CL"),
            "END",
        ], "\n"
    )
    a = PDBFiles.atoms(text)
    @test [x.symbol for x in a] == ["O", "H", "CL"]
    @test [x.Z for x in a] == [8, 1, 17]
    # Oracle: the Å coordinates of the record times ANGSTROM_TO_BOHR, the one product the reader
    # computes: exact by construction.
    @test a[1].position == [0.0, 0.0, 0.117 * ANGSTROM_TO_BOHR]
    @test a[3].position == [-0.757, 0.586, 0.0] .* ANGSTROM_TO_BOHR
    # CRLF endings read the same atoms.
    b = PDBFiles.atoms(replace(text, "\n" => "\r\n"))
    @test [x.position for x in b] == [x.position for x in a]
    # A left-justified element ("C " in columns 77–78) is read in both modes, with no warning,
    # whether or not the line keeps its trailing blank; the oracle trims the two columns
    # (io/molecule.rs:144-145).
    left = r("ATOM  ", " C1", "0.000", "0.000", "0.000", "C ")
    bad_symbol, bad_Z, bad_warned = ntuple(_ -> Tuple{String, Bool}[], 3)
    for text in (left, left * "\nEND", rstrip(left))
        for lenient in (false, true)
            w = InputWarning[]
            c = only(PDBFiles.atoms(text; lenient, warnings = w))
            c.symbol == "C" || push!(bad_symbol, (text, lenient))
            c.Z == 6 || push!(bad_Z, (text, lenient))
            isempty(w) || push!(bad_warned, (text, lenient))
        end
    end
    @test isempty(bad_symbol)
    @test isempty(bad_Z)
    @test isempty(bad_warned)
end

@testitem "pdb: errors" setup = [PDBFiles] begin
    r = PDBFiles.record
    line = r("ATOM  ", " O", "0.000", "0.000", "0.000", "O")
    @test_throws "input: t.pdb:1: pdb: ATOM record shorter than 54 columns" PDBFiles.atoms(first(line, 40))
    @test_throws "input: t.pdb:1: pdb: no element in columns 77–78" PDBFiles.atoms(first(line, 66))
    @test_throws "input: t.pdb:2: pdb: coordinate \"0.0x0\" is not a number" PDBFiles.atoms(
        "REMARK\n" * r("ATOM  ", " O", "0.0x0", "0.000", "0.000", "O"); lenient = true
    )
    @test_throws "input: t.pdb:1: pdb: unknown element symbol \"Xx\"" PDBFiles.atoms(r("ATOM  ", " X", "0", "0", "0", "Xx"))
    @test_throws "input: t.pdb: pdb: no ATOM or HETATM records" PDBFiles.atoms("HEADER\nEND\n"; lenient = true)
end

@testitem "pdb: lenient" setup = [PDBFiles, Throws] begin
    r = PDBFiles.record
    @testset ":pdb_short_line, a 40-column ATOM record" begin
        # Oracle: io/molecule.rs:101 skips an ATOM record shorter than 54 columns.
        text = first(r("ATOM  ", " O", "0.000", "0.000", "0.000", "O"), 40) * "\n" *
            r("ATOM  ", " H", "0.000", "0.000", "1.000", "H")
        @test_throws "input: t.pdb:1: pdb: ATOM record shorter than 54 columns" PDBFiles.atoms(text)
        w = InputWarning[]
        a = PDBFiles.atoms(text; lenient = true, warnings = w)
        @test [x.symbol for x in a] == ["H"]
        @test length(w) == 1
        @test w[1].case === :pdb_short_line
        @test w[1].line == 1
    end
    @testset ":pdb_element_columns, a 66-column record with atom name CL" begin
        # Oracle: io/molecule.rs:153-156 takes the first letter of the atom name when the line
        # has no columns 77–78.
        text = first(r("ATOM  ", "CL", "0.000", "0.000", "0.000", "CL"), 66)
        @test_throws "input: t.pdb:1: pdb: no element in columns 77–78" PDBFiles.atoms(text)
        w = InputWarning[]
        a = only(PDBFiles.atoms(text; lenient = true, warnings = w))
        @test a.symbol == "C"
        @test a.Z == 6
        @test length(w) == 1
        @test w[1].case === :pdb_element_columns
        @test w[1].line == 1
    end
    @testset ":pdb_element_columns, a 78-column record with blank columns 77–78" begin
        # Oracle: io/molecule.rs:144-149 takes the first letter of the atom name when columns
        # 77–78 of a record of 78 columns or more are blank.
        line = r("ATOM  ", "CL", "0.000", "0.000", "0.000", "  ")
        bad_throw, bad_symbol, bad_Z, bad_count, bad_case, bad_line = ntuple(_ -> String[], 6)
        for text in (line, line * "\nEND", line * "   ")
            Throws.raises("input: t.pdb:1: pdb: no element in columns 77–78", () -> PDBFiles.atoms(text)) || push!(bad_throw, text)
            w = InputWarning[]
            a = only(PDBFiles.atoms(text; lenient = true, warnings = w))
            a.symbol == "C" || push!(bad_symbol, text)
            a.Z == 6 || push!(bad_Z, text)
            length(w) == 1 || push!(bad_count, text)
            w[1].case === :pdb_element_columns || push!(bad_case, text)
            w[1].line == 1 || push!(bad_line, text)
        end
        @test isempty(bad_throw)
        @test isempty(bad_symbol)
        @test isempty(bad_Z)
        @test isempty(bad_count)
        @test isempty(bad_case)
        @test isempty(bad_line)
    end
    @testset ":pdb_element_columns, atom names 1HB and 12" begin
        # Oracle: io/molecule.rs:148,155 skips the digits of the name and takes H when the name
        # has no letter.
        bad_symbol, bad_Z, bad_cases = ntuple(_ -> Tuple{String, String}[], 3)
        for name in ("1HB", "12")
            wide = r("ATOM  ", name, "0.000", "0.000", "0.000", "  ")
            for text in (wide, first(wide, 66))
                w = InputWarning[]
                a = only(PDBFiles.atoms(text; lenient = true, warnings = w))
                a.symbol == "H" || push!(bad_symbol, (name, text))
                a.Z == 1 || push!(bad_Z, (name, text))
                [x.case for x in w] == [:pdb_element_columns] || push!(bad_cases, (name, text))
            end
        end
        @test isempty(bad_symbol)
        @test isempty(bad_Z)
        @test isempty(bad_cases)
    end
    @testset ":pdb_models, two models" begin
        # Oracle: io/molecule.rs:81-97 stops at a MODEL record after an atom record, and at the
        # ENDMDL record of a MODEL after an atom record.
        o = r("ATOM  ", " O", "0.000", "0.000", "0.000", "O")
        h = r("ATOM  ", " H", "0.000", "0.000", "1.000", "H")
        bad_throw, bad_symbols, bad_count, bad_case, bad_line = ntuple(_ -> Int[], 5)
        for (text, line) in (
                (join(["MODEL        1", o, "ENDMDL", "MODEL        2", h, "ENDMDL", "END"], "\n"), 5),
                (join(["MODEL        1", o, "MODEL        2", h], "\n"), 4),
                (join([o, "MODEL        2", h], "\n"), 3),
                (join(["MODEL        1", o, "ENDMDL", h], "\n"), 4),
            )
            Throws.raises("input: t.pdb:$(line): pdb: ATOM record after the first model", () -> PDBFiles.atoms(text)) || push!(bad_throw, line)
            w = InputWarning[]
            a = PDBFiles.atoms(text; lenient = true, warnings = w)
            [x.symbol for x in a] == ["O"] || push!(bad_symbols, line)
            length(w) == 1 || push!(bad_count, line)
            w[1].case === :pdb_models || push!(bad_case, line)
            w[1].line == line || push!(bad_line, line)
        end
        @test isempty(bad_throw)
        @test isempty(bad_symbols)
        @test isempty(bad_count)
        @test isempty(bad_case)
        @test isempty(bad_line)
        # One model, an ENDMDL without MODEL, and a MODEL before any atom record are read whole.
        bad_strict, bad_lenient, bad_warned = ntuple(_ -> String[], 3)
        for text in (
                join(["MODEL        1", o, h, "ENDMDL", "END"], "\n"),
                join([o, "ENDMDL", h], "\n"),
                join(["MODEL        1", "MODEL        2", o, h], "\n"),
            )
            w = InputWarning[]
            [x.symbol for x in PDBFiles.atoms(text)] == ["O", "H"] || push!(bad_strict, text)
            [x.symbol for x in PDBFiles.atoms(text; lenient = true, warnings = w)] == ["O", "H"] || push!(bad_lenient, text)
            isempty(w) || push!(bad_warned, text)
        end
        @test isempty(bad_strict)
        @test isempty(bad_lenient)
        @test isempty(bad_warned)
    end
    @testset ":nonfinite, the coordinate nan" begin
        # Oracle: io/molecule.rs:116-118 parses each coordinate field as an `f64`, which reads
        # `nan`.
        text = r("ATOM  ", " O", "nan", "0.000", "0.000", "O")
        @test_throws "input: t.pdb:1: pdb: expected a finite number, got \"nan\"" PDBFiles.atoms(text)
        w = InputWarning[]
        a = only(PDBFiles.atoms(text; lenient = true, warnings = w))
        @test isnan(a.position[1])
        @test a.Z == 8
        @test length(w) == 1
        @test w[1].case === :nonfinite
        @test w[1].line == 1
    end
end
