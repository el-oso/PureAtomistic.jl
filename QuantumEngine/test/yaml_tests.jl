# YAML input read by the caller: YAML.jl loads the text into a dictionary, which `parse_dict` reads.
# The oracle (`quantum_engine` at 4a78a1d) reads `.yaml`, `.yml` and `.json` files with yaml-rust2
# 0.9.0 in `parse_yaml_string` (`src/input/parser.rs:677-1076`); the values below are the ones it
# reads, from that source, with the lines cited. A dictionary cannot carry a repeated key, a merge
# key, invalid YAML text or a document that is not a mapping, so no item here pins them.

@testmodule YAMLText begin
    using QuantumEngine, YAML

    # A mapping that iterates in the order its keys were stored, as YAML.jl builds it when it is the
    # `dicttype` of a load; a `Dict` iterates in hash order, which would decide which of several
    # unknown keys a strict read reports first.
    struct OrderedMap <: AbstractDict{Any, Any}
        keys::Vector{Any}
        values::Vector{Any}
    end
    OrderedMap() = OrderedMap(Any[], Any[])
    Base.length(m::OrderedMap) = length(m.keys)
    Base.iterate(m::OrderedMap, j::Int = 1) = j > length(m.keys) ? nothing : (m.keys[j] => m.values[j], j + 1)
    Base.haskey(m::OrderedMap, k) = any(isequal(k), m.keys)
    function Base.setindex!(m::OrderedMap, v, k)
        push!(m.keys, k)
        push!(m.values, v)
        return m
    end

    # The first document of the YAML text, with mappings that keep the order of the file.
    load(text) = YAML.load(text; dicttype = OrderedMap)
    read_dict(text; kwargs...) = parse_dict(load(text); kwargs...)

    # H2 in bohr, with `extra` lines appended to the top-level mapping.
    h2(extra = "") = """
        unit: bohr
        geometry:
          - symbol: H
            position: [0.0, 0.0, -0.7]
          - symbol: H
            position: [0.0, 0.0, 0.7]
        """ * extra
    strict(text) = read_dict(text; source = "t.yaml")
    lenient(text) = read_dict(text; source = "t.yaml", lenient = true)
    cases(p) = [w.case for w in p.warnings]
end

@testitem "yaml: tests/si.yaml" setup = [Fixtures, YAMLText] begin
    using QuantumEngine, YAML
    using QuantumEngine.Input: Bands
    using QuantumEngine.Units: ANGSTROM_TO_BOHR
    using StaticArrays: SMatrix
    text = Fixtures.oracle_input("tests/si.yaml")
    for lenient in (false, true)
        p = YAMLText.read_dict(text; source = "si.yaml", lenient)
        i = p.input
        @test isempty(p.warnings)
        @test i.title == "Silicon Crystal Band Structure"                         # parser.rs:713
        @test i.run_mode == Bands                                                # parser.rs:683-707
        @test i.max_iterations == 50                                             # parser.rs:741
        @test i.scf_convergence == 1.0e-6                                        # parser.rs:742
        @test i.pw_cutoff == 6.0                                                 # parser.rs:782
        # parser.rs:787-799, rows in Å whatever the geometry unit.
        @test i.lattice == SMatrix{3, 3}(0.0, 5.13, 5.13, 5.13, 0.0, 5.13, 5.13, 5.13, 0.0)
        @test i.kpoints == (1, 1, 1)                                             # parser.rs:820-835
        @test i.kpath == ["G", "X", "W", "L", "G"]                               # parser.rs:838-846
        # parser.rs:1006-1028: `atoms` when `geometry` is absent; no `unit`, so Å.
        @test [a.symbol for a in i.atoms] == ["Si", "Si"]
        @test i.atoms[1].position == [0.0, 0.0, 0.0]
        @test i.atoms[2].position == fill(2.565 * ANGSTROM_TO_BOHR, 3)
    end
end

# Neither file has a geometry, so the oracle reads no atoms (parser.rs:1006-1029); every key it does
# not know it ignores. Strict mode stops at the first unknown key, `dft`; lenient mode reads what the
# oracle reads and ends in the error of an input without atoms.
@testitem "yaml: input_hf.yaml and input.yaml" setup = [Fixtures, YAMLText] begin
    using QuantumEngine, YAML
    for f in ("examples/legacy_inputs/input_hf.yaml", "src/input/input.yaml")
        text = Fixtures.oracle_input(f)
        @test_throws "input: $f: dft: unknown key; accepted keys: title, charge" YAMLText.read_dict(text; source = f)
        @test_throws "input: $f: no atoms: the input has no geometry block" YAMLText.read_dict(text; source = f, lenient = true)
    end
end

@testitem "yaml: the CASSCF string of parser.rs:1257" setup = [YAMLText] begin
    using QuantumEngine, YAML
    using QuantumEngine.Input: MethodSpec, CASSCF, AutoReference, OptFreq
    using QuantumEngine.Units: ANGSTROM_TO_BOHR
    text = """
    title: CASSCF & ZORA YAML Test
    charge: 0
    multiplicity: 1
    basis: def2-svp
    method: casscf(4,4)
    zora: true
    dispersion: true
    task:
      mode: optfreq
    f12:
      gamma: 1.4
      model: F12b
    geometry:
      - symbol: H
        position: [0.0, 0.0, 0.0]
      - symbol: H
        position: [0.0, 0.0, 0.74]
    """
    for lenient in (false, true)
        p = YAMLText.read_dict(text; source = "t.yaml", lenient)
        i = p.input
        @test isempty(p.warnings)
        # The assertions of parser.rs:1276-1284.
        @test i.title == "CASSCF & ZORA YAML Test"
        @test i.method == MethodSpec(CASSCF, AutoReference, (4, 4), 0.0)
        @test i.run_mode == OptFreq
        @test i.zora && i.dispersion
        @test i.use_f12 && i.f12_gamma == 1.4
        @test length(i.atoms) == 2
        # parser.rs:714-716, 995 and 1018-1026.
        @test (i.charge, i.multiplicity, i.basis, i.f12_model) == (0, 1, "def2-svp", "F12b")
        @test i.atoms[2].position == [0.0, 0.0, 0.74 * ANGSTROM_TO_BOHR]
    end
end

# `calculation` is no key of the oracle's reader, so it ignores the method and basis under it.
@testitem "yaml: the SMD string of tests/test_smd_solvation.rs:239" setup = [YAMLText] begin
    using QuantumEngine, YAML
    using QuantumEngine.Input: SMD, HF, AutoReference, Solvent
    text = """
    calculation:
      method: hf
      basis: sto-3g
    solvation:
      model: smd
      solvent: chloroform
    geometry:
      - symbol: O
        x: 0.0
        y: 0.0
        z: 0.0
    """
    @test_throws "input: t.yaml: calculation: unknown key; accepted keys: title" YAMLText.read_dict(text; source = "t.yaml")
    p = YAMLText.read_dict(text; source = "t.yaml", lenient = true)
    @test [w.case for w in p.warnings] == [:yaml_unknown_key]
    i = p.input
    # The assertion of tests/test_smd_solvation.rs:255-260; parser.rs:902-915.
    @test i.solvation.model == SMD && i.solvation.solvent == Solvent("chloroform")
    @test [a.symbol for a in i.atoms] == ["O"] && i.atoms[1].position == [0.0, 0.0, 0.0]
    @test (i.method.kind, i.method.reference, i.basis) == (HF, AutoReference, "sto-3g")
end

# Where YAML.jl types a scalar differently from the oracle's yaml-rust2 0.9.0 (`Yaml::from_str` and
# `parse_f64`, yaml.rs:66-73 and 656-685: an integer by Rust's `i64` parser after a `0x`, `0o` or `+`
# prefix, else a float by Rust's `f64` parser, else a string; only `true`, `false`, `~`, `null` and
# the empty value are keywords). JSON.jl rejects each of these forms as invalid JSON, so the
# difference is YAML's alone. One test per difference states what QuantumEngine reads; the oracle's
# value is in the comment.
@testitem "yaml: typing differences from the oracle's reader" setup = [YAMLText] begin
    using QuantumEngine, YAML
    using .YAMLText: h2, strict, lenient, cases
    # `017`: YAML.jl reads an octal 15; yaml-rust2 a decimal 17. (`-017` and `+017` are -17 and 17 in both.)
    @test strict(h2("max_iterations: 017\n")).input.max_iterations == 15
    @test strict(h2("charge: -017\nmultiplicity: 2\n")).input.charge == -17
    # `08`: YAML.jl reads a string; yaml-rust2 the integer 8.
    @test_throws "input: t.yaml: max_iterations: expected an integer, got a string" strict(h2("max_iterations: 08\n"))
    p = lenient(h2("max_iterations: 08\n"))
    @test p.input.max_iterations == 50 && cases(p) == [:yaml_wrong_type]
    # `True`, `TRUE`, `False`: YAML.jl reads Booleans; yaml-rust2 strings, which `as_bool` ignores (zora stays false).
    @test strict(h2("zora: True\n")).input.zora
    @test strict(h2("zora: TRUE\n")).input.zora
    @test !strict(h2("zora: False\ndispersion: TRUE\n")).input.zora
    # `nan`, `NaN`, `inf`, `infinity`: YAML.jl reads strings; yaml-rust2 floats by Rust's parser (NaN, Inf).
    for word in ("nan", "NaN", "inf", "infinity")
        @test_throws "input: t.yaml: scf_convergence: expected a number, got a string" strict(h2("scf_convergence: $word\n"))
        q = lenient(h2("scf_convergence: $word\n"))
        @test q.input.scf_convergence == 1.0e-6 && cases(q) == [:yaml_wrong_type]
    end
    # `.NaN`: YAML.jl reads NaN; yaml-rust2 a string (its list holds `.nan`, `NaN` and `.NAN` only).
    @test_throws "input: t.yaml: scf_convergence: expected a finite number, got NaN" strict(h2("scf_convergence: .NaN\n"))
    p = lenient(h2("scf_convergence: .NaN\n"))
    @test isnan(p.input.scf_convergence) && cases(p) == [:nonfinite]
    # `0b101`: YAML.jl reads the integer 5; yaml-rust2 a string, so the oracle keeps 50 iterations.
    @test strict(h2("max_iterations: 0b101\n")).input.max_iterations == 5
    # `1_000` and `1_000.5`: YAML.jl reads 1000 and 1000.5; yaml-rust2 strings.
    @test strict(h2("max_iterations: 1_000\n")).input.max_iterations == 1000
    @test strict(h2("scf:\n  damping: 1_000.5\n")).input.damping == 1000.5
    # `Null`, `NULL`: YAML.jl reads null; yaml-rust2 strings (the oracle's title would be "Null").
    @test_throws "input: t.yaml: title: expected a string, got null" strict(h2("title: Null\n"))
    p = lenient(h2("title: NULL\n"))
    @test p.input.title == "" && cases(p) == [:yaml_wrong_type]
    # `2001-12-14`: YAML.jl reads a `Date`, which no node holds, in both modes; yaml-rust2 a string.
    @test_throws "input: t.yaml: title: unsupported value of type Dates.Date" strict(h2("title: 2001-12-14\n"))
    @test_throws "input: t.yaml: title: unsupported value of type Dates.Date" lenient(h2("title: 2001-12-14\n"))
    # An integer beyond Int64: YAML.jl reads an Int128, an error in both modes; yaml-rust2 a float,
    # which `as_i64` ignores (the oracle's charge stays 0).
    @test_throws "input: t.yaml: charge: the integer 9223372036854775808 is outside the Int64 range" strict(
        h2("charge: 9223372036854775808\n"),
    )
    @test_throws "input: t.yaml: charge: the integer 9223372036854775808 is outside the Int64 range" lenient(
        h2("charge: 9223372036854775808\n"),
    )
    # A key that is not a string: YAML.jl reads the integer key 1, an error in both modes; the
    # oracle looks keys up by string and ignores it.
    @test_throws "input: t.yaml: the key 1 of type Int64 is not a string" strict(h2("1: x\n"))
    @test_throws "input: t.yaml: the key 1 of type Int64 is not a string" lenient(h2("1: x\n"))
    # A quoted `"<<"` is an ordinary key, unknown here.
    @test_throws "input: t.yaml: <<: unknown key" strict(h2("\"<<\": 1\n"))
end
