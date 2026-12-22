# The parity harness: locates and runs the oracle binary, reads its outputs, and reads the stored
# references (`references.toml`) and tolerances (`tolerances.toml`). `capture.jl` loads this
# module outside the test runner to write the captured files.
@testmodule OracleHarness begin
    using QuantumEngine
    using SHA: sha256
    using TOML

    const ORACLE_DIR = joinpath(pkgdir(QuantumEngine), "test", "oracle")
    const REFERENCES = joinpath(ORACLE_DIR, "references.toml")
    const TOLERANCES = joinpath(ORACLE_DIR, "tolerances.toml")
    const CAPTURED = joinpath(ORACLE_DIR, "captured")

    # The vendored input files whose echoed settings are cross-checked, each with whether it parses
    # only with `lenient = true`.
    const FIXTURE_FILES = [
        "examples/h2.inp" => false,
        "examples/h2o_631g_sp.inp" => false,
        "examples/o2_triplet.inp" => true,
        "examples/h2o_tddft.inp" => false,
        "tests/fixtures/h2o_dimer_bsse.inp" => false,
        "tests/fixtures/o2_hubbard.in" => true,
    ]

    """
        captured(file) -> String

    Path of the captured oracle output `file`, relative to `test/oracle/captured`.
    """
    captured(file::AbstractString) = joinpath(CAPTURED, file)

    """
        fixture_stdout(relpath) -> String

    Path of the captured standard output of the vendored input file `relpath`.
    """
    fixture_stdout(relpath::AbstractString) =
        captured(joinpath("fixtures", splitext(basename(relpath))[1] * ".stdout"))

    """
        file_sha256(path) -> String

    The SHA-256 of the file at `path`, as 64 lowercase hexadecimal digits.
    """
    file_sha256(path::AbstractString) = bytes2hex(open(sha256, path))

    # ---------------------------------------------------------------- locating the oracle

    """
        oracle_binary() -> Union{Nothing,String}

    The oracle binary named by `QUANTUM_ENGINE_ORACLE`, or `nothing` when it is unset or empty.
    """
    function oracle_binary()
        b = get(ENV, "QUANTUM_ENGINE_ORACLE", "")
        return isempty(b) ? nothing : b
    end

    """
        oracle_basis_dir() -> String

    The oracle's `basis_sets` directory, named by `QUANTUM_ENGINE_ORACLE_BASIS`.
    """
    function oracle_basis_dir()
        d = get(ENV, "QUANTUM_ENGINE_ORACLE_BASIS", "")
        if isempty(d)
            oracle_binary() === nothing &&
                error("oracle: QUANTUM_ENGINE_ORACLE_BASIS (the oracle's basis_sets directory) is not set")
            error("oracle: QUANTUM_ENGINE_ORACLE is set but QUANTUM_ENGINE_ORACLE_BASIS (the oracle's basis_sets directory) is not")
        end
        isdir(d) || error("oracle: QUANTUM_ENGINE_ORACLE_BASIS is not a directory")
        return d
    end

    # ---------------------------------------------------------------- the oracle's basis files

    """
        ORACLE_NORMALIZATION

    The oracle's file stem (`reader.rs:54-123`) of each lowercased basis name whose stem in
    QuantumEngine's alias table differs: the names the oracle maps to `6-31g_dp`,
    `6-311plusplusg_dp` and `6-311++g_2d2p`, which QuantumEngine maps to Basis Set Exchange files,
    and `def2-svp-jkfit`, which the oracle's table passes through unchanged and QuantumEngine maps
    to `def2-universal-jkfit`. For every other name the two tables agree.
    """
    const ORACLE_NORMALIZATION = Dict{String, String}(
        "631g**" => "6-31g_dp", "631-g**" => "6-31g_dp", "6-31g**" => "6-31g_dp",
        "6-31g(d,p)" => "6-31g_dp", "631g(d,p)" => "6-31g_dp",
        "6311++g(d,p)" => "6-311plusplusg_dp", "6311++g**" => "6-311plusplusg_dp",
        "6-311++g**" => "6-311plusplusg_dp", "6-311++g(d,p)" => "6-311plusplusg_dp",
        "6311++g2d2p" => "6-311++g_2d2p", "6-311++g(2d,2p)" => "6-311++g_2d2p", "6311++2d2p" => "6-311++g_2d2p",
        "def2-svp-jkfit" => "def2-svp-jkfit",
    )

    """
        oracle_candidate_stems(name) -> Vector{String}

    The file stems the oracle tries for the basis name `name`, in order: its normalized name, then
    the spellings `QuantumEngine.Basis.stem_variants` derives from it (`reader.rs:29-33,
    126-160`), which apply no alias table.
    """
    oracle_candidate_stems(name::AbstractString) = QuantumEngine.Basis.stem_variants(
        get(ORACLE_NORMALIZATION, lowercase(strip(name)), QuantumEngine.Basis.normalize_basis_name(name))
    )

    """
        oracle_search_dirs(rundir, exe) -> Vector{String}

    The directories the oracle searches for each stem, in order, when it runs in `rundir` from the
    executable `exe` (`reader.rs:166-186`): `basis_sets`, `../basis_sets` and `../../basis_sets`
    under `rundir`, then the same three under `dirname(exe)`. The oracle also searches
    `QUANTUM_ENGINE_BASIS_DIR`, which [`run_oracle_file`](@ref) removes from its environment.
    """
    function oracle_search_dirs(rundir::AbstractString, exe::AbstractString)
        dirs = String[]
        for base in (rundir, dirname(exe)), up in ((), ("..",), ("..", ".."))
            push!(dirs, joinpath(base, up..., "basis_sets"))
        end
        return dirs
    end

    # The existing files `<dir>/<stem>.gbs`, stems outer and directories inner.
    function _oracle_files(name::AbstractString, rundir::AbstractString, exe::AbstractString)
        files = String[]
        for stem in oracle_candidate_stems(name), dir in oracle_search_dirs(rundir, exe)
            f = joinpath(dir, stem * ".gbs")
            isfile(f) && push!(files, f)
        end
        return files
    end

    """
        oracle_basis_file(name, rundir, exe) -> String

    The real path of the file the oracle reads for the basis name `name` when it runs in `rundir`
    from the executable `exe`: the first existing `<dir>/<stem>.gbs` over
    [`oracle_candidate_stems`](@ref) and, for each stem, [`oracle_search_dirs`](@ref). Throws when
    there is none, and when that file is not under [`oracle_basis_dir`](@ref).
    """
    function oracle_basis_file(name::AbstractString, rundir::AbstractString, exe::AbstractString)
        files = _oracle_files(name, rundir, exe)
        isempty(files) && error(
            "oracle: no file for basis \"$name\" (stems $(join(oracle_candidate_stems(name), ", ")); searched: $(join(oracle_search_dirs(rundir, exe), ", ")))"
        )
        f = realpath(first(files))
        startswith(f, joinpath(realpath(oracle_basis_dir()), "")) ||
            error("oracle: basis \"$name\" resolves to $f, outside QUANTUM_ENGINE_ORACLE_BASIS")
        return f
    end

    """
        ORACLE_AUX_DEFAULT

    The auxiliary basis the oracle builds when an input asks for RI and names none
    (`scf/scf_cycle.rs:360-361`).
    """
    const ORACLE_AUX_DEFAULT = "def2-SVP-JKFIT"

    """
        input_basis_names(text, case) -> Tuple{String, Union{Nothing,String}}

    The basis name of the input `text` (the input of `case`) and its auxiliary basis name: the
    input's `aux_basis`, or [`ORACLE_AUX_DEFAULT`](@ref) when the input sets `use_ri_j` or
    `use_ri_k` without one, or `nothing` when the oracle builds no auxiliary basis for it. Throws
    when the input sets `admm`: the oracle then reads a third basis, `admm_basis`
    (`scf/scf_cycle.rs:373-374`), which the harness does not resolve.
    """
    function input_basis_names(text::AbstractString, case::AbstractString)
        input = QuantumEngine.Input.parse_inp(text; source = case * ".inp").input
        input.admm && error("oracle: case $case sets admm; the harness does not resolve its basis")
        aux = input.aux_basis
        aux === nothing && (input.use_ri_j || input.use_ri_k) && (aux = ORACLE_AUX_DEFAULT)
        return (input.basis, aux)
    end

    """
        case_basis_names(case) -> Tuple{String, Union{Nothing,String}}

    [`input_basis_names`](@ref) of `case`'s input.
    """
    case_basis_names(case::AbstractString) = input_basis_names(case_input(case), case)

    """
        case_elements(case) -> Vector{String}

    The symbols of the elements whose basis functions the atoms of `case`'s input carry (a ghost
    carries those of the element it stands for), sorted, each once.
    """
    function case_elements(case::AbstractString)
        input = QuantumEngine.Input.parse_inp(case_input(case); source = case * ".inp").input
        return sort!(unique!([element(basis_element(a)).symbol for a in input.atoms]))
    end

    """
        check_basis_elements(file, elements, name)

    Throw unless the basis file `file`, resolved for the basis name `name`, holds every element of
    `elements`. The oracle reads each element from the first file that holds it and otherwise
    goes on to later files and its built-in sets (`reader.rs:37-50, 184-190`), so a file without
    one of the elements is not the only file the run reads.
    """
    function check_basis_elements(file::AbstractString, elements, name::AbstractString)
        data = open(io -> QuantumEngine.Basis.parse_gbs(io; source = file), file)
        for s in elements
            haskey(data, s) || error("oracle: basis \"$name\" resolves to $file, which has no element $s")
        end
        return nothing
    end

    # ---------------------------------------------------------------- running the oracle

    """
        run_oracle_file(filename, text; dir = mktempdir(), command = "run", args = String[])
            -> NamedTuple{(:log, :stdout, :exitcode), Tuple{String,String,Int}}

    Write `text` to `dir/filename`, link `dir/basis_sets` to [`oracle_basis_dir`](@ref) when
    `link_basis` is true, and run `binary <command> <filename> <args>...` with `dir` as the working
    directory: the oracle resolves basis files relative to its working directory and to its
    executable (`reader.rs:166-186`). `QUANTUM_ENGINE_BASIS_DIR`, which the oracle also searches,
    is removed from the run's environment. Returns the log, the captured standard output and the
    exit code. Files the run writes besides these stay in `dir`.

    `command` is one of [`ORACLE_COMMANDS`](@ref):
    - `run` writes its log next to the input (`runners/mod.rs:226-230`: the input path with the
      extension `log`). The post-SCF modules print with `println!`, so their lines appear only in
      the standard output.
    - `aimext` reads the `.inp` file, computes the SCF density when no `<stem>.chk` lies next to it
      (and then saves that checkpoint), and writes the critical-point report `<stem>.ext` into the
      working directory (`main.rs:126-150`, `analysis/aim.rs:722-821`, `analysis/aim.rs:334-336`).
      Its writer has no log file (`main.rs:127`), so everything it prints is in the standard
      output, and `log` is the empty string.
    - `aimint` and `aimqb` read their input as `aimext` does and write the basin report `<stem>.int`, and
      `<stem>.ext`, `<stem>.int`, `<stem>.sum` and `<stem>.sumviz` (`analysis/aim.rs:366-728`).
    """
    function run_oracle_file(
            filename::AbstractString, text::AbstractString;
            dir::AbstractString = mktempdir(), command::AbstractString = "run", args = String[],
            binary::Union{Nothing, AbstractString} = oracle_binary(), link_basis::Bool = true,
        )
        command in ORACLE_COMMANDS || error("oracle: unknown command `$command`; expected one of $(join(ORACLE_COMMANDS, ", "))")
        binary === nothing && error("oracle: QUANTUM_ENGINE_ORACLE (the oracle binary) is not set")
        link_basis && (basis = oracle_basis_dir())
        write(joinpath(dir, filename), text)
        link_basis && symlink(basis, joinpath(dir, "basis_sets"))
        out = IOBuffer()
        env = Dict(k => v for (k, v) in ENV if k != "QUANTUM_ENGINE_BASIS_DIR")
        cmd = setenv(`$binary $command $filename $args`, env; dir = String(dir))
        p = run(pipeline(ignorestatus(cmd); stdin = devnull, stdout = out, stderr = stderr))
        log = ""
        if writes_log(command)
            logfile = joinpath(dir, splitext(filename)[1] * ".log")
            isfile(logfile) || error("oracle: the run of $filename wrote no log (exit code $(p.exitcode))")
            log = read(logfile, String)
        end
        return (log = log, stdout = String(take!(out)), exitcode = Int(p.exitcode))
    end

    """
        ORACLE_COMMANDS

    The oracle subcommands the harness runs: `run`, which carries out the input's calculation, and the
    analyses of the input's SCF density, `aimext` (critical points), `aimint` (basins) and `aimqb` (both).
    """
    const ORACLE_COMMANDS = ("run", "aimext", "aimint", "aimqb")

    """
        writes_log(command) -> Bool

    Whether the oracle subcommand `command` writes a log file: only `run` does.
    """
    writes_log(command::AbstractString) = command == "run"

    """
        case_command(case, refs = references()) -> String

    The oracle subcommand that runs `case`, its `command` in `references.toml`.
    """
    function case_command(case::AbstractString, refs = references())
        t = case_table(case, refs)
        haskey(t, "command") || error("oracle: case $case has no command")
        c = t["command"]
        c in ORACLE_COMMANDS || error("oracle: case $case names the unknown command `$c`")
        return c
    end

    """
        case_args(case, refs = references()) -> Vector{String}

    The arguments after the input file in the command of `case`: its `args` in `references.toml`, or none.
    """
    case_args(case::AbstractString, refs = references()) = Vector{String}(get(case_table(case, refs), "args", String[]))

    """
        thin_cube(text) -> String

    The cube file `text` as the harness stores it: its header (two title lines, the atom count with the origin, three
    axes and the atoms) unchanged, then every 97th value from the first, as printed, one per line.
    """
    function thin_cube(text::AbstractString)
        lines = split(text, '\n')
        length(lines) > 6 || error("oracle cube: no header")
        natoms = parse(Int, first(split(lines[3])))
        counts = [parse(Int, first(split(lines[i]))) for i in 4:6]
        head = 6 + natoms
        values = [v for l in Iterators.drop(lines, head) for v in eachsplit(l)]
        length(values) == prod(counts) || error("oracle cube: $(length(values)) values, the header gives $(prod(counts))")
        return join([lines[1:head]; values[1:97:end]], '\n') * "\n"
    end

    """
        run_oracle(case; fallback = false, dir)
            -> NamedTuple{(:log, :stdout, :exitcode, :basis_file, :aux_basis_file)}

    Run the oracle on the input of `case` in `references.toml`, written as `<case>.inp` into
    `dir`, with the case's [`case_command`](@ref) and [`case_args`](@ref). See [`run_oracle_file`](@ref).

    Before the run, the case's basis and auxiliary basis ([`case_basis_names`](@ref)) are resolved
    as the oracle resolves them. In the normal mode `dir` defaults to `mktempdir()`,
    `dir/basis_sets` links to [`oracle_basis_dir`](@ref), each name must resolve to a file in it
    ([`oracle_basis_file`](@ref)) that holds every element of the case
    ([`check_basis_elements`](@ref)), and `basis_file` and `aux_basis_file` are those files'
    basenames (`aux_basis_file` is `nothing` without an auxiliary basis). With `fallback = true`
    the oracle runs from a copy of its binary at `mktempdir()/x/y/quantum_engine`, in `dir`
    (default `mktempdir()/a/b/run`) with no `basis_sets` link, so that it uses its built-in basis
    sets; the run throws unless no file is reachable for either name, and both basenames are
    `nothing`. The copy is needed because the oracle also searches next to its executable: from
    `target/release/`, `../../basis_sets` is the checkout's own directory.
    """
    function run_oracle(
            case::String; fallback::Bool = false,
            dir::AbstractString = fallback ? _fallback_rundir() : mktempdir(),
        )
        bin = oracle_binary()
        bin === nothing && error("oracle: QUANTUM_ENGINE_ORACLE (the oracle binary) is not set")
        command = case_command(case)
        names = case_basis_names(case)
        if fallback
            exe = joinpath(mktempdir(), "x", "y", "quantum_engine")
            mkpath(dirname(exe))
            cp(bin, exe; follow_symlinks = true)
            for name in names
                name === nothing && continue
                files = _oracle_files(name, dir, exe)
                isempty(files) || error("oracle: the fallback run of $case would read $(first(files))")
            end
            r = run_oracle_file(case * ".inp", case_input(case); dir, command, args = case_args(case), binary = exe, link_basis = false)
            return (; r..., basis_file = nothing, aux_basis_file = nothing)
        end
        symlink(oracle_basis_dir(), joinpath(dir, "basis_sets"))
        exe = something(Sys.which(bin), abspath(bin))
        elements = case_elements(case)
        files = map(names) do name
            name === nothing && return nothing
            f = oracle_basis_file(name, dir, exe)
            check_basis_elements(f, elements, name)
            return basename(f)
        end
        basis_file, aux_basis_file = files
        r = run_oracle_file(case * ".inp", case_input(case); dir, command, args = case_args(case), binary = bin, link_basis = false)
        return (; r..., basis_file, aux_basis_file)
    end

    # A fresh run directory three levels below a new temporary directory.
    function _fallback_rundir()
        d = joinpath(mktempdir(), "a", "b", "run")
        mkpath(d)
        return d
    end

    # The lines that change from run to run: elapsed times (`analysis/qtaim.rs:595`,
    # `analysis/aim.rs:340, 502, 699`, `analysis/iqa.rs:290`, `pw/scf.rs:97, 335`,
    # `dynamics/bomd.rs:301`).
    const TIMING = r"(elapsed:|completed in|\(took|ready in|Total MD Time:)\s*[0-9]+(\.[0-9]+)?\s*(s|ms|µs|ns)\b"

    """
        scrub(text, name, dir) -> String

    `text` with the lines that depend on the machine or the run removed or rewritten: the
    `Reading input:` and `Logging to:` lines (`runners/mod.rs:112, 247`) name `name`'s input and log,
    and the timing lines are dropped. Throws if the result still names `dir`, the home directory
    or the host name.
    """
    function scrub(text::AbstractString, name::AbstractString, dir::AbstractString)
        stem = splitext(name)[1]
        lines = String[]
        for line in eachsplit(text, '\n'; keepempty = true)
            if startswith(line, "Reading input:")
                push!(lines, "Reading input: " * name)
            elseif startswith(line, "Logging to:")
                push!(lines, "Logging to: " * stem * ".log")
            elseif !occursin(TIMING, line)
                push!(lines, String(line))
            end
        end
        out = join(lines, '\n')
        for (what, s) in (("the run directory", dir), ("the run directory", realpath(dir)), ("the home directory", homedir()), ("the host name", gethostname()))
            isempty(s) && continue
            occursin(s, out) && error("oracle: the output of $name names $what")
        end
        return out
    end

    # ---------------------------------------------------------------- extractors

    _float(s::AbstractString) = parse(Float64, s)

    function _last_match(re::Regex, text::AbstractString, what::AbstractString, kind::AbstractString = "log")
        m = nothing
        for line in eachsplit(text, '\n')
            mm = match(re, line)
            mm === nothing || (m = mm)
        end
        m === nothing && error("oracle $kind: no `$what` line")
        return m
    end

    """
        total_energy(log) -> Float64

    The value of the last `  Total Energy:` line (`runners/context.rs:29`,
    `"  Total Energy:  {:20.12} Hartree"`). For MP2 and CCSD runs it is the SCF energy. The
    `SCF converged … E =` line excludes nuclear repulsion and is never used for it.
    """
    total_energy(log::AbstractString) =
        _float(_last_match(r"^  Total Energy:\s+(\S+) Hartree$", log, "Total Energy:")[1])

    """
        converged_energy(log) -> Float64

    The value of the last `SCF converged in {} iterations  E = {:.12}` line of a restricted run
    (`scf/scf_cycle.rs:600-601`), nuclear repulsion included. It is the total energy of a run in the gas phase or
    with the C-PCM; an SMD run adds its surface term to `Total Energy:` only (`scf/scf_cycle.rs:622-627`).
    """
    converged_energy(log::AbstractString) =
        _float(_last_match(r"^SCF converged in \d+ iterations  E = (\S+)$", log, "SCF converged")[1])

    """
        solvation_energy(log) -> Float64

    The solvation energy ½ q·V (Ha) of the last run in `log`: the `  Solv Energy:` line of a C-PCM run
    (`runners/context.rs:49`, `{:20.12}`) or the `Electrostatic Energy (ΔG_ENP):` line of an SMD run (`:37`, `{:14.8}`),
    which leaves the surface term out.
    """
    solvation_energy(log::AbstractString) = _float(
        _last_match(r"^  (?:Solv Energy:|Electrostatic Energy \(ΔG_ENP\):)\s+(\S+) Hartree", log, "Solv Energy:")[1]
    )

    """
        scf_iterations(log) -> Vector{Float64}

    The energies of the SCF iteration lines, for convergence-history checks only. A restricted
    run prints `SCF iter {:3}  E = {:16.12}  ΔE = {:8.3e}` with nuclear repulsion included
    (`scf/scf_cycle.rs:495-498`); an unrestricted run prints `UHF iter {:3}  E = {:18.12}  ΔE =
    {:.3e}` without it (`scf/uhf.rs:252`).
    """
    function scf_iterations(log::AbstractString)
        e = Float64[]
        for line in eachsplit(log, '\n')
            m = match(r"^(SCF|UHF) iter\s+\d+\s+E =\s+(\S+)\s+ΔE =", line)
            m === nothing || push!(e, _float(m[2]))
        end
        isempty(e) && error("oracle log: no `SCF iter` or `UHF iter` line")
        return e
    end

    """
        opt_steps(log) -> Vector{@NamedTuple{step::Int, energy::Float64, gnorm::Float64}}

    The `[OPT] Step` lines (`io/writer.rs:56`, `"[OPT] Step {:3}: E = {:17.10} |grad| = {:.3e}"`).
    """
    function opt_steps(log::AbstractString)
        steps = @NamedTuple{step::Int, energy::Float64, gnorm::Float64}[]
        for line in eachsplit(log, '\n')
            m = match(r"^\[OPT\] Step\s+(\d+): E =\s+(\S+) \|grad\| = (\S+)$", line)
            m === nothing || push!(steps, (step = parse(Int, m[1]), energy = _float(m[2]), gnorm = _float(m[3])))
        end
        isempty(steps) && error("oracle log: no `[OPT] Step` line")
        return steps
    end

    """
        final_geometry(log) -> Vector{Float64}

    The coordinates in Å of the last `Final Coordinates (Bohr/Angstrom)` table
    (`runners/context.rs:65-66`, rows of `io/writer.rs:107`, `"  {:2} {:4}   {:12.8}"` and six
    coordinates: x, y, z in bohr, then in Å), atom by atom as `[x₁, y₁, z₁, x₂, …]`.
    """
    function final_geometry(log::AbstractString)
        lines = split(log, '\n')
        start = findlast(==("Final Coordinates (Bohr/Angstrom)"), lines)
        isnothing(start) && error("oracle log: no `Final Coordinates (Bohr/Angstrom)` line")
        num = raw"\s+(-?[0-9]+\.[0-9]+)"
        row = Regex("^\\s+\\d+ \\S+\\s*" * num^6 * "\$")
        xyz = Float64[]
        for line in lines[(start + 1):end]
            m = match(row, line)
            if isnothing(m)
                isempty(xyz) && continue
                break
            end
            append!(xyz, _float.(m.captures[4:6]))
        end
        isempty(xyz) && error("oracle log: the `Final Coordinates` table has no atom row")
        return xyz
    end

    """
        mp2_correlation(stdout) -> Float64

    The last `Total MP2 Correlation:` line of a restricted run (`correlation/mp2.rs:69`, `"  Total MP2
    Correlation: {:.10} Hartree"`) or `Total U-MP2 Correlation:` line of an unrestricted one
    (`correlation/mp2.rs:94`), printed with `println!`, so only in the standard output.
    """
    mp2_correlation(stdout::AbstractString) =
        _float(_last_match(r"^  Total (?:U-)?MP2 Correlation: (\S+) Hartree$", stdout, "Total MP2 Correlation:", "stdout")[1])

    """
        ccsd_correlation(stdout) -> Float64

    The CCSD correlation energy without the triples correction: the last `FINAL CCSD
    CORRELATION:` line of the restricted CCSD driver (`scf/ccsd.rs:309`, `"  FINAL CCSD
    CORRELATION:  {:18.10} Hartree"`, printed with `println!`, so only in the standard output).
    """
    ccsd_correlation(stdout::AbstractString) =
        _float(_last_match(r"^  FINAL CCSD CORRELATION:\s+(\S+) Hartree$", stdout, "FINAL CCSD CORRELATION:", "stdout")[1])

    """
        ccsd_triples(stdout) -> Float64

    The perturbative triples of the restricted CCSD driver: the last `FINAL (T) CORRECTION:` line
    (`correlation/ccsd.rs:500`, `{:18.10}`), printed with `println!`, so only in the standard output.
    """
    ccsd_triples(stdout::AbstractString) =
        _float(_last_match(r"^  FINAL \(T\) CORRECTION:\s+(\S+) Hartree$", stdout, "FINAL (T) CORRECTION:", "stdout")[1])

    """
        ccsd_iterations(stdout) -> Vector{Float64}

    The correlation energies of the `Iter` lines of the restricted CCSD driver (`correlation/ccsd.rs:138`, `"    Iter {:2}
    | E corr = {:18.10} | dE = {:.2e}"`), in order; the first is the MP2 energy.
    """
    function ccsd_iterations(stdout::AbstractString)
        e = [_float(m[1]) for m in eachmatch(r"^    Iter\s+\d+ \| E corr =\s+(\S+) \| dE ="m, stdout)]
        isempty(e) && error("oracle stdout: no CCSD `Iter` line")
        return e
    end

    """
        rpa_correlation(log) -> Float64

    The last `RPA Correlation:` line of a `method rpa` run (`runners/single_point.rs`, `{:18.10}`).
    """
    rpa_correlation(log::AbstractString) =
        _float(_last_match(r"^  RPA Correlation:\s+(\S+) Hartree$", log, "RPA Correlation:")[1])

    # The rows of the BWs2 report (`runners/single_point.rs`, `{:18.10}`) by quantity.
    const _BWS2_ROWS = Dict(
        "bws2_mp2" => r"^  Standard MP2 Energy:\s+(\S+) Hartree$", "bws2_bw2" => r"^  Standard BW2 Energy:\s+(\S+) Hartree$",
        "bws2_correlation" => r"^  Modified BWs2 Corr:\s+(\S+) Hartree$", "bws2_max_shift" => r"^  Max Pair Regulariz\.:\s+(\S+) Hartree$",
    )

    """
        bws2(log, key) -> Float64

    The quantity `key` (a key of `_BWS2_ROWS`) of the last report of a `method bws2` run: the MP2 and global BW2
    correlation energies, the pair-shifted correlation energy, and the largest pair shift.
    """
    bws2(log::AbstractString, key::AbstractString) = _float(_last_match(_BWS2_ROWS[key], log, "BWs2 $key")[1])

    """
        bsse_energies(log) -> Vector{Float64}

    The energies of the runs of a `run_mode bsse` input in the oracle's order, each from the last `SCF iter` line of
    its cycle: the complex, then every fragment in the basis set of the complex and in its own.
    """
    function bsse_energies(log::AbstractString)
        energies, last_energy = Float64[], NaN
        for line in eachline(IOBuffer(log))
            if startswith(line, "Starting SCF Cycle")
                isnan(last_energy) || push!(energies, last_energy)
                last_energy = NaN
            end
            m = match(r"^SCF iter\s+\d+\s+E =\s*(\S+)", line)
            isnothing(m) || (last_energy = _float(m[1]))
        end
        isnan(last_energy) || push!(energies, last_energy)
        length(energies) >= 5 && isodd(length(energies)) || error("oracle log: $(length(energies)) SCF cycles, a counterpoise run has 2n + 1")
        return energies
    end

    # The rows of a table: from the last line that holds `title` to the first line after it that starts with `╚`,
    # the captures of `row` as numbers.
    function _table(log::AbstractString, title::AbstractString, row::Regex)
        lines = split(log, '\n')
        start = findlast(l -> occursin(title, l), lines)
        isnothing(start) && error("oracle log: no `$title` line")
        rows = Vector{Float64}[]
        for line in lines[(start + 1):end]
            startswith(line, "╚") && return rows
            m = match(row, line)
            isnothing(m) || push!(rows, _float.(String.(m.captures)))
        end
        error("oracle log: the `$title` table has no closing line")
    end

    """
        raman_activities(log) -> Vector{Float64}

    The activities, in Å⁴/amu, of the last `RAMAN SCATTERING ACTIVITIES` table (rows `"║ {:4} │ {:16.4} │
    Vibrational │ {:10.4} ║"`, one per mode at or above 50 cm⁻¹), in table order.
    """
    raman_activities(log::AbstractString) =
        [r[1] for r in _table(log, "RAMAN SCATTERING ACTIVITIES", r"^║\s+\d+ │\s+\S+ │ Vibrational │\s+(\S+) ║$")]

    """
        polarizability(log) -> Vector{Float64}

    The nine elements, in atomic units and row by row, of the last `STATIC POLARIZABILITY TENSOR` table (rows
    `"║ x │ {:9.4} │ {:9.4} │ {:9.4} ║"`).
    """
    function polarizability(log::AbstractString)
        rows = _table(log, "STATIC POLARIZABILITY TENSOR", r"^║ [xyz] │\s+(\S+) │\s+(\S+) │\s+(\S+) ║$")
        length(rows) == 3 || error("oracle log: the polarizability table has $(length(rows)) rows")
        return reduce(vcat, rows)
    end

    # The columns of the excitation table (`spectroscopy/uv.rs:56-79`): state, energy (Ha, eV), wavelength, strengths.
    _excitations(log::AbstractString) =
        _table(log, "ELECTRONIC EXCITATION & CIRCULAR DICHROISM", r"^║\s+\d+ │\s+(\S+) │\s+(\S+) │\s+(\S+) │\s+(\S+) │\s+(\S+) ║$")

    """
        tda_energies(log) -> Vector{Float64}

    The energies, in Ha (`{:16.6}`), of the last excitation table (`spectroscopy/uv.rs:56-79`), in table order.
    """
    tda_energies(log::AbstractString) = [r[1] for r in _excitations(log)]

    """
        oscillator_strengths(log) -> Vector{Float64}

    The oscillator strengths (`{:15.4}`) of the table [`tda_energies`](@ref) reads.
    """
    oscillator_strengths(log::AbstractString) = [r[4] for r in _excitations(log)]

    _spin_flip(log::AbstractString) =
        _table(log, "SPIN-FLIP TD-DFT (SF-TDDFT) STATES", r"^║\s+\d+ ║\s+(\S+) ║\s+(\S+) ║\s+(\S+) ║\s+(\S+) ║ .* ║$")

    """
        spin_flip_energies(log) -> Vector{Float64}

    The excitation energies, in eV (`{:14.4}`), of the last spin-flip table (`spectroscopy/uv.rs:102-143`).
    """
    spin_flip_energies(log::AbstractString) = [r[1] for r in _spin_flip(log)]

    """
        spin_flip_s2(log) -> Vector{Float64}

    The ⟨S²⟩ (`{:12.4}`) of the table [`spin_flip_energies`](@ref) reads.
    """
    spin_flip_s2(log::AbstractString) = [r[3] for r in _spin_flip(log)]

    """
        dh_full_mp2(log) -> Float64

    The last `Full MP2 Correlation:` line of a double-hybrid run (`runners/single_point.rs:248`,
    `"  Full MP2 Correlation:  {:18.10} Hartree"`).
    """
    dh_full_mp2(log::AbstractString) =
        _float(_last_match(r"^  Full MP2 Correlation:\s+(\S+) Hartree$", log, "Full MP2 Correlation:")[1])

    """
        dh_scaled_pt2(log) -> Float64

    The last `Scaled PT2 (c=…):` line of a double-hybrid run (`runners/single_point.rs:249`):
    the full MP2 correlation times the functional's `c_MP2`.
    """
    dh_scaled_pt2(log::AbstractString) =
        _float(_last_match(r"^  Scaled PT2 \(c=\S+\):\s+(\S+) Hartree$", log, "Scaled PT2")[1])

    """
        dh_total_energy(log) -> Float64

    The last `Total Double-Hybrid E:` line of a double-hybrid run (`runners/single_point.rs:250`):
    the SCF energy plus the scaled PT2 term.
    """
    dh_total_energy(log::AbstractString) =
        _float(_last_match(r"^  Total Double-Hybrid E:\s+(\S+) Hartree$", log, "Total Double-Hybrid E:")[1])

    """
        frequencies(log) -> Vector{Float64}

    The vibrational frequencies, in cm⁻¹, of the last `VIBRATIONAL FREQUENCIES` table
    (`vibrations/mod.rs:147-171`; rows `"║ {:4} │ {:16.4} │ {:8} │ {:13.6} ║"`). The rows of type
    `T/R` (|ν| < 50 cm⁻¹, `vibrations/mod.rs:155`) are translations and rotations and are left
    out; the `Vib` and `Im` rows are returned in table order, an imaginary mode as a negative value.
    """
    function frequencies(log::AbstractString)
        lines = split(log, '\n')
        start = findlast(l -> occursin("VIBRATIONAL FREQUENCIES", l), lines)
        start === nothing && error("oracle log: no `VIBRATIONAL FREQUENCIES` line")
        ν = Float64[]
        for line in lines[(start + 1):end]
            startswith(line, "╚") && return ν
            m = match(r"^║\s+\d+ │\s+(\S+) │ (\S+)\s+│\s+\S+ ║$", line)
            m === nothing && continue
            m[2] == "T/R" || push!(ν, _float(m[1]))
        end
        error("oracle log: the `VIBRATIONAL FREQUENCIES` table has no closing line")
    end

    """
        eigenvalues(log) -> Vector{Float64}

    The eigenvalues, in Ha/(bohr² amu), of the rows that [`frequencies`](@ref) returns, from the
    same table (the last column, `{:13.6}`).
    """
    function eigenvalues(log::AbstractString)
        lines = split(log, '\n')
        start = findlast(l -> occursin("VIBRATIONAL FREQUENCIES", l), lines)
        start === nothing && error("oracle log: no `VIBRATIONAL FREQUENCIES` line")
        λ = Float64[]
        for line in lines[(start + 1):end]
            startswith(line, "╚") && return λ
            m = match(r"^║\s+\d+ │\s+\S+ │ (\S+)\s+│\s+(\S+) ║$", line)
            m === nothing && continue
            m[1] == "T/R" || push!(λ, _float(m[2]))
        end
        error("oracle log: the `VIBRATIONAL FREQUENCIES` table has no closing line")
    end

    # The row labels of the thermochemistry report (`vibrations/thermo.rs:128-153`) by quantity.
    const _THERMO_ROWS = Dict(
        "zpe" => "Zero-Point Energy (ZPE)", "internal_energy" => "Internal Energy (U)", "enthalpy" => "Enthalpy (H)",
        "gibbs" => "Gibbs Free Energy (G)", "s_trans" => "Translational", "s_rot" => "Rotational",
        "s_vib" => "Vibrational", "s_elec" => "Electronic", "s_total" => "TOTAL ENTROPY",
    )

    """
        thermo(log, key) -> Float64

    The quantity `key` (a key of `_THERMO_ROWS`) of the last `THERMOCHEMICAL ANALYSIS (RRHO)` report
    (`vibrations/thermo.rs:128-153`): the first number of its row, in Ha for the energies
    (`{:11.6}`) and J/(mol K) for the entropies (`{:11.4}`).
    """
    function thermo(log::AbstractString, key::AbstractString)
        label = get(_THERMO_ROWS, key, nothing)
        label === nothing && error("oracle: no thermochemistry row for $key")
        lines = split(log, '\n')
        start = findlast(l -> occursin("THERMOCHEMICAL ANALYSIS (RRHO)", l), lines)
        start === nothing && error("oracle log: no `THERMOCHEMICAL ANALYSIS (RRHO)` line")
        row = Regex("^║ " * replace(label, "(" => "\\(", ")" => "\\)") * "\\s+(-?[0-9]+\\.[0-9]+)\\s+-?[0-9]+\\.[0-9]+ ║\$")
        for line in lines[(start + 1):end]
            startswith(line, "╚") && break
            m = match(row, line)
            m === nothing || return _float(m[1])
        end
        error("oracle log: the thermochemistry report has no `$label` row")
    end

    """
        ir_intensities(log) -> Vector{Float64}

    The intensities, in km/mol, of the last `INFRARED (IR) INTENSITIES` table
    (`spectroscopy/ir.rs:113-131`; rows `"║ {:4} │ {:16.4} │ Vibrational │ {:10.4} ║"`, one per mode
    at or above 50 cm⁻¹), in table order.
    """
    function ir_intensities(log::AbstractString)
        lines = split(log, '\n')
        start = findlast(l -> occursin("INFRARED (IR) INTENSITIES", l), lines)
        start === nothing && error("oracle log: no `INFRARED (IR) INTENSITIES` line")
        I = Float64[]
        for line in lines[(start + 1):end]
            startswith(line, "╚") && return I
            m = match(r"^║\s+\d+ │\s+\S+ │ Vibrational │\s+(\S+) ║$", line)
            m === nothing || push!(I, _float(m[1]))
        end
        error("oracle log: the `INFRARED (IR) INTENSITIES` table has no closing line")
    end

    const _EXT_COUNT = r"^ Number of .* \[(NACP|BCP|RCP|CCP)\]:\s+(\d+)$"
    const _NUM = raw"(-?[0-9]+\.[0-9]+)"
    const _EXT_BCP = Regex("^ (\\d+)\\s+\\S+ - \\S+\\s+" * join(fill(_NUM, 6), "\\s+") * "\$")
    const _EXT_BCP_KEYS = ("r_e", "r_b", "delta_r", "rho", "laplacian", "ellipticity")

    """
        irc_profile(path) -> Vector{Float64}

    The energies (Ha) of the IRC profile the oracle's `run irc` writes as `<base>_irc_profile.csv`
    (`optimization/irc.rs:360-368`: the header `step,s_amu_half_bohr,energy_hartree,delta_energy_kcal_mol,grad_norm_mw`,
    then one row `"{},{:.6},{:.12},{:.6},{:.8e}"` per point, backward end first), in row order.
    """
    function irc_profile(path::AbstractString)
        lines = filter!(!isempty, readlines(path))
        isempty(lines) && error("oracle irc: $path is empty")
        first(lines) == "step,s_amu_half_bohr,energy_hartree,delta_energy_kcal_mol,grad_norm_mw" ||
            error("oracle irc: $path does not start with the oracle's header")
        return [_float(split(l, ',')[3]) for l in lines[2:end]]
    end

    """
        ext_report(path) -> Dict{String,Float64}

    The critical-point report the oracle's `aimext` command writes (`analysis/aim.rs:198-336`):
    the counts of section 2 (`aim.rs:229-232`) as `n_nacp`, `n_bcp`, `n_rcp` and `n_ccp`, and for
    each row `k` of the bond-critical-point table of section 3 (`aim.rs:256-259`, `" {:<4}  {:<14}
    {:10.5}   {:10.5}   {:10.5}   {:11.6}  {:11.6}  {:10.5}"`) the keys `bcp<k>.r_e`,
    `bcp<k>.r_b`, `bcp<k>.delta_r` (bohr), `bcp<k>.rho`, `bcp<k>.laplacian` (a.u.) and
    `bcp<k>.ellipticity`.
    """
    function ext_report(path::AbstractString)
        d = Dict{String, Float64}()
        for line in eachline(path)
            m = match(_EXT_COUNT, line)
            if m !== nothing
                d["n_" * lowercase(m[1])] = parse(Int, m[2])
                continue
            end
            m = match(_EXT_BCP, line)
            m === nothing && continue
            for (i, k) in enumerate(_EXT_BCP_KEYS)
                d["bcp" * m[1] * "." * k] = _float(m[i + 1])
            end
        end
        all(haskey(d, k) for k in ("n_nacp", "n_bcp", "n_rcp", "n_ccp")) ||
            error("oracle ext: no critical-point counts in $(basename(path))")
        return d
    end

    """
        echoed_settings(stdout) -> Dict{String,Any}

    The settings the oracle echoes in its `Calculation Summary` (`runners/mod.rs:352-362`): `title`,
    `method` (the oracle's own method name, `runners/mod.rs:284-317`), `basis`, `multiplicity`,
    `charge` and `convergence` (Rust's `{:.1e}`, kept as text), and `atoms`, the first `  Atoms:`
    line (`runners/single_point.rs:25`, `runners/spectroscopy.rs:28`), when the run mode prints one.
    """
    function echoed_settings(stdout::AbstractString)
        lines = split(stdout, '\n')
        start = findfirst(==("║  CALCULATION SUMMARY  ║"), lines)
        start === nothing && error("oracle stdout: no `Calculation Summary` heading")
        fields = (
            "Title" => "title", "Method" => "method", "Basis Set" => "basis", "Multiplicity" => "multiplicity",
            "Charge" => "charge", "Convergence" => "convergence",
        )
        d = Dict{String, Any}()
        for line in lines[(start + 1):end], (label, key) in fields
            haskey(d, key) && continue
            m = match(Regex("^" * label * ":\\s+(.*)\$"), line)
            m === nothing && continue
            d[key] = key in ("multiplicity", "charge") ? parse(Int, m[1]) : String(m[1])
        end
        for (_, key) in fields
            haskey(d, key) || error("oracle stdout: no `$key` line in the Calculation Summary")
        end
        for line in lines[(start + 1):end]
            m = match(r"^  Atoms:\s+(\d+)$", line)
            m === nothing && continue
            d["atoms"] = parse(Int, m[1])
            break
        end
        return d
    end

    # ---------------------------------------------------------------- stored data

    references() = TOML.parsefile(REFERENCES)

    function case_table(case::AbstractString, refs = references())
        cases = get(refs, "case", Dict{String, Any}())
        haskey(cases, case) || error("oracle: no case $case in references.toml")
        return cases[case]
    end

    """
        case_names() -> Vector{String}

    The names of the `[case]` tables in `references.toml`, sorted.
    """
    case_names() = sort!(collect(keys(get(references(), "case", Dict{String, Any}()))))

    """
        case_input(case) -> String

    The input text of `case`.
    """
    case_input(case::AbstractString) = case_table(case)["input"]::String

    """
        reference(case, key) -> Float64

    The stored value `key` of `case` in `references.toml`.
    """
    function reference(case::AbstractString, key::AbstractString)
        t = case_table(case)
        v = get(t, key, nothing)
        v isa Float64 || error("oracle: no reference value $key for $case in references.toml")
        return v
    end

    """
        reference_vector(case, key) -> Vector{Float64}

    The stored list of values `key` of `case` in `references.toml`.
    """
    function reference_vector(case::AbstractString, key::AbstractString)
        v = get(case_table(case), key, nothing)
        v isa Vector && all(x -> x isa Float64, v) ||
            error("oracle: no reference list $key for $case in references.toml")
        return Vector{Float64}(v)
    end

    """
        tolerance(case, key, refs = references(), tolerances = TOML.parsefile(TOLERANCES)) -> Float64

    The parity tolerance of the quantity `key` of `case`: the row its `tolerance` map names, read
    from `tolerances.toml`. A quantity with no entry in the map, or an entry naming a row that does
    not exist, throws: no row, no comparison. A quantity listed in the case's `defects` throws as
    well. A defect's stored value is compared only where the defect is reproduced or re-captured,
    such as the live re-capture check (equality).
    """
    function tolerance(
            case::AbstractString, key::AbstractString, refs = references(), tolerances = TOML.parsefile(TOLERANCES)
        )
        t = case_table(case, refs)
        defect = get(get(t, "defects", Dict{String, Any}()), key, nothing)
        defect === nothing || error("oracle: $case.$key is a known oracle defect, not a parity reference: $defect")
        row = get(get(t, "tolerance", Dict{String, Any}()), key, nothing)
        row === nothing && error("oracle: no tolerance row (no map entry) for $case.$key")
        row isa AbstractString || error("oracle: no tolerance row $row for $case.$key")
        t = tolerances
        for part in split(row, '.')
            t isa Dict && haskey(t, part) || error("oracle: no tolerance row $row for $case.$key")
            t = t[part]
        end
        t isa Dict && get(t, "value", nothing) isa Float64 || error("oracle: no tolerance row $row for $case.$key")
        return t["value"]::Float64
    end

    """
        captured_quantities(case, refs = references()) -> Vector{String}

    The quantities `capture.jl` stores for `case`, sorted: the keys of its `tolerance` map, the
    compared quantities, and of its `defects` table, the quantities in which the oracle's output is
    known to be wrong. A defect's stored value is the oracle's, and [`tolerance`](@ref) throws for
    it. It is compared only where the defect is reproduced or re-captured, such as the live
    re-capture check (equality).
    A case with `fallback = true` also stores `fallback_total_energy`, the total energy of its run
    with `run_oracle(case; fallback = true)`. Throws if a key is in both.
    """
    function captured_quantities(case::AbstractString, refs = references())
        t = case_table(case, refs)
        compared = collect(keys(get(t, "tolerance", Dict{String, Any}())))
        defects = collect(keys(get(t, "defects", Dict{String, Any}())))
        both = intersect(compared, defects)
        isempty(both) || error("oracle: case $case both compares and lists as a defect $(join(both, ", "))")
        extra = get(t, "fallback", false) === true ? ["fallback_total_energy"] : String[]
        return sort!(vcat(compared, defects, extra))
    end

    """
        quantity_extractor(key) -> String

    The name of the extractor that gives the quantity `key`.
    """
    function quantity_extractor(key::AbstractString)
        key in ("total_energy", "converged_energy", "solvation_energy", "mp2_correlation", "ccsd_correlation", "frequencies", "dh_full_mp2", "dh_scaled_pt2", "dh_total_energy") &&
            return String(key)
        key in ("ccsd_triples", "ccsd_iterations", "rpa_correlation", "raman_activities", "polarizability", "tda_energies", "oscillator_strengths", "spin_flip_energies", "spin_flip_s2") &&
            return String(key)
        haskey(_BWS2_ROWS, key) && return "bws2"
        key == "bsse_energies" && return "bsse_energies"
        key == "fallback_total_energy" && return "total_energy"
        key in ("opt_energy", "opt_gnorm", "opt_first_gnorm") && return "opt_steps"
        key == "opt_geometry" && return "final_geometry"
        key == "eigenvalues" && return "frequencies"
        key in ("zpe", "internal_energy", "enthalpy", "gibbs", "s_trans", "s_rot", "s_vib", "s_elec", "s_total") && return "thermo"
        key == "irc_energies" && return "irc_profile"
        key == "ir_intensities" && return "ir_intensities"
        startswith(key, "ext_report.") && return "ext_report"
        error("oracle: no extractor for the quantity $key")
    end

    """
        quantity(case, key, log, stdout, dir) -> Union{Float64,Vector{Float64}}

    The quantity `key` of `case`, read from the run's `log` and `stdout`, and from the files it
    exported, named `<case>.<extension>` in `dir`. `opt_energy` and `opt_gnorm` are the last
    `[OPT] Step` line's; `irc_energies` are the energies of `<case>.irc_profile.csv`; `ext_report.<k>` is the key
    `k` of `<case>.ext`.
    """
    function quantity(case::AbstractString, key::AbstractString, log::AbstractString, stdout::AbstractString, dir::AbstractString)
        key == "total_energy" && return total_energy(log)
        key == "converged_energy" && return converged_energy(log)
        key == "solvation_energy" && return solvation_energy(log)
        key == "mp2_correlation" && return mp2_correlation(stdout)
        key == "ccsd_correlation" && return ccsd_correlation(stdout)
        key == "ccsd_triples" && return ccsd_triples(stdout)
        key == "ccsd_iterations" && return ccsd_iterations(stdout)
        key == "rpa_correlation" && return rpa_correlation(log)
        haskey(_BWS2_ROWS, key) && return bws2(log, key)
        key == "bsse_energies" && return bsse_energies(log)
        key == "raman_activities" && return raman_activities(log)
        key == "polarizability" && return polarizability(log)
        key == "tda_energies" && return tda_energies(log)
        key == "oscillator_strengths" && return oscillator_strengths(log)
        key == "spin_flip_energies" && return spin_flip_energies(log)
        key == "spin_flip_s2" && return spin_flip_s2(log)
        key == "dh_full_mp2" && return dh_full_mp2(log)
        key == "dh_scaled_pt2" && return dh_scaled_pt2(log)
        key == "dh_total_energy" && return dh_total_energy(log)
        key == "opt_energy" && return last(opt_steps(log)).energy
        key == "opt_gnorm" && return last(opt_steps(log)).gnorm
        key == "opt_first_gnorm" && return first(opt_steps(log)).gnorm
        key == "opt_geometry" && return final_geometry(log)
        key == "frequencies" && return frequencies(log)
        key == "eigenvalues" && return eigenvalues(log)
        key == "ir_intensities" && return ir_intensities(log)
        haskey(_THERMO_ROWS, key) && return thermo(log, key)
        key == "irc_energies" && return irc_profile(joinpath(dir, case * ".irc_profile.csv"))
        if startswith(key, "ext_report.")
            d = ext_report(joinpath(dir, case * ".ext"))
            k = chopprefix(key, "ext_report.")
            haskey(d, k) || error("oracle ext: no key $k in $case.ext")
            return d[k]
        end
        error("oracle: no extractor for the quantity $key")
    end

    # ---------------------------------------------------------------- writing references.toml

    const HEADER = """
    # Oracle reference values. Each [case] table holds an input, its source, the oracle command
    # that runs it (`run`, `aimext`, `aimint` or `aimqb`, with `args` after the input file), the extractors and exports, and the map from each compared
    # quantity to its row in tolerances.toml, and optionally a `defects` table of the quantities
    # whose captured value is a known oracle defect; capture.jl writes the extracted values and the
    # SHA-256 of each captured file. Each [gradient] table holds the settings of one run of the
    # timing harness's `g_total` kernel (geometry in Å) and, written by capture_gradients.jl, the
    # gradient and its components (Ha/bohr, atom by atom as [x₁, y₁, z₁, x₂, …]) and the SCF energy.
    # Each [md] table holds the settings of one `md_total` cell of the speed gate (geometry: `bench/oracle_cases/<xyz>.xyz`)
    # and, written by capture_gradients.jl from the oracle cache, its frames: energies (Ha), temperatures (K), positions
    # (bohr) and velocities (bohr per atomic time unit), frame by frame and atom by atom, and the masses (amu).
    # Each [oniom] table holds the settings of one `oniom_total` cell of the speed gate (geometry: `bench/oracle_cases/<xyz>.xyz`)
    # and, written by capture_gradients.jl from the oracle cache, its energy (Ha) and gradient (Ha/bohr, atom by atom).
    # Each [fixture] table holds the settings the oracle echoes for a vendored input file. Rewritten
    # by capture.jl and capture_gradients.jl.
    """

    """
        DEFECTS_COMMENT

    The comment `write_references` puts above each `[case.<name>.defects]` table.
    """
    const DEFECTS_COMMENT = """
    # Known oracle defects: each key is a quantity whose captured value is wrong, with what is wrong.
    # The value stays as captured and tolerance() throws for it. It is compared only where the defect
    # is reproduced or re-captured, such as the live re-capture check (equality).
    """

    const _CASE_HEAD = ("input", "source", "command", "extract", "exports", "tolerance")

    _key(k::AbstractString) = occursin(r"^[A-Za-z0-9_-]+$", k) ? String(k) : _value(k)

    function _value(v)
        v isa Float64 && !isfinite(v) && error("oracle: references.toml cannot hold the value $v")
        v isa Vector{Any} && isempty(v) && return "[]"
        s = sprint(TOML.print, Dict("v" => v))
        return chopsuffix(chopprefix(s, "v = "), "\n")
    end

    _inline(d::AbstractDict) = "{" * join([_key(k) * " = " * _value(d[k]) for k in sort!(collect(keys(d)))], ", ") * "}"

    function _multiline_literal(s::AbstractString)
        occursin("'''", s) && error("oracle: an input holds ''' and cannot be a TOML multiline literal")
        any(c -> iscntrl(c) && c != '\n' && c != '\t', s) &&
            error("oracle: an input holds a control character and cannot be a TOML multiline literal")
        return "'''\n" * s * "'''"
    end

    """
        write_references(io, refs)

    Write the references `refs` (the parsed `references.toml`) in the file's fixed form: the
    header, `[meta]`, each `[case]` table with its input as a multiline literal, then its other
    keys and its subtables (`defects`, with [`DEFECTS_COMMENT`](@ref) above it, and `sha256`), then
    each `[gradient]`, `[md]`, `[oniom]` and `[fixture]` table.
    """
    function write_references(io::Base.IO, refs::AbstractDict)
        print(io, HEADER)
        println(io)
        println(io, "[meta]")
        for (k, v) in sort!(collect(get(refs, "meta", Dict{String, Any}())); by = first)
            println(io, _key(k), " = ", _value(v))
        end
        cases = get(refs, "case", Dict{String, Any}())
        for name in sort!(collect(keys(cases)))
            t = cases[name]
            println(io)
            println(io, "[case.", _key(name), "]")
            for k in _CASE_HEAD
                haskey(t, k) || error("oracle: case $name has no `$k`")
                v = t[k]
                s = k == "input" ? _multiline_literal(v) : k == "tolerance" ? _inline(v) : _value(v)
                println(io, k, " = ", s)
            end
            subtables = String[]
            for k in sort!(collect(keys(t)))
                k in _CASE_HEAD && continue
                t[k] isa AbstractDict ? push!(subtables, k) : println(io, _key(k), " = ", _value(t[k]))
            end
            for k in subtables
                println(io)
                k == "defects" && print(io, DEFECTS_COMMENT)
                println(io, "[case.", _key(name), ".", _key(k), "]")
                for (kk, vv) in sort!(collect(t[k]); by = first)
                    println(io, _key(kk), " = ", _value(vv))
                end
            end
        end
        gradients = get(refs, "gradient", Dict{String, Any}())
        for name in sort!(collect(keys(gradients)))
            t = gradients[name]
            println(io)
            println(io, "[gradient.", _key(name), "]")
            haskey(t, "geometry") || error("oracle: gradient case $name has no `geometry`")
            println(io, "geometry = ", _multiline_literal(t["geometry"]))
            for (k, v) in sort!(collect(t); by = first)
                k == "geometry" || println(io, _key(k), " = ", _value(v))
            end
        end
        mds = get(refs, "md", Dict{String, Any}())
        for name in sort!(collect(keys(mds)))
            println(io)
            println(io, "[md.", _key(name), "]")
            for (k, v) in sort!(collect(mds[name]); by = first)
                println(io, _key(k), " = ", _value(v))
            end
        end
        onioms = get(refs, "oniom", Dict{String, Any}())
        for name in sort!(collect(keys(onioms)))
            println(io)
            println(io, "[oniom.", _key(name), "]")
            for (k, v) in sort!(collect(onioms[name]); by = first)
                println(io, _key(k), " = ", _value(v))
            end
        end
        fixtures = get(refs, "fixture", Dict{String, Any}())
        for name in sort!(collect(keys(fixtures)))
            println(io)
            println(io, "[fixture.", _value(name), "]")
            for (k, v) in sort!(collect(fixtures[name]); by = first)
                println(io, _key(k), " = ", _value(v))
            end
        end
        return nothing
    end
end
