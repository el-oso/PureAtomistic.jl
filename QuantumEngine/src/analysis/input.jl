# The library path of the analysis of an input file.

"""
    analysis_from_input(path; output = nothing, resolution = 0.15, margin = 4.5, what = (:qtaim,), partition = nothing,
                        echo = false, append = false, lenient = false, nworkers = 1, memory_limit_bytes = 512_000_000,
                        backend = nothing) -> (; summary, analysis, files)

Run the self-consistent field calculation of the input file `path` ([`scf_from_input`](@ref QuantumEngine.SCF.scf_from_input)) and
analyze its density ([`analyze_density`](@ref) with `resolution` and `margin` in bohr), whatever the run mode of the input.

`what` names the reports to write: `:ext`, `:int`, `:sum` and `:sumviz`, as in [`write_reports`](@ref), or `:qtaim` for all four. So
`(:ext,)` is the oracle's program `aimext`, `(:int,)` is `aimint`, and `(:qtaim,)` is `aimqb`. With `what = ()` the density is not analyzed.

An input with `export_cube true` also gets the total density on 40³ points at a margin of 5 bohr as a Gaussian cube file, one with `export_molden true` its
orbitals as a Molden file ([`molden_data`](@ref)), and one that names a `checkpoint` the converged result in that file
([`write_checkpoint`](@ref QuantumEngine.SCF.write_checkpoint)). With `load_checkpoint` the calculation starts from that file; `lenient` lets one that does not
fit fall back to the input's guess, with a warning. For a method with a correlation energy the density, the orbitals and the tables of the final results are
those of its reference, without the correlation, and the log says so.

`partition` is `:near_grid` or `:grid_bader` ([`basins`](@ref)); by default it is that of the input's keyword `bader_method`, `near_grid`
or `grid`, which is `near_grid` when the input does not give it.

The log goes to the file named by the input's `output` setting or `output` (`<input>.log` by default): the summary of the input, the lines of the calculation, warnings, the
tables of the final results ([`write_results`](@ref QuantumEngine.SCF.write_results)) with the charges that the input's `population` names, and the names of the files written. The reports, the cube file
and the Molden file have the name of the log with the extensions `.ext`, `.int`, `.sum`, `.sumviz`, `.cube` and `.molden`, and the reports the title `<name of the log>` without its extension.

The result has the `summary` of the calculation (an [`SCFSummary`](@ref QuantumEngine.SCF.SCFSummary)), `analysis`, a vector of the one
[`DensityAnalysis`](@ref) or of none, and the names of the `files` without the log.

Before the calculation it throws an `ArgumentError` for a wrong `what` or `partition`, for a file that would overwrite the input and for `export_molden` in a basis set with a shell above g, and a `NotImplemented`
for a calculation that is not built (as `scf_from_input`). When `what` is not empty, it also refuses before the calculation: a wrong `resolution` or
`margin`; a grid whose density, or basins whose overlaps ([`delocalization_indices`](@ref)), need more than `memory_limit_bytes`;
with `:near_grid` the errors of the corrected populations of [`basin_properties`](@ref) (a nucleus too close to the edge of the grid, an element beyond Kr, a basis
too small for the free atom) and a `smearing`, since the localization index needs orbitals that are empty or full; and, with a `NotImplemented`, a method with a
correlation energy, whose density is not that of its orbitals.

An input that is parsed already is given before its path, `analysis_from_input(inp::InputFile, path; ...)`: `path` then only names the outputs.
With `echo` the log also goes to standard output, and with `append` it continues the log file, for a single point after another run; after an optimization or a
transition-state search, by the run mode of the input, it leaves out the tables, which that log holds.

With a KernelAbstractions `backend` a device evaluates the density of the reports and of the cube file ([`evaluate_density`](@ref)). It also takes the parts of the
calculation that the `compute_mode` of the input names, as in `scf_from_input`; `gpu` and `hybrid` without a `backend` are an `ArgumentError`. The rest runs on the CPU.
"""
analysis_from_input(path::AbstractString; kw...) = analysis_from_input(Input.parse_input(path).input, path; kw...)
function analysis_from_input(
        inp::Input.InputFile, path::AbstractString; output::Union{Nothing, AbstractString} = nothing, resolution::Real = 0.15, margin::Real = 4.5,
        what::Tuple{Vararg{Symbol}} = (:qtaim,), partition::Union{Nothing, Symbol} = nothing, echo::Bool = false, append::Bool = false, lenient::Bool = false,
        nworkers::Integer = 1, memory_limit_bytes::Integer = 512_000_000, backend = nothing,
    )
    nw, mem = Int(nworkers), Int(memory_limit_bytes)
    # A vector, so that the type of the callback below, which every stage of the calculation is compiled for, does not depend on `what`.
    reports = Symbol[w for w in what]
    (; mol, bs, method, logfile, base) = _checked_input(inp, path, output, resolution, margin, reports, partition, nw, mem, !isnothing(backend))
    # The file name of `base`, read by bytes: `basename` boxes in the error of its bounds check.
    name = String(SubString(base, something(findlast(is_path_separator, codeunits(base)), 0) + 1))
    analysis, files = DensityAnalysis{Float64, Float64, typeof(mol)}[], String[]
    tables = IOBuffer()
    summary = with_run_log(logfile; echo, append) do log
        logger = Logger(devnull, log; verbosity = verbosity_from_input(inp.verbosity))
        # The log of an optimization and of a transition-state search holds the tables of its final geometry already.
        printed = append && inp.run_mode in (Input.Optimization, Input.TransitionState)
        append ? log_heading(logger, "Single Point at the Final Geometry") : Input.log_summary(logger, inp, mol, Input.SinglePoint)
        function report(scf)
            if !isempty(reports)
                dispersion_energy = _dispersion_energy(_input_dispersion(inp, Float64), mol)
                a = analyze_density(scf, bs, mol; name, resolution, margin, partition = method, dispersion_energy, nworkers = nw, memory_limit_bytes = mem, logger, backend)
                push!(analysis, a)
                append!(files, write_reports(base, a; what = :qtaim in reports ? collect(REPORT_FILES) : reports))
            end
            if inp.export_cube
                grid = cube_grid(mol, (40, 40, 40))
                write_cube(base * ".cube", mol, grid, reduce(+, evaluate_density(scf, bs, grid; nworkers = nw, memory_limit_bytes = mem, backend).rho))
                push!(files, base * ".cube")
            end
            if inp.export_molden
                data = molden_data(scf, bs, mol)
                open(io -> write_molden(io, data), base * ".molden", "w")
                push!(files, base * ".molden")
            end
            checkpoint = inp.checkpoint
            if !isnothing(checkpoint)
                write_checkpoint(checkpoint, scf, mol, bs)
                push!(files, checkpoint)
            end
            logger.verbosity >= Normal && !printed && write_results(tables, scf, bs, mol; inp.population)
            return nothing
        end
        # A backend without a compute mode serves the density alone.
        s = if inp.compute_mode === Input.CPU
            scf_from_input(report, inp, mol, bs, logger; nworkers = nw, memory_limit_bytes = mem, lenient)
        else
            scf_from_input(report, inp, mol, bs, logger; nworkers = nw, memory_limit_bytes = mem, lenient, backend)
        end
        log_heading(logger, "Final Results")
        print_total_energy(logger, s.energy)
        SCF._is_correlated(inp) &&
            log_print(logger, Normal, (printed ? "  The Molden file" : "  The tables below, the Molden file") * " and the checkpoint hold the orbitals of the reference, without the correlation.")
        log_print(logger, Normal, "")
        write(log, take!(tables))
        log_run_end(logger, files, nw)
        return s
    end
    return (; summary, analysis, files)
end

# The molecule and basis, the partition method, the log file and that name without its extension, after every check
# that `analysis_from_input` makes before the calculation.
function _checked_input(
        inp::Input.InputFile, path::AbstractString, output, resolution::Real, margin::Real, what::Vector{Symbol}, partition, nworkers::Int, memory_limit_bytes::Int, has_backend::Bool = false,
    )
    _check_what(what, (:qtaim, REPORT_FILES...))
    method = something(partition, inp.bader_method)
    _check_method(method)
    logfile = log_path(path, isnothing(output) ? inp.output : String(output))
    base = output_base(logfile)
    check_outputs(path, (logfile, base * ".ext", base * ".int", base * ".sum", base * ".sumviz", base * ".cube", base * ".molden", something(inp.checkpoint, "")))
    mol = Input.molecule(inp)
    SCF._check_input_built(inp, true, has_backend)
    if !isempty(what)
        SCF._is_correlated(inp) &&
            throw(NotImplemented("13-analysis", "the density of a method with a correlation energy is requested; only that of its orbitals is built"))
        method === :near_grid && !iszero(inp.smearing) &&
            throw(ArgumentError("analysis: the localization index of the near-grid partition needs orbitals that are empty or full, but the input has a smearing; use bader_method grid"))
    end
    bs = build_basis(mol, inp.basis)
    inp.export_molden && _check_molden(bs)
    if !isempty(what)
        # The errors of the grid, of the memory and of the corrected populations do not depend on the calculation.
        box = cube_grid(mol; resolution, margin)
        r = inp.method.reference
        closed = r === Input.Restricted || (r === Input.AutoReference && mol.multiplicity == 1)
        # The density and the kinetic-energy density of each spin, or of both together for a closed shell.
        _check_memory(box, closed ? 2 : 4, sizeof(Float64), memory_limit_bytes)
        _check_overlap_memory(bs, length(mol.atoms), memory_limit_bytes)
        method === :near_grid && _integration_errors(mol, bs, box, nworkers)
    end
    return (; mol, bs, method, logfile, base)
end
