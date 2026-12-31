# The three plots of docs/src/speed.md, written as standalone SVG files into docs/src/assets from the
# stored records of bench/results. Nothing is timed here.
#
#   julia --project=PureXC/bench QuantumEngine/bench/figures/speed_plot.jl
#
# It needs JSON alone, which the bench environment of PureXC holds; it loads no package of this repository.
#
# speed_whole.svg    whole calculations at 4 threads, speed-up over the reference program
# speed_parts.svg    the parts of a calculation (kernels) at 1 and 4 threads, the same
# speed_gpu.svg      a graphics card against the processor of its host
#
# Each file carries its own styles: light colors by default, the dark steps under
# prefers-color-scheme: dark. Shape and color both name the machine.

using JSON, Printf

const RESULTS = joinpath(@__DIR__, "..", "results")
const ASSETS = joinpath(@__DIR__, "..", "..", "docs", "src", "assets")
readjson(name) = JSON.parsefile(joinpath(RESULTS, name))

# ---- which record holds each cell --------------------------------------------------------------
#
# Several records hold the same kernel. docs/src/reference-notes.md names the record whose cells
# stand for each kernel; the lists below follow it. An entry is (record, kernels) or
# (record, kernels, cases): the timed rows of those kernels (and cases) are read from that record.
# A cache entry of the reference program's times identifies its case, basis sets, method and thread count; a row
# whose kernel, variant and cache entry an earlier entry already supplied is skipped.

const SCF_STEPS = ["orthogonalizer", "eigen", "roothaan_x", "roothaan", "density", "diis", "level_shift", "gwh"]
const INTEGRALS = [
    "overlap", "kinetic", "nuclear_sweep", "core_hamiltonian", "h_overlap", "h_kinetic", "h_nuclear", "eri_sweep", "j", "jk", "k",
    "ri_j_direct", "ri_k_direct", "ri_2c", "ri_3c_sweep", "ri_mo",
]
const DERIVATIVES = ["g_one", "g_pulay", "g_eri", "g_eri_uhf", "g_ri_j", "g_ri_k"]
const DFT_PARTS = ["vxc_rks", "vxc_uks", "mp2"]

const SOURCES = [
    # Linux, AMD Ryzen AI 7 350, clock held at 2 GHz
    ("oracle_gate_scf_measure_2026-12-18.json", SCF_STEPS),
    ("oracle_gate_scf_measure_2026-12-22_populations.json", ["populations"]),
    ("oracle_gate_open_shell_2026-12-19.json", ["scf_rhf", "scf_uhf"]),  # both machines
    ("oracle_gate_scf_measure_2026-12-19_scf_ri.json", ["scf_rij", "scf_rijk"]),
    ("oracle_gate_scf_measure_2026-12-19_step03_kernels.json", INTEGRALS),
    ("oracle_gate_scf_measure_2026-12-19_scf_dft_pbe.json", ["scf_dft"]),
    ("oracle_gate_scf_measure_2026-12-19_scf_dft_pbe0.json", ["scf_dft"]),
    ("oracle_gate_scf_measure_2026-12-19_scf_dft_b3lyp.json", ["scf_dft"]),
    ("oracle_gate_scf_measure_2026-12-19_scf_dft_b2plyp.json", ["scf_dft"]),
    ("oracle_gate_dft_2026-12-20_scf_dft_benzene.json", ["scf_dft"]),
    ("oracle_gate_dft_2026-12-20_scf_dft_o2.json", ["scf_dft"]),
    ("oracle_gate_dft_2026-12-21_grid_water.json", ["grid"]),
    ("oracle_gate_dft_2026-12-21_grid_benzene.json", ["grid"]),
    ("oracle_gate_dft_2026-12-20_xc_mp2.json", DFT_PARTS),
    ("oracle_gate_gradients_2026-12-21.json", ["g_xc_rks", "g_xc_uks", "g_nuc"]),
    ("oracle_gate_g_total_threaded_2026-12-22.json", ["g_total"]),
    ("oracle_gate_scf_measure_2026-12-19_ri_gradients.json", DERIVATIVES),
    # The reference program takes 37 s to 11 min per call on these benzene cells; this record alone holds them.
    ("oracle_probe_2026-12-04.json", ["g_eri", "g_eri_uhf", "g_ri_j", "g_ri_k"], ["benzene"]),
    ("oracle_gate_geometry_final_2026-12-21.json", ["lindh", "ric_build", "ric_backtransform"]),
    ("oracle_gate_constraint_step_2026-12-21.json", ["constraint_step"]),
    ("oracle_gate_opt_total_h2_small_work_2026-12-22.json", ["opt_total"]),
    ("oracle_gate_opt_total_water_threaded_2026-12-22.json", ["opt_total"]),
    ("oracle_gate_ts_small_work_2026-12-22.json", ["ts_total", "neb_total"]),
    ("oracle_gate_hessian_2026-12-22.json", ["hessian_total", "freq_ir_total"]),
    ("oracle_gate_scf_measure_2026-12-23_solvated_hessian.json", ["hessian_total"]),
    ("oracle_gate_vibrations_2026-12-22.json", ["frequencies", "thermo"]),
    ("oracle_gate_dynamics_2026-12-22.json", ["vacf", "vdos"]),
    ("oracle_gate_md_total_h2_small_work_2026-12-22.json", ["md_total"]),
    ("oracle_gate_md_total_water_threaded_2026-12-22.json", ["md_total"]),
    ("oracle_gate_scf_measure_2026-12-22_solvation.json", ["scf_pcm", "pcm_setup", "pcm_first", "pcm_iter", "g_pcm"]),
    ("oracle_gate_scf_measure_2026-12-23_smd_areas.json", ["sasa"]),
    ("oracle_gate_scf_measure_2026-12-22_d3.json", ["d3_energy", "d3_gradient"]),
    ("oracle_gate_scf_measure_2026-12-22_embedding.json", ["scf_field", "scf_charges", "scf_hubbard", "bsse_total", "oniom_total"]),
    ("oracle_gate_scf_measure_2026-12-22_analysis.json", ["cube_total", "density_grid", "homa"]),
    ("oracle_gate_qtaim_elf_nci_2026-12-22.json", ["qtaim_total", "elf_total", "nci_total"]),
    ("oracle_gate_dual_aimqb_2026-12-22.json", ["dual_total", "aimqb_total"]),
    ("oracle_gate_igmh_2026-12-23.json", ["igmh_total"]),
    (
        "correlation_gate_2026-12-22.json",
        ["bws2", "bws2_pair", "ccsd_t_total", "ccsd_triples", "drpa", "ri_mo3"],
    ),
    ("correlation_gate_2026-12-22_opt_mp2.json", ["opt_mp2"]),
    ("correlation_gate_2026-12-22_double_hybrid.json", ["opt_dh"]),
    ("response_gate_2026-12-22_o2.json", ["tddft", "tddft_dense"]),
    ("response_gate_2026-12-23_benzene.json", ["tddft", "tddft_dense"]),
    ("response_gate_2026-12-23_water.json", ["tddft", "tddft_dense", "polarizability"]),
    ("response_gate_2026-12-22_raman_hf.json", ["raman"]),
    ("response_gate_2026-12-23_raman_pbe.json", ["raman"]),
    # Apple M6
    ("oracle_gate_mac_2026-12-04.json", vcat(INTEGRALS, DERIVATIVES)),
    ("oracle_gate_scf_mac_2026-12-18.json", vcat(SCF_STEPS, ["populations", "scf_rij", "scf_rijk"])),
    ("oracle_gate_dft_mac_2026-12-20_scf_dft_benzene.json", ["scf_dft"]),
    ("oracle_gate_dft_mac_2026-12-20_scf_dft_o2.json", ["scf_dft"]),
    ("oracle_gate_dft_mac_2026-12-31_grid_water.json", ["grid"]),
    ("oracle_gate_dft_mac_2026-12-31_grid_benzene.json", ["grid"]),
    ("oracle_gate_dft_mac_2026-12-20_xc_mp2.json", DFT_PARTS),
]

# Left out of both plots, because the two programs do not do the same work there:
# `scf_rik` (RI-K on exact J) is timed against the reference program's exact `scf_rhf`, which has no such run;
# the correlated gradients `g_mp2`, `g_mp2_all` and `mp2_density_all` of the reference program use other integrals
# and a wrong density, and its double-hybrid gradient `g_dh` has no functional and no grid;
# its `cds_gradient` differentiates other areas;
# `ri_j` and `ri_k` leave out the three-center integrals, which the reference program computes in each call: the
# rows `ri_j_direct` and `ri_k_direct` compute them in both programs;
# its reaction path `irc_total` stops before the end that QuantumEngine reaches;
# the variants of `opt_total`, `ts_total` and `neb_total` that the gate reports without a verdict
# (`gated` not true) take other steps than the reference program.

# ---- the rows of the two plots against the reference program ---------------------------------------

# (heading, [(kernel, label)]) of speed_whole.svg.
const WHOLE = [
    (
        "Energy", [
            ("scf_rhf", "Hartree–Fock, closed shell"), ("scf_uhf", "Hartree–Fock, open shell"), ("scf_rij", "Hartree–Fock, fitted J"),
            ("scf_rijk", "Hartree–Fock, fitted J and K"), ("scf_dft", "Kohn–Sham"), ("scf_pcm", "SCF in a solvent (C-PCM)"),
            ("scf_charges", "SCF with point charges"), ("scf_field", "SCF in an electric field"), ("scf_hubbard", "SCF with Hubbard U"),
            ("ccsd_t_total", "CCSD(T), after the SCF"),
        ],
    ),
    (
        "Gradient and geometry", [
            ("g_total", "Nuclear gradient"), ("opt_total", "Geometry optimization"), ("opt_mp2", "Optimization with MP2"),
            ("opt_dh", "Optimization with B2PLYP"), ("ts_total", "Transition-state search"), ("neb_total", "Nudged elastic band"),
        ],
    ),
    (
        "Vibrations, response, dynamics", [
            ("hessian_total", "Hessian"), ("freq_ir_total", "Frequencies and IR intensities"), ("polarizability", "Polarizability"),
            ("raman", "Raman activities"), ("md_total", "Molecular dynamics"),
        ],
    ),
    ("Embedding", [("bsse_total", "Counterpoise correction"), ("oniom_total", "ONIOM")]),
    (
        "Analysis of the density", [
            ("qtaim_total", "QTAIM"), ("aimqb_total", "QTAIM with report files"), ("elf_total", "ELF"), ("nci_total", "NCI"),
            ("igmh_total", "IGMH"), ("dual_total", "Dual descriptor"), ("cube_total", "Cube file of the density"),
        ],
    ),
]

# (heading, kernels) of speed_parts.svg; a row carries the kernel's name in the tables.
const PARTS = [
    ("SCF steps", vcat(SCF_STEPS, ["populations"])),
    (
        "Integrals", [
            "overlap", "kinetic", "nuclear_sweep", "core_hamiltonian", "eri_sweep", "j", "k", "jk", "ri_2c", "ri_3c_sweep", "ri_j_direct",
            "ri_k_direct", "ri_mo",
        ],
    ),
    ("Derivative integrals", vcat(["h_overlap", "h_kinetic", "h_nuclear", "g_nuc"], DERIVATIVES)),
    ("Density functional theory", ["grid", "vxc_rks", "vxc_uks", "g_xc_rks", "g_xc_uks"]),
    ("Correlation and excited states", ["mp2", "ri_mo3", "drpa", "bws2", "bws2_pair", "ccsd_triples", "tddft", "tddft_dense"]),
    ("Geometry, vibrations, dynamics", ["lindh", "ric_build", "ric_backtransform", "constraint_step", "frequencies", "thermo", "vacf", "vdos"]),
    ("Solvation, dispersion, analysis", ["pcm_setup", "pcm_first", "pcm_iter", "g_pcm", "sasa", "d3_energy", "d3_gradient", "density_grid", "homa"]),
]

struct Cell
    machine::Int      # 1 Linux, 2 Apple M6
    kernel::String
    case::String
    threads::Int
    speedup::Float64
end

# Every timed row below `x`, with the processor name of the run that holds it.
function timed_rows!(out, x, cpu)
    if x isa AbstractDict
        cpu = get(x, "cpu", cpu)
        if haskey(x, "kernel") && haskey(x, "t_qe_ns")
            push!(out, (x, cpu))
        else
            foreach(v -> timed_rows!(out, v, cpu), values(x))
        end
    elseif x isa AbstractVector
        foreach(v -> timed_rows!(out, v, cpu), x)
    end
    return out
end

function selected_cells()
    cells = Cell[]
    seen = Set{String}()
    for source in SOURCES
        name, kernels = source[1], source[2]
        found = 0
        for (r, cpu) in timed_rows!(Any[], readjson(name), nothing)
            r["kernel"] in kernels || continue
            case = something(get(r, "case", nothing), get(r, "row", nothing))
            length(source) == 2 || case in source[3] || continue
            t_ref = get(r, "t_oracle_ns", nothing)
            isnothing(t_ref) && continue              # a row that the reference program cannot run
            get(r, "gated", true) === false && continue
            cache = get(r, "oracle_cache", nothing)
            if !isnothing(cache)
                key = string(cache, ' ', r["kernel"], ' ', get(r, "qe_variant", ""))
                key in seen && continue
                push!(seen, key)
            end
            speedup = t_ref / r["t_qe_ns"]
            isapprox(speedup, r["speedup"]; rtol = 1.0e-9) || error("$name: $(r["kernel"]) $case: stored speed-up $(r["speedup"]) is not t_oracle / t_qe = $speedup")
            cpu isa AbstractString || error("$name names no processor")
            push!(cells, Cell(occursin("Apple", cpu) ? 2 : 1, r["kernel"], case, r["threads"], speedup))
            found += 1
        end
        found > 0 || error("$name holds no cell of $(join(kernels, ", "))")
    end
    return cells
end

# ---- SVG -------------------------------------------------------------------------------------------

const W = 700
const STYLE = """
<style>
svg{--surface:#fcfcfb;--ink:#0b0b0b;--ink2:#52514e;--grid:#e1e0d9;--m1:#2a78d6;--m2:#eb6834;--m3:#00b894}
@media (prefers-color-scheme: dark){svg{--surface:#1a1a19;--ink:#f0efec;--ink2:#c3c2b7;--grid:#2c2c2a;--m1:#3987e5;--m2:#d95926;--m3:#00a888}}
text{font:12px system-ui,sans-serif;fill:var(--ink2)}
.t{font-size:14px;font-weight:600;fill:var(--ink)}
.h{font-weight:600;fill:var(--ink)}
.k{font:11.5px ui-monospace,monospace}
.bg{fill:var(--surface)}
.slow{fill:var(--ink);opacity:.06}
.g{stroke:var(--grid);stroke-width:1}
.one{stroke:var(--ink2);stroke-width:1.5;stroke-dasharray:5 4}
.ring{fill:none;stroke:var(--ink);stroke-width:1.5}
.m1{fill:var(--m1);stroke:var(--surface);stroke-width:1.5}
.m2{fill:var(--m2);stroke:var(--surface);stroke-width:1.5}
.m3{fill:var(--m3);stroke:var(--surface);stroke-width:1.5}
.o1{fill:var(--surface);stroke:var(--m1);stroke-width:1.8}
.o2{fill:var(--surface);stroke:var(--m2);stroke-width:1.8}
</style>"""

esc(s) = replace(s, "&" => "&amp;", "<" => "&lt;", ">" => "&gt;")
num(v) = @sprintf("%.1f", v)
fmt(v) = v < 9.95 ? @sprintf("%.2f", v) : v < 99.5 ? @sprintf("%.1f", v) : @sprintf("%.0f", v)
tick(v) = v >= 1 ? string(round(Int, v)) : rstrip(@sprintf("%.2f", v), '0')

# A marker of machine `m` (1 circle, 2 diamond, 3 square) at (x, y); `open` draws its outline alone.
function marker(io, m, x, y, tip; open = false)
    cls = (open ? "o" : "m") * string(m)
    title = "<title>$(esc(tip))</title>"
    # The stroke of an outline adds to its size and the surface-colored stroke of a filled marker takes from it.
    r = open ? 3.3 : 4.2
    d = open ? 4.4 : 5.4
    if m == 1
        println(io, """<circle class="$cls" cx="$(num(x))" cy="$(num(y))" r="$r">$title</circle>""")
    elseif m == 2
        println(io, """<path class="$cls" d="M$(num(x)) $(num(y - d))L$(num(x + d)) $(num(y))L$(num(x)) $(num(y + d))L$(num(x - d)) $(num(y))Z">$title</path>""")
    else
        println(io, """<rect class="$cls" x="$(num(x - 3.9))" y="$(num(y - 3.9))" width="7.8" height="7.8">$title</rect>""")
    end
    return
end

# The frame of a plot with a logarithmic x axis from `lo` to `hi`: surface, title, the shaded range
# below 1, grid lines with their labels above and below the rows, and the dashed line at 1.
# Returns the function that maps a value to its x coordinate.
function frame(io, title, label, H, left, right, top, bottom, lo, hi, ticks)
    xof(v) = left + (W - left - right) * (log10(v) - log10(lo)) / (log10(hi) - log10(lo))
    println(io, """<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 $W $H" role="img" aria-label="$(esc(label))">$STYLE""")
    println(io, """<rect class="bg" width="$W" height="$H"/>""")
    println(io, """<text class="t" x="12" y="22">$(esc(title))</text>""")
    println(io, """<rect class="slow" x="$left" y="$top" width="$(num(xof(1) - left))" height="$(H - top - bottom)"/>""")
    for v in ticks
        x = num(xof(v))
        println(io, """<line class="$(v == 1 ? "one" : "g")" x1="$x" x2="$x" y1="$top" y2="$(H - bottom)"/>""")
        for y in (top - 7, H - bottom + 16)
            println(io, """<text x="$x" y="$y" text-anchor="middle">$(tick(v))×</text>""")
        end
    end
    println(io, """<text x="$(num(xof(1) - 6))" y="$(top + 14)" text-anchor="end">slower</text>""")
    println(io, """<text x="$(num(xof(1) + 6))" y="$(top + 14)">faster</text>""")
    return xof
end

rowline(io, y, left, right) = println(io, """<line class="g" x1="$left" x2="$(W - right)" y1="$y" y2="$y"/>""")

# The legend of the two machines of the plots against the reference program, at height y.
function machine_legend(io, y)
    marker(io, 1, 18, y - 4, "Linux")
    println(io, """<text x="28" y="$y">Linux, AMD Ryzen AI 7 350 held at 2 GHz</text>""")
    marker(io, 2, 300, y - 4, "Apple M6")
    println(io, """<text x="311" y="$y">Apple M6</text>""")
    return
end

function whole_svg(cells)
    left, right, top, bottom, rowh, headh = 212, 84, 96, 30, 20, 26
    nrows = sum(length(rows) for (_, rows) in WHOLE)
    H = top + 8 + nrows * rowh + length(WHOLE) * headh + bottom
    io = IOBuffer()
    xof = frame(
        io, "Whole calculations: speed-up over the reference program, 4 threads",
        "Speed-up of QuantumEngine over the reference program for whole calculations at 4 threads, on Linux and on an Apple M6",
        H, left, right, top, bottom, 0.5, 2000.0, (1, 10, 100, 1000),
    )
    machine_legend(io, 46)
    println(io, """<text x="12" y="66">One marker for each molecule and method. Right: the lowest and the highest speed-up of the row.</text>""")
    y = top + 8
    drawn = 0
    for (heading, rows) in WHOLE
        println(io, """<text class="h" x="12" y="$(y + 17)">$(esc(heading))</text>""")
        y += headh
        for (kernel, label) in rows
            cs = [c for c in cells if c.kernel == kernel && c.threads == 4]
            isempty(cs) && error("no 4-thread cell of $kernel")
            mid = y + rowh ÷ 2
            rowline(io, mid, left, right)
            println(io, """<text x="$(left - 8)" y="$(mid + 4)" text-anchor="end">$(esc(label))</text>""")
            for c in sort(cs; by = c -> c.machine)
                marker(io, c.machine, xof(c.speedup), mid + (c.machine == 1 ? -3 : 3), "$(c.machine == 1 ? "Linux" : "Apple M6"): $kernel, $(c.case): $(fmt(c.speedup))×")
            end
            lo, hi = extrema(c.speedup for c in cs)
            range = fmt(lo) == fmt(hi) ? fmt(lo) : "$(fmt(lo))–$(fmt(hi))"
            println(io, """<text x="$(W - right + 8)" y="$(mid + 4)">$(range)×</text>""")
            drawn += length(cs)
            y += rowh
        end
    end
    println(io, "</svg>")
    return String(take!(io)), drawn
end

function parts_svg(cells)
    left, right, top, bottom, rowh, headh = 150, 28, 96, 30, 17, 26
    nrows = sum(length(kernels) for (_, kernels) in PARTS)
    H = top + 8 + nrows * rowh + length(PARTS) * headh + bottom
    io = IOBuffer()
    xof = frame(
        io, "Parts of a calculation: speed-up over the reference program",
        "Speed-up of QuantumEngine over the reference program for the kernels of a calculation at 1 and 4 threads, on Linux and on an Apple M6",
        H, left, right, top, bottom, 0.5, 1.0e3, (1, 10, 100, 1000),
    )
    machine_legend(io, 46)
    marker(io, 1, 410, 42, "4 threads")
    marker(io, 2, 423, 42, "4 threads")
    println(io, """<text x="434" y="46">4 threads</text>""")
    marker(io, 1, 516, 42, "1 thread"; open = true)
    marker(io, 2, 529, 42, "1 thread"; open = true)
    println(io, """<text x="540" y="46">1 thread</text>""")
    println(io, """<text x="12" y="66">One marker for each molecule, basis set or functional of a kernel.</text>""")
    if any(c -> c.speedup < 1 && any(((_, ks),) -> c.kernel in ks, PARTS), cells)
        println(io, """<circle class="ring" cx="18" cy="82" r="8"/><text x="32" y="86">below 1, with its value</text>""")
    end
    y = top + 8
    drawn = below = 0
    for (heading, kernels) in PARTS
        println(io, """<text class="h" x="12" y="$(y + 17)">$(esc(heading))</text>""")
        y += headh
        for kernel in kernels
            cs = [c for c in cells if c.kernel == kernel]
            isempty(cs) && error("no cell of $kernel")
            mid = y + rowh ÷ 2
            rowline(io, mid, left, right)
            println(io, """<text class="k" x="$(left - 8)" y="$(mid + 4)" text-anchor="end">$(esc(kernel))</text>""")
            # The 1-thread outlines first, so that the 4-thread markers lie on top.
            for c in sort(cs; by = c -> (c.threads != 1, c.machine))
                cy = mid + (c.machine == 1 ? -3 : 3)
                marker(io, c.machine, xof(c.speedup), cy, "$(c.machine == 1 ? "Linux" : "Apple M6"): $kernel, $(c.case), $(c.threads) thread$(c.threads == 1 ? "" : "s"): $(fmt(c.speedup))×"; open = c.threads == 1)
                c.speedup < 1 && println(io, """<circle class="ring" cx="$(num(xof(c.speedup)))" cy="$(num(cy))" r="8"/>""")
            end
            slow = sort([c.speedup for c in cs if c.speedup < 1])
            if !isempty(slow)
                text = length(slow) == 1 ? fmt(slow[1]) : "$(fmt(slow[1]))–$(fmt(slow[end]))"
                println(io, """<text class="h" x="$(num(xof(slow[1]) - 12))" y="$(mid + 4)" text-anchor="end">$text</text>""")
            end
            drawn += length(cs)
            below += length(slow)
            y += rowh
        end
    end
    println(io, "</svg>")
    return String(take!(io)), drawn, below
end

# ---- the graphics cards ----------------------------------------------------------------------------

# (heading, [(label, cell)]) of speed_gpu.svg; `cell` is the start of the record's cell name.
const GPU_ROWS = [
    ("Whole Kohn–Sham run, PBE", [("benzene, exact J", "scf_dft/benzene/hybrid"), ("tetraglycine, fitted J", "scf_dft/tetraglycine/gpu")]),
    (
        "Exchange-correlation potential, PBE", [
            ("water", "vxc_rks/water/1"), ("benzene", "vxc_rks/benzene/1"), ("benzene, grid of level 3", "vxc_rks/benzene/3"),
            ("tetraglycine", "vxc_rks/tetraglycine/1"), ("C32H66", "vxc_rks/C32H66/1"),
        ],
    ),
    ("Fitted J", [("water", "ri_j/water"), ("benzene", "ri_j/benzene"), ("tetraglycine", "ri_j/tetraglycine")]),
    ("Fitted K", [("water", "ri_k/water"), ("benzene", "ri_k/benzene"), ("tetraglycine", "ri_k/tetraglycine")]),
    (
        "Density on a grid", [
            ("water", "density_grid/water"), ("benzene, STO-3G", "density_grid/benzene"), ("tetraglycine", "density_grid/tetraglycine"),
        ],
    ),
]

# (card, record, arm of the device, records of the same cells on 8 and 12 workers of the host).
# The whole runs start from the atomic densities and take the device arm with Julia's own number of
# BLAS threads, as docs/src/gpu.md tables them. The potential of a record that holds several block sizes
# is that of 2048 points, which every backend uses. The first record that holds a cell of a card counts.
const GPU_SOURCES = [
    (1, "gpu_card_scf_2026-12-31.json", "device, BLAS 6", ["gpu_card_scf_cpu12_2026-12-31.json"]),
    (1, "gpu_card_blocks_2026-12-31.json", "2048 points", String[]),
    (1, "gpu_gate_amdgpu_g3_2026-12-24.json", "4096 points", ["gpu_gate_cpu8_2026-12-23.json", "gpu_gate_cpu12_2026-12-23.json"]),
    (1, "gpu_gate_amdgpu_g4_2026-12-24.json", "4096 points", ["gpu_gate_cpu8_2026-12-23.json", "gpu_gate_cpu12_2026-12-23.json"]),
    (1, "gpu_gate_amdgpu_g5_2026-12-24.json", "device", ["gpu_gate_cpu8_2026-12-23.json", "gpu_gate_cpu12_2026-12-23.json"]),
    (3, "gpu_gate_cuda_blocks_2026-12-26.json", "2048 points", String[]),
    (2, "gpu_gate_metal_blocks_2026-12-26.json", "2048 points", String[]),
    (2, "gpu_gate_metal_2026-12-24.json", "device", String[]),
]

# One point per card and row: (card, cell, time of 4 workers / time of the device, best CPU time / time of the device), the last NaN
# where the record names no run with more workers.
function gpu_points()
    points = Tuple{Int, String, Float64, Float64}[]
    for (card, record, arm, more) in GPU_SOURCES
        others = [r for name in more for r in readjson(name)["rows"]]
        for r in readjson(record)["rows"]
            r["arm"] == arm || continue
            cell = r["cell"]
            rows = [key for (_, rows) in GPU_ROWS for (_, key) in rows if startswith(cell, key)]
            length(rows) == 1 || error("$record: cell $cell belongs to $(length(rows)) rows")
            any(p -> p[1] == card && p[2] == rows[1], points) && continue
            best = isempty(others) ? NaN : minimum(o["median_ns"] for o in others if o["cell"] == cell; init = r["cpu_median_ns"])
            push!(points, (card, rows[1], r["cpu_median_ns"] / r["median_ns"], best / r["median_ns"]))
        end
    end
    return points
end

function gpu_svg(points)
    left, right, top, bottom, rowh, headh = 190, 24, 132, 30, 32, 26
    nrows = sum(length(rows) for (_, rows) in GPU_ROWS)
    H = top + 8 + nrows * rowh + length(GPU_ROWS) * headh + 6 + bottom
    io = IOBuffer()
    xof = frame(
        io, "Graphics card against the processor of its host",
        "Speed-up of a graphics card over the processor of its host, for whole runs and for parts of a run, by molecule and card",
        H, left, right, top, bottom, 0.02, 10.0, (0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10),
    )
    legend = [
        (1, false, "AMD Radeon AI PRO R9700, Float64, against 4 workers of an AMD Ryzen 9 5900X"),
        (1, true, "the same card against the best of 4 to 12 workers on the 12 cores, where timed"),
        (3, false, "NVIDIA GeForce RTX 4070, Float64, against 4 workers of an AMD Ryzen 5 7640U"),
        (2, false, "Apple M6 GPU, Float32, against 4 workers of the M6 processor"),
    ]
    for (i, (card, open, text)) in enumerate(legend)
        marker(io, card, 18, 26 + 18 * i, text; open)
        println(io, """<text x="30" y="$(30 + 18 * i)">$(esc(text))</text>""")
    end
    names = ("AMD Radeon AI PRO R9700", "Apple M6 GPU", "NVIDIA GeForce RTX 4070")
    y = top + 8
    drawn = 0
    for (heading, rows) in GPU_ROWS
        println(io, """<text class="h" x="12" y="$(y + 17)">$(esc(heading))</text>""")
        y += headh
        for (label, key) in rows
            ps = [p for p in points if p[2] == key]
            isempty(ps) && error("no point of $key")
            mid = y + rowh ÷ 2
            rowline(io, mid, left, right)
            println(io, """<text x="$(left - 8)" y="$(mid + 4)" text-anchor="end">$(esc(label))</text>""")
            for (card, _, gain, gain_best) in sort(ps)
                cy = mid + (card == 1 ? -8 : card == 3 ? 0 : 8)
                if card == 1 && !isnan(gain_best)
                    marker(io, 1, xof(gain_best), cy, "$(names[1]), $label, against the best of 4 to 12 workers: $(fmt(gain_best))×"; open = true)
                    drawn += 1
                end
                marker(io, card, xof(gain), cy, "$(names[card]), $label, against 4 workers: $(fmt(gain))×")
                drawn += 1
            end
            y += rowh
        end
    end
    println(io, "</svg>")
    return String(take!(io)), drawn
end

function main()
    cells = selected_cells()
    whole, nwhole = whole_svg(cells)
    parts, nparts, below = parts_svg(cells)
    gpu, ngpu = gpu_svg(gpu_points())
    plotted = Set(vcat([k for (_, rows) in WHOLE for (k, _) in rows], [k for (_, ks) in PARTS for k in ks]))
    unplotted = setdiff(Set(c.kernel for c in cells), plotted)
    isempty(unplotted) || error("selected and not drawn: $(join(sort!(collect(unplotted)), ", "))")
    mkpath(ASSETS)
    for (name, svg, n) in (("speed_whole.svg", whole, nwhole), ("speed_parts.svg", parts, nparts), ("speed_gpu.svg", gpu, ngpu))
        write(joinpath(ASSETS, name), svg)
        println("wrote ", name, ": ", n, " markers, ", sizeof(svg), " bytes")
    end
    println("cells below 1 in speed_parts.svg: ", below)
    for c in sort(cells; by = c -> (c.kernel, c.case, c.machine, c.threads, c.speedup))
        println(c.machine == 1 ? "linux" : "apple", '\t', c.kernel, '\t', c.case, '\t', c.threads, '\t', fmt(c.speedup))
    end
    return
end

main()
