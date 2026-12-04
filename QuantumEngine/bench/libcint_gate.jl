# QuantumEngine against libcint (through GaussianBasis.jl and its `libcint_jll` backend) on the
# speed gate's geometries `bench/oracle_cases/{water,benzene}.xyz`: the overlap, kinetic and
# nuclear-attraction matrices and the 4-center ERIs in 6-31G, and the 2- and 3-center RI integrals
# with def2-universal-jkfit. Both arms take their shells from QuantumEngine's `build_basis`, so
# the exponents, contraction coefficients and centers (bohr) are the same.
#
# Kernels (one call each, setup untimed):
#
# | kernel     | libcint arm                                     | QuantumEngine arm                    |
# |------------|-------------------------------------------------|--------------------------------------|
# | overlap    | `GaussianBasis.overlap!(S, gb)`                 | `overlap!(S, bs, ws)`                |
# | kinetic    | `GaussianBasis.kinetic!(T, gb)`                 | `kinetic!(T, bs, ws)`                |
# | nuclear    | `GaussianBasis.nuclear!(V, gb)`                 | `nuclear_attraction!(V, bs, mol, ws)`|
# | eri_4c     | `GaussianBasis.ERI_2e4c!(G, gb)`, the full tensor | `eri_shell_quartet!` on every unique quartet, no Schwarz screen |
# | ri_2c      | `cint2c2e_cart` on every shell pair `i ≥ j`     | `two_center(aux)`                    |
# | ri_3c      | `cint3c2e_cart` on every aux shell × pair `i ≥ j` | `three_center!(B, ws, eng, aux)`   |
#
# 6-31G has s and p shells only, where GaussianBasis's spherical routines give the Cartesian
# functions. def2-universal-jkfit has d to g shells, and GaussianBasis calls libcint's spherical
# routines only, so the RI kernels call libcint's Cartesian routines directly on GaussianBasis's
# libcint data, with a loop of GaussianBasis's form.
#
# The value check of a kernel is `Σ x²` over the whole output (every AO pair, quartet or triple)
# with each function scaled to unit norm by its arm's own overlap diagonal; it is invariant to AO
# order and to the arms' per-component normalization conventions. The arms agree when the checks
# are within 1e-8 relative; otherwise both values are printed and the kernel gets no verdict.
#
# Each round runs both arms of each group as child processes, `-t 1,0 --gcthreads=1,0` and
# `BLAS.set_num_threads(1)`, in an order rotated by the round; each child makes one warm-up call
# and 7 timed calls per kernel (Chairmarks). Speed-up = t_libcint / t_QE with t the median of each
# arm's per-call times pooled over the rounds. Writes `bench/results/libcint_<date>.json`.
#
#     julia --project=QuantumEngine/bench QuantumEngine/bench/libcint_gate.jl drive
#
# The libcint arm runs in `bench/libcint` (instantiate it first).

include(joinpath(@__DIR__, "common.jl"))
using QuantumEngine.Integrals: MDEngine, ERIWorkspace, two_center, three_center!, pair_index
using QuantumEngine.Basis: ao_range

const ROUNDS = 7
const REPS = 7
const TOL_CHECK = 1.0e-8
const AUXNAME = "def2-universal-jkfit"
const GROUPS = ((nothing, ("overlap", "kinetic", "nuclear", "eri_4c")), (AUXNAME, ("ri_2c", "ri_3c")))
const LIBCINT_PROJECT = joinpath(BENCH_DIR, "libcint")

# `1/sqrt(S_μμ)` of the basis set `bs` from QuantumEngine's overlap.
qe_scale(bs) = 1 ./ sqrt.([overlap!(zeros(bs.nao, bs.nao), bs, OneElectronWorkspace(bs))[i, i] for i in 1:bs.nao])

function qe_arm(args)
    case = getopt(args, "case", nothing)
    kernels = split(getopt(args, "kernels", nothing), ',')
    reps = parse(Int, getopt(args, "reps", nothing))
    auxname = getopt(args, "aux", "")
    BLAS.set_num_threads(1)
    mol = case_molecule(case)
    bs = build_basis(mol, "6-31g")
    n = bs.nao
    u = qe_scale(bs)
    for kernel in kernels
        if kernel in ("overlap", "kinetic", "nuclear")
            X = zeros(n, n)
            ws = OneElectronWorkspace(bs)
            f = kernel == "overlap" ? () -> overlap!(X, bs, ws) :
                kernel == "kinetic" ? () -> kinetic!(X, bs, ws) : () -> nuclear_attraction!(X, bs, mol, ws)
            mn, md = time_calls(f, reps)
            check = sum((X[i, j] * u[i] * u[j])^2 for i in 1:n, j in 1:n)
        elseif kernel == "eri_4c"
            eng = MDEngine(bs)
            quartets, bufs = eri_quartets(eng, -Inf)
            ws = eng.workspaces[1]
            mn, md = time_calls(() -> eri_sweep!(bufs, quartets, ws, eng), reps)
            check = 0.0
            for (q, (a, b, c, d)) in enumerate(quartets)
                buf = eri_shell_quartet!(bufs[q], ws, eng, a, b, c, d)
                # The multiplicity of the quartet in the full tensor.
                w = (a == b ? 1 : 2) * (c == d ? 1 : 2) * ((a, b) == (c, d) ? 1 : 2)
                ra, rb, rc, rd = map(s -> ao_range(bs.shells[s]), (a, b, c, d))
                for (l, μl) in enumerate(rd), (k, μk) in enumerate(rc), (j, μj) in enumerate(rb), (i, μi) in enumerate(ra)
                    check += w * (buf[i, j, k, l] * u[μi] * u[μj] * u[μk] * u[μl])^2
                end
            end
        else
            aux = build_basis(mol, auxname)
            ua = qe_scale(aux)
            if kernel == "ri_2c"
                local V
                mn, md = time_calls(() -> (V = two_center(aux)), reps)
                check = sum((V[i, j] * ua[i] * ua[j])^2 for i in 1:aux.nao, j in 1:aux.nao)
            else
                eng = MDEngine(bs)
                B = zeros(n * (n + 1) ÷ 2, aux.nao)
                ws = ERIWorkspace(eng, aux)
                mn, md = time_calls(() -> three_center!(B, ws, eng, aux), reps)
                check = 0.0
                for A in 1:aux.nao, ν in 1:n, μ in ν:n
                    p = pair_index(μ, ν)
                    check += (μ == ν ? 1 : 2) * (B[p, A] * u[μ] * u[ν] * ua[A])^2
                end
            end
        end
        println(json_line((; arm = "qe", case, kernel, reps, min_ns = mn, median_ns = md, samples_ns = copy(LAST_SAMPLES), check)))
    end
    return nothing
end

# Defined in the libcint arm's process only: GaussianBasis is not a QuantumEngine dependency.
function libcint_arm(args)
    @eval Main import GaussianBasis
    return Base.invokelatest(libcint_arm_body, args)
end

function libcint_arm_body(args)
    GB = Main.GaussianBasis
    case = getopt(args, "case", nothing)
    kernels = split(getopt(args, "kernels", nothing), ',')
    reps = parse(Int, getopt(args, "reps", nothing))
    auxname = getopt(args, "aux", "")
    BLAS.set_num_threads(1)
    mol = case_molecule(case)
    bs = build_basis(mol, "6-31g")
    b2a = GB.Molecules.bohr_to_angstrom
    atoms = [GB.Atom(a.Z, a.mass, a.position .* b2a) for a in mol.atoms]
    function shells(basis)
        return map(basis.shells) do s
            c = copy(s.coefficients)
            GB.normalize_spherical!(c, s.exponents, s.l)
            GB.SphericalShell(s.l, c, copy(s.exponents), atoms[s.atom])
        end
    end
    gb = GB.BasisSet("6-31g", atoms, shells(bs))
    n = gb.nbas
    n == bs.nao || error("bench: GaussianBasis has $n functions, QuantumEngine $(bs.nao)")
    handle = Base.Libc.Libdl.dlopen(GB.Libcint.LIBCINT)
    cint(name) = Base.Libc.Libdl.dlsym(handle, name)
    versions = (
        GaussianBasis = string(pkgversion(GB)), libcint_jll = string(pkgversion(GB.Libcint.libcint_jll)),
    )
    u = 1 ./ sqrt.([GB.overlap(gb)[i, i] for i in 1:n])
    for kernel in kernels
        if kernel in ("overlap", "kinetic", "nuclear")
            X = zeros(n, n)
            # GaussianBasis's in-place one-electron routines add into `X`; zeroing it is part of
            # the call, as in its allocating forms.
            f = kernel == "overlap" ? () -> GB.overlap!(fill!(X, 0.0), gb) :
                kernel == "kinetic" ? () -> GB.kinetic!(fill!(X, 0.0), gb) : () -> GB.nuclear!(fill!(X, 0.0), gb)
            mn, md = time_calls(f, reps)
            check = sum((X[i, j] * u[i] * u[j])^2 for i in 1:n, j in 1:n)
        elseif kernel == "eri_4c"
            G = zeros(n, n, n, n)
            mn, md = time_calls(() -> GB.ERI_2e4c!(G, gb), reps)
            check = sum((G[i, j, k, l] * u[i] * u[j] * u[k] * u[l])^2 for i in 1:n, j in 1:n, k in 1:n, l in 1:n)
        else
            aux = build_basis(mol, auxname)
            gbaux = GB.BasisSet(auxname, atoms, shells(aux))
            na = aux.nao
            if kernel == "ri_2c"
                lc = gbaux.lib
                sh = gbaux.basis
                off = cumsum([0; [ncart(s.l) for s in sh]])
                buf = zeros(maximum(ncart(s.l) for s in sh)^2)
                shls = zeros(Cint, 2)
                f2c = cint(:cint2c2e_cart)
                V = zeros(na, na)
                ua = 1 ./ sqrt.(diag_cart(cint(:cint1e_ovlp_cart), lc, off))
                function two_c!()
                    for i in eachindex(sh), j in 1:i
                        shls[1], shls[2] = i - 1, j - 1
                        ccall(
                            f2c, Cvoid,
                            (Ptr{Cdouble}, Ptr{Cint}, Ptr{Cint}, Cint, Ptr{Cint}, Cint, Ptr{Cdouble}, Ptr{UInt8}),
                            buf, shls, lc.atm, lc.natm, lc.bas, lc.nbas, lc.env, C_NULL,
                        )
                        ni, nj = ncart(sh[i].l), ncart(sh[j].l)
                        for b in 1:nj, a in 1:ni
                            V[off[i] + a, off[j] + b] = V[off[j] + b, off[i] + a] = buf[a + ni * (b - 1)]
                        end
                    end
                    return V
                end
                mn, md = time_calls(two_c!, reps)
                check = sum((V[i, j] * ua[i] * ua[j])^2 for i in 1:na, j in 1:na)
            else
                merged = GB.BasisSet("merged", atoms, [gb.basis; gbaux.basis])
                lc = merged.lib
                sh = merged.basis
                ns = length(gb.basis)
                off = cumsum([0; [ncart(s.l) for s in sh]])
                ub = 1 ./ sqrt.(diag_cart(cint(:cint1e_ovlp_cart), lc, off))
                buf = zeros(maximum(ncart(s.l) for s in gb.basis)^2 * maximum(ncart(s.l) for s in gbaux.basis))
                shls = zeros(Cint, 3)
                f3c = cint(:cint3c2e_cart)
                G3 = zeros(n, n, na)
                function three_c!()
                    for k in (ns + 1):length(sh), i in 1:ns, j in i:ns
                        shls[1], shls[2], shls[3] = i - 1, j - 1, k - 1
                        ccall(
                            f3c, Cvoid,
                            (Ptr{Cdouble}, Ptr{Cint}, Ptr{Cint}, Cint, Ptr{Cint}, Cint, Ptr{Cdouble}, Ptr{UInt8}),
                            buf, shls, lc.atm, lc.natm, lc.bas, lc.nbas, lc.env, C_NULL,
                        )
                        ni, nj, nk = ncart(sh[i].l), ncart(sh[j].l), ncart(sh[k].l)
                        for c in 1:nk, b in 1:nj, a in 1:ni
                            v = buf[a + ni * (b - 1) + ni * nj * (c - 1)]
                            G3[off[i] + a, off[j] + b, off[k] - n + c] = v
                            G3[off[j] + b, off[i] + a, off[k] - n + c] = v
                        end
                    end
                    return G3
                end
                mn, md = time_calls(three_c!, reps)
                check = sum((G3[i, j, A] * ub[i] * ub[j] * ub[n + A])^2 for i in 1:n, j in 1:n, A in 1:na)
            end
        end
        println(json_line((; arm = "libcint", case, kernel, reps, min_ns = mn, median_ns = md, samples_ns = copy(LAST_SAMPLES), check, versions)))
    end
    return nothing
end

# The diagonal of libcint's Cartesian overlap, through the function pointer `f`, of the shells of `lc`
# with AO offsets `off`.
function diag_cart(f, lc, off)
    d = Float64[]
    shls = zeros(Cint, 2)
    for i in 1:(length(off) - 1)
        ni = off[i + 1] - off[i]
        buf = zeros(ni * ni)
        shls[1] = shls[2] = i - 1
        ccall(
            f, Cvoid,
            (Ptr{Cdouble}, Ptr{Cint}, Ptr{Cint}, Cint, Ptr{Cint}, Cint, Ptr{Cdouble}),
            buf, shls, lc.atm, lc.natm, lc.bas, lc.nbas, lc.env,
        )
        append!(d, (buf[a + ni * (a - 1)] for a in 1:ni))
    end
    return d
end

function drive(args)
    env = copy(ENV)
    env["QUANTUMENGINE_COMMIT"] = qe_commit()
    script = @__FILE__
    runs = [(case, aux, kernels) for case in ("water", "benzene") for (aux, kernels) in GROUPS]
    lines = Dict{Any, Vector{Dict{String, Any}}}(run => Dict{String, Any}[] for run in runs)
    for r in 1:ROUNDS, run in runs
        case, aux, kernels = run
        auxargs = aux === nothing ? String[] : ["--aux", aux]
        ks = join(kernels, ',')
        for a in circshift(["qe", "libcint"], r - 1)
            project = a == "qe" ? BENCH_DIR : LIBCINT_PROJECT
            cmd = `$(julia_cmd(project, 1)) $script $a --case $case --kernels $ks --reps $REPS $auxargs`
            append!(lines[run], json_lines(setenv(cmd, env)))
        end
        println(stderr, "round $r: $case aux=$aux done")
    end
    rows = []
    for run in runs, kernel in run[3]
        case, aux, _ = run
        ls = [l for l in lines[run] if l["kernel"] == kernel]
        qe = [l for l in ls if l["arm"] == "qe"]
        lc = [l for l in ls if l["arm"] == "libcint"]
        cq, cl = first(qe)["check"], first(lc)["check"]
        agree = all(l -> abs(l["check"] - cq) <= TOL_CHECK * abs(cq), qe) &&
            all(l -> abs(l["check"] - cq) <= TOL_CHECK * abs(cq), lc)
        t_qe = pooled_median(qe)
        t_lc = pooled_median(lc)
        agree || println(stderr, "guard failure, no verdict for $case $kernel: check qe $cq, libcint $cl")
        push!(
            rows, (
                case, aux, kernel, threads = 1, t_qe_ns = t_qe, t_libcint_ns = t_lc,
                speedup = agree ? t_lc / t_qe : nothing,
                min_qe_ns = minimum(l["min_ns"] for l in qe), min_libcint_ns = minimum(l["min_ns"] for l in lc),
                check_qe = cq, check_libcint = cl, guard = agree ? "agree" : "failed",
            ),
        )
    end
    for row in rows
        println(json_line(row))
    end
    versions = first(l for run in runs for l in lines[run] if l["arm"] == "libcint")["versions"]
    meta = run_meta()
    path = write_results(
        "libcint", (
            julia = meta.julia, cpu = meta.cpu, blas = meta.blas, commit = env["QUANTUMENGINE_COMMIT"],
            gaussianbasis = versions["GaussianBasis"], libcint_jll = versions["libcint_jll"],
            basis = "6-31g", aux = AUXNAME, rounds = ROUNDS, reps = REPS, threads = 1, tol_check = TOL_CHECK,
            statistic = "median of each arm's per-call times pooled over rounds (Chairmarks); speed-up = t_libcint / t_QE", rows,
        )
    )
    return println(stderr, "wrote ", path)
end

function main(args)
    isempty(args) && throw(ArgumentError("bench: libcint_gate.jl takes drive, qe or libcint"))
    args[1] == "qe" && return qe_arm(args)
    args[1] == "libcint" && return libcint_arm(args)
    args[1] == "drive" && return drive(args)
    throw(ArgumentError("bench: unknown mode $(args[1])"))
end

main(ARGS)
