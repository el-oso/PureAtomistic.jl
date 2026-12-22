# Checks generated functionals one after the other and writes one line per functional as soon as it is known.
#
#     julia --project=PureXC/test PureXC/gen/check_generated.jl DIR [NAME...]
#
# The names are math files; without any, all files of the table in the order LDA, GGA, hybrid GGA, meta-GGA, hybrid
# meta-GGA. A file is claimed by creating DIR/claims/<file>, so that several processes share one DIR, and a file that
# ends its process has a claim and no line. A process claims no new file after CHECK_SECONDS (default 480) or above
# CHECK_RSS_MIB (default 3000): start it again until it prints `nothing left`.
#
# Each process writes its own files, with its number before `.tsv`.
# DIR/results-*.tsv have one line per functional (`COLUMNS`), DIR/entries-*.tsv one per entry that differs from its stored
# reference value or from the 256-bit value of the same formula by more than 1e-6 of that entry, and
# DIR/findings-*.tsv the findings of StrictMode's scan for :typestable and :noboxing on the code compiled for Float64.
#
# A functional whose only differences are entries that, times their inputs, change the energy by less than 1e-15 of it has
# the status `small`: it is neither `ok` nor `off`.
# One whose other differences are all listed in `test/known_differences.toml` has the status `known`.
#
# Second derivatives have no stored values: they are compared with the 256-bit evaluation, and that with central
# differences of the 256-bit first derivatives at two points of each spin case.
module CheckGenerated

    using PureXC, TOML, StrictMode, StrictModeTest
    using StrictMode: @strict_policy
    StrictMode.assert_enabled()

    const DIR = ARGS[1]
    const MATH = joinpath(pkgdir(PureXC), "math")
    const GENERATED = joinpath(pkgdir(PureXC), "src", "generated")
    const FAMILY = Dict(chop(f; tail = 5) => d for d in ("lda", "gga", "mgga", "hyb") for f in readdir(joinpath(MATH, d)) if endswith(f, ".toml"))
    const TOL = 1.0e-6
    const NEGLIGIBLE = 1.0e-15
    const KNOWN = Set((k["name"], k["set"], k["point"], o) for k in TOML.parsefile(joinpath(pkgdir(PureXC), "test", "known_differences.toml"))["known"] for o in k["outputs"])
    const COLUMNS = (
        "name", "file", "group", "libxc", "id", "inputs", "status", "rows", "entries", "entries_off", "max_rel_libxc", "at",
        "max_rel_big_order1", "at", "max_rel_big_order2", "at", "libxc_rel_big", "at", "ad_vs_differences", "spin_scatter",
        "strict", "compile_s", "source_bytes", "seconds", "note",
    )
    const KEYS = ("rho", "sigma", "lapl", "tau")
    const POINTS = TOML.parsefile(joinpath(MATH, "rows", "points.toml"))
    numbers(v) = [lstrip(s, '-') == "nan" ? NaN : parse(Float64, s) for s in v]
    chunk(v, n, j) = n == 1 ? v[j] : Tuple(v[((j - 1) * n + 1):(j * n)])
    const SETS = map((("closed", (1, 1, 1, 1)), ("open", (2, 3, 2, 2)))) do (set, w)
        x = [numbers(POINTS[set][k]) for k in KEYS]
        (set, w, [ntuple(i -> chunk(x[i], w[i], j), 4) for j in 1:(length(x[1]) ÷ w[1])])
    end

    group(r) = (h = FAMILY[string(r.file)]) == "hyb" ? (r.inputs in (:lda, :gga) ? "hyb_gga" : "hyb_mgga") : h
    const ORDER = ("lda", "gga", "hyb_gga", "mgga", "hyb_mgga")
    which_inputs(r) = r.inputs === :lda ? (1,) : r.inputs === :gga ? (1, 2) : r.inputs === :mgga ? (1, 2, 4) : (1, 2, 3, 4)
    entries(x::Real) = [x]
    entries(x::Tuple) = collect(x)
    order(k) = k == "e" ? 0 : isdigit(k[2]) ? parse(Int, k[2:2]) : 1
    field_order(k) = (order(k), k)
    short(x) = string(round(Float64(x); sigdigits = 3))

    # A potential has order 0 only; its density derivative, stored where the potential has no gradient, is a central difference
    # in 256 bits.
    function potential_outputs(f, p)
        o = Dict("vrho" => entries(xc_potential(f, p...)))
        p[1] isa Union{BigFloat, NTuple{2, BigFloat}} || return o
        shifted(i, h) = p[1] isa Real ? p[1] + h : ntuple(j -> j == i ? p[1][j] + h : p[1][j], 2)
        at(i, h) = entries(xc_potential(f, shifted(i, h), p[2:end]...))
        d = map(eachindex(o["vrho"])) do i
            h = entries(p[1])[i] * big"1e-22"
            (at(i, h) .- at(i, -h)) ./ 2h
        end
        o["v2rho2"] = length(d) == 1 ? d[1] : [d[1][1], d[2][1], d[2][2]]
        return o
    end

    # The outputs of f at p by their names, the energy per particle.
    function outputs(r, f, k, p)
        r.inputs === :potential && return potential_outputs(f, p)
        o = xc_derivatives(f, k, map(i -> p[i], which_inputs(r))...)
        d = Dict(string(q) => entries(o[q]) for q in keys(o))
        d["e"] = d["e"] ./ sum(entries(p[1]))
        return d
    end
    widen(p) = map(v -> big.(v), p)

    # --- StrictMode's scan of the specializations compiled since the last call ---------------------------------------
    const METHODS = Method[]
    Base.visit(m -> (m isa Method && m.module === PureXC && push!(METHODS, m); nothing), Core.methodtable)
    # The bodies of generators run when a function is generated, on types as values.
    const GENERATORS = Set{Any}(typeof(m.generator.gen) for m in METHODS if isdefined(m, :generator))
    const SEEN = Base.IdSet{Core.MethodInstance}()
    # Reads the fields of `Method`, which Base leaves untyped; the policy judges concrete signatures only, so `methods` has no type.
    function new_instances(methods)
        out = Core.MethodInstance[]
        for m in methods
            Base.unwrap_unionall(m.sig).parameters[1] in GENERATORS && continue
            for mi in Base.specializations(m)
                mi isa Core.MethodInstance && mi.specTypes isa DataType && isdefined(mi, :cache) && !(mi in SEEN) || continue
                push!(SEEN, mi)
                # A specialization for an abstract call site comes from this script's own dynamic calls.
                Base.isdispatchtuple(mi.specTypes) && push!(out, mi)
            end
        end
        return out
    end
    function scan(name, io)
        n = 0
        for mi in new_instances(METHODS), f in StrictMode.findings(mi.specTypes; guarantees = (:typestable, :noboxing))
            f.status === :fail || continue
            n += 1
            println(io, join((name, f.guarantee, f.code, replace(string(mi.specTypes), r"\s+" => " "), replace(string(f.reason), r"\s+" => " ")), '\t'))
        end
        flush(io)
        StrictMode.clear_cache!()
        return n
    end

    # The largest value and where it was.
    mutable struct Largest
        value::Float64
        at::String
    end
    Largest() = Largest(0.0, "-")
    function note!(l::Largest, v, at)
        x = Float64(v)
        (isnan(x) || x > l.value) && !isnan(l.value) && (l.value = x; l.at = at)
        return nothing
    end
    # The difference of a from b relative to b; to the size `m` where b is zero or, at 256 bits, the rounding error of zero.
    function relative(a, b, m)
        d = abs(big(a) - big(b))
        iszero(d) && return big(0.0)
        size = abs(b) <= big"1e-50" * m ? m : abs(b)
        return iszero(size) ? big(Inf) : d / size
    end
    # The largest entry of the field `key`, or of its order where the field has only rounding errors of zero.
    function largest(o, key)
        m, top = maximum(abs, o[key]), maximum(maximum(abs, v) for (k, v) in o if order(k) == order(key))
        return m <= big"1e-50" * top ? top : m
    end

    # The inputs whose product with the entry i of the field `key` is an energy per volume: (field, component) pairs.
    function input_of(key, i, w)
        key == "e" && return Tuple{Int, Int}[]
        fields = [q for q in eachindex(KEYS) if occursin(KEYS[q], key)]
        order(key) == 1 && return [(only(fields), i)]
        if length(fields) == 2
            q, s = fields
            return [(q, (i - 1) ÷ w[s] + 1), (s, (i - 1) % w[s] + 1)]
        end
        q = only(fields)
        return [((q, j), (q, k)) for j in 1:w[q] for k in j:w[q]][i] |> collect
    end
    # A difference d of that entry as a fraction of the energy per volume.
    function energy_fraction(d, key, i, w, p, e)
        key == "e" && return abs(d / e)
        x = prod(abs(big(entries(p[q])[j])) for (q, j) in input_of(key, i, w))
        return abs(d) * x / abs(e * sum(entries(p[1])))
    end

    # The largest relative difference between second derivatives and central differences of the first ones, in 256 bits.
    function against_differences(r, f, p, w, at, l)
        ins = which_inputs(r)
        o = outputs(r, f, Val(2), p)
        shifted(q, i, h) = ntuple(a -> a != q ? p[a] : p[a] isa Real ? p[a] + h : ntuple(b -> b == i ? p[a][b] + h : p[a][b], length(p[a])), 4)
        for q in ins, j in 1:w[q]
            x = entries(p[q])[j]
            h = (iszero(x) ? big(1.0) : abs(x)) * big"1e-22"
            up, down = outputs(r, f, Val(1), shifted(q, j, h)), outputs(r, f, Val(1), shifted(q, j, -h))
            for a in ins
                a <= q || continue
                key = a == q ? "v2$(KEYS[a])2" : "v2$(KEYS[a])$(KEYS[q])"
                haskey(o, key) || continue
                m = largest(o, key)
                for i in 1:w[a]
                    a == q && i > j && continue
                    pos = a == q ? (i - 1) * w[a] - (i - 1) * (i - 2) ÷ 2 + (j - i + 1) : (i - 1) * w[q] + j
                    d = (up["v$(KEYS[a])"][i] - down["v$(KEYS[a])"][i]) / 2h
                    abs(d - o[key][pos]) <= big"1e-18" * m && continue
                    note!(l, relative(d, o[key][pos], m), "$at $key[$pos]")
                end
            end
        end
        return nothing
    end

    function check(r, io_entries, io_findings)
        t0 = time()
        path = joinpath(MATH, "rows", "$(r.name).toml")
        reference = isfile(path) ? TOML.parsefile(path) : Dict{String, Any}()
        new_instances(METHODS)                 # those of the 256-bit evaluation before this one
        f = math_functional(Val(r.name), Float64)
        Base.cumulative_compile_timing(true)
        c0 = Base.cumulative_compile_time_ns()[1]
        values = Dict{Tuple{String, Int}, Any}()
        lower_orders = 0.0
        for (set, _, points) in SETS, (j, p) in enumerate(points)
            o = outputs(r, f, Val(2), p)
            values[(set, j)] = o
            r.inputs === :potential && continue
            for k in (Val(0), Val(1)), (key, v) in outputs(r, f, k, p)
                m = maximum(abs, o[key])
                iszero(m) || (lower_orders = max(lower_orders, maximum(abs, v .- o[key]) / m))
            end
        end
        compile = (Base.cumulative_compile_time_ns()[1] - c0) / 1.0e9
        Base.cumulative_compile_timing(false)
        strict = scan(r.name, io_findings)

        big_f = math_functional(Val(r.name), BigFloat)
        libxc, big1, big2, theirs, differences, scatter = ntuple(_ -> Largest(), 6)
        count_ = off = 0
        small = rounded = known = 0
        finite = true
        for (set, w, points) in SETS, (j, p) in enumerate(points)
            o = values[(set, j)]
            b = outputs(r, big_f, Val(2), widen(p))
            exact_e = haskey(b, "e") ? b["e"][1] : big(1.0)
            n_points = length(points)
            for key in sort!(collect(union(keys(o), setdiff(keys(get(reference, set, Dict())), ("reason",)))); by = field_order)
                want = Float64[]
                if haskey(reference, set) && haskey(reference[set], key)
                    v = numbers(reference[set][key])
                    n = length(v) ÷ n_points
                    want = v[((j - 1) * n + 1):(j * n)]
                end
                if r.inputs === :potential && key == "v2rho2" && !isempty(want)
                    for i in eachindex(want)
                        count_ += 1
                        el = relative(b[key][i], want[i], maximum(abs, want))
                        note!(libxc, el, "$set $j $key[$i]")
                        el <= TOL || (off += 1)
                    end
                    continue
                end
                if !haskey(o, key)
                    all(x -> iszero(x) || isnan(x), want) || (off += 1; note!(libxc, Inf, "$set $j $key missing"))
                    continue
                end
                got, exact = o[key], b[key]
                finite &= all(isfinite, got)
                m = largest(b, key)
                for i in eachindex(got)
                    at = "$set $j $key[$i]"
                    eb = relative(got[i], exact[i], m)
                    note!(order(key) == 2 ? big2 : big1, eb, at)
                    el = et = NaN
                    if !isempty(want) && !isnan(want[i])
                        count_ += 1
                        el = relative(got[i], want[i], maximum(x -> isnan(x) ? 0.0 : abs(x), want))
                        et = relative(want[i], exact[i], m)
                        note!(libxc, el, at)
                        note!(theirs, et, at)
                    end
                    # A difference below the rounding error of the energy that the entry times its inputs makes up.
                    fraction(d) = haskey(o, "e") ? Float64(energy_fraction(d, key, i, w, p, exact_e)) : 1.0
                    if el > TOL
                        fraction(big(got[i]) - big(want[i])) <= NEGLIGIBLE ? (small += 1) : (string(r.name), set, j, key) in KNOWN ? (known += 1) : (off += 1)
                    end
                    if eb > TOL
                        fraction(big(got[i]) - big(exact[i])) <= NEGLIGIBLE ? (small += !(el > TOL)) : (rounded += 1)
                    end
                    (eb <= TOL && !(el > TOL)) || println(io_entries, join((r.name, set, j, key, i, got[i], isempty(want) ? "-" : want[i], string(Float64(exact[i])), short(el), short(eb), short(et), short(abs(exact[i]) / m), isnan(el) ? "-" : short(fraction(big(got[i]) - big(want[i]))), short(fraction(big(got[i]) - big(exact[i])))), '\t'))
                end
            end
            flush(io_entries)
            r.inputs === :potential && continue
            j <= 2 && try
                against_differences(r, big_f, widen(p), w, "$set $j", differences)
            catch err
                err isa ArgumentError || rethrow()      # a shifted input outside the domain
            end
            if set == "closed"
                h = map(v -> (v / 2, v / 2), p)
                y = outputs(r, f, Val(0), (h[1], (p[2] / 4, p[2] / 4, p[2] / 4), h[3], h[4]))["e"][1]
            else
                y = outputs(r, f, Val(0), map(reverse, p))["e"][1]
            end
            note!(scatter, relative(y, o["e"][1], abs(o["e"][1])), "$set $j")
        end
        rows = isempty(reference) || iszero(count_) ? "no" : "yes"
        note = known > 0 ? "$known entries of test/known_differences.toml" : small > 0 ? "$small entries differ by more than $TOL of themselves and less than $NEGLIGIBLE of the energy" : lower_orders <= 1.0e-10 ? "" : "orders 0 and 1 differ from order 2 by $(short(lower_orders))"
        status = !finite ? "not_finite" : off > 0 ? "off" : rounded > 0 ? "rounding" : known > 0 ? "known" : small > 0 ? "small" : rows == "no" ? "no_rows" : "ok"
        return (
            status, rows, count_, off, short(libxc.value), libxc.at, short(big1.value), big1.at, short(big2.value), big2.at, short(theirs.value),
            theirs.at, string(short(differences.value), " ", differences.at), string(short(scatter.value), " ", scatter.at), strict, round(compile; digits = 2),
            filesize(joinpath(GENERATED, FAMILY[string(r.file)], "$(r.file).jl")), round(time() - t0; digits = 1), note,
        )
    end

    function run_all(files)
        mkpath(joinpath(DIR, "claims"))
        seconds, rss = parse(Float64, get(ENV, "CHECK_SECONDS", "480")), parse(Int, get(ENV, "CHECK_RSS_MIB", "3000"))
        new_instances(METHODS)
        t0 = time()
        left = false
        io, io_entries, io_findings = (open(joinpath(DIR, "$n-$(getpid()).tsv"), "a") for n in ("results", "entries", "findings"))
        for file in files
            claim = joinpath(DIR, "claims", file)
            ispath(claim) && continue
            if time() - t0 > seconds || Sys.maxrss() >> 20 > rss
                left = true
                break
            end
            try
                mkdir(claim)
            catch err
                err isa Base.IOError || rethrow()
                continue
            end
            rows = [r for r in MATH_FUNCTIONALS if string(r.file) == file]
            for r in sort!(rows; by = r -> (r.name !== r.file, r.name))
                line = try
                    Base.invokelatest(check, r, io_entries, io_findings)
                catch err
                    ("error", fill("-", 17)..., first(replace(sprint(showerror, err), r"\s+" => " "), 400))
                end
                write(io, join((r.name, r.file, group(r), r.libxc, r.id, r.inputs, line...), '\t') * "\n")
                flush(io)
            end
        end
        foreach(close, (io, io_entries, io_findings))
        println(left ? "more left" : "nothing left", ", ", round(Int, time() - t0), " s, ", Sys.maxrss() >> 20, " MiB")
        return nothing
    end

    function main(names)
        files = [r for r in MATH_FUNCTIONALS if r.name === r.file]
        all_files() = [string(r.file) for r in sort(files; by = r -> (findfirst(==(group(r)), ORDER), string(r.file)))]
        return run_all(isempty(names) ? all_files() : names)
    end

    @strict_policy (:typestable, :noboxing)

end

CheckGenerated.main(ARGS[2:end])
