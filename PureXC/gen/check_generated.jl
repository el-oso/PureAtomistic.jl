# Checks generated functionals one after the other and writes one line per functional as soon as it is known.
#
#     julia --project=PureXC/test PureXC/gen/check_generated.jl DIR [K/N | NAME...]
#     julia --project=PureXC/test PureXC/gen/check_generated.jl DIR --changed PATH...
#
# The names are math files; K/N is part K of N of all files. Without either, all files of the table in the order LDA, GGA, hybrid GGA, meta-GGA, hybrid
# meta-GGA. A file is claimed by creating DIR/claims/<file>, so that several processes share one DIR, and a file that
# ends its process has a claim and no line. A process claims no new file after CHECK_SECONDS (default 480) or above
# CHECK_RSS_MIB (default 3000): start it again until it prints `nothing left`.
#
# Each process writes its own files, with its number before `.tsv`.
# DIR/results-*.tsv have one line per functional (`COLUMNS`), DIR/entries-*.tsv one per entry that differs from its stored
# reference value or from the 256-bit value of the same formula by more than 1e-6 of that entry, and
# DIR/findings-*.tsv the findings of StrictMode's scan for :typestable and :noboxing on the code compiled for Float64.
#
# A difference is accepted only where `test/known_differences.toml` lists it, with its points and size; one that is not
# listed, has grown, has become smaller or is gone gives the status `off`, and DIR/unlisted-*.tsv has it in the format of the
# list. The other statuses are `ok`, `no_rows` (no stored values, 256 bits only), `known`, `marked_off` (the
# difference is that of the list `off`, whose cause is not known), `not_finite` (a NaN or infinite entry at a point of the
# rows, or one at a point of `EXTREME` unless 256 bits have an infinite value or one beyond Float64 there) and `error`. The exit
# status is 1 if a functional is `off`, `not_finite` or fails with an error.
#
# Without stored values of their own: the uniform gas and the gas with one empty channel are compared with 256 bits (`UNIFORM`),
# and the density of the hydrogen atom with `test/one_electron.toml` (points `atom`).
# The points `EXTREME`, at the ends of the density range, are compared with 256 bits at orders 0 to 2, each entry with itself.
#
# Second derivatives have no stored values: they are compared with the 256-bit evaluation, and that with central
# differences of the 256-bit first derivatives at two points of each spin case.
#
# With `--changed` the functionals of the changed math files, hints, rows and generated files (paths relative to the repository root, at
# most `CHANGED_LIMIT` math files) are checked in Float64 alone: against their stored values, against the restricted outputs at equal
# channels, and against fourth-order differences of the energy and of the first derivatives at two points of each spin case. A result is
# accepted by the same lists as above, those of the kinds `value`, `small` and `atom`.
module CheckGenerated

    using PureXC, TOML, StrictMode, StrictModeTest
    using StrictMode: @strict_policy
    StrictMode.assert_enabled()

    const DIR = ARGS[1]
    # `--changed PATH...` checks the functionals of the math files that these paths of a push belong to, in Float64 (`check_changed`).
    const LEAN = length(ARGS) >= 2 && ARGS[2] == "--changed"
    # The most math files that a run of `--changed` checks; a push that changes more leaves the rest to the run on a host.
    const CHANGED_LIMIT = 30
    const MATH = joinpath(pkgdir(PureXC), "math")
    const GENERATED = joinpath(pkgdir(PureXC), "src", "generated")
    const FAMILY = Dict(chop(f; tail = 5) => d for d in ("lda", "gga", "mgga", "hyb") for f in readdir(joinpath(MATH, d)) if endswith(f, ".toml"))
    const TOL = 1.0e-6
    const NEGLIGIBLE = 1.0e-15
    # The bound for a whole output field against 256 bits at `EXTRA`, relative to its largest entry.
    const FIELD_TOL = 1.0e-9
    # A restricted and two polarized points: moderate values, uneven spins and gradients, τ above σ/(8n).
    const EXTRA = (
        (0.3, 0.1, 0.05, 0.3),
        ((0.2, 0.1), (0.04, 0.01, 0.03), (0.02, 0.04), (0.15, 0.1)),
        ((0.02, 0.0004), (0.001, 0.0, 1.0e-6), (0.001, -1.0e-5), (0.01, 0.0002)),
    )
    # Zero gradient, with both channels equal and with one empty; τ is that of the uniform gas and 1e-9 of it, so that a formula
    # with two branches at α = 1 is on the same side in every precision.
    const UNIFORM = let t = (1 + 1.0e-9) * 0.3 * cbrt(3 * π^2)^2 * cbrt(0.3)^5
        ((0.3, 0.0, 0.0, t), ((0.3, 0.0), (0.0, 0.0, 0.0), (0.0, 0.0), (cbrt(2)^2 * t, 0.0)))
    end
    # Points at the ends of the grid of the comparison with Libxc (`test/libxc/grid.jl`): densities 1e-10, 1e-3 and 1e3, spin
    # polarization 0, 0.95 and 1, reduced gradients 0, 1 and 10, τ at its bound σ/(8n) with a hundredth of that of the uniform
    # gas, and ten times the latter above it.
    function extreme_channel(n, s, α)
        u = cbrt(6 * π^2)^2 * cbrt(n)^5
        return (4 * u * n * s^2, (α < 1 ? -1.0 : 3.0) * 4 * u, u * (s^2 / 2 + 3 * α / 10))
    end
    function extreme_point(n, s, α)
        σ, l, τ = extreme_channel(n / 2, s, α)
        return (n, 4 * σ, 2 * l, 2 * τ)
    end
    function extreme_point(n, s, α, ζ)
        ρ = (n * (1 + ζ) / 2, n * (1 - ζ) / 2)
        a, b = extreme_channel(ρ[1], s, α), extreme_channel(ρ[2], s, α)
        # σ_αβ a few ulps below its bound √(σ_αα·σ_ββ), which 256 bits would find exceeded by its rounding.
        return (ρ, (a[1], sqrt(a[1]) * sqrt(b[1]) * (1 - 4 * eps()), b[1]), (a[2], b[2]), (a[3], b[3]))
    end
    const EXTREME = Any[]
    for n in (1.0e-10, 1.0e-3, 1.0e3), s in (0.0, 1.0, 10.0), α in (0.01, 10.0)
        push!(EXTREME, extreme_point(n, s, α), extreme_point(n, s, α, 0.95), extreme_point(n, s, α, 1.0))
    end
    # The size of an input at the density 0.3 of `UNIFORM`: the gradient there is zero, so that of σ is the σ at s = 1.
    natural_input(key) = key == "vsigma" ? 4 * cbrt(3 * π^2)^2 * cbrt(0.3)^8 : key == "e" || key == "vrho" ? 1.0 : cbrt(3 * π^2)^2 * cbrt(0.3)^5
    const KNOWN = Dict{Tuple{String, String, String}, Dict{String, Any}}()
    const LISTS = TOML.parsefile(joinpath(pkgdir(PureXC), "test", "known_differences.toml"))
    for k in vcat(LISTS["known"], LISTS["off"])
        key = (k["name"], k["kind"], k["output"])
        haskey(KNOWN, key) && error("known_differences.toml lists $key twice")
        any(r -> string(r.name) == key[1], MATH_FUNCTIONALS) || error("known_differences.toml: there is no functional $(key[1])")
        KNOWN[key] = k
    end
    # Libxc's values of the hydrogen atom's density, written by `gen/one_electron.jl`.
    const ONE_ELECTRON = TOML.parsefile(joinpath(pkgdir(PureXC), "test", "one_electron.toml"))
    const OFF = Set(String[k["name"] for k in LISTS["off"]])
    OFF == Set(String[string(r.name) for r in MATH_FUNCTIONALS if r.status === :values_off]) ||
        error("the names in the list `off` of known_differences.toml are not those with the status values_off in gen/status.txt")
    # How far the size of a known difference may move: that of a reference value is fixed, that of rounding is not.
    factor(kind) = kind in ("value", "atom") ? 2.0 : 10.0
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
    # The outputs of order 2, `nothing` where p is beyond the limits of f or, in 256 bits, an argument beyond the domain of a
    # function.
    function outputs_or_nothing(r, f, p)
        try
            return outputs(r, f, Val(2), p)
        catch err
            err isa Union{ArgumentError, DomainError} || rethrow()
            return nothing
        end
    end
    # The entries at `EXTREME` that are not finite, except where 256 bits have an infinite value or one beyond Float64; and in `seen`,
    # as kind "extreme", those that differ from 256 bits by more than `TOL` of themselves. An entry that is zero has a rounding
    # error of 256 bits instead, which 512 bits change.
    function check_extremes!(seen, r, f, big_f)
        out = String[]
        ins = which_inputs(r)
        for (j, p) in enumerate(EXTREME)
            # Points that differ only in inputs f does not take are one point.
            any(i -> length(EXTREME[i]) == length(p) && all(k -> EXTREME[i][k] == p[k], ins), 1:(j - 1)) && continue
            o = outputs_or_nothing(r, f, p)
            isnothing(o) && continue
            b = outputs_or_nothing(r, big_f, widen(p))
            more = nothing
            for key in sort!(collect(keys(o)); by = field_order), i in eachindex(o[key])
                if !isfinite(o[key][i])
                    (isnothing(b) || !(abs(b[key][i]) > floatmax(Float64))) && push!(out, "$key[$i] at extreme $j")
                    continue
                end
                (isnothing(b) || abs(b[key][i]) > floatmax(Float64)) && continue
                e = relative(o[key][i], b[key][i], largest(b, key))
                e <= TOL && continue
                isnothing(more) && (more = setprecision(() -> outputs_or_nothing(r, big_f, widen(p)), BigFloat, 512))
                isnothing(more) || abs(more[key][i] - b[key][i]) > big"1e-20" * abs(b[key][i]) || observe!(seen, "extreme", key, "extreme $j", e)
            end
        end
        return out
    end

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
        # Float64 has no value with all its digits below floatmin.
        (iszero(d) || max(abs(a), abs(b)) < floatmin(Float64)) && return big(0.0)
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

    # The point `p` with the component i of its input q moved by h.
    shifted(p, q, i, h) = ntuple(a -> a != q ? p[a] : p[a] isa Real ? p[a] + h : ntuple(b -> b == i ? p[a][b] + h : p[a][b], length(p[a])), 4)

    # The slope of the output `key[i]` from its values at the points moved by 2h, h, -h and -2h: the fourth-order difference when the
    # outer values are given, else the central one.
    slope(lo, up, down, far, key, i, h) = isnothing(lo) ? (up[key][i] - down[key][i]) / 2h : (-lo[key][i] + 8 * up[key][i] - 8 * down[key][i] + far[key][i]) / 12h

    # The largest relative difference between second derivatives and central differences of the first ones, with steps of `step` of the
    # input (1e-22 in 256 bits).
    function against_differences(r, f, p, w, at, l; step = big"1e-22")
        ins = which_inputs(r)
        o = outputs(r, f, Val(2), p)
        for q in ins, j in 1:w[q]
            x = entries(p[q])[j]
            h = (iszero(x) ? one(x) : abs(x)) * step
            first_at(c) = outputs(r, f, Val(1), shifted(p, q, j, c * h))
            lo, up, down, far = step isa Float64 ? (first_at(2), first_at(1), first_at(-1), first_at(-2)) : (nothing, first_at(1), first_at(-1), nothing)
            for a in ins
                a <= q || continue
                key = a == q ? "v2$(KEYS[a])2" : "v2$(KEYS[a])$(KEYS[q])"
                haskey(o, key) || continue
                m = largest(o, key)
                for i in 1:w[a]
                    a == q && i > j && continue
                    pos = a == q ? (i - 1) * w[a] - (i - 1) * (i - 2) ÷ 2 + (j - i + 1) : (i - 1) * w[q] + j
                    d = slope(lo, up, down, far, "v$(KEYS[a])", i, h)
                    abs(d - o[key][pos]) <= big"1e-18" * m && continue
                    note!(l, relative(d, o[key][pos], m), "$at $key[$pos]")
                end
            end
        end
        return nothing
    end

    # The differences of one functional beyond the tolerances: by kind and output, the largest size and the points.
    const Seen = Dict{Tuple{String, String}, Tuple{Float64, Vector{String}}}
    function observe!(seen::Seen, kind, output, at, size)
        s, points = get(seen, (kind, output), (0.0, String[]))
        at in points || push!(points, at)
        seen[(kind, output)] = (max(s, Float64(size)), points)
        return nothing
    end
    # What `seen` and the list of known differences disagree on: a difference that is not listed, is at another point or
    # has grown, and a listed one that has become smaller or is gone.
    function disagreements(name, seen::Seen, io; kinds = nothing)
        out = String[]
        for ((kind, output), (size, points)) in sort!(collect(seen); by = first)
            k = get(KNOWN, (name, kind, output), nothing)
            if isnothing(k)
                push!(out, "$kind $output of $(short(size)) is not listed")
                println(io, "{ name = \"$name\", kind = \"$kind\", output = \"$output\", points = [", join(("\"$p\"" for p in points), ", "), "], size = $(lowercase(short(size))), reason = \"\" },")
            elseif !issubset(points, k["points"])
                push!(out, "$kind $output differs at $(join(setdiff(points, k["points"]), ", ")) too")
            elseif size > factor(kind) * k["size"]
                push!(out, "$kind $output has grown from $(k["size"]) to $(short(size))")
            elseif size < k["size"] / factor(kind)
                push!(out, "$kind $output has shrunk from $(k["size"]) to $(short(size))")
            end
        end
        for (n, kind, output) in sort!(collect(keys(KNOWN)))
            n == name && (isnothing(kinds) || kind in kinds) && !haskey(seen, (kind, output)) && push!(out, "$kind $output is listed and does not differ")
        end
        return out
    end

    function check(r, io_entries, io_findings, io_unlisted)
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
        count_ = off = skipped = 0
        seen = Seen()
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
                        el <= TOL || (off += 1; observe!(seen, "value", key, "$set $j", el))
                    end
                    continue
                end
                if !haskey(o, key)
                    all(x -> iszero(x) || isnan(x), want) || (off += 1; note!(libxc, Inf, "$set $j $key missing"); observe!(seen, "value", key, "$set $j", Inf))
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
                    skipped += !isempty(want) && isnan(want[i])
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
                        off += 1
                        u = fraction(big(got[i]) - big(want[i]))
                        u <= NEGLIGIBLE ? observe!(seen, "small", key, "$set $j", u) : observe!(seen, "value", key, "$set $j", el)
                    end
                    if eb > TOL
                        u = fraction(big(got[i]) - big(exact[i]))
                        u <= NEGLIGIBLE ? observe!(seen, "small", key, "$set $j", u) : observe!(seen, "rounding", key, "$set $j", eb)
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
        for (j, p) in enumerate(EXTRA)
            r.inputs === :potential && break
            o, b = outputs(r, f, Val(2), p), outputs(r, big_f, Val(2), widen(p))
            for key in keys(o)
                finite &= all(isfinite, o[key])
                d = maximum(abs, big.(o[key]) .- b[key]) / largest(b, key)
                d <= FIELD_TOL || observe!(seen, "rounding", key, "extra $j", d)
            end
        end
        for (j, p) in enumerate(UNIFORM)
            r.inputs === :potential && break
            o, b = outputs(r, f, Val(1), p), outputs(r, big_f, Val(1), widen(p))
            # The entries of the channel that has particles, and the potential of the other.
            for key in keys(o), i in 1:(key == "vrho" ? length(o[key]) : 1)
                finite &= isfinite(o[key][i])
                d = Float64(abs(o[key][i] - b[key][i]))
                # An entry that is zero, or nearly, is known only to the rounding error of the energy at inputs of natural size.
                d * natural_input(key) <= 10 * NEGLIGIBLE && continue
                d /= Float64(abs(b[key][i]))
                d <= FIELD_TOL || observe!(seen, "rounding", key, "uniform $j", d)
            end
        end
        for (j, p) in enumerate(ONE_ELECTRON["points"])
            r.inputs === :potential && break
            o = outputs(r, f, Val(1), ((p[1], 0.0), (p[2], 0.0, 0.0), (p[3], 0.0), (p[4], 0.0)))
            for (i, key) in enumerate(("e", "vrho", "vsigma", "vlapl", "vtau"))
                want = ONE_ELECTRON["values"][string(r.name)][j][i]
                isnan(want) && continue
                d = o[key][1] - want
                # A difference that changes the energy per particle by less than 1e-12 Hartree does not count.
                abs(d * (1.0, p...)[i]) <= 1.0e-12 * (i == 1 ? 1.0 : p[1]) && continue
                el = abs(d / want)
                el <= TOL || observe!(seen, "atom", key, "atom $j", el)
            end
        end
        extremes = check_extremes!(seen, r, f, big_f)
        bad = disagreements(string(r.name), seen, io_unlisted)
        if !isempty(extremes)
            finite = false
            push!(bad, "not finite: $(join(extremes, ", "))")
        end
        lower_orders <= 1.0e-10 || push!(bad, "orders 0 and 1 differ from order 2 by $(short(lower_orders))")
        differences.value <= 1.0e-10 || push!(bad, "a second derivative is not that of the first: $(differences.at)")
        scatter.value <= 1.0e-10 || push!(bad, "the spins are not equivalent: $(scatter.at)")
        iszero(strict) || push!(bad, "$strict findings of StrictMode")
        rows = isempty(reference) || iszero(count_) ? "no" : "yes"
        status = !finite ? "not_finite" : !isempty(bad) ? "off" : string(r.name) in OFF ? "marked_off" : !isempty(seen) ? "known" : rows == "no" ? "no_rows" : "ok"
        iszero(skipped) || push!(bad, "$skipped stored values are NaN and not compared")
        note = join(bad, "; ")
        return (
            status, rows, count_, off, short(libxc.value), libxc.at, short(big1.value), big1.at, short(big2.value), big2.at, short(theirs.value),
            theirs.at, string(short(differences.value), " ", differences.at), string(short(scatter.value), " ", scatter.at), strict, round(compile; digits = 2),
            filesize(joinpath(GENERATED, FAMILY[string(r.file)], "$(r.file).jl")), round(time() - t0; digits = 1), note,
        )
    end

    # --- the check of the functionals that a push changed: Float64 only, no 256 bits ----------------------------------
    # The tolerance of the relations below: fourth-order differences have errors far below it.
    const RELATION_TOL = 1.0e-6
    # The step of the fourth-order differences, relative to the input: the truncation error is of the order of STEP^4 and the rounding
    # error of the order of eps(Float64) / STEP, both far below RELATION_TOL.
    const STEP = 2.0e-4
    # The polarized point at equal channels that has the same total inputs as the restricted point `p`.
    equal_channels(p) = (map(v -> (v / 2, v / 2), p[1]), (p[2] / 4, p[2] / 4, p[2] / 4), map(v -> (v / 2, v / 2), p[3]), map(v -> (v / 2, v / 2), p[4]))
    # The share of the restricted input q that each of its polarized components holds at equal channels: ρ, lapl and τ half, σ a quarter.
    channel_weight(q) = q == 2 ? 1 / 4 : 1 / 2

    # The largest relative difference between the outputs of order 2 at the restricted point `p` and those of the polarized point at equal
    # channels, combined by the chain rule: the polarized entries of each pair of inputs, weighted by the shares of their channels.
    function against_restricted(r, f, p, l, at)
        w = (2, 3, 2, 2)
        res, pol = outputs(r, f, Val(2), p), outputs(r, f, Val(2), equal_channels(p))
        note!(l, relative(pol["e"][1], res["e"][1], abs(res["e"][1])), "$at e")
        for key in keys(pol)
            key == "e" && continue
            total = 0.0
            for i in eachindex(pol[key])
                pairs = input_of(key, i, w)
                twice = order(key) == 2 && length(unique(first.(pairs))) == 1 && pairs[1][2] != pairs[2][2]
                total += (twice ? 2 : 1) * prod(channel_weight(q) for (q, _) in pairs) * pol[key][i]
            end
            note!(l, relative(total, res[key][1], largest(res, key)), "$at $key")
        end
        return nothing
    end

    # The largest relative difference between the first derivatives at `p` and central differences of the energy per volume.
    function against_energy(r, f, p, w, at, l)
        o = outputs(r, f, Val(1), p)
        volume(x) = outputs(r, f, Val(0), x)["e"][1] * sum(entries(x[1]))
        for q in which_inputs(r), j in 1:w[q]
            x = entries(p[q])[j]
            h = (iszero(x) ? 1.0 : abs(x)) * STEP
            d = try
                (-volume(shifted(p, q, j, 2h)) + 8 * volume(shifted(p, q, j, h)) - 8 * volume(shifted(p, q, j, -h)) + volume(shifted(p, q, j, -2h))) / 12h
            catch err
                err isa Union{ArgumentError, DomainError} || rethrow()      # a shifted input outside the domain
                continue
            end
            note!(l, relative(d, o["v$(KEYS[q])"][j], largest(o, "v$(KEYS[q])")), "$at v$(KEYS[q])[$j]")
        end
        return nothing
    end

    # The result of `check` for a functional that a push changed, with the checks of `check` that need no 256 bits: the stored values of
    # Libxc, the rows of the hydrogen atom, the relation between the restricted and the polarized outputs at equal channels, and the
    # relation between each output and the central differences of the one below it.
    function check_changed(r, io_entries, io_findings, io_unlisted)
        t0 = time()
        path = joinpath(MATH, "rows", "$(r.name).toml")
        reference = isfile(path) ? TOML.parsefile(path) : Dict{String, Any}()
        f = math_functional(Val(r.name), Float64)
        libxc, restricted, energy, differences = ntuple(_ -> Largest(), 4)
        count_ = off = 0
        seen = Seen()
        finite = true
        for (set, w, points) in SETS, (j, p) in enumerate(points)
            o = outputs(r, f, Val(2), p)
            n_points = length(points)
            for key in sort!(collect(keys(o)); by = field_order)
                finite &= all(isfinite, o[key])
                want = Float64[]
                if haskey(reference, set) && haskey(reference[set], key)
                    v = numbers(reference[set][key])
                    want = v[((j - 1) * (length(v) ÷ n_points) + 1):(j * (length(v) ÷ n_points))]
                end
                isempty(want) && continue
                for i in eachindex(o[key])
                    isnan(want[i]) && continue
                    count_ += 1
                    el = relative(o[key][i], want[i], maximum(x -> isnan(x) ? 0.0 : abs(x), want))
                    note!(libxc, el, "$set $j $key[$i]")
                    el > TOL || continue
                    off += 1
                    u = Float64(energy_fraction(big(o[key][i]) - big(want[i]), key, i, w, p, o["e"][1]))
                    u <= NEGLIGIBLE ? observe!(seen, "small", key, "$set $j", u) : observe!(seen, "value", key, "$set $j", el)
                end
            end
            r.inputs === :potential && continue
            set == "closed" && against_restricted(r, f, p, restricted, "$set $j")
            j <= 2 && against_energy(r, f, p, w, "$set $j", energy)
            j <= 2 && try
                against_differences(
                    r, f, p, w, "$set $j", differences; step = STEP
                )
            catch err
                err isa ArgumentError || rethrow()      # a shifted input outside the domain
            end
        end
        for (j, p) in enumerate(ONE_ELECTRON["points"])
            r.inputs === :potential && break
            o = outputs(r, f, Val(1), ((p[1], 0.0), (p[2], 0.0, 0.0), (p[3], 0.0), (p[4], 0.0)))
            for (i, key) in enumerate(("e", "vrho", "vsigma", "vlapl", "vtau"))
                want = ONE_ELECTRON["values"][string(r.name)][j][i]
                isnan(want) && continue
                d = o[key][1] - want
                # A difference that changes the energy per particle by less than 1e-12 Hartree does not count.
                abs(d * (1.0, p...)[i]) <= 1.0e-12 * (i == 1 ? 1.0 : p[1]) && continue
                el = abs(d / want)
                el <= TOL || observe!(seen, "atom", key, "atom $j", el)
            end
        end
        bad = disagreements(string(r.name), seen, io_unlisted; kinds = ("value", "small", "atom"))
        finite || push!(bad, "an entry is not finite at a point of the rows")
        for (l, what) in ((restricted, "the restricted outputs are not those of the polarized point at equal channels"), (energy, "a first derivative is not that of the energy"), (differences, "a second derivative is not that of the first"))
            l.value <= RELATION_TOL || push!(bad, "$what: $(l.at) by $(short(l.value))")
        end
        rows = isempty(reference) || iszero(count_) ? "no" : "yes"
        status = !finite ? "not_finite" : !isempty(bad) ? "off" : string(r.name) in OFF ? "marked_off" : !isempty(seen) ? "known" : rows == "no" ? "no_rows" : "ok"
        return (status, rows, count_, off, short(libxc.value), libxc.at, short(restricted.value), restricted.at, short(energy.value), energy.at, short(differences.value), differences.at, round(time() - t0; digits = 1), join(bad, "; "))
    end

    function run_all(files)
        mkpath(joinpath(DIR, "claims"))
        seconds, rss = LEAN ? (Inf, typemax(Int)) : (parse(Float64, get(ENV, "CHECK_SECONDS", "480")), parse(Int, get(ENV, "CHECK_RSS_MIB", "3000")))
        new_instances(METHODS)
        t0 = time()
        left = false
        io, io_entries, io_findings, io_unlisted = (open(joinpath(DIR, "$n-$(getpid()).tsv"), "a") for n in ("results", "entries", "findings", "unlisted"))
        failed = 0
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
                    Base.invokelatest((LEAN ? check_changed : check), r, io_entries, io_findings, io_unlisted)
                catch err
                    ("error", fill("-", 17)..., first(replace(sprint(showerror, err), r"\s+" => " "), 400))
                end
                if !(line[1] in ("ok", "no_rows", "known", "marked_off"))
                    failed += 1
                    println(r.name, " ", line[1], ": ", line[end])
                end
                write(io, join((r.name, r.file, group(r), r.libxc, r.id, r.inputs, line...), '\t') * "\n")
                flush(io)
            end
        end
        foreach(close, (io, io_entries, io_findings, io_unlisted))
        println(left ? "more left" : "nothing left", ", ", round(Int, time() - t0), " s, ", Sys.maxrss() >> 20, " MiB, ", failed, " functionals fail")
        return failed
    end

    # The math files of the functionals that the changed `paths` (relative to the repository root) belong to: a math file, a hint, a stored
    # reference row (named by the functional, its file or its Libxc name) or a generated file. A path that no longer exists, or that belongs to
    # no functional of the table, is skipped with a printed line.
    function changed_math_files(paths)
        root = dirname(pkgdir(PureXC))
        pattern = r"^PureXC/(?:math/(?:lda|gga|mgga|hyb|rows)|gen/hints|src/generated/(?:lda|gga|mgga|hyb))/([^/]+)\.(?:toml|jl)$"
        out = String[]
        for path in paths
            m = match(pattern, path)
            (isnothing(m) || !isfile(joinpath(root, path))) && continue
            r = findfirst(r -> m[1] in (string(r.name), string(r.file), string(r.libxc)), MATH_FUNCTIONALS)
            isnothing(r) && (println("skipped: $path belongs to no functional of the table"); continue)
            push!(out, string(MATH_FUNCTIONALS[r].file))
        end
        return sort!(unique(out))
    end

    function main(names)
        if LEAN
            files = changed_math_files(names[2:end])
            isempty(files) && return (println("no functional changed"); 0)
            over = length(files) - CHANGED_LIMIT
            over > 0 && println("$(length(files)) math files changed: the first $CHANGED_LIMIT are checked; the other $over are left to the run of check_generated.jl on a host before the push")
            return run_all(files[1:min(end, CHANGED_LIMIT)])
        end
        files = [r for r in MATH_FUNCTIONALS if r.name === r.file]
        all_files() = [string(r.file) for r in sort(files; by = r -> (findfirst(==(group(r)), ORDER), string(r.file)))]
        isempty(names) && return run_all(all_files())
        part = match(r"^(\d+)/(\d+)$", names[1])
        if isnothing(part)
            unknown = setdiff(names, [string(r.file) for r in files])
            isempty(unknown) || error("not a math file: $(join(unknown, ", ")); a variant is checked with its file")
            return run_all(names)
        end
        k, n = parse(Int, part[1]), parse(Int, part[2])
        return run_all(all_files()[k:n:end])
    end

    @strict_policy (:typestable, :noboxing)

end

iszero(CheckGenerated.main(ARGS[2:end])) || exit(1)
