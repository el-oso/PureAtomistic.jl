# Chooses the node spacing h and the first index i0 of the double-exponential (DE2) radial grids
# of src/dft/radial.jl.
#
# The grid is r_i = exp(a x_i - e^{-x_i}), x_i = i h, for the N consecutive indices i0, ..., i0 + N - 1,
# with the weights w_i = h (a + e^{-x_i}) exp(3 a x_i - 3 e^{-x_i}) for ∫ F(r) r² dr. For each N and
# each `a` the rule is: of all h and i0, take the pair that minimizes the worst relative error
#     max over the test integrals T of |Σ w_i f_T(r_i) - I_T| / I_T
# over the fixed test set below, with no further constraint. The test integrals have closed forms:
#     exponentials   ∫ r^n e^{-ζ r} r² dr = (n + 2)! / ζ^(n+3),   n = 0, 1, 2,
#                    ζ = 0.1 · 10^(k/4), k = 0, ..., 12   (0.1 to 100 bohr⁻¹: diffuse tails to nuclear cusps),
#     Gaussians      ∫ e^{-α r²} r² dr = √π / (4 α^(3/2)),
#                    α = 0.1 · 10^(k/4), k = 0, ..., 16   (0.1 to 1000 bohr⁻²).
# The search is deterministic: h over the logarithmic grid H_GRID for every i0 in a window, then a
# golden-section refinement of h at the best i0 and its two neighbors.
#
# Usage:  julia de2_radial.jl search OUT.txt      writes the table of (N, a, h, i0, error)
#         julia de2_radial.jl show N a h i0       prints the error of every test integral

module DE2Scan

    using StrictMode: @strict_policy

    export NA, test_set, worst_error, search

    # The (N, a) pairs the SG-2-like (N = 75) and SG-3-like (N = 99) grids use.
    const NA = (
        (75, 2.2), (75, 2.4), (75, 2.5), (75, 2.6), (75, 3.2),
        (99, 2.1), (99, 2.4), (99, 2.6), (99, 2.7), (99, 2.8), (99, 3.0), (99, 3.2),
    )

    # (kind, n, ζ-or-α) of each test integral.
    function test_set(kgauss::Int = 16)
        s = Tuple{Int, Int, Float64}[]
        for k in 0:12, n in 0:2
            push!(s, (1, n, 0.1 * 10.0^(k / 4)))
        end
        for k in 0:kgauss
            push!(s, (2, 0, 0.1 * 10.0^(k / 4)))
        end
        return s
    end

    exact(t) = t[1] == 1 ? factorial(t[2] + 2) / t[3]^(t[2] + 3) : sqrt(pi) / (4 * t[3]^1.5)
    value(t, r) = t[1] == 1 ? r^t[2] * exp(-t[3] * r) : exp(-t[3] * r * r)

    # Error of every test integral for the grid (N, a, h, i0), relative to its exact value.
    function errors!(out::Vector{Float64}, set, n::Int, a::Float64, h::Float64, i0::Int)
        fill!(out, 0.0)
        for i in i0:(i0 + n - 1)
            x = i * h
            em = exp(-x)
            r = exp(a * x - em)
            w = h * (a + em) * exp(3 * a * x - 3 * em)
            for (k, t) in enumerate(set)
                out[k] += w * value(t, r)
            end
        end
        for (k, t) in enumerate(set)
            e = exact(t)
            out[k] = abs(out[k] - e) / e
        end
        return out
    end

    function worst_error(set, n::Int, a::Float64, h::Float64, i0::Int)
        out = Vector{Float64}(undef, length(set))
        errors!(out, set, n, a, h, i0)
        return maximum(out)
    end

    const H_GRID = exp.(range(log(0.03), log(0.4); length = 400))

    function search(set, n::Int, a::Float64)
        best = (Inf, 0.0, 0)
        cand = Tuple{Float64, Float64, Int}[]
        for i0 in -120:20, h in H_GRID
            # The first node must be inside 1e-12 bohr to 1 bohr and the last beyond 30 bohr.
            r1 = exp(a * i0 * h - exp(-i0 * h))
            rn = exp(a * (i0 + n - 1) * h - exp(-(i0 + n - 1) * h))
            (r1 < 1.0 && rn > 30.0) || continue
            push!(cand, (worst_error(set, n, a, h, i0), h, i0))
        end
        sort!(cand)
        # Golden-section refinement of h for the three best distinct i0.
        seen = Int[]
        for (_, h0, i0) in cand
            i0 in seen && continue
            push!(seen, i0)
            lo, hi = h0 * 0.97, h0 * 1.03
            g = (sqrt(5) - 1) / 2
            c, d = hi - g * (hi - lo), lo + g * (hi - lo)
            fc, fd = worst_error(set, n, a, c, i0), worst_error(set, n, a, d, i0)
            for _ in 1:60
                if fc < fd
                    hi, d, fd = d, c, fc
                    c = hi - g * (hi - lo)
                    fc = worst_error(set, n, a, c, i0)
                else
                    lo, c, fc = c, d, fd
                    d = lo + g * (hi - lo)
                    fd = worst_error(set, n, a, d, i0)
                end
            end
            h = (lo + hi) / 2
            e = worst_error(set, n, a, h, i0)
            e < best[1] && (best = (e, h, i0))
            length(seen) == 3 && break
        end
        return best
    end

    # Last statements: the policy checks the functions defined above it.
    @strict_policy (:typestable, :noboxing)

end # module DE2Scan

using .DE2Scan

if abspath(PROGRAM_FILE) == (@__FILE__)
    if ARGS[1] == "search"
        set = test_set()
        rows = Vector{Any}(undef, length(NA))
        Threads.@threads for k in eachindex(rows)
            n, a = NA[k]
            rows[k] = (n, a, search(set, n, a)...)
        end
        open(ARGS[2], "w") do io
            for (n, a, e, h, i0) in rows
                println(io, n, " ", a, " ", repr(h), " ", i0, " ", e)
            end
        end
        foreach(println, rows)
    elseif ARGS[1] == "show"
        n, a, h, i0 = parse(Int, ARGS[2]), parse(Float64, ARGS[3]), parse(Float64, ARGS[4]), parse(Int, ARGS[5])
        set = test_set()
        out = zeros(length(set))
        DE2Scan.errors!(out, set, n, a, h, i0)
        for (t, e) in zip(set, out)
            println(t, " ", e)
        end
    end
end
