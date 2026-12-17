# Generator of the vdW-DF kernel table `src/nlc/data/vdw_kernel_table.txt`.
#
#     julia --project=PureXC/test PureXC/test/scans/vdw_kernel_generator.jl > PureXC/src/nlc/data/vdw_kernel_table.txt
#
# The kernel φ(d, d′) is tabulated by Chebyshev series on two regions (the evaluator of
# `src/nlc/vdw_kernel.jl` documents the regions and their variables):
#
#   small: S = d + d′ < SMALL_S. G(S, w) = φ + (2/π) ln S on S ∈ [0, SMALL_S], w = ((d − d′)/S)² ∈ [0, 1],
#          from 128-bit BigFloat evaluations of `VdWKernelReference` (Float64 loses up to eight digits
#          when both arguments are small).
#   large: S ≥ SMALL_S and d′ < ASYMPTOTE_D, with d = max, d′ = min. ψ = φ R, R = d²(d² + d′²)(1 + d′²),
#          on x = ln d ∈ [ln LARGE_D0, ln LARGE_D1], y = ln(1 + d′) ∈ [0, ln(1 + ASYMPTOTE_D)], in
#          patches, from Float64 evaluations.

include(joinpath(@__DIR__, "vdw_kernel_reference.jl"))

module VdWKernelGenerator

    using StrictMode: @strict_policy
    using ..VdWKernelReference: Config, kernel_phi, default_config

    const SMALL_S = 1.0
    const ASYMPTOTE_D = 24.0
    const LARGE_D0 = 0.5
    const LARGE_D1 = 200.0
    const NS = 10
    const NW = 16
    const NL = 14

    """
        Layout

    The patch edges of the large region (`xedges` in x = ln d, `yedges` in y = ln(1 + d′)).
    """
    struct Layout
        xedges::Vector{Float64}
        yedges::Vector{Float64}
    end

    function default_layout(; xwidth = 0.5, ywidth = 0.41)
        x0 = log(LARGE_D0)
        x1 = log(LARGE_D1)
        y1 = log1p(ASYMPTOTE_D)
        return Layout(collect(range(x0, x1; length = ceil(Int, (x1 - x0) / xwidth) + 1)), collect(range(0.0, y1; length = ceil(Int, y1 / ywidth) + 1)))
    end

    # Chebyshev nodes of the first kind on [-1, 1]: cos(π (2k − 1) / 2n), k = 1…n.
    cheb_nodes(::Type{T}, n::Int) where {T <: AbstractFloat} = [cospi(T(2k - 1) / (2n)) for k in 1:n]

    # Coefficients c_j of Σ c_j T_j through the values `f` at the nodes of `cheb_nodes`.
    function cheb_coeffs(f::AbstractVector{T}) where {T <: AbstractFloat}
        n = length(f)
        c = zeros(T, n)
        for j in 0:(n - 1), k in 1:n
            c[j + 1] += f[k] * cospi(T(j) * (2k - 1) / (2n))
        end
        c .*= T(2) / n
        c[1] /= 2
        return c
    end

    # Coefficients c[j, k] of Σ c_jk T_j(s) T_k(t) from values `f[a, b]` at (node a, node b).
    function cheb_coeffs2(f::AbstractMatrix{T}) where {T <: AbstractFloat}
        c = similar(f)
        for b in axes(f, 2)
            c[:, b] = cheb_coeffs(f[:, b])
        end
        for a in axes(c, 1)
            c[a, :] = cheb_coeffs(c[a, :])
        end
        return c
    end

    const BIG_CONFIG = Config(:gl, 16, 0.0, 3.0, 24, 1.5, 1.0e7)

    # G(S, w) = φ + (2/π) ln S evaluated in the type `T` (BigFloat at 128 bits for the table), as Float64.
    function small_value(::Type{T}, S::Float64, w::Float64) where {T <: AbstractFloat}
        Sb = T(S)
        r = sqrt(T(w))
        return Float64(kernel_phi(Sb * (1 + r) / 2, Sb * (1 - r) / 2, BIG_CONFIG) + 2 / T(π) * log(Sb))
    end

    # ψ = φ R at d = e^x, d′ = e^y − 1 in Float64.
    function large_value(x::Float64, y::Float64)
        d = exp(x)
        dp = expm1(y)
        return kernel_phi(d, dp, default_config(Float64)) * large_scale(d, dp)
    end

    large_scale(d, dp) = d^2 * (d^2 + dp^2) * (1 + dp^2)

    # Node values of the small region as a matrix [S node, w node].
    function small_nodes()
        s = [SMALL_S * (1 + t) / 2 for t in cheb_nodes(Float64, NS)]
        w = [(1 + t) / 2 for t in cheb_nodes(Float64, NW)]
        return s, w
    end

    function small_table(; nthreads = Threads.nthreads())
        s, w = small_nodes()
        f = Matrix{Float64}(undef, NS, NW)
        Threads.@threads :dynamic for ij in 1:(NS * NW)
            j, i = fldmod1(ij, NS)
            f[i, j] = setprecision(() -> small_value(BigFloat, s[i], w[j]), BigFloat, 128)
        end
        return cheb_coeffs2(f)
    end

    function patch_nodes(lo::Float64, hi::Float64, n::Int)
        return [lo + (hi - lo) * (1 + t) / 2 for t in cheb_nodes(Float64, n)]
    end

    function large_patch(xlo, xhi, ylo, yhi)
        xs = patch_nodes(xlo, xhi, NL)
        ys = patch_nodes(ylo, yhi, NL)
        f = Matrix{Float64}(undef, NL, NL)
        for b in 1:NL, a in 1:NL
            f[a, b] = large_value(xs[a], ys[b])
        end
        return cheb_coeffs2(f)
    end

    function large_table(layout::Layout)
        nx = length(layout.xedges) - 1
        ny = length(layout.yedges) - 1
        out = Vector{Matrix{Float64}}(undef, nx * ny)
        Threads.@threads :dynamic for p in 1:(nx * ny)
            iy, ix = fldmod1(p, nx)
            out[p] = large_patch(layout.xedges[ix], layout.xedges[ix + 1], layout.yedges[iy], layout.yedges[iy + 1])
        end
        return out
    end

    # The table file: a header of the region constants, the small coefficients, the large edges and the
    # large coefficients, one number per line with the shortest round-tripping decimal form.
    function write_table(io::IO, layout::Layout = default_layout())
        sc = small_table()
        lc = large_table(layout)
        println(io, "# vdW-DF kernel table; regenerate with test/scans/vdw_kernel_generator.jl")
        println(io, "small ", NS, ' ', NW, ' ', SMALL_S)
        for v in sc
            println(io, v)
        end
        println(io, "large ", NL, ' ', length(layout.xedges), ' ', length(layout.yedges), ' ', ASYMPTOTE_D, ' ', LARGE_D0, ' ', LARGE_D1)
        for v in layout.xedges
            println(io, v)
        end
        for v in layout.yedges
            println(io, v)
        end
        for patch in lc, v in patch
            println(io, v)
        end
        return nothing
    end

    @strict_policy (:typestable, :noboxing)

end

if abspath(PROGRAM_FILE) == (@__FILE__)
    VdWKernelGenerator.write_table(stdout)
end
