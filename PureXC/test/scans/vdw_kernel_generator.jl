# Quadrature values of the vdW-DF kernel in the variables of the table `src/nlc/data/vdw_kernel_table.bin`
# (`vdw_kernel_hermite.jl` writes it), and the Chebyshev series of the small region that supplies that
# table's small-region nodes.
#
#     julia --project=PureXC/test PureXC/test/scans/vdw_kernel_generator.jl > PureXC/test/scans/data/vdw_kernel_small_series.txt
#
#   small: S = d + d′ < SMALL_S. G(S, w) = φ + (2/π) ln S on S ∈ [0, SMALL_S], w = ((d − d′)/S)² ∈ [0, 1],
#          from 128-bit BigFloat evaluations of `VdWKernelReference` (Float64 loses up to eight digits
#          when both arguments are small), as a Chebyshev series NS × NW.
#   large: S ≥ SMALL_S and d′ < ASYMPTOTE_D, with d = max, d′ = min. ψ = φ R, R = d²(d² + d′²)(1 + d′²),
#          on x = ln d ∈ [ln LARGE_D0, ln LARGE_D1], y = ln(1 + d′) ∈ [0, ln(1 + ASYMPTOTE_D)], from
#          Float64 evaluations.

isdefined(@__MODULE__, :VdWKernelReference) || include(joinpath(@__DIR__, "vdw_kernel_reference.jl"))

module VdWKernelGenerator

    using StrictMode: @strict_policy
    using ..VdWKernelReference: Config, kernel_phi, default_config

    const SMALL_S = 1.0
    const ASYMPTOTE_D = 24.0
    const LARGE_D0 = 0.5
    const LARGE_D1 = 200.0
    const NS = 10
    const NW = 16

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

    # The series file: a header and the coefficients, one number per line with the shortest round-tripping
    # decimal form.
    function write_table(io::IO)
        println(io, "# Chebyshev series of G(S, w) = phi + (2/pi) ln S for S in [0, smax], w in [0, 1]; regenerate with test/scans/vdw_kernel_generator.jl")
        println(io, "small ", NS, ' ', NW, ' ', SMALL_S)
        for v in small_table()
            println(io, v)
        end
        return nothing
    end

    @strict_policy (:typestable, :noboxing)

end

if abspath(PROGRAM_FILE) == (@__FILE__)
    VdWKernelGenerator.write_table(stdout)
end
