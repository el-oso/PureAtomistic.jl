# Generator of the Hermite kernel table `src/nlc/data/vdw_kernel_table.bin` read by `src/nlc/vdw_kernel.jl`.
#
#     julia -t4 --project=PureXC/test PureXC/test/scans/vdw_kernel_hermite.jl PureXC/src/nlc/data/vdw_kernel_table.bin
#
# Each region is a uniform grid of biquintic Hermite cells. A node carries the nine numbers
# ∂ᵃ_u ∂ᵇ_v f h_u^a h_v^b, a, b = 0, 1, 2, stored with a fastest (grid units, so the interpolant uses
# the numbers as they are).
#
#   large: ψ = φ R, R = d²(d² + d′²)(1 + d′²), on x = ln d ∈ [x0, x1], y = ln(1 + d′) ∈ [0, ln(1 + dasym)].
#          The nodes are the quadrature of `vdw_kernel_reference.jl` in Float64, differentiated by
#          PureTaylor in both variables (Float64 and 128-bit BigFloat agree to 1e-13 relative in all nine
#          derivatives at the test node (x, y) = (1.3, 1.1)).
#   cont:  ψ on u = 1/d² ∈ [0, e^(−2 x1)] and the same y range, above d = e^x1, where the quadrature is
#          noise-limited. ψ(u, y) is the cubic in u through ψ at d = e^x1 / 1.5^k, k = 0…3 (the nodes of
#          the quadrature in y), whose derivatives in y are those of the quadrature.
#   small: G(S, w) = φ + (2/π) ln S on S ∈ [0, smax], w = ((d − d′)/S)² ∈ [0, 1], from the Chebyshev
#          series of `data/vdw_kernel_small_series.txt` (the quadrature in 128-bit BigFloat costs minutes
#          per node when differentiated twice in both variables). The series is differentiated by its
#          coefficients.
#
# File layout, little-endian 8-byte words: the magic number, the header (ns, nw, smax, x0, x1, nx, ny, nu,
# nyc, dasym), then the nodes of small, large and cont.

isdefined(@__MODULE__, :VdWKernelReference) || include(joinpath(@__DIR__, "vdw_kernel_reference.jl"))
isdefined(@__MODULE__, :VdWKernelGenerator) || include(joinpath(@__DIR__, "vdw_kernel_generator.jl"))

module VdWKernelHermite

    using PureTaylor: variable, coefficient
    using StrictMode: @strict_policy
    using ..VdWKernelReference: kernel_phi, default_config
    using ..VdWKernelGenerator: small_value

    const MAGIC = 20261217.0
    const SMALL_PATH = joinpath(@__DIR__, "data", "vdw_kernel_small_series.txt")
    const NS = 40
    const NW = 40
    const NX = 320
    const NY = 260
    const NU = 2
    const NYC = 320
    const SMAX = 1.0
    const DASYM = 24.0
    const X0 = log(0.5)
    const X1 = log(200.0)
    const Y1 = log1p(DASYM)
    const STEP = log(1.5)

    # ---- the large region ----

    # The functions of the quadrature take any argument type, so the policy checks only the concrete
    # signatures below; the Taylor arithmetic through the reference is not strict-checked, as for the
    # reference itself.

    # ∂ᵃ_x ∂ᵇ_y ψ for a, b = 0, 1, 2 at (x, y), a fastest; ψ = φ R at d = e^x, d′ = e^y − 1.
    function large_node(x, y)
        xt = variable(Val(2), Val(4), Val(1), x, 1.0)
        yt = variable(Val(2), Val(4), Val(2), y, 1.0)
        d = exp(xt)
        dp = expm1(yt)
        ψ = kernel_phi(d, dp, default_config(Float64)) * (d^2 * (d^2 + dp^2) * (1 + dp^2))
        return _nine(ψ)
    end

    # The nine derivatives ∂ᵃ ∂ᵇ, a fastest, of a Taylor number in two variables of unit seed scale.
    function _nine(f)
        return (
            _derivative(f, 0, 0), _derivative(f, 1, 0), _derivative(f, 2, 0),
            _derivative(f, 0, 1), _derivative(f, 1, 1), _derivative(f, 2, 1),
            _derivative(f, 0, 2), _derivative(f, 1, 2), _derivative(f, 2, 2),
        )
    end

    # ∂ᵃ_u ∂ᵇ_v of a Taylor number in two variables of unit seed scale: a! b! c_ab.
    _derivative(f, a::Int, b::Int) = Float64(factorial(a) * factorial(b)) * coefficient(f, (a, b))

    # The derivatives of ψ at y = 0 (d′ = 0), where the quadrature has no derivatives in y: ψ is analytic
    # in y, so the values at the Chebyshev nodes of [0, EDGE_Y] interpolate it, and the interpolant is
    # differentiated at 0.
    const EDGE_Y = 0.3
    const EDGE_M = 14

    # P(0), dP/dy(0) and d²P/dy²(0) of the Chebyshev interpolant through the values `f` at the nodes y_k.
    function edge_derivatives(f::Vector{Float64})
        m = length(f)
        c = zeros(m)
        for j in 0:(m - 1), k in 1:m
            c[j + 1] += f[k] * cospi(j * (2k - 1) / (2m))
        end
        c .*= 2 / m
        c[1] /= 2
        d1 = chebyshev_derivative(c)
        d2 = chebyshev_derivative(d1)
        atm1(v) = sum(v[k] * (-1.0)^(k - 1) for k in eachindex(v))
        s = 2 / EDGE_Y
        return (atm1(c), s * atm1(d1), s^2 * atm1(d2))
    end

    # ∂ᵃ_x ∂ᵇ_y ψ at (x, 0), a fastest.
    function large_edge_node(x)
        ys = [EDGE_Y * (1 + cospi((2k - 1) / (2 * EDGE_M))) / 2 for k in 1:EDGE_M]
        nodes = [large_node(x, y) for y in ys]
        e0 = edge_derivatives([n[1] for n in nodes])
        e1 = edge_derivatives([n[2] for n in nodes])
        e2 = edge_derivatives([n[3] for n in nodes])
        return (e0[1], e1[1], e2[1], e0[2], e1[2], e2[2], e0[3], e1[3], e2[3])
    end

    # ---- the continuation ----

    # The y-derivatives of order 0, 1, 2 of ψ at d = e^(x1 − k STEP), k = 0…3, at y.
    function cont_y_derivatives(y)
        node = iszero(y) ? large_edge_node : (x -> large_node(x, y))
        n1 = node(X1)
        n2 = node(X1 - STEP)
        n3 = node(X1 - 2 * STEP)
        n4 = node(X1 - 3 * STEP)
        return ((n1[1], n1[4], n1[7]), (n2[1], n2[4], n2[7]), (n3[1], n3[4], n3[7]), (n4[1], n4[4], n4[7]))
    end

    # The abscissas v_k = e^(−2 (x1 − (k − 1) STEP)) of the cubic.
    cont_abscissas() = ntuple(k -> exp(-2 * (X1 - (k - 1) * STEP)), Val(4))

    # Derivatives of order a = 0, 1, 2 at u of the Lagrange polynomial of node k.
    function lagrange_derivatives(k::Int, u)
        v = cont_abscissas()
        ck = 1.0
        for j in 1:4
            j == k || (ck *= v[k] - v[j])
        end
        f0 = 1.0
        f1 = 0.0
        f2 = 0.0
        for j in 1:4
            j == k && continue
            f2 = f2 * (u - v[j]) + 2 * f1
            f1 = f1 * (u - v[j]) + f0
            f0 *= u - v[j]
        end
        return (f0 / ck, f1 / ck, f2 / ck)
    end

    # Σ_k L_k^(a-1)(u) p_k[b], the (a-1)-th derivative in u of the cubic through the y-derivatives p of order b-1.
    @inline function _mix(p, a::Int, b::Int, u)
        return lagrange_derivatives(1, u)[a] * p[1][b] + lagrange_derivatives(2, u)[a] * p[2][b] +
            lagrange_derivatives(3, u)[a] * p[3][b] + lagrange_derivatives(4, u)[a] * p[4][b]
    end

    # ∂ᵃ_u ∂ᵇ_y ψ for a, b = 0, 1, 2 at (u, y), a fastest.
    function cont_node(u, y)
        p = cont_y_derivatives(y)
        return (
            _mix(p, 1, 1, u), _mix(p, 2, 1, u), _mix(p, 3, 1, u),
            _mix(p, 1, 2, u), _mix(p, 2, 2, u), _mix(p, 3, 2, u),
            _mix(p, 1, 3, u), _mix(p, 2, 3, u), _mix(p, 3, 3, u),
        )
    end

    # ---- the small region ----

    struct SmallSeries
        n1::Int
        n2::Int
        smax::Float64
        c::Matrix{Float64}
    end

    function read_small_series(path::AbstractString)
        lines = filter(l -> !isempty(l) && !startswith(l, '#'), readlines(path))
        head = split(lines[1])
        n1 = parse(Int, head[2])
        n2 = parse(Int, head[3])
        return SmallSeries(n1, n2, parse(Float64, head[4]), reshape([parse(Float64, l) for l in lines[2:end]], n1, n2))
    end

    # Coefficients of the derivative of Σ c_k T_k (the order-0 coefficient is the plain coefficient of T_0).
    function chebyshev_derivative(c::AbstractVector{Float64})
        n = length(c)
        a = zeros(n)
        for k in (n - 1):-1:2
            a[k] = (k + 1 <= n - 1 ? a[k + 2] : 0.0) + 2 * k * c[k + 1]
        end
        n >= 2 && (a[1] = (n >= 3 ? a[3] / 2 : 0.0) + c[2])
        return a
    end

    function derivative_columns(c::Matrix{Float64})
        out = similar(c)
        for b in axes(c, 2)
            out[:, b] = chebyshev_derivative(c[:, b])
        end
        return out
    end

    derivative_rows(c::Matrix{Float64}) = Matrix(derivative_columns(Matrix(c'))')

    # `fma`, not `muladd`: the table is compared with its regeneration bit for bit, so the rounding
    # must not depend on whether the platform fuses the multiply and add.
    function clenshaw(c::AbstractVector{Float64}, t::Float64)
        b1 = 0.0
        b2 = 0.0
        for k in length(c):-1:2
            b1, b2 = fma(2t, b1, c[k] - b2), b1
        end
        return fma(t, b1, c[1] - b2)
    end

    function series_value(c::Matrix{Float64}, s::Float64, t::Float64)
        col = [clenshaw(c[:, b], s) for b in axes(c, 2)]
        return clenshaw(col, t)
    end

    # ∂ᵃ_S ∂ᵇ_w G for a, b = 0, 1, 2 at (S, w), a fastest.
    function small_node(ser::SmallSeries, S::Float64, w::Float64)
        s = 2 * S / ser.smax - 1
        t = 2 * w - 1
        out = zeros(9)
        ca = ser.c
        for a in 0:2
            cb = ca
            for b in 0:2
                out[3b + a + 1] = series_value(cb, s, t) * (2 / ser.smax)^a * 2.0^b
                cb = derivative_rows(cb)
            end
            ca = derivative_columns(ca)
        end
        return ntuple(m -> out[m], Val(9))
    end

    # ---- the grids ----

    function store!(out::Vector{Float64}, node::NTuple{9, Float64}, i::Int, j::Int, n1::Int, hu::Float64, hv::Float64)
        o = 9 * (i + (n1 + 1) * j)
        for m in 1:9
            out[o + m] = node[m] * hu^((m - 1) % 3) * hv^((m - 1) ÷ 3)
        end
        return nothing
    end

    function small_data(ser::SmallSeries, n1::Int, n2::Int)
        out = Vector{Float64}(undef, 9 * (n1 + 1) * (n2 + 1))
        hu = ser.smax / n1
        hv = 1.0 / n2
        for j in 0:n2, i in 0:n1
            # The series is analytic at S = 0 and w = 0; the nodes at 0 are its values there.
            store!(out, small_node(ser, i * hu, j * hv), i, j, n1, hu, hv)
        end
        return out
    end

    # The values f at the nodes with S > 0 and w < 1, replaced by the 128-bit quadrature (Float64 rounding of
    # the exact value); the series supplies the derivatives and the edges S = 0 and w = 1, where the quadrature
    # takes the d′ = 0 path or the S -> 0 limit.
    function small_exact_values!(out, n1, n2)
        hu = SMAX / n1
        hv = 1.0 / n2
        Threads.@threads :dynamic for ij in 1:(n1 * n2)
            j, i = fldmod1(ij, n1)
            out[9 * (i + (n1 + 1) * (j - 1)) + 1] = setprecision(() -> small_value(BigFloat, i * hu, (j - 1) * hv), BigFloat, 128)
        end
        return out
    end

    # The nodes of the large grid: ∂ᵃ_x ∂ᵇ_y ψ at the grid point (i, j) of an n1 × n2 grid.
    function large_grid_node(i, j, n1, n2)
        x = X0 + i * ((X1 - X0) / n1)
        return j == 0 ? large_edge_node(x) : large_node(x, j * (Y1 / n2))
    end

    function large_data(n1::Int, n2::Int)
        out = Vector{Float64}(undef, 9 * (n1 + 1) * (n2 + 1))
        hu = (X1 - X0) / n1
        hv = Y1 / n2
        Threads.@threads :dynamic for j in 0:n2
            for i in 0:n1
                store!(out, large_grid_node(i, j, n1, n2), i, j, n1, hu, hv)
            end
        end
        return out
    end

    # The nodes of rows `js` of the continuation grid written into `out` (the whole grid in layout).
    function cont_rows!(out::Vector{Float64}, n1::Int, n2::Int, js::AbstractUnitRange{Int})
        umax = exp(-2 * X1)
        hu = umax / n1
        hv = Y1 / n2
        Threads.@threads :dynamic for j in js
            for i in 0:n1
                store!(out, cont_node(i * hu, j * hv), i, j, n1, hu, hv)
            end
        end
        return out
    end

    cont_data(n1::Int, n2::Int) = cont_rows!(Vector{Float64}(undef, 9 * (n1 + 1) * (n2 + 1)), n1, n2, 0:n2)

    function write_table(io::IO, nx::Int = NX, ny::Int = NY)
        write(io, MAGIC)
        for v in (NS, NW, SMAX, X0, X1, nx, ny, NU, NYC, DASYM)
            write(io, Float64(v))
        end
        write(io, small_exact_values!(small_data(read_small_series(SMALL_PATH), NS, NW), NS, NW))
        write(io, large_data(nx, ny))
        write(io, cont_data(NU, NYC))
        return nothing
    end

    @strict_policy (:typestable, :noboxing)

end

if abspath(PROGRAM_FILE) == (@__FILE__)
    nx = length(ARGS) > 1 ? parse(Int, ARGS[2]) : VdWKernelHermite.NX
    ny = length(ARGS) > 2 ? parse(Int, ARGS[3]) : VdWKernelHermite.NY
    open(io -> VdWKernelHermite.write_table(io, nx, ny), ARGS[1], "w")
end
