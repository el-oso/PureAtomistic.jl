# A deterministic molecular-like grid with a density of atom-centered exponentials, for the nonlocal
# benchmarks, in the plain text format of the ERKALE driver: one point per line,
#
#     x y z w n sigma
#
# in atomic units, with w the full quadrature weight, n the density and sigma = |∇n|². Lines
# starting with '#' are comments.
#
# Atoms sit on a cubic lattice of spacing `spacing`; each has `nrad` radial shells (Gauss-Chebyshev
# of the second kind on the Becke map r = ξ (1 + x)/(1 - x)) and `nang` points of a Fibonacci sphere
# of equal weights. The weight of a point is the atom's radial and angular weight times that atom's
# share of the density at the point, so the weights sum to the integral of the density's support
# once. The density of atom A is n_A(r) = c exp(-2 ζ_A |r - R_A|), with ∇n_A analytic, so that n spans
# many decades along the radial shells.
module NLCGrid

using StrictMode: @strict_policy

# The two benchmark sizes: about 5 000 and about 20 000 points with density at or above 1e-13.
const SIZES = (small = (nrad = 32, nang = 50), large = (nrad = 63, nang = 100))

struct Grid
    r::Matrix{Float64}      # 3 × N
    w::Vector{Float64}
    n::Vector{Float64}
    sigma::Vector{Float64}
end

Base.length(g::Grid) = length(g.w)

# Fibonacci sphere: `m` unit vectors of equal weight 4π/m.
function sphere(m)
    golden = pi * (3 - sqrt(5.0))
    return [(
            sqrt(1 - z * z) * cos(golden * (k - 1)),
            sqrt(1 - z * z) * sin(golden * (k - 1)),
            z,
        ) for (k, z) in enumerate(1 - (2k - 1) / m for k in 1:m)]
end

# Gauss-Chebyshev (second kind) nodes and weights on the Becke map: the points r_i and the weights
# of ∫ r² f(r) dr.
function radial(nrad, ξ)
    out = Vector{NTuple{2, Float64}}(undef, nrad)
    for i in 1:nrad
        θ = i * pi / (nrad + 1)
        x = cos(θ)
        r = ξ * (1 + x) / (1 - x)
        drdx = 2ξ / (1 - x)^2
        wx = pi / (nrad + 1) * sin(θ)^2 / sqrt(1 - x * x)
        out[i] = (r, wx * drdx * r * r)
    end
    return out
end

"""
    molecular_grid(; lattice = (2, 2, 1), spacing = 3.0, nrad = 25, nang = 50)

The grid of `prod(lattice)` atoms with `nrad × nang` points each, before the removal of points whose
density underflows to zero.
"""
function molecular_grid(; lattice = (2, 2, 1), spacing = 3.0, nrad = 25, nang = 50)
    atoms = [(spacing * (i - 1), spacing * (j - 1), spacing * (k - 1)) for i in 1:lattice[1], j in 1:lattice[2], k in 1:lattice[3]]
    zeta = [0.9 + 0.1 * mod(a, 4) for a in eachindex(atoms)]
    dirs = sphere(nang)
    shells = radial(nrad, 2.0)
    npts = length(atoms) * nrad * nang
    r = Matrix{Float64}(undef, 3, npts)
    wraw = Vector{Float64}(undef, npts)
    p = 0
    for (a, R) in enumerate(atoms), (rad, wr) in shells, d in dirs
        p += 1
        for c in 1:3
            r[c, p] = R[c] + rad * d[c]
        end
        wraw[p] = wr * 4pi / nang
    end
    n = zeros(npts)
    gx = zeros(npts)
    gy = zeros(npts)
    gz = zeros(npts)
    own = zeros(Int, npts)
    p = 0
    for a in eachindex(atoms), _ in shells, _ in dirs
        p += 1
        own[p] = a
    end
    for q in 1:npts, (a, R) in enumerate(atoms)
        dx, dy, dz = r[1, q] - R[1], r[2, q] - R[2], r[3, q] - R[3]
        dist = sqrt(dx * dx + dy * dy + dz * dz)
        na = exp(-2 * zeta[a] * dist)
        n[q] += na
        if dist > 0
            f = -2 * zeta[a] * na / dist
            gx[q] += f * dx
            gy[q] += f * dy
            gz[q] += f * dz
        end
    end
    w = similar(wraw)
    for q in 1:npts
        R = atoms[own[q]]
        dx, dy, dz = r[1, q] - R[1], r[2, q] - R[2], r[3, q] - R[3]
        share = n[q] > 0 ? exp(-2 * zeta[own[q]] * sqrt(dx * dx + dy * dy + dz * dz)) / n[q] : 0.0
        w[q] = wraw[q] * share
    end
    sigma = [gx[q]^2 + gy[q]^2 + gz[q]^2 for q in 1:npts]
    keep = findall(q -> n[q] > 0 && w[q] > 0, 1:npts)
    return Grid(r[:, keep], w[keep], n[keep], sigma[keep])
end

"""
    write_grid(path, grid)

Write `grid` in the text format above; every number is printed with the digits that read back to the
same Float64.
"""
function write_grid(path::AbstractString, g::Grid)
    open(path, "w") do io
        println(io, "# x y z w n sigma (atomic units)")
        for q in 1:length(g)
            println(io, g.r[1, q], ' ', g.r[2, q], ' ', g.r[3, q], ' ', g.w[q], ' ', g.n[q], ' ', g.sigma[q])
        end
    end
    return path
end

"""
    read_grid(path) -> Grid

Read a grid file written by [`write_grid`](@ref) or any file of the format above.
"""
function read_grid(path::AbstractString)
    rows = Vector{NTuple{6, Float64}}()
    for line in eachline(path)
        s = strip(line)
        (isempty(s) || startswith(s, '#')) && continue
        f = split(s)
        length(f) == 6 || throw(ArgumentError("grid file $path: expected 6 columns, got $(length(f)): $s"))
        push!(rows, ntuple(i -> parse(Float64, f[i]), Val(6)))
    end
    N = length(rows)
    return Grid(
        Float64[rows[q][c] for c in 1:3, q in 1:N], [rows[q][4] for q in 1:N], [rows[q][5] for q in 1:N], [rows[q][6] for q in 1:N],
    )
end

"""
    density_decades(grid) -> Float64

The number of decades the density of `grid` spans.
"""
density_decades(g::Grid) = log10(maximum(g.n) / minimum(g.n))

@strict_policy (:typestable, :noboxing)

end
