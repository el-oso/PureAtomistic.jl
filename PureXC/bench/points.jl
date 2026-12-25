# The functionals and points of the speed bench's cells, shared by `libxc_speed.jl` and the
# code-shape items (`PureXC/test/codeshape_tests.jl`). The population functions call the oracle grid
# (`PureXC/test/libxc/grid.jl`), which the including script loads into `Main`; `PX` is the PureXC
# module.
using Random: Xoshiro

# New functionals go at the end: a cell's seed follows its position here, and the reference-time
# cache is keyed by cell name.
const FUNCTIONALS = (
    "lda_x", "lda_c_pw", "lda_c_pw_mod", "lda_c_vwn", "lda_c_vwn_rpa", "pbe_x", "pbe_c", "pbe",
    "b88_x", "lyp_c", "b3lyp", "b2plyp", "lda_c_pz", "p86_c", "mpw91_x", "dsd_pbep86", "mpw2plyp",
    "tpss_x", "tpss_c", "tpss", "scan_x", "scan_c", "scan", "m06l_x", "m06l_c", "m06l", "m062x_x", "m062x_c", "m062x", "wb97x_d", "wb97m_v", "pbe_vdw", "b88_vdw",
)
const SEED = 20261121

# The generated functionals that are a potential without an energy (`xc_potential`). Their one order is 1, of which vrho alone
# is evaluated.
const POTENTIALS = ("tih_xc", "lb_x", "lbm_x", "bj06_x", "rpp09_x", "tb09_x", "prhg07_prp10_2d_x")

# The family of a functional for its grid points, and whether it takes the Laplacian.
function point_family(PX, f)
    f isa PX.MathPotential || return PX.family(f), f isa PX.AbstractLaplacianMGGA
    sigma, lapl, _ = PX._math_potential_inputs(f)
    return lapl ? :mgga : sigma ? :gga : :lda, lapl
end

# The seed of the draw of a cell: functional `fi` and spin case `si` (their indices in the run's
# lists) at the precision `prec` ("Float64" or "Float32").
cell_seed(fi, si, prec) = SEED + 100 * fi + 10 * si + (prec == "Float32")

# The number of a functional that seeds its draws: its position in FUNCTIONALS, and for a generated functional 1000 plus
# its Libxc number, which does not move when others are added.
function functional_index(PX, name)
    fi = findfirst(==(name), FUNCTIONALS)
    return isnothing(fi) ? 1000 + generated_row(PX, name).id : fi
end

# The row of `MATH_FUNCTIONALS` of a generated functional.
function generated_row(PX, name)
    i = findfirst(r -> string(r.name) == name, PX.MATH_FUNCTIONALS)
    isnothing(i) && error("unknown functional ", name)
    return PX.MATH_FUNCTIONALS[i]
end

# The functional `name` in the number type T: that of FUNCTIONALS, written by hand, where the name is there, else the
# generated one.
bench_functional(PX, name, ::Type{T}) where {T} =
    name in FUNCTIONALS ? getfield(PX, Symbol(name))(T) : PX.math_functional(Val(Symbol(name)), T)

# The values of q = ∇²n/(4 (3π²)^(2/3) n^(5/3)) of the points of a functional of the Laplacian, polarized those of each
# channel with (6π²)^(2/3), taken in turn from point to point.
const GRID_Q = (-1.0, -0.1, 0.0, 0.1, 0.5, 1.0, 3.0)
_laplacian(n::Real, q) = 4 * cbrt(3 * pi^2)^2 * cbrt(n)^5 * q
_laplacian(n::Tuple, q) = map(m -> 4 * cbrt(6 * pi^2)^2 * cbrt(m)^5 * q, n)
with_laplacian(pts) = [(p[1], p[2], _laplacian(p[1], GRID_Q[mod1(i, length(GRID_Q))]), p[3]) for (i, p) in enumerate(pts)]

# The thresholds of f for `Main.is_above`. A `MathMix` has those of its terms.
_thresholds(PX, f) = f isa PX.MathMix ? Main.thresholds_of(f.semilocal) : last(point_family(PX, f)) ? (; f.thresholds, tau = f.tau_threshold) : f isa PX.MathPotential ? f.thresholds : Main.thresholds_of(f)

# The two populations of a functional and spin case on the oracle grid: points above the Float64
# thresholds, and the subset of those that stay above, and accepted, in Float32. A functional of the Laplacian has it as
# the third input of the grid points of a meta-GGA (`with_laplacian`).
function grid_populations(PX, name, spin)
    f64, f32 = bench_functional(PX, name, Float64), bench_functional(PX, name, Float32)
    fam, laplacian = point_family(PX, f64)
    without(p) = laplacian ? (p[1], p[2], p[4]) : p
    pts = Main.grid_points(fam, spin)
    t64, t32 = _thresholds(PX, f64), _thresholds(PX, f32)
    above = filter(p -> Main.is_above(p, t64), pts)
    laplacian && (above = with_laplacian(above))
    to32(p) = map(x -> x isa Tuple ? Float32.(x) : Float32(x), p)
    function ok32(p)
        q = to32(p)
        Main.is_above(without(q), t32) || return false
        try
            f32 isa PX.MathPotential ? PX.xc_potential(f32, q...) : PX.xc_derivatives(f32, Val(2), q...)
        catch err
            err isa ArgumentError || rethrow()
            return false
        end
        return true
    end
    return (; f64 = above, f32 = filter(ok32, above), grid = length(pts))
end

# `npoints` draws from `pop` as the arrays of the arm's inputs, in the type T.
draw(pop, npoints, ::Type{T}, spin, seed) where {T} = arrays(pop, rand(Xoshiro(seed), eachindex(pop), npoints), T, spin)

# A digest of the points a cell draws: the population, the seed of the draw and, through the seed, the functional and the
# spin case (FNV-1a over 64-bit words, the same on every machine and Julia version).
function points_digest(pop, seed)
    word(h, v) = xor(h, reinterpret(UInt64, Float64(v))) * 0x00000100000001b3
    fold(h, x::Tuple) = foldl(fold, x; init = h)
    fold(h, x::Real) = word(h, x)
    return string(foldl(fold, pop; init = word(0xcbf29ce484222325, seed)); base = 16, pad = 16)
end

# The points pop[idx] as the arrays of the arm's inputs, in the type T: (ρ,), (ρ, σ), (ρ, σ, τ) or (ρ, σ, lapl, τ),
# restricted as vectors and polarized as matrices of 2 rows, for σ 3, one column per point.
function arrays(pop, idx, ::Type{T}, spin) where {T}
    nin = length(first(pop))
    spin === :restricted && return ntuple(j -> T[pop[i][j] for i in idx], nin)
    return ntuple(nin) do j
        a = Matrix{T}(undef, (2, 3, 2, 2)[j], length(idx))
        for (c, i) in pairs(idx)
            a[:, c] .= pop[i][j]
        end
        a
    end
end
