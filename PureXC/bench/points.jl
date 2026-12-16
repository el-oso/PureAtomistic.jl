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

# The seed of the draw of a cell: functional `fi` and spin case `si` (their indices in the run's
# lists) at the precision `prec` ("Float64" or "Float32").
cell_seed(fi, si, prec) = SEED + 100 * fi + 10 * si + (prec == "Float32")

# The two populations of a functional and spin case on the oracle grid: points above the Float64
# thresholds, and the subset of those that stay above, and accepted, in Float32.
function grid_populations(PX, name, spin)
    f64, f32 = getfield(PX, Symbol(name))(Float64), getfield(PX, Symbol(name))(Float32)
    pts = Main.grid_points(PX.family(f64), spin)
    above = filter(p -> Main.is_above(p, Main.thresholds_of(f64)), pts)
    to32(p) = map(x -> x isa Tuple ? Float32.(x) : Float32(x), p)
    function ok32(p)
        q = to32(p)
        Main.is_above(q, Main.thresholds_of(f32)) || return false
        try
            PX.xc_derivatives(f32, Val(2), q...)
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

# The points pop[idx] as the arrays of the arm's inputs, in the type T: (ρ,), (ρ, σ) or (ρ, σ, τ),
# restricted as vectors and polarized as matrices of 2, 3 and 2 rows, one column per point.
function arrays(pop, idx, ::Type{T}, spin) where {T}
    nin = length(first(pop))
    spin === :restricted && return ntuple(j -> T[pop[i][j] for i in idx], nin)
    return ntuple(nin) do j
        a = Matrix{T}(undef, (2, 3, 2)[j], length(idx))
        for (c, i) in pairs(idx)
            a[:, c] .= pop[i][j]
        end
        a
    end
end
