# Written by gen/convert.jl: the generated functionals, one file per math file, and their table. Not to be edited.


"""
    MATH_FUNCTIONALS

The functionals generated from `PureXC/math/`: the `name` that [`math_functional`](@ref) takes, the public Libxc
name and number, the math `file`, and the `inputs`: `:lda`, `:gga`, `:mgga`; `:laplacian_tau` for (ρ, σ, lapl, τ);
`:laplacian` for the same call where the formula has no τ, so that the τ given is ignored completely; or `:potential`
for one evaluated by [`xc_potential`](@ref).
"""
const MATH_FUNCTIONALS = NamedTuple{(:name, :libxc, :id, :file, :inputs), Tuple{Symbol, String, Int, Symbol, Symbol}}[
]
