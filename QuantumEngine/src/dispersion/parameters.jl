# The damping parameters of the functionals and the reference data in the form the kernels read.

# The first reference atom of each element among the 237, and C6 of every pair of reference atoms.
const _FIRST_REFERENCE = cumsum([1; D3_COUNTS[1:(end - 1)]])
const _C6 = [D3_C6_ROWS[max(p, q)][min(p, q)] for p in eachindex(D3_C6_ROWS), q in eachindex(D3_C6_ROWS)]

"""
    D3BJ{T}(s6, s8, a1, a2)
    D3BJ(s6, s8, a1, a2)

The four parameters of the D3(BJ) energy of a functional: the weights `s6` and `s8` of its two terms and the damping radius
`a1 R₀ + a2`, `a2` in bohr. [`d3_parameters`](@ref) gives those of a functional.
"""
struct D3BJ{T <: AbstractFloat}
    s6::T
    s8::T
    a1::T
    a2::T
    function D3BJ{T}(s6, s8, a1, a2) where {T}
        d3 = new{T}(s6, s8, a1, a2)
        all(isfinite, (d3.s6, d3.s8, d3.a1, d3.a2)) ||
            throw(ArgumentError(@msg("dispersion: the D3(BJ) parameters must be finite, got ($(Float64(d3.s6)), $(Float64(d3.s8)), $(Float64(d3.a1)), $(Float64(d3.a2)))")))
        return d3
    end
end
D3BJ(s6::Real, s8::Real, a1::Real, a2::Real) = D3BJ{float(promote_type(typeof(s6), typeof(s8), typeof(a1), typeof(a2)))}(s6, s8, a1, a2)

# The published parameters `(word, s6, s8, a1, a2)`: `hf` to `tpss` from S. Grimme, S. Ehrlich, L. Goerigk, J. Comput. Chem. 32, 1456 (2011),
# doi:10.1002/jcc.21759, `b2plyp` from L. Goerigk, S. Grimme, Phys. Chem. Chem. Phys. 13, 6670 (2011), doi:10.1039/c0cp02984j, both as
# QCEngine at 7e8427d0 lists them; `dsd_pbep86` from S. Kozuch, J. M. L. Martin, Phys. Chem. Chem. Phys. 13, 20104 (2011),
# doi:10.1039/c1cp22592h, the set that belongs to the functional's own coefficients of 2011; `mpw2plyp` from Table S3 of the supporting
# information of L. Goerigk et al., Phys. Chem. Chem. Phys. 19, 32184 (2017), doi:10.1039/c7cp04913g, which fitted s8, a1 and a2 at s6 = 0.66.
const _D3_PARAMETERS = (
    (:hf, 1.0, 0.9171, 0.3385, 2.883), (:pbe, 1.0, 0.7875, 0.4289, 4.4407), (:pbe0, 1.0, 1.2177, 0.4145, 4.8593),
    (:blyp, 1.0, 2.6996, 0.4298, 4.2359), (:b3lyp, 1.0, 1.9889, 0.3981, 4.4211), (:tpss, 1.0, 1.9435, 0.4535, 4.4752),
    (:b2plyp, 0.64, 0.9147, 0.3065, 5.057), (:dsd_pbep86, 0.418, 0.0, 0.0, 5.65), (:mpw2plyp, 0.66, 0.6223, 0.4105, 5.0136),
)

"""
    d3_parameters(word::Symbol, T = Float64) -> D3BJ{T}

The published D3(BJ) parameters of the method `word`: `:hf`, `:pbe`, `:pbe0`, `:blyp`, `:b3lyp`, `:tpss`, `:b2plyp`,
`:dsd_pbep86` or `:mpw2plyp`. Throws an `ArgumentError` for any other word: no functional takes the parameters of another one.
"""
function d3_parameters(word::Symbol, ::Type{T} = Float64) where {T <: AbstractFloat}
    for (w, s6, s8, a1, a2) in _D3_PARAMETERS
        w === word && return D3BJ{T}(s6, s8, a1, a2)
    end
    throw(ArgumentError(@msg("dispersion: no D3(BJ) parameters are known for the method $(word); give a D3BJ(s6, s8, a1, a2)")))
end
