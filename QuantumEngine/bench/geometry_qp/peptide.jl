# Tetraglycine, H-(NH-CH2-CO)4-OH (C8H14N4O5, 31 atoms), as a fully extended β-strand
# (φ = −120°, ψ = 120°, ω = 180°) built by a Z-matrix.
#
# The backbone bond lengths and angles are the glycine values of Engh and Huber, Acta Cryst. A47,
# 392 (1991), Tables A.2a and A.2b as reproduced in the PROCHECK manual, Appendix A:
#
#   N–CA 1.451 Å, CA–C 1.516 Å, C=O 1.231 Å, C–N 1.329 Å;
#   N–CA–C 112.5°, CA–C–N 116.4°, CA–C=O 120.8°, C–N–CA 120.6°.
#
# O=C–N follows from the planarity of the peptide group (122.8°; the table gives 123.0°). Engh and
# Huber tabulate no terminal groups and no hydrogens with these atom types, so the following are
# conventional values, not theirs: N–H 1.01 Å, C–H 1.09 Å, O–H 0.97 Å, C–OH 1.36 Å; the angles
# C–N–H 119.7° (amide, planar), 109.5° at the sp3 N, CA and the angle C–O–H 107°; CA–C–OH 116.4°.
module Tetraglycine

export ENGH_HUBER_BONDS, ENGH_HUBER_ANGLES, build, xyz, dihedral, angle, distance

const R_N_CA = 1.451
const R_CA_C = 1.516
const R_C_O = 1.231
const R_C_N = 1.329
const A_N_CA_C = 112.5
const A_CA_C_N = 116.4
const A_CA_C_O = 120.8
const A_C_N_CA = 120.6
const PHI = -120.0
const PSI = 120.0
const OMEGA = 180.0

const R_N_H = 1.01
const R_C_H = 1.09
const R_O_H = 0.97
const R_C_OH = 1.36
const A_C_N_H = 119.7
const A_TETRAHEDRAL = 109.5
const A_C_O_H = 107.0

# The Engh–Huber glycine values the test of the builder compares with, as (kind, value).
const ENGH_HUBER_BONDS = (N_CA = R_N_CA, CA_C = R_CA_C, C_O = R_C_O, C_N = R_C_N)
const ENGH_HUBER_ANGLES = (N_CA_C = A_N_CA_C, CA_C_N = A_CA_C_N, CA_C_O = A_CA_C_O, C_N_CA = A_C_N_CA)

const Vec = NTuple{3, Float64}

_sub(a::Vec, b::Vec) = (a[1] - b[1], a[2] - b[2], a[3] - b[3])
_add(a::Vec, b::Vec) = (a[1] + b[1], a[2] + b[2], a[3] + b[3])
_scale(s, a::Vec) = (s * a[1], s * a[2], s * a[3])
_dot(a::Vec, b::Vec) = a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
_cross(a::Vec, b::Vec) = (a[2] * b[3] - a[3] * b[2], a[3] * b[1] - a[1] * b[3], a[1] * b[2] - a[2] * b[1])
_unit(a::Vec) = _scale(1 / sqrt(_dot(a, a)), a)

distance(a::Vec, b::Vec) = sqrt(_dot(_sub(a, b), _sub(a, b)))

"The angle `a`–`b`–`c` in degrees."
angle(a::Vec, b::Vec, c::Vec) = acosd(_dot(_unit(_sub(a, b)), _unit(_sub(c, b))))

"The IUPAC dihedral angle of the chain `a`–`b`–`c`–`d` in degrees."
function dihedral(a::Vec, b::Vec, c::Vec, d::Vec)
    b1, b2, b3 = _sub(b, a), _sub(c, b), _sub(d, c)
    n1, n2 = _cross(b1, b2), _cross(b2, b3)
    return rad2deg(atan(sqrt(_dot(b2, b2)) * _dot(b1, n2), _dot(n1, n2)))
end

# The atom `d` at distance `r` from `c`, with the angle `b`–`c`–`d` of `θ` degrees and the dihedral
# `a`–`b`–`c`–`d` of `φ` degrees.
function _place(a::Vec, b::Vec, c::Vec, r, θ, φ)
    bc = _unit(_sub(c, b))
    n = _unit(_cross(_sub(b, a), bc))
    m = _cross(n, bc)
    d = (-r * cosd(θ), r * sind(θ) * cosd(φ), r * sind(θ) * sind(φ))
    return _add(c, _add(_scale(d[1], bc), _add(_scale(d[2], m), _scale(d[3], n))))
end

"""
    build() -> (elements, positions)

The element symbols and the positions (Å) of the 31 atoms of tetraglycine, in the order: N, CA, C, O
of each residue with its hydrogens after the heavy atoms of the residue, and the C-terminal hydroxyl
oxygen and hydrogen last.
"""
function build()
    el = String[]
    X = Vec[]
    add!(e, p) = (push!(el, e); push!(X, p); length(el))
    N = Int[]
    CA = Int[]
    C = Int[]
    for i in 1:4
        if i == 1
            push!(N, add!("N", (0.0, 0.0, 0.0)))
            push!(CA, add!("C", (R_N_CA, 0.0, 0.0)))
            push!(C, add!("C", (R_N_CA - R_CA_C * cosd(A_N_CA_C), R_CA_C * sind(A_N_CA_C), 0.0)))
        else
            push!(N, add!("N", _place(X[N[i - 1]], X[CA[i - 1]], X[C[i - 1]], R_C_N, A_CA_C_N, PSI)))
            push!(CA, add!("C", _place(X[CA[i - 1]], X[C[i - 1]], X[N[i]], R_N_CA, A_C_N_CA, OMEGA)))
            push!(C, add!("C", _place(X[C[i - 1]], X[N[i]], X[CA[i]], R_CA_C, A_N_CA_C, PHI)))
        end
        add!("O", _place(X[N[i]], X[CA[i]], X[C[i]], R_C_O, A_CA_C_O, PSI - 180))
        for s in (120.0, -120.0)
            add!("H", _place(X[C[i]], X[N[i]], X[CA[i]], R_C_H, A_TETRAHEDRAL, s))
        end
        if i == 1
            for s in (60.0, -60.0)
                add!("H", _place(X[C[1]], X[CA[1]], X[N[1]], R_N_H, A_TETRAHEDRAL, s))
            end
        else
            add!("H", _place(X[CA[i - 1]], X[C[i - 1]], X[N[i]], R_N_H, A_C_N_H, 0.0))
        end
    end
    oh = add!("O", _place(X[N[4]], X[CA[4]], X[C[4]], R_C_OH, A_CA_C_N, PSI))
    add!("H", _place(X[CA[4]], X[C[4]], X[oh], R_O_H, A_C_O_H, 180.0))
    return el, X
end

"The xyz text (Å) of tetraglycine."
function xyz()
    el, X = build()
    io = IOBuffer()
    println(io, length(el))
    println(io, "tetraglycine, extended")
    for (e, p) in zip(el, X)
        println(io, e, " ", p[1], " ", p[2], " ", p[3])
    end
    return String(take!(io))
end

end
