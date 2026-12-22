# The D3(BJ) energy, its gradient and its Hessian. With `r` the distance of two atoms and `R = R_A + R_B` the sum of their scaled covalent radii:
#
#     CN_A  = Σ_B 1/(1 + exp(−16 (R/r − 1)))
#     w_k   = exp(−4 (CN_A − CN_k)²) / Σ_l exp(−4 (CN_A − CN_l)²)          over the reference atoms k of the element of A
#     C6_AB = Σ_kl w_k w_l C6_kl,   C8_AB = q C6_AB,   q = 3 √Q_A √Q_B
#     E     = −Σ_{A<B} C6_AB g(r),   g = s6/(r⁶ + f⁶) + s8 q/(r⁸ + f⁸),   f = a1 √q + a2
#
# The weight of a pair of reference atoms, `exp(−4 [(CN_A − CN_k)² + (CN_B − CN_l)²])` normalized over all pairs, is the product of the
# two atoms' weights, so each atom's are formed once.
#
# The number type `S` of the positions is that of the parameters or a first-order Taylor number over it; the Hessian is the gradient of the latter.

const _MAX_REFERENCES = maximum(D3_COUNTS)

# The type of the parameters for positions of type `S`.
_parameter_type(::Type{S}) where {S <: AbstractFloat} = S
_parameter_type(::Type{Taylor{N, 1, M, T, L}}) where {N, M, T <: AbstractFloat, L} = T

# The value and the derivative of `f(x, args...)`, a number or a tuple of numbers, a function of one variable, from its Taylor series: at a Taylor number `x` of
# first order the series is taken to second order at the value of `x` and evaluated there.
@inline _value_slope(f::F, x, args::Vararg{Any, M}) where {F, M} = _at(f(_series_point(x), args...), x)
@inline _series_point(x::AbstractFloat) = variable(Val(1), Val(1), Val(1), x)
@inline _series_point(x::Taylor{N, 1}) where {N} = variable(Val(1), Val(2), Val(1), value(x))
@inline _at(s::Tuple, x) = map(t -> _at(t, x), s)
@inline _at(s::Taylor, ::AbstractFloat) = (s.c[1], s.c[2])
@inline function _at(s::Taylor, x::Taylor)
    h = x - value(x)
    return s.c[1] + s.c[2] * h, s.c[2] + 2 * s.c[3] * h
end

# The contribution of a neighbor at the distance `r` to a coordination number. Its exponent has no lower limit at short distance, nor that of a reference weight far
# from the reference, so both take `exp`: `PureTaylor.fast_exp` is defined for arguments down to −85 in Float32 and −700 in Float64 only.
@inline _neighbor(r, R) = 1 / (1 + exp(-16 * (R / r - 1)))

# `g(r)` of one pair.
@inline function _damped(r, s6, s8q, f6, f8)
    r2 = r * r
    r6 = r2 * r2 * r2
    return s6 / (r6 + f6) + s8q / (r6 * r2 + f8)
end

# The normalized weights of the `m` reference atoms at the coordination number `x`, 0 beyond them. `d0` is the smallest squared distance to a reference:
# with it in the exponents the ratios are the same, and the sum is at least 1 however far `x` lies from every reference.
@inline function _reference_weights(x, m::Int, references::NTuple{_MAX_REFERENCES, T}, d0::T) where {T}
    e = ntuple(l -> l <= m ? exp(-4 * ((x - references[l])^2 - d0)) : zero(x), Val(_MAX_REFERENCES))
    scale = 1 / +(e...)
    return map(w -> w * scale, e)
end

"""
    D3Workspace{S}(mol::Molecule; hessian = false)

The buffers of [`dispersion_energy!`](@ref), [`dispersion_gradient!`](@ref) and [`dispersion_hessian!`](@ref) for the atoms of `mol`, a few numbers per atom and element of the
molecule and one per pair of atoms, with the reference data of their elements in the type of the parameters. `hessian = true` adds the buffers that `dispersion_hessian!` needs. `S` is the number type of the calculation, `Float64` or `Float32`. After an energy or a gradient `ws.coordination` holds the coordination numbers and
`ws.energies` the energy per atom, half of each pair's (Ha).

Ghost atoms take no part. Throws an `ArgumentError` naming an element above radon, for which there are no reference data.
"""
struct D3Workspace{S <: Real, T <: AbstractFloat}
    Z::Vector{Int}                                      # 0 for a ghost
    first::Vector{Int}                                  # the first reference atom of the element among all
    count::Vector{Int}                                  # the number of its reference atoms
    kind::Vector{Int}                                   # the number of the element in `elements`
    elements::Vector{Int}                               # the elements of the molecule, each once
    references::Vector{NTuple{_MAX_REFERENCES, T}}      # their coordination numbers
    root::Vector{T}                                     # √√(C8/C6) of the pair with itself: `√(C8/C6)` of a pair is the product of two
    radii::Vector{T}
    positions::Vector{SVector{3, S}}
    coordination::Vector{S}
    weights::Vector{SVector{_MAX_REFERENCES, S}}        # of the reference atoms of each atom, 0 beyond their number
    slopes::Vector{SVector{_MAX_REFERENCES, S}}         # their derivatives in the coordination number
    c6::Matrix{SVector{_MAX_REFERENCES, S}}             # element × atom `j`: `Σ_l w_l C6_kl` for the reference atoms `k` of the element
    c6_slopes::Matrix{SVector{_MAX_REFERENCES, S}}      # the same with the derivatives of the weights of `j`
    pull::Vector{S}                                     # ∂E/∂CN
    neighbor_slopes::Vector{S}                          # of each pair `j < i`, in the order of the loops: the derivative of its term in the coordination numbers over the distance
    energies::Vector{S}
    series::Vector{D3Workspace{Taylor{1, 1, 1, T, 2}, T}}   # one element for the Hessian, or none
    G::Matrix{S}
end

function D3Workspace{S}(mol::Molecule; hessian::Bool = false) where {S <: AbstractFloat}
    R = Taylor{1, 1, 1, S, 2}
    series = D3Workspace{R, S}[]
    hessian && push!(series, _d3_workspace(R, mol, D3Workspace{R, S}[]))
    return _d3_workspace(S, mol, series)
end

"""
    check_elements(mol::Molecule)

Throws an `ArgumentError` naming the first atom of `mol` whose element has no D3 reference data: one above radon. A calculation calls it before its SCF.
"""
function check_elements(mol::Molecule)
    for (i, a) in enumerate(mol.atoms)
        a.ghost || a.Z <= length(D3_COUNTS) ||
            throw(ArgumentError(@msg("dispersion: there are no D3 reference data for $(a.symbol) (atom $(i), Z = $(a.Z)); they end at Z = $(length(D3_COUNTS))")))
    end
    return nothing
end

function _d3_workspace(::Type{S}, mol::Molecule, series) where {S}
    T = _parameter_type(S)
    n = length(mol.atoms)
    Z, first, count = zeros(Int, n), zeros(Int, n), zeros(Int, n)
    references, root, radii = fill(ntuple(_ -> zero(T), Val(_MAX_REFERENCES)), n), zeros(T, n), zeros(T, n)
    check_elements(mol)
    for (i, a) in enumerate(mol.atoms)
        a.ghost && continue
        p, m = _FIRST_REFERENCE[a.Z], D3_COUNTS[a.Z]
        Z[i], first[i], count[i] = a.Z, p, m
        references[i] = ntuple(k -> k <= m ? T(D3_CN[p + k - 1]) : zero(T), Val(_MAX_REFERENCES))
        # `C8/C6 = 3 √Q_A √Q_B`, with `Q` of an element from its `⟨r⁴⟩/⟨r²⟩`.
        root[i] = sqrt(sqrt(3 * sqrt(sqrt(a.Z) * D3_R4R2[a.Z] / 2) * sqrt(sqrt(a.Z) * D3_R4R2[a.Z] / 2)))
        radii[i] = 4 * D3_COVALENT_RADII[a.Z] * ANGSTROM_TO_BOHR / 3
    end
    elements = sort!(unique(filter(!iszero, Z)))
    kind = [iszero(z) ? 0 : searchsortedfirst(elements, z) for z in Z]
    V = SVector{_MAX_REFERENCES, S}
    return D3Workspace{S, T}(
        Z, first, count, kind, elements, references, root, radii, zeros(SVector{3, S}, n), zeros(S, n), zeros(V, n), zeros(V, n),
        zeros(V, length(elements), n), zeros(V, length(elements), n),
        zeros(S, n), zeros(S, n * (n - 1) ÷ 2), zeros(S, n), series, zeros(S, 3, n),
    )
end

# Takes the positions of `mol` into the workspace, after checking that its atoms are those the workspace was made for.
function _load_positions!(ws::D3Workspace{S}, mol::Molecule) where {S <: AbstractFloat}
    n = length(ws.Z)
    length(mol.atoms) == n || throw(DimensionMismatch(@msg("dispersion: the D3Workspace was made for $(n) atoms, the molecule has $(length(mol.atoms))")))
    for (i, a) in enumerate(mol.atoms)
        ws.Z[i] == (a.ghost ? 0 : a.Z) || throw(ArgumentError(@msg("dispersion: the D3Workspace was made for another element at atom $(i)")))
        ws.positions[i] = SVector{3, S}(a.position)
    end
    return nothing
end

# The vector from atom `j` to atom `i` and its length.
@inline function _separation(ws::D3Workspace, i::Int, j::Int)
    d = ws.positions[i] - ws.positions[j]
    r2 = d[1] * d[1] + d[2] * d[2] + d[3] * d[3]
    iszero(value(r2)) && throw(ArgumentError(@msg("dispersion: atoms $(j) and $(i) lie at the same place")))
    return d, sqrt(r2)
end

# The coordination numbers at the loaded positions and, with `slopes`, the derivatives of the terms of every pair.
function _coordination!(ws::D3Workspace{S}, slopes::Bool) where {S}
    fill!(ws.coordination, zero(S))
    pair = 0
    for i in eachindex(ws.Z), j in 1:(i - 1)
        pair += 1
        (iszero(ws.Z[i]) || iszero(ws.Z[j])) && continue
        _, r = _separation(ws, i, j)
        if slopes
            c, slope = _value_slope(_neighbor, r, ws.radii[i] + ws.radii[j])
            ws.neighbor_slopes[pair] = slope / r
        else
            c = _neighbor(r, ws.radii[i] + ws.radii[j])
        end
        ws.coordination[i] += c
        ws.coordination[j] += c
    end
    return nothing
end

# The weights of the reference atoms and, with `slopes`, their derivatives.
function _weights!(ws::D3Workspace{S, T}, slopes::Bool) where {S, T}
    for i in eachindex(ws.Z)
        iszero(ws.Z[i]) && continue
        x, m, references = ws.coordination[i], ws.count[i], ws.references[i]
        d0 = typemax(T)
        for k in 1:m
            d0 = min(d0, (value(x) - references[k])^2)
        end
        if slopes
            w = _value_slope(_reference_weights, x, m, references, d0)
            ws.weights[i], ws.slopes[i] = SVector(map(first, w)), SVector(map(last, w))
        else
            ws.weights[i] = SVector(_reference_weights(x, m, references, d0))
        end
    end
    return nothing
end

# C6 of the reference atoms `p` and `q`, counted over all elements.
@inline _reference_c6(::Type{T}, p::Int, q::Int) where {T} = T(_C6[q, p])

# `Σ_l v_l C6_kl` over the reference atoms `l` of atom `j`, for each reference atom `k` of the element `z`.
@inline function _contract_c6(ws::D3Workspace{S, T}, z::Int, j::Int, v::SVector{_MAX_REFERENCES, S}) where {S, T}
    p0, q0, m = _FIRST_REFERENCE[z] - 1, ws.first[j] - 1, D3_COUNTS[z]
    return SVector(
        ntuple(Val(_MAX_REFERENCES)) do k
            c = zero(S)
            if k <= m
                for l in 1:ws.count[j]
                    c += _reference_c6(T, p0 + k, q0 + l) * v[l]
                end
            end
            c
        end
    )
end

# The table of C6 against the weights of every atom, for the elements of the molecule: with it C6 of a pair is one product of two short vectors.
function _contract_table!(ws::D3Workspace, slopes::Bool)
    for j in eachindex(ws.Z)
        iszero(ws.Z[j]) && continue
        for (e, z) in pairs(ws.elements)
            ws.c6[e, j] = _contract_c6(ws, z, j, ws.weights[j])
            slopes && (ws.c6_slopes[e, j] = _contract_c6(ws, z, j, ws.slopes[j]))
        end
    end
    return nothing
end

@inline _product(a::SVector{_MAX_REFERENCES}, b::SVector{_MAX_REFERENCES}) = +(ntuple(k -> a[k] * b[k], Val(_MAX_REFERENCES))...)

# C6 of the pair.
@inline _pair_c6_value(ws::D3Workspace, i::Int, j::Int) = _product(ws.weights[i], ws.c6[ws.kind[i], j])

# C6 of the pair and its derivatives in the two coordination numbers.
@inline function _pair_c6(ws::D3Workspace, i::Int, j::Int)
    c6 = ws.c6[ws.kind[i], j]
    return _product(ws.weights[i], c6), _product(ws.slopes[i], c6), _product(ws.weights[i], ws.c6_slopes[ws.kind[i], j])
end

# The arguments of `_damped` for the pair.
@inline function _pair_parameters(ws::D3Workspace, d3::D3BJ, i::Int, j::Int)
    radius = ws.root[i] * ws.root[j]
    q = radius * radius
    f = d3.a1 * radius + d3.a2
    f2 = f * f
    f6 = f2 * f2 * f2
    return d3.s6, d3.s8 * q, f6, f6 * f2
end

# The energy of the loaded positions; with `G` also its gradient, added to `G`.
function _dispersion!(G::Union{Nothing, AbstractMatrix}, ws::D3Workspace{S}, d3::D3BJ) where {S}
    _coordination!(ws, !isnothing(G))
    _weights!(ws, !isnothing(G))
    _contract_table!(ws, !isnothing(G))
    fill!(ws.energies, zero(S))
    fill!(ws.pull, zero(S))
    for i in eachindex(ws.Z), j in 1:(i - 1)
        (iszero(ws.Z[i]) || iszero(ws.Z[j])) && continue
        d, r = _separation(ws, i, j)
        args = _pair_parameters(ws, d3, i, j)
        if isnothing(G)
            c6 = _pair_c6_value(ws, i, j)
            g = _damped(r, args...)
        else
            c6, di, dj = _pair_c6(ws, i, j)
            g, slope = _value_slope(_damped, r, args...)
            ws.pull[i] -= di * g
            ws.pull[j] -= dj * g
            _add_force!(G, i, j, -c6 * slope / r, d)
        end
        e = -c6 * g / 2
        ws.energies[i] += e
        ws.energies[j] += e
    end
    # `∂E/∂CN` of every atom is complete, so the coordination numbers take one more sweep over the pairs.
    if !isnothing(G)
        pair = 0
        for i in eachindex(ws.Z), j in 1:(i - 1)
            pair += 1
            (iszero(ws.Z[i]) || iszero(ws.Z[j])) && continue
            _add_force!(G, i, j, (ws.pull[i] + ws.pull[j]) * ws.neighbor_slopes[pair], ws.positions[i] - ws.positions[j])
        end
    end
    E = zero(S)
    for e in ws.energies
        E += e
    end
    return E
end

# `f d` to atom `i` and its negative to atom `j` of `G` (`3 × natom`), through its axes.
@inline function _add_force!(G::AbstractMatrix, i::Int, j::Int, f, d::SVector{3})
    o1, o2 = firstindex(G, 1) - 1, firstindex(G, 2) - 1
    for k in 1:3
        G[o1 + k, o2 + i] += f * d[k]
        G[o1 + k, o2 + j] -= f * d[k]
    end
    return nothing
end

"""
    dispersion_energy!(ws::D3Workspace{S}, d3::D3BJ{S}, mol) -> S

The D3(BJ) energy of `mol` (Ha) with the parameters `d3`, the two-body energy of S. Grimme, S. Ehrlich and L. Goerigk (2011) over all pairs of atoms, without a cutoff. Allocates
nothing.

Throws a `DimensionMismatch` or an `ArgumentError` when `ws` was made for other atoms, and an `ArgumentError` for two atoms at one place.
"""
function dispersion_energy!(ws::D3Workspace{S}, d3::D3BJ{S}, mol::Molecule) where {S <: AbstractFloat}
    _load_positions!(ws, mol)
    return _dispersion!(nothing, ws, d3)
end

"""
    dispersion_energy(d3::D3BJ{T}, mol) -> T

[`dispersion_energy!`](@ref) on a workspace of its own.
"""
dispersion_energy(d3::D3BJ{T}, mol::Molecule) where {T} = dispersion_energy!(D3Workspace{T}(mol), d3, mol)

"""
    dispersion_gradient!(G, ws::D3Workspace{S}, d3::D3BJ{S}, mol) -> E

Add the nuclear gradient of the D3(BJ) energy to `G` (`3 × natom`, Ha/bohr, indexed through its axes) and return the energy. The derivatives of the pair terms in the
distance and of the weights in the coordination numbers come from Taylor series of one variable; the coordination numbers enter through `∂E/∂CN` in one sweep over the pairs. Allocates
nothing. Errors as for [`dispersion_energy!`](@ref), and a `DimensionMismatch` for a `G` of another size.
"""
function dispersion_gradient!(G::AbstractMatrix, ws::D3Workspace{S}, d3::D3BJ{S}, mol::Molecule) where {S <: AbstractFloat}
    n = length(ws.Z)
    size(G) == (3, n) || throw(DimensionMismatch(@msg("dispersion: G must be 3 × $(n), got $(size(G, 1)) × $(size(G, 2))")))
    _load_positions!(ws, mol)
    return _dispersion!(G, ws, d3)
end

"""
    dispersion_hessian!(H, ws::D3Workspace{S}, d3::D3BJ{S}, mol) -> H

Add the second derivatives of the D3(BJ) energy to `H` (`3N × 3N`, Ha/bohr², indexed through its axes; coordinate `3(a − 1) + k` is component `k` of
atom `a`): column `x` is the gradient on positions that carry a first-order Taylor series along the coordinate `x`. Allocates nothing. `ws` is made
with `hessian = true`, another throws an `ArgumentError`. Errors as for [`dispersion_gradient!`](@ref).
"""
function dispersion_hessian!(H::AbstractMatrix, ws::D3Workspace{S}, d3::D3BJ{S}, mol::Molecule) where {S <: AbstractFloat}
    n3 = 3 * length(ws.Z)
    size(H) == (n3, n3) || throw(DimensionMismatch(@msg("dispersion: H must be $(n3) × $(n3), got $(size(H, 1)) × $(size(H, 2))")))
    isempty(ws.series) && throw(ArgumentError("dispersion: the Hessian needs a D3Workspace made with hessian = true"))
    _load_positions!(ws, mol)
    series = ws.series[1]
    o1, o2 = firstindex(H, 1) - 1, firstindex(H, 2) - 1
    for x in 1:n3
        a, k = fldmod1(x, 3)
        iszero(ws.Z[a]) && continue
        for i in eachindex(ws.positions)
            p = ws.positions[i]
            series.positions[i] = SVector(_seed(p[1], i == a && k == 1), _seed(p[2], i == a && k == 2), _seed(p[3], i == a && k == 3))
        end
        fill!(series.G, zero(eltype(series.G)))
        _dispersion!(series.G, series, d3)
        for y in 1:n3
            H[o1 + y, o2 + x] += series.G[y].c[2]
        end
    end
    return H
end

# The position component `x`, moving along the coordinate or not.
@inline _seed(x::T, moves::Bool) where {T} = Taylor{1, 1, 1, T, 2}((x, T(moves)))
