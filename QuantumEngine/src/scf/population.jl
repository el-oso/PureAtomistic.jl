# The analysis of a converged run: the spin contamination, the atomic charges and the dipole moment.

"""
    spin_contamination(r::SCFResult{UnrestrictedReference}, S) -> T
    spin_contamination(r::SCFResult{RestrictedOpenReference}, S) -> T

The spin contamination `⟨S²⟩ − S(S+1)` of the unrestricted result `r`, `S` its overlap matrix and
`S(S+1)` that of the spin `(n_α − n_β)/2`. With `⟨S²⟩ = S(S+1) + n_β − Σ_ij |(C_αᵀ S C_β)_ij|²`, the
sum over the occupied α orbitals `i` and the occupied β orbitals `j` (the columns of occupation 1),
it is `n_β − Σ_ij |(C_αᵀ S C_β)_ij|²`: zero when every occupied β orbital lies in the space of the
occupied α orbitals, and positive otherwise. `S` is read through its axes and converted to `T`.

Throws a `DimensionMismatch` when `S` is not `nao × nao`, an `ArgumentError` when the occupations
are not 0 or 1 with `n_α` ones (α) and `n_β` ones (β), and a `NumericalError` when `S` has an entry
that is not finite in `T`.

For a restricted open-shell result it is zero (the determinant is an eigenfunction of `S²`), after the
same checks of `S` and the occupations.
"""
function spin_contamination(r::SCFResult{UnrestrictedReference, 2, T}, S::AbstractMatrix) where {T}
    Cα, Cβ = r.mo_coefficients
    oα, oβ = r.occupations
    n = size(Cα, 1)
    size(S) == (n, n) ||
        throw(DimensionMismatch(@msg("scf: spin_contamination needs S of size $(n) × $(n), got $(size(S, 1)) × $(size(S, 2))")))
    (_unit_occupations(oα, r.n_alpha) && _unit_occupations(oβ, r.n_beta)) || throw(
        ArgumentError(@msg("scf: spin_contamination needs occupations of 0 or 1 with $(r.n_alpha) α and $(r.n_beta) β electrons"))
    )
    Sm = Matrix{T}(undef, n, n)
    finite = true
    for (k, x) in zip(eachindex(Sm), S)
        y = T(x)
        finite &= isfinite(y)
        Sm[k] = y
    end
    finite || throw(NumericalError("spin_contamination needs a finite S"))
    O = transpose(Cα[:, findall(isone, oα)]) * (Sm * Cβ[:, findall(isone, oβ)])
    s = zero(T)
    for x in O
        s += x * x
    end
    return T(r.n_beta) - s
end

# A restricted open-shell result is an eigenfunction of S² with S(S+1) of the spin (n_α − n_β)/2:
# the contamination is zero. The occupations and the size of `S` are checked as for an unrestricted result.
function spin_contamination(r::SCFResult{RestrictedOpenReference, 2, T}, S::AbstractMatrix) where {T}
    n = size(r.mo_coefficients[1], 1)
    size(S) == (n, n) ||
        throw(DimensionMismatch(@msg("scf: spin_contamination needs S of size $(n) × $(n), got $(size(S, 1)) × $(size(S, 2))")))
    (_unit_occupations(r.occupations[1], r.n_alpha) && _unit_occupations(r.occupations[2], r.n_beta)) || throw(
        ArgumentError(@msg("scf: spin_contamination needs occupations of 0 or 1 with $(r.n_alpha) α and $(r.n_beta) β electrons"))
    )
    return zero(T)
end

# Whether every occupation is 0 or 1, with `n` of them 1.
_unit_occupations(occ::Vector{T}, n::Int) where {T} = all(x -> iszero(x) || isone(x), occ) && count(isone, occ) == n

"""
    Mulliken()

The Mulliken population analysis: the charge of atom `A` is `q_A = Z_A − Σ_{μ on A} (P S)_μμ`, with
`P` the total density and `S` the overlap matrix, as the oracle's `mulliken_population`
(`population.rs:23-57`). See [`population`](@ref).

The input layer has a value of the same name, `QuantumEngine.Input.Mulliken`, a `PopulationKind`
that records which analyses an input file requests; `SCF.Mulliken()` is the kind `population`
computes. `QuantumEngine` exports neither, and a module that loads both `SCF` and `Input` names them
qualified (`SCF.Mulliken()`, `Input.Mulliken`).
"""
struct Mulliken end

"""
    Lowdin()

The Löwdin population analysis: the charge of atom `A` is `q_A = Z_A − Σ_{μ on A} (S½ P S½)_μμ`, with
`P` the total density and `S½ = S^{1/2}`, as the oracle's `lowdin_population` (`population.rs:61-99`).
See [`population`](@ref).

The input layer has a value of the same name, `QuantumEngine.Input.Lowdin`, a `PopulationKind`
that records which analyses an input file requests; `SCF.Lowdin()` is the kind `population`
computes. `QuantumEngine` exports neither, and a module that loads both `SCF` and `Input` names them
qualified (`SCF.Lowdin()`, `Input.Lowdin`).
"""
struct Lowdin end

"""
    OracleDDAPC()

The oracle's "DDAPC" charges (`ddapc_population`, `population.rs:154-256`): point charges `q_A` on
the atoms fitted by least squares to the molecule's electrostatic potential at up to 104 points
around each atom, 26 directions (the nonzero vectors of {−1, 0, 1}³, normalized) on spheres of 1.4,
1.6, 1.8 and 2.0 times the atom's van der Waals radius (Bondi's, H 1.20, C 1.70, N 1.55, O 1.52 Å,
with the table of `docs/src/scf.md`, "The oracle's DDAPC fit", and 1.80 Å for the elements it does
not list), with the total charge `ΣZ − tr(P S)` as a constraint and `1e-8` added to the diagonal of
the normal equations. A point strictly inside another atom's van der Waals sphere is dropped.
This is not Blöchl's fit (`docs/src/scf.md`, "Blöchl's charges"); it is kept to compare
with the oracle. See [`population`](@ref).
"""
struct OracleDDAPC end

"""
    population(::Mulliken, r::SCFResult, S, bs, mol) -> Vector{T}
    population(::Lowdin, r::SCFResult, Shalf, bs, mol) -> Vector{T}
    population(::OracleDDAPC, r::SCFResult{R,N,T}, bs::BasisSet{T}, mol) -> Vector{T}
    population(::Bloechl, r::SCFResult{R,N,T}, bs::BasisSet{T}, mol) -> Vector{T}

The charge of each atom of `mol`, in the iteration order of `mol.atoms`, from the total density of
`r` (the sum of both spin densities of an unrestricted result): the Mulliken charges with the
overlap matrix `S`, the Löwdin charges with `Shalf = S^{1/2}` (the `Shalf` of
[`lowdin_orthogonalizer!`](@ref)), or the oracle's DDAPC fit ([`OracleDDAPC`](@ref)), whose
electrostatic potential is computed on `bs` with the accurate Boys function, or Blöchl's fit in a periodic box
([`Bloechl`](@ref), also named `DDAPC`), whose Fourier components of the density are analytic. `bs` is the basis of
`r` and `mol` its molecule: each shell's atom is an index of `mol.atoms`, whose atomic numbers give
the nuclear charges. `S` and `Shalf` are read through their axes and converted to `T`.

Throws a `DimensionMismatch` when the density of `r` is not `bs.nao × bs.nao`, when `S` or `Shalf` is
not `nao × nao`, or when a shell lies on an atom `mol` does not have, and a `NumericalError` when a
charge is not finite (a non-finite entry of `S`, `Shalf` or the density).
"""
function population(::Mulliken, r::SCFResult{R, N, T}, S::AbstractMatrix, bs::BasisSet, mol::Molecule) where {R, N, T}
    P = _population_density(r, bs, mol)
    Sm = _population_matrix(T, S, bs.nao, "S")
    return _charges(_diag_product(P, Sm), bs, mol, "Mulliken")
end

function population(::Lowdin, r::SCFResult{R, N, T}, Shalf::AbstractMatrix, bs::BasisSet, mol::Molecule) where {R, N, T}
    P = _population_density(r, bs, mol)
    Sh = _population_matrix(T, Shalf, bs.nao, "Shalf")
    return _charges(_diag_product(Sh, P * Sh), bs, mol, "Löwdin")
end

function population(::OracleDDAPC, r::SCFResult{R, N, T}, bs::BasisSet{T}, mol::Molecule) where {R, N, T}
    P = _population_density(r, bs, mol)
    K, b = _ddapc_system(P, bs, mol)
    x = K \ b
    q = x[1:(length(b) - 1)]
    all(isfinite, q) || throw(NumericalError("the DDAPC charges are not finite"))
    return q
end

"""
    dipole_moment(r::SCFResult{R,N,T}, dipole_ints, mol; origin = zero(SVector{3,T})) -> SVector{3,T}

The dipole moment `μ_k = Σ_A Z_A (R_A,k − O_k) − Σ_ij P_ij D_k,ij` (atomic units) of the total density
`P` of `r` and the nuclei of `mol` about the point `O = origin` (bohr, converted to `SVector{3,T}`),
with `dipole_ints = (D_x, D_y, D_z)` the dipole matrices about the same point, as
[`dipole`](@ref QuantumEngine.Integrals.dipole)`(bs; origin)` returns them. With the default origin
this is the oracle's `calculate_dipole_moment` (`spectroscopy/dipole.rs:8-36`). The dipole of a
neutral molecule does not depend on the origin; that of an ion with net charge `Q` moves by `−Q ΔO`.
Each `D_k` is read through its axes and converted to `T`.

Throws a `DimensionMismatch` when a `D_k` is not the size of the density, and a `NumericalError` when
`μ` is not finite.
"""
function dipole_moment(
        r::SCFResult{R, N, T}, dipole_ints::NTuple{3, AbstractMatrix}, mol::Molecule; origin::SVector{3} = zero(SVector{3, T})
    ) where {R, N, T}
    P = _total(r.density)
    n = size(P, 1)
    for D in dipole_ints
        size(D) == size(P) || throw(
            DimensionMismatch(@msg("scf: dipole_moment needs dipole matrices of size $(n) × $(n), got $(size(D, 1)) × $(size(D, 2))"))
        )
    end
    O = SVector{3, T}(origin)
    μ = SVector{3, T}(ntuple(k -> _dipole_axis(P, dipole_ints[k], mol, k, O[k]), Val(3)))
    all(isfinite, μ) || throw(NumericalError("the dipole moment is not finite"))
    return μ
end

# Σ_A Z_A (R_A,k − O_k) − Σ_ij P_ij D_ij for the axis `k`, with `o = O_k`.
function _dipole_axis(P::Matrix{T}, D::AbstractMatrix, mol::Molecule, k::Int, o::T) where {T}
    e = zero(T)
    for (p, d) in zip(P, D)
        e -= p * T(d)
    end
    nuc = zero(T)
    for a in mol.atoms
        nuc += T(a.Z) * (T(a.position[k]) - o)
    end
    return nuc + e
end

# The total density of `r`, after checking it against `bs` and the shells' atoms against `mol`.
function _population_density(r::SCFResult, bs::BasisSet, mol::Molecule)
    P = _total(r.density)
    n = bs.nao
    size(P) == (n, n) || throw(
        DimensionMismatch(@msg("scf: population needs a result on $(n) basis functions, got $(size(P, 1))"))
    )
    for (k, s) in pairs(bs.shells)
        checkbounds(Bool, mol.atoms, s.atom) || throw(
            DimensionMismatch(@msg("scf: population: shell $(k) lies on atom $(s.atom), which the molecule does not have"))
        )
    end
    return P
end

_total(d::NTuple{1, Matrix}) = d[1]
_total(d::NTuple{2, Matrix}) = d[1] + d[2]

# `A` as a new `Matrix{T}`, read through its axes; `A` must be `n × n`.
function _population_matrix(::Type{T}, A::AbstractMatrix, n::Int, name::String) where {T}
    size(A) == (n, n) || throw(
        DimensionMismatch(@msg("scf: population needs $(name) of size $(n) × $(n), got $(size(A, 1)) × $(size(A, 2))"))
    )
    M = Matrix{T}(undef, n, n)
    for (k, x) in zip(eachindex(M), A)
        M[k] = T(x)
    end
    return M
end

# The diagonal of A B, d_μ = Σ_ν A_μν B_νμ.
function _diag_product(A::Matrix{T}, B::Matrix{T}) where {T}
    d = zeros(T, size(A, 1))
    for μ in axes(A, 1), ν in axes(A, 2)
        d[μ] += A[μ, ν] * B[ν, μ]
    end
    return d
end

# q_A = Z_A − Σ_{μ on A} d_μ, in the iteration order of `mol.atoms`.
function _charges(d::Vector{T}, bs::BasisSet, mol::Molecule, kind::String) where {T}
    atoms = mol.atoms
    # Position in the iteration order of the atom with index `s.atom` of `mol.atoms`.
    first = firstindex(atoms)
    pop = zeros(T, length(atoms))
    for s in bs.shells
        for μ in ao_range(s)
            pop[s.atom - first + 1] += d[μ]
        end
    end
    q = Vector{T}(undef, length(atoms))
    for (k, a) in enumerate(atoms)
        q[k] = T(a.Z) - pop[k]
    end
    all(isfinite, q) || throw(NumericalError(@msg("the $(kind) charges are not finite")))
    return q
end

# The radii (Å) of the oracle's DDAPC spheres, `(Z, radius)` (`population.rs:258-267`): Bondi's
# van der Waals radii (J. Phys. Chem. 68, 441 (1964)) for H, Li, C, N, O, F, Na, Mg, Si, P, S, Cl,
# K, Cu, Zn and Br, those of Mantina et al. (J. Phys. Chem. A 113, 5806 (2009)) for Be, B, Al and
# Ca; He, Ne, Ar, Kr and Fe are the oracle's (docs/src/scf.md, "The oracle's DDAPC fit"). Every
# other element takes 1.80 Å.
const _DDAPC_RADII = (
    (1, 1.2), (2, 1.4), (3, 1.82), (4, 1.53), (5, 1.92), (6, 1.7), (7, 1.55), (8, 1.52), (9, 1.47), (10, 1.54),
    (11, 2.27), (12, 1.73), (13, 1.84), (14, 2.1), (15, 1.8), (16, 1.8), (17, 1.75), (18, 1.88),
    (19, 2.75), (20, 2.31), (26, 2.0), (29, 1.4), (30, 1.39), (35, 1.85), (36, 2.02),
)

# The radius (bohr) of the oracle's DDAPC spheres for atomic number `Z`.
function _ddapc_radius(::Type{T}, Z::Int) where {T}
    a = 1.8
    for (z, r) in _DDAPC_RADII
        z == Z && (a = r)
    end
    return T(a) / T(BOHR_TO_ANGSTROM)
end

const _DDAPC_SCALES = (1.4, 1.6, 1.8, 2.0)
const _DDAPC_STEPS = (-1, 1, 0)

# The normal equations of the oracle's DDAPC fit with the charge constraint, K [q; λ] = b, in the
# order of `ddapc_population`, over the points outside every other atom's sphere:
# K[a, b] = Σ_i w_ia w_ib + 1e-8 δ_ab and b[a] = Σ_i w_ia V_i, with
# w_ia = 1/max(|r_i − R_a|, 1e-12) and V_i the potential of the nuclei and the density `P` at the
# point r_i; the last row and column hold the constraint Σ q = ΣZ − tr(P S).
function _ddapc_system(P::Matrix{T}, bs::BasisSet{T}, mol::Molecule) where {T}
    atoms = mol.atoms
    na = length(atoms)
    # Positions, nuclear charges and radii in the iteration order of `mol.atoms`.
    R = Vector{SVector{3, T}}(undef, na)
    Z = Vector{T}(undef, na)
    radius = Vector{T}(undef, na)
    for (k, a) in enumerate(atoms)
        R[k] = SVector{3, T}(a.position)
        Z[k] = T(a.Z)
        radius[k] = _ddapc_radius(T, a.Z)
    end
    ws = OneElectronWorkspace(bs)
    hd = _hermite_density(P, bs, ws)
    K = zeros(T, na + 1, na + 1)
    b = zeros(T, na + 1)
    w = zeros(T, na)
    tiny = T(1.0e-12)
    for a in eachindex(R), s in _DDAPC_SCALES
        rad = radius[a] * T(s)
        for dx in _DDAPC_STEPS, dy in _DDAPC_STEPS, dz in _DDAPC_STEPS
            (dx == 0 && dy == 0 && dz == 0) && continue
            len = sqrt(T(dx * dx + dy * dy + dz * dz))
            c = R[a] + SVector{3, T}(dx / len * rad, dy / len * rad, dz / len * rad)
            _inside_other_sphere(c, a, R, radius) && continue
            vn = zero(T)
            for k in eachindex(R)
                dist = sqrt(sum(abs2, R[k] - c))
                w[k] = 1 / max(dist, tiny)
                vn += Z[k] / max(dist, tiny)
            end
            v = vn - _electronic_potential(hd, c, ws)
            for i in 1:na
                b[i] += w[i] * v
                for j in 1:na
                    K[i, j] += w[i] * w[j]
                end
            end
        end
    end
    S = zeros(T, bs.nao, bs.nao)
    overlap!(S, bs, ws)
    for i in 1:na
        K[i, i] += T(1.0e-8)
        K[i, na + 1] = one(T)
        K[na + 1, i] = one(T)
    end
    b[na + 1] = sum(Z) - sum(_diag_product(P, S))
    return K, b
end

# Whether the point `c` of atom `a`'s spheres lies strictly inside the sphere of another atom `k`
# (`|c − R_k|² < radius_k²`), as `ddapc_population` drops such points.
function _inside_other_sphere(c, a, R, radius)
    for k in eachindex(R)
        k == a && continue
        sum(abs2, c - R[k]) < radius[k] * radius[k] && return true
    end
    return false
end

# The density `P` in Hermite form, one record per primitive pair of each shell pair `(i, j)`, `i ≥ j`:
# its exponent `p`, center and order `L = l_a + l_b`, and in `D[:, k]` the coefficients
# `D_tuv = (2π/p) K_ab Σ_μν w_μν P_μν s_μ s_ν E^x_t E^y_u E^z_v` over the components of the pair, with
# `w P = P_μν + P_νμ` off the diagonal shell pairs and `P_μν` on them, the component scales `s` and
# the Hermite expansions `E` of `_one_electron!`. The electronic potential at `C` is then
# `Σ_k Σ_tuv D_tuv R_tuv(p_k, P_k − C)`: the Hermite factors of each pair are computed once for all
# points, and each point needs only the Hermite Coulomb table of each primitive pair.
struct _HermiteDensity{T}
    p::Vector{T}
    center::Vector{SVector{3, T}}
    L::Vector{Int}
    D::Matrix{T}
end

function _hermite_density(P::Matrix{T}, bs::BasisSet{T}, ws::OneElectronWorkspace{T}) where {T}
    lmax = ws.lmax
    stride = (2lmax + 1) * (2lmax + 2) * (2lmax + 3) ÷ 6
    Ex = zeros(T, lmax + 1, lmax + 1, 2lmax + 1)
    Ey = zeros(T, lmax + 1, lmax + 1, 2lmax + 1)
    Ez = zeros(T, lmax + 1, lmax + 1, 2lmax + 1)
    p, center, Ls, D = T[], SVector{3, T}[], Int[], T[]
    shells = bs.shells
    for (i, j) in shell_pairs(bs)
        sa, sb = shells[i], shells[j]
        la, lb = sa.l, sb.l
        AB = sa.center - sb.center
        R2 = AB[1] * AB[1] + AB[2] * AB[2] + AB[3] * AB[3]
        ca, cb = _comp_offset(la), _comp_offset(lb)
        for pa in eachindex(sa.exponents), pb in eachindex(sb.exponents)
            α, β = sa.exponents[pa], sb.exponents[pb]
            q = α + β
            Kab = exp(-(α * β / q) * R2) * sa.coefficients[pa] * primitive_norm(α, la, 0, 0) *
                sb.coefficients[pb] * primitive_norm(β, lb, 0, 0)
            hermite_E!(Ex, la, lb, α, β, AB[1], one(T))
            hermite_E!(Ey, la, lb, α, β, AB[2], one(T))
            hermite_E!(Ez, la, lb, α, β, AB[3], one(T))
            pref = Kab * 2 * T(π) / q
            k0 = length(D)
            append!(D, Iterators.repeated(zero(T), stride))
            for ib in 1:ncart(lb), ia in 1:ncart(la)
                μ, ν = sa.ao_offset + ia, sb.ao_offset + ib
                wP = i == j ? P[μ, ν] : P[μ, ν] + P[ν, μ]
                f = pref * wP * ws.scale[ca + ia] * ws.scale[cb + ib]
                ax, ay, az = ws.comp[ca + ia]
                bx, by, bz = ws.comp[cb + ib]
                for t in 0:(ax + bx), u in 0:(ay + by), v in 0:(az + bz)
                    D[k0 + hermite_index(t, u, v)] += f * Ex[ax + 1, bx + 1, t + 1] * Ey[ay + 1, by + 1, u + 1] * Ez[az + 1, bz + 1, v + 1]
                end
            end
            push!(p, q)
            push!(center, (α * sa.center + β * sb.center) / q)
            push!(Ls, la + lb)
        end
    end
    return _HermiteDensity{T}(p, center, Ls, reshape(D, stride, length(p)))
end

# Σ_μν P_μν E_μν(C), the electrons' part of the potential at `C` with the sign of `esp_matrix`.
function _electronic_potential(hd::_HermiteDensity{T}, C::SVector{3, T}, ws::OneElectronWorkspace{T}) where {T}
    v = zero(T)
    for k in eachindex(hd.p)
        L = hd.L[k]
        hermite_R!(ws.R, ws.Fm, L, hd.p[k], hd.center[k] - C, ws.boys)
        acc = zero(T)
        for m in 1:((L + 1) * (L + 2) * (L + 3) ÷ 6)
            acc += hd.D[m, k] * ws.R[m]
        end
        v += acc
    end
    return v
end

"""
    Bloechl(cell; gcut = √6, min_radius = 0.5, pfactor = 1.5, num_gauss = 3)
    DDAPC(cell; …)

Blöchl's density-derived atomic point charges for a molecule in a periodic orthorhombic cell
(P. E. Blöchl, J. Chem. Phys. 103, 7422 (1995), Eqs. 2, 3, 15–18; `docs/src/scf.md`, "Blöchl's charges").
`DDAPC` is the same type, CP2K's name for the method.

`cell` is the cell's three edge lengths (bohr) or one edge length for a cube. The total charge density
of the molecule (the nuclei as point charges, minus the electrons) is fitted, on the reciprocal
lattice vectors `G ≠ 0` of the cell with `|G| < gcut` (bohr⁻¹), by `num_gauss` normalized spherical
Gaussians `(√π r)⁻³ exp(−(|r − R|/r)²)` on every atom `R`, with radii `r = min_radius · pfactor^(k−1)`
(bohr), under the constraint that the charges sum to the total charge. The weight of `G` is
`4π (G² − gcut²)² / (G² gcut²)`. The defaults are those of CP2K's `FORCE_EVAL/DFT/DENSITY_FITTING`
(`GCUT`, `MIN_RADIUS`, `PFACTOR`, `NUM_GAUSS`). The charge of an atom is the sum of the charges of its
Gaussians; see [`population`](@ref). The fit does not depend on where the molecule lies in the cell.

Throws an `ArgumentError` for an edge, `gcut`, `min_radius` or `pfactor` that is not finite and
positive and for `num_gauss < 1`.
"""
struct Bloechl{T <: Real}
    cell::SVector{3, T}
    gcut::T
    min_radius::T
    pfactor::T
    num_gauss::Int
    function Bloechl{T}(cell, gcut, min_radius, pfactor, num_gauss) where {T}
        c = SVector{3, T}(cell)
        for (name, x) in (("cell edge", c[1]), ("cell edge", c[2]), ("cell edge", c[3]), ("gcut", T(gcut)), ("min_radius", T(min_radius)), ("pfactor", T(pfactor)))
            (isfinite(x) && x > 0) || throw(ArgumentError(@msg("scf: Bloechl needs a finite positive $(name), got $(Float64(x))")))
        end
        num_gauss >= 1 || throw(ArgumentError(@msg("scf: Bloechl needs num_gauss ≥ 1, got $(num_gauss)")))
        return new{T}(c, gcut, min_radius, pfactor, num_gauss)
    end
end

Bloechl{T}(cell::Real; kw...) where {T} = Bloechl{T}(SVector{3, T}(cell, cell, cell); kw...)
Bloechl{T}(cell::AbstractVector; gcut = sqrt(6.0), min_radius = 0.5, pfactor = 1.5, num_gauss = 3) where {T} =
    Bloechl{T}(cell, gcut, min_radius, pfactor, num_gauss)
Bloechl(cell::Real; kw...) = Bloechl{float(typeof(cell))}(cell; kw...)
Bloechl(cell::AbstractVector; kw...) = Bloechl{float(eltype(cell))}(cell; kw...)

const DDAPC = Bloechl

function population(kind::Bloechl, r::SCFResult{R, N, T}, bs::BasisSet{T}, mol::Molecule) where {R, N, T}
    P = _population_density(r, bs, mol)
    ws = OneElectronWorkspace(bs)
    hd = _hermite_density(P, bs, ws)
    atoms = mol.atoms
    centers = Vector{SVector{3, T}}(undef, length(atoms))
    nuclear = Vector{T}(undef, length(atoms))
    for (k, a) in enumerate(atoms)
        centers[k] = SVector{3, T}(a.position)
        nuclear[k] = T(a.Z)
    end
    gcut = T(kind.gcut)
    Gs = _reciprocal_vectors(SVector{3, T}(kind.cell), gcut)
    ntot = Vector{Complex{T}}(undef, length(Gs))
    for k in eachindex(Gs)
        ntot[k] = _nuclear_ft(Gs[k], centers, nuclear) - _density_ft(Gs[k], hd)
    end
    radii = [T(kind.min_radius) * T(kind.pfactor)^(k - 1) for k in 1:(kind.num_gauss)]
    N0 = sum(nuclear) - real(_density_ft(zero(SVector{3, T}), hd))
    # The fit is solved in Float64 whatever `T` is: the Gaussians of an atom are nearly dependent below
    # `gcut` (the scaled system of water has condition number 5e5), so a Float32 solve of it would lose
    # most of its digits.
    q = _bloechl_fit(
        map(G -> SVector{3, Float64}(G), Gs), map(Complex{Float64}, ntot), map(c -> SVector{3, Float64}(c), centers),
        map(Float64, radii), Float64(N0), Float64(gcut)
    )
    return map(T, q)
end

# The reciprocal lattice vectors G = 2π (n₁/L₁, n₂/L₂, n₃/L₃) of the orthorhombic cell `L` with
# 0 < |G| < gcut.
function _reciprocal_vectors(L::SVector{3, T}, gcut::T) where {T}
    nmax = ntuple(d -> floor(Int, gcut * L[d] / (2 * T(π))), 3)
    Gs = SVector{3, T}[]
    for i in (-nmax[1]):nmax[1], j in (-nmax[2]):nmax[2], k in (-nmax[3]):nmax[3]
        G = 2 * T(π) * SVector{3, T}(i / L[1], j / L[2], k / L[3])
        G2 = G[1] * G[1] + G[2] * G[2] + G[3] * G[3]
        (G2 > 0 && G2 < gcut * gcut) && push!(Gs, G)
    end
    return Gs
end

# ∫ n_el(r) exp(−i G·r) dr for the electron density of `hd`. A primitive pair's term
# Σ_tuv d_tuv ∂_P^(tuv) exp(−p|r − P|²) transforms to
# (π/p)^(3/2) exp(−G²/4p) exp(−i G·P) Σ_tuv d_tuv (−i G_x)^t (−i G_y)^u (−i G_z)^v, with
# d = D p / 2π (the stored `D` carries the Coulomb prefactor 2π/p).
function _density_ft(G::SVector{3, T}, hd::_HermiteDensity{T}) where {T}
    mx, my, mz = complex(zero(T), -G[1]), complex(zero(T), -G[2]), complex(zero(T), -G[3])
    G2 = G[1] * G[1] + G[2] * G[2] + G[3] * G[3]
    acc = zero(Complex{T})
    for k in eachindex(hd.p)
        L = hd.L[k]
        poly = zero(Complex{T})
        for t in 0:L, u in 0:(L - t), v in 0:(L - t - u)
            poly += hd.D[hermite_index(t, u, v), k] * (mx^t * my^u * mz^v)
        end
        p = hd.p[k]
        c = hd.center[k]
        amp = sqrt(T(π)) / (2 * sqrt(p)) * exp(-G2 / (4p))
        acc += poly * amp * cis(-(G[1] * c[1] + G[2] * c[2] + G[3] * c[3]))
    end
    return acc
end

# ∫ n_nuc(r) exp(−i G·r) dr for point nuclei, Σ_A Z_A exp(−i G·R_A).
function _nuclear_ft(G::SVector{3, T}, centers::Vector{SVector{3, T}}, Z::Vector{T}) where {T}
    acc = zero(Complex{T})
    for a in eachindex(centers)
        c = centers[a]
        acc += Z[a] * cis(-(G[1] * c[1] + G[2] * c[2] + G[3] * c[3]))
    end
    return acc
end

# Adds the wave vector `G`'s terms to the normal equations of Eq. 15: with the model Gaussians' transforms
# g_i = exp(−G² r_i²/4) exp(−i G·R_i) (index (a − 1) n_g + j: atom a, radius j), the weight w(G)
# and the density's transform `n`, K_ij += w Re(g_i* g_j) and rhs_i += w Re(n* g_i). `g` is scratch.
function _bloechl_accumulate!(
        K::Matrix{T}, rhs::Vector{T}, g::Vector{Complex{T}}, G::SVector{3, T}, n::Complex{T},
        centers::Vector{SVector{3, T}}, radii::Vector{T}, gcut::T
    ) where {T}
    G2 = G[1] * G[1] + G[2] * G[2] + G[3] * G[3]
    w = 4 * T(π) * (G2 - gcut * gcut)^2 / (G2 * gcut * gcut)
    ng = length(radii)
    for a in eachindex(centers), j in eachindex(radii)
        c = centers[a]
        g[(a - 1) * ng + j] = exp(-G2 * radii[j]^2 / 4) * cis(-(G[1] * c[1] + G[2] * c[2] + G[3] * c[3]))
    end
    for i in eachindex(g)
        rhs[i] += w * real(conj(n) * g[i])
        for j in eachindex(g)
            K[i, j] += w * real(conj(g[i]) * g[j])
        end
    end
    return nothing
end

# The KKT system of Eqs. 16–18, scaled, for the density transforms `ntot` at the wave vectors `Gs`, under
# Σ q = `N`: the matrix `K` (the weighted normal equations bordered by the constraint), the right-hand side
# and the scales `s` with x_i = s_i y_i, where `K y = rhs` and `x` holds the Gaussians' charges.
function _bloechl_system(
        Gs::Vector{SVector{3, T}}, ntot::Vector{Complex{T}}, centers::Vector{SVector{3, T}}, radii::Vector{T},
        N::T, gcut::T
    ) where {T}
    M = length(centers) * length(radii)
    isempty(Gs) && throw(NumericalError(@msg("the Blöchl fit is singular: 0 wave vectors for $(M) Gaussians")))
    K = zeros(T, M + 1, M + 1)
    rhs = zeros(T, M + 1)
    g = Vector{Complex{T}}(undef, M)
    for k in eachindex(Gs, ntot)
        _bloechl_accumulate!(K, rhs, g, Gs[k], ntot[k], centers, radii, gcut)
    end
    # Unit-diagonal scaling x_i = s_i y_i (s_i = 1/√K_ii): the Gaussians of one atom are nearly
    # dependent below `gcut`, and the scaling lowers the condition number by orders of magnitude.
    s = Vector{T}(undef, M)
    for i in 1:M
        s[i] = 1 / sqrt(K[i, i])
    end
    for i in 1:M
        rhs[i] *= s[i]
        for j in 1:M
            K[i, j] *= s[i] * s[j]
        end
        K[i, M + 1] = s[i]
        K[M + 1, i] = s[i]
    end
    rhs[M + 1] = N
    return K, rhs, s
end

# The atomic charges (sum of each atom's Gaussians' charges) that minimize Eq. 15 for the density
# transforms `ntot` at the wave vectors `Gs`, under Σ q = `N`.
function _bloechl_fit(
        Gs::Vector{SVector{3, T}}, ntot::Vector{Complex{T}}, centers::Vector{SVector{3, T}}, radii::Vector{T},
        N::T, gcut::T
    ) where {T}
    ng, M = length(radii), length(centers) * length(radii)
    K, rhs, s = _bloechl_system(Gs, ntot, centers, radii, N, gcut)
    x = try
        (K \ rhs)[1:M] .* s
    catch e
        e isa SingularException || rethrow()
        throw(NumericalError(@msg("the Blöchl fit is singular: $(length(Gs)) wave vectors for $(M) Gaussians")))
    end
    all(isfinite, x) || throw(NumericalError(@msg("the Blöchl charges are not finite")))
    q = zeros(T, length(centers))
    for a in eachindex(centers), j in 1:ng
        q[a] += x[(a - 1) * ng + j]
    end
    return q
end
