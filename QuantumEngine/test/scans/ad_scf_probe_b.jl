# The restricted Hartree–Fock nuclear Hessian by implicit differentiation of the converged SCF
# (route B of the AD-through-SCF probe). Every partial derivative of an integral is by automatic
# differentiation (PureTaylor) through the package's generic kernels, or is the package's analytic
# first-derivative integral; the response equations that tie them together are written by hand:
#
#     H_xy = V_nn^{xy} + tr(P h^{xy}) − tr(W S^{xy}) + E_2e^{xy}[P] + tr(F^x P^y) − tr(S^x W^y)
#
# (J. A. Pople, R. Krishnan, H. B. Schlegel, J. S. Binkley, Int. J. Quantum Chem. Symp. 13, 225
# (1979)), with the total density P = 2 C_o C_oᵀ, the energy-weighted density W = ½ P F P, the
# fixed-density Fock derivative F^x = h^x + J^x[P] − ½ K^x[P], the density derivative
# P^y = 2 (C_v U_vo C_oᵀ + C_o U_voᵀ C_vᵀ) − 2 C_o S^y_oo C_oᵀ from the coupled-perturbed equations
#
#     (ε_a − ε_i) U_ai + [C_vᵀ G[2 (C_v U C_oᵀ + C_o Uᵀ C_vᵀ)] C_o]_ai = −Q_ai,
#     Q = C_vᵀ (F^x + G[−2 C_o S^x_oo C_oᵀ]) C_o − (C_vᵀ S^x C_o) ε_o,     G[D] = J[D] − ½ K[D],
#
# and W^y = ½ (P^y F P + P F^(y) P + P F P^y), F^(y) = F^y + G[P^y]. The polar tensor is
# ∂μ_k/∂x = Z_a δ_{k,axis(x)} − tr(P^x D_k) − tr(P D_k^x). The two-electron derivative integrals
# run one set of up to four atoms at a time, on a basis set of the shells of those atoms whose centers
# are Taylor numbers in the twelve coordinates of the set (`TAYLOR1`, `TAYLOR2`), over the shell
# quartets whose atoms are exactly that set; a quartet on one atom does not change when that atom
# moves, so the one-atom sets are skipped.
module ADSCFProbeB

using LinearAlgebra: dot, mul!, norm
using StaticArrays: SVector
using PureTaylor: Taylor, coefficient
using QuantumEngine.System: Molecule
using QuantumEngine.Basis: BasisSet, Shell, ncart, ao_range
using QuantumEngine.Integrals: MDEngine, IntegralThresholds, eri_shell_quartet!,
    OneElectronWorkspace, overlap_gradient!, kinetic_gradient!, nuclear_attraction_gradient!,
    HessianWorkspace, overlap_hessian!, kinetic_hessian!, nuclear_attraction_hessian!, dipole, boys!
using QuantumEngine.Integrals: _one_scratch, _three, _ordered_pairs!, _dipole_kernel!, _check_lmax
using StrictMode: @strict_policy

const NVAR = 12
const TAYLOR1 = Taylor{NVAR, 1, (1 << NVAR) - 1, Float64, NVAR + 1}
const TAYLOR2 = Taylor{NVAR, 2, (1 << NVAR) - 1, Float64, binomial(NVAR + 2, 2)}

# The atom sets of one to four atoms of `natom`, each sorted.
function atom_sets(natom::Int)
    sets = Vector{Int}[]
    for a in 1:natom
        push!(sets, [a])
        for b in (a + 1):natom
            push!(sets, [a, b])
            for c in (b + 1):natom
                push!(sets, [a, b, c])
                for d in (c + 1):natom
                    push!(sets, [a, b, c, d])
                end
            end
        end
    end
    return sets
end

"""
    SubBasis{S}

The shells of `bs` on the atoms of `set`, with Taylor centers of type `S` (variable `3(p − 1) + k`
the coordinate `k` of atom `set[p]`), `aomap[i]` the AO of `bs` of the sub-basis AO `i` and
`local_atom[s]` (`ao_atom[i]`) the position in `set` of the atom of shell `s` (of AO `i`).
"""
struct SubBasis{S}
    basis::BasisSet{S}
    aomap::Vector{Int}
    local_atom::Vector{Int}
    ao_atom::Vector{Int}
end

function SubBasis{S}(bs::BasisSet{Float64}, set::Vector{Int}) where {N, K, M, L, S <: Taylor{N, K, M, Float64, L}}
    shells = Shell{S}[]
    aomap = Int[]
    local_atom = Int[]
    ao_atom = Int[]
    off = 0
    for s in bs.shells
        p = findfirst(==(s.atom), set)
        isnothing(p) && continue
        c = SVector{3, S}(ntuple(k -> S(ntuple(j -> j == 1 ? s.center[k] : (j == 1 + 3(p - 1) + k ? 1.0 : 0.0), Val(L))), Val(3)))
        push!(shells, Shell{S}(c, s.atom, s.l, S.(s.exponents), S.(s.coefficients), off))
        append!(aomap, ao_range(s))
        push!(local_atom, p)
        append!(ao_atom, fill(p, ncart(s.l)))
        off += ncart(s.l)
    end
    return SubBasis{S}(BasisSet(shells, off, bs.name), aomap, local_atom, ao_atom)
end

# Runs `f(v, μ, ν, λ, σ, s)` for every integral of the unique shell quartets of `sb` whose atoms are
# all of its set, with full-basis AO indices and the degeneracy weight `s` of the quartet (the eight
# permutations of each integral are the caller's).
function foreach_quartet(f::F, sb::SubBasis{S}, nset::Int) where {F, S}
    shells = sb.basis.shells
    eng = MDEngine(sb.basis; thresholds = IntegralThresholds{S}(schwarz = 0.0, density = 0.0, primitive = 0.0))
    ws = eng.workspaces[1]
    full = (1 << nset) - 1
    ns = length(shells)
    for a in 1:ns, b in 1:a, c in 1:a, d in 1:(c == a ? b : c)
        mask = (1 << (sb.local_atom[a] - 1)) | (1 << (sb.local_atom[b] - 1)) | (1 << (sb.local_atom[c] - 1)) | (1 << (sb.local_atom[d] - 1))
        mask == full || continue
        s = (a == b ? 0.5 : 1.0) * (c == d ? 0.5 : 1.0) * ((a == c && b == d) ? 0.5 : 1.0)
        buf = zeros(S, ncart(shells[a].l), ncart(shells[b].l), ncart(shells[c].l), ncart(shells[d].l))
        eri_shell_quartet!(buf, ws, eng, a, b, c, d)
        ra, rb, rc, rd = ao_range(shells[a]), ao_range(shells[b]), ao_range(shells[c]), ao_range(shells[d])
        for (l, σ) in enumerate(rd), (k, λ) in enumerate(rc), (j, ν) in enumerate(rb), (i, μ) in enumerate(ra)
            f(buf[i, j, k, l], sb.aomap[μ], sb.aomap[ν], sb.aomap[λ], sb.aomap[σ], s)
        end
    end
    return nothing
end

# The global coordinate of local variable `v` (1:12) of `set`.
gvar(set::Vector{Int}, v::Int) = 3(set[(v - 1) ÷ 3 + 1] - 1) + (v - 1) % 3 + 1

"""
    eri_hessian(bs, P, natom) -> Matrix

`E_2e^{xy}[P]` for the total closed-shell density `P`: the second derivative of
`½ Σ_{μνλσ} (μν|λσ) (P_μν P_λσ − ½ P_μλ P_νσ)` at fixed `P`. Over the eight permutations of a
unique integral this is `½ (8 P_μν P_λσ − 2 P_μλ P_νσ − 2 P_μσ P_νλ)` times its degeneracy weight.
"""
function eri_hessian(bs::BasisSet{Float64}, P::Matrix{Float64}, natom::Int)
    H = zeros(3natom, 3natom)
    for set in atom_sets(natom)
        length(set) > 1 || continue
        sb = SubBasis{TAYLOR2}(bs, set)
        E = Ref(zero(TAYLOR2))
        foreach_quartet(sb, length(set)) do v, μ, ν, λ, σ, s
            E[] += (s * (4 * P[μ, ν] * P[λ, σ] - P[μ, λ] * P[ν, σ] - P[μ, σ] * P[ν, λ])) * v
        end
        nv = 3 * length(set)
        for i in 1:nv, j in 1:nv
            c = coefficient(E[], ntuple(m -> Int(m == i) + Int(m == j), Val(NVAR)))
            H[gvar(set, i), gvar(set, j)] += (i == j ? 2 : 1) * c
        end
    end
    return H
end

"""
    fock_derivative_2e(bs, P, natom) -> Array{Float64,3}

`J^x[P] − ½ K^x[P]` for every coordinate `x`, `nao × nao × 3N`, from the first-order parts of the
integrals at fixed `P`: each permutation `(pq|rs)` of a unique integral adds `P_rs` to `J_pq` and
`P_qs` to `K_pr`.
"""
function fock_derivative_2e(bs::BasisSet{Float64}, P::Matrix{Float64}, natom::Int)
    n = bs.nao
    G = zeros(n, n, 3natom)
    for set in atom_sets(natom)
        length(set) > 1 || continue
        sb = SubBasis{TAYLOR1}(bs, set)
        nv = 3 * length(set)
        foreach_quartet(sb, length(set)) do v, μ, ν, λ, σ, s
            for i in 1:nv
                g = s * coefficient(v, ntuple(m -> Int(m == i), Val(NVAR)))
                iszero(g) && continue
                x = gvar(set, i)
                a, b = 2g * P[λ, σ], 2g * P[μ, ν]
                G[μ, ν, x] += a
                G[ν, μ, x] += a
                G[λ, σ, x] += b
                G[σ, λ, x] += b
                h = g / 2
                G[μ, λ, x] -= h * P[ν, σ]
                G[ν, λ, x] -= h * P[μ, σ]
                G[μ, σ, x] -= h * P[ν, λ]
                G[ν, σ, x] -= h * P[μ, λ]
                G[λ, μ, x] -= h * P[σ, ν]
                G[σ, μ, x] -= h * P[λ, ν]
                G[λ, ν, x] -= h * P[σ, μ]
                G[σ, ν, x] -= h * P[λ, μ]
            end
        end
    end
    return G
end

"""
    one_electron_first(bs, mol) -> (Sx, hx)

`∂S/∂x` and `∂h/∂x` (`nao × nao × 3N`) from the package's analytic first-derivative integrals.
"""
function one_electron_first(bs::BasisSet{Float64}, mol::Molecule)
    n = bs.nao
    na = length(mol.atoms)
    ws = OneElectronWorkspace(bs)
    Sx, hx = zeros(n, n, 3na), zeros(n, n, 3na)
    t = (zeros(n, n), zeros(n, n), zeros(n, n))
    for a in 1:na
        overlap_gradient!(t, bs, a, ws)
        for k in 1:3
            Sx[:, :, 3(a - 1) + k] .= t[k]
        end
        kinetic_gradient!(t, bs, a, ws)
        for k in 1:3
            hx[:, :, 3(a - 1) + k] .= t[k]
        end
        nuclear_attraction_gradient!(t, bs, mol, a, ws)
        for k in 1:3
            hx[:, :, 3(a - 1) + k] .+= t[k]
        end
    end
    return Sx, hx
end

"""
    one_electron_hessian(bs, mol, P, W) -> Matrix

`tr(P h^{xy}) − tr(W S^{xy})` from the package's second-derivative integrals.
"""
function one_electron_hessian(bs::BasisSet{Float64}, mol::Molecule, P::Matrix{Float64}, W::Matrix{Float64})
    na = length(mol.atoms)
    n = bs.nao
    hw = HessianWorkspace(bs)
    H = zeros(3na, 3na)
    dS, dT, dV = ntuple(_ -> zeros(n, n), Val(9)), ntuple(_ -> zeros(n, n), Val(9)), ntuple(_ -> zeros(n, n), Val(9))
    for a1 in 1:na, a2 in 1:na
        overlap_hessian!(dS, bs, a1, a2, hw)
        kinetic_hessian!(dT, bs, a1, a2, hw)
        nuclear_attraction_hessian!(dV, bs, mol, a1, a2, hw)
        for k in 1:3, l in 1:3
            m = k + 3(l - 1)
            H[3(a1 - 1) + k, 3(a2 - 1) + l] += dot(P, dT[m]) + dot(P, dV[m]) - dot(W, dS[m])
        end
    end
    return H
end

"""
    nuclear_hessian(mol) -> Matrix

`∂²V_nn/∂x∂y` by second-order Taylor numbers in the six coordinates of each pair.
"""
function nuclear_hessian(mol::Molecule)
    na = length(mol.atoms)
    H = zeros(3na, 3na)
    L = binomial(NVAR + 2, 2)
    for i in 1:na, j in (i + 1):na
        Ri, Rj = mol.atoms[i].position, mol.atoms[j].position
        d = ntuple(k -> TAYLOR2(ntuple(m -> m == 1 ? Ri[k] - Rj[k] : (m == 1 + k ? 1.0 : (m == 4 + k ? -1.0 : 0.0)), Val(L))), Val(3))
        e = mol.atoms[i].Z * mol.atoms[j].Z / sqrt(d[1]^2 + d[2]^2 + d[3]^2)
        for p in 1:6, q in 1:6
            u = p <= 3 ? 3(i - 1) + p : 3(j - 1) + p - 3
            w = q <= 3 ? 3(i - 1) + q : 3(j - 1) + q - 3
            H[u, w] += (p == q ? 2 : 1) * coefficient(e, ntuple(m -> Int(m == p) + Int(m == q), Val(NVAR)))
        end
    end
    return H
end

"""
    PackedERI

The unique integrals of the converged SCF's basis set with their AO indices and degeneracy weights,
computed once and contracted with a batch of densities by `jk_multi!`: the prototype of a
multi-density J/K for the response equations.
"""
struct PackedERI
    values::Vector{Float64}
    index::Vector{NTuple{4, Int}}
end

function PackedERI(bs::BasisSet{Float64})
    shells = bs.shells
    eng = MDEngine(bs; thresholds = IntegralThresholds{Float64}(schwarz = 0.0, density = 0.0, primitive = 0.0))
    ws = eng.workspaces[1]
    values = Float64[]
    index = NTuple{4, Int}[]
    ns = length(shells)
    for a in 1:ns, b in 1:a, c in 1:a, d in 1:(c == a ? b : c)
        s = (a == b ? 0.5 : 1.0) * (c == d ? 0.5 : 1.0) * ((a == c && b == d) ? 0.5 : 1.0)
        buf = zeros(ncart(shells[a].l), ncart(shells[b].l), ncart(shells[c].l), ncart(shells[d].l))
        eri_shell_quartet!(buf, ws, eng, a, b, c, d)
        ra, rb, rc, rd = ao_range(shells[a]), ao_range(shells[b]), ao_range(shells[c]), ao_range(shells[d])
        for (l, σ) in enumerate(rd), (k, λ) in enumerate(rc), (j, ν) in enumerate(rb), (i, μ) in enumerate(ra)
            v = buf[i, j, k, l]
            iszero(v) && continue
            push!(values, s * v)
            push!(index, (μ, ν, λ, σ))
        end
    end
    return PackedERI(values, index)
end

"""
    jk_multi!(G, eri, D)

`G[d, :, :] = J[D_d] − ½ K[D_d]` for every symmetric density `D[d, :, :]` of the batch, one pass
over the integrals. The batch index runs fastest, so the loop over the batch of each integral reads
and writes contiguous memory.
"""
function jk_multi!(G::Array{Float64, 3}, eri::PackedERI, D::Array{Float64, 3})
    fill!(G, 0.0)
    for q in eachindex(eri.values, eri.index)
        μ, ν, λ, σ = eri.index[q]
        contract_batch!(G, D, eri.values[q], μ, ν, λ, σ)
    end
    return G
end

# The eight permutations of one weighted integral `v = (μν|λσ)` added to `G[:, :, :]` for every
# density of the batch: `P_λσ` to `J_μν`, `P_νσ` to `K_μλ`, and their images.
function contract_batch!(G::Array{Float64, 3}, D::Array{Float64, 3}, v::Float64, μ::Int, ν::Int, λ::Int, σ::Int)
    axes(G) == axes(D) || throw(DimensionMismatch("contract_batch!: G $(axes(G)) and D $(axes(D))"))
    for i in (μ, ν, λ, σ)
        checkbounds(G, firstindex(G, 1), i, i)
    end
    w = 2v
    h = v / 2
    # One pass over the batch per permutation: a single loop with all twelve updates stays scalar,
    # since the vectorizer cannot rule out overlap between the twelve columns of `G`.
    _axpy_batch!(G, μ, ν, w, D, λ, σ)
    _axpy_batch!(G, ν, μ, w, D, λ, σ)
    _axpy_batch!(G, λ, σ, w, D, μ, ν)
    _axpy_batch!(G, σ, λ, w, D, μ, ν)
    _axpy_batch!(G, μ, λ, -h, D, ν, σ)
    _axpy_batch!(G, ν, λ, -h, D, μ, σ)
    _axpy_batch!(G, μ, σ, -h, D, ν, λ)
    _axpy_batch!(G, ν, σ, -h, D, μ, λ)
    _axpy_batch!(G, λ, μ, -h, D, σ, ν)
    _axpy_batch!(G, σ, μ, -h, D, λ, ν)
    _axpy_batch!(G, λ, ν, -h, D, σ, μ)
    _axpy_batch!(G, σ, ν, -h, D, λ, μ)
    return G
end

# `G[:, i, j] += s D[:, k, l]`; the caller has checked that `i`, `j`, `k`, `l` index the last two
# dimensions of both arrays and that their axes agree, so the loop runs without bounds checks.
@inline function _axpy_batch!(G::Array{Float64, 3}, i::Int, j::Int, s::Float64, D::Array{Float64, 3}, k::Int, l::Int)
    @inbounds for d in axes(D, 1)
        G[d, i, j] += s * D[d, k, l]
    end
    return nothing
end

# (A + B) U for every right-hand side of the batch: (ε_a − ε_i) U + C_vᵀ G[2(C_v U C_oᵀ + h.c.)] C_o,
# with `D`, `GD` (batch × n × n), `T1` (n × nocc), `T2` (n × n), `T3` (nvirt × n) and `Ud`, `Ad`
# (nvirt × nocc) as scratch. Every product is of plain matrices: the slices of the batch are copied
# in and out by loops.
function response_apply!(AU, U, eri, Co, Cv, Δε, D, GD, T1, T2, T3, Ud, Ad)
    for d in axes(U, 3)
        for j in axes(U, 2), i in axes(U, 1)
            Ud[i, j] = U[i, j, d]
        end
        mul!(T1, Cv, Ud)
        mul!(T2, T1, Co')
        for ν in axes(T2, 2), μ in axes(T2, 1)
            D[d, μ, ν] = 2 * (T2[μ, ν] + T2[ν, μ])
        end
    end
    jk_multi!(GD, eri, D)
    for d in axes(U, 3)
        for ν in axes(T2, 2), μ in axes(T2, 1)
            T2[μ, ν] = GD[d, μ, ν]
        end
        mul!(T3, Cv', T2)
        mul!(Ad, T3, Co)
        for j in axes(U, 2), i in axes(U, 1)
            AU[i, j, d] = Ad[i, j] + Δε[i, j] * U[i, j, d]
        end
    end
    return AU
end

"""
    solve_cphf(rhs, eri, Co, Cv, εo, εv; tol, maxiter) -> (U, iterations)

Preconditioned conjugate gradients on `(A + B) U_d = rhs_d` for all right-hand sides together, one
multi-density J/K per iteration; the preconditioner is `ε_a − ε_i`, convergence when every
`‖r_d‖ ≤ tol ‖rhs_d‖`.
"""
function solve_cphf(rhs::Array{Float64, 3}, eri, Co, Cv, εo, εv; tol = 1.0e-10, maxiter = 100)
    Δε = εv .- εo'
    n = size(Co, 1)
    nd = size(rhs, 3)
    b = [norm(view(rhs, :, :, d)) for d in 1:nd]
    D, GD = zeros(nd, n, n), zeros(nd, n, n)
    T1, T2, T3 = zeros(n, size(Co, 2)), zeros(n, n), zeros(size(Cv, 2), n)
    Ud, Ad = zeros(size(Cv, 2), size(Co, 2)), zeros(size(Cv, 2), size(Co, 2))
    U = rhs ./ Δε
    AU = similar(U)
    response_apply!(AU, U, eri, Co, Cv, Δε, D, GD, T1, T2, T3, Ud, Ad)
    r = rhs .- AU
    z = r ./ Δε
    p = copy(z)
    rz = [dot(view(r, :, :, d), view(z, :, :, d)) for d in 1:nd]
    for it in 1:maxiter
        all(d -> norm(view(r, :, :, d)) <= tol * b[d], 1:nd) && return (U, it - 1)
        response_apply!(AU, p, eri, Co, Cv, Δε, D, GD, T1, T2, T3, Ud, Ad)
        for d in 1:nd
            pAp = dot(view(p, :, :, d), view(AU, :, :, d))
            iszero(pAp) && continue
            α = rz[d] / pAp
            U[:, :, d] .+= α .* view(p, :, :, d)
            r[:, :, d] .-= α .* view(AU, :, :, d)
        end
        z .= r ./ Δε
        for d in 1:nd
            rz_new = dot(view(r, :, :, d), view(z, :, :, d))
            β = iszero(rz[d]) ? 0.0 : rz_new / rz[d]
            p[:, :, d] .= view(z, :, :, d) .+ β .* view(p, :, :, d)
            rz[d] = rz_new
        end
    end
    error("probe: CPHF not converged after $maxiter iterations")
end

"""
    taylor_dipole(tb) -> NTuple{3,Matrix}

The dipole matrices (origin 0) of the Taylor-centered basis set `tb`, through the package's generic
dipole kernel.
"""
function taylor_dipole(tb::BasisSet{S}) where {S}
    WS = OneElectronWorkspace{S, typeof(boys!)}
    ws = _one_scratch(WS, _check_lmax(tb), boys!, 1, 0, WS[], Matrix{S}[], nothing)
    Ms, blocks = _three(tb, ws)
    _ordered_pairs!(_dipole_kernel!, Ms, blocks, tb, ws, zero(SVector{3, S}))
    return Ms
end

# tr(P D_k^x) for each axis k and coordinate x, from the dipole matrices of the sub-basis of each
# atom (the pairs on that atom) and of each pair of atoms (the pairs with one function on each), with
# first-order Taylor centers.
function dipole_derivative_term(bs::BasisSet{Float64}, P::Matrix{Float64}, natom::Int)
    T = zeros(3, 3natom)
    for set in atom_sets(natom)
        length(set) <= 2 || continue
        sb = SubBasis{TAYLOR1}(bs, set)
        Dk = taylor_dipole(sb.basis)
        nv = 3 * length(set)
        for k in 1:3, j in axes(Dk[k], 2), i in axes(Dk[k], 1)
            # A pair is counted in the set of exactly its atoms.
            (length(set) == 1 || sb.ao_atom[i] != sb.ao_atom[j]) || continue
            v = Dk[k][i, j]
            pij = P[sb.aomap[i], sb.aomap[j]]
            for u in 1:nv
                T[k, gvar(set, u)] += pij * coefficient(v, ntuple(m -> Int(m == u), Val(NVAR)))
            end
        end
    end
    return T
end

"""
    probe_hessian_b(mol, bs, C, ε, nocc, F; tol) -> (; H, apt, iterations, asym, parts)

The RHF Hessian (`3N × 3N`, before symmetrization) and polar tensor (`3 × 3N`) at the converged
SCF given by its orbitals `C`, energies `ε`, occupied count `nocc` and Fock matrix `F`; `iterations`
the largest CPHF iteration count, `asym` the largest `|H − Hᵀ|`, `parts` the seconds of: fixed
nuclear and one-electron terms, fixed two-electron term, first-order one-electron matrices,
first-order two-electron Fock derivative, the response solves with `P^x` and `W^x`, the response
contraction, the polar tensor's density term and its dipole-derivative term.
"""
function probe_hessian_b(mol::Molecule, bs::BasisSet{Float64}, C::Matrix{Float64}, ε::Vector{Float64}, nocc::Int, F::Matrix{Float64}; tol = 1.0e-10)
    na = length(mol.atoms)
    N = 3na
    n = bs.nao
    Co, Cv = C[:, 1:nocc], C[:, (nocc + 1):end]
    εo, εv = ε[1:nocc], ε[(nocc + 1):end]
    P = 2 .* (Co * Co')
    W = 2 .* (Co * (εo .* Co'))
    t = zeros(8)
    Hfix = zeros(N, N)
    t[1] = @elapsed Hfix .= nuclear_hessian(mol) .+ one_electron_hessian(bs, mol, P, W)
    t[2] = @elapsed Hfix .+= eri_hessian(bs, P, na)
    Sx, hx = zeros(n, n, N), zeros(n, n, N)
    t[3] = @elapsed begin
        S1, h1 = one_electron_first(bs, mol)
        Sx .= S1
        hx .= h1
    end
    Gx = zeros(n, n, N)
    t[4] = @elapsed Gx .= fock_derivative_2e(bs, P, na)
    Fx = hx .+ Gx
    eri = PackedERI(bs)
    Px = zeros(n, n, N)
    Wx = zeros(n, n, N)
    its = 0
    t[5] = @elapsed begin
        Dss = zeros(n, n, N)
        for x in 1:N
            Dss[:, :, x] .= -2 .* (Co * (Co' * Sx[:, :, x] * Co) * Co')
        end
        GD = zeros(N, n, n)
        jk_multi!(GD, eri, permutedims(Dss, (3, 1, 2)))
        Q = zeros(n - nocc, nocc, N)
        for x in 1:N
            Q[:, :, x] .= .-(Cv' * (Fx[:, :, x] .+ GD[x, :, :]) * Co .- (Cv' * Sx[:, :, x] * Co) .* εo')
        end
        U, its = solve_cphf(Q, eri, Co, Cv, εo, εv; tol)
        for x in 1:N
            Py = 2 .* (Cv * U[:, :, x] * Co')
            Px[:, :, x] .= Py .+ Py' .+ Dss[:, :, x]
        end
        jk_multi!(GD, eri, permutedims(Px, (3, 1, 2)))
        for x in 1:N
            Py = Px[:, :, x]
            Wx[:, :, x] .= 0.5 .* (Py * F * P .+ P * (Fx[:, :, x] .+ GD[x, :, :]) * P .+ P * F * Py)
        end
    end
    H = copy(Hfix)
    t[6] = @elapsed for y in 1:N, x in 1:N
        H[x, y] += dot(view(Fx, :, :, x), view(Px, :, :, y)) - dot(view(Sx, :, :, x), view(Wx, :, :, y))
    end
    Dk = dipole(bs)
    apt = zeros(3, N)
    t[7] = @elapsed for x in 1:N, k in 1:3
        a = (x - 1) ÷ 3 + 1
        apt[k, x] = (k == (x - 1) % 3 + 1 ? mol.atoms[a].Z : 0) - dot(view(Px, :, :, x), Dk[k])
    end
    t[8] = @elapsed apt .-= dipole_derivative_term(bs, P, na)
    asym = maximum(abs, H .- H')
    return (; H, apt, iterations = its, asym, parts = t)
end

@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
