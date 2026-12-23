# Raman activities from the nuclear derivatives of the polarizability.
#
# With E(F) the energy in a uniform field F, α_ij = −∂²E/∂F_i∂F_j, so ∂α_ij/∂x = −∂³E/∂F_i∂F_j∂x: the nuclear gradient at
# fixed nuclei, differentiated twice in the field. The basis does not depend on the field, so the first- and second-order
# densities P^i, P^ij and the second-order energy-weighted density W^ij are all it takes, six solves whatever the number of atoms:
#
#     −∂α_ij/∂x = tr(P^ij h^x) + tr(P^i D_j^x) + tr(P^j D_i^x) + b^x(P^ij, P) + b^x(P^i, P^j) − tr(W^ij S^x) + E_xc^{x,ij}
#
# with D^x the derivative of the dipole matrices, b^x the bilinear form of the two-electron gradient (exact exchange in the fraction of the functional) and
# E_xc^{x,ij} the second field derivative of the gradient of the exchange-correlation energy (zero for Hartree–Fock).
#
# Per spin, in the basis of the occupied (o) and virtual (v) orbitals, the density is a projector, P = P², and commutes
# with F. Differentiated twice in the field, with P^i_vo = U^i:
#
#     P^ij_oo = −(U^iᵀU^j + U^jᵀU^i),   P^ij_vv = U^iU^jᵀ + U^jU^iᵀ,
#     (A + B) U^ij = −(G[P^ij_oo + P^ij_vv] + g^ij + [F^i, P^j] + [F^j, P^i])_vo,   F^ij = G[P^ij] + g^ij,
#     W^ij = the nine terms of ∂²(P F P)/∂F_i∂F_j,
#
# with g^ij the second derivative of the exchange-correlation potential along P^i and P^j.

"The pairs of field components, in the order of the third index of the second-order matrices."
const FIELD_PAIRS = _FIELD_PAIRS

"""
    FieldSecondOrder{T, N}

The second-order response of a converged result to a uniform electric field ([`field_second_order`](@ref)), one array per
spin whose third index is the pair of field components of [`FIELD_PAIRS`](@ref): the densities `P` and the energy-weighted
densities `W` (`nao × nao × 6`), each `∂²/∂F_i∂F_j`, for a restricted result the totals; with the number of `iterations` and the largest relative
`residual` of the solve.
"""
struct FieldSecondOrder{T <: AbstractFloat, N}
    P::NTuple{N, Array{T, 3}}
    W::NTuple{N, Array{T, 3}}
    iterations::Int
    residual::T
end

"""
    field_second_order(rws::ResponseWorkspace{T, N}, fr::FieldResponse{T, N}, scf::SCFResult; tol, maxiter = 50, potential = nothing) -> FieldSecondOrder{T, N}

The second-order response to the field of the result `scf`, from its first-order response `fr` and the response
workspace `rws` with room for six right-hand sides. A Kohn–Sham result needs in `potential` the matrices of
[`xc_second_potential!`](@ref QuantumEngine.DFT.xc_second_potential!) along `fr.P`, one array per spin. Throws the errors of [`solve_response!`](@ref QuantumEngine.SCF.solve_response!).
"""
function field_second_order(
        rws::ResponseWorkspace{T, N}, fr::FieldResponse{T, N}, scf::SCFResult{R, N, T}; tol::Real, maxiter::Int = 50,
        potential::Union{Nothing, NTuple{N, Array{T, 3}}} = nothing,
    ) where {T, N, R}
    n = size(scf.fock[1], 1)
    g = N == 1 ? T(2) : one(T)
    # The orbitals of each spin, occupied before virtual, and the first-order Fock matrices between them.
    C = ntuple(σ -> [rws.v.Co[σ] rws.v.Cv[σ]], Val(N))
    no = ntuple(σ -> size(rws.v.Co[σ], 2), Val(N))
    F1 = ntuple(σ -> ntuple(i -> transpose(C[σ]) * fr.F[σ][:, :, i] * C[σ], Val(3)), Val(N))
    stack() = ntuple(_ -> zeros(T, n, n, 6), Val(N))
    P2, G, W2 = stack(), stack(), stack()
    # P^ij between the orbitals of each spin, its occupied and virtual blocks first.
    Pm = ntuple(σ -> [_projector_blocks(fr.U[σ], no[σ], size(C[σ], 2), i, j) for (i, j) in FIELD_PAIRS], Val(N))
    for σ in 1:N, k in 1:6
        P2[σ][:, :, k] = g .* (C[σ] * Pm[σ][k] * transpose(C[σ]))
    end
    response_apply!(G, rws, P2)
    _add_potential!(G, potential)
    Q = ntuple(σ -> zeros(T, size(fr.U[σ], 1), no[σ], 6), Val(N))
    for σ in 1:N, k in 1:6
        i, j = FIELD_PAIRS[k]
        Q[σ][:, :, k] = -(transpose(rws.v.Cv[σ]) * G[σ][:, :, k] * rws.v.Co[σ])
        _subtract_commutator!(view(Q[σ], :, :, k), F1[σ][i], fr.U[σ][:, :, j], no[σ])
        _subtract_commutator!(view(Q[σ], :, :, k), F1[σ][j], fr.U[σ][:, :, i], no[σ])
    end
    U2 = map(zero, Q)
    iterations, residual = solve_response!(U2, rws, Q; tol, maxiter)
    for σ in 1:N, k in 1:6
        o, v = 1:no[σ], (no[σ] + 1):size(C[σ], 2)
        Pm[σ][k][v, o] = U2[σ][:, :, k]
        Pm[σ][k][o, v] = transpose(U2[σ][:, :, k])
        P2[σ][:, :, k] = g .* (C[σ] * Pm[σ][k] * transpose(C[σ]))
    end
    response_apply!(G, rws, P2)
    _add_potential!(G, potential)
    for σ in 1:N
        F0 = transpose(C[σ]) * scf.fock[σ] * C[σ]
        P1 = ntuple(i -> _first_order_block(fr.U[σ][:, :, i], no[σ], size(C[σ], 2)), Val(3))
        for k in 1:6
            i, j = FIELD_PAIRS[k]
            F2 = transpose(C[σ]) * G[σ][:, :, k] * C[σ]
            W2[σ][:, :, k] = g .* (C[σ] * _second_weighted(Pm[σ][k], P1[i], P1[j], F0, F1[σ][i], F1[σ][j], F2, no[σ]) * transpose(C[σ]))
        end
    end
    return FieldSecondOrder{T, N}(P2, W2, iterations, residual)
end

_add_potential!(G::Tuple, ::Nothing) = nothing
function _add_potential!(G::Tuple, V::Tuple)
    for σ in eachindex(G, V), i in eachindex(G[σ], V[σ])
        G[σ][i] += V[σ][i]
    end
    return nothing
end

# The occupied and virtual blocks of `P^ij`, in the full `m × m` matrix.
function _projector_blocks(U::Array{T, 3}, no::Int, m::Int, i::Int, j::Int) where {T}
    P = zeros(T, m, m)
    A, B = U[:, :, i], U[:, :, j]
    OO, VV = transpose(A) * B, A * transpose(B)
    P[1:no, 1:no] = .-(OO .+ transpose(OO))
    P[(no + 1):m, (no + 1):m] = VV .+ transpose(VV)
    return P
end

# `P^i` between the orbitals: `U` in its virtual–occupied block and the transpose.
function _first_order_block(U::Matrix{T}, no::Int, m::Int) where {T}
    P = zeros(T, m, m)
    P[(no + 1):m, 1:no] = U
    P[1:no, (no + 1):m] = transpose(U)
    return P
end

# `Q −= [F, P^j]_vo = F_vv U − U F_oo`.
function _subtract_commutator!(Q::AbstractMatrix{T}, F::Matrix{T}, U::Matrix{T}, no::Int) where {T}
    for i in axes(U, 2), a in axes(U, 1)
        s = zero(T)
        for b in axes(U, 1)
            s += F[no + a, no + b] * U[b, i]
        end
        for k in axes(U, 2)
            s -= U[a, k] * F[k, i]
        end
        Q[a, i] -= s
    end
    return Q
end

# `∂²(P F P)/∂F_i∂F_j` between the orbitals, `P` the projector on the first `no`.
function _second_weighted(P2::M, Pi::M, Pj::M, F::M, Fi::M, Fj::M, F2::M, no::Int) where {M <: Matrix}
    # `X P` keeps the occupied columns of `X`; the terms with `P` on the right come with their transposes.
    R = P2 * F .+ Pi * Fj .+ Pj * Fi
    R[:, (no + 1):end] .= 0
    W = R .+ transpose(R)
    W[1:no, 1:no] .+= view(F2, 1:no, 1:no)
    X = Pi * F * Pj
    return W .+ X .+ transpose(X)
end

"""
    raman_activities(dα::AbstractArray{<:Real, 3}, va::VibrationalAnalysis) -> Vector

The Raman scattering activity `45 α′² + 7 γ′²` (Å⁴/amu) of each mode of `va`, in its order, from the derivatives `dα[i, j, x] = ∂α_ij/∂X_x` (a₀²) of the
polarizability along the `3N` nuclear coordinates ([`polarizability_gradient`](@ref)). Along the mass-weighted normal coordinate of
mode `m` the derivative is `Σ_x dα[:, :, x] q_xm / √m_x`, `α′` a third of its trace and `γ′²` its anisotropy
`½[(a_xx − a_yy)² + (a_yy − a_zz)² + (a_zz − a_xx)²] + 3(a_xy² + a_yz² + a_xz²)`. Every mode is given, also one of low frequency. Throws a
`DimensionMismatch` for a `dα` that is not `3 × 3 × 3N`.
"""
function raman_activities(dα::AbstractArray{<:Real, 3}, va::VibrationalAnalysis{T}) where {T}
    Base.require_one_based_indexing(dα)
    n = 3 * length(va.masses)
    size(dα) == (3, 3, n) ||
        throw(DimensionMismatch(@msg("response: the polarizability derivatives are $(size(dα, 1))×$(size(dα, 2))×$(size(dα, 3)), the analysis needs 3×3×$(n)")))
    S = zeros(T, size(va.modes, 2))
    for m in axes(va.modes, 2)
        a = zero(SMatrix{3, 3, T, 9})
        for x in 1:n
            w = va.modes[x, m] / sqrt(va.masses[cld(x, 3)])
            a += w * SMatrix{3, 3, T, 9}(ntuple(k -> T(dα[mod1(k, 3), cld(k, 3), x]), Val(9)))
        end
        a *= T(BOHR_TO_ANGSTROM)^2
        mean = (a[1, 1] + a[2, 2] + a[3, 3]) / 3
        aniso = ((a[1, 1] - a[2, 2])^2 + (a[2, 2] - a[3, 3])^2 + (a[3, 3] - a[1, 1])^2) / 2 + 3 * (a[1, 2]^2 + a[2, 3]^2 + a[1, 3]^2)
        S[m] = 45 * mean^2 + 7 * aniso
    end
    return S
end

"""
    polarizability_gradient(ev::Evaluator{T}, mol; tol = max(1e-8, √eps(T)/2), maxiter = 50) -> Array{T, 3}

The derivatives `dα[i, j, x] = ∂α_ij/∂X_x` (a₀², `3 × 3 × 3N`, `x = 3(a − 1) + k` for the coordinate `k` of atom `a`) of the static
polarizability of the Hartree–Fock or Kohn–Sham method of `ev` at `mol`, with the reference and first guess of `ev`: the analytic third
derivatives of the energy, from the responses of first and second order in the field ([`cphf_electric`](@ref),
[`field_second_order`](@ref)), each solved to the relative residual `tol`, one pass over the derivatives of the two-electron
integrals, and for a functional two over its grid, whose points move with the nuclei. The self-consistent field runs from the default guess with the options, workers and memory limit of `ev`.

Throws `NotImplemented` for another method and for a double hybrid, and an `ArgumentError` when the matrices of the derivatives do not
fit the memory limit, both before anything is computed; an `ArgumentError` after the self-consistent field when the field derivatives of the functional do not
fit it; and the errors of the run and of the solves.
"""
function polarizability_gradient(ev::Evaluator{T}, mol::Molecule; tol::Real = max(T(1.0e-8), sqrt(eps(T)) / 2), maxiter::Int = 50) where {T}
    Base.require_one_based_indexing(mol.atoms)
    _check_raman_method(ev.method)
    bs = build_basis(mol, ev.basis, T)
    method = _method_for(ev.method, mol, ev.aux, T)
    limited = _with_workers(ev, run_workers(method, bs, ev.nworkers))
    # One branch per reference, so that each call below is concretely typed.
    _runs_unrestricted(ev, mol) && return _polarizability_gradient(UnrestrictedReference(), limited, method, mol, bs, tol, maxiter)
    return _polarizability_gradient(RestrictedReference(), limited, method, mol, bs, tol, maxiter)
end

_check_raman_method(::Union{HartreeFock, KohnSham}) = nothing
_check_raman_method(m::AbstractMethod) =
    throw(NotImplemented("10 §Raman", @msg("response: the polarizability derivatives of $(nameof(typeof(m))) are not built; those of HartreeFock and KohnSham are")))

function _polarizability_gradient(ref, ev::Evaluator{T}, method, mol::Molecule, bs::BasisSet{T}, tol::Real, maxiter::Int) where {T}
    _check_raman_memory(ref, ev, bs)
    scf, builder = _converged_run(ref, ev, method, mol, bs)
    return _field_derivatives(scf, builder, ev, mol, bs, tol, maxiter)[2]
end

# The square matrices that live together beside the response workspace: per spin 6 of the first-order response, 3 first-order Fock matrices between
# orbitals, 24 of second order and 6 of the potential of a functional; the dipole matrices, the density copies of the contraction, the one-electron derivatives and one block of dipole derivatives.
function _check_raman_memory(ref, ev::Evaluator{T}, bs::BasisSet) where {T}
    bytes = (39 * (ref isa RestrictedReference ? 1 : 2) + 3 + 20 + 9 + 3) * bs.nao^2 * sizeof(T)
    bytes <= ev.memory_limit_bytes ||
        throw(ArgumentError(@msg("response: the polarizability derivatives need $(bytes) bytes of matrices, above memory_limit_bytes = $(ev.memory_limit_bytes)")))
    return nothing
end

# The polarizability of the converged result `scf` before symmetrization and its derivatives.
function _field_derivatives(scf::SCFResult{R, N, T}, builder, ev::Evaluator{T}, mol::Molecule, bs::BasisSet{T}, tol::Real, maxiter::Int) where {R, N, T}
    D = dipole(bs)
    # The workers of one part stop before the next starts its own: the field kernel runs between the two solves.
    solve(f::F, nmax::Int) where {F} = begin
        op = ResponseOperator(scf, builder, mol, bs; nmax, memory_limit_bytes = ev.memory_limit_bytes, nworkers = ev.nworkers)
        try
            f(op.rws)
        finally
            close(op)
        end
    end
    fr = solve(rws -> _field_response(rws, D, tol, maxiter), 3)
    term = _xc_term(builder)
    potential = _second_potential(term, scf, fr, ev, mol, bs)
    second = solve(rws -> field_second_order(rws, fr, scf; tol, maxiter, potential), 6)
    G = _one_electron_field(mol, bs, _spin_sum(second.P), _spin_sum(second.W), ev.nworkers)
    G .+= _two_electron_field(builder, scf, fr, second, ev, mol, bs, exact_exchange(builder))
    isnothing(term) || (G .+= _xc_field(term, scf, fr, second, ev, mol, bs))
    dα = _dipole_field(mol, bs, _spin_sum(fr.P), ev.memory_limit_bytes)
    for k in 1:6
        i, j = FIELD_PAIRS[k]
        for a in axes(G, 1), c in 1:3
            x = 3 * (a - 1) + c
            v = -(G[a, c, k] + dα[i, j, x])
            dα[i, j, x] = v
            dα[j, i, x] = v
        end
    end
    return _polarizability(fr, D), dα
end

# The field kernel of an exchange-correlation term on the grid of the run, on as many workers as the memory limit holds.
function _field_kernel(t::XCWorkspace{T}, bs::BasisSet, mol::Molecule, nworkers::Int, nspin::Int, memory_limit_bytes::Int) where {T}
    grid = t.job.grid
    bytes(w) = xc_field_bytes(T, bs.nao, length(mol.atoms), grid.max_batch; nworkers = w, nspin)
    w = nworkers
    while w > 1 && bytes(w) > memory_limit_bytes
        w -= 1
    end
    bytes(w) <= memory_limit_bytes ||
        throw(ArgumentError(@msg("response: the field derivatives of the functional need $(Int(bytes(1))) bytes, above memory_limit_bytes = $(memory_limit_bytes)")))
    return XCFieldWorkspace(XCSpec(t.name, t.job.f, t.family), grid, bs, mol; nworkers = w, nspin)
end

# `g^ij` per spin; nothing for Hartree–Fock.
_second_potential(::Nothing, scf::SCFResult, fr::FieldResponse, ev::Evaluator, mol::Molecule, bs::BasisSet) = nothing
_second_potential(t::XCTerm, a...) = _second_potential(t.ws, a...)
_second_potential(t::XCSumTerm, a...) = _on_slot(ws -> _second_potential(ws, a...), t.slots, t.which, 1)
function _second_potential(t::XCWorkspace, scf::SCFResult{R, N, T}, fr::FieldResponse{T, N}, ev::Evaluator, mol::Molecule, bs::BasisSet{T}) where {R, N, T}
    V = ntuple(_ -> zeros(T, bs.nao, bs.nao, 6), Val(N))
    ws = _field_kernel(t, bs, mol, ev.nworkers, N, ev.memory_limit_bytes)
    try
        xc_second_potential!(V..., ws, scf.density..., fr.P...)
    finally
        close(ws)
    end
    return V
end

# `E_xc^{x,ij}` for the six pairs.
_xc_field(t::XCTerm, a...) = _xc_field(t.ws, a...)
_xc_field(t::XCSumTerm, a...) = _on_slot(ws -> _xc_field(ws, a...), t.slots, t.which, 1)
function _xc_field(t::XCWorkspace, scf::SCFResult{R, N, T}, fr::FieldResponse{T, N}, second::FieldSecondOrder{T, N}, ev::Evaluator, mol::Molecule, bs::BasisSet{T}) where {R, N, T}
    G = zeros(T, length(mol.atoms), 3, 6)
    ws = _field_kernel(t, bs, mol, ev.nworkers, N, ev.memory_limit_bytes)
    try
        xc_gradient_field!(G, ws, scf.density..., fr.P..., second.P...)
    finally
        close(ws)
    end
    return G
end

# `b^x(P^ij, P⁰) + b^x(P^i, P^j)` for the six pairs, `b` the bilinear form of the two-electron energy with the fraction `cx` of exact exchange on the path of
# the builder.
_two_electron_field(b::KSBuilder, scf::SCFResult, fr::FieldResponse, second::FieldSecondOrder, ev::Evaluator{T}, mol::Molecule, bs::BasisSet{T}, cx::T) where {T} =
    _two_electron_field(b.hf, scf, fr, second, ev, mol, bs, cx)
_two_electron_field(::HFBuilder, scf::SCFResult, fr::FieldResponse, second::FieldSecondOrder, ev::Evaluator{T}, mol::Molecule, bs::BasisSet{T}, cx::T) where {T} =
    _exact_field(scf, fr, second, ev, mol, bs, cx, one(T))
function _two_electron_field(b::RIBuilder{T, <:RIJ}, scf::SCFResult, fr::FieldResponse, second::FieldSecondOrder, ev::Evaluator{T}, mol::Molecule, bs::BasisSet{T}, cx::T) where {T}
    G = _fitted_field(b, scf, fr, second, ev, mol, bs, cx, true, false)
    iszero(cx) || (G .+= _exact_field(scf, fr, second, ev, mol, bs, cx, zero(T)))
    return G
end
function _two_electron_field(b::RIBuilder{T, <:RIK}, scf::SCFResult, fr::FieldResponse, second::FieldSecondOrder, ev::Evaluator{T}, mol::Molecule, bs::BasisSet{T}, cx::T) where {T}
    G = _exact_field(scf, fr, second, ev, mol, bs, zero(T), one(T))
    iszero(cx) || (G .+= _fitted_field(b, scf, fr, second, ev, mol, bs, cx, false, true))
    return G
end
_two_electron_field(b::RIBuilder{T, <:RIJK}, scf::SCFResult, fr::FieldResponse, second::FieldSecondOrder, ev::Evaluator{T}, mol::Molecule, bs::BasisSet{T}, cx::T) where {T} =
    _fitted_field(b, scf, fr, second, ev, mol, bs, cx, true, !iszero(cx))

function _exact_field(scf::SCFResult, fr::FieldResponse, second::FieldSecondOrder, ev::Evaluator{T}, mol::Molecule, bs::BasisSet{T}, exx::T, coulomb::T) where {T}
    G = zeros(T, length(mol.atoms), 3, 6)
    eng = MDEngine(bs; deriv_order = 1)
    fws = FieldGradientWorkspace(eng; nworkers = ev.nworkers)
    try
        field_gradient_contract!(G, fws, eng, scf.density, fr.P, second.P; exx, coulomb)
    finally
        close(fws)
    end
    return G
end

# The fitted Coulomb (`do_j`) and exchange (`do_k`) parts, by the derivative of a density in the field of a density made of orbitals. That is `P⁰` itself; and
# `P^i = (P[A + B] − P[A − B])/2` with `A = C_o`, `B = C_v U^i` and `P[C]` the density of the occupied orbitals `C`.
function _fitted_field(
        b::RIBuilder{T}, scf::SCFResult{R, N, T}, fr::FieldResponse{T, N}, second::FieldSecondOrder{T, N}, ev::Evaluator{T}, mol::Molecule, bs::BasisSet{T},
        cx::T, do_j::Bool, do_k::Bool,
    ) where {T, R, N}
    natom = length(mol.atoms)
    G = zeros(T, natom, 3, 6)
    two = TwoElectronGradientWorkspace(b, bs; nworkers = ev.nworkers, memory_limit_bytes = ev.memory_limit_bytes)
    try
        ws = TwoElectronCrossWorkspace(b, bs, natom, N)
        add(k, of, D) = _fitted_cross!(view(G, :, :, k), ws, two, of, D, cx, do_j, do_k)
        for k in 1:6
            add(k, scf, map(P -> P[:, :, k], second.P))
        end
        for i in 1:3, s in (one(T), -one(T))
            of = _orbital_density(scf, ntuple(σ -> _occupied(scf, σ) .+ s .* (_virtual(scf, σ) * fr.U[σ][:, :, i]), Val(N)))
            for k in 1:6
                first(FIELD_PAIRS[k]) == i || continue
                j = last(FIELD_PAIRS[k])
                add(k, of, map(P -> (s / 2) .* P[:, :, j], fr.P))
            end
        end
    finally
        close(two)
    end
    return G
end

# `scf` with the occupied orbitals `C` alone and their density.
function _orbital_density(scf::SCFResult{R, N, T}, C::NTuple{N, Matrix{T}}) where {R, N, T}
    g = N == 1 ? T(2) : one(T)
    return SCFResult{R, N, T}(
        scf.reference, scf.energy, scf.iterations, map(c -> g .* (c * transpose(c)), C), scf.fock, C, ntuple(σ -> zeros(T, size(C[σ], 2)), Val(N)),
        ntuple(σ -> fill(g, size(C[σ], 2)), Val(N)), scf.n_alpha, scf.n_beta, scf.energy_components, scf.history,
    )
end

_spin_sum(A::NTuple{1}) = A[1]
_spin_sum(A::NTuple{2}) = A[1] .+ A[2]

# `G[a, c, k] = tr(P^k h^x) − tr(W^k S^x)` for the coordinate `c` of atom `a` and the six pairs `k`, with the derivative integrals of each atom formed once.
function _one_electron_field(mol::Molecule, bs::BasisSet{T}, P::Array{T, 3}, W::Array{T, 3}, nworkers::Int) where {T}
    G = zeros(T, length(mol.atoms), 3, 6)
    ws = OneElectronWorkspace(bs; nworkers)
    try
        n = bs.nao
        dT, dV, dS = ntuple(_ -> zeros(T, n, n), Val(3)), ntuple(_ -> zeros(T, n, n), Val(3)), ntuple(_ -> zeros(T, n, n), Val(3))
        for a in axes(G, 1)
            kinetic_gradient!(dT, bs, a, ws)
            nuclear_attraction_gradient!(dV, bs, mol, a, ws)
            overlap_gradient!(dS, bs, a, ws)
            for k in axes(G, 3), c in 1:3
                s = zero(T)
                for ν in 1:n, μ in 1:n
                    s += P[μ, ν, k] * (dT[c][μ, ν] + dV[c][μ, ν]) - W[μ, ν, k] * dS[c][μ, ν]
                end
                G[a, c, k] = s
            end
        end
    finally
        close(ws)
    end
    return G
end

# `tr(P^i D_j^x) + tr(P^j D_i^x)` for `i ≤ j` in `[i, j, x]`, the dipole derivatives in blocks of coordinates that fit the memory limit.
function _dipole_field(mol::Molecule, bs::BasisSet{T}, P::Array{T, 3}, memory_limit_bytes::Int) where {T}
    n, n3 = bs.nao, 3 * length(mol.atoms)
    # `dipole_derivative!` runs on the calling task.
    pws = PerturbedWorkspace(bs, mol; nworkers = 1, memory_limit_bytes)
    try
        b = clamp(memory_limit_bytes ÷ (3 * n * n * sizeof(T)), 1, min(pws.block, n3))
        Dx = zeros(T, 3, n, n, b)
        M = zeros(T, 3, 3, n3)
        for x0 in 1:b:n3
            xs = x0:min(x0 + b - 1, n3)
            dipole_derivative!(view(Dx, :, :, :, 1:length(xs)), pws, bs; coords = xs)
            for (l, x) in enumerate(xs), ν in 1:n, μ in 1:n, j in 1:3, i in 1:3
                M[i, j, x] += P[μ, ν, i] * Dx[j, μ, ν, l]
            end
        end
        for x in 1:n3, j in 1:3, i in 1:j
            M[i, j, x] = M[i, j, x] + M[j, i, x]
        end
        return M
    finally
        close(pws)
    end
end
