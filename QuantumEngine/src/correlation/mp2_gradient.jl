# The nuclear gradient of RI-MP2 and the energy-and-gradient evaluator of Hartree–Fock plus MP2.

"""
    mp2_gradient!(res::GradientResult, ws::MP2GradientWorkspace, gws::GradientWorkspace, scf::SCFResult) -> res

The nuclear gradient of `E_SCF + E_c`, with `E_SCF` the Hartree–Fock or Kohn–Sham energy and `E_c` the RI-MP2 energy (scaled as in [`mp2_relaxed_density!`](@ref)) of the relaxed density that `ws`
holds for `scf`: `res.components.correlation` receives

    E_c^x = tr(P² h^x) + Σ_σ tr(P²_σ G_σ^x[P⁰]) − tr(W² S^x) + 2h Σ_iaP Γ̄^P_ia (ia|P)^x − h Σ_PQ γ_PQ (P|Q)^x
              + Σ_σ tr(P²_σ V_xc,σ^x[P⁰]),
    Γ̄ = V^{-1/2} Γ,   γ_PQ = Σ_iaR Γ̄^P_ia V^{-1/2}_QR B^R_ia,

`h = 2` for a restricted result and `h = 1`, summed over the spins, for an unrestricted one. `G^x` holds the exchange with the exact-exchange
fraction of the run, and the last term, of a Kohn–Sham run only, is the `ws.v.Gxc`. The other components are those of
[`gradient!`](@ref QuantumEngine.Gradients.gradient!) on `gws`. The derivative of `V^{-1}` is that of the full inverse: when the metric drops eigenvalues, the
derivative of the projector onto the kept ones is left out ([`dropped_metric_eigenvalues`](@ref) counts them). Allocates nothing.

For a double hybrid `gws` is built with `pt2_elsewhere = true`.

Throws an `ArgumentError` when the context of `ws` was not built with `deriv_order = 1`, and the errors of `gradient!`.
"""
function mp2_gradient!(
        res::GradientResult{T}, ws::MP2GradientWorkspace{T, N}, gws::GradientWorkspace{T}, scf::SCFResult{R, N, T},
    ) where {T, N, R}
    ws.v.ctx.eng.pairs.deriv_order == 1 || throw(ArgumentError("correlation: the MP2 gradient needs an RIContext built with deriv_order = 1"))
    gradient!(res, gws, scf)
    G = gws.G
    fill!(G, zero(T))
    _correlation_gradient!(G, ws.v, gws, scf)
    c = res.components.correlation
    for A in axes(G, 1), k in 1:3
        c[k, A] = G[A, k]
        res.total[k, A] += G[A, k]
    end
    return res
end

# Adds the gradient of the correlation energy of the relaxed density of `v` to `G` (`natom × 3`).
function _correlation_gradient!(G::Matrix{T}, v::MP2Vectors{T, N}, gws::GradientWorkspace{T}, scf::SCFResult{R, N, T}) where {T, N, R}
    d, nws = v.density, v.nuclear
    fill!(nws.P, zero(T))
    fill!(nws.W, zero(T))
    for σ in 1:N
        _add_scaled!(nws.P, one(T), d.P[σ])
        _add_scaled!(nws.W, one(T), d.W[σ])
    end
    one_electron_gradient!(G, gws.one, nws.P, v.mol)
    pulay_gradient!(G, gws.one, nws.W)
    two_electron_cross_gradient!(G, nws.cross, gws.two, scf, d.P, gws.a_x)
    isempty(v.Gxc) || _add_scaled!(G, one(T), v.Gxc)
    return _fitted_mp2_terms!(G, nws, v, scf)
end

# The three-center and two-center derivatives of the fitted integrals at fixed amplitudes.
function _fitted_mp2_terms!(G::Matrix{T}, nws::_MP2NuclearBuffers{T}, v::MP2Vectors{T, N}, scf::SCFResult) where {T, N}
    ctx = v.ctx
    h = N == 1 ? T(2) : one(T)
    fill!(nws.γ2, zero(T))
    for σ in 1:N
        mul!(nws.Γbarm[σ], nws.Γm[σ], ctx.Vinvhalf)
        mul!(nws.Bbarm[σ], v.ovm[σ], ctx.Vinvhalf)
        mul!(nws.γ2, transpose(nws.Γbarm[σ]), nws.Bbarm[σ], -h, one(T))
    end
    ri_two_center_gradient!(G, ctx, nws.γ2)
    for b in eachindex(nws.blocks)
        w = view(nws.weight, :, 1:length(nws.cols[b]))
        fill!(w, zero(T))
        for σ in 1:N
            C, X = scf.mo_coefficients[σ], nws.X[σ]
            no = size(X, 2)
            Co, Cv = view(C, :, 1:no), view(C, :, (no + 1):size(C, 2))
            for (k, P) in enumerate(nws.cols[b])
                mul!(X, Cv, view(nws.Γbar[σ], :, :, P))
                mul!(nws.M, X, transpose(Co))
                _add_packed_weight!(view(w, :, k), nws.M, 2h)
            end
        end
        ri_three_center_gradient!(G, ctx, w; shells = nws.blocks[b])
    end
    return G
end

"""
    dropped_metric_eigenvalues(ctx::RIContext) -> Int

The number of eigenvalues of the auxiliary metric that the `V^{-1/2}` of `ctx` drops. The derivative of the projector onto the kept ones is not
part of [`mp2_gradient!`](@ref).
"""
function dropped_metric_eigenvalues(ctx::RIContext{T}) where {T}
    # `tr(V^{-1/2} V V^{-1/2})` counts the kept eigenvalues.
    X = ctx.Vinvhalf * two_center(ctx.aux) * ctx.Vinvhalf
    t = zero(T)
    for P in axes(X, 1)
        t += X[P, P]
    end
    return ctx.aux.nao - round(Int, t)
end

"""
    MP2Evaluator(ev::Evaluator; frozen = nothing, aux_basis = "def2-universal-jkfit")

The energy and gradient of Hartree–Fock plus RI-MP2, or of a double hybrid, as an evaluator: `mev(mol)` returns `(E, G)`, the total energy in Ha and its gradient in Ha/bohr
(`3 × natom`), so an [`Evaluator`](@ref QuantumEngine.Gradients.Evaluator) can be replaced by it in the optimizers, the nudged elastic band and the dynamics. `ev` gives the
method with its J/K path, the basis set, the dispersion, the SCF options and the resources; its starting density is kept from call to call. The method is a `HartreeFock`, or a `KohnSham` or `KohnShamWord` whose
functional has a PT2 term, which is scaled by the functional's fractions; it may stand in a `WithSolvation` without a solvent. `frozen` is
the [`FrozenCore`](@ref), or `nothing` for the default of each molecule, and `aux_basis` the fitting set of the correlation, whose file the constructor reads and which is placed on every molecule.
`mev.correlation_energy`, `mev.dropped` and `mev.ev.iterations` describe the last call: the (scaled) MP2 energy, the metric eigenvalues dropped
([`dropped_metric_eigenvalues`](@ref)) and the SCF iterations. The orbital response is solved to a relative residual of 1e-8 (Float64).

Throws an `ArgumentError` for a functional without a PT2 term and for a Hartree–Fock evaluator with `dispersion = true`, since there are no published parameters for MP2 (a `D3BJ` of the caller's is taken), and `NotImplemented` for an evaluator in a solvent.
"""
mutable struct MP2Evaluator{T <: AbstractFloat, E <: Evaluator{T}}
    const ev::E
    const frozen::Union{Nothing, FrozenCore}
    const aux_basis::BasisFile
    correlation_energy::T
    dropped::Int
end

function MP2Evaluator(ev::Evaluator{T}; frozen::Union{Nothing, FrozenCore} = nothing, aux_basis::AbstractString = "def2-universal-jkfit") where {T}
    _pt2_scales(ev.method)
    # The parameters an evaluator finds for its Hartree–Fock method are not those of MP2, which has none: the lookup throws.
    _without_solvent(ev.method) isa HartreeFock && ev.published && d3_parameters(:mp2, T)
    return MP2Evaluator{T, typeof(ev)}(ev, frozen, BasisFile(aux_basis), zero(T), 0)
end

# The PT2 fractions of a Kohn–Sham word; a word without a PT2 term throws.
function _word_fractions(word::Int)
    c = SCF._word_pt2(KOHN_SHAM_WORDS, word, 1)
    all(iszero, c) && throw(ArgumentError(@msg("correlation: the functional $(SCF._word_name(KOHN_SHAM_WORDS, word, 1)) has no PT2 term; an Evaluator gives its gradient")))
    return c
end

# The method and the Fock builder of a run in no solvent, out of their wrapper: `WithSolvation` with the model `:none` gives the SCF of every run of an
# input file one type.
_without_solvent(m::AbstractMethod) = m
_without_solvent(m::WithSolvation) = m.method
_without_solvent(b::AbstractFockBuilder) = b
_without_solvent(b::SolvationBuilder) = b.inner

# The factors of the opposite-spin and same-spin MP2 energies of a method; the methods without a gradient throw.
_pt2_scales(::HartreeFock) = (1.0, 1.0)
function _pt2_scales(m::KohnSham)
    c = map(Float64, pt2(m.spec))
    all(iszero, c) && throw(ArgumentError(@msg("correlation: the functional $(m.spec.name) has no PT2 term; an Evaluator gives its gradient")))
    return c
end
_pt2_scales(m::KohnShamWord) = _word_fractions(m.word)
_pt2_scales(m::WithSolvation) = m.options.model === :none ? _pt2_scales(m.method) : throw(NotImplemented("11-solvation §MP2 gradient", "the MP2 gradient in a solvent is not built"))

Gradients.mp2_evaluator(ev::Evaluator, aux_basis::String) = MP2Evaluator(ev; aux_basis)
Gradients._scf_evaluator(mev::MP2Evaluator) = mev.ev

function (mev::MP2Evaluator{T})(mol::Molecule) where {T}
    ev = mev.ev
    isempty(ev.dispersion) || check_elements(mol)
    bs = build_basis(mol, ev.basis, T)
    method = _method_for(ev.method, mol, ev.aux, T)
    warm = _same_atoms(ev, mol)
    if _runs_unrestricted(ev, mol)
        return _mp2_evaluate(mev, UnrestrictedReference(), mol, bs, method, warm, ev.guess2)
    else
        return _mp2_evaluate(mev, RestrictedReference(), mol, bs, method, warm, ev.guess1)
    end
end

function _mp2_evaluate(mev::MP2Evaluator, ref, mol, bs, method, warm::Bool, store)
    if warm && !isempty(store)
        return _mp2_run(mev, ref, mol, bs, method, store[1], store)
    else
        return _mp2_run(mev, ref, mol, bs, method, _first_guess(mev.ev, ref), store)
    end
end

function _mp2_run(mev::MP2Evaluator{T}, ref, mol, bs::BasisSet{T}, method, guess, store) where {T}
    ev = mev.ev
    ev.workers = ev.nworkers
    st = SCFState(ref, mol, bs, method; options = ev.options, guess)
    scf = try
        resume_scf(st)
    finally
        # The workspaces of the density and of the gradient need the threads that the builder's workers hold.
        close(st)
    end
    r = Gradients.mp2_energy_gradient(mol, bs, scf, _without_solvent(st.builder), build_basis(mol, mev.aux_basis, T); mev.frozen, c = _pt2_scales(method), ev.nworkers, ev.memory_limit_bytes)
    _remember(ev, mol, r.path, scf, store)
    mev.correlation_energy = r.correlation_energy
    mev.dropped = r.dropped
    E = r.energy + Gradients._with_dispersion(r.gradient, ev.dispersion, mol)
    return (E, r.gradient.total)
end

# The exchange-correlation term of a run, none for Hartree–Fock.
_kernel_term(::HFBuilder) = nothing
_kernel_term(b::KSBuilder) = b.xc
_kernel_term(b::AbstractFockBuilder) =
    throw(ArgumentError(@msg("correlation: the MP2 gradient takes an HFBuilder or a KSBuilder, not a $(string(nameof(typeof(b))))")))

# The workers of the kernel and of the exact J and K of the response, which hold `n - 1` threads together.
_response_workers(::Nothing, n::Int) = (1, n)
_response_workers(::Any, n::Int) = (cld(n + 1, 2), n + 1 - cld(n + 1, 2))

# The kernel workspace of the response of `spins` densities on the grid and the functional of the run, for one density at a time, and the bytes left of
# the limit. The right-hand side, the response, the energy-weighted density and the traced gradient read one kernel, kept at the grid points when `reserve` bytes stay free.
_response_kernel(::Nothing, bs, mol, nworkers::Int, memory_limit_bytes::Int, spins::Int, reserve::Integer) = nothing, memory_limit_bytes
function _response_kernel(t::XCTerm, bs::BasisSet, mol::Molecule, nworkers::Int, memory_limit_bytes::Int, spins::Int, reserve::Integer)
    keep, left = _kernel_memory(t.ws, bs, mol, nworkers, memory_limit_bytes, spins, reserve)
    return _traced_kernel(t.ws, bs, mol, nworkers, keep), left
end
# For a Kohn–Sham word the slots of the double hybrids alone can hold a workspace: no other functional has a PT2 term, so none of their
# second-order kernels is compiled for it.
function _response_kernel(t::XCSumTerm{T}, bs::BasisSet{T}, mol::Molecule, nworkers::Int, memory_limit_bytes::Int, spins::Int, reserve::Integer) where {T}
    _word_fractions(t.which)
    keep, left = SCF._on_slot(ws -> _kernel_memory(ws, bs, mol, nworkers, memory_limit_bytes, spins, reserve), t.slots, t.which, 1)
    return XCSecondSum{T}(t.which, _pt2_slots(t.slots, KOHN_SHAM_WORDS, bs, mol, nworkers, keep)), left
end

# The spins whose kernel is kept, `spins` or 0, and the bytes left of the limit.
function _kernel_memory(ws::XCWorkspace, bs::BasisSet{T}, mol::Molecule, nworkers::Int, memory_limit_bytes::Int, spins::Int, reserve::Integer) where {T}
    grid = ws.job.grid
    need = xc_second_bytes(T, bs.nao, length(mol.atoms), grid.max_batch; nworkers, nmax = 1)
    _check_bytes("the exchange-correlation kernel of the orbital response", need, memory_limit_bytes)
    left = memory_limit_bytes - Int(need)
    table = _kernel_rows(ws.family, spins) * sizeof(grid.weights)
    return table <= left - reserve ? (spins, left - table) : (0, left)
end

_traced_kernel(ws::XCWorkspace, bs, mol, nworkers::Int, keep::Int) =
    XCSecondWorkspace(XCSpec(ws.name, ws.job.f, ws.family), ws.job.grid, bs, mol, Val(:gradient); nworkers, nmax = 1, keep)

_pt2_slots(::Tuple{}, ::Tuple{}, bs, mol, nworkers::Int, keep::Int) = ()
_pt2_slots(slots::Tuple, words::Tuple, bs, mol, nworkers::Int, keep::Int) =
    (_pt2_slot(first(slots), first(words), bs, mol, nworkers, keep), _pt2_slots(Base.tail(slots), Base.tail(words), bs, mol, nworkers, keep)...)
_pt2_slot(::Vector, ::Val, bs, mol, nworkers::Int, keep::Int) = ()
for word in filter(v -> !all(iszero, pt2(resolve_functional(v))), KOHN_SHAM_WORDS)
    @eval _pt2_slot(here::Vector, ::$(typeof(word)), bs, mol, nworkers::Int, keep::Int) = [_traced_kernel(ws, bs, mol, nworkers, keep) for ws in here]
end

function Gradients.mp2_energy_gradient(
        mol::Molecule, bs::BasisSet{T}, scf::SCFResult, builder, aux::BasisSet{T}; frozen::Union{Nothing, FrozenCore} = nothing, c::NTuple{2, Real} = (1, 1),
        nworkers::Int = 1, memory_limit_bytes::Int = 512_000_000,
    ) where {T}
    term = _kernel_term(builder)
    ctx = RIContext(bs, aux; deriv_order = 1, max_occupied = 0, memory_limit_bytes, nworkers)
    # The workers of a context that is not in core, of the kernel and of the response never run beside those of the gradient.
    ws, dropped = try
        # The density holds more than the three-center integrals. Only a context in core has stopped its workers by now.
        ctx.in_core || throw(ArgumentError(@msg("correlation: the fitted integrals of the MP2 gradient do not fit memory_limit_bytes = $(memory_limit_bytes)")))
        w_xc, response_workers = _response_workers(term, nworkers)
        no = length(scf.density) == 1 ? (scf.n_alpha,) : (scf.n_alpha, scf.n_beta)
        nv = map(k -> size(scf.mo_coefficients[1], 2) - k, no)
        # Four times the need of the MP2 workspace leaves its buffers and its response more than that need, of which they take a few matrices of the basis set.
        reserve = 4 * _mp2_workspace_bytes(ctx, builder, bs.nao, no, nv, 1)
        xc, limit = _response_kernel(term, bs, mol, w_xc, memory_limit_bytes, length(scf.density), reserve)
        try
            w = MP2GradientWorkspace(scf, builder, ctx, mol; frozen = isnothing(frozen) ? frozen_core(mol) : frozen, memory_limit_bytes = limit, response_workers, xc)
            try
                mp2_relaxed_density!(w, scf; c, response_tol = T === Float64 ? 1.0e-8 : 1.0e-4)
            finally
                close(w)
            end
            w, dropped_metric_eigenvalues(ctx)
        finally
            isnothing(xc) || close(xc)
        end
    finally
        close(ctx)
    end
    gws = GradientWorkspace(mol, bs, builder; nworkers, memory_limit_bytes, pt2_elsewhere = true)
    try
        res = mp2_gradient!(GradientResult{T}(length(mol.atoms)), ws, gws, scf)
        E = ws.v.density.E
        return (; energy = scf.energy + E, gradient = res, correlation_energy = E, dropped, path = _path_label(builder, gws))
    finally
        close(gws)
    end
end
