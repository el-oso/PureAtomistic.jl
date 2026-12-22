# The matrices of the linear response of a converged result as an operator on blocks of trial vectors.
#
# Per spin σ, with a trial vector X_σ (n_v × n_o), S_σ = C_v X_σ C_oᵀ + h.c. and N_σ = C_v X_σ C_oᵀ − h.c.:
#
#     (A + B) X = (ε_a − ε_i) X + C_vᵀ G_σ[S] C_o
#     (A − B) X = (ε_a − ε_i) X − c_x C_vᵀ K[N_σ] C_o
#     A X = ((A + B) X + (A − B) X) / 2
#
# with the operator G of `SCF.response_apply!`: S_α = S_β for a singlet and S_β = −S_α for a triplet of
# a restricted result.

"""
    ResponseOperator(scf::SCFResult, builder, mol, bs; triplet = false, nmax, nworkers = 1,
                     memory_limit_bytes = 2^31) -> ResponseOperator

The matrices `A + B` and `A − B` of the linear response of the converged Hartree–Fock or Kohn–Sham result `scf`
of `mol` in the basis `bs`, with the Fock builder `builder` of its run, as an operator on trial vectors
([`products!`](@ref QuantumEngine.SCF.products!)). The vectors have the length `m = Σ_σ n_v,σ n_o,σ`: the
`n_v × n_o` amplitudes of each spin channel in column-major order, α before β. `triplet` takes the triplet
instead of the singlet states of a restricted result. A product takes `nmax` vectors per pass over the
integrals and the grid, fewer when their matrices do not fit in `memory_limit_bytes`, which changes the time
and not the result. The limit does not count the kernel workspace, `(w + 1) nmax nao²` values with its `w` workers (twice that for
triplets and open shells).

The kernel of a functional runs on the grid of the run. The `nworkers` workers are split between the kernel
and the integrals; both pools hold their threads until `close`. The operator reads the integrals and matrices of `builder` and never its
workers, so close a threaded builder first: its workers would hold the threads this operator needs.

Throws the errors of `SCF.ResponseWorkspace`, among them an `ArgumentError` for a restricted open-shell
result, fractional occupations, and one vector that does not fit in the memory limit.
"""
struct ResponseOperator{T <: AbstractFloat, N, R <: ResponseWorkspace{T, N}}
    rws::R
    diagonal::Vector{T}
end

function ResponseOperator(
        scf::SCFResult{R, N, T}, builder::AbstractFockBuilder{T}, mol::Molecule, bs::BasisSet{T}; triplet::Bool = false, nmax::Int,
        nworkers::Int = 1, memory_limit_bytes::Int = 2^31,
    ) where {R, N, T}
    nmax >= 1 || throw(ArgumentError(@msg("response: nmax must be ≥ 1, got $(nmax)")))
    nworkers >= 1 || throw(ArgumentError(@msg("response: nworkers must be ≥ 1, got $(nworkers)")))
    term = _xc_term(builder)
    _check_term(term)
    wx, wr = _kernel_workers(term, nworkers)
    xc, left = _kernel_workspace(term, bs, mol, wx, N == 2 ? 2nmax : nmax, N, memory_limit_bytes)
    rws = try
        ResponseWorkspace(scf, builder; nrhs = nmax, memory_limit_bytes = left, nworkers = wr, xc, triplet)
    catch
        isnothing(xc) || close(xc)
        rethrow()
    end
    return ResponseOperator{T, N, typeof(rws)}(rws, reduce(vcat, map(vec, rws.Δε)))
end

"""
    close(op::ResponseOperator) -> nothing

Stops the workers of the operator: those of the integrals and those of the kernel. The builder stays as it is.
"""
function Base.close(op::ResponseOperator)
    try
        close(op.rws)
    finally
        isnothing(op.rws.xc) || close(op.rws.xc)
    end
    return nothing
end

# The exchange-correlation terms whose response is that of the self-consistent field: a double hybrid adds a perturbative term to the
# energy, which the kernel does not hold.
_check_term(::Nothing) = nothing
_check_term(t::XCTerm) = _check_pt2(XCSpec(t.ws.name, t.ws.job.f, t.ws.family))
_check_term(t::XCSumTerm) = _check_word(t.which)
_check_pt2(spec::XCSpec) = _refuse_pt2(pt2(spec), spec.name)
# The functional of a `KohnShamWord`, its number among `KOHN_SHAM_WORDS`.
_check_word(which::Int) = _refuse_pt2(_word_pt2(KOHN_SHAM_WORDS, which, 1), _word_name(KOHN_SHAM_WORDS, which, 1))
function _refuse_pt2(c::Tuple{Real, Real}, name::Symbol)
    (iszero(c[1]) && iszero(c[2])) ||
        throw(NotImplemented("10 §double hybrids", @msg("response: the functional $(name) has a PT2 term, whose part of the response is not built")))
    return nothing
end

# The same refusals for the method of a run, before its self-consistent field.
_check_method(::HartreeFock) = nothing
_check_method(m::KohnSham) = _check_pt2(m.spec)
_check_method(m::WithSolvation) = _check_method(m.method)
_check_method(m::KohnShamWord) = _check_word(m.word)
_check_method(m::AbstractMethod) = throw(NotImplemented("10 §response", @msg("response: the response of $(nameof(typeof(m))) is not built")))

# The converged result of the evaluator's `method` at `mol` and the Fock builder of the run, whose workers have stopped. A builder that forms fitted
# integrals anew in each product needs its workers, whose threads the response takes: a serial one replaces it. What the
# response cannot take is refused before the self-consistent field.
function _converged_run(ref, ev::Evaluator, method::AbstractMethod, mol::Molecule, bs::BasisSet)
    _check_method(method)
    ev.options.smearing === :none || throw(ArgumentError("response: the response needs full or empty orbitals, no smearing"))
    st = SCFState(ref, mol, bs, method; options = ev.options, guess = _first_guess(ev, ref))
    scf = try
        _check_response_context(st.builder)
        resume_scf(st)
    finally
        close(st)
    end
    _reads_integrals_only(st.builder) && return scf, st.builder
    o = _with_resources(ev.options, 1, ev.memory_limit_bytes)
    return scf, _state_builder(method, ref, bs, mol, st.S, st.H, o, nalpha(mol), boys!, boys!, Logger(devnull, devnull; verbosity = Silent))
end

function _check_products(op::ResponseOperator, V::AbstractMatrix, A::AbstractMatrix)
    Base.require_one_based_indexing(V)
    Base.require_one_based_indexing(A)
    m = length(op.diagonal)
    size(V, 1) == m || throw(DimensionMismatch(@msg("response: the trial vectors have the length $(size(V, 1)), the space has the dimension $(m)")))
    size(A) == size(V) || throw(DimensionMismatch(@msg("response: the products are $(size(A, 1))×$(size(A, 2)), the trial vectors $(size(V, 1))×$(size(V, 2))")))
    return nothing
end

# Columns `c0 + 1` to `c0 + nd` of `V` into the slices `1:nd` of the stacks `x`, one per spin.
function _unpack!(x::NTuple{N, Array{T, 3}}, V::AbstractMatrix{T}, c0::Int, nd::Int) where {N, T}
    for k in 1:nd
        j = 0
        for xs in x, i in axes(xs, 2), a in axes(xs, 1)
            j += 1
            xs[a, i, k] = V[j, c0 + k]
        end
    end
    return x
end

# `V = f V + g x` on columns `c0 + 1` to `c0 + nd`; the old `V` is not read for `f = 0`.
function _pack!(V::AbstractMatrix{T}, x::NTuple{N, Array{T, 3}}, c0::Int, nd::Int, f::T, g::T) where {N, T}
    for k in 1:nd
        j = 0
        for xs in x, i in axes(xs, 2), a in axes(xs, 1)
            j += 1
            V[j, c0 + k] = iszero(f) ? g * xs[a, i, k] : f * V[j, c0 + k] + g * xs[a, i, k]
        end
    end
    return V
end

_leading(x::NTuple{1, Array{T, 3}}, nd::Int) where {T} = (view(x[1], :, :, 1:nd),)
_leading(x::NTuple{2, Array{T, 3}}, nd::Int) where {T} = (view(x[1], :, :, 1:nd), view(x[2], :, :, 1:nd))

"""
    products!(AV::AbstractMatrix, op::ResponseOperator, V::AbstractMatrix) -> AV
    products!(ApB::AbstractMatrix, AmB::AbstractMatrix, op::ResponseOperator, V::AbstractMatrix) -> (ApB, AmB)

The products `A V` of the Tamm–Dancoff matrix, or `(A + B) V` and `(A − B) V` of the full linear response, with
every column of `V`. All matrices are one-based, `m × k`, and share no memory. Allocates nothing. Throws a
`DimensionMismatch` for matrices of another size.
"""
function SCF.products!(AV::AbstractMatrix, op::ResponseOperator{T}, V::AbstractMatrix) where {T}
    _check_products(op, V, AV)
    rws = op.rws
    for c0 in 0:rws.nrhs:(size(V, 2) - 1)
        nd = min(rws.nrhs, size(V, 2) - c0)
        x, y = _leading(_unpack!(rws.p, V, c0, nd), nd), _leading(rws.Ap, nd)
        orbital_sum_product!(y, rws, x)
        _pack!(AV, rws.Ap, c0, nd, zero(T), T(0.5))
        orbital_difference_product!(y, rws, x)
        _pack!(AV, rws.Ap, c0, nd, one(T), T(0.5))
    end
    return AV
end
function SCF.products!(ApB::AbstractMatrix, AmB::AbstractMatrix, op::ResponseOperator{T}, V::AbstractMatrix) where {T}
    _check_products(op, V, ApB)
    _check_products(op, V, AmB)
    rws = op.rws
    for c0 in 0:rws.nrhs:(size(V, 2) - 1)
        nd = min(rws.nrhs, size(V, 2) - c0)
        x, y = _leading(_unpack!(rws.p, V, c0, nd), nd), _leading(rws.Ap, nd)
        orbital_sum_product!(y, rws, x)
        _pack!(ApB, rws.Ap, c0, nd, zero(T), one(T))
        orbital_difference_product!(y, rws, x)
        _pack!(AmB, rws.Ap, c0, nd, zero(T), one(T))
    end
    return ApB, AmB
end
