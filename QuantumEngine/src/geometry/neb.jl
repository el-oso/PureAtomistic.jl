"""
    NEBOptions{T}(; max_steps = 30, step = 0.1, max_displacement = 0.25, force_tol = 1e-3)

The driver of [`neb`](@ref): at most `max_steps` steepest-descent steps, each moving every interior
image by `step` times its force (bohr per Ha/bohr), scaled down so that no atom of an image moves
farther than `max_displacement` bohr, and stopping when the largest force component of the interior
images is below `force_tol` (Ha/bohr). Throws an `ArgumentError` for `max_steps < 1` and for a
value that is not positive.
"""
Base.@kwdef struct NEBOptions{T <: AbstractFloat}
    max_steps::Int = 30
    step::T = 0.1
    max_displacement::T = 0.25
    force_tol::T = 1.0e-3
    function NEBOptions{T}(max_steps, step, max_displacement, force_tol) where {T}
        max_steps >= 1 || throw(ArgumentError(@msg("geometry: max_steps must be at least 1, got $(max_steps)")))
        _check_tolerance("step", step)
        _check_tolerance("max_displacement", max_displacement)
        _check_tolerance("force_tol", force_tol)
        return new{T}(max_steps, step, max_displacement, force_tol)
    end
end

"""
    NEBResult{T}(images, energies, climbing, converged, steps)

The outcome of [`neb`](@ref): the `images` of the band (`3 × natom` matrices, bohr, endpoints
included) and their `energies` at the final geometry, the index `climbing` of the highest-energy
image, whether the forces `converged` within `force_tol`, and the number of `steps` taken.
"""
struct NEBResult{T <: AbstractFloat}
    images::Vector{Matrix{T}}
    energies::Vector{T}
    climbing::Int
    converged::Bool
    steps::Int
    NEBResult{T}(images, energies, climbing, converged, steps) where {T} =
        new{T}(images, energies, climbing, converged, steps)
end

# The molecules must list the same elements in the same order, with one charge and multiplicity,
# and must differ.
function _check_endpoints(reactant::Molecule, product::Molecule, X0::AbstractMatrix, X1::AbstractMatrix)
    na, nb = length(reactant.atoms), length(product.atoms)
    na == nb || throw(DimensionMismatch(@msg("geometry: the endpoints have $(na) and $(nb) atoms")))
    for (a, b) in zip(reactant.atoms, product.atoms)
        a.symbol == b.symbol ||
            throw(ArgumentError(@msg("geometry: the endpoints differ in element order, $(a.symbol) against $(b.symbol)")))
    end
    reactant.charge == product.charge && reactant.multiplicity == product.multiplicity ||
        throw(ArgumentError(@msg("geometry: the endpoints differ in charge or multiplicity")))
    X0 == X1 && throw(ArgumentError(@msg("geometry: the endpoints are the same geometry")))
    return nothing
end

"""
    interpolate_images(reactant::Molecule, product::Molecule, nimages) -> Vector{Matrix}

The `nimages` geometries (`3 × natom` matrices, bohr) of the straight line from `reactant` to
`product`, both included: image `i` is `(1 − f) X_reactant + f X_product` with `f = (i − 1) / (nimages − 1)`.
Throws an `ArgumentError` for `nimages < 3`, for endpoints that differ in element order, charge or
multiplicity or that are the same geometry, and a `DimensionMismatch` for a different atom count.
"""
function interpolate_images(reactant::Molecule{T}, product::Molecule{T}, nimages::Integer) where {T}
    nimages >= 3 || throw(ArgumentError(@msg("geometry: a band needs at least 3 images, got $(nimages)")))
    X0 = _coordinates(reactant)
    X1 = _coordinates(product)
    _check_endpoints(reactant, product, X0, X1)
    return [_lerp(X0, X1, T(i) / T(nimages - 1)) for i in 0:(nimages - 1)]
end

_lerp(X0::Matrix{T}, X1::Matrix{T}, f::T) where {T} = (1 - f) .* X0 .+ f .* X1

# The Euclidean distance between two geometries.
function _distance(A::Matrix{T}, B::Matrix{T}) where {T}
    s = zero(T)
    size(A) == size(B) || throw(DimensionMismatch(@msg("geometry: the geometries have different shapes")))
    for i in eachindex(A)
        s += (B[i] - A[i])^2
    end
    return sqrt(s)
end

# Normalizing a vector of norm below 1e-12 leaves it unchanged.
_norm_divisor(n::T) where {T} = n < T(1.0e-12) ? one(T) : n

"""
    neb_force!(F, i, images, energies, gradients, k, climbing) -> F

The nudged-elastic-band force on interior image `i` of the band `images` (`3 × natom` matrices) with
`energies` and `gradients`, written to `F`. The tangent `τ` is the improved tangent of Henkelman and
Jónsson: the unit vector to the neighbor of higher energy when the energies are monotonic, else the
unit vectors to both neighbors weighted by the smaller and larger energy difference, normalized. The
force is the component of `−g` perpendicular to `τ` plus the spring force `k (d_next − d_prev) τ`
from the distances to the neighbors; with `climbing`, the image has no spring force and the
component of `−g` along `τ` is reversed, `−g + 2 (g ⋅ τ) τ`. Throws an `ArgumentError` unless
`i` is interior and a `DimensionMismatch` unless `F` has the shape of the images.
"""
function neb_force!(
        F::Matrix{T}, i::Int, images::Vector{Matrix{T}}, energies::Vector{T}, gradients::Vector{Matrix{T}},
        k::T, climbing::Bool,
    ) where {T}
    n = length(images)
    firstindex(images) == 1 || throw(ArgumentError(@msg("geometry: the band must be 1-based")))
    2 <= i <= n - 1 || throw(ArgumentError(@msg("geometry: image $(i) of $(n) is not interior")))
    length(energies) == n && length(gradients) == n ||
        throw(DimensionMismatch(@msg("geometry: energies and gradients must hold one entry per image, $(n)")))
    X, Xp, Xn, G = images[i], images[i - 1], images[i + 1], gradients[i]
    size(G) == size(X) ||
        throw(DimensionMismatch(@msg("geometry: the gradient of image $(i) is not the shape of the image")))
    size(F) == size(X) || throw(DimensionMismatch(@msg("geometry: F is $(size(F, 1)) × $(size(F, 2)), the images are $(size(X, 1)) × $(size(X, 2))")))
    d_prev = _distance(Xp, X)
    d_next = _distance(X, Xn)
    s_prev = _norm_divisor(d_prev)
    s_next = _norm_divisor(d_next)
    e_prev, e, e_next = energies[i - 1], energies[i], energies[i + 1]
    # τ = a v_next + b v_prev, with v the unit vectors to the neighbors.
    if e_next > e && e > e_prev
        a, b = one(T), zero(T)
    elseif e_next < e && e < e_prev
        a, b = zero(T), one(T)
    else
        δ_max = max(abs(e_next - e), abs(e_prev - e))
        δ_min = min(abs(e_next - e), abs(e_prev - e))
        a, b = e_next > e_prev ? (δ_max, δ_min) : (δ_min, δ_max)
    end
    nrm2 = zero(T)
    for j in eachindex(F)
        τ = a * ((Xn[j] - X[j]) / s_next) + b * ((X[j] - Xp[j]) / s_prev)
        F[j] = τ
        nrm2 += τ^2
    end
    s = _norm_divisor(sqrt(nrm2))
    along = zero(T)
    for j in eachindex(F)
        F[j] /= s
        along -= G[j] * F[j]
    end
    spring = k * (d_next - d_prev)
    for j in eachindex(F)
        τ = F[j]
        F[j] = climbing ? -G[j] - 2 * along * τ : (-G[j] - along * τ) + spring * τ
    end
    return F
end

# The image with the highest energy among the interior images; the first on a tie.
function _climbing_index(energies::Vector{T}) where {T}
    ci = 2
    for i in 3:(length(energies) - 1)
        energies[i] > energies[ci] && (ci = i)
    end
    return ci
end

# The index of the highest energy of the whole band; the first on a tie.
function _highest_index(energies::Vector{T}) where {T}
    hi = 1
    for i in 2:length(energies)
        energies[i] > energies[hi] && (hi = i)
    end
    return hi
end

# Evaluates image `i` and stores its energy and a copy of its gradient (an evaluator may reuse the
# array it returns).
function _evaluate_image(E::Vector{T}, Gs::Vector{Matrix{T}}, evaluator, mol::Molecule{T}, images::Vector{Matrix{T}}, i::Int) where {T}
    r = evaluator(_with_positions(mol, images[i]))
    r isa Tuple{T, Matrix{T}} ||
        throw(ArgumentError(@msg("geometry: the evaluator must return (E::$(string(T)), G::Matrix{$(string(T))}) for image $(i), got $(string(typeof(r)))")))
    e, g = r
    size(g) == size(images[i]) ||
        throw(DimensionMismatch(@msg("geometry: the gradient of image $(i) is $(size(g, 1)) × $(size(g, 2)), the image is $(size(images[i], 1)) × $(size(images[i], 2))")))
    isfinite(e) && all(isfinite, g) ||
        throw(ArgumentError(@msg("geometry: image $(i) has a non-finite energy or gradient")))
    E[i] = e
    copyto!(Gs[i], g)
    return nothing
end

# One evaluator, called on the images of `r` in ascending order when `ascending` and in descending order
# otherwise.
function _evaluate_images(E, Gs, evaluator, mol, images, r::UnitRange{Int}, ascending::Bool)
    for j in eachindex(r)
        i = r[ascending ? j : end + 1 - j]
        _evaluate_image(E, Gs, evaluator, mol, images, i)
    end
    return nothing
end

# One evaluator per interior image: the interior images of `r` run as tasks, each with its own
# evaluator; the endpoints run before them, the first on the first evaluator and the last on the last.
# Every evaluator then stays at its image, so the order does not matter.
function _evaluate_images(E, Gs, evaluators::AbstractVector, mol, images, r::UnitRange{Int}, ::Bool)
    n = length(images)
    first(r) == 1 && _evaluate_image(E, Gs, evaluators[firstindex(evaluators)], mol, images, 1)
    last(r) == n && _evaluate_image(E, Gs, evaluators[lastindex(evaluators)], mol, images, n)
    inner = max(first(r), 2):min(last(r), n - 1)
    tasks = [Threads.@spawn(_evaluate_image(E, Gs, evaluators[firstindex(evaluators) + i - 2], mol, images, i)) for i in inner]
    for t in tasks
        try
            fetch(t)
        catch err
            # The evaluator's own exception, not the task wrapper around it.
            throw(err isa TaskFailedException ? err.task.result : err)
        end
    end
    return nothing
end

# Moves each interior image by `step` times its force, scaled so that no atom moves farther than
# `max_displacement`; returns the largest force component.
function _advance_images!(images::Vector{Matrix{T}}, forces::Vector{Matrix{T}}, o::NEBOptions{T}) where {T}
    fmax = zero(T)
    for i in 2:(length(images) - 1)
        X, F = images[i], forces[i]
        longest = zero(T)
        for c in axes(F, 2)
            s = zero(T)
            for r in axes(F, 1)
                fmax = max(fmax, abs(F[r, c]))
                s += (o.step * F[r, c])^2
            end
            longest = max(longest, sqrt(s))
        end
        scale = longest > o.max_displacement ? o.max_displacement / longest : one(T)
        size(X) == size(F) || throw(DimensionMismatch(@msg("geometry: an image and its force have different shapes")))
        for j in eachindex(X)
            X[j] += scale * o.step * F[j]
        end
    end
    return fmax
end

_neb_bytes(::Type{T}, nimages::Int, natom::Int) where {T} = sizeof(T) * (3 * nimages * 3natom + nimages)

function _neb(evaluator, reactant::Molecule{T}, product::Molecule{T}, nimages::Int, k, climbing::Bool, options::NEBOptions{T}, memory_limit_bytes::Int, logger::Logger) where {T}
    k >= 0 || throw(ArgumentError(@msg("geometry: the spring constant must not be negative, got $(Float64(k))")))
    images = interpolate_images(reactant, product, nimages)
    natom = size(images[1], 2)
    _check_memory("neb", _neb_bytes(T, nimages, natom), memory_limit_bytes)
    E = zeros(T, nimages)
    Gs = [zeros(T, 3, natom) for _ in 1:nimages]
    forces = [zeros(T, 3, natom) for _ in 1:nimages]
    done = false
    steps = 0
    # The direction alternates, so an evaluator that restarts from its last density always goes to the same
    # image or a neighbor, never from one end of the band to the other.
    while !done && steps < options.max_steps
        steps += 1
        _evaluate_images(E, Gs, evaluator, reactant, images, steps == 1 ? (1:nimages) : (2:(nimages - 1)), isodd(steps))
        ci = _climbing_index(E)
        for i in 2:(nimages - 1)
            neb_force!(forces[i], i, images, E, Gs, T(k), climbing && i == ci)
        end
        E_max = E[_highest_index(E)]
        f_max = _advance_images!(images, forces, options)
        log_print(logger, Normal, "NEB step " * fmt_int(steps, 3) * ": E_max = " * fmt_fixed(E_max, 17, 10) * " |F|_max = " * fmt_exp(f_max, 3))
        done = f_max < options.force_tol
    end
    _evaluate_images(E, Gs, evaluator, reactant, images, 1:nimages, iseven(steps))
    return NEBResult{T}(images, E, _highest_index(E), done, steps)
end

"""
    neb(evaluator, reactant::Molecule, product::Molecule; nimages = 7, k = 0.1, climbing = true,
        options = NEBOptions{T}(), memory_limit_bytes = 2^31, logger = Logger(devnull, devnull)) -> NEBResult
    neb(evaluators::AbstractVector, reactant, product; ...) -> NEBResult

The nudged elastic band between `reactant` and `product`, an initial band of `nimages` images
(endpoints included) on the straight line between them ([`interpolate_images`](@ref)). Each step
evaluates the interior images (the first step also the endpoints), takes their forces by
[`neb_force!`](@ref) with spring constant `k` (the image of highest energy is the climbing image
when `climbing`), and moves them by steepest descent as `options` says. The energies of the
returned band are evaluated at its final geometry. `logger` gets one line per step: the highest energy of the band the forces belong
to (Ha) and the largest force component of an interior image (Ha/bohr).

`evaluator(mol) -> (E, G)` is called on the images in ascending order in the first step, in descending
order in the next, and so on, so that an evaluator that starts from its last density
([`Gradients.Evaluator`](@ref QuantumEngine.Gradients.Evaluator)) finds it at a neighboring image. `G` is
the `3 × natom` gradient in Ha/bohr. With a vector of `nimages − 2` evaluators, one per interior image,
the interior images are evaluated as tasks (the endpoints before them, on the first and last evaluator),
and the result `==` that of the serial form for evaluators that do not depend on their call history. The evaluators
must not share mutable state. An exception thrown by an evaluator reaches the caller unwrapped. Throws an `ArgumentError` for a negative `k` and, from [`interpolate_images`](@ref),
for invalid endpoints, and when the band would exceed `memory_limit_bytes`.
"""
function neb(
        evaluator, reactant::Molecule{T}, product::Molecule{T}; nimages::Int = 7, k = T(0.1), climbing::Bool = true,
        options::NEBOptions{T} = NEBOptions{T}(), memory_limit_bytes::Int = 2^31, logger::Logger = Logger(devnull, devnull),
    ) where {T}
    return _neb(evaluator, reactant, product, nimages, k, climbing, options, memory_limit_bytes, logger)
end

function neb(
        evaluators::AbstractVector, reactant::Molecule{T}, product::Molecule{T}; nimages::Int = 7, k = T(0.1),
        climbing::Bool = true, options::NEBOptions{T} = NEBOptions{T}(), memory_limit_bytes::Int = 2^31, logger::Logger = Logger(devnull, devnull),
    ) where {T}
    length(evaluators) == nimages - 2 ||
        throw(ArgumentError(@msg("geometry: neb needs one evaluator per interior image, $(nimages - 2), got $(length(evaluators))")))
    return _neb(evaluators, reactant, product, nimages, k, climbing, options, memory_limit_bytes, logger)
end
