# The exchange-correlation term with the grid work on a device: the device forms the densities of all points, the host
# evaluates the functional on them, and the device forms the potential matrix from its derivatives.

# The phases of the device task: the densities at all points, and the potential from the coefficients at all points, for
# a closed shell (odd) or for the α and β densities (even).
const XC_DENSITY = 1
const XC_DENSITY_SPIN = 2
const XC_POTENTIAL = 3
const XC_POTENTIAL_SPIN = 4

"""
    XCPoints{T}

The numbers of each grid point that pass between the host and a device, five rows per spin. In `density`: ρ, the three
components of ∇ρ and τ (0 unless the functional needs it). In `coefficients`: `a`, the vector `c` and `t` of the potential
`V = Σ_p (φ bᵀ + b φᵀ + 2 t Σ_c ∂_cφ ∂_cφᵀ)` with `b = a φ + c · ∇φ`, the weight of the point included. `density_spin` and
`coefficients_spin` hold ten rows, those of α before those of β; their memory is touched only by a spin-polarized evaluation.
"""
struct XCPoints{T <: AbstractFloat}
    density::Matrix{T}
    density_spin::Matrix{T}
    coefficients::Matrix{T}
    coefficients_spin::Matrix{T}
end

function XCPoints(grid::MolecularGrid{T}) where {T}
    n = size(grid.points, 2)
    return XCPoints{T}(Matrix{T}(undef, 5, n), Matrix{T}(undef, 10, n), Matrix{T}(undef, 5, n), Matrix{T}(undef, 10, n))
end

# The host matrices of the device task, in the order in which `QuantumEngineGPUExt` reads them, and the points among them.
_device_host(p::XCPoints{T}, P::Matrix{T}, Pβ::Matrix{T}, V::Matrix{T}, Vβ::Matrix{T}) where {T} =
    [P, Pβ, p.density, p.density_spin, p.coefficients, p.coefficients_spin, V, Vβ]
function XCPoints(d::DeviceTask{T}) where {T}
    host = d.channel.host
    return XCPoints{T}(host[3], host[4], host[5], host[6])
end

"""
    xc_device(backend, grid::MolecularGrid, bs::BasisSet, host; tau = false, device_memory_limit_bytes = 2^31)

The device that evaluates the exchange-correlation term on `grid` in the basis set `bs`: a vector of one `DeviceTask`, over
the matrices `host` of an [`XCWorkspace`](@ref), and an empty vector when `backend` is `nothing`. With `tau` it also forms τ and
its part of the potential. The package extension `QuantumEngineGPUExt`, loaded with KernelAbstractions, holds the method for
a KernelAbstractions `Backend`; any other `backend` is an `ArgumentError`.
"""
xc_device(::Nothing, ::MolecularGrid{T}, ::BasisSet, host::Vector{Matrix{T}}; kw...) where {T <: AbstractFloat} = DeviceTask{T}[]
function xc_device(backend, ::MolecularGrid, ::BasisSet, host; kw...)
    throw(
        ArgumentError(
            @msg("dft: a device needs a KernelAbstractions backend (load KernelAbstractions and Metal, CUDA or AMDGPU), got a value of type $(nameof(typeof(backend)))")
        )
    )
end

"""
    device_density(dev, P::Matrix, spin::Int, tau::Bool)

Launch the evaluation of the densities of `P` at every grid point on the device `dev`: `spin` is 0 for the total density of a
closed shell, 1 for α and 2 for β. A method belongs to the device type of `QuantumEngineGPUExt`.
"""
function device_density end

"""
    device_potential(dev, V::Matrix, spin::Int, tau::Bool)

Form the potential matrix of `spin` (as in [`device_density`](@ref)) from the coefficients on the device `dev` and copy it to `V`.
"""
function device_potential end

# The closed-shell densities of the batch `ib` from the device into the buffers of `density!`, the functional on them, and
# its coefficients. A batch in which ρ or τ is negative or no number is evaluated again on the host, where `density!` tells
# rounding from an error.
function _xc_points!(points::XCPoints{T}, w::_XCWorker{T}, job::_XCJob{T}, ib::Int) where {T}
    b = w.batch
    r = job.grid.batches[ib]
    fam = Val(family(job.f))
    n = length(r)
    b.npts = n
    valid = true
    for (p, q) in enumerate(r)
        ρ, τ = points.density[1, q], points.density[5, q]
        valid &= ρ >= zero(T) && τ >= zero(T)
        b.ρ[p] = ρ
        b.τ[p] = τ
        for c in 1:3
            b.gρ[c, p] = points.density[1 + c, q]
        end
    end
    if valid
        _sigma!(b)
    else
        evaluate_aos!(b, job.bs, job.grid.points, r, job.grid.shell_lists[ib])
        density!(b, job.P)
        _tau!(b, job.P, fam)
        w.energy[2] += 1
    end
    outv = _output_views(w.out, n)
    _xc_eval!(outv, job.f, b, fam, Val(1))
    energy = zero(T)
    for (p, q) in enumerate(r)
        wp = job.grid.weights[q]
        energy += wp * outv.e[1, p]
        s = 2 * wp * _vsigma(outv, p, fam)
        points.coefficients[1, q] = wp * outv.vrho[1, p] / 2
        for c in 1:3
            points.coefficients[1 + c, q] = s * b.gρ[c, p]
        end
        points.coefficients[5, q] = _tau_coefficient(outv, 1, p, wp, fam)
    end
    w.energy[1] += energy
    return nothing
end

# The same for the α and β densities.
function _xc_points_spin!(points::XCPoints{T}, w::_XCWorker{T}, job::_XCJob{T}, ib::Int) where {T}
    b = w.batch
    r = job.grid.batches[ib]
    fam = Val(family(job.f))
    n = length(r)
    b.npts = n
    valid = true
    for (p, q) in enumerate(r), s in 1:2
        o = 5 * (s - 1)
        ρ, τ = points.density_spin[o + 1, q], points.density_spin[o + 5, q]
        valid &= ρ >= zero(T) && τ >= zero(T)
        b.ρs[s, p] = ρ
        b.τs[s, p] = τ
        for c in 1:3
            b.gρs[c, s, p] = points.density_spin[o + 1 + c, q]
        end
    end
    if valid
        _spin_sigma!(b)
    else
        evaluate_aos!(b, job.bs, job.grid.points, r, job.grid.shell_lists[ib])
        density!(b, job.P, job.Pβ)
        _tau!(b, job.P, job.Pβ, fam)
        w.energy[2] += 1
    end
    outv = _output_views(w.outu, n)
    _xc_eval!(outv, job.f, b, fam, Val(2))
    energy = zero(T)
    for (p, q) in enumerate(r)
        wp = job.grid.weights[q]
        energy += wp * outv.e[1, p]
        vaa, vab, vbb = _vsigma3(outv, p, fam)
        for s in 1:2
            o = 5 * (s - 1)
            same = s == 1 ? vaa : vbb
            points.coefficients_spin[o + 1, q] = wp * outv.vrho[s, p] / 2
            for c in 1:3
                points.coefficients_spin[o + 1 + c, q] = wp * (2 * same * b.gρs[c, s, p] + vab * b.gρs[c, 3 - s, p])
            end
            points.coefficients_spin[o + 5, q] = _tau_coefficient(outv, s, p, wp, fam)
        end
    end
    w.energy[1] += energy
    return nothing
end

# `¼ w v_τ` of the spin `s` at the point `p`, zero without τ.
_tau_coefficient(outv, s::Int, p::Int, wp, ::Union{Val{:lda}, Val{:gga}}) = zero(wp)
_tau_coefficient(outv, s::Int, p::Int, wp, ::Val{:mgga}) = wp * outv.vtau[s, p] / 4

# The work of `chunk!` between the two passes of a device: the points of the batches `c, c + n, …`. Not inlined, so that the
# code of `chunk!` without a device stays small.
@noinline function _device_chunk!(w::_XCWorker{T}, job::_XCJob{T}, c::Int, n::Int) where {T}
    points = XCPoints(job.device[1])
    for ib in c:n:length(job.grid.batches)
        job.spin[1] == 1 ? _xc_points!(points, w, job, ib) : _xc_points_spin!(points, w, job, ib)
    end
    return nothing
end

"""
    device_batches(ws::XCWorkspace) -> NTuple{2, Int}

Of the last evaluation of `ws` on a device, the batches of grid points that the host evaluated again, because a density from the device was
negative or not a number, and all batches. Zero and zero when `ws` has no device.
"""
function device_batches(ws::XCWorkspace)
    isempty(ws.job.device) && return (0, 0)
    again = 0
    for w in ws.job.workers
        again += Int(w.energy[2])
    end
    return (again, length(ws.job.grid.batches))
end
