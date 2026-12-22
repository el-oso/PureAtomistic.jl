# The molecular grid: atomic grids joined by the Becke partition, grouped into spatial batches with
# the shells that reach each batch.

# A basis function is negligible where its value bound falls below this.
const SHELL_SCREEN = 1.0e-15
# A point is dropped when its Becke weight is below MIN_BECKE_WEIGHT or the magnitude of its total
# weight is at most MIN_TOTAL_WEIGHT.
const MIN_BECKE_WEIGHT = 1.0e-14
const MIN_TOTAL_WEIGHT = 1.0e-20

"""
    MolecularGrid{T}

The integration grid of a molecule: `points` (3 × n, bohr) and `weights` (the factor 4π, the
radial and angular weights and the Becke weight multiplied, so `Σ wᵢ f(rᵢ) ≈ ∫ f`),
`atom_of_point` (the atom whose atomic grid made each point), the `batches` (ranges of points, in
point order, each of at most `max_batch` points) and, per batch, `shell_lists`: the shells of the
basis whose value can exceed 1e-15 at some point of the batch. Equality compares every field.
"""
struct MolecularGrid{T <: AbstractFloat}
    points::Matrix{T}
    weights::Vector{T}
    atom_of_point::Vector{Int}
    batches::Vector{UnitRange{Int}}
    shell_lists::Vector{Vector{Int}}
    max_batch::Int
end

function Base.:(==)(a::MolecularGrid, b::MolecularGrid)
    return a.max_batch == b.max_batch && a.points == b.points && a.weights == b.weights &&
        a.atom_of_point == b.atom_of_point && a.batches == b.batches && a.shell_lists == b.shell_lists
end

# log of |c| N r^l exp(-α r²), the bound of one primitive's value at radius r.
_log_primitive(lc, l, α, r) = lc + (iszero(l) ? zero(r) : l * log(r)) - α * r * r

# The radius beyond which a primitive stays below exp(target): 0 when it never exceeds it.
function _primitive_extent(lc::T, l::Int, α::T, target::T) where {T}
    rpeak = sqrt(T(l) / (2α))
    _log_primitive(lc, l, α, max(rpeak, floatmin(T))) > target || return zero(T)
    hi = max(2 * rpeak, one(T))
    while _log_primitive(lc, l, α, hi) > target
        hi *= 2
    end
    lo = rpeak
    for _ in 1:100
        mid = (lo + hi) / 2
        if _log_primitive(lc, l, α, mid) > target
            lo = mid
        else
            hi = mid
        end
    end
    return hi
end

"""
    shell_extents(bs) -> Vector

For each shell of `bs`, the radius beyond which the value of every Cartesian component stays
below 1e-15: the largest, over the primitives, of the radius where `|c| N r^l exp(-α r²)`
(`N` the largest component norm) falls below 1e-15 divided by the number of primitives.
"""
function shell_extents(bs::BasisSet{T}) where {T}
    ext = zeros(T, length(bs.shells))
    for (i, sh) in enumerate(bs.shells)
        np = length(sh.exponents)
        target = log(T(SHELL_SCREEN) / np)
        l = sh.l
        e = zero(T)
        for k in 1:np
            α = sh.exponents[k]
            nmax = zero(T)
            for lx in 0:l, ly in 0:(l - lx)
                nmax = max(nmax, primitive_norm(α, lx, ly, l - lx - ly))
            end
            e = max(e, _primitive_extent(log(abs(sh.coefficients[k]) * nmax), l, α, target))
        end
        ext[i] = e
    end
    return ext
end

# The atomic grid of one atom: its i-th point in batch order is `points[:, perm[i]]` with weight
# `weights[perm[i]]`, for i in `eachindex(perm)`; `batches` are ranges of those positions.
struct AtomGrid{T <: AbstractFloat}
    points::Matrix{T}
    weights::Vector{T}
    perm::Vector{Int}
    batches::Vector{UnitRange{Int}}
end

# Reorder `perm` so that the batches appended to `batches` (ranges of positions in `perm`) hold at
# most `max_batch` points each: a cell is split at the center of its bounding box into octants (x
# the lowest bit) taken in order, until it fits. A cell that does not split (its points coincide)
# is cut into runs in point order. The coordinates are copied into contiguous arrays that move with
# `perm`, so each level reads its points in order.
function _octree_batches(batches::Vector{UnitRange{Int}}, perm::Vector{Int}, pts::AbstractMatrix{T}, max_batch::Int) where {T}
    n = length(perm)
    x = Vector{T}(undef, n)
    y = Vector{T}(undef, n)
    z = Vector{T}(undef, n)
    for i in 1:n
        p = perm[i]
        x[i] = pts[1, p]
        y[i] = pts[2, p]
        z[i] = pts[3, p]
    end
    tmp = similar(perm)
    tx = similar(x)
    ty = similar(y)
    tz = similar(z)
    code = Vector{UInt8}(undef, n)
    stack = Tuple{Int, Int}[(1, n)]
    counts = zeros(Int, 8)
    starts = zeros(Int, 8)
    # Every range on the stack lies in 1:n (the first is 1:n, and a split cuts its range into
    # the octants' runs), and each octant's run `starts[o] .+ (0:counts[o] - 1)` lies in its parent
    # range: the per-point loops below index within bounds, so they skip the checks (measured: the
    # octree of a water atom at level 1 takes 1.24 ms instead of 1.95 ms at 2 GHz).
    while !isempty(stack)
        lo, hi = pop!(stack)
        lo > hi && continue
        if hi - lo + 1 <= max_batch
            push!(batches, lo:hi)
            continue
        end
        cx = _midrange(x, lo, hi)
        cy = _midrange(y, lo, hi)
        cz = _midrange(z, lo, hi)
        fill!(counts, 0)
        @inbounds for i in lo:hi
            o = (x[i] > cx ? 1 : 0) + (y[i] > cy ? 2 : 0) + (z[i] > cz ? 4 : 0) + 1
            code[i] = o % UInt8
            counts[o] += 1
        end
        if maximum(counts) == hi - lo + 1
            for s in lo:max_batch:hi
                push!(batches, s:min(s + max_batch - 1, hi))
            end
            continue
        end
        next = lo
        for o in 1:8
            starts[o] = next
            next += counts[o]
        end
        fill!(counts, 0)
        @inbounds for i in lo:hi
            o = Int(code[i])
            j = starts[o] + counts[o]
            tmp[j] = perm[i]
            tx[j] = x[i]
            ty[j] = y[i]
            tz[j] = z[i]
            counts[o] += 1
        end
        m = hi - lo + 1
        copyto!(perm, lo, tmp, lo, m)
        copyto!(x, lo, tx, lo, m)
        copyto!(y, lo, ty, lo, m)
        copyto!(z, lo, tz, lo, m)
        # Pushed in reverse, so the lowest octant is cut first.
        for o in 8:-1:1
            push!(stack, (starts[o], starts[o] + counts[o] - 1))
        end
    end
    return _merge_batches(batches, max_batch)
end

# The center of the range of `v[lo:hi]`.
function _midrange(v::Vector{T}, lo::Int, hi::Int) where {T}
    checkbounds(v, lo:hi)
    mn = v[lo]
    mx = mn
    @inbounds for i in (lo + 1):hi
        mn = min(mn, v[i])
        mx = max(mx, v[i])
    end
    return (mn + mx) / 2
end

# Join consecutive batches while the union fits: neighbours in octree order are neighbours in space,
# and a batch of a few points wastes the dense kernels that follow.
function _merge_batches(batches::Vector{UnitRange{Int}}, max_batch::Int)
    out = 0
    for b in batches
        if out > 0 && last(b) - first(batches[out]) + 1 <= max_batch
            batches[out] = first(batches[out]):last(b)
        else
            out += 1
            batches[out] = b
        end
    end
    resize!(batches, out)
    return batches
end

# The shells whose extent reaches the bounding sphere of the points `lo:hi` of `pts`.
function _shell_list(bs::BasisSet{T}, ext::Vector{T}, pts::Matrix{T}, lo::Int, hi::Int) where {T}
    list = Vector{Int}(undef, length(bs.shells))
    return list[1:_shell_list!(list, bs, ext, pts, lo, hi)]
end

# The same shells into the first entries of `list`, which has room for every shell; returns their
# number. The slack of `sqrt(eps(T))` times the distances compared keeps a shell that rounding of the
# sphere would drop.
function _shell_list!(list::Vector{Int}, bs::BasisSet{T}, ext::Vector{T}, pts::Matrix{T}, lo::Int, hi::Int) where {T}
    c1 = (minimum(i -> pts[1, i], lo:hi) + maximum(i -> pts[1, i], lo:hi)) / 2
    c2 = (minimum(i -> pts[2, i], lo:hi) + maximum(i -> pts[2, i], lo:hi)) / 2
    c3 = (minimum(i -> pts[3, i], lo:hi) + maximum(i -> pts[3, i], lo:hi)) / 2
    # The square root of the largest squared distance: sqrt is monotone, so this is the largest distance.
    r2 = zero(T)
    for i in lo:hi
        dx = pts[1, i] - c1
        dy = pts[2, i] - c2
        dz = pts[3, i] - c3
        r2 = max(r2, dx * dx + dy * dy + dz * dz)
    end
    rad = sqrt(r2)
    n = 0
    for (s, sh) in enumerate(bs.shells)
        dx = T(sh.center[1]) - c1
        dy = T(sh.center[2]) - c2
        dz = T(sh.center[3]) - c3
        dist = sqrt(dx * dx + dy * dy + dz * dz)
        # A distance that overflows gives NaN, for which the comparison is false: the shell stays in the list.
        if !(dist - rad > ext[s] + sqrt(eps(T)) * (dist + rad))
            n += 1
            list[n] = s
        end
    end
    return n
end

# The rule of an atom: the one spec, or the entry of a table keyed by the atomic number.
_atom_spec(spec::AtomicGridSpec, ::Int) = spec
function _atom_spec(specs::AbstractDict{Int, AtomicGridSpec}, Z::Int)
    if !haskey(specs, Z)
        throw(ArgumentError(@msg("dft: the grid table has no entry for element $Z")))
    end
    return specs[Z]
end

# The radial nodes and weights of an atom: Mura–Knowles on the scale 5 R of its radius, or the spec's
# double-exponential rule.
function _radial_nodes(spec::AtomicGridSpec, Z::Int, ::Type{T}) where {T}
    rule = spec.radial
    isnothing(rule) && return mura_knowles_radial(spec.nradial, T(5) * T(BRAGG_SLATER[Z]))
    return double_exponential_radial(rule, T)
end

# The Lebedev rule size of each radial shell: the full rule, or the pruned one.
function _shell_orders(spec::AtomicGridSpec, Z::Int, r::AbstractVector)
    p = spec.pruning
    isnothing(p) && return fill(spec.lebedev_order, length(r))
    p isa ShellPartition && return p.orders
    return map(ri -> pruned_order(p, Z, ri, spec.lebedev_order), r)
end

# The points of one radial shell (radius `ri`, radial weight `wri`) about the center `c` of atom
# `ia` that the thresholds keep, appended after column `k` of `pts` and entry `k` of `wts`; returns
# the new count. The Becke weight of `ia` is that of `_becke_point!` (smoothing 3, size adjustment),
# in the same order of operations, computed for all the angular points at once: `xyz`, `dist` and
# `cell` hold one row per angular point. The bounds are checked once
# here, so the per-point loops skip them (measured: 11% of the serial grid of water at level 1).
function _shell_points!(
        pts::Matrix{T}, wts::Vector{T}, k::Int, xyz::Matrix{T}, dist::Matrix{T}, cell::Matrix{T},
        ws::BeckeWorkspace{T}, ia::Int, c::NTuple{3, T}, ri::T, wri::T, ang::Matrix{T}, wa::Vector{T}
    ) where {T}
    n = length(wa)
    na = ws.natoms
    checkbounds(ang, 3, n)
    checkbounds(xyz, n, 3)
    checkbounds(dist, n, na)
    checkbounds(cell, n, na)
    checkbounds(cell, 1, ia)
    checkbounds(ws.pos, 3, na)
    checkbounds(ws.R, na, na)
    checkbounds(ws.a, na, na)
    checkbounds(pts, 3, k + n)
    checkbounds(wts, k + n)
    @inbounds for j in 1:n
        xyz[j, 1] = c[1] + ri * ang[1, j]
        xyz[j, 2] = c[2] + ri * ang[2, j]
        xyz[j, 3] = c[3] + ri * ang[3, j]
    end
    for A in 1:na
        p1 = ws.pos[1, A]
        p2 = ws.pos[2, A]
        p3 = ws.pos[3, A]
        @inbounds for j in 1:n
            dx = xyz[j, 1] - p1
            dy = xyz[j, 2] - p2
            dz = xyz[j, 3] - p3
            dist[j, A] = sqrt(dx * dx + dy * dy + dz * dz)
            cell[j, A] = one(T)
        end
    end
    for A in 1:(na - 1), B in (A + 1):na
        Rab = ws.R[A, B]
        Rab < T(BECKE_SAME_SITE) && continue
        a = ws.a[A, B]
        @inbounds for j in 1:n
            μ = (dist[j, A] - dist[j, B]) / Rab
            s = μ + a * (1 - μ * μ)
            s = T(1) / 2 * s * (3 - s * s)
            s = T(1) / 2 * s * (3 - s * s)
            s = T(1) / 2 * s * (3 - s * s)
            cell[j, A] *= T(1) / 2 * (1 - s)
            cell[j, B] *= T(1) / 2 * (1 + s)
        end
    end
    @inbounds for j in 1:n
        total = zero(T)
        for A in 1:na
            total += cell[j, A]
        end
        wb = total < T(BECKE_MIN_SUM) ? zero(T) : cell[j, ia] / total
        wb < T(MIN_BECKE_WEIGHT) && continue
        w = 4 * T(π) * wri * wa[j] * wb
        abs(w) <= T(MIN_TOTAL_WEIGHT) && continue
        k += 1
        pts[1, k] = xyz[j, 1]
        pts[2, k] = xyz[j, 2]
        pts[3, k] = xyz[j, 3]
        wts[k] = w
    end
    return k
end

function _atom_grid(
        ia::Int, mol::Molecule, bs::BasisSet{T}, ext::Vector{T}, grid_spec, max_batch::Int,
        ws::BeckeWorkspace{T}
    ) where {T}
    atom = mol.atoms[ia]
    spec = _atom_spec(grid_spec, basis_element(atom))
    r, wr = _radial_nodes(spec, basis_element(atom), T)
    orders = _shell_orders(spec, basis_element(atom), r)
    cap = sum(orders)
    pts = Matrix{T}(undef, 3, cap)
    wts = Vector{T}(undef, cap)
    k = 0
    m = maximum(orders)
    na = length(mol.atoms)
    xyz = Matrix{T}(undef, m, 3)
    dist = Matrix{T}(undef, m, na)
    cell = Matrix{T}(undef, m, na)
    c = (T(atom.position[1]), T(atom.position[2]), T(atom.position[3]))
    for i in eachindex(r)
        ang, wa = lebedev_rule(orders[i], T)
        k = _shell_points!(pts, wts, k, xyz, dist, cell, ws, ia, c, r[i], wr[i], ang, wa)
    end
    perm = collect(1:k)
    batches = UnitRange{Int}[]
    _octree_batches(batches, perm, pts, max_batch)
    return AtomGrid{T}(pts, wts, perm, batches)
end

# Write the points of `a` (atom `ia`) in batch order into columns `off + 1 : off + m` of the
# molecular arrays, and its batches, shifted by `off`, with their shell lists into entries
# `nb + 1` on.
function _place_atom(
        points::Matrix{T}, weights::Vector{T}, owner::Vector{Int}, batches::Vector{UnitRange{Int}}, lists::Vector{Vector{Int}},
        a::AtomGrid{T}, ia::Int, off::Int, nb::Int, bs::BasisSet{T}, ext::Vector{T}
    ) where {T}
    for (i, p) in pairs(a.perm)
        for q in 1:3
            points[q, off + i] = a.points[q, p]
        end
        weights[off + i] = a.weights[p]
        owner[off + i] = ia
    end
    for (j, b) in pairs(a.batches)
        g = (first(b) + off):(last(b) + off)
        batches[nb + j] = g
        lists[nb + j] = _shell_list(bs, ext, points, first(g), last(g))
    end
    return nothing
end

function _grid_worker(
        slots::Vector{AtomGrid{T}}, w::Int, nworkers::Int, mol::Molecule, bs::BasisSet{T}, ext::Vector{T},
        spec, max_batch::Int
    ) where {T}
    ws = BeckeWorkspace{T}(length(mol.atoms))
    _becke_refresh!(ws, mol)
    for ia in w:nworkers:length(mol.atoms)
        slots[ia] = _atom_grid(ia, mol, bs, ext, spec, max_batch, ws)
    end
    return nothing
end

function _place_worker(
        points::Matrix{T}, weights::Vector{T}, owner::Vector{Int}, batches::Vector{UnitRange{Int}}, lists::Vector{Vector{Int}},
        slots::Vector{AtomGrid{T}}, offs::Vector{Int}, nbs::Vector{Int}, w::Int, nworkers::Int, bs::BasisSet{T}, ext::Vector{T}
    ) where {T}
    for ia in w:nworkers:length(slots)
        _place_atom(points, weights, owner, batches, lists, slots[ia], ia, offs[ia], nbs[ia], bs, ext)
    end
    return nothing
end

"""
    build_grid(mol, bs, spec::AtomicGridSpec, ::Type{T}; nworkers = 1, max_batch = 256) -> MolecularGrid{T}
    build_grid(mol, bs, spec; T = Float64, nworkers = 1, max_batch = 256)

The molecular grid of `mol` in type `T`: for each atom the Mura–Knowles radial shells
(`r_mk = 5 R`, `R` from [`BRAGG_SLATER`](@ref)) times the Lebedev rule of `spec`, with the weight
`4π w_rad w_ang w_Becke`; points whose Becke weight is below 1e-14, and points whose total weight has a magnitude of at most
1e-20, are dropped. The points of each atom are split by octree, the cells joined in octree order while
their union fits, into batches of at most `max_batch` points (atoms in order, so the grid does not
depend on `nworkers`), and each
batch lists the shells of `bs` whose [`shell_extents`](@ref) reach its bounding sphere. The atoms
are built by `nworkers` tasks. `spec` may be a dictionary from atomic number to `AtomicGridSpec`, with an
entry for every element of `mol` (otherwise an `ArgumentError`). The shell data of `bs` is converted to `T`.
"""
function build_grid(
        mol::Molecule, bs::BasisSet, spec::Union{AtomicGridSpec, AbstractDict{Int, AtomicGridSpec}}, ::Type{T}; nworkers::Integer = 1,
        max_batch::Integer = 256
    ) where {T <: AbstractFloat}
    nworkers >= 1 || throw(ArgumentError(@msg("dft: nworkers must be at least 1, got $nworkers")))
    max_batch >= 1 || throw(ArgumentError(@msg("dft: max_batch must be at least 1, got $max_batch")))
    for a in mol.atoms
        _atom_spec(spec, basis_element(a))
    end
    natoms = length(mol.atoms)
    bsT = BasisSet{T}(
        Shell{T}[Shell{T}(s.center, s.atom, s.l, s.exponents, s.coefficients, s.ao_offset) for s in bs.shells],
        bs.nao, bs.name
    )
    ext = shell_extents(bsT)
    slots = Vector{AtomGrid{T}}(undef, natoms)
    nw = min(Int(nworkers), natoms)
    mb = Int(max_batch)
    if nw == 1
        _grid_worker(slots, 1, 1, mol, bsT, ext, spec, mb)
    else
        tasks = [Threads.@spawn(_grid_worker(slots, w, nw, mol, bsT, ext, spec, mb)) for w in 1:nw]
        foreach(wait, tasks)
    end
    # Each atom's first point and first batch in the molecular arrays.
    offs = zeros(Int, natoms + 1)
    nbs = zeros(Int, natoms + 1)
    for ia in 1:natoms
        offs[ia + 1] = offs[ia] + length(slots[ia].perm)
        nbs[ia + 1] = nbs[ia] + length(slots[ia].batches)
    end
    points = Matrix{T}(undef, 3, offs[end])
    weights = Vector{T}(undef, offs[end])
    owner = Vector{Int}(undef, offs[end])
    batches = Vector{UnitRange{Int}}(undef, nbs[end])
    lists = Vector{Vector{Int}}(undef, nbs[end])
    if nw == 1
        _place_worker(points, weights, owner, batches, lists, slots, offs, nbs, 1, 1, bsT, ext)
    else
        tasks = [Threads.@spawn(_place_worker(points, weights, owner, batches, lists, slots, offs, nbs, w, nw, bsT, ext)) for w in 1:nw]
        foreach(wait, tasks)
    end
    return MolecularGrid{T}(points, weights, owner, batches, lists, mb)
end

function build_grid(
        mol::Molecule, bs::BasisSet, spec::Union{AtomicGridSpec, AbstractDict{Int, AtomicGridSpec}}; T::Type{<:AbstractFloat} = Float64,
        nworkers::Integer = 1, max_batch::Integer = 256
    )
    return build_grid(mol, bs, spec, T; nworkers, max_batch)
end
