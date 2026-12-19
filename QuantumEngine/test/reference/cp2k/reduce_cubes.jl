# Reduces CP2K cube files of one orthorhombic cell to the Fourier components of their density that the
# Bloechl fit uses, and writes them as TOML (`gpw_water_density_g.toml`).
#
# The cube's density f(r) is sampled at r = (i, j, k) L / N; its transform on the cell's reciprocal lattice,
# ∫ f(r) exp(−i G·r) dr with G = 2π n/L, is the grid sum h³ Σ f exp(−i G·r), exact for the band-limited density
# the grid holds, and equals h³ times the FFT at index n mod N. Only half of the wave vectors are stored: the
# transform at −G is the conjugate. The cell edge and the atoms are taken from the CP2K input, not from the
# cube's header, which carries 6 decimals.
#
# The file was written once from the two cubes of one CP2K run (`gpw_water.inp`) with
#
#     julia --project=QuantumEngine/test QuantumEngine/test/reference/cp2k/reduce_cubes.jl \
#         total_density.cube electron_density.cube gpw_water_density_g.toml
module CubeReduce

    using FFTL: FFTL
    using StaticArrays: SVector
    using StrictMode: @strict_policy
    using TOML: TOML
    using QuantumEngine.Errors: @msg
    using QuantumEngine.SCF: Bloechl, _bloechl_system

    """
        read_cube(io) -> (; N, origin, Z, positions, data)

    The cube in `io`: grid size `N` per axis, the origin, the atoms' atomic numbers `Z` and `positions` (bohr) and
    `data[i, j, k]`. Throws for axes that are not along x, y, z.
    """
    function read_cube(io::IO)
        readline(io)
        readline(io)
        t = split(readline(io))
        nat = parse(Int, t[1])
        origin = SVector{3, Float64}(parse(Float64, t[2]), parse(Float64, t[3]), parse(Float64, t[4]))
        N = zeros(Int, 3)
        for d in 1:3
            t = split(readline(io))
            N[d] = parse(Int, t[1])
            for e in 1:3
                (e == d || iszero(parse(Float64, t[1 + e]))) ||
                    throw(ArgumentError(@msg("cube: axis $(d) is not along its coordinate")))
            end
        end
        Z = Int[]
        positions = SVector{3, Float64}[]
        for _ in 1:nat
            t = split(readline(io))
            push!(Z, parse(Int, t[1]))
            push!(positions, SVector{3, Float64}(parse(Float64, t[3]), parse(Float64, t[4]), parse(Float64, t[5])))
        end
        # The values run with z fastest, then y, then x.
        vals = Float64[]
        sizehint!(vals, N[1] * N[2] * N[3])
        for line in eachline(io), tok in eachsplit(line)
            push!(vals, parse(Float64, tok))
        end
        length(vals) == N[1] * N[2] * N[3] ||
            throw(ArgumentError(@msg("cube: $(length(vals)) values, expected $(N[1] * N[2] * N[3])")))
        data = permutedims(reshape(vals, N[3], N[2], N[1]), (3, 2, 1))
        return (; N = SVector{3, Int}(N[1], N[2], N[3]), origin, Z, positions, data)
    end

    # The transform ∫ f exp(−i G·r) dr at G = 2π n/L for each `n` in `ns`, origin 0, from the spectrum `F` of the grid
    # values.
    function samples(F::Array{ComplexF64, 3}, L::SVector{3, Float64}, ns::Vector{SVector{3, Int}})
        N = size(F)
        h3 = L[1] * L[2] * L[3] / (N[1] * N[2] * N[3])
        out = Vector{ComplexF64}(undef, length(ns))
        for k in eachindex(ns)
            n = ns[k]
            out[k] = h3 * F[mod(n[1], N[1]) + 1, mod(n[2], N[2]) + 1, mod(n[3], N[3]) + 1]
        end
        return out
    end

    # The wave-vector indices n with 0 < |G| < gcut in one half-space (the other half is the conjugate).
    function half_lattice(L::SVector{3, Float64}, gcut::Float64)
        nmax = SVector{3, Int}(floor(Int, gcut * L[1] / 2π), floor(Int, gcut * L[2] / 2π), floor(Int, gcut * L[3] / 2π))
        ns = SVector{3, Int}[]
        for i in 0:nmax[1], j in (-nmax[2]):nmax[2], k in (-nmax[3]):nmax[3]
            (i > 0 || j > 0 || (iszero(j) && k > 0)) || continue
            G2 = (2π)^2 * ((i / L[1])^2 + (j / L[2])^2 + (k / L[3])^2)
            G2 < gcut^2 && push!(ns, SVector{3, Int}(i, j, k))
        end
        return ns
    end

    # The wave vectors 2π n / L of `ns` and of their negatives.
    function full_lattice(L::SVector{3, Float64}, ns::Vector{SVector{3, Int}})
        G = SVector{3, Float64}[]
        for n in ns
            g = 2π * SVector{3, Float64}(n[1] / L[1], n[2] / L[2], n[3] / L[3])
            push!(G, g)
            push!(G, -g)
        end
        return G
    end

    # The rounding of one printed value: 5 significant digits, f = ±0.xxxxx 10^e, so the value is off by at most
    # 5e-6 10^e <= 5e-6 10^ceil(log10 |f|).
    rounding(x::Float64) = iszero(x) ? 0.0 : 5.0e-6 * 10.0^ceil(log10(abs(x)))

    """
        charge_spectra(L, ns, positions, gcut, N) -> Vector{Array{ComplexF64, 3}}

    The spectra `W_a(G)` on an `N` grid, one per atom, with which the rounding of a density printed on that grid moves
    the fitted charges: the fitted charge is linear in the density, `δq_a = Σ_r δf_r φ_a(r)`, with
    `φ_a(r) = h³ Re Σ_G exp(i G·r) W_a(G)` and `W_a(G) = w(G) Σ_j c_aj s_j g_j(G)`, where `w` is the fit's weight,
    `g_j` the Gaussians' transforms, `s` the scales of the fit's system and `c_aj = Σ_(i on a) s_i (K⁻¹)_ij` its inverse.
    """
    function charge_spectra(
            L::SVector{3, Float64}, ns::Vector{SVector{3, Int}}, positions::Vector{SVector{3, Float64}}, gcut::Float64,
            N::NTuple{3, Int}
        )
        b = Bloechl(L; gcut)
        ng = b.num_gauss
        radii = [b.min_radius * b.pfactor^(k - 1) for k in 1:ng]
        G = full_lattice(L, ns)
        na = length(positions)
        K, _, s = _bloechl_system(G, zeros(ComplexF64, length(G)), positions, radii, 0.0, gcut)
        M = na * ng
        Kinv = inv(K)[1:M, 1:M]
        spectra = Array{ComplexF64, 3}[]
        for a in 1:na
            W = zeros(ComplexF64, N)
            c = zeros(M)
            for j in 1:M, i in ((a - 1) * ng + 1):(a * ng)
                c[j] += s[i] * Kinv[i, j]
            end
            for g in G
                G2 = g[1]^2 + g[2]^2 + g[3]^2
                w = 4π * (G2 - gcut^2)^2 / (G2 * gcut^2)
                acc = 0.0im
                for j in 1:M
                    atom, rad = (j - 1) ÷ ng + 1, radii[(j - 1) % ng + 1]
                    p = positions[atom]
                    acc += c[j] * s[j] * exp(-G2 * rad^2 / 4) * cis(-(g[1] * p[1] + g[2] * p[2] + g[3] * p[3]))
                end
                i1, i2, i3 = round(Int, g[1] * L[1] / 2π), round(Int, g[2] * L[2] / 2π), round(Int, g[3] * L[3] / 2π)
                W[mod(i1, N[1]) + 1, mod(i2, N[2]) + 1, mod(i3, N[3]) + 1] += w * acc
            end
            push!(spectra, W)
        end
        return spectra
    end

    # With e_r = rounding(f_r) and φ the real-space function of one atom's spectrum, `bound = Σ_r e_r |φ(r)|` is the
    # worst case of the rounding's effect on that atom's charge and `rms = √(Σ_r e_r² φ(r)² / 3)` the standard
    # deviation of independent roundings uniform in ±e_r.
    function charge_bounds(phi::Array{Float64, 3}, f::Array{Float64, 3})
        bound = 0.0
        sq = 0.0
        for k in eachindex(phi, f)
            e = rounding(f[k])
            bound += e * abs(phi[k])
            sq += e^2 * phi[k]^2
        end
        return bound, sqrt(sq / 3)
    end

    # The functions below call FFTL, whose `fft` and `bfft` dispatch at run time (JET reports in FFTL.fft), so they
    # are outside the policy; every computation they delegate to is inside it.

    # The transform of the grid values `data`, see `samples`.
    transform(data::Array{Float64, 3}, L, ns) = samples(FFTL.fft(data)::Array{ComplexF64, 3}, L, ns)

    # `charge_spectra` brought to real space for the printed density `f`: (; bound, rms) per atom.
    function charge_error(f::Array{Float64, 3}, L, ns, positions, gcut)
        N = size(f)
        h3 = L[1] * L[2] * L[3] / (N[1] * N[2] * N[3])
        bound, rms = Float64[], Float64[]
        for W in charge_spectra(L, ns, positions, gcut, N)
            bd, r = charge_bounds(h3 .* real.(FFTL.bfft(W)::Array{ComplexF64, 3}), f)
            push!(bound, bd)
            push!(rms, r)
        end
        return (; bound, rms)
    end

    # Writes the reduced transforms of the cubes `paths` (a name => file path pair for each) and, for the cube
    # named "total", the effect of its rounding on the fitted charges.
    function reduce_to_toml(paths::Dict{String, String}, L, positions, Z, gcut, out)
        result = Dict{String, Any}("gcut" => gcut)
        Lv = SVector{3, Float64}(L)
        ns = half_lattice(Lv, gcut)
        pos = [SVector{3, Float64}(p) for p in positions]
        for (name, path) in paths
            cube = open(read_cube, path)
            all(iszero, cube.origin) || throw(ArgumentError("the cube's origin must be 0"))
            g = transform(cube.data, Lv, ns)
            N = size(cube.data)
            h3 = prod(L) / prod(N)
            entry = Dict{String, Any}(
                "re" => real.(g), "im" => imag.(g),
                # The cube prints 5 significant digits; each value is rounded by at most `rounding`, so the transform
                # at any G is off by at most h³ Σ of those.
                "rounding_bound" => h3 * sum(rounding, cube.data),
                "grid" => collect(N), "cell" => collect(L),
                "Z" => Z, "positions" => [collect(p) for p in positions],
            )
            if name == "total"
                err = charge_error(cube.data, Lv, ns, pos, gcut)
                entry["charge_rounding_bound"] = err.bound
                entry["charge_rounding_rms"] = err.rms
            end
            result[name] = entry
        end
        result["n"] = [collect(n) for n in ns]
        open(io -> TOML.print(io, result), out, "w")
        return nothing
    end

    @strict_policy (:typestable, :noboxing) only = r"^(read_cube|samples|half_lattice|full_lattice|rounding|charge_spectra|charge_bounds)$"

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    total, electron, out = ARGS
    # The cell edge and the atoms of `gpw_water.inp` (O, H, H), in bohr: its angstrom values divided by
    # CP2K's 0.529177210903 Å/bohr.
    bohr = 0.529177210903
    L = ntuple(_ -> 10.58354421806 / bohr, 3)
    positions = [
        (5.29177210903, 5.29177210903, 5.40907210903) ./ bohr, (5.29177210903, 6.04897210903, 4.82257210903) ./ bohr,
        (5.29177210903, 4.53457210903, 4.82257210903) ./ bohr,
    ]
    CubeReduce.reduce_to_toml(Dict("total" => total, "electron" => electron), L, positions, [8, 1, 1], sqrt(6.0), out)
end
