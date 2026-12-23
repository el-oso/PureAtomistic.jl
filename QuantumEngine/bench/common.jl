# Helpers shared by the benchmark scripts of this directory: the cases, the core-Hamiltonian
# guess, JSON lines in, and those of `plain.jl`. Each
# script is run with `--project=QuantumEngine/bench` (`libcint_gate.jl`'s libcint arm with
# `--project=QuantumEngine/bench/libcint`); both environments hold QuantumEngine and Chairmarks.

using QuantumEngine
using QuantumEngine.IO: read_xyz, parse_json_value, JSONValue, JSONNull, JSONBool, JSONInt, JSONBigInt,
    JSONFloat, JSONString, JSONArray, JSONObject
using QuantumEngine.Integrals: OneElectronWorkspace, overlap!, kinetic!, nuclear_attraction!, schwarz_bounds, eri_shell_quartet!
using QuantumEngine.Basis: ncart
using LinearAlgebra: Symmetric, eigen

include(joinpath(@__DIR__, "plain.jl"))

const CASES_DIR = joinpath(BENCH_DIR, "oracle_cases")

# The guess gap below which the occupied count is ambiguous (two arms could pick different P).
const GAP_MIN = 1.0e-6

"""
    case_path(case) -> String

The geometry file `bench/oracle_cases/<case>.xyz` (Å), the one geometry source of every arm.
"""
case_path(case::AbstractString) = joinpath(CASES_DIR, case * ".xyz")

"""
    case_molecule(case) -> Molecule

The molecule of `case_path(case)`, read with `read_xyz` (Å converted to bohr).
"""
function case_molecule(case::AbstractString)
    path = case_path(case)
    return Molecule(only(open(io -> read_xyz(io; source = path), path)).atoms)
end

"""
    core_guess(bs, mol, nocc) -> (; P, Cocc, S, H, gap)

The core-Hamiltonian guess of `bs` on `mol`: the generalized eigenvectors `C` of
`eigen(Symmetric(H), Symmetric(S))` with `H = T + V`, `Cocc` the first `nocc` columns,
`P = 2 Cocc Coccᵀ` and the gap `ε[nocc + 1] − ε[nocc]`.
"""
function core_guess(bs, mol, nocc::Int)
    ws = OneElectronWorkspace(bs)
    S = overlap!(Matrix{Float64}(undef, bs.nao, bs.nao), bs, ws)
    H = kinetic!(Matrix{Float64}(undef, bs.nao, bs.nao), bs, ws)
    V = nuclear_attraction!(Matrix{Float64}(undef, bs.nao, bs.nao), bs, mol, ws)
    H .+= V
    F = eigen(Symmetric(H), Symmetric(S))
    1 <= nocc < bs.nao || throw(ArgumentError("bench: nocc = $nocc needs 1 ≤ nocc < nao = $(bs.nao)"))
    Cocc = F.vectors[:, 1:nocc]
    P = 2 .* (Cocc * Cocc')
    return (; P, Cocc, C = F.vectors, S, H, gap = F.values[nocc + 1] - F.values[nocc])
end

"""
    json_lines(cmd) -> Vector{Dict{String,Any}}

Run `cmd` (stderr passed through), and parse every stdout line that starts with `{` as a JSON
object. Throws if the process fails, with the command, its exit code and the names of the variables that `cmd` sets
differently from this process. Their values and the rest of the environment can hold secrets, and the errors of `read` and
`run` would show them.
"""
function json_lines(cmd::Cmd)
    env = Dict(split.(something(cmd.env, ["$k=$v" for (k, v) in ENV]), '='; limit = 2))
    changed = [k => get(env, k, nothing) for k in union(keys(env), keys(ENV)) if get(env, k, nothing) != get(ENV, k, nothing)]
    out = IOBuffer()
    # Without `env` in the command, an error about starting it does not show the environment either.
    process = withenv(() -> run(pipeline(ignorestatus(Cmd(cmd; env = nothing)); stdout = out)), changed...)
    success(process) ||
        error("bench: exit code $(process.exitcode), signal $(process.termsignal) from $(Cmd(cmd.exec)); variables set: $(join(first.(changed), ", "))")
    return [to_julia(parse_json_value(l)) for l in split(String(take!(out)), '\n') if startswith(l, '{')]
end

"""
    to_julia(v::JSONValue)

`v` as `Nothing`, `Bool`, `Int`, `Float64`, `String`, `Vector{Any}` or `Dict{String,Any}`.
"""
function to_julia(v::JSONValue)
    k = v.kind
    k == JSONNull && return nothing
    k == JSONBool && return v.int == 1
    k == JSONInt && return v.int
    (k == JSONFloat || k == JSONBigInt) && return v.num
    k == JSONString && return v.str
    k == JSONArray && return Any[to_julia(x) for x in v.items]
    return Dict{String, Any}(key => to_julia(x) for (key, x) in zip(v.keys, v.items))
end


"""
    eri_quartets(eng, cut) -> (quartets, bufs)

The unique shell quartets `a ≥ b`, `c ≤ a`, `d ≤ (c == a ? b : c)` of the engine's basis set with
`Q_ab Q_cd ≥ cut` (`schwarz_bounds`; `cut = -Inf` keeps every quartet), in that loop order, each
with a block buffer of its shape (one buffer per shape, shared by the quartets of that shape).
"""
function eri_quartets(eng, cut::Real)
    Q = schwarz_bounds(eng)
    shells = eng.basis.shells
    shapes = Dict{NTuple{4, Int}, Array{Float64, 4}}()
    quartets = NTuple{4, Int}[]
    bufs = Array{Float64, 4}[]
    for a in eachindex(shells), b in 1:a, c in 1:a, d in 1:(c == a ? b : c)
        Q[a, b] * Q[c, d] >= cut || continue
        dims = map(s -> ncart(shells[s].l), (a, b, c, d))
        push!(quartets, (a, b, c, d))
        push!(bufs, get!(() -> zeros(dims), shapes, dims))
    end
    return quartets, bufs
end

"""
    eri_sweep!(bufs, quartets, ws, eng) -> nothing

`eri_shell_quartet!` on every quartet of `eri_quartets`, each into its buffer.
"""
function eri_sweep!(bufs, quartets, ws, eng)
    for q in eachindex(quartets, bufs)
        a, b, c, d = quartets[q]
        eri_shell_quartet!(bufs[q], ws, eng, a, b, c, d)
    end
    return nothing
end

"""
    alkane(n) -> Molecule

The all-trans alkane of `n` carbons: C–C 1.53 Å and C–H 1.09 Å, tetrahedral angles.
"""
function alkane(n::Int)
    Å = QuantumEngine.Units.ANGSTROM_TO_BOHR
    a, b = 1.53 * sind(54.75), 1.53 * cosd(54.75)
    atoms = QuantumEngine.System.Atom{Float64}[]
    for k in 1:n
        s = iseven(k) ? 1 : -1
        x = Å * [a * k, s * b / 2, 0.0]
        push!(atoms, Atom("C", x))
        push!(atoms, Atom("H", x + Å * [0, s * 0.63, 0.89]), Atom("H", x + Å * [0, s * 0.63, -0.89]))
        k == 1 && push!(atoms, Atom("H", x + Å * [-0.89, -s * 0.63, 0]))
        k == n && push!(atoms, Atom("H", x + Å * [0.89, -s * 0.63, 0]))
    end
    return Molecule(atoms)
end
