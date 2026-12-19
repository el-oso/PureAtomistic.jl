# The two acceptance clusters, cut from crystal structures, printed as `.inp` geometry blocks.
#
#     julia --project=bench bench/acceptance/cut_clusters.jl
#
# Cu2(HCOO)4: the copper paddlewheel of HKUST-1, Crystallography Open Database entry 4002052
# (Peterson et al., Chem. Mater. 26, 4712 (2014)), space group Fm-3m, a = 26.2711 Å.
# Zn4O(HCOO)6: the Zn4O(CO2)6 node of MOF-5, entry 1516287 (Lock et al., J. Phys. Chem. C 114, 16181
# (2010)), space group Fm-3m, a = 25.8247 Å.
# Both are neutral. The ring carbon bonded to each carboxylate carbon is replaced by a hydrogen on the same
# bond direction at 1.09 Å. The symmetry operators are generated from the Fm-3m generators (the point group
# m-3m at the origin and the face-centering translations); the unique atoms are those of the entries.
using LinearAlgebra

const OPS = let
    gens = [
        (Int[0 -1 0; 1 0 0; 0 0 1], [0, 0, 0] // 1),
        (Int[0 0 1; 1 0 0; 0 1 0], [0, 0, 0] // 1),
        (Int[-1 0 0; 0 -1 0; 0 0 -1], [0, 0, 0] // 1),
        (Int[1 0 0; 0 1 0; 0 0 1], [0, 1 // 2, 1 // 2]),
        (Int[1 0 0; 0 1 0; 0 0 1], [1 // 2, 0, 1 // 2]),
    ]
    mod1r(t) = map(x -> x - floor(x), t)
    ops = Set([(Int[1 0 0; 0 1 0; 0 0 1], Rational{Int}[0, 0, 0])])
    grow = true
    while grow
        grow = false
        for (R, t) in collect(ops), (G, s) in gens
            n = (G * R, mod1r(G * t + s))
            n in ops || (push!(ops, n); grow = true)
        end
    end
    collect(ops)
end
@assert length(OPS) == 192

# The atoms of the 27 cells around the origin cell: (symbol, Cartesian position in Å).
function crystal(a, unique_atoms)
    seen = Vector{Vector{Float64}}()
    atoms = Tuple{String, Vector{Float64}}[]
    for (sym, f) in unique_atoms, (R, t) in OPS
        p = R * f .+ t
        p = p .- floor.(p .+ 1.0e-6)
        any(q -> all(abs.(q .- p) .< 1.0e-4), seen) && continue
        push!(seen, p)
        for i in -1:1, j in -1:1, k in -1:1
            push!(atoms, (sym, a .* (p .+ [i, j, k])))
        end
    end
    return atoms
end

near(atoms, p, sym, r) = [x for x in atoms if x[1] == sym && 1.0e-6 < norm(x[2] - p) < r]

# The carboxylate carbons `cs` with a hydrogen in place of each ring carbon.
function hydrogens(atoms, cs)
    return map(cs) do c
        ring = near(atoms, c, "C", 1.6)
        @assert length(ring) == 1
        d = ring[1][2] - c
        c + 1.09 * d / norm(d)
    end
end

function print_cluster(name, atoms, a)
    println("# ", name, ": ", length(atoms), " atoms")
    println("geometry angstrom")
    c0 = sum(x[2] for x in atoms) / length(atoms)
    for (s, p) in sort(atoms; by = x -> (x[1] != "Cu" && x[1] != "Zn", x[1] != "O", x[1]))
        println(rpad(s, 3), join([string(lpad(round(v; digits = 6), 12)) for v in (p - c0)]))
    end
    println("end\n")
    return
end

# Cu2(HCOO)4
let a = 26.2711
    all = crystal(a, [("Cu", [0.283508, 0.283508, 0.0]), ("O", [0.24372, 0.31657, 0.05226]), ("C", [0.17857, 0.32143, 0.11371]), ("C", [0.20359, 0.29641, 0.06908]), ("C", [0.13531, 0.29998, 0.13531])])
    cu1 = a .* [0.283508, 0.283508, 0.0]
    cu2 = near(all, cu1, "Cu", 2.7)
    @assert length(cu2) >= 1
    println("# Cu-Cu = ", round(norm(cu2[1][2] - cu1); digits = 4), " Angstrom")
    metals = [("Cu", cu1), ("Cu", cu2[1][2])]
    os = unique(x -> round.(x[2]; digits = 3), vcat([near(all, m[2], "O", 2.3) for m in metals]...))
    @assert length(os) == 8
    cs = unique(x -> round.(x[2]; digits = 3), vcat([near(all, o[2], "C", 1.4) for o in os]...))
    @assert length(cs) == 4
    hs = [("H", h) for h in hydrogens(all, [c[2] for c in cs])]
    print_cluster("cu2_hcoo4", vcat(metals, os, cs, hs), a)
end

# Zn4O(HCOO)6
let a = 25.8247
    all = crystal(a, [("Zn", [0.206474, 0.293526, 0.206474]), ("O", [0.25, 0.25, 0.25]), ("O", [0.21951, 0.28049, 0.13385]), ("C", [0.25, 0.25, 0.11148]), ("C", [0.25, 0.25, 0.05365])])
    o0 = a .* [0.25, 0.25, 0.25]
    zns = near(all, o0, "Zn", 2.1)
    @assert length(zns) == 4
    zns = unique(x -> round.(x[2]; digits = 3), zns)
    os = unique(x -> round.(x[2]; digits = 3), vcat([near(all, z[2], "O", 2.1) for z in zns]...))
    os = [o for o in os if norm(o[2] - o0) > 0.1]
    @assert length(os) == 12
    cs = unique(x -> round.(x[2]; digits = 3), vcat([near(all, o[2], "C", 1.4) for o in os]...))
    @assert length(cs) == 6
    hs = [("H", h) for h in hydrogens(all, [c[2] for c in cs])]
    print_cluster("zn4o_hcoo6", vcat(zns, [("O", o0)], os, cs, hs), a)
end
