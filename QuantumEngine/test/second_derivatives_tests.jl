# Second-derivative integrals of `Integrals`: the one-electron hessian blocks against central
# differences of the analytic first derivatives, their symmetry and translational invariance, the
# ERI blocks of a basis set with Taylor-valued centers against the contracted ERI gradient,
# generic indexing and allocation.

@testmodule HessRef begin
    using QuantumEngine, PureTaylor, StaticArrays
    using QuantumEngine.Basis: Shell
    using QuantumEngine.System: Atom, Molecule

    using QuantumEngine.Integrals: MDEngine, IntegralThresholds, eri_shell_quartet!
    using QuantumEngine.Basis: ncart, ao_range

    export taylor_basis, hessian_slot, gradient_slot, eri_sums, central3, richardson_ok

    const H = 1.0e-4

    # `mol` with atom `a` moved by `δ` along axis `k`.
    function _displaced(mol, a, k, δ)
        atoms = [
            Atom(x.symbol, n == a ? [x.position[i] + (i == k ? δ : 0.0) for i in 1:3] : collect(x.position))
                for (n, x) in enumerate(mol.atoms)
        ]
        return Molecule(atoms)
    end

    """
        central3(f, mol, a, k) -> (D1, D2, D3, fmax)

    The central differences of `f(molecule)` at `h = H`, `H/2` and `H/4` for atom `a`, axis `k`,
    and the largest `|f|` over the six evaluations (`f` returns an array).
    """
    function central3(f, mol, a, k)
        steps = map((H, H / 2, H / 4)) do h
            fp, fm = f(_displaced(mol, a, k, h)), f(_displaced(mol, a, k, -h))
            ((fp .- fm) ./ (2h), max(maximum(abs, fp), maximum(abs, fm)))
        end
        return steps[1][1], steps[2][1], steps[3][1], maximum(s[2] for s in steps)
    end

    """
        richardson_ok(D, D1, D2, D3, ρ) -> Bool

    Whether `|D − R3| ≤ |R3 − R2| + (1·1 + 20·2 + 64·4)/45 · ρ` in every element, with
    `R1 = (4D2 − D1)/3`, `R2 = (4D3 − D2)/3`, `R3 = (16R2 − R1)/15 = (64D3 − 20D2 + D1)/45` and `ρ` the
    rounding of the difference quotient at `h = H` (that at `H/2^(i−1)` is `2^(i−1) ρ`).
    """
    function richardson_ok(D, D1, D2, D3, ρ)
        R1 = (4 .* D2 .- D1) ./ 3
        R2 = (4 .* D3 .- D2) ./ 3
        R3 = (16 .* R2 .- R1) ./ 15
        bound = abs.(R3 .- R2) .+ ((1 + 20 * 2 + 64 * 4) / 45) .* ρ
        excess = abs.(D .- R3) .- bound
        ok = all(excess .<= 0)
        ok || println("Richardson bound fails: max (|D − R3| − bound) = ", maximum(excess), ", at |D − R3| = ", abs.(D .- R3)[argmax(excess)])
        return ok
    end

    """
        taylor_basis(bs, natoms, Val(K)) -> BasisSet{Taylor{3natoms,K,…}}

    `bs` with each shell center as Taylor numbers of order `K` in the `3 natoms` coordinates, the
    coordinate `k` of atom `a` the variable `3(a − 1) + k`, and the exponents and coefficients as
    constants.
    """
    function taylor_basis(bs::BasisSet{Float64}, natoms::Int, ::Val{K}) where {K}
        N = 3natoms
        L = binomial(N + K, K)
        S = Taylor{N, K, (1 << N) - 1, Float64, L}
        shells = map(bs.shells) do s
            c = SVector{3, S}(ntuple(k -> S(ntuple(j -> j == 1 ? s.center[k] : (j == 1 + 3(s.atom - 1) + k ? 1.0 : 0.0), L)), 3))
            Shell{S}(c, s.atom, s.l, S.(s.exponents), S.(s.coefficients), s.ao_offset)
        end
        return BasisSet(shells, bs.nao, bs.name)
    end

    """The multi-index of the first derivative in variable `i` of `N`."""
    gradient_slot(N, i) = ntuple(j -> Int(j == i), N)

    """The multi-index of `∂²/∂u_i∂u_j` of `N` variables."""
    hessian_slot(N, i, j) = ntuple(m -> Int(m == i) + Int(m == j), N)

    """
        eri_sums(tb, P) -> (EJ, EK, N, sabsJ, sabsK)

    Over every ordered shell quartet of the Taylor-centered basis set `tb`, with every screen off,
    `EJ = ½ Σ P_μν P_λσ (μν|λσ)` and `EK = ¼ Σ P_μλ P_νσ (μν|λσ)`, the number `N` of terms of each,
    and for each variable `u` the absolute sums `sabsJ[u]` and `sabsK[u]` of the terms' first-order
    parts.
    """
    function eri_sums(tb::BasisSet{S}, P) where {N, S <: Taylor{N}}
        eng = MDEngine(tb; thresholds = IntegralThresholds{S}(schwarz = 0.0, density = 0.0, primitive = 0.0))
        ws = eng.workspaces[1]
        shells = tb.shells
        EJ, EK = zero(S), zero(S)
        nterms = 0
        sabsJ, sabsK = zeros(N), zeros(N)
        for a in eachindex(shells), b in eachindex(shells), c in eachindex(shells), d in eachindex(shells)
            buf = zeros(S, ncart(shells[a].l), ncart(shells[b].l), ncart(shells[c].l), ncart(shells[d].l))
            eri_shell_quartet!(buf, ws, eng, a, b, c, d)
            for (l, σ) in enumerate(ao_range(shells[d])), (k, λ) in enumerate(ao_range(shells[c])),
                    (j, ν) in enumerate(ao_range(shells[b])), (i, μ) in enumerate(ao_range(shells[a]))
                v = buf[i, j, k, l]
                wJ, wK = P[μ, ν] * P[λ, σ] / 2, P[μ, λ] * P[ν, σ] / 4
                EJ += wJ * v
                EK += wK * v
                nterms += 1
                for u in 1:N
                    g = abs(PureTaylor.coefficient(v, gradient_slot(N, u)))
                    sabsJ[u] += abs(wJ) * g
                    sabsK[u] += abs(wK) * g
                end
            end
        end
        return EJ, EK, nterms, sabsJ, sabsK
    end
end

# Central differences of the analytic first derivatives of `derivatives.jl` on water/6-31G*: for the
# block `(a1, a2)`, `f` is `∂X/∂R_{a1}` as a function of the geometry, differenced along atom `a2` at
# h_i = h/2^(i−1), h = 1e-4, i = 1, 2, 3. The quotients are D_i = D + c h_i² + d h_i⁴ + O(h⁶), so
# R1 = (4D2 − D1)/3 and R2 = (4D3 − D2)/3 keep the h⁴ term and R3 = (16R2 − R1)/15
# = (64D3 − 20D2 + D1)/45 only O(h⁶). Per element (class (b), derived):
#
#     |D − R3| ≤ |R3 − R2| + Σ_i |c_i| ρ_i,   c = (1, −20, 64)/45,   ρ_i = 4 eps · max|f| / h_i,
#
# the first term the next-order estimate, the h⁴ error of R2 that R3 removes (R3 − R2 = (R2 − R1)/15),
# the second the rounding of each quotient (the rounding term of the spec's bound) carried through
# the linear combination R3.
@testitem "second derivatives against differences of first derivatives" setup = [Fixtures, HessRef] begin
    using QuantumEngine.Integrals: OneElectronWorkspace, overlap_gradient!, kinetic_gradient!,
        nuclear_attraction_gradient!, HessianWorkspace, overlap_hessian!, kinetic_hessian!, nuclear_attraction_hessian!
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g*")
    n = bs.nao
    hw = HessianWorkspace(bs)
    H = ntuple(_ -> zeros(n, n), 9)
    new3() = (zeros(n, n), zeros(n, n), zeros(n, n))
    stack3(d) = cat(d...; dims = 3)
    grad(g!) = (m, a) -> (d = new3(); g!(d, build_basis(m, "6-31g*"), m, a); stack3(d))
    cases = (
        (
            (d, a1, a2) -> overlap_hessian!(d, bs, a1, a2, hw),
            grad((d, b, m, a) -> overlap_gradient!(d, b, a, OneElectronWorkspace(b))),
        ),
        (
            (d, a1, a2) -> kinetic_hessian!(d, bs, a1, a2, hw),
            grad((d, b, m, a) -> kinetic_gradient!(d, b, a, OneElectronWorkspace(b))),
        ),
        # With the operator derivative the nuclei move with the basis; without it they stay.
        (
            (d, a1, a2) -> nuclear_attraction_hessian!(d, bs, mol, a1, a2, hw),
            grad((d, b, m, a) -> nuclear_attraction_gradient!(d, b, m, a, OneElectronWorkspace(b))),
        ),
        (
            (d, a1, a2) -> nuclear_attraction_hessian!(d, bs, mol, a1, a2, hw; include_operator_derivative = false),
            grad((d, b, m, a) -> nuclear_attraction_gradient!(d, b, mol, a, OneElectronWorkspace(b); include_operator_derivative = false)),
        ),
    )
    bad = Tuple{Int,Int,Int,Int}[]
    for (c, (hess!, g)) in enumerate(cases), a1 in eachindex(mol.atoms), a2 in eachindex(mol.atoms)
        hess!(H, a1, a2)
        for l in 1:3
            D1, D2, D3, fmax = central3(m -> g(m, a1), mol, a2, l)
            richardson_ok(stack3(H[(3l - 2):(3l)]), D1, D2, D3, 4 * eps(Float64) * fmax / 1.0e-4) || push!(bad, (c, a1, a2, l))
        end
    end
    @test isempty(bad)
end

# The block `(a, b)` is the transpose of the block `(b, a)`, entry by entry within `8 eps · |X|`,
# X the entry of `(a, b)`.
@testitem "second derivatives: symmetry" setup = [Fixtures] begin
    using QuantumEngine.Integrals: HessianWorkspace, overlap_hessian!, kinetic_hessian!, nuclear_attraction_hessian!
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g*")
    n = bs.nao
    hw = HessianWorkspace(bs)
    Hab, Hba = ntuple(_ -> zeros(n, n), 9), ntuple(_ -> zeros(n, n), 9)
    bad_transpose = Tuple{Int,Int,Int,Int,Int}[]
    bad_symmetric = Tuple{Int,Int,Int,Int,Int}[]
    for (h, hess!) in enumerate(
            (
                (d, a1, a2) -> overlap_hessian!(d, bs, a1, a2, hw), (d, a1, a2) -> kinetic_hessian!(d, bs, a1, a2, hw),
                (d, a1, a2) -> nuclear_attraction_hessian!(d, bs, mol, a1, a2, hw),
                (d, a1, a2) -> nuclear_attraction_hessian!(d, bs, mol, a1, a2, hw; include_operator_derivative = false),
            )
        )
        for a in eachindex(mol.atoms), b in eachindex(mol.atoms)
            hess!(Hab, a, b)
            hess!(Hba, b, a)
            for k in 1:3, l in 1:3
                X, Y = Hab[k + 3(l - 1)], Hba[l + 3(k - 1)]
                all(abs.(X .- Y) .<= 8 * eps(Float64) .* abs.(X)) || push!(bad_transpose, (h, a, b, k, l))
                X == X' || push!(bad_symmetric, (h, a, b, k, l))
            end
        end
    end
    @test isempty(bad_transpose)
    @test isempty(bad_symmetric)
end

# Class (b): `|Σ_b ∂²X/∂R_a∂R_b| ≤ 8 eps · N · S_abs`, N the number of contributions summed and
# S_abs their absolute sum, for S, T and V with the operator derivative. For S and T a contribution
# is one block; for V it is one block's basis-function term (`include_operator_derivative = false`)
# or its operator term (the difference), as for the first derivatives.
# As for the first derivatives, the blocks are assembled so that these sums hold by construction;
# the item checks the assembly and the rounding, and the finite-difference items check each block.
@testitem "second derivatives: translational invariance" setup = [Fixtures] begin
    using QuantumEngine.Integrals: HessianWorkspace, overlap_hessian!, kinetic_hessian!, nuclear_attraction_hessian!
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g*")
    n = bs.nao
    na = length(mol.atoms)
    hw = HessianWorkspace(bs)
    new9() = ntuple(_ -> zeros(n, n), 9)
    # Each entry: the contributions of the block `(a, b)`.
    parts(h!) = (a, b) -> (d = new9(); h!(d, a, b); (d,))
    function vparts(a, b)
        full, basis = new9(), new9()
        nuclear_attraction_hessian!(full, bs, mol, a, b, hw)
        nuclear_attraction_hessian!(basis, bs, mol, a, b, hw; include_operator_derivative = false)
        return (basis, map(-, full, basis))
    end
    bad = Tuple{Int,Int,Int}[]
    for (h, contributions) in enumerate(
            (
                parts((d, a1, a2) -> overlap_hessian!(d, bs, a1, a2, hw)), parts((d, a1, a2) -> kinetic_hessian!(d, bs, a1, a2, hw)),
                vparts,
            )
        )
        for a in 1:na
            total, sabs, N = new9(), new9(), 0
            for b in 1:na, c in contributions(a, b)
                for q in 1:9
                    total[q] .+= c[q]
                    sabs[q] .+= abs.(c[q])
                end
                N += 1
            end
            for q in 1:9
                all(abs.(total[q]) .<= 8 * eps(Float64) * N .* sabs[q]) || push!(bad, (h, a, q))
            end
        end
    end
    @test isempty(bad)
end

# On water/6-31G with a random symmetric density, `E₂ = ½ Σ P_μν P_λσ (μν|λσ) − exx · ¼ Σ P_μλ P_νσ
# (μν|λσ)` contracted in the test from the ERI blocks of a basis set whose centers are second-order
# Taylor numbers in the nine coordinates. Its first-order part is `eri_gradient_contract!` within
# `8 eps · N · S_abs` (class (b): N the number of terms the test sums and S_abs the absolute sum of
# their first-order parts); its second-order part is compared with the central differences of
# `eri_gradient_contract!` (every screen off, as in the first-derivative items) by the derived
# Richardson bound of "second derivatives against differences of first derivatives", except for the
# rounding: the gradient sum cancels, so max|G| understates the scale of its terms. The rounding term
# is an estimate, not a proven bound: each evaluation of `G_u` is taken to be rounded by eps · S_u,
# S_u = Σ|terms of G_u| (measured here as the absolute sum of the first-order parts of the terms,
# sabsJ[u] + exx · sabsK[u]), which gives ρ_i = 2 eps · S_u / (2 h_i) = eps · S_u / h_i for the
# quotient at h_i. On 6-31G* the first-order part is checked on first-order Taylor numbers.
@testitem "second derivatives: Taylor ERIs" setup = [Fixtures, HessRef] begin
    using QuantumEngine.Integrals: MDEngine, IntegralThresholds, ERIGradientWorkspace, eri_gradient_contract!
    using PureTaylor: coefficient
    using Random: MersenneTwister
    mol = Fixtures.water()
    na = length(mol.atoms)
    N = 3na
    th = IntegralThresholds{Float64}(schwarz = 0.0, density = 0.0, primitive = 0.0)
    bs = build_basis(mol, "6-31g")
    n = bs.nao
    rng = MersenneTwister(18)
    P = rand(rng, n, n) .- 0.5
    P = (P + P') / 2
    EJ, EK, nterms, sabsJ, sabsK = eri_sums(taylor_basis(bs, na, Val(2)), P)
    engd = MDEngine(bs; thresholds = th, deriv_order = 1)
    gws = ERIGradientWorkspace(engd)
    function gradient(m, exx)
        e = MDEngine(build_basis(m, "6-31g"); thresholds = th, deriv_order = 1)
        G = zeros(na, 3)
        eri_gradient_contract!(G, ERIGradientWorkspace(e), e, (P,); exx)
        return vec(permutedims(G))
    end
    bad_first = Tuple{Float64,Int,Int}[]
    bad_second = Tuple{Float64,Int,Int}[]
    for exx in (0.0, 0.25, 1.0)
        E2 = EJ - exx * EK
        G = zeros(na, 3)
        eri_gradient_contract!(G, gws, engd, (P,); exx)
        for a in 1:na, k in 1:3
            u = 3(a - 1) + k
            bound = 8 * eps(Float64) * nterms * (sabsJ[u] + exx * sabsK[u])
            abs(coefficient(E2, gradient_slot(N, u)) - G[a, k]) <= bound || push!(bad_first, (exx, a, k))
        end
        for b in 1:na, l in 1:3
            D1, D2, D3, _ = central3(m -> gradient(m, exx), mol, b, l)
            v = 3(b - 1) + l
            D = [(u == v ? 2 : 1) * coefficient(E2, hessian_slot(N, u, v)) for u in 1:N]
            ρ = eps(Float64) .* (sabsJ .+ exx .* sabsK) ./ 1.0e-4
            richardson_ok(D, D1, D2, D3, ρ) || push!(bad_second, (exx, b, l))
        end
    end
    @test isempty(bad_first)
    @test isempty(bad_second)
    # On 6-31G*, whose d shells take the general kernel (the one that skips Hermite coefficients that
    # are exactly zero), the first-order part on first-order Taylor numbers is `eri_gradient_contract!`
    # within the same class (b) bound.
    bsd = build_basis(mol, "6-31g*")
    nd = bsd.nao
    Pd = rand(rng, nd, nd) .- 0.5
    Pd = (Pd + Pd') / 2
    EJd, EKd, ntd, sJd, sKd = eri_sums(taylor_basis(bsd, na, Val(1)), Pd)
    engdd = MDEngine(bsd; thresholds = th, deriv_order = 1)
    Gd = zeros(na, 3)
    eri_gradient_contract!(Gd, ERIGradientWorkspace(engdd), engdd, (Pd,); exx = 0.25)
    bad_d = [(a, k) for a in 1:na for k in 1:3 if !(abs(coefficient(EJd - 0.25 * EKd, gradient_slot(N, 3(a - 1) + k)) - Gd[a, k]) <= 8 * eps(Float64) * ntd * (sJd[3(a - 1) + k] + 0.25 * sKd[3(a - 1) + k]))]
    @test isempty(bad_d)
end

@testitem "second derivatives: generic indexing" setup = [Fixtures] begin
    using QuantumEngine.Integrals: HessianWorkspace, overlap_hessian!, kinetic_hessian!, nuclear_attraction_hessian!
    using OffsetArrays: OffsetArray
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    n = bs.nao
    hw = HessianWorkspace(bs)
    off(A) = OffsetArray(copy(A), -2, 5)
    vw(B) = view(B, 2:(size(B, 1) - 1), 2:(size(B, 2) - 1))
    for hess! in (
            d -> overlap_hessian!(d, bs, 1, 2, hw), d -> kinetic_hessian!(d, bs, 2, 2, hw),
            d -> nuclear_attraction_hessian!(d, bs, mol, 1, 3, hw), d -> nuclear_attraction_hessian!(d, bs, mol, 2, 2, hw),
        )
        ref = ntuple(_ -> zeros(n, n), 9)
        hess!(ref)
        o = ntuple(_ -> off(fill(7.0, n, n)), 9)
        hess!(o)
        @test all(parent(o[q]) == ref[q] for q in 1:9)
        bigs = ntuple(_ -> fill(7.0, n + 2, n + 2), 9)
        hess!(map(vw, bigs))
        @test all(bigs[q][2:(end - 1), 2:(end - 1)] == ref[q] && bigs[q][1, 1] == 7.0 for q in 1:9)
    end
end

@testitem "second derivatives: allocation-free" tags = [:checks] setup = [Fixtures] begin
    using QuantumEngine.Integrals: HessianWorkspace, overlap_hessian!, kinetic_hessian!, nuclear_attraction_hessian!
    using StrictModeTest
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g*")
    n = bs.nao
    hw = HessianWorkspace(bs)
    d = ntuple(_ -> zeros(n, n), 9)
    # @test_noalloc throws a StrictViolation unless AllocCheck proves the call allocation-free.
    @test (@test_noalloc overlap_hessian!(d, bs, 1, 2, hw)) === d
    @test (@test_noalloc kinetic_hessian!(d, bs, 1, 1, hw)) === d
    @test (@test_noalloc nuclear_attraction_hessian!(d, bs, mol, 1, 2, hw)) === d
    @test (@test_noalloc nuclear_attraction_hessian!(d, bs, mol, 2, 2, hw; include_operator_derivative = false)) === d
    @test all(all(isfinite, M) for M in d)
end

@testitem "second derivatives: convenience forms and errors" setup = [Fixtures] begin
    using QuantumEngine.Integrals: HessianWorkspace, overlap_hessian!, kinetic_hessian!, nuclear_attraction_hessian!,
        overlap_hessian, kinetic_hessian, nuclear_attraction_hessian, boys!
    using PureTaylor: Taylor, variable
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    n = bs.nao
    hw = HessianWorkspace(bs)
    d = ntuple(_ -> zeros(n, n), 9)
    @test overlap_hessian(bs, 1, 2) == overlap_hessian!(d, bs, 1, 2, hw)
    @test kinetic_hessian(bs, 2, 1) == kinetic_hessian!(d, bs, 2, 1, hw)
    @test nuclear_attraction_hessian(bs, mol, 3, 3; include_operator_derivative = false) ==
        nuclear_attraction_hessian!(d, bs, mol, 3, 3, hw; include_operator_derivative = false)
    bad = ntuple(q -> q == 9 ? zeros(n - 1, n) : zeros(n, n), 9)
    @test_throws "integrals: d2S is $(n - 1)×$(n), the basis has $(n) functions" overlap_hessian!(bad, bs, 1, 2, hw)
    @test_throws "integrals: d2T is $(n - 1)×$(n), the basis has $(n) functions" kinetic_hessian!(bad, bs, 1, 2, hw)
    @test_throws "integrals: d2V is $(n - 1)×$(n), the basis has $(n) functions" nuclear_attraction_hessian!(bad, bs, mol, 1, 2, hw)
    @test_throws "integrals: atoms must be ≥ 1, got 0 and 2" overlap_hessian!(d, bs, 0, 2, hw)
    @test_throws "integrals: atoms 1 and 4 are not both atoms of the molecule, which has 3" nuclear_attraction_hessian!(d, bs, mol, 1, 4, hw)
    # The workspace holds l ≤ 1 for 6-31G; a d shell is above it.
    @test_throws "integrals: the workspace holds l ≤ 1, the basis has a shell with l = 2" overlap_hessian!(
        ntuple(_ -> zeros(build_basis(mol, "6-31g*").nao, build_basis(mol, "6-31g*").nao), 9), build_basis(mol, "6-31g*"), 1, 2, hw
    )
    # The Taylor method of the Boys function: the order nmax + K must stay within BOYS_M_MAX, and the
    # scalar method's checks apply to the value.
    S = Taylor{1, 2, 1, Float64, 3}
    F = zeros(S, 23)
    @test_throws "integrals: Boys order 21 on Taylor numbers of order 2 needs order 23, above BOYS_M_MAX = 22" boys!(F, 21, variable(Val(1), Val(2), Val(1), 1.0))
    @test_throws "integrals: Boys argument must be finite and ≥ 0, got -1.0" boys!(F, 2, variable(Val(1), Val(2), Val(1), -1.0))
    @test_throws "integrals: Boys scratch has length 2, order 2 needs 3" boys!(F[1:2], 2, variable(Val(1), Val(2), Val(1), 1.0))
    # At orders 0 and 1 the series holds the scalar values and, at order 1, `−F_{m+1}`; exact, the same
    # Float64 recurrences from the same start (order 3 at order 0, order 4 at order 1).
    for x in (0.7, 40.0)
        F0 = boys!(zeros(Taylor{1, 0, 1, Float64, 1}, 4), 3, Taylor{1, 0, 1, Float64, 1}((x,)))
        F1 = boys!(zeros(Taylor{1, 1, 1, Float64, 2}, 4), 3, variable(Val(1), Val(1), Val(1), x))
        ref3, ref = boys!(zeros(4), 3, x), boys!(zeros(5), 4, x)
        @test all(F0[m + 1].c == (ref3[m + 1],) for m in 0:3)
        @test all(F1[m + 1].c == (ref[m + 1], -ref[m + 2]) for m in 0:3)
    end
end
