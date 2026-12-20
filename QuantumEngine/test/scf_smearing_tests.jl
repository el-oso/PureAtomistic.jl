# Smeared occupations of `SCF`: the zero-width limit on water, the electron count and the free
# energy's derivative on stretched H2, a degenerate pair, an unrestricted O2 run, the unbracketed
# Fermi level, and allocation.

@testmodule SmearRef begin
    using QuantumEngine
    using QuantumEngine.SCF: run_scf, RestrictedReference, HartreeFock, DirectJK, SCFOptions
    using QuantumEngine.Integrals.Special: Special
    using PureTaylor: Taylor

    export h2_stretched, smeared, count_bound

    """
        h2_stretched() -> Molecule{Float64}

    H2 with the nuclei 4 bohr apart, where the σ_g and σ_u orbitals lie close enough together for a
    smearing width of 0.01 Ha to occupy both.
    """
    h2_stretched() = Molecule([Atom("H", [0.0, 0.0, -2.0]), Atom("H", [0.0, 0.0, 2.0])])

    """
        smeared(mol, basis, smearing, width; ref = RestrictedReference(), energy_tol = 1e-10) -> SCFResult

    The Hartree–Fock run of `mol` in `basis` on `DirectJK` with the given smearing.
    """
    function smeared(mol, basis, smearing, width; ref = RestrictedReference(), energy_tol = 1.0e-10)
        options = SCFOptions(; energy_tol, smearing, smearing_width = width)
        return run_scf(ref, mol, build_basis(mol, basis), HartreeFock(DirectJK()); options)
    end

    """
        count_bound(smearing, g, n, N, μ, w, T = Float64) -> T

    Class (b) bound on `|Σ occ − N|` after `occupations!` on `n` orbitals of `g` electrons with `N`
    electrons, to first order in `eps = eps(T)`: the sum of three terms.
    - `g n s |μ| eps / w`, from the bisection. It stops at adjacent floats or at an exact count, so μ
      is within `ulp(μ) ≤ eps |μ|` of where the computed count crosses N, and `|dN/dμ| ≤ g n s / w`
      with `s = max f(1 − f) = ¼` for Fermi–Dirac and `s = max e^{−x²}/√π = 1/√π` for Gaussian
      smearing (`f = ½ erfc(x)`, `df/dx = −e^{−x²}/√π`).
    - `g n eps`, from the rounding of `x = (ε − μ)/w`: two operations, `|Δx| ≤ 2 eps |x|`, which move
      each `g f` by at most `2 eps g max|x f′(x)| ≤ ½ g eps` (`max|x f′| = 0.224` for Fermi–Dirac and
      `1/√(2πe) = 0.242` for Gaussian smearing), counted twice: in the count the bisection compares
      and in the returned `occ`.
    - `2 (n + 3) N eps`, from evaluation and summation: each `f` is within `4 eps` relative of its
      value at the rounded x (exp, `1 + e` and the quotient, or erfc within 1 ulp), and a sum of `n`
      non-negative terms totalling N is within `(n − 1) eps N`; again counted twice.
    """
    function count_bound(smearing::Symbol, g, n, N, μ, w, ::Type{T} = Float64) where {T}
        s = smearing === :gaussian ? 1 / sqrt(T(π)) : T(1 // 4)
        return eps(T) * (g * n * s * abs(μ) / w + g * n + 2 * (n + 3) * N)
    end

    # `erfc` on a first-order Taylor number in one variable: `erfc(v + d u) = erfc(v) − (2/√π) e^{−v²} d u`.
    Special.erfc(x::Taylor{1, 1, M, Float64, 2}) where {M} =
        Taylor{1, 1, M, Float64, 2}((Special.erfc(x.c[1]), -2 / sqrt(π) * exp(-x.c[1]^2) * x.c[2]))
end

# Water/6-31G (HOMO–LUMO gap 0.7 Ha) at k_B T = 1e-6 Ha: every (ε − μ)/w exceeds 3e5 in magnitude, so
# each Fermi–Dirac occupation is exactly 2 or 0, the entropy term exactly 0, and the run takes the
# arithmetic of the unsmeared run (`density!` has one loop for every occupation).
@testitem "smearing: zero-width limit" setup = [Fixtures, SmearRef] begin
    using QuantumEngine.SCF: run_scf, RestrictedReference, HartreeFock, DirectJK, SCFOptions
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    r0 = run_scf(RestrictedReference(), mol, bs, HartreeFock(DirectJK()); options = SCFOptions(energy_tol = 1.0e-10))
    r = smeared(mol, "6-31g", :fermi_dirac, 1.0e-6)
    @test r.occupations[1] == [k <= 5 ? 2.0 : 0.0 for k in 1:bs.nao]
    @test r.energy == r0.energy
    @test r.energy_components.entropy == 0
    @test r.iterations == r0.iterations
end

# Class (b), `count_bound` (SmearRef), on H2/6-31G at 4 bohr (σ_g to σ_u 0.33 Ha) with w = 0.01 Ha.
# Measured: Σ occ = 2 exactly for both kinds (bounds 1.7e-14 Fermi–Dirac, 2.7e-14 Gaussian); the
# σ_u occupation is 1.3e-7 (Fermi–Dirac) and 1.8e-105 (Gaussian).
@testitem "smearing: electron count" setup = [SmearRef] begin
    using QuantumEngine.SCF: _fermi_level
    for kind in (:fermi_dirac, :gaussian)
        r = smeared(h2_stretched(), "6-31g", kind, 0.01)
        ε, occ = r.mo_energies[1], r.occupations[1]
        μ = _fermi_level(kind, ε, 2, 2, 0.01)
        @test abs(sum(occ) - 2) <= count_bound(kind, 2, length(ε), 2, μ, 0.01)
        @test r.energy_components.entropy < 0
    end
end

# Random spectra (`sort(randn(Xoshiro(seed), nmo))`, `nelec = 2 rand(rng, 1:nmo − 1)`) where the
# Fermi-level bisection alone misses the electron count by more than the rounding bound
# 2 γ_(nmo+1) n, `γ_k = k eps/(1 − k eps)`, that `occupations!` meets after its count step.
# Measured, bisection alone: 142 n eps (40 orbitals, w = 0.001) and 52 n eps (13 orbitals,
# w = 0.01), against bounds of 82 and 28 n eps.
@testitem "smearing: occupations sum to the electron count" begin
    using QuantumEngine.SCF: EigenWorkspace, SCFOptions, occupations!, _fermi_level, _smeared_terms
    using Random: Xoshiro
    γ(k) = k * eps() / (1 - k * eps())
    for (nmo, w, seed) in ((40, 0.001, 94), (13, 0.01, 498))
        rng = Xoshiro(seed)
        ε = sort(randn(rng, nmo))
        nelec = 2 * rand(rng, 1:(nmo - 1))
        bound = 2 * γ(nmo + 1) * nelec
        raw = zeros(nmo)
        _smeared_terms(:fermi_dirac, ε, _fermi_level(:fermi_dirac, ε, nelec, 2, w), w, 2, raw)
        @test abs(sum(raw) - nelec) > bound
        occ = zeros(nmo)
        occupations!(occ, ε, nelec, 2, SCFOptions(smearing = :fermi_dirac, smearing_width = w), EigenWorkspace{Float64}(nmo))
        @test abs(sum(occ) - nelec) <= bound
        @test all(o -> 0 <= o <= 2, occ)
    end
end

# Review Focus 3: a degenerate pair takes the same arithmetic, so its occupations are `==`.
@testitem "smearing: degenerate" begin
    using QuantumEngine.SCF: EigenWorkspace, SCFOptions, occupations!
    ε = [-1.0, -0.5, -0.5, 0.3]
    ws = EigenWorkspace{Float64}(4)
    for kind in (:fermi_dirac, :gaussian)
        occ = zeros(4)
        occupations!(occ, ε, 4, 2, SCFOptions(smearing = kind, smearing_width = 0.01), ws)
        @test occ[2] == occ[3]
        @test 0 < occ[2] < 2
    end
end

# At a fixed μ the grand potential Ω = Σ ε_i g f_i − TS − μ Σ g f_i satisfies ∂Ω/∂ε_k = g f_k, which is
# ∂(Σ ε g f − TS)/∂ε_k at fixed N: the term of the implicit μ(ε) multiplies ∂Ω/∂μ + N = 0. The
# derivative is taken by automatic differentiation: `_smeared_terms` on orbital energies carried as
# first-order Taylor numbers in ε_k (every entry of the same type, the others with a zero derivative),
# at the μ `occupations!` solves, held fixed.
#
# Class (b): the derivative coefficient is the sum of g f_k, ε_k g f_k', −μ g f_k' and the entropy
# term's derivative, whose own parts are w g f_k' (ln f_k + 1) and −w g f_k' (ln(1 − f_k) + 1)
# (Fermi–Dirac) or g x_k e^{−x_k²}/√π (Gaussian). All of them are formed from the same rounded
# x_k = (ε_k − μ)/w, on which they cancel to g f_k but for the rounding of x_k itself, at most
# 2 eps |ε_k − μ| g |f_k'|. Each part then carries at most 16 roundings (exp, log and erfc each
# within 1 ulp, the logarithms absolutely within a few eps), the other orbitals' derivative parts are
# exactly zero, and 4 additions combine the parts, so the coefficient is within 24 eps M, with M the
# sum of the parts' magnitudes and g f_k. Measured: at most 0.024 of the bound (Fermi–Dirac on H2);
# 3.2e-15 absolute.
@testitem "smearing: free energy derivative" setup = [SmearRef] begin
    using QuantumEngine.SCF: EigenWorkspace, SCFOptions, occupations!, _fermi_level, _smeared_terms
    using PureTaylor: Taylor, variable, coefficient
    w, g = 0.01, 2
    # The orbital energies of the converged H2 run, and a constructed spectrum with three orbitals
    # within 2w of the two electrons they share.
    cases = [(kind, smeared(h2_stretched(), "6-31g", kind, w).mo_energies[1], 2) for kind in (:fermi_dirac, :gaussian)]
    append!(cases, [(kind, [-1.0, -0.505, -0.5, -0.49, 0.3], 4) for kind in (:fermi_dirac, :gaussian)])
    bad = Tuple[]
    bad_fractional = Tuple[]
    for (kind, ε, N) in cases
        n = length(ε)
        μ = _fermi_level(kind, ε, N, g, w)
        occ = zeros(n)
        occupations!(occ, ε, N, g, SCFOptions(smearing = kind, smearing_width = w), EigenWorkspace{Float64}(n))
        any(o -> 0 < o < g, occ) || push!(bad_fractional, (kind, n, N))
        for k in 1:n
            εt = [variable(Val(1), Val(1), Val(1), ε[i], i == k ? 1.0 : 0.0) for i in 1:n]
            occt = similar(εt)
            mTS = _smeared_terms(kind, εt, μ, w, g, occt)
            Ω = sum(εt .* occt) + mTS - μ * sum(occt)
            d = coefficient(Ω, (1,))
            f = occ[k] / g
            x = (ε[k] - μ) / w
            fp = kind === :gaussian ? -exp(-x^2) / (sqrt(π) * w) : -f * (1 - f) / w
            parts = kind === :gaussian ? g * abs(x) * exp(-x^2) / sqrt(π) :
                iszero(fp) ? 0.0 : w * g * abs(fp) * (abs(log(f)) + abs(log1p(-f)) + 2)
            M = g * f + (abs(ε[k]) + abs(μ)) * g * abs(fp) + parts
            abs(d - occ[k]) <= 24 * eps(Float64) * M || push!(bad, (kind, n, N, k))
        end
    end
    @test isempty(bad_fractional)
    @test isempty(bad)
end

# O2/6-31G triplet, unrestricted, Fermi–Dirac at 0.001 Ha: each spin keeps its own count, within
# `count_bound` (SmearRef) with g = 1 and that spin's μ. Measured: both counts exact (bounds 4.4e-13
# and 3.8e-13), 19 iterations.
@testitem "smearing: unrestricted" setup = [Fixtures, SmearRef] begin
    using QuantumEngine.SCF: UnrestrictedReference, _fermi_level
    r = smeared(Fixtures.o2_triplet(), "6-31g", :fermi_dirac, 0.001; ref = UnrestrictedReference(), energy_tol = 1.0e-8)
    for (σ, N) in ((1, 9), (2, 7))
        ε, occ = r.mo_energies[σ], r.occupations[σ]
        μ = _fermi_level(:fermi_dirac, ε, N, 1, 0.001)
        @test abs(sum(occ) - N) <= count_bound(:fermi_dirac, 1, length(ε), N, μ, 0.001)
        @test all(o -> 0 <= o <= 1, occ)
    end
end

# The edges of `occupations!` under smearing: no electrons, every orbital full, Float32, views, a
# bracket that rounding leaves without the root, and aliased arguments.
@testitem "smearing: edges" setup = [SmearRef] begin
    using QuantumEngine.SCF: EigenWorkspace, SCFOptions, occupations!, _fermi_level
    using QuantumEngine: NumericalError
    ws = EigenWorkspace{Float64}(3)
    for kind in (:fermi_dirac, :gaussian)
        o = SCFOptions(smearing = kind, smearing_width = 0.01)
        occ = fill(-1.0, 3)
        @test occupations!(occ, [-1.0, 0.0, 1.0], 0, 2, o, ws) === 0.0
        @test occ == zeros(3)
        @test occupations!(occ, [-1.0, 0.0, 1.0], 6, 2, o, ws) <= 0
        @test occ == fill(2.0, 3)
        # Float32 and views through their axes.
        o32 = SCFOptions{Float32}(smearing = kind, smearing_width = 0.01f0)
        ε32 = Float32[-1, -0.5, -0.5, 0.3]
        occ32 = zeros(Float32, 4)
        @test occupations!(occ32, ε32, 4, 2, o32, EigenWorkspace{Float32}(4)) isa Float32
        μ32 = _fermi_level(kind, ε32, 4, 2, 0.01f0)
        @test abs(sum(occ32) - 4) <= count_bound(kind, 2, 4, 4, μ32, 0.01f0, Float32)
        vocc = view(zeros(Float32, 5), 2:5)
        @test occupations!(vocc, view([0.0f0; ε32], 2:5), 4, 2, o32, EigenWorkspace{Float32}(4)) ==
            occupations!(occ32, ε32, 4, 2, o32, EigenWorkspace{Float32}(4))
        @test vocc == occ32
        # ε_1 − c rounds to ε_1 = 1e30, where the three orbitals already hold 1.5 > 1 electrons.
        @test_throws NumericalError occupations!(zeros(3), fill(1.0e30, 3), 1, 1, o, ws)
        @test_throws "numerical: the Fermi level is not bracketed" occupations!(zeros(3), fill(1.0e30, 3), 1, 1, o, ws)
    end
    # occ and ε that share memory are refused, overlapping views of one array included; disjoint
    # views of one array are accepted.
    v = [-1.0, 0.0, 1.0]
    @test_throws "scf: occupations! needs occ and ε that do not share memory" occupations!(v, v, 2, 2, SCFOptions(), ws)
    a = [-1.0, 0.0, 1.0, 2.0, 0.0, 0.0]
    @test_throws ArgumentError occupations!(view(a, 1:3), view(a, 2:4), 2, 2, SCFOptions(), ws)
    occupations!(view(a, 4:6), view(a, 1:3), 2, 2, SCFOptions(), ws)
    @test a[4:6] == [2.0, 0.0, 0.0]
end

@testitem "smearing: allocation-free" tags = [:checks] begin
    using QuantumEngine.SCF: EigenWorkspace, SCFOptions, occupations!
    using StrictModeTest
    ε = [-1.0, -0.5, -0.5, 0.3]
    ws = EigenWorkspace{Float64}(4)
    occ = zeros(4)
    for kind in (:fermi_dirac, :gaussian)
        o = SCFOptions(smearing = kind, smearing_width = 0.01)
        # @test_noalloc throws a StrictViolation unless AllocCheck proves the call allocation-free.
        @test (@test_noalloc occupations!(occ, ε, 4, 2, o, ws)) isa Float64
        @test (@test_noalloc occupations!(view(occ, :), view(ε, :), 4, 2, o, ws)) isa Float64
    end
end
