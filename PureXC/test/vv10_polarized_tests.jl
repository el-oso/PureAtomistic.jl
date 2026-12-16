# The VV10 term for spin-polarized input and in Float32.

@testitem "VV10 polarized input equals the total-density evaluation" setup = [VV10Reference, VV10Potential, VV10Grid] begin
    using .VV10Potential, .VV10Grid
    grid, _ = reference()
    N = length(grid.w)
    term = vv10(b = 6.0, C = 0.01, density_threshold = 1.0e-13)
    E, out = run1(term, grid)
    # Unequal spin densities with the same total n and gamma = σαα + 2σαβ + σββ.
    f = 0.5 .+ 0.3 .* sin.(1:N)
    ρ = vcat((grid.n .* f)', (grid.n .* (1 .- f))')
    g = grid.g
    σ = vcat((g .* 0.4)', (g .* 0.175)', (g .* 0.25)')
    ws = nlc_workspace(term, N)
    outp = (; e = zeros(N), vrho = zeros(2, N), vsigma = zeros(3, N))
    Ep = nlc_evaluate!(outp, ws, term, Val(1), grid.r, grid.w, ρ, σ)
    # The total n and γ are formed by rounded sums, so agreement is to the rounding of those sums
    # carried through the potential: 1e-12 relative on the energy density where it is not tiny.
    kept = grid.n .>= 1.0e-13
    @test all(i -> abs(outp.e[i] - out.e[i]) <= 1.0e-12 * abs(out.e[i]) + 1.0e-300, findall(kept))
    @test outp.vrho[1, :] == outp.vrho[2, :]
    @test outp.vsigma[1, :] == outp.vsigma[3, :] && outp.vsigma[2, :] == 2 .* outp.vsigma[1, :]
    @test all(i -> abs(outp.vrho[1, i] - out.vrho[i]) <= 1.0e-12 * abs(out.vrho[i]), findall(kept))
    @test all(i -> abs(outp.vsigma[1, i] - out.vsigma[i]) <= 1.0e-10 * abs(out.vsigma[i]), findall(kept))
    # A point dropped by the threshold on the total density has exact zeros in every row.
    @test all(i -> iszero(outp.vrho[1, i]) && iszero(outp.vsigma[2, i]) && iszero(outp.e[i]), findall(.!kept))
end

@testitem "VV10 in Float32 against the 256-bit sums" setup = [VV10Reference, VV10Potential, VV10Grid] begin
    using .VV10Reference, .VV10Potential, .VV10Grid
    grid, _ = reference()
    n = 60
    g32 = (r = Float32.(grid.r[:, 1:n]), w = Float32.(grid.w[1:n]), n = Float32.(grid.n[1:n]), g = Float32.(grid.g[1:n]))
    term = vv10(Float32; b = 6.0f0, C = 0.01f0, density_threshold = 1.0f-13)
    out = (; e = zeros(Float32, n), vrho = zeros(Float32, n), vsigma = zeros(Float32, n))
    E = nlc_evaluate!(out, nlc_workspace(term, n), term, Val(1), g32.r, g32.w, g32.n, g32.g)
    @test E isa Float32
    Eb, eb, vb, sb, Ab, Ub, Wb = exact_vv10(g32.r, g32.w, g32.n, g32.g, Float32(6), Float32(0.01), 1.0f-13)
    # Counted bound (b) in units of Float32 eps, with the Float32 constants of the term in place of
    # the 256-bit ones, so the comparison is limited by the input constants: κ and ω₀ each carry
    # 2 and 4 eps (see the point rows), entering the sum through g at relative weight 1.
    eps32 = eps(Float32)
    for i in findall(g32.n .>= 1.0f-13)
        p = PureXC._nlc_point(term, Val(1), g32.n[i], g32.g[i])
        terms = (g32.n[i] * term.beta, abs(eb[i] - g32.n[i] * term.beta))
        @test abs(out.e[i] - eb[i]) <= 2 * (n + 16 + 24) * eps32 * sum(terms)
        vterms = (term.beta, abs(Ab[i]), abs(g32.n[i] * p.dn[1] * Ub[i]), abs(g32.n[i] * p.dn[2] * Wb[i]))
        @test abs(out.vrho[i] - vb[i]) <= 2 * (n + 32 + 40) * eps32 * sum(vterms)
    end
end
