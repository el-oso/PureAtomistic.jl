# The spectra of `Response`: line shapes, the curves of excited states, Koopmans' lines, and the CSV text
# against the oracle's captured files.

@testitem "spectrum: area" setup = [NTORef] begin
    using QuantumEngine.Response: broaden, uv_spectrum, ecd_spectrum, Excitation, UV_EV_NM
    using QuantumEngine.Units: HARTREE_TO_EV
    using OffsetArrays: OffsetArray
    using StaticArrays: SVector
    # The trapezoidal rule converges faster than any power of the step on a Gaussian; a Lorentzian leaves
    # `2 w / (π L)` of its area beyond a distance L on both sides.
    x = -200.0:0.05:200.0
    pos, int = [-3.0, 10.0], [0.7, -0.2]
    for k in 1:2
        one_line = zeros(2)
        one_line[k] = int[k]
        @test 0.05 * sum(broaden(pos, one_line, x; width = 1.5)) ≈ int[k] atol = 1.0e-13
        area = 0.05 * sum(broaden(pos, one_line, x; broadening = :lorentzian, width = 0.5))
        @test area ≈ int[k] * (1 - 2 * 0.5 / (π * 200)) atol = 1.0e-5
    end
    @test broaden([0.0], [1.0], [0.0]; width = 2.0) ≈ [1 / (2 * sqrt(2π))]
    @test broaden([0.0], [1.0], [2.0]; broadening = :lorentzian, width = 2.0) ≈ [1 / (4π)]
    @test broaden(OffsetArray(pos, -1), OffsetArray(int, -1), OffsetArray([1.0, 2.0], 5); width = 1.0) == broaden(pos, int, [1.0, 2.0]; width = 1.0)
    e = Excitation{Float64, 1}(0.2, (ones(1, 1),), nothing, 0.3, -0.4, zero(SVector{3, Float64}), :singlet)
    λ = UV_EV_NM / (0.2 * HARTREE_TO_EV)
    peak = 1 / (15 * sqrt(2π))
    @test uv_spectrum([e], [λ]) ≈ [0.3peak]
    @test ecd_spectrum([e], [λ]) ≈ [-0.4peak]
    @test_throws "response: broadening must be :gaussian or :lorentzian, got :box" broaden(pos, int, x; broadening = :box, width = 1.0)
    @test_throws "response: the line width must be finite and positive" broaden(pos, int, x; width = 0.0)
    @test_throws "response: 2 line positions and 1 intensities do not match" broaden(pos, [1.0], x; width = 1.0)
    @test_throws "response: an excitation energy of -0.1 Ha has no wavelength" uv_spectrum([NTORef.state((ones(1, 1),); energy = -0.1)], [200.0])
end

@testitem "pes: koopmans" setup = [Fixtures, NTORef] begin
    using QuantumEngine.SCF: RestrictedReference, UnrestrictedReference
    using QuantumEngine.Response: koopmans_pes
    using QuantumEngine.Units: HARTREE_TO_EV
    r, _ = scf_of(RestrictedReference(), Fixtures.h2())
    @test koopmans_pes(r) == [(-r.mo_energies[1][1] * HARTREE_TO_EV, 1.0)]
    u, _ = scf_of(UnrestrictedReference(), Molecule(Fixtures.h2().atoms; multiplicity = 3))
    # Two α and no β electrons.
    @test koopmans_pes(u) == [(-ε * HARTREE_TO_EV, 0.5) for ε in u.mo_energies[1]]
end

# The oracle's files read and written again are the same bytes. Its curves are those of its printed peaks: Lorentzians of
# half width 8 cm⁻¹ for Raman activities and Gaussians of 0.2 eV for photoelectron lines. A position printed to
# 5e-5 moves a line of area I by at most 5e-5 I times the largest slope of its shape, 1/(w² √(2πe)) for the
# Gaussian and 3√3/(8π w²) for the Lorentzian; an area printed to 5e-9 moves it by at most 5e-9 times the peak, 1/(w √(2π))
# or 1/(π w); and the curve is printed to 5e-9.
@testitem "csv: oracle bytes" begin
    using QuantumEngine.Response: broaden, write_spectrum_csv
    dir = joinpath(pkgdir(QuantumEngine), "test", "oracle", "captured")
    function table(name)
        text = read(joinpath(dir, name), String)
        lines = split(chomp(text), '\n')
        xname, yname = String.(split(lines[1], ','))
        rows = [parse.(Float64, split(l, ',')) for l in lines[2:end]]
        x, y = first.(rows), last.(rows)
        @test sprint(write_spectrum_csv, xname, yname, x, y) == text
        return x, y
    end
    for name in ("uv_peaks", "uv_curve", "ecd_peaks", "ecd_curve")
        table("water_tda_lda_sto3g.$(name).csv")
    end
    for (kind, broadening, w, slope, peak) in (("raman", :lorentzian, 8.0, 3sqrt(3) / (8π * 8.0^2), 1 / (π * 8.0)), ("pes", :gaussian, 0.2, 1 / (0.2^2 * sqrt(2π * ℯ)), 1 / (0.2 * sqrt(2π))))
        x, y = table("water_pbe_631g_spectroscopy.$(kind)_peaks.csv")
        grid, curve = table("water_pbe_631g_spectroscopy.$(kind)_curve.csv")
        bound = 5.0e-5 * slope * sum(abs, y) + 5.0e-9 * peak * length(y) + 5.0e-9
        d = maximum(abs, broaden(x, y, grid; broadening, width = w) .- curve)
        println("csv: ", kind, " curve, largest difference ", d, ", bound ", bound, ", largest value ", maximum(curve))
        @test d <= bound
        @test maximum(curve) > 1000bound
    end
    @test_throws "response: 1 positions and 2 values do not match" write_spectrum_csv(IOBuffer(), "x", "y", [1.0], [1.0, 2.0])
end
