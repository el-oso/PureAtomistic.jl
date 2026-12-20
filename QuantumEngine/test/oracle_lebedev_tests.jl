# The oracle's L110 and L302 tables (test/reference/oracle_lebedev.jl): point counts, and the
# defect of each table against the exact sphere integrals of the monomials up to its degree.

@testitem "oracle lebedev: strict signatures" tags = [:checks] setup = [OracleLebedev] begin
    using StrictModeTest: test_signatures
    using .OracleLebedev: oracle_lebedev, oracle_lebedev_defect
    sigs = [
        (oracle_lebedev, (Symbol, Int)),
        (oracle_lebedev_defect, (Vector{Float64}, Vector{Float64}, Vector{Float64}, Vector{Float64}, Int)),
    ]
    @test (test_signatures(sigs; guarantees = (:typestable, :noboxing)); true)
end

@testitem "oracle lebedev: points and defects" setup = [OracleLebedev] begin
    using .OracleLebedev: oracle_lebedev, oracle_lebedev_defect
    # Measured with 256-bit sums of the Float64 table: Σw − 4π and the largest monomial defect over
    # the degrees up to 17 (L110) and 29 (L302), in the oracle's measure of total 4π.
    bounds = Dict(
        (Symbol("8871d5f1"), 110) => 1.1e-13, (Symbol("8871d5f1"), 302) => 1.0e-15,
        (:be9ed6b, 110) => 0.23, (:be9ed6b, 302) => 0.11,
    )
    for ((commit, n), bound) in bounds
        x, y, z, w = oracle_lebedev(commit, n)
        @test length(w) == n
        @test all(abs(x[i]^2 + y[i]^2 + z[i]^2 - 1) <= 2eps() for i in eachindex(x, y, z))
        sumerr, by = oracle_lebedev_defect(x, y, z, w, n == 110 ? 17 : 29)
        worst = Float64(maximum(by))
        @test worst <= bound
        # The bound is tight to within a factor of 1.2 (a loose one would hide a changed table).
        @test worst >= bound / 1.2
        @test abs(Float64(sumerr)) <= worst
    end
end
