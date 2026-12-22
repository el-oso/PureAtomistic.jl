# Computes the widths ζ of `GAUSSIAN_WIDTHS` (src/solvation/cavity.jl): for each Lebedev order, the ζ at
# which the Gaussian charges that hold a unit sphere at unit potential sum to 1, the charge of a
# conducting sphere (the Born condition; A. W. Lange and J. M. Herbert, J. Chem. Phys. 133, 244111
# (2010), below eq. (3.2)). The root is found by bisection between 4 and 6.
#
# Usage: run this file in the project QuantumEngine/test; it prints the entries of the table.

module GaussianWidths

    using LinearAlgebra: Symmetric, cholesky!
    using QuantumEngine.DFT: lebedev_rule
    using QuantumEngine.Solvation: Solvation, Cavity
    using StrictMode: @strict_policy

    # The sum of the charges at unit potential on the unit sphere for the width `ζ`.
    function total_charge(order::Int, ζ::Float64)
        P, w = lebedev_rule(order, Float64)
        cavity = Cavity{Float64}(P, P, 4π .* w, fill(1, order), [1.0], ζ ./ sqrt.(4π .* w), ones(order))
        A, _ = Solvation._surface_matrix(cavity, 1)
        return sum(cholesky!(Symmetric(A, :L)) \ ones(order))
    end

    # The root of `total_charge(order, ζ) == 1`.
    function gaussian_width(order::Int)
        lo, hi = 4.0, 6.0
        s = sign(total_charge(order, lo) - 1)
        s == sign(total_charge(order, hi) - 1) && error("the width is not between 4 and 6")
        mid = (lo + hi) / 2
        while lo < mid < hi
            sign(total_charge(order, mid) - 1) == s ? (lo = mid) : (hi = mid)
            mid = (lo + hi) / 2
        end
        return mid
    end

    @strict_policy (:typestable, :noboxing)
end

if abspath(PROGRAM_FILE) == @__FILE__
    using QuantumEngine.DFT: lebedev_orders
    for order in lebedev_orders()
        println("    ", order, " => ", round(GaussianWidths.gaussian_width(order); digits = 13), ",")
    end
end
