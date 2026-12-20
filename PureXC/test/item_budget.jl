# The selection logic of the per-item time budget, kept free of the environment and of printing so
# that StrictMode can judge it.
module ItemBudget

    using StrictMode: @strict_policy

    const Times = Vector{Tuple{String, Float64}}

    # The items to report, longest first: those over `budget` seconds, or the 20 slowest when
    # `budget` is infinite.
    function slowest(times::Times, budget::Float64)
        sorted = sort(times; by = last, rev = true)
        isinf(budget) && return sorted[1:min(20, length(sorted))]
        return Times(filter(t -> last(t) > budget, sorted))
    end

    # The reported items that fail the run: none without a budget, else those not in `exceptions`.
    function violations(shown::Times, exceptions::Vector{String}, budget::Float64)
        failing = String[]
        isinf(budget) && return failing
        for (name, _) in shown
            name in exceptions || push!(failing, name)
        end
        return failing
    end

    @strict_policy (:typestable, :noboxing)

end
