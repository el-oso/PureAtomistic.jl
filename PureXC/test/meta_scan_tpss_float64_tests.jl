# StrictMode's value-free scan of the compiled point and array signatures of every meta-GGA at
# orders 0 to 4, both number types and both spins: no signature has a finding for any of the three
# guarantees. The outputs of order 4 are 35 fields, a tuple that `map` does not unroll. The scan
# keeps the compiled code of every signature it reads alive, so each item scans one slice (number
# type, functionals, orders, point or array signatures) in a file of its own and so a process of
# its own; the cache of verdicts is cleared after each functional.
@testmodule MetaScan begin
    using PureXC, StrictMode

    functional(name::Symbol, ::Type{T}) where {T} = getfield(PureXC, name)(T)

    function failures(names, ::Type{T}, orders; kinds = (:point, :array)) where {T}
        guarantees = (:typestable, :noalloc, :noboxing)
        failed = String[]
        check(f, types) = for r in StrictMode.findings(f, types; guarantees)
            r.status === :fail && push!(failed, string(r.guarantee, " ", r.func, r.signature))
        end
        for name in names
            f = functional(name, T)
            F = typeof(f)
            for K in orders
                if :point in kinds
                    check(xc_derivatives, (F, Val{K}, T, T, T))
                    check(xc_derivatives, (F, Val{K}, NTuple{2, T}, NTuple{3, T}, NTuple{2, T}))
                end
                if :array in kinds
                    for x in ((zeros(T, 4), zeros(T, 4), zeros(T, 4)), (zeros(T, 2, 4), zeros(T, 3, 4), zeros(T, 2, 4)))
                        out = xc_outputs(f, Val(K), x...)
                        check(xc_evaluate!, (typeof(out), F, Val{K}, map(typeof, x)...))
                    end
                end
            end
            StrictMode.clear_cache!()
            GC.gc()
        end
        return failed
    end
end

@testitem "meta-GGA signatures pass the StrictMode scan (tpss_x, tpss_c, orders 0 to 2, Float64)" tags = [:checks] setup = [MetaScan] begin
    @test isempty(MetaScan.failures((:tpss_x,), Float64, 0:4))
    @test isempty(MetaScan.failures((:tpss_c,), Float64, 0:2))
end
