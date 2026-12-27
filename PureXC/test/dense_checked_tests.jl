# The dense point loop (`Array` inputs) and the checked point loop (views of them) of `xc_evaluate!` give identical outputs for
# pbe_c, b3lyp, tpss_x and scan_c (one per family; the loops are shared), each spin case, order and precision, on its points and on the first n points of its draw for counts n
# that are not a multiple of the vector width times the interleave count.
@testitem "dense and checked point loops agree bit for bit" begin
    isdefined(Main, :grid_points) || Base.include(Main, pkgdir(PureXC, "test", "libxc", "grid.jl"))
    isdefined(Main, :FUNCTIONALS) || Base.include(Main, pkgdir(PureXC, "bench", "points.jl"))
    first_points(a::AbstractVector, n) = a[1:n]
    first_points(a::AbstractMatrix, n) = a[:, 1:n]
    function evaluated(f, k, x)
        out = xc_outputs(f, k, x...)
        xc_evaluate!(out, f, k, x...)
        return out
    end
    # One functional of each family: the loops are shared by all of them.
    NIGHT_FUNCTIONALS = ("pbe_c", "b3lyp", "tpss_x", "scan_c")
    differ = String[]
    for (fi, name) in enumerate(Main.FUNCTIONALS), (si, spin) in enumerate((:restricted, :polarized))
        name in NIGHT_FUNCTIONALS || continue
        pops = Main.grid_populations(PureXC, name, spin)
        for T in (Float64, Float32)
            pop = T === Float64 ? pops.f64 : pops.f32
            x = Main.draw(pop, 4096, T, spin, Main.cell_seed(fi, si, string(T)))
            f = getfield(PureXC, Symbol(name))(T)
            for k in 0:2, n in (4096, 1, 7, 65)
                xn = map(a -> first_points(a, n), x)
                isequal(evaluated(f, Val(k), xn), evaluated(f, Val(k), map(a -> view(a, axes(a)...), xn))) ||
                    push!(differ, string(name, " ", spin, " ", k, " ", T, " at n = ", n))
            end
        end
    end
    @test isempty(differ)
    isempty(differ) || println("dense and checked outputs differ:\n  ", join(differ, "\n  "))
end
