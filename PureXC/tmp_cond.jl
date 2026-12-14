using PureXC
for (file, name) in (("blyp_tests.jl", :BLYPReference), ("per_entry_tests.jl", :PerEntry))
    ex = Meta.parseall(read(joinpath("test", file), String))
    modex = only(filter(e -> Meta.isexpr(e, :macrocall) && e.args[1] == Symbol("@testmodule") && e.args[3] == name, ex.args))
    Core.eval(Main, Expr(:module, true, modex.args[3], modex.args[4]))
end
using .PerEntry: PerEntry
setprecision(BigFloat, 256)
f = m06l_x(BigFloat)
for x in ((3.1622777f0, 8247.849f0, 345.5863f0), ((6.151834f-8, 1.5773933f-9), (3.584041f-17, 2.7099013f-19, 2.0489625f-21), (7.719412f-11, 1.721115f-13)), (0.0063095735f0, 1.3071959f-8, 6.444857f-6), ((0.39905247f0, 1.5962099f0), (0.0013175708f0, 0.008366053f0, 0.053121127f0), (0.010271092f0, 0.103526115f0)))
    bx = map(a -> a isa Tuple ? big.(a) : big(a), x)
    c = PerEntry.raw_condition_in(f, Val(1), bx...)
    println(x, " => e ", Float64.(c.e), " vsigma ", Float64.(c.vsigma), " vrho ", Float64.(c.vrho), " vtau ", Float64.(c.vtau))
end
