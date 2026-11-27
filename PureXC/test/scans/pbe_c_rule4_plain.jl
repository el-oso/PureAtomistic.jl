# The measurement behind the bound of the rule-4 split-form points of "PBE forms against the plain
# spec formulas" (test/pbe_tests.jl): the largest error of `rule4_plain_errors` of PBEReference,
# every entry of polarized pbe_c at order 3 against the plain formulas, with the plain formulas
# evaluated at 512 bits (as the test does) and at 1024 bits. Not run by the test suite.
#
#     julia --project=PureXC/test PureXC/test/scans/pbe_c_rule4_plain.jl

using PureXC, PureTaylor, Printf

let ex = Meta.parseall(read(joinpath(dirname(@__DIR__), "pbe_tests.jl"), String))
    modex = only(filter(e -> Meta.isexpr(e, :macrocall) && e.args[1] == Symbol("@testmodule") && e.args[3] == :PBEReference, ex.args))
    Core.eval(Main, Expr(:module, true, modex.args[3], modex.args[4]))
end

for bits in (512, 1024)
    res = PBEReference.rule4_plain_errors(bits)
    for split in (true, false)
        errs = [e for (e, s) in res if s == split]
        @printf("plain formulas at %4d bits, split form %-5s: %d points, largest error %.4g eps(256-bit BigFloat)\n", bits, split, length(errs), maximum(errs))
    end
end
