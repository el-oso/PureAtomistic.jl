# Writes this host's section of `PureXC/test/codeshape_budget.toml` (`CodeShape.write_budget()` of
# `codeshape_tests.jl`) from the current counts of every speed-bench cell. Not run by the test suite.
#
#     julia --project=PureXC/test PureXC/test/scans/codeshape_write_budget.jl
using PureXC

const TESTS = joinpath(dirname(@__DIR__), "codeshape_tests.jl")
const SOURCE = replace(read(TESTS, String), "@__DIR__" => repr(dirname(TESTS)))
const MODULE_EXPR = only(
    filter(Meta.parseall(SOURCE).args) do e
        Meta.isexpr(e, :macrocall) && e.args[1] === Symbol("@testmodule") && e.args[3] === :CodeShape
    end
)
const CodeShape = Core.eval(Main, Expr(:module, true, :CodeShape, MODULE_EXPR.args[4]))
println(CodeShape.host_key(), ": wrote ", CodeShape.write_budget())
