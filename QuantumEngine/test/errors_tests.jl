@testitem "error messages carry their prefix" begin
    using QuantumEngine
    @test_throws "input: a.inp:3: unknown keyword `foo`" throw(InputError("a.inp", 3, "unknown keyword `foo`"))
    @test_throws "input: a.inp:4: x = 2" throw(InputError("a.inp", 4, "x = $(1 + 1)"))
    @test InputError("a.inp", 3, "m").msg isa String
    @test_throws "input: a.json: scf.max_iter: expected an integer" throw(InputError("a.json", 0, "scf.max_iter: expected an integer"))
    @test_throws "basis: no shells for Xe" throw(BasisError("no shells for Xe"))
    @test_throws "scf: not converged after 50 iterations" throw(SCFNotConverged("not converged after 50 iterations"))
    @test_throws "optimization: " throw(OptimizationFailed("x"))
    @test_throws "not implemented (09-post-hf §CCSD): x" throw(NotImplemented("09-post-hf §CCSD", "x"))
    @test_throws "numerical: " throw(NumericalError("x"))
    @test sprint(showerror, QuantumEngine.Errors.JSONSyntaxError(14, "expected a string key")) == "json: invalid JSON at byte position 14: expected a string key"
    @test all(T -> T <: QuantumEngineError, (InputError, BasisError, SCFNotConverged, OptimizationFailed, NotImplemented, FunctionalUnavailable, NumericalError))
end

@testitem "errors: FunctionalUnavailable" begin
    using QuantumEngine
    e = FunctionalUnavailable(:scan, ["a", "b"], "step 05 Task 9")
    @test sprint(showerror, e) == "dft: method scan needs a, b (step 05 Task 9)"
    @test_throws "dft: method m needs a (B1)" throw(FunctionalUnavailable(:m, ["a"], "B1"))
    @test FunctionalUnavailable(:m, ["a"], SubString("B1x", 1, 2)).steps === "B1"
end

@testitem "NotImplemented is not TypeContracts' trait" begin
    using QuantumEngine, TypeContracts
    @test QuantumEngine.NotImplemented !== TypeContracts.NotImplemented
end

@testitem "InputWarning shows as the InputError of its source, line and message" begin
    using QuantumEngine
    @test sprint(show, InputWarning("a.inp", 3, :unknown_keyword, "unknown keyword `foo`")) == "input: a.inp:3: unknown keyword `foo`"
    @test sprint(show, InputWarning("a.json", 0, :ignored_key, "x = $(1 + 1)")) == "input: a.json: x = 2"
    @test InputWarning("a.inp", 3, :c, "m").msg isa String
end

@testitem "messages are stored as given" begin
    using QuantumEngine
    sub = SubString("abc", 2, 3)
    t, c = "t", 'c'
    m = "s $(t) $(:sym) $(c) $(true) $(3) $(2.5) $(sub)"
    @test sprint(showerror, BasisError(m)) == "basis: s t sym c true 3 2.5 bc"
    @test NumericalError(lazy"x $(1)").msg == "x 1"
    @test BasisError(sub).msg == "bc"
    @test sprint(showerror, BasisError("x $(1 // 2)")) == "basis: x 1//2"
end

@testitem "@msg builds the text of ordinary interpolation" begin
    using QuantumEngine.Errors: @msg
    sub = SubString("abc", 2, 3)
    t, c = "t", 'c'
    m = @msg("s $(t) $(:sym) $(c) $(true) $(false) $(3) $(2.5) $(sub)!")
    @test m isa String
    @test m == "s $(t) $(:sym) $(c) $(true) $(false) $(3) $(2.5) $(sub)!"
    @test @msg("plain") == "plain"
    @test string(1, @msg("a $(1)"), 2) == "1a 12"
    @test_throws MethodError @msg("x $(1 // 2)")
    @test @msg("x $(Int32(7)) $(UInt8(3))") == "x 7 3"
end

@testitem "errors: SCFCancelled" begin
    using QuantumEngine
    @test sprint(showerror, SCFCancelled("x")) == "scf: x"
    @test SCFCancelled <: QuantumEngineError
    @test SCFCancelled(SubString("ab", 1, 1)).msg === "a"
end

# Predicates for tests that check many error cases in one assertion: `raises(pattern, f)` is what
# `@test_throws pattern f()` decides, so the cases that fail to throw can be collected and named.
@testmodule Throws begin
    """The exception `f()` throws, or `nothing` if it returns."""
    function thrown(f)
        try
            f()
        catch err
            return err
        end
        return nothing
    end

    """Whether `f()` throws an exception whose `showerror` text contains (or matches) `pattern`."""
    function raises(pattern::Union{AbstractString, Regex}, f)
        err = thrown(f)
        return !isnothing(err) && occursin(pattern, sprint(showerror, err))
    end

    """Whether `f()` throws an instance of the exception type `T`."""
    function raises(T::Type, f)
        err = thrown(f)
        return !isnothing(err) && err isa T
    end
end
