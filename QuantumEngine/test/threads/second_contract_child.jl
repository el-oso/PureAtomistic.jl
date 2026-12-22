# The checks of "eri hessian contract: threads equal serial", run as a script with
# `JULIA_NUM_THREADS=4` because every worker of a threaded workspace needs a thread of its own. It
# prints `FAIL <check>` for each check that fails and `DONE eri hessian threads` at its end.
module SecondContractChild

using StrictMode: @strict_policy
using QuantumEngine
using QuantumEngine.Integrals: MDEngine, ERIHessianWorkspace, eri_hessian_contract!
using QuantumEngine.Units: ANGSTROM_TO_BOHR
using Random: MersenneTwister

const FAILS = String[]
check(ok::Bool, what::String) = (ok || push!(FAILS, "FAIL $what"); nothing)

water() = Molecule(
    [
        Atom("O", [0.0, 0.0, 0.1173] .* ANGSTROM_TO_BOHR),
        Atom("H", [0.0, 0.7572, -0.4692] .* ANGSTROM_TO_BOHR),
        Atom("H", [0.0, -0.7572, -0.4692] .* ANGSTROM_TO_BOHR),
    ]
)

symmetric_random(rng, n) = (A = 2 .* rand(rng, n, n) .- 1; (A .+ A') ./ 2)

function compare(serial, ws, eng, Ps, exx, w)
    H0 = eri_hessian_contract!(zeros(9, 9), serial, eng, Ps; exx)
    H = eri_hessian_contract!(zeros(9, 9), ws, eng, Ps; exx)
    check(all(isapprox.(H, H0; rtol = 8eps())), "$w workers, $(length(Ps)) densities: serial result to 8 eps")
    check(ws.nschwarz == serial.nschwarz && ws.ndensity == serial.ndensity, "$w workers: screen counts")
    eri_hessian_contract!(H, ws, eng, Ps; exx)
    later = @allocated eri_hessian_contract!(H, ws, eng, Ps; exx)
    check(iszero(later), "$w workers: $later bytes")
    return nothing
end

function main()
    bs = build_basis(water(), "6-31g")
    eng = MDEngine(bs)
    n = bs.nao
    rng = MersenneTwister(17)
    P1, P2 = symmetric_random(rng, n), symmetric_random(rng, n)
    serial = ERIHessianWorkspace(eng)
    for w in (2, 3, 4)
        ws = ERIHessianWorkspace(eng; nworkers = w)
        compare(serial, ws, eng, (P1,), 0.25, w)
        compare(serial, ws, eng, (P1, P2), 1.0, w)
        close(ws)
    end
    return println("DONE eri hessian threads")
end

# The policy checks the helpers above.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

try
    main()
catch e
    push!(FAILS, "FAIL " * replace(sprint(showerror, e, catch_backtrace()), '\n' => " | "))
end
foreach(println, FAILS)
flush(stdout)

end
