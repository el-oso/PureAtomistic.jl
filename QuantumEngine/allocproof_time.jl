module AllocProofTime
using StrictMode: @strict_policy
using QuantumEngine, Test, StrictModeTest
using QuantumEngine.Integrals: MDEngine, ERIHessianWorkspace, eri_hessian_contract!, RIContext, RIHessianWorkspace,
    ri_hessian_contract!, HessianWorkspace, one_electron_hessian_contract!, nuclear_repulsion_hessian!,
    ERIGradientWorkspace, eri_gradient_contract!
using QuantumEngine.Units: ANGSTROM_TO_BOHR

water() = Molecule([Atom("O", [0.0, 0.0, 0.1173] .* ANGSTROM_TO_BOHR), Atom("H", [0.0, 0.7572, -0.4692] .* ANGSTROM_TO_BOHR), Atom("H", [0.0, -0.7572, -0.4692] .* ANGSTROM_TO_BOHR)])
say(s, t) = (println(s, ": ", round(t; digits = 1), " s"); flush(stdout))

function main()
    mol = water()
    bs = build_basis(mol, "sto-3g")
    n = bs.nao
    H = zeros(9, 9)
    G = zeros(3, 3)
    P = fill(0.01, n, n)
    X = fill(0.1, n, 2)
    eng = MDEngine(bs)
    ews = ERIHessianWorkspace(eng)
    geng = MDEngine(bs; deriv_order = 1)
    gws = ERIGradientWorkspace(geng)
    eri_hessian_contract!(H, ews, eng, (P,); exx = 1)
    eri_hessian_contract!(H, ews, eng, (P, P); exx = 1)
    eri_gradient_contract!(G, gws, geng, (P,); exx = 1)
    @testset "t" begin
        say("gradient N=1 proof", @elapsed @test_noalloc eri_gradient_contract!(G, gws, geng, (P,); exx = 1))
        say("hessian N=1 proof", @elapsed @test_noalloc eri_hessian_contract!(H, ews, eng, (P,); exx = 1))
        say("hessian N=1 proof again", @elapsed @test_noalloc eri_hessian_contract!(H, ews, eng, (P,); exx = 1))
        say("hessian N=2 proof", @elapsed @test_noalloc eri_hessian_contract!(H, ews, eng, (P, P); exx = 1))
        ctx = RIContext(bs, build_basis(mol, "def2-universal-jkfit"; paths = vcat(QuantumEngine.Basis.basis_search_paths(), [joinpath(pkgdir(QuantumEngine), "test", "oracle", "basis")])))
        rws = RIHessianWorkspace(ctx, 2)
        ri_hessian_contract!(H, ctx, rws, (X,); exx = 1)
        say("ri N=1 proof", @elapsed @test_noalloc ri_hessian_contract!(H, ctx, rws, (X,); exx = 1))
        say("ri N=2 proof", @elapsed @test_noalloc ri_hessian_contract!(H, ctx, rws, (X, X); exx = 1))
        hw = HessianWorkspace(bs)
        say("one-electron proof", @elapsed @test_noalloc one_electron_hessian_contract!(H, hw, bs, mol, P, P))
        say("nuclear proof", @elapsed @test_noalloc nuclear_repulsion_hessian!(H, mol))
    end
    return nothing
end

main()

@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"
end
