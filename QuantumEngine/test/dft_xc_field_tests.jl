# The second derivatives in a homogeneous field of the exchange-correlation potential matrix and of
# the nuclear gradient of the energy, against second differences of `xc_energy_potential!` and `xc_gradient!`
# along the density, which use first derivatives of the functional only.

@testmodule XCFieldCheck begin
    using Test
    using OffsetArrays: OffsetArray
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: run_scf, RestrictedReference, UnrestrictedReference, HartreeFock, DirectJK, SCFOptions
    using QuantumEngine.DFT: build_grid, grid_level_spec, resolve_functional, XCWorkspace, xc_energy_potential!, XCGradientWorkspace,
        xc_gradient!, xc_field_bytes, XCFieldWorkspace, xc_second_potential!, xc_gradient_field!

    const PAIRS = ((1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3))

    # The density matrix `C n Cᵀ` of `nocc` orbitals with occupation `f` and of the virtual ones with `f/20`, with first- and
    # second-order densities `C U Cᵀ` of fixed symmetric matrices `U`. The virtual occupation is
    # larger than any change of it at the steps taken, so the density matrix stays positive
    # definite and no density is negative.
    function field_densities(C, nocc, f, shift)
        nmo = size(C, 2)
        P = C * (f .* [i <= nocc ? 1.0 : 0.05 for i in 1:nmo] .* C')
        change(k) = (U = [0.03 * f * (sin(3i + 5j + 7k + shift) + sin(3j + 5i + 7k + shift)) for i in 1:nmo, j in 1:nmo]; C * U * C')
        return (P .+ P') ./ 2, stack(change, 1:3), stack(change, 4:9)
    end

    # The molecule, its STO-3G basis, its grid of level 0 and the densities, `P`, `P1` and `P2` as one tuple entry per
    # spin. The Hartree–Fock run only supplies realistic orbitals.
    function system(mol)
        bs = build_basis(mol, "sto-3g")
        closed = mol.multiplicity == 1
        ref = closed ? RestrictedReference() : UnrestrictedReference()
        r = run_scf(ref, mol, bs, HartreeFock(DirectJK()); options = SCFOptions(energy_tol = 1.0e-10, max_iterations = 200))
        ds = closed ? (field_densities(r.mo_coefficients[1], r.n_alpha, 2.0, 0),) :
            (field_densities(r.mo_coefficients[1], r.n_alpha, 1.0, 0), field_densities(r.mo_coefficients[2], r.n_beta, 1.0, 2))
        P, P1, P2 = ntuple(i -> map(d -> d[i], ds), 3)
        return (; mol, bs, grid = build_grid(mol, bs, grid_level_spec(0)), P, P1, P2)
    end

    spec(method, T = Float64) = resolve_functional(Val(method), T)

    function with(f, ws)
        try
            return f(ws)
        finally
            close(ws)
        end
    end
    with_field(f, s, method; nspin = length(s.P), nworkers = 1) =
        with(f, XCFieldWorkspace{Float64}(spec(method), s.grid, s.bs, s.mol; nworkers, nspin))

    # `V2` of each spin one after the other along the first axis.
    second_potential(s, method, P = s.P, P1 = s.P1; kw...) = with_field(s, method; nspin = length(P), kw...) do ws
        V2 = map(_ -> fill(NaN, s.bs.nao, s.bs.nao, 6), P)
        xc_second_potential!(V2..., ws, P..., P1...)
        return vcat(V2...)
    end

    # `G` and its two terms.
    gradient_field(s, method, P = s.P, P1 = s.P1, P2 = s.P2; kw...) = with_field(s, method; nspin = length(P), kw...) do ws
        G = zeros(length(s.mol.atoms), 3, 6)
        xc_gradient_field!(G, ws, P..., P1..., P2...)
        return G, copy(ws.gradient)
    end

    # The density matrices of the field `F`: with `second`, up to the second order.
    function at_field(s, F, second)
        return map(s.P, s.P1, s.P2) do P, P1, P2
            Q = P .+ F[1] .* P1[:, :, 1] .+ F[2] .* P1[:, :, 2] .+ F[3] .* P1[:, :, 3]
            second || return Q
            for (q, (i, j)) in enumerate(PAIRS)
                Q .+= (i == j ? 0.5 : 1.0) * F[i] * F[j] .* P2[:, :, q]
            end
            return Q
        end
    end

    # The second derivatives of `f(F)` at 0 for the six pairs along a last axis, and the elementwise bound on their
    # error, from the central second differences
    #     D_h = [f(h e_i + h e_j) − f(h e_i − h e_j) − f(−h e_i + h e_j) + f(−h e_i − h e_j)] / 4h²,
    # whose error is a series in `h²`, so that `FDHessian.fd_reference` (`reference`) extrapolates them and bounds the
    # truncation as it does for first differences. An evaluation rounded by `δ` puts an error of at most `4δ/4h²` on
    # `D_h`, hence `(4/3) δ/h² + (1/3) δ/4h² = 17δ/12h²` on the extrapolate; `fd_reference` adds `3δ'/2h`, so it is
    # given `δ' = 17δ/18h`.
    function second_differences(reference, f, δ, h)
        e(i) = ntuple(k -> k == i ? 1.0 : 0.0, 3)
        rs = map(PAIRS) do (i, j)
            Ds = map((h, 2h, 4h)) do t
                g(a, b) = f(t .* (a .* e(i) .+ b .* e(j)))
                (g(1, 1) .- g(1, -1) .- g(-1, 1) .+ g(-1, -1)) ./ (4 * t^2)
            end
            reference(Ds..., 17δ / (18h), h)
        end
        return stack(first, rs), stack(last, rs)
    end

    # The references of `second_potential` and `gradient_field`. `δ` is the rounding of a sum over the grid
    # points, `npts eps` times the largest value of the quantity (for the gradient, of its two terms).
    potential_reference(reference, s, method; h) = with(XCWorkspace{Float64}(spec(method), s.grid, s.bs)) do ws
        function f(F)
            V = map(_ -> zeros(s.bs.nao, s.bs.nao), s.P)
            xc_energy_potential!(V..., ws, at_field(s, F, false)...)
            return vcat(V...)
        end
        δ = length(s.grid.weights) * eps() * maximum(abs, f((0.0, 0.0, 0.0)))
        return second_differences(reference, f, δ, h)
    end
    gradient_reference(reference, s, method; h) = with(XCGradientWorkspace{Float64}(spec(method), s.grid, s.bs, s.mol)) do ws
        f(F) = xc_gradient!(zeros(length(s.mol.atoms), 3), ws, at_field(s, F, true)...)
        f((0.0, 0.0, 0.0))
        δ = length(s.grid.weights) * eps() * (maximum(abs, ws.xc) + maximum(abs, ws.xc_weight))
        return second_differences(reference, f, δ, h)
    end

    # The same bits from every worker count, the bytes counted, and arguments on offset axes.
    function check_layout(s, method)
        n, N, ns = s.bs.nao, length(s.mol.atoms), length(s.P)
        G0, V0 = first(gradient_field(s, method)), second_potential(s, method)
        for nworkers in 2:min(5, Threads.nthreads())
            @test first(gradient_field(s, method; nworkers)) == G0
            @test second_potential(s, method; nworkers) == V0
        end
        with_field(s, method) do ws
            # The count is that of a meta-GGA, the largest.
            held = Base.summarysize(ws) - Base.summarysize((s.grid, s.bs, s.mol))
            counted = xc_field_bytes(Float64, n, N, s.grid.max_batch; nspin = ns)
            println("xc field $(method): $(counted) bytes counted, $(held) held")
            @test 0.95 * held < counted && (method !== :tpss || counted < 1.1 * held)
            # The gradient is added to `G`, the potential overwrites `V2`; every argument on offset axes.
            off(A::AbstractMatrix) = OffsetArray(A, 2, -3)
            off(A::AbstractArray) = OffsetArray(A, 2, -3, 4)
            GO = off(copy(G0))
            xc_gradient_field!(GO, ws, map(off, s.P)..., map(off, s.P1)..., map(off, s.P2)...)
            @test parent(GO) == G0 .+ G0
            VO = map(_ -> off(fill(NaN, n, n, 6)), s.P)
            xc_second_potential!(VO..., ws, map(off, s.P)..., map(off, s.P1)...)
            @test vcat(map(parent, VO)...) == V0
        end
        return nothing
    end

    # The rounding of the entries of `G`: `npts eps` times the magnitudes of its two terms.
    rounding(s, terms) = length(s.grid.weights) * eps() .* dropdims(sum(abs, terms; dims = 4); dims = 4)
end

@testitem "xc second potential: fd" setup = [Fixtures, FDHessian, XCGradCheck, XCFieldCheck] tags = [:checks] begin
    C = XCFieldCheck
    # Measured max |V2 − R| / bound 6.3e-5 on water and 0.17 on H3 (TPSS).
    for mol in (Fixtures.water(), Fixtures.h3_ts_guess())
        s = C.system(XCGradCheck.skew(mol))
        for method in (:lda, :pbe, :tpss)
            V2 = C.second_potential(s, method)
            R, bound = C.potential_reference(FDHessian.fd_reference, s, method; h = 1.0e-2)
            println("xc second potential $(method), $(length(s.P)) spin: max |V2 − R| = $(maximum(abs, V2 .- R)), max |V2 − R| / bound = $(maximum(abs.(V2 .- R) ./ bound)), max bound = $(maximum(bound)), max |R| = $(maximum(abs, R))")
            @test all(abs.(V2 .- R) .<= bound)
            @test maximum(bound) <= 1.0e-3 * maximum(abs, R)
        end
    end
end

@testitem "xc gradient field: fd" setup = [Fixtures, FDHessian, XCGradCheck, XCFieldCheck] tags = [:checks] begin
    C = XCFieldCheck
    # Measured max |G − R| / bound 1.9e-3 on water and 0.064 on H3 (TPSS).
    for mol in (Fixtures.water(), Fixtures.h3_ts_guess())
        s = C.system(XCGradCheck.skew(mol))
        for method in (:lda, :pbe, :tpss)
            G, terms = C.gradient_field(s, method)
            R, bound = C.gradient_reference(FDHessian.fd_reference, s, method; h = 1.0e-2)
            without = maximum(abs.(terms[:, :, :, 1] .- R) ./ bound)
            total = C.rounding(s, terms)
            println("xc gradient field $(method), $(length(s.P)) spin: max |G − R| = $(maximum(abs, G .- R)), max |G − R| / bound = $(maximum(abs.(G .- R) ./ bound)), max bound = $(maximum(bound)), max |R| = $(maximum(abs, R)); without the Becke term $(without) bounds; max |Σ_A G| = $(maximum(abs, sum(G; dims = 1)))")
            @test all(abs.(G .- R) .<= bound)
            @test maximum(bound) <= 1.0e-3 * maximum(abs, R)
            # The sum over the atoms vanishes.
            @test all(abs.(sum(G; dims = 1)) .<= sum(total; dims = 1))
            # Without the Becke term the result is not that derivative; measured at least 3.3e5 bounds.
            @test without > 1.0e4
        end
    end
end

@testitem "xc gradient field: terms" setup = [Fixtures, XCGradCheck, XCFieldCheck] tags = [:checks] begin
    using QuantumEngine.DFT: XCSecondWorkspace, xc_potential_gradient!
    C = XCFieldCheck
    s = C.system(XCGradCheck.skew(Fixtures.h3_ts_guess()))
    w = C.system(XCGradCheck.skew(Fixtures.water()))
    for method in (:lda, :pbe, :tpss)
        # The part linear in the second-order densities is the gradient of the potential traced with them.
        for x in (s, w)
            G, terms = C.gradient_field(x, method, x.P, map(zero, x.P1), x.P2)
            R = zero(G)
            C.with(XCSecondWorkspace{Float64}(C.spec(method), x.grid, x.bs, x.mol; nmax = 2)) do ws
                for q in 1:6
                    xc_potential_gradient!(view(R, :, :, q), ws, x.P..., map(P2 -> P2[:, :, q], x.P2)...)
                end
            end
            bound = C.rounding(x, terms)
            println("xc gradient field $(method), $(length(x.P)) spin: linear part, max |G − R| / bound = $(maximum(abs.(G .- R) ./ bound)), max |R| = $(maximum(abs, R))")
            @test all(abs.(G .- R) .<= bound)
        end
        # A closed shell through the spin form.
        half(A) = (A[1] ./ 2, A[1] ./ 2)
        G, terms = C.gradient_field(w, method)
        Gs, _ = C.gradient_field(w, method, half(w.P), half(w.P1), half(w.P2))
        V, Vs = C.second_potential(w, method), C.second_potential(w, method, half(w.P), half(w.P1))
        bound = C.rounding(w, terms)
        vbound = length(w.grid.weights) * eps() * maximum(abs, V)
        println("xc gradient field $(method), closed shell as spins: max |Gs − G| / bound = $(maximum(abs.(Gs .- G) ./ bound)), max |V2s − V2| / bound = $(maximum(abs, Vs .- vcat(V, V)) / vbound)")
        @test all(abs.(Gs .- G) .<= bound)
        @test maximum(abs, Vs .- vcat(V, V)) <= vbound
    end
end

@testitem "xc field: workers, axes and errors" setup = [Fixtures, XCGradCheck, XCFieldCheck] begin
    using QuantumEngine.DFT: XCFieldWorkspace, xc_second_potential!, xc_gradient_field!
    C = XCFieldCheck
    # The closed-shell methods and a GGA run in "raman: ks h2", and both with TPSS below.
    C.check_layout(C.system(XCGradCheck.skew(Fixtures.h3_ts_guess())), :lda)
    s = C.system(XCGradCheck.skew(Fixtures.water()))
    P, P1, P2 = only(s.P), only(s.P1), only(s.P2)
    n = s.bs.nao
    C.with_field(s, :lda) do ws
        G, V2 = zeros(3, 3, 6), zeros(n, n, 6)
        @test_throws "dft: G must be 3 × 3 × 6, got 3 × 3 × 5" xc_gradient_field!(zeros(3, 3, 5), ws, P, P1, P2)
        @test_throws "dft: the density matrix must be $n × $n, got 2 × 2" xc_gradient_field!(G, ws, zeros(2, 2), P1, P2)
        @test_throws "dft: the first-order densities must be $n × $n × 3, got $n × $n × 6" xc_gradient_field!(G, ws, P, P2, P2)
        @test_throws "dft: the second-order densities must be $n × $n × 6, got $n × $n × 3" xc_gradient_field!(G, ws, P, P1, P1)
        @test_throws "dft: V2 must be $n × $n × 6, got $n × $n × 3" xc_second_potential!(copy(P1), ws, P, P1)
        @test_throws "nspin = 2" xc_gradient_field!(G, ws, P, P, P1, P1, P2, P2)
        @test_throws "nspin = 2" xc_second_potential!(V2, copy(V2), ws, P, P, P1, P1)
    end
    @test_throws "dft: nspin must be 1 or 2, got 3" XCFieldWorkspace(C.spec(:lda), s.grid, s.bs, s.mol; nspin = 3)
    @test_throws "dft: nworkers must be at least 1, got 0" XCFieldWorkspace(C.spec(:lda), s.grid, s.bs, s.mol; nworkers = 0)
    @test_throws "support the families lda, gga and mgga, not" XCFieldWorkspace(C.spec(:rhf), s.grid, s.bs, s.mol)
end

@testitem "xc field: workers and axes, tpss" setup = [Fixtures, XCGradCheck, XCFieldCheck] tags = [:checks] begin
    C = XCFieldCheck
    C.check_layout(C.system(XCGradCheck.skew(Fixtures.water())), :tpss)
    C.check_layout(C.system(XCGradCheck.skew(Fixtures.h3_ts_guess())), :tpss)
end

@testitem "xc field: float32" setup = [Fixtures, XCGradCheck, XCFieldCheck] tags = [:checks] begin
    using QuantumEngine: build_basis
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.DFT: build_grid, grid_level_spec, XCFieldWorkspace, xc_second_potential!, xc_gradient_field!
    C = XCFieldCheck
    s = C.system(XCGradCheck.skew(Fixtures.water()))
    mol32 = Molecule([Atom(a.symbol, Float32.(a.position)) for a in s.mol.atoms])
    bs32 = build_basis(mol32, "sto-3g", Float32)
    grid32 = build_grid(mol32, bs32, grid_level_spec(0), Float32)
    f32(A) = Float32.(only(A))
    # Class (c): measured at most 1.4e-6 (gradient) and 4.7e-7 (potential) of the largest entry.
    for method in (:pbe, :b3lyp, :tpss)
        G, V2 = first(C.gradient_field(s, method)), C.second_potential(s, method)
        G32, V32 = zeros(Float32, 3, 3, 6), zeros(Float32, size(V2))
        C.with(XCFieldWorkspace{Float32}(C.spec(method, Float32), grid32, bs32, mol32)) do ws
            xc_gradient_field!(G32, ws, f32(s.P), f32(s.P1), f32(s.P2))
            xc_second_potential!(V32, ws, f32(s.P), f32(s.P1))
        end
        dG, dV = maximum(abs, G32 .- G) / maximum(abs, G), maximum(abs, V32 .- V2) / maximum(abs, V2)
        println("xc field float32 $(method): max |ΔG| / max |G| = $(dG), max |ΔV2| / max |V2| = $(dV)")
        @test dG <= 2.0e-5
        @test dV <= 6.0e-6
    end
end
