# The level shift, the damping and the stabilizer of `SCF`: converged answers unchanged by the level
# shift and by damping, the spectrum of a shifted Fock matrix for a total and a spin density, the
# order in which the shifts add, the damped mix, the stabilizer's triggers on constructed energy
# sequences, the errors, and allocation.

# Class (c): 20 times the measured difference of the converged energies, 9.9e-14 Ha (29 iterations
# with the shift against 18 without). The returned orbital energies against LAPACK's generalized
# eigenvalues of (F, S), the returned (unshifted) Fock matrix: class (b), 2 n eps ‖F‖_F / λ_min(S),
# the backward error of each solver scaled by ‖S^{-1}‖ (as in "rhf: invariants"; measured 2.5e-14).
@testitem "level shift: answer unchanged" setup = [Fixtures, RHFRef] begin
    using QuantumEngine.SCF: SCFOptions
    using QuantumEngine.Integrals: overlap
    using LinearAlgebra: Symmetric, eigvals, eigmin, norm
    mol = Fixtures.water()
    r0 = rhf(mol, "6-31g")
    r = rhf(mol, "6-31g"; options = SCFOptions(energy_tol = 1.0e-10, level_shift = 0.3))
    println("level shift: water 6-31g, $(r.iterations) iterations against $(r0.iterations), ΔE = $(r.energy - r0.energy)")
    @test abs(r.energy - r0.energy) <= 2.0e-12
    S = overlap(build_basis(mol, "6-31g"))
    F, ε = r.fock[1], r.mo_energies[1]
    n, u = size(F, 1), eps(Float64)
    @test maximum(abs, ε - eigvals(Symmetric(F), Symmetric(S))) <= 2n * u * norm(F) / eigmin(Symmetric(S))
end

# At the converged water/6-31G density P, rebuilt from the orbitals of the returned F, the shifted
# Fock matrix has the orbitals of F with energies moved by −s (occupied) and +s (virtual) for the
# total density, and by 0 and +s for a spin density P/2 (one channel of an unrestricted reference,
# whose two channels are equal here). Class (b): each Roothaan solve has eigenvalue error at most
# n eps ‖XᵀF′X‖_F ≤ n eps (‖F‖_F + 3s ‖Shalf‖²) / λ_min(S) (‖I − Shalf P Shalf‖ ≤ 3), counted twice;
# the orbitals behind P are orthonormal within n eps κ(S), which moves Shalf P Shalf from the
# projector by 2 n eps κ and the energies by s times that, counted twice. Measured: 3.6e-15
# (total), 1.1e-14 (spin); the bound is 2.4e-12.
@testitem "level shift: spectrum" setup = [Fixtures, RHFRef] begin
    using QuantumEngine.SCF: SCFState, resume_scf, RestrictedReference, HartreeFock, DirectJK, EigenWorkspace,
        level_shift!, roothaan!
    using LinearAlgebra: Symmetric, eigmin, cond, norm, opnorm
    mol = Fixtures.water()
    st = SCFState(RestrictedReference(), mol, build_basis(mol, "6-31g"), HartreeFock(DirectJK()); options = OPTIONS)
    r = resume_scf(st)
    close(st)
    F, P, ε = r.fock[1], r.density[1], r.mo_energies[1]
    n, nocc, s, u = size(F, 1), 5, 0.3, eps(Float64)
    ws = EigenWorkspace{Float64}(n)
    bound = 2n * u * (norm(F) + 3s * opnorm(st.Shalf)^2) / eigmin(Symmetric(st.S)) + 4s * n * u * cond(st.S)
    C, e = zeros(n, n), zeros(n)
    for (Pσ, occ_shift, label) in ((P, -s, "total"), (P / 2, 0.0, "spin"))
        Fs = copy(F)
        @test level_shift!(Fs, st.Shalf, Pσ, s, ws) === Fs
        roothaan!(C, e, Fs, st.X, ws)
        expected = sort([k <= nocc ? ε[k] + occ_shift : ε[k] + s for k in 1:n])
        println("level shift: spectrum ($(label) density), max error $(maximum(abs, e - expected)), bound $(bound)")
        @test maximum(abs, e - expected) <= bound
    end
end

# `_total_shift` adds the configured shift, the oscillation shift and the stabilizer's, in that order.
@testitem "level shift: shifts add" begin
    using QuantumEngine.SCF: SCFOptions, Stabilizer, _total_shift, _oscillating
    stab = Stabilizer{Float64}()
    stab.shift = 0.1
    @test _total_shift(SCFOptions(level_shift = 0.3), stab, false) == 0.3 + 0.0 + 0.1
    @test _total_shift(SCFOptions(), stab, true) == 0.0 + 0.2 + 0.1
    @test _total_shift(SCFOptions(), Stabilizer{Float64}(), false) == 0.0
    @test _total_shift(SCFOptions{Float32}(level_shift = 0.5f0), Stabilizer{Float32}(), true) === 0.5f0 + 0.2f0
    # The oscillation: at least 8 sign flips and |ΔE| above 0.1 Ha.
    stab.sign_flips = 8
    @test _oscillating(stab, -0.2) && !_oscillating(stab, 0.1)
    stab.sign_flips = 7
    @test !_oscillating(stab, 0.2)
end

# The damped mix, and converged energies with damping 0.5 and without. Class (c): 20 times the
# measured difference, 1.4e-14 Ha (30 iterations against 18), rounded up to 3e-13.
@testitem "damping: mix" setup = [Fixtures, RHFRef] begin
    using QuantumEngine.SCF: SCFOptions, Stabilizer, DIIS, mix!, stabilize!, _total_damping
    F, Fp0, H = [1.0 2.0; 3.0 4.0], [0.5 -1.0; 0.25 8.0], [9.0 9.0; 9.0 9.0]
    bad_return = Tuple[]
    bad_mix = Tuple[]
    for iter in (0, 1, 5), (attempted, used) in ((false, false), (true, false), (true, true))
        Fp = copy(Fp0)
        mix!(Fp, F, H, iter, attempted, used, 0.5) === Fp || push!(bad_return, (iter, attempted, used))
        Fp == 0.5 .* F .+ 0.5 .* Fp0 || push!(bad_mix, (iter, attempted, used))
    end
    @test isempty(bad_return)
    @test isempty(bad_mix)
    Fp = copy(Fp0)
    mix!(Fp, F, H, 4, false, false, 0.25)
    @test Fp == 0.75 .* F .+ 0.25 .* Fp0
    # Without damping the oracle's schedule, as without the argument.
    Fp, Fq = copy(Fp0), copy(Fp0)
    @test mix!(Fp, F, H, 4, false, false, 0.0) == mix!(Fq, F, H, 4, false, false)
    @test_throws "scf: mix! needs a damping in [0, 1), got 1.0" mix!(copy(Fp0), F, H, 4, false, false, 1.0)
    @test_throws "scf: mix! needs a damping in [0, 1), got -0.5" mix!(copy(Fp0), F, H, 4, false, false, -0.5)
    # The damping in effect: the configured one until the stabilizer adds some, then the sum capped
    # at 0.9.
    stab = Stabilizer{Float64}()
    @test _total_damping(SCFOptions(damping = 0.3), stab) == 0.3
    stab.damping = 0.15
    @test _total_damping(SCFOptions(damping = 0.3), stab) == 0.3 + 0.15
    stab.damping = 0.9
    @test _total_damping(SCFOptions(damping = 0.3), stab) == 0.9
    @test _total_damping(SCFOptions(damping = 0.95), stab) == 0.9
    # A configured damping above 0.9 is honored while the stabilizer has added nothing, and the first
    # trigger lowers it to min(0.95 + 0.15, 0.9).
    o95 = SCFOptions(damping = 0.95)
    stab = Stabilizer{Float64}()
    @test _total_damping(o95, stab) == 0.95
    stabilize!(stab, (DIIS{Float64}(2, 8),), -70.0, -76.0, 6, o95)
    @test stab.jumps == 1 && stab.damping == 0.15
    @test _total_damping(o95, stab) == min(0.95 + 0.15, 0.9) == 0.9
    mol = Fixtures.water()
    r0 = rhf(mol, "6-31g")
    r = rhf(mol, "6-31g"; options = SCFOptions(energy_tol = 1.0e-10, damping = 0.5))
    println("damping: water 6-31g, $(r.iterations) iterations against $(r0.iterations), ΔE = $(r.energy - r0.energy)")
    @test abs(r.energy - r0.energy) <= 3.0e-13
end

# The stabilizer on constructed energy sequences, without an SCF run.
@testitem "stabilizer: triggers" begin
    using QuantumEngine.SCF: SCFOptions, Stabilizer, DIIS, stabilize!, _count_sign_flip!
    filled(n) = (
        d = DIIS{Float64}(7, 8); for k in 1:n
            push!(d, fill(Float64(k), 7, 7), fill(1.0, 7, 7))
        end; d
    )
    # Each energy of `Es` at iterations 0, 1, … as `scf_step!` takes it: the sign-flip count, then
    # `stabilize!`.
    function run!(stab, diis, Es, o)
        for (iter, E) in enumerate(Es)
            i = iter - 1
            Eold = i == 0 ? 0.0 : Es[iter - 1]
            _count_sign_flip!(stab, i, i == 0 ? 0.0 : E - Eold)
            stabilize!(stab, diis, E, Eold, i, o)
        end
        return stab
    end
    o = SCFOptions()
    # A relative jump above 0.01 after iteration 5: the newest 6 pairs kept, damping +0.15, no shift
    # (one jump, no oscillation).
    d = filled(8)
    @test length(d) == 8
    stab = run!(Stabilizer{Float64}(), (d,), [-76.0, -76.5, -76.6, -76.61, -76.611, -76.612, -75.0], o)
    @test length(d) == 6
    @test (stab.jumps, stab.oscillations, stab.damping, stab.shift, stab.sign_flips) == (1, 0, 0.15, 0.0, 0)
    # The same jump at iteration 5 does not trigger.
    d = filled(8)
    stab = run!(Stabilizer{Float64}(), (d,), [-76.0, -76.5, -76.6, -76.61, -76.611, -75.0], o)
    @test length(d) == 8 && stab.jumps == 0 && stab.damping == 0.0
    # Without DIIS a jump does not trigger.
    d = filled(8)
    stab = run!(Stabilizer{Float64}(), (d,), [-76.0, -76.5, -76.6, -76.61, -76.611, -76.612, -75.0], SCFOptions(diis = :none))
    @test length(d) == 8 && stab.jumps == 0
    # Alternating energy changes: 4 sign flips at iteration 6 (more than 3), so both DIIS keep their
    # newest 4 pairs; an oscillation also adds 0.1 Ha of level shift.
    d1, d2 = filled(8), filled(8)
    Es = [-76.0, -76.5, -76.6, -76.59, -76.6, -76.59, -76.6]
    stab = run!(Stabilizer{Float64}(), (d1, d2), Es, o)
    @test length(d1) == 4 && length(d2) == 4
    @test (stab.jumps, stab.oscillations, stab.damping, stab.shift, stab.sign_flips) == (1, 1, 0.15, 0.1, 0)
    # 2 or 3 sign flips at the trigger keep 6.
    d = filled(8)
    stab = Stabilizer{Float64}()
    stab.sign_flips = 2
    stabilize!(stab, (d,), -76.0, -76.0, 6, o)
    @test length(d) == 6 && stab.oscillations == 1 && stab.sign_flips == 0
    # Fewer than 2 sign flips do not trigger.
    stab = Stabilizer{Float64}()
    stab.sign_flips = 1
    stabilize!(stab, (d,), -76.0, -76.0, 6, o)
    @test stab.jumps == 0
    # Repeated jumps: the shift starts with the third, under `robust` with the first; the caps hold.
    stab = Stabilizer{Float64}()
    for k in 1:2
        stabilize!(stab, (filled(8),), -70.0, -76.0, 6, o)
    end
    @test stab.shift == 0.0 && stab.damping == 0.15 + 0.15
    stabilize!(stab, (filled(8),), -70.0, -76.0, 6, o)
    @test stab.shift == 0.1
    for k in 1:30
        stabilize!(stab, (filled(8),), -70.0, -76.0, 6, o)
    end
    @test stab.damping == 0.9 && stab.shift == 2.0 && stab.jumps == 33
    stab = Stabilizer{Float64}()
    stabilize!(stab, (filled(8),), -70.0, -76.0, 6, SCFOptions(robust = true))
    @test stab.shift == 0.1
    # The jump threshold is min(diis_reset_threshold, 0.01): a relative jump of 0.005 triggers at 0.001
    # and not at the default 0.1. A previous energy at or below 1e-10 Ha in magnitude never does.
    E_old = -76.0
    E = E_old + 0.005 * abs(E_old)
    stab = stabilize!(Stabilizer{Float64}(), (filled(8),), E, E_old, 6, o)
    @test stab.jumps == 0
    stab = stabilize!(Stabilizer{Float64}(), (filled(8),), E, E_old, 6, SCFOptions(diis_reset_threshold = 0.001))
    @test stab.jumps == 1
    stab = stabilize!(Stabilizer{Float64}(), (filled(8),), 1.0, 1.0e-10, 6, o)
    @test stab.jumps == 0
    # Float32.
    s32 = stabilize!(Stabilizer{Float32}(), (DIIS{Float32}(7, 8),), -70.0f0, -76.0f0, 6, SCFOptions{Float32}())
    @test s32.damping === 0.15f0 && s32.jumps == 1
end

@testitem "level shift: errors" begin
    using QuantumEngine.SCF: EigenWorkspace, level_shift!
    using QuantumEngine: NumericalError
    using OffsetArrays: OffsetArray
    using LinearAlgebra: I
    n = 3
    ws = EigenWorkspace{Float64}(n)
    F, Sh, P = zeros(n, n), Matrix(1.0I, n, n), zeros(n, n)
    @test_throws "scf: level_shift! needs F of size (3, 3), got (2, 3)" level_shift!(zeros(2, 3), Sh, P, 0.1, ws)
    @test_throws "scf: level_shift! needs Shalf of size (3, 3), got (3, 2)" level_shift!(F, zeros(3, 2), P, 0.1, ws)
    @test_throws "scf: level_shift! needs P of size (3, 3), got (4, 4)" level_shift!(F, Sh, zeros(4, 4), 0.1, ws)
    msg = "scf: level_shift! needs F, Shalf and P that do not share memory with ws.A, ws.B or ws.V"
    @test_throws msg level_shift!(ws.A, Sh, P, 0.1, ws)
    @test_throws msg level_shift!(F, ws.B, P, 0.1, ws)
    @test_throws msg level_shift!(F, Sh, ws.V, 0.1, ws)
    @test_throws NumericalError level_shift!(F, Sh, fill(NaN, n, n), 0.1, ws)
    @test_throws "numerical: level_shift! needs a finite Shalf and P" level_shift!(F, Sh, fill(Inf, n, n), 0.1, ws)
    # A non-finite shift or F throws before F is written.
    @test_throws "numerical: level_shift! needs a finite shift, got NaN" level_shift!(F, Sh, P, NaN, ws)
    @test_throws "numerical: level_shift! needs a finite shift, got Inf" level_shift!(F, Sh, P, Inf, ws)
    Fbad = zeros(n, n)
    Fbad[2, 3] = NaN
    @test_throws "numerical: level_shift! needs a finite F" level_shift!(Fbad, Sh, P, 0.1, ws)
    @test isequal(Fbad, [i == 2 && j == 3 ? NaN : 0.0 for i in 1:n, j in 1:n])
    @test F == zeros(n, n)
    # With Shalf = I and P = 0 the shift adds s I; an OffsetArray and a view give `==` results.
    @test level_shift!(F, Sh, P, 0.25, ws) == 0.25 * Matrix(1.0I, n, n)
    Fo = OffsetArray(zeros(n, n), -1, 2)
    level_shift!(Fo, OffsetArray(Sh, 4, 4), view(P, :, :), 0.25, ws)
    @test parent(Fo) == F
    w0 = EigenWorkspace{Float64}(0)
    E = zeros(0, 0)
    @test level_shift!(E, E, E, 0.1, w0) === E
end

@testitem "stabilize: allocation-free" tags = [:checks] setup = [Fixtures, RHFRef] begin
    using QuantumEngine.SCF: SCFState, SCFOptions, RestrictedReference, HartreeFock, DirectJK, Stabilizer, DIIS,
        EigenWorkspace, scf_step!, mix!, level_shift!, stabilize!, IterationRecord
    using StrictModeTest
    n = 7
    ws = EigenWorkspace{Float64}(n)
    F, Sh, P, H = rand(n, n), rand(n, n), rand(n, n), rand(n, n)
    # @test_noalloc throws a StrictViolation unless AllocCheck proves the call allocation-free.
    @test (@test_noalloc level_shift!(F, Sh, P, 0.2, ws)) === F
    @test (@test_noalloc mix!(F, Sh, H, 4, false, false, 0.5)) === F
    stab, o = Stabilizer{Float64}(), SCFOptions()
    diis = (DIIS{Float64}(n, 8), DIIS{Float64}(n, 8))
    @test (@test_noalloc stabilize!(stab, diis, -70.0, -76.0, 6, o)) === stab
    # A step with the level shift applied.
    mol = Fixtures.water()
    st = SCFState(RestrictedReference(), mol, build_basis(mol, "sto-3g"), HartreeFock(DirectJK()); options = SCFOptions(energy_tol = 1.0e-10, level_shift = 0.3, damping = 0.2))
    scf_step!(st)
    scf_step!(st)
    @test (@test_noalloc scf_step!(st)) isa IterationRecord{Float64}
    close(st)
end
