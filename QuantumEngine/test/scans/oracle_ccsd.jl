# Finds the wrong terms of the oracle's CCSD (docs/src/parity.md). As written, this copy of its update follows the energies of the capture
# `water_ccsd_1e10` through all 13 iterations within 1.5e-9 Ha; with every correction it converges to `ccsd`'s energy within 7e-12 Ha.
# Run as a script in the test environment.
#
# The oracle's CCSD update (correlation/ccsd.rs:145-428) in loops, with its ring intermediate A as written (all of `fix` false) or with each
# part corrected: `fix[1]` the integrals (me|jb), (bf|me), (nj|me) for (mb|je), (ef|mb), (mn|je); `fix[2]` the amplitudes t_nj^bf and t_nj^fb
# exchanged in A and B; `fix[3]` (me|nf) for (mf|ne) in the t1 t1 term of A;
# `fix[4]` the amplitudes t_im^ae for t_im^ea in the contraction with B_mbje; `fix[5]` no dressed F_me in F_ae and F_mi; `fix[6]` the terms
# -P t_i^e t_m^a (me|jb) and -P t_j^e t_m^a (mi|be), absent in the oracle; `fix[7]` (me|ni) for (mn|ie) in the singles term of F_mi.
module OracleCCSD
    using StrictMode: @strict_policy
    using LinearAlgebra: dot

    eri(X::Array{Float64, 3}, Y::Array{Float64, 3}) = (q = size(X, 3); reshape(reshape(X, :, q) * transpose(reshape(Y, :, q)), size(X, 1), size(X, 2), size(Y, 1), size(Y, 2)))

    function update(t1::Matrix{Float64}, t2::Array{Float64, 4}, ov, oo, vv, eo, ev, fix::NTuple{7, Bool})
        # t1[a, i], t2[a, i, b, j]; g_ovov[a, i, b, j] = (ia|jb), vvov[a, e, f, m] = (ae|mf), ooov[m, i, e, n] = (mi|ne)
        G, VV, OO, OOVV, OOOO, VVVV = eri(ov, ov), eri(vv, ov), eri(oo, ov), eri(oo, vv), eri(oo, oo), eri(vv, vv)
        nv, no = size(t1)
        O, V = 1:no, 1:nv
        τ(a, i, b, j) = t2[a, i, b, j] + t1[a, i] * t1[b, j]
        τt(a, i, b, j) = t2[a, i, b, j] + t1[a, i] * t1[b, j] / 2
        L(m, e, n, f) = 2 * G[e, m, f, n] - G[f, m, e, n]
        Fme = [sum(t1[f, n] * L(m, e, n, f) for n in O, f in V) for m in O, e in V]
        Fae = [sum(fix[5] ? 0.0 : -t1[a, m] * Fme[m, e] / 2 for m in O) + sum(t1[f, m] * (2 * VV[a, e, f, m] - VV[a, f, e, m]) for m in O, f in V) - sum(τt(a, m, f, n) * L(m, e, n, f) for m in O, n in O, f in V) for a in V, e in V]
        Fmi = [sum(fix[5] ? 0.0 : t1[e, i] * Fme[m, e] / 2 for e in V) + sum(t1[e, n] * (2 * OO[m, i, e, n] - (fix[7] ? OO[n, i, e, m] : OO[m, n, e, i])) for n in O, e in V) + sum(τt(e, i, f, n) * L(m, e, n, f) for n in O, e in V, f in V) for m in O, i in O]
        r1 = [
            sum(t1[e, i] * Fae[a, e] for e in V) - sum(t1[a, m] * Fmi[m, i] for m in O) + sum((2 * t2[a, i, e, m] - t2[e, i, a, m]) * Fme[m, e] for m in O, e in V) +
                sum(t1[f, n] * (2 * G[a, i, f, n] - OOVV[i, n, a, f]) for n in O, f in V) + sum((2 * t2[e, i, f, m] - t2[f, i, e, m]) * VV[a, e, f, m] for m in O, e in V, f in V) -
                sum((2 * t2[a, m, e, n] - t2[a, n, e, m]) * OO[m, i, e, n] for m in O, n in O, e in V) for a in V, i in O
        ]
        W = [OOOO[m, i, n, j] + sum(t1[e, j] * OO[m, i, e, n] + t1[e, i] * OO[n, j, e, m] for e in V) + sum(τ(e, i, f, j) * G[e, m, f, n] for e in V, f in V) for m in O, n in O, i in O, j in O]
        A = zeros(no, nv, nv, no)
        B = zeros(no, nv, no, nv)
        for m in O, b in V, e in V, j in O
            a = fix[1] ? G[e, m, b, j] + sum(t1[f, j] * VV[b, f, e, m] for f in V) - sum(t1[b, n] * OO[n, j, e, m] for n in O) :
                G[b, m, e, j] + sum(t1[f, j] * VV[e, f, b, m] for f in V) - sum(t1[b, n] * OO[m, n, e, j] for n in O)
            x = OOVV[m, j, b, e] + sum(t1[f, j] * VV[b, e, f, m] for f in V) - sum(t1[b, n] * OO[m, j, e, n] for n in O)
            for n in O, f in V
                y, z = fix[2] ? (t2[f, n, b, j], t2[b, n, f, j]) : (t2[b, n, f, j], t2[f, n, b, j])
                s = t1[f, j] * t1[b, n]
                a += (2 * y - z) * G[e, m, f, n] / 2 - y * G[f, m, e, n] / 2 - s * (fix[3] ? G[e, m, f, n] : G[f, m, e, n])
                x -= (z / 2 + s) * G[f, m, e, n]
            end
            A[m, b, e, j], B[m, b, j, e] = a, x
        end
        Fae2 = Fae - t1 * Fme / 2
        Fmi2 = Fmi + Fme * t1 / 2
        r2 = zeros(nv, no, nv, no)
        for j in O, b in V, i in O, a in V
            x = G[a, i, b, j]
            x += sum(t2[a, i, e, j] * Fae2[b, e] + t2[b, j, e, i] * Fae2[a, e] for e in V)
            x -= sum(t2[a, i, b, m] * Fmi2[m, j] + t2[b, j, a, m] * Fmi2[m, i] for m in O)
            for f in V, e in V
                y = τ(e, i, f, j)
                x += y * VVVV[a, e, b, f]
                for m in O
                    x -= t1[a, m] * y * VV[b, f, e, m] + t1[b, m] * τ(e, j, f, i) * VV[a, f, e, m]
                end
            end
            x += sum(τ(a, m, b, n) * W[m, n, i, j] for m in O, n in O)
            x += sum(t1[e, i] * VV[a, e, b, j] + t1[e, j] * VV[b, e, a, i] for e in V) - sum(t1[a, m] * OO[m, i, b, j] + t1[b, m] * OO[m, j, a, i] for m in O)
            if fix[6]
                for e in V, m in O
                    x -= t1[e, i] * t1[a, m] * G[e, m, b, j] + t1[e, j] * t1[b, m] * G[e, m, a, i]
                    x -= t1[e, j] * t1[a, m] * OOVV[m, i, b, e] + t1[e, i] * t1[b, m] * OOVV[m, j, a, e]
                end
            end
            for e in V, m in O
                x += (2 * t2[a, i, e, m] - t2[e, i, a, m]) * A[m, b, e, j] + (2 * t2[b, j, e, m] - t2[e, j, b, m]) * A[m, a, e, i]
                p, q = fix[4] ? (t2[a, i, e, m], t2[b, j, e, m]) : (t2[e, i, a, m], t2[e, j, b, m])
                x -= p * B[m, b, j, e] + q * B[m, a, i, e] + t2[a, m, e, j] * B[m, b, i, e] + t2[b, m, e, i] * B[m, a, j, e]
            end
            r2[a, i, b, j] = x / (eo[i] + eo[j] - ev[a] - ev[b])
        end
        return [r1[a, i] / (eo[i] - ev[a]) for a in V, i in O], r2
    end

    function energy(t1, t2, ov)
        G = eri(ov, ov)
        nv, no = size(t1)
        return sum(G[a, i, b, j] * (2 * t2[a, i, b, j] - t2[b, i, a, j] + 2 * t1[a, i] * t1[b, j] - t1[b, i] * t1[a, j]) for a in 1:nv, i in 1:no, b in 1:nv, j in 1:no)
    end

    # Two damped updates, then DIIS of 8 on the updates, as in the oracle.
    function iterate(ov, oo, vv, eo, ev, fix::NTuple{7, Bool}, n::Int)
        nv, no, _ = size(ov)
        G = eri(ov, ov)
        t1 = zeros(nv, no)
        t2 = [G[a, i, b, j] / (eo[i] + eo[j] - ev[a] - ev[b]) for a in 1:nv, i in 1:no, b in 1:nv, j in 1:no]
        es, X, R = Float64[], Vector{Float64}[], Vector{Float64}[]
        for _ in 1:n
            push!(es, energy(t1, t2, ov))
            n1, n2 = update(t1, t2, ov, oo, vv, eo, ev, fix)
            push!(X, [vec(n1); vec(n2)])
            push!(R, X[end] - [vec(t1); vec(t2)])
            length(X) > 8 && (popfirst!(X); popfirst!(R))
            k = length(X)
            if k > 2
                M = [i <= k && j <= k ? dot(R[i], R[j]) : i == j ? 0.0 : -1.0 for i in 1:(k + 1), j in 1:(k + 1)]
                c = M \ [zeros(k); -1.0]
                x = sum(c[i] .* X[i] for i in 1:k)
                t1, t2 = reshape(x[1:(nv * no)], nv, no), reshape(x[(nv * no + 1):end], nv, no, nv, no)
            else
                t1, t2 = 0.4 .* t1 .+ 0.6 .* n1, 0.4 .* t2 .+ 0.6 .* n2
            end
        end
        return es, t1, t2
    end

    @strict_policy (:typestable, :noboxing)
end

# The driver reads a TOML file, so it stays outside the checked module.
using QuantumEngine, TOML
using QuantumEngine.SCF: run_scf, RestrictedReference, HartreeFock, PackedJK, SCFOptions
using QuantumEngine.Integrals: RIContext
using QuantumEngine.Input: parse_inp, molecule
using QuantumEngine.Correlation: frozen_core, ri_mo_integrals, ccsd, ccsd_t
let
    refs = TOML.parsefile(joinpath(pkgdir(QuantumEngine), "test", "oracle", "references.toml"))["case"]["water_ccsd_1e10"]
    mol = molecule(parse_inp(String(refs["input"])).input)
    bs = build_basis(mol, "6-31g")
    r = run_scf(RestrictedReference(), mol, bs, HartreeFock(PackedJK()); options = SCFOptions(energy_tol = 1.0e-10))
    fc = frozen_core(mol)
    aux = build_basis(mol, "oracle-def2-svp-jkfit"; paths = [joinpath(pkgdir(QuantumEngine), "test", "oracle", "basis")])
    mo = ri_mo_integrals(RIContext(bs, aux; relative_cutoff = 0.0), r.mo_coefficients[1], 5, 8; blocks = (:ov, :oo, :vv), frozen = fc)
    ε = r.mo_energies[1]
    println("captured ", refs["ccsd_iterations"], " ", refs["ccsd_correlation"], " ", refs["ccsd_triples"])
    for fix in (ntuple(_ -> false, 7), ntuple(_ -> true, 7), ntuple(k -> k != 7, 7), ntuple(k -> k != 3, 7), ntuple(k -> k != 5, 7), ntuple(k -> k != 6, 7))
        es, t1, t2 = OracleCCSD.iterate(mo.ov, mo.oo, mo.vv, ε[2:5], ε[6:13], fix, 25)
        println("fix = ", fix)
        println("   ", es[2], " ", es[end - 1], " ", es[end])
        println("   (T) ", ccsd_t(t1, t2, r, mo; frozen = fc))
    end
    cc = ccsd(r, mo; frozen = fc, energy_tol = 1.0e-12, residual_tol = 1.0e-10)
    println("qe ", cc.E_corr, " (T) ", ccsd_t(cc, r, mo; frozen = fc))
end
