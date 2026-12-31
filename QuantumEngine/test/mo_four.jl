# The four-index MO integrals `(pq|rs)` of the tests of `Correlation` and `Response`, from the full
# AO tensor of an `MDEngine`. Included into the test modules that use them.

using QuantumEngine.Integrals: eri_shell_quartet!
using QuantumEngine.Basis: ncart, ao_range

"""`G[μ, ν, λ, σ] = (μν|λσ)` from `eri_shell_quartet!` over every ordered shell quartet."""
function ao_eri(eng)
    sh = eng.basis.shells
    n = eng.basis.nao
    G = zeros(n, n, n, n)
    for a in eachindex(sh), b in eachindex(sh), c in eachindex(sh), d in eachindex(sh)
        buf = zeros(ncart(sh[a].l), ncart(sh[b].l), ncart(sh[c].l), ncart(sh[d].l))
        eri_shell_quartet!(buf, eng.workspaces[1], eng, a, b, c, d)
        G[ao_range(sh[a]), ao_range(sh[b]), ao_range(sh[c]), ao_range(sh[d])] = buf
    end
    return G
end

"""`out[p, q, r, s] = Σ C1_μp C2_νq (μν|λσ) C3_λr C4_σs`, as one product over the AO pair indices."""
function mo_eri(eng, C1, C2, C3, C4)
    n = eng.basis.nao
    X = kron(C2, C1)' * reshape(ao_eri(eng), n^2, n^2) * kron(C4, C3)
    return reshape(X, size(C1, 2), size(C2, 2), size(C3, 2), size(C4, 2))
end

"""`out[i, a, j, b] = (ia|jb)` of the occupied orbitals `Co` and the virtual orbitals `Cv`."""
mo_eri_ovov(eng, Co, Cv) = mo_eri(eng, Co, Cv, Co, Cv)

"""`out[i, j, a, b] = (ij|ab)` of the occupied orbitals `Co` and the virtual orbitals `Cv`."""
mo_eri_oovv(eng, Co, Cv) = mo_eri(eng, Co, Co, Cv, Cv)
