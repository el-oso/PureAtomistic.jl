# Where one SCF iteration's time goes on a survey case, per J/K path.
#
#     julia -t 1 --project=bench bench/survey/jk_timing.jl <case> <path> [<path> ...]
#
# Paths: `direct`, `packed`, `rijk`. Prints, per path, the median wall time of the builder
# construction (the integral store), one `fock!` of the SAD start's density, one Roothaan solve of
# the resulting Fock matrix, and one whole `scf_step!`.
using QuantumEngine
using QuantumEngine: SCF, Basis, Input
using QuantumEngine.SCF: SCFOptions, SCFState, UnrestrictedReference, HartreeFock, DirectJK, PackedJK, RIJK, SADGuess,
    scf_step!, fock!, roothaan!
using Chairmarks
using Printf

const INPUTS = joinpath(@__DIR__, "inputs")

function main(name, paths)
    inp = Input.parse_inp(read(joinpath(INPUTS, name * ".inp"), String); source = name * ".inp").input
    mol = Input.molecule(inp)
    bs = Basis.build_basis(mol, inp.basis)
    charges = [at.symbol == "Cu" ? 2 : 0 for at in mol.atoms]
    spins = [at.symbol == "Cu" ? 1 : 0 for at in mol.atoms]
    guess = SADGuess(; charges, spins)
    options = SCFOptions(; energy_tol = 1.0e-8, max_iterations = 200)
    println("case = ", name, "\nnao = ", bs.nao)
    for p in paths
        jk = p == "direct" ? DirectJK() : p == "packed" ? PackedJK() : p == "rijk" ? RIJK(Basis.build_basis(mol, "def2-universal-jkfit")) : error("unknown path $p")
        method = HartreeFock(jk)
        t_build = @elapsed st = SCFState(UnrestrictedReference(), mol, bs, method; options, guess)
        scf_step!(st)
        scf_step!(st)
        t_fock = (@be fock!(st.F, st.builder, st.P, st.C, st.occ) seconds = 20).samples
        t_solve = (@be roothaan!(st.C[1], st.ε[1], st.F[1], st.X, st.ws) seconds = 10).samples
        t_step = (@be scf_step!(st) seconds = 40).samples
        med(s) = sort([x.time for x in s])[div(length(s) + 1, 2)]
        @printf(
            "path = %s\nstate_build_s = %.2f\nfock_median_s = %.4f\nroothaan_median_s = %.4f\nstep_median_s = %.4f\nstep_samples = %d\n\n",
            p, t_build, med(t_fock), med(t_solve), med(t_step), length(t_step)
        )
        flush(stdout)
        close(st)
    end
    return nothing
end

main(ARGS[1], ARGS[2:end])
