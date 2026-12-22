# The workers of a run whose caller sets an upper limit.

# The unique shell quartets from which on the two-electron work of one evaluation is shared among workers. Below it
# (4 shells and fewer) opening and closing the worker pools of an SCF, its gradient and its Hessian takes longer
# than the workers save: `bench/results/small_work_2026-12-22.json`.
const SHARED_QUARTETS = 120

# The unique shell quartets of `n` shells.
_unique_quartets(n::Int) = (p = n * (n + 1) ÷ 2; p * (p + 1) ÷ 2)

"""
    run_workers(method::AbstractMethod, bs::BasisSet, nworkers::Int) -> Int

The workers of a run of `method` in the basis set `bs` with at most `nworkers`: 1 for Hartree–Fock on `PackedJK` or `DirectJK`
with fewer than $(SHARED_QUARTETS) unique shell quartets, whose worker pools would cost more time than they save, and
`nworkers` otherwise. A Kohn–Sham method, a density-fitted path and a solvent have a grid or an auxiliary basis set to
share, so the rule does not apply to them. It is a count, not a timing, so a run takes the same workers on every machine. Results of
different worker counts differ by the rounding of their sums at most. The evaluators, the Hessian and the runs of an input file take their workers from here; `run_scf`
takes those of its `SCFOptions`.
"""
run_workers(method::AbstractMethod, bs::BasisSet, nworkers::Int) =
    _only_quartets(method) && _unique_quartets(length(bs.shells)) < SHARED_QUARTETS ? 1 : nworkers

# Whether the shell quartets are the only work of `method` that workers share.
_only_quartets(::AbstractMethod) = false
_only_quartets(::HartreeFock{<:Union{PackedJK, DirectJK}}) = true
_only_quartets(m::Union{WithField, WithHubbard}) = _only_quartets(m.method)
_only_quartets(m::WithSolvation) = m.options.model === :none && _only_quartets(m.method)
