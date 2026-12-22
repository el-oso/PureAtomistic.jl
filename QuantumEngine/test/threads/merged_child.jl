# The thread-determinism checks of the nightly suite, run as one script under `julia -t 4,0
# --gcthreads=1,0` because every worker needs a thread of its own:
#
#   julia -t 4,0 --gcthreads=1,0 --project=<test environment> merged_child.jl
#
# Each section is the script of one item, run in a module of its own with the arguments the item
# passes. A section that throws, which is what a failing `@testset` does, prints `FAIL <section>` with
# the error; one that runs to its end prints `DONE <section>` (the script of the input J/K section prints
# its own `FAIL` lines for the checks that fail). Section names as arguments select those sections. The sections do not stop each other, and the
# last line, `END`, shows that the process was not killed.
using Test

const DIR = @__DIR__
const WANTED = copy(ARGS)

# (section, script, arguments of the script)
const SECTIONS = (
    ("xc: determinism at four workers", "xc_child.jl", String[]),
    ("xc gradient: determinism at four workers", "gradients_child.jl", String[]),
    ("uxc gradient: determinism at four workers", "gradients_child.jl", ["unrestricted"]),
    ("hf gradient: determinism at four workers", "gradients_child.jl", ["hf"]),
    ("ks gradient: determinism at four workers", "gradients_child.jl", ["ks"]),
    ("ks gradient: worker shares", "worker_shares_child.jl", String[]),
    ("grid: determinism at four threads", "grid_child.jl", String[]),
    ("ks: threads", "ks_child.jl", String[]),
    ("integrals threads: chunk workers", "chunk_workers_child.jl", String[]),
    ("input J/K workers", "input_jk_child.jl", String[]),
)

for (section, script, args) in SECTIONS
    section in WANTED || isempty(WANTED) || continue
    empty!(Base.ARGS)
    append!(Base.ARGS, args)
    try
        Base.include(Module(Symbol(replace(section, r"\W+" => "_"))), joinpath(DIR, script))
        println("DONE $section")
    catch err
        println("FAIL $section: ", sprint(showerror, err))
    end
end
println("END")
