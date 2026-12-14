# Runs the test items of the files named in ARGS one after another in this process and prints each
# item's wall time and the process's peak resident set size afterwards (a measurement aid; not
# part of the suite). PUREXC_SWEEP=1 selects the :sweep items, PUREXC_CHECKS=1 the :checks items.
using TestItemRunner
const CHECKS = get(ENV, "PUREXC_CHECKS", "") == "1"
const SWEEP = get(ENV, "PUREXC_SWEEP", "") == "1"
ok(ti) = basename(ti.filename) in ARGS && !(:exhaustive in ti.tags) && !(:juliac in ti.tags) &&
    (CHECKS || !(:checks in ti.tags)) && (:sweep in ti.tags) == SWEEP
names = String[]
TestItemRunner.run_tests(dirname(@__DIR__); filter = ti -> (ok(ti) && push!(names, ti.name); false))
for n in names
    t = @elapsed try
        TestItemRunner.run_tests(dirname(@__DIR__); filter = ti -> ok(ti) && ti.name == n, verbose = false)
    catch err
        println("FAILED: ", n)
    end
    println("ITEM\t", round(t; digits = 1), " s\tpeak ", round(Sys.maxrss() / 2^20), " MiB\t", n)
    flush(stdout)
end
