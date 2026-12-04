using TestItemRunner
using PureXC

# The items tagged :exhaustive take tens of minutes; PUREXC_EXHAUSTIVE=1 runs only them, otherwise
# they are skipped. The juliac build is slow; it runs only when PUREXC_JULIAC_BUILD=1. Items tagged
# :checks (the StrictMode, TrimCheck, allocation, Aqua and other gate checks) run only with
# PUREXC_CHECKS=1, and items tagged :sweep (the BigFloat comparisons above order 3) only with
# PUREXC_SWEEP=1; CI sets both. PUREXC_TEST_FILES, a comma-separated list of test file names, runs
# only the items of those files, and PUREXC_TEST_ITEMS, a newline-separated list of item names, only
# the items of those names (the mutation runner sets both).
const EXHAUSTIVE = get(ENV, "PUREXC_EXHAUSTIVE", "") == "1"
const JULIAC = get(ENV, "PUREXC_JULIAC_BUILD", "") == "1"
const CHECKS = get(ENV, "PUREXC_CHECKS", "") == "1"
const SWEEP = get(ENV, "PUREXC_SWEEP", "") == "1"
const FILES = split(get(ENV, "PUREXC_TEST_FILES", ""), ','; keepempty = false)
const ITEMS = split(get(ENV, "PUREXC_TEST_ITEMS", ""), '\n'; keepempty = false)

function selected(ti)
    (:exhaustive in ti.tags) == EXHAUSTIVE || return false
    (:juliac in ti.tags) && !JULIAC && return false
    (:checks in ti.tags) && !CHECKS && return false
    (:sweep in ti.tags) && !SWEEP && return false
    isempty(FILES) || basename(ti.filename) in FILES || return false
    isempty(ITEMS) || ti.name in ITEMS || return false
    return true
end

@run_package_tests filter = selected
