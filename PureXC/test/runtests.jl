using TestItemRunner
using PureXC

# The items tagged :exhaustive take tens of minutes; PUREXC_EXHAUSTIVE=1 runs only them, otherwise
# they are skipped. The juliac build is slow; it runs only when PUREXC_JULIAC_BUILD=1. Items tagged
# :checks (the StrictMode, TrimCheck, allocation, Aqua and other gate checks) run only with
# PUREXC_CHECKS=1, and items tagged :sweep (the BigFloat comparisons above order 3) only with
# PUREXC_SWEEP=1; CI sets both.
const EXHAUSTIVE = get(ENV, "PUREXC_EXHAUSTIVE", "") == "1"
const JULIAC = get(ENV, "PUREXC_JULIAC_BUILD", "") == "1"
const CHECKS = get(ENV, "PUREXC_CHECKS", "") == "1"
const SWEEP = get(ENV, "PUREXC_SWEEP", "") == "1"

function selected(ti)
    (:exhaustive in ti.tags) == EXHAUSTIVE || return false
    (:juliac in ti.tags) && !JULIAC && return false
    (:checks in ti.tags) && !CHECKS && return false
    (:sweep in ti.tags) && !SWEEP && return false
    return true
end

@run_package_tests filter = selected
