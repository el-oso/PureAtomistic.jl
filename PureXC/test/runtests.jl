using TestItemRunner
using PureXC

# The items tagged :exhaustive take tens of minutes; PUREXC_EXHAUSTIVE=1 runs only them, otherwise
# they are skipped. The juliac build is slow; it runs only when PUREXC_JULIAC_BUILD=1.
# PUREXC_TEST_FILES, a comma-separated list of test file names, runs only the items of those files,
# and PUREXC_TEST_ITEMS, a newline-separated list of item names, only the items of those names (the
# mutation runner sets both).
const EXHAUSTIVE = get(ENV, "PUREXC_EXHAUSTIVE", "") == "1"
const JULIAC = get(ENV, "PUREXC_JULIAC_BUILD", "") == "1"
const FILES = split(get(ENV, "PUREXC_TEST_FILES", ""), ','; keepempty = false)
const ITEMS = split(get(ENV, "PUREXC_TEST_ITEMS", ""), '\n'; keepempty = false)
@run_package_tests filter = ti -> (:exhaustive in ti.tags) == EXHAUSTIVE && ((:juliac ∉ ti.tags) || JULIAC) &&
    (isempty(FILES) || basename(ti.filename) in FILES) && (isempty(ITEMS) || ti.name in ITEMS)
