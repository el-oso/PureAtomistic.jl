# The StrictMode policy check of one group of functionals per item, in a fresh process each (the groups are
# `GROUPS` in `strict/workload.jl`; `StrictRun` is in strict_tests.jl). Each item stays within 5 minutes and 2 GB
# (process peak RSS and wall time without coverage), except where a comment above an item states its exception;
# the groups are spread over four files so that each CI shard stays within 30 minutes.

@testitem "StrictMode policy holds in PureXC: meta-GGA, Float64, TPSS exchange and correlation" tags = [:checks] setup = [StrictRun] begin
    StrictRun.check_group("mgga:Float64:1")
end

@testitem "StrictMode policy holds in PureXC: meta-GGA, Float64, TPSS" tags = [:checks] setup = [StrictRun] begin
    StrictRun.check_group("mgga:Float64:2")
end

@testitem "StrictMode policy holds in PureXC: meta-GGA, Float64, SCAN" tags = [:checks] setup = [StrictRun] begin
    StrictRun.check_group("mgga:Float64:3")
end

@testitem "StrictMode policy holds in PureXC: meta-GGA, Float64, M06-L" tags = [:checks] setup = [StrictRun] begin
    StrictRun.check_group("mgga:Float64:4")
end

@testitem "StrictMode policy holds in PureXC: meta-GGA, Float64, series variables and mixed precision" tags = [:checks] setup = [StrictRun] begin
    StrictRun.check_group("mgga:Float64:5")
end
