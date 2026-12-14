# The StrictMode policy check of one group of functionals per item, in a fresh process each (the groups are
# `GROUPS` in `strict/workload.jl`; `StrictRun` is in strict_tests.jl). Each item stays within 5 minutes and 2 GB
# (process peak RSS and wall time without coverage), except where a comment above an item states its exception;
# the groups are spread over four files so that each CI shard stays within 30 minutes.

# Exception to the 2 GB budget: 2150 MiB peak RSS and 276 s without coverage, 3151 MiB and 523 s with it.
@testitem "StrictMode policy holds in PureXC: composites, Float32, B3LYP" tags = [:checks] setup = [StrictRun] begin
    StrictRun.check_group("composite:Float32:2")
end

@testitem "StrictMode policy holds in PureXC: composites, Float32, double hybrids" tags = [:checks] setup = [StrictRun] begin
    StrictRun.check_group("composite:Float32:3")
end

# Exception to the 2 GB budget: 2208 MiB peak RSS and 217 s without coverage, 3135 MiB and 420 s with it.
@testitem "StrictMode policy holds in PureXC: composites, Float32, constructions and mixed precision" tags = [:checks] setup = [StrictRun] begin
    StrictRun.check_group("composite:Float32:4")
end

@testitem "StrictMode policy holds in PureXC: composites, Float64, PBE" tags = [:checks] setup = [StrictRun] begin
    StrictRun.check_group("composite:Float64:1")
end

@testitem "StrictMode policy holds in PureXC: composites, Float64, B3LYP" tags = [:checks] setup = [StrictRun] begin
    StrictRun.check_group("composite:Float64:2")
end

@testitem "StrictMode policy holds in PureXC: composites, Float64, double hybrids" tags = [:checks] setup = [StrictRun] begin
    StrictRun.check_group("composite:Float64:3")
end
