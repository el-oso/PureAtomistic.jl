# The StrictMode policy check of one group of functionals per item, in a fresh process each (the groups are
# `GROUPS` in `strict/workload.jl`; `StrictRun` is in strict_tests.jl). Each item stays within 5 minutes and 2 GB
# (process peak RSS and wall time without coverage), except where a comment above an item states its exception;
# the groups are spread over four files so that each CI shard stays within 30 minutes.

@testitem "StrictMode policy holds in PureXC: LDA" tags = [:checks] setup = [StrictRun] begin
    StrictRun.check_group("lda")
end

@testitem "StrictMode policy holds in PureXC: GGA, Float32, PBE and B88 exchange" tags = [:checks] setup = [StrictRun] begin
    StrictRun.check_group("gga:Float32:1")
end

@testitem "StrictMode policy holds in PureXC: GGA, Float32, LYP, P86 and MPW91" tags = [:checks] setup = [StrictRun] begin
    StrictRun.check_group("gga:Float32:2")
end

@testitem "StrictMode policy holds in PureXC: GGA, Float32, mixed precision" tags = [:checks] setup = [StrictRun] begin
    StrictRun.check_group("gga:Float32:3")
end

@testitem "StrictMode policy holds in PureXC: GGA, Float64" tags = [:checks] setup = [StrictRun] begin
    StrictRun.check_group("gga:Float64")
end

@testitem "StrictMode policy holds in PureXC: composites, Float32, PBE" tags = [:checks] setup = [StrictRun] begin
    StrictRun.check_group("composite:Float32:1")
end
