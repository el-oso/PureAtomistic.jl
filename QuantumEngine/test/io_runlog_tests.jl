@testitem "run log: echo" begin
    using QuantumEngine.IO: RunLog, with_run_log
    text(log) = (write(log, "a ✓ line\n"); write(log, UInt8('b')); write(log, '…'); print(log, 12); write(log, "\n", "no end"); 7)
    expected = "a ✓ line\nb…12\nno end"
    mktempdir() do dir
        file, out = joinpath(dir, "run.log"), joinpath(dir, "out")
        # The bytes on descriptor 1 while `f` runs.
        echoed(f) = (open(o -> redirect_stdio(f; stdout = o), out, "w"); read(out, String))
        for echo in (false, true)
            @test echoed(() -> @test(with_run_log(text, file; echo) == 7)) == (echo ? expected : "")
            @test read(file, String) == expected
        end
        with_run_log(text, file; append = true)
        @test read(file, String) == expected^2
        # A line is on standard output as soon as it ends, and the file is closed after an error.
        seen, stream = Ref(""), Ref{IOStream}()
        written = echoed() do
            @test_throws "stop" with_run_log(file; echo = true) do log
                print(log, "one\ntwo")
                seen[] = read(out, String)
                stream[] = log.file
                error("stop")
            end
        end
        @test written == "one\ntwo"
        @test seen[] == "one\n" && !isopen(stream[])
        @test read(file, String) == "one\ntwo"
    end
end

@testitem "runs: path and input agree" tags = [:checks] begin
    using QuantumEngine.Geometry: optimize_from_input
    using QuantumEngine.Input: parse_input
    mktempdir() do dir
        path = joinpath(dir, "h2.inp")
        write(path, "basis sto-3g\nmethod hf\ngeometry angstrom\nH 0 0 0\nH 0 0 0.8\nend\n")
        by_path = optimize_from_input(path)
        log = read(joinpath(dir, "h2.log"))
        rm(joinpath(dir, "h2.log"))
        by_input = optimize_from_input(parse_input(path).input, path)
        @test !isempty(log) && read(joinpath(dir, "h2.log")) == log
        @test by_input.energy == by_path.energy
    end
end
