"""
    RunLog(file::IOStream; echo::Bool = false) <: Base.IO

The log stream of a run: every byte written to it goes to `file` and, with `echo`, to standard output (descriptor 1) as well, which is
flushed at the end of each line.
"""
struct RunLog <: Base.IO
    file::IOStream
    # The stream on descriptor 1, or `file` itself without `echo`: the global `stdout` has no concrete type.
    out::IOStream
    echo::Bool
end
RunLog(file::IOStream; echo::Bool = false) = RunLog(file, echo ? fdio("stdout", 1) : file, echo)

function Base.unsafe_write(log::RunLog, p::Ptr{UInt8}, n::UInt)
    unsafe_write(log.file, p, n)
    log.echo && unsafe_write(log.out, p, n)
    log.echo && n > 0 && unsafe_load(p, n) == UInt8('\n') && flush(log.out)
    return Int(n)
end
function Base.write(log::RunLog, b::UInt8)
    write(log.file, b)
    log.echo && write(log.out, b)
    log.echo && b == UInt8('\n') && flush(log.out)
    return 1
end
Base.flush(log::RunLog) = (flush(log.file); log.echo && flush(log.out); nothing)

"""
    with_run_log(f, path::AbstractString; echo::Bool = false, append::Bool = false)

`f(log)` with the [`RunLog`](@ref) of the file `path`, which is replaced, or continued with `append`, and closed at the end, also after an
error. Returns what `f` returns.
"""
function with_run_log(f::F, path::AbstractString; echo::Bool = false, append::Bool = false) where {F}
    file = open(path, append ? "a" : "w")
    log = RunLog(file; echo)
    try
        return f(log)
    finally
        close(file)
        echo && flush(log.out)
    end
end
