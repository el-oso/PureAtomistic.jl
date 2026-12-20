# `run_limited(cmd; limit)` runs the child process `cmd` and returns `(success, output)`. A child
# that has not exited after `limit` seconds is killed and the call throws, so a hung child fails
# its test item instead of holding the job until the CI timeout.
function run_limited(cmd::Cmd; limit::Real = 120)
    out = IOBuffer()
    proc = run(pipeline(cmd; stdout = out, stderr = out); wait = false)
    if timedwait(() -> !process_running(proc), Float64(limit); pollint = 0.5) === :timed_out
        kill(proc, Base.SIGKILL)
        wait(proc)
        error("child process did not finish within $(limit) s and was killed; output so far:\n", String(take!(out)))
    end
    return success(proc), String(take!(out))
end
