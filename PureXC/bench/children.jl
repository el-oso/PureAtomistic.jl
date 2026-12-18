# Child processes started with `open(cmd, "r+")` inherit the driver's open descriptors, including
# the job's timing-lock descriptor: a child that outlives the driver keeps the lock held.

# End every process of `procs`: ask the running ones to stop, force any still running after
# `grace` seconds, then wait for each, so none remains when the caller returns.
function reap_children(procs; grace = 10.0)
    for p in values(procs)
        process_running(p) && kill(p)
    end
    for p in values(procs)
        if timedwait(() -> !process_running(p), grace) === :timed_out
            kill(p, Base.SIGKILL)
        end
        wait(p)
    end
    return nothing
end
