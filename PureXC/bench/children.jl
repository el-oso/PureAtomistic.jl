# Child processes started with `open(cmd, "r+")` inherit the driver's open descriptors, including
# the job's timing-lock descriptor: a child that outlives the driver keeps the lock held.

# End every process of `procs`: kill the ones still running, then wait for each, so none remains
# when the caller returns.
function reap_children(procs)
    for p in values(procs)
        process_running(p) && kill(p)
    end
    for p in values(procs)
        wait(p)
    end
    return nothing
end
