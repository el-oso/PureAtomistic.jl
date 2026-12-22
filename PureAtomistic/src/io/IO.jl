module IO

using StrictMode: @strict_policy

include("extxyz.jl")
include("trajectory.jl")

export Frame, write_extxyz, read_extxyz
export TrajectoryWriter, TrajectoryReader, write_frame, read_frame


# Last, so that it checks every method defined above.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
