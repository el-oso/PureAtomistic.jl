#!/usr/bin/env julia
# Build an executable with juliac --trim. `julia juliac/build.jl` builds `mace_inspect` from
# `entry.jl`; `julia juliac/build.jl <name> <entry file in juliac/>` builds the executable `name`.
# The executable lands in `juliac/build/bin` with its libraries alongside.
# The tool environment (`juliac/toolenv`) requires Julia 1.13, while the package itself
# supports Julia 1.12.
#
# The driver is the registered package JuliaC.jl, resolved from `juliac/toolenv` (the
# environment keeps no tracked Manifest).
#
# JuliaC copies the directory of the project to a temporary one and instantiates it there, where a member of the workspace is not
# found; `juliac/Project.toml` is no member and names the package with its path. It also switches off the banner that StrictMode
# compiles into its code.

const OUTDIR = joinpath(@__DIR__, "build")
# JuliaC copies the whole directory of the project, so an earlier bundle must be gone before it starts.
rm(OUTDIR; force = true, recursive = true)
mkpath(OUTDIR)

const TOOLENV = joinpath(@__DIR__, "toolenv")
length(ARGS) in (0, 2) || error("usage: build.jl [<executable name> <entry file in juliac/>]")
const EXE, ENTRY = length(ARGS) == 2 ? (ARGS[1], joinpath(@__DIR__, ARGS[2])) : ("mace_inspect", joinpath(@__DIR__, "entry.jl"))

const JCFLAGS = `--output-exe $EXE --bundle $OUTDIR --experimental --trim=safe --verbose`
@info "juliac: JuliaC.jl from $TOOLENV"
run(`$(Base.julia_cmd()) --startup-file=no --project=$TOOLENV -e "using Pkg; Pkg.instantiate()"`)
# JuliaC links the program in the working directory before it moves it into the bundle.
run(Cmd(`$(Base.julia_cmd()) --startup-file=no --project=$TOOLENV -e "using JuliaC; JuliaC.main(ARGS)" -- --project=$(@__DIR__) $JCFLAGS $ENTRY`; dir = OUTDIR))
@info "built" OUTDIR
