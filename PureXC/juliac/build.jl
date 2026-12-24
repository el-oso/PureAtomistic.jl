#!/usr/bin/env julia
# Build the `xc_eval` executable with juliac --trim. Run: `julia juliac/build.jl`.
# The executable lands in `juliac/build/bin` with its libraries alongside.
# The build driver is JuliaC.jl, resolved from PureMLIP's `juliac/toolenv` (Julia 1.13); the
# package being built is named explicitly with `--project`.
#
# JuliaC copies the directory of the project to a temporary one and instantiates it there, where a member of the workspace is not
# found; `juliac/Project.toml` is no member and names each package of this repository with its path. It also switches off the
# banner that StrictMode compiles into its code.

const ROOT = normpath(joinpath(@__DIR__, ".."))
const OUTDIR = joinpath(@__DIR__, "build")
# JuliaC copies the whole directory of the project, so an earlier bundle must be gone before it starts.
rm(OUTDIR; force = true, recursive = true)
mkpath(OUTDIR)

const TOOLENV = normpath(joinpath(ROOT, "..", "PureMLIP", "juliac", "toolenv"))
const ENTRY = joinpath(@__DIR__, "entry.jl")

const JCFLAGS = `--output-exe xc_eval --bundle $OUTDIR --experimental --trim=safe --verbose`
@info "juliac: JuliaC.jl from $TOOLENV"
run(`$(Base.julia_cmd()) --startup-file=no --project=$TOOLENV -e "using Pkg; Pkg.instantiate()"`)
# JuliaC links the program in the working directory before it moves it into the bundle.
run(Cmd(`$(Base.julia_cmd()) --startup-file=no --project=$TOOLENV -e "using JuliaC; JuliaC.main(ARGS)" -- --project=$(@__DIR__) $JCFLAGS $ENTRY`; dir = OUTDIR))
@info "built" OUTDIR
