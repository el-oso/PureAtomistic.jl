#!/bin/bash
# usage: one.sh <name regex>   (run from the repository root of a checkout)
export PATH=$HOME/.juliaup/bin:$PATH
exec julia -t 4,0 --project=PureXC PureXC/test/mutation/run.jl "$1"
