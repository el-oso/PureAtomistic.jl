#!/usr/bin/env bash
# One device against the CPU of its host, PBE in 6-31G on the grid of level 1, Float64, for benzene and tetraglycine:
# 1. the parts of one evaluation of the exchange-correlation term, with the time until each part is launched and until it has
#    finished, and Σ m² n for blocks of 256 to 8192 points (`gpu_xc_split.jl`, 11 calls a part);
# 2. the whole evaluation with blocks of 1024, 2048, 4096 and 8192 points, all orbitals stored (3 rounds of 3 calls);
# 3. the two whole runs of the manual from the default guess, on the device and with 4 workers (3 rounds).
# The runs with 12 workers need all cores of the host and no device: `gpu_gate.jl cpu --densities <directory> --workers 12
# --cells <the cells of SCF> --rounds 1 --blas 1 --name gpu_card_scf_cpu12` with `julia -t 12`.
# usage: gpu_card.sh <backend: AMDGPU, CUDA or Metal> <directory for the densities and the times of the parts>
# Run from the repository root, with the environments `QuantumEngine/bench` and `QuantumEngine/bench/gpu/<backend>` instantiated.
# The records go to `QuantumEngine/bench/results/gpu_card_<part>_<date>.json`.
set -eu
BACKEND=$1
DIR=$2
B=QuantumEngine/bench
GPU=$B/gpu/$(echo "$BACKEND" | tr '[:upper:]' '[:lower:]')
SIZES=1024+2048+4096+8192
VXC=vxc_rks/benzene/1/$SIZES,vxc_rks/tetraglycine/1/$SIZES
SCF=scf_dft/benzene/hybrid,scf_dft/tetraglycine/gpu
mkdir -p "$DIR"
julia -t 4 --project=$B $B/gpu_gate.jl prepare --densities "$DIR" --cells $VXC
GPU_BACKEND=$BACKEND julia -t 6 --project=$GPU $B/gpu_xc_split.jl "$DIR/gpu_xc_split.tsv" benzene,tetraglycine
# Four workers and one waiting thread for each of the four block sizes.
GPU_BACKEND=$BACKEND julia -t 8 --project=$GPU $B/gpu_gate.jl device --densities "$DIR" --cells $VXC --rounds 3 --reps 3 --name gpu_card_blocks
GPU_BACKEND=$BACKEND julia -t 6 --project=$GPU $B/gpu_gate.jl device --densities "$DIR" --cells $SCF --rounds 3 --blas 1 --name gpu_card_scf
