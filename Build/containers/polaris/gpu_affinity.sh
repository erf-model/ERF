#!/bin/bash
# One GPU per rank on a Polaris node, in ALCF's reverse order for the node's topology (Polaris's Cray MPICH does not bind ranks to GPUs).
# Polaris's mpiexec (PALS) sets PMI_LOCAL_RANK; MPICH's mpiexec inside one container sets MPI_LOCALRANKID.
# Usage: mpiexec ... bash gpu_affinity.sh <command> [args...]   (in erf-portable it is /opt/erf/check/gpu_affinity.sh)
num_gpus=${NUM_GPUS:-4}
local_rank=${PMI_LOCAL_RANK:-${MPI_LOCALRANKID:?no local rank: run this under mpiexec}}
gpu=$((num_gpus - 1 - local_rank % num_gpus))
export CUDA_VISIBLE_DEVICES=$gpu
exec "$@"
