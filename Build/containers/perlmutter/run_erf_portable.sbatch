#!/bin/bash
# ERF from erf-portable on one Perlmutter GPU node (4 A100s), with the MPICH inside the image: one srun task starts one container, and
# mpiexec inside it starts one rank per GPU. Needs nothing from the host's MPI; one node only; not GPU-aware (amrex.use_gpu_aware_mpi=0).
# Before the first job: make the image usable from compute nodes with
#   podman-hpc --squash-dir <image store> migrate erf-portable:<commit>
# (and build with PODMANHPC_GRAPH_ROOT on node-local storage, not $PSCRATCH). For a CPU node, use -C cpu, drop --gpu and --gpus-per-node,
# and set ERF_EXE=erf_full (or erf_min, or erf_full_physics) with as many ranks as cores you want.
# Fill in the placeholders, then sbatch this file from the run directory (it holds the inputs file and what it reads).
#SBATCH -A <project>
#SBATCH -q debug
#SBATCH -C gpu
#SBATCH -N 1
#SBATCH --gpus-per-node=4
#SBATCH -t 00:20:00
#SBATCH -J erf-portable
IMAGE=${IMAGE:-'erf-portable:<commit>'}
export PODMANHPC_ADDITIONAL_STORES=${PODMANHPC_ADDITIONAL_STORES:-'<image store>'}
INPUTS=${INPUTS:-inputs}
# ERF_EXE: the executable under /opt/erf/bin; erf_cuda_physics for the physics variant (an image built with --physics).
ERF_EXE=${ERF_EXE:-erf_cuda}
for v in IMAGE PODMANHPC_ADDITIONAL_STORES; do case "${!v}" in *"<"*) echo "set $v"; exit 2;; esac; done
# NERSC_HOST and LMOD_SYSTEM_NAME: without them AMReX does not recognise Perlmutter and loses its rank-to-GPU mapping.
# HDF5_USE_FILE_LOCKING=FALSE: CFS has no file locking. --entrypoint=: an entrypoint interferes with podman-hpc's MPI modules.
srun -N 1 -n 1 --gpus-per-node=4 podman-hpc run --rm --gpu --entrypoint= \
     -e HDF5_USE_FILE_LOCKING=FALSE -e NERSC_HOST -e LMOD_SYSTEM_NAME \
     -v "$PWD":/run -w /run "$IMAGE" \
     mpiexec -n 4 -launcher fork -bind-to numa /opt/erf/bin/"$ERF_EXE" "$INPUTS" amrex.use_gpu_aware_mpi=0 > erf.log 2>&1
echo "exit $?; log in $PWD/erf.log"
