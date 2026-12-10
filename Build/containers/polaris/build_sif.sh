#!/bin/bash
# Turn a saved erf-portable image (a docker archive) into an Apptainer .sif on Polaris, then check inside it.
# Run on a Polaris compute node (ALCF builds containers only there), in a job with -l filesystems=home:eagle -l singularity_fakeroot=true:
#   bash build_sif.sh <image.tar> <erf-portable.sif> <sha256 of image.tar>
# Make the archive where the image was built, for example `docker save -o image.tar erf-portable:<commit>` or, on Perlmutter,
# `podman-hpc save --format docker-archive -o image.tar erf-portable:<commit>` (before migrating it), and record its sha256.
set -euo pipefail
TAR=${1:?image.tar}; SIF=${2:?out.sif}; SHA=${3:?sha256 of image.tar}
if ! command -v apptainer > /dev/null; then
  module use /soft/modulefiles
  module load spack-pe-base/0.10.1 apptainer/1.4.1
fi
apptainer version
# The build unpacks the whole image: use node-local scratch, not /tmp or home.
export APPTAINER_TMPDIR=/local/scratch/apptainer-tmpdir APPTAINER_CACHEDIR=/local/scratch/apptainer-cachedir
mkdir -p "$APPTAINER_TMPDIR" "$APPTAINER_CACHEDIR"
echo "== the archive's sha256"
echo "$SHA  $TAR" | sha256sum -c -
echo "== build"
apptainer build --fakeroot "$SIF" "docker-archive://$TAR"
echo "== inside the .sif"
apptainer exec --fakeroot "$SIF" cat /pins/commits.txt
apptainer exec --fakeroot "$SIF" sh -c "ldconfig -p | grep -q 'libcudart.so (libc6,x86-64)'" && echo "libcudart.so in ld.so.cache: yes"
apptainer exec --fakeroot "$SIF" sh -c "! ldd /opt/erf/bin/erf_cuda | grep 'not found' | grep -v 'libcuda\.so\.1 '" && echo "erf_cuda libraries: none missing (libcuda.so.1 comes with --nv)"
ls -l "$SIF" && sha256sum "$SIF"
