#!/bin/bash
# Build a checked erf-portable or erf-portable-arm image from one ERF commit and pinned dependencies. See Docs/sphinx_doc/containers.rst.
set -euo pipefail

usage() {
  cat <<'EOF'
Usage: Build/containers/build_erf_container.sh --target erf-portable|erf-portable-arm [--erf COMMIT] [--erf-sha256 HEX]
                                               [--repo DIR] [--engine docker|podman|podman-hpc] [--jobs N] [--tag NAME] [--no-check]
                                               [--physics] [--dry-run]

  --target      erf-portable: x86_64, CUDA 13; erf_full, erf_min (CPU) and erf_cuda (A100, sm_80); MPICH 4.2.2. Build on an x86_64 host
                (no GPU needed). erf-portable-arm: aarch64, CPU; erf_full and erf_min; Open MPI 4.1.8. Build on an aarch64 host.
  --erf         the ERF commit to build, for example a development commit (default: HEAD of the checkout).
  --erf-sha256  stop unless the ERF source tarball (the commit with all submodules) has this sha256. It is the sha256 of
                the compressed tarball's bytes, which can differ between hosts (umask, gzip version) for the same commit:
                use it to repeat a build on one host, and the commit to compare builds across hosts.
  --repo        the ERF checkout to take the commit from (default: the one this script is in).
  --engine      the container engine (default: podman-hpc if present, else docker, else podman).
  --jobs        build parallelism (default: 8).
  --tag         the image name and tag (default: <target>:<first 8 characters of the commit>, with -physics after it for --physics).
  --no-check    do not run check_image.sh in the built image.
  --physics     erf-portable only: also build erf_full_physics (erf_full with Lagrangian particles) and erf_cuda_physics (erf_cuda with
                FFT, using cuFFT, and Lagrangian particles), and install cuFFT in the image. The other executables are built as without it.
                First, check_image.sh --variant-check checks both physics caches and that no case data file (NetCDF, GRIB, wrfinput,
                wrfbdy, met_em, plotfile) is in this directory; the checks mount the FFT and particle decks rather than build them in.
  --dry-run     print the build command (the line starting BUILD) and stop: nothing is downloaded, cloned or built. A full 40-character
                --erf is taken as given; anything else is looked up in the checkout.

Steps: download each dependency and check it against sources.sha256; make the ERF source tarball from a temporary clone with its
submodules (the clone is removed afterwards; the tarball stays in the context folder) and print its sha256; build the image;
run check_image.sh in it (the CPU executables, and erf_cuda's
libraries and architecture; its GPU run needs a GPU node); print the image line.
Exit codes: 2 usage or wrong host, 3 a dependency does not match its pin, 4 the ERF tarball does not match --erf-sha256,
5 the build failed, 6 the checks failed, 7 the physics variant check failed.
EOF
}

here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
repo=$(cd "$here/../.." && pwd)
target= erf=HEAD want_sha= engine= jobs=8 tag= check=1 physics=0 dry=0
while [ $# -gt 0 ]; do
  case $1 in
    --physics) physics=1; shift ;;
    --dry-run) dry=1; shift ;;
    --target) target=$2; shift 2 ;;
    --erf) erf=$2; shift 2 ;;
    --erf-sha256) want_sha=$2; shift 2 ;;
    --repo) repo=$(cd "$2" && pwd); shift 2 ;;
    --engine) engine=$2; shift 2 ;;
    --jobs) jobs=$2; shift 2 ;;
    --tag) tag=$2; shift 2 ;;
    --no-check) check=0; shift ;;
    -h|--help) usage; exit 0 ;;
    *) usage >&2; exit 2 ;;
  esac
done
if [ $physics -eq 1 ] && [ "$target" = erf-portable-arm ]; then
  echo "--physics is for --target erf-portable only; erf-portable-arm has no physics variant" >&2; exit 2
fi
arch=$(uname -m)
case $target in
  erf-portable)
    [ "$arch" = x86_64 ] || { echo "erf-portable is built on an x86_64 host; this one is $arch" >&2; exit 2; }
    deps="mpich-4.2.2.tar.gz fftw-3.3.10.tar.gz hdf5-1.14.6.tar.gz netcdf-c-4.9.3.tar.gz netcdf-fortran-4.6.2.tar.gz" ;;
  erf-portable-arm)
    [ "$arch" = aarch64 ] || { echo "erf-portable-arm is built on an aarch64 host; this one is $arch" >&2; exit 2; }
    deps="openmpi-4.1.8.tar.bz2 fftw-3.3.10.tar.gz hdf5-1.14.6.tar.gz netcdf-c-4.9.3.tar.gz netcdf-fortran-4.6.2.tar.gz" ;;
  *) echo "--target must be erf-portable or erf-portable-arm" >&2; usage >&2; exit 2 ;;
esac
if [ -z "$engine" ]; then
  for e in podman-hpc docker podman; do command -v "$e" > /dev/null && { engine=$e; break; }; done
fi
[ -n "$engine" ] || { echo "no container engine found" >&2; exit 2; }

if [ $dry -eq 1 ] && [[ $erf =~ ^[0-9a-f]{40}$ ]]; then commit=$erf; else commit=$(git -C "$repo" rev-parse --verify "$erf^{commit}"); fi
short=${commit:0:8}
suffix=; [ $physics -eq 1 ] && suffix=-physics
tag=${tag:-$target:$short$suffix}
ctx=${CONTEXT_DIR:-$PWD/erf-container-context}
case $ctx in /*) ;; *) ctx=$PWD/$ctx ;; esac   # absolute: the checks bind-mount $ctx/check-decks, which docker needs as an absolute path
build_cmd() {  # erf source sha256; sets cmd and prints it on a line starting BUILD
  cmd=("$engine" build -f "$ctx/Containerfile.$target" --build-arg ERF_COMMIT="$commit" --build-arg ERF_SRC_SHA256="$1" --build-arg JOBS="$jobs")
  if [ $physics -eq 1 ]; then cmd+=(--build-arg PHYSICS=1); fi
  cmd+=(-t "$tag" "$ctx")
  echo "BUILD $(printf '%q ' "${cmd[@]}")"
}
if [ $physics -eq 1 ]; then
  for f in erf_portable_full_physics erf_portable_gpu_physics; do
    bash "$here/check_image.sh" --variant-check "$here/cmake/$f.cmake" --context "$here" || exit 7
  done
fi
if [ $dry -eq 1 ]; then build_cmd '<erf-src.tar.gz sha256>'; exit 0; fi
mkdir -p "$ctx/src"
echo "ERF $commit, target $target, engine $engine, context $ctx"

# 1. Dependencies, each checked against its pin.
for f in $deps; do
  want=$(awk -v f="$f" '$2 == f {print $1}' "$here/sources.sha256")
  url=$(awk -v f="$f" '$1 == f {print $2}' "$here/sources.urls")
  [ -n "$want" ] && [ -n "$url" ] || { echo "no pin or no URL for $f" >&2; exit 3; }
  if [ ! -f "$ctx/src/$f" ] || ! echo "$want  $ctx/src/$f" | sha256sum -c --status -; then
    curl -fsSL -o "$ctx/src/$f" "$url"
  fi
  echo "$want  $ctx/src/$f" | sha256sum -c - || { echo "$f does not match its pin" >&2; exit 3; }
done

# 2. The ERF source: a temporary clone of the checkout at the commit, with every submodule, packed with fixed order, times and owners.
#    The commit fixes the files; the compressed bytes can still differ between hosts (umask, gzip version), as --erf-sha256 says.
work=$(mktemp -d); trap 'rm -rf "$work"' EXIT
git clone -q --no-local "$repo" "$work/erf"
git -C "$work/erf" checkout -q --detach "$commit"
git -C "$work/erf" remote set-url origin https://github.com/erf-model/ERF.git
git -C "$work/erf" -c url."https://github.com/".insteadOf="git@github.com:" submodule update --init --recursive -q
tar --sort=name --mtime='2000-01-01 00:00Z' --owner=0 --group=0 --numeric-owner --exclude-vcs -cf - -C "$work/erf" . | gzip -n > "$ctx/src/erf-src.tar.gz"
# The physics checks' decks, mounted when the checks run (an image carries no case data).
if [ $physics -eq 1 ]; then
  mkdir -p "$ctx/check-decks"
  cp "$work/erf/Exec/CanonicalTests/DensityCurrent/inputs_fft" "$ctx/check-decks/inputs_fft"
  cp "$work/erf/Exec/RegTests/ParticleTests/inputs_over_flat" "$ctx/check-decks/inputs_particles"
fi
rm -rf "$work/erf"
erf_sha=$(sha256sum "$ctx/src/erf-src.tar.gz" | cut -d' ' -f1)
echo "ERF source tarball sha256 $erf_sha"
if [ -n "$want_sha" ] && [ "$want_sha" != "$erf_sha" ]; then echo "the ERF tarball does not match --erf-sha256" >&2; exit 4; fi

# 3. The build.
mkdir -p "$ctx/scripts" "$ctx/cmake" "$ctx/polaris"
cp "$here/sources.sha256" "$here/check_image.sh" "$here/Containerfile.$target" "$ctx/"
cp "$here"/scripts/*.sh "$ctx/scripts/"; cp "$here"/cmake/*.cmake "$ctx/cmake/"; cp "$here/polaris/gpu_affinity.sh" "$ctx/polaris/"
build_cmd "$erf_sha"
"${cmd[@]}" || exit 5

# 4. The checks.
if [ $check -eq 1 ]; then
  mounts=()
  [ $physics -eq 1 ] && mounts=(-v "$ctx/check-decks":/check-decks:ro -e ERF_CHECK_DECKS=/check-decks)
  "$engine" run --rm "${mounts[@]}" "$tag" /opt/erf/check/check_image.sh || exit 6
fi
id=$("$engine" image inspect --format '{{.Id}}' "$tag")
variant=; [ $physics -eq 1 ] && variant=" variant=physics"
echo "ERF_IMAGE $tag id=$id erf=$commit erf_src_sha256=$erf_sha target=$target arch=$arch$variant"
