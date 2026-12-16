 .. role:: cpp(code)
    :language: c++

.. _containers:

ERF containers on Perlmutter
============================

The following is a brief introduction to ERF and containers on the NERSC Perlmutter platform.

For more details, please see `NERSC's detailed containers documentation <https://docs.nersc.gov/development/containers>`_, which also includes containers tutorials.

Container images can be built on one's desktop/laptop using a standard container framework such as Docker, Podman (Pod Manager), etc. or directly on a Perlmutter login node using ``podman-hpc``.  ``podman-hpc`` is a NERSC-developed wrapper that extends the capabilities of Podman for HPC.  Containers are run on Perlmutter using either ``podman-hpc`` or ``shifter`` (also developed at NERSC).  NERSC has a good `podman-hpc tutorial <https://docs.nersc.gov/development/containers/podman-hpc/podman-beginner-tutorial>`_.

Example ERF containerfile
~~~~~~~~~~~~~~~~~~~~~~~~~

The following is an example ERF containerfile with filename ``erf_containerfile``:

.. code:: shell

     1  FROM nvcr.io/nvidia/cuda:12.2.0-devel-ubuntu22.04
     2
     3  WORKDIR /app
     4
     5  RUN apt-get update -y && \
     6      DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
     7      g++-12 gcc-12 gfortran-12 git libtool make tar autoconf automake wget python3 cmake
     8
     9  # MPICH to be swapped out later for Cray MPI
    10
    11  RUN wget https://www.mpich.org/static/downloads/4.2.2/mpich-4.2.2.tar.gz && \
    12      tar xzf mpich-4.2.2.tar.gz && cd mpich-4.2.2 && \
    13      ./configure CC=/usr/bin/gcc-12 CXX=/usr/bin/g++-12 F77=/usr/bin/gfortran-12 FC=/usr/bin/gfortran-12 && \
    14      make -j8 && make install && \
    15      cd .. && rm -rf mpich-4.2.2 mpich-4.2.2.tar.gz
    16
    17  RUN mkdir /app/erf && cd /app/erf && wget https://github.com/erf-model/ERF/archive/refs/tags/24.06.tar.gz && \
    18    tar xzf 24.06.tar.gz && cd ERF-24.06/Submodules && \
    19    wget https://github.com/AMReX-Codes/amrex/releases/download/24.06/amrex-24.06.tar.gz && \
    20    tar xzf amrex-24.06.tar.gz && rmdir AMReX && mv amrex AMReX && cd .. && mkdir MyBuild && cd MyBuild && \
    21    cmake \
    22    -DCMAKE_C_COMPILER=mpicc \
    23    -DCMAKE_CXX_COMPILER=mpicxx \
    24    -DCMAKE_Fortran_COMPILER=mpif90 \
    25    -DCMAKE_BUILD_TYPE:STRING=Release \
    26    -DCMAKE_CUDA_ARCHITECTURES=80 \
    27    -DERF_ENABLE_MPI:BOOL=ON \
    28    -DERF_ENABLE_CUDA=ON \
    29    .. && \
    30    make -j8

Line numbers were added for instructional purposes but should not appear in containerfile.
The containerfile is available at https://github.com/erf-model/ERF/blob/development/Build/erf_containerfile

* Line 1 downloads a container base image from NVIDIA's container registry that contains the Ubuntu 22.04 operating system and CUDA 12.2.0
* Line 3 sets the working directory
* Lines 5-7 download the GNU 12 compilers and all the necessary utilities for building ERF in the container
* Lines 11-15 download the MPICH source code and build it.  At runtime this MPICH will get replaced by Perlmutter's Cray MPI
* Lines 17-30 wget the ERF and AMReX 24.06 tarballs and build with cmake/make



Build the container on Perlmutter using ``podman-hpc`` and using the containerfile ``erf_containerfile`` with name ``erf`` and tag ``1.00`` (``-t <name>:<tag>``)

   .. code:: shell

    podman-hpc build -t erf:1.00 -f erf_containerfile

In order to use this image in a job or access it from any other login node, one needs to migrate the image onto the $SCRATCH filesystem by issuing the following command:

.. code:: shell

  podman-hpc migrate erf:1.00

``podman-hpc images`` will display the following

.. code:: shell

  user@perlmutter:login12:~> podman-hpc images
  REPOSITORY                    TAG                         IMAGE ID      CREATED       SIZE        R/O
  localhost/erf                 1.00                        893605c3ee9b  5 hours ago   16.1 GB     true
  localhost/erf                 1.00                        893605c3ee9b  5 hours ago   16.1 GB     false

Note that ``localhost`` will not be needed for podman-hpc commands.

Run container on Perlmutter
~~~~~~~~~~~~~~~~~~~~~~~~~~~

Submit the following slurm batch script in order to use the image in a job

.. code:: shell

  #!/bin/bash

  #SBATCH --account=<proj>
  #SBATCH --constraint=gpu
  #SBATCH --job-name=erf
  #SBATCH --nodes=1
  #SBATCH --time=0:05:00
  #SBATCH -q regular

  srun -N 1 -n 4 -c 32 --ntasks-per-node=4 --gpus-per-node=4 ./device_wrapper \
  podman-hpc run --rm --mpi --gpu -v /pscratch/sd/u/user/erf/abl:/run -w /run erf:1.00 \
  /app/erf/ERF-24.06/MyBuild/Exec/erf_exec CanonicalTests/ABL/inputs_smagorinsky amrex.use_gpu_aware_mpi=0

``device_wrapper`` script:

.. code:: shell

      #!/bin/bash
      # select_cpu_device wrapper script
      export CUDA_VISIBLE_DEVICES=$((3-$SLURM_LOCALID))
      exec $*

Arguments for ``podman-hpc run`` used above

* ``--rm`` removes the container after exit
* ``--mpi`` enables Cray MPI support (swaps MPICH in the container for Perlmutter's Cray MPI)
* ``--gpu`` enables NVIDIA GPU support
* ``-v /pscratch/sd/u/user/erf/abl:/run`` mounts ``/pscratch/sd/u/user/erf/abl`` on Perlmutter onto ``/run`` in the container
* ``-w /run`` makes the ``/run`` directory inside the container the working directory, i.e. any output from the ERF run will be written to the ``/run`` directory in the container, which will appear in the ``/pscratch/sd/u/user/erf/abl`` directory on Perlmutter.
* ``erf:1.00`` container name and tag
* ``/app/erf/ERF-24.06/MyBuild/Exec/erf_exec`` ERF binary in container

The remaining arguments are the normal ERF command line arguments.

Please issue ``podman-hpc --help`` for the help page and ``podman-hpc run --help`` for the ``podman-hpc run`` help page.

Container image libraries
~~~~~~~~~~~~~~~~~~~~~~~~~

Container image libraries provide a convenient way to store and share images.
The best known one is probably Docker Hub.  NERSC provides a private registry to its users via `registry.nersc.gov <https://docs.nersc.gov/development/containers/registry>`_.

In order to push the ERF image to Docker Hub, need to modify the tag, login to Docker Hub, and then push the image.

.. code:: shell

   podman-hpc tag erf:1.00 docker.io/docker_hub_username/erf:1.00
   podman-hpc login docker.io
   podman-hpc push docker.io/docker_hub_username/erf:1.00

Shifter container runtime
~~~~~~~~~~~~~~~~~~~~~~~~~

Shifter is a NERSC-developed tool that provides an alternative method for running containers on Perlmutter.   Recall that Shifter cannot be used to build images. `NERSC's containers documentation <https://docs.nersc.gov/development/containers>`_ provides an introduction to shifter including a tutorial.

Use the ``shifterimg pull`` command to pull images directly from Docker Hub and it will automatically convert your Docker image into Shifter format.

Need to first login to Docker Hub, then pull.  ``--user nersc_user`` will restrict usage of the image to only ``nersc_user``.

.. code:: shell

   shifterimg login docker.io
   shifterimg -v --user nersc_user pull docker_hub_username/erf:1.00

Submit the following slurm batch script in order to use the image in a job

.. code:: shell

  #!/bin/bash

  #SBATCH --account=<proj>
  #SBATCH --constraint=gpu
  #SBATCH --job-name=erf
  #SBATCH --nodes=1
  #SBATCH --time=0:05:00
  #SBATCH -q regular
  #SBATCH --image=docker_hub_username/erf:1.00 # for shifter, not podman-hpc
  #SBATCH --module=mpich,gpu  # for shifter, not podman-hpc; CPU-only MPI
  ##SBATCH --module=cuda-mpich  # for shifter, not podman-hpc; GPU-Aware MPI
  #SBATCH --volume="<$SCRATCH/my_erf_run_dir>:/run"  # for shifter, not podman-hpc

  srun -N 1 -n 4 -c 32 --ntasks-per-node=4 --gpus-per-node=4 ./device_wrapper \
  shifter \
  /app/erf/ERF-24.06/MyBuild/Exec/erf_exec CanonicalTests/ABL/inputs_smagorinsky amrex.use_gpu_aware_mpi=0



Common Issues
~~~~~~~~~~~~~

* Using ``podman`` rather than ``podman-hpc`` on Perlmutter (best to always use ``podman-hpc``)
* Before issuing ``podman-hpc migrate <name>:<tag>`` after having issued the command earlier with identical ``<name>:<tag>``, if want to keep the same name, please change the ``<tag>`` to one that has not been used previously.  If want to use an identical ``<name>:<tag>`` used in a previous ``podman-hpc migrate`` command, please first issue ``podman-hpc rmsqi <name>:<tag>`` to delete the old image.  Otherwise could potentially end up with errors such as

    .. code:: shell

      Error: read-only image store assigns the same name to multiple images

  and will have resort to `various methods <https://docs.nersc.gov/development/containers/podman-hpc/overview/#troubleshooting>`_ to get out of the bad configuration state.

* The default containerfile is a file called ``Containerfile`` (case sensitive).  When that file is being used, can replace ``-f erf_containerfile`` with a period:

   .. code:: shell

    podman-hpc build -t erf:1.00 .

  Note that for this case, the period is mandatory. Here it does not denote the end of a sentence.



.. _containers_portable:

erf-portable: one set of ERF images for a workstation, the cloud and HPC centres
================================================================================

``Build/containers/`` builds two images from one ERF commit, with every dependency pinned by its sha256. They have the same layout,
so the same commands and job scripts work with either:

.. list-table::
   :header-rows: 1
   :widths: 22 39 39

   * -
     - ``erf-portable`` (linux/amd64)
     - ``erf-portable-arm`` (linux/arm64)
   * - ``/opt/erf/bin/erf_full``
     - CPU: RRTMGP radiation, Noah-MP land, parallel HDF5 and NetCDF, FFT
     - the same
   * - ``/opt/erf/bin/erf_min``
     - CPU, lean: no radiation, land model, HDF5 or NetCDF
     - the same
   * - ``/opt/erf/bin/erf_cuda``
     - NVIDIA A100 (``sm_80``, as on Perlmutter and Polaris): RRTMGP radiation, Noah-MP land, parallel HDF5 and NetCDF; no FFT
     - none
   * - ``/opt/erf/bin/fcompare``
     - AMReX's plotfile comparison
     - the same
   * - MPI
     - MPICH 4.2.2 (the ``libmpi.so.12`` ABI, which a facility's Cray MPICH can replace at run time)
     - Open MPI 4.1.8
   * - Base
     - CUDA 13.0.3 on Ubuntu 24.04, by digest
     - Amazon Linux 2023, by digest
   * - Build it on
     - any x86_64 machine with a container engine (no GPU needed)
     - an aarch64 machine (for example an AWS Graviton instance)

``/pins/`` in each image records the ERF commit and the sha256 of the ERF source, and what each executable was configured with
(``/pins/erf_<name>.build.txt``); ``erf_cuda``'s GPU code is recorded in ``/pins/cuobjdump.txt``. The ERF commit identifies the
source: the same commit gives the same files on any host. The source sha256 is that of the compressed tarball the build made, so
it can differ between hosts (their default file permissions and gzip versions differ); use it to check one build's input, and
the commit to compare builds.

Building an image
~~~~~~~~~~~~~~~~~

From an ERF checkout:

.. code:: shell

   Build/containers/build_erf_container.sh --target erf-portable --erf <commit>        # on x86_64
   Build/containers/build_erf_container.sh --target erf-portable-arm --erf <commit>    # on aarch64

``--erf`` names the ERF commit, for example a ``development`` commit (default: the checkout's ``HEAD``). The image is tagged with it:
``erf-portable:<first 8 characters of the commit>``, so one tag always means one ERF. ``--erf-sha256`` stops the build unless the ERF
source has a known hash; ``--engine`` picks ``podman-hpc``, ``docker`` or ``podman``; ``--jobs`` sets the build parallelism;
``--no-check`` skips the checks. ``--help`` lists them all.

The script:

1. downloads each dependency named in ``Build/containers/sources.urls`` and stops unless it matches its sha256 in
   ``Build/containers/sources.sha256``;
2. makes the ERF source as a tarball, from a temporary clone of the checkout at the commit with every submodule, packed with a fixed
   file order, times and owners, and prints its sha256 (record it, and pass it back with ``--erf-sha256`` to rebuild the same source
   on the same host: as above, the same commit can give a different sha256 on another host);
3. builds the image: the MPI, then FFTW, parallel HDF5 and NetCDF (``Build/containers/scripts/build_deps.sh``), then each ERF executable
   with the cache files in ``Build/containers/cmake/`` (``Build/containers/scripts/build_erf_portable.sh``);
4. runs ``Build/containers/check_image.sh`` in the image: every library of every executable is found; ``--validate-input`` accepts a
   regression deck (``Exec/RegTests/Couette_Poiseuille/inputs_couette_x``, copied in as ``/opt/erf/check/inputs``); ``erf_full`` and
   ``erf_min`` run it for two steps on one rank and on four, and ``fcompare -a`` finds the two plotfiles equal; ``erf_cuda`` is checked
   to hold ``sm_80`` code only. It prints ``CHECK PASS`` or ``CHECK FAIL``. On a GPU node, ``ERF_CHECK_GPU=1`` adds a two-step
   ``erf_cuda`` run.

On Perlmutter, build on a CPU compute node with ``podman-hpc`` and keep podman's working storage node-local
(``PODMANHPC_GRAPH_ROOT`` under ``/tmp``): a working storage on ``$PSCRATCH`` broke the MPICH configure.

Running on a workstation
~~~~~~~~~~~~~~~~~~~~~~~~

.. code:: shell

   docker run --rm -v $PWD:/run -w /run erf-portable:<commit> mpirun -np 4 erf_full inputs
   docker run --rm -v $PWD:/run -w /run erf-portable-arm:<commit> mpirun -np 4 erf_full inputs     # on an Arm machine
   docker run --rm --gpus all -v $PWD:/run -w /run erf-portable:<commit> erf_cuda inputs          # with an NVIDIA GPU

``podman run`` takes the same arguments. One container is one node: ``mpirun`` inside it starts the ranks. The images set what that needs
(``HYDRA_LAUNCHER=fork`` in ``erf-portable``, ``OMPI_MCA_plm=isolated`` and the run-as-root variables in ``erf-portable-arm``), since
there is no ``ssh`` in either.

To change a setting for one run, give it after the inputs file (``erf_full inputs max_step=10 erf.plot_int_1=10``) or edit its line in
place: ERF stops with an error when an inputs file sets the same key twice (``CheckForDuplicateInputs`` in ``Source/ERF_InputsName.H``;
command-line values are not checked and override the file's), so appending a line for a key the file already sets fails.

Running on Perlmutter (NERSC)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``erf-portable`` runs with ``podman-hpc``. Keep a built image in both forms: save it as a docker archive first, then make it
usable from compute nodes with ``migrate``. Once only the squashed copy is left, it cannot be saved (``podman-hpc save``
answers "image not known"), so it cannot be taken to another facility such as Polaris without building it again.

.. code:: shell

   podman-hpc save --format docker-archive -o erf-portable_<commit>.docker.tar erf-portable:<commit>
   sha256sum erf-portable_<commit>.docker.tar > erf-portable_<commit>.docker.tar.sha256
   podman-hpc --squash-dir <image store> migrate erf-portable:<commit>

then, in a job (``Build/containers/perlmutter/run_erf_portable.sbatch`` is a complete one):

.. code:: shell

   export PODMANHPC_ADDITIONAL_STORES=<image store>
   srun -N 1 -n 1 --gpus-per-node=4 podman-hpc run --rm --gpu --entrypoint= \
        -e HDF5_USE_FILE_LOCKING=FALSE -e NERSC_HOST -e LMOD_SYSTEM_NAME \
        -v $PWD:/run -w /run erf-portable:<commit> \
        mpiexec -n 4 -launcher fork -bind-to numa /opt/erf/bin/erf_cuda inputs amrex.use_gpu_aware_mpi=0

One ``srun`` task starts one container on the node, and ``mpiexec`` inside it starts one rank per GPU. This uses the image's MPICH, needs
nothing from the host, works on one node, and is not GPU-aware. On a CPU node, drop ``--gpu`` and run ``erf_full`` or ``erf_min``.

* ``-e NERSC_HOST -e LMOD_SYSTEM_NAME``: without them AMReX does not recognise Perlmutter and loses its rank-to-GPU mapping.
* ``HDF5_USE_FILE_LOCKING=FALSE``: CFS has no file locking, and HDF5 fails without this (the image sets it too).
* ``--entrypoint=``: an entrypoint interferes with podman-hpc's MPI modules (the image has none).
* Not ``--mpi`` or ``--cuda-mpi``: with the host MPICH that ``--mpi`` injects, an image of this shape stopped at
  ``undefined symbol: MPIX_GPU_query_support``, and ``--cuda-mpi`` could not start a CUDA 12 image. GPU-aware MPI across nodes needs the
  host's Cray MPICH 9 bound into the image, which is not described here.

Running on Polaris (ALCF)
~~~~~~~~~~~~~~~~~~~~~~~~~

``erf-portable`` runs with Apptainer. Save the image where it was built and copy it to Polaris:

.. code:: shell

   docker save -o erf-portable.tar erf-portable:<commit>                                # or, on Perlmutter, before migrating:
   podman-hpc save --format docker-archive -o erf-portable.tar erf-portable:<commit>
   sha256sum erf-portable.tar

then, on a Polaris compute node, in a job with ``-l filesystems=home:eagle -l singularity_fakeroot=true``:

.. code:: shell

   bash Build/containers/polaris/build_sif.sh erf-portable.tar erf-portable.sif <sha256 of erf-portable.tar>

It loads Apptainer (``module use /soft/modulefiles; module load spack-pe-base/0.10.1 apptainer/1.4.1``), keeps Apptainer's working
directories on node-local scratch, checks the archive's sha256, builds the ``.sif`` with ``--fakeroot`` and checks inside it.

There are two ways to run it:

* **The image's own MPICH**, one node (``Build/containers/polaris/run_erf_portable.pbs``):

  .. code:: shell

     apptainer exec --fakeroot --nv --cleanenv --env HDF5_USE_FILE_LOCKING=FALSE -B <run dir>:/run --pwd /run erf-portable.sif \
       mpiexec -n 4 -launcher fork bash /opt/erf/check/gpu_affinity.sh /opt/erf/bin/erf_cuda inputs amrex.use_gpu_aware_mpi=0

  ``--cleanenv`` keeps the host's Cray ``LD_LIBRARY_PATH`` out of the container. ``gpu_affinity.sh`` gives each rank one GPU, in
  ALCF's order for Polaris. If an outer Polaris ``mpiexec`` starts this, give it ``--cpu-bind none``: its default pinned every rank to
  one CPU, and the run was two hundred times slower.

* **The host's Cray MPICH**, GPU-aware (``Build/containers/polaris/run_erf_portable_hostmpi.pbs``): ``module load
  cray-mpich-abi/9.1.0``; the host's ``libmpi.so.12`` and its CUDA 13 GPU transport layer come first on the container's library path
  and the transport layer is preloaded; Polaris's ``mpiexec`` starts one container per rank. What that needed, each found on Polaris:

  * narrow binds (``/opt/cray/pe``, ``/opt/cray/libfabric``, ``/opt/cray/pals``, ``/var/run/palsd``, ``/opt/nvidia``), not all of
    ``/opt``, which would hide the image's own ``/opt``;
  * the host libraries the image lacks (the libfabric and libcurl dependencies, and the host's ``libssl``) bound one by one;
  * ``APPTAINERENV_BASH_ENV=/dev/null``, because the host's Lmod ``BASH_ENV`` breaks ``ldd`` and other bash scripts in the container;
  * ``APPTAINERENV_MPICH_SMP_SINGLE_COPY_MODE=NONE``, because each rank is its own ``--fakeroot`` container and MPICH's cross-process
    copy is refused;
  * ``--no-transfer`` on ``mpiexec`` for more than one node.

  It is tied to the host's MPICH 9.1.0 and the paths in the script: rerun its ``ldd`` step after a Polaris software update.

Running on AWS Graviton
~~~~~~~~~~~~~~~~~~~~~~~

``erf-portable-arm`` runs as on a workstation: ``docker run --rm -v $PWD:/run -w /run erf-portable-arm:<commit> mpirun -np <ranks>
erf_full inputs``, one container per instance.

Which pathways have been run
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A pathway marked *untested* has not been run with these files; it is not known to work.

.. list-table::
   :header-rows: 1
   :widths: 24 76

   * - Pathway
     - What has been run
   * - ``erf-portable``, build and check
     - Built with ``podman-hpc`` on a Perlmutter CPU node at ERF development 599c94de, which includes the fix for CUDA builds
       with NetCDF (#5594), in about 28 minutes. ``check_image.sh``: every executable finds all its libraries; ``erf_cuda`` carries
       sm_80 code only; ``erf_full`` and ``erf_min`` accept the Couette deck, run it two steps on 1 and 4 ranks, and the two
       plotfiles agree exactly under ``fcompare``. ``erf_cuda`` was not run (no GPU on a CPU node).
   * - ``erf-portable-arm``, build and check
     - Built with docker on an AWS Graviton instance (c8g.4xlarge, Amazon Linux 2023) at ERF development 599c94de, in about
       fifteen minutes with 16 build jobs. ``check_image.sh``: every executable finds all its libraries; ``erf_full`` (with
       Noah-MP) and ``erf_min`` accept the Couette deck, run it two steps on 1 and 4 ranks, and the two plotfiles agree exactly
       under ``fcompare``. The image is about 0.5 GB.
   * - Perlmutter, ``erf_cuda``, one node, the image's MPICH
     - *Untested with this image.* An earlier image built by the same recipe (ERF ae7ef9d4), run this way on one GPU node, ran the
       Couette deck ten steps with ``erf_cuda`` on one and four GPUs and with ``erf_full`` and ``erf_min`` on the CPUs. One and four
       GPUs agree bitwise, as do the CPU runs; GPU and CPU agree bitwise except in the z velocity, which is zero in this case and
       differs by less than 1e-37. In earlier tests, not of this image or the one above: the recipe it comes from (the same
       CUDA 13 base, MPICH 4.2.2 and three executables) ran ``erf_cuda`` with RRTMGP radiation every step on one and four A100s,
       and images of the same shape, run this way, ran a one-day case to completion and matched a native Perlmutter build.
   * - Polaris, both ways, one node
     - Run with this image (ERF development 599c94de) on one Polaris node. ``build_sif.sh`` built the ``.sif`` from the saved image
       (Apptainer 1.4.1) after checking the tarball's sha256; ``libcudart.so`` is in the image's library cache and ``erf_cuda`` finds
       all its libraries (``libcuda.so.1`` comes with ``--nv``). The Couette deck then ran two steps on four ranks, three ways:
       ``erf_cuda`` on four GPUs with the image's MPICH (``run_erf_portable.pbs``); ``erf_cuda`` on four GPUs with the host's Cray
       MPICH 9.1.0 and its CUDA transport layer, GPU-aware (``run_erf_portable_hostmpi.pbs``, ``amrex.use_gpu_aware_mpi=1``); and
       ``erf_full`` on four CPU ranks. ``fcompare -a`` finds the plotfiles equal, the image-MPICH run's against the CPU run's and
       against the host-MPICH run's: zero absolute and relative error in density and the three velocities. Radiation was not on.
       In earlier tests, not of this image: CUDA 13 images of the same shape, run both ways on one node, matched native Perlmutter
       results, bitwise on one
       case and to about 1e-12 in the thermodynamic fields and 1e-9 in the velocities on another; and a native Polaris build with
       Kokkos 5.1.0 and CUDA 13 crashed at RRTMGP's first GPU kernel with radiation on, while an image with Kokkos 4.5.1 ran.
       ``erf_cuda`` here uses the Kokkos in ERF's submodules.
   * - Polaris, more than one node
     - *Untested.*
   * - GPU-aware MPI on Perlmutter
     - Not described here.

Building on these images
~~~~~~~~~~~~~~~~~~~~~~~~

A lab image -- tools, notebooks or agent code on top of ERF -- can be built as a thin layer:

.. code:: shell

   # Containerfile
   FROM <registry>/erf-portable-arm@sha256:<digest>
   COPY . /opt/<your tools>

What such a layer needed in practice:

* ``FROM`` by digest, not by tag, and ``COPY`` only (no ``RUN``), so the layer builds on any host with ``docker buildx``, even for the
  other architecture.
* A single-platform manifest when it is pushed (``docker buildx build --platform linux/arm64 --provenance=false --sbom=false``): with
  provenance and SBOM on, buildx pushes an index with an ``unknown/unknown`` entry, which a runtime that takes no platform cannot use.
* In the base: ``/bin/bash``, ``/bin/sh`` and the core utilities a service uses to drive a container (``sleep``, ``base64``, ``cat``,
  ``dirname``, ``env``, ``ls``, ``mkdir``, ``rm``), and ``git``, ``tar`` and ``gzip`` for code a user brings in. On Amazon Linux 2023
  the base's ``coreutils-single`` provides the utilities; installing ``coreutils`` conflicts with it.
* No ``ENTRYPOINT`` or ``CMD``, so the service can keep the container alive itself, and a writable working directory.
* The MPI settings for running inside one container (above): without the isolated launcher, every run in an Open MPI image stopped in
  ``MPI_Init``, unable to start a daemon.
* A Python environment, if the layer needs one, is its own: these images carry none. When it includes erftools, check that its
  subpackages import (``erftools.preprocessing``, ``erftools.geog``, ``erftools.wrf``, ``erftools.data``) and that each console script
  answers ``--help``; one packaged build installed the top-level package only.

Running the image from a login node or a tool server
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

When something on a facility login node starts the container -- a batch script, a command line, or a tool server that an agent uses
(an MCP server, for example) -- keep the container narrower than the program that starts it:

* Run it under your own facility identity. Put no cloud credentials, tokens or API keys into the image or its environment; the image
  needs none to build or run ERF.
* Let the program on the login node provide the tools. The container runs ERF on the files mounted into it, and reaches no other
  service on its own.

A token in a container's environment is readable by everything the container runs, including any shell an agent opens in it.
