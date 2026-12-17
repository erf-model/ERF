.. _sec:FacilityAPIs:

Facility APIs at NERSC and ALCF
===============================

NERSC and ALCF both serve the DOE Integrated Research Infrastructure (IRI) Facility API, a web API that a script or a
workflow can use over HTTPS to check a system, and to submit, watch and cancel jobs without logging in. This page covers
only what is specific to ERF: job requests that run the ``erf-portable`` image (:ref:`containers`), including an
ensemble, the status checks a run needs, and how to record the run. For everything else, see the facilities' own
documentation:

* the IRI Facility API, version 1: https://api.iri.nersc.gov and https://api.alcf.anl.gov, the specification
  (https://github.com/doe-iri/iri-facility-api-docs), the IRI project's examples
  (https://github.com/doe-iri/iri-facility-api-examples), and ALCF's guide (https://docs.alcf.anl.gov/services/iri-api/);
* NERSC's Superfacility API (SFAPI): https://docs.nersc.gov/services/sfapi/;
* tokens: the IRI API takes Globus tokens; the IRI token project's README
  (https://github.com/NERSC/iri-api-get-globus-token) gives the commands.

.. warning::

   **Experimental.** Submitting through these APIs is one possible path for workflows and agents. The supported way to
   run ERF at these facilities is the batch scripts in the facility guides (:ref:`sec:perlmutter_build_run`,
   :ref:`sec:aurora_build_run`). The IRI API is still changing (a version 2 is in development), and what each facility
   accepts may change with it. Of the requests below, only the Perlmutter one-node request has been submitted through
   the API: through NERSC's IRI API, it ran a short Couette case on one GPU node with all four GPUs. The Perlmutter
   ensemble and both Polaris requests have not been submitted through the API yet.

Put the token in ``IRI_TOKEN``, in the environment of the shell or the workflow that submits. Never write it into an
inputs file, a run directory, a job request or the container's environment.

Status Checks
-------------

Before submitting, or when a run is stuck in the queue, check that the system is up; none of these calls needs a token.
``GET /api/v1/status/resources?resource_type=compute`` lists each facility's compute resources with their ``id`` and
``current_status``, and ``GET /api/v1/status/incidents`` its outages. At NERSC, Perlmutter's compute nodes are the
resource named ``"compute"`` (its login nodes are listed too, as ``"login"``); at ALCF the resources are named
``"Polaris"`` and ``"Aurora"``. Look the id up by name each time rather than copying it. NERSC's SFAPI also gives
Perlmutter's status and the planned outages:

.. code-block:: shell

   curl -s https://api.nersc.gov/api/v1.2/status/perlmutter
   curl -s https://api.nersc.gov/api/v1.2/status/outages/planned

Job Requests
------------

Each request runs ``erf-portable`` in a run directory that already holds the inputs file and whatever it reads.
Replace ``<project>`` with the project the run is charged to, ``<run_dir>`` with the run directory, and
``erf-portable:<commit>`` with the image's tag. On Perlmutter the image must have been made usable from compute nodes
(``podman-hpc migrate``) into ``<image store>``; on Polaris, ``<sif>`` is the ``.sif`` built from the saved image. The
launch lines are those of the image's batch scripts (``Build/containers/perlmutter/run_erf_portable.sbatch`` and
``Build/containers/polaris/run_erf_portable.pbs``), and the comments there say what each argument is for.
``duration`` is in seconds.

**Perlmutter (NERSC): one GPU node.** One ``srun`` task holds the node's four GPUs and starts one container, and
``mpiexec`` inside it starts one rank per GPU, with the image's own MPICH (one node, not GPU-aware).
``gpu_cores_per_process`` asks for the GPUs at the job level, and the ``gpu`` constraint places the job on GPU nodes, as
the IRI project's NERSC GPU example does. ``environment`` and ``launcher`` are NERSC's; ALCF does not implement them.

.. code-block:: json

   {
     "name": "erf-portable",
     "directory": "<run_dir>",
     "executable": "podman-hpc",
     "arguments": ["run", "--rm", "--gpu", "--entrypoint=",
                   "-e", "HDF5_USE_FILE_LOCKING=FALSE", "-e", "NERSC_HOST", "-e", "LMOD_SYSTEM_NAME",
                   "-v", "<run_dir>:/run", "-w", "/run", "erf-portable:<commit>",
                   "mpiexec", "-n", "4", "-launcher", "fork", "-bind-to", "numa",
                   "/opt/erf/bin/erf_cuda", "inputs", "amrex.use_gpu_aware_mpi=0"],
     "launcher": "srun",
     "environment": {"PODMANHPC_ADDITIONAL_STORES": "<image store>"},
     "stdout_path": "<run_dir>/erf.out",
     "stderr_path": "<run_dir>/erf.err",
     "resources": {"node_count": 1, "processes_per_node": 1, "gpu_cores_per_process": 4,
                   "exclusive_node_use": true},
     "attributes": {
       "duration": 1200,
       "queue_name": "debug",
       "account": "<project>",
       "custom_attributes": {"constraint": "gpu"}
     }
   }

**Perlmutter (NERSC): an ensemble in one job.** Eight members, each in its own directory ``<run_dir>/m1`` to
``<run_dir>/m8`` with its own inputs file, run at once on two nodes, one GPU each, and the job succeeds only if every
member does. The script starts eight one-GPU steps in the background, as NERSC documents for parallel single-GPU tasks
(https://docs.nersc.gov/systems/perlmutter/running-jobs/#single-gpu-tasks-in-parallel), then waits. Each member is one
rank without the host's MPI (``--mpi=none``), so none uses the network: NERSC allows at most three applications per node
on it (https://docs.nersc.gov/jobs/examples/#multiple-parallel-jobs-while-sharing-nodes), and this layout runs four.
``"launcher": "single"`` asks NERSC to run the script once, outside any ``srun`` step, so that it can start its own
steps; whether NERSC's IRI API honours it has not been checked.

.. code-block:: json

   {
     "name": "erf-portable-ensemble",
     "directory": "<run_dir>",
     "executable": "/bin/bash",
     "arguments": ["-lc", "export PODMANHPC_ADDITIONAL_STORES=<image store>; rm -f m?/exit_status; for i in 1 2 3 4 5 6 7 8; do ( srun --exact -u -N 1 -n 1 --gpus-per-task=1 -c 32 --mem-per-cpu=1G --mpi=none podman-hpc run --rm --gpu --entrypoint= -e HDF5_USE_FILE_LOCKING=FALSE -v <run_dir>/m$i:/run -w /run erf-portable:<commit> /opt/erf/bin/erf_cuda inputs > m$i/erf.log 2>&1 && echo ok > m$i/exit_status || echo failed > m$i/exit_status ) & done; wait; test \"$(grep -lx ok m?/exit_status | wc -l)\" -eq 8"],
     "launcher": "single",
     "stdout_path": "<run_dir>/ensemble.out",
     "stderr_path": "<run_dir>/ensemble.err",
     "resources": {"node_count": 2, "processes_per_node": 4, "gpu_cores_per_process": 1,
                   "exclusive_node_use": true},
     "attributes": {
       "duration": 1200,
       "queue_name": "regular",
       "account": "<project>",
       "custom_attributes": {"constraint": "gpu"}
     }
   }

**Polaris (ALCF): one node.** The same run with Apptainer, as ``run_erf_portable.pbs`` does it: one container, and
``mpiexec`` inside it with ``gpu_affinity.sh`` giving each rank one GPU. ALCF implements ``node_count`` only, so the
script loads its own modules; ``filesystems`` names the file systems the job needs, and ``home:eagle`` is the value
ALCF's IRI API documentation gives for Polaris.

.. code-block:: json

   {
     "name": "erf-portable",
     "directory": "<run_dir>",
     "executable": "/bin/bash",
     "arguments": ["-lc", "module use /soft/modulefiles && module load spack-pe-base/0.10.1 apptainer/1.4.1 && apptainer exec --fakeroot --nv --cleanenv --env HDF5_USE_FILE_LOCKING=FALSE -B <run_dir>:/run --pwd /run <sif> mpiexec -n 4 -launcher fork bash /opt/erf/check/gpu_affinity.sh /opt/erf/bin/erf_cuda inputs amrex.use_gpu_aware_mpi=0"],
     "stdout_path": "<run_dir>/erf.out",
     "stderr_path": "<run_dir>/erf.err",
     "resources": {"node_count": 1},
     "attributes": {
       "duration": 1200,
       "queue_name": "debug",
       "account": "<project>",
       "custom_attributes": {"filesystems": "home:eagle"}
     }
   }

**Polaris (ALCF): an ensemble in one job.** The same eight members on two nodes, one GPU each, under GNU parallel:
slot ``{%}`` (1 to 8) picks the member's node from ``$PBS_NODEFILE`` and its GPU on that node, and one ``mpiexec -n 1``
per member starts its container there. ``--cleanenv`` keeps the host's MPI environment out, so ERF runs as one rank on
the image's own MPICH; ``CUDA_VISIBLE_DEVICES`` is passed in explicitly. ``--cpu-bind none``: Polaris's default binding
pinned such a member to one CPU, and it ran about two hundred times slower. As on Perlmutter, the job succeeds only if
every member does.

.. code-block:: json

   {
     "name": "erf-portable-ensemble",
     "directory": "<run_dir>",
     "executable": "/bin/bash",
     "arguments": ["-lc", "module use /soft/modulefiles && module load spack-pe-base/0.10.1 apptainer/1.4.1 parallel && cd <run_dir> && rm -f m?/exit_status && parallel --will-cite -j 8 'host=$(sed -n \"$(( ({%} - 1) / 4 + 1 ))p\" $PBS_NODEFILE); mpiexec --hosts $host -n 1 --ppn 1 --no-transfer --cpu-bind none apptainer exec --fakeroot --nv --cleanenv --env HDF5_USE_FILE_LOCKING=FALSE --env CUDA_VISIBLE_DEVICES=$(( ({%} - 1) % 4 )) -B <run_dir>/{}:/run --pwd /run <sif> /opt/erf/bin/erf_cuda inputs > {}/erf.log 2>&1 && echo ok > {}/exit_status || echo failed > {}/exit_status' ::: m1 m2 m3 m4 m5 m6 m7 m8; test \"$(grep -lx ok m?/exit_status | wc -l)\" -eq 8"],
     "stdout_path": "<run_dir>/ensemble.out",
     "stderr_path": "<run_dir>/ensemble.err",
     "resources": {"node_count": 2},
     "attributes": {
       "duration": 1200,
       "queue_name": "debug",
       "account": "<project>",
       "custom_attributes": {"filesystems": "home:eagle"}
     }
   }

**Aurora (ALCF).** ``erf-portable`` has no build for Aurora's Intel GPUs; run ERF there as :ref:`sec:aurora_build_run`
describes.

Submitting and Watching
-----------------------

With the request in ``job.json``, the resource id in ``RES`` and ``BASE`` set to ``https://api.iri.nersc.gov`` or
``https://api.alcf.anl.gov``:

.. code-block:: shell

   curl -s -X POST $BASE/api/v1/compute/job/$RES \
        -H "Authorization: Bearer $IRI_TOKEN" -H "Content-Type: application/json" \
        --data @job.json

The reply is the job, with its ``id``. Version 1 has no way to make a retried submit safe: if the call times out, check
``GET /api/v1/compute/status/$RES/$JOB`` for a job you may already have before submitting again.

Watch it with ``GET /api/v1/compute/status/$RES/$JOB`` and cancel it with ``DELETE /api/v1/compute/cancel/$RES/$JOB``,
with the same ``Authorization`` header. The same in Python, with ``requests``:

.. code-block:: python

   import json, os, time
   import requests

   base, res = os.environ["BASE"], os.environ["RES"]
   headers = {"Authorization": "Bearer " + os.environ["IRI_TOKEN"]}
   with open("job.json") as f:
       spec = json.load(f)
   job = requests.post(f"{base}/api/v1/compute/job/{res}", json=spec, headers=headers, timeout=60)
   job.raise_for_status()
   job_id = job.json()["id"]
   while True:
       reply = requests.get(f"{base}/api/v1/compute/status/{res}/{job_id}", headers=headers, timeout=60)
       reply.raise_for_status()                    # stops on 401/403: an expired token never shows a terminal state
       state = reply.json()
       status = state.get("status") or {}          # Job.status may be null
       if status.get("state") in ("completed", "failed", "canceled"):
           break
       time.sleep(60)
   print(job_id, status.get("state"), status.get("exit_code"))

Recording the Run
-----------------

Keep the job ``id`` the API returns with the run's own record: it names the job to the API, and it may differ from the
scheduler's job id. Record the image too, by its tag and, once it is in a registry, its digest. ERF writes its
provenance into every plotfile and checkpoint (:ref:`sec:Provenance`) whichever way the job was submitted.
