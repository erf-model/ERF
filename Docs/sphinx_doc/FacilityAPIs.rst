.. _sec:FacilityAPIs:

Facility APIs at NERSC and ALCF
===============================

NERSC and ALCF each serve web APIs that a script or a workflow can use over HTTPS, without logging in to a login node:
to check whether a system is up, to find its compute resources, and to submit, watch and cancel jobs. This page covers
two of them:

* the DOE Integrated Research Infrastructure (IRI) Facility API, served by both centres, for their resources, status
  and jobs; this page uses version 1 of the IRI Facility API:

  * the API pages: https://api.iri.nersc.gov and https://api.alcf.anl.gov
  * the specification: https://github.com/doe-iri/iri-facility-api-docs/tree/main/specification-v1 (its OpenAPI
    document gives version 1.0.0; the project's README, https://github.com/doe-iri/iri-facility-api-docs , calls it the
    "Accepted production version");
  * the reference implementation, release 1.2.0: https://github.com/doe-iri/iri-facility-api-python/tree/1.2.0;
  * the IRI project's own submission examples: https://github.com/doe-iri/iri-facility-api-examples;
  * ALCF's documentation of its IRI API: https://docs.alcf.anl.gov/services/iri-api/

* NERSC's Superfacility API (SFAPI), version 1.2, for NERSC's system status, outages and notes, and more:

  * the API page, with its reference documentation: https://api.nersc.gov/api/v1.2/
  * NERSC's documentation: https://docs.nersc.gov/services/sfapi/

.. warning::

   **Experimental.** Submitting through these APIs is one possible path for workflows and agents. The supported way to
   run ERF at these facilities is the batch scripts in the facility guides. The IRI API is still changing (a version 2 is
   in development), and what each facility accepts, tokens included, may change with it.

What Both Facilities Publish
----------------------------

Each facility serves its own OpenAPI document for its IRI API, which says what its service supports:

* NERSC: ``https://api.iri.nersc.gov/openapi.json``
* ALCF: ``https://api.alcf.anl.gov/api/v1/openapi.json``

Both describe the same job request (``JobSpec``, the PSI/J job specification) and the same calls.
The ones a run needs, after the facility's base URL:

* ``GET /api/v1/status/resources`` lists the facility's resources and their ids. It needs no token.
* ``POST /api/v1/compute/job/{resource_id}`` submits a job and returns it, with its ``id``.
* ``GET /api/v1/compute/status/{resource_id}/{job_id}`` returns the job and its state: ``new``, ``queued``, ``held``,
  ``active``, ``completed``, ``failed`` or ``canceled``.
* ``DELETE /api/v1/compute/cancel/{resource_id}/{job_id}`` cancels it.

Every call except the resource list and the center-status calls below needs a bearer token.

Center Status
-------------

Before submitting, or when a run is stuck in the queue, a workflow can ask whether the system is up. None of these calls
needs a token.

**Both centres, through the IRI API.** Each resource in ``GET /api/v1/status/resources`` carries its
``current_status``, and ``GET /api/v1/status/incidents`` lists the facility's incidents (outages and degradations), with
their start, end and the resources they touch.

**NERSC, through the Superfacility API**, base ``https://api.nersc.gov``:

* ``GET /api/v1.2/status`` gives the status of each NERSC system and service (Perlmutter is ``"perlmutter"``);
* ``GET /api/v1.2/status/{name}`` gives one of them;
* ``GET /api/v1.2/status/outages/planned`` lists the planned outages, and ``GET /api/v1.2/status/notes`` the notes
  NERSC posts about its systems.

.. code-block:: shell

   curl -s https://api.nersc.gov/api/v1.2/status/perlmutter     # Perlmutter's status, with any notes
   curl -s https://api.nersc.gov/api/v1.2/status/outages/planned

The SFAPI's other calls (submitting jobs, accounting) need a token from an SF API client that you create in Iris, NERSC's
account system; NERSC's documentation gives the steps. Its tokens are not the Globus tokens the IRI API takes.

Getting a Token
---------------

The IRI API's tokens are issued by Globus (https://docs.globus.org/api/auth/). The IRI token project
(https://github.com/NERSC/iri-api-get-globus-token) ships a pip package, ``nersc-tokens`` (PyPI 0.1.1, Python 3.10+,
``--facilities nersc alcf``), and the original standalone script ``get_globus_token.py``; this page uses the script
and does not cover the package (untested by this page's author). The script gets tokens for both the NERSC IRI API
and the ALCF IRI API, and saves them to ``~/.globus/auth_tokens.json`` (written with private, ``0600``,
permissions); its flags are documented in the project's README under the standalone-script heading:

.. code-block:: shell

   python -m pip install 'globus-sdk>=3.65.0'   # prerequisite (Python 3.10+)
   git clone https://github.com/NERSC/iri-api-get-globus-token.git
   cd iri-api-get-globus-token
   python get_globus_token.py                        # both facilities: opens a Globus URL to sign in once
   python get_globus_token.py --facilities nersc     # one facility only
   python get_globus_token.py --refresh-only         # reuse/refresh saved tokens, no browser login
   python get_globus_token.py --validate-iri         # check the token against each facility's IRI API
   python get_globus_token.py --print-token          # print the access token(s); logs may expose them

One login yields both facilities' tokens in the usual case. ALCF's IRI API may require the ALCF identity to be the
primary Globus identity: a NERSC-primary account with ALCF linked underneath can get a rejected ALCF token; the
project README's troubleshooting section gives the recovery path.

The NERSC IRI and ALCF IRI access tokens are in that file's ``other_tokens``; set ``export IRI_TOKEN=<token>`` from
it (or from ``--print-token``) for the calls below. Example token file paths (comments, not commands):

.. code-block:: shell

   #   ~/.globus/auth_tokens.json                                      default location, written 0600
   #   python get_globus_token.py --token-file /path/to/auth_tokens.json   custom location, also written 0600
   #   export IRI_TOKEN=<access token from that file>                  e.g. as printed by --print-token

ALCF also ships its own client, ``alcf-tokens`` (https://pypi.org/project/alcf-tokens/), as a secondary, ALCF-only
option:

.. code-block:: shell

   pip install alcf-tokens
   alcf-tokens login iri             # once: sign in with your ALCF account
   export IRI_TOKEN=$(alcf-tokens get-token iri)

Before the first submit, check that the API accepts the token: ``GET /api/v1/account/projects`` with the
``Authorization`` header below lists your projects, and answers 401 or 403 otherwise.

Keep the token in the environment of the shell or the workflow that submits. Never write it into an inputs file, a
batch script, the run directory, a notebook's output or a repository. A token is short-lived; get a new one when a call
returns 401. Access to the IRI API may have to be enabled for your account separately from your login: if a fresh token
still gets 401 or 403, ask the facility.

Finding the Compute Resource
----------------------------

Look the resource up by name rather than copying its id, so the script follows the facility if the id changes:

.. code-block:: shell

   BASE=https://api.iri.nersc.gov            # or https://api.alcf.anl.gov
   curl -s "$BASE/api/v1/status/resources?resource_type=compute" | python3 -c '
   import json, sys
   for r in json.load(sys.stdin):
       if r["name"] != "login":
           print(r["id"], r["name"], r.get("group", ""), r["current_status"])'

The list is paged (100 resources at a time by default); asking for ``resource_type=compute`` keeps it short. At NERSC,
Perlmutter's compute nodes are the resource named ``"compute"`` (group ``perlmutter``); its login nodes are listed as a
compute resource too, as ``"login"``, and the script leaves them out. At ALCF the resources are named for the systems:
``"Polaris"`` and ``"Aurora"``.

Job Requests
------------

Each request below runs an ERF executable already built on that system, in a run directory that already holds the
inputs file and whatever it reads. Replace ``<project>`` with the project the run is charged to, ``<run_dir>`` with the
run directory, and the launcher line with what the system's documentation gives for your layout. ``duration`` is in
seconds. None of these requests has been submitted as written: each is checked against both facilities' version 1
OpenAPI documents, and ``custom_attributes``, which each facility defines for itself, against the facility's own
example or guide.

**Perlmutter (NERSC), one GPU node. Untested.** The ``gpu`` constraint places the job on GPU nodes, as the IRI
project's NERSC example does (https://github.com/doe-iri/iri-facility-api-examples/blob/main/genesis_hackathon/03_submit_gpu_job.py).

.. code-block:: json

   {
     "name": "erf-abl",
     "directory": "<run_dir>",
     "executable": "/bin/bash",
     "arguments": ["-lc", "srun -n 4 --gpus-per-task=1 ./erf_exec inputs"],
     "stdout_path": "<run_dir>/erf.out",
     "stderr_path": "<run_dir>/erf.err",
     "resources": {"node_count": 1},
     "attributes": {
       "duration": 600,
       "queue_name": "regular",
       "account": "<project>",
       "custom_attributes": {"constraint": "gpu"}
     }
   }

**Polaris (ALCF), one node. Untested.** ``filesystems`` names the file systems the job needs mounted;
``home:eagle`` is the value ALCF's IRI API documentation gives for Polaris.

.. code-block:: json

   {
     "name": "erf-abl",
     "directory": "<run_dir>",
     "executable": "/bin/bash",
     "arguments": ["-lc", "mpiexec -n 4 --ppn 4 ./erf_exec inputs"],
     "stdout_path": "<run_dir>/erf.out",
     "stderr_path": "<run_dir>/erf.err",
     "resources": {"node_count": 1},
     "attributes": {
       "duration": 600,
       "queue_name": "debug",
       "account": "<project>",
       "custom_attributes": {"filesystems": "home:eagle"}
     }
   }

**Aurora (ALCF), one node. Untested.** ALCF's IRI API documentation says to use ``"filesystems": "flare"`` for Aurora.

.. code-block:: json

   {
     "name": "erf-abl",
     "directory": "<run_dir>",
     "executable": "/bin/bash",
     "arguments": ["-lc", "mpiexec -n 12 --ppn 12 ./erf_exec inputs"],
     "stdout_path": "<run_dir>/erf.out",
     "stderr_path": "<run_dir>/erf.err",
     "resources": {"node_count": 1},
     "attributes": {
       "duration": 600,
       "queue_name": "debug",
       "account": "<project>",
       "custom_attributes": {"filesystems": "flare"}
     }
   }

Submitting and Watching
-----------------------

With the request in ``job.json`` and the resource id in ``RES``:

.. code-block:: shell

   curl -s -X POST $BASE/api/v1/compute/job/$RES \
        -H "Authorization: Bearer $IRI_TOKEN" -H "Content-Type: application/json" \
        --data @job.json

The reply is the job, with its ``id``. Version 1 has no way to make a retried submit safe: if the call times out,
check ``GET /api/v1/compute/status/$RES/$JOB`` for a job you may already have before submitting again.

Watch it with ``GET /api/v1/compute/status/$RES/$JOB`` and cancel it with ``DELETE /api/v1/compute/cancel/$RES/$JOB``,
with the same ``Authorization`` header. The same in Python, with ``requests``:

.. code-block:: python

   import json, os, time
   import requests

   base, res = "https://api.iri.nersc.gov", os.environ["RES"]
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
scheduler's job id. ERF writes its provenance into every plotfile and checkpoint (:ref:`sec:Provenance`) whichever way
the job was submitted.
