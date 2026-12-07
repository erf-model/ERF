 .. role:: cpp(code)
    :language: c++

.. _AgenticWorkFlow:

ERF Agentic Workflow
====================

NOTE: This section is a work in progress and will be continually updated as appropriate.

`AMReX-Agent <https://github.com/AMReX-Codes/amrex-agent>`_ is an agentic AI workflow for amrex-based
simulation codes. Since ERF is based upon the AMReX library, one may utilize the AMReX-Agent software to
automate ERF simulations and postprocess results. Here, we provide a brief overview of how to utilize
the AMReX-Agent code but refer the interested readers to the `ERF agent demo <https://github.com/AMReX-Codes/amrex-agent/tree/development/demo/erf>`_ for more details.


Basic Set up
------------

1. Clone the ``AMReX-Agent`` software

.. code-block:: bash

   git clone --recursive https://github.com/AMReX-Codes/amrex-agent.git
   cd amrex-agent
   git checkout 6e77ca3

2. Set up your API key

.. code-block:: bash

   export CBORG_API_KEY=<your_key_name>

3. Clone ``ERF`` and export the path (recommended to add export to .bashrc)

.. code-block:: bash

    git clone https://github.com/erf-model/ERF.git --recursive
    export ERF_REPO_PATH=<path_to_ERF>

4. Set up the environment

.. code-block:: bash

   conda env create -f environment.yaml
   conda activate amrex-agent-dev

5. Build ERF schemas and indices

.. code-block:: bash

   bash demo/setup_demo_database.sh --code erf --force-rebuild

.. NOTE: Startup preflight does not block on ERF pin mismatch when local schema
   and FAISS artifacts are valid for the current ERF commit. The pinned commit in
   ``.dependencies.json`` remains the recommendation for reproducible shared runs.

6. Prompt the ``AMReX-Agent``. Example here requests a local simulation that runs a 2D squall line with 4 ranks and plots the cloud water

.. code-block:: bash

   python amrex_agent.py --run_ntasks 4 --indexing-strategy simple --inputs-file-strategy llm_compare \
   --json --prompt "Run a 2D squall line simulation with Kessler microphysics, open x boundaries, \
   and HO outflow aloft. Run the simulation for 10000 steps and visualize the cloud water."


.. _sec:ERFReanalysisSkill:

Setting up a real-data run with an agent skill
----------------------------------------------

The recommended way to get ERA5, GFS or HRRR data for an ERF run is to let an AI coding agent
do it with erftools' agent skill,
`erf-reanalysis-data <https://github.com/erf-model/erftools/tree/main/skills/erf-reanalysis-data>`_.
An `Agent Skill <https://agentskills.io>`_ is a set of instructions that an agent such as
Claude Code, Codex, Cursor or Gemini CLI loads when a request calls for it.  The skill follows
the ways to start a run documented in :ref:`sec:WaysToStartARun` and uses erftools' own
commands, so the agent does what these pages describe, without the steps being done by hand.

Given a case -- the date and time, the region, how long the run is, and whether terrain or land
matter -- the agent:

* chooses the route in the order of :ref:`subsec:ChoosingARealDataStart` and the data source
  (ERA5 from NCAR or the Copernicus CDS, GFS, or HRRR);
* checks that the data exist for the dates asked, estimates the download size, and asks before
  a large download;
* downloads and converts the data with ``era5_to_erf`` or ``gfs_to_erf``, or, for WPS, gets the
  GRIB files and runs ``Exec/Tools/erfdomainadvisor.py`` for an HRRR case;
* checks the files it wrote, and gives the lines of the inputs file that connect ERF to them,
  with every value it could not fill marked for you.

The rest of the inputs file (the mesh, the time step and the physics) is yours; start from one
of the examples the skill names.

To install it, with erftools cloned and installed (``pip install "erftools[grib]"``), link the
skill into your agent's skills directory:

.. code-block:: bash

   ln -s "$PWD/skills/erf-reanalysis-data" ~/.claude/skills/erf-reanalysis-data    # Claude Code
   ln -s "$PWD/skills/erf-reanalysis-data" ~/.agents/skills/erf-reanalysis-data    # Codex, Cursor, Gemini CLI

Then ask in your own words, for example: "Set up an ERF run of Hurricane Laura from ERA5,
starting 2020-08-26 00 UTC, with 3-hourly forcing for 72 hours."  erftools'
`skills/README.md <https://github.com/erf-model/erftools/blob/main/skills/README.md>`_ says more.
