.. _sec:Tools:

Tools
=====

The tools used with ERF live in a few places, by what they work on:

* **erftools** (https://github.com/erf-model/erftools), a separate repository, holds the tools
  that create new files from outside data: they read reanalysis, forecast or terrain data (ERA5,
  GFS, HRRR, geographic data sets) and write the files ERF reads.  A new tool that writes ERF
  input from outside data belongs in erftools, as does one that only looks at outside data
  (maps or 3-D views of a forecast, for example).
* **Exec/Tools**, in ERF, holds the tools that work on ERF's own files: its inputs files, its
  plotfiles and its source.  A new tool that writes or checks an inputs file, or reads what ERF
  writes, belongs here.  These tools may read outside files to check them -- the headers of the
  NetCDF files an inputs file names, or terrain data to check slopes -- but they do not create
  new files from outside data.
* **AMReX** provides the tools for AMReX plotfiles, which ERF's plotfiles are.
* **Outside tools** -- WPS and WRF's ``real.exe`` and ``ndown.exe`` -- come from the WRF
  distribution.

Each tool's own documentation (a README, a notebook or the script's help) lives with the tool;
this page says where each one is and links to the pages of this guide that use it.

The sections below follow the order of a run: planning the domain, making the input data,
writing and checking the inputs file, and looking at the output.  The last section lists the
tools used by ERF's tests.  The table says where each tool is described.

+-------------------------------------+-------------+----------------------------------------------+
| Tool                                | Lives in    | Section                                      |
+=====================================+=============+==============================================+
| ``erfdomainadvisor.py`` (HRRR only) | Exec/Tools  | :ref:`sec:ToolsPlanning`                     |
+-------------------------------------+-------------+----------------------------------------------+
| ``skills/erf-reanalysis-data``      | erftools    | :ref:`sec:ToolsInputData`                    |
+-------------------------------------+-------------+----------------------------------------------+
| ERA5 and GFS to custom binary files | erftools    | :ref:`sec:ToolsInputData`                    |
+-------------------------------------+-------------+----------------------------------------------+
| HRRR to wrfinput and wrfbdy         | erftools    | :ref:`sec:ToolsInputData`                    |
+-------------------------------------+-------------+----------------------------------------------+
| Static fields and land state        | erftools    | :ref:`sec:ToolsInputData`                    |
+-------------------------------------+-------------+----------------------------------------------+
| WPS, ``real.exe``, ``ndown.exe``    | WRF         | :ref:`sec:ToolsInputData`                    |
+-------------------------------------+-------------+----------------------------------------------+
| Maps and 3-D views of HRRR          | erftools    | :ref:`sec:ToolsInputData`                    |
+-------------------------------------+-------------+----------------------------------------------+
| ``erfcreateinput.py``               | Exec/Tools  | :ref:`sec:ToolsInputsFile`                   |
+-------------------------------------+-------------+----------------------------------------------+
| WRF namelist to ERF inputs          | erftools    | :ref:`sec:ToolsInputsFile`                   |
+-------------------------------------+-------------+----------------------------------------------+
| ``check_erf_inputs.py``             | Exec/Tools  | :ref:`sec:ToolsInputsFile`                   |
+-------------------------------------+-------------+----------------------------------------------+
| ``build_erf_schema.py``             | Exec/Tools  | :ref:`sec:ToolsInputsFile`                   |
+-------------------------------------+-------------+----------------------------------------------+
| ``erf_plt_to_nc``                   | Exec/Tools  | :ref:`sec:ToolsOutput`                       |
+-------------------------------------+-------------+----------------------------------------------+
| ``fcompare``, ``fextrema``,         | AMReX       | :ref:`sec:ToolsOutput`                       |
| ``fextract``                        |             |                                              |
+-------------------------------------+-------------+----------------------------------------------+
| ``erf_plotfile.py``                 | Exec/Tools  | :ref:`sec:ToolsTesting`                      |
+-------------------------------------+-------------+----------------------------------------------+

.. _sec:ToolsPlanning:

Before the run: planning the domain of an HRRR run
--------------------------------------------------

.. note::

   ``erfdomainadvisor.py`` is only for runs started from **HRRR** data through WPS
   (``erf.init_type = Metgrid``) over the HRRR CONUS grid.  For any other start -- ERA5 or GFS
   data, a ``wrfinput`` file made another way, or an idealized case -- skip this section.

* ``erfdomainadvisor.py`` (Exec/Tools) suggests the domain, base cell size and refined levels
  of a run driven by HRRR, and writes a ``namelist.wps`` and a starting inputs file
  (:ref:`sec:running`).  It reads terrain data only to check the slopes on each level; the
  inputs file and ``namelist.wps`` it writes come from its plan, not from the terrain.

  HRRR is built into its rules, not only its defaults: the outer domain is placed on the HRRR
  grid and kept inside its edges, the base cell is capped at a third of HRRR's 3 km spacing,
  and the ``namelist.wps`` it writes reads HRRR files.  For a point outside the HRRR CONUS grid
  it only warns that HRRR cannot drive the case.  It does not plan domains for HRRR Alaska,
  ERA5 or GFS.

.. _sec:ToolsInputData:

Before the run: making the input data
-------------------------------------

A run started from reanalysis or forecast data needs files made from that data.
:ref:`sec:WaysToStartARun` says which of these tools each way of starting a run needs.
For each erftools tool the entry gives where its code is in the erftools repository and,
where there is one, the command that installing erftools (``pip install -e .`` in the
repository) puts on the path.

* **An agent skill for real-data runs** (erftools) -- ``skills/erf-reanalysis-data`` lets an
  AI coding agent find, download and convert ERA5, GFS or HRRR data with the tools below and
  write the inputs lines; this is the recommended way to use them.  See
  :ref:`sec:ERFReanalysisSkill`.
* **ERA5 and GFS to custom binary files** (erftools) -- the initial state and the lateral and
  surface forcing of a run with ``erf.init_type = CustomBinary``, and the domain extents for
  the inputs file.  Code: ``erftools/preprocessing``; commands: ``era5_to_erf`` and
  ``gfs_to_erf``.  See the READMEs in `notebooks/era5
  <https://github.com/erf-model/erftools/tree/main/notebooks/era5>`__ and `notebooks/gfs
  <https://github.com/erf-model/erftools/tree/main/notebooks/gfs>`__, and
  :ref:`subsec:CustomBinaryRoute`.
* **HRRR to wrfinput and wrfbdy** (erftools) -- for a run with ``erf.init_type = WRFInput``.
  Code: ``erftools/preprocessing/hrrr.py``, run from the notebook
  ``notebooks/generate_inputs_from_hrrr.ipynb``; there is no command.  This is the documented route for preparing HRRR data in ERF's
  own tools.
* **Static fields and land state** (erftools) -- geogrid-style static fields and a Noah-MP
  land state for a ``wrfinput`` file.  Code: ``erftools/geog`` (command: ``erf_geog``) for
  the static fields, and ``erftools/preprocessing/noahmp_input.py`` (no command) for the land
  state.
* **WPS and WRF** (outside tools) -- WPS (``geogrid``, ``ungrib``, ``metgrid``) and WRF's
  ``real.exe`` and ``ndown.exe`` write the ``met_em``, ``wrfinput``, ``wrfbdy`` and
  ``wrflowinp`` files of a run started from WRF files (:ref:`sec:Initialization`).

Not for making input, but working on the same data:

* **Maps and 3-D views of HRRR forecasts** (erftools) -- code: ``erftools/hrrr_diagnostics``;
  command: ``hrrr_diagnostics``.  It downloads HRRR for a region and a range of cycles and writes
  severe-weather maps (precipitation, CAPE, CIN, helicity, storm motion, reflectivity), GIF
  animations and, optionally, the pressure-level fields as VTK.  It writes nothing ERF reads.

.. _sec:ToolsInputsFile:

Before the run: writing and checking the inputs file
----------------------------------------------------

* ``erfcreateinput.py`` (Exec/Tools) writes a commented inputs file, and the dummy files it
  names, for a chosen configuration (:ref:`sec:running`).
* **WRF namelist to ERF inputs** (erftools) -- a converter from a WRF ``namelist.input`` to an
  ERF inputs file.  Code: ``erftools/wrf/inputdeck.py``; command: ``wrf_namelist_to_erf``.
* ``check_erf_inputs.py`` (Exec/Tools) checks an inputs file, and the files it names, before a
  run (:ref:`sec:running`).  Of a ``wrfinput``, ``wrfbdy`` or ``met_em`` file it reads only
  the header -- dimensions, attributes, variable names and times -- to check it against the
  inputs.
* ``build_erf_schema.py`` (Exec/Tools) writes the schema of the inputs one build of ERF reads,
  which the checker can check a deck against (:doc:`InputsSchema`).

.. toctree::
   :maxdepth: 1

   InputsSchema

.. _sec:ToolsOutput:

After the run: looking at and converting the output
---------------------------------------------------

* ``erf_plt_to_nc`` (Exec/Tools), built from ``Source/Tools/ERF_PlotfileToNetCDF.cpp`` with
  ``ERF_ENABLE_NETCDF`` (and ``ERF_ENABLE_TOOLS``) or GNU Make in ``Exec/Tools``, converts a
  plotfile to NetCDF (:ref:`sec:Plotfiles`).
* ``fcompare``, ``fextrema`` and ``fextract`` (AMReX) compare two plotfiles, print the extrema
  of each field and extract a line of data.  ERF builds them for the tests, or with
  ``ERF_ENABLE_FCOMPARE``.
* Viewers for plotfiles are listed in :ref:`Visualization`.

.. _sec:ToolsTesting:

For tests and development
-------------------------

* ``erf_plotfile.py`` (Exec/Tools) is a standard-library reader of single-level plotfiles,
  which the regression-check scripts in ``Tests`` use.
* ``fcompare`` (AMReX, above) compares the plotfiles of the regression tests with their
  benchmarks.
