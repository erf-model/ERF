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

erftools
--------

* **An agent skill for real-data runs** -- ``skills/erf-reanalysis-data`` lets an AI coding agent find, download
  and convert ERA5, GFS or HRRR data with the tools below and write the inputs lines; this is the
  recommended way to use them.  See :ref:`sec:ERFReanalysisSkill`.
* **ERA5 and GFS to custom binary files** -- the initial state and the lateral and surface
  forcing of a run with ``erf.init_type = CustomBinary``, and the domain extents for the inputs
  file.  See the READMEs in `notebooks/era5
  <https://github.com/erf-model/erftools/tree/main/notebooks/era5>`__ and `notebooks/gfs
  <https://github.com/erf-model/erftools/tree/main/notebooks/gfs>`__, and
  :ref:`subsec:CustomBinaryRoute`.
* **HRRR to wrfinput and wrfbdy** -- ``erftools/preprocessing/hrrr.py``, with the notebook
  ``notebooks/generate_inputs_from_hrrr.ipynb``, for a run with ``erf.init_type = WRFInput``.
  This is the documented route for preparing HRRR data in ERF's own tools.
* **Static fields and land state** -- geogrid-style static fields (``erftools/geog``) and a
  Noah-MP land state (``erftools/preprocessing/noahmp_input.py``) for a ``wrfinput`` file.
* **WRF namelist to ERF inputs** -- a converter from a WRF ``namelist.input`` to an ERF
  inputs file.
* **Maps and 3-D views of HRRR forecasts** -- ``erftools.hrrr_diagnostics`` (the
  ``hrrr_diagnostics`` command) downloads HRRR for a region and a range of cycles and writes
  severe-weather maps (precipitation, CAPE, CIN, helicity, storm motion, reflectivity), GIF
  animations and, optionally, the pressure-level fields as VTK.  It writes nothing ERF reads.

:ref:`sec:WaysToStartARun` says which of these each way of starting a run needs.

Exec/Tools
----------

* ``erfcreateinput.py`` writes a commented inputs file, and the dummy files it names, for a
  chosen configuration (:ref:`sec:running`).
* ``check_erf_inputs.py`` checks an inputs file, and the files it names, before a run
  (:ref:`sec:running`).  Of a ``wrfinput``, ``wrfbdy`` or ``met_em`` file it reads only the
  header -- dimensions, attributes, variable names and times -- to check it against the inputs.
* ``build_erf_schema.py`` writes the schema of the inputs one build of ERF reads, which the
  checker can check a deck against (:doc:`InputsSchema`).
* ``erfdomainadvisor.py`` suggests the domain, base cell size and refined levels of a run
  driven by HRRR, and writes a ``namelist.wps`` and a starting inputs file
  (:ref:`sec:running`).  It reads terrain data only to check the slopes on each level; the
  inputs file and ``namelist.wps`` it writes come from its plan, not from the terrain.
* ``erf_plt_to_nc``, built from ``Source/Tools/ERF_PlotfileToNetCDF.cpp`` with
  ``ERF_ENABLE_NETCDF`` (and ``ERF_ENABLE_TOOLS``) or GNU Make in ``Exec/Tools``, converts a
  plotfile to NetCDF (:ref:`sec:Plotfiles`).
* ``erf_plotfile.py`` is a standard-library reader of single-level plotfiles, which the
  regression-check scripts in ``Tests`` use.

.. toctree::
   :maxdepth: 1

   InputsSchema

AMReX
-----

``fcompare``, ``fextrema`` and ``fextract`` compare two plotfiles, print the extrema of each
field and extract a line of data.  ERF builds them for the tests, or with
``ERF_ENABLE_FCOMPARE``.  Viewers for plotfiles are listed in :ref:`Visualization`.

Outside tools
-------------

WPS (``geogrid``, ``ungrib``, ``metgrid``) and WRF's ``real.exe`` and ``ndown.exe`` write the
``met_em``, ``wrfinput``, ``wrfbdy`` and ``wrflowinp`` files of a run started from WRF files
(:ref:`sec:Initialization`).
