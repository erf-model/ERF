
.. _sec:ReanalysisData:

Driving ERF with reanalysis and forecast data
==============================================

Introduction
-------------

ERF can be driven by reanalysis or forecast data: started from them and forced towards them at
the lateral boundaries and the top of the domain as the run goes on.  This page describes doing
so with ERA5 and GFS data, which the Python tools in erftools turn into custom binary files
(``erf.init_type = CustomBinary``), and the inputs a hurricane simulation adds, whatever data it
starts from.

A run driven by WRF files instead (``wrfinput``, ``wrfbdy``, ``wrflowinp``, from WPS and WRF's
``real.exe``, or from erftools for HRRR) is set up as described in :ref:`sec:Initialization`;
:ref:`sec:WaysToStartARun` lists every way to start a real-data run and the tools each needs.

.. _sec:HurricaneSimulations:

Hurricane simulations
---------------------

A hurricane simulation needs the Coriolis force with the latitude of each column, which a
``wrfinput``, ``met_em`` or custom binary file gives:
::

    erf.use_coriolis      = true
    erf.coriolis_3d       = true
    erf.variable_coriolis = true   # the default for erf.init_type = CustomBinary

The storm takes its heat and moisture from the ocean through the surface layer, so the bottom
boundary should be a surface layer (``zlo.type = "surface_layer"``) with a sea-surface
temperature: from a ``wrflowinp`` file (``erf.nc_low_file``) for a WRFInput run, or from the
reanalysis surface files (:ref:`subsec:CustomBinarySurfaceForcing`), for a run started from any
data.

To track the hurricane -- to get the data for plotting its track -- use the following options.
::

  erf.hurricane_tracker.output        = true
  erf.hurricane_tracker.eye_latitude  =  25.0   # deg N
  erf.hurricane_tracker.eye_longitude = -83.3   # deg E

The user must provide the approximate initial location of the hurricane in latitude and longitude format using the options ``erf.hurricane_tracker.eye_latitude`` and ``erf.hurricane_tracker.eye_longitude``.  These share the prefix of the ``hurricane_tracker`` refinement indicator below; their former names ``erf.io_hurricane_eye_tracker``, ``erf.hurricane_eye_latitude`` and ``erf.hurricane_eye_longitude`` are still accepted, with a warning. The output of tracks will be written in a folder ``Output_StormTracker/latlon`` at the same frequency
as the plot output (``erf.plot_int``).  The tracker reads the latitude and longitude of each column, so it
needs ``erf.init_type`` = WRFInput, Metgrid or CustomBinary, with or without lateral forcing.

A refined region can follow the storm with the reserved refinement indicator
``hurricane_tracker``, which tags the cells where the wind speed exceeds a threshold, for
example
::

  erf.refinement_indicators = "hurricane_tracker"
  erf.hurricane_tracker.field_name    = "velmag"
  erf.hurricane_tracker.value_greater = 80.0

(see :ref:`MeshRefinement`).

``Exec/CanonicalTests/Hurricanes`` has complete inputs files for Hurricane Katrina on the
standard executable: several started and forced from WRF files, and
``inputs_Katrina_ERA5_CustomBinary``, started and forced from ERA5 data.  Its README says how
to get the data, and ``PythonScripts`` plots the track, the intensity, the minimum pressure and
the latent heat flux from the tracker's output.

ERA5 and GFS data
-----------------
This section describes driving ERF with ERA5 or GFS data.  For a complete example, see
``Exec/CanonicalTests/Hurricanes/InputFiles/Katrina/inputs_Katrina_ERA5_CustomBinary`` and the
README of ``Exec/CanonicalTests/Hurricanes``.

1. Follow the steps in the ``erftools`` directory to generate the initial condition and boundary
   condition files.

   - For ERA5 data see the README section `here <https://github.com/erf-model/erftools/tree/main/notebooks/era5>`__.
   - For GFS data see the README section `here <https://github.com/erf-model/erftools/tree/main/notebooks/gfs>`__.

2. From the step above, copy the ``Output/ERA5Data_3D`` (``Output/GFSData_3D`` for GFS) directory to the directory
   where ERF will be run. This is the boundary data for the lateral forcing of large-scale meteorology. Set the
   inputs option ``erf.custom_binary.boundary_data_dir = ERA5Data_3D``.

3. The Python script also outputs the domain size to be used in the ``inputs`` file for the ERF run.
   For example::

       geometry.prob_lo  =  -2593434.0 -2065213.0 0.0
       geometry.prob_hi  =   2593434.0  2328015.0 25000.0

4. Copy the initial condition file to the ERF run directory. This can be the first file in the
   ``erf.custom_binary.boundary_data_dir``. It can also be a file that was generated at the same time as the first file in
   ``erf.custom_binary.boundary_data_dir``. For example, the initial condition can be from ERA5 data, but the
   boundary data can be from GFS data. However, the initial condition and the very first file in
   ``erf.custom_binary.boundary_data_dir`` should correspond to the same date and geographical area.

5. Run ``erf_exec`` with ``erf.init_type = CustomBinary`` and ``erf.custom_binary.init_file`` naming
   the initial-condition file.  :ref:`sec:WaysToStartARun` compares this route with the other
   ways to start a real-data run.

.. _subsec:CustomBinaryFileOrder:

How ERF times the boundary and surface files
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Nothing inside a boundary or surface file records its time.  ERF takes every file ending in
``.bin`` in ``erf.custom_binary.boundary_data_dir`` (and, for the surface data, in
``erf.custom_binary.surface_data_dir``), sorts the names in alphabetical order, and treats the
file in position *i* as the data at *i* × ``erf.custom_binary.data_interval_in_hrs`` after the
start of the run.  So:

* the names must sort in time order (the erftools writers put the date and time in the name
  in a form that does);
* the files must be evenly spaced by ``erf.custom_binary.data_interval_in_hrs``, with none
  missing, and the first must be at the start of the run;
* each folder must hold no other ``.bin`` files, for example from another source or another
  date.

erftools ends each name with the time of its data, ``YYYY_MM_DD_HH_MM.bin`` (ERA5), or
``YYYY_MM_DD_HH_MM_FFF.bin`` with ``FFF`` the forecast hour from that time (GFS).  The first time
ERF lists a folder it reads these times, and stops if two consecutive files are not
``erf.custom_binary.data_interval_in_hrs`` apart -- a file missing, a stray file, or files of two
sources -- naming the two files.  For ``erf.init_type = CustomBinary`` it also stops if the first
file of a folder is not at the time of the initial state, ``erf.custom_binary.init_file``.  If a
name does not end in such a time, these checks are skipped with a warning, and a file out of place
shifts every later time without an error.  ERF also stops if a folder has no ``.bin`` file, or too
few to cover the current time.

.. _subsec:CustomBinarySurfaceForcing:

Surface forcing
~~~~~~~~~~~~~~~

With ``erf.custom_binary.surface_forcing = true`` the surface layer takes the sea-surface temperature and
the land-sea mask from the surface files erftools writes for ERA5 (``Output/ERA5Data_Surface``),
in the folder ``erf.custom_binary.surface_data_dir``.  The files are timed like the boundary files
(:ref:`subsec:CustomBinaryFileOrder`), one every ``erf.custom_binary.data_interval_in_hrs``, and the SST is
interpolated in time between them.  It is used as the SST of a ``wrflowinp`` file is: the bottom
boundary must be a surface layer (``zlo.type = "surface_layer"``), which computes the fluxes
over water from it.  The files also hold surface heat fluxes and a friction velocity, which ERF
does not use.  The SST cannot also come from a ``wrflowinp`` file (``erf.nc_low_file``).

A cell is land where the file's land fraction exceeds one half.  Where the run has no land mask of
its own, this mask replaces ``erf.is_land``.  A run started from a ``wrfinput`` or ``met_em`` file
(``erf.init_type = WRFInput`` or ``Metgrid``) keeps that file's mask, which matches its terrain
and land fields, and compares the surface files' mask with it when each level's surface layer is
made: ``erf.custom_binary.mask_check`` says what a disagreement does -- ``abort`` (the default)
stops the run, ``warn`` reports the counts and goes on, and ``off`` skips the check.

The run stops if a cell its mask calls water has no SST between 200 K and 350 K, for example
where a land value has been mixed into a coastal cell.

.. _subsec:CustomBinaryForcingAnyStart:

Forcing a run started from other data
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The lateral forcing (``erf.custom_binary.lateral_forcing``) and the surface forcing
(``erf.custom_binary.surface_forcing``) work with any ``erf.init_type``, not only
``CustomBinary``: for example a run started from a ``wrfinput`` file, which brings its terrain and
land fields, can be forced by ERA5 data.  Such a run must not also take the real-data lateral
boundary conditions of a ``wrfbdy`` or ``met_em`` file: set ``erf.use_real_bcs = false``.  The
custom binary files hold one height per level, so over terrain the data below the lowest level
take the values of that level.

The following are the inputs for a run driven by ERA5 or GFS data.

.. code-block:: cpp

    // If using era5 or gfs data to initialize
    // and for boundary forcing
    erf.init_type = "CustomBinary"
    // Initial condition filename -
    // obtained from running the python script
    // with the inputs file specifying the date and
    // geographical area
    erf.custom_binary.init_file = "ERF_IC_2025_08_18_00_00_000.bin"

    // Boundary conditions
    geometry.is_periodic = 0 0 0
    xlo.type = "Outflow"
    xhi.type = "Outflow"
    ylo.type = "Outflow"
    yhi.type = "Outflow"
    zlo.type = "surface_layer"
    zhi.type = "SlipWall"

    // Lateral forcing with reanalysis/forecast data
    erf.custom_binary.boundary_data_dir = "ERA5Data_3D"
    // Time interval in hours between the boundary
    // data files
    erf.custom_binary.data_interval_in_hrs = 3.0
    erf.custom_binary.lateral_forcing = true
    // Sponge strength
    erf.custom_binary.lateral_sponge_strength = 0.3
    // Sponge length of 144 km (for eg.)
    erf.custom_binary.lateral_sponge_length = 144000

    // Sponge damping for top of domain
    // to absorb reflections
    erf.custom_binary.zhi_sponge_damping = true
    // Sponge strength
    erf.custom_binary.zhi_sponge_strength = 0.3
    // Sponge length of 5 km
    erf.custom_binary.zhi_sponge_length = 5000.0

    // SST and land-sea mask of the surface layer
    // from the surface files
    erf.custom_binary.surface_forcing = true
    erf.custom_binary.surface_data_dir = "ERA5Data_Surface"

For a hurricane simulation, add the inputs of :ref:`sec:HurricaneSimulations`.
