.. _sec:HurricaneSimulations:

Hurricanes
==========

ERF simulates tropical cyclones from real data: started from ``wrfinput``, ``met_em`` or custom
binary files (:ref:`sec:WaysToStartARun`), and forced towards the data at the lateral boundaries
as the run goes on.  This page gives the inputs a hurricane simulation adds, whatever data it
starts from.

.. tip::

   To get the data for a hurricane case, ask an AI coding agent with erftools' agent skill:
   for example, "Set up an ERF run of Hurricane Laura from ERA5, starting 2020-08-26 00 UTC,
   with 3-hourly forcing for 72 hours."  See :ref:`sec:ERFReanalysisSkill`.

Coriolis and the ocean surface
------------------------------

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

Tracking the storm
------------------

To track the hurricane -- to get the data for plotting its track -- use the following options.
::

  erf.hurricane_tracker.output        = true
  erf.hurricane_tracker.eye_latitude  =  25.0   # deg N
  erf.hurricane_tracker.eye_longitude = -83.3   # deg E

The user must provide the approximate initial location of the hurricane in latitude and longitude format using the options ``erf.hurricane_tracker.eye_latitude`` and ``erf.hurricane_tracker.eye_longitude``.  These share the prefix of the ``hurricane_tracker`` refinement indicator below; their former names ``erf.io_hurricane_eye_tracker``, ``erf.hurricane_eye_latitude`` and ``erf.hurricane_eye_longitude`` are still accepted, with a warning. The output of tracks will be written in a folder ``Output_StormTracker/latlon`` at the same frequency
as the plot output (``erf.plot_int``).  The tracker reads the latitude and longitude of each column, so it
needs ``erf.init_type`` = WRFInput, Metgrid or CustomBinary, with or without lateral forcing.

Refinement that follows the storm
---------------------------------

A refined region can follow the storm with the reserved refinement indicator
``hurricane_tracker``, which tags the cells where the wind speed exceeds a threshold, for
example
::

  erf.refinement_indicators = "hurricane_tracker"
  erf.hurricane_tracker.field_name    = "velmag"
  erf.hurricane_tracker.value_greater = 80.0

(see :ref:`MeshRefinement`).

Examples
--------

``Exec/CanonicalTests/Hurricanes`` has complete inputs files for Hurricane Katrina on the
standard executable: several started and forced from WRF files, and
``inputs_Katrina_ERA5_CustomBinary``, started and forced from ERA5 data.  Its README says how
to get the data, and ``PythonScripts`` plots the track, the intensity, the minimum pressure and
the latent heat flux from the tracker's output.
