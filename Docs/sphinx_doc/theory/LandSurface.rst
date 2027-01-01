.. _sec:LandSurfaceModels:

Land Surface Models
===================

Over land, the lower boundary of the atmosphere is set by a land-surface model.  Each column's
model evolves the state of the ground (its skin and soil temperatures and moisture, and for
Noah-MP its vegetation and snow) and returns the sensible-heat, latent-heat and momentum fluxes
at the surface.  Those fluxes reach the atmosphere only through the surface layer
(:ref:`sec:surface_layer`), so a land-surface model needs ``zlo.type = "surface_layer"``.

The land-surface model is chosen with ``erf.land_surface_model``:

* ``None`` (the default): no land-surface model.  The surface layer's own surface temperature
  and moisture, from the inputs or the initial data, apply.
* ``SLM``: the Simplified Land Model, part of the standard build (:ref:`SLM`).
* ``NOAHMP``: the Noah-MP land surface model, which needs a build with Noah-MP
  (`Noah-MP`_ below, and :ref:`CouplingToNoahMP` for how ERF and Noah-MP are coupled).

The two-stream radiation model has a third way to evolve the land surface, a force-restore
surface energy balance of its own (:ref:`Radiation`).  :ref:`sec:ForceRestoreVsSLMNoahMP`
compares the three.  The land-surface fields can be written to the 2-D plotfile
(:ref:`sec:LandSurfaceDiagnostics`), and :ref:`inputs-land-surface-model` lists the inputs.

.. toctree::
   :maxdepth: 1

   ../SLM

.. _sec:NoahMPModel:

Noah-MP
-------

Noah-MP (Noah with multi-parameterization options) is a community land surface model used in
many weather and climate models, among them WRF, MPAS and HRLDAS.  It represents the soil, the
snowpack, the vegetation canopy and the groundwater of each column, and offers several
alternative parameterizations for many of its processes: canopy stomatal resistance, soil
moisture stress, runoff, frozen soil, radiative transfer through the canopy, snow albedo, the
partition of precipitation between rain and snow, and others.  ERF uses the refactored Noah-MP
(version 5), whose physics and options are described by He et al. (2023a) and in its technical
documentation (He et al., 2023b).  The options are chosen in ``namelist.erf`` (see below); the
sample file sets each ``*_OPTION`` explicitly.

Running with Noah-MP
~~~~~~~~~~~~~~~~~~~~

ERF built with Noah-MP (:ref:`CouplingToNoahMP`) uses it when the inputs file sets

.. code-block:: bash

    erf.land_surface_model = "NOAHMP"

Noah-MP runs WRF's driver, and that driver reads three files from the run directory:

- ``namelist.erf`` -- the driver's physics options and timestep, and the name of its land setup
  file (``ERF_SETUP_FILE_01`` for level 0, ``ERF_SETUP_FILE_02`` and ``_03`` for levels 1 and 2;
  there is no fourth). A sample is provided: :download:`namelist.erf <../namelist.erf>`.
- ``NoahmpTable.TBL`` -- the parameter table (:download:`NoahmpTable.TBL <../NoahmpTable.TBL>`).
- the **land setup file** itself, a wrfinput-format NetCDF file carrying the WRF grid attributes
  and the land-surface fields (vegetation and soil type, soil temperature and moisture, and so
  on).

The land state comes from that setup file whatever ERF's own ``erf.init_type`` is, so the
atmosphere need not come from WRF: a run initialized from ``erf.init_type = "input_sounding"``
can use Noah-MP as long as a setup file is supplied. For an idealized case a small synthetic
setup file can be written as CDL text and turned into NetCDF with ``ncgen -o wrfinput_d01
<file>.cdl``; it needs the WRF global attributes and the land fields Noah-MP reads.

.. _subsec:NoahMPSetupFile:

**The setup file of a run started from WRF or met_em files.** For a run started from a
``wrfinput`` file (``erf.init_type = WRFInput``), the setup file should be that same file, so
that Noah-MP's land state and ERF's terrain and land mask come from one source.  Leave
``ERF_SETUP_FILE_01`` out of ``namelist.erf`` and ERF gives Noah-MP the file named by

.. code-block:: bash

    # inputs
    erf.nc_init_file_0 = "wrfinput_d01"

and likewise ``erf.nc_init_file_1`` for a refined level with its own file, where
``ERF_SETUP_FILE_02`` is left out; ERF says at startup which file each level takes.  A
``namelist.erf`` that does name a setup file is followed.  ERF warns at startup when that file
differs from ``erf.nc_init_file_<lev>``; a different file is allowed, for example a land state
spun up separately, but its land mask must then agree with ERF's (see below).  Noah-MP cannot yet start from ``met_em`` files (issue
`#5514 <https://github.com/erf-model/ERF/issues/5514>`__): a run with ``erf.init_type =
Metgrid`` needs a ``wrfinput`` file as Noah-MP's setup file, or can use SLM, which builds its
land state from the ``met_em`` files.

On a refined run, level 0 always runs the land model. A finer level runs it only if it has a
land setup file of its own; otherwise it takes its land state from level 0, interpolated, every
step, and the radiation written to its own inputs goes unused. Which levels have a file:

- a run initialized from WRF or metgrid files: a level with ``erf.nc_init_file_<lev>``, which also
  supplies that level's atmosphere;
- any other run (``input_sounding``, a custom problem): a level for which ``namelist.erf`` names
  ``ERF_SETUP_FILE_02`` (level 1) or ``ERF_SETUP_FILE_03`` (level 2).

ERF prints which applies to each finer level at start-up. A nested setup file covers that level's
refined region, on its cells: the WRF global attributes ``I_PARENT_START`` and
``J_PARENT_START`` give the parent cell (1-based) its first cell lies in, and
``PARENT_GRID_RATIO`` the refinement ratio, which must match the run's. A level that runs the
land model on its own file keeps its soil state on its grids, so ERF stops if a regrid would
rebuild them: keep that level's refinement region fixed.

The nested file must agree with its parent about which cells are land. ERF does not read that
file itself: outside a run initialized from WRF or metgrid files a finer level has no
``erf.nc_init_file_<lev>``, so its land mask, land type and soil type are interpolated from
level 0 (``Interp2DArrays``) while Noah-MP integrates on the surface its own setup file
describes. A cell the nested file marks as water (``XLAND = 2``) inside a land parent would
therefore give Noah-MP a water column while the surface layer, which reads the interpolated
mask to pick the roughness and the land or water flux branch, still treats it as land.

ERF therefore compares the two masks at startup, on every level that runs Noah-MP on its own
setup file. A cell is land to ERF if its land mask (``erf.is_land``, or ``LANDMASK`` of the file
that initializes the level) is 1, and to Noah-MP if its setup file's ``XLAND`` is 1 and it is
not sea ice (``SEAICE``). ERF counts the cells where they disagree, of each kind, and names the
first few. The same check catches a level-0 setup file that does not match ``erf.nc_init_file_0``
or the ``met_em`` files, and an idealized run whose ``erf.is_land`` does not match its setup
file's coastline. By default a disagreement stops the run; ``erf.noahmp_mask_check = warn``
prints it and continues, and ``off`` skips the check.

Sea ice is counted on its own. real.exe writes sea ice in a ``wrfinput`` for Noah or Noah-MP
as ice-category land with ``SEAICE = 1`` (``LANDMASK = XLAND = 1``), so ERF calls such a cell
land while Noah-MP skips it. WRF gives these cells to its sea-ice scheme; ERF has no sea-ice
surface yet (`#5528 <https://github.com/erf-model/ERF/issues/5528>`__), so no surface fluxes
are computed there. The check names them as sea ice, since no change to the land mask fixes
them; ``warn`` runs the case with those cells unforced.

Noah-MP also needs:

- **Radiation.** Noah-MP integrates on the downwelling shortwave, downwelling longwave and solar
  zenith angle a radiation model writes for it. ``erf.radiation_model = "RRTMGP"`` and
  ``erf.radiation_model = "TwoStream"`` do so; the two-stream model writes the broadband
  downwelling fluxes at the surface and the cosine of the zenith angle every step, on every level
  (see :ref:`sec:TwoStreamLandForcing`). Under any other choice (including none) those inputs are replaced
  with zero, so the land surface receives no radiative forcing, and ERF warns once at start-up
  and once when it first sees them missing. Zero longwave is a 0 K sky, so the surface cools
  quickly: on a small idealized grassland patch the skin temperature falls from 300 K to about
  252 K in one land hour. With RRTMGP or TwoStream, inputs still missing on the first land step
  mean the coupling did not reach that level (RRTMGP does not solve on a fine level that is a
  nested patch), and ERF stops with a message instead of running on zero.
  On static terrain-following grids, RRTMGP and TwoStream can apply
  ``erf.topo_shading``, ``erf.if_building_shading``, and ``erf.slope_rad``
  before supplying Noah-MP's broadband shortwave forcing. Diffuse shortwave,
  longwave, and the original solar zenith cosine are preserved. RRTMGP updates
  the correction with its radiation interval; TwoStream updates its ray-traced
  masks at ``erf.shading_update_interval`` and its forcing every sweep. See
  :ref:`inputs-topographic-radiation` for controls and
  :ref:`sec:Plotfile2DTopographicRadiation` for diagnostic outputs.
- **A surface layer.** The land model's fluxes reach the atmosphere only through the surface
  layer, so a ``surface_layer`` boundary is needed (``zlo.type = "surface_layer"``); without one
  ERF warns that the fluxes will not be applied. The surface layer in turn needs a diffusive
  closure.

.. _sec:NoahMPTimestep:

To improve computational efficiency, the Noah-MP timestep, specified via ``NOAH_TIMESTEP``
in the **namelist.erf** file, may be set larger than the ERF timestep to allow subcycling
in time. For example, if an 4s timestep is utilized for ERF and a 40s timestep is utilized for
Noah-MP, then Noah-MP will be updated every 10 steps.

The reverse is not allowed. Noah-MP advances at most one ``NOAH_TIMESTEP`` per ERF step, so an
ERF timestep longer than ``NOAH_TIMESTEP`` would leave the land surface falling further behind the
atmosphere every step. ERF stops with a message if the ERF timestep exceeds it.

.. _sec:ForceRestoreVsSLMNoahMP:

Comparison with SLM and Noah-MP
-------------------------------

ERF has three ways to evolve the land surface: the force-restore balance of the two-stream
radiation model (:ref:`Radiation`), the Simplified Land Model (:ref:`SLM`) and Noah-MP
(:ref:`sec:NoahMPModel`). The table lists
what each represents in ERF today. The last column states what the simpler models leave out.
Force-restore keys carry the ``erf.radiation.`` prefix and SLM keys the ``slm.`` prefix; other
keys are written in full.

.. list-table::
   :header-rows: 1
   :widths: 13 22 22 22 21

   * - Aspect
     - Force-restore
     - SLM
     - Noah-MP
     - Limitation
   * - Selection and build
     - ``seb_prognostic_enable`` (it also turns on ``seb_enable`` and ``seb_diagnostic_enable``),
       with ``erf.radiation_model = TwoStream``. ``seb_enable`` or ``seb_diagnostic_enable``
       alone only reports the balance; the skin does not evolve. Part of the standard build.
     - ``erf.land_surface_model = SLM``. Part of the standard build; needs a moisture model.
     - ``erf.land_surface_model = NOAHMP``. Needs ``-DERF_ENABLE_NOAHMP=ON`` (Fortran, NetCDF,
       parallel NetCDF) and, in the run directory, ``namelist.erf``, ``NoahmpTable.TBL`` and a
       land setup file.
     - The ``seb_*`` keys are read only with the two-stream radiation model. With any other
       model they are ignored without a message, except ``seb_init_*_from_file``, which abort.
       Force-restore is an alternative to a land model, not an addition: with SLM or Noah-MP the
       balance's skin does not evolve, and its hydrology and file initialization abort.
   * - Soil column
     - One surface layer (``seb_moisture_layer_depth_m``, 0.1 m), restored toward a deep
       temperature. An optional deep water reservoir (``seb_deep_prognostic_enable``,
       ``seb_deep_layer_depth_m``, 1.0 m).
     - ``slm.nsoil`` layers (default 7) with temperature and soil wetness in each.
       ``slm.soil_dz`` is required for an idealized run; real cases take the file's layers.
     - ``erf.lsm_nsoil`` layers (default 4, must equal ``NSOIL`` in ``namelist.erf``) with
       temperature, total water and liquid water in each.
     - Force-restore has no soil temperature profile. The deep temperature is
       ``seb_t_deep_default`` (300 K), reset every step, unless the deep reservoir is on or
       ``seb_init_t_deep_from_file`` reads ``TMN``.
   * - Surface temperature
     - Force-restore equation, explicit, one step per ERF step, with one bulk heat capacity
       (``seb_surface_heat_capacity``, 2.0e4 J/m²/K, or from ``seb_soil_type``), or with
       ``seb_heat_capacity_from_soil_water`` one per column from its soil and deep water at
       every step. With
       ``seb_prognostic_enable``, clamped after each step to [``seb_prognostic_t_min_k``,
       ``seb_prognostic_t_max_k``] = [200, 340] K without a message; the upper bound is not applied
       under snow.
     - Ground-skin energy balance solved by Newton iteration (at most 5 iterations, each change
       capped at 5 K, tolerance 0.01 K), with a separate canopy temperature. Running out of
       iterations does not stop the run; a non-finite residual does.
     - Noah-MP's energy balance over vegetated and bare parts of the cell, every
       ``NOAH_TIMESTEP`` (required in ``namelist.erf``).
     - No check that the explicit force-restore step is stable. With skin coupling, a wet surface
       and the default heat capacity, the step must stay below about 80 s; usual ERF steps are far
       below that.
   * - Sensible and latent heat
     - From the surface layer (``seb_turbulent_flux_source = surface_layer``, default) or from
       ``seb_hfx_default`` / ``seb_lh_default`` (``defaults``). The skin temperature reaches the
       surface layer only with ``seb_surface_layer_uses_skin``; the skin moisture only with
       ``seb_surface_layer_uses_moisture``.
     - SLM's own bulk Monin-Obukhov fluxes. On land the surface layer rebuilds
       :math:`u_*`, :math:`\theta_*` and :math:`q_*` from them. SLM's surface temperature always
       reaches the surface layer.
     - Noah-MP's fluxes, used by the surface layer in the same way. Noah-MP's skin temperature
       sets the surface-layer temperature only with
       ``erf.most.use_lsm_skin_temperature = true`` (default false).
     - With ``seb_surface_layer_uses_skin = false`` (default) the balance does not change the
       atmosphere; it only reports a skin temperature.
   * - Radiation
     - Broadband. The two-stream fluxes enter only with ``seb_use_radiation_fluxes = true``;
       otherwise ``seb_sw_flux_default`` and ``seb_lw_flux_default`` (both 0). Broadband
       albedo and emissivity.
     - Visible and near-infrared, direct and diffuse, from RRTMGP,
       ``slm.rad_input_file``, or the two-stream model's gray-band partition.
     - ``SWDOWN``, ``GLW`` and ``COSZEN`` from RRTMGP or the two-stream model.
     - With the defaults the force-restore balance gets no radiation. SLM run without RRTMGP or
       a radiation file gets zero radiation and no warning.
   * - Soil water and evaporation
     - One surface water content with a soil-water factor between wilting point and field
       capacity. With ``seb_vegetation_type`` and ``seb_soil_type``, canopy (Jarvis, or
       Ball-Berry with ``seb_stomatal_resistance = ball_berry``) and soil resistances from Noah-MP's tables;
       soil under the canopy with ``seb_soil_under_canopy``.
     - Water in each layer, moved by an implicit (Thomas algorithm) diffusion and gravity solve.
       The bottom is closed except for water above saturation.
     - Noah-MP's soil water, runoff and groundwater options, set in ``namelist.erf``.
     - Force-restore has one water bucket. SLM has no gravity drainage
       out of the bottom layer below saturation.
   * - Precipitation and runoff
     - ``seb_precipitation_source = microphysics`` (default ``none``). Runoff above saturation;
       optional drainage (``seb_drainage_enable``).
     - Microphysics surface precipitation, canopy interception, infiltration, and pond runoff
       above ``slm.mws_mx0``.
     - Microphysics surface precipitation. Runoff is computed but not routed in ERF.
     - Without microphysics none of the three gets precipitation.
   * - Vegetation
     - Optional ``seb_vegetation_type`` (MODIS 1-20 except 13, 15-17 and 20), ``seb_vegetation_fraction``,
       ``seb_leaf_area_index`` and, with ``seb_soil_under_canopy``, ``seb_stem_area_index``. Optional water on the leaves (``seb_canopy_interception``: rain, dew, drip). No canopy temperature.
     - ``slm.landtype0`` (MODIS 0-16) and ``slm.LAI0``, or the file's land use and ``LAI``.
       Jarvis stomata, canopy temperature, interception.
     - Canopy from ``NoahmpTable.TBL``. Stomata Ball-Berry (option 1, default) or Jarvis
       (option 2); optional dynamic vegetation.
     - SLM's defaults (``slm.landtype0 = 16``, ``slm.LAI0 = 0``) give bare soil.
   * - Snow and frozen soil
     - Optional single snow bucket (``seb_snow_enable``, default false),
       with optional snow density, albedo ageing and snow heat capacity
       (``seb_snow_ageing_enable``, default false; Douville et al. 1995, Sec. 2.2) and
       masking of the snow by the canopy (``seb_snow_canopy_masking``, default false;
       their Eqs. 20-23; needs ``seb_deep_prognostic_enable``) and sublimation of the
       snow-covered part at the potential rate (``seb_snow_direct_sublimation``, default
       false).
       Optional soil ice in two reservoirs with its latent heat
       (``seb_soil_freezing_enable``, default false; Boone et al. 2000).
     - No snow. No latent heat of soil freezing; no water moves between a frozen layer and its
       neighbor. Stops if the canopy of a vegetated cell is at or below 273.15 K.
     - Several snow layers (``NSNOW``); frozen soil and supercooled water.
     - Force-restore snow has no density, heat capacity or aging and no vegetation masking.
   * - Water and sea ice
     - Columns with land mask 0 (``LANDMASK`` or ``erf.is_land``) and building footprints are
       skipped. No sea-ice test.
     - Cells whose land-use category is water (0, 17 or lake) are skipped; SLM sets this mask
       itself.
     - Cells the driver does not process (open water, sea ice) are skipped.
     - None of the three models a lake, ocean or sea-ice surface; the surface layer's own
       values apply there.
   * - Initial state
     - ``erf.rad_t_sfc`` and the ``seb_*_default`` values, or ``TSK`` / ``SKINTEMP``
       (``seb_init_skin_from_file``), ``TMN`` (``seb_init_t_deep_from_file``, WRFInput only)
       and ``SMOIS`` (``seb_init_soil_moisture_from_file``, WRFInput only).
       Albedo and emissivity per column from ``ALBBCK`` and ``EMISS``
       (:ref:`sec:TwoStreamSurfaceMaps`, WRFInput only).
       All need ``seb_prognostic_enable``; a restart uses the checkpoint
       (:ref:`sec:TwoStreamForceRestoreSpinUp`).
     - Uniform ``slm.*`` values, WRFInput or metgrid.
     - A wrfinput-format setup file per level, named in ``namelist.erf``.
     - --
   * - Mesh refinement
     - Runs on every level whose boxes span the domain in z, and on a nest whose boxes all start
       on the ground; any other level keeps the values it was built with. New and regridded levels are filled from the coarser level, and
       kept cells retain their values. With two-way coupling a fine level is averaged down (land
       columns only when water is present).
     - Runs on every level. New and regridded levels are interpolated from the coarser level
       (land and water separately), and kept cells retain their state. No average-down.
       Restart and regrid are tested on two levels.
     - Levels 0 to 2 can run their own driver with their own setup file; other levels take
       level 0's fields. No average-down. Level 0 cannot be remade (this stops a restart with
       ``erf.regrid_level_0_on_restart``, or with more ranks than level-0 boxes), and a level with
       its own driver cannot be regridded.
     - --
   * - GPU
     - Runs on the device.
     - Runs on the device.
     - Runs on the host (Fortran); fields are copied through pinned memory.
     - --
   * - Tests
     - Unit tests against closed forms (Noilhan and Planton 1989, Mahfouf and Noilhan 1996,
       Douville et al. 1995, Boone et al. 2000). CTests for soil moisture, hydrology, snow,
       soil ice and the land mask; the
       multi-level, regrid, restart and surface-layer-flux CTests are registered but disabled.
     - Restart, regrid, two-level and new-level CTests (bitwise), and a frozen-canopy abort test.
       The gold-file cases need ``ERF_TEST_ENABLE_EXTRA_LSM_TESTS`` and files from
       ``ERF_TEST_EXTRA_FILES_DIRECTORY``.
     - ``Exec/RegTests/NoahMP_Ideal`` (not a CTest). ``TwoStream_NoahMPLevels`` is registered
       only when built with ``ERF_ENABLE_NOAHMP`` (no CI job has parallel NetCDF), and is
       disabled with the other two-stream CTests.
     - None of the three is compared with observations in ERF.

The case ``Exec/CanonicalTests/Radiation/TwoStream_NoahMP_vs_ForceRestore`` runs the
force-restore balance and Noah-MP side by side under the same two-stream radiation, on
grassland, dry bare soil and moist bare soil. Against Noah-MP with Jarvis stomata (option 2),
the force-restore skin temperature is within about 2 K, its sensible heat within about 11 %, its
latent heat within about 5 %, and the boundary-layer depth within about 6 %. Against Noah-MP's
default Ball-Berry stomata (option 1), the force-restore latent heat over grass near its peak
(3.8 h) is 2.4 times higher with its default Jarvis stomata, and half as large with
``erf.radiation.seb_stomatal_resistance = ball_berry`` (82 against 166.5 W/m²; the skin is then
1.2 K cooler than Noah-MP's, and the sensible heat 20 % higher). Adding
``erf.radiation.seb_soil_under_canopy = true`` to Ball-Berry raises it to 154 W/m², with the
sensible heat within 3 %. Over the dry bare soil both latent heat fluxes are below
5 W/m². The case uses a soil-derived heat capacity (about 1.2e5 J/m²/K), not
the 2.0e4 J/m²/K default. No case
compares SLM with either model.

References
----------

He, C., Valayamkunnath, P., Barlage, M., Chen, F., Gochis, D., Cabell, R., Schneider, T.,
Rasmussen, R., Niu, G.-Y., Yang, Z.-L., Niyogi, D., & Ek, M. (2023a). Modernizing the open-source
community Noah with multi-parameterization options (Noah-MP) land surface model (version 5.0)
with enhanced modularity, interoperability, and applicability. *Geoscientific Model
Development*, 16, 5131--5151. https://doi.org/10.5194/gmd-16-5131-2023

He, C., Valayamkunnath, P., Barlage, M., Chen, F., Gochis, D., Cabell, R., Schneider, T.,
Rasmussen, R., Niu, G.-Y., Yang, Z.-L., Niyogi, D., & Ek, M. (2023b). *The Community Noah-MP Land
Surface Modeling System Technical Description Version 5.0* (NCAR/TN-575+STR).
https://doi.org/10.5065/ew8g-yr95
