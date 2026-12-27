 .. role:: cpp(code)
    :language: c++

.. _sec:Initialization:

Initialization Pathways
========================

This section describes different ways for defining
or reading in the initial data for an ERF simulation.
When you run the ERF executable you must specify an inputs file which includes
the specification of which initialization pathway ERF will take.

Custom Initialization
----------------------------------

The deterministic rectangular ``Cloud Chamber`` initializer is documented in
:ref:`CloudChamber`.  Dry mode initializes a physical-temperature profile
without moisture state variables.  SatAdj mode additionally initializes water
vapor from the requested relative humidity and sets cloud water to zero before
the model begins its equilibrium partitioning.  Wall temperature and moisture
settings are a separate boundary-condition contract that controls subsequent
resolved wall-normal transfer.

When not reading the initial data as described in the section below,
the initialization in ERF has two steps: creation of the background state
and creation of optionally non-zero initial perturbations from the background state.

If **erf.init_type = Uniform** the user must provide values in the
inputs file,  **prob.rho_0** and  **prob.T_0**, to
specify the background density and temperature which will
be assumed to be constant in space throughout the domain.
Base state pressure is computed from the EOS.

If **erf.init_type = ConstantDensity** the user must provide
**prob.rho_0** to specify the background density which will
be assumed to be constant in space throughout the domain.
If gravity is set to be non-zero then the density will be vertically
integrated to generate the background pressure
as described in :ref:`sec:BaseState`.  Once density and pressure are
known, the base state potential temperature will be computed from the EOS.

If **erf.init_type = Isentropic**, the background state is computed by
iterating to find base state pressure and density which satisfy both the
dry EOS and hydrostatic equilibrium (HSE).

If **erf.init_type = MoistBaseState**, the background state is computed by
iterating to find base state pressure and density which satisfy both the
moist EOS and hydrostatic equilibrium (HSE).

If **erf.init_type = InputSounding**, then the thermodynamic profiles in the
provided **erf.input_sounding_file** are used to set initial conditions and the
base state depending on **erf.sounding_type**.
For an ``Ideal`` sounding (default), a stratified, hydrostatically balanced base
state is reconstructed from the 1-D input sounding data as described in
:ref:`sec:BaseState`. The stored base-state density is dry-air density
:math:`\rho_0`; base-state pressure is computed from
:math:`\rho_0\theta_0` and :math:`q_{v,0}` using the equation of state, while
hydrostatic balance uses the total moist base-state density
:math:`\rho_0(1 + q_{v,0})`. The initial dry-density,
:math:`\rho\theta`, and water-vapor fields match the base state. This
configuration corresponds to WRF's ideal.exe initialization.

If the sounding is ``Isentropic`` or ``DryIsentropic``, a set of
thermodynamically consistent, isentropic (constant :math:`\theta`) conditions
are determined. An initial pressure profile is calculated by integrating
:math:`p_{surf}` and :math:`\theta_{surf}` from the surface; the resulting
base-state pressure profile is related to :math:`\rho\theta_d` through the
equation of state. This reference profile may or may not take into account the
input water vapor mixing ratio profile, depending the choice of isentropic or
dry isentropic, respectively. Using the input profiles of potential temperature
and water vapor mixing ratio, we determine the initial dry air density. These
three quantities are used to initialize the solution fields. Note that the base
state corresponds to the integrated :math:`p(z)` and
:math:`\theta(z)=\theta_{surf}`.

If the sounding is ``ConstantDensity``, then the initial density field is
uniformly set to 1.0; the potential temperature (and water vapor mixing ratio)
field(s) are set to the sounding values.

For the ``Ideal``, ``Isentropic`` and ``DryIsentropic`` soundings, the profiles are
interpolated onto the cell-centered heights of the mesh and each column is then
rebalanced so that the base state is in discrete hydrostatic equilibrium on that mesh.
With terrain-fitted coordinates this step matters, because the terrain-following heights
differ from the nominal levels the 1-D sounding was integrated on.

This is done on **every level**, against that level's own heights, so a refined level is
hydrostatic on its own mesh rather than inheriting an interpolation of its parent's base
state.  A refined level whose terrain is read from a text file via
``erf.terrain_file_name`` re-reads that file at its own resolution, so it genuinely
resolves topography its parent does not.  A refined region may also cover only part of the
depth of the domain; see :ref:`subsec:base-state-refined` for why that does not change the
base state in the cells it does contain, and :ref:`subsec:partial-depth-refinement` for how
to specify such a region.

The same restrictions apply as for a refined region in any terrain run: the PBL models
(MYJ, MYNN2.5, MYNN-EDMF, YSU, MRF), the SHOC PBL model, and the column-integral derived
quantities (``helicity``, ``precipitable``, ``max_reflectivity``, ``mucape``) all need
entire columns, so they cannot be used on a level whose grids do not span the domain in z.

.. note::

   You can optionally replace only the velocity fields (``u``, ``v``, ``w``)
   by reading them from an existing checkpoint. This is useful when restarting
   with updated thermodynamics or a new base state while keeping a prior wind
   field.

   Add a line such as the following to your inputs file:

   .. code-block:: none

      erf.init_vels_from_checkpoint = chk00010

   The value should be the checkpoint directory name (relative to the run
   directory or an absolute path). When set, ERF reads the velocity fields from
   that checkpoint and uses the usual initialization pathway for all other fields.
   The checkpoint may have been written on other grids or with a different number
   of MPI ranks; its grids at each level only need to cover the new run's grids
   at that level.

In any of these cases, the user can specify any perturbations from the
base state by editing the routines that live in the ``Source/Prob`` directory
and are called in **Exec/ERF_Prob.cpp**

Initialization From Real Data
----------------------------------

The options below ingest the full 3D initial data from a file (WRFInput, Metgrid, NCFile
and CustomBinary); :ref:`sec:WaysToStartARun` below lists every way to start a real-data run
and the tools each needs, and :ref:`sec:WRFCaseInERF` walks through running an existing WRF
case.
In these cases, no additional initial conditions must be supplied by the user but the
file **Exec/ERF_Prob.cpp** must still be present for the build.

* **erf.init_type = WRFInput**

  - In this case both the base state and the full state are read in from a NetCDF
    file generated by WPS and WRF's ``real.exe``, or by erftools from HRRR data
    (see :ref:`sec:WaysToStartARun`).  This case is designed for
    realistic atmospheric flow problems and allows for terrain-fitted coordinates,
    map factors and a non-zero base state.   In addition to the initial conditions,
    time-varying boundary conditions can be read from a NetCDF file
    specified using ``erf.nc_bdy_file``
    and time-varying sea surface temperatures can be read from a NetCDF file
    specified using ``erf.nc_low_file``.
    We also note that wrfinput files that have later start times than the base level
    can be read and the new level will be initialized once the start time of the finer
    level has been reached.  Every start time is measured from that of level 0 (to within
    a thousandth of the level-0 step), and the run regrids from level 0 at the start of the
    first coarse step that reaches it, as the gridding at the start of the run does, so
    this does not need ``erf.regrid_int`` to be set.  Without subcycling
    (``erf.dt_ref_ratio = 1``) the grids are those a run with ``erf.regrid_int = 1`` makes;
    with subcycling a periodic regrid of a finer level inside a coarse step can make a nest
    before that step ends.  A later file at a level that already exists adds its box to the
    level, but the new region is interpolated from the coarser level, not read from the
    file.
    A file may be supplied for each level -- ``erf.nc_init_file_0``,
    ``erf.nc_init_file_1``, and so on -- but only level 0 is required to have one;
    see :ref:`sec:nested-wrfinput` below.
    Each MPI rank reads from the wrfinput file only the part of each field that its
    own grids cover, so no rank ever holds a whole field.  To keep a large job from
    having every rank open the file at once, at most ``erf.wrfinput_max_readers``
    ranks (default 256; a value of zero or less removes the limit) read at the same time.
  - **The level-0 domain comes from the file.**  ``amr.n_cell`` and ``geometry.prob_hi`` (or
    ``prob_extent``) may be left out.  ERF then takes ``amr.n_cell`` as the file's number of
    cells (``WEST-EAST_GRID_DIMENSION`` - 1, ``SOUTH-NORTH_GRID_DIMENSION`` - 1,
    ``BOTTOM-TOP_GRID_DIMENSION`` - 1).  It sets ``geometry.prob_hi`` to ``prob_lo`` (zero
    if not given) plus ``DX`` and ``DY`` times those cells in x and y.  In z it uses the top
    ERF gives the mesh it builds from the file: midway between the lowest and highest
    heights of the file's top face.  ERF prints the values it takes.  If you do give them,
    ``amr.n_cell`` and the x and y extent must match the file (``amr.n_cell`` in z may be
    smaller).  The z extent does not set the domain top, which always comes from the file,
    as ERF reports at startup ("ProbHi(2) will be ignored"); a different z extent changes the
    results only at round-off.

* **erf.init_type = Metgrid**

  - In this case the problem is initialized with data
    contained in the first NetCDF file provided via ``erf.nc_init_file_0``.
    Lateral boundary conditions are derived from the sequence of NetCDF
    files provided via ``erf.nc_init_file_0``. The sequence of
    ``erf.nc_init_file_0`` should be output from the WRF Preprocessing
    System (WPS) listed chronologically starting with the earliest
    timestamp. A minimum of two files are required to derive lateral
    boundary conditions.
  - With ``erf.land_surface_model = SLM``, SLM's initial land state is also
    built from each level's first file; see :ref:`sec:slm-metgrid-init`.

* **erf.init_type = NCFile**

  - In this case the base state defaults to zero and the full state is read in from
    a much simplified NetCDF file.  Right now, only the density, horizontal and
    vertical velocity components, potential temperature, and water vapor mixing ratio can be read in.
    This case is designed for idealized problems and does not allow
    for terrain-fitted coordinates or map factors.
    The variables in the NC file should have dimensions of (Time, bottom_top, south_north, west_east).
    Variable names include ``RHO``, ``U``, ``V``, ``W``, ``T``, and ``QV``.
    Optional HSE variables include ``RHO_HSE``, ``T_HSE``, and ``P_HSE``; the base state will be
    calculated if it is not specified.

ERF can also start from a binary file of a simple custom format:

* **erf.init_type = CustomBinary**

  - The full state is read from ``erf.custom_binary.init_file``, a raw binary file holding an
    atmosphere on a regular grid of projected x and y and one height per level: density,
    the three velocity components, potential temperature, and the water vapor, cloud water
    and rain mixing ratios, with the latitude and longitude of each column.  erftools writes
    these from ERA5 and GFS data, most easily through its agent skill
    (:ref:`sec:ERFReanalysisSkill`), and the lateral-forcing data of
    :ref:`subsec:CustomBinaryRoute` are files of the same format.
  - The fields are interpolated to the cell centers and faces of level 0 at their physical
    heights, so terrain from ``erf.terrain_file_name`` or an analytic terrain is followed.
    Each column is then put in discrete hydrostatic balance from its lowest cell, holding
    theta and the moisture, and the base state is the same column with water vapor as its
    only water, so it varies in the horizontal as the data do.  A finer level made at the
    start of the run, or later by a regrid, takes its base state from the coarser level and
    its state by interpolation from it.
  - The domain must lie inside the data: four cells inside them in x and y, and below their
    top level in z.
  - The latitude and longitude of each column are kept, as for a ``wrfinput`` or ``met_em``
    file: Coriolis uses them (``erf.variable_coriolis`` defaults to true for this init type),
    and so do the hurricane eye tracker, the earth-relative winds of the 2-D plotfile, and
    stations and samplers placed by latitude and longitude.  The map factors are 1: the file
    does not record its projection.
  - No problem perturbation is added and ``erf.prob_name`` is not needed.
  - ``erf.init_type = HindCast`` and ``erf.hindcast_IC_filename``, the former names, are still
    accepted, with a warning.

.. _subsec:terrain-reconstruction:

The terrain surface built from a wrfinput or met_em file
--------------------------------------------------------

A wrfinput file (``PH + PHB`` at the surface) and a met_em file (``HGT_M``) give the
terrain height at cell centers in x and y, while ERF's terrain-fitted mesh needs it at the
nodes.  ``erf.terrain_reconstruction`` chooses how the nodal heights are built:

- ``lim4`` (the default) takes each file height as the average of the terrain over its
  cell.  Each node is the fourth-order reconstruction from the 4 x 4 cells around it,

  .. math::

     z_{i+1/2,\,j+1/2} = \sum_{a=-1}^{2}\sum_{b=-1}^{2} w_a\, w_b\, h_{i+a,\,j+b},
     \qquad w = \left(-\tfrac{1}{12},\ \tfrac{7}{12},\ \tfrac{7}{12},\ -\tfrac{1}{12}\right),

  clamped to the range of the four cells that touch it.  The clamp is lifted at a smooth
  extremum: a summit, ridge or valley floor on a node lies beyond every cell average around
  it, so there the node is rebuilt one direction at a time with the extremum-preserving
  limiter of Colella & Sekora (2008), extended to six cells as in McCorquodale & Colella
  (2011), and taken when it leaves the clamp's range.  An extremum counts as smooth when the
  second differences have one sign over the six cells in that direction and agree to within
  a factor of 1.5; one narrower than about five cells is clamped.  It reproduces smooth
  terrain to fourth order, creates no extrema the data do not resolve, and keeps flat
  regions (the ocean, a plain, a narrow inlet) exactly flat next to rough ones.
- ``exact`` chooses nodal heights whose four-node average reproduces the file to round-off.
  That inverse has a null space of alternating modes, so over terrain that is rough at the
  grid scale it can leave a sawtooth of hundreds of meters, also over flat ocean.  If the
  nodes leave the range of the file by more than half its relief, ERF falls back to a
  regularized fit that no longer reproduces the file exactly.
- ``average`` sets each node to the mean of the cells around it.  For a wrfinput file this
  is done at every level, and ERF takes the file's own vertical grid rather than building
  one (see :ref:`subsec:wrfinput-vertical-grid`).  It smooths the terrain more than ``lim4``.

With ``lim4`` and ``average`` the four-node average of the nodes differs from the file
heights, most where the terrain bends sharply; ERF prints the largest difference.  The
file's heights are cell averages of a finer terrain dataset, so this difference is of the
size of the terrain's own variation within a cell.  Nothing downstream assumes the two
agree: the atmospheric state and the ``wrfbdy`` data are placed on ERF's mesh by height,
extrapolating (and reporting) where an ERF cell lies below the lowest level of the file,
and the Metgrid base state anchors ``PSFC`` at ``HGT_M`` rather than at ERF's ground.

``lim4`` takes the file's heights to be cell averages.  That is what geogrid writes into
``HGT_M`` when the terrain dataset is at least four times finer than the grid (its default
``average_gcell(4.0)`` interpolation); on a finer grid geogrid interpolates the dataset to
the cell centers, and the heights are point values.  The wrfinput surface heights are the
same field, since real.exe sets the surface geopotential from ``HGT``.  For point values
the matching weights are :math:`(-1, 9, 9, -1)/16`; with the cell-average weights a smooth
summit of half-width five cells at a cell center comes out about 0.5% low.

The cells beyond the domain edge are taken to be copies of the edge cells, so the nodes
on the edge take the value of the edge cell, which is first order.  For the outer domain
those nodes lie in the relaxation zone; for a nest built from its own file they add to
the difference from the parent's terrain along the nest's edge.

``erf.avg_grid_faces_to_nodes = true`` is the older way to ask for ``average`` and is
still accepted with a warning.

.. _subsec:wrfinput-vertical-grid:

The vertical grid built from a wrfinput file
--------------------------------------------

Unless ``erf.terrain_reconstruction = average``, ERF does not adopt the wrfinput
mesh; it builds its own staggered z-levels and remaps the state onto them.  The vertical
distribution of those levels is chosen by ``erf.wrfinput_zlevels_from_file``.

With the default ``erf.wrfinput_zlevels_from_file = true`` the levels come from the file's
own **domain-mean layer-thickness profile**.  A wrfinput column's layer thicknesses vary by
tens of percent from column to column aloft, because the WRF coordinate is pressure-based,
and that horizontal raggedness is exactly what ERF does not want in a mesh; but the mean
over the domain is smooth in the vertical index, so averaging keeps the file's vertical
*distribution* while discarding its horizontal *raggedness*.  The mean profile is then
closed onto ``z_top`` by a weight that is unity at the surface and grows linearly with
height, so the near-surface layers are the file's own thicknesses and the difference
between ``z_top`` and the file's mean column depth is taken up aloft.  ERF reports the
first and last layer thickness it built, how much stretching went in aloft, and the range
of the layer-to-layer stretch ratio.

Between two bracketing WRF levels the conserved state is interpolated linearly in height,
except for water vapor: the mixing ratio :math:`q_v` is interpolated log-linearly when both
bracketing values are positive (linearly otherwise) and then multiplied by the interpolated
density.  The wrfbdy boundary data are remapped the same way.

With ``erf.wrfinput_zlevels_from_file = false`` ERF instead uses a single **geometric
stretch**: the first layer is the thickest first layer anywhere in the file, and the
stretch factor is found by a Newton solve on the geometric sum so that the column reaches
``z_top``.  This is the construction ERF used before, and it is the natural one when the
first layer thickness and the domain height are the knowns rather than a file's profile;
``erf_grid_utils::geometric_stretch`` in ``Source/Utils/ERF_GridUtils.H`` provides it as a
standalone host/device routine for that case.  Note that a wrfinput first layer is
deliberately thicker than the layers just above it, so anchoring to it and only growing
makes the layers through the boundary layer substantially thicker than the file's.

A level whose grids do not reach the top of the domain has no mean profile over part of its
column, and falls back to the geometric construction with a message saying so.

.. _subsec:wrfinput-surface-fields:

Land and soil fields of a wrfinput file
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

With the two-stream force-restore surface energy balance
(``erf.radiation_model = TwoStream`` and ``erf.radiation.seb_prognostic_enable = true``)
and no land model, the reader also takes the fields below. There is no input for this.
Each field is optional: one that the file does not carry is reported as skipped and the
run goes on. With a land model the list of fields does not change: the land model asks for
the fields it needs (``LAI``, ``VEGFRA``, ``TMN``, ``TSLB``, ``SMOIS``, ``ZS``, ``DZS``
among them), they are required, and the others in the table are not read. One thing
changes with a land model too: every soil layer of the file is read (see below).

.. list-table::
   :header-rows: 1
   :widths: 14 14 16 56

   * - Variable
     - Units
     - Allowed range
     - Meaning
   * - ``LAI``
     - m2/m2
     - 0 to 100
     - Leaf area index
   * - ``VEGFRA``
     - %
     - 0 to 100
     - Vegetation fraction
   * - ``TMN``
     - K
     - 0 to 1000
     - Deep soil temperature
   * - ``ZNT``
     - m
     - 0 to 100
     - Roughness length
   * - ``ALBEDO``
     - 1
     - 0 to 1
     - Surface albedo
   * - ``ALBBCK``
     - 1
     - 0 to 1
     - Background (snow-free) albedo
   * - ``EMISS``
     - 1
     - 0 to 1
     - Surface longwave emissivity
   * - ``SEAICE``
     - 1
     - 0 to 1
     - Sea ice flag
   * - ``SNOW``
     - kg/m2
     - 0 to 1e6
     - Snow water equivalent
   * - ``SNOWH``
     - m
     - 0 to 1e4
     - Snow depth
   * - ``TSLB``
     - K
     - 0 to 1000
     - Soil temperature, one value per soil layer, top layer first
   * - ``SMOIS``
     - m3/m3
     - 0 to 1
     - Soil moisture, one value per soil layer, top layer first
   * - ``ZS``
     - m
     - 0 to 1e4, increasing
     - Depth of the center of each soil layer, one column for the level
   * - ``DZS``
     - m
     - > 0 to 1e4
     - Thickness of each soil layer, one column for the level

A field that holds a value outside the allowed range, or one that is not finite, is not
held. The run goes on, as for a field the file does not have. The log has one line that
names the variable and the level and gives the number of values outside the range, the
number that are not finite, and the span of the finite values, for example::

    Warning: wrfinput SNOWH at level 0 is not held: 96 value(s) outside 0 to 10000 [m], 0 not finite; the finite values span -999 to -999

Files can hold such values where a field does not apply: a snow depth of -999, or a sea
ice value just below zero. Nothing is clamped; the field is left out as a whole. The code
that takes a field decides whether its absence stops the run. The other fields of the
level are not affected.

The range only leaves out values that cannot be the named quantity; a field that the file
declares and leaves at zero is held. The upper bounds of ``LAI``, ``TMN``, ``ZNT``,
``SNOW``, ``SNOWH``, ``TSLB``, ``ZS`` and ``DZS`` are not physical limits. They are set
far above any value of the quantity so that a NetCDF fill value (9.97e36) is left out.
For every field held, the log reports the number of components, the minimum and the
maximum over the level.

``ZS`` may start at zero: a land model can put its first level at the surface. ``ZS`` or
``DZS`` that is zero in every layer is taken as not given, and the log says so. Files
written without a land model can hold them that way. ``TSLB``, ``SMOIS``, ``ZS`` and
``DZS``, whichever are read, must have the same number of layers; when they do not, the
four are left out together, with a message. Every soil layer of the file is read, also
when the file has fewer atmospheric levels than soil layers. Before, the soil variables
were cut at the number of atmospheric levels; this also holds for a run with a land
model, where it is the intended behavior: the soil arrays of a land model have the
file's number of soil layers.

A ``wrfinput`` file written by ``real.exe`` holds ``ALBBCK`` and does not hold ``ALBEDO``,
``EMISS`` or ``ZNT``; those three are in ``wrfout`` files and in hand-built files. This was checked on
one file written by ``real.exe`` of WRF V4.8.0.

The fields are kept per level in ``WRFSurfaceFields``
(``Source/Initialization/ERF_WRFSurfaceFields.H``). They are data of the initial time.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Event
     - What the level holds afterwards
   * - Initial read
     - The fields its files hold and that pass the checks. A level put together from
       several files takes a field when the files together cover every column of the
       level; otherwise the field is left out, with a message
   * - Checkpoint and restart
     - The same fields. They are written to the checkpoint (``WRFSurfaceFieldsHeader``
       and one ``WRFSfc_<NAME>`` per field and level) and read back, also onto other
       grids. The log of the restart reports each one. A checkpoint written before this
       was added gives none, with a message. Where the grids of the restart reach beyond
       those of the checkpoint, the rule of a regrid below applies
   * - Regrid or rebalance of the level
     - The same fields on the new grids. A column the old grids of the level covered
       keeps its values. Any other column takes the values of the column of the next
       coarser level it lies in (piecewise constant: a flag stays a flag, and a soil
       profile stays that of one column). A field that the coarser level does not hold
       with the same number of soil layers is dropped when the new grids reach beyond the
       old ones, and the log says so. With ``erf.v`` above zero the log reports each
       field put on new grids, with the number of columns taken from the coarser level
   * - Level removed
     - None; the log says so when the level held any
   * - Level without a file of its own (made by tagging, at the start or by a regrid)
     - Every field of the next coarser level, and its soil layer depths, in the same way

The force-restore balance takes its deep temperature from ``TMN`` with
``erf.radiation.seb_init_t_deep_from_file`` and its soil water from ``SMOIS`` and ``DZS``
with ``erf.radiation.seb_init_soil_moisture_from_file``
(:ref:`sec:TwoStreamForceRestoreSpinUp` gives a recipe for a run that starts from these
fields). The two-stream radiation takes the ground's albedo from ``ALBBCK`` or ``ALBEDO``
with ``erf.radiation.seb_albedo_from_file`` and its emissivity from ``EMISS`` with
``erf.radiation.seb_emissivity_from_file`` (:ref:`sec:TwoStreamSurfaceMaps`). No part of
ERF uses the other fields yet, and
the balance will take its roughness and snow from them in later
changes. Until then the cost
is the read of up to fourteen more variables at the start, the memory of up to twelve
two-dimensional fields per level, and their files in each checkpoint.

.. _sec:nested-wrfinput:

Nested Initialization From WRF Input Files
------------------------------------------

With ``erf.init_type = WRFInput``, a refined level may be initialized either from its
own wrfinput file or by interpolation from its parent; it may be refined in the
horizontal only or in the vertical as well; and it may cover either the full depth of the
domain or only part of it.  The refinement ratio is given per direction with
``amr.ref_ratio_vect``, or in all three directions at once with ``amr.ref_ratio``::

          amr.ref_ratio_vect = 3 3 1     # refine horizontally only
          amr.ref_ratio_vect = 3 3 3     # refine in the vertical as well
          amr.ref_ratio      = 3         # the same thing, written the short way

.. _subsec:wrfinput-vertical-refinement:

Refining in the vertical
~~~~~~~~~~~~~~~~~~~~~~~~

A WRF nest is refined in the horizontal only: ``wrfinput_d02`` carries exactly the eta
levels of ``wrfinput_d01``, so every file in the set is written on level 0's vertical
grid no matter how finely it resolves the horizontal.  Asking for a refinement ratio
greater than 1 in z therefore means asking ERF to build a vertical grid that the files do
not have, and ERF does so as it reads each file:

-  Every field read from the file -- the geopotential ``PH`` and ``PHB``, the state, and
   the horizontal velocities -- is interpolated from the file's eta levels onto this
   level's, linearly in the vertical index, which is the coordinate the file is
   discretized on.  Each WRF layer is thereby split into :math:`r_z` sublayers of equal
   eta thickness.  Two-dimensional surface fields and the soil fields are left alone;
   the soil layers are not atmospheric levels.

-  Because the geopotential is refined in exactly the same way as the state, the nodal
   heights ERF then builds from ``PH + PHB`` and the state it holds remain collocated.
   The vertical remap onto the ERF mesh that follows therefore has essentially nothing
   left to move, rather than smoothing the profile a second time.

-  The base state is rebuilt on the refined heights by the same construction level 0
   uses -- the analytic WRF reference profile evaluated at this level's own
   cell-centered heights, then rebalanced into discrete hydrostatic equilibrium.  It is
   not interpolated from the coarse level.  See `The base state at each level`_ below.

Unless ``erf.terrain_reconstruction = average``, ERF does not use the refined
WRF heights as its mesh; it builds this level's own z-levels with this level's (now
:math:`r_z` times as many) layers, as described in
:ref:`subsec:wrfinput-vertical-grid`, and remaps the state onto them from the refined WRF
heights.  The profile is the mean over this level's own region, which for a nest is not
the whole domain; a nest that stops below the domain top has no profile over the upper
part of its column and falls back to the geometric construction, whose first layer is
:math:`1/r_z` as thick as the parent's.  With ``erf.terrain_reconstruction = average`` the
mesh is the refined WRF mesh itself, so every :math:`r_z`-th fine interface coincides
exactly with a WRF interface.

Vertical refinement composes with everything else described here: the nest may still be
given its own file or be interpolated from its parent, and it may still stop below the
domain top.

Where the refined region goes
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

If a file is given for the finer level, ERF reads the nest's position and size from that
file's ``I_PARENT_START``, ``J_PARENT_START`` and ``PARENT_GRID_RATIO`` attributes, and
by default refines exactly the region the file covers, over the full depth of the domain.

To refine only part of that region, add a refinement indicator.  The box it specifies
must be contained in the region covered by the file; ERF checks this and aborts with both
boxes printed if it is not.  The same mechanism is what lets the refined region stop below
the domain top::

          amr.max_level      = 1
          amr.ref_ratio_vect = 3 3 1

          erf.init_type      = WRFInput
          erf.nc_init_file_0 = "wrfinput_d01"
          erf.nc_init_file_1 = "wrfinput_d02"

          erf.refinement_indicators = box1
          erf.box1.max_level = 1
          erf.box1.in_box_lo =  70000.   90000.     0.
          erf.box1.in_box_hi = 110000.  150000.  6000.

Note that all three components must be given.  Supplying only x and y is the documented
way to ask for the full depth of the domain (see :ref:`subsec:full-depth-refinement`),
which is the opposite of what is wanted here.

When ``erf.nc_init_file_1`` (or the list for any refined level) names several files, the
boxes of the indicators that refine that level are paired with the files in order: the first
such indicator in ``erf.refinement_indicators`` crops the first file, the second crops the
second, and so on.  List the indicators in the same order as the files.  A file left without a
box (fewer boxes than files) is refined over the whole region it covers.  More boxes than files
stops the run, as does any mismatch in number when the boxes are given in index space
(``in_box_lo_indices`` or ``in_box_lo_indices_crse``).

With three or more levels, a nest at level 2 or above is placed relative to the *whole*
file of its parent level, as WRF places it, not relative to the part of that file ERF refines.
Cropping level 1 with a refinement indicator therefore does not move level 2. This has
consequences:

- each ancestor level must be given exactly one ``nc_init_file``, since WRF's metadata does
  not say which of several files at a level is the parent; ERF aborts otherwise. Successive
  files in time (for example ``erf.nc_init_file_1 = "wrfinput_d02_t0" "wrfinput_d02_t1"``) are
  possible only at the finest level;
- every level-2 or finer region must fit inside its parent's ERF region, with the
  proper-nesting buffer except at the domain boundary: ``amr.n_proper`` (2 in ERF) blocks of
  ``amr.blocking_factor`` of the finer level divided by the refinement ratio (at least one
  cell) of the parent's cells, as AMReX keeps between levels. ERF aborts, printing both
  regions, if it does not, rather than let AMReX clip the finer level or grow its parent
  beyond its file; enlarge the parent's region, crop the finer level with a refinement
  indicator, or lower the blocking factor;
- a restart reads the ``nc_init_file`` of every ancestor level again to place the nests, so
  those files must still be available.

A WRF nest carries the full column of eta levels of its parent, so its vertical indices are
those of the domain at every level: a refined region that starts above the bottom of the
domain takes the file's data for the layers it covers.

If no file is given for the finer level, omit ``erf.nc_init_file_1`` and use a refinement
indicator alone.  The finer level's terrain and state are then interpolated from its
parent, and its base state is built as described below.  This works whether or not the
refined region reaches the domain top.

.. _subsec:wrflow-per-level:

Sea surface and skin temperatures at each level
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

When ``erf.nc_low_file`` names a wrflowinp file, level 0 reads its sea surface temperature
(SST) from it at each of the file's times, and the surface layer interpolates linearly in
time between the two slices that bracket the current time.  Over water the skin
temperature (TSK) takes the SST from the file, so it is interpolated in time the same way.
Both are kept as absolute temperature; the surface layer converts them to potential
temperature with the surface pressure of the current state each time it uses them, so
the surface potential temperature follows the pressure as it changes during the run.

A finer level may be given a wrflowinp file of its own, as WRF does for a nest run with
``sst_update = 1``::

          erf.nc_low_file   = "wrflowinp_d01"
          erf.nc_low_file_1 = "wrflowinp_d02"

The level then reads its SST from that file, on the cells its own wrfinput file covers,
and is interpolated in time exactly as level 0 is.  This requires:

-  ``erf.nc_low_file`` for level 0;
-  ``erf.init_type = WRFInput`` and a single ``erf.nc_init_file_<lev>`` for the level,
   whose position and size the wrflowinp file must match;
-  the same times as level 0's file -- the same start, interval and number of times --
   since every level is interpolated in time between the same slices.

ERF aborts with a message if any of these does not hold.

A finer level that reads its own wrfinput file but is given no wrflowinp file prints a
warning, and from the start of the run takes **all** of its SST and TSK time slices,
including the first, by interpolation from its parent, which follows level 0's wrflowinp
file.  The SST and TSK the level read from its own wrfinput file are not used; the rest of
that file is.  A level with no wrfinput file of its own always takes its SST and TSK from
its parent.

The base state at each level
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The WRF reference state is a closed-form function of height -- piecewise in log-pressure
across a troposphere, an isothermal layer and an optional stratosphere -- built from the
six parameters ``T00``, ``P00``, ``TLP``, ``TISO``, ``TLP_STRAT`` and ``P_STRAT``.  ERF
evaluates that profile at each level's own cell-centered heights and then rebalances each
column so that the result satisfies :math:`dp_0/dz = -\rho_0 g` discretely on that
level's mesh.  Every level runs this same construction, which is what makes the base
states of the levels consistent with one another.

Two properties matter when the refined region does not reach the domain top:

-  The rebalance integrates **upward from the bottom of each column**, so the value in a
   cell depends only on the cells at or below it.  A refined region that stops partway up
   therefore gets exactly the base state it would have had if it had been refined to the
   model top -- the values in the cells it does contain are unchanged, to the last bit.

-  The six parameters are read from the **level 0** file only, and every finer level uses
   those same values.  The whole base state is built from those six numbers, so levels
   that disagreed about them could not have base states that agree.  This matters in
   practice because idealized and hand-built wrfinput files often declare these variables
   but leave them zero-filled, in which case they fall back to the ERF defaults.  If a
   nested file carries values that differ from level 0's, ERF prints a warning naming
   both sets and uses level 0's.

The base states of two levels that each have their own file will still not be identical
to one another, because each is built on its own terrain and a nested file resolves finer
topography than its parent.  That difference is set by the difference in surface elevation
between the files and is carried up the column as an essentially constant hydrostatic
offset; it does not grow with height.  It is the same difference a full-depth nest already
has across its lateral faces.

Restrictions
~~~~~~~~~~~~

-  The refinement ratio in z may be greater than 1, in which case the wrfinput data is
   interpolated onto the finer vertical grid as it is read (see
   :ref:`subsec:wrfinput-vertical-refinement`).  Note that ``amr.ref_ratio`` applies one
   ratio in all three directions, so it always refines in z as well; use
   ``amr.ref_ratio_vect`` with 1 in the third slot to refine horizontally only.

-  Refining in the vertical does not add information the wrfinput file does not carry.
   The extra layers are interpolated from the file's eta levels, so what the finer
   vertical grid buys is resolution for the *solution* to develop on, not a better
   resolved initial condition.

-  The PBL models (MYJ, MYNN2.5, MYNN-EDMF, YSU, MRF), the SHOC PBL model, and the
   column-integral derived quantities (``helicity``, ``precipitable``,
   ``max_reflectivity``, ``mucape``) all need entire columns and cannot be used on a
   level whose grids do not span the domain in z.  Set ``erf.pbl_type = "None"`` for
   that level and leave those variables out of the plotfile variable list.

-  For a level that has its own wrfinput file and does not reach the domain top, the
   vertical remap of the **state** is incomplete in the cells near the top of the refined
   region.  ERF remaps the state from the WRF vertical coordinate onto its own
   terrain-following grid by searching the column of geopotential heights in the file;
   both that column and the state being interpolated are stored on the level's own grids,
   so above the top of the refined region there is nothing to interpolate from and those
   cells keep the values read from the file.  ERF prints a warning naming the level when
   this happens.  The base state is not affected.  A level whose state is interpolated
   from its parent is not affected either.

-  ``erf.box1.in_box_lo`` / ``in_box_hi`` in z are interpreted on the nominal (undeformed)
   vertical grid, not on the terrain-following heights the wrfinput file supplies.  Check
   the box ERF reports (``Saving in 'boxes at level'``) and the ``z_phys`` field in the
   plotfile to confirm the refined region reaches the height you intended.

See :ref:`subsec:partial-depth-refinement` for the mesh-refinement side of this, and
:ref:`MeshRefinement` for refinement in general.

TKE Initialization
--------------------

    When a turbulence closure that uses prognostic TKE is active, ERF initializes
    TKE at startup to ``erf.tke_min`` (default ``1.e-6 m^2/s^2`` but can be read from the inputs file).
    This includes Deardorff LES, k-equation RANS, MYJ, MYNN2.5, MYNN-EDMF, and SHOC.

.. _sec:WaysToStartARun:

Ways to start a run
--------------------

This section lists the ways an ERF run can start, with the same four things for each:
what ERF reads, which executable reads it, which tool writes the files and where that tool
lives, and the caveats.  The details of each init type are in the sections above, and the
tools are listed in :ref:`sec:Tools`.

.. _subsec:ChoosingARealDataStart:

Choosing how to start a real-data run
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

An ERF user should never need to build WRF.  Choose the first of these that fits:

#. **You already have** ``wrfinput`` **files** (and ``wrfbdy``, ``wrflowinp``), for example from
   your own WRF workflow: start from them with ``erf.init_type = WRFInput``.  Noah-MP can take
   its land state from the same file (:ref:`Noah-MP's setup file <subsec:NoahMPSetupFile>`), and
   the run can be forced by ERA5 or GFS data instead of a ``wrfbdy`` file
   (:ref:`subsec:CustomBinaryForcingAnyStart`).
#. **You are starting from HRRR, ERA5, GFS or other gridded data:** run WPS to make ``met_em``
   files and start from them with ``erf.init_type = Metgrid``.  This needs WPS but not WRF,
   and gives the terrain and land fields at the run's resolution.
#. **A flat or ocean case, such as a hurricane, from ERA5 or GFS, without WPS:** write custom
   binary files with erftools and start with ``erf.init_type = CustomBinary``.  These files
   hold no terrain or land fields.
#. **HRRR data without WPS:** erftools writes ``wrfinput`` and ``wrfbdy`` files from HRRR data
   directly, and the run starts as in 1.  This route is available but not yet verified against
   the WPS route (issue `#5511 <https://github.com/erf-model/ERF/issues/5511>`__).

.. tip::

   For routes 2 to 4 -- starting from HRRR, ERA5 or GFS data -- let an AI coding agent do
   the data steps with erftools' agent skill, ``erf-reanalysis-data``: it chooses the route,
   checks that the data exist, downloads and converts them, and writes the inputs lines that
   connect ERF to the files.  See :ref:`sec:ERFReanalysisSkill`.  The sections below
   describe the routes and the steps it takes.

What each of the first three gives:

.. list-table::
   :header-rows: 1
   :stub-columns: 1
   :widths: 22 26 26 26

   * -
     - ``WRFInput``
     - ``Metgrid``
     - ``CustomBinary``
   * - Files from
     - your own WRF workflow, or erftools (HRRR)
     - WPS
     - erftools
   * - Needs WPS
     - whatever made the files
     - yes
     - no
   * - Terrain, land mask, land use
     - yes
     - yes
     - no; the mesh is flat
   * - Map factors
     - yes
     - yes
     - no; all 1
   * - Lateral boundary data
     - ``wrfbdy``
     - the series of ``met_em`` files
     - a lateral sponge toward the data
   * - SST in time
     - ``wrflowinp``
     - one per ``met_em`` time
     - the surface files
   * - Land models
     - Noah-MP, SLM
     - SLM (Noah-MP needs a ``wrfinput``)
     - none
   * - Initial clouds and rain
     - yes
     - qv only
     - qc, qr
   * - Sources
     - any that reach ``wrfinput``
     - anything WPS reads
     - ERA5, GFS

The sections below describe each route.

WRF preprocessing to ``wrfinput`` (``erf.init_type = WRFInput``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

* **What ERF reads:** the initial state, the base state, the terrain, the map factors and
  the land and soil fields from ``erf.nc_init_file_0`` (a ``wrfinput`` file); optionally the
  lateral boundary data from ``erf.nc_bdy_file`` (``wrfbdy``) and the sea surface
  temperature from ``erf.nc_low_file`` (``wrflowinp``).  Finer levels may have their own
  files (:ref:`sec:nested-wrfinput`).
* **Executable:** ``erf_exec``.
* **Tool:** the user's own WRF workflow: WPS followed by WRF's ``real.exe``, or ``ndown.exe``
  for a nest started from a coarser WRF run.  These are outside tools, from the WRF
  distribution; this route is for users who already have such files, not a reason to build
  WRF.  erftools can also write the files from HRRR data (below).
* **Caveats:** only ``erf.terrain_type = StaticFittedMesh`` is allowed.  The vertical grid
  is built from the file (:ref:`subsec:wrfinput-vertical-grid`), and the land models start
  from its land and soil fields (:ref:`subsec:wrfinput-surface-fields`).  Noah-MP reads its
  land state from its own setup file, which should be this same file; leave
  ``ERF_SETUP_FILE_01`` out of ``namelist.erf`` and ERF gives Noah-MP this file
  (:ref:`Noah-MP's setup file <subsec:NoahMPSetupFile>`).  For fine grids, see
  :ref:`subsec:TerrainOnFineGrids`.  :ref:`sec:WRFCaseInERF` walks through a whole case:
  a minimal inputs file, which file goes in which input, and the WRF namelist options.

WPS to ``met_em`` (``erf.init_type = Metgrid``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. tip::

   erftools' agent skill (:ref:`sec:ERFReanalysisSkill`) gets the HRRR or GFS files for WPS,
   runs ``erfdomainadvisor.py`` for an HRRR case, gives the WPS steps, and writes the inputs
   lines for the ``met_em`` files.

* **What ERF reads:** the sequence of ``met_em`` files named by ``erf.nc_init_file_0``, in
  time order.  The first gives the initial state; all of them give the lateral boundary
  data, so at least two are needed.
* **Executable:** ``erf_exec``.
* **Tool:** WPS (``geogrid``, ``ungrib``, ``metgrid``), an outside tool.  WPS reads HRRR, GFS,
  ERA5 and many other sources; ERF reads the standard ``met_em`` fields whatever the source.
  For a run driven by HRRR, ``Exec/Tools/erfdomainadvisor.py`` suggests the domain and the
  refined levels, and writes the ``namelist.wps`` (:ref:`sec:running`).  This is the route to
  use for HRRR, ERA5 or GFS data when the terrain or the land surface matters.
* **Caveats:** only ``erf.terrain_type = StaticFittedMesh`` is allowed.  With
  ``erf.land_surface_model = SLM``, SLM's initial land state is built from the first file
  (:ref:`sec:slm-metgrid-init`).  Noah-MP cannot yet start from ``met_em`` files: it needs a
  ``wrfinput`` file as its setup file (issue
  `#5514 <https://github.com/erf-model/ERF/issues/5514>`__), so use SLM or bring a
  ``wrfinput``.  The regression test's ``met_em`` files have the four Noah soil layers
  (0--10, 10--40, 40--100 and 100--200 cm); ERA5 through WPS gives other layers, which SLM's
  initialization interpolates to the Noah depths, but ERA5 ``met_em`` files are not yet
  tested.  For fine grids, see :ref:`subsec:TerrainOnFineGrids`.

.. _subsec:CustomBinaryRoute:

ERA5 or GFS to custom binary files through erftools (``erf.init_type = CustomBinary``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. tip::

   The recommended way to follow this route is erftools' agent skill
   (:ref:`sec:ERFReanalysisSkill`): an AI coding agent checks that the ERA5 or GFS data
   exist, runs ``era5_to_erf`` or ``gfs_to_erf``, checks the files, and writes the inputs
   lines below with the real file names, times and extents.

* **What ERF reads:** an initial-condition file, ``erf.custom_binary.init_file``, and a
  directory of boundary files, ``erf.custom_binary.boundary_data_dir``, used for lateral forcing
  every ``erf.custom_binary.data_interval_in_hrs`` hours; optionally a directory of surface files,
  ``erf.custom_binary.surface_data_dir``.  All are binary files written by erftools; the
  initial-condition file is one of the boundary files, or one of the same format.
* **Executable:** ``erf_exec``.
* **Tool:** erftools, with the ERA5 and GFS scripts and READMEs in
  `notebooks/era5 <https://github.com/erf-model/erftools/tree/main/notebooks/era5>`__ and
  `notebooks/gfs <https://github.com/erf-model/erftools/tree/main/notebooks/gfs>`__.  There
  is no HRRR writer for these files.
* **Caveats:**

  - The boundary and surface files are timed by their names (:ref:`subsec:CustomBinaryFileOrder`):
    ERF takes the files in alphabetical order, as consecutive times, so the names must sort
    in time order and the folder must hold no other ``.bin`` files.
  - The initial-condition file holds the atmosphere only, with no terrain, land fields or map
    factors, and one height per level.  The route is meant for flat or ocean cases.  A run
    can use it over terrain (``erf.terrain_file_name``), but then the data below the lowest
    level take the values of that level; over significant terrain, start from ``wrfinput``
    or ``met_em`` files instead.
  - The forcing options work with any ``erf.init_type``: a ``wrfinput`` start, with its terrain
    and land fields, can be forced by ERA5 data (:ref:`subsec:CustomBinaryForcingAnyStart`).
  - The steps, a minimal inputs file and the forcing options are below.

Steps
^^^^^

1. Generate the initial condition and boundary condition files with erftools: ``era5_to_erf``
   (with ``--forecast-hours`` and ``--interval-hours`` for a series) or ``gfs_to_erf`` (with
   ``--forecast-hours``).

   - For ERA5 data see the README section `here <https://github.com/erf-model/erftools/tree/main/notebooks/era5>`__.
   - For GFS data see the README section `here <https://github.com/erf-model/erftools/tree/main/notebooks/gfs>`__.

2. From the step above, copy the ``Output/ERA5Data_3D`` (``Output/GFSData_3D`` for GFS) directory to the directory
   where ERF will be run. This is the boundary data for the lateral forcing of large-scale meteorology. Set the
   inputs option ``erf.custom_binary.boundary_data_dir = ERA5Data_3D``.

3. erftools also writes the domain size to be used in the ``inputs`` file for the ERF run, in
   ``Output/domain_extents.txt``.  For example::

       geometry.prob_lo  =  -2593434.0 -2065213.0 0.0
       geometry.prob_hi  =   2593434.0  2328015.0 25000.0

4. Copy the initial condition file to the ERF run directory. This can be the first file in the
   ``erf.custom_binary.boundary_data_dir``. It can also be a file that was generated at the same time as the first file in
   ``erf.custom_binary.boundary_data_dir``. For example, the initial condition can be from ERA5 data, but the
   boundary data can be from GFS data. However, the initial condition and the very first file in
   ``erf.custom_binary.boundary_data_dir`` should correspond to the same date and geographical area.

5. Run ``erf_exec`` with ``erf.init_type = CustomBinary`` and ``erf.custom_binary.init_file`` naming
   the initial-condition file.

A minimal inputs file
^^^^^^^^^^^^^^^^^^^^^

These are the inputs for a run started and forced from ERA5 data; for GFS data, the
boundary directory is ``GFSData_3D``, the files are 3 hours apart, and there are no surface
files.  ``Exec/CanonicalTests/Hurricanes/InputFiles/Katrina/inputs_Katrina_ERA5_CustomBinary``
is a complete inputs file.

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

.. _subsec:CustomBinaryFileOrder:

How ERF times the boundary and surface files
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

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
^^^^^^^^^^^^^^^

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
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The lateral forcing (``erf.custom_binary.lateral_forcing``) and the surface forcing
(``erf.custom_binary.surface_forcing``) work with any ``erf.init_type``, not only
``CustomBinary``: for example a run started from a ``wrfinput`` file, which brings its terrain and
land fields, can be forced by ERA5 data.  Such a run must not also take the real-data lateral
boundary conditions of a ``wrfbdy`` or ``met_em`` file: set ``erf.use_real_bcs = false``.  The
custom binary files hold one height per level, so over terrain the data below the lowest level
take the values of that level.

HRRR to ``wrfinput`` and ``wrfbdy`` through erftools (``erf.init_type = WRFInput``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. tip::

   erftools' agent skill (:ref:`sec:ERFReanalysisSkill`) covers this route too, as the
   unverified alternative to WPS when WPS isn't available.

* **What ERF reads:** the same files as the WRF route above.
* **Executable:** ``erf_exec``.
* **Tool:** `erftools <https://github.com/erf-model/erftools>`__ writes the ``wrfinput`` and
  ``wrfbdy`` files directly from HRRR GRIB data, without WPS, in
  ``erftools/preprocessing/hrrr.py`` (``NativeHRRR.to_wrfinput`` and ``to_wrfbdy``).  The
  notebook ``notebooks/generate_inputs_from_hrrr.ipynb`` walks through it.  erftools also
  builds geogrid-style static fields (``erftools/geog``) and a Noah-MP land state
  (``erftools/preprocessing/noahmp_input.py``) for such a file.
* **Status:** available, but not yet verified against the WPS route: whether the two give
  ERF the same initial data is issue `#5511 <https://github.com/erf-model/ERF/issues/5511>`__.
* **Caveats:** as for the WRF route.  The terrain presets of ``erftools/geog`` are described
  in its README.

An input sounding or another idealized base state
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

* **What ERF reads:** for ``erf.init_type = Input_Sounding``, the WRF-style sounding file
  ``erf.input_sounding_file``, interpreted according to ``erf.sounding_type``.  The other
  idealized init types (``Uniform``, ``ConstantDensity``, ``Isentropic``,
  ``MoistBaseState``) read only inputs-file values; see :ref:`sec:Initialization` above.
* **Executable:** ``erf_exec``, with ``erf.prob_name`` choosing the problem that adds any
  perturbations, or a problem-specific executable.
* **Tool:** none; the sounding is a text file in the format of WRF's ``ideal.exe``.
* **Caveats:** the profiles are interpolated to the mesh and each column is rebalanced to
  discrete hydrostatic equilibrium, on every level.

A simplified NetCDF file (``erf.init_type = NCFile``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

* **What ERF reads:** ``RHO``, ``U``, ``V``, ``W``, ``T`` and ``QV`` (and optionally the
  base state) from the file named by ``erf.nc_init_file_0``.
* **Executable:** ``erf_exec``.
* **Tool:** none; the file is written by the user.
* **Caveats:** no terrain-fitted coordinates or map factors.

Restart from a checkpoint
~~~~~~~~~~~~~~~~~~~~~~~~~

* **What ERF reads:** the checkpoint directory named by ``erf.restart`` (or
  ``amr.restart``); the init type's own files are not read again.
* **Executable:** the same executable as the run that wrote the checkpoint.
* **Tool:** an earlier ERF run.
* **Caveats:** see :ref:`sec:Checkpoint`.  To keep only the winds of a checkpoint and
  re-initialize the rest, use ``erf.init_vels_from_checkpoint`` instead.

.. _subsec:TerrainOnFineGrids:

Terrain on fine grids
~~~~~~~~~~~~~~~~~~~~~

ERF takes the terrain of a ``wrfinput`` or ``met_em`` file as it is; it does not filter it.  On a
fine terrain-following mesh, steep slopes can make a run unstable, so check them before a run:
for a run driven by HRRR, ``Exec/Tools/erfdomainadvisor.py`` reports the terrain slope on each
refined level (:ref:`sec:running`).  Where the slopes are too steep:

* smooth the terrain in ``geogrid`` (``smooth_option`` and ``smooth_passes`` in
  ``namelist.wps``);
* on the erftools route, use its slope-limited terrain preset (see the ``erftools/geog``
  README);
* or use a coarser finest level.

``erf.terrain_smoothing`` does not smooth the terrain: it chooses how the coordinate surfaces
above the ground flatten with height (:ref:`sec:Meshing`).

.. _sec:WRFCaseInERF:

Running a WRF case in ERF
-------------------------

This section is for a user who already has a WRF case -- ``wrfinput``, ``wrfbdy`` and perhaps
``wrflowinp`` files and the ``namelist.input`` that made them -- and wants to run it in ERF.
ERF reads the files directly; nothing has to be converted.

A minimal inputs file
~~~~~~~~~~~~~~~~~~~~~

.. code-block:: none

    erf.init_type      = WRFInput
    erf.nc_init_file_0 = wrfinput_d01
    erf.nc_bdy_file    = wrfbdy_d01
    erf.real_width     = 5                  # WRF's spec_bdy_width
    erf.terrain_type   = StaticFittedMesh
    erf.moisture_model = Kessler            # any model but None; see the table below
    zlo.type           = surface_layer
    zhi.type           = SlipWall

    stop_time          = 21600              # seconds after the file's start time
    erf.fixed_dt       = 10.0

    erf.plot_file_1    = plt
    erf.plot_int_1     = 360
    erf.plot_vars_1    = density x_velocity y_velocity z_velocity theta qv pressure

The grid is not given: ERF takes ``amr.n_cell`` and the domain from the file
(:ref:`sec:Initialization`, the ``erf.init_type = WRFInput`` entry).  The start time is the
file's ``SIMULATION_START_DATE``; ``stop_time`` counts from it, or ``stop_datetime`` gives
the end as a date.  The map factors, the terrain and each column's latitude (for Coriolis)
also come from the file.

Which WRF file goes where
~~~~~~~~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 25 35 40

   * - WRF file
     - ERF input
     - Notes
   * - ``wrfinput_d01``
     - ``erf.nc_init_file_0``
     - The initial and base state, terrain, map factors, land and soil fields.
   * - ``wrfinput_d02``, ...
     - ``erf.nc_init_file_1``, ...
     - A refined level from its own file; see :ref:`sec:nested-wrfinput`.
   * - ``wrfbdy_d01``
     - ``erf.nc_bdy_file``
     - Lateral boundary data.  ``erf.real_width`` (WRF's ``spec_bdy_width``) may be at most
       the width written in the file; ERF checks it.
   * - ``wrflowinp_d01``
     - ``erf.nc_low_file``
     - Sea surface temperature over time; ``erf.nc_low_file_<lev>`` for a refined level
       (:ref:`subsec:wrflow-per-level`).
   * - ``wrfinput_d01`` again
     - ``ERF_SETUP_FILE_01`` in ``namelist.erf``
     - Only with Noah-MP: its land state.  Optional: left out, ERF gives Noah-MP
       ``erf.nc_init_file_0`` (:ref:`Noah-MP's setup file <subsec:NoahMPSetupFile>`).

What has to match the files
~~~~~~~~~~~~~~~~~~~~~~~~~~~

* ``amr.n_cell`` and the domain, if given: the x and y cells and extent must be the file's
  (``WEST-EAST_GRID_DIMENSION`` - 1 and ``DX`` times it, and likewise in y); ``amr.n_cell`` in
  z may be smaller than the file's number of layers.  ERF stops on a mismatch.  The domain
  top always comes from the file; a z extent in the inputs changes the results only at
  round-off.
* ``erf.real_width``: at most the ``wrfbdy`` file's width.
* ``start_datetime``, if given: the file's start time (ERF checks it; ``start_time`` is not
  allowed).

WRF namelist options and ERF inputs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

erftools converts a ``namelist.input`` to an ERF inputs file
(``wrf_namelist_to_erf namelist.input inputs``; see :ref:`sec:Tools`).  Its physics choices
are those below, where ERF has a counterpart; check the result, since the two models'
schemes are not always the same.

.. list-table::
   :header-rows: 1
   :widths: 30 40 30

   * - ``namelist.input``
     - WRF option
     - ERF input
   * - ``mp_physics``
     - 1 Kessler; 6 WSM6; 16 WDM6; 10 Morrison
     - ``erf.moisture_model`` = ``Kessler``, ``WSM6``, ``WDM6``, ``Morrison``
   * - ``bl_pbl_physics``
     - 1 YSU; 2 MYJ; 5 MYNN (``bl_mynn_edmf = 1``: MYNN-EDMF); 99 MRF
     - ``erf.pbl_type`` = ``YSU``, ``MYJ``, ``MYNN25`` (``MYNNEDMF``), ``MRF``
   * - ``sf_sfclay_physics``
     - 1, 2, 5 (Monin-Obukhov surface layers)
     - ``zlo.type = surface_layer``
   * - ``ra_lw_physics``, ``ra_sw_physics``
     - 4 RRTMG
     - ``erf.radiation_model = RRTMGP``
   * - ``sf_surface_physics``
     - 1 thermal diffusion; 4 Noah-MP
     - ``erf.land_surface_model`` = ``SLM``, ``NoahMP``
   * - ``km_opt``
     - 2 TKE (3-D); 3 Smagorinsky (3-D); 4 horizontal Smagorinsky
     - ``erf.les_type`` = ``Deardorff``, ``Smagorinsky``, ``Smagorinsky2D``
   * - ``spec_bdy_width``
     - lateral boundary width
     - ``erf.real_width``

Noah-MP
~~~~~~~

Noah-MP's options are set in ``namelist.erf`` (:ref:`sec:LandSurfaceModels`), not in the ERF
inputs.  WRF's ``&noah_mp`` options and the ``namelist.erf`` entries set the same Noah-MP
variables:

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - WRF ``&noah_mp``
     - ``namelist.erf``
   * - ``dveg``
     - ``DYNAMIC_VEG_OPTION``
   * - ``opt_crs``, ``opt_btr``
     - ``CANOPY_STOMATAL_RESISTANCE_OPTION``, ``BTR_OPTION``
   * - ``opt_runsrf``, ``opt_runsub``
     - ``SURFACE_RUNOFF_OPTION``, ``SUBSURFACE_RUNOFF_OPTION``
   * - ``opt_sfc``, ``opt_frz``, ``opt_inf``
     - ``SURFACE_DRAG_OPTION``, ``SUPERCOOLED_WATER_OPTION``, ``FROZEN_SOIL_OPTION``
   * - ``opt_rad``, ``opt_alb``, ``opt_snf``, ``opt_tksno``
     - ``RADIATIVE_TRANSFER_OPTION``, ``SNOW_ALBEDO_OPTION``, ``PCP_PARTITION_OPTION``,
       ``SNOW_THERMAL_CONDUCTIVITY``
   * - ``opt_tbot``, ``opt_stc``, ``opt_gla``, ``opt_rsf``
     - ``TBOT_OPTION``, ``TEMP_TIME_SCHEME_OPTION``, ``GLACIER_OPTION``,
       ``SURFACE_RESISTANCE_OPTION``
   * - ``opt_soil``, ``opt_pedo``, ``opt_infdv``
     - ``SOIL_DATA_OPTION``, ``PEDOTRANSFER_OPTION``, ``DVIC_INFILTRATION_OPTION``
   * - ``opt_crop``, ``opt_irr``, ``opt_irrm``, ``opt_tdrn``
     - ``CROP_OPTION``, ``IRRIGATION_OPTION``, ``IRRIGATION_METHOD``, ``TILE_DRAINAGE_OPTION``

Noah-MP's land setup file should be the same ``wrfinput`` as ``erf.nc_init_file_0``: leave
``ERF_SETUP_FILE_01`` out of ``namelist.erf`` and ERF gives Noah-MP that file.  If
``namelist.erf`` names a setup file, it is used, and ERF warns if it differs.  ``NSOIL`` must
equal ``erf.lsm_nsoil`` (4 by default).

Working examples
~~~~~~~~~~~~~~~~

* ``Exec/RegTests/WPS_Test/inputs_wps``: a WRFInput case with a ``wrfbdy`` file;
  ``inputs_noah_rrtmgp`` and ``inputs_slm_rrtmgp`` add land models and radiation.
* ``Exec/CanonicalTests/Hurricanes/InputFiles/Katrina/inputs_Katrina_*``: Hurricane Katrina
  from ``wrfinput`` and ``wrfbdy`` files, with several microphysics and PBL schemes, and one
  with Noah-MP and RRTMGP (with its ``namelist.erf``).
