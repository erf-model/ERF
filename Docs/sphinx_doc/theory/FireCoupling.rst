.. role:: cpp(code)
   :language: c++

.. _sec:FireCoupling:

Fire-Atmosphere Coupling
========================

A wildland fire and the atmosphere drive each other: the wind spreads the
fire, and the fire's heat drives the wind. ERF provides the atmosphere side of
that coupling: where the fire grid sits, what the fire is handed each step,
and how its heat, water vapor and smoke enter the atmosphere. The fire
itself, the model that spreads the front and computes the heat it releases,
is a *fire engine* that plugs into this coupling. Each fire engine lives in
its own repository, which holds ERF as a git submodule pinned to an ERF release
or commit and builds against it; ERF itself needs no change to add an engine.
The engine's cases and tests stay in its repository and its CI, so ERF runs no
fire tests. The coupling layer is the common part every engine shares.

Building with the fire coupling
-------------------------------

The coupling layer is compiled with the CMake option ``ERF_ENABLE_FIRE=ON``
(``USE_FIRE = TRUE`` with GNU make); it is off by default. With it on, the
state carries one more passive scalar, the smoke tracer (``smoke`` in the
plotfile), whether or not a fire runs. Every checkpoint, from any build,
records the number of passive scalars in a small file ``ScalarLayout``, so
that a build configured differently refuses to restart from it instead of
reading the components shifted; a checkpoint without the file is read as one
scalar, so older checkpoints restart in builds without the fire coupling.

The compile definition is ``ERF_USE_FIRE``, like the other optional modules.

:cpp:`erf.fire.enable = true` needs an engine compiled into the executable;
without one the run stops at start-up and says how to add one. A build
without the fire coupling stops on :cpp:`erf.fire.enable = true` as well.

Building ERF with a fire engine
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The engine's repository holds ERF as a git submodule:

.. code-block:: console

   git submodule add https://github.com/erf-model/ERF.git Submodules/ERF
   git submodule update --init --recursive    # also brings AMReX, through ERF

A change the engine needs in ERF comes to ERF as a pull request; the engine
then moves its submodule to an ERF commit that contains it. The engine is
built from its repository in one of two ways.

* **ERF as a library** (recommended). The engine's repository has its own
  CMake project, which adds the submodule, compiles the engine and its own
  problem file into its own executable, and sets that executable up with
  ``erf_setup_executable`` (see :ref:`sec:ERFAsLibrary`). The engine's
  :cpp:`ERF_REGISTER_FIRE_ENGINE` line runs from that executable, so ERF is
  given no engine directory. erf-model/FLARE builds this way.
* **Engine directory.** The repository configures ERF's own build from the
  submodule and passes it the engine directory (``ERF_FIRE_ENGINE_DIRS`` with
  CMake, ``FIRE_HOME`` with GNU make), as below.
  `LSFIRE <https://github.com/erf-model/LSFIRE>`_ builds this way.

An engine directory provides two build files next to its sources:

* ``Make.package`` for GNU make. ``Exec/Make.ERF`` includes it, with the
  directory on ``VPATH`` and the include path and ``FIRE_ENGINE_DIR`` set to
  it, so it lists its sources (``CEXE_sources += ...``) and any library it
  links (``LIBRARIES += ...``).
* ``ERFFireEngine.cmake`` for CMake, defining ``erf_fire_engine_add(target)``.
  ERF includes the file and calls the function with its object library, with
  ``ERF_FIRE_ENGINE_DIR`` set to the directory; it adds the sources
  (``target_sources``), include directories and libraries.

With ERF as a library, the engine's ``CMakeLists.txt`` calls
``erf_fire_engine_add`` on its own executable before ``erf_setup_executable``:

.. code-block:: cmake

   set(ERF_FIRE_ENGINE_DIR "${PROJECT_SOURCE_DIR}/FireEngine")
   include("${ERF_FIRE_ENGINE_DIR}/ERFFireEngine.cmake")
   erf_fire_engine_add(my_fire)
   erf_setup_executable(my_fire)

With an engine directory, using GNU make from the engine's repository:

.. code-block:: make

   ERF_HOME   = $(abspath Submodules/ERF)
   FIRE_HOME  = $(abspath FireEngine)     # one or more engine directories
   USE_FIRE   = TRUE
   include $(ERF_HOME)/Exec/Make.ERF

or CMake:

.. code-block:: console

   cmake -S Submodules/ERF -B build -DERF_ENABLE_FIRE=ON \
         -DERF_FIRE_ENGINE_DIRS="$PWD/FireEngine"

Several engines can be compiled into one executable; :cpp:`erf.fire.engine`
then picks one at run time (with a single engine it is the default).
A complete example engine directory, a prescribed growing disk of heat, is in
erf-model/FLARE (``Tests/FireEngineExample``), which also holds the coupling's
tests; ERF itself builds no fire engine and runs no fire tests.

Coupling layer and fire engines
-------------------------------

The code is split into two parts, so that more than one fire model can be
coupled to ERF the same way.

* **The coupling layer** (``Source/FireCoupling``, the ``FireCoupler`` class)
  is everything on the atmosphere side. It checks that the mesh can carry a
  fire grid, builds that grid on the level :cpp:`erf.fire.anchor_level`
  selects and hands the fire the atmospheric state at the start of each of
  its steps. With ``"lagged"`` or ``"synchronous"`` coupling it averages the
  heat the fire reports onto the atmospheric columns, holds it for one step,
  and injects it at every Runge-Kutta stage of the next step; with
  :cpp:`erf.fire.smoke_enable` it injects the smoke tracer the same way, also
  with ``"passive"`` coupling, which injects no heat. It saves the heat it
  holds in the checkpoint, so a restarted run injects the same heat in its
  first step as an uninterrupted one. It also provides helpers a fire engine
  may use: a wind sampler (``ERF_FireWindExtract.H``) and the ground height
  of each atmospheric column (``ERF_FireSurfaceHeight.H``). The fire grid,
  the engine registry, the common inputs and the start-up checks are thin
  wrappers over a layer the fire and the flood couplings share
  (``Source/SurfaceCoupling``), which is compiled into any build with either
  coupling.
* **The fire engine** (``FireEngine`` in ``ERF_FireEngine.H``) is the fire
  model itself: it advances the front on the fire grid and reports, after
  each step, the sensible and latent heat flux into the air on the fire grid
  [W/m²], averaged over its step. It may write its own checkpoint state and
  fire plotfile, list fields for the ERF plotfile, and offer a level set, a
  reference wind and the heat release to other surface models.
  :cpp:`erf.fire.engine` selects it among the engines compiled in.

The fire grid refines the columns of its level by :cpp:`erf.fire.grid_ratio`
in x and y. Each fire box is an atmospheric box refined by the ratio, owned
by the same rank, and every x and y box length on that level must be
divisible by the ratio; the run stops at start-up naming the first box that
is not, with the inputs to change. The level must keep its boxes for the whole
run (on a level above 0, :cpp:`erf.regrid_int` at most 0, or the block's own
``<block>.regrid_int`` under MultiBlock; the default is -1, and no wrfinput
or met_em nest at that level or a coarser one may start after the run; with
:cpp:`erf.fire.anchor_level` unset, none at a finer level either, since it
would put a level above the fire grid's during the run), its boxes must
form one rectangle, no box may be split in z, and the bottom boundary must be
a surface layer unless the engine says it reads nothing from one
(``FireEngine::needs_surface_layer``; the example engine and LSFIRE do not).

The engine reads, at the start of each step, the face velocities of the fire
grid's level (before the dynamical core with ``"passive"`` and ``"lagged"``
coupling, after it with ``"synchronous"``), the cell-center heights, the air
temperature and relative humidity of the lowest cell before the dynamical
core, and, when it asks for it, the surface precipitation of every column
from the microphysics accumulators (the run then needs a microphysics scheme
with precipitation). What it does with them, including the height it samples
the wind at and any correction it applies to that wind, is the engine's
choice.

Adding a fire engine
~~~~~~~~~~~~~~~~~~~~

``Source/FireCoupling/ERF_FireEngineTemplate.H`` is the starting point for a
new fire model. It declares every method a fire engine provides, each with a
comment on what ERF hands it, what ERF expects back and when it is called. It
holds declarations only: nothing in it has a body, no input selects it and
nothing creates one, so it adds no code to a run. ``ERF_FireCoupler.cpp``
checks at compile time that it declares every method ``FireEngine`` requires
(the pure virtual ones), and ``override`` checks the signature of every method
it declares; the optional methods are kept in it by hand.

To add an engine:

#. Copy FLARE's ``Tests/FireEngineExample`` (or the template) into the new model's
   engine directory, outside ERF, rename the class, and write the method
   bodies there. Delete the optional methods the engine does not provide;
   their defaults then apply.
#. Read the model's inputs under its own prefix (``fire.<engine>.*`` is
   recommended), so they never mix with the coupling's keys
   (:cpp:`erf.fire.*`) or another engine's.
#. Register the engine in its ``.cpp``, at namespace scope:
   ``ERF_REGISTER_FIRE_ENGINE(MyEngine, "my_fire")``
   (``ERF_FireEngineRegistry.H``). The registration runs during static
   initialization, so that ``.cpp`` must be compiled as source into the
   build, not hidden inside a prebuilt static library that nothing
   references; an engine shipping a prebuilt library keeps its registering
   wrapper as source. List the sources in the directory's ``Make.package``
   and ``ERFFireEngine.cmake``.
#. Run the ``FireCoupler`` unit tests (FLARE's ``Tests/Unit/Fire/ERF_GTestFireCoupler.cpp``,
   whose stand-in engine is the smallest engine that works) with the new
   engine, and a restart of a coupled run against an uninterrupted one: the
   atmosphere and fire plotfiles must agree at zero tolerance.

The engine owns its fire physics and its own state, including its checkpoint
and plotfile; the coupling layer does the rest, as described on this page.
An engine without restart support keeps the default ``read_checkpoint``,
which stops a restarted run with a message instead of continuing from the
engine's initial state.

The engine contract
~~~~~~~~~~~~~~~~~~~

**Fluxes.** ``fill_fluxes`` returns the sensible and latent heat flux into
the air, per unit ground area [W/m²], positive upward, on the fire grid.
Each is the time mean over exactly the interval of the last ``advance``,
:math:`[t_n, t_{n+1}]` with :math:`t_n` = ``forcing.time`` (a double, as
ERF keeps its time) and :math:`t_{n+1} - t_n` = ``forcing.dt``, however
the engine steps inside it:
an engine that subcycles sums its substep fluxes times their steps and
divides by ``forcing.dt``. The coupling then injects that mean, unchanged, at
every Runge-Kutta stage of the next ERF step of the fire grid's level, over
:math:`[t_{n+1}, t_{n+2}]` (the one-step lag above), so the energy a column
receives over the run equals the energy the engine released, shifted by one
step.

**Water.** The latent flux is the energy of the water vapor the fire
releases. The coupling turns it into a vapor mass flux
:math:`F_q = Q_{lat} / L_v` [kg/m²/s], with :math:`L_v` the latent heat of
vaporization of ``ERF_Constants.H``, and injects it into
:math:`\rho_d q_v` with the vertical profile of the heat. An engine that
computes a mass flux multiplies it by that same :math:`L_v`, so the water the
atmosphere receives is exactly the water the engine released.

**Memory.** Every MultiFab the coupling hands an engine and every one an
engine hands back is an ordinary AMReX MultiFab in the default arena, so on
a GPU build its data is on the device:

* the fields of ``FireForcing`` are temporaries of the ``advance`` call; an
  engine that needs them on the host copies them during the call
  (``fire_host_copy`` in ``ERF_FireUtils.H`` copies and synchronizes the GPU
  stream);
* the engine owns every MultiFab it returns (fluxes, plot fields, getters),
  on the fire grid's ``BoxArray`` and ``DistributionMapping``, and keeps it
  alive and unchanged until its next ``advance``; a host-side engine copies
  its results into those device MultiFabs (``fire_host_copy`` the other way)
  before returning;
* an engine may hold managed or pinned memory internally, but synchronizes
  the GPU stream before reading on the host what the device may still be
  writing;
* the coupling never frees, resizes or keeps across steps a pointer an
  engine returns.

**Shared helpers.** ``fill_fire_wind_from_interpolation``
(``ERF_FireWindExtract.H``) samples the 3D wind at a height above ground on
the fire grid. Below the lowest cell center, and when the engine samples
higher and brings the wind down, it uses the neutral log profile
:math:`U(z) = U(z_1)\,\ln(z/z_0)/\ln(z_1/z_0)`; :math:`z_0` is one roughness
length the engine passes, or, when the engine passes a field of roughness per
atmospheric column, the roughness of each column it samples. Such a field is a
copy of the surface layer's :math:`z_0` (``SurfaceLayer::get_z0``, which a
fire engine can call on its const surface layer) on the level's
:math:`k = 0` slabs, with its interior and periodic ghost cells filled,
refreshed every step where the sea roughness varies in time. Across a
non-periodic edge of the fire grid's region a column outside it takes the edge
column's roughness. When a log profile is used, the sampler aborts unless
every value is positive and :math:`e\,z_0` does not exceed the lowest height
the profile is evaluated at. ``extract_fire_wind_k0`` gives the wind of the lowest cell of
each atmospheric column and its height above that column's ground, for an
engine driven by the lowest-cell wind; ``compute_fire_surface_height``
(``ERF_FireSurfaceHeight.H``) gives the ground of each fire cell's column.

Fire fields in the ERF plotfile
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

An engine may list fields (``plot_var_names``, names starting with
``fire_``) that the deck can request in :cpp:`erf.plot_vars_1` and
:cpp:`erf.plot_vars_2`, like any ERF variable. The coupler writes the mean of
each over the fire cells under every atmospheric column into the lowest
cell of that column on the fire grid's level, and zero elsewhere. The engine's
own fire-resolution plotfile is separate (:cpp:`erf.fire.plot_int`,
:cpp:`erf.fire.plot_per`, which default to the 3D plotfile schedule).

Coupling modes
--------------

:cpp:`erf.fire.coupling_type` selects which wind the fire sees and whether its
heat returns to the atmosphere:

- ``"passive"``: the fire spreads on the wind from the start of the step and
  its heat flux is never injected. Use it for fast screening runs and for
  tests where the atmosphere should not respond.
- ``"lagged"`` (default): the fire spreads on the wind from the start of the
  step; the flux it produces is stored and injected during the next step's
  Runge-Kutta stages. This one-step explicit lag is the WRF-SFIRE approach
  (Mandel et al., 2011).
- ``"synchronous"``: the fire spreads on the wind *after* the dynamical core
  has advanced, so the spread at step :math:`n+1` already reflects the
  momentum response to the heat injected from step :math:`n`; the flux still
  enters at the next step.

The fire runs once per step of its level in all three modes.

Holding the atmosphere
~~~~~~~~~~~~~~~~~~~~~~

An engine that takes its wind from elsewhere (a prescribed wind, or a wind
field read from a file) does not need the atmosphere to change.
:cpp:`erf.advance_atmosphere = false` then skips the whole step of the
atmosphere (dynamical core, microphysics, radiation, turbulence and surface
schemes): the state of the
atmosphere stays as it was initialized or read from a checkpoint, and each
step advances the time and the fire only. The coupler still hands the engine
the held wind, air temperature and humidity. It needs
:cpp:`erf.fire.coupling_type = "passive"`, :cpp:`erf.fire.smoke_enable = false`,
:cpp:`erf.fixed_dt`, a single level and an engine that does not ask for the
rain of the atmosphere; :cpp:`erf.fixed_dt` is the fire's step
and is not compared with the CFL limit of the flow, so it must suit the
engine's own limit on the step (see :ref:`sec:Inputs`).

Injection into the atmosphere
-----------------------------

The fire-grid fluxes are area-averaged onto the atmospheric columns of the
fire grid's level and distributed vertically with an exponential profile,

.. math::

   H(z) = \frac{Q}{c_p}\, e^{-z/\alpha_g}, \qquad
   \frac{\partial (\rho\theta)}{\partial t} = -\frac{\partial H}{\partial z},

where :math:`z` is height above the first cell center of the column (the
profile's datum, half a cell above the terrain, so the lowest cell takes the
share :math:`1 - e^{-\Delta z_1/\alpha_g}` of the flux, with
:math:`\Delta z_1` the distance from the first cell center to the second, and
nothing is lost below it) and
:math:`\alpha_g` = :cpp:`erf.fire.heat_flux_alfg` (default 45 m) is the
e-folding depth: 37% of the flux remains at 45 m and less than 1% at 225 m.
Each cell's tendency is the flux difference between the profile at its own
center and at the next one, divided by the cell's own thickness (face to
face, from the nodal heights on a terrain-fitted or stretched grid; only a
degenerate cell of zero thickness is floored), so the
column receives :math:`(1 - e^{-z_{top}/\alpha_g})\,Q` on any vertical
spacing, where :math:`z_{top}` is the height of the top cell center above the
first one plus the mean vertical spacing of the level (the profile closes one
mean spacing above the top center). On a uniform grid, heights above the first
center equal the heights of the cell faces above the ground, so each cell takes
the profile between its own faces; on a grid stretched by a constant ratio
:math:`r` the weights (apart from the top cell's) are those of the face-based profile with the e-folding
depth :math:`2\alpha_g/(1+r)`, which places slightly more of the heat in the
lowest cells (about 1 % of the flux moves down at :math:`r = 1.05`). The latent
flux is distributed the same way into the vapor equation (divided by the
latent heat of vaporization) when :cpp:`erf.fire.inject_latent` is true and a
moisture model is active.

:cpp:`erf.fire.heat_profile = bottom_cell` replaces the profile: the whole
sensible and latent flux enters the lowest cell of each column, divided by
that cell's thickness, as in the LSFIRE coupling; :cpp:`erf.fire.heat_flux_alfg`
is then unused and :cpp:`erf.fire.heat_open_fraction` cannot be set. The
default, ``exponential``, is the profile above. Either way the heat enters
through the source term at every Runge-Kutta stage of the step after the
engine released it.

The tendency above is a :math:`\rho\theta` budget: heating :math:`q` per unit
volume gives :math:`\partial\theta/\partial t = q / (\rho c_p \Pi)` with the
Exner function :math:`\Pi = (p/p_0)^{R_d/c_p}`, so the enthalpy
:math:`c_p \Pi\, \partial(\rho\theta)/\partial t` the column receives is
:math:`\Pi` times the flux, 4.5 % short at 850 hPa.
:cpp:`erf.fire.heat_tendency_exner = true` divides the tendency by
:math:`\Pi` of each cell so that the enthalpy integrates to the flux; this
is the default. Setting it to false omits the factor, as WRF-SFIRE does. :cpp:`erf.fire.heat_tendency_density = true`
multiplies the tendency by the air density, so the column receives
:math:`\rho` times the flux (kept for comparison with runs made in that
form); set together, the two factors stack (:math:`\rho / \Pi`). With
:cpp:`erf.fire.fire_debug` the coupling prints the column-integrated heating
against the flux handed in, whose ratio is :math:`1 - e^{-z_{top}/\alpha_g}`
with neither factor (the factors multiply it by the profile-weighted mean of
:math:`\rho`, of :math:`1/\Pi`, or of :math:`\rho/\Pi` with both, essentially
their values near the surface). The Exner factor applies only to sensible
heating. The latent flux is converted to a water-mass flux by dividing by
the latent heat of vaporization :math:`L_v` of ``ERF_Constants.H`` and enters the conserved water-vapor source
without Exner scaling. The optional legacy density multiplier still scales
both the sensible and water-vapor tendencies.

:cpp:`erf.fire.fire_atm_feedback` multiplies both fluxes before injection;
zero gives one-way coupling with the fire still responding to the wind, one
gives the full feedback. At zero the coupling writes nothing into the source,
so with ``source_mode = "overwrite"`` the other theta sources survive there,
while any positive value replaces them.

The cell source is rebuilt by the atmosphere at every Runge-Kutta stage and
the fire tendency is applied after that rebuild. :cpp:`erf.fire.source_mode`
selects how: ``"overwrite"`` (default) replaces the potential-temperature and
vapor slots, which keeps the injected energy independent of the number of
stages but discards any other source already in those slots, such as the
immersed-forcing scalar relaxation, radiative heating or Rayleigh damping;
``"add"`` accumulates the fire tendency into the freshly rebuilt source, once
per stage, so nothing is lost and nothing is double counted. Use ``"add"``
whenever another source writes into those slots: immersed forcing applied on
the slow step (``erf.immersed_forcing_substep = false``, the default when any
level is anelastic or pseudo-incompressible), radiative heating, Rayleigh damping. With immersed forcing on the
acoustic substeps (the compressible default) the scalar relaxation never
meets the slow-step source and the two modes are identical, as they are with
no other source. Because the default would silently drop such a source, a run
that leaves :cpp:`erf.fire.source_mode` unset while the fire injects heat and
the atmosphere has radiation, :cpp:`erf.four_stream_radiation`,
:cpp:`erf.rayleigh_damp_T`, custom theta forcing or subsidence (or custom
moisture forcing with latent heat on), or slow-step immersed forcing stops at
start-up and names them; setting the key to either value is the explicit
choice.

The heat held between steps carries five ghost columns, holding the
neighboring box's value (or the edge column's outside a non-periodic face),
for a reader that samples a halo around each tile.

Levels
~~~~~~

The sensible and latent tendencies and the smoke source go into the source of
the level the fire grid refines (:cpp:`erf.fire.anchor_level`, the finest
level by default) at every Runge-Kutta stage of that level's steps. Outside
the refined region, which has no fire grid, the held heat is zero. Coarser
levels receive the heat through average-down (``erf.coupling_type =
"TwoWay"``), which keeps the volume integral, so the heat on level 0 is the
heat injected on the fire's level. With the fire grid on a coarser level than
the finest, the same average-down replaces the heated cells under the finer
level with unheated ones and that heat is lost, and with ``"OneWay"`` the
finer level never sees it; the coupling warns at start-up whenever the level
is not the finest.

A restart that re-makes the level-0 grids (with
:cpp:`erf.regrid_level_0_on_restart`, or on more ranks than the checkpoint has
level-0 boxes) is not supported with a fire running and stops before
reading the checkpoint.

On a restart the coupling looks for the held heat on every level the
checkpoint holds, not only on the levels of this run's :cpp:`amr.max_level`,
and passes the engine the same finest level to search. A checkpoint whose fire
grid sat on another level or over other columns stops the run naming
:cpp:`erf.fire.anchor_level`, also when the restart has fewer levels than the
run that wrote it.

A finer level around the fire
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

With :cpp:`erf.fire.finest_level_coupling = true` the fire grid may stay on a coarser
level (:cpp:`erf.fire.anchor_level = 0`, say) while a finer level covers the
fire. Where a finer level covers a fire cell, the fire reads that level's wind,
sampled on that level's own columns; elsewhere it reads the wind of its own
level. The terrain slope, air temperature and humidity the fire uses are those of its
own level everywhere. The heat, vapor and smoke go into the fire grid's level and into every
level above it, so the coarse level is heated under and above the fine one and
nothing depends on average-down. The levels above the fire grid's must be one
rectangle, with one refinement ratio in x and y, and
:cpp:`erf.fire.grid_ratio` must be a multiple of the cumulative refinement ratio, so
that a fire cell lies in one column of each level.

:cpp:`erf.fire.region` limits the fire grid to part of its level, so that a fire grid
on level 0 can be fine without covering the domain. The fire cannot leave the
region. The region is cut into boxes by the level's :cpp:`amr.max_grid_size`, not
by the number of ranks, so a run can restart on another number of ranks. Without
:cpp:`erf.fire.region`, a restart on more ranks than the checkpoint has level-0
boxes stops, as the level-0 grids would be re-made under the fire grid.
With :cpp:`erf.fire.advance_with_finer_level = true` the fire steps with the
one level above its own: it takes that level's wind and gives it its fluxes at
every one of those steps, and the fire grid's level takes their mean over its
own step. While that level does not exist, before a delayed ignition with
:cpp:`erf.fire.refine_margin` for instance, the fire steps with its own level.

With :cpp:`erf.fire.refine_margin` that finer level follows the fire. Every
:cpp:`erf.regrid_int` steps it is made one rectangle that covers every burned cell
(level set below zero, so the area behind the front stays refined) and extends
at least the given distances beyond them on the four sides. The sides sit on multiples of
:cpp:`erf.fire.refine_snap` cells of the fire grid's level, so that the rectangle
changes in steps, and it only shrinks when it is more than two such steps too
large. :cpp:`erf.fire.refine_top_cells`, counted in cells of the fire grid's level, stops it below
the top of the domain;
the plume goes on in the coarser level, which is heated too. The rectangle and
the extent of the burned area are written to :cpp:`erf.fire.refine_log_file` at every check.
A new run starts that file afresh, a restart adds to it.
A refinement indicator can give the grids of the level at the start; it needs an
``end_time``, or it keeps its box refined, and the run stops when that box and the fire's
do not form one rectangle. The margins are the buffer around the fire, so
``amr.n_error_buf`` must be 0, the default.

If the level has a wrfinput file of its own, set
:cpp:`erf.regrid_keep_file_maps = true` (see :ref:`sec:Inputs`): cells the rectangle adds then
take their terrain, map factors and land from that file, not from the coarser
level, and the rectangle stays inside the file's region. The run stops at start-up
without it, since the file's whole region would stay refined. The maps are part of
the checkpoint.
In cells that a regrid adds, the vegetation, albedo, emissivity and building heights still
come from the coarser level.

What it is good for, and what it is not:

- Use it with ``erf.coupling_type = "OneWay"``. With ``"TwoWay"`` over steep terrain a
  1 km / 111 m run failed at the edge of the refined level; a run over terrain with it
  prints a warning.
- The fire grid is on level 0 and level 1, the finest, moves. A fire grid on a higher level
  cannot be used: it is built once from its level's boxes, which must then not regrid.
  Level 1 is one rectangle; separate fires are covered by one.
- The margins must leave the flow room to adjust before it reaches the fire, above all on the
  upwind side.
- The top of a low rectangle should stay above the plume (about 1 km, in the runs made so far).
- It does not work with ``erf.fire.coupling_type = "synchronous"``, with
  :cpp:`erf.fire.heat_open_fraction`, or with the wind through open columns of an engine.
  :cpp:`erf.fire.region` does not work with ``erf.dust.enable = true``.

Heat placement around buildings
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

An engine that knows where buildings stand can report, per atmospheric column,
the open fraction :math:`f` of its footprint and the mean roof height :math:`H`
of the rest, above the ground. With :cpp:`erf.fire.heat_open_fraction` the
coupling places the heat accordingly: a cell's share of the exponential profile
is scaled by :math:`f` where the cell lies below the roof, by one above it, and
linearly across the cell that holds the roof (the cell's faces measured from
the ground), and the column is renormalized over the shares that remain,

.. math::

   w_k = \frac{\bigl(e^{-z_k/\alpha_g} - e^{-z_{k+1}/\alpha_g}\bigr)\, s_k}
              {\sum_j \bigl(e^{-z_j/\alpha_g} - e^{-z_{j+1}/\alpha_g}\bigr)\, s_j}
         \,\bigl(1 - e^{-z_{top}/\alpha_g}\bigr),

so the energy injected per column is what the plain profile injects (exactly,
with neither tendency factor; the factors weigh the lifted heat by the
:math:`\rho` or :math:`1/\Pi` of the cells it moves to). With :math:`B` the
plain profile's share in the cells below the roof and
:math:`L = 1 - e^{-z_{top}/\alpha_g}`, the share placed below the roof falls
from :math:`B` to :math:`f B L / (L - (1 - f) B)`, more than :math:`f B`
because the renormalization also raises the cells below the roof; the rest is
lifted above it. An engine
that reports no open fraction leaves the plain profile in place, with a
warning at start-up.

Smoke tracer
------------

With :cpp:`erf.fire.smoke_enable` (which needs :cpp:`erf.transport_scalar`)
the smoke tracer is fed at the surface with

.. math::

   F_{smoke} = \epsilon\, \frac{Q}{H_c} \quad [\mathrm{kg\,m^{-2}\,s^{-1}}],

where :math:`\epsilon` = :cpp:`erf.fire.smoke_emission_factor` (kg of smoke
per kg of fuel, default 0.02) and :math:`H_c` is the heat the engine releases
per kilogram of fuel burned (``FireEngine::smoke_heat_per_kg``). The emission
uses the same held, area-averaged heat flux as the energy injection and is
placed in the lowest atmospheric cell. The tracer is advected and diffused
like any other scalar and is plotted as ``smoke``; its integral is printed
with the other integrated quantities. All passive scalars share one boundary
condition, so on a face that ingests the ``scalar`` boundary plane
(:cpp:`erf.bndry_input_var_names`) the smoke takes the base scalar's plane
values too.

.. _sec:InputsFire:

Inputs
------

These inputs configure the atmosphere side of the fire coupling described above;
they need a build with ``ERF_ENABLE_FIRE=ON``
(``USE_FIRE = TRUE`` with GNU make). The ``erf.fire`` keys are read once at
start-up by ``FireCouplingParams::read()``, which stops the run on a value
outside the range given here, naming the key; the three plotfile keys are read
from ``erf`` with the other output keys. A fire engine reads its own inputs
besides.

+------------------------------------------------+------------------------------------------------------------+--------------------------------+------------------------+
| Parameter                                      | Definition                                                 | Acceptable Values              | Default                |
+================================================+============================================================+================================+========================+
| **erf.fire.enable**                            | Run a fire (needs a fire engine compiled in, see           | Boolean                        | false                  |
|                                                | :ref:`sec:FireCoupling`)                                   |                                |                        |
+------------------------------------------------+------------------------------------------------------------+--------------------------------+------------------------+
| **erf.fire.engine**                            | The fire engine behind the coupling, one of the engines    | String                         | the only one built     |
|                                                | compiled in (ERF_REGISTER_FIRE_ENGINE); required when      |                                |                        |
|                                                | several are; with none, setting it stops the run           |                                |                        |
+------------------------------------------------+------------------------------------------------------------+--------------------------------+------------------------+
| **erf.fire.fire_debug**                        | Print per-step coupling diagnostics                        | Boolean                        | false                  |
+------------------------------------------------+------------------------------------------------------------+--------------------------------+------------------------+
| **erf.fire.grid_ratio**                        | Fire cells per atmospheric cell in x and y; every x,y box  | Integer >= 1                   | 5                      |
|                                                | length on the fire grid's level must divide by it          |                                |                        |
+------------------------------------------------+------------------------------------------------------------+--------------------------------+------------------------+
| **erf.fire.anchor_level**                      | AMR level whose grid the fire grid refines; -1 is the      | -1, or 0 to the finest level   | -1                     |
|                                                | finest level at start-up. Above level 0 the level must     |                                |                        |
|                                                | keep its boxes (erf.regrid_int = -1, and no                |                                |                        |
|                                                | erf.nc_init_file_<lev> at that level or below that starts  |                                |                        |
|                                                | after the run) and cover one rectangle of full-height      |                                |                        |
|                                                | columns; with -1, no such file may start after the run     |                                |                        |
|                                                | above it either; a level below the finest prints a warning |                                |                        |
+------------------------------------------------+------------------------------------------------------------+--------------------------------+------------------------+
| **erf.fire.finest_level_coupling**             | Where finer levels cover the fire grid, read their wind    | Boolean                        | false                  |
|                                                | and heat them too; not with coupling_type = "synchronous"  |                                |                        |
|                                                | or heat_open_fraction. With several fire cells per column  |                                |                        |
|                                                | of the finest level it needs wind_interp = "nearest" or    |                                |                        |
|                                                | advance_with_finer_level                                   |                                |                        |
+------------------------------------------------+------------------------------------------------------------+--------------------------------+------------------------+
| **erf.fire.advance_with_finer_level**          | Step the fire with the one level above its own; needs      | Boolean                        | false                  |
|                                                | finest_level_coupling and anchor_level = amr.max_level - 1 |                                |                        |
+------------------------------------------------+------------------------------------------------------------+--------------------------------+------------------------+
| **erf.fire.region**                            | Part of its level the fire grid covers [m]: x low, y low,  | 4 Reals                        | the whole level        |
|                                                | x high, y high, on that level's cell faces; the fire       |                                |                        |
|                                                | cannot leave it                                            |                                |                        |
+------------------------------------------------+------------------------------------------------------------+--------------------------------+------------------------+
| **erf.fire.refine_margin**                     | The level above the fire grid's follows the fire: least    | 4 Reals >= 0                   | not set (off)          |
|                                                | distance [m] from the burned cells to its x low, x high, y |                                |                        |
|                                                | low and y high side; needs erf.regrid_int > 0,             |                                |                        |
|                                                | finest_level_coupling, coupling_type = "lagged",           |                                |                        |
|                                                | anchor_level = 0 and amr.max_level = 1                     |                                |                        |
+------------------------------------------------+------------------------------------------------------------+--------------------------------+------------------------+
| **erf.fire.refine_snap**                       | Its sides sit on multiples of this many cells of the fire  | Integer >= 1                   | 4                      |
|                                                | grid's level; a multiple of amr.blocking_factor /          |                                |                        |
|                                                | amr.ref_ratio                                              |                                |                        |
+------------------------------------------------+------------------------------------------------------------+--------------------------------+------------------------+
| **erf.fire.refine_top_cells**                  | Height of that level in cells from the ground; 0 is the    | Integer >= 0                   | 0                      |
|                                                | full height; a multiple of amr.blocking_factor /           |                                |                        |
|                                                | amr.ref_ratio in z                                         |                                |                        |
+------------------------------------------------+------------------------------------------------------------+--------------------------------+------------------------+
| **erf.fire.refine_log_file**                   | CSV of the rectangle and the extent of the burned area at  | String                         | fire_refinement.csv    |
|                                                | every regrid check                                         |                                |                        |
+------------------------------------------------+------------------------------------------------------------+--------------------------------+------------------------+
| **erf.fire.coupling_type**                     | Wind used by the fire and whether its heat is injected     | "passive", "lagged",           | "lagged"               |
|                                                |                                                            | "synchronous"                  |                        |
+------------------------------------------------+------------------------------------------------------------+--------------------------------+------------------------+
| **erf.fire.heat_flux_alfg**                    | E-folding height of the injected heat [m]                  | Real > 0                       | 45.0                   |
+------------------------------------------------+------------------------------------------------------------+--------------------------------+------------------------+
| **erf.fire.fire_atm_feedback**                 | Multiplier on the injected fluxes; 0 is one-way coupling   | Real >= 0                      | 1.0                    |
+------------------------------------------------+------------------------------------------------------------+--------------------------------+------------------------+
| **erf.fire.inject_latent**                     | Inject the latent flux into the vapor equation when        | Boolean                        | true                   |
|                                                | moisture is active                                         |                                |                        |
+------------------------------------------------+------------------------------------------------------------+--------------------------------+------------------------+
| **erf.fire.source_mode**                       | Replace the theta and vapor source slots or add to the     | "overwrite", "add"             | "overwrite"            |
|                                                | rebuilt stage source. Left at the default with another     |                                |                        |
|                                                | theta source on the fire level (radiation, Rayleigh        |                                |                        |
|                                                | damping of T, custom forcing or subsidence, slow-step      |                                |                        |
|                                                | immersed forcing) the run stops: set it explicitly         |                                |                        |
+------------------------------------------------+------------------------------------------------------------+--------------------------------+------------------------+
| **erf.fire.heat_open_fraction**                | Place the injected heat by the open fraction and roof      | Boolean                        | false                  |
|                                                | height the engine reports per column                       |                                |                        |
+------------------------------------------------+------------------------------------------------------------+--------------------------------+------------------------+
| **erf.fire.heat_tendency_density**             | Multiply the injected tendency by the air density          | Boolean                        | false                  |
|                                                | (injects rho times the flux; for comparison with runs made |                                |                        |
|                                                | in that form)                                              |                                |                        |
+------------------------------------------------+------------------------------------------------------------+--------------------------------+------------------------+
| **erf.fire.heat_tendency_exner**               | Divide the rho theta tendency by the cell's Exner function | Boolean                        | true                   |
|                                                | so the column enthalpy integrates to the fire flux; false  |                                |                        |
|                                                | (WRF-SFIRE's form) injects Pi times the flux               |                                |                        |
+------------------------------------------------+------------------------------------------------------------+--------------------------------+------------------------+
| **erf.fire.heat_profile**                      | How the fire heat is placed in the column: "exponential"   | String                         | exponential            |
|                                                | (e-folding erf.fire.heat_flux_alfg, WRF-SFIRE) or          |                                |                        |
|                                                | "bottom_cell" (all of it in the lowest cell, as LSFIRE)    |                                |                        |
+------------------------------------------------+------------------------------------------------------------+--------------------------------+------------------------+
| **erf.fire.smoke_enable**                      | Inject the smoke tracer (needs erf.transport_scalar =      | Boolean                        | false                  |
|                                                | true)                                                      |                                |                        |
+------------------------------------------------+------------------------------------------------------------+--------------------------------+------------------------+
| **erf.fire.smoke_emission_factor**             | Smoke mass per unit fuel burned [kg/kg]; needs             | Real >= 0                      | 0.02                   |
|                                                | ``erf.fire.smoke_enable = true`` (set without it the run   |                                |                        |
|                                                | stops, or warns when ``smoke_enable = false`` or           |                                |                        |
|                                                | ``erf.fire.enable = false`` is given)                      |                                |                        |
+------------------------------------------------+------------------------------------------------------------+--------------------------------+------------------------+
| **erf.fire.plot_file**                         | Prefix of the engine's fire plotfile                       | String                         | ``plt_fire_``          |
+------------------------------------------------+------------------------------------------------------------+--------------------------------+------------------------+
| **erf.fire.plot_int**                          | Steps between fire plotfiles; <= 0 disables. With neither  | Integer                        | erf.plot_int_1         |
|                                                | this nor plot_per given, both take erf.plot_int_1 and      |                                |                        |
|                                                | erf.plot_per_1 (the old erf.fire_plot_* keys stop the run) |                                |                        |
+------------------------------------------------+------------------------------------------------------------+--------------------------------+------------------------+
| **erf.fire.plot_per**                          | Seconds between fire plotfiles; <= 0 disables              | Real                           | erf.plot_per_1         |
+------------------------------------------------+------------------------------------------------------------+--------------------------------+------------------------+

References
----------

- Mandel, J., Beezley, J. D. and Kochanski, A. K. (2011). Coupled atmosphere-wildland fire modeling with WRF 3.3 and SFIRE 2011. Geoscientific Model Development, 4, 591-610.
