.. role:: cpp(code)
  :language: c++

.. _sec:Inputs:

******
Inputs
******
.. toctree::
   :maxdepth: 3

   ProblemInputs

The ERF executable reads run-time information from an inputs file which you name on the command line.
This section describes the inputs which can be specified either in the inputs file or on the command line.
A value specified on the command line will override a value specified in the inputs file.
An inputs file may include others with ``FILE = <name>`` lines, for instance to share one set of
settings between two decks. As in AMReX ParmParse, the name is opened relative to the directory ERF
runs in, with ``$AMREX_INPUTS_FILE_PREFIX`` in front when that is set. A file may re-set a key that
a file it included earlier set (a base deck included first and then overridden; the last value
wins), and ``UNSET = <key>`` drops a key so that it may be set again. Otherwise every input is set
in one place: ERF refuses to start when a key appears twice in one file, in two files included side
by side, or in a file and again in a file it includes afterwards, and names both places.

Inputs with the ``prob.`` prefix are not listed here: they are read by the
individual problem setups rather than by ERF itself, so the same name means
different things in different problems.  They are indexed by problem in
:ref:`sec:ProblemInputs`.

.. note:: **Where to find an input.** Every input ERF reads is listed either on this page
   or on the page of the application it belongs to, under APPLICATIONS. An input that
   only one application uses is listed with that application, and this page has a short
   pointer to it in the section where it would otherwise be. The application pages that
   hold their own inputs are:

   - :ref:`sec:Buildings`: the building inputs ``erf.buildings_type``,
     ``erf.buildings_file_name``, ``erf.buildings_fc_factories`` and
     ``erf.building_if_lev_active``
     (:ref:`sec:BuildingsInputs`), the surface energy balance of the walls and roofs
     ``erf.ibseb.*`` (:ref:`sec:IBSEBInputs`), and the STL building geometry
     ``erf.buildings_stl_*`` and ``erf.buildings_only`` (:ref:`sec:EBBuildingsSTLInputs`).
   - :ref:`sec:FireCoupling`: the fire coupling inputs ``erf.fire.*``
     (:ref:`sec:InputsFire`).
   - :ref:`sec:FloodCoupling`: the flood coupling inputs ``erf.flood.*``
     (:ref:`sec:InputsFlood`).
   - :ref:`sec:StructureCoupling`: the structure model input ``erf.structures.model``
     (:ref:`sec:InputsStructures`).

.. _inputs-governing-equations:

Governing Equations
===================
+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| Parameter                       | Definition                                               | Acceptable Values  | Default          |
+=================================+==========================================================+====================+==================+
| **erf.compressibility_type**    | Equation set at each AMR level (per-level).              | FullyCompressible, | Fully-           |
|                                 | FullyCompressible solves the compressible equations.     | Anelastic,         | Compressible     |
|                                 | Anelastic holds the density at its base-state value      | Pseudo-            |                  |
|                                 | and projects the velocity; it sets                       | Incompressible     |                  |
|                                 | ``project_initial_velocity=1``, ``fixed_density=1``,     |                    |                  |
|                                 | and never substeps acoustically. The stored              |                    |                  |
|                                 | ``buoyancy_type=3`` does not select the buoyancy         |                    |                  |
|                                 | kernel. PseudoIncompressible evolves the density,        |                    |                  |
|                                 | enforces div(rho_0 theta_0 u) = S with a                 |                    |                  |
|                                 | variable-coefficient projection, and sets                |                    |                  |
|                                 | ``project_initial_velocity=1``, ``fixed_density=0``      |                    |                  |
|                                 | and ``buoyancy_type=1``; see                             |                    |                  |
|                                 | :ref:`PseudoIncompressibleEquations`.                    |                    |                  |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.buoyancy_type**           | Compressible choices: 1=full density departure;          | 1, 2, 3, 4         | 1 (3 if          |
|                                 | 2/3=identical temperature approximations;                |                    | anelastic)       |
|                                 | 4=potential-temperature approximation. Anelastic uses a  |                    |                  |
|                                 | separate kernel. PseudoIncompressible evolves the        |                    |                  |
|                                 | density as compressible does and always uses 1; another  |                    |                  |
|                                 | value there is replaced by 1 with a warning. See         |                    |                  |
|                                 | :ref:`Buoyancy`.                                         |                    |                  |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.use_fft**                 | Use FFT rather than multigrid to solve the Poisson       | Boolean            | false            |
|                                 | equations, where supported.                              |                    |                  |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.mg_v**                    | Multigrid Poisson solver verbosity.                      | Integer >= 0       | 0                |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.fixed_density**           | Hold dry density fixed in time (per level). Always 1 on  | 0, 1               | 0 (1 if          |
|                                 | anelastic levels and always 0 on pseudo-incompressible   |                    | anelastic)       |
|                                 | levels, which evolve the density as compressible levels  |                    |                  |
|                                 | do. A user value that disagrees is ignored with a        |                    |                  |
|                                 | warning.                                                 |                    |                  |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.c_p**                     | Runtime dry-air heat capacity [J/(kg K)] for selected    | Real > 0           | 1004.5           |
|                                 | thermodynamics and forcing. It does not change fixed EOS |                    |                  |
|                                 | exponent Gamma=1.4; nondefault values can make EOS       |                    |                  |
|                                 | inverse relations inconsistent. See                      |                    |                  |
|                                 | :ref:`GoverningEquations`.                               |                    |                  |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.gradp_type**              | which horizontal pressure gradient formulation to use    | ChainRule,         | ChainRule        |
|                                 | with terrain-fitted coordinates: ChainRule for dp/dx     | HydrostaticHybrid  |                  |
|                                 | along the coordinate surface with a dp/dz correction;    |                    |                  |
|                                 | HydrostaticHybrid for the same with the hydrostatic part |                    |                  |
|                                 | of the perturbational pressure carried to the height of  |                    |                  |
|                                 | the face exactly, and only the non-hydrostatic remainder |                    |                  |
|                                 | differenced. Used only in fully compressible runs;       |                    |                  |
|                                 | anelastic and pseudo-incompressible runs take the        |                    |                  |
|                                 | pressure gradient from the projection. The former        |                    |                  |
|                                 | integer values 0 and 2 are still accepted, with a        |                    |                  |
|                                 | warning. The acoustic substeps apply the same stencil to |                    |                  |
|                                 | the pressure and density increments, so the choice also  |                    |                  |
|                                 | acts in the fast step (except with MovingFittedMesh,     |                    |                  |
|                                 | whose substeps use ChainRule). See :ref:`sec:HorizPGF`.  |                    |                  |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.gradp_2nd_order_bndry**   | with gradp_type = ChainRule, take dp/dz at the bottom    | Boolean            | false            |
|                                 | and top of the domain from the second-order one-sided    |                    |                  |
|                                 | difference through the three nearest cells rather than   |                    |                  |
|                                 | the first-order two-point one (only used in fully        |                    |                  |
|                                 | compressible runs). See :ref:`sec:HorizPGF`.             |                    |                  |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.use_pert_pres_gradient**  | if true, the lateral pressure gradient in the momentum   | Boolean            | true             |
|                                 | equation uses horizontal derivatives of the              |                    |                  |
|                                 | perturbational pressure; if false, of the full pressure  |                    |                  |
|                                 | (only used with gradp_type = ChainRule, and only in      |                    |                  |
|                                 | fully compressible runs)                                 |                    |                  |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.transport_scalar**        | transport the passive scalar component                   | Boolean            | true             |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.combine_scalar_fluxes**   | advect and diffuse the slow scalars with one combined    | Boolean            | true             |
|                                 | flux per face: faster on GPUs, and the same to roundoff. |                    |                  |
|                                 | Used only with constant dz and no terrain or EB          |                    |                  |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.use_lagged_delta_rt**     | use the lagged (rho*theta) increment in the fast         | Boolean            | true             |
|                                 | integrator; may only be set to false when                |                    |                  |
|                                 | ``terrain_type`` = ``MovingFittedMesh``                  |                    |                  |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+

.. note::

   To use the FFT solver if running with anelastic, you must set USE_FFT = TRUE if using gmake
   or ERF_ENABLE_FFT if using cmake.

.. _inputs-problem-geometry:

Problem Geometry
================

List of Parameters
------------------

+--------------------------+-----------------+-----------------+-------------+
| Parameter                | Definition      | Acceptable      | Default     |
|                          |                 | Values          |             |
+==========================+=================+=================+=============+
| **geometry.prob_lo**     | physical        | Real            | 0 0 0       |
|                          | location of low |                 |             |
|                          | corner of the   |                 |             |
|                          | domain          |                 |             |
+--------------------------+-----------------+-----------------+-------------+
| **geometry.prob_hi**     | physical        | Real            | must be set |
|                          | location of     |                 | unless      |
|                          | high corner of  |                 | prob_extent |
|                          | the domain      |                 | is set      |
+--------------------------+-----------------+-----------------+-------------+
| **geometry.prob_extent** | physical size   | Real            | must be set |
|                          | of the domain   |                 | unless      |
|                          | in each         |                 | prob_hi     |
|                          | direction       |                 | is set      |
+--------------------------+-----------------+-----------------+-------------+
| **geometry.is_periodic** | is the domain   | 0 if false, 1   | 0 0 0       |
|                          | periodic in     | if true         |             |
|                          | this direction  |                 |             |
+--------------------------+-----------------+-----------------+-------------+

.. note::

   The extent of the domain may be specified either by **geometry.prob_hi** or by
   **geometry.prob_extent**, where ``prob_hi = prob_lo + prob_extent``.  Exactly one
   of the two must be given; specifying both is an error.  Since **geometry.prob_lo**
   defaults to 0 in every direction, a domain whose low corner is at the origin can be
   defined by setting **geometry.prob_extent** alone, i.e. without setting either
   **geometry.prob_lo** or **geometry.prob_hi**.

   These parameters may also be given with the ``erf`` prefix, i.e. as **erf.prob_lo**,
   **erf.prob_hi**, **erf.prob_extent** and **erf.is_periodic**, but the ``erf``- and
   ``geometry``-prefixed forms may not be mixed.  Note that if the ``erf`` prefix is used,
   then **erf.prob_lo** must be set explicitly along with **erf.prob_hi** or
   **erf.prob_extent**.

Examples of Usage
-----------------

-  **geometry.prob_lo** = 0 0 0
   defines the low corner of the domain at (0,0,0) in physical space.

-  **geometry.prob_hi** = 1.e8 2.e8 2.e8
   defines the high corner of the domain at (1.e8,2.e8,2.e8) in
   physical space.

-  **geometry.prob_extent** = 1.e8 2.e8 2.e8
   defines a domain of size (1.e8,2.e8,2.e8) in physical space; combined with
   the default **geometry.prob_lo** = 0 0 0, this is equivalent to the two
   examples above.

-  **geometry.is_periodic** = 0 1 0
   says the domain is periodic in the y-direction only.

.. _inputs-domain-boundary-conditions:

Domain Boundary Conditions
==========================
Domain boundary conditions in ERF may be broadly categorized as ``ideal`` or ``real`` where
the ideal BC types correspond those found in classic fluid solvers and real correspond to an
external data source that may be based upon observation data. The inputs for these types of BCs
are given in more detail in :ref:`sec:LateralBoundaryConditions`. We briefly note that the supported
ideal BC types are ``inflow``, ``inflow_outflow``, ``outflow``, ``ho_outflow``, ``open``,
``slipwall``, ``noslipwall``, ``symmetry`` and ``surface_layer``. The type strings are matched
case-insensitively, so e.g. ``NoSlipWall`` and ``noslipwall`` are equivalent.

The ``<face>`` keys above may also be given with an ``erf.`` prefix -- ERF looks
for ``erf.xlo.type`` first and falls back to ``xlo.type`` -- but every inputs
file in the repository uses the un-prefixed form shown here.

The inputs that configure a ``surface_layer`` boundary are collected in
:ref:`sec:SurfaceLayerInputs`, and :ref:`sec:surface_layer` gives the
formulation.

One further family is documented on its own page rather than here:

* the inputs that configure the inflow perturbation selected by
  ``erf.perturbation_type`` -- ``erf.perturbation_box_dims``,
  ``erf.perturbation_direction``, ``erf.perturbation_layers``,
  ``erf.perturbation_offset``, ``erf.perturbation_nondimensional``,
  ``erf.perturbation_T_infinity``, ``erf.perturbation_T_intensity``,
  ``erf.perturbation_Ug``, ``erf.perturbation_Ec``, ``erf.perturbation_w_amp``, ``erf.perturbation_klo``,
  ``erf.perturbation_khi``, ``erf.perturbation_auto``,
  ``erf.perturbation_auto_period``, ``erf.perturbation_auto_pbl_fraction``,
  ``erf.perturbation_uniform_refresh``, ``erf.perturbation_refresh_vertical_mode``, ``erf.perturbation_refresh_height`` and
  ``erf.perturbation_refresh_wind_period`` -- are described in
  :ref:`sec:InflowTurbulenceGeneration`.


.. _list-of-parameters-1:

List of Parameters
------------------

+-----------------------------+----------------------------------------------------------+--------------------+------------------+
| Parameter                   | Definition                                               | Acceptable Values  | Default          |
+=============================+==========================================================+====================+==================+
| **xlo.type**                | boundary type of the xlo face                            | inflow, outflow,   | must be set if   |
|                             |                                                          | inflow_outflow,    | the direction is |
|                             |                                                          | open, ho_outflow,  | not periodic     |
|                             |                                                          | slipwall,          |                  |
|                             |                                                          | noslipwall,        |                  |
|                             |                                                          | symmetry,          |                  |
|                             |                                                          | surface_layer      |                  |
+-----------------------------+----------------------------------------------------------+--------------------+------------------+
| **xhi.type**                | boundary type of the xhi face                            | inflow, outflow,   | must be set if   |
|                             |                                                          | inflow_outflow,    | the direction is |
|                             |                                                          | open, ho_outflow,  | not periodic     |
|                             |                                                          | slipwall,          |                  |
|                             |                                                          | noslipwall,        |                  |
|                             |                                                          | symmetry,          |                  |
|                             |                                                          | surface_layer      |                  |
+-----------------------------+----------------------------------------------------------+--------------------+------------------+
| **ylo.type**                | boundary type of the ylo face                            | inflow, outflow,   | must be set if   |
|                             |                                                          | inflow_outflow,    | the direction is |
|                             |                                                          | open, ho_outflow,  | not periodic     |
|                             |                                                          | slipwall,          |                  |
|                             |                                                          | noslipwall,        |                  |
|                             |                                                          | symmetry,          |                  |
|                             |                                                          | surface_layer      |                  |
+-----------------------------+----------------------------------------------------------+--------------------+------------------+
| **yhi.type**                | boundary type of the yhi face                            | inflow, outflow,   | must be set if   |
|                             |                                                          | inflow_outflow,    | the direction is |
|                             |                                                          | open, ho_outflow,  | not periodic     |
|                             |                                                          | slipwall,          |                  |
|                             |                                                          | noslipwall,        |                  |
|                             |                                                          | symmetry,          |                  |
|                             |                                                          | surface_layer      |                  |
+-----------------------------+----------------------------------------------------------+--------------------+------------------+
| **zlo.type**                | boundary type of the zlo face                            | inflow, outflow,   | must be set if   |
|                             |                                                          | inflow_outflow,    | the direction is |
|                             |                                                          | open, ho_outflow,  | not periodic     |
|                             |                                                          | slipwall,          |                  |
|                             |                                                          | noslipwall,        |                  |
|                             |                                                          | symmetry,          |                  |
|                             |                                                          | surface_layer      |                  |
+-----------------------------+----------------------------------------------------------+--------------------+------------------+
| **zhi.type**                | boundary type of the zhi face                            | inflow, outflow,   | must be set if   |
|                             |                                                          | inflow_outflow,    | the direction is |
|                             |                                                          | open, ho_outflow,  | not periodic     |
|                             |                                                          | slipwall,          |                  |
|                             |                                                          | noslipwall,        |                  |
|                             |                                                          | symmetry,          |                  |
|                             |                                                          | surface_layer      |                  |
+-----------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.perturbation_type**   | type of inflow turbulence generation used at a level     | None, Source,      | None             |
|                             | (per-level).  See :ref:`sec:InflowTurbulenceGeneration`  | Direct, CPM, CPM_W |                  |
+-----------------------------+----------------------------------------------------------+--------------------+------------------+
| **<face>.density**          | density imposed at a ``slipwall`` or ``noslipwall``      | Real > 0           | not set          |
|                             | face, where it may not be combined with                  |                    |                  |
|                             | ``<face>.density_grad``; or the inflow density of an     |                    |                  |
|                             | ``inflow`` or ``inflow_outflow`` face (see               |                    |                  |
|                             | :ref:`sec:LateralBoundaryConditions`).  Rejected on      |                    |                  |
|                             | every face in anelastic and pseudo-incompressible runs   |                    |                  |
+-----------------------------+----------------------------------------------------------+--------------------+------------------+
| **<face>.density_grad**     | Neumann gradient of density imposed at a ``slipwall`` or | Real               | 0.0              |
|                             | ``noslipwall`` face; may not be combined with            |                    |                  |
|                             | ``<face>.density``, and is rejected in anelastic and     |                    |                  |
|                             | pseudo-incompressible runs                               |                    |                  |
+-----------------------------+----------------------------------------------------------+--------------------+------------------+
| **<face>.theta**            | potential temperature imposed at a ``slipwall`` or       | Real > 0           | not set          |
|                             | ``noslipwall`` face; may not be combined with            |                    |                  |
|                             | ``<face>.theta_grad``                                    |                    |                  |
+-----------------------------+----------------------------------------------------------+--------------------+------------------+
| **<face>.theta_grad**       | Neumann gradient of potential temperature imposed at a   | Real               | 0.0              |
|                             | ``slipwall`` or ``noslipwall`` face; a face with neither |                    |                  |
|                             | key defaults to a zero gradient (adiabatic)              |                    |                  |
+-----------------------------+----------------------------------------------------------+--------------------+------------------+
| **<face>.qv**               | water-vapor mixing ratio imposed at a ``noslipwall``     | Real >= 0          | not set          |
|                             | face; read only for no-slip walls and with an active     |                    |                  |
|                             | moisture model                                           |                    |                  |
+-----------------------------+----------------------------------------------------------+--------------------+------------------+
| **<face>.velocity**         | velocity imposed at an ``inflow`` face.  Required on an  | 3 Reals            | must be set      |
|                             | inflow face unless ``<face>.dirichlet_file`` or          |                    |                  |
|                             | ``<face>.inflow_profile`` is given                       |                    |                  |
+-----------------------------+----------------------------------------------------------+--------------------+------------------+
| **<face>.dirichlet_file**   | file of height-varying Dirichlet inflow data, used in    | String             | None             |
|                             | place of ``<face>.velocity``                             |                    |                  |
+-----------------------------+----------------------------------------------------------+--------------------+------------------+
| **<face>.read_prim_theta**  | the ``dirichlet_file`` supplies theta rather than        | Boolean            | true             |
|                             | (rho*theta); read only when that file is given           |                    |                  |
+-----------------------------+----------------------------------------------------------+--------------------+------------------+
| **<face>.inflow_profile**   | terrain-following inflow on an ``inflow`` or             | log_law, file      | None             |
|                             | ``inflow_outflow`` face: each boundary cell takes the    |                    |                  |
|                             | profile at its own height above the ground beneath it.   |                    |                  |
|                             | ``log_law`` uses ``inflow_log_law.*``; ``file`` reads    |                    |                  |
|                             | ``<face>.inflow_profile_file``.  Replaces                |                    |                  |
|                             | ``<face>.velocity``; cannot be combined with             |                    |                  |
|                             | ``dirichlet_file``.  See Boundary Conditions             |                    |                  |
+-----------------------------+----------------------------------------------------------+--------------------+------------------+
| **<face>.nonreflecting**    | let upstream-propagating acoustic waves leave through    | Boolean            | false            |
|                             | the face instead of reflecting off the Dirichlet         |                    |                  |
|                             | boundary                                                 |                    |                  |
+-----------------------------+----------------------------------------------------------+--------------------+------------------+
| **<face>.scalar**           | passive-scalar value imposed at an ``inflow`` face;      | Real               | 0.0              |
|                             | ignored when the scalar is ingested from boundary planes |                    |                  |
+-----------------------------+----------------------------------------------------------+--------------------+------------------+
| **<face>.qc**               | cloud-water mixing ratio imposed at an ``inflow`` face;  | Real >= 0          | not set          |
|                             | read only with an active moisture model, and ignored     |                    |                  |
|                             | when ingested from boundary planes                       |                    |                  |
+-----------------------------+----------------------------------------------------------+--------------------+------------------+
| **<face>.KE**               | turbulent kinetic energy imposed at an ``inflow`` face;  | Real >= 0          | not set          |
|                             | ignored when ingested from boundary planes               |                    |                  |
+-----------------------------+----------------------------------------------------------+--------------------+------------------+


.. _inputs-resolution:

Resolution
==========

.. _list-of-parameters-2:

List of Parameters
------------------

+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| Parameter                          | Definition                                               | Acceptable Values  | Default          |
+====================================+==========================================================+====================+==================+
| **amr.n_cell**                     | number of cells in each direction at the coarsest level  | Integer > 0        | must be set      |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **amr.max_level**                  | number of levels of refinement above the coarsest level  | Integer >= 0       | must be set      |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **amr.ref_ratio**                  | ratio of coarse to fine grid spacing between subsequent  | Integer >= 1 (one  | 2 for all levels |
|                                    | levels, in every direction                               | per level)         |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **amr.ref_ratio_vect**             | ratio of coarse to fine grid spacing between subsequent  | 3 integers >= 1    | 2 for all levels |
|                                    | levels, per direction                                    | per level, one per | and directions   |
|                                    |                                                          | coordinate         |                  |
|                                    |                                                          | direction          |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.regrid_int**                 | how often to regrid. A wrfinput or met_em nest that      | Integer > 0 (if    | -1               |
|                                    | starts after the run regrids from level 0 when it        | negative, no       |                  |
|                                    | starts, whatever this is (see                            | regridding)        |                  |
|                                    | :ref:`sec:nested-wrfinput`)                              |                    |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.regrid_keep_file_maps**      | a level with a wrfinput file of its own keeps that       | Boolean            | false            |
|                                    | file's terrain, map factors, land and position maps, and |                    |                  |
|                                    | the cells a regrid adds take them from there, not from   |                    |                  |
|                                    | the coarser level. The level must start on the whole     |                    |                  |
|                                    | region of its file; the maps are in the checkpoint. Used |                    |                  |
|                                    | with a level that follows the fire                       |                    |                  |
|                                    | (:ref:`sec:FireCoupling`)                                |                    |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **amr.regrid_on_restart**          | should we regrid immediately after restarting            | 0 or 1             | 0                |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **amr.regrid_level_0_on_restart**  | should we regrid level immediately after restarting      | Boolean            | false            |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **amr.iterate_grids**              | do we iterate on the grids?                              | Boolean            | true             |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.n_cell**                     | number of cells in each coordinate direction; an         | 3 Integers         | must set this or |
|                                    | accepted alternative to ``amr.n_cell``.  Specifying both |                    | ``amr.n_cell``   |
|                                    | aborts the run                                           |                    |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+

Note: if **amr.max_level** = 0 then you do not need to set
**amr.ref_ratio** or **erf.regrid_int**.

.. _examples-of-usage-2:

Examples of Usage
-----------------

-  **amr.n_cell** = 32 64 64

   would define the domain to have 32 cells in the x-direction, 64 cells
   in the y-direction, and 64 cells in the z-direction *at the coarsest level*.

-  | **amr.max_level** = 2
   | would allow a maximum of 2 refined levels in addition to the coarse
     level. Note that these additional levels will only be created only
     if the tagging criteria are such that cells are flagged as needing
     refinement. The number of refined levels in a calculation must be
     :math:`\leq` **amr.max_level**, but can change in time and need not
     always be equal to **amr.max_level**.

-  | **amr.ref_ratio** = 2 3
   | would set factor 2 refinement between levels 0 and 1, and factor 3
     refinement between levels 1 and 2. Note that you must have at least
     **amr.max_level** values of **amr.ref_ratio** (Additional values
     may appear in that line and they will be ignored).

-  | **amr.ref_ratio_vect** = 2 4 3
   | with **amr.max_level** = 1, this would set factor {2 in x-dir, 4 in y-dir,
     3 in z-dir} refinement between levels 0 and 1.  Note that you must specify
     3 values for every refined level, i.e. 3 :math:`\times` **amr.max_level**
     values in all, ordered (x,y,z) for level 0, then (x,y,z) for level 1, and
     so on.  **amr.ref_ratio** and **amr.ref_ratio_vect** may not both be given.

-  | **amr.ref_ratio_vect** = 2 2 1
   | refines by a factor of 2 in x and y but not at all in z, so the fine level
     has the same vertical grid spacing as the coarse level.  Note that
     **amr.ref_ratio** cannot express this, since it applies a single ratio in
     all three directions; see :ref:`MeshRefinement` for the distinction between
     refining in z and creating a finer level over a region.  With
     **erf.init_type** = WRFInput, the third slot also decides whether the wrfinput
     data is refined in the vertical as it is read; see :ref:`sec:nested-wrfinput`.

-  | **erf.regrid_int** = 2
   | tells the code to regrid every 2 steps. Thus in this example, new
     level-1 grids will be created every 2 level-0 time steps, and new
     level-2 grids will be created every 2 level-1 time steps.


.. _inputs-grid-stretching:

Grid Stretching
===============

This automatically activates **erf.terrain_type = StaticFittedMesh**. By default, the
problem-specific terrain is initialized to be flat at **geometry.prob_lo** in z.
These inputs are used to automatically generate the staggered z levels used to
calculate the grid metric transformation. Alternatively, arbitrary z levels may
be specified with the **erf.terrain_z_levels** parameter, which must start at
**geometry.prob_lo** in z (the surface) and rise to the domain height.

.. _list-of-parameters-3:

List of Parameters
------------------

+--------------------------------+----------------------------------------------------------+--------------------+--------------------------------+
| Parameter                      | Definition                                               | Acceptable Values  | Default                        |
+================================+==========================================================+====================+================================+
| **erf.grid_stretching_ratio**  | ratio by which each vertical cell size is increased      | 0, or Real >= 1    | 0 (no stretching)              |
|                                | relative to the one below it.  If set, the mesh type     |                    |                                |
|                                | becomes ``StretchedDz`` and ``erf.initial_dz`` must also |                    |                                |
|                                | be given                                                 |                    |                                |
+--------------------------------+----------------------------------------------------------+--------------------+--------------------------------+
| **erf.initial_dz**             | vertical cell size of the lowest cell when generating a  | Real > 0           | must be set if                 |
|                                | stretched vertical mesh; required when                   |                    | ``erf.grid_stretching_ratio``  |
|                                | ``grid_stretching_ratio`` >= 1.  If given without        |                    | is set                         |
|                                | ``grid_stretching_ratio``, the ratio is solved for so    |                    |                                |
|                                | that the grid closes on ``geometry.prob_hi`` in z        |                    |                                |
+--------------------------------+----------------------------------------------------------+--------------------+--------------------------------+
| **erf.terrain_z_levels**       | explicit list of nominal (terrain-free) staggered z      | List of Reals      | None                           |
|                                | levels; specifying these makes the mesh type             |                    |                                |
|                                | ``StretchedDz``.  See :ref:`sec:Meshing`                 |                    |                                |
+--------------------------------+----------------------------------------------------------+--------------------+--------------------------------+
| **erf.mesh_type**              | vertical mesh type; normally set from the terrain and    | ConstantDz,        | set from other inputs          |
|                                | stretching options rather than directly                  | StretchedDz,       |                                |
|                                |                                                          | VariableDz         |                                |
+--------------------------------+----------------------------------------------------------+--------------------+--------------------------------+

.. _notes-1:

Notes
-----

- If both **erf.terrain_z_levels** and **erf.grid_stretching_ratio** (or
  **erf.initial_dz**) are specified, the simple grid stretching will be ignored.
- With **erf.grid_stretching_ratio** and **erf.initial_dz** both given, the top of
  the grid is wherever the stretched layers end, which need not be
  **geometry.prob_hi** in z.  ERF then prints a warning giving that top and
  uses it as the physical top of the domain; on any mesh other than
  ``ConstantDz``, **geometry.prob_lo** and **geometry.prob_hi** in z only bound
  the computational coordinate.  With **erf.initial_dz** alone, the constant ratio
  :math:`r` is instead solved for so that :math:`dz_0 (r^{n_z} - 1)/(r - 1)`
  fills the domain from **geometry.prob_lo** to **geometry.prob_hi** in z exactly.  An
  **erf.initial_dz** at or above the uniform spacing gives a uniform grid, and
  an explicit **erf.grid_stretching_ratio** = 0 turns stretching off even when
  **erf.initial_dz** is given.  This
  applies to idealized cases and to cases initialized from met_em files; a
  wrfinput case builds its grid from the file instead.
- The number of input **erf.terrain_z_levels** must be equal **amr.n_cell** in
  the z direction + 1.
- Every vertical grid -- uniform, stretched (**erf.grid_stretching_ratio** or
  **erf.initial_dz**) or given by **erf.terrain_z_levels** -- starts at
  **geometry.prob_lo** in z, and a flat surface sits there.  The former input
  **erf.zsurface** is no longer accepted; set **geometry.prob_lo** in z instead.

.. _examples-of-usage-3:

Examples of Usage
-----------------

-  **erf.grid_stretching_ratio** = 1.025

-  | **erf.initial_dz** = 5.0
   | the first cell center would be at z=2.5

-  | **erf.initial_dz** = 5.0 (with no **erf.grid_stretching_ratio**)
   | the stretching ratio is solved for so the grid closes on **geometry.prob_hi**


.. _inputs-regridding:

Regridding
==========

Overview
--------

The user defines how to tag individual cells at a given level for refinement.
This list of tagged cells is sent to a grid generation routine, which uses the
Berger-Rigoutsos algorithm to create rectangular grids that contain the tagged cells.

``erf.regrid_int``, which sets how often the grids are re-made, is documented in
:ref:`MeshRefinement` together with the tagging criteria.

See :ref:`MeshRefinement` for more details on how to specify regions for
refinement.

.. _list-of-parameters-4:

List of Parameters
------------------

+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| Parameter                                        | Definition                                               | Acceptable Values  | Default              |
+==================================================+==========================================================+====================+======================+
| **amr.regrid_file**                              | name of file from which to read the grids                | text               | no file              |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **amr.grid_eff**                                 | grid efficiency at coarse level at which grids are       | Real > 0, < 1      | 0.7                  |
|                                                  | created                                                  |                    |                      |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **amr.n_error_buf**                              | radius of additional tagging around already tagged cells | Integer >= 0       | 0                    |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **amr.n_error_buf_x**                            | radius of additional tagging in the x-direction          | Integer >= 0       | **n_error_buf**      |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **amr.n_error_buf_y**                            | radius of additional tagging in the y-direction          | Integer >= 0       | **n_error_buf**      |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **amr.n_error_buf_z**                            | radius of additional tagging in the z-direction          | Integer >= 0       | **n_error_buf**      |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **amr.n_proper**                                 | minimum number of coarse cells between coarse-fine       | Integer > 0        | 2                    |
|                                                  | boundaries                                               |                    |                      |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **amr.max_grid_size**                            | maximum size of a grid in every direction                | Integer > 0        | 2048                 |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **amr.max_grid_size_x**                          | maximum size of a grid in the x-direction                | Integer > 0        | **max_grid_size**    |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **amr.max_grid_size_y**                          | maximum size of a grid in the y-direction                | Integer > 0        | **max_grid_size**    |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **amr.max_grid_size_z**                          | maximum size of a grid in the z-direction                | Integer > 0        | **max_grid_size**    |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **amr.blocking_factor**                          | grid size must be a multiple of this in every direction  | Integer > 0        | 1                    |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **amr.blocking_factor_x**                        | grid size in x must be a multiple of this                | Integer > 0        | **blocking_factor**  |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **amr.blocking_factor_y**                        | grid size in y must be a multiple of this                | Integer > 0        | **blocking_factor**  |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **amr.blocking_factor_z**                        | grid size in z must be a multiple of this                | Integer > 0        | **blocking_factor**  |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **amr.refine_grid_layout**                       | chop grids further if # of processors > # of grids       | 0 if false, 1 if   | 1                    |
|                                                  |                                                          | true               |                      |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **amr.refine_grid_layout_x**                     | chop in x when refining the grid layout                  | 0 if false, 1 if   | 1                    |
|                                                  |                                                          | true               |                      |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **amr.refine_grid_layout_y**                     | chop in y when refining the grid layout                  | 0 if false, 1 if   | 1                    |
|                                                  |                                                          | true               |                      |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **amr.refine_grid_layout_z**                     | chop in z when refining the grid layout                  | 0 if false, 1 if   | 0                    |
|                                                  |                                                          | true               |                      |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **amr.no_box_split_dir**                         | direction (0 for x, 1 for y, 2 for z) in which grids are | -1, 0, 1 or 2      | 2                    |
|                                                  | never split, so that **max_grid_size** and               |                    |                      |
|                                                  | **refine_grid_layout** are ignored in that direction;    |                    |                      |
|                                                  | -1 allows grids to be split in every direction           |                    |                      |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **amr.refine_whole_domain_dir**                  | direction (0 for x, 1 for y, 2 for z) in which every     | -1, 0, 1 or 2      | -1                   |
|                                                  | level greater than 0 covers the entire domain, no matter |                    |                      |
|                                                  | where cells are tagged; -1 disables this                 |                    |                      |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **erf.regrid_level_0_on_restart**                | allow the level-0 grids to be re-made when restarting    | Boolean            | false                |
|                                                  | from a checkpoint                                        |                    |                      |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **erf.cf_width**                                 | total width, in cells, of the coarse/fine interior ghost | Integer >= 0       | 0                    |
|                                                  | region used for the two-way coupling                     |                    |                      |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **erf.cf_set_width**                             | width, in cells, of the region within ``erf.cf_width``   | Integer >= 0       | 0                    |
|                                                  | in which the fine solution is set from the coarse one    |                    |                      |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **erf.perturbational_interpolation**             | fill rho, rho theta and (with moisture) rho qv from the  | Boolean            | true                 |
|                                                  | coarser level -- in the coarse/fine ghost cells and in   |                    |                      |
|                                                  | the cells a regrid newly covers -- by interpolating      |                    |                      |
|                                                  | their departures from the base state and adding the      |                    |                      |
|                                                  | fine level's base state back, so that an atmosphere in   |                    |                      |
|                                                  | its base state stays in it on the fine level whatever    |                    |                      |
|                                                  | the two levels' heights; false interpolates rho,         |                    |                      |
|                                                  | rho theta and rho qv themselves                          |                    |                      |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **erf.cf_loglaw_fill**                           | lateral coarse/fine faces next to a wall (the immersed   | Boolean            | false                |
|                                                  | surface, or a ``surface_layer`` bottom; constant dz, not |                    |                      |
|                                                  | EB terrain): share the flux of the first coarse face     |                    |                      |
|                                                  | above the wall among its fine sub-faces by the integral  |                    |                      |
|                                                  | of ln(1 + z/z0) over the fluid part of each, instead of  |                    |                      |
|                                                  | the linear interpolation, which gives the fine face at   |                    |                      |
|                                                  | the wall too much flow; the flux of every coarse face is |                    |                      |
|                                                  | kept. Acts on the set region of fine boxes that reach    |                    |                      |
|                                                  | the bottom of the domain; the relax region keeps the     |                    |                      |
|                                                  | linear fill                                              |                    |                      |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **erf.cf_loglaw_z0**                             | roughness length [m] of that share; only with            | Real > 0           | erf.if_z0 with       |
|                                                  | erf.cf_loglaw_fill = true. The default is the inputs'    |                    | immersed forcing,    |
|                                                  | value, not a roughness a land model supplies later       |                    | else erf.most.z0 or  |
|                                                  |                                                          |                    | erf.zlo.most.z0      |
|                                                  |                                                          |                    | (0.1 if neither)     |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **erf.refinement_indicators**                    | names of the refinement indicators to apply; each name   | List of Strings    | None                 |
|                                                  | becomes the prefix of its own group of options below     |                    |                      |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **erf.<indicator>.field_name**                   | field the indicator tests, matched without regard to     | String             | None                 |
|                                                  | case: ``density``, ``theta``, ``scalar``, ``qv``,        |                    |                      |
|                                                  | ``qc``, ``qi``, ``qr``, ``qs``, ``qg``, ``qt``,          |                    |                      |
|                                                  | ``vorticity``, ``helicity``, ``max_reflectivity``,       |                    |                      |
|                                                  | ``lateral_convergence`` (-(du/dx + dv/dy) at constant    |                    |                      |
|                                                  | height), ``cyclonic_vert_vorticity`` (vertical           |                    |                      |
|                                                  | vorticity times dw/dz, the ``vort_stretching`` plot      |                    |                      |
|                                                  | variable),                                               |                    |                      |
|                                                  | ``velmag``, ``u``, ``v``, ``w``, ``omega`` (the          |                    |                      |
|                                                  | contravariant vertical velocity; equal to ``w``          |                    |                      |
|                                                  | without terrain-fitted coordinates; with moving          |                    |                      |
|                                                  | terrain the mesh velocity is not subtracted) or          |                    |                      |
|                                                  | ``terrain_blanking`` (only with                          |                    |                      |
|                                                  | ``erf.terrain_type = ImmersedForcing``); with            |                    |                      |
|                                                  | particles also ``<species>_count`` or                    |                    |                      |
|                                                  | ``<species>_<mesh_var>``, matched as given.              |                    |                      |
|                                                  | An unrecognized name, or a field the configuration       |                    |                      |
|                                                  | does not provide, aborts at setup.                       |                    |                      |
|                                                  | ``hurricane_tracker`` is a reserved indicator name       |                    |                      |
|                                                  | that needs no field                                      |                    |                      |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **erf.<indicator>.value_greater**                | tag cells where the field exceeds this value, one value  | List of Reals      | None                 |
|                                                  | per level                                                |                    |                      |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **erf.<indicator>.value_less**                   | tag cells where the field falls below this value, one    | List of Reals      | None                 |
|                                                  | value per level                                          |                    |                      |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **erf.<indicator>.adjacent_difference_greater**  | tag cells where the largest difference from the six face | List of Reals      | None                 |
|                                                  | neighbors is at least this, one value per level; which   |                    |                      |
|                                                  | neighbors count is described in :ref:`MeshRefinement`    |                    |                      |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **erf.<indicator>.conditions**                   | names of several conditions the indicator tests          | List of Strings    | None                 |
|                                                  | together; each is given by **field_name** and one of the |                    |                      |
|                                                  | three tests above under ``erf.<indicator>.<condition>``, |                    |                      |
|                                                  | and those keys may then not be given for the indicator   |                    |                      |
|                                                  | itself                                                   |                    |                      |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **erf.<indicator>.combine**                      | whether a cell is tagged when all of the conditions hold | ``and``, ``or``    | ``and``              |
|                                                  | (``and``) or when any one of them does (``or``)          |                    |                      |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **erf.<indicator>.max_level**                    | finest level at which the indicator is applied.          | Integer >= 1       | finest level         |
|                                                  | Optional when the box is given in real coordinates;      |                    |                      |
|                                                  | **required** when it is given in index space             |                    |                      |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **erf.<indicator>.start_time**                   | simulation time [s] at which the indicator becomes       | Real               | start of run         |
|                                                  | active                                                   |                    |                      |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **erf.<indicator>.end_time**                     | simulation time [s] after which the indicator is         | Real               | end of run           |
|                                                  | inactive                                                 |                    |                      |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **erf.<indicator>.in_box_lo**                    | low corner, in physical coordinates, of the region the   | 2 or 3 Reals       | None                 |
|                                                  | indicator tags. For an indicator that tests a field it   |                    |                      |
|                                                  | only restricts where cells may be tagged, and z is the   |                    |                      |
|                                                  | height chosen by **box_z_coordinate**; two values leave  |                    |                      |
|                                                  | z unrestricted                                           |                    |                      |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **erf.<indicator>.in_box_hi**                    | high corner, in physical coordinates                     | 2 or 3 Reals       | None                 |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **erf.<indicator>.box_z_coordinate**             | height of the cell center compared with the z extent of  | ``above_ground``,  | ``above_ground``     |
|                                                  | the box of an indicator that tests a field: above the    | ``physical``       |                      |
|                                                  | ground under its column, or ``z_phys_cc`` itself.        |                    |                      |
|                                                  | ``above_ground`` uses the bottom of the mesh, so with    |                    |                      |
|                                                  | ImmersedForcing or EB terrain a box with a z extent      |                    |                      |
|                                                  | must use ``physical``                                    |                    |                      |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **erf.<indicator>.in_box_lo_indices**            | low corner in fine-level index space; may not be         | 3 Integers         | None                 |
|                                                  | combined with the real-coordinate form                   |                    |                      |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **erf.<indicator>.in_box_hi_indices**            | high corner in fine-level index space                    | 3 Integers         | None                 |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **erf.<indicator>.in_box_lo_indices_crse**       | low corner in coarse-level index space                   | 3 Integers         | None                 |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **erf.<indicator>.in_box_hi_indices_crse**       | high corner in coarse-level index space                  | 3 Integers         | None                 |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **erf.<indicator>.move_speed_x**                 | x-speed at which the tagged box moves                    | Real               | 0.0                  |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **erf.<indicator>.move_speed_y**                 | y-speed at which the tagged box moves                    | Real               | 0.0                  |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **erf.<indicator>.move_start_time**              | start times of the intervals over which the box moves;   | List of Reals      | None                 |
|                                                  | must pair with ``move_stop_time``, and the intervals     |                    |                      |
|                                                  | must not overlap                                         |                    |                      |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **erf.<indicator>.move_stop_time**               | stop times of those intervals; each must be later than   | List of Reals      | None                 |
|                                                  | the matching start time                                  |                    |                      |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+
| **erf.<indicator>.max_radius**                   | radius within which cells are tagged; **required** by    | Real > 0           | must be set          |
|                                                  | the ``hurricane_tracker`` indicator                      |                    |                      |
+--------------------------------------------------+----------------------------------------------------------+--------------------+----------------------+

.. _notes-2:

Notes
-----

-  ERF changes several of the AMReX gridding defaults; the values in the table
   above are the ERF defaults, and they are set in ``add_par`` in
   ``Source/main.cpp``.  In particular **amr.max_grid_size** defaults to a very
   large value (so that grids are chopped only when there are more processors
   than grids), **amr.blocking_factor** defaults to 1,
   **amr.refine_grid_layout_z** defaults to 0 (the AMReX default is 1), and
   **amr.no_box_split_dir** defaults to 2 (the AMReX default is -1).

-  **amr.n_error_buf**, **amr.max_grid_size** and
   **amr.blocking_factor** can be read in as a single value which is
   assigned to every level, or as multiple values, one for each level

-  **amr.refine_whole_domain_dir** makes every level greater than 0 cover the
   entire domain in the specified direction, whatever the refinement indicators
   tagged; setting it to 2 is the simplest way to guarantee full-depth refined
   grids.  See :ref:`subsec:refine-whole-domain-dir`.

-  **amr.no_box_split_dir** tells the grid generator never to split a box in
   the specified direction, at any level; **amr.max_grid_size** and
   **amr.refine_grid_layout** are then ignored in that direction.  ERF defaults
   this to 2 so that no grid is decomposed in the vertical.  Set it to -1 to
   recover the AMReX behavior of allowing boxes to be split in every direction;
   this is also necessary in builds that use bittree, which does not support
   **amr.no_box_split_dir**.  See :ref:`subsec:no-vertical-decomposition`.

-  **amr.n_error_buf**, **amr.max_grid_size** and **amr.blocking_factor** apply
   to all coordinate directions; the per-direction forms
   **amr.n_error_buf_x/_y/_z**, **amr.max_grid_size_x/_y/_z** and
   **amr.blocking_factor_x/_y/_z** override them in the specified direction
   only, and may also be specified per level

-  **amr.max_grid_size** at every level should be even: ERF does not stop on
   an odd value, but a box with an odd number of cells cannot be halved for
   load balancing or coarsened by 2 under a finer level

-  **amr.blocking_factor** at every level must be a power of 2

-  the domain size **amr.n_cell** must be a multiple of
   **amr.blocking_factor** at level 0

-  **amr.max_grid_size** must be a multiple of **amr.blocking_factor**
   at every level

-  the three **amr.blocking_factor** rules above are not applied in the
   **amr.no_box_split_dir** direction (the vertical, by default)

-  **amr.refine_grid_layout** is a single flag that sets all three of
   **amr.refine_grid_layout_x/_y/_z**; if a per-direction flag is also
   specified it takes precedence in that direction

-  **erf.regrid_level_0_on_restart** lets a restart continue on level-0 grids
   other than the ones the checkpoint was written on, re-made from
   **amr.max_grid_size** as a fresh start would make them.  The same thing
   happens automatically, without the flag, when the restart runs on more ranks
   than level 0 has boxes in the checkpoint -- that is, when a run is continued
   on more ranks than it was written with.  Every field the checkpoint carries,
   including the state of the land-surface models, two-stream radiation and
   spectral bin microphysics, is read on the grids in the file and
   redistributed onto the new ones, so the run continues as it would have on
   the original grids.

.. _examples-of-usage-4:

Examples of Usage
-----------------

-  | **amr.regrid_file** = *fixed_grids*
   | In this case the list of grids at each fine level are contained in
     the file *fixed_grids*, which will be read during the gridding
     procedure. These grids must not violate the **amr.max_grid_size**
     criterion. The rest of the gridding procedure described below will
     not occur if **amr.regrid_file** is set.

-  | **amr.grid_eff** = 0.9
   | During the grid creation process, at least 90% of the cells in each
     grid at the level at which the grid creation occurs must be tagged
     cells. Note that this is applied at the coarsened level at which
     the grids are actually made, and before **amr.max_grid_size** is
     imposed.

-  | **amr.max_grid_size** = 64
   | The final grids will be no longer than 64 cells on a side at every
     level.

-  | **amr.max_grid_size** = 64 32 16
   | The final grids will be no longer than 64 cells on a side at level
     0, 32 cells on a side at level 1, and 16 cells on a side at level
     2.

-  | **amr.blocking_factor** = 32
   | The dimensions of all the final grids will be multiples of 32 at
     all levels.

-  | **amr.blocking_factor** = 32 16 8
   | The dimensions of all the final grids will be multiples of 32 at
     level 0, multiples of 16 at level 1, and multiples of 8 at level 2.

-  | **amr.max_grid_size_x** = 64
   | **amr.max_grid_size_y** = 64
   | The final grids will be no longer than 64 cells in the x and y
     directions, but will not be limited in the z direction.  This is the
     way to limit the horizontal box size without decomposing the grids
     vertically.

-  | **amr.refine_grid_layout_z** = 1
   | Allow the grids to be chopped in the vertical direction as well as
     horizontally when there are more processors than grids.  This is *not*
     the ERF default.

-  | **amr.no_box_split_dir** = 2
   | No grid, at any level, is split in the vertical direction; the grid
     generator merges the boxes it creates along z, and **amr.max_grid_size_z**
     and **amr.refine_grid_layout_z** are ignored.  This is the ERF default.

-  | **amr.no_box_split_dir** = -1
   | Restore the AMReX behavior, in which grids may be split in any direction
     subject to **amr.max_grid_size** and **amr.refine_grid_layout_x/_y/_z**.
     This is only allowed if no level uses implicit acoustic substepping; see
     the note below.

.. _subsec:no-vertical-decomposition:

Avoiding Decomposition in the Vertical Direction
------------------------------------------------

Many ERF workflows want each box to span the full vertical extent of the domain
or of the refined region -- for example because a physics package operates on
entire columns.  (Native SHOC requires this and will abort if any box is split
in z.  So do initialization from metgrid files, initialization from a wrfinput
file at level 0, and the real lateral boundary conditions read from a wrfbdy
file with **erf.use_real_bcs**, which need every level-0 grid to span the full
height of the domain.)  ERF is set up so that this is the default behavior, in both places where
grids are created.

The simplest and strongest control is **amr.no_box_split_dir**, which names a
single direction in which the grid generator is never allowed to split a box.
ERF sets this to 2 (the z-direction) by default, so out of the box no grid at
any level is decomposed in the vertical.  When it is set:

-  the boxes produced by clustering the tagged cells are merged along that
   direction, so no two grids share a face normal to it;

-  **amr.max_grid_size** is ignored in that direction (it is effectively
   relaxed to the extent of the domain), as is the corresponding
   **amr.refine_grid_layout** flag, so neither the box-size limit nor the
   load-balancing step can reintroduce a split there.

Setting **amr.no_box_split_dir** = -1 turns this off and restores the AMReX
behavior in which grids may be split in any direction.  ERF only accepts that if
no level has **erf.timestepping_type** = RK3_ImplicitSubstep (an anelastic or
pseudo-incompressible level never substeps): the implicit substep solve inverts one tridiagonal system
per column, so no column may be chopped at a box seam, just as for the implicit
vertical diffusion, and the code aborts rather than run with a value other than 2
while any level substeps implicitly.  With **amr.no_box_split_dir** = -1, the two places
where grids are created behave as follows:

-  **When the level 0 grids are created**, ERF decomposes the domain across the
   processors itself (see ``ERFPostProcessBaseGrids``).  It decomposes in the
   vertical direction only if **amr.max_grid_size_z** is smaller than
   **amr.n_cell** in the z direction.  Since **amr.max_grid_size** defaults to a
   very large value, no vertical decomposition is done unless it is requested.

-  **When grids are chopped to give at least one grid per processor**, either
   during regridding at a finer level or when regridding level 0 on restart,
   AMReX only chops in the directions for which the corresponding
   **amr.refine_grid_layout_x/_y/_z** flag is set.  Because ERF defaults
   **amr.refine_grid_layout_z** to 0, this load-balancing step never splits a
   box in the vertical direction.

With **amr.no_box_split_dir** = -1, the usual way to *accidentally* introduce a
vertical decomposition is to set **amr.max_grid_size** as a single value, since
that limits the box size in all three directions.  To limit the box size
horizontally only, use the per-direction forms, e.g.

::

     amr.max_grid_size_x = 64
     amr.max_grid_size_y = 64

and leave **amr.max_grid_size_z** at its (large) default.  The same holds for
**amr.blocking_factor** versus **amr.blocking_factor_x/_y**.  With the default
**amr.no_box_split_dir** = 2 these z-direction settings are ignored, so a single
**amr.max_grid_size** still limits the box size in x and y only.

Note that this is a different question from *how much of the depth* a refined
level covers.  Whether the grids at levels greater than 0 reach from the bottom
of the domain to the top is decided by the refinement indicators, or in one step
by **amr.refine_whole_domain_dir** = 2; see
:ref:`subsec:refine-whole-domain-dir`.  The two are complementary: that parameter
makes the refined region cover the full depth, and the defaults described here
keep the region from being chopped into several boxes in z, so that each box
spans the depth by itself.

.. _subsec:grid-generation:

Gridding and Load Balancing
---------------------------

The ERF gridding and load balancing strategy is based on that in AMReX.
See the `Gridding`_ section of the AMReX documentation for details.

.. _`Gridding`: https://amrex-codes.github.io/amrex/docs_html/ManagingGridHierarchy_Chapter.html

.. _inputs-simulation-time:

Simulation Time
===============

.. _list-of-parameters-5:

List of Parameters
------------------

+---------------------+---------------------------+--------------+---------+
| Parameter           | Definition                | Acceptable   | Default |
|                     |                           | Values       |         |
+=====================+===========================+==============+=========+
| **max_step**        | maximum number of level 0 | Integer >= 0 | -1      |
|                     | time steps                |              |         |
+---------------------+---------------------------+--------------+---------+
| **start_time**      | starting simulation       | Real >= 0    |  0.0    |
|                     | time                      |              |         |
+---------------------+---------------------------+--------------+---------+
| **stop_time**       | final simulation          | Real >= 0    | Very    |
|                     | time                      |              | Large   |
+---------------------+---------------------------+--------------+---------+
| **start_datetime**  | starting simulation       | String       | None    |
|                     | date/time                 | (see notes)  |         |
+---------------------+---------------------------+--------------+---------+
| **stop_datetime**   | final simulation          | String       | None    |
|                     | date/time                 | (see notes)  |         |
+---------------------+---------------------------+--------------+---------+

.. _notes-3:

Notes
-----

- To control the number of time steps, you can limit by the maximum number
  of level-0 time steps (**max_step**), or the final simulation time
  (**stop_time**), or both. The code will stop at whichever criterion
  comes first. Note that if the code reaches **stop_time** then the final
  time step will be shortened so as to end exactly at **stop_time**, not
  pass it.
- For real data cases, the start and stop times is the epoch time in seconds.
- **start_datetime** and **stop_datetime** are in UTC and use the following
  strftime format: "%Y-%m-%d %H:%M:%S", e.g., "2001-01-01 18:00:00".
  The start/stop datetime inputs have precedence over the time inputs.

.. _examples-of-usage-5:

Examples of Usage
-----------------

-  **max_step** = 1000

-  **stop_time** = 1.0

will end the calculation when either the simulation time reaches 1.0 or
the number of level-0 steps taken equals 1000, whichever comes first.

.. _inputs-time-step:

Time Step
=========

The solver timestep can be fixed by the user or computed dynamically at each timestep based on the user-specified CFL
number --- i.e., adaptive time stepping. For the compressible equations, the timestep calculation uses the acoustic CFL constraint.
We note that when using implicit substepping, the vertical grid spacing does not appear in the time step calculation.
The number of acoustic sub-steps per timestep can also be specified by the user as a fixed value or by specifying the
number of substeps per RK stage.  For the anelastic and pseudo-incompressible equations, which get their pressure from a projection rather than
from the equation of state, the timestep calculation uses the advective CFL constraint,
which means it is determined by the fluid speed rather than the sound speed and thus allows much larger timesteps.
In both cases the horizontal terms use the physical cell widths :math:`\Delta x / m_x` and :math:`\Delta y / m_y`,
where :math:`m_x` and :math:`m_y` are the local map factors, so the timestep is limited by the smallest physical cell.

.. _list-of-parameters-6:

List of Parameters
------------------

+--------------------------------------+----------------------------------------------------------+--------------------+-------------------+
| Parameter                            | Definition                                               | Acceptable Values  | Default           |
+======================================+==========================================================+====================+===================+
| **erf.timestepping_type**            | time integrator at each AMR level (per-level).  At a     | RK3_Implicit-      | RK3_Implicit-     |
|                                      | FullyCompressible level: ``RK3_ImplicitSubstep`` is the  | Substep,           | Substep at a      |
|                                      | three-stage RK3 with implicit acoustic substepping and   | RK3_NoSubstepping, | FullyCompressible |
|                                      | ``RK3_NoSubstepping`` the three-stage SSP-RK3 with no    | RK2, MidPoint      | level, MidPoint   |
|                                      | acoustic substepping.  At an Anelastic or                |                    | otherwise         |
|                                      | PseudoIncompressible level (never any acoustic           |                    |                   |
|                                      | substepping): ``RK2`` is SSP (Heun): both stages advance |                    |                   |
|                                      | a full timestep and the second averages the two slow     |                    |                   |
|                                      | sources; ``MidPoint`` advances a half timestep in the    |                    |                   |
|                                      | first stage, which is what makes the implicit vertical   |                    |                   |
|                                      | diffusion second order -- see ``vert_implicit_fac``      |                    |                   |
|                                      | below.  ERF stops if a value does not fit the level's    |                    |                   |
|                                      | ``erf.compressibility_type``                             |                    |                   |
+--------------------------------------+----------------------------------------------------------+--------------------+-------------------+
| **erf.vert_implicit**                | Do vertical implicit solve for diffusion of u, v, theta, | Boolean            | true              |
|                                      | KE, and moisture with default time-centering in each     |                    |                   |
|                                      | stage                                                    |                    |                   |
+--------------------------------------+----------------------------------------------------------+--------------------+-------------------+
| **erf.vert_implicit_fac**            | time-centering factor for the vertical diffusive terms,  | 1 or 3 Reals in    | 1.0 1.0 0.0       |
|                                      | where 0 is fully explicit and 1 is fully implicit.       | [0,1]              |                   |
|                                      | Specify either one value used in all Runge-Kutta stages, |                    |                   |
|                                      | or three values, one per stage.  Zeroed at any level     |                    |                   |
|                                      | with ``timestepping_type`` = ``RK2``; the second and     |                    |                   |
|                                      | third entries are zeroed with ``MidPoint``               |                    |                   |
+--------------------------------------+----------------------------------------------------------+--------------------+-------------------+
| **erf.implicit_thermal_diffusion**   | include the implicit contribution to vertical thermal    | Boolean            | true              |
|                                      | diffusion                                                |                    |                   |
+--------------------------------------+----------------------------------------------------------+--------------------+-------------------+
| **erf.implicit_moisture_diffusion**  | include the implicit contribution to vertical moisture   | Boolean            | true              |
|                                      | diffusion of host-transported microphysics species       |                    |                   |
|                                      | (including additional non-water vapor; qv only with SBM) |                    |                   |
+--------------------------------------+----------------------------------------------------------+--------------------+-------------------+
| **erf.implicit_ke_diffusion**        | include the implicit contribution to vertical turbulent  | Boolean            | true              |
|                                      | kinetic energy diffusion                                 |                    |                   |
+--------------------------------------+----------------------------------------------------------+--------------------+-------------------+
| **erf.implicit_momentum_diffusion**  | include the implicit contributions in tau13 and tau23    | Boolean            | true              |
|                                      | used to correct u and v; the vertical diffusion of w is  |                    |                   |
|                                      | always explicit                                          |                    |                   |
+--------------------------------------+----------------------------------------------------------+--------------------+-------------------+
| **erf.implicit_terrain_metric**      | on a terrain-fitted mesh, also solve the compact         | Boolean; needs     | false             |
|                                      | terrain-metric part of the vertical diffusion,           | vert_implicit_fac  |                   |
|                                      | K_h M d2/dz2, in each implicit solve (u, v, theta, KE,   | > 0 in every stage |                   |
|                                      | qv), and take it out of the explicit fluxes; M is the    |                    |                   |
|                                      | weighted sum of the squared slopes times map factors     |                    |                   |
|                                      | (see the notes below)                                    |                    |                   |
+--------------------------------------+----------------------------------------------------------+--------------------+-------------------+
| **erf.cfl**                          | CFL number used to compute level 0 dt                    | Real > 0 and <= 1  | 0.8               |
+--------------------------------------+----------------------------------------------------------+--------------------+-------------------+
| **erf.substepping_cfl**              | CFL number used to compute the number of substeps:       | Real > 0 and <= 1  | 0.7               |
|                                      | the horizontal acoustic Courant number of one substep    |                    |                   |
|                                      | (the vertical is excluded with implicit substepping);    |                    |                   |
|                                      | values near 1 are unstable                               |                    |                   |
+--------------------------------------+----------------------------------------------------------+--------------------+-------------------+
| **erf.fixed_dt**                     | set level 0 dt as this value regardless of other         | Real > 0           | unused if not set |
|                                      | settings, except that it is lowered if it exceeds the    |                    |                   |
|                                      | CFL limit min(erf.cfl, 0.8) (see erf.fixed_dt_cfl_limit) |                    |                   |
+--------------------------------------+----------------------------------------------------------+--------------------+-------------------+
| **erf.fixed_dt_cfl_limit**           | lower a fixed dt whose Courant number exceeds            | Boolean            | true              |
|                                      | min(erf.cfl, 0.8) on any level, on all levels, to that   |                    |                   |
|                                      | Courant number (see Notes); false keeps erf.fixed_dt as  |                    |                   |
|                                      | given                                                    |                    |                   |
+--------------------------------------+----------------------------------------------------------+--------------------+-------------------+
| **erf.advance_atmosphere**           | false holds the state of the atmosphere as initialized   | Boolean            | true              |
|                                      | or restarted: each step advances the time and the fire   |                    |                   |
|                                      | coupling only. Needs erf.fixed_dt, which is then kept as |                    |                   |
|                                      | given, and amr.max_level = 0 (see Notes)                 |                    |                   |
+--------------------------------------+----------------------------------------------------------+--------------------+-------------------+
| **erf.fixed_fast_dt**                | set fast dt as this value                                | Real > 0           | unused if not set |
+--------------------------------------+----------------------------------------------------------+--------------------+-------------------+
| **erf.fixed_mri_dt_ratio**           | set fast dt as slow dt / this ratio                      | even int > 0       | only relevant if  |
|                                      |                                                          |                    | timestepping_type |
|                                      |                                                          |                    | is RK3_Implicit-  |
|                                      |                                                          |                    | Substep           |
+--------------------------------------+----------------------------------------------------------+--------------------+-------------------+
| **erf.init_shrink**                  | factor by which to shrink the initial dt                 | Real > 0 and <= 1  | 1.0               |
+--------------------------------------+----------------------------------------------------------+--------------------+-------------------+
| **erf.change_max**                   | factor by which dt can grow in subsequent steps          | Real >= 1          | 1.1               |
+--------------------------------------+----------------------------------------------------------+--------------------+-------------------+
| **erf.diffusive_dt_check**           | warn when dt times the largest explicit diffusion rate   | Boolean            | false             |
|                                      | (eddy and molecular) exceeds erf.diffusive_cfl (see      |                    |                   |
|                                      | Notes); does not change dt or the answer                 |                    |                   |
+--------------------------------------+----------------------------------------------------------+--------------------+-------------------+
| **erf.diffusive_dt_limit**           | also limit an adaptive dt to erf.diffusive_cfl divided   | Boolean            | false             |
|                                      | by that rate; aborts with erf.fixed_dt, or with neither  |                    |                   |
|                                      | an eddy-diffusivity closure nor molecular diffusion      |                    |                   |
+--------------------------------------+----------------------------------------------------------+--------------------+-------------------+
| **erf.diffusive_cfl**                | diffusive Fourier number used by the check and the       | Real > 0 and <= 1  | 0.5               |
|                                      | limit; aborts if given with both off                     |                    |                   |
+--------------------------------------+----------------------------------------------------------+--------------------+-------------------+
| **erf.dt_max**                       | maximum adaptive timestep allowed by time stepping       | Real > 0           | 1e9               |
+--------------------------------------+----------------------------------------------------------+--------------------+-------------------+
| **erf.dt_max_initial**               | maximum initial timestep                                 | Real > 0           | 1.0               |
+--------------------------------------+----------------------------------------------------------+--------------------+-------------------+
| **erf.dt_ref_ratio**                 | ratio of coarse to fine grid time steps between          | Integer >= 1 (one  | same as maximum   |
|                                      | subsequent levels                                        | per level)         | over directions   |
|                                      |                                                          |                    | of ref_ratio      |
+--------------------------------------+----------------------------------------------------------+--------------------+-------------------+
| **erf.substepping_diag**             | print additional CFL diagnostics for the compressible    | Boolean            | false             |
|                                      | solver with substepping                                  |                    |                   |
+--------------------------------------+----------------------------------------------------------+--------------------+-------------------+
| **erf.force_stage1_single_substep**  | if 1, take a single substep in the first Runge-Kutta     | 0, 1               | 1                 |
|                                      | stage                                                    |                    |                   |
+--------------------------------------+----------------------------------------------------------+--------------------+-------------------+
| **erf.substep_verlet**               | velocity Verlet for the horizontal momenta in the        | Boolean            | false             |
|                                      | acoustic substeps: half a kick opens and closes each     |                    |                   |
|                                      | Runge-Kutta stage, which makes the substeps second       |                    |                   |
|                                      | order in the fast time step (with erf.beta_s and         |                    |                   |
|                                      | erf.beta_d at 0). Single level, flat or static           |                    |                   |
|                                      | terrain-fitted mesh only                                 |                    |                   |
+--------------------------------------+----------------------------------------------------------+--------------------+-------------------+
| **erf.ncorr**                        | number of corrector passes in the thin-body              | Integer >= 1       | 1                 |
|                                      | projection (anelastic runs with zero-flux faces; thin    |                    |                   |
|                                      | bodies are not supported with PseudoIncompressible);     |                    |                   |
|                                      | each pass adds its pressure change to the stored         |                    |                   |
|                                      | gradient.                                                |                    |                   |
|                                      | Also the number of corrections in the Poisson wall       |                    |                   |
|                                      | distance                                                 |                    |                   |
+--------------------------------------+----------------------------------------------------------+--------------------+-------------------+
| **erf.poisson_abstol**               | absolute tolerance for the Poisson solve; raised to      | Real > 0           | 1.e-8             |
|                                      | 1.e-6 in single precision builds                         |                    |                   |
+--------------------------------------+----------------------------------------------------------+--------------------+-------------------+
| **erf.poisson_reltol**               | relative tolerance for the Poisson solve; raised to      | Real > 0           | 1.e-8             |
|                                      | 1.e-6 in single precision builds                         |                    |                   |
+--------------------------------------+----------------------------------------------------------+--------------------+-------------------+
| **erf.pi_drift_factor**              | drift correction c of a PseudoIncompressible level:      | Real >= 0          | 0.5               |
|                                      | the constraint is div(rho_0 theta_0 u) = Q + c (rho      |                    |                   |
|                                      | theta - rho_0 theta_0) / dt, with Q the non-advective    |                    |                   |
|                                      | tendency of rho theta; 0 turns the correction off,       |                    |                   |
|                                      | and values above about 1 can be unstable; see            |                    |                   |
|                                      | :ref:`PseudoIncompressibleEquations`                     |                    |                   |
+--------------------------------------+----------------------------------------------------------+--------------------+-------------------+
| **erf.terrain_poisson_solver**       | solver for the projection on a terrain-fitted mesh       | "gmres_fft",       | "gmres_fft"       |
|                                      | (anelastic or pseudo-incompressible, and the initial     | "mlmg",            |                   |
|                                      | projection). ``gmres_fft``:                              |                    |                   |
|                                      | GMRES with ERF's terrain operator and an FFT             | "gmres_mlmg"       |                   |
|                                      | preconditioner (needs the FFT build). ``mlmg``:          |                    |                   |
|                                      | ``amrex::MLTerrainPoisson`` with multigrid, no FFT       |                    |                   |
|                                      | needed. ``gmres_mlmg``: GMRES with that multigrid as     |                    |                   |
|                                      | preconditioner. The three solve the same equations and   |                    |                   |
|                                      | agree to the solver tolerance. Each region of a level    |                    |                   |
|                                      | must be a rectangle. No effect on flat or stretched      |                    |                   |
|                                      | meshes; there an anelastic level still needs the FFT     |                    |                   |
|                                      | build, and a pseudo-incompressible level uses multigrid  |                    |                   |
|                                      | and does not. See                                        |                    |                   |
|                                      | :ref:`subsec:TerrainMLMG`.                               |                    |                   |
+--------------------------------------+----------------------------------------------------------+--------------------+-------------------+

Notes
-----------------

-  | **erf.timestepping_type** must be RK3_ImplicitSubstep or RK3_NoSubstepping at a FullyCompressible level and
     RK2 or MidPoint at any other level; if it is not given, each level gets RK3_ImplicitSubstep or MidPoint accordingly.

-  | The implicit vertical diffusion is only second-order in time at an anelastic or pseudo-incompressible level when the two
     stages are the **midpoint method** and the tridiagonal solve is done in the first stage alone.
     Solving again in the second stage would collapse to first-order, so **erf.vert_implicit_fac**
     is zeroed for that midpoint stage; with **erf.timestepping_type = RK2** the implicit solve is
     turned off entirely.

-  | The **erf.implicit_*_diffusion** flags apply to every level, but a level whose PBL scheme
     does its own column solve drops the components that scheme owns, and only that level does.
     With **erf.pbl_type = NATIVE_SHOC** it drops the thermal, moisture and KE components, and
     also the momentum unless **erf.shoc.momentum_transport = none**.  With
     **erf.pbl_type = MYNNEDMF** and **erf.mynnedmf.coupling = tendency** it drops all four
     (**erf.shoc.momentum_transport** does not apply).  A level left with no component has its
     **erf.vert_implicit_fac** zeroed.  Other levels keep the implicit solve, so, for example,
     an LES level nested under a SHOC level still solves its vertical diffusion implicitly.
     A component whose domain boundary conditions in z the tridiagonal solve does not support
     is instead turned off on every level, since the boundary conditions are the same at every
     level.

-  | The implicit vertical diffusion solves invert one tridiagonal system per column, so a
     column of the domain must lie entirely within a single grid.  If the grids at any level
     are decomposed in the vertical -- for example because **amr.max_grid_size_z** is smaller
     than the number of cells in z, or because the grid generator stacked boxes in z to cover
     a tagged region -- then the code will abort rather than solve each piece of a column
     separately, which would impose spurious internal boundaries and make the answer depend on
     the grid decomposition.  To run such a case, either set **erf.vert_implicit_fac = 0 0 0**
     (equivalently **erf.vert_implicit = false**), turn off
     **erf.implicit_thermal_diffusion** and **erf.implicit_momentum_diffusion**, or choose
     grids that are not split in z.

-  | On a terrain-fitted mesh the flux through a terrain-following face projects the horizontal
     fluxes onto the face normal, which adds a vertical diffusion with coefficient
     K_h M to it, where M is a weighted sum of the squared terrain slopes times map factors:
     (4/3) h_xi^2 + h_eta^2 for u, h_xi^2 + (4/3) h_eta^2 for v (the deviatoric stress keeps
     2/3 of the slope term in S11 and S22), and h_xi^2 + h_eta^2 for the scalars
     (see :ref:`terrain-momentum-stresses`).  The implicit solves
     treat only K_v, so for K_h M much larger than K_v -- steep slopes with
     **erf.les_type = Smagorinsky2D** or anisotropic mixing on a coarse grid -- this explicit
     term, whose rate grows as K_h M / Delta z^2, can limit the time step (a note at start-up
     says so for a terrain-fitted mesh with an LES closure and an explicit stage).  With
     **erf.implicit_terrain_metric = true** the
     implicit solves also take K_h M d2/dz2 on the faces inside the domain, and the explicit
     fluxes give up the same term evaluated at the state they see.  The split converges to the
     same operator as dt goes to zero (first order), but each stage increment, whatever its
     source, is smoothed vertically with K_h M, an effect of order dt K_h M k_z^2 that is not small
     near the time-step edge: on the steep 3 km ridge over 6 h, against a 5 s reference, the
     option at 70 s was within 1.5 % in u and 7 % in w (the WRF slope limiter at 70 s: 13 % and
     40 %; without the option at 25 s: 0.5 % and 1.2 %).  The difference between the averaged
     explicit and the compact implicit forms stays explicit; it is small for smooth fields on
     smooth terrain, but not at the grid scale, where the averaged form does not see a 2 Delta z
     wave at all.  It applies to the quantities that have an implicit solve (w keeps its metric
     term explicit) and needs that solve in every Runge-Kutta stage: it aborts on a mesh that
     is not terrain-fitted, and unless **erf.vert_implicit_fac** is positive in all three
     stages at every level (use 1 1 1).  In a stage without the implicit solve the whole
     averaged metric term is explicit for that stage.  The rule is measured, not derived: with
     the default 1 1 0 the option gained little on a steep 3 km ridge, and with anelastic
     MidPoint (which solves in its first stage only) it ran worse than without it, while with
     1 1 1 it recovered the time step of a run without LES.  Anelastic and pseudo-incompressible
     runs, whose RK2 and MidPoint integrators never solve in every stage, therefore cannot use
     it.  The option is off by default.  Independently of it, the u and v implicit solves use the
     same h_zeta as the correction stress they replace, so default implicit runs on curved terrain
     that decays with height change slightly (see :ref:`terrain-momentum-stresses`).

-  | The implicit acoustic substepping is subject to the same requirement, and for the
     same reason: its vertical solve is one tridiagonal system per column.  Rather than
     test the grids after they have been made, ERF refuses at input-parsing time to
     combine **erf.timestepping_type** = RK3_ImplicitSubstep with any **amr.no_box_split_dir** other
     than 2, since that parameter is what keeps two grids from sharing a face normal to
     z in the first place.  This is not a requirement of one grid per column: several
     grids may sit over the same column, as they do where the refined region is a
     staircase in z, as long as they do not touch, so that each contiguous run of cells
     in the column is solved by itself.  A run that must be decomposed in the vertical
     has to set **erf.timestepping_type** = RK3_NoSubstepping (or not be FullyCompressible).

-  | A column may, however, end below the top of the domain, as it does on a refined level that
     does not reach the domain top, or where the refined region is a staircase in z.  In that
     case the physical boundary condition is applied only where the column really does end at
     the domain boundary; elsewhere the solve is closed with the value on the coarse/fine
     boundary.  This holds for the scalars (theta, moisture, turbulent kinetic energy) as well
     as for the momenta.  For **u** and **v** the column of faces along a grid seam is solved over the
     range covered by both of the cell columns adjacent to it, so the two grids sharing that
     seam obtain the same answer.

-  | **erf.diffusive_dt_check** estimates on every level, at the start of every coarse step,
     the largest explicit diffusion rate over the cells, from the eddy diffusivities of the
     previous step plus the molecular ones of **erf.molec_diff_type**.  The eddy diffusivities
     are zero before the first step and on the first step after a restart (they are not
     checkpointed).  The molecular ones are added to both the horizontal and the vertical
     diffusivities, as the diffusion operators use them.  For momentum that is
     **erf.dynamic_viscosity** with ``Constant`` and **erf.dynamic_viscosity** /
     **erf.rho0_trans** times the largest density around the cell with ``ConstantAlpha`` (the
     stresses take twice it, as they take twice the eddy viscosity).  For theta it is
     **erf.alpha_T**, and for water species and the advected scalar **erf.alpha_C**, times
     **erf.rho0_trans** with ``Constant`` and times the largest density around the cell with
     ``ConstantAlpha``. Additional non-water vapor species have no molecular scalar
     diffusion; the moisture-category timestep estimate still includes the water
     molecular coefficient and is therefore conservative for those vapors.
     Turbulent kinetic energy has none. For momentum the rate is the largest of the u, v and w rows,
     :math:`\mu_h (2a+b) + e_{uv}\mu_v/\Delta z^2`, :math:`\mu_h (a+2b) + e_{uv}\mu_v/\Delta z^2`
     and :math:`\mu_v (a+b) + 2 \mu_v/\Delta z^2` (the vertical diffusion of w is always
     explicit; its horizontal diffusion uses :math:`\mu_v`: :math:`\tau_{31}` and
     :math:`\tau_{32}` carry the same edge-averaged
     :math:`\mu_v` as :math:`\tau_{13}` and :math:`\tau_{23}`); each row also counts the explicit u-w
     and v-w cross derivatives, :math:`\mu_v\sqrt{a c}` and :math:`\mu_v\sqrt{b c}` with
     :math:`c = 1/\Delta z^2` (added to the w row for both directions), which exceed the
     vertical term where :math:`\Delta z > \Delta x/m`; plus
     :math:`2 \max(\mu_h,\mu_v) h^2/\Delta z^2`, all divided by :math:`\rho`; for theta,
     turbulent kinetic energy, moisture and the advected scalar (where carried) it is
     :math:`[K_h (a+b) + K_h h^2/\Delta z^2 + e K_v/\Delta z^2]/\rho`, with
     :math:`a = (m_x/\Delta x)^2`, :math:`b = (m_y/\Delta y)^2`, :math:`h` the physical terrain
     slope of the cell (zero without terrain) and :math:`\Delta z` the cell thickness.  Each
     diffusivity is the largest over the cell and its 26 neighbors, and :math:`\rho` the smallest,
     whatever face or edge averages the stencils use.  With the coefficients frozen this is a
     Gershgorin bound on the centered interior stencil of the scalar operator (the higher-order
     one-sided gradients used next to Dirichlet boundaries are not covered: their row is up to
     about 4/3 larger, so there the rate can be low by that factor); for momentum it is a bound
     for uniform coefficients when :math:`\mu_h = \mu_v` and an estimate otherwise (the operator
     is then not symmetric), and the terrain cross terms make both estimates.  The
     terrain-metric term :math:`K h^2 \partial^2/\partial z^2` is explicit unless
     **erf.implicit_terrain_metric** = true.  For momentum it is an upper bound: the projected
     horizontal stresses of u and v carry :math:`\mu_h` and those of w :math:`\mu_v` (see
     :ref:`terrain-momentum-stresses`).  With **erf.implicit_terrain_metric** = true the compact
     form of the :math:`K_h` part is in the implicit solve for u, v, theta, turbulent kinetic
     energy and the first moisture variable, so for those components it counts with their
     :math:`e` (below), as the vertical term does; the difference between the averaged and the
     compact forms stays explicit and is not counted, so the rate is then an estimate.
     :math:`e` is 0 when the implicit vertical solve is shown to keep every stage of that
     component's vertical diffusion bounded (no stage amplifies a mode), and 1 otherwise.
     This is decided analytically: with the three-stage scheme (stages from the old state with
     steps dt/3, dt/2 and dt) every stage is bounded when **erf.vert_implicit_fac** has
     :math:`f_1 \ge 1/2` and :math:`f_2 = 1`, whatever :math:`f_3`, and with the MidPoint
     scheme of an anelastic or pseudo-incompressible level when :math:`f_1 = 1`.  Every other pattern, including factors outside
     [0, 1], counts as explicit; some of those are in fact bounded, so the rule is sufficient,
     not necessary.  So the
     default ``1 1 0`` (Crank-Nicolson for the vertical diffusion) and ``1 1 1`` (backward
     Euler) give :math:`e = 0`, and ``0 0 0``, RK2 at an anelastic or pseudo-incompressible
     level (no implicit solve), ``1 0 0``,
     ``0 0 1`` or ``0.995 0.1 0.0666`` (whose last stage amplifies by 1.0008) give :math:`e = 1`.
     Host-transported microphysics species, including appended non-water vapor,
     use the same stage-dependent :math:`e` as water species (with SBM only qv,
     the one the host diffuses). Particle-derived appended condensate is not
     independently diffused by the host and contributes no separate explicit
     diffusion restriction. The advected passive scalar remains explicit.
     If dt times this rate
     exceeds **erf.diffusive_cfl** a warning is printed, repeated on a level only when the
     Fourier number has grown by half.  The default 0.5 is the forward-Euler bound; the
     three-stage scheme is stable to about 0.63 for a pure diffusion.  With
     **erf.diffusive_dt_limit** = true an adaptive dt is also limited to **erf.diffusive_cfl**
     divided by the rate (printed with **erf.v** >= 1 when it applies); on the first step
     after a restart, when the rate is not known, dt is held at the checkpointed step
     instead (which the limit bounded only if the run that wrote it used the limit).  The
     limit changes the answer; the check alone does not.  With
     **erf.diffusive_dt_check** = true and **erf.v** >= 2 the Fourier number of every step is
     printed.  The check is a safeguard rather than a stability guarantee: it is conservative
     and can flag runs that stay stable, so a warning is a prompt to look, not a prediction of
     failure.  Cells
     inside immersed-forcing solids count like fluid cells, and the cut-cell stiffening of EB
     is not included.

-  | When **erf.diffusive_dt_check**, **erf.diffusive_dt_limit** or a Smagorinsky2D limit
     (**erf.smag2d_slope_limiter**, **erf.smag2d_kh_cap**) is on, on a terrain-fitted mesh where
     the horizontal and vertical eddy viscosities can differ (Smagorinsky2D, Smagorinsky or
     Deardorff with **erf.mix_isotropic** = false, or any PBL scheme), the largest slope factor
     :math:`\alpha = h \Delta x/\Delta z` of each level and the number of cells with
     :math:`\alpha > 1` are printed whenever a level has a new set of grids (at initialization,
     on the first step after a restart, and at the coarse step after a regrid), and with
     **erf.terrain_type** = MovingFittedMesh also whenever the largest :math:`\alpha` changes by
     more than 1 %.  Without those options nothing is computed or printed.

-  | The time step controls work somewhat differently depending on whether one is using
     acoustic substepping in time; this is determined by the value of **timestepping_type**.

-  | Without acoustic substepping (any **erf.timestepping_type** other than RK3_ImplicitSubstep) there is only one time step to be calculated,
     and **erf.fixed_fast_dt** and **erf.fixed_mri_dt_ratio** are not used.

   * | If **erf.fixed_dt** is also specified, the timestep will be set to **fixed_dt**
       (lowered if it exceeds the CFL limit, see below).

   * | If **erf.fixed_dt** is not specified, the timestep will be computed using the CFL condition for compressible flow.
       If **erf.cfl** is specified, that CFL value will be used.  If not, the default value will be used.

-  | If **erf.timestepping_type** = **RK3_ImplicitSubstep** we must determine both the slow and fast timesteps.

   * | If **erf.fixed_dt** is specified, the slow timestep will be set to **fixed_dt**
       (lowered if it exceeds the CFL limit, see below).

   * | If **erf.fixed_dt** is not set, the slow timestep will be computed using the CFL
       condition for incompressible, anelastic or pseudo-incompressible flow.  If **erf.cfl** is specified, that CFL value will be used.
       If not, the default value will be used.

   * | There are several consistency checks before the fast timestep is computed.  Specifically, if any
       of the following are true the code will abort while reading the inputs.

     * | If **erf.fixed_mri_dt_ratio** is specified but is not an even positive integer

     * | If **erf.fixed_dt** and **erf.fixed_fast_dt** are specified and the ratio of **fixed_dt** to **fixed_fast_dt**
         is not an even positive integer

     * | If **erf.fixed_dt** and **erf.fixed_fast_dt** and **erf.fixed_mri_dt_ratio** are all specified but are inconsistent

   * | Once the slow timestep is set and the inputs are allowed per the above criteria,
       the fast timestep is computed in one of several ways:

     * | If **erf.fixed_fast_dt** is specified, the fast timestep will be set to **fixed_fast_dt**.

     * | If **erf.fixed_mri_dt_ratio** is specified and **erf.fixed_fast_dt** is not specified,
         the fast timestep will be the slow timestep divided by **fixed_mri_dt_ratio.**

     * | If neither **erf.fixed_mri_dt_ratio** nor **erf.fixed_fast_dt** is specified, then the fast timestep
         will be computed using the CFL condition for compressible flow with **erf.substepping_cfl**
         (default 0.7).  The ratio of slow timestep to fast timestep is rounded up, so the fast timestep
         never exceeds that limit, and then increased to the next even integer (or, if
         **erf.force_stage1_single_substep** = 0, to the next multiple of 6).

-  | A fixed timestep must respect the CFL limit.  Whenever a level has a new set of grids (at
     initialization, and right after a regrid), the Courant number of the fixed timestep on that
     level is computed from the same estimate as the adaptive timestep (for compressible flow the
     advective and acoustic speeds, with a third of the horizontal acoustic speed only when
     substepping, also with EB; for anelastic flow the advective speeds).  The limit is
     min(**erf.cfl**, 0.8): an **erf.cfl** below 0.8 is used as given, and a larger one is capped
     at 0.8, a margin below the stability limit.  If the Courant number exceeds the limit on any
     level, the fixed timestep is lowered on all levels to exactly the limit on the most
     constrained level, and a message is printed.
     **erf.fixed_fast_dt** is lowered by the same factor, so its ratio to **erf.fixed_dt** is
     kept, and **erf.fixed_mri_dt_ratio** is unchanged.  A regrid part-way through a coarse step
     cannot change the timestep of that step, so a lowered timestep applies from the next coarse
     step.  The timestep then stays fixed as the flow evolves; it is not lowered again until the
     grids change, but a warning is printed (once per set of grids) if the flow speeds up to a
     Courant number more than 10% above the limit.  The SBM donor-positivity and Cloud Chamber wall-transfer limits on a fixed
     timestep are checked after this lowering.  The fixed timestep and **erf.cfl** are saved in
     the checkpoint, so a restart with the same **erf.fixed_dt** continues with exactly the same
     timestep; a restart with a different **erf.fixed_dt** or **erf.cfl** checks it again.  A
     fixed timestep above the CFL limit can make the run unstable, for example on a refined level
     (`erf-model/ERF#5238 <https://github.com/erf-model/ERF/issues/5238>`_).
     Set **erf.fixed_dt_cfl_limit** = false to keep **erf.fixed_dt** as given.

   * **erf.advance_atmosphere** = false is for a model coupled to ERF that does not need the
     flow to change, for example a fire that spreads on one wind field. Nothing in the step of the
     atmosphere runs: the dynamical core, the microphysics, the radiation, the turbulence and
     surface schemes, the forcing and nudging terms and the wind farm models. The state of the
     atmosphere stays as it was initialized or read from a checkpoint; the plotfiles and
     checkpoints still carry it. Each step advances the time by **erf.fixed_dt** and, in a build
     with the fire coupling, the fire. No flow is advanced, so **erf.fixed_dt** is not compared
     with the CFL limit or lowered, whatever **erf.fixed_dt_cfl_limit**; **erf.cfl**,
     **erf.init_shrink**, **erf.change_max** and **erf.fixed_fast_dt** have no effect, nor
     does **erf.use_coupled_sst**: the sea surface temperature of a coupled ocean is
     read by the surface schemes, which do not run. A fixed
     timestep lowered by an earlier run is not restored from its checkpoint, and a checkpoint
     written with the atmosphere held does not record the timestep as checked, so a restart
     that advances the atmosphere checks it. The run stops at start-up:

     - without **erf.fixed_dt**, or with **amr.max_level** > 0;
     - with **erf.fire.coupling_type** other than ``"passive"``, with
       **erf.fire.smoke_enable** = true, or with a fire engine that asks for the rain of the
       atmosphere;
     - with **erf.flood.enable** = true, **erf.structures.model** or **erf.dust.enable** = true;
     - with **erf.terrain_type** = ``MovingFittedMesh``, whose mesh is moved inside the step
       of the atmosphere;
     - with **erf.use_real_bcs** = true, **erf.input_bndry_planes** = true,
       **erf.custom_binary.lateral_forcing** or **erf.custom_binary.surface_forcing**, whose
       data would change the held state;
     - with **erf.compute_mean_vars** = true, **erf.time_avg_vel** = true, the SBM
       microphysics, or particles, which are advanced inside the step of the atmosphere.

     Two limits remain with the user. The boundary conditions are still applied to the ghost
     cells at each step's time, so boundary values that depend on time change the ghost cells of
     the held state; periodic and steady boundaries leave it unchanged. And ERF no longer
     bounds **erf.fixed_dt**: it must suit the coupled model, which receives it as its step.

.. _examples-of-usage-6:

Examples of Usage of Additional Parameters
-------------------------------------------

-  | **erf.init_shrink** = 0.01
   | sets the initial slow time step to 1% of what it would be otherwise.
     Note that if **erf.init_shrink** :math:`\neq 1` and **fixed_dt** is specified,
     then the first time step will in fact be **erf.init_shrink** \* **erf.fixed_dt**.

-  | **erf.change_max** = 1.1
   | allows the slow time step to increase by no more than 10% in this case.
     Note that the time step can shrink by any factor; this only
     controls the extent to which it can grow.

.. _inputs-run-metadata:

Run Metadata
============

See :ref:`sec:RunMetadata` for what ``job_info`` records about where a run ran. The parameter documented there is

* ``erf.job_info_extra``: a file copied, unchanged, into every ``job_info`` as a "Workflow Information" section.

.. _inputs-restart-capability:

Restart Capability
==================

See :ref:`sec:Checkpoint` for how to control the checkpoint/restart capability.
The parameters documented there, rather than on this page, are

* ``amr.restart``, ``erf.check_file``, ``erf.check_int``, ``erf.check_per``,
  ``erf.restart``.

Additional Checkpoint Controls
------------------------------

These are AMReX-level checkpoint controls that may be specified either with the
``erf`` prefix or the ``amr`` prefix.

List of Parameters
~~~~~~~~~~~~~~~~~~

+--------------------+------------------------------+---------------------+---------+
| Parameter          | Definition                   | Acceptable Values   | Default |
+====================+==============================+=====================+=========+
| **amr.check_int**  | Checkpoint interval (steps)  | Integer >= 0        | -1      |
+--------------------+------------------------------+---------------------+---------+
| **amr.check_per**  | Checkpoint interval (time)   | Real >= 0           | -1.0    |
+--------------------+------------------------------+---------------------+---------+

Notes
~~~~~

- If both are specified, **amr.check_int** takes precedence and **amr.check_per**
  is ignored.
- These are in addition to the main checkpoint controls described in
  :ref:`sec:Checkpoint`.

.. _inputs-plotfiles:

PlotFiles
===============================

See :ref:`sec:Plotfiles` for how to control the types and frequency of plotfile
generation.  The parameters documented there, rather than on this page, are

* ``erf.file_name_digits``, ``erf.plot2d_file_1``, ``erf.plot2d_file_2``,
  ``erf.plot2d_int_1``, ``erf.plot2d_int_2``, ``erf.plot2d_per_1``, ``erf.plot2d_per_2``,
  ``erf.plot_face_vels``, ``erf.plot_file_1``, ``erf.plot_file_2``, ``erf.plot_int_1``,
  ``erf.plot_int_2``, ``erf.plot_per_1``, ``erf.plot_per_2``, ``erf.plot_file_on_restart``,
  ``erf.plotfile2d_type``,
  ``erf.plotfile2d_type_1``, ``erf.plotfile2d_type_2``, ``erf.plotfile_type``,
  ``erf.plotfile_type_1``, ``erf.plotfile_type_2``, ``erf.subvol.dxdydz``,
  ``erf.subvol.chunk_size``, ``erf.subvol.nxnynz``, ``erf.subvol.origin``, ``erf.subvol_file``, ``erf.subvol_int``,
  ``erf.subvol_per``, ``erf.use_real_time_in_pltname``, ``erf.plot2d.cloud_optics.kext_qc``,
  ``erf.plot2d.cloud_optics.kext_qi``, ``erf.plot2d.cloud_optics.kext_qr``,
  ``erf.plot2d.cloud_optics.kext_qs``, ``erf.plot2d.cloud_optics.kext_qg``,
  ``erf.plot2d.cloud_optics.reflectance_scale``, ``erf.plot2d.cloudy_pbl.inv_min_z``,
  ``erf.plot2d.cloudy_pbl.inv_max_z``, ``erf.plot2d.cloudy_pbl.inv_min_grad``,
  ``erf.plot2d.cloudy_pbl.tke_threshold``, ``erf.plot2d.cloudy_pbl.tke_max_z``,
  ``erf.plot2d.cloudy_pbl.cloud_q_threshold``.

The names of the fields that may be selected are listed in
:ref:`sec:Plotfile3DReference` and :ref:`sec:Plotfile2DReference`.

.. _inputs-boundary-files:

Boundary Files
==============

+----------------------+------------------------------+-------------------+----------------------+
| Parameter            | Definition                   | Acceptable Values | Default              |
+======================+==============================+===================+======================+
| **erf.write_erfbdy** | Write AMReX-native format    | Boolean           | true for non-restart |
|                      | boundary file for real-data  |                   | metgrid cases,       |
|                      | cases only                   |                   | otherwise false      |
+----------------------+------------------------------+-------------------+----------------------+
| **erf.use_erfbdy**   | Read the boundary data from  | Boolean           | false                |
|                      | the erfbdy file instead of   |                   |                      |
|                      | from nc_bdy_file; applies to |                   |                      |
|                      | the wrfinput pathway only    |                   |                      |
+----------------------+------------------------------+-------------------+----------------------+
| **erf.erfbdy_file**  | Name of the boundary file    | String            | "erfbdy"             |
+----------------------+------------------------------+-------------------+----------------------+

Additional Plotfile Controls
----------------------------

List of Parameters
~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 32 40 18 10

   * - Parameter
     - Definition
     - Acceptable values
     - Default
   * - **erf.compute_mean_vars**
     - Accumulate interval first and second moments for resolved plot diagnostics
     - Boolean
     - false
   * - **erf.mean_vars_reset_mode**
     - Reset moments after a complete 3-D plotfile batch or once at a specified time
     - ``plotfile`` or ``time``
     - ``plotfile``
   * - **erf.mean_vars_reset_time**
     - Reset time when reset mode is ``time``
     - Real [s], >= 0
     - -1.0

When ``erf.compute_mean_vars = true``, ERF makes the interval fields
``u_mean``, ``v_mean``, ``w_mean``, ``theta_mean``, the corresponding second
moments, resolved variances/covariances, and resolved ``tke_resolved`` available to
``erf.plot_vars_1`` and ``erf.plot_vars_2``. See
:ref:`sec:Plotfile3DReference` for definitions. In ``time`` reset mode, the
accumulator is reset once, at the first step whose start time is at or beyond
``erf.mean_vars_reset_time``.
In ``plotfile`` mode, a reset occurs only after all 3-D streams due at the
same output event have been written and at least one emitted stream contains
an interval diagnostic; a density-only stream does not close the shared
averaging window.
Also in ``plotfile`` mode, the sample taken at initialization is dropped at the
end of initialization whether or not an initial plotfile was written, so the
first interval covers the steps taken since initialization, just as every later
interval covers the steps since the previous output event. An initial plotfile
still reports that sample, i.e. the means of the initial state. Dropping it is
what keeps the averaging window independent of the output cadence, and so makes
the interval fields exact across a checkpoint/restart. In ``time`` mode the
initialization sample is part of the configured window and is kept.
In either mode, regridding keeps the averaging window: a remade level copies
its old accumulator wherever its old and new grids overlap, and cells it newly
covers, like a newly created level, take the coarser level's average over the
same window (by piecewise-constant interpolation). All levels therefore report
the same window; see :ref:`sec:Plotfile3DReference`.


.. _inputs-screen-output:

Screen Output
=============

.. _list-of-parameters-10:

List of Parameters
------------------

+----------------------------+------------------+----------------+----------------+
| Parameter                  | Definition       | Acceptable     | Default        |
|                            |                  | Values         |                |
+============================+==================+================+================+
| **amr.v**                  | verbosity of     | 0 or 1         | 0              |
|                            | Amr.cpp          |                |                |
+----------------------------+------------------+----------------+----------------+
| **erf.v**                  | verbosity of     | 0, 1 or 2      | 0              |
|                            | ERF.cpp          |                |                |
+----------------------------+------------------+----------------+----------------+
| **erf.sum_interval**       | if               |                |                |
|                            | :math:`> 0,`     |                |                |
|                            | how often (in    |                |                |
|                            | level-0 time     |                |                |
|                            | steps)           |                |                |
|                            | to compute and   | Integer        | -1             |
|                            | print integral   |                |                |
|                            | quantities       |                |                |
+----------------------------+------------------+----------------+----------------+

.. _examples-of-usage-9:

Examples of Usage
-----------------

-  | **erf.sum_interval** = 2
   | if **erf.sum_interval** :math:`> 0` then the code computes and
     prints certain integral quantities, such as total mass, momentum
     and energy in the domain every **erf.sum_interval** level-0 steps.
     In this example the code will print these quantities every two
     coarse time steps (with **erf.v** :math:`\geq 1`). The print statements have the form
   | TIME= 1.91717746
   |  MASS       = 1.7924102790000001e+34
   | for example, with a line each for the mass, :math:`\rho\theta`, the scalar and the total
     moisture. With more than one level each line holds two values, ``SL/ML``: the integral
     over level 0 alone and the composite one, which uses the finest data available. Each cell
     is weighted by its volume, :math:`\det J/(m_x m_y)`, so these are the quantities the
     discretization conserves, and they are printed with every digit of the working
     precision. If this line is commented out then it will not compute
     and print these quantities.

.. _inputs-diagnostic-outputs:

Diagnostic Outputs
==================

If ``erf.v`` is set then one or more additional output files may be requested.
These are **useful for idealized, horizontally homogeneous simulation domains**
and include (1) a surface time history file, (2) a history of mean profiles,
(3) a history of vertical flux profiles (i.e., variances and covariances),
(4) a history of modeled subgrid stresses, and (5) a history of large scale
forcing and nudging data. The profiles are calculated from planar averages.

The number of output filenames specified through ``erf.data_log`` dictates the
level of output. E.g., specifying 3 filenames will give outputs (1), (2), and (3);
specifying 5 filenames will also include output (5). Data files are only written
if ``erf.profile_int > 0``.

With EB SurfaceLayer active (for any ``zlo.type``), the surface time history
reports ``u_star``, ``t_star``, and ``olen`` as ``nan`` (unavailable). The EB
fields use a 3D layout, and ``surface_sum`` samples the lowest grid plane rather
than averaging over the embedded surface. These entries do not indicate zero surface fluxes.

This output functionality has not been implemented for terrain.
For **real simulation domains**, users should use 2-D and 3-D :ref:`sec:Plotfiles`.

.. _list-of-parameters-10a:


List of Parameters
------------------

+-------------------------------------+----------------------------------------------------------+--------------------+------------------+
| Parameter                           | Definition                                               | Acceptable Values  | Default          |
+=====================================+==========================================================+====================+==================+
| **erf.data_log**                    | Output filename(s)                                       | Up to five strings | NONE             |
+-------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.der_data_log**                | Output filename(s) for derived data                      | Up to four strings | NONE             |
+-------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.energy_data_log**             | Output filename for the level-0 volume-weighted means of | One string         | NONE             |
|                                     | the total mass rho_d (1 + q_t) [kg/m3] and the total     | (the first of up   |                  |
|                                     | energy [J/m3], every erf.sum_interval steps or           | to four is         |                  |
|                                     | erf.sum_period seconds when erf.v > 0. q_t sums the      | written)           |                  |
|                                     | vapor, liquid (cloud, rain) and ice mixing ratios. The   |                    |                  |
|                                     | energy is a diagnostic definition (Romps 2008):          |                    |                  |
|                                     | internal energy with constant heat capacities, from      |                    |                  |
|                                     | liquid water at the triple point, plus kinetic and       |                    |                  |
|                                     | potential energy; ERF does not conserve it exactly       |                    |                  |
+-------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.acoustic_energy_data_log**    | Output filename for the volume integral (all levels) of  | One string         | NONE             |
|                                     | the linear acoustic energy, p'^2/(2 rho_0 c_0^2) and     |                    |                  |
|                                     | rho_0 u'.u'/2, with p' = p - p_0 measured from the base  |                    |                  |
|                                     | state and c_0^2 = gamma p_0/rho_0. Columns are time,     |                    |                  |
|                                     | Ea_pot, Ea_kin, Ea_tot, then P_heat, the integral of     |                    |                  |
|                                     | p' Q / theta_0 for the custom theta source Q (0          |                    |                  |
|                                     | without one), p_mean, the volume mean of p', and         |                    |                  |
|                                     | dps_dt, the level-0 mean of the absolute value of        |                    |                  |
|                                     | dp/dt in the lowest cells since the last row,            |                    |                  |
|                                     | written every erf.sum_interval steps or                  |                    |                  |
|                                     | erf.sum_period seconds                                   |                    |                  |
+-------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.acoustic_energy_ref_vel**     | Background velocity [m/s] subtracted from u to give u'   | Three Reals        | 0 0 0            |
|                                     | in the acoustic energy                                   |                    |                  |
+-------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.profile_int**                 | Interval (number) of steps between outputs               | Integer            | -1               |
+-------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.destag_profiles**             | Interpolate all outputs to cell-center heights           | Boolean            | true             |
+-------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.Ave_Plane**                   | index of the direction normal to the planes used when    | 0, 1, 2            | 2                |
|                                     | computing horizontal averages                            |                    |                  |
+-------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.time_avg_vel**                | accumulate and output time-averaged velocity fields      | Boolean            | false            |
+-------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.test_mapfactor**              | set the map scale factors to 0.5 instead of 1 for        | Boolean            | false            |
|                                     | testing; see :ref:`sec:MapFactors`                       |                    |                  |
+-------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.test_mapfactor_amp**          | if nonzero, set the level-0 map scale factors to         | Real               | 0                |
|                                     | 1 + amp sin(2 pi x/Lx) cos(2 pi y/Ly) for testing;       |                    |                  |
|                                     | see :ref:`sec:MapFactors`                                |                    |                  |
+-------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.sum_period**                  | wall-clock-independent simulation-time interval [s]      | Real               | -1.0 (not used)  |
|                                     | between integrated-quantity summaries; an alternative to |                    |                  |
|                                     | ``erf.sum_interval``                                     |                    |                  |
+-------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.pert_interval**               | number of steps between reports of the perturbational    | Integer            | -1 (not used)    |
|                                     | diagnostics                                              |                    |                  |
+-------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.profile_rad_int**             | number of steps between writes of the radiation profile  | Integer            | -1 (not used)    |
|                                     | log ``erf.rad.datalog`` (RRTMGP and Simple models);      |                    |                  |
|                                     | see :ref:`sec:RadiationDatalog`                          |                    |                  |
+-------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.plot_lsm**                    | write the land-surface-model fields to the plotfile      | Boolean            | false            |
|                                     | (``plt_lsm_*``). With NetCDF plotfiles the SLM fields go |                    |                  |
|                                     | to one file per level, ``plt_lsm_lev<L>.nc``, each on    |                    |                  |
|                                     | that level's whole domain (cells outside a refined       |                    |                  |
|                                     | level's grids are left unset), with one time entry per   |                    |                  |
|                                     | plotfile; a restarted run appends to these files. The 3D |                    |                  |
|                                     | land plotfiles ``plt_lsm_<step>`` are always written in  |                    |                  |
|                                     | the AMReX format                                         |                    |                  |
+-------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.plot_surfmodel**              | write SurfaceModel fields to ``plt_surf_*`` files;       | Boolean            | both LSM+Urban   |
|                                     | independent of ``erf.plot_lsm``                          |                    | active by default|
|                                     |                                                          |                    | false otherwise  |
+-------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.plot_rad**                    | write the radiation fields to the plotfile; read only in | Boolean            | false            |
|                                     | an RRTMGP build                                          |                    |                  |
+-------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.plot_face_terrain_blanking**  | write the face-based terrain blanking mask to the        | Boolean            | false            |
|                                     | plotfile                                                 |                    |                  |
+-------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.write_eb_surface**            | write the embedded-boundary surface as a separate file   | Boolean            | false            |
|                                     | (eb.pvtp) and, for erf.terrain_type = EB, its nodal      |                    |                  |
|                                     | level set (eb_levelset.vtm, in the directory of          |                    |                  |
|                                     | erf.plot_file_1), once at initialization. eb.pvtp holds  |                    |                  |
|                                     | the finest level that exists then, and eb_levelset.vtm   |                    |                  |
|                                     | every level that exists then (not levels made later by   |                    |                  |
|                                     | regridding). The level set needs a mesh with constant dz |                    |                  |
+-------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.rad.datalog**                 | name of the log file to which radiation profiles are     | String             | None             |
|                                     | written; see :ref:`sec:RadiationDatalog`                 |                    |                  |
+-------------------------------------+----------------------------------------------------------+--------------------+------------------+

All profiles are planar-averaged quantities :math:`\langle\cdot\rangle`
that are destaggered by interpolating to cell centers where appropriate.
Setting ``erf.destag_profiles = false`` will
keep vertically staggered quantities on z faces -- quantities already at cell
centers or on x/y faces will remain at those locations. Note that all output
quantities -- whether cell-centered or face-centered -- will be output on the
staggered grid. The user should discard values at the highest z level
(corresponding to the z-dir of ``amr.n_cell`` + 1) for destaggered quantities.
Staggered quantities are indicated below.

The requested output files have the following columns:


* Surface time history

  #. Time (s)

  #. Friction velocity, :math:`u_*` (m/s)

  #. Surface-layer potential temperature scale, :math:`\theta_*` (K)

  #. Obukhov length, :math:`L` (m)

* Mean flow profiles

  #. Time (s)

  #. Height (m)

  #. X-velocity, :math:`\langle u \rangle` (m/s)

  #. Y-velocity, :math:`\langle v \rangle` (m/s)

  #. *Z-velocity*, :math:`\langle w \rangle` (m/s) -- *staggered*

  #. Dry air density, :math:`\langle \rho \rangle` (kg/m3)

  #. Total (moist) potential temperature, :math:`\langle \theta \rangle` (K)

  #. Turbulent kinetic energy (TKE), :math:`\langle k \rangle` (m2/s2) from the Deardorff subgrid model only

  #. Eddy diffusivity, :math:`\langle K \rangle` (kg/(m-s)) from the subgrid model

  #. Water vapor mixing ratio, :math:`\langle q_v \rangle` (kg/kg) from the microphysics model

  #. Cloud water mixing ratio, :math:`\langle q_c \rangle` (kg/kg) from the microphysics model

  #. Rain water mixing ratio, :math:`\langle q_r \rangle` (kg/kg) from the microphysics model, if available

  #. Ice mixing ratio, :math:`\langle q_i \rangle` (kg/kg) from the microphysics model, if available

  #. Snow mixing ratio, :math:`\langle q_s \rangle` (kg/kg) from the microphysics model, if available

  #. Graupel mixing ratio, :math:`\langle q_g \rangle` (kg/kg) from the microphysics model, if available

* Vertical flux profiles

  #. Time (s)

  #. Height (m)

  #. X-velocity variance, :math:`\langle u^\prime u^\prime \rangle` (m2/s2)

  #. X,Y-velocity covariance, :math:`\langle u^\prime v^\prime \rangle` (m2/s2)

  #. *X,Z-velocity covariance*, :math:`\langle u^\prime w^\prime \rangle` (m2/s2) -- *staggered*

  #. Y-velocity variance, :math:`\langle v^\prime v^\prime \rangle` (m2/s2)

  #. *Y,Z-velocity covariance*, :math:`\langle v^\prime w^\prime \rangle` (m2/s2) -- *staggered*

  #. *Z-velocity variance*, :math:`\langle w^\prime w^\prime \rangle` (m2/s2) -- *staggered*

  #. X-direction heat flux, :math:`\langle u^\prime \theta^\prime \rangle` (K m/s)

  #. Y-direction heat flux, :math:`\langle v^\prime \theta^\prime \rangle` (K m/s)

  #. *Z-direction heat flux*, :math:`\langle w^\prime \theta^\prime \rangle` (K m/s) -- *staggered*

  #. Temperature variance, :math:`\langle \theta^\prime \theta^\prime \rangle` (K m/s)

  #. X-direction turbulent transport of TKE, :math:`\langle u_i^\prime u_i^\prime u^\prime \rangle` (m3/s3)
     -- Note: :math:`u_i u_i = uu + vv + ww`

  #. Y-direction turbulent transport of TKE, :math:`\langle u_i^\prime u_i^\prime v^\prime \rangle` (m3/s3)

  #. *Z-direction turbulent transport of TKE*, :math:`\langle u_i^\prime u_i^\prime w^\prime \rangle` (m3/s3) -- *staggered*

  #. X-direction pressure transport of TKE, :math:`\langle p^\prime u^\prime \rangle` (m3/s3)

  #. Y-direction pressure transport of TKE, :math:`\langle p^\prime v^\prime \rangle` (m3/s3)

  #. *Z-direction pressure transport of TKE*, :math:`\langle p^\prime w^\prime \rangle` (m3/s3) -- *staggered*

  #. *Z-direction flux of water vapor*, :math:`\langle q_v^\prime w^\prime \rangle` (m/s) -- *staggered*

  #. *Z-direction flux of cloud water*, :math:`\langle q_c^\prime w^\prime \rangle` (m/s) -- *staggered*

  #. *Z-direction flux of rain water*, :math:`\langle q_r^\prime w^\prime \rangle` (m/s) -- *staggered*

  #. *Z-direction virtual temperature flux*, :math:`\langle w^\prime \theta_v^\prime \rangle` (K m/s) -- *staggered*

* Modeled subgrid-scale (SGS) profiles

  #. SGS stress tensor component, :math:`\tau_{11}` (m2/s2)

  #. SGS stress tensor component, :math:`\tau_{12}` (m2/s2)

  #. *SGS stress tensor component*, :math:`\tau_{13}` (m2/s2) -- *staggered*

  #. SGS stress tensor component, :math:`\tau_{22}` (m2/s2)

  #. *SGS stress tensor component*, :math:`\tau_{23}` (m2/s2) -- *staggered*

  #. SGS stress tensor component, :math:`\tau_{33}` (m2/s2)

  #. *SGS heat flux*, :math:`\tau_{\theta w}` (K m/s) -- *staggered*

  #. *SGS water vapor flux*, :math:`\tau_{q_v w}` (K m/s) -- *staggered*

  #. *SGS cloud water flux*, :math:`\tau_{q_c w}` (K m/s) -- *staggered*

  #. SGS turbulence dissipation, :math:`\epsilon` (m2/s3)

* Large scale forcing and nudging profiles

  #. Time (s)

  #. Height (m)

  #. Total applied temperature tendency, :math:`\partial \theta / \partial t` (K/s)

  #. Total applied water vapor tendency, :math:`\partial q_v / \partial t` (kg/kg/s)

  #. Large-scale subsidence velocity, :math:`w_{sub}` (m/s)

  #. Horizontal temperature tendency, :math:`\partial \theta / \partial t` (K/s)

  #. Horizontal water vapor tendency, :math:`\partial q_v / \partial t` (kg/kg/s)

  #. Vertical temperature tendency, :math:`\partial \theta / \partial t` (K/s)

  #. Vertical water vapor tendency, :math:`\partial q_v / \partial t` (kg/kg/s)

  #. Vertical cloud water tendency, :math:`\partial q_c / \partial t` (kg/kg/s)

  #. Temperature nudging tendency, :math:`\theta_{nudge}` (K/s)

  #. Water vapor nudging tendency, :math:`q_{v,nudge}` (kg/kg/s)

  #. X-velocity nudging tendency, :math:`u_{nudge}` (m/s2)

  #. Y-velocity nudging tendency, :math:`v_{nudge}` (m/s2)

.. note::

   The vertical tendency columns are only populated for interior cells between
   the bottom and top boundaries; they are zero at the domain edges.


.. _inputs-data-sampling-outputs:

Data Sampling Outputs
=====================

.. note::
   **For WRF users**: The ERF analog of **wrfout** and **auxhist** history
   files are AMReX-format :ref:`sec:Plotfiles`. Unlike WRF, which combines
   2-D and 3-D field quantities into a single history file, ERF allows separate
   outputs at different intervals.

   To obtain history files in netcdf format, it is recommended to convert from
   the native AMReX output using postprocessing tools provided in Exec/Tools if
   using gmake, or with the ``ERF_ENABLE_TOOLS`` flag if using cmake.

   The ERF analog of **tslist** output is the station time series described in
   :ref:`inputs-station-time-series` below, which samples named points given in
   latitude and longitude.  The line and plane sampling described first in this
   section writes whole lines and planes rather than points.

Data along query lines or planes may be output during the simulation if
``erf.do_line_sampling = true`` or  ``erf.do_plane_sampling = true``, respectively.
The potential temperature and wind-speed will be written to native ``plt_line/plane``
at the step frequency dictated by ``erf.line_sampling_interval = <int>`` or
``erf.plane_sampling_interval = <int>``. For line sampling,
users must prescribe either ``sample_line_lo`` and ``sample_line_hi`` inputs, which are
3 integer values corresponding to the (i,j,k) indices at the beginning and end of the line,
or ``sample_line_lo_real`` and ``sample_line_hi_real``, which are 3 real values corresponding
to the physical locations of the beginning and end of the line. These two ways of specifying
the line are mutually exclusive. The indices of ``sample_line_lo`` and ``sample_line_hi`` are
those of level 0, and these lines are sampled on level 0 even when there are finer levels; a line
given by ``sample_line_lo_real`` and ``sample_line_hi_real`` is sampled on the finest level that
holds the entire line. Additionally, users must specify ``sample_line_dir`` to
prescribed the direction of the line. The same inputs are used for the plane sampling except
that ``sample_plane_lo/hi``
must be the physical locations of the plane corners. By default, sampled line and plane data will have the
prefixes "plt_line" and "plt_plane", respectively. Names for sampled data may optionally
be provided with ``sample_line_name`` and/or ``sample_plane_name`` -- if provided, each
line and/or plane must be named.

Sampling may start later than the run does. ``erf.line_sampling_start_time`` and
``erf.plane_sampling_start_time`` (seconds, default 0) give the elapsed time before which the
line and the plane samplers write nothing. The time is counted from the start of the run, as for
``erf.bndry_output_start_time``: the run's own start time is not added, and a restart does not
count it anew. The samples written after the start time are those a run without a start time
writes at the same steps; the start time removes the earlier ones and does not shift the later
ones. ``erf.station_sampling_start_time`` does the same for the station time series below.

A line runs along one direction, ``sample_line_dir``: its two ends must agree in the other two
directions, and its lo end may not be above its hi end; ERF aborts otherwise. Lines given by
``sample_line_lo_real`` and ``sample_line_hi_real`` are not supported with moving terrain
(``erf.terrain_type = MovingFittedMesh``); lines given by indices are.

In a run with latitude and longitude arrays (a WRF or metgrid initialization, or a restart from
one), a line may instead be given by ``sample_line_lo_latlon`` and ``sample_line_hi_latlon``:
latitude, longitude (in degrees) and z of each end. Each end is placed on the grid as a station
placed by ``.lat`` and ``.long`` is, and the line is then treated as one given by
``sample_line_lo_real`` and ``sample_line_hi_real``, so z is measured as described below,
including with ``erf.sample_line_z_agl``. ERF aborts in a run without latitude and longitude
arrays, and when an end is outside the domain.

- A vertical line (``sample_line_dir = 2``) gives the same latitude and longitude at both ends,
  for example a profile over a site.
- A horizontal line (``sample_line_dir = 0`` or ``1``) gives the same z at both ends. On a
  projected grid two points are in general not on one row of cells, so the ends must lie within
  one cell of each other across the line; the line is then sampled along the row through its lo
  end. The lo end must be at the lower x (or y) of the two; ERF aborts otherwise. The latitude
  and longitude that each end reaches, and how far the hi end is from the row, are printed at
  start-up.

For example, a profile up to 2 km above the ground over one site, and an east-west transect at
500 m between two sites at the same latitude:

::

   erf.do_line_sampling      = true
   erf.line_sampling_interval = 10
   erf.sample_line_dir       = 2 0
   erf.sample_line_lo_latlon = 40.00 -105.20    0.   40.00 -105.40 500.
   erf.sample_line_hi_latlon = 40.00 -105.20 2000.   40.00 -105.00 500.
   erf.sample_line_z_agl     = true

On a stretched or terrain-fitted mesh, the cells of a line given by ``sample_line_lo_real`` and
``sample_line_hi_real`` come from the heights of the column through its first point. A vertical
line (``sample_line_dir = 2``) runs from the cell that holds the lower z to the cell that holds the
upper z, each clamped to the column. A horizontal line is the row of cells at the level of cells
that holds z in that column, so it follows the terrain-fitted mesh rather than a constant height.
The line is sampled on the finest level that holds these cells. The z values are heights above sea
level, or above the ground under the first point of the line if ``erf.sample_line_z_agl = true``.
With immersed terrain (``erf.terrain_type = ImmersedForcing`` or ``EB``) the ground is the
terrain surface, as for stations, rather than the bottom of the flat mesh. On these meshes the
variable ``z``, the height of each sample, is always written with the line, since the z
coordinates of a line plotfile assume equally spaced levels; it may be requested on any mesh.

A plane is placed, and its plotfile written, in the computational coordinates, in which the
levels of cells are equally spaced. On a stretched or terrain-fitted mesh these are not the
physical height. A horizontal plane (``sample_plane_dir = 2``) at z is interpolated between the two
levels of cells whose nominal heights bracket z, so over terrain it follows the mesh rather than a
constant physical height; the vertical axis of a vertical plane is the nominal height of each level
of cells. On these meshes the variable ``z_phys``, the physical height of each sample, is always
written with the planes; it may be requested on any mesh. Planes at a constant physical height are
not supported. A horizontal line with ``erf.sample_line_interp = true`` gives a 1-D transect at a
constant height.

With ``erf.sample_line_interp = true``, lines given by ``sample_line_lo_real`` and
``sample_line_hi_real`` (or ``sample_line_lo_latlon`` and ``sample_line_hi_latlon``) are sampled
at the requested heights instead of at the cells that hold them, as for a comparison with a tower
or a lidar, on any mesh:

- A vertical line is sampled at ``erf.sample_line_npts`` heights evenly spaced from its lo z to
  its hi z, in the column of cells that holds it; one height, with lo z equal to hi z, gives a
  single tower height. Without ``erf.sample_line_npts``, every vertical line must have its lo z
  equal to its hi z and is sampled at that height.
- A horizontal line is sampled at its z in every column of cells it crosses, so over terrain it
  stays at a constant height rather than following the mesh; its ``erf.sample_line_npts`` is 0.

The heights are above sea level, or with ``erf.sample_line_z_agl = true`` above the ground under
each column, so a horizontal line then follows the terrain at a constant height above it. The
ground of a column is that of the level the line is sampled on, the mean of the four nodes under
the column (the terrain surface with immersed terrain), as for stations; on a level that stops
above the ground it is the level-0 ground, bilinear at the column's center. Each variable is
interpolated linearly in height between the two cell centers of the column that bracket the
height, as for stations: between the ground and the lowest cell center it takes that cell's
value, and between the top cell center and the top of the domain the top cell's. A sample below
the ground (for example where a horizontal line crosses a hill) or above the top of the domain is
written as ``erf.sampling_covered_value``, with a volume fraction of 0. With immersed terrain,
cells covered by the terrain are not used, and the lowest cell center is that of the lowest cell
with fluid.

The variable ``z`` is the height of each sample above sea level. In a line plotfile the z
coordinate is instead the requested height, so with ``erf.sample_line_z_agl = true`` it is the
height above the ground while ``z`` is the height above sea level. With text output,
``plt_line_levL.zcc`` holds the heights of the samples above sea level.

A line is sampled on the finest level that holds every cell its samples read, so a horizontal
line that crosses the edge of a refined level is sampled, all of it, on a coarser level that
holds all of it. The samples are not interpolated across a line: a horizontal line takes the
columns of the row of cells through its lo end, and a vertical line its column.
``erf.sample_line_interp`` is not supported for lines given by ``sample_line_lo`` and
``sample_line_hi``, which name cells rather than heights.

Plane samples are written as true multi-level AMReX plotfiles: every refinement level
whose grids intersect the plane is written (``Level_0``, ``Level_1``, ...), so a plane
that cuts through static refinement patches retains the finer in-plane resolution there.
By default all intersecting levels are written; ``erf.plane_sampling_max_level = <int>``
caps the finest level (``0`` forces level-0-only output). The slice-normal direction is
resolved natively on each level by replicating the sampled plane across the level's cells,
so the resulting dataset has an isotropic refinement ratio and loads cleanly in amrvis. A plane is
interpolated linearly between the two layers of cells on either side of it, across grid and
periodic boundaries; within half a cell of the domain boundary, or of the edge of a refined
level, it takes the value of the cell it lies in.

Line and plane samples will be default be written to plotfiles, one plotfile per output
snapshot, with all output variables in the same file. Alternatively, line sampling has
the ``erf.line_sampling_text_output`` option, which writes one text file per output
variable, with all snapshots appended to the same file over time. This is similar to the
tslist output from WRF but output is provided only from the finest domain that contains
the entire requested sampling line; velocities are also destaggered. With text output, the
heights of the cells of each line on level ``L`` are written to ``plt_line_levL.zcc``, one row
per line, when the level is made and again whenever a regrid changes its grids.

The sampled variables can be selected with the ``erf.line_sampling_vars`` and
``erf.plane_sampling_vars`` options and include a subset of the plotfile outputs:
``density``, ``x_velocity``, ``y_velocity``, ``z_velocity``, ``magvel``,
``theta``, ``qv``, ``qc``, and ``pressure``. Line sampling additionally supports
``conserved``, ``sgs_tke``, ``sgs_tau11``, ``sgs_tau12``, ``sgs_tau13``, ``sgs_tau22``,
``sgs_tau23``, ``sgs_tau33``, and ``sgs_hfx3``. Both also support the physical height of each
sample, written as ``z`` by line sampling and as ``z_phys`` (the name of the 3D plotfile variable)
by plane sampling, which accepts either name, and ``volfrac``, the volume fraction of each cell
(1 without immersed terrain).
``conserved`` writes every component of the conserved state as stored, named ``cons_0``,
``cons_1``, ... in component order (density, rho theta, ...). The variables are written in a
fixed order, not the order they are listed in.
The SGS stresses ``sgs_tau11``, ``sgs_tau22`` and ``sgs_tau33`` are stored at cell centers; the
other stresses and the heat flux are averaged from their native edge/face locations to cell
centers; if their diffusion storage is unavailable, ERF writes zero. Velocities
are output at cell centers only. The water vapor mixing ratio ``qv`` will only
output valid values if a moisture model is used. Pressure is calculated from
rho*theta and will account for moisture if ``qv`` is requested.
``sgs_tke`` is zero unless the selected level has a prognostic TKE closure
(``Deardorff``, k-equation RANS, MYJ/MYNN, or a SHOC-family PBL); Smagorinsky
and ``les_type = None`` do not provide prognostic TKE and their unused state
slot is never sampled.

With immersed terrain (``erf.terrain_type = EB`` or ``ImmersedForcing``), a cell covered by the
terrain (volume fraction 0) holds no fluid, so every variable sampled there is written as
``erf.sampling_covered_value`` (default -9999) instead, except ``z`` and ``volfrac``. A plane
sample interpolated from a covered cell is written the same way. This applies to
``ImmersedForcing`` too, where covered cells carry a state forced towards rest; that state is not
written. The fill value is finite rather than NaN so that writing the samples cannot trip a
floating-point exception trap.

A cut cell is written as is, with the value of the cell. Requesting ``volfrac`` shows which
samples are in cut cells; to leave out cells that are almost covered, threshold on ``volfrac``
rather than test for ``erf.sampling_covered_value``.

.. _list-of-parameters-10b:


List of Parameters
------------------

+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| Parameter                          | Definition                                               | Acceptable Values  | Default          |
+====================================+==========================================================+====================+==================+
| **erf.line_sampling_interval**,    | Output frequency (steps)                                 | Integer            | -1               |
| **erf.plane_sampling_interval**    |                                                          |                    |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.line_sampling_per**,         | Output frequency (time)                                  | Real               | -1               |
| **erf.plane_sampling_per**         |                                                          |                    |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.line_sampling_start_time**,  | Elapsed time before which nothing is written; the        | Real, seconds      | 0.0              |
| **erf.plane_sampling_start_time**  | samples after it are those of a run without a start time |                    |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.do_line_sampling**           | Flag to do line sampling                                 | Boolean            | false            |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.do_plane_sampling**          | Flag to do plane sampling                                | Boolean            | false            |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.sample_line_dir**            | Directionality of the line                               | Integer            | None             |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.sample_plane_dir**           | Directionality of the plane                              | Integer            | None             |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.sample_line_lo/hi**          | Bounding (i,j,k) on the line(s)                          | 3 Integers per     | None             |
|                                    |                                                          | line               |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.sample_line_lo_real**,       | Bounding point on the line(s)                            | 3 Reals per line   | None             |
| **erf.sample_line_hi_real**        |                                                          |                    |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.sample_line_lo_latlon**,     | Latitude, longitude (degrees) and z of each end of the   | 3 Reals per line   | None             |
| **erf.sample_line_hi_latlon**      | line(s); needs latitude/longitude arrays                 |                    |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.sample_line_z_agl**          | z of the real bounding points of the lines is the height | Boolean            | false            |
|                                    | above the ground instead of above sea level              |                    |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.sample_line_interp**         | Sample the real lines at their requested heights,        | Boolean            | false            |
|                                    | interpolated in height in each column                    |                    |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.sample_line_npts**           | With erf.sample_line_interp: the number of heights of    | 1 Integer per line | 1 for a vertical |
|                                    | each vertical line, from lo z to hi z; 0 for a           |                    | line with equal  |
|                                    | horizontal line                                          |                    | lo and hi z      |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.sample_plane_lo/hi**         | Bounding point on the plane(s)                           | 3 Reals per plane  | None             |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.sample_line_name**           | Output prefix of each line                               | One string per     | None             |
|                                    |                                                          | sample line        |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.sample_plane_name**          | Output prefix of each plane                              | One string per     | None             |
|                                    |                                                          | sample plane       |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.line_sampling_text_output**  | Write text files instead of AMReX plotfiles              | Boolean            | false            |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.line_sampling_vars**         | Specify sampled variables; SGS fields are line- only     | List of strings    | theta, magvel    |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.plane_sampling_vars**        | Specify sampled variables                                | List of strings    | theta, magvel    |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.sampling_covered_value**     | Line and plane sampling: value written for samples in    | Real               | -9999            |
|                                    | cells covered by immersed terrain (EB, ImmersedForcing)  |                    |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.plane_sampling_max_level**   | Cap on finest level written to the plane plotfile        | Integer            | -1 (all          |
|                                    |                                                          |                    | intersecting     |
|                                    |                                                          |                    | levels)          |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.sample_point**               | points at which the state is written to a log, given as  | List of Integers,  | None             |
|                                    | flattened (i,j,k) index triples of level 0               | in triples         |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.sample_point_real**          | as above, but the points are given as flattened (x,y,z)  | List of Reals, in  | None             |
|                                    | physical-coordinate triples                              | triples            |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.sample_point_latlon**        | as above, but the points are given as flattened          | List of Reals, in  | None             |
|                                    | (latitude, longitude, z) triples; needs                  | triples            |                  |
|                                    | latitude/longitude arrays                                |                    |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.sample_point_z_agl**         | z of ``erf.sample_point_real`` / ``_latlon`` is the      | Boolean            | false            |
|                                    | height above the ground instead of above sea level       |                    |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.sample_point_log**           | log-file name for each sampled point; exactly one name   | List of Strings    | None             |
|                                    | per point is required                                    |                    |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.sample_line**                | lines along which the state is written to a log, given   | List of Integers,  | None             |
|                                    | as flattened (i,j,k) index triples; may not be combined  | in triples         |                  |
|                                    | with ``erf.sample_line_real`` or ``_latlon``             |                    |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.sample_line_real**           | as above, but the lines are given as flattened (x,y,z)   | List of Reals, in  | None             |
|                                    | physical-coordinate triples; may not be combined with    | triples            |                  |
|                                    | ``erf.sample_line`` or ``_latlon``                       |                    |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.sample_line_latlon**         | as above, but the lines are given as flattened           | List of Reals, in  | None             |
|                                    | (latitude, longitude) pairs in degrees; needs            | pairs              |                  |
|                                    | latitude/longitude arrays                                |                    |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.sample_line_log**            | log-file name for each sampled line; exactly one name    | List of Strings    | None             |
|                                    | per line is required                                     |                    |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+

``erf.sample_line``, ``erf.sample_line_real`` and ``erf.sample_line_latlon`` are a shorthand for
line sampling. Each line is the full-depth vertical column through the given cell or point on
level 0 (its k or z is not used, and only x and y must lie in the domain), sampled with the line-sampling machinery above with the variables
``conserved``, ``x_velocity``, ``y_velocity``, ``z_velocity`` and ``sgs_tau11`` ...
``sgs_tau33``. Each line is written to its own log at the cadence of the other logs
(``erf.sum_interval`` or ``erf.sum_per``), one row per sample: the time, then each variable over
the column from bottom to top, in that order. A point of ``erf.sample_line_latlon`` is placed on
the grid as a station placed by ``.lat`` and ``.long`` is, in a run with latitude and longitude
arrays (a WRF or metgrid initialization, or a restart from one); the latitude and longitude it
reaches are printed at start-up. ERF aborts in a run without those arrays, and when a point is
outside the domain. The stresses are at cell centers, as for line
sampling; before this used the line sampler, ``tau12``, ``tau13`` and ``tau23`` were written at the
lower corner edge of each cell instead.

``erf.sample_point``, ``erf.sample_point_real`` and ``erf.sample_point_latlon`` (only one of
them) give single points, each written to its own log, ``erf.sample_point_log``, at the same
cadence: one row per sample, the time and then every conserved component of the cell that
holds the point. Each point is a line of one cell of the line-sampling machinery above.

- A point of ``erf.sample_point`` is that (i,j,k) cell of level 0, and is sampled on level 0.
- A point of ``erf.sample_point_real`` is sampled on the finest level that holds it. On a
  stretched or terrain-fitted mesh its cell is found from the heights of its column, as for a
  line of ``erf.sample_line_lo_real``, and z is clamped to the column. z is the height above
  sea level, or above the ground under the point if ``erf.sample_point_z_agl = true`` (with
  immersed terrain, the terrain surface). These points are not supported with moving terrain.
- A point of ``erf.sample_point_latlon`` is placed on the grid as a station placed by
  ``.lat`` and ``.long`` is, and is then a point of ``erf.sample_point_real``. It needs a run with
  latitude and longitude arrays; the latitude and longitude it reaches are printed at start-up.

ERF aborts when a point is outside the domain. With ``erf.terrain_type = EB`` or
``ImmersedForcing``, a point in a covered cell is written as ``erf.sampling_covered_value``. For
interpolated values, or other variables at a point, see station output (``erf.station_names``).

.. _examples-of-usage-10b:

Example of Usage
-----------------

::

   erf.do_line_sampling = true               # Do line sampling
   erf.line_sampling_interval = 1            # Write plt files every step
   erf.sample_line_lo   = 5 32  5 10   32 5  # Lo points for two lines
   erf.sample_line_hi   = 5 32 25 1000 32 5  # Hi points for two lines
   erf.sample_line_dir  = 2 0                # One line in z and one in x

   erf.do_plane_sampling = true              # Do plane sampling
   erf.plane_sampling_interval = 10          # Write plt files every 10 steps
   erf.plane_sampling_start_time = 3600.0    # ... from one hour into the run on
   erf.sample_plane_lo   =  48.0  48.0  32.0 # Lo points for one plane
   erf.sample_plane_hi   = 320.0 320.0  32.0 # Hi points for one plane
   erf.sample_plane_dir  = 2                 # One plane with z normal


.. _inputs-station-time-series:

Station Time Series
===================

A station is a named set of points at which a chosen set of variables is written
to an ASCII time series, one file per station, for comparison against
meteorological tower and surface-station observations.  This is the ERF analog
of WRF's **tslist**.

Stations are declared the way refinement indicators are: ``erf.station_names``
lists the names, and the keys of each station live under its own prefix.

::

   erf.station_names = Lake1 Forests

   erf.Lake1.field    = rain_accum
   erf.Lake1.lat      = 45.13
   erf.Lake1.long     = -122.34

   erf.Forests.field  = magvel local_helicity
   erf.Forests.lat    = 45.20 45.41
   erf.Forests.long   = -122.10 -122.02
   erf.Forests.height_agl = 10.0 80.0

   erf.station_sampling_interval = 10

How often the stations are written has no default and must be given, as it must
for the line and plane samplers: either ``erf.station_sampling_interval`` in
steps or ``erf.station_sampling_per`` in seconds.  A sample is not free -- see
the note on cost below -- so a run with a short time step should not be made to
guess at it.

``lat`` and ``long`` are paired positionally, so ``Forests`` above is two
locations, not four; the two lists must have the same number of values.  ``lon``
is accepted as a synonym for ``long``.  A station may instead be placed with
``.x`` and ``.y`` in domain coordinates, which is the only option for a run that
has no latitude/longitude arrays; a station uses one form or the other, never
both.

Heights are given one of two ways, and apply to every location of the station.
``height_agl`` is in meters above the local terrain, which is what a tower
measurement is; ``height_abs`` is in meters in the model's own vertical
coordinate, the one ``geometry.prob_lo`` and ``geometry.prob_hi`` are given in,
which is what an aircraft or a sounding level is.  A station uses one or the
other, never both.  One of them is required if the station requests any 3D
variable; both are ignored by 2D variables, which are surface quantities.

A vertical profile above a site is a station with a long height list, for example
``erf.Site.height_agl = 100 250 500 1000 2000 3000 4000 5000``.  The input parser
puts no limit on the number of heights.  The file then holds one column for each
3D variable at each height, so ``n`` heights and ``m`` 3D variables make ``n * m``
columns per location (plus one for each 2D variable), and a height above the top of
the domain returns the value at the top, as described below.  The cadence is
``erf.station_sampling_interval`` or ``erf.station_sampling_per``.

The local terrain is the elevation of the ground at the station itself, interpolated
bilinearly from the terrain at the nodes around it: the bottom of a terrain-fitted
mesh, or, with ``erf.terrain_type = ImmersedForcing``, the terrain surface the immersed
boundary is built from (the mesh is then flat, and its bottom is not the ground).

The variable names accepted are the names of the 3D plotfile variables
(``erf.plot_vars_1``) and of the built-in 2D diagnostics (``erf.plot2d_vars_1``),
and the values are produced by the same code, so a station column and the
corresponding plotfile component cannot disagree.  A 2D plotfile can also carry
sampled-level fields, named for the field and the level such as ``theta_z100m``;
those are the one thing it can write that a station cannot be asked for, since a
station asks for the 3D variable and a height directly.  A name that is none of
these stops the run and says so, as does a 3D name that this configuration
cannot produce; a 2D diagnostic that is valid but not computed in this run is
written as the missing value it would have in a 2D plotfile (0 or -999 depending
on the diagnostic) rather than being dropped.

A 3D name that this configuration cannot produce -- ``qsnow`` under Kessler
microphysics, for example, since Kessler carries no ice -- can be treated the same
way by setting ``erf.station_allow_unavailable = true``.  Its column is then
kept and written as -999 at every height, the header marks it as not available in
this run, and the run prints a warning, so one station list can be shared by
configurations that carry different fields.  The default is false, which stops
the run: a column that holds no data is easy to overlook in a long series, so it
has to be asked for.  A name that is neither a 3D nor a 2D variable still stops
the run.

Four more names give earth-relative winds, for comparison with towers, which
report them: ``u_east`` and ``v_north`` (m/s), ``wind_speed`` (the horizontal
speed, m/s) and ``wind_dir`` (the meteorological direction the wind comes from,
in degrees clockwise from north; -999 when the wind is calm).  They are 3D
variables, so they need a height like any other.  Each is formed from the
station's interpolated ``x_velocity`` and ``y_velocity``, rotated by the
orientation of the grid at the station, which is read from the run's
latitude/longitude arrays (a WRF or metgrid initialization, or a restart from
one).  Without those arrays the grid is taken to be aligned with east and north,
so ``u_east`` equals ``x_velocity``.  The angle is that of the level-0 cell that
holds the station, and the header gives it for each column.  These are the same
formulas as the 2D sampled-level fields of the same names
(:ref:`sec:Plotfile2DSampledLevels`); a 2D level set writes its own
``missing_value`` (default -999) for a calm ``wind_dir``, the station always -999.
"Calm" means a wind of exactly zero.

Values are interpolated bilinearly in the horizontal and linearly in the
vertical, taken from the finest level that covers the interpolation stencil from
the bottom of the domain up through the requested heights.  Coverage is required
from the bottom because ``height_agl`` is measured from the local terrain, but not
above the heights asked for, so a level that refines only the lower part of the
domain still supplies a station within it.  Within the outer half cell of a
non-periodic boundary there is no second cell to interpolate from, so the
horizontal stencil collapses to the edge cell; below the first cell center and
above the top of the domain the vertical interpolation likewise uses the nearest
value.

.. warning::

   Below the first cell center there is nothing to interpolate, so a height
   there returns the first cell center's value unchanged -- it is not
   extrapolated to the requested height by surface-layer similarity.  In a run
   whose first cell is 100 m deep, ``height_agl = 10.0`` and ``height_agl = 40.0`` both
   report the value 50 m up.  For 2 m and 10 m quantities, ask for the 2D
   diagnostics (``temperature_2m``, ``water_vapor_mixing_ratio_2m``, the 10 m
   winds ``u_10m``, ``v_10m``, ``u_east_10m`` and ``v_north_10m``, and the other
   surface-layer diagnostics), which are computed from the surface-layer
   parameterization; the run warns once if a requested height falls in that
   first half cell.

.. warning::

   Which level supplies a station follows from the grids, so on a run that
   regrids it can change mid-series: a station that the refined region grows to
   cover starts being read from the finer level, at that level's resolution and
   from that level's solution.  The series steps at that point rather than
   changing smoothly, which matters when it is being compared against an
   observed record.  Run with ``erf.v = 1`` to see which level each station was
   resolved to.  A station whose level should not change can be kept on one by
   placing it away from a refinement boundary, or by refining on a fixed box
   rather than on a moving indicator.

Each station is written to ``Output_Stations/<name>.dat``.  The header names
every column, with its units where they are known, the requested position, the
position actually sampled, and the height.  Columns are ordered by location:
for each location, the 2D variables first, then, for each height in the order
requested, the 3D variables in the order requested.  When ``erf.use_datetime``
is set, a UTC timestamp column follows the elapsed-time column.

The series starts at the initial condition, as WRF's tslist output does; a
restart does not repeat that row, since the run that wrote the file before
already has it.

With ``erf.station_sampling_start_time`` (seconds of elapsed time, default 0)
the series starts later: no row is written before that time, the row at the
initial condition included, and the rows after it are those a run without a
start time writes.

Rows are buffered in memory and written out every ``erf.station_buffer_steps``
output steps, whenever a 2D or 3D plotfile or a checkpoint is written, and at the
end of the run.  A run that aborts loses only the rows sampled since the last of
these, so the station series reaches at least as far as the plotfiles do; a
smaller ``erf.station_buffer_steps`` narrows that window further, at the cost of
reopening every station file more often.  A
restart appends to the file the earlier run wrote, so the series is continuous
across a restart; the resumption is marked by a comment line.  Because the
buffer is flushed with every checkpoint, a restart from any checkpoint picks the
series up where that checkpoint left it: rows the earlier run wrote past that
point are dropped, so the series never runs backwards, and the run reports how
many were dropped.  A restart into a file whose header describes a different set
of columns -- a changed ``field``, location or height list -- stops the run
rather than appending columns the header does not describe.

That comparison is of one line, not of the header as a whole.  Each file carries
a ``# format:`` line holding a format tag and a hash of what the columns are: the
variables, their units, the locations as the inputs file asked for them, the
heights, and their order.  A restart recomputes that signature and compares it,
which means rewording the rest of the header does not make an existing series
un-restartable, and neither does a coordinate that the setup resolves to a value
differing in its last digits -- a resolved position is derived from the
latitude/longitude arrays, so it can move with the build without the
configuration having changed.  The check runs at setup, as soon as the columns
are resolved, so a configuration that cannot continue an existing series costs a
setup rather than a run.  When it does fail, the human-readable part of the
header is read to report which column differs.

Station names are used as file names, so they are limited to letters, digits,
``_``, ``-`` and ``.``, must begin with a letter or an underscore, and must be
distinct.

.. note::

   Station output is enabled by naming stations; setting
   ``erf.do_station_sampling = false`` turns it off again without removing the
   stations from the inputs file.  Naming stations without giving
   ``erf.station_sampling_interval`` or ``erf.station_sampling_per`` stops the
   run: there is no default cadence.

.. note::

   A station column costs more than its one value.  Each *sampled* step fills
   the requested 3D and 2D plot variables over the whole of every level that
   hosts a station, in the same way a plotfile does, and interpolates a 2x2
   column out of the result; it also fillpatches the state on every level up to
   the highest one a station is on, and re-derives which level and which cells
   each station is read from, whether or not the grids have moved since the last
   sample.  The cost of a sample therefore scales with the number of ``field``
   names and the size of the levels, not with the number of stations, and asking
   for one velocity component fills all three.  None of it happens on a step
   that is not sampled, so the cadence is the control that matters: ask for the
   variables you will use, and set ``erf.station_sampling_interval`` or
   ``erf.station_sampling_per`` to the rate the series actually needs rather
   than to the time step.  The fill is a diagnostic: it does not change the
   solution, and a run with station output turned on gives the same answer as
   one without.  That is tested rather than asserted -- the
   ``StationSampling_AnswerParity*`` regression tests run a deck with the
   stations off and on and require the plotfiles to be identical bit for bit,
   on a two-level dry case and on a surface-layer case -- with two gaps: no
   test covers a case with Lagrangian microphysics, and none covers a run
   driven by time-dependent lateral boundary data, for which no deck can run
   in CI.
   See :ref:`RegressionTests`.

.. _list-of-parameters-10c:

List of Parameters
------------------

+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| Parameter                          | Definition                                               | Acceptable Values  | Default          |
+====================================+==========================================================+====================+==================+
| **erf.station_names**              | Names of the stations to write                           | List of Strings    | None             |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.do_station_sampling**        | Write station output at all; naming stations turns this  | Boolean            | true if stations |
|                                    | on, setting it false turns it back off                   |                    | are named        |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.<name>.field**               | Variables to write at this station; 3D or 2D plotfile    | List of Strings    | None             |
|                                    | variable names                                           |                    |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.<name>.lat**,                | Locations of this station, paired positionally; not to   | List of Reals,     | None             |
| **erf.<name>.long**                | be combined with ``.x`` / ``.y``                         | degrees            |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.<name>.x**,                  | Locations of this station in domain coordinates, paired  | List of Reals      | None             |
| **erf.<name>.y**                   | positionally; not to be combined with ``.lat`` /         |                    |                  |
|                                    | ``.long``                                                |                    |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.<name>.height_agl**          | Heights above the local terrain at which the 3D          | List of Reals,     | None             |
|                                    | variables are sampled; not to be combined with           | meters             |                  |
|                                    | ``.height_abs``                                          |                    |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.<name>.height_abs**          | Heights in the model's vertical coordinate at which the  | List of Reals,     | None             |
|                                    | 3D variables are sampled; not to be combined with        | meters             |                  |
|                                    | ``.height_agl``                                          |                    |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.station_sampling_interval**  | Output frequency (steps); one of this and                | Integer            | None             |
|                                    | ``station_sampling_per`` is required                     |                    |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.station_sampling_per**       | Output frequency (time); one of this and                 | Real, seconds      | None             |
|                                    | ``station_sampling_interval`` is required                |                    |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.station_sampling_start_time**| Elapsed time before which no row is written, the row at  | Real, seconds      | 0.0              |
|                                    | the initial condition included                           |                    |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.station_buffer_steps**       | Output steps buffered before the files are written       | Integer            | 100              |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.station_output_dir**         | Directory the station files are written to               | String             | Output_Stations  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.station_allow_unavailable**  | Write a 3D variable this configuration cannot produce as | Boolean            | false            |
|                                    | -999 instead of stopping the run                         |                    |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+

.. note::

   Latitude and longitude need a run that has them: an initialization from a WRF
   or metgrid file, or a restart from one.  Both paths store mass-point values --
   ``XLAT`` and ``XLONG`` from ``wrfinput``, ``XLAT_M`` and ``XLONG_M`` from
   ``met_em`` -- so the station sampler uses them directly and a station lands on
   the cell its coordinates name.


.. _inputs-advection-schemes:

Advection Schemes
=================

.. _list-of-parameters-11:

List of Parameters
------------------

+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| Parameter                         | Definition                                               | Acceptable Values  | Default          |
+===================================+==========================================================+====================+==================+
| **erf.dycore_horiz_adv_type**     | Horizontal advection type for dycore vars                | see below          | Upwind_3rd       |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.dycore_vert_adv_type**      | Vertical advection type for dycore vars                  | see below          | Upwind_3rd       |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.dryscal_horiz_adv_type**    | Horizontal advection type for dry scalars                | see below          | Upwind_3rd       |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.dryscal_vert_adv_type**     | Vertical advection type for dry scalars                  | see below          | Upwind_3rd       |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.moistscal_horiz_adv_type**  | Horizontal advection type for moist scalars              | see below          | WENO3            |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.moistscal_vert_adv_type**   | Vertical advection type for moist scalars                | see below          | WENO3            |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.use_efficient_advection**   | Use efficient advection scheme for scalars               | Boolean            | false            |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.dycore_horiz_upw_frac**     | fraction of the upwind stencil blended into the          | Real in [0,1]      | 1.0              |
|                                   | horizontal advection of the dycore variables; 1 is fully |                    |                  |
|                                   | upwind-biased and 0 is fully centered                    |                    |                  |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.dycore_vert_upw_frac**      | as above, for the vertical advection of the dycore       | Real in [0,1]      | 1.0              |
|                                   | variables                                                |                    |                  |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.dryscal_horiz_upw_frac**    | as above, for the horizontal advection of dry scalars    | Real in [0,1]      | 1.0              |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.dryscal_vert_upw_frac**     | as above, for the vertical advection of dry scalars      | Real in [0,1]      | 1.0              |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.moistscal_horiz_upw_frac**  | as above, for the horizontal advection of moist scalars  | Real in [0,1]      | 1.0              |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.moistscal_vert_upw_frac**   | as above, for the vertical advection of moist scalars    | Real in [0,1]      | 1.0              |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.zero_xflux_faces**          | list of (i,j,k) x-faces across which the advective flux  | List of 3-integer  | none             |
|                                   | is forced to zero; at an Anelastic level these select    | triples            |                  |
|                                   | the thin-body projection. Not supported with             |                    |                  |
|                                   | PseudoIncompressible (ERF stops)                         |                    |                  |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.zero_yflux_faces**          | list of (i,j,k) y-faces across which the advective flux  | List of 3-integer  | none             |
|                                   | is forced to zero; at an Anelastic level these select    | triples            |                  |
|                                   | the thin-body projection. Not supported with             |                    |                  |
|                                   | PseudoIncompressible (ERF stops)                         |                    |                  |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.zero_zflux_faces**          | list of (i,j,k) z-faces across which the advective flux  | List of 3-integer  | none             |
|                                   | is forced to zero; at an Anelastic level these select    | triples            |                  |
|                                   | the thin-body projection. Not supported with             |                    |                  |
|                                   | PseudoIncompressible (ERF stops)                         |                    |                  |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+

The allowed advection types for the dycore variables are:

* From WRF:
  "Centered_2nd",
  "Upwind_3rd",
  "Centered_4th",
  "Upwind_5th", and
  "Centered_6th"
* Blended schemes:
  "Blended_3rd4th" and
  "Blended_5th6th"
* WENO-JS schemes:
  "WENO3"
  "WENO5", and
  "WENO7"
* WENO-Z schemes:
  "WENOZ3"
  "WENOZ5", and
  "WENOZ7"
* Third-order WENO-MZQ scheme:
  "WENOMZQ3"

In addition to the above advection schemes for dycore variables, dry and moist
scalars also have the option of using "Upwind_3rd_SL" (slope-limited).

To use the blended schemes, ``erf.[vartype]_[horiz|vert]_upw_frac`` for the corresponding
``erf.[vartype]_[horiz|vert]_adv_type`` should be set to a scalar between 0 and 1, where 1 is fully
upwind and 0 is fully central.

Note: if using WENO schemes, the horizontal and vertical advection types must be set to
the same string.

With ``erf.terrain_type = EB`` only "Centered_2nd", "Upwind_3rd", "Centered_4th", "Upwind_5th"
and "Centered_6th" (and the blended schemes built from them) are available, for the dycore and the
dry scalars and, when moisture is on, for the moist scalars; the code aborts at start-up with any
other.  Since the moist scalars default to "WENO3", an EB run with moisture must set
``erf.moistscal_horiz_adv_type`` and ``erf.moistscal_vert_adv_type``.

The efficient advection schemes for dry and moist scalars exploit the substages of the
time advancing RK3 scheme by using lower order schemes in the first two substages and the
solver's choice of scheme in the final stage. Based on CPU-only runtimes on Perlmutter for
the scalar advection routine, the approximate computational savings for the scalar advection
schemes are as follows when using efficient advection option: roughly 30% for Centered_4th
and Centered_6th, 35% for Upwind_5th, roughly 45% for WENO5 and WENOZ5, and roughly 60% for
Upwind_3rd, WENO3, WENOZ3, and WENOMZQ3.


.. _inputs-diffusive-physics:

Diffusive Physics
=================

.. _list-of-parameters-12:

List of Parameters
------------------

+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| Parameter                              | Definition                                               | Acceptable Values  | Default          |
+========================================+==========================================================+====================+==================+
| **erf.alpha_T**                        | Diffusion coeff. for temperature                         | Real               | 0.0              |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.alpha_C**                        | Diffusion coeff. for scalar                              | Real               | 0.0              |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.rho0_trans**                     | Reference density to compute const. rho*Alpha            | Real               | 1.0              |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.les_type**                       | Using an LES model, and if so, which type?               | "None",            | "None"           |
|                                        |                                                          | "Smagorinsky",     |                  |
|                                        |                                                          | "Smagorinsky2D",   |                  |
|                                        |                                                          | "Deardorff"        |                  |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.rans_type**                      | Using a RANS model, and if so, which type?               | "None" or "kEqn"   | "None"           |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.molec_diff_type**                | Using molecular viscosity and diffusivity?               | "None",            | "None"           |
|                                        |                                                          | "Constant", or     |                  |
|                                        |                                                          | "ConstantAlpha"    |                  |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.dynamic_viscosity**              | Viscous coeff. if DNS                                    | Real               | 0.0              |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.Cs**                             | Constant Smagorinsky coeff.                              | Real               | 0.0              |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.smag2d_slope_limiter**           | Smagorinsky2D on a terrain-fitted mesh: divide K_h by    | Boolean            | false            |
|                                        | the slope factor alpha or alpha^2 as WRF's smag2d_km     |                    |                  |
|                                        | does (see below). Per level; a single value applies at   |                    |                  |
|                                        | the Smagorinsky2D levels. Aborts if no level uses        |                    |                  |
|                                        | Smagorinsky2D, if a per-level list turns it on at        |                    |                  |
|                                        | another level, or without a terrain-fitted mesh          |                    |                  |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.smag2d_kh_cap**                  | Smagorinsky2D: cap K_h <= smag2d_kh_cap * Delta_h with   | Real >= 0 [m/s]    | 0                |
|                                        | Delta_h = sqrt(dx dy)/m (WRF: 10 m/s); 0 means no cap.   |                    |                  |
|                                        | Per level, like erf.smag2d_slope_limiter; aborts if      |                    |                  |
|                                        | negative or with EB                                      |                    |                  |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.Ck**                             | Constant Deardorff k coeff.                              | Real               | 0.1              |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.Ce**                             | Constant Deardorff epsilon coeff.                        | Real               | 0.93             |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.Ce_wall**                        | Constant Deardorff epsilon coeff. at the wall; if > 0,   | Real               | 0.0              |
|                                        | then set Ce to this at k=0                               |                    |                  |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.sigma_k**                        | Constant Deardorff coeff. in downgradient diffusion term | Real               | 0.5              |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.theta_ref**                      | Reference potential temperature used to characterize     | Real               | 0.0              |
|                                        | stable stratficiation; constant if > 0, otherwise the    |                    |                  |
|                                        | instantaneous local value is used                        |                    |                  |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.Pr_t**                           | Turbulent Prandtl Number                                 | Real               | 1/3              |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.Sc_t**                           | Turbulent Schmidt Number                                 | Real               | 1.0              |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.implicit_before_substep**        | if true, the vertical implicit diffusive solve is done   | Boolean            | true             |
|                                        | before the acoustic substepping rather than after.       |                    |                  |
|                                        | Forced to true if any level has no acoustic substepping  |                    |                  |
|                                        | (``timestepping_type`` other than RK3_ImplicitSubstep)   |                    |                  |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.thermal_stratification**         | which potential temperature the subgrid model uses to    | theta, thetav,     | theta (LES),     |
|                                        | quantify thermal stratification (per-level). Applies to  | thetal             | thetav (PBL)     |
|                                        | both the LES closures and the PBL schemes. When it is    |                    |                  |
|                                        | not set, the LES closures use theta and the PBL schemes  |                    |                  |
|                                        | use thetav, which is what each has always used.          |                    |                  |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.mix_isotropic**                  | use an isotropic mixing length (per-level);              | Boolean            | true             |
|                                        | automatically turned off for 2-D Smagorinsky             |                    |                  |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.use_Ri_correction**              | apply the Richardson-number correction to the            | Boolean            | true             |
|                                        | Smagorinsky coefficient (per-level)                      |                    |                  |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.Ri_crit**                        | critical Richardson number used by that correction       | Real               | 0.25             |
|                                        | (per-level)                                              |                    |                  |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.Cmu0**                           | k-equation RANS closure constant (per-level); with       | Real > 0           | 0.5562           |
|                                        | erf.Rt_min it must satisfy erf.Rt_min > -erf.Cmu0/0.108  |                    |                  |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.Cb**                             | k-equation buoyancy constant (per-level)                 | Real               | 0.35             |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.Rt_crit**                        | critical turbulent Richardson number for the k-equation  | Real <= 0          | -1.0             |
|                                        | closure (per-level)                                      |                    |                  |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.Rt_min**                         | minimum turbulent Richardson number for the k-equation   | Real in            | -3.0             |
|                                        | closure (per-level); must lie above the pole of          | (max(-3.5986889,   |                  |
|                                        | :math:`c_\mu` at -3.59869 and above -erf.Cmu0/0.108;     | -erf.Cmu0/0.108),  |                  |
|                                        | values below about -3.5 give a very large :math:`c_\mu`  | erf.Rt_crit)       |                  |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.max_geom_lscale**                | upper bound [m] on the geometric mixing length           | Real > 0           | 30.0             |
|                                        | (per-level)                                              |                    |                  |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.dirichlet_k**                    | k-equation RANS under a surface layer: set the turbulent | Boolean            | false            |
|                                        | kinetic energy of the first cell above the wall from u*  |                    |                  |
|                                        | and t* (Axell & Liungman 2001, Eq. 16) and hold it       |                    |                  |
|                                        | through the step (per-level)                             |                    |                  |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.tke_floor**                      | runtime floor on the turbulent kinetic energy [m^2/s^2]  | Real >= 0          | 0 (machine       |
|                                        | in the k-equation update and the RANS closure; distinct  |                    | epsilon on rho k)|
|                                        | from ``erf.tke_min``, the initial value (per-level)      |                    |                  |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.implicit_tke_dissipation**       | Deardorff or k-equation RANS: treat the TKE dissipation  | Boolean            | false            |
|                                        | implicitly, eps = (C k_old^1/2 / L) k_new folded into    |                    |                  |
|                                        | the update, which removes the dissipation time-step      |                    |                  |
|                                        | limit near the wall (per-level)                          |                    |                  |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.rans_consistent_diffusivities**  | k-equation RANS: horizontal heat, scalar and moisture    | Boolean            | false            |
|                                        | diffusivities follow the scalar stability function       |                    |                  |
|                                        | (Axell & Liungman Eq. 32) like the vertical heat         |                    |                  |
|                                        | diffusivity, instead of Pr_t and Sc_t times the eddy     |                    |                  |
|                                        | viscosity (per-level)                                    |                    |                  |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.rans_lscale_from_pblh**          | k-equation RANS: cap the geometric length at kappa times | Boolean            | false            |
|                                        | 0.1 times the diagnosed PBL height (needs                |                    |                  |
|                                        | ``erf.most.pblh_calc = MYNN25``), clamped to             |                    |                  |
|                                        | [``erf.rans_lscale_min``, ``erf.max_geom_lscale``]       |                    |                  |
|                                        | (per-level)                                              |                    |                  |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.rans_lscale_min**                | lower bound [m] of the PBL-height cap above (per-level)  | Real > 0           | 1.0              |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.rans_realizability**             | k-equation RANS: cap the eddy viscosity at C_r k / S,    | 0, or Real in      | 0 (off)          |
|                                        | S the strain-rate magnitude, and every eddy diffusivity  | [0.01, 10]         |                  |
|                                        | by the same factor (SST limiter form); needs             |                    |                  |
|                                        | ``erf.rans_type = kEqn`` and ``erf.pbl_type = None``;    |                    |                  |
|                                        | C_r = Cmu0^2 = 0.309 (default Cmu0) is the neutral       |                    |                  |
|                                        | equilibrium value, which leaves a neutral constant-      |                    |                  |
|                                        | stress layer unchanged and limits the viscosity where    |                    |                  |
|                                        | production exceeds dissipation, as behind a steep crest; |                    |                  |
|                                        | one value for the hierarchy (a single entry, or a list   |                    |                  |
|                                        | whose entries are all equal) is reset to 0 on levels     |                    |                  |
|                                        | without the k-eqn closure; a list with different entries |                    |                  |
|                                        | that switches it on at such a level stops the run        |                    |                  |
|                                        | (per-level)                                              |                    |                  |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.rans_long_tail_length**          | k-equation RANS: long-tail stable mixing, the asymptotic | 0, or Real > 0     | 0 (off)          |
|                                        | mixing length lambda [m]. In stable cells nu_t and nu_t' | (finite)           |                  |
|                                        | are raised to at least K_m = l^2 S f_m(Ri) and K_h = l^2 |                    |                  |
|                                        | S f_h(Ri) of the ECMWF long-tail functions (Beljaars and |                    |                  |
|                                        | Viterbo 1998), 1/l = 1/(kappa z) + 1/lambda, Ri =        |                    |                  |
|                                        | N^2/S^2, f_m = 1/(1 + 10 Ri/sqrt(1 + Ri)), f_h = 1/(1 +  |                    |                  |
|                                        | 10 Ri sqrt(1 + Ri)), z the wall distance; unlike the     |                    |                  |
|                                        | closure they do not vanish where k does. Needs           |                    |                  |
|                                        | erf.rans_type = kEqn, erf.pbl_type = None and            |                    |                  |
|                                        | erf.rans_consistent_diffusivities = true; one value      |                    |                  |
|                                        | for the hierarchy is reset to 0 on levels without the    |                    |                  |
|                                        | k-eqn closure, a list with different entries that        |                    |                  |
|                                        | switches it on at such a level stops the run (per-level) |                    |                  |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.rans_shear_stencil**             | k-equation RANS: vertical gradients of u and v in the    | ``central`` or     | ``central``      |
|                                        | strain invariant of the shear production of k and of the | ``log_law``        |                  |
|                                        | realizability cap. ``central`` (default) averages the    |                    |                  |
|                                        | strains of the faces below and above the cell;           |                    |                  |
|                                        | ``log_law`` uses (u_k+1 - u_k-1) / [(d_k + z0) ln((d_k+1 |                    |                  |
|                                        | + z0) / (d_k-1 + z0))] in the cells above the wall cell  |                    |                  |
|                                        | and below the top cell (d wall distance, z0 roughness    |                    |                  |
|                                        | length of the surface layer, ``erf.most.z0`` unless a    |                    |                  |
|                                        | roughness file or model sets it). The form is exact for  |                    |                  |
|                                        | a logarithmic profile over flat ground and less accurate |                    |                  |
|                                        | than ``central`` for a profile that is linear in height. |                    |                  |
|                                        | A cell whose d_k-1 + z0 would not be positive keeps the  |                    |                  |
|                                        | ``central`` value. ``log_law`` needs ``erf.rans_type =   |                    |                  |
|                                        | kEqn`` and ``zlo.type = surface_layer`` and stops the    |                    |                  |
|                                        | run with EB or immersed-forcing terrain or buildings,    |                    |                  |
|                                        | thin immersed bodies or ``erf.terrain_type =             |                    |                  |
|                                        | MovingFittedMesh``; a single value is reset to           |                    |                  |
|                                        | ``central`` on levels without the k-eqn closure, a       |                    |                  |
|                                        | per-level list that names such a level stops the run     |                    |                  |
|                                        | (per-level)                                              |                    |                  |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.rans_moist_buoyancy**            | k-equation RANS with a moisture model that carries water | Boolean            | false            |
|                                        | vapor: TKE buoyancy production from the virtual          |                    |                  |
|                                        | potential temperature flux, g/theta_v0 [(1 + epsv qv)    |                    |                  |
|                                        | <w'theta'> + epsv theta <w'qv'>] (water vapor only, no   |                    |                  |
|                                        | cloud-water or saturated form; theta_v0 is               |                    |                  |
|                                        | ``erf.theta_ref`` or the local theta_v); false keeps the |                    |                  |
|                                        | dry g/theta_0 <w'theta'>; one value for the hierarchy is |                    |                  |
|                                        | reset to false on levels without the k-eqn closure, a    |                    |                  |
|                                        | per-level list that switches it on at such a level stops |                    |                  |
|                                        | the run (per-level)                                      |                    |                  |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.wall_dist_type**                 | wall distance for RANS on a terrain-fitted mesh:         | "poisson",         | "poisson"        |
|                                        | Tucker (2003) Poisson distance, or the height above the  | "terrain_height"   |                  |
|                                        | local surface projected on its normal (no linear solve)  |                    |                  |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+

.. The 6th-order numerical diffusion is currently deactivated; restore this row when it is re-enabled.

   | **erf.num_diff_coeff**                 | coefficient of the sixth-order numerical diffusion; 0    | Real in [0,1]      | 0.0              |
   |                                        | turns it off                                             |                    |                  |
   +----------------------------------------+----------------------------------------------------------+--------------------+------------------+

Note: in the equations for the evolution of momentum, potential temperature and advected scalars, the
diffusion coefficients are written as :math:`\mu`, :math:`\rho \alpha_T` and :math:`\rho \alpha_C`, respectively.

If we set ``erf.molec_diff_type`` to ``Constant``, then

- ``erf.dynamic_viscosity`` is used as the value of :math:`\mu` in the momentum equation, and

- ``erf.alpha_T`` is multiplied by ``erf.rho0_trans`` to form the coefficient for potential temperature, and

- ``erf.alpha_C`` is multiplied by ``erf.rho0_trans`` to form the coefficient for an advected scalar.

If we set ``erf.molec_diff_type`` to ``ConstantAlpha``, then

- the dynamic viscosity in the momentum equation is assumed to have the form :math:`\mu = \rho \alpha_M`
  where :math:`\alpha_M` is a momentum diffusivity constant with units of kinematic viscosity, calculated as
  ``erf.dynamic_viscosity`` divided by ``erf.rho0_trans``;
  this diffusivity is multiplied by the instantaneous local density :math:`\rho` to form the coefficient in the momentum equation; and

- ``erf.alpha_T`` is multiplied by the instantaneous local density :math:`\rho` to form the coefficient for potential temperature, and

- ``erf.alpha_C`` is multiplied by the instantaneous local density :math:`\rho` to form the coefficient for an advected scalar.

With either type, the coefficient formed from ``erf.alpha_C`` also applies to every moisture species of the
microphysics model, number concentrations included, but not to non-moist species a model appends after them.

Parameters for LES can either be set with one value that applies across all levels, or set with a number of values
equal to the number of levels, allowing unique values of the parameter to be set for each level.

On a terrain-fitted mesh the momentum flux through a terrain-following (:math:`\zeta`) face combines
the vertical stress, which takes the vertical eddy viscosity (``Kmv``), with the horizontal stresses
projected onto the face, which take the horizontal eddy viscosity (``Kmh``); see
:ref:`terrain-momentum-stresses`. Answers therefore depend on both whenever they differ: with
``erf.les_type = Smagorinsky2D``, with ``erf.mix_isotropic = false``, and with a PBL scheme. No PBL
scheme sets ``Kmh``, so with a PBL scheme and no LES closure the projected horizontal stresses
carry only the molecular viscosity.

.. _inputs-smag2d-wrf-limits:

Smagorinsky2D limits on terrain-fitted meshes
---------------------------------------------

With ``erf.les_type = Smagorinsky2D`` the horizontal eddy viscosity is
:math:`K_h = C_s^2 \Delta_h^2 |D_h|`, with :math:`\Delta_h = \sqrt{\Delta x \Delta y}/m` and the
horizontal deformation :math:`|D_h| = \sqrt{(u_x - v_y)^2 + (u_y + v_x)^2}`.  On a terrain-fitted mesh
the horizontal stresses along the coordinate surfaces carry a metric term of size
:math:`K_h h^2 \partial^2/\partial z^2`, where :math:`h` is the coordinate slope.  It is explicit
(unless ``erf.implicit_terrain_metric`` = true, which solves its compact form implicitly while
keeping :math:`K_h`; see :ref:`terrain-momentum-stresses`), and where the terrain drops by several
cell thicknesses across one cell it is much stiffer than the horizontal diffusion itself.  Two
opt-in limits taken from WRF's ``smag2d_km`` (``dyn_em/module_diffusion_em.F``, ``km_opt = 4``)
bound it instead:

- ``erf.smag2d_kh_cap`` = :math:`c` caps :math:`K_h \le c \Delta_h` (WRF uses :math:`c` = 10 m/s,
  always on there);

- ``erf.smag2d_slope_limiter`` = true divides :math:`K_h` by the slope factor of the cell,

  .. math::

     \alpha = \max\left(\frac{\sqrt{\delta_x^2 + \delta_y^2}}{\Delta z}, 1\right), \qquad
     K_h \leftarrow \begin{cases} K_h/\alpha^2 & |D_h| > \max(10/\Delta_h, 10^{-3}) \\
                                   K_h/\alpha   & \text{otherwise,} \end{cases}

  where :math:`\delta_x` and :math:`\delta_y` are the terrain drops across the cell (the mean of the
  absolute height differences on its four cell edges in that direction) and :math:`\Delta z` is the
  cell thickness, so that :math:`\alpha = h \Delta x/\Delta z`.  This is WRF's ``diff_opt = 2``
  limiter ("JB August 2014"), applied after the cap, as there.

The scalar diffusivities are formed from the limited :math:`K_h` (:math:`K_\theta = K_h/Pr_t`), as WRF
recomputes ``xkhh``.  ERF's :math:`|D_h|` has the same definition as WRF's ``sqrt(def2)``.  ERF differs
from WRF in these details:

- the vertical viscosity :math:`K_v` (from the PBL scheme, or without one :math:`C_s^2 \Delta z^2 |D_h|`
  times the Richardson-number factor) is not limited.  WRF sets ``xkmv = xkmh`` after limiting and uses it for the horizontal diffusion of
  w; ERF has no such coefficient (its stresses on w use :math:`K_v`, while the projected horizontal
  stresses of u and v use the limited :math:`K_h`), so on steep slopes the momentum diffusion
  keeps its :math:`K_v` part;
- the terrain heights are nodal, so the drops are taken on the cell edges rather than from
  :math:`z_x` at the cell faces, and :math:`\alpha` carries no map factor (WRF multiplies the drop by
  :math:`1/m_x`), so that it is exactly :math:`h \Delta x/\Delta z` with physical spacings; the two
  agree where the map factor is 1;
- :math:`\Delta_h` uses ERF's map factors at the cell's low x- and y-faces (as ERF's Smagorinsky
  closure always has), WRF's ``mlen_h`` the mass-point factors;
- WRF sets the slopes to zero on specified, open and nested lateral boundaries and skips their
  outermost columns; ERF limits every cell;
- WRF uses :math:`K_h/Pr` for every scalar; ERF forms the moisture and advected-scalar
  diffusivities with ``erf.Sc_t`` (default 1) instead, as it always has.

The strain part of the momentum stresses on terrain-fitted meshes (:ref:`terrain-momentum-stresses`)
dissipates energy for any :math:`K_h` and :math:`K_v` on a uniform slope with uniform vertical
spacing. Where the slope varies, energy can grow transiently when :math:`K_h \gg K_v`; in the cases
analyzed there (without the expansion-rate term) no mode grew. So the limits are not needed for
that operator: they bound the stiffness of the explicit metric term and match WRF's mixing on
slopes.

Both limits change the physics: they reduce the horizontal mixing on slopes (by :math:`\alpha^2`, up to
two orders of magnitude on a 3 km grid with 50 m cells over steep terrain) and wherever the cap binds.
They are off by default, and existing inputs give identical answers.  They are implemented for
Smagorinsky2D only, as in WRF; the anisotropic Smagorinsky and Deardorff closures
(``erf.mix_isotropic = false``) are not limited.  A single value of either input applies at the
levels that use Smagorinsky2D; the code aborts if no level does, or if a per-level list turns a limit
on at a level that does not.  See also ``erf.diffusive_dt_check`` in the time-step section, which reports the
explicit diffusive limit these terms impose.

.. _inputs-pbl-scheme:

PBL Scheme
==========

.. _list-of-parameters-13:

List of Parameters
------------------

+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| Parameter                                | Definition                                               | Acceptable Values  | Default          |
+==========================================+==========================================================+====================+==================+
| **erf.pbl_type**                         | Name of PBL Scheme to be used                            | "None", "MYNN25",  | "None"           |
|                                          |                                                          | "MYNNEDMF", "MYJ", |                  |
|                                          |                                                          | "YSU", "MRF",      |                  |
|                                          |                                                          | "NATIVE_SHOC";     |                  |
|                                          |                                                          | "SHOC" selects     |                  |
|                                          |                                                          | "NATIVE_SHOC" with |                  |
|                                          |                                                          | a warning;         |                  |
|                                          |                                                          | "EAMXX_SHOC" is no |                  |
|                                          |                                                          | longer accepted;   |                  |
|                                          |                                                          | legacy "YSUNew" is |                  |
|                                          |                                                          | deprecated and     |                  |
|                                          |                                                          | maps to "YSU"      |                  |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.tke_min**                          | Minimum initial TKE used when a prognostic-TKE closure   | Real               | 1.e-6            |
|                                          | is active                                                |                    |                  |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.pbl_mynn_A1**                      | MYNN Constant A1                                         | Real               | 1.18             |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.pbl_mynn_A2**                      | MYNN Constant A2                                         | Real               | 0.665            |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.pbl_mynn_B1**                      | MYNN Constant B1                                         | Real               | 24.0             |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.pbl_mynn_B2**                      | MYNN Constant B2                                         | Real               | 15.0             |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.pbl_mynn_C1**                      | MYNN Constant C1                                         | Real               | 0.137            |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.pbl_mynn_C2**                      | MYNN Constant C2                                         | Real               | 0.75             |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.pbl_mynn_C3**                      | MYNN Constant C3                                         | Real               | 0.352            |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.pbl_mynn_C4**                      | MYNN Constant C4                                         | Real               | 0.0              |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.pbl_mynn_C5**                      | MYNN Constant C5                                         | Real               | 0.2              |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.pbl_mynn_SQfactor**                | MYNN ratio of stability functions SQ / SM                | Real               | 3.0              |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.pbl_mynn_config**                  | Which MYNN variant to use.  NN09 sets Lt_alpha = 0.23    | NN09, Chen2021     | NN09             |
|                                          | and forms the master length scale as a 1/l sum;          |                    |                  |
|                                          | Chen2021 sets Lt_alpha = 0.10 and uses a 1/l^2 sum.      |                    |                  |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.pbl_mynn_Lt_alpha**                | Coefficient on the ABL-depth length scale,               | Real               | from             |
|                                          | l_T = Lt_alpha <zq>/<q> (NN09 Eqn. 54).  Defaults from   |                    | pbl_mynn_config  |
|                                          | pbl_mynn_config and may be overridden on its own.        |                    |                  |
|                                          | Mellor-Yamada 1982 uses 0.1.                             |                    |                  |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.pbl_mynn_surface_lm**              | Use the surface-layer length scale l_S alone as the      | Boolean            | false            |
|                                          | master length scale in the first cell (MYNN25 only),     |                    |                  |
|                                          | matching the surface-layer shear its TKE production is   |                    |                  |
|                                          | built from, instead of the 1/l sum with l_T and l_B.     |                    |                  |
|                                          | The first-cell TKE then approaches B1^(2/3) u*^2 / 2.    |                    |                  |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.pbl_ysu_land_Ribcr**               | Over land critical Richardson number for YSU PBL Scheme  | Real               | 0.25             |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.pbl_ysu_coriolis_freq**            | Coriolis frq. used for YSU PBL Scheme (1e-4 in WRF)      | Real               | 1.0e-4           |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.pbl_ysu_use_consistent_coriolis**  | Ignore above param and use the value from ERF coriolis   | Boolean            | false            |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.enable_ysu_countergradient**       | YSU only: apply nonlocal countergradient fluxes to       | Boolean            | true             |
|                                          | heat and momentum (HGAMT, HGAMU, HGAMV) in explicit      |                    |                  |
|                                          | vertical diffusion and HGAMT, HGAMQ in VPERT for PBL     |                    |                  |
|                                          | height diagnosis (moisture diffusion carries no          |                    |                  |
|                                          | -HGAMQ/h term, as in WRF module_bl_ysu.F); false gives   |                    |                  |
|                                          | strict local mixing (not supported with                  |                    |                  |
|                                          | ``erf.terrain_type = EB``)                               |                    |                  |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.enable_ysu_entrainment**           | YSU only: add the entrainment diffusivity at the         | Boolean            | true             |
|                                          | first cell above the PBL top (HND06 A9-A13)              |                    |                  |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.enable_ysu_cloud_pblh**            | YSU only, with a moisture model: raise the PBL-top cell  | Boolean            | true             |
|                                          | index by one where the cloud water plus cloud ice in the |                    |                  |
|                                          | PBL-top cell exceeds ``erf.ysu_qcloud_threshold``. The   |                    |                  |
|                                          | PBL height in meters does not change. Applies whether    |                    |                  |
|                                          | or not ``erf.enable_ysu_entrainment`` is set             |                    |                  |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.ysu_qcloud_threshold**             | YSU only: cloud water plus cloud ice [kg/kg] above which | Real               | 1.0e-4           |
|                                          | a cell counts as cloudy, for                             |                    |                  |
|                                          | ``erf.enable_ysu_cloud_pblh`` and for the cloud-top      |                    |                  |
|                                          | search of ``erf.enable_ysu_topdown``; must not be        |                    |                  |
|                                          | negative                                                 |                    |                  |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.ysu_moistvars**                    | YSU only: give moisture its own diffusivity, from the    | Boolean            | false            |
|                                          | moisture Prandtl number, and add the entrainment term to |                    |                  |
|                                          | it; false uses the heat diffusivity for moisture         |                    |                  |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.enable_ysu_rad_tend_limiter**      | YSU only: replace a non-finite radiative tendency at     | Boolean            | false            |
|                                          | cloud top by zero and bound it before the top-down       |                    |                  |
|                                          | mixing velocity is formed from it                        |                    |                  |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.ysu_rad_tend_limiter_magnitude**   | Bound on that tendency [K/s]; must be positive           | Real               | 1.0              |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.enable_ysu_shinhong**              | YSU only: apply Shin and Hong (2015) scale-aware         | Boolean            | false            |
|                                          | gray-zone partitioning (pthnl/pq/pu on nonlocal          |                    |                  |
|                                          | transport and pthl/pq/pu on unstable/neutral local       |                    |                  |
|                                          | PBL K-profiles; mutually exclusive with                  |                    |                  |
|                                          | ``erf.pbl_blend_length > 0``)                            |                    |                  |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.enable_ysu_shinhong_entrainment**  | YSU only, with ``erf.enable_ysu_shinhong``: also scale   | Boolean            | true             |
|                                          | PBL-top entrainment diffusivity for momentum, heat and   |                    |                  |
|                                          | moisture by pu, pthnl and pq                             |                    |                  |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.pbl_blend_length**                 | MRF and YSU only: Boutle et al. (2014) gray-zone         | Real >= 0          | 0.0              |
|                                          | blending length scale [m] for vertical scalar            |                    |                  |
|                                          | diffusivity; 0 disables blending (mutually exclusive     |                    |                  |
|                                          | with ``erf.enable_ysu_shinhong`` on YSU)                 |                    |                  |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.pbl_blend_c_max**                  | MRF and YSU only: power-law ceiling coefficient          | Real > 0           | 0.1              |
|                                          | [m^(2/3)/s] for ``erf.pbl_blend_length > 0``             |                    |                  |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.pbl_mrf_coriolis_freq**            | Coriolis frq. used for MRF PBL Scheme                    | Real               | 1.0e-4           |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.pbl_mrf_Ribcr**                    | Over land critical Richardson number for MRF PBL Scheme  | Real               | 0.5              |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.pbl_ib_aware**                     | MRF and YSU only: treat the first fluid cell above an    | Boolean            | false            |
|                                          | immersed solid column (buildings or terrain by immersed  |                    |                  |
|                                          | forcing) as that column's surface: heights, the bulk     |                    |                  |
|                                          | Richardson depth and the K profile measured from it,     |                    |                  |
|                                          | zero diffusivity inside the solid, a neutral log law at  |                    |                  |
|                                          | the top for the surface scales; identical without        |                    |                  |
|                                          | immersed cells; not with terrain-fitted coordinates (the |                    |                  |
|                                          | stored PBL height stays the absolute height; the PBL     |                    |                  |
|                                          | height smoothing runs on it and keeps every column at or |                    |                  |
|                                          | above its own floor)                                     |                    |                  |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.pbl_ib_z0**                        | roughness length [m] of that log law                     | Real > 0           | 0.01             |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.pbl_mrf_const_b**                  | Coefficient for the countergradient term                 | Real               | 7.8              |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.pbl_mrf_sf**                       | ratio of surface layer height to boundary layer height   | Real               | 0.1              |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.enable_mrf_countergradient**       | Enable nonlocal countergradient heat and moisture fluxes | Boolean            | false            |
|                                          | (HGAMT, HGAMQ) in explicit vertical diffusion for MRF    |                    |                  |
|                                          | PBL scheme (not supported with                           |                    |                  |
|                                          | ``erf.terrain_type = EB``)                               |                    |                  |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.pbl_mrf_highres_bounds**           | Enable alternative high-resolution grid-dependent        | Boolean            | false            |
|                                          | diffusivity bounds                                       |                    |                  |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.pbl_mrf_Sc_t**                     | MRF only: turbulent Schmidt number of the passive        | Real >= 0          | 0                |
|                                          | scalars. Their vertical diffusivity is the heat one      |                    |                  |
|                                          | times erf.Pr_t / Sc_t; 0 leaves it equal to the heat     |                    |                  |
|                                          | one. The same for every passive scalar (base, dust,      |                    |                  |
|                                          | smoke); see erf-model/ERF#5080                           |                    |                  |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.enable_mrf_unbounded_vpert**       | Enable physically superior unbounded VPERT in MRF PBL    | Boolean            | false            |
|                                          | scheme                                                   |                    |                  |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.enable_mrf_cloud_adjustment**      | MRF only: adjust the stability functions in cells whose  | Boolean            | false            |
|                                          | cloud water plus ice exceeds 1e-4 kg/kg (less stable     |                    |                  |
|                                          | damping, a smaller unstable correction)                  |                    |                  |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.pbl_mrf_use_zero_ri_extent**       | MRF only: extend the K profile to the PBL height         | Boolean            | false            |
|                                          | diagnosed with Ribcr = 0, a taller mixing region; false  |                    |                  |
|                                          | uses the Ribcr = 0.5 corrected height, as WRF does       |                    |                  |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.pbl_mrf_fire_thermal_excess**      | MRF with the fire coupling only: raise the convective    | Boolean            | false            |
|                                          | velocity scale w* of burning columns with the lagged     |                    |                  |
|                                          | fire heat flux; needs erf.fire.coupling_type = lagged    |                    |                  |
|                                          | or synchronous                                           |                    |                  |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.mrf_fire_q_threshold**             | Fire heat flux [W/m2] above which a column counts as     | Real >= 0          | 50               |
|                                          | burning for that boost                                   |                    |                  |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.advect_tke**                       | advect the turbulent kinetic energy (per-level); read    | Boolean            | true             |
|                                          | only when the PBL scheme carries TKE                     |                    |                  |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.init_tke_from_ustar**              | initialize the turbulent kinetic energy from the         | Boolean            | false            |
|                                          | friction velocity (per-level); read only when a          |                    |                  |
|                                          | TKE-carrying closure is active                           |                    |                  |
+------------------------------------------+----------------------------------------------------------+--------------------+------------------+

.. The 6th-order numerical diffusion is currently deactivated; restore this row when it is re-enabled.

   | **erf.diffuse_tke_3D**                   | apply three-dimensional numerical diffusion to the       | Boolean            | true             |
   |                                          | turbulent kinetic energy (per-level); has an effect only |                    |                  |
   |                                          | when numerical diffusion is on (erf.num_diff_coeff > 0)  |                    |                  |
   +------------------------------------------+----------------------------------------------------------+--------------------+------------------+

Note that the PBL schemes must be used in conjunction with a MOST boundary condition
at the surface (Zlo) boundary.

If the PBL scheme is activated, it determines the turbulent diffusivity in the vertical
direction. If an LES model is also specified, it determines only the horizontal turbulent
diffusivity.

ERF uses prognostic TKE for Deardorff LES, k-equation RANS, MYJ, MYNN2.5,
MYNN-EDMF, and SHOC. When one of these closures is active, ERF initializes
TKE at startup to ``erf.tke_min`` (default ``1.e-6 m^2/s^2``) before any
optional problem-specific TKE perturbations or surface-layer-based TKE
initialization are applied.

Parameters for PBL schemes can either be set with one value that applies across all levels, or set with a number of values
equal to the number of levels, allowing unique values of the parameter to be set for each level.

.. _inputs-forest-canopy:

Forest Canopy
=============

Forest drag can be configured either with the existing discrete-patch text file
or with gridded NetCDF fields. The two modes are mutually exclusive. A complete
file configuration enables forest drag automatically; if ``erf.do_forest_drag``
is specified explicitly, its value must agree with the presence or absence of
that configuration. See :ref:`sec:Forest` for the LAD profiles and the scoped
fixed-leaf-temperature exchange equations.

The gridded mode requires NetCDF support and both ``forest_lai_file`` and
``forest_height_file``. Supply exactly one of ``forest_cd_file`` and the
constant ``forest_cd``. The LAI, height, and optional drag-coefficient files
must share the same horizontal grid. ERF reads variables named ``LAI``,
``height``, and ``cd``; each may be two-dimensional or have a leading time
dimension, in which case the first time record is used. Coordinates must be
projected Cartesian ``x``/``y``; raw ``lon``/``lat`` coordinates are rejected
because ERF does not silently reinterpret degrees as meters. Each horizontal direction must contain
at least two finite, strictly increasing, uniformly spaced coordinates. All
forest fields must match the LAI dimensions, spacing, and horizontal origin;
ERF rejects misregistered fields before interpolation. A coordinate pair is
required; ERF does not assume a unit-spacing grid when metadata is absent.

.. list-table:: Forest canopy parameters
   :header-rows: 1
   :widths: 28 45 17 12

   * - Parameter
     - Definition
     - Acceptable values
     - Default
   * - **erf.do_forest_drag**
     - Optional consistency switch for forest drag
     - Boolean
     - false
   * - **erf.forest_file**
     - Discrete-patch canopy text file
     - String
     - None
   * - **erf.forest_lai_file**
     - Gridded NetCDF file containing ``LAI``
     - String
     - None
   * - **erf.forest_height_file**
     - Gridded NetCDF file containing canopy ``height`` [m]
     - String
     - None
   * - **erf.forest_cd_file**
     - Gridded NetCDF file containing ``cd``
     - String
     - None
   * - **erf.forest_cd**
     - Spatially constant drag coefficient; mutually exclusive with ``forest_cd_file``
     - Real
     - None
   * - **erf.forest_tree_type**
     - Vertical LAD profile: uniform or Lalic--Mihailovic
     - 1 or 2
     - 1
   * - **erf.forest_laimax**
     - Fraction of canopy height at maximum LAD for tree type 2; must satisfy ``0 <= laimax < 1``
     - Real
     - 0.8
   * - **erf.forest_substep**
     - Apply the forest canopy source terms during the acoustic substeps only; ignored on a
       level that takes no acoustic substeps, which applies them in the slow update
     - Boolean
     - false
   * - **erf.forest_biophysics**
     - Master switch for the scoped canopy exchange path
     - Boolean
     - false
   * - **erf.forest_biophysics_heat**
     - Apply fixed-leaf-temperature sensible and latent exchange
     - Boolean
     - false
   * - **erf.forest_leaf_theta_fixed**
     - Prescribed leaf potential temperature [K]; required and positive when heat exchange is enabled
     - Real [K]
     - None
   * - **erf.forest_canopy_tke**
     - Add the canopy wake production, short-circuit dissipation and length scale cap to the k-eqn RANS model; needs a forest and ``erf.rans_type = kEqn`` on every level, and at least one of the three coefficients below nonzero; with ``erf.forest_canopy_length_alpha`` > 0 it needs ``erf.implicit_tke_dissipation = true`` on every level (see :ref:`sec:Forest`)
     - Boolean
     - false
   * - **erf.forest_canopy_beta_p**
     - Fraction of the drag work that becomes TKE, :math:`\beta_p`; must be in [0, 1]; ignored, with a warning, unless ``erf.forest_canopy_tke = true``
     - Real
     - 1.0
   * - **erf.forest_canopy_beta_d**
     - Short-circuit dissipation coefficient :math:`\beta_d`; must be finite and not negative; ignored, with a warning, unless ``erf.forest_canopy_tke = true``
     - Real
     - 4.0
   * - **erf.forest_canopy_length_alpha**
     - Dimensionless :math:`\alpha` of the length scale cap :math:`L \le \alpha / f` in the canopy, with :math:`f = C_d \, \mathrm{LAD}` [1/m]; must be in [0, 1], 0 disables the cap; ignored, with a warning, unless ``erf.forest_canopy_tke = true``
     - Real
     - 0.04

``erf.forest_biophysics_heat = true`` requires
``erf.forest_biophysics = true`` and a positive
``erf.forest_leaf_theta_fixed``.

For example, a gridded canopy with fixed leaf potential temperature can be
configured as follows:

::

   erf.do_forest_drag          = true
   erf.forest_lai_file         = canopy_lai.nc
   erf.forest_height_file      = canopy_height.nc
   erf.forest_cd               = 0.15
   erf.forest_tree_type        = 2
   erf.forest_laimax           = 0.6
   erf.forest_biophysics       = true
   erf.forest_biophysics_heat  = true
   erf.forest_leaf_theta_fixed = 301.0

.. _inputs-forcing-terms:

Forcing Terms
=============

.. _sec:ABLDriverInputs:

ABL Driver and Geostrophic Forcing
----------------------------------

+-----------------------------+----------------------------------------------------------+--------------------+------------------+
| Parameter                   | Definition                                               | Acceptable Values  | Default          |
+=============================+==========================================================+====================+==================+
| **erf.abl_driver_type**     | type of large-scale forcing used to drive the boundary   | None,              | None             |
|                             | layer                                                    | PressureGradient,  |                  |
|                             |                                                          | GeostrophicWind    |                  |
+-----------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.abl_pressure_grad**   | imposed horizontal pressure gradient vector, used when   | 3 Reals            | 0.0 0.0 0.0      |
|                             | ``abl_driver_type`` = ``PressureGradient``               |                    |                  |
+-----------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.abl_geo_wind**        | geostrophic wind vector from which the geostrophic       | 3 Reals            | 0.0 0.0 0.0      |
|                             | forcing is computed; read only when ``use_coriolis`` is  |                    |                  |
|                             | true and ``abl_driver_type`` = ``GeostrophicWind``, and  |                    |                  |
|                             | ignored if ``abl_geo_wind_table`` is given               |                    |                  |
+-----------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.abl_geo_forcing**     | geostrophic forcing vector applied directly, rather than | 3 Reals            | 0.0 0.0 0.0      |
|                             | being computed from a geostrophic wind                   |                    |                  |
+-----------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.abl_geo_wind_table**  | file containing a height-varying geostrophic wind        | String             | None             |
|                             | profile; may not be combined with                        |                    |                  |
|                             | ``add_custom_geostrophic_profile``. One row per height,  |                    |                  |
|                             | ``z Ug Vg`` (m, m/s, m/s), heights increasing and        |                    |                  |
|                             | covering the domain; blank lines and lines starting      |                    |                  |
|                             | with ``#`` are skipped, and any other row that does not  |                    |                  |
|                             | start with three numbers stops the run. ``z`` is the     |                    |                  |
|                             | physical height, in the same coordinate as               |                    |                  |
|                             | ``geometry.prob_lo[2]`` and ``prob_hi[2]``               |                    |                  |
+-----------------------------+----------------------------------------------------------+--------------------+------------------+

.. _sec:WindFarmForcingInputs:

Wind Farm Forcing
-----------------

The wind farm parameterization is selected with ``erf.windfarm_type``.

+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| Parameter                          | Definition                                               | Acceptable Values  | Default          |
+====================================+==========================================================+====================+==================+
| **erf.windfarm_type**              | which wind farm parametrization to use                   | None, Fitch, EWP,  | None             |
|                                    |                                                          | SimpleAD,          |                  |
|                                    |                                                          | GeneralAD          |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.windfarm_loc_type**          | coordinate system in which the turbine locations are     | None, lat_lon, x_y | None             |
|                                    | given; required (lat_lon or x_y) when                    |                    |                  |
|                                    | ``windfarm_type`` is not None                            |                    |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.windfarm_loc_table**         | file listing the turbine locations                       | String             | None             |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.windfarm_spec_table**        | file containing the turbine specifications               | String             | None             |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.windfarm_spec_table_extra**  | file containing additional turbine specifications        | String             | None             |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.windfarm_blade_table**       | file containing the blade geometry, used by the          | String             | None             |
|                                    | generalized actuator disk                                |                    |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.windfarm_airfoil_tables**    | directory containing the airfoil tables, used by the     | String             | None             |
|                                    | generalized actuator disk                                |                    |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.sampling_distance_by_D**     | distance upstream of the turbine, as a multiple of the   | Real > 0           | -1.0 (must be    |
|                                    | rotor diameter, at which the incoming free stream        |                    | set)             |
|                                    | velocity is sampled; required with ``windfarm_type`` =   |                    |                  |
|                                    | ``SimpleAD``                                             |                    |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.turb_disk_angle_from_x**     | angle [degrees] of the face of the turbine disk from the | Real > 0           | -1.0 (must be    |
|                                    | x axis; a turbine facing flow in the x direction has a   |                    | set)             |
|                                    | value of 90.  Required with ``windfarm_type`` =          |                    |                  |
|                                    | ``SimpleAD`` or ``GeneralAD``                            |                    |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.windfarm_x_shift**           | distance by which the bounding box of the wind farm is   | Real > 0           | -1.0 (must be    |
|                                    | shifted from the x axis; required with                   |                    | set)             |
|                                    | ``windfarm_loc_type`` = ``lat_lon``                      |                    |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.windfarm_y_shift**           | distance by which the bounding box of the wind farm is   | Real > 0           | -1.0 (must be    |
|                                    | shifted from the y axis; required with                   |                    | set)             |
|                                    | ``windfarm_loc_type`` = ``lat_lon``                      |                    |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+

- Wind farm parameterization requires ``USE_WINDFARM=TRUE`` (gmake)
  or ``-DERF_ENABLE_WINDFARM`` (cmake) at build time.
  See :ref:`sec:WindFarmModels` for theory and examples.

.. _sec:ConstantMassFluxInputs:

Constant Mass Flux
------------------

+----------------------------------+----------------------------------------------------------+--------------------+------------------+
| Parameter                        | Definition                                               | Acceptable Values  | Default          |
+==================================+==========================================================+====================+==================+
| **erf.const_massflux_u**         | bulk velocity (m/s) whose mass flux through the layer is | Real               | 0.0              |
|                                  | held in x, by a uniform source that acts like a          |                    |                  |
|                                  | background pressure gradient; 0 turns it off; requires   |                    |                  |
|                                  | periodic boundaries in x                                 |                    |                  |
+----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.const_massflux_v**         | the same in y; requires periodic boundaries in y         | Real               | 0.0              |
+----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.const_massflux_layer_lo**  | height of the bottom of the layer over which the         | Real               | bottom of domain |
|                                  | constant mass flux is enforced                           |                    |                  |
+----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.const_massflux_layer_hi**  | height of the top of the layer over which the constant   | Real               | top of domain    |
|                                  | mass flux is enforced                                    |                    |                  |
+----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.const_massflux_tau**       | time scale (s) over which the mass flux relaxes to its   | Real > 0; the run  | 1.0              |
|                                  | target                                                   | stops otherwise    |                  |
+----------------------------------+----------------------------------------------------------+--------------------+------------------+

.. _sec:GravityCoriolisInputs:

Gravity and Coriolis
--------------------

+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| Parameter                       | Definition                                               | Acceptable Values  | Default          |
+=================================+==========================================================+====================+==================+
| **erf.use_gravity**             | include the gravitational source term; primarily an      | Boolean            | false            |
|                                 | option for unit testing.  Forced to true if              |                    |                  |
|                                 | ``init_type`` is ``WRFInput`` or ``Metgrid``             |                    |                  |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.use_coriolis**            | include the Coriolis forcing                             | Boolean            | false            |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.variable_coriolis**       | allow the Coriolis frequency to vary spatially rather    | Boolean            | false (true for  |
|                                 | than using a single latitude, from the latitude of each  |                    | init_type =      |
|                                 | column of a ``wrfinput``, ``met_em`` or custom binary    |                    | CustomBinary)    |
|                                 | file                                                     |                    |                  |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.rotational_time_period**  | rotational period of the planet [s], used to form the    | Real > 0           | 86400.0          |
|                                 | Coriolis factor; read only if ``use_coriolis`` is true   |                    |                  |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.latitude**                | latitude [degrees] at which constant-latitude Coriolis   | Real               | 90.0             |
|                                 | frequency is evaluated; also selects SLM seasonal phase  |                    |                  |
|                                 | when ``slm.interpolate_lai`` is true and no per-column   |                    |                  |
|                                 | latitude field is available                              |                    |                  |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.coriolis_3d**             | include the vertical (cosine of latitude) Coriolis terms | Boolean            | true             |
|                                 | in addition to the traditional terms                     |                    |                  |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+

.. _sec:RayleighDampingInputs:

Rayleigh Damping
----------------

+--------------------------------+----------------------------------------------------------+--------------------+------------------+
| Parameter                      | Definition                                               | Acceptable Values  | Default          |
+================================+==========================================================+====================+==================+
| **erf.rayleigh_damping_type**  | how the Rayleigh damping terms are integrated in time:   | SlowExplicit,      | SlowExplicit;    |
|                                | ``SlowExplicit`` applies them explicitly in the slow     | SlowImplicit,      | for w on         |
|                                | (Runge-Kutta) update, while ``FastExplicit`` and         | FastExplicit,      | anelastic and    |
|                                | ``FastImplicit`` apply them explicitly or implicitly     | FastImplicit       | pseudo-          |
|                                | within the acoustic substeps.  A level that takes no     |                    | incompressible   |
|                                | acoustic substeps applies them in the slow update.       |                    | levels,          |
|                                | ``SlowImplicit`` damps w implicitly in the slow update   |                    | SlowImplicit     |
|                                | (u, v and theta stay explicit), which is stable for any  |                    |                  |
|                                | dt; the explicit w damping is not once                   |                    |                  |
|                                | ``rayleigh_dampcoef`` times dt reaches 2 (RK2) or 2.5    |                    |                  |
|                                | (RK3).  It needs levels without acoustic substeps        |                    |                  |
|                                | (anelastic, pseudo-incompressible, RK3_NoSubstepping);   |                    |                  |
|                                | with substeps use ``FastImplicit``.  When this input is  |                    |                  |
|                                | not given, anelastic and pseudo-incompressible levels    |                    |                  |
|                                | damp w implicitly and everything else as                 |                    |                  |
|                                | ``SlowExplicit``; give ``SlowExplicit`` to keep the      |                    |                  |
|                                | explicit w damping there.  Case sensitive; an            |                    |                  |
|                                | unrecognized value aborts                                |                    |                  |
+--------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.rayleigh_damp_U**        | Include explicit Rayleigh damping in the x-momentum      | Boolean            | false            |
|                                | equation                                                 |                    |                  |
+--------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.rayleigh_damp_V**        | Include explicit Rayleigh damping in the y-momentum      | Boolean            | false            |
|                                | equation                                                 |                    |                  |
+--------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.rayleigh_damp_W**        | Include Rayleigh damping in the z-momentum equation      | Boolean            | false            |
+--------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.rayleigh_damp_T**        | Include explicit Rayleigh damping in the potential       | Boolean            | false            |
|                                | temperature equation                                     |                    |                  |
+--------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.rayleigh_dampcoef**      | inverse damping time scale [1/s] multiplying the         | Real > 0 [1/s]     | 0.2              |
|                                | vertical damping weight                                  |                    |                  |
+--------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.rayleigh_zdamp**         | Depth of upper damping layer below model top where       | Real > 0 [m]       | 500.0            |
|                                | sine-squared ramp is nonzero                             |                    |                  |
+--------------------------------+----------------------------------------------------------+--------------------+------------------+

.. _sec:NudgingInputs:

.. _sec:SpongeInputs:

Sponge Zones
------------

Sponge zones relax the solution toward a target state near a domain boundary,
to keep waves from reflecting back into the interior.  See :ref:`Forcings` for
the formulation and for complete example inputs.  Damping may be applied at any
of the six domain boundaries; each side that is switched on also requires the
coordinate at which its sponge ends or starts.

+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| Parameter                       | Definition                                               | Acceptable Values  | Default          |
+=================================+==========================================================+====================+==================+
| **erf.sponge_type**             | which sponge formulation to use.  ``Standard`` relaxes   | None, Standard,    | Standard         |
|                                 | toward the constant target values below;                 | Input_Sponge       |                  |
|                                 | ``Input_Sponge`` reads a *u*, *v* profile from a file    |                    |                  |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.sponge_strength**         | sponge amplitude *A*.  Setting it to zero disables the   | Real               | 0.0              |
|                                 | sponge, regardless of ``erf.sponge_type``                |                    |                  |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.input_sponge_file**       | text file of *z*, *u*, *v* columns giving the sponge     | String             | None             |
|                                 | target profile; required when ``erf.sponge_type`` =      |                    |                  |
|                                 | ``Input_Sponge``                                         |                    |                  |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.use_xlo_sponge_damping**  | apply sponge damping at the low-x boundary               | Boolean            | false            |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.use_xhi_sponge_damping**  | apply sponge damping at the high-x boundary              | Boolean            | false            |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.use_ylo_sponge_damping**  | apply sponge damping at the low-y boundary               | Boolean            | false            |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.use_yhi_sponge_damping**  | apply sponge damping at the high-y boundary              | Boolean            | false            |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.use_zlo_sponge_damping**  | apply sponge damping at the low-z boundary               | Boolean            | false            |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.use_zhi_sponge_damping**  | apply sponge damping at the high-z boundary              | Boolean            | false            |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.xlo_sponge_end**          | x-coordinate at which the low-x sponge ends; required    | Real               | must be set      |
|                                 | when ``erf.use_xlo_sponge_damping`` is true              |                    |                  |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.xhi_sponge_start**        | x-coordinate at which the high-x sponge starts; required | Real               | must be set      |
|                                 | when ``erf.use_xhi_sponge_damping`` is true              |                    |                  |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.ylo_sponge_end**          | y-coordinate at which the low-y sponge ends; required    | Real               | must be set      |
|                                 | when ``erf.use_ylo_sponge_damping`` is true              |                    |                  |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.yhi_sponge_start**        | y-coordinate at which the high-y sponge starts; required | Real               | must be set      |
|                                 | when ``erf.use_yhi_sponge_damping`` is true              |                    |                  |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.zlo_sponge_end**          | z-coordinate at which the low-z sponge ends; required    | Real               | must be set      |
|                                 | when ``erf.use_zlo_sponge_damping`` is true              |                    |                  |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.zhi_sponge_start**        | z-coordinate at which the high-z sponge starts; required | Real               | must be set      |
|                                 | when ``erf.use_zhi_sponge_damping`` is true              |                    |                  |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.sponge_density**          | target density in the sponge zone                        | Real               | -1.0 (not used)  |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.sponge_rhotheta**         | target (rho*theta) in the sponge zone                    | Real               | -1.0 (not used)  |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.sponge_rhomoist**         | target (rho*qv) in the sponge zone; any other moisture   | Real               | -1.0 (not used)  |
|                                 | species are damped toward zero                           |                    |                  |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.sponge_x_velocity**       | target x-velocity in the sponge zone                     | Real               | 0.0              |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.sponge_y_velocity**       | target y-velocity in the sponge zone                     | Real               | 0.0              |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.sponge_z_velocity**       | target z-velocity in the sponge zone                     | Real               | 0.0              |
+---------------------------------+----------------------------------------------------------+--------------------+------------------+

.. _inputs-nudging:

Nudging from Input Soundings
----------------------------

+--------------------------------------+----------------------------------------------------------+--------------------+------------------+
| Parameter                            | Definition                                               | Acceptable Values  | Default          |
+======================================+==========================================================+====================+==================+
| **erf.nudging_from_input_sounding**  | nudge the solution towards the time-varying profiles     | Boolean            | false            |
|                                      | given in the input sounding files                        |                    |                  |
+--------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.nudging_u**                    | nudge u,v towards the sounding (takes effect only when   | Boolean            | true             |
|                                      | ``nudging_from_input_sounding`` is true; does not affect |                    |                  |
|                                      | LSF-based wind nudging, see ``large_scale_forcing``)     |                    |                  |
+--------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.nudging_t**                    | nudge potential temperature towards the sounding (takes  | Boolean            | true             |
|                                      | effect only when ``nudging_from_input_sounding`` is      |                    |                  |
|                                      | true)                                                    |                    |                  |
+--------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.nudging_q**                    | nudge water vapor towards the sounding (takes effect     | Boolean            | true             |
|                                      | only when ``nudging_from_input_sounding`` is true)       |                    |                  |
+--------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.nudging_u_z1**                 | Bottom of the height range over which u,v are nudged     | Real [m]           | -1.0e36          |
+--------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.nudging_u_z2**                 | height above which u,v are not nudged                    | Real [m]           | 1.0e36           |
+--------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.nudging_t_z1**                 | Bottom of the height range over which potential          | Real [m]           | 0.0              |
|                                      | temperature is nudged                                    |                    |                  |
+--------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.nudging_t_z2**                 | height above which temperature is not nudged             | Real [m]           | 10000.0          |
+--------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.nudging_q_z1**                 | Bottom of the height range over which water vapor is     | Real [m]           | 0.0              |
|                                      | nudged                                                   |                    |                  |
+--------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.nudging_q_z2**                 | height above which moisture is not nudged                | Real [m]           | 10000.0          |
+--------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.input_sounding_time**          | Time(s) of the input sounding file(s), one per file, in  | Real(s)            | 0.0              |
|                                      | strictly increasing order                                |                    |                  |
+--------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.tau_nudging**                  | Time scale for nudging                                   | Real               | 5.0              |
+--------------------------------------+----------------------------------------------------------+--------------------+------------------+

``erf.input_sounding_file`` is documented under :ref:`Initialization <inputs-initialization>`;
more than one file may be named there, paired with ``erf.input_sounding_time``.  In a run that
reads the soundings (``erf.init_type = Input_Sounding``) the two lists must have the same length,
and the times must increase strictly.

If ``erf.nudging_from_input_sounding`` is true, it is expected that at least one input sounding
file is available.  If there is only one, and no specification of time is made, it is assumed that
the one file corresponds to time = 0.0.   If the final time supplied in
``erf.input_sounding_time`` is less than the final time in the calculation, the final sounding supplied
in ``erf.input_sounding_file`` will be used for all times later than the final value
in ``erf.input_sounding_time``.

With more than one sounding, only the first one sets the base state, the initial state and the
surface temperature and moisture of a surface layer; the later ones are used only as nudging
targets.  The base state does not change in time, so every sounding must have the surface pressure
(the first value of its first line) of the first one, and the run stops if it does not.  The
surface theta and moisture may differ between soundings: they are the bottom point of each
sounding's profiles, and so shape its nudging target near the ground.  ``erf.most.pot_surf_temp``
and ``erf.most.surf_moist``, if given, must match the first sounding only.  The surface layer
does not follow the later soundings: its surface temperature and moisture stay at the first
sounding's values, unless another source (such as an SST or skin temperature, or a land model)
sets them.

Every level samples the input sounding at its own cell centers, for the initial state and base
state and for nudging, just as a single-level run at that resolution does; the large-scale forcing
profiles are likewise interpolated to each level's own cell centers. A fine cell below the first
level-0 cell center therefore starts from the sounding's air values there, not from a blend with
the surface line of the file (which, with ``erf.most.pot_surf_temp``, holds the surface temperature).

.. _inputs-obs-nudging:

Nudging towards Observations
----------------------------

Near stations such as met masts and lidars, u, v, w and theta can be nudged towards
their measured profiles; see :ref:`sec:ObsNudging` for the formulation.  A station is
named in ``erf.obs_nudging.stations`` and given by the keys ``erf.obs_nudging.<name>.*``:

::

    erf.nudging_from_observations     = true
    erf.obs_nudging.stations          = mast lidar
    erf.obs_nudging.tau               = 600.0
    erf.obs_nudging.horizontal_radius = 500.0
    erf.obs_nudging.vertical_radius   = 25.0
    erf.obs_nudging.mast.file         = mast.txt
    erf.obs_nudging.mast.x            = 700.0
    erf.obs_nudging.mast.y            = 400.0
    erf.obs_nudging.lidar.file        = lidar.txt
    erf.obs_nudging.lidar.lat         = 39.91
    erf.obs_nudging.lidar.long        = -105.23

+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| Parameter                              | Definition                                               | Acceptable Values  | Default          |
+========================================+==========================================================+====================+==================+
| **erf.nudging_from_observations**      | Nudge the solution towards observations at the stations  | Boolean            | false            |
|                                        | below                                                    |                    |                  |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.obs_nudging.stations**           | Names of the stations                                    | List of strings    | required         |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.obs_nudging.tau**                | Relaxation time scale                                    | Real > 0 [s]       | required         |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.obs_nudging.horizontal_radius**  | Horizontal radius R_h of a station's weight              | Real > 0 [m]       | 500              |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.obs_nudging.vertical_radius**    | Vertical radius R_z of the taper outside the measured    | Real > 0 [m]       | 25               |
|                                        | height range                                             |                    |                  |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.obs_nudging.cutoff**             | Stations further than this many radii away are not used  | Real > 0           | 6                |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.obs_nudging.sigma_factor**       | Half-width alpha of the band mean +- alpha sigma inside  | Real >= 0          | 1                |
|                                        | which the value is left alone; 0 nudges to the mean      |                    |                  |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.obs_nudging.nudge_wind**         | Nudge u and v where a station measures them              | Boolean            | true             |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.obs_nudging.nudge_w**            | Nudge w where a station measures it                      | Boolean            | true             |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.obs_nudging.nudge_theta**        | Nudge theta where a station measures it                  | Boolean            | true             |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.obs_nudging.time_type**          | Clock of the time column: elapsed (seconds of run time)  | elapsed, epoch     | elapsed          |
|                                        | or epoch (seconds since 1970, needs start_datetime or a  |                    |                  |
|                                        | WRF/metgrid start)                                       |                    |                  |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.obs_nudging.missing_value**      | Entry of a station file that marks a missing measurement | Real               | -9999            |
|                                        | (as does nan)                                            |                    |                  |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.obs_nudging.<name>.file**        | The station file                                         | String             | required         |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.obs_nudging.<name>.x, .y**       | Position in domain coordinates                           | Real [m]           | x/y or lat/long  |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.obs_nudging.<name>.lat, .long**  | Latitude and longitude (needs latitude/longitude         | Real [deg]         | x/y or lat/long  |
|                                        | arrays); .lon is accepted for .long                      |                    |                  |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.obs_nudging.<name>.wind_frame**  | earth: the file's wind is east/north and is rotated into | earth, grid        | earth            |
|                                        | the grid; grid: it is already along the grid axes        |                    |                  |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.obs_nudging.<name>.height_ref**  | agl: heights above the local terrain; msl: above z = 0   | agl, msl           | agl              |
+----------------------------------------+----------------------------------------------------------+--------------------+------------------+

A station file is plain text.  Everything from a ``#`` to the end of a line is a
comment.  The first line that is not blank names the columns, in any order, from
``time z u v w theta su sv sw stheta speed direction``: ``time`` and ``z`` are required,
the wind is given as ``u v`` or as ``speed direction`` (m/s, and the meteorological
direction the wind blows from, in degrees clockwise from north), and ``su sv sw stheta``
are the standard deviations.  A quantity with no column is not nudged at that station.
Each following row is one height at one time; the rows are grouped by time in increasing
order, with the heights of each time increasing and the same at every time.  An entry
that is not a number (``nan``) or equals ``erf.obs_nudging.missing_value`` is missing: that
quantity is not nudged at that height and time, and a missing standard deviation is 0.
For example, a lidar with no temperature:

::

    # time [s]  z [m]  u v w [m/s]      su sv sw [m/s]
    time    z       u     v     w      su    sv    sw
    0.0     40.0    6.0   0.0   0.40   0.3   0.3   0.05
    0.0     80.0    6.2   0.0   0.40   0.3   0.3   0.05
    600.0   40.0    6.5   0.5   0.40   0.3   0.3   0.05
    600.0   80.0    nan   nan   nan    nan   nan   nan

A file with one time holds for the whole run.  A file with several is interpolated
linearly in time, a height being used only where both bracketing times have it, and the
station is inactive before its first time and after its last.  A station none of whose
quantities are nudged in the run (a lidar without temperature when only theta is nudged)
is skipped with a warning.

Every input is checked at start-up: a missing ``tau`` or station list, a value out of
range, a malformed file (with the line), a station outside the domain, a ``lat``/``long``
station in a run without latitude/longitude arrays, ``time_type = epoch`` without a start
date, EB terrain, and, on a terrain-fitted mesh, a refined level whose grids do not reach
the ground under them all abort with a message naming the input.  The terrain under each
level is found again after every regrid, so a refined level that its tagging later moves
off the ground aborts at that regrid rather than part-way through the following step.
The run prints each station with its position, the rotation of its wind, its heights and
times and what it nudges.  To compare the model with the measurements, write station
time series at the same positions (``erf.station_names``, :ref:`Station time series <inputs-station-time-series>`).

.. _sec:LateralBoundaryNudgingInputs:

Lateral Boundary Nudging
------------------------

+-------------------------------+----------------------------------------------------------+--------------------+----------------------------+
| Parameter                     | Definition                                               | Acceptable Values  | Default                    |
+===============================+==========================================================+====================+============================+
| **erf.bdy_nudge_factor**      | strength of the Davies relaxation in the lateral         | Real > 0           | 10.0                       |
|                               | boundary region; the nudging rate is                     |                    |                            |
|                               | 1/(``bdy_nudge_factor`` * dt)                            |                    |                            |
+-------------------------------+----------------------------------------------------------+--------------------+----------------------------+
| **erf.bdy_rho_nudge_factor**  | Davies factor used for density specifically; a           | Real               | -1.0 (use                  |
|                               | non-positive value means ``bdy_nudge_factor`` is used    |                    | ``erf.bdy_nudge_factor``)  |
+-------------------------------+----------------------------------------------------------+--------------------+----------------------------+
| **erf.bdy_moist_nudge_type**  | which approach is used to nudge the moist variables in   | 0, 1, 2            | 1                          |
|                               | the boundary region                                      |                    |                            |
+-------------------------------+----------------------------------------------------------+--------------------+----------------------------+
| **erf.use_wrf_bdy_density**   | use the dry-air density reconstructed from the           | Boolean            | true if level 0 is         |
|                               | ``wrfbdy`` data.  Ignored (set to false) unless real     |                    | FullyCompressible, false   |
|                               | boundary conditions are used with ``init_type`` =        |                    | otherwise                  |
|                               | ``WRFInput``.  Not supported when level 0 is Anelastic   |                    |                            |
|                               | or PseudoIncompressible: setting it to true there stops  |                    |                            |
|                               | the run                                                  |                    |                            |
+-------------------------------+----------------------------------------------------------+--------------------+----------------------------+

For WRF real boundaries, moisture nudging type 0 relaxes only ``qv`` toward
``QVAPOR``. Type 1 applies a ``qv`` tendency based on ERF ``qv+qc+qi`` versus
WRF ``QVAPOR``. Type 2 relaxes ``qv`` toward ``QVAPOR`` and active ``qc``/``qi``
toward zero with the existing latent-heat terms. Hydrometeors are not read
from ``wrfbdy``, so no type nudges ``qc``/``qi`` toward WRF values.

.. _sec:CustomForcingInputs:

Custom Forcings
---------------

In addition, custom forcings or tendencies may be defined on a problem-specific
basis. This affords additional flexibility in defining the RHS source term as
a function of time and/or height. Implementation entails modifying problem
source code inside the Exec directory and overriding the ``update_*_sources()``
function(s).

+---------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| Parameter                                   | Definition                                               | Acceptable Values  | Default          |
+=============================================+==========================================================+====================+==================+
| **erf.custom_forcing_uses_primitive_vars**  | User-defined source terms set the tendency of primitive  | Boolean            | false            |
|                                             | variables instead of conserved quantities (rho*prim_var) |                    |                  |
+---------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.add_custom_rhotheta_forcing**         | add the problem-specific (rho*theta) source term         | Boolean            | false            |
+---------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.custom_rhotheta_forcing_after_step**  | apply the custom (rho*theta) source once after the       | Boolean            | false            |
|                                             | dycore, at fixed rho, the way microphysics heats,        |                    |                  |
|                                             | instead of on every acoustic substep                     |                    |                  |
+---------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.add_custom_moisture_forcing**         | add the problem-specific moisture source term            | Boolean            | false            |
+---------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.add_custom_scalar_forcing**           | add problem-specific cell-centered conserved scalar      | Boolean            | false            |
|                                             | source terms via ``add_custom_scalar_sources()``         |                    |                  |
+---------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.add_custom_momentum_forcing**         | add problem-specific 3-D MAC face momentum source terms  | Boolean            | false            |
|                                             | via ``add_custom_momentum_sources()``                    |                    |                  |
+---------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.add_custom_w_subsidence**             | Apply the user-defined vertical velocity profile for use | Boolean            | false            |
|                                             | in calculating subsidence source terms                   |                    |                  |
+---------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.add_do_theta_advection**              | apply the custom subsidence to the (rho*theta) equation; | Boolean            | true             |
|                                             | only used with ``add_custom_w_subsidence``               |                    |                  |
+---------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.add_do_mom_advection**                | apply the custom subsidence to the momentum equations;   | Boolean            | true             |
|                                             | only used with ``add_custom_w_subsidence``               |                    |                  |
+---------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.add_custom_geostrophic_profile**      | use the problem-specific height-varying geostrophic wind | Boolean            | false            |
|                                             | profile; may not be combined with ``abl_geo_wind_table`` |                    |                  |
+---------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.spatial_rhotheta_forcing**            | the custom (rho*theta) forcing varies horizontally as    | Boolean            | false            |
|                                             | well as vertically                                       |                    |                  |
+---------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.spatial_moisture_forcing**            | the custom moisture forcing varies horizontally as well  | Boolean            | false            |
|                                             | as vertically                                            |                    |                  |
+---------------------------------------------+----------------------------------------------------------+--------------------+------------------+

Note that ``erf.add_custom_geostrophic_profile`` cannot be used in combination
with an ``erf.abl_geo_wind_table``.

.. _sec:MassSourceInputs:

Mass Source
-----------

A localized source of gas inside the domain, e.g. the release from a ruptured
pipeline or a stack, can be added from the inputs without problem-specific code.
The gas is injected at a total rate :math:`\dot m(t)` [kg/s], spread uniformly over
the cells whose centers lie within ``erf.mass_source.radius`` of
``erf.mass_source.center`` horizontally and less than ``erf.mass_source.height``
above the local ground (the bottom of the terrain-fitted column). With :math:`V`
the total physical volume of those cells on the composite grid (see below),
including the terrain metric and the map factors, every source cell receives

.. math::

   S_\rho = \frac{\dot m(t)}{V}, \qquad
   S_{\rho\theta} = S_\rho \, \theta_{src}, \qquad
   S_{\rho s} = S_\rho \;\; \text{(when } \texttt{erf.mass_source.tracer} \text{ is true)},

where :math:`\theta_{src}` is ``erf.mass_source.theta`` if given and otherwise the
cell's own potential temperature, so that the injection on its own does not change
the potential temperature. :math:`s` is the first passive scalar (plotted as ``rhoadv_0``
and, divided by the density, as ``scalar``), which therefore holds the mass
fraction of the released gas, provided the scalar starts at zero and nothing else
(a problem setup, boundary planes) adds to it. No momentum is added: the gas enters
at rest. In a periodic direction the region wraps around the domain.

The gas has the properties of dry air: its molecular weight, :math:`c_p` and
:math:`\gamma`. In a moist run it carries no water, so it dilutes the mixing ratios
of the cells it enters. A gas that is denser than air at the same temperature, such
as CO\ :sub:`2` (molecular weight 1.52 times that of air), therefore gets no buoyancy
from its molecular weight; a density excess comes only from a low ``theta``. Setting
:math:`\theta_{src} = \theta \, M_{air} / M_{gas}` (about 197 K for CO\ :sub:`2` in
300 K air) gives the density of the mixture under adiabatic mixing, but the
temperature of the gas is then not the physical one.

The mass source requires ``erf.compressibility_type = FullyCompressible`` at every
level, and ERF stops at start-up otherwise: the anelastic and pseudo-incompressible
projections constrain the divergence of the velocity and would remove the injected
mass. The source is added to the slow right-hand side of the density and
:math:`\rho\theta`, which the acoustic substeps apply, and to the right-hand side of
the scalar. The region is measured up from the bottom of the grid, so ERF also stops
with ``erf.terrain_type`` = ``EB`` or ``ImmersedForcing`` (where the bottom of the
grid can lie inside the terrain) and with ``MovingFittedMesh``. It stops as well if
``center`` is outside the domain, if ``rate``, a rate in the table or ``theta`` is
negative (a negative rate would be a sink), if an ``erf.mass_source`` input is
misspelled (any key other than those below), if ``erf.mass_source`` inputs are given
without ``rate`` or ``rate_file``, or if no cell center on any level lies inside the
region. The nearest cell center can be :math:`\Delta x/\sqrt{2}` from ``center``
horizontally (more with :math:`\Delta x \neq \Delta y`), and the lowest one half the
lowest cell above the ground, so ``radius`` must exceed the first and ``height`` the
second; a region a few cells across gives a better-resolved source. This last check
is made at the first step, whatever the rate then, and whenever the grids change. If ``erf.transport_scalar`` is false the passive scalar is not
evolved, so the tracer is not added, and ERF says so.

With mesh refinement every level adds the same :math:`S_\rho` to its own cells in
the region, and :math:`V` is the volume of the region on the composite grid: the
source cells of each level that the next finer level does not cover. The composite
injection rate is therefore :math:`\dot m` however the levels cut the region, and a
level with no source cells adds nothing. :math:`V`, and the height of the ground
under each column, are recomputed only when the grids change, and ERF prints
:math:`V` and the source volume of each level then.

The time of the rate table is the time since the start of the run (not counting
``erf.start_time``). The source is evaluated at the times of the stages of each
step, so a table whose corners fall on step boundaries is integrated exactly; one
that ends at a non-zero rate between two steps can inject up to
:math:`\dot m \, \Delta t / 2` more or less than the total ERF prints for it.

Over a sharp-edged source region the scalar and :math:`\theta` are close to step
functions, and non-monotone advection schemes for them (the default ``Upwind_3rd``,
or ``Upwind_5th``) over- and undershoot at its edge. In a closed 1 km box with a
100 m source, ``Upwind_3rd`` gave a mass fraction between -5.5e-5 and 0.030 at
1.0e4 kg/s, but between -0.015 and 1.08 at 1.0e6 kg/s, where ``WENO5`` gave
-2e-23 to 0.946 (the estimate :math:`1 - e^{-S t / \rho}` is 0.947). With ``theta``
above the ambient value, :math:`\theta` likewise overshoots it (646 K for a 600 K
source at 1.0e6 kg/s). Use a WENO scheme for ``erf.dryscal_horiz_adv_type`` and
``erf.dryscal_vert_adv_type`` when the mass fraction approaches 1 or ``theta`` is far
from the ambient value.

The source is explicit in time. A strong source changes the density of its cells by
:math:`S \Delta t / \rho` and their :math:`\rho\theta` by
:math:`S \Delta t \, \theta_{src} / (\rho\theta)` in a step; keep these well below 1
(about 0.1). A run at 1.0e6 kg/s with ``theta = 600`` and :math:`\Delta t` = 0.5 s,
where the second is about 0.3, stopped with a negative density; at :math:`\Delta t`
= 0.1 s it ran.

+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| Parameter                          | Definition                                               | Acceptable Values  | Default          |
+====================================+==========================================================+====================+==================+
| **erf.mass_source.rate**           | constant total mass flow rate of the source [kg/s];      | Real >= 0          | None             |
|                                    | giving this or ``rate_file`` turns the source on         |                    |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.mass_source.rate_file**      | text file of the time-varying mass flow rate: every line | String             | None             |
|                                    | that is not blank or a comment (``#`` starts one) is two |                    |                  |
|                                    | numbers, time [s] and rate [kg/s] (anything else stops   |                    |                  |
|                                    | the run); times strictly increasing, rates >= 0, at      |                    |                  |
|                                    | least two rows; linear in between and zero outside the   |                    |                  |
|                                    | table,                                                   |                    |                  |
|                                    | in the time since the start of the run. Give             |                    |                  |
|                                    | either ``rate`` or ``rate_file``, not both               |                    |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.mass_source.center**         | horizontal position x y of the center of the source [m], | 2 Reals            | required         |
|                                    | inside the domain                                        |                    |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.mass_source.radius**         | horizontal radius of the source region [m]               | Real > 0           | required         |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.mass_source.height**         | depth of the source region above the local ground [m]    | Real > 0           | required         |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.mass_source.theta**          | potential temperature of the injected gas [K]            | Real > 0           | the cell's own   |
|                                    |                                                          |                    | theta            |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.mass_source.tracer**         | add the same source to the first passive scalar, so      | Boolean            | true             |
|                                    | ``scalar`` is the mass fraction of the released gas      |                    |                  |
+------------------------------------+----------------------------------------------------------+--------------------+------------------+

For example, a release that ramps up to 14000 kg/s from a 50 m radius, 20 m deep
region around the origin:

::

    erf.compressibility_type  = FullyCompressible
    erf.mass_source.center    = 0.0 0.0
    erf.mass_source.radius    = 50.0
    erf.mass_source.height    = 20.0
    erf.mass_source.rate_file = "release_rate.txt"

At start-up ERF prints the source region, the theta of the injected gas and, for a
rate table, its time span and the total mass it releases.



.. _sec:LargeScaleForcingInputs:

Large Scale Forcing
--------------------

Large-scale forcing can be used to prescribe time-varying vertical profiles for
temperature, water vapor, horizontal wind, and vertical subsidence.

+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| Parameter                         | Definition                                               | Acceptable Values  | Default          |
+===================================+==========================================================+====================+==================+
| **erf.large_scale_forcing**       | Apply time-varying large-scale tendencies and subsidence | Boolean            | false            |
|                                   | read from a forcing file                                 |                    |                  |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.large_scale_forcing_file**  | Name of the large-scale forcing file                     | String             | None             |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.forcing_timescale**         | Relaxation time scale for the u and v large-scale        | Real [s]           | 0.0              |
|                                   | nudging; 0 disables it                                   |                    |                  |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+

To enable it, set::

  erf.large_scale_forcing      = true
  erf.large_scale_forcing_file = lsf.txt
  erf.forcing_timescale        = 3600.0

where ``erf.large_scale_forcing_file`` is the path to a text file containing the
large scale forcing data and ``erf.forcing_timescale`` is the relaxation timescale
(in seconds) for nudging velocities. The file contains one or more time blocks, where each time
block is denoted with a header containing the day, number of levels in the block, and reference
pressure for that time. Each row of data in the block contains ``z, p, tls, qls, uls, vls, wls``
corresponding to level height, pressure, large scale temperature and moisture tendency, large scale
zonal and meridional velocity, and large scale vertical subsidence velocity.

- Either a height grid ``z[m]`` or pressure grid ``p[mb]`` can be provided, where one can be a negative number
  to indicate the other grid type should be used (e.g. if the ``z`` values are negative, the file is
  interpreted as pressure-level data instead of height-level data). If both grids are provided, then the ``z`` grid is used.

- The large scale forcing grid is interpolated to the ERF grid, similar to the input sounding.

- ``erf.forcing_timescale`` is the relaxation time scale used when nudging the
  horizontal velocities toward the ``uls`` and ``vls`` profiles. The
  temperature, moisture, and subsidence tendencies are applied directly and
  are not scaled by this option.

- Times are converted to elapsed seconds relative to the first timestamp in the file.

- Momentum, temperature, and moisture nudging can each be restricted to a custom height interval instead of
  the entire domain with the ``erf.nudging_u_z1``/``erf.nudging_u_z2``, ``erf.nudging_t_z1``/``erf.nudging_t_z2``,
  and ``erf.nudging_q_z1``/``erf.nudging_q_z2`` options, respectively. ``erf.nudging_u``, ``erf.nudging_t``, and
  ``erf.nudging_q`` turn momentum, temperature, and moisture nudging on/off independently (all default to true).

- **NOTE:** All of the nudging described here, including LSF-based wind nudging, requires
  ``erf.nudging_from_input_sounding = true``; none of it has any effect otherwise. When both
  ``erf.nudging_from_input_sounding`` and ``erf.large_scale_forcing`` are true, the u and v velocities are nudged
  according to the observed large scale velocity ``uls`` and ``vls`` instead of the input sounding, using
  ``erf.forcing_timescale``. Temperature and moisture are still nudged from the input sounding as normal, using the
  input sounding ``tau_nudging`` timescale. In this case, wind nudging is controlled solely by
  ``erf.large_scale_forcing`` and is unaffected by ``erf.nudging_u``, which only turns off/on
  sounding-based wind nudging (and, likewise, ``erf.nudging_u_z1``/``erf.nudging_u_z2`` only restrict the
  sounding-based branch).

Example file format for large scale forcing:

.. code-block:: text

   z[m] p[mb]  tls[K/s] qls[kg/kg/s] uls  vls  wls[m/s]
   0.0,   4, 1000.0  day, levels, pres0
      0.0  1000.00  0.000e+00  0.000e+00  0.0  0.0  0.000e+00
    100.0   990.00  0.000e+00  0.000e+00  0.5  0.2  0.000e+00
   1000.0   900.00 -5.000e-06  0.000e+00  2.0  1.0  0.000e+00
   5000.0   500.00 -1.000e-05  0.000e+00  6.0  3.0  0.000e+00
   0.5,   4, 1000.0  day, levels, pres0
      0.0  1000.00  0.000e+00  0.000e+00  0.2  0.1  0.000e+00
    100.0   990.00  0.000e+00  0.000e+00  0.7  0.3  0.000e+00
   1000.0   900.00 -2.500e-06  0.000e+00  2.5  1.2  0.000e+00
   5000.0   500.00 -8.000e-06  0.000e+00  6.5  3.2  0.000e+00


.. _inputs-boundary-plane-i-o-coupling-support:

.. _sec:CustomBinaryForcingInputs:

Custom Binary Forcing and Hurricane Tracking
--------------------------------------------

Custom binary forcing drives a simulation towards a sequence of externally supplied
data files (see :ref:`subsec:CustomBinaryRoute`), with lateral and optionally upper sponge
layers, and can supply the SST and the land-sea mask of the surface layer.  The keys
``erf.hindcast_*`` are the former names of ``erf.custom_binary.*`` and are still accepted,
with a warning.  The hurricane eye can be tracked through any run that has the latitude
and longitude of each column.

The boundary and surface data files are timed by their names: ERF takes the
``.bin`` files of each directory in alphabetical order, one every
``erf.custom_binary.data_interval_in_hrs`` from the start of the run (see
:ref:`subsec:CustomBinaryFileOrder`).  The ways to start a real-data run, and the
tools that write these files, are listed in :ref:`sec:WaysToStartARun`.

+-----------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| Parameter                                     | Definition                                               | Acceptable Values  | Default          |
+===============================================+==========================================================+====================+==================+
| **erf.custom_binary.lateral_forcing**         | drive the lateral boundaries towards the data of the     | Boolean            | false            |
|                                               | custom binary boundary files, with any ``init_type``;    |                    |                  |
|                                               | not with ``erf.use_real_bcs``                            |                    |                  |
+-----------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.custom_binary.boundary_data_dir**       | directory containing the custom binary boundary files;   | String             | None (must be    |
|                                               | required if ``lateral_forcing`` is true                  |                    | set)             |
+-----------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.custom_binary.data_interval_in_hrs**    | time interval [hr] between successive boundary or        | Real > 0           | -1.0 (must be    |
|                                               | surface files; required if ``lateral_forcing`` or        |                    | set)             |
|                                               | ``surface_forcing`` is true                              |                    |                  |
+-----------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.custom_binary.lateral_sponge_strength** | strength of the lateral sponge towards the boundary      | Real > 0           | -1.0 (must be    |
|                                               | data; required if ``lateral_forcing`` is true            |                    | set)             |
+-----------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.custom_binary.lateral_sponge_length**   | width of the lateral sponge region; required if          | Real > 0           | -1.0 (must be    |
|                                               | ``lateral_forcing`` is true                              |                    | set)             |
+-----------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.custom_binary.zhi_sponge_damping**      | apply sponge damping near the upper boundary with        | Boolean            | false            |
|                                               | lateral forcing                                          |                    |                  |
+-----------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.custom_binary.zhi_sponge_length**       | depth of the upper sponge region; required if            | Real > 0           | -1.0 (must be    |
|                                               | ``zhi_sponge_damping`` is true                           |                    | set)             |
+-----------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.custom_binary.zhi_sponge_strength**     | strength of the upper sponge; required if                | Real > 0           | -1.0 (must be    |
|                                               | ``zhi_sponge_damping`` is true                           |                    | set)             |
+-----------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.custom_binary.surface_forcing**         | take the SST and the land-sea mask of the surface layer  | Boolean            | false            |
|                                               | from the custom binary surface files (see                |                    |                  |
|                                               | :ref:`subsec:CustomBinarySurfaceForcing`); not with      |                    |                  |
|                                               | ``erf.nc_low_file``                                      |                    |                  |
+-----------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.custom_binary.mask_check**              | what a disagreement between the land mask of a           | abort, warn, off   | abort            |
|                                               | WRFInput or Metgrid run and that of the surface files    |                    |                  |
|                                               | does: ``abort`` stops the run, ``warn`` reports it and   |                    |                  |
|                                               | goes on, ``off`` skips the check                         |                    |                  |
+-----------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.custom_binary.surface_data_dir**        | directory containing the custom binary surface files;    | String             | None (must be    |
|                                               | required if ``surface_forcing`` is true, which also      |                    | set)             |
|                                               | needs ``data_interval_in_hrs``                           |                    |                  |
+-----------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.hurricane_tracker.output**              | write out files tracking the eye of a hurricane; needs   | Boolean            | false            |
|                                               | the latitude and longitude of each column, so            |                    |                  |
|                                               | ``init_type`` = WRFInput, Metgrid or CustomBinary;       |                    |                  |
|                                               | formerly ``erf.io_hurricane_eye_tracker``                |                    |                  |
+-----------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.hurricane_tracker.eye_latitude**        | approximate latitude of the hurricane eye in the initial | Real               | must be set      |
|                                               | condition; required if ``output`` is true; formerly      |                    |                  |
|                                               | ``erf.hurricane_eye_latitude``                           |                    |                  |
+-----------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.hurricane_tracker.eye_longitude**       | approximate longitude of the hurricane eye in the        | Real               | must be set      |
|                                               | initial condition; required if ``output`` is true;       |                    |                  |
|                                               | formerly ``erf.hurricane_eye_longitude``                 |                    |                  |
+-----------------------------------------------+----------------------------------------------------------+--------------------+------------------+

Boundary Plane I/O (Coupling Support)
=====================================

These options control writing and reading boundary-plane data for coupling
workflows (e.g., AMR-Wind).

List of Parameters
------------------

+---------------------------------------+----------------------------------------------------------+--------------------+------------------+
| Parameter                             | Definition                                               | Acceptable Values  | Default          |
+=======================================+==========================================================+====================+==================+
| **erf.output_bndry_planes**           | Enable boundary-plane output                             | 0 or 1             | 0                |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.input_bndry_planes**            | Enable boundary-plane input                              | 0 or 1             | 0                |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.bndry_output_planes_interval**  | Output interval (steps)                                  | Integer >= 0       | -1               |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.bndry_output_planes_per**       | Output interval (time)                                   | Real >= 0          | -1.0             |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.bndry_output_start_time**       | Start time for output, in seconds of elapsed time (the   | Real >= 0          | 0.0              |
|                                       | run's own start time is not added)                       |                    |                  |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.bndry_output_planes_file**      | Output directory                                         | String             | None             |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.bndry_output_box_lo**           | Lower-left (x,y) of output box                           | 2 Reals            | None             |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.bndry_output_box_hi**           | Upper-right (x,y) of output box                          | 2 Reals            | None             |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.bndry_output_var_names**        | Variables to write; any of velocity, density,            | List of strings    | None (no         |
|                                       | temperature, theta, scalar, qv, qc and ke. An unknown    |                    | variables)       |
|                                       | name aborts at the first write                           |                    |                  |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.bndry_file**                    | Input boundary-plane directory                           | String             | None             |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.bndry_input_var_names**         | Variables to read; any of velocity, density,             | List of strings    | None (no         |
|                                       | temperature, theta, scalar, qv, qc and ke. An unknown    |                    | variables)       |
|                                       | name aborts at start-up. The passive scalars share one   |                    |                  |
|                                       | boundary condition, so with more than one (the fire      |                    |                  |
|                                       | coupling's smoke) ``scalar`` fills all of them           |                    |                  |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.in_rad**                        | width, in cells, of the region inside the domain         | Integer >= 0       | 1                |
|                                       | boundary from which the boundary planes are written and  |                    |                  |
|                                       | into which they are read                                 |                    |                  |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------+

Notes
-----

- If both interval controls are set, output occurs when either criterion is met.
- Output is written for the finest level that fully contains the requested box.
- In a moist run the ``temperature`` planes hold the moist temperature, computed with qv, and
  the reader converts them back to potential temperature with the ``qv`` planes.  A moist run
  that writes ``temperature`` must therefore also write ``qv``, and a run that reads
  ``temperature`` from planes that include ``qv`` must also read ``qv``; otherwise ERF stops.
  ``theta`` planes need no qv.
- The planes of ``theta``, ``scalar``, ``qv``, ``qc`` and ``ke`` are multiplied by density on
  reading.  If ``density`` is read too, its planes are used; otherwise (for example when the writer
  did not list ``density``) the constant ``<face>.density`` of each inflow face (``xlo.density``
  and so on) is used, and ERF stops if it is not given.  That constant is used at every height, so
  it suits a face over which density varies little; otherwise write and read ``density``.  An
  anelastic or pseudo-incompressible run cannot give ``<face>.density``, so there these planes need
  ``density`` too.
  ``temperature`` planes always need ``density``, since theta is recovered from temperature
  through the pressure; without it ERF stops.  Planes of ``velocity`` alone need no density.
  None of this applies with ``erf.use_real_bcs``, where the planes are used as they are read.
- A plane holds the domain's cells along its face only.  The ghost cells beside the face in the
  other horizontal direction (the corner ghosts) take the plane's value at the periodic image
  when that direction is periodic, as the interior cells across the seam do, and the nearest
  cell of the plane otherwise; the ghost rows below and above the domain always take the
  nearest row of the plane.  On a refined level the plane is interpolated linearly along the
  face with the same rule for the two cells it blends, except the velocity normal to the face
  (x-velocity on an x face, y-velocity on a y face): in each plane cell it takes the plane
  value plus, in each direction along the face, a limited slope times the offset of the fine
  face from the plane cell center, so that its mean over the fine faces of a plane cell is the
  plane value and the refined level carries the plane's volume flux through the face.  The
  slopes are monotonized-central, scaled together so that no fine face leaves the range of the
  plane cell and its neighbors (the end cells of a direction that is not periodic are flat).  At level 0 every component
  takes the plane cell itself.
- The planes hold velocity at cell centers (the writer averages the face values).  A velocity
  component that is nodal along the face (y-velocity on an x face, x-velocity on a y face,
  z-velocity on either) therefore takes, at each node, the average of the two plane cells on
  either side of it, at every level.

.. _sec:NumericalStability:

.. _inputs-numerical-stability:

Numerical Stability
===================

To enhance numerical stability, e.g., for operational runs, we provide some additional controls.

List of Parameters
------------------

+-----------------------------+----------------------------------------------------------+--------------------+------------------+
| Parameter                   | Definition                                               | Acceptable Values  | Default          |
+=============================+==========================================================+====================+==================+
| **erf.beta_s**              | time off-centering coefficient used in the acoustic      | Real               | 0.1              |
|                             | substepping; positive values weight the update towards   |                    |                  |
|                             | the new time                                             |                    |                  |
+-----------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.use_variable_beta_s** | with implicit substepping, use a beta_s that varies      | Boolean            | unset            |
|                             | on the w-faces with the terrain slope and the vertical   |                    |                  |
|                             | acoustic Courant number, in place of ``erf.beta_s``;     |                    |                  |
|                             | beta_s is set so the maximum acoustic amplification      |                    |                  |
|                             | factor per substep is ``erf.beta_s_lambda`` (stable with |                    |                  |
|                             | minimum dissipation; see :ref:`TimeAdvance`).  If not    |                    |                  |
|                             | given, ``erf.beta_s`` is raised on a terrain-fitted mesh |                    |                  |
|                             | to the stability limit of the steepest w-face,           |                    |                  |
|                             | min((2 sigma^2 + 1 - lambda)/(1 + lambda), 1) with       |                    |                  |
|                             | sigma^2 = h_xi^2 + h_eta^2, if it is below it; an        |                    |                  |
|                             | explicit false keeps ``erf.beta_s`` as given             |                    |                  |
+-----------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.beta_s_lambda**       | target maximum acoustic amplification factor per         | Real in [0.8, 1]   | 0.98             |
|                             | substep (lambda) of the variable beta_s and of the       |                    |                  |
|                             | raised ``erf.beta_s``; 1 is neutral stability, smaller   |                    |                  |
|                             | values damp more                                         |                    |                  |
+-----------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.beta_d**              | divergence damping coefficient used in the acoustic      | Real in [0, 1]     | 0.1              |
|                             | substepping; how far (rho theta) is projected forward    |                    |                  |
|                             | in the horizontal momentum equations                     |                    |                  |
+-----------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.w_damping**           | enable vertical-velocity damping                         | Boolean            | false            |
+-----------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.w_damping_cfl**       | Critical vertical advective CFL for w-damping to be      | Real > 0           | 1.0              |
|                             | applied, if ``erf.w_damping`` is true                    |                    |                  |
+-----------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.w_damping_const**     | constant damping coefficient [m/s^2], as used by WRF     | Real               | -1.0 (not used)  |
|                             | (which uses 0.3); a positive value selects this          |                    |                  |
|                             | formulation                                              |                    |                  |
+-----------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.w_damping_coeff**     | dimensionless damping factor giving a grid-dependent     | Real               | -1.0 (not used)  |
|                             | coefficient proportional to dz/dt^2; a positive value    |                    |                  |
|                             | selects this formulation                                 |                    |                  |
+-----------------------------+----------------------------------------------------------+--------------------+------------------+

If ``erf.w_damping`` is true, then either ``erf.w_damping_const`` or ``erf.w_damping_coeff`` must
be specified. For WRF-like damping, set ``erf.w_damping_const = 0.3`` to give

.. math::

   f_d = - \rho\,\text{sgn}(w)\,(C-C_{crit}) \cdot \gamma,

where :math:`\gamma` is a constant damping coefficient with units of m/s2 and the advective Courant
number is :math:`C = |w|\Delta t / \Delta z`.

If ``erf.w_damping_coeff`` is specified instead, then

.. math::

   f_d = - \rho\,\text{sgn}(w)\,(|w|-w_{crit}) \cdot \frac{\alpha}{\Delta t},

where :math:`\alpha` is a dimensionless damping factor and :math:`w_{crit} = C_{crit} \Delta z / \Delta t`.
This is equivalent to:

.. math::

   f_d = - \rho\,\text{sgn}(w)\,(C-C_{crit}) \cdot \alpha \frac{\Delta z}{(\Delta t)^2}.

This approach gives a damping coefficient that is sensitive to the vertical grid spacing and
robustly damps towards the critical Courant number.


.. _inputs-initialization:

Initialization
==============

The initialization in ERF has two steps: creation of the background state and creation of initial perturbations from the background state.

The initialization strategy is determined at runtime by ``init_type``, which has ten possible values.

See :ref:`sec:Initialization` for more detail about how to provide initial conditions for an ERF simulation.

A few inputs read at initialization are documented with the feature they belong
to rather than here: ``erf.init_vels_from_checkpoint`` reuses the velocity field
from a checkpoint while re-initializing the rest of the state (see
:ref:`sec:Initialization`), ``erf.prob_name`` selects the built-in problem setup,
``erf.nc_low_file`` supplies, with ``erf.init_type = WRFInput``, the wrflowinp SST for level 0
(``erf.nc_low_file_<lev>`` gives a finer level its own; see :ref:`sec:Initialization` and
:ref:`subsec:wrflow-per-level`),
``erf.buildings_file_name`` supplies the building geometry
used by the immersed-forcing path; a non-periodic WRFInput case can alternatively read
the two-dimensional ``building_heights`` (meters above local ground) from its wrfinput
files, with the text input taking precedence (see :ref:`sec:BuildingsImmersedForcing`), and
``erf.cloud_chamber_budget_interval`` controls the budget output of the cloud
chamber case (see :ref:`CloudChamber`).

In addition, there is a run-time option to project the initial velocity field to make it divergence-free.

List of Parameters
------------------

+-----------------------------------+----------------------------------------------------------+------------------------------+--------------------+
| Parameter                         | Definition                                               | Acceptable Values            | Default            |
+===================================+==========================================================+==============================+====================+
| **erf.init_type**                 | source of the initial data; must be set.  See            | None, Input_Sounding,        | None               |
|                                   | :ref:`sec:Initialization`                                | NCFile, WRFInput, Metgrid,   |                    |
|                                   |                                                          | Uniform, ConstantDensity,    |                    |
|                                   |                                                          | ConstantDensityLinearTheta,  |                    |
|                                   |                                                          | Isentropic, MoistBaseState,  |                    |
|                                   |                                                          | CustomBinary                 |                    |
+-----------------------------------+----------------------------------------------------------+------------------------------+--------------------+
| **erf.custom_binary.init_file**   | the file the state is read from when ``init_type`` =     | String                       | None (must be set) |
|                                   | ``CustomBinary`` (see :ref:`sec:Initialization`); the    |                              |                    |
|                                   | former names ``erf.custom_binary_file`` and              |                              |                    |
|                                   | ``erf.hindcast_IC_filename`` are accepted                |                              |                    |
+-----------------------------------+----------------------------------------------------------+------------------------------+--------------------+
| **erf.input_sounding_file**       | Path to the WRF-style input sounding file.  When nudging | String(s)                    | "input_sounding"   |
|                                   | from input soundings, more than one file may be named,   |                              |                    |
|                                   | paired with ``erf.input_sounding_time``; the first one   |                              |                    |
|                                   | sets the initial and base states (see                    |                              |                    |
|                                   | :ref:`inputs-nudging`)                                   |                              |                    |
+-----------------------------------+----------------------------------------------------------+------------------------------+--------------------+
| **erf.sounding_type**             | how the profiles in an input sounding file are           | ConstantDensity, Ideal,      | Ideal              |
|                                   | interpreted; read only when ``init_type`` =              | Isentropic, DryIsentropic    |                    |
|                                   | ``Input_Sounding``                                       |                              |                    |
+-----------------------------------+----------------------------------------------------------+------------------------------+--------------------+
| **erf.use_real_bcs**              | use the real-data lateral boundary conditions from the   | Boolean                      | true if            |
|                                   | boundary file.  Defaults to true when ``init_type`` is   |                              | ``erf.init_type``  |
|                                   | ``WRFInput`` or ``Metgrid``, false otherwise, and may    |                              | is WRFInput or     |
|                                   | only be used to turn the real boundary conditions off    |                              | Metgrid, else      |
|                                   |                                                          |                              | false              |
+-----------------------------------+----------------------------------------------------------+------------------------------+--------------------+
| **erf.nc_bdy_file**               | name of the NetCDF (``wrfbdy``) lateral boundary file;   | String                       | None               |
|                                   | read only when ``init_type`` = ``WRFInput``.  If not     |                              |                    |
|                                   | given, ``use_real_bcs`` is set to false                  |                              |                    |
+-----------------------------------+----------------------------------------------------------+------------------------------+--------------------+
| **erf.project_initial_velocity**  | if 1, project the initial velocity field to make it      | 0, 1                         | 0 (1 if anelastic  |
|                                   | satisfy the level's divergence constraint (per-level);   |                              | or pseudo-         |
|                                   | always 1 on anelastic and pseudo-incompressible levels   |                              | incompressible)    |
+-----------------------------------+----------------------------------------------------------+------------------------------+--------------------+
| **erf.real_width**                | Lateral boundary total width if use_real_bcs is true     | Integer                      | 0                  |
+-----------------------------------+----------------------------------------------------------+------------------------------+--------------------+
| **erf.terrain_reconstruction**    | how the nodal heights are built from the ``wrfinput`` /  | average, exact, lim4         | lim4               |
|                                   | ``met_em`` heights, which sit at cell centers in x, y.   |                              |                    |
|                                   | ``average``: each node is the mean of the cells around   |                              |                    |
|                                   | it; with ``wrfinput`` this is done at every level and    |                              |                    |
|                                   | ERF takes the file's vertical grid (formerly             |                              |                    |
|                                   | ``erf.avg_grid_faces_to_nodes = true``).  ``exact`` and  |                              |                    |
|                                   | ``lim4`` reconstruct only the surface and ERF builds its |                              |                    |
|                                   | own vertical grid above it.  ``exact``: the four-node    |                              |                    |
|                                   | average of the nodes reproduces the file's heights to    |                              |                    |
|                                   | round-off, falling back to a regularized fit if the      |                              |                    |
|                                   | nodes leave the range of the file; over rough terrain    |                              |                    |
|                                   | this can leave a grid-scale sawtooth (#5531).  ``lim4``: |                              |                    |
|                                   | each height is taken as a cell average and each node is  |                              |                    |
|                                   | the fourth-order reconstruction from the 4 x 4 cells     |                              |                    |
|                                   | around it, clamped to the range of its four cells        |                              |                    |
|                                   | except at a resolved summit, ridge or valley floor: no   |                              |                    |
|                                   | sawtooth and no spurious extrema; the four-node average  |                              |                    |
|                                   | then differs from the file by an amount that is printed  |                              |                    |
+-----------------------------------+----------------------------------------------------------+------------------------------+--------------------+
| **erf.wrfinput_zlevels_from_file**| build the vertical grid from the domain-mean layer       | Boolean                      | true               |
|                                   | thickness profile of the ``wrfinput`` file, rescaled to  |                              |                    |
|                                   | reach the domain top.  If false, build it instead by     |                              |                    |
|                                   | solving for the geometric stretch factor that fills the  |                              |                    |
|                                   | domain starting from the thickest first layer in the     |                              |                    |
|                                   | file.  Used only when ``terrain_reconstruction`` is not  |                              |                    |
|                                   | ``average``; a level whose grids do not reach the domain |                              |                    |
|                                   | top falls back to the geometric construction             |                              |                    |
+-----------------------------------+----------------------------------------------------------+------------------------------+--------------------+
| **erf.rebalance_wrf_input**       | Deprecated.  The state read from ``wrfinput`` and        | Boolean                      | true               |
|                                   | ``wrfbdy`` is always rebalanced (hydrostatically         |                              |                    |
|                                   | re-integrated).  Setting it to true prints a warning;    |                              |                    |
|                                   | setting it to false aborts                               |                              |                    |
+-----------------------------------+----------------------------------------------------------+------------------------------+--------------------+
| **erf.check_wrfbdy_invariant**    | diagnostic: at the first ``wrfbdy`` time of a fresh      | Boolean                      | false              |
|                                   | start, print for each side the largest difference        |                              |                    |
|                                   | between the decoupled, interpolated boundary u, v,       |                              |                    |
|                                   | theta, qv and density and the initial state built from   |                              |                    |
|                                   | ``wrfinput``.  The two should agree when the files come  |                              |                    |
|                                   | from the same real.exe run.  Both densities are          |                              |                    |
|                                   | rebalanced, each from its own interpolated theta and qv, |                              |                    |
|                                   | so the density agrees less closely than the winds        |                              |                    |
+-----------------------------------+----------------------------------------------------------+------------------------------+--------------------+
| **erf.interp_atmos_from_coarse**  | For fine levels (lev > 0) with ``WRFInput``              | Boolean                      | false              |
|                                   | initialization, interpolate atmospheric state (U, V, W,  |                              |                    |
|                                   | theta, density, moisture) from coarse level via          |                              |                    |
|                                   | ``FillCoarsePatch`` instead of reading from file.        |                              |                    |
|                                   | Terrain, surface fields (SST, TSK, land masks), and LSM  |                              |                    |
|                                   | variables are still read from the fine-level wrfinput    |                              |                    |
|                                   | file. **Intended for time-mismatched WRF input files**   |                              |                    |
|                                   | (e.g., wrfinput_d01 at t=0h, wrfinput_d02 at t=6h) or    |                              |                    |
|                                   | regridding during runtime. When starting from scratch    |                              |                    |
|                                   | with both files at the same time, this option is         |                              |                    |
|                                   | ignored (with a warning) and atmospheric state is read   |                              |                    |
|                                   | from file. Only applies to lev > 0 with WRFInput;        |                              |                    |
|                                   | level 0 always reads full atmospheric state.             |                              |                    |
+-----------------------------------+----------------------------------------------------------+------------------------------+--------------------+
| **erf.real_extrap_w**             | First-order extrapolation of vertical velocities on      | Boolean                      | true               |
|                                   | lateral boundaries (instead of setting to 0) if          |                              |                    |
|                                   | use_real_bcs is true                                     |                              |                    |
+-----------------------------------+----------------------------------------------------------+------------------------------+--------------------+
| **erf.metgrid_debug_quiescent**   | If init_type is Metgrid, overwrite initial conditions    | Boolean                      | false              |
|                                   | and boundary conditions to be quiescent.                 |                              |                    |
+-----------------------------------+----------------------------------------------------------+------------------------------+--------------------+
| **erf.metgrid_debug_isothermal**  | If init_type is Metgrid, overwrite theta to be 300 in    | Boolean                      | false              |
|                                   | initial conditions and boundary conditions.              |                              |                    |
+-----------------------------------+----------------------------------------------------------+------------------------------+--------------------+
| **erf.metgrid_debug_dry**         | If init_type is Metgrid, overwrite qv to be dry in       | Boolean                      | false              |
|                                   | initial conditions and boundary conditions.              |                              |                    |
+-----------------------------------+----------------------------------------------------------+------------------------------+--------------------+
| **erf.metgrid_debug_msf**         | If init_type is Metgrid, overwrite map scale factors to  | Boolean                      | false              |
|                                   | be 1.                                                    |                              |                    |
+-----------------------------------+----------------------------------------------------------+------------------------------+--------------------+
| **erf.metgrid_debug_psfc**        | If init_type is Metgrid, overwrite surface pressure to   | Boolean                      | false              |
|                                   | be 10**5.                                                |                              |                    |
+-----------------------------------+----------------------------------------------------------+------------------------------+--------------------+
| **erf.metgrid_interp_theta**      | If init_type is Metgrid, calculate theta on origin model | Boolean                      | false              |
|                                   | vertical levels and then interpolate onto the ERF        |                              |                    |
|                                   | vertical levels.                                         |                              |                    |
+-----------------------------------+----------------------------------------------------------+------------------------------+--------------------+
| **erf.metgrid_basic_linear**      | If init_type is Metgrid, use linear vertical             | Boolean                      | false              |
|                                   | interpolation and no quality control?                    |                              |                    |
+-----------------------------------+----------------------------------------------------------+------------------------------+--------------------+
| **erf.metgrid_use_below_sfc**     | If init_type is Metgrid, use the origin data levels      | Boolean                      | true               |
|                                   | below the surface?                                       |                              |                    |
+-----------------------------------+----------------------------------------------------------+------------------------------+--------------------+
| **erf.metgrid_use_sfc**           | If init_type is Metgrid, use the origin data level at    | Boolean                      | true               |
|                                   | the surface?                                             |                              |                    |
+-----------------------------------+----------------------------------------------------------+------------------------------+--------------------+
| **erf.metgrid_retain_sfc**        | If init_type is Metgrid, assign the lowest level         | Boolean                      | false              |
|                                   | directly using the surface value from the origin data?   |                              |                    |
+-----------------------------------+----------------------------------------------------------+------------------------------+--------------------+
| **erf.metgrid_proximity**         | If init_type is Metgrid, pressure differential for       | Real                         | 1000.              |
|                                   | detecting origin levels that are problematically close   |                              |                    |
|                                   | together                                                 |                              |                    |
+-----------------------------------+----------------------------------------------------------+------------------------------+--------------------+
| **erf.metgrid_order**             | If init_type is Metgrid, order of the Lagrange           | Integer                      | 2                  |
|                                   | polynomial interpolation scheme for vertical             |                              |                    |
|                                   | interpolation                                            |                              |                    |
+-----------------------------------+----------------------------------------------------------+------------------------------+--------------------+
| **erf.metgrid_force_sfc_k**       | If init_type is Metgrid, force the origin data surface   | Integer in [0, number of     | 6                  |
|                                   | level to be included in the interpolation for this many  | ERF vertical levels]         |                    |
|                                   | ERF vertical levels: origin levels between the surface   |                              |                    |
|                                   | and the center of the last of these levels are dropped   |                              |                    |
+-----------------------------------+----------------------------------------------------------+------------------------------+--------------------+

Notes
-----------------

If **erf.init_type = WRFInput** or **erf.init_type = NCFile**,
the problem is initialized with mesoscale data contained in a NetCDF file,
provided via ``erf.nc_init_file_0`` (e.g., "wrfinput_d01").

A file may also be given for each refined level -- ``erf.nc_init_file_1`` (e.g.,
"wrfinput_d02"), ``erf.nc_init_file_2``, and so on.  A file at level 0 is required;
files at finer levels are optional.  A refined level given no file of its own is
initialized by interpolation from its parent, and its base state is built from the
level-0 reference profile evaluated at that level's own heights.  See
:ref:`sec:nested-wrfinput` for the nesting options and their restrictions.

For ``WRFInput``, each finer file's ``Times`` value schedules that nest on the
level-0 simulation clock. ERF creates the nest on the first coarse-step
boundary at or after that timestamp, once its parent exists. Setting
``erf.regrid_int`` is not required to activate a timed WRF nest; it still
controls periodic regridding for other refinement changes. With Noah-MP, a
level that runs the land model on its own files steps it on that level's own
clock, from the files' ``Times``; sibling nests at such a level must all have
the same ``Times``.

In addition, if **erf.use_real_bcs = true**, the lateral boundary conditions must be supplied in a NetCDF files
specified by ``erf.nc_bdy_file`` (e.g., "wrfbdy_d01").  (If **erf.use_real_bcs = false**, no file is read for the
boundary conditions so they must be specified in the inputs file.)

If **erf.use_real_bcs = true**,
the extent of the relaxation zone may be controlled with ``erf.real_width`` (corresponding to WRF's **spec_bdy_width**).

Note that the **erf.project_initial_velocity** option is available for all **init_type** options.  If using the anelastic
or pseudo-incompressible formulation this will be true regardless of the input, since both get their pressure from a
projection; if using the compressible formulation the default is false but that can be over-written.

.. _inputs-map-scale-factors:

Map Scale Factors
=================

Map scale factors are always present in the evolution equations, but the values default to one
unless specified in the initialization when **erf.init_type = WRFInput** or **erf.init_type = Metgrid**.

There is an option to test the map scale factors by setting  **erf.test_mapfactor = true**; this
arbitrarily sets the map factors to 0.5 in order to test the implementation.

Setting **erf.test_mapfactor_amp** to a nonzero value instead makes the map factors on level 0 vary
smoothly in space, m = 1 + amp sin(2 pi x / Lx) cos(2 pi y / Ly), as if they had been read from an init
file there; finer levels take theirs from the coarser level, as a level without an init file of its
own does.

.. _inputs-terrain:

Terrain
=======

ERF allows the use to specify whether terrain-fitted coordinates should be used by
setting **erf.terrain_type = StaticFittedMesh** (static mesh) or
**erf.terrain_type = MovingFittedMesh** (time-dependent mesh).
If using terrain-fitted coordinates, the user also has the option to specify one of three
methods for defining how the terrain-fitted coordinates given the topography:

- Basic Terrain Following (BTF):
    The influence of the terrain decreases linearly with height.
-  Smoothed Terrain Following (STF):
    Small-scale terrain structures are progressively smoothed out of the coordinate system as height increases.
- Sullivan Terrain Following (name TBD):
    The influence of the terrain decreases with the cube of height.

The user can also specify that terrain should be represented with an immersed forcing method
(with an optional wall model, see :ref:`Forcings` for more detail), or
with an embedded boundary / cut cell representation.  The embedded boundary
geometry may be built from the terrain height field, from a three-dimensional
STL mesh of buildings, or from the union of the two; see
:ref:`sec:EBBuildingsSTL`.

Buildings are documented in :ref:`sec:Buildings`. Their inputs
(``erf.buildings_type``, ``erf.buildings_file_name``, ``erf.buildings_fc_factories``,
``erf.building_if_lev_active``)
are listed in :ref:`sec:BuildingsInputs`, not in the table below.

.. note:: The embedded boundary / cut cell representation is a work in progress and not ready for use!

The height at the surface nodes can be defined analytically, read from a text file
specified by ``erf.terrain_file_name``, or read from a NetCDF file specified by
``erf.terrain_file_name_nc``. The NetCDF option requires NetCDF support and takes
precedence when both inputs are present. The explicit Cartesian format uses a
height variable named ``height``, ``z``, ``terrain``, ``HGT_M``, or ``AGL`` with
dimensions ``(y,x)`` or ``(time,y,x)`` (time must be the leading dimension).
It must also provide one-dimensional, finite, strictly increasing, uniformly
spaced ``x`` and ``y`` coordinate variables matching the height dimensions;
ERF reads the first time record when one is present.

A genuine WPS ``geo_em`` file may instead provide
``HGT_M(Time,south_north,west_east)`` without Cartesian ``x``/``y`` variables.
It must provide matching first-time-record ``XLAT_M`` and ``XLONG_M`` fields and
the WPS global attributes ``MAP_PROJ``, ``CEN_LAT``, ``CEN_LON``, ``STAND_LON``,
``DX``, ``DY``, ``WEST-EAST_GRID_DIMENSION``, and
``SOUTH-NORTH_GRID_DIMENSION``. ERF supports Lambert (1), polar (2), and
Mercator (3) WPS projections; Lambert additionally requires ``TRUELAT1`` and
``TRUELAT2``, while the other two require ``TRUELAT1``. The latitude/longitude
projection (6) is rejected, because WPS writes ``DX``/``DY`` in degrees for it
while ERF consumes them as meters. ``HGT_M``, ``XLAT_M``, and ``XLONG_M`` must
have the exact ``(Time,south_north,west_east)`` order, and the first time
record is selected.
The WPS grid dimensions, ``DX``/``DY``, and domain extent must match the ERF
level-0 Cartesian geometry.

WPS fields are mass-point fields. ERF maps their logical mass-point locations
to terrain nodes using ``x_mass = x_lo + (i+1/2) DX`` and
``y_mass = y_lo + (j+1/2) DY``. At the four outer node edges, where no WPS mass
point exists, ERF holds the nearest mass-point value (an explicit one-sided
mass-to-node conversion); this is not general extrapolation. For both formats,
bilinear interpolation includes the final coordinate. Explicit Cartesian
terrain nodes genuinely outside the file grid are assigned zero, and malformed
or nonfinite WPS metadata, coordinates, or heights are rejected.

For the text format, the ordering of data in the file is first
nx, ny (where nx is the number of values specified in the x-direction and
ny is the number of values specified in the y-direction; note that these need not match
the resolution of the problem).  Then nx x-values are read followed by ny y-values.   Finally,
the z-coordinates are read in the order z(x1,y1), z(x1,y2), z(x1,y3), ... z(x2,y1), ... z(nx,ny).
An example is given in Exec/CanonicalTests/ABL/erf_terrain_def.

List of Parameters
------------------

+----------------------------------+----------------------------------------------------------+--------------------+------------------+
| Parameter                        | Definition                                               | Acceptable Values  | Default          |
+==================================+==========================================================+====================+==================+
| **erf.terrain_type**             | how terrain and immersed boundaries are represented.     | None,              | None             |
|                                  | Only ``StaticFittedMesh`` is allowed with ``init_type``  | StaticFittedMesh,  |                  |
|                                  | = ``WRFInput`` or ``Metgrid``                            | MovingFittedMesh,  |                  |
|                                  |                                                          | EB,                |                  |
|                                  |                                                          | ImmersedForcing    |                  |
+----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.flat_terrain**             | require a horizontally flat ``StaticFittedMesh`` and     | Boolean            | false            |
|                                  | permit fixed-index planar averages after validation.     |                    |                  |
+----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.terrain_smoothing**        | specify terrain following                                | 0, 1, 2            | 0                |
+----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.amr_terrain_refinement**   | terrain refinement strategy for fine levels with         | "interpolate",     | "interpolate"    |
|                                  | ``terrain_smoothing`` = 1 or 2. "interpolate" uses       | "transform"        |                  |
|                                  | coarse-interpolated mesh as-is. "transform" reads fine   |                    |                  |
|                                  | terrain from wrfinput and blends with interpolated mesh  |                    |                  |
|                                  | using height-dependent decay. When ``terrain_smoothing`` |                    |                  |
|                                  | = 1 or 2 with WRFInput initialization on multilevel      |                    |                  |
|                                  | grids, "transform" is **required** (code will abort if   |                    |                  |
|                                  | "interpolate" is used). Ignored when                     |                    |                  |
|                                  | ``terrain_smoothing`` = 0.                               |                    |                  |
+----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.terrain_file_name**        | text file of terrain heights in ERF order (y varies      | String             | NONE             |
|                                  | fastest); see the format and the start-up checks below   |                    |                  |
+----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.terrain_file_name_nc**     | NetCDF terrain filename                                  | String             | NONE             |
+----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.use_rotate_surface_flux**  | rotate the MOST surface stresses to be normal to the     | Boolean            | false            |
|                                  | terrain surface; requires that terrain be used           |                    |                  |
+----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.terrain_file_name_USGS**   | text file of terrain heights in USGS format (x varies    | String             | None             |
|                                  | fastest); an alternative to ``erf.terrain_file_name``,   |                    |                  |
|                                  | checked at start-up as described below                   |                    |                  |
+----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **prob.custom_terrain_type**     | selects the problem-specific terrain initialization; any | String             | None             |
|                                  | value other than ``None`` calls                          |                    |                  |
|                                  | ``init_my_custom_terrain``                               |                    |                  |
+----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **prob.dir**                     | direction of variation of the ``WoA`` custom terrain: 0  | 0, 1               | 0                |
|                                  | for x, 1 for y                                           |                    |                  |
+----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **prob.L**                       | width scale [m] of the ``WoA`` and ``Cos4Hill`` custom   | Real > 0           | 100.0            |
|                                  | terrain                                                  |                    |                  |
+----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **prob.hmax**                    | peak height [m] of the ``WoA`` and ``Cos4Hill`` custom   | Real               | 0.0              |
|                                  | terrain                                                  |                    |                  |
+----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **prob.a**                       | for the ``WoA`` custom terrain with ``prob.hmax`` = 0,   | Real > 0           | 0.5 (``WoA``),   |
|                                  | the hill is ``8a^3/(x^2+4a^2)`` with peak height and     |                    | 5000.0           |
|                                  | half-width ``2a`` [m]; for ``ScharMountain``, the        |                    | (``Schar``)      |
|                                  | half-width [m] of the envelope                           |                    |                  |
+----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **prob.z_offset**                | vertical offset [m] applied by the ``WoA``,              | Real               | 0.0              |
|                                  | ``RaisedFlat``, ``Cos4Hill`` and ``TriangularRidge``     |                    |                  |
|                                  | custom terrain                                           |                    |                  |
+----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **prob.ridge_half_width**        | half width [m] of the base of the ``TriangularRidge``    | Real > 0           | 1000.0           |
|                                  | custom terrain, a ridge in x with height                 |                    |                  |
|                                  | ``ridge_slope*(ridge_half_width-|x-ridge_xc|)``          |                    |                  |
|                                  | where that is positive                                   |                    |                  |
+----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **prob.ridge_slope**             | slope dz/dx of the flanks of the ``TriangularRidge``     | Real               | 0.1              |
|                                  | custom terrain; the peak height is                       |                    |                  |
|                                  | ``ridge_slope*ridge_half_width``                         |                    |                  |
+----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **prob.ridge_xc**                | x position [m] of the peak of the ``TriangularRidge``    | Real               | domain center    |
|                                  | custom terrain, in physical coordinates (x divided       |                    |                  |
|                                  | by the map factor)                                       |                    |                  |
+----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **prob.Ampl**                    | amplitude [m] of the ``MovingSineWave`` custom terrain   | Real               | 0.0              |
+----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **prob.wavelength**              | wavelength [m] of the ``MovingSineWave`` custom terrain  | Real > 0           | 100.0            |
+----------------------------------+----------------------------------------------------------+--------------------+------------------+

Examples of Usage
-----------------

-  **erf.terrain_smoothing**  = 0
    BTF is used when generating the terrain following coordinate.

-  **erf.terrain_smoothing**  = 1
    STF is used when generating the terrain-fitted coordinate. Additionally,
    ``erf.terrain_gamma_m`` (default=0.5) may be used to set the minimum
    allowable fractional grid spacing. From Klemp 2011, MWR: "Values of 0.5-0.6
    seem to work best in 2D applications, while values about half this
    magnitude appear better for 3D real-terrain simulations."

-  **erf.terrain_smoothing**  = 2
    Sullivan TF is used when generating the terrain following coordinate.

**erf.amr_terrain_refinement** is read only on levels finer than level 0 and only when
``erf.terrain_smoothing`` is 1 or 2; it is ignored otherwise. Any value other than
``"interpolate"`` or ``"transform"`` is an error, so that a misspelled mode cannot
silently leave the fine mesh untransformed.

**For WRFInput initialization with multilevel AMR:**
When using ``erf.init_type`` = ``WRFInput`` with ``terrain_smoothing`` = 1 or 2 on multilevel
grids, "transform" mode is **required**. Using "interpolate" mode will cause the code to abort
with an error. This requirement ensures fine-scale terrain features from the wrfinput file are
properly blended with the smoothed coarse mesh while maintaining C0 continuity at coarse-fine
interfaces.

-  **erf.amr_terrain_refinement**  = "interpolate"
    Default mode for AMR with STF/Sullivan terrain smoothing (``terrain_smoothing=1`` or ``2``).
    Fine levels use terrain coordinates interpolated from the coarse level, maintaining
    smooth consistency across refinement levels.

-  **erf.amr_terrain_refinement**  = "transform"
    Advanced mode for AMR with STF/Sullivan (``terrain_smoothing=1`` or ``2``). Fine levels read the
    higher-resolution terrain data for the surface (``k=0``) and add it to the interpolated
    mesh as a correction that decays linearly to zero at the top of the fine grids, so that
    the fine mesh still matches the coarse one at the coarse/fine boundary. This captures
    finer terrain features, at the cost of requiring that every box on a fine level reach
    the surface; if the fine grids are chopped in the vertical the run aborts and asks you
    to raise ``amr.max_grid_size_z`` or to use ``"interpolate"`` instead.

-  When setting **erf.terrain_file_name** (or **erf.buildings_file_name**, which uses the
    same reader), the file is plain text with **one value per line**: the integer nx on
    the first line, the integer ny on the second line, then the nx values of the
    x-coordinate, then the ny values of the y-coordinate, then the nx times ny heights.
    The heights are in the order h(x1,y1), h(x1,y2), h(x1,y3), ..., h(x2,y1), ..., that is
    **y varies fastest** and height n sits at (x[n / ny], y[n % ny]).  This is contrary to
    standard Fortran ordering; a file written with x varying fastest is read transposed.
    nx or ny may be 1: a single value in a direction makes the surface constant in that
    direction (for example a ridge profile in x with ny = 1 for a run periodic in y).
    The USGS format of **erf.terrain_file_name_USGS** is: longitude and latitude of the
    origin on the first line, nx and ny on the second, then nx times ny lines of
    ``x y height`` with **x varying fastest**; nx and ny must be at least 2, and every point
    of a row has the y of the row.  Blank lines are skipped in this format.  Each file is
    read once per run, however many levels and regrids use it.

-  Both text formats are checked when the file is read, and the run stops with a message
    naming the file if

    * nx or ny is smaller than 1 (ERF format) or 2 (USGS format);
    * a line is missing or is not a number (``nan`` and ``inf`` included); a line has text
      after its value (ERF format) or does not hold exactly ``x y height`` (USGS format,
      including a truncated last line); or the file has more values than nx and ny ask for;
    * (USGS format) the y value changes within a row of nx points;
    * the x or y values do not increase strictly (USGS format: the x values of each row,
      and y from row to row);
    * a terrain table does not cover the domain: in x and in y, each end of the table may stop
      at most one table spacing inside **geometry.prob_lo** or **geometry.prob_hi**, which
      allows the common layout of one height per cell starting at prob_lo (with an allowance
      of 1e-3 of that spacing for coordinates written with few digits).  Beyond the table
      the reader only extends the heights from its edge: linearly before the first point,
      and in the ERF format by holding the last value after the last point (the USGS
      format extends linearly at both ends).  A direction with a single value is not
      checked. **erf.buildings_file_name** is exempt from this coverage check, so building
      files may cover only a local patch. Building height is zero outside the table's
      x and y coordinates; the terrain edge-extension behavior does not apply to buildings.
      In a non-periodic WRFInput or Metgrid case, EB construction stores only the grid nodes
      around this local footprint rather than a height slab over the full finest-level domain.
      Idealized cases retain the full-domain building surface. All other file checks still apply.

    A table larger than the domain is accepted.  For each valid file ERF prints once the
    size and extent of the table, the order its heights are read in, where the lowest and
    highest heights sit, and the largest slopes \|dh/dx\| and \|dh/dy\| between
    neighboring table points with where they sit.  A transposed file shows up there: the
    highest point or the steepest slope is not where the terrain should have it.

-  On a terrain-fitted mesh (**erf.terrain_type** = StaticFittedMesh or MovingFittedMesh)
    without real-data lateral boundaries, ERF prints a WARNING when the
    terrain slope \|grad h\| exceeds 0.3 (about 17 degrees) in the cells next to an
    inflow or outflow face (Inflow, Outflow, InflowOutflow, HO_Outflow or Open; not
    periodic faces and not walls), for terrain from any source.  The cells checked are
    those whose stencils read the face's ghost cells: the solver's ghost-cell width, 2 to
    4 cells depending on the advection schemes and numerical diffusion.  The slope includes
    the map factors, as in the diffusive limits.  Each level that reaches the face is
    checked on its own mesh whenever it has a new set of grids: at initialization, on the
    first step after a restart, and after a regrid, so a fine level created later is
    checked too; each level and face is reported at most once.  A MovingFittedMesh surface
    is checked only at those times, not as it moves.  No warning is printed when
    **erf.implicit_terrain_metric** or **erf.diffusive_dt_limit** is on, nor on a level
    where **erf.smag2d_slope_limiter** or **erf.smag2d_kh_cap** is on; these options
    limit the terrain-metric diffusion on steep cells and need an eddy-diffusivity
    closure (the first two Smagorinsky2D, **erf.implicit_terrain_metric** the implicit
    vertical solve).  None of them changes the terrain at the face; flattening the
    terrain within those cells of the face does.  The warning is a prompt to look: it
    does not change the run.

.. _sec:ImmersedForcingInputs:

Immersed Forcing
----------------

These inputs configure the immersed-forcing representation of solid bodies,
selected with ``erf.terrain_type`` = ``ImmersedForcing`` or
``erf.buildings_type`` = ``ImmersedForcing``, but not both in the same run.  At most one of
``erf.if_surf_temp_flux``, ``erf.if_init_surf_temp`` and ``erf.if_Olen`` may be set.

With ``erf.init_type = WRFInput`` or ``Metgrid``, ERF retains the imported initial
winds inside immersed cells. It does not reset those winds to near zero during
initialization; the immersed momentum forcing relaxes them during time stepping
on levels where it is active.
Other initialization paths set velocities on fully immersed faces to 0.01 m/s
after initialization where immersed forcing is active.

The inputs and rules that apply to buildings only (the 50 m resolution cutoff, the
``landmask = 2`` of building cells, ``erf.buildings_fc_factories``,
``erf.building_if_lev_active``) are in
:ref:`sec:BuildingsIFInputs`.

+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| Parameter                         | Definition                                               | Acceptable Values  | Default          |
+===================================+==========================================================+====================+==================+
| **erf.immersed_forcing_substep**  | apply the immersed forcing source terms during the       | Boolean            | true if          |
|                                   | acoustic substeps only; ignored on a level that takes no |                    | compressible,    |
|                                   | acoustic substeps, which applies them in the slow update |                    | false if any     |
|                                   |                                                          |                    | level is         |
|                                   |                                                          |                    | anelastic or     |
|                                   |                                                          |                    | pseudo-          |
|                                   |                                                          |                    | incompressible   |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.if_Cd_momentum**            | immersed forcing drag coefficient for momentum           | Real > 0           | 500.0 if         |
|                                   |                                                          |                    | compressible,    |
|                                   |                                                          |                    | 50.0 if any      |
|                                   |                                                          |                    | level is         |
|                                   |                                                          |                    | anelastic or     |
|                                   |                                                          |                    | pseudo-          |
|                                   |                                                          |                    | incompressible   |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.if_momentum_ramp_delay**    | seconds after level creation with zero building drag     | Real >= 0          | 0                |
|                                   | momentum drag; regridding an existing level does not     |                    |                  |
|                                   | reset this clock                                         |                    |                  |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.if_momentum_ramp_duration** | seconds to linearly raise building momentum drag         | Real >= 0          | 0                |
|                                   | from zero to ``erf.if_Cd_momentum`` after the delay      |                    |                  |
|                                   | (the clock is restored from native checkpoints)          |                    |                  |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.if_Cd_scalar**              | immersed forcing drag coefficient for scalars            | Real > 0           | 50.0 if          |
|                                   |                                                          |                    | compressible,    |
|                                   |                                                          |                    | 5.0 if any level |
|                                   |                                                          |                    | is anelastic or  |
|                                   |                                                          |                    | pseudo-          |
|                                   |                                                          |                    | incompressible   |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.if_implicit_drag**          | use a point-implicit (linearly implicit) form of the     | Boolean            | false            |
|                                   | immersed forcing drag rather than an explicit            |                    |                  |
|                                   | forward-Euler source                                     |                    |                  |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.if_implicit_projection**    | terrain or buildings immersed forcing (not both), a      | Boolean            | false            |
|                                   | mesh without terrain-fitted coordinates, at least one    |                    |                  |
|                                   | level Anelastic or PseudoIncompressible (not             |                    |                  |
|                                   | FullyCompressible): apply the drag of the solid inside   |                    |                  |
|                                   | the projection, m = (m* - grad phi) / (1 + dt rate) on   |                    |                  |
|                                   | each face, and do not zero the solid faces afterwards,   |                    |                  |
|                                   | so the projected momenta are divergence free in the      |                    |                  |
|                                   | solid too. Solver: FFT-preconditioned GMRES (constant    |                    |                  |
|                                   | dz, map factors of one, an Anelastic level,              |                    |                  |
|                                   | FFT build, rectangular refined regions), otherwise       |                    |                  |
|                                   | multigrid. A FullyCompressible                           |                    |                  |
|                                   | level keeps the drag in the momentum source.             |                    |                  |
|                                   | Refused with thin immersed bodies (zero-flux faces).     |                    |                  |
|                                   | Off by default; recommended for Anelastic and            |                    |                  |
|                                   | PseudoIncompressible runs.                               |                    |                  |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.if_z0**                     | roughness length [m] used by the immersed forcing wall   | Real > 0           | 0.1              |
|                                   | model                                                    |                    |                  |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.if_surf_temp_flux**         | surface temperature flux [K m/s] imposed at immersed     | Real               | 1.e-8            |
|                                   | surfaces; only one of ``if_surf_temp_flux``,             |                    |                  |
|                                   | ``if_init_surf_temp`` and ``if_Olen`` may be set         |                    |                  |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.if_init_surf_temp**         | surface temperature [K] imposed at immersed surfaces;    | Real               | 0.0              |
|                                   | only one of ``if_surf_temp_flux``, ``if_init_surf_temp`` |                    |                  |
|                                   | and ``if_Olen`` may be set                               |                    |                  |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.if_surf_heating_rate**      | rate of change [K/hr] of the immersed surface            | Real               | 0.0              |
|                                   | temperature (converted internally to K/s)                |                    |                  |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.if_Olen**                   | Obukhov length [m] imposed at immersed terrain; only one | Real != 0          | 1.e-8            |
|                                   | of ``if_surf_temp_flux``, ``if_init_surf_temp`` and      |                    |                  |
|                                   | ``if_Olen`` may be set; used as given, the wall law      |                    |                  |
|                                   | holds :math:`|z/L| \le 100` (both heights clamp for      |                    |                  |
|                                   | :math:`|L| < 0.005\,\Delta`); immersed buildings get no  |                    |                  |
|                                   | temperature forcing from it                              |                    |                  |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.if_surf_moist_flux**        | fraction_stress with a moisture model that carries water | Real in            | 0 (none)         |
|                                   | vapor: kinematic surface moisture flux [kg/kg m/s] of    | [-0.01, 0.01]      |                  |
|                                   | the immersed terrain (q* = -F_q/u*, as                   |                    |                  |
|                                   | ``erf.most.surf_moist_flux`` on flat ground), applied in |                    |                  |
|                                   | the wall cell; not with ``erf.if_surf_moist``            |                    |                  |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.if_surf_moist**             | fraction_stress with a moisture model that carries water | Real in [0, 0.1]   | -1 (none)        |
|                                   | vapor: surface water vapor mixing ratio [kg/kg] of the   |                    |                  |
|                                   | immersed terrain (q* from the wall cell and the cell     |                    |                  |
|                                   | above, mixed by the solid fraction as theta* is, as      |                    |                  |
|                                   | ``erf.most.surf_moist`` on flat ground), applied in the  |                    |                  |
|                                   | wall cell as a decay toward it; not with                 |                    |                  |
|                                   | ``erf.if_surf_moist_flux``                               |                    |                  |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.if_use_most**               | use the Monin-Obukhov similarity theory wall model at    | Boolean            | false            |
|                                   | immersed surfaces                                        |                    |                  |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.if_snap_partial_cells**     | read the blanking snapped to solid or fluid at half, so  | Boolean            | false            |
|                                   | a height-map building becomes a staircase of whole cells |                    |                  |
|                                   | with no sliver cells: the wall law sits on the boundary  |                    |                  |
|                                   | solid cells (roofs included) with the full log-law       |                    |                  |
|                                   | target and the drag on the interior cells, a momentum    |                    |                  |
|                                   | face between a solid and a fluid cell gets the drag      |                    |                  |
|                                   | toward zero (no penetration), the thermal conditions sit |                    |                  |
|                                   | on the same boundary cells; buildings only, terrain by   |                    |                  |
|                                   | immersed forcing keeps its fractions; false keeps the    |                    |                  |
|                                   | raw fractions, on which the wall law and the drag        |                    |                  |
|                                   | disagree at the corners of the reader's one-cell ramp    |                    |                  |
|                                   | and grow a checkerboard over hours; set it for buildings |                    |                  |
|                                   | from height maps (see                                    |                    |                  |
|                                   | ``Exec/RegTests/ImmersedForcingTest/PartialCells``)      |                    |                  |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.if_stability_correction**   | include the stability corrections in the immersed        | Boolean            | false            |
|                                   | forcing similarity functions, in the momentum and the    |                    |                  |
|                                   | temperature kernels alike (false: the log law; a         |                    |                  |
|                                   | prescribed heat flux or Obukhov length still sets        |                    |                  |
|                                   | theta*); use with caution for horizontal walls           |                    |                  |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.if_wall_form**              | wall law of the terrain immersed forcing: ``legacy``     | ``legacy``,        | ``legacy``       |
|                                   | (MOST relaxation of the top partial cell at fixed        | ``fraction_stress``|                  |
|                                   | 0.5/1.5 dz, unchanged) or ``fraction_stress`` (wall      |                    |                  |
|                                   | stress in the wall cell with u* mixed by the immersed    |                    |                  |
|                                   | fraction, no diffusion through the wall face, the RANS   |                    |                  |
|                                   | wall distance from the surface, kappa (d + if_z0));      |                    |                  |
|                                   | needs erf.if_use_most = true, a constant-dz mesh with    |                    |                  |
|                                   | erf.if_z0 < dz/4 on every level, an anelastic or         |                    |                  |
|                                   | pseudo-incompressible model on every level (no           |                    |                  |
|                                   | immersed_forcing_substep), terrain only (not buildings); |                    |                  |
|                                   | erf.if_stability_correction is for the legacy law        |                    |                  |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.if_wall_face_spacing**      | fraction_stress only (the default is accepted with the   | ``log``,           | ``log``          |
|                                   | legacy law): spacing the face above the wall cell        | ``physical``,      |                  |
|                                   | differences over; log gives it flat ground's first-face  | ``grid``           |                  |
|                                   | error for a log profile, physical the centroid spacing,  |                    |                  |
|                                   | grid the cell height                                     |                    |                  |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.if_wall_tke**               | fraction_stress with the k-eqn RANS only (aborts without | Boolean            | false            |
|                                   | a k-eqn level): hold the                                 |                    |                  |
|                                   | wall-cell TKE at (u*^3 + kappa B d1)^(2/3)/Cmu0^2 (the   |                    |                  |
|                                   | value erf.dirichlet_k holds over flat ground), from the  |                    |                  |
|                                   | wall law's u* and theta*, d1 the fluid-centroid height   |                    |                  |
|                                   | of the wall cell; a value of false is accepted with the  |                    |                  |
|                                   | legacy law                                               |                    |                  |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.if_wall_tke_time_factor**   | 1 holds the wall cell at its wall value after every      | Real >= 1          | 1                |
|                                   | stage and in the implicit TKE solve, as erf.dirichlet_k  |                    |                  |
|                                   | does on flat ground; a larger value relaxes toward it as |                    |                  |
|                                   | a source over that many steps (fraction_stress only; 1   |                    |                  |
|                                   | is accepted with the legacy law)                         |                    |                  |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.if_flat_wall_dissipation**  | fraction_stress with the k-eqn RANS only (aborts without | Boolean            | true with        |
|                                   | a k-eqn level; false is accepted with the legacy law):   |                    | fraction_stress, |
|                                   | partial wall cells dissipate TKE with the length scale   |                    | else false       |
|                                   | of flat ground's first cell, kappa (dz/2 + z0), instead  |                    |                  |
|                                   | of their own fluid-centroid length                       |                    |                  |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.if_ws_floor**               | lower bound [m/s] on the wind speed in the limit on the  | Real > 0           | 0.001            |
|                                   | per-step change of the building wall-law forcing; the    |                    |                  |
|                                   | stability estimate has its own, off by default           |                    |                  |
|                                   | (``erf.if_stability_wind_floor``)                        |                    |                  |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.if_stability_wind_floor**   | lower bound [m/s] on the tangential wind behind the      | Real >= 0          | 0                |
|                                   | friction velocity of the wall law's stability estimate   |                    |                  |
|                                   | (Obukhov length) and its heat transfer; WRF and the      |                    |                  |
|                                   | flat-ground surface layer use 0.1; 0 leaves the wind as  |                    |                  |
|                                   | it is                                                    |                    |                  |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.if_psi_cap_factor**         | cap on :math:`\psi_m` in the wall law's velocity target  | 0 < Real <= 1      | 1                |
|                                   | and, before it forms :math:`u_*`, in its friction        |                    |                  |
|                                   | velocity, as a fraction of :math:`\ln(z/z_0)`; WRF uses  |                    |                  |
|                                   | 0.9; 1 caps the target at :math:`\ln(z/z_0)` and         |                    |                  |
|                                   | leaves :math:`u_*` uncapped                              |                    |                  |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.if_average_down**           | cell average down over refined levels with two-way       | ``plain``,         | ``plain``        |
|                                   | coupling: ``plain`` is the plain cell average;           | ``fluid_mass``     |                  |
|                                   | ``fluid_mass`` weights the fine cells by their fluid     |                    |                  |
|                                   | mass :math:`(1-\beta_f)\rho_f` and leaves coarse cells   |                    |                  |
|                                   | that are solid on their own level alone, so solid fine   |                    |                  |
|                                   | cells do not mix into coarse fluid and partial cells;    |                    |                  |
|                                   | not conservative over the covered cells; the face        |                    |                  |
|                                   | momenta keep the plain average either way; needs         |                    |                  |
|                                   | amr.max_level > 0 and two-way coupling to act            |                    |                  |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.if_cf_mismatch_warning**    | warn at start-up where a lateral coarse/fine boundary    | 0 <= Real <= 1     | 0.75             |
|                                   | crosses the immersed surface so that the levels          |                    |                  |
|                                   | describe it differently: counts the coarse cells along   |                    |                  |
|                                   | those faces whose fine solid fractions spread (max -     |                    |                  |
|                                   | min) by at least this; 0 turns the check off             |                    |                  |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.if_building_edge_ncells**   | number of fine cells along each lateral edge of an       | Integer >= 0       | 0                |
|                                   | immersed-building fine patch where building blanking     |                    |                  |
|                                   | and its landmask designation are suppressed; applies     |                    |                  |
|                                   | at coarse/fine and nonperiodic physical edges, not       |                    |                  |
|                                   | internal grid-box edges; 0 disables it                   |                    |                  |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.if_damp_alpha**             | damping coefficient used in the immersed forcing wall    | Real               | 0.5              |
|                                   | model                                                    |                    |                  |
+-----------------------------------+----------------------------------------------------------+--------------------+------------------+

Surface energy balance on immersed-boundary faces
-------------------------------------------------

The inputs ``erf.ibseb.*`` of the surface energy balance on the walls and roofs of
resolved buildings, and the ``ibseb_*`` plotfile variables, are listed in
:ref:`sec:IBSEBInputs`, with the other building pages under :ref:`sec:Buildings`.
``terrain_IB_mask``, ``ibseb_nfaces``, ``ibseb_tskin``, and ``ibseb_H`` are
also available in sampled 2D plotfile level sets; see
:ref:`sec:Plotfile2DSampledLevels`.

.. _sec:SurfaceLayerInputs:

Surface Layer (MOST)
====================

These inputs configure the Monin-Obukhov similarity surface layer used by a
``surface_layer`` lower boundary.  See :ref:`sec:surface_layer` for the
formulation and for worked examples.  Which of them are read depends on
``erf.surface_layer.flux_type``; the entries below say so where it matters, and
the ones marked **Required** abort the run if they are not given.

+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| Parameter                             | Definition                                               | Acceptable Values   | Default          |
+=======================================+==========================================================+=====================+==================+
| **erf.surface_layer.flux_type**       | how the surface fluxes are computed                      | moeng, rico,        | moeng            |
|                                       |                                                          | bulk_coeff, custom  |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.z0**                       | constant surface roughness length [m]                    | Real > 0            | 0.1              |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.include_wstar**            | add the free-convection velocity scale *w*\* to the mean | Boolean             | false            |
|                                       | surface velocity (Beljaars 1995); requires               |                     |                  |
|                                       | ``erf.most.pblh_calc`` to be set                         |                     |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.pblh_calc**                | which scheme diagnoses the PBL height used by the *w*\*  | none, MYNN25,       | none             |
|                                       | correction. MYNN25 is diagnosed by the surface layer     | MYNNEDMF, YSU,      |                  |
|                                       | itself, with any ``erf.pbl_type``. MYNNEDMF, YSU and MRF | MRF (YSUNew is a    |                  |
|                                       | take the height from that PBL scheme, so they require    | deprecated name for |                  |
|                                       | the same ``erf.pbl_type``                                | YSU)                |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.pot_surf_temp**            | prescribed surface potential temperature [K]; a positive | Real > 0            | -1.0 (not set)   |
|                                       | value selects the surface-temperature formulation.       |                     |                  |
|                                       | This or ``erf.most.abs_surf_temp`` is **Required** when  |                     |                  |
|                                       | ``flux_type`` = ``bulk_coeff`` (the                      |                     |                  |
|                                       | surface value of the ``Ch`` form); with                  |                     |                  |
|                                       | ``erf.most.surf_temp_flux`` it is still read but no      |                     |                  |
|                                       | longer sets the heat flux                                |                     |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.abs_surf_temp**            | prescribed surface absolute temperature [K], converted   | Real > 0            | -1.0 (not set)   |
|                                       | to potential temperature each step with the surface      |                     |                  |
|                                       | pressure diagnosed from the lowest cell; z-low face      |                     |                  |
|                                       | only, not with EB terrain, SST/TSK input,                |                     |                  |
|                                       | ``erf.most.use_sfc_fluxes``, ``erf.most.use_sfc_sst``    |                     |                  |
|                                       | or custom/rico fluxes                                    |                     |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.surf_temp**                | deprecated spelling of ``erf.most.pot_surf_temp``; at    | Real > 0            | -1.0 (not set)   |
|                                       | most one of the three may be given, and a value that is  |                     |                  |
|                                       | given must be positive                                   |                     |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.surf_moist**               | prescribed surface moisture [kg/kg]; read only with an   | Real >= 0           | -1.0 (not set)   |
|                                       | active moisture model, except with ``flux_type`` =       |                     |                  |
|                                       | ``bulk_coeff``, where it is **Required** in every run    |                     |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.surf_heating_rate**        | rate of change [K/h] applied to the prescribed surface   | Real                | 0.0              |
|                                       | temperature (absolute with ``abs_surf_temp``) from the   |                     |                  |
|                                       | start of the simulation; may not be combined with        |                     |                  |
|                                       | ``erf.most.surf_temp_flux`` (an abort with               |                     |                  |
|                                       | ``bulk_coeff``); not read by the ``bulk_coeff`` ``Ch``   |                     |                  |
|                                       | form                                                     |                     |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.surf_temp_flux**           | prescribed surface heat flux <theta'w'> [K m/s],         | Real (finite with   | 0.0 (bulk_coeff: |
|                                       | positive upward; may not be combined with                | ``bulk_coeff``)     | not set)         |
|                                       | ``erf.most.surf_heating_rate``.  With ``flux_type`` =    |                     |                  |
|                                       | ``bulk_coeff`` it is optional and, when given, imposes   |                     |                  |
|                                       | the heat flux rho*F in place of the ``Ch`` form (WRF's   |                     |                  |
|                                       | ``isfflx = 0`` with ``tke_heat_flux``), at any wind; it  |                     |                  |
|                                       | then may not be combined with SST/TSK data,              |                     |                  |
|                                       | ``most.use_sfc_fluxes``, ``most.use_sfc_sst``, a         |                     |                  |
|                                       | land-surface or surface model or a coupled ocean.  In    |                     |                  |
|                                       | calm air t*, q* and the Obukhov length then use u*       |                     |                  |
|                                       | floored at 0.001 m/s (as the MOST imposed-flux path      |                     |                  |
|                                       | does), so t* = -F/0.001 there: finite, but not a         |                     |                  |
|                                       | meaningful stability scale for a PBL scheme              |                     |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.surf_moist_flux**          | prescribed surface moisture flux; used when              | Real                | 0.0              |
|                                       | ``erf.most.surf_moist`` is not set                       |                     |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.stable_functions**         | stable-side similarity functions of the prescribed-flux  | businger_dyer, qnse | businger_dyer    |
|                                       | (moeng) kernels and their companions (the PBL surface    |                     |                  |
|                                       | gradients, the 2 m and 10 m diagnostics, the MYNN        |                     |                  |
|                                       | surface TKE production, the immersed wall laws):         |                     |                  |
|                                       | ``businger_dyer`` (phi = 1 + 5 z/L) or ``qnse`` (phi =   |                     |                  |
|                                       | (1 + a z/L)/(1 + b z/L), the QNSE form of Sukoriansky et |                     |                  |
|                                       | al. 2005; slope a - b near neutral, 2.3 with the         |                     |                  |
|                                       | defaults, bounded by a/b far from it).                   |                     |                  |
|                                       | ``qnse`` needs the moeng flux type with                  |                     |                  |
|                                       | ``erf.most.surf_temp_flux``, or an immersed wall law     |                     |                  |
|                                       | that evaluates the stability functions; the run stops    |                     |                  |
|                                       | otherwise. The unstable side is Businger-Dyer with       |                     |                  |
|                                       | either choice. The immersed wall laws read the           |                     |                  |
|                                       | unqualified ``erf.most.*`` keys; a side-face surface     |                     |                  |
|                                       | layer reads ``erf.<face>.most.*``                        |                     |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.qnse_am**,                 | QNSE coefficients a_m, b_m (momentum) and a_h, b_h       | Real, finite;       | 2.5, 0.2,        |
| **erf.most.qnse_bm**,                 | (heat); read only with ``erf.most.stable_functions =     | b_m > 0, b_h > 0,   | 2.5, 0.2         |
| **erf.most.qnse_ah**,                 | qnse`` (given otherwise, the run stops). The defaults    | a_m > b_m,          |                  |
| **erf.most.qnse_bh**                  | are those of the MRF and YSU ``erf.qnse_*`` keys,        | a_h > b_h           |                  |
|                                       | which the surface layer does not read (a warning is      |                     |                  |
|                                       | printed when the two disagree); equal heat and momentum  |                     |                  |
|                                       | values give a turbulent Prandtl number of 1              |                     |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.ustar**                    | prescribed friction velocity [m/s].  **Required** when   | Real                | must be set      |
|                                       | ``flux_type`` is ``custom`` or ``rico``                  |                     |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.tstar**                    | prescribed surface temperature scale [K].  **Required**  | Real                | must be set      |
|                                       | when ``flux_type`` is ``custom`` or ``rico``             |                     |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.qstar**                    | prescribed surface moisture scale.  **Required** when    | Real                | must be set      |
|                                       | ``flux_type`` is ``custom`` or ``rico``; a non-zero      |                     |                  |
|                                       | value requires an active moisture model                  |                     |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.rhosurf**                  | surface density used with the prescribed fluxes instead  | Real                | 0.0 (use first   |
|                                       | of the density in the first cell; may not be combined    |                     | cell)            |
|                                       | with ``erf.most.use_sfc_fluxes``                         |                     |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.Cd**                       | bulk transfer coefficient for momentum.  **Required**    | Real                | must be set      |
|                                       | when ``flux_type`` = ``bulk_coeff``                      |                     |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.Ch**                       | bulk transfer coefficient for heat.  **Required** when   | Real                | must be set      |
|                                       | ``flux_type`` = ``bulk_coeff``, unless                   |                     |                  |
|                                       | ``erf.most.surf_temp_flux`` is given: then it is not     |                     |                  |
|                                       | used, and a warning says so if it is set                 |                     |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.Cq**                       | bulk transfer coefficient for moisture.  **Required**    | Real                | must be set      |
|                                       | when ``flux_type`` = ``bulk_coeff``                      |                     |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.rico.theta_z0**            | surface potential temperature [K] used by the RICO       | Real                | 298.0            |
|                                       | formulation                                              |                     |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.rico.qsat_z0**             | surface saturation mixing ratio used by the RICO         | Real                | 0.001            |
|                                       | formulation                                              |                     |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.roughness_type_land**      | how the roughness length is computed over land.          | constant,           | constant         |
|                                       | constant: erf.most.z0 (or most.roughness_file_name)      | vegetation_table    |                  |
|                                       | everywhere. vegetation_table: each land column takes the |                     |                  |
|                                       | roughness of its land-use category from the initial      |                     |                  |
|                                       | file, seb_vegetation_fraction * Z0MVT + (1 -             |                     |                  |
|                                       | seb_vegetation_fraction) * Z0SOIL for a category with    |                     |                  |
|                                       | vegetation, Z0MVT for 13 and 20, Z0SOIL = 0.002 m for    |                     |                  |
|                                       | 15, 16 and 17 (Noah-MP's table); water columns keep the  |                     |                  |
|                                       | sea roughness. vegetation_table needs                    |                     |                  |
|                                       | erf.radiation_model = TwoStream and                      |                     |                  |
|                                       | erf.radiation.seb_vegetation_type_from_file = true, the  |                     |                  |
|                                       | moeng or rotate flux type on the z-low face and no EB    |                     |                  |
|                                       | terrain; it stops with most.roughness_file_name, with    |                     |                  |
|                                       | erf.most.z0 unless roughness_type_sea = constant, and    |                     |                  |
|                                       | without erf.most.z0 when roughness_type_sea = constant   |                     |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.roughness_type_sea**       | how the roughness length is computed over water.         | charnock, coare3.0, | charnock         |
|                                       | constant: erf.most.z0 (needed with roughness_type_land = | donelan,            |                  |
|                                       | vegetation_table), with the land formulas for momentum   | modified_charnock,  |                  |
|                                       | and heat                                                 | wave_coupled,       |                  |
|                                       |                                                          | constant            |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.smooth_flow_viscosity**    | include the viscous term in the variable roughness       | Boolean             | true             |
|                                       | models used over sea?                                    |                     |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.charnock_constant**        | Charnock constant *a*; a non-positive value selects the  | Real                | 0.0185           |
|                                       | variable COARE3.0 parameter.  Read only when             |                     |                  |
|                                       | ``roughness_type_sea`` = ``charnock``                    |                     |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.modified_charnock_depth**  | depth *d* [m] used by the modified Charnock relation.    | Real in [10, 100]   | 30.0             |
|                                       | Read only when ``roughness_type_sea`` =                  |                     |                  |
|                                       | ``modified_charnock``.  Values outside the range are     |                     |                  |
|                                       | clamped to the bounds, which follow the fit range of     |                     |                  |
|                                       | Jiménez & Dudhia (2018).                                 |                     |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.roughness_file_name**      | text file of (x, y, z0) giving a spatially varying       | String, or list of  | None             |
|                                       | roughness length; may be given once or once per level.   | Strings             |                  |
|                                       | Supported for EB by vertical extension of the map;       |                     |                  |
|                                       | see :ref:`sec:surface_layer` for the file format.        |                     |                  |
|                                       | Read only when ``flux_type`` is ``moeng`` or when        |                     |                  |
|                                       | surface-flux rotation is active                          |                     |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.ignore_sst**               | use the skin temperature rather than the sea-surface     | Boolean             | false            |
|                                       | temperature from the input data                          |                     |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.surface_current**          | uniform velocity [m/s] of the water surface along the    | 2 Reals             | None             |
|                                       | grid's x and y, such as an ocean current; the surface    |                     |                  |
|                                       | layer then uses the wind relative to it (see             |                     |                  |
|                                       | :ref:`sec:MovingSurface`). All water moves, lakes        |                     |                  |
|                                       | included, and land stays at rest. Requires a z-low       |                     |                  |
|                                       | surface layer with water at the surface, and is not      |                     |                  |
|                                       | supported with EB terrain                                |                     |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.use_lsm_skin_temperature** | take the land model's skin temperature (SLM ``tsurf``,   | Boolean             | false            |
|                                       | Noah-MP ``t_sfc``) as an absolute temperature and        |                     |                  |
|                                       | convert it to potential temperature at the surface       |                     |                  |
|                                       | pressure. When false, an LSM ``tsurf``, ``theta`` or     |                     |                  |
|                                       | ``t_surf`` field is copied unchanged and ``t_sfc`` is    |                     |                  |
|                                       | not used                                                 |                     |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.use_sfc_fluxes**           | read time-varying sensible and latent heat fluxes and    | Boolean             | false            |
|                                       | kinematic surface stress from a text file; may not be    |                     |                  |
|                                       | combined with ``erf.most.use_sfc_sst`` or                |                     |                  |
|                                       | ``erf.most.rhosurf``                                     |                     |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.use_sfc_sst**              | read a time-varying sea-surface temperature from a text  | Boolean             | false            |
|                                       | file; may not be combined with                           |                     |                  |
|                                       | ``erf.most.use_sfc_fluxes``                              |                     |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.sfc_file**                 | text file supplying the surface forcing; **required**    | String              | must be set      |
|                                       | when either of the two options above is true.  Not       |                     |                  |
|                                       | supported with EB terrain                                |                     |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.average_policy**           | how the MOST average is formed: 0 is a planar average    | 0, 1                | 0 (1 if the mesh |
|                                       | and 1 is a local region average                          |                     | has variable dz) |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.radius**                   | radius, in cells, of the local region used when          | Integer >= 0        | 0                |
|                                       | ``erf.most.average_policy`` = 1; a radius > 0 needs      |                     |                  |
|                                       | ``erf.most.zref`` or ``erf.most.k_arr_in`` placing the   |                     |                  |
|                                       | reference at least that many cells above the surface     |                     |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.time_average**             | apply an exponential moving average in time to the MOST  | Boolean             | false            |
|                                       | average                                                  |                     |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.time_window**              | width of the exponential filter, normalized by the time  | Real > 0            | 1.0e-16          |
|                                       | step; read only when ``erf.most.time_average`` is true   |                     |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.zref**                     | height [m] above the surface at which the MOST           | Real > 0            | see description  |
|                                       | quantities are evaluated. If unset, every mesh uses the  |                     |                  |
|                                       | center of the first cell above the surface, on each      |                     |                  |
|                                       | level that level's own first cell: from the z levels on  |                     |                  |
|                                       | a stretched mesh, and column by column on a              |                     |                  |
|                                       | terrain-fitted mesh, where the first cell's height       |                     |                  |
|                                       | varies with the terrain (10 m keeps the former           |                     |                  |
|                                       | fitted-mesh query). A                                    |                     |                  |
|                                       | given height selects the cell that holds it; a height on |                     |                  |
|                                       | a cell face lies in the cell nearer the surface (the     |                     |                  |
|                                       | cell above with ``erf.most.use_normal_vector`` on a      |                     |                  |
|                                       | terrain-fitted mesh). On the low z face of a constant-dz |                     |                  |
|                                       | mesh the value given here is an absolute z (the height   |                     |                  |
|                                       | plus geometry.prob_lo[2]); the surface layer always uses |                     |                  |
|                                       | the height above the surface                             |                     |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.k_arr_in**                 | vertical cell index at which the MOST quantities are     | List of Integers    | None             |
|                                       | evaluated, one per level; an alternative to              |                     |                  |
|                                       | ``erf.most.zref`` on constant-dz, EB and immersed-       |                     |                  |
|                                       | forcing meshes (a terrain-fitted mesh stops at start-up  |                     |                  |
|                                       | with it); on the low z face an absolute index, on the    |                     |                  |
|                                       | other faces a number of cells from the wall. Give one of |                     |                  |
|                                       | ``erf.most.zref`` and ``erf.most.k_arr_in``, not both    |                     |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.use_interpolation**        | interpolate to the query point rather than using the     | Boolean             | false            |
|                                       | containing cell                                          |                     |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.use_normal_vector**        | locate the query point along the surface normal rather   | Boolean             | false            |
|                                       | than vertically; for terrain-fitted meshes               |                     |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.terrain_rotate**           | rotate the averaged vectors into the terrain-following   | Boolean             | false            |
|                                       | frame                                                    |                     |                  |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+
| **erf.most.include_subgrid_vel**      | add a subgrid contribution to the mean surface velocity  | Boolean             | false            |
+---------------------------------------+----------------------------------------------------------+---------------------+------------------+

.. _inputs-land-surface-model:

Land Surface Model
==================

The land surface model provides energy and moisture fluxes at the lower boundary when that lower boundary is land.

List of Parameters
------------------

+-----------------------------+----------------------------------------------------------+--------------------+------------------+
| Parameter                   | Definition                                               | Acceptable Values  | Default          |
+=============================+==========================================================+====================+==================+
| **erf.land_surface_model**  | Enables land surface energy and moisture fluxes          | None, SLM, NOAHMP  | None             |
+-----------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.is_land**             | whether each AMR level is treated as land (1) or water   | 0, 1               | 1                |
|                             | (0) (per-level). The two-stream force-restore balance    |                    |                  |
|                             | (``erf.radiation.seb_enable``) runs on land columns only |                    |                  |
+-----------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.lsm_nsoil**           | number of soil layers; must match ``NSOIL`` in the       | Integer >= 1       | 4                |
|                             | Noah-MP namelist, and also sets how many                 |                    |                  |
|                             | ``smois_<layer>`` / ``sh2o_<layer>`` / ``tslb_<layer>``  |                    |                  |
|                             | 2-D diagnostics exist                                    |                    |                  |
+-----------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.noahmp_mask_check**   | What happens at startup when ERF's land mask and         | abort, warn, off   | abort            |
|                             | Noah-MP's (``XLAND`` and ``SEAICE`` of its setup file)   |                    |                  |
|                             | disagree on a level that runs Noah-MP: ``abort`` stops   |                    |                  |
|                             | the run, ``warn`` prints the count and the first cells,  |                    |                  |
|                             | ``off`` skips the check (:ref:`sec:NoahMPModel`)         |                    |                  |
+-----------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.noahmp_host_threads** | CPU threads per MPI rank that run the rank's Noah-MP     | Integer >= 1       | 1                |
|                             | blocks (the ground boxes of a level) at the same time;   |                    |                  |
|                             | results do not depend on it. More than 1 needs Noah-MP   |                    |                  |
|                             | built with a GNU, Intel or NVHPC Fortran compiler        |                    |                  |
+-----------------------------+----------------------------------------------------------+--------------------+------------------+

With ``erf.noahmp_land_from_level0 = true`` (default false) every finer level takes its
land state and its heat and moisture fluxes from level 0's Noah-MP, also when it has a
wrfinput file, and its friction velocity from its own wind and roughness. In stable air
z/L is held where the prescribed-flux functions hold it, at the largest downward heat flux
the wind can carry. With one ``erf.most.roughness_file_name`` the finer levels keep the
file's roughness, also after a regrid. A level with a wrfinput file that regrids needs this
input, since a level that runs its own Noah-MP cannot be remade.

.. note::

   Noah-MP requires ``USE_NOAHMP=TRUE`` at build time. See :ref:`CouplingToNoahMP` for details.
   See :ref:`SLM` for the complete set of ``slm.`` options.

.. note::

   When the two-stream radiation model is selected via ``erf.radiation_model = TwoStream``,
   a **Simplified Surface Energy Balance (SEB) force-restore method** is available as an alternative
   to Noah-MP for computing surface temperature and moisture evolution. It is enabled via
   ``erf.radiation.seb_enable``, ``erf.radiation.seb_diagnostic_enable``, and
   ``erf.radiation.seb_prognostic_enable`` and does not require Noah-MP. The SEB method uses a
   force-restore formulation to evolve surface temperature :math:`T_s` and moisture :math:`q_s`
   toward deep-soil reservoir values, given the diagnosed surface energy balance residual
   (:math:`R_{net} - H - LE - G`). When Noah-MP is active, Noah-MP's surface prognostics take
   precedence and the force-restore update is automatically skipped at those levels (safeguard
   against double-counting). See the "Radiation" section below for the full SEB parameter list
   and the Theory documentation for the governing equations.

.. _inputs-ocean-surface-model:

Ocean Surface Model
===================

The ocean surface model provides energy fluxes at the lower boundary when that lower boundary is ocean.

List of Parameters
------------------

+--------------------------+----------------------------------------------------------+--------------------+------------------+
| Parameter                | Definition                                               | Acceptable Values  | Default          |
+==========================+==========================================================+====================+==================+
| **erf.use_coupled_sst**  | an external ocean coupler supplies the sea surface       | Boolean            | false            |
|                          | temperature for some or all water cells; this must be    |                    |                  |
|                          | set at problem definition time because the surface layer |                    |                  |
|                          | uses it to select its temperature boundary treatment     |                    |                  |
+--------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.use_coupled_       | an external ocean coupler supplies the surface current,  | Boolean            | false            |
| currents**               | and the surface layer takes the wind relative to it (see |                    |                  |
|                          | :ref:`sec:MovingSurface`); may not be combined with      |                    |                  |
|                          | ``erf.most.surface_current``                             |                    |                  |
+--------------------------+----------------------------------------------------------+--------------------+------------------+

.. note::

   ``erf.use_coupled_sst`` is independent of ``erf.land_surface_model``. Coupled SST is
   applied through the lower-boundary path alongside ``wrflowinp`` SST/TSK, and only on
   the water cells the coupler actually covers: land keeps its land surface model, and
   water the ocean grid does not reach keeps the ``wrflowinp`` value. A coupled run can
   therefore also run Noah-MP or the SLM over land.

.. _inputs-coupling-type-data-exchange:

Coupling Type (Data Exchange)
==============================

For coupled simulations with AMR-Wind or WaveWatch3, this controls the directionality of data exchange.


List of Parameters
------------------

+------------------------+----------------------------------------------------------+--------------------+------------------+
| Parameter              | Definition                                               | Acceptable Values  | Default          |
+========================+==========================================================+====================+==================+
| **erf.coupling_type**  | how data is exchanged between AMR levels.  Forced to     | OneWay, TwoWay     | TwoWay           |
|                        | ``OneWay`` if some levels are FullyCompressible and      |                    |                  |
|                        | others Anelastic or PseudoIncompressible                 |                    |                  |
+------------------------+----------------------------------------------------------+--------------------+------------------+

Notes
-----

- **TwoWay**: Bidirectional coupling - ERF both receives and sends data
- **OneWay**: ERF receives forcing but doesn't send data back

See `COASTER's documentation <https://coaster-model.readthedocs.io/en/latest/CouplingToWW3.html>`__ for the coupling to WW3.

.. _inputs-moisture:

Moisture
========

ERF supports several Eulerian moisture and microphysics models and, when
particle support is enabled, the Lagrangian Super-Droplet Method. ERF also
contains the developing Eulerian spectral-bin capability selected with
``erf.moisture_model = SBM``.

The current ``SBM`` option transports a liquid-water size distribution by
resolved advection on one atmospheric grid level or on a two-level adaptive
mesh. It is not yet a complete warm-cloud microphysics scheme. See
:ref:`sec:SpectralBinMicrophysics` for the spectral representation,
configuration, and current limitations.

The following run-time options control the moisture model.

List of Parameters
------------------

+-----------------------------------+----------------------------------------------------------+----------------------+------------------+
| Parameter                         | Definition                                               | Acceptable Values    | Default          |
+===================================+==========================================================+======================+==================+
| **erf.moisture_model**            | which moisture / microphysics model to use               | None, SatAdj,        | None             |
|                                   |                                                          | Kessler,             |                  |
|                                   |                                                          | Kessler_NoRain, SAM, |                  |
|                                   |                                                          | SAM_NoIce,           |                  |
|                                   |                                                          | SAM_NoPrecip_NoIce,  |                  |
|                                   |                                                          | Morrison,            |                  |
|                                   |                                                          | Morrison_NoIce,      |                  |
|                                   |                                                          | WSM6, WDM6,          |                  |
|                                   |                                                          | SuperDroplets, SBM,  |                  |
|                                   |                                                          | MoistNoCondensation  |                  |
+-----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **erf.moisture_tight_coupling**   | If true, advance microphysics after every slow step in   | Boolean              | false            |
|                                   | the dycore; otherwise, update after the dycore has been  |                      |                  |
|                                   | advanced at each timestep                                |                      |                  |
+-----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **erf.lagged_mp_heating**         | If true, add the previous step's microphysical heating   | Boolean              | false            |
|                                   | to the slow (rho theta) RHS, so the RK stages and        |                      |                  |
|                                   | acoustic substeps see it, and take it back out before    |                      |                  |
|                                   | the microphysics runs. The total heating is unchanged,   |                      |                  |
|                                   | but the jump at fixed rho after the step shrinks to the  |                      |                  |
|                                   | change in heating from one step to the next (WRF's       |                      |                  |
|                                   | h_diabatic). In saturated air, heating after the step    |                      |                  |
|                                   | damps sound waves; the lag keeps them much closer to a   |                      |                  |
|                                   | small-time-step reference. Also lags                     |                      |                  |
|                                   | erf.custom_rhotheta_forcing_after_step. Not with         |                      |                  |
|                                   | erf.moisture_tight_coupling or with                      |                      |                  |
|                                   | erf.terrain_type = MovingFittedMesh. A moist             |                      |                  |
|                                   | PseudoIncompressible level always previews the heating   |                      |                  |
|                                   | in its constraint, whatever this input says: the         |                      |                  |
|                                   | heating diagnosed from the flow in saturated cells and   |                      |                  |
|                                   | the last step's heating elsewhere (see                   |                      |                  |
|                                   | :ref:`PseudoIncompressibleEquations`)                    |                      |                  |
+-----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **erf.saturation_method**         | saturation vapor pressure correlation used by ERF's      | Flatau, MurphyKoop,  | Flatau           |
|                                   | microphysics, surface, land, PBL, initialization and     | GoffGratch, Bolton,  |                  |
|                                   | diagnostic routines; colder than its fit range each      | Huang                |                  |
|                                   | correlation falls back to Murphy & Koop (2005). Flatau   |                      |                  |
|                                   | keeps prior ERF results and is accurate in the           |                      |                  |
|                                   | troposphere; MurphyKoop is the most accurate for very    |                      |                  |
|                                   | cold conditions; the others match other models. See      |                      |                  |
|                                   | :ref:`saturation-vapor-pressure`                         |                      |                  |
+-----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **erf.override_native_saturation**| If true, Morrison, WSM6 and WDM6 use                     | Boolean              | false            |
|                                   | ``erf.saturation_method`` instead of their own           |                      |                  |
|                                   | correlations. Requires their native C++ implementation   |                      |                  |
|                                   | (``erf.use_*_cpp_answer = true``); the default keeps     |                      |                  |
|                                   | bit-for-bit agreement with the Fortran schemes           |                      |                  |
+-----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **erf.morrison_ndcnst**           | Constant cloud-droplet number concentration for Morrison | Positive real        | 250 (cm^-3)      |
|                                   | when constant droplet number is active                   | (cm^-3)              |                  |
+-----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **wdm6.hail_opt**                 | Graupel/hail regime selector for WDM6: 0 = graupel       | 0, 1                 | 0                |
|                                   | regime, 1 = hail regime                                  |                      |                  |
+-----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **wdm6.ccn0**                     | Background CCN number concentration for WDM6             | Positive real (m^-3) | 100.0e6 (m^-3)   |
+-----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **erf.use_morr_cpp_answer**       | Morrison implementation: true = native C++, false =      | Boolean              | true             |
|                                   | Fortran bridge. Must be left true unless ERF is built    |                      |                  |
|                                   | with ``USE_MORR_FORT=TRUE`` (GNU Make) or                |                      |                  |
|                                   | ``ERF_ENABLE_MORR_FORT=ON`` (CMake)                      |                      |                  |
+-----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **erf.use_wsm6_cpp_answer**       | WSM6 implementation: true = native C++, false =          | Boolean              | false            |
|                                   | Fortran bridge. Read only when ERF is built with         |                      |                  |
|                                   | ``USE_WSM6_FORT=TRUE`` (GNU Make) or                     |                      |                  |
|                                   | ``ERF_ENABLE_WSM6_FORT=ON`` (CMake); otherwise ignored   |                      |                  |
|                                   | and native C++ always runs                               |                      |                  |
+-----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **erf.use_wdm6_cpp_answer**       | WDM6 implementation: true = native C++, false =          | Boolean              | false            |
|                                   | Fortran bridge. Read only when ERF is built with         |                      |                  |
|                                   | ``USE_WDM6_FORT=TRUE`` (GNU Make) or                     |                      |                  |
|                                   | ``ERF_ENABLE_WDM6_FORT=ON`` (CMake); otherwise ignored   |                      |                  |
|                                   | and native C++ always runs                               |                      |                  |
+-----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **erf.microphysics_debug**        | verbosity of the WSM6 and WDM6 microphysics debug        | 0, 1, 2              | 0                |
|                                   | output; values outside the range are clamped into it     |                      |                  |
+-----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **erf.micro_diag_target_column**  | (i,j) column at which the WSM6 and WDM6 per-column       | 2 Integers           | None             |
|                                   | microphysics diagnostics are collected                   |                      |                  |
+-----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **erf.micro_diag_mode**           | which WSM6 microphysics diagnostics are emitted;         | canonical, forensic, | canonical        |
|                                   | ``forensic`` and ``both`` enable the per-process         | both                 |                  |
|                                   | forensic output, matched case-insensitively.  Read only  |                      |                  |
|                                   | in a build with the WSM6 Fortran bridge enabled          |                      |                  |
+-----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **erf.micro_diag_tags**           | tags selecting which WSM6 forensic diagnostics are       | List of Strings      | standing         |
|                                   | emitted                                                  |                      |                  |
+-----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **erf.micro_diag_expr**           | expressions evaluated for the WSM6 forensic diagnostics  | List of Strings      | standing         |
+-----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **erf.micro_diag_store**          | which WSM6 forensic diagnostic quantities are stored     | List of Strings      | standing         |
+-----------------------------------+----------------------------------------------------------+----------------------+------------------+

SBM inputs
----------

The inputs below are read only when ``erf.moisture_model = SBM``. They
configure the current liquid-spectrum advection and mixing capability;
see :ref:`sec:SpectralBinMicrophysics` for its scientific representation and
execution restrictions.

.. list-table::
   :header-rows: 1
   :widths: 27 43 15 15

   * - Parameter
     - Definition
     - Acceptable values
     - Default
   * - ``erf.sbm_zero_transport_fixture``
     - Obsolete switch from an earlier infrastructure-only test mode.
       Omit it from new input files; an explicitly true value is rejected.
     - Boolean; omit or use ``false``
     - ``false``
   * - ``erf.sbm_nbins``
     - Number of liquid spectral bins when explicit ``sbm_edges`` are not
       supplied. Explicit edges determine the effective bin count.
     - Integer :math:`\ge 2`
     - ``4``
   * - ``erf.sbm_moment_mode``
     - Spectral moments stored per bin. ``1`` stores liquid-water mass;
       ``2`` stores liquid-water mass and droplet number.
     - ``1`` or ``2``
     - ``1``
   * - ``erf.sbm_cloud_rain_split``
     - Interior bin index separating projected cloud water from projected rain
       water. Bins below the index contribute to ``qc`` and bins at or above
       it contribute to ``qr``.
     - Integer satisfying
       :math:`0 < s < N_{\mathrm{bins}}`
     - ``N_bins / 2`` using integer division
   * - ``erf.sbm_edges``
     - Spectral bin edges in individual-particle liquid-water mass [kg].
       Values must be finite, nonnegative, strictly increasing, and
       numerically well separated. When supplied, the array length determines
       the number of bins.
     - List of :math:`N_{\mathrm{bins}}+1` real values
     - Log-spaced from :math:`10^{-18}` to :math:`10^{-12}` kg
   * - ``erf.sbm_pivots``
     - Representative particle mass [kg] for each bin. Each pivot must be
       finite, positive, and lie inside its bin. With explicit edges and no
       pivots, ERF uses geometric-mean pivots.
     - List of :math:`N_{\mathrm{bins}}` positive real values
     - Geometric mean of adjacent edges
   * - ``erf.sbm_fixture_initial_state``
     - Spatially uniform authoritative spectral state. A 1M state contains all
       bin mass densities [kg m^-3]. A 2M state contains all mass densities
       followed by all number densities [m^-3]. Two-moment states must satisfy
       the bin realizability constraints.
     - :math:`N_{\mathrm{bins}}` values for 1M or
       :math:`2N_{\mathrm{bins}}` values for 2M
     - All zero
   * - ``erf.sbm_fixture_initial_state_xhi``
     - A second test state, as ``erf.sbm_fixture_initial_state``, for the
       cells in the upper half of the domain in x.
     - As ``erf.sbm_fixture_initial_state``
     - None
   * - ``erf.sbm_particle_mixing``
     - Particle mixing policy. ``HostPassiveScalar`` mixes the spectrum with
       ERF's Smagorinsky or Deardorff LES scalar eddy diffusivity;
       ``ConstantReference`` with constant kinematic diffusivities. One or two
       levels, constant- or stretched-z mesh. An ``Inflow`` face mixes with its
       ``sbm_inflow_z`` spectrum, an ``inflow_outflow`` face only where the
       carrier enters, and outflow and wall faces carry no mixing.
     - ``None``, ``ConstantReference``, ``HostPassiveScalar``
     - ``None``
   * - ``erf.sbm_particle_mixing_kh``, ``erf.sbm_particle_mixing_kv``
     - Horizontal and vertical kinematic diffusivities [m^2 s^-1] of
       ``ConstantReference``; any other policy rejects a nonzero value.
     - Real :math:`\ge 0`
     - ``0``
   * - ``erf.sbm_particle_mixing_terrain_qualification``
     - Qualification only: allow particle mixing on a single-level static
       terrain-fitted mesh, whose operator has not passed its release gates.
     - Boolean
     - ``false``
   * - ``erf.sbm_budget_check``
     - After every coarse step, check that the composite spectral inventory
       changed only by that step's accepted transfer through the physical
       faces; print ``SBM_BUDGET`` lines and abort beyond the roundoff bound.
       Requires ``erf.moisture_model = SBM``.
     - Boolean
     - ``false``
   * - ``<face>.sbm_inflow_z``
     - Constant spectrum entering through an ``Inflow`` or ``inflow_outflow``
       face, one value per component per kilogram of dry air, in the order of
       ``erf.sbm_fixture_initial_state``. Required on every such face and
       rejected on any other; ``<face>.density`` must also be given, except in
       anelastic and pseudo-incompressible runs, where it must be omitted.
     - One value per spectral component
     - None

.. note::

   ``erf.sbm_pivots`` is meaningful as a user input only when explicit
   ``erf.sbm_edges`` are also supplied. If edges are omitted, ERF generates
   both the default edges and their pivots.

   If an explicit first bin begins at zero, its geometric-mean pivot is also
   zero and is invalid because SBM requires a positive pivot. Supply an
   explicit positive pivot inside that bin.

The automatically generated spectral grid and the example initial states are
qualification defaults rather than recommended atmospheric discretizations.
See :ref:`sec:SpectralBinMicrophysics` for the full interpretation of these
inputs.

.. _inputs-radiation:

Radiation
=========

ERF offers two radiation model options: the RRTMGP library for full radiative transfer calculations,
and a two-stream radiation model for idealized and intermediate-complexity studies. This section
describes both models and their runtime configuration.

RRTMGP Radiation Model
----------------------

ERF allows for radiative heating computations with RRTMGP, in one of two implementations
chosen by ``erf.rrtmgp_backend``: ERF's AMReX port (``amrex``), which needs neither Kokkos
nor the RRTMGP library, or the RRTMGP library's Kokkos classes (``kokkos``). The two give the
same answers bit for bit except in the SW: ``amrex`` limits each layer's direct-beam
reflectance and transmittance to be non-negative and to sum to at most the part of the beam
the layer does not transmit unscattered, as the Fortran rte-rrtmgp does, and the Kokkos
kernel does not. This changes the SW fluxes by about 1e-10 relative. In single precision (``PRECISION = FLOAT`` /
``ERF_PRECISION=SINGLE``) only ``amrex`` is allowed: the RRTMGP library's minor-gas
scaling overflows there, so ``kokkos`` and ``both`` abort.

The AMReX backend is in every build with netCDF, which it uses to read the lookup tables:
with cmake, ``-DERF_ENABLE_NETCDF:BOOL=ON``; with gmake, ``USE_NETCDF = TRUE``.

The Kokkos backend also needs, with cmake, ``-DERF_ENABLE_RRTMGP:BOOL=ON`` and
``-DERF_ENABLE_HDF5:BOOL=ON`` (see **ERF/Build/cmake_with_radiation.sh**), or with gmake
``USE_RRTMGP = TRUE`` in the GNUmakefile. Kokkos is initialized at run time only when it is used.

Notes
-----

-  | A rule of thumb for the radiation update frequency is 1 min per km of grid spacing (e.g., every 10 min on a 10-km grid)

-  | For idealized studies, constant latitude/longitude may be specified through **erf.rad_cons_lat**
   | and **erf.rad_cons_lon**.

-  | **Multilevel/AMR with WRF initialization**: When initializing multilevel simulations from WRF input files
   | (``erf.init_type = WRFInput``), radiation computations depend on the vertical extent of each refinement level.
   | Finer levels that extend to the model top (or match the vertical extent of level 0) compute radiation normally.
   | For finer levels that do not extend to the same height as level 0, heating rates and radiation fluxes are
   | interpolated from the parent coarse level rather than computed directly, since the radiative transfer solver
   | requires a complete atmospheric column. ERF automatically detects this configuration and applies the appropriate
   | method. Full radiation calculations on such partial-column refinement levels are subject to ongoing development work.



List of Parameters
------------------


+---------------------------------------+----------------------------------------------------------+--------------------+------------------------------------+
| Parameter                             | Definition                                               | Acceptable Values  | Default / Notes                    |
+=======================================+==========================================================+====================+====================================+
| **erf.radiation_model**               | which radiation model to use; ``Simple`` is a prescribed | None, RRTMGP,      | None                               |
|                                       | cooling/heating profile with no radiative transfer,      | Simple, TwoStream  |                                    |
|                                       | ``RRTMGP`` is the full radiative transfer solver,        |                    |                                    |
|                                       | ``TwoStream`` the gray two-stream solver (see below)     |                    |                                    |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------------------------+
| **erf.rad_nvar**                      | Size of block memory allocation                          | Integer > 0        | 12                                 |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------------------------+
| **erf.rad_t_sfc**                     | Absolute surface temperature [K] where no land-surface   | Real > 0           | Required (RRTMGP and TwoStream)    |
|                                       | model or surface layer supplies one. With the two-stream |                    |                                    |
|                                       | model and erf.radiation.seb_prognostic_enable it starts  |                    |                                    |
|                                       | the skin temperature; it is not tested against           |                    |                                    |
|                                       | [seb_prognostic_t_min_k, seb_prognostic_t_max_k]         |                    |                                    |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------------------------+
| **erf.rad_freq_in_steps**             | Radiation update frequency (steps)                       | Integer >= 1       | 1                                  |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------------------------+
| **erf.rad_ncol_chunk**                | Columns per RRTMGP kernel launch. Controls peak GPU      | Integer >= 1       | 1024. Lower values reduce peak GPU |
|                                       | memory by processing radiation in batches of this size.  |                    | memory; higher values reduce       |
|                                       |                                                          |                    | kernel launch overhead.            |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------------------------+
| **erf.rrtmgp_backend**                | The implementation of RRTMGP: ``amrex``, ERF's AMReX     | amrex, kokkos,     | kokkos when built with             |
|                                       | port, which needs neither Kokkos nor the RRTMGP library  | both               | ``USE_RRTMGP = TRUE`` in double    |
|                                       | and is in every build with netCDF; ``kokkos``, the       |                    | precision, otherwise amrex.        |
|                                       | RRTMGP library's Kokkos classes, which needs             |                    | Single precision allows only amrex |
|                                       | ``USE_RRTMGP = TRUE``; or ``both``, which runs the two,  |                    |                                    |
|                                       | keeps the Kokkos answer, checks that their lookup        |                    |                                    |
|                                       | tables are the same and prints, after each radiation     |                    |                                    |
|                                       | update, the largest relative difference of the SW and    |                    |                                    |
|                                       | LW outputs. The two agree bit for bit except for about   |                    |                                    |
|                                       | 1e-10 relative in the SW: ``amrex`` limits each layer's  |                    |                                    |
|                                       | direct-beam reflectance and transmittance (see above),   |                    |                                    |
|                                       | and the Kokkos kernel does not.                          |                    |                                    |
|                                       | Kokkos is initialized only for ``kokkos`` and ``both``.  |                    |                                    |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------------------------+
| **erf.rrtmgp_timing**                 | Print the time each radiation update spends in the SW    | Boolean            | false; ``both`` always prints them |
|                                       | and LW, and in the clear-sky heating rates of the        |                    |                                    |
|                                       | datalog (rank 0)                                         |                    |                                    |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------------------------+
| **erf.rad_write_fluxes**              | Write radiation fluxes to plotfiles                      | Boolean            | false                              |
|                                       | named ``plt_rad_lev<L>_<step>``, one single-level        |                    |                                    |
|                                       | plotfile per level; a fine-level file covers only that   |                    |                                    |
|                                       | level's refined region.                                  |                    |                                    |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------------------------+
| **erf.rad_do_subcol_sampling**        | Enable MCICA subcolumn sampling with maximum-random      | Boolean            | true                               |
|                                       | cloud overlap. If false, every layer with nonzero        |                    |                                    |
|                                       | radiative cloud fraction is treated as overcast in all   |                    |                                    |
|                                       | g-points (no partial cloudiness), with the in-cloud      |                    |                                    |
|                                       | condensate (grid mean divided by cloud fraction) spread  |                    |                                    |
|                                       | over the whole layer. That is exact for the binary (0 or |                    |                                    |
|                                       | 1) cloud fraction, but overstates the cloud optical      |                    |                                    |
|                                       | depth by 1/(cloud fraction) for a fractional one, such   |                    |                                    |
|                                       | as SHOC's (``erf.rad_cloud_fraction``).                  |                    |                                    |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------------------------+
| **erf.rad_cloud_fraction**            | The cloud fraction RRTMGP sees. ``binary``: 1 where      | binary, shoc       | shoc where SHOC is the level's PBL |
|                                       | there is cloud water or ice, 0 elsewhere. ``shoc``: 1    |                    | scheme and                         |
|                                       | where there is ice, as in ``binary``, and elsewhere      |                    | erf.rad_do_subcol_sampling is      |
|                                       | SHOC's liquid cloud fraction, raised where needed to     |                    | true, otherwise binary             |
|                                       | hold all the cloud water at the 0.005 kg/kg in-cloud     |                    |                                    |
|                                       | cap; it needs SHOC as the PBL scheme and                 |                    |                                    |
|                                       | ``erf.rad_do_subcol_sampling = true``. One value is for  |                    |                                    |
|                                       | the SHOC levels of the hierarchy (``binary`` elsewhere), |                    |                                    |
|                                       | or one may be given per level. Radiation runs before     |                    |                                    |
|                                       | SHOC within a step, so it sees SHOC's fraction from the  |                    |                                    |
|                                       | previous step. A restart reads that fraction from the    |                    |                                    |
|                                       | checkpoint, and a regrid keeps it where the old grids    |                    |                                    |
|                                       | cover the new ones; radiation uses the binary one before |                    |                                    |
|                                       | SHOC's first step on a level, and in cells a regrid      |                    |                                    |
|                                       | added to it, until SHOC has run there.                   |                    |                                    |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------------------------+
| **erf.rad_orbital_year**              | Fixed orbital year for zenith calcs                      | Integer            | < 0 uses timestamp year            |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------------------------+
| **erf.rad_orbital_eccentricity**      | Override orbital eccentricity                            | Real               | < 0 uses computed value            |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------------------------+
| **erf.rad_orbital_obliquity**         | Override orbital obliquity [degrees]                     | Real               | < 0 uses computed value            |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------------------------+
| **erf.rad_orbital_mvelp**             | Override mean longitude of perihelion [degrees]          | Real               | < 0 uses computed value            |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------------------------+
| **erf.rad_cons_lat**                  | Constant latitude [degrees N] for idealized cases        | Real               | 39.809860                          |
|                                       | (RRTMGP and TwoStream)                                   |                    |                                    |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------------------------+
| **erf.rad_cons_lon**                  | Constant longitude [degrees E] for idealized cases       | Real               | -98.555183                         |
|                                       | (RRTMGP and TwoStream)                                   |                    |                                    |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------------------------+
| **erf.fixed_total_solar_irradiance**  | Fixed total solar irradiance (TOA) [W/m^2] (RRTMGP and   | Real >= 0          | < 0 disables: 1360.9 W/m^2 times   |
|                                       | TwoStream)                                               |                    | the Earth-Sun factor of the date   |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------------------------+
| **erf.fixed_solar_zenith_angle**      | Cosine of the solar zenith angle (``mu0``), applied to   | Real in (0, 1]     | <= 0 disables: the sun follows     |
|                                       | every column (RRTMGP and TwoStream)                      |                    | start_datetime                     |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------------------------+
| **erf.co2vmr**                        | CO2 volume mixing ratio                                  | Real               | 388.717e-6                         |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------------------------+
| **erf.o3vmr**                         | O3 volume mixing ratio: one value for the whole column,  | Real or list       | 3.0e-8 at every layer (a           |
|                                       | or nlay values (one per layer), where nlay is the        |                    | near-surface value; a warning is   |
|                                       | number of vertical cells of the level. A list must fit   |                    | printed when it is used)           |
|                                       | every level that runs radiation: a list sized for level  |                    |                                    |
|                                       | 0 aborts on a level refined in z                         |                    |                                    |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------------------------+
| **erf.n2ovmr**                        | N2O volume mixing ratio                                  | Real               | 323.141e-9                         |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------------------------+
| **erf.covmr**                         | CO volume mixing ratio                                   | Real               | 1.0e-7                             |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------------------------+
| **erf.ch4vmr**                        | CH4 volume mixing ratio                                  | Real               | 1807.851e-9                        |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------------------------+
| **erf.o2vmr**                         | O2 volume mixing ratio                                   | Real               | 0.209448                           |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------------------------+
| **erf.n2vmr**                         | N2 volume mixing ratio                                   | Real               | 0.7906                             |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------------------------+
| **erf.rad_do_aerosol**                | Enable aerosol forcing in radiation (not yet supported;  | Boolean            | false                              |
|                                       | true aborts)                                             |                    |                                    |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------------------------+
| **erf.rad_extra_clnclrsky_diag**      | Extra clean and clear-sky diagnostics                    | Boolean            | false                              |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------------------------+
| **erf.rad_extra_clnsky_diag**         | Extra clean-sky diagnostics                              | Boolean            | false                              |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------------------------+
| **erf.rrtmgp_file_path**              | Path to RRTMGP data files                                | String             | "."                                |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------------------------+
| **erf.rrtmgp_coeffs_sw**              | Shortwave k-distribution file                            | String             | rrtmgp-data-sw-g224-2018-12-04.nc  |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------------------------+
| **erf.rrtmgp_coeffs_lw**              | Longwave k-distribution file                             | String             | rrtmgp-data-lw-g256-2018-12-04.nc  |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------------------------+
| **erf.rrtmgp_cloud_optics_sw**        | Shortwave cloud optics file                              | String             | rrtmgp-cloud-optics-coeffs-sw.nc   |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------------------------+
| **erf.rrtmgp_cloud_optics_lw**        | Longwave cloud optics file                               | String             | rrtmgp-cloud-optics-coeffs-lw.nc   |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------------------------+
| **erf.four_stream_radiation**         | use the four-stream radiation approximation              | Boolean            | false                              |
+---------------------------------------+----------------------------------------------------------+--------------------+------------------------------------+

Notes
=====

- ``erf.fixed_solar_zenith_angle`` is passed directly as ``mu0`` (cosine of the zenith angle).
- If ``erf.rad_orbital_year`` is negative, the orbital year is taken from the simulation timestamp.
  This is keyed off the value itself, not off whether the input was specified.
- When orbital parameters are negative, values are computed from the orbital year.  Each of
  ``erf.rad_orbital_eccentricity``, ``erf.rad_orbital_obliquity`` and ``erf.rad_orbital_mvelp``
  is honored independently, so specifying one does not change how the others are obtained.
- With ``erf.radiation.seb_enable`` (or ``seb_diagnostic_enable`` or ``seb_prognostic_enable``),
  RRTMGP drives the force-restore ground (:ref:`sec:RRTMGPForceRestoreGround`), and the ground is
  RRTMGP's lower boundary; ``erf.radiation.seb_use_radiation_fluxes`` must then be true. The
  ground reads the ``erf.radiation.seb_*`` inputs, ``erf.rad_t_sfc`` as its starting skin,
  ``erf.rad_cons_lat`` (in [-90, 90]),
  ``erf.radiation.surface_albedo_sw`` (in [0, 1], default 0.3) and
  ``erf.radiation.surface_emissivity_lw`` (in [0, 1], default 0.99); a value outside its range
  stops the run. ``erf.radiation.surface_albedo_sw_diffuse``,
  ``erf.radiation.seb_albedo_sun_angle``, a land-surface, urban or surface
  model, and the topographic correction stop the run with the ground. The ground holds the
  down fluxes between RRTMGP calls and forms its net radiation at every step.

The lookup data may be downloaded as a package from `here <https://doi.org/10.22002/ppv8a-4q131>`_.
The k-distribution files are also shipped with the RRTMGP submodule in
``Submodules/RRTMGP/rrtmgp/data``, and the cloud optics files in
``Submodules/RRTMGP/extensions/cloud_optics``.

All four files are expected in the single directory named by ``erf.rrtmgp_file_path``, which
is resolved relative to the run directory (not to the location of the inputs file). ERF checks
for them while constructing the radiation interface and aborts with a message listing the
directory and any missing file, so a mis-set path is reported at startup rather than as a
netCDF "No such file or directory" error.

.. note::

   Using RRTMGP requires ``USE_RRTMGP=TRUE`` at build time. See :ref:`sec:building` for build instructions.


.. _inputs-topographic-radiation:

Topographic shading and slope radiation
---------------------------------------

RRTMGP and TwoStream can account for terrain or height-map immersed buildings
blocking direct sunlight, and for the angle at which sunlight strikes a sloping
terrain surface. Terrain shading and slope radiation require
``erf.terrain_type = StaticFittedMesh``; building shading requires
``erf.buildings_type = ImmersedForcing`` with ``eb2.geometry = terrain``.
They use the finalized terrain heights, map factors, and grid orientation,
including for ``erf.init_type = WRFInput`` and ``Metgrid``. No additional WPS
shading fields are required. Simple radiation and moving or immersed terrain
are not supported by these options.

The correction reaches SLM, Noah-MP, and the force-restore ground
(``erf.radiation.seb_enable`` with no land-surface model). With TwoStream, the
options require one of the three. With the force-restore ground, under either
radiation model, ``erf.topo_shading`` and ``erf.slope_rad`` require
``erf.radiation.seb_use_radiation_fluxes = true`` (and, with TwoStream,
``erf.radiation.sw_enabled = true``), and ``erf.if_building_shading``
is refused: with TwoStream, immersed buildings shade that ground through
``erf.ibseb.two_stream_buildings``; with RRTMGP, building shadows on that ground are
not supported. A TwoStream nest on the ground whose
boxes do not span the column takes its parent's radiation, which the correction
does not reach; ERF stops when that level is made (at the start, at a restart or at a
regrid). With SLM or Noah-MP the correction reaches the land model; a force-restore ground
run beside either on the TwoStream sweep's shortwave is not corrected, and ERF prints a
NOTE saying so at start-up.

All corrections are disabled by default. Enable ``erf.topo_shading`` to cast
terrain shadows, ``erf.if_building_shading`` to cast immersed-building shadows,
and ``erf.slope_rad`` to account for terrain slope.

.. list-table:: Topographic radiation controls
   :header-rows: 1
   :widths: 30 50 20

   * - Parameter
     - Definition
     - Default
   * - ``erf.topo_shading``
     - Boolean; remove the direct beam where resolved terrain blocks the sun.
     - ``false``
   * - ``erf.if_building_shading``
     - Boolean; remove the direct beam where resolved immersed building heights
       block the sun. It is independent of terrain shading.
     - ``false``
   * - ``erf.slope_rad``
     - Boolean; project the horizontal direct-beam flux onto the terrain normal.
     - ``false``
   * - ``erf.shadlen``
     - Maximum horizontal terrain-search distance toward the sun, in meters;
       must be positive and finite.
     - ``25000`` (25 km)
   * - ``erf.shading_update_interval``
     - For TwoStream only, physical time in seconds between ray-traced shadow-mask
       updates. A value of zero (the default) updates on every TwoStream sweep.
       The slope and direct-flux corrections still use the current sweep every step.
       A nonzero cache interval is not restart-bitwise: its uncheckpointed mask is
       refreshed at restart time.
     - ``0`` s
   * - ``erf.fixed_solar_azimuth_angle``
     - Degrees clockwise from geographic north in ``[0, 360)``. Required with
       a positive ``erf.fixed_solar_zenith_angle`` when either correction is
       enabled; requires a positive fixed zenith cosine in turn.
     - Unset; use the astronomical sun.

The shading and slope switches are independent. If terrain and building shadows
overlap, the direct beam is removed once. Building heights do not participate in
the terrain-slope correction. For example, add the following
to a configured RRTMGP or TwoStream case on static fitted terrain:

.. code-block:: text

   erf.topo_shading = true
   erf.slope_rad = true
   erf.if_building_shading = true
   erf.shadlen = 25000
   erf.rad_freq_in_steps = 1
   amr.no_box_split_dir = 2

The search includes terrain and resolved building heights on other MPI ranks
and periodic images within ``erf.shadlen``. It stops at a nonperiodic domain
boundary. An occluder farther away than the search distance cannot cast a
shadow on the target cell. Increasing the distance increases the search-cache
size and work.
Horizontal column boxes must be disjoint; ``amr.no_box_split_dir = 2`` is the
ERF default and satisfies this requirement.

**Update timing.** With RRTMGP, the shadow mask and slope correction update
at ``erf.rad_freq_in_steps`` (default ``1``). Both are held between radiation
updates; there is no separate shadow-update interval. With TwoStream, the
ray-traced terrain and building masks update every
``erf.shading_update_interval`` seconds (default zero, meaning every
sweep), while slope incidence and the corrected surface forcing update every
sweep. A transition between no direct beam and direct sunlight refreshes the
TwoStream masks immediately at the level scale. With per-column latitude and
longitude, a column whose local sunrise follows the level-wide transition uses
the cached mask until the next scheduled refresh. A nonzero cache interval is
not restart-bitwise because the cached mask is not checkpointed and is refreshed
at restart time. For the astronomical sun, RRTMGP ray direction and slope incidence use
the midpoint of the upcoming radiation interval. Use a shorter interval to
resolve moving shadows. Raw surface forcing is not checkpointed. After a
restart or a level regrid, a full-column level with missing raw forcing runs
RRTMGP on its next step even if that step is outside the regular radiation
schedule. For
``erf.rad_freq_in_steps > 1``, this can make a restarted run differ bitwise
from an uninterrupted run and can add RRTMGP calls after regridding. The
forced call still averages the zenith cosine over the full radiation interval,
even when the next scheduled update is sooner. A fine level built with
``erf.interp_atmos_from_coarse`` on its first step, or a nested patch that
cannot run RRTMGP, instead interpolates its parent's radiation forcing and
uses the parent's radiation time for its own terrain correction.

For a fixed sun 10 degrees above the eastern horizon, also set:

.. code-block:: text

   erf.fixed_solar_zenith_angle = 0.17364817766693033
   erf.fixed_solar_azimuth_angle = 90

Despite its name, ``fixed_solar_zenith_angle`` is a **cosine**, here
``sin(10 degrees)``. The azimuth is geographic: 0 is north, 90 east, 180 south,
and 270 west. Omit both fixed-sun parameters to use the date, time, latitude,
and longitude.

Only direct surface shortwave is corrected. Diffuse shortwave, longwave, the
solar zenith cosine supplied to land models, and atmospheric radiation fluxes
and heating retain their column-solver values. Noah-MP receives corrected
broadband shortwave; SLM receives corrected visible and near-infrared direct
components. See :ref:`sec:TopographicRadiation` for the equations and
approximations, and :ref:`sec:Plotfile2DTopographicRadiation` for mask and flux
outputs and a visualization example.

.. _sec:RadiationDatalog:

Radiation Profile Log
---------------------

When ``erf.rad.datalog`` names a file and ``erf.profile_rad_int`` is positive, the RRTMGP and
Simple radiation models append planar-averaged profiles on level 0 to that file every
``erf.profile_rad_int`` steps. A new file starts with a header of lines beginning with ``#``
that names the columns. A run that appends to an existing file, such as a restart, does not
write the header again.

Each output is a block of ``nz + 2`` rows, where ``nz`` is the number of cells in z:

#. the surface face, with ``z_agl`` = 0,

#. the ``nz`` cell centers, from bottom to top,

#. the top-of-atmosphere face.

``z_agl`` is the height above ground, averaged over the plane. With terrain it is the average
over columns of the height above the local surface. On the cell-center rows each flux is the
average of its values on the lower and upper faces of the cell; on the two face rows the fluxes
are the values on those faces. Heating rates exist only at cell centers and are written as
``nan`` on the face rows, which ``numpy.loadtxt`` and gnuplot read as missing values.

The RRTMGP log has the following columns:

#. Time, ``time`` (s)

#. Height above ground, ``z_agl`` (m)

#. All-sky shortwave and longwave heating rates, ``sw_heating`` and ``lw_heating``, as
   potential temperature tendencies (K/s)

#. All-sky fluxes ``sw_flux_up``, ``sw_flux_dn``, ``sw_flux_dn_dir``, ``lw_flux_up`` and
   ``lw_flux_dn`` (W/m\ :sup:`2`)

#. Cosine of the solar zenith angle, ``mu0``; it does not vary with height

#. Clear-sky shortwave and longwave heating rates, ``sw_clrsky_heating`` and
   ``lw_clrsky_heating``, as potential temperature tendencies (K/s)

#. Clear-sky fluxes ``sw_clrsky_flux_up``, ``sw_clrsky_flux_dn``, ``sw_clrsky_flux_dn_dir``,
   ``lw_clrsky_flux_up`` and ``lw_clrsky_flux_dn`` (W/m\ :sup:`2`)

#. Clean-sky fluxes ``sw_clnsky_flux_*`` and ``lw_clnsky_flux_*``, in the same order
   (W/m\ :sup:`2`); 0 unless ``erf.rad_extra_clnsky_diag = true``

#. Clean-clear-sky fluxes ``sw_clnclrsky_flux_*`` and ``lw_clnclrsky_flux_*``, in the same
   order (W/m\ :sup:`2`); 0 unless ``erf.rad_extra_clnclrsky_diag = true``

The Simple log has the following columns:

#. Time, ``time`` (s)

#. Height above ground, ``z_agl`` (m)

#. Net upward longwave flux, ``lw_flux_net`` (W/m\ :sup:`2`)

#. Longwave heating rate, ``lw_heating``, as a potential temperature tendency (K/s)


Two-Stream Radiation Model
---------------------------

The two-stream radiation model is a simplified but physically-consistent radiative transfer solver
suitable for idealized and process studies. It includes Beer-Lambert shortwave direct-beam attenuation,
Meador-Weaver (1980) two-stream diffuse/scattering approximation, gray-gas longwave two-stream
(Toon et al. 1989), prescribed and prognostic cloud optical depth, bulk aerosol/turbidity effects,
time-varying solar geometry based on astronomical calculations, heterogeneous/LSM-coupled surface
albedo and emissivity, dynamic moisture-dependent optical depth, PBL coupling, and an optional
Simplified Surface Energy Balance (SEB) module (diagnostic + prognostic force-restore) for surface
temperature and moisture evolution. Select this model via ``erf.radiation_model = TwoStream``;
the other values are ``None``, ``RRTMGP`` and ``Simple``, so exactly one radiation model runs.

The model runs on a refined hierarchy. A level that carries complete atmospheric columns sweeps
them itself; a level whose grids stop short of the domain top or bottom -- a nested patch -- has
its heating rates and fluxes interpolated from its parent, as they are for RRTMGP. Set
``amr.refine_whole_domain_dir = 2`` if you would rather every refinement patch span :math:`z` and
be solved on its own. The requirement is per box -- the sweep needs a whole column inside one box
-- so a level tagged at different heights in different horizontal regions is interpolated too,
not just one that stops below the domain top. The only refusal is on level 0, which has no parent
to interpolate from: a box there that does not span :math:`z` means grids decomposed in the
vertical, which ERF's default ``amr.no_box_split_dir = 2`` already prevents. The surface energy balance runs on every level. ``erf.radiation.seb_prognostic_enable`` -- which
evolves the surface temperature that the longwave boundary condition reads -- may be combined
with ``amr.max_level > 0``: a new level's surface state is interpolated from its parent, the
fine levels' state is averaged down after they advance (under ``erf.coupling_type = TwoWay``),
and a regrid keeps what the surface had reached. A level whose boxes do not span
the domain in :math:`z` takes its radiation from its parent. When all of its boxes start on the
ground (and there is no ``erf.ibseb.two_stream_buildings`` and no land-surface model), its balance still runs, with net fluxes
formed from the parent's downwelling and the level's own albedo, emissivity and skin, and its
state is averaged down. Any other such level evolves no surface of its own and is not averaged
down. A fine level therefore starts from its parent's
surface rather than resolving more surface structure than the coarse grid did. The fields are
written with the 2D plotfile variables ``seb_t_sfc`` and ``seb_q_sfc``.

The balance is a model of soil, so it follows the land mask (``erf.is_land``, or ``LANDMASK`` of a
``wrfinput`` or metgrid file). A water column (mask 0) keeps its :math:`T_s` and :math:`q_s`, takes
no rain, runoff or drainage, and is left out of the means and residuals the balance reports. A
building's column (mask 2) is land. The sweep's longwave boundary on a water column is the surface
layer's sea surface temperature, and without a z-low surface layer the scalar ``erf.rad_t_sfc``.
The run prints one line for each level that has water columns, and names which of the two it uses.
The line is printed once per set of grids. The balance, the average-down and the fill of a new
level read the mask itself each time, so they follow a mask that changes during a run.
``seb_t_sfc`` and ``seb_q_sfc`` on a water column are held values, not a state of the water: the
values the column had at the start, at the restart, or when its level was built.

With ``erf.radiation.seb_snow_enable`` a water column carries no snow, and its albedo stays the
snow-free one. Rain and snow that fall on a water column enter none of the ``seb_*_total`` fields.
The cover of ``erf.radiation.seb_snow_initial_swe_kg_m2`` is removed from a water column at the
first step and is not booked in any total; the plotfile and checkpoint written before that step
still show it there. The printed budget residuals are over land columns and stay closed. The
shortwave albedo and the longwave emissivity of a water column are still the land values of the
run; a water albedo is not part of the balance.

Between levels, where either level has a water column, a coarse land column takes the mean of the
fine land columns under it; a coarse land column over fine water only, and a coarse water column,
keep their values. The totals in kg/m^2 of a coarse column on a shore are then per unit of land
area. Whether a level has water is read from the masks at each average-down: one or two
reductions per pair of levels and coarse step.

A new fine level is filled from its parent. Where the parent column and its eight neighbors are
all land, the fine columns are interpolated with slopes, as in a run with no water. Elsewhere no
slope is used: the slope of a coarse land column on a shore would be formed with the held value of
the water column next to it. There a fine land column over a coarse land column takes the parent's
value. A fine land column over a coarse water column takes the mean of the land columns among the
parent's eight neighbors. Neighbors beyond a domain wall are left out. On a regrid, the columns
the level already had keep their own values; the fill is for the new columns. Two limits remain.
A fine land column whose parent and all eight neighbors are water has no land value to take: it
starts from the parent's held value, and the run prints the number of such columns for the level.
A fine water column under a coarse land column starts
with the land's values, including its snow and totals; the snow is removed at the first step, as
above. Both arise only where a level has its own mask. With ``wrfinput`` a level with no file of
its own takes its parent's mask, and the fill reads the mask after that: a fine column over a
coarse water column is water and keeps the parent's held value, and none is counted. A
``wrfinput`` level with its own file has its own ``LANDMASK``, and so has a metgrid level whose
file holds ``LANDMASK``. Every other level, a metgrid level with no file or with a file that
has no ``LANDMASK`` included, takes ``erf.is_land`` of its level (default 1), so a level 1 over
a level 0 of water is land unless ``erf.is_land`` says otherwise.

A run with no water column is unchanged. These runs change: a ``seb_enable`` run with
``erf.is_land = 0`` on a level, a ``seb_enable`` run whose ``wrfinput`` or metgrid ``LANDMASK``
has zeros, and a restart of such a run from a checkpoint written before this behavior (the water
columns then hold the soil values of that checkpoint). Before, the balance ran on those columns
as soil. With ``erf.radiation.seb_prognostic_enable = false``, or with a land-surface model that
owns the surface, only the reported residual changes. On a level that is water everywhere no
column is in the balance, and the means in ``radiation_diag.dat`` are written as ``nan``.

The balance removes the sensible and latent heat fluxes the ``zlo`` surface layer puts into the
air (``erf.radiation.seb_turbulent_flux_source = surface_layer``, the default), where no
land-surface model supplies them; ``seb_turbulent_flux_source = defaults`` uses the constants
``seb_hfx_default`` and ``seb_lh_default`` instead. The fluxes it used are written as ``seb_hfx``
and ``seb_lh``. With ``erf.radiation.seb_surface_layer_uses_skin = true`` the coupling runs both
ways: the surface layer also takes its land surface temperature from the balance's skin, so the
heat flux it computes responds to the skin. The net shortwave the balance absorbed at its last
update after the dycore is written as ``seb_sw_net``. With immersed-boundary buildings and
``erf.ibseb.two_stream_buildings`` (the default) the balance holds the ground under the buildings
and, with ``seb_use_radiation_fluxes``, takes the direct beam off the ground they shade
(``ibseb_ground_shadow``); see :ref:`sec:IBSEB`. The net longwave
of that update is ``seb_lw_net``. With :cpp:`erf.ibseb.ground_sky_view` the ground beside the
buildings also takes the walls' reflected light and longwave in place of the part of the sky
they cover (``ibseb_ground_wall_view``).



Two-Stream Radiation Model Parameters
-------------------------------------

The sun, the site and the surface temperature are set with the inputs the RRTMGP interface
reads (see the table above): ``erf.fixed_solar_zenith_angle`` (the cosine of the zenith angle;
leave it unset and the sun follows ``start_datetime`` over each column, at ``erf.rad_cons_lat``
and ``erf.rad_cons_lon`` or at the grid's own latitude and longitude fields),
``erf.fixed_total_solar_irradiance`` (leave it unset for 1360.9 W/m² scaled by the Earth-Sun
distance factor of the date, or the unscaled 1360.9 W/m² when the zenith angle is fixed and no
start date is known), ``erf.rad_t_sfc`` (required; with a land-surface model or a surface layer
present it is the initial value of the prognostic surface temperature when the surface energy
balance evolves one and unused otherwise; with ``erf.radiation.seb_init_skin_from_file`` the land
columns begin at the initial file's skin temperature instead, and the surface layer's potential temperature is
converted with the Exner function at the physical surface pressure diagnosed from the lowest
atmospheric cell), ``start_datetime`` and the
``erf.rad_orbital_*`` overrides. A deck that still sets one of the former two-stream-only keys
(``erf.radiation.solar_zenith``, ``erf.radiation.S0``, ``erf.radiation.surface_temp_k``,
``erf.radiation.latitude_deg``, ``erf.radiation.longitude_deg``, ``erf.radiation.day_of_year``,
``erf.radiation.time_zone_offset_hours``, ``erf.radiation.solar_geometry_dynamic_enable``,
``erf.radiation.earth_sun_distance_enable``) stops at start-up with the replacement named.
``erf.rad_freq_in_steps`` is not read: the two-stream model runs every step.

+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| Parameter                                          | Definition                                                 | Acceptable Values  | Default          |
+====================================================+============================================================+====================+==================+
| **Shortwave/Longwave Base Parameters**             |                                                            |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.sw_enabled**                       | Enable shortwave (solar) radiation computation             | Boolean            | true             |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.lw_enabled**                       | Enable longwave (thermal) radiation computation            | Boolean            | true             |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.sw_visible_fraction**              | Assumed visible fraction of gray shortwave, for SLM's      | Real in [0, 1]     | 0.5              |
|                                                    | VIS/NIR forcing and broadband surface albedo               |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.tau_per_layer**                    | Shortwave optical depth per layer                          | Real >= 0          | 0.05             |
|                                                    | (Beer-Lambert direct beam); uniform for all layers         |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.tau_lw_per_layer**                 | Longwave optical depth per layer (gray-gas two-stream);    | Real >= 0          | 1.0              |
|                                                    | uniform for all layers                                     |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.tau_model**                        | Optical depth model: ``per_layer`` (fixed tau per layer)   | "per_layer" or     | "per_layer"      |
|                                                    | or ``mass`` (from the layer mass path in both bands;       | "mass"             |                  |
|                                                    | see the sw_k*/lw_k* coefficients)                          |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.sw_kabs_dry**                      | Mass model: dry-air gray SW absorption coefficient         | Real >= 0          | 4.0e-6           |
|                                                    | [m^2/kg]                                                   |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.sw_kscat_dry**                     | Mass model: dry-air (Rayleigh) SW scattering coefficient   | Real >= 0          | 3.0e-6           |
|                                                    | [m^2/kg], omega = 1, g = 0                                 |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.sw_kabs_vapor**                    | Mass model: water-vapor gray SW absorption coefficient     | Real >= 0          | 4.0e-3           |
|                                                    | [m^2/kg]                                                   |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.sw_kext_cloud**                    | Mass model: cloud-water SW extinction coefficient [m^2/kg] | Real >= 0          | 150.0            |
|                                                    | (~1500 / r_eff[um]; 150 for r_eff = 10 um)                 |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.sw_cloud_omega**                   | Mass model: cloud-water SW single-scattering albedo        | Real [0,1]         | 0.9999           |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.sw_cloud_g**                       | Mass model: cloud-water SW asymmetry factor                | Real [-1,1]        | 0.85             |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.lw_mass_absorption_enable**        | Gray LW optical depth from the layer mass path,            | Boolean            | false            |
|                                                    | rho dz (k_dry + k_vapor qv + k_cloud qc), instead of       |                    |                  |
|                                                    | tau_lw_per_layer                                           |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.lw_kabs_dry**                      | Dry-air gray LW mass absorption coefficient [m^2/kg]       | Real >= 0          | 1.0e-4           |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.lw_kabs_vapor**                    | Water-vapor gray LW mass absorption coefficient [m^2/kg]   | Real >= 0          | 0.1              |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.lw_kabs_cloud**                    | Cloud-water LW mass absorption coefficient [m^2/kg]        | Real >= 0          | 158.0            |
|                                                    | (Stephens 1978 emissivity, 0.158 m^2/g)                    |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **Cloud Optical Depth Parameters**                 |                                                            |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.tau_profile_type**                 | Cloud optical depth profile: ``constant`` (uniform)        | "constant" or      | "constant"       |
|                                                    | or ``cloud_layer`` (height-varying)                        | "cloud_layer"      |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.cloud_base_height_m**              | Cloud layer base height [m]; only used if                  | Real               | 500.0            |
|                                                    | tau_profile_type = cloud_layer                             |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.cloud_top_height_m**               | Cloud layer top height [m]; must be >=                     | Real               | 1000.0           |
|                                                    | cloud_base_height_m                                        |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.cloud_tau_per_layer**              | Additional cloud optical depth per layer (added on top     | Real.              | 0.5              |
|                                                    | of tau_per_layer/tau_lw_per_layer within cloud layer)      |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.cloud_fraction**                   | Cloud fraction [0,1] for blending clear/cloudy columns     | Real [0,1]         | 0.0              |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **Scattering Parameters**                          |                                                            |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.single_scattering_albedo**         | Clear-sky single-scattering albedo [0,1] for SW diffuse    | Real [0,1]         | 0.0              |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.asymmetry_factor**                 | Clear-sky scattering asymmetry factor [-1,1]; 0=isotropic  | Real [-1,1]        | 0.0              |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.cloud_single_scattering_albedo**   | Cloud single-scattering albedo [0,1]; used instead of      | Real [0,1]         | 0.0              |
|                                                    | single_scattering_albedo in cloud layers                   |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.cloud_asymmetry_factor**           | Cloud scattering asymmetry factor [-1,1]; used instead     | Real [-1,1]        | 0.0              |
|                                                    | of asymmetry_factor in cloud layers                        |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **Surface Heterogeneity/Fallback Parameters**      |                                                            |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.surface_albedo_sw**                | Shortwave surface albedo [0,1] fallback (when LSM/hetero   | Real [0,1]         | 0.3              |
|                                                    | fields unavailable)                                        |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.surface_albedo_sw_diffuse**        | Shortwave surface albedo for diffuse light [0,1];          | Real               | -1.0             |
|                                                    | negative uses surface_albedo_sw for both                   |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.surface_emissivity_lw**            | Longwave surface emissivity [0,1] fallback                 | Real [0,1]         | 0.99             |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **Dynamic Optical Depth Parameters**               |                                                            |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.tau_sw_dynamic_enable**            | Enable dynamic SW optical depth diagnosis from qv/qc       | Boolean            | false            |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.tau_lw_dynamic_enable**            | Enable dynamic LW optical depth diagnosis from qv/qc       | Boolean            | false            |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.tau_sw_coeff_qv**                  | Coefficient for water vapor contribution to SW tau         | Real               | 0.0              |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.tau_sw_coeff_qc**                  | Coefficient for cloud liquid water contribution to SW      | Real               | 0.0              |
|                                                    | tau                                                        |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.tau_lw_coeff_qv**                  | Coefficient for water vapor contribution to LW tau         | Real               | 0.0              |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.tau_lw_coeff_qc**                  | Coefficient for cloud liquid water contribution to LW      | Real               | 0.0              |
|                                                    | tau                                                        |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **Prognostic Cloud Fraction Parameters**           |                                                            |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.cloud_fraction_prog_enable**       | Enable prognostic cloud fraction diagnosis from RH/qc      | Boolean            | false            |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.cloud_fraction_rh_min**            | Minimum RH threshold for cloud fraction ramp [0,1]         | Real [0,1]         | 0.0              |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.cloud_fraction_rh_max**            | Maximum RH threshold for cloud fraction saturation [0,1]   | Real [0,1]         | 1.0              |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.cloud_fraction_qc_scale**          | Cloud water [kg/kg] at which the qc term alone saturates   | Real > 0           | 1.0e-3           |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **Aerosol/Turbidity Parameters**                   |                                                            |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.aerosol_enable**                   | Enable prescribed bulk aerosol optical depth               | Boolean            | false            |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.aerosol_profile_type**             | Aerosol profile type: ``constant``, ``exponential``, or    | "constant",        | "constant"       |
|                                                    | ``table``                                                  | "exponential",     |                  |
|                                                    |                                                            | "table"            |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.aerosol_tau_per_layer**            | Constant aerosol optical depth per layer                   | Real               | 0.0              |
|                                                    | (for Constantprofile)                                      |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.aerosol_tau_surface**              | Total-column aerosol optical depth at surface (for         | Real               | 0.0              |
|                                                    | Exponential profile)                                       |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.aerosol_scale_height_m**           | Scale height for exponential aerosol decay [m]             | Real               | 2000.0           |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **Simplified Surface Energy Balance (SEB) Params** |                                                            |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_enable**                       | Master switch for SEB infrastructure                       | Boolean            | false            |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_use_radiation_fluxes**         | Take the SEB net surface SW and LW fluxes from the         | Boolean            | false            |
|                                                    | two-stream sweep where the LSM does not supply them, or    |                    |                  |
|                                                    | from RRTMGP's held down fluxes; must be true with RRTMGP   |                    |                  |
|                                                    | and, with no land-surface model, with erf.topo_shading or  |                    |                  |
|                                                    | erf.slope_rad                                              |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_turbulent_flux_source**        | Source of the SEB sensible (H) and latent (LE) heat        | surface_layer,     | surface_layer    |
|                                                    | fluxes where no land-surface model supplies them:          | defaults           |                  |
|                                                    | ``surface_layer`` takes the fluxes the zlo surface layer   | (case-insensitive, |                  |
|                                                    | applies to the air (as ``sensible_heat_flux`` and          | underscores        |                  |
|                                                    | ``latent_heat_flux``), so the ground loses what the air    | ignored)           |                  |
|                                                    | gains; ``defaults`` takes seb_hfx_default and              |                    |                  |
|                                                    | seb_lh_default. ``surface_layer`` uses the surface         |                    |                  |
|                                                    | layer whenever its flux field exists: a zlo surface        |                    |                  |
|                                                    | layer with any diffusion or closure, not on EB terrain,    |                    |                  |
|                                                    | and for LE a moisture model. An adiabatic surface layer    |                    |                  |
|                                                    | has a zero flux, so H = 0 there; ERF warns when a          |                    |                  |
|                                                    | nonzero default is replaced. With                          |                    |                  |
|                                                    | erf.use_rotate_surface_flux only the vertical-face part    |                    |                  |
|                                                    | (cos(slope) of the flux) is removed, with a warning        |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_surface_layer_uses_skin**      | Two-way coupling: the zlo surface layer takes its land     | Boolean            | false            |
|                                                    | surface temperature from the SEB skin T_s (as a            |                    |                  |
|                                                    | potential temperature), so its heat flux responds to       |                    |                  |
|                                                    | T_s. Needs seb_prognostic_enable,                          |                    |                  |
|                                                    | seb_turbulent_flux_source = surface_layer and a surface    |                    |                  |
|                                                    | layer in surface-temperature mode (most.*_surf_temp,       |                    |                  |
|                                                    | no surf_heating_rate), not on EB terrain, without          |                    |                  |
|                                                    | erf.use_rotate_surface_flux, with no land or surface       |                    |                  |
|                                                    | model; each is checked at start-up                         |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_init_skin_from_file**          | At a fresh start the skin T_s of a land column begins      | Boolean            | false            |
|                                                    | at the skin temperature of the initial file [K]: TSK of    |                    |                  |
|                                                    | a wrfinput file, SKINTEMP of a metgrid file. A water       |                    |                  |
|                                                    | column keeps erf.rad_t_sfc. A level without a file of      |                    |                  |
|                                                    | its own takes T_s from its parent, as before; so does      |                    |                  |
|                                                    | one made later in the run, one whose ground balance does   |                    |                  |
|                                                    | not run, and one under erf.nc_low_file without             |                    |                  |
|                                                    | erf.nc_low_file_<lev>. Needs the TwoStream model,          |                    |                  |
|                                                    | seb_prognostic_enable, no land-surface, urban or           |                    |                  |
|                                                    | surface model, and the field in the file of level 0 and    |                    |                  |
|                                                    | of each finer level that takes its file's value at the     |                    |                  |
|                                                    | start; the run stops otherwise. It also stops when a       |                    |                  |
|                                                    | land value is not finite or lies outside                   |                    |                  |
|                                                    | [seb_prognostic_t_min_k, seb_prognostic_t_max_k]. Not      |                    |                  |
|                                                    | used on a restart (a NOTE says so): T_s comes from the     |                    |                  |
|                                                    | checkpoint. The restoring temperature stays the one        |                    |                  |
|                                                    | value seb_t_deep_default: a start far from it relaxes      |                    |                  |
|                                                    | toward it (the log prints the largest difference);         |                    |                  |
|                                                    | seb_init_t_deep_from_file sets it per column.              |                    |                  |
|                                                    | false: every column begins at erf.rad_t_sfc                |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_init_t_deep_from_file**        | At a fresh start the deep (restoring) temperature T_deep   | Boolean            | false            |
|                                                    | of a land column is TMN of the wrfinput file [K], the soil |                    |                  |
|                                                    | temperature at the lower boundary. A water column keeps    |                    |                  |
|                                                    | seb_t_deep_default. T_deep is then kept per column: it is  |                    |                  |
|                                                    | not reset each step, a level without a file of its own,    |                    |                  |
|                                                    | one made later in the run and one whose ground balance     |                    |                  |
|                                                    | does not run take it from the parent, with two-way         |                    |                  |
|                                                    | coupling the fine values are averaged down, and the        |                    |                  |
|                                                    | checkpoint holds it (TwoStream_TDeep). A finer level with  |                    |                  |
|                                                    | a wrfinput file of its own takes that file's TMN. Without  |                    |                  |
|                                                    | seb_deep_prognostic_enable the balance does not evolve     |                    |                  |
|                                                    | T_deep; with it TMN is the first value of the evolving     |                    |                  |
|                                                    | T_deep. Needs the TwoStream model, seb_prognostic_enable,  |                    |                  |
|                                                    | no land-surface, urban or surface model, erf.init_type =   |                    |                  |
|                                                    | WRFInput and TMN on every column of the file of level 0    |                    |                  |
|                                                    | and of each finer level that takes its file's TMN; the run |                    |                  |
|                                                    | stops otherwise. It also stops when a land value is not    |                    |                  |
|                                                    | finite or lies outside [seb_prognostic_t_min_k,            |                    |                  |
|                                                    | seb_prognostic_t_max_k]. On a restart the file is not      |                    |                  |
|                                                    | read: T_deep comes from the checkpoint, and from a         |                    |                  |
|                                                    | checkpoint without it T_deep is seb_t_deep_default (a NOTE |                    |                  |
|                                                    | says so). Keep the input set on the restart: without it    |                    |                  |
|                                                    | T_deep is seb_t_deep_default again (a NOTE says so).       |                    |                  |
|                                                    | false: T_deep is seb_t_deep_default in every column        |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_init_soil_moisture_from_file** | At a fresh start the soil water of a land column is taken  | Boolean            | false            |
|                                                    | from SMOIS of the wrfinput file [m3/m3], weighted by the   |                    |                  |
|                                                    | layer thicknesses DZS: q_s is the mean over the top        |                    |                  |
|                                                    | seb_moisture_layer_depth_m and q_deep the mean over the    |                    |                  |
|                                                    | top seb_deep_layer_depth_m (which may then be given        |                    |                  |
|                                                    | without seb_deep_prognostic_enable). A water column keeps  |                    |                  |
|                                                    | seb_q_sfc_default and seb_q_deep_default. q_deep is then   |                    |                  |
|                                                    | kept per column: it is not reset each step, a level        |                    |                  |
|                                                    | without a file of its own, one made later in the run and   |                    |                  |
|                                                    | one whose ground balance does not run take it from         |                    |                  |
|                                                    | the parent, with two-way coupling the fine values are      |                    |                  |
|                                                    | averaged down, and the checkpoint holds it                 |                    |                  |
|                                                    | (TwoStream_QDeep). A finer level with a wrfinput file of   |                    |                  |
|                                                    | its own takes that file's SMOIS. Without                   |                    |                  |
|                                                    | seb_deep_prognostic_enable q_deep keeps the file's value   |                    |                  |
|                                                    | and q_s restores toward it; with it the file's value is    |                    |                  |
|                                                    | the first value of the reservoir. Needs the TwoStream      |                    |                  |
|                                                    | model, seb_prognostic_enable, no land-surface, urban or    |                    |                  |
|                                                    | surface model, erf.init_type = WRFInput, and SMOIS and DZS |                    |                  |
|                                                    | in the file of level 0 and of each finer level that takes  |                    |                  |
|                                                    | its file's values; the run stops otherwise. It also stops  |                    |                  |
|                                                    | when the soil layers of the file do not reach              |                    |                  |
|                                                    | seb_deep_layer_depth_m, and when a land mean is not finite |                    |                  |
|                                                    | or lies outside [seb_prognostic_q_min,                     |                    |                  |
|                                                    | seb_prognostic_q_max], or above seb_soil_porosity when a   |                    |                  |
|                                                    | porosity is set (the message gives the largest such mean;  |                    |                  |
|                                                    | the porosity is one value for the domain, so give one at   |                    |                  |
|                                                    | or above it or run without the hydrology). The file's      |                    |                  |
|                                                    | values are single-precision: a mean within a relative 1e-6 |                    |                  |
|                                                    | of a bound starts at the bound. seb_surface_heat_capacity  |                    |                  |
|                                                    | from seb_soil_type is still evaluated at                   |                    |                  |
|                                                    | seb_q_sfc_default, so set that to a representative land    |                    |                  |
|                                                    | value, and the start-up checks on the two defaults still   |                    |                  |
|                                                    | apply. On a restart the file is not read: both come from   |                    |                  |
|                                                    | the checkpoint, and from a checkpoint without              |                    |                  |
|                                                    | TwoStream_QDeep q_deep is seb_q_deep_default (a NOTE says  |                    |                  |
|                                                    | so). Keep the input set on the restart: without it q_deep  |                    |                  |
|                                                    | is seb_q_deep_default again (a NOTE says so). false: every |                    |                  |
|                                                    | column begins at seb_q_sfc_default and holds               |                    |                  |
|                                                    | seb_q_deep_default                                         |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_albedo_from_file**             | The shortwave albedo of the ground of every column, land   | Boolean            | false            |
|                                                    | and water, is taken from the wrfinput file in place of the |                    |                  |
|                                                    | one value surface_albedo_sw: ALBBCK, the snow-free albedo, |                    |                  |
|                                                    | when the reader holds it, and otherwise ALBEDO, level by   |                    |                  |
|                                                    | level (the log names the one taken). The sweep and the     |                    |                  |
|                                                    | balance use it at every radiation step, for the direct and |                    |                  |
|                                                    | the diffuse beam. With seb_use_radiation_fluxes = false    |                    |                  |
|                                                    | the balance takes its net fluxes from the                  |                    |                  |
|                                                    | seb_*_flux_default inputs, and the field then acts on the  |                    |                  |
|                                                    | sweep only (a NOTE says so). With seb_snow_enable the snow |                    |                  |
|                                                    | albedo is blended onto it, and the file must then hold     |                    |                  |
|                                                    | ALBBCK. A finer level with a wrfinput file of its own      |                    |                  |
|                                                    | takes that file's field; a level without one, also one     |                    |                  |
|                                                    | made or moved by a regrid, takes the value of the coarser  |                    |                  |
|                                                    | column it lies in. The field is not averaged down. The     |                    |                  |
|                                                    | checkpoint holds it, and a restart takes it from there:    |                    |                  |
|                                                    | keep the input set on the restart. Needs the TwoStream     |                    |                  |
|                                                    | model, seb_prognostic_enable, no land-surface, urban or    |                    |                  |
|                                                    | surface model, no surface_albedo_sw_diffuse, erf.init_type |                    |                  |
|                                                    | = WRFInput and the field on every column of the file of    |                    |                  |
|                                                    | every level that has one, with every value in [0, 1]; the  |                    |                  |
|                                                    | run stops otherwise. Output: seb_albedo in the 2D          |                    |                  |
|                                                    | plotfile. false: the albedo is surface_albedo_sw in every  |                    |                  |
|                                                    | column                                                     |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_albedo_saturated**             | Shortwave albedo of the bare soil of the force-restore     | Real [0,           | not given        |
|                                                    | ground when its surface layer is saturated. When given,    | surface_albedo_sw) |                  |
|                                                    | surface_albedo_sw is the albedo of the dry soil, and at    |                    |                  |
|                                                    | every step the bare soil of each land column takes         |                    |                  |
|                                                    | min(seb_albedo_saturated + max(0.11 - 0.40 theta, 0),      |                    |                  |
|                                                    | surface_albedo_sw), with theta the liquid and frozen water |                    |                  |
|                                                    | of its surface layer (Noah-MP). With seb_vegetation_type   |                    |                  |
|                                                    | the vegetated fraction keeps surface_albedo_sw. The snow   |                    |                  |
|                                                    | of seb_snow_enable is blended onto the result. The soil    |                    |                  |
|                                                    | gets no brighter than seb_albedo_saturated + 0.11 (a NOTE  |                    |                  |
|                                                    | says so when surface_albedo_sw is above that). Water       |                    |                  |
|                                                    | columns and building footprints keep surface_albedo_sw.    |                    |                  |
|                                                    | The soil water starts from seb_q_sfc_default and restores  |                    |                  |
|                                                    | to seb_q_deep_default, both 0 unless set (a NOTE says so). |                    |                  |
|                                                    | With the TwoStream model (with sw_enabled) and with        |                    |                  |
|                                                    | RRTMGP. Needs seb_prognostic_enable and                    |                    |                  |
|                                                    | seb_use_radiation_fluxes; not with seb_albedo_from_file,   |                    |                  |
|                                                    | surface_albedo_sw_diffuse or a land-surface model; the run |                    |                  |
|                                                    | stops otherwise, and on a value out of range. Output:      |                    |                  |
|                                                    | seb_albedo in the 2D plotfile. Not given: the albedo does  |                    |                  |
|                                                    | not depend on the soil water                               |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_albedo_sun_angle**             | The snow-free albedo of the land columns for the direct    | Boolean            | false            |
|                                                    | beam depends on the height of the sun: it is the diffuse   |                    |                  |
|                                                    | albedo (surface_albedo_sw, the map of seb_albedo_from_file |                    |                  |
|                                                    | or the soil of seb_albedo_saturated) times 2.14 / (1 +     |                    |                  |
|                                                    | 1.48 mu), at most 1, with mu the cosine of the solar       |                    |                  |
|                                                    | zenith angle (Yang et al. 2008). The snow of               |                    |                  |
|                                                    | seb_snow_enable is blended onto both. Water columns and    |                    |                  |
|                                                    | building footprints keep one albedo. Needs the TwoStream   |                    |                  |
|                                                    | model with sw_enabled, seb_prognostic_enable,              |                    |                  |
|                                                    | seb_use_radiation_fluxes and surface_albedo_sw at most     |                    |                  |
|                                                    | 1/2.14 = 0.467; with seb_albedo_from_file the file must    |                    |                  |
|                                                    | hold ALBBCK (a WARNING counts its land columns above       |                    |                  |
|                                                    | 0.467); not with surface_albedo_sw_diffuse, erf.slope_rad  |                    |                  |
|                                                    | or a land-surface model; the run stops otherwise. Output:  |                    |                  |
|                                                    | seb_albedo (the diffuse albedo) and seb_albedo_dir (the    |                    |                  |
|                                                    | direct one) in the 2D plotfile. false: one albedo for the  |                    |                  |
|                                                    | direct and the diffuse light                               |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_emissivity_from_file**         | The longwave emissivity of the ground of every column,     | Boolean            | false            |
|                                                    | land and water, is taken from EMISS of the wrfinput file   |                    |                  |
|                                                    | in place of the one value surface_emissivity_lw. A         |                    |                  |
|                                                    | wrfinput file written by real.exe holds no EMISS; a wrfout |                    |                  |
|                                                    | file does. Levels, regrids, checkpoint, restart and        |                    |                  |
|                                                    | seb_use_radiation_fluxes as for seb_albedo_from_file.      |                    |                  |
|                                                    | Needs the TwoStream model, seb_prognostic_enable, no       |                    |                  |
|                                                    | land-surface, urban or surface model, erf.init_type =      |                    |                  |
|                                                    | WRFInput and EMISS on every column of the file of every    |                    |                  |
|                                                    | level that has one, with every value in [0, 1]; the run    |                    |                  |
|                                                    | stops otherwise. Output: seb_emissivity in the 2D          |                    |                  |
|                                                    | plotfile. false: the emissivity is surface_emissivity_lw   |                    |                  |
|                                                    | in every column                                            |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_surface_layer_uses_moisture**  | Two-way coupling of moisture as well: the zlo surface      | Boolean            | false            |
|                                                    | layer takes its land surface mixing ratio from the         |                    |                  |
|                                                    | balance's soil water q_s, and the balance drains q_s by    |                    |                  |
|                                                    | the LE it removes. Without seb_soil_type it is beta        |                    |                  |
|                                                    | q_sat(T_s) + (1 - beta) q_air, beta the soil-water factor  |                    |                  |
|                                                    | linear from seb_soil_moisture_wilt to                      |                    |                  |
|                                                    | seb_soil_moisture_fc. With seb_soil_type the bare soil     |                    |                  |
|                                                    | evaporates from its pore air (Noah-MP's relative humidity  |                    |                  |
|                                                    | times q_sat) through Noah-MP's bare-soil resistance, and   |                    |                  |
|                                                    | with seb_vegetation_type the canopy through its own, each  |                    |                  |
|                                                    | in series with the aerodynamic one. Needs                  |                    |                  |
|                                                    | seb_surface_layer_uses_skin, a moisture model and          |                    |                  |
|                                                    | erf.most.surf_moist; each is checked at start-up           |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_soil_moisture_wilt**           | Wilting point [m³/m³]: at or below it the soil-water       | Real, 0 <= wilt <  | 0.066 (Noah-MP   |
|                                                    | factor is 0, so no transpiration and, without              | fc                 | loam)            |
|                                                    | seb_soil_type, no evaporation (with one, the bare soil's   |                    |                  |
|                                                    | nearly dry pore air keeps its evaporation near zero). Used |                    |                  |
|                                                    | only with seb_surface_layer_uses_moisture; giving it       |                    |                  |
|                                                    | otherwise stops at start-up                                |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_soil_moisture_fc**             | Field capacity [m³/m³]: at or above it the soil-water      | Real, wilt < fc <= | 0.329 (Noah-MP   |
|                                                    | factor is 1 (potential evaporation without seb_soil_type). | 1                  | loam)            |
|                                                    | Used only with seb_surface_layer_uses_moisture or          |                    |                  |
|                                                    | seb_drainage_enable; giving it otherwise stops at start-up |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_soil_type**                    | Noah-MP soil category (STAS, as in NoahmpTable.TBL;        | Integer 1-19, 0 =  | 0                |
|                                                    | ERF_NoahMPSoilTable.H). Sets the wilting point and field   | unset              |                  |
|                                                    | capacity (WLTSMC, REFSMC; giving either of those as well   |                    |                  |
|                                                    | stops at start-up), seb_surface_heat_capacity from the     |                    |                  |
|                                                    | soil's heat capacity and conductivity at seb_q_sfc_default |                    |                  |
|                                                    | unless that is given (with                                 |                    |                  |
|                                                    | seb_heat_capacity_from_soil_water: per column from q_deep  |                    |                  |
|                                                    | at every step), with seb_surface_layer_uses_moisture the   |                    |                  |
|                                                    | bare-soil resistance and pore-air humidity (vegetation or  |                    |                  |
|                                                    | not), with seb_surface_layer_uses_skin the surface layer's |                    |                  |
|                                                    | land roughness, f_veg Z0MVT + (1 - f_veg) Z0SOIL, unless   |                    |                  |
|                                                    | erf.most.z0 is given, and with the hydrology               |                    |                  |
|                                                    | seb_soil_porosity (MAXSMC). Not 14 (water)                 |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_vegetation_type**              | Noah-MP land-use category (modified IGBP MODIS;            | Integer 1-20 but   | 0                |
|                                                    | ERF_NoahMPVegetationTable.H). The vegetated fraction       | not 13, 15-17, 20, |                  |
|                                                    | transpires through a big-leaf canopy resistance            | 0 = unset          |                  |
|                                                    | (seb_stomatal_resistance) on Noah-MP's parameters and the  |                    |                  |
|                                                    | leaf area index; the rest evaporates through Noah-MP's     |                    |                  |
|                                                    | bare-soil resistance. Needs                                |                    |                  |
|                                                    | seb_surface_layer_uses_moisture and seb_soil_type. 13,     |                    |                  |
|                                                    | 15, 16, 17 and 20 (urban, snow and ice, barren, water,     |                    |                  |
|                                                    | barren tundra) have no vegetation in the table (LAI 0 all  |                    |                  |
|                                                    | year) and stop at start-up: leave it at 0 for bare land    |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_stomatal_resistance**          | Stomatal model of the canopy resistance: jarvis (factors on| jarvis, ball_berry | jarvis           |
|                                                    | RS, Noah-MP's option 2) or ball_berry (photosynthesis and  |                    |                  |
|                                                    | humidity, Noah-MP's option 1 and its default, on VCMX25, MP|                    |                  |
|                                                    | and TMIN; ERF_BallBerry.H). Used only with                 |                    |                  |
|                                                    | seb_vegetation_type; giving it otherwise stops at start-up |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_soil_type_from_file**          | Each land column takes the soil category of the wrfinput   | Boolean            | false            |
|                                                    | file's ISLTYP in place of seb_soil_type for its surface    |                    |                  |
|                                                    | moisture: WLTSMC, REFSMC, MAXSMC, BB and SATPSI of the     |                    |                  |
|                                                    | bare-soil resistance, pore-air humidity and soil-water     |                    |                  |
|                                                    | factor. Needs seb_surface_layer_uses_moisture,             |                    |                  |
|                                                    | seb_soil_type (kept for water columns, the hydrology, the  |                    |                  |
|                                                    | heat capacity unless seb_heat_capacity_from_soil_water,    |                    |                  |
|                                                    | and the roughness), erf.init_type = WRFInput and no land-  |                    |                  |
|                                                    | surface, urban or surface model. A land column of category |                    |                  |
|                                                    | 14 (water) or outside 1-19 stops at start-up               |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_vegetation_type_from_file**    | Each land column takes the land-use category of the        | Boolean            | false            |
|                                                    | wrfinput file's IVGTYP in place of seb_vegetation_type for |                    |                  |
|                                                    | its canopy: RS, RSMAX, RGL, TOPT and HS (ball_berry:       |                    |                  |
|                                                    | VCMX25, MP and TMIN; seb_soil_under_canopy: HVT, CWPVT and |                    |                  |
|                                                    | Z0MVT); 13, 15, 16, 17                                     |                    |                  |
|                                                    | and 20 give the column no vegetation (bare ground). Needs  |                    |                  |
|                                                    | seb_surface_layer_uses_moisture, seb_vegetation_type       |                    |                  |
|                                                    | (seb_vegetation_fraction, seb_leaf_area_index and          |                    |                  |
|                                                    | seb_stem_area_index stay one                               |                    |                  |
|                                                    | value; so does the roughness unless                        |                    |                  |
|                                                    | erf.most.roughness_type_land = vegetation_table),          |                    |                  |
|                                                    | erf.init_type = WRFInput and no                            |                    |                  |
|                                                    | land-surface, urban or surface model. A land column outside|                    |                  |
|                                                    | 1-20, or a file whose MMINLU is not a MODIS table, stops at|                    |                  |
|                                                    | start-up; a file without MMINLU is read as MODIS           |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_vegetation_fraction**          | Vegetated fraction of the surface. Used only with          | Real [0,1]         | 1.0              |
|                                                    | seb_vegetation_type; giving it otherwise stops at start-up |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_leaf_area_index**              | Leaf area index [m²/m²] of the vegetation, fixed for the   | Real >= 0          | from the table   |
|                                                    | run. Default: the category's monthly values interpolated   |                    |                  |
|                                                    | to start_datetime as Noah-MP does (shifted half a year     |                    |                  |
|                                                    | when erf.rad_cons_lat < 0); without start_datetime it must |                    |                  |
|                                                    | be given. Used only with seb_vegetation_type; giving it    |                    |                  |
|                                                    | otherwise, or with seb_leaf_area_index_follows_date,       |                    |                  |
|                                                    | stops at start-up                                          |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_leaf_area_index_follows_date** | Take the leaf area index at every step of each level from  | Boolean; stops at  | false            |
|                                                    | the category's monthly table values at start_datetime plus | start-up without   |                  |
|                                                    | the level's time at the start of the step, interpolated    | the inputs it      |                  |
|                                                    | as for the default above, in place of the start-date       | needs              |                  |
|                                                    | value. Needs seb_vegetation_type and start_datetime; not   |                    |                  |
|                                                    | with seb_leaf_area_index. The 2D output                    |                    |                  |
|                                                    | seb_leaf_area_index gives the value of the next step       |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_soil_under_canopy**            | Let the soil under the canopy evaporate too, through the   | Boolean            | false            |
|                                                    | canopy air it shares with the leaves (ERF_CanopyAir.H):    |                    |                  |
|                                                    | the bare soil's resistance and pore humidity behind        |                    |                  |
|                                                    | Noah-MP's aerodynamic resistance under the canopy. The     |                    |                  |
|                                                    | stomata, jarvis or ball_berry, then take the canopy air's  |                    |                  |
|                                                    | humidity. Meant for ball_berry: over the grass of the case |                    |                  |
|                                                    | TwoStream_NoahMP_vs_ForceRestore it brings the latent heat |                    |                  |
|                                                    | closer to Noah-MP's with ball_berry and further from it    |                    |                  |
|                                                    | with jarvis, where a NOTE says so at start-up. No effect   |                    |                  |
|                                                    | where the vegetated fraction is 0.                         |                    |                  |
|                                                    | Needs seb_vegetation_type; giving it as true otherwise     |                    |                  |
|                                                    | stops at start-up. The 2D output                           |                    |                  |
|                                                    | seb_ground_evaporation_share gives the soil's share of the |                    |                  |
|                                                    | flux                                                       |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_stem_area_index**              | Stem area index [m²/m²] of the vegetation, which with the  | Real >= 0          | from the table   |
|                                                    | leaf area index (their sum counts up to 6) slows the wind  |                    |                  |
|                                                    | under the canopy. Default: the category's monthly values,  |                    |                  |
|                                                    | at the dates of seb_leaf_area_index; without a valid       |                    |                  |
|                                                    | start_datetime it must be given. Used only with            |                    |                  |
|                                                    | seb_soil_under_canopy; giving it otherwise, or with        |                    |                  |
|                                                    | seb_leaf_area_index_follows_date (the stem area index then |                    |                  |
|                                                    | follows the date too), stops at start-up                   |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_canopy_interception**          | Let the leaves hold water (Noilhan and Planton 1989, Sec.  | Boolean            | false            |
|                                                    | 5): they take the vegetated fraction of the rain and the   |                    |                  |
|                                                    | dew, the wet part evaporates at the potential rate, and    |                    |                  |
|                                                    | the water above the capacity drips to the soil. With dry   |                    |                  |
|                                                    | leaves, an upward vapor flux and no rain the answers do    |                    |                  |
|                                                    | not change. Needs seb_vegetation_type and                  |                    |                  |
|                                                    | seb_precipitation_source = microphysics; stops at start-up |                    |                  |
|                                                    | with seb_snow_enable or seb_soil_under_canopy. The water   |                    |                  |
|                                                    | and its totals are checkpointed. 2D outputs                |                    |                  |
|                                                    | seb_canopy_water, seb_wet_leaf_fraction and                |                    |                  |
|                                                    | seb_canopy_*_total                                         |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_canopy_water_capacity_kg_m2**  | Water the leaves hold per unit of leaf area [kg/m²]: the   | Real in (0, 2]     | 0.2              |
|                                                    | most water on the leaves is this times the vegetated       |                    |                  |
|                                                    | fraction times the leaf area index (their Eq. 24). Used    |                    |                  |
|                                                    | only with seb_canopy_interception; giving it otherwise     |                    |                  |
|                                                    | stops at start-up                                          |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_canopy_water_initial_kg_m2**   | Water on the leaves at the start [kg/m² of ground], the    | Real >= 0          | 0                |
|                                                    | same in every column; water above a column's capacity      |                    |                  |
|                                                    | drips to the soil in the first step, and a building        |                    |                  |
|                                                    | footprint or a water column drops it. Not read on a restart|                    |                  |
|                                                    | from a checkpoint that holds the water. Used only with     |                    |                  |
|                                                    | seb_canopy_interception; giving it otherwise stops at      |                    |                  |
|                                                    | start-up                                                   |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_diagnostic_enable**            | Enable diagnostic SEB residual computation                 | Boolean            | false            |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_prognostic_enable**            | Enable prognostic SEB surface T_s and q_s evolution        | Boolean            | false            |
|                                                    | (force-restore); runs on every level                       |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_sw_flux_default**              | Fallback SEB net shortwave flux [W/m²]                     | Real               | 0.0              |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_lw_flux_default**              | Fallback SEB net longwave flux [W/m²]                      | Real               | 0.0              |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_hfx_default**                  | Fallback SEB sensible heat flux [W/m²]; see                | Real               | 0.0              |
|                                                    | seb_turbulent_flux_source                                  |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_lh_default**                   | Fallback SEB latent heat flux [W/m²]; see                  | Real               | 0.0              |
|                                                    | seb_turbulent_flux_source                                  |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_grdflx_default**               | Fallback SEB ground heat flux [W/m²]. With                 | Real               | 0.0              |
|                                                    | seb_prognostic_enable leave it at 0: the force-restore     |                    |                  |
|                                                    | restoring term already carries the ground heat flux,       |                    |                  |
|                                                    | so a nonzero value counts it twice (a warning says so)     |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_q_sfc_default**                | Fallback SEB surface moisture, and the prognostic q_s's    | Real [0,1]         | 0.0              |
|                                                    | initial value: with seb_prognostic_enable a volumetric     |                    |                  |
|                                                    | soil water content [m³/m³] of the top                      |                    |                  |
|                                                    | seb_moisture_layer_depth_m. With                           |                    |                  |
|                                                    | seb_init_soil_moisture_from_file the value of the water    |                    |                  |
|                                                    | columns, and still the water content at which              |                    |                  |
|                                                    | seb_soil_type evaluates seb_surface_heat_capacity (not     |                    |                  |
|                                                    | with seb_heat_capacity_from_soil_water, which uses q_deep) |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_t_deep_default**               | SEB deep soil temperature [K]: fixed, or with              | Real               | 300.0            |
|                                                    | seb_deep_prognostic_enable its initial value. With         |                    |                  |
|                                                    | seb_init_t_deep_from_file the value of the water columns,  |                    |                  |
|                                                    | of a fine land column with no coarse land column next to   |                    |                  |
|                                                    | it, and of every column after a restart from a checkpoint  |                    |                  |
|                                                    | without TwoStream_TDeep. Not tested against                |                    |                  |
|                                                    | [seb_prognostic_t_min_k, seb_prognostic_t_max_k]           |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_q_deep_default**               | Deep soil moisture q_s restores to, in q_s's units. With   | Real [0,1]         | 0.0              |
|                                                    | seb_surface_layer_uses_moisture a NOTE at start-up flags a |                    |                  |
|                                                    | value below the wilting point (the default 0 dries the     |                    |                  |
|                                                    | soil over seb_moisture_restore_timescale_s). With          |                    |                  |
|                                                    | seb_deep_prognostic_enable the initial column water        |                    |                  |
|                                                    | content, at or below seb_soil_porosity. With               |                    |                  |
|                                                    | seb_init_soil_moisture_from_file the value of the water    |                    |                  |
|                                                    | columns, of a fine land column with no coarse land column  |                    |                  |
|                                                    | next to it, and of every column after a restart from a     |                    |                  |
|                                                    | checkpoint without TwoStream_QDeep; the NOTE is then not   |                    |                  |
|                                                    | printed                                                    |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_surface_heat_capacity**        | Effective surface heat capacity [J/(m²·K)]. With           | Real > 0; stops at | 2.0e4            |
|                                                    | seb_soil_type and not given: sqrt(lambda c tau / pi) / 2   | start-up if not    |                  |
|                                                    | of the soil's conductivity and heat capacity at            |                    |                  |
|                                                    | seb_q_sfc_default over seb_restore_timescale_s             |                    |                  |
|                                                    | (Deardorff). With seb_snow_ageing_enable the snow of a     |                    |                  |
|                                                    | column enters its heat capacity (Douville et al. 1995, Eq. |                    |                  |
|                                                    | 16). Not used, and giving it stops at start-up, with       |                    |                  |
|                                                    | seb_heat_capacity_from_soil_water                          |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_heat_capacity_from_soil_water**| Form the surface heat capacity of each land column at      | Boolean; stops at  | false            |
|                                                    | every step from its soil and its deep water q_deep at the  | start-up without   |                  |
|                                                    | start of the step: sqrt(lambda c tau / pi) / 2, 1 / C_G of | the inputs it      |                  |
|                                                    | Noilhan and Planton (1989) Eq. 9, with Noah-MP's           | needs or with one  |                  |
|                                                    | conductivity and heat capacity of the column's soil        | it excludes        |                  |
|                                                    | category (seb_soil_type, or with seb_soil_type_from_file   |                    |                  |
|                                                    | that of each land column), q_deep held between 0 and that  |                    |                  |
|                                                    | category's porosity. Needs seb_prognostic_enable,          |                    |                  |
|                                                    | seb_soil_type and seb_deep_prognostic_enable; not with     |                    |                  |
|                                                    | seb_surface_heat_capacity, seb_snow_enable or              |                    |                  |
|                                                    | seb_soil_freezing_enable. The 2D output                    |                    |                  |
|                                                    | seb_surface_heat_capacity gives the value of the next step |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_moisture_c1_from_soil**        | Form C1 of the surface soil water of each land column from | Boolean; stops at  | false            |
|                                                    | its soil: Noilhan and Planton (1989) Eq. 19, C1 = C1sat    | start-up without   |                  |
|                                                    | (d_s / 0.1 m) (w_sat / w)^(b/2 + 1), w = q_s held in       | the inputs it      |                  |
|                                                    | [w_wilt, w_sat], with C1sat of their Table 2 for the       | needs or with one  |                  |
|                                                    | texture of the column's soil category (seb_soil_type, or   | it excludes        |                  |
|                                                    | with seb_soil_type_from_file that of each land column) and |                    |                  |
|                                                    | Noah-MP's porosity, wilting point and b. The evaporation   |                    |                  |
|                                                    | from the soil (the soil's share of the surface layer's     |                    |                  |
|                                                    | latent heat with seb_surface_layer_uses_moisture, all      |                    |                  |
|                                                    | of it otherwise) and the rain and snow water of the        |                    |                  |
|                                                    | force-restore hydrology enter the surface layer through    |                    |                  |
|                                                    | C1, integrated over each step; the transpiration does not  |                    |                  |
|                                                    | enter the surface layer (NP89 Eq. 11; the deep reservoir   |                    |                  |
|                                                    | takes it with seb_deep_prognostic_enable, and no reservoir |                    |                  |
|                                                    | without it), whose water is bounded by the column's        |                    |                  |
|                                                    | porosity. The snow's sublimation returns to the surface    |                    |                  |
|                                                    | layer at the soil's share (taken in [0, 1]; not at all     |                    |                  |
|                                                    | with seb_snow_direct_sublimation) and, with                |                    |                  |
|                                                    | seb_deep_prognostic_enable, to the deep reservoir in full. |                    |                  |
|                                                    | With seb_soil_type_from_file and rain,                     |                    |                  |
|                                                    | seb_prognostic_q_max must be at or above the porosity of   |                    |                  |
|                                                    | each map category with C1 on land. Below w_wilt C1 is      |                    |                  |
|                                                    | held at its value there, 88 to 3144 with Noah-MP's wilting |                    |                  |
|                                                    | points at d_s = 0.1 m (NP89 Fig. 4 shows up to about 16).  |                    |                  |
|                                                    | C1 = 1 without the input. A land column of a map category  |                    |                  |
|                                                    | without a Table 2 texture (5, 13, 15-19) keeps C1 = 1 and  |                    |                  |
|                                                    | the log counts them. Needs seb_prognostic_enable and a     |                    |                  |
|                                                    | seb_soil_type with a Table 2 texture (1-4, 6-12); not with |                    |                  |
|                                                    | seb_soil_freezing_enable or a land-surface model. The 2D   |                    |                  |
|                                                    | outputs seb_moisture_c1 and seb_ground_evaporation_share   |                    |                  |
|                                                    | give C1 at q_s and the soil's share                        |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_restore_timescale_s**          | Force-restore timescale for surface temperature [s]. With  | Real > 0; stops at | 86400.0 (1 day)  |
|                                                    | seb_deep_prognostic_enable also the relaxation time of     | start-up if not    |                  |
|                                                    | seb_t_deep (Noilhan and Planton 1989, Eq. 6). The drainage |                    |                  |
|                                                    | does not use it                                            |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_moisture_layer_depth_m**       | Effective surface moisture layer depth [m]                 | Real > 0; stops at | 0.1              |
|                                                    |                                                            | start-up if not    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_moisture_restore_timescale_s** | Force-restore timescale for surface moisture [s]           | Real > 0; stops at | 86400.0 (1 day)  |
|                                                    |                                                            | start-up if not    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_prognostic_t_min_k**           | Lower bound of the prognostic surface temperature [K],     | Real; with the     | 200.0            |
|                                                    | applied after each update. With seb_prognostic_enable the  | balance > 0 and    |                  |
|                                                    | run stops unless 0 < seb_prognostic_t_min_k <              | < t_max_k          |                  |
|                                                    | seb_prognostic_t_max_k                                     |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_prognostic_t_max_k**           | Upper bound of the prognostic surface temperature [K],     | Real; with the     | 340.0            |
|                                                    | applied after each update. Checked with                    | balance > t_min_k  |                  |
|                                                    | seb_prognostic_t_min_k                                     |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_prognostic_q_min**             | Minimum clamping bound for prognostic surface moisture q_s | Real [0,1]         | 0.0              |
|                                                    | (m³/m³ with seb_prognostic_enable). With                   |                    |                  |
|                                                    | seb_init_soil_moisture_from_file also the lowest land mean |                    |                  |
|                                                    | of the file's SMOIS the run accepts for q_s and q_deep; it |                    |                  |
|                                                    | stops below it                                             |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_prognostic_q_max**             | Maximum clamping bound for prognostic surface moisture q_s | Real [0,1]         | 1.0              |
|                                                    | (m³/m³ with seb_prognostic_enable). With                   |                    |                  |
|                                                    | seb_init_soil_moisture_from_file also the highest land     |                    |                  |
|                                                    | mean of the file's SMOIS the run accepts for q_s and       |                    |                  |
|                                                    | q_deep; it stops above it. With seb_precipitation_source = |                    |                  |
|                                                    | microphysics it must be at or above seb_soil_porosity, and |                    |                  |
|                                                    | with seb_moisture_c1_from_soil and seb_soil_type_from_file |                    |                  |
|                                                    | at or above the porosity of each map category with C1      |                    |                  |
|                                                    | on land; stops at start-up otherwise                       |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_precipitation_source**         | Rain into the force-restore surface layer (Noilhan and     | none |             | none             |
|                                                    | Planton 1989, Eq. 11, with C1 = 1 as the balance's         | microphysics       |                  |
|                                                    | evaporation uses): none, or microphysics (the change over  |                    |                  |
|                                                    | each step of the scheme's surface precipitation            |                    |                  |
|                                                    | accumulation, as liquid water). Water above                |                    |                  |
|                                                    | seb_soil_porosity runs off. Needs seb_prognostic_enable, a |                    |                  |
|                                                    | porosity, and a microphysics scheme with surface           |                    |                  |
|                                                    | precipitation; stops at start-up otherwise, and with       |                    |                  |
|                                                    | erf.land_surface_model = SLM or NOAHMP                     |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_soil_porosity**                | Porosity w_sat [m³/m³]; water above it runs off. Needed    | Real in (0, 1]; >  | none             |
|                                                    | with seb_precipitation_source or                           | fc with drainage;  |                  |
|                                                    | seb_deep_prognostic_enable unless seb_soil_type gives it   | stops at start-up  |                  |
|                                                    | (Noah-MP MAXSMC; giving both stops at start-up). Must be   | if not             |                  |
|                                                    | at or above seb_q_sfc_default and, with the deep           |                    |                  |
|                                                    | reservoir, seb_q_deep_default. With rain, must be at or    |                    |                  |
|                                                    | below seb_prognostic_q_max, so the q_s cap does not remove |                    |                  |
|                                                    | rain uncounted. With seb_init_soil_moisture_from_file a    |                    |                  |
|                                                    | land mean of the file's SMOIS above it stops the run       |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_deep_prognostic_enable**       | seb_q_deep becomes the mean water content of a soil column | Boolean            | false            |
|                                                    | seb_deep_layer_depth_m deep, gaining rain and losing       |                    |                  |
|                                                    | evaporation (Noilhan and Planton 1989, Eq. 12), and        |                    |                  |
|                                                    | seb_t_deep relaxes toward T_s over seb_restore_timescale_s |                    |                  |
|                                                    | (their Eq. 6). Both are checkpointed. Needs                |                    |                  |
|                                                    | seb_prognostic_enable and a porosity; stops at start-up    |                    |                  |
|                                                    | with erf.land_surface_model = SLM or NOAHMP. false keeps   |                    |                  |
|                                                    | both at their defaults                                     |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_deep_layer_depth_m**           | Depth d_2 [m] of the soil column, which contains the       | Real > seb_moistur | 1.0              |
|                                                    | surface layer: the column of the deep reservoir, and the   | e_layer_depth_m;   |                  |
|                                                    | depth seb_init_soil_moisture_from_file averages SMOIS      | stops at start-up  |                  |
|                                                    | over for q_deep. Giving it with neither                    | if not             |                  |
|                                                    | seb_deep_prognostic_enable nor                             |                    |                  |
|                                                    | seb_init_soil_moisture_from_file stops at start-up         |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_drainage_enable**              | Gravitational drainage of the column toward field capacity | Boolean            | false            |
|                                                    | (Mahfouf and Noilhan 1996, Eq. 4) at the rate C_3 / (1     |                    |                  |
|                                                    | day), the period of their Table 1, integrated exactly over |                    |                  |
|                                                    | the step. Needs seb_deep_prognostic_enable,                |                    |                  |
|                                                    | seb_drainage_c3_m and a field capacity                     |                    |                  |
|                                                    | (seb_soil_moisture_fc or seb_soil_type); stops at start-up |                    |                  |
|                                                    | otherwise                                                  |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_drainage_c3_m**                | C_3 d_2 [m] (Mahfouf and Noilhan 1996, Eq. 16; their Table | Real > 0; stops at | none             |
|                                                    | 1 lists C_3 at d_2 = 1 m, from 0.098 to 1.705 by soil      | start-up if not    |                  |
|                                                    | texture). The step uses C_3 = seb_drainage_c3_m /          |                    |                  |
|                                                    | seb_deep_layer_depth_m. Required with seb_drainage_enable; |                    |                  |
|                                                    | giving it otherwise stops at start-up                      |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_snow_enable**                  | One bulk snow layer on the force-restore surface: the ISBA | Boolean            | false            |
|                                                    | snow routine as in Douville et al. (1995), Sec. 2.1.       |                    |                  |
|                                                    | Frozen surface precipitation (snow, graupel, hail; for     |                    |                  |
|                                                    | WSM6 and WDM6 also cloud ice) builds a snow water          |                    |                  |
|                                                    | equivalent, and the hydrology then takes the rain only.    |                    |                  |
|                                                    | Snow raises the surface albedo (their Eq. 8), sublimates   |                    |                  |
|                                                    | (taking the latent heat of fusion from the surface as      |                    |                  |
|                                                    | well, not below seb_prognostic_t_min_k), and melts where   |                    |                  |
|                                                    | the balance takes T_s above 273.16 K (their Eq. 12),       |                    |                  |
|                                                    | which holds T_s at 273.16 K while snow remains; the melt   |                    |                  |
|                                                    | water enters the soil as rain. Under snow,                 |                    |                  |
|                                                    | seb_prognostic_t_max_k bounds T_s after the melt, so heat  |                    |                  |
|                                                    | above it melts snow first. With seb_vegetation_type the    |                    |                  |
|                                                    | snow covers the canopy as it covers the ground: one cover  |                    |                  |
|                                                    | fraction, one snow-free albedo, and the canopy resistance  |                    |                  |
|                                                    | stays in the latent heat flux over snow (unless            |                    |                  |
|                                                    | seb_snow_direct_sublimation is set).                       |                    |                  |
|                                                    | Checkpointed. Needs seb_prognostic_enable,                 |                    |                  |
|                                                    | seb_use_radiation_fluxes and seb_precipitation_source =    |                    |                  |
|                                                    | microphysics, no surface_albedo_sw_diffuse, no land-       |                    |                  |
|                                                    | surface model, and seb_prognostic_t_min_k at or below      |                    |                  |
|                                                    | 273.16; stops otherwise. With a scheme that has no snow,   |                    |                  |
|                                                    | graupel or hail accumulation (Kessler) no snow falls, and  |                    |                  |
|                                                    | the run prints a note. false: no snow, results unchanged   |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_snow_initial_swe_kg_m2**       | Snow water equivalent at the start [kg/m^2], every column  | Real >= 0; stops   | 0.0              |
|                                                    | and level; a restart takes the snow from the checkpoint.   | at start-up if not |                  |
|                                                    | Giving it without seb_snow_enable stops at start-up.       |                    |                  |
|                                                    | A water column loses it at the first step (land mask,      |                    |                  |
|                                                    | above)                                                     |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_snow_albedo**                  | Snow albedo (Douville et al. 1995, Eq. 8: 0.70, constant). | Real in [0, 1];    | 0.70             |
|                                                    | With seb_snow_ageing_enable it is the albedo of the snow   | stops at start-up  |                  |
|                                                    | of seb_snow_initial_swe_kg_m2 at the start and must be in  | if not             |                  |
|                                                    | [seb_snow_albedo_min, seb_snow_albedo_max]. Giving it      |                    |                  |
|                                                    | without seb_snow_enable stops at start-up                  |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_snow_critical_swe_kg_m2**      | Critical snow water equivalent W_crn [kg/m^2] of the snow  | Real > 0; stops at | 10.0             |
|                                                    | cover fraction W_n / (W_n + W_crn) (Douville et al. 1995,  | start-up if not    |                  |
|                                                    | Eq. 7: 10 mm). Giving it without seb_snow_enable stops at  |                    |                  |
|                                                    | start-up                                                   |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_snow_roughness**               | Snow moves the land roughness length of the zlo surface    | Boolean            | false            |
|                                                    | layer toward the snow's (Douville et al. 1995, Eqs. 9-10): |                    |                  |
|                                                    | z0t = (1 - p) z0 + p z0n with p = W_n / (W_n + W_crn +     |                    |                  |
|                                                    | 0.408 g z0), where z0 is the snow-free land roughness of   |                    |                  |
|                                                    | the column (erf.most.z0, or the land-use map with          |                    |                  |
|                                                    | erf.most.roughness_type_land = vegetation_table), W_n the  |                    |                  |
|                                                    | snow water equivalent at the end of the last step and g =  |                    |                  |
|                                                    | 9.81 m/s^2. It lowers the roughness where z0 > z0n. Set    |                    |                  |
|                                                    | each step on the levels where the balance runs (a WARNING  |                    |                  |
|                                                    | names a level where it does not); water columns keep the   |                    |                  |
|                                                    | sea roughness. Needs seb_snow_enable and zlo.type =        |                    |                  |
|                                                    | surface_layer with the moeng flux (the default; or         |                    |                  |
|                                                    | erf.use_rotate_surface_flux), no                           |                    |                  |
|                                                    | erf.most.roughness_file_name and no EB terrain; stops      |                    |                  |
|                                                    | otherwise. false: the roughness is unchanged by snow,      |                    |                  |
|                                                    | results unchanged. A restart with seb_snow_enable sets the |                    |                  |
|                                                    | land columns to the snow-free roughness of the inputs      |                    |                  |
|                                                    | again, with or without this input                          |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_snow_roughness_length_m**      | Roughness length of snow z0n [m] (Douville et al. 1995,    | Real > 0 and <     | 1.0e-3           |
|                                                    | Eq. 9: 0.001 m). Must be below the surface layer's         | zref; stops at     |                  |
|                                                    | reference height erf.most.zref. Giving it without          | start-up if not    |                  |
|                                                    | seb_snow_roughness stops at start-up                       |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_snow_ageing_enable**           | The snow layer carries its density and its albedo, and the | Boolean            | false            |
|                                                    | snow enters the heat capacity of the surface and the melt  |                    |                  |
|                                                    | (Douville et al. 1995, Sec. 2.2: Eqs. 13-19, and Eq. 24    |                    |                  |
|                                                    | without vegetation). seb_snow_albedo is then the snow      |                    |                  |
|                                                    | albedo at the start. The surface can be above 273.16 K     |                    |                  |
|                                                    | with snow on the ground. New snow lowers the heat capacity |                    |                  |
|                                                    | of the surface: the first step prints a warning when it is |                    |                  |
|                                                    | above the estimated stable step of the balance (65 s for   |                    |                  |
|                                                    | the defaults). Needs seb_snow_enable (giving it without,   |                    |                  |
|                                                    | even as false, stops at start-up). With                    |                    |                  |
|                                                    | seb_soil_freezing_enable the latent heat of the surface    |                    |                  |
|                                                    | ice uses this heat capacity. false: constant snow albedo,  |                    |                  |
|                                                    | no density, results unchanged                              |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_snow_density_min_kg_m3**       | Density of new snow [kg/m^3] (Douville et al. 1995, Eq.    | Real > 0 and < the | 100.0            |
|                                                    | 13: 100). Must be below seb_snow_density_max_kg_m3. Giving | maximum; stops at  |                  |
|                                                    | it without seb_snow_ageing_enable stops at start-up        | start-up if not    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_snow_density_max_kg_m3**       | Density the snow settles toward [kg/m^3] (Douville et al.  | Real > the minimum | 300.0            |
|                                                    | 1995, Eq. 13: 300). Must be above                          | and <= 900; stops  |                  |
|                                                    | seb_snow_density_min_kg_m3 and at most 900, the density of | at start-up if not |                  |
|                                                    | ice. Giving it without seb_snow_ageing_enable stops at     |                    |                  |
|                                                    | start-up                                                   |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_snow_initial_density_kg_m3**   | Density [kg/m^3] of the snow of seb_snow_initial_swe_kg_m2 | Real in [minimum,  | density min      |
|                                                    | at the start, and of the snow of a restart from a          | maximum]; stops at |                  |
|                                                    | checkpoint written without seb_snow_ageing_enable, in      | start-up if not    |                  |
|                                                    | [seb_snow_density_min_kg_m3, seb_snow_density_max_kg_m3].  |                    |                  |
|                                                    | The default is seb_snow_density_min_kg_m3. Giving it       |                    |                  |
|                                                    | without seb_snow_ageing_enable, or with                    |                    |                  |
|                                                    | seb_snow_initial_swe_kg_m2 = 0 in a run that is not a      |                    |                  |
|                                                    | restart, stops at start-up                                 |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_snow_albedo_min**              | Albedo the snow ages toward (Douville et al. 1995, Eqs.    | Real in [0, 1);    | 0.50             |
|                                                    | 18-19: 0.50). Must be below seb_snow_albedo_max. Giving it | stops at start-up  |                  |
|                                                    | without seb_snow_ageing_enable stops at start-up           | if not             |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_snow_albedo_max**              | Albedo of new snow (Douville et al. 1995, Sec. 2.2.2:      | Real > the minimum | 0.85             |
|                                                    | 0.85). Must be above seb_snow_albedo_min. With             | and <= 1; stops at |                  |
|                                                    | seb_snow_ageing_enable, seb_snow_albedo must be in         | start-up if not    |                  |
|                                                    | [seb_snow_albedo_min, seb_snow_albedo_max]. Giving it      |                    |                  |
|                                                    | without seb_snow_ageing_enable stops at start-up           |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_snow_refresh_swe_kg_m2**       | Snowfall [kg/m^2] since the last refresh that returns the  | Real > 0; stops at | 10.0             |
|                                                    | snow albedo to seb_snow_albedo_max (Douville et al. 1995,  | start-up if not    |                  |
|                                                    | Sec. 2.2.2: 10 mm). Giving it without                      |                    |                  |
|                                                    | seb_snow_ageing_enable stops at start-up                   |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_snow_thermal_swe_kg_m2**       | W_1 [kg/m^2] of the snow fraction min(1, W_n / W_1) of the | Real > 0; stops at | 70.0             |
|                                                    | heat capacity of the surface and of the melt (Douville et  | start-up if not    |                  |
|                                                    | al. 1995, Eq. 17: 70 mm). Giving it without                |                    |                  |
|                                                    | seb_snow_ageing_enable stops at start-up                   |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_snow_canopy_masking**          | The canopy masks the snow and the snow under it melts at a | Boolean            | false            |
|                                                    | temperature of its own (Douville et al. 1995, Eqs. 20-23). |                    |                  |
|                                                    | The snow covers the canopy by h / (h + 5 z0), h the snow   |                    |                  |
|                                                    | depth and z0 the Z0MVT of the land-use category; the       |                    |                  |
|                                                    | apparent vegetation fraction enters the heat capacity of   |                    |                  |
|                                                    | the surface, the albedo (one snow-free albedo for ground   |                    |                  |
|                                                    | and canopy) and the snow temperature (1 - veg) T_s + veg   |                    |                  |
|                                                    | T_deep of the melt. The evaporation and the soil ice keep  |                    |                  |
|                                                    | the snow-free vegetation fraction (the evaporation takes   |                    |                  |
|                                                    | the apparent one with seb_snow_direct_sublimation). true   |                    |                  |
|                                                    | needs                                                      |                    |                  |
|                                                    | seb_snow_ageing_enable, seb_deep_prognostic_enable (T_deep |                    |                  |
|                                                    | evolves) and seb_vegetation_type; giving it without        |                    |                  |
|                                                    | seb_snow_enable or seb_snow_ageing_enable, even as false,  |                    |                  |
|                                                    | stops at start-up. false: the snow covers the canopy as it |                    |                  |
|                                                    | covers the ground, results unchanged                       |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_snow_direct_sublimation**      | The snow-covered part of each column sublimates at the     | Boolean            | false            |
|                                                    | potential rate, rho p_n (q_sat(T_s) - q_air) / r_a,        |                    |                  |
|                                                    | through the aerodynamic resistance alone: no canopy        |                    |                  |
|                                                    | resistance, no soil resistance and no soil-water factor    |                    |                  |
|                                                    | act on it. They act on the rest of the column, 1 - p_n.    |                    |                  |
|                                                    | p_n is the cover fraction of Douville et al. (1995),       |                    |                  |
|                                                    | Eq. 7; with seb_snow_canopy_masking it is (1 - veg) times  |                    |                  |
|                                                    | that fraction, veg the apparent vegetation fraction of     |                    |                  |
|                                                    | their Eq. 21. An upward flux takes at most the snow there  |                    |                  |
|                                                    | is over the step; frost forms at the potential rate and    |                    |                  |
|                                                    | its water goes to the soil. The surface layer hands the    |                    |                  |
|                                                    | snow's flux to the snow step, which takes it in place of   |                    |                  |
|                                                    | the cover fraction times the column's evaporation. true    |                    |                  |
|                                                    | needs seb_snow_enable, seb_surface_layer_uses_moisture     |                    |                  |
|                                                    | and seb_soil_type; giving it without seb_snow_enable,      |                    |                  |
|                                                    | even as false, stops at start-up. false: the snow          |                    |                  |
|                                                    | sublimates at the cover fraction times the column's        |                    |                  |
|                                                    | evaporation, results unchanged                             |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_soil_freezing_enable**         | Water of the force-restore soil freezes and melts, after   | Boolean            | false            |
|                                                    | Boone et al. (2000), Sec. 3a: an ice content in the        |                    |                  |
|                                                    | surface layer (seb_moisture_layer_depth_m) and one in the  |                    |                  |
|                                                    | layer below it, down to seb_deep_layer_depth_m. Water      |                    |                  |
|                                                    | freezes where the layer is below 273.16 K and ice melts    |                    |                  |
|                                                    | where it is above, over a time scale of 3300 s (their Eqs. |                    |                  |
|                                                    | 9-10); the latent heat of fusion warms or cools T_s and    |                    |                  |
|                                                    | T_deep (their Eqs. 1-2), neither past 273.16 K. Freezing   |                    |                  |
|                                                    | leaves a liquid water content of 0.01. Snow slows the      |                    |                  |
|                                                    | phase change by 1 - W_n / (W_n + W_crn), a canopy that of  |                    |                  |
|                                                    | the surface layer by (1 - veg / 5)(1 - LAI / 30) (their    |                    |                  |
|                                                    | Eqs. 8, 11), and the deep layer stops freezing once its    |                    |                  |
|                                                    | ice is deeper than 4 C_s / c_g (their Eqs. 13-15): 0.034 m |                    |                  |
|                                                    | at the default seb_surface_heat_capacity, so little deep   |                    |                  |
|                                                    | ice forms there. The ice takes pore space: the hydrology   |                    |                  |
|                                                    | bounds the water by the porosity less the ice and drains   |                    |                  |
|                                                    | toward a field capacity scaled by the same ratio, and the  |                    |                  |
|                                                    | soil-water factor uses a wilting point and field capacity  |                    |                  |
|                                                    | scaled likewise (their Eqs. 16-17). Checkpointed. Needs    |                    |                  |
|                                                    | seb_deep_prognostic_enable, a porosity above 0.01,         |                    |                  |
|                                                    | seb_prognostic_t_min_k at or below and                     |                    |                  |
|                                                    | seb_prognostic_t_max_k at or above 273.16,                 |                    |                  |
|                                                    | seb_prognostic_q_min at or below 0.01 and                  |                    |                  |
|                                                    | seb_prognostic_q_max at or above the porosity; stops       |                    |                  |
|                                                    | otherwise. Stops with seb_soil_type_from_file: the ice     |                    |                  |
|                                                    | uses one porosity for the run, not each column's soil      |                    |                  |
|                                                    | type's; and with seb_moisture_c1_from_soil or              |                    |                  |
|                                                    | seb_heat_capacity_from_soil_water. Water columns hold no   |                    |                  |
|                                                    | soil ice. Not included: sublimation of soil ice and the    |                    |                  |
|                                                    | change of the soil thermal coefficient with ice. With      |                    |                  |
|                                                    | seb_snow_ageing_enable the latent heat of the surface ice  |                    |                  |
|                                                    | uses the heat capacity of the surface with snow (their Eq. |                    |                  |
|                                                    | 1). false: no soil ice, results unchanged                  |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_soil_ice_sfc_default**         | Ice content of the surface layer at the start [m^3/m^3 of  | Real in [0,        | 0.0              |
|                                                    | liquid water equivalent], every land column and level; a   | porosity - 0.01];  |                  |
|                                                    | restart takes it from the checkpoint. With                 | stops at start-up  |                  |
|                                                    | seb_q_sfc_default it must not exceed the porosity. Giving  | if not             |                  |
|                                                    | it without seb_soil_freezing_enable stops at start-up      |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.seb_soil_ice_deep_default**        | Ice content of the layer below the surface layer at the    | Real in [0,        | 0.0              |
|                                                    | start [m^3/m^3 of liquid water equivalent], every land     | porosity - 0.01];  |                  |
|                                                    | column and level; a restart takes it from the checkpoint.  | stops at start-up  |                  |
|                                                    | With seb_q_deep_default it must not exceed the porosity.   | if not             |                  |
|                                                    | Giving it without seb_soil_freezing_enable stops at start- |                    |                  |
|                                                    | up                                                         |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **Diagnostics Control Parameters**                 |                                                            |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.v**                                | Verbosity level for radiation debug output (0=off)         | Integer            | 0                |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.diag_file**                        | Output file path for radiation diagnostics CSV             | String             | "radiation_diag  |
|                                                    |                                                            |                    | .dat"            |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.diag_enable**                      | Master switch for radiation diagnostics emission; set      | Boolean            | false            |
|                                                    | true to write the CSV and the stdout block                 |                    |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.diag_stdout_enable**               | Enable human-readable stdout diagnostics block             | Boolean            | true             |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.diag_tagged_enable**               | Enable tagged [RAD][...] debug lines                       | Boolean            | true             |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.diag_regtest_line_enable**         | Enable RADIATION_DIAG: regtest-parsing line                | Boolean            | true             |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.diag_csv_enable**                  | Enable CSV file append behavior for diagnostics            | Boolean            | true             |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.diag_callsite_mode**               | Call-site filtering mode: "both" (default), "pre_only",    | "both",            | "both"           |
|                                                    | or "post_only"                                             | "pre_only",        |                  |
|                                                    |                                                            | "post_only"        |                  |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+
| **erf.radiation.diag_dedup_tol**                   | Tolerance for time equality in duplicate guard [s]         | Real               | 1.0e-12          |
+----------------------------------------------------+------------------------------------------------------------+--------------------+------------------+


.. _inputs-mynnedmf:

MYNN-EDMF
=========

``erf.pbl_type = MYNNEDMF`` selects the native port of WRF's MYNN-EDMF scheme
(:ref:`MYNNEDMF`).  It needs ``zlo.type = "surface_layer"`` with similarity-based
fluxes (not ``surface_layer.flux_type = custom`` or ``rico``, or ``most.use_sfc_fluxes``,
whose prescribed u*, theta*, q* are not similarity scales), at least 3 cells in z, and
boxes (and tiles) that span the whole column.  Its options use the ``erf.mynnedmf`` namespace and follow the WRF
namelist entries, with WRF's defaults.  The closure constants are WRF's and are not set
by the ``erf.pbl_mynn_*`` inputs of MYNN Level 2.5; ``erf.pbl_mynn_B1`` only enters the
TKE dissipation ERF computes with ``coupling = diffusivity``.

The scheme's state between steps (length scale, stability functions, second moments,
subgrid clouds, PBL height) is written to checkpoints and read back on restart, onto new
grids if the restart re-makes them.  When a level is regridded (moving or re-tagged
refinement, load balancing) the state is carried over wherever the old and new grids
overlap; the columns that were not covered before are initialized, as on the first step,
from the TKE ERF has interpolated there.  A checkpoint without the state starts it
afresh.

Plot variables: ``pblh`` is the scheme's own (hybrid theta_v / TKE) PBL height;
``mynn_cldfrac``, ``mynn_qc_bl`` and ``mynn_qi_bl`` are its subgrid cloud fraction and
condensate; with ``erf.mynnedmf.diagnostics = true``, ``mynn_edmf_a``, ``mynn_edmf_w``,
``mynn_edmf_qt``, ``mynn_edmf_thl`` and ``mynn_edmf_qc`` are the plume area fraction,
velocity, total water, liquid-water potential temperature and condensate, and
``mynn_ztop`` and ``mynn_maxmf`` the plume top and largest mass flux of each column
(negative when the plumes make no cloud), written down the column.  Unavailable fields
are -999.  With ``coupling = tendency``, ``Kmv``, ``Khv`` and ``nut`` show the scheme's
diffusivities, since ERF's own vertical ones are then zero.

The scheme computes its diffusivities on cell faces, and ``Kmv`` and ``Khv`` are the mean
of each cell's two faces, so a flux formed from them and the resolved gradient is not the
one the scheme applied (in stable layers its face diffusivity alternates from face to face,
with the shear alternating the other way).  With ``coupling = tendency`` and
``erf.mynnedmf.diagnostics = true``, ``mynn_uw``, ``mynn_vw`` (m\ :sup:`2`/s\ :sup:`2`),
``mynn_wthl`` (K m/s) and ``mynn_wqv`` (m/s, of the specific humidity; of total water with
``mixqt > 0``) are the kinematic fluxes the column solve applied: eddy diffusion plus the
plume transport, on the **bottom face** of each cell (z at the cell's lower face; the
lowest cell holds the surface flux).  The stress is ``-mynn_uw``, ``-mynn_vw``.  With
``coupling = diffusivity`` they are -999.

For cumulus-topped (moist convective) boundary layers use ``coupling = tendency``.  With
``coupling = diffusivity`` the plumes carry no heat or moisture (they enter only through
the length scale), so, as with MYNN Level 2.5, moisture collects under the top of the
mixed layer and the grid saturates into a cloud deck; on BOMEX this gives a deck at
550-800 m where the tendency coupling, like WRF, gives shallow cumulus.  Where the grid
holds cloud water above the PBL height, the subgrid cloud of ``cloudpdf = 2`` largely
repeats it in ``mynn_qc_bl`` and ``mynn_cldfrac``.

With ``cloudpdf = 2`` the subgrid cloud water drops from about 0.37 sigma to near zero
where a cell's mean total water reaches saturation, as in WRF, so ``mynn_qc_bl`` can show a
one-cell maximum at the top of the mixed layer with a near-empty cell above it;
``cloudpdf = 1`` gives a smooth profile there, with little change to the rest of the
solution.

.. list-table::
   :header-rows: 1
   :widths: 30 46 14 10

   * - Parameter
     - Definition
     - Acceptable Values
     - Default
   * - **erf.mynnedmf.coupling**
     - How the scheme acts on the state: ``diffusivity`` (ERF mixes with its diffusivities; the mass flux transports nothing) or ``tendency`` (its own column solve, mass flux included, updates the state; use it for cumulus-topped boundary layers). ``tendency`` is how WRF applies the scheme: to reproduce WRF, set ``coupling = tendency`` and ``thermo = wrf``. See :ref:`MYNNEDMF`.
     - diffusivity, tendency
     - diffusivity
   * - **erf.mynnedmf.thermo**
     - Thermodynamics and surface-layer consistency: ``erf`` (ERF's saturation correlation, ``erf.saturation_method``; the gradient functions of ERF's surface layer for the surface TKE condition, as ERF's own TKE source uses; and ERF's von Karman constant, 0.41, and water constants R_v, c_pv, c_liq) or ``wrf`` (WRF's fits and constants, to reproduce WRF). The saturation fits differ by up to 0.2%.
     - erf, wrf
     - erf
   * - **erf.mynnedmf.topdown**
     - Top-down mixing driven by cloud-top radiative cooling (``bl_mynn_topdown``, ``topdown_cloudrad``): where a cloud sits near the PBL top, the radiative cooling there (from ``erf.radiation_model``) adds TKE production, which deepens the mixing and the entrainment of stratocumulus-topped layers. Needs a radiation model (ERF stops without one); 0 in WRF.
     - 0, 1
     - 0
   * - **erf.mynnedmf.closure**
     - Closure level (WRF ``bl_mynn_closure``)
     - 2.5, 2.6, 3.0
     - 2.6
   * - **erf.mynnedmf.mixlength**
     - Master length scale (``bl_mynn_mixlength``): 0 original MYNN, 1 RAP/HRRR blend, 2 BouLac-based
     - 0, 1, 2
     - 1
   * - **erf.mynnedmf.cloudpdf**
     - Subgrid cloud PDF (``bl_mynn_cloudpdf``): 0 Sommeria-Deardorff, 1 Kuwano, 2 Chaboureau-Bechtold; negative values as in WRF
     - -2 to 2
     - 2
   * - **erf.mynnedmf.edmf**
     - Mass flux (``bl_mynn_edmf``): 0 off, 1 dynamic multi-plume. The plumes transport heat, moisture and momentum only with ``coupling = tendency``; with ``coupling = diffusivity`` they act only through the length scale
     - 0, 1
     - 1
   * - **erf.mynnedmf.edmf_mom**
     - Mass-flux transport of momentum (``bl_mynn_edmf_mom``); only with ``coupling = tendency``
     - 0, 1
     - 1
   * - **erf.mynnedmf.edmf_tke**
     - Mass-flux transport of TKE (``bl_mynn_edmf_tke``); only with ``coupling = tendency``
     - 0, 1
     - 0
   * - **erf.mynnedmf.mixscalars**
     - Mix the cloud-water and cloud-ice number concentrations (``nc``, ``ni``) with the column solve, plumes included (``bl_mynn_mixscalars``; WRF's default is 0, which with ``coupling = tendency`` leaves them unmixed)
     - 0, 1
     - 1
   * - **erf.mynnedmf.mix_tracers**
     - With ``coupling = tendency``: eddy-diffuse the passive scalars and the aerosol number ``nn``, which the column solve does not carry, with the scheme's K_h (no plume transport). Rain, snow, graupel and their numbers are not mixed, as in WRF.
     - Boolean
     - true
   * - **erf.mynnedmf.cloudmix**
     - Mix cloud water and ice with tendency coupling (``bl_mynn_cloudmix``)
     - 0, 1
     - 1
   * - **erf.mynnedmf.mixqt**
     - Mix total water rather than its components (``bl_mynn_mixqt``)
     - 0, 1, 2
     - 0
   * - **erf.mynnedmf.icloud_bl**
     - Keep the subgrid clouds between steps and give them to the radiation (RRTMGP, Simple) as WRF does (``icloud_bl``): the cloud fraction becomes the scheme's where it has one, and the subgrid condensate is added where the grid holds almost none
     - 0, 1
     - 1
   * - **erf.mynnedmf.scaleaware**
     - Scale-aware partition functions for gray-zone grid spacings
     - Boolean
     - true
   * - **erf.mynnedmf.max_columns_per_chunk**
     - Most columns processed at once in a box; bounds the scratch memory, about 120 columns of ``nz`` + 1 values (some 100 kB at ``nz`` = 100) per column
     - Integer > 0
     - 4096 (GPU), 256 (CPU)
   * - **erf.mynnedmf.v**
     - Verbosity: 1 reports how many columns are initialized at each step that has any (the first step, a regrid)
     - Integer
     - 0
   * - **erf.mynnedmf.diagnostics**
     - Keep the exchange coefficients, the plume area, velocity, total water, theta_l and condensate profiles, and (tendency coupling) the column solve's face fluxes
     - Boolean
     - false

.. _inputs-shoc:

SHOC
======================

ERF provides a native SHOC implementation, selected with
``erf.pbl_type = NATIVE_SHOC``. The value ``SHOC`` is also accepted and selects
native SHOC, with a warning that its meaning has changed: it used to select the
EAMxx SHOC interface. That interface has been removed, and
``erf.pbl_type = EAMXX_SHOC`` now stops the run with an error.

SHOC uses the ``erf.shoc`` namespace for closure tuning, transport, and
numerical controls. See :ref:`SHOC` for the model description, coupling
restrictions, transport behavior, and diagnostic output.

SHOC closure inputs
-------------------

.. list-table::
   :header-rows: 1
   :widths: 36 44 18 12

   * - Parameter
     - Definition
     - Acceptable Values
     - Default
   * - **erf.shoc.lambda_low**
     - Lower bound for the SHOC stability-correction coefficient
     - Real > 0
     - 0.001
   * - **erf.shoc.lambda_high**
     - Upper bound for the SHOC stability-correction coefficient
     - Real >= ``lambda_low``
     - 0.04
   * - **erf.shoc.lambda_slope**
     - Slope used to vary the stability-correction coefficient
     - Real
     - 2.65
   * - **erf.shoc.lambda_thresh**
     - Threshold used in the stability-correction calculation
     - Real
     - 0.02
   * - **erf.shoc.thl2tune**
     - Liquid-water potential-temperature variance tuning factor
     - Real
     - 1.0
   * - **erf.shoc.qw2tune**
     - Total-water variance tuning factor
     - Real
     - 1.0
   * - **erf.shoc.qwthl2tune**
     - Total-water / liquid-water-potential-temperature covariance tuning factor
     - Real
     - 1.0
   * - **erf.shoc.w2tune**
     - Vertical-velocity variance tuning factor
     - Real
     - 1.0
   * - **erf.shoc.length_fac**
     - Turbulent length-scale tuning factor
     - Real > 0
     - 0.5
   * - **erf.shoc.c_diag_3rd_mom**
     - Diagnostic third-moment vertical-velocity damping coefficient; the default 7.0 is the tested baseline
     - Real
     - 7.0
   * - **erf.shoc.coeff_kh**
     - Scalar / heat diffusivity tuning coefficient
     - Real >= 0
     - 0.1
   * - **erf.shoc.coeff_km**
     - Momentum diffusivity tuning coefficient
     - Real >= 0
     - 0.1
   * - **erf.shoc.shoc_1p5tke**
     - Use the reduced 1.5-order TKE form instead of the higher-order SHOC moment form
     - true / false
     - false
   * - **erf.shoc.extra_shoc_diags**
     - Enable additional SHOC diagnostic calculations; plot variables must still be requested explicitly
     - true / false
     - false

.. warning::

   For Native SHOC, do not set ``erf.shoc.c_diag_3rd_mom`` to zero. The Native
   third-moment closure contains factors proportional to the inverse of this
   coefficient. The default value ``7.0`` is the tested baseline. Changes to
   this closure coefficient should be treated as sensitivity experiments rather
   than routine configuration.

Native SHOC inputs
------------------

The following controls apply to ``erf.pbl_type = NATIVE_SHOC``.

.. list-table::
   :header-rows: 1
   :widths: 36 52 24 14

   * - Parameter
     - Definition
     - Acceptable Values
     - Default
   * - **erf.shoc.transport_mode**
     - Selects how native SHOC transports thermodynamic variables, moisture/cloud state, and TKE
     - ``state_update``
     - ``state_update``
   * - **erf.shoc.momentum_transport**
     - Selects how native SHOC applies horizontal-momentum transport
     - ``none``, ``state_update``
     - ``state_update``
   * - **erf.shoc.top_taper_depth**
     - Depth below the model top over which native SHOC smoothly tapers TKE/diffusivity and higher-order turbulence quantities [m]; zero disables the taper
     - Real >= 0
     - 0.0
   * - **erf.shoc.top_taper_min_factor**
     - Multiplicative factor at the model top when the native top taper is enabled; the factor reaches 1 below the taper layer
     - Real in [0, 1]
     - 0.0
   * - **erf.shoc.signed_tke_production**
     - If false, clip the sum of native SHOC shear and buoyancy production at zero before dissipation; if true, retain the signed production sum
     - true / false
     - false
   * - **erf.shoc.debug_summary**
     - Print a synchronized min/max summary after each native SHOC advance; intended for debugging rather than routine production
     - true / false
     - false

Native SHOC uses ``state_update`` for scalar/cloud/TKE transport. Use
``erf.shoc.momentum_transport = state_update`` for the normal/default momentum
path, or ``none`` to disable Native SHOC horizontal-momentum transport.
The former ``host_diffusion`` values for either selector are removed and fail
at startup with migration guidance.
Native ``state_update`` rejects moisture layouts containing cloud-water or
cloud-ice number concentrations because a number closure has not yet been
implemented.

Native SHOC ``pblh`` is reported in meters above local ground (AGL).

The old value ``erf.shoc.transport_mode = tendencies`` is no longer accepted.
Use ``state_update`` instead.

Native SHOC debugging controls
------------------------------

The following controls are intended for diagnosis and regression testing rather
than routine production runs.  The ``debug_disable_*`` switches deliberately
disable pieces of the coupled state update and are used by the SHOC mutation
tests to verify that those updates affect the solution.

Only controls listed here are part of the supported Native-SHOC debugging
interface. Some historical or development ``erf.shoc`` keys may still be
parsed internally but do not currently alter Native SHOC.

.. list-table::
   :header-rows: 1
   :widths: 44 46 16 14

   * - Parameter
     - Definition
     - Acceptable Values
     - Default
   * - **erf.shoc.debug_bad_column**
     - Detect and report columns whose tendencies or stratification exceed the thresholds below
     - true / false
     - false
   * - **erf.shoc.debug_bad_column_abort**
     - Abort when such a column is found, rather than only reporting it
     - true / false
     - true
   * - **erf.shoc.debug_bad_column_max_reports**
     - Maximum number of bad-column reports emitted; must be positive
     - Integer > 0
     - 8
   * - **erf.shoc.debug_bad_column_theta_tend_threshold**
     - Potential-temperature tendency above which a column is flagged; must be positive
     - Real > 0
     - 10.0
   * - **erf.shoc.debug_bad_column_q_tend_threshold**
     - Moisture tendency above which a column is flagged; must be positive
     - Real > 0
     - 1.0e-2
   * - **erf.shoc.debug_bad_column_brunt_threshold**
     - Magnitude of the squared Brunt--Väisälä frequency, :math:`|N^2|` [s\ :sup:`-2`], above which a column is flagged; must be positive
     - Real > 0
     - 1.0
   * - **erf.shoc.debug_bad_column_min_dz**
     - Layer thickness [m] below which a column is flagged; must be positive
     - Real > 0
     - 1.0
   * - **erf.shoc.debug_bad_column_scalar_moment_threshold**
     - Scalar higher-moment magnitude above which a column is flagged; must be positive
     - Real > 0
     - 1.0e4
   * - **erf.shoc.debug_disable_pdf_cloud_increment**
     - Skip the PDF cloud increment. Debugging only
     - true / false
     - false
   * - **erf.shoc.debug_disable_theta_state_update**
     - Skip the potential-temperature state update. Debugging only
     - true / false
     - false
   * - **erf.shoc.debug_disable_moisture_state_update**
     - Skip the moisture state update. Debugging only
     - true / false
     - false
   * - **erf.shoc.debug_disable_tke_state_update**
     - Skip the TKE state update. Debugging only
     - true / false
     - false

Each threshold is validated on read, and a non-positive value aborts the run
with a message naming the input.

Only options documented above are part of the supported SHOC user-facing
runtime contract. Some historical or development ``erf.shoc`` keys may still
be parsed internally but are intentionally not documented as active features.
The EAMxx-only inputs ``erf.shoc.apply_tms`` and ``erf.shoc.check_flux_state``
were removed with the EAMxx SHOC interface; ERF stops if an inputs file sets
either one.

Minimal native SHOC setup
-------------------------

A native SHOC run requires a surface-layer lower boundary:

.. code-block:: text

   zlo.type = "surface_layer"
   erf.pbl_type = NATIVE_SHOC

The native transport defaults are:

.. code-block:: text

   erf.shoc.transport_mode = state_update
   erf.shoc.momentum_transport = state_update

These two transport lines may be omitted when the defaults are desired.

.. _inputs-runtime-error-checking:

Runtime Error Checking
======================

Through `AMReX functionality <https://amrex-codes.github.io/amrex/docs_html/Debugging.html>`_,
ERF supports options to raise errors when NaNs, division by zero, and overflow errors
are detected. These checks are activated at runtime using the input parameters below.

.. note::

   An optimized build assumes that floating-point exceptions are not trapped, so the compiler
   may evaluate guarded code such as ``b != 0 ? a/b : 0`` on both branches, and these checks
   then stop a run where nothing is wrong. This holds for Clang (Apple-Clang included) and,
   since AMReX 26.12, for GCC. To use them, build with ``TEST = TRUE`` (GNU Make) or
   ``-DAMReX_TESTING=ON`` (CMake), or a debug build. CMake turns ``AMReX_TESTING`` on
   whenever ``ERF_ENABLE_TESTS`` is on, and the nightly tests build with ``TEST = TRUE``.
   These builds also start every ``MultiFab`` as signaling NaNs, so that with
   ``amrex.fpe_trap_invalid = 1`` a read of uninitialized data stops the run too.

List of Parameters
------------------

+-----------------------------+---------------------------+-------------------+------------+
| Parameter                   | Definition                | Acceptable Values | Default    |
+=============================+===========================+===================+============+
| **erf.check_for_nans**      | Test solution for NaNs    |  int              | 0          |
|                             | and abort if any are      |                   |            |
|                             | found                     |                   |            |
+-----------------------------+---------------------------+-------------------+------------+
| **amrex.fpe_trap_invalid**  | Raise errors for NaNs     |  0 / 1            | 0          |
+-----------------------------+---------------------------+-------------------+------------+
| **amrex.fpe_trap_zero**     | Raise errors for divide   |  0 / 1            | 0          |
|                             | by zero                   |                   |            |
+-----------------------------+---------------------------+-------------------+------------+
| **amrex.fpe_trap_overflow** | Raise errors for overflow |  0 / 1            | 0          |
+-----------------------------+---------------------------+-------------------+------------+

.. _inputs-reproducibility:

Reproducibility
===============

List of Parameters
------------------

+-------------------------------+-------------------------------+---------------------+---------+
| Parameter                     | Definition                    | Acceptable Values   | Default |
+===============================+===============================+=====================+=========+
| **erf.fix_random_seed**       | Use a fixed random seed for   | 0 or 1              | 0       |
|                               | reproducible runs             |                     |         |
+-------------------------------+-------------------------------+---------------------+---------+
| **erf.random_seed**           | Seed for the random number    | Integer >= 0        | -1      |
|                               | generator, offset by MPI      |                     |         |
|                               | rank; ignored if              |                     |         |
|                               | ``erf.fix_random_seed`` is 1  |                     |         |
+-------------------------------+-------------------------------+---------------------+---------+
| **erf.deterministic_ic_pert** | Use index-keyed ABL initial-  | 0 or 1              | 0       |
|                               | condition perturbations that  |                     |         |
|                               | are independent of MPI, box,  |                     |         |
|                               | and tile decomposition        |                     |         |
+-------------------------------+-------------------------------+---------------------+---------+

.. _inputs-embedded-boundary-eb-tuning:

Embedded Boundary (EB) Tuning
=============================

List of Parameters
------------------

+--------------------------------------+----------------------------------------------------------+--------------------+------------------+
| Parameter                            | Definition                                               | Acceptable Values  | Default          |
+======================================+==========================================================+====================+==================+
| **eb2.small_volfrac**                | Volume-fraction threshold used to treat cells as         | Real > 0           | 1.0e-14;         |
|                                      | effectively empty. With immersed forcing it is also the  |                    | 0.005 with       |
|                                      | solid fraction below which the forcing treats a cell or  |                    | immersed forcing |
|                                      | face as fluid                                            |                    |                  |
+--------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.eb_boundary_type**             | condition imposed on the embedded boundary.              | SlipWall,          | NoSlipWall       |
|                                      | ``SurfaceLayer`` and ``zlo.type`` = ``surface_layer``    | NoSlipWall,        |                  |
|                                      | must be set together (ERF stops at start-up otherwise);  | SurfaceLayer       |                  |
|                                      | the surface layer is then applied on the embedded        |                    |                  |
|                                      | boundary, and no other face may be ``surface_layer``     |                    |                  |
+--------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.eb_diff_constraint_x**         | apply the tangential-diffusion constraint on x-faces at  | Boolean            | false            |
|                                      | the embedded boundary; read only when                    |                    |                  |
|                                      | ``erf.eb_boundary_type`` = ``SlipWall``                  |                    |                  |
+--------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.eb_diff_constraint_y**         | apply the tangential-diffusion constraint on y-faces at  | Boolean            | false            |
|                                      | the embedded boundary; read only when                    |                    |                  |
|                                      | ``erf.eb_boundary_type`` = ``SlipWall``                  |                    |                  |
+--------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.eb_diff_constraint_z**         | apply the tangential-diffusion constraint on z-faces at  | Boolean            | false            |
|                                      | the embedded boundary; read only when                    |                    |                  |
|                                      | ``erf.eb_boundary_type`` = ``SlipWall``                  |                    |                  |
+--------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.eb_cover_zero_area_faces**     | cover the staggered EB cells at faces whose cell-centered| Boolean            | true if any level|
|                                      | area fraction is zero; always true (false aborts) when a |                    | is Anelastic or  |
|                                      | level is Anelastic or PseudoIncompressible               |                    | PseudoIncomp.,   |
|                                      |                                                          |                    | else false       |
+--------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **eb2.geometry**                     | which embedded-boundary shape to build; read only when   | terrain, plane,    | terrain          |
|                                      | ``erf.terrain_type`` is ``EB`` or ``ImmersedForcing``    | box, sphere        |                  |
+--------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **eb2.plane_point**                  | a point on the cutting plane.  Read only when            | 3 Reals            | 0.0 0.0 0.0      |
|                                      | ``eb2.geometry`` = ``plane``                             |                    |                  |
+--------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **eb2.plane_normal**                 | normal of the cutting plane, pointing into the solid     | 3 Reals            | 0.0 0.0 -1.0     |
|                                      | region.  Read only when ``eb2.geometry`` = ``plane``     |                    |                  |
+--------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **eb2.box_lo**                       | low corner of the embedded box.  Read only when          | 3 Reals            | 0.0 0.0 0.0      |
|                                      | ``eb2.geometry`` = ``box``                               |                    |                  |
+--------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **eb2.box_hi**                       | high corner of the embedded box.  Read only when         | 3 Reals            | 0.0 0.0 0.0      |
|                                      | ``eb2.geometry`` = ``box``                               |                    |                  |
+--------------------------------------+----------------------------------------------------------+--------------------+------------------+

STL-Based Building Geometry
---------------------------

Three-dimensional buildings from an STL mesh, and their inputs ``erf.buildings_stl_*``
and ``erf.buildings_only``, are described in :ref:`sec:EBBuildingsSTL`, with the other
building pages under :ref:`sec:Buildings`.

Structure Coupling
==================

The inputs of the structure coupling (``erf.structures.model``) are listed with the coupling
itself, in :ref:`sec:InputsStructures`.

Fire Coupling
=============

The inputs of the fire coupling (``erf.fire.*``) are listed with the coupling
itself, in :ref:`sec:InputsFire`.

Flood Coupling
==============

The inputs of the flood coupling (``erf.flood.*``) are listed with the coupling
itself, in :ref:`sec:InputsFlood`.

.. _inputs-particles:

Particles
=========

ERF carries two particle containers.  Tracer particles are configured with the
inputs below; see :ref:`Particles` for worked examples.  The super-droplet
container, used by ``erf.moisture_model = SuperDroplets``, has its own set of
inputs under the ``super_droplets_moisture`` prefix, documented in
:ref:`sec:SuperDroplets`.

List of Parameters
------------------

+--------------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| Parameter                                        | Definition                                               | Acceptable Values  | Default          |
+==================================================+==========================================================+====================+==================+
| **particles.disable_plt**                        | Disable particle plotfile output                         | Boolean            | false            |
+--------------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.use_tracer_particles**                     | create the tracer particle container                     | Boolean            | false            |
+--------------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **tracer_particles.initial_distribution_type**   | how the initial particle positions are chosen            | box, uniform       | box              |
+--------------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **tracer_particles.particle_box_lo**             | low corner of the region seeded with particles; read     | 3 Reals            | domain low       |
|                                                  | only when ``initial_distribution_type`` = ``box``        |                    | corner           |
+--------------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **tracer_particles.particle_box_hi**             | high corner of that region; read only when               | 3 Reals            | domain high      |
|                                                  | ``initial_distribution_type`` = ``box``                  |                    | corner           |
+--------------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **tracer_particles.place_randomly_in_cells**     | place the particles at random positions within each cell | Boolean            | false            |
|                                                  | rather than at fixed offsets                             |                    |                  |
+--------------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **tracer_particles.initial_particles_per_cell**  | number of particles created per cell                     | Integer > 0        | 1                |
+--------------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **tracer_particles.advect_with_flow**            | advect the particles with the resolved velocity field    | Boolean            | true             |
+--------------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **tracer_particles.advect_with_gravity**         | add a gravitational contribution to the particle motion  | Boolean            | false            |
+--------------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **tracer_particles.start_time**                  | simulation time [s] at which the particles are           | Real               | 0.0              |
|                                                  | introduced                                               |                    |                  |
+--------------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **tracer_particles.stable_redistribute**         | use the stable (order-preserving) particle               | Boolean            | false            |
|                                                  | redistribution                                           |                    |                  |
+--------------------------------------------------+----------------------------------------------------------+--------------------+------------------+
| **tracer_particles.verbose**                     | verbosity of the particle container                      | Integer >= 0       | 0                |
+--------------------------------------------------+----------------------------------------------------------+--------------------+------------------+

.. _sec:EnsembleInitialization:

.. _inputs-ensemble-initialization:

Ensemble Initialization
=======================

When ``erf.is_init_for_ensemble`` is true, the initial state is perturbed with a
spatially correlated random field so that each member of an ensemble starts from
a slightly different state.  In that case all of the ``ensemble.*`` parameters
below must be set.

List of Parameters
------------------

+-------------------------------------------+--------------------------------+---------------------+-------------+
| Parameter                                 | Definition                     | Acceptable Values   | Default     |
+===========================================+================================+=====================+=============+
| **erf.is_init_for_ensemble**              | Perturb the initial state for  | Boolean             | false       |
|                                           | an ensemble member             |                     |             |
+-------------------------------------------+--------------------------------+---------------------+-------------+
| **ensemble.n_members**                    | Number of ensemble members     | Integer >= 2        | must be set |
+-------------------------------------------+--------------------------------+---------------------+-------------+
| **ensemble.coarse_bckgnd_data_file**      | Coarse background data file    | String              | must be set |
|                                           | interpolated onto the fine     |                     |             |
|                                           | mesh to form the background    |                     |             |
|                                           | state                          |                     |             |
+-------------------------------------------+--------------------------------+---------------------+-------------+
| **ensemble.ens_pert_std_rho**             | Standard deviation of the      | Real >= 0           | 0.0         |
|                                           | perturbation of density        |                     |             |
|                                           | [kg/m3]; 0 means not perturbed |                     |             |
+-------------------------------------------+--------------------------------+---------------------+-------------+
| **ensemble.ens_pert_std_theta**           | Standard deviation of the      | Real >= 0           | 0.0         |
|                                           | perturbation of potential      |                     |             |
|                                           | temperature [K]; 0 means not   |                     |             |
|                                           | perturbed                      |                     |             |
+-------------------------------------------+--------------------------------+---------------------+-------------+
| **ensemble.ens_pert_std_u**               | Standard deviation of the      | Real >= 0           | 0.0         |
|                                           | perturbation of x-velocity     |                     |             |
|                                           | [m/s]; 0 means not perturbed   |                     |             |
+-------------------------------------------+--------------------------------+---------------------+-------------+
| **ensemble.ens_pert_std_v**               | Standard deviation of the      | Real >= 0           | 0.0         |
|                                           | perturbation of y-velocity     |                     |             |
|                                           | [m/s]; 0 means not perturbed   |                     |             |
+-------------------------------------------+--------------------------------+---------------------+-------------+
| **ensemble.ens_pert_std_w**               | Standard deviation of the      | Real >= 0           | 0.0         |
|                                           | perturbation of z-velocity     |                     |             |
|                                           | [m/s]; 0 means not perturbed   |                     |             |
+-------------------------------------------+--------------------------------+---------------------+-------------+
| **ensemble.ens_pert_std_qv**              | Standard deviation of the      | Real >= 0           | 0.0         |
|                                           | perturbation of water vapor    |                     |             |
|                                           | [kg/kg]; 0 means not perturbed |                     |             |
+-------------------------------------------+--------------------------------+---------------------+-------------+
| **ensemble.ens_pert_std_qc**              | Standard deviation of the      | Real >= 0           | 0.0         |
|                                           | perturbation of cloud water    |                     |             |
|                                           | [kg/kg]; 0 means not perturbed |                     |             |
+-------------------------------------------+--------------------------------+---------------------+-------------+
| **ensemble.ens_pert_std_qrain**           | Standard deviation of the      | Real >= 0           | 0.0         |
|                                           | perturbation of rain water     |                     |             |
|                                           | [kg/kg]; 0 means not perturbed |                     |             |
+-------------------------------------------+--------------------------------+---------------------+-------------+
| **ensemble.ens_pert_cor_L**               | Correlation length of the      | Real > 0            | must be set |
|                                           | perturbation [m], used in      |                     | unless all  |
|                                           | every direction that has no    |                     | three below |
|                                           | value of its own               |                     | are set     |
+-------------------------------------------+--------------------------------+---------------------+-------------+
| **ensemble.ens_pert_cor_Lx**              | Correlation length L of the    | Real > 0            | the common  |
|                                           | perturbation in the            |                     | length      |
|                                           | x-direction [m]; covariance    |                     | above       |
|                                           | is exp(-d^2/(2 L^2))           |                     |             |
+-------------------------------------------+--------------------------------+---------------------+-------------+
| **ensemble.ens_pert_cor_Ly**              | Correlation length L of the    | Real > 0            | the common  |
|                                           | perturbation in the            |                     | length      |
|                                           | y-direction [m]; covariance    |                     | above       |
|                                           | is exp(-d^2/(2 L^2))           |                     |             |
+-------------------------------------------+--------------------------------+---------------------+-------------+
| **ensemble.ens_pert_cor_Lz**              | Correlation length L of the    | Real > 0            | the common  |
|                                           | perturbation in the            |                     | length      |
|                                           | z-direction [m]; covariance    |                     | above       |
|                                           | is exp(-d^2/(2 L^2))           |                     |             |
+-------------------------------------------+--------------------------------+---------------------+-------------+

.. _sec:SolverChoice:

Solver Options in ``SolverChoice``
==================================

This section is an index, not a second set of definitions.  It lists the
complete set of inputs read by ``SolverChoice`` in
``Source/DataStructs/ERF_DataStruct.H``, which holds most of the algorithmic and
physics-selection options for a run, grouped the way the code reads them.  Every
parameter is defined exactly once, in the topic section linked beside it; follow
the link for its acceptable values, default and meaning.  Unless noted
otherwise, every parameter uses the ``erf.`` prefix.

The one exception is :ref:`sec:DeprecatedInputs` at the end, which documents
inputs that no longer exist and so have no topic section of their own.

.. note::

   Several of these parameters may be specified either as a single value, which
   is then used at every AMR level, or as a space-separated list with one value
   per level, e.g. ``erf.compressibility_type = Anelastic FullyCompressible FullyCompressible``.  Their definitions are marked
   "per-level".  For a list, the number of values given must be at least
   ``amr.max_level + 1``.

Equation Set
------------

* :ref:`Coupling Type (Data Exchange) <inputs-coupling-type-data-exchange>` --
  ``erf.coupling_type``
* :ref:`Forcing Terms <inputs-forcing-terms>` -- ``erf.use_gravity``
* :ref:`Governing Equations <inputs-governing-equations>` -- ``erf.compressibility_type``,
  ``erf.buoyancy_type``, ``erf.c_p``, ``erf.fixed_density``, ``erf.gradp_type``,
  ``erf.gradp_2nd_order_bndry``, ``erf.transport_scalar``, ``erf.use_lagged_delta_rt``, ``erf.use_pert_pres_gradient``
* :ref:`Time Step <inputs-time-step>` -- ``erf.timestepping_type``
* :ref:`Initialization <inputs-initialization>` -- ``erf.project_initial_velocity``

Acoustic Substepping and the Poisson Solve
------------------------------------------

* :ref:`Numerical Stability <inputs-numerical-stability>` -- ``erf.beta_s``
* :ref:`Time Step <inputs-time-step>` -- ``erf.timestepping_type``,
  ``erf.force_stage1_single_substep``, ``erf.ncorr``,
  ``erf.poisson_abstol``, ``erf.poisson_reltol``, ``erf.substepping_diag``

Initialization, Terrain and Vertical Mesh
-----------------------------------------

* :ref:`Grid Stretching <inputs-grid-stretching>` -- ``erf.grid_stretching_ratio``,
  ``erf.initial_dz``, ``erf.terrain_z_levels``
* :ref:`Initialization <inputs-initialization>` -- ``erf.init_type``,
  ``erf.terrain_reconstruction``, ``erf.nc_bdy_file``,
  ``erf.sounding_type``, ``erf.use_real_bcs``, ``erf.wrfinput_zlevels_from_file``
* :ref:`Terrain <inputs-terrain>` -- ``erf.flat_terrain``, ``erf.terrain_type``;
  ``erf.buildings_type`` is in :ref:`Buildings <sec:BuildingsInputs>`

Physics Model Selection
-----------------------

* :ref:`Land Surface Model <inputs-land-surface-model>` -- ``erf.is_land``,
  ``erf.land_surface_model``
* :ref:`Moisture <inputs-moisture>` -- ``erf.moisture_model``,
  ``erf.moisture_tight_coupling``
* :ref:`Ocean Surface Model <inputs-ocean-surface-model>` -- ``erf.use_coupled_sst``
* :ref:`Radiation <inputs-radiation>` -- ``erf.four_stream_radiation``,
  ``erf.radiation_model``

Implicit Vertical Diffusion
---------------------------

* :ref:`Diffusive Physics <inputs-diffusive-physics>` -- ``erf.implicit_before_substep``
* :ref:`Time Step <inputs-time-step>` -- ``erf.implicit_ke_diffusion``,
  ``erf.implicit_moisture_diffusion``, ``erf.implicit_momentum_diffusion``,
  ``erf.implicit_thermal_diffusion``, ``erf.vert_implicit``, ``erf.vert_implicit_fac``

Coriolis and Large-Scale ABL Forcing
------------------------------------

* :ref:`Forcing Terms <inputs-forcing-terms>` -- ``erf.abl_driver_type``,
  ``erf.abl_geo_forcing``, ``erf.abl_geo_wind``, ``erf.abl_geo_wind_table``,
  ``erf.abl_pressure_grad``, ``erf.const_massflux_layer_hi``,
  ``erf.const_massflux_layer_lo``, ``erf.const_massflux_tau``, ``erf.const_massflux_u``,
  ``erf.const_massflux_v``, ``erf.coriolis_3d``, ``erf.latitude``,
  ``erf.rotational_time_period``, ``erf.use_coriolis``, ``erf.variable_coriolis``

Custom and Nudging Forcing
--------------------------

.. The 6th-order numerical diffusion is currently deactivated.

   * :ref:`Diffusive Physics <inputs-diffusive-physics>` -- ``erf.num_diff_coeff``

* :ref:`Forcing Terms <inputs-forcing-terms>` -- ``erf.add_custom_geostrophic_profile``,
  ``erf.add_custom_moisture_forcing``, ``erf.add_custom_momentum_forcing``,
  ``erf.add_custom_rhotheta_forcing``, ``erf.add_custom_scalar_forcing``,
  ``erf.add_custom_w_subsidence``, ``erf.add_do_mom_advection``,
  ``erf.add_do_theta_advection``, ``erf.custom_forcing_uses_primitive_vars``,
  ``erf.large_scale_forcing``, ``erf.nudging_from_input_sounding``, ``erf.nudging_q``,
  ``erf.nudging_q_z1``, ``erf.nudging_q_z2``, ``erf.nudging_t``, ``erf.nudging_t_z1``,
  ``erf.nudging_t_z2``, ``erf.nudging_u``, ``erf.nudging_u_z1``, ``erf.nudging_u_z2``,
  ``erf.spatial_moisture_forcing``, ``erf.spatial_rhotheta_forcing``

Immersed Forcing and Canopy Source Terms
----------------------------------------

* :ref:`Forest Canopy <inputs-forest-canopy>` -- ``erf.forest_substep``
* :ref:`Terrain <inputs-terrain>` -- ``erf.if_Cd_momentum``, ``erf.if_Cd_scalar``,
  ``erf.if_Olen``, ``erf.if_damp_alpha``, ``erf.if_implicit_drag``, ``erf.if_implicit_projection``,
  ``erf.if_init_surf_temp``, ``erf.if_stability_correction``, ``erf.if_surf_heating_rate``,
  ``erf.if_wall_form``, ``erf.if_wall_face_spacing``, ``erf.if_wall_tke``, ``erf.if_wall_tke_time_factor``,
  ``erf.if_flat_wall_dissipation``,
  ``erf.if_average_down``, ``erf.if_cf_mismatch_warning``,
  ``erf.if_snap_partial_cells``, ``erf.if_surf_temp_flux``, ``erf.if_surf_moist_flux``, ``erf.if_surf_moist``,
  ``erf.if_use_most``,
  ``erf.if_ws_floor``, ``erf.if_z0``,
  ``erf.immersed_forcing_substep``, ``erf.use_rotate_surface_flux``

Lateral Boundary Nudging for Real-Data Runs
-------------------------------------------

* :ref:`Forcing Terms <inputs-forcing-terms>` -- ``erf.bdy_moist_nudge_type``,
  ``erf.bdy_nudge_factor``, ``erf.bdy_rho_nudge_factor``, ``erf.use_wrf_bdy_density``

Inflow Perturbation
-------------------

* :ref:`Domain Boundary Conditions <inputs-domain-boundary-conditions>` --
  ``erf.perturbation_type``

Wind Farm Models
----------------

* :ref:`Forcing Terms <inputs-forcing-terms>` -- ``erf.sampling_distance_by_D``,
  ``erf.turb_disk_angle_from_x``, ``erf.windfarm_airfoil_tables``,
  ``erf.windfarm_blade_table``, ``erf.windfarm_loc_table``, ``erf.windfarm_loc_type``,
  ``erf.windfarm_spec_table``, ``erf.windfarm_spec_table_extra``, ``erf.windfarm_type``,
  ``erf.windfarm_x_shift``, ``erf.windfarm_y_shift``

Custom Binary Forcing and Hurricane Tracking
--------------------------------------------

* :ref:`Forcing Terms <inputs-forcing-terms>` -- ``erf.custom_binary.boundary_data_dir``,
  ``erf.custom_binary.data_interval_in_hrs``, ``erf.custom_binary.lateral_forcing``,
  ``erf.custom_binary.lateral_sponge_length``, ``erf.custom_binary.lateral_sponge_strength``,
  ``erf.custom_binary.surface_forcing``, ``erf.custom_binary.surface_data_dir``,
  ``erf.custom_binary.zhi_sponge_damping``, ``erf.custom_binary.zhi_sponge_length``,
  ``erf.custom_binary.zhi_sponge_strength``, ``erf.hurricane_tracker.eye_latitude``,
  ``erf.hurricane_tracker.eye_longitude``, ``erf.hurricane_tracker.output``

Diagnostics and Testing
-----------------------

* :ref:`Diagnostic Outputs <inputs-diagnostic-outputs>` -- ``erf.Ave_Plane``,
  ``erf.test_mapfactor``, ``erf.test_mapfactor_amp``, ``erf.time_avg_vel``

Ensemble Initialization
-----------------------

``erf.is_init_for_ensemble`` is read here, and when it is true the remaining
``ensemble.*`` parameters listed in :ref:`sec:EnsembleInitialization` are read
as well.

.. _sec:DeprecatedInputs:

Deprecated and Removed Inputs
-----------------------------

``SolverChoice`` explicitly checks for the following inputs so that runs using
older inputs files fail with an informative message rather than silently
ignoring them.

+------------------------------------------------+--------------------------------------------------------+--------------------------------+------------------------+
| Parameter                                      | Definition                                             | Acceptable Values              | Default                |
+================================================+========================================================+================================+========================+
| **erf.use_terrain**                            | removed; set ``erf.terrain_type`` instead              | none -- input removed          | aborts if present      |
+------------------------------------------------+--------------------------------------------------------+--------------------------------+------------------------+
| **erf.use_moist_background**                   | removed; set ``erf.init_type`` = ``MoistBaseState``    | none -- input removed          | aborts if present      |
|                                                | instead                                                |                                |                        |
+------------------------------------------------+--------------------------------------------------------+--------------------------------+------------------------+
| **erf.moisture_type**                          | renamed; set ``erf.moisture_model`` instead            | none -- input renamed          | aborts if present      |
+------------------------------------------------+--------------------------------------------------------+--------------------------------+------------------------+
| **erf.no_substepping**                         | removed; set ``erf.timestepping_type`` instead         | none -- input removed          | aborts if present      |
+------------------------------------------------+--------------------------------------------------------+--------------------------------+------------------------+
| **erf.anelastic**                              | deprecated; set ``erf.compressibility_type`` instead.  | 0, 1 (per-level)               | warns if present;      |
|                                                | 1 maps to ``Anelastic`` and 0 to                       |                                | aborts if given along  |
|                                                | ``FullyCompressible``                                  |                                | with the new key       |
+------------------------------------------------+--------------------------------------------------------+--------------------------------+------------------------+
| **erf.avg_grid_faces_to_nodes**                | deprecated; set ``erf.terrain_reconstruction``         | true, false                    | warns if present;      |
|                                                | instead.  ``true`` maps to ``average``; ``false``      |                                | aborts if it           |
|                                                | leaves the default, ``lim4`` (set ``exact`` for the    |                                | contradicts the new    |
|                                                | behavior ``false`` had before)                         |                                | key                    |
+------------------------------------------------+--------------------------------------------------------+--------------------------------+------------------------+
| **erf.substepping_type**                       | deprecated; set ``erf.timestepping_type`` instead.     | None, Implicit (per-level)     | warns if present;      |
|                                                | At FullyCompressible levels ``Implicit`` maps to       |                                | aborts if given along  |
|                                                | ``RK3_ImplicitSubstep`` and ``None`` to                |                                | with the new key       |
|                                                | ``RK3_NoSubstepping``; ignored at the other levels     |                                |                        |
+------------------------------------------------+--------------------------------------------------------+--------------------------------+------------------------+
| **erf.anelastic_type**                         | deprecated; set ``erf.timestepping_type`` instead.     | RK2, MidPoint (per-level)      | warns if present;      |
|                                                | Same values; ignored at FullyCompressible levels       |                                | aborts if given along  |
|                                                |                                                        |                                | with the new key       |
+------------------------------------------------+--------------------------------------------------------+--------------------------------+------------------------+
| **erf.init_type**                              | the values ``Real`` and ``Ideal`` were replaced by     | ``WRFInput`` in place of       | aborts if ``Real`` or  |
|                                                | ``WRFInput``                                           | either retired value           | ``Ideal`` is used      |
+------------------------------------------------+--------------------------------------------------------+--------------------------------+------------------------+
| **erf.terrain_type**                           | the values ``Static`` and ``Moving`` were replaced by  | ``StaticFittedMesh``,          | warns if ``Static`` or |
|                                                | ``StaticFittedMesh`` and ``MovingFittedMesh``; the old | ``MovingFittedMesh``           | ``Moving`` is used     |
|                                                | names still work                                       |                                |                        |
+------------------------------------------------+--------------------------------------------------------+--------------------------------+------------------------+

.. _sec:DampingChoice:

Damping Options in ``DampingChoice``
====================================

This section is an index, not a second set of definitions.  It lists the
complete set of inputs read by ``DampingChoice`` in
``Source/DataStructs/ERF_DampingStruct.H``, which holds the Rayleigh damping and
vertical-velocity damping options.  Each is defined in the topic section linked
beside it.  All of them use the ``erf.`` prefix.

Rayleigh Damping
----------------

* :ref:`Forcing Terms <inputs-forcing-terms>` -- ``erf.rayleigh_damp_T``,
  ``erf.rayleigh_damp_U``, ``erf.rayleigh_damp_V``, ``erf.rayleigh_damp_W``,
  ``erf.rayleigh_dampcoef``, ``erf.rayleigh_damping_type``, ``erf.rayleigh_zdamp``

Vertical-Velocity Damping
-------------------------

* :ref:`Numerical Stability <inputs-numerical-stability>` -- ``erf.w_damping``,
  ``erf.w_damping_cfl``, ``erf.w_damping_coeff``, ``erf.w_damping_const``
