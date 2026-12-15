.. role:: cpp(code)
   :language: c++

.. _sec:BuildingsImmersedForcing:

Immersed forcing for buildings
==============================

The immersed forcing capability can also be used to represent buildings.
The user can specify the use of a wall model (``erf.if_use_most = true``), which follows Monin Obukhov similarity theory but is slightly different than the formulation for terrain (:ref:`sec:IFTerrain`) as there are now horizontal wall cells.
However, the default behavior is to not use the wall model ((``erf.if_use_most = false``)), in which the behavior would be identical to the first equation of :ref:`sec:IFTerrain`.

The top-down schematic below can help breakdown the wall-model behavior when using immersed forcing to represent buildings.

.. _fig:ImmersedForcing_Building:

.. figure:: ../figures/IF_schematic.png
   :width: 600
   :align: center

   Top-down view of a building footprint when using immersed forcing.

If a cell is fully immersed (:math:`\beta_r = V_f = 1.0`), then the forcing term takes the following form:

.. math::

    F_{\rho u_i} = -C_{d,m} \left(\sqrt[3]{\Delta x_1 \Delta x_2 \Delta x_3}\right)^{-1} \rho u_i U

If a cell is partially immersed (:math:`0.0 < V_f < 1.0`), then a target velocity is calculated using MOST:

.. math::

    F_{\rho u_i} = -C_{d,m} \left(\sqrt[3]{\Delta x_1 \Delta x_2 \Delta x_3}\right)^{-1} \rho |U_s| (u_i - u_{i,target})

where :math:`u_{i,target} = \left(1 - V_f\right) u_{i,\textrm{MOST}}`. :math:`u_{i,\textrm{MOST}}` is defined as:

.. math::

      u_{i,\mathrm{MOST}} = \frac{u_{\*,i+1}}{\kappa} \left[ \log \left( \frac{0.5 \Delta x_i}{z_{0,\mathrm{w}}} \right) \right]

with

.. math::

          u_{\*,i+1} = U_{i+1, \textrm{tangent}} \frac{\kappa}{\log \left[\frac{1.5 \Delta x_i}{z_{0,\textrm{w}}} \right]}

This formulation is used for all three direction and we assume walls are orthogonal to cell faces.
If ``erf.if_stability_correction = false`` (which is the default), then MOST simply becomes the log law, for the
momentum and the temperature forcing alike (see :ref:`sec:IFTerrain`).
The stability corrections are available for the similarity functions ``erf.if_stability_correction = true``; however, they should only be used with extreme caution as their validity for horizontal walls is questionable.
For additional details on this formulation, please see see `Wise et al. (2025) <https://essopenarchive.org/doi/full/10.22541/essoar.176659709.97467775/v1>`_.

As for terrain (:ref:`sec:IFTerrain`), temperature forcing is also available for the building 'surface'.
However, the user should proceed with caution when specifying a surface flux or Obukhov length as this pathway is more susceptible to numerical instability as there is no temporal or spatial averaging done in the MOST formulation.
Efforts to have more realistic thermal boundary conditions using building properties and radiation are a subject of ongoing work.

Inputs that can be used with immersed forcing for buildings are as follows:

::

        erf.buildings_type             = STRING #ImmersedForcing or None
        erf.buildings_file_name        = STRING
        erf.building_if_lev_active     = INT(S)
        erf.if_Cd_scalar               = FLOAT
        erf.if_Cd_momentum             = FLOAT
        erf.if_z0                      = FLOAT
        erf.if_surf_temp_flux          = FLOAT
        erf.if_init_surf_temp          = FLOAT
        erf.if_surf_heating_rate       = FLOAT
        erf.if_Olen                    = FLOAT
        erf.if_use_most                = BOOL
        erf.if_stability_correction    = BOOL
        erf.if_implicit_drag           = BOOL
        erf.if_implicit_projection     = BOOL
        erf.immersed_forcing_substep   = BOOL

With ``erf.terrain_type = StaticFittedMesh``, height-based immersed buildings
(``eb2.geometry = terrain``, including a building text map or WRFInput
``building_heights``) wait until each level's physical ``z_phys`` mesh has been completed.
Their heights are interpreted above the local terrain surface and inverted through that actual
mapped column. This applies to idealized, Metgrid and WRFInput initialization, so
``erf.terrain_z_levels`` is not required merely to construct the building volume fraction.
Each level builds its representation from its own ``z_phys``. Explicit ``eb2.geometry = box``
buildings retain their supplied computational coordinates.

For a non-periodic ``WRFInput`` case, the building heights can instead be supplied by
a two-dimensional mass-grid variable named ``building_heights`` in a wrfinput file.  Its
values are building height above the local ground in meters.  ERF adds that height to the
level's completed ``z_phys`` surface and inverts the resulting roof through the same
``z_phys`` column.

Levels eligible for building forcing
(:math:`\sqrt{\Delta x\Delta y}\leq 50` m) request the variable even when forcing has
been disabled on that level with ``erf.building_if_lev_active``.  This permits an inactive
coarse WRFInput level to supply building data to an active, fileless finer level.  A level first uses its
own ``building_heights`` when present; if its wrfinput file omits the variable, or if the
level has no wrfinput file, it uses the closest coarser level that supplied it and
prolongates the heights piecewise constantly.  Thus a four-level run may use
``wrfinput_d01`` through ``wrfinput_d04``, or use ``wrfinput_d01`` through
``wrfinput_d03`` and create level 4 by static or adaptive refinement.  Each level still
maps the inherited physical heights through its own ``z_phys``.

``erf.building_if_lev_active`` accepts one 0/1 value per configured AMR level.  One value
is applied to every level, and the default is 1 on every level.  A zero disables building
blanking, momentum and scalar forcing, building landmask changes, and the immersed-boundary
surface energy balance on that level.  It does not disable reading ``building_heights``.
For example, in a four-level run

::

        erf.building_if_lev_active = 0 0 0 1

enables immersed buildings only on level 3.  An enabled level must also satisfy the 50 m
resolution cutoff.  This option affects immersed buildings only; it does not disable
``erf.terrain_type = ImmersedForcing``.

An explicit ``erf.buildings_file_name`` takes precedence over every wrfinput
``building_heights`` variable and remains available for a fine level whose wrfinput file
does not contain buildings.  The text-file heights are likewise interpreted as meters
above the local ground on this WRFInput path.  Idealized cases retain their existing
text-file/custom building initialization, including periodic and inflow/outflow cases.

.. _sec:IFBuildingsImplicitProjection:

With the anelastic or pseudo-incompressible solver the building faces are held by the projection as the terrain faces are
(see :ref:`sec:IFTerrain`). By default the drag is a source term and the faces between two solid cells are set to
zero after the projection, so the partial cells at the walls and the roof (and, when a box edge is
not on a cell mid-plane, the solid cells next to them) keep a divergence that advects a uniform
:math:`\theta` into a spurious source.
``erf.if_implicit_projection = true`` applies the linear drag of the building kernels inside the
projection instead: :math:`r = w\, C_{d,m} / \sqrt[3]{\Delta x_1 \Delta x_2 \Delta x_3}` on each
face, without the cap :math:`\min(1, U)` the source term applies, with :math:`w` the weight of the
kernel's drag toward zero on that face: the blanking :math:`\beta_f` on a partial face without a
wall law (a partial wall face of :math:`u` or :math:`v` not under the MOST law, or the roof face of
:math:`w`), one on an interior face, and one on every face between two solid cells, which the
explicit treatment zeroes after the projection. The MOST wall law itself adds no weight: a
horizontal wall-law face has :math:`w = 0`, and a :math:`w`-face on the roof row that carries a side
wall law keeps the roof weight :math:`\beta_f`. The kernels then apply the wall law only, on the
partial faces that carry it, and the solid faces are not zeroed afterwards. The requirements and
the choice of solver are those of the terrain case: a mesh without terrain-fitted coordinates
and ``erf.compressibility_type`` not ``FullyCompressible`` on at least
one level (a ``FullyCompressible`` level keeps the drag in the source term). A level coarser than the 50 m cutoff of the building forcing
(:math:`\sqrt{\Delta x \Delta y} > 50` m) has no building blanking, and its faces keep
:math:`\sigma = 1`. As for terrain, the faces on a non-periodic lateral domain boundary and on a
coarse/fine boundary keep :math:`\sigma = 1` and take their data from the boundary condition or the
coarse level. The ``ImmersedBuildingHeatBalance`` test (a box building whose walls and roof are
half-solid cells, uniform :math:`\theta`, four unequal boxes, 20 steps) requires the fluid-mass-weighted
mean :math:`\theta` of the domain to stay within 1e-6 K of its start with the implicit projection,
with and without ``erf.if_snap_partial_cells``, and checks that the explicit treatment exceeds that
(0.012 K measured). Two limits of the option, shared with the terrain case: a partial face of
:math:`w` on the roof row that carries a side wall law takes that law from the source term and the
roof drag from the projection, so its equilibrium velocity is lower than with both in one term
(by a factor :math:`1/(1 + \mu\,\Delta t)` with :math:`\mu` the law's rate); and the fully
solid cells still hold their :math:`\rho` and :math:`\rho\theta` while the small flow through them
(about :math:`0.5` m/s at :math:`C_{d,m} = 50` on 20 m cells) carries :math:`\rho\theta` in and
out of them, so with a non-uniform :math:`\theta` the building acts as a reservoir at its initial
value. Dropping the cap also makes the drag on a partial face in a slow wake (:math:`U < 1` m/s)
stronger than the source term's. See
`erf-model/ERF#4887 <https://github.com/erf-model/ERF/issues/4887>`_.

The default drag coefficients are different when using the fully compressible solver compared to the anelastic or
pseudo-incompressible solver (the latter defaults apply if any level is anelastic or pseudo-incompressible).
This is because the timestep of these two solvers, which get their pressure from a projection and so take no acoustic
substeps, is typically much coarser than the substep timestep of the fully compressible solver.
A larger drag coefficient will more quickly force a cell to the desired value; however, there is a stability limit related to the timestep due to the explicit form of the drag term.
The recommended values are ``erf.if_Cd_scalar = 50.0`` and ``erf.if_Cd_momentum = 500.0`` for the fully compressible solver and
``erf.if_Cd_scalar = 5.0`` and ``erf.if_Cd_momentum = 50.0`` for the anelastic and pseudo-incompressible solvers
(note that these are the default values).
The immersed forcing formulation for buildings has been rigorously tested at grid spacings of 5.0 m and less.
Caution is needed when using immersed forcing at coarser grid spacings.
If immersed forcing is causing your simulations to become unstable, the first recommendation is to reduce the drag coefficients.

Immersed forcing for buildings can be used in conjunction with the ``StaticFittedMesh`` terrain option.
The building roof is mapped through each level's completed ``z_phys`` mesh, so the volume
fraction follows the actual grid transformation and does not require ``erf.terrain_z_levels``.

An example of immersed forcing for a building located on top of a Witch of Agnesi hill is available in ``Exec/RegTests/ImmersedForcingTest``.
Additional examples are in ``Exec/RegTests/ImmersedForcingTest/wall_model`` demonstrating the wall model and different idealized thermal boundary conditions.



.. _sec:BuildingsIFInputs:

Inputs
------

Buildings by immersed forcing use the immersed-forcing inputs ``erf.if_*`` that immersed
terrain uses too; they are listed in :ref:`sec:ImmersedForcingInputs`. The selection of
the buildings and their file are in :ref:`sec:BuildingsInputs`. What holds for buildings
only:

Building immersed forcing is applied only on levels where the nominal horizontal
grid spacing satisfies :math:`\sqrt{\Delta x\,\Delta y} \leq 50\,\mathrm{m}`.
Building cells at the surface are marked as ``landmask = 2`` only on those levels;
coarser levels retain their land/sea mask and have zero building blanking masks.
The initialization-time velocity reset also follows this cutoff.
The comparison allows a relative tolerance of :math:`10^{-6}` for coordinate
roundoff at the 50 m boundary.
Immersed terrain has no such resolution cutoff.

On restart, ``landmask = 2`` values saved by older checkpoints are converted
back to land on levels where the building cutoff disables immersed forcing.
This keeps MOST and the land-surface model active on those coarse levels.

For ``erf.buildings_type = ImmersedForcing`` with either
``erf.terrain_type = StaticFittedMesh`` or ``erf.terrain_type = None``,
``erf.buildings_fc_factories`` selects the native face-centered EB factories when
set to ``true``. ``false`` uses the cell-centered building mask averaged to velocity
faces for momentum forcing. The conditional defaults preserve existing behavior:
``false`` for ``StaticFittedMesh`` (including WRFInput) and ``true`` for ``None``
(building-only idealized cases). Native face-centered factories represent the face
geometry directly, but complex building geometry may cause EB construction or solver
convergence to fail; an idealized case can now select ``false`` in that situation.
This input does not affect other terrain or building combinations.
