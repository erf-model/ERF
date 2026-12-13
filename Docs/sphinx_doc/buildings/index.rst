.. _sec:Buildings:

Buildings
=========

This section is for runs with resolved buildings. Everything ERF needs to know about
them is collected here: how the buildings are put into the mesh, how the flow and the
heat exchange at their walls are modeled, and the inputs that control each part. A run
without buildings can skip it.

ERF can represent buildings in two ways:

- **Immersed forcing** (``erf.buildings_type = ImmersedForcing``): the buildings are a
  height map (``erf.buildings_file_name``) on the regular mesh, and source terms drive the
  flow inside them to rest and apply a wall model at their faces. This is the path most
  building cases use, and the only one the surface energy balance of the walls and roofs
  works with. See :ref:`sec:BuildingsImmersedForcing`.
- **Embedded boundary from an STL mesh** (``erf.buildings_stl_file``): a
  three-dimensional triangle mesh, optionally combined with the terrain, cut into the mesh
  as an embedded boundary. It resolves overhangs and vertical walls exactly. See
  :ref:`sec:EBBuildingsSTL`.

With immersed forcing, the walls and roofs can carry their own surface energy balance
(``erf.ibseb.enable``), with shortwave, shadows, longwave exchange, sensible heat and
conduction into the walls. See :ref:`sec:IBSEB`.

.. toctree::
   :maxdepth: 1

   ImmersedForcing
   SurfaceEnergyBalance
   STLGeometry

Buildings also appear, in a line or two, in other parts of the documentation:

- the shared immersed-forcing inputs ``erf.if_*``, used by immersed terrain too:
  :ref:`sec:ImmersedForcingInputs`;
- the two-stream radiation over buildings (``erf.ibseb.two_stream_buildings``) and the
  ground under the building footprints: :ref:`sec:IBSEB` and :ref:`Radiation`;
- the heat of a fire placed around buildings: :ref:`sec:FireCoupling`;
- the ``ibseb_*`` plotfile variables: :ref:`sec:IBSEBInputs`.

.. _sec:BuildingsInputs:

Inputs
------

These inputs select how buildings are represented. The inputs of each part are listed
on its own page: :ref:`sec:BuildingsIFInputs`, :ref:`sec:IBSEBInputs` and
:ref:`sec:EBBuildingsSTLInputs`.


+----------------------------------+----------------------------------------------------------+--------------------+------------------+
| Parameter                        | Definition                                               | Acceptable Values  | Default          |
+==================================+==========================================================+====================+==================+
| **erf.buildings_type**           | how buildings are represented; see                       | None,              | None             |
|                                  | :ref:`sec:BuildingsImmersedForcing`;                     | ImmersedForcing    |                  |
|                                  | ImmersedForcing is not supported with                    |                    |                  |
|                                  | ``erf.terrain_type`` = EB or ImmersedForcing             |                    |                  |
+----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.buildings_file_name**      | text file of building heights for                        | String             | NONE             |
|                                  | ``erf.buildings_type = ImmersedForcing``, in the format  |                    |                  |
|                                  | of ``erf.terrain_file_name`` (see :ref:`inputs-terrain`);|                    |                  |
|                                  | it may cover only part of the domain: the height is      |                    |                  |
|                                  | zero outside the table; non-periodic WRFInput and        |                    |                  |
|                                  | Metgrid cases store only that local footprint during EB  |                    |                  |
|                                  | construction; in a non-periodic WRFInput case it takes   |                    |                  |
|                                  | precedence over the optional ``building_heights``        |                    |                  |
|                                  | variable in the wrfinput files                            |                    |                  |
+----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.buildings_fc_factories**   | use native face-centered EB factories for immersed       | Boolean            | conditional      |
|                                  | buildings with ``StaticFittedMesh`` or no terrain;       |                    |                  |
|                                  | default false for the former and true for the latter;    |                    |                  |
|                                  | set false for complex idealized building geometry;       |                    |                  |
|                                  | :ref:`sec:BuildingsIFInputs`                             |                    |                  |
+----------------------------------+----------------------------------------------------------+--------------------+------------------+
| **erf.building_if_lev_active**   | enable immersed-building blanking, forcing, landmask     | 0 or 1 per level  | 1 on every       |
|                                  | changes and IBSEB on each AMR level; one value applies   |                    | level            |
|                                  | to every level; input building heights are still read;   |                    |                  |
|                                  | :ref:`sec:BuildingsIFInputs`                             |                    |                  |
+----------------------------------+----------------------------------------------------------+--------------------+------------------+
