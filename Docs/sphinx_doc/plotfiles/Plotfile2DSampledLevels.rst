.. _sec:Plotfile2DSampledLevels:

2D sampled-level output
=======================

ERF can append fields sampled on model-index, height, or pressure targets to a
2D output stream. Use a named level set to define the vertical coordinate,
targets, fields, interpolation rule, and missing value.

For example, this configuration samples potential temperature, temperature,
water vapor, and cloud water at 850, 700, and 500 hPa:

.. code-block:: text

   erf.plot2d_level_sets_1 = upper_air

   erf.plot2d.level_set.upper_air.coordinate = pressure
   erf.plot2d.level_set.upper_air.units = hPa
   erf.plot2d.level_set.upper_air.values = 850 700 500
   erf.plot2d.level_set.upper_air.fields = theta temp qv qc

ERF appends these fields after the fixed diagnostics selected for stream 1. It
does not extrapolate beyond the model column.

Configuring a level set
-----------------------

The level-set keys define the coordinate, target values, fields, interpolation,
and missing-value behavior for a named set.

Select sampled level sets for each 2D output stream with:

.. code-block:: text

   erf.plot2d_level_sets_1 = upper_air bl_heights
   erf.plot2d_level_sets_2 = native_k

Define each level set under ``erf.plot2d.level_set.<name>.``.

Required keys:

.. code-block:: text

   erf.plot2d.level_set.<name>.coordinate = ...
   erf.plot2d.level_set.<name>.values = ...
   erf.plot2d.level_set.<name>.fields = ...

Optional keys:

.. code-block:: text

   erf.plot2d.level_set.<name>.units = ...
   erf.plot2d.level_set.<name>.interpolation = ...
   erf.plot2d.level_set.<name>.missing_value = ...

The default missing value is ``-999``. ERF does not extrapolate sampled-level
diagnostics. If a target lies outside the column, ERF writes the level set's
missing value.

On a refined level that stops below the domain top, sampling uses the cells
available in each grid and writes the missing value for targets above its top.
Every grid must start at the domain bottom; grids split in the vertical
direction are not supported for sampled-level output.

Supported vertical coordinates
------------------------------

.. list-table::
   :header-rows: 1
   :widths: 20 48 16 16

   * - Coordinate
     - Meaning
     - Units
     - Interpolation
   * - ``model_index``
     - Cell-centered model level index.
     - ``1``
     - ``none``
   * - ``height_msl``
     - Cell-centered height above mean sea level.
     - ``m``
     - ``linear``
   * - ``height_agl``
     - Cell-centered height above local terrain.
     - ``m``
     - ``linear``
   * - ``pressure``
     - Cell-centered pressure.
     - ``Pa`` or ``hPa``
     - ``linear``

ERF converts pressure targets in ``hPa`` to canonical ``Pa`` values in metadata.
Model-index values must be integers. ERF rejects unsupported coordinates and
units during input parsing. Isentropic output is not enabled because it needs a
crossing policy for non-monotonic potential-temperature columns.

Supported fields
----------------

.. list-table::
   :header-rows: 1
   :widths: 18 52 14 26

   * - Field
     - Meaning
     - Units
     - Availability
   * - ``rho``
     - Density.
     - ``kg m^-3``
     - Always available.
   * - ``theta``
     - Potential temperature.
     - ``K``
     - Always available.
   * - ``temp``
     - Temperature.
     - ``K``
     - Always available.
   * - ``pressure``
     - Pressure.
     - ``Pa``
     - Always available.
   * - ``height_msl``
     - Height above mean sea level.
     - ``m``
     - Always available.
   * - ``height_agl``
     - Height above local terrain.
     - ``m``
     - Always available.
   * - ``qv``
     - Water vapor mixing ratio.
     - ``kg kg^-1``
     - Available when the active moisture model has ``qv``.
   * - ``qc``
     - Cloud liquid water mixing ratio.
     - ``kg kg^-1``
     - Available when the active moisture model has ``qc``.
   * - ``qi``
     - Cloud ice mixing ratio.
     - ``kg kg^-1``
     - Available when the active moisture model has ``qi``.
   * - ``qr``
     - Rain mixing ratio.
     - ``kg kg^-1``
     - Available when the active moisture model has ``qr``.
   * - ``qs``
     - Snow mixing ratio.
     - ``kg kg^-1``
     - Available when the active moisture model has ``qs``.
   * - ``qg``
     - Graupel mixing ratio.
     - ``kg kg^-1``
     - Available when the active moisture model has ``qg``.
   * - ``terrain_IB_mask``
     - Immersed solid fraction at the nearest cell center.
     - ``1``
     - Available when immersed forcing provides a terrain mask; otherwise the level-set missing value is written.
   * - ``ibseb_nfaces``
     - Number of IBSEB wall faces touching the nearest fluid cell.
     - ``1``
     - Available when IBSEB is enabled; otherwise the level-set missing value is written.
   * - ``ibseb_tskin``
     - Mean IBSEB wall skin temperature at the nearest fluid cell.
     - ``K``
     - Available when IBSEB is enabled; otherwise the level-set missing value is written.
   * - ``ibseb_H``
     - Mean IBSEB wall sensible heat flux at the nearest fluid cell.
     - ``W m^-2``
     - Available when IBSEB is enabled; otherwise the level-set missing value is written.
   * - ``u_east``
     - Eastward wind.
     - ``m/s``
     - Always available.
   * - ``v_north``
     - Northward wind.
     - ``m/s``
     - Always available.
   * - ``w``
     - Vertical wind.
     - ``m/s``
     - Always available.
   * - ``wind_speed``
     - Horizontal wind speed.
     - ``m/s``
     - Always available.
   * - ``wind_dir``
     - Meteorological wind direction.
     - ``degrees``
     - Always available. ERF writes the missing value for calm winds.

Use the canonical sampled species names ``qv``, ``qc``, ``qi``, ``qr``, ``qs``,
and ``qg``. Do not use 3D derived-variable aliases such as ``qrain``, ``qsnow``,
or ``qgraup`` in sampled-level output.

If a requested moisture field is unavailable for the active moisture model, ERF
warns and skips that field. If all requested fields in a level set are
unavailable, ERF aborts with an input error.

Output names and ordering
-------------------------

Sampled-level output names follow this pattern:

.. code-block:: text

   <field>_<coordinate_tag>_<value_tag>

Examples include ``theta_p_850hPa``, ``qv_p_700hPa``, ``qc_z_agl_500m``,
``theta_z_msl_1000m``, ``theta_k_10``, ``u_east_p_850hPa``,
``v_north_p_850hPa``, ``w_z_agl_500m``, ``wind_speed_k_10``,
``wind_speed_z_agl_500m``, and ``wind_dir_k_10``.

ERF writes sampled-level variables after built-in variables in the same 2D
stream. Within sampled-level output, ERF writes variables in level-set order,
target-value order, and field order.

Interpolation and missing values
--------------------------------

For linear sampling, ERF finds adjacent cell centers :math:`k_0` and
:math:`k_1` that bracket the target coordinate :math:`C_t`.

.. math::

   F_t = (1 - w) F_{k_0} + w F_{k_1}

with

.. math::

   w = \frac{C_t - C_{k_0}}{C_{k_1} - C_{k_0}}.

The bracket test works for increasing coordinates, such as height, and
decreasing coordinates, such as pressure. Model-index sampling copies the
requested level exactly.

Moisture fields
---------------

Microphysical mass species are sampled as mixing ratios. ERF stores each
species as a conserved density :math:`\rho q_x`, so sampled output uses

.. math::

   q_x = \frac{\rho q_x}{\rho}.

ERF uses ``qv = 0`` for dry-run pressure and temperature calculations, but it
does not expose sampled ``qv`` unless the active moisture model has a water-vapor
state component.

Wind fields
-----------

Wind fields are cell-centered sampled-level diagnostics. ERF destaggers the
native face-centered velocity components to scalar cell centers before vertical
sampling. ``u_east`` and ``v_north`` are earth-relative horizontal winds. When
the run has latitude/longitude arrays (a WRF or metgrid initialization, or a
restart from one), ERF rotates the grid-relative horizontal winds by the
orientation of the grid at each mass point, measured from those arrays on the
level being written. Otherwise the grid is taken to be aligned with east and
north, and ``u_east`` and ``v_north`` equal the cell-centered ``x_velocity`` and
``y_velocity``. ``w`` is the cell-centered vertical wind.

.. note::

   Until October 2026 (ERF pull request 4700) these fields were not rotated: on
   a run with latitude/longitude arrays, ``u_east``, ``v_north`` and ``wind_dir``
   held the grid-relative winds. Output written before then that was rotated in
   post-processing should not be rotated again.

.. note::

   On a refined level the latitude and longitude are interpolated from the
   coarser level without wrapping the longitude. A refined patch that straddles
   the antimeridian (longitude ±180 degrees) therefore gets wrong longitudes in
   the cells between, and ``u_east``, ``v_north`` and ``wind_dir`` there are
   rotated by a wrong angle. Level 0 is not affected, and neither are the
   station time series, which take the angle from level 0.

``wind_speed`` is the horizontal speed computed from ``u_east`` and
``v_north``. ``wind_dir`` is the meteorological wind direction in degrees
clockwise from north, indicating where the wind comes from. ERF writes the
level-set missing value for ``wind_dir`` when the horizontal wind is calm.
``wind_dir`` is derived from the interpolated vector; ERF does not vertically
interpolate wind direction as a scalar angle.

Immersed-boundary fields
------------------------

``terrain_IB_mask``, ``ibseb_nfaces``, ``ibseb_tskin``, and ``ibseb_H`` use the
same cell-centered sources as the corresponding 3D plotfile fields. At height
or pressure targets between cell centers, ERF writes the value from the nearer
cell center; a target exactly halfway between centers uses the lower model
index. This preserves each cell's mask, face count, and wall diagnostic instead
of blending it with a neighboring free cell. Targets outside the sampled column
use the level set's ``missing_value``. When IBSEB is disabled, its three sampled
diagnostics are also the missing value, so a run without IBSEB is not read as
zero faces or zero flux. (3D plotfiles write zero in that case.)

For pressure targets, "nearer" is measured in pressure, not height. Because
pressure falls off roughly exponentially with height, the cell chosen near a
midpoint can differ from the one a height target at the same location would
select.

For example, to sample these fields together with state and wind fields at
several heights above local ground in the second 2D output stream:

.. code-block:: none

   erf.plot2d_file_2 = plt_agl
   erf.plot2d_int_2 = 60
   erf.plot2d_level_sets_2 = agl10
   erf.plot2d.level_set.agl10.coordinate = height_agl
   erf.plot2d.level_set.agl10.units = m
   erf.plot2d.level_set.agl10.values = 5.0 7.5 10.0 12.5
   erf.plot2d.level_set.agl10.fields = terrain_IB_mask ibseb_nfaces ibseb_tskin ibseb_H theta u_east v_north w wind_speed

.. _sec:Plotfile2DSampledMetadata:

AMReX metadata and NetCDF limitations
--------------------------------------

Sampled-level metadata records ``source_field`` and ``vertical_coordinate`` in
the native AMReX ``2DMetadata.json`` sidecar. NetCDF 2D output uses the same
sampled-level variable names, but it does not write sampled-level metadata
attributes. The ``interpolation`` value is ``nearest`` for immersed diagnostics
and otherwise records the configured level-set interpolation.

The sampled-level record has this form:

.. code-block:: json

   {
     "format_version": 2,
     "kind": "ERF 2D plotfile metadata",
     "n_variables": 1,
     "variables": [
       {
         "component_index": 0,
         "name": "theta_p_850hPa",
         "long_name": "Potential temperature sampled on pressure levels",
         "units": "K",
         "category": "SampledLevel",
         "missing_policy": "FillMinus999WhenUnavailable",
         "missing_value": -999,
         "source_field": "theta",
         "vertical_coordinate": {
           "type": "pressure",
           "value": 850,
           "units": "hPa",
           "canonical_value": 85000,
           "canonical_units": "Pa",
           "interpolation": "linear"
         }
       }
     ]
   }

Additional examples
-------------------

Height-above-ground example:

.. code-block:: text

   erf.plot2d_level_sets_1 = bl_heights

   erf.plot2d.level_set.bl_heights.coordinate = height_agl
   erf.plot2d.level_set.bl_heights.values = 100 500 1000
   erf.plot2d.level_set.bl_heights.fields = theta qv qc

Model-index example:

.. code-block:: text

   erf.plot2d_level_sets_1 = native_k

   erf.plot2d.level_set.native_k.coordinate = model_index
   erf.plot2d.level_set.native_k.values = 0 10 20
   erf.plot2d.level_set.native_k.fields = theta qv qc

Wind example:

.. code-block:: text

   erf.plot2d_level_sets_1 = upper_air_winds

   erf.plot2d.level_set.upper_air_winds.coordinate = pressure
   erf.plot2d.level_set.upper_air_winds.units = hPa
   erf.plot2d.level_set.upper_air_winds.values = 850 700
   erf.plot2d.level_set.upper_air_winds.fields = u_east v_north wind_speed wind_dir

Current limitations
-------------------

Isentropic levels, vorticity, potential vorticity, and staggered velocity fields
need additional sampling rules. They are not part of this sampled-level output
mode.
