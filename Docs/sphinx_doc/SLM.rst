.. _SLM:

Simplified Land-surface Model (SLM)
===================================

The original formulation and evaluation of the Simplified Land Model (SLM) are
documented in Lee, J. M., and M. Khairoutdinov (2015), *A Simplified Land Model
(SLM) for use in cloud-resolving models: Formulation and evaluation*, Journal
of Advances in Modeling Earth Systems, 7, 1368--1392,
`doi:10.1002/2014MS000419 <https://doi.org/10.1002/2014MS000419>`_. Readers
should consult that publication for the complete original model formulation.

:ref:`sec:ForceRestoreVsSLMNoahMP` compares SLM with Noah-MP and the force-restore surface
energy balance of the two-stream radiation model.

This page documents only the recent changes made to improve SLM and make its
behavior more comparable to other contemporary land-surface models. These
changes include selected formulations adapted from NoahMP, updates inherited
from gSAM-SLM, and SLM-specific corrections to the surface energy and water
budgets. SLM remains a simplified land model; it is not a complete
implementation of NoahMP.

The Simplified Land-surface Model (SLM) supplies lower-boundary sensible-heat,
latent-heat, and momentum fluxes for land cells.  Select it with
``erf.land_surface_model = "SLM"``.  SLM uses the ``slm.`` input prefix.

SLM can initialize a horizontally uniform land surface from the input file or
read land-surface fields from ``WRFInput`` or from metgrid (``met_em``) files.  The soil layers are ordered from
the surface downward.  ``slm.soil_dz`` gives the thickness of each layer in m
and must contain exactly ``slm.nsoil`` values.  An idealized run must set it.
A run initialized from ``WRFInput`` or metgrid files may leave ``slm.nsoil``
and ``slm.soil_dz`` unset, and SLM then takes the layers of the data: the
file's ``DZS`` for ``WRFInput``, the Noah layers (0.1, 0.3, 0.6 and 1.0 m) for
metgrid.  If they are set, they must match those layers, and the run stops
with a message giving the data's layers if they do not.

Build and coupling requirements
-------------------------------

SLM is part of the standard ERF build.  It is coupled through the ERF surface
layer and is normally used with a land lower boundary.  Terrain-fitted
coordinates can be used; SLM receives the physical-height field from ERF when
terrain is active.

Basic configuration
-------------------

The minimum idealized uniform-initialization configuration supplies the
soil-layer thicknesses and initial soil/vegetation properties.  For example:

.. code-block:: text

   erf.land_surface_model = "SLM"
   slm.nsoil = 7
   slm.soil_dz = 0.02 0.04 0.08 0.16 0.32 0.64 1.28
   slm.landtype0 = 1
   slm.LAI0 = 3.0
   slm.clay0 = 34.0
   slm.sand0 = 10.0
   slm.sw0 = 0.50
   slm.st0 = 300.0

For real cases using ``erf.init_type == WRFInput`` or ``Metgrid``, the minimal
configuration is

.. code-block:: text

   erf.land_surface_model = "SLM"

with the soil layers taken from the data, as above; see also
:ref:`sec:slm-metgrid-init`.

Core soil and surface options
-----------------------------

+----------------------------------+----------------------------------------------------------+----------------------+------------------+
| Parameter                        | Definition                                               | Acceptable Values    | Default          |
+==================================+==========================================================+======================+==================+
| **slm.nsoil**                    | number of soil layers                                    | Integer >= 2         | 7; the data's    |
|                                  |                                                          |                      | for WRFInput and |
|                                  |                                                          |                      | Metgrid          |
+----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **slm.soil_dz**                  | SLM layer layout: thickness of each soil layer [m],      | Real > 0; exactly    | must be set;     |
|                                  | from the surface downward; the number of values must     | ``nsoil`` values     | the data's for   |
|                                  | equal ``nsoil``. For WRFInput and Metgrid it must match  |                      | WRFInput and     |
|                                  | the data's layers (``DZS``, or the Noah layers).         |                      | Metgrid          |
+----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **slm.landtype0**                | initial land-use category applied over the domain        | Integer land type    | 16               |
+----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **slm.LAI0**                     | initial leaf-area index                                  | Real >= 0            | 0.0              |
+----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **slm.clay0**                    | clay fraction/content for each soil layer [%]; not read  | One Real in [0,100]  | required unless  |
|                                  | when initializing from ``WRFInput`` or ``Metgrid``       | ``nsoil`` Reals      |                  |
+----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **slm.sand0**                    | sand fraction/content for each soil layer [%]; not read  | One Real in [0,100]  | required unless  |
|                                  | when initializing from ``WRFInput`` or ``Metgrid``       | ``nsoil`` Reals      |                  |
+----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **slm.sw0**                      | initial soil wetness fraction for each layer; not read   | One Real in [0,1]    | must be set      |
|                                  | when initializing from ``WRFInput`` or ``Metgrid``       | ``nsoil`` Reals      |                  |
+----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **slm.st0**                      | initial soil temperature [K] for each layer; not read    | One Real or          | must be set      |
|                                  | when initializing from ``WRFInput`` or ``Metgrid``       | ``nsoil`` Reals      |                  |
+----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **slm.relax_hgt**                | depth-dependent soil nudging weights; read when either   | One Real in [0,1] or | required when    |
|                                  | soil nudging option is enabled                           | ``nsoil`` Reals      | nudging is on    |
+----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **slm.soiltnudging**             | nudge soil temperature toward reference values           | Boolean              | false            |
+----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **slm.soilwnudging**             | nudge soil wetness toward reference values               | Boolean              | false            |
+----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **slm.tausoil**                  | soil nudging time scale [s]                              | Real > 0             | 86400.0          |
+----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **slm.tabs_s**                   | prescribed/fallback surface temperature [K]; WRFInput    | Real                 | 0.0              |
|                                  | land-cell surface temperature comes from ``TSK``         |                      |                  |
+----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **slm.t00**                      | constant temperature offset used in the surface          | Real [K]             | 300.0            |
|                                  | temperature field                                        |                      |                  |
+----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **slm.z0_soil**                  | bare-soil roughness length [m]                           | Real > 0             | 0.01             |
+----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **slm.mws_mx0**                  | maximum puddle-water storage [mm]                        | Real >= 0            | 50.0             |
+----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **slm.Rc_max**                   | maximum stomatal resistance [s/m]                        | Real > 0             | 5000.0           |
+----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **slm.T_opt**                    | optimum temperature for transpiration [K]                | Real                 | 298.0            |
+----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **slm.zref**                     | atmospheric reference height above the surface [m]       | Real > 0             | 0.5              |
+----------------------------------+----------------------------------------------------------+----------------------+------------------+

Parameter tables and external forcing
---------------------------------------

+----------------------------------+----------------------------------------------------------+----------------------+------------------+
| Parameter                        | Definition                                               | Acceptable Values    | Default          |
+==================================+==========================================================+======================+==================+
| **slm.use_parameter_file**       | use values from the parameter file; otherwise use        | Boolean              | false            |
|                                  | built-in MODIS/STAS radiation values                     |                      |                  |
+----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **slm.parameter_file**           | parameter-table filename used when                       | String               | NoahmpTable.TBL  |
|                                  | ``use_parameter_file`` is true                           |                      |                  |
+----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **slm.veg_dataset**              | vegetation dataset within the parameter file             | ``usgs``, ``modis``  | ``modis``        |
+----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **slm.soil_dataset**             | soil dataset within the parameter file                   | ``stas``,            | ``stas``         |
|                                  |                                                          | ``stas_ruc``         |                  |
+----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **slm.interpolate_lai**          | interpolate monthly LAI and SAI tables using Noah-MP's   | Boolean              | false            |
|                                  | mid-month convention; MODIS only; USGS aborts.           |                      |                  |
+----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **slm.lai**                      | monthly LAI table, one row per month and one column per  | Table of Reals;      | Noah-MP table    |
|                                  | land type; overrides the parameter-file climatology      | 12 rows              | or required      |
|                                  |                                                          |                      | without one      |
+----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **slm.sai**                      | monthly SAI table, one row per month and one column per  | Table of Reals;      | Noah-MP table    |
|                                  | land type; must match LAI and overrides the file values  | 12 rows              | or required      |
|                                  |                                                          |                      | without one      |
+----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **slm.use_param_tbl**            | use WRF/Noah-style vegetation parameter table            | Boolean              | false            |
+----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **slm.vegparam**                 | vegetation parameter table used when                     | Table of Reals       | required when    |
|                                  | ``use_param_tbl`` is true                                |                      | use_param_tbl    |
|                                  |                                                          |                      | is true          |
+----------------------------------+----------------------------------------------------------+----------------------+------------------+
| **slm.rad_input_file**           | NetCDF radiation-forcing file containing SW/LW and       | String               | empty            |
|                                  | cosine-zenith-angle fields; requires NetCDF support      |                      |                  |
+----------------------------------+----------------------------------------------------------+----------------------+------------------+

When ``use_parameter_file`` is false, SLM uses built-in typical MODIS/STAS
values for canopy parameters and soil properties.
When it is true, values from the parameter file are used directly.
Initializing from WRFInput or Metgrid requires ``use_parameter_file = true``.
With ``slm.interpolate_lai = true``, SLM uses the Noah-MP MODIS vegetation
block's monthly LAI and SAI climatology by default.  Supplying both ``slm.lai``
and ``slm.sai`` overrides that climatology; without a parameter file, both
input tables are required.
SLM follows Noah-MP's equal-year-fraction, mid-month convention: the January
through December values in ``slm.lai`` and ``slm.sai`` are valid at the centers
of their respective climatological months.  With WRFInput or Metgrid, columns
at negative latitude use the same half-year seasonal shift as Noah-MP; without
a latitude field, SLM uses the sign of ``erf.latitude`` (default 90 degrees).
This setting matches Noah-MP's timing and hemisphere convention only: SLM does
not apply Noah-MP's post-interpolation rules that zero SAI below 0.05 and then
zero LAI when SAI is zero or LAI is below 0.05.

``use_parameter_file`` and ``use_param_tbl`` are mutually exclusive.  When
``use_param_tbl`` is true, SLM reads the ``slm.vegparam`` table for
WRF/Noah-style LAI and vegetation-fraction handling.  The
parameter-file datasets must be ``usgs`` or ``modis`` for vegetation and
``stas`` or ``stas_ruc`` for soil.  The radiation file is expected to contain
the variables ``SWVIS``, ``SWNIR``, ``SWVISD``, ``SWNIRD``, ``COSZRS``, and
``LWDS`` with dimensions matching the horizontal SLM grid.

WRFInput initialization
------------------------

With ``erf.init_type = WRFInput``, SLM reads the mapped land-surface fields
from the WRF input data, including soil thickness and temperature/moisture,
LAI, vegetation and soil type, skin temperature, and vegetation fractions.
The uniform ``clay0``, ``sand0``, ``sw0``, and ``st0`` values are therefore not
used in this mode; clay and sand are derived from the WRF soil type.

``slm.nsoil`` and ``slm.soil_dz`` may be left unset, and SLM then takes its
layers from the file's ``DZS``, which is also the soil thickness its physics
uses.  If they are set they must match ``DZS``.

The active WRF-to-SLM field mapping is:

+----------------+----------------------------------------------------------+
| WRF name       | SLM variable and description                             |
+================+==========================================================+
| **DZS**        | ``soil_thickness``: thickness of each soil layer         |
+----------------+----------------------------------------------------------+
| **ZS**         | ``node_z``: depth/elevation of soil-layer nodes          |
+----------------+----------------------------------------------------------+
| **TSLB**       | ``tsoil``: soil temperature                              |
+----------------+----------------------------------------------------------+
| **SMOIS**      | ``wsoil``: soil wetness                                  |
+----------------+----------------------------------------------------------+
| **LAI**        | ``lai``: leaf-area index                                 |
+----------------+----------------------------------------------------------+
| **IVGTYP**     | ``vegtype``: vegetation type                             |
+----------------+----------------------------------------------------------+
| **ISLTYP**     | ``soiltype``: soil type                                  |
+----------------+----------------------------------------------------------+
| **TSK**        | ``tsurf``: surface/skin temperature                      |
+----------------+----------------------------------------------------------+
| **VEGFRA**     | ``veg_frac``: vegetation fraction                        |
+----------------+----------------------------------------------------------+
| **SHDMIN**     | ``veg_frac_min``: yearly minimum vegetation fraction     |
+----------------+----------------------------------------------------------+
| **SHDMAX**     | ``veg_frac_max``: yearly maximum vegetation fraction     |
+----------------+----------------------------------------------------------+

The WRFInput values are post-processed on the first SLM advance.  The
topmost soil layer—the layer immediately below the atmospheric surface—is
indexed internally by ``d_khi_lsm`` and supplies the soil-side surface values.
For each horizontal cell, SLM performs the following operations:

* WRF soil moisture is divided by the SLM soil porosity.  Thus the SLM ``wsoil``
  value is a normalized wetness fraction, with saturation represented relative to
  ``poro_soil``.

For WRF ``ISLTYP`` values 1--19, SLM assigns the following sand and clay
contents to every soil layer in the cell.

+----------+-----------------------+----------+----------+
| ISLTYP   | Soil type             | Sand [%] | Clay [%] |
+==========+=======================+==========+==========+
| 1        | Sand                  | 92.0     | 3.0      |
+----------+-----------------------+----------+----------+
| 2        | Loamy sand            | 82.0     | 6.0      |
+----------+-----------------------+----------+----------+
| 3        | Sandy loam            | 65.0     | 10.0     |
+----------+-----------------------+----------+----------+
| 4        | Silt loam             | 20.0     | 15.0     |
+----------+-----------------------+----------+----------+
| 5        | Silt                  | 8.0      | 12.0     |
+----------+-----------------------+----------+----------+
| 6        | Loam                  | 40.0     | 20.0     |
+----------+-----------------------+----------+----------+
| 7        | Sandy clay loam       | 60.0     | 30.0     |
+----------+-----------------------+----------+----------+
| 8        | Silty clay loam       | 20.0     | 40.0     |
+----------+-----------------------+----------+----------+
| 9        | Clay loam             | 32.0     | 34.0     |
+----------+-----------------------+----------+----------+
| 10       | Sandy clay            | 52.0     | 42.0     |
+----------+-----------------------+----------+----------+
| 11       | Silty clay            | 6.0      | 47.0     |
+----------+-----------------------+----------+----------+
| 12       | Clay                  | 20.0     | 60.0     |
+----------+-----------------------+----------+----------+
| 13       | Organic material      | 0.1      | 0.1      |
+----------+-----------------------+----------+----------+
| 14       | Water                 | 0.1      | 0.1      |
+----------+-----------------------+----------+----------+
| 15       | Bedrock               | 0.1      | 0.1      |
+----------+-----------------------+----------+----------+
| 16       | Other/urban           | 0.1      | 0.1      |
+----------+-----------------------+----------+----------+
| 17       | Playa                 | 20.0     | 60.0     |
+----------+-----------------------+----------+----------+
| 18       | Lava                  | 0.1      | 0.1      |
+----------+-----------------------+----------+----------+
| 19       | White sand            | 92.0     | 3.0      |
+----------+-----------------------+----------+----------+

Categories 8 and 9 follow the STAS table in ``NoahmpTable.TBL`` (8 is silty clay
loam, 9 is clay loam). Categories 17--19 take the sand and clay of the STAS
class whose hydraulic parameters they match (playa = clay, white sand = sand,
lava = bedrock-like). SLM aborts if a land cell has a soil category outside
[1, 19]. Water cells are not checked, since they often carry ISLTYP 14 or 0.

WRF land categories are read as MODIS categories in [0, 21]. Categories 0, 17
(water) and 21 (``islake``, lake) are water cells, and every other one in that
range is kept as is; in particular urban (13) stays urban. WRF's urban local
climate zones, ``LCZ_1`` to ``LCZ_11`` at categories 51--61 (from WPS with
``use_wudapt_lcz = 1``, or from the W2W tool), are urban cells: SLM takes them as
urban and built-up (13) and prints how many cells held one. Any other category,
or one that is not a number, stops the run.

All eleven zones become the one SLM urban surface. LCZ 1 (compact high-rise),
LCZ 9 (sparsely built) and LCZ 10 (heavy industry) get the same canopy height,
roughness, displacement height, albedo and impervious fraction (0.75), although
WRF's ``URBPARM_LCZ.TBL`` gives them very different buildings and impervious
fractions; SLM does not read ``FRC_URB2D`` either. Noah-MP without an urban
canopy model makes the same simplification. A zone therefore marks a cell as
urban, but does not change its urban surface.

The category-specific defaults applied by this branch are:

+----------------------+----------------------------------------------------------+
| Category             | Values assigned by SLM                                   |
+======================+==========================================================+
| Water (land type 17  | ``landmask = 0``; ``landtype = 0``;                      |
| or ``islake`` = 21)  | ``vegetype = 0``; ``vege_YES = 0``; soil temperature     |
|                      | ``= 273.16 K``; surface emissivity ``= 0.98``; and all   |
|                      | visible/NIR direct and diffuse albedos ``= 0.06``.       |
+----------------------+----------------------------------------------------------+
| Land type 1--16 and  | The WRF land type is used as is. Types 1--12, 14 and     |
| 18--20               | 18--20 take ``ztop``, ``z0_sfc``, ``Khai_L``, ``Rc_min``,|
|                      | ``Rgl`` and ``hs_rc`` from the MODIS block of            |
|                      | ``NoahmpTable.TBL``.                                     |
+----------------------+----------------------------------------------------------+

The local surface fields are initially allocated with vegetation fraction
one.  WRF vegetation fractions replace that default before category handling;
water-category cells subsequently receive the zero vegetation values listed
above.  The configured ``slm.landtype0`` and ``slm.LAI0`` defaults are used by
the non-WRFInput path and are overwritten by WRF fields in this path.

.. _sec:slm-metgrid-init:

Metgrid initialization
----------------------

With ``erf.init_type = Metgrid``, ERF builds from each level's ``met_em`` file
for the start time the fields that WRF's ``real.exe`` writes to a wrfinput file,
doing exactly what ``real.exe`` (WRF v4.7.1) does with them for Noah-MP
(``sf_surface_physics = 4``, ``num_soil_layers = 4``, the other namelist
settings at their defaults), and hands them to SLM, which then initializes
exactly as described above for WRFInput.  Checked against ``real.exe`` on GFS
``met_em`` files, every field agrees to single-precision rounding.  The steps,
in ``real.exe``'s order (the full specification is in ERF issue
`#5514 <https://github.com/erf-model/ERF/issues/5514>`__):

* **Lakes:** ``LU_INDEX`` equal to ``ISLAKE`` becomes ``ISWATER``; with
  ``TAVGSFC`` in the file, lakes take it as ``TSK`` and ``SST``, and any
  ``SST`` outside 150--400 K takes the surface air temperature (``TT``).
  Data without a lake category (no ``ISLAKE``) instead fills an ``SST``
  outside 150--400 K over water with ``TAVGSFC``, ``SKINTEMP`` or ``TT``, the
  first in that range.
* **TSK** is ``SKINTEMP``, replaced over water by ``SST`` where that is between
  170 and 400 K.
* **Elevation:** ``TMN`` is ``SOILTEMP`` reduced from sea level to ``HGT_M``
  over land, at 6.5 K/km.  Where the file has ``SOILHGT``, ``TSK`` and the
  soil temperatures are reduced from ``SOILHGT`` to ``HGT_M`` over land the
  same way (unless ``SOILHGT`` is outside -1000 to 10000 m or differs from
  ``HGT_M`` by more than 3000 m).
* **TSLB**, **SMOIS**: the ``ST*`` and ``SM*`` soil layers (e.g. ``ST000010``
  for 0--10 cm), each at its midpoint in whole cm, interpolated linearly in
  depth to the Noah layer centers (0.05, 0.25, 0.7 and 1.5 m) with ``TSK`` at
  the surface and ``TMN`` at 3 m, and the top and bottom moisture extended to
  them.  Over water, ``SST`` (or ``TSK`` without it) and 1.
* **ISLTYP** is ``SCT_DOM`` and **IVGTYP** is ``LU_INDEX``; soil water over
  land becomes category 8, and any other soil category over water becomes soil
  water.
* **LANDMASK** and **XLAND** are made from ``IVGTYP``: water where it is
  ``ISWATER``.  Over water, ``TMN`` and ``TSK`` are ``SST`` where that is
  between 170 and 400 K, and otherwise ``TMN`` is ``TSK``.
* **Out of range values:** a ``TSK`` outside 170--400 K takes ``TMN`` (or
  ``SST``); a ``TMN`` over land outside it takes ``TSK`` (or ``SST``).  A land
  column whose top soil moisture is below 0.005 gets 0.005 throughout.  A land
  column whose top soil temperature is outside 170--400 K is made from ``TSK``
  and ``TMN`` with ``real.exe``'s formula (see issue
  `#5613 <https://github.com/erf-model/ERF/issues/5613>`__).  Where
  ``real.exe`` would stop, so does ERF.
* **Sea ice:** ``SEAICE`` of 0.5 or more, or water with ``TSK`` below 100 K,
  makes a point land ice (``ISICE``, soil category 16, 3 m of ice from ``TSK``
  down to 271.4 K, ``VEGFRA`` 0).
* **Consistency:** a point whose land mask still disagrees with its categories
  is made land (category 5, soil 8) if it has a soil temperature, or else water.
  ``LU_INDEX`` keeps its value there, as in ``real.exe``.
* **VEGFRA**, **LAI**: the monthly ``GREENFRAC`` and ``LAI12M`` interpolated to
  the start date in whole days, each monthly value applying on the 15th of its
  month (the hour is ignored, as in ``real.exe``).  **SHDMIN**, **SHDMAX**:
  the smallest and largest monthly ``GREENFRAC``.
* **DZS**, **ZS**: the Noah layers, thicknesses 0.1, 0.3, 0.6 and 1.0 m.

The fields Noah-MP needs beyond these (``TMN``, ``SNOW``, ``SNOWH``,
``SNOWC``, ``SEAICE``, ``XLAND``, ``HGT``, ``XLAT``, ``XLONG``, and the map
factors) are built the same way.  ERF's land mask at the start time is the
``LANDMASK`` built here, as it is ``real.exe``'s in a WRFInput run.

The skin temperature the surface layer takes over water is set as ``real.exe``
and WRF set ``TSK``.  At the start time it is the ``TSK`` built here (so a lake
takes ``TAVGSFC`` when the file has it).  ERF interpolates between the
``met_em`` times, the counterpart of WRF's ``sst_update = 1``, so at each later
time a water point takes the ``SST`` that ``real.exe`` writes to ``wrflowinp``
for that time where it lies between 250 and 350 K, and keeps the value of the
time before elsewhere, as WRF does.  The land and water points stay those of the
start time, so sea ice that forms or melts later does not change them.

The soil layers in a met_em file depend on the source dataset (GFS gives
0--10, 10--40, 40--100 and 100--200 cm; ERA5 gives 0--7, 7--28, 28--100 and
100--289 cm), so they are found from the variable names.

Requirements:

* The Noah layers, ``slm.nsoil = 4`` and ``slm.soil_dz = 0.1 0.3 0.6 1.0``,
  which SLM takes when the two are left unset.
* The met_em file must contain ``LANDMASK``, ``SKINTEMP``, ``LU_INDEX``,
  ``SCT_DOM``, ``SOILTEMP``, ``HGT_M``, ``XLAT_M``, ``XLONG_M``, ``GREENFRAC``,
  ``LAI12M``, matching ``ST*``/``SM*`` soil layers, and the global attributes
  ``ISWATER``, ``ISICE`` and ``ISOILWATER``.  ``SST``, ``SEAICE``,
  ``SOILHGT``, ``TAVGSFC``, ``SNOW``, ``SNOWH`` and ``ISLAKE`` are used when
  present.  With ``TAVGSFC``, or without ``ISLAKE``, the file must also contain
  ``TT`` and ``LANDUSEF``.
* SLM's tables assume the MODIS land-use categories; a warning is printed if the
  file's ``MMINLU`` is not a MODIS dataset.

Every level reads its land state from its own met_em file
(``erf.nc_init_file_<lev>``), so a finer level gets that file's higher-resolution
land use and soil, and the same coastline as its ``LANDMASK``.

Each rank reads only the columns of its own grids.  At most
``erf.metgrid_max_readers`` ranks (default 256) read the file at the same time.

An example is ``Exec/RegTests/MetGrid/inputs_metgrid_slm``.  The regression test
``Metgrid_SLM_RealParity`` initializes SLM from a 32 x 32 window of a GFS ``met_em``
pair (``Tests/test_files/Metgrid_SLM_RealParity``) and checks its initial state and
ERF's land mask against the land fields ``real.exe`` wrote from the same files.

Diagnostics and coupling
------------------------

SLM exports surface temperature, albedos, emissivity, and surface fluxes to
the ERF surface-layer and radiation couplings.  Its internal soil and canopy
fields are available through SLM plotfile/checkpoint output.  Reference-file
testing additionally updates the atmospheric reference state and surface
forcing from the files listed above.

Recent physics changes
----------------------

1. Scope and relationship to the original SLM
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The updated implementation retains the multilayer soil-temperature and
soil-water framework of SLM while replacing or extending selected surface and
vegetation processes. The principal changes are:

* NoahMP-format soil, vegetation, and radiation parameters;
* NoahMP-derived canopy and ground radiation;
* NoahMP-derived undercanopy, leaf-boundary, stomatal, and soil-vapor
  resistances;
* revised root-zone water stress and layer-specific transpiration extraction;
* a prognostic canopy energy and water balance;
* a massless ground-skin temperature and an explicit ground surface-energy
  balance; and
* revised interception, pond storage, infiltration, evaporation, and
  saturation corrections.

Not all of these changes are direct ports from NoahMP. Canopy-temperature
subcycling and rain cooling follow gSAM-SLM, while several water-budget and
initialization changes are specific corrections in the ERF SLM implementation.

2. Summary of the updated time step
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The ordering of the surface calculations is important because each process
uses state produced by an earlier process. On each SLM advance, the updated
implementation:

#. applies optional soil-temperature and soil-water nudging;
#. updates time-varying LAI and SAI;
#. computes canopy and ground radiation;
#. intercepts precipitation and updates canopy water storage;
#. computes surface-layer transfer coefficients;
#. computes undercanopy, leaf-boundary, stomatal, and soil resistances;
#. subcycles the canopy energy and moisture balance;
#. solves the massless ground-skin energy balance;
#. advances soil water, including evaporation and transpiration sinks; and
#. advances soil temperature using the skin-to-soil conductive heat flux.

The canopy and ground fluxes are subsequently combined to form the surface
fluxes supplied to the atmosphere. This ordering is an SLM implementation
choice and should not be interpreted as the time-integration sequence of the
full NoahMP model.

3. NoahMP parameter tables
^^^^^^^^^^^^^^^^^^^^^^^^^^^

The parameter-file options and accepted datasets are listed above. The recent
physics changes use additional values from the selected NoahMP blocks.

The selected NoahMP soil table supplies the following SLM properties:

.. list-table::
   :widths: 18 47 35
   :header-rows: 1

   * - NoahMP name
     - SLM use
     - Conversion
   * - ``MAXSMC``
     - Soil porosity or saturated moisture content
     - None
   * - ``REFSMC``
     - Volumetric moisture at field capacity
     - None
   * - ``WLTSMC``
     - Volumetric moisture at the wilting point
     - None
   * - ``SATPSI``
     - Saturated matric potential
     - Positive m to negative mm
   * - ``BB``
     - Clapp--Hornberger hydraulic exponent
     - None
   * - ``SATDK``
     - Saturated hydraulic conductivity
     - m/s to mm/s

The vegetation table can replace SLM defaults for minimum stomatal resistance
(``RS``), radiation stress (``RGL``), leaf orientation (``XL``), vapor-pressure
deficit sensitivity (``HS``), rooted-layer count (``NROOT``), canopy height
(``HVT``), roughness length (``Z0MVT``), canopy biomass heat capacity
(``CBIOM``), and characteristic leaf dimension (``DLEAF``). The radiation
calculation additionally uses the leaf and stem visible/NIR reflectances and
transmittances, crown radius ``RC``, canopy-bottom height ``HVB``, tree density
``DEN``, and canopy wind-extinction parameter ``CWPVT``.

After table values replace SLM defaults, all dependent soil and vegetation
properties are recomputed. This prevents derived conductivities, moisture
thresholds, emissivities, interception capacities, or radiation coefficients
from retaining values calculated from the old defaults.

The reader validates category counts, required parameter blocks, duplicate or
missing values, optical properties outside [0,1], invalid canopy geometry, and
land or soil categories outside the selected table. ``NROOT`` must be an
integer between zero and ``slm.nsoil``.

4. NoahMP-derived canopy and ground radiation
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The updated SLM radiation follows the NoahMP canopy-radiation formulation. It
uses separate direct and diffuse fluxes in visible and near-infrared bands:

* direct visible and near-infrared shortwave;
* diffuse visible and near-infrared shortwave;
* atmospheric downwelling longwave; and
* cosine of the solar zenith angle.

These quantities normally come from the atmospheric radiation model. They may
also be supplied from ``slm.rad_input_file``, a NetCDF file containing
``SWVIS``, ``SWNIR``, ``SWVISD``, ``SWNIRD``, ``COSZRS``, and ``LWDS`` on the
SLM horizontal grid.

The canopy optical calculation retains LAI and SAI as separate quantities.
Leaf and stem optical properties are weighted by their fractions of the total
vegetation area index

.. math::

   VAI = LAI + SAI.

A modified two-stream calculation partitions incoming solar energy into
reflected radiation, radiation absorbed by vegetation, and radiation absorbed
by the ground. It accounts for canopy orientation, direct and diffuse beams,
vegetation fraction, and canopy gaps. The shortwave terms obey the budget

.. math::

   SW_{in} = SW_{reflected} + SW_{canopy,abs} + SW_{ground,abs}.

Bare-soil cells bypass the canopy two-stream calculation and use the
moisture-dependent ground albedo directly.

The longwave calculation treats the canopy and ground as separate emitting
surfaces. With canopy emissivity :math:`\epsilon_v`, ground emissivity
:math:`\epsilon_g`, canopy temperature :math:`T_v`, ground-skin temperature
:math:`T_g`, and atmospheric downwelling longwave :math:`LW_\downarrow`, the
calculation includes atmospheric absorption, canopy and ground emission, and
multiple reflection between the canopy and ground. The SLM radiation budget
uses positive absorbed energy, whereas the corresponding NoahMP intermediate
longwave terms use positive upward energy loss; the implementation changes the
sign when storing absorbed longwave energy.

The effective surface emissivity of the canopy-ground system is

.. math::

   \epsilon_{sfc} = \epsilon_v + \epsilon_g(1-\epsilon_v)
                    + \epsilon_v(1-\epsilon_v)(1-\epsilon_g).

The temperature supplied as the radiometric skin temperature is diagnosed from
the upward longwave flux and this effective emissivity. It is therefore not, in
general, equal to canopy temperature, ground-skin temperature, or top-soil
temperature.

5. Radiation assumptions and limitations
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The current updated SLM radiation is limited to snow-free and ice-free land
surfaces. The source contains NoahMP snow-aging and BATS snow-albedo routines,
but snow cover, snow depth, snow water equivalent, and snowfall are currently
set to zero in the radiation driver. Lake and ice radiation paths are likewise
not active. The canopy must also stay above freezing; a vegetated cell with a
canopy at or below 273.15 K stops the run (see `9. Canopy energy and water
balance`_). Complete snow and ice treatment in SLM will be added in a separate
pull request.

The ground-albedo calculation currently uses a fixed soil-color category from
the NoahMP albedo table. The modified two-stream and BATS option identifiers
are also fixed internally rather than exposed as user inputs. These
restrictions should be considered when comparing SLM albedo or surface-energy
budgets with a complete NoahMP simulation.

6. Vegetation structure and seasonal state
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Recent changes keep LAI and SAI separate instead of accumulating SAI into LAI.
Their sum is used only where a process depends on total vegetation area. This
distinction is required by the NoahMP optical properties, because leaves and
stems have different reflectances and transmittances.

When monthly tables are enabled, SLM linearly interpolates LAI and SAI between
the current and following month. Bare-soil cells retain zero LAI and SAI. After
each update, SLM recomputes the leaf-angle coefficients, vegetation emissivity,
precipitation-extinction coefficient, and canopy water-storage capacity.

Vegetation emissivity is now based on the leaf-angle extinction coefficients
:math:`\phi_1` and :math:`\phi_2`:

.. math::

   \epsilon_v = 0.97\left[1-
      \exp\left(-\left(\phi_1+\phi_2\right)LAI\right)\right].

The canopy water-storage capacity includes contributions from foliage and
woody area: the maximum canopy water storage is ``0.1 * (LAI + SAI)``. Initial
surface emissivity is weighted by vegetation fraction, and the initial surface
albedos are set to 0.2 until the radiation scheme updates them.

7. Aerodynamic and surface resistances
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The updated surface exchange uses a resistance network connecting the
atmospheric reference level, canopy air, vegetation, and ground:

``r_a``
   Aerodynamic resistance between the effective surface and atmospheric
   reference level. The SLM/gSAM-SLM surface-layer calculation retains
   stability-dependent similarity functions, a wind-dependent roughness
   adjustment, and a small minimum turbulent velocity scale.

``r_d``
   NoahMP-derived aerodynamic resistance between the ground and canopy air.
   It uses canopy height, displacement height, vegetation area, friction
   velocity, and ``CWPVT`` to represent exponential wind attenuation through
   the canopy. For bare soil, ``r_d`` is set equal to ``r_a``.

``r_b``
   NoahMP-derived leaf boundary-layer resistance. It depends on canopy-top
   wind, wind extinction, and the characteristic leaf dimension ``DLEAF``.

``r_c``
   Leaf-level stomatal resistance. LAI is applied when leaf conductance is
   converted to canopy conductance, avoiding a second LAI factor in ``r_c``.

``r_soil``
   Soil-pore vapor resistance between the evaporating soil and the overlying
   air. The revised formulation is described in Section 10.

For a vegetated cell, the heat conductance from vegetation to canopy air is
proportional to :math:`2LAI/r_b`. Vapor conductance distinguishes wet-canopy
evaporation from dry-leaf transpiration and combines these paths with ground
evaporation through ``r_d`` and ``r_soil``.

8. Stomatal stress, root-zone stress, and transpiration
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The stomatal resistance uses a Noah/NoahMP Jarvis-style bulk formulation:

.. math::

   r_c = \min\left(r_{c,max},
         \frac{r_{c,min}}
         {f_{rad} f_{vpd} f_T f_{soil}}\right).

The four nondimensional factors represent incoming radiation, humidity
deficit, canopy-air temperature, and root-zone soil moisture. The radiation
factor uses incoming shortwave and ``RGL``. The vapor-pressure-deficit factor
uses the Noah-style mixing-ratio deficit,

.. math::

   f_{vpd} = \frac{1}{1 + HS\,(q_{sat}(T_{cas})-q_{cas})},

and the temperature factor is a quadratic response around ``slm.T_opt``.

Root-zone stress follows the NoahMP ``BTR_OPTION=1`` concept. ``NROOT`` gives
the number of soil layers that participate. In each rooted layer, liquid water
between wilting point and field capacity gives a linearly varying stress
factor. Layer thickness and moisture stress determine a normalized
``soil_transp_frac``. This fraction both contributes to the bulk soil stress
and distributes the transpiration sink among soil layers.

Transpiration is limited by water available above the wilting point in every
participating layer. This prevents a single time step from extracting more
water than the rooted soil profile can provide.

9. Canopy energy and water balance
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The canopy temperature is prognostic. The dry canopy heat capacity follows the
NoahMP biomass parameterization,

.. math::

   C_{veg} = CBIOM\,\min(6,LAI+SAI)\,C_w,

where :math:`C_w` is the volumetric heat capacity of water. Water stored on the
canopy adds to the effective canopy heat capacity.

Precipitation is partitioned into intercepted water and throughfall using the
canopy extinction coefficient. Intercepted rain is assumed to arrive at the
atmospheric reference temperature and changes canopy temperature through
mixing. This rain-cooling treatment follows gSAM-SLM. Water in excess of the
canopy storage capacity drains to the ground.

Canopy sensible heat, wet-canopy evaporation or dew, and dry-leaf
transpiration are calculated from the resistance network. Wet-canopy
evaporation cannot remove more water than is stored on the canopy, and dry-leaf
transpiration cannot remove more water than is available in the rooted soil.
The canopy energy tendency is

.. math::

   C_{canopy}\frac{dT_v}{dt} = R_{n,v} - H_v - LE_v.

To control temperature oscillations when canopy heat capacity is small, this
balance is subcycled with approximately one-second substeps. The subcycling is
an SLM/gSAM-SLM numerical treatment rather than a NoahMP time-integration
scheme. Canopy temperature is limited to 343 K.

.. warning::

   SLM does not treat a frozen canopy. The canopy temperature of every vegetated
   land cell must stay above freezing (273.15 K). SLM checks it at the start of
   the run and after every SLM step, and the run stops if any vegetated cell is at
   or below 273.15 K. The canopy temperature starts at the reference-level air
   temperature, so a case with vegetated land under sub-freezing air (winter,
   high latitude or high elevation) stops at the start of the run. A canopy that
   cools below freezing during a run also stops it. Bare-soil cells are not
   affected. See erf-model/ERF#4467.

10. Ground-skin energy balance and soil evaporation
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The updated SLM distinguishes four surface-related temperatures:

``t_ground_skin``
   Massless temperature at the ground-atmosphere interface.

``t_canop``
   Prognostic vegetation temperature.

``t_skin``
   Longwave-equivalent radiometric temperature of the combined canopy-ground
   system.

``tsoil``
   Temperature of the finite-volume soil layers, including the top soil layer
   immediately below the massless skin.

At each time step, SLM solves the ground surface-energy balance

.. math::

   0 = SW_{ground,abs} - LW_{ground,net} - H_g - L_v E_g - G,

where :math:`H_g` is ground sensible heat, :math:`E_g` is evaporation or dew,
and :math:`G` is conduction from the skin into the top soil layer. A bounded
Newton iteration updates ``t_ground_skin``. The converged conductive flux then
provides the upper-boundary forcing for the multilayer soil-temperature solve.

Ground evaporation uses the NoahMP option-1 soil resistance based on the dry
surface-layer formulation of Sakaguchi and Zeng. The effective dry-layer
thickness increases nonlinearly as normalized top-layer wetness decreases. The
vapor diffusivity depends on porosity, wilting-point wetness, and the soil
hydraulic exponent. The exponent controlling dry-layer growth is read from the
NoahMP ``RSURF_EXP`` parameter.

Very dry soil, urban surfaces, and invalid soil hydraulic states receive a
large soil resistance. Evaporation is further limited by the sum of ponded
water and water available in the top soil layer after transpiration. Urban
ground evaporation is multiplied by the pervious fraction. Condensation is
added to surface-water storage when the soil humidity state permits dew.

11. Soil and surface water budget
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The revised water budget separately tracks canopy evaporation, transpiration,
pond evaporation, and direct soil evaporation. Water reaching the ground is
the sum of canopy throughfall and canopy drainage.

Positive ground evaporation first removes water from surface pond storage.
Any remaining demand is applied to the top soil layer. Dew adds water to pond
storage. This ordering prevents pond and soil water from both supplying the
same evaporation flux.

Infiltration into unfrozen soil is limited by the top-layer saturated hydraulic
conductivity. It is reduced by the urban impervious fraction and set to zero
when all soil layers are saturated or the top layer is frozen. Transpiration is
removed from each rooted layer using ``soil_transp_frac``.

After the implicit soil-water solve, water above saturation is redistributed
toward deeper unsaturated layers while preserving total water. If the entire
profile cannot accept the excess, the rejected amount is returned to surface
pond storage by reducing the accepted infiltration. Pond water above
``slm.mws_mx0`` becomes surface drainage. This correction prevents rainwater
from disappearing when infiltration encounters a saturated profile.

Wetland cells are maintained at field-capacity wetness. Their surface water is
implicit in the wetland treatment, so explicit pond storage is cleared after
the soil-temperature update. Snow and ice hydrology are outside the scope of
the current update and will be addressed together with the separate snow/ice
SLM development.

Questions regarding SLM may be addressed to Jungmin Lee at Lawrence Livermore
National Laboratory (``lee1046@llnl.gov``).
