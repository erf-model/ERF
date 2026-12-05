
 .. role:: cpp(code)
    :language: c++

 .. role:: f(code)
    :language: fortran

.. _Microphysics:

Microphysics Models
===================

Model overview and moisture-state quantities in ERF.

For the Eulerian bulk schemes, ``Q1`` is water vapor and ``Q2`` is generally
cloud liquid water. Additional ``Q`` components depend on the selected
microphysics scheme. The Super-Droplet Method retains Eulerian moisture fields
for coupling while representing its particle population separately.

For ``SBM``, ``Q1`` is water vapor, while ``Q2`` and ``Q3`` are cloud- and
rain-water compatibility fields projected from the authoritative spectral
liquid-water distribution. They are not independent condensed-water
prognostic variables. See :ref:`sec:SpectralBinMicrophysics`.

+--------------------+-------------------------+-------------+-------------+-----------------+-------------+
| Model              | Name in ERF             | ``Q3``      | ``Q4``      | ``Q5``          | ``Q6``      |
+====================+=========================+=============+=============+=================+=============+
| Virtual temp       | ``MoistNoCondensation`` | --          | --          | --              | --          |
| effects            |                         |             |             |                 |             |
+--------------------+-------------------------+-------------+-------------+-----------------+-------------+
| Simple saturation  | ``SatAdj``              | --          | --          | --              | --          |
| adjustment         |                         |             |             |                 |             |
+--------------------+-------------------------+-------------+-------------+-----------------+-------------+
| Kessler, no rain   | ``Kessler_NoRain``      | --          | --          | --              | --          |
+--------------------+-------------------------+-------------+-------------+-----------------+-------------+
| Kessler            | ``Kessler``             | :math:`q_r` | --          | --              | --          |
+--------------------+-------------------------+-------------+-------------+-----------------+-------------+
| Single moment,     | ``SAM_NoPrecip_NoIce``  | --          | --          | --              | --          |
| no precip or ice   |                         |             |             |                 |             |
+--------------------+-------------------------+-------------+-------------+-----------------+-------------+
| Single moment,     | ``SAM_NoIce``           | --          | :math:`q_r` | --              | --          |
| no ice             |                         |             |             |                 |             |
+--------------------+-------------------------+-------------+-------------+-----------------+-------------+
| Single moment      | ``SAM``                 | :math:`q_i` | :math:`q_r` | :math:`q_s`     | :math:`q_g` |
|                    |                         |             |             |                 |             |
+--------------------+-------------------------+-------------+-------------+-----------------+-------------+
| Double moment,     | ``Morrison_NoIce``      | --          | :math:`q_r` | --              | --          |
| no ice             |                         |             |             |                 |             |
+--------------------+-------------------------+-------------+-------------+-----------------+-------------+
| Double moment      | ``Morrison``            | :math:`q_i` | :math:`q_r` | :math:`q_s`     | :math:`q_g` |
|                    |                         |             |             |                 |             |
+--------------------+-------------------------+-------------+-------------+-----------------+-------------+
| WRF Single Moment  | ``WSM6``                | :math:`q_i` | :math:`q_r` | :math:`q_s`     | :math:`q_g` |
| 6-class            |                         |             |             |                 |             |
+--------------------+-------------------------+-------------+-------------+-----------------+-------------+
| WRF Double Moment  | ``WDM6``                | :math:`q_i` | :math:`q_r` | :math:`q_s`     | :math:`q_g` |
| 6-class            |                         |             |             |                 |             |
+--------------------+-------------------------+-------------+-------------+-----------------+-------------+
| Spectral-bin       | ``SBM``                 | :math:`q_r` | --          | --              | --          |
| advection          |                         |             |             |                 |             |
+--------------------+-------------------------+-------------+-------------+-----------------+-------------+
| Super-Droplet      | ``SuperDroplets``       | :math:`q_i` | :math:`q_r` | :math:`q_s`     | :math:`q_g` |
| Method (SDM)       |                         |             |             |                 |             |
+--------------------+-------------------------+-------------+-------------+-----------------+-------------+


.. warning::

   ``SBM`` currently provides resolved liquid-spectrum advection on one
   atmospheric grid level, not complete warm-cloud microphysics. The
   authoritative distribution is transported with ERF's dry-air mass flux
   and projected to ``qc`` and ``qr``. Aerosol activation or evolution,
   condensational growth, collision-coalescence, sedimentation,
   precipitation, and operational multilevel spectral transport are not yet
   available. See :ref:`sec:SpectralBinMicrophysics` for the supported
   configuration.

.. note::

   **WDM6 additional outputs:** In addition to the mass mixing ratios listed above, WDM6 also outputs
   number concentration fields: :math:`n_n` (CCN number concentration), :math:`n_c` (cloud droplet number
   concentration), and :math:`n_r` (rain drop number concentration).

.. toctree::
   :hidden:

   /SpectralBinMicrophysics
   /SuperDroplets

.. _anelastic-microphysics-thermodynamics:

Anelastic and pseudo-incompressible microphysics thermodynamics
---------------------------------------------------------------

ERF supplies the thermodynamic pressure used by supported Eulerian
microphysics schemes and by ``SuperDroplets``. The pressure and temperature
relationships below apply to both types of schemes. No additional pressure
field or scheme-specific pressure-unit conversion is required in the input file.

On each anelastic or pseudo-incompressible AMR level (``erf.compressibility_type`` not ``FullyCompressible``),
pressure-dependent microphysics uses the hydrostatic base-state pressure at each cell.  Both equation sets get
their pressure from a projection rather than from the equation of state, so the thermodynamic pressure is the
base-state pressure even on a pseudo-incompressible level, where the density evolves. Let
:math:`p_{\mathrm{base}}` denote this pressure and :math:`p_{\mathrm{ref}}`
denote ERF's fixed reference pressure used in the definition of potential
temperature. ERF diagnoses

.. math::

   \theta = \frac{\rho\theta}{\rho}, \qquad
   p_{\mathrm{micro}} = p_{\mathrm{base}},

and

.. math::

   T = \theta
       \left(\frac{p_{\mathrm{base}}}{p_{\mathrm{ref}}}\right)^{R_d/c_p}.

The ratio :math:`R_d/c_p` uses ``erf.c_p`` for this base-state
pressure--temperature conversion. Pressure-dependent thermodynamic
calculations use the same hydrostatic base-state pressure consistently through
the microphysics source step. Schemes that convert between temperature and
potential temperature use that same pressure.

On a compressible AMR level, ERF diagnoses local pressure and temperature from
the prognostic state with the compressible equation of state. In a mixed
hierarchy, ``erf.compressibility_type`` selects the dynamics and thermodynamic pressure
source independently on each AMR level.

The reference-pressure treatment applies to the Kessler family
(``Kessler`` and ``Kessler_NoRain``), the SAM family (``SAM``, ``SAM_NoIce``,
and ``SAM_NoPrecip_NoIce``), the Morrison family (``Morrison`` and
``Morrison_NoIce``), ``WSM6``, and ``WDM6``. ``SatAdj`` also uses the
base-state pressure. ``MoistNoCondensation`` does not have a
pressure-dependent condensation source that requires this treatment.

ERF performs scheme-specific pressure-unit conversion internally: Kessler and
SAM use hPa internally, while Morrison, WSM6, and WDM6 use Pa. Users should
specify only the usual model and dynamics options. For example:

.. code-block:: text

   erf.compressibility_type = Anelastic
   erf.moisture_model = WSM6

``erf.compressibility_type`` may also be specified per AMR level. ``SuperDroplets`` uses
pressure in Pa and on these levels diagnoses the temperature from the same base-state
pressure; see :ref:`superdroplets-anelastic-compatibility` for its thermodynamic
and particle-process coupling, including the fixed inverse Exner factor for
latent heating.

Surface precipitation accumulations
-----------------------------------

Each microphysics scheme that sediments precipitation keeps internal surface
accumulator fields for the mass that reaches the lower boundary. The available
species depend on the scheme: warm-rain configurations expose rain only, while
mixed-phase schemes may expose rain, snow, and graupel. Hail remains reserved
for a future scheme that carries a distinct hail accumulator.

The internal accumulator names are scheme-native. In some schemes, a historical
``rain`` accumulator actually represents total precipitation rather than
rain-only precipitation. The 2D output interface therefore treats precipitation
sources as typed total/species inputs and derives the public
liquid-water-equivalent fields from the normalized sources.

ERF's user-facing 2D precipitation diagnostics normalize those scheme-native
accumulators to a common liquid-water-equivalent basis with units of
``kg/m^2``. That lets downstream code compare schemes and diagnose coupling
interval totals without depending on a scheme's internal depth convention.

For an output interval from :math:`t_0` to :math:`t_1`, a frozen fraction can
be computed from the accumulation deltas:

.. math::

   f_{frozen} =
   \begin{cases}
   \dfrac{\Delta P_{frozen}}{\Delta P_{total}}, & \Delta P_{total} > 0 \\
   0, & \text{otherwise}
   \end{cases}

with

.. math::

   \Delta P_{total} = P_{total}(t_1) - P_{total}(t_0)

and

.. math::

   \Delta P_{frozen} = P_{snow}(t_1) - P_{snow}(t_0)
   + P_{graupel}(t_1) - P_{graupel}(t_0)
   + P_{hail}(t_1) - P_{hail}(t_0).

For WSM6 and WDM6 the total also holds the cloud ice that reached the surface,
and the frozen accumulation is the total less the rain,
:math:`P_{frozen} = P_{total} - P_{rain}`, so the cloud ice counts as frozen.
The flood coupling, the force-restore snow layer and the 2D plotfile use this
split. Noah-MP still forms its snow ratio from the snow and graupel alone, so
there the cloud ice of WSM6 and WDM6 counts as rain.


Kessler Microphysics model
---------------------------
The Kessler microphysics model is a simple version of cloud microphysics which has precipitation only in the form of rain. Hence :math:`q_p = q_r`.
Governing equations for the microphysical quantities for Kessler microphysics from `gabervsek2012dry`_ are

.. math::
    \frac{\partial q_v}{\partial t} = -C_c + E_c + E_r
.. math::
    \frac{\partial q_c}{\partial t} = C_c - E_c - (A_c + K_c)
.. math::
    \frac{\partial q_p}{\partial t} =  \frac{1}{\rho_{d}}\frac{\partial}{\partial z}(\rho_{d} w_{t} q_p) + (A_c + K_c) - E_r
.. math::
    \frac{\partial q_t}{\partial t} = \frac{\partial q_v}{\partial t} + \frac{\partial q_c}{\partial t}
                                    =  E_r - (A_c + K_c)

where :math:`C_c` is the rate of condensation of water vapor to cloud water, :math:`E_c` is the rate of evaporation of cloud water to water vapor,
:math:`A_c` is the autoconversion of cloud water to rain, :math:`K_c` is the accretion of cloud water to rain drops, :math:`E_r` is the evaporation of
rain to water vapor and :math:`F_r = \rho_{d} w_{t} q_p` is the sedimentation flux. The source terms that enter into the governing equations are then given by:

.. math::
   \mathbf{F_{n}} &\equiv [F_{q_v}, F_{q_c}] = \left[ -C_c, \;\; C_c \right],

   \mathbf{G_{p}} &= \left[ E_r, \;\; -A_c - K_c \right],

   H_{n} &= \rho_d \frac{L_v}{c_p} \frac{\theta_d}{T} C_c,

   F_{p} &= A_c + K_c - E_c,

   H_{p} &= -\rho_d \frac{L_v}{c_p} \frac{\theta_d}{T} E_r.

The parametrizations provided in `klemp1978simulation`_ are given below for each term.
Note that in all the equations, :math:`p` is specified in millibars and :math:`\overline{\rho}` is specified in g cm :math:`^{-3}`. The parametrization
of the source terms are given below.

.. _`gabervsek2012dry`: https://journals.ametsoc.org/view/journals/mwre/140/10/mwr-d-11-00144.1.xml

.. raw:: latex

   \newgeometry{left=2cm,right=2cm,top=2cm,bottom=2cm}

Rate of condensation of water vapor/evaporation of cloud water
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

From `klemp1978simulation`_, we have the following expressions.

.. _`klemp1978simulation`: https://journals.ametsoc.org/view/journals/atsc/35/6/1520-0469_1978_035_1070_tsotdc_2_0_co_2.xml

If the air is not saturated, i.e. :math:`q_v > q_{vs}`

.. math::
    C_c = \frac{q_v - q_{vs}}{1 + \cfrac{q_{vs}^*4093L}{c_p(T-36)^2}}

If the air is not saturated, i.e. :math:`q_v < q_{vs}`, then cloud water evaporates to water vapor at the rate

.. math::
    E_c = \frac{q_{vs} - q_v}{1 + \cfrac{q_{vs}^*4093L}{c_p(T-36)^2}}

Rate of autoconversion of cloud water into rain
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The rate of autoconversion of cloud water into rain is given by

.. math::
    A_c = k_1(q_c - a)

where :math:`k_1 = 0.001` s\ :sup:`-1`, :math:`a = 0.001` kg kg\ :sup:`-1`.

Rate of accretion of cloud water into rain water drops
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The rate of accretion of cloud water into rain water drops is given by

.. math::
    K_c = k_2q_cq_r^{0.875}

where :math:`k_2= 2.2` s\ :sup:`-1`.

The rate of evaporation of rain into water vapor
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The rate of evaporation of rain into water vapor is given by

.. math::
    E_r = \cfrac{1}{\overline{\rho}}\cfrac{(1- q_v/q_s)C(\overline{\rho}q_r)^{0.525}}{5.4\times10^5 + 2.55\times10^6/(\overline{p}q_s)},

where the ventilation factor :math:`C = 1.6 + 124.9(\overline{\rho}q_r)^{0.2046}`.

Terminal fall velocity of rain
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The terminal fall velocity of rain is given by (Klemp and Wilhelmson, 1978)

.. math::
    w_{t} = 3634(\overline{\rho}q_r)^{0.1364}\Bigg(\cfrac{\overline{\rho}}{\rho_0}\Bigg)^{-\frac{1}{2}}~\text{[cm/s]},

where :math:`\overline{\rho}` is in g/cm\ :sup:`3` in the first factor and
:math:`\rho_0 = 1.16` kg/m\ :sup:`3`. ERF evaluates the same formula in SI units
(``kessler_terminal_velocity`` in ``ERF_KesslerUtils.H``), as WRF does:
:math:`w_t = 36.34\,(0.001\,\overline{\rho}q_r)^{0.1364}(\overline{\rho}/1.16)^{-1/2}` m/s
with :math:`\overline{\rho}` in kg/m\ :sup:`3`.

.. raw:: latex

   \restoregeometry


Morrison Microphysics Model
---------------------------------------

The Morrison microphysics model in ERF is a direct Fortran to C++ conversion of the Morrison
microphysics module in WRF.  For the relevant paper, please see Morrison et al, MWR, 2009.
The specific Fortran file which was ported was `module_mp_morr_two_moment.F`_

.. _`module_mp_morr_two_moment.F`: https://github.com/wrf-model/WRF/blob/master/phys/module_mp_morr_two_moment.F


WRF Single-Moment 6-Class (WSM6) Microphysics Model
----------------------------------------------------

Overview
~~~~~~~~

The WRF Single-Moment 6-class (WSM6) microphysics scheme is a bulk microphysics parameterization
that predicts mass mixing ratios for water vapor and five hydrometeor species (cloud water, cloud
ice, rain, snow, and graupel) but diagnoses number concentrations from assumed size distributions.
WSM6 is suitable for simulating deep convection and winter precipitation.

ERF's WSM6 implementation is derived from WRF's `module_mp_wsm6.F`_. It is available in two
forms: a native C++ implementation, which is what a default build runs and which executes on
both CPU and GPU, and an optional Fortran bridge to the WRF source, which is CPU-only and is
compiled only when explicitly enabled at build time.

.. _`module_mp_wsm6.F`: https://github.com/wrf-model/WRF/blob/master/phys/module_mp_wsm6.F

Prognostic Variables
~~~~~~~~~~~~~~~~~~~~

WSM6 transports the following mass mixing ratios (in addition to :math:`q_v` and :math:`q_c`):

- :math:`q_i`: cloud ice mixing ratio
- :math:`q_r`: rain water mixing ratio
- :math:`q_s`: snow mixing ratio
- :math:`q_g`: graupel mixing ratio

Number concentrations are diagnosed from the predicted mass mixing ratios using assumed particle
size distributions and prescribed particle properties. The distributions and associated parameters
vary among hydrometeor species; for example, rain uses a Marshall–Palmer-type exponential distribution,
while the snow intercept parameter has a temperature dependence.

Implementation
~~~~~~~~~~~~~~

ERF provides two implementations of WSM6. They are distinguished by what they are, not by
where they run: the Fortran bridge never executes on the device, and the native C++ path runs
on CPU as well as GPU.

**Fortran bridge (optional, CPU only):** The original WRF Fortran code is called from C++ via a
Fortran-C interface. This path reproduces the WRF source it was taken from and is ERF's
reference implementation for validating the native C++ path. It is compiled only when the
build option below is set and requires double precision. It never executes on the device: in a
GPU build the bridge's working arrays are allocated from the pinned arena so the Fortran can be
called on the host.

**Native C++ (default, CPU and GPU):** A native C++ implementation of all WSM6 microphysical
processes. This is the path a default build takes on both CPU and GPU.

Configuration
~~~~~~~~~~~~~

WSM6 is enabled by setting the moisture model in the input file:

.. code-block:: bash

   erf.moisture_model = WSM6

The default build uses native C++ code that can run on both CPU and GPU.
For validation against WRF or reproducibility testing, the Fortran bridge
can be enabled at build time:

.. code-block:: bash

   # CMake
   cmake -DERF_ENABLE_WSM6_FORT=ON -DERF_PRECISION=DOUBLE ...

   # GNU Make
   make USE_WSM6_FORT=TRUE PRECISION=DOUBLE ...

When built with the Fortran bridge enabled, runtime selection is controlled by
``erf.use_wsm6_cpp_answer`` (0 = Fortran bridge, 1 = native C++).

Output Variables
~~~~~~~~~~~~~~~~

WSM6 provides the following diagnostic outputs:

- Surface precipitation accumulations: total (rain), snow, and graupel
- All mass mixing ratios: :math:`q_v`, :math:`q_c`, :math:`q_i`, :math:`q_r`, :math:`q_s`, :math:`q_g`

The surface precipitation fields are normalized to liquid-water-equivalent units of kg/m\ :sup:`2`.

References
~~~~~~~~~~

The WSM6 scheme is documented in:

- Hong, S.-Y., and J.-O. J. Lim, 2006: The WRF single-moment 6-class microphysics scheme (WSM6). J. Korean Meteor. Soc., 42, 129-151.

The ERF implementation is derived from WRF's `module_mp_wsm6.F`_.

Example Cases
~~~~~~~~~~~~~

WSM6 is used in several test cases:

- ``Tests/test_files/SHOC_Unstable_Cloud/SHOC_Unstable_Cloud_WSM6.i``: unstable cloud case with native SHOC; this is the only WSM6 configuration registered with CTest (as ``SHOC_Unstable_Cloud_WSM6`` in ``Tests/CTestList.cmake``) and so the one exercised by the regression suite
- ``Exec/RegTests/Bubble/inputs_BF02_moist_bubble``: Moist bubble test case (requires setting ``erf.moisture_model = WSM6`` to enable WSM6 physics; the default configuration uses Kessler)
- ``Exec/CanonicalTests/Hurricanes/InputFiles/Katrina/inputs_Katrina_adv_most_bulk_WSM6_MRF_smag2d``: Hurricane Katrina simulation with WSM6 and MRF PBL scheme
- ``Exec/CanonicalTests/Hurricanes/InputFiles/Katrina/inputs_Katrina_adv_most_bulk_WSM6_MYJ_smag2d``: Hurricane Katrina simulation with WSM6 and MYJ PBL scheme


WRF Double-Moment 6-Class (WDM6) Microphysics Model
----------------------------------------------------

Overview
~~~~~~~~

The WRF Double-Moment 6-class (WDM6) microphysics scheme extends WSM6 by adding double-moment
(mass and number) prediction for warm-rain species while retaining single-moment (mass only)
prediction for ice-phase species. WDM6 adds prognostic equations for cloud droplet number
concentration (:math:`n_c`), rain drop number concentration (:math:`n_r`), and CCN
number concentration (:math:`n_n`), enabling improved representation of cloud-aerosol
interactions and warm-rain precipitation processes. Ice-phase species (cloud ice, snow, and
graupel/hail) retain the single-moment treatment from WSM6.

ERF's WDM6 implementation is derived from WRF v4.7.1's `module_mp_wdm6.F`_. As with WSM6, it
is available as a native C++ implementation, which is the default and runs on both CPU and
GPU, and as an optional CPU-only Fortran bridge used for validation. The scheme transports six
water species (including water vapor) and three number concentration fields.

.. _`module_mp_wdm6.F`: https://github.com/wrf-model/WRF/blob/v4.7.1/phys/module_mp_wdm6.F

Prognostic Variables
~~~~~~~~~~~~~~~~~~~~

WDM6 transports the following state variables (in addition to :math:`q_v` and :math:`q_c`):

**Mass mixing ratios:**

- :math:`q_i`: cloud ice mixing ratio
- :math:`q_r`: rain water mixing ratio
- :math:`q_s`: snow mixing ratio
- :math:`q_g`: graupel/hail mixing ratio

**Number concentrations:**

- :math:`n_n`: CCN number concentration
- :math:`n_c`: cloud droplet number concentration
- :math:`n_r`: rain drop number concentration

The aerosol concentration :math:`n_n` serves as the source for cloud droplet activation, allowing
the scheme to represent aerosol indirect effects on cloud and precipitation development.

Implementation
~~~~~~~~~~~~~~

ERF provides two implementations of WDM6. As with WSM6, the Fortran bridge is CPU-only and the
native C++ path runs on both CPU and GPU.

**Fortran bridge (optional, CPU only):** ERF calls a locally maintained version of the WRF
Fortran implementation through a Fortran-C interface. The source was verified against WRF
v4.7.1 and serves as the reference implementation for validation of the native C++ path. It is
compiled only when the build option below is set and cannot execute on the device.

ERF applies two numerical consistency safeguards to both implementations:

- **Cloud-droplet number tendency from cloud-ice melting:** Cloud-ice mass is still transferred
  to cloud water, and the associated latent-heat tendency is unchanged. The diagnosed ice number
  ``xni`` is transferred to cloud-droplet number only when the pre-melt cloud-ice mixing ratio
  exceeds ``qmin``. This prevents numerically negligible ice mass from producing a finite
  cloud-droplet-number tendency.

- **Rain evaporation/condensation tendency (``prevp``):** An exactly zero kinetic rain
  phase-change tendency remains zero. This prevents a negative saturation limiter (``satdt/2``)
  from turning a zero-rate state into artificial rain evaporation and thereby changing the vapor,
  rain-mass, and latent-heating tendencies.

These safeguards differ from upstream WRF v4.7.1 when either condition is encountered. The
Fortran bridge is therefore ERF's reference for native C++ validation but is not unconditionally
bit-for-bit reproducible with upstream WRF.

Future WRF updates can be assessed by visually diffing ``ERF_module_mp_wdm6.F90`` against the
corresponding upstream ``phys/module_mp_wdm6.F`` and reviewing the documented ERF-specific
changes as a separate patch.

**Native C++ (default, CPU and GPU):** A native C++ implementation of all WDM6 microphysical
processes. This is the path a default build takes, on CPU as well as GPU.

The two implementations have been compared to different standards on CPU and on GPU, and the
distinction matters when interpreting results:

- On serial CPU, the native C++ path agrees with the Fortran bridge to roughly 1e-11 relative
  over 100 steps of the moist Bubble case, with the residual dominated by the number
  concentrations; a per-step restart comparison over the same interval shows no step at which
  either path computes a materially different answer from identical input.
- On GPU, bridge-versus-native agreement is *not* at that level after the first step: the worst
  relative differences reach order unity (1.06 on ``rhoQ4`` at step 10, 0.43 on ``nr`` at step
  100), confined to the warm-rain fields, while density, temperature, pressure and the ice
  fields stay under 0.1%. The evidence attributes this to the hard, unsmoothed autoconversion
  gate being crossed differently under the GPU's roundoff floor rather than to a defect in the
  port, and the divergence is bounded and decays rather than growing. The comparison that would
  settle it -- native C++ on GPU against native C++ on CPU -- has not been run, so the GPU path
  should not be described as validated to the CPU standard.

``Source/Microphysics/WDM6/README`` records these measurements, their scope, and what remains
outstanding on GPU; consult it before relying on WDM6 results from a GPU build.

The implementation handles both graupel and hail regimes via the ``hail_opt`` parameter, which
modifies fall speed coefficients and size distribution parameters for the graupel/hail category.

Configuration
~~~~~~~~~~~~~

**Build Configuration**

The default build uses native C++ code that can run on both CPU and GPU. The Fortran bridge can
be enabled for validation of the native implementation and comparison with the WRF v4.7.1
baseline:

.. code-block:: bash

   # CMake
   cmake -DERF_ENABLE_WDM6_FORT=ON -DERF_PRECISION=DOUBLE ...

   # GNU Make
   make USE_WDM6_FORT=TRUE PRECISION=DOUBLE ...

When built with the Fortran bridge enabled, runtime selection is controlled by
``erf.use_wdm6_cpp_answer`` (0 = Fortran bridge, 1 = native C++). If the Fortran bridge
is not enabled, then WDM6 will default to the C++ implementation.

**Runtime Configuration**

WDM6 is enabled by setting the moisture model in the input file:

.. code-block:: bash

   erf.moisture_model = WDM6

Optional parameters control the graupel/hail regime and background aerosol concentration:

.. code-block:: bash

   # Graupel regime (default)
   wdm6.hail_opt = 0

   # Hail regime (modified graupel fall speeds and size distributions)
   wdm6.hail_opt = 1

   # Background CCN concentration (m^-3)
   wdm6.ccn0 = 100.0e6

The ``hail_opt`` parameter modifies five coefficients that control graupel/hail particle
properties:

+-------------------------+--------------------+--------------------+
| Coefficient             | Graupel (opt=0)    | Hail (opt=1)       |
+=========================+====================+====================+
| :math:`N_{0g}`          | 4.0×10\ :sup:`6`   | 4.0×10\ :sup:`4`   |
+-------------------------+--------------------+--------------------+
| :math:`\rho_g`          | 500 kg/m\ :sup:`3` | 700 kg/m\ :sup:`3` |
+-------------------------+--------------------+--------------------+
| :math:`a_{vg}`          | 330.0              | 285.0              |
+-------------------------+--------------------+--------------------+
| :math:`b_{vg}`          | 0.8                | 0.8                |
+-------------------------+--------------------+--------------------+
| :math:`\lambda_{g,max}` | 6.0×10\ :sup:`4`   | 2.0×10\ :sup:`4`   |
+-------------------------+--------------------+--------------------+

Output Variables
~~~~~~~~~~~~~~~~

WDM6 provides the following diagnostic outputs:

- Surface precipitation accumulations: total (rain), snow, and graupel/hail
- All mass mixing ratios: :math:`q_v`, :math:`q_c`, :math:`q_i`, :math:`q_r`, :math:`q_s`, :math:`q_g`
- Number concentrations: :math:`n_n`, :math:`n_c`, :math:`n_r`

The surface precipitation fields accumulate throughout the simulation and are normalized to
liquid-water-equivalent units of kg/m\ :sup:`2` for consistent comparison across schemes.

References
~~~~~~~~~~

The WDM6 scheme is documented in:

- Lim, K.-S. S., and S.-Y. Hong, 2010: Development of an effective double-moment cloud microphysics scheme with prognostic cloud condensation nuclei (CCN) for weather and climate models. Mon. Wea. Rev., 138, 1587-1612, https://doi.org/10.1175/2009MWR2968.1.

- Hong, S.-Y., and J.-O. J. Lim, 2006: The WRF single-moment 6-class microphysics scheme (WSM6). J. Korean Meteor. Soc., 42, 129-151.

The ERF implementation is derived from WRF v4.7.1's `module_mp_wdm6.F`_.

Example Cases
~~~~~~~~~~~~~

Three test cases demonstrate WDM6 capabilities:

- ``Exec/RegTests/Bubble/inputs_BF02_moist_bubble_wdm6``: Moist bubble with default WDM6 settings (graupel regime, continental autoconversion)
- ``Exec/RegTests/Bubble/inputs_BF02_moist_bubble_wdm6_water``: Moist bubble with maritime (water) autoconversion (``erf.is_land = 0``)
- ``Exec/RegTests/Bubble/inputs_BF02_moist_bubble_wdm6_hail``: Moist bubble with hail regime (``wdm6.hail_opt = 1``)

Single Moment (SAM) Microphysics Model
---------------------------------------
The conversion rates among the moist hydrometeors are parameterized assuming that

.. math::
   \frac{\partial N_{m}}{\partial D} = n_{m}\left(D_{m}\right) = N_{0m} exp \left(-\lambda _{m} D_{m}\right)

where :math:`N_{0m}` is the intercept parameter, :math:`D_{m}` is the diameters, and

.. math::
   \lambda_{m} = (\frac{\pi \rho_{m} N_{0m}}{q_{m}\rho})^{0.25}

where :math:`\rho_{m}` is the density of moist hydrometeors. Assuming that the particle terminal velocity

.. math::
   v_{m} \left( D_{m},p \right) = a_{m}D_{m}^{b_{m}}\left(\frac{\rho_{0}}{\rho}\right)^{0.5}

The total production rates including the contribution from aggregation, accretion, sublimation, melting,
bergeron process, freezing and autoconversion are listed below without derivation.
For details, please refer to Yuh-Lang Lin et al (J. Climate Appl. Meteor, 22, 1065, 1983) and
Marat F. Khairoutdinov and David A. Randall's (J. Atm Sciences, 607, 1983).
The implementation of microphysics model in ERF is similar to the that in the SAM code (http://rossby.msrc.sunysb.edu/SAM.html)

Accretion
~~~~~~~~~~~~
There are several different type of accretional growth mechanisms that need to be included; these describe
the interaction of water vapor and cloud water with rain water.

The accretion of cloud water forms in either the dry or wet growth rate can be written as:

.. math::
   Q_{gacw} = \frac{\pi E_{GW}n_{0G}q_{c}\Gamma(3.5)}{4\lambda_{G}^{3.5}}(\frac{4g\rho G}{3C_{D}\rho})^{0.5}

The accretion of raindrops by accretion of cloud water is

.. math::
   Q_{racw} = \frac{\pi E_{RW}n_{0R}\alpha q_{c}\Gamma(3+b)}{4\lambda_{R}^{3+b}}(\frac{\rho_{0}}{\rho})^{1/2}

The bergeron Process
~~~~~~~~~~~~~~~~~~~~~~
The cloud water transform to snow by deposition and rimming can be written as

.. math::
   Q_{sfw} = N_{150}\left(\alpha_{1}m_{150}^{\alpha_{2}}+\pi E_{iw}\rho q_{c}R_{150}^{2}U_{150}\right)

Autoconversion
~~~~~~~~~~~~~~~~~~~~~~
The collision and coalescence of cloud water to from raindrops is parameterized as following

.. math::
   Q_{raut} = \rho\left(q_{c}-q_{c0}\right)^{2}\left[1.2 \times 10^{-4}+{1.569 \times 10^{-12}N_{1}/[D_{0}(q_{c}-q_{c0})]}\right]^{-1}

Evaporation
~~~~~~~~~~~~~~~~~~~~~~
The evaporation rate of rain is

.. math::
   Q_{revp} = 2\pi(S-1)n_{0R}[0.78\lambda_{R}^{-2}+0.31S_{c}^{1/3}\Gamma[(b+5)/2]a^{1/2}\mu^{-1/2}(\frac{\rho_{0}}{\rho})^{1/4}\lambda_{R}^{(b+5)/2}](\frac{1}{\rho})(\frac{L_{v}^{2}}{K_{0}R_{w}T^{2}}+\frac{1}{\rho r_{s}\psi})^{-1}


Saturation Adjustment (SatAdj) Microphysics Model
-------------------------------------------------
The saturation adjustment microphysics model is a warm-cloud, cell-local adjustment scheme that only transports
water vapor, :math:`q_v`, and cloud water, :math:`q_c`. It does not include rain, ice, sedimentation,
autoconversion, accretion, or subgrid cloud fraction. Pressure is diagnosed from the local cell state and the
saturation relation uses pressure in mbar (hPa).

In the normal physical branch used by SatAdj, the warm saturation relation is

.. math::
  q_{sat}(T,p) = \epsilon \frac{e_s(T)}{p - e_s(T)},

where :math:`\epsilon = R_d / R_v`, :math:`e_s(T)` is the saturation vapor pressure over liquid water, and
:math:`p` is the cell pressure in mbar (hPa).

During the adjustment, the conserved nonprecipitating water and local moist enthalpy proxy are

.. math::
  q_t = q_v + q_c,

.. math::
  T + \lambda q_v = \text{constant}, \qquad \lambda = L_v / c_p,

or equivalently,

.. math::
  T - \lambda q_c = \text{constant}.

The final state satisfies the complementarity conditions

.. math::
  q_c \ge 0,

.. math::
  q_v \le q_{sat}(T,p),

.. math::
  q_c \left(q_{sat}(T,p) - q_v\right) = 0.

When the available moisture is sufficient to reach saturation, the adjusted temperature is obtained from a
Newton solve of

.. math::
  F(T) = -T + T_i + \lambda \left(q_{v,i} - q_{sat}(T,p)\right) = 0,

with derivative

.. math::
  F'(T) = -1 - \lambda \frac{d q_{sat}}{dT}.

The implemented branch structure is

.. code-block:: text

  diagnose T, p, qv, qc from the cell state
  if qv + qc > qsat(T, p):
     if qc < 0: move negative qc into qv
     solve F(T) = 0 with Newton iteration
     set qv = qsat(T, p)
     set qc = qt - qv
  else:
     evaporate all qc into qv
     cool the cell by lambda * qc
     if the cooled state is now supersaturated:
        solve F(T) = 0 with Newton iteration
        set qv = qsat(T, p)
        set qc = qt - qv
  update theta from the adjusted T and diagnosed pressure

In the implementation, :math:`q_{sat}` and :math:`dq_{sat}/dT` are evaluated together, from a single
evaluation of the saturation vapor pressure correlation selected by ``erf.saturation_method`` (see
:ref:`saturation-vapor-pressure`). Pressure is passed in mbar for saturation calls, and pressure is converted
back to Pa when recomputing :math:`\theta` from :math:`T`.

When SHOC is enabled, SatAdj condensation is disabled so that SHOC owns the phase-change adjustment and ERF
does not double-apply condensation tendencies.

.. _saturation-vapor-pressure:

Saturation Vapor Pressure
-------------------------
ERF computes the saturation vapor pressures over water, :math:`e_{sw}(T)`, and ice, :math:`e_{si}(T)`, with
the correlation selected by ``erf.saturation_method``. The same choice is used by the microphysics schemes, the
surface layer, the land surface model, the PBL schemes, the moist initializations and the diagnostics.

.. list-table::
   :header-rows: 1

   * - ``erf.saturation_method``
     - Water
     - Ice
   * - ``Flatau`` (default)
     - Flatau et al. (1992) polynomial over (-70, 70) C; Bolton above
     - Flatau et al. (1992) polynomial over [-60, 0] C
   * - ``MurphyKoop``
     - Murphy & Koop (2005), fit over 123-332 K
     - Murphy & Koop (2005), fit down to 110 K
   * - ``GoffGratch``
     - Goff & Gratch (1946) down to -70 C
     - Goff & Gratch (1946) down to -100 C
   * - ``Bolton``
     - Bolton (1980) down to -35 C
     - none; Murphy & Koop throughout
   * - ``Huang``
     - Huang (2018) down to -80 C
     - Huang (2018) down to -100 C

Colder than the range listed, every correlation falls back to Murphy & Koop (2005), which is evaluated
unchanged below its own fit limits. The fallback is not blended, so the value and its derivative can jump
slightly at the switch. The Flatau ice polynomial is published down to -90 C but runs up to ~28% low below
about -75 C, so ERF switches to Murphy & Koop at -60 C, where the two curves cross (they differ there by less
than 0.01% in value and about 0.1% in derivative). Above freezing (273.16 K) the ice saturation pressure is 0,
except in Morrison, WSM6 and WDM6, which follow the water curve there.

A run with a moisture model prints a one-time warning when any cell drops below 160 K, which is colder than
any real tropopause and usually means the run is going unstable, and aborts below 110 K, the coldest
temperature any correlation is fit to (the Murphy & Koop ice fit).

``Flatau`` is the default because it is the correlation ERF has always used, so existing results are
unchanged, and its polynomials are inexpensive to evaluate and match Murphy & Koop to within about 1%
between -40 and 40 C. ``MurphyKoop`` is the most accurate choice over the widest range and
is recommended for very cold (upper-troposphere, stratosphere or polar) conditions. ``GoffGratch``,
``Bolton`` and ``Huang`` are available to match other models or reference solutions that use them; for
example, the moist bubble, squall line and supercell initializations use Huang (2018) whenever
``prob.use_empirical_psat = true``.

Morrison, WSM6 and WDM6 keep their own correlations by default, so the native C++ schemes stay bit-for-bit
with their Fortran originals: Morrison uses the Flatau polynomials with Goff-Gratch below 195.8 K (ice) and
202 K (water), and WSM6/WDM6 integrate the Clausius-Clapeyron relation with a temperature-dependent latent
heat. Setting ``erf.override_native_saturation = true`` makes them use ``erf.saturation_method`` instead;
it requires their native C++ implementation.

Virtual Temperature Effects (MoistNoCondensation) Microphysics Model
--------------------------------------------------------------------
The virtual temperature effects moisture model is a simplification of the
saturation adjustment model above. It removes the condensation operation so
that water vapor, :math:`q_{v}`, will impact pressure, through the EOS, and
buoyancy but will not introduce thermal sources due to conversion to and from
cloud water. Consequently, this moisture model only transports :math:`q_{v}`.


Super-Droplet Method (SDM) Microphysics Model
----------------------------------------------

The super-droplet method (SDM) is a particle-based, probabilistic approach to cloud
microphysics: it tracks computational particles ("super-droplets"), each standing for
many real droplets with the same attributes, rather than bulk mixing ratios. It is
selected with ``erf.moisture_model = SuperDroplets`` and needs a build with particles
enabled. The method, its inputs and its outputs are described in
:ref:`sec:SuperDroplets`.
