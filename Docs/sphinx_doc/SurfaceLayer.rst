
 .. role:: cpp(code)
    :language: c++

.. _sec:surface_layer:

Surface Layer Boundaries
------------------------
The surface layer provides an abstraction layer for users to directly specify
diffusive fluxes at a boundary via a multitude of methods. More specifically, the surface layer condition
applies an impenetrable condition for the boundary normal velocity but higher order extrapolation for
all the other variables and then allows a user to specify a method for calculating the diffusive fluxes

::

   erf.surface_layer.flux_type    = STRING    #flux types (moeng, custom, bulk_coeff)

The ``bulk_coeff`` flux type employs bulk drag coefficients to compute the diffusive stresses while the ``moeng`` type
employs Moeng's formulation for Monin-Obukhov similarity theory (MOST) and ``custom`` allows the user to directly
specify the fluxes through ``ustar; tstar; qstar``. Currently, the MOST pathway is the primary flux type employed
in ERF simulations and will be the focus in subsequent sections.

With ``bulk_coeff`` fluxes, and on land cells where a land-surface model supplies the stresses, the roughness
length is replaced each step by the value diagnosed from the stress by inverting the log law,
:math:`z_0 = z_{ref} \exp[-(\kappa \overline{u}/u_{\star} + \Psi_m(\zeta))]`, and bounded to
:math:`10^{-7}\,\mathrm{m} \le z_0 \le \min(1.5\,\mathrm{m}, z_{ref}/2)`. When the stress is zero
(``erf.most.Cd = 0``, or a land-surface model that returns no momentum flux) :math:`u_{\star}` sits at its
floor of machine epsilon and the exponent is far beyond the floating-point range; the lower bound is then
returned without evaluating the exponential, so a run with ``amrex.fpe_trap_overflow = 1`` keeps going.


MOST Theory
~~~~~~~~~~~~~~~~~~~
Monin-Obukhov similarity theory (MOST) is used to describe the atmospheric surface layer (ASL), the lowest part of the atmospheric boundary layer.  The implementation of MOST in ERF follows that in `AMR-Wind <https://github.com/Exawind/amr-wind/>`_, which is based on the surface layer profiles presented in
`P. van der Laan, et al., Wind Energy, 2017 <https://onlinelibrary.wiley.com/doi/10.1002/we.2017>`_ and
`D. Etling, "Modeling the vertical ABL structure", 1999 <https://www.worldscientific.com/doi/abs/10.1142/9789814447164_0003>`_.
MOST theory assumes that the ASL is in a steady state and horizontally homogeneous, and kinematic fluxes due to turbulent transport (:math:`\overline{u^{'}w^{'}}`, :math:`\overline{v^{'}w^{'}}`, and :math:`\overline{\theta^{'}w^{'}}`) are constant with height.
:math:`\Phi_m` and :math:`\Phi_h` are the nondimensional wind shear and temperature gradient, respectively, which are assumed to follow universal similarity laws based on dimensional arguments.
With these assumptions, the MOST theory can be written as:

.. math::

  \overline{u^{'}} \overline{w^{'}} = {\rm const} = -u^{2}_{\star},

  \overline{w^{'}} \overline{\theta^{'}} = {\rm const} = -u_{\star}\theta_{\star},

  \overline{w^{'}} \overline{q_{v}^{'}} = {\rm const} = -u_{\star}q_{v,\star},

  \Phi_{m}(\zeta) = \frac{\kappa z}{u_{\star}} \frac{\partial \overline{u}(z)}{\partial z},

  \Phi_{h}(\zeta) = \frac{\kappa z}{u_{\star}} \frac{\partial \overline{\theta}(z)}{\partial z}

where the nondimensional gradients are expressed in terms of the MOST stability parameter, :math:`\zeta = \frac{z}{L} = -\frac{\kappa z}{u_{\star}^{3}} \frac{g}{\overline{\theta}} \overline{w^{'}\theta^{'}}`, which serves as a surface layer scaling parameter.
Here, :math:`L` is the Monin-Obukhov length,
:math:`u_{\star}` is the friction velocity (defined for :math:`u` aligned with the wind direction),
:math:`\theta_{\star}` is the surface layer temperature scale,
:math:`\overline{\theta}` is the reference virtual potential temperature for the ASL,
and :math:`\kappa` is the von Karman constant (taken to be :math:`0.41`).

Integration of the MOST assumption equations give the classical MOST profiles of mean velocity, potential temperature, and water vapor

.. math::

  \overline{u}(z)    &= \frac{u_{\star}}{\kappa} \left[ \mathrm{ln} \left(\frac{z}{z_0}\right) - \Psi_m(\zeta)\right],

  \overline{\theta}(z) - \theta_0 &= \frac{\theta_{\star}}{\kappa} \left[ \mathrm{ln}\left(\frac{z}{z_0}\right) - \Psi_{h}(\zeta) \right]

  \overline{q_{v}}(z) - q_{v,0} &= \frac{q_{v,\star}}{\kappa} \left[ \mathrm{ln}\left(\frac{z}{z_0}\right) - \Psi_{h}(\zeta) \right]


where :math:`\theta_0` and :math:`q_{v,0}` are the surface values and :math:`z_0` is a characteristic roughness height. The integrated similarity functions,

.. math::

  \Psi_{m}(\zeta) &= \int_{0} ^{\frac{z}{L}} [1-\Phi_{m}(\zeta)]\frac{d\zeta}{\zeta},

  \Psi_{h}(\zeta) &= \int_{0} ^{\frac{z}{L}} [1-\Phi_{h}(\zeta)]\frac{d\zeta}{\zeta}

are calculated analytically from empirical gradient functions :math:`\Phi_m` and :math:`\Phi_h`, which are
defined piecewise for stable and unstable values of the stability parameter.

Unstable: :math:`(\zeta < 0)`

.. math::

  \Phi_{m} &= (1-\gamma_{1}\zeta)^{-\frac{1}{4}}, \quad
  \Psi_{m}    = \mathrm{ln}\left[\frac{1}{8}(1+\Phi_{m}^{-2})(1+\Phi_{m}^{-1})^{2}\right]-2\arctan(\Phi_{m}^{-1})+\frac{\pi}{2},

  \Phi_{h} &= \sigma_{\theta}(1-\gamma_{2}\zeta)^{-\frac{1}{2}}, \quad
  \Psi_{h}    = (1+\sigma_{\theta}) \mathrm{ln} \left[\frac{1}{2}(1+\Phi_{h}^{-1}) \right]+(1-\sigma_{\theta}) {\mathrm{ln}} \left[\frac{1}{2}(-1+\Phi_{h}^{-1})\right]

Stable: :math:`(\zeta > 0)`

.. math::
  \Phi_{m} &= 1+\beta \zeta, \quad \Psi_{m}=-\beta \zeta,

  \Phi_{h} &= \sigma_{\theta}+\beta \zeta, \quad \Psi_{h}=(1-\sigma_{\theta})\mathrm{ln}(\zeta)-\beta \zeta,

where the constants take the values proposed in `Dyer, Boundary Layer Meteorology, 1974
<https://link.springer.com/article/10.1007/BF00240838>`_:

.. math::
  \sigma_{\theta}=1, \quad \beta = 5, \quad \gamma_{1}=16, \quad \gamma_{2}=16

The stable side can instead take the quasi-normal scale elimination (QNSE) form of
`Sukoriansky, Galperin and Perov, Boundary-Layer Meteorology, 2005
<https://doi.org/10.1007/s10546-004-6848-6>`_ with ``erf.most.stable_functions = qnse``:

.. math::
  \Phi = \frac{1 + a\,\zeta}{1 + b\,\zeta}, \quad \Psi = -\frac{a - b}{b}\,\mathrm{ln}(1 + b\,\zeta),

with separate coefficients for momentum and heat (``erf.most.qnse_am``, ``erf.most.qnse_bm``,
``erf.most.qnse_ah``, ``erf.most.qnse_bh``). The QNSE theory gives eddy viscosities and
diffusivities as functions of the Richardson number; the rational form in :math:`\zeta` and the
default coefficients, 2.5 and 0.2 for both momentum and heat, are those of ERF's MRF and YSU
schemes (``erf.qnse_*`` with ``erf.enable_qnse_stable_functions``), not values quoted from the
paper. The form changes the whole stable side, not only its tail: near neutral
:math:`\Phi \approx 1 + (a - b)\,\zeta`, a slope of 2.3 with the defaults against the
Businger-Dyer 5 (observations give 4.7 to 6), so at :math:`\zeta = 0.1` the correction is about
half the Businger-Dyer one and :math:`u_\star` already moves by a few percent; far from neutral
:math:`\Phi` tends to :math:`a/b = 12.5`, so the surface stress and heat flux fall off more slowly
than with the linear form, which is the limit :math:`b \to 0` at :math:`a = \beta`. A choice such
as :math:`a = 5.2`, :math:`b = 0.2` keeps the Businger-Dyer slope near neutral with a bounded
:math:`\Phi` (asymptote 26). With :math:`a_h = a_m` and :math:`b_h = b_m`, as in the defaults,
:math:`\Phi_h = \Phi_m` and the turbulent Prandtl number is 1 on the stable side, as with
Businger-Dyer; a stability-dependent Prandtl number, the distinguishing feature of QNSE, needs
heat coefficients of its own. The surface-layer keys are separate from the PBL schemes' keys, which
the surface layer does not read; ERF prints a warning at start-up when an MRF or YSU run sets
the two differently. The 2 m and 10 m diagnostics hold :math:`\zeta` at 1 with Businger-Dyer and
at the kernels' bound of 100 with QNSE, whose fold can lie above 1, so that they evaluate the
profile at the :math:`\zeta` of the flux.
The unstable side is Businger-Dyer with either choice. The choice applies to the prescribed-flux
(Moeng) kernels and to their companions: the surface gradients the PBL schemes take from the MOST
profile at the first cell, the 2 m and 10 m diagnostics, the surface shear production of the
MYNN TKE, and the immersed wall laws (the legacy law with ``erf.if_stability_correction`` and the
``fraction_stress`` law). The prescribed-temperature kernels use the Jimenez (2012) functions on
both sides and refuse the option, as do the adiabatic kernels and the custom, rico and
bulk_coeff fluxes, which use no stability function. The IBSEB building faces keep the
Businger-Dyer functions, and the Cloud Chamber its Jimenez pair. A side-face surface layer
reads its own ``erf.<face>.most.stable_functions``; the immersed wall laws read the
unqualified ``erf.most.*`` keys only.

Inverting the equations above, the MOST stability parameter,

.. math::
  \zeta=\frac{z}{L} = -\kappa z \frac{g}{\bar{\theta}} \frac{\theta_{\star}}{u^{2}_{\star}}

is determined by the friction velocity

.. math::
  u_{\star} = \kappa \overline{u}/[\mathrm{ln}(z/z_0)-\Psi_{m}({z}/{L})]

and the characteristic surface layer temperature

.. math::
  \theta_{\star} = \kappa (\overline{\theta}-\theta_0)/[\mathrm{ln}(z / z_0)-\Psi_{h}(z/L)]


MOST Implementation
~~~~~~~~~~~~~~~~~~~

As noted in :ref:`sec:surface_layer`, the boundary conditions for velocity, temperature, and water vapor do not change
with the flux type. Therefore, the MOST implementation in ERF is a specific method for computing the diffusive fluxes, which are directly written into the stress tensor/vector. The MOST pathway is structured to allow either the surface temperature (:math:`\theta_0`) or surface temperature flux (:math:`\overline{w^{'}\theta^{'}}`) to be enforced. To compute the MOST flux, the following algorithm is applied:

#. Horizontal (planar) averages :math:`\bar{u}`, :math:`\bar{v}` and :math:`\overline{\theta}` are computed at a reference height :math:`z_{ref}` assumed to be within the surface layer.

#. Initially, neutral conditions (:math:`L=\infty, \zeta=0`) are assumed and used to compute a provisional :math:`u_{\star}` using the equation given above. If :math:`\theta_0` is specified, the above equation for :math:`\theta_{\star}` is applied and then the surface flux is computed :math:`\overline{w^{'}\theta^{'}} = -u_{\star} \theta_{\star}`. If :math:`\overline{w^{'}\theta^{'}}` is specified, :math:`\theta_{\star}` is computed as :math:`-\overline{w^{'}\theta^{'}}/u_{\star}` and the previous equation is inverted to compute :math:`\theta_0`.

#. The stability parameter :math:`\zeta` is recomputed using the equation given above based on the provisional values of :math:`u_{\star}` and :math:`\theta_{\star}`.

#. The previous two steps are repeated iteratively, sequentially updating the values of :math:`u_{\star}` and :math:`\zeta`, until the change in the value of :math:`u_{\star}` on each iteration falls below a specified tolerance.

#. Once the MOST iterations have converged, and the planar average surface flux values are known, the approach from `Moeng, Journal of the Atmospheric Sciences, 1984 <https://journals.ametsoc.org/view/journals/atsc/41/13/1520-0469_1984_041_2052_alesmf_2_0_co_2.xml>`_ is applied to consistently compute local surface-normal stress/flux values (e.g., :math:`\tau_{xz} = - \rho \overline{u^{'}w^{'}}`):

   .. math::

     \left. \frac{\tau_{xz}}{\rho} \right|_0 &= u_{\star}^{2} \frac{(u - \bar{u})\overline{{\scriptstyle|}\mathbf{u}{\scriptstyle|}} +  \bar{u}\sqrt{u^2 + v^2} }{\overline{{\scriptstyle|}\mathbf{u}{\scriptstyle|}}^2},

     \left. \frac{\tau_{yz}}{\rho}  \right|_0 &= u_{\star}^{2}  \frac{(v - \bar{v})\overline{{\scriptstyle|}\mathbf{u}{\scriptstyle|}} +  \bar{v}\sqrt{u^2 + v^2} }{\overline{{\scriptstyle|}\mathbf{u}{\scriptstyle|}}^2},

     \left.  \frac{\tau_{\theta z}}{\rho} \right|_0  &= \theta_\star u_{\star} \frac{\overline{{\scriptstyle|}\mathbf{u}{\scriptstyle|}} ({\theta} - \overline{\theta}) +
                                                \sqrt{u^2+v^2}  (\overline{\theta} - \theta_0) }{ \overline{{\scriptstyle|}\mathbf{u}{\scriptstyle|}} (\overline{\theta} -\theta_0) } =
                                                u_{\star} \kappa  \frac{\overline{{\scriptstyle|}\mathbf{u}{\scriptstyle|}} ({\theta} - \overline{\theta})  +
                                                \sqrt{u^2+v^2} (\overline{\theta} - \theta_0) }{ \overline{{\scriptstyle|}\mathbf{u}{\scriptstyle|}} [  \mathrm{ln}(z_{ref} / z_0)-\Psi_{h}(z_{ref}/L)] }

     \left.  \frac{\tau_{q_{v} z}}{\rho} \right|_0  &= q_{v,\star} u_{\star} \frac{\overline{{\scriptstyle|}\mathbf{u}{\scriptstyle|}} ({q_{v}} - \overline{q_{v}}) +
                                                \sqrt{u^2+v^2}  (\overline{q_{v}} - q_{v,0}) }{ \overline{{\scriptstyle|}\mathbf{u}{\scriptstyle|}} (\overline{q_{v}} - q_{v,0}) } =
                                                u_{\star} \kappa  \frac{\overline{{\scriptstyle|}\mathbf{u}{\scriptstyle|}} ({q_{v}} - \overline{q_{v}})  +
                                                \sqrt{u^2+v^2} (\overline{q_{v}} - q_{v,0}) }{ \overline{{\scriptstyle|}\mathbf{u}{\scriptstyle|}} [  \mathrm{ln}(z_{ref} / z_0)-\Psi_{h}(z_{ref}/L)] }

   where :math:`\bar{\psi}` are plane averaged values (at :math:`z_{ref}`) and
   :math:`\overline{{\scriptstyle|}\mathbf{u}{\scriptstyle|}}` is the plane averaged magnitude of horizontal velocity (plane averaged wind speed).
   The instantaneous :math:`u`, :math:`v`, :math:`\theta` and :math:`q_v` are taken at the same point as the
   averages, so that every input is at one height: in the wall-adjacent cell by default, and at the reference
   cell or point when ``erf.most.zref`` or ``erf.most.k_arr_in`` places it higher (or when it is interpolated
   or displaced along the surface normal). Only :math:`\rho` is the wall-adjacent cell's. With the local
   policy, ``erf.most.radius = 0`` and no time filter, the instantaneous values there are the averages
   themselves, and the stress is :math:`\rho u_\star^2` along the wind at the reference point.
   The ``custom``, ``bulk_coeff`` and ``rico`` formulas are defined on the wall-adjacent cell and keep reading
   it, and the embedded-boundary surface layer keeps its own reference.
   We note a slight variation in the denominator of the velocity terms from the form of the
   equations presented in Moeng. This difference is due to how the stress components are computed
   --- i.e., the stress componen in Moeng's work, :math:`\tau_{xz,0}`, is given by :math:`\tau_{xz,0} = u_{\star}^{2} \bar{u}/\overline{{\scriptstyle|}\mathbf{u}{\scriptstyle|}}`,
   where :math:`\bar{u}/\overline{{\scriptstyle|}\mathbf{u}{\scriptstyle|}}` is the unit vector component applied to the total stress :math:`u_{\star}^{2}`.

   Finally, it must be noted that using terrain-fitted coorindates will modify the surface normal and tangent vectors.
   Consequently, the MOST implementation with terrain-fitted coorindates will formally require local vector rotations.
   Stress rotations with MOST are a work in progress but may be activated with ``erf.use_rotate_surface_flux = true``.
   Therefore, running with terrain (``erf.terrain_type = StaticFittedMesh``) and with MOST (``surface_flux.flux_type = "moeng"``) is not recommended.

MOST Inputs
~~~~~~~~~~~~~~~~~~~
To evaluate the fluxes with MOST, the surface rougness parameter :math:`z_{0}` must be specified. This quantity may be considered a constant or may be parameterized through the friction velocity :math:`u_{\star}`. ERF supports five methods for parameterizing the surface roughness: ``constant``, ``charnock``, ``modified_charnock``, ``donelan``, and ``wave_coupled``. The latter four methods parameterize :math:`z_{0} = f(u_{\star})` and are described in `Jimenez & Dudhia, American Meteorological Society, 2018 <https://doi.org/10.1175/JAMC-D-17-0137.1>`_ and `Warner et. al, Ocean Modeling, 2010 <https://doi.org/10.1016/j.ocemod.2010.07.010>`_. The rougness calculation method may be specified with

::

   erf.most.roughness_type_land = STRING  # Z_0 type over land (constant,
                                          # vegetation_table)
   erf.most.roughness_type_sea  = STRING  # Z_0 type over water (charnock, coare3.0,
                                          # donelan, modified_charnock, wave_coupled,
                                          # constant)

Land and water are set separately.  The older single ``erf.most.roughness_type``
input was replaced by these two and now aborts the run if it is present.  The
complete list of surface-layer inputs, with acceptable values and defaults, is in
:ref:`sec:SurfaceLayerInputs`.

With ``erf.most.roughness_type_sea = constant`` a water column keeps the one domain
roughness (``erf.most.z0``, or the file below) and takes the momentum and heat fluxes of
the land formulas; its surface moisture is still the saturation value at the sea surface
temperature. Until this change the value was accepted when read but stopped the run at
the first step.

With ``erf.most.roughness_type_land = vegetation_table`` each land column takes the
roughness of its land-use category (``IVGTYP`` of the initial file, held with
``erf.radiation.seb_vegetation_type_from_file = true``) from Noah-MP's table:

.. math::

   z_0 = f_v \, z_{0,\mathrm{MVT}}(c) + (1 - f_v) \, z_{0,\mathrm{soil}}

for a category :math:`c` with vegetation, where :math:`f_v` is
``erf.radiation.seb_vegetation_fraction``, :math:`z_{0,\mathrm{MVT}}` is the category's
``Z0MVT`` and :math:`z_{0,\mathrm{soil}}` = 0.002 m is ``Z0SOIL``, both from the MODIS
section of ``NoahmpTable.TBL`` (Noah-MP documentation, https://dx.doi.org/10.5065/ew8g-yr95).
The weighting by :math:`f_v` is ERF's, the rule of the one domain roughness that
``seb_vegetation_type`` sets: Noah-MP itself hands the atmosphere :math:`z_{0,\mathrm{MVT}}`
for a vegetated column and :math:`z_{0,\mathrm{soil}}` for a bare one. Urban (13) and barren tundra (20)
have no vegetation but a ``Z0MVT`` above zero and take :math:`z_{0,\mathrm{MVT}}`; snow and
ice (15), barren (16) and water (17) take :math:`z_{0,\mathrm{soil}}`. A water column
(land mask 0) keeps the sea roughness. Every level takes the map, after a regrid and on a
restart too. It needs ``erf.radiation_model = TwoStream``, the ``moeng`` or ``rotate``
flux type on the z-low face and no EB terrain, and it cannot be combined with
``erf.most.roughness_file_name``.

With ``vegetation_table`` and ``roughness_type_sea = constant``, ``erf.most.z0`` is the
roughness of the water columns only (a lake or calm sea, for instance
:math:`2 \times 10^{-4}` m), and the run stops without it: the one land roughness of
``erf.radiation.seb_vegetation_type`` (or 0.1 m) would otherwise stand for water. With any other sea roughness ``erf.most.z0`` would act on no column, and the run
stops. Urban columns take :math:`z_0` = 1 m: the run stops when
the reference height (half the first cell) is not above the largest roughness. The
surface layer bounds :math:`C - \psi_m`, with :math:`C = \ln(z_\mathrm{ref}/z_0)`, from
below by :math:`\max(\min(C/2, 1), 1/2)` (``most_bracket_floor``), which caps
:math:`u_*`. Near the ground the floor is 1/2 and the cap :math:`2 \kappa U`: in neutral and
stable flow this holds below :math:`e^{1/2} z_0` (about 1.65 m for urban), and in
unstable flow also at greater heights once :math:`z/L` is negative enough (at
:math:`z_\mathrm{ref} = e \, z_0` from :math:`z/L \approx -0.2`). Keep the first cell
center well above the largest roughness of the map; a level refined in z, made at a
regrid, is checked when it is made. A checkpoint holds :math:`z_0`: a restart without
``vegetation_table`` keeps the map's values from the checkpoint, as a restart with a new
``erf.most.z0`` keeps the old one. A restart with the map re-applies it to the land columns
only: a water column starts from the checkpoint's :math:`z_0`, and with
``roughness_type_sea = constant`` keeps it, also when the sea roughness type changes to
``constant`` at the restart. In a domain with no water column,
``erf.most.z0`` with ``roughness_type_sea = constant`` is still needed, though it acts on no column.

If the ``charnock`` method is employed, the :math:`a` constant may be specified with ``erf.most.charnock_constant`` (defaults to 0.0185). If the ``modified_charnock`` method is employed, the depth :math:`d` may be specified with ``erf.most.modified_charnock_depth`` (defaults to 30 m). If the ``wave_coupled`` method is employed, the significant wave height and mean wavelength come from a wave model (see `COASTER's documentation of the coupling to WW3 <https://coaster-model.readthedocs.io/en/latest/CouplingToWW3.html>`__): a driver such as COASTER supplies them at level 0 only, and the run stops when they are missing on a level where the sea roughness is computed.

While the MOST methods relevant to air-sea interfaces (``charnock``, ``modified_charnock``, and ``wave_coupled``) dynamically compute :math:`z_{0}`, the ``constant`` case can also allow for spatially varying :math:`z_{0}` if an inputs file is employed. More specifically, one may specify

::

   erf.most.roughness_file_name    = STRING    #Name of file that contains (x,y,z_0)

in the inputs file. The file contains headerless ``x y z0`` triples, ordered
with ``x`` varying fastest at ``xlo + i*dx``, ``ylo + j*dy`` for zero-based
indices. Cover the full horizontal grid with finite, positive ``z0`` in meters.
One triple per line; the lines may also come in another order. A triple belongs to the grid
point it lies within a quarter of the grid spacing of, in each direction, so rounded or
single-precision coordinates are accepted. The run stops, with the line or the grid point,
at a line that is not three numbers, a ``z0`` that is not positive, a second value for a
grid point, and a grid point without a value.
Non-EB terrain fills the surface slab; EB extends each value through the
vertical column, including ghosts. One file supplies level 0 and interpolates
to finer levels; per-level files preserve sharp material boundaries.

When computing an average :math:`\overline{\phi}` for the MOST boundary, where :math:`\phi` denotes a generic variable, ERF supports a variety of approaches. Specifically, ``planar averages`` and ``local region averages`` may be computed with or without ``time averaging``. With each averaging methodology, the query point :math:`z` may be determined from the following procedures: specified distance :math:`z_{ref}` inward from the selected boundary, specified :math:`k_{index}`, or (when employing terrain-fitted coordinates) specified normal vector length :math:`z_{ref}`. The available inputs to the MOST boundary and their associated data types are

::

   erf.most.average_policy    = INT    #POLICY FOR AVERAGING
   erf.most.use_normal_vector = BOOL   #USE NORMAL VECTOR W/ TERRAIN?
   erf.most.use_interpolation = BOOL   #INTERPOLATE QUERY POINT W/ TERRAIN?
   erf.most.time_average      = BOOL   #USE TIME AVERAGING?
   erf.most.z0                = FLOAT  #SURFACE ROUGHNESS [m]
   erf.most.zref              = FLOAT  #QUERY DISTANCE (HEIGHT OR NORM LENGTH) [m]
   erf.most.pot_surf_temp     = FLOAT  #SPECIFIED SURFACE POTENTIAL TEMP [K]
   erf.most.abs_surf_temp     = FLOAT  #SPECIFIED SURFACE ABSOLUTE TEMP [K]
   erf.most.surf_temp_flux    = FLOAT  #SPECIFIED SURFACE TEMP FLUX [K-m/s]
   erf.most.surf_heating_rate = FLOAT  #SPECIFIED RATE OF SURFACE TEMP CHANGE [K/h]
   erf.most.surf_moist        = FLOAT  #SPECIFIED SURFACE MOISTURE [-]
   erf.most.surf_moist_flux   = FLOAT  #SPECIFIED SURFACE MOISTURE FLUX [m/s]
   erf.most.k_arr_in          = INT    #SPECIFIED K INDEX ARRAY (MAXLEV)
   erf.most.radius            = INT    #SPECIFIED REGION RADIUS [grid cells]
   erf.most.time_window       = FLOAT  #WINDOW FOR TIME AVG [s]

On the surface-temperature moisture path, when no positive
``most.surf_moist`` is available, the surface moisture used in the
thermodynamic MOST state falls back to the atmospheric value.

When neither ``erf.most.zref`` nor ``erf.most.k_arr_in`` is given, every mesh uses the center of the first cell above the surface as :math:`z_{ref}`, and on a refined level that level's own first cell, so the reference and the wall-adjacent cell the fluxes read are the same cell on every level (with ``erf.terrain_type = EB`` the default height is half of each level's own :math:`\Delta z`). On a finely refined level that first cell can be thin compared with the roughness length: start-up stops if the reference height is not above ``erf.most.z0``, and a first cell only a few :math:`z_0` thick sits low in the log layer; there, set ``erf.most.zref`` above the first cell. On a vertically stretched mesh (``erf.grid_stretching_ratio`` or ``erf.terrain_z_levels``) that center, and the cell holding a specified :math:`z_{ref}`, come from the actual z levels rather than from a uniform spacing. On a mesh with terrain-fitted coordinates (which a stretched mesh without ``erf.terrain_type`` becomes) the first cell's height above the surface varies with the terrain, so the default is set column by column: half of the local first-cell thickness, with the query point at that cell's center (no displacement along the surface normal and nothing to interpolate) whichever of ``erf.most.use_normal_vector`` and ``erf.most.use_interpolation`` is set. ``erf.most.radius`` must be 0 with the default. A terrain-fitted mesh used to query 10 m above the surface instead; set ``erf.most.zref = 10`` to keep that query. Every terrain-fitted deck without ``erf.most.zref`` changes: when the first cell is thicker than 10 m the same cell's wind is used, but the log law now takes the cell center height rather than 10 m, and when it is thinner the cell changes too. The YSU scheme requires the reference at 10 m, so on a terrain-fitted mesh it needs ``erf.most.zref = 10`` with ``erf.most.use_interpolation = true``. Without interpolation, a specified :math:`z_{ref}` selects, on every mesh and on every level, the cell that holds it, and the log law takes that cell's center height; a :math:`z_{ref}` below the first cell center selects the first cell. A specified query height that lies exactly on a cell face belongs to the cell nearer the surface (with ``erf.most.use_normal_vector`` on a terrain-fitted mesh, to the cell above the face), or is interpolated across it when ``erf.most.use_interpolation`` is true. With ``erf.most.k_arr_in`` the log law takes the center height of the given cell on each level. On the low z face the boxes of each level on the surface must hold the reference (with the averaging radius): a level whose boxes stop below a specified :math:`z_{ref}` or ``erf.most.k_arr_in``, such as a refined level that does not span the column, stops at start-up. With the plane average of a reference that is not on a terrain-fitted mesh or interpolated, a higher box over the same columns may hold it instead. The height in use, or its range over the columns, is printed at start-up (``MOST reference height at level ...``). It is always the height above the surface; on the low z face of a constant-dz mesh, however, a value given in ``erf.most.zref`` is read as an absolute z, the height plus ``geometry.prob_lo[2]``, and ``erf.most.k_arr_in`` as an absolute cell index.

We now consider two concrete examples. To employ an instantaneous ``planar average`` at a specified vertical height above the bottom surface, one would specify:

::

   erf.most.average_policy    = 0
   erf.most.use_normal_vector = false
   erf.most.time_average      = false
   erf.most.z0                = 0.1
   erf.most.zref              = 1.0
   erf.most.surf_temp_flux    = 0.0
   erf.most.surf_moist_flux   = 0.0

By contrast, ``local region averaging`` would be employed in conjunction with ``time averaging`` for the following inputs:

::

   erf.most.average_policy    = 1
   erf.most.use_normal_vector = true
   erf.most.use_interpolation = true
   erf.most.time_average      = true
   erf.most.z0                = 0.1
   erf.most.zref              = 1.0
   erf.most.surf_temp_flux    = 0.0
   erf.most.surf_moist_flux   = 0.0
   erf.most.radius            = 1
   erf.most.time_window       = 10.0

In the above case, ``use_normal_vector`` utilizes the a local surface-normal vector with length :math:`z_{ref}` to construct the positions of the query points. Each query point, and surrounding points that are within ``erf.most.radius`` from the query point, are interpolated to and averaged; for a radius of 1, 27 points are averaged. The ``time average`` is completed by way of an exponential filter function whose peak coincides with the current time step and tail extends backwards in time

.. math::

   \frac{1}{\tau} \int_{-\infty}^{0} \exp{\left(t/\tau\right)} \, f(t) \; \rm{d}t.

Due to the form of the above integral, it is advantageous to consider :math:`\tau` as a multiple of the simulation time step :math:`\Delta t`, which is specified by ``erf.most.time_window``. As ``erf.most.time_window`` is reduced to 0, the exponential filter function tends to a Dirac delta function (prior averages are irrelevant). Increasing ``erf.most.time_window`` extends the tail of the exponential and more heavily weights prior averages.

The state of this filter is written to and read from checkpoint files, so a
restarted run continues the average rather than beginning it again from the
instantaneous value; see :ref:`sec:Checkpoint`. Note that regridding rebuilds
the averaging containers and therefore restarts the filter on the affected
level.

Low-speed corrections
~~~~~~~~~~~~~~~~~~~~~
The following options are available:

::

   erf.most.include_wstar       = true
   erf.most.include_subgrid_vel = true
   erf.most.pblh_calc           = MYNN25

These correspond to a mean surface velocity of

.. math::

   |\bar{\mathbf{u}}| = \sqrt{u^2 + v^2 + (\beta w_*)^2 + V_{sg}^2}

where :math:`w_*` is the (Deardorff) convective velocity scale and
:math:`\beta=1.2` (Beljaars 1995, QJRMS). Because :math:`w_*` is computed from the
boundary layer depth, ``erf.most.include_wstar`` requires ``erf.most.pblh_calc`` to
name a PBL height scheme; leaving it at its default of ``none`` is an error, since no
boundary layer depth would ever be diagnosed. The surface layer diagnoses the
``MYNN25`` height itself, with any ``erf.pbl_type``, but ``MYNNEDMF``, ``YSU`` and
``MRF`` take the height from the PBL scheme of the same name, so
``erf.most.pblh_calc = MYNNEDMF``, ``YSU`` or ``MRF`` requires the same
``erf.pbl_type`` on every level; any other combination is an error. ``MYNNEDMF`` is
the scheme's own hybrid :math:`\theta_v` / TKE height (WRF's ``get_pblh``), the one
it writes to the ``pblh`` plot variable; it is taken from the previous call of the
scheme, so the fluxes at the start of a run use no *w*\* correction.

.. _sec:MovingSurface:

Moving surface
~~~~~~~~~~~~~~
Over an ocean the surface moves with the current, and the stress depends on the wind
relative to it (e.g. Bye and Wolff 1999, JPO). With

::

   erf.most.surface_current = 0.5 0.2

the water surface moves at :math:`(u_s, v_s)` = (0.5, 0.2) m/s along the grid's x and y
axes, not east and north: on a rotated or projected grid an earth-relative current must first
be turned into the grid's directions. The surface layer takes :math:`(u - u_s, v - v_s)`
wherever it uses the near-surface wind: in the mean speed :math:`|\bar{\mathbf{u}}|` and mean
components behind :math:`u_*`, the Obukhov length
and the roughness, in the direction and magnitude of the stresses, and in the wind speed
of the heat and moisture fluxes. The 10 m wind diagnostics ``u_10m`` and ``v_10m`` are the
relative wind from the similarity profile plus the current, so they remain winds over the
ground.

PBL schemes take :math:`u_*`, :math:`\theta_*` and the Obukhov length from the surface layer,
so these are relative to the surface, while the winds a scheme reads from the grid itself stay
absolute. The vertical shear does not depend on the frame, since the current is the same at
every height of a column, but a wind speed does. YSU, for example, forms its surface bulk
Richardson number from the relative mean speed of the surface layer but those of the levels
above from the absolute wind, and the countergradient momentum terms of the newer YSU use the
absolute wind at the lowest level. MRF likewise forms the bulk Richardson numbers of its
boundary-layer height from the absolute wind. MYNN reads only the shear and the surface-layer
scales from the wind, so it is consistent with the moving surface.

Only water moves. A face of the lowest cells takes the current where the cells on both sides
of it are water (land mask 0), and is at rest over land and buildings. A water cell on the
coast therefore has one face at rest across the coastline, and where the surface layer works at
cell centers, averaging the two faces of the cell, it sees half the current along that
direction. A current set with ``erf.most.surface_current`` is uniform and takes no account of
where the water is: lakes and rivers in the land mask move with it as well as the sea, so it is
meant for idealized domains and domains whose only water is the ocean. A surface with no water is an error, since the
current would do nothing; idealized cases are all land unless ``erf.is_land = 0``. The current
is applied at the z-low face on every level, and is not supported with EB terrain.

With ``erf.use_coupled_currents`` an ocean coupler supplies the current instead, as eastward
and northward components at the cell centers of the level-0 surface, through
``ERF::ApplyOceanSurfaceState``. They are turned to the grid axes with the grid orientation
from the latitude and longitude (a grid without them is taken to be aligned with east) and
averaged to the faces. A face takes the current where the cells on both sides of it are water
and covered by the ocean, and is at rest elsewhere, including before the coupler's first call;
lakes the ocean model does not reach stay at rest. The surface is therefore at rest when ERF
initializes, so the initial fluxes, and the TKE initialized from :math:`u_{\star}`, use the
absolute wind; the relative wind takes over from the first step after the coupler's first
call. A regridded level 0 takes the coupler's last current again. Like the coupled SST, it is
applied on level 0 only; refined levels are at rest, so their fluxes use the absolute wind and
differ from level 0's where they meet, and ERF warns at start-up when there are any. The option needs a surface-layer boundary at the
z-low face, or ERF stops at start-up.

Limits on the similarity solution
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
In every flux kernel the log-law brackets :math:`C - \psi_m` and :math:`C - \psi_h`, with
:math:`C = \ln(z_{ref}/z_0)`, are held at or above :math:`C/2` clamped to
:math:`[1/2,\,1]`. In strongly unstable, weak-wind air over rough ground :math:`\psi` exceeds
:math:`C`, and without the floor :math:`u_{\star}` turns negative and, for a prescribed heat
flux, the diagnosed surface temperature falls below the air under an upward flux. The floor
is 1 wherever :math:`z_{ref} \geq e^2 z_0`, stays under the neutral value :math:`C` wherever
:math:`z_{ref} \geq e^{1/2} z_0`, and keeps :math:`u_{\star}` positive and finite where the
roughness length reaches or exceeds :math:`z_{ref}` (:math:`C \leq 0`, e.g. tall canopies on
a fine vertical grid). The value of the floor is tied to the 0.5 under-relaxation of the
:math:`u_{\star}` iteration, which converges on the unstable branch only for brackets above
about 0.8.

With a prescribed surface temperature, :math:`z_{ref}/L` solves
:math:`z_{ref}/L = Ri_b\,(C - \psi_m)^2/(C - \psi_h)` by under-relaxed iteration. In stable air
with :math:`z_0` comparable to or above :math:`z_{ref}` the residual of this equation can come
within the tolerance of zero without crossing it, and the iteration then creeps instead of
converging. If it has not converged after the maximum number of passes, the constant-roughness
kernels (``surface_temp`` and its EB counterpart) solve the same equation by bracketing and
bisection, starting from where the iteration started, instead of stopping the run.

A prescribed *stable* flux (``erf.most.surf_temp_flux`` < 0) can only be carried down to a
minimum wind at :math:`z_{ref}`: with the Businger-Dyer functions the wind a friction velocity
supports, :math:`u_{\star}(C + 5\,z_{ref}/L)/\kappa`, is smallest at :math:`z_{ref}/L = C/10`,
and below that wind the flux has no similarity solution (Basu et al., "An inconvenient 'truth'
about using sensible heat flux as a surface boundary condition in models under stably
stratified regimes", Boundary-Layer Meteorol., 2008). Where the bracket floor binds first
(:math:`C < 1/3`), the minimum is instead where :math:`C + 5\,z_{ref}/L` reaches the floor.
With the QNSE functions the supported wind is :math:`u_{\star}(C + c\,\mathrm{ln}(1 + b_m z_{ref}/L))/\kappa`
with :math:`c = (a_m - b_m)/b_m`; its first minimum, found by a safeguarded Newton iteration on
the bracket where the supported wind falls, sits at a lower wind
than Businger-Dyer's (0.53 against 0.70 m/s at :math:`z_{ref}` = 4.43 m, :math:`z_0` = 0.5 m and
a flux of -0.0025 K m/s), and for :math:`C` above :math:`c\,(2 - \mathrm{ln}\,3)` (10.4 with the
default coefficients) there is none below the bound :math:`z_{ref}/L = 100` of the kernels, which
then hold :math:`z_{ref}/L` there and reduce the flux as at a fold.
Wherever the wind is below the minimum, for example under a forest canopy that slows the
first-cell wind to about 1 m/s, ERF holds :math:`z_{ref}/L` at the fold and applies only the
virtual heat flux that the wind carries there, which is weaker than the prescribed one. Only
the downward prescribed components are reduced: a prescribed evaporation flux that offsets
part of the cooling is applied in full, and so is an upward sensible flux when a prescribed
condensation flux makes the net flux stable. Prescribing the surface temperature
(``erf.most.pot_surf_temp``, optionally with ``erf.most.surf_heating_rate`` to cool it in
time, as the GABLS1 and Stable_ABL_Flat inputs do) avoids this limit. For weak-wind
convective runs, ``erf.most.include_wstar`` adds the convective velocity scale to the wind and
keeps the solution away from the bracket floor.

On a refined level, the ``MYNN25`` diagnostic runs on the level's own columns only when its
grids run from the ground to the top of the domain in every column. A refined region that
ends lower (a patch near the ground, say) cannot see the top of a boundary layer deeper than
itself, and one that does not reach the ground (a region aloft) has no column to scan, so
either takes the PBL height of the next coarser level at each of its columns instead: each
fine column gets the height of the coarse column that holds it. With subcycling that is the
coarse height of the start of the coarse step. With EB terrain every level still diagnoses
its own.

The subgrid velocity scale
:math:`V_{sg}` handles weak large-scale flow that is underresolved (Mahrt & Sun
1995, MWR). This is parameterized as

.. math::

   V_{sg} = 0.32 \left(\frac{\Delta x}{5000} - 1 \right)^{0.33}

which vanishes for grid spacings of :math:`\Delta x < 5` km.

The ``MYNN25`` PBL height is found by scanning each column upwards from the ground, so
it does not depend on how the grids are decomposed: where boxes are stacked in z, the
scan runs on the whole column they make up.  The scan ends at the top of the grids, so
on a refined level that stops below the top of the domain a PBL top above the refined
region is not found.  The PBL height is zero wherever it is not found, and wherever
the grids of a level do not reach the ground.  With ``erf.terrain_type = EB`` the PBL
height is stored on the three-dimensional grids, and every grid must start at the
bottom of the domain (no decomposition in z); the run aborts otherwise.

Surface Layer boundary on all faces
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

While the surface layer boundary condition is primarily used on the bottom z face (zlo), it can also be applied to all other domain sides.
This can allow MOST theory to be used on faces for simulating closed environments (e.g, cloud chamber).

To use the surface layer boundary on different faces, all existing MOST options are prefixed with the corresponding face name (`xlo`, `ylo`, `zlo`, `xhi`, `yhi` `zhi`).
For example,

::

    xlo.type = "surface_layer"
    ylo.type = "surface_layer"

    erf.xlo.surface_layer.flux_type = MOENG
    erf.xlo.most.pot_surf_temp = 289.5
    erf.xlo.most.surf_moist = 0.00765
    erf.xlo.most.z0 = 0.000035
    erf.xlo.most.zref = 0.03125
    erf.xlo.most.average_policy = 1
    erf.xlo.most.radius = 0

    erf.ylo.surface_layer.flux_type = MOENG
    erf.ylo.most.pot_surf_temp = 289.5
    erf.ylo.most.surf_moist = 0.00765
    erf.ylo.most.z0 = 0.000035
    erf.ylo.most.zref = 0.03125
    erf.ylo.most.average_policy = 1
    erf.ylo.most.radius = 0


The face name is omitted when ``zlo`` is the only surface-layer face, so an input
file written before this capability existed keeps working unchanged: with
``zlo.type = "surface_layer"`` and no other surface-layer face, ``erf.most.*`` and
``erf.surface_layer.*`` are read as before.

As soon as a second surface-layer face is declared, every face is expected to
qualify its inputs, ``zlo`` included.  Unqualified inputs are still honored in
that case -- they are applied to ``zlo``, with a warning asking that they be
migrated to ``erf.zlo.most.*`` and ``erf.zlo.surface_layer.*`` -- so that adding a
wall to a working deck cannot silently fall back to the built-in defaults.  Giving
both spellings at once (``erf.most.z0`` together with ``erf.zlo.most.z0``, say) is
an error and aborts, since there is no way to tell which one was meant.

Note that not all existing options are supported when using MOST on other faces (such as interpolation and time averaging).
Currently the `MOENG` flux type is supported on all faces; ``bulk_coeff``,
``custom`` and ``rico`` abort anywhere else.  Of the surface thermodynamic
pathways, only the prescribed surface potential temperature (``most.pot_surf_temp``) carries the
orientation through to the flux, so a prescribed surface heat flux
(``most.surf_temp_flux``), the fully adiabatic case, and any variable sea
roughness (``most.roughness_type_sea`` other than ``constant`` over water cells)
abort on a face other than zlo rather than run with the zlo sign convention.  The
MOST PBL-height diagnostic (``most.pblh_calc``) and the free-convection correction
it feeds (``most.include_wstar``) are likewise zlo-only.
Lateral (x/y) surface-layer boundaries currently require every grid on that
level to span its full vertical extent.  Grids decomposed in z and
partial-height refined grids are not supported; configure
``amr.max_grid_size_z`` accordingly.
Deardorff LES, RANS, and PBL models, including SHOC, support SurfaceLayer
only at zlo; they cannot be combined with lateral or upper surface-layer
boundaries.  Smagorinsky LES, including its 2-D variant, uses the generic
all-face diffusion path and is supported.

Prescribed time-varying surface forcing
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Instead of computing fluxes directly through MOST, the surface land/ocean fluxes can be prescribed over time from a text file.

Additionally, the sea-surface temperature can be prescribed while allowing MOST to compute the surface fluxes.

**For prescribing surface fluxes from H, LE, and TAU:**

.. code-block:: text

   erf.most.use_sfc_fluxes = true     # flag for prescribing surface fluxes
   erf.most.sfc_file       = sfc.txt  # path to file containing surface data

where ``erf.most.sfc_file`` is the path to a text file with the following example format:

.. code-block:: text

   day sst(K) H(W/m2) LE(W/m2) TAU(m2/s2)
   205.500 293.65   4.43  22.73 0.00
   205.542 295.63  43.55  88.67 0.00
   205.583 298.40 104.08 154.39 0.00

``H`` and ``LE`` are dynamic fluxes and are applied as :math:`H/c_{p}` and :math:`LE/L_{v}`;
``TAU`` is the kinematic stress :math:`u_{\star}^{2}` and is multiplied by the local density, so the
applied surface stress is :math:`\rho \, \mathrm{TAU}`.

This mode implies ``erf.most.flux_type = custom`` and is not compatible with an active land surface model, EB,
or ``erf.most.rhosurf``.
The existing text-file forcing restriction with EB remains in effect.


**For prescribing sea-surface temperature:**

.. code-block:: text

   erf.most.use_sfc_sst = true     # flag for prescribing sea-surface temperature
   erf.most.sfc_file    = sfc.txt  # path to file containing surface data

where ``erf.most.sfc_file`` is the path to a text file with the same format as above,
or purely time and SST information, such as:

.. code-block:: text

   day sst(K)
   203.000000  292.800
   204.000000  294.580

The SST column in this file is absolute temperature in kelvin. ERF converts
it to the SurfaceLayer's canonical potential-temperature field using the
physical surface pressure diagnosed from the lowest atmospheric cell. In
contrast, ``erf.most.pot_surf_temp`` and ``erf.most.surf_heating_rate`` are already
specified in the SurfaceLayer potential-temperature convention, while
``erf.most.abs_surf_temp`` (with ``erf.most.surf_heating_rate`` then a rate of change of
the absolute temperature) is converted every step with the same diagnosed surface
pressure. ``erf.most.surf_temp`` is the deprecated spelling of ``erf.most.pot_surf_temp``. SST and
skin-temperature data from WRFInput, wrflowinp, and Metgrid are kept as absolute
temperature and converted the same way, with the current diagnosed surface pressure,
each time the SurfaceLayer uses them; coupled SST is converted when it enters
the SurfaceLayer, while Noah-MP's absolute ``t_sfc`` remains owned by the
radiation path and is not adopted as the SurfaceLayer field.

Notes
^^^^^

With ``erf.terrain_type = EB``, ``erf.eb_boundary_type = SurfaceLayer``
activates MOST independently of ``zlo.type``, which may remain ``SlipWall``
when covered by EB terrain. A diffusive closure is required. Prescribe
roughness with ``erf.most.z0`` or ``erf.most.roughness_file_name``, using
``erf.is_land = 1`` and ``erf.most.roughness_type_land = constant``.

For any ``zlo.type``, the first ``erf.data_log`` file
reports ``u_star``, ``t_star``, and ``olen`` as ``nan`` (unavailable).
The existing surface sum samples the lowest grid plane of the 3D EB fields,
not the embedded surface; an average over that surface is not implemented.

EB SurfaceLayer does not support sea surface-flux models, planar SST/TSK,
coupled-ocean SST, or LSM surface-temperature/flux providers. These planar
providers have no defined mapping to EB cut cells.

- For both flux and sst modes, the time column is reset relative to the simulation elapsed time (t=0s). This might cause issues with simulations initialized with real data, such as WRFInput.
- The sst mode only applies the surface temperature where there are ocean cells (landmask=0). This can be forced with ``erf.is_land = 0``.
- The surface fluxes are currently applied regardless of land mask (both ocean and land).
