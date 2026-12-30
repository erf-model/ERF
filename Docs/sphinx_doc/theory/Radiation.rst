
 .. role:: cpp(code)
    :language: c++

 .. role:: f(code)
    :language: fortran

.. _Radiation:

Radiation
=========

Radiative transfer in ERF includes both a full k-distribution model (RRTMGP) for detailed studies
and a simplified two-stream model for idealized and intermediate-complexity atmospheric simulations.
This section describes the surface terrain correction shared by RRTMGP and TwoStream, the temperatures ERF gives RRTMGP,
and the two-stream radiation model's physics. The two-stream model employs Beer-Lambert direct-beam
attenuation for shortwave radiation, a Meador-Weaver two-stream diffuse field combined by the adding method
with the surface albedo, gray-gas longwave two-stream, and an optional Simplified Surface Energy Balance (SEB) module.

.. _sec:TopographicRadiation:

Topographic correction of surface radiation
-------------------------------------------

With RRTMGP or TwoStream on a static terrain-following mesh,
``erf.topo_shading`` removes direct sunlight obstructed by resolved terrain,
``erf.if_building_shading`` does the same for height-map immersed buildings,
and ``erf.slope_rad`` adjusts the direct beam for surface slope. All options
default to false; runtime controls are listed in
:ref:`inputs-topographic-radiation`. The correction follows the surface-only
approach used by WRF: it changes the shortwave forcing of the land model or the
force-restore ground while
retaining the column solver's atmospheric fluxes and heating. It is not a
three-dimensional atmospheric radiative-transfer solve.

Let :math:`h(x,y)` be the terrain elevation, :math:`\boldsymbol{s}` the unit
vector toward the sun in grid coordinates, and :math:`\mu` the solar zenith
cosine supplied with the raw surface forcing. RRTMGP uses the sun at its
radiation-interval midpoint and its interval-averaged :math:`\mu`; TwoStream
uses the sun and :math:`\mu` of its current sweep. The upward
terrain normal and nonnegative incidence cosine are

.. math::

   \boldsymbol{n} = \frac{(-h_x,-h_y,1)}{\sqrt{1+h_x^2+h_y^2}},
   \qquad I = \max(0,\boldsymbol{n}\cdot\boldsymbol{s}).

For :math:`\mu>10^{-4}`, with both corrections enabled, the surface
shortwave flux is

.. math::

   F_{\mathrm{SW,terrain}} = F_{\mathrm{diffuse}}
       + (1-S)\,\frac{I}{\mu}\,F_{\mathrm{direct,horizontal}},

where :math:`S=1` if terrain obstructs the ray toward the sun or the ray sun
has :math:`s_z\leq10^{-4}`, and :math:`S=0` otherwise. ERF sets :math:`I=0`
at that cutoff. Disabling shading sets :math:`S=0`; disabling the slope
correction replaces :math:`I/\mu` with 1. When the supplied cosine is at or
below :math:`10^{-4}`, the correction is bypassed, with shadow mask 0 and
direct factor 1. RRTMGP's midpoint sun can be below its cutoff while the
interval-averaged cosine remains above it; then the direct factor is 0 when
either correction is enabled. A surface facing away from the sun has
:math:`I=0` even when no other terrain casts a shadow on it.

The visible and near-infrared direct fluxes receive the same factor. Their
diffuse components are preserved, and the corrected components supply the
broadband sum for Noah-MP. SLM consumes the spectral components. Longwave and
the radiation solver's solar zenith cosine are preserved. Diffuse sky-view
reduction and radiation reflected or emitted by surrounding terrain are not
included.

**The force-restore ground.** With no land-surface model and the force-restore
ground (``erf.radiation.seb_enable``), the ground takes the same direct factor:
:math:`D = (1-S)\,I/\mu` with ``erf.slope_rad``, :math:`D = 1-S` without it. As for the land
models, :math:`I` is taken on the unit normal, so :math:`D` is per unit area of the slope,
the convention of WRF's slope correction; the balance is per unit horizontal area, and the
two differ by the cosine of the slope angle. With TwoStream the net
shortwave of each column becomes

.. math::

   F_{\mathrm{SW,net}} = F_{\mathrm{SW,net,flat}} + (D-1)\,(1-\alpha_{\mathrm{dir}})\,F_{\mathrm{direct}},

where :math:`F_{\mathrm{direct}}` is the beam that reaches the column's ground in the sweep
and :math:`\alpha_{\mathrm{dir}}` its direct albedo. Under a building's shadow of
``erf.ibseb.two_stream_buildings`` :math:`D=0`, so the beam is removed once where the
two shadows overlap. With RRTMGP the ground keeps the corrected shortwave down,
:math:`F_{\mathrm{SW,terrain}}`, in place of RRTMGP's, and takes its one broadband
albedo. In both cases the sweep's heating and upward fluxes, and the column's
diffuse shortwave and longwave, are unchanged.

Terrain geometry and search
^^^^^^^^^^^^^^^^^^^^^^^^^^^

Surface heights are the horizontal average of the four bottom mesh nodes
around each mass point. This uses the final ERF mesh after WRFInput, Metgrid,
or idealized terrain initialization. Height differences and map factors give
the physical slopes. Latitude/longitude gradients rotate the geographic sun
vector onto the grid axes; idealized grids without those fields use east and
north as their grid axes.

For each target cell, the search samples the terrain along a ray toward the
sun, with bilinear interpolation between mass points. A terrain height above
the ray blocks the direct beam. The maximum horizontal ray distance is
``erf.shadlen``, default 25 km. Periodic directions wrap, and nonperiodic
domain boundaries terminate the search. Physical distances use the target's
map factors throughout the ray, a local tangent-plane approximation.

The cached terrain includes off-rank heights and ancestor terrain outside
refined grids, with piecewise-constant prolongation from ancestors. Regridding
invalidates the affected geometry caches. When a fine level inherits radiation,
ERF interpolates the raw surface forcing before applying the fine level's
terrain correction, avoiding a second correction of already adjusted fluxes.
Fine Noah-MP levels still follow the existing land-model rule: a level without
its own land setup file inherits level-0 land state.

Update timing
^^^^^^^^^^^^^

With RRTMGP, the mask and slope factor update when it computes radiation,
every ``erf.rad_freq_in_steps`` ERF steps, and remain fixed between updates.
RRTMGP averages its zenith cosine over the upcoming radiation interval; the
terrain correction uses the sun direction at that interval's midpoint, keeping
the column solver's zenith cosine as the land-model input. With TwoStream, the
ray-traced terrain and building masks update every
``erf.shading_update_interval`` seconds (zero by default, meaning every sweep),
while the slope factor and corrected forcing update every sweep. A night-to-day
or day-to-night transition refreshes the masks immediately at the level scale;
with per-column latitude and longitude, a later local sunrise waits for the
next scheduled refresh. This approximates shadow motion over a nonzero interval,
so resolving a moving shadow requires a sufficiently short interval. The cached
mask is not checkpointed, so a nonzero interval is not restart-bitwise: it is
refreshed at restart time. Raw surface forcing is not checkpointed:
after restart or a level regrid, a full-column level without it forces an
RRTMGP update on its next step, even if that step is off schedule. With
``erf.rad_freq_in_steps > 1``, restarts may therefore lose bitwise equivalence
to uninterrupted runs and regrids may add radiation calls. The forced update
still averages the zenith cosine over the full interval. A fine level that
inherits radiation interpolates the parent's forcing and uses its radiation
time for the terrain correction instead of forcing an update.

See :ref:`sec:Plotfile2DTopographicRadiation` for diagnostics of the cast shadow,
slope factor, and original and corrected shortwave fluxes.

.. _sec:RRTMGPColumnTemperatures:

Temperatures RRTMGP receives
-------------------------------------------

ERF hands RRTMGP three temperatures per column:

- ``t_lay``, at each cell center: the air temperature of the cell. It sets the gas optical
  properties and the Planck source at the layer center.
- ``t_lev``, at each horizontal face (``nlay+1`` of them): it accounts for the variation of the
  Planck source across each layer. The interior faces and the top face take the air
  temperature interpolated between the cell centers on either side, each weighted by its
  distance to the face.
- ``t_sfc``, one per column: the surface temperature, which sets the surface's own emission
  :math:`\varepsilon\sigma T_s^4`. It is the land-surface model's field, else the surface
  layer's surface temperature (converted from potential temperature), else ``erf.rad_t_sfc``;
  the force-restore ground supplies its skin (`RRTMGP as the radiation of the ground`_).

The bottom face, ``t_lev`` at :math:`k = 0`, is set to ``t_sfc``, not to an air temperature.
RRTMGP's own all-sky example makes the two equal as well. This face does not change the lowest
layer's optical properties or its upward emission. Its direct effect is on the correction to
that layer's downward emission for the variation of the Planck source across the layer. The
choice is therefore an assumption about how the source varies through the lowest layer: that
the air temperature approaches the surface temperature at the ground.

The face is not extrapolated from the two lowest cells. The temperature profile in the
surface layer is generally nonlinear, with its strongest gradients close to the ground, so a
linear extrapolation is not clearly a better estimate of the air temperature there.

The choice matters most where the skin and the air above it differ by several kelvin: over
sunlit or clear-night ground, with a land-surface model, and with the force-restore ground.
It could be revisited with a parameterization of the air temperature at the ground; see
Edwards et al. (2014) for the impact of radiation in a large-eddy simulation of the GABLS3
nocturnal boundary layer and morning transition.


Shortwave Radiation
--------------------------------------

The shortwave (solar) radiation calculation in the two-stream model is split into direct-beam
and diffuse components. The shortwave direct-beam radiation is attenuated through the atmosphere according to the
Beer-Lambert law:

.. math::

   I_{sw,\text{direct}}(z) = I_0 \mu_0 e^{-\tau_{\text{sw}} \sec(\theta_z)}

where :math:`I_0` is the top-of-atmosphere irradiance (``erf.fixed_total_solar_irradiance``, or
1360.9 W/m² scaled by the Earth-Sun distance factor of the date from the same orbital code RRTMGP
uses), :math:`\mu_0 = \cos(\theta_z)` is the cosine of the solar zenith angle
(``erf.fixed_solar_zenith_angle``, or the sun's position over each column at the calendar time
given by ``start_datetime``), :math:`\tau_{\text{sw}}` is the
vertically integrated shortwave optical depth above height :math:`z`, and :math:`\sec(\theta_z)` accounts
for the path-length modification. The optical depth may be spatially uniform (static :math:`\tau_{\text{per\_layer}}`)
or dynamically diagnosed from water vapor and cloud liquid water content, parameterized as:

.. math::

   \tau_{\text{sw}}(k) = \tau_{\text{per\_layer}} + \tau_{\text{cloud}}(k) + c_{\text{qv}} q_v(k) + c_{\text{qc}} q_c(k)

where :math:`\tau_{\text{cloud}}(k)` is added only within the prescribed cloud layer, and the coefficients
:math:`c_{\text{qv}}` and :math:`c_{\text{qc}}` are zero by default.



This per-layer model (``tau_model = per_layer``, the default) assigns the same optical depth to every
layer regardless of its thickness, so the column optical depth scales with the number of vertical cells.
The mass model (``tau_model = mass``) instead builds each layer's optical properties from its mass path
:math:`\rho \, \Delta z`:

.. math::

   \tau_{\text{sw}}(k) = \rho \Delta z \left( k_{\text{abs,dry}} + k_{\text{sca,dry}} + k_{\text{abs,v}} q_v + k_{\text{ext,c}} q_c \right),

with the constituents mixed by extinction weighting into the layer single-scattering albedo and asymmetry
factor, :math:`\omega_0 = \sum_i \omega_i \tau_i / \tau` and :math:`g = \sum_i g_i \omega_i \tau_i / \sum_i \omega_i \tau_i`
(dry and vapor absorption with :math:`\omega = 0`, Rayleigh scattering with :math:`\omega = 1, g = 0`, cloud water
with ``sw_cloud_omega`` and ``sw_cloud_g``; ``sw_kext_cloud`` :math:`\approx 3 / (2 \rho_w r_{\text{eff}})`,
i.e. :math:`1500 / r_{\text{eff}}` m²/kg with :math:`r_{\text{eff}}` in µm, gives 150 m²/kg for 10 µm droplets). The prescribed cloud band, the moisture
coefficients and the aerosol term are added on top as before. The mass-path terms are then a property of
the atmosphere, not of the grid; the prescribed cloud band, the moisture coefficients and a constant aerosol
profile are still added per layer, so they keep a dependence on the vertical resolution (see
:ref:`sec:TwoStreamVsRRTMGP`). The longwave band uses the mass path described below.
The diffuse (scattered) shortwave field has upward and downward streams and is solved with the
two-stream approximation. Each layer :math:`k` with optical depth :math:`\tau`, single-scattering albedo
:math:`\omega_0` and asymmetry factor :math:`g`,

.. math::

   \omega_0 = \frac{\text{scattering cross-section}}{\text{total extinction cross-section}}, \quad
   g = \left\langle \cos(\theta) \right\rangle_{\text{scattering}},

is characterized by its reflectance and transmittance for diffuse incidence, :math:`R_{\text{dif}}` and
:math:`T_{\text{dif}}`, and by the diffuse flux it reflects upward and transmits downward per unit direct-beam
flux incident at its top, :math:`R_{\text{dir}}` and :math:`T_{\text{dir}}` (the surviving direct beam is
:math:`T_{\text{ns}} = e^{-\tau/\mu_0}`). With the practical-improved-flux-method coefficients
(Zdunkowski et al. 1980)

.. math::

   \gamma_1 = \frac{8 - \omega_0 (5 + 3g)}{4}, \quad
   \gamma_2 = \frac{3 \omega_0 (1 - g)}{4}, \quad
   \gamma_3 = \frac{2 - 3 g \mu_0}{4}, \quad
   \gamma_4 = 1 - \gamma_3, \quad
   k = \sqrt{\gamma_1^2 - \gamma_2^2},

the Meador and Weaver (1980) layer solution reads

.. math::

   R_{\text{dif}} = \frac{\gamma_2 (1 - e^{-2 k \tau})}{D}, \qquad
   T_{\text{dif}} = \frac{2 k e^{-k \tau}}{D}, \qquad
   D = k (1 + e^{-2 k \tau}) + \gamma_1 (1 - e^{-2 k \tau}),

and, with :math:`\alpha_1 = \gamma_1 \gamma_4 + \gamma_2 \gamma_3` and
:math:`\alpha_2 = \gamma_1 \gamma_3 + \gamma_2 \gamma_4`,

.. math::

   R_{\text{dir}} = \frac{\omega_0}{D (1 - k^2 \mu_0^2)} \left[ (1 - k\mu_0)(\alpha_2 + k\gamma_3)
      - (1 + k\mu_0)(\alpha_2 - k\gamma_3) e^{-2k\tau} - 2 (k\gamma_3 - \alpha_2 k \mu_0) e^{-k\tau} T_{\text{ns}} \right],

   T_{\text{dir}} = -\frac{\omega_0}{D (1 - k^2 \mu_0^2)} \left[ (1 + k\mu_0)(\alpha_1 + k\gamma_4) T_{\text{ns}}
      - (1 - k\mu_0)(\alpha_1 - k\gamma_4) e^{-2k\tau} T_{\text{ns}} - 2 (k\gamma_4 + \alpha_1 k \mu_0) e^{-k\tau} \right].

A non-scattering layer (:math:`\omega_0 = 0`) has :math:`R_{\text{dif}} = R_{\text{dir}} = T_{\text{dir}} = 0`
and :math:`T_{\text{dif}} = e^{-2\tau}`; a conservative layer (:math:`\omega_0 = 1`) satisfies
:math:`R_{\text{dif}} + T_{\text{dif}} = 1` and :math:`R_{\text{dir}} + T_{\text{dir}} + T_{\text{ns}} = 1`.

The layers are combined with the surface by the adding method. Let :math:`A_m` be the albedo of everything
below interface :math:`m` for diffuse light and :math:`S_m` the upward diffuse flux at interface :math:`m`
produced by the direct beam illuminating everything below it. The surface, with direct-beam albedo
:math:`\alpha_{\text{dir}}` (user-specified or LSM-provided) and diffuse albedo :math:`\alpha_{\text{dif}}`
(``surface_albedo_sw_diffuse``, equal to :math:`\alpha_{\text{dir}}` unless set; or both from
the ground, :ref:`sec:TwoStreamGroundAlbedo`), starts the recursion,

.. math::

   A_0 = \alpha_{\text{dif}}, \qquad S_0 = \alpha_{\text{dir}} F_{\text{dir}}(0),

and each layer :math:`m` (between interfaces :math:`m` and :math:`m+1`) adds

.. math::

   A_{m+1} = R_{\text{dif}} + \frac{T_{\text{dif}}^2 A_m}{1 - R_{\text{dif}} A_m}, \qquad
   S_{m+1} = R_{\text{dir}} F_{\text{dir}}(m+1) + \frac{T_{\text{dif}} \left[ S_m + A_m T_{\text{dir}} F_{\text{dir}}(m+1) \right]}{1 - R_{\text{dif}} A_m}.

With no diffuse flux incident at the top of the atmosphere, the downward pass gives the diffuse downward and
upward fluxes on every interface,

.. math::

   F^{\downarrow}_{\text{dif}}(m) = \frac{T_{\text{dif}} F^{\downarrow}_{\text{dif}}(m+1) + T_{\text{dir}} F_{\text{dir}}(m+1) + R_{\text{dif}} S_m}{1 - R_{\text{dif}} A_m}, \qquad
   F^{\uparrow}_{\text{dif}}(m) = A_m F^{\downarrow}_{\text{dif}}(m) + S_m,

and the net shortwave flux :math:`F_{\text{sw,net}}(m) = F_{\text{dir}}(m) + F^{\downarrow}_{\text{dif}}(m) - F^{\uparrow}_{\text{dif}}(m)`
whose divergence drives the shortwave heating rate. The surface absorbs
:math:`(1 - \alpha_{\text{dir}}) F_{\text{dir}}(0) + (1 - \alpha_{\text{dif}}) F^{\downarrow}_{\text{dif}}(0)`, which is the
``SW_surface`` diagnostic; the reflected flux leaving the top, :math:`F^{\uparrow}_{\text{dif}}(n)`, is ``SW_up_TOA``.

Cloud scattering properties may differ from the clear-sky values (e.g., :math:`\omega_0^{\text{cloud}}` for
liquid water clouds). The cloud/clear-sky distinction is blended according to the cloud fraction :math:`C_f`:

.. math::

   F_{\text{sw,net}} = (1 - C_f) F_{\text{sw,net}}^{\text{clear}} + C_f F_{\text{sw,net}}^{\text{cloudy}}

Longwave Radiation
--------------------------------------

The longwave (thermal) radiation employs a gray-gas two-stream formulation (Toon et al. 1989)
to compute upward and downward fluxes. Assume local thermodynamic equilibrium (LTE): each layer emits radiation according to the
Planck function :math:`B(T)` weighted by the emissivity of the gray gas. The optical depth is
parameterized similarly to shortwave:

.. math::

   \tau_{\text{lw}}(k) = \tau_{\text{lw,per\_layer}} + \tau_{\text{cloud,lw}}(k) + c_{\text{qv,lw}} q_v(k) + c_{\text{qc,lw}} q_c(k)

Alternatively (``lw_mass_absorption_enable = true``) the gray optical depth follows the mass path of
each layer,

.. math::

   \tau_{\text{lw}}(k) = \rho \, \Delta z \left( k_{\text{dry}} + k_{\text{v}} q_v + k_{\text{c}} q_c \right),

so this part of the column optical depth is independent of the vertical resolution (terms added per
layer, listed in :ref:`sec:TwoStreamVsRRTMGP`, are not), water vapor and cloud water
have a real greenhouse effect, and the cloud term reproduces the Stephens (1978) emissivity
:math:`\epsilon_c = 1 - e^{-0.158 \, \text{LWP}}` (LWP in g/m²). The cloud-band, moisture-coefficient
and aerosol additions of the previous equation still apply on top of this base.

The emission temperature of each layer is the absolute temperature, recovered from the prognostic
:math:`\rho\theta` through the equation of state and the Exner function,

.. math::

   p = p_0 \left( \frac{R_d \, \rho \, \theta_m}{p_0} \right)^{\gamma}, \qquad
   T = \theta \left( \frac{p}{p_0} \right)^{R_d / c_p},

where :math:`\theta_m = \theta (1 + R_v q_v / R_d)` is the moist potential temperature. The column
sweeps follow ERF's vertical index convention: the lowest cell-centered index is the layer adjacent to
the surface and the highest index is the layer adjacent to the top of the domain, with fluxes stored on
the layer interfaces between them. On a stretched or terrain-following grid the thickness of a layer is
the distance between its two interfaces, taken from the nodal heights ``z_phys_nd`` (each interface
height over a column is the mean of its four nodes); that thickness enters both the heating-rate
divergence :math:`\Delta F / (\rho c_p \Delta z)` and the mass path :math:`\rho \Delta z` of the
mass optical-depth model. On a uniform grid it is the cell size.

In each layer, the two-stream equations for upward (:math:`F_{\uparrow}`) and downward (:math:`F_{\downarrow}`)
fluxes are:

.. math::

   \frac{dF_{\uparrow}}{d\tau} = F_{\uparrow} - \sigma T^4, \quad
   \frac{dF_{\downarrow}}{d\tau} = -F_{\downarrow} + \sigma T^4

where :math:`\tau` is the longwave flux optical depth, counted downward from the top. Across a layer of
optical depth :math:`\Delta\tau` at temperature :math:`T` this gives
:math:`F_{\text{out}} = F_{\text{in}} e^{-\Delta\tau} + \sigma T^4 (1 - e^{-\Delta\tau})`, so an opaque layer
emits :math:`\sigma T^4`.
These are integrated over each model layer using an upward sweep (from the surface upward) and a downward
sweep (from the top-of-atmosphere downward), with boundary conditions:

- **At the surface** (:math:`z = 0`, :math:`\tau = \tau_{\text{col}}`): The surface emits according to
  Stefan-Boltzmann with emissivity :math:`\epsilon_{\text{lw}}`:

  .. math::

     F_{\uparrow}(0) = \epsilon_{\text{lw}} \sigma T_s^4 + (1 - \epsilon_{\text{lw}}) F_{\downarrow}(0)

  where :math:`\sigma = 5.67 \times 10^{-8} \, \text{W/(m}^2\text{·K}^4)` is the Stefan-Boltzmann constant
  and :math:`T_s` is the surface temperature.

- **At the top-of-atmosphere** (:math:`z = z_{\text{top}}`): No downward flux from space:

  .. math::

     F_{\downarrow}(z_{\text{top}}) = 0

The net longwave flux divergence in each layer drives the longwave heating rate:

.. math::

   H_{\text{lw}} = -\frac{1}{\rho c_p} \frac{\partial}{\partial z} (F_{\uparrow} - F_{\downarrow})

where :math:`\rho` is air density and :math:`c_p` is the specific heat at constant pressure.

Both the shortwave and the longwave heating rates are temperature tendencies. ERF advances
:math:`\rho\theta`, so the two-stream model stores the corresponding potential-temperature tendency,

.. math::

   \left.\frac{\partial \theta}{\partial t}\right|_{\text{rad}} = \frac{H_{\text{sw}} + H_{\text{lw}}}{\pi},
   \qquad \pi = \left( \frac{p}{p_0} \right)^{R_d / c_p},

in the ``qheating_rates`` array (and the ``qsrc_sw`` / ``qsrc_lw`` plot variables), which the
:math:`\rho\theta` source term multiplies by :math:`\rho`. This is the same convention as the RRTMGP path.

Grid Requirements
--------------------------------------

Both sweeps integrate a whole atmospheric column in one pass, from the surface at the lowest
:math:`k` to the top of the atmosphere at the highest. Each grid must therefore span the domain
in the vertical: a box that holds only part of a column would see neither the beam arriving from
above nor the cooling to space, and would return heating rates that look plausible and are wrong.
ERF decomposes the base grid in :math:`z` only when ``amr.max_grid_size_z`` is smaller than the
number of cells in :math:`z`, so setting

.. code-block:: none

   amr.max_grid_size_z = <at least amr.n_cell in z>

is enough to satisfy this. The model aborts with a message naming this input if it is given a
vertically decomposed grid. The horizontal decomposition is unconstrained, and the results do not
depend on it or on the ``fabarray.mfiter_tile_size`` tiling.

On a refined run a level is free to cover only part of the column, and that is supported: a
level whose grids do not reach the domain top or bottom is a *nested patch*, and rather than
sweeping it ERF interpolates its heating rates and fluxes from its parent -- the same route
RRTMGP takes (``is_nested_patch``). Nothing needs to be set for this.

The requirement is per box, not per level: the sweep needs a whole column inside one box. Several
layouts fail it -- a level that stops short of the domain top, a level tagged at different heights
in different horizontal regions (surface convection in one place, cloud tops in another), or grids
decomposed in the vertical -- and above level 0 they all take the same route, interpolation from
the parent. None of them is an error.

Level 0 is the exception, because it has no parent. It always covers the domain, so a box there
that does not span :math:`z` is decomposed in the vertical, and that is refused at start-up.
ERF's default ``amr.no_box_split_dir = 2`` already forbids that decomposition, so the refusal is
a backstop rather than something a normal deck meets.

If you would rather a refinement patch be solved on its own than interpolated, setting

.. code-block:: none

   amr.refine_whole_domain_dir = 2

makes AMReX cluster the tagged cells in the horizontal only and emit refinement boxes that span
the whole domain in :math:`z`, so every level carries complete columns and every level runs its
own sweep. A refinement box given explicitly through ``erf.boxN.in_box_lo``/``in_box_hi`` spans
:math:`z` already when the :math:`z` extent is omitted, since the two-value form defaults to the
full domain.

Multiple Levels
--------------------------------------

Every level that carries complete columns runs its own column sweep over its own state, terrain
and surface properties, and writes its own heating rates into ``qheating_rates[lev]``; a nested
patch is interpolated from its parent instead. The RhoTheta source applies them at every level. There is no coarse-fine treatment of the radiative fluxes and none is needed in the
usual sense -- radiation is a source term, not a conserved flux that is refluxed -- but two
consequences follow and are worth stating plainly:

- **A lateral seam.** Across the edge of a patch, the coarse and the fine solution of the same
  physical column differ slightly, because they are computed on different grids. For a smooth
  broadband two-stream model the difference is small, but nothing smooths it. Under
  ``erf.coupling_type = TwoWay`` (the default) coarse cells underneath a patch have their state
  replaced by the fine solution at the end of each step (``AverageDown``), so the discrepancy
  does not accumulate there; under ``OneWay`` there is no such replacement and it does.
- **No feedback upward.** The fine level's own structure does not influence the coarse level's
  radiation.

A subcycled fine level calls radiation once per level step, so it runs ``nsubsteps[lev]`` times
as often as its parent -- twice as often for a refinement ratio of two. This matches the RRTMGP
path and is physically correct, since the heating is recomputed from the current old state each
time; there is no call-interval input to reduce it.

The surface energy balance runs on every level. Each level carries its own force-restore
surface state, evolves it from the fluxes its own sweep computes, and checkpoints it, and the
diagnostic SEB residual is reported per level. Because the prognostic surface temperature *is*
the longwave boundary condition, the levels must not be allowed to hold different temperatures
for one physical surface, so ERF keeps them consistent in three places:

- **A new level starts from its parent.** ``t_sfc`` and ``q_sfc`` (and ``t_deep`` and
  ``q_deep`` when the balance carries them per column) are interpolated from the
  coarse level when a level is created, so a fine level begins from the surface its parent has
  already reached rather than from ``erf.rad_t_sfc``. Where the parent column or one of its
  eight neighbors is a water column of the land mask, no slope is used, and a fine land column
  over a coarse water column takes the mean of the neighboring coarse land columns.
- **Fine levels are averaged down.** After the finer levels advance, their surface state is
  averaged onto the coarse level, exactly as the atmospheric state is. Where either level has
  a water column of the land mask, the mean is over the fine land columns, and a coarse water
  column keeps its values (:ref:`Inputs <sec:Inputs>`, the land mask in the balance). This runs under
  ``erf.coupling_type = TwoWay``; with ``OneWay`` the levels are left to evolve independently,
  which is what that option asks for everywhere else as well.
  A level whose balance does not run is skipped (see `Nests on the ground`_ below for the
  levels that do not sweep but still run it): averaging its copy down would overwrite the
  coarse surface underneath the patch with the value it was created with.
- **A regrid keeps what the surface had reached.** Rebuilding a level reallocates its surface
  fields, so the pre-regrid values are copied back onto the new grids, with cells the new grids
  added filled from the parent.

.. _Nests on the ground:

**Nests on the ground.** A level whose boxes do not span the domain in :math:`z` does not sweep:
its heating rates are interpolated from its parent. When every box of the level starts on the
ground, its ground balance still runs, provided the balance is prognostic
(``erf.radiation.seb_prognostic_enable``), ``erf.ibseb.two_stream_buildings`` is off (it covers
every level), the level has no land-surface model, and its parent runs the balance too. Before the level's balance step, ERF interpolates
three downwelling fluxes at the parent's ground onto the level: the direct beam :math:`B`, the
diffuse shortwave :math:`D` and the longwave :math:`L_\downarrow` [W/m\ :sup:`2`]. They are the
parent's fluxes of this step (under subcycling, of the parent step that contains it). The level
then forms its own net fluxes with its own surface:

.. math::

   \text{SW}_\text{net} = (1-\alpha_\text{dir})\,B + (1-\alpha_\text{dif})\,D, \qquad
   \text{LW}_\text{net} = L_\downarrow - \left[\varepsilon \sigma T_s^4 + (1-\varepsilon)\,L_\downarrow\right],

with :math:`\alpha_\text{dir}` and :math:`\alpha_\text{dif}` the level's direct and diffuse
albedos, :math:`\varepsilon` its longwave emissivity, :math:`\sigma` the Stefan-Boltzmann constant
and :math:`T_s` its skin temperature at the start of the step. These are the expressions the sweep
uses at its lower boundary, so on a column whose albedo, emissivity and skin match the parent's,
the level gets the parent's net fluxes. Where they differ (a finer albedo map, or a skin that has
moved away from the parent's), the net fluxes follow the level's own surface. The downwelling
does not respond to the level's surface: a brighter or warmer patch does not change the sky above
it. In the sweep, light the ground reflects and the air scatters back down adds to the diffuse
light at the ground, so the diffuse light depends on the ground's albedo. The level takes the
diffuse light its parent's surface produced. Where the level's albedo exceeds the parent's by
:math:`\Delta\alpha`, its absorbed shortwave is low by about
:math:`(1-\alpha)\,\bar R\,\Delta\alpha\,(B+D)/(1-\bar R\alpha)`, with :math:`\bar R` the
diffuse reflectance of the air above seen from below. That is under 1 % for
:math:`\Delta\alpha = 0.1` and :math:`\bar R = 0.05` (clear air), and up to about 4 % for
:math:`\Delta\alpha = 0.3` and :math:`\bar R = 0.15` (haze or cloud). These are bounds for a wide
patch: over a patch narrower than the height at which the light scatters, the reflected light
spreads sideways and the effect is smaller. In the longwave the sweep does not scatter, so
:math:`L_\downarrow` does not depend on the skin and the level's net longwave is that of the
model. The heating rates of the level stay its parent's: the lowest air layer does not absorb
the extra longwave a warmer patch emits. The level's skin, soil moisture and surface layer coupling then evolve as on a level that
sweeps, and its state is averaged down. It writes no rows of its own to ``erf.radiation.diag_file``,
whose radiative fluxes are its parent's: its surface fluxes and residual are not reported.
With ``erf.radiation.seb_surface_layer_uses_skin`` the level's surface layer takes the level's
own skin of the previous step, converted to a potential temperature as in the two-way coupling
of the turbulent fluxes with the surface layer (below). The regression test
``TwoStream_PrognosticSEBShallowNestSurfaceLayer`` checks that relation on the nest and on the
parent's uncovered cells. A nest aloft (a box that does not start on the ground),
or one under ``erf.ibseb.two_stream_buildings`` or with a land-surface model, runs no balance and keeps the surface it was built
with.

The surface temperature a fine level sees is therefore its parent's wherever the fine level has
not yet changed it, which is a real limitation: refining does not by itself give the surface
more structure than the coarse grid resolved. What refinement does give is a surface that
responds to the fine level's own radiative fluxes.

Limitations
--------------------------------------

- **Refined runs.** Multiple levels are supported; see `Multiple Levels`_ above for the grid
  requirement, the lateral coarse-fine seam, the absence of feedback from fine to coarse, the
  subcycled call cadence, and how the surface energy balance is kept consistent between levels.
  A run with Noah-MP is refined as well: every level hands its own Noah-MP its forcing, and a
  finer level runs the land model on a land setup file of its own, or else takes its land state
  from level 0; see `Radiative Forcing of a Land-Surface Model`_.
- **Sun and site.** The sun, the site and the surface temperature come from the inputs the
  RRTMGP interface reads (``erf.fixed_solar_zenith_angle``, ``erf.fixed_total_solar_irradiance``,
  ``erf.rad_t_sfc``, ``erf.rad_cons_lat``/``lon``, ``erf.rad_orbital_*``, ``start_datetime``),
  and the position of the sun is the instantaneous value of RRTMGP's ``orbital_cos_zenith``
  over each column, not its average over the radiation interval. Without a fixed zenith angle
  and irradiance the run needs ``start_datetime``, and stops at the first sweep otherwise. The
  surface temperature of the longwave boundary is, in RRTMGP's order, the land-surface model's
  field, else the surface layer's potential temperature converted to absolute temperature, else
  ``erf.rad_t_sfc``; the prognostic surface
  energy balance, when on, supplies its own state ahead of the surface layer on land columns;
  on a water column of the land mask the balance does not run, and the order above holds. The surface
  layer works in potential temperature, so its value is converted to temperature with the
  Exner function evaluated at the physical surface pressure diagnosed from the lowest atmospheric cell
  before it enters the :math:`\sigma T_s^4` emission; with a
  surface layer present, ``erf.rad_t_sfc`` is the initial value of the prognostic surface
  temperature when the surface energy balance evolves one, and unused otherwise.
- **First skin temperature from the initial file.** One value for every column is a poor first
  guess over real terrain: the skin of a mountain and of a valley can differ by tens of kelvin,
  and the restoring term alone brings the skin back over the time :math:`\tau/2\pi`, 3.8 hours
  for a restoring period :math:`\tau` of one day. The longwave emission and the turbulent
  fluxes answer the skin temperature too, so the skin of a running case adjusts sooner than
  that. With
  ``erf.radiation.seb_init_skin_from_file = true`` and the prognostic balance, a land column
  :math:`(i,j)` of a level that read an initial file begins at that file's skin temperature,

  .. math::

     T_s(i,j,t_0) =
     \begin{cases}
       T_{\text{file}}(i,j), & \text{land (mask} \neq 0\text{)} \\
       T_{\text{rad}},      & \text{water (mask} = 0\text{)}
     \end{cases}

  where :math:`T_{\text{file}}` is ``TSK`` of a wrfinput file or ``SKINTEMP`` of a metgrid file,
  an absolute temperature in kelvin, and :math:`T_{\text{rad}}` is ``erf.rad_t_sfc`` at level 0
  and, at a finer level, the value the fill from its parent gave the column. The balance
  does not run on a water column, so its value there is not used, except by a fine land column
  with no coarse land column next to it, which takes the held coarse value as described above.
  A level without a file of its own is filled from its parent as described above, and so starts
  from the parent's file values. So does a finer level that has a file when its ground balance
  does not run (`Nests on the ground`_), or when ``erf.nc_low_file`` is set without
  ``erf.nc_low_file_<lev>``: the level's surface temperature then follows its parent's. In the
  second case a line in the log says so.
  Only the first value changes: the balance, its restoring temperature ``seb_t_deep_default``
  and the surface layer are as before. Unless ``seb_init_t_deep_from_file`` is set, the
  restoring temperature :math:`T_{\text{deep}}` stays one
  value for every column, so a column whose file value differs from it by :math:`\Delta T` feels
  the restoring flux :math:`C_s (2\pi/\tau)\,\Delta T` from the first step, with :math:`C_s` the
  skin heat capacity per area: 1.45 W m\ :sup:`-2` per kelvin for
  :math:`C_s = 2\times10^{4}` J m\ :sup:`-2` K\ :sup:`-1` and :math:`\tau` of one day. A
  column that starts at 270 K with the default :math:`T_{\text{deep}}` of 300 K is pulled back
  by about 44 W m\ :sup:`-2`, over the time :math:`\tau/2\pi` of 3.8 hours or less, so a start far
  from ``seb_t_deep_default`` relaxes toward it and the per-column start is partly lost. Set
  ``seb_t_deep_default`` near the mean of the file's land values; the log line of each level
  prints the largest difference, or set the deep temperature per column from the file as
  described next. A real file can hold land values outside
  the default range of 200 K to 340 K (a hot desert, a polar plateau); the two range inputs
  widen it. Without
  ``erf.radiation.seb_surface_layer_uses_skin`` the surface layer does not read the balance's
  skin, which evolves from the file's value. It keeps its own surface temperature for the
  whole run: on a level that has a sea surface temperature (``erf.nc_low_file``, or ``SST`` in
  the initial file) that is the file's skin temperature on land. The run stops, before the
  first plotfile and checkpoint are written,
  when the file of level 0, or of a finer level that takes its own file's value, lacks the field,
  when the radiation model is not the two-stream one, when a land-surface, urban or surface
  model is on, and when a land
  value is not finite or lies outside ``[seb_prognostic_t_min_k, seb_prognostic_t_max_k]``, the
  range the balance holds :math:`T_s` in. A level made later in the run is filled from its
  parent, whose skin has evolved by then, also when it has a file. A restart takes :math:`T_s`
  from the checkpoint, or ``erf.rad_t_sfc`` when the checkpoint was written without the balance.
- **Deep temperature from the initial file.** The restoring term of the balance,
  :math:`-C_s (2\pi/\tau)(T_s - T_{\text{deep}})`, pulls the skin of every column toward the
  deep temperature :math:`T_{\text{deep}}`, which is the one value ``seb_t_deep_default``
  unless this input is set. Over real terrain one value cannot be near the skin of both a
  mountain and a valley. A wrfinput file carries ``TMN``, the soil temperature at the lower
  boundary of WRF's soil column [K], in every column. With ``erf.radiation.seb_init_t_deep_from_file = true`` and the prognostic
  balance,

  .. math::

     T_{\text{deep}}(i,j,t_0) =
     \begin{cases}
       T_{\text{TMN}}(i,j), & \text{land (mask} \neq 0\text{)} \\
       T_{\text{deep,0}},   & \text{water (mask} = 0\text{)}
     \end{cases}

  where :math:`T_{\text{TMN}}` is the file's ``TMN`` and :math:`T_{\text{deep,0}}` is
  ``seb_t_deep_default`` at level 0 and, at a finer level, the value the fill from its parent
  gave the column. The balance does not run on a water column, so the value there is not used,
  except as described for the skin above.

  **What changes in the balance.** Without the input ERF sets :math:`T_{\text{deep}}` to
  ``seb_t_deep_default`` before every step. With it :math:`T_{\text{deep}}` is part of the
  surface state, like :math:`T_s`: it is not reset, a new level takes it from its parent,
  fine levels are averaged down onto the coarse level under two-way coupling, a regrid keeps
  it, and the checkpoint holds it (see `Multiple Levels`_ for the three rules). Without
  ``seb_deep_prognostic_enable`` it then keeps the file's value for the whole run, apart from
  the averaging down under a finer level. With ``seb_deep_prognostic_enable`` the file's value
  is the first value of the evolving :math:`T_{\text{deep}}` (`Force-Restore Hydrology`_), in
  place of ``seb_t_deep_default``.

  **Levels.** A finer level that read a wrfinput file of its own takes that file's ``TMN`` on
  land. A level without a file is filled from its parent, and so holds the parent's ``TMN``,
  interpolated. So is a level whose ground balance does not run (`Nests on the ground`_), and
  a level made later in the run, also when it has a file. Unlike the skin temperature, ``TMN`` does not
  depend on ``erf.nc_low_file``: ERF reads it from the initial file only.

  **When the run stops.** The reader keeps ``TMN`` only when every column of the level has a
  value between 0 K and 1000 K, water columns included, and reports a field it does not keep.
  The run stops when the file of level 0, or of a finer level that has a file, gave no ``TMN``
  the reader kept (so also with ``erf.init_type`` other than ``WRFInput``), when the radiation
  model is not the two-stream one, when the balance is not prognostic, when a land-surface,
  urban or surface model is on, and when a land value is not finite or lies outside
  ``[seb_prognostic_t_min_k, seb_prognostic_t_max_k]``. The last range is the one the balance
  holds :math:`T_s` in: a skin cannot reach a deep temperature outside it. The file holds
  ``TMN`` and ``TSK`` in single precision, so in a double precision build each bound is taken
  at its single precision value when that lies outside the range: a file value equal to a
  bound is inside it.

  **What the file's value stands for.** With :math:`\tau` of one day the term restores the
  skin toward :math:`T_{\text{deep}}` over a few hours, so a :math:`T_{\text{deep}}` that
  differs from the mean of the skin over the day by :math:`\Delta T` adds the steady flux
  :math:`C_s (2\pi/\tau)\,\Delta T` to the balance, 1.45 W m\ :sup:`-2` per kelvin with the
  defaults. ERF takes ``TMN`` as the file gives it and does not test how near it is to that
  mean. Without ``seb_deep_prognostic_enable`` the difference acts for the whole run. With
  it :math:`T_{\text{deep}}` relaxes toward the skin with the e-folding time :math:`\tau`.
  The skin in turn is held near the value the radiative and turbulent fluxes balance at, so
  the file's value is mostly replaced after a few days. Without that response of the fluxes
  the two temperatures would only exchange heat and keep
  :math:`T_s + 2\pi\,T_{\text{deep}}` (to first order in :math:`\Delta t/\tau` in the
  discrete update).

  **Restart.** The file is not read on a restart. :math:`T_{\text{deep}}` comes from
  ``TwoStream_TDeep`` of the checkpoint, so a restarted run continues bit for bit. A checkpoint
  written without the input has no such file: every column then holds ``seb_t_deep_default``,
  which is what that run used, and a NOTE says so. A fine land column with no coarse land column next to it also holds
  ``seb_t_deep_default``, as described for the skin. The input must stay set on the restart;
  without it ERF again sets :math:`T_{\text{deep}}` to ``seb_t_deep_default`` before every
  step, and a NOTE says that the checkpoint's field is not read. With the input set, a NOTE
  says once that the file is not read on the restart. A checkpoint of a run with
  ``seb_deep_prognostic_enable`` also holds ``TwoStream_QDeep``. Restarted with the input
  and without ``seb_deep_prognostic_enable``, the run reads the deep temperature of that
  checkpoint, which had evolved, and keeps it as it is from then on; two NOTEs say that the
  deep moisture is not read and that the deep temperature no longer evolves.
- **Soil water from the initial file.** The balance holds two water contents per column
  [m\ :sup:`3`/m\ :sup:`3`]: :math:`q_s`, the mean of the top :math:`d_1` =
  ``seb_moisture_layer_depth_m`` of soil, and :math:`q_{\text{deep}}`, which :math:`q_s`
  restores toward. Without this input every column starts at ``seb_q_sfc_default`` and holds
  ``seb_q_deep_default``. A wrfinput file carries ``SMOIS``, the water content of :math:`N`
  soil layers per column, the top one first, and ``DZS``, their thicknesses
  :math:`\Delta z_n` [m]. With ``erf.radiation.seb_init_soil_moisture_from_file = true`` and
  the prognostic balance, a land column starts from the means of the file's profile,

  .. math::

     q_s(i,j,t_0) = \overline{q}(d_1), \qquad q_{\text{deep}}(i,j,t_0) = \overline{q}(d_2),
     \qquad
     \overline{q}(d) = \sum_{n=1}^{N} w_n(d)\,\text{SMOIS}_n(i,j), \qquad
     w_n(d) = \frac{o_n(d)}{\sum_{m=1}^{N} o_m(d)}, \qquad
     o_n(d) = \max\left(0, \min(z_n, d) - z_{n-1}\right),

  where :math:`z_0 = 0` and :math:`z_n = z_{n-1} + \Delta z_n` are the layer bottoms,
  :math:`o_n` is the part of layer :math:`n` inside the top :math:`d` (the parts sum to
  :math:`d` when the layers reach it), and
  :math:`d_2` = ``seb_deep_layer_depth_m`` is the depth of the soil column, which contains
  the top layer. A water column keeps ``seb_q_sfc_default`` and ``seb_q_deep_default`` at
  level 0 and, at a finer level, what the fill from its parent gave it; the balance does not
  run there.

  **Why a thickness-weighted mean.** :math:`\rho_w d\,\overline{q}(d)` is the water the
  file holds in the top :math:`d` of soil [kg m\ :sup:`-2`], so the balance starts with the
  file's amount of water in each of its two depths. The weights are not negative and sum to
  one: a mean lies between the smallest and the largest layer value it reads. A layer below
  :math:`d` has no weight and is not read (to the rounding of the layer bottoms).

  **What changes in the balance.** Without the input ERF sets :math:`q_{\text{deep}}` to
  ``seb_q_deep_default`` before every step (unless ``seb_deep_prognostic_enable`` evolves
  it). With it :math:`q_{\text{deep}}` is part of the surface state, like :math:`q_s`: it is
  not reset, a new level takes it from its parent, fine levels are averaged down onto the
  coarse level under two-way coupling, a regrid keeps it, and the checkpoint holds it (see
  `Multiple Levels`_ for the three rules). Without ``seb_deep_prognostic_enable`` it then
  keeps the file's value for the whole run, apart from the averaging down under a finer
  level, and :math:`q_s` restores toward it. With ``seb_deep_prognostic_enable`` the file's
  value is the first value of the reservoir (`Force-Restore Hydrology`_), in place of
  ``seb_q_deep_default``. ``seb_deep_layer_depth_m`` may be given with either of the two.

  **Levels.** A finer level that read a wrfinput file of its own takes the means of that
  file's ``SMOIS`` on land, with that file's ``DZS``. A level without a file is filled from
  its parent. So is a level whose ground balance does not run (`Nests on the ground`_), and a
  level made later in the run, also when it has a file.

  **When the run stops.** The reader keeps ``SMOIS`` only when every value of the level,
  water columns included, lies between 0 and 1, and reports a field it does not keep. The
  run stops when the file of level 0, or of a finer level that has a file, gave no ``SMOIS``
  or no ``DZS`` the reader kept (so also with ``erf.init_type`` other than ``WRFInput``),
  when the layers of the file together are shallower than :math:`d_2` (the mean would need
  water the file does not hold; a relative shortfall of :math:`10^{-5}`, which
  single-precision thicknesses can leave, is accepted), when the radiation model is not the
  two-stream one, when the balance is not prognostic, when a land-surface, urban or surface
  model is on, and when a land mean is not finite or lies outside
  ``[seb_prognostic_q_min, seb_prognostic_q_max]``, or above ``seb_soil_porosity`` when a
  porosity is set. The message gives the number of such columns for each depth and the
  largest mean above the range. ERF does not clamp a file's value into the range. The
  file's values are single-precision, so a mean within a relative :math:`10^{-6}` of a
  bound counts as on it and the column starts at the bound: a soil the file holds
  saturated at the porosity is usable. A single-precision build allows ten of its own
  rounding units, :math:`1.2 \times 10^{-6}`. The same range applies to :math:`q_s` and
  :math:`q_{\text{deep}}`.

  **What the file's values stand for.** ``SMOIS`` is a volumetric water content that
  belongs with the soil properties of whatever made the file. ERF takes it as the file
  gives it. Two
  consequences follow. The wilting point, field capacity and porosity of ``seb_soil_type``
  may differ from those of the file's soil, so the same water content can stand for a
  different wetness. And a land column where the file holds a value above the porosity
  (some files hold 1 in columns without soil; check the file) stops the run when
  a porosity is set. The porosity is one value for the domain, so with the hydrology
  (``seb_precipitation_source`` or ``seb_deep_prognostic_enable``) set
  ``seb_soil_porosity`` at or above the largest mean the message gives, or run without the
  hydrology. Two inputs still use the defaults: with ``seb_soil_type`` and no
  ``seb_surface_heat_capacity`` given, the heat capacity is evaluated at
  ``seb_q_sfc_default``, not at the file's values, so set that default to a representative
  water content of the land (with ``seb_heat_capacity_from_soil_water`` it follows each
  column's :math:`q_{\text{deep}}` instead, see
  :ref:`heat capacity from the soil water <sec:TwoStreamHeatCapacityFromSoilWater>`); and the start-up checks of ``seb_q_sfc_default`` and
  ``seb_q_deep_default`` against the porosity still apply. See
  :ref:`sec:TwoStreamForceRestoreSpinUp` for how long the file's values last in a run.

  **Restart.** The file is not read on a restart. :math:`q_s` and :math:`q_{\text{deep}}`
  come from the checkpoint (``TwoStream_QSfc`` and ``TwoStream_QDeep``), so a restarted run
  continues bit for bit. A checkpoint written without the input, and without the deep
  reservoir, has no ``TwoStream_QDeep``: every column then holds ``seb_q_deep_default``,
  which is what that run used, and a NOTE says so. The input must stay set on the restart;
  without it ERF again sets :math:`q_{\text{deep}}` to ``seb_q_deep_default`` before every
  step, and a NOTE says that the checkpoint's field is not read.
- **Call cadence.** The sweep runs once every slow step, from the old state, and there is no
  call-frequency input: the two-stream model costs about 1.2 ms per step for seven thousand
  cells (see :ref:`sec:TwoStreamVsRRTMGP`), so unlike RRTMGP (``erf.rad_freq_in_steps``) it is not worth skipping steps.
- **Diagnostics file.** The diagnostics are off by default. Setting
  ``erf.radiation.diag_enable = true`` writes ``radiation_diag.dat``
  (``erf.radiation.diag_file``) in the run directory, with a ``pre_dycore`` and a
  ``post_dycore`` row per step for every level that sweeps. Each of them appends to the one
  file and the last column, ``level``, tells the rows apart. A level interpolated from its
  parent contributes no rows at all -- it runs no sweep, so it has no fluxes of its own to
  report -- so on a refined run the rows present are those of the sweeping levels, not one
  set per level in the hierarchy. The file is appended to rather than truncated, as ERF's other
  data logs are, so a rerun in the same directory extends the previous run's rows.

.. _sec:TwoStreamForceRestoreSpinUp:

Starting the Force-Restore Soil From Data, and Spin-Up
------------------------------------------------------

The force-restore balance carries four fields per land column: the skin temperature
:math:`T_s`, the deep temperature :math:`T_{\text{deep}}`, the top-layer water
:math:`q_s` and the deep water :math:`q_{\text{deep}}`. Each has an input that starts it
from a wrfinput file. This section lists them, gives the time each field takes to adjust,
derived from the equations above, and gives a recipe for a run that starts from data.

.. list-table:: The first value of each field, and how fast the balance changes it
   :header-rows: 1
   :widths: 12 24 22 42

   * - Field
     - Input
     - File variable
     - Adjustment in the run
   * - :math:`T_s`
     - ``seb_init_skin_from_file``
     - ``TSK`` (``SKINTEMP`` of a metgrid file)
     - Restores toward :math:`T_{\text{deep}}` with the e-folding time
       :math:`\tau / 2\pi` of the restoring term alone: 3.8 h for
       ``seb_restore_timescale_s`` = 86400 s. The fluxes damp it too, so this is an upper
       bound
   * - :math:`T_{\text{deep}}`
     - ``seb_init_t_deep_from_file``
     - ``TMN``
     - None without ``seb_deep_prognostic_enable``. With it, relaxes toward :math:`T_s`
       with the e-folding time :math:`\tau`: 1 day
   * - :math:`q_s`
     - ``seb_init_soil_moisture_from_file``
     - ``SMOIS``, ``DZS``
     - Restores toward :math:`q_{\text{deep}}` with the e-folding time :math:`\tau_q`:
       1 day for ``seb_moisture_restore_timescale_s`` = 86400 s
   * - :math:`q_{\text{deep}}`
     - ``seb_init_soil_moisture_from_file``
     - ``SMOIS``, ``DZS``
     - None without ``seb_deep_prognostic_enable``. With it, changes at
       :math:`(P - E)/(\rho_w d_2)`, by drainage above the field capacity and by runoff
       above the porosity; no restoring term below the field capacity

**The top layer forgets its first value.** With a latent heat flux LE and a fixed
:math:`q_{\text{deep}}`, the equation of :math:`q_s` has the solution

.. math::

   q_s(t) = q_{s,\infty} + \left(q_s(t_0) - q_{s,\infty}\right) e^{-(t - t_0)/\tau_q},
   \qquad
   q_{s,\infty} = q_{\text{deep}} - \frac{\tau_q\,\text{LE}}{L_v \rho_w d_1},

for a constant LE (with ``seb_surface_layer_uses_moisture`` LE falls as :math:`q_s`
falls, so the approach is not a single exponential). Here :math:`d_1` is the depth
``seb_moisture_layer_depth_m``, written :math:`d_s` further down this page. The file's top-layer value is 63 % replaced after :math:`\tau_q` and
95 % after :math:`3\tau_q`. What remains is set by :math:`q_{\text{deep}}` and the
evaporation: with the defaults (:math:`\tau_q` = 1 day, :math:`d_1` = 0.1 m) a mean LE of
100 W m\ :sup:`-2` holds :math:`q_s` 0.035 m\ :sup:`3`/m\ :sup:`3` below
:math:`q_{\text{deep}}`. So for a run of more than a day the value that matters most is
:math:`q_{\text{deep}}`, and it should come from data.

**The deep water does not spin up.** With the deep reservoir, a mean LE of
100 W m\ :sup:`-2` (:math:`E` = 3.5 mm per day) lowers :math:`q_{\text{deep}}` by
0.0035 m\ :sup:`3`/m\ :sup:`3` per day for :math:`d_2` = 1 m. Below the field capacity nothing restores it. Above the field
capacity ``seb_drainage_enable`` relaxes it toward the field capacity, and water above the
porosity runs off, so a file mean above the field capacity of ``seb_soil_type`` does not
last. A wrong first value below the field capacity therefore stays for the whole of a run
of days, and no spin-up of that length removes it: the first value has to come from data
that describe the soil before the run.

**Recipe.**

1. Make the wrfinput file from an analysis that carries soil water and soil temperature
   (for example ERA5 or a WRF run, through WPS and ``real.exe``), so that the file holds
   ``TSK``, ``TMN``, ``SMOIS``, ``DZS`` and ``LANDMASK``. ERF reports each field it keeps
   and each it does not at the start (:ref:`subsec:wrfinput-surface-fields`).
2. Set ``erf.radiation.seb_prognostic_enable = true`` and the three inputs
   ``seb_init_skin_from_file``, ``seb_init_t_deep_from_file`` and
   ``seb_init_soil_moisture_from_file``. Leave ``seb_moisture_layer_depth_m`` and
   ``seb_deep_layer_depth_m`` at depths the file's layers reach; the run stops when they do
   not.
3. Read the report lines of the three inputs in the log: each gives the number of land
   columns set and the range of the values. A range that is not that of the region is a
   sign of a file that does not describe the case. With ``seb_soil_type``, set
   ``seb_q_sfc_default`` to a water content inside the reported range of :math:`q_s`: the
   surface heat capacity is evaluated there. If the run stops because a land mean is above
   the porosity, give ``seb_soil_porosity`` at or above the mean the message names, or run
   without the hydrology.
4. Start the run at least :math:`3\,\tau/2\pi` (about half a day with the defaults) before
   the period of interest, so that :math:`T_s` has left the file's instantaneous skin
   value and follows the balance's own fluxes. Starting :math:`3\tau_q` (three days) before
   lets :math:`q_s` reach its balance with :math:`q_{\text{deep}}` and the evaporation as
   well. The atmosphere's own spin-up is a separate matter.
5. Check the spin-up in the 2D plotfile (``seb_t_sfc``, ``seb_q_sfc``, ``seb_t_deep``,
   ``seb_q_deep``): compare the mean over the land columns at the same hour of two
   successive days. The fields are spun up when that difference is small against the
   signal of interest.
6. To reuse a spin-up, restart from its checkpoint: it holds all four fields per column.
   Keep the three inputs set on the restart.

ERF has no case yet that compares a run started this way with observations of soil water
or surface fluxes. The times above follow from the equations of the balance and are not a
measure of accuracy.

.. _sec:TwoStreamVsRRTMGP:

Comparison with RRTMGP
--------------------------------------

The two-stream model is a gray, broadband scheme. RRTMGP is a k-distribution model with gas
optics from lookup tables. The table below lists what each one represents in ERF, and what the
two-stream model leaves out. It describes the models; it is not a measurement of accuracy.
No case in ERF yet compares the fluxes or heating rates of the two models. Two-stream keys are
read under ``erf.radiation.``; RRTMGP keys are written in full.

.. list-table::
   :header-rows: 1
   :widths: 16 28 28 28

   * - Aspect
     - Two-stream
     - RRTMGP
     - Limitation of the two-stream model
   * - Spectral resolution
     - One gray shortwave band and one gray longwave band
     - 224 shortwave and 256 longwave g-points
     - No water-vapor window and no CO\ :sub:`2` band. Absorption does not depend on pressure
       or temperature, and longwave scattering is not included. Longwave cooling-to-space and
       heating-rate profiles are therefore approximate.
   * - Gases
     - Dry air and water vapor only, through user coefficients
       (``tau_sw_coeff_qv`` and ``tau_lw_coeff_qv`` with ``per_layer``; ``sw_kabs_vapor`` and
       ``lw_kabs_vapor`` with ``mass``; ``lw_kabs_vapor`` also with ``per_layer`` when
       ``lw_mass_absorption_enable`` is true)
     - H\ :sub:`2`\ O, CO\ :sub:`2`, O\ :sub:`3`, N\ :sub:`2`\ O, CO, CH\ :sub:`4`,
       O\ :sub:`2`, N\ :sub:`2`
     - No CO\ :sub:`2`, ozone or methane. With ``per_layer`` water vapor has no radiative
       effect unless ``tau_sw_dynamic_enable`` / ``tau_lw_dynamic_enable`` are true and the
       coefficients are set, or (longwave only) ``lw_mass_absorption_enable`` is true. All are
       off or zero by default.
   * - Optical depth
     - ``tau_model = per_layer`` (default) or ``mass``
     - Computed from the gas state
     - With ``per_layer`` the column optical depth grows with the number of vertical cells
       (42 cells with the default longwave value give a column optical depth of 42), so its
       coefficients must be tuned again when the grid changes. ``mass`` removes this dependence
       for the gas and ``qc`` terms (``lw_mass_absorption_enable`` does the same for the
       longwave clear-sky term with ``per_layer``). Three terms are still added per layer in
       both modes: the ``tau_*_coeff_*`` terms, the cloud band ``cloud_tau_per_layer``
       (``tau_profile_type = cloud_layer``), and the constant aerosol profile
       ``aerosol_tau_per_layer``. With any of these, the column optical depth still changes
       when the grid is refined. The mass
       coefficients are flux coefficients (no diffusivity factor), to be tuned rather than
       taken from line data.
   * - Cloud phase
     - Liquid water (``qc``) only, and only through an option that reads it: ``tau_model =
       mass``, ``lw_mass_absorption_enable`` (longwave), the ``tau_*_coeff_qc`` terms with
       dynamic optical depth, or ``cloud_fraction_prog_enable`` (with ``tau_profile_type = cloud_layer`` and
       ``cloud_fraction > 0``). With ``per_layer`` and none of
       these on (the default), ``qc`` has no radiative effect, and clouds are only the
       prescribed height band (``tau_profile_type = cloud_layer``).
     - Liquid, and ice when the moisture model carries cloud ice
     - Ice and mixed-phase clouds are not represented. By default, the model's clouds do not
       follow the resolved cloud water.
   * - Cloud fraction and overlap
     - Clear and cloudy fluxes blended linearly by one domain-wide value, ``cloud_fraction``
       (default 0, so only the clear column is computed; with ``mass`` that column already
       includes the resolved ``qc``, and ``cloud_fraction`` blends in only the prescribed band). The fraction diagnosed from RH and
       ``qc`` (``cloud_fraction_prog_enable``; see `Cloud Fraction Diagnosis`_) does not
       change this blend; it only scales the cloud-band optical depth in the cloudy column.
     - Cloud fraction 1 where :math:`q_c + q_i > 0`, else 0, by default; with this fraction
       ``erf.rad_do_subcol_sampling`` has no effect (#5212). Where SHOC is the PBL scheme,
       SHOC's fractional cloud cover instead (``erf.rad_cloud_fraction``), sampled by McICA
       with maximum-random overlap.
     - In the two-stream model, the overlap of cloud layers is not represented, and the blend
       weight does not vary in space. With ``cloud_fraction = 0``, setting
       ``cloud_fraction_prog_enable = true`` gives clear-sky fluxes only. RRTMGP represents
       partial cloud cover and overlap only with SHOC's cloud fraction.
   * - Cloud optics
     - Cloud band, both modes and both bands: ``cloud_tau_per_layer``, with
       ``cloud_single_scattering_albedo`` and ``cloud_asymmetry_factor`` in the shortwave.
       ``mass`` only: ``qc`` with ``sw_kext_cloud``, ``sw_cloud_omega`` and ``sw_cloud_g`` in the
       shortwave, and ``lw_kabs_cloud`` in the longwave, which gives the Stephens (1978)
       emissivity :math:`1 - e^{-0.158\,\text{LWP}}` (also with ``lw_mass_absorption_enable``)
     - Cloud-optics lookup tables
     - The result depends on the chosen cloud parameters and mode. The ``sw_*`` cloud keys have
       no effect with ``per_layer``; the ``lw_kabs_*`` keys act with ``mass`` or with
       ``lw_mass_absorption_enable``.
   * - Aerosol
     - Prescribed aerosol optical depth (``aerosol_enable``, default false)
     - Not supported (``erf.rad_do_aerosol = true`` stops the run)
     - --
   * - Surface coupling
     - Direct and diffuse broadband albedo, and emissivity
     - Direct and diffuse albedo in the visible and near-infrared bands, and surface emissivity
       (from the land-surface model or surface layer when present, else 0.98)
     - The two-stream model forces Noah-MP with broadband fluxes. For SLM, it partitions
       direct and diffuse shortwave into approximate visible and near-infrared components
       (see `Radiative Forcing of a Land-Surface Model`_).
   * - Top of the domain
     - Taken as the top of the atmosphere: no downward longwave, full solar beam
     - Same: no layer is added above the domain top
     - Shared by both models. Nothing is emitted, absorbed or scattered above the top. With
       ``mass`` and the default coefficients, a gray-column estimate gives a downward longwave
       flux at the surface about 11% too small for a 2 km top (28% for 1 km), and a surface
       direct beam about 9% too large for a 2 km top with the sun overhead. With
       ``per_layer`` the column is usually opaque, so the longwave effect is small.
   * - Solar geometry
     - Instantaneous :math:`\cos\theta_z` at each step
     - :math:`\cos\theta_z` averaged over ``erf.rad_freq_in_steps`` steps (one step by
       default)
     - Small difference that grows with ``erf.rad_freq_in_steps``; both use the same orbital
       code.
   * - Cost
     - One column sweep per step (the ``post_dycore`` call reuses the ``pre_dycore`` sweep);
       about 1.2 ms per step for 7,056 cells
     - About 350 to 360 times the two-stream cost per step on one CPU core; called every
       ``erf.rad_freq_in_steps`` steps
     - --

The cost row comes from ``Exec/CanonicalTests/Radiation/TwoStream_vs_RRTMGP_Timing``
(one CPU core, the same grid, sounding and moisture model for both; measured in November 2026;
cost scales linearly with cell count from 7,056 to 56,448 cells for both). RRTMGP is designed for GPUs, so the ratio on a GPU
is expected to differ. The top-of-domain numbers come from a standalone gray-column calculation
with a standard atmosphere, not from an ERF run. The two-stream checks in
``Exec/CanonicalTests/Radiation/TwoStream_Benchmark_Suite`` compare against closed-form
solutions (clear-sky shortwave, isothermal longwave) and qualitative checks (cloud layers,
time stepping), not against RRTMGP.

Surface Energy Balance
--------------------------------------

The net surface shortwave and longwave fluxes come from the land-surface model when it exposes
them (Noah-MP's absorbed shortwave ``sav + sag`` and, with the sign flipped to absorbed, its net
longwave ``fira``); otherwise, with ``erf.radiation.seb_use_radiation_fluxes = true``, from the
two-stream sweep's own surface fluxes in every column; otherwise from the scalar
``seb_sw_flux_default`` and ``seb_lw_flux_default``.

The sensible heat flux :math:`H` and latent heat flux :math:`\text{LE}` come, in order of
precedence, from a land-surface model field of that name (``hfx``, ``lh``; no land model exposes
one today); otherwise, with ``erf.radiation.seb_turbulent_flux_source = surface_layer`` (the
default), from the fluxes the ``zlo`` surface layer applies to the air,

.. math::

   H = c_p \, \overline{\rho w'\theta'}\big|_{\text{sfc}}, \qquad
   \text{LE} = L_v \, \overline{\rho w' q_v'}\big|_{\text{sfc}},

positive away from the surface -- the same conversion as the ``sensible_heat_flux`` and
``latent_heat_flux`` 2D outputs, so the ground loses exactly what those report the air gaining;
otherwise from the scalar ``seb_hfx_default`` and ``seb_lh_default``. The surface layer is the
source wherever its flux field exists, that is with any diffusion or turbulence closure; the
defaults apply with ``seb_turbulent_flux_source = defaults``, without a ``zlo`` surface layer, on EB
terrain (where the surface layer's flux goes to the embedded boundary instead), without diffusion
or a closure, and for :math:`\text{LE}` without a moisture model. An adiabatic surface layer
(``erf.most.surf_temp_flux = 0``) has the field and a zero flux, so :math:`H = 0` there rather than
``seb_hfx_default``; ERF warns at start-up when a nonzero default is replaced this way. With
``erf.use_rotate_surface_flux`` the surface layer splits its flux over the three faces of the lowest
cell, and the balance, like the 2D outputs, removes only the vertical-face part, :math:`\cos`
of the slope times :math:`H` and :math:`\text{LE}`; ERF warns at start-up. The fluxes the balance used are written as the ``seb_hfx`` and ``seb_lh`` 2D
plotfile variables.

By default the surface layer computes these fluxes from its own surface temperature and moisture
(``erf.most.surf_temp`` and the like), so the coupling runs one way: the balance loses what the
surface layer puts into the air, but the flux does not respond to :math:`T_s`. With
``erf.radiation.seb_surface_layer_uses_skin = true`` it runs both ways. Before it computes its
fluxes each step, the surface layer sets its land surface temperature to the skin the balance
reached at the end of the previous step, as a potential temperature,

.. math::

   \theta_s = T_s \left( \frac{p_0}{p_{\text{sfc}}} \right)^{R_d/c_p},

with the surface pressure :math:`p_{\text{sfc}}` diagnosed from the lowest cell (the conversion
coupled sea-surface temperatures use). A warmer skin then gives a larger :math:`H`, which the
balance removes. The surface moisture stays the surface layer's own unless
``erf.radiation.seb_surface_layer_uses_moisture`` is also set (below). The option needs the prognostic balance,
``seb_turbulent_flux_source = surface_layer``, a ``zlo`` surface layer in surface-temperature mode
(``erf.most.surf_temp`` given, no ``erf.most.surf_heating_rate``), no EB terrain, no
``erf.use_rotate_surface_flux``, and no land-surface or surface model; ERF stops at start-up
otherwise. On a level that takes its
radiation from its parent and runs no balance (`Nests on the ground`_ lists which do), no skin
evolves, and the surface layer keeps its own temperature there. On a nest on the ground the
surface layer reads the nest's own skin.

**Soil moisture.** With the prognostic balance, :math:`q_s` is the volumetric water content
[m\ :sup:`3`/m\ :sup:`3`] of the top ``seb_moisture_layer_depth_m`` :math:`d_s` of soil: the latent
heat flux drains it, and it restores to ``seb_q_deep_default`` (or, with
``seb_init_soil_moisture_from_file``, to the column's own :math:`q_\text{deep}` from the
initial file) over ``seb_moisture_restore_timescale_s`` :math:`\tau_q`,

.. math::

   \frac{dq_s}{dt} = -\frac{\text{LE}}{L_v \rho_w d_s} - \frac{q_s - q_\text{deep}}{\tau_q}.

With ``erf.radiation.seb_surface_layer_uses_moisture = true`` (which needs the skin coupling) the
surface layer takes its land surface mixing ratio from that soil water,

.. math::

   q_\text{surf} = \beta\, q_\text{sat}(T_s, p_\text{sfc}) + (1 - \beta)\, q_\text{air},

with :math:`q_\text{air}` the mixing ratio at its reference height, so its moisture flux is
:math:`\beta` times the potential one and the soil loses the water the air gains. Without a
soil type :math:`\beta` is the soil-water factor

.. math::

   \beta_\text{soil} = \min\left(1, \max\left(0,
       \frac{q_s - \theta_\text{wilt}}{\theta_\text{fc} - \theta_\text{wilt}}\right)\right),

with the wilting point and field capacity ``seb_soil_moisture_wilt`` and ``seb_soil_moisture_fc``.
``erf.radiation.seb_soil_type`` takes both from Noah-MP's soil table for that category (WLTSMC
and REFSMC of the STAS dataset; ``Source/LandSurfaceModel/ForceRestore/ERF_NoahMPSoilTable.H`` copies the
table and a CTest checks the copy against ``Submodules/Noah-MP/parameters/NoahmpTable.TBL``).

With a soil type, the surface mixing ratio comes instead from two source fluxes, each through
a resistance in series with the aerodynamic one. That one is the resistance of the surface
layer's own moisture flux (its surface-temperature kernel),
:math:`r_a = [\ln(z_\text{ref}/z_0) - \psi_h]/(\kappa u_*)`, with Jimenez's
:math:`\psi_h`. The kernel holds the bracket at or above half of :math:`\ln(z_\text{ref}/z_0)`,
itself held between 1/2 and 1, and so does this one. The mixing ratio is

.. math::

   q_\text{surf} = q_\text{air} + r_a \left[ f_\text{veg} \frac{q_\text{sat} - q_\text{air}}{r_a + r_c}
     + (1 - f_\text{veg}) \frac{\text{RH}_g\, q_\text{sat} - q_\text{air}}{r_a + r_\text{soil}} \right],

so that the surface layer's flux :math:`(q_\text{surf} - q_\text{air})/r_a` is the sum of the
canopy's and the bare soil's.

The stability :math:`z_\text{ref}/L` sets :math:`r_a` and :math:`u_*`, and it depends in turn on
:math:`q_\text{surf}`, through the virtual potential temperature of the surface. The two are solved
together (``ERF_SkinMoistureFlux.H``): the root :math:`\zeta = z_\text{ref}/L` of the kernel's own
equation,

.. math::

   \zeta = \text{Ri}_b\big(q_\text{surf}(\zeta)\big)\,
     \frac{[\ln(z_\text{ref}/z_0) - \psi_m(\zeta)]^2}{\ln(z_\text{ref}/z_0) - \psi_h(\zeta)},

is searched from that of the last step (:math:`L` = 1000 m before the first flux), and the kernel
starts from it. With the :math:`r_a` of the last step instead, the flux over moist ground cooler
than dry air alternates from step to step in light wind, between a stable layer that takes up
almost no vapor and a windier one that takes up many times what the sources give (#5755).
Two cases differ. In calm, very stable air the search stops at :math:`\zeta` = 100, where the
flux nearly vanishes. With ``ball_berry`` and ``seb_soil_under_canopy`` the canopy air can have
several solutions, and rarely no :math:`\zeta` balances; the flux then does not alternate but lies between
those of two solutions, and ``seb_canopy_resistance`` and ``seb_ground_evaporation_share`` are
those of this mixture.

:math:`f_\text{veg} = 0` without a vegetation type, so bare soil and
a vegetation type with ``seb_vegetation_fraction = 0`` give the same :math:`q_\text{surf}`. With
:math:`\text{RH}_g = 1` it is :math:`\beta q_\text{sat} + (1 - \beta) q_\text{air}` with
:math:`\beta = f_\text{veg} r_a/(r_a + r_c) + (1 - f_\text{veg}) r_a/(r_a + r_\text{soil})`. With
``erf.radiation.seb_vegetation_type`` (a Noah-MP MODIS land-use category,
``ERF_NoahMPVegetationTable.H``), the vegetated fraction ``seb_vegetation_fraction``
:math:`f_\text{veg}` transpires, by default (``seb_stomatal_resistance = jarvis``; for
``ball_berry`` see :ref:`below <sec:TwoStreamBallBerry>`), through Noah's
big-leaf Jarvis canopy resistance (Chen et al. 1996) on the parameters and floors of Noah-MP's
canopy-resistance option 2, with the category's leaf area index (``seb_leaf_area_index``; by
default the table's monthly values interpolated to ``start_datetime`` as Noah-MP does, with the
day of the year counted from 0 at 00:00 on 1 January and shifted half a year when
``erf.rad_cons_lat`` < 0; with ``seb_leaf_area_index_follows_date``, see
:ref:`below <sec:TwoStreamLeafAreaDate>`, at the model date of each step):

.. math::

   r_c = \frac{R_{s,\min}}{\text{LAI}\, F_{sw} F_T F_\text{vpd} \beta_\text{soil}}, \quad
   F_{sw} = \frac{f + R_{s,\min}/R_{s,\max}}{1 + f}, \quad f = \frac{1.1\, SW_\downarrow}{R_{gl}\,\text{LAI}},

   F_T = 1 - 0.0016\, (T_\text{opt} - T_s)^2, \quad
   F_\text{vpd} = \frac{1}{1 + h_s \max(0, q_\text{sat} - q_\text{air})},

with :math:`SW_\downarrow` the net shortwave the balance holds divided by
:math:`1 - \alpha` (the sweep's with ``seb_use_radiation_fluxes``; with ``seb_albedo_sun_angle``
the beam and the diffuse light each with its own albedo). The surface layer forms
:math:`r_c` before the step's sweep, so :math:`SW_\downarrow` is that of the previous step. The
checkpoint holds it (``TwoStream_SWDown``), so a restarted run continues bit for bit. A
checkpoint without it gives the net shortwave ``seb_sw_flux_default`` and the albedo of the
start of a run (``surface_albedo_sw``, or the map with ``seb_albedo_from_file``) until the
first radiation step of each level, and a NOTE says so. :math:`r_c` is capped at
:math:`10^6` s/m after the vapor-deficit factor. Noah-MP applies the same factors per sunlit
and shaded leaf, with absorbed PAR, the canopy temperature and canopy-air humidity and a
root-zone soil-water factor, so the two agree in form, not in every detail. The bare soil (the whole surface without a vegetation type)
evaporates through Noah-MP's soil resistance (ground-evaporation option 1, Sakaguchi and Zeng),
which grows as the top soil dries: :math:`r_\text{soil} = d_\text{dry}/D` with
:math:`d_\text{dry} = d_s (e^{(1 - q_s/\theta_\text{sat})^5} - 1)/(e - 1)` and
:math:`D = 2.2\times10^{-5}\, \theta_\text{sat}^2 (1 - \theta_\text{wilt}/\theta_\text{sat})^{2 + 3/b}`.
It evaporates from the air in its pores, at Noah-MP's relative humidity

.. math::

   \text{RH}_g = \exp\left(\frac{\psi g}{R_v T_s}\right), \quad
   \psi = -\psi_\text{sat} \left(\frac{\max(0.01, q_s)}{\theta_\text{sat}}\right)^{-b},

with the soil's saturated matric potential :math:`\psi_\text{sat}` (SATPSI) and Noah-MP's
:math:`g` and :math:`R_v`. :math:`\text{RH}_g` is near 1 in moist soil and near 0 at the wilting
point (about 0.005 for silty clay loam at 325 K), so bare soil there hardly evaporates and,
when :math:`\text{RH}_g q_\text{sat} < q_\text{air}`, takes up vapor (LE < 0), as in Noah-MP.

.. _sec:TwoStreamBallBerry:

**Ball-Berry stomata** (``seb_stomatal_resistance = ball_berry``). In place of the Jarvis
factors, the conductance follows photosynthesis and the humidity at the leaf. The leaf model is
that of Noah-MP's canopy-resistance option 1, its default (``ResistanceCanopyStomataBallBerryMod``
of the Noah-MP source; He et al. 2023, NCAR/TN-575+STR), for C3 plants:

.. math::

   \frac{1}{r_s} = m \frac{A\, p\, h}{c_s} + b, \qquad
   r_c = \frac{r_b + r_s F}{\text{LAI}}, \qquad F = \frac{10^6 p}{R\, T_\text{air}},

with :math:`r_s` in m\ :sup:`2` s/µmol (:math:`F` converts it to s/m),
:math:`A` the photosynthesis [µmol m\ :sup:`-2` s\ :sup:`-1`], :math:`p` the surface pressure,
:math:`c_s` the CO\ :sub:`2` pressure at the leaf surface, :math:`h` the relative humidity in the
leaf's boundary layer, :math:`m` and :math:`b` the category's MP and BP, and :math:`r_b` the
leaf's boundary-layer resistance. :math:`A` is the least of a light-limited, a Rubisco-limited
and an export-limited rate:

.. math::

   A = \min\left( \frac{(c_i - \Gamma) J}{c_i + 2 \Gamma},\;
                  \frac{(c_i - \Gamma) V}{c_i + K_c (1 + o/K_o)},\; \frac{V}{2} \right), \quad
   J = 4.6\, \alpha\, \text{PAR}, \quad
   \Gamma = \frac{0.21\, o K_c}{2 K_o}, \quad
   V = V_{25} \frac{N}{N_{\max}} \beta_\text{soil} \frac{2.4^{(T_s - 25)/10}}{f(T_s)},

with :math:`c_i` the CO\ :sub:`2` pressure inside the leaf (0 is the floor of
:math:`c_i - \Gamma`), :math:`o` the O\ :sub:`2` pressure, :math:`K_c` and :math:`K_o` the
Michaelis-Menten constants (KC25 and KO25, times 2.1 and 1.2 for every 10 °C above 25 °C),
:math:`\alpha` the quantum efficiency (QE25), :math:`V_{25}` the category's VCMX25,
:math:`N/N_{\max}` = 1/1.5 the foliage nitrogen of Noah-MP's driver over FOLNMX, and
:math:`f = 1 + \exp[(-2.2\times10^5 + 710\, T_K)/(8.314\, T_K)]` the inhibition of a hot leaf at
:math:`T_K` kelvin. :math:`A = 0` at or below the category's TMIN. As in Noah-MP,
:math:`c_i` starts at 0.7 of the air's CO\ :sub:`2` and takes three iterations, and the vapor
pressure at the leaf is at least a quarter of saturation. Without light :math:`r_s = 1/b`. The
constants are those of ``NoahmpTable.TBL``.

The balance has one leaf, by default no canopy air, and no canopy radiation, so three inputs
differ from Noah-MP's. The light is the leaves' mean, :math:`\text{PAR} = 0.55\, SW_\downarrow / \max(1,
\text{LAI})`, where Noah-MP solves a sunlit and a shaded leaf with the light the canopy
absorbs. One mean leaf transpires more than the two at intermediate light, when sunlit leaves are
saturated and shaded ones are not, and about as much in strong light. The humidity is that of the
air at the surface layer's reference height, where Noah-MP takes the canopy air's (as the balance
does with :ref:`soil under the canopy <sec:TwoStreamSoilUnderCanopy>`).
:math:`r_b` is 30 s/m, where Noah-MP forms it from the canopy's wind within 5-50 s/m. The
surface layer forms :math:`r_c`, since it has the humidity and pressure, and the 2D output
``seb_canopy_resistance`` gives the result, humidity included (``seb_canopy_hs`` is 0).

*Limitation:* for needleleaf forests (categories 1 and 3, MP = 6) in dry air, :math:`h` near
0.25-0.33, the three iterations alternate instead of converging, in Noah-MP's routine as well, and
:math:`r_s` can change severalfold for a small change of :math:`h`. The skin temperature and
:math:`r_c` are coupled with a lag of one step. In a single-column estimate they then oscillate,
by up to 1.7 K a step, with the default heat capacity of 2.0e4 J/m\ :sup:`2`/K and steps of
30-60 s, and not with a soil's 1.2e5 J/m\ :sup:`2`/K. For these two categories take the heat
capacity from the soil (``seb_soil_type`` without ``seb_surface_heat_capacity``) or a step of
10 s or less.

*Limitation:* :math:`q_s` is a single top layer. The canopy's soil-water factor and all of LE,
transpiration included, act on it, where Noah-MP draws transpiration from the root zone
(BTRAN). Over a few hours this hardly matters: at LE = 350 W/m\ :sup:`2` and
:math:`d_s` = 0.1 m the layer loses about 0.005 m\ :sup:`3`/m\ :sup:`3` per hour. Over several
days, though, the canopy shuts down as the top layer dries, even over a wet root zone.
:math:`q_s` also restores toward ``seb_q_deep_default``, which defaults to 0; ERF prints a
NOTE at start-up when it is below the wilting point. With
``seb_init_soil_moisture_from_file`` a land column restores toward its own
:math:`q_{\text{deep}}` from the file and the NOTE is not printed.

.. _sec:TwoStreamSoilUnderCanopy:

**Soil under the canopy** (``seb_soil_under_canopy``). By default the vegetated fraction
transpires and the soil under its leaves does not evaporate. With this input it does, and the
leaves and the soil under them share the air inside the canopy, after Noah-MP
(``SurfaceEnergyFluxVegetatedMod``; He et al. 2023, NCAR/TN-575+STR). The mixing ratio
:math:`q_c` of that air is where the vapor it takes in balances the vapor it gives to the air
above:

.. math::

   \frac{q_c - q_\text{air}}{r_a} = \frac{q_\text{sat} - q_c}{r_c(q_c)}
     + \frac{\text{RH}_g\, q_\text{sat} - q_c}{r_u + r_\text{soil}},

and the surface mixing ratio is

.. math::

   q_\text{surf} = q_\text{air} + f_\text{veg} (q_c - q_\text{air})
     + (1 - f_\text{veg})\, r_a \frac{\text{RH}_g\, q_\text{sat} - q_\text{air}}{r_a + r_\text{soil}}.

Without the soil's term, and with :math:`r_c` at a given humidity, this is the two-source form
above. The stomata, Jarvis or Ball-Berry, take the humidity of the canopy air, so :math:`r_c`
and :math:`q_c` are solved together. The solution lies between the least and the largest of the
three mixing ratios. With Jarvis stomata the solution is unique. Ball-Berry stomata open in moister air, so more
than one :math:`q_c` can balance: a few columns in 10\ :sup:`4` of random sweeps, whose latent heat
differs by a factor of 2-3 between the solutions. The search therefore starts from the canopy air
of the last step, taken from the last :math:`q_\text{surf}`, which the checkpoint holds. A column
then usually keeps its solution from step to step. It can go to another, and its latent heat then
changes in one step, when its own solution ceases to exist or comes close to the unstable one
between two solutions, when the aerodynamic resistance changes much in one step (more easily at a
small vegetated fraction), and when a regrid makes its level again, since
:math:`q_\text{surf}` then starts from its initial value.

Noah-MP forms :math:`q_c` with the saturated value :math:`q_\text{sat}` at the soil and applies :math:`\text{RH}_g` to the soil's flux alone, so
that its fluxes balance only for :math:`\text{RH}_g = 1`, and it forms the stomatal resistance
once per step, at the canopy air it already holds. :math:`r_\text{soil}` and :math:`\text{RH}_g`
are those of the bare soil. :math:`r_u` is the aerodynamic resistance between the soil and the
canopy air, Noah-MP's (``ResistanceLeafToGroundMod``) for neutral air:

.. math::

   r_u = \frac{h\, e^{a}}{a\, \kappa u_* (h - d)}
         \left[ e^{-a z_{0g}/h} - e^{-a (z_{0c} + d)/h} \right], \quad
   a = \sqrt{c_w \min(6, \text{LAI} + \text{SAI})\, h}, \quad d = 0.65\, h,

with :math:`h` the canopy height (HVT), :math:`c_w` the wind absorption parameter (CWPVT),
:math:`z_{0c}` the vegetation's roughness length (Z0MVT), :math:`z_{0g}` = 0.002 m the soil's
(Z0SOIL), and SAI the stem area index (``seb_stem_area_index``; by default the category's
monthly values, at the date of the leaf area index). :math:`u_*` is the surface layer's
friction velocity over the column, solved with the mixing ratio. :math:`r_u` grows fast with the height and density of the
canopy: at :math:`u_*` = 0.3 m/s and the table's July leaf and stem area it is about 500 s/m for
grassland and 6000 to 21000 s/m for broadleaf forests and woody savanna, whose soil then adds
little in summer. Their leaves still take the humidity of the canopy air, not that of the reference
height. In dry air it is much the moister over a dense canopy, so the stomata open and the input
can raise the transpiration itself. Where a category map gives the columns their own canopy, the leaf and stem area
stay one value, on which :math:`r_u` depends exponentially. The 2D output ``seb_ground_evaporation_share`` gives the part
of the flux that comes from the soil, bare or under the canopy.

The balance has one skin temperature, where Noah-MP has a leaf, an under-canopy ground and a
bare-ground temperature. The leaves and the soil then give the canopy air no heat to separate
them, so :math:`r_u` has no stability correction (Noah-MP's lowers it over ground warmer than the
canopy air and raises it over cooler ground: in an offline estimate with 20-50 W/m\ :sup:`2` from
the ground, by up to about 5 % for grass at :math:`u_*` = 0.3 m/s, and by a factor of 1.4 or more at
0.1 m/s and under forests), and the soil under the canopy evaporates at the
skin temperature. The sensible heat keeps the surface layer's form. Snow under the canopy and
water on the leaves, which Noah-MP's resistances and fluxes include, are not part of this.

Over the warm grass in dry air of the case ``TwoStream_NoahMP_vs_ForceRestore`` (3.8 h), Noah-MP
with Ball-Berry stomata evaporates 166.5 W/m\ :sup:`2`, 103 of it from the soil under the canopy.
The balance with Ball-Berry stomata gives 82 W/m\ :sup:`2` without the input and 154 with it. With
Jarvis stomata it gives 396 without and 428 with it, against 378 for Noah-MP with Jarvis stomata,
so there the default is closer.

.. _sec:TwoStreamCanopyWater:

**Water on the leaves** (``seb_canopy_interception``). By default the rain reaches the soil
at once, and a downward vapor flux (dew) passes the stomata and wets the soil. With this
input the leaves hold water, after the interception reservoir of Noilhan and Planton (1989,
Sec. 5 and 6). The water :math:`W_r` on the leaves, per unit of ground, follows their Eq. 23,

.. math::

   \frac{\partial W_r}{\partial t} = f_\text{veg} P - E_r - R_r, \qquad
   0 \le W_r \le W_{r\max} = c_w\, f_\text{veg}\, \text{LAI},

with :math:`P` the precipitation at the top of the vegetation (all of the microphysics'
surface precipitation, taken as rain, as the soil takes it without ``seb_snow_enable``), :math:`E_r` the vapor flux of the water
on the leaves (positive upward, negative for dew), :math:`R_r` the drip of the water above
:math:`W_{r\max}`, and :math:`c_w` = 0.2 kg/m\ :sup:`2` per unit of leaf area (their Eq. 24;
``seb_canopy_water_capacity_kg_m2``). A fraction

.. math::

   \delta = \left( \frac{W_r}{W_{r\max}} \right)^{2/3}

of the leaves is under a film of water (their Eq. 32, after Deardorff 1978). With an upward
flux that part evaporates at the potential rate and the rest transpires through the stomatal
resistance :math:`r_c`, Jarvis or Ball-Berry (their Eqs. 29-31):

.. math::

   E_r = \rho\, f_\text{veg}\, \delta\, \frac{q_\text{sat} - q_\text{air}}{r_a}, \qquad
   E_\text{tr} = \rho\, f_\text{veg} (1 - \delta) \frac{q_\text{sat} - q_\text{air}}{r_a + r_c}.

The paper prints these two without the air density :math:`\rho`, which the units need.
With a downward flux (:math:`q_\text{sat} \le q_\text{air}`) the whole vegetated fraction
takes dew at the potential rate and does not transpire (a column whose leaves can hold no
water, with a leaf area index of 0, without a canopy, on water or on a building footprint,
keeps the form without the input):

.. math::

   E_r = \rho\, f_\text{veg} \frac{q_\text{sat} - q_\text{air}}{r_a}, \qquad E_\text{tr} = 0.

The bare soil's flux is unchanged, and the surface mixing ratio the surface layer takes is the
one whose flux through :math:`r_a` is the sum of the three. The soil receives

.. math::

   P_g = (1 - f_\text{veg}) P + R_r

in place of the rain, and the column's water loses :math:`E - E_r` in place of :math:`E`.
So does the surface water; with ``seb_moisture_c1_from_soil`` the surface water loses the
bare soil's evaporation alone, as it does without this input (their Eq. 11). Wet leaves
can evaporate while a dry bare soil beside them takes vapor from the air (their Eq. 27
allows the same). Dew on the leaves therefore no longer wets the soil, and wet
leaves evaporate more than dry ones, because the stomata do not hold that water back.

**The step.** The surface layer forms the fluxes with :math:`\delta` of the water at the
start of the step. Eq. 32 gives :math:`\delta` = 0.01 for leaves at 10\ :sup:`-3` of their
capacity, and over a long step the potential rate on that fraction can be more water than
the leaves hold. The upward :math:`E_r` is therefore held to what they hold,

.. math::

   E_r \le \frac{W_r}{\Delta t},

with :math:`\Delta t` the step of the force-restore update that follows (the level's step),
and the rest of the potential rate is not evaporated, by the leaves or by the soil. Dew is
not limited. The reservoir is then stepped forward (forward Euler), in this order: the rain
on the vegetated fraction and the dew enter; the evaporation leaves, at most the water there
is; the water above :math:`W_{r\max}` drips. The surface layer forms :math:`E_r` at the
stability of the flux it drives, together with the rest of the column's flux, and the
balance takes the latent heat of the step; where the two differ and the leaves hold less
than :math:`E_r \Delta t`, the rest of that vapor is taken from the soil, so the water the
air gains is the water the surface loses. The latent heat in the
energy balance is the whole :math:`L_v E` either way.

The balance takes :math:`E_r` as a share :math:`s` of the vapor flux :math:`E` of the step
plus a remainder, :math:`E_r = s E + \rho\, e`. With :math:`w` the leaves' flux over
:math:`\rho` as the surface layer formed it and :math:`S` the sum of the three,

.. math::

   s = \frac{w S}{S^2 + \epsilon^2}, \qquad e = \frac{w\, \epsilon^2}{S^2 + \epsilon^2},

so that :math:`s S + e = w` for every pair of fluxes (:math:`\epsilon` is 10\ :sup:`-3` of
the sum of the sizes of the leaves' flux and of the rest). The remainder is a relative
10\ :sup:`-6` of the leaves' flux in general. It is all of it where wet leaves evaporate
while dry soil beside them takes up as much vapor, so that the column's flux is zero: the
leaves then still lose their water and the soil gains its dew. Frost is held as liquid
water: the reservoir has no ice.

**What it changes.** With dry leaves, an upward vapor flux and no rain, the answers are
those without the input to the bit (the ``idle`` leg of the CTest ``TwoStream_SEBCanopyWater``).
The answers differ once it rains on vegetation, once the vapor flux turns downward over
vegetation, or with ``seb_canopy_water_initial_kg_m2`` above 0.

**Limits.** The input needs ``seb_vegetation_type`` and
``seb_precipitation_source = microphysics``. It stops at start-up with ``seb_snow_enable``
(the reservoir holds no snow, and the snow layer's sublimation does not know of it) and
with ``seb_soil_under_canopy`` (the canopy air has no leaf boundary-layer resistance for the
wet leaves). The leaves have the skin temperature.

Nothing bounds the potential rate: over a warm skin in dry air the latent heat of wet leaves
can exceed the net radiation (about 910 W/m\ :sup:`2` at step 2 of the ``evap`` leg of the
CTest, against 330 with dry leaves), and the skin then cools toward a wet-bulb balance. The
skin temperature is stepped explicitly, and wet leaves add
:math:`\rho L_v f_\text{veg} \delta\, (dq_\text{sat}/dT) / r_a` to the rate :math:`\lambda`
at which the fluxes answer it, three to four times the value with dry leaves at 299 K and
more over a warmer skin. The update
overshoots for :math:`\Delta t > C_s / \lambda` and is unstable above twice that: with full
leaves at 299 K, :math:`r_a` = 10 s/m and a surface heat capacity of
2 x 10\ :sup:`4` J/m\ :sup:`2`/K the first limit is about 40 s, against 136 s with dry
leaves. At steps of a few seconds the limit is far away.

:math:`W_{r\max}` follows the leaf area
index, also where it follows the date; water above a capacity that has become smaller
drips in the next step. A building footprint and a water column hold no water: what
``seb_canopy_water_initial_kg_m2`` gave them is dropped at the first step, and counted in
no total, as is water a new fine level interpolates onto them. The surface layer keeps the
form without the input in those columns. On a level that runs no ground balance (a nest that does not start at the ground,
or ``erf.ibseb.two_stream_buildings``) the reservoir does not change.

**Restart and levels.** :math:`W_r` and four running totals (rain on the leaves, dew,
evaporation, drip; kg/m\ :sup:`2`) are checkpointed (``TwoStream_CanopyWater`` and
``TwoStream_CanopyWaterTotals``), so a restarted run continues bit for bit. A checkpoint
written without the input starts the leaves from ``seb_canopy_water_initial_kg_m2``, and a
NOTE says so, naming the first level without the two files (a finer level, when the
checkpoint was written with fewer levels); a checkpoint with the water that is restarted without the input drops it,
and a NOTE says so. A new fine level takes the water from the coarse level, and the coarse
level under a fine one holds the average, as the other surface fields do. The 2D outputs
are ``seb_canopy_water``, ``seb_wet_leaf_fraction`` (the fraction the surface layer last
took, so that of the water one step earlier; -1 in a column without a canopy or leaf area,
on water and on a building footprint) and the four
``seb_canopy_*_total``. With the input ``seb_rain_total`` is the rain above the leaves, and
the water of the column and the leaves together changes by
``seb_rain_total`` :math:`- \sum E \Delta t` less the drainage and the runoff, plus the
deficit.

.. _sec:TwoStreamLeafAreaDate:

**Leaf area index at the model date** (``seb_leaf_area_index_follows_date``). By default the
leaf area index is the table value at ``start_datetime`` and holds for the run. With this input
each level takes, at the start of each of its steps, the table value at ``start_datetime``
plus the level's time, interpolated as Noah-MP does (PhenologyMainMod): with the day of the
year :math:`d` (from 0 at 00:00 on 1 January, in whole seconds) of a year of :math:`n` days,

.. math::

   T = \frac{12\, d}{n}, \quad m_1 = \lfloor T + 0.5 \rfloor, \quad
   w_1 = m_1 + 0.5 - T, \quad
   \text{LAI} = w_1\, \text{LAI}_{m_1} + (1 - w_1)\, \text{LAI}_{m_1 + 1},

with month 0 read as December and month 13 as January, and :math:`d` moved by half a year
when ``erf.rad_cons_lat`` < 0. At the start time it is the start-date value, bit for bit. One
value holds for all columns of a level (``seb_vegetation_type_from_file`` changes the canopy
parameters per column, not the leaf area index). For grassland (category 10) it rises from
0.65 on 1 April to 2.9 by mid-June, about 0.003 a day in early April. The 2D output
``seb_leaf_area_index`` gives the value of the next step. The value is formed again from the
model date after a restart or a regrid, so nothing is added to the checkpoint; a restart with
a different ``start_datetime`` takes the value of the new date. The input needs
``seb_vegetation_type`` and ``start_datetime``, and stops at start-up with
``seb_leaf_area_index`` given.

With the skin coupling and a soil type, the surface layer's land roughness length, unless
``erf.most.z0`` is given, comes from Noah-MP's tables: :math:`f_\text{veg}\, z_{0,\text{veg}} + (1 - f_\text{veg})\, z_{0,\text{soil}}`
with the land-use category's Z0MVT and Noah-MP's bare-soil Z0SOIL (0.002 m), :math:`f_\text{veg} = 0`
without a vegetation type.

Noah-MP itself hands the atmosphere Z0MVT for a vegetated column and Z0SOIL for a bare one.
The balance has a single surface for both parts, so it weights the two by the vegetated
fraction instead. The run's ``job_info`` records the value used as ``erf.most.z0``. Heat and
moisture use the same :math:`z_0` as momentum (the surface layer's kernel has no separate
:math:`z_{0h}`), where Noah-MP's bare-ground exchange takes a smaller thermal roughness
(Chen-Zilitinkevich): a further difference over bare soil.

Categories 13, 15, 16, 17 and 20 (urban, snow and ice, barren, water, barren tundra) have
no vegetation in the table (LAI and SAI 0 in every month) and stop at start-up. Urban and
barren tundra have Z0MVT > 0; their leaf area, not their roughness, decides. Bare land
leaves the vegetation type at 0. With ``seb_vegetation_type_from_file`` a column of these
categories is bare ground over the soil of its own category. Noah-MP treats urban and
snow-and-ice columns with surface physics of its own, which the force-restore balance does
not reproduce.

Over bare soil the roughness matters as much as the moisture: with the surface layer's
default 0.1 m, the surface sheds its heat far more easily than Noah-MP's bare soil does.

With a soil type the surface heat capacity :math:`C_s`, unless given, is that of the layer the
restore period's temperature wave reaches (Deardorff 1978),
:math:`C_s = \tfrac12 \sqrt{\lambda c\, \tau / \pi}`, with the soil's volumetric heat capacity
:math:`c` and Noah-MP's (Johansen) thermal conductivity :math:`\lambda` at ``seb_q_sfc_default``.
``Exec/CanonicalTests/Radiation/TwoStream_NoahMP_vs_ForceRestore`` compares the balance with
Noah-MP on the same grid, atmosphere and land.

.. _sec:TwoStreamHeatCapacityFromSoilWater:

**Heat capacity from the soil water** (``seb_heat_capacity_from_soil_water``). The capacity
above is formed once, at one water content, and holds for the whole run. With this input each
land column forms it at every step from its soil and its own deep water
:math:`w_2 = q_{\text{deep}}` at the start of the step (Noilhan and Planton 1989, Eq. 9):

.. math::

   C_s = \frac{1}{C_G}, \qquad
   C_G = 2\sqrt{\frac{\pi}{\lambda(w_2)\, c(w_2)\, \tau}}, \qquad
   0 \le w_2 \le w_{\text{sat}},

where :math:`\tau` is ``seb_restore_timescale_s``, :math:`w_{\text{sat}}` the porosity
(MAXSMC) of the column's soil and :math:`w_2` is held in :math:`[0, w_{\text{sat}}]`.
The hydrology bounds :math:`q_{\text{deep}}` by the porosity of the run
(``seb_soil_porosity`` or that of ``seb_soil_type``), so with ``seb_soil_type_from_file`` a
column whose own porosity is lower takes the capacity at its saturation, and one whose
porosity is higher cannot reach it. A land column whose category the tables cannot use takes
that of ``seb_soil_type``, as for the moisture. The heat
capacity and conductivity are Noah-MP's for unfrozen soil (SoilThermalPropertyMod), the same
as for the value at start-up:

.. math::

   c(w) = w\, c_w + (1 - w_{\text{sat}})\, c_{\text{soil}} + (w_{\text{sat}} - w)\, c_a,
   \qquad
   \lambda(w) = K_e\, (\lambda_{\text{sat}} - \lambda_{\text{dry}}) + \lambda_{\text{dry}},

with :math:`c_w = 4.188 \times 10^6` and :math:`c_{\text{soil}} = 2 \times 10^6`
J m\ :sup:`-3` K\ :sup:`-1`, :math:`c_a = 1004.64` (Noah-MP's air constant, per unit
volume), the Kersten number :math:`K_e = \log_{10}(w / w_{\text{sat}}) + 1` above a
saturation of 0.1 and 0 below, and :math:`\lambda_{\text{sat}}`, :math:`\lambda_{\text{dry}}`
Johansen's saturated and dry conductivities from the quartz fraction (QTZ) and the porosity.

**Why.** A wet soil holds and conducts more heat than a dry one. For loam (category 6) over
one day :math:`C_s` is :math:`9.0 \times 10^4` J m\ :sup:`-2` K\ :sup:`-1` at a quarter of
the porosity and :math:`1.78 \times 10^5` at saturation, so a drying soil warms faster by day
and cools faster by night than one held at the start-up value.

**What it takes.** The porosity and quartz fraction of the column's soil category:
``seb_soil_type``, or with ``seb_soil_type_from_file`` the category of each land column. The
deep water is that of the deep reservoir, so the input needs ``seb_deep_prognostic_enable``;
the hydrology step after the balance changes :math:`q_{\text{deep}}`, and the next step
uses the new value. The 2D output ``seb_surface_heat_capacity`` gives the value of the next
step (``seb_surface_heat_capacity`` everywhere without the input, and ``-999`` on water
columns and building footprints, where the balance does not run): a field per column,
where the input of the same name is one value for the run. The soil categories of the
file reach the heat capacity only with the two-stream radiation, as for the moisture. The value is formed again
from :math:`q_{\text{deep}}` after a restart or a regrid, so nothing is added to the
checkpoint.

**Eq. 9 or Eq. 10.** Noilhan and Planton fit a power law to Eq. 9 for the 11 USDA textures,
:math:`C_G = C_{G\text{sat}} (w_{\text{sat}} / w_2)^{b / (2 \ln 10)}`, capped at the wilting
point (their Eq. 10 and Table 2), with McCumber and Pielke's (1981) soil properties. ERF keeps
Eq. 9 with Noah-MP's properties, which covers all 19 Noah-MP categories and gives the same
value as the start-up rule at the same water content. The two differ most for dry,
fine soils (Eq. 10 here with :math:`b` and :math:`C_{G\text{sat}}` of Table 2; the clay row
at 0.25 lies below Noah-MP's wilting point, where Eq. 10 is capped and Eq. 9 is not):

.. list-table:: :math:`C_s` [J m\ :sup:`-2` K\ :sup:`-1`], one day; Eq. 10 with the porosity and wilting point of Noah-MP
   :header-rows: 1

   * - soil, :math:`w_2 / w_{\text{sat}}`
     - Eq. 9, Noah-MP (ERF)
     - Eq. 10, Table 2
   * - sand, 0.5
     - :math:`1.74 \times 10^5`
     - :math:`1.69 \times 10^5`
   * - loam, 0.5
     - :math:`1.27 \times 10^5`
     - :math:`1.08 \times 10^5`
   * - loam, 1
     - :math:`1.78 \times 10^5`
     - :math:`2.43 \times 10^5`
   * - clay, 0.25
     - :math:`8.30 \times 10^4`
     - :math:`1.35 \times 10^4`
   * - clay, 0.75
     - :math:`1.44 \times 10^5`
     - :math:`1.36 \times 10^5`

**Limits.** The input stops at start-up with ``seb_surface_heat_capacity`` given (it would
not be used), and with ``seb_snow_enable`` or ``seb_soil_freezing_enable``: the snow layer
and the soil ice take one surface heat capacity for the run. The vegetation term of Noilhan
and Planton's Eq. 8, :math:`C_T = 1 / \bigl((1 - \text{veg})/C_G + \text{veg}/C_V\bigr)`, is
not added: as before, one capacity stands for the soil and the canopy. The update of
:math:`T_s` is explicit; the capacity of a column that dries falls (loam: from
:math:`1.48 \times 10^5` at 0.30 to :math:`4.05 \times 10^4` when dry), which shortens the
longest stable step, but over every category and water content it stays above the default
:math:`2 \times 10^4` of ``seb_surface_heat_capacity``. The update is also not strictly
energy-conserving: the heat held by the surface layer, :math:`C_s T_s`, changes when
:math:`C_s` changes between steps although no flux carries it. The change is small, since
:math:`q_{\text{deep}}` moves slowly, and is inherent to a force-restore balance whose
capacity varies.

.. _sec:TwoStreamMoistureC1:

**C1 from the soil and its water** (``seb_moisture_c1_from_soil``). Without this input the
balance takes the whole latent heat flux, :math:`E = \text{LE}/L_v`, from the surface layer
with :math:`C_1 = 1`. With it the surface water follows Noilhan and Planton (1989, Eq. 11): it
takes the rain :math:`P` and the evaporation from the soil :math:`E_g` times a
coefficient :math:`C_1`, and not the transpiration :math:`E_{tr}` of the canopy, which the
paper takes from the root zone (their Eq. 12):

.. math::

   \frac{dq_s}{dt} = \frac{C_1 (P - E_g)}{\rho_w d_s}
                   - \frac{q_s - q_{\text{deep}}}{\tau_q}, \qquad
   \frac{dq_{\text{deep}}}{dt} = \frac{P - E_g - E_{tr}}{\rho_w d_2}.

The second is the hydrology's deep reservoir (``seb_deep_prognostic_enable``), which takes
all of :math:`E` with or without this input; without the deep reservoir
:math:`q_{\text{deep}}` is held, and the transpiration leaves no reservoir. Each land column
takes :math:`C_1` of its soil and its surface water (their Eq. 19 and Table 2):

.. math::

   C_1 = C_{1\text{sat}} \, \frac{d_s}{0.1\ \text{m}}
         \left(\frac{w_{\text{sat}}}{w}\right)^{b/2 + 1}, \qquad
   w = \min\bigl(w_{\text{sat}}, \max(w_{\text{wilt}}, q_s)\bigr),

where :math:`C_{1\text{sat}}` is the Table 2 value of the column's soil texture,
:math:`w_{\text{sat}}`, :math:`w_{\text{wilt}}` and :math:`b` are Noah-MP's porosity
(MAXSMC), wilting point (WLTSMC) and Clapp-Hornberger exponent (BB) of the column's
category, and :math:`d_s` is ``seb_moisture_layer_depth_m``. Eq. 19 is
:math:`C_1 = 2 d_1 / d`, with :math:`d_1 = 0.1` m the depth of the surface layer of the
paper and :math:`d` the depth the daily moisture wave reaches. The factor
:math:`d_s / 0.1` m keeps :math:`C_1 / d_s = 2/d` when :math:`d_s` differs from
:math:`d_1`. The Noah-MP categories map to the USDA textures of Table 2 as follows:

.. list-table:: :math:`C_{1\text{sat}}` of Noilhan and Planton (1989), Table 2
   :header-rows: 1

   * - Noah-MP category
     - texture
     - :math:`C_{1\text{sat}}`
   * - 1, 2, 3, 4
     - sand, loamy sand, sandy loam, silt loam
     - 0.082, 0.098, 0.132, 0.153
   * - 6, 7, 8, 9
     - loam, sandy clay loam, silty clay loam, clay loam
     - 0.191, 0.213, 0.385, 0.227
   * - 10, 11, 12
     - sandy clay, silty clay, clay
     - 0.421, 0.375, 0.342

Categories 5 (silt), 13 (organic), 15 (bedrock), 16 (other), 17 (playa), 18 (lava) and 19
(white sand) have no texture in Table 2; 14 is water. The input stops at start-up when
``seb_soil_type`` is one of them. With ``seb_soil_type_from_file`` a land column of such a
category keeps :math:`C_1 = 1`, and the log gives the number of these columns on each
level; a land column whose category the tables cannot use takes that of
``seb_soil_type``, as for the moisture.

The factor :math:`d_s / 0.1` m cancels against the :math:`1/d_s` of the equation, so the
:math:`C_1` term changes :math:`q_s` by the same amount for any ``seb_moisture_layer_depth_m``;
:math:`d_s` still sets the change the transpiration makes. Table 2 also lists its
own :math:`b`, :math:`w_{\text{sat}}` and :math:`w_{\text{wilt}}` for each texture; ERF
pairs :math:`C_{1\text{sat}}` with Noah-MP's values of the category, as the rest of the
balance uses them, so away from saturation :math:`C_1` differs from that of Table 2's own
parameters.

**Why.** :math:`C_1` is the ratio of the depth the surface layer represents to the depth the
water of the surface reaches in a day. A wet soil carries water down quickly, so the
evaporation and the rain change the surface layer little (:math:`C_1 < 1`); a dry soil
keeps them near the surface (:math:`C_1 \gg 1`). For loam :math:`C_1` is 0.19 at
saturation, 1.47 at :math:`q_s = 0.25`, 3.30 at 0.20 and 184 at the wilting point 0.066.
Below the wilting point :math:`C_1` is held at its value there, as NP89 do. Noah-MP's wilting
points are low, so that value is, for :math:`d_s` = 0.1 m (it scales with :math:`d_s/0.1`), 88
(silt loam) to 3144 (sandy clay), and 379 for sand; NP89's Fig. 4 shows :math:`C_1` up to about
16. Near the wilting point a small evaporation or rain therefore moves :math:`q_s` far: one hour
of a latent heat flux of 50 W m\ :sup:`-2` from 0.01 above the wilting point takes :math:`q_s`
to its lower bound in every category with :math:`C_1` except silt loam. The update stays bounded
(it is exact over the step, then clamped).

**The update over a step.** :math:`C_1` changes by orders of magnitude across the range of
:math:`q_s`, so taking it at the start of the step would make the result depend on
:math:`\Delta t`: a heavy shower on a dry column would fill the layer in one long step but not
in many short ones. ERF integrates the :math:`C_1` term over the step instead. With
:math:`F` the flux of the step (:math:`P`, or :math:`-E_g`) held constant,
:math:`d\Phi/dt = F / (\rho_w d_s)` for

.. math::

   \Phi(q) = \int \frac{dq}{C_1(q)}
           = \frac{q^{\,n+1} - w_{\text{wilt}}^{\,n+1}}{(n+1)\, K\, w_{\text{sat}}^{\,n}},
   \qquad w_{\text{wilt}} \le q \le w_{\text{sat}},

with :math:`K = C_{1\text{sat}}\, d_s / 0.1` m and :math:`n = b/2 + 1`, continued linearly with
:math:`C_1(w_{\text{wilt}})` below the wilting point and with :math:`K` above saturation.
:math:`\Phi` is monotone, so :math:`q_s` after the step is
:math:`\Phi^{-1}\bigl(\Phi(q_s) + F \Delta t / (\rho_w d_s)\bigr)`, the exact solution of the
:math:`C_1` term for that flux, whatever the step. The restore term, taken at the start of
the step, is first order in :math:`\Delta t`, as without the input. The rain that fits is
:math:`\rho_w d_s \bigl(\Phi(w_{\text{sat}}) - \Phi(q_s)\bigr)`; the rest of the step's rain
runs off. The evaporation from the soil goes first, then the restore term is added with
its rate at the start of the step, as without the input, then the hydrology adds the rain.

**The soil's part of the latent heat.** With ``seb_surface_layer_uses_moisture`` and a
vegetation type the surface layer forms the surface mixing ratio from two sources, the canopy
and the bare soil (see above). It writes the bare soil's share of that flux,

.. math::

   s = \frac{g}{g + c}, \quad
   g = \frac{(1 - f_{\text{veg}})(h_g q_{\text{sat}} - q_a)}{r_a + r_{\text{soil}}}, \quad
   c = \frac{f_{\text{veg}}(q_{\text{sat}} - q_a)}{r_a + r_c},

(with ``seb_soil_under_canopy``, :math:`g` also holds the flux from the soil under the canopy,
:math:`f_{\text{veg}}(h_g q_{\text{sat}} - q_c)/(r_u + r_{\text{soil}})`, and :math:`c` is the
leaves' :math:`f_{\text{veg}}(q_{\text{sat}} - q_c)/r_c`) and the balance takes :math:`E_g = s E` from the surface layer; the rest,
:math:`E_{tr} = (1 - s) E`, does not enter it. Without a canopy
:math:`s = 1`. :math:`s` is negative when the soil takes up vapor while the canopy
transpires, and above 1 when the soil takes up more than the net dew. :math:`s E` stays
bounded as the total :math:`E` goes to zero, but the ratio does not where the two parts cancel,
so ERF takes :math:`s = g (g + c) / \bigl((g + c)^2 + \epsilon^2\bigr)` with
:math:`\epsilon = 10^{-3}(|g| + |c|)`: it differs from :math:`g/(g + c)` by a relative
:math:`10^{-6}` away from the cancellation and passes continuously through 0 there. The 2D
output ``seb_ground_evaporation_share`` gives :math:`s`.

**What it changes.** The evaporation from the soil, bare or under the canopy (the moisture update of the balance)
and, with ``seb_precipitation_source``, the rain and the snow layer's water (its melt, and
the sublimation the balance took from the soil; the hydrology) enter the surface layer through
:math:`C_1`. The balance takes only the share :math:`s` of the evaporation from the surface
layer, so the snow's sublimation, part of that evaporation, returns to the surface layer at
:math:`s` (taken in [0, 1]; with ``seb_snow_direct_sublimation`` the snow's flux is not in
:math:`s`, and none of it returns to the surface layer) and, with
``seb_deep_prognostic_enable``, to the deep reservoir in
full; the rest of it was never taken from the surface layer, and without the deep reservoir it
goes to no reservoir, as the transpiration does. The rain that runs off is taken from the
column, at most the step's rain, so the water of the column still balances: the deep reservoir
takes the rest as before. The surface layer is bounded, and its runoff starts, at the column's
own :math:`w_{\text{sat}}`, the porosity :math:`C_1` takes (with ``seb_soil_type_from_file``,
that of the column's category); the deep reservoir keeps the hydrology's one porosity
(``seb_soil_porosity``). The transpiration no longer leaves the surface layer; the restore term,
the deep layer and the drainage do not change. The 2D output ``seb_moisture_c1`` gives
:math:`C_1` at the current :math:`q_s` (1 without the input). The :math:`C_1` terms of each
column depend only on its soil and :math:`d_s`: they are formed at the first step of a level and
again after a restart or a regrid. The surface layer writes :math:`s` before each step; it is
not part of the checkpoint, so ``seb_ground_evaporation_share`` is -999 in a 2D output written
before a level's first step (at the start, at a restart, or on a level a regrid has just made).

**Limits.** Noilhan and Planton also give :math:`C_2` and :math:`w_{\text{geq}}` of the
restore term from the texture (their Eqs. 20-21 and Table 2); ERF keeps its restore term.
Their appendix gives :math:`C_{1\text{sat}}` from the soil's hydraulic properties as well;
with Noah-MP's properties that formula gives 0.6 to 5.4 times the Table 2 values, so ERF
takes Table 2. The input stops at start-up with ``seb_soil_freezing_enable``: Eq. 19 covers
liquid soil water only. The flux of the step (the latent heat from the surface layer, the
rain rate) is held over the step, so the update is exact for :math:`C_1` but not for the
coupling: a dry column, where :math:`C_1` is large, dries faster than a wet one, as in the
equation itself, and the soil resistance of ``seb_surface_layer_uses_moisture`` shuts the
evaporation off only at the next step. :math:`C_1` stops rising at :math:`w_{\text{wilt}}`
and :math:`q_s` is clamped at ``seb_prognostic_q_min``, but a step can take :math:`q_s` below
:math:`w_{\text{wilt}}`: with 200 W m\ :sup:`-2` of bare-soil latent heat and
:math:`\Delta t` = 60 s, by 0.009 per step for loam, 0.064 for clay and 0.151 for sandy clay
at the wilting point. Small amounts of water change a dry surface layer by a lot, as in
NP89: 1 mm of rain lifts loam at the wilting point from 0.066 to 0.189 (0.076 with
:math:`C_1 = 1`), and 8 h of 20 W m\ :sup:`-2` of dew lifts it to 0.138. :math:`q_s` under
:math:`C_1` is therefore not a water budget of the surface layer; the column's water,
:math:`q_{\text{deep}}`, is. A land column of a map category without a Table 2 texture keeps
the update without the input, transpiration included. In single precision the update goes
through :math:`\Phi(q_s)` and back, so a change of :math:`q_s` near its rounding is lost or
distorted: 1 s steps of :math:`10^{-5}` kg m\ :sup:`-2` s\ :sup:`-1` of evaporation for an
hour change a nearly saturated sand by nothing (-3.8 x 10\ :sup:`-5` in double precision),
and loam by 13 % too much (the update with :math:`C_1 = 1` errs by 11 % in the same test).

The ground heat flux :math:`G` and the deep-soil reservoir values are the scalar defaults unless
the land-surface model exposes them by name (``grdflx`` for the ground heat flux).

The surface energy balance residual is defined as the net radiative flux minus the turbulent and
ground heat fluxes:

.. math::

   R_{\text{net}} = F_{\text{sw,net}}(0^+) + F_{\text{lw,net}}(0^+)

   \text{SEB}_{\text{residual}} = R_{\text{net}} - H - \text{LE} - G

where :math:`H` is the sensible heat flux, :math:`\text{LE}` is the latent heat flux (evaporation),
and :math:`G` is the ground heat flux conducted into the soil.


When the Simplified SEB prognostic mode is enabled (``seb_prognostic_enable = true``), the surface
temperature and moisture are evolved forward in time using a force-restore formulation
(Tremback and Kessler, 1985; cf. Bhumralkar, 1974).

The balance has its own class, ``ForceRestoreLand`` in ``Source/LandSurfaceModel/ForceRestore``.
It holds the skin and soil state, the hydrology and snow layers, the diagnostics and the
checkpoint, and applies the surface maps. The two-stream model supplies the radiative forcing at the
ground and reads the skin, albedo and emissivity back for its sweep. The input keys keep the
``erf.radiation.seb_`` prefix and the checkpoint files keep their ``TwoStream_`` names, so
existing input files and checkpoints work unchanged.

.. _sec:RRTMGPForceRestoreGround:

RRTMGP as the radiation of the ground
--------------------------------------

With ``erf.radiation_model = RRTMGP`` and ``erf.radiation.seb_enable`` (or
``seb_diagnostic_enable`` or ``seb_prognostic_enable``), RRTMGP drives the same balance
(``ForceRestoreRRTMGP`` in ``Source/LandSurfaceModel/ForceRestore``). Either RRTMGP backend
works; the AMReX backend (``erf.rrtmgp_backend = amrex``) needs only netCDF. Any one of the
three switches makes the ground RRTMGP's lower boundary, so the ground must take RRTMGP's
fluxes: ``erf.radiation.seb_use_radiation_fluxes = false`` stops the run.

RRTMGP runs every ``erf.rad_freq_in_steps`` steps. At each call the ground keeps the
shortwave and longwave that reach it, :math:`SW_{\downarrow}` and :math:`LW_{\downarrow}`
[W/m²]. Before the dycore of every step it forms its net radiation from them:

.. math::

   F_{\text{sw,net}} = (1 - \alpha)\, SW_{\downarrow}, \qquad
   F_{\text{lw,net}} = LW_{\downarrow} - \left[\varepsilon \sigma T_s^4 + (1 - \varepsilon) LW_{\downarrow}\right]
                     = \varepsilon \left( LW_{\downarrow} - \sigma T_s^4 \right),

where :math:`\alpha` is the ground's albedo (``erf.radiation.surface_albedo_sw``, with the soil
water when ``seb_albedo_saturated`` is given and with snow when ``seb_snow_enable`` is on), :math:`\varepsilon` its emissivity
(``erf.radiation.surface_emissivity_lw``), :math:`\sigma` the Stefan-Boltzmann constant and
:math:`T_s` its skin temperature at the start of the step. After the dycore the ground takes
the surface layer's sensible and latent heat fluxes of that step (as with the two-stream model),
then forms the residual and takes its step.

**Why hold the down fluxes.** Between two RRTMGP calls the skin keeps changing. The down
fluxes depend mostly on the air above, so they are held; the emitted longwave depends on the
skin, so it is recomputed at every step.

**What RRTMGP sees.** The ground is RRTMGP's lower boundary: its skin, its emissivity, and its
albedo for the direct and diffuse light of both bands. The skin is also the temperature of the
lowest face (`Temperatures RRTMGP receives`_). At an RRTMGP call, on land columns, the
net fluxes above are RRTMGP's own net fluxes at the ground. (Over water, where the land mask is
0, RRTMGP keeps its own surface values and the ground does not step.) The shortwave agrees to rounding. The longwave agrees
to the accuracy of RRTMGP's band-integrated Planck source.

The held fluxes are written to the checkpoint (``RRTMGP_Land_Down``), so a restart between two
RRTMGP calls continues the run unchanged. A level whose held values are not set asks RRTMGP
for a call at its next step, and its ground waits for that call. This applies to a level that
is new or was regridded, and to a checkpoint without the file.

Limits with RRTMGP:

- No land-surface, urban or surface model with the ground. The topographic correction
  (``erf.topo_shading``, ``erf.slope_rad``) gives the ground the corrected shortwave down
  (`Topographic correction of surface radiation`_).
- ``erf.radiation.surface_albedo_sw_diffuse`` and ``seb_albedo_sun_angle`` are refused: RRTMGP's shortwave at the ground
  is not split into the direct beam and the diffuse light here, so the ground takes one albedo.
- The file inputs of the balance (``seb_init_skin_from_file``, ``seb_init_t_deep_from_file``,
  ``seb_init_soil_moisture_from_file``, ``seb_albedo_from_file``, ``seb_emissivity_from_file``,
  ``seb_soil_type_from_file``, ``seb_vegetation_type_from_file``) still need the two-stream model.
- A nest that takes its radiation from its parent runs no ground balance.
- ``erf.rad_cons_lat`` (in [-90, 90]) is the site latitude for the ground as for RRTMGP; with
  ``seb_vegetation_type`` the table leaf-area index is shifted half a year south of the equator.
- With ``seb_diagnostic_enable``, a line per level and step gives the residual and the skin
  (``RRTMGP ground balance:``); ``erf.radiation.diag_stdout_enable = false`` turns it off.

The 2D outputs ``seb_sw_down`` and ``seb_lw_down`` give the held down fluxes. They are -999 with
another radiation model and before a level's first RRTMGP call.

Surface Temperature Evolution
------------------------------

The surface temperature :math:`T_s` evolves according to:

.. math::

   C_s \frac{dT_s}{dt} = R_{\text{net}} - H - \text{LE} - G - C_s \left( \frac{2\pi}{\tau} \right) (T_s - T_{\text{deep}})

where :math:`C_s` is the effective heat capacity of the surface-active layer [J/(m²·K)], :math:`\tau` is
the force-restore timescale [s] (e.g., 86400 s or 1 day), and :math:`T_{\text{deep}}` is the deep-soil
temperature representing the climate state at that location.

In discretized form (Euler forward step), the update is:

.. math::

   T_s^{n+1} = T_s^n + \Delta t \left[ \frac{R_{\text{net}} - H - \text{LE} - G}{C_s} - \left( \frac{2\pi}{\tau} \right) (T_s^n - T_{\text{deep}}) \right]

After the update, :math:`T_s` is clamped to physically reasonable bounds [``seb_prognostic_t_min_k``, ``seb_prognostic_t_max_k``].
With the prognostic balance the run stops at input when the two bounds do not satisfy
:math:`0 < T_{\min} < T_{\max}`. ``erf.rad_t_sfc`` and ``seb_t_deep_default`` are not tested
against the bounds: a start outside them is moved to the nearer bound by the first update,
or, under the snow layer, once the snow has melted.

The step is explicit. With the restoring term alone a difference :math:`T_s - T_{\text{deep}}`
is multiplied by

.. math::

   g = 1 - \frac{2\pi\,\Delta t}{\tau}

each step, where :math:`\Delta t` is the time step of the level [s]. It decays without a
change of sign for :math:`\Delta t \le \tau/2\pi` (13751 s for :math:`\tau` of one day) and
grows for :math:`\Delta t > \tau/\pi` (27502 s). The fluxes that answer :math:`T_s`
(longwave emission and, with ``seb_surface_layer_uses_skin``, the turbulent fluxes) add
their own rate :math:`\lambda/C_s` to :math:`2\pi/\tau`, with :math:`\lambda` the change of
the net flux per kelvin [W m\ :sup:`-2` K\ :sup:`-1`], so the limit on :math:`\Delta t` is lower
with a small :math:`C_s`. ERF does not test the time step against these limits, and the two
bounds hide a growing oscillation: choose :math:`\tau` and :math:`C_s` so that
:math:`\Delta t\,(2\pi/\tau + \lambda/C_s) < 1`. Below 1 the difference decays without a
change of sign; between 1 and 2 it decays with alternating sign; above 2 it grows.

In the force-restore method the restoring term is the heat conducted into the soil, so it already
plays the part of :math:`G`. Leave ``seb_grdflx_default`` at 0 with the prognostic mode: a nonzero
value removes that heat a second time, and ERF prints a warning when it is set.

The 2D plotfile field ``seb_ground_heat_flux`` [W m\ :sup:`-2`] is that heat, positive into the
ground, as the last update used it:

.. math::

   G_{\text{out}} = G + C_s \left( \frac{2\pi}{\tau} \right) (T_s^n - T_{\text{deep}}),

with the :math:`T_s^n` the update started from (``seb_t_sfc`` of the plotfile one step earlier).
The second term is zero where a land-surface model owns the surface temperature. The update does
not read this field and it is not checkpointed, so with the prognostic mode the field is -999
before a level's first update (the first plotfile of a run or of a restart, and a level a regrid
has just made). It is -999 on water columns, under building footprints, and on a level whose
balance does not run (a nest that does not reach the ground, or with
``erf.ibseb.two_stream_buildings``), as the other force-restore outputs are.

**What the field holds without an update:** with ``seb_prognostic_enable = false`` the field is
the input ``seb_grdflx_default`` alone (0 by default), and -999 on water columns, under building
footprints and on a level whose balance does not run. It is then an input written back, not a
computed flux.

**What this is and is not:** :math:`G_{\text{out}}` is the heat that leaves the bottom of the
surface layer. The heat that enters it through the surface is
:math:`R_{\text{net}} - H - \text{LE}` (``seb_sw_net + seb_lw_net - seb_hfx - seb_lh``), the
quantity Deardorff (1978) and Noilhan and Planton (1989) call :math:`G`; the two differ by the
storage :math:`C_s\,dT_s/dt` and, under snow, by the heat of the melt and of the sublimation.
Over a day they have the same mean; for a daily sine wave with :math:`\tau` = 1 day the
restoring heat has 0.71 of the amplitude of the surface flux and lags it by 3 h. The deep
temperature has no heat capacity of its own in this model, so :math:`G_{\text{out}}` is not a
conserved exchange with ``seb_t_deep``.

The Bowen ratio is ``seb_hfx`` over ``seb_lh``; the 2 m temperature and humidity and the 10 m
wind are the surface-layer fields ``temperature_2m``, ``water_vapor_mixing_ratio_2m``, ``u_10m``
and ``v_10m`` (see :ref:`the 2D plotfile reference <sec:Plotfile2DReference>`).

Surface Moisture Evolution
---------------------------

The surface moisture (assumed to be water in a thin surface-active layer of depth :math:`d_s`) evolves as:

.. math::

   \frac{dq_s}{dt} = -\frac{\text{LE}}{L_v \rho_w d_s} - \frac{1}{\tau_q} (q_s - q_{\text{deep}})

where :math:`L_v = 2.5 \times 10^6 \, \text{J/kg}` is the latent heat of vaporization, :math:`\rho_w \approx 1000 \, \text{kg/m}^3`
is the density of liquid water, :math:`d_s` is the effective moisture layer depth [m], :math:`\tau_q` is the
moisture force-restore timescale [s], and :math:`q_{\text{deep}}` is the deep-soil moisture.

In discretized form:

.. math::

   q_s^{n+1} = q_s^n + \Delta t \left[ -\frac{\text{LE}^n}{L_v \rho_w d_s} - \frac{1}{\tau_q} (q_s^n - q_{\text{deep}}) \right]

After the update, :math:`q_s` is clamped to [``seb_prognostic_q_min``, ``seb_prognostic_q_max``].

.. _sec:TwoStreamForceRestoreHydrology:

Force-Restore Hydrology
-----------------------

The balance above has no rain, no runoff, and fixed deep values :math:`q_{\text{deep}}` and
:math:`T_{\text{deep}}`. Three opt-in inputs add the remaining terms of Noilhan and Planton (1989,
NP89) and Mahfouf and Noilhan (1996, MN96). With all three off the results are unchanged
(``ERF_ForceRestoreHydrology.H``). The step runs after the balance's own update, on every
column outside a building footprint.

**Rain** (``seb_precipitation_source = microphysics``). The rain rate :math:`P`
[kg m\ :sup:`-2` s\ :sup:`-1`] is the change of the microphysics scheme's surface
precipitation accumulation over the step, divided by the step. It enters the surface layer as in
NP89 Eq. (11), with :math:`d_1 = d_s`:

.. math::

   q_s \leftarrow q_s + \frac{P \, \Delta t}{\rho_w d_s}.

NP89 Eq. (11) multiplies :math:`P - E_g` by one coefficient :math:`C_1`. The balance removes
:math:`E` with :math:`C_1 = 1`, so rain uses :math:`C_1 = 1` too. NP89 (Eq. 19, Table 2) gives
:math:`C_1` = 0.082 to 0.421 at saturation, rising as the soil dries; Deardorff (1978, Eq. 13)
gives 0.5 to 14. With :math:`C_1 = 1` the surface layer fills faster near saturation than with
NP89's value, so heavy rain runs off sooner. With ``seb_moisture_c1_from_soil`` the rain and
the evaporation from the bare soil take NP89's :math:`C_1` of each column, integrated over the
step (see :ref:`C1 from the soil and its water <sec:TwoStreamMoistureC1>`):

.. math::

   q_s \leftarrow \Phi^{-1}\!\left(\Phi(q_s) + \frac{P \, \Delta t}{\rho_w d_s}\right),

and the rain beyond :math:`\rho_w d_s (\Phi(w_{\text{sat}}) - \Phi(q_s))` runs off.

Water above the porosity :math:`w_{\text{sat}}` (``seb_soil_porosity``) runs off (NP89 Sec. 4a).
The surface layer's runoff is at most the step's rain: water above :math:`w_{\text{sat}}` that
:math:`q_s` held before the rain (a restore overshoot, or a restart from a run without the
hydrology) is clamped off :math:`q_s` and stays in the column. The surface runoff is taken
before the drainage, so water that never entered the soil does not drain. With rain,
``seb_prognostic_q_max`` must be at or above :math:`w_{\text{sat}}`; a lower cap would remove
rain that the runoff does not count. With ``seb_moisture_c1_from_soil`` and
``seb_soil_type_from_file`` the surface layer of a column holds up to its category's porosity,
so the cap must be at or above the porosity of each category with :math:`C_1` that holds land
columns; the run stops at start-up otherwise. When the balance skips a step (the first step of
a level built from a coarser one), that step's rain is carried into the next: the next step's
rain rate is the mean over both steps, and the step takes the rain of both. A rain rate is used
once: a step that runs without a new rate (a level whose radiation is interpolated from the
coarser level) takes no rain, and ``seb_rain_rate`` there keeps the last rate for output. A
level whose boxes do not span the domain in :math:`z` takes the rain only when its balance runs
(`Nests on the ground`_); otherwise it takes none.

**Deep reservoir** (``seb_deep_prognostic_enable``). :math:`q_{\text{deep}}` becomes
:math:`w_2`, the mean water content of a soil column :math:`d_2` deep
(``seb_deep_layer_depth_m``) that contains the surface layer (NP89 Eq. 12, MN96 Eq. 4):

.. math::

   \frac{dq_{\text{deep}}}{dt} = \frac{P - E}{\rho_w d_2}
   - \frac{C_3}{\tau_{1d}} \max\left(0, q_{\text{deep}} - w_{fc}\right),
   \qquad E = \frac{\text{LE}}{L_v}.

Since :math:`w_2` is the column mean, the restore term of :math:`q_s` moves water within the
column and does not appear here. The deep temperature relaxes toward the surface (NP89 Eq. 6):

.. math::

   \frac{dT_{\text{deep}}}{dt} = \frac{T_s - T_{\text{deep}}}{\tau},

with :math:`\tau` = ``seb_restore_timescale_s``, the period NP89 Eqs. (5) and (6) share.

**Drainage** (``seb_drainage_enable``). The second term above removes water above field capacity
:math:`w_{fc}` (``seb_soil_moisture_fc``) through the bottom of the column. MN96 Eq. (16) scales
:math:`C_3` as :math:`1/d_2`; their Table 1 gives :math:`C_3` at :math:`d_2 = 1` m, so the input
is the product ``seb_drainage_c3_m`` :math:`= C_3 d_2` [m]. MN96 Eq. (15) makes :math:`C_3`
proportional to the restore period, and Table 1 uses one day, so the drainage uses
:math:`\tau_{1d} = 86400` s whatever ``seb_restore_timescale_s`` is.

**Why exact relaxation:** the drainage and deep-temperature terms are linear in the state, so each
is integrated exactly, :math:`x^{n+1} - x_{eq} = (x^n - x_{eq}) e^{-k \Delta t}`. The update cannot
pass field capacity or :math:`T_s` for any step. Rain and evaporation are forward Euler, as in the
balance.

**What is conserved:** with the deep reservoir, each land column satisfies, to round-off,

.. math::

   \rho_w d_2 \left(q_{\text{deep}}^{n+1} - q_{\text{deep}}^n\right)
   = (P - E)\,\Delta t - D - R + S,

where :math:`D` is the drainage, :math:`R` the runoff, and :math:`S` the deficit: the water an
evaporation took that the column did not hold, recorded when :math:`q_{\text{deep}}` would go
below zero. The latent heat flux is not limited by :math:`q_{\text{deep}}`, so a non-zero
deficit is water the coupled system did not conserve: the atmosphere received vapor the soil did
not hold. The running totals of rain, runoff, drainage and deficit [kg m\ :sup:`-2`] are
checkpointed and written to the 2D plotfile (``seb_rain_total`` and the others), with
``seb_rain_rate``, ``seb_q_deep`` and ``seb_t_deep``. With ``erf.radiation.v >= 2`` each step
logs the domain sums and the largest column residual.

The dust model reads this soil through a read-only accessor (``ForceRestoreSoil``: :math:`q_s`,
:math:`q_{\text{deep}}`, :math:`T_s`, the rain rate, the depths, porosity, field capacity and
wilting point), for level 0 only. The dust emission does not use it yet.

References: Deardorff, J. W., 1978, J. Geophys. Res., 83, 1889-1903; Noilhan, J. and S. Planton,
1989, Mon. Wea. Rev., 117, 536-549; Mahfouf, J.-F. and J. Noilhan, 1996, J. Appl. Meteor., 35,
987-992.

.. _sec:TwoStreamForceRestoreSnow:

Force-Restore Snow
------------------

``erf.radiation.seb_snow_enable`` puts one bulk snow layer on the force-restore surface
(``ERF_ForceRestoreSnow.H``). It needs ``seb_prognostic_enable``, ``seb_use_radiation_fluxes``,
``seb_precipitation_source = microphysics``, no ``surface_albedo_sw_diffuse`` and
``seb_prognostic_t_min_k`` at or below 273.16; the run stops at
start-up otherwise. It is the snow routine of the ISBA scheme as Douville, Royer and
Mahfouf (1995, DRM95) describe it in their Sec. 2.1, on bare ground and, with
``seb_vegetation_type``, on a vegetated surface.
The default is off, and the results are then unchanged. The state is the snow water equivalent
:math:`W_n` [kg m\ :sup:`-2`]; 1 kg m\ :sup:`-2` of water is 1 mm.

**Mass** (DRM95 Eq. 6):

.. math::

   \frac{dW_n}{dt} = P_n - E_n - F_n,

where :math:`P_n` is the frozen precipitation, :math:`E_n` the sublimation and :math:`F_n` the
melt, all in kg m\ :sup:`-2` s\ :sup:`-1`. :math:`P_n` is the change over the step of the
microphysics scheme's snow, graupel and hail accumulations at the surface; for WSM6 and WDM6
it is the change of the total less the rain, which also counts the cloud ice that fell out. With the snow layer
on, the hydrology's rain :math:`P` is the rest: the scheme's total minus the frozen part (the
rain accumulation for a scheme without a total), so the two always add up to what the
hydrology takes without the snow layer. A scheme without those accumulations (Kessler,
SAM without ice) has no frozen part: snow then comes only from
``seb_snow_initial_swe_kg_m2``, and the run prints a note saying so.

**Cover fraction** (DRM95 Eq. 7):

.. math::

   p_{ng} = \frac{W_n}{W_n + W_{crn}},

with :math:`W_{crn}` = ``seb_snow_critical_swe_kg_m2`` (10 kg m\ :sup:`-2` in DRM95).

**Albedo** (DRM95 Eq. 8):

.. math::

   \alpha_t = (1 - \text{veg})(1 - p_{ng})\,\alpha_g + p_{ng}\,\alpha_n
              + \text{veg}\,(1 - p_{ng})\,\alpha_v
            = (1 - p_{ng})\,\alpha_{sf} + p_{ng}\,\alpha_n,
   \qquad \alpha_{sf} = (1 - \text{veg})\,\alpha_g + \text{veg}\,\alpha_v,

where veg is the vegetated fraction, :math:`\alpha_g` and :math:`\alpha_v` are the albedos of
the bare ground and of the vegetation, and :math:`\alpha_n` =
``seb_snow_albedo`` (0.70 in DRM95, constant). The balance holds one snow-free albedo per
column, :math:`\alpha_{sf}` (``surface_albedo_sw``, or the map of
``seb_albedo_from_file``), which is the albedo of the ground and the vegetation together; with
the inputs of :ref:`sec:TwoStreamGroundAlbedo` it varies, and Eq. 8 is applied to the direct and
the diffuse one. Eq. 8
is then the same blend with and without ``seb_vegetation_type``: in this routine the snow
covers the vegetation as it covers the ground. Without ``seb_albedo_sun_angle`` the column sweep
uses one :math:`\alpha_t` for the direct and the diffuse beam; ``surface_albedo_sw_diffuse`` cannot be given with the snow
layer. The albedo acts on the balance through the sweep's surface fluxes, so the snow layer
needs ``seb_use_radiation_fluxes``.

**Roughness** (DRM95 Eqs. 9-10), with ``erf.radiation.seb_snow_roughness`` (default off):

.. math::

   z_{0t} = (1 - p_{nz0})\,z_0 + p_{nz0}\,z_{0n},
   \qquad
   p_{nz0} = \frac{W_n}{W_n + W_{crn} + \beta\,g\,z_0},

where :math:`z_0` [m] is the snow-free land roughness length of the column
(``erf.most.z0``, or the land-use map with ``erf.most.roughness_type_land = vegetation_table``),
:math:`z_{0n}` = ``seb_snow_roughness_length_m`` (10\ :sup:`-3` m in DRM95), :math:`g` =
9.81 m s\ :sup:`-2` and :math:`\beta` = 0.408 (DRM95; with :math:`W` in kg m\ :sup:`-2` it
carries the units s\ :sup:`2` kg m\ :sup:`-4`).

**Why the extra term:** tall vegetation stands above the snow. For :math:`z_0` = 1 m the term
:math:`\beta g z_0` is 4.0 kg m\ :sup:`-2`, so 10 kg m\ :sup:`-2` of snow gives
:math:`p_{nz0}` = 0.42 where :math:`p_{ng}` = 0.50; for :math:`z_0` = 0.01 m the two differ
by 0.001.

Where :math:`z_0 < z_{0n}` (smooth bare soil, or a larger ``seb_snow_roughness_length_m``)
the snow raises the roughness toward :math:`z_{0n}`: Eq. 9 moves it toward :math:`z_{0n}`
from either side.

**What this does:** before each step the zlo surface layer takes :math:`z_{0t}` in the land
columns of each level where the balance runs, from :math:`W_n` at the end of the last step.
The friction velocity, the exchange coefficients and so the fluxes of the balance follow. The
snow-free :math:`z_0` is formed anew each time, so the snow acts once. Water columns keep the
sea roughness. The 2D plotfile field ``z0`` shows :math:`z_{0t}`. The surface layer must use
a roughness length over land (``erf.surface_layer.flux_type = moeng``, the default, or
``erf.use_rotate_surface_flux``), with no
``erf.most.roughness_file_name`` and no EB terrain; the run stops at start-up otherwise.

**Sublimation.** DRM95 states that :math:`p_{ng}` divides the surface evaporation between the
soil and the snow and gives no equation. Here :math:`E_n = p_{ng} E` for an upward
:math:`E = \text{LE}/L_v`, at most the snow present. A downward flux (dew, frost) stays with
the soil.

**Sublimation at the potential rate** (``erf.radiation.seb_snow_direct_sublimation``).
:math:`E` above is the evaporation of the column as the soil and the canopy give it, so the
canopy resistance, the soil resistance and the soil's moisture availability all act on the
snow's part of it: snow on a closed canopy, or over a soil at wilting, hardly sublimates.
With the input the snow-covered part :math:`p_n` of the column (DRM95 Fig. 1) is a surface of
ice in contact with the air, and gives vapor through the aerodynamic resistance alone:

.. math::

   E_n = \min\!\left(\rho\,p_n\,\frac{q_{sat}(T_s) - q_a}{r_a},\; \frac{W_n}{\Delta t}\right),
   \qquad
   E = E_n + (1 - p_n)\,E_{sf},

where :math:`\rho` is the air density at the surface, :math:`q_{sat}(T_s)` the saturation
mixing ratio at the surface temperature, :math:`q_a` the mixing ratio of the air at
the reference height, :math:`r_a = 1/(C_h U)` the aerodynamic resistance [s m\ :sup:`-1`] of
the surface layer, :math:`W_n` the snow water equivalent at the start of the step,
:math:`\Delta t` the step of the level, and :math:`E_{sf}` the vapor flux the snow-free form
of the column gives (bare soil and canopy, with every resistance of that form). The surface
layer solves for :math:`E` and the stability together, as without the input, with the surface
humidity

.. math::

   q_{surf} = q_a + (1 - p_n)\,(q_{sf} - q_a) + \frac{r_a\,E_n}{\rho},

:math:`q_{sf}` being the surface humidity of the snow-free form. It hands back :math:`E_n` as
a share of :math:`E` and a remainder, as the water on the leaves does, and the snow step takes
this :math:`E_n` in place of :math:`p_{ng}E`. The bound :math:`W_n/\Delta t` holds for an
upward flux; a downward flux (frost) forms on the snow at the potential rate.

*The parts of the column.* Without ``seb_snow_canopy_masking`` the snow covers the canopy as
it covers the ground: :math:`p_n = p_{ng}`, and the rest of the column keeps the vegetation
fraction :math:`veg_0`. With the masking the snow lies on the part of the column the canopy
leaves open, as in the albedo of DRM95 Eq. 22:

.. math::

   p_n = (1 - veg)\,p_{ng},
   \qquad
   veg_{sf} = \frac{veg}{1 - p_n},

with :math:`veg` the apparent vegetation fraction of DRM95 Eq. 21 and :math:`veg_{sf}` the
vegetated fraction of the snow-free part, so that bare soil, snow and vegetation add up to 1.

**What this does:** the snow sublimates at a rate set by the air and the wind, whatever the
canopy and the soil under it do. For :math:`r_a` = 50 s m\ :sup:`-1`, :math:`\rho` = 1.2
kg m\ :sup:`-3`, a mixing-ratio difference of 10\ :sup:`-3` and :math:`p_n` = 0.75, :math:`E_n`
is 1.8 x 10\ :sup:`-5` kg m\ :sup:`-2` s\ :sup:`-1` (1.6 mm of water per day). The latent heat
flux of the column changes with it, and so do the surface temperature and the soil water. The
heat of sublimation below is unchanged: :math:`L_f` times the snow the step sublimated.

**Limits of the input.** The snow has the surface temperature of the column, and
:math:`q_{sat}` is the saturation value the surface layer uses elsewhere (over liquid water),
not the value over ice: it is 5 % above it at -5 C and 22 % at -20 C, so air at ice
saturation still draws a small flux. With ``seb_snow_ageing_enable`` the surface can be
above 273.16 K with snow on the ground, and :math:`q_{sat}` is then that of the surface, not
of melting ice. The water of the frost goes to the soil, not to the snow: the snow
step takes no downward flux, and the frost releases :math:`L_v` only (with
``seb_moisture_c1_from_soil`` and no ``seb_deep_prognostic_enable`` that water is held in no
reservoir, as the transpiration). The flux is explicit in :math:`T_s`: it adds
:math:`\rho\,(L_v + L_f)\,p_n\,(dq_{sat}/dT)/r_a`, about 100 W m\ :sup:`-2` K\ :sup:`-1`
under full cover with :math:`r_a` = 10 s m\ :sup:`-1`, to the change of the surface heating
with :math:`T_s`, and the step warning of ``seb_snow_ageing_enable`` counts it (32 s for the
defaults in place of 65 s). The surface layer bounds the flux with the air density of the
start of the step and the balance forms :math:`E` with that of its last stage, so in the step
that empties the pack the snow step can take a relative 10\ :sup:`-4` less than
:math:`E_n\,\Delta t`; the soil supplies that difference and the column budget closes. The
share is not checkpointed: the surface layer writes it again
before the first snow step after a restart. The input needs ``seb_snow_enable``,
``seb_surface_layer_uses_moisture`` and ``seb_soil_type`` (the surface layer then forms the
vapor flux from the resistances), and stops at start-up otherwise. false keeps
:math:`E_n = p_{ng}E`.

**Heat of sublimation.** Snow that sublimates takes the latent heat of sublimation
:math:`L_s = L_v + L_f` per unit mass. The balance's latent heat flux is
:math:`\text{LE} = L_v E` for the whole evaporation, so the snow step takes the rest from the
surface, before the melt:

.. math::

   T_s^{*} \leftarrow \max\!\left(T_{\min},\; T_s^{*} - \frac{L_f\,E_n\,\Delta t}{C_s}\right),

with :math:`E_n\,\Delta t` the snow the step sublimated and :math:`T_{\min}` =
``seb_prognostic_t_min_k``. Where :math:`T_{\min}` stops the cooling, the rest of
:math:`L_f\,E_n\,\Delta t` is not taken from anywhere: it leaves the energy budget of the
surface, as the heat the balance's own lower bound cuts does.

**What this does:** a snow surface that loses mass to the air cools by
:math:`L_f E_n` [W m\ :sup:`-2`] more than the balance alone gives (1.7 W m\ :sup:`-2` for
:math:`E` = 10\ :sup:`-5` kg m\ :sup:`-2` s\ :sup:`-1` and :math:`p_{ng}` = 0.5;
30 W m\ :sup:`-2` for 10\ :sup:`-4` and 0.9). The flux the atmosphere receives and the
``seb_lh`` output stay :math:`L_v E`: the vapour flux is unchanged, and the extra heat is a sink
of the surface only. Without snow nothing changes. The heat taken is not a separate output:
it is :math:`L_f` times the change of ``seb_snow_sublimation_total``, except in a step the lower
bound cut. With ``seb_prognostic_t_min_k`` at 273.16 K a snow surface at the melting point is at
the bound, so its sublimation takes :math:`L_v` only. In single precision an increment below the
resolution of :math:`T_s` (3 x 10\ :sup:`-5` K near 270 K) is lost or rounded up, as for the
balance's own update.

**Melt** (DRM95 Eq. 12). The balance above gives a first estimate :math:`T_s^*`. Where snow
lies and :math:`T_s^* > T_{00} = 273.16` K,

.. math::

   F_n\,\Delta t = \min\!\left(\frac{C_s\,(T_s^* - T_{00})}{L_f},\; W_n'\right),
   \qquad
   T_s = T_s^* - \frac{L_f\,F_n\,\Delta t}{C_s},

where :math:`C_s` = ``seb_surface_heat_capacity`` [J m\ :sup:`-2` K\ :sup:`-1`] is the inverse
of the coefficient :math:`C_t` of DRM95, :math:`L_f = 3.337 \times 10^5` J kg\ :sup:`-1` is
the latent heat of fusion and :math:`W_n'` is the snow after this step's snowfall and
sublimation. :math:`T_s^*` here is the estimate after the heat of sublimation above.

**What this does:** the surface stays at :math:`T_{00}` while snow remains, and rises above it
only after the last snow has melted (DRM95 Sec. 2.1).

The balance bounds :math:`T_s` at ``seb_prognostic_t_max_k``. On a column with snow that bound
is applied after the melt, not to :math:`T_s^*`: the heat above the bound melts snow
first, and the bound then acts on the temperature the melt leaves. The lower bound
``seb_prognostic_t_min_k`` is applied to :math:`T_s^*` as without snow.

**Order of the step.** The snow step runs after the balance and before the hydrology step, on
every land column outside a building footprint (a water column of the land mask carries no
snow): snowfall, then sublimation with :math:`p_{ng}` of
the step's start (or the :math:`E_n` of the surface layer with
``seb_snow_direct_sublimation``) and its heat, then melt. The albedo the radiation uses in a step is that of :math:`W_n`
at the end of the previous step; a building footprint keeps the snow-free albedo. The rain
is the change over the step of the total accumulation minus the frozen one, not below zero;
the bound is on the change, not on the accumulation. The balance has already taken the whole evaporation from the
soil, so the snow step returns :math:`(E_n + F_n)\,\Delta t` to the hydrology step, which adds
it to the surface layer and the column with the rain. The soil's net loss is then
:math:`E - E_n`, and the melt water wets the soil or runs off. One exception: where the
balance held :math:`q_s` at its lower bound, the soil did not supply the evaporation, and the
returned :math:`E_n\,\Delta t` then adds to the surface layer; the column budget still closes
with ``seb_deep_prognostic_enable``.

**What is conserved:** each land column satisfies, to round-off,

.. math::

   W_n^{n+1} - W_n^n = (P_n - E_n - F_n)\,\Delta t .

The snow water equivalent and the running totals of snowfall, sublimation and melt
[kg m\ :sup:`-2`] are checkpointed (a restart takes them from the checkpoint, not from
``seb_snow_initial_swe_kg_m2``; a checkpoint without the snow layer starts the snow from that
input and prints a note, and a checkpoint with only one of the two snow files stops the run)
and written to the 2D plotfile (``seb_snow_swe``,
``seb_snowfall_total``, ``seb_snow_sublimation_total``, ``seb_snow_melt_total``). They are
filled from the coarse level on a new level and averaged down. With ``erf.radiation.v >= 2``
each step logs the column means and the largest column residual. ``seb_rain_total`` counts the
rain only; the water the snow returned is ``seb_snow_melt_total`` plus
``seb_snow_sublimation_total``, and the column water budget above holds with that water added
to the rain.

**Limits.** Without ``seb_snow_ageing_enable`` (below) this is the simple ISBA routine, not
the new scheme of DRM95 Sec. 2.2:

- the snow has no density, depth, heat capacity or thermal conductivity of its own, and its
  albedo does not age, unless ``seb_snow_ageing_enable`` is set;
- the surface layer's moisture flux is computed as over soil, so the saturation over ice and
  the latent heat :math:`L_s` do not enter :math:`E` itself; only the surface heat sink
  :math:`L_f E_n` above is added;
- :math:`E` is the balance's evaporation, so it carries the soil's moisture availability
  and, with ``seb_vegetation_type``, the canopy resistance: snow over a soil at or below
  wilting does not sublimate, unless ``seb_snow_direct_sublimation`` is set;
- a downward :math:`E` (dew, frost) goes to the soil, also under full cover;
- the longwave emissivity is unchanged by snow, and the surface roughness too unless
  ``seb_snow_roughness`` is set;
- with ``seb_vegetation_type`` the snow covers the canopy as it covers the ground. The
  masking of the snow by tall vegetation (DRM95 Eqs. 20-22, their new scheme) is not used,
  so the albedo of a snow-covered forest is too high: DRM95 Sec. 2.1 names the missing
  masking, and their Sec. 3.4 shows its effect on a forest site. The roughness of
  ``seb_snow_roughness`` has no masking either: a forest of :math:`z_0` = 1 m takes 0.22 m
  under 50 kg m\ :sup:`-2` of snow. The split :math:`E_n = p_{ng} E` is this code's choice
  with vegetation as on bare ground. The canopy resistance stays in the latent heat flux of the snow-covered part, and
  the root-zone moisture limits it as it limits the snow-free part;
- the snow roughness is not applied on a level where the balance does not run (a WARNING
  names the level), in the coarse-fine ghost columns of a finer level, or to the per-column
  roughness of ``erf.most.roughness_file_name`` (stops at start-up);
- a checkpoint holds the surface layer's roughness, with the snow in it. A restart with
  ``seb_snow_enable`` forms the land roughness again from the inputs, with the checkpoint's
  snow when ``seb_snow_roughness`` is set and without it otherwise. A restart that turns
  ``seb_snow_enable`` itself off after a run with ``seb_snow_roughness`` keeps the
  checkpoint's roughness;
- a building footprint holds the initial snow until the first step removes it, and the
  roughness there follows it for that step;
- with ``seb_snow_roughness`` each step sets the roughness on each level again and checks it
  against the reference height (one reduction over the ranks per level and step);
- without ``seb_soil_freezing_enable`` (`Force-Restore Soil Ice`_) the soil does not freeze,
  so melt water that enters a soil below freezing stays liquid;
- a land-surface model (SLM, Noah-MP) owns the surface and stops the run with the snow layer;
- no snow lies on a building footprint: the albedo there is the snow-free one, and the first
  step takes the initial cover off ``seb_snow_swe``.
  The building faces (IBSEB) see the snow only through the ground albedo they are handed;
- snowfall of a step in which the balance did not run (the first step of a new level) is
  carried to the next step, and is lost if a regrid or a restart comes between the two, as
  the hydrology's rain is;
- in single precision, a change of :math:`W_n` in one step below the resolution of a deep
  pack (about 3 x 10\ :sup:`-5` kg m\ :sup:`-2` at 500 kg m\ :sup:`-2`) is not taken. Melt
  heat then stays in :math:`T_s` until it is large enough; snowfall that small is dropped.

The lower bound ``seb_prognostic_t_min_k`` of the balance must be at or below 273.16 K with the
snow layer, or the run stops at start-up: a higher bound would hold a snow-covered surface
above the melting point.

**Snow density, albedo and heat capacity** (DRM95 Sec. 2.2), with
``erf.radiation.seb_snow_ageing_enable`` (default off; it needs ``seb_snow_enable``). The
constant albedo 0.70 is too dark for new snow and too bright for old snow, and a surface with
the heat capacity of soil does not show the strong daily cycle of a surface of new snow. With
this input the layer carries three more fields per column: the snow density
:math:`\rho_n` [kg m\ :sup:`-3`], the snow albedo :math:`\alpha_n`, and the snowfall since the
albedo was last refreshed. ``seb_snow_albedo`` is then the albedo of the snow at the start, and
``seb_snow_initial_density_kg_m3`` its density.

*Density* (DRM95 Eq. 13). A pack that is there at the end of a step settles,

.. math::

   \rho_n(t + \Delta t) = \left(\rho_n(t) - \rho_{\max}\right)
       \exp\!\left(-\tau_f \frac{\Delta t}{\tau_1}\right) + \rho_{\max},

with :math:`\rho_{\max}` = ``seb_snow_density_max_kg_m3`` (300), :math:`\tau_f = 0.24` and
:math:`\tau_1 = 86400` s: an e-folding time of about 4 days. New snow has
:math:`\rho_{\min}` = ``seb_snow_density_min_kg_m3`` (100). After a snowfall :math:`\Delta W`
onto a pack :math:`W_n` the density is, in the paper's words, the weighted average of the
previous density and that of new snow; the paper does not name the weights, and here they are
the two masses:

.. math::

   \rho_n \leftarrow \frac{W_n\,\rho_n + \Delta W\,\rho_{\min}}{W_n + \Delta W}.

*Albedo* (DRM95 Eqs. 18-19), with :math:`T_s` the surface temperature the step leaves:

.. math::

   \alpha_n(t + \Delta t) =
   \begin{cases}
     \max\!\left(\alpha_{\min},\; \alpha_n(t) - \tau_a \dfrac{\Delta t}{\tau_1}\right),
        & T_s < T_{00}, \\[2ex]
     \left(\alpha_n(t) - \alpha_{\min}\right)
        \exp\!\left(-\tau_f \dfrac{\Delta t}{\tau_1}\right) + \alpha_{\min},
        & T_s \ge T_{00},
   \end{cases}

with :math:`\tau_a = 0.008`, :math:`\alpha_{\min}` = ``seb_snow_albedo_min`` (0.50) and
:math:`\alpha_{\max}` = ``seb_snow_albedo_max`` (0.85). Cold snow darkens slowly (0.008 per
day); melting snow darkens fast. DRM95 Eq. 19 is printed with a positive exponent, which would
make the albedo grow; the text calls it an exponential decrease, so the exponent is negative
here, as in their Eq. 13. The albedo of the column is DRM95 Eq. 8 above with this
:math:`\alpha_n`.

*Refresh.* DRM95 Sec. 2.2.2: "A snowfall refreshes the albedo back to 0.85 when it exceeds the
threshold value of 10 mm". The paper gives no period for the 10 mm, and a model step of a few
seconds never holds that much. Here each column sums its snowfall since the last refresh; when
the sum reaches ``seb_snow_refresh_swe_kg_m2`` (10 kg m\ :sup:`-2`) the albedo returns
to :math:`\alpha_{\max}` and the sum to zero. The sum does not decay between snowfalls. A column
that loses all its snow returns to :math:`\rho_{\min}`, :math:`\alpha_{\max}` and a zero sum,
so the next snow on it is new snow.

*Heat capacity* (DRM95 Sec. 2.2.1, Eqs. 14-17). The volumetric heat capacity and the thermal
conductivity of the snow follow its density,

.. math::

   c_n = c_i\,\frac{\rho_n}{\rho_i},
   \qquad
   \lambda_n = \lambda_i \left(\frac{\rho_n}{\rho_w}\right)^{1.88},

with :math:`\lambda_i = 2.22` W m\ :sup:`-1` K\ :sup:`-1` and :math:`\rho_w = 1000`
kg m\ :sup:`-3`. DRM95 gives no value for the heat capacity :math:`c_i` and the density
:math:`\rho_i` of ice; they are those of Boone et al. (2000, Table 1), 2106
J kg\ :sup:`-1` K\ :sup:`-1` times 900 kg m\ :sup:`-3`, as in `Force-Restore Soil Ice`_. The
snow thermal coefficient of DRM95 Eq. 15 is

.. math::

   C_n = 2 \left(\frac{\pi}{\lambda_n\,c_n\,\tau}\right)^{1/2},

with :math:`\tau` = ``seb_restore_timescale_s`` (one day by default, the paper's
:math:`\tau_1`). Its inverse is the heat capacity of the snow the daily wave reaches: 6.5 x
10\ :sup:`3` J m\ :sup:`-2` K\ :sup:`-1` at 100 kg m\ :sup:`-3` and 3.2 x 10\ :sup:`4` at 300,
against the default :math:`C_s` of 2 x 10\ :sup:`4`. DRM95 Eq. 16 forms the total coefficient
from those of the soil, the snow and the canopy with the snow fraction of their Eq. 17,

.. math::

   \frac{1}{C_t} = \frac{(1 - veg)(1 - p_{nc})}{C_g} + \frac{(1 - veg)\,p_{nc}}{C_n}
                   + \frac{veg}{C_v},
   \qquad
   p_{nc} = \min\!\left(1, \frac{W_n}{W_1}\right),

with :math:`W_1` = ``seb_snow_thermal_swe_kg_m2`` (70 kg m\ :sup:`-2`). The balance holds one
heat capacity :math:`C_s` for the soil and the canopy, so the heat capacity of the surface with
snow is

.. math::

   C = C_s + (1 - veg)\,p_{nc}\left(\frac{1}{C_n} - C_s\right),

with :math:`veg` the vegetation fraction of the column (zero without
``seb_vegetation_type``). The balance, the heat of sublimation and the melt of a step all use
this :math:`C`, formed from :math:`W_n` and :math:`\rho_n` at the start of the step. The
``seb_ground_heat_flux`` output uses it too.

*Melt* (DRM95 Eq. 24 without vegetation). Where snow lies and :math:`T_s^* > T_{00}`,

.. math::

   F_n\,\Delta t = \min\!\left(\frac{p_{nc}\,(T_s^* - T_{00})}{C_n\,L_f},\; W_n'\right),
   \qquad
   T_s = T_s^* - \frac{L_f\,F_n\,\Delta t}{C}.

**What this does:** only the part :math:`p_{nc}/C_n` of the heat above the melting point melts
snow; the rest, :math:`(1 - p_{nc})\,C_s` on bare ground, warms the surface. The surface can
then be above :math:`T_{00}` with snow on the ground, which DRM95 Eq. 12 does not allow. Under
70 kg m\ :sup:`-2` or more of snow on bare ground all the heat melts snow and the surface stays
at :math:`T_{00}`, as before. With vegetation the same form is used, with the heat of the melt
at most :math:`C\,(T_s^* - T_{00})` so that the melt does not take the surface below
:math:`T_{00}`.

**New snow on warm ground.** :math:`p_{nc}` and :math:`C` are those of the start of the
step. Snow that falls on a column without snow and above :math:`T_{00}` therefore does not
melt in the step it lands in; it melts from the next step on.

**The last snow.** For :math:`W_n < W_1` the melt of a step is a fraction of the pack
(:math:`p_{nc} = W_n/W_1`), so Eq. 24 alone thins a pack without end. A melting pack that a
step would leave with less than 10\ :sup:`-6` kg m\ :sup:`-2` melts whole in that step, with
its heat (at most 0.34 J m\ :sup:`-2`) taken from the surface where the surface holds it
above :math:`T_{00}`. This is a choice of this code, not of the paper.

**Time step.** DRM95 Eq. 24 gives the melt of one step from the temperature excess of that
step, whatever the step length: each step melts with the fraction :math:`p_{nc}/(C_n C)` of
the heat above :math:`T_{00}`. A run with a step of seconds applies that fraction many more
times per hour than the paper's runs did, so a pack that keeps receiving heat holds the surface
closer to :math:`T_{00}` than in the paper, and the melt per hour approaches that of Eq. 12.
The scheme is used as published; this dependence on the step is part of it.

The three fields are checkpointed with the snow (file ``TwoStream_SnowAge`` of each level), are
filled from the coarse level on a new level and averaged down, and the density and the albedo
are 2D plotfile fields (``seb_snow_density``, ``seb_snow_albedo``; ``seb_albedo`` is the albedo
of the column with its snow). A restart with the input from a checkpoint written without it
gives the checkpoint's snow the density and the albedo of the inputs
(``seb_snow_initial_density_kg_m3``, ``seb_snow_albedo``), whatever
``seb_snow_initial_swe_kg_m2`` is, and prints a note with the two values. A
column without snow, a building footprint and a water column hold the values of new snow
(:math:`\rho_{min}`, :math:`\alpha_{max}`), also at the start of a run without snow.

A step that finds snow with a density or an albedo outside its two bounds, or a non-finite
value, stops the run. This happens on a restart with narrower bounds than the checkpoint was
written with. A value within rounding of a bound (the mean over fine columns can leave one
there) is set on the bound. A restart with a smaller ``seb_snow_refresh_swe_kg_m2`` than the
snowfall a column has counted refreshes that column's albedo at its next snowfall.

**Single precision.** The density and the albedo of Eq. 19 are advanced as increments and keep
their rate at any step. The decrease of Eq. 18 in one step is :math:`9.3\times10^{-8}\,\Delta t`
against a resolution of :math:`6\times10^{-8}` of the albedo: in single precision a step below
about 1 s ages the cold albedo at a wrong rate (29 % fast at 1 s) and a step below about 0.3 s
does not age it. Double precision, the default, has no such limit.

Limits of this part:

- without ``seb_snow_canopy_masking`` (below) the masking of the snow by the canopy (DRM95
  Eqs. 20-22) and the snow temperature under a canopy (DRM95 Eq. 23) are not used. With
  ``seb_vegetation_type`` the albedo then treats the snow as covering the canopy, and the
  melt uses the surface temperature. The heat capacity uses the vegetation fraction without
  snow, where DRM95 Eq. 21 reduces it as snow covers the canopy: a canopy over 0.9 of a
  column keeps 0.9 of :math:`C_s` under deep snow;
- a smaller heat capacity shortens the largest stable step of the explicit balance, and
  there is no check of it. With :math:`\lambda` the decrease of the net surface heating per
  kelvin of :math:`T_s` [W m\ :sup:`-2` K\ :sup:`-1`], :math:`T_s` oscillates for
  :math:`\Delta t > 1/(\lambda/C + 2\pi/\tau)` and grows for twice that. New snow on bare
  ground has about a third of the default :math:`C_s`: for :math:`\lambda = 100` the first
  limit is 65 s with 70 kg m\ :sup:`-2` of new snow against 197 s for
  :math:`C_s = 2\times10^4`. A coarse run can have a longer step than that (about 70 s at
  12 km). The first level-0 step prints a warning when it is above this estimate, taken
  with :math:`\lambda = 100` W m\ :sup:`-2` K\ :sup:`-1` and the density of new snow; the
  run goes on;
- the density is averaged between levels as it is, not weighted by the snow mass;
- the cover fractions keep the snow water equivalent as their measure. The snow depth
  :math:`W_n/\rho_n` is not used (in DRM95 it enters only the canopy masking, below);
- the longwave emissivity is unchanged by snow.

**Masking of the snow by the canopy** (DRM95 Sec. 2.2.2-2.2.3, Eqs. 20-23), with
``erf.radiation.seb_snow_canopy_masking`` (default off; it needs ``seb_snow_ageing_enable``,
for the snow depth, ``seb_deep_prognostic_enable``, for the deep temperature of Eq. 23, and
``seb_vegetation_type``, for a canopy).

**Why:** without it the snow covers a forest as it covers the ground. A forest under
50 kg m\ :sup:`-2` of snow then takes nearly the snow albedo, and it melts its snow with the
temperature of the tree tops. DRM95 Sec. 2.1 names both as limits of their old scheme.

*Snow on the canopy* (DRM95 Eq. 20, from Pitman et al. 1991). The snow covers the canopy by

.. math::

   p_{nv} = \frac{h_n}{h_n + 5\,z_0},
   \qquad
   h_n = \frac{W_n}{\rho_n},

with :math:`h_n` the snow depth [m] and :math:`z_0` the roughness length of the vegetation
[m]. Here :math:`z_0` is ``Z0MVT`` of the column's land-use category in the Noah-MP table
(``seb_vegetation_type``, or the category of each column with
``seb_vegetation_type_from_file``): 1.09 m for an evergreen needleleaf forest, 0.12 m for
grassland. It is not the roughness length of the surface layer (``erf.most.z0``).

*Apparent vegetation fraction* (DRM95 Eq. 21):

.. math::

   veg = veg_0\,(1 - p_{nv}),

with :math:`veg_0` the snow-free vegetation fraction of the column
(``seb_vegetation_fraction``). DRM95 uses this :math:`veg` in the heat capacity of their
Eq. 16 (:math:`C` above), in the albedo and in the snow temperature below. The balance and the snow
step form it from :math:`W_n` and :math:`\rho_n` at the start of the step.

*Albedo* (DRM95 Eq. 22):

.. math::

   \alpha_t = (1 - veg)(1 - p_{ng})\,\alpha_g + (1 - veg)\,p_{ng}\,\alpha_n + veg\,\alpha_v.

The balance holds one snow-free albedo per column, so here
:math:`\alpha_g = \alpha_v` = the snow-free albedo, as Eq. 16 takes one heat capacity for the
soil and the canopy. **What this does:** the part of the canopy that stands above the snow
keeps its snow-free albedo. 50 kg m\ :sup:`-2` of snow of 250 kg m\ :sup:`-3` under a forest
over 0.8 of a column with :math:`z_0` = 1.09 m gives :math:`veg` = 0.77, and an albedo of 0.27
instead of 0.69 for a snow-free albedo of 0.15 and a snow albedo of 0.80. Without vegetation,
or under snow that buries the canopy (:math:`veg = 0`), the albedo is that of Eq. 8.

*Snow temperature under a canopy* (DRM95 Eq. 23). DRM95 take the daily mean surface
temperature as closer to that of the snow under trees than the instantaneous :math:`T_s^*`,
which belongs to the tree tops:

.. math::

   T_n = (1 - veg)\,T_s^* + veg\,T_p,

with :math:`T_p` the deep temperature of the balance (``seb_t_deep``, the restoring
temperature of the force-restore method) at the start of the step. DRM95's :math:`T_p` is
the prognostic daily mean of ISBA. Here it is the deep temperature of
``seb_deep_prognostic_enable``, which relaxes toward :math:`T_s` over
``seb_restore_timescale_s``. **Why the masking needs it:** without the deep reservoir the
deep temperature is ``seb_t_deep_default`` (300 K by default) at every step, and the snow
under a canopy would melt faster than without the masking. The run stops instead. The melt
of Eq. 24 uses :math:`T_n`,

.. math::

   F_n\,\Delta t = \min\!\left(\frac{\min\!\left(p_{nc}\,(T_n - T_{00}) / C_n,\;
                     C\,(T_s^* - T_{00})\right)}{L_f},\; W_n'\right),
   \qquad
   T_s = T_s^* - \frac{L_f\,F_n\,\Delta t}{C},

where snow lies, :math:`T_n > T_{00}` and :math:`T_s^* > T_{00}`. DRM95 does not say where
the heat of this melt comes from. Here, as without the canopy, it comes from the surface and is
at most the heat the surface holds above :math:`T_{00}`. So a warm deep soil under a surface
below :math:`T_{00}` melts no snow, a cold deep soil delays the melt under a canopy, and the
melt takes no more heat than the surface holds above :math:`T_{00}` (the rule that melts the
last 10\ :sup:`-6` kg m\ :sup:`-2` whole can add up to :math:`L_f \times 10^{-6}`
J m\ :sup:`-2`). Without vegetation :math:`T_n = T_s^*` and the melt is the one above.

Limits of this part:

- the evaporation keeps the snow-free vegetation fraction :math:`veg_0`: the canopy's latent
  heat flux is not reduced as snow covers the canopy, unless
  ``seb_snow_direct_sublimation`` is set, which gives the evaporation the apparent fraction;
- the canopy factor of the soil ice (Boone et al. 2000) keeps :math:`veg_0`;
- the heat of the melt under the canopy, :math:`veg\,p_{nc}(T_p - T_{00})/C_n`, comes from
  the surface, which includes the canopy's share of :math:`C`, not from the deep soil;
- the roughness length of ``seb_snow_roughness`` (Eqs. 9-10) has no masking: it uses the
  surface layer's :math:`z_0` and :math:`p_{nz0}`, not :math:`p_{nv}`;
- :math:`z_0` of a column is the table's ``Z0MVT``; there is no input to set it apart from
  the land-use category;
- the vegetation fraction and :math:`z_0` come from the field that the surface layer forms
  before the radiation of each step. A plotfile written before the first radiation call
  shows the snow-free albedo, with or without the input;
- the apparent vegetation fraction is not a plotfile variable.

References: Douville, H., J.-F. Royer and J.-F. Mahfouf, 1995, Climate Dynamics, 12, 21-35.
Boone, A., V. Masson, T. Meyers and J. Noilhan, 2000, J. Appl. Meteor., 39, 1544-1569 (the
heat capacity and the density of ice). Pitman, A. J., Z.-L. Yang, J. G. Cogley and
A. Henderson-Sellers, 1991, BMRC Research Report 32 (Eq. 20, as DRM95 cite it).

.. _sec:TwoStreamForceRestoreSoilIce:

Force-Restore Soil Ice
----------------------

``erf.radiation.seb_soil_freezing_enable`` lets the water of the force-restore soil freeze and
melt (``ERF_ForceRestoreSoilIce.H``). It is the soil-ice scheme of ISBA as described by Boone,
Masson, Meyers and Noilhan (2000, "B00"), Sec. 3a. It needs ``seb_deep_prognostic_enable``, a
porosity above 0.01, ``seb_prognostic_t_min_k`` at or below 273.16,
``seb_prognostic_t_max_k`` at or above 273.16, ``seb_prognostic_q_min`` at or below 0.01 and
``seb_prognostic_q_max`` at or above the porosity; the run stops at start-up otherwise. It
also stops with ``seb_soil_type_from_file``: the ice is capped by, and its rates use, the one
porosity of the run (``seb_soil_porosity`` or that of ``seb_soil_type``), while the
soil-water factor would scale the porosity of each column's soil type. Without
the input the soil holds no ice and results do not change.

**Why:** without it the soil water stays liquid below the freezing point. The latent heat of
fusion is then missing from the surface energy balance, so a soil that crosses 273.16 K
cools and warms too fast, and melt water or rain entering a frozen soil is stored as if the
pores were open.

**State.** Two ice contents, in volume of liquid water equivalent per volume of soil:
:math:`w_{sf}` in the surface layer of depth :math:`d_s` (``seb_moisture_layer_depth_m``) and
:math:`w_{pf}` in the layer below it, of depth :math:`d_2 - d_s`
(:math:`d_2` = ``seb_deep_layer_depth_m``). They start from ``seb_soil_ice_sfc_default`` and
``seb_soil_ice_deep_default`` on every column; a water column loses its ice at the first
step. The liquid contents stay
:math:`q_s` and :math:`q_{\text{deep}}` of the hydrology above.

**Phase change** (B00 Eqs. 9-10, with 8). With :math:`T_f` = 273.16 K, the mass frozen less
the mass melted per unit area and time is, in the surface layer,

.. math::

   F_s = \frac{1 - p_{ng}}{\tau_i}
   \begin{cases}
   \min\!\left[\dfrac{K_s\,\epsilon_{sf}\,(T_f - T_s)}{C_I L_f},\;
               \rho_w d_s\,(q_s - w_{\min})\right], & T_s < T_f,\\[2ex]
   -\min\!\left[\dfrac{K_s\,\epsilon_{sm}\,(T_s - T_f)}{C_I L_f},\;
               \rho_w d_s\,w_{sf}\right], & T_s > T_f,
   \end{cases}

and in the layer below it

.. math::

   F_p = \frac{1 - p_{ng}}{\tau_i}
   \begin{cases}
   \delta_{pf}\,\min\!\left[\dfrac{\epsilon_{pf}\,(T_f - T_{\text{deep}})}{C_I L_f},\;
               \rho_w (d_2 - d_s)\,(q_{\text{deep}} - w_{\min})\right], & T_{\text{deep}} < T_f,\\[2ex]
   -\min\!\left[\dfrac{\epsilon_{pm}\,(T_{\text{deep}} - T_f)}{C_I L_f},\;
               \rho_w (d_2 - d_s)\,w_{pf}\right], & T_{\text{deep}} > T_f,
   \end{cases}

where

- :math:`\tau_i` = 3300 s is the time scale of the phase change and :math:`w_{\min}` = 0.01
  the liquid water content that never freezes (B00 Sec. 3a);
- :math:`L_f` = 3.337 x 10\ :sup:`5` J kg\ :sup:`-1` is the latent heat of fusion and
  :math:`\rho_w` = 1000 kg m\ :sup:`-3` the density of water;
- :math:`\epsilon_{jf} = (w_j - w_{\min})/w_{\text{sat}}` and
  :math:`\epsilon_{jm} = w_{jf}/(w_{\text{sat}} - w_{\min})`, each between 0 and 1, are the
  fractions of water that can freeze and of ice that can melt (B00 Eq. 12), with
  :math:`w_{\text{sat}}` the porosity and :math:`w_j` the liquid content of the layer;
- :math:`C_I = 2\sqrt{\pi/(\lambda_i c_i \rho_i \tau)}` is the thermal coefficient of ice
  (B00 Eq. B3) with :math:`\lambda_i` = 2.22 W m\ :sup:`-1` K\ :sup:`-1`, :math:`c_i` = 2106
  J kg\ :sup:`-1` K\ :sup:`-1`, :math:`\rho_i` = 900 kg m\ :sup:`-3` (B00 Table 1) and
  :math:`\tau` = ``seb_restore_timescale_s``: :math:`1/C_I` = 1.70 x 10\ :sup:`5`
  J m\ :sup:`-2` K\ :sup:`-1` for one day;
- :math:`K_s = (1 - \text{veg}/K_2)(1 - \text{LAI}/K_3)` with :math:`K_2` = 5 and
  :math:`K_3` = 30 is the insulation by the canopy (B00 Eq. 11), 1 on bare ground, with the
  column's vegetation fraction and ``seb_leaf_area_index``;
- :math:`p_{ng} = W_n/(W_n + W_{crn})` is the snow cover fraction of the snow layer above
  (zero without ``seb_snow_enable``), from the snow at the start of the step, as the
  balance's heat capacity and albedo; snow that falls or melts out in a step acts from the
  next step on. This lag of one step is as large as that of the snow after the step, with
  the other sign: a 5 kg m\ :sup:`-2` pack melting 20 mm a day moves the snow-free fraction
  by 5 x 10\ :sup:`-4` in a 60 s step, 3 % in a 3600 s step;
- :math:`\delta_{pf}` is 1 while the ice of the lower layer is shallower than the depth the
  daily temperature wave reaches and 0 beyond it (B00 Eqs. 13-15):

.. math::

   \delta_{pf} = \begin{cases} 1, & z_f < z_{f\max},\\ 0, & z_f \ge z_{f\max}, \end{cases}
   \qquad
   z_f = d_2\,\frac{w_{pf}}{w_{pf} + q_{\text{deep}}},
   \qquad
   z_{f\max} = \frac{4\,C_s}{c_g},

with :math:`C_s` = ``seb_surface_heat_capacity`` and :math:`c_g` the volumetric heat capacity
of the soil at its liquid content (the soil's solids at 2 x 10\ :sup:`6`, water at 4.188 x
10\ :sup:`6` J m\ :sup:`-3` K\ :sup:`-1`).

**Water and heat** (B00 Eqs. 1-2 and 4-7). The phase change moves water between liquid and
ice in each layer and puts its latent heat in that layer's temperature:

.. math::

   \rho_w d_s \frac{dw_{sf}}{dt} = F_s, \qquad
   \rho_w d_s \frac{dq_s}{dt} = \dots - F_s, \qquad
   C_T \frac{dT_s}{dt} = \dots + L_f F_s,

.. math::

   \rho_w (d_2 - d_s) \frac{dw_{pf}}{dt} = F_p, \qquad
   \rho_w d_2 \frac{dq_{\text{deep}}}{dt} = \dots - F_p, \qquad
   C_s \frac{dT_{\text{deep}}}{dt} = \dots + L_f F_p,

where the dots stand for the terms of the balance and the hydrology above. The ice is
bounded by :math:`0 \le w_{jf} \le w_{\text{sat}} - w_{\min}`. :math:`C_T` is the heat
capacity of the surface that the balance uses in the same step: :math:`C_s`, or with
``seb_snow_ageing_enable`` the heat capacity :math:`C` of the surface with snow (DRM95
Eq. 16, above), formed from the snow at the start of the step.

**Why** :math:`C_T` **for the surface layer:** B00 Eq. (1) takes the latent heat of the
surface ice with the total coefficient :math:`C_T^{*}` of the surface, the one the net
radiation and the turbulent fluxes use, and Eq. (2) takes that of the lower layer with the
soil's :math:`C_G^{*}`. With one :math:`C_T` the freezing and the balance hold the same heat
for one surface temperature. Under 5 kg m\ :sup:`-2` of new snow (density 100 kg m\ :sup:`-3`)
on bare ground, :math:`C_T` is 1.90 x 10\ :sup:`4` J m\ :sup:`-2` K\ :sup:`-1` for the
default :math:`C_s` of 2 x 10\ :sup:`4`.

**What this does:** freezing releases heat and holds a cooling soil near 273.16 K; melting
takes heat and holds a warming soil there. For :math:`C_s` = 2 x 10\ :sup:`4`
J m\ :sup:`-2` K\ :sup:`-1`, a porosity of 0.45 and a soil 8 K below :math:`T_f` with a water
content of 0.30, the surface layer freezes 8 x 10\ :sup:`-4` kg m\ :sup:`-2` s\ :sup:`-1`,
which is 266 W m\ :sup:`-2` of latent heat.

**Time integration.** While the first argument of a minimum applies, the layer's temperature
relaxes toward :math:`T_f` at the rate
:math:`r = (1 - p_{ng}) K_s\,\epsilon/(\tau_i C_I C)`, with :math:`C = C_T` for the surface
layer and :math:`C_s` for the lower layer and :math:`\epsilon` held at its
value at the start of the step. The step integrates this exactly,

.. math::

   T^{n+1} - T_f = (T^{*} - T_f)\,e^{-r\,\Delta t},

with :math:`T^{*}` the temperature after the balance and the snow layer, and the second
argument becomes the fraction :math:`1 - e^{-(1 - p_{ng})\Delta t/\tau_i}` of the water
(ice) there is.

**Why exact relaxation:** :math:`1/C_I` is 8.5 times the default :math:`C_s`, so one forward
Euler step of the rate above moves the temperature past :math:`T_f` for
:math:`\Delta t` above about 600 s in the example above (390 s for
:math:`\epsilon = 1`), and the phase change would then reverse each step. The
exact form cannot pass :math:`T_f` for any step. For :math:`r\,\Delta t \ll 1` and
:math:`\Delta t \ll \tau_i` it is B00's rate times :math:`\Delta t`. Since
:math:`\epsilon` is held over the step while the water freezes, a long step moves a little
more than B00's equations integrated together: 0.1 % or less for steps up to 60 s, 3 % for
3600 s with :math:`C_s` = 1.2 x 10\ :sup:`5` J m\ :sup:`-2` K\ :sup:`-1`, and up to 29 % for
a step of one day with :math:`C_s` = 10\ :sup:`6`.

The soil ice runs after the balance and the snow layer and before the hydrology, on the land
columns outside building footprints. A water column holds no soil ice after the first step.
The ground that RRTMGP drives (`RRTMGP as the radiation of the ground`_) takes the same
step; no test of this change runs it.

**Pore space** (B00 Eqs. 16-17). Ice takes pore space from liquid water. Each layer's
porosity, and the field capacity and wilting point with it, become

.. math::

   w_{\text{sat}}^{*} = w_{\text{sat}} - w_{jf}, \qquad
   w_{fc}^{*} = w_{fc}\,\frac{w_{\text{sat}}^{*}}{w_{\text{sat}}}, \qquad
   w_{wilt}^{*} = w_{wilt}\,\frac{w_{\text{sat}}^{*}}{w_{\text{sat}}},

with :math:`w_{\min} \le w_{\text{sat}}^{*} \le w_{\text{sat}}`. The hydrology bounds
:math:`q_s` by :math:`w_{\text{sat}} - w_{sf}`: rain above it runs off, and other water above
it stays in the column, as without ice. :math:`q_{\text{deep}}` is the mean over the whole
column :math:`d_2`, and :math:`w_{pf}` the ice of the layer :math:`d_2 - d_s`, so the column
uses the ice per depth of :math:`d_2`:

.. math::

   w_{\text{sat},2}^{*} = w_{\text{sat}} - w_{pf}\,\frac{d_2 - d_s}{d_2}.

The column runs off above :math:`w_{\text{sat},2}^{*}` and drains toward
:math:`w_{fc}\,w_{\text{sat},2}^{*}/w_{\text{sat}}`. With this weight a saturated column
that freezes stays exactly full; with :math:`w_{\text{sat}} - w_{pf}` it would run off
:math:`d_s/(d_2 - d_s)` of the water it freezes. The
soil-water factor of the surface moisture, the bare-soil resistance and the pore-air
humidity use :math:`w_{wilt}^{*}`, :math:`w_{fc}^{*}` and :math:`w_{\text{sat}}^{*}` of the
surface layer.

**What is conserved:** each land column satisfies, to round-off, in one soil-ice step,

.. math::

   \rho_w d_s\,(\Delta q_s + \Delta w_{sf}) = 0, \qquad
   \rho_w \left[d_2\,\Delta q_{\text{deep}} + (d_2 - d_s)\,\Delta w_{pf}\right] = 0,

.. math::

   C_T\,\Delta T_s = L_f\,\rho_w d_s\,\Delta w_{sf}, \qquad
   C_s\,\Delta T_{\text{deep}} = L_f\,\rho_w (d_2 - d_s)\,\Delta w_{pf}.

The column water budget of the hydrology above holds with
:math:`-\rho_w (d_2 - d_s)\,\Delta w_{pf}` added to its right-hand side: the water of the
column is :math:`\rho_w [d_2\,q_{\text{deep}} + (d_2 - d_s)\,w_{pf}]`, which includes the
surface ice (see the limits). The two ice contents
and the running totals of the water frozen and the ice melted in each layer
[kg m\ :sup:`-2`] are checkpointed (a checkpoint without the soil ice starts it from the two
inputs and prints a note; a checkpoint with only one of the two soil-ice files stops the
run) and written to the 2D plotfile (``seb_soil_ice_sfc``, ``seb_soil_ice_deep``,
``seb_soil_freeze_sfc_total``, ``seb_soil_melt_sfc_total``, ``seb_soil_freeze_deep_total``,
``seb_soil_melt_deep_total``). They are filled from the coarse level on a new level and
averaged down. With ``erf.radiation.v >= 2`` each step logs the column means and the largest
column residuals.

**Limits.** This is the phase change of B00 Sec. 3a, not the whole of their scheme:

- soil ice does not sublimate (B00 Eq. 20): evaporation takes liquid water only, and it
  can take the liquid water below :math:`w_{\min}`;
- the lower layer freezes little at the default ``seb_surface_heat_capacity``: with
  :math:`C_s` = 2 x 10\ :sup:`4` J m\ :sup:`-2` K\ :sup:`-1`, :math:`z_{f\max}` is
  0.034 m, which a 1 m column with a water content of 0.30 reaches at
  :math:`w_{pf}` = 0.011. A :math:`C_s` of 1.2 x 10\ :sup:`5` gives 0.2 m;
- the coefficients of the force-restore equations do not change with ice (B00 appendix B:
  :math:`C_G^{*}`, :math:`C_1^{*}`, :math:`C_2^{*}`, :math:`w_{seq}^{*}`). The soil's heat
  capacity is the one input :math:`C_s`, so :math:`z_{f\max}` uses :math:`C_s` where B00
  Eq. (14) has :math:`1/C_G^{*}`, and the latent heat of the lower layer changes
  :math:`T_{\text{deep}}` through :math:`C_s` as B00 Eq. (2) does through :math:`C_G`;
- B00 Eq. (8) uses the snow fraction of the vegetation, :math:`p_{nc}`. The snow layer above
  has one cover fraction, :math:`p_{ng}`, which is used here;
- surface freezing takes its water from :math:`q_s` and leaves :math:`q_{\text{deep}}`
  unchanged, as B00 Eqs. (4)-(6) are written. :math:`q_{\text{deep}}` is the mean water
  content of the column, which contains the surface layer, so it counts the surface ice
  as liquid for as long as that ice exists. The restore term of :math:`q_s` refills a
  freezing surface layer from :math:`q_{\text{deep}}` without an ice factor (B00 Eq. B5 is
  not used), so over weeks of frost the surface layer can freeze more water than it held
  at the start, up to :math:`w_{\text{sat}} - w_{\min}`;
- the evaporation is not split between ice and liquid (B00 Eq. 20). With the wilting
  point and field capacity of Eq. (17), a surface layer that is nearly all ice has a
  soil-water factor near 1 and evaporates as a wet soil;
- :math:`K_s` uses the vegetation fraction the surface layer last formed
  (``seb_surface_layer_uses_moisture``); it is 1 where that has not been formed;
- a restart with ``seb_soil_freezing_enable = false`` from a checkpoint that holds soil
  ice drops the ice with the water it held, and prints a note;
- one porosity for the domain in the phase change and the hydrology
  (``seb_soil_porosity``, or that of ``seb_soil_type``). A soil type map
  (``seb_soil_type_from_file``) is refused at start-up: the soil-water factor would use
  each column's own porosity, which the ice could exceed;
- a level on which the balance does not run (`Nests on the ground`_) keeps the ice it was
  filled with, and the soil-water factor there uses it;
- ``seb_init_soil_moisture_from_file`` reads the total soil water (``SMOIS``), not the
  liquid part (``SH2O``): the soil then starts with all of it liquid, and the ice from the
  two inputs. The start-up check of ice plus liquid water against the porosity is made on
  the default values only and is skipped with this input; a column that starts above its
  pore space is brought back by the hydrology's bounds in the first step;
- under snow, the hydrology returns the snow's melt water and sublimation to :math:`q_s`
  after the soil ice of the same step;
- a building footprint keeps its initial ice;
- in single precision a change of an ice content below its resolution is not taken; the
  liquid water and the temperature are then not changed either;
- a land-surface model (SLM, Noah-MP) owns the surface and stops the run with the deep
  reservoir this needs.

Reference: Boone, A., V. Masson, T. Meyers and J. Noilhan, 2000, J. Appl. Meteor., 39,
1544-1569.

.. _sec:TwoStreamSurfaceMaps:

Albedo and Emissivity per Column from a File
----------------------------------------------

Without a land-surface model the ground of every column has one shortwave albedo
:math:`\alpha_g` (``surface_albedo_sw``) and one longwave emissivity
:math:`\epsilon_{\text{lw}}` (``surface_emissivity_lw``). Two inputs replace them, each on
its own, with a field of the ``wrfinput`` file
(:ref:`subsec:wrfinput-surface-fields`):

.. list-table::
   :header-rows: 1
   :widths: 40 20 40

   * - Input (``erf.radiation.``)
     - Field of the file
     - Replaces
   * - ``seb_albedo_from_file``
     - ``ALBBCK``, else ``ALBEDO``
     - ``surface_albedo_sw``
   * - ``seb_emissivity_from_file``
     - ``EMISS``
     - ``surface_emissivity_lw``

**What changes.** Nothing in the equations: the column sweep and the balance read
:math:`\alpha_g(x, y)` and :math:`\epsilon_{\text{lw}}(x, y)` where they read the two
numbers. At the ground of a column

.. math::

   S_{\text{net}} = S^\downarrow_{\text{dir}}\,(1 - \alpha_{\text{dir}})
                  + S^\downarrow_{\text{dif}}\,(1 - \alpha_{\text{dif}}), \qquad
   L_{\text{net}} = \epsilon_{\text{lw}}\,\bigl(L^\downarrow - \sigma T_s^4\bigr),

with :math:`S^\downarrow_{\text{dir}}` and :math:`S^\downarrow_{\text{dif}}` the direct and
diffuse shortwave that reach the ground [W m\ :sup:`-2`], :math:`L^\downarrow` the downward
longwave there [W m\ :sup:`-2`], :math:`\sigma` the Stefan-Boltzmann constant and
:math:`T_s` the skin temperature [K]. The file holds one broadband albedo, so
:math:`\alpha_{\text{dir}} = \alpha_{\text{dif}} = \alpha_g(x, y)` and
``surface_albedo_sw_diffuse`` cannot be given with ``seb_albedo_from_file``.
:math:`S_{\text{net}}` and :math:`L_{\text{net}}` are the outputs ``seb_sw_net`` and
``seb_lw_net``; the fields themselves are ``seb_albedo`` and ``seb_emissivity``.

**Which albedo.** ``ALBBCK`` is the snow-free (background) albedo and ``ALBEDO`` the albedo
of the file's time, which includes the snow on the ground then. ``ALBBCK`` is taken when the
file holds it, and ``ALBEDO`` otherwise; the log names the one taken. With the snow layer
(:ref:`sec:TwoStreamForceRestoreSnow`) the field is the :math:`\alpha_g` the snow albedo is
blended onto, per column, and the file must hold ``ALBBCK``: with ``ALBEDO`` the snow of
the file's time would be counted twice.

**Where.** Every column, land and water. The sweep runs over water too, and the file's
fields hold a water albedo and emissivity there. Building footprints (IBSEB) keep the
file's value as they kept the input's.

**Levels and time.** The fields are data of the initial time and do not evolve. A finer
level with a ``wrfinput`` file of its own takes that file's fields. A level without one,
also one made or moved by a regrid, takes the value of the coarser column it lies in. The
fields are not averaged down from a finer level. The checkpoint holds them, and a restart
takes them from there, so the input must stay set on the restart.

**Limits.**

- A ``wrfinput`` file written by ``real.exe`` holds ``ALBBCK`` and no ``EMISS``; ``EMISS``
  is in ``wrfout`` files.
- A field with a value outside [0, 1], or one that does not cover every column, is not held
  (:ref:`subsec:wrfinput-surface-fields`), and the run then stops at start-up with a message that names
  the input. When ``ALBBCK`` is not held and ``ALBEDO`` is, ``ALBEDO`` is taken, also when
  ``ALBBCK`` is in the file with a value outside [0, 1]. The choice is made level by level,
  so a nest whose file has no ``ALBBCK`` can hold ``ALBEDO`` over a parent that holds
  ``ALBBCK``; the log line of each level names the field, and a WARNING names the two
  levels when a level and the one below it hold different kinds.
- ERF takes the values of the file as they are. Adjustments another model makes to these
  fields when it starts are not made here.
- A level whose boxes do not span the column takes its radiation from its parent and does
  not sweep. On a nest on the ground whose balance runs (`Nests on the ground`_), the
  balance forms its net fluxes with the level's own ``seb_albedo`` and ``seb_emissivity``.
  On any other such level the two fields are held for output only (a NOTE says so).
- With ``sw_enabled = false`` the albedo has no effect, and with ``lw_enabled = false`` the
  emissivity has none.
- The analytic building modes of IBSEB keep their own ground albedo and emissivity inputs.
- A run that sets neither input still reads ``EMISS`` when the file has it and writes it to
  the checkpoint, as it does the other surface fields. An executable built before ``EMISS``
  was added does not know that entry of the checkpoint: it prints a warning and drops the
  surface fields of that checkpoint.
- With the snow layer, ``seb_albedo`` of a level made or moved by a regrid shows the file's
  snow-free albedo until the next radiation call, which writes the blend with the snow.
- Both inputs need ``seb_prognostic_enable`` and no land-surface, urban or surface model: the
  reader holds the fields only then.
- With ``seb_use_radiation_fluxes = false`` the balance takes its net fluxes from the
  ``seb_*_flux_default`` inputs, so the fields then act on the sweep (the heating rates and
  the upward fluxes) and not on the balance.
- The albedo does not depend on the season or on soil moisture. The direct beam's depends on
  the solar zenith angle with ``seb_albedo_sun_angle`` (:ref:`sec:TwoStreamGroundAlbedo`).

.. _sec:TwoStreamGroundAlbedo:

Albedo from the Soil Water and the Sun's Height
-----------------------------------------------

Two inputs, each on its own, let the snow-free albedo of the force-restore ground vary during
the run (``ERF_SEBSurfaceAlbedo.H``). Both are off by default, and the results are then
unchanged.

**Soil water**, ``erf.radiation.seb_albedo_saturated``. A wet soil is darker than a dry one.
When the input is given, the bare soil of each land column takes Noah-MP's soil albedo (He et
al. 2023, Eqs. 3.6.53-3.6.54),

.. math::

   \alpha_{\text{soil}} = \min\bigl(\alpha_{\text{sat}} + \max(0.11 - 0.40\,\theta,\; 0),\;
                          \alpha_{\text{dry}}\bigr),

with :math:`\theta` the water of the surface layer, liquid and frozen
[m\ :sup:`3` m\ :sup:`-3`], :math:`\alpha_{\text{sat}}` = ``seb_albedo_saturated`` the albedo of
the saturated soil and :math:`\alpha_{\text{dry}}` = ``surface_albedo_sw`` that of the dry one.
The snow-free albedo of the column is

.. math::

   \alpha_{\text{dif}} = f_v\,\alpha_{\text{dry}} + (1 - f_v)\,\alpha_{\text{soil}},

with :math:`f_v` the vegetated fraction (``seb_vegetation_type``; 0 without it): the vegetation
keeps ``surface_albedo_sw``. The soil water is that at the start of the step.

The inner :math:`\max` is in Noah-MP's code and not in the technical note. The albedo is
:math:`\alpha_{\text{sat}}` from :math:`\theta = 0.275` on, and at most
:math:`\alpha_{\text{sat}} + 0.11`, so a larger ``surface_albedo_sw`` is not reached by bare soil;
a NOTE says so. Noah-MP takes a pair of values per soil color and band. The
mean of its visible and near-infrared values for soil color 4 is
:math:`\alpha_{\text{sat}} = 0.135` and :math:`\alpha_{\text{dry}} = 0.27`.

**Sun's height**, ``erf.radiation.seb_albedo_sun_angle = true``. Land reflects more of a low
sun's beam. The snow-free albedo above is then that for diffuse light, and the direct beam
takes (Yang et al. 2008, Eq. 14)

.. math::

   \alpha_{\text{dir}} = \min\left(\alpha_{\text{dif}}\,\frac{1 + 1.14}{1 + 1.48\,\mu},\; 1\right),

with :math:`\mu` the cosine of the solar zenith angle over the column, the one the sweep uses.
The ratio is 2.14 for a sun on the horizon, 1 at :math:`\mu = 0.77` (a zenith angle of 40
degrees) and 0.86 overhead. :math:`\alpha_{\text{dif}}` does not depend on the sun. The cap at 1
acts only where the file's map holds more than 0.467, and a WARNING at the start gives the number
of such land columns; ``surface_albedo_sw`` above 1/2.14 stops the run.

**In the balance.** The sweep takes both albedos at the ground, and the ground absorbs

.. math::

   S_{\text{net}} = (1 - \alpha_{\text{dir}})\,S^\downarrow_{\text{dir}}
                  + (1 - \alpha_{\text{dif}})\,S^\downarrow_{\text{dif}}.

The snow (:ref:`sec:TwoStreamForceRestoreSnow`) has one albedo and is blended onto both. The
canopy resistance takes the sum of the two, as buildings and the topographic correction leave
them. Where a canopy masks the snow (``seb_snow_canopy_masking``), :math:`\alpha_{\text{soil}}` and
:math:`\alpha_{\text{dry}}` enter Eq. 22 of the snow routine as the albedos of the ground and of the
canopy. The outputs are ``seb_albedo`` (:math:`\alpha_{\text{dif}}`) and
``seb_albedo_dir`` (:math:`\alpha_{\text{dir}}`), with the snow.

**Limits.**

- Both need ``seb_prognostic_enable``, ``seb_use_radiation_fluxes`` and, with the two-stream
  model, ``sw_enabled``, and no
  ``surface_albedo_sw_diffuse`` or land-surface model. ``seb_albedo_saturated`` cannot be used
  with ``seb_albedo_from_file``, whose climatology already holds the soil's usual water.
- ``seb_albedo_sun_angle`` needs the two-stream model. With RRTMGP the ground takes one albedo for
  the direct and the diffuse light; ``seb_albedo_saturated`` works with both.
- ``seb_albedo_sun_angle`` cannot be used with ``erf.slope_rad``: :math:`\mu` is the sun's height
  over level ground, not the angle at which the beam meets a slope. ``erf.topo_shading`` alone
  leaves the beam or removes it, and can be used.
- Water columns and building footprints keep one constant albedo.
- The fit of Yang et al. uses nine snow-free stations over grass, crops, bare soil and rocky
  desert. The authors note that forest and shrub need more testing.
- Idso et al. (1975) measured, for a loam, an albedo of about 0.30 dry and 0.14 wet, linear in
  the water of a layer thinner than 2 mm between 0 and 0.18 m\ :sup:`3` m\ :sup:`-3`. That skin
  dries faster than the model's surface layer, so the modeled albedo recovers more slowly after rain.
  Their low-sun increase was about the same amount for the wet and the dry soil, while the factor
  above raises a dry soil's albedo more than a wet one's.
- One broadband albedo is used for the visible and the near infrared.
- After a start, a restart or a regrid, the outputs hold ``surface_albedo_sw`` (or the file's map)
  until the next radiation call. The run itself continues unchanged across a restart.
- ``seb_albedo_from_file`` with ``seb_albedo_sun_angle`` needs ``ALBBCK``: the fit is for
  snow-free ground. The map is then taken as the diffuse albedo. As it is a mean over all light,
  the beam's factor above 1 at a low sun raises the daily mean albedo in winter and at high
  latitudes.

References: He, C., and coauthors, 2023: The community Noah-MP land surface modeling system
technical description version 5.0, NCAR/TN-575+STR. Yang, F., and coauthors, 2008, J. Appl.
Meteor. Climatol., 47, 2963-2982, doi:10.1175/2008JAMC1843.1. Idso, S. B., and coauthors, 1975,
J. Appl. Meteor., 14, 109-113.

.. _sec:TwoStreamTypeMaps:

Soil and Vegetation Categories per Column from a File
-------------------------------------------------------

With the moisture coupling (``seb_surface_layer_uses_moisture``) the surface's moisture uses
the parameters of one Noah-MP soil category (``seb_soil_type``) and one land-use category
(``seb_vegetation_type``) in every column. Two inputs give each land column the category of
the ``wrfinput`` file instead, each on its own:

.. list-table::
   :header-rows: 1
   :widths: 40 20 40

   * - Input (``erf.radiation.``)
     - Field of the file
     - Parameters per column
   * - ``seb_soil_type_from_file``
     - ``ISLTYP`` (STAS)
     - WLTSMC :math:`\theta_\text{wilt}`, REFSMC :math:`\theta_\text{fc}`, MAXSMC
       :math:`\theta_\text{sat}`, BB :math:`b`, SATPSI :math:`\psi_\text{sat}`
   * - ``seb_vegetation_type_from_file``
     - ``IVGTYP`` (MODIS)
     - RS, RSMAX, RGL, TOPT, HS (with ``seb_stomatal_resistance = ball_berry`` VCMX25, MP,
       TMIN; with ``seb_soil_under_canopy`` HVT, CWPVT, Z0MVT), and whether the category has vegetation

**What changes.** Nothing in the equations above. In a column :math:`(x, y)` the soil-water
factor :math:`\beta_\text{soil}`, the bare-soil resistance :math:`r_\text{soil}`, the
pore-air humidity :math:`\text{RH}_g`, the canopy resistance :math:`r_c` and the
vapor-deficit factor take the parameters of the column's own categories where they took
those of ``seb_soil_type`` and ``seb_vegetation_type``:

.. math::

   \beta_\text{soil}(x, y) = \min\left(1, \max\left(0,
       \frac{q_s - \theta_\text{wilt}(x, y)}{\theta_\text{fc}(x, y) - \theta_\text{wilt}(x, y)}\right)\right),

and likewise for the others, with :math:`q_s` the column's surface water content
[m\ :sup:`3`/m\ :sup:`3`]. A land-use category without vegetation in the table (13 urban,
15 snow and ice, 16 barren, 17 water, 20 barren tundra; LAI 0 all year) gives the column no
canopy:
:math:`f_\text{veg} = 0` there, so it evaporates as bare soil. The outputs
``seb_soil_factor``, ``seb_veg_fraction``, ``seb_canopy_resistance``,
``seb_soil_resistance``, ``seb_ground_rh`` and ``seb_canopy_hs`` show the fields per column. The rule is
that of ``seb_vegetation_type``.

**Why.** A wrfinput file holds the categories of every column, and the soil decides how
fast the ground dries; one category for the domain spreads one soil over sand and clay
alike.

**What stays one value.** The categories feed the surface's moisture, and with
``seb_heat_capacity_from_soil_water`` the soil's heat capacity. The
hydrology's porosity and field capacity, the soil's heat capacity without that input, the surface layer's
roughness (not the Z0MVT of the resistance under the canopy), the vegetated fraction
``seb_vegetation_fraction``, the leaf area index ``seb_leaf_area_index`` and the stem area index
``seb_stem_area_index`` keep the values of ``seb_soil_type`` and ``seb_vegetation_type``,
so each input needs the one category of its kind. A water column (land mask 0) keeps them
too; the balance does not run there.

**Checks at start-up.** A land column whose soil category is water (14) or outside 1-19, or
whose land-use category is outside 1-20, stops the run: the land mask and the categories of
the file disagree there. A file whose ``MMINLU`` names a table other than MODIS stops the
vegetation input; a file without ``MMINLU`` is read as MODIS. The log lists, per level, how many land columns hold each category. With
``seb_init_soil_moisture_from_file`` a NOTE counts the land columns that start above the
porosity of their own category; such a column has the moisture of saturated soil
(:math:`r_\text{soil} = 0`, :math:`\text{RH}_g \approx 1`).

**Levels and time.** The categories are data of the initial time. A finer level with a
``wrfinput`` file of its own takes that file's; a level without one, also one made or moved
by a regrid, takes those of the coarser column it lies in. The checkpoint holds them.

**Limits.**

- Both inputs need ``erf.init_type = WRFInput`` and no land-surface, urban or surface model.
- A level whose boxes do not span the column and whose balance does not run
  (`Nests on the ground`_) keeps its surface layer's own surface moisture (a NOTE says so).
- A level with a ``wrfinput`` file of its own that is first made after the start is not
  checked at start-up.

External Surface-Temperature Provider Ownership
-------------------------------------------------

TwoStream advances its prognostic surface state only when TwoStream owns the longwave surface-temperature
boundary. If an authoritative external or LSM surface-temperature provider owns that boundary at a level, the
TwoStream prognostic update is skipped there, preventing an unused shadow state from being evolved alongside
the provider. Noah-MP's ``t_sfc`` field and SLM's ``tsurf`` field supplied through the canonical SurfaceModel
radiation input are examples of external providers. The simplified prognostic state does not override either
provider.

The per-column temperature resolver retains its existing fallback order: valid external/LSM absolute
temperature, valid prognostic SEB absolute temperature when offered, valid SurfaceLayer potential temperature
converted to absolute temperature, then the scalar ``erf.rad_t_sfc`` fallback.

.. _sec:TwoStreamLandForcing:

Radiative Forcing of a Land-Surface Model
-------------------------------------------------

With ``erf.land_surface_model = NOAHMP`` the two-stream model supplies the radiation Noah-MP
integrates on, as RRTMGP does. After each column sweep it stores, per column,

- ``SWDOWN``: the total downwelling shortwave at the surface, direct plus diffuse [W/m^2] --
  the incident flux, not the net, since Noah-MP applies its own albedo;
- ``GLW``: the downwelling longwave at the surface [W/m^2];
- ``COSZEN``: the cosine of the solar zenith angle of that sweep, floored at zero.

The fluxes are the surface-interface values of ``rad_fluxes`` (components 1 and 3 at the lowest
interface), after any clear/cloudy blending, so they are the same fluxes that heat the
atmosphere. They are copied into Noah-MP's ``sw_flux_dn``, ``lw_flux_dn`` and
``cos_zenith_angle`` fields every step, since the sweep runs every step; the land model runs
after the dycore and so always sees the current step's radiation. Those fields are part of the
land model's checkpointed data, and a restarted run refills them before its first land step.
Until a sweep has run on a level the stored fields hold the land model's undefined sentinel
rather than zero, so a copy made before one is caught by Noah-MP's missing-input check
instead of being taken as a dark, 0 K sky.
With ``erf.land_surface_model = SLM``, the sweep also retains the direct beam at the
surface. Downwelling shortwave minus that beam is diffuse shortwave; both are partitioned
into visible and near-infrared using ``erf.radiation.sw_visible_fraction`` (default 0.5).
The four components sum to the sweep's total downwelling shortwave, up to rounding. This
is a gray-model spectral approximation: TwoStream does not solve distinct visible and
near-infrared atmospheric bands. SLM receives these four fields, downwelling longwave,
and the sweep's cosine zenith every step. It returns skin temperature and emissivity, and
its visible/near-infrared direct and diffuse albedos are combined with the same fraction
for the gray sweep. Invalid surface values fall back to the radiation defaults.

In the other direction the sweep reads Noah-MP's surface: its broadband ``albedo``
(reflected over incident shortwave, so the shortwave the sweep reflects at the ground is the
shortwave Noah-MP reflects -- not ``sfc_alb_dir_vis``, the visible direct-beam band of the four
RRTMGP takes, which over vegetation is several times smaller), its emissivity ``sfc_emis`` and
its skin temperature ``t_sfc``. Each is taken column by column where Noah-MP holds a value.
Noah-MP leaves its undefined placeholder over open water and sea ice, in the albedo at night, and
everywhere before its first step, which runs after the first radiation call; those columns take
``erf.radiation.surface_albedo_sw``, ``erf.radiation.surface_emissivity_lw`` and the
surface-layer or ``erf.rad_t_sfc`` temperature. With ``erf.radiation.seb_enable`` the balance's
inputs from Noah-MP (the absorbed shortwave ``sav + sag``, the net longwave ``-fira``, the ground
flux ``grdflx`` and the 2 m humidity) follow the same rule and fall back to the ``seb_*_default``
constants, so a column Noah-MP did not compute no longer carries the placeholder into the
balance. Noah-MP exposes no ``hfx`` or ``lh`` field, but over land the surface layer applies
Noah-MP's fluxes (it takes :math:`u_*` and :math:`\theta_*` from them), so with the default
``seb_turbulent_flux_source = surface_layer`` the balance removes Noah-MP's :math:`H` and
:math:`\text{LE}` over land and the surface layer's own over water.

On a refined run every level hands its own Noah-MP its forcing. A level whose boxes span the
domain in z writes the fluxes of its own sweep. A nested patch, which does not sweep, takes
its parent's, interpolated (piecewise constant) with the rest of its radiation fields. A
finer level runs Noah-MP on that forcing only if it has a land setup file of its own; otherwise
it takes its land state from level 0 (see :doc:`../CouplingToNoahMP`). SLM's four
shortwave fields and longwave/cosine fields follow the same interpolation path on a
shallow fine patch, including its first step after delayed creation. Without a land
model, the two-stream model stores nothing extra. The case
``Exec/RegTests/NoahMP_Ideal/inputs_noahmp_twostream`` exercises the Noah-MP
coupling, and the short ``TwoStream_SLM`` CTest exercises the SLM coupling.

Comparison with SLM and Noah-MP
-------------------------------------------------

The force-restore balance is compared with the Simplified Land Model and Noah-MP in
:ref:`sec:ForceRestoreVsSLMNoahMP`, on the page on land surface models.

Cloud Fraction Diagnosis
--------------------------------


When ``cloud_fraction_prog_enable = true``, the cloud fraction is diagnosed at each level from the
relative humidity (RH) and cloud liquid water content (qc):

.. math::

   C_f = \min \left( 1, \max \left( 0, \frac{RH - \text{rh_min}}{\text{rh_max} - \text{rh_min}} \right) + \min \left( 1, \frac{q_c}{q_{c,\text{scale}}} \right) \right)

where the RH threshold parameters allow for a transition from clear sky (RH < rh_min) to complete cloud coverage
(RH >= rh_max). The relative humidity is :math:`RH = \min(1, q_v / q_{sat})`, with the saturation
mixing ratio over liquid water

.. math::

   q_{sat} = \frac{\epsilon \, e_{sat}}{\max(e_{sat},\, p - e_{sat})}, \qquad
   e_{sat} = 611.2 \, \text{Pa} \, \exp \left( \frac{17.62 \, T_c}{T_c + 243.12} \right),

where :math:`\epsilon = 0.622`, :math:`p` is the pressure and :math:`T_c = T - 273.15` is the temperature
in Celsius (Magnus formula, WMO 2008 coefficients). :math:`q_{c,\text{scale}}`
(``erf.radiation.cloud_fraction_qc_scale``, default :math:`1 \times 10^{-3}` kg/kg) is the cloud water at
which the liquid-water term alone reaches 1.

This :math:`C_f` scales the prescribed cloud-band optical depth (``tau_profile_type = cloud_layer``)
level by level inside the cloudy column. It does not replace ``erf.radiation.cloud_fraction``,
which sets the clear/cloudy blend; with ``cloud_fraction = 0`` the cloudy column is not computed.

Solar Geometry and Diurnal Cycle
--------------------------------

The position of the sun comes from the same orbital code the RRTMGP interface uses
(``ERF_OrbCosZenith.H``). When ``erf.fixed_solar_zenith_angle`` is not set, the calendar time of
each call is ``start_datetime`` plus the simulation time (UTC). The year gives the orbital
parameters of Berger (1978) unless ``erf.rad_orbital_year``, ``erf.rad_orbital_eccentricity``,
``erf.rad_orbital_obliquity`` or ``erf.rad_orbital_mvelp`` override them, and the day of the year
:math:`D` (with its fraction, leap years included) gives the solar declination :math:`\delta` and
the Earth-Sun distance factor :math:`e` from the orbital elements. The cosine of the solar zenith
angle over a column at latitude :math:`\phi` and east longitude :math:`\lambda` is the
instantaneous value

.. math::

   \cos(\theta_z) = \sin(\phi) \sin(\delta) - \cos(\phi) \cos(\delta) \cos\left(2\pi\, f + \lambda\right)

where :math:`f` is the fraction of the UTC day elapsed, so that solar noon at a site falls at
:math:`2\pi f + \lambda = \pi`. The latitude and longitude are the grid's own ``lat_m`` and
``lon_m`` fields when a WRF or metgrid initialization filled them, and ``erf.rad_cons_lat`` and
``erf.rad_cons_lon`` otherwise. When :math:`\cos(\theta_z) \le 0` the sun is below the horizon and
the direct-beam contribution is zero. The top-of-atmosphere irradiance is
``erf.fixed_total_solar_irradiance`` when set, else :math:`1360.9\, e` W/m² (RRTMGP's reference
value scaled by the distance factor of the date). RRTMGP averages :math:`\cos(\theta_z)` over its
radiation interval; the two-stream model runs every step and uses the instantaneous value.

With ``erf.fixed_solar_zenith_angle`` set (a cosine, applied to every column) no calendar is
needed: the irradiance is then ``erf.fixed_total_solar_irradiance``, or, when that is not set
either, :math:`1360.9\, e` W/m² if ``start_datetime`` is known and the unscaled 1360.9 W/m² if
not.

References
--------------------------------------

Beer, A. (1852). Bestimmung der Absorption des rothen Lichts in farbigen Flüssigkeiten. *Annalen der Physik und Chemie*, 86(5), 78–88.

Bhumralkar, C. M. (1974). Numerical experiments on the computation of ground surface temperature in an atmospheric general circulation model. *Journal of Applied Meteorology*, 13(7), 697–704.

Edwards, J. M., Basu, S., Bosveld, F. C., & Holtslag, A. A. M. (2014). The impact of radiation on the GABLS3 large-eddy simulation through the night and during the morning transition. *Boundary-Layer Meteorology*, 152, 189–211.

Kirchhoff, G. R. (1860). Über die Beziehung zwischen den Emissionsvermögen und den Absorptionsvermögen der Körper für Wärmestrahlung. *Annalen der Physik und Chemie*, 109(3), 275–301.

Meador, W. E., & Weaver, W. R. (1980). Two-stream approximations to radiative transfer in planetary atmospheres: A unified description of existing methods and a new improvement. *Journal of the Atmospheric Sciences*, 37(3), 630–643.

Stephens, G. L. (1978). Radiation profiles in extended water clouds. II: Parameterization schemes. *Journal of the Atmospheric Sciences*, 35, 2123–2132.

Zdunkowski, W. G., Welch, R. M., & Korb, G. (1980). An investigation of the structure of typical two-stream methods for the calculation of solar fluxes and heating rates in clouds. *Beiträge zur Physik der Atmosphäre*, 53, 147–166.

Toon, O. B., McKay, C. P., Ackerman, T. P., & Santhanam, K. (1989). Rapid calculation of radiative heating rates and photodissociation rates in inhomogeneous multiple scattering atmospheres. *Journal of Geophysical Research*, 94(D13), 16465–16481.

Tremback, C. J., & Kessler, R. C. (1985). A surface temperature and moisture parameterization scheme for use in mesoscale models. *Journal of the Atmospheric Sciences*, 42(21), 2751–2761.
