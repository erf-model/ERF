
 .. role:: cpp(code)
    :language: c++

.. _RANS:

One-equation RANS closure
=========================

ERF offers a Reynolds-averaged (RANS) turbulence closure alongside its LES
and PBL schemes: the one-equation :math:`k` model of Axell and Liungman
(2001, *Environ. Fluid Mech.* **1**, 71-106; AL01 below), selected with
:cpp:`erf.rans_type = kEqn`. The turbulent kinetic energy :math:`k` is
prognostic and the turbulent length scale :math:`l` is algebraic, built from
the distance to the ground and the local stratification. The model is
meant for coarse grids on which the boundary layer is not resolved, i.e.
horizontal spacings of tens of meters and up, where the closure carries
the whole turbulent transport. The regression cases in
``Exec/CanonicalTests/Canonical_RANS`` exercise it on flat ground (neutral,
stable and convective) and over 2D and 3D hills.

Eddy viscosity and diffusivity
------------------------------

The Kolmogorov-Prandtl relations (AL01 Eqs. 11-12) give the eddy viscosity
and the eddy diffusivity of heat

.. math::

   \nu_t = c_\mu \, k^{1/2} \, l, \qquad \nu_t' = c_\mu' \, k^{1/2} \, l,

with the stability functions :math:`c_\mu` and :math:`c_\mu'` of the next
section. ERF stores :math:`\rho \nu_t` in the vertical and horizontal
momentum diffusivities (plot variables ``Kmv``, ``Kmh``) and
:math:`\rho \nu_t'` in the vertical heat diffusivity (``Khv``). By
default the horizontal heat diffusivity and the scalar and moisture
diffusivities are the eddy viscosity divided by :math:`Pr_t` and
:math:`Sc_t`, as for the LES closures; with
:cpp:`erf.rans_consistent_diffusivities = true` they all follow
:math:`\rho \nu_t'`, so that heat, scalars and moisture share the AL01
stability function in every direction. The diffusivity of :math:`k`
itself is :math:`\nu_t / \sigma_k` with :math:`\sigma_k = 1` (AL01
Table I), which the code sets unless ``erf.sigma_k`` is given.

Shear in the production of k
----------------------------

The shear production of :math:`k` is :math:`2 \nu_t S_{ij} S_{ij}`, with
:math:`S_{ij} S_{ij}` the cell-centered average of the face and edge strains.
For :math:`\partial u / \partial z` that average is the central difference
over the cells below and above. In the logarithmic layer over the ground,
:math:`u = (u_* / \kappa) \ln((d + z_0) / z_0)` with :math:`d` the wall
distance and :math:`z_0` the roughness length, the central difference is
larger than the gradient at the cell center by the factor

.. math::

   F_k = \frac{(d_k + z_0)
         \ln\left(\dfrac{d_{k+1} + z_0}{d_{k-1} + z_0}\right)}
         {d_{k+1} - d_{k-1}} ,

which on uniform layers with :math:`z_0 \ll \Delta z` is 1.21 in the second
cell, 1.06 in the third and 1.03 in the fourth, and
:math:`1 + \Delta z^2 / (3 d^2)` far from the ground. The production is
then high by :math:`F_k^2`: 46 %, 12 % and 6 % in those cells (45 %, 12 %
and 6 % with :math:`z_0 = 0.1` m and :math:`\Delta z = 15.625` m).

With :cpp:`erf.rans_shear_stencil = log_law` (default :cpp:`central`) the
closure uses, in the cells above the wall cell and below the top cell,

.. math::

   \left.\frac{\partial u}{\partial z}\right|_k =
   \frac{u_{k+1} - u_{k-1}}
        {(d_k + z_0) \ln\left(\dfrac{d_{k+1} + z_0}{d_{k-1} + z_0}\right)} ,

and the same for :math:`v`, which is exact for the logarithmic profile over
flat ground.
:math:`u` and :math:`v` are averaged to the cell centers, :math:`d_k` is the
closure's wall distance and :math:`d_{k \pm 1}` are :math:`d_k` plus and
minus the height differences of the cell centers. Only the
:math:`\partial u / \partial z` and :math:`\partial v / \partial z` parts
of :math:`S_{13}` and :math:`S_{23}` change; the horizontal gradients of
:math:`w` and the other strain components stay as they are. The corrected
:math:`S_{ij} S_{ij}` enters the shear production and the :math:`S` of the
realizability cap below. The resolved stress divergence in the momentum
equations, the buoyancy frequency of the length scale and the wall cell
(whose two faces carry the one-sided difference :math:`(u_1 - u_0) /
\Delta z`) keep their forms. The stencil follows
``turb.shear_stencil = log_law`` of GUST (erf-model/gust-abl#132). It needs
a surface layer at the bottom (:cpp:`zlo.type = surface_layer`): :math:`z_0`
is the roughness length that layer holds, :cpp:`erf.most.z0` unless a
roughness file or model sets it, also when the surface fluxes are not from
the log law. It is refused with EB or immersed-forcing terrain or buildings
and with thin immersed bodies, where the nearest wall need not be the ground
below, and with :cpp:`erf.terrain_type = MovingFittedMesh`. A cell whose
:math:`d_{k-1} + z_0` would not be positive keeps the central value.

Limits of the stencil:

- It is exact for the logarithmic profile only. For a profile that is linear
  in :math:`d` it returns the gradient divided by :math:`F_k` (17 %, 6 % and
  3 % low in the cells 2, 3 and 4), so it is less accurate than the central
  difference where the profile is closer to linear than to logarithmic: in a
  stable layer above about :math:`L / 5` (:math:`L` the Obukhov length) and
  well above the ground, where both errors are below 1 %.
- On sloping ground :math:`d` is the distance to the wall and the height
  differences are vertical, so the form is exact to leading order in the
  slope.
- The momentum equations keep their central stress divergence, so the
  converged wind of a run is not the logarithmic profile at the cell centers
  and neither stencil returns :math:`u_* / l` there. In the 12 h
  ``Neutral_ABL_Flat`` run (:math:`\Delta z = 15.625` m, :math:`z_0 = 0.1` m)
  the shear of the production times :math:`l / u_*` is 1.06, 0.96 and 0.93
  in the cells 2, 3 and 4 with ``central`` and 0.92, 0.95 and 0.93 with
  ``log_law``: the option removes the excess in the second cell and leaves a
  deficit of similar size.
- The production of :math:`k` then no longer equals the loss of mean-flow
  kinetic energy to the modeled stress cell by cell: that loss is formed
  with the face stresses, and the two do not match with ``central`` either.

Realizability cap
-----------------

With :cpp:`erf.rans_realizability = C_r` (off by default) the eddy
viscosity is capped by the shear,

.. math::

   \nu_t \leftarrow \min\left(\nu_t,\ C_r \frac{k}{S}\right), \qquad
   S = \sqrt{2 S_{ij} S_{ij}},

the form of the limiter in the SST model. :math:`\nu_t'` keeps the ratio
:math:`c_\mu' / c_\mu` of the uncapped closure, and every other eddy
diffusivity (heat, scalars, moisture, :math:`k`) is built from the capped
:math:`\nu_t`, so all of them are capped by the same factor; so is the
shear production of :math:`k`, which uses the capped viscosity. :math:`S`
is the cell-centered average of the face and edge strains of the velocity at
the start of the step, the same average the Smagorinsky closure uses (with
the log-consistent vertical shear when
:cpp:`erf.rans_shear_stencil = log_law`). The
production of :math:`k` recomputes the strain at every Runge-Kutta stage, so
within a step the capped stress :math:`\nu_t S = C_r k` holds for the
start-of-step strain only and the cap lags a fast transient by one step;
applying it at each stage is left for later. In the
first cell above a surface layer the wall-face strain enters that average,
so :math:`S` there is below the log-law value and the cap acts less than
the closed form below suggests.

**Why** :math:`C_r = (c_\mu^0)^2 = 0.309`. With Eqs. 11 and 19 the
closure gives

.. math::

   \frac{\nu_t S}{k} = \sqrt{c_\mu (c_\mu^0)^3 \frac{P}{\varepsilon}},

so the cap with :math:`C_r = (c_\mu^0)^2` is active where
:math:`P / \varepsilon > c_\mu^0 / c_\mu`. In a neutral constant-stress
layer (:math:`c_\mu = c_\mu^0`, :math:`P = \varepsilon`) the ratio is
exactly :math:`(c_\mu^0)^2 = 0.30936` for the default
:math:`c_\mu^0 = 0.5562`, so this value leaves the layer unchanged and
acts where the production exceeds the dissipation, as in the shear layer
that leaves a crest. There the uncapped closure returns a viscosity large
enough to keep the flow attached behind steep terrain, and the cap lets the
lee separate. In a stably stratified equilibrium layer :math:`c_\mu` falls
faster than :math:`P / \varepsilon` rises and the cap stays inactive; in a
weakly unstable one (:math:`-0.95 < R_t < 0`) it trims :math:`\nu_t` by up
to 0.3 %. The rounded :math:`C_r = 0.309` trims a neutral equilibrium cell
by 0.1 %. GUST-CFD uses the same cap and value (hgopalan/gust-abl#51); its
authors report comparisons with the Bolund, Askervein, Big Southern Butte,
Ishihara-Zhou and RUSHIL data sets, and an earlier, unmerged
realizable-:math:`c_\mu` study in kynema/kynema-sgf#2036. Values of
:math:`C_r` are accepted in :math:`[0.01, 10]`; a smaller value trims the
viscosity in the approach flow too. The key needs ``erf.rans_type = kEqn``
and no PBL scheme (a PBL scheme overwrites the vertical diffusivities the
cap acts on); one value for the whole hierarchy (a single entry, or a
per-level list whose entries are all equal) applies to the k-eqn levels and
is reset to 0 on the others, while a per-level list with different entries
that switches the cap on at a level without the closure stops the run. The
check against a PBL scheme runs after that reset, so an LES level with a
PBL scheme beside a k-eqn level with the cap is accepted. EB terrain
cannot be combined with the k-eqn closure, so the cap never meets the
cut-cell strain. The
plotfile variable ``cap_ratio`` holds :math:`\nu_t / (C_r k / S)` of the
uncapped closure: above 1 the cap is active in that cell. The
``RANS_Neutral_Hill_2D_Realizability`` test checks the capped ``Kmv`` and
``Khv`` of the ridge case against
:math:`\rho\, c_\mu k^{1/2} l / \max(\text{cap\_ratio}, 1)` and
:math:`\rho\, c_\mu' k^{1/2} l / \max(\text{cap\_ratio}, 1)` cell by cell,
with :math:`k^{1/2}` recovered from ``diss``, which the same kernel writes,
and the unit test ``RANSClosure.StrainMagnitudeForTheCap`` pins :math:`S`
on simple shear and plane strain.

Long-tail stable mixing
-----------------------

In a stable layer the closure's :math:`k` can fall to the floor above the
surface layer, and with it :math:`\nu_t`, while the gradient Richardson number
stays near the critical value. With :cpp:`erf.rans_long_tail_length =`
:math:`\lambda` (off by default) the eddy viscosity and diffusivity are raised
in stable cells to at least those of the long-tail stability functions of the
ECMWF model (Beljaars and Viterbo 1998; IFS documentation Part IV, Cy50r1,
Eqs. 3.55 and 3.57),

.. math::

   \frac{1}{l} = \frac{1}{\kappa z} + \frac{1}{\lambda}, \qquad
   Ri = \frac{N^2}{S^2}, \qquad
   K_m = \frac{l^2 S}{1 + 2 b\, Ri / \sqrt{1 + d\, Ri}}, \qquad
   K_h = \frac{l^2 S}{1 + 2 b\, Ri \sqrt{1 + d\, Ri}},

.. math::

   \nu_t \leftarrow \max(\nu_t, K_m), \qquad
   \nu_t' \leftarrow \max(\nu_t', K_h), \qquad b = 5,\ d = 1,

with :math:`z` the wall distance, :math:`N^2` the buoyancy frequency of the
closure and :math:`S = \sqrt{2 S_{ij} S_{ij}}` the strain magnitude of the
realizability cap (with the log-consistent vertical shear when
:cpp:`erf.rans_shear_stencil = log_law`). :math:`N^2` is the closure's dry
value, :math:`(g/\theta_0)\,\partial\theta/\partial z`, without a moisture
correction. :math:`K_m` and :math:`K_h` are zero unless :math:`N^2 > 0` and
:math:`S > 0`. The length uses :math:`\kappa z` with the plain wall distance,
as the ECMWF form does, while the closure's geometric length uses
:math:`\kappa (z + z_0)`; the two differ only in the first cells above rough
ground, where the closure's :math:`\nu_t` is the larger.

The maximum is taken after the realizability cap, so with both options on
:math:`\nu_t` can exceed :math:`C_r k / S` in stable cells; ``cap_ratio``
describes the value before the long tail. The option needs
:cpp:`erf.rans_consistent_diffusivities = true`, so that the heat, scalar and
moisture diffusivities all follow the raised :math:`\nu_t'`; without it the
scalars would follow :math:`\nu_t / Sc_t` and be mixed up to ten times more
than heat at :math:`Ri = 10`. The eddy viscosity is one value, so the
horizontal momentum diffusivity is raised with the vertical one (the ECMWF
model raises only vertical mixing), as in kynema-sgf's KLAxell.

The shear production of :math:`k` uses the raised :math:`\nu_t` and its
buoyancy production the heat flux of the raised :math:`\nu_t'`, while the
dissipation keeps the closure's length. The long tail therefore feeds
:math:`k`: the net production :math:`l^2 S^3 (f_m - Ri\, f_h)` stays positive
up to :math:`Ri` of order 100, so :math:`k` grows from its floor and the
closure's :math:`c_\mu k^{1/2} l` can take over from :math:`K_m`. The
steady state is then not simply :math:`K_m` in stable cells. kynema-sgf's
KLAxell treats the :math:`k` equation the same way.

**Why.** Unlike the :math:`k`-:math:`l` closure, :math:`K_m` and :math:`K_h`
do not vanish where :math:`k` does, nor at a critical Richardson number:
:math:`f_m` decays as :math:`Ri^{-1/2}` and :math:`f_h` as :math:`Ri^{-3/2}`.
In a stable precursor computed with the same closure in kynema-sgf, with
:math:`\nu_t \to 0` above the surface layer, roll structures 2 to 4 km apart
grew in a 7.7 km domain with e-folding times of 5 to 20 min; with
:math:`\lambda = 30` m the resolved variance stayed at its initial level for
5 h.

**Cost.** The long-tail functions mix more than observed stable layers do;
they deepen the stable layer and weaken a low-level jet (in that precursor the
jet fell from 22.2 m/s at 392 m with the Ek and Mahrt (1991) functions to
21.0 m/s at 600 m). The ECMWF model uses :math:`\lambda = 30` m in stable
layers above the boundary layer for this reason.

``lt_N2`` and ``lt_shear`` in a plotfile are :math:`N^2` and :math:`S` as the
mixing used them. The unit tests ``LongTailMixing.*`` pin the functions to
the published coefficients, and the regression test
``RANS_Stable_ABL_Flat_LongTail`` pins ``Kmv`` and ``Khv`` of the stable flat
case to :math:`\rho \max(c_\mu k^{1/2} l, K_m)` and
:math:`\rho \max(c_\mu' k^{1/2} l, K_h)` cell by cell.

Transport equation for :math:`k`
--------------------------------

The prognostic equation (AL01 Eq. 13) is the Deardorff form ERF already
integrates for LES,

.. math::

   \frac{\partial \rho k}{\partial t} + \nabla \cdot (\rho \mathbf{u} k)
   = \nabla \cdot \left( \frac{\rho \nu_t}{\sigma_k} \nabla k \right)
   + P_s + P_b - \rho \varepsilon,

with the shear production :math:`P_s = 2 \rho \nu_t S_{ij} S_{ij}`, the
buoyancy production :math:`P_b = (g / \theta_0) \, \overline{w' \theta'}`
from the modeled heat flux :math:`-\rho \nu_t' \, \partial \theta / \partial z`
(AL01 Eq. 15, dry air; :math:`\theta_0` is ``erf.theta_ref`` or the local
:math:`\theta`), and the dissipation (AL01 Eq. 19)

.. math::

   \varepsilon = (c_\mu^0)^3 \, \frac{k^{3/2}}{l}, \qquad c_\mu^0 = 0.5562.

With a moisture model, ``erf.rans_moist_buoyancy = true`` (off by default) makes
the buoyancy production the flux of the virtual potential temperature of
unsaturated air, :math:`\theta_v = \theta (1 + \epsilon_v q_v)` with
:math:`\epsilon_v = R_v/R_d - 1 = 0.608`,

.. math::

   P_b = \frac{g}{\theta_{v0}} \left[ (1 + \epsilon_v q_v) \, \overline{w' \theta'}
         + \epsilon_v \theta \, \overline{w' q_v'} \right],

from the modeled heat and water-vapor fluxes of the same stage (the surface fluxes
of the surface layer or of the immersed wall law on the bottom face); :math:`\theta_{v0}`
is ``erf.theta_ref`` when that is set, else the local :math:`\theta_v`. Water vapor
only: the cloud-water flux term and the saturated form are not included. The option
is the k-equation closure's; the Deardorff LES shares the TKE source and keeps the dry
form. Pair it with ``erf.thermal_stratification = thetav`` so the buoyancy length scale
below uses the same :math:`\theta_v`.

The proportionality constant :math:`(c_\mu^0)^3` is what makes the
logarithmic law hold in a constant-stress layer (AL01 Sect. 4.1). The
dissipation is explicit in the update by default;
:cpp:`erf.implicit_tke_dissipation = true` treats it as
:math:`(c_\mu^0)^3 k_{old}^{1/2} / l` times the new :math:`k`, folded into
the time update, which removes the dissipation time-step restriction. In
the plotfile ``diss`` holds :math:`\rho \varepsilon` from the start of the
last step. A floor ``erf.tke_floor`` (default: machine epsilon on
:math:`\rho k`) bounds :math:`k` from below.

The heat flux in :math:`P_b` at the cell center is the average of the
fluxes of the :math:`\theta` diffusion at the two vertical faces of the
cell, in every cell; at the bottom of the domain the face flux is the
surface-layer flux when a surface layer is used. These are the full face
fluxes, including the stretched-mesh spacing, whether the vertical
diffusion of :math:`\theta` is explicit or implicit
(``erf.vert_implicit``), so the source does not depend on that choice.
On a terrain-fitted mesh the stored face flux is the component along the
:math:`\zeta` coordinate only: the slope corrections and the Jacobian
are applied later, when the fluxes enter the right-hand side, so over
sloping terrain both :math:`P_b` and the ``hfx3`` output omit those
terms. The Deardorff closure shares this source term. The k-eqn closure
cannot be combined with a PBL scheme that also transports the turbulent
kinetic energy (``MYJ``, ``MYNN25``, ``MYNNEDMF``, ``NATIVE_SHOC``);
the Deardorff closure cannot be combined with any PBL scheme.

Length scale
------------

Near a wall the length scale is the geometric one (AL01 Eq. 22),

.. math::

   l_g = \kappa \, (d + z_0),

with :math:`d` the distance to the ground and :math:`z_0` the roughness
length of the surface layer. ERF caps it harmonically at
``erf.max_geom_lscale`` (30 m by default, about :math:`\kappa \times 0.1 z_i`),

.. math::

   l_g \leftarrow \frac{l_{max} \, l_g}{l_{max} + l_g},

or, with :cpp:`erf.rans_lscale_from_pblh = true`, at
:math:`\kappa \times 0.1 z_i` from the surface layer's boundary-layer height
diagnostic (``erf.most.pblh_calc = MYNN25``), clamped between
``erf.rans_lscale_min`` and ``erf.max_geom_lscale``. On a refined region
that does not run from the ground to the top of the domain, :math:`z_i` is
the height diagnosed on the next coarser level, so the cap does not depend on
the extent of the refined region; each fine column takes the height of the
coarse column that holds it, so the cap is constant over each block of
refinement-ratio fine columns, as it is over each column of the coarse level.

Stratification shortens or lengthens :math:`l` through the buoyancy
frequency :math:`N^2 = (g/\theta_0) \, \partial \theta / \partial z`. In stable
air (AL01 Eq. 26) the geometric and buoyancy length scales combine
harmonically,

.. math::

   \frac{1}{l^2} = \frac{1}{l_g^2} + \frac{N^2}{c_b^2 \, k}, \qquad c_b = 0.35,

so that :math:`l \to c_b k^{1/2} / N` far from the wall under strong
stratification. In unstable air AL01 rewrite the same relation with the
dissipation of Eq. 19 on the right-hand side (their Eq. 28),

.. math::

   l = l_g \left[ 1 - (c_\mu^0)^6 \, c_b^{-2} \, R_t \right]^{1/2},
   \qquad R_t = \frac{k^2 N^2}{\varepsilon^2} = \frac{l_g^2 N^2}{(c_\mu^0)^6 \, k},

with :math:`R_t < 0` the turbulent Richardson number. ERF evaluates
Eq. 28 once, with :math:`R_t` from the geometric length and passed through
the smoothing of the next section, which bounds the unstable length at
:math:`l_g \, (1 + (c_\mu^0)^6 c_b^{-2} |R_t^{min}|)^{1/2}`, about
:math:`1.31 \, l_g` for the default constants. Iterating Eq. 28 instead
(dissipation from the new length, length from the new :math:`R_t`) is the
fixed-point map of Eq. 26 with :math:`N^2 < 0`, which has no fixed point
once :math:`l_g^2 |N^2|` exceeds :math:`c_b^2 k` (AL01 p. 78), so the length
would grow without bound in strongly convective, weakly turbulent air.

Stability functions
-------------------

With the length in hand the turbulent Richardson number is recomputed as
:math:`R_t = l^2 N^2 / ((c_\mu^0)^6 k)` and the stability functions of
Launder, as recalibrated by AL01 against the Högström data set, are

.. math::

   c_\mu = \frac{c_\mu^0 + 0.108 \, R_t}{1 + 0.308 \, R_t + 0.00837 \, R_t^2},
   \qquad
   c_\mu' = \frac{c_\mu^0}{1 + 0.277 \, R_t}

(AL01 Eqs. 31-32; the turbulent Prandtl number is :math:`c_\mu / c_\mu'`).
:math:`c_\mu` has its pole at the larger root of its denominator,
:math:`R_t^{pole} = (-0.308 + \sqrt{0.308^2 - 4 \cdot 0.00837}) / (2 \cdot 0.00837)
\approx -3.59869`, and :math:`c_\mu'` at :math:`-1/0.277 \approx -3.61011`.
Just below :math:`R_t^{pole}` the denominator of :math:`c_\mu` is negative, and
:math:`c_\mu` (with the eddy viscosity) stays negative down to the zero of its
numerator, :math:`-c_\mu^0/0.108` (:math:`-5.15` for the default
:math:`c_\mu^0`). Below a critical value
:math:`R_t^c` (``erf.Rt_crit``, default :math:`-1`) the smoothing of
Burchard and Petersen maps :math:`R_t` onto :math:`(R_t^{min}, R_t^c)`
with :math:`R_t^{min}` = ``erf.Rt_min`` (default :math:`-3`):

.. math::

   \tilde R_t = R_t - \frac{(R_t - R_t^c)^2}{R_t + R_t^{min} - 2 R_t^c}
   = R_t^c + \frac{a \, x}{x + a}, \qquad x = R_t - R_t^c, \; a = R_t^{min} - R_t^c.

ERF uses the second, algebraically identical form: the first cancels two
terms of order :math:`|R_t|` and returned meaningless values once
:math:`|R_t|` exceeded about :math:`10^{15}`, which happens wherever
:math:`k` sits at its floor under an unstable :math:`N^2`. The inputs are
validated at start-up: :math:`R_t^{min} < R_t^c \le 0` and
:math:`R_t^{min} > -3.5986889`, just above :math:`R_t^{pole}`, so the
smoothed :math:`R_t` never reaches the pole, and
:math:`R_t^{min} > -c_\mu^0/0.108`, so the numerator of :math:`c_\mu` stays
positive (this is the tighter limit when :math:`c_\mu^0 < 0.3887`).
Values close to the pole are accepted but are not physically meaningful:
:math:`c_\mu` is 1.53 at :math:`-3`, 7.26 at :math:`-3.5`, 78 at
:math:`-3.59` and about 980 at :math:`-3.598`, against
:math:`c_\mu^0 = 0.5562`, and the turbulent Prandtl number
:math:`c_\mu / c_\mu'` rises from 0.40 at :math:`-3.5` to 5.9 at
:math:`-3.598`. Keep :math:`R_t^{min}` at about :math:`-3.5` or above.
The smoothed :math:`R_t` and the two functions can be written to the plotfile as ``Rt``, ``cmu`` and ``cmu_prime``.

Wall condition on :math:`k`
---------------------------

Under a surface layer (``zlo.type = surface_layer``) and with
:cpp:`erf.dirichlet_k = true`, the first cell above the ground takes the
equilibrium value of AL01 Eq. 16,

.. math::

   k = \left[ \frac{u_*^3}{(c_\mu^0)^3} + \frac{\max(B, 0) \, \kappa \, d_1}{(c_\mu^0)^3} \right]^{2/3},

with :math:`u_*` and the buoyancy flux :math:`B = -(g/\theta_0) u_* \theta_*`
from the surface-layer model and :math:`d_1` the distance of the cell
center to the ground; only a destabilizing flux enters. The value is set
at the start of each step and held through every Runge-Kutta stage,
including the implicit vertical diffusion solve, and the ghost cell
below the wall carries the same value so no diffusive flux of :math:`k`
crosses the wall face. Without the flag the wall flux of :math:`k` is zero
and the first cell settles at about half the equilibrium value, because
the coarse first cell cannot resolve the shear production there; the
mean wind still follows the logarithmic law since the surface layer
supplies the stress, but everything fed by near-wall :math:`k` is off. ERF
warns at start-up in that configuration. With
:cpp:`erf.init_tke_from_ustar = true` the initial :math:`k` profile tapers
linearly from :math:`u_*^2` at the surface.

Wall distance
-------------

On a flat or vertically stretched mesh the distance :math:`d` is the
height of the cell center above the ground, :math:`z - z_{lo}`, where
:math:`z_{lo}` is ``geometry.prob_lo[2]``. On a terrain-fitted mesh two
choices are offered through ``erf.wall_dist_type``:

* ``poisson`` (default): the differential-equation distance of Tucker
  (2003, *J. Comput. Phys.* **190**, 229-248). A Poisson equation
  :math:`\nabla^2 \phi = -1` is solved in terrain-following coordinates
  with :math:`\phi = 0` on the ground and zero normal gradient elsewhere,
  and :math:`d = -|\nabla \phi| + (|\nabla \phi|^2 + 2 \phi)^{1/2}`. The
  gradient is formed at cell centers from centered differences with the
  cell-center metrics. On the canonical hills the mean error against the
  exact distance is about 1 %, with the largest errors, 5 to 10 %, in
  the first cells over a convex crest.

* ``terrain_height``: the height of the cell center above the local
  surface, projected on the surface normal,
  :math:`d = (z - z_s) / (1 + h_\xi^2 + h_\eta^2)^{1/2}` with
  :math:`h_\xi, h_\eta` the terrain slopes. It is exact on a plane, within
  a few percent of the true distance for slopes below about 0.3 (mean
  errors of 0.02 % and 0.01 % on the canonical ridge and hill), and needs
  no linear solve. It cannot see side walls or overhangs, which the
  Poisson distance can.

With terrain immersed forcing (``erf.terrain_type = ImmersedForcing``) the
mesh is flat, and with the legacy wall law the distance is the height above
the bottom of the domain, inside the solid, whatever ``erf.wall_dist_type``
says. With the fraction-stress wall law (``erf.if_wall_form = fraction_stress``,
see :ref:`Forcings <Forcings>`) the distance is measured from the surface the
wall law uses, :math:`h = z_{bot} + \beta \Delta z` of the wall cell, with the
wall cell at its fluid centroid :math:`(1 - \beta)\Delta z / 2` above it and
every other cell at :math:`|z - h|`, so the length scale and the wall law see
the same geometry; ``erf.wall_dist_type`` then does not apply. The distance is
vertical (the wall law is), and a column without solid keeps the bottom of the
domain as its wall. On a refined level a box need not hold the whole column:
where a box does not see the surface of a column (it lies wholly inside the
solid, or above the surface without reaching the bottom of the domain) the
distance is measured from the wall height of the coarser level.

The distance is available as the plot variable ``walldist``. It is
computed at initialization, also on a restart, and again on every level
that a regrid adds or remakes.

Limitations
-----------

* The buoyancy production is dry unless ``erf.rans_moist_buoyancy`` is set,
  and then water vapor only (no cloud-water flux, no saturated form);
  :math:`N^2` follows ``erf.thermal_stratification``.
* All levels must use the closure; a hybrid RANS-LES set-up is refused.
* Embedded and thin-body boundaries are not supported by the Poisson wall
  distance.
* With ``erf.timestepping_type = RK2`` at an anelastic or
  pseudo-incompressible level the implicit vertical solve is turned off,
  so all vertical diffusion is explicit and the time step is bounded by
  :math:`\Delta z^2 / (2 K)`; with the eddy viscosities a convective
  boundary layer produces (tens of m\ :sup:`2`/s) this is the binding
  constraint, not the closure.  The default ``MidPoint`` integrator keeps
  the implicit solve in its first stage and is not bounded this way.
* The closure is local: a convective layer keeps a superadiabatic lapse
  of order :math:`-F/K_h` through its depth where a countergradient
  scheme or LES would mix it out.

Inputs
------

+----------------------------------------+------------------------------------------------------------+------------------+
| Parameter                              | Definition                                                 | Default          |
+========================================+============================================================+==================+
| **erf.rans_type**                      | ``None`` or ``kEqn``                                       | ``None``         |
+----------------------------------------+------------------------------------------------------------+------------------+
| **erf.Cmu0**, **erf.Cb**               | :math:`c_\mu^0`, :math:`c_b`                               | 0.5562, 0.35     |
+----------------------------------------+------------------------------------------------------------+------------------+
| **erf.Rt_crit**, **erf.Rt_min**        | smoothing bounds on :math:`R_t`; see the limits above      | -1, -3           |
+----------------------------------------+------------------------------------------------------------+------------------+
| **erf.max_geom_lscale**                | cap on :math:`l_g` [m]                                     | 30               |
+----------------------------------------+------------------------------------------------------------+------------------+
| **erf.sigma_k**                        | Schmidt number of :math:`k`                                | 1 (RANS)         |
+----------------------------------------+------------------------------------------------------------+------------------+
| **erf.theta_ref**                      | :math:`\theta_0`; 0 uses the local :math:`\theta`          | 0                |
+----------------------------------------+------------------------------------------------------------+------------------+
| **erf.dirichlet_k**                    | wall value of :math:`k` from :math:`u_*`, AL01 Eq. 16      | false            |
+----------------------------------------+------------------------------------------------------------+------------------+
| **erf.init_tke_from_ustar**            | initial :math:`k` profile from :math:`u_*`                 | false            |
+----------------------------------------+------------------------------------------------------------+------------------+
| **erf.tke_floor**                      | floor on :math:`k` [m\ :sup:`2`/s\ :sup:`2`]               | 0 (epsilon)      |
+----------------------------------------+------------------------------------------------------------+------------------+
| **erf.implicit_tke_dissipation**       | linearized implicit dissipation                            | false            |
+----------------------------------------+------------------------------------------------------------+------------------+
| **erf.rans_consistent_diffusivities**  | heat, scalar and moisture diffusivities from :math:`c_\mu'`| false            |
+----------------------------------------+------------------------------------------------------------+------------------+
| **erf.rans_moist_buoyancy**            | :math:`P_b` from the virtual potential temperature flux    | false            |
+----------------------------------------+------------------------------------------------------------+------------------+
| **erf.rans_lscale_from_pblh**          | cap :math:`l_g` at :math:`\kappa 0.1 z_i`                  | false            |
+----------------------------------------+------------------------------------------------------------+------------------+
| **erf.rans_lscale_min**                | floor of that cap [m]                                      | 1                |
+----------------------------------------+------------------------------------------------------------+------------------+
| **erf.wall_dist_type**                 | ``poisson`` or ``terrain_height`` on a fitted mesh         | ``poisson``      |
+----------------------------------------+------------------------------------------------------------+------------------+

See :ref:`sec:Inputs` for the full descriptions.
