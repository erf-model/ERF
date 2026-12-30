.. _sec:MoistureTags:

Moisture Tags
=============

Moisture tags follow water from where it came from: the water that was in the domain at
the start, the water that comes in through the lateral boundaries, or the water that
passes through a chosen region. They are ERF's counterpart of the water vapor tracers of
WRF-WVT (`Insua-Costa and Miguez-Macho, 2018`_), and are turned on with
``erf.moisture_tags.names`` (see :ref:`inputs-moisture-tags`).

.. _Insua-Costa and Miguez-Macho, 2018: https://doi.org/10.5194/esd-9-167-2018

Tag sets
--------

Each name in ``erf.moisture_tags.names`` is a *tag set*: one tagged copy of every water
species of the moisture model that is a mass mixing ratio (:math:`q_v`, :math:`q_c`, and
so on; number concentrations are not tagged). The tagged mixing ratio
:math:`q^{(t)}_s` of species :math:`s` in tag set :math:`t` is the part of :math:`q_s`
that carries the label :math:`t`. The tags are conserved quantities stored after the
moisture model's own components, as :math:`\rho q^{(t)}_s`, and are written to plotfiles
as mixing ratios named ``tr_<species>_<tag>`` (``tr_qv_lakes``, ``tr_qc_lakes``, ...).

The tags partition the water: in every cell

.. math::

   0 \le q^{(t)}_s \le q_s, \qquad \sum_t q^{(t)}_s \le q_s,

and what the tags leave over is untagged water. If the tag sets label every source of
water (the initial water, the inflow and every region the water can come from), they add
up to the water species exactly.

How water gets a label
----------------------

* ``initial``: at the start of a run (not a restart), all the water carries this tag. One
  tag set at most may set it.

* ``boundary_inflow``: the water that comes in through the lateral boundaries carries this
  tag. On a real-data boundary (wrfbdy or erfbdy) the tagged vapor is read from the
  boundary data as the vapor is; on an idealized inflow face it takes the face's ``qv``
  and ``qc``. With a real-data boundary the water of the lateral relaxation zone (the band
  ``erf.real_width`` cells wide along the non-periodic lateral sides) also takes this tag
  at every step, as WRF-WVT does by putting its 3-D source over the relaxation zone, since
  the boundary relaxation adds water there. ``boundary_width`` sets another width. One
  tag set at most may set ``boundary_inflow``. The other tag sets come in as zero.

* ``source_boxes``: the water of the cells whose centers lie in these boxes takes this tag
  at every step, after the microphysics, and loses any other.

* ``sink_boxes``: the water of these boxes loses this tag at every step, and becomes
  untagged.

* ``surface`` (``all``, ``land`` or ``water``) and ``surface_boxes``: the water vapor
  evaporated from this part of the bottom surface carries this tag, as WRF-WVT's 2-D
  source does. ``land`` and ``water`` follow the land mask (``erf.is_land``, or the
  LANDMASK of a real-data run); ``surface_boxes`` (xlo ylo xhi yhi) limit the source to
  those columns, and given alone mean all the surface within them. The flux is the vapor
  flux of the surface layer at zlo, :math:`E`, in each column: where it is upward (evaporation)
  it all goes to the tag set whose surface holds the column (the last one in the order of
  ``erf.moisture_tags.names`` where they overlap), and none to the others; where it is
  downward (dew) every tag set gives up its share of it, the tagged fraction of the vapor of
  the lowest cell,

  .. math::

     E^{(t)} = \begin{cases} E & E > 0 \text{ and the column is in the surface of } t, \\
                             0 & E > 0 \text{ otherwise}, \\
                             E \, q^{(t)}_v / q_v & E \le 0 . \end{cases}

  The tags take these fluxes through the bottom face where the water vapor takes
  :math:`E`, in the explicit and the implicit vertical diffusion alike, so tags that label
  all the water (the initial water and all the surface) still add up to it.

The boundary band is applied first, then each tag set's source and sink boxes in the
order of ``erf.moisture_tags.names``, so a later tag set's box wins where boxes overlap.

Transport
---------

The tags are advected and diffused with their water species. Advection uses the
species' own face fluxes: across a face, a tag carries the fraction of the species' flux
:math:`F_s` that is tagged in the upwind cell,

.. math::

   F^{(t)}_s = F_s \; \min\!\left(1, \max\!\left(0,\; q^{(t)}_s / q_s\right)\right)_{\mathrm{upwind}},

taken from the downwind cell when the upwind cell has no water. When neither has, a wide
stencil (WENO, high-order upwind) can still bring water across from the cells beyond them,
and the fraction is that of the water of the cells along the face's direction within four
cells of it; it is zero when none of them has water. With the species' flux built by any of
ERF's schemes, this keeps
each tag within its species and makes tags that label all of a species add up to its
flux exactly, which advecting the tags as independent scalars with a nonlinear scheme
would not. Diffusion is linear, so the tags diffuse with the species' coefficients (eddy
and molecular) in the explicit and implicit vertical solves alike. After each stage the
tags are clipped to :math:`[0, q_s]`, and where the tags of a species add up to more
than the species they are scaled down to it.

Microphysics
------------

The microphysics moves water between species, and each transfer carries the tags of the
water it moves: a transfer :math:`\Delta` out of species :math:`s` into species
:math:`s'` takes :math:`\Delta \, q^{(t)}_s / q_s` from every tag :math:`t` of
:math:`s` and gives it to the same tag of :math:`s'`, as WRF-WVT does. Since the fraction
is that of the water the transfer draws on, the tags stay within their species and, where
they label all of it, still add up to it.

With ``Kessler`` the transfers are, in each cell and step, the condensation of vapor and the
evaporation of cloud water (the saturation adjustment), the evaporation of rain, each with
the fractions of the water at the start of the step, and the autoconversion and accretion
of cloud water into rain, with the fraction of the cloud water once adjusted. The tagged
rain falls with the rain: through each face, in each sedimentation substep, it takes the
rain flux times the tagged fraction of the rain of the cell above. ``Kessler_NoRain`` has
the saturation adjustment alone.

With ``WSM6`` the transfers are those of each of its stages, in each of its minor steps:
the melting of snow and graupel, the instantaneous freezing and melting (of cloud ice,
cloud water and rain), the processes of the cold and warm cloud (autoconversion,
accretion, riming, deposition and sublimation, evaporation, ice nucleation, and so on, with
their rates as WSM6 limits them to the water at hand), and the condensation. Each stage's
transfers take the tagged fractions of the water as the stage starts. WSM6's sedimentation
(of rain, snow, graupel and cloud ice) is semi-Lagrangian and has no face fluxes of its own;
the amount of a species that crossed each face downward is what the cells above it lost,
and the tags take it from the bottom of the column above the face, the cell next to the
face first: the water nearest a face falls through it first. Within each species the
tags stay non-negative and add up to it. ``WSM6`` needs its C++ scheme
(``erf.use_wsm6_cpp_answer = true`` in a build with the Fortran bridge); the Fortran
bridge stops with the tags.

Surface precipitation
---------------------

What reaches the ground is split between the tag sets as WRF-WVT splits it (its
``TR_RAINNC``, ``TR_SNOWNC`` and ``TR_GRAUPELNC``): each tag set keeps its share of each
of the scheme's own accumulations, written to plotfiles as ``tr_<accum>_<tag>`` in the
same units (mm of liquid water) and at the same place (the lowest cell) as ``<accum>``.
With ``Kessler`` that is ``tr_rain_accum_<tag>``, the tagged rain flux through the ground.
With ``WSM6`` it is ``tr_rain_accum_<tag>``, ``tr_snow_accum_<tag>``,
``tr_graupel_accum_<tag>`` and ``tr_precip_accum_<tag>``: in each step, the scheme's
accumulation of a species times the tagged fraction of the amount of that species that
fell through the ground (of all four falling species for ``precip_accum``, which holds the
cloud ice too). Where the tags label all the water, the shares add up to the accumulations.
They are checkpointed, carried through regridding and averaged down from fine patches on
the ground, as the accumulations are.

Mesh refinement
---------------

Where a finer level is filled from a coarser one (its ghost cells at coarse/fine
boundaries, the coarse/fine ghost cells of the implicit vertical solve, and the cells of a
new or regridded level), the tags are not interpolated as scalars of their own: the water
species is interpolated as usual (water vapor as a perturbation from the base state with
``erf.perturbational_interpolation``), and each fine cell then takes the tagged fraction
:math:`q^{(t)}_s / q_s` of the coarse cell over it (of the water around that cell when it
has none),

.. math::

   q^{(t)}_{s,\mathrm{fine}} = q_{s,\mathrm{fine}} \; \left( q^{(t)}_s / q_s \right)_{\mathrm{coarse}} .

Interpolating each tag with its own limited slopes, or in another form than its species,
would break the partition; in this form the tags stay within their species, add up to it
where they label all of it, and are conserved where it is. The averaging of fine data onto
the coarse level is linear and needs no such care. The refluxing at coarse/fine faces
corrects the tags with the tags' own fluxes, which add up to the species' correction; as
those can take a tag beyond its share of the species, the tags are clipped to their species
after it, as after each stage. The tagged rain that falls through the top and bottom of a
fine patch is handed between levels as the rain is.

Limitations
-----------

* The tags run with ``erf.moisture_model = MoistNoCondensation``, ``Kessler``,
  ``Kessler_NoRain`` and ``WSM6``; the other moisture models do not move tagged water
  between species yet, and ERF stops at start-up with them.
* The tag sets' shares of the surface precipitation are in the 3D plotfiles only, not
  among the 2D surface fields (``precip_rain_accum`` and so on), and the land-surface
  models do not see them.
* The surface flux reaches the tags only from a surface layer at zlo. A vapor flux given
  by a Neumann condition (without a surface layer) is untagged, and ERF stops if a surface
  layer is on any other face.
* Not with embedded boundaries (``erf.terrain_type = EB``), immersed forcing, the MRF
  countergradient moisture flux, PBL schemes that mix the moisture themselves (MYNN-EDMF,
  SHOC), ``erf.use_rotate_surface_flux`` or the cloud chamber's walls: the water vapor
  would get fluxes the tags do not follow. ERF stops at start-up.
* The tags take room in the conserved state after the moisture model's own components.
  The room left (21 components for the water species and the tags together) holds, for
  instance, nine tag sets of MoistNoCondensation's :math:`q_v` and :math:`q_c`; ERF stops
  if the tags do not fit.
* A restart must use the same tag sets as the run that wrote the checkpoint.
